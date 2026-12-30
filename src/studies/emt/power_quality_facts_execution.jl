export PowerQualityFACTSIntegrator,
       PowerQualityFACTSTrace,
       prepare_power_quality_facts,
       advance_power_quality_facts!,
       run_power_quality_facts!,
       power_quality_facts_trace,
       write_power_quality_facts_checkpoint,
       read_power_quality_facts_checkpoint

const _PQ_FACTS_CHECKPOINT_MAGIC = collect(codeunits("AIMORA-PQ-FACTS-V1"))
const _PQ_FACTS_CHECKPOINT_SCHEMA = UInt32(1)
const _PQ_FACTS_DC_GROUND_BLEED_S = 1.0e-6

"""Construct `PowerQualityStorageParameters` directly from an accepted `BatteryPackEquivalent`."""
function PowerQualityFACTS.PowerQualityStorageParameters(
    pack::BatteryPackEquivalent;
    dc_bus_inductance_h::Real=0.5e-3,
    dc_bus_resistance_ohm::Real=0.05,
    inertia_constant_s::Real=4.0,
    damping_coefficient::Real=2.0,
    frequency_droop_w_per_hz::Real=50.0e3,
    active_power_reference_w::Real=0.0,
    dc_voltage_reference_v::Real=pack.open_circuit_voltage_v,
)
    return PowerQualityFACTS.PowerQualityStorageParameters(
        open_circuit_voltage_v=pack.open_circuit_voltage_v,
        internal_resistance_ohm=pack.resistance_ohm,
        capacity_ah=pack.capacity_ah,
        initial_soc=pack.initial_soc,
        temperature_c=pack.temperature_c,
        dc_bus_inductance_h=dc_bus_inductance_h,
        dc_bus_resistance_ohm=dc_bus_resistance_ohm,
        inertia_constant_s=inertia_constant_s,
        damping_coefficient=damping_coefficient,
        frequency_droop_w_per_hz=frequency_droop_w_per_hz,
        active_power_reference_w=active_power_reference_w,
        dc_voltage_reference_v=dc_voltage_reference_v,
    )
end

struct _PQPhaseSourceSignal
    peak_voltage_v::Float64
    frequency_hz::Float64
    phase_index::Int
    disturbance::PowerQualityFACTS.PowerQualityGridDisturbance
end

function _pq_instantaneous_frequency_and_dfdt(
    f0::Float64,
    dist::PowerQualityFACTS.PowerQualityGridDisturbance,
    t::Float64,
)
    if isfinite(dist.start_time_s) && t >= dist.start_time_s && t <= dist.end_time_s
        tau = t - dist.start_time_s
        df = dist.frequency_step_hz + dist.frequency_ramp_hz_per_s * tau
        return (f0 + df, df, dist.frequency_ramp_hz_per_s)
    elseif isfinite(dist.start_time_s) && t > dist.end_time_s
        tau_end = dist.end_time_s - dist.start_time_s
        df = dist.frequency_step_hz + dist.frequency_ramp_hz_per_s * tau_end
        return (f0 + df, df, 0.0)
    else
        return (f0, 0.0, 0.0)
    end
end

function _pq_electrical_angle(
    f0::Float64,
    dist::PowerQualityFACTS.PowerQualityGridDisturbance,
    t::Float64,
)
    base_angle = 2.0 * pi * f0 * t
    if !isfinite(dist.start_time_s) || t <= dist.start_time_s
        return base_angle
    end
    t0 = dist.start_time_s
    t1 = dist.end_time_s
    if t <= t1
        tau = t - t0
        return base_angle + 2.0 * pi * (
            dist.frequency_step_hz * tau + 0.5 * dist.frequency_ramp_hz_per_s * tau^2
        )
    else
        tau_end = t1 - t0
        df_end = dist.frequency_step_hz + dist.frequency_ramp_hz_per_s * tau_end
        return base_angle + 2.0 * pi * (
            dist.frequency_step_hz * tau_end +
            0.5 * dist.frequency_ramp_hz_per_s * tau_end^2 +
            df_end * (t - t1)
        )
    end
end

function (sig::_PQPhaseSourceSignal)(t::Float64)
    theta = _pq_electrical_angle(sig.frequency_hz, sig.disturbance, t) -
        2.0 * pi * (sig.phase_index - 1) / 3.0
    scale = (isfinite(sig.disturbance.start_time_s) &&
        sig.disturbance.start_time_s <= t <= sig.disturbance.end_time_s) ?
        sig.disturbance.phase_retained_pu[sig.phase_index] : 1.0
    return scale * sig.peak_voltage_v * sin(theta)
end

function _pq_reference_phase_voltages(
    peak_v::Float64,
    f0::Float64,
    dist::PowerQualityFACTS.PowerQualityGridDisturbance,
    t::Float64,
)
    theta = _pq_electrical_angle(f0, dist, t)
    return (
        peak_v * sin(theta),
        peak_v * sin(theta - 2.0 * pi / 3.0),
        peak_v * sin(theta - 4.0 * pi / 3.0),
    )
end

mutable struct _PQControllerState
    dc_integral_a::Float64
    q_integral_a::Float64
    p_integral_a::Float64
    id_ref_a::Float64
    iq_ref_a::Float64
    in_ref_a::Float64
    v_mod_shunt::NTuple{4,Float64}
    v_mod_series::NTuple{3,Float64}
    last_control_tick::Int
    virtual_omega_rad_s::Float64
    virtual_delta_rad::Float64
end

function _PQControllerState(f0::Float64)
    return _PQControllerState(
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        (0.0, 0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
        -1,
        2.0 * pi * f0,
        0.0,
    )
end

struct _PQBridgeBundle{T,C,D,L}
    topology::T
    controlled::C
    diodes::D
    legs::L
    leg_count::Int
end

function _build_pq_bridge(
    ac_nodes::Vector{Int},
    dc_pos::Int,
    dc_neg::Int,
    vsc_params::SwitchDetailedVSC.ExtendedVSCParameters,
    semiconductor::ConverterSystems.DetailedConverterSemiconductorParameters,
    start_time_s::Float64,
)
    nlegs = length(ac_nodes)
    descriptor = BridgeTopologies.two_level_bridge_topology(ac_nodes, dc_pos, dc_neg)
    turn_off_model = Nonlinear.exponential_turn_off_tail_superposition(semiconductor.provenance)
    nvalves = 2 * nlegs
    controlled = [_switching_detailed_converter_controlled_valve(
        semiconductor,
        descriptor.valve_positions[idx],
        vsc_params.minimum_gate_pulse_width_s,
        start_time_s,
        vsc_params.commutation_dead_time_s,
        false,
        false;
        declared_model=turn_off_model,
    ) for idx in 1:nvalves]
    diodes = [_switching_detailed_converter_freewheel_diode(
        semiconductor,
        descriptor.valve_positions[idx],
        false,
    ) for idx in 1:nvalves]
    foreach(Nonlinear.power_semiconductor_event_localization!, controlled)
    foreach(Nonlinear.power_semiconductor_event_localization!, diodes)
    legs = [Nonlinear.PowerSemiconductorBridgeLeg(
        controlled[2 * k - 1],
        controlled[2 * k];
        commutation_dead_time_s=vsc_params.commutation_dead_time_s,
    ) for k in 1:nlegs]
    topology = Nonlinear.PowerSemiconductorBridgeTopology(
        descriptor,
        controlled;
        bridge_legs=legs,
    )
    return _PQBridgeBundle(topology, controlled, diodes, legs, nlegs)
end

function _pq_carrier_triangle(t::Float64, fc::Float64)
    phase = mod(t * fc, 1.0)
    return phase <= 0.5 ? (4.0 * phase - 1.0) : (3.0 - 4.0 * phase)
end

function _apply_pq_pwm_gates!(
    bundle::_PQBridgeBundle,
    mod_signals::NTuple{N,Float64},
    carrier::Float64,
    time_s::Float64,
    blocked::Bool,
) where {N}
    prev_applied = BitVector(v.gate_driver.applied_on for v in bundle.controlled)
    requested = falses(2 * bundle.leg_count)
    if !blocked
        for k in 1:bundle.leg_count
            upper_cmd = clamp(mod_signals[k], -0.95, 0.95) >= carrier
            requested[2 * k - 1] = upper_cmd
            requested[2 * k] = !upper_cmd
        end
    end
    Nonlinear.request_power_semiconductor_topology_gates!(
        bundle.topology, requested, time_s,
    )
    Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(
        bundle.topology, time_s; defer_conduction=true,
    )
    return prev_applied != BitVector(v.gate_driver.applied_on for v in bundle.controlled)
end

function _synchronize_pq_bridge_conduction!(
    bundle::_PQBridgeBundle,
    filter_branches::Vector{Branches.SeriesRLBranch},
    linear::Nodal.NodalSystem,
    time_s::Float64,
    dt::Float64,
)
    nlegs = bundle.leg_count
    ctrl_target = falses(2 * nlegs)
    diode_target = falses(2 * nlegs)
    tol = maximum(v.holding_current for v in (bundle.controlled..., bundle.diodes...))
    for k in 1:nlegs
        u = 2 * k - 1
        l = 2 * k
        i_leg = filter_branches[k].i_last
        u_on = bundle.controlled[u].gate_driver.applied_on
        l_on = bundle.controlled[l].gate_driver.applied_on
        if u_on && i_leg >= -tol
            ctrl_target[u] = true
        elseif l_on && i_leg <= tol
            ctrl_target[l] = true
        elseif i_leg > tol
            diode_target[l] = true
        elseif i_leg < -tol
            diode_target[u] = true
        elseif u_on
            ctrl_target[u] = true
        elseif l_on
            ctrl_target[l] = true
        end
    end
    changed = false
    for idx in 1:(2 * nlegs)
        changed |= _set_full_bridge_device_state!(bundle.controlled[idx], ctrl_target[idx], time_s)
        changed |= _set_full_bridge_device_state!(bundle.diodes[idx], diode_target[idx], time_s)
    end
    if changed
        Branches.refresh_accepted_dependents!(bundle.topology, linear.v, dt)
    end
    return changed
end

function _pq_abc_to_dq(va::Float64, vb::Float64, vc::Float64, theta::Float64)
    s0 = sin(theta)
    s1 = sin(theta - 2.0 * pi / 3.0)
    s2 = sin(theta - 4.0 * pi / 3.0)
    c0 = cos(theta)
    c1 = cos(theta - 2.0 * pi / 3.0)
    c2 = cos(theta - 4.0 * pi / 3.0)
    vd = (2.0 / 3.0) * (va * s0 + vb * s1 + vc * s2)
    vq = (2.0 / 3.0) * (va * c0 + vb * c1 + vc * c2)
    return (vd, vq)
end

function _pq_dq_to_abc(vd::Float64, vq::Float64, theta::Float64)
    s0 = sin(theta)
    s1 = sin(theta - 2.0 * pi / 3.0)
    s2 = sin(theta - 4.0 * pi / 3.0)
    c0 = cos(theta)
    c1 = cos(theta - 2.0 * pi / 3.0)
    c2 = cos(theta - 4.0 * pi / 3.0)
    return (vd * s0 + vq * c0, vd * s1 + vq * c1, vd * s2 + vq * c2)
end

function _pq_branch_current(b::Branches.SeriesRLBranch, _v)
    return b.i_last
end

function _pq_branch_current(b::Branches.CapacitorBranch, _v)
    return b.i_last
end

function _pq_branch_current(b::Branches.ConductanceBranch, v::AbstractVector{Float64})
    return b.g * Branches.branch_voltage(v, b.a, b.b)
end

function _pq_branch_current(b::Branches.TheveninSource, v::AbstractVector{Float64}, t::Float64)
    # Positive current leaving the source into `b.node`
    return b.g * (b.value(t) - (b.node == 0 ? 0.0 : v[b.node]))
end

function _pq_branch_current(b::Branches.TwoTerminalTheveninSource, v::AbstractVector{Float64}, t::Float64)
    # Positive current delivered from b to a (out of positive terminal a)
    vab = Branches.branch_voltage(v, b.a, b.b)
    return b.g * (b.value(t) - vab)
end

mutable struct _PQRuntime{S,N,B1,B2,TX}
    study::S
    family::PowerQualityFACTS.PowerQualityFACTSFamily
    network::N
    shunt_bridge::B1
    series_bridge::B2
    injection_transformer::TX
    dc_capacitor::Branches.CapacitorBranch
    dc_pos_node::Int
    dc_neg_node::Int
    source_nodes::NTuple{3,Int}
    pcc_nodes::NTuple{3,Int}
    load_nodes::NTuple{3,Int}
    neutral_pcc_node::Int
    neutral_pole_node::Int
    grid_sources::NTuple{3,Branches.TheveninSource{_PQPhaseSourceSignal}}
    source_branches::NTuple{3,Branches.SeriesRLBranch}
    load_branches::NTuple{3,Branches.SeriesRLBranch}
    shunt_filter_branches::Vector{Branches.SeriesRLBranch}
    series_filter_branches::Vector{Branches.SeriesRLBranch}
    series_filter_capacitors::Vector{Branches.CapacitorBranch}
    series_filter_damping::Vector{Branches.ConductanceBranch}
    neutral_return_branch::Union{Nothing,Branches.ConductanceBranch}
    battery_source::Union{Nothing,Branches.TwoTerminalTheveninSource{ConstantDCVoltageSignal}}
    battery_branch::Union{Nothing,Branches.SeriesRLBranch}
    dc_support_source::Union{Nothing,Branches.TwoTerminalTheveninSource{ConstantDCVoltageSignal}}
    bypass_switches::Vector{Switches.TimeSwitch}
    bypassed::Bool
    blocked::Bool
    battery_soc::Float64
    battery_current_a::Float64
    controller::_PQControllerState
    time_s::Float64
    external_energy_j::Float64
    dissipated_energy_j::Float64
    initial_stored_energy_j::Float64
    last_kcl_residual_a::Float64
    post_event_damping_pending::Bool
    events::Vector{PowerQualityFACTS.PowerQualityFACTSEventRecord}
end

mutable struct PowerQualityFACTSTrace
    time_s::Vector{Float64}
    source_voltage_v::Matrix{Float64}
    pcc_voltage_v::Matrix{Float64}
    load_voltage_v::Matrix{Float64}
    injected_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    load_current_a::Matrix{Float64}
    shunt_converter_current_a::Matrix{Float64}
    neutral_source_current_a::Vector{Float64}
    neutral_converter_current_a::Vector{Float64}
    dc_link_voltage_v::Vector{Float64}
    battery_current_a::Vector{Float64}
    battery_soc::Vector{Float64}
    grid_frequency_hz::Vector{Float64}
    shunt_active_power_w::Vector{Float64}
    shunt_reactive_power_var::Vector{Float64}
    series_active_power_w::Vector{Float64}
    stored_energy_j::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_balance_residual_j::Vector{Float64}
    bypassed::BitVector
    write_index::Int
end

function PowerQualityFACTSTrace(samples::Int)
    return PowerQualityFACTSTrace(
        zeros(samples),
        zeros(3, samples),
        zeros(3, samples),
        zeros(3, samples),
        zeros(3, samples),
        zeros(3, samples),
        zeros(3, samples),
        zeros(3, samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        falses(samples),
        0,
    )
end

mutable struct PowerQualityFACTSIntegrator{R}
    runtime::R
    recorder::PowerQualityFACTSTrace
    timestep_s::Float64
    total_steps::Int
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
end

function _pq_stored_energy(rt::_PQRuntime)
    v = nonlinear_linear_system(rt.network).v
    e = 0.5 * rt.dc_capacitor.c * Branches.branch_voltage(v, rt.dc_capacitor.a, rt.dc_capacitor.b)^2
    for b in rt.source_branches
        e += 0.5 * b.l * b.i_last^2
    end
    for b in rt.load_branches
        e += 0.5 * b.l * b.i_last^2
    end
    for b in rt.shunt_filter_branches
        e += 0.5 * b.l * b.i_last^2
    end
    for b in rt.series_filter_branches
        e += 0.5 * b.l * b.i_last^2
    end
    for c in rt.series_filter_capacitors
        e += 0.5 * c.c * Branches.branch_voltage(v, c.a, c.b)^2
    end
    if rt.battery_branch !== nothing
        e += 0.5 * rt.battery_branch.l * rt.battery_branch.i_last^2
    end
    if rt.injection_transformer !== nothing
        e += _phase_shifter_transformer_stored_energy(rt.injection_transformer)
    end
    return e
end

function _pq_semiconductor_dissipated_energy(rt::_PQRuntime)
    e = 0.0
    if rt.shunt_bridge !== nothing
        for dev in (rt.shunt_bridge.controlled..., rt.shunt_bridge.diodes...)
            e += dev.semiconductor_dissipated_energy_j + dev.snubber.dissipated_energy_j
        end
    end
    if rt.series_bridge !== nothing
        for dev in (rt.series_bridge.controlled..., rt.series_bridge.diodes...)
            e += dev.semiconductor_dissipated_energy_j + dev.snubber.dissipated_energy_j
        end
    end
    return e
end

function _pq_instantaneous_powers(rt::_PQRuntime, t::Float64)
    v = nonlinear_linear_system(rt.network).v
    p_ext = 0.0
    p_diss = 0.0
    for src in rt.grid_sources
        vsrc = src.value(t)
        isrc = _pq_branch_current(src, v, t)
        p_ext += vsrc * isrc
        p_diss += isrc^2 / src.g
    end
    if rt.battery_source !== nothing
        vb = rt.battery_source.value(t)
        ib = _pq_branch_current(rt.battery_source, v, t)
        p_ext += vb * ib
        p_diss += ib^2 / rt.battery_source.g
    end
    if rt.dc_support_source !== nothing
        vd = rt.dc_support_source.value(t)
        id = _pq_branch_current(rt.dc_support_source, v, t)
        p_ext += vd * id
        p_diss += id^2 / rt.dc_support_source.g
    end
    for b in rt.source_branches
        p_diss += b.r * b.i_last^2
    end
    for b in rt.load_branches
        p_diss += b.r * b.i_last^2
    end
    for b in rt.shunt_filter_branches
        p_diss += b.r * b.i_last^2
    end
    for b in rt.series_filter_branches
        p_diss += b.r * b.i_last^2
    end
    for d in rt.series_filter_damping
        vd = Branches.branch_voltage(v, d.a, d.b)
        p_diss += d.g * vd^2
    end
    if rt.neutral_return_branch !== nothing
        vn = Branches.branch_voltage(v, rt.neutral_return_branch.a, rt.neutral_return_branch.b)
        p_diss += rt.neutral_return_branch.g * vn^2
    end
    if rt.battery_branch !== nothing
        p_diss += rt.battery_branch.r * rt.battery_branch.i_last^2
    end
    for sw in rt.bypass_switches
        vbp = Branches.branch_voltage(v, sw.a, sw.b)
        p_diss += Switches.switch_conductance(sw, t) * vbp^2
    end
    p_diss += _PQ_FACTS_DC_GROUND_BLEED_S * (v[rt.dc_pos_node]^2 + v[rt.dc_neg_node]^2)
    return (p_ext, p_diss)
end

function _pq_record_sample!(ig::PowerQualityFACTSIntegrator)
    rt = ig.runtime
    rec = ig.recorder
    k = ig.accepted_step_index + 1
    v = nonlinear_linear_system(rt.network).v
    t = rt.time_s
    f0 = rt.study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy ?
        rt.study.shunt_vsc_parameters.frequency_hz : rt.study.vsc_parameters.frequency_hz
    f_now, _, _ = _pq_instantaneous_frequency_and_dfdt(f0, rt.study.disturbance, t)

    rec.time_s[k] = t
    for p in 1:3
        rec.source_voltage_v[p, k] = rt.grid_sources[p].value(t)
        rec.pcc_voltage_v[p, k] = v[rt.pcc_nodes[p]]
        rec.load_voltage_v[p, k] = v[rt.load_nodes[p]]
        rec.injected_voltage_v[p, k] = v[rt.load_nodes[p]] - v[rt.pcc_nodes[p]]
        rec.source_current_a[p, k] = rt.source_branches[p].i_last
        rec.load_current_a[p, k] = rt.load_branches[p].i_last
        rec.shunt_converter_current_a[p, k] = isempty(rt.shunt_filter_branches) ?
            0.0 : rt.shunt_filter_branches[p].i_last
    end
    rec.neutral_source_current_a[k] = sum(rt.source_branches[p].i_last for p in 1:3)
    rec.neutral_converter_current_a[k] = length(rt.shunt_filter_branches) >= 4 ?
        rt.shunt_filter_branches[4].i_last : 0.0
    rec.dc_link_voltage_v[k] = v[rt.dc_pos_node] - v[rt.dc_neg_node]
    rec.battery_current_a[k] = rt.battery_current_a
    rec.battery_soc[k] = rt.battery_soc
    rec.grid_frequency_hz[k] = f_now

    # Instantaneous 3-phase shunt and series powers (positive injected into PCC/load)
    p_sh = 0.0
    q_sh = 0.0
    if !isempty(rt.shunt_filter_branches)
        va, vb, vc = v[rt.pcc_nodes[1]], v[rt.pcc_nodes[2]], v[rt.pcc_nodes[3]]
        ia, ib, ic = rt.shunt_filter_branches[1].i_last,
            rt.shunt_filter_branches[2].i_last,
            rt.shunt_filter_branches[3].i_last
        p_sh = va * ia + vb * ib + vc * ic
        q_sh = ((vb - vc) * ia + (vc - va) * ib + (va - vb) * ic) / sqrt(3.0)
    end
    p_se = sum((v[rt.load_nodes[p]] - v[rt.pcc_nodes[p]]) * rt.load_branches[p].i_last for p in 1:3)
    rec.shunt_active_power_w[k] = p_sh
    rec.shunt_reactive_power_var[k] = q_sh
    rec.series_active_power_w[k] = p_se

    stored = _pq_stored_energy(rt)
    rec.stored_energy_j[k] = stored
    rec.kcl_residual_a[k] = rt.last_kcl_residual_a
    rec.energy_balance_residual_j[k] =
        rt.external_energy_j - rt.dissipated_energy_j - (stored - rt.initial_stored_energy_j)
    rec.bypassed[k] = rt.bypassed
    rec.write_index = k
    return ig
end

function _prepare_dstatcom_runtime(study::PowerQualityFACTS.SwitchingDetailedDSTATCOMStudy)
    p = study.vsc_parameters
    four_wire = study.wire_form === SwitchDetailedVSC.FourWireForm
    dc_pos, dc_neg = 1, 2
    source_nodes = (3, 4, 5)
    pcc_nodes = (6, 7, 8)
    pole_nodes = four_wire ? [9, 10, 11, 12] : [9, 10, 11]
    neutral_pcc = four_wire ? 13 : 0
    neutral_pole = four_wire ? 12 : 0
    node_count = four_wire ? 13 : 11

    bundle = _build_pq_bridge(
        pole_nodes, dc_pos, dc_neg, p, study.detailed_semiconductor, study.start_time_s,
    )
    vdc0 = study.dc_voltage_reference_v
    dc_cap = Branches.CapacitorBranch(dc_pos, dc_neg, p.dc_link_capacitance_f, 0.0, vdc0, 0.0)
    grid_sources = ntuple(3) do ph
        sig = _PQPhaseSourceSignal(study.source_phase_peak_voltage_v, p.frequency_hz, ph, study.disturbance)
        Branches.TheveninSource(source_nodes[ph], inv(study.source_resistance_ohm), sig)
    end
    source_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(source_nodes[ph], pcc_nodes[ph], 0.05, study.source_inductance_h)
    end
    load_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(
            pcc_nodes[ph],
            neutral_pcc,
            study.load_resistance_ohm[ph],
            study.load_inductance_h[ph],
        )
    end
    shunt_filters = Branches.SeriesRLBranch[
        Branches.SeriesRLBranch(
            pole_nodes[ph], pcc_nodes[ph],
            p.filter.converter_resistance_ohm, p.filter.converter_inductance_h,
        ) for ph in 1:3
    ]
    neutral_ret = nothing
    if four_wire
        push!(shunt_filters, Branches.SeriesRLBranch(
            neutral_pole, neutral_pcc,
            study.neutral_filter_resistance_ohm, study.neutral_filter_inductance_h,
        ))
        neutral_ret = Branches.ConductanceBranch(neutral_pcc, 0, inv(study.neutral_return_resistance_ohm))
    end
    dc_bleed = (
        Branches.ConductanceBranch(dc_pos, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
        Branches.ConductanceBranch(dc_neg, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
    )
    elements = Any[
        bundle.topology,
        dc_cap,
        grid_sources...,
        source_branches...,
        load_branches...,
        shunt_filters...,
        dc_bleed...,
    ]
    neutral_ret !== nothing && push!(elements, neutral_ret)

    linear = Nodal.NodalSystem(node_count, elements)
    linear.v[dc_pos] = 0.5 * vdc0
    linear.v[dc_neg] = -0.5 * vdc0
    v0 = _pq_reference_phase_voltages(study.source_phase_peak_voltage_v, p.frequency_hz, study.disturbance, study.start_time_s)
    for ph in 1:3
        linear.v[source_nodes[ph]] = v0[ph]
        linear.v[pcc_nodes[ph]] = v0[ph]
        linear.v[pole_nodes[ph]] = v0[ph]
    end
    for dev in (bundle.controlled..., bundle.diodes...)
        Nonlinear.initialize_power_semiconductor_junction_state!(
            dev, Branches.branch_voltage(linear.v, dev.a, dev.b),
        )
    end
    network = NonlinearNodalSystem(
        linear,
        Tuple([bundle.controlled..., bundle.diodes...]);
        scales=NonlinearNetworkScales(
            node_count, 0;
            nominal_voltage_v=vdc0,
            nominal_current_a=p.current_limit_a,
        ),
    )
    rt = _PQRuntime(
        study,
        PowerQualityFACTS.power_quality_facts_family(study),
        network,
        bundle,
        nothing,
        nothing,
        dc_cap,
        dc_pos,
        dc_neg,
        source_nodes,
        pcc_nodes,
        pcc_nodes,
        neutral_pcc,
        neutral_pole,
        grid_sources,
        source_branches,
        load_branches,
        shunt_filters,
        Branches.SeriesRLBranch[],
        Branches.CapacitorBranch[],
        Branches.ConductanceBranch[],
        neutral_ret,
        nothing,
        nothing,
        nothing,
        Switches.TimeSwitch[],
        false,
        false,
        0.0,
        0.0,
        _PQControllerState(p.frequency_hz),
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        true,
        PowerQualityFACTS.PowerQualityFACTSEventRecord[],
    )
    rt.initial_stored_energy_j = _pq_stored_energy(rt)
    return rt
end

function _prepare_estatcom_runtime(study::PowerQualityFACTS.SwitchingDetailedESTATCOMStudy)
    p = study.vsc_parameters
    st = study.storage
    four_wire = study.wire_form === SwitchDetailedVSC.FourWireForm
    dc_pos, dc_neg = 1, 2
    source_nodes = (3, 4, 5)
    pcc_nodes = (6, 7, 8)
    pole_nodes = four_wire ? [9, 10, 11, 12] : [9, 10, 11]
    neutral_pcc = four_wire ? 13 : 0
    neutral_pole = four_wire ? 12 : 0
    batt_node = four_wire ? 14 : 12
    node_count = batt_node

    bundle = _build_pq_bridge(
        pole_nodes, dc_pos, dc_neg, p, study.detailed_semiconductor, study.start_time_s,
    )
    vdc0 = st.open_circuit_voltage_v
    dc_cap = Branches.CapacitorBranch(dc_pos, dc_neg, p.dc_link_capacitance_f, 0.0, vdc0, 0.0)
    batt_source = Branches.TwoTerminalTheveninSource(
        batt_node, dc_neg, inv(st.internal_resistance_ohm), ConstantDCVoltageSignal(st.open_circuit_voltage_v),
    )
    batt_branch = Branches.SeriesRLBranch(
        batt_node, dc_pos, max(st.dc_bus_resistance_ohm, 1.0e-4), st.dc_bus_inductance_h,
    )
    grid_sources = ntuple(3) do ph
        sig = _PQPhaseSourceSignal(study.source_phase_peak_voltage_v, p.frequency_hz, ph, study.disturbance)
        Branches.TheveninSource(source_nodes[ph], inv(study.source_resistance_ohm), sig)
    end
    source_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(source_nodes[ph], pcc_nodes[ph], 0.05, study.source_inductance_h)
    end
    load_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(
            pcc_nodes[ph], neutral_pcc, study.load_resistance_ohm, study.load_inductance_h,
        )
    end
    shunt_filters = Branches.SeriesRLBranch[
        Branches.SeriesRLBranch(
            pole_nodes[ph], pcc_nodes[ph],
            p.filter.converter_resistance_ohm, p.filter.converter_inductance_h,
        ) for ph in 1:3
    ]
    neutral_ret = nothing
    if four_wire
        push!(shunt_filters, Branches.SeriesRLBranch(
            neutral_pole, neutral_pcc,
            p.filter.converter_resistance_ohm, p.filter.converter_inductance_h,
        ))
        neutral_ret = Branches.ConductanceBranch(neutral_pcc, 0, 4.0)
    end
    dc_bleed = (
        Branches.ConductanceBranch(dc_pos, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
        Branches.ConductanceBranch(dc_neg, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
    )
    elements = Any[
        bundle.topology,
        dc_cap,
        batt_source,
        batt_branch,
        grid_sources...,
        source_branches...,
        load_branches...,
        shunt_filters...,
        dc_bleed...,
    ]
    neutral_ret !== nothing && push!(elements, neutral_ret)

    linear = Nodal.NodalSystem(node_count, elements)
    linear.v[dc_pos] = 0.5 * vdc0
    linear.v[dc_neg] = -0.5 * vdc0
    linear.v[batt_node] = 0.5 * vdc0
    v0 = _pq_reference_phase_voltages(study.source_phase_peak_voltage_v, p.frequency_hz, study.disturbance, study.start_time_s)
    for ph in 1:3
        linear.v[source_nodes[ph]] = v0[ph]
        linear.v[pcc_nodes[ph]] = v0[ph]
        linear.v[pole_nodes[ph]] = v0[ph]
    end
    for dev in (bundle.controlled..., bundle.diodes...)
        Nonlinear.initialize_power_semiconductor_junction_state!(
            dev, Branches.branch_voltage(linear.v, dev.a, dev.b),
        )
    end
    network = NonlinearNodalSystem(
        linear,
        Tuple([bundle.controlled..., bundle.diodes...]);
        scales=NonlinearNetworkScales(
            node_count, 0;
            nominal_voltage_v=vdc0,
            nominal_current_a=p.current_limit_a,
        ),
    )
    rt = _PQRuntime(
        study,
        PowerQualityFACTS.EnergyStorageSTATCOMSystem,
        network,
        bundle,
        nothing,
        nothing,
        dc_cap,
        dc_pos,
        dc_neg,
        source_nodes,
        pcc_nodes,
        pcc_nodes,
        neutral_pcc,
        neutral_pole,
        grid_sources,
        source_branches,
        load_branches,
        shunt_filters,
        Branches.SeriesRLBranch[],
        Branches.CapacitorBranch[],
        Branches.ConductanceBranch[],
        neutral_ret,
        batt_source,
        batt_branch,
        nothing,
        Switches.TimeSwitch[],
        false,
        false,
        st.initial_soc,
        0.0,
        _PQControllerState(p.frequency_hz),
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        true,
        PowerQualityFACTS.PowerQualityFACTSEventRecord[],
    )
    rt.initial_stored_energy_j = _pq_stored_energy(rt)
    return rt
end

function _prepare_dvr_runtime(study::PowerQualityFACTS.SwitchingDetailedDVRStudy)
    p = study.vsc_parameters
    dc_pos, dc_neg = 1, 2
    source_nodes = (3, 4, 5)
    pcc_nodes = (6, 7, 8)
    load_nodes = (9, 10, 11)
    pole_nodes = [12, 13, 14]
    tx_conv_nodes = (15, 16, 17)
    batt_node = study.storage === nothing ? 0 : 18
    node_count = study.storage === nothing ? 17 : 18

    bundle = _build_pq_bridge(
        pole_nodes, dc_pos, dc_neg, p, study.detailed_semiconductor, study.start_time_s,
    )
    vdc0 = study.storage === nothing ? p.dc_source_voltage_v : study.storage.open_circuit_voltage_v
    dc_cap = Branches.CapacitorBranch(dc_pos, dc_neg, p.dc_link_capacitance_f, 0.0, vdc0, 0.0)
    batt_source = nothing
    batt_branch = nothing
    dc_support = nothing
    if study.storage !== nothing
        st = study.storage
        batt_source = Branches.TwoTerminalTheveninSource(
            batt_node, dc_neg, inv(st.internal_resistance_ohm), ConstantDCVoltageSignal(st.open_circuit_voltage_v),
        )
        batt_branch = Branches.SeriesRLBranch(
            batt_node, dc_pos, max(st.dc_bus_resistance_ohm, 1.0e-4), st.dc_bus_inductance_h,
        )
    else
        dc_support = Branches.TwoTerminalTheveninSource(
            dc_pos, dc_neg, inv(p.dc_source_resistance_ohm), ConstantDCVoltageSignal(vdc0),
        )
    end
    grid_sources = ntuple(3) do ph
        sig = _PQPhaseSourceSignal(study.source_phase_peak_voltage_v, p.frequency_hz, ph, study.disturbance)
        Branches.TheveninSource(source_nodes[ph], inv(study.source_resistance_ohm), sig)
    end
    source_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(source_nodes[ph], pcc_nodes[ph], 0.05, study.source_inductance_h)
    end
    load_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(
            load_nodes[ph], 0, study.load_resistance_ohm[ph], study.load_inductance_h[ph],
        )
    end
    series_filters = Branches.SeriesRLBranch[
        Branches.SeriesRLBranch(
            pole_nodes[ph], tx_conv_nodes[ph],
            p.filter.converter_resistance_ohm, p.filter.converter_inductance_h,
        ) for ph in 1:3
    ]
    series_caps = Branches.CapacitorBranch[
        Branches.CapacitorBranch(tx_conv_nodes[ph], 0, study.filter_capacitance_f, 0.0, 0.0, 0.0)
        for ph in 1:3
    ]
    series_damp = Branches.ConductanceBranch[
        Branches.ConductanceBranch(tx_conv_nodes[ph], 0, inv(study.filter_damping_resistance_ohm))
        for ph in 1:3
    ]
    tx_runtime = TransformerApparatus.transformer_apparatus_runtime(
        study.injection_transformer,
        [tx_conv_nodes..., pcc_nodes..., load_nodes...],
    )
    dc_bleed = (
        Branches.ConductanceBranch(dc_pos, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
        Branches.ConductanceBranch(dc_neg, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
    )
    elements = Any[
        bundle.topology,
        dc_cap,
        grid_sources...,
        source_branches...,
        load_branches...,
        series_filters...,
        series_caps...,
        series_damp...,
        dc_bleed...,
    ]
    if batt_source !== nothing
        push!(elements, batt_source, batt_branch)
    elseif dc_support !== nothing
        push!(elements, dc_support)
    end
    bypass_switches = Switches.TimeSwitch[
        Switches.TimeSwitch(
            pcc_nodes[ph], load_nodes[ph];
            close_time_s=Inf,
            open_time_s=Inf,
            initially_closed=false,
            on_conductance=study.bypass.bypass_on_conductance_s,
            off_conductance=study.bypass.bypass_off_conductance_s,
        ) for ph in 1:3
    ]
    append!(elements, bypass_switches)

    linear = Nodal.NodalSystem(node_count, elements)
    linear.v[dc_pos] = 0.5 * vdc0
    linear.v[dc_neg] = -0.5 * vdc0
    batt_node > 0 && (linear.v[batt_node] = 0.5 * vdc0)
    tx_v0 = study.injection_transformer.initial_node_voltage_v
    for ph in 1:3
        linear.v[tx_conv_nodes[ph]] = tx_v0[ph]
        linear.v[pole_nodes[ph]] = tx_v0[ph]
        linear.v[pcc_nodes[ph]] = tx_v0[3 + ph]
        linear.v[source_nodes[ph]] = tx_v0[3 + ph]
        linear.v[load_nodes[ph]] = tx_v0[6 + ph]
        series_caps[ph].v_prev = tx_v0[ph]
    end
    for dev in (bundle.controlled..., bundle.diodes...)
        Nonlinear.initialize_power_semiconductor_junction_state!(
            dev, Branches.branch_voltage(linear.v, dev.a, dev.b),
        )
    end
    network = NonlinearNodalSystem(
        linear,
        Tuple([bundle.controlled..., bundle.diodes..., tx_runtime]);
        scales=NonlinearNetworkScales(
            node_count, 0;
            nominal_voltage_v=vdc0,
            nominal_current_a=p.current_limit_a,
        ),
    )
    rt = _PQRuntime(
        study,
        PowerQualityFACTS.DynamicVoltageRestorerSystem,
        network,
        nothing,
        bundle,
        tx_runtime,
        dc_cap,
        dc_pos,
        dc_neg,
        source_nodes,
        pcc_nodes,
        load_nodes,
        0,
        0,
        grid_sources,
        source_branches,
        load_branches,
        Branches.SeriesRLBranch[],
        series_filters,
        series_caps,
        series_damp,
        nothing,
        batt_source,
        batt_branch,
        dc_support,
        bypass_switches,
        false,
        false,
        study.storage === nothing ? 0.0 : study.storage.initial_soc,
        0.0,
        _PQControllerState(p.frequency_hz),
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        true,
        PowerQualityFACTS.PowerQualityFACTSEventRecord[],
    )
    rt.initial_stored_energy_j = _pq_stored_energy(rt)
    return rt
end

function _prepare_upqc_runtime(study::PowerQualityFACTS.SwitchingDetailedUPQCStudy)
    p_sh = study.shunt_vsc_parameters
    p_se = study.series_vsc_parameters
    dc_pos, dc_neg = 1, 2
    source_nodes = (3, 4, 5)
    pcc_nodes = (6, 7, 8)
    load_nodes = (9, 10, 11)
    shunt_poles = [12, 13, 14]
    series_poles = [15, 16, 17]
    tx_conv_nodes = (18, 19, 20)
    batt_node = study.storage === nothing ? 0 : 21
    node_count = study.storage === nothing ? 20 : 21

    shunt_bundle = _build_pq_bridge(
        shunt_poles, dc_pos, dc_neg, p_sh, study.detailed_semiconductor, study.start_time_s,
    )
    series_bundle = _build_pq_bridge(
        series_poles, dc_pos, dc_neg, p_se, study.detailed_semiconductor, study.start_time_s,
    )
    vdc0 = study.storage === nothing ? study.dc_voltage_reference_v : study.storage.open_circuit_voltage_v
    dc_cap = Branches.CapacitorBranch(dc_pos, dc_neg, study.shared_dc_capacitance_f, 0.0, vdc0, 0.0)
    batt_source = nothing
    batt_branch = nothing
    if study.storage !== nothing
        st = study.storage
        batt_source = Branches.TwoTerminalTheveninSource(
            batt_node, dc_neg, inv(st.internal_resistance_ohm), ConstantDCVoltageSignal(st.open_circuit_voltage_v),
        )
        batt_branch = Branches.SeriesRLBranch(
            batt_node, dc_pos, max(st.dc_bus_resistance_ohm, 1.0e-4), st.dc_bus_inductance_h,
        )
    end
    grid_sources = ntuple(3) do ph
        sig = _PQPhaseSourceSignal(study.source_phase_peak_voltage_v, p_sh.frequency_hz, ph, study.disturbance)
        Branches.TheveninSource(source_nodes[ph], inv(study.source_resistance_ohm), sig)
    end
    source_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(source_nodes[ph], pcc_nodes[ph], 0.05, study.source_inductance_h)
    end
    load_branches = ntuple(3) do ph
        Branches.SeriesRLBranch(
            load_nodes[ph], 0, study.load_resistance_ohm[ph], study.load_inductance_h[ph],
        )
    end
    shunt_filters = Branches.SeriesRLBranch[
        Branches.SeriesRLBranch(
            shunt_poles[ph], pcc_nodes[ph],
            p_sh.filter.converter_resistance_ohm, p_sh.filter.converter_inductance_h,
        ) for ph in 1:3
    ]
    series_filters = Branches.SeriesRLBranch[
        Branches.SeriesRLBranch(
            series_poles[ph], tx_conv_nodes[ph],
            p_se.filter.converter_resistance_ohm, p_se.filter.converter_inductance_h,
        ) for ph in 1:3
    ]
    series_caps = Branches.CapacitorBranch[
        Branches.CapacitorBranch(tx_conv_nodes[ph], 0, study.series_filter_capacitance_f, 0.0, 0.0, 0.0)
        for ph in 1:3
    ]
    series_damp = Branches.ConductanceBranch[
        Branches.ConductanceBranch(tx_conv_nodes[ph], 0, inv(study.series_filter_damping_resistance_ohm))
        for ph in 1:3
    ]
    tx_runtime = TransformerApparatus.transformer_apparatus_runtime(
        study.injection_transformer,
        [tx_conv_nodes..., pcc_nodes..., load_nodes...],
    )
    dc_bleed = (
        Branches.ConductanceBranch(dc_pos, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
        Branches.ConductanceBranch(dc_neg, 0, _PQ_FACTS_DC_GROUND_BLEED_S),
    )
    elements = Any[
        shunt_bundle.topology,
        series_bundle.topology,
        dc_cap,
        grid_sources...,
        source_branches...,
        load_branches...,
        shunt_filters...,
        series_filters...,
        series_caps...,
        series_damp...,
        dc_bleed...,
    ]
    if batt_source !== nothing
        push!(elements, batt_source, batt_branch)
    end
    bypass_switches = Switches.TimeSwitch[
        Switches.TimeSwitch(
            pcc_nodes[ph], load_nodes[ph];
            close_time_s=Inf,
            open_time_s=Inf,
            initially_closed=false,
            on_conductance=study.bypass.bypass_on_conductance_s,
            off_conductance=study.bypass.bypass_off_conductance_s,
        ) for ph in 1:3
    ]
    append!(elements, bypass_switches)

    linear = Nodal.NodalSystem(node_count, elements)
    linear.v[dc_pos] = 0.5 * vdc0
    linear.v[dc_neg] = -0.5 * vdc0
    batt_node > 0 && (linear.v[batt_node] = 0.5 * vdc0)
    tx_v0 = study.injection_transformer.initial_node_voltage_v
    for ph in 1:3
        linear.v[tx_conv_nodes[ph]] = tx_v0[ph]
        linear.v[series_poles[ph]] = tx_v0[ph]
        linear.v[pcc_nodes[ph]] = tx_v0[3 + ph]
        linear.v[source_nodes[ph]] = tx_v0[3 + ph]
        linear.v[shunt_poles[ph]] = tx_v0[3 + ph]
        linear.v[load_nodes[ph]] = tx_v0[6 + ph]
        series_caps[ph].v_prev = tx_v0[ph]
    end
    for dev in (shunt_bundle.controlled..., shunt_bundle.diodes...,
                series_bundle.controlled..., series_bundle.diodes...)
        Nonlinear.initialize_power_semiconductor_junction_state!(
            dev, Branches.branch_voltage(linear.v, dev.a, dev.b),
        )
    end
    network = NonlinearNodalSystem(
        linear,
        Tuple([
            shunt_bundle.controlled..., shunt_bundle.diodes...,
            series_bundle.controlled..., series_bundle.diodes...,
            tx_runtime,
        ]);
        scales=NonlinearNetworkScales(
            node_count, 0;
            nominal_voltage_v=vdc0,
            nominal_current_a=max(p_sh.current_limit_a, p_se.current_limit_a),
        ),
    )
    rt = _PQRuntime(
        study,
        PowerQualityFACTS.UnifiedPowerQualityConditionerSystem,
        network,
        shunt_bundle,
        series_bundle,
        tx_runtime,
        dc_cap,
        dc_pos,
        dc_neg,
        source_nodes,
        pcc_nodes,
        load_nodes,
        0,
        0,
        grid_sources,
        source_branches,
        load_branches,
        shunt_filters,
        series_filters,
        series_caps,
        series_damp,
        nothing,
        batt_source,
        batt_branch,
        nothing,
        bypass_switches,
        false,
        false,
        study.storage === nothing ? 0.0 : study.storage.initial_soc,
        0.0,
        _PQControllerState(p_sh.frequency_hz),
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        true,
        PowerQualityFACTS.PowerQualityFACTSEventRecord[],
    )
    rt.initial_stored_energy_j = _pq_stored_energy(rt)
    return rt
end

"""
    prepare_power_quality_facts(study::AbstractPowerQualityFACTSStudy)

Construct a ready-to-step switching-detailed power-quality FACTS integrator
bound to the active private nonlinear EMT solver backend. Throws a typed
`SolverUnavailableError` when no solver backend is active.
"""
function prepare_power_quality_facts(study::PowerQualityFACTS.AbstractPowerQualityFACTSStudy)
    engine = parentmodule(@__MODULE__)
    engine.solver_available() || throw(engine.SolverUnavailableError(
        :power_quality_facts_emt,
        "switching-detailed power-quality FACTS execution requires an active AIMORA solver backend",
    ))
    rt = if study isa PowerQualityFACTS.SwitchingDetailedDSTATCOMStudy
        _prepare_dstatcom_runtime(study)
    elseif study isa PowerQualityFACTS.SwitchingDetailedESTATCOMStudy
        _prepare_estatcom_runtime(study)
    elseif study isa PowerQualityFACTS.SwitchingDetailedDVRStudy
        _prepare_dvr_runtime(study)
    elseif study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy
        _prepare_upqc_runtime(study)
    else
        throw(ArgumentError("unsupported power-quality FACTS study $(typeof(study))"))
    end
    step_s = study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy ?
        study.shunt_vsc_parameters.timestep_s : study.vsc_parameters.timestep_s
    total_steps = round(Int, (study.stop_time_s - study.start_time_s) / step_s)
    rec = PowerQualityFACTSTrace(total_steps + 1)
    ig = PowerQualityFACTSIntegrator(rt, rec, step_s, total_steps, 0, false, false, nothing)
    _pq_record_sample!(ig)
    return ig
end

function _update_pq_controller!(rt::_PQRuntime, t::Float64, dt::Float64)
    ctrl = rt.controller
    v = nonlinear_linear_system(rt.network).v
    vdc = max(v[rt.dc_pos_node] - v[rt.dc_neg_node], 100.0)
    half_vdc = 0.5 * vdc

    if rt.study isa PowerQualityFACTS.SwitchingDetailedDSTATCOMStudy
        s = rt.study
        p = s.vsc_parameters
        theta = _pq_electrical_angle(p.frequency_hz, s.disturbance, t)
        vp1, vp2, vp3 = v[rt.pcc_nodes[1]], v[rt.pcc_nodes[2]], v[rt.pcc_nodes[3]]
        vd, vq = _pq_abc_to_dq(vp1, vp2, vp3, theta)
        v_mag = max(hypot(vd, vq), 50.0)
        # DC-link PI regulates active current id (positive into PCC draws from DC)
        vdc_err = s.dc_voltage_reference_v - vdc
        ctrl.dc_integral_a = clamp(ctrl.dc_integral_a + 12.0 * vdc_err * dt, -p.current_limit_a, p.current_limit_a)
        id_ref = clamp(-(0.25 * vdc_err + ctrl.dc_integral_a), -0.6 * p.current_limit_a, 0.6 * p.current_limit_a)
        # Reactive current reference iq from reactive_power_reference_var
        iq_ref = clamp(-(2.0 / 3.0) * s.reactive_power_reference_var / v_mag, -0.8 * p.current_limit_a, 0.8 * p.current_limit_a)
        ctrl.id_ref_a = id_ref
        ctrl.iq_ref_a = iq_ref

        i_ref_abc = _pq_dq_to_abc(id_ref, iq_ref, theta)
        # Load zero-sequence / unbalance current feedforward
        il1, il2, il3 = rt.load_branches[1].i_last, rt.load_branches[2].i_last, rt.load_branches[3].i_last
        i0_load = (il1 + il2 + il3) / 3.0
        k_n = s.wire_form === SwitchDetailedVSC.FourWireForm ? s.neutral_current_compensation_gain : 0.0
        # Inject zero-sequence current into phases so grid source zero-sequence current cancels
        kp_i = 35.0
        i_cmd = ntuple(3) do ph
            i_sh = rt.shunt_filter_branches[ph].i_last
            i_target = i_ref_abc[ph] + k_n * i0_load
            v_cmd = v[rt.pcc_nodes[ph]] + kp_i * (i_target - i_sh)
            clamp(v_cmd / half_vdc, -0.92, 0.92)
        end
        m_n = if s.wire_form === SwitchDetailedVSC.FourWireForm
            in_meas = rt.shunt_filter_branches[4].i_last
            in_target = -k_n * (il1 + il2 + il3)
            vn_pcc = v[rt.neutral_pcc_node]
            clamp((vn_pcc + kp_i * (in_target - in_meas)) / half_vdc, -0.92, 0.92)
        else
            0.0
        end
        ctrl.v_mod_shunt = (i_cmd[1], i_cmd[2], i_cmd[3], m_n)

    elseif rt.study isa PowerQualityFACTS.SwitchingDetailedESTATCOMStudy
        s = rt.study
        p = s.vsc_parameters
        st = s.storage
        f_now, df, dfdt = _pq_instantaneous_frequency_and_dfdt(p.frequency_hz, s.disturbance, t)
        sbase = p.rated_power_va
        p_inertia = -2.0 * st.inertia_constant_s * sbase * (dfdt / p.frequency_hz)
        p_droop = -st.frequency_droop_w_per_hz * df
        p_ref = clamp(st.active_power_reference_w + p_inertia + p_droop, -0.9 * sbase, 0.9 * sbase)
        q_ref = s.reactive_power_reference_var
        theta = _pq_electrical_angle(p.frequency_hz, s.disturbance, t)
        vp1, vp2, vp3 = v[rt.pcc_nodes[1]], v[rt.pcc_nodes[2]], v[rt.pcc_nodes[3]]
        vd, vq = _pq_abc_to_dq(vp1, vp2, vp3, theta)
        v_mag = max(hypot(vd, vq), 50.0)
        if s.grid_forming
            # Virtual synchronous machine swing equation for angle & voltage magnitude
            ia, ib, ic = rt.shunt_filter_branches[1].i_last, rt.shunt_filter_branches[2].i_last, rt.shunt_filter_branches[3].i_last
            p_meas = vp1 * ia + vp2 * ib + vp3 * ic
            q_meas = ((vp2 - vp3) * ia + (vp3 - vp1) * ib + (vp1 - vp2) * ic) / sqrt(3.0)
            w0 = 2.0 * pi * p.frequency_hz
            H_eff = max(st.inertia_constant_s, 0.2)
            domega = ((p_ref - p_meas) / sbase - st.damping_coefficient * (ctrl.virtual_omega_rad_s - w0) / w0) * (w0 / (2.0 * H_eff))
            ctrl.virtual_omega_rad_s = clamp(ctrl.virtual_omega_rad_s + domega * dt, 0.9 * w0, 1.1 * w0)
            ctrl.virtual_delta_rad = clamp(ctrl.virtual_delta_rad + (ctrl.virtual_omega_rad_s - 2.0 * pi * f_now) * dt, -0.6, 0.6)
            v_amp = clamp(s.source_phase_peak_voltage_v * (1.0 + 0.08 * (q_ref - q_meas) / sbase), 0.7 * s.source_phase_peak_voltage_v, 1.25 * s.source_phase_peak_voltage_v)
            th_vsm = theta + ctrl.virtual_delta_rad
            m_abc = ntuple(3) do ph
                v_ref_ph = v_amp * sin(th_vsm - 2.0 * pi * (ph - 1) / 3.0)
                clamp(v_ref_ph / half_vdc, -0.92, 0.92)
            end
            ctrl.v_mod_shunt = (m_abc[1], m_abc[2], m_abc[3], 0.0)
        else
            id_ref = clamp((2.0 / 3.0) * p_ref / v_mag, -0.85 * p.current_limit_a, 0.85 * p.current_limit_a)
            iq_ref = clamp(-(2.0 / 3.0) * q_ref / v_mag, -0.85 * p.current_limit_a, 0.85 * p.current_limit_a)
            i_ref_abc = _pq_dq_to_abc(id_ref, iq_ref, theta)
            m_abc = ntuple(3) do ph
                i_sh = rt.shunt_filter_branches[ph].i_last
                v_cmd = v[rt.pcc_nodes[ph]] + 8.0 * (i_ref_abc[ph] - i_sh)
                clamp(v_cmd / half_vdc, -0.92, 0.92)
            end
            ctrl.v_mod_shunt = (m_abc[1], m_abc[2], m_abc[3], 0.0)
        end

    elseif rt.study isa PowerQualityFACTS.SwitchingDetailedDVRStudy
        s = rt.study
        p = s.vsc_parameters
        v_ref = _pq_reference_phase_voltages(s.source_phase_peak_voltage_v, p.frequency_hz, s.disturbance, t)
        m_se = ntuple(3) do ph
            if rt.bypassed
                0.0
            else
                v_pcc = v[rt.pcc_nodes[ph]]
                v_load = v[rt.load_nodes[ph]]
                v_inj_target = s.injection_gain * (v_ref[ph] - v_pcc)
                v_inj_meas = v_load - v_pcc
                # Series injection transformer has v_load - v_pcc = -v_conv (dot at sending terminal)
                v_conv_cmd = -(v_inj_target + 0.35 * (v_inj_target - v_inj_meas))
                clamp(v_conv_cmd / half_vdc, -0.92, 0.92)
            end
        end
        ctrl.v_mod_series = m_se

    elseif rt.study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy
        s = rt.study
        p_sh = s.shunt_vsc_parameters
        theta = _pq_electrical_angle(p_sh.frequency_hz, s.disturbance, t)
        vp1, vp2, vp3 = v[rt.pcc_nodes[1]], v[rt.pcc_nodes[2]], v[rt.pcc_nodes[3]]
        vd, vq = _pq_abc_to_dq(vp1, vp2, vp3, theta)
        v_mag = max(hypot(vd, vq), 50.0)
        # Shunt VSC regulates shared DC-link voltage (replenishing series active power) and PCC Q
        vdc_err = s.dc_voltage_reference_v - vdc
        ctrl.dc_integral_a = clamp(ctrl.dc_integral_a + 15.0 * vdc_err * dt, -p_sh.current_limit_a, p_sh.current_limit_a)
        id_ref = clamp(-(0.30 * vdc_err + ctrl.dc_integral_a), -0.8 * p_sh.current_limit_a, 0.8 * p_sh.current_limit_a)
        iq_ref = clamp(-(2.0 / 3.0) * s.reactive_power_reference_var / v_mag, -0.8 * p_sh.current_limit_a, 0.8 * p_sh.current_limit_a)
        i_ref_abc = _pq_dq_to_abc(id_ref, iq_ref, theta)
        m_sh = ntuple(3) do ph
            i_sh = rt.shunt_filter_branches[ph].i_last
            v_cmd = v[rt.pcc_nodes[ph]] + 6.0 * (i_ref_abc[ph] - i_sh)
            clamp(v_cmd / half_vdc, -0.92, 0.92)
        end
        ctrl.v_mod_shunt = (m_sh[1], m_sh[2], m_sh[3], 0.0)

        # Series VSC restores load voltage across the shared DC link
        v_ref = _pq_reference_phase_voltages(s.source_phase_peak_voltage_v, p_sh.frequency_hz, s.disturbance, t)
        m_se = ntuple(3) do ph
            if rt.bypassed
                0.0
            else
                v_pcc = v[rt.pcc_nodes[ph]]
                v_load = v[rt.load_nodes[ph]]
                v_inj_target = v_ref[ph] - v_pcc
                v_inj_meas = v_load - v_pcc
                v_conv_cmd = -(v_inj_target + 0.35 * (v_inj_target - v_inj_meas))
                clamp(v_conv_cmd / half_vdc, -0.92, 0.92)
            end
        end
        ctrl.v_mod_series = m_se
    end
    return nothing
end

function _check_pq_bypass!(rt::_PQRuntime, t::Float64)
    rt.bypassed && return false
    hasproperty(rt.study, :bypass) || return false
    bp = rt.study.bypass
    v = nonlinear_linear_system(rt.network).v
    vdc = v[rt.dc_pos_node] - v[rt.dc_neg_node]
    max_iload = maximum(ph -> abs(rt.load_branches[ph].i_last), 1:3)
    reason = if t >= bp.forced_bypass_time_s
        :forced_bypass
    elseif max_iload > bp.overcurrent_trip_a
        :overcurrent_bypass
    elseif vdc < bp.dc_undervoltage_trip_v
        :dc_undervoltage_bypass
    else
        nothing
    end
    reason === nothing && return false
    for sw in rt.bypass_switches
        sw.close_time_s = t
    end
    rt.bypassed = true
    push!(rt.events, PowerQualityFACTS.PowerQualityFACTSEventRecord(
        t, reason, :series_bypass_switch, true,
        "series bypass switch closed on $(reason)",
    ))
    return true
end

"""
    advance_power_quality_facts!(integrator::PowerQualityFACTSIntegrator)

Advance one fixed timestep of the coupled switching-detailed nonlinear EMT
network with atomic rollback on failure.
"""
function advance_power_quality_facts!(ig::PowerQualityFACTSIntegrator)
    ig.failed && throw(ArgumentError("cannot advance a failed power-quality FACTS integrator"))
    ig.completed && return false
    ig.accepted_step_index >= ig.total_steps && (ig.completed = true; return false)

    rt = ig.runtime
    dt = ig.timestep_s
    t_prev = rt.time_s
    t_next = rt.study.start_time_s + (ig.accepted_step_index + 1) * dt
    backup = deepcopy(rt)

    try
        p_ref_params = rt.study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy ?
            rt.study.shunt_vsc_parameters : rt.study.vsc_parameters
        ctrl_steps = max(1, round(Int, p_ref_params.controller.control_period_s / dt))
        ctrl_tick = div(ig.accepted_step_index, ctrl_steps)
        if ctrl_tick != rt.controller.last_control_tick
            _update_pq_controller!(rt, t_prev, ctrl_steps * dt)
            rt.controller.last_control_tick = ctrl_tick
        end
        bypass_tripped = _check_pq_bypass!(rt, t_prev)
        carrier = _pq_carrier_triangle(t_prev, p_ref_params.carrier_frequency_hz)
        gate_changed = false
        conduction_changed = false
        linear = nonlinear_linear_system(rt.network)
        if rt.shunt_bridge !== nothing
            gate_changed |= _apply_pq_pwm_gates!(
                rt.shunt_bridge, rt.controller.v_mod_shunt, carrier, t_prev, rt.blocked,
            )
            conduction_changed |= _synchronize_pq_bridge_conduction!(
                rt.shunt_bridge, rt.shunt_filter_branches, linear, t_prev, dt,
            )
        end
        if rt.series_bridge !== nothing
            gate_changed |= _apply_pq_pwm_gates!(
                rt.series_bridge, rt.controller.v_mod_series, carrier, t_prev, rt.blocked || rt.bypassed,
            )
            conduction_changed |= _synchronize_pq_bridge_conduction!(
                rt.series_bridge, rt.series_filter_branches, linear, t_prev, dt,
            )
        end

        p_ext_prev, p_diss_prev = _pq_instantaneous_powers(rt, t_prev)
        sem_diss_prev = _pq_semiconductor_dissipated_energy(rt)
        tx_diss_prev = rt.injection_transformer === nothing ?
            0.0 : _phase_shifter_transformer_dissipated_energy(rt.injection_transformer)
        ibatt_prev = rt.battery_current_a

        dist = rt.study.disturbance
        dist_edge = isfinite(dist.start_time_s) && (
            (t_prev < dist.start_time_s <= t_next) || (t_prev < dist.end_time_s <= t_next)
        )
        topo_changed = gate_changed || conduction_changed || bypass_tripped ||
            dist_edge || rt.post_event_damping_pending

        result = advance_nonlinear_step!(
            rt.network,
            t_next,
            dt;
            require_event_root_value=true,
            directed_conduction_events=true,
            discontinuity_treatment=topo_changed ? :two_backward_euler_half_steps : :none,
            discontinuity_reason=topo_changed ? :topology_change : :none,
            declared_endpoint_jump=dist_edge,
            defer_endpoint_gate_events=true,
        )
        result.accepted || throw(something(result.failure))

        rt.post_event_damping_pending =
            result.diagnostics.discontinuity_reason === :localized_event ||
            result.diagnostics.companion_method === :trapezoidal_boundary_event
        rt.last_kcl_residual_a = result.diagnostics.maximum_kcl_residual_a
        rt.time_s = t_next

        # Update battery current & exact trapezoidal State-of-Charge integration
        if rt.battery_branch !== nothing
            ibatt_curr = rt.battery_branch.i_last
            rt.battery_current_a = ibatt_curr
            st = rt.study.storage
            rt.battery_soc = clamp(
                rt.battery_soc - 0.5 * (ibatt_prev + ibatt_curr) * dt / (3600.0 * st.capacity_ah),
                0.0,
                1.0,
            )
        end

        p_ext_next, p_diss_next = _pq_instantaneous_powers(rt, t_next)
        sem_diss_next = _pq_semiconductor_dissipated_energy(rt)
        tx_diss_next = rt.injection_transformer === nothing ?
            0.0 : _phase_shifter_transformer_dissipated_energy(rt.injection_transformer)
        rt.external_energy_j += 0.5 * (p_ext_prev + p_ext_next) * dt
        rt.dissipated_energy_j += 0.5 * (p_diss_prev + p_diss_next) * dt +
            (sem_diss_next - sem_diss_prev) + (tx_diss_next - tx_diss_prev)

        ig.accepted_step_index += 1
        _pq_record_sample!(ig)
        if ig.accepted_step_index >= ig.total_steps
            ig.completed = true
        end
        return true
    catch err
        # Atomic rollback to exact last accepted runtime state
        ig.runtime = backup
        ig.failed = true
        ig.last_failure = sprint(showerror, err)
        rethrow(err)
    end
end

"""Run a prepared power-quality FACTS integrator to `stop_time_s` (or horizon)."""
function run_power_quality_facts!(
    ig::PowerQualityFACTSIntegrator;
    stop_time_s::Union{Nothing,Real}=nothing,
)
    ig.failed && throw(ArgumentError(
        "power-quality FACTS integrator is terminally failed: $(ig.last_failure)",
    ))
    target_step = if stop_time_s === nothing
        ig.total_steps
    else
        t_req = Float64(stop_time_s)
        isfinite(t_req) || throw(ArgumentError("stop_time_s must be finite"))
        t0 = ig.runtime.study.start_time_s
        t_cur = t0 + ig.accepted_step_index * ig.timestep_s
        t_req >= t_cur - 1.0e-12 * max(1.0, abs(t_cur)) || throw(ArgumentError(
            "stop_time_s=$(t_req) precedes current integrator time $(t_cur)",
        ))
        t_req <= ig.runtime.study.stop_time_s + 1.0e-12 * max(1.0, abs(ig.runtime.study.stop_time_s)) ||
            throw(ArgumentError(
                "stop_time_s=$(t_req) exceeds configured study stop_time_s=$(ig.runtime.study.stop_time_s)",
            ))
        raw_steps = (t_req - t0) / ig.timestep_s
        step_idx = round(Int, raw_steps)
        isapprox(raw_steps, step_idx; atol=1.0e-9, rtol=1.0e-9) || throw(ArgumentError(
            "stop_time_s=$(t_req) is not commensurate with start_time_s=$(t0) and timestep_s=$(ig.timestep_s)",
        ))
        step_idx
    end
    while ig.accepted_step_index < target_step && !ig.completed && !ig.failed
        advance_power_quality_facts!(ig)
    end
    return power_quality_facts_trace(ig)
end

function power_quality_facts_trace(ig::PowerQualityFACTSIntegrator)
    n = ig.recorder.write_index
    rec = ig.recorder
    return PowerQualityFACTSTrace(
        rec.time_s[1:n],
        rec.source_voltage_v[:, 1:n],
        rec.pcc_voltage_v[:, 1:n],
        rec.load_voltage_v[:, 1:n],
        rec.injected_voltage_v[:, 1:n],
        rec.source_current_a[:, 1:n],
        rec.load_current_a[:, 1:n],
        rec.shunt_converter_current_a[:, 1:n],
        rec.neutral_source_current_a[1:n],
        rec.neutral_converter_current_a[1:n],
        rec.dc_link_voltage_v[1:n],
        rec.battery_current_a[1:n],
        rec.battery_soc[1:n],
        rec.grid_frequency_hz[1:n],
        rec.shunt_active_power_w[1:n],
        rec.shunt_reactive_power_var[1:n],
        rec.series_active_power_w[1:n],
        rec.stored_energy_j[1:n],
        rec.kcl_residual_a[1:n],
        rec.energy_balance_residual_j[1:n],
        rec.bypassed[1:n],
        n,
    )
end

"""Persist a schema-versioned, SHA-256-verified cold checkpoint for a power-quality FACTS integrator."""
function write_power_quality_facts_checkpoint(
    path::AbstractString,
    ig::PowerQualityFACTSIntegrator,
)
    ig.failed && throw(ArgumentError("refusing to checkpoint a failed power-quality FACTS integrator"))
    payload_io = IOBuffer()
    Serialization.serialize(payload_io, (
        schema=_PQ_FACTS_CHECKPOINT_SCHEMA,
        study_signature=PowerQualityFACTS.power_quality_facts_signature(ig.runtime.study),
        integrator=ig,
    ))
    payload = take!(payload_io)
    digest = SHA.sha256(payload)
    open(path, "w") do io
        write(io, _PQ_FACTS_CHECKPOINT_MAGIC)
        write(io, _PQ_FACTS_CHECKPOINT_SCHEMA)
        write(io, digest)
        write(io, payload)
    end
    return String(path)
end

"""Load and verify a power-quality FACTS cold checkpoint."""
function read_power_quality_facts_checkpoint(
    path::AbstractString;
    expected_study::Union{Nothing,PowerQualityFACTS.AbstractPowerQualityFACTSStudy}=nothing,
)
    bytes = read(path)
    magic_len = length(_PQ_FACTS_CHECKPOINT_MAGIC)
    header_len = magic_len + sizeof(UInt32) + 32
    length(bytes) > header_len || throw(ArgumentError("corrupt or truncated power-quality FACTS checkpoint"))
    bytes[1:magic_len] == _PQ_FACTS_CHECKPOINT_MAGIC ||
        throw(ArgumentError("invalid power-quality FACTS checkpoint magic header"))
    schema = reinterpret(UInt32, bytes[magic_len + 1:magic_len + 4])[1]
    schema == _PQ_FACTS_CHECKPOINT_SCHEMA ||
        throw(ArgumentError("unsupported power-quality FACTS checkpoint schema $(schema)"))
    stored_digest = bytes[magic_len + 5:header_len]
    payload = bytes[header_len + 1:end]
    SHA.sha256(payload) == stored_digest ||
        throw(ArgumentError("power-quality FACTS checkpoint SHA-256 verification failed"))
    obj = Serialization.deserialize(IOBuffer(payload))
    obj.schema == _PQ_FACTS_CHECKPOINT_SCHEMA ||
        throw(ArgumentError("mismatched power-quality FACTS checkpoint payload schema"))
    actual_sig = PowerQualityFACTS.power_quality_facts_signature(obj.integrator.runtime.study)
    obj.study_signature == actual_sig ||
        throw(ArgumentError("power-quality FACTS checkpoint study signature does not match embedded study"))
    if expected_study !== nothing
        expected_sig = PowerQualityFACTS.power_quality_facts_signature(expected_study)
        obj.study_signature == expected_sig ||
            throw(ArgumentError("power-quality FACTS checkpoint study signature does not match expected study"))
    end
    return obj.integrator
end

function execute_general_model_initialization(
    study::PowerQualityFACTS.AbstractPowerQualityFACTSStudy,
    policy::parentmodule(@__MODULE__).ModelInitializationPolicy;
    periodic_warmup_cycles::Int=1,
)
    periodic_warmup_cycles >= 0 || throw(ArgumentError(
        "periodic_warmup_cycles must be nonnegative (got $(periodic_warmup_cycles))",
    ))
    engine = parentmodule(@__MODULE__)
    sel = engine.select_initialization_strategy(
        study;
        strategy=policy.strategy,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
    )
    roles = engine.discover_model_state_roles(study)
    ig = prepare_power_quality_facts(study)
    vsc = study isa PowerQualityFACTS.SwitchingDetailedUPQCStudy ?
        study.shunt_vsc_parameters : study.vsc_parameters
    n_period = max(1, round(Int, inv(vsc.frequency_hz) / ig.timestep_s))
    warmup_steps = if sel.selected_strategy === engine.PeriodicInitialization &&
                      periodic_warmup_cycles > 0
        min(ig.total_steps, periodic_warmup_cycles * min(n_period, 40))
    elseif sel.selected_strategy === engine.SteadyStateInitialization
        min(ig.total_steps, 4)
    else
        0
    end
    for _ in 1:warmup_steps
        advance_power_quality_facts!(ig)
    end
    v = nonlinear_linear_system(ig.runtime.network).v
    status = warmup_steps == 0 ? :transient_start : :warmup_only
    report = (
        family=PowerQualityFACTS.power_quality_facts_family(study),
        strategy=sel.selected_strategy,
        status=status,
        warmup_steps=warmup_steps,
        dc_link_voltage_v=v[ig.runtime.dc_pos_node] - v[ig.runtime.dc_neg_node],
        last_kcl_residual_a=ig.runtime.last_kcl_residual_a,
        signature_sha256=PowerQualityFACTS.power_quality_facts_signature(study),
        periodic_equilibrium_verified=false,
        converged=missing,
        reason=warmup_steps == 0 ?
            "transient start without equilibrium solve" :
            "fixed-step warmup only; full periodic boundary-value shooting is not yet claimed",
    )
    return engine.InitializedModelResult(ig, sel, roles, report)
end

