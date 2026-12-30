export VSCHVDCIntegrator,
       VSCHVDCTrace,
       prepare_vsc_hvdc_system,
       advance_vsc_hvdc_system!,
       run_vsc_hvdc_system!,
       vsc_hvdc_trace,
       write_vsc_hvdc_checkpoint,
       read_vsc_hvdc_checkpoint

const _VSC_HVDC_CHECKPOINT_MAGIC = collect(codeunits("AIMORA-VSC-HVDC-V1"))
const _VSC_HVDC_CHECKPOINT_SCHEMA = UInt32(1)
const _VSC_HVDC_DC_GROUND_BLEED_S = 1.0e-6

struct _HVDCACPhaseSignal
    peak_voltage_v::Float64
    frequency_hz::Float64
    phase_index::Int
end

(sig::_HVDCACPhaseSignal)(t::Float64) =
    sig.peak_voltage_v * sin(2.0 * pi * sig.frequency_hz * t - 2.0 * pi * (sig.phase_index - 1) / 3.0)

mutable struct _HVDCTerminalController
    dc_integral_a::Vector{Float64}
    v_mod::Vector{NTuple{3,Float64}}
    last_control_tick::Int
    control_update_count::Int
    blocked::Bool
    overcurrent_tripped::Bool
end

struct _HVDCBridgeHandle{T,C,D,L}
    topology::T
    controlled::C
    diodes::D
    legs::L
end

struct _HVDCPoleUnit{B}
    bridge::B
    dc_pos_node::Int
    dc_neg_node::Int
    dc_bus_pos_node::Int
    dc_bus_neg_node::Int
    ac_neutral_node::Int
    ac_source_nodes::NTuple{3,Int}
    ac_pcc_nodes::NTuple{3,Int}
    ac_pole_nodes::NTuple{3,Int}
    grid_sources::NTuple{3,Branches.TwoTerminalTheveninSource{_HVDCACPhaseSignal}}
    source_branches::NTuple{3,Branches.SeriesRLBranch}
    filter_branches::NTuple{3,Branches.SeriesRLBranch}
    dc_capacitor::Branches.CapacitorBranch
    smoothing_pos::Branches.SeriesRLBranch
    smoothing_neg::Branches.SeriesRLBranch
end

mutable struct _HVDCLineRuntime
    spec::VSCHVDCSystems.DCLineSegmentSpec
    pos_branches::Vector{Branches.SeriesRLBranch}
    neg_branches::Vector{Branches.SeriesRLBranch}
    ret_branch::Union{Nothing,Branches.SeriesRLBranch}
    shunt_caps::Vector{Branches.CapacitorBranch}
    breaker_pos::Switches.TimeSwitch
    breaker_neg::Switches.TimeSwitch
    arrester_pos::Branches.ConductanceBranch
    arrester_neg::Branches.ConductanceBranch
    trip_requested_time_s::Float64
    tripped::Bool
end

mutable struct _HVDCChopperRuntime
    spec::VSCHVDCSystems.DCChopperSpec
    switch::Switches.TimeSwitch
    resistor::Branches.ConductanceBranch
    active::Bool
    dissipated_energy_j::Float64
end

mutable struct _HVDCRuntime{N,P}
    study::VSCHVDCSystems.SwitchingDetailedVSCHVDCStudy
    network::N
    station_poles::Vector{Vector{P}} # [terminal][pole] (1 for monopole, 2 for bipole)
    controllers::Vector{_HVDCTerminalController}
    dc_lines::Vector{_HVDCLineRuntime}
    choppers::Vector{_HVDCChopperRuntime}
    fault_switch::Union{Nothing,Switches.TimeSwitch}
    fault_resistor::Union{Nothing,Branches.ConductanceBranch}
    time_s::Float64
    external_energy_j::Float64
    dissipated_energy_j::Float64
    initial_stored_energy_j::Float64
    last_kcl_residual_a::Float64
    post_event_damping_pending::Bool
    events::Vector{VSCHVDCSystems.VSCHVDCEventRecord}
end

mutable struct VSCHVDCTrace
    time_s::Vector{Float64}
    terminal_dc_voltage_v::Matrix{Float64} # (n_terminals, n_samples)
    terminal_ac_active_power_w::Matrix{Float64}
    terminal_ac_reactive_power_var::Matrix{Float64}
    terminal_dc_current_a::Matrix{Float64}
    dc_line_current_a::Matrix{Float64} # (n_lines, n_samples)
    metallic_return_current_a::Matrix{Float64}
    breaker_open::BitMatrix # (n_lines, n_samples)
    terminal_blocked::BitMatrix # (n_terminals, n_samples)
    chopper_energy_j::Matrix{Float64} # (max(1, n_choppers), n_samples)
    stored_energy_j::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_balance_residual_j::Vector{Float64}
    write_index::Int
end

function VSCHVDCTrace(nt::Int, nl::Int, nc::Int, samples::Int)
    return VSCHVDCTrace(
        zeros(samples),
        zeros(nt, samples),
        zeros(nt, samples),
        zeros(nt, samples),
        zeros(nt, samples),
        zeros(nl, samples),
        zeros(nl, samples),
        falses(nl, samples),
        falses(nt, samples),
        zeros(max(1, nc), samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        0,
    )
end

mutable struct VSCHVDCIntegrator{R}
    runtime::R
    recorder::VSCHVDCTrace
    timestep_s::Float64
    total_steps::Int
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
end

function _build_hvdc_bridge(
    ac_nodes::NTuple{3,Int},
    dc_pos::Int,
    dc_neg::Int,
    vsc_params::SwitchDetailedVSC.ExtendedVSCParameters,
    semiconductor::ConverterSystems.DetailedConverterSemiconductorParameters,
    start_time_s::Float64,
)
    descriptor = BridgeTopologies.two_level_bridge_topology(collect(ac_nodes), dc_pos, dc_neg)
    turn_off_model = Nonlinear.exponential_turn_off_tail_superposition(semiconductor.provenance)
    controlled = [_switching_detailed_converter_controlled_valve(
        semiconductor,
        descriptor.valve_positions[idx],
        vsc_params.minimum_gate_pulse_width_s,
        start_time_s,
        vsc_params.commutation_dead_time_s,
        false,
        false;
        declared_model=turn_off_model,
    ) for idx in 1:6]
    diodes = [_switching_detailed_converter_freewheel_diode(
        semiconductor,
        descriptor.valve_positions[idx],
        false,
    ) for idx in 1:6]
    foreach(Nonlinear.power_semiconductor_event_localization!, controlled)
    foreach(Nonlinear.power_semiconductor_event_localization!, diodes)
    legs = [Nonlinear.PowerSemiconductorBridgeLeg(
        controlled[2 * k - 1],
        controlled[2 * k];
        commutation_dead_time_s=vsc_params.commutation_dead_time_s,
    ) for k in 1:3]
    topology = Nonlinear.PowerSemiconductorBridgeTopology(
        descriptor, controlled; bridge_legs=legs,
    )
    return _HVDCBridgeHandle(topology, controlled, diodes, legs)
end

function _hvdc_carrier(t::Float64, fc::Float64)
    ph = mod(t * fc, 1.0)
    return ph <= 0.5 ? (4.0 * ph - 1.0) : (3.0 - 4.0 * ph)
end

function _apply_hvdc_gates_and_sync!(
    pole::_HVDCPoleUnit,
    mod_sig::NTuple{3,Float64},
    carrier::Float64,
    blocked::Bool,
    linear::Nodal.NodalSystem,
    time_s::Float64,
    dt::Float64,
)
    b = pole.bridge
    prev_applied = BitVector(v.gate_driver.applied_on for v in b.controlled)
    req = falses(6)
    if !blocked
        for ph in 1:3
            u_cmd = clamp(mod_sig[ph], -0.95, 0.95) >= carrier
            req[2 * ph - 1] = u_cmd
            req[2 * ph] = !u_cmd
        end
    end
    Nonlinear.request_power_semiconductor_topology_gates!(b.topology, req, time_s)
    Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(b.topology, time_s; defer_conduction=true)
    gate_changed = prev_applied != BitVector(v.gate_driver.applied_on for v in b.controlled)

    ctrl_target = falses(6)
    diode_target = falses(6)
    tol = maximum(v.holding_current for v in (b.controlled..., b.diodes...))
    for ph in 1:3
        u, l = 2 * ph - 1, 2 * ph
        i_ph = pole.filter_branches[ph].i_last
        u_on = b.controlled[u].gate_driver.applied_on
        l_on = b.controlled[l].gate_driver.applied_on
        if u_on && i_ph >= -tol
            ctrl_target[u] = true
        elseif l_on && i_ph <= tol
            ctrl_target[l] = true
        elseif i_ph > tol
            diode_target[l] = true
        elseif i_ph < -tol
            diode_target[u] = true
        elseif u_on
            ctrl_target[u] = true
        elseif l_on
            ctrl_target[l] = true
        end
    end
    cond_changed = false
    for idx in 1:6
        cond_changed |= _set_full_bridge_device_state!(b.controlled[idx], ctrl_target[idx], time_s)
        cond_changed |= _set_full_bridge_device_state!(b.diodes[idx], diode_target[idx], time_s)
    end
    if cond_changed
        Branches.refresh_accepted_dependents!(b.topology, linear.v, dt)
    end
    return gate_changed || cond_changed
end

function _hvdc_stored_energy(rt::_HVDCRuntime)
    v = nonlinear_linear_system(rt.network).v
    e = 0.0
    for poles in rt.station_poles
        for pu in poles
            e += 0.5 * pu.dc_capacitor.c * Branches.branch_voltage(v, pu.dc_capacitor.a, pu.dc_capacitor.b)^2
            for b in pu.source_branches
                e += 0.5 * b.l * b.i_last^2
            end
            for b in pu.filter_branches
                e += 0.5 * b.l * b.i_last^2
            end
            e += 0.5 * pu.smoothing_pos.l * pu.smoothing_pos.i_last^2
            e += 0.5 * pu.smoothing_neg.l * pu.smoothing_neg.i_last^2
        end
    end
    for l in rt.dc_lines
        for b in l.pos_branches
            e += 0.5 * b.l * b.i_last^2
        end
        for b in l.neg_branches
            e += 0.5 * b.l * b.i_last^2
        end
        if l.ret_branch !== nothing
            e += 0.5 * l.ret_branch.l * l.ret_branch.i_last^2
        end
        for c in l.shunt_caps
            e += 0.5 * c.c * Branches.branch_voltage(v, c.a, c.b)^2
        end
    end
    return e
end

function _hvdc_semiconductor_energy(rt::_HVDCRuntime)
    e = 0.0
    for poles in rt.station_poles
        for pu in poles
            for dev in (pu.bridge.controlled..., pu.bridge.diodes...)
                e += dev.semiconductor_dissipated_energy_j + dev.snubber.dissipated_energy_j
            end
        end
    end
    return e
end

function _hvdc_instantaneous_powers(rt::_HVDCRuntime, t::Float64)
    v = nonlinear_linear_system(rt.network).v
    p_ext = 0.0
    p_diss = 0.0
    for poles in rt.station_poles
        for pu in poles
            for src in pu.grid_sources
                vs = src.value(t)
                vab = Branches.branch_voltage(v, src.a, src.b)
                is = src.g * (vs - vab)
                p_ext += vs * is
                p_diss += is^2 / src.g
            end
            for b in pu.source_branches
                p_diss += b.r * b.i_last^2
            end
            for b in pu.filter_branches
                p_diss += b.r * b.i_last^2
            end
            p_diss += pu.smoothing_pos.r * pu.smoothing_pos.i_last^2
            p_diss += pu.smoothing_neg.r * pu.smoothing_neg.i_last^2
            p_diss += _VSC_HVDC_DC_GROUND_BLEED_S * (v[pu.dc_pos_node]^2 + v[pu.dc_neg_node]^2)
            if pu.ac_neutral_node > 0
                p_diss += _VSC_HVDC_DC_GROUND_BLEED_S * v[pu.ac_neutral_node]^2
            end
        end
    end
    for l in rt.dc_lines
        for b in l.pos_branches
            p_diss += b.r * b.i_last^2
        end
        for b in l.neg_branches
            p_diss += b.r * b.i_last^2
        end
        if l.ret_branch !== nothing
            p_diss += l.ret_branch.r * l.ret_branch.i_last^2
        end
        for sw in (l.breaker_pos, l.breaker_neg)
            vsw = Branches.branch_voltage(v, sw.a, sw.b)
            p_diss += Switches.switch_conductance(sw, t) * vsw^2
        end
        for arr in (l.arrester_pos, l.arrester_neg)
            varr = Branches.branch_voltage(v, arr.a, arr.b)
            p_diss += arr.g * varr^2
        end
    end
    for ch in rt.choppers
        vsw = Branches.branch_voltage(v, ch.switch.a, ch.switch.b)
        vr = Branches.branch_voltage(v, ch.resistor.a, ch.resistor.b)
        p_diss += Switches.switch_conductance(ch.switch, t) * vsw^2 + ch.resistor.g * vr^2
    end
    if rt.fault_switch !== nothing && rt.fault_resistor !== nothing
        vsw = Branches.branch_voltage(v, rt.fault_switch.a, rt.fault_switch.b)
        vr = Branches.branch_voltage(v, rt.fault_resistor.a, rt.fault_resistor.b)
        p_diss += Switches.switch_conductance(rt.fault_switch, t) * vsw^2 + rt.fault_resistor.g * vr^2
    end
    return (p_ext, p_diss)
end

function _hvdc_record_sample!(ig::VSCHVDCIntegrator)
    rt = ig.runtime
    rec = ig.recorder
    k = ig.accepted_step_index + 1
    v = nonlinear_linear_system(rt.network).v
    rec.time_s[k] = rt.time_s
    for (ti, poles) in enumerate(rt.station_poles)
        vdc_tot = sum(v[pu.dc_bus_pos_node] - v[pu.dc_bus_neg_node] for pu in poles)
        p_ac = 0.0
        q_ac = 0.0
        for pu in poles
            vn = pu.ac_neutral_node == 0 ? 0.0 : v[pu.ac_neutral_node]
            va, vb, vc = v[pu.ac_pcc_nodes[1]] - vn, v[pu.ac_pcc_nodes[2]] - vn, v[pu.ac_pcc_nodes[3]] - vn
            ia, ib, ic = pu.filter_branches[1].i_last, pu.filter_branches[2].i_last, pu.filter_branches[3].i_last
            # Positive active power entering converter from AC into DC grid (-filter current)
            p_ac += -(va * ia + vb * ib + vc * ic)
            q_ac += ((vb - vc) * ia + (vc - va) * ib + (va - vb) * ic) / sqrt(3.0)
        end
        rec.terminal_dc_voltage_v[ti, k] = vdc_tot
        rec.terminal_ac_active_power_w[ti, k] = p_ac
        rec.terminal_ac_reactive_power_var[ti, k] = q_ac
        rec.terminal_dc_current_a[ti, k] = poles[1].smoothing_pos.i_last
        rec.terminal_blocked[ti, k] = rt.controllers[ti].blocked
    end
    for (li, l) in enumerate(rt.dc_lines)
        rec.dc_line_current_a[li, k] = l.pos_branches[1].i_last
        rec.metallic_return_current_a[li, k] = l.ret_branch === nothing ? 0.0 : l.ret_branch.i_last
        rec.breaker_open[li, k] = l.tripped
    end
    for (ci, ch) in enumerate(rt.choppers)
        rec.chopper_energy_j[ci, k] = ch.dissipated_energy_j
    end
    stored = _hvdc_stored_energy(rt)
    rec.stored_energy_j[k] = stored
    rec.kcl_residual_a[k] = rt.last_kcl_residual_a
    rec.energy_balance_residual_j[k] =
        rt.external_energy_j - rt.dissipated_energy_j - (stored - rt.initial_stored_energy_j)
    rec.write_index = k
    return ig
end

"""
    prepare_vsc_hvdc_system(study::SwitchingDetailedVSCHVDCStudy)

Construct a coupled switching-detailed point-to-point (monopole or bipole) or
multiterminal VSC-HVDC EMT integrator bound to the active solver backend.
"""
function prepare_vsc_hvdc_system(study::VSCHVDCSystems.SwitchingDetailedVSCHVDCStudy)
    engine = parentmodule(@__MODULE__)
    engine.solver_available() || throw(engine.SolverUnavailableError(
        :vsc_hvdc_emt,
        "switching-detailed VSC-HVDC execution requires an active AIMORA solver backend",
    ))

    is_bipole = study.pole_topology === VSCHVDCSystems.BipoleMetallicReturnHVDC
    poles_per_station = is_bipole ? 2 : 1
    nt = length(study.terminals)
    vdc_pole_nom = is_bipole ? 0.5 * study.nominal_dc_voltage_v : study.nominal_dc_voltage_v

    next_node = 0
    alloc_node() = (next_node += 1; next_node)

    elements = Any[]
    nonlinear_devices = Any[]
    station_poles = Vector{Vector{_HVDCPoleUnit}}(undef, nt)
    station_dc_pos = zeros(Int, nt)
    station_dc_neg = zeros(Int, nt)
    station_dc_ret = zeros(Int, nt)
    init_v = Dict{Int,Float64}()

    for (ti, term) in enumerate(study.terminals)
        p = term.vsc_parameters
        bus_pos = alloc_node()
        bus_neg = alloc_node()
        bus_ret = is_bipole ? alloc_node() : 0
        station_dc_pos[ti] = bus_pos
        station_dc_neg[ti] = bus_neg
        station_dc_ret[ti] = bus_ret
        if is_bipole
            init_v[bus_pos] = vdc_pole_nom
            init_v[bus_ret] = 0.0
            init_v[bus_neg] = -vdc_pole_nom
            push!(elements, Branches.ConductanceBranch(bus_ret, 0, 1.0e-3))
        else
            init_v[bus_pos] = 0.5 * vdc_pole_nom
            init_v[bus_neg] = -0.5 * vdc_pole_nom
        end

        poles = _HVDCPoleUnit[]
        for pi in 1:poles_per_station
            dc_p = alloc_node()
            dc_n = alloc_node()
            ext_p = is_bipole ? (pi == 1 ? bus_pos : bus_ret) : bus_pos
            ext_n = is_bipole ? (pi == 1 ? bus_ret : bus_neg) : bus_neg
            init_v[dc_p] = init_v[ext_p]
            init_v[dc_n] = init_v[ext_n]

            ac_neut = is_bipole ? alloc_node() : 0
            v_mid = 0.5 * (init_v[dc_p] + init_v[dc_n])
            if ac_neut > 0
                init_v[ac_neut] = v_mid
                push!(elements, Branches.ConductanceBranch(ac_neut, 0, _VSC_HVDC_DC_GROUND_BLEED_S))
            end
            ac_src = (alloc_node(), alloc_node(), alloc_node())
            ac_pcc = (alloc_node(), alloc_node(), alloc_node())
            ac_pol = (alloc_node(), alloc_node(), alloc_node())

            bundle = _build_hvdc_bridge(
                ac_pol, dc_p, dc_n, p, study.detailed_semiconductor, study.start_time_s,
            )
            dc_cap = Branches.CapacitorBranch(dc_p, dc_n, term.dc_capacitance_f, 0.0, vdc_pole_nom, 0.0)
            sm_pos = Branches.SeriesRLBranch(
                dc_p, ext_p, term.dc_smoothing_reactor_resistance_ohm, term.dc_smoothing_reactor_h,
            )
            sm_neg = Branches.SeriesRLBranch(
                dc_n, ext_n, term.dc_smoothing_reactor_resistance_ohm, term.dc_smoothing_reactor_h,
            )
            grid_sources = ntuple(3) do ph
                sig = _HVDCACPhaseSignal(term.ac_source_phase_peak_voltage_v, term.ac_frequency_hz, ph)
                Branches.TwoTerminalTheveninSource(ac_src[ph], ac_neut, inv(term.ac_source_resistance_ohm), sig)
            end
            src_branches = ntuple(3) do ph
                Branches.SeriesRLBranch(ac_src[ph], ac_pcc[ph], 0.05, term.ac_source_inductance_h)
            end
            flt_branches = ntuple(3) do ph
                Branches.SeriesRLBranch(
                    ac_pol[ph], ac_pcc[ph],
                    p.filter.converter_resistance_ohm, p.filter.converter_inductance_h,
                )
            end
            for ph in 1:3
                v0 = v_mid + grid_sources[ph].value(study.start_time_s)
                init_v[ac_src[ph]] = v0
                init_v[ac_pcc[ph]] = v0
                init_v[ac_pol[ph]] = v0
            end
            push!(elements,
                bundle.topology, dc_cap, sm_pos, sm_neg,
                grid_sources..., src_branches..., flt_branches...,
                Branches.ConductanceBranch(dc_p, 0, _VSC_HVDC_DC_GROUND_BLEED_S),
                Branches.ConductanceBranch(dc_n, 0, _VSC_HVDC_DC_GROUND_BLEED_S),
            )
            append!(nonlinear_devices, bundle.controlled)
            append!(nonlinear_devices, bundle.diodes)
            push!(poles, _HVDCPoleUnit(
                bundle, dc_p, dc_n, ext_p, ext_n, ac_neut, ac_src, ac_pcc, ac_pol,
                grid_sources, src_branches, flt_branches, dc_cap, sm_pos, sm_neg,
            ))
        end
        station_poles[ti] = poles
    end

    # Build explicit DC line segments with pi-section RL-C + native TimeSwitch DC breakers
    dc_line_runtimes = _HVDCLineRuntime[]
    for lspec in study.dc_lines
        i, j = lspec.from_terminal, lspec.to_terminal
        p_from, p_to = station_dc_pos[i], station_dc_pos[j]
        n_from, n_to = station_dc_neg[i], station_dc_neg[j]

        # Breaker node + current-limiting inductor + pi-section line
        p_brk = alloc_node()
        n_brk = alloc_node()
        init_v[p_brk] = init_v[p_from]
        init_v[n_brk] = init_v[n_from]

        brk_pos = Switches.TimeSwitch(
            p_from, p_brk;
            close_time_s=Inf, open_time_s=Inf, initially_closed=true,
            on_conductance=lspec.breaker_on_conductance_s,
            off_conductance=lspec.breaker_off_conductance_s,
        )
        brk_neg = Switches.TimeSwitch(
            n_from, n_brk;
            close_time_s=Inf, open_time_s=Inf, initially_closed=true,
            on_conductance=lspec.breaker_on_conductance_s,
            off_conductance=lspec.breaker_off_conductance_s,
        )
        # Parallel surge-arrester / snubber energy absorption path across breaker
        arr_pos = Branches.ConductanceBranch(p_from, p_brk, inv(lspec.arrester_clamp_resistance_ohm * 1.0e3))
        arr_neg = Branches.ConductanceBranch(n_from, n_brk, inv(lspec.arrester_clamp_resistance_ohm * 1.0e3))

        pos_rl = Branches.SeriesRLBranch(
            p_brk, p_to, lspec.resistance_ohm, lspec.inductance_h + lspec.current_limiting_inductance_h,
        )
        neg_rl = Branches.SeriesRLBranch(
            n_brk, n_to, lspec.resistance_ohm, lspec.inductance_h + lspec.current_limiting_inductance_h,
        )
        c_half = 0.5 * lspec.shunt_capacitance_f
        cap_from = Branches.CapacitorBranch(p_brk, n_brk, c_half, 0.0, init_v[p_brk] - init_v[n_brk], 0.0)
        cap_to = Branches.CapacitorBranch(p_to, n_to, c_half, 0.0, init_v[p_to] - init_v[n_to], 0.0)
        ret_rl = if is_bipole
            Branches.SeriesRLBranch(
                station_dc_ret[i], station_dc_ret[j],
                lspec.return_resistance_ohm, lspec.return_inductance_h,
            )
        else
            nothing
        end
        push!(elements, brk_pos, brk_neg, arr_pos, arr_neg, pos_rl, neg_rl, cap_from, cap_to)
        ret_rl !== nothing && push!(elements, ret_rl)
        push!(dc_line_runtimes, _HVDCLineRuntime(
            lspec, [pos_rl], [neg_rl], ret_rl, [cap_from, cap_to],
            brk_pos, brk_neg, arr_pos, arr_neg, Inf, false,
        ))
    end

    # Build DC choppers with explicit switch + braking resistor
    chopper_runtimes = _HVDCChopperRuntime[]
    for cspec in study.choppers
        ti = cspec.terminal_index
        mid = alloc_node()
        init_v[mid] = init_v[station_dc_neg[ti]]
        sw = Switches.TimeSwitch(
            station_dc_pos[ti], mid;
            close_time_s=Inf, open_time_s=Inf, initially_closed=false,
            on_conductance=1.0e3, off_conductance=cspec.off_conductance_s,
        )
        res = Branches.ConductanceBranch(mid, station_dc_neg[ti], inv(cspec.braking_resistance_ohm))
        push!(elements, sw, res)
        push!(chopper_runtimes, _HVDCChopperRuntime(cspec, sw, res, false, 0.0))
    end

    # Build optional DC fault branch (pole-to-pole or pole-to-ground)
    fault_sw = nothing
    fault_res = nothing
    if isfinite(study.dc_fault.fault_time_s)
        ti = study.dc_fault.target_terminal
        f_a = station_dc_pos[ti]
        f_b = study.dc_fault.pole_to_pole ? station_dc_neg[ti] : 0
        f_mid = alloc_node()
        init_v[f_mid] = f_b == 0 ? 0.0 : init_v[f_b]
        fault_sw = Switches.TimeSwitch(
            f_a, f_mid;
            close_time_s=study.dc_fault.fault_time_s,
            open_time_s=study.dc_fault.clear_time_s,
            initially_closed=false,
            on_conductance=1.0e3,
            off_conductance=1.0e-7,
        )
        fault_res = Branches.ConductanceBranch(f_mid, f_b, inv(study.dc_fault.fault_resistance_ohm))
        push!(elements, fault_sw, fault_res)
    end

    linear = Nodal.NodalSystem(next_node, elements)
    for (node, val) in init_v
        linear.v[node] = val
    end
    for dev in nonlinear_devices
        Nonlinear.initialize_power_semiconductor_junction_state!(
            dev, Branches.branch_voltage(linear.v, dev.a, dev.b),
        )
    end
    max_ilim = maximum(t -> t.vsc_parameters.current_limit_a, study.terminals)
    network = NonlinearNodalSystem(
        linear,
        Tuple(nonlinear_devices);
        scales=NonlinearNetworkScales(
            next_node, 0;
            nominal_voltage_v=study.nominal_dc_voltage_v,
            nominal_current_a=max_ilim,
        ),
    )

    controllers = [
        _HVDCTerminalController(
            zeros(Float64, length(station_poles[ti])),
            fill((0.0, 0.0, 0.0), length(station_poles[ti])),
            -1,
            0,
            false,
            false,
        ) for ti in 1:nt
    ]
    rt = _HVDCRuntime(
        study, network, station_poles, controllers, dc_line_runtimes, chopper_runtimes,
        fault_sw, fault_res, study.start_time_s, 0.0, 0.0, 0.0, 0.0, true,
        VSCHVDCSystems.VSCHVDCEventRecord[],
    )
    rt.initial_stored_energy_j = _hvdc_stored_energy(rt)
    total_steps = round(Int, (study.stop_time_s - study.start_time_s) / study.timestep_s)
    rec = VSCHVDCTrace(nt, length(study.dc_lines), length(study.choppers), total_steps + 1)
    ig = VSCHVDCIntegrator(rt, rec, study.timestep_s, total_steps, 0, false, false, nothing)
    _hvdc_record_sample!(ig)
    return ig
end

function _update_hvdc_protection!(rt::_HVDCRuntime, t::Float64)
    v = nonlinear_linear_system(rt.network).v
    topo_changed = false

    # 1. Terminal scheduled/overcurrent block and deblock protection (runs every step)
    for (ti, term) in enumerate(rt.study.terminals)
        ctrl = rt.controllers[ti]
        poles = rt.station_poles[ti]
        max_iac = maximum(pu -> maximum(b -> abs(b.i_last), pu.filter_branches), poles)
        max_idc = maximum(pu -> max(abs(pu.smoothing_pos.i_last), abs(pu.smoothing_neg.i_last)), poles)

        if !ctrl.blocked && (t >= term.block_time_s && t < term.deblock_time_s)
            ctrl.blocked = true
            topo_changed = true
            push!(rt.events, VSCHVDCSystems.VSCHVDCEventRecord(
                t, :terminal_block, term.identity, true, "scheduled converter block",
            ))
        elseif !ctrl.blocked && !ctrl.overcurrent_tripped && max(max_iac, max_idc) > term.overcurrent_block_a
            ctrl.blocked = true
            ctrl.overcurrent_tripped = true
            topo_changed = true
            push!(rt.events, VSCHVDCSystems.VSCHVDCEventRecord(
                t, :overcurrent_block, term.identity, true, "converter overcurrent block",
            ))
        elseif ctrl.blocked && !ctrl.overcurrent_tripped && isfinite(term.deblock_time_s) && t >= term.deblock_time_s
            ctrl.blocked = false
            topo_changed = true
            push!(rt.events, VSCHVDCSystems.VSCHVDCEventRecord(
                t, :terminal_deblock, term.identity, true, "scheduled converter deblock/restart",
            ))
        end
    end

    # 2. Selective DC circuit breakers (mechanical / solid-state / hybrid opening delay)
    for l in rt.dc_lines
        l.tripped && continue
        i_line = max(abs(l.pos_branches[1].i_last), abs(l.neg_branches[1].i_last))
        if !isfinite(l.trip_requested_time_s) &&
           (t >= l.spec.forced_trip_time_s || i_line > l.spec.breaker_overcurrent_trip_a)
            l.trip_requested_time_s = t
            push!(rt.events, VSCHVDCSystems.VSCHVDCEventRecord(
                t, :dc_breaker_trip_detected, l.spec.identity, true,
                "DC breaker ($(l.spec.breaker_technology)) detected trip condition at I=$(round(i_line; digits=2)) A",
            ))
        end
        if isfinite(l.trip_requested_time_s) && t >= l.trip_requested_time_s + l.spec.breaker_opening_delay_s
            l.breaker_pos.open_time_s = t
            l.breaker_neg.open_time_s = t
            l.tripped = true
            topo_changed = true
            push!(rt.events, VSCHVDCSystems.VSCHVDCEventRecord(
                t, :dc_breaker_opened, l.spec.identity, true,
                "DC breaker ($(l.spec.breaker_technology)) opened after $(l.spec.breaker_opening_delay_s) s delay",
            ))
        end
    end

    # 3. Dynamic braking choppers with hysteresis
    for ch in rt.choppers
        ti = ch.spec.terminal_index
        poles = rt.station_poles[ti]
        vdc_tot = sum(v[pu.dc_bus_pos_node] - v[pu.dc_bus_neg_node] for pu in poles)
        if !ch.active && vdc_tot >= ch.spec.turn_on_voltage_v
            ch.switch.close_time_s = t
            ch.switch.open_time_s = Inf
            ch.active = true
            topo_changed = true
            push!(rt.events, VSCHVDCSystems.VSCHVDCEventRecord(
                t, :dc_chopper_activated, rt.study.terminals[ti].identity, true,
                "DC braking chopper engaged at Vdc=$(round(vdc_tot; digits=2)) V",
            ))
        elseif ch.active && vdc_tot <= ch.spec.turn_off_voltage_v
            ch.switch.open_time_s = t
            ch.active = false
            topo_changed = true
            push!(rt.events, VSCHVDCSystems.VSCHVDCEventRecord(
                t, :dc_chopper_deactivated, rt.study.terminals[ti].identity, true,
                "DC braking chopper disengaged at Vdc=$(round(vdc_tot; digits=2)) V",
            ))
        end
    end

    return topo_changed
end

function _update_hvdc_terminal_controller!(rt::_HVDCRuntime, ti::Int, t::Float64, ctrl_dt::Float64)
    v = nonlinear_linear_system(rt.network).v
    term = rt.study.terminals[ti]
    ctrl = rt.controllers[ti]
    poles = rt.station_poles[ti]
    n_poles = length(poles)
    vdc_ref_pole = term.dc_voltage_reference_v / n_poles
    p_rated_pole = term.vsc_parameters.rated_power_va / n_poles
    theta = 2.0 * pi * term.ac_frequency_hz * t
    s0, s1, s2 = sin(theta), sin(theta - 2.0 * pi / 3.0), sin(theta - 4.0 * pi / 3.0)
    c0, c1, c2 = cos(theta), cos(theta - 2.0 * pi / 3.0), cos(theta - 4.0 * pi / 3.0)

    # Control each pole independently from its own DC bus voltage, AC PCC voltages, and filter currents
    for (pi_idx, pu) in enumerate(poles)
        vdc_pole = max(v[pu.dc_bus_pos_node] - v[pu.dc_bus_neg_node], 100.0)
        half_vdc_pole = max(0.5 * (v[pu.dc_pos_node] - v[pu.dc_neg_node]), 50.0)
        v_neut = pu.ac_neutral_node == 0 ? 0.0 : v[pu.ac_neutral_node]
        vp1 = v[pu.ac_pcc_nodes[1]] - v_neut
        vp2 = v[pu.ac_pcc_nodes[2]] - v_neut
        vp3 = v[pu.ac_pcc_nodes[3]] - v_neut
        vd = (2.0 / 3.0) * (vp1 * s0 + vp2 * s1 + vp3 * s2)
        vq = (2.0 / 3.0) * (vp1 * c0 + vp2 * c1 + vp3 * c2)
        v_mag = max(hypot(vd, vq), 50.0)

        p_per_pole = if term.control_mode === VSCHVDCSystems.DCVoltageRegulatingTerminal
            vdc_err = vdc_ref_pole - vdc_pole
            ctrl.dc_integral_a[pi_idx] = clamp(
                ctrl.dc_integral_a[pi_idx] + 120.0 * vdc_err * ctrl_dt,
                -p_rated_pole,
                p_rated_pole,
            )
            clamp(400.0 * vdc_err + ctrl.dc_integral_a[pi_idx], -0.9 * p_rated_pole, 0.9 * p_rated_pole)
        elseif term.control_mode === VSCHVDCSystems.DCVoltageDroopTerminal
            clamp(
                (term.active_power_reference_w / n_poles) - term.dc_droop_gain_w_per_v * (vdc_pole - vdc_ref_pole),
                -0.9 * p_rated_pole,
                0.9 * p_rated_pole,
            )
        else
            clamp(term.active_power_reference_w / n_poles, -0.9 * p_rated_pole, 0.9 * p_rated_pole)
        end

        q_per_pole = term.reactive_power_reference_var / n_poles
        id_ref = clamp(-(2.0 / 3.0) * p_per_pole / v_mag, -0.85 * term.vsc_parameters.current_limit_a, 0.85 * term.vsc_parameters.current_limit_a)
        iq_ref = clamp(-(2.0 / 3.0) * q_per_pole / v_mag, -0.85 * term.vsc_parameters.current_limit_a, 0.85 * term.vsc_parameters.current_limit_a)
        i_ref = (id_ref * s0 + iq_ref * c0, id_ref * s1 + iq_ref * c1, id_ref * s2 + iq_ref * c2)
        ctrl.v_mod[pi_idx] = ntuple(3) do ph
            if term.control_mode === VSCHVDCSystems.GridFormingACVoltageTerminal
                v_ref_ph = term.ac_source_phase_peak_voltage_v * sin(theta - 2.0 * pi * (ph - 1) / 3.0)
                clamp(v_ref_ph / half_vdc_pole, -0.92, 0.92)
            else
                i_sh = pu.filter_branches[ph].i_last
                v_cmd = (v[pu.ac_pcc_nodes[ph]] - v_neut) + 10.0 * (i_ref[ph] - i_sh)
                clamp(v_cmd / half_vdc_pole, -0.92, 0.92)
            end
        end
    end
    ctrl.control_update_count += 1
    return nothing
end

"""Advance a switching-detailed VSC-HVDC integrator by one fixed timestep with atomic rollback."""
function advance_vsc_hvdc_system!(ig::VSCHVDCIntegrator)
    ig.failed && throw(ArgumentError("cannot advance a failed VSC-HVDC integrator"))
    ig.completed && return false
    ig.accepted_step_index >= ig.total_steps && (ig.completed = true; return false)

    rt = ig.runtime
    dt = ig.timestep_s
    t_prev = rt.time_s
    t_next = rt.study.start_time_s + (ig.accepted_step_index + 1) * dt
    backup = deepcopy(rt)

    try
        # Protection and chopper checks run every step for fast DC fault selectivity;
        # each terminal's sampled controller runs strictly on its own control_period_s tick.
        prot_changed = _update_hvdc_protection!(rt, t_prev)
        for (ti, term) in enumerate(rt.study.terminals)
            ctrl = rt.controllers[ti]
            ctrl_steps = max(1, round(Int, term.vsc_parameters.controller.control_period_s / dt))
            ctrl_tick = div(ig.accepted_step_index, ctrl_steps)
            if ctrl_tick != ctrl.last_control_tick
                _update_hvdc_terminal_controller!(rt, ti, t_prev, ctrl_steps * dt)
                ctrl.last_control_tick = ctrl_tick
            end
        end

        linear = nonlinear_linear_system(rt.network)
        gate_or_cond_changed = false
        for (ti, poles) in enumerate(rt.station_poles)
            fc = rt.study.terminals[ti].vsc_parameters.carrier_frequency_hz
            car = _hvdc_carrier(t_prev, fc)
            ctrl = rt.controllers[ti]
            for (pi_idx, pu) in enumerate(poles)
                gate_or_cond_changed |= _apply_hvdc_gates_and_sync!(
                    pu, ctrl.v_mod[pi_idx], car, ctrl.blocked, linear, t_prev, dt,
                )
            end
        end

        p_ext_prev, p_diss_prev = _hvdc_instantaneous_powers(rt, t_prev)
        sem_prev = _hvdc_semiconductor_energy(rt)
        v_prev = nonlinear_linear_system(rt.network).v
        ch_p_prev = [ch.resistor.g * Branches.branch_voltage(v_prev, ch.resistor.a, ch.resistor.b)^2 for ch in rt.choppers]

        flt = rt.study.dc_fault
        fault_edge = isfinite(flt.fault_time_s) && (
            (t_prev < flt.fault_time_s <= t_next) || (t_prev < flt.clear_time_s <= t_next)
        )
        topo_changed = prot_changed || gate_or_cond_changed || fault_edge || rt.post_event_damping_pending

        result = advance_nonlinear_step!(
            rt.network,
            t_next,
            dt;
            require_event_root_value=true,
            directed_conduction_events=true,
            discontinuity_treatment=topo_changed ? :two_backward_euler_half_steps : :none,
            discontinuity_reason=topo_changed ? :topology_change : :none,
            declared_endpoint_jump=fault_edge,
            defer_endpoint_gate_events=true,
        )
        result.accepted || throw(something(result.failure))

        rt.post_event_damping_pending =
            result.diagnostics.discontinuity_reason === :localized_event ||
            result.diagnostics.companion_method === :trapezoidal_boundary_event
        rt.last_kcl_residual_a = result.diagnostics.maximum_kcl_residual_a
        rt.time_s = t_next

        v_next = nonlinear_linear_system(rt.network).v
        for (ci, ch) in enumerate(rt.choppers)
            p_ch_next = ch.resistor.g * Branches.branch_voltage(v_next, ch.resistor.a, ch.resistor.b)^2
            ch.dissipated_energy_j += 0.5 * (ch_p_prev[ci] + p_ch_next) * dt
        end

        p_ext_next, p_diss_next = _hvdc_instantaneous_powers(rt, t_next)
        sem_next = _hvdc_semiconductor_energy(rt)
        rt.external_energy_j += 0.5 * (p_ext_prev + p_ext_next) * dt
        rt.dissipated_energy_j += 0.5 * (p_diss_prev + p_diss_next) * dt + (sem_next - sem_prev)

        ig.accepted_step_index += 1
        _hvdc_record_sample!(ig)
        if ig.accepted_step_index >= ig.total_steps
            ig.completed = true
        end
        return true
    catch err
        ig.runtime = backup
        ig.failed = true
        ig.last_failure = sprint(showerror, err)
        rethrow(err)
    end
end

function run_vsc_hvdc_system!(ig::VSCHVDCIntegrator; stop_time_s::Union{Nothing,Real}=nothing)
    ig.failed && throw(ArgumentError(
        "VSC-HVDC integrator is terminally failed: $(ig.last_failure)",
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
        advance_vsc_hvdc_system!(ig)
    end
    return vsc_hvdc_trace(ig)
end

function vsc_hvdc_trace(ig::VSCHVDCIntegrator)
    n = ig.recorder.write_index
    rec = ig.recorder
    return VSCHVDCTrace(
        rec.time_s[1:n],
        rec.terminal_dc_voltage_v[:, 1:n],
        rec.terminal_ac_active_power_w[:, 1:n],
        rec.terminal_ac_reactive_power_var[:, 1:n],
        rec.terminal_dc_current_a[:, 1:n],
        rec.dc_line_current_a[:, 1:n],
        rec.metallic_return_current_a[:, 1:n],
        rec.breaker_open[:, 1:n],
        rec.terminal_blocked[:, 1:n],
        rec.chopper_energy_j[:, 1:n],
        rec.stored_energy_j[1:n],
        rec.kcl_residual_a[1:n],
        rec.energy_balance_residual_j[1:n],
        ig.accepted_step_index,
    )
end

function write_vsc_hvdc_checkpoint(path::AbstractString, ig::VSCHVDCIntegrator)
    ig.failed && throw(ArgumentError("refusing to checkpoint a failed VSC-HVDC integrator"))
    io = IOBuffer()
    Serialization.serialize(io, (
        schema=_VSC_HVDC_CHECKPOINT_SCHEMA,
        signature=VSCHVDCSystems.vsc_hvdc_signature(ig.runtime.study),
        integrator=ig,
    ))
    payload = take!(io)
    digest = SHA.sha256(payload)
    open(path, "w") do f
        write(f, _VSC_HVDC_CHECKPOINT_MAGIC)
        write(f, _VSC_HVDC_CHECKPOINT_SCHEMA)
        write(f, digest)
        write(f, payload)
    end
    return String(path)
end

function read_vsc_hvdc_checkpoint(
    path::AbstractString;
    expected_study::Union{Nothing,VSCHVDCSystems.SwitchingDetailedVSCHVDCStudy}=nothing,
)
    bytes = read(path)
    mlen = length(_VSC_HVDC_CHECKPOINT_MAGIC)
    hlen = mlen + sizeof(UInt32) + 32
    length(bytes) > hlen || throw(ArgumentError("corrupt or truncated VSC-HVDC checkpoint"))
    bytes[1:mlen] == _VSC_HVDC_CHECKPOINT_MAGIC ||
        throw(ArgumentError("invalid VSC-HVDC checkpoint magic header"))
    schema = reinterpret(UInt32, bytes[mlen + 1:mlen + 4])[1]
    schema == _VSC_HVDC_CHECKPOINT_SCHEMA ||
        throw(ArgumentError("unsupported VSC-HVDC checkpoint schema $(schema)"))
    stored_digest = bytes[mlen + 5:hlen]
    payload = bytes[hlen + 1:end]
    SHA.sha256(payload) == stored_digest ||
        throw(ArgumentError("VSC-HVDC checkpoint SHA-256 verification failed"))
    obj = Serialization.deserialize(IOBuffer(payload))
    obj.schema == _VSC_HVDC_CHECKPOINT_SCHEMA ||
        throw(ArgumentError("mismatched VSC-HVDC checkpoint payload schema"))
    actual_sig = VSCHVDCSystems.vsc_hvdc_signature(obj.integrator.runtime.study)
    obj.signature == actual_sig ||
        throw(ArgumentError("VSC-HVDC checkpoint study signature does not match embedded study"))
    if expected_study !== nothing
        expected_sig = VSCHVDCSystems.vsc_hvdc_signature(expected_study)
        obj.signature == expected_sig ||
            throw(ArgumentError("VSC-HVDC checkpoint study signature does not match expected study"))
    end
    return obj.integrator
end

function execute_general_model_initialization(
    study::VSCHVDCSystems.SwitchingDetailedVSCHVDCStudy,
    policy::parentmodule(@__MODULE__).ModelInitializationPolicy;
    periodic_warmup_steps::Int=20,
)
    periodic_warmup_steps >= 0 || throw(ArgumentError(
        "periodic_warmup_steps must be nonnegative (got $(periodic_warmup_steps))",
    ))
    engine = parentmodule(@__MODULE__)
    sel = engine.select_initialization_strategy(
        study;
        strategy=policy.strategy,
        preserve_hardware_fixed_grid=policy.preserve_hardware_fixed_grid,
    )
    roles = engine.discover_model_state_roles(study)
    ig = prepare_vsc_hvdc_system(study)
    steps = if sel.selected_strategy === engine.PeriodicInitialization
        min(ig.total_steps, periodic_warmup_steps)
    elseif sel.selected_strategy === engine.SteadyStateInitialization
        min(ig.total_steps, 4)
    else
        0
    end
    for _ in 1:steps
        advance_vsc_hvdc_system!(ig)
    end
    v = nonlinear_linear_system(ig.runtime.network).v
    vdc_vec = [sum(v[pu.dc_bus_pos_node] - v[pu.dc_bus_neg_node] for pu in poles) for poles in ig.runtime.station_poles]
    report = (
        pole_topology=study.pole_topology,
        terminal_count=length(study.terminals),
        strategy=sel.selected_strategy,
        status=:warmup_only,
        warmup_steps=steps,
        accepted_steps=ig.accepted_step_index,
        terminal_dc_voltage_v=vdc_vec,
        last_kcl_residual_a=ig.runtime.last_kcl_residual_a,
        signature_sha256=VSCHVDCSystems.vsc_hvdc_signature(study),
        periodic_equilibrium_verified=false,
        converged=missing,
        reason="fixed-step warmup only; full periodic boundary-value shooting is not yet claimed",
    )
    return engine.InitializedModelResult(ig, sel, roles, report)
end
