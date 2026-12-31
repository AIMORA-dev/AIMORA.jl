module RMSDynamics

using LinearAlgebra
using SHA
using ..AIMORA: SolverUnavailableResult,
                active_solver_backend,
                solver_available
using ..BalancedPowerFlow: BalancedBus,
                           BalancedBranch,
                           BalancedGenerator,
                           BalancedLoad,
                           BalancedShunt,
                           BalancedPowerFlowCase,
                           BalancedOperatingPointResult,
                           balanced_case_signature,
                           current_result,
                           intact
using ..PhasorDAEModelAPI: AbstractPhasorDAEModel,
                           DAEBlockTriplets,
                           DAEEventSurfaceSpec,
                           DAEStateDescriptor,
                           PhasorDAEBatchResult,
                           PhasorDAECheckpoint,
                           PhasorDAEDiagnostics,
                           PhasorDAEEventRecord,
                           PhasorDAELinearization,
                           PhasorDAEProblem,
                           PhasorDAEResult,
                           PhasorDAESettings,
                           ScheduledDAEEvent,
                           assemble_dae_layout,
                           dae_problem_signature,
                           linearize_phasor_dae,
                           run_phasor_dae,
                           run_phasor_dae_batch
import ..PhasorDAEModelAPI: apply_event_transition!,
                            discrete_state_init,
                            evaluate_event_surface,
                            event_surfaces,
                            jacobian_triplets!,
                            mass_triplets!,
                            model_id,
                            residual!,
                            state_inventory

export RMS_DYNAMICS_CONTRACT_VERSION,
       RMSExciterSpec,
       RMSGovernorSpec,
       RMSPSSSpec,
       RMSSynchronousMachineSpec,
       RMSInductionMotorSpec,
       RMSFFRControlSpec,
       RMSIBRSpec,
       SUPPORTED_FACTS_HVDC_FAMILIES,
       RMSFACTSHVDCSpec,
       RMSEventSpec,
       RMSUFLSSpec,
       RMSDynamicsCase,
       RMSMachineInitPoint,
       RMSMotorInitPoint,
       RMSIBRInitPoint,
       RMSFACTSHVDCInitPoint,
       RMSInitializationResult,
       RMSNetworkDynamicModel,
       RMSDynamicResult,
       RMSCCTResult,
       RMSContingencyBatchResult,
       validate_rms_case,
       initialize_rms_dynamics,
       build_rms_dae_problem,
       run_rms_dynamics,
       linearize_rms_dynamics,
       compute_critical_clearing_time,
       run_rms_contingency_batch

const RMS_DYNAMICS_CONTRACT_VERSION = v"0.1.0"

const SUPPORTED_MACHINE_MODELS = (:classical, :two_axis, :subtransient)
const SUPPORTED_EXCITER_MODELS = (:none, :ieee_st1a)
const SUPPORTED_GOVERNOR_MODELS = (:none, :tgov1)
const SUPPORTED_PSS_MODELS = (:none, :pss1a)
const SUPPORTED_EVENT_KINDS = (
    :bus_fault,
    :clear_fault,
    :branch_trip,
    :branch_reclose,
    :generator_trip,
    :load_step,
    :facts_block,
    :facts_unblock,
    :facts_tap_step,
    :facts_setpoint_step,
)

include("rms_ibr_models.jl")
include("rms_facts_hvdc_models.jl")

# ---------------------------------------------------------------------------
# Typed Dynamic Equipment Specifications
# ---------------------------------------------------------------------------

struct RMSExciterSpec
    kind::Symbol         # :none or :ieee_st1a
    ka::Float64          # AVR proportional gain (pu/pu)
    ta_s::Float64        # AVR amplifier time constant (s)
    tr_s::Float64        # voltage transducer time constant (s)
    efd_min_pu::Float64
    efd_max_pu::Float64
end

function RMSExciterSpec(;
    kind::Symbol = :none,
    ka::Real = 50.0,
    ta_s::Real = 0.05,
    tr_s::Real = 0.015,
    efd_min_pu::Real = -4.0,
    efd_max_pu::Real = 5.0,
)
    return RMSExciterSpec(kind, Float64(ka), Float64(ta_s), Float64(tr_s), Float64(efd_min_pu), Float64(efd_max_pu))
end

struct RMSGovernorSpec
    kind::Symbol         # :none or :tgov1
    droop_r::Float64     # speed droop R (pu, e.g. 0.05 = 5%)
    t1_s::Float64        # governor valve lag (s)
    t2_s::Float64        # turbine lead numerator (s)
    t3_s::Float64        # turbine lag denominator (s)
    dt_pu::Float64       # turbine damping coefficient (pu)
    p_min_pu::Float64    # valve minimum (machine pu)
    p_max_pu::Float64    # valve maximum (machine pu)
end

function RMSGovernorSpec(;
    kind::Symbol = :none,
    droop_r::Real = 0.05,
    t1_s::Real = 0.2,
    t2_s::Real = 1.0,
    t3_s::Real = 5.0,
    dt_pu::Real = 0.0,
    p_min_pu::Real = 0.0,
    p_max_pu::Real = 1.2,
)
    return RMSGovernorSpec(kind, Float64(droop_r), Float64(t1_s), Float64(t2_s), Float64(t3_s), Float64(dt_pu), Float64(p_min_pu), Float64(p_max_pu))
end

struct RMSPSSSpec
    kind::Symbol         # :none or :pss1a
    ks::Float64          # stabilizer gain (pu)
    tw_s::Float64        # washout time constant (s)
    t1_s::Float64        # first lead (s)
    t2_s::Float64        # first lag (s)
    t3_s::Float64        # second lead (s)
    t4_s::Float64        # second lag (s)
    vs_min_pu::Float64
    vs_max_pu::Float64
end

function RMSPSSSpec(;
    kind::Symbol = :none,
    ks::Real = 10.0,
    tw_s::Real = 10.0,
    t1_s::Real = 0.05,
    t2_s::Real = 0.02,
    t3_s::Real = 3.0,
    t4_s::Real = 5.4,
    vs_min_pu::Real = -0.1,
    vs_max_pu::Real = 0.1,
)
    return RMSPSSSpec(kind, Float64(ks), Float64(tw_s), Float64(t1_s), Float64(t2_s), Float64(t3_s), Float64(t4_s), Float64(vs_min_pu), Float64(vs_max_pu))
end

"""
Synchronous machine specification on its own `mva_base` (explicitly converted
to system `base_mva` during assembly). Supports `:classical` (2-state),
`:two_axis` (4th-order Sauer-Pai), and `:subtransient` (6th-order GENROU-class).
"""
struct RMSSynchronousMachineSpec
    id::String
    generator_id::String
    bus::String
    model::Symbol
    mva_base::Float64
    h_s::Float64
    d_pu::Float64
    ra_pu::Float64
    xl_pu::Float64
    xd_pu::Float64
    xq_pu::Float64
    xdp_pu::Float64
    xqp_pu::Float64
    xdpp_pu::Float64
    xqpp_pu::Float64
    td0p_s::Float64
    tq0p_s::Float64
    td0pp_s::Float64
    tq0pp_s::Float64
    exciter::RMSExciterSpec
    governor::RMSGovernorSpec
    pss::RMSPSSSpec
end

function RMSSynchronousMachineSpec(;
    id::AbstractString,
    generator_id::AbstractString = id,
    bus::AbstractString,
    model::Symbol = :two_axis,
    mva_base::Real = 100.0,
    h_s::Real = 5.0,
    d_pu::Real = 2.0,
    ra_pu::Real = 0.0,
    xl_pu::Real = 0.10,
    xd_pu::Real = 1.8,
    xq_pu::Real = 1.7,
    xdp_pu::Real = 0.30,
    xqp_pu::Real = 0.55,
    xdpp_pu::Real = 0.22,
    xqpp_pu::Real = 0.22,
    td0p_s::Real = 8.0,
    tq0p_s::Real = 0.4,
    td0pp_s::Real = 0.03,
    tq0pp_s::Real = 0.05,
    exciter::RMSExciterSpec = RMSExciterSpec(),
    governor::RMSGovernorSpec = RMSGovernorSpec(),
    pss::RMSPSSSpec = RMSPSSSpec(),
)
    return RMSSynchronousMachineSpec(
        String(id),
        String(generator_id),
        String(bus),
        model,
        Float64(mva_base),
        Float64(h_s),
        Float64(d_pu),
        Float64(ra_pu),
        Float64(xl_pu),
        Float64(xd_pu),
        Float64(xq_pu),
        Float64(xdp_pu),
        Float64(xqp_pu),
        Float64(xdpp_pu),
        Float64(xqpp_pu),
        Float64(td0p_s),
        Float64(tq0p_s),
        Float64(td0pp_s),
        Float64(tq0pp_s),
        exciter,
        governor,
        pss,
    )
end

"""
Third-order dynamic induction motor specification (Kundur/Krause transient EMF
behind `rs_pu + j*xp_pu` on motor `mva_base`, absorbing `p_mw` from the bus
load share at equilibrium).
"""
struct RMSInductionMotorSpec
    id::String
    bus::String
    mva_base::Float64
    p_mw::Float64
    h_s::Float64
    rs_pu::Float64
    xs_pu::Float64
    xm_pu::Float64
    rr_pu::Float64
    xr_pu::Float64
    torque_a::Float64
    torque_b::Float64
    torque_c::Float64
end

function RMSInductionMotorSpec(;
    id::AbstractString,
    bus::AbstractString,
    mva_base::Real = 50.0,
    p_mw::Real = 30.0,
    h_s::Real = 0.8,
    rs_pu::Real = 0.015,
    xs_pu::Real = 0.08,
    xm_pu::Real = 3.0,
    rr_pu::Real = 0.018,
    xr_pu::Real = 0.09,
    torque_a::Real = 0.2,
    torque_b::Real = 0.0,
    torque_c::Real = 0.8,
)
    return RMSInductionMotorSpec(
        String(id),
        String(bus),
        Float64(mva_base),
        Float64(p_mw),
        Float64(h_s),
        Float64(rs_pu),
        Float64(xs_pu),
        Float64(xm_pu),
        Float64(rr_pu),
        Float64(xr_pu),
        Float64(torque_a),
        Float64(torque_b),
        Float64(torque_c),
    )
end

struct RMSEventSpec
    id::String
    time_s::Float64
    kind::Symbol
    target_id::String
    r_fault_pu::Float64
    x_fault_pu::Float64
    delta_p_mw::Float64
    delta_q_mvar::Float64
    priority::Int
    tap_multiplier::Float64
    delta_setpoint::Float64
end

function RMSEventSpec(;
    id::AbstractString,
    time_s::Real,
    kind::Symbol,
    target_id::AbstractString,
    r_fault_pu::Real = 1.0e-4,
    x_fault_pu::Real = 0.0,
    delta_p_mw::Real = 0.0,
    delta_q_mvar::Real = 0.0,
    priority::Integer = 0,
    tap_multiplier::Real = 1.0,
    delta_setpoint::Real = 0.0,
)
    return RMSEventSpec(
        String(id),
        Float64(time_s),
        kind,
        String(target_id),
        Float64(r_fault_pu),
        Float64(x_fault_pu),
        Float64(delta_p_mw),
        Float64(delta_q_mvar),
        Int(priority),
        Float64(tap_multiplier),
        Float64(delta_setpoint),
    )
end

struct RMSUFLSSpec
    id::String
    bus::String
    f_pickup_hz::Float64
    shed_fraction::Float64
    priority::Int
end

function RMSUFLSSpec(;
    id::AbstractString,
    bus::AbstractString,
    f_pickup_hz::Real,
    shed_fraction::Real,
    priority::Integer = 10,
)
    return RMSUFLSSpec(String(id), String(bus), Float64(f_pickup_hz), Float64(shed_fraction), Int(priority))
end

struct RMSDynamicsCase
    revision::String
    power_flow_case::BalancedPowerFlowCase
    machines::Vector{RMSSynchronousMachineSpec}
    motors::Vector{RMSInductionMotorSpec}
    ibrs::Vector{RMSIBRSpec}
    facts_devices::Vector{RMSFACTSHVDCSpec}
    events::Vector{RMSEventSpec}
    ufls::Vector{RMSUFLSSpec}
    t_start_s::Float64
    t_stop_s::Float64
    v_low_zip_pu::Float64
    load_freq_sensitivity::Float64
    dae_settings::PhasorDAESettings
end

function RMSDynamicsCase(;
    revision::AbstractString,
    power_flow_case::BalancedPowerFlowCase,
    machines::AbstractVector{RMSSynchronousMachineSpec},
    motors::AbstractVector{RMSInductionMotorSpec} = RMSInductionMotorSpec[],
    ibrs::AbstractVector{RMSIBRSpec} = RMSIBRSpec[],
    facts_devices::AbstractVector{RMSFACTSHVDCSpec} = RMSFACTSHVDCSpec[],
    events::AbstractVector{RMSEventSpec} = RMSEventSpec[],
    ufls::AbstractVector{RMSUFLSSpec} = RMSUFLSSpec[],
    t_start_s::Real = 0.0,
    t_stop_s::Real = 5.0,
    v_low_zip_pu::Real = 0.7,
    load_freq_sensitivity::Real = 0.0,
    dae_settings::PhasorDAESettings = PhasorDAESettings(
        initial_step_s = 0.005,
        maximum_step_s = 0.02,
        adaptive = true,
        relative_tolerance = 1.0e-6,
        absolute_tolerance = 1.0e-8,
        newton_tolerance = 1.0e-10,
        post_event_be_steps = 2,
        jacobian_reuse_limit = 6,
    ),
)
    return RMSDynamicsCase(
        String(revision),
        power_flow_case,
        collect(RMSSynchronousMachineSpec, machines),
        collect(RMSInductionMotorSpec, motors),
        collect(RMSIBRSpec, ibrs),
        collect(RMSFACTSHVDCSpec, facts_devices),
        collect(RMSEventSpec, events),
        collect(RMSUFLSSpec, ufls),
        Float64(t_start_s),
        Float64(t_stop_s),
        Float64(v_low_zip_pu),
        Float64(load_freq_sensitivity),
        dae_settings,
    )
end

# ---------------------------------------------------------------------------
# Initialization Result Contracts
# ---------------------------------------------------------------------------

struct RMSMachineInitPoint
    id::String
    bus::String
    model::Symbol
    delta0_rad::Float64
    omega0_pu::Float64
    eqp0_pu::Float64
    edp0_pu::Float64
    psi1d0_pu::Float64
    psi2q0_pu::Float64
    efd0_pu::Float64
    vref_pu::Float64
    pm0_pu::Float64
    p_elec0_mw::Float64
    q_elec0_mvar::Float64
    limit_violations::Vector{String}
end

struct RMSMotorInitPoint
    id::String
    bus::String
    slip0::Float64
    edp0_pu::Float64
    eqp0_pu::Float64
    tm0_pu::Float64
    p0_mw::Float64
    q0_mvar::Float64
end

struct RMSInitializationResult
    revision::String
    operating_point_signature_sha256::String
    valid::Bool
    diagnostics::Vector{String}
    machine_points::Vector{RMSMachineInitPoint}
    motor_points::Vector{RMSMotorInitPoint}
    ibr_points::Vector{RMSIBRInitPoint}
    facts_points::Vector{RMSFACTSHVDCInitPoint}
    x0::Vector{Float64}
    y0::Vector{Float64}
    z0::Vector{Float64}
    max_initial_differential_residual::Float64
    max_initial_algebraic_residual::Float64
    initial_kinetic_energy_mws::Float64
end

# ---------------------------------------------------------------------------
# Internal Indexed Compositional Model (<: AbstractPhasorDAEModel)
# ---------------------------------------------------------------------------

struct _IndexedBranch
    id::String
    from_idx::Int
    to_idx::Int
    y_ff_r::Float64
    y_ff_i::Float64
    y_ft_r::Float64
    y_ft_i::Float64
    y_tf_r::Float64
    y_tf_i::Float64
    y_tt_r::Float64
    y_tt_i::Float64
    init_closed::Bool
end

struct _IndexedMachine
    spec::RMSSynchronousMachineSpec
    bus_idx::Int
    s_ratio::Float64          # mva_base / base_mva
    x_offset::Int             # local offset inside x_loc (0-based)
    nx_local::Int
    z_online_idx::Int         # index inside z_loc
    e_classical_pu::Float64
    efd0_pu::Float64
    vref_pu::Float64
    pm0_pu::Float64
end

struct _IndexedMotor
    spec::RMSInductionMotorSpec
    bus_idx::Int
    s_ratio::Float64
    x_offset::Int
    x0_pu::Float64
    xp_pu::Float64
    t0p_s::Float64
    tm0_pu::Float64
end

struct _IndexedBusLoad
    p_pu::Float64
    q_pu::Float64
    zip_z_p::Float64
    zip_i_p::Float64
    zip_p_p::Float64
    zip_z_q::Float64
    zip_i_q::Float64
    zip_p_q::Float64
end

struct _IndexedUFLS
    spec::RMSUFLSSpec
    bus_idx::Int
    z_tripped_idx::Int
end

"""
Compositional network-coupled RMS dynamic-phasor model implementing
`AbstractPhasorDAEModel` for execution on `PhasorDAEKernel`.
"""
struct RMSNetworkDynamicModel <: AbstractPhasorDAEModel
    id::String
    base_mva::Float64
    frequency_hz::Float64
    omega_s::Float64
    bus_ids::Vector{String}
    branches::Vector{_IndexedBranch}
    shunt_g_pu::Vector{Float64}
    shunt_b_pu::Vector{Float64}
    bus_loads::Vector{_IndexedBusLoad}
    machines::Vector{_IndexedMachine}
    motors::Vector{_IndexedMotor}
    ibrs::Vector{_IndexedIBR}
    facts_devices::Vector{_IndexedFACTS}
    ufls::Vector{_IndexedUFLS}
    v_low_zip_pu::Float64
    load_freq_sensitivity::Float64
    # Discrete z layout:
    # 1 .. n_bus:               fault conductance g_f_pu
    # n_bus+1 .. 2*n_bus:       fault susceptance b_f_pu
    # 2*n_bus+1 .. 2*n_bus+n_br: branch closed (1.0 / 0.0)
    # next n_mach:              machine online (1.0 / 0.0)
    # next n_bus:               bus load scale factor (1.0 default)
    # next n_bus:               bus load delta P (pu)
    # next n_bus:               bus load delta Q (pu)
    # next n_ufls:              UFLS tripped flag (0.0 / 1.0)
    z_init::Vector{Float64}
    total_nx::Int
    total_ny::Int
end

model_id(m::RMSNetworkDynamicModel) = m.id
discrete_state_init(m::RMSNetworkDynamicModel) = copy(m.z_init)

@inline _z_fault_g(m::RMSNetworkDynamicModel, b::Int) = b
@inline _z_fault_b(m::RMSNetworkDynamicModel, b::Int) = length(m.bus_ids) + b
@inline _z_branch(m::RMSNetworkDynamicModel, k::Int) = 2 * length(m.bus_ids) + k
@inline _z_mach(m::RMSNetworkDynamicModel, i::Int) = 2 * length(m.bus_ids) + length(m.branches) + i
@inline _z_load_scale(m::RMSNetworkDynamicModel, b::Int) = 2 * length(m.bus_ids) + length(m.branches) + length(m.machines) + b
@inline _z_load_dp(m::RMSNetworkDynamicModel, b::Int) = 3 * length(m.bus_ids) + length(m.branches) + length(m.machines) + b
@inline _z_load_dq(m::RMSNetworkDynamicModel, b::Int) = 4 * length(m.bus_ids) + length(m.branches) + length(m.machines) + b
@inline _z_ufls(m::RMSNetworkDynamicModel, u::Int) = 5 * length(m.bus_ids) + length(m.branches) + length(m.machines) + u

function _machine_state_count(spec::RMSSynchronousMachineSpec)::Int
    n = spec.model === :classical ? 2 : (spec.model === :two_axis ? 4 : 6)
    spec.exciter.kind === :ieee_st1a && (n += 2)
    spec.governor.kind === :tgov1 && (n += 2)
    spec.pss.kind === :pss1a && (n += 3)
    return n
end

function state_inventory(m::RMSNetworkDynamicModel)
    inv = DAEStateDescriptor[]
    for mc in m.machines
        sp = mc.spec
        push!(inv, DAEStateDescriptor(name = "$(sp.id).delta", kind = :differential, unit = "rad"))
        push!(inv, DAEStateDescriptor(name = "$(sp.id).omega", kind = :differential, unit = "pu"))
        if sp.model === :two_axis
            push!(inv, DAEStateDescriptor(name = "$(sp.id).eqp", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).edp", kind = :differential, unit = "pu"))
        elseif sp.model === :subtransient
            push!(inv, DAEStateDescriptor(name = "$(sp.id).eqp", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).edp", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).psi1d", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).psi2q", kind = :differential, unit = "pu"))
        end
        if sp.exciter.kind === :ieee_st1a
            push!(inv, DAEStateDescriptor(name = "$(sp.id).avr_vm", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).avr_vr", kind = :differential, unit = "pu", lower_limit = sp.exciter.efd_min_pu, upper_limit = sp.exciter.efd_max_pu))
        end
        if sp.governor.kind === :tgov1
            push!(inv, DAEStateDescriptor(name = "$(sp.id).gov_x1", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).gov_x2", kind = :differential, unit = "pu"))
        end
        if sp.pss.kind === :pss1a
            push!(inv, DAEStateDescriptor(name = "$(sp.id).pss_xw", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).pss_x1", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).pss_x2", kind = :differential, unit = "pu"))
        end
    end
    for mt in m.motors
        sp = mt.spec
        push!(inv, DAEStateDescriptor(name = "$(sp.id).edp", kind = :differential, unit = "pu"))
        push!(inv, DAEStateDescriptor(name = "$(sp.id).eqp", kind = :differential, unit = "pu"))
        push!(inv, DAEStateDescriptor(name = "$(sp.id).slip", kind = :differential, unit = "pu"))
    end
    for ib in m.ibrs
        sp = ib.spec
        if sp.control_mode === :gfl
            push!(inv, DAEStateDescriptor(name = "$(sp.id).theta_pll", kind = :differential, unit = "rad"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).omega_pll", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).id", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).iq", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).x_df", kind = :differential, unit = "Hz"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).p_ffr_mw", kind = :differential, unit = "MW", nominal_scale = max(1.0, sp.p_rated_mw)))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).soc", kind = :differential, unit = "pu", lower_limit = sp.soc_min, upper_limit = sp.soc_max))
        else
            push!(inv, DAEStateDescriptor(name = "$(sp.id).theta_v", kind = :differential, unit = "rad"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).omega_v", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).ev", kind = :differential, unit = "pu"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).x_df", kind = :differential, unit = "Hz"))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).p_ffr_mw", kind = :differential, unit = "MW", nominal_scale = max(1.0, sp.p_rated_mw)))
            push!(inv, DAEStateDescriptor(name = "$(sp.id).soc", kind = :differential, unit = "pu", lower_limit = sp.soc_min, upper_limit = sp.soc_max))
        end
    end
    for fc in m.facts_devices
        for sname in _facts_state_names(fc.spec)
            push!(inv, DAEStateDescriptor(name = sname, kind = :differential, unit = "pu"))
        end
    end
    for bid in m.bus_ids
        push!(inv, DAEStateDescriptor(name = "$(bid).vr", kind = :algebraic, unit = "pu"))
        push!(inv, DAEStateDescriptor(name = "$(bid).vi", kind = :algebraic, unit = "pu"))
    end
    return inv
end

function mass_triplets!(I, J, V, m::RMSNetworkDynamicModel, x_off::Int)
    for mc in m.machines
        sp = mc.spec
        k = x_off + mc.x_offset
        push!(I, k + 1); push!(J, k + 1); push!(V, 1.0)
        push!(I, k + 2); push!(J, k + 2); push!(V, 2.0 * sp.h_s)
        idx = 2
        if sp.model === :two_axis
            push!(I, k + idx + 1); push!(J, k + idx + 1); push!(V, sp.td0p_s)
            push!(I, k + idx + 2); push!(J, k + idx + 2); push!(V, sp.tq0p_s)
            idx += 2
        elseif sp.model === :subtransient
            push!(I, k + idx + 1); push!(J, k + idx + 1); push!(V, sp.td0p_s)
            push!(I, k + idx + 2); push!(J, k + idx + 2); push!(V, sp.tq0p_s)
            push!(I, k + idx + 3); push!(J, k + idx + 3); push!(V, sp.td0pp_s)
            push!(I, k + idx + 4); push!(J, k + idx + 4); push!(V, sp.tq0pp_s)
            idx += 4
        end
        if sp.exciter.kind === :ieee_st1a
            push!(I, k + idx + 1); push!(J, k + idx + 1); push!(V, sp.exciter.tr_s)
            push!(I, k + idx + 2); push!(J, k + idx + 2); push!(V, sp.exciter.ta_s)
            idx += 2
        end
        if sp.governor.kind === :tgov1
            push!(I, k + idx + 1); push!(J, k + idx + 1); push!(V, sp.governor.t1_s)
            push!(I, k + idx + 2); push!(J, k + idx + 2); push!(V, sp.governor.t3_s)
            idx += 2
        end
        if sp.pss.kind === :pss1a
            push!(I, k + idx + 1); push!(J, k + idx + 1); push!(V, sp.pss.tw_s)
            push!(I, k + idx + 2); push!(J, k + idx + 2); push!(V, sp.pss.t2_s)
            push!(I, k + idx + 3); push!(J, k + idx + 3); push!(V, sp.pss.t4_s)
            idx += 3
        end
    end
    for mt in m.motors
        k = x_off + mt.x_offset
        push!(I, k + 1); push!(J, k + 1); push!(V, mt.t0p_s)
        push!(I, k + 2); push!(J, k + 2); push!(V, mt.t0p_s)
        push!(I, k + 3); push!(J, k + 3); push!(V, 2.0 * mt.spec.h_s)
    end
    for ib in m.ibrs
        sp = ib.spec
        k = x_off + ib.x_offset
        e_mws = 3600.0 * sp.energy_mwh
        if sp.control_mode === :gfl
            push!(I, k + 1); push!(J, k + 1); push!(V, 1.0)
            push!(I, k + 2); push!(J, k + 2); push!(V, 1.0)
            push!(I, k + 3); push!(J, k + 3); push!(V, sp.ti_s)
            push!(I, k + 4); push!(J, k + 4); push!(V, sp.ti_s)
            push!(I, k + 5); push!(J, k + 5); push!(V, sp.ffr.df_filter_tau_s)
            push!(I, k + 6); push!(J, k + 6); push!(V, sp.ffr.response_tau_s)
            push!(I, k + 7); push!(J, k + 7); push!(V, e_mws)
        else
            push!(I, k + 1); push!(J, k + 1); push!(V, 1.0)
            push!(I, k + 2); push!(J, k + 2); push!(V, 2.0 * sp.h_vsm_s)
            push!(I, k + 3); push!(J, k + 3); push!(V, sp.tv_s)
            push!(I, k + 4); push!(J, k + 4); push!(V, sp.ffr.df_filter_tau_s)
            push!(I, k + 5); push!(J, k + 5); push!(V, sp.ffr.response_tau_s)
            push!(I, k + 6); push!(J, k + 6); push!(V, e_mws)
        end
    end
    for fc in m.facts_devices
        k = x_off + fc.x_offset
        md = _facts_mass_diag(fc.spec)
        for j in eachindex(md)
            push!(I, k + j); push!(J, k + j); push!(V, md[j])
        end
    end
    return nothing
end

# Helper: compute COI frequency deviation (pu) across online synchronous machines
function _coi_omega_pu(m::RMSNetworkDynamicModel, x_loc, z_loc)::Float64
    num = 0.0
    den = 0.0
    @inbounds for mc in m.machines
        online = z_loc[mc.z_online_idx] > 0.5
        online || continue
        w = mc.spec.h_s * mc.spec.mva_base
        num += w * x_loc[mc.x_offset + 2]
        den += w
    end
    return den > 0.0 ? (num / den) : 1.0
end

# Helper: evaluate one synchronous machine's stator currents, air-gap Pe, and control outputs
function _eval_machine_physics(mc::_IndexedMachine, x_loc, Vr::Float64, Vi::Float64, online::Bool)
    sp = mc.spec
    k = mc.x_offset
    delta = x_loc[k + 1]
    omega = x_loc[k + 2]
    sd, cd = sincos(delta)
    Vd = Vr * sd - Vi * cd
    Vq = Vr * cd + Vi * sd

    # Stator internal voltages & effective reactances
    if sp.model === :classical
        Ed_int = 0.0
        Eq_int = mc.e_classical_pu
        Xd_st = sp.xdp_pu
        Xq_st = sp.xdp_pu
        idx = 2
    elseif sp.model === :two_axis
        Eqp = x_loc[k + 3]
        Edp = x_loc[k + 4]
        Ed_int = Edp
        Eq_int = Eqp
        Xd_st = sp.xdp_pu
        Xq_st = sp.xqp_pu
        idx = 4
    else
        Eqp = x_loc[k + 3]
        Edp = x_loc[k + 4]
        psi1d = x_loc[k + 5]
        psi2q = x_loc[k + 6]
        gd1 = (sp.xdpp_pu - sp.xl_pu) / (sp.xdp_pu - sp.xl_pu)
        gd2 = (sp.xdp_pu - sp.xdpp_pu) / (sp.xdp_pu - sp.xl_pu)
        gq1 = (sp.xqpp_pu - sp.xl_pu) / (sp.xqp_pu - sp.xl_pu)
        gq2 = (sp.xqp_pu - sp.xqpp_pu) / (sp.xqp_pu - sp.xl_pu)
        Eq_int = gd1 * Eqp + gd2 * psi1d
        Ed_int = gq1 * Edp + gq2 * psi2q
        Xd_st = sp.xdpp_pu
        Xq_st = sp.xqpp_pu
        idx = 6
    end

    # Solve stator algebraic eqs:
    # Ra * Id - Xq_st * Iq = Ed_int - Vd
    # Xd_st * Id + Ra * Iq = Eq_int - Vq
    Ra = sp.ra_pu
    det_s = Ra * Ra + Xd_st * Xq_st
    rhs_d = Ed_int - Vd
    rhs_q = Eq_int - Vq
    if online
        Id = (Ra * rhs_d + Xq_st * rhs_q) / det_s
        Iq = (-Xd_st * rhs_d + Ra * rhs_q) / det_s
        Pe = Ed_int * Id + Eq_int * Iq + (Xq_st - Xd_st) * Id * Iq
        Ir_sys = mc.s_ratio * (Id * sd + Iq * cd)
        Ii_sys = mc.s_ratio * (-Id * cd + Iq * sd)
    else
        Id = 0.0
        Iq = 0.0
        Pe = 0.0
        Ir_sys = 0.0
        Ii_sys = 0.0
    end

    # Exciter, Governor, PSS indices & outputs
    exc_idx = 0
    if sp.exciter.kind === :ieee_st1a
        exc_idx = idx
        idx += 2
    end
    gov_idx = 0
    if sp.governor.kind === :tgov1
        gov_idx = idx
        idx += 2
    end
    pss_idx = 0
    if sp.pss.kind === :pss1a
        pss_idx = idx
        idx += 3
    end

    v_pss = 0.0
    if pss_idx > 0
        ps = sp.pss
        xw = x_loc[k + pss_idx + 1]
        x1 = x_loc[k + pss_idx + 2]
        x2 = x_loc[k + pss_idx + 3]
        u_w = ps.ks * (omega - 1.0) - xw
        y1 = x1 + (ps.t1_s / ps.t2_s) * (u_w - x1)
        y2 = x2 + (ps.t3_s / ps.t4_s) * (y1 - x2)
        v_pss = clamp(y2, ps.vs_min_pu, ps.vs_max_pu)
    end

    Efd = mc.efd0_pu
    if exc_idx > 0
        ex = sp.exciter
        Efd = clamp(x_loc[k + exc_idx + 2], ex.efd_min_pu, ex.efd_max_pu)
    end

    Pm = online ? mc.pm0_pu : 0.0
    if gov_idx > 0
        gv = sp.governor
        x1 = x_loc[k + gov_idx + 1]
        x2 = x_loc[k + gov_idx + 2]
        Pm = online ? (x2 + (gv.t2_s / gv.t3_s) * (x1 - x2) - gv.dt_pu * (omega - 1.0)) : 0.0
    end

    return (
        delta = delta,
        omega = omega,
        Vd = Vd,
        Vq = Vq,
        Id = Id,
        Iq = Iq,
        Pe = Pe,
        Ir_sys = Ir_sys,
        Ii_sys = Ii_sys,
        Efd = Efd,
        Pm = Pm,
        v_pss = v_pss,
        exc_idx = exc_idx,
        gov_idx = gov_idx,
        pss_idx = pss_idx,
    )
end

function _eval_bus_load_current(ld::_IndexedBusLoad, Vr::Float64, Vi::Float64, scale::Float64, dp_pu::Float64, dq_pu::Float64, v_low::Float64, df_pu::Float64, k_f::Float64)
    v2 = Vr * Vr + Vi * Vi
    vmag = sqrt(max(v2, 1.0e-12))
    freq_fac = 1.0 + k_f * df_pu
    P0 = (ld.p_pu * scale + dp_pu) * freq_fac
    Q0 = (ld.q_pu * scale + dq_pu)
    if vmag >= v_low
        P = P0 * (ld.zip_z_p * v2 + ld.zip_i_p * vmag + ld.zip_p_p)
        Q = Q0 * (ld.zip_z_q * v2 + ld.zip_i_q * vmag + ld.zip_p_q)
        inv_v2 = 1.0 / v2
        Ir = (P * Vr + Q * Vi) * inv_v2
        Ii = (P * Vi - Q * Vr) * inv_v2
    else
        # Constant-admittance smooth floor below v_low to avoid 1/V singularity during bolted faults
        inv_vl2 = 1.0 / (v_low * v_low)
        P_vl = P0 * (ld.zip_z_p * v_low * v_low + ld.zip_i_p * v_low + ld.zip_p_p)
        Q_vl = Q0 * (ld.zip_z_q * v_low * v_low + ld.zip_i_q * v_low + ld.zip_p_q)
        G_eq = P_vl * inv_vl2
        B_eq = -Q_vl * inv_vl2
        Ir = G_eq * Vr - B_eq * Vi
        Ii = B_eq * Vr + G_eq * Vi
    end
    return (Ir, Ii)
end

function residual!(fx, fy, m::RMSNetworkDynamicModel, x_loc, y_loc, z_loc, _xg, _yg, _t::Float64)
    n_bus = length(m.bus_ids)
    fill!(fx, 0.0)
    fill!(fy, 0.0)

    # 1. Sparse network branch admittance currents I_net = Y_bus * V
    @inbounds for (bi, br) in enumerate(m.branches)
        z_loc[_z_branch(m, bi)] > 0.5 || continue
        f = br.from_idx
        t = br.to_idx
        Vrf, Vif = y_loc[2 * f - 1], y_loc[2 * f]
        Vrt, Vit = y_loc[2 * t - 1], y_loc[2 * t]
        fy[2 * f - 1] += br.y_ff_r * Vrf - br.y_ff_i * Vif + br.y_ft_r * Vrt - br.y_ft_i * Vit
        fy[2 * f]     += br.y_ff_r * Vif + br.y_ff_i * Vrf + br.y_ft_r * Vit + br.y_ft_i * Vrt
        fy[2 * t - 1] += br.y_tf_r * Vrf - br.y_tf_i * Vif + br.y_tt_r * Vrt - br.y_tt_i * Vit
        fy[2 * t]     += br.y_tf_r * Vif + br.y_tf_i * Vrf + br.y_tt_r * Vit + br.y_tt_i * Vrt
    end

    # 2. Fixed bus shunts + active fault admittances + dynamic ZIP loads
    df_coi = _coi_omega_pu(m, x_loc, z_loc) - 1.0
    @inbounds for b in 1:n_bus
        Vr = y_loc[2 * b - 1]
        Vi = y_loc[2 * b]
        g_tot = m.shunt_g_pu[b] + z_loc[_z_fault_g(m, b)]
        b_tot = m.shunt_b_pu[b] + z_loc[_z_fault_b(m, b)]
        fy[2 * b - 1] += g_tot * Vr - b_tot * Vi
        fy[2 * b]     += g_tot * Vi + b_tot * Vr

        Ir_ld, Ii_ld = _eval_bus_load_current(
            m.bus_loads[b],
            Vr,
            Vi,
            z_loc[_z_load_scale(m, b)],
            z_loc[_z_load_dp(m, b)],
            z_loc[_z_load_dq(m, b)],
            m.v_low_zip_pu,
            df_coi,
            m.load_freq_sensitivity,
        )
        fy[2 * b - 1] += Ir_ld
        fy[2 * b]     += Ii_ld
    end

    # 3. Synchronous machines + exciters + governors + PSS
    @inbounds for mc in m.machines
        sp = mc.spec
        k = mc.x_offset
        b = mc.bus_idx
        Vr = y_loc[2 * b - 1]
        Vi = y_loc[2 * b]
        online = z_loc[mc.z_online_idx] > 0.5
        ph = _eval_machine_physics(mc, x_loc, Vr, Vi, online)

        # Network KCL: I_net + I_load - I_gen = 0
        fy[2 * b - 1] -= ph.Ir_sys
        fy[2 * b]     -= ph.Ii_sys

        # Mechanical swing
        fx[k + 1] = m.omega_s * (ph.omega - 1.0)
        fx[k + 2] = ph.Pm - ph.Pe - sp.d_pu * (ph.omega - 1.0)

        if sp.model === :two_axis
            Eqp = x_loc[k + 3]
            Edp = x_loc[k + 4]
            fx[k + 3] = ph.Efd - Eqp - (sp.xd_pu - sp.xdp_pu) * ph.Id
            fx[k + 4] = -Edp + (sp.xq_pu - sp.xqp_pu) * ph.Iq
        elseif sp.model === :subtransient
            Eqp = x_loc[k + 3]
            Edp = x_loc[k + 4]
            psi1d = x_loc[k + 5]
            psi2q = x_loc[k + 6]
            kd = (sp.xdp_pu - sp.xdpp_pu) / ((sp.xdp_pu - sp.xl_pu)^2)
            kq = (sp.xqp_pu - sp.xqpp_pu) / ((sp.xqp_pu - sp.xl_pu)^2)
            fx[k + 3] = ph.Efd - Eqp - (sp.xd_pu - sp.xdp_pu) * (ph.Id - kd * (psi1d + (sp.xdp_pu - sp.xl_pu) * ph.Id - Eqp))
            fx[k + 4] = -Edp + (sp.xq_pu - sp.xqp_pu) * (ph.Iq - kq * (Edp + (sp.xqp_pu - sp.xl_pu) * ph.Iq - psi2q))
            fx[k + 5] = -psi1d + Eqp - (sp.xdp_pu - sp.xl_pu) * ph.Id
            fx[k + 6] = -psi2q + Edp + (sp.xqp_pu - sp.xl_pu) * ph.Iq
        end

        if ph.exc_idx > 0
            ex = sp.exciter
            vm = x_loc[k + ph.exc_idx + 1]
            vr = x_loc[k + ph.exc_idx + 2]
            vmag = hypot(Vr, Vi)
            fx[k + ph.exc_idx + 1] = vmag - vm
            rhs_vr = ex.ka * (mc.vref_pu + ph.v_pss - vm) - vr
            # Non-windup ceiling/floor limiter
            if (vr >= ex.efd_max_pu && rhs_vr > 0.0) || (vr <= ex.efd_min_pu && rhs_vr < 0.0)
                rhs_vr = 0.0
            end
            fx[k + ph.exc_idx + 2] = rhs_vr
        end

        if ph.gov_idx > 0
            gv = sp.governor
            x1 = x_loc[k + ph.gov_idx + 1]
            x2 = x_loc[k + ph.gov_idx + 2]
            u_cmd = clamp(mc.pm0_pu - (ph.omega - 1.0) / gv.droop_r, gv.p_min_pu, gv.p_max_pu)
            fx[k + ph.gov_idx + 1] = u_cmd - x1
            fx[k + ph.gov_idx + 2] = x1 - x2
        end

        if ph.pss_idx > 0
            ps = sp.pss
            xw = x_loc[k + ph.pss_idx + 1]
            x1 = x_loc[k + ph.pss_idx + 2]
            x2 = x_loc[k + ph.pss_idx + 3]
            u_w = ps.ks * (ph.omega - 1.0) - xw
            y1 = x1 + (ps.t1_s / ps.t2_s) * (u_w - x1)
            fx[k + ph.pss_idx + 1] = u_w
            fx[k + ph.pss_idx + 2] = u_w - x1
            fx[k + ph.pss_idx + 3] = y1 - x2
        end
    end

    # 4. 3rd-order dynamic induction motors
    @inbounds for mt in m.motors
        sp = mt.spec
        k = mt.x_offset
        b = mt.bus_idx
        Vr = y_loc[2 * b - 1]
        Vi = y_loc[2 * b]
        edp = x_loc[k + 1]
        eqp = x_loc[k + 2]
        slip = x_loc[k + 3]

        # V_r - edp = Rs * Id - Xp * Iq ; V_i - eqp = Xp * Id + Rs * Iq
        det_m = sp.rs_pu^2 + mt.xp_pu^2
        dr = Vr - edp
        di = Vi - eqp
        Id = (sp.rs_pu * dr + mt.xp_pu * di) / det_m
        Iq = (-mt.xp_pu * dr + sp.rs_pu * di) / det_m

        # Absorbed motor current added to KCL
        fy[2 * b - 1] += mt.s_ratio * Id
        fy[2 * b]     += mt.s_ratio * Iq

        Te = edp * Id + eqp * Iq
        wr = 1.0 - slip
        Tm = mt.tm0_pu * (sp.torque_a + sp.torque_b * wr + sp.torque_c * wr * wr)
        # Mass matrix has T0p on edp, eqp and 2*H on slip:
        fx[k + 1] = -(edp + (mt.x0_pu - mt.xp_pu) * Iq) + mt.t0p_s * slip * m.omega_s * eqp
        fx[k + 2] = -(eqp - (mt.x0_pu - mt.xp_pu) * Id) - mt.t0p_s * slip * m.omega_s * edp
        fx[k + 3] = Tm - Te
    end

    # 5. Grid-following / grid-forming IBRs and BESS FFR sites
    if !isempty(m.ibrs)
        omega_coi = 1.0 + df_coi
        fleet_alloc = _compute_fleet_ffr_dispatch(m.ibrs, x_loc, omega_coi, m.frequency_hz)
        @inbounds for (ii, ib) in enumerate(m.ibrs)
            b = ib.bus_idx
            Vr = y_loc[2 * b - 1]
            Vi = y_loc[2 * b]
            xr = (ib.x_offset + 1):(ib.x_offset + ib.nx_local)
            out = _eval_ibr_local!(
                @view(fx[xr]),
                ib,
                @view(x_loc[xr]),
                Vr,
                Vi,
                omega_coi,
                m.frequency_hz,
                m.omega_s;
                p_req_override_mw = fleet_alloc[ii],
            )
            fy[2 * b - 1] += out.kcl_r
            fy[2 * b]     += out.kcl_i
        end
    end

    # 6. FACTS and HVDC dynamic devices (all 8 canonical families)
    if !isempty(m.facts_devices)
        @inbounds for fc in m.facts_devices
            b1 = fc.bus_from_idx
            b2 = fc.bus_to_idx
            Vr1 = y_loc[2 * b1 - 1]; Vi1 = y_loc[2 * b1]
            Vr2 = b2 > 0 ? y_loc[2 * b2 - 1] : 0.0
            Vi2 = b2 > 0 ? y_loc[2 * b2]     : 0.0
            xr = (fc.x_offset + 1):(fc.x_offset + fc.nx_local)
            out = _eval_facts_local!(
                @view(fx[xr]),
                fc,
                @view(x_loc[xr]),
                Vr1,
                Vi1,
                Vr2,
                Vi2,
                z_loc[fc.z_block_idx],
                z_loc[fc.z_tap_idx],
                z_loc[fc.z_setpoint_idx],
            )
            fy[2 * b1 - 1] += out.kcl1_r
            fy[2 * b1]     += out.kcl1_i
            if b2 > 0
                fy[2 * b2 - 1] += out.kcl2_r
                fy[2 * b2]     += out.kcl2_i
            end
        end
    end

    return nothing
end

# Exact sparse block Jacobian assembly:
# - Network Y_bus + shunts + faults: exact analytical sparse triplets O(E + N)
# - Per-bus ZIP loads: exact 2x2 local finite-difference (only touches 2 bus states -> O(N))
# - Per-machine & per-motor blocks: exact local block finite-difference over only that
#   device's local states (<=13 states) and its single terminal bus (2 states) -> O(G + M)!
function jacobian_triplets!(
    tr::DAEBlockTriplets,
    m::RMSNetworkDynamicModel,
    x_off::Int,
    y_off::Int,
    x_loc,
    y_loc,
    z_loc,
    _xg,
    _yg,
    t::Float64,
)
    n_bus = length(m.bus_ids)

    # 1. Exact analytical sparse network Y_bus + shunts + faults -> gy
    @inbounds for (bi, br) in enumerate(m.branches)
        z_loc[_z_branch(m, bi)] > 0.5 || continue
        f = br.from_idx
        tb = br.to_idx
        rf, if_ = y_off + 2 * f - 1, y_off + 2 * f
        rt, it_ = y_off + 2 * tb - 1, y_off + 2 * tb
        # from-from
        push!(tr.gy_I, rf);  push!(tr.gy_J, rf);  push!(tr.gy_V, br.y_ff_r)
        push!(tr.gy_I, rf);  push!(tr.gy_J, if_); push!(tr.gy_V, -br.y_ff_i)
        push!(tr.gy_I, if_); push!(tr.gy_J, rf);  push!(tr.gy_V, br.y_ff_i)
        push!(tr.gy_I, if_); push!(tr.gy_J, if_); push!(tr.gy_V, br.y_ff_r)
        # from-to
        push!(tr.gy_I, rf);  push!(tr.gy_J, rt);  push!(tr.gy_V, br.y_ft_r)
        push!(tr.gy_I, rf);  push!(tr.gy_J, it_); push!(tr.gy_V, -br.y_ft_i)
        push!(tr.gy_I, if_); push!(tr.gy_J, rt);  push!(tr.gy_V, br.y_ft_i)
        push!(tr.gy_I, if_); push!(tr.gy_J, it_); push!(tr.gy_V, br.y_ft_r)
        # to-from
        push!(tr.gy_I, rt);  push!(tr.gy_J, rf);  push!(tr.gy_V, br.y_tf_r)
        push!(tr.gy_I, rt);  push!(tr.gy_J, if_); push!(tr.gy_V, -br.y_tf_i)
        push!(tr.gy_I, it_); push!(tr.gy_J, rf);  push!(tr.gy_V, br.y_tf_i)
        push!(tr.gy_I, it_); push!(tr.gy_J, if_); push!(tr.gy_V, br.y_tf_r)
        # to-to
        push!(tr.gy_I, rt);  push!(tr.gy_J, rt);  push!(tr.gy_V, br.y_tt_r)
        push!(tr.gy_I, rt);  push!(tr.gy_J, it_); push!(tr.gy_V, -br.y_tt_i)
        push!(tr.gy_I, it_); push!(tr.gy_J, rt);  push!(tr.gy_V, br.y_tt_i)
        push!(tr.gy_I, it_); push!(tr.gy_J, it_); push!(tr.gy_V, br.y_tt_r)
    end

    df_coi = _coi_omega_pu(m, x_loc, z_loc) - 1.0
    @inbounds for b in 1:n_bus
        rb, ib = y_off + 2 * b - 1, y_off + 2 * b
        g_tot = m.shunt_g_pu[b] + z_loc[_z_fault_g(m, b)]
        b_tot = m.shunt_b_pu[b] + z_loc[_z_fault_b(m, b)]
        if g_tot != 0.0 || b_tot != 0.0
            push!(tr.gy_I, rb); push!(tr.gy_J, rb); push!(tr.gy_V, g_tot)
            push!(tr.gy_I, rb); push!(tr.gy_J, ib); push!(tr.gy_V, -b_tot)
            push!(tr.gy_I, ib); push!(tr.gy_J, rb); push!(tr.gy_V, b_tot)
            push!(tr.gy_I, ib); push!(tr.gy_J, ib); push!(tr.gy_V, g_tot)
        end

        # Local 2x2 bus ZIP load derivative
        ld = m.bus_loads[b]
        sc = z_loc[_z_load_scale(m, b)]
        dp = z_loc[_z_load_dp(m, b)]
        dq = z_loc[_z_load_dq(m, b)]
        if ld.p_pu != 0.0 || ld.q_pu != 0.0 || dp != 0.0 || dq != 0.0
            Vr = y_loc[2 * b - 1]
            Vi = y_loc[2 * b]
            Ir0, Ii0 = _eval_bus_load_current(ld, Vr, Vi, sc, dp, dq, m.v_low_zip_pu, df_coi, m.load_freq_sensitivity)
            er = 1.0e-7 * max(1.0, abs(Vr))
            ei = 1.0e-7 * max(1.0, abs(Vi))
            Ir_r, Ii_r = _eval_bus_load_current(ld, Vr + er, Vi, sc, dp, dq, m.v_low_zip_pu, df_coi, m.load_freq_sensitivity)
            Ir_i, Ii_i = _eval_bus_load_current(ld, Vr, Vi + ei, sc, dp, dq, m.v_low_zip_pu, df_coi, m.load_freq_sensitivity)
            push!(tr.gy_I, rb); push!(tr.gy_J, rb); push!(tr.gy_V, (Ir_r - Ir0) / er)
            push!(tr.gy_I, rb); push!(tr.gy_J, ib); push!(tr.gy_V, (Ir_i - Ir0) / ei)
            push!(tr.gy_I, ib); push!(tr.gy_J, rb); push!(tr.gy_V, (Ii_r - Ii0) / er)
            push!(tr.gy_I, ib); push!(tr.gy_J, ib); push!(tr.gy_V, (Ii_i - Ii0) / ei)
        end
    end

    # 2. Local sparse machine blocks (<= 13 states + 2 bus voltages each)
    function _eval_single_machine_local!(fx_m::Vector{Float64}, mc::_IndexedMachine, xm::Vector{Float64}, Vr::Float64, Vi::Float64, online::Bool)
        sp = mc.spec
        # Temporarily evaluate with 0-based local vector xm
        sd, cd = sincos(xm[1])
        omega = xm[2]
        Vd = Vr * sd - Vi * cd
        Vq = Vr * cd + Vi * sd
        if sp.model === :classical
            Ed_int = 0.0; Eq_int = mc.e_classical_pu; Xd_st = sp.xdp_pu; Xq_st = sp.xdp_pu; idx = 2
        elseif sp.model === :two_axis
            Eqp = xm[3]; Edp = xm[4]; Ed_int = Edp; Eq_int = Eqp; Xd_st = sp.xdp_pu; Xq_st = sp.xqp_pu; idx = 4
        else
            Eqp = xm[3]; Edp = xm[4]; psi1d = xm[5]; psi2q = xm[6]
            gd1 = (sp.xdpp_pu - sp.xl_pu) / (sp.xdp_pu - sp.xl_pu)
            gd2 = (sp.xdp_pu - sp.xdpp_pu) / (sp.xdp_pu - sp.xl_pu)
            gq1 = (sp.xqpp_pu - sp.xl_pu) / (sp.xqp_pu - sp.xl_pu)
            gq2 = (sp.xqp_pu - sp.xqpp_pu) / (sp.xqp_pu - sp.xl_pu)
            Eq_int = gd1 * Eqp + gd2 * psi1d
            Ed_int = gq1 * Edp + gq2 * psi2q
            Xd_st = sp.xdpp_pu; Xq_st = sp.xqpp_pu; idx = 6
        end
        Ra = sp.ra_pu
        det_s = Ra * Ra + Xd_st * Xq_st
        rhs_d = Ed_int - Vd
        rhs_q = Eq_int - Vq
        if online
            Id = (Ra * rhs_d + Xq_st * rhs_q) / det_s
            Iq = (-Xd_st * rhs_d + Ra * rhs_q) / det_s
            Pe = Ed_int * Id + Eq_int * Iq + (Xq_st - Xd_st) * Id * Iq
            Ir_sys = mc.s_ratio * (Id * sd + Iq * cd)
            Ii_sys = mc.s_ratio * (-Id * cd + Iq * sd)
        else
            Id = 0.0; Iq = 0.0; Pe = 0.0; Ir_sys = 0.0; Ii_sys = 0.0
        end
        exc_idx = 0; sp.exciter.kind === :ieee_st1a && (exc_idx = idx; idx += 2)
        gov_idx = 0; sp.governor.kind === :tgov1 && (gov_idx = idx; idx += 2)
        pss_idx = 0; sp.pss.kind === :pss1a && (pss_idx = idx; idx += 3)
        v_pss = 0.0
        if pss_idx > 0
            ps = sp.pss
            xw = xm[pss_idx + 1]; x1 = xm[pss_idx + 2]; x2 = xm[pss_idx + 3]
            u_w = ps.ks * (omega - 1.0) - xw
            y1 = x1 + (ps.t1_s / ps.t2_s) * (u_w - x1)
            y2 = x2 + (ps.t3_s / ps.t4_s) * (y1 - x2)
            v_pss = clamp(y2, ps.vs_min_pu, ps.vs_max_pu)
        end
        Efd = exc_idx > 0 ? clamp(xm[exc_idx + 2], sp.exciter.efd_min_pu, sp.exciter.efd_max_pu) : mc.efd0_pu
        Pm = if gov_idx > 0
            gv = sp.governor
            online ? (xm[gov_idx + 2] + (gv.t2_s / gv.t3_s) * (xm[gov_idx + 1] - xm[gov_idx + 2]) - gv.dt_pu * (omega - 1.0)) : 0.0
        else
            online ? mc.pm0_pu : 0.0
        end
        fx_m[1] = m.omega_s * (omega - 1.0)
        fx_m[2] = Pm - Pe - sp.d_pu * (omega - 1.0)
        if sp.model === :two_axis
            fx_m[3] = Efd - xm[3] - (sp.xd_pu - sp.xdp_pu) * Id
            fx_m[4] = -xm[4] + (sp.xq_pu - sp.xqp_pu) * Iq
        elseif sp.model === :subtransient
            kd = (sp.xdp_pu - sp.xdpp_pu) / ((sp.xdp_pu - sp.xl_pu)^2)
            kq = (sp.xqp_pu - sp.xqpp_pu) / ((sp.xqp_pu - sp.xl_pu)^2)
            fx_m[3] = Efd - xm[3] - (sp.xd_pu - sp.xdp_pu) * (Id - kd * (xm[5] + (sp.xdp_pu - sp.xl_pu) * Id - xm[3]))
            fx_m[4] = -xm[4] + (sp.xq_pu - sp.xqp_pu) * (Iq - kq * (xm[4] + (sp.xqp_pu - sp.xl_pu) * Iq - xm[6]))
            fx_m[5] = -xm[5] + xm[3] - (sp.xdp_pu - sp.xl_pu) * Id
            fx_m[6] = -xm[6] + xm[4] + (sp.xqp_pu - sp.xl_pu) * Iq
        end
        if exc_idx > 0
            ex = sp.exciter
            vm = xm[exc_idx + 1]; vr = xm[exc_idx + 2]
            fx_m[exc_idx + 1] = hypot(Vr, Vi) - vm
            rhs_vr = ex.ka * (mc.vref_pu + v_pss - vm) - vr
            if (vr >= ex.efd_max_pu && rhs_vr > 0.0) || (vr <= ex.efd_min_pu && rhs_vr < 0.0)
                rhs_vr = 0.0
            end
            fx_m[exc_idx + 2] = rhs_vr
        end
        if gov_idx > 0
            gv = sp.governor
            u_cmd = clamp(mc.pm0_pu - (omega - 1.0) / gv.droop_r, gv.p_min_pu, gv.p_max_pu)
            fx_m[gov_idx + 1] = u_cmd - xm[gov_idx + 1]
            fx_m[gov_idx + 2] = xm[gov_idx + 1] - xm[gov_idx + 2]
        end
        if pss_idx > 0
            ps = sp.pss
            xw = xm[pss_idx + 1]; x1 = xm[pss_idx + 2]; x2 = xm[pss_idx + 3]
            u_w = ps.ks * (omega - 1.0) - xw
            y1 = x1 + (ps.t1_s / ps.t2_s) * (u_w - x1)
            fx_m[pss_idx + 1] = u_w
            fx_m[pss_idx + 2] = u_w - x1
            fx_m[pss_idx + 3] = y1 - x2
        end
        return (-Ir_sys, -Ii_sys) # contribution to KCL residual fy
    end

    for mc in m.machines
        nx_m = mc.nx_local
        b = mc.bus_idx
        rb, ib = y_off + 2 * b - 1, y_off + 2 * b
        Vr = y_loc[2 * b - 1]
        Vi = y_loc[2 * b]
        online = z_loc[mc.z_online_idx] > 0.5
        xm = Float64[x_loc[mc.x_offset + j] for j in 1:nx_m]
        fx0 = zeros(Float64, nx_m)
        fxp = zeros(Float64, nx_m)
        gr0, gi0 = _eval_single_machine_local!(fx0, mc, xm, Vr, Vi, online)

        # Derivatives w.r.t. machine local differential states xm[j]
        for j in 1:nx_m
            eps_j = 1.0e-7 * max(1.0, abs(xm[j]))
            old = xm[j]
            xm[j] = old + eps_j
            grp, gip = _eval_single_machine_local!(fxp, mc, xm, Vr, Vi, online)
            xm[j] = old
            col_x = x_off + mc.x_offset + j
            for i in 1:nx_m
                val = (fxp[i] - fx0[i]) / eps_j
                if val != 0.0
                    push!(tr.fx_I, x_off + mc.x_offset + i); push!(tr.fx_J, col_x); push!(tr.fx_V, val)
                end
            end
            dg_r = (grp - gr0) / eps_j
            dg_i = (gip - gi0) / eps_j
            if dg_r != 0.0
                push!(tr.gx_I, rb); push!(tr.gx_J, col_x); push!(tr.gx_V, dg_r)
            end
            if dg_i != 0.0
                push!(tr.gx_I, ib); push!(tr.gx_J, col_x); push!(tr.gx_V, dg_i)
            end
        end

        # Derivatives w.r.t. terminal bus voltages Vr, Vi
        er = 1.0e-7 * max(1.0, abs(Vr))
        grp, gip = _eval_single_machine_local!(fxp, mc, xm, Vr + er, Vi, online)
        for i in 1:nx_m
            val = (fxp[i] - fx0[i]) / er
            if val != 0.0
                push!(tr.fy_I, x_off + mc.x_offset + i); push!(tr.fy_J, rb); push!(tr.fy_V, val)
            end
        end
        push!(tr.gy_I, rb); push!(tr.gy_J, rb); push!(tr.gy_V, (grp - gr0) / er)
        push!(tr.gy_I, ib); push!(tr.gy_J, rb); push!(tr.gy_V, (gip - gi0) / er)

        ei = 1.0e-7 * max(1.0, abs(Vi))
        grp, gip = _eval_single_machine_local!(fxp, mc, xm, Vr, Vi + ei, online)
        for i in 1:nx_m
            val = (fxp[i] - fx0[i]) / ei
            if val != 0.0
                push!(tr.fy_I, x_off + mc.x_offset + i); push!(tr.fy_J, ib); push!(tr.fy_V, val)
            end
        end
        push!(tr.gy_I, rb); push!(tr.gy_J, ib); push!(tr.gy_V, (grp - gr0) / ei)
        push!(tr.gy_I, ib); push!(tr.gy_J, ib); push!(tr.gy_V, (gip - gi0) / ei)
    end

    # 3. Local sparse induction motor blocks (3 states + 2 bus voltages each)
    function _eval_single_motor_local!(fx_mt::Vector{Float64}, mt::_IndexedMotor, xm::Vector{Float64}, Vr::Float64, Vi::Float64)
        sp = mt.spec
        edp, eqp, slip = xm[1], xm[2], xm[3]
        det_m = sp.rs_pu^2 + mt.xp_pu^2
        dr = Vr - edp; di = Vi - eqp
        Id = (sp.rs_pu * dr + mt.xp_pu * di) / det_m
        Iq = (-mt.xp_pu * dr + sp.rs_pu * di) / det_m
        Te = edp * Id + eqp * Iq
        wr = 1.0 - slip
        Tm = mt.tm0_pu * (sp.torque_a + sp.torque_b * wr + sp.torque_c * wr * wr)
        fx_mt[1] = -(edp + (mt.x0_pu - mt.xp_pu) * Iq) + mt.t0p_s * slip * m.omega_s * eqp
        fx_mt[2] = -(eqp - (mt.x0_pu - mt.xp_pu) * Id) - mt.t0p_s * slip * m.omega_s * edp
        fx_mt[3] = Tm - Te
        return (mt.s_ratio * Id, mt.s_ratio * Iq)
    end

    for mt in m.motors
        b = mt.bus_idx
        rb, ib = y_off + 2 * b - 1, y_off + 2 * b
        Vr = y_loc[2 * b - 1]; Vi = y_loc[2 * b]
        xm = Float64[x_loc[mt.x_offset + 1], x_loc[mt.x_offset + 2], x_loc[mt.x_offset + 3]]
        fx0 = zeros(Float64, 3); fxp = zeros(Float64, 3)
        gr0, gi0 = _eval_single_motor_local!(fx0, mt, xm, Vr, Vi)
        for j in 1:3
            eps_j = 1.0e-7 * max(1.0, abs(xm[j]))
            old = xm[j]; xm[j] = old + eps_j
            grp, gip = _eval_single_motor_local!(fxp, mt, xm, Vr, Vi)
            xm[j] = old
            col_x = x_off + mt.x_offset + j
            for i in 1:3
                val = (fxp[i] - fx0[i]) / eps_j
                if val != 0.0
                    push!(tr.fx_I, x_off + mt.x_offset + i); push!(tr.fx_J, col_x); push!(tr.fx_V, val)
                end
            end
            dg_r = (grp - gr0) / eps_j; dg_i = (gip - gi0) / eps_j
            dg_r != 0.0 && (push!(tr.gx_I, rb); push!(tr.gx_J, col_x); push!(tr.gx_V, dg_r))
            dg_i != 0.0 && (push!(tr.gx_I, ib); push!(tr.gx_J, col_x); push!(tr.gx_V, dg_i))
        end
        er = 1.0e-7 * max(1.0, abs(Vr))
        grp, gip = _eval_single_motor_local!(fxp, mt, xm, Vr + er, Vi)
        for i in 1:3
            val = (fxp[i] - fx0[i]) / er
            val != 0.0 && (push!(tr.fy_I, x_off + mt.x_offset + i); push!(tr.fy_J, rb); push!(tr.fy_V, val))
        end
        push!(tr.gy_I, rb); push!(tr.gy_J, rb); push!(tr.gy_V, (grp - gr0) / er)
        push!(tr.gy_I, ib); push!(tr.gy_J, rb); push!(tr.gy_V, (gip - gi0) / er)

        ei = 1.0e-7 * max(1.0, abs(Vi))
        grp, gip = _eval_single_motor_local!(fxp, mt, xm, Vr, Vi + ei)
        for i in 1:3
            val = (fxp[i] - fx0[i]) / ei
            val != 0.0 && (push!(tr.fy_I, x_off + mt.x_offset + i); push!(tr.fy_J, ib); push!(tr.fy_V, val))
        end
        push!(tr.gy_I, rb); push!(tr.gy_J, ib); push!(tr.gy_V, (grp - gr0) / ei)
        push!(tr.gy_I, ib); push!(tr.gy_J, ib); push!(tr.gy_V, (gip - gi0) / ei)
    end

    # 4. Local sparse IBR/BESS blocks (6-7 states + 2 terminal bus voltages + optional shared COI fleet coupling)
    if !isempty(m.ibrs)
        omega_coi = 1.0 + df_coi
        fleet_alloc0 = _compute_fleet_ffr_dispatch(m.ibrs, x_loc, omega_coi, m.frequency_hz)
        ke_den = 0.0
        for mc in m.machines
            z_loc[mc.z_online_idx] > 0.5 && (ke_den += mc.spec.h_s * mc.spec.mva_base)
        end
        has_shared_fleet = any(ib -> ib.spec.ffr.sensing === :shared_coi && ib.spec.ffr.mode !== :none, m.ibrs)
        fleet_alloc_w = has_shared_fleet ? _compute_fleet_ffr_dispatch(m.ibrs, x_loc, omega_coi + 1.0e-7, m.frequency_hz) : fleet_alloc0
        x_pert = has_shared_fleet ? collect(Float64, x_loc) : Float64[]
        for (ii, ib) in enumerate(m.ibrs)
            nx_i = ib.nx_local
            b = ib.bus_idx
            rb, ibus = y_off + 2 * b - 1, y_off + 2 * b
            Vr = y_loc[2 * b - 1]
            Vi = y_loc[2 * b]
            xi = Float64[x_loc[ib.x_offset + j] for j in 1:nx_i]
            fx0 = zeros(Float64, nx_i)
            fxp = zeros(Float64, nx_i)
            o0 = _eval_ibr_local!(fx0, ib, xi, Vr, Vi, omega_coi, m.frequency_hz, m.omega_s; p_req_override_mw = fleet_alloc0[ii])

            for j in 1:nx_i
                eps_j = 1.0e-7 * max(1.0, abs(xi[j]))
                old = xi[j]; xi[j] = old + eps_j
                p_ov = fleet_alloc0[ii]
                if has_shared_fleet && !isnan(p_ov) && (j == nx_i || j == nx_i - 2)
                    x_pert[ib.x_offset + j] = old + eps_j
                    fa_p = _compute_fleet_ffr_dispatch(m.ibrs, x_pert, omega_coi, m.frequency_hz)
                    p_ov = fa_p[ii]
                    # Also stamp cross-site fleet redistribution derivatives df_other / d(xi[j])
                    col_x_cross = x_off + ib.x_offset + j
                    for (jj, ib_o) in enumerate(m.ibrs)
                        jj == ii && continue
                        isnan(fleet_alloc0[jj]) && continue
                        dp_cross = (fa_p[jj] - fleet_alloc0[jj]) / eps_j
                        if abs(dp_cross) > 1.0e-12
                            row_ffr_o = x_off + ib_o.x_offset + (ib_o.spec.control_mode === :gfl ? 6 : 5)
                            push!(tr.fx_I, row_ffr_o); push!(tr.fx_J, col_x_cross); push!(tr.fx_V, dp_cross)
                        end
                    end
                    x_pert[ib.x_offset + j] = old
                end
                op = _eval_ibr_local!(fxp, ib, xi, Vr, Vi, omega_coi, m.frequency_hz, m.omega_s; p_req_override_mw = p_ov)
                xi[j] = old
                col_x = x_off + ib.x_offset + j
                for i in 1:nx_i
                    val = (fxp[i] - fx0[i]) / eps_j
                    val != 0.0 && (push!(tr.fx_I, x_off + ib.x_offset + i); push!(tr.fx_J, col_x); push!(tr.fx_V, val))
                end
                dg_r = (op.kcl_r - o0.kcl_r) / eps_j
                dg_i = (op.kcl_i - o0.kcl_i) / eps_j
                dg_r != 0.0 && (push!(tr.gx_I, rb);   push!(tr.gx_J, col_x); push!(tr.gx_V, dg_r))
                dg_i != 0.0 && (push!(tr.gx_I, ibus); push!(tr.gx_J, col_x); push!(tr.gx_V, dg_i))
            end

            er = 1.0e-7 * max(1.0, abs(Vr))
            op_r = _eval_ibr_local!(fxp, ib, xi, Vr + er, Vi, omega_coi, m.frequency_hz, m.omega_s; p_req_override_mw = fleet_alloc0[ii])
            for i in 1:nx_i
                val = (fxp[i] - fx0[i]) / er
                val != 0.0 && (push!(tr.fy_I, x_off + ib.x_offset + i); push!(tr.fy_J, rb); push!(tr.fy_V, val))
            end
            push!(tr.gy_I, rb);   push!(tr.gy_J, rb); push!(tr.gy_V, (op_r.kcl_r - o0.kcl_r) / er)
            push!(tr.gy_I, ibus); push!(tr.gy_J, rb); push!(tr.gy_V, (op_r.kcl_i - o0.kcl_i) / er)

            ei = 1.0e-7 * max(1.0, abs(Vi))
            op_i = _eval_ibr_local!(fxp, ib, xi, Vr, Vi + ei, omega_coi, m.frequency_hz, m.omega_s; p_req_override_mw = fleet_alloc0[ii])
            for i in 1:nx_i
                val = (fxp[i] - fx0[i]) / ei
                val != 0.0 && (push!(tr.fy_I, x_off + ib.x_offset + i); push!(tr.fy_J, ibus); push!(tr.fy_V, val))
            end
            push!(tr.gy_I, rb);   push!(tr.gy_J, ibus); push!(tr.gy_V, (op_i.kcl_r - o0.kcl_r) / ei)
            push!(tr.gy_I, ibus); push!(tr.gy_J, ibus); push!(tr.gy_V, (op_i.kcl_i - o0.kcl_i) / ei)

            # Shared-COI fleet feedback coupling df_ibr / d(omega_mc)
            if ib.spec.ffr.sensing === :shared_coi && ib.spec.ffr.mode !== :none && ke_den > 0.0
                ew = 1.0e-7
                _eval_ibr_local!(fxp, ib, xi, Vr, Vi, omega_coi + ew, m.frequency_hz, m.omega_s; p_req_override_mw = fleet_alloc_w[ii])
                for mc in m.machines
                    z_loc[mc.z_online_idx] > 0.5 || continue
                    w_frac = (mc.spec.h_s * mc.spec.mva_base) / ke_den
                    col_w = x_off + mc.x_offset + 2
                    for i in 1:nx_i
                        val = ((fxp[i] - fx0[i]) / ew) * w_frac
                        val != 0.0 && (push!(tr.fx_I, x_off + ib.x_offset + i); push!(tr.fx_J, col_w); push!(tr.fx_V, val))
                    end
                end
            end
        end
    end

    # Sparse local-block Jacobian for FACTS and HVDC devices
    if !isempty(m.facts_devices)
        @inbounds for fc in m.facts_devices
            nx_f = fc.nx_local
            b1 = fc.bus_from_idx
            b2 = fc.bus_to_idx
            rb1 = y_off + 2 * b1 - 1; ib1 = y_off + 2 * b1
            Vr1 = y_loc[2 * b1 - 1]; Vi1 = y_loc[2 * b1]
            Vr2 = b2 > 0 ? y_loc[2 * b2 - 1] : 0.0
            Vi2 = b2 > 0 ? y_loc[2 * b2]     : 0.0
            z_blk = z_loc[fc.z_block_idx]
            z_tap = z_loc[fc.z_tap_idx]
            z_spd = z_loc[fc.z_setpoint_idx]

            xf = Float64[x_loc[fc.x_offset + j] for j in 1:nx_f]
            fx0 = zeros(Float64, nx_f)
            fxp = zeros(Float64, nx_f)
            o0 = _eval_facts_local!(fx0, fc, xf, Vr1, Vi1, Vr2, Vi2, z_blk, z_tap, z_spd)

            for j in 1:nx_f
                eps_j = 1.0e-7 * max(1.0, abs(xf[j]))
                old = xf[j]; xf[j] = old + eps_j
                op = _eval_facts_local!(fxp, fc, xf, Vr1, Vi1, Vr2, Vi2, z_blk, z_tap, z_spd)
                xf[j] = old
                col_x = x_off + fc.x_offset + j
                for i in 1:nx_f
                    val = (fxp[i] - fx0[i]) / eps_j
                    val != 0.0 && (push!(tr.fx_I, x_off + fc.x_offset + i); push!(tr.fx_J, col_x); push!(tr.fx_V, val))
                end
                dg1r = (op.kcl1_r - o0.kcl1_r) / eps_j
                dg1i = (op.kcl1_i - o0.kcl1_i) / eps_j
                dg1r != 0.0 && (push!(tr.gx_I, rb1); push!(tr.gx_J, col_x); push!(tr.gx_V, dg1r))
                dg1i != 0.0 && (push!(tr.gx_I, ib1); push!(tr.gx_J, col_x); push!(tr.gx_V, dg1i))
                if b2 > 0
                    rb2 = y_off + 2 * b2 - 1; ib2 = y_off + 2 * b2
                    dg2r = (op.kcl2_r - o0.kcl2_r) / eps_j
                    dg2i = (op.kcl2_i - o0.kcl2_i) / eps_j
                    dg2r != 0.0 && (push!(tr.gx_I, rb2); push!(tr.gx_J, col_x); push!(tr.gx_V, dg2r))
                    dg2i != 0.0 && (push!(tr.gx_I, ib2); push!(tr.gx_J, col_x); push!(tr.gx_V, dg2i))
                end
            end

            # Perturb bus_from (Vr1, Vi1)
            er1 = 1.0e-7 * max(1.0, abs(Vr1))
            op1r = _eval_facts_local!(fxp, fc, xf, Vr1 + er1, Vi1, Vr2, Vi2, z_blk, z_tap, z_spd)
            for i in 1:nx_f
                val = (fxp[i] - fx0[i]) / er1
                val != 0.0 && (push!(tr.fy_I, x_off + fc.x_offset + i); push!(tr.fy_J, rb1); push!(tr.fy_V, val))
            end
            push!(tr.gy_I, rb1); push!(tr.gy_J, rb1); push!(tr.gy_V, (op1r.kcl1_r - o0.kcl1_r) / er1)
            push!(tr.gy_I, ib1); push!(tr.gy_J, rb1); push!(tr.gy_V, (op1r.kcl1_i - o0.kcl1_i) / er1)
            if b2 > 0
                rb2 = y_off + 2 * b2 - 1; ib2 = y_off + 2 * b2
                push!(tr.gy_I, rb2); push!(tr.gy_J, rb1); push!(tr.gy_V, (op1r.kcl2_r - o0.kcl2_r) / er1)
                push!(tr.gy_I, ib2); push!(tr.gy_J, rb1); push!(tr.gy_V, (op1r.kcl2_i - o0.kcl2_i) / er1)
            end

            ei1 = 1.0e-7 * max(1.0, abs(Vi1))
            op1i = _eval_facts_local!(fxp, fc, xf, Vr1, Vi1 + ei1, Vr2, Vi2, z_blk, z_tap, z_spd)
            for i in 1:nx_f
                val = (fxp[i] - fx0[i]) / ei1
                val != 0.0 && (push!(tr.fy_I, x_off + fc.x_offset + i); push!(tr.fy_J, ib1); push!(tr.fy_V, val))
            end
            push!(tr.gy_I, rb1); push!(tr.gy_J, ib1); push!(tr.gy_V, (op1i.kcl1_r - o0.kcl1_r) / ei1)
            push!(tr.gy_I, ib1); push!(tr.gy_J, ib1); push!(tr.gy_V, (op1i.kcl1_i - o0.kcl1_i) / ei1)
            if b2 > 0
                rb2 = y_off + 2 * b2 - 1; ib2 = y_off + 2 * b2
                push!(tr.gy_I, rb2); push!(tr.gy_J, ib1); push!(tr.gy_V, (op1i.kcl2_r - o0.kcl2_r) / ei1)
                push!(tr.gy_I, ib2); push!(tr.gy_J, ib1); push!(tr.gy_V, (op1i.kcl2_i - o0.kcl2_i) / ei1)
            end

            # Perturb bus_to (Vr2, Vi2) for 2-port FACTS/HVDC
            if b2 > 0
                rb2 = y_off + 2 * b2 - 1; ib2 = y_off + 2 * b2
                er2 = 1.0e-7 * max(1.0, abs(Vr2))
                op2r = _eval_facts_local!(fxp, fc, xf, Vr1, Vi1, Vr2 + er2, Vi2, z_blk, z_tap, z_spd)
                for i in 1:nx_f
                    val = (fxp[i] - fx0[i]) / er2
                    val != 0.0 && (push!(tr.fy_I, x_off + fc.x_offset + i); push!(tr.fy_J, rb2); push!(tr.fy_V, val))
                end
                push!(tr.gy_I, rb1); push!(tr.gy_J, rb2); push!(tr.gy_V, (op2r.kcl1_r - o0.kcl1_r) / er2)
                push!(tr.gy_I, ib1); push!(tr.gy_J, rb2); push!(tr.gy_V, (op2r.kcl1_i - o0.kcl1_i) / er2)
                push!(tr.gy_I, rb2); push!(tr.gy_J, rb2); push!(tr.gy_V, (op2r.kcl2_r - o0.kcl2_r) / er2)
                push!(tr.gy_I, ib2); push!(tr.gy_J, rb2); push!(tr.gy_V, (op2r.kcl2_i - o0.kcl2_i) / er2)

                ei2 = 1.0e-7 * max(1.0, abs(Vi2))
                op2i = _eval_facts_local!(fxp, fc, xf, Vr1, Vi1, Vr2, Vi2 + ei2, z_blk, z_tap, z_spd)
                for i in 1:nx_f
                    val = (fxp[i] - fx0[i]) / ei2
                    val != 0.0 && (push!(tr.fy_I, x_off + fc.x_offset + i); push!(tr.fy_J, ib2); push!(tr.fy_V, val))
                end
                push!(tr.gy_I, rb1); push!(tr.gy_J, ib2); push!(tr.gy_V, (op2i.kcl1_r - o0.kcl1_r) / ei2)
                push!(tr.gy_I, ib1); push!(tr.gy_J, ib2); push!(tr.gy_V, (op2i.kcl1_i - o0.kcl1_i) / ei2)
                push!(tr.gy_I, rb2); push!(tr.gy_J, ib2); push!(tr.gy_V, (op2i.kcl2_r - o0.kcl2_r) / ei2)
                push!(tr.gy_I, ib2); push!(tr.gy_J, ib2); push!(tr.gy_V, (op2i.kcl2_i - o0.kcl2_i) / ei2)
            end
        end
    end

    return nothing
end

# Directed zero-crossing surfaces for automatic UFLS relays
function event_surfaces(m::RMSNetworkDynamicModel)
    return DAEEventSurfaceSpec[
        DAEEventSurfaceSpec(id = "ufls.$(u.spec.id)", direction = :falling, priority = u.spec.priority)
        for u in m.ufls
    ]
end

function evaluate_event_surface(m::RMSNetworkDynamicModel, sidx::Int, x_loc, _yl, z_loc, _xg, _yg, _t::Float64)::Float64
    u = m.ufls[sidx]
    z_loc[u.z_tripped_idx] > 0.5 && return 1.0
    f_coi_hz = m.frequency_hz * _coi_omega_pu(m, x_loc, z_loc)
    return f_coi_hz - u.spec.f_pickup_hz
end

function apply_event_transition!(m::RMSNetworkDynamicModel, sidx::Int, _xl, _yl, z_loc, _xg, _yg, _t::Float64)
    u = m.ufls[sidx]
    if z_loc[u.z_tripped_idx] < 0.5
        z_loc[u.z_tripped_idx] = 1.0
        sc_idx = _z_load_scale(m, u.bus_idx)
        z_loc[sc_idx] = max(0.0, z_loc[sc_idx] * (1.0 - u.spec.shed_fraction))
    end
    return nothing
end

# ---------------------------------------------------------------------------
# Validation and Exact Operating-Point Initialization (REQ-DAE-INITIALIZATION-001)
# ---------------------------------------------------------------------------

function validate_rms_case(c::RMSDynamicsCase)::Vector{String}
    errors = String[]
    isempty(strip(c.revision)) && push!(errors, "RMS case revision must be non-empty")
    isempty(c.machines) && push!(errors, "at least one RMSSynchronousMachineSpec is required")
    (isfinite(c.t_start_s) && isfinite(c.t_stop_s) && c.t_stop_s >= c.t_start_s) ||
        push!(errors, "time horizon must be finite with t_stop_s >= t_start_s")
    (isfinite(c.v_low_zip_pu) && 0.0 < c.v_low_zip_pu <= 1.0) ||
        push!(errors, "v_low_zip_pu must lie in (0, 1]")

    bus_set = Set(b.id for b in c.power_flow_case.buses)
    gen_set = Set(g.id for g in c.power_flow_case.generators)
    br_set = Set(br.id for br in c.power_flow_case.branches)

    seen_mach = Set{String}()
    for mc in c.machines
        mc.id in seen_mach && push!(errors, "duplicate machine id: $(mc.id)")
        push!(seen_mach, mc.id)
        mc.bus in bus_set || push!(errors, "machine $(mc.id) references unknown bus $(mc.bus)")
        mc.generator_id in gen_set || push!(errors, "machine $(mc.id) references unknown generator_id $(mc.generator_id)")
        mc.model in SUPPORTED_MACHINE_MODELS || push!(errors, "unsupported machine model $(mc.model) on $(mc.id)")
        mc.mva_base > 0.0 || push!(errors, "machine $(mc.id) mva_base must be positive")
        mc.h_s > 0.0 || push!(errors, "machine $(mc.id) inertia h_s must be positive")
        mc.xdp_pu > 0.0 || push!(errors, "machine $(mc.id) xdp_pu must be positive")
        if mc.model !== :classical
            (mc.xd_pu >= mc.xdp_pu > 0.0 && mc.xq_pu >= mc.xqp_pu > 0.0) ||
                push!(errors, "machine $(mc.id) must satisfy xd >= xdp > 0 and xq >= xqp > 0")
            (mc.td0p_s > 0.0 && mc.tq0p_s > 0.0) || push!(errors, "machine $(mc.id) transient time constants must be positive")
        end
        if mc.model === :subtransient
            (mc.xdp_pu > mc.xdpp_pu > mc.xl_pu >= 0.0 && mc.xqp_pu > mc.xqpp_pu > mc.xl_pu >= 0.0) ||
                push!(errors, "machine $(mc.id) must satisfy xdp > xdpp > xl >= 0 and xqp > xqpp > xl >= 0")
            (mc.td0pp_s > 0.0 && mc.tq0pp_s > 0.0) || push!(errors, "machine $(mc.id) subtransient time constants must be positive")
        end
        mc.exciter.kind in SUPPORTED_EXCITER_MODELS || push!(errors, "unsupported exciter $(mc.exciter.kind) on $(mc.id)")
        mc.governor.kind in SUPPORTED_GOVERNOR_MODELS || push!(errors, "unsupported governor $(mc.governor.kind) on $(mc.id)")
        mc.pss.kind in SUPPORTED_PSS_MODELS || push!(errors, "unsupported PSS $(mc.pss.kind) on $(mc.id)")
    end

    for mt in c.motors
        mt.bus in bus_set || push!(errors, "motor $(mt.id) references unknown bus $(mt.bus)")
        (mt.mva_base > 0.0 && mt.h_s > 0.0 && mt.xm_pu > 0.0 && mt.rr_pu > 0.0) ||
            push!(errors, "motor $(mt.id) parameters must be positive")
    end

    _validate_ibr_specs!(errors, c.ibrs, bus_set, gen_set)
    _validate_facts_specs!(errors, c.facts_devices, bus_set)
    facts_set = Set(f.id for f in c.facts_devices)
    for fc in c.facts_devices
        if fc.replaces_branch_id !== nothing && !(fc.replaces_branch_id in br_set)
            push!(errors, "FACTS/HVDC $(fc.id) replaces unknown branch $(fc.replaces_branch_id)")
        end
    end

    for ev in c.events
        ev.kind in SUPPORTED_EVENT_KINDS || push!(errors, "unsupported event kind $(ev.kind) on $(ev.id)")
        if ev.kind in (:bus_fault, :clear_fault, :load_step)
            ev.target_id in bus_set || push!(errors, "event $(ev.id) targets unknown bus $(ev.target_id)")
        elseif ev.kind in (:branch_trip, :branch_reclose)
            ev.target_id in br_set || push!(errors, "event $(ev.id) targets unknown branch $(ev.target_id)")
        elseif ev.kind === :generator_trip
            ev.target_id in seen_mach || push!(errors, "event $(ev.id) targets unknown machine $(ev.target_id)")
        elseif ev.kind in (:facts_block, :facts_unblock, :facts_tap_step, :facts_setpoint_step)
            ev.target_id in facts_set || push!(errors, "event $(ev.id) targets unknown FACTS/HVDC device $(ev.target_id)")
        end
    end

    for u in c.ufls
        u.bus in bus_set || push!(errors, "UFLS $(u.id) references unknown bus $(u.bus)")
        (0.0 < u.f_pickup_hz < c.power_flow_case.frequency_hz) || push!(errors, "UFLS $(u.id) pickup frequency out of range")
        (0.0 < u.shed_fraction <= 1.0) || push!(errors, "UFLS $(u.id) shed_fraction must be in (0, 1]")
    end
    return errors
end

function _branch_admittances(br::BalancedBranch)
    if br.kind === :breaker && br.r_pu == 0.0 && br.x_pu == 0.0
        # High-conductance closed breaker admittance for RMS network matrix
        y_s = ComplexF64(1.0e5, 0.0)
    else
        y_s = inv(ComplexF64(br.r_pu, br.x_pu))
    end
    y_sh = ComplexF64(0.0, 0.5 * br.b_ch_pu)
    y_m = ComplexF64(br.g_m_pu, br.b_m_pu)
    a = br.tap_ratio * cis(deg2rad(br.shift_deg))
    a2 = br.tap_ratio * br.tap_ratio
    y_ff = (y_s + y_sh) / a2 + y_m
    y_ft = -y_s / conj(a)
    y_tf = -y_s / a
    y_tt = y_s + y_sh
    return (y_ff, y_ft, y_tf, y_tt)
end

function _solve_motor_initial_slip(sp::RMSInductionMotorSpec, Vmag::Float64, p_motor_pu::Float64)
    # Solve steady-state active power absorbed by induction motor:
    # Z_eq(s) = Rs + j*Xs + (j*Xm * (Rr/s + j*Xr)) / (Rr/s + j*(Xm + Xr))
    # P(s) = V^2 * Re(1 / Z_eq(s)) = p_motor_pu (on motor base)
    # Monotone on normal operating branch s in [1e-6, s_pullout].
    function motor_p_q(s::Float64)
        z_r = ComplexF64(sp.rr_pu / s, sp.xr_pu)
        z_m = ComplexF64(0.0, sp.xm_pu)
        z_par = (z_m * z_r) / (z_m + z_r)
        z_tot = ComplexF64(sp.rs_pu, sp.xs_pu) + z_par
        i_cplx = ComplexF64(Vmag, 0.0) / z_tot
        s_cplx = ComplexF64(Vmag, 0.0) * conj(i_cplx)
        return (real(s_cplx), imag(s_cplx), i_cplx)
    end
    # Find pullout slip by coarse scan
    s_lo = 1.0e-6
    s_hi = 0.25
    p_lo, _, _ = motor_p_q(s_lo)
    # Bracket on rising branch
    best_s = s_lo
    best_p = p_lo
    for k in 1:200
        sk = 1.0e-5 + (0.35 * k / 200.0)
        pk, _, _ = motor_p_q(sk)
        if pk >= p_motor_pu
            s_hi = sk
            break
        elseif pk > best_p
            best_p = pk
            best_s = sk
            s_lo = sk
        else
            throw(ArgumentError("motor $(sp.id) cannot draw $(p_motor_pu) pu at V=$(Vmag) pu (max P=$(best_p) pu)"))
        end
    end
    # Bisection to machine precision
    for _ in 1:80
        sm = 0.5 * (s_lo + s_hi)
        pm, _, _ = motor_p_q(sm)
        if pm < p_motor_pu
            s_lo = sm
        else
            s_hi = sm
        end
    end
    s0 = 0.5 * (s_lo + s_hi)
    p0, q0, _ = motor_p_q(s0)
    return (s0, p0, q0)
end

function _assemble_network_model_and_init(c::RMSDynamicsCase, op::BalancedOperatingPointResult)
    pf = c.power_flow_case
    # Strict cross-study signature & integrity binding (reject stale/mismatched operating points)
    intact(op) || throw(ArgumentError("BalancedOperatingPointResult failed output_digest integrity check"))
    current_result(pf, op) || throw(ArgumentError("BalancedOperatingPointResult is stale or does not match power_flow_case effective signature"))
    op.status === :converged || throw(ArgumentError("BalancedOperatingPointResult did not converge (status=$(op.status))"))

    base_mva = pf.base_mva
    freq_hz = pf.frequency_hz
    omega_s = 2.0 * pi * freq_hz

    bus_ids = [b.id for b in pf.buses]
    n_bus = length(bus_ids)
    bus_idx_map = Dict{String,Int}(bid => i for (i, bid) in enumerate(bus_ids))
    bus_op_map = Dict{String,Any}(br.id => br for br in op.buses)
    gen_op_map = Dict{String,Any}(gr.id => gr for gr in op.generators)

    # Initial rectangular bus voltages y0 = [Vr_1, Vi_1, ..., Vr_N, Vi_N]
    y0 = Vector{Float64}(undef, 2 * n_bus)
    for (i, bid) in enumerate(bus_ids)
        bo = bus_op_map[bid]
        y0[2 * i - 1] = bo.voltage_pu * cos(bo.angle_rad)
        y0[2 * i]     = bo.voltage_pu * sin(bo.angle_rad)
    end

    # Branches & fixed shunts
    idx_branches = _IndexedBranch[]
    for br in pf.branches
        y_ff, y_ft, y_tf, y_tt = _branch_admittances(br)
        push!(idx_branches, _IndexedBranch(
            br.id,
            bus_idx_map[br.from_bus],
            bus_idx_map[br.to_bus],
            real(y_ff), imag(y_ff),
            real(y_ft), imag(y_ft),
            real(y_tf), imag(y_tf),
            real(y_tt), imag(y_tt),
            br.closed,
        ))
    end

    shunt_g_pu = zeros(Float64, n_bus)
    shunt_b_pu = zeros(Float64, n_bus)
    for sh in pf.shunts
        sh.in_service || continue
        bi = bus_idx_map[sh.bus]
        shunt_g_pu[bi] += sh.g_mw / base_mva
        shunt_b_pu[bi] += sh.b_mvar / base_mva
    end

    # Aggregate bus ZIP loads (before subtracting dynamic motor share)
    p_ld_bus = zeros(Float64, n_bus)
    q_ld_bus = zeros(Float64, n_bus)
    zz_p = zeros(Float64, n_bus); zi_p = zeros(Float64, n_bus); zp_p = zeros(Float64, n_bus)
    zz_q = zeros(Float64, n_bus); zi_q = zeros(Float64, n_bus); zp_q = zeros(Float64, n_bus)
    for ld in pf.loads
        ld.in_service || continue
        bi = bus_idx_map[ld.bus]
        p_pu = ld.p_mw / base_mva
        q_pu = ld.q_mvar / base_mva
        p_ld_bus[bi] += p_pu
        q_ld_bus[bi] += q_pu
        zz_p[bi] += p_pu * ld.zip_z_p; zi_p[bi] += p_pu * ld.zip_i_p; zp_p[bi] += p_pu * ld.zip_p_p
        zz_q[bi] += q_pu * ld.zip_z_q; zi_q[bi] += q_pu * ld.zip_i_q; zp_q[bi] += q_pu * ld.zip_p_q
    end

    # Initialize synchronous machines exactly from power flow operating point
    diags = String[]
    x0 = Float64[]
    idx_machines = _IndexedMachine[]
    mach_points = RMSMachineInitPoint[]
    n_br = length(idx_branches)
    n_mach = length(c.machines)
    total_ke_mws = 0.0

    for (mi, sp) in enumerate(c.machines)
        bi = bus_idx_map[sp.bus]
        Vr, Vi = y0[2 * bi - 1], y0[2 * bi]
        Vc = ComplexF64(Vr, Vi)
        Vmag = abs(Vc)
        go = gen_op_map[sp.generator_id]
        s_ratio = sp.mva_base / base_mva
        # Machine terminal complex power on machine base
        P_m = go.p_mw / sp.mva_base
        Q_m = go.q_mvar / sp.mva_base
        Ic = conj(ComplexF64(P_m, Q_m) / Vc)

        x_off_m = length(x0)
        lim_viols = String[]

        if sp.model === :classical
            Ep_c = Vc + ComplexF64(sp.ra_pu, sp.xdp_pu) * Ic
            delta0 = angle(Ep_c)
            e_class = abs(Ep_c)
            sd, cd = sincos(delta0)
            Id0 = real(Ic) * sd - imag(Ic) * cd
            Iq0 = real(Ic) * cd + imag(Ic) * sd
            Pm0 = e_class * Iq0
            eqp0 = e_class; edp0 = 0.0; psi1d0 = 0.0; psi2q0 = 0.0; efd0 = e_class
            push!(x0, delta0, 1.0)
        else
            EQ_c = Vc + ComplexF64(sp.ra_pu, sp.xq_pu) * Ic
            delta0 = angle(EQ_c)
            sd, cd = sincos(delta0)
            Vd0 = Vr * sd - Vi * cd
            Vq0 = Vr * cd + Vi * sd
            Id0 = real(Ic) * sd - imag(Ic) * cd
            Iq0 = real(Ic) * cd + imag(Ic) * sd
            eqp0 = Vq0 + sp.ra_pu * Iq0 + sp.xdp_pu * Id0
            edp0 = (sp.xq_pu - sp.xqp_pu) * Iq0
            efd0 = eqp0 + (sp.xd_pu - sp.xdp_pu) * Id0
            if sp.model === :two_axis
                psi1d0 = 0.0; psi2q0 = 0.0
                Pm0 = edp0 * Id0 + eqp0 * Iq0 + (sp.xqp_pu - sp.xdp_pu) * Id0 * Iq0
                e_class = 0.0
                push!(x0, delta0, 1.0, eqp0, edp0)
            else
                psi1d0 = eqp0 - (sp.xdp_pu - sp.xl_pu) * Id0
                psi2q0 = edp0 + (sp.xqp_pu - sp.xl_pu) * Iq0
                gd1 = (sp.xdpp_pu - sp.xl_pu) / (sp.xdp_pu - sp.xl_pu)
                gd2 = (sp.xdp_pu - sp.xdpp_pu) / (sp.xdp_pu - sp.xl_pu)
                gq1 = (sp.xqpp_pu - sp.xl_pu) / (sp.xqp_pu - sp.xl_pu)
                gq2 = (sp.xqp_pu - sp.xqpp_pu) / (sp.xqp_pu - sp.xl_pu)
                eqpp0 = gd1 * eqp0 + gd2 * psi1d0
                edpp0 = gq1 * edp0 + gq2 * psi2q0
                Pm0 = edpp0 * Id0 + eqpp0 * Iq0 + (sp.xqpp_pu - sp.xdpp_pu) * Id0 * Iq0
                e_class = 0.0
                push!(x0, delta0, 1.0, eqp0, edp0, psi1d0, psi2q0)
            end
        end

        vref = Vmag
        if sp.exciter.kind === :ieee_st1a
            ex = sp.exciter
            vref = Vmag + efd0 / ex.ka
            if efd0 > ex.efd_max_pu || efd0 < ex.efd_min_pu
                msg = "machine $(sp.id) initial Efd=$(round(efd0; digits=4)) pu outside exciter limits [$(ex.efd_min_pu), $(ex.efd_max_pu)]"
                push!(lim_viols, msg); push!(diags, msg)
            end
            push!(x0, Vmag, efd0)
        end

        if sp.governor.kind === :tgov1
            gv = sp.governor
            if Pm0 > gv.p_max_pu || Pm0 < gv.p_min_pu
                msg = "machine $(sp.id) initial Pm=$(round(Pm0; digits=4)) pu outside governor limits [$(gv.p_min_pu), $(gv.p_max_pu)]"
                push!(lim_viols, msg); push!(diags, msg)
            end
            push!(x0, Pm0, Pm0)
        end

        if sp.pss.kind === :pss1a
            push!(x0, 0.0, 0.0, 0.0)
        end

        nx_loc = _machine_state_count(sp)
        z_on_idx = 2 * n_bus + n_br + mi
        push!(idx_machines, _IndexedMachine(sp, bi, s_ratio, x_off_m, nx_loc, z_on_idx, e_class, efd0, vref, Pm0))
        push!(mach_points, RMSMachineInitPoint(sp.id, sp.bus, sp.model, delta0, 1.0, eqp0, edp0, psi1d0, psi2q0, efd0, vref, Pm0, go.p_mw, go.q_mvar, lim_viols))
        if go.in_service
            total_ke_mws += sp.h_s * sp.mva_base
        end
    end

    # Initialize dynamic induction motors & subtract their steady-state (P, Q) from static bus load so bus KCL stays exact
    idx_motors = _IndexedMotor[]
    motor_points = RMSMotorInitPoint[]
    p_mot_bus_sys = zeros(Float64, n_bus)
    q_mot_bus_sys = zeros(Float64, n_bus)

    for sp in c.motors
        bi = bus_idx_map[sp.bus]
        Vr, Vi = y0[2 * bi - 1], y0[2 * bi]
        Vmag = hypot(Vr, Vi)
        s_ratio = sp.mva_base / base_mva
        p_mot_m = sp.p_mw / sp.mva_base

        x0_pu = sp.xs_pu + sp.xm_pu
        xp_pu = sp.xs_pu + (sp.xm_pu * sp.xr_pu) / (sp.xm_pu + sp.xr_pu)
        t0p_s = (sp.xr_pu + sp.xm_pu) / (omega_s * sp.rr_pu)

        s0, p0_m, q0_m = _solve_motor_initial_slip(sp, Vmag, p_mot_m)
        # Compute exact steady-state motor current & transient EMF in network (r, i) frame
        Vc = ComplexF64(Vr, Vi)
        Ic = conj(ComplexF64(p0_m, q0_m) / Vc)
        Id0, Iq0 = real(Ic), imag(Ic)
        edp0 = Vr - sp.rs_pu * Id0 + xp_pu * Iq0
        eqp0 = Vi - sp.rs_pu * Iq0 - xp_pu * Id0
        Te0 = edp0 * Id0 + eqp0 * Iq0
        wr0 = 1.0 - s0
        denom_t = sp.torque_a + sp.torque_b * wr0 + sp.torque_c * wr0 * wr0
        tm0 = Te0 / denom_t

        x_off_mt = length(x0)
        push!(x0, edp0, eqp0, s0)
        push!(idx_motors, _IndexedMotor(sp, bi, s_ratio, x_off_mt, x0_pu, xp_pu, t0p_s, tm0))
        p0_mw = p0_m * sp.mva_base
        q0_mvar = q0_m * sp.mva_base
        push!(motor_points, RMSMotorInitPoint(sp.id, sp.bus, s0, edp0, eqp0, tm0, p0_mw, q0_mvar))
        p_mot_bus_sys[bi] += p0_mw / base_mva
        q_mot_bus_sys[bi] += q0_mvar / base_mva
    end

    # Initialize all 8 FACTS/HVDC families with exact zero-artificial-settling equilibrium
    # and carve out their steady-state KCL power (net of any replaced PF branch) so bus KCL stays exact
    idx_facts = _IndexedFACTS[]
    facts_points = RMSFACTSHVDCInitPoint[]
    n_ufls = length(c.ufls)
    z_facts_base = 5 * n_bus + n_br + n_mach + n_ufls
    replaced_branch_ids = Set{String}()
    br_idx_by_id = Dict{String,Int}(br.id => i for (i, br) in enumerate(idx_branches))

    p_facts_carve = zeros(Float64, n_bus)
    q_facts_carve = zeros(Float64, n_bus)
    facts_z_init = Float64[]
    x0_facts_temp = Float64[]

    for (fi, sp) in enumerate(c.facts_devices)
        b1 = bus_idx_map[sp.bus_from]
        b2 = sp.bus_to === nothing ? 0 : bus_idx_map[sp.bus_to]
        Vr1 = y0[2 * b1 - 1]; Vi1 = y0[2 * b1]
        Vr2 = b2 > 0 ? y0[2 * b2 - 1] : 0.0
        Vi2 = b2 > 0 ? y0[2 * b2]     : 0.0
        vm1 = hypot(Vr1, Vi1)
        vm2 = b2 > 0 ? hypot(Vr2, Vi2) : 1.0
        s_ratio = sp.mva_base / base_mva
        fam = sp.family

        z_blk_idx = z_facts_base + 3 * (fi - 1) + 1
        z_tap_idx = z_facts_base + 3 * (fi - 1) + 2
        z_sp_idx  = z_facts_base + 3 * (fi - 1) + 3
        z_blk0 = sp.initially_blocked ? 1.0 : 0.0
        push!(facts_z_init, z_blk0, 1.0, 0.0)

        # If series FACTS replaces a PF branch, subtract that branch's initial KCL power from carve-out
        # and mark the passive branch open in z0
        p_br_rep1 = 0.0; q_br_rep1 = 0.0
        p_br_rep2 = 0.0; q_br_rep2 = 0.0
        if sp.replaces_branch_id !== nothing
            push!(replaced_branch_ids, sp.replaces_branch_id)
            bi_rep = br_idx_by_id[sp.replaces_branch_id]
            br_r = idx_branches[bi_rep]
            f_i, t_i = br_r.from_idx, br_r.to_idx
            vrf, vif = y0[2 * f_i - 1], y0[2 * f_i]
            vrt, vit = y0[2 * t_i - 1], y0[2 * t_i]
            if_r = (br_r.y_ff_r * vrf - br_r.y_ff_i * vif) + (br_r.y_ft_r * vrt - br_r.y_ft_i * vit)
            if_i = (br_r.y_ff_i * vrf + br_r.y_ff_r * vif) + (br_r.y_ft_i * vrt + br_r.y_ft_r * vit)
            it_r = (br_r.y_tf_r * vrf - br_r.y_tf_i * vif) + (br_r.y_tt_r * vrt - br_r.y_tt_i * vit)
            it_i = (br_r.y_tf_i * vrf + br_r.y_tf_r * vif) + (br_r.y_tt_i * vrt + br_r.y_tt_r * vit)
            if f_i == b1 && t_i == b2
                p_br_rep1 = vrf * if_r + vif * if_i; q_br_rep1 = vif * if_r - vrf * if_i
                p_br_rep2 = vrt * it_r + vit * it_i; q_br_rep2 = vit * it_r - vrt * it_i
            elseif f_i == b2 && t_i == b1
                p_br_rep2 = vrf * if_r + vif * if_i; q_br_rep2 = vif * if_r - vrf * if_i
                p_br_rep1 = vrt * it_r + vit * it_i; q_br_rep1 = vit * it_r - vrt * it_i
            end
        end

        lim_viols = String[]
        v_ref0 = isnan(sp.v_ref_pu) ? vm1 : sp.v_ref_pu
        p_ref0 = 0.0
        q_ref_from0 = sp.q_ref_from_mvar / sp.mva_base
        q_ref_to0 = isnan(sp.q_ref_to_mvar) ? 0.0 : sp.q_ref_to_mvar / sp.mva_base
        b0 = 0.0
        v_dc0 = 1.0
        i_dc0 = 0.0
        ca0 = cos(deg2rad(15.0))
        cg0 = cos(deg2rad(sp.gamma_min_deg))
        vsd0 = 0.0; vsq0 = 0.0
        x_loc0 = Float64[]

        if fam === :svc
            b0 = sp.initially_blocked ? 0.0 : clamp(q_ref_from0 / max(vm1 * vm1, 1.0e-6), sp.b_min_pu, sp.b_max_pu)
            x_loc0 = [b0, 0.0]
        elseif fam === :statcom
            b0 = sp.initially_blocked ? 0.0 : clamp(q_ref_from0 / max(vm1, 1.0e-6), -sp.i_max_pu, sp.i_max_pu)
            x_loc0 = [b0, 0.0, 1.0]
        elseif fam === :tcsc
            r_tot = sp.r_line_pu; x_tot = sp.x_line_pu
            z2 = r_tot * r_tot + x_tot * x_tot
            dvr = Vr1 - Vr2; dvi = Vi1 - Vi2
            Ir12 = (r_tot * dvr + x_tot * dvi) / z2
            Ii12 = (-x_tot * dvr + r_tot * dvi) / z2
            p12_0 = Vr1 * Ir12 + Vi1 * Ii12
            p_ref0 = isnan(sp.p_ref_mw) ? p12_0 : sp.p_ref_mw / sp.mva_base
            x_loc0 = [0.0, 0.0]
        elseif fam === :sssc
            r_s = sp.r_line_pu; x_s = sp.x_line_pu
            z2 = r_s * r_s + x_s * x_s
            dvr = Vr1 - Vr2; dvi = Vi1 - Vi2
            Ir12 = (r_s * dvr + x_s * dvi) / z2
            Ii12 = (-x_s * dvr + r_s * dvi) / z2
            p12_0 = Vr1 * Ir12 + Vi1 * Ii12
            p_ref0 = isnan(sp.p_ref_mw) ? p12_0 : sp.p_ref_mw / sp.mva_base
            x_loc0 = [0.0, 0.0]
        elseif fam === :upfc
            r_s = sp.r_line_pu; x_s = sp.x_line_pu
            z2 = r_s * r_s + x_s * x_s
            dvr = Vr1 - Vr2; dvi = Vi1 - Vi2
            Ir12 = (r_s * dvr + x_s * dvi) / z2
            Ii12 = (-x_s * dvr + r_s * dvi) / z2
            p_to0 = Vr2 * Ir12 + Vi2 * Ii12
            q_to0 = Vi2 * Ir12 - Vr2 * Ii12
            p_ref0 = isnan(sp.p_ref_mw) ? p_to0 : sp.p_ref_mw / sp.mva_base
            q_ref_to0 = isnan(sp.q_ref_to_mvar) ? q_to0 : sp.q_ref_to_mvar / sp.mva_base
            x_loc0 = [0.0, 0.0, 0.0, 1.0]
        elseif fam === :lcc_hvdc
            p_ref0 = isnan(sp.p_ref_mw) ? 0.0 : max(0.0, sp.p_ref_mw / sp.mva_base)
            c_k = 3.0 * sqrt(2.0) / pi
            x_k = 3.0 / pi
            vdr0 = c_k * sp.tap_r * vm1
            vdi0 = c_k * sp.tap_i * vm2
            cg0 = cos(deg2rad(sp.gamma_min_deg))
            if sp.initially_blocked || p_ref0 <= 0.0
                i_dc0 = 0.0
                ca0 = clamp((vdi0 * cg0) / max(vdr0, 1.0e-6), cos(deg2rad(sp.alpha_max_deg)), cos(deg2rad(sp.alpha_min_deg)))
                v_dc0 = vdi0 * cg0
            else
                # Solve P_ref0 = V_di0*cg0 * I_d + (R_dc - x_k*X_ci) * I_d^2
                qa = sp.r_dc_pu - x_k * sp.x_ci_pu
                qb = vdi0 * cg0
                qc = -p_ref0
                i_dc0 = if abs(qa) < 1.0e-12
                    p_ref0 / max(qb, 1.0e-6)
                else
                    disc = max(0.0, qb * qb - 4.0 * qa * qc)
                    (-qb + sqrt(disc)) / (2.0 * qa)
                end
                v_di = vdi0 * cg0 - x_k * sp.x_ci_pu * i_dc0
                v_dr = v_di + sp.r_dc_pu * i_dc0
                ca_req = (v_dr + x_k * sp.x_cr_pu * i_dc0) / max(vdr0, 1.0e-6)
                ca_max = cos(deg2rad(sp.alpha_min_deg))
                ca_min = cos(deg2rad(sp.alpha_max_deg))
                if ca_req > ca_max || ca_req < ca_min
                    msg = "LCC-HVDC $(sp.id) required cos(alpha)=$(round(ca_req; digits=4)) outside [$(round(ca_min; digits=4)), $(round(ca_max; digits=4))]"
                    push!(lim_viols, msg); push!(diags, msg)
                end
                ca0 = clamp(ca_req, ca_min, ca_max)
                v_dc0 = 0.5 * (v_dr + v_di)
            end
            x_loc0 = [i_dc0, ca0, cg0, 0.0]
        else
            # :vsc_hvdc or :mmc_hvdc
            p_ref0 = isnan(sp.p_ref_mw) ? 0.0 : sp.p_ref_mw / sp.mva_base
            p_loss0 = sp.initially_blocked ? 0.0 : (sp.p_loss_pu + sp.r_dc_pu * p_ref0 * p_ref0)
            p2_0 = sp.initially_blocked ? 0.0 : (p_ref0 - p_loss0)
            p1_0 = sp.initially_blocked ? 0.0 : p_ref0
            q1_0 = sp.initially_blocked ? 0.0 : q_ref_from0
            q2_0 = sp.initially_blocked ? 0.0 : q_ref_to0
            x_loc0 = fam === :mmc_hvdc ? [p1_0, q1_0, q2_0, 1.0, p2_0, 1.0, 1.0] : [p1_0, q1_0, q2_0, 1.0, p2_0]
        end

        x_off_f = length(x0) + length(x0_facts_temp)
        # Defer final x_offset until after IBR x0 assembly below; compute exact KCL power right now
        fc_tmp = _IndexedFACTS(
            sp, b1, b2, s_ratio, 0, _facts_state_count(fam),
            z_blk_idx, z_tap_idx, z_sp_idx,
            v_ref0, p_ref0, q_ref_from0, q_ref_to0, b0, v_dc0, i_dc0, ca0, cg0, vsd0, vsq0,
        )
        fx_chk = zeros(Float64, length(x_loc0))
        out0 = _eval_facts_local!(fx_chk, fc_tmp, x_loc0, Vr1, Vi1, Vr2, Vi2, z_blk0, 1.0, 0.0)
        p_kcl1 = Vr1 * out0.kcl1_r + Vi1 * out0.kcl1_i
        q_kcl1 = Vi1 * out0.kcl1_r - Vr1 * out0.kcl1_i
        p_facts_carve[b1] += (p_kcl1 - p_br_rep1)
        q_facts_carve[b1] += (q_kcl1 - q_br_rep1)
        if b2 > 0
            p_kcl2 = Vr2 * out0.kcl2_r + Vi2 * out0.kcl2_i
            q_kcl2 = Vi2 * out0.kcl2_r - Vr2 * out0.kcl2_i
            p_facts_carve[b2] += (p_kcl2 - p_br_rep2)
            q_facts_carve[b2] += (q_kcl2 - q_br_rep2)
        end

        push!(idx_facts, fc_tmp)
        append!(x0_facts_temp, x_loc0)
        push!(facts_points, RMSFACTSHVDCInitPoint(
            sp.id, fam, sp.bus_from, sp.bus_to, v_ref0,
            out0.p1_mw, out0.q1_mvar, out0.p2_mw, out0.q2_mvar, out0.v_dc_pu, out0.blocked, lim_viols,
        ))
    end

    # Build final static bus loads (reconciling motor + FACTS/HVDC P/Q and exact operating-point static load voltage scaling)
    bus_loads = Vector{_IndexedBusLoad}(undef, n_bus)
    for b in 1:n_bus
        Vr, Vi = y0[2 * b - 1], y0[2 * b]
        v2 = Vr * Vr + Vi * Vi
        vmag = sqrt(v2)
        # Effective static P, Q at operating-point voltage before dynamic equipment carve-out
        p_eff_orig = zz_p[b] * v2 + zi_p[b] * vmag + zp_p[b]
        q_eff_orig = zz_q[b] * v2 + zi_q[b] * vmag + zp_q[b]
        p_carve = p_mot_bus_sys[b] + p_facts_carve[b]
        q_carve = q_mot_bus_sys[b] + q_facts_carve[b]
        if abs(p_carve) < 1.0e-13 && abs(q_carve) < 1.0e-13
            p0_b = p_ld_bus[b]
            q0_b = q_ld_bus[b]
            bus_loads[b] = _IndexedBusLoad(
                p0_b,
                q0_b,
                p0_b != 0.0 ? zz_p[b] / p0_b : 0.0,
                p0_b != 0.0 ? zi_p[b] / p0_b : 0.0,
                p0_b != 0.0 ? zp_p[b] / p0_b : 1.0,
                q0_b != 0.0 ? zz_q[b] / q0_b : 0.0,
                q0_b != 0.0 ? zi_q[b] / q0_b : 0.0,
                q0_b != 0.0 ? zp_q[b] / q0_b : 1.0,
            )
        else
            # Remaining static load represented as constant-power remainder so total bus (P, Q) matches PF identically
            p_rem = p_eff_orig - p_carve
            q_rem = q_eff_orig - q_carve
            bus_loads[b] = _IndexedBusLoad(p_rem, q_rem, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0)
        end
    end

    # Initialize GFL / GFM IBRs and BESS FFR sites with exact zero-settling equilibrium
    idx_ibrs = _IndexedIBR[]
    ibr_points = RMSIBRInitPoint[]
    for sp in c.ibrs
        bi = bus_idx_map[sp.bus]
        Vr, Vi = y0[2 * bi - 1], y0[2 * bi]
        Vc = ComplexF64(Vr, Vi)
        Vmag = abs(Vc)
        v_ang = angle(Vc)
        s_ratio = sp.mva_base / base_mva
        p0_mw = 0.0
        q0_mvar = 0.0
        if sp.generator_id !== nothing
            go = gen_op_map[sp.generator_id]
            p0_mw = go.p_mw
            q0_mvar = go.q_mvar
        end
        p0_pu = p0_mw / sp.mva_base
        q0_pu = q0_mvar / sp.mva_base
        x_off_i = length(x0)
        lim_viols = String[]

        if sp.control_mode === :gfl
            id0 = p0_pu / max(Vmag, sp.v_floor_pu)
            iq0 = -q0_pu / max(Vmag, sp.v_floor_pu)
            if hypot(id0, iq0) > sp.i_max_pu
                msg = "IBR $(sp.id) initial current $(round(hypot(id0, iq0); digits=4)) pu exceeds i_max=$(sp.i_max_pu) pu"
                push!(lim_viols, msg); push!(diags, msg)
            end
            push!(x0, v_ang, 1.0, id0, iq0, 0.0, 0.0, sp.soc_init)
            theta0 = v_ang
            e_ref = Vmag
        else
            Ic = conj(ComplexF64(p0_pu, q0_pu) / Vc)
            if abs(Ic) > sp.i_max_pu
                msg = "GFM IBR $(sp.id) initial current $(round(abs(Ic); digits=4)) pu exceeds i_max=$(sp.i_max_pu) pu"
                push!(lim_viols, msg); push!(diags, msg)
            end
            Ev_c = Vc + ComplexF64(sp.rv_pu, sp.xv_pu) * Ic
            theta0 = angle(Ev_c)
            e_ref = abs(Ev_c)
            push!(x0, theta0, 1.0, e_ref, 0.0, 0.0, sp.soc_init)
        end

        push!(idx_ibrs, _IndexedIBR(sp, bi, s_ratio, x_off_i, _ibr_state_count(sp), p0_pu, q0_pu, e_ref))
        push!(ibr_points, RMSIBRInitPoint(sp.id, sp.bus, sp.control_mode, theta0, p0_mw, q0_mvar, sp.soc_init, e_ref, lim_viols))
    end

    # Append FACTS/HVDC x0 states after IBR states with exact final x_offset
    idx_facts_final = _IndexedFACTS[]
    cur_f_off = length(x0)
    for fc in idx_facts
        push!(idx_facts_final, _IndexedFACTS(
            fc.spec, fc.bus_from_idx, fc.bus_to_idx, fc.s_ratio, cur_f_off, fc.nx_local,
            fc.z_block_idx, fc.z_tap_idx, fc.z_setpoint_idx,
            fc.v_ref0_pu, fc.p_ref0_pu, fc.q_ref_from0_pu, fc.q_ref_to0_pu,
            fc.b0_pu, fc.v_dc0_pu, fc.i_dc0_pu, fc.cos_alpha0, fc.cos_gamma0, fc.v_sd0_pu, fc.v_sq0_pu,
        ))
        cur_f_off += fc.nx_local
    end
    append!(x0, x0_facts_temp)

    # Discrete state z0
    z0 = zeros(Float64, 5 * n_bus + n_br + n_mach + n_ufls + 3 * length(idx_facts_final))
    for (bi, br) in enumerate(idx_branches)
        z0[2 * n_bus + bi] = (br.init_closed && !(br.id in replaced_branch_ids)) ? 1.0 : 0.0
    end
    for (mi, sp) in enumerate(c.machines)
        go = gen_op_map[sp.generator_id]
        z0[2 * n_bus + n_br + mi] = go.in_service ? 1.0 : 0.0
    end
    for b in 1:n_bus
        z0[2 * n_bus + n_br + n_mach + b] = 1.0 # load scale
    end
    idx_ufls = _IndexedUFLS[
        _IndexedUFLS(u, bus_idx_map[u.bus], 5 * n_bus + n_br + n_mach + ui)
        for (ui, u) in enumerate(c.ufls)
    ]
    for k in eachindex(facts_z_init)
        z0[z_facts_base + k] = facts_z_init[k]
    end

    net_model = RMSNetworkDynamicModel(
        "rms_network.$(c.revision)",
        base_mva,
        freq_hz,
        omega_s,
        bus_ids,
        idx_branches,
        shunt_g_pu,
        shunt_b_pu,
        bus_loads,
        idx_machines,
        idx_motors,
        idx_ibrs,
        idx_facts_final,
        idx_ufls,
        c.v_low_zip_pu,
        c.load_freq_sensitivity,
        z0,
        length(x0),
        2 * n_bus,
    )

    # Evaluate exact t = t_start_s differential & algebraic residuals
    fx0 = zeros(Float64, length(x0))
    fy0 = zeros(Float64, 2 * n_bus)
    residual!(fx0, fy0, net_model, x0, y0, z0, x0, y0, c.t_start_s)
    max_fx = isempty(fx0) ? 0.0 : maximum(abs, fx0)
    max_fy = isempty(fy0) ? 0.0 : maximum(abs, fy0)

    valid_init = isempty(diags) && max_fx <= 1.0e-7 && max_fy <= 1.0e-7
    if max_fx > 1.0e-7
        push!(diags, "initial differential residual $(max_fx) exceeds 1e-7")
    end
    if max_fy > 1.0e-7
        push!(diags, "initial algebraic KCL residual $(max_fy) exceeds 1e-7")
    end

    init_res = RMSInitializationResult(
        c.revision,
        op.input_signature_sha256,
        valid_init,
        diags,
        mach_points,
        motor_points,
        ibr_points,
        facts_points,
        x0,
        y0,
        z0,
        max_fx,
        max_fy,
        total_ke_mws,
    )
    return (net_model, init_res)
end

function initialize_rms_dynamics(c::RMSDynamicsCase, op::BalancedOperatingPointResult)::RMSInitializationResult
    errs = validate_rms_case(c)
    isempty(errs) || throw(ArgumentError("invalid RMSDynamicsCase: " * join(errs, "; ")))
    _, init_res = _assemble_network_model_and_init(c, op)
    return init_res
end

function _rms_event_payload_digest(ev::RMSEventSpec)::String
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    for s in (String(ev.kind), ev.target_id)
        cu = codeunits(s)
        SHA.update!(ctx, reinterpret(UInt8, [htol(UInt64(length(cu)))]))
        SHA.update!(ctx, cu)
    end
    for x in (ev.r_fault_pu, ev.x_fault_pu, ev.delta_p_mw, ev.delta_q_mvar, ev.tap_multiplier, ev.delta_setpoint)
        v = x == 0.0 ? 0.0 : Float64(x)
        buf .= reinterpret(UInt8, [htol(reinterpret(UInt64, v))])
        SHA.update!(ctx, buf)
    end
    return bytes2hex(SHA.digest!(ctx))
end

function _build_scheduled_events(c::RMSDynamicsCase, m::RMSNetworkDynamicModel)::Vector{ScheduledDAEEvent}
    bus_map = Dict{String,Int}(bid => i for (i, bid) in enumerate(m.bus_ids))
    br_map = Dict{String,Int}(br.id => i for (i, br) in enumerate(m.branches))
    mc_map = Dict{String,Int}(mc.spec.id => i for (i, mc) in enumerate(m.machines))
    fc_map = Dict{String,_IndexedFACTS}(fc.spec.id => fc for fc in m.facts_devices)
    base_mva = m.base_mva
    out = ScheduledDAEEvent[]
    for ev in c.events
        pdig = _rms_event_payload_digest(ev)
        if ev.kind === :bus_fault
            bi = bus_map[ev.target_id]
            yf = inv(ComplexF64(ev.r_fault_pu, ev.x_fault_pu))
            gf, bf = real(yf), imag(yf)
            zg, zb = _z_fault_g(m, bi), _z_fault_b(m, bi)
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zg] += gf; z[zb] += bf; nothing)))
        elseif ev.kind === :clear_fault
            bi = bus_map[ev.target_id]
            zg, zb = _z_fault_g(m, bi), _z_fault_b(m, bi)
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zg] = 0.0; z[zb] = 0.0; nothing)))
        elseif ev.kind === :branch_trip
            ki = br_map[ev.target_id]
            zk = _z_branch(m, ki)
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zk] = 0.0; nothing)))
        elseif ev.kind === :branch_reclose
            ki = br_map[ev.target_id]
            zk = _z_branch(m, ki)
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zk] = 1.0; nothing)))
        elseif ev.kind === :generator_trip
            mi = mc_map[ev.target_id]
            zm = _z_mach(m, mi)
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zm] = 0.0; nothing)))
        elseif ev.kind === :load_step
            bi = bus_map[ev.target_id]
            zdp = _z_load_dp(m, bi)
            zdq = _z_load_dq(m, bi)
            dp_pu = ev.delta_p_mw / base_mva
            dq_pu = ev.delta_q_mvar / base_mva
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zdp] += dp_pu; z[zdq] += dq_pu; nothing)))
        elseif ev.kind === :facts_block
            fc = fc_map[ev.target_id]
            zb = fc.z_block_idx
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zb] = 1.0; nothing)))
        elseif ev.kind === :facts_unblock
            fc = fc_map[ev.target_id]
            zb = fc.z_block_idx
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zb] = 0.0; nothing)))
        elseif ev.kind === :facts_tap_step
            fc = fc_map[ev.target_id]
            zt = fc.z_tap_idx
            tm = ev.tap_multiplier
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zt] = tm; nothing)))
        elseif ev.kind === :facts_setpoint_step
            fc = fc_map[ev.target_id]
            zs = fc.z_setpoint_idx
            ds = ev.delta_setpoint
            push!(out, ScheduledDAEEvent(id = ev.id, time_s = ev.time_s, priority = ev.priority, payload_digest = pdig, apply! = (_x, _y, z, _t) -> (z[zs] += ds; nothing)))
        end
    end
    return out
end

function build_rms_dae_problem(c::RMSDynamicsCase, op::BalancedOperatingPointResult)
    errs = validate_rms_case(c)
    isempty(errs) || throw(ArgumentError("invalid RMSDynamicsCase: " * join(errs, "; ")))
    net_model, init_res = _assemble_network_model_and_init(c, op)
    sched = _build_scheduled_events(c, net_model)
    prob = PhasorDAEProblem(
        revision = c.revision,
        models = AbstractPhasorDAEModel[net_model],
        t_start_s = c.t_start_s,
        t_stop_s = c.t_stop_s,
        x0 = init_res.x0,
        y0 = init_res.y0,
        z0 = init_res.z0,
        scheduled_events = sched,
        settings = c.dae_settings,
        dependency_signature = op.input_signature_sha256,
    )
    return (problem = prob, model = net_model, initialization = init_res)
end

# ---------------------------------------------------------------------------
# RMS Dynamic Study Results, Execution, Linearization, CCT & Batches
# ---------------------------------------------------------------------------

struct RMSDynamicResult
    revision::String
    operating_point_signature_sha256::String
    problem_signature::String
    output_digest::String
    status::Symbol
    failure_message::String
    initialization::RMSInitializationResult
    bus_ids::Vector{String}
    machine_ids::Vector{String}
    ibr_ids::Vector{String}
    facts_ids::Vector{String}
    time_s::Vector{Float64}
    bus_voltage_pu::Matrix{Float64}
    bus_angle_rad::Matrix{Float64}
    coi_frequency_hz::Vector{Float64}
    machine_delta_rad::Matrix{Float64}
    machine_omega_pu::Matrix{Float64}
    machine_pe_mw::Matrix{Float64}
    machine_qe_mvar::Matrix{Float64}
    machine_pm_mw::Matrix{Float64}
    machine_efd_pu::Matrix{Float64}
    ibr_p_requested_mw::Matrix{Float64}
    ibr_p_delivered_mw::Matrix{Float64}
    ibr_q_delivered_mvar::Matrix{Float64}
    ibr_soc::Matrix{Float64}
    ibr_current_pu::Matrix{Float64}
    facts_p_from_mw::Matrix{Float64}
    facts_q_from_mvar::Matrix{Float64}
    facts_p_to_mw::Matrix{Float64}
    facts_q_to_mvar::Matrix{Float64}
    facts_v_dc_pu::Matrix{Float64}
    facts_blocked::Matrix{Bool}
    total_bess_delivered_mw::Vector{Float64}
    total_bess_energy_mwh::Float64
    online_kinetic_energy_mws::Vector{Float64}
    max_angle_spread_deg::Float64
    min_bus_voltage_pu::Float64
    min_coi_frequency_hz::Float64
    max_coi_frequency_hz::Float64
    stable::Bool
    events::Vector{PhasorDAEEventRecord}
    diagnostics::PhasorDAEDiagnostics
    checkpoint::Union{Nothing,PhasorDAECheckpoint}
    dae_result::PhasorDAEResult
end

function _extract_rms_result(
    c::RMSDynamicsCase,
    m::RMSNetworkDynamicModel,
    init_res::RMSInitializationResult,
    dae_res::PhasorDAEResult;
    stability_angle_limit_deg::Float64 = 180.0,
)::RMSDynamicResult
    nt = length(dae_res.time_s)
    n_bus = length(m.bus_ids)
    n_mach = length(m.machines)
    n_ibr = length(m.ibrs)
    n_facts = length(m.facts_devices)

    bus_v = Matrix{Float64}(undef, n_bus, nt)
    bus_a = Matrix{Float64}(undef, n_bus, nt)
    coi_f = Vector{Float64}(undef, nt)
    m_delta = Matrix{Float64}(undef, n_mach, nt)
    m_omega = Matrix{Float64}(undef, n_mach, nt)
    m_pe = Matrix{Float64}(undef, n_mach, nt)
    m_qe = Matrix{Float64}(undef, n_mach, nt)
    m_pm = Matrix{Float64}(undef, n_mach, nt)
    m_efd = Matrix{Float64}(undef, n_mach, nt)
    ibr_preq = Matrix{Float64}(undef, n_ibr, nt)
    ibr_pdel = Matrix{Float64}(undef, n_ibr, nt)
    ibr_qdel = Matrix{Float64}(undef, n_ibr, nt)
    ibr_soc = Matrix{Float64}(undef, n_ibr, nt)
    ibr_imag = Matrix{Float64}(undef, n_ibr, nt)
    fc_p1 = Matrix{Float64}(undef, n_facts, nt)
    fc_q1 = Matrix{Float64}(undef, n_facts, nt)
    fc_p2 = Matrix{Float64}(undef, n_facts, nt)
    fc_q2 = Matrix{Float64}(undef, n_facts, nt)
    fc_vdc = Matrix{Float64}(undef, n_facts, nt)
    fc_blk = Matrix{Bool}(undef, n_facts, nt)
    tot_bess_mw = zeros(Float64, nt)
    ke_mws = Vector{Float64}(undef, nt)
    fx_ibr_scratch = zeros(Float64, 7)
    fx_fc_scratch = zeros(Float64, 7)
    min_v = Inf
    max_spread_deg = 0.0

    @inbounds for ti in 1:nt
        xt = @view(dae_res.x_history[:, ti])
        yt = @view(dae_res.y_history[:, ti])
        zt = @view(dae_res.z_history[:, ti])

        for b in 1:n_bus
            vr, vi = yt[2 * b - 1], yt[2 * b]
            vm = hypot(vr, vi)
            bus_v[b, ti] = vm
            bus_a[b, ti] = atan(vi, vr)
            min_v = min(min_v, vm)
        end

        omega_coi = _coi_omega_pu(m, xt, zt)
        coi_f[ti] = m.frequency_hz * omega_coi

        ke = 0.0
        dmin = Inf
        dmax = -Inf
        for (mi, mc) in enumerate(m.machines)
            b = mc.bus_idx
            vr, vi = yt[2 * b - 1], yt[2 * b]
            online = zt[mc.z_online_idx] > 0.5
            ph = _eval_machine_physics(mc, xt, vr, vi, online)
            m_delta[mi, ti] = ph.delta
            m_omega[mi, ti] = ph.omega
            m_pe[mi, ti] = ph.Pe * mc.spec.mva_base
            m_qe[mi, ti] = (online ? (ph.Vq * ph.Id - ph.Vd * ph.Iq) : 0.0) * mc.spec.mva_base
            m_pm[mi, ti] = ph.Pm * mc.spec.mva_base
            m_efd[mi, ti] = ph.Efd
            if online
                ke += mc.spec.h_s * mc.spec.mva_base
                dmin = min(dmin, ph.delta)
                dmax = max(dmax, ph.delta)
            end
        end
        ke_mws[ti] = ke
        if isfinite(dmin) && isfinite(dmax)
            max_spread_deg = max(max_spread_deg, rad2deg(dmax - dmin))
        end

        bess_sum = 0.0
        fleet_alloc_t = isempty(m.ibrs) ? Float64[] : _compute_fleet_ffr_dispatch(m.ibrs, xt, omega_coi, m.frequency_hz)
        for (ii, ib) in enumerate(m.ibrs)
            b = ib.bus_idx
            vr, vi = yt[2 * b - 1], yt[2 * b]
            xr = (ib.x_offset + 1):(ib.x_offset + ib.nx_local)
            out = _eval_ibr_local!(
                @view(fx_ibr_scratch[1:ib.nx_local]),
                ib,
                @view(xt[xr]),
                vr,
                vi,
                omega_coi,
                m.frequency_hz,
                m.omega_s;
                p_req_override_mw = fleet_alloc_t[ii],
            )
            ibr_preq[ii, ti] = out.p_req_mw
            ibr_pdel[ii, ti] = out.p_deliv_mw
            ibr_qdel[ii, ti] = out.q_deliv_mvar
            ibr_soc[ii, ti] = out.soc
            ibr_imag[ii, ti] = out.i_mag_pu
            bess_sum += (out.p_deliv_mw - ib.p0_pu * ib.spec.mva_base)
        end
        tot_bess_mw[ti] = bess_sum

        for (fi, fc) in enumerate(m.facts_devices)
            b1 = fc.bus_from_idx
            b2 = fc.bus_to_idx
            vr1, vi1 = yt[2 * b1 - 1], yt[2 * b1]
            vr2 = b2 > 0 ? yt[2 * b2 - 1] : 0.0
            vi2 = b2 > 0 ? yt[2 * b2]     : 0.0
            xr = (fc.x_offset + 1):(fc.x_offset + fc.nx_local)
            out = _eval_facts_local!(
                @view(fx_fc_scratch[1:fc.nx_local]),
                fc,
                @view(xt[xr]),
                vr1,
                vi1,
                vr2,
                vi2,
                zt[fc.z_block_idx],
                zt[fc.z_tap_idx],
                zt[fc.z_setpoint_idx],
            )
            fc_p1[fi, ti] = out.p1_mw
            fc_q1[fi, ti] = out.q1_mvar
            fc_p2[fi, ti] = out.p2_mw
            fc_q2[fi, ti] = out.q2_mvar
            fc_vdc[fi, ti] = out.v_dc_pu
            fc_blk[fi, ti] = out.blocked
        end
    end

    # Trapezoidal integral of net delivered BESS energy (MWh)
    tot_bess_mwh = 0.0
    @inbounds for ti in 2:nt
        dt_h = (dae_res.time_s[ti] - dae_res.time_s[ti - 1]) / 3600.0
        tot_bess_mwh += 0.5 * (tot_bess_mw[ti - 1] + tot_bess_mw[ti]) * dt_h
    end

    stable = (dae_res.status === :converged) && (max_spread_deg < stability_angle_limit_deg)
    return RMSDynamicResult(
        c.revision,
        init_res.operating_point_signature_sha256,
        dae_res.problem_signature,
        dae_res.output_digest,
        dae_res.status,
        dae_res.failure_message,
        init_res,
        copy(m.bus_ids),
        [mc.spec.id for mc in m.machines],
        [ib.spec.id for ib in m.ibrs],
        [fc.spec.id for fc in m.facts_devices],
        dae_res.time_s,
        bus_v,
        bus_a,
        coi_f,
        m_delta,
        m_omega,
        m_pe,
        m_qe,
        m_pm,
        m_efd,
        ibr_preq,
        ibr_pdel,
        ibr_qdel,
        ibr_soc,
        ibr_imag,
        fc_p1,
        fc_q1,
        fc_p2,
        fc_q2,
        fc_vdc,
        fc_blk,
        tot_bess_mw,
        tot_bess_mwh,
        ke_mws,
        max_spread_deg,
        min_v,
        minimum(coi_f),
        maximum(coi_f),
        stable,
        dae_res.events,
        dae_res.diagnostics,
        dae_res.checkpoint,
        dae_res,
    )
end

function run_rms_dynamics(
    c::RMSDynamicsCase,
    op::BalancedOperatingPointResult;
    checkpoint::Union{Nothing,PhasorDAECheckpoint} = nothing,
    stop_after_time_s::Union{Nothing,Real} = nothing,
    stability_angle_limit_deg::Real = 180.0,
)
    built = build_rms_dae_problem(c, op)
    if !solver_available()
        return SolverUnavailableResult(
            :run_rms_dynamics,
            :phasor_dae_kernel,
            :open_core,
            "No active solver backend is loaded; call AIMORA.activate_solver! before running RMS dynamic simulations.",
        )
    end
    dae_res = run_phasor_dae(built.problem; checkpoint = checkpoint, stop_after_time_s = stop_after_time_s)
    dae_res isa SolverUnavailableResult && return dae_res
    return _extract_rms_result(c, built.model, built.initialization, dae_res; stability_angle_limit_deg = Float64(stability_angle_limit_deg))
end

function linearize_rms_dynamics(
    c::RMSDynamicsCase,
    op::BalancedOperatingPointResult;
    time_s::Real = c.t_start_s,
)
    built = build_rms_dae_problem(c, op)
    if !solver_available()
        return SolverUnavailableResult(
            :linearize_rms_dynamics,
            :phasor_dae_kernel,
            :open_core,
            "No active solver backend is loaded; call AIMORA.activate_solver! before linearizing RMS dynamic models.",
        )
    end
    return linearize_phasor_dae(built.problem; time_s = time_s)
end

struct RMSCCTResult
    fault_bus::String
    fault_time_s::Float64
    cct_low_s::Float64
    cct_high_s::Float64
    cct_estimate_s::Float64
    bracket_found::Bool
    evaluations::Int
    status::Symbol                # :bracketed, :unbracketed, :indeterminate
    indeterminate_reason::String
end

RMSCCTResult(fb::String, ft::Float64, lo::Float64, hi::Float64, est::Float64, bf::Bool, ev::Int) =
    RMSCCTResult(fb, ft, lo, hi, est, bf, ev, bf ? :bracketed : :unbracketed, "")

"""
Compute Critical Clearing Time (CCT) by deterministic bisection over clearing time
`t_clear = t_fault + dt_clear` for a three-phase fault at `fault_bus` (with optional
post-fault `trip_branch_id`). Distinguishes physical angle instability from solver
nonconvergence: any nonconverged evaluation returns `status === :indeterminate`
with `bracket_found = false` and `cct_estimate_s = NaN`.
"""
function compute_critical_clearing_time(
    base_case::RMSDynamicsCase,
    op::BalancedOperatingPointResult;
    fault_bus::AbstractString,
    fault_time_s::Real = 0.1,
    r_fault_pu::Real = 1.0e-4,
    x_fault_pu::Real = 0.0,
    trip_branch_id::Union{Nothing,AbstractString} = nothing,
    dt_min_s::Real = 0.01,
    dt_max_s::Real = 0.80,
    tolerance_s::Real = 0.005,
    stability_angle_limit_deg::Real = 180.0,
)::Union{SolverUnavailableResult,RMSCCTResult}
    if !solver_available()
        return SolverUnavailableResult(
            :compute_critical_clearing_time,
            :phasor_dae_kernel,
            :open_core,
            "Activate a solver backend before computing Critical Clearing Time.",
        )
    end
    t_f = Float64(fault_time_s)
    lo = Float64(dt_min_s)
    hi = Float64(dt_max_s)
    tol = Float64(tolerance_s)
    evals = 0

    function classify_clearing(dt_clear::Float64)::Tuple{Symbol,String}
        evals += 1
        evs = RMSEventSpec[
            RMSEventSpec(id = "cct_fault", time_s = t_f, kind = :bus_fault, target_id = fault_bus, r_fault_pu = r_fault_pu, x_fault_pu = x_fault_pu, priority = 1),
            RMSEventSpec(id = "cct_clear", time_s = t_f + dt_clear, kind = :clear_fault, target_id = fault_bus, priority = 1),
        ]
        if trip_branch_id !== nothing
            push!(evs, RMSEventSpec(id = "cct_trip", time_s = t_f + dt_clear, kind = :branch_trip, target_id = trip_branch_id, priority = 2))
        end
        sc = RMSDynamicsCase(
            revision = "$(base_case.revision).cct_$(evals)",
            power_flow_case = base_case.power_flow_case,
            machines = base_case.machines,
            motors = base_case.motors,
            ibrs = base_case.ibrs,
            facts_devices = base_case.facts_devices,
            events = evs,
            ufls = base_case.ufls,
            t_start_s = base_case.t_start_s,
            t_stop_s = base_case.t_stop_s,
            v_low_zip_pu = base_case.v_low_zip_pu,
            load_freq_sensitivity = base_case.load_freq_sensitivity,
            dae_settings = base_case.dae_settings,
        )
        res = run_rms_dynamics(sc, op; stability_angle_limit_deg = stability_angle_limit_deg)
        if res.status !== :converged
            return (:indeterminate, "solver nonconvergence (status=$(res.status)) at dt_clear=$(dt_clear) s: $(res.failure_message)")
        end
        return (res.stable ? :stable : :unstable, "")
    end

    st_lo, msg_lo = classify_clearing(lo)
    if st_lo === :indeterminate
        return RMSCCTResult(String(fault_bus), t_f, lo, hi, NaN, false, evals, :indeterminate, msg_lo)
    end
    st_hi, msg_hi = classify_clearing(hi)
    if st_hi === :indeterminate
        return RMSCCTResult(String(fault_bus), t_f, lo, hi, NaN, false, evals, :indeterminate, msg_hi)
    end
    if st_lo !== :stable || st_hi === :stable
        return RMSCCTResult(String(fault_bus), t_f, lo, hi, st_lo === :stable ? hi : lo, false, evals, :unbracketed, "")
    end

    while (hi - lo) > tol
        mid = 0.5 * (lo + hi)
        st_m, msg_m = classify_clearing(mid)
        if st_m === :indeterminate
            return RMSCCTResult(String(fault_bus), t_f, lo, hi, NaN, false, evals, :indeterminate, msg_m)
        elseif st_m === :stable
            lo = mid
        else
            hi = mid
        end
    end
    return RMSCCTResult(String(fault_bus), t_f, lo, hi, 0.5 * (lo + hi), true, evals, :bracketed, "")
end

struct RMSContingencyBatchResult
    scenario_revisions::Vector{String}
    results::Vector{RMSDynamicResult}
    all_converged::Bool
    all_stable::Bool
    batch_digest_sha256::String
end

function run_rms_contingency_batch(
    cases::AbstractVector{RMSDynamicsCase},
    op::BalancedOperatingPointResult;
    stability_angle_limit_deg::Real = 180.0,
)
    isempty(cases) && throw(ArgumentError("run_rms_contingency_batch requires at least one RMSDynamicsCase"))
    if !solver_available()
        return SolverUnavailableResult(
            :run_rms_contingency_batch,
            :phasor_dae_kernel,
            :open_core,
            "Activate a solver backend before running RMS contingency batches.",
        )
    end
    revs = [c.revision for c in cases]
    results = Vector{RMSDynamicResult}(undef, length(cases))
    ctx = SHA.SHA2_256_CTX()
    for i in eachindex(cases)
        r = run_rms_dynamics(cases[i], op; stability_angle_limit_deg = stability_angle_limit_deg)
        results[i] = r
        SHA.update!(ctx, codeunits(r.output_digest))
    end
    return RMSContingencyBatchResult(
        revs,
        results,
        all(r -> r.status === :converged, results),
        all(r -> r.stable, results),
        bytes2hex(SHA.digest!(ctx)),
    )
end

end
