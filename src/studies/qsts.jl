module QSTSStudy

using LinearAlgebra
using SHA

using ..AIMORA: AbstractAIMORASolverBackend, SolverUnavailableResult, active_solver_backend, solver_available
using ..BalancedPowerFlow: BalancedBranch, BalancedBus, BalancedGenerator, BalancedLoad,
                           BalancedPowerFlowCase, BalancedShunt, balanced_case_signature

export QSTS_CONTRACT_VERSION,
       QSTSProfile,
       QSTSEvent,
       QSTSRegulatorSpec,
       QSTSCapacitorSpec,
       QSTSStorageSpec,
       QSTSDERSpec,
       QSTSProtectionSpec,
       QSTSEscalationPolicy,
       QSTSSettings,
       QSTSCase,
       QSTSCheckpoint,
       QSTSEscalationTrigger,
       QSTSResult,
       QSTSUncertaintyScenario,
       QSTSUncertaintyResult,
       run_qsts,
       run_qsts_uncertainty_envelope

const QSTS_CONTRACT_VERSION = v"1.0.0"

# ---------------------------------------------------------------------------
# Calendar Profiles, Events & Persistent Controller Specs
# ---------------------------------------------------------------------------

"""
Time-series profile aligned to `QSTSCase.times_s`.
`target_kind`: `:load`, `:generator`, `:irradiance_w_m2`, `:temperature_c`, `:wind_m_s`, or `:tariff_per_mwh`.
For `:load` and `:generator`, `target_id = "*"` applies to all loads/generators unless overridden by an ID-specific profile.
"""
struct QSTSProfile
    id::String
    target_kind::Symbol
    target_id::String
    values_p::Vector{Float64}
    values_q::Vector{Float64}
end

function QSTSProfile(;
    id::AbstractString,
    target_kind::Symbol,
    target_id::AbstractString = "*",
    values_p::AbstractVector{<:Real},
    values_q::AbstractVector{<:Real} = values_p,
)
    target_kind in (:load, :generator, :irradiance_w_m2, :temperature_c, :wind_m_s, :tariff_per_mwh) ||
        throw(ArgumentError("unsupported QSTSProfile target_kind: $target_kind"))
    vp = Float64[Float64(v) for v in values_p]
    vq = Float64[Float64(v) for v in values_q]
    length(vp) == length(vq) || throw(ArgumentError("values_p and values_q must have equal length"))
    all(isfinite, vp) && all(isfinite, vq) || throw(ArgumentError("profile values must be finite"))
    return QSTSProfile(String(id), target_kind, String(target_id), vp, vq)
end

struct QSTSEvent
    id::String
    time_s::Float64
    kind::Symbol                           # :open_branch, :close_branch, :trip_der, :restore_der, :set_tap, :set_cap_step
    target_id::String
    value::Float64
end

function QSTSEvent(;
    id::AbstractString,
    time_s::Real,
    kind::Symbol,
    target_id::AbstractString,
    value::Real = 0.0,
)
    kind in (:open_branch, :close_branch, :trip_der, :restore_der, :set_tap, :set_cap_step) ||
        throw(ArgumentError("unsupported QSTSEvent kind: $kind"))
    return QSTSEvent(String(id), Float64(time_s), kind, String(target_id), Float64(value))
end

struct QSTSRegulatorSpec
    id::String
    branch_id::String
    controlled_bus_id::String
    v_target_pu::Float64
    deadband_pu::Float64
    tap_min::Float64
    tap_max::Float64
    tap_step_pu::Float64
    initial_tap::Float64
    delay_s::Float64
    max_steps_per_interval::Int
end

function QSTSRegulatorSpec(;
    id::AbstractString,
    branch_id::AbstractString,
    controlled_bus_id::AbstractString,
    v_target_pu::Real = 1.02,
    deadband_pu::Real = 0.015,
    tap_min::Real = 0.90,
    tap_max::Real = 1.10,
    tap_step_pu::Real = 0.00625,
    initial_tap::Real = 1.0,
    delay_s::Real = 30.0,
    max_steps_per_interval::Integer = 2,
)
    tap_min < tap_max && tap_step_pu > 0 || throw(ArgumentError("invalid regulator tap bounds/step"))
    deadband_pu >= 0 && delay_s >= 0 || throw(ArgumentError("regulator deadband and delay must be >= 0"))
    return QSTSRegulatorSpec(
        String(id), String(branch_id), String(controlled_bus_id),
        Float64(v_target_pu), Float64(deadband_pu), Float64(tap_min), Float64(tap_max),
        Float64(tap_step_pu), Float64(initial_tap), Float64(delay_s), Int(max_steps_per_interval),
    )
end

struct QSTSCapacitorSpec
    id::String
    bus_id::String
    q_per_step_mvar::Float64
    max_steps::Int
    initial_steps::Int
    v_on_pu::Float64
    v_off_pu::Float64
    delay_s::Float64
end

function QSTSCapacitorSpec(;
    id::AbstractString,
    bus_id::AbstractString,
    q_per_step_mvar::Real,
    max_steps::Integer = 1,
    initial_steps::Integer = 0,
    v_on_pu::Real = 0.97,
    v_off_pu::Real = 1.03,
    delay_s::Real = 30.0,
)
    q_per_step_mvar > 0 && max_steps >= 1 || throw(ArgumentError("capacitor q_per_step_mvar > 0 and max_steps >= 1 required"))
    0 <= initial_steps <= max_steps || throw(ArgumentError("initial_steps must be in 0:max_steps"))
    v_on_pu < v_off_pu || throw(ArgumentError("capacitor requires hysteresis v_on_pu < v_off_pu"))
    delay_s >= 0 || throw(ArgumentError("capacitor delay_s must be >= 0"))
    return QSTSCapacitorSpec(
        String(id), String(bus_id), Float64(q_per_step_mvar), Int(max_steps),
        Int(initial_steps), Float64(v_on_pu), Float64(v_off_pu), Float64(delay_s),
    )
end

struct QSTSStorageSpec
    id::String
    bus_id::String
    p_max_mw::Float64
    e_max_mwh::Float64
    soc_init::Float64
    soc_min::Float64
    soc_max::Float64
    eta_charge::Float64
    eta_discharge::Float64
    control_mode::Symbol                   # :schedule, :peak_shaving, :tariff_arbitrage
    tariff_charge_below::Float64
    tariff_discharge_above::Float64
    peak_charge_below_mw::Float64
    peak_discharge_above_mw::Float64
    schedule_mw::Vector{Float64}           # positive = discharge into grid, negative = charge
end

function QSTSStorageSpec(;
    id::AbstractString,
    bus_id::AbstractString,
    p_max_mw::Real,
    e_max_mwh::Real,
    soc_init::Real = 0.5,
    soc_min::Real = 0.1,
    soc_max::Real = 0.9,
    eta_charge::Real = 0.95,
    eta_discharge::Real = 0.95,
    control_mode::Symbol = :tariff_arbitrage,
    tariff_charge_below::Real = 45.0,
    tariff_discharge_above::Real = 95.0,
    peak_charge_below_mw::Real = 0.0,
    peak_discharge_above_mw::Real = Inf,
    schedule_mw::AbstractVector{<:Real} = Float64[],
)
    p_max_mw > 0 && e_max_mwh > 0 || throw(ArgumentError("storage p_max_mw and e_max_mwh must be > 0"))
    0.0 <= soc_min < soc_max <= 1.0 || throw(ArgumentError("require 0 <= soc_min < soc_max <= 1"))
    soc_min <= soc_init <= soc_max || throw(ArgumentError("soc_init must lie within [soc_min, soc_max]"))
    0.0 < eta_charge <= 1.0 && 0.0 < eta_discharge <= 1.0 || throw(ArgumentError("efficiencies must lie in (0, 1]"))
    control_mode in (:schedule, :peak_shaving, :tariff_arbitrage) ||
        throw(ArgumentError("unsupported storage control_mode: $control_mode"))
    return QSTSStorageSpec(
        String(id), String(bus_id), Float64(p_max_mw), Float64(e_max_mwh),
        Float64(soc_init), Float64(soc_min), Float64(soc_max),
        Float64(eta_charge), Float64(eta_discharge), control_mode,
        Float64(tariff_charge_below), Float64(tariff_discharge_above),
        Float64(peak_charge_below_mw), Float64(peak_discharge_above_mw),
        Float64[Float64(v) for v in schedule_mw],
    )
end

struct QSTSDERSpec
    id::String
    bus_id::String
    kind::Symbol                           # :pv, :wind, :generic
    p_rated_mw::Float64
    s_rated_mva::Float64
    irradiance_profile_id::String
    temperature_profile_id::String
    wind_profile_id::String
    temp_coeff_per_c::Float64
    noct_c::Float64
    cut_in_m_s::Float64
    rated_m_s::Float64
    cut_out_m_s::Float64
    volt_var_enabled::Bool
    vv_v1::Float64
    vv_v2::Float64
    vv_v3::Float64
    vv_v4::Float64
    vv_q_max_pu::Float64
    volt_watt_enabled::Bool
    vw_v_start::Float64
    vw_v_stop::Float64
end

function QSTSDERSpec(;
    id::AbstractString,
    bus_id::AbstractString,
    kind::Symbol = :pv,
    p_rated_mw::Real,
    s_rated_mva::Real = p_rated_mw * 1.1,
    irradiance_profile_id::AbstractString = "",
    temperature_profile_id::AbstractString = "",
    wind_profile_id::AbstractString = "",
    temp_coeff_per_c::Real = -0.004,
    noct_c::Real = 45.0,
    cut_in_m_s::Real = 3.0,
    rated_m_s::Real = 12.0,
    cut_out_m_s::Real = 25.0,
    volt_var_enabled::Bool = false,
    vv_v1::Real = 0.92,
    vv_v2::Real = 0.98,
    vv_v3::Real = 1.02,
    vv_v4::Real = 1.08,
    vv_q_max_pu::Real = 0.44,
    volt_watt_enabled::Bool = false,
    vw_v_start::Real = 1.06,
    vw_v_stop::Real = 1.10,
)
    kind in (:pv, :wind, :generic) || throw(ArgumentError("DER kind must be :pv, :wind, or :generic"))
    p_rated_mw > 0 && s_rated_mva >= p_rated_mw || throw(ArgumentError("require s_rated_mva >= p_rated_mw > 0"))
    vv_v1 < vv_v2 <= vv_v3 < vv_v4 || throw(ArgumentError("require vv_v1 < vv_v2 <= vv_v3 < vv_v4"))
    vw_v_start < vw_v_stop || throw(ArgumentError("require vw_v_start < vw_v_stop"))
    return QSTSDERSpec(
        String(id), String(bus_id), kind, Float64(p_rated_mw), Float64(s_rated_mva),
        String(irradiance_profile_id), String(temperature_profile_id), String(wind_profile_id),
        Float64(temp_coeff_per_c), Float64(noct_c),
        Float64(cut_in_m_s), Float64(rated_m_s), Float64(cut_out_m_s),
        Bool(volt_var_enabled), Float64(vv_v1), Float64(vv_v2), Float64(vv_v3), Float64(vv_v4), Float64(vv_q_max_pu),
        Bool(volt_watt_enabled), Float64(vw_v_start), Float64(vw_v_stop),
    )
end

struct QSTSProtectionSpec
    id::String
    kind::Symbol                           # :branch_overload_mva, :bus_overvoltage, :bus_undervoltage
    target_id::String
    action_target_id::String               # branch_id or der_id to open/trip (defaults to target_id)
    pickup_value::Float64
    delay_s::Float64
    auto_reclose_delay_s::Float64          # Inf disables auto-reclose (permanent lockout on first trip)
    max_recloses::Int
end

function QSTSProtectionSpec(;
    id::AbstractString,
    kind::Symbol,
    target_id::AbstractString,
    action_target_id::AbstractString = target_id,
    pickup_value::Real,
    delay_s::Real = 0.0,
    auto_reclose_delay_s::Real = Inf,
    max_recloses::Integer = 0,
)
    kind in (:branch_overload_mva, :bus_overvoltage, :bus_undervoltage) ||
        throw(ArgumentError("unsupported protection kind: $kind"))
    pickup_value > 0 && delay_s >= 0 || throw(ArgumentError("invalid protection pickup/delay"))
    return QSTSProtectionSpec(
        String(id), kind, String(target_id), String(action_target_id),
        Float64(pickup_value), Float64(delay_s), Float64(auto_reclose_delay_s), Int(max_recloses),
    )
end

struct QSTSEscalationPolicy
    v_min_pu::Float64
    v_max_pu::Float64
    dv_step_escalation_pu::Float64
    branch_loading_escalation_pct::Float64
    escalate_on_protection_trip::Bool
    escalate_on_nonconvergence::Bool
end

function QSTSEscalationPolicy(;
    v_min_pu::Real = 0.95,
    v_max_pu::Real = 1.05,
    dv_step_escalation_pu::Real = 0.04,
    branch_loading_escalation_pct::Real = 100.0,
    escalate_on_protection_trip::Bool = true,
    escalate_on_nonconvergence::Bool = true,
)
    return QSTSEscalationPolicy(
        Float64(v_min_pu), Float64(v_max_pu), Float64(dv_step_escalation_pu),
        Float64(branch_loading_escalation_pct), Bool(escalate_on_protection_trip), Bool(escalate_on_nonconvergence),
    )
end

struct QSTSSettings
    use_warm_start::Bool
    enforce_q_limits::Bool
    tolerance_pu::Float64
    max_pf_iterations::Int
    max_control_iterations::Int
    escalation_policy::QSTSEscalationPolicy
end

function QSTSSettings(;
    use_warm_start::Bool = true,
    enforce_q_limits::Bool = true,
    tolerance_pu::Real = 1.0e-10,
    max_pf_iterations::Integer = 40,
    max_control_iterations::Integer = 8,
    escalation_policy::QSTSEscalationPolicy = QSTSEscalationPolicy(),
)
    tolerance_pu > 0 && max_pf_iterations >= 5 && max_control_iterations >= 1 ||
        throw(ArgumentError("invalid QSTSSettings tolerances/iteration bounds"))
    return QSTSSettings(
        Bool(use_warm_start), Bool(enforce_q_limits), Float64(tolerance_pu),
        Int(max_pf_iterations), Int(max_control_iterations), escalation_policy,
    )
end

struct QSTSCase
    revision::String
    base_case::BalancedPowerFlowCase
    times_s::Vector{Float64}
    profiles::Vector{QSTSProfile}
    events::Vector{QSTSEvent}
    regulators::Vector{QSTSRegulatorSpec}
    capacitors::Vector{QSTSCapacitorSpec}
    storages::Vector{QSTSStorageSpec}
    ders::Vector{QSTSDERSpec}
    protections::Vector{QSTSProtectionSpec}
    tariff_profile_id::String
    flat_tariff_per_mwh::Float64
end

function QSTSCase(;
    revision::AbstractString = "qsts-v1",
    base_case::BalancedPowerFlowCase,
    times_s::AbstractVector{<:Real},
    profiles::AbstractVector{QSTSProfile} = QSTSProfile[],
    events::AbstractVector{QSTSEvent} = QSTSEvent[],
    regulators::AbstractVector{QSTSRegulatorSpec} = QSTSRegulatorSpec[],
    capacitors::AbstractVector{QSTSCapacitorSpec} = QSTSCapacitorSpec[],
    storages::AbstractVector{QSTSStorageSpec} = QSTSStorageSpec[],
    ders::AbstractVector{QSTSDERSpec} = QSTSDERSpec[],
    protections::AbstractVector{QSTSProtectionSpec} = QSTSProtectionSpec[],
    tariff_profile_id::AbstractString = "",
    flat_tariff_per_mwh::Real = 60.0,
)
    t = Float64[Float64(v) for v in times_s]
    length(t) >= 2 || throw(ArgumentError("QSTSCase requires at least 2 calendar timestamps"))
    all(isfinite, t) && all(diff(t) .> 0.0) || throw(ArgumentError("times_s must be finite and strictly increasing"))
    nt = length(t)
    for pr in profiles
        length(pr.values_p) == nt ||
            throw(ArgumentError("profile '$(pr.id)' length $(length(pr.values_p)) != calendar length $(nt)"))
    end
    for st in storages
        if st.control_mode === :schedule
            length(st.schedule_mw) == nt ||
                throw(ArgumentError("storage '$(st.id)' schedule_mw length $(length(st.schedule_mw)) != calendar length $(nt)"))
        end
    end
    return QSTSCase(
        String(revision), base_case, t,
        collect(QSTSProfile, profiles), collect(QSTSEvent, events),
        collect(QSTSRegulatorSpec, regulators), collect(QSTSCapacitorSpec, capacitors),
        collect(QSTSStorageSpec, storages), collect(QSTSDERSpec, ders),
        collect(QSTSProtectionSpec, protections),
        String(tariff_profile_id), Float64(flat_tariff_per_mwh),
    )
end

# ---------------------------------------------------------------------------
# Checkpoint, Escalation Triggers, Results & Uncertainty Envelopes
# ---------------------------------------------------------------------------

struct QSTSCheckpoint
    case_signature_sha256::String
    step_index::Int
    time_s::Float64
    bus_voltage_pu::Vector{Float64}
    bus_angle_rad::Vector{Float64}
    branch_closed::Vector{Bool}
    regulator_taps::Vector{Float64}
    regulator_timers_s::Vector{Float64}
    regulator_ops::Vector{Int}
    capacitor_steps::Vector{Int}
    capacitor_timers_s::Vector{Float64}
    capacitor_ops::Vector{Int}
    storage_soc::Vector{Float64}
    storage_charged_mwh::Vector{Float64}
    storage_discharged_mwh::Vector{Float64}
    storage_loss_mwh::Vector{Float64}
    der_online::Vector{Bool}
    prot_tripped::Vector{Bool}
    prot_locked_out::Vector{Bool}
    prot_timers_s::Vector{Float64}
    prot_trip_counts::Vector{Int}
end

struct QSTSEscalationTrigger
    step_index::Int
    time_s::Float64
    recommended_domain::Symbol             # :dae_rms or :emt
    reason::Symbol                         # :voltage_violation, :large_voltage_step, :protection_trip, :thermal_overload, :pf_nonconvergence
    entity_id::String
    metric_value::Float64
    message::String
end

struct QSTSResult
    status::Symbol                         # :converged, :partial_nonconvergence, :failed
    failure_message::String
    revision::String
    input_signature_sha256::String
    output_digest_sha256::String
    times_s::Vector{Float64}
    bus_ids::Vector{String}
    step_converged::Vector{Bool}
    step_pf_iterations::Vector{Int}
    total_pf_iterations::Int
    bus_voltage_pu::Matrix{Float64}        # (n_buses, n_steps)
    bus_angle_rad::Matrix{Float64}
    total_p_load_mw::Vector{Float64}
    total_q_load_mvar::Vector{Float64}
    total_p_gen_mw::Vector{Float64}
    total_p_loss_mw::Vector{Float64}
    total_der_p_mw::Vector{Float64}
    total_der_q_mvar::Vector{Float64}
    total_der_curtailed_mw::Vector{Float64}
    regulator_taps::Matrix{Float64}        # (n_reg, n_steps)
    regulator_total_ops::Vector{Int}
    capacitor_steps::Matrix{Int}           # (n_cap, n_steps)
    capacitor_total_ops::Vector{Int}
    storage_soc::Matrix{Float64}           # (n_stor, n_steps)
    storage_p_mw::Matrix{Float64}          # positive = discharge, negative = charge
    storage_energy_balance_error_mwh::Vector{Float64}
    prot_tripped::Matrix{Bool}             # (n_prot, n_steps)
    total_energy_served_mwh::Float64
    total_losses_mwh::Float64
    total_der_energy_mwh::Float64
    total_curtailed_mwh::Float64
    total_tariff_cost::Float64
    min_voltage_pu::Float64
    max_voltage_pu::Float64
    escalation_triggers::Vector{QSTSEscalationTrigger}
    final_checkpoint::QSTSCheckpoint
end

struct QSTSUncertaintyScenario
    id::String
    load_multiplier::Float64
    der_multiplier::Float64
    tariff_multiplier::Float64
end

function QSTSUncertaintyScenario(;
    id::AbstractString,
    load_multiplier::Real = 1.0,
    der_multiplier::Real = 1.0,
    tariff_multiplier::Real = 1.0,
)
    load_multiplier > 0 && der_multiplier >= 0 && tariff_multiplier >= 0 ||
        throw(ArgumentError("invalid uncertainty multipliers"))
    return QSTSUncertaintyScenario(String(id), Float64(load_multiplier), Float64(der_multiplier), Float64(tariff_multiplier))
end

struct QSTSUncertaintyResult
    status::Symbol
    scenario_ids::Vector{String}
    times_s::Vector{Float64}
    v_min_p10_pu::Vector{Float64}
    v_min_p50_pu::Vector{Float64}
    v_min_p90_pu::Vector{Float64}
    losses_mwh_p10::Float64
    losses_mwh_p50::Float64
    losses_mwh_p90::Float64
    tariff_cost_p10::Float64
    tariff_cost_p50::Float64
    tariff_cost_p90::Float64
    escalation_counts::Vector{Int}
    scenario_results::Vector{QSTSResult}
end

# ---------------------------------------------------------------------------
# Backend Extension Hooks & Public Entry Points
# ---------------------------------------------------------------------------

function _execute_qsts(
    ::AbstractAIMORASolverBackend,
    ::QSTSCase,
    ::QSTSSettings,
    ::Union{Nothing,QSTSCheckpoint},
    ::Int,
)
    return SolverUnavailableResult(
        :run_qsts,
        :qsts,
        :unsupported_backend,
        "Active solver backend does not implement :qsts.",
    )
end

"""
Execute a Quasi-Static Time-Series (QSTS) simulation over `case.times_s` with
persistent regulator, capacitor, storage, weather-driven DER, and protection states,
optional warm starts, tariff/energy accounting, selective DAE/EMT escalation triggers,
and deterministic checkpoint/cold-restart support (`REQ-QSTS-001`).
"""
function run_qsts(
    case::QSTSCase;
    settings::QSTSSettings = QSTSSettings(),
    checkpoint::Union{Nothing,QSTSCheckpoint} = nothing,
    stop_step::Integer = length(case.times_s),
)
    st_stop = Int(stop_step)
    1 <= st_stop <= length(case.times_s) ||
        throw(ArgumentError("stop_step must lie in 1:$(length(case.times_s))"))
    if checkpoint !== nothing
        checkpoint.step_index < st_stop ||
            throw(ArgumentError("checkpoint step_index $(checkpoint.step_index) must be < stop_step $(st_stop)"))
    end
    if !solver_available()
        return SolverUnavailableResult(
            :run_qsts,
            :qsts,
            :open_core,
            "Activate a solver backend supporting :qsts to run quasi-static time-series simulation.",
        )
    end
    return _execute_qsts(active_solver_backend(), case, settings, checkpoint, st_stop)
end

"""
Evaluate a deterministic uncertainty ensemble over `scenarios`, scaling load, DER, and
tariff profiles across the QSTS calendar and returning `p10/p50/p90` envelopes for
minimum voltage, losses, tariff cost, and selective escalation counts.
"""
function run_qsts_uncertainty_envelope(
    case::QSTSCase,
    scenarios::AbstractVector{QSTSUncertaintyScenario};
    settings::QSTSSettings = QSTSSettings(),
)
    isempty(scenarios) && throw(ArgumentError("scenarios must not be empty"))
    if !solver_available()
        return SolverUnavailableResult(
            :run_qsts_uncertainty_envelope,
            :qsts,
            :open_core,
            "Activate a solver backend supporting :qsts to run QSTS uncertainty ensembles.",
        )
    end
    results = QSTSResult[]
    for sc in scenarios
        scaled_profiles = QSTSProfile[]
        has_load_prof = false
        for pr in case.profiles
            if pr.target_kind === :load
                has_load_prof = true
                push!(scaled_profiles, QSTSProfile(
                    id = pr.id, target_kind = pr.target_kind, target_id = pr.target_id,
                    values_p = pr.values_p .* sc.load_multiplier,
                    values_q = pr.values_q .* sc.load_multiplier,
                ))
            elseif pr.target_kind === :irradiance_w_m2 || pr.target_kind === :wind_m_s
                push!(scaled_profiles, QSTSProfile(
                    id = pr.id, target_kind = pr.target_kind, target_id = pr.target_id,
                    values_p = pr.values_p .* sc.der_multiplier,
                    values_q = pr.values_q .* sc.der_multiplier,
                ))
            elseif pr.target_kind === :tariff_per_mwh
                push!(scaled_profiles, QSTSProfile(
                    id = pr.id, target_kind = pr.target_kind, target_id = pr.target_id,
                    values_p = pr.values_p .* sc.tariff_multiplier,
                    values_q = pr.values_q .* sc.tariff_multiplier,
                ))
            else
                push!(scaled_profiles, pr)
            end
        end
        if !has_load_prof && sc.load_multiplier != 1.0
            push!(scaled_profiles, QSTSProfile(
                id = "__unc_load_$(sc.id)", target_kind = :load, target_id = "*",
                values_p = fill(sc.load_multiplier, length(case.times_s)),
            ))
        end
        sc_case = QSTSCase(
            revision = "$(case.revision)-$(sc.id)",
            base_case = case.base_case,
            times_s = case.times_s,
            profiles = scaled_profiles,
            events = case.events,
            regulators = case.regulators,
            capacitors = case.capacitors,
            storages = case.storages,
            ders = case.ders,
            protections = case.protections,
            tariff_profile_id = case.tariff_profile_id,
            flat_tariff_per_mwh = case.flat_tariff_per_mwh * sc.tariff_multiplier,
        )
        r = run_qsts(sc_case; settings = settings)
        r isa SolverUnavailableResult && return r
        push!(results, r)
    end

    nt = length(case.times_s)
    ns = length(results)
    _pct(vals::Vector{Float64}, q::Float64) = begin
        sv = sort(vals)
        pos = 1.0 + q * (length(sv) - 1)
        lo = floor(Int, pos); hi = ceil(Int, pos)
        lo == hi ? sv[lo] : (sv[lo] * (hi - pos) + sv[hi] * (pos - lo))
    end

    vmin_p10 = Vector{Float64}(undef, nt)
    vmin_p50 = Vector{Float64}(undef, nt)
    vmin_p90 = Vector{Float64}(undef, nt)
    for k in 1:nt
        vs = Float64[minimum(@view(results[s].bus_voltage_pu[:, k])) for s in 1:ns]
        vmin_p10[k] = _pct(vs, 0.10)
        vmin_p50[k] = _pct(vs, 0.50)
        vmin_p90[k] = _pct(vs, 0.90)
    end
    losses = Float64[r.total_losses_mwh for r in results]
    costs  = Float64[r.total_tariff_cost for r in results]
    escs   = Int[length(r.escalation_triggers) for r in results]
    st = all(r -> r.status === :converged, results) ? :converged : :partial_nonconvergence

    return QSTSUncertaintyResult(
        st, [s.id for s in scenarios], copy(case.times_s),
        vmin_p10, vmin_p50, vmin_p90,
        _pct(losses, 0.10), _pct(losses, 0.50), _pct(losses, 0.90),
        _pct(costs, 0.10), _pct(costs, 0.50), _pct(costs, 0.90),
        escs, results,
    )
end

end
