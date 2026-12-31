module LoadAllocationStudy

using LinearAlgebra
using SHA

using ..AIMORA: AbstractAIMORASolverBackend, SolverUnavailableResult, active_solver_backend, solver_available
using ..BalancedPowerFlow: BalancedBranch, BalancedBus, BalancedGenerator, BalancedLoad,
                           BalancedPowerFlowCase, BalancedShunt, balanced_case_signature

export LOAD_ALLOCATION_CONTRACT_VERSION,
       LoadAllocationTarget,
       LoadAllocationMeasurement,
       LoadAllocationSettings,
       LoadAllocationCase,
       AllocatedLoadPoint,
       MeasurementResidualReport,
       LoadAllocationResult,
       LoadProfileCalibrationCase,
       LoadProfileCalibrationResult,
       allocate_loads,
       calibrate_load_profiles

const LOAD_ALLOCATION_CONTRACT_VERSION = v"1.0.0"

# ---------------------------------------------------------------------------
# Typed Load Targets, Multi-Source Measurements & Settings
# ---------------------------------------------------------------------------

"""
A single bus or per-phase load allocation slot carrying heterogeneous prior evidence:
connected transformer/feeder kVA, customer count, billing window energy (kWh),
class profile multiplier, nominal power factor, prior uncertainty, and physical bounds.
"""
struct LoadAllocationTarget
    id::String
    bus_id::String
    phase::Symbol                # :abc, :a, :b, :c
    zone_id::String
    connected_kva::Float64
    customer_count::Float64
    energy_kwh::Float64
    window_hours::Float64
    profile_factor::Float64
    power_factor::Float64
    prior_p_kw::Float64          # NaN => auto-derived from evidence
    prior_q_kvar::Float64        # NaN => auto-derived from prior_p_kw & power_factor
    prior_sigma_kw::Float64
    prior_sigma_kvar::Float64
    p_min_kw::Float64
    p_max_kw::Float64
    q_min_kvar::Float64
    q_max_kvar::Float64
end

function LoadAllocationTarget(;
    id::AbstractString,
    bus_id::AbstractString,
    phase::Symbol = :abc,
    zone_id::AbstractString = "default",
    connected_kva::Real = 100.0,
    customer_count::Real = 0.0,
    energy_kwh::Real = NaN,
    window_hours::Real = 720.0,
    profile_factor::Real = 1.0,
    power_factor::Real = 0.95,
    prior_p_kw::Real = NaN,
    prior_q_kvar::Real = NaN,
    prior_sigma_kw::Real = NaN,
    prior_sigma_kvar::Real = NaN,
    p_min_kw::Real = 0.0,
    p_max_kw::Real = Inf,
    q_min_kvar::Real = -Inf,
    q_max_kvar::Real = Inf,
)
    phase in (:abc, :a, :b, :c) || throw(ArgumentError("phase must be :abc, :a, :b, or :c"))
    connected_kva >= 0 && customer_count >= 0 || throw(ArgumentError("connected_kva and customer_count must be >= 0"))
    window_hours > 0 || throw(ArgumentError("window_hours must be > 0"))
    0.0 < abs(power_factor) <= 1.0 || throw(ArgumentError("power_factor must lie in (0, 1]"))
    p_min_kw <= p_max_kw && q_min_kvar <= q_max_kvar || throw(ArgumentError("invalid load allocation bounds"))
    if isfinite(prior_sigma_kw) && prior_sigma_kw <= 0
        throw(ArgumentError("prior_sigma_kw must be > 0"))
    end
    if isfinite(prior_sigma_kvar) && prior_sigma_kvar <= 0
        throw(ArgumentError("prior_sigma_kvar must be > 0"))
    end
    return LoadAllocationTarget(
        String(id), String(bus_id), phase, String(zone_id),
        Float64(connected_kva), Float64(customer_count), Float64(energy_kwh),
        Float64(window_hours), Float64(profile_factor), Float64(power_factor),
        Float64(prior_p_kw), Float64(prior_q_kvar),
        Float64(prior_sigma_kw), Float64(prior_sigma_kvar),
        Float64(p_min_kw), Float64(p_max_kw), Float64(q_min_kvar), Float64(q_max_kvar),
    )
end

"""
Heterogeneous field, billing, or state-estimation measurement constraining a subset
of load targets (`target_ids`, or empty for all targets matching `phase` / entire feeder).
"""
struct LoadAllocationMeasurement
    id::String
    kind::Symbol                 # :substation_p, :substation_q, :zone_p, :zone_q, :phase_p, :phase_q, :ami_energy_kwh, :se_bus_p, :se_bus_q
    value::Float64
    sigma::Float64
    target_ids::Vector{String}   # empty => wildcard (all targets or all matching phase)
    phase::Symbol                # :abc (all) or :a, :b, :c
    window_hours::Float64        # used for :ami_energy_kwh
    includes_losses::Bool        # true for head-end substation meters requiring AC loss subtraction
end

function LoadAllocationMeasurement(;
    id::AbstractString,
    kind::Symbol,
    value::Real,
    sigma::Real,
    target_ids::AbstractVector{<:AbstractString} = String[],
    phase::Symbol = :abc,
    window_hours::Real = 720.0,
    includes_losses::Bool = (kind === :substation_p || kind === :substation_q),
)
    kind in (:substation_p, :substation_q, :zone_p, :zone_q, :phase_p, :phase_q, :ami_energy_kwh, :se_bus_p, :se_bus_q) ||
        throw(ArgumentError("unsupported LoadAllocationMeasurement kind: $kind"))
    isfinite(value) && isfinite(sigma) && sigma > 0 ||
        throw(ArgumentError("measurement value must be finite and sigma > 0"))
    phase in (:abc, :a, :b, :c) || throw(ArgumentError("phase must be :abc, :a, :b, or :c"))
    window_hours > 0 || throw(ArgumentError("window_hours must be > 0"))
    return LoadAllocationMeasurement(
        String(id), kind, Float64(value), Float64(sigma),
        String[String(t) for t in target_ids], phase, Float64(window_hours), Bool(includes_losses),
    )
end

struct LoadAllocationSettings
    method::Symbol               # :wls_bayesian, :proportional_kva, :proportional_customer, :proportional_energy
    reconcile_ac_losses::Bool
    max_loss_iterations::Int
    loss_tolerance_kw::Float64
    robust_huber::Bool
    huber_delta::Float64
    bad_data_z_threshold::Float64
    enforce_bounds::Bool
end

function LoadAllocationSettings(;
    method::Symbol = :wls_bayesian,
    reconcile_ac_losses::Bool = true,
    max_loss_iterations::Integer = 15,
    loss_tolerance_kw::Real = 1.0e-6,
    robust_huber::Bool = false,
    huber_delta::Real = 2.5,
    bad_data_z_threshold::Real = 3.0,
    enforce_bounds::Bool = true,
)
    method in (:wls_bayesian, :proportional_kva, :proportional_customer, :proportional_energy) ||
        throw(ArgumentError("unsupported load allocation method: $method"))
    max_loss_iterations >= 1 && loss_tolerance_kw > 0 && huber_delta > 0 && bad_data_z_threshold > 0 ||
        throw(ArgumentError("invalid LoadAllocationSettings tolerances"))
    return LoadAllocationSettings(
        method, Bool(reconcile_ac_losses), Int(max_loss_iterations),
        Float64(loss_tolerance_kw), Bool(robust_huber), Float64(huber_delta),
        Float64(bad_data_z_threshold), Bool(enforce_bounds),
    )
end

struct LoadAllocationCase
    revision::String
    targets::Vector{LoadAllocationTarget}
    measurements::Vector{LoadAllocationMeasurement}
    base_case::Union{Nothing,BalancedPowerFlowCase}
    loss_estimate_p_kw::Float64
    loss_estimate_q_kvar::Float64
end

function LoadAllocationCase(;
    revision::AbstractString = "load-alloc-v1",
    targets::AbstractVector{LoadAllocationTarget},
    measurements::AbstractVector{LoadAllocationMeasurement},
    base_case::Union{Nothing,BalancedPowerFlowCase} = nothing,
    loss_estimate_p_kw::Real = 0.0,
    loss_estimate_q_kvar::Real = 0.0,
)
    isempty(targets) && throw(ArgumentError("LoadAllocationCase requires at least one target"))
    isempty(measurements) && throw(ArgumentError("LoadAllocationCase requires at least one measurement"))
    ids = Set{String}()
    for t in targets
        t.id in ids && throw(ArgumentError("duplicate target id: $(t.id)"))
        push!(ids, t.id)
    end
    for m in measurements
        for tid in m.target_ids
            tid in ids || throw(ArgumentError("measurement '$(m.id)' references unknown target_id '$(tid)'"))
        end
    end
    return LoadAllocationCase(
        String(revision), collect(LoadAllocationTarget, targets),
        collect(LoadAllocationMeasurement, measurements), base_case,
        Float64(loss_estimate_p_kw), Float64(loss_estimate_q_kvar),
    )
end

# ---------------------------------------------------------------------------
# Typed Results & Multi-Period Profile Calibration
# ---------------------------------------------------------------------------

struct AllocatedLoadPoint
    target_id::String
    bus_id::String
    phase::Symbol
    prior_p_kw::Float64
    prior_q_kvar::Float64
    allocated_p_kw::Float64
    allocated_q_kvar::Float64
    sigma_p_kw::Float64
    sigma_q_kvar::Float64
    ci95_p_kw::Tuple{Float64,Float64}
    ci95_q_kvar::Tuple{Float64,Float64}
    at_bound_p::Symbol           # :interior, :lower, :upper
    at_bound_q::Symbol
end

struct MeasurementResidualReport
    measurement_id::String
    kind::Symbol
    measured::Float64
    predicted::Float64
    residual::Float64
    standardized_residual::Float64
    flagged_bad::Bool
    huber_weight::Float64
end

struct LoadAllocationResult
    status::Symbol               # :converged, :bounds_saturated, :bad_data_detected, :failed
    failure_message::String
    method::Symbol
    revision::String
    input_signature_sha256::String
    output_digest_sha256::String
    allocations::Vector{AllocatedLoadPoint}
    p_covariance_kw2::Matrix{Float64}
    q_covariance_kvar2::Matrix{Float64}
    measurement_reports::Vector{MeasurementResidualReport}
    bad_measurement_ids::Vector{String}
    chi2_stat::Float64
    dof::Int
    ac_loss_iterations::Int
    reconciled_loss_p_kw::Float64
    reconciled_loss_q_kvar::Float64
    total_allocated_p_kw::Float64
    total_allocated_q_kvar::Float64
    calibrated_case::Union{Nothing,BalancedPowerFlowCase}
end

struct LoadProfileCalibrationCase
    revision::String
    times_s::Vector{Float64}
    targets::Vector{LoadAllocationTarget}
    prior_profile_p::Matrix{Float64}                  # (n_targets, n_times)
    prior_profile_q::Matrix{Float64}                  # (n_targets, n_times)
    step_measurements::Vector{Vector{LoadAllocationMeasurement}}
    billing_energy_measurements::Vector{LoadAllocationMeasurement}
    base_case::Union{Nothing,BalancedPowerFlowCase}
end

function LoadProfileCalibrationCase(;
    revision::AbstractString = "load-profile-cal-v1",
    times_s::AbstractVector{<:Real},
    targets::AbstractVector{LoadAllocationTarget},
    prior_profile_p::AbstractMatrix{<:Real},
    prior_profile_q::AbstractMatrix{<:Real} = prior_profile_p,
    step_measurements::AbstractVector{<:AbstractVector{LoadAllocationMeasurement}},
    billing_energy_measurements::AbstractVector{LoadAllocationMeasurement} = LoadAllocationMeasurement[],
    base_case::Union{Nothing,BalancedPowerFlowCase} = nothing,
)
    t = Float64[Float64(v) for v in times_s]
    nt = length(t)
    nt >= 2 && all(diff(t) .> 0.0) || throw(ArgumentError("times_s must have >= 2 strictly increasing timestamps"))
    n = length(targets)
    size(prior_profile_p) == (n, nt) && size(prior_profile_q) == (n, nt) ||
        throw(ArgumentError("prior_profile matrices must have size (n_targets, n_times)"))
    length(step_measurements) == nt ||
        throw(ArgumentError("step_measurements must have length n_times"))
    return LoadProfileCalibrationCase(
        String(revision), t, collect(LoadAllocationTarget, targets),
        Matrix{Float64}(prior_profile_p), Matrix{Float64}(prior_profile_q),
        [collect(LoadAllocationMeasurement, ms) for ms in step_measurements],
        collect(LoadAllocationMeasurement, billing_energy_measurements),
        base_case,
    )
end

struct LoadProfileCalibrationResult
    status::Symbol
    revision::String
    input_signature_sha256::String
    output_digest_sha256::String
    times_s::Vector{Float64}
    target_ids::Vector{String}
    allocated_p_kw::Matrix{Float64}      # (n_targets, n_times)
    allocated_q_kvar::Matrix{Float64}
    sigma_p_kw::Matrix{Float64}
    sigma_q_kvar::Matrix{Float64}
    step_losses_p_kw::Vector{Float64}
    energy_closure_error_kwh::Vector{Float64}
    max_step_residual_kw::Float64
end

# ---------------------------------------------------------------------------
# Backend Extension Hooks & Public Entry Points
# ---------------------------------------------------------------------------

function _execute_allocate_loads(
    ::AbstractAIMORASolverBackend,
    ::LoadAllocationCase,
    ::LoadAllocationSettings,
)
    return SolverUnavailableResult(
        :allocate_loads,
        :load_allocation,
        :unsupported_backend,
        "Active solver backend does not implement :load_allocation.",
    )
end

function _execute_calibrate_load_profiles(
    ::AbstractAIMORASolverBackend,
    ::LoadProfileCalibrationCase,
    ::LoadAllocationSettings,
)
    return SolverUnavailableResult(
        :calibrate_load_profiles,
        :load_allocation,
        :unsupported_backend,
        "Active solver backend does not implement :load_allocation.",
    )
end

"""
Allocate measured feeder, zone, phase, AMI energy, and state-estimation loads to
individual buses and phases with exact posterior covariance, 95% credible intervals,
bad-meter detection, optional Huber robustness, and coupled AC loss reconciliation
(`REQ-LOAD-ALLOCATION-001`).
"""
function allocate_loads(
    case::LoadAllocationCase;
    settings::LoadAllocationSettings = LoadAllocationSettings(),
)
    if !solver_available()
        return SolverUnavailableResult(
            :allocate_loads,
            :load_allocation,
            :open_core,
            "Activate a solver backend supporting :load_allocation to run load allocation.",
        )
    end
    return _execute_allocate_loads(active_solver_backend(), case, settings)
end

"""
Calibrate multi-timestamp bus/phase load profiles across `case.times_s` fusing step-level
feeder/zone/phase meters, prior class shapes, and billing-window energy conservation
constraints (`REQ-LOAD-ALLOCATION-001`).
"""
function calibrate_load_profiles(
    case::LoadProfileCalibrationCase;
    settings::LoadAllocationSettings = LoadAllocationSettings(),
)
    if !solver_available()
        return SolverUnavailableResult(
            :calibrate_load_profiles,
            :load_allocation,
            :open_core,
            "Activate a solver backend supporting :load_allocation to calibrate load profiles.",
        )
    end
    return _execute_calibrate_load_profiles(active_solver_backend(), case, settings)
end

end
