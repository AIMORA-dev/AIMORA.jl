module ParameterIdentificationStudy

using LinearAlgebra
using SHA

using ..AIMORA: AbstractAIMORASolverBackend, SolverUnavailableResult, active_solver_backend, solver_available

export PARAMETER_IDENTIFICATION_CONTRACT_VERSION,
       ParameterSpec,
       EventObservation,
       EventAlignmentReport,
       IdentifiabilityDiagnostics,
       CrossValidationFoldResult,
       HeldOutEventResult,
       ParameterIdentificationSettings,
       ParameterIdentificationResult,
       align_event_observations,
       run_parameter_identification

const PARAMETER_IDENTIFICATION_CONTRACT_VERSION = v"1.0.0"

# ---------------------------------------------------------------------------
# Typed Parameters, Constraints, Priors, and Observations
# ---------------------------------------------------------------------------

"""
Physical parameter specification with box bounds `[lower, upper]` and optional
Gaussian prior `N(prior_mean, prior_std^2)` (`prior_std = Inf` disables prior).
"""
struct ParameterSpec
    name::String
    initial::Float64
    lower::Float64
    upper::Float64
    prior_mean::Float64
    prior_std::Float64
    scale::Float64
    units::String
end

function ParameterSpec(;
    name::AbstractString,
    initial::Real,
    lower::Real = -Inf,
    upper::Real = Inf,
    prior_mean::Real = NaN,
    prior_std::Real = Inf,
    scale::Real = 1.0,
    units::AbstractString = "",
)
    nm = String(name)
    isempty(nm) && throw(ArgumentError("parameter name must not be empty"))
    x0 = Float64(initial)
    lo = Float64(lower)
    hi = Float64(upper)
    isfinite(x0) || throw(ArgumentError("initial value for '$nm' must be finite"))
    lo < hi || throw(ArgumentError("require lower < upper for parameter '$nm'"))
    lo <= x0 <= hi || throw(ArgumentError("initial value $x0 for '$nm' must lie within [$lo, $hi]"))
    pm = Float64(prior_mean)
    ps = Float64(prior_std)
    ps > 0.0 || throw(ArgumentError("prior_std for '$nm' must be > 0"))
    if isfinite(ps) && !isfinite(pm)
        pm = x0
    end
    sc = Float64(scale)
    sc > 0.0 && isfinite(sc) || throw(ArgumentError("scale for '$nm' must be finite and > 0"))
    return ParameterSpec(nm, x0, lo, hi, pm, ps, sc, String(units))
end

"""
Measured waveform (`domain = :waveform`) or phasor (`domain = :phasor`) event record
with channel matrix `channels` of size `(n_channels, n_times)` and per-channel
measurement noise standard deviations `channel_sigmas`.
"""
struct EventObservation
    id::String
    domain::Symbol                         # :phasor or :waveform
    time_s::Vector{Float64}
    channels::Matrix{Float64}              # (n_channels, n_times)
    channel_names::Vector{String}
    channel_sigmas::Vector{Float64}
    event_onset_s::Float64                 # known onset (NaN => auto-detect during alignment)
    is_held_out::Bool
    input_signals::Dict{String,Vector{Float64}}
    metadata::Dict{String,Float64}
end

function EventObservation(;
    id::AbstractString,
    domain::Symbol = :phasor,
    time_s::AbstractVector{<:Real},
    channels::AbstractMatrix{<:Real},
    channel_names::AbstractVector{<:AbstractString} = String["ch_$i" for i in 1:size(channels, 1)],
    channel_sigmas::AbstractVector{<:Real} = ones(Float64, size(channels, 1)),
    event_onset_s::Real = NaN,
    is_held_out::Bool = false,
    input_signals::AbstractDict{<:AbstractString,<:AbstractVector{<:Real}} = Dict{String,Vector{Float64}}(),
    metadata::AbstractDict{<:AbstractString,<:Real} = Dict{String,Float64}(),
)
    domain in (:phasor, :waveform) || throw(ArgumentError("domain must be :phasor or :waveform (got $domain)"))
    t = Float64[Float64(v) for v in time_s]
    length(t) >= 3 || throw(ArgumentError("observation '$id' must have at least 3 time samples"))
    all(isfinite, t) && all(diff(t) .> 0.0) || throw(ArgumentError("time_s must be finite and strictly increasing"))
    Y = Matrix{Float64}(channels)
    size(Y, 2) == length(t) || throw(ArgumentError("channels column count must match length(time_s)"))
    size(Y, 1) >= 1 || throw(ArgumentError("channels must have at least 1 channel"))
    all(isfinite, Y) || throw(ArgumentError("channels must contain only finite values"))
    cnames = String[String(s) for s in channel_names]
    length(cnames) == size(Y, 1) || throw(ArgumentError("channel_names length must match size(channels, 1)"))
    csig = Float64[Float64(s) for s in channel_sigmas]
    length(csig) == size(Y, 1) && all(s -> isfinite(s) && s > 0.0, csig) ||
        throw(ArgumentError("channel_sigmas must be finite positive values matching channel count"))
    ins = Dict{String,Vector{Float64}}(String(k) => Float64[Float64(x) for x in v] for (k, v) in input_signals)
    meta = Dict{String,Float64}(String(k) => Float64(v) for (k, v) in metadata)
    return EventObservation(String(id), domain, t, Y, cnames, csig, Float64(event_onset_s), Bool(is_held_out), ins, meta)
end

struct EventAlignmentReport
    event_id::String
    detected_onset_s::Float64
    applied_shift_s::Float64
    peak_correlation::Float64
end

struct IdentifiabilityDiagnostics
    parameter_names::Vector{String}
    singular_values::Vector{Float64}
    identifiable_rank::Int
    condition_number::Float64
    collinearity_index::Float64
    data_fisher_matrix::Matrix{Float64}
    posterior_covariance::Matrix{Float64}
    correlation_matrix::Matrix{Float64}
    standard_errors::Vector{Float64}
    ci95_lower::Vector{Float64}
    ci95_upper::Vector{Float64}
    prior_fraction::Vector{Float64}        # fraction of posterior precision coming from prior [0, 1]
    parameter_identifiable::Vector{Bool}
    at_bound::Vector{Symbol}               # :none, :lower, :upper
end

struct CrossValidationFoldResult
    held_out_event_id::String
    fold_parameters::Vector{Float64}
    train_rmse::Float64
    val_rmse::Float64
    val_nrmse::Float64
end

struct HeldOutEventResult
    event_id::String
    domain::Symbol
    rmse::Float64
    nrmse::Float64
    max_abs_error::Float64
    predicted_channels::Matrix{Float64}
end

struct ParameterIdentificationSettings
    model_family::Symbol                   # :synchronous_machine, :zip_dynamic_load, :ibr_controller, :line_transformer, :exciter_governor, :custom_simulator
    max_iterations::Int
    grad_tol::Float64
    step_tol::Float64
    fd_rel_step::Float64
    initial_damping::Float64
    identifiability_rel_tol::Float64
    prior_dominance_threshold::Float64
    align_events::Bool
    reference_onset_s::Float64
    run_cross_validation::Bool
    scale_covariance_by_mse::Bool
end

function ParameterIdentificationSettings(;
    model_family::Symbol = :custom_simulator,
    max_iterations::Integer = 80,
    grad_tol::Real = 1.0e-8,
    step_tol::Real = 1.0e-9,
    fd_rel_step::Real = 1.0e-6,
    initial_damping::Real = 1.0e-3,
    identifiability_rel_tol::Real = 1.0e-5,
    prior_dominance_threshold::Real = 0.85,
    align_events::Bool = false,
    reference_onset_s::Real = 0.0,
    run_cross_validation::Bool = false,
    scale_covariance_by_mse::Bool = true,
)
    model_family in (
        :synchronous_machine,
        :zip_dynamic_load,
        :ibr_controller,
        :line_transformer,
        :exciter_governor,
        :custom_simulator,
    ) || throw(ArgumentError("unsupported model_family: $model_family"))
    max_iterations >= 1 || throw(ArgumentError("max_iterations must be >= 1"))
    grad_tol > 0 && step_tol > 0 && fd_rel_step > 0 || throw(ArgumentError("tolerances and fd_rel_step must be > 0"))
    return ParameterIdentificationSettings(
        model_family,
        Int(max_iterations),
        Float64(grad_tol),
        Float64(step_tol),
        Float64(fd_rel_step),
        Float64(initial_damping),
        Float64(identifiability_rel_tol),
        Float64(prior_dominance_threshold),
        Bool(align_events),
        Float64(reference_onset_s),
        Bool(run_cross_validation),
        Bool(scale_covariance_by_mse),
    )
end

struct ParameterIdentificationResult
    status::Symbol                         # :converged, :prior_dominated, :unidentifiable, :max_iterations, :failed
    failure_message::String
    model_family::Symbol
    input_signature_sha256::String
    output_digest_sha256::String
    parameter_names::Vector{String}
    estimated_parameters::Vector{Float64}
    parameter_dict::Dict{String,Float64}
    iterations::Int
    objective_value::Float64
    train_rmse::Float64
    train_nrmse::Float64
    identifiability::IdentifiabilityDiagnostics
    alignment_reports::Vector{EventAlignmentReport}
    cross_validation_folds::Vector{CrossValidationFoldResult}
    cv_mean_rmse::Float64
    held_out_results::Vector{HeldOutEventResult}
    held_out_mean_rmse::Float64
    notes::Vector{String}
end

# ---------------------------------------------------------------------------
# Backend Extension Hooks & Public Entry Points
# ---------------------------------------------------------------------------

function _execute_align_events(
    ::AbstractAIMORASolverBackend,
    ::Vector{EventObservation},
    ::Float64,
    ::Int,
)
    return SolverUnavailableResult(
        :align_event_observations,
        :parameter_identification,
        :unsupported_backend,
        "Active solver backend does not implement :parameter_identification.",
    )
end

function _execute_parameter_identification(
    ::AbstractAIMORASolverBackend,
    ::Vector{ParameterSpec},
    ::Vector{EventObservation},
    ::ParameterIdentificationSettings,
    ::Any,
)
    return SolverUnavailableResult(
        :run_parameter_identification,
        :parameter_identification,
        :unsupported_backend,
        "Active solver backend does not implement :parameter_identification.",
    )
end

"""
Align a collection of waveform or phasor `EventObservation` records to a common
`reference_onset_s` using pre-event baseline change detection and cross-correlation.
Returns `(aligned_observations, reports)`.
"""
function align_event_observations(
    observations::AbstractVector{EventObservation};
    reference_onset_s::Real = 0.0,
    channel_index::Integer = 1,
)
    isempty(observations) && throw(ArgumentError("observations must not be empty"))
    if !solver_available()
        return SolverUnavailableResult(
            :align_event_observations,
            :parameter_identification,
            :open_core,
            "Activate a solver backend supporting :parameter_identification to align event observations.",
        )
    end
    return _execute_align_events(
        active_solver_backend(),
        collect(EventObservation, observations),
        Float64(reference_onset_s),
        Int(channel_index),
    )
end

"""
Calibrate dynamic-model parameters from waveform or phasor `observations` under
physical box bounds and Gaussian priors (`ParameterSpec`), with optional event
alignment, Fisher-information identifiability and 95% uncertainty quantification,
leave-one-event-out cross-validation, and frozen held-out event validation
(`REQ-PARAMETER-IDENTIFICATION-001`).
"""
function run_parameter_identification(
    parameters::AbstractVector{ParameterSpec},
    observations::AbstractVector{EventObservation};
    settings::ParameterIdentificationSettings = ParameterIdentificationSettings(),
    simulator = nothing,
)
    isempty(parameters) && throw(ArgumentError("parameters must not be empty"))
    isempty(observations) && throw(ArgumentError("observations must not be empty"))
    pnames = [p.name for p in parameters]
    length(unique(pnames)) == length(pnames) || throw(ArgumentError("duplicate parameter names in parameters"))
    any(o -> !o.is_held_out, observations) || throw(ArgumentError("at least one training observation (is_held_out = false) is required"))
    if settings.model_family === :custom_simulator && simulator === nothing
        throw(ArgumentError("model_family = :custom_simulator requires a callable simulator(theta, obs)"))
    end
    if !solver_available()
        return SolverUnavailableResult(
            :run_parameter_identification,
            :parameter_identification,
            :open_core,
            "Activate a solver backend supporting :parameter_identification to run parameter identification.",
        )
    end
    return _execute_parameter_identification(
        active_solver_backend(),
        collect(ParameterSpec, parameters),
        collect(EventObservation, observations),
        settings,
        simulator,
    )
end

end
