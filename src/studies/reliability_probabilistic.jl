module ReliabilityProbabilisticStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty

export RELIABILITY_PROBABILISTIC_CONTRACT_VERSION,
       RELIABILITY_STANDARD_ID,
       PROBABILISTIC_STANDARD_ID,
       ReliabilityLoadPointSpec,
       ReliabilityComponentSpec,
       GenerationUnitReliabilitySpec,
       ReliabilityCase,
       ReliabilitySettings,
       LoadPointReliability,
       ReliabilityResult,
       UncertainVariableSpec,
       ProbabilisticPFBusSpec,
       ProbabilisticPFBranchSpec,
       ProbabilisticPFCase,
       ProbabilisticSettings,
       VariableSummary,
       ReducedScenario,
       ProbabilisticPFResult,
       reliability_case_signature,
       probabilistic_case_signature,
       validate_reliability_result,
       validate_probabilistic_result,
       run_reliability_analysis,
       run_probabilistic_power_flow

const RELIABILITY_PROBABILISTIC_CONTRACT_VERSION = v"0.1.0"
const RELIABILITY_STANDARD_ID = "IEEE Std 1366-2022 & Roy Billinton HL-I/Distribution Reliability Contract v1"
const PROBABILISTIC_STANDARD_ID = "AIMORA Correlated Probabilistic Power Flow & Uncertainty Contract v1"

# =============================================================================
# 1. Reliability & Adequacy Contract (REQ-RELIABILITY-001)
# =============================================================================

struct ReliabilityLoadPointSpec
    id::String
    bus_id::String
    customer_count::Int
    avg_load_kw::Float64
    customer_class::Symbol

    function ReliabilityLoadPointSpec(
        id::AbstractString,
        bus_id::AbstractString;
        customer_count::Integer = 100,
        avg_load_kw::Real = 250.0,
        customer_class::Symbol = :residential,
    )
        isempty(strip(id)) && throw(ArgumentError("load point id must be non-empty"))
        customer_count > 0 && avg_load_kw >= 0 || throw(ArgumentError("invalid customer_count or avg_load_kw"))
        customer_class in (:residential, :commercial, :industrial, :critical) ||
            throw(ArgumentError("unsupported customer_class: $customer_class"))
        return new(String(id), String(bus_id), Int(customer_count), Float64(avg_load_kw), customer_class)
    end
end

struct ReliabilityComponentSpec
    id::String
    from_bus::String
    to_bus::String
    failure_rate_per_yr::Float64
    repair_time_hr::Float64
    switching_time_hr::Float64
    has_isolating_switch::Bool
    is_normally_open_tie::Bool
    transfer_capacity_kw::Float64

    function ReliabilityComponentSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        failure_rate_per_yr::Real = 0.10,
        repair_time_hr::Real = 4.0,
        switching_time_hr::Real = 0.5,
        has_isolating_switch::Bool = true,
        is_normally_open_tie::Bool = false,
        transfer_capacity_kw::Real = Inf,
    )
        isempty(strip(id)) && throw(ArgumentError("component id must be non-empty"))
        failure_rate_per_yr >= 0 && repair_time_hr >= 0 && switching_time_hr >= 0 ||
            throw(ArgumentError("failure_rate, repair_time, and switching_time must be non-negative"))
        transfer_capacity_kw >= 0 || throw(ArgumentError("transfer_capacity_kw must be >= 0"))
        return new(
            String(id), String(from_bus), String(to_bus),
            Float64(failure_rate_per_yr), Float64(repair_time_hr), Float64(switching_time_hr),
            has_isolating_switch, is_normally_open_tie, Float64(transfer_capacity_kw),
        )
    end
end

struct GenerationUnitReliabilitySpec
    id::String
    capacity_mw::Float64
    forced_outage_rate::Float64
    mttf_hr::Float64
    mttr_hr::Float64

    function GenerationUnitReliabilitySpec(
        id::AbstractString;
        capacity_mw::Real = 50.0,
        forced_outage_rate::Real = 0.05,
        mttf_hr::Real = 950.0,
        mttr_hr::Real = 50.0,
    )
        isempty(strip(id)) && throw(ArgumentError("generator id must be non-empty"))
        capacity_mw > 0 || throw(ArgumentError("capacity_mw must be > 0"))
        0.0 <= forced_outage_rate <= 1.0 || throw(ArgumentError("forced_outage_rate must be in [0, 1]"))
        mttf_hr > 0 && mttr_hr > 0 || throw(ArgumentError("mttf_hr and mttr_hr must be > 0"))
        return new(String(id), Float64(capacity_mw), Float64(forced_outage_rate), Float64(mttf_hr), Float64(mttr_hr))
    end
end

struct ReliabilityCase
    name::String
    source_buses::Vector{String}
    load_points::Vector{ReliabilityLoadPointSpec}
    components::Vector{ReliabilityComponentSpec}
    generators::Vector{GenerationUnitReliabilitySpec}
    hourly_load_mw::Vector{Float64}
    switching_enabled::Bool

    function ReliabilityCase(;
        name::AbstractString = "reliability_case",
        source_buses::AbstractVector{<:AbstractString} = String[],
        load_points::AbstractVector{ReliabilityLoadPointSpec} = ReliabilityLoadPointSpec[],
        components::AbstractVector{ReliabilityComponentSpec} = ReliabilityComponentSpec[],
        generators::AbstractVector{GenerationUnitReliabilitySpec} = GenerationUnitReliabilitySpec[],
        hourly_load_mw::AbstractVector{<:Real} = Float64[],
        switching_enabled::Bool = true,
    )
        (isempty(load_points) && isempty(generators)) &&
            throw(ArgumentError("ReliabilityCase requires load_points (distribution) or generators (HL-I adequacy)"))
        return new(
            String(name),
            String[String(s) for s in source_buses],
            ReliabilityLoadPointSpec[lp for lp in load_points],
            ReliabilityComponentSpec[c for c in components],
            GenerationUnitReliabilitySpec[g for g in generators],
            Float64[Float64(x) for x in hourly_load_mw],
            switching_enabled,
        )
    end
end

struct ReliabilitySettings
    method::Symbol
    n_years::Int
    seed::UInt64
    convergence_rel_tol::Float64

    function ReliabilitySettings(;
        method::Symbol = :analytical_radial,
        n_years::Integer = 2000,
        seed::Integer = 0x51a7_2026_0000_0001,
        convergence_rel_tol::Real = 0.02,
    )
        method in (:analytical_radial, :analytical_cutset, :sequential_monte_carlo, :copt_exact) ||
            throw(ArgumentError("unsupported reliability method: $method"))
        n_years >= 1 || throw(ArgumentError("n_years must be >= 1"))
        convergence_rel_tol > 0 || throw(ArgumentError("convergence_rel_tol must be > 0"))
        return new(method, Int(n_years), UInt64(seed), Float64(convergence_rel_tol))
    end
end

struct LoadPointReliability
    load_point_id::String
    bus_id::String
    lambda_per_yr::Float64
    r_hr::Float64
    u_hr_per_yr::Float64
    ens_kwh_per_yr::Float64
    customer_count::Int
end

struct ReliabilityResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    method::Symbol
    saifi::Float64
    saidi_hr::Float64
    caidi_hr::Float64
    asai::Float64
    ens_kwh_per_yr::Float64
    aens_kwh_per_cust_yr::Float64
    lolp::Float64
    lole_hr_per_yr::Float64
    eens_mwh_per_yr::Float64
    saidi_ci95_hr::Tuple{Float64, Float64}
    ens_ci95_kwh::Tuple{Float64, Float64}
    rng_seed::UInt64
    rng_stream_sha256::String
    n_samples::Int
    cov_saidi::Float64
    load_point_results::Vector{LoadPointReliability}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# 2. Probabilistic & Uncertainty Power Flow Contract (REQ-PROBABILISTIC-001)
# =============================================================================

struct UncertainVariableSpec
    id::String
    target_kind::Symbol
    target_id::String
    dist_kind::Symbol
    param1::Float64
    param2::Float64
    lower_bound::Float64
    upper_bound::Float64

    function UncertainVariableSpec(
        id::AbstractString,
        target_kind::Symbol,
        target_id::AbstractString;
        dist_kind::Symbol = :normal,
        param1::Real = 10.0,
        param2::Real = 1.0,
        lower_bound::Real = -Inf,
        upper_bound::Real = Inf,
    )
        isempty(strip(id)) && throw(ArgumentError("variable id must be non-empty"))
        target_kind in (:bus_load_p_mw, :bus_load_q_mvar, :bus_gen_p_mw) ||
            throw(ArgumentError("unsupported target_kind: $target_kind"))
        dist_kind in (:normal, :lognormal, :uniform, :weibull) ||
            throw(ArgumentError("unsupported dist_kind: $dist_kind"))
        lower_bound <= upper_bound || throw(ArgumentError("lower_bound must be <= upper_bound"))
        return new(
            String(id), target_kind, String(target_id), dist_kind,
            Float64(param1), Float64(param2), Float64(lower_bound), Float64(upper_bound),
        )
    end
end

struct ProbabilisticPFBusSpec
    id::String
    bus_type::Symbol
    v_set_pu::Float64
    p_load_mw::Float64
    q_load_mvar::Float64
    p_gen_mw::Float64

    function ProbabilisticPFBusSpec(
        id::AbstractString;
        bus_type::Symbol = :pq,
        v_set_pu::Real = 1.0,
        p_load_mw::Real = 0.0,
        q_load_mvar::Real = 0.0,
        p_gen_mw::Real = 0.0,
    )
        bus_type in (:slack, :pv, :pq) || throw(ArgumentError("bus_type must be :slack, :pv, or :pq"))
        v_set_pu > 0 || throw(ArgumentError("v_set_pu must be > 0"))
        return new(String(id), bus_type, Float64(v_set_pu), Float64(p_load_mw), Float64(q_load_mvar), Float64(p_gen_mw))
    end
end

struct ProbabilisticPFBranchSpec
    id::String
    from_bus::String
    to_bus::String
    r_pu::Float64
    x_pu::Float64
    b_shunt_pu::Float64
    rate_mva::Float64

    function ProbabilisticPFBranchSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r_pu::Real = 0.01,
        x_pu::Real = 0.05,
        b_shunt_pu::Real = 0.0,
        rate_mva::Real = 100.0,
    )
        rate_mva > 0 || throw(ArgumentError("rate_mva must be > 0"))
        return new(String(id), String(from_bus), String(to_bus), Float64(r_pu), Float64(x_pu), Float64(b_shunt_pu), Float64(rate_mva))
    end
end

struct ProbabilisticPFCase
    name::String
    base_mva::Float64
    buses::Vector{ProbabilisticPFBusSpec}
    branches::Vector{ProbabilisticPFBranchSpec}
    uncertain_vars::Vector{UncertainVariableSpec}
    correlation_matrix::Matrix{Float64}
    v_min_pu::Float64
    v_max_pu::Float64

    function ProbabilisticPFCase(;
        name::AbstractString = "probabilistic_pf",
        base_mva::Real = 100.0,
        buses::AbstractVector{ProbabilisticPFBusSpec},
        branches::AbstractVector{ProbabilisticPFBranchSpec},
        uncertain_vars::AbstractVector{UncertainVariableSpec},
        correlation_matrix::Union{Nothing, AbstractMatrix{<:Real}} = nothing,
        v_min_pu::Real = 0.95,
        v_max_pu::Real = 1.05,
    )
        base_mva > 0 || throw(ArgumentError("base_mva must be > 0"))
        any(b -> b.bus_type == :slack, buses) || throw(ArgumentError("at least one :slack bus required"))
        nv = length(uncertain_vars)
        nv >= 1 || throw(ArgumentError("at least one uncertain variable is required"))
        R = if correlation_matrix === nothing
            mat = zeros(Float64, nv, nv)
            for i in 1:nv; mat[i, i] = 1.0; end
            mat
        else
            size(correlation_matrix) == (nv, nv) ||
                throw(ArgumentError("correlation_matrix must be $(nv)x$(nv)"))
            Float64[Float64(correlation_matrix[i, j]) for i in 1:nv, j in 1:nv]
        end
        for i in 1:nv
            abs(R[i, i] - 1.0) < 1e-9 || throw(ArgumentError("correlation_matrix diagonal must be 1.0"))
            for j in (i + 1):nv
                abs(R[i, j] - R[j, i]) < 1e-9 || throw(ArgumentError("correlation_matrix must be symmetric"))
                abs(R[i, j]) <= 1.0 + 1e-9 || throw(ArgumentError("correlation entries must be in [-1, 1]"))
            end
        end
        return new(
            String(name), Float64(base_mva),
            ProbabilisticPFBusSpec[b for b in buses],
            ProbabilisticPFBranchSpec[br for br in branches],
            UncertainVariableSpec[v for v in uncertain_vars],
            R, Float64(v_min_pu), Float64(v_max_pu),
        )
    end
end

struct ProbabilisticSettings
    method::Symbol
    n_samples::Int
    seed::UInt64
    n_reduced_scenarios::Int
    compute_sensitivities::Bool

    function ProbabilisticSettings(;
        method::Symbol = :latin_hypercube,
        n_samples::Integer = 500,
        seed::Integer = 0x90b4_2026_0000_0001,
        n_reduced_scenarios::Integer = 0,
        compute_sensitivities::Bool = true,
    )
        method in (:monte_carlo, :latin_hypercube, :sobol_qmc) ||
            throw(ArgumentError("method must be :monte_carlo, :latin_hypercube, or :sobol_qmc"))
        n_samples >= 4 || throw(ArgumentError("n_samples must be >= 4"))
        0 <= n_reduced_scenarios <= n_samples ||
            throw(ArgumentError("n_reduced_scenarios must be in [0, n_samples]"))
        return new(method, Int(n_samples), UInt64(seed), Int(n_reduced_scenarios), compute_sensitivities)
    end
end

struct VariableSummary
    target_id::String
    mean::Float64
    std::Float64
    p05::Float64
    p50::Float64
    p95::Float64
    min_val::Float64
    max_val::Float64
    violation_prob::Float64
end

struct ReducedScenario
    scenario_id::Int
    weight::Float64
    sample_values::Vector{Float64}
end

struct ProbabilisticPFResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    method::Symbol
    n_samples::Int
    n_converged::Int
    bus_voltage_summaries::Vector{VariableSummary}
    branch_loading_summaries::Vector{VariableSummary}
    system_loss_summary::VariableSummary
    overall_violation_prob::Float64
    spearman_voltage_sensitivities::Matrix{Float64}
    reduced_scenarios::Vector{ReducedScenario}
    rng_seed::UInt64
    rng_stream_sha256::String
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# Validation & Signatures
# =============================================================================

function validate_reliability_result(res::ReliabilityResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    isempty(res.rng_stream_sha256) && throw(ArgumentError("rng_stream_sha256 must be non-empty"))
    isfinite(res.saifi) && isfinite(res.saidi_hr) && isfinite(res.asai) &&
        isfinite(res.lolp) && isfinite(res.eens_mwh_per_yr) ||
        throw(ArgumentError("non-finite reliability index"))
    0.0 <= res.asai <= 1.0 + 1e-12 || throw(ArgumentError("ASAI out of [0, 1]"))
    0.0 <= res.lolp <= 1.0 + 1e-12 || throw(ArgumentError("LOLP out of [0, 1]"))
    return true
end

function validate_probabilistic_result(res::ProbabilisticPFResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    isempty(res.rng_stream_sha256) && throw(ArgumentError("rng_stream_sha256 must be non-empty"))
    0.0 <= res.overall_violation_prob <= 1.0 + 1e-12 ||
        throw(ArgumentError("overall_violation_prob out of [0, 1]"))
    if !isempty(res.reduced_scenarios)
        wsum = sum(s.weight for s in res.reduced_scenarios)
        abs(wsum - 1.0) < 1e-9 || throw(ArgumentError("reduced scenario weights must sum to 1.0 (got $wsum)"))
    end
    return true
end

function reliability_case_signature(
    case::ReliabilityCase,
    settings::ReliabilitySettings = ReliabilitySettings(),
)
    parts = String[
        "aimora-reliability-v1",
        case.name,
        join(case.source_buses, ","),
        "$(case.switching_enabled):$(settings.method):$(settings.n_years):$(settings.seed)",
    ]
    for lp in case.load_points; push!(parts, repr(lp)); end
    for c in case.components; push!(parts, repr(c)); end
    for g in case.generators; push!(parts, repr(g)); end
    push!(parts, "nhour=$(length(case.hourly_load_mw))")
    return bytes2hex(sha256(join(parts, "\n")))
end

function probabilistic_case_signature(
    case::ProbabilisticPFCase,
    settings::ProbabilisticSettings = ProbabilisticSettings(),
)
    parts = String[
        "aimora-probabilistic-pf-v1",
        case.name,
        "$(case.base_mva):$(case.v_min_pu):$(case.v_max_pu)",
        "$(settings.method):$(settings.n_samples):$(settings.seed):$(settings.n_reduced_scenarios)",
    ]
    for b in case.buses; push!(parts, repr(b)); end
    for br in case.branches; push!(parts, repr(br)); end
    for v in case.uncertain_vars; push!(parts, repr(v)); end
    push!(parts, repr(case.correlation_matrix))
    return bytes2hex(sha256(join(parts, "\n")))
end

# =============================================================================
# Backend Dispatch
# =============================================================================

function _execute_reliability_analysis end
function _execute_probabilistic_power_flow end

function run_reliability_analysis(
    case::ReliabilityCase;
    settings::ReliabilitySettings = ReliabilitySettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_reliability_analysis, :reliability_probabilistic;
        message = "Reliability and adequacy analysis requires an activated AIMORA solver backend.",
    )
    return _execute_reliability_analysis(backend, case, settings)
end

function run_probabilistic_power_flow(
    case::ProbabilisticPFCase;
    settings::ProbabilisticSettings = ProbabilisticSettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_probabilistic_power_flow, :reliability_probabilistic;
        message = "Probabilistic power flow requires an activated AIMORA solver backend.",
    )
    return _execute_probabilistic_power_flow(backend, case, settings)
end

end
