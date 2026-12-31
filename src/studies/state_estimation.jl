module StateEstimationStudy

using LinearAlgebra
using SHA

using ..AIMORA: AbstractAIMORASolverBackend, SolverUnavailableResult, active_solver_backend, solver_available
using ..BalancedPowerFlow: BalancedBranch, BalancedBus, BalancedGenerator, BalancedLoad,
                           BalancedPowerFlowCase, BalancedShunt, balanced_case_signature

export STATE_ESTIMATION_CONTRACT_VERSION,
       SEMeasurement,
       SEParameterUncertainty,
       SESettings,
       SECase,
       SEObservabilityReport,
       SEResidualReport,
       SETopologyErrorReport,
       SEResult,
       UnbalancedSEBranch,
       UnbalancedSECase,
       UnbalancedSEResult,
       analyze_observability,
       run_state_estimation,
       run_unbalanced_state_estimation

const STATE_ESTIMATION_CONTRACT_VERSION = v"1.0.0"

# ---------------------------------------------------------------------------
# Measurements, Parameter Uncertainty, Settings & Balanced SE Case
# ---------------------------------------------------------------------------

"""
SCADA or synchronized PMU measurement for AC static state estimation.
Supported `kind` values:
- SCADA: `:v_mag` (pu), `:p_inj` (MW), `:q_inj` (MVAr), `:p_flow_from` (MW),
  `:q_flow_from` (MVAr), `:p_flow_to` (MW), `:q_flow_to` (MVAr),
  `:i_mag_from` (pu), `:i_mag_to` (pu).
- PMU: `:pmu_v_mag` (pu), `:pmu_v_ang_rad` (rad),
  `:pmu_i_re_from` (pu), `:pmu_i_im_from` (pu), `:pmu_i_re_to` (pu), `:pmu_i_im_to` (pu).
For unbalanced three-phase SE, set `phase` to `:a`, `:b`, or `:c`.
"""
struct SEMeasurement
    id::String
    kind::Symbol
    target_id::String            # bus_id for bus/injection/PMU-V, branch_id for branch flow/current
    value::Float64
    sigma::Float64
    phase::Symbol                # :abc (balanced), or :a, :b, :c (unbalanced)
    is_pmu::Bool
    enabled::Bool
end

const _VALID_SE_KINDS = (
    :v_mag, :p_inj, :q_inj,
    :p_flow_from, :q_flow_from, :p_flow_to, :q_flow_to,
    :i_mag_from, :i_mag_to,
    :pmu_v_mag, :pmu_v_ang_rad,
    :pmu_i_re_from, :pmu_i_im_from, :pmu_i_re_to, :pmu_i_im_to,
)

function SEMeasurement(;
    id::AbstractString,
    kind::Symbol,
    target_id::AbstractString,
    value::Real,
    sigma::Real,
    phase::Symbol = :abc,
    is_pmu::Bool = (kind in (:pmu_v_mag, :pmu_v_ang_rad, :pmu_i_re_from, :pmu_i_im_from, :pmu_i_re_to, :pmu_i_im_to)),
    enabled::Bool = true,
)
    kind in _VALID_SE_KINDS || throw(ArgumentError("unsupported SEMeasurement kind: $kind"))
    isfinite(value) && isfinite(sigma) && sigma > 0 ||
        throw(ArgumentError("measurement value must be finite and sigma > 0"))
    phase in (:abc, :a, :b, :c) || throw(ArgumentError("phase must be :abc, :a, :b, or :c"))
    return SEMeasurement(String(id), kind, String(target_id), Float64(value), Float64(sigma), phase, Bool(is_pmu), Bool(enabled))
end

struct SEParameterUncertainty
    branch_id::String
    sigma_r_pu::Float64
    sigma_x_pu::Float64
    sigma_b_pu::Float64
    sigma_tap::Float64
end

function SEParameterUncertainty(;
    branch_id::AbstractString,
    sigma_r_pu::Real = 0.0,
    sigma_x_pu::Real = 0.0,
    sigma_b_pu::Real = 0.0,
    sigma_tap::Real = 0.0,
)
    sigma_r_pu >= 0 && sigma_x_pu >= 0 && sigma_b_pu >= 0 && sigma_tap >= 0 ||
        throw(ArgumentError("parameter uncertainties must be >= 0"))
    return SEParameterUncertainty(String(branch_id), Float64(sigma_r_pu), Float64(sigma_x_pu), Float64(sigma_b_pu), Float64(sigma_tap))
end

struct SESettings
    max_iterations::Int
    tolerance::Float64
    flat_start::Bool
    lnr_threshold::Float64
    chi2_alpha::Float64
    remove_bad_data::Bool
    max_bad_data_removals::Int
    detect_topology_errors::Bool
    correct_topology_errors::Bool
    topology_chi2_improvement_ratio::Float64
    reference_bus_id::String
    reference_angle_rad::Float64
end

function SESettings(;
    max_iterations::Integer = 30,
    tolerance::Real = 1.0e-9,
    flat_start::Bool = true,
    lnr_threshold::Real = 3.0,
    chi2_alpha::Real = 0.01,
    remove_bad_data::Bool = false,
    max_bad_data_removals::Integer = 5,
    detect_topology_errors::Bool = false,
    correct_topology_errors::Bool = false,
    topology_chi2_improvement_ratio::Real = 0.5,
    reference_bus_id::AbstractString = "",
    reference_angle_rad::Real = 0.0,
)
    max_iterations >= 1 && tolerance > 0 && lnr_threshold > 0 && 0.0 < chi2_alpha < 1.0 ||
        throw(ArgumentError("invalid SESettings tolerances/thresholds"))
    return SESettings(
        Int(max_iterations), Float64(tolerance), Bool(flat_start),
        Float64(lnr_threshold), Float64(chi2_alpha),
        Bool(remove_bad_data), Int(max_bad_data_removals),
        Bool(detect_topology_errors), Bool(correct_topology_errors),
        Float64(topology_chi2_improvement_ratio),
        String(reference_bus_id), Float64(reference_angle_rad),
    )
end

struct SECase
    revision::String
    base_case::BalancedPowerFlowCase
    measurements::Vector{SEMeasurement}
    parameter_uncertainties::Vector{SEParameterUncertainty}
    suspect_branch_ids::Vector{String}
end

function SECase(;
    revision::AbstractString = "se-v1",
    base_case::BalancedPowerFlowCase,
    measurements::AbstractVector{SEMeasurement},
    parameter_uncertainties::AbstractVector{SEParameterUncertainty} = SEParameterUncertainty[],
    suspect_branch_ids::AbstractVector{<:AbstractString} = String[],
)
    isempty(measurements) && throw(ArgumentError("SECase requires at least one measurement"))
    bus_ids = Set(b.id for b in base_case.buses)
    br_ids  = Set(br.id for br in base_case.branches)
    m_ids   = Set{String}()
    for m in measurements
        m.id in m_ids && throw(ArgumentError("duplicate measurement id: $(m.id)"))
        push!(m_ids, m.id)
        if m.kind in (:v_mag, :p_inj, :q_inj, :pmu_v_mag, :pmu_v_ang_rad)
            m.target_id in bus_ids || throw(ArgumentError("measurement '$(m.id)' references unknown bus '$(m.target_id)'"))
        else
            m.target_id in br_ids || throw(ArgumentError("measurement '$(m.id)' references unknown branch '$(m.target_id)'"))
        end
    end
    for pu in parameter_uncertainties
        pu.branch_id in br_ids || throw(ArgumentError("parameter uncertainty references unknown branch '$(pu.branch_id)'"))
    end
    for sb in suspect_branch_ids
        String(sb) in br_ids || throw(ArgumentError("suspect_branch_id '$(sb)' not found in network"))
    end
    return SECase(
        String(revision), base_case,
        collect(SEMeasurement, measurements),
        collect(SEParameterUncertainty, parameter_uncertainties),
        String[String(s) for s in suspect_branch_ids],
    )
end

# ---------------------------------------------------------------------------
# Observability, Residuals, Topology Errors & Balanced SE Result
# ---------------------------------------------------------------------------

struct SEObservabilityReport
    is_observable::Bool
    numerical_rank::Int
    expected_rank::Int
    redundancy_ratio::Float64
    has_pmu_angle_reference::Bool
    observable_islands::Vector{Vector{String}}
    unobservable_bus_ids::Vector{String}
    critical_measurement_ids::Vector{String}
    smallest_singular_value::Float64
end

struct SEResidualReport
    measurement_id::String
    kind::Symbol
    target_id::String
    measured::Float64
    estimated::Float64
    residual::Float64
    normalized_residual::Float64
    is_critical::Bool
    flagged_bad::Bool
    removed::Bool
end

struct SETopologyErrorReport
    branch_id::String
    reported_closed::Bool
    estimated_closed::Bool
    chi2_before::Float64
    chi2_after::Float64
    max_lnr_before::Float64
    max_lnr_after::Float64
    applied::Bool
end

struct SEResult
    status::Symbol               # :converged, :unobservable, :bad_data_detected, :topology_error_detected, :failed
    failure_message::String
    revision::String
    input_signature_sha256::String
    output_digest_sha256::String
    iterations::Int
    max_update_norm::Float64
    bus_ids::Vector{String}
    voltage_pu::Vector{Float64}
    angle_rad::Vector{Float64}
    voltage_sigma_pu::Vector{Float64}
    angle_sigma_rad::Vector{Float64}
    total_voltage_sigma_pu::Vector{Float64}
    total_angle_sigma_rad::Vector{Float64}
    state_covariance::Matrix{Float64}
    total_state_covariance::Matrix{Float64}
    chi2_stat::Float64
    chi2_threshold::Float64
    chi2_passed::Bool
    dof::Int
    max_lnr::Float64
    observability::SEObservabilityReport
    residuals::Vector{SEResidualReport}
    bad_measurement_ids::Vector{String}
    removed_measurement_ids::Vector{String}
    topology_errors::Vector{SETopologyErrorReport}
end

# ---------------------------------------------------------------------------
# Unbalanced Three-Phase State Estimation Extension
# ---------------------------------------------------------------------------

struct UnbalancedSEBranch
    id::String
    from_bus::String
    to_bus::String
    z_abc_pu::Matrix{ComplexF64}       # 3x3 series phase impedance matrix (pu)
    y_shunt_abc_pu::Matrix{ComplexF64} # 3x3 total shunt phase admittance matrix (pu)
    closed::Bool
end

function UnbalancedSEBranch(;
    id::AbstractString,
    from_bus::AbstractString,
    to_bus::AbstractString,
    z_abc_pu::AbstractMatrix{<:Number},
    y_shunt_abc_pu::AbstractMatrix{<:Number} = zeros(ComplexF64, 3, 3),
    closed::Bool = true,
)
    size(z_abc_pu) == (3, 3) && size(y_shunt_abc_pu) == (3, 3) ||
        throw(ArgumentError("UnbalancedSEBranch requires 3x3 z_abc_pu and y_shunt_abc_pu"))
    return UnbalancedSEBranch(
        String(id), String(from_bus), String(to_bus),
        Matrix{ComplexF64}(z_abc_pu), Matrix{ComplexF64}(y_shunt_abc_pu), Bool(closed),
    )
end

struct UnbalancedSECase
    revision::String
    base_mva_per_phase::Float64
    bus_ids::Vector{String}
    branches::Vector{UnbalancedSEBranch}
    measurements::Vector{SEMeasurement}
    reference_bus_id::String
end

function UnbalancedSECase(;
    revision::AbstractString = "unbal-se-v1",
    base_mva_per_phase::Real = 10.0,
    bus_ids::AbstractVector{<:AbstractString},
    branches::AbstractVector{UnbalancedSEBranch},
    measurements::AbstractVector{SEMeasurement},
    reference_bus_id::AbstractString = String(bus_ids[1]),
)
    base_mva_per_phase > 0 && !isempty(bus_ids) && !isempty(measurements) ||
        throw(ArgumentError("invalid UnbalancedSECase inputs"))
    bset = Set(String(b) for b in bus_ids)
    String(reference_bus_id) in bset || throw(ArgumentError("reference_bus_id must be in bus_ids"))
    for m in measurements
        m.phase in (:a, :b, :c) || throw(ArgumentError("unbalanced SE measurement '$(m.id)' must specify phase :a, :b, or :c"))
    end
    return UnbalancedSECase(
        String(revision), Float64(base_mva_per_phase),
        String[String(b) for b in bus_ids],
        collect(UnbalancedSEBranch, branches),
        collect(SEMeasurement, measurements),
        String(reference_bus_id),
    )
end

struct UnbalancedSEResult
    status::Symbol
    failure_message::String
    revision::String
    input_signature_sha256::String
    output_digest_sha256::String
    iterations::Int
    bus_ids::Vector{String}
    voltage_pu::Matrix{Float64}        # 3 x n_buses (rows: a, b, c)
    angle_rad::Matrix{Float64}         # 3 x n_buses (rows: a, b, c)
    voltage_sigma_pu::Matrix{Float64}
    angle_sigma_rad::Matrix{Float64}
    chi2_stat::Float64
    dof::Int
    max_lnr::Float64
    observability::SEObservabilityReport
    residuals::Vector{SEResidualReport}
    bad_measurement_ids::Vector{String}
    removed_measurement_ids::Vector{String}
end

# ---------------------------------------------------------------------------
# Backend Extension Hooks & Public Entry Points
# ---------------------------------------------------------------------------

function _execute_analyze_observability(::AbstractAIMORASolverBackend, ::SECase, ::SESettings)
    return SolverUnavailableResult(:analyze_observability, :state_estimation, :unsupported_backend,
        "Active solver backend does not implement :state_estimation.")
end

function _execute_state_estimation(::AbstractAIMORASolverBackend, ::SECase, ::SESettings)
    return SolverUnavailableResult(:run_state_estimation, :state_estimation, :unsupported_backend,
        "Active solver backend does not implement :state_estimation.")
end

function _execute_unbalanced_state_estimation(::AbstractAIMORASolverBackend, ::UnbalancedSECase, ::SESettings)
    return SolverUnavailableResult(:run_unbalanced_state_estimation, :state_estimation, :unsupported_backend,
        "Active solver backend does not implement :state_estimation.")
end

"""
Analyze numerical measurement observability, observable islands, and critical measurements
for a static AC state estimation case (`REQ-STATE-ESTIMATION-001`).
"""
function analyze_observability(case::SECase; settings::SESettings = SESettings())
    if !solver_available()
        return SolverUnavailableResult(:analyze_observability, :state_estimation, :open_core,
            "Activate a solver backend supporting :state_estimation to analyze observability.")
    end
    return _execute_analyze_observability(active_solver_backend(), case, settings)
end

"""
Execute balanced AC Weighted Least Squares static state and topology estimation with
SCADA and PMU measurements, observability checks, Chi-square and Largest Normalized
Residual (LNR) bad-data processing, suspect-breaker topology error identification,
and branch parameter uncertainty propagation (`REQ-STATE-ESTIMATION-001`).
"""
function run_state_estimation(case::SECase; settings::SESettings = SESettings())
    if !solver_available()
        return SolverUnavailableResult(:run_state_estimation, :state_estimation, :open_core,
            "Activate a solver backend supporting :state_estimation to run AC state estimation.")
    end
    return _execute_state_estimation(active_solver_backend(), case, settings)
end

"""
Execute mutually coupled three-phase unbalanced AC WLS state estimation with per-phase
SCADA and PMU measurements, observability analysis, and LNR bad-data detection
(`REQ-STATE-ESTIMATION-001`).
"""
function run_unbalanced_state_estimation(case::UnbalancedSECase; settings::SESettings = SESettings())
    if !solver_available()
        return SolverUnavailableResult(:run_unbalanced_state_estimation, :state_estimation, :open_core,
            "Activate a solver backend supporting :state_estimation to run unbalanced 3-phase state estimation.")
    end
    return _execute_unbalanced_state_estimation(active_solver_backend(), case, settings)
end

end
