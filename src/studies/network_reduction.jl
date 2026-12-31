module NetworkReductionStudy

using LinearAlgebra
using SHA

using ..AIMORA: AbstractAIMORASolverBackend, SolverUnavailableResult, active_solver_backend, solver_available
using ..BalancedPowerFlow: BalancedBranch, BalancedBus, BalancedGenerator, BalancedLoad,
                           BalancedOperatingPointResult, BalancedPowerFlowCase, BalancedShunt,
                           balanced_case_signature
using ..RMSDynamics: RMSDynamicsCase, RMSDynamicResult, RMSExciterSpec, RMSGovernorSpec,
                     RMSInductionMotorSpec, RMSPSSSpec, RMSSynchronousMachineSpec

export NETWORK_REDUCTION_CONTRACT_VERSION,
       NetworkReductionValidity,
       StaticReductionSettings,
       StaticNetworkReductionResult,
       CoherentGeneratorGroup,
       DynamicReductionSettings,
       DynamicCoherencyReductionResult,
       FrequencyDependentReductionSettings,
       FrequencyDependentEquivalentResult,
       MeasurementEquivalentSettings,
       MeasurementEquivalentResult,
       evaluate_rational_admittance,
       run_static_network_reduction,
       run_dynamic_coherency_reduction,
       run_frequency_dependent_reduction,
       fit_measurement_network_equivalent

const NETWORK_REDUCTION_CONTRACT_VERSION = v"1.0.0"

# ---------------------------------------------------------------------------
# Validity & Provenance Contract
# ---------------------------------------------------------------------------

"""
Explicit preserved-behavior, port, operating-point, frequency-range, passivity,
stability, and error envelope contract for all network-reduction equivalents
(`REQ-NETWORK-REDUCTION-001`).
"""
struct NetworkReductionValidity
    method::Symbol
    preserved_behavior::String
    preserved_ports::Vector{String}
    internal_bus_ids::Vector{String}
    boundary_bus_ids::Vector{String}
    external_bus_ids::Vector{String}
    operating_point_signature_sha256::String
    frequency_range_hz::Tuple{Float64,Float64}
    passive::Bool
    passivity_min_hermitian_eig::Float64
    stable::Bool
    max_pole_real_part::Float64
    base_case_voltage_error_pu::Float64
    base_case_power_error_mva::Float64
    relative_model_error::Float64
    notes::Vector{String}
end

# ---------------------------------------------------------------------------
# 1. Static Network Reduction (Kron, Ward, Extended Ward, REI)
# ---------------------------------------------------------------------------

struct StaticReductionSettings
    method::Symbol                         # :kron, :ward, :extended_ward, :rei
    zero_admittance_threshold_pu::Float64
    passivity_tolerance::Float64
    include_external_shunt_loads::Bool
    verify_base_case_pf::Bool
    rei_separate_gen_load::Bool
end

function StaticReductionSettings(;
    method::Symbol = :ward,
    zero_admittance_threshold_pu::Real = 1.0e-10,
    passivity_tolerance::Real = 1.0e-9,
    include_external_shunt_loads::Bool = false,
    verify_base_case_pf::Bool = true,
    rei_separate_gen_load::Bool = true,
)
    method in (:kron, :ward, :extended_ward, :rei) ||
        throw(ArgumentError("method must be :kron, :ward, :extended_ward, or :rei (got $method)"))
    zero_admittance_threshold_pu >= 0 || throw(ArgumentError("zero_admittance_threshold_pu must be >= 0"))
    passivity_tolerance >= 0 || throw(ArgumentError("passivity_tolerance must be >= 0"))
    return StaticReductionSettings(
        method,
        Float64(zero_admittance_threshold_pu),
        Float64(passivity_tolerance),
        Bool(include_external_shunt_loads),
        Bool(verify_base_case_pf),
        Bool(rei_separate_gen_load),
    )
end

struct StaticNetworkReductionResult
    status::Symbol                         # :converged, :singular_external_network, :invalid_partition, :failed
    failure_message::String
    method::Symbol
    input_signature_sha256::String
    output_digest_sha256::String
    retained_bus_ids::Vector{String}
    boundary_bus_ids::Vector{String}
    external_bus_ids::Vector{String}
    equivalent_bus_ids::Vector{String}     # retained_bus_ids + any fictitious Extended-Ward PV or REI nodes
    y_reduced_pu::Matrix{ComplexF64}
    boundary_equivalent_p_mw::Dict{String,Float64}
    boundary_equivalent_q_mvar::Dict{String,Float64}
    rei_calibration_loss_mva::Float64
    reciprocity_error_pu::Float64
    reduced_case::Union{Nothing,BalancedPowerFlowCase}
    validity::NetworkReductionValidity
end

# ---------------------------------------------------------------------------
# 2. Coherency Identification & Dynamic Equivalencing
# ---------------------------------------------------------------------------

struct CoherentGeneratorGroup
    group_id::String
    is_internal::Bool
    reference_generator_id::String
    member_generator_ids::Vector{String}
    member_bus_ids::Vector{String}
    aggregate_bus_id::String
    total_mva_base::Float64
    total_kinetic_energy_mws::Float64
    equivalent_h_s::Float64
    total_p_mw::Float64
    total_q_mvar::Float64
    max_coherency_spread::Float64
end

struct DynamicReductionSettings
    coherency_method::Symbol               # :slow_coherency, :trajectory_coherency, :explicit_groups
    num_external_groups::Int               # used by :slow_coherency (0 = auto)
    trajectory_angle_tol_rad::Float64      # used by :trajectory_coherency
    explicit_external_groups::Vector{Vector{String}}
    aggregate_controls::Bool
    passivity_tolerance::Float64
end

function DynamicReductionSettings(;
    coherency_method::Symbol = :slow_coherency,
    num_external_groups::Integer = 1,
    trajectory_angle_tol_rad::Real = 0.25,
    explicit_external_groups::AbstractVector{<:AbstractVector{<:AbstractString}} = Vector{String}[],
    aggregate_controls::Bool = true,
    passivity_tolerance::Real = 1.0e-9,
)
    coherency_method in (:slow_coherency, :trajectory_coherency, :explicit_groups) ||
        throw(ArgumentError("coherency_method must be :slow_coherency, :trajectory_coherency, or :explicit_groups"))
    num_external_groups >= 1 || throw(ArgumentError("num_external_groups must be >= 1"))
    trajectory_angle_tol_rad > 0 || throw(ArgumentError("trajectory_angle_tol_rad must be > 0"))
    groups_str = [String[String(g) for g in grp] for grp in explicit_external_groups]
    return DynamicReductionSettings(
        coherency_method,
        Int(num_external_groups),
        Float64(trajectory_angle_tol_rad),
        groups_str,
        Bool(aggregate_controls),
        Float64(passivity_tolerance),
    )
end

struct DynamicCoherencyReductionResult
    status::Symbol                         # :converged, :failed
    failure_message::String
    coherency_method::Symbol
    input_signature_sha256::String
    output_digest_sha256::String
    groups::Vector{CoherentGeneratorGroup}
    full_total_kinetic_energy_mws::Float64
    reduced_total_kinetic_energy_mws::Float64
    kinetic_energy_error_mws::Float64
    reduced_pf_case::Union{Nothing,BalancedPowerFlowCase}
    reduced_rms_case::Union{Nothing,RMSDynamicsCase}
    validity::NetworkReductionValidity
end

# ---------------------------------------------------------------------------
# 3. Frequency-Dependent Multi-Port Rational Admittance Equivalent
# ---------------------------------------------------------------------------

struct FrequencyDependentReductionSettings
    f_min_hz::Float64
    f_max_hz::Float64
    num_frequencies::Int
    num_poles::Int
    vf_iterations::Int
    include_s_term::Bool
    enforce_passivity::Bool
    passivity_margin::Float64
end

function FrequencyDependentReductionSettings(;
    f_min_hz::Real = 10.0,
    f_max_hz::Real = 1000.0,
    num_frequencies::Integer = 80,
    num_poles::Integer = 6,
    vf_iterations::Integer = 12,
    include_s_term::Bool = true,
    enforce_passivity::Bool = true,
    passivity_margin::Real = 1.0e-8,
)
    f_min_hz > 0 && f_max_hz > f_min_hz || throw(ArgumentError("require 0 < f_min_hz < f_max_hz"))
    num_frequencies >= 6 || throw(ArgumentError("num_frequencies must be >= 6"))
    num_poles >= 1 || throw(ArgumentError("num_poles must be >= 1"))
    vf_iterations >= 1 || throw(ArgumentError("vf_iterations must be >= 1"))
    return FrequencyDependentReductionSettings(
        Float64(f_min_hz),
        Float64(f_max_hz),
        Int(num_frequencies),
        Int(num_poles),
        Int(vf_iterations),
        Bool(include_s_term),
        Bool(enforce_passivity),
        Float64(passivity_margin),
    )
end

struct FrequencyDependentEquivalentResult
    status::Symbol                         # :converged, :non_passive, :failed
    failure_message::String
    input_signature_sha256::String
    output_digest_sha256::String
    port_bus_ids::Vector{String}
    frequencies_hz::Vector{Float64}
    poles_rad_s::Vector{ComplexF64}
    residues::Vector{Matrix{ComplexF64}}   # Y(s) = d_matrix + s*e_matrix + sum_k residues[k] / (s - poles[k])
    d_matrix::Matrix{Float64}
    e_matrix::Matrix{Float64}
    y_exact_samples::Vector{Matrix{ComplexF64}}
    y_fit_samples::Vector{Matrix{ComplexF64}}
    max_rel_frobenius_error::Float64
    rms_rel_frobenius_error::Float64
    passivity_enforced::Bool
    validity::NetworkReductionValidity
end

"""
Evaluate the rational multi-port admittance matrix `Y(j * 2*pi*f)` of a fitted
`FrequencyDependentEquivalentResult` at frequency `freq_hz`.
"""
function evaluate_rational_admittance(
    poles::AbstractVector{ComplexF64},
    residues::AbstractVector{Matrix{ComplexF64}},
    d_matrix::AbstractMatrix{Float64},
    e_matrix::AbstractMatrix{Float64},
    freq_hz::Real,
)::Matrix{ComplexF64}
    s = im * (2.0 * pi * Float64(freq_hz))
    Y = ComplexF64.(d_matrix) .+ s .* ComplexF64.(e_matrix)
    @inbounds for k in eachindex(poles)
        Y .+= residues[k] ./ (s - poles[k])
    end
    return Y
end

function evaluate_rational_admittance(res::FrequencyDependentEquivalentResult, freq_hz::Real)::Matrix{ComplexF64}
    return evaluate_rational_admittance(res.poles_rad_s, res.residues, res.d_matrix, res.e_matrix, freq_hz)
end

# ---------------------------------------------------------------------------
# 4. Measurement-Fitted Network Equivalent
# ---------------------------------------------------------------------------

struct MeasurementEquivalentSettings
    method::Symbol                         # :thevenin_norton, :rational_admittance
    ridge_regularization::Float64
    min_condition_ratio::Float64           # minimum sigma_min / sigma_max to accept excitation
    num_poles::Int
    vf_iterations::Int
    include_s_term::Bool
    enforce_passivity::Bool
    passivity_tolerance::Float64
end

function MeasurementEquivalentSettings(;
    method::Symbol = :thevenin_norton,
    ridge_regularization::Real = 0.0,
    min_condition_ratio::Real = 1.0e-8,
    num_poles::Integer = 4,
    vf_iterations::Integer = 12,
    include_s_term::Bool = false,
    enforce_passivity::Bool = true,
    passivity_tolerance::Real = 1.0e-8,
)
    method in (:thevenin_norton, :rational_admittance) ||
        throw(ArgumentError("method must be :thevenin_norton or :rational_admittance"))
    ridge_regularization >= 0 || throw(ArgumentError("ridge_regularization must be >= 0"))
    min_condition_ratio > 0 || throw(ArgumentError("min_condition_ratio must be > 0"))
    num_poles >= 1 || throw(ArgumentError("num_poles must be >= 1"))
    return MeasurementEquivalentSettings(
        method,
        Float64(ridge_regularization),
        Float64(min_condition_ratio),
        Int(num_poles),
        Int(vf_iterations),
        Bool(include_s_term),
        Bool(enforce_passivity),
        Float64(passivity_tolerance),
    )
end

struct MeasurementEquivalentResult
    status::Symbol                         # :converged, :insufficient_excitation, :ill_conditioned, :failed
    failure_message::String
    method::Symbol
    input_signature_sha256::String
    output_digest_sha256::String
    port_bus_ids::Vector{String}
    y_norton_pu::Matrix{ComplexF64}        # I_port = i_norton - y_norton * V_port (or Y(f_0))
    i_norton_pu::Vector{ComplexF64}
    v_thevenin_pu::Vector{ComplexF64}
    z_thevenin_pu::Matrix{ComplexF64}
    poles_rad_s::Vector{ComplexF64}
    residues::Vector{Matrix{ComplexF64}}
    d_matrix::Matrix{Float64}
    e_matrix::Matrix{Float64}
    excitation_condition_number::Float64
    fit_rmse::Float64
    relative_fit_error::Float64
    validity::NetworkReductionValidity
end

function evaluate_rational_admittance(res::MeasurementEquivalentResult, freq_hz::Real)::Matrix{ComplexF64}
    return evaluate_rational_admittance(res.poles_rad_s, res.residues, res.d_matrix, res.e_matrix, freq_hz)
end

# ---------------------------------------------------------------------------
# Backend Extension Hooks & Public Entry Points
# ---------------------------------------------------------------------------

function _execute_static_reduction(
    ::AbstractAIMORASolverBackend,
    ::BalancedPowerFlowCase,
    ::BalancedOperatingPointResult,
    ::Vector{String},
    ::StaticReductionSettings,
)
    return SolverUnavailableResult(
        :run_static_network_reduction,
        :network_reduction,
        :unsupported_backend,
        "Active solver backend does not implement :network_reduction.",
    )
end

function _execute_dynamic_coherency_reduction(
    ::AbstractAIMORASolverBackend,
    ::RMSDynamicsCase,
    ::BalancedOperatingPointResult,
    ::Vector{String},
    ::DynamicReductionSettings,
    ::Union{Nothing,RMSDynamicResult},
)
    return SolverUnavailableResult(
        :run_dynamic_coherency_reduction,
        :network_reduction,
        :unsupported_backend,
        "Active solver backend does not implement :network_reduction.",
    )
end

function _execute_frequency_dependent_reduction(
    ::AbstractAIMORASolverBackend,
    ::BalancedPowerFlowCase,
    ::Vector{String},
    ::FrequencyDependentReductionSettings,
)
    return SolverUnavailableResult(
        :run_frequency_dependent_reduction,
        :network_reduction,
        :unsupported_backend,
        "Active solver backend does not implement :network_reduction.",
    )
end

function _execute_measurement_equivalent(
    ::AbstractAIMORASolverBackend,
    ::Vector{String},
    ::Matrix{ComplexF64},
    ::Matrix{ComplexF64},
    ::Vector{Float64},
    ::Vector{Matrix{ComplexF64}},
    ::MeasurementEquivalentSettings,
    ::Float64,
)
    return SolverUnavailableResult(
        :fit_measurement_network_equivalent,
        :network_reduction,
        :unsupported_backend,
        "Active solver backend does not implement :network_reduction.",
    )
end

function _validate_retained_buses(pf_case::BalancedPowerFlowCase, retained_bus_ids::AbstractVector{<:AbstractString})::Vector{String}
    bus_set = Set(b.id for b in pf_case.buses)
    ret = String[String(id) for id in retained_bus_ids]
    isempty(ret) && throw(ArgumentError("retained_bus_ids must not be empty"))
    length(unique(ret)) == length(ret) || throw(ArgumentError("retained_bus_ids contains duplicate bus IDs"))
    for id in ret
        id in bus_set || throw(ArgumentError("retained bus '$id' does not exist in power flow case"))
    end
    length(ret) < length(pf_case.buses) ||
        throw(ArgumentError("retained_bus_ids must be a strict subset of all buses (at least one external bus to reduce)"))
    return ret
end

"""
Compute a static network equivalent (`:kron`, `:ward`, `:extended_ward`, or `:rei`)
for `pf_case` at converged operating point `op`, preserving `retained_bus_ids`
and returning an executable reduced `BalancedPowerFlowCase` plus validity envelope.
"""
function run_static_network_reduction(
    pf_case::BalancedPowerFlowCase,
    op::BalancedOperatingPointResult,
    retained_bus_ids::AbstractVector{<:AbstractString};
    settings::StaticReductionSettings = StaticReductionSettings(),
)
    expected_sig = balanced_case_signature(pf_case)
    op.input_signature_sha256 == expected_sig ||
        throw(ArgumentError("stale or mismatched operating point for static network reduction"))
    op.status === :converged ||
        throw(ArgumentError("static network reduction requires a converged operating point (got status=$(op.status))"))
    ret = _validate_retained_buses(pf_case, retained_bus_ids)
    if !solver_available()
        return SolverUnavailableResult(
            :run_static_network_reduction,
            :network_reduction,
            :open_core,
            "Activate a solver backend supporting :network_reduction to run static network reduction.",
        )
    end
    return _execute_static_reduction(active_solver_backend(), pf_case, op, ret, settings)
end

"""
Identify coherent external generator groups (`:slow_coherency`, `:trajectory_coherency`,
or `:explicit_groups`) and construct an executable inertial/admittance dynamic equivalent
(`reduced_pf_case` and `reduced_rms_case`) preserving `retained_bus_ids` and exact total
kinetic energy.
"""
function run_dynamic_coherency_reduction(
    rms_case::RMSDynamicsCase,
    op::BalancedOperatingPointResult,
    retained_bus_ids::AbstractVector{<:AbstractString};
    settings::DynamicReductionSettings = DynamicReductionSettings(),
    reference_trajectory::Union{Nothing,RMSDynamicResult} = nothing,
)
    pf_case = rms_case.power_flow_case
    expected_sig = balanced_case_signature(pf_case)
    op.input_signature_sha256 == expected_sig ||
        throw(ArgumentError("stale or mismatched operating point for dynamic coherency reduction"))
    op.status === :converged ||
        throw(ArgumentError("dynamic coherency reduction requires a converged operating point (got status=$(op.status))"))
    ret = _validate_retained_buses(pf_case, retained_bus_ids)
    if settings.coherency_method === :trajectory_coherency && reference_trajectory === nothing
        throw(ArgumentError("trajectory_coherency requires reference_trajectory::RMSDynamicResult"))
    end
    if reference_trajectory !== nothing && reference_trajectory.operating_point_signature_sha256 != expected_sig
        throw(ArgumentError("reference_trajectory operating_point_signature_sha256 does not match rms_case"))
    end
    if !solver_available()
        return SolverUnavailableResult(
            :run_dynamic_coherency_reduction,
            :network_reduction,
            :open_core,
            "Activate a solver backend supporting :network_reduction to run dynamic coherency reduction.",
        )
    end
    return _execute_dynamic_coherency_reduction(
        active_solver_backend(),
        rms_case,
        op,
        ret,
        settings,
        reference_trajectory,
    )
end

"""
Compute a multi-port frequency-dependent Kron-reduced admittance equivalent of `pf_case`
at `port_bus_ids` over `[settings.f_min_hz, settings.f_max_hz]` and fit a strictly stable,
passive rational pole-residue macro-model `Y(s) = D + s*E + sum_k R_k / (s - p_k)`.
"""
function run_frequency_dependent_reduction(
    pf_case::BalancedPowerFlowCase,
    port_bus_ids::AbstractVector{<:AbstractString};
    settings::FrequencyDependentReductionSettings = FrequencyDependentReductionSettings(),
)
    ports = _validate_retained_buses(pf_case, port_bus_ids)
    if !solver_available()
        return SolverUnavailableResult(
            :run_frequency_dependent_reduction,
            :network_reduction,
            :open_core,
            "Activate a solver backend supporting :network_reduction to run frequency-dependent network reduction.",
        )
    end
    return _execute_frequency_dependent_reduction(active_solver_backend(), pf_case, ports, settings)
end

"""
Fit a measurement-driven multi-port network equivalent (`:thevenin_norton` from complex
voltage/current phasor snapshots `v_snapshots_pu` and `i_snapshots_pu` of shape
`(n_ports, n_samples)`, or `:rational_admittance` from measured frequency-response
matrices `frequencies_hz` and `y_samples_pu`). Explicitly refuses zero-excitation or
rank-deficient measurement sets.
"""
function fit_measurement_network_equivalent(
    port_bus_ids::AbstractVector{<:AbstractString};
    v_snapshots_pu::AbstractMatrix{<:Number} = zeros(ComplexF64, 0, 0),
    i_snapshots_pu::AbstractMatrix{<:Number} = zeros(ComplexF64, 0, 0),
    frequencies_hz::AbstractVector{<:Real} = Float64[],
    y_samples_pu::AbstractVector{<:AbstractMatrix{<:Number}} = Matrix{ComplexF64}[],
    settings::MeasurementEquivalentSettings = MeasurementEquivalentSettings(),
    nominal_frequency_hz::Real = 60.0,
)
    ports = String[String(id) for id in port_bus_ids]
    isempty(ports) && throw(ArgumentError("port_bus_ids must not be empty"))
    length(unique(ports)) == length(ports) || throw(ArgumentError("port_bus_ids contains duplicates"))
    np = length(ports)
    if settings.method === :thevenin_norton
        size(v_snapshots_pu, 1) == np && size(i_snapshots_pu, 1) == np ||
            throw(ArgumentError("v_snapshots_pu and i_snapshots_pu must have $(np) rows matching port_bus_ids"))
        size(v_snapshots_pu, 2) == size(i_snapshots_pu, 2) ||
            throw(ArgumentError("v_snapshots_pu and i_snapshots_pu must have identical sample counts"))
        size(v_snapshots_pu, 2) >= np + 1 ||
            throw(ArgumentError("need at least $(np + 1) measurement snapshots for $(np)-port Norton/Thevenin fit"))
    else
        length(frequencies_hz) >= 4 || throw(ArgumentError("need at least 4 frequency samples for rational fit"))
        length(y_samples_pu) == length(frequencies_hz) ||
            throw(ArgumentError("y_samples_pu length must match frequencies_hz length"))
        for Yk in y_samples_pu
            size(Yk) == (np, np) || throw(ArgumentError("each Y sample must have size ($(np), $(np))"))
        end
    end
    if !solver_available()
        return SolverUnavailableResult(
            :fit_measurement_network_equivalent,
            :network_reduction,
            :open_core,
            "Activate a solver backend supporting :network_reduction to fit measurement network equivalents.",
        )
    end
    V_mat = Matrix{ComplexF64}(v_snapshots_pu)
    I_mat = Matrix{ComplexF64}(i_snapshots_pu)
    f_vec = Float64[Float64(f) for f in frequencies_hz]
    Y_vec = Matrix{ComplexF64}[Matrix{ComplexF64}(Yk) for Yk in y_samples_pu]
    return _execute_measurement_equivalent(
        active_solver_backend(),
        ports,
        V_mat,
        I_mat,
        f_vec,
        Y_vec,
        settings,
        Float64(nominal_frequency_hz),
    )
end

end
