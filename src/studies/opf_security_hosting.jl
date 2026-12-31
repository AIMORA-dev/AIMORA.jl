module OPFSecurityHostingStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty

export OPF_SECURITY_HOSTING_CONTRACT_VERSION,
       OPF_SECURITY_HOSTING_STANDARD_ID,
       OPFBusSpec,
       OPFBranchSpec,
       OPFGeneratorSpec,
       OPFNetworkCase,
       OPFSettings,
       OPFGeneratorDispatch,
       OPFBusResult,
       OPFBranchFlow,
       EconomicScheduleResult,
       ContingencySpec,
       ContingencySettings,
       ContingencyEventResult,
       ContingencySecurityResult,
       HostingCapacitySettings,
       BusHostingCapacity,
       HostingCapacityResult,
       opf_case_signature,
       validate_economic_schedule_result,
       run_dc_opf,
       run_ac_opf,
       run_contingency_security,
       run_hosting_capacity

const OPF_SECURITY_HOSTING_CONTRACT_VERSION = v"0.1.0"
const OPF_SECURITY_HOSTING_STANDARD_ID = "AIMORA OPF / N-1 Security / DER Hosting Capacity Formulation v1"

struct OPFBusSpec
    id::String
    nominal_kv::Float64
    is_slack::Bool
    pd_mw::Float64
    qd_mvar::Float64
    v_min_pu::Float64
    v_max_pu::Float64
    gs_pu::Float64
    bs_pu::Float64
    isc_base_ka::Float64
    isc_max_ka::Float64

    function OPFBusSpec(
        id::AbstractString;
        nominal_kv::Real = 138.0,
        is_slack::Bool = false,
        pd_mw::Real = 0.0,
        qd_mvar::Real = 0.0,
        v_min_pu::Real = 0.95,
        v_max_pu::Real = 1.05,
        gs_pu::Real = 0.0,
        bs_pu::Real = 0.0,
        isc_base_ka::Real = 0.0,
        isc_max_ka::Real = Inf,
    )
        isempty(strip(id)) && throw(ArgumentError("bus id must be non-empty"))
        nominal_kv > 0 && v_min_pu > 0 && v_max_pu >= v_min_pu ||
            throw(ArgumentError("invalid voltage bounds on bus $id"))
        return new(
            String(id), Float64(nominal_kv), is_slack, Float64(pd_mw), Float64(qd_mvar),
            Float64(v_min_pu), Float64(v_max_pu), Float64(gs_pu), Float64(bs_pu),
            Float64(isc_base_ka), Float64(isc_max_ka),
        )
    end
end

struct OPFBranchSpec
    id::String
    from_bus::String
    to_bus::String
    r_pu::Float64
    x_pu::Float64
    b_pu::Float64
    s_max_mva::Float64
    tap_pu::Float64
    phase_shift_deg::Float64
    in_service::Bool

    function OPFBranchSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r_pu::Real = 0.0,
        x_pu::Real,
        b_pu::Real = 0.0,
        s_max_mva::Real = Inf,
        tap_pu::Real = 1.0,
        phase_shift_deg::Real = 0.0,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("branch id must be non-empty"))
        r_pu >= 0 && abs(x_pu) > 0 && tap_pu > 0 && (s_max_mva > 0 || isinf(s_max_mva)) ||
            throw(ArgumentError("invalid branch parameters on $id"))
        return new(
            String(id), String(from_bus), String(to_bus),
            Float64(r_pu), Float64(x_pu), Float64(b_pu), Float64(s_max_mva),
            Float64(tap_pu), Float64(phase_shift_deg), in_service,
        )
    end
end

"""
    OPFGeneratorSpec

Dispatchable generator with quadratic cost `c2 * P^2 + c1 * P + c0` (`P` in MW,
cost in \$/h) and active/reactive capability bounds.
"""
struct OPFGeneratorSpec
    id::String
    bus_id::String
    p_min_mw::Float64
    p_max_mw::Float64
    q_min_mvar::Float64
    q_max_mvar::Float64
    c2_per_mw2::Float64
    c1_per_mw::Float64
    c0_fixed::Float64
    in_service::Bool

    function OPFGeneratorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        p_min_mw::Real = 0.0,
        p_max_mw::Real,
        q_min_mvar::Real = -Inf,
        q_max_mvar::Real = Inf,
        c2_per_mw2::Real = 0.0,
        c1_per_mw::Real = 20.0,
        c0_fixed::Real = 0.0,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("generator id must be non-empty"))
        p_max_mw >= p_min_mw && q_max_mvar >= q_min_mvar && c2_per_mw2 >= 0.0 ||
            throw(ArgumentError("invalid generator bounds or non-convex c2 < 0 on $id"))
        return new(
            String(id), String(bus_id), Float64(p_min_mw), Float64(p_max_mw),
            Float64(q_min_mvar), Float64(q_max_mvar),
            Float64(c2_per_mw2), Float64(c1_per_mw), Float64(c0_fixed), in_service,
        )
    end
end

struct OPFNetworkCase
    name::String
    base_mva::Float64
    buses::Vector{OPFBusSpec}
    branches::Vector{OPFBranchSpec}
    generators::Vector{OPFGeneratorSpec}

    function OPFNetworkCase(;
        name::AbstractString = "opf_network",
        base_mva::Real = 100.0,
        buses::AbstractVector{OPFBusSpec},
        branches::AbstractVector{OPFBranchSpec},
        generators::AbstractVector{OPFGeneratorSpec},
    )
        isempty(buses) && throw(ArgumentError("at least one bus is required"))
        base_mva > 0 || throw(ArgumentError("base_mva must be positive"))
        count(b -> b.is_slack, buses) >= 1 || throw(ArgumentError("at least one slack bus is required"))
        return new(
            String(name), Float64(base_mva),
            OPFBusSpec[b for b in buses],
            OPFBranchSpec[br for br in branches],
            OPFGeneratorSpec[g for g in generators],
        )
    end
end

struct OPFSettings
    objective::Symbol
    tol_primal::Float64
    tol_dual::Float64
    tol_gap::Float64
    max_iterations::Int

    function OPFSettings(;
        objective::Symbol = :cost_minimization,
        tol_primal::Real = 1e-8,
        tol_dual::Real = 1e-6,
        tol_gap::Real = 1e-7,
        max_iterations::Integer = 80,
    )
        objective in (:cost_minimization, :loss_minimization) ||
            throw(ArgumentError("objective must be :cost_minimization or :loss_minimization"))
        max_iterations >= 5 || throw(ArgumentError("max_iterations must be >= 5"))
        return new(objective, Float64(tol_primal), Float64(tol_dual), Float64(tol_gap), Int(max_iterations))
    end
end

struct OPFGeneratorDispatch
    generator_id::String
    bus_id::String
    p_mw::Float64
    q_mvar::Float64
    cost_per_hr::Float64
    marginal_cost_per_mwh::Float64
    at_p_min::Bool
    at_p_max::Bool
end

struct OPFBusResult
    bus_id::String
    vm_pu::Float64
    va_deg::Float64
    lmp_p_per_mwh::Float64
    lmp_q_per_mvarh::Float64
end

struct OPFBranchFlow
    branch_id::String
    from_bus::String
    to_bus::String
    p_from_mw::Float64
    q_from_mvar::Float64
    s_from_mva::Float64
    s_max_mva::Float64
    loading_pct::Float64
    congested::Bool
    shadow_price_per_mva::Float64
end

"""
    EconomicScheduleResult

Canonical reusable DC-OPF / AC-OPF dispatch, pricing (LMP), congestion, and
KKT optimality result (`REQ-OPF-001`).
"""
struct EconomicScheduleResult
    status::Symbol
    converged::Bool
    formulation::Symbol
    standard::StandardReference
    objective_value::Float64
    total_generation_mw::Float64
    total_load_mw::Float64
    total_losses_mw::Float64
    dispatches::Vector{OPFGeneratorDispatch}
    bus_results::Vector{OPFBusResult}
    branch_flows::Vector{OPFBranchFlow}
    primal_residual::Float64
    dual_residual::Float64
    duality_gap::Float64
    iterations::Int
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

struct ContingencySpec
    id::String
    outaged_branch_ids::Vector{String}

    function ContingencySpec(id::AbstractString, outaged_branch_ids::AbstractVector{<:AbstractString})
        isempty(outaged_branch_ids) && throw(ArgumentError("contingency must outage at least one branch"))
        return new(String(id), String[String(b) for b in outaged_branch_ids])
    end
end

struct ContingencySettings
    verify_ac::Bool
    include_all_n1::Bool
    max_ac_verifications::Int
    emergency_rating_factor::Float64
    v_min_emerg_pu::Float64
    v_max_emerg_pu::Float64
    base_opf_max_iterations::Int
    base_dispatch::Union{Nothing, EconomicScheduleResult}

    function ContingencySettings(;
        verify_ac::Bool = true,
        include_all_n1::Bool = true,
        max_ac_verifications::Integer = 200,
        emergency_rating_factor::Real = 1.0,
        v_min_emerg_pu::Real = 0.90,
        v_max_emerg_pu::Real = 1.08,
        base_opf_max_iterations::Integer = 80,
        base_dispatch::Union{Nothing, EconomicScheduleResult} = nothing,
    )
        emergency_rating_factor > 0 && v_min_emerg_pu > 0 && v_max_emerg_pu > v_min_emerg_pu && base_opf_max_iterations >= 1 ||
            throw(ArgumentError("invalid emergency limits or base_opf_max_iterations"))
        return new(
            verify_ac, include_all_n1, Int(max_ac_verifications),
            Float64(emergency_rating_factor), Float64(v_min_emerg_pu), Float64(v_max_emerg_pu),
            Int(base_opf_max_iterations), base_dispatch,
        )
    end
end

struct ContingencyEventResult
    contingency_id::String
    outaged_branches::Vector{String}
    islanded::Bool
    ac_verified::Bool
    ac_converged::Bool
    dc_max_loading_pct::Float64
    ac_max_loading_pct::Float64
    worst_branch_id::String
    v_min_pu::Float64
    v_max_pu::Float64
    severity_index::Float64
    secure::Bool
    violations::Vector{String}
end

struct ContingencySecurityResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    n_contingencies::Int
    n_secure::Int
    n_violated::Int
    n_islanded::Int
    all_secure::Bool
    events::Vector{ContingencyEventResult}
    input_signature::String
    diagnostics::Dict{String, Any}
end

struct HostingCapacitySettings
    candidate_buses::Vector{String}
    p_search_max_mw::Float64
    der_power_factor::Float64
    v_max_pu::Float64
    max_voltage_rise_pu::Float64
    thermal_limit_pct::Float64
    min_load_scale::Float64
    ibr_fault_k_factor::Float64
    bisection_tol_mw::Float64

    function HostingCapacitySettings(;
        candidate_buses::AbstractVector{<:AbstractString} = String[],
        p_search_max_mw::Real = 50.0,
        der_power_factor::Real = 1.0,
        v_max_pu::Real = 1.05,
        max_voltage_rise_pu::Real = 0.05,
        thermal_limit_pct::Real = 100.0,
        min_load_scale::Real = 0.30,
        ibr_fault_k_factor::Real = 1.2,
        bisection_tol_mw::Real = 1e-3,
    )
        p_search_max_mw > 0 && 0 < der_power_factor <= 1.0 && v_max_pu > 1.0 && bisection_tol_mw > 0 ||
            throw(ArgumentError("invalid hosting capacity settings"))
        return new(
            String[String(b) for b in candidate_buses],
            Float64(p_search_max_mw), Float64(der_power_factor), Float64(v_max_pu),
            Float64(max_voltage_rise_pu), Float64(thermal_limit_pct), Float64(min_load_scale),
            Float64(ibr_fault_k_factor), Float64(bisection_tol_mw),
        )
    end
end

struct BusHostingCapacity
    bus_id::String
    max_der_mw::Float64
    binding_constraint::Symbol
    v_base_pu::Float64
    v_at_limit_pu::Float64
    max_branch_loading_pct::Float64
    fault_current_at_limit_ka::Float64
end

struct HostingCapacityResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    bus_capacities::Vector{BusHostingCapacity}
    min_hosting_mw::Float64
    max_hosting_mw::Float64
    input_signature::String
    diagnostics::Dict{String, Any}
end

function validate_economic_schedule_result(res::EconomicScheduleResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    if res.converged
        isfinite(res.objective_value) || throw(ArgumentError("non-finite objective_value"))
        res.primal_residual <= 1e-5 || throw(ArgumentError("primal residual $(res.primal_residual) exceeds tolerance"))
    end
    return true
end

function opf_case_signature(case::OPFNetworkCase, tag::AbstractString = "")
    parts = String["aimora-opf-sec-host-v1", case.name, string(case.base_mva), String(tag)]
    for b in case.buses; push!(parts, repr(b)); end
    for br in case.branches; push!(parts, repr(br)); end
    for g in case.generators; push!(parts, repr(g)); end
    return bytes2hex(sha256(join(parts, "\n")))
end

function _execute_dc_opf end
function _execute_ac_opf end
function _execute_contingency_security end
function _execute_hosting_capacity end

function run_dc_opf(case::OPFNetworkCase; settings::OPFSettings = OPFSettings(), backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_dc_opf, :opf_security_hosting;
        message = "DC optimal power flow requires an activated AIMORA solver backend.",
    )
    return _execute_dc_opf(backend, case, settings)
end

function run_ac_opf(case::OPFNetworkCase; settings::OPFSettings = OPFSettings(), backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_ac_opf, :opf_security_hosting;
        message = "AC optimal power flow requires an activated AIMORA solver backend.",
    )
    return _execute_ac_opf(backend, case, settings)
end

function run_contingency_security(
    case::OPFNetworkCase;
    contingencies::AbstractVector{ContingencySpec} = ContingencySpec[],
    settings::ContingencySettings = ContingencySettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_contingency_security, :opf_security_hosting;
        message = "Contingency security assessment requires an activated AIMORA solver backend.",
    )
    return _execute_contingency_security(backend, case, ContingencySpec[c for c in contingencies], settings)
end

function run_hosting_capacity(
    case::OPFNetworkCase;
    settings::HostingCapacitySettings = HostingCapacitySettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_hosting_capacity, :opf_security_hosting;
        message = "DER hosting capacity analysis requires an activated AIMORA solver backend.",
    )
    return _execute_hosting_capacity(backend, case, settings)
end

end
