module GroundingPlanningStudy

using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty: StandardReference, FaultDutyResult

export GROUNDING_PLANNING_CONTRACT_VERSION,
       IEEE80_GROUNDING_STANDARD_ID,
       PLACEMENT_EXPANSION_STANDARD_ID,
       GroundingGridCase,
       GroundingGridResult,
       PlacementBusSpec,
       PlacementBranchSpec,
       CapacitorDEROption,
       CapacitorDERPlacementCase,
       PlacementSelection,
       CapacitorDERPlacementResult,
       ExpansionBusSpec,
       ExpansionBranchSpec,
       ExpansionCandidateProject,
       ExpansionPlanningCase,
       ExpansionYearlySummary,
       ExpansionPlanningResult,
       run_substation_grounding,
       run_capacitor_der_placement,
       run_expansion_planning

const GROUNDING_PLANNING_CONTRACT_VERSION = v"1.0.0"
const IEEE80_GROUNDING_STANDARD_ID = "IEEE-Std-80-2013-Grounding"
const PLACEMENT_EXPANSION_STANDARD_ID = "AIMORA-PLACEMENT-EXPANSION-v1"

"""
    GroundingGridCase

Substation rectangular grounding grid specification per IEEE Std 80-2013, supporting
surface crushed-rock layer derating (`rho_s_ohm_m`, `h_s_m`), homogeneous or two-layer
soil, perimeter ground rods, fault-current split (`split_factor`) and DC decrement
(`x_over_r`), 50 kg or 70 kg body weight, and optional upstream `FaultDutyResult` binding.
"""
struct GroundingGridCase
    name::String
    lx_m::Float64
    ly_m::Float64
    spacing_d_m::Float64
    burial_depth_h_m::Float64
    conductor_area_mm2::Float64
    conductor_material::Symbol # :copper_annealed, :copper_clad_steel, :aluminum
    n_ground_rods::Int
    rod_length_m::Float64
    rods_on_perimeter::Bool
    rho_soil_ohm_m::Float64
    rho_bottom_ohm_m::Float64
    top_layer_depth_m::Float64
    rho_surface_ohm_m::Float64
    surface_thickness_m::Float64
    fault_current_ka::Float64
    split_factor::Float64
    x_over_r::Float64
    frequency_hz::Float64
    fault_duration_s::Float64
    body_weight_kg::Int # 50 or 70
    ambient_temp_c::Float64
    upstream_fault_signature::String

    function GroundingGridCase(;
        name::AbstractString = "ieee80_grid",
        lx_m::Real,
        ly_m::Real,
        spacing_d_m::Real,
        burial_depth_h_m::Real = 0.5,
        conductor_area_mm2::Real = 120.0,
        conductor_material::Symbol = :copper_annealed,
        n_ground_rods::Integer = 0,
        rod_length_m::Real = 3.0,
        rods_on_perimeter::Bool = true,
        rho_soil_ohm_m::Real,
        rho_bottom_ohm_m::Real = rho_soil_ohm_m,
        top_layer_depth_m::Real = Inf,
        surface_thickness_m::Real = 0.10,
        rho_surface_ohm_m::Real = (surface_thickness_m <= 1e-9 ? rho_soil_ohm_m : 2500.0),
        fault_current_ka::Real,
        split_factor::Real = 0.60,
        x_over_r::Real = 15.0,
        frequency_hz::Real = 60.0,
        fault_duration_s::Real = 0.50,
        body_weight_kg::Integer = 70,
        ambient_temp_c::Real = 40.0,
        upstream_fault_signature::AbstractString = "",
    )
        lx_m > 0 && ly_m > 0 && spacing_d_m > 0 && burial_depth_h_m > 0 && conductor_area_mm2 > 0 ||
            throw(ArgumentError("invalid grid geometry or conductor area"))
        conductor_material in (:copper_annealed, :copper_clad_steel, :aluminum) ||
            throw(ArgumentError("unsupported conductor_material: $conductor_material"))
        body_weight_kg in (50, 70) || throw(ArgumentError("body_weight_kg must be 50 or 70"))
        rho_soil_ohm_m > 0 && rho_bottom_ohm_m > 0 && rho_surface_ohm_m > 0 && surface_thickness_m >= 0 ||
            throw(ArgumentError("invalid soil or surface resistivity parameters"))
        (top_layer_depth_m >= 0 || isinf(top_layer_depth_m)) ||
            throw(ArgumentError("top_layer_depth_m must be non-negative or Inf"))
        fault_current_ka > 0 && 0 < split_factor <= 1.0 && x_over_r >= 0 && frequency_hz > 0 && fault_duration_s > 0 ||
            throw(ArgumentError("invalid fault current, split factor, or duration"))
        return new(
            String(name), Float64(lx_m), Float64(ly_m), Float64(spacing_d_m),
            Float64(burial_depth_h_m), Float64(conductor_area_mm2), conductor_material,
            Int(n_ground_rods), Float64(rod_length_m), rods_on_perimeter,
            Float64(rho_soil_ohm_m), Float64(rho_bottom_ohm_m), Float64(top_layer_depth_m),
            Float64(rho_surface_ohm_m), Float64(surface_thickness_m),
            Float64(fault_current_ka), Float64(split_factor), Float64(x_over_r),
            Float64(frequency_hz), Float64(fault_duration_s), Int(body_weight_kg),
            Float64(ambient_temp_c), String(upstream_fault_signature),
        )
    end
end

"""
    GroundingGridCase(fault_duty::FaultDutyResult, bus_id::AbstractString; kwargs...)

Convenience constructor directly binding maximum symmetrical fault current, X/R ratio,
frequency, and SHA-256 provenance from an upstream canonical `FaultDutyResult`.
"""
function GroundingGridCase(fault_duty::FaultDutyResult, bus_id::AbstractString; kwargs...)
    matches = filter(b -> b.bus_id == bus_id, fault_duty.bus_duties)
    isempty(matches) && throw(ArgumentError("bus_id $bus_id not found in FaultDutyResult"))
    worst = matches[argmax([b.ik_double_prime_ka for b in matches])]
    return GroundingGridCase(;
        fault_current_ka = worst.ik_double_prime_ka,
        x_over_r = worst.x_over_r,
        frequency_hz = fault_duty.frequency_hz,
        upstream_fault_signature = fault_duty.input_signature,
        kwargs...,
    )
end

struct GroundingGridResult
    status::Symbol # :safe, :unsafe
    converged::Bool
    standard::StandardReference
    effective_rho_ohm_m::Float64
    surface_derating_cs::Float64
    decrement_factor_df::Float64
    i_grid_max_ka::Float64
    grid_resistance_ohm::Float64
    gpr_v::Float64
    e_touch_tolerable_v::Float64
    e_step_tolerable_v::Float64
    e_mesh_v::Float64
    e_step_v::Float64
    min_conductor_area_mm2::Float64
    touch_pass::Bool
    step_pass::Bool
    conductor_pass::Bool
    overall_safe::Bool
    touch_margin_pct::Float64
    step_margin_pct::Float64
    upstream_fault_signature::String
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

struct PlacementBusSpec
    id::String
    p_load_kw::Float64
    q_load_kvar::Float64
    is_source::Bool
    v_source_pu::Float64
    candidate::Bool

    function PlacementBusSpec(
        id::AbstractString;
        p_load_kw::Real = 0.0,
        q_load_kvar::Real = 0.0,
        is_source::Bool = false,
        v_source_pu::Real = 1.0,
        candidate::Bool = !is_source,
    )
        isempty(strip(id)) && throw(ArgumentError("bus id must be non-empty"))
        return new(String(id), Float64(p_load_kw), Float64(q_load_kvar), is_source, Float64(v_source_pu), candidate)
    end
end

struct PlacementBranchSpec
    id::String
    from_bus::String
    to_bus::String
    r_ohm::Float64
    x_ohm::Float64
    i_max_a::Float64

    function PlacementBranchSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r_ohm::Real,
        x_ohm::Real,
        i_max_a::Real = 400.0,
    )
        r_ohm >= 0 && x_ohm >= 0 && (r_ohm > 0 || x_ohm > 0) && i_max_a > 0 ||
            throw(ArgumentError("invalid placement branch $id"))
        return new(String(id), String(from_bus), String(to_bus), Float64(r_ohm), Float64(x_ohm), Float64(i_max_a))
    end
end

struct CapacitorDEROption
    id::String
    kind::Symbol # :capacitor or :der
    p_inject_kw::Float64
    q_inject_kvar::Float64
    capex_usd::Float64
    annual_om_usd::Float64
    annual_energy_benefit_usd::Float64

    function CapacitorDEROption(
        id::AbstractString;
        kind::Symbol,
        p_inject_kw::Real = 0.0,
        q_inject_kvar::Real = 0.0,
        capex_usd::Real,
        annual_om_usd::Real = 0.0,
        annual_energy_benefit_usd::Real = 0.0,
    )
        kind in (:capacitor, :der) || throw(ArgumentError("kind must be :capacitor or :der"))
        capex_usd >= 0 && annual_om_usd >= 0 && annual_energy_benefit_usd >= 0 ||
            throw(ArgumentError("negative cost/benefit on $id"))
        return new(String(id), kind, Float64(p_inject_kw), Float64(q_inject_kvar), Float64(capex_usd), Float64(annual_om_usd), Float64(annual_energy_benefit_usd))
    end
end

struct CapacitorDERPlacementCase
    name::String
    v_base_kv::Float64
    buses::Vector{PlacementBusSpec}
    branches::Vector{PlacementBranchSpec}
    catalogue::Vector{CapacitorDEROption}
    max_installations::Int
    budget_usd::Float64
    energy_loss_price_per_kwh::Float64
    horizon_years::Int
    discount_rate::Float64
    v_min_pu::Float64
    v_max_pu::Float64
    max_loading_pct::Float64

    function CapacitorDERPlacementCase(;
        name::AbstractString = "cap_der_placement",
        v_base_kv::Real = 12.66,
        buses::AbstractVector{PlacementBusSpec},
        branches::AbstractVector{PlacementBranchSpec},
        catalogue::AbstractVector{CapacitorDEROption},
        max_installations::Integer = 3,
        budget_usd::Real = Inf,
        energy_loss_price_per_kwh::Real = 0.08,
        horizon_years::Integer = 10,
        discount_rate::Real = 0.06,
        v_min_pu::Real = 0.95,
        v_max_pu::Real = 1.05,
        max_loading_pct::Real = 100.0,
    )
        isempty(buses) && throw(ArgumentError("buses required"))
        count(b -> b.is_source, buses) >= 1 || throw(ArgumentError("at least one source bus required"))
        !isempty(catalogue) || throw(ArgumentError("catalogue must be non-empty"))
        max_installations >= 1 && horizon_years >= 1 && discount_rate >= 0 ||
            throw(ArgumentError("invalid placement horizon or budget settings"))
        return new(
            String(name), Float64(v_base_kv),
            PlacementBusSpec[b for b in buses], PlacementBranchSpec[br for br in branches],
            CapacitorDEROption[c for c in catalogue], Int(max_installations), Float64(budget_usd),
            Float64(energy_loss_price_per_kwh), Int(horizon_years), Float64(discount_rate),
            Float64(v_min_pu), Float64(v_max_pu), Float64(max_loading_pct),
        )
    end
end

struct PlacementSelection
    bus_id::String
    option_id::String
    kind::Symbol
    p_inject_kw::Float64
    q_inject_kvar::Float64
    capex_usd::Float64
end

struct CapacitorDERPlacementResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    base_loss_kw::Float64
    optimized_loss_kw::Float64
    loss_reduction_pct::Float64
    base_v_min_pu::Float64
    optimized_v_min_pu::Float64
    optimized_v_max_pu::Float64
    max_loading_pct::Float64
    base_npv_cost_usd::Float64
    optimized_npv_cost_usd::Float64
    npv_savings_usd::Float64
    total_capex_usd::Float64
    selections::Vector{PlacementSelection}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

struct ExpansionBusSpec
    id::String
    base_peak_load_mw::Float64
    existing_gen_cap_mw::Float64
    is_slack::Bool

    function ExpansionBusSpec(
        id::AbstractString;
        base_peak_load_mw::Real = 0.0,
        existing_gen_cap_mw::Real = 0.0,
        is_slack::Bool = false,
    )
        base_peak_load_mw >= 0 && existing_gen_cap_mw >= 0 || throw(ArgumentError("negative load/gen on $id"))
        return new(String(id), Float64(base_peak_load_mw), Float64(existing_gen_cap_mw), is_slack)
    end
end

struct ExpansionBranchSpec
    id::String
    from_bus::String
    to_bus::String
    x_pu::Float64
    f_max_mw::Float64

    function ExpansionBranchSpec(id::AbstractString, from_bus::AbstractString, to_bus::AbstractString; x_pu::Real, f_max_mw::Real)
        abs(x_pu) > 0 && f_max_mw > 0 || throw(ArgumentError("invalid expansion branch $id"))
        return new(String(id), String(from_bus), String(to_bus), Float64(x_pu), Float64(f_max_mw))
    end
end

struct ExpansionCandidateProject
    id::String
    kind::Symbol # :line or :generation
    from_bus::String
    to_bus::String
    x_pu::Float64
    added_f_max_mw::Float64
    added_gen_cap_mw::Float64
    earliest_year::Int
    capex_musd::Float64
    annual_om_musd::Float64

    function ExpansionCandidateProject(
        id::AbstractString;
        kind::Symbol,
        from_bus::AbstractString,
        to_bus::AbstractString = from_bus,
        x_pu::Real = 0.1,
        added_f_max_mw::Real = 0.0,
        added_gen_cap_mw::Real = 0.0,
        earliest_year::Integer = 1,
        capex_musd::Real,
        annual_om_musd::Real = 0.0,
    )
        kind in (:line, :generation) || throw(ArgumentError("project kind must be :line or :generation"))
        earliest_year >= 1 && capex_musd >= 0 && annual_om_musd >= 0 || throw(ArgumentError("invalid candidate project $id"))
        return new(
            String(id), kind, String(from_bus), String(to_bus), Float64(x_pu),
            Float64(added_f_max_mw), Float64(added_gen_cap_mw),
            Int(earliest_year), Float64(capex_musd), Float64(annual_om_musd),
        )
    end
end

struct ExpansionPlanningCase
    name::String
    horizon_years::Int
    annual_load_growth_rate::Float64
    reserve_margin_req_pct::Float64
    discount_rate::Float64
    buses::Vector{ExpansionBusSpec}
    branches::Vector{ExpansionBranchSpec}
    candidates::Vector{ExpansionCandidateProject}

    function ExpansionPlanningCase(;
        name::AbstractString = "expansion_plan",
        horizon_years::Integer = 5,
        annual_load_growth_rate::Real = 0.04,
        reserve_margin_req_pct::Real = 15.0,
        discount_rate::Real = 0.07,
        buses::AbstractVector{ExpansionBusSpec},
        branches::AbstractVector{ExpansionBranchSpec},
        candidates::AbstractVector{ExpansionCandidateProject},
    )
        horizon_years >= 1 && !isempty(buses) && count(b -> b.is_slack, buses) >= 1 ||
            throw(ArgumentError("invalid ExpansionPlanningCase"))
        return new(
            String(name), Int(horizon_years), Float64(annual_load_growth_rate),
            Float64(reserve_margin_req_pct), Float64(discount_rate),
            ExpansionBusSpec[b for b in buses], ExpansionBranchSpec[br for br in branches],
            ExpansionCandidateProject[c for c in candidates],
        )
    end
end

struct ExpansionYearlySummary
    year::Int
    peak_load_mw::Float64
    total_gen_cap_mw::Float64
    reserve_margin_pct::Float64
    max_branch_loading_pct::Float64
    feasible::Bool
end

struct ExpansionPlanningResult
    status::Symbol # :optimal, :infeasible
    converged::Bool
    standard::StandardReference
    selected_projects::Vector{Tuple{String, Int}} # (project_id, build_year)
    npv_capex_musd::Float64
    npv_om_musd::Float64
    total_npv_musd::Float64
    yearly::Vector{ExpansionYearlySummary}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

function _execute_substation_grounding end
function _execute_capacitor_der_placement end
function _execute_expansion_planning end

function run_substation_grounding(case::GroundingGridCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_substation_grounding, :grounding_planning;
        message = "IEEE Std 80 substation grounding design requires an activated AIMORA solver backend.",
    )
    return _execute_substation_grounding(backend, case)
end

function run_capacitor_der_placement(case::CapacitorDERPlacementCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_capacitor_der_placement, :grounding_planning;
        message = "Discrete capacitor/DER placement requires an activated AIMORA solver backend.",
    )
    return _execute_capacitor_der_placement(backend, case)
end

function run_expansion_planning(case::ExpansionPlanningCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_expansion_planning, :grounding_planning;
        message = "Multi-year expansion planning requires an activated AIMORA solver backend.",
    )
    return _execute_expansion_planning(backend, case)
end

end # module GroundingPlanningStudy
