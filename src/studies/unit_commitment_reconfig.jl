module UnitCommitmentReconfigStudy

using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty: StandardReference

export UC_RECONFIG_CONTRACT_VERSION,
       UC_MARKET_STANDARD_ID,
       FEEDER_RECONFIG_STANDARD_ID,
       ThermalUnitSpec,
       StorageUnitSpec,
       UCNBranchSpec,
       UnitCommitmentCase,
       UnitCommitmentSettings,
       UnitCommitmentResult,
       FeederBusSpec,
       FeederSwitchBranchSpec,
       FeederReconfigCase,
       FeederReconfigResult,
       ServiceRestorationCase,
       ServiceRestorationResult,
       run_unit_commitment,
       run_economic_dispatch,
       run_feeder_reconfiguration,
       run_service_restoration

const UC_RECONFIG_CONTRACT_VERSION = v"1.0.0"
const UC_MARKET_STANDARD_ID = "AIMORA-UC-MARKET-ED-v1"
const FEEDER_RECONFIG_STANDARD_ID = "AIMORA-FEEDER-RECONFIG-RESTORATION-v1"

"""
    ThermalUnitSpec

Dispatchable thermal generating unit with quadratic fuel cost, emissions intensity,
startup/shutdown costs, ramp limits, and minimum up/down time chronology.
"""
struct ThermalUnitSpec
    id::String
    bus_id::String
    p_min_mw::Float64
    p_max_mw::Float64
    c0_fixed::Float64
    c1_per_mw::Float64
    c2_per_mw2::Float64
    startup_cost::Float64
    shutdown_cost::Float64
    ramp_up_mw_h::Float64
    ramp_down_mw_h::Float64
    min_up_hours::Int
    min_down_hours::Int
    emission_t_per_mwh::Float64
    initial_on::Bool
    initial_hours_in_state::Int
    initial_p_mw::Float64

    function ThermalUnitSpec(
        id::AbstractString;
        bus_id::AbstractString = "B1",
        p_min_mw::Real = 0.0,
        p_max_mw::Real,
        c0_fixed::Real = 0.0,
        c1_per_mw::Real,
        c2_per_mw2::Real = 0.0,
        startup_cost::Real = 0.0,
        shutdown_cost::Real = 0.0,
        ramp_up_mw_h::Real = Inf,
        ramp_down_mw_h::Real = Inf,
        min_up_hours::Integer = 1,
        min_down_hours::Integer = 1,
        emission_t_per_mwh::Real = 0.0,
        initial_on::Bool = false,
        initial_hours_in_state::Integer = 1,
        initial_p_mw::Real = 0.0,
    )
        isempty(strip(id)) && throw(ArgumentError("thermal unit id must be non-empty"))
        p_min_mw >= 0 && p_max_mw >= p_min_mw || throw(ArgumentError("invalid p_min/p_max on $id"))
        c2_per_mw2 >= 0 && startup_cost >= 0 && shutdown_cost >= 0 || throw(ArgumentError("negative cost parameter on $id"))
        ramp_up_mw_h > 0 && ramp_down_mw_h > 0 || throw(ArgumentError("ramp rates must be positive on $id"))
        min_up_hours >= 1 && min_down_hours >= 1 && initial_hours_in_state >= 1 || throw(ArgumentError("minimum up/down and initial hours must be >= 1 on $id"))
        emission_t_per_mwh >= 0 || throw(ArgumentError("emission intensity must be non-negative on $id"))
        return new(
            String(id), String(bus_id), Float64(p_min_mw), Float64(p_max_mw),
            Float64(c0_fixed), Float64(c1_per_mw), Float64(c2_per_mw2),
            Float64(startup_cost), Float64(shutdown_cost),
            Float64(ramp_up_mw_h), Float64(ramp_down_mw_h),
            Int(min_up_hours), Int(min_down_hours),
            Float64(emission_t_per_mwh), initial_on, Int(initial_hours_in_state), Float64(initial_p_mw),
        )
    end
end

"""
    StorageUnitSpec

Energy-limited storage plant (BESS / pumped hydro) with charge/discharge efficiency
and state-of-charge chronology across the scheduling horizon.
"""
struct StorageUnitSpec
    id::String
    bus_id::String
    p_charge_max_mw::Float64
    p_discharge_max_mw::Float64
    e_min_mwh::Float64
    e_max_mwh::Float64
    e_init_mwh::Float64
    e_final_min_mwh::Float64
    eta_charge::Float64
    eta_discharge::Float64

    function StorageUnitSpec(
        id::AbstractString;
        bus_id::AbstractString = "B1",
        p_charge_max_mw::Real,
        p_discharge_max_mw::Real,
        e_min_mwh::Real = 0.0,
        e_max_mwh::Real,
        e_init_mwh::Real,
        e_final_min_mwh::Real = 0.0,
        eta_charge::Real = 0.95,
        eta_discharge::Real = 0.95,
    )
        isempty(strip(id)) && throw(ArgumentError("storage unit id must be non-empty"))
        p_charge_max_mw >= 0 && p_discharge_max_mw >= 0 || throw(ArgumentError("negative power limit on $id"))
        e_min_mwh >= 0 && e_max_mwh >= e_min_mwh && e_min_mwh <= e_init_mwh <= e_max_mwh || throw(ArgumentError("invalid energy bounds on $id"))
        e_min_mwh <= e_final_min_mwh <= e_max_mwh || throw(ArgumentError("invalid e_final_min_mwh on $id"))
        0 < eta_charge <= 1.0 && 0 < eta_discharge <= 1.0 || throw(ArgumentError("efficiencies must lie in (0, 1] on $id"))
        return new(
            String(id), String(bus_id),
            Float64(p_charge_max_mw), Float64(p_discharge_max_mw),
            Float64(e_min_mwh), Float64(e_max_mwh),
            Float64(e_init_mwh), Float64(e_final_min_mwh),
            Float64(eta_charge), Float64(eta_discharge),
        )
    end
end

"""
    UCNBranchSpec

DC transmission branch for PTDF-based network-constrained unit commitment and dispatch.
"""
struct UCNBranchSpec
    id::String
    from_bus::String
    to_bus::String
    x_pu::Float64
    f_max_mw::Float64

    function UCNBranchSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        x_pu::Real,
        f_max_mw::Real = Inf,
    )
        isempty(strip(id)) && throw(ArgumentError("branch id must be non-empty"))
        abs(x_pu) > 0 && (f_max_mw > 0 || isinf(f_max_mw)) || throw(ArgumentError("invalid branch reactance or thermal limit on $id"))
        return new(String(id), String(from_bus), String(to_bus), Float64(x_pu), Float64(f_max_mw))
    end
end

struct UnitCommitmentCase
    name::String
    horizon_hours::Int
    dt_hours::Float64
    demand_mw::Vector{Float64}
    spinning_reserve_mw::Vector{Float64}
    carbon_price_per_t::Float64
    thermal_units::Vector{ThermalUnitSpec}
    storage_units::Vector{StorageUnitSpec}
    bus_ids::Vector{String}
    bus_load_shares::Dict{String, Float64}
    branches::Vector{UCNBranchSpec}
    slack_bus::String

    function UnitCommitmentCase(;
        name::AbstractString = "unit_commitment",
        dt_hours::Real = 1.0,
        demand_mw::AbstractVector{<:Real},
        spinning_reserve_mw::AbstractVector{<:Real} = zeros(Float64, length(demand_mw)),
        carbon_price_per_t::Real = 0.0,
        thermal_units::AbstractVector{ThermalUnitSpec},
        storage_units::AbstractVector{StorageUnitSpec} = StorageUnitSpec[],
        bus_ids::AbstractVector{<:AbstractString} = String["B1"],
        bus_load_shares::AbstractDict{<:AbstractString, <:Real} = Dict{String, Float64}(),
        branches::AbstractVector{UCNBranchSpec} = UCNBranchSpec[],
        slack_bus::AbstractString = first(bus_ids),
    )
        T = length(demand_mw)
        T >= 1 || throw(ArgumentError("demand_mw must be non-empty"))
        length(spinning_reserve_mw) == T || throw(ArgumentError("spinning_reserve_mw length must equal demand_mw length"))
        dt_hours > 0 || throw(ArgumentError("dt_hours must be positive"))
        isempty(thermal_units) && throw(ArgumentError("at least one thermal unit is required"))
        carbon_price_per_t >= 0 || throw(ArgumentError("carbon_price_per_t must be non-negative"))
        all(d -> d >= 0, demand_mw) || throw(ArgumentError("demand_mw must be non-negative"))
        all(r -> r >= 0, spinning_reserve_mw) || throw(ArgumentError("spinning_reserve_mw must be non-negative"))
        b_list = String[String(b) for b in bus_ids]
        shares = Dict{String, Float64}()
        if isempty(bus_load_shares)
            shares[String(slack_bus)] = 1.0
        else
            for (k, v) in bus_load_shares
                shares[String(k)] = Float64(v)
            end
        end
        return new(
            String(name), T, Float64(dt_hours),
            Float64[Float64(x) for x in demand_mw],
            Float64[Float64(x) for x in spinning_reserve_mw],
            Float64(carbon_price_per_t),
            ThermalUnitSpec[u for u in thermal_units],
            StorageUnitSpec[s for s in storage_units],
            b_list, shares, UCNBranchSpec[br for br in branches], String(slack_bus),
        )
    end
end

struct UnitCommitmentSettings
    max_lr_iterations::Int
    optimality_tol_pct::Float64
    enforce_network::Bool
    ed_tol::Float64

    function UnitCommitmentSettings(;
        max_lr_iterations::Integer = 250,
        optimality_tol_pct::Real = 0.5,
        enforce_network::Bool = true,
        ed_tol::Real = 1e-7,
    )
        max_lr_iterations >= 1 && optimality_tol_pct >= 0 && ed_tol > 0 ||
            throw(ArgumentError("invalid UnitCommitmentSettings"))
        return new(Int(max_lr_iterations), Float64(optimality_tol_pct), enforce_network, Float64(ed_tol))
    end
end

struct UnitCommitmentResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    total_cost::Float64
    fuel_cost::Float64
    startup_shutdown_cost::Float64
    emission_cost::Float64
    total_emissions_t::Float64
    dual_lower_bound::Float64
    optimality_gap_pct::Float64
    commitment::Matrix{Bool}
    dispatch_mw::Matrix{Float64}
    storage_charge_mw::Matrix{Float64}
    storage_discharge_mw::Matrix{Float64}
    storage_soc_mwh::Matrix{Float64}
    system_marginal_price::Vector{Float64}
    branch_flows_mw::Matrix{Float64}
    max_power_balance_err_mw::Float64
    reserve_margin_mw::Vector{Float64}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

"""
    FeederBusSpec

Distribution feeder bus with constant-power load, restoration priority weight,
and optional substation voltage-source root flag.
"""
struct FeederBusSpec
    id::String
    p_load_kw::Float64
    q_load_kvar::Float64
    priority_weight::Float64
    is_source::Bool
    v_source_pu::Float64

    function FeederBusSpec(
        id::AbstractString;
        p_load_kw::Real = 0.0,
        q_load_kvar::Real = 0.0,
        priority_weight::Real = 1.0,
        is_source::Bool = false,
        v_source_pu::Real = 1.0,
    )
        isempty(strip(id)) && throw(ArgumentError("feeder bus id must be non-empty"))
        priority_weight > 0 && v_source_pu > 0 || throw(ArgumentError("invalid priority_weight or v_source_pu on $id"))
        return new(String(id), Float64(p_load_kw), Float64(q_load_kvar), Float64(priority_weight), is_source, Float64(v_source_pu))
    end
end

"""
    FeederSwitchBranchSpec

Distribution line/cable section with series impedance (`r_ohm`, `x_ohm`), ampacity rating,
initial switch state (closed sectionalizing vs open tie), and lock flag.
"""
struct FeederSwitchBranchSpec
    id::String
    from_bus::String
    to_bus::String
    r_ohm::Float64
    x_ohm::Float64
    i_max_a::Float64
    initially_closed::Bool
    switchable::Bool
    locked::Bool

    function FeederSwitchBranchSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r_ohm::Real,
        x_ohm::Real,
        i_max_a::Real = 400.0,
        initially_closed::Bool = true,
        switchable::Bool = true,
        locked::Bool = false,
    )
        isempty(strip(id)) && throw(ArgumentError("branch id must be non-empty"))
        r_ohm >= 0 && x_ohm >= 0 && (r_ohm > 0 || x_ohm > 0) && i_max_a > 0 ||
            throw(ArgumentError("invalid impedance or ampacity on $id"))
        return new(
            String(id), String(from_bus), String(to_bus),
            Float64(r_ohm), Float64(x_ohm), Float64(i_max_a),
            initially_closed, switchable, locked,
        )
    end
end

struct FeederReconfigCase
    name::String
    v_base_kv::Float64
    buses::Vector{FeederBusSpec}
    branches::Vector{FeederSwitchBranchSpec}
    v_min_pu::Float64
    v_max_pu::Float64
    max_loading_pct::Float64
    max_switch_operations::Int

    function FeederReconfigCase(;
        name::AbstractString = "feeder_reconfig",
        v_base_kv::Real = 12.66,
        buses::AbstractVector{FeederBusSpec},
        branches::AbstractVector{FeederSwitchBranchSpec},
        v_min_pu::Real = 0.90,
        v_max_pu::Real = 1.05,
        max_loading_pct::Real = 100.0,
        max_switch_operations::Integer = 20,
    )
        isempty(buses) && throw(ArgumentError("at least one bus is required"))
        count(b -> b.is_source, buses) >= 1 || throw(ArgumentError("at least one substation source bus is required"))
        v_base_kv > 0 && 0 < v_min_pu < v_max_pu && max_loading_pct > 0 && max_switch_operations >= 0 ||
            throw(ArgumentError("invalid FeederReconfigCase bounds"))
        return new(
            String(name), Float64(v_base_kv),
            FeederBusSpec[b for b in buses],
            FeederSwitchBranchSpec[br for br in branches],
            Float64(v_min_pu), Float64(v_max_pu),
            Float64(max_loading_pct), Int(max_switch_operations),
        )
    end
end

struct FeederReconfigResult
    status::Symbol
    converged::Bool
    radial::Bool
    standard::StandardReference
    base_loss_kw::Float64
    optimized_loss_kw::Float64
    loss_reduction_pct::Float64
    base_v_min_pu::Float64
    optimized_v_min_pu::Float64
    max_loading_pct::Float64
    open_switches::Vector{String}
    closed_switches::Vector{String}
    switch_operations::Vector{Tuple{String, Symbol}}
    n_operations::Int
    bus_voltages_pu::Dict{String, Float64}
    branch_currents_a::Dict{String, Float64}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

struct ServiceRestorationCase
    name::String
    feeder::FeederReconfigCase
    faulted_branch_id::String
    max_crew_operations::Int

    function ServiceRestorationCase(;
        name::AbstractString = "service_restoration",
        feeder::FeederReconfigCase,
        faulted_branch_id::AbstractString,
        max_crew_operations::Integer = 10,
    )
        any(br -> br.id == faulted_branch_id, feeder.branches) ||
            throw(ArgumentError("faulted_branch_id $faulted_branch_id not found in feeder"))
        max_crew_operations >= 1 || throw(ArgumentError("max_crew_operations must be >= 1"))
        return new(String(name), feeder, String(faulted_branch_id), Int(max_crew_operations))
    end
end

struct ServiceRestorationResult
    status::Symbol
    converged::Bool
    radial::Bool
    standard::StandardReference
    faulted_branch_id::String
    isolated_switches::Vector{String}
    closed_tie_switches::Vector{String}
    switching_sequence::Vector{Tuple{String, Symbol}}
    total_load_kw::Float64
    restored_load_kw::Float64
    unserved_load_kw::Float64
    weighted_restoration_pct::Float64
    restored_buses::Vector{String}
    unserved_buses::Vector{String}
    v_min_pu::Float64
    max_loading_pct::Float64
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

function _execute_unit_commitment end
function _execute_economic_dispatch end
function _execute_feeder_reconfiguration end
function _execute_service_restoration end

function run_unit_commitment(
    case::UnitCommitmentCase;
    settings::UnitCommitmentSettings = UnitCommitmentSettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_unit_commitment, :unit_commitment_reconfig;
        message = "Unit commitment requires an activated AIMORA solver backend.",
    )
    return _execute_unit_commitment(backend, case, settings)
end

function run_economic_dispatch(
    case::UnitCommitmentCase,
    commitment::AbstractMatrix{Bool};
    settings::UnitCommitmentSettings = UnitCommitmentSettings(),
    backend = active_solver_backend(),
)
    size(commitment) == (length(case.thermal_units), case.horizon_hours) ||
        throw(ArgumentError("commitment matrix size must be (n_thermal, horizon_hours)"))
    backend === nothing && return _solver_unavailable_result(
        :run_economic_dispatch, :unit_commitment_reconfig;
        message = "Multi-period economic dispatch requires an activated AIMORA solver backend.",
    )
    return _execute_economic_dispatch(backend, case, Matrix{Bool}(commitment), settings)
end

function run_feeder_reconfiguration(
    case::FeederReconfigCase;
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_feeder_reconfiguration, :unit_commitment_reconfig;
        message = "Feeder reconfiguration requires an activated AIMORA solver backend.",
    )
    return _execute_feeder_reconfiguration(backend, case)
end

function run_service_restoration(
    case::ServiceRestorationCase;
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_service_restoration, :unit_commitment_reconfig;
        message = "Service restoration requires an activated AIMORA solver backend.",
    )
    return _execute_service_restoration(backend, case)
end

end # module UnitCommitmentReconfigStudy
