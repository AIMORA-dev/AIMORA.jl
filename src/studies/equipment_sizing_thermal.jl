module EquipmentSizingThermalStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty
using ..ProtectionCoordinationStudy

export EQUIPMENT_SIZING_CONTRACT_VERSION,
       CABLE_SIZING_STANDARD_ID,
       TRANSFORMER_THERMAL_STANDARD_ID,
       CableCandidateSpec,
       CableSizingCase,
       CableCandidateEvaluation,
       CableSizingResult,
       TransformerThermalSpec,
       TransformerLoadCycleCase,
       ThermalStateResult,
       TransformerSizingCase,
       TransformerSizingEvaluation,
       TransformerSizingResult,
       cable_sizing_signature,
       transformer_thermal_signature,
       validate_cable_sizing_result,
       validate_thermal_state_result,
       run_cable_sizing,
       run_transformer_thermal,
       run_transformer_sizing

const EQUIPMENT_SIZING_CONTRACT_VERSION = v"0.1.0"
const CABLE_SIZING_STANDARD_ID = "IEC 60287-1-1:2023 & IEC 60949:1988 Cable Ampacity and Multi-Constraint Sizing Contract v1"
const TRANSFORMER_THERMAL_STANDARD_ID = "IEEE Std C57.91-2011 Clause 7 & IEEE C57.110 Transformer Thermal and Loss-of-Life Contract v1"

# =============================================================================
# 1. Cable Ampacity & Multi-Constraint Sizing Contract (REQ-SIZING-001, REQ-CABLE-SIZING-001)
# =============================================================================

struct CableCandidateSpec
    id::String
    area_mm2::Float64
    material::Symbol           # :copper or :aluminum
    insulation::Symbol         # :xlpe (90 C / 250 C SC) or :pvc (70 C / 160 C SC)
    r_dc_20_ohm_per_km::Float64
    x_ohm_per_km::Float64
    skin_proximity_factor::Float64   # y_s + y_p
    dielectric_loss_w_per_m::Float64 # W_d
    n_conductors::Int                # 1 or 3
    t1_k_m_per_w::Float64            # Insulation thermal resistance
    t2_k_m_per_w::Float64            # Bedding thermal resistance
    t3_k_m_per_w::Float64            # Outer serving thermal resistance
    t4_k_m_per_w::Float64            # External soil/air thermal resistance
    lambda1_sheath::Float64          # Sheath loss factor
    lambda2_armour::Float64          # Armour loss factor
    cost_per_km::Float64             # Installed capital cost per km per run

    function CableCandidateSpec(
        id::AbstractString;
        area_mm2::Real,
        material::Symbol = :copper,
        insulation::Symbol = :xlpe,
        r_dc_20_ohm_per_km::Real,
        x_ohm_per_km::Real = 0.08,
        skin_proximity_factor::Real = 0.02,
        dielectric_loss_w_per_m::Real = 0.0,
        n_conductors::Integer = 3,
        t1_k_m_per_w::Real = 0.45,
        t2_k_m_per_w::Real = 0.08,
        t3_k_m_per_w::Real = 0.10,
        t4_k_m_per_w::Real = 1.20,
        lambda1_sheath::Real = 0.05,
        lambda2_armour::Real = 0.0,
        cost_per_km::Real = 50000.0,
    )
        isempty(strip(id)) && throw(ArgumentError("cable candidate id must be non-empty"))
        area_mm2 > 0 && r_dc_20_ohm_per_km > 0 && x_ohm_per_km >= 0 ||
            throw(ArgumentError("invalid cable area or impedance"))
        material in (:copper, :aluminum) || throw(ArgumentError("material must be :copper or :aluminum"))
        insulation in (:xlpe, :pvc) || throw(ArgumentError("insulation must be :xlpe or :pvc"))
        n_conductors in (1, 3) || throw(ArgumentError("n_conductors must be 1 or 3"))
        t1_k_m_per_w >= 0 && t2_k_m_per_w >= 0 && t3_k_m_per_w >= 0 && t4_k_m_per_w > 0 ||
            throw(ArgumentError("invalid thermal resistances"))
        return new(
            String(id), Float64(area_mm2), material, insulation,
            Float64(r_dc_20_ohm_per_km), Float64(x_ohm_per_km),
            Float64(skin_proximity_factor), Float64(dielectric_loss_w_per_m),
            Int(n_conductors), Float64(t1_k_m_per_w), Float64(t2_k_m_per_w),
            Float64(t3_k_m_per_w), Float64(t4_k_m_per_w),
            Float64(lambda1_sheath), Float64(lambda2_armour), Float64(cost_per_km),
        )
    end
end

struct CableSizingCase
    name::String
    voltage_ll_kv::Float64
    load_current_a::Float64
    power_factor::Float64
    length_km::Float64
    ambient_temp_c::Float64
    grouping_derating_factor::Float64
    max_voltage_drop_pct::Float64
    fault_current_ka::Float64
    fault_clearing_time_s::Float64
    max_parallel_runs::Int
    loss_load_factor::Float64
    energy_cost_per_kwh::Float64
    evaluation_years::Float64
    discount_rate::Float64
    catalogue::Vector{CableCandidateSpec}
    upstream_fault_signature::String
    upstream_clearing_signature::String

    function CableSizingCase(;
        name::AbstractString = "cable_sizing_case",
        voltage_ll_kv::Real = 11.0,
        load_current_a::Real = 250.0,
        power_factor::Real = 0.90,
        length_km::Real = 0.50,
        ambient_temp_c::Real = 20.0,
        grouping_derating_factor::Real = 1.0,
        max_voltage_drop_pct::Real = 3.0,
        fault_current_ka::Real = 10.0,
        fault_clearing_time_s::Real = 0.50,
        max_parallel_runs::Integer = 2,
        loss_load_factor::Real = 0.45,
        energy_cost_per_kwh::Real = 0.12,
        evaluation_years::Real = 20.0,
        discount_rate::Real = 0.05,
        catalogue::AbstractVector{CableCandidateSpec},
        fault_duty_result::Union{Nothing, FaultDutyResult} = nothing,
        fault_bus_id::AbstractString = "",
        clearing_result::Union{Nothing, ProtectionClearingResult} = nothing,
        protecting_device_id::Union{Nothing, AbstractString} = nothing,
    )
        voltage_ll_kv > 0 && load_current_a > 0 && length_km > 0 ||
            throw(ArgumentError("voltage_ll_kv, load_current_a, and length_km must be positive"))
        0.0 < power_factor <= 1.0 || throw(ArgumentError("power_factor must be in (0, 1]"))
        0.0 < grouping_derating_factor <= 1.0 || throw(ArgumentError("grouping_derating_factor must be in (0, 1]"))
        max_voltage_drop_pct > 0 && max_parallel_runs >= 1 ||
            throw(ArgumentError("invalid max_voltage_drop_pct or max_parallel_runs"))
        isempty(catalogue) && throw(ArgumentError("cable catalogue must be non-empty"))

        ik_ka = Float64(fault_current_ka)
        tc_s = Float64(fault_clearing_time_s)
        f_sig = ""
        c_sig = ""
        if fault_duty_result !== nothing
            f_sig = fault_duty_result.input_signature
            if !isempty(fault_bus_id)
                bd = fault_duty_for_bus(fault_duty_result, fault_bus_id)
                ik_ka = max(bd.ik_double_prime_ka, bd.ith_ka)
            elseif !isempty(fault_duty_result.bus_duties)
                ik_ka = maximum(max(b.ik_double_prime_ka, b.ith_ka) for b in fault_duty_result.bus_duties)
            end
        end
        if clearing_result !== nothing
            c_sig = clearing_result.input_signature
            if !isempty(fault_bus_id)
                rec = clearing_time_for_bus(
                    clearing_result, fault_bus_id;
                    device_id = protecting_device_id === nothing ? nothing : String(protecting_device_id),
                    regime = :max_fault,
                )
                if isfinite(rec.clear_time_max_s) && rec.clear_time_max_s > 0
                    tc_s = rec.clear_time_max_s
                end
            elseif !isempty(clearing_result.clearing_records)
                t_cand = clearing_result.clearing_records[1].clear_time_max_s
                if isfinite(t_cand) && t_cand > 0
                    tc_s = t_cand
                end
            end
        end
        ik_ka >= 0 && tc_s > 0 || throw(ArgumentError("fault_current_ka >= 0 and fault_clearing_time_s > 0 required"))

        return new(
            String(name), Float64(voltage_ll_kv), Float64(load_current_a), Float64(power_factor),
            Float64(length_km), Float64(ambient_temp_c), Float64(grouping_derating_factor),
            Float64(max_voltage_drop_pct), ik_ka, tc_s, Int(max_parallel_runs),
            Float64(loss_load_factor), Float64(energy_cost_per_kwh),
            Float64(evaluation_years), Float64(discount_rate),
            CableCandidateSpec[c for c in catalogue], f_sig, c_sig,
        )
    end
end

struct CableCandidateEvaluation
    candidate_id::String
    area_mm2::Float64
    parallel_runs::Int
    iec60287_base_ampacity_a::Float64
    derated_total_ampacity_a::Float64
    ampacity_margin_pct::Float64
    voltage_drop_pct::Float64
    voltage_drop_margin_pct::Float64
    sc_withstand_ka::Float64
    sc_margin_pct::Float64
    annual_loss_mwh::Float64
    lifecycle_cost::Float64
    feasible::Bool
    binding_failure_reasons::Vector{Symbol}
end

struct CableSizingResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    selected_min_area::Union{Nothing, CableCandidateEvaluation}
    selected_min_lifecycle_cost::Union{Nothing, CableCandidateEvaluation}
    evaluations::Vector{CableCandidateEvaluation}
    upstream_fault_signature::String
    upstream_clearing_signature::String
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# 2. Transformer Thermal & Sizing Contract (REQ-TRANSFORMER-SIZING-001, REQ-TRANSFORMER-THERMAL-001)
# =============================================================================

struct TransformerThermalSpec
    id::String
    rated_mva::Float64
    cooling_mode::Symbol         # :onan, :onaf, :ofaf, :odaf
    loss_ratio_r::Float64        # Ratio of load loss at rated load to no-load loss
    delta_theta_to_rated_c::Float64 # Top-oil rise over ambient at rated load (K)
    delta_theta_h_rated_c::Float64  # Winding hot-spot rise over top-oil at rated load (K)
    tau_to_hr::Float64           # Oil thermal time constant (hr)
    tau_w_hr::Float64            # Winding hot-spot thermal time constant (hr)
    exponent_n::Float64          # Oil exponent (0.8 ONAN, 0.9 ONAF, 1.0 OFAF/ODAF)
    exponent_m::Float64          # Winding exponent (0.8 ONAN/ONAF/OFAF, 1.0 ODAF)
    eddy_loss_pu_p_ec_r::Float64 # Rated winding eddy-current loss fraction (IEEE C57.110)
    rated_hotspot_ref_c::Float64 # Reference hot-spot for F_AA=1.0 (110 C thermally upgraded, 95 C non-upgraded)
    normal_life_hr::Float64      # Normal insulation life (180,000 hr per IEEE C57.91)
    max_hotspot_c::Float64       # Permissible peak hot-spot temperature (C)
    max_top_oil_c::Float64       # Permissible peak top-oil temperature (C)
    max_load_pu::Float64         # Permissible peak per-unit loading
    capital_cost::Float64

    function TransformerThermalSpec(
        id::AbstractString;
        rated_mva::Real = 25.0,
        cooling_mode::Symbol = :onan,
        loss_ratio_r::Real = 5.0,
        delta_theta_to_rated_c::Real = 55.0,
        delta_theta_h_rated_c::Real = 25.0,
        tau_to_hr::Real = 3.0,
        tau_w_hr::Real = 0.10,
        exponent_n::Real = cooling_mode == :onan ? 0.8 : cooling_mode == :onaf ? 0.9 : 1.0,
        exponent_m::Real = cooling_mode == :odaf ? 1.0 : 0.8,
        eddy_loss_pu_p_ec_r::Real = 0.15,
        rated_hotspot_ref_c::Real = 110.0,
        normal_life_hr::Real = 180000.0,
        max_hotspot_c::Real = 140.0,
        max_top_oil_c::Real = 110.0,
        max_load_pu::Real = 1.50,
        capital_cost::Real = 500000.0,
    )
        isempty(strip(id)) && throw(ArgumentError("transformer id must be non-empty"))
        rated_mva > 0 && loss_ratio_r > 0 && tau_to_hr > 0 && tau_w_hr > 0 ||
            throw(ArgumentError("invalid transformer rating or thermal time constants"))
        cooling_mode in (:onan, :onaf, :ofaf, :odaf) ||
            throw(ArgumentError("cooling_mode must be :onan, :onaf, :ofaf, or :odaf"))
        return new(
            String(id), Float64(rated_mva), cooling_mode, Float64(loss_ratio_r),
            Float64(delta_theta_to_rated_c), Float64(delta_theta_h_rated_c),
            Float64(tau_to_hr), Float64(tau_w_hr),
            Float64(exponent_n), Float64(exponent_m), Float64(eddy_loss_pu_p_ec_r),
            Float64(rated_hotspot_ref_c), Float64(normal_life_hr),
            Float64(max_hotspot_c), Float64(max_top_oil_c), Float64(max_load_pu),
            Float64(capital_cost),
        )
    end
end

struct TransformerLoadCycleCase
    name::String
    transformer::TransformerThermalSpec
    dt_hr::Float64
    load_mva_profile::Vector{Float64}
    ambient_temp_c_profile::Vector{Float64}
    harmonic_k_factor::Float64
    initial_delta_to_c::Union{Nothing, Float64}
    initial_delta_h_c::Union{Nothing, Float64}

    function TransformerLoadCycleCase(;
        name::AbstractString = "transformer_thermal_cycle",
        transformer::TransformerThermalSpec,
        dt_hr::Real = 1.0,
        load_mva_profile::AbstractVector{<:Real},
        ambient_temp_c_profile::AbstractVector{<:Real},
        harmonic_k_factor::Real = 1.0,
        initial_delta_to_c::Union{Nothing, Real} = nothing,
        initial_delta_h_c::Union{Nothing, Real} = nothing,
    )
        dt_hr > 0 || throw(ArgumentError("dt_hr must be > 0"))
        n = length(load_mva_profile)
        n >= 1 && length(ambient_temp_c_profile) == n ||
            throw(ArgumentError("load_mva_profile and ambient_temp_c_profile must have equal positive length"))
        harmonic_k_factor >= 1.0 || throw(ArgumentError("harmonic_k_factor must be >= 1.0"))
        return new(
            String(name), transformer, Float64(dt_hr),
            Float64[Float64(x) for x in load_mva_profile],
            Float64[Float64(x) for x in ambient_temp_c_profile],
            Float64(harmonic_k_factor),
            initial_delta_to_c === nothing ? nothing : Float64(initial_delta_to_c),
            initial_delta_h_c === nothing ? nothing : Float64(initial_delta_h_c),
        )
    end
end

"""
    ThermalStateResult

Canonical reusable thermal and insulation-aging result (IEEE Std C57.91-2011 Clause 7)
for transformer sizing, QSTS asset health, and lifecycle engineering reports.
"""
struct ThermalStateResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    asset_id::String
    times_hr::Vector{Float64}
    load_pu::Vector{Float64}
    top_oil_temp_c::Vector{Float64}
    hot_spot_temp_c::Vector{Float64}
    aging_factor_faa::Vector{Float64}
    peak_top_oil_c::Float64
    peak_hot_spot_c::Float64
    peak_load_pu::Float64
    equivalent_aging_factor_feqa::Float64
    loss_of_life_pct::Float64
    within_thermal_limits::Bool
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

struct TransformerSizingCase
    name::String
    dt_hr::Float64
    load_mva_profile::Vector{Float64}
    ambient_temp_c_profile::Vector{Float64}
    harmonic_k_factor::Float64
    max_equivalent_aging_factor::Float64
    candidates::Vector{TransformerThermalSpec}

    function TransformerSizingCase(;
        name::AbstractString = "transformer_sizing_case",
        dt_hr::Real = 1.0,
        load_mva_profile::AbstractVector{<:Real},
        ambient_temp_c_profile::AbstractVector{<:Real},
        harmonic_k_factor::Real = 1.0,
        max_equivalent_aging_factor::Real = 1.0,
        candidates::AbstractVector{TransformerThermalSpec},
    )
        isempty(candidates) && throw(ArgumentError("transformer candidates must be non-empty"))
        max_equivalent_aging_factor > 0 || throw(ArgumentError("max_equivalent_aging_factor must be > 0"))
        return new(
            String(name), Float64(dt_hr),
            Float64[Float64(x) for x in load_mva_profile],
            Float64[Float64(x) for x in ambient_temp_c_profile],
            Float64(harmonic_k_factor), Float64(max_equivalent_aging_factor),
            TransformerThermalSpec[c for c in candidates],
        )
    end
end

struct TransformerSizingEvaluation
    candidate_id::String
    rated_mva::Float64
    peak_load_pu::Float64
    peak_top_oil_c::Float64
    peak_hot_spot_c::Float64
    equivalent_aging_factor_feqa::Float64
    loss_of_life_pct::Float64
    feasible::Bool
    binding_failure_reasons::Vector{Symbol}
    thermal_result::ThermalStateResult
end

struct TransformerSizingResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    selected_candidate::Union{Nothing, TransformerSizingEvaluation}
    evaluations::Vector{TransformerSizingEvaluation}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# Validation & Signatures
# =============================================================================

function validate_cable_sizing_result(res::CableSizingResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    !isempty(res.evaluations) || throw(ArgumentError("evaluations must be non-empty"))
    return true
end

function validate_thermal_state_result(res::ThermalStateResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    all(isfinite, res.top_oil_temp_c) && all(isfinite, res.hot_spot_temp_c) && all(isfinite, res.aging_factor_faa) ||
        throw(ArgumentError("non-finite thermal trace"))
    res.equivalent_aging_factor_feqa >= 0 && res.loss_of_life_pct >= 0 ||
        throw(ArgumentError("negative aging factor or loss of life"))
    return true
end

function cable_sizing_signature(case::CableSizingCase)
    parts = String[
        "aimora-cable-sizing-v1", case.name,
        "$(case.voltage_ll_kv):$(case.load_current_a):$(case.power_factor):$(case.length_km):$(case.ambient_temp_c):$(case.grouping_derating_factor)",
        "$(case.max_voltage_drop_pct):$(case.fault_current_ka):$(case.fault_clearing_time_s):$(case.max_parallel_runs)",
        case.upstream_fault_signature, case.upstream_clearing_signature,
    ]
    for c in case.catalogue; push!(parts, repr(c)); end
    return bytes2hex(sha256(join(parts, "\n")))
end

function transformer_thermal_signature(case::TransformerLoadCycleCase)
    parts = String[
        "aimora-xfmr-thermal-v1", case.name, repr(case.transformer),
        "$(case.dt_hr):$(case.harmonic_k_factor):$(length(case.load_mva_profile))",
        repr(case.load_mva_profile), repr(case.ambient_temp_c_profile),
    ]
    return bytes2hex(sha256(join(parts, "\n")))
end

# =============================================================================
# Backend Dispatch
# =============================================================================

function _execute_cable_sizing end
function _execute_transformer_thermal end
function _execute_transformer_sizing end

function run_cable_sizing(
    case::CableSizingCase;
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_cable_sizing, :equipment_sizing_thermal;
        message = "IEC 60287 / IEC 60949 cable sizing requires an activated AIMORA solver backend.",
    )
    return _execute_cable_sizing(backend, case)
end

function run_transformer_thermal(
    case::TransformerLoadCycleCase;
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_transformer_thermal, :equipment_sizing_thermal;
        message = "IEEE C57.91 transformer thermal analysis requires an activated AIMORA solver backend.",
    )
    return _execute_transformer_thermal(backend, case)
end

function run_transformer_sizing(
    case::TransformerSizingCase;
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_transformer_sizing, :equipment_sizing_thermal;
        message = "IEEE C57.91 transformer sizing requires an activated AIMORA solver backend.",
    )
    return _execute_transformer_sizing(backend, case)
end

end
