module RenewableMicrogridComplianceStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty

export RENEWABLE_MICROGRID_CONTRACT_VERSION,
       PV_SOURCE_STANDARD_ID,
       BESS_PLANT_STANDARD_ID,
       MICROGRID_STANDARD_ID,
       DER_COMPLIANCE_STANDARD_ID,
       PVModuleSpec,
       PVArrayEvalCase,
       PVArrayResult,
       BESSPlantSpec,
       BESSCycleCase,
       BESSPlantResult,
       MicrogridGFMSpec,
       MicrogridGFLSpec,
       MicrogridTransitionCase,
       MicrogridTransitionResult,
       DERComplianceTraceCase,
       DERClauseResult,
       DERComplianceResult,
       run_pv_source_eval,
       run_bess_plant_cycle,
       run_microgrid_transition,
       run_der_compliance_screen

const RENEWABLE_MICROGRID_CONTRACT_VERSION = v"0.1.0"
const PV_SOURCE_STANDARD_ID = "IEC 60891 / De Soto Single- and Two-Diode PV Source Contract v1"
const BESS_PLANT_STANDARD_ID = "AIMORA 1-RC Electrochemical-Thermal & BMS BESS Plant Contract v1"
const MICROGRID_STANDARD_ID = "IEEE Std 2030.7 / GFM-GFL Microgrid Seamless Transition Contract v1"
const DER_COMPLIANCE_STANDARD_ID = "IEEE Std 1547-2018 Category II/III Ride-Through & Volt-VAR Screening Contract v1"

# =============================================================================
# 1. Single- & Two-Diode PV Source Physics (REQ-PV-SOURCE-001)
# =============================================================================

struct PVModuleSpec
    id::String
    n_cells_series::Int
    i_ph_stc_a::Float64
    i_01_stc_a::Float64
    i_02_stc_a::Float64        # 0.0 => single-diode; > 0.0 => two-diode recombination
    ideality_n1::Float64
    r_s_ohm::Float64
    r_sh_ohm::Float64
    alpha_isc_a_per_k::Float64
    eg_ev::Float64
    n_strings_parallel::Int
    n_modules_series::Int
    bypass_voltage_v::Float64  # Bypass diode forward drop (typically 0.7 V per sub-string)
    inverter_ac_limit_w::Float64
    inverter_eff::Float64

    function PVModuleSpec(
        id::AbstractString;
        n_cells_series::Integer = 60,
        i_ph_stc_a::Real = 9.45,
        i_01_stc_a::Real = 2.5e-10,
        i_02_stc_a::Real = 0.0,
        ideality_n1::Real = 1.05,
        r_s_ohm::Real = 0.25,
        r_sh_ohm::Real = 450.0,
        alpha_isc_a_per_k::Real = 0.0045,
        eg_ev::Real = 1.121,
        n_strings_parallel::Integer = 1,
        n_modules_series::Integer = 1,
        bypass_voltage_v::Real = 0.7,
        inverter_ac_limit_w::Real = Inf,
        inverter_eff::Real = 0.98,
    )
        isempty(strip(id)) && throw(ArgumentError("PV module id must be non-empty"))
        n_cells_series >= 1 && i_ph_stc_a > 0 && i_01_stc_a > 0 && i_02_stc_a >= 0 &&
            r_s_ohm >= 0 && r_sh_ohm > 0 && ideality_n1 > 0 ||
            throw(ArgumentError("invalid PV diode parameters"))
        return new(
            String(id), Int(n_cells_series), Float64(i_ph_stc_a), Float64(i_01_stc_a),
            Float64(i_02_stc_a), Float64(ideality_n1), Float64(r_s_ohm), Float64(r_sh_ohm),
            Float64(alpha_isc_a_per_k), Float64(eg_ev), Int(n_strings_parallel),
            Int(n_modules_series), Float64(bypass_voltage_v), Float64(inverter_ac_limit_w),
            Float64(inverter_eff),
        )
    end
end

struct PVArrayEvalCase
    name::String
    module_spec::PVModuleSpec
    irradiance_w_per_m2::Float64
    cell_temp_c::Float64
    shaded_modules_in_series::Int
    shaded_irradiance_w_per_m2::Float64
    n_iv_points::Int

    function PVArrayEvalCase(;
        name::AbstractString = "pv_source_eval",
        module_spec::PVModuleSpec,
        irradiance_w_per_m2::Real = 1000.0,
        cell_temp_c::Real = 25.0,
        shaded_modules_in_series::Integer = 0,
        shaded_irradiance_w_per_m2::Real = 200.0,
        n_iv_points::Integer = 121,
    )
        irradiance_w_per_m2 >= 0 && shaded_irradiance_w_per_m2 >= 0 ||
            throw(ArgumentError("irradiance must be >= 0"))
        0 <= shaded_modules_in_series <= module_spec.n_modules_series ||
            throw(ArgumentError("shaded_modules_in_series out of range"))
        return new(
            String(name), module_spec, Float64(irradiance_w_per_m2), Float64(cell_temp_c),
            Int(shaded_modules_in_series), Float64(shaded_irradiance_w_per_m2), Int(n_iv_points),
        )
    end
end

struct PVArrayResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    v_oc_v::Float64
    i_sc_a::Float64
    v_mpp_v::Float64
    i_mpp_a::Float64
    p_mpp_dc_w::Float64
    p_ac_w::Float64
    clipped_w::Float64
    fill_factor::Float64
    max_diode_residual_a::Float64
    bypass_active::Bool
    iv_v::Vector{Float64}
    iv_i::Vector{Float64}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# 2. 1-RC Electrochemical-Thermal BESS Plant (REQ-BESS-PLANT-001)
# =============================================================================

struct BESSPlantSpec
    id::String
    q_nom_ah::Float64
    v_oc_min_v::Float64
    v_oc_max_v::Float64
    r0_ohm::Float64
    r1_ohm::Float64
    c1_f::Float64
    coulombic_eff::Float64
    c_th_j_per_k::Float64
    r_th_k_per_w::Float64
    soc_min::Float64
    soc_max::Float64
    v_min_v::Float64
    v_max_v::Float64
    t_max_c::Float64
    p_max_w::Float64
    cycle_fade_per_efc::Float64   # SOH fraction loss per equivalent full cycle

    function BESSPlantSpec(
        id::AbstractString;
        q_nom_ah::Real = 2000.0,
        v_oc_min_v::Real = 720.0,
        v_oc_max_v::Real = 860.0,
        r0_ohm::Real = 0.015,
        r1_ohm::Real = 0.010,
        c1_f::Real = 6000.0,
        coulombic_eff::Real = 0.995,
        c_th_j_per_k::Real = 2.5e6,
        r_th_k_per_w::Real = 0.008,
        soc_min::Real = 0.10,
        soc_max::Real = 0.90,
        v_min_v::Real = 680.0,
        v_max_v::Real = 900.0,
        t_max_c::Real = 45.0,
        p_max_w::Real = 1.0e6,
        cycle_fade_per_efc::Real = 5.0e-5,
    )
        q_nom_ah > 0 && r0_ohm > 0 && r1_ohm > 0 && c1_f > 0 && c_th_j_per_k > 0 && r_th_k_per_w > 0 ||
            throw(ArgumentError("invalid BESS parameters"))
        0.0 <= soc_min < soc_max <= 1.0 || throw(ArgumentError("invalid SoC bounds"))
        return new(
            String(id), Float64(q_nom_ah), Float64(v_oc_min_v), Float64(v_oc_max_v),
            Float64(r0_ohm), Float64(r1_ohm), Float64(c1_f), Float64(coulombic_eff),
            Float64(c_th_j_per_k), Float64(r_th_k_per_w), Float64(soc_min), Float64(soc_max),
            Float64(v_min_v), Float64(v_max_v), Float64(t_max_c), Float64(p_max_w),
            Float64(cycle_fade_per_efc),
        )
    end
end

struct BESSCycleCase
    name::String
    bess::BESSPlantSpec
    dt_s::Float64
    p_cmd_w_profile::Vector{Float64}     # +discharge, -charge
    ambient_temp_c::Float64
    soc_init::Float64
    temp_init_c::Float64

    function BESSCycleCase(;
        name::AbstractString = "bess_cycle",
        bess::BESSPlantSpec,
        dt_s::Real = 60.0,
        p_cmd_w_profile::AbstractVector{<:Real},
        ambient_temp_c::Real = 25.0,
        soc_init::Real = 0.50,
        temp_init_c::Real = 25.0,
    )
        dt_s > 0 && !isempty(p_cmd_w_profile) || throw(ArgumentError("invalid dt_s or empty p_cmd_w_profile"))
        0.0 <= soc_init <= 1.0 || throw(ArgumentError("soc_init must be in [0, 1]"))
        return new(String(name), bess, Float64(dt_s), Float64[Float64(x) for x in p_cmd_w_profile],
                   Float64(ambient_temp_c), Float64(soc_init), Float64(temp_init_c))
    end
end

struct BESSPlantResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    times_s::Vector{Float64}
    soc::Vector{Float64}
    v_term_v::Vector{Float64}
    v_rc_v::Vector{Float64}
    i_pack_a::Vector{Float64}
    p_actual_w::Vector{Float64}
    temp_c::Vector{Float64}
    soh_end::Float64
    peak_temp_c::Float64
    bms_curtailed_steps::Int
    energy_balance_residual_j::Float64
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# 3. Microgrid Grid-Connected / Islanded / Resync Transitions (REQ-MICROGRID-001)
# =============================================================================

struct MicrogridGFMSpec
    id::String
    p_rated_mw::Float64
    q_rated_mvar::Float64
    p_set_mw::Float64
    m_p_droop::Float64       # Hz / MW or pu/pu (pu frequency drop at rated P, e.g. 0.04)
    n_q_droop::Float64       # pu voltage drop at rated Q (e.g. 0.05)
    h_virt_s::Float64        # Virtual inertia H (s) on own base
    d_virt_pu::Float64       # Virtual damping D (pu)

    function MicrogridGFMSpec(
        id::AbstractString;
        p_rated_mw::Real = 2.0,
        q_rated_mvar::Real = 1.5,
        p_set_mw::Real = 0.5,
        m_p_droop::Real = 0.04,
        n_q_droop::Real = 0.05,
        h_virt_s::Real = 3.0,
        d_virt_pu::Real = 2.0,
    )
        p_rated_mw > 0 && m_p_droop > 0 && h_virt_s > 0 || throw(ArgumentError("invalid GFM parameters"))
        return new(String(id), Float64(p_rated_mw), Float64(q_rated_mvar), Float64(p_set_mw),
                   Float64(m_p_droop), Float64(n_q_droop), Float64(h_virt_s), Float64(d_virt_pu))
    end
end

struct MicrogridGFLSpec
    id::String
    p_output_mw::Float64
    q_output_mvar::Float64

    function MicrogridGFLSpec(id::AbstractString; p_output_mw::Real = 0.5, q_output_mvar::Real = 0.0)
        return new(String(id), Float64(p_output_mw), Float64(q_output_mvar))
    end
end

struct MicrogridTransitionCase
    name::String
    f_nom_hz::Float64
    gfm_units::Vector{MicrogridGFMSpec}
    gfl_units::Vector{MicrogridGFLSpec}
    p_load_critical_mw::Float64
    p_load_sheddable_mw::Float64
    q_load_mvar::Float64
    t_island_s::Float64
    t_resync_cmd_s::Float64
    t_end_s::Float64
    dt_s::Float64
    ufls_freq_hz::Float64

    function MicrogridTransitionCase(;
        name::AbstractString = "microgrid_transition",
        f_nom_hz::Real = 60.0,
        gfm_units::AbstractVector{MicrogridGFMSpec},
        gfl_units::AbstractVector{MicrogridGFLSpec} = MicrogridGFLSpec[],
        p_load_critical_mw::Real = 2.2,
        p_load_sheddable_mw::Real = 0.8,
        q_load_mvar::Real = 0.6,
        t_island_s::Real = 0.5,
        t_resync_cmd_s::Real = 6.0,
        t_end_s::Real = 8.0,
        dt_s::Real = 0.01,
        ufls_freq_hz::Real = 58.5,
    )
        isempty(gfm_units) && throw(ArgumentError("at least one GFM unit is required for islanded operation"))
        dt_s > 0 && t_end_s > 0 || throw(ArgumentError("invalid dt_s or t_end_s"))
        return new(
            String(name), Float64(f_nom_hz), MicrogridGFMSpec[u for u in gfm_units],
            MicrogridGFLSpec[u for u in gfl_units], Float64(p_load_critical_mw),
            Float64(p_load_sheddable_mw), Float64(q_load_mvar), Float64(t_island_s),
            Float64(t_resync_cmd_s), Float64(t_end_s), Float64(dt_s), Float64(ufls_freq_hz),
        )
    end
end

struct MicrogridTransitionResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    times_s::Vector{Float64}
    mode::Vector{Symbol}
    freq_hz::Vector{Float64}
    v_pu::Vector{Float64}
    p_grid_tie_mw::Vector{Float64}
    gfm_p_mw::Matrix{Float64}
    f_nadir_hz::Float64
    f_zenith_hz::Float64
    max_rocof_hz_per_s::Float64
    ufls_triggered::Bool
    resync_succeeded::Bool
    resync_time_s::Float64
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# 4. IEEE Std 1547-2018 DER Interconnection Ride-Through & Volt-VAR Compliance
# =============================================================================

struct DERComplianceTraceCase
    name::String
    category::Symbol            # :category_ii or :category_iii
    f_nom_hz::Float64
    times_s::Vector{Float64}
    v_pu::Vector{Float64}
    f_hz::Vector{Float64}
    p_pu::Vector{Float64}
    q_pu::Vector{Float64}
    connected::Vector{Bool}
    check_volt_var_cat_b::Bool
    volt_var_tol_pu::Float64

    function DERComplianceTraceCase(;
        name::AbstractString = "ieee1547_screen",
        category::Symbol = :category_iii,
        f_nom_hz::Real = 60.0,
        times_s::AbstractVector{<:Real},
        v_pu::AbstractVector{<:Real},
        f_hz::AbstractVector{<:Real},
        p_pu::AbstractVector{<:Real},
        q_pu::AbstractVector{<:Real},
        connected::AbstractVector{Bool},
        check_volt_var_cat_b::Bool = false,
        volt_var_tol_pu::Real = 0.05,
    )
        category in (:category_ii, :category_iii) || throw(ArgumentError("category must be :category_ii or :category_iii"))
        n = length(times_s)
        n >= 2 && length(v_pu) == n && length(f_hz) == n && length(p_pu) == n && length(q_pu) == n && length(connected) == n ||
            throw(ArgumentError("all trace vectors must have equal length >= 2"))
        return new(
            String(name), category, Float64(f_nom_hz),
            Float64[Float64(x) for x in times_s], Float64[Float64(x) for x in v_pu],
            Float64[Float64(x) for x in f_hz], Float64[Float64(x) for x in p_pu],
            Float64[Float64(x) for x in q_pu], Bool[b for b in connected],
            check_volt_var_cat_b, Float64(volt_var_tol_pu),
        )
    end
end

struct DERClauseResult
    clause_id::String
    description::String
    passed::Bool
    measured_value::Float64
    limit_value::Float64
    detail::String
end

struct DERComplianceResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    category::Symbol
    all_clauses_passed::Bool
    clause_results::Vector{DERClauseResult}
    non_certification_notice::String
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

# =============================================================================
# Backend Dispatch
# =============================================================================

function _execute_pv_source_eval end
function _execute_bess_plant_cycle end
function _execute_microgrid_transition end
function _execute_der_compliance_screen end

function run_pv_source_eval(case::PVArrayEvalCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_pv_source_eval, :renewable_microgrid_compliance;
        message = "PV diode source evaluation requires an activated AIMORA solver backend.",
    )
    return _execute_pv_source_eval(backend, case)
end

function run_bess_plant_cycle(case::BESSCycleCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_bess_plant_cycle, :renewable_microgrid_compliance;
        message = "Electrochemical-thermal BESS plant simulation requires an activated AIMORA solver backend.",
    )
    return _execute_bess_plant_cycle(backend, case)
end

function run_microgrid_transition(case::MicrogridTransitionCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_microgrid_transition, :renewable_microgrid_compliance;
        message = "Microgrid transition simulation requires an activated AIMORA solver backend.",
    )
    return _execute_microgrid_transition(backend, case)
end

function run_der_compliance_screen(case::DERComplianceTraceCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_der_compliance_screen, :renewable_microgrid_compliance;
        message = "IEEE 1547-2018 DER compliance screening requires an activated AIMORA solver backend.",
    )
    return _execute_der_compliance_screen(backend, case)
end

end
