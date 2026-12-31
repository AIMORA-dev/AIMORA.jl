module ResilienceAssetTwinStudy

using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty: StandardReference

export RESILIENCE_ASSET_TWIN_CONTRACT_VERSION,
       RESILIENCE_STANDARD_ID,
       ASSET_HEALTH_STANDARD_ID,
       DIGITAL_TWIN_STANDARD_ID,
       ResilienceAssetSpec,
       ResilienceEventCase,
       ResilienceEventResult,
       DGAMeasurementSpec,
       AssetHealthCase,
       AssetHealthResult,
       TwinTelemetryFrame,
       DigitalTwinState,
       DigitalTwinStepCase,
       DigitalTwinStepResult,
       run_resilience_assessment,
       run_asset_health_prognosis,
       run_digital_twin_step

const RESILIENCE_ASSET_TWIN_CONTRACT_VERSION = v"1.0.0"
const RESILIENCE_STANDARD_ID = "AIMORA-EXTREME-RESILIENCE-v1"
const ASSET_HEALTH_STANDARD_ID = "IEC-60599-IEEE-C57.104-WEIBULL-HEALTH-v1"
const DIGITAL_TWIN_STANDARD_ID = "AIMORA-ONLINE-DIGITAL-TWIN-v1"

"""
    ResilienceAssetSpec

Network corridor or substation component with lognormal hazard fragility curve
`P_fail(I) = Phi(ln(I / fragility_median) / fragility_beta)`, served load,
criticality flag/weight, repair duration, and optional local backup generation.
"""
struct ResilienceAssetSpec
    id::String
    served_load_mw::Float64
    critical::Bool
    priority_weight::Float64
    fragility_median::Float64 # Median hazard intensity (e.g., m/s wind speed)
    fragility_beta::Float64   # Lognormal dispersion parameter > 0
    repair_hours::Float64
    backup_gen_mw::Float64
    hardened::Bool

    function ResilienceAssetSpec(
        id::AbstractString;
        served_load_mw::Real,
        critical::Bool = false,
        priority_weight::Real = (critical ? 10.0 : 1.0),
        fragility_median::Real = 42.0,
        fragility_beta::Real = 0.22,
        repair_hours::Real = 6.0,
        backup_gen_mw::Real = 0.0,
        hardened::Bool = false,
    )
        isempty(strip(id)) && throw(ArgumentError("asset id must be non-empty"))
        served_load_mw >= 0 && priority_weight > 0 && fragility_median > 0 && fragility_beta > 0 && repair_hours > 0 && backup_gen_mw >= 0 ||
            throw(ArgumentError("invalid resilience asset parameters on $id"))
        return new(
            String(id), Float64(served_load_mw), critical, Float64(priority_weight),
            Float64(fragility_median), Float64(fragility_beta), Float64(repair_hours),
            Float64(backup_gen_mw), hardened,
        )
    end
end

struct ResilienceEventCase
    name::String
    hazard_type::Symbol # :hurricane_wind, :ice_storm, :wildfire, :seismic
    hazard_intensity_profile::Vector{Float64} # Hourly hazard intensity I(t)
    dt_hours::Float64
    safe_crew_threshold::Float64
    n_repair_crews::Int
    post_hazard_recovery_hours::Int
    assets::Vector{ResilienceAssetSpec}
    n_scenarios::Int
    seed::UInt64

    function ResilienceEventCase(;
        name::AbstractString = "extreme_event",
        hazard_type::Symbol = :hurricane_wind,
        hazard_intensity_profile::AbstractVector{<:Real},
        dt_hours::Real = 1.0,
        safe_crew_threshold::Real = 20.0,
        n_repair_crews::Integer = 2,
        post_hazard_recovery_hours::Integer = 48,
        assets::AbstractVector{ResilienceAssetSpec},
        n_scenarios::Integer = 500,
        seed::Integer = UInt64(0x524553494c49454e),
    )
        !isempty(hazard_intensity_profile) && !isempty(assets) || throw(ArgumentError("hazard profile and assets required"))
        hazard_type in (:hurricane_wind, :ice_storm, :wildfire, :seismic) || throw(ArgumentError("unsupported hazard_type: $hazard_type"))
        dt_hours > 0 && n_repair_crews >= 1 && post_hazard_recovery_hours >= 1 && n_scenarios >= 1 ||
            throw(ArgumentError("invalid resilience simulation parameters"))
        return new(
            String(name), hazard_type, Float64[Float64(x) for x in hazard_intensity_profile],
            Float64(dt_hours), Float64(safe_crew_threshold), Int(n_repair_crews),
            Int(post_hazard_recovery_hours), ResilienceAssetSpec[a for a in assets],
            Int(n_scenarios), UInt64(seed),
        )
    end
end

struct ResilienceEventResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    hazard_type::Symbol
    n_scenarios::Int
    total_load_mw::Float64
    critical_load_mw::Float64
    mean_ens_mwh::Float64
    p95_ens_mwh::Float64
    cvar95_ens_mwh::Float64
    mean_min_served_pct::Float64
    mean_critical_survival_pct::Float64
    mean_recovery_hours::Float64
    mean_served_trajectory_pct::Vector{Float64}
    rng_stream_digest::String
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

"""
    DGAMeasurementSpec

Dissolved Gas Analysis (ppm) per IEC 60599 / IEEE C57.104 for oil-immersed transformers.
"""
struct DGAMeasurementSpec
    h2_ppm::Float64
    ch4_ppm::Float64
    c2h2_ppm::Float64
    c2h4_ppm::Float64
    c2h6_ppm::Float64
    co_ppm::Float64
    co2_ppm::Float64
    moisture_ppm::Float64
    furan_2fal_mg_l::Float64

    function DGAMeasurementSpec(;
        h2_ppm::Real = 10.0,
        ch4_ppm::Real = 5.0,
        c2h2_ppm::Real = 0.0,
        c2h4_ppm::Real = 5.0,
        c2h6_ppm::Real = 5.0,
        co_ppm::Real = 100.0,
        co2_ppm::Real = 1500.0,
        moisture_ppm::Real = 10.0,
        furan_2fal_mg_l::Real = 0.05,
    )
        all(x -> x >= 0, (h2_ppm, ch4_ppm, c2h2_ppm, c2h4_ppm, c2h6_ppm, co_ppm, co2_ppm, moisture_ppm, furan_2fal_mg_l)) ||
            throw(ArgumentError("DGA and oil chemistry values must be non-negative"))
        return new(
            Float64(h2_ppm), Float64(ch4_ppm), Float64(c2h2_ppm), Float64(c2h4_ppm), Float64(c2h6_ppm),
            Float64(co_ppm), Float64(co2_ppm), Float64(moisture_ppm), Float64(furan_2fal_mg_l),
        )
    end
end

struct AssetHealthCase
    asset_id::String
    asset_type::Symbol # :power_transformer, :underground_cable, :circuit_breaker
    age_years::Float64
    design_life_years::Float64
    cumulative_lol_pct::Float64 # From thermal aging history (e.g. IEEE C57.91)
    weibull_shape_beta::Float64
    weibull_scale_eta_yr::Float64
    dga::DGAMeasurementSpec
    load_factor_pu::Float64

    function AssetHealthCase(;
        asset_id::AbstractString = "TX_MAIN_1",
        asset_type::Symbol = :power_transformer,
        age_years::Real,
        design_life_years::Real = 40.0,
        cumulative_lol_pct::Real = 0.0,
        weibull_shape_beta::Real = 3.2,
        weibull_scale_eta_yr::Real = 45.0,
        dga::DGAMeasurementSpec = DGAMeasurementSpec(),
        load_factor_pu::Real = 0.75,
    )
        isempty(strip(asset_id)) && throw(ArgumentError("asset_id must be non-empty"))
        asset_type in (:power_transformer, :underground_cable, :circuit_breaker) ||
            throw(ArgumentError("unsupported asset_type: $asset_type"))
        age_years >= 0 && design_life_years > 0 && cumulative_lol_pct >= 0 && weibull_shape_beta > 0 && weibull_scale_eta_yr > 0 && load_factor_pu >= 0 ||
            throw(ArgumentError("invalid asset age, Weibull, or duty parameters"))
        return new(
            String(asset_id), asset_type, Float64(age_years), Float64(design_life_years),
            Float64(cumulative_lol_pct), Float64(weibull_shape_beta), Float64(weibull_scale_eta_yr),
            dga, Float64(load_factor_pu),
        )
    end
end

struct AssetHealthResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    asset_id::String
    dga_diagnosis::Symbol # :normal, :partial_discharge, :low_energy_discharge, :high_energy_arcing, :thermal_t1_t2, :thermal_t3
    cellulose_degradation_alert::Bool
    health_index::Float64 # 0 (failed) .. 100 (new)
    pof_annual::Float64
    rul_p10_yr::Float64
    rul_p50_yr::Float64
    rul_p90_yr::Float64
    maintenance_tier::Symbol # :routine, :enhanced_monitoring, :planned_refurbishment, :urgent_replacement
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

struct TwinTelemetryFrame
    timestamp_s::Float64
    measured_v_pu::Vector{Float64}
    measured_p_mw::Vector{Float64}
    measured_freq_hz::Float64
    quality_ok::Vector{Bool}

    function TwinTelemetryFrame(;
        timestamp_s::Real,
        measured_v_pu::AbstractVector{<:Real},
        measured_p_mw::AbstractVector{<:Real},
        measured_freq_hz::Real = 60.0,
        quality_ok::AbstractVector{Bool} = trues(length(measured_v_pu)),
    )
        n = length(measured_v_pu)
        n >= 1 && length(measured_p_mw) == n && length(quality_ok) == n ||
            throw(ArgumentError("telemetry vectors must have equal non-zero length"))
        return new(Float64(timestamp_s), Float64[Float64(x) for x in measured_v_pu], Float64[Float64(x) for x in measured_p_mw], Float64(measured_freq_hz), Bool[b for b in quality_ok])
    end
end

struct DigitalTwinState
    canonical_revision::String
    model_v_pu::Vector{Float64}
    model_p_mw::Vector{Float64}
    nominal_freq_hz::Float64
    cusum_drift_stat::Float64
    estimated_load_scale_bias::Float64
    bias_variance::Float64
    step_count::Int

    function DigitalTwinState(;
        canonical_revision::AbstractString = "rev-1",
        model_v_pu::AbstractVector{<:Real},
        model_p_mw::AbstractVector{<:Real},
        nominal_freq_hz::Real = 60.0,
        cusum_drift_stat::Real = 0.0,
        estimated_load_scale_bias::Real = 1.0,
        bias_variance::Real = 0.01,
        step_count::Integer = 0,
    )
        length(model_v_pu) == length(model_p_mw) && !isempty(model_v_pu) ||
            throw(ArgumentError("model_v_pu and model_p_mw must have equal non-zero length"))
        return new(
            String(canonical_revision),
            Float64[Float64(x) for x in model_v_pu],
            Float64[Float64(x) for x in model_p_mw],
            Float64(nominal_freq_hz), Float64(cusum_drift_stat),
            Float64(estimated_load_scale_bias), Float64(bias_variance), Int(step_count),
        )
    end
end

struct DigitalTwinStepCase
    state::DigitalTwinState
    frame::TwinTelemetryFrame
    v_sigma_pu::Float64
    p_sigma_mw::Float64
    v_alarm_min_pu::Float64
    v_alarm_max_pu::Float64
    freq_alarm_band_hz::Float64
    drift_cusum_threshold::Float64
    forgetting_factor::Float64

    function DigitalTwinStepCase(;
        state::DigitalTwinState,
        frame::TwinTelemetryFrame,
        v_sigma_pu::Real = 0.005,
        p_sigma_mw::Real = 1.0,
        v_alarm_min_pu::Real = 0.94,
        v_alarm_max_pu::Real = 1.06,
        freq_alarm_band_hz::Real = 0.20,
        drift_cusum_threshold::Real = 6.0,
        forgetting_factor::Real = 0.90,
    )
        length(state.model_v_pu) == length(frame.measured_v_pu) ||
            throw(ArgumentError("state and telemetry frame channel lengths must match"))
        v_sigma_pu > 0 && p_sigma_mw > 0 && 0.1 <= forgetting_factor <= 1.0 ||
            throw(ArgumentError("invalid twin noise or forgetting parameters"))
        return new(
            state, frame, Float64(v_sigma_pu), Float64(p_sigma_mw),
            Float64(v_alarm_min_pu), Float64(v_alarm_max_pu),
            Float64(freq_alarm_band_hz), Float64(drift_cusum_threshold), Float64(forgetting_factor),
        )
    end
end

struct DigitalTwinStepResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    updated_state::DigitalTwinState
    max_v_residual_pu::Float64
    max_p_residual_mw::Float64
    normalized_mismatch_score::Float64
    drift_detected::Bool
    security_alarm_level::Symbol # :normal, :alert, :emergency
    proposed_load_scale_delta::Float64
    load_scale_ci95_halfwidth::Float64
    canonical_overwritten::Bool # Always false: live data never overwrites canonical truth
    human_approval_required::Bool
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

function _execute_resilience_assessment end
function _execute_asset_health_prognosis end
function _execute_digital_twin_step end

function run_resilience_assessment(case::ResilienceEventCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_resilience_assessment, :resilience_asset_twin;
        message = "Extreme-event resilience simulation requires an activated AIMORA solver backend.",
    )
    return _execute_resilience_assessment(backend, case)
end

function run_asset_health_prognosis(case::AssetHealthCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_asset_health_prognosis, :resilience_asset_twin;
        message = "Asset health and remaining-life prognosis requires an activated AIMORA solver backend.",
    )
    return _execute_asset_health_prognosis(backend, case)
end

function run_digital_twin_step(case::DigitalTwinStepCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_digital_twin_step, :resilience_asset_twin;
        message = "Online security monitoring and calibrated digital twin requires an activated AIMORA solver backend.",
    )
    return _execute_digital_twin_step(backend, case)
end

end # module ResilienceAssetTwinStudy
