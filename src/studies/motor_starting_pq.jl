module MotorStartingPowerQualityStudy

using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty: StandardReference, FaultDutyResult, BusFaultDuty

export MOTOR_STARTING_PQ_CONTRACT_VERSION,
       MOTOR_STARTING_STANDARD_ID,
       SWITCHGEAR_DUTY_STANDARD_ID,
       POWER_QUALITY_STANDARD_ID,
       InductionMotorSpec,
       MotorStartingCase,
       MotorStartingResult,
       SwitchgearRatingSpec,
       SwitchgearDutyCase,
       SwitchgearBreakerAuditRecord,
       SwitchgearDutyResult,
       PQEventRecord,
       PowerQualityWaveformCase,
       PowerQualityResult,
       run_motor_starting,
       run_switchgear_duty_audit,
       run_power_quality_analysis

const MOTOR_STARTING_PQ_CONTRACT_VERSION = v"1.0.0"
const MOTOR_STARTING_STANDARD_ID = "IEEE-3002.7-2018-MOTOR-START"
const SWITCHGEAR_DUTY_STANDARD_ID = "IEC-62271-100-2021-DUTY-TRV"
const POWER_QUALITY_STANDARD_ID = "IEEE-1159-2019-IEC-61000-4-30-4-15"

"""
    InductionMotorSpec

Double-cage / deep-bar or single-cage Steinmetz induction motor model (on motor base MVA)
with quadratic mechanical load torque `Tm(w) = t0 + t1*w + t2*w^2` and rotor thermal limit.
"""
struct InductionMotorSpec
    id::String
    rated_mva::Float64
    rated_kv::Float64
    frequency_hz::Float64
    r_s_pu::Float64
    x_s_pu::Float64
    x_m_pu::Float64
    r_r1_pu::Float64
    x_r1_pu::Float64
    r_r2_pu::Float64 # Set Inf for single-cage
    x_r2_pu::Float64
    h_inertia_s::Float64
    load_t0_pu::Float64
    load_t1_pu::Float64
    load_t2_pu::Float64
    safe_stall_time_s::Float64
    rated_slip_pu::Float64

    function InductionMotorSpec(
        id::AbstractString;
        rated_mva::Real,
        rated_kv::Real = 4.16,
        frequency_hz::Real = 60.0,
        r_s_pu::Real = 0.015,
        x_s_pu::Real = 0.08,
        x_m_pu::Real = 3.2,
        r_r1_pu::Real = 0.018,
        x_r1_pu::Real = 0.08,
        r_r2_pu::Real = Inf,
        x_r2_pu::Real = 0.04,
        h_inertia_s::Real = 1.2,
        load_t0_pu::Real = 0.10,
        load_t1_pu::Real = 0.0,
        load_t2_pu::Real = 0.75,
        safe_stall_time_s::Real = 15.0,
        rated_slip_pu::Real = 0.02,
    )
        isempty(strip(id)) && throw(ArgumentError("motor id must be non-empty"))
        rated_mva > 0 && rated_kv > 0 && frequency_hz > 0 && h_inertia_s > 0 ||
            throw(ArgumentError("invalid motor ratings or inertia on $id"))
        r_s_pu >= 0 && x_s_pu > 0 && x_m_pu > 0 && r_r1_pu > 0 && x_r1_pu >= 0 && safe_stall_time_s > 0 ||
            throw(ArgumentError("invalid motor impedance or thermal parameters on $id"))
        return new(
            String(id), Float64(rated_mva), Float64(rated_kv), Float64(frequency_hz),
            Float64(r_s_pu), Float64(x_s_pu), Float64(x_m_pu),
            Float64(r_r1_pu), Float64(x_r1_pu), Float64(r_r2_pu), Float64(x_r2_pu),
            Float64(h_inertia_s), Float64(load_t0_pu), Float64(load_t1_pu), Float64(load_t2_pu),
            Float64(safe_stall_time_s), Float64(rated_slip_pu),
        )
    end
end

"""
    MotorStartingCase

Induction motor starting study coupled to a Thevenin supply impedance (`r_th_pu`, `x_th_pu`
on motor base MVA) and optional parallel plant load (`p_base_pu`, `q_base_pu`), supporting
`:direct_online`, `:star_delta`, `:autotransformer`, `:soft_starter`, `:series_reactor`, and
`:vfd_constant_vf` starting methods.
"""
struct MotorStartingCase
    name::String
    motor::InductionMotorSpec
    v_source_pu::Float64
    r_th_pu::Float64
    x_th_pu::Float64
    p_plant_load_pu::Float64
    q_plant_load_pu::Float64
    starter_method::Symbol
    autotransformer_tap::Float64
    soft_starter_i_limit_pu::Float64
    series_reactor_x_pu::Float64
    star_delta_transition_speed_pu::Float64
    v_bus_min_limit_pu::Float64
    t_end_s::Float64
    dt_s::Float64

    function MotorStartingCase(;
        name::AbstractString = "motor_starting",
        motor::InductionMotorSpec,
        v_source_pu::Real = 1.0,
        r_th_pu::Real = 0.005,
        x_th_pu::Real = 0.05,
        p_plant_load_pu::Real = 0.0,
        q_plant_load_pu::Real = 0.0,
        starter_method::Symbol = :direct_online,
        autotransformer_tap::Real = 0.65,
        soft_starter_i_limit_pu::Real = 3.0,
        series_reactor_x_pu::Real = 0.08,
        star_delta_transition_speed_pu::Real = 0.80,
        v_bus_min_limit_pu::Real = 0.80,
        t_end_s::Real = 15.0,
        dt_s::Real = 0.005,
    )
        starter_method in (:direct_online, :star_delta, :autotransformer, :soft_starter, :series_reactor, :vfd_constant_vf) ||
            throw(ArgumentError("unsupported starter_method: $starter_method"))
        v_source_pu > 0 && r_th_pu >= 0 && x_th_pu >= 0 && t_end_s > 0 && dt_s > 0 ||
            throw(ArgumentError("invalid supply or time parameters"))
        0.1 <= autotransformer_tap <= 1.0 && soft_starter_i_limit_pu > 0 && series_reactor_x_pu >= 0 ||
            throw(ArgumentError("invalid starter setting"))
        return new(
            String(name), motor, Float64(v_source_pu), Float64(r_th_pu), Float64(x_th_pu),
            Float64(p_plant_load_pu), Float64(q_plant_load_pu), starter_method,
            Float64(autotransformer_tap), Float64(soft_starter_i_limit_pu),
            Float64(series_reactor_x_pu), Float64(star_delta_transition_speed_pu),
            Float64(v_bus_min_limit_pu), Float64(t_end_s), Float64(dt_s),
        )
    end
end

struct MotorStartingResult
    status::Symbol # :accelerated, :stalled, :thermal_exceeded
    converged::Bool
    standard::StandardReference
    starter_method::Symbol
    accelerated::Bool
    acceleration_time_s::Float64
    final_speed_pu::Float64
    locked_rotor_current_pu::Float64
    locked_rotor_torque_pu::Float64
    breakdown_torque_pu::Float64
    breakdown_slip_pu::Float64
    min_bus_voltage_pu::Float64
    voltage_dip_pass::Bool
    i2t_start_pu2s::Float64
    i2t_limit_pu2s::Float64
    thermal_margin_pct::Float64
    time_s::Vector{Float64}
    speed_pu::Vector{Float64}
    bus_voltage_pu::Vector{Float64}
    motor_current_pu::Vector{Float64}
    electromagnetic_torque_pu::Vector{Float64}
    load_torque_pu::Vector{Float64}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

"""
    SwitchgearRatingSpec

Circuit breaker / switchgear nameplate ratings per IEC 62271-100 / IEEE C37.06
including symmetrical interrupting, peak making, minimum contact-parting time,
short-time withstand thermal duty, and 2-parameter TRV envelope (`u_c_kv`, `rrrv_kv_per_us`).
"""
struct SwitchgearRatingSpec
    id::String
    bus_id::String
    rated_voltage_kv::Float64
    i_sc_rated_ka::Float64
    i_make_peak_ka::Float64
    i_th_rated_ka::Float64
    t_th_rated_s::Float64
    t_min_open_s::Float64
    trv_uc_rated_kv::Float64
    trv_rrrv_rated_kv_us::Float64
    k_pp::Float64
    bus_capacitance_nf::Float64

    function SwitchgearRatingSpec(
        id::AbstractString,
        bus_id::AbstractString;
        rated_voltage_kv::Real,
        i_sc_rated_ka::Real,
        i_make_peak_ka::Real = 2.5 * i_sc_rated_ka,
        i_th_rated_ka::Real = i_sc_rated_ka,
        t_th_rated_s::Real = 1.0,
        t_min_open_s::Real = 0.04,
        trv_uc_rated_kv::Real = 1.4 * 1.5 * sqrt(2.0 / 3.0) * rated_voltage_kv,
        trv_rrrv_rated_kv_us::Real = 2.0,
        k_pp::Real = 1.5,
        bus_capacitance_nf::Real = 15.0,
    )
        isempty(strip(id)) && throw(ArgumentError("switchgear id must be non-empty"))
        rated_voltage_kv > 0 && i_sc_rated_ka > 0 && i_make_peak_ka > 0 &&
            i_th_rated_ka > 0 && t_th_rated_s > 0 && t_min_open_s > 0 &&
            trv_uc_rated_kv > 0 && trv_rrrv_rated_kv_us > 0 && k_pp >= 1.0 && bus_capacitance_nf > 0 ||
            throw(ArgumentError("invalid switchgear ratings on $id"))
        return new(
            String(id), String(bus_id), Float64(rated_voltage_kv), Float64(i_sc_rated_ka),
            Float64(i_make_peak_ka), Float64(i_th_rated_ka), Float64(t_th_rated_s),
            Float64(t_min_open_s), Float64(trv_uc_rated_kv), Float64(trv_rrrv_rated_kv_us),
            Float64(k_pp), Float64(bus_capacitance_nf),
        )
    end
end

struct SwitchgearDutyCase
    name::String
    fault_duty::FaultDutyResult
    devices::Vector{SwitchgearRatingSpec}
    fault_clearing_time_s::Float64

    function SwitchgearDutyCase(;
        name::AbstractString = "switchgear_duty",
        fault_duty::FaultDutyResult,
        devices::AbstractVector{SwitchgearRatingSpec},
        fault_clearing_time_s::Real = 0.10,
    )
        isempty(devices) && throw(ArgumentError("at least one switchgear device is required"))
        fault_clearing_time_s > 0 || throw(ArgumentError("fault_clearing_time_s must be positive"))
        return new(String(name), fault_duty, SwitchgearRatingSpec[d for d in devices], Float64(fault_clearing_time_s))
    end
end

struct SwitchgearBreakerAuditRecord
    device_id::String
    bus_id::String
    ik_sym_ka::Float64
    i_peak_ka::Float64
    i_asym_break_ka::Float64
    dc_component_pct::Float64
    sym_duty_pct::Float64
    make_duty_pct::Float64
    thermal_duty_pct::Float64
    trv_uc_kv::Float64
    trv_rrrv_kv_us::Float64
    trv_pass::Bool
    overall_pass::Bool
    failure_modes::Vector{Symbol}
end

struct SwitchgearDutyResult
    status::Symbol # :all_pass, :duty_exceeded
    converged::Bool
    standard::StandardReference
    upstream_fault_signature::String
    all_pass::Bool
    records::Vector{SwitchgearBreakerAuditRecord}
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

struct PQEventRecord
    event_type::Symbol # :sag, :swell, :interruption
    duration_class::Symbol # :instantaneous, :momentary, :temporary
    t_start_s::Float64
    t_end_s::Float64
    duration_s::Float64
    residual_voltage_pu::Float64
    semi_f47_pass::Bool
    itic_pass::Bool
end

"""
    PowerQualityWaveformCase

Three-phase sampled voltage waveform container (`va`, `vb`, `vc` in per-unit peak or V
normalized by `v_nom_rms`) for unified IEEE 1159 / IEC 61000-4-30 sag/swell/unbalance
and IEC 61000-4-15 analytical flicker severity screening.
"""
struct PowerQualityWaveformCase
    name::String
    fs_hz::Float64
    f_nom_hz::Float64
    v_nom_rms::Float64
    va::Vector{Float64}
    vb::Vector{Float64}
    vc::Vector{Float64}
    sag_threshold_pu::Float64
    swell_threshold_pu::Float64
    interruption_threshold_pu::Float64
    flicker_lamp_type::Symbol # :lamp_230v_50hz or :lamp_120v_60hz
    flicker_mod_freq_hz::Float64 # Optional explicit sinusoidal modulation frequency for analytical Pst cross-check
    flicker_mod_depth_pct::Float64

    function PowerQualityWaveformCase(;
        name::AbstractString = "pq_waveform",
        fs_hz::Real,
        f_nom_hz::Real = 60.0,
        v_nom_rms::Real = 1.0,
        va::AbstractVector{<:Real},
        vb::AbstractVector{<:Real},
        vc::AbstractVector{<:Real},
        sag_threshold_pu::Real = 0.90,
        swell_threshold_pu::Real = 1.10,
        interruption_threshold_pu::Real = 0.10,
        flicker_lamp_type::Symbol = (f_nom_hz <= 55.0 ? :lamp_230v_50hz : :lamp_120v_60hz),
        flicker_mod_freq_hz::Real = 0.0,
        flicker_mod_depth_pct::Real = 0.0,
    )
        n = length(va)
        n >= 16 && length(vb) == n && length(vc) == n || throw(ArgumentError("va, vb, vc must have equal length >= 16"))
        fs_hz > 2.0 * f_nom_hz && f_nom_hz > 0 && v_nom_rms > 0 || throw(ArgumentError("invalid sampling or nominal parameters"))
        flicker_lamp_type in (:lamp_230v_50hz, :lamp_120v_60hz) || throw(ArgumentError("unsupported flicker_lamp_type: $flicker_lamp_type"))
        return new(
            String(name), Float64(fs_hz), Float64(f_nom_hz), Float64(v_nom_rms),
            Float64[Float64(x) for x in va], Float64[Float64(x) for x in vb], Float64[Float64(x) for x in vc],
            Float64(sag_threshold_pu), Float64(swell_threshold_pu), Float64(interruption_threshold_pu),
            flicker_lamp_type, Float64(flicker_mod_freq_hz), Float64(flicker_mod_depth_pct),
        )
    end
end

struct PowerQualityResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    events::Vector{PQEventRecord}
    min_rms_pu::Float64
    max_rms_pu::Float64
    vuf_neg_seq_pct::Float64
    vuf_zero_seq_pct::Float64
    nema_pvur_pct::Float64
    unbalance_en50160_pass::Bool
    pst_flicker::Float64
    pst_pass::Bool
    all_semi_f47_pass::Bool
    all_itic_pass::Bool
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

function _execute_motor_starting end
function _execute_switchgear_duty_audit end
function _execute_power_quality_analysis end

function run_motor_starting(case::MotorStartingCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_motor_starting, :motor_starting_pq;
        message = "Induction motor starting analysis requires an activated AIMORA solver backend.",
    )
    return _execute_motor_starting(backend, case)
end

function run_switchgear_duty_audit(case::SwitchgearDutyCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_switchgear_duty_audit, :motor_starting_pq;
        message = "Switchgear making/breaking/TRV duty audit requires an activated AIMORA solver backend.",
    )
    return _execute_switchgear_duty_audit(backend, case)
end

function run_power_quality_analysis(case::PowerQualityWaveformCase; backend = active_solver_backend())
    backend === nothing && return _solver_unavailable_result(
        :run_power_quality_analysis, :motor_starting_pq;
        message = "Power quality sag/swell/unbalance/flicker analysis requires an activated AIMORA solver backend.",
    )
    return _execute_power_quality_analysis(backend, case)
end

end # module MotorStartingPowerQualityStudy
