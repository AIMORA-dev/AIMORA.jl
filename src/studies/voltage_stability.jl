module VoltageStabilityStudy

using LinearAlgebra
using SHA
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                solver_available
using ..BalancedPowerFlow: BalancedOperatingPointResult,
                           BalancedPowerFlowCase,
                           balanced_case_signature
using ..RMSDynamics: RMSDynamicResult
using ..SmallSignalStudy: SmallSignalResult

export VOLTAGE_STABILITY_CONTRACT_VERSION,
       CPFDirectionSpec,
       OLTCControlSpec,
       CPFSettings,
       CPFPoint,
       CPFEventRecord,
       CPFResult,
       QVCurveSettings,
       QVCurveResult,
       VQModalMode,
       WeakBusSensitivity,
       VQModalResult,
       DynamicVoltageEvidence,
       VoltageStabilityAssessment,
       validate_cpf_inputs,
       cpf_case_signature,
       run_continuation_power_flow,
       run_qv_curve,
       run_vq_modal_analysis,
       assess_voltage_stability

const VOLTAGE_STABILITY_CONTRACT_VERSION = v"0.1.0"

struct CPFDirectionSpec
    bus_load_p_mw::Dict{String,Float64}
    bus_load_q_mvar::Dict{String,Float64}
    bus_gen_p_mw::Dict{String,Float64}
    proportional_base_load::Bool
    scale_zip_with_lambda::Bool
end

function CPFDirectionSpec(;
    bus_load_p_mw::AbstractDict{<:AbstractString,<:Real} = Dict{String,Float64}(),
    bus_load_q_mvar::AbstractDict{<:AbstractString,<:Real} = Dict{String,Float64}(),
    bus_gen_p_mw::AbstractDict{<:AbstractString,<:Real} = Dict{String,Float64}(),
    proportional_base_load::Bool = isempty(bus_load_p_mw) && isempty(bus_load_q_mvar),
    scale_zip_with_lambda::Bool = false,
)
    return CPFDirectionSpec(
        Dict{String,Float64}(String(k) => Float64(v) for (k, v) in bus_load_p_mw),
        Dict{String,Float64}(String(k) => Float64(v) for (k, v) in bus_load_q_mvar),
        Dict{String,Float64}(String(k) => Float64(v) for (k, v) in bus_gen_p_mw),
        proportional_base_load,
        scale_zip_with_lambda,
    )
end

struct OLTCControlSpec
    branch_id::String
    controlled_bus_id::String
    v_target_pu::Float64
    deadband_pu::Float64
    tap_min::Float64
    tap_max::Float64
end

function OLTCControlSpec(;
    branch_id::AbstractString,
    controlled_bus_id::AbstractString,
    v_target_pu::Real = 1.0,
    deadband_pu::Real = 0.015,
    tap_min::Real = 0.90,
    tap_max::Real = 1.10,
)
    return OLTCControlSpec(
        String(branch_id),
        String(controlled_bus_id),
        Float64(v_target_pu),
        Float64(deadband_pu),
        Float64(tap_min),
        Float64(tap_max),
    )
end

struct CPFSettings
    step_size::Float64
    min_step_size::Float64
    max_step_size::Float64
    max_steps::Int
    lambda_target::Float64
    trace_lower_branch::Bool
    lower_branch_min_lambda::Float64
    enforce_q_limits::Bool
    tolerance_pu::Float64
    max_newton_iterations::Int
    min_voltage_pu::Float64
    oltc_controls::Vector{OLTCControlSpec}
end

function CPFSettings(;
    step_size::Real = 0.05,
    min_step_size::Real = 1.0e-5,
    max_step_size::Real = 0.25,
    max_steps::Integer = 500,
    lambda_target::Real = Inf,
    trace_lower_branch::Bool = true,
    lower_branch_min_lambda::Real = 0.0,
    enforce_q_limits::Bool = true,
    tolerance_pu::Real = 1.0e-10,
    max_newton_iterations::Integer = 25,
    min_voltage_pu::Real = 0.05,
    oltc_controls::AbstractVector{OLTCControlSpec} = OLTCControlSpec[],
)
    return CPFSettings(
        Float64(step_size),
        Float64(min_step_size),
        Float64(max_step_size),
        Int(max_steps),
        Float64(lambda_target),
        trace_lower_branch,
        Float64(lower_branch_min_lambda),
        enforce_q_limits,
        Float64(tolerance_pu),
        Int(max_newton_iterations),
        Float64(min_voltage_pu),
        collect(OLTCControlSpec, oltc_controls),
    )
end

struct CPFPoint
    lambda::Float64
    voltage_pu::Vector{Float64}
    angle_deg::Vector{Float64}
    min_voltage_pu::Float64
    min_voltage_bus_id::String
    total_p_load_mw::Float64
    total_q_load_mvar::Float64
    total_p_gen_mw::Float64
    total_q_gen_mvar::Float64
    total_p_loss_mw::Float64
    tangent_lambda::Float64
    branch::Symbol
    active_q_clamped::Int
end

struct CPFEventRecord
    step_index::Int
    lambda::Float64
    kind::Symbol
    bus_id::String
    detail::String
end

struct CPFResult
    revision::String
    input_signature_sha256::String
    output_digest_sha256::String
    status::Symbol
    failure_message::String
    limiting_event::Symbol
    bus_ids::Vector{String}
    lambda_max::Float64
    p_load_base_mw::Float64
    p_load_max_mw::Float64
    transfer_margin_mw::Float64
    nose_point_index::Int
    nose_voltage_pu::Vector{Float64}
    weakest_bus_id::String
    points::Vector{CPFPoint}
    events::Vector{CPFEventRecord}
    total_newton_iterations::Int
    total_steps::Int
end

struct QVCurveSettings
    v_start_pu::Float64
    v_end_pu::Float64
    v_step_pu::Float64
    enforce_q_limits::Bool
    tolerance_pu::Float64
end

function QVCurveSettings(;
    v_start_pu::Real = 1.15,
    v_end_pu::Real = 0.50,
    v_step_pu::Real = 0.02,
    enforce_q_limits::Bool = true,
    tolerance_pu::Real = 1.0e-10,
)
    return QVCurveSettings(
        Float64(v_start_pu),
        Float64(v_end_pu),
        Float64(v_step_pu),
        enforce_q_limits,
        Float64(tolerance_pu),
    )
end

struct QVCurveResult
    revision::String
    input_signature_sha256::String
    status::Symbol
    failure_message::String
    bus_id::String
    v_setpoints_pu::Vector{Float64}
    q_fict_mvar::Vector{Float64}
    q_min_mvar::Float64
    v_crit_pu::Float64
    q_margin_mvar::Float64
    v_base_pu::Float64
    dq_dv_base_mvar_per_pu::Float64
    dv_dq_base_pu_per_mvar::Float64
    stable_at_base::Bool
end

struct VQModalMode
    mode_index::Int
    eigenvalue::Float64
    bus_participations::Vector{Pair{String,Float64}}
    branch_participations::Vector{Pair{String,Float64}}
    generator_participations::Vector{Pair{String,Float64}}
end

struct WeakBusSensitivity
    bus_id::String
    voltage_pu::Float64
    dv_dq_pu_per_mvar::Float64
    critical_participation::Float64
end

struct VQModalResult
    revision::String
    operating_point_signature_sha256::String
    status::Symbol
    failure_message::String
    min_eigenvalue::Float64
    static_vq_stable::Bool
    weakest_bus_id::String
    modes::Vector{VQModalMode}
    weak_bus_ranking::Vector{WeakBusSensitivity}
end

struct DynamicVoltageEvidence
    status::Symbol                  # :not_provided, :stable, :collapsed, :marginal, :failed
    min_voltage_pu::Float64
    recovery_voltage_pu::Float64
    v_recovery_threshold_pu::Float64
    voltage_collapsed::Bool
    small_signal_min_damping::Float64
    summary::String
end

struct VoltageStabilityAssessment
    revision::String
    input_signature_sha256::String
    static_cpf_status::Symbol       # :adequate, :marginal, :infeasible, :failed
    modal_vq_status::Symbol         # :stable, :marginal, :unstable, :failed
    qv_margin_status::Symbol        # :adequate, :marginal, :negative, :failed
    dynamic_status::Symbol          # :not_provided, :stable, :collapsed, :marginal, :failed
    overall_conclusion::Symbol      # :static_and_dynamic_stable, :static_stable_dynamic_unstable, :static_stable, :static_marginal, :unstable
    limiting_mechanism::Symbol
    limiting_bus_id::String
    transfer_margin_mw::Float64
    reactive_margin_mvar::Float64
    min_vq_eigenvalue::Float64
    evidence_domains::Vector{Symbol}
    cpf::CPFResult
    qv::QVCurveResult
    vq_modal::VQModalResult
    dynamic_evidence::DynamicVoltageEvidence
    notes::Vector{String}
end

# ---------------------------------------------------------------------------
# Validation & Streaming Binary SHA-256 Input Signatures
# ---------------------------------------------------------------------------

function _h_str!(ctx, buf, s::AbstractString)
    cu = codeunits(String(s))
    buf .= reinterpret(UInt8, [htol(UInt64(length(cu)))])
    SHA.update!(ctx, buf)
    SHA.update!(ctx, cu)
end

function _h_f64!(ctx, buf, x::Float64)
    v = x == 0.0 ? 0.0 : x
    buf .= reinterpret(UInt8, [htol(reinterpret(UInt64, v))])
    SHA.update!(ctx, buf)
end

function _h_u64!(ctx, buf, u::UInt64)
    buf .= reinterpret(UInt8, [htol(u)])
    SHA.update!(ctx, buf)
end

function validate_cpf_inputs(
    pf_case::BalancedPowerFlowCase,
    direction::CPFDirectionSpec,
    settings::CPFSettings,
)::Vector{String}
    errs = String[]
    bus_ids = Set{String}(b.id for b in pf_case.buses)
    br_ids = Set{String}(br.id for br in pf_case.branches)

    for (bid, v) in direction.bus_load_p_mw
        bid in bus_ids || push!(errs, "CPF load P direction references unknown bus $bid")
        isfinite(v) || push!(errs, "non-finite load P direction at bus $bid")
    end
    for (bid, v) in direction.bus_load_q_mvar
        bid in bus_ids || push!(errs, "CPF load Q direction references unknown bus $bid")
        isfinite(v) || push!(errs, "non-finite load Q direction at bus $bid")
    end
    for (bid, v) in direction.bus_gen_p_mw
        bid in bus_ids || push!(errs, "CPF gen P direction references unknown bus $bid")
        isfinite(v) || push!(errs, "non-finite gen P direction at bus $bid")
    end
    if !direction.proportional_base_load &&
       all(==(0.0), values(direction.bus_load_p_mw)) &&
       all(==(0.0), values(direction.bus_load_q_mvar)) &&
       all(==(0.0), values(direction.bus_gen_p_mw))
        push!(errs, "CPF direction vector is identically zero")
    end
    settings.step_size > 0.0 || push!(errs, "CPF step_size must be positive")
    (0.0 < settings.min_step_size <= settings.step_size <= settings.max_step_size) ||
        push!(errs, "CPF step bounds must satisfy 0 < min_step_size <= step_size <= max_step_size")
    settings.max_steps >= 1 || push!(errs, "CPF max_steps must be >= 1")
    settings.tolerance_pu > 0.0 || push!(errs, "CPF tolerance_pu must be positive")
    settings.min_voltage_pu > 0.0 || push!(errs, "CPF min_voltage_pu must be positive")
    for oc in settings.oltc_controls
        oc.branch_id in br_ids || push!(errs, "OLTC control references unknown branch $(oc.branch_id)")
        oc.controlled_bus_id in bus_ids || push!(errs, "OLTC control references unknown bus $(oc.controlled_bus_id)")
        (0.5 < oc.tap_min < oc.tap_max < 1.5) || push!(errs, "OLTC tap bounds out of range on $(oc.branch_id)")
    end
    return errs
end

function cpf_case_signature(
    pf_case::BalancedPowerFlowCase,
    direction::CPFDirectionSpec,
    settings::CPFSettings,
)::String
    ctx = SHA.SHA2_256_CTX()
    buf = Vector{UInt8}(undef, 8)
    _h_str!(ctx, buf, "aimora.cpf.v1")
    _h_str!(ctx, buf, string(VOLTAGE_STABILITY_CONTRACT_VERSION))
    _h_str!(ctx, buf, balanced_case_signature(pf_case))
    _h_u64!(ctx, buf, direction.proportional_base_load ? UInt64(1) : UInt64(0))
    _h_u64!(ctx, buf, direction.scale_zip_with_lambda ? UInt64(1) : UInt64(0))
    for d in (direction.bus_load_p_mw, direction.bus_load_q_mvar, direction.bus_gen_p_mw)
        ks = sort!(collect(keys(d)))
        _h_u64!(ctx, buf, UInt64(length(ks)))
        for k in ks
            _h_str!(ctx, buf, k)
            _h_f64!(ctx, buf, d[k])
        end
    end
    for v in (settings.step_size, settings.min_step_size, settings.max_step_size,
              settings.lambda_target, settings.lower_branch_min_lambda, settings.tolerance_pu, settings.min_voltage_pu)
        _h_f64!(ctx, buf, v)
    end
    _h_u64!(ctx, buf, UInt64(settings.max_steps))
    _h_u64!(ctx, buf, UInt64(settings.max_newton_iterations))
    _h_u64!(ctx, buf, settings.trace_lower_branch ? UInt64(1) : UInt64(0))
    _h_u64!(ctx, buf, settings.enforce_q_limits ? UInt64(1) : UInt64(0))
    _h_u64!(ctx, buf, UInt64(length(settings.oltc_controls)))
    for oc in settings.oltc_controls
        _h_str!(ctx, buf, oc.branch_id)
        _h_str!(ctx, buf, oc.controlled_bus_id)
        _h_f64!(ctx, buf, oc.v_target_pu)
        _h_f64!(ctx, buf, oc.deadband_pu)
        _h_f64!(ctx, buf, oc.tap_min)
        _h_f64!(ctx, buf, oc.tap_max)
    end
    return bytes2hex(SHA.digest!(ctx))
end

# ---------------------------------------------------------------------------
# Backend Dispatch Hooks (open-core fallbacks)
# ---------------------------------------------------------------------------

function _execute_cpf(
    ::AbstractAIMORASolverBackend,
    ::BalancedPowerFlowCase,
    ::CPFDirectionSpec,
    ::CPFSettings,
)
    return SolverUnavailableResult(
        :run_continuation_power_flow,
        :continuation_voltage_stability,
        :open_core,
        "Activate a solver backend supporting :continuation_voltage_stability to execute Continuation Power Flow.",
    )
end

function _execute_qv_curve(
    ::AbstractAIMORASolverBackend,
    ::BalancedPowerFlowCase,
    ::String,
    ::QVCurveSettings,
)
    return SolverUnavailableResult(
        :run_qv_curve,
        :continuation_voltage_stability,
        :open_core,
        "Activate a solver backend supporting :continuation_voltage_stability to execute Q-V curve analysis.",
    )
end

function _execute_vq_modal(
    ::AbstractAIMORASolverBackend,
    ::BalancedPowerFlowCase,
    ::BalancedOperatingPointResult,
    ::Int,
)
    return SolverUnavailableResult(
        :run_vq_modal_analysis,
        :continuation_voltage_stability,
        :open_core,
        "Activate a solver backend supporting :continuation_voltage_stability to execute V-Q modal analysis.",
    )
end

# ---------------------------------------------------------------------------
# Public Entrypoints
# ---------------------------------------------------------------------------

function run_continuation_power_flow(
    pf_case::BalancedPowerFlowCase;
    direction::CPFDirectionSpec = CPFDirectionSpec(),
    settings::CPFSettings = CPFSettings(),
)
    errs = validate_cpf_inputs(pf_case, direction, settings)
    isempty(errs) || throw(ArgumentError("invalid CPF inputs: " * join(errs, "; ")))
    if !solver_available()
        return SolverUnavailableResult(
            :run_continuation_power_flow,
            :continuation_voltage_stability,
            :open_core,
            "Activate a solver backend supporting :continuation_voltage_stability to run CPF.",
        )
    end
    return _execute_cpf(active_solver_backend(), pf_case, direction, settings)
end

function run_qv_curve(
    pf_case::BalancedPowerFlowCase,
    bus_id::AbstractString;
    settings::QVCurveSettings = QVCurveSettings(),
)
    bid = String(bus_id)
    any(b -> b.id == bid, pf_case.buses) || throw(ArgumentError("unknown bus_id '$bid' in BalancedPowerFlowCase"))
    (settings.v_start_pu > settings.v_end_pu > 0.0 && settings.v_step_pu > 0.0) ||
        throw(ArgumentError("QVCurveSettings require v_start_pu > v_end_pu > 0 and v_step_pu > 0"))
    if !solver_available()
        return SolverUnavailableResult(
            :run_qv_curve,
            :continuation_voltage_stability,
            :open_core,
            "Activate a solver backend supporting :continuation_voltage_stability to run Q-V curves.",
        )
    end
    return _execute_qv_curve(active_solver_backend(), pf_case, bid, settings)
end

function run_vq_modal_analysis(
    pf_case::BalancedPowerFlowCase,
    op::BalancedOperatingPointResult;
    max_modes::Integer = 10,
)
    expected_sig = balanced_case_signature(pf_case)
    op.input_signature_sha256 == expected_sig ||
        throw(ArgumentError("stale or mismatched operating point for V-Q modal analysis (expected $(expected_sig[1:12]), got $(op.input_signature_sha256[1:min(12, end)]))"))
    op.status === :converged ||
        throw(ArgumentError("V-Q modal analysis requires a converged operating point (got status=$(op.status))"))
    if !solver_available()
        return SolverUnavailableResult(
            :run_vq_modal_analysis,
            :continuation_voltage_stability,
            :open_core,
            "Activate a solver backend supporting :continuation_voltage_stability to run V-Q modal analysis.",
        )
    end
    return _execute_vq_modal(active_solver_backend(), pf_case, op, Int(max_modes))
end

"""
Combine static Continuation Power Flow (PV loading margin & SNB/LIB classification),
reduced-Jacobian V-Q modal analysis (weakest bus & minimum eigenvalue), target-bus
Q-V reactive power margin, and optional dynamic RMS / small-signal evidence into
an explicit typed `VoltageStabilityAssessment` (`REQ-VOLTAGE-STABILITY-001`).
"""
function assess_voltage_stability(
    pf_case::BalancedPowerFlowCase,
    op::BalancedOperatingPointResult;
    direction::CPFDirectionSpec = CPFDirectionSpec(),
    cpf_settings::CPFSettings = CPFSettings(),
    qv_bus_id::Union{Nothing,AbstractString} = nothing,
    qv_settings::QVCurveSettings = QVCurveSettings(),
    rms_result::Union{Nothing,RMSDynamicResult} = nothing,
    small_signal_result::Union{Nothing,SmallSignalResult} = nothing,
    v_recovery_threshold_pu::Real = 0.85,
    min_transfer_margin_mw::Real = 10.0,
    min_reactive_margin_mvar::Real = 5.0,
)
    expected_sig = balanced_case_signature(pf_case)
    op.input_signature_sha256 == expected_sig ||
        throw(ArgumentError("stale or mismatched operating point for voltage stability assessment"))
    if !solver_available()
        return SolverUnavailableResult(
            :assess_voltage_stability,
            :continuation_voltage_stability,
            :open_core,
            "Activate a solver backend supporting :continuation_voltage_stability.",
        )
    end

    cpf_res = run_continuation_power_flow(pf_case; direction = direction, settings = cpf_settings)
    cpf_res isa SolverUnavailableResult && return cpf_res

    modal_res = run_vq_modal_analysis(pf_case, op)
    modal_res isa SolverUnavailableResult && return modal_res

    target_bus = if qv_bus_id !== nothing
        String(qv_bus_id)
    elseif !isempty(modal_res.weakest_bus_id)
        modal_res.weakest_bus_id
    else
        cpf_res.weakest_bus_id
    end
    qv_res = run_qv_curve(pf_case, target_bus; settings = qv_settings)
    qv_res isa SolverUnavailableResult && return qv_res

    evidence_domains = Symbol[:static_cpf, :vq_modal, :qv_curve]
    notes = String[]

    static_cpf_status = if cpf_res.status !== :converged
        :failed
    elseif cpf_res.transfer_margin_mw <= 0.0
        :infeasible
    elseif cpf_res.transfer_margin_mw < Float64(min_transfer_margin_mw)
        :marginal
    else
        :adequate
    end

    modal_vq_status = if modal_res.status !== :converged
        :failed
    elseif !modal_res.static_vq_stable || modal_res.min_eigenvalue <= 0.0
        :unstable
    elseif modal_res.min_eigenvalue < 0.25
        :marginal
    else
        :stable
    end

    qv_margin_status = if qv_res.status !== :converged
        :failed
    elseif !qv_res.stable_at_base || qv_res.q_margin_mvar <= 0.0
        :negative
    elseif qv_res.q_margin_mvar < Float64(min_reactive_margin_mvar)
        :marginal
    else
        :adequate
    end

    # Optional dynamic RMS and small-signal voltage-stability evidence
    v_thr = Float64(v_recovery_threshold_pu)
    ss_min_damp = NaN
    ss_unstable = false
    if small_signal_result !== nothing
        push!(evidence_domains, :small_signal_modal)
        if small_signal_result.operating_point_signature_sha256 != expected_sig
            throw(ArgumentError("small_signal_result operating_point_signature_sha256 does not match pf_case"))
        end
        ss_unstable = !small_signal_result.small_signal_stable
        if !isempty(small_signal_result.modes)
            ss_min_damp = minimum(m.damping_ratio for m in small_signal_result.modes)
        end
    end

    dyn_ev = if rms_result !== nothing
        push!(evidence_domains, :rms_dynamic_dae)
        if rms_result.operating_point_signature_sha256 != expected_sig
            throw(ArgumentError("rms_result operating_point_signature_sha256 does not match pf_case"))
        end
        min_v = rms_result.min_bus_voltage_pu
        # Recovery voltage = minimum bus voltage over final 10% of simulated horizon
        nt = size(rms_result.bus_voltage_pu, 2)
        i_tail = max(1, nt - max(1, div(nt, 10)) + 1)
        rec_v = minimum(@view(rms_result.bus_voltage_pu[:, i_tail:nt]))
        collapsed = (rms_result.status !== :converged) || (rec_v < v_thr) || ss_unstable
        v_marg = max(v_thr + 0.05, 0.90)
        d_stat = if collapsed
            :collapsed
        elseif rec_v < v_marg || (isfinite(ss_min_damp) && ss_min_damp < 0.03)
            :marginal
        else
            :stable
        end
        DynamicVoltageEvidence(
            d_stat,
            min_v,
            rec_v,
            v_thr,
            collapsed,
            ss_min_damp,
            "RMS status=$(rms_result.status), min_V=$(round(min_v; digits=4)) pu, tail_recovery_V=$(round(rec_v; digits=4)) pu (threshold=$(v_thr) pu)",
        )
    elseif small_signal_result !== nothing
        d_stat = ss_unstable ? :collapsed : (isfinite(ss_min_damp) && ss_min_damp < 0.03 ? :marginal : :stable)
        DynamicVoltageEvidence(
            d_stat,
            NaN,
            NaN,
            v_thr,
            ss_unstable,
            ss_min_damp,
            "Small-signal stability=$(small_signal_result.small_signal_stable), min_damping=$(round(ss_min_damp; digits=4))",
        )
    else
        DynamicVoltageEvidence(:not_provided, NaN, NaN, v_thr, false, NaN, "Static assessment only; no dynamic RMS/DAE evidence supplied.")
    end

    static_ok = (static_cpf_status === :adequate) && (modal_vq_status === :stable) && (qv_margin_status === :adequate)
    static_bad = (static_cpf_status in (:infeasible, :failed)) || (modal_vq_status in (:unstable, :failed)) || (qv_margin_status in (:negative, :failed))

    overall = if static_bad
        :unstable
    elseif dyn_ev.status === :collapsed
        :static_stable_dynamic_unstable
    elseif dyn_ev.status === :stable && static_ok
        :static_and_dynamic_stable
    elseif dyn_ev.status === :not_provided && static_ok
        :static_stable
    elseif dyn_ev.status === :marginal && static_ok
        :dynamic_marginal
    else
        :static_marginal
    end

    if overall === :static_stable_dynamic_unstable
        push!(notes, "Operating point is statically voltage-stable (CPF/QV/V-Q modal) but exhibits dynamic voltage collapse/instability in RMS/DAE evidence.")
    end
    push!(notes, "Limiting CPF event: $(cpf_res.limiting_event) at lambda_max=$(round(cpf_res.lambda_max; digits=4)), transfer_margin=$(round(cpf_res.transfer_margin_mw; digits=2)) MW.")
    push!(notes, "Weakest V-Q modal bus: $(modal_res.weakest_bus_id) (min_eig=$(round(modal_res.min_eigenvalue; digits=4))), Q-V margin at $(target_bus)=$(round(qv_res.q_margin_mvar; digits=2)) MVAr.")

    return VoltageStabilityAssessment(
        pf_case.revision,
        cpf_res.input_signature_sha256,
        static_cpf_status,
        modal_vq_status,
        qv_margin_status,
        dyn_ev.status,
        overall,
        cpf_res.limiting_event,
        target_bus,
        cpf_res.transfer_margin_mw,
        qv_res.q_margin_mvar,
        modal_res.min_eigenvalue,
        evidence_domains,
        cpf_res,
        qv_res,
        modal_res,
        dyn_ev,
        notes,
    )
end

end
