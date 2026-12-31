module DynamicStateEstimationStudy

using LinearAlgebra
using SHA

using ..AIMORA: AbstractAIMORASolverBackend, SolverUnavailableResult, active_solver_backend, solver_available

export DSE_CONTRACT_VERSION,
       DSEMeasurementSample,
       DSEEvent,
       DSESettings,
       DSEModelSpec,
       DSECase,
       DSEResult,
       synchronous_machine_dse_model,
       dynamic_load_dse_model,
       ibr_dse_model,
       run_dynamic_state_estimation

const DSE_CONTRACT_VERSION = v"1.0.0"

# ---------------------------------------------------------------------------
# Multirate Measurements, Events, Settings & DAE Model Spec
# ---------------------------------------------------------------------------

"""
Single timestamp measurement arrival from a PMU (`:pmu`), SCADA (`:scada`), or
fused (`:hybrid`) stream. `NaN` entries in `values` indicate missing channels/packet dropouts.
"""
struct DSEMeasurementSample
    time_s::Float64
    channel_indices::Vector{Int}
    values::Vector{Float64}
    sigmas::Vector{Float64}
    stream_kind::Symbol          # :pmu, :scada, :hybrid
end

function DSEMeasurementSample(;
    time_s::Real,
    channel_indices::AbstractVector{<:Integer},
    values::AbstractVector{<:Real},
    sigmas::AbstractVector{<:Real},
    stream_kind::Symbol = :pmu,
)
    stream_kind in (:pmu, :scada, :hybrid) || throw(ArgumentError("stream_kind must be :pmu, :scada, or :hybrid"))
    ci = Int[Int(c) for c in channel_indices]
    vv = Float64[Float64(v) for v in values]
    sv = Float64[Float64(s) for s in sigmas]
    length(ci) == length(vv) == length(sv) || throw(ArgumentError("channel_indices, values, and sigmas must have equal length"))
    all(>(0), ci) || throw(ArgumentError("channel_indices must be positive 1-based indices"))
    all(s -> isfinite(s) && s > 0.0, sv) || throw(ArgumentError("sigmas must be finite and > 0"))
    return DSEMeasurementSample(Float64(time_s), ci, vv, sv, stream_kind)
end

"""
Discrete topology, fault, or disturbance event at `time_s` updating discrete
DAE context `event_mode` and optionally inflating filter covariance.
"""
struct DSEEvent
    id::String
    time_s::Float64
    event_mode::Symbol
    payload::Float64
    covariance_inflation::Float64
end

function DSEEvent(;
    id::AbstractString,
    time_s::Real,
    event_mode::Symbol,
    payload::Real = 0.0,
    covariance_inflation::Real = 1.0,
)
    covariance_inflation >= 1.0 || throw(ArgumentError("covariance_inflation must be >= 1.0"))
    return DSEEvent(String(id), Float64(time_s), event_mode, Float64(payload), Float64(covariance_inflation))
end

struct DSESettings
    method::Symbol               # :ekf, :ukf, :enkf
    substeps_per_interval::Int
    outlier_mode::Symbol         # :none, :reject, :huber
    outlier_z_threshold::Float64
    huber_delta::Float64
    ukf_alpha::Float64
    ukf_beta::Float64
    ukf_kappa::Float64
    ensemble_size::Int
    ensemble_seed::Int
    ensemble_inflation::Float64
end

function DSESettings(;
    method::Symbol = :ekf,
    substeps_per_interval::Integer = 4,
    outlier_mode::Symbol = :reject,
    outlier_z_threshold::Real = 4.0,
    huber_delta::Real = 2.5,
    ukf_alpha::Real = 0.1,
    ukf_beta::Real = 2.0,
    ukf_kappa::Real = 0.0,
    ensemble_size::Integer = 64,
    ensemble_seed::Integer = 2026,
    ensemble_inflation::Real = 1.02,
)
    method in (:ekf, :ukf, :enkf) || throw(ArgumentError("DSE method must be :ekf, :ukf, or :enkf"))
    outlier_mode in (:none, :reject, :huber) || throw(ArgumentError("outlier_mode must be :none, :reject, or :huber"))
    substeps_per_interval >= 1 && outlier_z_threshold > 0 && huber_delta > 0 ||
        throw(ArgumentError("invalid DSESettings parameters"))
    ensemble_size >= 8 && ensemble_inflation >= 1.0 || throw(ArgumentError("invalid ensemble parameters"))
    return DSESettings(
        method, Int(substeps_per_interval), outlier_mode,
        Float64(outlier_z_threshold), Float64(huber_delta),
        Float64(ukf_alpha), Float64(ukf_beta), Float64(ukf_kappa),
        Int(ensemble_size), Int(ensemble_seed), Float64(ensemble_inflation),
    )
end

"""
DAE-consistent dynamic model specification:
- `solve_algebraic(x, u, t, ev_mode, ev_payload) -> y::Vector{Float64}` solves algebraic constraints `0 = g(x, y, u, t)`
- `rhs_diff(x, y, u, t, ev_mode, ev_payload) -> dx::Vector{Float64}` returns `dx/dt = f(x, y, u, t)`
- `measure(x, y, u, t, ev_mode, ev_payload) -> h::Vector{Float64}` returns full measurement vector
"""
struct DSEModelSpec{FA,FD,FM}
    family::Symbol               # :synchronous_machine, :dynamic_load, :ibr, :custom_dae
    state_names::Vector{String}
    algebraic_names::Vector{String}
    channel_names::Vector{String}
    solve_algebraic::FA
    rhs_diff::FD
    measure::FM
end

struct DSECase{FA,FD,FM}
    revision::String
    model::DSEModelSpec{FA,FD,FM}
    times_s::Vector{Float64}
    inputs::Matrix{Float64}      # (n_inputs, n_times) known/measured exogenous inputs (e.g., terminal V, theta, f)
    x0::Vector{Float64}
    P0::Matrix{Float64}
    Q_process::Matrix{Float64}   # continuous-time spectral intensity Q_c (scaled by dt per step)
    measurements::Vector{DSEMeasurementSample}
    events::Vector{DSEEvent}
    initial_event_mode::Symbol
    initial_event_payload::Float64
end

function DSECase(;
    revision::AbstractString = "dse-v1",
    model::DSEModelSpec{FA,FD,FM},
    times_s::AbstractVector{<:Real},
    inputs::AbstractMatrix{<:Real} = zeros(Float64, 0, length(times_s)),
    x0::AbstractVector{<:Real},
    P0::AbstractMatrix{<:Real},
    Q_process::AbstractMatrix{<:Real},
    measurements::AbstractVector{DSEMeasurementSample},
    events::AbstractVector{DSEEvent} = DSEEvent[],
    initial_event_mode::Symbol = :normal,
    initial_event_payload::Real = 0.0,
) where {FA,FD,FM}
    t = Float64[Float64(v) for v in times_s]
    nt = length(t)
    nt >= 2 && all(diff(t) .> 0.0) || throw(ArgumentError("times_s must have >= 2 strictly increasing timestamps"))
    nx = length(model.state_names)
    length(x0) == nx || throw(ArgumentError("x0 length must match length(model.state_names)"))
    size(P0) == (nx, nx) && size(Q_process) == (nx, nx) ||
        throw(ArgumentError("P0 and Q_process must be (nx, nx) matrices"))
    size(inputs, 2) == nt || throw(ArgumentError("inputs must have n_times columns"))
    return DSECase{FA,FD,FM}(
        String(revision), model, t, Matrix{Float64}(inputs),
        Float64.(x0), Matrix{Float64}(P0), Matrix{Float64}(Q_process),
        collect(DSEMeasurementSample, measurements), collect(DSEEvent, events),
        initial_event_mode, Float64(initial_event_payload),
    )
end

struct DSEResult
    status::Symbol               # :converged, :failed
    failure_message::String
    method::Symbol
    revision::String
    input_signature_sha256::String
    output_digest_sha256::String
    times_s::Vector{Float64}
    state_names::Vector{String}
    algebraic_names::Vector{String}
    x_est::Matrix{Float64}       # (nx, nt)
    y_est::Matrix{Float64}       # (ny, nt) DAE-consistent algebraic states at x_est
    x_std::Matrix{Float64}       # (nx, nt) posterior standard deviations sqrt(diag(P_k|k))
    P_final::Matrix{Float64}     # (nx, nx) final posterior covariance
    nis::Vector{Float64}         # per-step normalized innovation squared
    nis_dof::Vector{Int}         # number of accepted measurement channels at each step
    missing_channel_count::Int
    rejected_outlier_count::Int
    rejected_channels_by_step::Vector{Vector{Int}}
    pmu_update_steps::Int
    scada_update_steps::Int
    min_cov_eigenvalue::Float64
end

# ---------------------------------------------------------------------------
# Built-In DAE-Consistent Equipment Model Constructors
# ---------------------------------------------------------------------------

"""
Build a DAE-consistent 4th-order flux-decay synchronous machine DSE model
(`states = [delta_rad, omega_pu, eqp_pu, pm_pu]`, `algebraic = [id_pu, iq_pu, pe_pu, qe_pu]`,
`inputs = [v_term_pu, theta_term_rad, efd_pu]`, `channels = [pe_pu, qe_pu, omega_pu, i_mag_pu]`).
Supports discrete fault/reactance events via `ev_mode === :fault_x` (`ev_payload = x_ext`).
"""
function synchronous_machine_dse_model(;
    H_s::Real = 4.5,
    D_pu::Real = 2.0,
    xd_pu::Real = 1.80,
    xdp_pu::Real = 0.30,
    xq_pu::Real = 1.70,
    Td0p_s::Real = 6.0,
    omega0_rad_s::Real = 2π * 60.0,
)
    H = Float64(H_s); D = Float64(D_pu)
    xd = Float64(xd_pu); xdp = Float64(xdp_pu); xq = Float64(xq_pu)
    Td0p = Float64(Td0p_s); w0 = Float64(omega0_rad_s)

    solve_alg = (x, u, t, ev_mode, ev_payload) -> begin
        delta, _w, eqp, _pm = x[1], x[2], x[3], x[4]
        vt, tht = u[1], u[2]
        x_ext = (ev_mode === :fault_x) ? Float64(ev_payload) : 0.0
        # Exact Park dq terminal equations: vd = vt*sin(delta - tht), vq = vt*cos(delta - tht)
        s, c = sincos(delta - tht)
        vd = vt * s
        vq = vt * c
        # Stator algebraic equations (ra = 0): vq = eqp - (xdp + x_ext)*id, vd = (xq + x_ext)*iq
        id = (eqp - vq) / (xdp + x_ext)
        iq = vd / (xq + x_ext)
        pe = vd * id + vq * iq
        qe = vq * id - vd * iq
        return Float64[id, iq, pe, qe]
    end
    rhs = (x, y, u, t, ev_mode, ev_payload) -> begin
        _delta, w, eqp, pm = x[1], x[2], x[3], x[4]
        id, _iq, pe, _qe = y[1], y[2], y[3], y[4]
        efd = u[3]
        ddelta = w0 * (w - 1.0)
        domega = (pm - pe - D * (w - 1.0)) / (2.0 * H)
        deqp   = (efd - eqp - (xd - xdp) * id) / Td0p
        dpm    = 0.0  # random-walk augmented mechanical power state
        return Float64[ddelta, domega, deqp, dpm]
    end
    meas = (x, y, u, t, ev_mode, ev_payload) -> begin
        id, iq, pe, qe = y[1], y[2], y[3], y[4]
        return Float64[pe, qe, x[2], hypot(id, iq)]
    end
    return DSEModelSpec(
        :synchronous_machine,
        ["delta_rad", "omega_pu", "eqp_pu", "pm_pu"],
        ["id_pu", "iq_pu", "pe_pu", "qe_pu"],
        ["pe_pu", "qe_pu", "omega_pu", "i_mag_pu"],
        solve_alg, rhs, meas,
    )
end

"""
Build a DAE-consistent Karlsson–Hill exponential-recovery dynamic load DSE model
(`states = [xp_pu, xq_pu]`, `algebraic = [p_load_pu, q_load_pu]`, `inputs = [v_pu]`,
`channels = [p_load_pu, q_load_pu]`).
"""
function dynamic_load_dse_model(;
    P0_pu::Real = 1.0,
    Q0_pu::Real = 0.35,
    V0_pu::Real = 1.0,
    Tp_s::Real = 0.8,
    Tq_s::Real = 0.6,
    alpha_s::Real = 0.4,
    alpha_t::Real = 2.0,
    beta_s::Real = 0.6,
    beta_t::Real = 2.2,
)
    P0 = Float64(P0_pu); Q0 = Float64(Q0_pu); V0 = Float64(V0_pu)
    Tp = Float64(Tp_s); Tq = Float64(Tq_s)
    as = Float64(alpha_s); at = Float64(alpha_t); bs = Float64(beta_s); bt = Float64(beta_t)

    solve_alg = (x, u, t, ev_mode, ev_payload) -> begin
        vr = max(0.1, u[1]) / V0
        p = x[1] + P0 * vr^at
        q = x[2] + Q0 * vr^bt
        return Float64[p, q]
    end
    rhs = (x, y, u, t, ev_mode, ev_payload) -> begin
        vr = max(0.1, u[1]) / V0
        dxp = (P0 * (vr^as - vr^at) - x[1]) / Tp
        dxq = (Q0 * (vr^bs - vr^bt) - x[2]) / Tq
        return Float64[dxp, dxq]
    end
    meas = (x, y, u, t, ev_mode, ev_payload) -> Float64[y[1], y[2]]
    return DSEModelSpec(
        :dynamic_load,
        ["xp_pu", "xq_pu"],
        ["p_load_pu", "q_load_pu"],
        ["p_load_pu", "q_load_pu"],
        solve_alg, rhs, meas,
    )
end

"""
Build a DAE-consistent grid-forming / virtual-synchronous inverter (IBR) DSE model
(`states = [theta_inv_rad, omega_inv_pu, p_filt_pu, q_filt_pu]`,
`algebraic = [p_out_pu, q_out_pu, v_ref_pu]`,
`inputs = [v_grid_pu, theta_grid_rad, p_set_pu, q_set_pu]`,
`channels = [p_out_pu, q_out_pu, omega_inv_pu]`).
"""
function ibr_dse_model(;
    H_virt_s::Real = 2.0,
    D_virt::Real = 20.0,
    x_filt_pu::Real = 0.12,
    tau_pq_s::Real = 0.05,
    k_qv::Real = 0.08,
    v0_pu::Real = 1.0,
    omega0_rad_s::Real = 2π * 60.0,
)
    Hv = Float64(H_virt_s); Dv = Float64(D_virt); xf = Float64(x_filt_pu)
    tau = Float64(tau_pq_s); kqv = Float64(k_qv); v0 = Float64(v0_pu); w0 = Float64(omega0_rad_s)

    solve_alg = (x, u, t, ev_mode, ev_payload) -> begin
        th_i, _wi, _pf, qf = x[1], x[2], x[3], x[4]
        vg, thg, _pset, qset = u[1], u[2], u[3], u[4]
        v_ref = clamp(v0 + kqv * (qset - qf), 0.8, 1.2)
        dth = th_i - thg
        s, c = sincos(dth)
        p_out = (v_ref * vg / xf) * s
        q_out = (v_ref * v_ref - v_ref * vg * c) / xf
        return Float64[p_out, q_out, v_ref]
    end
    rhs = (x, y, u, t, ev_mode, ev_payload) -> begin
        _th_i, wi, pf, qf = x[1], x[2], x[3], x[4]
        p_out, q_out = y[1], y[2]
        pset = u[3]
        dth = w0 * (wi - 1.0)
        dw  = (pset - pf - Dv * (wi - 1.0)) / (2.0 * Hv)
        dpf = (p_out - pf) / tau
        dqf = (q_out - qf) / tau
        return Float64[dth, dw, dpf, dqf]
    end
    meas = (x, y, u, t, ev_mode, ev_payload) -> Float64[y[1], y[2], x[2]]
    return DSEModelSpec(
        :ibr,
        ["theta_inv_rad", "omega_inv_pu", "p_filt_pu", "q_filt_pu"],
        ["p_out_pu", "q_out_pu", "v_ref_pu"],
        ["p_out_pu", "q_out_pu", "omega_inv_pu"],
        solve_alg, rhs, meas,
    )
end

# ---------------------------------------------------------------------------
# Backend Extension Hook & Public Entry Point
# ---------------------------------------------------------------------------

function _execute_dynamic_state_estimation(
    ::AbstractAIMORASolverBackend,
    ::DSECase,
    ::DSESettings,
)
    return SolverUnavailableResult(
        :run_dynamic_state_estimation,
        :dynamic_state_estimation,
        :unsupported_backend,
        "Active solver backend does not implement :dynamic_state_estimation.",
    )
end

"""
Execute DAE-consistent dynamic state estimation (`:ekf`, `:ukf`, or `:enkf`) over
multirate PMU/SCADA measurements with Joseph-form covariance updates, missing-sample
handling, outlier rejection/Huber inflation, and discrete event adaptation
(`REQ-DYNAMIC-STATE-ESTIMATION-001`).
"""
function run_dynamic_state_estimation(
    case::DSECase;
    settings::DSESettings = DSESettings(),
)
    if !solver_available()
        return SolverUnavailableResult(
            :run_dynamic_state_estimation,
            :dynamic_state_estimation,
            :open_core,
            "Activate a solver backend supporting :dynamic_state_estimation to run dynamic state estimation.",
        )
    end
    return _execute_dynamic_state_estimation(active_solver_backend(), case, settings)
end

end
