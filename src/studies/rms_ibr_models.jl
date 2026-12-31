# ---------------------------------------------------------------------------
# Grid-Following (GFL) and Grid-Forming (GFM) Phasor IBR + BESS FFR Models
# (REQ-PHASOR-IBR-001 & REQ-FREQUENCY-RESPONSE-001)
# Included inside module AIMORA.RMSDynamics
# ---------------------------------------------------------------------------

const SUPPORTED_IBR_MODES = (:gfl, :gfm)
const SUPPORTED_IBR_PRIORITIES = (:active, :reactive)
const SUPPORTED_FFR_MODES = (:none, :step, :droop, :derivative, :combined)
const SUPPORTED_FFR_SENSING = (:local_pll, :shared_coi)

"""
Fast Frequency Response (FFR) and Battery Energy Storage System (BESS) control
specification. Supports `:none`, `:step`, `:droop`, `:derivative` (causal filtered
virtual inertia), and `:combined`, with explicit distinction between `:local_pll`
(individual site local frequency sensing) and `:shared_coi` (single fleet COI
feedback command).
"""
struct RMSFFRControlSpec
    mode::Symbol
    sensing::Symbol
    deadband_hz::Float64
    step_trigger_hz::Float64
    step_mw::Float64
    droop_mw_per_hz::Float64
    derivative_mws_per_hz::Float64
    df_filter_tau_s::Float64
    response_tau_s::Float64
    max_ramp_mw_per_s::Float64
    p_charge_max_mw::Float64
    p_discharge_max_mw::Float64
end

function RMSFFRControlSpec(;
    mode::Symbol = :none,
    sensing::Symbol = :local_pll,
    deadband_hz::Real = 0.015,
    step_trigger_hz::Real = 0.15,
    step_mw::Real = 0.0,
    droop_mw_per_hz::Real = 0.0,
    derivative_mws_per_hz::Real = 0.0,
    df_filter_tau_s::Real = 0.05,
    response_tau_s::Real = 0.04,
    max_ramp_mw_per_s::Real = Inf,
    p_charge_max_mw::Real = 100.0,
    p_discharge_max_mw::Real = 100.0,
)
    return RMSFFRControlSpec(
        mode,
        sensing,
        Float64(deadband_hz),
        Float64(step_trigger_hz),
        Float64(step_mw),
        Float64(droop_mw_per_hz),
        Float64(derivative_mws_per_hz),
        Float64(df_filter_tau_s),
        Float64(response_tau_s),
        Float64(max_ramp_mw_per_s),
        Float64(p_charge_max_mw),
        Float64(p_discharge_max_mw),
    )
end

"""
Reduced dynamic-phasor Inverter-Based Resource (IBR) and BESS specification
sharing physical converter ratings, current limits, LVRT, PLL/VSM gains, and
energy storage parameters across EMT and phasor representations.

- `control_mode === :gfl`: Grid-Following converter (SRF-PLL + outer P/Q/FFR +
  inner current lag + circular current saturation + LVRT reactive current support).
- `control_mode === :gfm`: Grid-Forming Virtual Synchronous Machine (P-omega
  swing/droop + Q-V droop + virtual impedance `rv_pu + j*xv_pu` + circular current limit).
- `generator_id === nothing`: Standby/storage unit attached directly to `bus`
  with zero scheduled initial active/reactive dispatch (no PF generator required).
"""
struct RMSIBRSpec
    id::String
    generator_id::Union{Nothing,String}
    bus::String
    control_mode::Symbol
    mva_base::Float64
    p_rated_mw::Float64
    energy_mwh::Float64
    soc_init::Float64
    soc_min::Float64
    soc_max::Float64
    i_max_pu::Float64
    current_priority::Symbol
    v_lvrt_pu::Float64
    k_qv_lvrt::Float64
    # GFL parameters
    kp_pll::Float64
    ki_pll::Float64
    ti_s::Float64
    v_floor_pu::Float64
    # GFM parameters
    h_vsm_s::Float64
    d_vsm_pu::Float64
    rv_pu::Float64
    xv_pu::Float64
    tv_s::Float64
    k_qv_droop::Float64
    ffr::RMSFFRControlSpec
end

function RMSIBRSpec(;
    id::AbstractString,
    generator_id::Union{Nothing,AbstractString} = nothing,
    bus::AbstractString,
    control_mode::Symbol = :gfl,
    mva_base::Real = 50.0,
    p_rated_mw::Real = mva_base,
    energy_mwh::Real = 2.0 * Float64(p_rated_mw),
    soc_init::Real = 0.50,
    soc_min::Real = 0.10,
    soc_max::Real = 0.90,
    i_max_pu::Real = 1.20,
    current_priority::Symbol = :active,
    v_lvrt_pu::Real = 0.85,
    k_qv_lvrt::Real = 2.0,
    kp_pll::Real = 30.0,
    ki_pll::Real = 200.0,
    ti_s::Real = 0.015,
    v_floor_pu::Real = 0.15,
    h_vsm_s::Real = 4.0,
    d_vsm_pu::Real = 20.0,
    rv_pu::Real = 0.02,
    xv_pu::Real = 0.15,
    tv_s::Real = 0.05,
    k_qv_droop::Real = 0.05,
    ffr::RMSFFRControlSpec = RMSFFRControlSpec(
        p_charge_max_mw = p_rated_mw,
        p_discharge_max_mw = p_rated_mw,
    ),
)
    return RMSIBRSpec(
        String(id),
        generator_id === nothing ? nothing : String(generator_id),
        String(bus),
        control_mode,
        Float64(mva_base),
        Float64(p_rated_mw),
        Float64(energy_mwh),
        Float64(soc_init),
        Float64(soc_min),
        Float64(soc_max),
        Float64(i_max_pu),
        current_priority,
        Float64(v_lvrt_pu),
        Float64(k_qv_lvrt),
        Float64(kp_pll),
        Float64(ki_pll),
        Float64(ti_s),
        Float64(v_floor_pu),
        Float64(h_vsm_s),
        Float64(d_vsm_pu),
        Float64(rv_pu),
        Float64(xv_pu),
        Float64(tv_s),
        Float64(k_qv_droop),
        ffr,
    )
end

struct RMSIBRInitPoint
    id::String
    bus::String
    control_mode::Symbol
    theta0_rad::Float64
    p0_mw::Float64
    q0_mvar::Float64
    soc0::Float64
    e_vsm0_pu::Float64
    limit_violations::Vector{String}
end

struct _IndexedIBR
    spec::RMSIBRSpec
    bus_idx::Int
    s_ratio::Float64
    x_offset::Int
    nx_local::Int
    p0_pu::Float64
    q0_pu::Float64
    e_ref_pu::Float64
end

_ibr_state_count(sp::RMSIBRSpec)::Int = sp.control_mode === :gfl ? 7 : 6

function _ibr_soc_headroom_weights(sp::RMSIBRSpec, soc::Float64)
    # Tight C^1 BMS boundary taper (0.2% SoC): delivers full rated power up to
    # soc_min + dsoc_band, then smoothly gates terminal discharge to exact 0 at soc_min
    # without lag-induced overshoot below soc_min or above soc_max.
    dsoc_band = min(0.002, 0.05 * (sp.soc_max - sp.soc_min))
    u_dis = clamp((soc - sp.soc_min) / dsoc_band, 0.0, 1.0)
    u_chg = clamp((sp.soc_max - soc) / dsoc_band, 0.0, 1.0)
    w_dis = u_dis * u_dis * (3.0 - 2.0 * u_dis)
    w_chg = u_chg * u_chg * (3.0 - 2.0 * u_chg)
    return (w_dis, w_chg)
end

function _ibr_ffr_unclamped_mw(
    ffr::RMSFFRControlSpec,
    df_hz::Float64,
    df_dt_hz_s::Float64,
)::Float64
    ffr.mode === :none && return 0.0
    db = ffr.deadband_hz
    df_db = abs(df_hz) <= db ? 0.0 : (df_hz > 0.0 ? df_hz - db : df_hz + db)
    p_req = 0.0
    if ffr.mode === :droop || ffr.mode === :combined
        p_req += -ffr.droop_mw_per_hz * df_db
    end
    if ffr.mode === :derivative || ffr.mode === :combined
        p_req += -ffr.derivative_mws_per_hz * df_dt_hz_s
    end
    if (ffr.mode === :step || ffr.mode === :combined) && ffr.step_mw != 0.0
        # Smooth 2 mHz activation around step_trigger_hz for C^inf Newton convergence
        trig = ffr.step_trigger_hz
        w_under = 0.5 * (1.0 + tanh((-df_hz - trig) / 0.002))
        w_over  = 0.5 * (1.0 + tanh((df_hz - trig) / 0.002))
        p_req += ffr.step_mw * (w_under - w_over)
    end
    return p_req
end

function _ibr_ffr_request_mw(
    sp::RMSIBRSpec,
    df_hz::Float64,
    df_dt_hz_s::Float64,
    soc::Float64,
)::Float64
    ffr = sp.ffr
    ffr.mode === :none && return 0.0
    p_req = _ibr_ffr_unclamped_mw(ffr, df_hz, df_dt_hz_s)
    w_dis, w_chg = _ibr_soc_headroom_weights(sp, soc)
    return clamp(p_req, -ffr.p_charge_max_mw * w_chg, ffr.p_discharge_max_mw * w_dis)
end

"""
Closed-loop fleet FFR coordinator for `:shared_coi` BESS sites. Sums the fleet
command across all active `:shared_coi` sites and allocates it via exact
capacity-weighted water-filling subject to each site's instantaneous power and
timewise SoC headroom limits `[p_min_i, p_max_i]`. Under symmetric non-saturated
conditions this equals proportional allocation; when any site saturates by power
or SoC depletion, unmet fleet demand is redistributed to unsaturated sites.
"""
function _compute_fleet_ffr_dispatch(
    ibrs::Vector{_IndexedIBR},
    x_loc::AbstractVector{Float64},
    omega_coi_pu::Float64,
    freq_hz::Float64,
)::Vector{Float64}
    n = length(ibrs)
    alloc = fill(NaN, n)
    fleet_idx = Int[]
    for i in 1:n
        ffr = ibrs[i].spec.ffr
        if ffr.sensing === :shared_coi && ffr.mode !== :none
            push!(fleet_idx, i)
        end
    end
    isempty(fleet_idx) && return alloc

    m = length(fleet_idx)
    p_min = Vector{Float64}(undef, m)
    p_max = Vector{Float64}(undef, m)
    weights = Vector{Float64}(undef, m)
    p_tot = 0.0
    df_hz = freq_hz * (omega_coi_pu - 1.0)
    @inbounds for (k, ii) in enumerate(fleet_idx)
        ib = ibrs[ii]
        sp = ib.spec
        ffr = sp.ffr
        x_df = sp.control_mode === :gfl ? x_loc[ib.x_offset + 5] : x_loc[ib.x_offset + 4]
        soc  = sp.control_mode === :gfl ? x_loc[ib.x_offset + 7] : x_loc[ib.x_offset + 6]
        df_dt = (df_hz - x_df) / ffr.df_filter_tau_s
        p_tot += _ibr_ffr_unclamped_mw(ffr, df_hz, df_dt)
        w_dis, w_chg = _ibr_soc_headroom_weights(sp, soc)
        p_max[k] = ffr.p_discharge_max_mw * w_dis
        p_min[k] = -ffr.p_charge_max_mw * w_chg
        weights[k] = max(sp.p_rated_mw, 1.0e-6)
    end

    # Clamp total fleet demand to aggregate physically deliverable fleet envelope
    p_tot_clamped = clamp(p_tot, sum(p_min), sum(p_max))
    free = fill(true, m)
    p_site = zeros(Float64, m)
    p_rem = p_tot_clamped
    for _ in 1:(m + 1)
        w_sum = 0.0
        @inbounds for k in 1:m
            free[k] && (w_sum += weights[k])
        end
        w_sum <= 0.0 && break
        any_clamped = false
        @inbounds for k in 1:m
            free[k] || continue
            cand = p_rem * (weights[k] / w_sum)
            if cand >= p_max[k]
                p_site[k] = p_max[k]
                p_rem -= p_max[k]
                free[k] = false
                any_clamped = true
            elseif cand <= p_min[k]
                p_site[k] = p_min[k]
                p_rem -= p_min[k]
                free[k] = false
                any_clamped = true
            else
                p_site[k] = cand
            end
        end
        any_clamped || break
    end
    @inbounds for (k, ii) in enumerate(fleet_idx)
        alloc[ii] = p_site[k]
    end
    return alloc
end

function _project_ibr_current(id_cmd::Float64, iq_cmd::Float64, i_max::Float64, priority::Symbol)
    imag = hypot(id_cmd, iq_cmd)
    imag <= i_max && return (id_cmd, iq_cmd)
    if priority === :reactive
        iq_lim = clamp(iq_cmd, -i_max, i_max)
        id_avail = sqrt(max(0.0, i_max * i_max - iq_lim * iq_lim))
        id_lim = clamp(id_cmd, -id_avail, id_avail)
        return (id_lim, iq_lim)
    else
        # Active-power priority
        id_lim = clamp(id_cmd, -i_max, i_max)
        iq_avail = sqrt(max(0.0, i_max * i_max - id_lim * id_lim))
        iq_lim = clamp(iq_cmd, -iq_avail, iq_avail)
        return (id_lim, iq_lim)
    end
end

function _eval_ibr_local!(
    fx_i::AbstractVector{Float64},
    ib::_IndexedIBR,
    xi::AbstractVector{Float64},
    Vr::Float64,
    Vi::Float64,
    omega_coi_pu::Float64,
    freq_hz::Float64,
    omega_s::Float64;
    p_req_override_mw::Float64 = NaN,
)
    sp = ib.spec
    ffr = sp.ffr
    vmag = hypot(Vr, Vi)
    v_ang = atan(Vi, Vr)

    if sp.control_mode === :gfl
        theta_pll = xi[1]
        omega_pll = xi[2]
        id_st = xi[3]
        iq_st = xi[4]
        x_df = xi[5]
        p_ffr_mw = xi[6]
        soc = xi[7]

        w_dis, w_chg = _ibr_soc_headroom_weights(sp, soc)
        omega_meas = ffr.sensing === :shared_coi ? omega_coi_pu : omega_pll
        df_hz = freq_hz * (omega_meas - 1.0)
        df_dt = (df_hz - x_df) / ffr.df_filter_tau_s
        p_req_mw = isnan(p_req_override_mw) ? _ibr_ffr_request_mw(sp, df_hz, df_dt, soc) :
            clamp(p_req_override_mw, -ffr.p_charge_max_mw * w_chg, ffr.p_discharge_max_mw * w_dis)

        # Gate actuator FFR output by instantaneous SoC availability (prevents lag overshoot)
        p_ffr_eff = p_ffr_mw >= 0.0 ? (p_ffr_mw * w_dis) : (p_ffr_mw * w_chg)

        # Total power commands on IBR mva_base
        p_cmd_pu = ib.p0_pu + p_ffr_eff / sp.mva_base
        q_cmd_pu = ib.q0_pu
        # LVRT reactive current support when voltage dips below v_lvrt_pu
        dq_lvrt_iq = vmag < sp.v_lvrt_pu ? (-sp.k_qv_lvrt * (sp.v_lvrt_pu - vmag)) : 0.0

        v_eff = max(vmag, sp.v_floor_pu)
        id_raw = p_cmd_pu / v_eff
        iq_raw = -q_cmd_pu / v_eff + dq_lvrt_iq
        id_cmd, iq_cmd = _project_ibr_current(id_raw, iq_raw, sp.i_max_pu, sp.current_priority)

        # PLL dynamics tracking bus angle
        ang_err = sin(v_ang - theta_pll)
        fx_i[1] = omega_s * (omega_pll - 1.0) + sp.kp_pll * ang_err
        fx_i[2] = (sp.ki_pll / omega_s) * ang_err
        # Inner current loop lags (mass = ti_s)
        fx_i[3] = id_cmd - id_st
        fx_i[4] = iq_cmd - iq_st
        # Causal df/dt washout filter (mass = df_filter_tau_s)
        fx_i[5] = df_hz - x_df
        # FFR actuator lag with optional ramp limit (mass = response_tau_s)
        rhs_ffr = p_req_mw - p_ffr_mw
        if isfinite(ffr.max_ramp_mw_per_s)
            max_delta = ffr.max_ramp_mw_per_s * ffr.response_tau_s
            rhs_ffr = clamp(rhs_ffr, -max_delta, max_delta)
        end
        fx_i[6] = rhs_ffr

        # BMS terminal active-current gate ensures exact energy conservation AND zero SoC violation under lag
        id0 = ib.p0_pu / v_eff
        did_st = id_st - id0
        id_eff = did_st >= 0.0 ? (id0 + did_st * w_dis) : (id0 + did_st * w_chg)

        # Network current injection in rectangular (r, i) frame
        st, ct = sincos(theta_pll)
        Ir_m = id_eff * ct - iq_st * st
        Ii_m = id_eff * st + iq_st * ct
        p_deliv_mw = (Vr * Ir_m + Vi * Ii_m) * sp.mva_base
        q_deliv_mvar = (Vi * Ir_m - Vr * Ii_m) * sp.mva_base
        # SoC tracks exact terminal deviation energy from scheduled dispatch (mass = 3600 * energy_mwh)
        fx_i[7] = -(p_deliv_mw - ib.p0_pu * sp.mva_base)

        return (
            kcl_r = -ib.s_ratio * Ir_m,
            kcl_i = -ib.s_ratio * Ii_m,
            p_req_mw = p_req_mw,
            p_deliv_mw = p_deliv_mw,
            q_deliv_mvar = q_deliv_mvar,
            i_mag_pu = hypot(id_eff, iq_st),
            soc = soc,
        )
    else
        # Grid-Forming (GFM) Virtual Synchronous Machine with virtual impedance & current limit
        theta_v = xi[1]
        omega_v = xi[2]
        ev = xi[3]
        x_df = xi[4]
        p_ffr_mw = xi[5]
        soc = xi[6]

        w_dis, w_chg = _ibr_soc_headroom_weights(sp, soc)
        omega_meas = ffr.sensing === :shared_coi ? omega_coi_pu : omega_v
        df_hz = freq_hz * (omega_meas - 1.0)
        df_dt = (df_hz - x_df) / ffr.df_filter_tau_s
        p_req_mw = isnan(p_req_override_mw) ? _ibr_ffr_request_mw(sp, df_hz, df_dt, soc) :
            clamp(p_req_override_mw, -ffr.p_charge_max_mw * w_chg, ffr.p_discharge_max_mw * w_dis)
        p_ffr_eff = p_ffr_mw >= 0.0 ? (p_ffr_mw * w_dis) : (p_ffr_mw * w_chg)

        st, ct = sincos(theta_v)
        er = ev * ct
        ei = ev * st
        det_z = sp.rv_pu^2 + sp.xv_pu^2
        dr = er - Vr
        di = ei - Vi
        Ir_raw = (sp.rv_pu * dr + sp.xv_pu * di) / det_z
        Ii_raw = (-sp.xv_pu * dr + sp.rv_pu * di) / det_z
        imag_raw = hypot(Ir_raw, Ii_raw)
        scale_i = imag_raw > sp.i_max_pu ? (sp.i_max_pu / imag_raw) : 1.0
        Ir_m = Ir_raw * scale_i
        Ii_m = Ii_raw * scale_i

        # Gate active component of terminal current on BMS SoC exhaustion while preserving voltage/reactive support
        Pe_raw = Vr * Ir_m + Vi * Ii_m
        Qe_raw = Vi * Ir_m - Vr * Ii_m
        dP_raw = Pe_raw - ib.p0_pu
        if (dP_raw > 0.0 && w_dis < 1.0) || (dP_raw < 0.0 && w_chg < 1.0)
            w_act = dP_raw >= 0.0 ? w_dis : w_chg
            Pe_eff = ib.p0_pu + dP_raw * w_act
            v2 = max(Vr * Vr + Vi * Vi, 1.0e-8)
            Ir_m = (Pe_eff * Vr + Qe_raw * Vi) / v2
            Ii_m = (Pe_eff * Vi - Qe_raw * Vr) / v2
        end

        Pe_pu = Vr * Ir_m + Vi * Ii_m
        Qe_pu = Vi * Ir_m - Vr * Ii_m
        p_cmd_pu = ib.p0_pu + p_ffr_eff / sp.mva_base

        # VSM swing + Q-V voltage loop
        fx_i[1] = omega_s * (omega_v - 1.0)
        fx_i[2] = p_cmd_pu - Pe_pu - sp.d_vsm_pu * (omega_v - 1.0)
        fx_i[3] = ib.e_ref_pu + sp.k_qv_droop * (ib.q0_pu - Qe_pu) - ev
        fx_i[4] = df_hz - x_df
        rhs_ffr = p_req_mw - p_ffr_mw
        if isfinite(ffr.max_ramp_mw_per_s)
            max_delta = ffr.max_ramp_mw_per_s * ffr.response_tau_s
            rhs_ffr = clamp(rhs_ffr, -max_delta, max_delta)
        end
        fx_i[5] = rhs_ffr
        p_deliv_mw = Pe_pu * sp.mva_base
        q_deliv_mvar = Qe_pu * sp.mva_base
        fx_i[6] = -(p_deliv_mw - ib.p0_pu * sp.mva_base)

        return (
            kcl_r = -ib.s_ratio * Ir_m,
            kcl_i = -ib.s_ratio * Ii_m,
            p_req_mw = p_req_mw,
            p_deliv_mw = p_deliv_mw,
            q_deliv_mvar = q_deliv_mvar,
            i_mag_pu = hypot(Ir_m, Ii_m),
            soc = soc,
        )
    end
end

function _validate_ibr_specs!(errors::Vector{String}, ibrs::Vector{RMSIBRSpec}, bus_set::Set{String}, gen_set::Set{String})
    seen = Set{String}()
    for sp in ibrs
        sp.id in seen && push!(errors, "duplicate IBR id: $(sp.id)")
        push!(seen, sp.id)
        sp.bus in bus_set || push!(errors, "IBR $(sp.id) references unknown bus $(sp.bus)")
        if sp.generator_id !== nothing
            sp.generator_id in gen_set || push!(errors, "IBR $(sp.id) references unknown generator_id $(sp.generator_id)")
        end
        sp.control_mode in SUPPORTED_IBR_MODES || push!(errors, "unsupported IBR control_mode $(sp.control_mode) on $(sp.id)")
        sp.current_priority in SUPPORTED_IBR_PRIORITIES || push!(errors, "unsupported current_priority $(sp.current_priority) on $(sp.id)")
        sp.mva_base > 0.0 || push!(errors, "IBR $(sp.id) mva_base must be positive")
        sp.p_rated_mw > 0.0 || push!(errors, "IBR $(sp.id) p_rated_mw must be positive")
        sp.energy_mwh > 0.0 || push!(errors, "IBR $(sp.id) energy_mwh must be positive")
        (0.0 <= sp.soc_min < sp.soc_max <= 1.0) || push!(errors, "IBR $(sp.id) SoC bounds must satisfy 0 <= soc_min < soc_max <= 1")
        (sp.soc_min <= sp.soc_init <= sp.soc_max) || push!(errors, "IBR $(sp.id) soc_init outside [soc_min, soc_max]")
        sp.i_max_pu > 0.0 || push!(errors, "IBR $(sp.id) i_max_pu must be positive")
        sp.ffr.mode in SUPPORTED_FFR_MODES || push!(errors, "unsupported FFR mode $(sp.ffr.mode) on $(sp.id)")
        sp.ffr.sensing in SUPPORTED_FFR_SENSING || push!(errors, "unsupported FFR sensing $(sp.ffr.sensing) on $(sp.id)")
        (sp.ffr.df_filter_tau_s > 0.0 && sp.ffr.response_tau_s > 0.0) || push!(errors, "IBR $(sp.id) FFR time constants must be positive")
    end
    return nothing
end
