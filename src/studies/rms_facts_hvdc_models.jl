# ---------------------------------------------------------------------------
# Phasor FACTS and HVDC Dynamic Models (REQ-PHASOR-FACTS-HVDC-001)
# Included inside module AIMORA.RMSDynamics
#
# Families supported (all 8 canonical families):
#   Shunt (1-port at bus_from):
#     - :svc       Static Var Compensator (controlled susceptance B_svc, V^2 law)
#     - :statcom   Static Synchronous Compensator (controlled reactive current I_q, V law + DC link)
#   Series (2-port between bus_from and bus_to):
#     - :tcsc      Thyristor-Controlled Series Capacitor (controlled reactance X_tcsc in host line)
#     - :sssc      Static Synchronous Series Compensator (quadrature series voltage injection)
#   Combined / HVDC (2-port between bus_from and bus_to):
#     - :upfc      Unified Power Flow Controller (shunt VSC + series VSC + shared DC link)
#     - :lcc_hvdc  Line-Commutated Converter HVDC (rectifier alpha, inverter gamma, taps, VDCOL, commutation block)
#     - :vsc_hvdc  Two-Level VSC-HVDC point-to-point link (decoupled P/Q/V_dc + DC-link energy & losses)
#     - :mmc_hvdc  Reduced Modular Multilevel Converter HVDC (VSC-HVDC + aggregated arm submodule capacitor energy)
# ---------------------------------------------------------------------------

const SUPPORTED_FACTS_HVDC_FAMILIES = (
    :svc,
    :statcom,
    :tcsc,
    :sssc,
    :upfc,
    :lcc_hvdc,
    :vsc_hvdc,
    :mmc_hvdc,
)

"""
Common parameter provenance, ratings, controller gains, limits, and protection
specification for RMS/phasor FACTS and HVDC equipment (`REQ-PHASOR-FACTS-HVDC-001`).

- Shunt families (`:svc`, `:statcom`) attach at `bus_from` (`bus_to === nothing`).
- Series & link families (`:tcsc`, `:sssc`, `:upfc`, `:lcc_hvdc`, `:vsc_hvdc`, `:mmc_hvdc`)
  connect `bus_from` (sending/rectifier) to `bus_to` (receiving/inverter).
- Discrete states `z_block` (`0` active, `1` blocked/bypassed), `z_tap` (converter tap
  ratio multiplier, default `1.0`), and `z_pref_delta_mw` (active-power / voltage setpoint
  step offset) enable event-driven blocking, unblocking, tap changes, and mode/setpoint
  transitions with atomic rollback and checkpoint restart.
"""
struct RMSFACTSHVDCSpec
    id::String
    family::Symbol
    bus_from::String
    bus_to::Union{Nothing,String}
    mva_base::Float64
    provenance::String
    # Initial / reference setpoints (if NaN, initialized seamlessly from power flow)
    v_ref_pu::Float64
    p_ref_mw::Float64
    q_ref_from_mvar::Float64
    q_ref_to_mvar::Float64
    # Control gains and time constants
    kp::Float64
    ki::Float64
    t_act_s::Float64
    # Physical ratings & limits (on device mva_base unless noted)
    b_min_pu::Float64
    b_max_pu::Float64
    i_max_pu::Float64
    x_line_pu::Float64
    r_line_pu::Float64
    x_min_pu::Float64
    x_max_pu::Float64
    v_ser_max_pu::Float64
    # DC-link & MMC arm energy parameters
    c_dc_s::Float64        # DC-link inertia constant (2 * H_dc = C_dc * V_dc0^2 / S_base, seconds)
    r_dc_pu::Float64       # DC cable/link resistance on device base
    l_dc_s::Float64        # DC smoothing reactor time constant L_dc / Z_base (seconds)
    p_loss_pu::Float64     # Fixed no-load converter switching loss (pu)
    h_arm_s::Float64       # MMC aggregated arm submodule capacitor stored energy constant (seconds)
    k_arm_bal::Float64     # MMC arm-energy balancing gain (pu/pu)
    # LCC-HVDC specific parameters
    x_cr_pu::Float64
    x_ci_pu::Float64
    tap_r::Float64
    tap_i::Float64
    alpha_min_deg::Float64
    alpha_max_deg::Float64
    gamma_min_deg::Float64
    v_vdcol_pu::Float64
    # Protection & blocking thresholds
    v_block_pu::Float64
    v_dc_min_pu::Float64
    v_dc_max_pu::Float64
    initially_blocked::Bool
    replaces_branch_id::Union{Nothing,String}
end

function RMSFACTSHVDCSpec(;
    id::AbstractString,
    family::Symbol,
    bus_from::AbstractString,
    bus_to::Union{Nothing,AbstractString} = nothing,
    mva_base::Real = 100.0,
    provenance::AbstractString = "AIMORA.RMSDynamics.FACTSHVDC",
    v_ref_pu::Real = NaN,
    p_ref_mw::Real = NaN,
    q_ref_from_mvar::Real = 0.0,
    q_ref_to_mvar::Real = NaN,
    kp::Real = 20.0,
    ki::Real = 40.0,
    t_act_s::Real = 0.03,
    b_min_pu::Real = -1.0,
    b_max_pu::Real = 1.0,
    i_max_pu::Real = 1.20,
    x_line_pu::Real = 0.20,
    r_line_pu::Real = 0.01,
    x_min_pu::Real = -0.10,
    x_max_pu::Real = 0.05,
    v_ser_max_pu::Real = 0.15,
    c_dc_s::Real = 0.08,
    r_dc_pu::Real = 0.015,
    l_dc_s::Real = 0.03,
    p_loss_pu::Real = 0.005,
    h_arm_s::Real = 0.04,
    k_arm_bal::Real = 15.0,
    x_cr_pu::Real = 0.12,
    x_ci_pu::Real = 0.12,
    tap_r::Real = 1.0,
    tap_i::Real = 1.0,
    alpha_min_deg::Real = 5.0,
    alpha_max_deg::Real = 150.0,
    gamma_min_deg::Real = 15.0,
    v_vdcol_pu::Real = 0.75,
    v_block_pu::Real = 0.30,
    v_dc_min_pu::Real = 0.70,
    v_dc_max_pu::Real = 1.30,
    initially_blocked::Bool = false,
    replaces_branch_id::Union{Nothing,AbstractString} = nothing,
)
    return RMSFACTSHVDCSpec(
        String(id),
        family,
        String(bus_from),
        bus_to === nothing ? nothing : String(bus_to),
        Float64(mva_base),
        String(provenance),
        Float64(v_ref_pu),
        Float64(p_ref_mw),
        Float64(q_ref_from_mvar),
        Float64(q_ref_to_mvar),
        Float64(kp),
        Float64(ki),
        Float64(t_act_s),
        Float64(b_min_pu),
        Float64(b_max_pu),
        Float64(i_max_pu),
        Float64(x_line_pu),
        Float64(r_line_pu),
        Float64(x_min_pu),
        Float64(x_max_pu),
        Float64(v_ser_max_pu),
        Float64(c_dc_s),
        Float64(r_dc_pu),
        Float64(l_dc_s),
        Float64(p_loss_pu),
        Float64(h_arm_s),
        Float64(k_arm_bal),
        Float64(x_cr_pu),
        Float64(x_ci_pu),
        Float64(tap_r),
        Float64(tap_i),
        Float64(alpha_min_deg),
        Float64(alpha_max_deg),
        Float64(gamma_min_deg),
        Float64(v_vdcol_pu),
        Float64(v_block_pu),
        Float64(v_dc_min_pu),
        Float64(v_dc_max_pu),
        Bool(initially_blocked),
        replaces_branch_id === nothing ? nothing : String(replaces_branch_id),
    )
end

struct RMSFACTSHVDCInitPoint
    id::String
    family::Symbol
    bus_from::String
    bus_to::Union{Nothing,String}
    v_ref_pu::Float64
    p_from0_mw::Float64
    q_from0_mvar::Float64
    p_to0_mw::Float64
    q_to0_mvar::Float64
    v_dc0_pu::Float64
    blocked0::Bool
    limit_violations::Vector{String}
end

struct _IndexedFACTS
    spec::RMSFACTSHVDCSpec
    bus_from_idx::Int
    bus_to_idx::Int        # 0 for 1-port shunt devices
    s_ratio::Float64       # spec.mva_base / sys_base_mva
    x_offset::Int
    nx_local::Int
    z_block_idx::Int       # 0.0 active, 1.0 blocked/bypassed
    z_tap_idx::Int         # tap multiplier (default 1.0)
    z_setpoint_idx::Int    # setpoint delta (MW for series/HVDC, pu V for shunt)
    v_ref0_pu::Float64
    p_ref0_pu::Float64
    q_ref_from0_pu::Float64
    q_ref_to0_pu::Float64
    b0_pu::Float64         # initial susceptance/current/reactance/series-voltage operating point
    v_dc0_pu::Float64
    i_dc0_pu::Float64
    cos_alpha0::Float64
    cos_gamma0::Float64
    v_sd0_pu::Float64
    v_sq0_pu::Float64
end

function _facts_state_count(family::Symbol)::Int
    if family === :svc
        return 2 # [b_svc, x_vi]
    elseif family === :statcom
        return 3 # [i_q, x_vi, v_dc]
    elseif family === :tcsc
        return 2 # [x_tcsc, x_pi]
    elseif family === :sssc
        return 2 # [v_q, x_pi]
    elseif family === :upfc
        return 4 # [v_sd, v_sq, i_q_sh, v_dc]
    elseif family === :lcc_hvdc
        return 4 # [i_dc, cos_alpha, cos_gamma, x_pi]
    elseif family === :vsc_hvdc
        return 5 # [p1_st, q1_st, q2_st, v_dc, x_vdc]
    else # :mmc_hvdc
        return 7 # [p1_st, q1_st, q2_st, v_dc, x_vdc, w_arm1, w_arm2]
    end
end

function _facts_state_names(sp::RMSFACTSHVDCSpec)::Vector{String}
    p = sp.id
    if sp.family === :svc
        return ["$p.b_svc", "$p.x_vi"]
    elseif sp.family === :statcom
        return ["$p.i_q", "$p.x_vi", "$p.v_dc"]
    elseif sp.family === :tcsc
        return ["$p.x_tcsc", "$p.x_pi"]
    elseif sp.family === :sssc
        return ["$p.v_q", "$p.x_pi"]
    elseif sp.family === :upfc
        return ["$p.v_sd", "$p.v_sq", "$p.i_q_sh", "$p.v_dc"]
    elseif sp.family === :lcc_hvdc
        return ["$p.i_dc", "$p.cos_alpha", "$p.cos_gamma", "$p.x_pi"]
    elseif sp.family === :vsc_hvdc
        return ["$p.p1_pu", "$p.q1_pu", "$p.q2_pu", "$p.v_dc", "$p.x_vdc"]
    else
        return ["$p.p1_pu", "$p.q1_pu", "$p.q2_pu", "$p.v_dc", "$p.x_vdc", "$p.w_arm1", "$p.w_arm2"]
    end
end

function _facts_mass_diag(sp::RMSFACTSHVDCSpec)::Vector{Float64}
    t = sp.t_act_s
    if sp.family === :svc
        return [t, 1.0]
    elseif sp.family === :statcom
        return [t, 1.0, sp.c_dc_s]
    elseif sp.family === :tcsc
        return [t, 1.0]
    elseif sp.family === :sssc
        return [t, 1.0]
    elseif sp.family === :upfc
        return [t, t, t, sp.c_dc_s]
    elseif sp.family === :lcc_hvdc
        return [sp.l_dc_s, t, t, 1.0]
    elseif sp.family === :vsc_hvdc
        return [t, t, t, sp.c_dc_s, 1.0]
    else
        return [t, t, t, sp.c_dc_s, 1.0, sp.h_arm_s, sp.h_arm_s]
    end
end

function _is_two_port_facts(family::Symbol)::Bool
    return family !== :svc && family !== :statcom
end

# Smooth saturation clamp helper preserving C^0 continuity for Newton steps
@inline _clamp_val(v::Float64, lo::Float64, hi::Float64) = v < lo ? lo : (v > hi ? hi : v)

# Helper: project complex current (Ir, Ii) onto circular limit i_max
@inline function _limit_rect_current(Ir::Float64, Ii::Float64, i_max::Float64)
    im = hypot(Ir, Ii)
    if im > i_max && im > 0.0
        sc = i_max / im
        return (Ir * sc, Ii * sc)
    end
    return (Ir, Ii)
end

# Convert injected (P_inj, Q_inj) into rectangular current leaving device into bus:
# S_inj = V * conj(I_inj) => Ir = (P*Vr + Q*Vi)/|V|^2, Ii = (P*Vi - Q*Vr)/|V|^2
@inline function _pq_to_rect_current(P_pu::Float64, Q_pu::Float64, Vr::Float64, Vi::Float64, v_floor::Float64 = 0.15)
    v2 = max(Vr * Vr + Vi * Vi, v_floor * v_floor)
    Ir = (P_pu * Vr + Q_pu * Vi) / v2
    Ii = (P_pu * Vi - Q_pu * Vr) / v2
    return (Ir, Ii)
end

"""
Evaluate local differential equations `fx_i` and exact network KCL currents
(`kcl_from_r/i`, `kcl_to_r/i` following AIMORA KCL convention: positive leaves
bus into network, so device injection into bus contributes `-I_inj`) for any of
the 8 canonical FACTS/HVDC families.
"""
function _eval_facts_local!(
    fx_i::AbstractVector{Float64},
    fc::_IndexedFACTS,
    xi::AbstractVector{Float64},
    Vr1::Float64,
    Vi1::Float64,
    Vr2::Float64,
    Vi2::Float64,
    z_block::Float64,
    z_tap::Float64,
    z_sp_delta::Float64,
)
    sp = fc.spec
    fam = sp.family
    vm1 = hypot(Vr1, Vi1)
    vm2 = hypot(Vr2, Vi2)
    blocked = z_block > 0.5

    # Default outputs (MW / MVAr leaving device into bus_from / bus_to; >0 = injection into bus)
    kcl1_r = 0.0; kcl1_i = 0.0
    kcl2_r = 0.0; kcl2_i = 0.0
    p1_mw = 0.0; q1_mvar = 0.0
    p2_mw = 0.0; q2_mvar = 0.0
    v_dc_out = 1.0

    if fam === :svc
        b_svc = xi[1]
        x_vi  = xi[2]
        v_ref = fc.v_ref0_pu + z_sp_delta
        err_v = v_ref - vm1
        b_raw = fc.b0_pu + x_vi + sp.kp * err_v
        b_cmd = blocked ? 0.0 : _clamp_val(b_raw, sp.b_min_pu, sp.b_max_pu)
        # Anti-windup integrator
        aw = (!blocked && ((b_raw >= sp.b_min_pu && b_raw <= sp.b_max_pu) ||
              (b_raw > sp.b_max_pu && err_v < 0.0) || (b_raw < sp.b_min_pu && err_v > 0.0)))
        fx_i[1] = b_cmd - b_svc
        fx_i[2] = aw ? (sp.ki * err_v) : 0.0

        b_eff = blocked ? 0.0 : b_svc
        # Capacitive susceptance B > 0 injects Q = +B * V^2 => S_inj = V * conj(I_inj) = +j*B*|V|^2
        # => I_inj = -j * B * V = (+B*Vi, -B*Vr)
        Ir_inj =  b_eff * Vi1
        Ii_inj = -b_eff * Vr1
        kcl1_r = -fc.s_ratio * Ir_inj
        kcl1_i = -fc.s_ratio * Ii_inj
        p1_mw = (Vr1 * Ir_inj + Vi1 * Ii_inj) * sp.mva_base
        q1_mvar = (Vi1 * Ir_inj - Vr1 * Ii_inj) * sp.mva_base

    elseif fam === :statcom
        i_q  = xi[1]
        x_vi = xi[2]
        v_dc = xi[3]
        v_dc_out = v_dc
        v_ref = fc.v_ref0_pu + z_sp_delta
        err_v = v_ref - vm1
        iq_raw = fc.b0_pu + x_vi + sp.kp * err_v
        iq_cmd = blocked ? 0.0 : _clamp_val(iq_raw, -sp.i_max_pu, sp.i_max_pu)
        aw = (!blocked && ((iq_raw >= -sp.i_max_pu && iq_raw <= sp.i_max_pu) ||
              (iq_raw > sp.i_max_pu && err_v < 0.0) || (iq_raw < -sp.i_max_pu && err_v > 0.0)))
        fx_i[1] = iq_cmd - i_q
        fx_i[2] = aw ? (sp.ki * err_v) : 0.0

        # Active current i_d (positive = into converter to charge DC link) balances DC voltage
        # When blocked, converter draws zero AC current and DC voltage holds constant
        if blocked
            id_in = 0.0
            iq_eff = 0.0
            fx_i[3] = 0.0
            Ir_inj = 0.0; Ii_inj = 0.0
        else
            p_loss_eff = sp.p_loss_pu * (i_q * i_q)
            id_in = _clamp_val(5.0 * (1.0 - v_dc) + p_loss_eff / max(vm1, 0.2), -0.3 * sp.i_max_pu, 0.3 * sp.i_max_pu)
            # Align d-axis with terminal voltage phasor:
            # I_inj = (-id_in + j * iq_eff) * (V / |V|) => P_inj = -V*id_in, Q_inj = -V*iq_eff?
            # Wait: check sign! S_inj = V * conj(I_inj).
            # If I_inj = (id_inj + j*iq_inj)*(Vr + j*Vi)/vm1, then
            # S_inj = vm1 * (id_inj - j*iq_inj) => P_inj = +vm1*id_inj, Q_inj = -vm1*iq_inj!
            # So for POSITIVE reactive injection Q_inj = +vm1 * i_q, we set iq_inj = -i_q!
            # Wait: verify with Vr=V, Vi=0: I_inj = (id_inj, -i_q) => Q_inj = Vi*Ir - Vr*Ii = -V*(-i_q) = +V*i_q! Exact!
            id_inj, iq_inj_rot = _limit_rect_current(-id_in, -i_q, sp.i_max_pu)
            inv_v = vm1 > 1.0e-6 ? (1.0 / vm1) : 0.0
            ct = Vr1 * inv_v; st = Vi1 * inv_v
            Ir_inj = id_inj * ct - iq_inj_rot * st
            Ii_inj = id_inj * st + iq_inj_rot * ct
            p_ac_into_conv = -(Vr1 * Ir_inj + Vi1 * Ii_inj)
            fx_i[3] = p_ac_into_conv - p_loss_eff
        end
        kcl1_r = -fc.s_ratio * Ir_inj
        kcl1_i = -fc.s_ratio * Ii_inj
        p1_mw = (Vr1 * Ir_inj + Vi1 * Ii_inj) * sp.mva_base
        q1_mvar = (Vi1 * Ir_inj - Vr1 * Ii_inj) * sp.mva_base

    elseif fam === :tcsc
        x_tcsc = xi[1]
        x_pi   = xi[2]
        x_eff = blocked ? 0.0 : x_tcsc
        r_tot = sp.r_line_pu
        x_tot = sp.x_line_pu + x_eff
        z2 = r_tot * r_tot + x_tot * x_tot
        dvr = Vr1 - Vr2
        dvi = Vi1 - Vi2
        # Current flowing from bus_from -> bus_to on device base
        Ir12 = (r_tot * dvr + x_tot * dvi) / z2
        Ii12 = (-x_tot * dvr + r_tot * dvi) / z2
        p12_pu = Vr1 * Ir12 + Vi1 * Ii12
        q12_pu = Vi1 * Ir12 - Vr1 * Ii12
        p21_pu = -(Vr2 * Ir12 + Vi2 * Ii12)
        q21_pu = -(Vi2 * Ir12 - Vr2 * Ii12)

        # Higher P_ref requires MORE capacitive compensation (more negative X_tcsc) when P12 > 0
        p_ref = fc.p_ref0_pu + z_sp_delta / sp.mva_base
        err_p = p_ref - p12_pu
        sgn_flow = p12_pu >= 0.0 ? 1.0 : -1.0
        xc_raw = fc.b0_pu - sgn_flow * (x_pi + sp.kp * err_p)
        xc_cmd = blocked ? 0.0 : _clamp_val(xc_raw, sp.x_min_pu, sp.x_max_pu)
        aw = (!blocked && ((xc_raw >= sp.x_min_pu && xc_raw <= sp.x_max_pu) ||
              (xc_raw > sp.x_max_pu && sgn_flow * err_p > 0.0) || (xc_raw < sp.x_min_pu && sgn_flow * err_p < 0.0)))
        fx_i[1] = xc_cmd - x_tcsc
        fx_i[2] = aw ? (sp.ki * err_p) : 0.0

        # Current I12 LEAVES bus_from (+Ir12) and ENTERS bus_to (-Ir12)
        kcl1_r =  fc.s_ratio * Ir12
        kcl1_i =  fc.s_ratio * Ii12
        kcl2_r = -fc.s_ratio * Ir12
        kcl2_i = -fc.s_ratio * Ii12
        p1_mw = p12_pu * sp.mva_base; q1_mvar = q12_pu * sp.mva_base
        p2_mw = p21_pu * sp.mva_base; q2_mvar = q21_pu * sp.mva_base

    elseif fam === :sssc
        v_q  = xi[1]
        x_pi = xi[2]
        vq_eff = blocked ? 0.0 : v_q
        r_s = sp.r_line_pu
        x_s = sp.x_line_pu
        z2 = r_s * r_s + x_s * x_s
        # First compute uncompensated current direction to place V_inj strictly in quadrature to I12
        # For series reactance Z = R + jX with quadrature voltage V_inj = -j * v_q * (I / |I|),
        # exact algebraic closure: |I|*(R + j(X - v_q/|I|)) = dV  => solved cleanly in 1 closed-form step:
        # Take unit direction u_I along uncompensated current so V_inj = -j * vq_eff * u_I (purely capacitive when vq > 0)
        dvr = Vr1 - Vr2
        dvi = Vi1 - Vi2
        Ir0 = (r_s * dvr + x_s * dvi) / z2
        Ii0 = (-x_s * dvr + r_s * dvi) / z2
        im0 = hypot(Ir0, Ii0)
        # Quadrature voltage V_inj = -j * vq_eff * (Ir0 + j*Ii0) / sqrt(im0^2 + eps^2)
        # Wait: -j*(Ir0 + j*Ii0) = (Ii0 - j*Ir0)
        denom_u = sqrt(im0 * im0 + 1.0e-8)
        vinj_r =  vq_eff * (Ii0 / denom_u)
        vinj_i = -vq_eff * (Ir0 / denom_u)
        # Net voltage across series impedance: V1 - V2 - V_inj (so V_inj = -j*vq*u_I boosts current when vq > 0)
        er = dvr - vinj_r
        ei = dvi - vinj_i
        Ir12 = (r_s * er + x_s * ei) / z2
        Ii12 = (-x_s * er + r_s * ei) / z2

        p12_pu = Vr1 * Ir12 + Vi1 * Ii12
        q12_pu = Vi1 * Ir12 - Vr1 * Ii12
        p21_pu = -(Vr2 * Ir12 + Vi2 * Ii12)
        q21_pu = -(Vi2 * Ir12 - Vr2 * Ii12)

        p_ref = fc.p_ref0_pu + z_sp_delta / sp.mva_base
        err_p = p_ref - p12_pu
        vq_raw = fc.b0_pu + x_pi + sp.kp * err_p
        vq_cmd = blocked ? 0.0 : _clamp_val(vq_raw, -sp.v_ser_max_pu, sp.v_ser_max_pu)
        aw = (!blocked && ((vq_raw >= -sp.v_ser_max_pu && vq_raw <= sp.v_ser_max_pu) ||
              (vq_raw > sp.v_ser_max_pu && err_p < 0.0) || (vq_raw < -sp.v_ser_max_pu && err_p > 0.0)))
        fx_i[1] = vq_cmd - v_q
        fx_i[2] = aw ? (sp.ki * err_p) : 0.0

        kcl1_r =  fc.s_ratio * Ir12
        kcl1_i =  fc.s_ratio * Ii12
        kcl2_r = -fc.s_ratio * Ir12
        kcl2_i = -fc.s_ratio * Ii12
        p1_mw = p12_pu * sp.mva_base; q1_mvar = q12_pu * sp.mva_base
        p2_mw = p21_pu * sp.mva_base; q2_mvar = q21_pu * sp.mva_base

    elseif fam === :upfc
        v_sd   = xi[1]
        v_sq   = xi[2]
        i_q_sh = xi[3]
        v_dc   = xi[4]
        v_dc_out = v_dc

        r_s = sp.r_line_pu
        x_s = sp.x_line_pu
        z2 = r_s * r_s + x_s * x_s
        inv_v1 = vm1 > 1.0e-6 ? (1.0 / vm1) : 0.0
        ct1 = Vr1 * inv_v1; st1 = Vi1 * inv_v1

        # Series injected voltage in bus_from d-q frame: V_ser = (v_sd + j*v_sq) * exp(j*theta1)
        vs_d = blocked ? 0.0 : v_sd
        vs_q = blocked ? 0.0 : v_sq
        vs_r = vs_d * ct1 - vs_q * st1
        vs_i = vs_d * st1 + vs_q * ct1

        # Series current bus_from -> bus_to: I12 = (V1 + V_ser - V2) / Z_s
        er = Vr1 + vs_r - Vr2
        ei = Vi1 + vs_i - Vi2
        Ir12 = (r_s * er + x_s * ei) / z2
        Ii12 = (-x_s * er + r_s * ei) / z2

        # Active & reactive power delivered into receiving bus_to (positive from -> to)
        p_to_deliv = Vr2 * Ir12 + Vi2 * Ii12
        q_to_deliv = Vi2 * Ir12 - Vr2 * Ii12
        # Active power exported by series converter from DC link into AC line
        p_ser_ac = vs_r * Ir12 + vs_i * Ii12

        # Series controllers: v_sq controls P_to (for inductive line, +v_sq increases angle/P),
        # v_sd controls Q_to (+v_sd increases voltage magnitude/Q)
        p_ref = fc.p_ref0_pu + z_sp_delta / sp.mva_base
        q_ref = fc.q_ref_to0_pu
        vsd_cmd = blocked ? 0.0 : _clamp_val(fc.v_sd0_pu + 0.25 * sp.kp * (q_ref - q_to_deliv) * x_s, -sp.v_ser_max_pu, sp.v_ser_max_pu)
        vsq_cmd = blocked ? 0.0 : _clamp_val(fc.v_sq0_pu + 0.25 * sp.kp * (p_ref - p_to_deliv) * x_s, -sp.v_ser_max_pu, sp.v_ser_max_pu)
        # Circular magnitude limit on series voltage
        vsm = hypot(vsd_cmd, vsq_cmd)
        if vsm > sp.v_ser_max_pu && vsm > 0.0
            sc = sp.v_ser_max_pu / vsm
            vsd_cmd *= sc; vsq_cmd *= sc
        end
        fx_i[1] = vsd_cmd - v_sd
        fx_i[2] = vsq_cmd - v_sq

        # Shunt converter at bus_from regulates V1 and supplies p_ser_ac + loss to keep v_dc = 1.0
        iq_sh_cmd = blocked ? 0.0 : _clamp_val(fc.b0_pu + sp.kp * (fc.v_ref0_pu - vm1), -sp.i_max_pu, sp.i_max_pu)
        fx_i[3] = iq_sh_cmd - i_q_sh

        if blocked
            Ir_sh_inj = 0.0; Ii_sh_inj = 0.0
            fx_i[4] = 0.0
        else
            p_loss = sp.p_loss_pu * (vs_d^2 + vs_q^2 + i_q_sh^2)
            p_sh_into_dc = p_ser_ac + p_loss + 5.0 * (1.0 - v_dc)
            id_sh_inj = -p_sh_into_dc / max(vm1, 0.2)
            id_lim, iq_lim = _limit_rect_current(id_sh_inj, -i_q_sh, sp.i_max_pu)
            Ir_sh_inj = id_lim * ct1 - iq_lim * st1
            Ii_sh_inj = id_lim * st1 + iq_lim * ct1
            p_sh_actual_in = -(Vr1 * Ir_sh_inj + Vi1 * Ii_sh_inj)
            fx_i[4] = p_sh_actual_in - p_ser_ac - p_loss
        end

        # Net KCL at bus_from: +I12 (series leaving) - I_sh_inj (shunt entering)
        kcl1_r = fc.s_ratio * (Ir12 - Ir_sh_inj)
        kcl1_i = fc.s_ratio * (Ii12 - Ii_sh_inj)
        kcl2_r = -fc.s_ratio * Ir12
        kcl2_i = -fc.s_ratio * Ii12
        p1_mw = (Vr1 * (Ir12 - Ir_sh_inj) + Vi1 * (Ii12 - Ii_sh_inj)) * sp.mva_base
        q1_mvar = (Vi1 * (Ir12 - Ir_sh_inj) - Vr1 * (Ii12 - Ii_sh_inj)) * sp.mva_base
        p2_mw = p_to_deliv * sp.mva_base
        q2_mvar = q_to_deliv * sp.mva_base

    elseif fam === :lcc_hvdc
        i_dc      = xi[1]
        cos_alpha = xi[2]
        cos_gamma = xi[3]
        x_pi      = xi[4]

        # Automatic commutation-failure / low-voltage blocking protection if inverter voltage < v_block_pu
        auto_block = blocked || (vm2 < sp.v_block_pu)
        c_k = 3.0 * sqrt(2.0) / pi
        x_k = 3.0 / pi

        # Converter transformer taps (z_tap scales rectifier tap dynamically via :facts_tap_step)
        a_r = sp.tap_r * z_tap
        a_i = sp.tap_i
        vdr0 = c_k * a_r * vm1
        vdi0 = c_k * a_i * vm2

        ca_max = cos(deg2rad(sp.alpha_min_deg))
        ca_min = cos(deg2rad(sp.alpha_max_deg))
        cg_max = cos(deg2rad(sp.gamma_min_deg))
        cg_min = 0.2

        i_eff = auto_block ? 0.0 : max(0.0, i_dc)
        v_dr = max(0.0, vdr0 * cos_alpha - x_k * sp.x_cr_pu * i_eff)
        v_di = max(0.0, vdi0 * cos_gamma - x_k * sp.x_ci_pu * i_eff)
        v_dc_out = 0.5 * (v_dr + v_di)

        # VDCOL: linearly reduces max current order when inverter AC voltage dips below v_vdcol_pu
        vdcol_scale = vm2 >= sp.v_vdcol_pu ? 1.0 : clamp((vm2 - sp.v_block_pu) / max(sp.v_vdcol_pu - sp.v_block_pu, 0.05), 0.1, 1.0)
        p_ref = max(0.0, fc.p_ref0_pu + z_sp_delta / sp.mva_base)
        i_ord_raw = p_ref / max(v_dr, 0.3)
        i_ord = auto_block ? 0.0 : min(i_ord_raw, sp.i_max_pu * vdcol_scale)

        err_i = i_ord - i_dc
        ca_raw = fc.cos_alpha0 + x_pi + sp.kp * 0.05 * err_i
        ca_cmd = auto_block ? 0.0 : _clamp_val(ca_raw, ca_min, ca_max)
        # Inverter constant-extinction-angle (gamma_min) control, with voltage margin
        cg_cmd = auto_block ? cg_max : _clamp_val(fc.cos_gamma0, cg_min, cg_max)

        aw = (!auto_block && ((ca_raw >= ca_min && ca_raw <= ca_max) ||
              (ca_raw > ca_max && err_i < 0.0) || (ca_raw < ca_min && err_i > 0.0)))

        # DC line inductor dynamics: L_dc * dI_dc/dt = V_dr - V_di - R_dc * I_dc
        fx_i[1] = auto_block ? (-5.0 * i_dc) : (v_dr - v_di - sp.r_dc_pu * i_dc)
        fx_i[2] = ca_cmd - cos_alpha
        fx_i[3] = cg_cmd - cos_gamma
        fx_i[4] = aw ? (sp.ki * 0.05 * err_i) : 0.0

        # AC active & reactive power at rectifier (draws P_r > 0 and Q_r > 0 from bus_from)
        # and inverter (injects P_i > 0 into bus_to, draws Q_i > 0 from bus_to)
        p_r_draw = v_dr * i_eff
        p_i_inj  = v_di * i_eff
        cphi_r = vdr0 > 1.0e-6 ? clamp(v_dr / vdr0, 0.05, 0.9999) : 0.95
        cphi_i = vdi0 > 1.0e-6 ? clamp(v_di / vdi0, 0.05, 0.9999) : 0.95
        q_r_draw = p_r_draw * sqrt(1.0 - cphi_r * cphi_r) / cphi_r
        q_i_draw = p_i_inj  * sqrt(1.0 - cphi_i * cphi_i) / cphi_i

        # Convert bus injections (P_inj, Q_inj) to rectangular currents
        Ir1_inj, Ii1_inj = _pq_to_rect_current(-p_r_draw, -q_r_draw, Vr1, Vi1)
        Ir2_inj, Ii2_inj = _pq_to_rect_current( p_i_inj,  -q_i_draw, Vr2, Vi2)
        kcl1_r = -fc.s_ratio * Ir1_inj
        kcl1_i = -fc.s_ratio * Ii1_inj
        kcl2_r = -fc.s_ratio * Ir2_inj
        kcl2_i = -fc.s_ratio * Ii2_inj
        p1_mw = p_r_draw * sp.mva_base
        q1_mvar = -q_r_draw * sp.mva_base
        p2_mw = p_i_inj * sp.mva_base
        q2_mvar = -q_i_draw * sp.mva_base

    else
        # :vsc_hvdc (5 states) or :mmc_hvdc (7 states with aggregated arm submodule energy)
        is_mmc = (fam === :mmc_hvdc)
        p1_st = xi[1]
        q1_st = xi[2]
        q2_st = xi[3]
        v_dc  = xi[4]
        x_vdc = xi[5]
        v_dc_out = v_dc

        # Protection: over/under DC voltage or severe AC fault blocking
        auto_block = blocked || (v_dc < sp.v_dc_min_pu) || (v_dc > sp.v_dc_max_pu)

        p_ref = fc.p_ref0_pu + z_sp_delta / sp.mva_base
        p1_cmd = auto_block ? 0.0 : _clamp_val(p_ref, -sp.i_max_pu * max(vm1, 0.2), sp.i_max_pu * max(vm1, 0.2))
        q1_cmd = auto_block ? 0.0 : fc.q_ref_from0_pu
        q2_cmd = auto_block ? 0.0 : fc.q_ref_to0_pu

        fx_i[1] = p1_cmd - p1_st
        fx_i[2] = q1_cmd - q1_st
        fx_i[3] = q2_cmd - q2_st

        # Terminal 1 draws P1 from bus_from and injects Q1 into bus_from
        # (P_inj1 = -p1_st, Q_inj1 = q1_st)
        if auto_block
            Ir1_inj = 0.0; Ii1_inj = 0.0
            Ir2_inj = 0.0; Ii2_inj = 0.0
            p1_actual_in = 0.0
            p2_actual_out = 0.0
            fx_i[4] = 0.0
            fx_i[5] = 0.0
            if is_mmc
                fx_i[6] = 0.0
                fx_i[7] = 0.0
            end
        else
            Ir1_raw, Ii1_raw = _pq_to_rect_current(-p1_st, q1_st, Vr1, Vi1)
            Ir1_inj, Ii1_inj = _limit_rect_current(Ir1_raw, Ii1_raw, sp.i_max_pu)
            p1_actual_in = -(Vr1 * Ir1_inj + Vi1 * Ii1_inj)

            # DC-link losses: switching loss + R_dc * (P / V_dc)^2
            i_dc_est = p1_actual_in / max(v_dc, 0.3)
            p_loss = sp.p_loss_pu + sp.r_dc_pu * i_dc_est * i_dc_est

            # Terminal 2 regulates v_dc -> 1.0 pu (PI controller outputs P2 exported into bus_to)
            # If v_dc > 1.0, export MORE P2 to discharge DC link => err_vdc = v_dc - 1.0
            err_vdc = v_dc - 1.0
            p2_cmd = x_vdc + sp.kp * err_vdc
            if is_mmc
                # MMC arm capacitor energy states (w_arm1, w_arm2 normalized around 1.0 pu)
                w1 = xi[6]
                w2 = xi[7]
                # Arm energy balancing power transferred between DC link and arms
                p_arm1_in = sp.k_arm_bal * (1.0 - w1) + 0.15 * (p1_actual_in - fc.p_ref0_pu)
                p_arm2_in = sp.k_arm_bal * (1.0 - w2) - 0.15 * (p1_actual_in - fc.p_ref0_pu)
                p2_cmd_eff = p2_cmd - p_arm2_in
                Ir2_raw, Ii2_raw = _pq_to_rect_current(p2_cmd_eff, q2_st, Vr2, Vi2)
                Ir2_inj, Ii2_inj = _limit_rect_current(Ir2_raw, Ii2_raw, sp.i_max_pu)
                p2_actual_out = Vr2 * Ir2_inj + Vi2 * Ii2_inj
                # Exact total stored-energy conservation:
                # C_dc * dv_dc/dt + H_arm * dw1/dt + H_arm * dw2/dt = P1 - P2 - P_loss
                fx_i[4] = p1_actual_in - p2_actual_out - p_loss - p_arm1_in - p_arm2_in
                fx_i[5] = sp.ki * err_vdc
                fx_i[6] = p_arm1_in
                fx_i[7] = p_arm2_in
            else
                Ir2_raw, Ii2_raw = _pq_to_rect_current(p2_cmd, q2_st, Vr2, Vi2)
                Ir2_inj, Ii2_inj = _limit_rect_current(Ir2_raw, Ii2_raw, sp.i_max_pu)
                p2_actual_out = Vr2 * Ir2_inj + Vi2 * Ii2_inj
                fx_i[4] = p1_actual_in - p2_actual_out - p_loss
                fx_i[5] = sp.ki * err_vdc
            end
        end

        kcl1_r = -fc.s_ratio * Ir1_inj
        kcl1_i = -fc.s_ratio * Ii1_inj
        kcl2_r = -fc.s_ratio * Ir2_inj
        kcl2_i = -fc.s_ratio * Ii2_inj
        p1_mw = -(Vr1 * Ir1_inj + Vi1 * Ii1_inj) * sp.mva_base
        q1_mvar = (Vi1 * Ir1_inj - Vr1 * Ii1_inj) * sp.mva_base
        p2_mw = (Vr2 * Ir2_inj + Vi2 * Ii2_inj) * sp.mva_base
        q2_mvar = (Vi2 * Ir2_inj - Vr2 * Ii2_inj) * sp.mva_base
    end

    return (
        kcl1_r = kcl1_r,
        kcl1_i = kcl1_i,
        kcl2_r = kcl2_r,
        kcl2_i = kcl2_i,
        p1_mw = p1_mw,
        q1_mvar = q1_mvar,
        p2_mw = p2_mw,
        q2_mvar = q2_mvar,
        v_dc_pu = v_dc_out,
        blocked = blocked || (fam === :lcc_hvdc && vm2 < sp.v_block_pu) ||
                  ((fam === :vsc_hvdc || fam === :mmc_hvdc) && (v_dc_out < sp.v_dc_min_pu || v_dc_out > sp.v_dc_max_pu)),
    )
end

function _validate_facts_specs!(errors::Vector{String}, devices::Vector{RMSFACTSHVDCSpec}, bus_set::Set{String})
    seen = Set{String}()
    for sp in devices
        sp.id in seen && push!(errors, "duplicate FACTS/HVDC id: $(sp.id)")
        push!(seen, sp.id)
        sp.family in SUPPORTED_FACTS_HVDC_FAMILIES || push!(errors, "unsupported FACTS/HVDC family $(sp.family) on $(sp.id)")
        sp.bus_from in bus_set || push!(errors, "FACTS/HVDC $(sp.id) references unknown bus_from $(sp.bus_from)")
        if _is_two_port_facts(sp.family)
            if sp.bus_to === nothing || !(sp.bus_to in bus_set)
                push!(errors, "two-port FACTS/HVDC $(sp.id) ($(sp.family)) requires valid bus_to")
            elseif sp.bus_to == sp.bus_from
                push!(errors, "two-port FACTS/HVDC $(sp.id) bus_to must differ from bus_from")
            end
        end
        sp.mva_base > 0.0 || push!(errors, "FACTS/HVDC $(sp.id) mva_base must be positive")
        sp.t_act_s > 0.0 || push!(errors, "FACTS/HVDC $(sp.id) t_act_s must be positive")
        sp.i_max_pu > 0.0 || push!(errors, "FACTS/HVDC $(sp.id) i_max_pu must be positive")
        sp.b_min_pu <= sp.b_max_pu || push!(errors, "FACTS/HVDC $(sp.id) b_min_pu must be <= b_max_pu")
        sp.x_min_pu <= sp.x_max_pu || push!(errors, "FACTS/HVDC $(sp.id) x_min_pu must be <= x_max_pu")
        sp.c_dc_s > 0.0 || push!(errors, "FACTS/HVDC $(sp.id) c_dc_s must be positive")
        sp.l_dc_s > 0.0 || push!(errors, "FACTS/HVDC $(sp.id) l_dc_s must be positive")
        sp.h_arm_s > 0.0 || push!(errors, "FACTS/HVDC $(sp.id) h_arm_s must be positive")
    end
    return nothing
end
