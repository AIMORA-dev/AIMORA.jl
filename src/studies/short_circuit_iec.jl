module IECShortCircuitStudy

using SHA
using ..FaultDuty
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                _solver_unavailable_result

export IEC_SHORT_CIRCUIT_CONTRACT_VERSION,
       IEC_60909_STANDARD_ID,
       IEC_60909_EDITION,
       IECBusSpec,
       IECExternalGridSpec,
       IECLineSpec,
       IECTransformer2WSpec,
       IECTransformer3WSpec,
       IECGeneratorSpec,
       IECPowerStationUnitSpec,
       IECMotorSpec,
       IECConverterIBRSpec,
       IECEquipmentRatingSpec,
       IECShortCircuitCase,
       IECShortCircuitSettings,
       iec_voltage_factor,
       iec_transformer_kt,
       iec_generator_kg,
       iec_power_station_unit_ks,
       iec_kappa,
       validate_iec_short_circuit_case,
       iec_short_circuit_signature,
       run_iec_short_circuit

const IEC_SHORT_CIRCUIT_CONTRACT_VERSION = v"0.1.0"
const IEC_60909_STANDARD_ID = "IEC 60909-0:2016"
const IEC_60909_EDITION = "Edition 2.0 (2016-01)"

"""
    IECBusSpec

Bus specification for an IEC 60909-0:2016 short-circuit network.
- `lv_tolerance`: `:lv_10pct` (default IEC 60038 +10%, `c_max = 1.10`) or `:lv_6pct` (`c_max = 1.05`) for `nominal_kv <= 1.0`.
- `c_override`: optional explicit voltage factor overriding IEC 60909-0 Table 1.
"""
struct IECBusSpec
    id::String
    nominal_kv::Float64
    lv_tolerance::Symbol
    c_override::Union{Nothing, Float64}

    function IECBusSpec(
        id::AbstractString,
        nominal_kv::Real;
        lv_tolerance::Symbol = :lv_10pct,
        c_override::Union{Nothing, Real} = nothing,
    )
        isempty(strip(id)) && throw(ArgumentError("bus id must be non-empty"))
        kv = Float64(nominal_kv)
        (isfinite(kv) && kv > 0.0) || throw(ArgumentError("nominal_kv must be finite and positive"))
        lv_tolerance in (:lv_10pct, :lv_6pct) ||
            throw(ArgumentError("lv_tolerance must be :lv_10pct or :lv_6pct"))
        co = c_override === nothing ? nothing : Float64(c_override)
        if co !== nothing && !(isfinite(co) && co > 0.0)
            throw(ArgumentError("c_override must be finite and positive"))
        end
        return new(String(id), kv, lv_tolerance, co)
    end
end

"""
    IECExternalGridSpec

Network feeder (external grid) per IEC 60909-0:2016 §3.2.
Specified by maximum/minimum initial short-circuit power `sk_max_mva` / `sk_min_mva`,
`r_over_x`, and zero-sequence ratios `r0_over_x1`, `x0_over_x1` (or `z0_over_z1`).
"""
struct IECExternalGridSpec
    id::String
    bus_id::String
    sk_max_mva::Float64
    sk_min_mva::Float64
    r_over_x::Float64
    r_over_x_min::Float64
    z2_over_z1::Float64
    r0_over_x1::Float64
    x0_over_x1::Float64
    c_grid_max::Union{Nothing, Float64}
    c_grid_min::Union{Nothing, Float64}

    function IECExternalGridSpec(
        id::AbstractString,
        bus_id::AbstractString;
        sk_max_mva::Real,
        sk_min_mva::Real = sk_max_mva,
        r_over_x::Real = 0.1,
        r_over_x_min::Real = r_over_x,
        z2_over_z1::Real = 1.0,
        r0_over_x1::Real = r_over_x,
        x0_over_x1::Real = 1.0,
        c_grid_max::Union{Nothing, Real} = nothing,
        c_grid_min::Union{Nothing, Real} = nothing,
    )
        isempty(strip(id)) && throw(ArgumentError("external grid id must be non-empty"))
        isempty(strip(bus_id)) && throw(ArgumentError("external grid bus_id must be non-empty"))
        skmax = Float64(sk_max_mva)
        skmin = Float64(sk_min_mva)
        (isfinite(skmax) && skmax > 0.0) || throw(ArgumentError("sk_max_mva must be > 0"))
        (isfinite(skmin) && skmin > 0.0 && skmin <= skmax + 1e-9) ||
            throw(ArgumentError("sk_min_mva must satisfy 0 < sk_min_mva <= sk_max_mva"))
        rx = Float64(r_over_x)
        rxmin = Float64(r_over_x_min)
        (isfinite(rx) && rx >= 0.0) || throw(ArgumentError("r_over_x must be >= 0"))
        (isfinite(rxmin) && rxmin >= 0.0) || throw(ArgumentError("r_over_x_min must be >= 0"))
        z2z1 = Float64(z2_over_z1)
        (isfinite(z2z1) && z2z1 > 0.0) || throw(ArgumentError("z2_over_z1 must be > 0"))
        r0x1 = Float64(r0_over_x1)
        x0x1 = Float64(x0_over_x1)
        (isfinite(r0x1) && r0x1 >= 0.0) || throw(ArgumentError("r0_over_x1 must be >= 0"))
        (isfinite(x0x1) && x0x1 >= 0.0) || throw(ArgumentError("x0_over_x1 must be >= 0"))
        cgmax = c_grid_max === nothing ? nothing : Float64(c_grid_max)
        cgmin = c_grid_min === nothing ? nothing : Float64(c_grid_min)
        return new(
            String(id), String(bus_id), skmax, skmin, rx, rxmin,
            z2z1, r0x1, x0x1, cgmax, cgmin,
        )
    end
end

"""
    IECLineSpec

Overhead line or underground cable per IEC 60909-0:2016 §3.5.
Impedances `r1_ohm`, `x1_ohm`, `r0_ohm`, `x0_ohm` are total series ohms at 20 C
(at the bus nominal voltage of `from_bus`). For `:min_fault`, conductor
resistance scales with `min_fault_temp_c` using `alpha_temp_per_c` (0.004/K Cu/Al).
"""
struct IECLineSpec
    id::String
    from_bus::String
    to_bus::String
    r1_ohm::Float64
    x1_ohm::Float64
    r0_ohm::Float64
    x0_ohm::Float64
    min_fault_temp_c::Float64
    alpha_temp_per_c::Float64
    in_service::Bool

    function IECLineSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r1_ohm::Real,
        x1_ohm::Real,
        r0_ohm::Real = 3.0 * r1_ohm,
        x0_ohm::Real = 3.0 * x1_ohm,
        min_fault_temp_c::Real = 80.0,
        alpha_temp_per_c::Real = 0.004,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("line id must be non-empty"))
        r1 = Float64(r1_ohm); x1 = Float64(x1_ohm)
        r0 = Float64(r0_ohm); x0 = Float64(x0_ohm)
        (isfinite(r1) && r1 >= 0.0 && isfinite(x1) && x1 >= 0.0 && (r1 > 0.0 || x1 > 0.0)) ||
            throw(ArgumentError("line $id must have non-negative, non-zero positive-sequence impedance"))
        (isfinite(r0) && r0 >= 0.0 && isfinite(x0) && x0 >= 0.0) ||
            throw(ArgumentError("line $id zero-sequence impedance must be non-negative"))
        temp = Float64(min_fault_temp_c)
        alpha = Float64(alpha_temp_per_c)
        (isfinite(temp) && temp >= -50.0 && temp <= 300.0) ||
            throw(ArgumentError("min_fault_temp_c out of range"))
        (isfinite(alpha) && alpha >= 0.0) || throw(ArgumentError("alpha_temp_per_c must be >= 0"))
        return new(String(id), String(from_bus), String(to_bus), r1, x1, r0, x0, temp, alpha, in_service)
    end
end

"""
    IECTransformer2WSpec

Two-winding network transformer per IEC 60909-0:2016 §3.3 with exact correction
factor `K_T = 0.95 * c_max / (1 + 0.6 * x_T)` and vector-group zero-sequence
winding topology (`:YNyn`, `:YNd`, `:Dyn`, `:Dd`, `:Yyn`, `:YNy`, `:Yd`, `:Dy`).
"""
struct IECTransformer2WSpec
    id::String
    hv_bus::String
    lv_bus::String
    sn_mva::Float64
    uhv_kv::Float64
    ulv_kv::Float64
    ukr_pct::Float64
    urr_pct::Float64
    vector_group::Symbol
    r0_over_r1::Float64
    x0_over_x1::Float64
    zn_hv_ohm::ComplexF64
    zn_lv_ohm::ComplexF64
    apply_kt::Bool
    in_service::Bool

    function IECTransformer2WSpec(
        id::AbstractString,
        hv_bus::AbstractString,
        lv_bus::AbstractString;
        sn_mva::Real,
        uhv_kv::Real,
        ulv_kv::Real,
        ukr_pct::Real,
        urr_pct::Real = 0.0,
        vector_group::Symbol = :YNd,
        r0_over_r1::Real = 1.0,
        x0_over_x1::Real = 1.0,
        zn_hv_ohm::Number = 0.0 + 0.0im,
        zn_lv_ohm::Number = 0.0 + 0.0im,
        apply_kt::Bool = true,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("transformer id must be non-empty"))
        sn = Float64(sn_mva); uhv = Float64(uhv_kv); ulv = Float64(ulv_kv)
        ukr = Float64(ukr_pct); urr = Float64(urr_pct)
        (isfinite(sn) && sn > 0.0) || throw(ArgumentError("sn_mva must be > 0"))
        (isfinite(uhv) && uhv > 0.0 && isfinite(ulv) && ulv > 0.0) ||
            throw(ArgumentError("uhv_kv and ulv_kv must be > 0"))
        (isfinite(ukr) && ukr > 0.0 && isfinite(urr) && urr >= 0.0 && urr <= ukr) ||
            throw(ArgumentError("transformer $id must satisfy 0 <= urr_pct <= ukr_pct and ukr_pct > 0"))
        vector_group in (:YNyn, :YNd, :Dyn, :Dd, :Yyn, :YNy, :Yd, :Dy) ||
            throw(ArgumentError("unsupported vector_group: $vector_group"))
        r0r1 = Float64(r0_over_r1); x0x1 = Float64(x0_over_x1)
        (isfinite(r0r1) && r0r1 >= 0.0 && isfinite(x0x1) && x0x1 > 0.0) ||
            throw(ArgumentError("transformer $id zero-sequence ratios invalid"))
        znhv = ComplexF64(zn_hv_ohm); znlv = ComplexF64(zn_lv_ohm)
        (real(znhv) >= 0.0 && real(znlv) >= 0.0) ||
            throw(ArgumentError("neutral grounding resistance must be >= 0"))
        return new(
            String(id), String(hv_bus), String(lv_bus), sn, uhv, ulv, ukr, urr,
            vector_group, r0r1, x0x1, znhv, znlv, apply_kt, in_service,
        )
    end
end

"""
    IECTransformer3WSpec

Three-winding network transformer per IEC 60909-0:2016 §3.3.2 & §3.3.3 Eq. (14).
Pairwise short-circuit voltages `ukr_hm_pct`, `ukr_hl_pct`, `ukr_ml_pct` are
referred to pairwise reference ratings `sn_hm_mva`, `sn_hl_mva`, `sn_ml_mva`,
corrected by pairwise `K_T` factors before conversion to the star equivalent.
Winding connections `conn_h`, `conn_m`, `conn_l` are each `:YN`, `:Y`, or `:D`.
"""
struct IECTransformer3WSpec
    id::String
    hv_bus::String
    mv_bus::String
    lv_bus::String
    sn_hm_mva::Float64
    sn_hl_mva::Float64
    sn_ml_mva::Float64
    ukr_hm_pct::Float64
    urr_hm_pct::Float64
    ukr_hl_pct::Float64
    urr_hl_pct::Float64
    ukr_ml_pct::Float64
    urr_ml_pct::Float64
    conn_h::Symbol
    conn_m::Symbol
    conn_l::Symbol
    zn_h_ohm::ComplexF64
    zn_m_ohm::ComplexF64
    zn_l_ohm::ComplexF64
    x0_over_x1::Float64
    apply_kt::Bool
    in_service::Bool

    function IECTransformer3WSpec(
        id::AbstractString,
        hv_bus::AbstractString,
        mv_bus::AbstractString,
        lv_bus::AbstractString;
        sn_hm_mva::Real,
        sn_hl_mva::Real = sn_hm_mva,
        sn_ml_mva::Real = sn_hl_mva,
        ukr_hm_pct::Real,
        urr_hm_pct::Real = 0.0,
        ukr_hl_pct::Real,
        urr_hl_pct::Real = 0.0,
        ukr_ml_pct::Real,
        urr_ml_pct::Real = 0.0,
        conn_h::Symbol = :YN,
        conn_m::Symbol = :YN,
        conn_l::Symbol = :D,
        zn_h_ohm::Number = 0.0 + 0.0im,
        zn_m_ohm::Number = 0.0 + 0.0im,
        zn_l_ohm::Number = 0.0 + 0.0im,
        x0_over_x1::Real = 1.0,
        apply_kt::Bool = true,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("3W transformer id must be non-empty"))
        for c in (conn_h, conn_m, conn_l)
            c in (:YN, :Y, :D) || throw(ArgumentError("winding connection must be :YN, :Y, or :D"))
        end
        for (s, u, r) in (
            (sn_hm_mva, ukr_hm_pct, urr_hm_pct),
            (sn_hl_mva, ukr_hl_pct, urr_hl_pct),
            (sn_ml_mva, ukr_ml_pct, urr_ml_pct),
        )
            (Float64(s) > 0.0 && Float64(u) > 0.0 && Float64(r) >= 0.0 && Float64(r) <= Float64(u)) ||
                throw(ArgumentError("3W transformer $id has invalid rating/impedance pair"))
        end
        return new(
            String(id), String(hv_bus), String(mv_bus), String(lv_bus),
            Float64(sn_hm_mva), Float64(sn_hl_mva), Float64(sn_ml_mva),
            Float64(ukr_hm_pct), Float64(urr_hm_pct),
            Float64(ukr_hl_pct), Float64(urr_hl_pct),
            Float64(ukr_ml_pct), Float64(urr_ml_pct),
            conn_h, conn_m, conn_l,
            ComplexF64(zn_h_ohm), ComplexF64(zn_m_ohm), ComplexF64(zn_l_ohm),
            Float64(x0_over_x1), apply_kt, in_service,
        )
    end
end

"""
    IECGeneratorSpec

Directly connected synchronous generator per IEC 60909-0:2016 §3.6.1 with exact
impedance correction factor `K_G = (U_n / U_rG) * c_max / (1 + x_d'' * sin(phi_rG))`.
"""
struct IECGeneratorSpec
    id::String
    bus_id::String
    sn_mva::Float64
    un_kv::Float64
    xd_pp_pu::Float64
    x2_pu::Float64
    x0_pu::Float64
    rg_pu::Float64
    cos_phi_r::Float64
    xd_sat_pu::Float64
    lambda_max::Union{Nothing, Float64}
    lambda_min::Union{Nothing, Float64}
    grounded::Bool
    zn_ohm::ComplexF64
    in_service::Bool

    function IECGeneratorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        sn_mva::Real,
        un_kv::Real,
        xd_pp_pu::Real,
        x2_pu::Real = xd_pp_pu,
        x0_pu::Real = 0.5 * xd_pp_pu,
        rg_pu::Union{Nothing, Real} = nothing,
        cos_phi_r::Real = 0.85,
        xd_sat_pu::Real = 1.8,
        lambda_max::Union{Nothing, Real} = nothing,
        lambda_min::Union{Nothing, Real} = nothing,
        grounded::Bool = true,
        zn_ohm::Number = 0.0 + 0.0im,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("generator id must be non-empty"))
        sn = Float64(sn_mva); un = Float64(un_kv)
        xdpp = Float64(xd_pp_pu); x2 = Float64(x2_pu); x0 = Float64(x0_pu)
        pf = Float64(cos_phi_r); xds = Float64(xd_sat_pu)
        (isfinite(sn) && sn > 0.0 && isfinite(un) && un > 0.0) ||
            throw(ArgumentError("generator $id sn_mva and un_kv must be > 0"))
        (isfinite(xdpp) && xdpp > 0.0 && isfinite(x2) && x2 > 0.0 && isfinite(x0) && x0 > 0.0) ||
            throw(ArgumentError("generator $id reactances must be > 0"))
        (isfinite(pf) && pf > 0.0 && pf <= 1.0) || throw(ArgumentError("cos_phi_r must be in (0, 1]"))
        # IEC 60909-0:2016 §3.6.1 fictitious resistance default if not provided
        rg = if rg_pu === nothing
            un <= 1.0 ? 0.15 * xdpp : (sn >= 100.0 ? 0.05 * xdpp : 0.07 * xdpp)
        else
            Float64(rg_pu)
        end
        (isfinite(rg) && rg >= 0.0) || throw(ArgumentError("rg_pu must be >= 0"))
        lmax = lambda_max === nothing ? nothing : Float64(lambda_max)
        lmin = lambda_min === nothing ? nothing : Float64(lambda_min)
        return new(
            String(id), String(bus_id), sn, un, xdpp, x2, x0, rg, pf, xds,
            lmax, lmin, grounded, ComplexF64(zn_ohm), in_service,
        )
    end
end

"""
    IECPowerStationUnitSpec

Power station unit (synchronous generator + unit step-up transformer) connected
to HV bus `hv_bus` per IEC 60909-0:2016 §3.7 with exact correction factor `K_S`
(with OLTC, Eq. 21) or `K_SO` (without OLTC, Eq. 23).
"""
struct IECPowerStationUnitSpec
    id::String
    hv_bus::String
    gen_sn_mva::Float64
    gen_un_kv::Float64
    xd_pp_pu::Float64
    rg_pu::Float64
    cos_phi_r::Float64
    tx_sn_mva::Float64
    tx_uhv_kv::Float64
    tx_ulv_kv::Float64
    tx_ukr_pct::Float64
    tx_urr_pct::Float64
    has_oltc::Bool
    p_g::Float64
    p_t::Float64
    hv_grounded::Bool
    zn_hv_ohm::ComplexF64
    x0_over_x1_tx::Float64
    in_service::Bool

    function IECPowerStationUnitSpec(
        id::AbstractString,
        hv_bus::AbstractString;
        gen_sn_mva::Real,
        gen_un_kv::Real,
        xd_pp_pu::Real,
        rg_pu::Union{Nothing, Real} = nothing,
        cos_phi_r::Real = 0.85,
        tx_sn_mva::Real,
        tx_uhv_kv::Real,
        tx_ulv_kv::Real = gen_un_kv,
        tx_ukr_pct::Real,
        tx_urr_pct::Real = 0.0,
        has_oltc::Bool = true,
        p_g::Real = 0.0,
        p_t::Real = 0.0,
        hv_grounded::Bool = true,
        zn_hv_ohm::Number = 0.0 + 0.0im,
        x0_over_x1_tx::Real = 1.0,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("power station unit id must be non-empty"))
        gsn = Float64(gen_sn_mva); gun = Float64(gen_un_kv); xdpp = Float64(xd_pp_pu)
        tsn = Float64(tx_sn_mva); tuhv = Float64(tx_uhv_kv); tulv = Float64(tx_ulv_kv)
        ukr = Float64(tx_ukr_pct); urr = Float64(tx_urr_pct)
        (gsn > 0.0 && gun > 0.0 && xdpp > 0.0 && tsn > 0.0 && tuhv > 0.0 && tulv > 0.0) ||
            throw(ArgumentError("power station unit $id ratings must be > 0"))
        (ukr > 0.0 && urr >= 0.0 && urr <= ukr) ||
            throw(ArgumentError("power station unit $id transformer impedance invalid"))
        rg = if rg_pu === nothing
            gsn >= 100.0 ? 0.05 * xdpp : 0.07 * xdpp
        else
            Float64(rg_pu)
        end
        return new(
            String(id), String(hv_bus), gsn, gun, xdpp, rg, Float64(cos_phi_r),
            tsn, tuhv, tulv, ukr, urr, has_oltc, Float64(p_g), Float64(p_t),
            hv_grounded, ComplexF64(zn_hv_ohm), Float64(x0_over_x1_tx), in_service,
        )
    end
end

"""
    IECMotorSpec

Asynchronous (induction) motor or motor group per IEC 60909-0:2016 §3.8.
Excluded automatically in `:min_fault` studies and optionally excluded when the
IEC §3.8.2 negligibility criterion holds (`sum(I_rM) <= 0.01 * I_kQ''`).
"""
struct IECMotorSpec
    id::String
    bus_id::String
    p_rated_mw::Float64
    un_kv::Float64
    efficiency::Float64
    cos_phi_r::Float64
    ilr_over_ir::Float64
    pole_pairs::Int
    r_over_x::Union{Nothing, Float64}
    in_service::Bool

    function IECMotorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        p_rated_mw::Real,
        un_kv::Real,
        efficiency::Real = 0.94,
        cos_phi_r::Real = 0.88,
        ilr_over_ir::Real = 6.0,
        pole_pairs::Integer = 2,
        r_over_x::Union{Nothing, Real} = nothing,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("motor id must be non-empty"))
        pm = Float64(p_rated_mw); un = Float64(un_kv)
        eta = Float64(efficiency); pf = Float64(cos_phi_r); ilr = Float64(ilr_over_ir)
        (pm > 0.0 && un > 0.0 && 0.0 < eta <= 1.0 && 0.0 < pf <= 1.0 && ilr > 1.0 && pole_pairs >= 1) ||
            throw(ArgumentError("motor $id parameters invalid"))
        rx = r_over_x === nothing ? nothing : Float64(r_over_x)
        return new(String(id), String(bus_id), pm, un, eta, pf, ilr, Int(pole_pairs), rx, in_service)
    end
end

"""
    IECConverterIBRSpec

Full-size converter power-station unit (PV, BESS, Type 4 wind) modeled as a
current-limited positive-sequence current source `I_kPF'' = k_pf * I_rPF` per
IEC 60909-0:2016 §3.9. Contributes purely symmetrical AC current without DC
aperiodic offset (`i_p,PF = sqrt(2) * I_kPF''`).
"""
struct IECConverterIBRSpec
    id::String
    bus_id::String
    sn_mva::Float64
    un_kv::Float64
    k_pf::Float64
    phase_angle_deg::Float64
    include_in_min::Bool
    in_service::Bool

    function IECConverterIBRSpec(
        id::AbstractString,
        bus_id::AbstractString;
        sn_mva::Real,
        un_kv::Real,
        k_pf::Real = 1.1,
        phase_angle_deg::Real = -90.0,
        include_in_min::Bool = false,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("converter id must be non-empty"))
        sn = Float64(sn_mva); un = Float64(un_kv); kpf = Float64(k_pf)
        (sn > 0.0 && un > 0.0 && kpf > 0.0 && kpf <= 3.0) ||
            throw(ArgumentError("converter $id sn_mva, un_kv, k_pf invalid"))
        return new(String(id), String(bus_id), sn, un, kpf, Float64(phase_angle_deg), include_in_min, in_service)
    end
end

"""
    IECEquipmentRatingSpec

Switchgear/equipment short-circuit withstand ratings at `bus_id` checked
against calculated IEC 60909-0:2016 fault quantities.
"""
struct IECEquipmentRatingSpec
    equipment_id::String
    bus_id::String
    ik_double_prime_rated_ka::Union{Nothing, Float64}
    ip_rated_ka::Union{Nothing, Float64}
    ib_rated_ka::Union{Nothing, Float64}
    ith_rated_ka::Union{Nothing, Float64}
    ith_rated_duration_s::Float64

    function IECEquipmentRatingSpec(
        equipment_id::AbstractString,
        bus_id::AbstractString;
        ik_double_prime_rated_ka::Union{Nothing, Real} = nothing,
        ip_rated_ka::Union{Nothing, Real} = nothing,
        ib_rated_ka::Union{Nothing, Real} = nothing,
        ith_rated_ka::Union{Nothing, Real} = nothing,
        ith_rated_duration_s::Real = 1.0,
    )
        isempty(strip(equipment_id)) && throw(ArgumentError("equipment_id must be non-empty"))
        dur = Float64(ith_rated_duration_s)
        dur > 0.0 || throw(ArgumentError("ith_rated_duration_s must be > 0"))
        _opt(x) = x === nothing ? nothing : (Float64(x) > 0.0 ? Float64(x) : throw(ArgumentError("rating must be > 0")))
        return new(
            String(equipment_id), String(bus_id),
            _opt(ik_double_prime_rated_ka), _opt(ip_rated_ka),
            _opt(ib_rated_ka), _opt(ith_rated_ka), dur,
        )
    end
end

"""
    IECShortCircuitCase

Complete typed network specification for an IEC 60909-0:2016 short-circuit study.
"""
struct IECShortCircuitCase
    name::String
    frequency_hz::Float64
    base_mva::Float64
    buses::Vector{IECBusSpec}
    external_grids::Vector{IECExternalGridSpec}
    lines::Vector{IECLineSpec}
    transformers_2w::Vector{IECTransformer2WSpec}
    transformers_3w::Vector{IECTransformer3WSpec}
    generators::Vector{IECGeneratorSpec}
    power_station_units::Vector{IECPowerStationUnitSpec}
    motors::Vector{IECMotorSpec}
    converters::Vector{IECConverterIBRSpec}
    equipment_ratings::Vector{IECEquipmentRatingSpec}

    function IECShortCircuitCase(;
        name::AbstractString = "iec_60909_case",
        frequency_hz::Real = 50.0,
        base_mva::Real = 100.0,
        buses::AbstractVector{IECBusSpec},
        external_grids::AbstractVector{IECExternalGridSpec} = IECExternalGridSpec[],
        lines::AbstractVector{IECLineSpec} = IECLineSpec[],
        transformers_2w::AbstractVector{IECTransformer2WSpec} = IECTransformer2WSpec[],
        transformers_3w::AbstractVector{IECTransformer3WSpec} = IECTransformer3WSpec[],
        generators::AbstractVector{IECGeneratorSpec} = IECGeneratorSpec[],
        power_station_units::AbstractVector{IECPowerStationUnitSpec} = IECPowerStationUnitSpec[],
        motors::AbstractVector{IECMotorSpec} = IECMotorSpec[],
        converters::AbstractVector{IECConverterIBRSpec} = IECConverterIBRSpec[],
        equipment_ratings::AbstractVector{IECEquipmentRatingSpec} = IECEquipmentRatingSpec[],
    )
        f = Float64(frequency_hz); sb = Float64(base_mva)
        (isfinite(f) && f > 0.0) || throw(ArgumentError("frequency_hz must be > 0"))
        (isfinite(sb) && sb > 0.0) || throw(ArgumentError("base_mva must be > 0"))
        return new(
            String(name), f, sb,
            collect(IECBusSpec, buses),
            collect(IECExternalGridSpec, external_grids),
            collect(IECLineSpec, lines),
            collect(IECTransformer2WSpec, transformers_2w),
            collect(IECTransformer3WSpec, transformers_3w),
            collect(IECGeneratorSpec, generators),
            collect(IECPowerStationUnitSpec, power_station_units),
            collect(IECMotorSpec, motors),
            collect(IECConverterIBRSpec, converters),
            collect(IECEquipmentRatingSpec, equipment_ratings),
        )
    end
end

"""
    IECShortCircuitSettings

Execution settings for an IEC 60909-0:2016 short-circuit study.
- `regime`: `:max_fault` or `:min_fault`
- `fault_types`: vector of `:three_phase`, `:slg`, `:ll`, `:llg`
- `fault_buses`: vector of bus IDs to scan (empty => scan all buses)
- `kappa_method`: `:method_c` (IEC 60909-0 §4.3.1.2 equivalent frequency, default), `:method_b`, or `:method_a`
- `breaking_time_s`: minimum breaking time `t_min` in seconds (default `0.10 s`)
- `fault_duration_s`: fault clearing duration `T_k` for `I_th` / `I^2 t` (default `1.0 s`)
- `fault_impedance_ohm`: phase fault impedance `Z_f` in ohms
- `ground_impedance_ohm`: common ground fault impedance `Z_g` in ohms (for `:llg`)
- `include_branch_contributions`: compute branch fault currents for each faulted bus
- `include_bus_voltages`: compute network-wide post-fault voltages for each faulted bus
"""
struct IECShortCircuitSettings
    regime::Symbol
    fault_types::Vector{Symbol}
    fault_buses::Vector{String}
    kappa_method::Symbol
    meshed_network::Bool
    breaking_time_s::Float64
    fault_duration_s::Float64
    fault_impedance_ohm::ComplexF64
    ground_impedance_ohm::ComplexF64
    apply_motor_negligibility::Bool
    include_branch_contributions::Bool
    include_bus_voltages::Bool

    function IECShortCircuitSettings(;
        regime::Symbol = :max_fault,
        fault_types::AbstractVector{Symbol} = [:three_phase],
        fault_buses::AbstractVector{<:AbstractString} = String[],
        kappa_method::Symbol = :method_c,
        meshed_network::Bool = true,
        breaking_time_s::Real = 0.10,
        fault_duration_s::Real = 1.0,
        fault_impedance_ohm::Number = 0.0 + 0.0im,
        ground_impedance_ohm::Number = 0.0 + 0.0im,
        apply_motor_negligibility::Bool = true,
        include_branch_contributions::Bool = true,
        include_bus_voltages::Bool = true,
    )
        regime in (:max_fault, :min_fault) ||
            throw(ArgumentError("regime must be :max_fault or :min_fault"))
        isempty(fault_types) && throw(ArgumentError("fault_types must be non-empty"))
        for ft in fault_types
            ft in (:three_phase, :slg, :ll, :llg) ||
                throw(ArgumentError("unsupported IEC fault type: $ft"))
        end
        kappa_method in (:method_a, :method_b, :method_c) ||
            throw(ArgumentError("kappa_method must be :method_a, :method_b, or :method_c"))
        tmin = Float64(breaking_time_s); tk = Float64(fault_duration_s)
        (isfinite(tmin) && tmin > 0.0) || throw(ArgumentError("breaking_time_s must be > 0"))
        (isfinite(tk) && tk > 0.0) || throw(ArgumentError("fault_duration_s must be > 0"))
        zf = ComplexF64(fault_impedance_ohm); zg = ComplexF64(ground_impedance_ohm)
        (real(zf) >= 0.0 && real(zg) >= 0.0) ||
            throw(ArgumentError("fault/ground resistances must be >= 0"))
        return new(
            regime, collect(Symbol, fault_types), String[String(b) for b in fault_buses],
            kappa_method, meshed_network, tmin, tk, zf, zg,
            apply_motor_negligibility, include_branch_contributions, include_bus_voltages,
        )
    end
end

"""
    iec_voltage_factor(nominal_kv::Real, regime::Symbol; lv_tolerance::Symbol = :lv_10pct)

Return the IEC 60909-0:2016 Table 1 voltage factor `c` (`c_max` or `c_min`).
"""
function iec_voltage_factor(
    nominal_kv::Real,
    regime::Symbol;
    lv_tolerance::Symbol = :lv_10pct,
)
    kv = Float64(nominal_kv)
    kv > 0.0 || throw(ArgumentError("nominal_kv must be > 0"))
    regime in (:max_fault, :min_fault) || throw(ArgumentError("regime must be :max_fault or :min_fault"))
    if kv <= 1.0
        if regime == :max_fault
            return lv_tolerance == :lv_6pct ? 1.05 : 1.10
        else
            return 0.95
        end
    else
        return regime == :max_fault ? 1.10 : 1.00
    end
end

"""
    iec_transformer_kt(x_t_pu::Real, c_max_lv::Real = 1.10)

IEC 60909-0:2016 §3.3.3 Eq. (12a) network transformer impedance correction factor:
`K_T = 0.95 * c_max / (1 + 0.6 * x_T)`.
"""
function iec_transformer_kt(x_t_pu::Real, c_max_lv::Real = 1.10)
    xt = Float64(x_t_pu); cmax = Float64(c_max_lv)
    (isfinite(xt) && xt >= 0.0 && isfinite(cmax) && cmax > 0.0) ||
        throw(ArgumentError("invalid x_t_pu or c_max_lv"))
    return 0.95 * cmax / (1.0 + 0.6 * xt)
end

"""
    iec_generator_kg(u_n_kv::Real, u_rg_kv::Real, xd_pp_pu::Real, cos_phi_r::Real, c_max::Real = 1.10)

IEC 60909-0:2016 §3.6.1 Eq. (18) synchronous generator impedance correction factor:
`K_G = (U_n / U_rG) * c_max / (1 + x_d'' * sin(phi_rG))`.
"""
function iec_generator_kg(
    u_n_kv::Real,
    u_rg_kv::Real,
    xd_pp_pu::Real,
    cos_phi_r::Real,
    c_max::Real = 1.10,
)
    un = Float64(u_n_kv); urg = Float64(u_rg_kv)
    xd = Float64(xd_pp_pu); pf = Float64(cos_phi_r); cmax = Float64(c_max)
    sin_phi = sqrt(max(0.0, 1.0 - pf * pf))
    return (un / urg) * cmax / (1.0 + xd * sin_phi)
end

"""
    iec_power_station_unit_ks(; u_nq_kv, u_rg_kv, u_rthv_kv, u_rtlv_kv, xd_pp_pu, x_t_pu, cos_phi_r, c_max, has_oltc=true, p_g=0.0, p_t=0.0)

IEC 60909-0:2016 §3.7 power station unit impedance correction factor `K_S` (Eq. 21,
with OLTC) or `K_SO` (Eq. 23, without OLTC).
"""
function iec_power_station_unit_ks(;
    u_nq_kv::Real,
    u_rg_kv::Real,
    u_rthv_kv::Real,
    u_rtlv_kv::Real,
    xd_pp_pu::Real,
    x_t_pu::Real,
    cos_phi_r::Real = 0.85,
    c_max::Real = 1.10,
    has_oltc::Bool = true,
    p_g::Real = 0.0,
    p_t::Real = 0.0,
)
    unq = Float64(u_nq_kv); urg = Float64(u_rg_kv)
    uthv = Float64(u_rthv_kv); utlv = Float64(u_rtlv_kv)
    xd = Float64(xd_pp_pu); xt = Float64(x_t_pu)
    pf = Float64(cos_phi_r); cmax = Float64(c_max)
    sin_phi = sqrt(max(0.0, 1.0 - pf * pf))
    if has_oltc
        return (unq / urg)^2 * (utlv / uthv)^2 * cmax / (1.0 + abs(xd - xt) * sin_phi)
    else
        return (unq / (urg * (1.0 + Float64(p_g)))) * (utlv / uthv) * (1.0 - Float64(p_t)) *
               cmax / (1.0 + xd * sin_phi)
    end
end

"""
    iec_kappa(r_over_x::Real)

IEC 60909-0:2016 Eq. (55) peak current factor `kappa = 1.02 + 0.98 * exp(-3 * R/X)`.
"""
function iec_kappa(r_over_x::Real)
    rx = Float64(r_over_x)
    (isfinite(rx) && rx >= 0.0) || throw(ArgumentError("r_over_x must be finite and >= 0"))
    return 1.02 + 0.98 * exp(-3.0 * rx)
end

function validate_iec_short_circuit_case(
    case::IECShortCircuitCase,
    settings::IECShortCircuitSettings = IECShortCircuitSettings(),
)
    isempty(case.buses) && throw(ArgumentError("case must contain at least one bus"))
    bus_ids = Set{String}()
    bus_kv = Dict{String, Float64}()
    for b in case.buses
        b.id in bus_ids && throw(ArgumentError("duplicate bus id: $(b.id)"))
        push!(bus_ids, b.id)
        bus_kv[b.id] = b.nominal_kv
    end
    for g in case.external_grids
        g.bus_id in bus_ids || throw(ArgumentError("external grid $(g.id) references unknown bus $(g.bus_id)"))
    end
    for l in case.lines
        l.from_bus in bus_ids || throw(ArgumentError("line $(l.id) references unknown from_bus $(l.from_bus)"))
        l.to_bus in bus_ids || throw(ArgumentError("line $(l.id) references unknown to_bus $(l.to_bus)"))
        l.from_bus == l.to_bus && throw(ArgumentError("line $(l.id) cannot connect a bus to itself"))
        abs(bus_kv[l.from_bus] - bus_kv[l.to_bus]) <= 1e-6 * max(bus_kv[l.from_bus], bus_kv[l.to_bus]) ||
            throw(ArgumentError("line $(l.id) connects buses with mismatched nominal kV ($(bus_kv[l.from_bus]) vs $(bus_kv[l.to_bus]))"))
    end
    for t in case.transformers_2w
        t.hv_bus in bus_ids || throw(ArgumentError("transformer $(t.id) references unknown hv_bus $(t.hv_bus)"))
        t.lv_bus in bus_ids || throw(ArgumentError("transformer $(t.id) references unknown lv_bus $(t.lv_bus)"))
        t.hv_bus == t.lv_bus && throw(ArgumentError("transformer $(t.id) cannot connect a bus to itself"))
    end
    for t in case.transformers_3w
        for b in (t.hv_bus, t.mv_bus, t.lv_bus)
            b in bus_ids || throw(ArgumentError("3W transformer $(t.id) references unknown bus $b"))
        end
    end
    for g in case.generators
        g.bus_id in bus_ids || throw(ArgumentError("generator $(g.id) references unknown bus $(g.bus_id)"))
    end
    for psu in case.power_station_units
        psu.hv_bus in bus_ids || throw(ArgumentError("power station unit $(psu.id) references unknown bus $(psu.hv_bus)"))
    end
    for m in case.motors
        m.bus_id in bus_ids || throw(ArgumentError("motor $(m.id) references unknown bus $(m.bus_id)"))
    end
    for c in case.converters
        c.bus_id in bus_ids || throw(ArgumentError("converter $(c.id) references unknown bus $(c.bus_id)"))
    end
    for r in case.equipment_ratings
        r.bus_id in bus_ids || throw(ArgumentError("equipment rating $(r.equipment_id) references unknown bus $(r.bus_id)"))
    end
    for fb in settings.fault_buses
        fb in bus_ids || throw(ArgumentError("fault_bus $fb does not exist in case"))
    end
    has_source = !isempty(case.external_grids) ||
        any(g -> g.in_service, case.generators) ||
        any(p -> p.in_service, case.power_station_units) ||
        any(c -> c.in_service, case.converters)
    has_source || throw(ArgumentError("case must contain at least one active fault source"))
    return true
end

function iec_short_circuit_signature(
    case::IECShortCircuitCase,
    settings::IECShortCircuitSettings = IECShortCircuitSettings(),
)
    ctx = SHA.SHA2_256_CTX()
    _u(x) = SHA.update!(ctx, Vector{UInt8}(codeunits(string(x, "|"))))
    _u("aimora-iec60909-v1")
    _u(case.name); _u(case.frequency_hz); _u(case.base_mva)
    for b in case.buses
        _u(b.id); _u(b.nominal_kv); _u(b.lv_tolerance); _u(b.c_override)
    end
    for g in case.external_grids
        _u(g.id); _u(g.bus_id); _u(g.sk_max_mva); _u(g.sk_min_mva); _u(g.r_over_x)
        _u(g.r_over_x_min); _u(g.z2_over_z1); _u(g.r0_over_x1); _u(g.x0_over_x1)
    end
    for l in case.lines
        _u(l.id); _u(l.from_bus); _u(l.to_bus); _u(l.r1_ohm); _u(l.x1_ohm)
        _u(l.r0_ohm); _u(l.x0_ohm); _u(l.min_fault_temp_c); _u(l.in_service)
    end
    for t in case.transformers_2w
        _u(t.id); _u(t.hv_bus); _u(t.lv_bus); _u(t.sn_mva); _u(t.uhv_kv); _u(t.ulv_kv)
        _u(t.ukr_pct); _u(t.urr_pct); _u(t.vector_group); _u(t.r0_over_r1); _u(t.x0_over_x1)
        _u(t.zn_hv_ohm); _u(t.zn_lv_ohm); _u(t.apply_kt); _u(t.in_service)
    end
    for t in case.transformers_3w
        _u(t.id); _u(t.hv_bus); _u(t.mv_bus); _u(t.lv_bus)
        _u(t.sn_hm_mva); _u(t.ukr_hm_pct); _u(t.ukr_hl_pct); _u(t.ukr_ml_pct)
        _u(t.conn_h); _u(t.conn_m); _u(t.conn_l); _u(t.apply_kt); _u(t.in_service)
    end
    for g in case.generators
        _u(g.id); _u(g.bus_id); _u(g.sn_mva); _u(g.un_kv); _u(g.xd_pp_pu)
        _u(g.x2_pu); _u(g.x0_pu); _u(g.rg_pu); _u(g.cos_phi_r); _u(g.grounded); _u(g.zn_ohm); _u(g.in_service)
    end
    for p in case.power_station_units
        _u(p.id); _u(p.hv_bus); _u(p.gen_sn_mva); _u(p.xd_pp_pu); _u(p.tx_sn_mva)
        _u(p.tx_ukr_pct); _u(p.has_oltc); _u(p.hv_grounded); _u(p.zn_hv_ohm); _u(p.in_service)
    end
    for m in case.motors
        _u(m.id); _u(m.bus_id); _u(m.p_rated_mw); _u(m.un_kv); _u(m.ilr_over_ir); _u(m.in_service)
    end
    for c in case.converters
        _u(c.id); _u(c.bus_id); _u(c.sn_mva); _u(c.k_pf); _u(c.phase_angle_deg); _u(c.in_service)
    end
    for r in case.equipment_ratings
        _u(r.equipment_id); _u(r.bus_id); _u(r.ik_double_prime_rated_ka)
        _u(r.ip_rated_ka); _u(r.ib_rated_ka); _u(r.ith_rated_ka); _u(r.ith_rated_duration_s)
    end
    _u(settings.regime); _u(settings.fault_types); _u(settings.fault_buses)
    _u(settings.kappa_method); _u(settings.meshed_network)
    _u(settings.breaking_time_s); _u(settings.fault_duration_s)
    _u(settings.fault_impedance_ohm); _u(settings.ground_impedance_ohm)
    _u(settings.apply_motor_negligibility)
    return bytes2hex(SHA.digest!(ctx))
end

_execute_iec_short_circuit(
    ::AbstractAIMORASolverBackend,
    ::IECShortCircuitCase,
    ::IECShortCircuitSettings,
) = _solver_unavailable_result(
    :run_iec_short_circuit,
    :short_circuit_iec;
    message = "The active backend does not implement IEC 60909-0:2016 short-circuit analysis.",
)

"""
    run_iec_short_circuit(case::IECShortCircuitCase, settings::IECShortCircuitSettings = IECShortCircuitSettings())

Execute an IEC 60909-0:2016 AC short-circuit calculation using the active
production solver backend, returning a canonical [`FaultDutyResult`](@ref).
In open-core mode without an active solver backend, validates inputs and returns
a [`SolverUnavailableResult`](@ref).
"""
function run_iec_short_circuit(
    case::IECShortCircuitCase,
    settings::IECShortCircuitSettings = IECShortCircuitSettings(),
)
    validate_iec_short_circuit_case(case, settings)
    backend = active_solver_backend()
    if backend === nothing
        return _solver_unavailable_result(
            :run_iec_short_circuit,
            :short_circuit_iec;
            message = "IEC 60909-0:2016 short-circuit analysis requires an activated AIMORA solver backend.",
        )
    end
    return _execute_iec_short_circuit(backend, case, settings)
end

end
