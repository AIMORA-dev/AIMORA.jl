module ProtectionCoordinationStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty

export PROTECTION_COORD_CONTRACT_VERSION,
       PROTECTION_COORD_STANDARD_ID,
       CTSaturationSpec,
       OvercurrentRelaySpec,
       FuseSpec,
       RecloserSpec,
       MCCBSpec,
       AbstractProtectionDeviceSpec,
       TransformerDamageSpec,
       CableDamageSpec,
       BusbarDamageSpec,
       AbstractThermalDamageSpec,
       FaultEnvelopeInput,
       CoordinationPairSpec,
       ProtectionCoordinationCase,
       ProtectionCoordinationSettings,
       DeviceClearingRecord,
       CoordinationPairCheck,
       ThermalDamageCheck,
       TCCCurveSample,
       ProtectionClearingResult,
       extract_fault_envelopes,
       clearing_time_for_bus,
       validate_protection_clearing_result,
       protection_coordination_signature,
       run_protection_coordination,
       solve_coordinated_tms

const PROTECTION_COORD_CONTRACT_VERSION = v"0.1.0"
const PROTECTION_COORD_STANDARD_ID = "IEC 60255-151:2009 / IEEE C37.112-2018 / IEEE C57.109-1993 / IEC 60949:1988"

const SUPPORTED_RELAY_CURVES = (
    :iec_standard_inverse,
    :iec_very_inverse,
    :iec_extremely_inverse,
    :iec_long_time_inverse,
    :ieee_moderately_inverse,
    :ieee_very_inverse,
    :ieee_extremely_inverse,
    :definite_time,
)

abstract type AbstractProtectionDeviceSpec end
abstract type AbstractThermalDamageSpec end

"""
    CTSaturationSpec

Optional IEEE C37.110 steady-state/transient CT knee-point saturation screening
data attached to a relay (`V_req = I_sec * |Z_burden + Z_ct| * (1 + X/R)`).
"""
struct CTSaturationSpec
    ct_ratio::Float64
    r_ct_ohm::Float64
    z_burden_ohm::Float64
    v_knee_v::Float64

    function CTSaturationSpec(;
        ct_ratio::Real,
        r_ct_ohm::Real = 0.2,
        z_burden_ohm::Real = 0.5,
        v_knee_v::Real = 400.0,
    )
        ct_ratio > 0 && isfinite(ct_ratio) || throw(ArgumentError("ct_ratio must be finite and positive"))
        r_ct_ohm >= 0 && isfinite(r_ct_ohm) || throw(ArgumentError("r_ct_ohm must be finite and non-negative"))
        z_burden_ohm >= 0 && isfinite(z_burden_ohm) || throw(ArgumentError("z_burden_ohm must be finite and non-negative"))
        v_knee_v > 0 && isfinite(v_knee_v) || throw(ArgumentError("v_knee_v must be finite and positive"))
        return new(Float64(ct_ratio), Float64(r_ct_ohm), Float64(z_burden_ohm), Float64(v_knee_v))
    end
end

"""
    OvercurrentRelaySpec

Static inverse-time and/or definite-time overcurrent relay (ANSI 51/50) with
optional instantaneous element, tolerance bands, breaker interrupting time, and
CT saturation screening. All currents are primary kA unless transformed via CT.
"""
struct OvercurrentRelaySpec <: AbstractProtectionDeviceSpec
    id::String
    bus_id::String
    curve_family::Symbol
    pickup_ka::Float64
    tms::Float64
    definite_time_s::Float64
    min_operate_time_s::Float64
    i_inst_ka::Float64
    t_inst_s::Float64
    breaker_time_s::Float64
    aux_delay_s::Float64
    pickup_tol_frac::Float64
    time_tol_frac::Float64
    overtravel_s::Float64
    current_scale::Float64
    ct_spec::Union{Nothing, CTSaturationSpec}

    function OvercurrentRelaySpec(;
        id::AbstractString,
        bus_id::AbstractString,
        curve_family::Symbol = :iec_standard_inverse,
        pickup_ka::Real,
        tms::Real = 0.2,
        definite_time_s::Real = 0.5,
        min_operate_time_s::Real = 0.0,
        i_inst_ka::Real = Inf,
        t_inst_s::Real = 0.02,
        breaker_time_s::Real = 0.05,
        aux_delay_s::Real = 0.0,
        pickup_tol_frac::Real = 0.0,
        time_tol_frac::Real = 0.05,
        overtravel_s::Real = 0.0,
        current_scale::Real = 1.0,
        ct_spec::Union{Nothing, CTSaturationSpec} = nothing,
    )
        isempty(strip(id)) && throw(ArgumentError("relay id must be non-empty"))
        isempty(strip(bus_id)) && throw(ArgumentError("relay bus_id must be non-empty"))
        curve_family in SUPPORTED_RELAY_CURVES ||
            throw(ArgumentError("unsupported relay curve_family: $curve_family"))
        pickup_ka > 0 && isfinite(pickup_ka) || throw(ArgumentError("pickup_ka must be finite and positive"))
        tms > 0 && isfinite(tms) || throw(ArgumentError("tms must be finite and positive"))
        definite_time_s >= 0 && isfinite(definite_time_s) || throw(ArgumentError("definite_time_s must be finite and >= 0"))
        min_operate_time_s >= 0 && isfinite(min_operate_time_s) || throw(ArgumentError("min_operate_time_s must be finite and >= 0"))
        (i_inst_ka > 0 || isinf(i_inst_ka)) && !isnan(i_inst_ka) || throw(ArgumentError("i_inst_ka must be positive or Inf"))
        t_inst_s >= 0 && isfinite(t_inst_s) || throw(ArgumentError("t_inst_s must be finite and >= 0"))
        breaker_time_s >= 0 && isfinite(breaker_time_s) || throw(ArgumentError("breaker_time_s must be finite and >= 0"))
        aux_delay_s >= 0 && isfinite(aux_delay_s) || throw(ArgumentError("aux_delay_s must be finite and >= 0"))
        0 <= pickup_tol_frac < 0.5 || throw(ArgumentError("pickup_tol_frac must be in [0, 0.5)"))
        0 <= time_tol_frac < 0.5 || throw(ArgumentError("time_tol_frac must be in [0, 0.5)"))
        overtravel_s >= 0 && isfinite(overtravel_s) || throw(ArgumentError("overtravel_s must be finite and >= 0"))
        current_scale > 0 && isfinite(current_scale) || throw(ArgumentError("current_scale must be finite and positive"))
        return new(
            String(id), String(bus_id), curve_family,
            Float64(pickup_ka), Float64(tms), Float64(definite_time_s), Float64(min_operate_time_s),
            Float64(i_inst_ka), Float64(t_inst_s), Float64(breaker_time_s), Float64(aux_delay_s),
            Float64(pickup_tol_frac), Float64(time_tol_frac), Float64(overtravel_s),
            Float64(current_scale), ct_spec,
        )
    end
end

"""
    FuseSpec

Expulsion or current-limiting fuse defined by log-log monotonically decreasing
minimum-melting-time (MMT) and total-clearing-time (TCT) curves.
"""
struct FuseSpec <: AbstractProtectionDeviceSpec
    id::String
    bus_id::String
    currents_ka::Vector{Float64}
    min_melt_s::Vector{Float64}
    total_clear_s::Vector{Float64}
    preheat_factor::Float64
    current_scale::Float64

    function FuseSpec(;
        id::AbstractString,
        bus_id::AbstractString,
        currents_ka::AbstractVector{<:Real},
        min_melt_s::AbstractVector{<:Real},
        total_clear_s::AbstractVector{<:Real},
        preheat_factor::Real = 0.75,
        current_scale::Real = 1.0,
    )
        isempty(strip(id)) && throw(ArgumentError("fuse id must be non-empty"))
        isempty(strip(bus_id)) && throw(ArgumentError("fuse bus_id must be non-empty"))
        n = length(currents_ka)
        n >= 2 || throw(ArgumentError("fuse curve requires at least 2 current points"))
        length(min_melt_s) == n && length(total_clear_s) == n ||
            throw(ArgumentError("fuse currents_ka, min_melt_s, and total_clear_s must have equal length"))
        I = Float64.(currents_ka)
        mmt = Float64.(min_melt_s)
        tct = Float64.(total_clear_s)
        for k in 1:n
            (isfinite(I[k]) && I[k] > 0) || throw(ArgumentError("fuse currents_ka must be finite and positive"))
            (isfinite(mmt[k]) && mmt[k] > 0) || throw(ArgumentError("fuse min_melt_s must be finite and positive"))
            (isfinite(tct[k]) && tct[k] >= mmt[k]) || throw(ArgumentError("fuse total_clear_s must be >= min_melt_s"))
            if k > 1
                I[k] > I[k - 1] || throw(ArgumentError("fuse currents_ka must be strictly increasing"))
                mmt[k] <= mmt[k - 1] || throw(ArgumentError("fuse min_melt_s must be non-increasing with current"))
                tct[k] <= tct[k - 1] || throw(ArgumentError("fuse total_clear_s must be non-increasing with current"))
            end
        end
        0 < preheat_factor <= 1.0 || throw(ArgumentError("preheat_factor must be in (0, 1]"))
        current_scale > 0 && isfinite(current_scale) || throw(ArgumentError("current_scale must be finite and positive"))
        return new(String(id), String(bus_id), I, mmt, tct, Float64(preheat_factor), Float64(current_scale))
    end
end

"""
    RecloserSpec

Automatic circuit recloser with fast (fuse-saving) and delayed (lockout)
inverse-time curves, shot counts, and mechanical interrupting time.
"""
struct RecloserSpec <: AbstractProtectionDeviceSpec
    id::String
    bus_id::String
    pickup_ka::Float64
    fast_curve_family::Symbol
    fast_tms::Float64
    delayed_curve_family::Symbol
    delayed_tms::Float64
    fast_shots::Int
    delayed_shots::Int
    breaker_time_s::Float64
    time_tol_frac::Float64
    active_mode::Symbol
    current_scale::Float64

    function RecloserSpec(;
        id::AbstractString,
        bus_id::AbstractString,
        pickup_ka::Real,
        fast_curve_family::Symbol = :ieee_moderately_inverse,
        fast_tms::Real = 0.08,
        delayed_curve_family::Symbol = :ieee_very_inverse,
        delayed_tms::Real = 0.35,
        fast_shots::Integer = 2,
        delayed_shots::Integer = 2,
        breaker_time_s::Real = 0.035,
        time_tol_frac::Real = 0.05,
        active_mode::Symbol = :fast,
        current_scale::Real = 1.0,
    )
        isempty(strip(id)) && throw(ArgumentError("recloser id must be non-empty"))
        isempty(strip(bus_id)) && throw(ArgumentError("recloser bus_id must be non-empty"))
        pickup_ka > 0 && isfinite(pickup_ka) || throw(ArgumentError("pickup_ka must be finite and positive"))
        fast_curve_family in SUPPORTED_RELAY_CURVES || throw(ArgumentError("unsupported fast_curve_family"))
        delayed_curve_family in SUPPORTED_RELAY_CURVES || throw(ArgumentError("unsupported delayed_curve_family"))
        fast_tms > 0 && isfinite(fast_tms) || throw(ArgumentError("fast_tms must be positive"))
        delayed_tms > 0 && isfinite(delayed_tms) || throw(ArgumentError("delayed_tms must be positive"))
        fast_shots >= 0 && delayed_shots >= 0 && (fast_shots + delayed_shots >= 1) ||
            throw(ArgumentError("recloser must have at least 1 shot"))
        breaker_time_s >= 0 && isfinite(breaker_time_s) || throw(ArgumentError("breaker_time_s must be >= 0"))
        0 <= time_tol_frac < 0.5 || throw(ArgumentError("time_tol_frac must be in [0, 0.5)"))
        active_mode in (:fast, :delayed) || throw(ArgumentError("active_mode must be :fast or :delayed"))
        current_scale > 0 && isfinite(current_scale) || throw(ArgumentError("current_scale must be positive"))
        return new(
            String(id), String(bus_id), Float64(pickup_ka),
            fast_curve_family, Float64(fast_tms), delayed_curve_family, Float64(delayed_tms),
            Int(fast_shots), Int(delayed_shots), Float64(breaker_time_s),
            Float64(time_tol_frac), active_mode, Float64(current_scale),
        )
    end
end

"""
    MCCBSpec

Low-voltage molded-case / power circuit breaker with Long-Time (L, `I^2*t`),
Short-Time (S, definite or `I^2*t`-in), and Instantaneous (I) trip regions and
explicit lower/upper manufacturer band factors.
"""
struct MCCBSpec <: AbstractProtectionDeviceSpec
    id::String
    bus_id::String
    frame_ka::Float64
    long_time_pickup_ka::Float64
    long_time_delay_6x_s::Float64
    short_time_pickup_ka::Float64
    short_time_delay_s::Float64
    short_time_i2t_in::Bool
    inst_pickup_ka::Float64
    inst_clear_min_s::Float64
    inst_clear_max_s::Float64
    band_low_factor::Float64
    band_high_factor::Float64
    current_scale::Float64

    function MCCBSpec(;
        id::AbstractString,
        bus_id::AbstractString,
        frame_ka::Real,
        long_time_pickup_ka::Real,
        long_time_delay_6x_s::Real = 10.0,
        short_time_pickup_ka::Real = Inf,
        short_time_delay_s::Real = 0.1,
        short_time_i2t_in::Bool = false,
        inst_pickup_ka::Real = Inf,
        inst_clear_min_s::Real = 0.008,
        inst_clear_max_s::Real = 0.025,
        band_low_factor::Real = 0.80,
        band_high_factor::Real = 1.25,
        current_scale::Real = 1.0,
    )
        isempty(strip(id)) && throw(ArgumentError("MCCB id must be non-empty"))
        isempty(strip(bus_id)) && throw(ArgumentError("MCCB bus_id must be non-empty"))
        frame_ka > 0 && long_time_pickup_ka > 0 && long_time_delay_6x_s > 0 ||
            throw(ArgumentError("MCCB frame/long-time ratings must be positive"))
        0 < band_low_factor <= 1.0 <= band_high_factor ||
            throw(ArgumentError("MCCB band factors must satisfy 0 < band_low_factor <= 1 <= band_high_factor"))
        0 < inst_clear_min_s <= inst_clear_max_s ||
            throw(ArgumentError("MCCB inst_clear_min_s must be in (0, inst_clear_max_s]"))
        current_scale > 0 && isfinite(current_scale) || throw(ArgumentError("current_scale must be positive"))
        return new(
            String(id), String(bus_id), Float64(frame_ka),
            Float64(long_time_pickup_ka), Float64(long_time_delay_6x_s),
            Float64(short_time_pickup_ka), Float64(short_time_delay_s), short_time_i2t_in,
            Float64(inst_pickup_ka), Float64(inst_clear_min_s), Float64(inst_clear_max_s),
            Float64(band_low_factor), Float64(band_high_factor), Float64(current_scale),
        )
    end
end

"""
    TransformerDamageSpec

IEEE C57.109-1993 liquid-immersed transformer through-fault thermal/mechanical
damage curve (Categories I–IV), including optional Delta-Wye secondary SLG
reflection factor (`0.577` when protecting a Delta-Wye transformer from primary).
"""
struct TransformerDamageSpec <: AbstractThermalDamageSpec
    id::String
    bus_id::String
    protecting_device_id::String
    rated_mva::Float64
    rated_kv_ll::Float64
    z_pu::Float64
    category::Int
    frequent_faults::Bool
    delta_wye_slg_factor::Float64

    function TransformerDamageSpec(;
        id::AbstractString,
        bus_id::AbstractString,
        protecting_device_id::AbstractString,
        rated_mva::Real,
        rated_kv_ll::Real,
        z_pu::Real,
        category::Integer = 2,
        frequent_faults::Bool = true,
        delta_wye_slg_factor::Real = 1.0,
    )
        isempty(strip(id)) && throw(ArgumentError("transformer damage id must be non-empty"))
        rated_mva > 0 && rated_kv_ll > 0 && z_pu > 0 ||
            throw(ArgumentError("transformer rated_mva, rated_kv_ll, and z_pu must be positive"))
        category in (1, 2, 3, 4) || throw(ArgumentError("IEEE C57.109 category must be 1, 2, 3, or 4"))
        0 < delta_wye_slg_factor <= 1.0 || throw(ArgumentError("delta_wye_slg_factor must be in (0, 1]"))
        return new(
            String(id), String(bus_id), String(protecting_device_id),
            Float64(rated_mva), Float64(rated_kv_ll), Float64(z_pu),
            Int(category), frequent_faults, Float64(delta_wye_slg_factor),
        )
    end
end

"""
    CableDamageSpec

IEC 60949:1988 adiabatic short-circuit thermal withstand (`I^2 * t <= (K * S)^2`)
supporting exact material-derived `K` (`:copper_xlpe`, `:copper_pvc`,
`:aluminum_xlpe`, `:aluminum_pvc`) or explicit custom `k_factor_a_sqrt_s_per_mm2`.
"""
struct CableDamageSpec <: AbstractThermalDamageSpec
    id::String
    bus_id::String
    protecting_device_id::String
    area_mm2::Float64
    material::Symbol
    theta_initial_c::Float64
    theta_final_c::Float64
    k_override::Float64

    function CableDamageSpec(;
        id::AbstractString,
        bus_id::AbstractString,
        protecting_device_id::AbstractString,
        area_mm2::Real,
        material::Symbol = :copper_xlpe,
        theta_initial_c::Real = 90.0,
        theta_final_c::Real = 250.0,
        k_override::Real = NaN,
    )
        isempty(strip(id)) && throw(ArgumentError("cable damage id must be non-empty"))
        area_mm2 > 0 && isfinite(area_mm2) || throw(ArgumentError("area_mm2 must be positive"))
        material in (:copper_xlpe, :copper_pvc, :aluminum_xlpe, :aluminum_pvc, :custom) ||
            throw(ArgumentError("unsupported cable material: $material"))
        if material == :custom
            isfinite(k_override) && k_override > 0 || throw(ArgumentError("custom material requires positive k_override"))
        else
            theta_final_c > theta_initial_c || throw(ArgumentError("theta_final_c must exceed theta_initial_c"))
        end
        return new(
            String(id), String(bus_id), String(protecting_device_id),
            Float64(area_mm2), material, Float64(theta_initial_c), Float64(theta_final_c), Float64(k_override),
        )
    end
end

"""
    BusbarDamageSpec

Direct `I^2 * t` thermal withstand limit for busbars, switches, or reactors.
"""
struct BusbarDamageSpec <: AbstractThermalDamageSpec
    id::String
    bus_id::String
    protecting_device_id::String
    i2t_withstand_ka2s::Float64

    function BusbarDamageSpec(;
        id::AbstractString,
        bus_id::AbstractString,
        protecting_device_id::AbstractString,
        i2t_withstand_ka2s::Real,
    )
        isempty(strip(id)) && throw(ArgumentError("busbar damage id must be non-empty"))
        i2t_withstand_ka2s > 0 && isfinite(i2t_withstand_ka2s) ||
            throw(ArgumentError("i2t_withstand_ka2s must be positive"))
        return new(String(id), String(bus_id), String(protecting_device_id), Float64(i2t_withstand_ka2s))
    end
end

"""
    FaultEnvelopeInput

Fault-current envelope at a bus (`[i_min_ka, i_max_ka]`, optional `x_over_r`
for CT saturation screening) supplied directly or extracted from canonical
[`FaultDutyResult`](@ref).
"""
struct FaultEnvelopeInput
    bus_id::String
    fault_type::Symbol
    i_min_ka::Float64
    i_max_ka::Float64
    x_over_r::Float64
    source_standard::String

    function FaultEnvelopeInput(;
        bus_id::AbstractString,
        fault_type::Symbol = :three_phase,
        i_min_ka::Real,
        i_max_ka::Real,
        x_over_r::Real = 10.0,
        source_standard::AbstractString = "direct",
    )
        isempty(strip(bus_id)) && throw(ArgumentError("bus_id must be non-empty"))
        isfinite(i_min_ka) && isfinite(i_max_ka) && i_min_ka > 0 && i_max_ka >= i_min_ka ||
            throw(ArgumentError("fault envelope must satisfy 0 < i_min_ka <= i_max_ka"))
        isfinite(x_over_r) && x_over_r >= 0 || throw(ArgumentError("x_over_r must be finite and >= 0"))
        return new(String(bus_id), fault_type, Float64(i_min_ka), Float64(i_max_ka), Float64(x_over_r), String(source_standard))
    end
end

"""
    CoordinationPairSpec

Primary/backup coordination pair evaluated across the fault envelope at
`fault_bus_id` with required Coordination Time Interval `cti_s`, optional
`current_ratio_backup_over_primary` (infeed/outfeed or transformer turns ratio),
and `mode` (`:standard`, `:fuse_saving`, `:fuse_blowing`).
"""
struct CoordinationPairSpec
    primary_id::String
    backup_id::String
    fault_bus_id::String
    cti_s::Float64
    current_ratio_backup_over_primary::Float64
    mode::Symbol

    function CoordinationPairSpec(;
        primary_id::AbstractString,
        backup_id::AbstractString,
        fault_bus_id::AbstractString,
        cti_s::Real = 0.25,
        current_ratio_backup_over_primary::Real = 1.0,
        mode::Symbol = :standard,
    )
        isempty(strip(primary_id)) || isempty(strip(backup_id)) && throw(ArgumentError("device IDs must be non-empty"))
        primary_id == backup_id && throw(ArgumentError("primary_id and backup_id must be distinct"))
        isempty(strip(fault_bus_id)) && throw(ArgumentError("fault_bus_id must be non-empty"))
        cti_s >= 0 && isfinite(cti_s) || throw(ArgumentError("cti_s must be finite and >= 0"))
        current_ratio_backup_over_primary > 0 && isfinite(current_ratio_backup_over_primary) ||
            throw(ArgumentError("current_ratio_backup_over_primary must be positive"))
        mode in (:standard, :fuse_saving, :fuse_blowing) ||
            throw(ArgumentError("mode must be :standard, :fuse_saving, or :fuse_blowing"))
        return new(String(primary_id), String(backup_id), String(fault_bus_id), Float64(cti_s), Float64(current_ratio_backup_over_primary), mode)
    end
end

struct ProtectionCoordinationCase
    name::String
    devices::Vector{AbstractProtectionDeviceSpec}
    fault_envelopes::Vector{FaultEnvelopeInput}
    pairs::Vector{CoordinationPairSpec}
    damage_specs::Vector{AbstractThermalDamageSpec}
    source_fault_duty_hash::String

    function ProtectionCoordinationCase(;
        name::AbstractString = "protection_coordination",
        devices::AbstractVector{<:AbstractProtectionDeviceSpec},
        fault_envelopes::AbstractVector{FaultEnvelopeInput},
        pairs::AbstractVector{CoordinationPairSpec} = CoordinationPairSpec[],
        damage_specs::AbstractVector{<:AbstractThermalDamageSpec} = AbstractThermalDamageSpec[],
        source_fault_duty_hash::AbstractString = "",
    )
        isempty(devices) && throw(ArgumentError("at least one protection device is required"))
        isempty(fault_envelopes) && throw(ArgumentError("at least one fault envelope is required"))
        ids = Set{String}()
        for d in devices
            d.id in ids && throw(ArgumentError("duplicate protection device id: $(d.id)"))
            push!(ids, d.id)
        end
        bus_set = Set{String}(e.bus_id for e in fault_envelopes)
        for p in pairs
            p.primary_id in ids || throw(ArgumentError("pair primary_id not found: $(p.primary_id)"))
            p.backup_id in ids || throw(ArgumentError("pair backup_id not found: $(p.backup_id)"))
            p.fault_bus_id in bus_set || throw(ArgumentError("pair fault_bus_id has no fault envelope: $(p.fault_bus_id)"))
        end
        for dmg in damage_specs
            dmg.protecting_device_id in ids || throw(ArgumentError("damage protecting_device_id not found: $(dmg.protecting_device_id)"))
            dmg.bus_id in bus_set || throw(ArgumentError("damage bus_id has no fault envelope: $(dmg.bus_id)"))
        end
        return new(
            String(name),
            AbstractProtectionDeviceSpec[d for d in devices],
            FaultEnvelopeInput[e for e in fault_envelopes],
            CoordinationPairSpec[p for p in pairs],
            AbstractThermalDamageSpec[dmg for dmg in damage_specs],
            String(source_fault_duty_hash),
        )
    end
end

struct ProtectionCoordinationSettings
    sweep_points::Int
    tcc_points::Int
    include_tolerances::Bool
    tcc_min_current_ka::Float64
    tcc_max_current_ka::Float64

    function ProtectionCoordinationSettings(;
        sweep_points::Integer = 41,
        tcc_points::Integer = 64,
        include_tolerances::Bool = true,
        tcc_min_current_ka::Real = NaN,
        tcc_max_current_ka::Real = NaN,
    )
        sweep_points >= 5 || throw(ArgumentError("sweep_points must be >= 5"))
        tcc_points >= 0 || throw(ArgumentError("tcc_points must be >= 0"))
        return new(Int(sweep_points), Int(tcc_points), include_tolerances, Float64(tcc_min_current_ka), Float64(tcc_max_current_ka))
    end
end

"""
    DeviceClearingRecord

Exact pickup/operate/clear time interval for a single device at a given fault
current, directly reusable by downstream arc-flash, reliability, and equipment
withstand studies.
"""
struct DeviceClearingRecord
    device_id::String
    bus_id::String
    device_kind::Symbol
    fault_current_ka::Float64
    pickup_current_ka::Float64
    multiple_of_pickup::Float64
    operate_time_s::Float64
    operate_time_min_s::Float64
    operate_time_max_s::Float64
    breaker_interrupt_s::Float64
    aux_delay_s::Float64
    clear_time_s::Float64
    clear_time_min_s::Float64
    clear_time_max_s::Float64
    active_element::Symbol
    i2t_let_through_ka2s::Float64
    ct_saturated::Bool
    ct_knee_ratio::Float64
end

struct CoordinationPairCheck
    primary_id::String
    backup_id::String
    fault_bus_id::String
    mode::Symbol
    i_min_checked_ka::Float64
    i_max_checked_ka::Float64
    min_margin_s::Float64
    critical_current_ka::Float64
    required_cti_s::Float64
    coordinated::Bool
    status::Symbol
    crossing_current_ka::Float64
    notes::Vector{String}
end

struct ThermalDamageCheck
    asset_id::String
    asset_kind::Symbol
    protecting_device_id::String
    bus_id::String
    fault_current_ka::Float64
    protecting_clear_max_s::Float64
    damage_withstand_s::Float64
    margin_s::Float64
    i2t_let_through_ka2s::Float64
    i2t_withstand_ka2s::Float64
    protected::Bool
    status::Symbol
end

struct TCCCurveSample
    device_id::String
    currents_ka::Vector{Float64}
    operate_nom_s::Vector{Float64}
    operate_min_s::Vector{Float64}
    operate_max_s::Vector{Float64}
    clear_nom_s::Vector{Float64}
    clear_min_s::Vector{Float64}
    clear_max_s::Vector{Float64}
end

"""
    ProtectionClearingResult

Canonical reusable protection coordination and clearing-time result consumed by
arc-flash (`REQ-ARCFLASH-001`), cable/transformer sizing, reliability, and
engineering reporting without reimplementing protection curve equations.
"""
struct ProtectionClearingResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    clearing_records::Vector{DeviceClearingRecord}
    pair_checks::Vector{CoordinationPairCheck}
    damage_checks::Vector{ThermalDamageCheck}
    tcc_curves::Dict{String, TCCCurveSample}
    all_coordinated::Bool
    all_damage_protected::Bool
    min_overall_margin_s::Float64
    source_fault_duty_hash::String
    input_signature::String
    unresolved_cases::Vector{String}
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

"""
    extract_fault_envelopes(max_result::FaultDutyResult, min_result::FaultDutyResult; fault_type=:three_phase)

Build typed [`FaultEnvelopeInput`](@ref) records directly from paired maximum
and minimum [`FaultDutyResult`](@ref) studies (IEC 60909, ANSI C37, unbalanced,
or DC), preserving bus IDs, X/R ratios, and provenance.
"""
function extract_fault_envelopes(
    max_result::FaultDutyResult,
    min_result::FaultDutyResult;
    fault_type::Symbol = :three_phase,
)
    validate_fault_duty_result(max_result)
    validate_fault_duty_result(min_result)
    envelopes = FaultEnvelopeInput[]
    for dmax in max_result.bus_duties
        dmax.fault_type == fault_type || continue
        dmax.ik_double_prime_ka > 0 || continue
        dmin = try
            fault_duty_for_bus(min_result, dmax.bus_id; fault_type = fault_type)
        catch
            dmax
        end
        imin = min(dmin.ik_double_prime_ka, dmax.ik_double_prime_ka)
        imax = max(dmin.ik_double_prime_ka, dmax.ik_double_prime_ka)
        imin > 0 || continue
        push!(envelopes, FaultEnvelopeInput(
            bus_id = dmax.bus_id,
            fault_type = fault_type,
            i_min_ka = imin,
            i_max_ka = imax,
            x_over_r = max(0.0, dmax.x_over_r),
            source_standard = max_result.standard.standard_id,
        ))
    end
    isempty(envelopes) && throw(ArgumentError("no positive fault duties found for fault_type=$fault_type"))
    combined_hash = bytes2hex(sha256("$(max_result.input_signature):$(min_result.input_signature):$(fault_type)"))
    return envelopes, combined_hash
end

function extract_fault_envelopes(result::FaultDutyResult; fault_type::Symbol = :three_phase)
    return extract_fault_envelopes(result, result; fault_type = fault_type)
end

"""
    clearing_time_for_bus(result::ProtectionClearingResult, bus_id::AbstractString; device_id=nothing, regime=:max_fault)

Extract the [`DeviceClearingRecord`](@ref) for `bus_id` (optionally filtered by
`device_id`), selecting the maximum-fault or minimum-fault clearing record for
downstream arc-flash or thermal-withstand consumers.
"""
function clearing_time_for_bus(
    result::ProtectionClearingResult,
    bus_id::AbstractString;
    device_id::Union{Nothing, AbstractString} = nothing,
    regime::Symbol = :max_fault,
)
    target_bus = String(bus_id)
    target_dev = device_id === nothing ? nothing : String(device_id)
    matches = [
        r for r in result.clearing_records
        if r.bus_id == target_bus && (target_dev === nothing || r.device_id == target_dev)
    ]
    isempty(matches) && throw(KeyError((target_bus, target_dev)))
    if regime == :max_fault
        return matches[argmax([r.fault_current_ka for r in matches])]
    elseif regime == :min_fault
        return matches[argmin([r.fault_current_ka for r in matches])]
    else
        throw(ArgumentError("regime must be :max_fault or :min_fault"))
    end
end

function validate_protection_clearing_result(result::ProtectionClearingResult)
    isempty(result.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    for r in result.clearing_records
        if isfinite(r.clear_time_s)
            r.clear_time_min_s <= r.clear_time_s + 1e-12 && r.clear_time_s <= r.clear_time_max_s + 1e-12 ||
                throw(ArgumentError("device $(r.device_id) violates clear_time_min <= clear_time <= clear_time_max"))
            r.operate_time_min_s <= r.operate_time_s + 1e-12 && r.operate_time_s <= r.operate_time_max_s + 1e-12 ||
                throw(ArgumentError("device $(r.device_id) violates operate_time_min <= operate_time <= operate_time_max"))
        end
    end
    for p in result.pair_checks
        expected = p.status == :coordinated
        p.coordinated == expected || throw(ArgumentError("inconsistent coordinated flag on $(p.primary_id)->$(p.backup_id)"))
    end
    return true
end

function protection_coordination_signature(
    case::ProtectionCoordinationCase,
    settings::ProtectionCoordinationSettings = ProtectionCoordinationSettings(),
)
    parts = String[
        "aimora-protection-coord-v1",
        case.name,
        case.source_fault_duty_hash,
        "$(settings.sweep_points):$(settings.tcc_points):$(settings.include_tolerances)",
    ]
    for d in case.devices
        push!(parts, repr(d))
    end
    for e in case.fault_envelopes
        push!(parts, "$(e.bus_id):$(e.fault_type):$(e.i_min_ka):$(e.i_max_ka):$(e.x_over_r)")
    end
    for p in case.pairs
        push!(parts, "$(p.primary_id)->$(p.backup_id)@$(p.fault_bus_id):$(p.cti_s):$(p.current_ratio_backup_over_primary):$(p.mode)")
    end
    for dmg in case.damage_specs
        push!(parts, repr(dmg))
    end
    return bytes2hex(sha256(join(parts, "\n")))
end

function _execute_protection_coordination end
function _execute_solve_coordinated_tms end

function run_protection_coordination(
    case::ProtectionCoordinationCase;
    settings::ProtectionCoordinationSettings = ProtectionCoordinationSettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_protection_coordination, :protection_coordination;
        message = "Static protection coordination requires an activated AIMORA solver backend.",
    )
    return _execute_protection_coordination(backend, case, settings)
end

function solve_coordinated_tms(
    primary::AbstractProtectionDeviceSpec,
    backup::OvercurrentRelaySpec,
    envelope::FaultEnvelopeInput;
    cti_s::Real = 0.25,
    current_ratio_backup_over_primary::Real = 1.0,
    settings::ProtectionCoordinationSettings = ProtectionCoordinationSettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :solve_coordinated_tms, :protection_coordination;
        message = "Automated TMS coordination requires an activated AIMORA solver backend.",
    )
    return _execute_solve_coordinated_tms(
        backend, primary, backup, envelope,
        Float64(cti_s), Float64(current_ratio_backup_over_primary), settings,
    )
end

end
