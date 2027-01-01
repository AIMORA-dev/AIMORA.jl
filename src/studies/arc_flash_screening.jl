module ArcFlashScreeningStudy

using SHA
using ..AIMORA: SolverUnavailableResult, active_solver_backend, _solver_unavailable_result
using ..FaultDuty
using ..ProtectionCoordinationStudy

export ARC_FLASH_CONTRACT_VERSION,
       ARC_FLASH_STANDARD_ID,
       ARC_FLASH_NON_CERTIFICATION_NOTICE,
       EnclosureGeometrySpec,
       ACArcFlashBusSpec,
       DCArcFlashBusSpec,
       ArcFlashScreeningCase,
       ArcFlashScreeningSettings,
       ArcFlashBusResult,
       ArcFlashScreeningResult,
       build_ac_arc_flash_buses,
       build_dc_arc_flash_buses,
       arc_flash_signature,
       validate_arc_flash_result,
       run_arc_flash_screening

const ARC_FLASH_CONTRACT_VERSION = v"0.1.0"
const ARC_FLASH_STANDARD_ID = "IEEE 1584-2018 / Ralph Lee (1982) / Ammerman-Doan DC (2010) / Stokes-Oppenlander (1991)"
const ARC_FLASH_NON_CERTIFICATION_NOTICE =
    "Analytical engineering screening output only; NOT a statutory PPE assignment, workplace safety certification, or regulatory arc-flash label approval."

const SUPPORTED_ELECTRODE_CONFIGS = (:VCB, :VCBB, :HCB, :VOA, :HOA)
const SUPPORTED_AC_METHODS = (:ieee_1584_2018, :lee_theoretical, :auto)
const SUPPORTED_DC_METHODS = (:dc_maximum_power, :dc_stokes_oppenlander)

"""
    EnclosureGeometrySpec

Enclosure dimensions in millimeters (`width_mm`, `height_mm`, `depth_mm`) used
for IEEE 1584-2018 enclosure size correction factor (`CF`) and DC box-enclosure
reflection multiplier (`enclosure_type = :box` vs `:open_air`).
"""
struct EnclosureGeometrySpec
    enclosure_type::Symbol
    width_mm::Float64
    height_mm::Float64
    depth_mm::Float64

    function EnclosureGeometrySpec(;
        enclosure_type::Symbol = :box,
        width_mm::Real = 508.0,
        height_mm::Real = 508.0,
        depth_mm::Real = 508.0,
    )
        enclosure_type in (:box, :open_air) || throw(ArgumentError("enclosure_type must be :box or :open_air"))
        width_mm > 0 && height_mm > 0 && depth_mm > 0 ||
            throw(ArgumentError("enclosure width_mm, height_mm, and depth_mm must be positive"))
        return new(enclosure_type, Float64(width_mm), Float64(height_mm), Float64(depth_mm))
    end
end

"""
    ACArcFlashBusSpec

AC arc-flash evaluation location specification. Clearing time may be supplied
directly (`clearing_time_s`, optional `min_arc_clearing_time_s`) or computed
dynamically at BOTH nominal `I_arc` and reduced minimum arcing current
`I_arc_min` by attaching an upstream [`AbstractProtectionDeviceSpec`](@ref).
"""
struct ACArcFlashBusSpec
    bus_id::String
    nominal_kv::Float64
    bolted_fault_ka::Float64
    electrode_config::Symbol
    conductor_gap_mm::Float64
    working_distance_mm::Float64
    enclosure::EnclosureGeometrySpec
    clearing_time_s::Float64
    min_arc_clearing_time_s::Float64
    method::Symbol
    protecting_device::Union{Nothing, AbstractProtectionDeviceSpec}
    source_device_id::String

    function ACArcFlashBusSpec(;
        bus_id::AbstractString,
        nominal_kv::Real,
        bolted_fault_ka::Real,
        electrode_config::Symbol = :VCB,
        conductor_gap_mm::Real = 32.0,
        working_distance_mm::Real = 455.0,
        enclosure::EnclosureGeometrySpec = EnclosureGeometrySpec(),
        clearing_time_s::Real = NaN,
        min_arc_clearing_time_s::Real = NaN,
        method::Symbol = :auto,
        protecting_device::Union{Nothing, AbstractProtectionDeviceSpec} = nothing,
        source_device_id::AbstractString = "",
    )
        isempty(strip(bus_id)) && throw(ArgumentError("bus_id must be non-empty"))
        nominal_kv > 0 && isfinite(nominal_kv) || throw(ArgumentError("nominal_kv must be finite and positive"))
        bolted_fault_ka > 0 && isfinite(bolted_fault_ka) || throw(ArgumentError("bolted_fault_ka must be finite and positive"))
        electrode_config in SUPPORTED_ELECTRODE_CONFIGS ||
            throw(ArgumentError("electrode_config must be one of $SUPPORTED_ELECTRODE_CONFIGS"))
        conductor_gap_mm > 0 && isfinite(conductor_gap_mm) || throw(ArgumentError("conductor_gap_mm must be positive"))
        working_distance_mm > 0 && isfinite(working_distance_mm) || throw(ArgumentError("working_distance_mm must be positive"))
        method in SUPPORTED_AC_METHODS || throw(ArgumentError("method must be one of $SUPPORTED_AC_METHODS"))
        if protecting_device === nothing
            isfinite(clearing_time_s) && clearing_time_s > 0 ||
                throw(ArgumentError("clearing_time_s must be finite and positive when protecting_device is not attached"))
        end
        return new(
            String(bus_id), Float64(nominal_kv), Float64(bolted_fault_ka),
            electrode_config, Float64(conductor_gap_mm), Float64(working_distance_mm),
            enclosure, Float64(clearing_time_s), Float64(min_arc_clearing_time_s),
            method, protecting_device, String(source_device_id),
        )
    end
end

"""
    DCArcFlashBusSpec

DC arc-flash evaluation location specification supporting Ammerman/Doan
maximum-power (`:dc_maximum_power`) and Stokes & Oppenlander nonlinear series
DC arc (`:dc_stokes_oppenlander`) methods.
"""
struct DCArcFlashBusSpec
    bus_id::String
    nominal_v_dc::Float64
    bolted_fault_ka::Float64
    conductor_gap_mm::Float64
    working_distance_mm::Float64
    enclosure::EnclosureGeometrySpec
    clearing_time_s::Float64
    method::Symbol
    box_multiplier::Float64
    source_device_id::String

    function DCArcFlashBusSpec(;
        bus_id::AbstractString,
        nominal_v_dc::Real,
        bolted_fault_ka::Real,
        conductor_gap_mm::Real = 25.0,
        working_distance_mm::Real = 455.0,
        enclosure::EnclosureGeometrySpec = EnclosureGeometrySpec(),
        clearing_time_s::Real,
        method::Symbol = :dc_maximum_power,
        box_multiplier::Real = 3.0,
        source_device_id::AbstractString = "",
    )
        isempty(strip(bus_id)) && throw(ArgumentError("bus_id must be non-empty"))
        nominal_v_dc > 0 && isfinite(nominal_v_dc) || throw(ArgumentError("nominal_v_dc must be finite and positive"))
        bolted_fault_ka > 0 && isfinite(bolted_fault_ka) || throw(ArgumentError("bolted_fault_ka must be finite and positive"))
        conductor_gap_mm > 0 && isfinite(conductor_gap_mm) || throw(ArgumentError("conductor_gap_mm must be positive"))
        working_distance_mm > 0 && isfinite(working_distance_mm) || throw(ArgumentError("working_distance_mm must be positive"))
        clearing_time_s > 0 && isfinite(clearing_time_s) || throw(ArgumentError("clearing_time_s must be finite and positive"))
        method in SUPPORTED_DC_METHODS || throw(ArgumentError("method must be one of $SUPPORTED_DC_METHODS"))
        box_multiplier >= 1.0 && isfinite(box_multiplier) || throw(ArgumentError("box_multiplier must be >= 1.0"))
        return new(
            String(bus_id), Float64(nominal_v_dc), Float64(bolted_fault_ka),
            Float64(conductor_gap_mm), Float64(working_distance_mm),
            enclosure, Float64(clearing_time_s), method, Float64(box_multiplier), String(source_device_id),
        )
    end
end

struct ArcFlashScreeningCase
    name::String
    ac_buses::Vector{ACArcFlashBusSpec}
    dc_buses::Vector{DCArcFlashBusSpec}
    source_fault_duty_hash::String
    source_protection_hash::String

    function ArcFlashScreeningCase(;
        name::AbstractString = "arc_flash_screening",
        ac_buses::AbstractVector{ACArcFlashBusSpec} = ACArcFlashBusSpec[],
        dc_buses::AbstractVector{DCArcFlashBusSpec} = DCArcFlashBusSpec[],
        source_fault_duty_hash::AbstractString = "",
        source_protection_hash::AbstractString = "",
    )
        (isempty(ac_buses) && isempty(dc_buses)) &&
            throw(ArgumentError("at least one AC or DC arc-flash bus spec is required"))
        return new(
            String(name),
            ACArcFlashBusSpec[b for b in ac_buses],
            DCArcFlashBusSpec[b for b in dc_buses],
            String(source_fault_duty_hash),
            String(source_protection_hash),
        )
    end
end

struct ArcFlashScreeningSettings
    max_clearing_time_cap_s::Float64
    apply_two_second_cap::Bool
    evaluate_min_arc_sensitivity::Bool
    burn_threshold_j_cm2::Float64
    include_device_tolerances::Bool

    function ArcFlashScreeningSettings(;
        max_clearing_time_cap_s::Real = 2.0,
        apply_two_second_cap::Bool = false,
        evaluate_min_arc_sensitivity::Bool = true,
        burn_threshold_j_cm2::Real = 5.0,
        include_device_tolerances::Bool = true,
    )
        max_clearing_time_cap_s > 0 && isfinite(max_clearing_time_cap_s) ||
            throw(ArgumentError("max_clearing_time_cap_s must be positive"))
        burn_threshold_j_cm2 > 0 && isfinite(burn_threshold_j_cm2) ||
            throw(ArgumentError("burn_threshold_j_cm2 must be positive"))
        return new(
            Float64(max_clearing_time_cap_s), apply_two_second_cap,
            evaluate_min_arc_sensitivity, Float64(burn_threshold_j_cm2), include_device_tolerances,
        )
    end
end

struct ArcFlashBusResult
    bus_id::String
    domain::Symbol
    method_used::Symbol
    nominal_kv::Float64
    bolted_fault_ka::Float64
    arcing_current_nom_ka::Float64
    arcing_current_min_ka::Float64
    arc_voltage_v::Float64
    arc_power_mw::Float64
    clearing_time_nom_s::Float64
    clearing_time_min_arc_s::Float64
    governing_clearing_time_s::Float64
    governing_scenario::Symbol
    enclosure_cf::Float64
    incident_energy_nom_j_cm2::Float64
    incident_energy_min_arc_j_cm2::Float64
    incident_energy_j_cm2::Float64
    incident_energy_cal_cm2::Float64
    arc_flash_boundary_mm::Float64
    arc_flash_boundary_m::Float64
    de_dt_cal_cm2_per_s::Float64
    advisory_energy_band::Symbol
    within_standard_domain::Bool
    two_second_cap_applied::Bool
    arc_sustained::Bool
    clearing_resolved::Bool
    nominal_arc_cleared::Bool
    min_arc_cleared::Bool
    source_device_id::String
    warnings::Vector{String}
end

struct ArcFlashScreeningResult
    status::Symbol
    converged::Bool
    standard::StandardReference
    non_certification_notice::String
    bus_results::Vector{ArcFlashBusResult}
    worst_incident_energy_cal_cm2::Float64
    worst_bus_id::String
    all_within_domain::Bool
    all_clearing_resolved::Bool
    source_fault_duty_hash::String
    source_protection_hash::String
    input_signature::String
    warnings::Vector{String}
    diagnostics::Dict{String, Any}
end

"""
    build_ac_arc_flash_buses(fault_result::FaultDutyResult, prot_result::ProtectionClearingResult; ...)

Construct [`ACArcFlashBusSpec`](@ref) entries directly from canonical Stage F
[`FaultDutyResult`](@ref) and Stage G [`ProtectionClearingResult`](@ref),
binding bolted fault current, bus nominal kV, maximum worst-case clearing time,
and cryptographic provenance hashes.
"""
function build_ac_arc_flash_buses(
    fault_result::FaultDutyResult,
    prot_result::ProtectionClearingResult;
    fault_type::Symbol = :three_phase,
    electrode_config::Symbol = :VCB,
    conductor_gap_mm::Union{Nothing, Real} = nothing,
    working_distance_mm::Union{Nothing, Real} = nothing,
    enclosure::EnclosureGeometrySpec = EnclosureGeometrySpec(),
    method::Symbol = :auto,
    device_lookup::Dict{String, AbstractProtectionDeviceSpec} = Dict{String, AbstractProtectionDeviceSpec}(),
)
    validate_fault_duty_result(fault_result)
    validate_protection_clearing_result(prot_result)
    specs = ACArcFlashBusSpec[]
    for d in fault_result.bus_duties
        d.fault_type == fault_type || continue
        d.ik_double_prime_ka > 0 || continue
        rec = try
            clearing_time_for_bus(prot_result, d.bus_id; regime = :max_fault)
        catch
            continue
        end
        isfinite(rec.clear_time_max_s) && rec.clear_time_max_s > 0 || continue
        # IEEE 1584-2018 Table 8 typical default gap & working distance by voltage class if not explicitly overridden
        gap = conductor_gap_mm !== nothing ? Float64(conductor_gap_mm) :
            (d.nominal_kv <= 0.6 ? 32.0 : (d.nominal_kv <= 5.0 ? 104.0 : 152.0))
        wd = working_distance_mm !== nothing ? Float64(working_distance_mm) :
            (d.nominal_kv <= 0.6 ? 455.0 : 910.0)
        dev = get(device_lookup, rec.device_id, nothing)
        push!(specs, ACArcFlashBusSpec(
            bus_id = d.bus_id,
            nominal_kv = d.nominal_kv,
            bolted_fault_ka = d.ik_double_prime_ka,
            electrode_config = electrode_config,
            conductor_gap_mm = gap,
            working_distance_mm = wd,
            enclosure = enclosure,
            clearing_time_s = rec.clear_time_max_s,
            method = method,
            protecting_device = dev,
            source_device_id = rec.device_id,
        ))
    end
    isempty(specs) && throw(ArgumentError("no matched bus fault duty + protection clearing records found"))
    return specs, fault_result.input_signature, prot_result.input_signature
end

"""
    build_dc_arc_flash_buses(dc_fault_result::FaultDutyResult; clearing_times_s, ...)

Construct [`DCArcFlashBusSpec`](@ref) entries directly from a Stage F DC
[`FaultDutyResult`](@ref) (`DCShortCircuitStudy`) with clearing times derived
either from the DC fault study's `fault_duration_s` / breaker clearing time or
an explicit per-bus dictionary.
"""
function build_dc_arc_flash_buses(
    dc_fault_result::FaultDutyResult;
    clearing_times_s::Dict{String, Float64} = Dict{String, Float64}(),
    method::Symbol = :dc_maximum_power,
    conductor_gap_mm::Real = 25.0,
    working_distance_mm::Real = 455.0,
    enclosure::EnclosureGeometrySpec = EnclosureGeometrySpec(),
)
    validate_fault_duty_result(dc_fault_result)
    specs = DCArcFlashBusSpec[]
    for d in dc_fault_result.bus_duties
        d.ik_double_prime_ka > 0 || continue
        t_clr = get(clearing_times_s, d.bus_id, d.breaking_time_s > 0 ? d.breaking_time_s : d.fault_duration_s)
        push!(specs, DCArcFlashBusSpec(
            bus_id = d.bus_id,
            nominal_v_dc = d.nominal_kv * 1000.0,
            bolted_fault_ka = d.ik_double_prime_ka,
            conductor_gap_mm = conductor_gap_mm,
            working_distance_mm = working_distance_mm,
            enclosure = enclosure,
            clearing_time_s = t_clr,
            method = method,
        ))
    end
    isempty(specs) && throw(ArgumentError("no positive DC bus duties found"))
    return specs, dc_fault_result.input_signature
end

function validate_arc_flash_result(res::ArcFlashScreeningResult)
    isempty(res.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    res.standard.conformance_claim == :analytical_implementation ||
        throw(ArgumentError("arc-flash screening must declare conformance_claim = :analytical_implementation"))
    !isempty(res.non_certification_notice) || throw(ArgumentError("non_certification_notice must be non-empty"))
    expected_all_resolved = all(b -> b.clearing_resolved, res.bus_results)
    res.all_clearing_resolved == expected_all_resolved ||
        throw(ArgumentError("all_clearing_resolved flag inconsistent with bus_results"))
    if !res.all_clearing_resolved
        res.status == :unresolved_clearing ||
            throw(ArgumentError("unresolved arc-flash clearing must set status = :unresolved_clearing"))
        !res.converged ||
            throw(ArgumentError("unresolved arc-flash clearing must set converged = false"))
        !isfinite(res.worst_incident_energy_cal_cm2) ||
            throw(ArgumentError("unresolved arc-flash clearing must report non-finite worst_incident_energy_cal_cm2"))
    end
    for b in res.bus_results
        if !b.clearing_resolved
            !isfinite(b.governing_clearing_time_s) ||
                throw(ArgumentError("unresolved clearing on $(b.bus_id) must have non-finite governing_clearing_time_s"))
            !isfinite(b.incident_energy_cal_cm2) ||
                throw(ArgumentError("unresolved clearing on $(b.bus_id) must have non-finite incident_energy_cal_cm2"))
            !isfinite(b.arc_flash_boundary_mm) ||
                throw(ArgumentError("unresolved clearing on $(b.bus_id) must have non-finite arc_flash_boundary_mm"))
            b.advisory_energy_band == :unresolved_no_clearing ||
                throw(ArgumentError("unresolved clearing on $(b.bus_id) must set advisory_energy_band = :unresolved_no_clearing"))
            !b.two_second_cap_applied ||
                throw(ArgumentError("unresolved clearing on $(b.bus_id) must not claim two_second_cap_applied = true"))
            b.governing_scenario in (:unresolved_clearing_nominal, :unresolved_clearing_min_arc, :unresolved_clearing_both) ||
                throw(ArgumentError("invalid unresolved governing_scenario $(b.governing_scenario) on $(b.bus_id)"))
            !isempty(b.warnings) ||
                throw(ArgumentError("unresolved clearing on $(b.bus_id) must emit explicit warnings"))
        elseif b.arc_sustained
            (isfinite(b.incident_energy_j_cm2) && b.incident_energy_j_cm2 >= 0.0) ||
                throw(ArgumentError("invalid incident_energy_j_cm2 on $(b.bus_id)"))
            abs(b.incident_energy_cal_cm2 - b.incident_energy_j_cm2 / 4.184) <= 1e-10 * max(1.0, b.incident_energy_cal_cm2) ||
                throw(ArgumentError("inconsistent J/cm^2 vs cal/cm^2 conversion on $(b.bus_id)"))
            (isfinite(b.arc_flash_boundary_mm) && b.arc_flash_boundary_mm >= 0.0) ||
                throw(ArgumentError("invalid arc_flash_boundary_mm on $(b.bus_id)"))
            b.advisory_energy_band != :unresolved_no_clearing ||
                throw(ArgumentError("resolved bus $(b.bus_id) cannot use :unresolved_no_clearing band"))
        end
    end
    return true
end

function arc_flash_signature(
    case::ArcFlashScreeningCase,
    settings::ArcFlashScreeningSettings = ArcFlashScreeningSettings(),
)
    parts = String[
        "aimora-arc-flash-v1",
        case.name,
        case.source_fault_duty_hash,
        case.source_protection_hash,
        "$(settings.max_clearing_time_cap_s):$(settings.apply_two_second_cap):$(settings.evaluate_min_arc_sensitivity):$(settings.burn_threshold_j_cm2)",
    ]
    for b in case.ac_buses
        push!(parts, repr(b))
    end
    for b in case.dc_buses
        push!(parts, repr(b))
    end
    return bytes2hex(sha256(join(parts, "\n")))
end

function _execute_arc_flash_screening end

function run_arc_flash_screening(
    case::ArcFlashScreeningCase;
    settings::ArcFlashScreeningSettings = ArcFlashScreeningSettings(),
    backend = active_solver_backend(),
)
    backend === nothing && return _solver_unavailable_result(
        :run_arc_flash_screening, :arc_flash_screening;
        message = "Arc-flash screening requires an activated AIMORA solver backend.",
    )
    return _execute_arc_flash_screening(backend, case, settings)
end

end
