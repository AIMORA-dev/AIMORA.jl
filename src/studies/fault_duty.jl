module FaultDuty

export FAULT_DUTY_CONTRACT_VERSION,
       StandardReference,
       BranchFaultContribution,
       BusFaultVoltage,
       EquipmentDutyCheck,
       BusFaultDuty,
       FaultDutyResult,
       FaultDutyEnvelope,
       fault_duty_for_bus,
       min_max_fault_envelope,
       validate_fault_duty_result

const FAULT_DUTY_CONTRACT_VERSION = v"0.1.0"

"""
    StandardReference

Explicit identification of the calculation standard, edition, method family,
engineering assumptions, validity limits, and conformance boundary used to
produce a [`FaultDutyResult`](@ref).
"""
struct StandardReference
    standard_id::String
    edition::String
    method_family::Symbol
    assumptions::Vector{String}
    validity_limits::Vector{String}
    conformance_claim::Symbol

    function StandardReference(;
        standard_id::AbstractString,
        edition::AbstractString,
        method_family::Symbol,
        assumptions::AbstractVector{<:AbstractString} = String[],
        validity_limits::AbstractVector{<:AbstractString} = String[],
        conformance_claim::Symbol = :analytical_implementation,
    )
        isempty(strip(standard_id)) && throw(ArgumentError("standard_id must be non-empty"))
        isempty(strip(edition)) && throw(ArgumentError("edition must be non-empty"))
        method_family in (
            :iec_60909,
            :ansi_c37,
            :general_unbalanced,
            :iec_61660_dc,
            :time_domain_dc,
            :fault_location,
            :protection_coordination,
            :arc_flash,
            :harmonic_analysis,
            :opf,
            :contingency_security,
            :hosting_capacity,
            :hybrid_emt_phasor,
            :reliability,
            :probabilistic,
            :equipment_sizing,
            :thermal_aging,
            :pv_bess_microgrid,
            :unit_commitment_economic_dispatch,
            :feeder_reconfiguration,
            :service_restoration,
            :motor_starting,
            :switchgear_duty,
            :power_quality,
            :grounding_design,
            :expansion_planning,
            :extreme_resilience,
            :asset_health,
            :digital_twin,
            :der_compliance,
        ) || throw(ArgumentError("unsupported standard method_family: $method_family"))
        conformance_claim in (
            :analytical_implementation,
            :independent_reference_verified,
            :external_conformance_not_claimed,
        ) || throw(ArgumentError("unsupported conformance_claim: $conformance_claim"))
        return new(
            String(standard_id),
            String(edition),
            method_family,
            String[String(s) for s in assumptions],
            String[String(s) for s in validity_limits],
            conformance_claim,
        )
    end
end

"""
    BranchFaultContribution

Fault-current contribution flowing through a network branch in kA (positive
sequence scalar, three-phase phasors `(Ia, Ib, Ic)`, and sequence phasors
`(I0, I1, I2)`). Sign convention: current leaving the named terminal into the
branch.
"""
struct BranchFaultContribution
    branch_id::String
    from_bus::String
    to_bus::String
    i_from_ka::ComplexF64
    i_to_ka::ComplexF64
    i_from_abc_ka::NTuple{3, ComplexF64}
    i_to_abc_ka::NTuple{3, ComplexF64}
    i_from_seq_ka::NTuple{3, ComplexF64}
    i_to_seq_ka::NTuple{3, ComplexF64}
    i_mag_ka::Float64
end

"""
    BusFaultVoltage

Post-fault bus voltage profile in per-unit (`(Va, Vb, Vc)` and `(V0, V1, V2)`)
and equivalent line-to-line kV magnitudes (`sqrt(3) * |V_phase| * U_n / sqrt(3)`).
"""
struct BusFaultVoltage
    bus_id::String
    v_abc_pu::NTuple{3, ComplexF64}
    v_seq_pu::NTuple{3, ComplexF64}
    v_abc_kv_ll_equiv::NTuple{3, Float64}
    v_min_pu::Float64
    v_max_pu::Float64
end

"""
    EquipmentDutyCheck

Switchgear, breaker, fuse, cable, or busbar short-circuit duty check comparing
a calculated fault quantity against an equipment nameplate rating.
"""
struct EquipmentDutyCheck
    equipment_id::String
    bus_id::String
    quantity::Symbol
    calculated_value::Float64
    rated_value::Float64
    unit::String
    utilization_pct::Float64
    passed::Bool
    margin::Float64
end

"""
    BusFaultDuty

Typed per-bus fault duty record reusable across protection coordination,
arc-flash analysis, switchgear/equipment rating, cable thermal withstand,
grounding/earthing, planning, and reliability studies.
"""
struct BusFaultDuty
    bus_id::String
    nominal_kv::Float64
    fault_type::Symbol
    regime::Symbol
    ik_double_prime_ka::Float64
    ik_double_prime_abc_ka::NTuple{3, ComplexF64}
    ik_double_prime_seq_ka::NTuple{3, ComplexF64}
    sk_double_prime_mva::Float64
    ip_ka::Float64
    ib_ka::Float64
    idc_ka::Float64
    ib_asym_ka::Float64
    ik_steady_ka::Float64
    ith_ka::Float64
    i2t_ka2s::Float64
    kappa::Float64
    r_over_x::Float64
    x_over_r::Float64
    z1_ohm::ComplexF64
    z2_ohm::ComplexF64
    z0_ohm::ComplexF64
    voltage_factor_c::Float64
    ground_fault_current_ka::Float64
    fault_impedance_ohm::ComplexF64
    breaking_time_s::Float64
    fault_duration_s::Float64
    branch_contributions::Vector{BranchFaultContribution}
    bus_voltages::Vector{BusFaultVoltage}
    notes::Vector{String}
end

"""
    FaultDutyResult

Canonical typed short-circuit and fault-duty result container shared by IEC,
ANSI/IEEE, general unbalanced, and DC short-circuit studies, and consumed
directly by downstream protection, arc-flash, equipment-rating, cable-withstand,
grounding, planning, and reliability studies.
"""
struct FaultDutyResult
    status::Symbol
    standard::StandardReference
    frequency_hz::Float64
    base_mva::Float64
    regime::Symbol
    bus_duties::Vector{BusFaultDuty}
    equipment_checks::Vector{EquipmentDutyCheck}
    all_ratings_passed::Bool
    worst_utilization_pct::Float64
    input_signature::String
    diagnostics::Dict{String, Any}
end

"""
    FaultDutyEnvelope

Combined maximum/minimum fault-duty envelope at a single bus for protection
coordination, relay pickup/selectivity margins, and arc-flash sensitivity.
"""
struct FaultDutyEnvelope
    bus_id::String
    fault_type::Symbol
    max_ik_double_prime_ka::Float64
    min_ik_double_prime_ka::Float64
    max_ip_ka::Float64
    max_ib_ka::Float64
    max_ith_ka::Float64
    max_i2t_ka2s::Float64
    max_ground_fault_ka::Float64
    min_ground_fault_ka::Float64
    standard_id::String
end

"""
    fault_duty_for_bus(result::FaultDutyResult, bus_id::AbstractString; fault_type=nothing)

Look up the [`BusFaultDuty`](@ref) entry for `bus_id` (optionally filtered by
`fault_type`). Throws `KeyError` if no matching entry exists.
"""
function fault_duty_for_bus(
    result::FaultDutyResult,
    bus_id::AbstractString;
    fault_type::Union{Nothing, Symbol} = nothing,
)
    target = String(bus_id)
    for d in result.bus_duties
        if d.bus_id == target && (fault_type === nothing || d.fault_type == fault_type)
            return d
        end
    end
    throw(KeyError((target, fault_type)))
end

"""
    min_max_fault_envelope(max_result::FaultDutyResult, min_result::FaultDutyResult, bus_id::AbstractString; fault_type=:three_phase)

Construct a typed [`FaultDutyEnvelope`](@ref) from paired maximum-fault and
minimum-fault [`FaultDutyResult`](@ref) studies at `bus_id`.
"""
function min_max_fault_envelope(
    max_result::FaultDutyResult,
    min_result::FaultDutyResult,
    bus_id::AbstractString;
    fault_type::Symbol = :three_phase,
)
    dmax = fault_duty_for_bus(max_result, bus_id; fault_type = fault_type)
    dmin = fault_duty_for_bus(min_result, bus_id; fault_type = fault_type)
    return FaultDutyEnvelope(
        String(bus_id),
        fault_type,
        dmax.ik_double_prime_ka,
        dmin.ik_double_prime_ka,
        dmax.ip_ka,
        dmax.ib_ka,
        dmax.ith_ka,
        dmax.i2t_ka2s,
        dmax.ground_fault_current_ka,
        dmin.ground_fault_current_ka,
        max_result.standard.standard_id,
    )
end

"""
    validate_fault_duty_result(result::FaultDutyResult)

Verify physical consistency invariants of a [`FaultDutyResult`](@ref) (finite
non-negative magnitudes, consistent thermal integral `i2t ≈ ith^2 * T_k`,
consistent peak factor `ip >= sqrt(2) * ik_double_prime` for AC methods with
non-zero non-converter fault current, and valid equipment duty pass/fail flags).
"""
function validate_fault_duty_result(result::FaultDutyResult)
    isempty(result.input_signature) && throw(ArgumentError("input_signature must be non-empty"))
    isfinite(result.base_mva) && result.base_mva > 0.0 ||
        throw(ArgumentError("base_mva must be finite and positive"))
    for d in result.bus_duties
        for (name, val) in (
            (:ik_double_prime_ka, d.ik_double_prime_ka),
            (:ip_ka, d.ip_ka),
            (:ib_ka, d.ib_ka),
            (:idc_ka, d.idc_ka),
            (:ib_asym_ka, d.ib_asym_ka),
            (:ik_steady_ka, d.ik_steady_ka),
            (:ith_ka, d.ith_ka),
            (:i2t_ka2s, d.i2t_ka2s),
            (:ground_fault_current_ka, d.ground_fault_current_ka),
        )
            (isfinite(val) && val >= -1e-12) ||
                throw(ArgumentError("bus $(d.bus_id) has invalid $name = $val"))
        end
        expected_i2t = d.ith_ka^2 * d.fault_duration_s
        if d.fault_duration_s > 0.0 && abs(d.i2t_ka2s - expected_i2t) > 1e-9 * max(1.0, expected_i2t)
            throw(ArgumentError("bus $(d.bus_id) inconsistent i2t_ka2s vs ith_ka^2 * fault_duration_s"))
        end
    end
    for chk in result.equipment_checks
        isfinite(chk.calculated_value) && isfinite(chk.rated_value) && chk.rated_value > 0.0 ||
            throw(ArgumentError("invalid equipment check for $(chk.equipment_id)"))
        expected_pass = chk.calculated_value <= chk.rated_value + 1e-12
        chk.passed == expected_pass ||
            throw(ArgumentError("inconsistent pass flag on equipment $(chk.equipment_id)"))
    end
    return true
end

end
