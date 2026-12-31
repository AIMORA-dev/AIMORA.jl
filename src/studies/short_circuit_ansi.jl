module ANSIShortCircuitStudy

using SHA
using ..FaultDuty
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                _solver_unavailable_result

export ANSI_SHORT_CIRCUIT_CONTRACT_VERSION,
       ANSI_C37_STANDARD_ID,
       ANSI_C37_EDITION,
       ANSIBusSpec,
       ANSIUtilitySpec,
       ANSILineSpec,
       ANSITransformerSpec,
       ANSIGeneratorSpec,
       ANSIMotorSpec,
       ANSIConverterIBRSpec,
       ANSIBreakerRatingSpec,
       ANSIShortCircuitCase,
       ANSIShortCircuitSettings,
       ANSIBusDutyDetail,
       ansi_contact_parting_time_s,
       ansi_s_factor,
       ansi_momentary_rms_factor,
       ansi_peak_crest_factor,
       ansi_interrupting_mf,
       ansi_lv_mf,
       ansi_machine_reactance_multiplier,
       ansi_bus_duty_detail,
       validate_ansi_short_circuit_case,
       ansi_short_circuit_signature,
       run_ansi_short_circuit

const ANSI_SHORT_CIRCUIT_CONTRACT_VERSION = v"0.1.0"
const ANSI_C37_STANDARD_ID = "IEEE Std C37.010-2016 / C37.5 / C37.13"
const ANSI_C37_EDITION = "IEEE C37.010-2016 (Symmetrical), C37.5 (Total-Current), C37.13-2015 (LV)"

"""
    ANSIBusSpec

Bus specification for an ANSI/IEEE C37 short-circuit network.
- `prefault_v_pu`: pre-fault bus voltage multiplier (default `1.0` pu; `1.05` pu for conservative HV studies).
"""
struct ANSIBusSpec
    id::String
    nominal_kv::Float64
    prefault_v_pu::Float64

    function ANSIBusSpec(
        id::AbstractString,
        nominal_kv::Real;
        prefault_v_pu::Real = 1.0,
    )
        isempty(strip(id)) && throw(ArgumentError("bus id must be non-empty"))
        kv = Float64(nominal_kv); vpu = Float64(prefault_v_pu)
        (isfinite(kv) && kv > 0.0) || throw(ArgumentError("nominal_kv must be > 0"))
        (isfinite(vpu) && vpu > 0.0 && vpu <= 1.25) ||
            throw(ArgumentError("prefault_v_pu must be in (0, 1.25]"))
        return new(String(id), kv, vpu)
    end
end

"""
    ANSIUtilitySpec

Remote utility source (no AC decay, NACD = 1.0 contribution) specified by
three-phase symmetrical fault MVA (`mva_3ph`) and `x_over_r`, plus optional
single-line-to-ground fault MVA (`mva_slg`) or zero-sequence ratios.
"""
struct ANSIUtilitySpec
    id::String
    bus_id::String
    mva_3ph::Float64
    x_over_r::Float64
    x0_over_x1::Float64
    x0_over_r0::Float64

    function ANSIUtilitySpec(
        id::AbstractString,
        bus_id::AbstractString;
        mva_3ph::Real,
        x_over_r::Real = 15.0,
        x0_over_x1::Real = 1.0,
        x0_over_r0::Real = x_over_r,
    )
        isempty(strip(id)) && throw(ArgumentError("utility id must be non-empty"))
        mva = Float64(mva_3ph); xr = Float64(x_over_r)
        x0x1 = Float64(x0_over_x1); x0r0 = Float64(x0_over_r0)
        (isfinite(mva) && mva > 0.0) || throw(ArgumentError("mva_3ph must be > 0"))
        (isfinite(xr) && xr > 0.0) || throw(ArgumentError("x_over_r must be > 0"))
        (isfinite(x0x1) && x0x1 >= 0.0) || throw(ArgumentError("x0_over_x1 must be >= 0"))
        (isfinite(x0r0) && x0r0 > 0.0) || throw(ArgumentError("x0_over_r0 must be > 0"))
        return new(String(id), String(bus_id), mva, xr, x0x1, x0r0)
    end
end

"""
    ANSILineSpec

Line, cable, or busway branch with ohms at the nominal voltage of `from_bus`.
"""
struct ANSILineSpec
    id::String
    from_bus::String
    to_bus::String
    r1_ohm::Float64
    x1_ohm::Float64
    r0_ohm::Float64
    x0_ohm::Float64
    in_service::Bool

    function ANSILineSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r1_ohm::Real,
        x1_ohm::Real,
        r0_ohm::Real = 3.0 * r1_ohm,
        x0_ohm::Real = 3.0 * x1_ohm,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("line id must be non-empty"))
        r1 = Float64(r1_ohm); x1 = Float64(x1_ohm)
        r0 = Float64(r0_ohm); x0 = Float64(x0_ohm)
        (isfinite(r1) && r1 >= 0.0 && isfinite(x1) && x1 >= 0.0 && (r1 > 0.0 || x1 > 0.0)) ||
            throw(ArgumentError("line $id must have non-negative non-zero impedance"))
        (isfinite(r0) && r0 >= 0.0 && isfinite(x0) && x0 >= 0.0) ||
            throw(ArgumentError("line $id zero-sequence impedance must be >= 0"))
        return new(String(id), String(from_bus), String(to_bus), r1, x1, r0, x0, in_service)
    end
end

"""
    ANSITransformerSpec

Two-winding transformer per IEEE C37.010 (NO IEC `K_T` correction; uses exact
nameplate impedance `z_pct` and `x_over_r` ratio, plus vector-group zero-sequence
topology and neutral grounding impedances `zn_hv_ohm`, `zn_lv_ohm`).
"""
struct ANSITransformerSpec
    id::String
    hv_bus::String
    lv_bus::String
    mva::Float64
    z_pct::Float64
    x_over_r::Float64
    vector_group::Symbol
    x0_over_x1::Float64
    zn_hv_ohm::ComplexF64
    zn_lv_ohm::ComplexF64
    in_service::Bool

    function ANSITransformerSpec(
        id::AbstractString,
        hv_bus::AbstractString,
        lv_bus::AbstractString;
        mva::Real,
        z_pct::Real,
        x_over_r::Real = 15.0,
        vector_group::Symbol = :Dyn,
        x0_over_x1::Real = 1.0,
        zn_hv_ohm::Number = 0.0 + 0.0im,
        zn_lv_ohm::Number = 0.0 + 0.0im,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("transformer id must be non-empty"))
        s = Float64(mva); zp = Float64(z_pct); xr = Float64(x_over_r)
        (isfinite(s) && s > 0.0 && isfinite(zp) && zp > 0.0 && isfinite(xr) && xr > 0.0) ||
            throw(ArgumentError("transformer $id mva, z_pct, x_over_r must be > 0"))
        vector_group in (:YNyn, :YNd, :Dyn, :Dd, :Yyn, :YNy, :Yd, :Dy) ||
            throw(ArgumentError("unsupported vector_group: $vector_group"))
        return new(
            String(id), String(hv_bus), String(lv_bus), s, zp, xr,
            vector_group, Float64(x0_over_x1), ComplexF64(zn_hv_ohm), ComplexF64(zn_lv_ohm),
            in_service,
        )
    end
end

"""
    ANSIGeneratorSpec

Synchronous generator per IEEE C37.010 Table 1.
- `machine_class`: `:turbine_or_hydro_amortisseur` (`1.0 Xd''` momentary & interrupting),
  `:hydro_no_amortisseur` (`0.75 Xd'` momentary & interrupting), or `:condenser` (`1.0 Xd''`).
- `is_remote`: override for NACD classification (if `nothing`, classified automatically per C37.010:
  remote when fault contribution is `< 0.4` of terminal bolted fault, i.e. `X_ext >= 1.5 * Xd''`).
"""
struct ANSIGeneratorSpec
    id::String
    bus_id::String
    mva::Float64
    kv::Float64
    xd_pp_pu::Float64
    xd_p_pu::Float64
    x2_pu::Float64
    x0_pu::Float64
    x_over_r::Float64
    machine_class::Symbol
    grounded::Bool
    zn_ohm::ComplexF64
    is_remote::Union{Nothing, Bool}
    in_service::Bool

    function ANSIGeneratorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        mva::Real,
        kv::Real,
        xd_pp_pu::Real,
        xd_p_pu::Real = 1.6 * xd_pp_pu,
        x2_pu::Real = xd_pp_pu,
        x0_pu::Real = 0.5 * xd_pp_pu,
        x_over_r::Real = 35.0,
        machine_class::Symbol = :turbine_or_hydro_amortisseur,
        grounded::Bool = true,
        zn_ohm::Number = 0.0 + 0.0im,
        is_remote::Union{Nothing, Bool} = nothing,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("generator id must be non-empty"))
        s = Float64(mva); v = Float64(kv)
        xdpp = Float64(xd_pp_pu); xdp = Float64(xd_p_pu)
        x2 = Float64(x2_pu); x0 = Float64(x0_pu); xr = Float64(x_over_r)
        (s > 0.0 && v > 0.0 && xdpp > 0.0 && xdp > 0.0 && x2 > 0.0 && x0 > 0.0 && xr > 0.0) ||
            throw(ArgumentError("generator $id ratings/reactances/x_over_r must be > 0"))
        machine_class in (:turbine_or_hydro_amortisseur, :hydro_no_amortisseur, :condenser) ||
            throw(ArgumentError("unsupported machine_class: $machine_class"))
        return new(
            String(id), String(bus_id), s, v, xdpp, xdp, x2, x0, xr,
            machine_class, grounded, ComplexF64(zn_ohm), is_remote, in_service,
        )
    end
end

"""
    ANSIMotorSpec

Rotating motor per IEEE C37.010 Table 1 reactance multiplier classes:
- `:synchronous_motor` (`1.0 X''` momentary, `1.5 X''` interrupting, omitted 30-cycle)
- `:induction_large` (`>= 1000 hp` @ <=1800 rpm or `>= 250 hp` @ 3600 rpm: `1.0 X''` mom, `1.5 X''` int)
- `:induction_medium` (`>= 50 hp`: `1.2 X''` mom, `3.0 X''` int)
- `:induction_small` (`< 50 hp`: `1.67 X''` mom, omitted from interrupting & 30-cycle)
"""
struct ANSIMotorSpec
    id::String
    bus_id::String
    mva::Float64
    kv::Float64
    x_pp_pu::Float64
    x_over_r::Float64
    motor_class::Symbol
    in_service::Bool

    function ANSIMotorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        mva::Real,
        kv::Real,
        x_pp_pu::Real = 0.167,
        x_over_r::Real = 15.0,
        motor_class::Symbol = :induction_large,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("motor id must be non-empty"))
        s = Float64(mva); v = Float64(kv); xpp = Float64(x_pp_pu); xr = Float64(x_over_r)
        (s > 0.0 && v > 0.0 && xpp > 0.0 && xr > 0.0) ||
            throw(ArgumentError("motor $id parameters must be > 0"))
        motor_class in (:synchronous_motor, :induction_large, :induction_medium, :induction_small) ||
            throw(ArgumentError("unsupported motor_class: $motor_class"))
        return new(String(id), String(bus_id), s, v, xpp, xr, motor_class, in_service)
    end
end

"""
    ANSIConverterIBRSpec

Converter-interfaced / inverter-based resource (IEEE 2800 / C37.010) modeled as
a current-limited positive-sequence current source without DC offset.
"""
struct ANSIConverterIBRSpec
    id::String
    bus_id::String
    mva::Float64
    kv::Float64
    k_limit::Float64
    phase_angle_deg::Float64
    in_service::Bool

    function ANSIConverterIBRSpec(
        id::AbstractString,
        bus_id::AbstractString;
        mva::Real,
        kv::Real,
        k_limit::Real = 1.1,
        phase_angle_deg::Real = -90.0,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("converter id must be non-empty"))
        s = Float64(mva); v = Float64(kv); k = Float64(k_limit)
        (s > 0.0 && v > 0.0 && k > 0.0 && k <= 3.0) ||
            throw(ArgumentError("converter $id parameters invalid"))
        return new(String(id), String(bus_id), s, v, k, Float64(phase_angle_deg), in_service)
    end
end

"""
    ANSIBreakerRatingSpec

ANSI/IEEE circuit breaker or switchgear duty rating specification at `bus_id`.
- `rating_basis`: `:c37_010_sym` (HV/MV symmetrical rating basis),
  `:c37_5_total` (older HV/MV total-current rating basis), or
  `:c37_13_lv` (low-voltage power circuit breaker / MCCB basis).
- `breaker_cycles`: rated interrupting time in cycles (`2`, `3`, `5`, or `8`) for HV/MV.
- `lv_test_xr`: ANSI C37.13 test X/R (`6.6` unfused LVCB, `4.9` MCCB/fused LVCB).
"""
struct ANSIBreakerRatingSpec
    equipment_id::String
    bus_id::String
    rating_basis::Symbol
    breaker_cycles::Int
    lv_test_xr::Float64
    interrupting_rated_ka::Union{Nothing, Float64}
    momentary_asym_rms_rated_ka::Union{Nothing, Float64}
    closing_latching_peak_rated_ka::Union{Nothing, Float64}
    short_time_30cyc_rated_ka::Union{Nothing, Float64}

    function ANSIBreakerRatingSpec(
        equipment_id::AbstractString,
        bus_id::AbstractString;
        rating_basis::Symbol = :c37_010_sym,
        breaker_cycles::Integer = 5,
        lv_test_xr::Real = 6.6,
        interrupting_rated_ka::Union{Nothing, Real} = nothing,
        momentary_asym_rms_rated_ka::Union{Nothing, Real} = nothing,
        closing_latching_peak_rated_ka::Union{Nothing, Real} = nothing,
        short_time_30cyc_rated_ka::Union{Nothing, Real} = nothing,
    )
        isempty(strip(equipment_id)) && throw(ArgumentError("equipment_id must be non-empty"))
        rating_basis in (:c37_010_sym, :c37_5_total, :c37_13_lv) ||
            throw(ArgumentError("unsupported rating_basis: $rating_basis"))
        Int(breaker_cycles) in (2, 3, 5, 8) ||
            throw(ArgumentError("breaker_cycles must be 2, 3, 5, or 8"))
        txr = Float64(lv_test_xr)
        (isfinite(txr) && txr > 0.0) || throw(ArgumentError("lv_test_xr must be > 0"))
        _opt(x) = x === nothing ? nothing : (Float64(x) > 0.0 ? Float64(x) : throw(ArgumentError("rating must be > 0")))
        return new(
            String(equipment_id), String(bus_id), rating_basis, Int(breaker_cycles), txr,
            _opt(interrupting_rated_ka), _opt(momentary_asym_rms_rated_ka),
            _opt(closing_latching_peak_rated_ka), _opt(short_time_30cyc_rated_ka),
        )
    end
end

"""
    ANSIShortCircuitCase

Complete typed network specification for an ANSI/IEEE C37 short-circuit and
breaker-duty study.
"""
struct ANSIShortCircuitCase
    name::String
    frequency_hz::Float64
    base_mva::Float64
    buses::Vector{ANSIBusSpec}
    utilities::Vector{ANSIUtilitySpec}
    lines::Vector{ANSILineSpec}
    transformers::Vector{ANSITransformerSpec}
    generators::Vector{ANSIGeneratorSpec}
    motors::Vector{ANSIMotorSpec}
    converters::Vector{ANSIConverterIBRSpec}
    breaker_ratings::Vector{ANSIBreakerRatingSpec}

    function ANSIShortCircuitCase(;
        name::AbstractString = "ansi_c37_case",
        frequency_hz::Real = 60.0,
        base_mva::Real = 100.0,
        buses::AbstractVector{ANSIBusSpec},
        utilities::AbstractVector{ANSIUtilitySpec} = ANSIUtilitySpec[],
        lines::AbstractVector{ANSILineSpec} = ANSILineSpec[],
        transformers::AbstractVector{ANSITransformerSpec} = ANSITransformerSpec[],
        generators::AbstractVector{ANSIGeneratorSpec} = ANSIGeneratorSpec[],
        motors::AbstractVector{ANSIMotorSpec} = ANSIMotorSpec[],
        converters::AbstractVector{ANSIConverterIBRSpec} = ANSIConverterIBRSpec[],
        breaker_ratings::AbstractVector{ANSIBreakerRatingSpec} = ANSIBreakerRatingSpec[],
    )
        f = Float64(frequency_hz); sb = Float64(base_mva)
        (isfinite(f) && f > 0.0) || throw(ArgumentError("frequency_hz must be > 0"))
        (isfinite(sb) && sb > 0.0) || throw(ArgumentError("base_mva must be > 0"))
        return new(
            String(name), f, sb,
            collect(ANSIBusSpec, buses),
            collect(ANSIUtilitySpec, utilities),
            collect(ANSILineSpec, lines),
            collect(ANSITransformerSpec, transformers),
            collect(ANSIGeneratorSpec, generators),
            collect(ANSIMotorSpec, motors),
            collect(ANSIConverterIBRSpec, converters),
            collect(ANSIBreakerRatingSpec, breaker_ratings),
        )
    end
end

"""
    ANSIShortCircuitSettings

Execution settings for an ANSI/IEEE C37 short-circuit & breaker-duty study.
- `impedance_method`: `:e_over_x` (IEEE C37.010 E/X adjusted for AC & DC decrement, default)
  or `:e_over_z` (complex impedance E/|Z| with separate R/X network for X/R ratio).
- `rating_basis`: default bus-level rating basis (`:c37_010_sym`, `:c37_5_total`, `:c37_13_lv`).
- `breaker_cycles`: default breaker interrupting time (`2`, `3`, `5`, or `8` cycles).
- `lv_test_xr`: default LV test X/R (`6.6` unfused LVCB, `4.9` MCCB/fused).
- `fault_types`: vector of `:three_phase`, `:slg`, `:ll`, `:llg`.
"""
struct ANSIShortCircuitSettings
    impedance_method::Symbol
    rating_basis::Symbol
    breaker_cycles::Int
    lv_test_xr::Float64
    fault_types::Vector{Symbol}
    fault_buses::Vector{String}
    fault_impedance_ohm::ComplexF64
    ground_impedance_ohm::ComplexF64
    fault_duration_s::Float64
    include_branch_contributions::Bool
    include_bus_voltages::Bool

    function ANSIShortCircuitSettings(;
        impedance_method::Symbol = :e_over_x,
        rating_basis::Symbol = :c37_010_sym,
        breaker_cycles::Integer = 5,
        lv_test_xr::Real = 6.6,
        fault_types::AbstractVector{Symbol} = [:three_phase],
        fault_buses::AbstractVector{<:AbstractString} = String[],
        fault_impedance_ohm::Number = 0.0 + 0.0im,
        ground_impedance_ohm::Number = 0.0 + 0.0im,
        fault_duration_s::Real = 0.5,
        include_branch_contributions::Bool = true,
        include_bus_voltages::Bool = true,
    )
        impedance_method in (:e_over_x, :e_over_z) ||
            throw(ArgumentError("impedance_method must be :e_over_x or :e_over_z"))
        rating_basis in (:c37_010_sym, :c37_5_total, :c37_13_lv) ||
            throw(ArgumentError("rating_basis must be :c37_010_sym, :c37_5_total, or :c37_13_lv"))
        Int(breaker_cycles) in (2, 3, 5, 8) ||
            throw(ArgumentError("breaker_cycles must be 2, 3, 5, or 8"))
        txr = Float64(lv_test_xr); tk = Float64(fault_duration_s)
        (isfinite(txr) && txr > 0.0 && isfinite(tk) && tk > 0.0) ||
            throw(ArgumentError("lv_test_xr and fault_duration_s must be > 0"))
        isempty(fault_types) && throw(ArgumentError("fault_types must be non-empty"))
        for ft in fault_types
            ft in (:three_phase, :slg, :ll, :llg) ||
                throw(ArgumentError("unsupported ANSI fault type: $ft"))
        end
        zf = ComplexF64(fault_impedance_ohm); zg = ComplexF64(ground_impedance_ohm)
        (real(zf) >= 0.0 && real(zg) >= 0.0) ||
            throw(ArgumentError("fault/ground resistances must be >= 0"))
        return new(
            impedance_method, rating_basis, Int(breaker_cycles), txr,
            collect(Symbol, fault_types), String[String(b) for b in fault_buses],
            zf, zg, tk, include_branch_contributions, include_bus_voltages,
        )
    end
end

"""
    ANSIBusDutyDetail

ANSI/IEEE C37-specific breakdown attached to `FaultDutyResult.diagnostics["ansi_details"]`
giving exact separate-network X/R vs complex X/R, NACD ratio, S-factor,
multiplying factor MF, first-cycle momentary RMS & crest peak, interrupting
symmetrical & adjusted duty, and 30-cycle short-time current.
"""
struct ANSIBusDutyDetail
    bus_id::String
    fault_type::Symbol
    rating_basis::Symbol
    breaker_cycles::Int
    contact_parting_s::Float64
    x_over_r_ansi::Float64
    x_over_r_complex::Float64
    r_sep_ohm::Float64
    x_sep_ohm::Float64
    nacd::Float64
    s_factor::Float64
    mf_remote::Float64
    mf_local::Float64
    mf_effective::Float64
    i_mom_sym_ka::Float64
    i_mom_asym_rms_ka::Float64
    i_closing_latching_peak_ka::Float64
    i_int_sym_ka::Float64
    i_int_adj_ka::Float64
    i_30cyc_sym_ka::Float64
end

"""
    ansi_contact_parting_time_s(breaker_cycles::Integer, frequency_hz::Real = 60.0)

IEEE C37.010 Table 2 minimum contact-parting time in seconds:
2-cycle -> 1.5 cyc, 3-cycle -> 2.0 cyc, 5-cycle -> 3.0 cyc, 8-cycle -> 4.0 cyc.
"""
function ansi_contact_parting_time_s(breaker_cycles::Integer, frequency_hz::Real = 60.0)
    cyc = if breaker_cycles == 2
        1.5
    elseif breaker_cycles == 3
        2.0
    elseif breaker_cycles == 5
        3.0
    elseif breaker_cycles == 8
        4.0
    else
        throw(ArgumentError("breaker_cycles must be 2, 3, 5, or 8"))
    end
    return cyc / Float64(frequency_hz)
end

"""
    ansi_s_factor(contact_parting_s::Real; standard_tau_s::Real = 0.045)

IEEE C37.010 / C37.04-2018 symmetrical circuit-breaker asymmetrical capability
factor `S = sqrt(1 + 2 * exp(-2 * t_cp / tau_std))` (default `tau_std = 0.045 s`,
corresponding to X/R = 17 at 60 Hz).
"""
function ansi_s_factor(contact_parting_s::Real; standard_tau_s::Real = 0.045)
    t = Float64(contact_parting_s); tau = Float64(standard_tau_s)
    (isfinite(t) && t >= 0.0 && isfinite(tau) && tau > 0.0) ||
        throw(ArgumentError("invalid contact_parting_s or standard_tau_s"))
    return sqrt(1.0 + 2.0 * exp(-2.0 * t / tau))
end

"""
    ansi_momentary_rms_factor(x_over_r::Real)

First-cycle (0.5-cycle) asymmetrical RMS multiplying factor per IEEE C37.010 §5.3.1:
`K_mom,rms = sqrt(1 + 2 * exp(-2*pi / (X/R)))`.
"""
function ansi_momentary_rms_factor(x_over_r::Real)
    xr = Float64(x_over_r)
    (isfinite(xr) && xr > 0.0) || return 1.0
    return sqrt(1.0 + 2.0 * exp(-2.0 * pi / xr))
end

"""
    ansi_peak_crest_factor(x_over_r::Real)

First-cycle (0.5-cycle) peak closing-and-latching crest factor per IEEE C37.010 / C37.04:
`K_peak = sqrt(2) * (1 + exp(-pi / (X/R)))`.
"""
function ansi_peak_crest_factor(x_over_r::Real)
    xr = Float64(x_over_r)
    (isfinite(xr) && xr > 0.0) || return sqrt(2.0)
    return sqrt(2.0) * (1.0 + exp(-pi / xr))
end

"""
    ansi_lv_mf(x_over_r::Real; lv_test_xr::Real = 6.6)

IEEE C37.13 low-voltage circuit breaker multiplying factor relative to standard
test X/R (`6.6` unfused LVCB, `4.9` MCCB/fused LVCB).
"""
function ansi_lv_mf(x_over_r::Real; lv_test_xr::Real = 6.6)
    xr = Float64(x_over_r); txr = Float64(lv_test_xr)
    (isfinite(txr) && txr > 0.0) || throw(ArgumentError("lv_test_xr must be > 0"))
    (!isfinite(xr) || xr <= txr) && return 1.0
    return max(1.0, ansi_momentary_rms_factor(xr) / ansi_momentary_rms_factor(txr))
end

"""
    ansi_interrupting_mf(x_over_r::Real, contact_parting_s::Real, nacd::Real; frequency_hz::Real = 60.0, rating_basis::Symbol = :c37_010_sym, lv_test_xr::Real = 6.6)

Compute ANSI/IEEE C37 interrupting multiplying factors `(mf_remote, mf_local, mf_effective, s_factor)`
for symmetrical (`:c37_010_sym`), total-current (`:c37_5_total`), or LV (`:c37_13_lv`) rating bases.
"""
function ansi_interrupting_mf(
    x_over_r::Real,
    contact_parting_s::Real,
    nacd::Real;
    frequency_hz::Real = 60.0,
    rating_basis::Symbol = :c37_010_sym,
    lv_test_xr::Real = 6.6,
)
    xr = max(1e-6, Float64(x_over_r))
    tcp = Float64(contact_parting_s)
    f = Float64(frequency_hz)
    n = clamp(Float64(nacd), 0.0, 1.0)
    if rating_basis == :c37_13_lv
        mf = ansi_lv_mf(xr; lv_test_xr = lv_test_xr)
        return (mf_remote = mf, mf_local = mf, mf_effective = mf, s_factor = ansi_momentary_rms_factor(lv_test_xr))
    end
    # Exact DC exponential decay term at contact parting t_cp: 2 * exp(-4*pi*f*t_cp / (X/R))
    dc_sq = 2.0 * exp(-4.0 * pi * f * tcp / xr)
    r_remote = sqrt(1.0 + dc_sq)
    # Local AC subtransient-to-transient decay envelope per IEEE C37.010 Fig. 8
    f_ac = 0.72 + 0.28 * exp(-tcp / 0.035)
    r_local = sqrt(f_ac^2 + dc_sq)
    s_fac = ansi_s_factor(tcp)
    if rating_basis == :c37_010_sym
        mf_rem = max(1.0, r_remote / s_fac)
        mf_loc = max(1.0, r_local / s_fac)
    elseif rating_basis == :c37_5_total
        mf_rem = max(1.0, r_remote)
        mf_loc = max(1.0, r_local)
    else
        throw(ArgumentError("unsupported rating_basis: $rating_basis"))
    end
    mf_eff = n * mf_rem + (1.0 - n) * mf_loc
    return (mf_remote = mf_rem, mf_local = mf_loc, mf_effective = mf_eff, s_factor = s_fac)
end

"""
    ansi_machine_reactance_multiplier(class::Symbol, network::Symbol)

Return the IEEE C37.010 Table 1 rotating-machine reactance multiplier (`Inf` means
machine is omitted from that network) for `network in (:momentary, :interrupting, :thirty_cycle)`.
"""
function ansi_machine_reactance_multiplier(class::Symbol, network::Symbol)
    if class == :turbine_or_hydro_amortisseur || class == :condenser
        return network == :thirty_cycle ? 1.0 : 1.0
    elseif class == :hydro_no_amortisseur
        return network == :thirty_cycle ? 1.0 : 0.75
    elseif class == :synchronous_motor
        return network == :momentary ? 1.0 : (network == :interrupting ? 1.5 : Inf)
    elseif class == :induction_large
        return network == :momentary ? 1.0 : (network == :interrupting ? 1.5 : Inf)
    elseif class == :induction_medium
        return network == :momentary ? 1.2 : (network == :interrupting ? 3.0 : Inf)
    elseif class == :induction_small
        return network == :momentary ? 1.67 : Inf
    else
        throw(ArgumentError("unsupported machine/motor class: $class"))
    end
end

"""
    ansi_bus_duty_detail(result::FaultDutyResult, bus_id::AbstractString; fault_type=:three_phase)

Retrieve the typed [`ANSIBusDutyDetail`](@ref) for `bus_id` from a `FaultDutyResult`
produced by [`run_ansi_short_circuit`](@ref).
"""
function ansi_bus_duty_detail(
    result::FaultDutyResult,
    bus_id::AbstractString;
    fault_type::Symbol = :three_phase,
)
    details = get(result.diagnostics, "ansi_details", ANSIBusDutyDetail[])
    target = String(bus_id)
    for d in details
        if d.bus_id == target && d.fault_type == fault_type
            return d
        end
    end
    throw(KeyError((target, fault_type)))
end

function validate_ansi_short_circuit_case(
    case::ANSIShortCircuitCase,
    settings::ANSIShortCircuitSettings = ANSIShortCircuitSettings(),
)
    isempty(case.buses) && throw(ArgumentError("case must contain at least one bus"))
    bus_ids = Set{String}()
    bus_kv = Dict{String, Float64}()
    for b in case.buses
        b.id in bus_ids && throw(ArgumentError("duplicate bus id: $(b.id)"))
        push!(bus_ids, b.id)
        bus_kv[b.id] = b.nominal_kv
    end
    for u in case.utilities
        u.bus_id in bus_ids || throw(ArgumentError("utility $(u.id) references unknown bus $(u.bus_id)"))
    end
    for l in case.lines
        l.from_bus in bus_ids || throw(ArgumentError("line $(l.id) references unknown from_bus $(l.from_bus)"))
        l.to_bus in bus_ids || throw(ArgumentError("line $(l.id) references unknown to_bus $(l.to_bus)"))
        l.from_bus == l.to_bus && throw(ArgumentError("line $(l.id) cannot self-loop"))
        abs(bus_kv[l.from_bus] - bus_kv[l.to_bus]) <= 1e-6 * max(bus_kv[l.from_bus], bus_kv[l.to_bus]) ||
            throw(ArgumentError("line $(l.id) voltage mismatch"))
    end
    for t in case.transformers
        t.hv_bus in bus_ids || throw(ArgumentError("transformer $(t.id) references unknown hv_bus $(t.hv_bus)"))
        t.lv_bus in bus_ids || throw(ArgumentError("transformer $(t.id) references unknown lv_bus $(t.lv_bus)"))
        t.hv_bus == t.lv_bus && throw(ArgumentError("transformer $(t.id) cannot self-loop"))
    end
    for g in case.generators
        g.bus_id in bus_ids || throw(ArgumentError("generator $(g.id) references unknown bus $(g.bus_id)"))
    end
    for m in case.motors
        m.bus_id in bus_ids || throw(ArgumentError("motor $(m.id) references unknown bus $(m.bus_id)"))
    end
    for c in case.converters
        c.bus_id in bus_ids || throw(ArgumentError("converter $(c.id) references unknown bus $(c.bus_id)"))
    end
    for r in case.breaker_ratings
        r.bus_id in bus_ids || throw(ArgumentError("breaker rating $(r.equipment_id) references unknown bus $(r.bus_id)"))
    end
    for fb in settings.fault_buses
        fb in bus_ids || throw(ArgumentError("fault_bus $fb does not exist in case"))
    end
    has_source = !isempty(case.utilities) ||
        any(g -> g.in_service, case.generators) ||
        any(c -> c.in_service, case.converters)
    has_source || throw(ArgumentError("case must contain at least one active fault source"))
    return true
end

function ansi_short_circuit_signature(
    case::ANSIShortCircuitCase,
    settings::ANSIShortCircuitSettings = ANSIShortCircuitSettings(),
)
    ctx = SHA.SHA2_256_CTX()
    _u(x) = SHA.update!(ctx, Vector{UInt8}(codeunits(string(x, "|"))))
    _u("aimora-ansi-c37-v1")
    _u(case.name); _u(case.frequency_hz); _u(case.base_mva)
    for b in case.buses; _u(b.id); _u(b.nominal_kv); _u(b.prefault_v_pu); end
    for u in case.utilities; _u(u.id); _u(u.bus_id); _u(u.mva_3ph); _u(u.x_over_r); _u(u.x0_over_x1); end
    for l in case.lines; _u(l.id); _u(l.from_bus); _u(l.to_bus); _u(l.r1_ohm); _u(l.x1_ohm); _u(l.r0_ohm); _u(l.x0_ohm); _u(l.in_service); end
    for t in case.transformers; _u(t.id); _u(t.hv_bus); _u(t.lv_bus); _u(t.mva); _u(t.z_pct); _u(t.x_over_r); _u(t.vector_group); _u(t.in_service); end
    for g in case.generators; _u(g.id); _u(g.bus_id); _u(g.mva); _u(g.xd_pp_pu); _u(g.xd_p_pu); _u(g.x_over_r); _u(g.machine_class); _u(g.is_remote); _u(g.in_service); end
    for m in case.motors; _u(m.id); _u(m.bus_id); _u(m.mva); _u(m.x_pp_pu); _u(m.x_over_r); _u(m.motor_class); _u(m.in_service); end
    for c in case.converters; _u(c.id); _u(c.bus_id); _u(c.mva); _u(c.k_limit); _u(c.in_service); end
    for r in case.breaker_ratings; _u(r.equipment_id); _u(r.bus_id); _u(r.rating_basis); _u(r.breaker_cycles); _u(r.interrupting_rated_ka); _u(r.momentary_asym_rms_rated_ka); _u(r.closing_latching_peak_rated_ka); end
    _u(settings.impedance_method); _u(settings.rating_basis); _u(settings.breaker_cycles)
    _u(settings.lv_test_xr); _u(settings.fault_types); _u(settings.fault_buses)
    _u(settings.fault_impedance_ohm); _u(settings.ground_impedance_ohm); _u(settings.fault_duration_s)
    return bytes2hex(SHA.digest!(ctx))
end

_execute_ansi_short_circuit(
    ::AbstractAIMORASolverBackend,
    ::ANSIShortCircuitCase,
    ::ANSIShortCircuitSettings,
) = _solver_unavailable_result(
    :run_ansi_short_circuit,
    :short_circuit_ansi;
    message = "The active backend does not implement ANSI/IEEE C37 short-circuit analysis.",
)

"""
    run_ansi_short_circuit(case::ANSIShortCircuitCase, settings::ANSIShortCircuitSettings = ANSIShortCircuitSettings())

Execute an ANSI/IEEE C37.010 / C37.5 / C37.13 short-circuit and breaker-duty
calculation using the active solver backend, returning a canonical
[`FaultDutyResult`](@ref). In open-core mode returns a [`SolverUnavailableResult`](@ref).
"""
function run_ansi_short_circuit(
    case::ANSIShortCircuitCase,
    settings::ANSIShortCircuitSettings = ANSIShortCircuitSettings(),
)
    validate_ansi_short_circuit_case(case, settings)
    backend = active_solver_backend()
    if backend === nothing
        return _solver_unavailable_result(
            :run_ansi_short_circuit,
            :short_circuit_ansi;
            message = "ANSI/IEEE C37 short-circuit analysis requires an activated AIMORA solver backend.",
        )
    end
    return _execute_ansi_short_circuit(backend, case, settings)
end

end
