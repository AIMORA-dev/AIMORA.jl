module DCShortCircuitStudy

using SHA
using ..FaultDuty
using ..AIMORA: AbstractAIMORASolverBackend,
                SolverUnavailableResult,
                active_solver_backend,
                _solver_unavailable_result

export DC_SHORT_CIRCUIT_CONTRACT_VERSION,
       IEC_61660_STANDARD_ID,
       IEC_61660_EDITION,
       DCBusSpec,
       DCCableSpec,
       DCBatterySpec,
       DCCapacitorSpec,
       DCRectifierSpec,
       DCMotorSpec,
       DCBreakerSpec,
       DCShortCircuitCase,
       DCShortCircuitSettings,
       DCFaultWaveformDetail,
       iec_61660_approx_current,
       rlc_capacitor_peak,
       dc_fault_waveform_detail,
       validate_dc_short_circuit_case,
       dc_short_circuit_signature,
       run_dc_short_circuit

const DC_SHORT_CIRCUIT_CONTRACT_VERSION = v"0.1.0"
const IEC_61660_STANDARD_ID = "IEC 61660-1:1997 / Coupled RLC Time-Domain DC Fault"
const IEC_61660_EDITION = "IEC 61660-1 Edition 1.0 (1997-06) + Exact Multi-Source RLC"

"""
    DCBusSpec

DC network bus with nominal pole-to-pole DC voltage `nominal_v` (volts).
"""
struct DCBusSpec
    id::String
    nominal_v::Float64

    function DCBusSpec(id::AbstractString, nominal_v::Real)
        isempty(strip(id)) && throw(ArgumentError("DC bus id must be non-empty"))
        v = Float64(nominal_v)
        (isfinite(v) && v > 0.0) || throw(ArgumentError("nominal_v must be > 0"))
        return new(String(id), v)
    end
end

"""
    DCCableSpec

DC cable or busbar connecting `from_bus` and `to_bus` with total loop (positive +
negative pole) resistance `r_ohm` and inductance `l_henry`.
"""
struct DCCableSpec
    id::String
    from_bus::String
    to_bus::String
    r_ohm::Float64
    l_henry::Float64
    in_service::Bool

    function DCCableSpec(
        id::AbstractString,
        from_bus::AbstractString,
        to_bus::AbstractString;
        r_ohm::Real,
        l_henry::Real = 1e-6,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("DC cable id must be non-empty"))
        r = Float64(r_ohm); l = Float64(l_henry)
        (isfinite(r) && r > 0.0 && isfinite(l) && l >= 0.0) ||
            throw(ArgumentError("DC cable $id requires r_ohm > 0 and l_henry >= 0"))
        return new(String(id), String(from_bus), String(to_bus), r, l, in_service)
    end
end

"""
    DCBatterySpec

Stationary battery bank (lead-acid or Li-ion) per IEC 61660-1:1997 §4.2.
- `e_nominal_v`: nominal open-circuit battery voltage (V)
- `r_internal_ohm`: internal cell/bank resistance at 20 C (ohm)
- `l_internal_henry`: internal bank + cell-interconnect inductance (H)
- `v_peak_factor`: IEC 61660-1 §4.2 peak EMF factor (default `1.05` for charged lead-acid)
- `v_steady_factor`: IEC 61660-1 §4.2 quasi-steady EMF factor (default `0.95`)
- `r_peak_factor`: IEC 61660-1 §4.2 peak resistance factor (default `0.90`)
- `tau2_decay_s`: IEC 61660-1 §4.2 decay time constant from peak to quasi-steady (default `0.10 s`)
"""
struct DCBatterySpec
    id::String
    bus_id::String
    e_nominal_v::Float64
    r_internal_ohm::Float64
    l_internal_henry::Float64
    v_peak_factor::Float64
    v_steady_factor::Float64
    r_peak_factor::Float64
    tau2_decay_s::Float64
    in_service::Bool

    function DCBatterySpec(
        id::AbstractString,
        bus_id::AbstractString;
        e_nominal_v::Real,
        r_internal_ohm::Real,
        l_internal_henry::Real = 2e-5,
        v_peak_factor::Real = 1.05,
        v_steady_factor::Real = 0.95,
        r_peak_factor::Real = 0.90,
        tau2_decay_s::Real = 0.10,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("battery id must be non-empty"))
        e = Float64(e_nominal_v); r = Float64(r_internal_ohm); l = Float64(l_internal_henry)
        vp = Float64(v_peak_factor); vs = Float64(v_steady_factor)
        rp = Float64(r_peak_factor); t2 = Float64(tau2_decay_s)
        (e > 0.0 && r > 0.0 && l >= 0.0 && vp > 0.0 && vs > 0.0 && rp > 0.0 && t2 > 0.0) ||
            throw(ArgumentError("battery $id parameters must be positive"))
        return new(String(id), String(bus_id), e, r, l, vp, vs, rp, t2, in_service)
    end
end

"""
    DCCapacitorSpec

Smoothing / DC-link capacitor bank per IEC 61660-1:1997 §4.3.
- `c_farad`: total capacitance (F)
- `v_initial_v`: pre-fault capacitor voltage (V)
- `r_esr_ohm`: equivalent series resistance + busbar lead resistance (ohm)
- `l_esl_henry`: equivalent series inductance + busbar lead inductance (H)
"""
struct DCCapacitorSpec
    id::String
    bus_id::String
    c_farad::Float64
    v_initial_v::Float64
    r_esr_ohm::Float64
    l_esl_henry::Float64
    in_service::Bool

    function DCCapacitorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        c_farad::Real,
        v_initial_v::Real,
        r_esr_ohm::Real,
        l_esl_henry::Real = 5e-6,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("capacitor id must be non-empty"))
        c = Float64(c_farad); v = Float64(v_initial_v)
        r = Float64(r_esr_ohm); l = Float64(l_esl_henry)
        (c > 0.0 && v > 0.0 && r > 0.0 && l > 0.0) ||
            throw(ArgumentError("capacitor $id requires c_farad, v_initial_v, r_esr_ohm, l_esl_henry > 0"))
        return new(String(id), String(bus_id), c, v, r, l, in_service)
    end
end

"""
    DCRectifierSpec

Rectifier / AC-DC converter or DC-DC power converter per IEC 61660-1:1997 §4.1.
- `v_dc_v`: open-circuit equivalent DC voltage (V)
- `r_dc_ohm`: DC-side choke + equivalent commutation resistance (ohm)
- `l_dc_henry`: DC-side smoothing inductance (H)
- `i_limit_a`: optional active converter current-limit ceiling (A); `Inf` for uncontrolled 6-pulse diode/thyristor rectifier
- `peak_factor_kappa`: IEC 61660-1 §4.1 rectifier peak overshoot factor (default `1.0` for current-limited converter, `> 1.0` for uncontrolled rectifier)
- `tau2_decay_s`: decay time constant from peak to quasi-steady (default `0.06 s`)
"""
struct DCRectifierSpec
    id::String
    bus_id::String
    v_dc_v::Float64
    r_dc_ohm::Float64
    l_dc_henry::Float64
    i_limit_a::Float64
    peak_factor_kappa::Float64
    tau2_decay_s::Float64
    in_service::Bool

    function DCRectifierSpec(
        id::AbstractString,
        bus_id::AbstractString;
        v_dc_v::Real,
        r_dc_ohm::Real,
        l_dc_henry::Real = 1e-3,
        i_limit_a::Real = Inf,
        peak_factor_kappa::Real = isfinite(Float64(i_limit_a)) ? 1.0 : 1.18,
        tau2_decay_s::Real = 0.06,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("rectifier id must be non-empty"))
        v = Float64(v_dc_v); r = Float64(r_dc_ohm); l = Float64(l_dc_henry)
        ilim = Float64(i_limit_a); kap = Float64(peak_factor_kappa); t2 = Float64(tau2_decay_s)
        (v > 0.0 && r > 0.0 && l > 0.0 && ilim > 0.0 && kap >= 1.0 && t2 > 0.0) ||
            throw(ArgumentError("rectifier $id parameters invalid"))
        return new(String(id), String(bus_id), v, r, l, ilim, kap, t2, in_service)
    end
end

"""
    DCMotorSpec

Separately excited DC motor per IEC 61660-1:1997 §4.4.
Electromechanical dynamics satisfy `L_a * di/dt + R_a * i = k_e * omega`,
`J * d(omega)/dt = -k_e * i`, which is energetically equivalent to a capacitance
`C_eq = J / k_e^2` storing rotational kinetic energy `0.5 * J * omega_0^2`.
- `e_back_v`: pre-fault back-EMF `k_e * omega_0` (V)
- `r_armature_ohm`: armature circuit resistance (ohm)
- `l_armature_henry`: armature circuit inductance (H)
- `tau_mec_s`: electromechanical time constant `C_eq * R_a = (J / k_e^2) * R_a` (s)
"""
struct DCMotorSpec
    id::String
    bus_id::String
    e_back_v::Float64
    r_armature_ohm::Float64
    l_armature_henry::Float64
    tau_mec_s::Float64
    in_service::Bool

    function DCMotorSpec(
        id::AbstractString,
        bus_id::AbstractString;
        e_back_v::Real,
        r_armature_ohm::Real,
        l_armature_henry::Real,
        tau_mec_s::Real = 0.08,
        in_service::Bool = true,
    )
        isempty(strip(id)) && throw(ArgumentError("DC motor id must be non-empty"))
        e = Float64(e_back_v); r = Float64(r_armature_ohm)
        l = Float64(l_armature_henry); tm = Float64(tau_mec_s)
        (e > 0.0 && r > 0.0 && l > 0.0 && tm > 0.0) ||
            throw(ArgumentError("DC motor $id parameters must be > 0"))
        return new(String(id), String(bus_id), e, r, l, tm, in_service)
    end
end

"""
    DCBreakerSpec

DC circuit breaker or current-limiting fuse rating and optional clearing action
at `bus_id`.
- `trip_time_s`: optional opening/melting time `t_trip` when breaker inserts arc voltage `arc_voltage_v`
- `arc_voltage_v`: breaker counter-EMF arc voltage (> system voltage to force DC current zero!)
- `peak_rated_ka`, `interrupting_rated_ka`, `i2t_rated_ka2s`: switchgear/fuse duty ratings
"""
struct DCBreakerSpec
    equipment_id::String
    bus_id::String
    trip_time_s::Union{Nothing, Float64}
    arc_voltage_v::Float64
    peak_rated_ka::Union{Nothing, Float64}
    interrupting_rated_ka::Union{Nothing, Float64}
    i2t_rated_ka2s::Union{Nothing, Float64}

    function DCBreakerSpec(
        equipment_id::AbstractString,
        bus_id::AbstractString;
        trip_time_s::Union{Nothing, Real} = nothing,
        arc_voltage_v::Real = 0.0,
        peak_rated_ka::Union{Nothing, Real} = nothing,
        interrupting_rated_ka::Union{Nothing, Real} = nothing,
        i2t_rated_ka2s::Union{Nothing, Real} = nothing,
    )
        isempty(strip(equipment_id)) && throw(ArgumentError("equipment_id must be non-empty"))
        _opt(x) = x === nothing ? nothing : (Float64(x) > 0.0 ? Float64(x) : throw(ArgumentError("positive value required")))
        va = Float64(arc_voltage_v)
        (isfinite(va) && va >= 0.0) || throw(ArgumentError("arc_voltage_v must be >= 0"))
        return new(
            String(equipment_id), String(bus_id),
            _opt(trip_time_s), va, _opt(peak_rated_ka), _opt(interrupting_rated_ka), _opt(i2t_rated_ka2s),
        )
    end
end

struct DCShortCircuitCase
    name::String
    buses::Vector{DCBusSpec}
    cables::Vector{DCCableSpec}
    batteries::Vector{DCBatterySpec}
    capacitors::Vector{DCCapacitorSpec}
    rectifiers::Vector{DCRectifierSpec}
    motors::Vector{DCMotorSpec}
    breakers::Vector{DCBreakerSpec}

    function DCShortCircuitCase(;
        name::AbstractString = "dc_short_circuit_case",
        buses::AbstractVector{DCBusSpec},
        cables::AbstractVector{DCCableSpec} = DCCableSpec[],
        batteries::AbstractVector{DCBatterySpec} = DCBatterySpec[],
        capacitors::AbstractVector{DCCapacitorSpec} = DCCapacitorSpec[],
        rectifiers::AbstractVector{DCRectifierSpec} = DCRectifierSpec[],
        motors::AbstractVector{DCMotorSpec} = DCMotorSpec[],
        breakers::AbstractVector{DCBreakerSpec} = DCBreakerSpec[],
    )
        return new(
            String(name),
            collect(DCBusSpec, buses),
            collect(DCCableSpec, cables),
            collect(DCBatterySpec, batteries),
            collect(DCCapacitorSpec, capacitors),
            collect(DCRectifierSpec, rectifiers),
            collect(DCMotorSpec, motors),
            collect(DCBreakerSpec, breakers),
        )
    end
end

"""
    DCShortCircuitSettings

Execution settings for DC short-circuit analysis:
- `formulation`: `:iec_61660_1997` (IEC 61660-1 standard approximation functions)
  or `:time_domain_rlc` (exact coupled state-space RLC/electromechanical transient)
- `fault_type`: `:dc_pole_to_pole` (default) or `:dc_pole_to_ground`
- `fault_buses`: list of DC bus IDs to scan (empty => scan all buses)
- `fault_resistance_ohm`: fault resistance `R_f` in ohms
- `fault_duration_s`: total study window `T_k` (s)
- `time_step_s`: integration/sampling step `dt` (s) for waveform & `I^2*t` integration
- `apply_breaker_clearing`: apply active `DCBreakerSpec` arc-voltage interruption when configured
"""
struct DCShortCircuitSettings
    formulation::Symbol
    fault_type::Symbol
    fault_buses::Vector{String}
    fault_resistance_ohm::Float64
    fault_duration_s::Float64
    time_step_s::Float64
    apply_breaker_clearing::Bool
    include_waveforms::Bool

    function DCShortCircuitSettings(;
        formulation::Symbol = :iec_61660_1997,
        fault_type::Symbol = :dc_pole_to_pole,
        fault_buses::AbstractVector{<:AbstractString} = String[],
        fault_resistance_ohm::Real = 0.0,
        fault_duration_s::Real = 0.20,
        time_step_s::Real = 1e-4,
        apply_breaker_clearing::Bool = true,
        include_waveforms::Bool = true,
    )
        formulation in (:iec_61660_1997, :time_domain_rlc) ||
            throw(ArgumentError("formulation must be :iec_61660_1997 or :time_domain_rlc"))
        fault_type in (:dc_pole_to_pole, :dc_pole_to_ground) ||
            throw(ArgumentError("fault_type must be :dc_pole_to_pole or :dc_pole_to_ground"))
        rf = Float64(fault_resistance_ohm); dur = Float64(fault_duration_s); dt = Float64(time_step_s)
        (isfinite(rf) && rf >= 0.0 && isfinite(dur) && dur > 0.0 && isfinite(dt) && dt > 0.0 && dt < dur) ||
            throw(ArgumentError("invalid fault_resistance_ohm, fault_duration_s, or time_step_s"))
        return new(
            formulation, fault_type, String[String(b) for b in fault_buses],
            rf, dur, dt, apply_breaker_clearing, include_waveforms,
        )
    end
end

"""
    DCFaultWaveformDetail

Detailed time-dependent DC fault trajectory and clearing summary attached to
`FaultDutyResult.diagnostics["dc_waveforms"]`.
"""
struct DCFaultWaveformDetail
    bus_id::String
    formulation::Symbol
    t_peak_s::Float64
    i_peak_ka::Float64
    i_quasi_steady_ka::Float64
    i2t_ka2s::Float64
    t_clear_s::Float64
    cleared::Bool
    arc_energy_kj::Float64
    source_peak_ka::Dict{String, Float64}
    source_steady_ka::Dict{String, Float64}
    times_s::Vector{Float64}
    i_total_ka::Vector{Float64}
end

"""
    iec_61660_approx_current(t, i_p, i_k, t_p, tau1, tau2)

Evaluate the canonical IEC 61660-1:1997 §2.2 two-segment standard approximation
function at time `t >= 0`.
"""
function iec_61660_approx_current(
    t::Real,
    i_p::Real,
    i_k::Real,
    t_p::Real,
    tau1::Real,
    tau2::Real,
)
    tf = Float64(t); ip = Float64(i_p); ik = Float64(i_k)
    tp = max(1e-9, Float64(t_p)); t1 = max(1e-9, Float64(tau1)); t2 = max(1e-9, Float64(tau2))
    tf <= 0.0 && return 0.0
    if tf <= tp
        denom = 1.0 - exp(-tp / t1)
        return denom > 1e-12 ? ip * (1.0 - exp(-tf / t1)) / denom : ip * (tf / tp)
    else
        return ik + (ip - ik) * exp(-(tf - tp) / t2)
    end
end

"""
    rlc_capacitor_peak(v0, r, l, c)

Exact analytical peak current `(i_peak_a, t_peak_s, regime)` for a series RLC
capacitor discharge from initial voltage `v0`.
"""
function rlc_capacitor_peak(v0::Real, r::Real, l::Real, c::Real)
    V = Float64(v0); R = Float64(r); L = Float64(l); C = Float64(c)
    δ = R / (2.0 * L)
    ω0 = 1.0 / sqrt(L * C)
    if ω0 > δ * (1.0 + 1e-9)
        ωd = sqrt(ω0^2 - δ^2)
        tp = atan(ωd, δ) / ωd
        ip = (V / (ωd * L)) * exp(-δ * tp) * sin(ωd * tp)
        return (i_peak_a = ip, t_peak_s = tp, regime = :underdamped)
    elseif abs(ω0 - δ) <= 1e-9 * max(ω0, δ)
        tp = 1.0 / δ
        ip = (V / (L * δ)) * exp(-1.0)
        return (i_peak_a = ip, t_peak_s = tp, regime = :critically_damped)
    else
        γ = sqrt(δ^2 - ω0^2)
        s1 = δ - γ; s2 = δ + γ
        tp = log(s2 / s1) / (2.0 * γ)
        ip = (V / (2.0 * γ * L)) * (exp(-s1 * tp) - exp(-s2 * tp))
        return (i_peak_a = ip, t_peak_s = tp, regime = :overdamped)
    end
end

function dc_fault_waveform_detail(result::FaultDutyResult, bus_id::AbstractString)
    wfs = get(result.diagnostics, "dc_waveforms", DCFaultWaveformDetail[])
    target = String(bus_id)
    for w in wfs
        w.bus_id == target && return w
    end
    throw(KeyError(target))
end

function validate_dc_short_circuit_case(
    case::DCShortCircuitCase,
    settings::DCShortCircuitSettings = DCShortCircuitSettings(),
)
    isempty(case.buses) && throw(ArgumentError("DC case must contain at least one bus"))
    bus_ids = Set{String}()
    for b in case.buses
        b.id in bus_ids && throw(ArgumentError("duplicate DC bus id: $(b.id)"))
        push!(bus_ids, b.id)
    end
    for c in case.cables
        (c.from_bus in bus_ids && c.to_bus in bus_ids) ||
            throw(ArgumentError("DC cable $(c.id) references unknown bus"))
        c.from_bus == c.to_bus && throw(ArgumentError("DC cable $(c.id) self-loop"))
    end
    for b in case.batteries; b.bus_id in bus_ids || throw(ArgumentError("battery $(b.id) unknown bus")); end
    for c in case.capacitors; c.bus_id in bus_ids || throw(ArgumentError("capacitor $(c.id) unknown bus")); end
    for r in case.rectifiers; r.bus_id in bus_ids || throw(ArgumentError("rectifier $(r.id) unknown bus")); end
    for m in case.motors; m.bus_id in bus_ids || throw(ArgumentError("motor $(m.id) unknown bus")); end
    for br in case.breakers; br.bus_id in bus_ids || throw(ArgumentError("breaker $(br.equipment_id) unknown bus")); end
    for fb in settings.fault_buses; fb in bus_ids || throw(ArgumentError("fault_bus $fb not in case")); end
    has_src = any(x -> x.in_service, case.batteries) ||
              any(x -> x.in_service, case.capacitors) ||
              any(x -> x.in_service, case.rectifiers) ||
              any(x -> x.in_service, case.motors)
    has_src || throw(ArgumentError("DC case must contain at least one active fault source"))
    return true
end

function dc_short_circuit_signature(
    case::DCShortCircuitCase,
    settings::DCShortCircuitSettings = DCShortCircuitSettings(),
)
    ctx = SHA.SHA2_256_CTX()
    _u(x) = SHA.update!(ctx, Vector{UInt8}(codeunits(string(x, "|"))))
    _u("aimora-sc-dc-v1"); _u(case.name)
    for b in case.buses; _u(b.id); _u(b.nominal_v); end
    for c in case.cables; _u(c.id); _u(c.from_bus); _u(c.to_bus); _u(c.r_ohm); _u(c.l_henry); _u(c.in_service); end
    for b in case.batteries; _u(b.id); _u(b.bus_id); _u(b.e_nominal_v); _u(b.r_internal_ohm); _u(b.l_internal_henry); _u(b.in_service); end
    for c in case.capacitors; _u(c.id); _u(c.bus_id); _u(c.c_farad); _u(c.v_initial_v); _u(c.r_esr_ohm); _u(c.l_esl_henry); _u(c.in_service); end
    for r in case.rectifiers; _u(r.id); _u(r.bus_id); _u(r.v_dc_v); _u(r.r_dc_ohm); _u(r.l_dc_henry); _u(r.i_limit_a); _u(r.in_service); end
    for m in case.motors; _u(m.id); _u(m.bus_id); _u(m.e_back_v); _u(m.r_armature_ohm); _u(m.l_armature_henry); _u(m.tau_mec_s); _u(m.in_service); end
    for br in case.breakers; _u(br.equipment_id); _u(br.bus_id); _u(br.trip_time_s); _u(br.arc_voltage_v); _u(br.peak_rated_ka); _u(br.i2t_rated_ka2s); end
    _u(settings.formulation); _u(settings.fault_type); _u(settings.fault_buses)
    _u(settings.fault_resistance_ohm); _u(settings.fault_duration_s); _u(settings.time_step_s); _u(settings.apply_breaker_clearing)
    return bytes2hex(SHA.digest!(ctx))
end

_execute_dc_short_circuit(
    ::AbstractAIMORASolverBackend,
    ::DCShortCircuitCase,
    ::DCShortCircuitSettings,
) = _solver_unavailable_result(
    :run_dc_short_circuit,
    :short_circuit_dc;
    message = "The active backend does not implement DC short-circuit analysis.",
)

"""
    run_dc_short_circuit(case::DCShortCircuitCase, settings::DCShortCircuitSettings = DCShortCircuitSettings())

Execute an IEC 61660-1:1997 or exact coupled time-domain RLC DC short-circuit
study returning canonical [`FaultDutyResult`](@ref) + `DCFaultWaveformDetail`.
"""
function run_dc_short_circuit(
    case::DCShortCircuitCase,
    settings::DCShortCircuitSettings = DCShortCircuitSettings(),
)
    validate_dc_short_circuit_case(case, settings)
    backend = active_solver_backend()
    if backend === nothing
        return _solver_unavailable_result(
            :run_dc_short_circuit,
            :short_circuit_dc;
            message = "DC short-circuit analysis requires an activated AIMORA solver backend.",
        )
    end
    return _execute_dc_short_circuit(backend, case, settings)
end

end
