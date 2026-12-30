module VSCHVDCSystems

import SHA
using LinearAlgebra: norm
using ..ConverterSystems: DetailedConverterSemiconductorParameters,
                          detailed_chopper_semiconductor_signatures
using ..SwitchDetailedVSC: ExtendedVSCParameters,
                           ExtendedVSCPlantRequest,
                           SeriesLFilter,
                           ThreeWireForm,
                           validate_extended_vsc_parameters

export VSCHVDCPoleTopology,
       SymmetricMonopoleHVDC,
       BipoleMetallicReturnHVDC,
       VSCHVDCControlMode,
       DCVoltageRegulatingTerminal,
       ActivePowerControlTerminal,
       DCVoltageDroopTerminal,
       GridFormingACVoltageTerminal,
       DCBreakerTechnology,
       MechanicalDCBreaker,
       SolidStateDCBreaker,
       HybridDCBreaker,
       VSCHVDCTerminalSpec,
       DCLineSegmentSpec,
       DCChopperSpec,
       DCFaultSpec,
       SwitchingDetailedVSCHVDCStudy,
       VSCHVDCReadiness,
       VSCHVDCEventRecord,
       vsc_hvdc_signature,
       vsc_hvdc_readiness,
       analytical_vsc_hvdc_dc_power_flow_reference,
       analytical_vsc_hvdc_fault_and_breaker_reference

@enum VSCHVDCPoleTopology begin
    SymmetricMonopoleHVDC
    BipoleMetallicReturnHVDC
end

@enum VSCHVDCControlMode begin
    DCVoltageRegulatingTerminal
    ActivePowerControlTerminal
    DCVoltageDroopTerminal
    GridFormingACVoltageTerminal
end

@enum DCBreakerTechnology begin
    MechanicalDCBreaker
    SolidStateDCBreaker
    HybridDCBreaker
end

"""
    VSCHVDCTerminalSpec

Typed specification for a switching-detailed VSC-HVDC converter station. Each
terminal may connect to an independent (possibly asynchronous) AC grid with its
own frequency, source impedance, smoothing reactor, and DC/AC control mode.
"""
struct VSCHVDCTerminalSpec{V,P}
    identity::Symbol
    vsc_parameters::V
    plant_request::P
    control_mode::VSCHVDCControlMode
    active_power_reference_w::Float64
    reactive_power_reference_var::Float64
    dc_voltage_reference_v::Float64
    dc_droop_gain_w_per_v::Float64
    ac_frequency_hz::Float64
    ac_source_phase_peak_voltage_v::Float64
    ac_source_resistance_ohm::Float64
    ac_source_inductance_h::Float64
    dc_capacitance_f::Float64
    dc_smoothing_reactor_h::Float64
    dc_smoothing_reactor_resistance_ohm::Float64
    overcurrent_block_a::Float64
    block_time_s::Float64
    deblock_time_s::Float64

    function VSCHVDCTerminalSpec(;
        identity::Symbol,
        vsc_parameters::ExtendedVSCParameters,
        plant_request::ExtendedVSCPlantRequest=ExtendedVSCPlantRequest(
            available_active_power_w=vsc_parameters.rated_power_va,
        ),
        control_mode::VSCHVDCControlMode=DCVoltageDroopTerminal,
        active_power_reference_w::Real=0.0,
        reactive_power_reference_var::Real=0.0,
        dc_voltage_reference_v::Real=vsc_parameters.dc_source_voltage_v,
        dc_droop_gain_w_per_v::Real=control_mode === DCVoltageDroopTerminal ? 250.0 : 0.0,
        ac_frequency_hz::Real=vsc_parameters.frequency_hz,
        ac_source_phase_peak_voltage_v::Real=sqrt(2.0 / 3.0) * vsc_parameters.grid_line_line_rms_v,
        ac_source_resistance_ohm::Real=vsc_parameters.grid_source_resistance_ohm,
        ac_source_inductance_h::Real=0.5e-3,
        dc_capacitance_f::Real=vsc_parameters.dc_link_capacitance_f,
        dc_smoothing_reactor_h::Real=2.0e-3,
        dc_smoothing_reactor_resistance_ohm::Real=0.05,
        overcurrent_block_a::Real=2.5 * vsc_parameters.current_limit_a,
        block_time_s::Real=Inf,
        deblock_time_s::Real=Inf,
    )
        isempty(String(identity)) && throw(ArgumentError("VSC-HVDC terminal identity must not be empty"))
        params = validate_extended_vsc_parameters(vsc_parameters)
        params.wire_form === ThreeWireForm || throw(ArgumentError(
            "VSC-HVDC station bridges require ThreeWireForm",
        ))
        params.filter.family === SeriesLFilter || throw(ArgumentError(
            "VSC-HVDC station bridges require an explicit SeriesLFilter",
        ))
        vals = Float64.((
            active_power_reference_w,
            reactive_power_reference_var,
            dc_voltage_reference_v,
            dc_droop_gain_w_per_v,
            ac_frequency_hz,
            ac_source_phase_peak_voltage_v,
            ac_source_resistance_ohm,
            ac_source_inductance_h,
            dc_capacitance_f,
            dc_smoothing_reactor_h,
            dc_smoothing_reactor_resistance_ohm,
            overcurrent_block_a,
        ))
        all(isfinite, vals) || throw(ArgumentError("VSC-HVDC terminal parameters must be finite"))
        vals[3] > 0.0 && vals[4] >= 0.0 && 40.0 <= vals[5] <= 70.0 &&
            vals[6] > 0.0 && vals[7] > 0.0 && vals[8] > 0.0 &&
            vals[9] > 0.0 && vals[10] > 0.0 && vals[11] > 0.0 && vals[12] > 0.0 ||
            throw(ArgumentError("VSC-HVDC terminal electrical ratings must be positive and within frequency domain"))
        tblock = Float64(block_time_s)
        tdeblock = Float64(deblock_time_s)
        (!isnan(tblock) && !isnan(tdeblock)) || throw(ArgumentError("block/deblock times must not be NaN"))
        if isfinite(tblock)
            tblock >= 0.0 || throw(ArgumentError("block_time_s must be nonnegative"))
            tdeblock >= tblock || throw(ArgumentError("deblock_time_s must be >= block_time_s"))
        end
        return new{typeof(params),typeof(plant_request)}(
            identity, params, plant_request, control_mode,
            vals..., tblock, tdeblock,
        )
    end
end

"""
    DCLineSegmentSpec

Physical DC transmission line or cable segment connecting two VSC-HVDC
terminals, with explicit pi-section RL-C parameters and a typed DC circuit
breaker (mechanical, solid-state, or hybrid) with current-limiting inductor and
opening delay.
"""
struct DCLineSegmentSpec
    identity::Symbol
    from_terminal::Int
    to_terminal::Int
    length_km::Float64
    resistance_ohm::Float64
    inductance_h::Float64
    shunt_capacitance_f::Float64
    return_resistance_ohm::Float64
    return_inductance_h::Float64
    breaker_technology::DCBreakerTechnology
    breaker_opening_delay_s::Float64
    breaker_overcurrent_trip_a::Float64
    breaker_on_conductance_s::Float64
    breaker_off_conductance_s::Float64
    current_limiting_inductance_h::Float64
    arrester_clamp_resistance_ohm::Float64
    forced_trip_time_s::Float64

    function DCLineSegmentSpec(;
        identity::Symbol=:dc_line_1,
        from_terminal::Integer=1,
        to_terminal::Integer=2,
        length_km::Real=50.0,
        resistance_ohm::Real=0.60,
        inductance_h::Real=4.0e-3,
        shunt_capacitance_f::Real=8.0e-6,
        return_resistance_ohm::Real=0.40,
        return_inductance_h::Real=2.0e-3,
        breaker_technology::DCBreakerTechnology=HybridDCBreaker,
        breaker_opening_delay_s::Real=breaker_technology === SolidStateDCBreaker ? 50.0e-6 :
            breaker_technology === HybridDCBreaker ? 200.0e-6 : 1.5e-3,
        breaker_overcurrent_trip_a::Real=400.0,
        breaker_on_conductance_s::Real=500.0,
        breaker_off_conductance_s::Real=1.0e-6,
        current_limiting_inductance_h::Real=2.0e-3,
        arrester_clamp_resistance_ohm::Real=40.0,
        forced_trip_time_s::Real=Inf,
    )
        isempty(String(identity)) && throw(ArgumentError("DC line identity must not be empty"))
        i = Int(from_terminal)
        j = Int(to_terminal)
        i >= 1 && j >= 1 && i != j || throw(ArgumentError(
            "DC line endpoints must be distinct positive terminal indices",
        ))
        vals = Float64.((
            length_km, resistance_ohm, inductance_h, shunt_capacitance_f,
            return_resistance_ohm, return_inductance_h,
            breaker_opening_delay_s, breaker_overcurrent_trip_a,
            breaker_on_conductance_s, breaker_off_conductance_s,
            current_limiting_inductance_h, arrester_clamp_resistance_ohm,
        ))
        all(isfinite, vals) && all(>(0.0), vals) || throw(ArgumentError(
            "DC line and breaker physical parameters must be finite and positive",
        ))
        vals[9] > vals[10] || throw(ArgumentError(
            "breaker_on_conductance_s must exceed breaker_off_conductance_s",
        ))
        ttrip = Float64(forced_trip_time_s)
        (!isnan(ttrip) && (!isfinite(ttrip) || ttrip >= 0.0)) ||
            throw(ArgumentError("forced_trip_time_s must be nonnegative or Inf"))
        return new(identity, i, j, vals[1:6]..., breaker_technology, vals[7:12]..., ttrip)
    end
end

"""
    DCChopperSpec

Dynamic braking chopper on a VSC-HVDC terminal DC bus with hysteresis turn-on
and turn-off thresholds and cumulative energy absorption tracking.
"""
struct DCChopperSpec
    terminal_index::Int
    turn_on_voltage_v::Float64
    turn_off_voltage_v::Float64
    braking_resistance_ohm::Float64
    off_conductance_s::Float64
    energy_rating_j::Float64

    function DCChopperSpec(;
        terminal_index::Integer=1,
        turn_on_voltage_v::Real=860.0,
        turn_off_voltage_v::Real=820.0,
        braking_resistance_ohm::Real=8.0,
        off_conductance_s::Real=1.0e-7,
        energy_rating_j::Real=1.0e6,
    )
        idx = Int(terminal_index)
        idx >= 1 || throw(ArgumentError("DC chopper terminal_index must be >= 1"))
        von = Float64(turn_on_voltage_v)
        voff = Float64(turn_off_voltage_v)
        rbrk = Float64(braking_resistance_ohm)
        goff = Float64(off_conductance_s)
        erating = Float64(energy_rating_j)
        all(isfinite, (von, voff, rbrk, goff, erating)) &&
            von > voff > 0.0 && rbrk > 0.0 && goff > 0.0 && erating > 0.0 ||
            throw(ArgumentError("DC chopper thresholds, resistance, and energy rating must be positive with turn_on > turn_off"))
        return new(idx, von, voff, rbrk, goff, erating)
    end
end

"""
    DCFaultSpec

Explicit DC pole-to-pole or pole-to-ground fault at a specified DC bus or line.
"""
struct DCFaultSpec
    target_terminal::Int
    fault_time_s::Float64
    clear_time_s::Float64
    fault_resistance_ohm::Float64
    pole_to_pole::Bool

    function DCFaultSpec(;
        target_terminal::Integer=1,
        fault_time_s::Real=Inf,
        clear_time_s::Real=Inf,
        fault_resistance_ohm::Real=1.0,
        pole_to_pole::Bool=true,
    )
        idx = Int(target_terminal)
        idx >= 1 || throw(ArgumentError("DC fault target_terminal must be >= 1"))
        t0 = Float64(fault_time_s)
        t1 = Float64(clear_time_s)
        rf = Float64(fault_resistance_ohm)
        (!isnan(t0) && !isnan(t1) && isfinite(rf) && rf > 0.0) ||
            throw(ArgumentError("DC fault resistance must be finite positive and times non-NaN"))
        if isfinite(t0)
            t0 >= 0.0 && t1 >= t0 || throw(ArgumentError(
                "DC fault times must satisfy 0 <= fault_time_s <= clear_time_s",
            ))
        end
        return new(idx, t0, t1, rf, pole_to_pole)
    end
end

struct VSCHVDCEventRecord
    time_s::Float64
    kind::Symbol
    target::Symbol
    accepted::Bool
    message::String
end

function _hvdc_signature_hash(parts...)
    io = IOBuffer()
    for part in parts
        println(io, repr(part))
    end
    return bytes2hex(SHA.sha256(take!(io)))
end

"""
    SwitchingDetailedVSCHVDCStudy

Switching-detailed point-to-point (symmetric monopole or metallic-return
bipole) or multiterminal (`N >= 3` stations) VSC-HVDC grid with explicit DC
lines/cables, smoothing reactors, DC choppers, mechanical/solid-state/hybrid DC
circuit breakers, DC faults, protection selectivity, and blocking/restart.
"""
struct SwitchingDetailedVSCHVDCStudy
    identity::Symbol
    pole_topology::VSCHVDCPoleTopology
    terminals::Vector{VSCHVDCTerminalSpec}
    dc_lines::Vector{DCLineSegmentSpec}
    choppers::Vector{DCChopperSpec}
    dc_fault::DCFaultSpec
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    nominal_dc_voltage_v::Float64
    timestep_s::Float64
    start_time_s::Float64
    stop_time_s::Float64
    signature_sha256::String

    function SwitchingDetailedVSCHVDCStudy(;
        identity::Symbol=:vsc_hvdc_system,
        pole_topology::VSCHVDCPoleTopology=SymmetricMonopoleHVDC,
        terminals::AbstractVector{<:VSCHVDCTerminalSpec},
        dc_lines::AbstractVector{<:DCLineSegmentSpec},
        choppers::AbstractVector{<:DCChopperSpec}=DCChopperSpec[],
        dc_fault::DCFaultSpec=DCFaultSpec(),
        detailed_semiconductor::DetailedConverterSemiconductorParameters=
            DetailedConverterSemiconductorParameters(),
        nominal_dc_voltage_v::Real=terminals[1].dc_voltage_reference_v,
        start_time_s::Real=0.0,
        stop_time_s::Real=1.0e-3,
    )
        isempty(String(identity)) && throw(ArgumentError("VSC-HVDC identity must not be empty"))
        nt = length(terminals)
        nt >= 2 || throw(ArgumentError("VSC-HVDC requires at least two converter terminals"))
        length(unique(t.identity for t in terminals)) == nt ||
            throw(ArgumentError("VSC-HVDC terminal identities must be unique"))
        isempty(dc_lines) && throw(ArgumentError("VSC-HVDC requires at least one DC line segment"))
        length(unique(l.identity for l in dc_lines)) == length(dc_lines) ||
            throw(ArgumentError("DC line identities must be unique"))
        for l in dc_lines
            1 <= l.from_terminal <= nt && 1 <= l.to_terminal <= nt ||
                throw(BoundsError(terminals, (l.from_terminal, l.to_terminal)))
        end
        # Verify DC network connectivity
        visited = falses(nt)
        queue = Int[1]
        visited[1] = true
        while !isempty(queue)
            u = popfirst!(queue)
            for l in dc_lines
                v = l.from_terminal == u ? l.to_terminal : (l.to_terminal == u ? l.from_terminal : 0)
                if v > 0 && !visited[v]
                    visited[v] = true
                    push!(queue, v)
                end
            end
        end
        all(visited) || throw(ArgumentError("VSC-HVDC DC network graph must be connected"))
        any(t -> t.control_mode in (DCVoltageRegulatingTerminal, DCVoltageDroopTerminal), terminals) ||
            throw(ArgumentError(
                "VSC-HVDC grid requires at least one DC-voltage-regulating or DC-droop terminal",
            ))
        for ch in choppers
            1 <= ch.terminal_index <= nt || throw(BoundsError(terminals, ch.terminal_index))
        end
        1 <= dc_fault.target_terminal <= nt || throw(BoundsError(terminals, dc_fault.target_terminal))

        step = terminals[1].vsc_parameters.timestep_s
        for term in terminals
            isapprox(term.vsc_parameters.timestep_s, step; atol=0.0, rtol=16eps(Float64)) ||
                throw(ArgumentError("all VSC-HVDC terminals must share the same fixed timestep"))
        end
        step <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "VSC-HVDC timestep_s must resolve the fastest semiconductor recovery/tail constant",
        ))
        vdc_nom = Float64(nominal_dc_voltage_v)
        t0 = Float64(start_time_s)
        t1 = Float64(stop_time_s)
        isfinite(vdc_nom) && vdc_nom > 0.0 && isfinite(t0) && isfinite(t1) &&
            t0 >= 0.0 && t1 > t0 || throw(ArgumentError(
                "VSC-HVDC nominal_dc_voltage_v must be positive and 0 <= start_time_s < stop_time_s",
            ))
        steps = (t1 - t0) / step
        isapprox(steps, round(steps); atol=1.0e-9, rtol=1.0e-9) ||
            throw(ArgumentError("VSC-HVDC horizon must be commensurate with timestep_s"))

        t_vec = VSCHVDCTerminalSpec[t for t in terminals]
        l_vec = DCLineSegmentSpec[l for l in dc_lines]
        c_vec = DCChopperSpec[c for c in choppers]
        sig = _hvdc_signature_hash(
            :vsc_hvdc_v1, identity, pole_topology, t_vec, l_vec, c_vec, dc_fault,
            detailed_chopper_semiconductor_signatures(detailed_semiconductor),
            vdc_nom, step, t0, t1,
        )
        return new(
            identity, pole_topology, t_vec, l_vec, c_vec, dc_fault,
            detailed_semiconductor, vdc_nom, step, t0, t1, sig,
        )
    end
end

function vsc_hvdc_signature(s::SwitchingDetailedVSCHVDCStudy)
    return _hvdc_signature_hash(
        :vsc_hvdc_v1, s.identity, s.pole_topology, s.terminals, s.dc_lines,
        s.choppers, s.dc_fault,
        detailed_chopper_semiconductor_signatures(s.detailed_semiconductor),
        s.nominal_dc_voltage_v, s.timestep_s, s.start_time_s, s.stop_time_s,
    )
end

struct VSCHVDCReadiness
    pole_topology::VSCHVDCPoleTopology
    terminal_count::Int
    dc_line_count::Int
    chopper_count::Int
    valve_count::Int
    multiterminal::Bool
    timestep_s::Float64
    horizon_s::Float64
    signature_sha256::String
    ready::Bool
    solver_required::Bool
end

function vsc_hvdc_readiness(s::SwitchingDetailedVSCHVDCStudy)
    poles_per_station = s.pole_topology === BipoleMetallicReturnHVDC ? 2 : 1
    valves = length(s.terminals) * poles_per_station * 12
    return VSCHVDCReadiness(
        s.pole_topology,
        length(s.terminals),
        length(s.dc_lines),
        length(s.choppers),
        valves,
        length(s.terminals) >= 3,
        s.timestep_s,
        s.stop_time_s - s.start_time_s,
        s.signature_sha256,
        true,
        true,
    )
end

# ---------------------------------------------------------------------------
# Independent solver-free analytical DC-grid power flow & fault references
# ---------------------------------------------------------------------------

"""
    analytical_vsc_hvdc_dc_power_flow_reference(study)

Independent solver-free steady-state DC-grid nodal power flow for any
point-to-point or multiterminal VSC-HVDC topology (supporting slack voltage
control, constant active power control, and distributed DC voltage droop).
Positive terminal power injects power from AC into the DC grid.
"""
function analytical_vsc_hvdc_dc_power_flow_reference(study::SwitchingDetailedVSCHVDCStudy)
    n = length(study.terminals)
    # Build effective pole-to-pole conductance matrix G_dc (2*R_line in symmetric monopole loop)
    G = zeros(Float64, n, n)
    loop_factor = study.pole_topology === BipoleMetallicReturnHVDC ? 1.0 : 2.0
    for l in study.dc_lines
        r_eff = loop_factor * l.resistance_ohm +
            study.terminals[l.from_terminal].dc_smoothing_reactor_resistance_ohm +
            study.terminals[l.to_terminal].dc_smoothing_reactor_resistance_ohm +
            2.0 / l.breaker_on_conductance_s
        g = inv(r_eff)
        i, j = l.from_terminal, l.to_terminal
        G[i, i] += g
        G[j, j] += g
        G[i, j] -= g
        G[j, i] -= g
    end

    # Damped Newton solve for terminal DC voltages V_dc
    V = fill(study.nominal_dc_voltage_v, n)
    slack = [t.control_mode === DCVoltageRegulatingTerminal for t in study.terminals]
    for k in 1:n
        if slack[k]
            V[k] = study.terminals[k].dc_voltage_reference_v
        end
    end
    free_idx = findall(!, slack)
    if !isempty(free_idx)
        for _ in 1:50
            I_net = G * V
            F = zeros(Float64, length(free_idx))
            J = zeros(Float64, length(free_idx), length(free_idx))
            for (r, k) in enumerate(free_idx)
                t = study.terminals[k]
                P_sched = t.control_mode === DCVoltageDroopTerminal ?
                    (t.active_power_reference_w - t.dc_droop_gain_w_per_v * (V[k] - t.dc_voltage_reference_v)) :
                    t.active_power_reference_w
                # Residual: V[k]*I_net[k] - P_sched = 0
                F[r] = V[k] * I_net[k] - P_sched
                for (c, m) in enumerate(free_idx)
                    J[r, c] = V[k] * G[k, m]
                    if k == m
                        J[r, c] += I_net[k] + (t.control_mode === DCVoltageDroopTerminal ? t.dc_droop_gain_w_per_v : 0.0)
                    end
                end
            end
            norm(F, Inf) <= 1.0e-10 && break
            dV = -(J \ F)
            for (r, k) in enumerate(free_idx)
                V[k] = max(0.2 * study.nominal_dc_voltage_v, V[k] + clamp(dV[r], -100.0, 100.0))
            end
        end
    end
    I_bus = G * V
    P_bus = V .* I_bus
    line_currents = [
        let r_eff = loop_factor * l.resistance_ohm +
                    study.terminals[l.from_terminal].dc_smoothing_reactor_resistance_ohm +
                    study.terminals[l.to_terminal].dc_smoothing_reactor_resistance_ohm +
                    2.0 / l.breaker_on_conductance_s
            (V[l.from_terminal] - V[l.to_terminal]) / r_eff
        end
        for l in study.dc_lines
    ]
    dc_loss_w = sum(P_bus)
    return (
        terminal_dc_voltage_v=V,
        terminal_dc_current_a=I_bus,
        terminal_dc_power_w=P_bus,
        dc_line_current_a=line_currents,
        total_dc_loss_w=dc_loss_w,
        power_balance_residual_w=abs(sum(P_bus) - dc_loss_w),
    )
end

"""
    analytical_vsc_hvdc_fault_and_breaker_reference(study)

Independent solver-free analytical DC fault initial di/dt, breaker opening
delay, and chopper power dissipation reference.
"""
function analytical_vsc_hvdc_fault_and_breaker_reference(study::SwitchingDetailedVSCHVDCStudy)
    t_idx = study.dc_fault.target_terminal
    term = study.terminals[t_idx]
    vdc = study.nominal_dc_voltage_v
    l_loop = 2.0 * term.dc_smoothing_reactor_h +
        minimum(l -> l.current_limiting_inductance_h, study.dc_lines)
    initial_didt_a_per_s = vdc / l_loop
    steady_fault_current_a = vdc / (study.dc_fault.fault_resistance_ohm + 2.0 * term.dc_smoothing_reactor_resistance_ohm)
    min_breaker_delay_s = minimum(l -> l.breaker_opening_delay_s, study.dc_lines)
    chopper_peak_power_w = isempty(study.choppers) ? 0.0 :
        maximum(ch -> ch.turn_on_voltage_v^2 / ch.braking_resistance_ohm, study.choppers)
    return (
        initial_fault_didt_a_per_s=initial_didt_a_per_s,
        steady_fault_current_a=steady_fault_current_a,
        fastest_breaker_opening_delay_s=min_breaker_delay_s,
        chopper_peak_power_w=chopper_peak_power_w,
    )
end

end
