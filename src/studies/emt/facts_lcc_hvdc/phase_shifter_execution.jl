mutable struct QuadraturePhaseShifterRuntime{S,N,V,L,X,I}
    study::S
    network::N
    valves::V
    load_branches::L
    excitation_transformer::X
    injection_transformer::I
    sending_nodes::NTuple{3,Int}
    receiving_nodes::NTuple{3,Int}
    lead_tap_nodes::NTuple{3,Int}
    lag_tap_nodes::NTuple{3,Int}
    injection_control_nodes::NTuple{3,Int}
    lead_polarity::Int8
    lag_polarity::Int8
    commanded_polarity::Int8
    blocked::Bool
    time_s::Float64
    source_energy_j::Float64
    dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    last_kcl_residual_a::Float64
    maximum_relative_flux_residual::Float64
    post_event_damping_pending::Bool
    events::Vector{FACTSLCCSystems.FACTSLCCEventRecord}
end

mutable struct QuadraturePhaseShifterRecorder
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Matrix{Float64}
    inserted_voltage_v::Matrix{Float64}
    excitation_tap_voltage_v::Matrix{Float64}
    injection_control_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    line_current_a::Matrix{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    tap_polarity::Matrix{Int8}
    line_active_power_w::Vector{Float64}
    line_reactive_power_var::Vector{Float64}
    stored_energy_j::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    write_index::Int
end

mutable struct QuadraturePhaseShifterIntegrator{R,T}
    runtime::R
    transaction::T
    recorder::QuadraturePhaseShifterRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{
        Nothing,
        FACTSLCCSystems.FACTSLCCInitializationReport,
    }
end

mutable struct QuadraturePhaseShifterBalanceAccounting{P,C}
    previous_power::P
    previous_companion::C
    previous_line_flux_wb::Vector{Float64}
    previous_line_inductor_voltage_v::Vector{Float64}
    source_energy_j::Float64
    resistive_dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    maximum_relative_flux_residual::Float64
end

function _phase_shifter_source_voltage(study, phase::Int, time_s::Real)
    angle = 2pi * study.source_frequency_hz * Float64(time_s) -
        2pi * (phase - 1) / 3
    return study.source_phase_peak_voltage_v * sin(angle)
end

_phase_shifter_source_values(study, time_s) = [
    _phase_shifter_source_voltage(study, phase, time_s) for phase in 1:3
]

function _phase_shifter_transformer_stored_energy(apparatus)
    state = apparatus.accepted_state
    hasproperty(state, :stored_energy_j) && return state.stored_energy_j
    energy = 0.0
    for name in (
        :stored_leakage_energy_j,
        :stored_magnetic_energy_j,
        :stored_frequency_dependent_winding_energy_j,
        :stored_electric_energy_j,
    )
        hasproperty(state, name) && (energy += getproperty(state, name))
    end
    return energy
end

function _phase_shifter_transformer_dissipated_energy(apparatus)
    state = apparatus.accepted_state
    hasproperty(state, :dissipated_energy_j) && return state.dissipated_energy_j
    energy = 0.0
    for name in (
        :winding_loss_energy_j,
        :frequency_dependent_winding_loss_energy_j,
        :dielectric_loss_energy_j,
        :hysteresis_loss_energy_j,
        :classical_eddy_core_loss_energy_j,
        :excess_core_loss_energy_j,
    )
        hasproperty(state, name) && (energy += getproperty(state, name))
    end
    return energy
end

function _phase_shifter_transformer_flux(apparatus)
    state = apparatus.accepted_state
    if hasproperty(state, :branch_flux_wb)
        return copy(getproperty(state, :branch_flux_wb))
    elseif hasproperty(state, :coil_current_a)
        inductance = something(apparatus.preparation.effective_linear_inductance_h)
        return inductance * getproperty(state, :coil_current_a)
    end
    return Float64[]
end

function _seed_quadrature_phase_shifter(
    study::FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy,
)
    sending_nodes = (1, 2, 3)
    receiving_nodes = (4, 5, 6)
    lead_tap_nodes = (7, 8, 9)
    lag_tap_nodes = (10, 11, 12)
    injection_control_nodes = (13, 14, 15)
    lead_tap = only(filter(tap -> tap.polarity > 0, study.taps))
    lag_tap = only(filter(tap -> tap.polarity < 0, study.taps))
    initial_tap = only(filter(
        tap -> tap.identity === study.initial_tap_identity,
        study.taps,
    ))
    valves = ntuple(12) do index
        phase = (index + 3) ÷ 4
        position = mod1(index, 4)
        tap_node = position <= 2 ? lead_tap_nodes[phase] : lag_tap_nodes[phase]
        forward = isodd(position)
        _shunt_thyristor(
            study,
            forward ? tap_node : injection_control_nodes[phase],
            forward ? injection_control_nodes[phase] : tap_node,
            study.initial_state.conducting_state[index],
        )
    end
    excitation_transformer = TransformerApparatus.transformer_apparatus_runtime(
        study.excitation_transformer,
        [sending_nodes..., lead_tap_nodes..., lag_tap_nodes...],
    )
    injection_transformer = TransformerApparatus.transformer_apparatus_runtime(
        study.injection_transformer,
        [injection_control_nodes..., sending_nodes..., receiving_nodes...],
    )
    sources = [Branches.TwoTerminalTheveninSource(
        sending_nodes[phase],
        0,
        inv(study.source_resistance_ohm),
        time_s -> _phase_shifter_source_voltage(study, phase, time_s),
    ) for phase in 1:3]
    loads = ntuple(3) do phase
        current = study.initial_state.line_current_a[phase]
        Branches.SeriesRLBranch(
            receiving_nodes[phase],
            0,
            study.load_resistance_ohm,
            study.load_inductance_h,
            current,
            study.load_resistance_ohm * current,
            current,
        )
    end
    linear = Nodal.NodalSystem(15, Any[sources..., loads...])
    source_values = _phase_shifter_source_values(study, study.start_time_s)
    excitation_initial = study.excitation_transformer.initial_node_voltage_v
    injection_initial = study.injection_transformer.initial_node_voltage_v
    tolerance = 256eps(Float64) * max(
        study.source_phase_peak_voltage_v,
        maximum(abs, excitation_initial; init=0.0),
        maximum(abs, injection_initial; init=0.0),
        1.0,
    )
    maximum(abs, excitation_initial[1:3] - source_values) <= tolerance &&
        maximum(abs, injection_initial[4:6] - source_values) <= tolerance ||
        throw(ArgumentError(
            "quadrature phase-shifter transformer preparations disagree with the sending-bus initial voltage",
        ))
    maximum(abs, excitation_initial[1:3] - injection_initial[4:6]) <= tolerance ||
        throw(ArgumentError(
            "quadrature phase-shifter transformer preparations disagree at their shared sending terminals",
        ))
    linear.v[collect(sending_nodes)] .= source_values
    linear.v[collect(receiving_nodes)] .= injection_initial[7:9]
    linear.v[collect(lead_tap_nodes)] .= excitation_initial[4:6]
    linear.v[collect(lag_tap_nodes)] .= excitation_initial[7:9]
    linear.v[collect(injection_control_nodes)] .= injection_initial[1:3]
    for valve in valves
        Nonlinear.initialize_power_semiconductor_junction_state!(
            valve,
            Branches.branch_voltage(linear.v, valve.a, valve.b),
        )
    end
    nominal_impedance = max(
        study.source_resistance_ohm,
        study.load_resistance_ohm,
        2pi * study.source_frequency_hz * study.load_inductance_h,
    )
    devices = Any[
        valves...,
        excitation_transformer,
        injection_transformer,
    ]
    nonlinear = NonlinearNodalSystem(
        linear,
        devices;
        scales=NonlinearNetworkScales(
            15,
            0;
            nominal_voltage_v=study.source_phase_peak_voltage_v,
            nominal_current_a=max(study.source_phase_peak_voltage_v / nominal_impedance, 1.0),
        ),
    )
    return QuadraturePhaseShifterRuntime(
        study,
        nonlinear,
        valves,
        loads,
        excitation_transformer,
        injection_transformer,
        sending_nodes,
        receiving_nodes,
        lead_tap_nodes,
        lag_tap_nodes,
        injection_control_nodes,
        lead_tap.polarity,
        lag_tap.polarity,
        initial_tap.polarity,
        false,
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        false,
        FACTSLCCSystems.FACTSLCCEventRecord[],
    )
end

function QuadraturePhaseShifterRecorder(sample_count::Integer)
    count = Int(sample_count)
    count > 1 || throw(ArgumentError(
        "quadrature phase-shifter recorder requires at least two samples",
    ))
    return QuadraturePhaseShifterRecorder(
        zeros(count),
        zeros(3, count),
        zeros(3, count),
        zeros(3, count),
        zeros(6, count),
        zeros(3, count),
        zeros(3, count),
        zeros(3, count),
        falses(12, count),
        falses(12, count),
        falses(12, count),
        zeros(Int8, 3, count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        0,
    )
end

function _phase_shifter_source_currents(runtime, time_s=runtime.time_s)
    linear = nonlinear_linear_system(runtime.network)
    source = _phase_shifter_source_values(runtime.study, time_s)
    return [(source[phase] - linear.v[runtime.sending_nodes[phase]]) /
        runtime.study.source_resistance_ohm for phase in 1:3]
end

_phase_shifter_line_currents(runtime) =
    [branch.i_last for branch in runtime.load_branches]

function _phase_shifter_semiconductor_dissipated_energy(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.semiconductor_dissipated_energy_j + valve.snubber.dissipated_energy_j
    end
end

function _phase_shifter_semiconductor_loss(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.last_semiconductor_loss_w + valve.snubber.last_resistor_loss_w
    end
end

function _phase_shifter_stored_energy(runtime)
    energy = 0.5 * runtime.study.load_inductance_h *
        sum(branch.i_last^2 for branch in runtime.load_branches)
    energy += _phase_shifter_transformer_stored_energy(runtime.excitation_transformer)
    energy += _phase_shifter_transformer_stored_energy(runtime.injection_transformer)
    return energy + sum(runtime.valves; init=0.0) do valve
        terminal = Nonlinear.power_semiconductor_terminal_state(valve)
        extended = Nonlinear.power_semiconductor_extended_state(valve)
        terminal.snubber_capacitor_energy_j + extended.junction_stored_energy_j
    end
end

function _phase_shifter_transformer_dissipation(runtime)
    return _phase_shifter_transformer_dissipated_energy(
        runtime.excitation_transformer,
    ) + _phase_shifter_transformer_dissipated_energy(
        runtime.injection_transformer,
    )
end

function _phase_shifter_power(runtime, time_s=runtime.time_s)
    source_voltage = _phase_shifter_source_values(runtime.study, time_s)
    source_current = _phase_shifter_source_currents(runtime, time_s)
    line_current = _phase_shifter_line_currents(runtime)
    return (
        source_w=dot(source_voltage, source_current),
        source_loss_w=runtime.study.source_resistance_ohm * sum(abs2, source_current),
        load_loss_w=runtime.study.load_resistance_ohm * sum(abs2, line_current),
        semiconductor_loss_w=_phase_shifter_semiconductor_loss(runtime),
    )
end

function _phase_shifter_line_companion_state(runtime)
    flux = [branch.l * branch.i_last for branch in runtime.load_branches]
    voltage = [branch.v_prev - branch.r * branch.i_last
        for branch in runtime.load_branches]
    return flux, voltage
end

function _phase_shifter_companion(runtime)
    linear = nonlinear_linear_system(runtime.network)
    linear_terminal_power_w = 0.0
    linear_dissipated_power_w = 0.0
    linear_stored_energy_j = 0.0
    for branch in runtime.load_branches
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        current = branch.i_last
        linear_terminal_power_w += voltage * current
        linear_dissipated_power_w += branch.r * current^2
        linear_stored_energy_j += 0.5 * branch.l * current^2
    end
    transformer_terminal_power_w = 0.0
    transformer_stored_energy_j = 0.0
    transformer_dissipated_energy_j = 0.0
    for apparatus in (runtime.excitation_transformer, runtime.injection_transformer)
        state = apparatus.accepted_state
        transformer_terminal_power_w += dot(
            state.terminal_voltage_v,
            state.terminal_current_a,
        )
        transformer_stored_energy_j += _phase_shifter_transformer_stored_energy(apparatus)
        transformer_dissipated_energy_j += _phase_shifter_transformer_dissipated_energy(apparatus)
    end
    return (
        linear_terminal_power_w=linear_terminal_power_w,
        linear_dissipated_power_w=linear_dissipated_power_w,
        linear_stored_energy_j=linear_stored_energy_j,
        transformer_terminal_power_w=transformer_terminal_power_w,
        transformer_stored_energy_j=transformer_stored_energy_j,
        transformer_dissipated_energy_j=transformer_dissipated_energy_j,
    )
end

function _phase_shifter_device_companion_residual(runtime)
    return sum(runtime.valves; init=0.0) do valve
        Nonlinear._power_semiconductor_companion_energy_residual_j(valve)
    end
end

function QuadraturePhaseShifterBalanceAccounting(runtime)
    flux, voltage = _phase_shifter_line_companion_state(runtime)
    return QuadraturePhaseShifterBalanceAccounting(
        _phase_shifter_power(runtime),
        _phase_shifter_companion(runtime),
        flux,
        voltage,
        0.0,
        0.0,
        0.0,
        0.0,
    )
end

function _observe_quadrature_phase_shifter_substep!(
    accounting::QuadraturePhaseShifterBalanceAccounting,
    runtime,
    _system,
    time_s,
    step_s,
    companion_method,
    _substep_index,
)
    final_power = _phase_shifter_power(runtime, time_s)
    final_companion = _phase_shifter_companion(runtime)
    final_flux, final_voltage = _phase_shifter_line_companion_state(runtime)
    weight = companion_method === Branches.TrapezoidalCompanion ? 0.5 :
        companion_method === Branches.BackwardEulerCompanion ? 1.0 :
        throw(ArgumentError("quadrature phase shifter received an unknown companion method"))
    blend(previous, final) = weight == 0.5 ? 0.5 * (previous + final) : final
    accounting.source_energy_j += step_s * blend(
        accounting.previous_power.source_w,
        final_power.source_w,
    )
    accounting.resistive_dissipated_energy_j += step_s * (
        blend(accounting.previous_power.source_loss_w, final_power.source_loss_w) +
        blend(accounting.previous_power.load_loss_w, final_power.load_loss_w)
    )
    previous_companion = accounting.previous_companion
    accounting.linear_companion_energy_residual_j += step_s * blend(
        previous_companion.linear_terminal_power_w,
        final_companion.linear_terminal_power_w,
    ) - step_s * blend(
        previous_companion.linear_dissipated_power_w,
        final_companion.linear_dissipated_power_w,
    ) - (
        final_companion.linear_stored_energy_j -
        previous_companion.linear_stored_energy_j
    ) + step_s * blend(
        previous_companion.transformer_terminal_power_w,
        final_companion.transformer_terminal_power_w,
    ) - (
        final_companion.transformer_dissipated_energy_j -
        previous_companion.transformer_dissipated_energy_j
    ) - (
        final_companion.transformer_stored_energy_j -
        previous_companion.transformer_stored_energy_j
    )
    for index in eachindex(final_flux)
        change = final_flux[index] - accounting.previous_line_flux_wb[index]
        integral = step_s * blend(
            accounting.previous_line_inductor_voltage_v[index],
            final_voltage[index],
        )
        scale = max(
            abs(final_flux[index]),
            abs(accounting.previous_line_flux_wb[index]),
            abs(integral),
            eps(Float64),
        )
        accounting.maximum_relative_flux_residual = max(
            accounting.maximum_relative_flux_residual,
            abs(change - integral) / scale,
        )
    end
    accounting.previous_power = final_power
    accounting.previous_companion = final_companion
    copyto!(accounting.previous_line_flux_wb, final_flux)
    copyto!(accounting.previous_line_inductor_voltage_v, final_voltage)
    return nothing
end

function _phase_shifter_pair(runtime, phase, polarity)
    offset = 4phase - 3 + (polarity == runtime.lead_polarity ? 0 : 2)
    return (runtime.valves[offset], runtime.valves[offset + 1])
end

function _command_quadrature_phase_shifter_valves!(runtime, time_s)
    desired = runtime.blocked ? Int8(0) : runtime.commanded_polarity
    changed = false
    for phase in 1:3
        lead_pair = _phase_shifter_pair(runtime, phase, runtime.lead_polarity)
        lag_pair = _phase_shifter_pair(runtime, phase, runtime.lag_polarity)
        for valve in (desired == runtime.lead_polarity ? lag_pair : lead_pair)
            changed |= Nonlinear.request_power_semiconductor_gate!(valve, false, time_s)
        end
        selected = desired == runtime.lead_polarity ? lead_pair : lag_pair
        opposite = desired == runtime.lead_polarity ? lag_pair : lead_pair
        safe = desired != 0 && !any(valve -> valve.closed, opposite) &&
            !any(valve -> valve.gate_driver.applied_on, opposite)
        for valve in selected
            changed |= Nonlinear.request_power_semiconductor_gate!(valve, safe, time_s)
        end
        if desired == 0
            for valve in (lead_pair..., lag_pair...)
                changed |= Nonlinear.request_power_semiconductor_gate!(valve, false, time_s)
            end
        end
    end
    return changed
end

function _synchronize_quadrature_phase_shifter_conduction!(runtime, time_s)
    linear = nonlinear_linear_system(runtime.network)
    changed = false
    for valve in runtime.valves
        previous = valve.closed
        voltage = Branches.branch_voltage(linear.v, valve.a, valve.b)
        forward_biased = voltage >=
            Nonlinear.power_semiconductor_forward_turn_on_voltage(valve)
        if previous
            if valve.last_forward_current_a < valve.holding_current &&
               !(valve.gate_driver.applied_on && forward_biased)
                Nonlinear.apply_power_semiconductor_forward_extinction!(valve, time_s)
            end
        elseif valve.gate_driver.applied_on && forward_biased
            Nonlinear.apply_power_semiconductor_forward_turn_on!(valve, time_s)
        end
        changed |= previous != valve.closed
    end
    return changed
end

function _apply_quadrature_phase_shifter_commands!(runtime, endpoint)
    changed = false
    for command in FACTSLCCSystems.facts_lcc_commands_at_boundary(
        runtime.study.specification,
        endpoint,
    )
        if command.kind === FACTSLCCSystems.FACTSLCCReferenceStep
            runtime.commanded_polarity = Int8(round(Int, command.value))
        elseif command.kind === FACTSLCCSystems.FACTSLCCBlock
            runtime.blocked = true
        elseif command.kind === FACTSLCCSystems.FACTSLCCDeblock
            runtime.blocked = false
        else
            throw(ArgumentError("unsupported quadrature phase-shifter event command"))
        end
        changed = true
        push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
            endpoint,
            Symbol(string(command.kind)),
            :quadrature_phase_shifter,
            true;
            message="accepted typed quadrature phase-shifter command",
        ))
    end
    return changed
end

function _record_quadrature_phase_shifter_topology_events!(
    events_target::Vector{FACTSLCCSystems.FACTSLCCEventRecord},
    runtime,
    previous_state::BitVector,
    event_time_s::Float64,
)
    for (index, valve) in enumerate(runtime.valves)
        previous_state[index] == valve.closed && continue
        push!(events_target, FACTSLCCSystems.FACTSLCCEventRecord(
            event_time_s,
            valve.closed ? :forward_turn_on : :forward_extinction,
            Symbol("quadrature_phase_shifter_thyristor_", index),
            true;
            message="accepted phase-shifter firing or physical current-zero extinction",
        ))
        previous_state[index] = valve.closed
    end
    return events_target
end

function _quadrature_phase_shifter_applied_polarity(runtime, phase)
    lead = _phase_shifter_pair(runtime, phase, runtime.lead_polarity)
    lag = _phase_shifter_pair(runtime, phase, runtime.lag_polarity)
    lead_active = any(valve -> valve.closed || valve.gate_driver.applied_on, lead)
    lag_active = any(valve -> valve.closed || valve.gate_driver.applied_on, lag)
    lead_active && lag_active && throw(ArgumentError(
        "quadrature phase-shifter tap interlock admitted simultaneous polarities",
    ))
    return lead_active ? runtime.lead_polarity :
        lag_active ? runtime.lag_polarity : Int8(0)
end

function _record_quadrature_phase_shifter_sample!(
    recorder,
    runtime,
    index,
    energy_residual_w,
)
    linear = nonlinear_linear_system(runtime.network)
    sending = [linear.v[node] for node in runtime.sending_nodes]
    receiving = [linear.v[node] for node in runtime.receiving_nodes]
    lead = [linear.v[node] for node in runtime.lead_tap_nodes]
    lag = [linear.v[node] for node in runtime.lag_tap_nodes]
    control = [linear.v[node] for node in runtime.injection_control_nodes]
    source_current = _phase_shifter_source_currents(runtime)
    line_current = _phase_shifter_line_currents(runtime)
    inserted = sending .- receiving
    recorder.time_s[index] = runtime.time_s
    recorder.sending_voltage_v[:, index] .= sending
    recorder.receiving_voltage_v[:, index] .= receiving
    recorder.inserted_voltage_v[:, index] .= inserted
    recorder.excitation_tap_voltage_v[:, index] .= vcat(lead, lag)
    recorder.injection_control_voltage_v[:, index] .= control
    recorder.source_current_a[:, index] .= source_current
    recorder.line_current_a[:, index] .= line_current
    for (valve_index, valve) in enumerate(runtime.valves)
        recorder.requested_firing_state[valve_index, index] =
            valve.gate_driver.commanded_on
        recorder.applied_firing_state[valve_index, index] =
            valve.gate_driver.applied_on
        recorder.conducting_state[valve_index, index] = valve.closed
    end
    for phase in 1:3
        recorder.tap_polarity[phase, index] =
            _quadrature_phase_shifter_applied_polarity(runtime, phase)
    end
    recorder.line_active_power_w[index] = dot(receiving, line_current)
    recorder.line_reactive_power_var[index] =
        _shunt_reactive_power(receiving, line_current)
    recorder.stored_energy_j[index] = _phase_shifter_stored_energy(runtime)
    recorder.kcl_residual_a[index] = runtime.last_kcl_residual_a
    recorder.energy_residual_w[index] = energy_residual_w
    recorder.write_index = index
    return recorder
end

function prepare_switching_detailed_quadrature_phase_shifter(
    study::FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterStudy,
)
    runtime = _seed_quadrature_phase_shifter(study)
    sample_count = round(Int, (study.stop_time_s - study.start_time_s) /
        study.specification.timing.fixed_step_s) + 1
    integrator = QuadraturePhaseShifterIntegrator(
        runtime,
        TimestepTransaction(runtime),
        QuadraturePhaseShifterRecorder(sample_count),
        0,
        false,
        false,
        nothing,
        nothing,
    )
    _record_quadrature_phase_shifter_sample!(integrator.recorder, runtime, 1, 0.0)
    return integrator
end

function _advance_switching_detailed_quadrature_phase_shifter!(integrator)
    integrator.failed && throw(ArgumentError(
        "quadrature phase-shifter integrator is terminally failed: $(integrator.last_failure)",
    ))
    integrator.completed && return false
    runtime = integrator.runtime
    study = runtime.study
    step = study.specification.timing.fixed_step_s
    final_step = length(integrator.recorder.time_s) - 1
    next_step = integrator.accepted_step_index + 1
    next_step > final_step && begin
        integrator.completed = true
        return false
    end
    start_time = runtime.time_s
    endpoint = study.start_time_s + next_step * step
    previous_energy = _phase_shifter_stored_energy(runtime)
    previous_semiconductor_energy =
        _phase_shifter_semiconductor_dissipated_energy(runtime)
    previous_transformer_dissipation =
        _phase_shifter_transformer_dissipation(runtime)
    previous_device_residual = _phase_shifter_device_companion_residual(runtime)
    previous_state = BitVector(getfield.(runtime.valves, :closed))
    begin_timestep_transaction!(integrator.transaction)
    try
        accounting = QuadraturePhaseShifterBalanceAccounting(runtime)
        step_events = FACTSLCCSystems.FACTSLCCEventRecord[]
        command_changed = _apply_quadrature_phase_shifter_commands!(runtime, endpoint)
        gate_changed = _command_quadrature_phase_shifter_valves!(runtime, start_time)
        conduction_changed =
            _synchronize_quadrature_phase_shifter_conduction!(runtime, start_time)
        _record_quadrature_phase_shifter_topology_events!(
            step_events,
            runtime,
            previous_state,
            start_time,
        )
        topology_changed = command_changed || gate_changed || conduction_changed ||
            runtime.post_event_damping_pending
        result = advance_nonlinear_step!(
            runtime.network,
            endpoint,
            step;
            require_event_root_value=true,
            directed_conduction_events=true,
            discontinuity_treatment=topology_changed ?
                :two_backward_euler_half_steps : :none,
            discontinuity_reason=topology_changed ? :topology_change : :none,
            accepted_substep_observer=(system, time_s, substep_s,
                companion_method, substep_index) ->
                _observe_quadrature_phase_shifter_substep!(
                    accounting,
                    runtime,
                    system,
                    time_s,
                    substep_s,
                    companion_method,
                    substep_index,
                ),
            accepted_event_observer=(_system, event_time_s, _events) ->
                _record_quadrature_phase_shifter_topology_events!(
                    step_events,
                    runtime,
                    previous_state,
                    Float64(event_time_s),
                ),
        )
        result.accepted || throw(something(result.failure))
        runtime.last_kcl_residual_a = result.diagnostics.maximum_kcl_residual_a
        runtime.post_event_damping_pending =
            result.diagnostics.discontinuity_reason === :localized_event ||
            result.diagnostics.companion_method === :trapezoidal_boundary_event
        runtime.time_s = endpoint
        _record_quadrature_phase_shifter_topology_events!(
            step_events,
            runtime,
            previous_state,
            endpoint,
        )
        append!(runtime.events, step_events)
        semiconductor_increment =
            _phase_shifter_semiconductor_dissipated_energy(runtime) -
            previous_semiconductor_energy
        transformer_dissipation_increment =
            _phase_shifter_transformer_dissipation(runtime) -
            previous_transformer_dissipation
        dissipated_increment = accounting.resistive_dissipated_energy_j +
            semiconductor_increment + transformer_dissipation_increment
        stored_energy = _phase_shifter_stored_energy(runtime)
        device_residual_increment =
            _phase_shifter_device_companion_residual(runtime) -
            previous_device_residual
        energy_residual = (
            accounting.source_energy_j - dissipated_increment -
            (stored_energy - previous_energy) -
            accounting.linear_companion_energy_residual_j -
            device_residual_increment
        ) / step
        runtime.source_energy_j += accounting.source_energy_j
        runtime.dissipated_energy_j += dissipated_increment
        runtime.linear_companion_energy_residual_j +=
            accounting.linear_companion_energy_residual_j
        runtime.maximum_relative_flux_residual = max(
            runtime.maximum_relative_flux_residual,
            accounting.maximum_relative_flux_residual,
        )
        commit_timestep_transaction!(integrator.transaction)
        integrator.accepted_step_index = next_step
        integrator.completed = next_step == final_step
        _record_quadrature_phase_shifter_sample!(
            integrator.recorder,
            runtime,
            next_step + 1,
            energy_residual,
        )
        return true
    catch error
        timestep_transaction_active(integrator.transaction) &&
            restore_timestep_transaction!(integrator.transaction)
        integrator.failed = true
        integrator.last_failure = sprint(showerror, error)
        rethrow(error)
    end
end

function advance_switching_detailed_quadrature_phase_shifter!(
    integrator::QuadraturePhaseShifterIntegrator,
    accepted_step_count::Integer=1,
)
    count = Int(accepted_step_count)
    count >= 0 || throw(ArgumentError(
        "quadrature phase-shifter accepted-step count must be nonnegative",
    ))
    final_step = length(integrator.recorder.time_s) - 1
    count <= final_step - integrator.accepted_step_index || throw(ArgumentError(
        "quadrature phase-shifter advancement exceeds its configured horizon",
    ))
    for _ in 1:count
        _advance_switching_detailed_quadrature_phase_shifter!(integrator) ||
            throw(ArgumentError(
                "quadrature phase shifter stopped before the requested accepted-step boundary",
            ))
    end
    return integrator
end

function _switching_detailed_quadrature_phase_shifter_result(integrator)
    runtime = integrator.runtime
    study = runtime.study
    recorder = integrator.recorder
    linear = nonlinear_linear_system(runtime.network)
    sending = [linear.v[node] for node in runtime.sending_nodes]
    receiving = [linear.v[node] for node in runtime.receiving_nodes]
    source_current = _phase_shifter_source_currents(runtime)
    line_current = _phase_shifter_line_currents(runtime)
    stored_energy = _phase_shifter_stored_energy(runtime)
    applied_polarity = Int8[
        _quadrature_phase_shifter_applied_polarity(runtime, phase) for phase in 1:3
    ]
    flux = vcat(
        study.load_inductance_h .* line_current,
        _phase_shifter_transformer_flux(runtime.excitation_transformer),
        _phase_shifter_transformer_flux(runtime.injection_transformer),
    )
    signature = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(runtime.time_s),
        join(repr.(sending), ','),
        join(repr.(receiving), ','),
        join(repr.(line_current), ','),
        join(Int.(getfield.(runtime.valves, :closed)), ','),
        join(Int.(applied_polarity), ','),
        repr(stored_energy),
        string(integrator.accepted_step_index),
        string(length(runtime.events)),
    ), '\n')))
    state = FACTSLCCSystems.FACTSLCCSystemState(
        runtime.time_s,
        vcat(sending, receiving),
        vcat(source_current, line_current),
        BitVector(map(valve -> valve.gate_driver.commanded_on, runtime.valves)),
        BitVector(map(valve -> valve.gate_driver.applied_on, runtime.valves)),
        BitVector(getfield.(runtime.valves, :closed)),
        Float64[],
        flux,
        [state.thermal_stored_energy_j
            for state in Nonlinear.power_semiconductor_extended_state.(runtime.valves)],
        Float64[Float64.(applied_polarity)..., runtime.blocked ? 1.0 : 0.0],
        Float64[],
        Float64[],
        Float64[],
        stored_energy,
        runtime.dissipated_energy_j,
        integrator.accepted_step_index,
        length(runtime.events),
        signature,
    )
    stored_change = stored_energy - recorder.stored_energy_j[1]
    integrated_residual = runtime.source_energy_j - runtime.dissipated_energy_j -
        stored_change - runtime.linear_companion_energy_residual_j -
        _phase_shifter_device_companion_residual(runtime)
    energy_scale = max(
        abs(runtime.source_energy_j),
        abs(runtime.dissipated_energy_j),
        abs(stored_change),
        eps(Float64),
    )
    recorded = 1:recorder.write_index
    harmonic_metrics = FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
        recorder.time_s[recorded],
        recorder.receiving_voltage_v[:, recorded],
        study.source_frequency_hz;
        prefix=:receiving_voltage,
    )
    merge!(
        harmonic_metrics,
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.inserted_voltage_v[:, recorded],
            study.source_frequency_hz;
            prefix=:inserted_voltage,
        ),
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.line_current_a[:, recorded],
            study.source_frequency_hz;
            prefix=:line_current,
        ),
    )
    result = FACTSLCCSystems.facts_lcc_system_result(
        study.specification,
        state;
        accepted=integrator.completed && !integrator.failed,
        status=integrator.completed && !integrator.failed ? :ok : :incomplete,
        initialization=integrator.initialization_report,
        events=runtime.events,
        maximum_kcl_residual_a=maximum(recorder.kcl_residual_a),
        relative_charge_residual=0.0,
        relative_flux_residual=runtime.maximum_relative_flux_residual,
        relative_energy_residual=abs(integrated_residual) / energy_scale,
        harmonic_metrics=harmonic_metrics,
    )
    return FACTSLCCSystems.SwitchingDetailedQuadraturePhaseShifterTrace(
        recorder.time_s,
        recorder.sending_voltage_v,
        recorder.receiving_voltage_v,
        recorder.inserted_voltage_v,
        recorder.excitation_tap_voltage_v,
        recorder.injection_control_voltage_v,
        recorder.source_current_a,
        recorder.line_current_a,
        recorder.requested_firing_state,
        recorder.applied_firing_state,
        recorder.conducting_state,
        recorder.tap_polarity,
        recorder.line_active_power_w,
        recorder.line_reactive_power_var,
        recorder.stored_energy_j,
        recorder.kcl_residual_a,
        recorder.energy_residual_w,
        result,
    )
end

function execute_switching_detailed_quadrature_phase_shifter!(
    integrator::QuadraturePhaseShifterIntegrator,
)
    while _advance_switching_detailed_quadrature_phase_shifter!(integrator)
    end
    return _switching_detailed_quadrature_phase_shifter_result(integrator)
end
