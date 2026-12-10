mutable struct SeriesCompensatorRuntime{S,N,V,L,C,R}
    study::S
    network::N
    valves::V
    load_branches::L
    capacitor_branches::C
    reactor_branches::R
    sending_nodes::NTuple{3,Int}
    receiving_nodes::NTuple{3,Int}
    reactor_internal_nodes::NTuple{3,Int}
    time_s::Float64
    source_energy_j::Float64
    dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    last_kcl_residual_a::Float64
    maximum_relative_charge_residual::Float64
    maximum_relative_flux_residual::Float64
    blocked::Bool
    bypassed::Bool
    post_event_damping_pending::Bool
    events::Vector{FACTSLCCSystems.FACTSLCCEventRecord}
end

mutable struct SeriesCompensatorRecorder
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    line_current_a::Matrix{Float64}
    capacitor_current_a::Matrix{Float64}
    reactor_current_a::Matrix{Float64}
    capacitor_voltage_v::Matrix{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    series_active_power_w::Vector{Float64}
    series_reactive_power_var::Vector{Float64}
    stored_energy_j::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    write_index::Int
end

mutable struct SeriesCompensatorIntegrator{R,T}
    runtime::R
    transaction::T
    recorder::SeriesCompensatorRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{
        Nothing,
        FACTSLCCSystems.FACTSLCCInitializationReport,
    }
end

mutable struct SeriesCompensatorBalanceAccounting{P,L}
    previous_power::P
    previous_linear_companion::L
    previous_flux_wb::Vector{Float64}
    previous_inductor_voltage_v::Vector{Float64}
    previous_charge_c::Vector{Float64}
    previous_capacitor_current_a::Vector{Float64}
    source_energy_j::Float64
    resistive_dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    maximum_relative_charge_residual::Float64
    maximum_relative_flux_residual::Float64
end

function _series_source_voltage(study, phase, time_s)
    angle = 2pi * study.source_frequency_hz * time_s - 2pi * (phase - 1) / 3
    return study.source_phase_peak_voltage_v * sin(angle)
end

_series_source_values(study, time_s) =
    [_series_source_voltage(study, phase, time_s) for phase in 1:3]

function _seed_series_compensator(
    study::FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy,
)
    sending_nodes = (1, 2, 3)
    receiving_nodes = (4, 5, 6)
    internal_nodes = (7, 8, 9)
    valves = ntuple(6) do index
        phase = (index + 1) ÷ 2
        positive = isodd(index)
        _shunt_thyristor(
            study,
            positive ? sending_nodes[phase] : internal_nodes[phase],
            positive ? internal_nodes[phase] : sending_nodes[phase],
            study.initial_state.reactor_conducting[index],
        )
    end
    sources = [Branches.TwoTerminalTheveninSource(
        sending_nodes[phase],
        0,
        inv(study.source_resistance_ohm),
        time_s -> _series_source_voltage(study, phase, time_s),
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
    capacitors = ntuple(3) do phase
        reactor_current = study.initial_state.reactor_current_a[phase]
        capacitor_current = study.initial_state.line_current_a[phase] - reactor_current
        Branches.CapacitorBranch(
            sending_nodes[phase],
            receiving_nodes[phase],
            study.tcsc.capacitance_f,
            capacitor_current,
            study.initial_state.capacitor_voltage_v[phase],
            capacitor_current,
        )
    end
    reactors = ntuple(3) do phase
        current = study.initial_state.reactor_current_a[phase]
        Branches.SeriesRLBranch(
            internal_nodes[phase],
            receiving_nodes[phase],
            study.tcsc.reactor_resistance_ohm,
            study.tcsc.reactor_inductance_h,
            current,
            study.tcsc.reactor_resistance_ohm * current,
            current,
        )
    end
    linear = Nodal.NodalSystem(
        9,
        Any[sources..., loads..., capacitors..., reactors...],
    )
    initial_source = _series_source_values(study, study.start_time_s)
    for phase in 1:3
        sending = initial_source[phase]
        receiving = sending - study.initial_state.capacitor_voltage_v[phase]
        linear.v[sending_nodes[phase]] = sending
        linear.v[receiving_nodes[phase]] = receiving
        linear.v[internal_nodes[phase]] = receiving +
            study.tcsc.reactor_resistance_ohm *
                study.initial_state.reactor_current_a[phase]
    end
    for valve in valves
        Nonlinear.initialize_power_semiconductor_junction_state!(
            valve,
            Branches.branch_voltage(linear.v, valve.a, valve.b),
        )
    end
    nominal_impedance = max(
        study.load_resistance_ohm,
        2pi * study.source_frequency_hz * study.load_inductance_h,
        inv(2pi * study.source_frequency_hz * study.tcsc.capacitance_f),
    )
    nonlinear = NonlinearNodalSystem(
        linear,
        collect(valves);
        scales=NonlinearNetworkScales(
            9,
            0;
            nominal_voltage_v=study.source_phase_peak_voltage_v,
            nominal_current_a=max(
                study.source_phase_peak_voltage_v / nominal_impedance,
                1.0,
            ),
        ),
    )
    return SeriesCompensatorRuntime(
        study,
        nonlinear,
        valves,
        loads,
        capacitors,
        reactors,
        sending_nodes,
        receiving_nodes,
        internal_nodes,
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        false,
        false,
        false,
        FACTSLCCSystems.FACTSLCCEventRecord[],
    )
end

function SeriesCompensatorRecorder(sample_count)
    sample_count > 1 || throw(ArgumentError(
        "TCSC recorder requires at least two samples",
    ))
    return SeriesCompensatorRecorder(
        zeros(Float64, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        falses(6, sample_count),
        falses(6, sample_count),
        falses(6, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        0,
    )
end

function _series_source_currents(runtime, time_s=runtime.time_s)
    linear = nonlinear_linear_system(runtime.network)
    source = _series_source_values(runtime.study, time_s)
    return [(source[phase] - linear.v[runtime.sending_nodes[phase]]) /
        runtime.study.source_resistance_ohm for phase in 1:3]
end

_series_line_currents(runtime) = [branch.i_last for branch in runtime.load_branches]
_series_capacitor_currents(runtime) =
    [branch.i_last for branch in runtime.capacitor_branches]
_series_reactor_currents(runtime) =
    [branch.i_last for branch in runtime.reactor_branches]

function _series_semiconductor_dissipated_energy(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.semiconductor_dissipated_energy_j + valve.snubber.dissipated_energy_j
    end
end

function _series_semiconductor_loss(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.last_semiconductor_loss_w + valve.snubber.last_resistor_loss_w
    end
end

function _series_stored_energy(runtime)
    energy = 0.5 * runtime.study.load_inductance_h *
        sum(branch.i_last^2 for branch in runtime.load_branches)
    energy += 0.5 * runtime.study.tcsc.reactor_inductance_h *
        sum(branch.i_last^2 for branch in runtime.reactor_branches)
    energy += 0.5 * runtime.study.tcsc.capacitance_f *
        sum(branch.v_prev^2 for branch in runtime.capacitor_branches)
    return energy + sum(runtime.valves; init=0.0) do valve
        terminal = Nonlinear.power_semiconductor_terminal_state(valve)
        extended = Nonlinear.power_semiconductor_extended_state(valve)
        terminal.snubber_capacitor_energy_j + extended.junction_stored_energy_j
    end
end

function _series_power(runtime, time_s=runtime.time_s)
    source_voltage = _series_source_values(runtime.study, time_s)
    source_current = _series_source_currents(runtime, time_s)
    line_current = _series_line_currents(runtime)
    reactor_current = _series_reactor_currents(runtime)
    return (
        source_w=dot(source_voltage, source_current),
        source_loss_w=runtime.study.source_resistance_ohm * sum(abs2, source_current),
        branch_loss_w=runtime.study.load_resistance_ohm * sum(abs2, line_current) +
            runtime.study.tcsc.reactor_resistance_ohm * sum(abs2, reactor_current),
        semiconductor_loss_w=_series_semiconductor_loss(runtime),
    )
end

function _series_companion_state(runtime)
    flux = Float64[]
    inductor_voltage = Float64[]
    for branch in runtime.load_branches
        push!(flux, branch.l * branch.i_last)
        push!(inductor_voltage, branch.v_prev - branch.r * branch.i_last)
    end
    for branch in runtime.reactor_branches
        push!(flux, branch.l * branch.i_last)
        push!(inductor_voltage, branch.v_prev - branch.r * branch.i_last)
    end
    charge = [branch.c * branch.v_prev for branch in runtime.capacitor_branches]
    capacitor_current = _series_capacitor_currents(runtime)
    return flux, inductor_voltage, charge, capacitor_current
end

function _series_linear_companion(runtime)
    linear = nonlinear_linear_system(runtime.network)
    terminal_power_w = 0.0
    dissipated_power_w = 0.0
    stored_energy_j = 0.0
    for branch in runtime.load_branches
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        current = branch.i_last
        terminal_power_w += voltage * current
        dissipated_power_w += branch.r * current^2
        stored_energy_j += 0.5 * branch.l * current^2
    end
    for branch in runtime.reactor_branches
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        current = branch.i_last
        terminal_power_w += voltage * current
        dissipated_power_w += branch.r * current^2
        stored_energy_j += 0.5 * branch.l * current^2
    end
    for branch in runtime.capacitor_branches
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        current = branch.i_last
        terminal_power_w += voltage * current
        stored_energy_j += 0.5 * branch.c * branch.v_prev^2
    end
    return (
        terminal_power_w=terminal_power_w,
        dissipated_power_w=dissipated_power_w,
        stored_energy_j=stored_energy_j,
    )
end

function _series_device_companion_residual(runtime)
    return sum(runtime.valves; init=0.0) do valve
        Nonlinear._power_semiconductor_companion_energy_residual_j(valve)
    end
end

function SeriesCompensatorBalanceAccounting(runtime)
    flux, voltage, charge, current = _series_companion_state(runtime)
    return SeriesCompensatorBalanceAccounting(
        _series_power(runtime),
        _series_linear_companion(runtime),
        flux,
        voltage,
        charge,
        current,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    )
end

function _observe_series_compensator_substep!(
    accounting::SeriesCompensatorBalanceAccounting,
    runtime,
    _system,
    time_s,
    step_s,
    companion_method,
    _substep_index,
)
    final_power = _series_power(runtime, time_s)
    final_linear = _series_linear_companion(runtime)
    final_flux, final_voltage, final_charge, final_current =
        _series_companion_state(runtime)
    weight = companion_method === Branches.TrapezoidalCompanion ? 0.5 :
        companion_method === Branches.BackwardEulerCompanion ? 1.0 :
        throw(ArgumentError("TCSC received an unknown companion method"))
    blend(previous, final) = weight == 0.5 ? 0.5 * (previous + final) : final
    accounting.source_energy_j += step_s * blend(
        accounting.previous_power.source_w,
        final_power.source_w,
    )
    accounting.resistive_dissipated_energy_j += step_s * (
        blend(accounting.previous_power.source_loss_w, final_power.source_loss_w) +
        blend(accounting.previous_power.branch_loss_w, final_power.branch_loss_w)
    )
    accounting.linear_companion_energy_residual_j += step_s * blend(
        accounting.previous_linear_companion.terminal_power_w,
        final_linear.terminal_power_w,
    ) - step_s * blend(
        accounting.previous_linear_companion.dissipated_power_w,
        final_linear.dissipated_power_w,
    ) - (
        final_linear.stored_energy_j -
        accounting.previous_linear_companion.stored_energy_j
    )
    for index in eachindex(final_flux)
        change = final_flux[index] - accounting.previous_flux_wb[index]
        integral = step_s * blend(
            accounting.previous_inductor_voltage_v[index],
            final_voltage[index],
        )
        scale = max(abs(final_flux[index]),
            abs(accounting.previous_flux_wb[index]), abs(integral), eps(Float64))
        accounting.maximum_relative_flux_residual = max(
            accounting.maximum_relative_flux_residual,
            abs(change - integral) / scale,
        )
    end
    for index in eachindex(final_charge)
        change = final_charge[index] - accounting.previous_charge_c[index]
        integral = step_s * blend(
            accounting.previous_capacitor_current_a[index],
            final_current[index],
        )
        scale = max(abs(final_charge[index]),
            abs(accounting.previous_charge_c[index]), abs(integral), eps(Float64))
        accounting.maximum_relative_charge_residual = max(
            accounting.maximum_relative_charge_residual,
            abs(change - integral) / scale,
        )
    end
    accounting.previous_power = final_power
    accounting.previous_linear_companion = final_linear
    copyto!(accounting.previous_flux_wb, final_flux)
    copyto!(accounting.previous_inductor_voltage_v, final_voltage)
    copyto!(accounting.previous_charge_c, final_charge)
    copyto!(accounting.previous_capacitor_current_a, final_current)
    return nothing
end

function _command_series_valves!(runtime, start_time_s, endpoint, endpoint_index::Int)
    study = runtime.study
    omega = 2pi * study.source_frequency_hz
    pulse_width = max(
        study.specification.timing.minimum_pulse_s,
        study.specification.timing.fixed_step_s,
    )
    calendar = (
        origin_s=study.start_time_s,
        fixed_step_s=study.specification.timing.fixed_step_s,
        endpoint_index,
        frequency_hz=study.source_frequency_hz,
        pulse_steps=_periodic_thyristor_pulse_steps(
            study.specification.timing.fixed_step_s, endpoint_index, pulse_width,
        ),
    )
    firing_angle = runtime.bypassed ? 0.0 : study.tcsc.firing_angle_rad
    enabled = !runtime.blocked
    changed = false
    for phase in 1:3
        changed |= _schedule_periodic_thyristor_gate!(
            runtime.valves[2phase - 1],
            enabled,
            start_time_s,
            endpoint,
            omega,
            phase,
            firing_angle,
            pulse_width,
            calendar,
        )
        changed |= _schedule_periodic_thyristor_gate!(
            runtime.valves[2phase],
            enabled,
            start_time_s,
            endpoint,
            omega,
            phase,
            firing_angle + pi,
            pulse_width,
            calendar,
        )
    end
    return changed
end

function _synchronize_series_conduction!(runtime, time_s)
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
                Nonlinear.apply_power_semiconductor_forward_extinction!(
                    valve,
                    time_s,
                )
            end
        elseif valve.gate_driver.applied_on && forward_biased
            Nonlinear.apply_power_semiconductor_forward_turn_on!(valve, time_s)
        end
        changed |= previous != valve.closed
    end
    return changed
end

function _apply_series_commands!(runtime, endpoint)
    changed = false
    for command in FACTSLCCSystems.facts_lcc_commands_at_boundary(
        runtime.study.specification,
        endpoint,
    )
        if command.kind === FACTSLCCSystems.FACTSLCCBlock
            runtime.blocked = true
        elseif command.kind === FACTSLCCSystems.FACTSLCCDeblock
            runtime.blocked = false
        elseif command.kind === FACTSLCCSystems.FACTSLCCBypass
            runtime.bypassed = command.value > 0.0
        else
            throw(ArgumentError("unsupported TCSC event command"))
        end
        changed = true
        push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
            endpoint,
            Symbol(string(command.kind)),
            :tcsc,
            true;
            message="accepted typed TCSC event",
        ))
    end
    return changed
end

function _record_series_topology_events!(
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
            Symbol("tcsc_thyristor_", index),
            true;
            message="accepted TCSC firing or physical current-zero extinction",
        ))
        previous_state[index] = valve.closed
    end
    return events_target
end

function _record_series_sample!(recorder, runtime, index, energy_residual_w)
    linear = nonlinear_linear_system(runtime.network)
    sending = [linear.v[node] for node in runtime.sending_nodes]
    receiving = [linear.v[node] for node in runtime.receiving_nodes]
    source_current = _series_source_currents(runtime)
    line_current = _series_line_currents(runtime)
    capacitor_current = _series_capacitor_currents(runtime)
    reactor_current = _series_reactor_currents(runtime)
    capacitor_voltage = sending .- receiving
    recorder.time_s[index] = runtime.time_s
    recorder.sending_voltage_v[:, index] .= sending
    recorder.receiving_voltage_v[:, index] .= receiving
    recorder.source_current_a[:, index] .= source_current
    recorder.line_current_a[:, index] .= line_current
    recorder.capacitor_current_a[:, index] .= capacitor_current
    recorder.reactor_current_a[:, index] .= reactor_current
    recorder.capacitor_voltage_v[:, index] .= capacitor_voltage
    for (valve_index, valve) in enumerate(runtime.valves)
        recorder.requested_firing_state[valve_index, index] =
            valve.gate_driver.commanded_on
        recorder.applied_firing_state[valve_index, index] =
            valve.gate_driver.applied_on
        recorder.conducting_state[valve_index, index] = valve.closed
    end
    recorder.series_active_power_w[index] = dot(capacitor_voltage, line_current)
    recorder.series_reactive_power_var[index] =
        _shunt_reactive_power(capacitor_voltage, line_current)
    recorder.stored_energy_j[index] = _series_stored_energy(runtime)
    recorder.kcl_residual_a[index] = runtime.last_kcl_residual_a
    recorder.energy_residual_w[index] = energy_residual_w
    recorder.write_index = index
    return recorder
end

function prepare_switching_detailed_series_compensator(
    study::FACTSLCCSystems.SwitchingDetailedSeriesCompensatorStudy,
)
    runtime = _seed_series_compensator(study)
    sample_count = round(Int, (study.stop_time_s - study.start_time_s) /
        study.specification.timing.fixed_step_s) + 1
    integrator = SeriesCompensatorIntegrator(
        runtime,
        TimestepTransaction(runtime),
        SeriesCompensatorRecorder(sample_count),
        0,
        false,
        false,
        nothing,
        nothing,
    )
    _record_series_sample!(integrator.recorder, runtime, 1, 0.0)
    return integrator
end

function _advance_switching_detailed_series_compensator!(integrator)
    integrator.failed && throw(ArgumentError(
        "TCSC integrator is terminally failed: $(integrator.last_failure)",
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
    previous_energy = _series_stored_energy(runtime)
    previous_semiconductor_energy = _series_semiconductor_dissipated_energy(runtime)
    previous_device_residual = _series_device_companion_residual(runtime)
    previous_state = BitVector(getfield.(runtime.valves, :closed))
    begin_timestep_transaction!(integrator.transaction)
    try
        accounting = SeriesCompensatorBalanceAccounting(runtime)
        step_events = FACTSLCCSystems.FACTSLCCEventRecord[]
        command_changed = _apply_series_commands!(runtime, endpoint)
        gate_changed = _command_series_valves!(runtime, start_time, endpoint, next_step)
        conduction_changed = _synchronize_series_conduction!(runtime, start_time)
        _record_series_topology_events!(step_events, runtime, previous_state, start_time)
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
                _observe_series_compensator_substep!(
                    accounting,
                    runtime,
                    system,
                    time_s,
                    substep_s,
                    companion_method,
                    substep_index,
                ),
            accepted_event_observer=(_system, event_time_s, _events) ->
                _record_series_topology_events!(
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
        _record_series_topology_events!(step_events, runtime, previous_state, endpoint)
        append!(runtime.events, step_events)
        semiconductor_increment = _series_semiconductor_dissipated_energy(runtime) -
            previous_semiconductor_energy
        dissipated_increment = accounting.resistive_dissipated_energy_j +
            semiconductor_increment
        stored_energy = _series_stored_energy(runtime)
        device_residual_increment = _series_device_companion_residual(runtime) -
            previous_device_residual
        energy_residual = (accounting.source_energy_j - dissipated_increment -
            (stored_energy - previous_energy) -
            accounting.linear_companion_energy_residual_j -
            device_residual_increment) / step
        runtime.source_energy_j += accounting.source_energy_j
        runtime.dissipated_energy_j += dissipated_increment
        runtime.linear_companion_energy_residual_j +=
            accounting.linear_companion_energy_residual_j
        runtime.maximum_relative_charge_residual = max(
            runtime.maximum_relative_charge_residual,
            accounting.maximum_relative_charge_residual,
        )
        runtime.maximum_relative_flux_residual = max(
            runtime.maximum_relative_flux_residual,
            accounting.maximum_relative_flux_residual,
        )
        commit_timestep_transaction!(integrator.transaction)
        integrator.accepted_step_index = next_step
        integrator.completed = next_step == final_step
        _record_series_sample!(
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

function advance_switching_detailed_series_compensator!(
    integrator::SeriesCompensatorIntegrator,
    accepted_step_count::Integer=1,
)
    count = Int(accepted_step_count)
    count >= 0 || throw(ArgumentError(
        "TCSC accepted-step count must be nonnegative",
    ))
    final_step = length(integrator.recorder.time_s) - 1
    count <= final_step - integrator.accepted_step_index || throw(ArgumentError(
        "TCSC advancement exceeds its configured horizon",
    ))
    for _ in 1:count
        _advance_switching_detailed_series_compensator!(integrator) ||
            throw(ArgumentError(
                "TCSC stopped before the requested accepted-step boundary",
            ))
    end
    return integrator
end

function _switching_detailed_series_compensator_result(integrator)
    runtime = integrator.runtime
    study = runtime.study
    recorder = integrator.recorder
    linear = nonlinear_linear_system(runtime.network)
    sending = [linear.v[node] for node in runtime.sending_nodes]
    receiving = [linear.v[node] for node in runtime.receiving_nodes]
    source_current = _series_source_currents(runtime)
    line_current = _series_line_currents(runtime)
    capacitor_voltage = sending .- receiving
    stored_energy = _series_stored_energy(runtime)
    signature = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(runtime.time_s),
        join(repr.(sending), ','),
        join(repr.(receiving), ','),
        join(repr.(line_current), ','),
        join(Int.(getfield.(runtime.valves, :closed)), ','),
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
        study.tcsc.capacitance_f .* capacitor_voltage,
        vcat(
            study.load_inductance_h .* line_current,
            study.tcsc.reactor_inductance_h .* _series_reactor_currents(runtime),
        ),
        [state.thermal_stored_energy_j
            for state in Nonlinear.power_semiconductor_extended_state.(runtime.valves)],
        Float64[],
        fill(study.tcsc.firing_angle_rad, 3),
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
        _series_device_companion_residual(runtime)
    energy_scale = max(abs(runtime.source_energy_j),
        abs(runtime.dissipated_energy_j), abs(stored_change), eps(Float64))
    recorded = 1:recorder.write_index
    harmonic_metrics = FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
        recorder.time_s[recorded],
        recorder.line_current_a[:, recorded],
        study.source_frequency_hz;
        prefix=:line_current,
    )
    merge!(
        harmonic_metrics,
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.capacitor_voltage_v[:, recorded],
            study.source_frequency_hz;
            prefix=:series_capacitor_voltage,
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
        relative_charge_residual=runtime.maximum_relative_charge_residual,
        relative_flux_residual=runtime.maximum_relative_flux_residual,
        relative_energy_residual=abs(integrated_residual) / energy_scale,
        harmonic_metrics=harmonic_metrics,
    )
    return FACTSLCCSystems.SwitchingDetailedSeriesCompensatorTrace(
        recorder.time_s,
        recorder.sending_voltage_v,
        recorder.receiving_voltage_v,
        recorder.source_current_a,
        recorder.line_current_a,
        recorder.capacitor_current_a,
        recorder.reactor_current_a,
        recorder.capacitor_voltage_v,
        recorder.requested_firing_state,
        recorder.applied_firing_state,
        recorder.conducting_state,
        recorder.series_active_power_w,
        recorder.series_reactive_power_var,
        recorder.stored_energy_j,
        recorder.kcl_residual_a,
        recorder.energy_residual_w,
        result,
    )
end

function execute_switching_detailed_series_compensator!(
    integrator::SeriesCompensatorIntegrator,
)
    while _advance_switching_detailed_series_compensator!(integrator)
    end
    return _switching_detailed_series_compensator_result(integrator)
end
