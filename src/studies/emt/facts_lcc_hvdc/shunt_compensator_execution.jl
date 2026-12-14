mutable struct ShuntCompensatorRuntime{S,N,V,R,C}
    study::S
    network::N
    valves::V
    tcr_branches::R
    tsc_branches::C
    bus_nodes::NTuple{3,Int}
    tcr_internal_nodes::NTuple{3,Int}
    tsc_internal_nodes::NTuple{3,Int}
    time_s::Float64
    source_energy_j::Float64
    dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    last_kcl_residual_a::Float64
    maximum_relative_flux_residual::Float64
    tcr_blocked::Bool
    tsc_blocked::Bool
    tsc_connected::Bool
    post_event_damping_pending::Bool
    events::Vector{FACTSLCCSystems.FACTSLCCEventRecord}
end

mutable struct ShuntCompensatorBalanceAccounting{P,L}
    previous_power::P
    previous_linear_companion::L
    previous_flux_wb::Vector{Float64}
    previous_inductor_voltage_v::Vector{Float64}
    source_energy_j::Float64
    resistive_dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    maximum_relative_flux_residual::Float64
end

mutable struct ShuntCompensatorRecorder
    time_s::Vector{Float64}
    bus_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    tcr_current_a::Matrix{Float64}
    tsc_current_a::Matrix{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    reactive_power_var::Vector{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    junction_temperature_k::Matrix{Float64}
    write_index::Int
end

mutable struct ShuntCompensatorIntegrator{R,T}
    runtime::R
    transaction::T
    recorder::ShuntCompensatorRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{
        Nothing,
        FACTSLCCSystems.FACTSLCCInitializationReport,
    }
end

function _shunt_source_voltage(study, phase::Int, time_s::Real)
    1 <= phase <= 3 || throw(BoundsError())
    angle = 2pi * study.source_frequency_hz * Float64(time_s) -
        2pi * (phase - 1) / 3
    return study.source_phase_peak_voltage_v * sin(angle)
end

_shunt_source_values(study, time_s) =
    [_shunt_source_voltage(study, phase, time_s) for phase in 1:3]

function _shunt_thyristor(study, from_node::Int, to_node::Int, initially_closed::Bool)
    parameters = study.detailed_semiconductor
    snubber = Nonlinear.SeriesRCSnubber(
        parameters.snubber_resistance_ohm,
        parameters.snubber_capacitance_f,
    )
    extended_fidelity = Nonlinear.PowerSemiconductorExtendedFidelity(
        junction_charge=Nonlinear.NonlinearJunctionChargeFidelity(
            parameters.controlled_junction_capacitance_f,
            parameters.junction_potential_v,
            parameters.junction_grading_exponent;
            voltage_domain_v=(-parameters.junction_voltage_limit_v,
                parameters.junction_voltage_limit_v),
            provenance=parameters.provenance,
        ),
        switching_energy=_detailed_chopper_switching_energy_table(
            parameters;
            controlled=true,
        ),
        thermal=_detailed_chopper_thermal_fidelity(parameters),
        provenance=parameters.provenance,
    )
    valve = Nonlinear.ThyristorValveSwitch(
        from_node,
        to_node;
        gate_driver=Nonlinear.PowerSemiconductorGateDriver(
            minimum_pulse_width_s=study.specification.timing.minimum_pulse_s,
            initially_on=initially_closed,
        ),
        holding_current=parameters.turn_off_tail_cutoff_current_a,
        on_conductance=parameters.controlled_on_conductance_s,
        off_conductance=parameters.controlled_off_conductance_s,
        forward_voltage_drop_v=parameters.controlled_forward_voltage_v,
        snubber,
        extended_fidelity,
        initially_closed,
    )
    Nonlinear.power_semiconductor_event_localization!(valve)
    return valve
end

function _seed_shunt_compensator(
    study::FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy,
)
    family = study.specification.selection.family
    has_tcr = family in (
        FACTSLCCSystems.ThyristorControlledReactorSystem,
        FACTSLCCSystems.StaticVarCompensatorSystem,
    )
    has_tsc = family in (
        FACTSLCCSystems.ThyristorSwitchedCapacitorSystem,
        FACTSLCCSystems.StaticVarCompensatorSystem,
    )
    bus_nodes = (1, 2, 3)
    next_node = 4
    tcr_internal_nodes = has_tcr ? (next_node, next_node + 1, next_node + 2) : (0, 0, 0)
    next_node += has_tcr ? 3 : 0
    tsc_internal_nodes = has_tsc ? (next_node, next_node + 1, next_node + 2) : (0, 0, 0)
    next_node += has_tsc ? 3 : 0
    valve_values = Nonlinear.ThyristorValveSwitch[]
    if has_tcr
        for phase in 1:3
            bus = bus_nodes[phase]
            internal = tcr_internal_nodes[phase]
            push!(valve_values, _shunt_thyristor(
                study,
                bus,
                internal,
                study.initial_state.tcr_conducting[2phase - 1],
            ))
            push!(valve_values, _shunt_thyristor(
                study,
                internal,
                bus,
                study.initial_state.tcr_conducting[2phase],
            ))
        end
    end
    if has_tsc
        for phase in 1:3
            bus = bus_nodes[phase]
            internal = tsc_internal_nodes[phase]
            push!(valve_values, _shunt_thyristor(
                study,
                bus,
                internal,
                study.initial_state.tsc_conducting[2phase - 1],
            ))
            push!(valve_values, _shunt_thyristor(
                study,
                internal,
                bus,
                study.initial_state.tsc_conducting[2phase],
            ))
        end
    end
    valves = Tuple(valve_values)
    sources = [Branches.TwoTerminalTheveninSource(
        bus_nodes[phase],
        0,
        inv(study.source_resistance_ohm),
        time_s -> _shunt_source_voltage(study, phase, time_s),
    ) for phase in 1:3]
    tcr_branches = has_tcr ? ntuple(3) do phase
        current = study.initial_state.tcr_current_a[phase]
        Branches.SeriesRLBranch(
            tcr_internal_nodes[phase],
            0,
            study.tcr.resistance_ohm,
            study.tcr.inductance_h,
            current,
            study.tcr.resistance_ohm * current,
            current,
        )
    end : ()
    tsc_branches = has_tsc ? ntuple(3) do phase
        current = study.initial_state.tsc_current_a[phase]
        capacitor_voltage = study.initial_state.tsc_capacitor_voltage_v[phase]
        Branches.SeriesRLCBranch(
            tsc_internal_nodes[phase],
            0,
            study.tsc.resistance_ohm,
            study.tsc.damping_inductance_h,
            study.tsc.capacitance_f,
            current,
            0.0,
            capacitor_voltage,
            study.tsc.resistance_ohm * current + capacitor_voltage,
            current,
        )
    end : ()
    elements = Any[sources..., tcr_branches..., tsc_branches...]
    node_count = next_node - 1
    linear_network = Nodal.NodalSystem(node_count, elements)
    initial_source = _shunt_source_values(study, study.start_time_s)
    for phase in 1:3
        linear_network.v[bus_nodes[phase]] = initial_source[phase]
        has_tcr && (linear_network.v[tcr_internal_nodes[phase]] =
            study.initial_state.tcr_current_a[phase] == 0.0 ? 0.0 : initial_source[phase])
        has_tsc && (linear_network.v[tsc_internal_nodes[phase]] =
            study.initial_state.tsc_capacitor_voltage_v[phase])
    end
    for valve in valves
        Nonlinear.initialize_power_semiconductor_junction_state!(
            valve,
            Branches.branch_voltage(linear_network.v, valve.a, valve.b),
        )
    end
    branch_impedances = Float64[study.source_resistance_ohm]
    has_tcr && push!(
        branch_impedances,
        2pi * study.source_frequency_hz * study.tcr.inductance_h,
    )
    has_tsc && push!(
        branch_impedances,
        inv(2pi * study.source_frequency_hz * study.tsc.capacitance_f),
    )
    nominal_current = max(
        study.source_phase_peak_voltage_v / maximum(branch_impedances),
        1.0,
    )
    network = NonlinearNodalSystem(
        linear_network,
        valves;
        scales=NonlinearNetworkScales(
            node_count,
            0;
            nominal_voltage_v=study.source_phase_peak_voltage_v,
            nominal_current_a=nominal_current,
        ),
    )
    return ShuntCompensatorRuntime(
        study,
        network,
        valves,
        tcr_branches,
        tsc_branches,
        bus_nodes,
        tcr_internal_nodes,
        tsc_internal_nodes,
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        false,
        false,
        has_tsc,
        false,
        FACTSLCCSystems.FACTSLCCEventRecord[],
    )
end

function ShuntCompensatorRecorder(valve_count::Int, sample_count::Int)
    valve_count in (6, 12) || throw(ArgumentError(
        "shunt-compensator recorder requires six or twelve valves",
    ))
    sample_count > 1 || throw(ArgumentError(
        "shunt-compensator recorder requires at least two samples",
    ))
    return ShuntCompensatorRecorder(
        zeros(Float64, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        zeros(Float64, 3, sample_count),
        falses(valve_count, sample_count),
        falses(valve_count, sample_count),
        falses(valve_count, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, sample_count),
        zeros(Float64, valve_count, sample_count),
        0,
    )
end

function _shunt_source_currents(runtime, time_s=runtime.time_s)
    network = nonlinear_linear_system(runtime.network)
    source_values = _shunt_source_values(runtime.study, time_s)
    return [(source_values[phase] - network.v[runtime.bus_nodes[phase]]) /
        runtime.study.source_resistance_ohm for phase in 1:3]
end

function _shunt_branch_currents(runtime)
    tcr = isempty(runtime.tcr_branches) ? zeros(Float64, 3) :
        [branch.i_last for branch in runtime.tcr_branches]
    tsc = isempty(runtime.tsc_branches) ? zeros(Float64, 3) :
        [branch.i_last for branch in runtime.tsc_branches]
    return tcr, tsc
end

function _shunt_semiconductor_dissipated_energy(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.semiconductor_dissipated_energy_j + valve.snubber.dissipated_energy_j
    end
end

function _shunt_semiconductor_loss(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.last_semiconductor_loss_w + valve.snubber.last_resistor_loss_w
    end
end

function _shunt_stored_energy(runtime)
    energy = sum(runtime.tcr_branches; init=0.0) do branch
        0.5 * branch.l * branch.i_last^2
    end
    energy += sum(runtime.tsc_branches; init=0.0) do branch
        0.5 * branch.l * branch.i_last^2 +
            0.5 * branch.c * branch.capacitor_voltage_prev^2
    end
    return energy + sum(runtime.valves; init=0.0) do valve
        terminal = Nonlinear.power_semiconductor_terminal_state(valve)
        extended = Nonlinear.power_semiconductor_extended_state(valve)
        terminal.snubber_capacitor_energy_j + extended.junction_stored_energy_j
    end
end

function _shunt_inductor_state(runtime)
    flux_wb = Float64[]
    inductor_voltage_v = Float64[]
    for branch in runtime.tcr_branches
        push!(flux_wb, branch.l * branch.i_last)
        push!(inductor_voltage_v, branch.v_prev - branch.r * branch.i_last)
    end
    for branch in runtime.tsc_branches
        push!(flux_wb, branch.l * branch.i_last)
        push!(inductor_voltage_v, branch.inductor_voltage_prev)
    end
    return flux_wb, inductor_voltage_v
end

function _shunt_linear_companion(runtime)
    network = nonlinear_linear_system(runtime.network)
    terminal_power_w = 0.0
    dissipated_power_w = 0.0
    stored_energy_j = 0.0
    for branch in runtime.tcr_branches
        voltage = Branches.branch_voltage(network.v, branch.a, branch.b)
        current = branch.i_last
        terminal_power_w += voltage * current
        dissipated_power_w += branch.r * current^2
        stored_energy_j += 0.5 * branch.l * current^2
    end
    for branch in runtime.tsc_branches
        voltage = Branches.branch_voltage(network.v, branch.a, branch.b)
        current = branch.i_last
        terminal_power_w += voltage * current
        dissipated_power_w += branch.r * current^2
        stored_energy_j += 0.5 * branch.l * current^2 +
            0.5 * branch.c * branch.capacitor_voltage_prev^2
    end
    return (
        terminal_power_w=terminal_power_w,
        dissipated_power_w=dissipated_power_w,
        stored_energy_j=stored_energy_j,
    )
end

function _shunt_device_companion_residual(runtime)
    return sum(runtime.valves; init=0.0) do valve
        Nonlinear._power_semiconductor_companion_energy_residual_j(valve)
    end
end

function ShuntCompensatorBalanceAccounting(runtime)
    flux_wb, inductor_voltage_v = _shunt_inductor_state(runtime)
    return ShuntCompensatorBalanceAccounting(
        _shunt_power(runtime),
        _shunt_linear_companion(runtime),
        flux_wb,
        inductor_voltage_v,
        0.0,
        0.0,
        0.0,
        0.0,
    )
end

function _observe_shunt_compensator_substep!(
    accounting::ShuntCompensatorBalanceAccounting,
    runtime,
    _system,
    time_s,
    step_s,
    companion_method,
    _substep_index,
)
    final_power = _shunt_power(runtime, time_s)
    final_linear = _shunt_linear_companion(runtime)
    final_flux_wb, final_inductor_voltage_v = _shunt_inductor_state(runtime)
    weight = companion_method === Branches.TrapezoidalCompanion ? 0.5 :
        companion_method === Branches.BackwardEulerCompanion ? 1.0 :
        throw(ArgumentError("shunt compensator received an unknown companion method"))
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
    for index in eachindex(final_flux_wb)
        flux_change = final_flux_wb[index] - accounting.previous_flux_wb[index]
        integrated_voltage = step_s * blend(
            accounting.previous_inductor_voltage_v[index],
            final_inductor_voltage_v[index],
        )
        scale = max(
            abs(final_flux_wb[index]),
            abs(accounting.previous_flux_wb[index]),
            abs(integrated_voltage),
            eps(Float64),
        )
        accounting.maximum_relative_flux_residual = max(
            accounting.maximum_relative_flux_residual,
            abs(flux_change - integrated_voltage) / scale,
        )
    end
    accounting.previous_power = final_power
    accounting.previous_linear_companion = final_linear
    copyto!(accounting.previous_flux_wb, final_flux_wb)
    copyto!(accounting.previous_inductor_voltage_v, final_inductor_voltage_v)
    return nothing
end

function _shunt_power(runtime, time_s=runtime.time_s)
    source_voltage = _shunt_source_values(runtime.study, time_s)
    source_current = _shunt_source_currents(runtime, time_s)
    tcr_current, tsc_current = _shunt_branch_currents(runtime)
    source_loss = runtime.study.source_resistance_ohm * sum(abs2, source_current)
    branch_loss = isempty(runtime.tcr_branches) ? 0.0 :
        runtime.study.tcr.resistance_ohm * sum(abs2, tcr_current)
    branch_loss += isempty(runtime.tsc_branches) ? 0.0 :
        runtime.study.tsc.resistance_ohm * sum(abs2, tsc_current)
    return (
        source_w=dot(source_voltage, source_current),
        source_loss_w=source_loss,
        branch_loss_w=branch_loss,
        semiconductor_loss_w=_shunt_semiconductor_loss(runtime),
    )
end

function _shunt_reactive_power(bus_voltage, shunt_current)
    scale = sqrt(2.0 / 3.0)
    alpha_voltage = scale * (bus_voltage[1] - 0.5bus_voltage[2] - 0.5bus_voltage[3])
    beta_voltage = scale * (sqrt(3.0) / 2.0) * (bus_voltage[2] - bus_voltage[3])
    alpha_current = scale * (shunt_current[1] - 0.5shunt_current[2] - 0.5shunt_current[3])
    beta_current = scale * (sqrt(3.0) / 2.0) * (shunt_current[2] - shunt_current[3])
    return beta_voltage * alpha_current - alpha_voltage * beta_current
end

function _shunt_pulse_active(angle, target, pulse_angle)
    distance = mod(angle - target, 2pi)
    return distance <= pulse_angle
end

function _periodic_thyristor_pulse_steps(
    fixed_step_s::Float64,
    endpoint_index::Int,
    pulse_width_s::Float64,
)
    pulse_steps = round(pulse_width_s / fixed_step_s)
    1 <= pulse_steps <= endpoint_index && pulse_steps * fixed_step_s == pulse_width_s ||
        return nothing
    return Int(pulse_steps)
end

function _canonical_periodic_thyristor_onset(
    onset_s::Float64,
    target_rad::Float64,
    phase::Int,
    cycle::Int,
    calendar,
    index::Int,
)
    time_s = calendar.origin_s + index * calendar.fixed_step_s
    onset_s == prevfloat(time_s) || return onset_s
    turns = calendar.origin_s * calendar.frequency_hz +
        index * (calendar.fixed_step_s * calendar.frequency_hz)
    declared_target = 2pi * (turns - cycle - (phase - 1) / 3)
    return target_rad == declared_target ? time_s : onset_s
end

function _schedule_periodic_thyristor_gate!(
    valve,
    enabled::Bool,
    start_time_s::Float64,
    endpoint_s::Float64,
    omega::Float64,
    phase::Int,
    target_rad::Float64,
    pulse_width_s::Float64,
    calendar,
)
    if !enabled
        return Nonlinear.request_power_semiconductor_gate!(valve, false, start_time_s)
    end
    tol = 64.0 * eps(max(1.0, abs(endpoint_s)))
    phase_offset = 2pi * (phase - 1) / 3
    base_angle = target_rad + phase_offset
    k = floor(Int, (omega * endpoint_s - base_angle) / (2pi) + 1.0e-12)
    t_on = (base_angle + 2pi * k) / omega
    t_on = _canonical_periodic_thyristor_onset(
        t_on, target_rad, phase, k, calendar, calendar.endpoint_index,
    )
    t_off = t_on + pulse_width_s
    if calendar.pulse_steps !== nothing
        start_index = calendar.endpoint_index - calendar.pulse_steps
        t_on = _canonical_periodic_thyristor_onset(
            t_on, target_rad, phase, k, calendar, start_index,
        )
        calendar_start = calendar.origin_s + start_index * calendar.fixed_step_s
        # A registered onset plus an integral declared pulse width ends on this grid.
        t_off = t_on == calendar_start ? endpoint_s : t_on + pulse_width_s
    end
    if t_on > start_time_s + tol && t_on <= endpoint_s + tol
        edge_s = min(t_on, endpoint_s)
        return Nonlinear.request_power_semiconductor_gate!(
            valve,
            true,
            start_time_s;
            earliest_transition_time_s=edge_s,
        )
    elseif t_on <= start_time_s + tol && t_off > endpoint_s + tol
        return Nonlinear.request_power_semiconductor_gate!(valve, true, start_time_s)
    elseif t_on <= start_time_s + tol && t_off > start_time_s + tol && t_off <= endpoint_s + tol
        changed = Nonlinear.request_power_semiconductor_gate!(valve, true, start_time_s)
        edge_s = min(t_off, endpoint_s)
        changed |= Nonlinear.request_power_semiconductor_gate!(
            valve,
            false,
            start_time_s;
            earliest_transition_time_s=edge_s,
        )
        return changed
    else
        return Nonlinear.request_power_semiconductor_gate!(valve, false, start_time_s)
    end
end

function _command_shunt_valves!(runtime, start_time_s, endpoint, endpoint_index::Int)
    study = runtime.study
    frequency = study.source_frequency_hz
    omega = 2pi * frequency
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
    index = 1
    transitioned = false
    if !isempty(runtime.tcr_branches)
        firing_angle = study.tcr.firing_angle_rad
        enabled = !runtime.tcr_blocked
        for phase in 1:3
            transitioned |= _schedule_periodic_thyristor_gate!(
                runtime.valves[index],
                enabled,
                start_time_s,
                endpoint,
                omega,
                phase,
                firing_angle,
                pulse_width,
                calendar,
            )
            transitioned |= _schedule_periodic_thyristor_gate!(
                runtime.valves[index + 1],
                enabled,
                start_time_s,
                endpoint,
                omega,
                phase,
                firing_angle + pi,
                pulse_width,
                calendar,
            )
            index += 2
        end
    end
    if !isempty(runtime.tsc_branches)
        connection_angle = study.tsc.connection_angle_rad
        enabled = runtime.tsc_connected && !runtime.tsc_blocked
        for phase in 1:3
            transitioned |= _schedule_periodic_thyristor_gate!(
                runtime.valves[index],
                enabled,
                start_time_s,
                endpoint,
                omega,
                phase,
                connection_angle,
                pulse_width,
                calendar,
            )
            transitioned |= _schedule_periodic_thyristor_gate!(
                runtime.valves[index + 1],
                enabled,
                start_time_s,
                endpoint,
                omega,
                phase,
                connection_angle + pi,
                pulse_width,
                calendar,
            )
            index += 2
        end
    end
    return transitioned
end

function _synchronize_shunt_conduction!(runtime, time_s)
    network = nonlinear_linear_system(runtime.network)
    changed = false
    for valve in runtime.valves
        previous = valve.closed
        terminal_voltage = Branches.branch_voltage(
            network.v,
            valve.a,
            valve.b,
        )
        forward_biased = terminal_voltage >=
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
            Nonlinear.apply_power_semiconductor_forward_turn_on!(
                valve,
                time_s,
            )
        end
        changed |= previous != valve.closed
    end
    return changed
end

function _apply_shunt_commands!(runtime, endpoint)
    changed = false
    for command in FACTSLCCSystems.facts_lcc_commands_at_boundary(
        runtime.study.specification,
        endpoint,
    )
        if command.kind === FACTSLCCSystems.FACTSLCCBlock
            command.target in (:tcr, :svc) && (runtime.tcr_blocked = true)
            command.target in (:tsc, :svc) && (runtime.tsc_blocked = true)
            changed = true
        elseif command.kind === FACTSLCCSystems.FACTSLCCDeblock
            command.target in (:tcr, :svc) && (runtime.tcr_blocked = false)
            command.target in (:tsc, :svc) && (runtime.tsc_blocked = false)
            changed = true
        elseif command.kind === FACTSLCCSystems.FACTSLCCBranchConnection
            command.target === :tsc || throw(ArgumentError(
                "shunt branch-connection events target only the TSC branch",
            ))
            runtime.tsc_connected = command.value > 0.0
            changed = true
        elseif command.kind === FACTSLCCSystems.FACTSLCCReferenceStep
            throw(ArgumentError(
                "closed-loop reference mutation is not yet admitted by this shunt execution slice",
            ))
        end
        push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
            endpoint,
            Symbol(string(command.kind)),
            command.target,
            true;
            message="accepted typed shunt-compensator event",
        ))
    end
    return changed
end

function _record_shunt_topology_events!(
    events_target::Vector{FACTSLCCSystems.FACTSLCCEventRecord},
    runtime,
    previous_state::BitVector,
    event_time_s::Float64,
)
    for (index, valve) in enumerate(runtime.valves)
        previous_state[index] == valve.closed && continue
        branch = index <= 6 && !isempty(runtime.tcr_branches) ? :tcr : :tsc
        push!(events_target, FACTSLCCSystems.FACTSLCCEventRecord(
            event_time_s,
            valve.closed ? :forward_turn_on : :forward_extinction,
            Symbol(String(branch), "_thyristor_", index),
            true;
            message="accepted forward-bias firing or physical current-zero extinction",
        ))
        previous_state[index] = valve.closed
    end
    return events_target
end

function _record_shunt_sample!(recorder, runtime, index, energy_residual_w)
    network = nonlinear_linear_system(runtime.network)
    bus_voltage = [network.v[node] for node in runtime.bus_nodes]
    source_current = _shunt_source_currents(runtime)
    tcr_current, tsc_current = _shunt_branch_currents(runtime)
    recorder.time_s[index] = runtime.time_s
    recorder.bus_voltage_v[:, index] .= bus_voltage
    recorder.source_current_a[:, index] .= source_current
    recorder.tcr_current_a[:, index] .= tcr_current
    recorder.tsc_current_a[:, index] .= tsc_current
    for (valve_index, valve) in enumerate(runtime.valves)
        recorder.requested_firing_state[valve_index, index] =
            valve.gate_driver.commanded_on
        recorder.applied_firing_state[valve_index, index] =
            valve.gate_driver.applied_on
        recorder.conducting_state[valve_index, index] = valve.closed
        recorder.junction_temperature_k[valve_index, index] =
            Nonlinear.power_semiconductor_extended_state(valve).junction_temperature_k
    end
    recorder.reactive_power_var[index] =
        _shunt_reactive_power(bus_voltage, tcr_current .+ tsc_current)
    recorder.stored_energy_j[index] = _shunt_stored_energy(runtime)
    recorder.semiconductor_loss_w[index] = _shunt_semiconductor_loss(runtime)
    recorder.kcl_residual_a[index] = runtime.last_kcl_residual_a
    recorder.energy_residual_w[index] = energy_residual_w
    recorder.write_index = index
    return recorder
end

function prepare_switching_detailed_shunt_compensator(
    study::FACTSLCCSystems.SwitchingDetailedShuntCompensatorStudy,
)
    runtime = _seed_shunt_compensator(study)
    sample_count = Int(round(
        (study.stop_time_s - study.start_time_s) /
            study.specification.timing.fixed_step_s,
    )) + 1
    integrator = ShuntCompensatorIntegrator(
        runtime,
        TimestepTransaction(runtime),
        ShuntCompensatorRecorder(length(runtime.valves), sample_count),
        0,
        false,
        false,
        nothing,
        nothing,
    )
    _record_shunt_sample!(integrator.recorder, runtime, 1, 0.0)
    return integrator
end

function _advance_switching_detailed_shunt_compensator!(integrator)
    integrator.failed && throw(ArgumentError(
        "shunt-compensator integrator is terminally failed: $(integrator.last_failure)",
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
    previous_energy = _shunt_stored_energy(runtime)
    previous_semiconductor_energy = _shunt_semiconductor_dissipated_energy(runtime)
    previous_device_residual = _shunt_device_companion_residual(runtime)
    previous_state = BitVector(getfield.(runtime.valves, :closed))
    begin_timestep_transaction!(integrator.transaction)
    try
        accounting = ShuntCompensatorBalanceAccounting(runtime)
        step_events = FACTSLCCSystems.FACTSLCCEventRecord[]
        command_changed = _apply_shunt_commands!(runtime, endpoint)
        gate_changed = _command_shunt_valves!(runtime, start_time, endpoint, next_step)
        conduction_changed = _synchronize_shunt_conduction!(runtime, start_time)
        _record_shunt_topology_events!(step_events, runtime, previous_state, start_time)
        topology_changed = command_changed || gate_changed || conduction_changed ||
            runtime.post_event_damping_pending
        nonlinear_result = advance_nonlinear_step!(
            runtime.network,
            endpoint,
            step;
            require_event_root_value=true,
            directed_conduction_events=true,
            discontinuity_treatment=topology_changed ?
                :two_backward_euler_half_steps : :none,
            discontinuity_reason=topology_changed ?
                :topology_change : :none,
            accepted_substep_observer=(system, time_s, substep_s,
                companion_method, substep_index) ->
                _observe_shunt_compensator_substep!(
                    accounting,
                    runtime,
                    system,
                    time_s,
                    substep_s,
                    companion_method,
                    substep_index,
                ),
            accepted_event_observer=(_system, event_time_s, _events) ->
                _record_shunt_topology_events!(
                    step_events,
                    runtime,
                    previous_state,
                    Float64(event_time_s),
                ),
        )
        nonlinear_result.accepted || throw(something(nonlinear_result.failure))
        runtime.last_kcl_residual_a =
            nonlinear_result.diagnostics.maximum_kcl_residual_a
        runtime.post_event_damping_pending =
            nonlinear_result.diagnostics.discontinuity_reason === :localized_event ||
            nonlinear_result.diagnostics.companion_method === :trapezoidal_boundary_event
        runtime.time_s = endpoint
        _record_shunt_topology_events!(step_events, runtime, previous_state, endpoint)
        append!(runtime.events, step_events)
        source_increment = accounting.source_energy_j
        resistive_increment = accounting.resistive_dissipated_energy_j
        semiconductor_increment =
            _shunt_semiconductor_dissipated_energy(runtime) -
            previous_semiconductor_energy
        dissipated_increment = resistive_increment + semiconductor_increment
        stored_energy = _shunt_stored_energy(runtime)
        device_residual_increment = _shunt_device_companion_residual(runtime) -
            previous_device_residual
        energy_residual = (
            source_increment - dissipated_increment -
            (stored_energy - previous_energy) -
            accounting.linear_companion_energy_residual_j -
            device_residual_increment
        ) / step
        runtime.source_energy_j += source_increment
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
        _record_shunt_sample!(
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

function _switching_detailed_shunt_compensator_result(integrator)
    runtime = integrator.runtime
    study = runtime.study
    recorder = integrator.recorder
    network = nonlinear_linear_system(runtime.network)
    bus_voltage = [network.v[node] for node in runtime.bus_nodes]
    source_current = _shunt_source_currents(runtime)
    tcr_current, tsc_current = _shunt_branch_currents(runtime)
    stored_energy = _shunt_stored_energy(runtime)
    signature = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(runtime.time_s),
        join(repr.(bus_voltage), ','),
        join(repr.(tcr_current), ','),
        join(repr.(tsc_current), ','),
        join(Int.(getfield.(runtime.valves, :closed)), ','),
        repr(stored_energy),
        string(integrator.accepted_step_index),
        string(length(runtime.events)),
    ), '\n')))
    state = FACTSLCCSystems.FACTSLCCSystemState(
        runtime.time_s,
        bus_voltage,
        source_current,
        BitVector(map(valve -> valve.gate_driver.commanded_on, runtime.valves)),
        BitVector(map(valve -> valve.gate_driver.applied_on, runtime.valves)),
        BitVector(getfield.(runtime.valves, :closed)),
        [branch.c * branch.capacitor_voltage_prev for branch in runtime.tsc_branches],
        vcat(
            [branch.l * branch.i_last for branch in runtime.tcr_branches],
            [branch.l * branch.i_last for branch in runtime.tsc_branches],
        ),
        [state.thermal_stored_energy_j
            for state in Nonlinear.power_semiconductor_extended_state.(runtime.valves)],
        Float64[],
        isempty(runtime.tcr_branches) ? Float64[] : fill(study.tcr.firing_angle_rad, 3),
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
        _shunt_device_companion_residual(runtime)
    scale = max(
        abs(runtime.source_energy_j),
        abs(runtime.dissipated_energy_j),
        abs(stored_change),
        eps(Float64),
    )
    recorded = 1:recorder.write_index
    harmonic_metrics = FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
        recorder.time_s[recorded],
        recorder.bus_voltage_v[:, recorded],
        study.source_frequency_hz;
        prefix=:ac_bus_voltage,
    )
    merge!(
        harmonic_metrics,
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.tcr_current_a[:, recorded] .+
                recorder.tsc_current_a[:, recorded],
            study.source_frequency_hz;
            prefix=:compensator_current,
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
        relative_charge_residual=maximum(recorder.kcl_residual_a) /
            max(maximum(abs, recorder.source_current_a; init=0.0), 1.0),
        relative_flux_residual=runtime.maximum_relative_flux_residual,
        relative_energy_residual=abs(integrated_residual) / scale,
        harmonic_metrics=harmonic_metrics,
    )
    return FACTSLCCSystems.SwitchingDetailedShuntCompensatorTrace(
        recorder.time_s,
        recorder.bus_voltage_v,
        recorder.source_current_a,
        recorder.tcr_current_a,
        recorder.tsc_current_a,
        recorder.requested_firing_state,
        recorder.applied_firing_state,
        recorder.conducting_state,
        recorder.reactive_power_var,
        recorder.stored_energy_j,
        recorder.semiconductor_loss_w,
        recorder.kcl_residual_a,
        recorder.energy_residual_w,
        recorder.junction_temperature_k,
        result,
    )
end

function advance_switching_detailed_shunt_compensator!(
    integrator::ShuntCompensatorIntegrator,
    accepted_step_count::Integer=1,
)
    count = Int(accepted_step_count)
    count >= 0 || throw(ArgumentError(
        "shunt-compensator accepted-step count must be nonnegative",
    ))
    final_step = length(integrator.recorder.time_s) - 1
    count <= final_step - integrator.accepted_step_index || throw(ArgumentError(
        "shunt-compensator advancement exceeds its configured horizon",
    ))
    for _ in 1:count
        _advance_switching_detailed_shunt_compensator!(integrator) || throw(ArgumentError(
            "shunt-compensator stopped before the requested accepted-step boundary",
        ))
    end
    return integrator
end

function execute_switching_detailed_shunt_compensator!(
    integrator::ShuntCompensatorIntegrator,
)
    while _advance_switching_detailed_shunt_compensator!(integrator)
    end
    return _switching_detailed_shunt_compensator_result(integrator)
end
