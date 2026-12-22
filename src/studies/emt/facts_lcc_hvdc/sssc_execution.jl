mutable struct SSSCRuntime{S,P,R,C,M,H,N,T,L,V,D,F,K,X,G,B,Q,E}
    study::S
    parameters::P
    plant_request::R
    dispatched_request::R
    control_state::C
    held_measurement::M
    held_command::H
    network::N
    bridge_topology::T
    bridge_legs::L
    controlled_valves::V
    freewheel_diodes::D
    dc_link_capacitor::F
    filter_branches::K
    injection_transformer::X
    grid_sources::G
    load_branches::B
    dc_source::Q
    dc_ground_references::E
    dc_positive_node::Int
    dc_negative_node::Int
    pole_nodes::NTuple{3,Int}
    transformer_converter_nodes::NTuple{3,Int}
    sending_nodes::NTuple{3,Int}
    receiving_nodes::NTuple{3,Int}
    protection::ExtendedVSCProtectionState
    boundary_plan::Vector{Tuple{Symbol,Float64,Bool}}
    boundary_occurrences::Vector{ExtendedVSCBoundaryOccurrence}
    next_boundary_index::Int
    next_command_index::Int
    dispatch_count::Int
    measurement_count::Int
    time_s::Float64
    external_energy_j::Float64
    dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    last_kcl_residual_a::Float64
    maximum_relative_charge_residual::Float64
    maximum_relative_flux_residual::Float64
    post_event_damping_pending::Bool
    events::Vector{FACTSLCCSystems.FACTSLCCEventRecord}
end

mutable struct SSSCBalanceAccounting{P,C}
    previous_power::P
    previous_companion::C
    previous_inductor_flux_wb::Vector{Float64}
    previous_inductor_voltage_v::Vector{Float64}
    previous_dc_charge_c::Float64
    previous_dc_current_a::Float64
    external_energy_j::Float64
    resistive_dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    maximum_relative_charge_residual::Float64
    maximum_relative_flux_residual::Float64
end

mutable struct SSSCRecorder
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Matrix{Float64}
    injected_voltage_v::Matrix{Float64}
    converter_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    line_current_a::Matrix{Float64}
    converter_current_a::Matrix{Float64}
    dc_link_voltage_v::Vector{Float64}
    dc_source_current_a::Vector{Float64}
    dc_link_current_a::Vector{Float64}
    dc_link_energy_j::Vector{Float64}
    requested_gate_state::BitMatrix
    applied_gate_state::BitMatrix
    controlled_conducting_state::BitMatrix
    diode_conducting_state::BitMatrix
    line_active_power_w::Vector{Float64}
    line_reactive_power_var::Vector{Float64}
    series_active_power_w::Vector{Float64}
    series_reactive_power_var::Vector{Float64}
    controller_angle_rad::Vector{Float64}
    controller_frequency_hz::Vector{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    write_index::Int
end

mutable struct SSSCIntegrator{R,S,T,C,P}
    runtime::R
    scheduler::S
    transaction::T
    controller_task::C
    pwm_tasks::P
    recorder::SSSCRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{
        Nothing,
        FACTSLCCSystems.FACTSLCCInitializationReport,
    }
end

const _VSC_FACTS_DC_GROUND_BLEED_CONDUCTANCE_S = 1.0e-6

function SSSCRecorder(sample_count::Integer)
    count = Int(sample_count)
    count > 1 || throw(ArgumentError("SSSC recorder requires at least two samples"))
    return SSSCRecorder(
        zeros(count),
        zeros(3, count),
        zeros(3, count),
        zeros(3, count),
        zeros(3, count),
        zeros(3, count),
        zeros(3, count),
        zeros(3, count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        falses(6, count),
        falses(6, count),
        falses(6, count),
        falses(6, count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        zeros(count),
        0,
    )
end

_sssc_linear_system(runtime) = nonlinear_linear_system(runtime.network)
_sssc_devices(runtime) = (runtime.controlled_valves..., runtime.freewheel_diodes...)

function _sssc_source_voltage(study, phase::Int, time_s::Real)
    source = ExtendedVSCGridSource(
        1,
        0,
        phase,
        study.source_resistance_ohm,
        study.vsc_parameters,
    )
    return _extended_vsc_grid_source_voltage(source, Float64(time_s))
end

_sssc_source_values(study, time_s) =
    [_sssc_source_voltage(study, phase, time_s) for phase in 1:3]

function _sssc_source_current(runtime, phase::Int, time_s::Real)
    source = runtime.grid_sources[phase]
    _extended_vsc_grid_source_connected(source, Float64(time_s)) || return 0.0
    sending_voltage = _sssc_linear_system(runtime).v[runtime.sending_nodes[phase]]
    return (_extended_vsc_grid_source_voltage(source, Float64(time_s)) -
        sending_voltage) / runtime.study.source_resistance_ohm
end

function _sssc_dc_source_current(runtime)
    linear = _sssc_linear_system(runtime)
    voltage = linear.v[runtime.dc_positive_node] - linear.v[runtime.dc_negative_node]
    return (runtime.parameters.dc_source_voltage_v - voltage) /
        runtime.parameters.dc_source_resistance_ohm
end

function _extended_vsc_measurement(runtime::SSSCRuntime, time_s)
    linear = _sssc_linear_system(runtime)
    sending_voltage = ntuple(
        phase -> linear.v[runtime.sending_nodes[phase]],
        3,
    )
    converter_voltage = ntuple(
        phase -> linear.v[runtime.transformer_converter_nodes[phase]],
        3,
    )
    converter_current = ntuple(
        phase -> runtime.filter_branches[phase].i_last,
        3,
    )
    line_current = ntuple(
        phase -> runtime.load_branches[phase].i_last,
        3,
    )
    dc_voltage = linear.v[runtime.dc_positive_node] -
        linear.v[runtime.dc_negative_node]
    return SwitchDetailedVSC.ExtendedVSCMeasurement(
        sending_voltage,
        converter_current,
        line_current,
        converter_voltage,
        0.0,
        dc_voltage,
        Float64(time_s),
    )
end

_sssc_transformer_stored_energy(runtime) =
    _phase_shifter_transformer_stored_energy(runtime.injection_transformer)

_sssc_transformer_dissipated_energy(runtime) =
    _phase_shifter_transformer_dissipated_energy(runtime.injection_transformer)

function _sssc_semiconductor_dissipated_energy(runtime)
    return sum(_sssc_devices(runtime); init=0.0) do valve
        valve.semiconductor_dissipated_energy_j + valve.snubber.dissipated_energy_j
    end
end

function _sssc_semiconductor_loss(runtime)
    return sum(_sssc_devices(runtime); init=0.0) do valve
        valve.last_semiconductor_loss_w + valve.snubber.last_resistor_loss_w
    end
end

function _sssc_device_companion_residual(runtime)
    return sum(_sssc_devices(runtime); init=0.0) do valve
        Nonlinear._power_semiconductor_companion_energy_residual_j(valve)
    end
end

_sssc_inductor_branches(runtime) =
    (runtime.filter_branches..., runtime.load_branches...)

function _sssc_stored_energy(runtime)
    linear = _sssc_linear_system(runtime)
    dc_voltage = linear.v[runtime.dc_positive_node] -
        linear.v[runtime.dc_negative_node]
    energy = 0.5 * runtime.parameters.dc_link_capacitance_f * dc_voltage^2
    energy += sum(_sssc_inductor_branches(runtime); init=0.0) do branch
        0.5 * branch.l * branch.i_last^2
    end
    energy += _sssc_transformer_stored_energy(runtime)
    return energy + sum(_sssc_devices(runtime); init=0.0) do valve
        terminal = Nonlinear.power_semiconductor_terminal_state(valve)
        extended = Nonlinear.power_semiconductor_extended_state(valve)
        terminal.snubber_capacitor_energy_j + extended.junction_stored_energy_j
    end
end

function _sssc_power(runtime, time_s=runtime.time_s)
    linear = _sssc_linear_system(runtime)
    source_voltage = _sssc_source_values(runtime.study, time_s)
    source_current = [
        _sssc_source_current(runtime, phase, time_s) for phase in 1:3
    ]
    dc_current = _sssc_dc_source_current(runtime)
    line_current = [branch.i_last for branch in runtime.load_branches]
    filter_current = [branch.i_last for branch in runtime.filter_branches]
    dc_bleed_loss = sum(runtime.dc_ground_references; init=0.0) do branch
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        branch.g * voltage^2
    end
    return (
        external_w=dot(source_voltage, source_current) +
            runtime.parameters.dc_source_voltage_v * dc_current,
        resistive_loss_w=runtime.study.source_resistance_ohm *
            sum(abs2, source_current) +
            runtime.parameters.dc_source_resistance_ohm * dc_current^2 +
            runtime.study.load_resistance_ohm * sum(abs2, line_current) +
            runtime.parameters.filter.converter_resistance_ohm *
                sum(abs2, filter_current) +
            dc_bleed_loss,
        source_current_a=source_current,
        dc_source_current_a=dc_current,
    )
end

function _sssc_companion(runtime)
    linear = _sssc_linear_system(runtime)
    cap = runtime.dc_link_capacitor
    dc_voltage = Branches.branch_voltage(linear.v, cap.a, cap.b)
    linear_terminal_power_w = dc_voltage * cap.i_last
    linear_dissipated_power_w = 0.0
    linear_stored_energy_j = 0.5 * cap.c * dc_voltage^2
    for branch in _sssc_inductor_branches(runtime)
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        current = branch.i_last
        linear_terminal_power_w += voltage * current
        linear_dissipated_power_w += branch.r * current^2
        linear_stored_energy_j += 0.5 * branch.l * current^2
    end
    xfmr = runtime.injection_transformer
    state = xfmr.accepted_state
    transformer_terminal_power_w = dot(state.terminal_voltage_v, state.terminal_current_a)
    transformer_stored_energy_j = _phase_shifter_transformer_stored_energy(xfmr)
    transformer_dissipated_energy_j = _phase_shifter_transformer_dissipated_energy(xfmr)
    return (
        linear_terminal_power_w=linear_terminal_power_w,
        linear_dissipated_power_w=linear_dissipated_power_w,
        linear_stored_energy_j=linear_stored_energy_j,
        transformer_terminal_power_w=transformer_terminal_power_w,
        transformer_stored_energy_j=transformer_stored_energy_j,
        transformer_dissipated_energy_j=transformer_dissipated_energy_j,
    )
end

function _sssc_inductor_state(runtime)
    linear = _sssc_linear_system(runtime)
    branches = _sssc_inductor_branches(runtime)
    flux = Float64[branch.l * branch.i_last for branch in branches]
    voltage = Float64[
        Branches.branch_voltage(linear.v, branch.a, branch.b) -
            branch.r * branch.i_last for branch in branches
    ]
    return flux, voltage
end

function SSSCBalanceAccounting(runtime)
    flux, voltage = _sssc_inductor_state(runtime)
    dc_voltage = Branches.branch_voltage(
        _sssc_linear_system(runtime).v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    return SSSCBalanceAccounting(
        _sssc_power(runtime),
        _sssc_companion(runtime),
        flux,
        voltage,
        runtime.dc_link_capacitor.c * dc_voltage,
        runtime.dc_link_capacitor.i_last,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    )
end

function _observe_sssc_substep!(
    accounting::SSSCBalanceAccounting,
    runtime,
    _system,
    time_s,
    step_s,
    companion_method,
    _substep_index,
)
    final_power = _sssc_power(runtime, time_s)
    final_companion = _sssc_companion(runtime)
    final_flux, final_voltage = _sssc_inductor_state(runtime)
    dc_voltage = Branches.branch_voltage(
        _sssc_linear_system(runtime).v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    final_charge = runtime.dc_link_capacitor.c * dc_voltage
    final_dc_current = runtime.dc_link_capacitor.i_last
    weight = companion_method === Branches.TrapezoidalCompanion ? 0.5 :
        companion_method === Branches.BackwardEulerCompanion ? 1.0 :
        throw(ArgumentError("SSSC received an unknown companion method"))
    blend(previous, final) = weight == 0.5 ? 0.5 * (previous + final) : final
    accounting.external_energy_j += step_s * blend(
        accounting.previous_power.external_w,
        final_power.external_w,
    )
    accounting.resistive_dissipated_energy_j += step_s * blend(
        accounting.previous_power.resistive_loss_w,
        final_power.resistive_loss_w,
    )
    prev_c = accounting.previous_companion
    accounting.linear_companion_energy_residual_j += step_s * blend(
        prev_c.linear_terminal_power_w,
        final_companion.linear_terminal_power_w,
    ) - step_s * blend(
        prev_c.linear_dissipated_power_w,
        final_companion.linear_dissipated_power_w,
    ) - (
        final_companion.linear_stored_energy_j -
        prev_c.linear_stored_energy_j
    ) + step_s * blend(
        prev_c.transformer_terminal_power_w,
        final_companion.transformer_terminal_power_w,
    ) - (
        final_companion.transformer_dissipated_energy_j -
        prev_c.transformer_dissipated_energy_j
    ) - (
        final_companion.transformer_stored_energy_j -
        prev_c.transformer_stored_energy_j
    )
    charge_change = final_charge - accounting.previous_dc_charge_c
    charge_integral = step_s * blend(
        accounting.previous_dc_current_a,
        final_dc_current,
    )
    charge_scale = max(
        abs(final_charge),
        abs(accounting.previous_dc_charge_c),
        abs(charge_integral),
        eps(Float64),
    )
    accounting.maximum_relative_charge_residual = max(
        accounting.maximum_relative_charge_residual,
        abs(charge_change - charge_integral) / charge_scale,
    )
    for index in eachindex(final_flux)
        flux_change = final_flux[index] - accounting.previous_inductor_flux_wb[index]
        flux_integral = step_s * blend(
            accounting.previous_inductor_voltage_v[index],
            final_voltage[index],
        )
        flux_scale = max(
            abs(final_flux[index]),
            abs(accounting.previous_inductor_flux_wb[index]),
            abs(flux_integral),
            eps(Float64),
        )
        accounting.maximum_relative_flux_residual = max(
            accounting.maximum_relative_flux_residual,
            abs(flux_change - flux_integral) / flux_scale,
        )
    end
    accounting.previous_power = final_power
    accounting.previous_companion = final_companion
    copyto!(accounting.previous_inductor_flux_wb, final_flux)
    copyto!(accounting.previous_inductor_voltage_v, final_voltage)
    accounting.previous_dc_charge_c = final_charge
    accounting.previous_dc_current_a = final_dc_current
    return nothing
end

function _rebase_sssc_balance_accounting!(
    accounting::SSSCBalanceAccounting,
    runtime,
    time_s::Float64,
)
    accounting.previous_power = _sssc_power(runtime, time_s)
    accounting.previous_companion = _sssc_companion(runtime)
    flux, voltage = _sssc_inductor_state(runtime)
    copyto!(accounting.previous_inductor_flux_wb, flux)
    copyto!(accounting.previous_inductor_voltage_v, voltage)
    linear = _sssc_linear_system(runtime)
    dc_voltage = Branches.branch_voltage(
        linear.v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    accounting.previous_dc_charge_c = runtime.dc_link_capacitor.c * dc_voltage
    accounting.previous_dc_current_a = runtime.dc_link_capacitor.i_last
    return nothing
end

function _sssc_request_with_reference(runtime, target::Symbol, value::Float64, time_s)
    request = runtime.plant_request
    return SwitchDetailedVSC.ExtendedVSCPlantRequest(
        timestamp_s=time_s,
        valid_until_s=runtime.study.stop_time_s,
        available_active_power_w=request.available_active_power_w,
        active_power_reference_w=target === :active_power_reference ? value :
            request.active_power_reference_w,
        reactive_power_reference_var=target === :reactive_power_reference ? value :
            request.reactive_power_reference_var,
        voltage_reference_v=target === :voltage_reference ? value :
            request.voltage_reference_v,
        frequency_reference_hz=request.frequency_reference_hz,
        active_power_ramp_w_per_s=request.active_power_ramp_w_per_s,
        reactive_power_ramp_var_per_s=request.reactive_power_ramp_var_per_s,
        current_priority=request.current_priority,
        provenance=request.provenance,
    )
end

function _apply_sssc_commands!(runtime, endpoint)
    changed = false
    for command in FACTSLCCSystems.facts_lcc_commands_at_boundary(
        runtime.study.specification,
        endpoint,
    )
        if command.kind === FACTSLCCSystems.FACTSLCCReferenceStep
            runtime.plant_request = _sssc_request_with_reference(
                runtime,
                command.target,
                command.value,
                endpoint,
            )
            runtime.dispatched_request = runtime.plant_request
        elseif command.kind === FACTSLCCSystems.FACTSLCCBlock
            _extended_vsc_block!(runtime, endpoint, :sssc_commanded_block)
        elseif command.kind === FACTSLCCSystems.FACTSLCCDeblock
            _extended_vsc_restart!(runtime, endpoint, :sssc_commanded_deblock)
        else
            throw(ArgumentError("unsupported SSSC event command"))
        end
        changed = true
        push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
            endpoint,
            Symbol(string(command.kind)),
            :sssc,
            true;
            message="accepted typed SSSC command",
        ))
    end
    return changed
end

function _sssc_next_command_time(runtime, current_time, endpoint)
    commands = runtime.study.specification.event_commands
    tolerance = runtime.parameters.scheduler_tick_s * 1.0e-9
    while runtime.next_command_index <= length(commands) &&
          commands[runtime.next_command_index].time_s < current_time - tolerance
        runtime.next_command_index += 1
    end
    runtime.next_command_index <= length(commands) || return Inf
    time_s = commands[runtime.next_command_index].time_s
    return time_s <= endpoint + tolerance ? time_s : Inf
end

function _advance_sssc_command_index!(runtime, time_s)
    commands = runtime.study.specification.event_commands
    tolerance = runtime.parameters.scheduler_tick_s * 1.0e-9
    while runtime.next_command_index <= length(commands) &&
          abs(commands[runtime.next_command_index].time_s - time_s) <= tolerance
        runtime.next_command_index += 1
    end
    return runtime
end

function _seed_sssc(study::FACTSLCCSystems.SwitchingDetailedSSSCStudy)
    parameters = study.vsc_parameters
    dc_positive_node = 1
    dc_negative_node = 2
    pole_nodes = (3, 4, 5)
    transformer_converter_nodes = (6, 7, 8)
    sending_nodes = (9, 10, 11)
    receiving_nodes = (12, 13, 14)
    descriptor = BridgeTopologies.two_level_bridge_topology(
        collect(pole_nodes),
        dc_positive_node,
        dc_negative_node,
    )
    turn_off_model = Nonlinear.exponential_turn_off_tail_superposition(study.detailed_semiconductor.provenance)
    controlled = ntuple(6) do index
        _switching_detailed_converter_controlled_valve(
            study.detailed_semiconductor,
            descriptor.valve_positions[index],
            parameters.minimum_gate_pulse_width_s,
            study.start_time_s,
            parameters.commutation_dead_time_s,
            false,
            false;
            declared_model=turn_off_model,
        )
    end
    diodes = ntuple(6) do index
        _switching_detailed_converter_freewheel_diode(
            study.detailed_semiconductor,
            descriptor.valve_positions[index],
            false,
        )
    end
    foreach(Nonlinear.power_semiconductor_event_localization!, controlled)
    foreach(Nonlinear.power_semiconductor_event_localization!, diodes)
    legs = ntuple(3) do phase
        Nonlinear.PowerSemiconductorBridgeLeg(
            controlled[2phase - 1],
            controlled[2phase];
            commutation_dead_time_s=parameters.commutation_dead_time_s,
        )
    end
    topology = Nonlinear.PowerSemiconductorBridgeTopology(
        descriptor,
        collect(controlled);
        bridge_legs=collect(legs),
    )
    dc_link_capacitor = Branches.CapacitorBranch(
        dc_positive_node,
        dc_negative_node,
        parameters.dc_link_capacitance_f,
        0.0,
        parameters.dc_source_voltage_v,
        0.0,
    )
    filter_branches = ntuple(3) do phase
        Branches.SeriesRLBranch(
            pole_nodes[phase],
            transformer_converter_nodes[phase],
            parameters.filter.converter_resistance_ohm,
            parameters.filter.converter_inductance_h,
        )
    end
    injection_transformer = TransformerApparatus.transformer_apparatus_runtime(
        study.injection_transformer,
        [transformer_converter_nodes..., sending_nodes..., receiving_nodes...],
    )
    grid_sources = ntuple(3) do phase
        ExtendedVSCGridSource(
            sending_nodes[phase],
            0,
            phase,
            study.source_resistance_ohm,
            parameters,
        )
    end
    load_branches = ntuple(3) do phase
        Branches.SeriesRLBranch(
            receiving_nodes[phase],
            0,
            study.load_resistance_ohm,
            study.load_inductance_h,
        )
    end
    dc_source = Branches.TwoTerminalTheveninSource(
        dc_positive_node,
        dc_negative_node,
        inv(parameters.dc_source_resistance_ohm),
        ConstantDCVoltageSignal(parameters.dc_source_voltage_v),
    )
    dc_ground_references = (
        Branches.ConductanceBranch(
            dc_positive_node,
            0,
            _VSC_FACTS_DC_GROUND_BLEED_CONDUCTANCE_S,
        ),
        Branches.ConductanceBranch(
            dc_negative_node,
            0,
            _VSC_FACTS_DC_GROUND_BLEED_CONDUCTANCE_S,
        ),
    )
    linear = Nodal.NodalSystem(
        14,
        Any[
            topology,
            dc_link_capacitor,
            filter_branches...,
            grid_sources...,
            load_branches...,
            dc_source,
            dc_ground_references...,
        ],
    )
    linear.v[dc_positive_node] = 0.5 * parameters.dc_source_voltage_v
    linear.v[dc_negative_node] = -0.5 * parameters.dc_source_voltage_v
    initial_transformer_voltage = study.injection_transformer.initial_node_voltage_v
    source_voltage = _sssc_source_values(study, study.start_time_s)
    tolerance = 256eps(Float64) * max(
        study.source_phase_peak_voltage_v,
        maximum(abs, initial_transformer_voltage; init=0.0),
        1.0,
    )
    maximum(abs, initial_transformer_voltage[4:6] - source_voltage) <= tolerance ||
        throw(ArgumentError(
            "SSSC injection-transformer sending terminals disagree with the source initial voltage",
        ))
    linear.v[collect(transformer_converter_nodes)] .= initial_transformer_voltage[1:3]
    linear.v[collect(sending_nodes)] .= initial_transformer_voltage[4:6]
    linear.v[collect(receiving_nodes)] .= initial_transformer_voltage[7:9]
    linear.v[collect(pole_nodes)] .= initial_transformer_voltage[1:3]
    for valve in (controlled..., diodes...)
        Nonlinear.initialize_power_semiconductor_junction_state!(
            valve,
            Branches.branch_voltage(linear.v, valve.a, valve.b),
        )
    end
    network = NonlinearNodalSystem(
        linear,
        (controlled..., diodes..., injection_transformer);
        scales=NonlinearNetworkScales(
            14,
            0;
            nominal_voltage_v=parameters.dc_source_voltage_v,
            nominal_current_a=parameters.current_limit_a,
        ),
    )
    measurement = SwitchDetailedVSC.ExtendedVSCMeasurement(
        Tuple(initial_transformer_voltage[4:6]),
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
        Tuple(initial_transformer_voltage[1:3]),
        0.0,
        parameters.dc_source_voltage_v,
        study.start_time_s,
    )
    return SSSCRuntime(
        study,
        parameters,
        study.plant_request,
        study.plant_request,
        SwitchDetailedVSC.ExtendedVSCControlState(parameters),
        measurement,
        _extended_vsc_initial_command(parameters),
        network,
        topology,
        legs,
        controlled,
        diodes,
        dc_link_capacitor,
        filter_branches,
        injection_transformer,
        grid_sources,
        load_branches,
        dc_source,
        dc_ground_references,
        dc_positive_node,
        dc_negative_node,
        pole_nodes,
        transformer_converter_nodes,
        sending_nodes,
        receiving_nodes,
        ExtendedVSCProtectionState(Inf, Inf, false, 0, 0),
        _extended_vsc_boundary_plan(parameters),
        ExtendedVSCBoundaryOccurrence[],
        1,
        1,
        0,
        0,
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        false,
        FACTSLCCSystems.FACTSLCCEventRecord[],
    )
end

function _record_sssc_sample!(recorder, runtime, index, energy_residual_w)
    linear = _sssc_linear_system(runtime)
    measurement = _extended_vsc_measurement(runtime, runtime.time_s)
    sending = collect(measurement.phase_voltage_v)
    receiving = [linear.v[node] for node in runtime.receiving_nodes]
    injected = sending .- receiving
    line_current = [branch.i_last for branch in runtime.load_branches]
    converter_current = [branch.i_last for branch in runtime.filter_branches]
    source_current = [
        _sssc_source_current(runtime, phase, runtime.time_s) for phase in 1:3
    ]
    line_power = SwitchDetailedVSC.instantaneous_three_phase_power(
        Tuple(receiving),
        Tuple(line_current),
        runtime.held_command.angle_rad,
    )
    series_power = SwitchDetailedVSC.instantaneous_three_phase_power(
        Tuple(injected),
        Tuple(line_current),
        runtime.held_command.angle_rad,
    )
    power = _sssc_power(runtime)
    recorder.time_s[index] = runtime.time_s
    recorder.sending_voltage_v[:, index] .= sending
    recorder.receiving_voltage_v[:, index] .= receiving
    recorder.injected_voltage_v[:, index] .= injected
    recorder.converter_voltage_v[:, index] .= measurement.filter_voltage_v
    recorder.source_current_a[:, index] .= source_current
    recorder.line_current_a[:, index] .= line_current
    recorder.converter_current_a[:, index] .= converter_current
    recorder.dc_link_voltage_v[index] = measurement.dc_link_voltage_v
    recorder.dc_source_current_a[index] = power.dc_source_current_a
    recorder.dc_link_current_a[index] = runtime.dc_link_capacitor.i_last
    recorder.dc_link_energy_j[index] = 0.5 * runtime.dc_link_capacitor.c *
        measurement.dc_link_voltage_v^2
    for device_index in 1:6
        controlled = runtime.controlled_valves[device_index]
        diode = runtime.freewheel_diodes[device_index]
        recorder.requested_gate_state[device_index, index] =
            controlled.gate_driver.commanded_on
        recorder.applied_gate_state[device_index, index] =
            controlled.gate_driver.applied_on
        recorder.controlled_conducting_state[device_index, index] = controlled.closed
        recorder.diode_conducting_state[device_index, index] = diode.closed
    end
    recorder.line_active_power_w[index] = line_power.active_w
    recorder.line_reactive_power_var[index] = line_power.reactive_var
    recorder.series_active_power_w[index] = series_power.active_w
    recorder.series_reactive_power_var[index] = series_power.reactive_var
    recorder.controller_angle_rad[index] = runtime.held_command.angle_rad
    recorder.controller_frequency_hz[index] = runtime.held_command.frequency_hz
    recorder.stored_energy_j[index] = _sssc_stored_energy(runtime)
    recorder.semiconductor_loss_w[index] = _sssc_semiconductor_loss(runtime)
    recorder.kcl_residual_a[index] = runtime.last_kcl_residual_a
    recorder.energy_residual_w[index] = energy_residual_w
    recorder.write_index = index
    return recorder
end

function prepare_switching_detailed_sssc(
    study::FACTSLCCSystems.SwitchingDetailedSSSCStudy,
)
    runtime = _seed_sssc(study)
    scheduler, controller, pwm = _extended_vsc_scheduler(runtime)
    sample_count = round(Int, (study.stop_time_s - study.start_time_s) /
        study.specification.timing.fixed_step_s) + 1
    integrator = SSSCIntegrator(
        runtime,
        scheduler,
        TimestepTransaction(runtime),
        controller,
        pwm,
        SSSCRecorder(sample_count),
        0,
        false,
        false,
        nothing,
        nothing,
    )
    task_states = _extended_vsc_task_states(integrator)
    occurrence_count = length(scheduler.occurrences)
    begin_timestep_transaction!(integrator.transaction)
    try
        run_due_sampled_tasks!(scheduler, runtime, study.start_time_s)
        Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(
            runtime.bridge_topology,
            study.start_time_s,
        )
        linear = _sssc_linear_system(runtime)
        for phase in 1:3
            upper = runtime.controlled_valves[2phase - 1].gate_driver.applied_on
            linear.v[runtime.pole_nodes[phase]] = linear.v[
                upper ? runtime.dc_positive_node : runtime.dc_negative_node
            ]
        end
        for branch in _sssc_inductor_branches(runtime)
            branch.v_prev = Branches.branch_voltage(linear.v, branch.a, branch.b)
        end
        for valve in _sssc_devices(runtime)
            Nonlinear.initialize_power_semiconductor_junction_state!(
                valve,
                Branches.branch_voltage(linear.v, valve.a, valve.b),
            )
        end
        _synchronize_two_level_bridge_conduction!(
            runtime.controlled_valves,
            runtime.freewheel_diodes,
            [branch.i_last for branch in runtime.filter_branches],
            study.start_time_s;
            enforce_forward_turn_on_guard=false,
        )
        commit_timestep_transaction!(integrator.transaction)
    catch
        timestep_transaction_active(integrator.transaction) &&
            restore_timestep_transaction!(integrator.transaction)
        _restore_extended_vsc_task_states!(integrator, task_states, occurrence_count)
        rethrow()
    end
    _record_sssc_sample!(integrator.recorder, runtime, 1, 0.0)
    return integrator
end

function _sssc_reconstruct_changed_devices!(runtime, counts, voltages, time_s)
    devices = _sssc_devices(runtime)
    for index in eachindex(devices)
        device = devices[index]
        device.topology_transition_count == counts[index] && continue
        Nonlinear.reconstruct_power_semiconductor_boundary_state!(
            device,
            time_s,
            voltages[index],
        )
    end
    return nothing
end

# An indexed endpoint and a scheduled boundary can round to adjacent floats.
# Use the configured companion only for a complete scheduler window. Preserve
# the declared endpoint itself for source jumps and their left-limit probes.
function _vsc_series_segment_duration(runtime, left, right, start_time_s, endpoint_time_s, tolerance)
    adjacent = right == prevfloat(endpoint_time_s) && endpoint_time_s - right <= tolerance
    if left == start_time_s && (right == endpoint_time_s || adjacent)
        return runtime.study.specification.timing.fixed_step_s
    end
    # On a partial / sub-tick segment, anchor the duration to the accepted transformer
    # clock when it differs from the indexed grid clock by float rounding so
    # `accepted_time + segment_step == right` satisfies localized event clock bounds.
    effective_left = left
    if hasproperty(runtime, :network) && hasproperty(runtime.network, :accepted_state)
        for dev in runtime.network.accepted_state.nonlinear_devices
            if dev isa TransformerApparatus.TransformerApparatusRuntime
                xfmr_t = dev.accepted_state.accepted_time_s
                if isfinite(xfmr_t) && xfmr_t < right && abs(xfmr_t - left) <= tolerance
                    effective_left = xfmr_t
                end
                break
            end
        end
    end
    return right - effective_left
end

function _sssc_network_window!(integrator, start_time_s, endpoint_time_s)
    runtime = integrator.runtime
    current_time = start_time_s
    tolerance = runtime.parameters.scheduler_tick_s * 1.0e-9
    step_energy_residual_j = 0.0
    while current_time < endpoint_time_s - tolerance
        previous_stored_energy = _sssc_stored_energy(runtime)
        previous_semiconductor_dissipation =
            _sssc_semiconductor_dissipated_energy(runtime)
        previous_transformer_dissipation =
            _sssc_transformer_dissipated_energy(runtime)
        previous_device_companion = _sssc_device_companion_residual(runtime)
        previous_closed = BitVector(getfield.(_sssc_devices(runtime), :closed))
        devices = _sssc_devices(runtime)
        accepted_v = nonlinear_linear_system(runtime.network).v
        pre_counts = ntuple(i -> devices[i].topology_transition_count, length(devices))
        pre_voltages = ntuple(
            i -> Branches.branch_voltage(accepted_v, devices[i].a, devices[i].b),
            length(devices),
        )
        previous_boundary_count = length(runtime.boundary_occurrences)
        _apply_extended_vsc_boundaries!(integrator, current_time)
        boundary_changed = length(runtime.boundary_occurrences) != previous_boundary_count
        command_changed = _apply_sssc_commands!(runtime, current_time)
        _advance_sssc_command_index!(runtime, current_time)
        run_due_sampled_tasks!(integrator.scheduler, runtime, current_time)
        previous_applied = BitVector(
            valve.gate_driver.applied_on for valve in runtime.controlled_valves
        )
        Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(
            runtime.bridge_topology,
            current_time;
            defer_conduction=true,
        )
        gate_changed = previous_applied != BitVector(
            valve.gate_driver.applied_on for valve in runtime.controlled_valves
        )
        conduction_changed = _synchronize_two_level_bridge_conduction!(
            runtime.controlled_valves,
            runtime.freewheel_diodes,
            [branch.i_last for branch in runtime.filter_branches],
            current_time,
        )
        _sssc_reconstruct_changed_devices!(runtime, pre_counts, pre_voltages, current_time)
        task_time = next_sampled_task_time(
            integrator.scheduler,
            current_time,
            endpoint_time_s;
            tolerance_s=tolerance,
        )
        command_time = _sssc_next_command_time(runtime, current_time, endpoint_time_s)
        boundary_time = _next_extended_vsc_boundary(
            runtime,
            current_time,
            endpoint_time_s,
        )
        segment_endpoint = min(endpoint_time_s, task_time, command_time, boundary_time)
        segment_step = _vsc_series_segment_duration(
            runtime, current_time, segment_endpoint, start_time_s, endpoint_time_s, tolerance,
        )
        segment_step > tolerance || throw(ArgumentError(
            "SSSC scheduler produced a nonadvancing interval",
        ))
        if conduction_changed
            Branches.refresh_accepted_dependents!(
                runtime.bridge_topology,
                nonlinear_linear_system(runtime.network).v,
                segment_step,
            )
        end
        endpoint_source_changed = _extended_vsc_source_boundary_at(
            runtime,
            segment_endpoint,
        )
        accounting = SSSCBalanceAccounting(runtime)
        topology_changed = endpoint_source_changed || boundary_changed ||
            command_changed || gate_changed || conduction_changed ||
            runtime.post_event_damping_pending ||
            sampled_task_scheduler_last_run_invalidated_power(integrator.scheduler)
        result = advance_nonlinear_step!(
            runtime.network,
            segment_endpoint,
            segment_step;
            require_event_root_value=true,
            directed_conduction_events=true,
            discontinuity_treatment=topology_changed ?
                :two_backward_euler_half_steps : :none,
            discontinuity_reason=topology_changed ? :topology_change : :none,
            declared_endpoint_jump=endpoint_source_changed,
            accepted_substep_observer=(system, time_s, substep_s,
                companion_method, substep_index) -> _observe_sssc_substep!(
                accounting,
                runtime,
                system,
                time_s,
                substep_s,
                companion_method,
                substep_index,
            ),
            accepted_event_observer=(_system, time_s, _events) ->
                _rebase_sssc_balance_accounting!(accounting, runtime, time_s),
            defer_endpoint_gate_events=true,
        )
        result.accepted || throw(something(result.failure))
        runtime.post_event_damping_pending =
            result.diagnostics.discontinuity_reason === :localized_event ||
            result.diagnostics.companion_method === :trapezoidal_boundary_event
        runtime.last_kcl_residual_a = result.diagnostics.maximum_kcl_residual_a
        final_semiconductor_dissipation =
            _sssc_semiconductor_dissipated_energy(runtime)
        final_transformer_dissipation = _sssc_transformer_dissipated_energy(runtime)
        dissipated_increment = accounting.resistive_dissipated_energy_j +
            (final_semiconductor_dissipation - previous_semiconductor_dissipation) +
            (final_transformer_dissipation - previous_transformer_dissipation)
        stored_change = _sssc_stored_energy(runtime) - previous_stored_energy
        device_companion_increment =
            _sssc_device_companion_residual(runtime) - previous_device_companion
        companion_residual = accounting.linear_companion_energy_residual_j +
            device_companion_increment
        residual = accounting.external_energy_j - dissipated_increment -
            stored_change - companion_residual
        step_energy_residual_j += residual
        runtime.external_energy_j += accounting.external_energy_j
        runtime.dissipated_energy_j += dissipated_increment
        runtime.linear_companion_energy_residual_j += companion_residual
        runtime.maximum_relative_charge_residual = max(
            runtime.maximum_relative_charge_residual,
            accounting.maximum_relative_charge_residual,
        )
        runtime.maximum_relative_flux_residual = max(
            runtime.maximum_relative_flux_residual,
            accounting.maximum_relative_flux_residual,
        )
        final_closed = BitVector(getfield.(_sssc_devices(runtime), :closed))
        for index in eachindex(final_closed)
            previous_closed[index] == final_closed[index] && continue
            push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
                segment_endpoint,
                final_closed[index] ? :forward_turn_on : :forward_extinction,
                index <= 6 ? Symbol("sssc_igbt_", index) :
                    Symbol("sssc_diode_", index - 6),
                true;
                message="accepted physical SSSC bridge conduction transition",
            ))
        end
        current_time = segment_endpoint
    end
    runtime.time_s = endpoint_time_s
    return step_energy_residual_j
end

function _advance_switching_detailed_sssc!(integrator)
    integrator.failed && throw(ArgumentError(
        "SSSC integrator is terminally failed: $(integrator.last_failure)",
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
    endpoint = study.start_time_s + next_step * step
    task_states = _extended_vsc_task_states(integrator)
    occurrence_count = length(integrator.scheduler.occurrences)
    recorder_index = integrator.recorder.write_index
    begin_timestep_transaction!(integrator.transaction)
    try
        residual_j = _sssc_network_window!(integrator, runtime.time_s, endpoint)
        commit_timestep_transaction!(integrator.transaction)
        integrator.accepted_step_index = next_step
        integrator.completed = next_step == final_step
        _record_sssc_sample!(
            integrator.recorder,
            runtime,
            next_step + 1,
            residual_j / step,
        )
        return true
    catch error
        timestep_transaction_active(integrator.transaction) &&
            restore_timestep_transaction!(integrator.transaction)
        _restore_extended_vsc_task_states!(integrator, task_states, occurrence_count)
        integrator.recorder.write_index = recorder_index
        integrator.failed = true
        integrator.last_failure = sprint(showerror, error)
        rethrow(error)
    end
end

function advance_switching_detailed_sssc!(
    integrator::SSSCIntegrator,
    accepted_step_count::Integer=1,
)
    count = Int(accepted_step_count)
    count >= 0 || throw(ArgumentError("SSSC accepted-step count must be nonnegative"))
    final_step = length(integrator.recorder.time_s) - 1
    count <= final_step - integrator.accepted_step_index || throw(ArgumentError(
        "SSSC advancement exceeds its configured horizon",
    ))
    for _ in 1:count
        _advance_switching_detailed_sssc!(integrator) || throw(ArgumentError(
            "SSSC stopped before the requested accepted-step boundary",
        ))
    end
    return integrator
end

function _switching_detailed_sssc_result(integrator)
    runtime = integrator.runtime
    study = runtime.study
    recorder = integrator.recorder
    measurement = _extended_vsc_measurement(runtime, runtime.time_s)
    source_current = [
        _sssc_source_current(runtime, phase, runtime.time_s) for phase in 1:3
    ]
    line_current = [branch.i_last for branch in runtime.load_branches]
    dc_voltage = measurement.dc_link_voltage_v
    stored_energy = _sssc_stored_energy(runtime)
    transformer_flux = _phase_shifter_transformer_flux(runtime.injection_transformer)
    filter_flux = [branch.l * branch.i_last for branch in runtime.filter_branches]
    load_flux = [branch.l * branch.i_last for branch in runtime.load_branches]
    signature = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(runtime.time_s),
        repr(measurement.phase_voltage_v),
        repr(line_current),
        repr(dc_voltage),
        join(Int.(getfield.(_sssc_devices(runtime), :closed)), ','),
        repr(runtime.held_command.angle_rad),
        repr(runtime.held_command.frequency_hz),
        string(integrator.accepted_step_index),
        string(length(runtime.events)),
    ), '\n')))
    extended_states = Nonlinear.power_semiconductor_extended_state.(_sssc_devices(runtime))
    state = FACTSLCCSystems.FACTSLCCSystemState(
        runtime.time_s,
        vcat(
            collect(measurement.phase_voltage_v),
            [_sssc_linear_system(runtime).v[node] for node in runtime.receiving_nodes],
            collect(measurement.filter_voltage_v),
            dc_voltage,
        ),
        vcat(source_current, line_current, collect(measurement.converter_current_a),
            _sssc_dc_source_current(runtime)),
        BitVector(map(
            valve -> valve.gate_driver.commanded_on,
            runtime.controlled_valves,
        )),
        BitVector(map(
            valve -> valve.gate_driver.applied_on,
            runtime.controlled_valves,
        )),
        BitVector(getfield.(_sssc_devices(runtime), :closed)),
        [runtime.parameters.dc_link_capacitance_f * dc_voltage],
        vcat(filter_flux, load_flux, transformer_flux),
        [state.thermal_stored_energy_j for state in extended_states],
        [
            runtime.held_command.angle_rad,
            runtime.held_command.frequency_hz,
            runtime.plant_request.active_power_reference_w,
            runtime.plant_request.reactive_power_reference_var,
            runtime.plant_request.voltage_reference_v,
            runtime.bridge_topology.blocked ? 1.0 : 0.0,
        ],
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
    integrated_residual = runtime.external_energy_j -
        runtime.dissipated_energy_j - stored_change -
        runtime.linear_companion_energy_residual_j
    energy_scale = max(
        abs(runtime.external_energy_j),
        abs(runtime.dissipated_energy_j),
        abs(stored_change),
        eps(Float64),
    )
    recorded = 1:recorder.write_index
    harmonic_metrics = FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
        recorder.time_s[recorded],
        recorder.injected_voltage_v[:, recorded],
        study.vsc_parameters.frequency_hz;
        prefix=:injected_voltage,
    )
    merge!(
        harmonic_metrics,
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.line_current_a[:, recorded],
            study.vsc_parameters.frequency_hz;
            prefix=:line_current,
        ),
        FACTSLCCSystems.facts_lcc_dc_ripple_metrics(
            recorder.time_s[recorded],
            recorder.dc_link_voltage_v[recorded],
            study.vsc_parameters.frequency_hz;
            prefix=:dc_link_voltage,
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
    return FACTSLCCSystems.SwitchingDetailedSSSCTrace(
        recorder.time_s,
        recorder.sending_voltage_v,
        recorder.receiving_voltage_v,
        recorder.injected_voltage_v,
        recorder.converter_voltage_v,
        recorder.source_current_a,
        recorder.line_current_a,
        recorder.converter_current_a,
        recorder.dc_link_voltage_v,
        recorder.dc_source_current_a,
        recorder.dc_link_current_a,
        recorder.dc_link_energy_j,
        recorder.requested_gate_state,
        recorder.applied_gate_state,
        recorder.controlled_conducting_state,
        recorder.diode_conducting_state,
        recorder.line_active_power_w,
        recorder.line_reactive_power_var,
        recorder.series_active_power_w,
        recorder.series_reactive_power_var,
        recorder.controller_angle_rad,
        recorder.controller_frequency_hz,
        recorder.stored_energy_j,
        recorder.semiconductor_loss_w,
        recorder.kcl_residual_a,
        recorder.energy_residual_w,
        result,
    )
end

function execute_switching_detailed_sssc!(integrator::SSSCIntegrator)
    while _advance_switching_detailed_sssc!(integrator)
    end
    return _switching_detailed_sssc_result(integrator)
end
