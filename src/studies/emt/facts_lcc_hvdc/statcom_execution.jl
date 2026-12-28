mutable struct STATCOMRuntime{S,P,R,C,M,H,N,T,L,V,D,F,K,X,G,B,Q}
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
    coupling_transformer::X
    grid_sources::G
    grid_loads::B
    dc_source::Q
    dc_positive_node::Int
    dc_negative_node::Int
    pole_nodes::NTuple{3,Int}
    transformer_converter_nodes::NTuple{3,Int}
    bus_nodes::NTuple{3,Int}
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
    subtick_pwm_enabled::Bool
    subtick_pwm_fall_time_s::Vector{Float64}
end

mutable struct STATCOMBalanceAccounting{P,C}
    previous_power::P
    previous_companion::C
    previous_filter_flux_wb::Vector{Float64}
    previous_filter_voltage_v::Vector{Float64}
    previous_dc_charge_c::Float64
    previous_dc_current_a::Float64
    external_energy_j::Float64
    resistive_dissipated_energy_j::Float64
    linear_companion_energy_residual_j::Float64
    maximum_relative_charge_residual::Float64
    maximum_relative_flux_residual::Float64
end

mutable struct STATCOMRecorder
    time_s::Vector{Float64}
    bus_voltage_v::Matrix{Float64}
    converter_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    converter_current_a::Matrix{Float64}
    dc_link_voltage_v::Vector{Float64}
    dc_source_current_a::Vector{Float64}
    dc_link_current_a::Vector{Float64}
    dc_link_energy_j::Vector{Float64}
    requested_gate_state::BitMatrix
    applied_gate_state::BitMatrix
    controlled_conducting_state::BitMatrix
    diode_conducting_state::BitMatrix
    active_power_w::Vector{Float64}
    reactive_power_var::Vector{Float64}
    controller_angle_rad::Vector{Float64}
    controller_frequency_hz::Vector{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    write_index::Int
end

mutable struct STATCOMIntegrator{R,S,T,C,P}
    runtime::R
    scheduler::S
    transaction::T
    controller_task::C
    pwm_tasks::P
    recorder::STATCOMRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{
        Nothing,
        FACTSLCCSystems.FACTSLCCInitializationReport,
    }
end

struct STATCOMConductionChartMismatch{H} <: Exception
    hint::H
    failure::DomainError
end

Base.showerror(io::IO, mismatch::STATCOMConductionChartMismatch) =
    showerror(io, mismatch.failure)

function STATCOMRecorder(sample_count::Integer)
    count = Int(sample_count)
    count > 1 || throw(ArgumentError("STATCOM recorder requires at least two samples"))
    return STATCOMRecorder(
        zeros(count),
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
        0,
    )
end

function _statcom_source_voltage(study, phase::Int, time_s::Real)
    source = ExtendedVSCGridSource(
        1,
        0,
        phase,
        study.source_resistance_ohm,
        study.vsc_parameters,
    )
    return _extended_vsc_grid_source_voltage(source, Float64(time_s))
end

_statcom_source_values(study, time_s) =
    [_statcom_source_voltage(study, phase, time_s) for phase in 1:3]

_statcom_linear_system(runtime) = nonlinear_linear_system(runtime.network)

function _statcom_grid_terminal_current(runtime)
    state = runtime.coupling_transformer.accepted_state
    terminal_current = getproperty(state, :terminal_current_a)
    return ntuple(phase -> -terminal_current[phase + 3], 3)
end

function _statcom_source_current(runtime, phase::Int, time_s::Real)
    source = runtime.grid_sources[phase]
    _extended_vsc_grid_source_connected(source, Float64(time_s)) || return 0.0
    bus_voltage = _statcom_linear_system(runtime).v[runtime.bus_nodes[phase]]
    return (_extended_vsc_grid_source_voltage(source, Float64(time_s)) - bus_voltage) /
        runtime.study.source_resistance_ohm
end

function _statcom_dc_source_current(runtime)
    linear = _statcom_linear_system(runtime)
    voltage = linear.v[runtime.dc_positive_node] -
        linear.v[runtime.dc_negative_node]
    return (runtime.parameters.dc_source_voltage_v - voltage) /
        runtime.parameters.dc_source_resistance_ohm
end

function _extended_vsc_measurement(runtime::STATCOMRuntime, time_s)
    linear = _statcom_linear_system(runtime)
    bus_voltage = ntuple(phase -> linear.v[runtime.bus_nodes[phase]], 3)
    converter_voltage = ntuple(
        phase -> linear.v[runtime.transformer_converter_nodes[phase]],
        3,
    )
    converter_current = ntuple(
        phase -> runtime.filter_branches[phase].i_last,
        3,
    )
    grid_current = _statcom_grid_terminal_current(runtime)
    dc_voltage = linear.v[runtime.dc_positive_node] -
        linear.v[runtime.dc_negative_node]
    return SwitchDetailedVSC.ExtendedVSCMeasurement(
        bus_voltage,
        converter_current,
        grid_current,
        converter_voltage,
        0.0,
        dc_voltage,
        Float64(time_s),
    )
end

_statcom_transformer_stored_energy(runtime) =
    _phase_shifter_transformer_stored_energy(runtime.coupling_transformer)

_statcom_transformer_dissipated_energy(runtime) =
    _phase_shifter_transformer_dissipated_energy(runtime.coupling_transformer)

_statcom_devices(runtime) =
    (runtime.controlled_valves..., runtime.freewheel_diodes...)

function _statcom_semiconductor_dissipated_energy(runtime)
    return sum(_statcom_devices(runtime); init=0.0) do valve
        valve.semiconductor_dissipated_energy_j + valve.snubber.dissipated_energy_j
    end
end

function _statcom_semiconductor_loss(runtime)
    return sum(_statcom_devices(runtime); init=0.0) do valve
        valve.last_semiconductor_loss_w + valve.snubber.last_resistor_loss_w
    end
end

function _statcom_device_companion_residual(runtime)
    return sum(_statcom_devices(runtime); init=0.0) do valve
        Nonlinear._power_semiconductor_companion_energy_residual_j(valve)
    end
end

function _statcom_stored_energy(runtime)
    linear = _statcom_linear_system(runtime)
    dc_voltage = linear.v[runtime.dc_positive_node] -
        linear.v[runtime.dc_negative_node]
    energy = 0.5 * runtime.parameters.dc_link_capacitance_f * dc_voltage^2
    energy += sum(runtime.filter_branches; init=0.0) do branch
        0.5 * branch.l * branch.i_last^2
    end
    energy += _statcom_transformer_stored_energy(runtime)
    return energy + sum(_statcom_devices(runtime); init=0.0) do valve
        terminal = Nonlinear.power_semiconductor_terminal_state(valve)
        extended = Nonlinear.power_semiconductor_extended_state(valve)
        terminal.snubber_capacitor_energy_j + extended.junction_stored_energy_j
    end
end

function _statcom_power(runtime, time_s=runtime.time_s)
    linear = _statcom_linear_system(runtime)
    source_voltage = [
        _extended_vsc_grid_source_voltage(
            runtime.grid_sources[phase],
            Float64(time_s),
        ) for phase in 1:3
    ]
    source_current = [
        _statcom_source_current(runtime, phase, time_s) for phase in 1:3
    ]
    dc_current = _statcom_dc_source_current(runtime)
    dc_source_voltage = runtime.parameters.dc_source_voltage_v
    load_loss = sum(runtime.grid_loads; init=0.0) do load
        voltage = linear.v[load.a]
        load.g * voltage^2
    end
    filter_loss = sum(runtime.filter_branches; init=0.0) do branch
        branch.r * branch.i_last^2
    end
    return (
        external_w=dot(source_voltage, source_current) + dc_source_voltage * dc_current,
        resistive_loss_w=runtime.study.source_resistance_ohm * sum(abs2, source_current) +
            runtime.parameters.dc_source_resistance_ohm * dc_current^2 +
            load_loss + filter_loss,
        source_current_a=source_current,
        dc_source_current_a=dc_current,
    )
end

function _statcom_companion(runtime)
    linear = _statcom_linear_system(runtime)
    cap = runtime.dc_link_capacitor
    dc_voltage = Branches.branch_voltage(linear.v, cap.a, cap.b)
    linear_terminal_power_w = dc_voltage * cap.i_last
    linear_dissipated_power_w = 0.0
    linear_stored_energy_j = 0.5 * cap.c * dc_voltage^2
    for branch in runtime.filter_branches
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        current = branch.i_last
        linear_terminal_power_w += voltage * current
        linear_dissipated_power_w += branch.r * current^2
        linear_stored_energy_j += 0.5 * branch.l * current^2
    end
    xfmr = runtime.coupling_transformer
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

function _statcom_filter_companion_state(runtime)
    linear = _statcom_linear_system(runtime)
    flux = Float64[branch.l * branch.i_last for branch in runtime.filter_branches]
    voltage = Float64[
        Branches.branch_voltage(linear.v, branch.a, branch.b) -
            branch.r * branch.i_last for branch in runtime.filter_branches
    ]
    return flux, voltage
end

function STATCOMBalanceAccounting(runtime)
    filter_flux, filter_voltage = _statcom_filter_companion_state(runtime)
    linear = _statcom_linear_system(runtime)
    dc_voltage = Branches.branch_voltage(
        linear.v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    return STATCOMBalanceAccounting(
        _statcom_power(runtime),
        _statcom_companion(runtime),
        filter_flux,
        filter_voltage,
        runtime.dc_link_capacitor.c * dc_voltage,
        runtime.dc_link_capacitor.i_last,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    )
end

function _observe_statcom_substep!(
    accounting::STATCOMBalanceAccounting,
    runtime,
    _system,
    time_s,
    step_s,
    companion_method,
    _substep_index,
)
    final_power = _statcom_power(runtime, time_s)
    final_companion = _statcom_companion(runtime)
    final_flux, final_filter_voltage = _statcom_filter_companion_state(runtime)
    linear = _statcom_linear_system(runtime)
    dc_voltage = Branches.branch_voltage(
        linear.v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    final_charge = runtime.dc_link_capacitor.c * dc_voltage
    final_dc_current = runtime.dc_link_capacitor.i_last
    weight = companion_method === Branches.TrapezoidalCompanion ? 0.5 :
        companion_method === Branches.BackwardEulerCompanion ? 1.0 :
        throw(ArgumentError("STATCOM received an unknown companion method"))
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
        flux_change = final_flux[index] - accounting.previous_filter_flux_wb[index]
        flux_integral = step_s * blend(
            accounting.previous_filter_voltage_v[index],
            final_filter_voltage[index],
        )
        flux_scale = max(
            abs(final_flux[index]),
            abs(accounting.previous_filter_flux_wb[index]),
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
    copyto!(accounting.previous_filter_flux_wb, final_flux)
    copyto!(accounting.previous_filter_voltage_v, final_filter_voltage)
    accounting.previous_dc_charge_c = final_charge
    accounting.previous_dc_current_a = final_dc_current
    return nothing
end

function _rebase_statcom_balance_accounting!(
    accounting::STATCOMBalanceAccounting,
    runtime,
    time_s::Float64,
)
    accounting.previous_power = _statcom_power(runtime, time_s)
    accounting.previous_companion = _statcom_companion(runtime)
    flux, voltage = _statcom_filter_companion_state(runtime)
    copyto!(accounting.previous_filter_flux_wb, flux)
    copyto!(accounting.previous_filter_voltage_v, voltage)
    linear = _statcom_linear_system(runtime)
    dc_voltage = Branches.branch_voltage(
        linear.v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    accounting.previous_dc_charge_c = runtime.dc_link_capacitor.c * dc_voltage
    accounting.previous_dc_current_a = runtime.dc_link_capacitor.i_last
    return nothing
end

function _statcom_request_with_reference(runtime, target::Symbol, value::Float64, time_s)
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

function _apply_statcom_commands!(runtime, endpoint)
    changed = false
    for command in FACTSLCCSystems.facts_lcc_commands_at_boundary(
        runtime.study.specification,
        endpoint,
    )
        if command.kind === FACTSLCCSystems.FACTSLCCReferenceStep
            runtime.plant_request = _statcom_request_with_reference(
                runtime,
                command.target,
                command.value,
                endpoint,
            )
            runtime.dispatched_request = runtime.plant_request
        elseif command.kind === FACTSLCCSystems.FACTSLCCBlock
            foreach(
                leg -> Nonlinear.block_power_semiconductor_bridge!(leg, endpoint),
                runtime.bridge_legs,
            )
            Nonlinear.block_power_semiconductor_topology!(
                runtime.bridge_topology,
                endpoint,
            )
            runtime.control_state.mode = SwitchDetailedVSC.VSCBlockedOperation
        elseif command.kind === FACTSLCCSystems.FACTSLCCDeblock
            Nonlinear.restart_power_semiconductor_topology!(
                runtime.bridge_topology,
                endpoint,
            )
            foreach(
                leg -> Nonlinear.restart_power_semiconductor_bridge!(leg, endpoint),
                runtime.bridge_legs,
            )
            runtime.control_state.mode = SwitchDetailedVSC.VSCNormalOperation
        else
            throw(ArgumentError("unsupported STATCOM event command"))
        end
        changed = true
        push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
            endpoint,
            Symbol(string(command.kind)),
            :statcom,
            true;
            message="accepted typed STATCOM command",
        ))
    end
    return changed
end

function _statcom_next_command_time(runtime, current_time, endpoint)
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

function _advance_statcom_command_index!(runtime, time_s)
    commands = runtime.study.specification.event_commands
    tolerance = runtime.parameters.scheduler_tick_s * 1.0e-9
    while runtime.next_command_index <= length(commands) &&
          abs(commands[runtime.next_command_index].time_s - time_s) <= tolerance
        runtime.next_command_index += 1
    end
    return runtime
end

function _seed_statcom(
    study::FACTSLCCSystems.SwitchingDetailedSTATCOMStudy;
    passive_operating_point=nothing,
    subtick_pwm_enabled::Bool=false,
)
    p = study.vsc_parameters
    dc_positive_node = 1
    dc_negative_node = 2
    pole_nodes = (3, 4, 5)
    transformer_converter_nodes = (6, 7, 8)
    bus_nodes = (9, 10, 11)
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
            p.minimum_gate_pulse_width_s,
            study.start_time_s,
            p.commutation_dead_time_s,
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
            commutation_dead_time_s=p.commutation_dead_time_s,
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
        p.dc_link_capacitance_f,
        0.0,
        p.dc_source_voltage_v,
        0.0,
    )
    filter_branches = ntuple(3) do phase
        a, b = pole_nodes[phase], transformer_converter_nodes[phase]
        resistance = p.filter.converter_resistance_ohm
        inductance = p.filter.converter_inductance_h
        passive_operating_point === nothing ?
            Branches.SeriesRLBranch(a, b, resistance, inductance) :
            Branches.SeriesRLBranch(
                a,
                b,
                resistance,
                inductance,
                passive_operating_point.filter_current_a[phase],
                passive_operating_point.filter_voltage_drop_v[phase],
                passive_operating_point.filter_current_a[phase],
            )
    end
    coupling_transformer = TransformerApparatus.transformer_apparatus_runtime(
        passive_operating_point === nothing ?
            study.coupling_transformer : passive_operating_point.preparation,
        [transformer_converter_nodes..., bus_nodes...],
    )
    grid_sources = ntuple(3) do phase
        ExtendedVSCGridSource(
            bus_nodes[phase],
            0,
            phase,
            study.source_resistance_ohm,
            p,
        )
    end
    grid_loads = ntuple(3) do phase
        Branches.ConductanceBranch(
            bus_nodes[phase],
            0,
            inv(study.background_load_resistance_ohm),
        )
    end
    dc_source = Branches.TwoTerminalTheveninSource(
        dc_positive_node,
        dc_negative_node,
        inv(p.dc_source_resistance_ohm),
        ConstantDCVoltageSignal(p.dc_source_voltage_v),
    )
    linear = Nodal.NodalSystem(
        11,
        Any[
            topology,
            dc_link_capacitor,
            filter_branches...,
            grid_sources...,
            grid_loads...,
            dc_source,
        ],
    )
    linear.v[dc_positive_node] = 0.5 * p.dc_source_voltage_v
    linear.v[dc_negative_node] = -0.5 * p.dc_source_voltage_v
    initial_transformer_voltage = coupling_transformer.preparation.initial_node_voltage_v
    if passive_operating_point === nothing
        source_voltage = _statcom_source_values(study, study.start_time_s)
        tolerance = 256eps(Float64) * max(
            study.source_phase_peak_voltage_v,
            maximum(abs, initial_transformer_voltage; init=0.0),
            1.0,
        )
        maximum(abs, initial_transformer_voltage[4:6] - source_voltage) <= tolerance ||
            throw(ArgumentError(
                "STATCOM coupling-transformer grid terminals disagree with the source initial voltage",
            ))
    end
    linear.v[collect(transformer_converter_nodes)] .= initial_transformer_voltage[1:3]
    linear.v[collect(bus_nodes)] .= initial_transformer_voltage[4:6]
    linear.v[collect(pole_nodes)] .= passive_operating_point === nothing ?
        initial_transformer_voltage[1:3] :
        collect(passive_operating_point.pole_voltage_v)
    for valve in (controlled..., diodes...)
        Nonlinear.initialize_power_semiconductor_junction_state!(
            valve,
            Branches.branch_voltage(linear.v, valve.a, valve.b),
        )
    end
    network = NonlinearNodalSystem(
        linear,
        (controlled..., diodes..., coupling_transformer);
        scales=NonlinearNetworkScales(
            11,
            0;
            nominal_voltage_v=p.dc_source_voltage_v,
            nominal_current_a=p.current_limit_a,
        ),
    )
    bus_voltage = Tuple(initial_transformer_voltage[4:6])
    converter_voltage = Tuple(initial_transformer_voltage[1:3])
    measurement = SwitchDetailedVSC.ExtendedVSCMeasurement(
        bus_voltage,
        passive_operating_point === nothing ?
            (0.0, 0.0, 0.0) : passive_operating_point.filter_current_a,
        passive_operating_point === nothing ?
            (0.0, 0.0, 0.0) :
            Tuple(-coupling_transformer.accepted_state.terminal_current_a[4:6]),
        converter_voltage,
        0.0,
        p.dc_source_voltage_v,
        study.start_time_s,
    )
    return STATCOMRuntime(
        study,
        p,
        study.plant_request,
        study.plant_request,
        SwitchDetailedVSC.ExtendedVSCControlState(p),
        measurement,
        _extended_vsc_initial_command(p),
        network,
        topology,
        legs,
        controlled,
        diodes,
        dc_link_capacitor,
        filter_branches,
        coupling_transformer,
        grid_sources,
        grid_loads,
        dc_source,
        dc_positive_node,
        dc_negative_node,
        pole_nodes,
        transformer_converter_nodes,
        bus_nodes,
        ExtendedVSCProtectionState(Inf, Inf, false, 0, 0),
        _extended_vsc_boundary_plan(p),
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
        subtick_pwm_enabled,
        fill(Inf, length(legs)),
    )
end

function _record_statcom_sample!(recorder, runtime, index, energy_residual_w)
    measurement = _extended_vsc_measurement(runtime, runtime.time_s)
    power = SwitchDetailedVSC.instantaneous_three_phase_power(
        measurement.phase_voltage_v,
        measurement.grid_current_a,
        runtime.held_command.angle_rad,
    )
    accounting = _statcom_power(runtime)
    recorder.time_s[index] = runtime.time_s
    recorder.bus_voltage_v[:, index] .= measurement.phase_voltage_v
    recorder.converter_voltage_v[:, index] .= measurement.filter_voltage_v
    recorder.source_current_a[:, index] .= accounting.source_current_a
    recorder.converter_current_a[:, index] .= measurement.grid_current_a
    recorder.dc_link_voltage_v[index] = measurement.dc_link_voltage_v
    recorder.dc_source_current_a[index] = accounting.dc_source_current_a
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
    recorder.active_power_w[index] = power.active_w
    recorder.reactive_power_var[index] = power.reactive_var
    recorder.controller_angle_rad[index] = runtime.held_command.angle_rad
    recorder.controller_frequency_hz[index] = runtime.held_command.frequency_hz
    recorder.stored_energy_j[index] = _statcom_stored_energy(runtime)
    recorder.semiconductor_loss_w[index] = _statcom_semiconductor_loss(runtime)
    recorder.kcl_residual_a[index] = runtime.last_kcl_residual_a
    recorder.energy_residual_w[index] = energy_residual_w
    recorder.write_index = index
    return recorder
end

function _nonlinear_step_supports_event_localized_trapezoidal(system)
    nn_mod = parentmodule(typeof(system))
    if isdefined(nn_mod, :_advance_nonlinear_step!)
        target_fn = getfield(nn_mod, :_advance_nonlinear_step!)
        for sig in (
            Tuple{typeof(system),Float64,Float64,Nothing},
            Tuple{typeof(system),Float64,Float64},
        )
            if hasmethod(target_fn, sig)
                m = which(target_fn, sig)
                return :event_localized_trapezoidal in Base.kwarg_decl(m)
            end
        end
    end
    if hasmethod(advance_nonlinear_step!, Tuple{typeof(system),Float64,Float64})
        m = which(advance_nonlinear_step!, Tuple{typeof(system),Float64,Float64})
        return :event_localized_trapezoidal in Base.kwarg_decl(m)
    end
    return false
end

function _event_localized_trapezoidal_unavailable(
    operation::Symbol,
    required_capability::Symbol=:facts_lcc_hvdc_systems,
)
    return parentmodule(@__MODULE__).SolverUnavailableResult(
        operation,
        required_capability,
        :active_backend,
        "The active solver backend does not implement event-localized trapezoidal sub-tick stepping (event_localized_trapezoidal).",
    )
end

function prepare_switching_detailed_statcom(
    study::FACTSLCCSystems.SwitchingDetailedSTATCOMStudy;
    periodic_operating_point::Bool=false,
    subtick_pwm_enabled::Bool=false,
)
    passive_operating_point = if !periodic_operating_point
        nothing
    elseif subtick_pwm_enabled
        _statcom_periodic_general_operating_point(study)
    else
        _statcom_periodic_passive_operating_point(study)
    end
    runtime = _seed_statcom(study; passive_operating_point, subtick_pwm_enabled)
    if subtick_pwm_enabled &&
       !_nonlinear_step_supports_event_localized_trapezoidal(runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :prepare_facts_lcc_system,
            :facts_lcc_hvdc_systems,
        )
    end
    periodic_operating_point &&
        _initialize_statcom_periodic_control_operating_point!(
            runtime;
            passive_operating_point,
        )
    scheduler, controller, pwm = _extended_vsc_scheduler(runtime)
    sample_count = round(Int, (study.stop_time_s - study.start_time_s) /
        study.specification.timing.fixed_step_s) + 1
    integrator = STATCOMIntegrator(
        runtime,
        scheduler,
        TimestepTransaction(runtime),
        controller,
        pwm,
        STATCOMRecorder(sample_count),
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
        if !periodic_operating_point
            prev_cycles = ntuple(leg -> pwm[leg].cycle_count, length(pwm))
            run_due_sampled_tasks!(scheduler, runtime, study.start_time_s)
            runtime.subtick_pwm_enabled &&
                _statcom_schedule_subtick_pwm_carriers!(integrator, study.start_time_s, prev_cycles)
            Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(
                runtime.bridge_topology,
                study.start_time_s,
            )
        else
            for task in pwm
                duty = Float64(task.duty(runtime, study.start_time_s, 0))
                isfinite(duty) && 0.0 <= duty <= 1.0 || throw(ArgumentError(
                    "periodic STATCOM operating-point PWM duty is invalid",
                ))
                task.last_requested_duty = duty
                task.last_quantized_duty = runtime.subtick_pwm_enabled ? duty :
                    round(Int, duty * task.carrier_period_ticks) /
                    task.carrier_period_ticks
            end
        end
        linear = _statcom_linear_system(runtime)
        for phase in 1:3
            upper = runtime.controlled_valves[2phase - 1].gate_driver.applied_on
            clamp_high = periodic_operating_point && !upper ?
                runtime.filter_branches[phase].i_last < 0.0 : upper
            linear.v[runtime.pole_nodes[phase]] = linear.v[
                clamp_high ? runtime.dc_positive_node : runtime.dc_negative_node
            ]
        end
        for valve in _statcom_devices(runtime)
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
            enforce_forward_turn_on_guard=!periodic_operating_point,
        )
        if periodic_operating_point
            Branches.refresh_accepted_dependents!(
                runtime.bridge_topology,
                linear.v,
                study.specification.timing.fixed_step_s,
            )
        end
        commit_timestep_transaction!(integrator.transaction)
    catch
        timestep_transaction_active(integrator.transaction) &&
            restore_timestep_transaction!(integrator.transaction)
        _restore_extended_vsc_task_states!(integrator, task_states, occurrence_count)
        rethrow()
    end
    _record_statcom_sample!(integrator.recorder, runtime, 1, 0.0)
    return integrator
end

_statcom_topology_transition_counts(runtime) =
    getfield.(_statcom_devices(runtime), :topology_transition_count)

function _statcom_select_forward_guard_chart!(
    target_chart::AbstractVector{Bool},
    devices,
    positions,
)
    for position in positions
        1 <= position <= length(devices) || throw(BoundsError(devices, position))
    end
    for phase in 1:3
        candidates = [
            position for position in positions if
            ((position - 1) % 6) ÷ 2 + 1 == phase
        ]
        isempty(candidates) && continue
        gated = [
            position for position in candidates if position <= 6 &&
            devices[position].gate_driver.applied_on
        ]
        length(gated) <= 1 || throw(ArgumentError(
            "STATCOM forward guards contain multiple applied valves in phase $phase",
        ))
        selected = if length(gated) == 1
            only(gated)
        elseif length(candidates) == 1 && only(candidates) > 6
            only(candidates)
        else
            throw(ArgumentError(
                "STATCOM forward guards have no unique eligible conduction in phase $phase",
            ))
        end
        upper = 2 * phase - 1
        for other in (upper, upper + 1, upper + 6, upper + 7)
            target_chart[other] = (other == selected)
        end
    end
    return target_chart
end

function _statcom_apply_forward_guard_chart!(
    runtime,
    positions,
    time_s,
)
    devices = _statcom_devices(runtime)
    target_chart = Bool[device.closed for device in devices]
    _statcom_select_forward_guard_chart!(target_chart, devices, positions)
    return _complete_two_level_bridge_conduction_chart!(
        runtime.controlled_valves,
        runtime.freewheel_diodes,
        target_chart,
        time_s,
    )
end

function _statcom_check_forward_conduction_chart!(
    runtime,
    segment_endpoint,
)
    first_failure = nothing
    negative_holding_positions = Int[]
    positive_open_positions = Int[]
    for (index, device) in enumerate(_statcom_devices(runtime))
        forward_hold = Nonlinear.power_semiconductor_forward_extinction_residual(device)
        if forward_hold !== nothing && forward_hold < 0.0
            push!(negative_holding_positions, index)
            first_failure === nothing && (first_failure = DomainError(
                forward_hold,
                "STATCOM bridge position $index violates forward holding-current admissibility",
            ))
        end
        forward_turn_on = Nonlinear.power_semiconductor_forward_turn_on_residual(device)
        if forward_turn_on !== nothing && forward_turn_on > 0.0
            push!(positive_open_positions, index)
            first_failure === nothing && (first_failure = DomainError(
                forward_turn_on,
                "STATCOM bridge position $index violates natural forward turn-on admissibility",
            ))
        end
    end
    first_failure === nothing && return nothing
    hint = (;
        segment_endpoint_s=segment_endpoint,
        phase_current_a=Tuple(branch.i_last for branch in runtime.filter_branches),
        mapped_devices=deepcopy(_statcom_devices(runtime)),
        rejected_chart=Tuple(device.closed for device in _statcom_devices(runtime)),
        applied_gates=Tuple(valve.gate_driver.applied_on for valve in
            runtime.controlled_valves),
        negative_holding_positions=Tuple(negative_holding_positions),
        positive_open_positions=Tuple(positive_open_positions),
    )
    throw(STATCOMConductionChartMismatch(hint, first_failure))
end

function _statcom_apply_conduction_phase!(apply_phase!, runtime, time_s)
    devices = _statcom_devices(runtime)
    voltage = nonlinear_linear_system(runtime.network).v
    counts = ntuple(i -> devices[i].topology_transition_count, length(devices))
    terminal_voltages = ntuple(
        i -> Branches.branch_voltage(voltage, devices[i].a, devices[i].b),
        length(devices),
    )
    changed = apply_phase!()
    for index in eachindex(devices)
        device = devices[index]
        device.topology_transition_count == counts[index] && continue
        Nonlinear.reconstruct_power_semiconductor_boundary_state!(
            device,
            time_s,
            terminal_voltages[index],
        )
    end
    return changed
end

function _statcom_apply_boundary_conduction_chart!(
    runtime,
    phase_current_a,
    boundary_time_s;
    correction_hint=nothing,
    mapped_devices=nothing,
)
    return _statcom_apply_conduction_phase!(runtime, boundary_time_s) do
        if correction_hint === nothing
            _synchronize_two_level_bridge_conduction!(
                runtime.controlled_valves,
                runtime.freewheel_diodes,
                phase_current_a,
                boundary_time_s;
                mapped_devices,
            )
        else
            for position in correction_hint.negative_holding_positions
                1 <= position <= 12 || throw(BoundsError(1:12, position))
                correction_hint.rejected_chart[position] || throw(ArgumentError(
                    "two-level bridge holding correction requires an active recorded path",
                ))
            end
            excluded = hasproperty(correction_hint, :excluded_positions) ?
                correction_hint.excluded_positions : ()
            target_chart = Bool[
                correction_hint.rejected_chart[i] &&
                !(i in correction_hint.negative_holding_positions) &&
                !(i in excluded)
                for i in 1:12
            ]
            _statcom_select_forward_guard_chart!(
                target_chart,
                _statcom_devices(runtime),
                correction_hint.positive_open_positions,
            )
            for position in excluded
                1 <= position <= 12 || throw(BoundsError(1:12, position))
                target_chart[position] = false
            end
            _complete_two_level_bridge_conduction_chart!(
                runtime.controlled_valves,
                runtime.freewheel_diodes,
                target_chart,
                boundary_time_s,
            )
        end
    end
end

const _STATCOM_SUBTICK_MERGE_TOLERANCE_S = 1.0e-11

function _statcom_write_subtick_pwm_edge!(
    task,
    runtime,
    current_time::Float64,
    scheduler,
    high::Bool,
)
    high == task.gate_high && return false
    edge_index = task.edge_count + 1
    tick = floor(Int, (current_time - scheduler.origin_s) / scheduler.tick_s + 1.0e-9)
    task.write(runtime, high, current_time, edge_index)
    task.gate_high = high
    task.edge_count = edge_index
    task.last_edge_tick = tick
    if scheduler.retain_occurrences
        push!(
            task.occurrences,
            OVER16TimestepIntegration.PWMEdgeOccurrence(
                task.name,
                current_time,
                tick,
                high,
                task.cycle_count,
                task.last_requested_duty,
                task.last_quantized_duty,
            ),
        )
    end
    return true
end

function _statcom_fire_due_subtick_pwm_edges!(integrator, current_time::Float64, tolerance::Float64)
    runtime = integrator.runtime
    scheduler = integrator.scheduler
    fired = false
    for leg in eachindex(runtime.subtick_pwm_fall_time_s)
        t_fall = runtime.subtick_pwm_fall_time_s[leg]
        isfinite(t_fall) || continue
        if t_fall <= current_time + tolerance
            t_fall < current_time - tolerance && throw(ArgumentError(
                "STATCOM sub-tick PWM falling edge on leg $leg was missed before $current_time s",
            ))
            runtime.subtick_pwm_fall_time_s[leg] = Inf
            fired |= _statcom_write_subtick_pwm_edge!(
                integrator.pwm_tasks[leg],
                runtime,
                current_time,
                scheduler,
                false,
            )
        end
    end
    return fired
end

function _statcom_schedule_subtick_pwm_carriers!(integrator, current_time::Float64, prev_cycles)
    runtime = integrator.runtime
    scheduler = integrator.scheduler
    tick_s = scheduler.tick_s
    origin_s = scheduler.origin_s
    merge_tol = _STATCOM_SUBTICK_MERGE_TOLERANCE_S
    any_scheduled = false
    for leg in eachindex(integrator.pwm_tasks)
        task = integrator.pwm_tasks[leg]
        task.cycle_count > prev_cycles[leg] || continue
        any_scheduled = true
        d_req = task.last_requested_duty
        task.last_quantized_duty = d_req
        task.next_edge_tick = typemax(Int)
        carrier_period_s = task.carrier_period_ticks * tick_s
        if d_req <= 0.0
            _statcom_write_subtick_pwm_edge!(task, runtime, current_time, scheduler, false)
            runtime.subtick_pwm_fall_time_s[leg] = Inf
        elseif d_req >= 1.0
            _statcom_write_subtick_pwm_edge!(task, runtime, current_time, scheduler, true)
            runtime.subtick_pwm_fall_time_s[leg] = Inf
        else
            _statcom_write_subtick_pwm_edge!(task, runtime, current_time, scheduler, true)
            raw_fall_s = current_time + d_req * carrier_period_s
            nearest_grid_s = origin_s + round(Int, (raw_fall_s - origin_s) / tick_s) * tick_s
            snapped_fall_s = abs(raw_fall_s - nearest_grid_s) <= merge_tol ? nearest_grid_s : raw_fall_s
            if snapped_fall_s <= current_time + merge_tol
                _statcom_write_subtick_pwm_edge!(task, runtime, current_time, scheduler, false)
                runtime.subtick_pwm_fall_time_s[leg] = Inf
            elseif snapped_fall_s >= current_time + carrier_period_s - merge_tol
                runtime.subtick_pwm_fall_time_s[leg] = Inf
            else
                runtime.subtick_pwm_fall_time_s[leg] = snapped_fall_s
            end
        end
    end
    if any_scheduled
        dead_time_s = runtime.parameters.commutation_dead_time_s
        falls = runtime.subtick_pwm_fall_time_s
        n_legs = length(falls)
        for i in 1:n_legs, j in (i + 1):n_legs
            ti, tj = falls[i], falls[j]
            (isfinite(ti) && isfinite(tj)) || continue
            if abs(ti - tj) <= merge_tol
                falls[j] = ti
            elseif abs((ti + dead_time_s) - tj) <= merge_tol
                falls[j] = ti + dead_time_s
            elseif abs((tj + dead_time_s) - ti) <= merge_tol
                falls[i] = tj + dead_time_s
            end
        end
    end
    return nothing
end

function _statcom_next_subtick_event_time(
    runtime,
    current_time::Float64,
    endpoint_time_s::Float64,
    tolerance::Float64,
)
    runtime.subtick_pwm_enabled || return Inf
    next_time = Inf
    for t_fall in runtime.subtick_pwm_fall_time_s
        if isfinite(t_fall) && t_fall > current_time + tolerance && t_fall <= endpoint_time_s + tolerance
            next_time = min(next_time, min(t_fall, endpoint_time_s))
        end
    end
    for valve in runtime.controlled_valves
        driver = valve.gate_driver
        driver === nothing && continue
        driver.pending_state === nothing && continue
        t_pend = driver.pending_transition_time_s
        if isfinite(t_pend) && t_pend > current_time + tolerance && t_pend <= endpoint_time_s + tolerance
            next_time = min(next_time, min(t_pend, endpoint_time_s))
        end
    end
    return next_time
end

function _statcom_apply_boundary_prefix!(integrator, current_time)
    runtime = integrator.runtime
    tolerance = runtime.parameters.scheduler_tick_s * 1.0e-9
    previous_boundary_count = length(runtime.boundary_occurrences)
    _statcom_apply_conduction_phase!(runtime, current_time) do
        _apply_extended_vsc_boundaries!(integrator, current_time)
    end
    boundary_changed = length(runtime.boundary_occurrences) != previous_boundary_count
    command_changed = _statcom_apply_conduction_phase!(runtime, current_time) do
        _apply_statcom_commands!(runtime, current_time)
    end
    _advance_statcom_command_index!(runtime, current_time)
    _statcom_apply_conduction_phase!(runtime, current_time) do
        if runtime.subtick_pwm_enabled
            _statcom_fire_due_subtick_pwm_edges!(integrator, Float64(current_time), tolerance)
            prev_cycles = ntuple(leg -> integrator.pwm_tasks[leg].cycle_count, length(integrator.pwm_tasks))
            run_due_sampled_tasks!(integrator.scheduler, runtime, current_time)
            _statcom_schedule_subtick_pwm_carriers!(integrator, Float64(current_time), prev_cycles)
        else
            run_due_sampled_tasks!(integrator.scheduler, runtime, current_time)
        end
    end
    if runtime.subtick_pwm_enabled
        for valve in runtime.controlled_valves
            driver = valve.gate_driver
            if driver !== nothing && driver.pending_state !== nothing &&
               isfinite(driver.pending_transition_time_s) &&
               abs(driver.pending_transition_time_s - current_time) <= tolerance
                driver.pending_transition_time_s = Float64(current_time)
            end
        end
    end
    previous_applied = BitVector(
        valve.gate_driver.applied_on for valve in runtime.controlled_valves
    )
    _statcom_apply_conduction_phase!(runtime, current_time) do
        Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(
            runtime.bridge_topology,
            current_time;
            defer_conduction=true,
        )
    end
    gate_changed = previous_applied != BitVector(
        valve.gate_driver.applied_on for valve in runtime.controlled_valves
    )
    return (; boundary_changed, command_changed, gate_changed)
end

function _statcom_network_window!(
    integrator,
    start_time_s,
    endpoint_time_s;
    conduction_correction=nothing,
)
    runtime = integrator.runtime
    current_time = start_time_s
    tolerance = runtime.parameters.scheduler_tick_s * 1.0e-9
    step_energy_residual_j = 0.0
    correction_applied = false
    while current_time < endpoint_time_s - tolerance
        previous_stored_energy = _statcom_stored_energy(runtime)
        previous_semiconductor_dissipation =
            _statcom_semiconductor_dissipated_energy(runtime)
        previous_transformer_dissipation =
            _statcom_transformer_dissipated_energy(runtime)
        previous_device_companion = _statcom_device_companion_residual(runtime)
        previous_closed = BitVector(getfield.(_statcom_devices(runtime), :closed))
        previous_topology_transition_counts =
            _statcom_topology_transition_counts(runtime)
        (; boundary_changed, command_changed, gate_changed) =
            _statcom_apply_boundary_prefix!(integrator, current_time)
        task_time = next_sampled_task_time(
            integrator.scheduler,
            current_time,
            endpoint_time_s;
            tolerance_s=tolerance,
        )
        command_time = _statcom_next_command_time(
            runtime,
            current_time,
            endpoint_time_s,
        )
        boundary_time = _next_extended_vsc_boundary(
            runtime,
            current_time,
            endpoint_time_s,
        )
        subtick_time = _statcom_next_subtick_event_time(
            runtime,
            Float64(current_time),
            Float64(endpoint_time_s),
            tolerance,
        )
        segment_endpoint = min(
            endpoint_time_s,
            task_time,
            command_time,
            boundary_time,
            subtick_time,
        )
        segment_step = _vsc_series_segment_duration(
            runtime,
            current_time,
            segment_endpoint,
            start_time_s,
            endpoint_time_s,
            tolerance,
        )
        configured_step = runtime.study.specification.timing.fixed_step_s
        representation_tolerance = 64eps(Float64) * max(
            abs(segment_endpoint),
            abs(current_time),
            1.0,
        )
        segment_step > tolerance || throw(ArgumentError(
            "STATCOM scheduler produced a nonadvancing interval",
        ))
        accounting = STATCOMBalanceAccounting(runtime)
        correction_here = conduction_correction !== nothing &&
            segment_endpoint == conduction_correction.hint.segment_endpoint_s
        if correction_here
            current_gates = Tuple(valve.gate_driver.applied_on
                for valve in runtime.controlled_valves)
            current_gates == conduction_correction.hint.applied_gates ||
                throw(ArgumentError(
                    "STATCOM conduction correction changed its applied gate state",
                ))
            correction_applied = true
        end
        subtick_split = runtime.subtick_pwm_enabled &&
            segment_step < configured_step - representation_tolerance
        probe_runtime = nothing
        phase_current_for_selection_a = if correction_here
            conduction_correction.hint.phase_current_a
        elseif gate_changed
            probe_runtime = deepcopy(runtime)
            _statcom_apply_conduction_phase!(probe_runtime, current_time) do
                _synchronize_two_level_bridge_conduction!(
                    probe_runtime.controlled_valves,
                    probe_runtime.freewheel_diodes,
                    [branch.i_last for branch in probe_runtime.filter_branches],
                    current_time,
                )
            end
            probe = if subtick_split
                advance_nonlinear_step!(
                    probe_runtime.network,
                    segment_endpoint,
                    segment_step;
                    require_event_root_value=true,
                    directed_conduction_events=true,
                    discontinuity_treatment=:two_backward_euler_half_steps,
                    discontinuity_reason=:topology_change,
                    event_localized_trapezoidal=true,
                    defer_endpoint_gate_events=true,
                )
            else
                advance_nonlinear_step!(
                    probe_runtime.network,
                    segment_endpoint,
                    segment_step;
                    require_event_root_value=true,
                    directed_conduction_events=true,
                    discontinuity_treatment=:two_backward_euler_half_steps,
                    discontinuity_reason=:topology_change,
                    defer_endpoint_gate_events=true,
                )
            end
            probe.accepted || throw(something(probe.failure))
            [branch.i_last for branch in probe_runtime.filter_branches]
        else
            [branch.i_last for branch in runtime.filter_branches]
        end
        conduction_changed = _statcom_apply_boundary_conduction_chart!(
            runtime,
            phase_current_for_selection_a,
            current_time;
            correction_hint=correction_here ? conduction_correction.hint : nothing,
            mapped_devices=probe_runtime === nothing ? nothing :
                _statcom_devices(probe_runtime),
        )
        correction_here && Tuple(device.closed for device in
            _statcom_devices(runtime)) ==
            conduction_correction.hint.rejected_chart &&
            throw(conduction_correction.failure)
        if conduction_changed
            accepted_voltage = nonlinear_linear_system(runtime.network).v
            Branches.refresh_accepted_dependents!(
                runtime.bridge_topology,
                accepted_voltage,
                segment_step,
            )
        end
        endpoint_source_changed = _extended_vsc_source_boundary_at(
            runtime,
            segment_endpoint,
        )
        topology_changed = endpoint_source_changed || boundary_changed ||
            command_changed || gate_changed || conduction_changed ||
            (runtime.subtick_pwm_enabled && runtime.post_event_damping_pending) ||
            sampled_task_scheduler_last_run_invalidated_power(integrator.scheduler) ||
            _statcom_topology_transition_counts(runtime) !=
                previous_topology_transition_counts
        substep_obs = (system, time_s, substep_s,
            companion_method, substep_index) -> _observe_statcom_substep!(
            accounting,
            runtime,
            system,
            time_s,
            substep_s,
            companion_method,
            substep_index,
        )
        event_obs = (_system, time_s, _events) ->
            _rebase_statcom_balance_accounting!(accounting, runtime, time_s)
        result = if subtick_split
            advance_nonlinear_step!(
                runtime.network,
                segment_endpoint,
                segment_step;
                require_event_root_value=true,
                directed_conduction_events=true,
                discontinuity_treatment=topology_changed ?
                    :two_backward_euler_half_steps : :none,
                discontinuity_reason=topology_changed ? :topology_change : :none,
                declared_endpoint_jump=endpoint_source_changed,
                event_localized_trapezoidal=true,
                accepted_substep_observer=substep_obs,
                accepted_event_observer=event_obs,
                defer_endpoint_gate_events=true,
            )
        else
            advance_nonlinear_step!(
                runtime.network,
                segment_endpoint,
                segment_step;
                require_event_root_value=true,
                directed_conduction_events=true,
                discontinuity_treatment=topology_changed ?
                    :two_backward_euler_half_steps : :none,
                discontinuity_reason=topology_changed ? :topology_change : :none,
                declared_endpoint_jump=endpoint_source_changed,
                accepted_substep_observer=substep_obs,
                accepted_event_observer=event_obs,
                defer_endpoint_gate_events=true,
            )
        end
        result.accepted || throw(something(result.failure))
        _statcom_check_forward_conduction_chart!(
            runtime,
            segment_endpoint,
        )
        runtime.post_event_damping_pending =
            result.diagnostics.discontinuity_reason === :localized_event ||
            result.diagnostics.companion_method === :trapezoidal_boundary_event
        runtime.last_kcl_residual_a = result.diagnostics.maximum_kcl_residual_a
        final_semiconductor_dissipation =
            _statcom_semiconductor_dissipated_energy(runtime)
        final_transformer_dissipation =
            _statcom_transformer_dissipated_energy(runtime)
        dissipated_increment = accounting.resistive_dissipated_energy_j +
            (final_semiconductor_dissipation - previous_semiconductor_dissipation) +
            (final_transformer_dissipation - previous_transformer_dissipation)
        stored_change = _statcom_stored_energy(runtime) - previous_stored_energy
        device_companion_increment =
            _statcom_device_companion_residual(runtime) - previous_device_companion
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
        final_closed = BitVector(getfield.(_statcom_devices(runtime), :closed))
        for index in eachindex(final_closed)
            previous_closed[index] == final_closed[index] && continue
            push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
                segment_endpoint,
                final_closed[index] ? :forward_turn_on : :forward_extinction,
                index <= 6 ? Symbol("statcom_igbt_", index) :
                    Symbol("statcom_diode_", index - 6),
                true;
                message="accepted physical STATCOM bridge conduction transition",
            ))
        end
        current_time = segment_endpoint
    end
    conduction_correction !== nothing && !correction_applied && throw(
        ArgumentError("STATCOM conduction correction missed its physical boundary"),
    )
    runtime.time_s = endpoint_time_s
    return step_energy_residual_j
end

function _advance_switching_detailed_statcom!(integrator)
    integrator.failed && throw(ArgumentError(
        "STATCOM integrator is terminally failed: $(integrator.last_failure)",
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
        residual_j = 0.0
        conduction_correction = nothing
        visited_charts = Set{Tuple{Float64,NTuple{12,Bool},Tuple,Tuple}}()
        failed_holding_positions = Set{Int}()
        exclusion_endpoint_s = NaN
        cycle_completion_attempted = false
        for attempt in 1:125
            try
                residual_j = _statcom_network_window!(
                    integrator,
                    runtime.time_s,
                    endpoint;
                    conduction_correction,
                )
                break
            catch failure
                if failure isa STATCOMConductionChartMismatch && attempt < 125
                    chart = (
                        failure.hint.segment_endpoint_s,
                        failure.hint.rejected_chart,
                        failure.hint.negative_holding_positions,
                        failure.hint.positive_open_positions,
                    )
                    if failure.hint.segment_endpoint_s != exclusion_endpoint_s
                        empty!(failed_holding_positions)
                        exclusion_endpoint_s = failure.hint.segment_endpoint_s
                        cycle_completion_attempted = false
                    end
                    union!(failed_holding_positions,
                        failure.hint.negative_holding_positions)
                    repeated = chart in visited_charts
                    repeated && (cycle_completion_attempted ||
                        isempty(failed_holding_positions)) && throw(ArgumentError(
                        "STATCOM physical conduction active set cycled",
                    ))
                    hint = if repeated
                        cycle_completion_attempted = true
                        merge(failure.hint, (;
                            excluded_positions=Tuple(sort!(collect(
                                failed_holding_positions))),
                        ))
                    else
                        push!(visited_charts, chart)
                        failure.hint
                    end
                    conduction_correction = STATCOMConductionChartMismatch(
                        hint,
                        failure.failure,
                    )
                    restore_timestep_transaction!(integrator.transaction)
                    _restore_extended_vsc_task_states!(
                        integrator,
                        task_states,
                        occurrence_count,
                    )
                    integrator.recorder.write_index = recorder_index
                    begin_timestep_transaction!(integrator.transaction)
                    continue
                end
                failure isa STATCOMConductionChartMismatch &&
                    throw(failure.failure)
                rethrow()
            end
        end
        commit_timestep_transaction!(integrator.transaction)
        integrator.accepted_step_index = next_step
        integrator.completed = next_step == final_step
        _record_statcom_sample!(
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

function advance_switching_detailed_statcom!(
    integrator::STATCOMIntegrator,
    accepted_step_count::Integer=1,
)
    count = Int(accepted_step_count)
    count >= 0 || throw(ArgumentError(
        "STATCOM accepted-step count must be nonnegative",
    ))
    final_step = length(integrator.recorder.time_s) - 1
    count <= final_step - integrator.accepted_step_index || throw(ArgumentError(
        "STATCOM advancement exceeds its configured horizon",
    ))
    if count > 0 && integrator.runtime.subtick_pwm_enabled &&
       !_nonlinear_step_supports_event_localized_trapezoidal(integrator.runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :advance_facts_lcc_system,
            :facts_lcc_hvdc_systems,
        )
    end
    for _ in 1:count
        _advance_switching_detailed_statcom!(integrator) || throw(ArgumentError(
            "STATCOM stopped before the requested accepted-step boundary",
        ))
    end
    return integrator
end

function _switching_detailed_statcom_result(integrator)
    runtime = integrator.runtime
    study = runtime.study
    recorder = integrator.recorder
    measurement = _extended_vsc_measurement(runtime, runtime.time_s)
    source_current = _statcom_power(runtime).source_current_a
    dc_voltage = measurement.dc_link_voltage_v
    stored_energy = _statcom_stored_energy(runtime)
    transformer_flux = _phase_shifter_transformer_flux(
        runtime.coupling_transformer,
    )
    filter_flux = [branch.l * branch.i_last for branch in runtime.filter_branches]
    signature = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(runtime.time_s),
        repr(measurement.phase_voltage_v),
        repr(measurement.grid_current_a),
        repr(dc_voltage),
        join(Int.(getfield.(_statcom_devices(runtime), :closed)), ','),
        repr(runtime.held_command.angle_rad),
        repr(runtime.held_command.frequency_hz),
        string(integrator.accepted_step_index),
        string(length(runtime.events)),
    ), '\n')))
    extended_states = Nonlinear.power_semiconductor_extended_state.(
        _statcom_devices(runtime),
    )
    state = FACTSLCCSystems.FACTSLCCSystemState(
        runtime.time_s,
        vcat(collect(measurement.phase_voltage_v),
            collect(measurement.filter_voltage_v), dc_voltage),
        vcat(source_current, collect(measurement.grid_current_a),
            _statcom_dc_source_current(runtime)),
        BitVector(map(
            valve -> valve.gate_driver.commanded_on,
            runtime.controlled_valves,
        )),
        BitVector(map(
            valve -> valve.gate_driver.applied_on,
            runtime.controlled_valves,
        )),
        BitVector(getfield.(_statcom_devices(runtime), :closed)),
        [runtime.parameters.dc_link_capacitance_f * dc_voltage],
        vcat(filter_flux, transformer_flux),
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
        recorder.bus_voltage_v[:, recorded],
        study.vsc_parameters.frequency_hz;
        prefix=:ac_bus_voltage,
    )
    merge!(
        harmonic_metrics,
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.converter_current_a[:, recorded],
            study.vsc_parameters.frequency_hz;
            prefix=:converter_current,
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
        events=runtime.events,
        maximum_kcl_residual_a=maximum(recorder.kcl_residual_a),
        relative_charge_residual=runtime.maximum_relative_charge_residual,
        relative_flux_residual=runtime.maximum_relative_flux_residual,
        relative_energy_residual=abs(integrated_residual) / energy_scale,
        harmonic_metrics=harmonic_metrics,
        initialization=integrator.initialization_report,
    )
    return FACTSLCCSystems.SwitchingDetailedSTATCOMTrace(
        recorder.time_s,
        recorder.bus_voltage_v,
        recorder.converter_voltage_v,
        recorder.source_current_a,
        recorder.converter_current_a,
        recorder.dc_link_voltage_v,
        recorder.dc_source_current_a,
        recorder.dc_link_current_a,
        recorder.dc_link_energy_j,
        recorder.requested_gate_state,
        recorder.applied_gate_state,
        recorder.controlled_conducting_state,
        recorder.diode_conducting_state,
        recorder.active_power_w,
        recorder.reactive_power_var,
        recorder.controller_angle_rad,
        recorder.controller_frequency_hz,
        recorder.stored_energy_j,
        recorder.semiconductor_loss_w,
        recorder.kcl_residual_a,
        recorder.energy_residual_w,
        result,
    )
end

function execute_switching_detailed_statcom!(integrator::STATCOMIntegrator)
    if !integrator.completed && integrator.runtime.subtick_pwm_enabled &&
       !_nonlinear_step_supports_event_localized_trapezoidal(integrator.runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :execute_facts_lcc_system,
            :facts_lcc_hvdc_systems,
        )
    end
    while _advance_switching_detailed_statcom!(integrator)
    end
    return _switching_detailed_statcom_result(integrator)
end
