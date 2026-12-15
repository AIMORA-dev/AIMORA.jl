mutable struct SharedDCVSCFACTSUnitRuntime{P,R,C,M,H,N,T,L,V,D,K,X,B}
    identity::Symbol
    placement::FACTSLCCSystems.VSCFACTSPlacement
    line_index::Int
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
    filter_branches::K
    transformer::X
    line_branches::B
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
    dispatch_count::Int
    measurement_count::Int
    subtick_pwm_enabled::Bool
    subtick_pwm_fall_time_s::Vector{Float64}
end

mutable struct SharedDCVSCFACTSRuntime{S,N,U,F,G,B,Q,E}
    study::S
    network::N
    units::U
    dc_link_capacitor::F
    grid_sources::G
    line_load_branches::B
    dc_source::Q
    dc_ground_references::E
    dc_positive_node::Int
    dc_negative_node::Int
    sending_nodes::NTuple{3,Int}
    receiving_nodes::Tuple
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

mutable struct SharedDCVSCFACTSBalanceAccounting{P,C}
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

mutable struct SharedDCVSCFACTSRecorder
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Array{Float64,3}
    injected_voltage_v::Array{Float64,3}
    converter_voltage_v::Array{Float64,3}
    source_current_a::Matrix{Float64}
    line_current_a::Array{Float64,3}
    converter_current_a::Array{Float64,3}
    dc_link_voltage_v::Vector{Float64}
    dc_source_current_a::Vector{Float64}
    dc_link_current_a::Vector{Float64}
    dc_link_energy_j::Vector{Float64}
    requested_gate_state::BitArray{3}
    applied_gate_state::BitArray{3}
    controlled_conducting_state::BitArray{3}
    diode_conducting_state::BitArray{3}
    line_active_power_w::Matrix{Float64}
    line_reactive_power_var::Matrix{Float64}
    converter_active_power_w::Matrix{Float64}
    converter_reactive_power_var::Matrix{Float64}
    controller_angle_rad::Matrix{Float64}
    controller_frequency_hz::Matrix{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    write_index::Int
end

mutable struct SharedDCVSCFACTSIntegrator{R,S,T,C,P}
    runtime::R
    schedulers::S
    transaction::T
    controller_tasks::C
    pwm_tasks::P
    recorder::SharedDCVSCFACTSRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{
        Nothing,
        FACTSLCCSystems.FACTSLCCInitializationReport,
    }
end

function SharedDCVSCFACTSRecorder(unit_count, line_count, sample_count)
    units = Int(unit_count)
    lines = Int(line_count)
    samples = Int(sample_count)
    units == 2 || throw(ArgumentError(
        "shared-DC VSC FACTS recorder requires exactly two converter units",
    ))
    1 <= lines <= 2 || throw(ArgumentError(
        "shared-DC VSC FACTS recorder requires one or two physical lines",
    ))
    samples > 1 || throw(ArgumentError(
        "shared-DC VSC FACTS recorder requires at least two samples",
    ))
    return SharedDCVSCFACTSRecorder(
        zeros(samples),
        zeros(3, samples),
        zeros(3, lines, samples),
        zeros(3, lines, samples),
        zeros(3, units, samples),
        zeros(3, samples),
        zeros(3, lines, samples),
        zeros(3, units, samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        falses(6, units, samples),
        falses(6, units, samples),
        falses(6, units, samples),
        falses(6, units, samples),
        zeros(lines, samples),
        zeros(lines, samples),
        zeros(units, samples),
        zeros(units, samples),
        zeros(units, samples),
        zeros(units, samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        zeros(samples),
        0,
    )
end

_shared_dc_vsc_facts_linear_system(runtime) = nonlinear_linear_system(runtime.network)
_shared_dc_vsc_facts_unit_devices(unit) =
    (unit.controlled_valves..., unit.freewheel_diodes...)

function _shared_dc_vsc_facts_source_values(runtime, time_s)
    return [
        _extended_vsc_grid_source_voltage(source, Float64(time_s))
        for source in runtime.grid_sources
    ]
end

function _shared_dc_vsc_facts_source_current(runtime, phase, time_s)
    source = runtime.grid_sources[phase]
    _extended_vsc_grid_source_connected(source, Float64(time_s)) || return 0.0
    sending_voltage = _shared_dc_vsc_facts_linear_system(runtime).v[
        runtime.sending_nodes[phase]
    ]
    return (_extended_vsc_grid_source_voltage(source, Float64(time_s)) -
        sending_voltage) / source.resistance_ohm
end

function _shared_dc_vsc_facts_dc_source_current(runtime)
    parameters = runtime.units[1].parameters
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    voltage = linear.v[runtime.dc_positive_node] - linear.v[runtime.dc_negative_node]
    return (parameters.dc_source_voltage_v - voltage) /
        parameters.dc_source_resistance_ohm
end

function _shared_dc_vsc_facts_shunt_current(unit)
    terminal_current = unit.transformer.accepted_state.terminal_current_a
    return ntuple(phase -> -terminal_current[phase + 3], 3)
end

function _extended_vsc_measurement(
    unit::SharedDCVSCFACTSUnitRuntime,
    time_s,
)
    linear = _shared_dc_vsc_facts_linear_system(unit)
    sending_voltage = ntuple(phase -> linear.v[unit.sending_nodes[phase]], 3)
    converter_voltage = ntuple(
        phase -> linear.v[unit.transformer_converter_nodes[phase]],
        3,
    )
    converter_current = ntuple(
        phase -> unit.filter_branches[phase].i_last,
        3,
    )
    grid_current = unit.placement === FACTSLCCSystems.ShuntVSCFACTSPlacement ?
        _shared_dc_vsc_facts_shunt_current(unit) :
        converter_current
    dc_voltage = linear.v[unit.dc_positive_node] - linear.v[unit.dc_negative_node]
    return SwitchDetailedVSC.ExtendedVSCMeasurement(
        sending_voltage,
        converter_current,
        grid_current,
        converter_voltage,
        0.0,
        dc_voltage,
        Float64(time_s),
    )
end

function _shared_dc_vsc_facts_transformer_stored_energy(runtime)
    return sum(runtime.units; init=0.0) do unit
        _phase_shifter_transformer_stored_energy(unit.transformer)
    end
end

function _shared_dc_vsc_facts_transformer_dissipated_energy(runtime)
    return sum(runtime.units; init=0.0) do unit
        _phase_shifter_transformer_dissipated_energy(unit.transformer)
    end
end

function _shared_dc_vsc_facts_semiconductor_dissipated_energy(runtime)
    return sum(runtime.units; init=0.0) do unit
        sum(_shared_dc_vsc_facts_unit_devices(unit); init=0.0) do valve
            valve.semiconductor_dissipated_energy_j + valve.snubber.dissipated_energy_j
        end
    end
end

function _shared_dc_vsc_facts_semiconductor_loss(runtime)
    return sum(runtime.units; init=0.0) do unit
        sum(_shared_dc_vsc_facts_unit_devices(unit); init=0.0) do valve
            valve.last_semiconductor_loss_w + valve.snubber.last_resistor_loss_w
        end
    end
end

function _shared_dc_vsc_facts_device_companion_residual(runtime)
    return sum(runtime.units; init=0.0) do unit
        sum(_shared_dc_vsc_facts_unit_devices(unit); init=0.0) do valve
            Nonlinear._power_semiconductor_companion_energy_residual_j(valve)
        end
    end
end

function _shared_dc_vsc_facts_inductor_branches(runtime)
    branches = Branches.SeriesRLBranch[]
    for unit in runtime.units
        append!(branches, unit.filter_branches)
    end
    for line in runtime.line_load_branches
        append!(branches, line)
    end
    return branches
end

function _shared_dc_vsc_facts_stored_energy(runtime)
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    parameters = runtime.units[1].parameters
    dc_voltage = linear.v[runtime.dc_positive_node] - linear.v[runtime.dc_negative_node]
    energy = 0.5 * parameters.dc_link_capacitance_f * dc_voltage^2
    energy += sum(_shared_dc_vsc_facts_inductor_branches(runtime); init=0.0) do branch
        0.5 * branch.l * branch.i_last^2
    end
    energy += _shared_dc_vsc_facts_transformer_stored_energy(runtime)
    return energy + sum(runtime.units; init=0.0) do unit
        sum(_shared_dc_vsc_facts_unit_devices(unit); init=0.0) do valve
            terminal = Nonlinear.power_semiconductor_terminal_state(valve)
            extended = Nonlinear.power_semiconductor_extended_state(valve)
            terminal.snubber_capacitor_energy_j + extended.junction_stored_energy_j
        end
    end
end

function _shared_dc_vsc_facts_power(runtime, time_s=runtime.time_s)
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    source_voltage = _shared_dc_vsc_facts_source_values(runtime, time_s)
    source_current = [
        _shared_dc_vsc_facts_source_current(runtime, phase, time_s) for phase in 1:3
    ]
    dc_current = _shared_dc_vsc_facts_dc_source_current(runtime)
    parameters = runtime.units[1].parameters
    load_loss = sum(runtime.line_load_branches; init=0.0) do line
        sum(line; init=0.0) do branch
            branch.r * branch.i_last^2
        end
    end
    filter_loss = sum(runtime.units; init=0.0) do unit
        sum(unit.filter_branches; init=0.0) do branch
            branch.r * branch.i_last^2
        end
    end
    dc_bleed_loss = sum(runtime.dc_ground_references; init=0.0) do branch
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        branch.g * voltage^2
    end
    return (
        external_w=dot(source_voltage, source_current) +
            parameters.dc_source_voltage_v * dc_current,
        resistive_loss_w=runtime.study.source_resistance_ohm *
            sum(abs2, source_current) +
            parameters.dc_source_resistance_ohm * dc_current^2 +
            load_loss + filter_loss + dc_bleed_loss,
        source_current_a=source_current,
        dc_source_current_a=dc_current,
    )
end

function _shared_dc_vsc_facts_companion(runtime)
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    cap = runtime.dc_link_capacitor
    dc_voltage = Branches.branch_voltage(linear.v, cap.a, cap.b)
    linear_terminal_power_w = dc_voltage * cap.i_last
    linear_dissipated_power_w = 0.0
    linear_stored_energy_j = 0.5 * cap.c * dc_voltage^2
    for branch in _shared_dc_vsc_facts_inductor_branches(runtime)
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        current = branch.i_last
        linear_terminal_power_w += voltage * current
        linear_dissipated_power_w += branch.r * current^2
        linear_stored_energy_j += 0.5 * branch.l * current^2
    end
    transformer_terminal_power_w = 0.0
    transformer_stored_energy_j = 0.0
    transformer_dissipated_energy_j = 0.0
    for unit in runtime.units
        xfmr = unit.transformer
        state = xfmr.accepted_state
        transformer_terminal_power_w += dot(state.terminal_voltage_v, state.terminal_current_a)
        transformer_stored_energy_j += _phase_shifter_transformer_stored_energy(xfmr)
        transformer_dissipated_energy_j += _phase_shifter_transformer_dissipated_energy(xfmr)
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

function _shared_dc_vsc_facts_inductor_state(runtime)
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    branches = _shared_dc_vsc_facts_inductor_branches(runtime)
    flux = Float64[branch.l * branch.i_last for branch in branches]
    voltage = Float64[
        Branches.branch_voltage(linear.v, branch.a, branch.b) -
            branch.r * branch.i_last for branch in branches
    ]
    return flux, voltage
end

function SharedDCVSCFACTSBalanceAccounting(runtime)
    flux, voltage = _shared_dc_vsc_facts_inductor_state(runtime)
    dc_voltage = Branches.branch_voltage(
        _shared_dc_vsc_facts_linear_system(runtime).v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    return SharedDCVSCFACTSBalanceAccounting(
        _shared_dc_vsc_facts_power(runtime),
        _shared_dc_vsc_facts_companion(runtime),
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

function _observe_shared_dc_vsc_facts_substep!(
    accounting::SharedDCVSCFACTSBalanceAccounting,
    runtime,
    _system,
    time_s,
    step_s,
    companion_method,
    _substep_index,
)
    final_power = _shared_dc_vsc_facts_power(runtime, time_s)
    final_companion = _shared_dc_vsc_facts_companion(runtime)
    final_flux, final_voltage = _shared_dc_vsc_facts_inductor_state(runtime)
    dc_voltage = Branches.branch_voltage(
        _shared_dc_vsc_facts_linear_system(runtime).v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    final_charge = runtime.dc_link_capacitor.c * dc_voltage
    final_dc_current = runtime.dc_link_capacitor.i_last
    weight = companion_method === Branches.TrapezoidalCompanion ? 0.5 :
        companion_method === Branches.BackwardEulerCompanion ? 1.0 :
        throw(ArgumentError("shared-DC VSC FACTS received an unknown companion method"))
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

function _rebase_shared_dc_vsc_facts_balance_accounting!(
    accounting::SharedDCVSCFACTSBalanceAccounting,
    runtime,
    time_s::Float64,
)
    accounting.previous_power = _shared_dc_vsc_facts_power(runtime, time_s)
    accounting.previous_companion = _shared_dc_vsc_facts_companion(runtime)
    flux, voltage = _shared_dc_vsc_facts_inductor_state(runtime)
    copyto!(accounting.previous_inductor_flux_wb, flux)
    copyto!(accounting.previous_inductor_voltage_v, voltage)
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    dc_voltage = Branches.branch_voltage(
        linear.v,
        runtime.dc_link_capacitor.a,
        runtime.dc_link_capacitor.b,
    )
    accounting.previous_dc_charge_c = runtime.dc_link_capacitor.c * dc_voltage
    accounting.previous_dc_current_a = runtime.dc_link_capacitor.i_last
    return nothing
end

function _shared_dc_vsc_facts_line_data(study::FACTSLCCSystems.SwitchingDetailedUPFCStudy)
    return ((study.load_resistance_ohm, study.load_inductance_h),)
end

function _shared_dc_vsc_facts_line_data(study::FACTSLCCSystems.SwitchingDetailedIPFCStudy)
    return ntuple(2) do line
        (study.line_load_resistance_ohm[line], study.line_load_inductance_h[line])
    end
end

_shared_dc_vsc_facts_line_count(study) =
    length(_shared_dc_vsc_facts_line_data(study))

function _shared_dc_vsc_facts_network_scales(
    parameters,
    node_count,
    dc_positive_node,
    dc_negative_node,
    pole_nodes,
    sending_nodes,
    receiving_nodes,
)
    grid_voltage = parameters.grid_line_line_rms_v
    rated_ac_current = parameters.rated_power_va / (sqrt(3.0) * grid_voltage)
    node_voltage = fill(grid_voltage, node_count)
    node_current = fill(parameters.current_limit_a, node_count)
    node_voltage[[dc_positive_node, dc_negative_node]] .=
        parameters.dc_source_voltage_v
    for nodes in pole_nodes
        node_voltage[collect(nodes)] .= parameters.dc_source_voltage_v
    end
    node_current[collect(sending_nodes)] .= rated_ac_current
    for nodes in receiving_nodes
        node_current[collect(nodes)] .= rated_ac_current
    end
    return NonlinearNetworkScales(
        node_voltage,
        node_current,
        Float64[],
        Float64[],
    )
end

_shared_dc_vsc_facts_unit_line_indices(
    ::FACTSLCCSystems.SwitchingDetailedUPFCStudy,
) = (0, 1)

_shared_dc_vsc_facts_unit_line_indices(
    ::FACTSLCCSystems.SwitchingDetailedIPFCStudy,
) = (1, 2)

function _seed_shared_dc_vsc_facts(study; subtick_pwm_enabled::Bool=false)
    unit_definitions = study.units
    unit_count = length(unit_definitions)
    unit_count == 2 || throw(ArgumentError(
        "shared-DC VSC FACTS execution requires exactly two converter units",
    ))
    line_count = _shared_dc_vsc_facts_line_count(study)
    first_parameters = unit_definitions[1].vsc_parameters
    for unit in unit_definitions[2:end]
        parameters = unit.vsc_parameters
        all(field -> isapprox(getfield(parameters, field),
                getfield(first_parameters, field); atol=0.0, rtol=16eps(Float64)), (
            :dc_source_voltage_v,
            :dc_source_resistance_ohm,
            :dc_link_capacitance_f,
        )) || throw(ArgumentError(
            "shared-DC VSC FACTS units must bind one exact DC source and capacitor",
        ))
    end
    dc_positive_node = 1
    dc_negative_node = 2
    next_node = 3
    pole_nodes = Vector{NTuple{3,Int}}(undef, unit_count)
    converter_nodes = Vector{NTuple{3,Int}}(undef, unit_count)
    for unit_index in 1:unit_count
        pole_nodes[unit_index] = ntuple(phase -> next_node + phase - 1, 3)
        next_node += 3
        converter_nodes[unit_index] = ntuple(phase -> next_node + phase - 1, 3)
        next_node += 3
    end
    sending_nodes = ntuple(phase -> next_node + phase - 1, 3)
    next_node += 3
    receiving_nodes = ntuple(line_count) do _line
        nodes = ntuple(phase -> next_node + phase - 1, 3)
        next_node += 3
        nodes
    end
    node_count = next_node - 1
    line_indices = _shared_dc_vsc_facts_unit_line_indices(study)
    component_records = map(1:unit_count) do unit_index
        definition = unit_definitions[unit_index]
        parameters = definition.vsc_parameters
        descriptor = BridgeTopologies.two_level_bridge_topology(
            collect(pole_nodes[unit_index]),
            dc_positive_node,
            dc_negative_node,
        )
        turn_off_model = Nonlinear.exponential_turn_off_tail_superposition(definition.detailed_semiconductor.provenance)
        controlled = ntuple(6) do index
            _switching_detailed_converter_controlled_valve(
                definition.detailed_semiconductor,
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
                definition.detailed_semiconductor,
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
        filters = ntuple(3) do phase
            Branches.SeriesRLBranch(
                pole_nodes[unit_index][phase],
                converter_nodes[unit_index][phase],
                parameters.filter.converter_resistance_ohm,
                parameters.filter.converter_inductance_h,
            )
        end
        line_index = line_indices[unit_index]
        transformer_nodes = definition.placement ===
            FACTSLCCSystems.ShuntVSCFACTSPlacement ?
            [converter_nodes[unit_index]..., sending_nodes...] :
            [converter_nodes[unit_index]..., sending_nodes...,
                receiving_nodes[line_index]...]
        transformer = TransformerApparatus.transformer_apparatus_runtime(
            definition.transformer,
            transformer_nodes,
        )
        return (
            definition,
            line_index,
            topology,
            legs,
            controlled,
            diodes,
            filters,
            transformer,
        )
    end
    dc_link_capacitor = Branches.CapacitorBranch(
        dc_positive_node,
        dc_negative_node,
        first_parameters.dc_link_capacitance_f,
        0.0,
        first_parameters.dc_source_voltage_v,
        0.0,
    )
    grid_sources = ntuple(3) do phase
        ExtendedVSCGridSource(
            sending_nodes[phase],
            0,
            phase,
            study.source_resistance_ohm,
            first_parameters,
        )
    end
    line_data = _shared_dc_vsc_facts_line_data(study)
    line_load_branches = ntuple(line_count) do line
        resistance, inductance = line_data[line]
        ntuple(3) do phase
            Branches.SeriesRLBranch(
                receiving_nodes[line][phase],
                0,
                resistance,
                inductance,
            )
        end
    end
    dc_source = Branches.TwoTerminalTheveninSource(
        dc_positive_node,
        dc_negative_node,
        inv(first_parameters.dc_source_resistance_ohm),
        ConstantDCVoltageSignal(first_parameters.dc_source_voltage_v),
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
    linear_elements = Any[]
    append!(linear_elements, getindex.(component_records, 3))
    push!(linear_elements, dc_link_capacitor)
    for record in component_records
        append!(linear_elements, record[7])
    end
    append!(linear_elements, grid_sources)
    for line in line_load_branches
        append!(linear_elements, line)
    end
    push!(linear_elements, dc_source)
    append!(linear_elements, dc_ground_references)
    linear = Nodal.NodalSystem(node_count, linear_elements)
    linear.v[dc_positive_node] = 0.5 * first_parameters.dc_source_voltage_v
    linear.v[dc_negative_node] = -0.5 * first_parameters.dc_source_voltage_v
    source_voltage = [
        _extended_vsc_grid_source_voltage(source, study.start_time_s)
        for source in grid_sources
    ]
    linear.v[collect(sending_nodes)] .= source_voltage
    for line in 1:line_count
        linear.v[collect(receiving_nodes[line])] .= source_voltage
    end
    nonlinear_elements = Any[]
    for (unit_index, record) in enumerate(component_records)
        definition, line_index, _topology, _legs, controlled, diodes,
            _filters, transformer = record
        initial_voltage = definition.transformer.initial_node_voltage_v
        tolerance = 256eps(Float64) * max(
            study.source_phase_peak_voltage_v,
            maximum(abs, initial_voltage; init=0.0),
            1.0,
        )
        maximum(abs, initial_voltage[4:6] - source_voltage) <= tolerance ||
            throw(ArgumentError(
                "shared-DC VSC FACTS transformer sending terminals disagree with the source initial voltage",
            ))
        linear.v[collect(converter_nodes[unit_index])] .= initial_voltage[1:3]
        linear.v[collect(pole_nodes[unit_index])] .= initial_voltage[1:3]
        if definition.placement === FACTSLCCSystems.SeriesVSCFACTSPlacement
            linear.v[collect(receiving_nodes[line_index])] .= initial_voltage[7:9]
        end
        for valve in (controlled..., diodes...)
            Nonlinear.initialize_power_semiconductor_junction_state!(
                valve,
                Branches.branch_voltage(linear.v, valve.a, valve.b),
            )
        end
        append!(nonlinear_elements, (controlled..., diodes..., transformer))
    end
    network = NonlinearNodalSystem(
        linear,
        Tuple(nonlinear_elements);
        scales=_shared_dc_vsc_facts_network_scales(
            first_parameters,
            node_count,
            dc_positive_node,
            dc_negative_node,
            pole_nodes,
            sending_nodes,
            receiving_nodes,
        ),
    )
    units = ntuple(unit_count) do unit_index
        definition, line_index, topology, legs, controlled, diodes, filters,
            transformer = component_records[unit_index]
        parameters = definition.vsc_parameters
        initial_voltage = definition.transformer.initial_node_voltage_v
        measurement = SwitchDetailedVSC.ExtendedVSCMeasurement(
            Tuple(source_voltage),
            (0.0, 0.0, 0.0),
            (0.0, 0.0, 0.0),
            Tuple(initial_voltage[1:3]),
            0.0,
            first_parameters.dc_source_voltage_v,
            study.start_time_s,
        )
        line_branches = line_index == 0 ? line_load_branches[1] :
            line_load_branches[line_index]
        receiving = line_index == 0 ? sending_nodes : receiving_nodes[line_index]
        SharedDCVSCFACTSUnitRuntime(
            definition.identity,
            definition.placement,
            line_index,
            parameters,
            definition.plant_request,
            definition.plant_request,
            SwitchDetailedVSC.ExtendedVSCControlState(parameters),
            measurement,
            _extended_vsc_initial_command(parameters),
            network,
            topology,
            legs,
            controlled,
            diodes,
            filters,
            transformer,
            line_branches,
            dc_positive_node,
            dc_negative_node,
            pole_nodes[unit_index],
            converter_nodes[unit_index],
            sending_nodes,
            receiving,
            ExtendedVSCProtectionState(Inf, Inf, false, 0, 0),
            _extended_vsc_boundary_plan(parameters),
            ExtendedVSCBoundaryOccurrence[],
            1,
            0,
            0,
            subtick_pwm_enabled,
            fill(Inf, length(legs)),
        )
    end
    return SharedDCVSCFACTSRuntime(
        study,
        network,
        units,
        dc_link_capacitor,
        grid_sources,
        line_load_branches,
        dc_source,
        dc_ground_references,
        dc_positive_node,
        dc_negative_node,
        sending_nodes,
        receiving_nodes,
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

function _apply_shared_dc_vsc_facts_boundaries!(unit, time_s)
    tolerance = 64eps(Float64) * max(1.0, abs(time_s))
    changed = false
    while unit.next_boundary_index <= length(unit.boundary_plan)
        name, boundary_time, topology_invalidating =
            unit.boundary_plan[unit.next_boundary_index]
        boundary_time > time_s + tolerance && break
        boundary_time < time_s - tolerance && throw(ArgumentError(
            "shared-DC VSC FACTS boundary $name was missed before $time_s s",
        ))
        if name === :commanded_block
            changed |= _extended_vsc_block!(unit, time_s, name)
            fill!(unit.subtick_pwm_fall_time_s, Inf)
        elseif name === :commanded_restart
            changed |= _extended_vsc_restart!(unit, time_s, name)
        else
            _extended_vsc_record_boundary!(
                unit,
                name,
                time_s,
                topology_invalidating,
            )
            changed |= topology_invalidating
        end
        unit.next_boundary_index += 1
    end
    return changed
end

function _next_shared_dc_vsc_facts_boundary(unit, current_time_s, endpoint_time_s)
    unit.next_boundary_index <= length(unit.boundary_plan) || return Inf
    boundary_time = unit.boundary_plan[unit.next_boundary_index][2]
    boundary_time < current_time_s - unit.parameters.scheduler_tick_s * 1.0e-9 &&
        throw(ArgumentError(
            "shared-DC VSC FACTS boundary precedes the active interval",
        ))
    return boundary_time <= endpoint_time_s ? boundary_time : Inf
end

function _record_shared_dc_vsc_facts_sample!(recorder, runtime, index, residual_w)
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    sending = [linear.v[node] for node in runtime.sending_nodes]
    source_current = [
        _shared_dc_vsc_facts_source_current(runtime, phase, runtime.time_s)
        for phase in 1:3
    ]
    recorder.time_s[index] = runtime.time_s
    recorder.sending_voltage_v[:, index] .= sending
    recorder.source_current_a[:, index] .= source_current
    for line in eachindex(runtime.receiving_nodes)
        receiving = [linear.v[node] for node in runtime.receiving_nodes[line]]
        line_current = [
            branch.i_last for branch in runtime.line_load_branches[line]
        ]
        recorder.receiving_voltage_v[:, line, index] .= receiving
        recorder.injected_voltage_v[:, line, index] .= sending .- receiving
        recorder.line_current_a[:, line, index] .= line_current
        power = SwitchDetailedVSC.instantaneous_three_phase_power(
            Tuple(receiving),
            Tuple(line_current),
            runtime.units[1].held_command.angle_rad,
        )
        recorder.line_active_power_w[line, index] = power.active_w
        recorder.line_reactive_power_var[line, index] = power.reactive_var
    end
    for (unit_index, unit) in enumerate(runtime.units)
        measurement = _extended_vsc_measurement(unit, runtime.time_s)
        recorder.converter_voltage_v[:, unit_index, index] .=
            measurement.filter_voltage_v
        recorder.converter_current_a[:, unit_index, index] .=
            measurement.converter_current_a
        for device_index in 1:6
            controlled = unit.controlled_valves[device_index]
            diode = unit.freewheel_diodes[device_index]
            recorder.requested_gate_state[device_index, unit_index, index] =
                controlled.gate_driver.commanded_on
            recorder.applied_gate_state[device_index, unit_index, index] =
                controlled.gate_driver.applied_on
            recorder.controlled_conducting_state[device_index, unit_index, index] =
                controlled.closed
            recorder.diode_conducting_state[device_index, unit_index, index] = diode.closed
        end
        converter_power = if unit.placement ===
            FACTSLCCSystems.ShuntVSCFACTSPlacement
            SwitchDetailedVSC.instantaneous_three_phase_power(
                measurement.phase_voltage_v,
                measurement.grid_current_a,
                unit.held_command.angle_rad,
            )
        else
            injected = Tuple(recorder.injected_voltage_v[:, unit.line_index, index])
            line_current = Tuple(
                recorder.line_current_a[:, unit.line_index, index],
            )
            SwitchDetailedVSC.instantaneous_three_phase_power(
                injected,
                line_current,
                unit.held_command.angle_rad,
            )
        end
        recorder.converter_active_power_w[unit_index, index] = converter_power.active_w
        recorder.converter_reactive_power_var[unit_index, index] =
            converter_power.reactive_var
        recorder.controller_angle_rad[unit_index, index] = unit.held_command.angle_rad
        recorder.controller_frequency_hz[unit_index, index] =
            unit.held_command.frequency_hz
    end
    dc_voltage = linear.v[runtime.dc_positive_node] - linear.v[runtime.dc_negative_node]
    parameters = runtime.units[1].parameters
    recorder.dc_link_voltage_v[index] = dc_voltage
    recorder.dc_source_current_a[index] = _shared_dc_vsc_facts_dc_source_current(runtime)
    recorder.dc_link_current_a[index] = runtime.dc_link_capacitor.i_last
    recorder.dc_link_energy_j[index] =
        0.5 * parameters.dc_link_capacitance_f * dc_voltage^2
    recorder.stored_energy_j[index] = _shared_dc_vsc_facts_stored_energy(runtime)
    recorder.semiconductor_loss_w[index] =
        _shared_dc_vsc_facts_semiconductor_loss(runtime)
    recorder.kcl_residual_a[index] = runtime.last_kcl_residual_a
    recorder.energy_residual_w[index] = residual_w
    recorder.write_index = index
    return recorder
end

function _vsc_unit_fire_due_subtick_pwm_edges!(
    unit,
    scheduler,
    unit_pwm_tasks,
    current_time::Float64,
    tolerance::Float64,
)
    merge_tol = max(tolerance, _STATCOM_SUBTICK_MERGE_TOLERANCE_S)
    fired = false
    for leg in eachindex(unit.subtick_pwm_fall_time_s)
        t_fall = unit.subtick_pwm_fall_time_s[leg]
        isfinite(t_fall) || continue
        if t_fall <= current_time + merge_tol
            t_fall < current_time - merge_tol && throw(ArgumentError(
                "VSC unit $(unit.identity) sub-tick PWM falling edge on leg $leg was missed before $current_time s",
            ))
            unit.subtick_pwm_fall_time_s[leg] = Inf
            fired |= _statcom_write_subtick_pwm_edge!(
                unit_pwm_tasks[leg],
                unit,
                current_time,
                scheduler,
                false,
            )
        end
    end
    return fired
end

function _vsc_unit_schedule_subtick_pwm_carriers!(
    unit,
    scheduler,
    unit_pwm_tasks,
    current_time::Float64,
    prev_cycles,
)
    tick_s = scheduler.tick_s
    origin_s = scheduler.origin_s
    merge_tol = _STATCOM_SUBTICK_MERGE_TOLERANCE_S
    any_scheduled = false
    for leg in eachindex(unit_pwm_tasks)
        task = unit_pwm_tasks[leg]
        task.cycle_count > prev_cycles[leg] || continue
        d_req = task.last_requested_duty
        task.last_quantized_duty = d_req
        task.next_edge_tick = typemax(Int)
        if unit.bridge_topology.blocked
            unit.subtick_pwm_fall_time_s[leg] = Inf
            continue
        end
        any_scheduled = true
        carrier_period_s = task.carrier_period_ticks * tick_s
        if d_req <= 0.0
            _statcom_write_subtick_pwm_edge!(task, unit, current_time, scheduler, false)
            unit.subtick_pwm_fall_time_s[leg] = Inf
        elseif d_req >= 1.0
            _statcom_write_subtick_pwm_edge!(task, unit, current_time, scheduler, true)
            unit.subtick_pwm_fall_time_s[leg] = Inf
        else
            _statcom_write_subtick_pwm_edge!(task, unit, current_time, scheduler, true)
            raw_fall_s = current_time + d_req * carrier_period_s
            nearest_grid_s = origin_s + round(Int, (raw_fall_s - origin_s) / tick_s) * tick_s
            snapped_fall_s = abs(raw_fall_s - nearest_grid_s) <= merge_tol ? nearest_grid_s : raw_fall_s
            if snapped_fall_s <= current_time + merge_tol
                _statcom_write_subtick_pwm_edge!(task, unit, current_time, scheduler, false)
                unit.subtick_pwm_fall_time_s[leg] = Inf
            elseif snapped_fall_s >= current_time + carrier_period_s - merge_tol
                unit.subtick_pwm_fall_time_s[leg] = Inf
            else
                unit.subtick_pwm_fall_time_s[leg] = snapped_fall_s
            end
        end
    end
    return any_scheduled
end

function _merge_multi_unit_subtick_pwm_edges!(units, merge_tol::Float64)
    refs = Tuple{Int,Int}[]
    for (ui, u) in enumerate(units)
        u.subtick_pwm_enabled || continue
        for li in eachindex(u.subtick_pwm_fall_time_s)
            isfinite(u.subtick_pwm_fall_time_s[li]) && push!(refs, (ui, li))
        end
    end
    n_refs = length(refs)
    for a in 1:n_refs, b in (a + 1):n_refs
        ui, li = refs[a]
        uj, lj = refs[b]
        ti = units[ui].subtick_pwm_fall_time_s[li]
        tj = units[uj].subtick_pwm_fall_time_s[lj]
        (isfinite(ti) && isfinite(tj)) || continue
        dt_i = units[ui].parameters.commutation_dead_time_s
        dt_j = units[uj].parameters.commutation_dead_time_s
        if abs(ti - tj) <= merge_tol
            units[uj].subtick_pwm_fall_time_s[lj] = ti
        elseif abs((ti + dt_i) - tj) <= merge_tol
            units[uj].subtick_pwm_fall_time_s[lj] = ti + dt_i
        elseif abs((tj + dt_j) - ti) <= merge_tol
            units[ui].subtick_pwm_fall_time_s[li] = tj + dt_j
        end
    end
    return nothing
end

function _vsc_unit_next_subtick_event_time(
    unit,
    current_time::Float64,
    endpoint_time_s::Float64,
    tolerance::Float64,
)
    unit.subtick_pwm_enabled || return Inf
    merge_tol = max(tolerance, _STATCOM_SUBTICK_MERGE_TOLERANCE_S)
    next_time = Inf
    for t_fall in unit.subtick_pwm_fall_time_s
        if isfinite(t_fall) && t_fall > current_time + merge_tol && t_fall <= endpoint_time_s + merge_tol
            snapped = abs(t_fall - endpoint_time_s) <= merge_tol ? endpoint_time_s : min(t_fall, endpoint_time_s)
            next_time = min(next_time, snapped)
        end
    end
    for valve in unit.controlled_valves
        driver = valve.gate_driver
        driver === nothing && continue
        driver.pending_state === nothing && continue
        t_pend = driver.pending_transition_time_s
        if isfinite(t_pend) && t_pend > current_time + merge_tol && t_pend <= endpoint_time_s + merge_tol
            snapped = abs(t_pend - endpoint_time_s) <= merge_tol ? endpoint_time_s : min(t_pend, endpoint_time_s)
            next_time = min(next_time, snapped)
        end
    end
    return next_time
end

function prepare_switching_detailed_shared_dc_vsc_facts(
    study;
    subtick_pwm_enabled::Bool=false,
)
    runtime = _seed_shared_dc_vsc_facts(study; subtick_pwm_enabled)
    if subtick_pwm_enabled &&
       !_nonlinear_step_supports_event_localized_trapezoidal(runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :prepare_facts_lcc_system,
            :facts_lcc_hvdc_systems,
        )
    end
    scheduler_records = map(runtime.units) do unit
        _extended_vsc_scheduler(unit)
    end
    schedulers = Tuple(first.(scheduler_records))
    controllers = Tuple(getindex.(scheduler_records, 2))
    pwm_tasks = Tuple(getindex.(scheduler_records, 3))
    sample_count = round(Int, (study.stop_time_s - study.start_time_s) /
        study.specification.timing.fixed_step_s) + 1
    integrator = SharedDCVSCFACTSIntegrator(
        runtime,
        schedulers,
        TimestepTransaction(runtime),
        controllers,
        pwm_tasks,
        SharedDCVSCFACTSRecorder(
            length(runtime.units),
            length(runtime.receiving_nodes),
            sample_count,
        ),
        0,
        false,
        false,
        nothing,
        nothing,
    )
    task_states, occurrence_counts, saved_falls = _shared_dc_vsc_facts_task_states(integrator)
    begin_timestep_transaction!(integrator.transaction)
    try
        any_sched = false
        for (unit, scheduler, unit_pwm) in zip(runtime.units, schedulers, pwm_tasks)
            prev_cycles = ntuple(leg -> unit_pwm[leg].cycle_count, length(unit_pwm))
            run_due_sampled_tasks!(scheduler, unit, study.start_time_s)
            if unit.subtick_pwm_enabled
                any_sched |= _vsc_unit_schedule_subtick_pwm_carriers!(
                    unit, scheduler, unit_pwm, Float64(study.start_time_s), prev_cycles,
                )
            end
            Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(
                unit.bridge_topology,
                study.start_time_s,
            )
        end
        any_sched && _merge_multi_unit_subtick_pwm_edges!(
            runtime.units, _STATCOM_SUBTICK_MERGE_TOLERANCE_S,
        )
        linear = _shared_dc_vsc_facts_linear_system(runtime)
        for unit in runtime.units
            for phase in 1:3
                upper = unit.controlled_valves[2phase - 1].gate_driver.applied_on
                linear.v[unit.pole_nodes[phase]] = linear.v[
                    upper ? runtime.dc_positive_node : runtime.dc_negative_node
                ]
            end
            for valve in _shared_dc_vsc_facts_unit_devices(unit)
                Nonlinear.initialize_power_semiconductor_junction_state!(
                    valve,
                    Branches.branch_voltage(linear.v, valve.a, valve.b),
                )
            end
            _synchronize_two_level_bridge_conduction!(
                unit.controlled_valves,
                unit.freewheel_diodes,
                [branch.i_last for branch in unit.filter_branches],
                study.start_time_s;
                enforce_forward_turn_on_guard=false,
            )
        end
        for branch in _shared_dc_vsc_facts_inductor_branches(runtime)
            branch.v_prev = Branches.branch_voltage(linear.v, branch.a, branch.b)
        end
        commit_timestep_transaction!(integrator.transaction)
    catch
        timestep_transaction_active(integrator.transaction) &&
            restore_timestep_transaction!(integrator.transaction)
        _restore_shared_dc_vsc_facts_task_states!(
            integrator,
            task_states,
            occurrence_counts,
            saved_falls,
        )
        rethrow()
    end
    _record_shared_dc_vsc_facts_sample!(integrator.recorder, runtime, 1, 0.0)
    return integrator
end

function _shared_dc_vsc_facts_network_window!(integrator, start_time_s, endpoint_time_s)
    runtime = integrator.runtime
    current_time = start_time_s
    tolerance = runtime.units[1].parameters.scheduler_tick_s * 1.0e-9
    configured_step = runtime.study.specification.timing.fixed_step_s
    any_subtick = any(u -> u.subtick_pwm_enabled, runtime.units)
    step_energy_residual_j = 0.0
    while current_time < endpoint_time_s - tolerance
        previous_stored_energy = _shared_dc_vsc_facts_stored_energy(runtime)
        previous_semiconductor_dissipation =
            _shared_dc_vsc_facts_semiconductor_dissipated_energy(runtime)
        previous_transformer_dissipation =
            _shared_dc_vsc_facts_transformer_dissipated_energy(runtime)
        previous_device_companion = _shared_dc_vsc_facts_device_companion_residual(runtime)
        previous_closed = Tuple(
            BitVector(getfield.(_shared_dc_vsc_facts_unit_devices(unit), :closed))
            for unit in runtime.units
        )
        topology_changed = runtime.post_event_damping_pending
        conduction_changed_units = Bool[]
        accepted_v = nonlinear_linear_system(runtime.network).v
        any_sched = false
        for (unit, scheduler, unit_pwm) in zip(runtime.units, integrator.schedulers, integrator.pwm_tasks)
            unit_devices = _shared_dc_vsc_facts_unit_devices(unit)
            pre_counts = ntuple(i -> unit_devices[i].topology_transition_count, length(unit_devices))
            pre_voltages = ntuple(
                i -> Branches.branch_voltage(accepted_v, unit_devices[i].a, unit_devices[i].b),
                length(unit_devices),
            )
            topology_changed |= _apply_shared_dc_vsc_facts_boundaries!(
                unit,
                current_time,
            )
            if unit.subtick_pwm_enabled
                _vsc_unit_fire_due_subtick_pwm_edges!(
                    unit, scheduler, unit_pwm, Float64(current_time), tolerance,
                )
                prev_cycles = ntuple(leg -> unit_pwm[leg].cycle_count, length(unit_pwm))
                run_due_sampled_tasks!(scheduler, unit, current_time)
                any_sched |= _vsc_unit_schedule_subtick_pwm_carriers!(
                    unit, scheduler, unit_pwm, Float64(current_time), prev_cycles,
                )
                for valve in unit.controlled_valves
                    driver = valve.gate_driver
                    if driver !== nothing && driver.pending_state !== nothing &&
                       isfinite(driver.pending_transition_time_s) &&
                       abs(driver.pending_transition_time_s - current_time) <= _STATCOM_SUBTICK_MERGE_TOLERANCE_S
                        driver.pending_transition_time_s = Float64(current_time)
                    end
                end
            else
                run_due_sampled_tasks!(scheduler, unit, current_time)
            end
            previous_applied = BitVector(
                valve.gate_driver.applied_on for valve in unit.controlled_valves
            )
            Nonlinear.apply_power_semiconductor_bridge_gate_transitions!(
                unit.bridge_topology,
                current_time;
                defer_conduction=true,
            )
            topology_changed |= previous_applied != BitVector(
                valve.gate_driver.applied_on for valve in unit.controlled_valves
            )
            unit_conduction_changed = _synchronize_two_level_bridge_conduction!(
                unit.controlled_valves,
                unit.freewheel_diodes,
                [branch.i_last for branch in unit.filter_branches],
                current_time,
            )
            for idx in eachindex(unit_devices)
                unit_devices[idx].topology_transition_count == pre_counts[idx] && continue
                Nonlinear.reconstruct_power_semiconductor_boundary_state!(
                    unit_devices[idx],
                    current_time,
                    pre_voltages[idx],
                )
            end
            push!(conduction_changed_units, unit_conduction_changed)
            topology_changed |= unit_conduction_changed
            topology_changed |=
                sampled_task_scheduler_last_run_invalidated_power(scheduler)
        end
        any_sched && _merge_multi_unit_subtick_pwm_edges!(
            runtime.units, _STATCOM_SUBTICK_MERGE_TOLERANCE_S,
        )
        task_time = minimum(map(integrator.schedulers) do scheduler
            next_sampled_task_time(
                scheduler,
                current_time,
                endpoint_time_s;
                tolerance_s=tolerance,
            )
        end)
        boundary_time = minimum(map(runtime.units) do unit
            _next_shared_dc_vsc_facts_boundary(unit, current_time, endpoint_time_s)
        end)
        subtick_time = minimum(map(runtime.units) do unit
            _vsc_unit_next_subtick_event_time(
                unit, Float64(current_time), Float64(endpoint_time_s), tolerance,
            )
        end)
        segment_endpoint = min(endpoint_time_s, task_time, boundary_time, subtick_time)
        segment_step = segment_endpoint - current_time
        representation_tolerance = 64eps(Float64) * max(
            abs(segment_endpoint),
            abs(current_time),
            1.0,
        )
        abs(segment_step - configured_step) <= representation_tolerance &&
            (segment_step = configured_step)
        segment_step > max(tolerance, any_subtick ? 0.0 : tolerance) || throw(ArgumentError(
            "shared-DC VSC FACTS scheduler produced a nonadvancing interval",
        ))
        subtick_split = any_subtick &&
            segment_step < configured_step - representation_tolerance
        accepted_voltage = nonlinear_linear_system(runtime.network).v
        for (unit, changed) in zip(runtime.units, conduction_changed_units)
            changed && Branches.refresh_accepted_dependents!(
                unit.bridge_topology,
                accepted_voltage,
                segment_step,
            )
        end
        endpoint_source_changed = any(
            unit -> _extended_vsc_source_boundary_at(unit, segment_endpoint),
            runtime.units,
        )
        topology_changed |= endpoint_source_changed ||
            (any_subtick && runtime.post_event_damping_pending)
        accounting = SharedDCVSCFACTSBalanceAccounting(runtime)
        substep_obs = (system, time_s, substep_s,
            companion_method, substep_index) ->
            _observe_shared_dc_vsc_facts_substep!(
                accounting,
                runtime,
                system,
                time_s,
                substep_s,
                companion_method,
                substep_index,
            )
        event_obs = (_system, time_s, _events) ->
            _rebase_shared_dc_vsc_facts_balance_accounting!(
                accounting,
                runtime,
                time_s,
            )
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
        runtime.post_event_damping_pending =
            result.diagnostics.discontinuity_reason === :localized_event ||
            result.diagnostics.companion_method === :trapezoidal_boundary_event
        runtime.last_kcl_residual_a = result.diagnostics.maximum_kcl_residual_a
        final_semiconductor_dissipation =
            _shared_dc_vsc_facts_semiconductor_dissipated_energy(runtime)
        final_transformer_dissipation =
            _shared_dc_vsc_facts_transformer_dissipated_energy(runtime)
        dissipated_increment = accounting.resistive_dissipated_energy_j +
            (final_semiconductor_dissipation - previous_semiconductor_dissipation) +
            (final_transformer_dissipation - previous_transformer_dissipation)
        stored_change = _shared_dc_vsc_facts_stored_energy(runtime) -
            previous_stored_energy
        device_companion_increment =
            _shared_dc_vsc_facts_device_companion_residual(runtime) -
            previous_device_companion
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
        for (unit_index, unit) in enumerate(runtime.units)
            final_closed = BitVector(
                getfield.(_shared_dc_vsc_facts_unit_devices(unit), :closed),
            )
            for device_index in eachindex(final_closed)
                previous_closed[unit_index][device_index] ==
                    final_closed[device_index] && continue
                push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
                    segment_endpoint,
                    final_closed[device_index] ? :forward_turn_on :
                        :forward_extinction,
                    Symbol(unit.identity, :_, device_index <= 6 ? :igbt : :diode,
                        :_, device_index <= 6 ? device_index : device_index - 6),
                    true;
                    message="accepted physical shared-DC VSC FACTS conduction transition",
                ))
            end
        end
        current_time = segment_endpoint
    end
    runtime.time_s = endpoint_time_s
    return step_energy_residual_j
end

function _shared_dc_vsc_facts_task_states(integrator)
    states = Tuple(map(integrator.schedulers) do scheduler
        sampled_task_checkpoint.(scheduler.tasks)
    end)
    counts = length.(getfield.(integrator.schedulers, :occurrences))
    falls = Tuple(copy(u.subtick_pwm_fall_time_s) for u in integrator.runtime.units)
    return states, counts, falls
end

function _restore_shared_dc_vsc_facts_task_states!(integrator, states, counts, falls)
    for (scheduler, unit_states, count, unit, ft) in zip(
        integrator.schedulers, states, counts, integrator.runtime.units, falls,
    )
        foreach(restore_sampled_task_checkpoint!, scheduler.tasks, unit_states)
        resize!(scheduler.occurrences, count)
        copyto!(unit.subtick_pwm_fall_time_s, ft)
    end
    return integrator
end

function _advance_switching_detailed_shared_dc_vsc_facts!(integrator)
    integrator.failed && throw(ArgumentError(
        "shared-DC VSC FACTS integrator is terminally failed: $(integrator.last_failure)",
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
    task_states, occurrence_counts, saved_falls = _shared_dc_vsc_facts_task_states(integrator)
    recorder_index = integrator.recorder.write_index
    begin_timestep_transaction!(integrator.transaction)
    try
        residual_j = _shared_dc_vsc_facts_network_window!(
            integrator,
            endpoint - step,
            endpoint,
        )
        commit_timestep_transaction!(integrator.transaction)
        integrator.accepted_step_index = next_step
        integrator.completed = next_step == final_step
        _record_shared_dc_vsc_facts_sample!(
            integrator.recorder,
            runtime,
            next_step + 1,
            residual_j / step,
        )
        return true
    catch error
        timestep_transaction_active(integrator.transaction) &&
            restore_timestep_transaction!(integrator.transaction)
        _restore_shared_dc_vsc_facts_task_states!(
            integrator,
            task_states,
            occurrence_counts,
            saved_falls,
        )
        integrator.recorder.write_index = recorder_index
        integrator.failed = true
        integrator.last_failure = sprint(showerror, error)
        rethrow(error)
    end
end

function advance_switching_detailed_shared_dc_vsc_facts!(
    integrator::SharedDCVSCFACTSIntegrator,
    accepted_step_count::Integer=1,
)
    count = Int(accepted_step_count)
    count >= 0 || throw(ArgumentError(
        "shared-DC VSC FACTS accepted-step count must be nonnegative",
    ))
    final_step = length(integrator.recorder.time_s) - 1
    count <= final_step - integrator.accepted_step_index || throw(ArgumentError(
        "shared-DC VSC FACTS advancement exceeds its configured horizon",
    ))
    if count > 0 && any(u -> u.subtick_pwm_enabled, integrator.runtime.units) &&
       !_nonlinear_step_supports_event_localized_trapezoidal(integrator.runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :advance_facts_lcc_system,
            :facts_lcc_hvdc_systems,
        )
    end
    for _ in 1:count
        _advance_switching_detailed_shared_dc_vsc_facts!(integrator) ||
            throw(ArgumentError(
                "shared-DC VSC FACTS stopped before the requested accepted-step boundary",
            ))
    end
    return integrator
end

function _switching_detailed_shared_dc_vsc_facts_result(integrator)
    runtime = integrator.runtime
    study = runtime.study
    recorder = integrator.recorder
    linear = _shared_dc_vsc_facts_linear_system(runtime)
    source_current = [
        _shared_dc_vsc_facts_source_current(runtime, phase, runtime.time_s)
        for phase in 1:3
    ]
    line_current = vcat((
        [branch.i_last for branch in line] for line in runtime.line_load_branches
    )...)
    dc_voltage = linear.v[runtime.dc_positive_node] - linear.v[runtime.dc_negative_node]
    stored_energy = _shared_dc_vsc_facts_stored_energy(runtime)
    devices = vcat((collect(_shared_dc_vsc_facts_unit_devices(unit))
        for unit in runtime.units)...)
    transformer_flux = vcat((
        _phase_shifter_transformer_flux(unit.transformer) for unit in runtime.units
    )...)
    inductor_flux = [
        branch.l * branch.i_last
        for branch in _shared_dc_vsc_facts_inductor_branches(runtime)
    ]
    signature = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(runtime.time_s),
        repr(linear.v),
        repr(line_current),
        repr(dc_voltage),
        join(Int.(getfield.(devices, :closed)), ','),
        join((repr(unit.held_command.angle_rad) for unit in runtime.units), ','),
        string(integrator.accepted_step_index),
        string(length(runtime.events)),
    ), '\n')))
    extended_states = Nonlinear.power_semiconductor_extended_state.(devices)
    state = FACTSLCCSystems.FACTSLCCSystemState(
        runtime.time_s,
        copy(linear.v),
        vcat(source_current, line_current,
            _shared_dc_vsc_facts_dc_source_current(runtime)),
        BitVector(vcat(([
            valve.gate_driver.commanded_on for valve in unit.controlled_valves
        ] for unit in runtime.units)...)),
        BitVector(vcat(([
            valve.gate_driver.applied_on for valve in unit.controlled_valves
        ] for unit in runtime.units)...)),
        BitVector(getfield.(devices, :closed)),
        [runtime.dc_link_capacitor.c * dc_voltage],
        vcat(inductor_flux, transformer_flux),
        [state.thermal_stored_energy_j for state in extended_states],
        vcat(([
            unit.held_command.angle_rad,
            unit.held_command.frequency_hz,
            unit.plant_request.active_power_reference_w,
            unit.plant_request.reactive_power_reference_var,
            unit.bridge_topology.blocked ? 1.0 : 0.0,
        ] for unit in runtime.units)...),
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
    integrated_residual = runtime.external_energy_j - runtime.dissipated_energy_j -
        stored_change - runtime.linear_companion_energy_residual_j
    energy_scale = max(
        abs(runtime.external_energy_j),
        abs(runtime.dissipated_energy_j),
        abs(stored_change),
        eps(Float64),
    )
    recorded = 1:recorder.write_index
    frequency_hz = runtime.units[1].parameters.frequency_hz
    harmonic_metrics = FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
        recorder.time_s[recorded],
        recorder.sending_voltage_v[:, recorded],
        frequency_hz;
        prefix=:sending_voltage,
    )
    for line in axes(recorder.line_current_a, 2)
        merge!(
            harmonic_metrics,
            FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
                recorder.time_s[recorded],
                recorder.receiving_voltage_v[:, line, recorded],
                frequency_hz;
                prefix=Symbol("line_$(line)_receiving_voltage"),
            ),
            FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
                recorder.time_s[recorded],
                recorder.line_current_a[:, line, recorded],
                frequency_hz;
                prefix=Symbol("line_$(line)_current"),
            ),
        )
    end
    for unit in axes(recorder.converter_current_a, 2)
        merge!(
            harmonic_metrics,
            FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
                recorder.time_s[recorded],
                recorder.converter_current_a[:, unit, recorded],
                frequency_hz;
                prefix=Symbol("converter_$(unit)_current"),
            ),
        )
    end
    merge!(
        harmonic_metrics,
        FACTSLCCSystems.facts_lcc_dc_ripple_metrics(
            recorder.time_s[recorded],
            recorder.dc_link_voltage_v[recorded],
            frequency_hz;
            prefix=:shared_dc_link_voltage,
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
    return FACTSLCCSystems.SwitchingDetailedSharedDCVSCFACTSTrace(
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
        recorder.converter_active_power_w,
        recorder.converter_reactive_power_var,
        recorder.controller_angle_rad,
        recorder.controller_frequency_hz,
        recorder.stored_energy_j,
        recorder.semiconductor_loss_w,
        recorder.kcl_residual_a,
        recorder.energy_residual_w,
        result,
    )
end

function execute_switching_detailed_shared_dc_vsc_facts!(
    integrator::SharedDCVSCFACTSIntegrator,
)
    if !integrator.completed && any(u -> u.subtick_pwm_enabled, integrator.runtime.units) &&
       !_nonlinear_step_supports_event_localized_trapezoidal(integrator.runtime.network)
        return _event_localized_trapezoidal_unavailable(
            :execute_facts_lcc_system,
            :facts_lcc_hvdc_systems,
        )
    end
    while _advance_switching_detailed_shared_dc_vsc_facts!(integrator)
    end
    return _switching_detailed_shared_dc_vsc_facts_result(integrator)
end
