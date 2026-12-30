struct LCCHVDCBridgeUnit{T,B,V,X}
    pole_index::Int
    station::Symbol
    topology::T
    bridge::B
    valves::V
    transformers::X
    secondary_nodes::Vector{NTuple{3,Int}}
    dc_positive_node::Int
    dc_negative_node::Int
    valve_offset::Int
end

_rectifier_is_detailed(::FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy) = true

mutable struct LCCHVDCRuntime{S,N,U,V,C,P,M}
    study::S
    network::N
    units::U
    valves::V
    commutating_branches::C
    pole_smoothing_branches::P
    pole_line_elements::Vector{Any}
    metallic_return_element::M
    fault_branches::Vector{TimeSwitch}
    rectifier_bus_nodes::NTuple{3,Int}
    inverter_bus_nodes::NTuple{3,Int}
    rectifier_neutral_node::Int
    inverter_neutral_node::Int
    rectifier_pole_nodes::Vector{Int}
    inverter_pole_nodes::Vector{Int}
    firing_angle_rad::Matrix{Float64}
    control_integral::Matrix{Float64}
    current_reference_a::Vector{Float64}
    gamma_reference_rad::Vector{Float64}
    blocked::BitVector
    misfire_pending::BitVector
    pulse_end_time_s::Vector{Float64}
    selected_path::Vector{NTuple{2,Int}}
    commutation_start_time_s::Vector{Float64}
    commutation_active::BitVector
    completed_overlap_angle_rad::Vector{Float64}
    overlap_angle_rad::Matrix{Float64}
    extinction_angle_rad::Matrix{Float64}
    commutation_failure::BitVector
    time_s::Float64
    source_energy_j::Float64
    dissipated_energy_j::Float64
    last_kcl_residual_a::Float64
    maximum_relative_flux_residual::Float64
    events::Vector{FACTSLCCSystems.FACTSLCCEventRecord}
end

mutable struct LCCHVDCRecorder
    time_s::Vector{Float64}
    rectifier_ac_voltage_v::Matrix{Float64}
    inverter_ac_voltage_v::Matrix{Float64}
    rectifier_ac_current_a::Matrix{Float64}
    inverter_ac_current_a::Matrix{Float64}
    rectifier_pole_voltage_v::Matrix{Float64}
    inverter_pole_voltage_v::Matrix{Float64}
    pole_current_a::Matrix{Float64}
    metallic_return_current_a::Vector{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    rectifier_firing_angle_rad::Matrix{Float64}
    inverter_firing_angle_rad::Matrix{Float64}
    rectifier_overlap_angle_rad::Matrix{Float64}
    inverter_overlap_angle_rad::Matrix{Float64}
    inverter_extinction_angle_rad::Matrix{Float64}
    vdcol_current_order_a::Matrix{Float64}
    commutation_failure::BitMatrix
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    junction_temperature_k::Matrix{Float64}
    write_index::Int
end

mutable struct LCCHVDCIntegrator{R,T}
    runtime::R
    transaction::T
    recorder::LCCHVDCRecorder
    accepted_step_index::Int
    completed::Bool
    failed::Bool
    last_failure::Union{Nothing,String}
    initialization_report::Union{
        Nothing,
        FACTSLCCSystems.FACTSLCCInitializationReport,
    }
end

mutable struct LCCHVDCBalanceAccounting{P,F,V}
    previous_power::P
    previous_branch_flux_wb::F
    previous_branch_voltage_v::V
    source_energy_j::Float64
    resistive_dissipated_energy_j::Float64
    maximum_relative_flux_residual::Float64
end

function _lcc_source_voltage(study, station::Symbol, phase::Int, time_s::Real)
    station in (:rectifier, :inverter) || throw(ArgumentError(
        "LCC source station must be rectifier or inverter",
    ))
    peak = station === :rectifier ?
        study.rectifier_source_phase_peak_voltage_v :
        study.inverter_source_phase_peak_voltage_v
    shift = station === :rectifier ? 0.0 : study.inverter_source_angle_rad
    angle = 2pi * study.source_frequency_hz * Float64(time_s) + shift -
        2pi * (phase - 1) / 3
    return peak * sin(angle)
end

_lcc_source_values(study, station, time_s) = [
    _lcc_source_voltage(study, station, phase, time_s) for phase in 1:3
]

function _lcc_fault_intervals(specification)
    active = Dict{Tuple{FACTSLCCSystems.FACTSLCCEventKind,Symbol},Any}()
    intervals = NamedTuple[]
    for command in specification.event_commands
        command.kind in (
            FACTSLCCSystems.FACTSLCCAlternatingCurrentFault,
            FACTSLCCSystems.FACTSLCCDirectCurrentFault,
        ) || continue
        key = (command.kind, command.target)
        if command.value > 0.0
            active[key] = command
        else
            applied = pop!(active, key)
            push!(intervals, (
                kind=command.kind,
                target=command.target,
                close_time_s=applied.time_s,
                open_time_s=command.time_s,
                conductance_s=applied.value,
            ))
        end
    end
    isempty(active) || throw(ArgumentError(
        "LCC fault interval construction found an unrecovered fault",
    ))
    return intervals
end

function _lcc_control_loop(specification, measured, commanded)
    matches = filter(
        control -> control.measured_quantity === measured &&
            control.commanded_quantity === commanded,
        specification.controls,
    )
    length(matches) <= 1 || throw(ArgumentError(
        "LCC-HVDC control roles must be unique",
    ))
    return isempty(matches) ? nothing : only(matches)
end

function _lcc_bridge_topology(
    secondary_nodes,
    dc_positive_node,
    dc_negative_node,
    provenance,
    internal_node::Union{Nothing,Int}=nothing,
)
    group_count = length(secondary_nodes)
    if group_count == 1
        return BridgeTopologies.polyphase_bridge_topology(
            collect(only(secondary_nodes)),
            dc_positive_node,
            dc_negative_node;
            mode=:thyristor,
            provenance,
        )
    end
    internal_node === nothing && throw(ArgumentError(
        "twelve-pulse LCC bridge requires an explicit nonoverlapping series node",
    ))
    return BridgeTopologies.multigroup_bridge_topology(
        collect.(secondary_nodes),
        [(dc_positive_node, internal_node), (internal_node, dc_negative_node)];
        mode=:thyristor,
        composition=:series,
        provenance,
    )
end

function _lcc_topology_maximum_node(topology)
    return maximum(node.node for node in topology.nodes)
end

function _lcc_station_dc_nodes(
    pole,
    station,
    rectifier_neutral,
    inverter_neutral,
    rectifier_pole,
    inverter_pole,
)
    if pole.polarity > 0
        return station === :rectifier ?
            (rectifier_pole, rectifier_neutral) :
            (inverter_neutral, inverter_pole)
    end
    return station === :rectifier ?
        (rectifier_neutral, rectifier_pole) :
        (inverter_pole, inverter_neutral)
end

function _lcc_bridge_transformer_group(pole, bridge_group_index)
    physical_group_index = pole.polarity > 0 ? bridge_group_index :
        length(pole.transformer_groups) - bridge_group_index + 1
    return pole.transformer_groups[physical_group_index]
end

function _lcc_path_for_group(study, pole_index, station, group_index, time_s)
    pole = study.poles[pole_index]
    group = _lcc_bridge_transformer_group(pole, group_index)
    firing = station === :rectifier ?
        pole.rectifier_firing_angle_rad : pole.inverter_firing_angle_rad
    angle = 2pi * study.source_frequency_hz * Float64(time_s) +
        (station === :inverter ? study.inverter_source_angle_rad : 0.0) +
        group.phase_displacement_rad + (pole.polarity < 0 ? pi : 0.0) - firing
    values = ntuple(phase -> sin(angle - 2pi * (phase - 1) / 3), 3)
    upper = argmax(values)
    lower = argmin(values)
    return (2upper - 1, 2lower)
end

function _seed_lcc_hvdc(study::FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy)
    rectifier_bus_nodes = (1, 2, 3)
    inverter_bus_nodes = (4, 5, 6)
    rectifier_neutral_node = 7
    inverter_neutral_node = 8
    next_node = 9
    pole_count = length(study.poles)
    rectifier_pole_nodes = Int[]
    inverter_pole_nodes = Int[]
    pole_smoothing_nodes = Int[]
    for _ in 1:pole_count
        push!(rectifier_pole_nodes, next_node)
        push!(inverter_pole_nodes, next_node + 1)
        push!(pole_smoothing_nodes, next_node + 2)
        next_node += 3
    end
    transformer_secondary_nodes_by_pole_station =
        Dict{Tuple{Int,Symbol},Vector{NTuple{3,Int}}}()
    bridge_ac_nodes_by_pole_station =
        Dict{Tuple{Int,Symbol},Vector{NTuple{3,Int}}}()
    for pole_index in 1:pole_count, station in (:rectifier, :inverter)
        transformer_nodes = NTuple{3,Int}[]
        bridge_nodes = NTuple{3,Int}[]
        for _ in study.poles[pole_index].transformer_groups
            push!(transformer_nodes, (next_node, next_node + 1, next_node + 2))
            push!(bridge_nodes, (next_node + 3, next_node + 4, next_node + 5))
            next_node += 6
        end
        transformer_secondary_nodes_by_pole_station[(pole_index, station)] =
            transformer_nodes
        bridge_ac_nodes_by_pole_station[(pole_index, station)] = bridge_nodes
    end

    sources = Any[]
    for (station, nodes, resistance) in (
        (:rectifier, rectifier_bus_nodes, study.rectifier_source_resistance_ohm),
        (:inverter, inverter_bus_nodes, study.inverter_source_resistance_ohm),
    )
        append!(sources, [Branches.TwoTerminalTheveninSource(
            nodes[phase],
            0,
            inv(resistance),
            time_s -> _lcc_source_voltage(study, station, phase, time_s),
        ) for phase in 1:3])
    end

    smoothing_branches = Any[]
    line_elements = Any[]
    for (pole_index, pole) in enumerate(study.poles)
        signed_current = pole.polarity * pole.initial_current_a
        smoothing = Branches.SeriesRLBranch(
            rectifier_pole_nodes[pole_index],
            pole_smoothing_nodes[pole_index],
            pole.smoothing_resistance_ohm,
            pole.smoothing_inductance_h,
            signed_current,
            pole.smoothing_resistance_ohm * signed_current,
            signed_current,
        )
        push!(smoothing_branches, smoothing)
        line = if pole.dc_line_preparation === nothing
            Branches.SeriesRLBranch(
                pole_smoothing_nodes[pole_index],
                inverter_pole_nodes[pole_index],
                pole.dc_line_resistance_ohm,
                pole.dc_line_inductance_h,
                signed_current,
                pole.dc_line_resistance_ohm * signed_current,
                signed_current,
            )
        else
            Lines.coupled_frequency_dependent_line(
                pole.dc_line_preparation,
                [pole_smoothing_nodes[pole_index]],
                [inverter_pole_nodes[pole_index]],
            )
        end
        push!(line_elements, line)
    end
    metallic_return = if study.metallic_return_preparation === nothing
        Branches.SeriesRLBranch(
            rectifier_neutral_node,
            inverter_neutral_node,
            study.metallic_return_resistance_ohm,
            study.metallic_return_inductance_h,
            0.0,
            0.0,
            0.0,
        )
    else
        Lines.coupled_frequency_dependent_line(
            study.metallic_return_preparation,
            [rectifier_neutral_node],
            [inverter_neutral_node],
        )
    end
    fault_branches = TimeSwitch[]
    for interval in _lcc_fault_intervals(study.specification)
        terminal_pairs = if interval.kind ===
            FACTSLCCSystems.FACTSLCCAlternatingCurrentFault
            nodes = interval.target === :rectifier_ac ?
                rectifier_bus_nodes : inverter_bus_nodes
            [(node, 0) for node in nodes]
        elseif interval.target === :lcc && pole_count == 2
            [(inverter_pole_nodes[1], inverter_pole_nodes[2])]
        else
            pole_index = interval.target === :negative_pole ? 2 : 1
            [(inverter_pole_nodes[pole_index], inverter_neutral_node)]
        end
        for (from_node, to_node) in terminal_pairs
            push!(fault_branches, TimeSwitch(
                from_node,
                to_node;
                close_time_s=interval.close_time_s,
                open_time_s=interval.open_time_s,
                on_conductance=interval.conductance_s,
                off_conductance=0.0,
            ))
        end
    end

    units = Any[]
    all_valves = Any[]
    all_transformers = Any[]
    all_commutating_branches = Any[]
    selected_path = NTuple{2,Int}[]
    for (pole_index, pole) in enumerate(study.poles), station in (:rectifier, :inverter)
        transformer_secondary_nodes =
            transformer_secondary_nodes_by_pole_station[(pole_index, station)]
        secondary_nodes = bridge_ac_nodes_by_pole_station[(pole_index, station)]
        dc_positive, dc_negative = _lcc_station_dc_nodes(
            pole,
            station,
            rectifier_neutral_node,
            inverter_neutral_node,
            rectifier_pole_nodes[pole_index],
            inverter_pole_nodes[pole_index],
        )
        internal_node = length(secondary_nodes) == 2 ? next_node : nothing
        internal_node === nothing || (next_node += 1)
        topology = _lcc_bridge_topology(
            secondary_nodes,
            dc_positive,
            dc_negative,
            pole.provenance,
            internal_node,
        )
        next_node = max(next_node, _lcc_topology_maximum_node(topology) + 1)
        valve_offset = length(all_valves)
        target_positions = Int[]
        for group_index in eachindex(secondary_nodes)
            path = _lcc_path_for_group(
                study,
                pole_index,
                station,
                group_index,
                study.start_time_s,
            )
            append!(target_positions, (6(group_index - 1) + path[1],
                6(group_index - 1) + path[2]))
            push!(selected_path, (0, 0))
        end
        initial_current = pole.initial_current_a
        valves = ntuple(length(topology.valve_positions)) do valve_index
            _rectifier_valve(
                study,
                topology.valve_positions[valve_index],
                initial_current > 0.0 && valve_index in target_positions,
            )
        end
        foreach(Nonlinear.power_semiconductor_event_localization!, valves)
        bridge = Nonlinear.PowerSemiconductorBridgeTopology(topology, collect(valves))
        primary_nodes = station === :rectifier ?
            rectifier_bus_nodes : inverter_bus_nodes
        transformers = map(eachindex(secondary_nodes)) do group_index
            group = _lcc_bridge_transformer_group(pole, group_index)
            preparation = station === :rectifier ?
                group.rectifier_transformer : group.inverter_transformer
            TransformerApparatus.transformer_apparatus_runtime(
                preparation,
                [primary_nodes..., transformer_secondary_nodes[group_index]...],
            )
        end
        commutating_branches = [Branches.SeriesRLBranch(
            transformer_secondary_nodes[group_index][phase],
            secondary_nodes[group_index][phase],
            0.0,
            pole.commutating_inductance_h,
            0.0,
            0.0,
            0.0,
        ) for group_index in eachindex(secondary_nodes), phase in 1:3]
        append!(all_valves, valves)
        append!(all_transformers, transformers)
        append!(all_commutating_branches, vec(commutating_branches))
        push!(units, LCCHVDCBridgeUnit(
            pole_index,
            station,
            topology,
            bridge,
            valves,
            Tuple(transformers),
            secondary_nodes,
            dc_positive,
            dc_negative,
            valve_offset,
        ))
    end

    elements = Any[
        sources...,
        all_commutating_branches...,
        smoothing_branches...,
        line_elements...,
        metallic_return,
        fault_branches...,
    ]
    linear = Nodal.NodalSystem(next_node - 1, elements)
    linear.v[collect(rectifier_bus_nodes)] .=
        _lcc_source_values(study, :rectifier, study.start_time_s)
    linear.v[collect(inverter_bus_nodes)] .=
        _lcc_source_values(study, :inverter, study.start_time_s)
    linear.v[rectifier_neutral_node] = 0.0
    linear.v[inverter_neutral_node] = 0.0
    for unit in units
        for (group_index, transformer) in enumerate(unit.transformers)
            initial_voltage = transformer.preparation.initial_node_voltage_v
            transformer_nodes = transformer_secondary_nodes_by_pole_station[
                (unit.pole_index, unit.station)
            ][group_index]
            linear.v[collect(transformer_nodes)] .= initial_voltage[4:6]
            linear.v[collect(unit.secondary_nodes[group_index])] .= initial_voltage[4:6]
        end
    end
    base_dc_voltage = study.specification.rated_bases.dc_pole_to_return_voltage_v
    for (pole_index, pole) in enumerate(study.poles)
        pole_voltage = pole.polarity * base_dc_voltage
        linear.v[rectifier_pole_nodes[pole_index]] = pole_voltage
        linear.v[pole_smoothing_nodes[pole_index]] = pole_voltage -
            pole.smoothing_resistance_ohm * pole.polarity * pole.initial_current_a
        linear.v[inverter_pole_nodes[pole_index]] =
            0.95 * pole_voltage
    end
    # A trapezoidal R-L history owns the accepted terminal voltage, not only
    # its resistive drop. Preserve each declared initial current and derive
    # the voltage history from the same initial nodal state.
    for element in linear.elements
        element isa Branches.SeriesRLBranch || continue
        element.v_prev = Branches.branch_voltage(linear.v, element.a, element.b)
    end
    for valve in all_valves
        terminal_voltage = Branches.branch_voltage(linear.v, valve.a, valve.b)
        Nonlinear.initialize_power_semiconductor_junction_state!(
            valve,
            terminal_voltage,
        )
        # Rebuild endpoint dependents from the declared storage, not the
        # zero-voltage constructor defaults. In particular a discharged
        # snubber still carries (v_terminal - v_capacitor)/R at this boundary.
        # This does not charge its capacitor, advance time, or select a gate.
        Nonlinear.reconstruct_power_semiconductor_boundary_state!(
            valve,
            study.start_time_s,
            terminal_voltage,
        )
    end
    rated_ac_current = study.specification.rated_bases.power_va /
        (sqrt(3.0) * study.specification.rated_bases.ac_line_line_rms_voltage_v)
    node_voltage = fill(
        study.specification.rated_bases.ac_line_line_rms_voltage_v,
        linear.node_count,
    )
    node_current = fill(max(rated_ac_current, 1.0), linear.node_count)
    dc_nodes = unique(vcat(
        [rectifier_neutral_node, inverter_neutral_node],
        rectifier_pole_nodes,
        inverter_pole_nodes,
        pole_smoothing_nodes,
    ))
    node_voltage[dc_nodes] .= study.specification.rated_bases.dc_pole_to_return_voltage_v
    node_current[dc_nodes] .= study.specification.rated_bases.current_a
    nonlinear = NonlinearNodalSystem(
        linear,
        Any[all_valves..., all_transformers...];
        scales=NonlinearNetworkScales(
            node_voltage,
            node_current,
            Float64[],
            Float64[],
        ),
    )
    pole_count = length(study.poles)
    current_control = _lcc_control_loop(
        study.specification,
        :dc_current_a,
        :dc_current_order_a,
    )
    gamma_control = _lcc_control_loop(
        study.specification,
        :extinction_angle_rad,
        :extinction_angle_order_rad,
    )
    firing = zeros(2, pole_count)
    for (pole_index, pole) in enumerate(study.poles)
        firing[:, pole_index] .= (
            pole.rectifier_firing_angle_rad,
            pole.inverter_firing_angle_rad,
        )
    end
    return LCCHVDCRuntime(
        study,
        nonlinear,
        Tuple(units),
        Tuple(all_valves),
        Tuple(all_commutating_branches),
        Tuple(smoothing_branches),
        line_elements,
        metallic_return,
        fault_branches,
        rectifier_bus_nodes,
        inverter_bus_nodes,
        rectifier_neutral_node,
        inverter_neutral_node,
        rectifier_pole_nodes,
        inverter_pole_nodes,
        firing,
        zeros(2, pole_count),
        fill(current_control === nothing ? study.specification.rated_bases.current_a :
            current_control.reference, pole_count),
        fill(gamma_control === nothing ? study.extinction_margin_rad :
            gamma_control.reference, pole_count),
        falses(pole_count),
        falses(2pole_count),
        fill(study.start_time_s - study.specification.timing.fixed_step_s,
            length(all_valves)),
        selected_path,
        fill(study.start_time_s,
            2pole_count * (study.specification.selection.pulse_count ÷ 6)),
        falses(2pole_count * (study.specification.selection.pulse_count ÷ 6)),
        zeros(2pole_count * (study.specification.selection.pulse_count ÷ 6)),
        zeros(2, pole_count),
        Float64(pi) .- firing,
        falses(pole_count),
        study.start_time_s,
        0.0,
        0.0,
        0.0,
        0.0,
        FACTSLCCSystems.FACTSLCCEventRecord[],
    )
end

function LCCHVDCRecorder(pole_count, valve_count, sample_count)
    sample_count > 1 || throw(ArgumentError(
        "LCC-HVDC recorder requires at least two samples",
    ))
    return LCCHVDCRecorder(
        zeros(sample_count),
        zeros(3, sample_count),
        zeros(3, sample_count),
        zeros(3, sample_count),
        zeros(3, sample_count),
        zeros(pole_count, sample_count),
        zeros(pole_count, sample_count),
        zeros(pole_count, sample_count),
        zeros(sample_count),
        falses(valve_count, sample_count),
        falses(valve_count, sample_count),
        falses(valve_count, sample_count),
        zeros(pole_count, sample_count),
        zeros(pole_count, sample_count),
        zeros(pole_count, sample_count),
        zeros(pole_count, sample_count),
        zeros(pole_count, sample_count),
        zeros(pole_count, sample_count),
        falses(pole_count, sample_count),
        zeros(sample_count),
        zeros(sample_count),
        zeros(sample_count),
        zeros(sample_count),
        zeros(valve_count, sample_count),
        0,
    )
end

function _lcc_source_currents(runtime, station, time_s=runtime.time_s)
    linear = nonlinear_linear_system(runtime.network)
    study = runtime.study
    nodes = station === :rectifier ?
        runtime.rectifier_bus_nodes : runtime.inverter_bus_nodes
    resistance = station === :rectifier ?
        study.rectifier_source_resistance_ohm :
        study.inverter_source_resistance_ohm
    source = _lcc_source_values(study, station, time_s)
    return [(source[phase] - linear.v[nodes[phase]]) / resistance for phase in 1:3]
end

_lcc_pole_current(runtime, pole_index) =
    runtime.pole_smoothing_branches[pole_index].i_last

function _lcc_element_current(element)
    element isa Branches.SeriesRLBranch && return element.i_last
    element isa Lines.CoupledFrequencyDependentLine &&
        return element.runtime_state.terminal_current_a[1]
    throw(ArgumentError("unsupported LCC DC-line element"))
end

_lcc_metallic_return_current(runtime) = _lcc_element_current(
    runtime.metallic_return_element,
)

function _lcc_semiconductor_loss(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.last_semiconductor_loss_w +
            (valve.snubber === nothing ? 0.0 : valve.snubber.last_resistor_loss_w)
    end
end

function _lcc_semiconductor_dissipated_energy(runtime)
    return sum(runtime.valves; init=0.0) do valve
        valve.semiconductor_dissipated_energy_j +
            (valve.snubber === nothing ? 0.0 : valve.snubber.dissipated_energy_j)
    end
end

function _lcc_transformers(runtime)
    return (transformer for unit in runtime.units for transformer in unit.transformers)
end

function _lcc_dispersive_line_absorbed_energy(runtime)
    energy = sum(runtime.pole_line_elements; init=0.0) do line
        line isa Lines.CoupledFrequencyDependentLine ?
            line.runtime_state.cumulative_supplied_energy_j : 0.0
    end
    return energy + (
        runtime.metallic_return_element isa Lines.CoupledFrequencyDependentLine ?
        runtime.metallic_return_element.runtime_state.cumulative_supplied_energy_j : 0.0
    )
end

function _lcc_stored_energy(runtime)
    energy = sum(runtime.commutating_branches; init=0.0) do branch
        0.5 * branch.l * branch.i_last^2
    end
    energy += sum(runtime.pole_smoothing_branches; init=0.0) do branch
        0.5 * branch.l * branch.i_last^2
    end
    for line in runtime.pole_line_elements
        if line isa Branches.SeriesRLBranch
            energy += 0.5 * line.l * line.i_last^2
        end
    end
    if runtime.metallic_return_element isa Branches.SeriesRLBranch
        branch = runtime.metallic_return_element
        energy += 0.5 * branch.l * branch.i_last^2
    end
    energy += sum(_lcc_transformers(runtime); init=0.0) do transformer
        _phase_shifter_transformer_stored_energy(transformer)
    end
    return energy + sum(runtime.valves; init=0.0) do valve
        terminal = Nonlinear.power_semiconductor_terminal_state(valve)
        extended = Nonlinear.power_semiconductor_extended_state(valve)
        terminal.snubber_capacitor_energy_j + extended.junction_stored_energy_j
    end
end

function _lcc_transformer_dissipated_energy(runtime)
    return sum(_lcc_transformers(runtime); init=0.0) do transformer
        _phase_shifter_transformer_dissipated_energy(transformer)
    end
end

function _lcc_resistive_loss(runtime, time_s=runtime.time_s)
    source_rectifier = _lcc_source_currents(runtime, :rectifier, time_s)
    source_inverter = _lcc_source_currents(runtime, :inverter, time_s)
    loss = runtime.study.rectifier_source_resistance_ohm * sum(abs2, source_rectifier) +
        runtime.study.inverter_source_resistance_ohm * sum(abs2, source_inverter)
    for (pole_index, pole) in enumerate(runtime.study.poles)
        current = _lcc_pole_current(runtime, pole_index)
        loss += pole.smoothing_resistance_ohm * current^2
        line = runtime.pole_line_elements[pole_index]
        line isa Branches.SeriesRLBranch &&
            (loss += pole.dc_line_resistance_ohm * line.i_last^2)
    end
    if runtime.metallic_return_element isa Branches.SeriesRLBranch
        loss += runtime.study.metallic_return_resistance_ohm *
            runtime.metallic_return_element.i_last^2
    end
    linear = nonlinear_linear_system(runtime.network)
    for branch in runtime.fault_branches
        conductance = switch_conductance(branch, time_s)
        voltage = Branches.branch_voltage(linear.v, branch.a, branch.b)
        loss += conductance * voltage^2
    end
    return loss
end

function _lcc_power(runtime, time_s=runtime.time_s)
    rectifier_voltage = _lcc_source_values(runtime.study, :rectifier, time_s)
    inverter_voltage = _lcc_source_values(runtime.study, :inverter, time_s)
    return (
        source_w=dot(rectifier_voltage, _lcc_source_currents(runtime, :rectifier, time_s)) +
            dot(inverter_voltage, _lcc_source_currents(runtime, :inverter, time_s)),
        resistive_loss_w=_lcc_resistive_loss(runtime, time_s),
        semiconductor_loss_w=_lcc_semiconductor_loss(runtime),
    )
end

function _lcc_branch_flux_voltage(runtime)
    branches = Any[
        runtime.commutating_branches...,
        runtime.pole_smoothing_branches...,
    ]
    append!(branches, filter(line -> line isa Branches.SeriesRLBranch,
        runtime.pole_line_elements))
    runtime.metallic_return_element isa Branches.SeriesRLBranch &&
        push!(branches, runtime.metallic_return_element)
    flux = [branch.l * branch.i_last for branch in branches]
    voltage = [branch.v_prev - branch.r * branch.i_last for branch in branches]
    return flux, voltage
end

function LCCHVDCBalanceAccounting(runtime)
    flux, voltage = _lcc_branch_flux_voltage(runtime)
    return LCCHVDCBalanceAccounting(
        _lcc_power(runtime),
        flux,
        voltage,
        0.0,
        0.0,
        0.0,
    )
end

function _observe_lcc_hvdc_substep!(
    accounting::LCCHVDCBalanceAccounting,
    runtime,
    _system,
    time_s,
    step_s,
    companion_method,
    _substep_index,
)
    final_power = _lcc_power(runtime, time_s)
    final_flux, final_voltage = _lcc_branch_flux_voltage(runtime)
    weight = companion_method === Branches.TrapezoidalCompanion ? 0.5 :
        companion_method === Branches.BackwardEulerCompanion ? 1.0 :
        throw(ArgumentError("LCC-HVDC received an unknown companion method"))
    blend(previous, final) = weight == 0.5 ? 0.5 * (previous + final) : final
    accounting.source_energy_j += step_s * blend(
        accounting.previous_power.source_w,
        final_power.source_w,
    )
    accounting.resistive_dissipated_energy_j += step_s * blend(
        accounting.previous_power.resistive_loss_w,
        final_power.resistive_loss_w,
    )
    for index in eachindex(final_flux)
        flux_change = final_flux[index] - accounting.previous_branch_flux_wb[index]
        integrated_voltage = step_s * blend(
            accounting.previous_branch_voltage_v[index],
            final_voltage[index],
        )
        scale = max(
            abs(final_flux[index]),
            abs(accounting.previous_branch_flux_wb[index]),
            abs(integrated_voltage),
            eps(Float64),
        )
        accounting.maximum_relative_flux_residual = max(
            accounting.maximum_relative_flux_residual,
            abs(flux_change - integrated_voltage) / scale,
        )
    end
    accounting.previous_power = final_power
    copyto!(accounting.previous_branch_flux_wb, final_flux)
    copyto!(accounting.previous_branch_voltage_v, final_voltage)
    return nothing
end

function _lcc_path_index(runtime, unit_index, group_index)
    group_count = runtime.study.specification.selection.pulse_count ÷ 6
    return (unit_index - 1) * group_count + group_index
end

function _lcc_command_valves!(runtime, endpoint)
    step = runtime.study.specification.timing.fixed_step_s
    pulse_width = max(runtime.study.specification.timing.minimum_pulse_s, step)
    changed = false
    for (unit_index, unit) in enumerate(runtime.units)
        pole_index = unit.pole_index
        firing = runtime.firing_angle_rad[unit.station === :rectifier ? 1 : 2, pole_index]
        pole = runtime.study.poles[pole_index]
        for group_index in eachindex(unit.secondary_nodes)
            group = _lcc_bridge_transformer_group(pole, group_index)
            angle = 2pi * runtime.study.source_frequency_hz * endpoint +
                (unit.station === :inverter ? runtime.study.inverter_source_angle_rad : 0.0) +
                group.phase_displacement_rad + (pole.polarity < 0 ? pi : 0.0) - firing
            values = ntuple(phase -> sin(angle - 2pi * (phase - 1) / 3), 3)
            desired = (2argmax(values) - 1, 2argmin(values))
            path_index = _lcc_path_index(runtime, unit_index, group_index)
            prior = runtime.selected_path[path_index]
            if desired != prior
                runtime.commutation_start_time_s[path_index] = endpoint
                runtime.commutation_active[path_index] = true
                runtime.selected_path[path_index] = desired
                if runtime.misfire_pending[unit_index]
                    runtime.misfire_pending[unit_index] = false
                    push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
                        endpoint,
                        :valve_misfire,
                        Symbol(unit.station, :_pole_, pole_index),
                        true;
                        message="accepted one explicitly scheduled LCC firing-pulse omission",
                    ))
                elseif !runtime.blocked[pole_index]
                    for local_position in desired
                        global_position = unit.valve_offset + 6(group_index - 1) +
                            local_position
                        runtime.pulse_end_time_s[global_position] = endpoint + pulse_width
                    end
                end
            end
        end
        for (local_index, valve) in enumerate(unit.valves)
            global_index = unit.valve_offset + local_index
            requested = !runtime.blocked[pole_index] &&
                endpoint <= runtime.pulse_end_time_s[global_index] +
                    16eps(Float64) * max(endpoint, step)
            changed |= Nonlinear.request_power_semiconductor_gate!(
                valve,
                requested,
                endpoint,
            )
        end
    end
    return changed
end

function _lcc_synchronize_conduction!(runtime, endpoint)
    linear = nonlinear_linear_system(runtime.network)
    changed = false
    for valve in runtime.valves
        previous = valve.closed
        if previous
            valve.last_forward_current_a < valve.holding_current &&
                Nonlinear.apply_power_semiconductor_forward_extinction!(valve, endpoint)
        elseif valve.gate_driver.applied_on
            voltage = Branches.branch_voltage(linear.v, valve.a, valve.b)
            voltage >= Nonlinear.power_semiconductor_forward_turn_on_voltage(valve) &&
                Nonlinear.apply_power_semiconductor_forward_turn_on!(valve, endpoint)
        end
        changed |= previous != valve.closed
    end
    return changed
end

function _lcc_apply_commands!(runtime, endpoint)
    changed = false
    for command in FACTSLCCSystems.facts_lcc_commands_at_boundary(
        runtime.study.specification,
        endpoint,
    )
        pole_indices = command.target === :positive_pole ? (1,) :
            command.target === :negative_pole ? (2,) :
            command.target === :lcc ? Tuple(eachindex(runtime.study.poles)) : ()
        if command.kind === FACTSLCCSystems.FACTSLCCBlock
            isempty(pole_indices) && throw(ArgumentError(
                "LCC block target must name one admitted pole or the complete link",
            ))
            runtime.blocked[collect(pole_indices)] .= true
            changed = true
        elseif command.kind === FACTSLCCSystems.FACTSLCCDeblock
            isempty(pole_indices) && throw(ArgumentError(
                "LCC deblock target must name one admitted pole or the complete link",
            ))
            runtime.blocked[collect(pole_indices)] .= false
            changed = true
        elseif command.kind === FACTSLCCSystems.FACTSLCCValveMisfire
            isempty(pole_indices) && throw(ArgumentError(
                "LCC misfire target must name one admitted pole or the complete link",
            ))
            abs(command.value) == 1.0 || throw(ArgumentError(
                "LCC misfire value must be -1 for the rectifier or +1 for the inverter",
            ))
            station_index = command.value < 0.0 ? 1 : 2
            for pole_index in pole_indices
                unit_index = 2(pole_index - 1) + station_index
                runtime.misfire_pending[unit_index] = true
            end
        elseif command.kind === FACTSLCCSystems.FACTSLCCReferenceStep
            if command.target === :current_order
                runtime.current_reference_a .= command.value
            elseif command.target === :gamma_order
                runtime.gamma_reference_rad .= command.value
            else
                throw(ArgumentError("unsupported LCC reference-step target"))
            end
        elseif command.kind in (
            FACTSLCCSystems.FACTSLCCAlternatingCurrentFault,
            FACTSLCCSystems.FACTSLCCDirectCurrentFault,
        )
            changed = true
        else
            throw(ArgumentError(
                "this LCC execution slice admits block, deblock, misfire and reference events",
            ))
        end
        push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
            endpoint,
            Symbol(string(command.kind)),
            command.target,
            true;
            message="accepted typed LCC-HVDC command",
        ))
    end
    return changed
end

function _lcc_update_commutation!(runtime, endpoint)
    omega = 2pi * runtime.study.source_frequency_hz
    group_count = runtime.study.specification.selection.pulse_count ÷ 6
    fill!(runtime.overlap_angle_rad, 0.0)
    overlap_failure = falses(length(runtime.study.poles))
    for (unit_index, unit) in enumerate(runtime.units)
        station_row = unit.station === :rectifier ? 1 : 2
        for group_index in 1:group_count
            local_range = (6(group_index - 1) + 1):(6group_index)
            conducting = count(index -> unit.valves[index].closed, local_range)
            path_index = _lcc_path_index(runtime, unit_index, group_index)
            started = runtime.commutation_start_time_s[path_index]
            overlap = runtime.completed_overlap_angle_rad[path_index]
            if runtime.commutation_active[path_index]
                overlap = omega * (endpoint - started)
                if conducting <= 2
                    runtime.completed_overlap_angle_rad[path_index] = overlap
                    runtime.commutation_active[path_index] = false
                end
            end
            runtime.overlap_angle_rad[station_row, unit.pole_index] = max(
                runtime.overlap_angle_rad[station_row, unit.pole_index],
                overlap,
            )
            overlap >= pi / 3 && (overlap_failure[unit.pole_index] = true)
        end
    end
    recovery_hysteresis_rad = omega * runtime.study.specification.timing.fixed_step_s
    for pole_index in eachindex(runtime.study.poles)
        runtime.extinction_angle_rad[1, pole_index] = max(
            0.0,
            pi - runtime.firing_angle_rad[1, pole_index] -
                runtime.overlap_angle_rad[1, pole_index],
        )
        runtime.extinction_angle_rad[2, pole_index] = max(
            0.0,
            pi - runtime.firing_angle_rad[2, pole_index] -
                runtime.overlap_angle_rad[2, pole_index],
        )
        prior_failure = runtime.commutation_failure[pole_index]
        extinction = runtime.extinction_angle_rad[2, pole_index]
        failure_detected = overlap_failure[pole_index] ||
            extinction < runtime.study.extinction_margin_rad
        recovered = prior_failure && !failure_detected &&
            extinction >= runtime.study.extinction_margin_rad + recovery_hysteresis_rad
        current_failure = failure_detected || (prior_failure && !recovered)
        if current_failure != prior_failure
            runtime.commutation_failure[pole_index] = current_failure
            pole = runtime.study.poles[pole_index]
            push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
                endpoint,
                current_failure ? :commutation_failure : :commutation_recovery,
                pole.identity,
                true;
                message=current_failure ?
                    "detected overlap or extinction margin outside the admitted LCC boundary" :
                    "recovered extinction margin with one-step electrical-angle hysteresis",
            ))
        end
    end
    return runtime
end

function _lcc_update_controls!(runtime, endpoint)
    period = runtime.study.specification.timing.control_period_s
    relative_index = (endpoint - runtime.study.start_time_s) / period
    isapprox(relative_index, round(relative_index); atol=1.0e-10, rtol=1.0e-10) ||
        return false
    current_control = _lcc_control_loop(
        runtime.study.specification,
        :dc_current_a,
        :dc_current_order_a,
    )
    gamma_control = _lcc_control_loop(
        runtime.study.specification,
        :extinction_angle_rad,
        :extinction_angle_order_rad,
    )
    current_control === nothing && gamma_control === nothing && return false
    linear = nonlinear_linear_system(runtime.network)
    changed = false
    firing_minimum = 5pi / 180.0
    firing_maximum = 165pi / 180.0
    for pole_index in eachindex(runtime.study.poles)
        pole_voltage = abs(linear.v[runtime.rectifier_pole_nodes[pole_index]] -
            linear.v[runtime.rectifier_neutral_node])
        order = min(
            runtime.current_reference_a[pole_index],
            FACTSLCCSystems.lcc_vdcol_current_order_a(runtime.study.vdcol, pole_voltage),
        )
        if current_control !== nothing
            error = order - abs(_lcc_pole_current(runtime, pole_index))
            candidate_integral = runtime.control_integral[1, pole_index] +
                current_control.integral_gain_per_s * error * period
            # Positional PI: only the integral state accumulates. Reusing the
            # prior command as the bias would integrate proportional error
            # (and add the entire integral again) at every sample.
            candidate = runtime.study.poles[pole_index].rectifier_firing_angle_rad -
                current_control.proportional_gain * error - candidate_integral
            limited = clamp(candidate, firing_minimum, firing_maximum)
            candidate == limited &&
                (runtime.control_integral[1, pole_index] = candidate_integral)
            changed |= limited != runtime.firing_angle_rad[1, pole_index]
            runtime.firing_angle_rad[1, pole_index] = limited
        end
        if gamma_control !== nothing
            error = runtime.gamma_reference_rad[pole_index] -
                runtime.extinction_angle_rad[2, pole_index]
            candidate_integral = runtime.control_integral[2, pole_index] +
                gamma_control.integral_gain_per_s * error * period
            candidate = runtime.study.poles[pole_index].inverter_firing_angle_rad -
                gamma_control.proportional_gain * error - candidate_integral
            limited = clamp(candidate, firing_minimum, firing_maximum)
            candidate == limited &&
                (runtime.control_integral[2, pole_index] = candidate_integral)
            changed |= limited != runtime.firing_angle_rad[2, pole_index]
            runtime.firing_angle_rad[2, pole_index] = limited
        end
    end
    return changed
end

function _lcc_record_topology_events!(runtime, previous_state, endpoint)
    # Validate the complete journal update before publishing any event. The
    # valve owns its localized transition time; the macrostep owns only the
    # observation boundary and must not replace that physical timestamp.
    indices = Int[]
    times_s = Float64[]
    for (index, valve) in enumerate(runtime.valves)
        previous_state[index] == valve.closed && continue
        time_s = valve.last_transition_time_s
        isfinite(time_s) && time_s <= endpoint || throw(ArgumentError(
            "LCC valve $index transition time is not owned by the accepted boundary",
        ))
        push!(indices, index)
        push!(times_s, time_s)
    end
    # Node ordering is not event ordering. sortperm retains index order for
    # simultaneous transitions while preserving each owned physical time.
    for position in sortperm(times_s)
        index = indices[position]
        valve = runtime.valves[index]
        push!(runtime.events, FACTSLCCSystems.FACTSLCCEventRecord(
            valve.last_transition_time_s,
            valve.closed ? :forward_turn_on : :forward_extinction,
            Symbol(:lcc_thyristor_, index),
            true;
            message="accepted forward-bias firing or physical current-zero extinction",
        ))
    end
    return runtime
end

function _record_lcc_hvdc_sample!(recorder, runtime, index, energy_residual_w)
    linear = nonlinear_linear_system(runtime.network)
    recorder.time_s[index] = runtime.time_s
    recorder.rectifier_ac_voltage_v[:, index] .=
        linear.v[collect(runtime.rectifier_bus_nodes)]
    recorder.inverter_ac_voltage_v[:, index] .=
        linear.v[collect(runtime.inverter_bus_nodes)]
    recorder.rectifier_ac_current_a[:, index] .=
        _lcc_source_currents(runtime, :rectifier)
    recorder.inverter_ac_current_a[:, index] .=
        _lcc_source_currents(runtime, :inverter)
    for pole_index in eachindex(runtime.study.poles)
        recorder.rectifier_pole_voltage_v[pole_index, index] =
            linear.v[runtime.rectifier_pole_nodes[pole_index]] -
            linear.v[runtime.rectifier_neutral_node]
        recorder.inverter_pole_voltage_v[pole_index, index] =
            linear.v[runtime.inverter_pole_nodes[pole_index]] -
            linear.v[runtime.inverter_neutral_node]
        recorder.pole_current_a[pole_index, index] =
            _lcc_pole_current(runtime, pole_index)
        recorder.rectifier_firing_angle_rad[pole_index, index] =
            runtime.firing_angle_rad[1, pole_index]
        recorder.inverter_firing_angle_rad[pole_index, index] =
            runtime.firing_angle_rad[2, pole_index]
        recorder.rectifier_overlap_angle_rad[pole_index, index] =
            runtime.overlap_angle_rad[1, pole_index]
        recorder.inverter_overlap_angle_rad[pole_index, index] =
            runtime.overlap_angle_rad[2, pole_index]
        recorder.inverter_extinction_angle_rad[pole_index, index] =
            runtime.extinction_angle_rad[2, pole_index]
        dc_voltage = abs(recorder.rectifier_pole_voltage_v[pole_index, index])
        recorder.vdcol_current_order_a[pole_index, index] = min(
            runtime.current_reference_a[pole_index],
            FACTSLCCSystems.lcc_vdcol_current_order_a(runtime.study.vdcol, dc_voltage),
        )
        recorder.commutation_failure[pole_index, index] =
            runtime.commutation_failure[pole_index]
    end
    recorder.metallic_return_current_a[index] =
        _lcc_metallic_return_current(runtime)
    for (valve_index, valve) in enumerate(runtime.valves)
        recorder.requested_firing_state[valve_index, index] =
            valve.gate_driver.commanded_on
        recorder.applied_firing_state[valve_index, index] =
            valve.gate_driver.applied_on
        recorder.conducting_state[valve_index, index] = valve.closed
        recorder.junction_temperature_k[valve_index, index] =
            Nonlinear.power_semiconductor_extended_state(valve).junction_temperature_k
    end
    recorder.stored_energy_j[index] = _lcc_stored_energy(runtime)
    recorder.semiconductor_loss_w[index] = _lcc_semiconductor_loss(runtime)
    recorder.kcl_residual_a[index] = runtime.last_kcl_residual_a
    recorder.energy_residual_w[index] = energy_residual_w
    recorder.write_index = index
    return recorder
end

function prepare_switching_detailed_lcc_hvdc(
    study::FACTSLCCSystems.SwitchingDetailedLCCHVDCStudy,
)
    admitted_targets = length(study.poles) == 1 ?
        (:lcc, :positive_pole, :rectifier_ac, :inverter_ac,
            :current_order, :gamma_order) :
        (:lcc, :positive_pole, :negative_pole, :rectifier_ac, :inverter_ac,
            :current_order, :gamma_order)
    FACTSLCCSystems.validate_facts_lcc_event_calendar(
        study.specification;
        start_time_s=study.start_time_s,
        stop_time_s=study.stop_time_s,
        admitted_targets,
    )
    runtime = _seed_lcc_hvdc(study)
    sample_count = Int(round(
        (study.stop_time_s - study.start_time_s) /
            study.specification.timing.fixed_step_s,
    )) + 1
    integrator = LCCHVDCIntegrator(
        runtime,
        TimestepTransaction(runtime),
        LCCHVDCRecorder(length(study.poles), length(runtime.valves), sample_count),
        0,
        false,
        false,
        nothing,
        nothing,
    )
    _record_lcc_hvdc_sample!(integrator.recorder, runtime, 1, 0.0)
    return integrator
end

function _advance_switching_detailed_lcc_hvdc!(integrator)
    integrator.failed && throw(ArgumentError(
        "LCC-HVDC integrator is terminally failed: $(integrator.last_failure)",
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
    previous_energy = _lcc_stored_energy(runtime)
    previous_dispersive_line_energy = _lcc_dispersive_line_absorbed_energy(runtime)
    previous_semiconductor_energy = _lcc_semiconductor_dissipated_energy(runtime)
    previous_transformer_dissipation = _lcc_transformer_dissipated_energy(runtime)
    previous_state = BitVector(getfield.(runtime.valves, :closed))
    begin_timestep_transaction!(integrator.transaction)
    try
        accounting = LCCHVDCBalanceAccounting(runtime)
        command_changed = _lcc_apply_commands!(runtime, endpoint)
        control_changed = _lcc_update_controls!(runtime, endpoint)
        gate_changed = _lcc_command_valves!(runtime, endpoint)
        conduction_changed = _lcc_synchronize_conduction!(runtime, endpoint)
        topology_changed = command_changed || control_changed || gate_changed ||
            conduction_changed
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
                companion_method, substep_index) -> _observe_lcc_hvdc_substep!(
                    accounting,
                    runtime,
                    system,
                    time_s,
                    substep_s,
                    companion_method,
                    substep_index,
                ),
        )
        nonlinear_result.accepted || throw(something(nonlinear_result.failure))
        runtime.last_kcl_residual_a =
            nonlinear_result.diagnostics.maximum_kcl_residual_a
        runtime.time_s = endpoint
        _lcc_update_commutation!(runtime, endpoint)
        _lcc_record_topology_events!(runtime, previous_state, endpoint)
        semiconductor_increment = _lcc_semiconductor_dissipated_energy(runtime) -
            previous_semiconductor_energy
        transformer_increment = _lcc_transformer_dissipated_energy(runtime) -
            previous_transformer_dissipation
        dissipated_increment = accounting.resistive_dissipated_energy_j +
            semiconductor_increment + transformer_increment
        stored_energy = _lcc_stored_energy(runtime)
        dispersive_line_energy = _lcc_dispersive_line_absorbed_energy(runtime)
        energy_residual = (
            accounting.source_energy_j - dissipated_increment -
            (stored_energy - previous_energy) -
            (dispersive_line_energy - previous_dispersive_line_energy)
        ) / step
        runtime.source_energy_j += accounting.source_energy_j
        runtime.dissipated_energy_j += dissipated_increment
        runtime.maximum_relative_flux_residual = max(
            runtime.maximum_relative_flux_residual,
            accounting.maximum_relative_flux_residual,
        )
        commit_timestep_transaction!(integrator.transaction)
        integrator.accepted_step_index = next_step
        integrator.completed = next_step == final_step
        _record_lcc_hvdc_sample!(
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

function advance_switching_detailed_lcc_hvdc!(
    integrator::LCCHVDCIntegrator,
    accepted_step_count::Integer=1,
)
    count = Int(accepted_step_count)
    count >= 0 || throw(ArgumentError(
        "LCC-HVDC accepted-step count must be nonnegative",
    ))
    for _ in 1:count
        _advance_switching_detailed_lcc_hvdc!(integrator) || break
    end
    return integrator
end

function _lcc_hvdc_result(integrator)
    runtime = integrator.runtime
    recorder = integrator.recorder
    study = runtime.study
    linear = nonlinear_linear_system(runtime.network)
    terminal_voltage = vcat(
        linear.v[collect(runtime.rectifier_bus_nodes)],
        linear.v[collect(runtime.inverter_bus_nodes)],
        [linear.v[node] - linear.v[runtime.rectifier_neutral_node]
            for node in runtime.rectifier_pole_nodes],
        [linear.v[node] - linear.v[runtime.inverter_neutral_node]
            for node in runtime.inverter_pole_nodes],
    )
    terminal_current = vcat(
        _lcc_source_currents(runtime, :rectifier),
        _lcc_source_currents(runtime, :inverter),
        [_lcc_pole_current(runtime, index) for index in eachindex(study.poles)],
        _lcc_metallic_return_current(runtime),
    )
    stored_energy = _lcc_stored_energy(runtime)
    dispersive_line_energy = _lcc_dispersive_line_absorbed_energy(runtime)
    signature = bytes2hex(sha256(join((
        study.specification.signature_sha256,
        repr(runtime.time_s),
        join(repr.(terminal_voltage), ','),
        join(repr.(terminal_current), ','),
        join(Int.(getfield.(runtime.valves, :closed)), ','),
        join(repr.(runtime.firing_angle_rad), ','),
        join(repr.(runtime.overlap_angle_rad), ','),
        join(repr.(runtime.extinction_angle_rad), ','),
        join(Int.(runtime.commutation_failure), ','),
        repr(stored_energy),
        string(integrator.accepted_step_index),
        string(length(runtime.events)),
    ), '\n')))
    state = FACTSLCCSystems.FACTSLCCSystemState(
        runtime.time_s,
        terminal_voltage,
        terminal_current,
        BitVector(getfield.(getfield.(runtime.valves, :gate_driver), :commanded_on)),
        BitVector(getfield.(getfield.(runtime.valves, :gate_driver), :applied_on)),
        BitVector(getfield.(runtime.valves, :closed)),
        Float64[],
        first(_lcc_branch_flux_voltage(runtime)),
        [Nonlinear.power_semiconductor_extended_state(valve).thermal_stored_energy_j
            for valve in runtime.valves],
        vec(copy(runtime.control_integral)),
        vec(copy(runtime.firing_angle_rad)),
        vec(copy(runtime.overlap_angle_rad)),
        vec(copy(runtime.extinction_angle_rad)),
        stored_energy,
        runtime.dissipated_energy_j,
        integrator.accepted_step_index,
        length(runtime.events),
        signature,
    )
    stored_change = stored_energy - recorder.stored_energy_j[1]
    integrated_residual = runtime.source_energy_j - runtime.dissipated_energy_j -
        stored_change - dispersive_line_energy
    scale = max(
        abs(runtime.source_energy_j),
        abs(runtime.dissipated_energy_j),
        abs(stored_change),
        eps(Float64),
    )
    active_commutation_failure = any(runtime.commutation_failure)
    commutation_failure_count = count(
        event -> event.kind === :commutation_failure,
        runtime.events,
    )
    commutation_recovery_count = count(
        event -> event.kind === :commutation_recovery,
        runtime.events,
    )
    accepted = integrator.completed && !integrator.failed &&
        !any(runtime.commutation_failure)
    recorded = 1:recorder.write_index
    harmonic_metrics = Dict(
        :maximum_overlap_angle_rad => maximum(runtime.overlap_angle_rad),
        :minimum_extinction_angle_rad => minimum(runtime.extinction_angle_rad[2, :]),
        :maximum_metallic_return_current_a => maximum(
            abs,
            recorder.metallic_return_current_a,
        ),
        :commutation_failure_count => Float64(commutation_failure_count),
        :commutation_recovery_count => Float64(commutation_recovery_count),
    )
    merge!(
        harmonic_metrics,
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.rectifier_ac_voltage_v[:, recorded],
            study.source_frequency_hz;
            prefix=:rectifier_ac_voltage,
        ),
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.inverter_ac_voltage_v[:, recorded],
            study.source_frequency_hz;
            prefix=:inverter_ac_voltage,
        ),
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.rectifier_ac_current_a[:, recorded],
            study.source_frequency_hz;
            prefix=:rectifier_ac_current,
        ),
        FACTSLCCSystems.facts_lcc_three_phase_harmonic_metrics(
            recorder.time_s[recorded],
            recorder.inverter_ac_current_a[:, recorded],
            study.source_frequency_hz;
            prefix=:inverter_ac_current,
        ),
        FACTSLCCSystems.facts_lcc_dc_ripple_metrics(
            recorder.time_s[recorded],
            recorder.metallic_return_current_a[recorded],
            study.source_frequency_hz;
            prefix=:metallic_return_current,
        ),
    )
    for (pole_index, pole) in enumerate(study.poles)
        pole_label = pole.polarity > 0 ? :positive_pole : :negative_pole
        merge!(
            harmonic_metrics,
            FACTSLCCSystems.facts_lcc_dc_ripple_metrics(
                recorder.time_s[recorded],
                recorder.rectifier_pole_voltage_v[pole_index, recorded],
                study.source_frequency_hz;
                prefix=Symbol(pole_label, :_rectifier_voltage),
            ),
            FACTSLCCSystems.facts_lcc_dc_ripple_metrics(
                recorder.time_s[recorded],
                recorder.inverter_pole_voltage_v[pole_index, recorded],
                study.source_frequency_hz;
                prefix=Symbol(pole_label, :_inverter_voltage),
            ),
            FACTSLCCSystems.facts_lcc_dc_ripple_metrics(
                recorder.time_s[recorded],
                recorder.pole_current_a[pole_index, recorded],
                study.source_frequency_hz;
                prefix=Symbol(pole_label, :_current),
            ),
        )
    end
    result = FACTSLCCSystems.facts_lcc_system_result(
        study.specification,
        state;
        accepted,
        status=accepted ? :ok :
            active_commutation_failure ? :commutation_failure : :incomplete,
        initialization=integrator.initialization_report,
        events=runtime.events,
        maximum_kcl_residual_a=maximum(recorder.kcl_residual_a),
        relative_charge_residual=maximum(recorder.kcl_residual_a) /
            max(study.specification.rated_bases.current_a, eps(Float64)),
        relative_flux_residual=runtime.maximum_relative_flux_residual,
        relative_energy_residual=abs(integrated_residual) / scale,
        harmonic_metrics=harmonic_metrics,
        warnings=active_commutation_failure ?
            ["one or more LCC poles remain outside the admitted commutation/extinction boundary"] :
            commutation_failure_count > 0 ?
            ["one or more LCC commutation failures recovered within the declared hysteresis"] :
            String[],
    )
    return FACTSLCCSystems.SwitchingDetailedLCCHVDCTrace(
        recorder.time_s,
        recorder.rectifier_ac_voltage_v,
        recorder.inverter_ac_voltage_v,
        recorder.rectifier_ac_current_a,
        recorder.inverter_ac_current_a,
        recorder.rectifier_pole_voltage_v,
        recorder.inverter_pole_voltage_v,
        recorder.pole_current_a,
        recorder.metallic_return_current_a,
        recorder.requested_firing_state,
        recorder.applied_firing_state,
        recorder.conducting_state,
        recorder.rectifier_firing_angle_rad,
        recorder.inverter_firing_angle_rad,
        recorder.rectifier_overlap_angle_rad,
        recorder.inverter_overlap_angle_rad,
        recorder.inverter_extinction_angle_rad,
        recorder.vdcol_current_order_a,
        recorder.commutation_failure,
        recorder.stored_energy_j,
        recorder.semiconductor_loss_w,
        recorder.kcl_residual_a,
        recorder.energy_residual_w,
        recorder.junction_temperature_k,
        result,
    )
end

function execute_switching_detailed_lcc_hvdc!(integrator::LCCHVDCIntegrator)
    while _advance_switching_detailed_lcc_hvdc!(integrator)
    end
    return _lcc_hvdc_result(integrator)
end
