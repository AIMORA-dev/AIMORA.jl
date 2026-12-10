function _stamp_deck_source_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    rhs::AbstractVector{ComplexF64},
    parsed::DeckParser.DeckParseResult;
    bpa_control_startup::Bool = false,
    prescribed_source_rows::AbstractVector{Int} = Int[],
    prescribed_phasors::Dict{Int,ComplexF64} = Dict{Int,ComplexF64}(),
)
    source_conductance_by_node = Dict{Int,Float64}()
    for element in parsed.elements
        element isa TheveninSource || continue
        source_conductance_by_node[Int(element.node)] = Float64(element.g)
    end
    for (row_index, row) in pairs(DeckParser.deck_over5a_source_rows(parsed))
        node_value = Int(row.node_value)
        target_node = abs(node_value)
        active = !bpa_control_startup || DeckParser._active_steady_state_frequency_source(row)
        if node_value < 0
            abs(Int(row.iform)) in (11, 14) || continue
            active && (rhs[target_node] += _deck_source_voltage_phasor(row))
            continue
        end
        if row_index in prescribed_source_rows
            prescribed_phasors[target_node] = _deck_source_voltage_phasor(row)
            continue
        end
        conductance = get(source_conductance_by_node, target_node, 1.0e12)
        admittance = complex(conductance, 0.0)
        _stamp_complex_branch_admittance!(matrix, target_node, 0, admittance)
        active && (rhs[target_node] += admittance * _deck_source_voltage_phasor(row))
    end
    return matrix
end

function _stamp_bpa_fixed_startup_sources!(
    matrix::AbstractMatrix{ComplexF64},
    rhs::AbstractVector{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    partition::DeckParser.DeckSteadyStateFrequencyPartition,
)
    rows = DeckParser.deck_over5a_source_rows(parsed)
    fixed_voltages = Dict{Int,ComplexF64}()
    auxiliary_nodes = zeros(Int, length(rows))
    for index in partition.active_source_row_indices
        row = rows[index]
        if index < length(rows) && rows[index + 1].iform == 18
            auxiliary_nodes[index] = Int(rows[index + 1].time1)
        elseif row.node_value > 0 || row.tstart == 5432.0
            node = abs(row.node_value)
            phasor = _deck_source_voltage_phasor(row)
            fixed_voltages[node] = get(fixed_voltages, node, 0.0im) + phasor
        end
    end
    for index in partition.active_source_row_indices
        row = rows[index]
        node = abs(row.node_value)
        current_source = row.node_value < 0 && row.tstart != 5432.0
        # OVER9 disables a steady-state current source on a voltage-fixed
        # bus before OVER10 routes any remaining predecessor to its auxiliary.
        current_source && haskey(fixed_voltages, node) && continue
        auxiliary = auxiliary_nodes[index]
        if auxiliary != 0
            rhs[auxiliary] += _deck_source_voltage_phasor(row)
        elseif current_source
            rhs[node] += _deck_source_voltage_phasor(row)
        end
    end
    for element in parsed.elements
        element isa IdealTransformerVoltageConstraint || continue
        auxiliary = element.constraint_node
        for (node, coefficient) in zip(element.terminal_nodes, element.terminal_coefficients)
            matrix[auxiliary, node] -= coefficient
            matrix[node, auxiliary] -= coefficient
        end
    end
    return fixed_voltages
end

function _stamp_coupled_lumped_sequence_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed);
    formulation::AbstractEMTHarmonicFormulation=PhysicalFrequencyFormulation(),
    bpa_fixed_source_startup::Bool=false,
)
    default_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    for impedance in DeckParser.deck_coupled_lumped_sequence_impedances(parsed)
        # OVER8 takes XOPTBR from the first stored branch of the group.
        input_frequency_hz = DeckParser.fixed_branch_reactance_frequency_hz(
            parsed, impedance,
        )
        input_angular_frequency = 2.0 * pi *
            (input_frequency_hz > 0.0 ? input_frequency_hz : default_frequency_hz)
        card_inductance_scale = DeckParser.fixed_card_branch_timestep_inductance(1.0, input_frequency_hz)
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            vcat(impedance.from_node_indices, impedance.to_node_indices),
            default_frequency_hz,
        )
        reactive_frequency = _emt_reactive_angular_frequency(
            formulation,
            2.0 * pi * frequency_hz,
        )
        reactance_scale = bpa_fixed_source_startup ?
            reactive_frequency * card_inductance_scale :
            reactive_frequency / input_angular_frequency
        phase_impedance = ComplexF64.(
            impedance.phase_resistance_matrix,
            reactance_scale .* impedance.phase_inductance_matrix,
        )
        _stamp_complex_phase_admittance!(
            matrix,
            impedance.from_node_indices,
            impedance.to_node_indices,
            inv(phase_impedance),
        )
    end
    return matrix
end

function _generator_equivalent_modal_admittance(branch, angular_frequency::Float64)
    series_inductance = im * angular_frequency * branch.inductance_h
    damping_resistance = branch.damping_resistance_ohm
    damped_inductance =
        damping_resistance > 0.0 && branch.inductance_h > 0.0 ?
        (series_inductance * damping_resistance) /
        (series_inductance + damping_resistance) :
        series_inductance
    series_capacitance =
        branch.capacitance_f > 0.0 ?
        inv(im * angular_frequency * branch.capacitance_f) :
        complex(0.0, 0.0)
    return inv(branch.resistance_ohm + damped_inductance + series_capacitance)
end

function _stamp_generator_equivalent_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed);
    formulation::AbstractEMTHarmonicFormulation=PhysicalFrequencyFormulation(),
)
    default_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    for row in DeckParser.deck_generator_equivalent_rows(parsed)
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            vcat(row.from_node_indices, row.to_node_indices),
            default_frequency_hz,
        )
        angular_frequency = _emt_reactive_angular_frequency(
            formulation,
            2.0 * pi * frequency_hz,
        )
        nph = length(row.from_node_indices)
        zero_admittance = sum(
            _generator_equivalent_modal_admittance(branch_row.branch, angular_frequency)
            for branch_row in row.zero_mode_branches
        )
        positive_admittance = sum(
            _generator_equivalent_modal_admittance(branch_row.branch, angular_frequency)
            for branch_row in row.positive_mode_branches
        )
        diagonal =
            (zero_admittance + (nph - 1) * positive_admittance) / nph
        off_diagonal = (zero_admittance - positive_admittance) / nph
        phase_admittance = fill(off_diagonal, nph, nph)
        for phase in 1:nph
            phase_admittance[phase, phase] = diagonal
        end
        _stamp_complex_phase_admittance!(
            matrix,
            row.from_node_indices,
            row.to_node_indices,
            phase_admittance,
        )
    end
    return matrix
end

function _stamp_coupled_lumped_phase_pi_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed);
    formulation::AbstractEMTHarmonicFormulation=PhysicalFrequencyFormulation(),
)
    default_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    for section in DeckParser.deck_coupled_lumped_phase_pi_sections(parsed)
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            vcat(section.from_node_indices, section.to_node_indices),
            default_frequency_hz,
        )
        angular_frequency = _emt_reactive_angular_frequency(
            formulation,
            2.0 * pi * frequency_hz,
        )
        phase_impedance = ComplexF64.(
            section.phase_resistance_matrix,
            angular_frequency .* section.phase_inductance_matrix,
        )
        _stamp_complex_phase_admittance!(
            matrix,
            section.from_node_indices,
            section.to_node_indices,
            inv(phase_impedance),
        )
        phase_shunt = (0.5im * angular_frequency) .* section.phase_capacitance_matrix
        ground_nodes = zeros(Int, section.phase_count)
        _stamp_complex_phase_admittance!(
            matrix,
            section.from_node_indices,
            ground_nodes,
            phase_shunt,
        )
        _stamp_complex_phase_admittance!(
            matrix,
            section.to_node_indices,
            ground_nodes,
            phase_shunt,
        )
    end
    return matrix
end

function _stamp_cascaded_phase_pi_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed);
    formulation::AbstractEMTHarmonicFormulation=PhysicalFrequencyFormulation(),
)
    default_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    for equivalent in DeckParser.deck_cascaded_phase_pi_equivalents(parsed)
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            vcat(equivalent.from_node_indices, equivalent.to_node_indices),
            default_frequency_hz,
        )
        equivalent_frequency_hz = _emt_reactive_angular_frequency(
            formulation,
            2.0 * pi * frequency_hz,
        ) / (2.0 * pi)
        frequency_equivalent =
            isapprox(
                equivalent.frequency_hz,
                equivalent_frequency_hz;
                atol = 1.0e-12,
                rtol = 1.0e-12,
            ) ?
            equivalent :
            cascaded_phase_pi_equivalent(
                equivalent.name,
                equivalent.blocks,
                equivalent_frequency_hz,
            )
        node_indices = vcat(
            frequency_equivalent.from_node_indices,
            frequency_equivalent.to_node_indices,
        )
        for local_column in eachindex(node_indices)
            column = node_indices[local_column]
            column == 0 && continue
            for local_row in eachindex(node_indices)
                row = node_indices[local_row]
                row == 0 && continue
                matrix[row, column] +=
                    frequency_equivalent.terminal_admittance_s[
                        local_row,
                        local_column,
                    ]
            end
        end
    end
    return matrix
end

function _scalar_distributed_line_pi(modal_state, frequency_hz::Float64)
    return _distributed_line_modal_pi_term(
        only(modal_state.modal_signed_characteristic_impedances),
        only(modal_state.modal_total_resistances),
        only(modal_state.modal_propagation_times_s),
        2.0 * pi * frequency_hz,
    )
end

function _stamp_distributed_line_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed),
)
    constants_rows = DeckParser.deck_distributed_transposed_line_constants(parsed)
    modal_states = DeckParser.deck_distributed_transposed_line_modal_branch_states(parsed)
    ground_nodes = fill(0, 3)
    default_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    for (index, constants) in enumerate(constants_rows)
        modal_state = modal_states[index]
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            vcat(modal_state.from_node_indices, modal_state.to_node_indices),
            default_frequency_hz,
        )
        equivalent = distributed_transposed_line_steady_state_pi_equivalent(
            constants;
            steady_state_frequency_hz = frequency_hz,
            storage_start_index = 1,
            name = Symbol("mixed_frequency_distributed_line_pi_", index),
        )
        _stamp_complex_phase_admittance!(
            matrix,
            modal_state.from_node_indices,
            modal_state.to_node_indices,
            inv(equivalent.phase_series_impedance_matrix),
        )
        _stamp_complex_phase_admittance!(
            matrix,
            modal_state.from_node_indices,
            ground_nodes,
            equivalent.phase_shunt_admittance_matrix,
        )
        _stamp_complex_phase_admittance!(
            matrix,
            modal_state.to_node_indices,
            ground_nodes,
            equivalent.phase_shunt_admittance_matrix,
        )
    end
    for modal_state in DeckParser._deck_single_phase_distributed_line_modal_branch_states(parsed)
        from_node = only(modal_state.from_node_indices)
        to_node = only(modal_state.to_node_indices)
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition, (from_node, to_node), default_frequency_hz,
        )
        equivalent = _scalar_distributed_line_pi(modal_state, frequency_hz)
        _stamp_complex_branch_admittance!(matrix, from_node, to_node, inv(equivalent.series_impedance))
        _stamp_complex_branch_admittance!(matrix, from_node, 0, equivalent.shunt_admittance)
        _stamp_complex_branch_admittance!(matrix, to_node, 0, equivalent.shunt_admittance)
    end
    for element in parsed.elements
        element isa ComplexModalBergeronLine || continue
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            vcat(element.from_nodes, element.to_nodes),
            default_frequency_hz,
        )
        terminal_admittance =
            complex_modal_bergeron_steady_state_terminal_admittance(
                element,
                frequency_hz,
            )
        nodes = vcat(element.from_nodes, element.to_nodes)
        for column in eachindex(nodes), row in eachindex(nodes)
            row_node = nodes[row]
            column_node = nodes[column]
            row_node == 0 && continue
            column_node == 0 && continue
            matrix[row_node, column_node] +=
                terminal_admittance[row, column]
        end
    end
    return matrix
end

function _stamp_semlyen_line_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed),
)
    any(element -> element isa HistoricalMartiLine && _marti_uses_real_projection(element),
        parsed.elements) && throw(ArgumentError(
        "historical JMARTI real-projection replay supports cold time-domain execution only",
    ))
    options = DeckParser.deck_fixed_time_horizon_options(parsed)
    default_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    lines = vcat(
        DeckParser.deck_semlyen_line_elements(parsed, options.dt_s),
        DeckParser.deck_rational_frequency_line_elements(parsed, options.dt_s),
        SemlyenFrequencyDependentLine[
            element.line for element in parsed.elements if element isa HistoricalMartiLine
        ],
    )
    for line in lines
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            vcat(line.from_nodes, line.to_nodes),
            default_frequency_hz,
        )
        terminal_admittance =
            semlyen_line_steady_state_terminal_admittance(line, frequency_hz)
        nodes = vcat(line.from_nodes, line.to_nodes)
        for column in eachindex(nodes), row in eachindex(nodes)
            row_node = nodes[row]
            column_node = nodes[column]
            row_node == 0 && continue
            column_node == 0 && continue
            matrix[row_node, column_node] += terminal_admittance[row, column]
        end
    end
    return matrix
end

function _stamp_sampled_frequency_line_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    parsed::DeckParser.DeckParseResult,
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed);
    startup::Bool=false,
)
    options = DeckParser.deck_fixed_time_horizon_options(parsed)
    default_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    for line in DeckParser.deck_sampled_frequency_line_elements(parsed, options.dt_s)
        nodes = if line isa SampledCurrentWaveLineGroup
            DeckParser._deck_supports_periodic_sampled_current_wave_group(parsed) ||
                throw(ArgumentError("sampled current-wave group does not have a supported periodic inlet"))
            vcat(line.state.from_nodes, line.state.to_nodes)
        elseif line isa SampledFrequencyDependentLineGroup
            vcat(line.from_nodes, line.to_nodes)
        elseif line isa SampledCurrentWaveLine
            [line.state.a, line.state.b]
        else
            [line.a, line.b]
        end
        frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            nodes,
            default_frequency_hz,
        )
        terminal_admittance = startup && line isa SampledCurrentWaveLine ?
            sampled_line_startup_terminal_admittance(line, frequency_hz) :
            sampled_line_steady_state_terminal_admittance(line, frequency_hz)
        for column in eachindex(nodes), row in eachindex(nodes)
            row_node = nodes[row]
            column_node = nodes[column]
            row_node == 0 && continue
            column_node == 0 && continue
            matrix[row_node, column_node] += terminal_admittance[row, column]
        end
    end
    return matrix
end

function _stamp_saturated_transformer_steady_state_admittance!(
    matrix::AbstractMatrix{ComplexF64},
    transformer_admittance,
)
    for index in eachindex(transformer_admittance.scalar_branch_from_node_indices)
        _stamp_complex_branch_admittance!(
            matrix,
            transformer_admittance.scalar_branch_from_node_indices[index],
            transformer_admittance.scalar_branch_to_node_indices[index],
            transformer_admittance.scalar_branch_admittances[index],
        )
    end
    for index in eachindex(transformer_admittance.ideal_low_branch_from_node_indices)
        _stamp_complex_phase_admittance!(
            matrix,
            [
                transformer_admittance.ideal_low_branch_from_node_indices[index],
                transformer_admittance.ideal_internal_branch_from_node_indices[index],
            ],
            [
                transformer_admittance.ideal_low_branch_to_node_indices[index],
                transformer_admittance.ideal_internal_branch_to_node_indices[index],
            ],
            ComplexF64[
                transformer_admittance.ideal_low_branch_admittances[index] transformer_admittance.ideal_mutual_branch_admittances[index]
                transformer_admittance.ideal_mutual_branch_admittances[index] transformer_admittance.ideal_internal_branch_admittances[index]
            ],
        )
    end
    for index in eachindex(transformer_admittance.linearized_nonlinear_branch_from_node_indices)
        _stamp_complex_branch_admittance!(
            matrix,
            transformer_admittance.linearized_nonlinear_branch_from_node_indices[index],
            transformer_admittance.linearized_nonlinear_branch_to_node_indices[index],
            transformer_admittance.linearized_nonlinear_branch_admittances[index],
        )
    end
    for index in eachindex(transformer_admittance.magnetizing_branch_from_node_indices)
        _stamp_complex_branch_admittance!(
            matrix,
            transformer_admittance.magnetizing_branch_from_node_indices[index],
            transformer_admittance.magnetizing_branch_to_node_indices[index],
            transformer_admittance.magnetizing_branch_admittances[index],
        )
    end
    return matrix
end

function _deck_steady_state_nodal_equations(
    parsed::DeckParser.DeckParseResult,
    node_count::Int;
    include_induction_machines::Bool=true,
    bpa_fixed_source_startup::Bool=false,
    bpa_control_startup::Bool=false,
    excluded_universal_machine_indices::AbstractVector{<:Integer}=Int[],
    transformer_admittance=nothing,
    prescribed_source_rows::AbstractVector{Int}=Int[],
    prescribed_phasors::Dict{Int,ComplexF64}=Dict{Int,ComplexF64}(),
    frequency_partition::DeckParser.DeckSteadyStateFrequencyPartition=
        DeckParser.deck_steady_state_frequency_partition(parsed),
    formulation::AbstractEMTHarmonicFormulation=PhysicalFrequencyFormulation(),
    default_frequency_hz::Float64=_deck_steady_state_frequency_hz(parsed),
)
    admittance = zeros(ComplexF64, node_count, node_count)
    rhs = zeros(ComplexF64, node_count)
    _stamp_deck_branch_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition,
        include_fixed_series_rlc = bpa_fixed_source_startup,
        excluded_universal_machine_indices =
            excluded_universal_machine_indices,
        formulation=formulation,
    )
    _stamp_hysteretic_inductor_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition;
        formulation=formulation,
    )
    _stamp_piecewise_nonlinear_inductor_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition;
        formulation=formulation,
    )
    include_induction_machines &&
        _stamp_deck_induction_machine_steady_state_admittance!(
            admittance,
            parsed,
            frequency_partition,
        )
    _stamp_deck_open_switch_steady_state_admittance!(admittance, parsed)
    bpa_fixed_source_startup ||
        _stamp_deck_source_steady_state_admittance!(
            admittance, rhs, parsed; bpa_control_startup, prescribed_source_rows, prescribed_phasors,
        )
    _stamp_named_basic_harmonic_elements!(
        admittance,
        rhs,
        parsed,
        default_frequency_hz,
        formulation,
    )
    _stamp_coupled_lumped_sequence_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition,
        formulation=formulation,
        bpa_fixed_source_startup=bpa_fixed_source_startup,
    )
    _stamp_generator_equivalent_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition,
        formulation=formulation,
    )
    _stamp_coupled_lumped_phase_pi_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition,
        formulation=formulation,
    )
    _stamp_cascaded_phase_pi_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition,
        formulation=formulation,
    )
    _stamp_distributed_line_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition,
    )
    _stamp_sampled_frequency_line_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition;
        startup=bpa_fixed_source_startup,
    )
    _stamp_semlyen_line_steady_state_admittance!(
        admittance,
        parsed,
        frequency_partition,
    )
    transformer_admittance === nothing ||
        _stamp_saturated_transformer_steady_state_admittance!(admittance, transformer_admittance)
    zeroed_universal_machine_branch_pairs = Tuple{Int,Int}[
        (row.from_node_value, row.to_node_value)
        for row in DeckParser.deck_universal_machine_generated_branch_rows(parsed)
        if row.machine_index in excluded_universal_machine_indices &&
           row.from_node_value != row.to_node_value
    ]
    switch_representatives = _steady_state_closed_switch_representatives(
        parsed,
        node_count;
        additional_closed_node_pairs =
            zeroed_universal_machine_branch_pairs,
        include_grounded_constraints=true,
    )
    return admittance, rhs, switch_representatives
end

function _deck_external_steady_state_thevenin(
    parsed::DeckParser.DeckParseResult,
    node_index::Integer,
)
    node_count = maximum(values(parsed.node_map); init = 0)
    node = Int(node_index)
    1 <= node <= node_count ||
        throw(ArgumentError("steady-state Thevenin node is outside the deck network"))
    admittance, rhs, switch_representatives = _deck_steady_state_nodal_equations(
        parsed,
        node_count;
        include_induction_machines = false,
    )
    open_circuit_phasors = _solve_grouped_steady_state_admittance(
        admittance,
        rhs,
        switch_representatives,
    )
    unit_injection = zeros(ComplexF64, node_count)
    unit_injection[node] = 1.0
    driving_point_response = _solve_grouped_steady_state_admittance(
        admittance,
        unit_injection,
        switch_representatives,
    )
    return (
        source = :deck_external_steady_state_thevenin,
        node_index = node,
        voltage_phasor = open_circuit_phasors[node],
        impedance = driving_point_response[node],
        node_voltage_phasors = open_circuit_phasors,
        admittance = admittance,
        rhs = rhs,
        switch_representatives = switch_representatives,
    )
end

function _deck_external_steady_state_voltage_phasors(
    parsed::DeckParser.DeckParseResult,
    current_injections::AbstractDict{<:Integer,<:Complex},
    ;
    excluded_universal_machine_indices::AbstractVector{<:Integer}=Int[],
)
    node_map = Dict{Symbol,Int}(parsed.node_map)
    node_count = maximum(values(node_map); init = 0)
    admittance, rhs, switch_representatives = _deck_steady_state_nodal_equations(
        parsed,
        node_count;
        include_induction_machines = false,
        excluded_universal_machine_indices,
    )
    for (node_value, injection) in current_injections
        node = Int(node_value)
        1 <= node <= node_count ||
            throw(ArgumentError("steady-state current injection node is outside the deck network"))
        rhs[node] += ComplexF64(injection)
    end
    topology_diagnostics = _grouped_steady_state_diagnostics(
        admittance,
        rhs,
        switch_representatives,
    )
    node_voltage_phasors = something(topology_diagnostics.solution)
    return (
        source = :deck_external_steady_state_voltage_phasors,
        outcome = :steady_state_initial_voltage_sample,
        steady_state_frequency_hz = _deck_steady_state_frequency_hz(parsed),
        timestep_s = DeckParser.deck_fixed_time_horizon_options(parsed).dt_s,
        node_map = node_map,
        node_names = ordered_node_names(node_map),
        node_voltage_phasors = node_voltage_phasors,
        node_voltage_values = real.(node_voltage_phasors),
        topology_diagnostics,
        steady_state_admittance = admittance,
        steady_state_source_injection_phasors = rhs,
        steady_state_switch_representatives = switch_representatives,
    )
end

function deck_steady_state_voltage_phasors(
    parsed::DeckParser.DeckParseResult;
    saturated_transformer_intake = nothing,
    winding_number::Int = 1,
    bpa_fixed_source_startup::Bool = false,
    bpa_control_startup::Bool = false,
    type4_machine_index::Union{Nothing,Int} = nothing,
)
    node_map = Dict{Symbol,Int}(parsed.node_map)
    frequency_partition = DeckParser.deck_steady_state_frequency_partition(parsed)
    branch_assembly = nothing
    interconnection_branches = ()
    transformer_frequency_hz = _deck_steady_state_frequency_hz(parsed)
    if saturated_transformer_intake !== nothing
        arrays = saturated_transformer_nonlinear_arrays(saturated_transformer_intake)
        physical_node_map = _saturated_transformer_physical_node_map(parsed, arrays)
        transformer_frequency_hz = _steady_state_terminal_frequency_hz(
            frequency_partition,
            _saturated_transformer_frequency_node_indices(
                physical_node_map,
                arrays,
                length(frequency_partition.node_frequencies_hz),
            ),
            transformer_frequency_hz,
        )
        branch_assembly = saturated_transformer_winding_branch_assembly(
            arrays,
            physical_node_map;
            nonlinear_winding_number = winding_number,
            reference_node_index = 0,
        )
        node_map = _saturated_transformer_augmented_node_map(
            physical_node_map,
            branch_assembly,
        )
        interconnection_branches = _saturated_transformer_interconnection_branches!(
            node_map, branch_assembly, saturated_transformer_intake, 2pi * transformer_frequency_hz,
        )
    end
    node_count = maximum(values(node_map); init = 0)
    transformer_admittance = saturated_transformer_intake === nothing ? nothing :
        saturated_transformer_steady_state_branch_admittance(
            saturated_transformer_intake,
            physical_node_map;
            nonlinear_winding_number = winding_number,
            reference_node_index = 0,
            reactance_units = 2.0 * pi * transformer_frequency_hz,
        )
    prescribed_source_rows = type4_machine_index === nothing ? Int[] :
        _deck_type4_prescribed_stator_rows(parsed, type4_machine_index, frequency_partition)
    prescribed_phasors = Dict{Int,ComplexF64}()
    admittance, rhs, switch_representatives = _deck_steady_state_nodal_equations(
        parsed,
        node_count;
        transformer_admittance = transformer_admittance,
        frequency_partition = frequency_partition,
        bpa_fixed_source_startup,
        bpa_control_startup,
        prescribed_source_rows,
        prescribed_phasors,
    )
    for branch in interconnection_branches
        _stamp_complex_phase_admittance!(
            admittance, branch.a, branch.b, _coupled_inductive_steady_state_admittance(branch),
        )
    end
    fixed_node_phasors = bpa_fixed_source_startup ?
        _stamp_bpa_fixed_startup_sources!(admittance, rhs, parsed, frequency_partition) :
        isempty(prescribed_phasors) ? nothing : prescribed_phasors
    topology_diagnostics = _grouped_steady_state_diagnostics(
        admittance,
        rhs,
        switch_representatives;
        fixed_node_phasors,
    )
    node_voltage_phasors = something(topology_diagnostics.solution)
    output_node_indices = DeckParser.deck_over16_output_node_indices(parsed)
    output_voltage_values = Float64[
        index == 0 ? 0.0 : real(node_voltage_phasors[index])
        for index in output_node_indices
    ]
    return (
        source = bpa_fixed_source_startup ?
            :bpa_fixed_source_startup_voltage_phasors : :deck_steady_state_voltage_phasors,
        outcome = :steady_state_initial_voltage_sample,
        steady_state_frequency_hz = _deck_steady_state_frequency_hz(parsed),
        saturated_transformer_frequency_hz = transformer_frequency_hz,
        node_steady_state_frequencies_hz = copy(frequency_partition.node_frequencies_hz),
        node_frequency_source_row_indices =
            copy(frequency_partition.node_source_row_indices),
        source_frequency_successor_indices =
            copy(frequency_partition.source_successor_indices),
        steady_state_frequency_subnetwork_count =
            length(frequency_partition.subnetwork_node_indices),
        timestep_s = DeckParser.deck_fixed_time_horizon_options(parsed).dt_s,
        node_map = node_map,
        node_names = ordered_node_names(node_map),
        node_voltage_phasors = node_voltage_phasors,
        node_voltage_values = real.(node_voltage_phasors),
        topology_diagnostics,
        steady_state_admittance = admittance,
        steady_state_source_injection_phasors = rhs,
        steady_state_switch_representatives = switch_representatives,
        output_node_indices = output_node_indices,
        output_voltage_values = output_voltage_values,
        source_row_count = length(DeckParser.deck_over5a_source_rows(parsed)),
        coupled_lumped_sequence_count =
            length(DeckParser.deck_coupled_lumped_sequence_impedances(parsed)),
        generator_equivalent_count =
            length(DeckParser.deck_generator_equivalent_rows(parsed)),
        coupled_lumped_phase_pi_section_count =
            length(DeckParser.deck_coupled_lumped_phase_pi_sections(parsed)),
        cascaded_phase_pi_equivalent_count =
            length(DeckParser.deck_cascaded_phase_pi_equivalents(parsed)),
        distributed_transposed_line_count =
            length(DeckParser.deck_distributed_transposed_line_modal_branch_states(parsed)),
        saturated_transformer_branch_count =
            transformer_admittance === nothing ? 0 : transformer_admittance.branch_count,
        saturated_transformer_ideal_branch_count =
            transformer_admittance === nothing ? 0 : transformer_admittance.ideal_branch_count,
        saturated_transformer_linearized_nonlinear_branch_count =
            transformer_admittance === nothing ? 0 :
            transformer_admittance.linearized_nonlinear_branch_count,
        saturated_transformer_ideal_primary_storage_coefficients =
            transformer_admittance === nothing ? Float64[] :
            copy(transformer_admittance.ideal_primary_storage_coefficients),
        saturated_transformer_ideal_mutual_storage_coefficients =
            transformer_admittance === nothing ? Float64[] :
            copy(transformer_admittance.ideal_mutual_storage_coefficients),
        saturated_transformer_ideal_secondary_storage_coefficients =
            transformer_admittance === nothing ? Float64[] :
            copy(transformer_admittance.ideal_secondary_storage_coefficients),
    )
end

struct DeckScalarBranchInitialHistory
    current_a::Float64
    capacitor_voltage_v::Float64
    terminal_voltage_v::Float64
end

struct DeckCoupledBranchInitialHistory
    series_current_a::Vector{Float64}
    card_terminal_voltage_v::Vector{Float64}
end

struct DeckDistributedLineInitialHistory
    from_voltage_v::Vector{ComplexF64}
    to_voltage_v::Vector{ComplexF64}
    from_current_a::Vector{ComplexF64}
    to_current_a::Vector{ComplexF64}
    frequency_hz::Float64
end

function _bpa_supported_branch_table_owners(
    parsed::DeckParser.DeckParseResult,
    line_element_type = Union{},
)
    # Some fixed branch cards are assembled later and do not appear in
    # either the immediate elements or the OVER2 scalar record vector.
    line_owners = (
        parsed.bergeron_line_rows, parsed.cascaded_pi_request_rows,
        parsed.sampled_frequency_line_rows, parsed.semlyen_line_groups,
        parsed.rational_frequency_line_groups, parsed.generator_equivalent_rows,
        parsed.universal_machine_section_rows, parsed.synchronous_machine_terminal_voltage_rows,
    )
    return all(isempty, line_owners) &&
        iszero(get(parsed.card_counts, :fixed_card_saturated_transformer_intake, 0)) &&
        all(branch -> branch.source_kind == :scalar && branch.branch_type == 0,
            parsed.over2_branch_rows) &&
        all(element -> element isa Union{
            ConductanceBranch, SeriesRLBranch, SeriesRLCBranch, CapacitorBranch,
            TheveninSource, CurrentInjection, line_element_type,
        }, parsed.elements)
end

function _bpa_unexpanded_scalar_branch_table(parsed::DeckParser.DeckParseResult)
    return isempty(parsed.coupled_phase_pi_section_rows) &&
        isempty(parsed.coupled_line_rows) && _bpa_supported_branch_table_owners(parsed)
end

function _bpa_initial_history_branch_slots(parsed::DeckParser.DeckParseResult)
    _bpa_supported_branch_table_owners(
        parsed, DeckParser.DistributedTransposedLineCompanionAdmittance,
    ) &&
    isempty(parsed.over5_switch_rows) &&
    !_deck_has_nonlinear_runtime_owners(parsed) || return nothing

    all(row -> row.reference_kind == :none, parsed.coupled_phase_pi_section_rows) &&
    all(row -> ismissing(row.reference_from_node_value) &&
               ismissing(row.reference_to_node_value), parsed.coupled_line_rows) ||
        return nothing

    pi_groups = DeckParser._coupled_phase_pi_row_groups(parsed.coupled_phase_pi_section_rows)
    sequence_groups = DeckParser._coupled_lumped_sequence_row_groups(parsed.coupled_line_rows)
    distributed_groups = DeckParser._distributed_transposed_line_row_groups(parsed.coupled_line_rows)
    sum(length, pi_groups; init = 0) == length(parsed.coupled_phase_pi_section_rows) ||
        return nothing
    sum(length, sequence_groups; init = 0) + sum(length, distributed_groups; init = 0) ==
        length(parsed.coupled_line_rows) || return nothing

    # OVER2 allocates one slot per physical phase in input order.
    slots = [(line_no = row.line_no,
              terminals = (row.from_node_value, row.to_node_value),
              scalar_index = index)
             for (index, row) in enumerate(parsed.over2_branch_rows)]
    for rows in (parsed.coupled_phase_pi_section_rows, parsed.coupled_line_rows), row in rows
        push!(slots, (line_no = row.line_no,
                      terminals = (row.from_node_value, row.to_node_value),
                      scalar_index = 0))
    end
    allunique(slot -> slot.line_no, slots) || return nothing
    return sort!(slots; by = slot -> slot.line_no)
end

function _deck_initial_history_branch(parsed, condition)
    image = DeckParser.fixed_image(condition.raw_text)
    branch_field = DeckParser.fixed_field(image, 75, 80)
    branch_index = isempty(branch_field) ? 0 : tryparse(Int, branch_field)
    branch_index === nothing && throw(ArgumentError(
        "line $(condition.line_no): invalid BPA initial-history branch index",
    ))
    terminals = (condition.node_index, coalesce(condition.reference_node_index, 0))
    branches = parsed.over2_branch_rows
    expanded = !isempty(parsed.coupled_phase_pi_section_rows) ||
               !isempty(parsed.coupled_line_rows)
    if branch_index <= 0 && !expanded
        scalar_index = findfirst(branches) do branch
            (branch.from_node_value, branch.to_node_value) == terminals
        end
        scalar_index === nothing && throw(ArgumentError(
            "line $(condition.line_no): no BPA initial-history branch matches the oriented terminals",
        ))
    else
        slots = _bpa_initial_history_branch_slots(parsed)
        slots === nothing && throw(ArgumentError(
            "line $(condition.line_no): BPA initial-history branch selection requires a supported fixed branch table",
        ))
        if branch_index <= 0
            branch_index = findfirst(slot -> slot.terminals == terminals, slots)
            branch_index === nothing && throw(ArgumentError(
                "line $(condition.line_no): no BPA initial-history branch matches the oriented terminals",
            ))
        elseif !checkbounds(Bool, slots, branch_index) || slots[branch_index].terminals != terminals
            throw(ArgumentError(
                "line $(condition.line_no): BPA initial-history branch index $branch_index does not match the oriented terminals",
            ))
        end
        slot = slots[branch_index]
        scalar_index = slot.scalar_index
        if scalar_index == 0
            position = findfirst(row -> row.line_no == slot.line_no,
                parsed.coupled_phase_pi_section_rows)
            if position !== nothing
                row = parsed.coupled_phase_pi_section_rows[position]
                row.phase_index == 1 && return row
            else
                position = findfirst(row -> row.line_no == slot.line_no, parsed.coupled_line_rows)
                if position !== nothing
                    row = parsed.coupled_line_rows[position]
                    row.phase_index == 1 &&
                    row.line_kind in (:mutual_source_equivalent, :distributed_transmission_line) &&
                    return row
                end
            end
            throw(ArgumentError(
                "line $(condition.line_no): BPA initial-history branch index $branch_index selects a coupled branch with unsupported explicit history",
            ))
        end
    end
    branch = branches[scalar_index]
    return branch.branch_kind in (:capacitor, :series_rl, :series_rlc) ? branch : nothing
end

function _bpa_indexed_initial_voltage_bus_order(parsed::DeckParser.DeckParseResult)
    branches = parsed.over2_branch_rows
    sources = parsed.over5a_source_rows
    # OVER6/7 number the ground and active scalar network before source
    # buses. Expansion, switching and exceptional source ordering need
    # their own original bus-table reconstruction.
    isempty(parsed.over5_switch_rows) &&
    _bpa_unexpanded_scalar_branch_table(parsed) &&
    !_deck_has_nonlinear_runtime_owners(parsed) &&
    all(source -> source.node_value > 0 && source.iform in (11, 14) &&
                  source.tstart != -9988.0, sources) || throw(ArgumentError(
        "an indexed BPA node voltage requires a supported fixed scalar bus table",
    ))

    fixed_nodes = BitSet(source.node_value for source in sources)
    nodes = union(BitSet((0,)), fixed_nodes)
    for branch in branches
        push!(nodes, branch.from_node_value, branch.to_node_value)
    end
    neighbors = Dict(node => BitSet() for node in nodes)
    for branch in branches
        a, b = branch.from_node_value, branch.to_node_value
        (a == 0 || b == 0 || a == b) && continue
        push!(neighbors[a], b)
        push!(neighbors[b], a)
    end

    # The original algorithm uses the newest entry at each degree. A
    # neighbor is reinserted only when its degree changes after fill-in.
    remaining = setdiff(nodes, fixed_nodes)
    priority = Dict(node => position for (position, node) in enumerate(nodes))
    clock = length(nodes)
    order = Int[]
    while !isempty(remaining)
        node = argmin(n -> (length(neighbors[n]), -priority[n]), remaining)
        delete!(remaining, node)
        push!(order, node)
        adjacent = neighbors[node]
        for other in adjacent
            connections = neighbors[other]
            previous_degree = length(connections)
            delete!(connections, node)
            union!(connections, adjacent)
            delete!(connections, other)
            if other in remaining && length(connections) != previous_degree
                clock += 1
                priority[other] = clock
            end
        end
    end
    ground = findfirst(iszero, order)
    order[1], order[ground] = order[ground], order[1]
    return append!(order, fixed_nodes)
end

function _deck_coupled_history_cards(section, conditions, start_index::Int)
    last_index = start_index + section.phase_count - 1
    last_index <= length(conditions) || throw(ArgumentError(
        "line $(conditions[start_index].line_no): coupled branch history requires a card for every phase",
    ))
    series_current = zeros(section.phase_count)
    from_current = similar(series_current)
    to_current = similar(series_current)
    for phase in eachindex(series_current)
        card = conditions[start_index + phase - 1]
        from = section.from_node_indices[phase]
        to = section.to_node_indices[phase]
        card.condition_kind == :node_current_initial_condition &&
        card.node_index == from &&
        coalesce(card.reference_node_index, 0) == to || throw(ArgumentError(
            "line $(card.line_no): coupled branch history is missing its ordered phase $phase terminals",
        ))
        field = DeckParser.fixed_field(DeckParser.fixed_image(card.raw_text), 45, 59)
        receiving_current = isempty(field) ? 0.0 : DeckParser._tryparse_fixed_float(field, 8)
        receiving_current !== nothing &&
        all(isfinite, (card.real_value, card.imaginary_value, receiving_current)) ||
            throw(ArgumentError("line $(card.line_no): coupled branch history currents must be finite"))
        series_current[phase] = card.real_value
        from_current[phase] = card.imaginary_value
        to_current[phase] = receiving_current
    end
    return series_current, from_current, to_current
end

function _deck_coupled_branch_initial_history!(
    histories::Dict{Symbol,DeckScalarBranchInitialHistory},
    parsed::DeckParser.DeckParseResult,
    row::Union{DeckParser.DeckCoupledPhasePiSectionRow,DeckParser.DeckCoupledLineRow},
    conditions,
    start_index::Int,
    values::Vector{Float64},
)
    (all(source -> source.iform == 11, parsed.over5a_source_rows) ||
     _deck_uses_coupled_ac_history_startup(parsed)) || throw(ArgumentError(
        "line $(row.line_no): explicit coupled branch history requires Type 11 or started Type 14 startup",
    ))
    phase_pi = row isa DeckParser.DeckCoupledPhasePiSectionRow
    sections = phase_pi ? DeckParser.deck_coupled_lumped_phase_pi_sections(parsed) :
        DeckParser.deck_coupled_lumped_sequence_impedances(parsed)
    selected = findfirst(section -> first(section.line_numbers) == row.line_no, sections)
    selected === nothing && throw(ArgumentError(
        "line $(row.line_no): indexed history cannot select this coupled branch layout",
    ))
    section = sections[selected]
    if !phase_pi && section.input_kind != :sequence_shorthand
        throw(ArgumentError("line $(row.line_no): explicit history requires a sequence R-L shorthand group"))
    end
    series_current, from_current, to_current =
        _deck_coupled_history_cards(section, conditions, start_index)
    card_voltage = [_deck_node_voltage(values, from) - _deck_node_voltage(values, to)
                    for (from, to) in zip(section.from_node_indices, section.to_node_indices)]
    history = DeckCoupledBranchInitialHistory(series_current, card_voltage)
    if !phase_pi
        all(iszero, from_current) && all(iszero, to_current) || throw(ArgumentError(
            "line $(row.line_no): sequence R-L history has no shunt current owner",
        ))
        return (_coupled_lumped_sequence_history_name(section), history, section.phase_count)
    end
    # OVER13 adds separate sending/receiving terminal shunt histories.
    # Seed prescribed currents on grounded capacitors, and record the
    # card-time voltages of every capacitor in the Maxwell decomposition.
    shunt = section.phase_capacitance_matrix / 2
    ground = vec(sum(shunt; dims = 2))
    for (side, nodes, current) in (
        (:from, section.from_node_indices, from_current),
        (:to, section.to_node_indices, to_current),
    )
        for phase in eachindex(nodes)
            node = nodes[phase]
            voltage = _deck_node_voltage(values, node)
            if ground[phase] > 0.0 && node != 0
                histories[_coupled_phase_pi_ground_name(section, side, phase)] =
                    DeckScalarBranchInitialHistory(current[phase], voltage, voltage)
            elseif !iszero(current[phase])
                throw(ArgumentError(
                    "line $(row.line_no): coupled phase pi history requires a grounded capacitor at its $side phase $phase terminal",
                ))
            end
            for other in firstindex(nodes):(phase - 1)
                shunt[phase, other] < 0.0 && node != nodes[other] || continue
                drop = voltage - _deck_node_voltage(values, nodes[other])
                histories[_coupled_phase_pi_mutual_name(section, side, phase, other)] =
                    DeckScalarBranchInitialHistory(0.0, drop, drop)
            end
        end
    end
    return (_coupled_phase_pi_series_name(section), history, section.phase_count)
end

function _deck_distributed_line_initial_history(
    parsed::DeckParser.DeckParseResult,
    row::DeckParser.DeckCoupledLineRow,
    conditions,
    start_index::Int,
    values::Vector{Float64},
    imaginary_values::Union{Nothing,Vector{Float64}},
    history_frequency_hz::Union{Nothing,Float64},
)
    ac_history = imaginary_values !== nothing && _deck_uses_coupled_ac_history_startup(parsed)
    (all(source -> source.iform == 11, parsed.over5a_source_rows) || ac_history) &&
    isempty(parsed.control_system_source_rows) || throw(ArgumentError(
        "line $(row.line_no): explicit distributed-line history requires Type 11 or started Type 14 startup",
    ))
    states = DeckParser.deck_distributed_transposed_line_modal_branch_states(parsed)
    selected = findfirst(state -> first(state.line_numbers) == row.line_no, states)
    selected === nothing && throw(ArgumentError(
        "line $(row.line_no): explicit history requires a complete transposed distributed line",
    ))
    state = states[selected]
    from_current, from_imaginary, to_current = _deck_coupled_history_cards(
        state, conditions, start_index,
    )
    to_imaginary = Float64[
        _deck_initial_condition_field(conditions[index], 60, 74)
        for index in start_index:(start_index + state.phase_count - 1)
    ]
    if !ac_history
        all(iszero, from_imaginary) && all(iszero, to_imaginary) || throw(ArgumentError(
            "line $(row.line_no): explicit distributed-line history requires real DC terminal currents",
        ))
        for condition in conditions
            condition.condition_kind == :node_voltage_initial_condition || continue
            iszero(condition.imaginary_value) &&
            iszero(_deck_initial_condition_field(condition, 39, 53)) || throw(ArgumentError(
                "line $(condition.line_no): explicit distributed-line history requires real DC terminal voltages",
            ))
        end
    end
    frequency = ac_history ? history_frequency_hz : 0.0
    frequency === nothing && throw(ArgumentError(
        "line $(row.line_no): explicit distributed-line history requires an unambiguous startup frequency",
    ))
    endpoint_voltage(node) = complex(
        _deck_node_voltage(values, node),
        ac_history ? _deck_node_voltage(imaginary_values, node) : 0.0,
    )
    history = DeckDistributedLineInitialHistory(
        endpoint_voltage.(state.from_node_indices),
        endpoint_voltage.(state.to_node_indices),
        complex.(from_current, from_imaginary),
        complex.(to_current, to_imaginary),
        frequency,
    )
    return history, state.phase_count
end

function _deck_initial_condition_field(row, first_column::Int, last_column::Int)
    field = DeckParser.fixed_field(DeckParser.fixed_image(row.raw_text), first_column, last_column)
    value = isempty(field) ? 0.0 : DeckParser._tryparse_fixed_float(field, 8)
    value !== nothing && isfinite(value) || throw(ArgumentError(
        "line $(row.line_no): columns $first_column to $last_column require a finite initial condition",
    ))
    return value
end

struct DeckPiecewiseInductorInitialHistory
    current_a::Float64
    flux_override_wb::Float64
    card_voltage_v::Float64
end

function _deck_node_voltage_initial_sample(
    parsed::DeckParser.DeckParseResult,
    values::Vector{Float64} = zeros(Float64, length(parsed.node_map));
    phasor_sample = nothing,
)
    retain_distributed_phasors = phasor_sample !== nothing &&
        any(row -> row.line_kind == :distributed_transmission_line, parsed.coupled_line_rows) &&
        _deck_has_branch_initial_history(parsed) && _deck_uses_coupled_ac_history_startup(parsed)
    imaginary_values = retain_distributed_phasors ? imag.(phasor_sample.node_voltage_phasors) : nothing
    history_frequency_hz = nothing
    if retain_distributed_phasors
        frequencies = unique(filter(>(0.0), phasor_sample.node_steady_state_frequencies_hz))
        history_frequency_hz = length(frequencies) == 1 ? only(frequencies) : nothing
    end
    reads_history_frequency = true
    histories = Dict{Symbol,DeckScalarBranchInitialHistory}()
    coupled_histories = Dict{Symbol,DeckCoupledBranchInitialHistory}()
    distributed_histories = Dict{Int,DeckDistributedLineInitialHistory}()
    inductor_histories = Dict{Int,DeckPiecewiseInductorInitialHistory}()
    conditions = DeckParser.deck_node_initial_condition_rows(parsed)
    next_condition_index = 1
    voltage_count = 0
    scalar_conditions = true
    indexed_bus_order = nothing
    for (index, row) in enumerate(conditions)
        index < next_condition_index && continue
        if row.condition_kind == :node_voltage_initial_condition && row.node_index > 0
            image = DeckParser.fixed_image(row.raw_text)
            bus_index = something(DeckParser.fixed_int_value(image, 75, 80), 0)
            if bus_index > 0
                if indexed_bus_order === nothing
                    indexed_bus_order = _bpa_indexed_initial_voltage_bus_order(parsed)
                end
                if !checkbounds(Bool, indexed_bus_order, bus_index) ||
                   indexed_bus_order[bus_index] != row.node_index
                    throw(ArgumentError(
                        "line $(row.line_no): BPA initial-voltage bus index $bus_index does not name $(row.node)",
                    ))
                end
            end
            reference = coalesce(row.reference_node_index, 0)
            values[row.node_index] = _deck_node_voltage(values, reference) + row.real_value
            if imaginary_values !== nothing
                imaginary_values[row.node_index] = _deck_node_voltage(imaginary_values, reference) +
                    row.imaginary_value
                # OVER13 reads STEADY from the first Type 2 card after a
                # branch history. Consecutive Type 2 cards only change E/F.
                if reads_history_frequency
                    history_frequency_hz = _deck_initial_condition_field(row, 39, 53)
                    history_frequency_hz >= 0.0 || throw(ArgumentError(
                        "line $(row.line_no): distributed-line startup frequency must be nonnegative",
                    ))
                    reads_history_frequency = false
                end
            end
            voltage_count += 1
        elseif row.condition_kind == :nonlinear_branch_initial_condition
            reads_history_frequency = true
            from = row.node_index
            to = coalesce(row.reference_node_index, 0)
            owner = findfirst(parsed.piecewise_nonlinear_inductor_rows) do inductor
                inductor.nonlinear_type == PIECEWISE_NONLINEAR_INDUCTOR_TYPE &&
                    inductor.from_node_index == from && abs(inductor.to_node_index) == to
            end
            owner === nothing && throw(ArgumentError(
                "line $(row.line_no): Type 4 does not name a Type 93 branch in terminal order",
            ))
            line = parsed.piecewise_nonlinear_inductor_rows[owner].line_no
            card_voltage = _deck_node_voltage(values, from) - _deck_node_voltage(values, to)
            inductor_histories[line] = DeckPiecewiseInductorInitialHistory(
                row.real_value, row.imaginary_value, card_voltage,
            )
        elseif row.condition_kind == :node_current_initial_condition
            reads_history_frequency = true
            branch = _deck_initial_history_branch(parsed, row)
            if branch isa DeckParser.DeckCoupledLineRow &&
               branch.line_kind == :distributed_transmission_line
                history, phase_count =
                    _deck_distributed_line_initial_history(
                        parsed, branch, conditions, index, values, imaginary_values, history_frequency_hz,
                    )
                distributed_histories[branch.line_no] = history
                next_condition_index = index + phase_count
            elseif branch isa Union{DeckParser.DeckCoupledPhasePiSectionRow,DeckParser.DeckCoupledLineRow}
                name, history, phase_count =
                    _deck_coupled_branch_initial_history!(histories, parsed, branch, conditions, index, values)
                coupled_histories[name] = history
                next_condition_index = index + phase_count
            elseif branch !== nothing
                card_voltage = _deck_node_voltage(values, branch.from_node_value) -
                               _deck_node_voltage(values, branch.to_node_value)
                histories[branch.name] = DeckScalarBranchInitialHistory(
                    row.real_value, row.imaginary_value, card_voltage,
                )
            else
                scalar_conditions = false
            end
        else
            scalar_conditions = false
        end
    end
    voltage_count == 0 && isempty(histories) && isempty(coupled_histories) &&
        isempty(distributed_histories) && isempty(inductor_histories) && return nothing
    sample = _deck_transient_initial_voltage_sample(
        parsed, values, :deck_node_voltage_initial_conditions; condition_count = voltage_count,
    )
    return merge(sample, (
        scalar_branch_initial_histories = histories,
        coupled_branch_initial_histories = coupled_histories,
        distributed_line_initial_histories = distributed_histories,
        piecewise_inductor_initial_histories = inductor_histories,
        stage_node_voltage_history = voltage_count > 0 && scalar_conditions,
    ))
end

function _deck_zero_initial_voltage_sample(parsed::DeckParser.DeckParseResult)
    return _deck_transient_initial_voltage_sample(
        parsed, zeros(Float64, length(parsed.node_map)), :zero_initial_network_state,
    )
end

function _deck_transient_initial_voltage_sample(
    parsed::DeckParser.DeckParseResult,
    values::Vector{Float64},
    source::Symbol;
    condition_count::Int = 0,
)
    output_node_indices = DeckParser.deck_over16_output_node_indices(parsed)
    return (
        source = source,
        outcome = :initial_voltage_sample,
        steady_state_frequency_hz = _deck_steady_state_frequency_hz(parsed),
        node_voltage_values = values,
        output_node_indices = output_node_indices,
        output_voltage_values = Float64[
            index == 0 ? 0.0 : values[index] for index in output_node_indices
        ],
        node_voltage_condition_count = condition_count,
        source_row_count = 0,
        distributed_transposed_line_count = 0,
        saturated_transformer_branch_count = 0,
        saturated_transformer_ideal_branch_count = 0,
        saturated_transformer_linearized_nonlinear_branch_count = 0,
    )
end

function _synchronous_machine_terminal_phase_angle_deg(row, base_angle_deg::Float64)
    row.angle_deg isa Missing || return Float64(row.angle_deg)
    row.phase_index == 1 && return base_angle_deg
    row.phase_index == 2 && return base_angle_deg + 240.0
    row.phase_index == 3 && return base_angle_deg + 120.0
    return base_angle_deg
end

function _deck_synchronous_machine_terminal_voltage_initial_sample(
    parsed::DeckParser.DeckParseResult,
)
    rows = DeckParser.deck_synchronous_machine_terminal_voltage_rows(parsed)
    isempty(rows) && return nothing
    values = zeros(Float64, length(parsed.node_map))
    phasors = zeros(ComplexF64, length(parsed.node_map))
    source_count = 0
    for machine_index in unique(row.machine_index for row in rows)
        machine_rows = [row for row in rows if row.machine_index == machine_index]
        reference_row = findfirst(row -> !(row.peak_terminal_voltage isa Missing), machine_rows)
        reference_row === nothing && continue
        reference = machine_rows[reference_row]
        peak_voltage = Float64(reference.peak_terminal_voltage)
        base_angle_deg =
            reference.angle_deg isa Missing ? 0.0 : Float64(reference.angle_deg)
        for row in machine_rows
            node = row.terminal_node_value
            1 <= node <= length(values) || continue
            local_peak =
                row.peak_terminal_voltage isa Missing ?
                peak_voltage :
                Float64(row.peak_terminal_voltage)
            angle_deg = _synchronous_machine_terminal_phase_angle_deg(
                row,
                base_angle_deg,
            )
            angle_rad = deg2rad(angle_deg)
            phasor = local_peak * ComplexF64(cos(angle_rad), sin(angle_rad))
            phasors[node] = phasor
            values[node] = real(phasor)
            source_count += 1
        end
    end
    source_count > 0 || return nothing
    output_node_indices = DeckParser.deck_over16_output_node_indices(parsed)
    return (
        source = :synchronous_machine_terminal_voltage_initial_sample,
        outcome = :initial_voltage_sample,
        steady_state_frequency_hz = _deck_steady_state_frequency_hz(parsed),
        node_voltage_values = values,
        node_voltage_phasors = phasors,
        output_node_indices = output_node_indices,
        output_voltage_values = Float64[
            index == 0 ? 0.0 : values[index]
            for index in output_node_indices
        ],
        synchronous_machine_terminal_voltage_count = source_count,
    )
end

function _stamp_synchronous_machine_transformer_steady_state!(
    admittance::Matrix{ComplexF64},
    context,
    angular_frequency::Float64,
)
    Base.@nospecialize context
    for (name, element) in zip(context.element_names, context.system.elements)
        name_text = String(name)
        if startswith(name_text, "saturated_transformer_")
            if element isa SeriesRLBranch
                branch_admittance = inv(complex(
                    element.r,
                    angular_frequency * element.l,
                ))
                _stamp_complex_branch_admittance!(
                    admittance,
                    element.a,
                    element.b,
                    branch_admittance,
                )
            elseif element isa CoupledInductiveBranch
                _stamp_complex_phase_admittance!(
                    admittance,
                    element.a,
                    element.b,
                    _coupled_inductive_steady_state_admittance(element),
                )
            elseif element isa ConductanceBranch
                _stamp_complex_branch_admittance!(
                    admittance,
                    element.a,
                    element.b,
                    complex(element.g, 0.0),
                )
            end
        elseif startswith(name_text, "transformer_branch_shunt_capacitance_") &&
               element isa CapacitorBranch
            _stamp_complex_branch_admittance!(
                admittance,
                element.a,
                element.b,
                complex(0.0, angular_frequency * element.c),
            )
        end
    end
    return admittance
end

function _deck_synchronous_machine_network_initial_sample(
    parsed::DeckParser.DeckParseResult,
    context,
    ;
    strict_topology_classification::Bool=false,
)
    Base.@nospecialize context
    terminal_sample = _deck_synchronous_machine_terminal_voltage_initial_sample(parsed)
    terminal_sample === nothing && return nothing
    node_count = context.system.node_count
    admittance = zeros(ComplexF64, node_count, node_count)
    rhs = zeros(ComplexF64, node_count)
    Base.inferencebarrier(_stamp_deck_branch_steady_state_admittance!)(
        admittance,
        parsed,
    )
    time_zero_ground_fault = any(
        row -> _deck_time_switch_closed_at(
                   row.initially_closed,
                   Float64(row.close_time_s),
                   Float64(row.open_time_s),
                   0.0,
               ) && (row.from_node_value == 0 || row.to_node_value == 0),
        DeckParser.deck_over5_switch_rows(parsed),
    )
    external_excitation_port_initialization = any(
        row -> row.coupling_kind in
               (:exciter_voltage_output, :exciter_current_output),
        DeckParser.deck_synchronous_machine_control_interface_rows(parsed),
    )
    use_time_zero_topology =
        time_zero_ground_fault && external_excitation_port_initialization
    if use_time_zero_topology
        Base.inferencebarrier(_stamp_deck_switch_at_time_steady_state_admittance!)(
            admittance,
            parsed,
            0.0,
        )
    else
        Base.inferencebarrier(_stamp_deck_open_switch_steady_state_admittance!)(
            admittance,
            parsed,
        )
    end
    Base.inferencebarrier(_stamp_deck_source_steady_state_admittance!)(
        admittance,
        rhs,
        parsed,
    )
    Base.inferencebarrier(_stamp_coupled_lumped_sequence_steady_state_admittance!)(
        admittance,
        parsed,
    )
    Base.inferencebarrier(_stamp_generator_equivalent_steady_state_admittance!)(
        admittance,
        parsed,
    )
    Base.inferencebarrier(_stamp_coupled_lumped_phase_pi_steady_state_admittance!)(
        admittance,
        parsed,
    )
    Base.inferencebarrier(_stamp_cascaded_phase_pi_steady_state_admittance!)(
        admittance,
        parsed,
    )
    Base.inferencebarrier(_stamp_distributed_line_steady_state_admittance!)(
        admittance,
        parsed,
    )
    Base.inferencebarrier(_stamp_sampled_frequency_line_steady_state_admittance!)(
        admittance,
        parsed,
    )
    Base.inferencebarrier(_stamp_semlyen_line_steady_state_admittance!)(
        admittance,
        parsed,
    )
    frequency_hz = Float64(terminal_sample.steady_state_frequency_hz)
    angular_frequency = 2.0 * pi * frequency_hz
    Base.inferencebarrier(_stamp_synchronous_machine_transformer_steady_state!)(
        admittance,
        context,
        angular_frequency,
    )

    terminal_rows = DeckParser.deck_synchronous_machine_terminal_voltage_rows(parsed)
    fixed_nodes = use_time_zero_topology ? Int[] :
        sort(unique(Int(row.terminal_node_value) for row in terminal_rows))
    fixed_phasors = ComplexF64[terminal_sample.node_voltage_phasors[node] for node in fixed_nodes]
    topology_diagnostics = nothing
    switch_representatives = nothing
    phasors = zeros(ComplexF64, node_count)
    if strict_topology_classification
        switch_representatives = _steady_state_closed_switch_representatives(
            parsed,
            node_count,
            0.0,
            include_grounded_constraints=true,
        )
        topology_diagnostics = if use_time_zero_topology
            _grouped_steady_state_diagnostics(
                admittance,
                rhs,
                switch_representatives,
            )
        else
            fixed_node_phasors = Dict{Int,ComplexF64}(
                node => phasor for (node, phasor) in zip(fixed_nodes, fixed_phasors)
            )
            result = _solve_grouped_constrained_harmonic_linear_system(
                admittance,
                rhs,
                switch_representatives,
                fixed_node_phasors;
                current_absolute_a=1.0e-12,
                current_relative=1.0e-10,
                rank_relative_threshold_multiplier=10.0,
                maximum_condition_estimate=Inf,
            )
            result.classification === :unique || throw(ArgumentError(
                "constrained synchronous-machine steady-state network classification " *
                "$(result.classification): rank $(result.numerical_rank)/" *
                "$(result.reduced_node_count), condition $(result.condition_estimate), " *
                "residual $(result.maximum_residual_a) A",
            ))
            result
        end
        phasors .= something(topology_diagnostics.solution)
    else
        unknown_nodes = setdiff(collect(1:node_count), fixed_nodes)
        phasors[fixed_nodes] .= fixed_phasors
        if use_time_zero_topology
            switch_representatives = _steady_state_closed_switch_representatives(
                parsed,
                node_count,
                0.0,
            )
            phasors .= _solve_grouped_steady_state_admittance(
                admittance,
                rhs,
                switch_representatives,
            )
        elseif !isempty(unknown_nodes)
            reduced_rhs = rhs[unknown_nodes] -
                          admittance[unknown_nodes, fixed_nodes] * fixed_phasors
            phasors[unknown_nodes] .= _solve_steady_state_linear_system(
                admittance[unknown_nodes, unknown_nodes],
                reduced_rhs,
            )
        end
    end
    node_current_phasors = admittance * phasors - rhs
    output_node_indices = DeckParser.deck_over16_output_node_indices(parsed)
    sample = (
        source = use_time_zero_topology ?
            :synchronous_machine_time_zero_topology_steady_state :
            :synchronous_machine_constrained_steady_state,
        outcome = :steady_state_initial_voltage_sample,
        steady_state_frequency_hz = frequency_hz,
        node_voltage_values = real.(phasors),
        node_voltage_phasors = phasors,
        node_current_phasors = node_current_phasors,
        output_node_indices = output_node_indices,
        output_voltage_values = Float64[
            index == 0 ? 0.0 : real(phasors[index])
            for index in output_node_indices
        ],
        synchronous_machine_terminal_voltage_count = length(fixed_nodes),
        time_zero_ground_fault,
        external_excitation_port_initialization,
    )
    strict_topology_classification || return sample
    return merge(
        sample,
        (;
            topology_diagnostics,
            steady_state_admittance=admittance,
            steady_state_source_injection_phasors=rhs,
            steady_state_switch_representatives=switch_representatives,
        ),
    )
end

function _initial_voltage_sample_for_context(sample, node_count::Int)
    sample === nothing && return nothing
    values = Float64.(sample.node_voltage_values)
    length(values) >= node_count && return sample
    padded_values = zeros(Float64, node_count)
    copyto!(padded_values, 1, values, 1, length(values))
    if hasproperty(sample, :node_voltage_phasors)
        phasors = ComplexF64.(sample.node_voltage_phasors)
        padded_phasors = zeros(ComplexF64, node_count)
        copyto!(padded_phasors, 1, phasors, 1, length(phasors))
        return merge(
            sample,
            (
                node_voltage_values = padded_values,
                node_voltage_phasors = padded_phasors,
            ),
        )
    end
    return merge(sample, (node_voltage_values = padded_values,))
end

function _current_injection_samples_for_context(
    current_injection_samples,
    node_count::Int,
    sample_count::Int,
)
    current_injection_samples === nothing && return nothing
    values = Matrix{Float64}(current_injection_samples)
    size(values, 1) >= node_count ||
        throw(ArgumentError("current injection samples must cover every node"))
    size(values, 2) >= sample_count ||
        throw(ArgumentError("current injection samples must cover every trace sample"))
    return values
end

function _deck_runtime_saturated_transformer_intake(
    parsed::DeckParser.DeckParseResult,
)
    get(parsed.card_counts, :fixed_card_saturated_transformer_intake, 0) > 0 ||
        return nothing
    records = filter(card -> card.kind === :fixed_transformer_unit_record, parsed.control_cards)
    if !isempty(records)
        replay = fill("", maximum(card.line_no for card in records))
        for card in records
            replay[card.line_no] = only(card.tokens)
        end
        intake = DeckParser.parse_saturated_transformer_intake_lines(replay; source=parsed.source)
        assert_valid!(intake.validation)
        allocation_frequency = DeckParser._fixed_transformer_winding_allocation_frequency(parsed, intake)
        arrays = saturated_transformer_nonlinear_arrays(intake)
        physical_node_map = _saturated_transformer_physical_node_map(parsed, arrays)
        frequency_partition = DeckParser.deck_steady_state_frequency_partition(parsed)
        operating_frequency = _steady_state_terminal_frequency_hz(
            frequency_partition,
            _saturated_transformer_frequency_node_indices(
                physical_node_map, arrays, length(frequency_partition.node_frequencies_hz),
            ),
            _deck_steady_state_frequency_hz(parsed),
        )
        reactance_scale = operating_frequency / allocation_frequency
        # Resolve explicit winding values before COPY inherits them. Runtime
        # arrays carry ω_operating × (X_allocation / ω_allocation), with one rounding.
        windings = [
            DeckParser.DeckSaturatedTransformerWindingRow(
                row.transformer_name, row.line_no, row.winding_number, row.from_node,
                row.to_node, row.resistance,
                ismissing(row.inductance) ? missing : row.inductance * reactance_scale,
                row.turns, row.inherited_parameters,
            )
            for row in intake.windings
        ]
        return DeckParser.DeckSaturatedTransformerIntake(
            intake.source, intake.transformers, intake.breakpoints, windings,
            intake.copies, intake.card_counts, intake.validation, intake.interconnection,
        )
    end
    source_path = DeckParser.deck_source_path(parsed)
    source_path === nothing && return nothing
    isfile(source_path) || return nothing
    intake = DeckParser.parse_saturated_transformer_branch_section_intake_file(source_path)
    assert_valid!(intake.validation)
    return intake
end

function _deck_runtime_initial_voltage_sample(
    parsed::DeckParser.DeckParseResult,
    initial_voltage_source::Symbol,
)
    if initial_voltage_source == :none
        return nothing
    elseif initial_voltage_source == :zero
        return _deck_zero_initial_voltage_sample(parsed)
    elseif initial_voltage_source == :node_conditions
        return _deck_node_voltage_initial_sample(parsed)
    elseif initial_voltage_source == :steady_state
        return _deck_runtime_steady_state_voltage_phasors(parsed)
    elseif initial_voltage_source == :synchronous_machine_terminals
        return _deck_synchronous_machine_terminal_voltage_initial_sample(parsed)
    end
    throw(ArgumentError("unsupported initial voltage source $(initial_voltage_source)"))
end

function _deck_runtime_steady_state_voltage_phasors(
    parsed::DeckParser.DeckParseResult,
)
    saturated_transformer_intake = _deck_runtime_saturated_transformer_intake(parsed)
    saturated_transformer_intake === nothing &&
        return deck_steady_state_voltage_phasors(parsed)
    try
        return deck_steady_state_voltage_phasors(
            parsed;
            saturated_transformer_intake = saturated_transformer_intake,
        )
    catch err
        message = sprint(showerror, err)
        if err isa ArgumentError &&
           occursin("missing saturated transformer winding", message)
            return deck_steady_state_voltage_phasors(parsed)
        end
        rethrow()
    end
end
