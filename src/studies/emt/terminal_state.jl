function _terminal_node_name(node_names::AbstractVector{Symbol}, index::Int)
    index == 0 && return :ground
    return 1 <= index <= length(node_names) ? node_names[index] : Symbol("node_", index)
end

function _terminal_branch_states(context::EMTStepContext)
    rows = EMTTerminalBranchState[]
    voltage = context.system.v
    for (index, element) in enumerate(context.system.elements)
        snapshot = branch_companion_snapshot(element, voltage, context.dt_s)
        snapshot === nothing && continue
        accepted_current = branch_current_value(element, voltage, context.dt_s)
        accepted_history =
            accepted_current - snapshot.conductance * snapshot.branch_voltage
        name = index <= length(context.element_names) ?
            context.element_names[index] : Symbol("branch_", index)
        energy = index in context.branch_power_output_branch_indices ?
            context.branch_energy_values[index] : NaN
        resistance_ohm = element isa SeriesRLCBranch ? element.r : NaN
        inductance_h = element isa SeriesRLCBranch ? element.l : NaN
        capacitance_f = element isa SeriesRLCBranch ? element.c : NaN
        push!(
            rows,
            EMTTerminalBranchState(
                name,
                snapshot.kind,
                _terminal_node_name(context.node_names, snapshot.a),
                _terminal_node_name(context.node_names, snapshot.b),
                snapshot.conductance,
                accepted_history,
                snapshot.branch_voltage,
                accepted_current,
                snapshot.previous_current,
                snapshot.previous_voltage,
                energy,
                resistance_ohm,
                inductance_h,
                capacitance_f,
            ),
        )
    end
    return rows
end

function _terminal_switch_states(context::EMTStepContext)
    count = context.deck_time_switch_count
    count == 0 && return EMTTerminalSwitchState[]
    accepted_step = clamp(context.step_index - 1, 0, context.step_count)
    report = _deck_time_switch_report_values(
        context, context.system.v, accepted_step * context.dt_s,
    )
    powers = _deck_time_switch_final_power_values(
        report.voltage_differences, report.current_values,
    )
    rows = Vector{EMTTerminalSwitchState}(undef, count)
    for index in 1:count
        rows[index] = EMTTerminalSwitchState(
            context.deck_time_switch_names[index],
            _terminal_node_name(
                context.node_names,
                context.deck_time_switch_from_node_indices[index],
            ),
            _terminal_node_name(
                context.node_names,
                context.deck_time_switch_to_node_indices[index],
            ),
            report.closed_flags[index] != 0,
            report.conductance_values[index],
            report.voltage_differences[index],
            report.current_values[index],
            powers[index],
            index <= length(context.deck_over5_switch_output_codes) &&
            context.deck_over5_switch_output_codes[index] > 3 ?
                context.switch_energy_values[index] : NaN,
            context.deck_time_switch_close_time_s_values[index],
            context.deck_time_switch_open_time_s_values[index],
        )
    end
    return rows
end

function _nonlinear_kind(type_code::Int)
    type_code == SWITCHING_NONLINEAR_RESISTOR_TYPE &&
        return :switching_nonlinear_resistor
    type_code == TRIGGERED_TIMED_RESISTANCE_TYPE &&
        return :triggered_timed_resistance
    type_code == PIECEWISE_NONLINEAR_INDUCTOR_TYPE &&
        return :piecewise_nonlinear_inductor
    type_code == PSEUDO_NONLINEAR_INDUCTOR_TYPE &&
        return :pseudo_nonlinear_inductor
    type_code == HYSTERETIC_INDUCTOR_NONLINEAR_TYPE &&
        return :hysteretic_inductor
    type_code == SATURATED_TRANSFORMER_NONLINEAR_TYPE &&
        return :saturated_transformer
    type_code in (94, -97) && return :surge_arrester
    return :nonlinear_element
end

function _terminal_nonlinear_owner_rows(parsed::DeckParser.DeckParseResult)
    rows = Dict{Symbol,NamedTuple{(:from_node, :to_node),Tuple{Symbol,Symbol}}}()
    families = (
        DeckParser.deck_nonlinear_resistance_rows(parsed),
        DeckParser.deck_triggered_timed_resistance_rows(parsed),
        DeckParser.deck_switching_nonlinear_resistor_rows(parsed),
        DeckParser.deck_piecewise_nonlinear_inductor_rows(parsed),
        DeckParser.deck_hysteretic_inductor_rows(parsed),
        DeckParser.deck_arrester_nonlinear_rows(parsed),
    )
    for family in families, row in family
        rows[row.name] = (from_node = row.from_node, to_node = row.to_node)
    end
    return rows
end

function _terminal_coupled_transformer_state(runtime, parsed)
    _deck_requires_coupled_transformer_owners(parsed) || return nothing
    runtime.step_configs isa DynamicDeckStepConfigProvider || return nothing
    config = runtime.step_configs.nonlinear_current_config
    config === nothing && return nothing
    hasproperty(config, :saturated_transformer_branch_assembly) || return nothing
    winding = config.saturated_transformer_branch_assembly
    owners = saturated_transformer_branch_elements(winding)
    context = runtime.context
    histories = DeckParser.deck_coupled_lumped_sequence_impedances(parsed)
    length(histories) == 1 || return nothing
    history = only(histories)
    history_index = findfirst(==(_coupled_lumped_sequence_history_name(history)), context.element_names)
    history_index === nothing && return nothing
    branch = context.system.elements[history_index]
    branch isa BreqivHistoryInjection || return nothing
    branch.a == history.from_node_indices && branch.b == history.to_node_indices || return nothing
    for (name, expected) in zip(owners.element_names, owners.elements)
        index = findfirst(==(name), context.element_names)
        index === nothing && return nothing
        actual = context.system.elements[index]
        typeof(actual) === typeof(expected) && actual.a == expected.a && actual.b == expected.b ||
            return nothing
    end
    ports = collect(zip(winding.nonlinear_from_node_indices, winding.nonlinear_to_node_indices))
    ports == collect(zip(config.nonlinear_from_nodes, abs.(config.nonlinear_to_nodes))) || return nothing
    modal_states = DeckParser.deck_distributed_transposed_line_modal_branch_states(parsed)
    config_lines = runtime.step_configs.distributed_line_config
    distributed_histories = DistributedTransposedLineHistoryState[]
    if !isempty(modal_states)
        config_lines === nothing && return nothing
        length(config_lines.modal_states) == length(config_lines.history_states) ==
            length(modal_states) || return nothing
        for (declared, actual) in zip(modal_states, config_lines.modal_states)
            declared.name == actual.name &&
                declared.from_node_indices == actual.from_node_indices &&
                declared.to_node_indices == actual.to_node_indices &&
                declared.modal_propagation_times_s == actual.modal_propagation_times_s ||
                return nothing
            any(context.system.elements) do element
                element isa DeckParser.DistributedTransposedLineCompanionAdmittance &&
                    element.line_numbers == declared.line_numbers &&
                    element.from_node_indices == declared.from_node_indices &&
                    element.to_node_indices == declared.to_node_indices
            end || return nothing
        end
        distributed_histories = deepcopy(config_lines.history_states)
    end
    return EMTTerminalCoupledTransformerState(
        deepcopy(branch), copy(owners.element_names),
        collect(zip(winding.winding_from_node_indices, winding.winding_terminal_node_indices,
                    winding.winding_internal_top_node_indices)),
        ports, deepcopy(runtime.timestep_state.nonlinear_inverse),
        deepcopy(modal_states), distributed_histories,
    )
end

_deck_requires_coupled_transformer_owners(parsed) =
    _deck_has_coupled_lumped_impedance(parsed) &&
    get(parsed.card_counts, :fixed_card_saturated_transformer_intake, 0) > 0

function _terminal_coupled_transformer_complete(state, branch_names, parsed)
    state === nothing && return false
    intake = _deck_runtime_saturated_transformer_intake(parsed)
    intake === nothing && return false
    winding_count = length(intake.windings)
    modal_states = DeckParser.deck_distributed_transposed_line_modal_branch_states(parsed)
    length(state.distributed_modes) == length(state.distributed_histories) ==
        length(modal_states) || return false
    for (modal, captured, history) in zip(modal_states, state.distributed_modes, state.distributed_histories)
        captured.name == modal.name &&
            captured.from_node_indices == modal.from_node_indices &&
            captured.to_node_indices == modal.to_node_indices &&
            captured.modal_propagation_times_s == modal.modal_propagation_times_s &&
            history.line_numbers == modal.line_numbers &&
            history.modal_sequence_indices == modal.modal_sequence_indices &&
            history.initialized_from_steady_state &&
            length(history.storage_lengths) == length(history.history_read_indices) == modal.phase_count &&
            all(>(0), history.storage_lengths) && all(>(0), history.history_read_indices) &&
            allequal(history.history_read_indices) &&
            length(history.packed_history_from_values) ==
                length(history.packed_history_to_values) ==
                history.next_history_storage_index - history.history_storage_start_index +
                    first(history.history_read_indices) &&
            all(slot -> history.history_storage_start_index <= slot <= history.next_history_storage_index,
                history.storage_start_indices) &&
            all(slot -> history.history_storage_start_index <= slot <= history.next_history_storage_index,
                history.storage_end_indices) &&
            all(isfinite, history.packed_history_from_values) &&
            all(isfinite, history.packed_history_to_values) || return false
    end
    branch = state.coupled_history
    magnetizing = state.magnetizing_state
    return length(branch.a) == length(branch.b) == length(branch.phase_current) ==
           length(branch.phase_voltage) == 3 &&
           branch.initialized && size(branch.phase_admittance) == (3,3) &&
           all(isfinite, branch.phase_admittance) &&
           all(isfinite, branch.phase_current) && all(isfinite, branch.phase_voltage) &&
           length(state.winding_nodes) == length(unique(state.winding_nodes)) == winding_count &&
           length(state.winding_names) >= winding_count && issubset(state.winding_names, branch_names) &&
           length(state.magnetizing_nodes) == length(unique(state.magnetizing_nodes)) == 3 &&
           magnetizing.current_update_count > 0 &&
           all(values -> length(values) == 3 && all(isfinite, values),
               (magnetizing.anonl, magnetizing.vnonl, magnetizing.curr, magnetizing.ilast))
end

function _terminal_state_complete(
    parsed::DeckParser.DeckParseResult,
    branches,
    nonlinear_elements,
    switches,
    coupled_transformer=nothing,
)
    expected_branch_names = Set{Symbol}()
    for (index, element) in enumerate(parsed.elements)
        element isa Union{
            ConductanceBranch,
            SeriesRLBranch,
            SeriesRLCBranch,
            CoupledInductiveBranch,
            CoupledSeriesRLBranch,
            CapacitorBranch,
        } || continue
        push!(expected_branch_names, parsed.element_names[index])
    end
    actual_branch_names = Set(row.name for row in branches)
    issubset(expected_branch_names, actual_branch_names) || return false
    if _deck_requires_coupled_transformer_owners(parsed)
        _terminal_coupled_transformer_complete(coupled_transformer, actual_branch_names, parsed) ||
            return false
    end

    expected_switch_names = Set(DeckParser.deck_time_switch_names(parsed))
    actual_switch_names = Set(row.name for row in switches)
    expected_switch_names == actual_switch_names || return false

    expected_nonlinear_names = Set(keys(_terminal_nonlinear_owner_rows(parsed)))
    actual_nonlinear_names = Set(row.name for row in nonlinear_elements)
    union!(actual_nonlinear_names, actual_branch_names)
    issubset(expected_nonlinear_names, actual_nonlinear_names) || return false
    return true
end

function _terminal_energy_j(
    times_s::AbstractVector{<:Real},
    voltages_v::AbstractVector{<:Real},
    currents_a::AbstractVector{<:Real},
)
    length(times_s) == length(voltages_v) == length(currents_a) ||
        throw(ArgumentError("nonlinear terminal-state histories must have equal lengths"))
    energy = 0.0
    @inbounds for index in 2:length(times_s)
        dt = Float64(times_s[index] - times_s[index - 1])
        previous_power = Float64(voltages_v[index - 1] * currents_a[index - 1])
        current_power = Float64(voltages_v[index] * currents_a[index])
        energy += 0.5 * dt * (previous_power + current_power)
    end
    return energy
end

function _append_terminal_nonlinear_report!(
    rows::Vector{EMTTerminalNonlinearState},
    seen::Set{Symbol},
    report,
    type_codes::AbstractVector{<:Integer},
    owners,
)
    isempty(report.names) && return rows
    size(report.voltage_v) == size(report.current_a) ||
        throw(ArgumentError("nonlinear terminal-state voltage/current shapes must match"))
    size(report.voltage_v, 1) == length(report.names) ||
        throw(ArgumentError("nonlinear terminal-state rows must match their names"))
    length(type_codes) == length(report.names) ||
        throw(ArgumentError("nonlinear terminal-state type codes must match their names"))
    for index in eachindex(report.names)
        name = report.names[index]
        name in seen && continue
        owner = get(owners, name, (from_node = :unknown, to_node = :unknown))
        voltages = view(report.voltage_v, index, :)
        currents = view(report.current_a, index, :)
        flux = hasproperty(report, :flux_wb) ?
            Float64(report.flux_wb[index, end]) : NaN
        segment = hasproperty(report, :active_segments) ?
            Int(report.active_segments[index, end]) : 0
        push!(
            rows,
            EMTTerminalNonlinearState(
                name,
                _nonlinear_kind(Int(type_codes[index])),
                owner.from_node,
                owner.to_node,
                Float64(last(voltages)),
                Float64(last(currents)),
                flux,
                segment,
                _terminal_energy_j(report.time_s, voltages, currents),
            ),
        )
        push!(seen, name)
    end
    return rows
end

function _terminal_nonlinear_states(parsed::DeckParser.DeckParseResult, run)
    owners = _terminal_nonlinear_owner_rows(parsed)
    rows = EMTTerminalNonlinearState[]
    seen = Set{Symbol}()
    reports = (
        (:switching_nonlinear_resistor_report, SWITCHING_NONLINEAR_RESISTOR_TYPE),
        (:triggered_timed_resistance_report, TRIGGERED_TIMED_RESISTANCE_TYPE),
        (:piecewise_nonlinear_inductor_report, PIECEWISE_NONLINEAR_INDUCTOR_TYPE),
    )
    for (property, type_code) in reports
        hasproperty(run, property) || continue
        report = getproperty(run, property)
        type_codes = hasproperty(report, :nonlinear_types) ?
            Int.(report.nonlinear_types) :
            fill(type_code, length(report.names))
        _append_terminal_nonlinear_report!(
            rows,
            seen,
            report,
            type_codes,
            owners,
        )
    end
    if hasproperty(run, :nonlinear_branch_report)
        report = run.nonlinear_branch_report
        _append_terminal_nonlinear_report!(
            rows,
            seen,
            report,
            report.nonlinear_types,
            owners,
        )
    end
    return rows
end

function _terminal_state_checks(state::EMTTerminalState)
    isfinite(state.time_s) || return false
    all(row -> isfinite(row.voltage_v), state.nodes) || return false
    all(
        row ->
            all(isfinite, (
                row.conductance_s,
                row.history_current_a,
                row.voltage_v,
                row.current_a,
                row.previous_current_a,
                row.previous_voltage_v,
            )) &&
            (isfinite(row.energy_j) || isnan(row.energy_j)) &&
            (
                row.kind == :series_rlc ?
                (
                    isfinite(row.resistance_ohm) &&
                    row.resistance_ohm >= 0.0 &&
                    isfinite(row.inductance_h) &&
                    row.inductance_h >= 0.0 &&
                    isfinite(row.capacitance_f) &&
                    row.capacitance_f > 0.0
                ) :
                (
                    isnan(row.resistance_ohm) &&
                    isnan(row.inductance_h) &&
                    isnan(row.capacitance_f)
                )
            ) &&
            isapprox(
                row.current_a,
                row.conductance_s * row.voltage_v + row.history_current_a;
                atol = 1.0e-10,
                rtol = 1.0e-10,
            ),
        state.branches,
    ) || return false
    all(
        row ->
            all(isfinite, (
                row.conductance_s,
                row.voltage_v,
                row.current_a,
                row.power_w,
            )) &&
            (isfinite(row.energy_j) || isnan(row.energy_j)) &&
            isapprox(row.power_w, row.voltage_v * row.current_a; atol = 1.0e-8, rtol = 1.0e-10),
        state.switches,
    ) || return false
    all(
        row ->
            all(isfinite, (row.voltage_v, row.current_a, row.energy_j)) &&
            (isfinite(row.flux_wb) || isnan(row.flux_wb)),
        state.nonlinear_elements,
    ) || return false
    return true
end

function electromagnetic_terminal_state(
    parsed::DeckParser.DeckParseResult,
    trace::DeckEMTTrace;
    context::Union{Nothing,EMTStepContext}=nothing,
    nonlinear_run=nothing,
)
    node_names = trace.node_names
    node_values = view(trace.voltage_pu, :, size(trace.voltage_pu, 2))
    nodes = EMTTerminalNodeState[
        EMTTerminalNodeState(node_names[index], Float64(node_values[index]))
        for index in eachindex(node_names)
    ]
    branches = context === nothing ? EMTTerminalBranchState[] :
        _terminal_branch_states(context)
    switches = context === nothing ? EMTTerminalSwitchState[] :
        _terminal_switch_states(context)
    nonlinear_elements = nonlinear_run === nothing ?
        EMTTerminalNonlinearState[] :
        _terminal_nonlinear_states(parsed, nonlinear_run)
    provisional = EMTTerminalState(
        parsed.source,
        Float64(last(trace.time_s)),
        nodes,
        branches,
        nonlinear_elements,
        switches,
        nonlinear_run !== nothing && hasproperty(nonlinear_run, :terminal_coupled_transformer) ?
            nonlinear_run.terminal_coupled_transformer : nothing,
        false,
    )
    return EMTTerminalState(
        provisional.source,
        provisional.time_s,
        provisional.nodes,
        provisional.branches,
        provisional.nonlinear_elements,
        provisional.switches,
        provisional.coupled_transformer,
        _terminal_state_checks(provisional) &&
        _terminal_state_complete(
            parsed,
            provisional.branches,
            provisional.nonlinear_elements,
            provisional.switches,
            provisional.coupled_transformer,
        ),
    )
end
