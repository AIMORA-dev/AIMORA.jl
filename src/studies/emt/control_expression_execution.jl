function _deck_control_system_expression_runtimes(
    parsed::DeckParser.DeckParseResult,
    state::ControlSystemExecutionState,
)
    rows = DeckParser.deck_control_system_expression_rows(parsed)
    runtimes = map(rows) do row
        image = DeckParser.fixed_image(row.raw_text)
        arithmetic = DeckParser._is_fixed_tacs_accumulator(image, row.group_type) ?
            :bpa_accumulator : :bpa_factor
        program = _compile_control_expression(row.name, row.expression, arithmetic)
        if row.initial_model_output !== nothing
            startup = row.model_startup_from_input ? :model_startup_from_input : :model_startup
            push!(program.instructions, ControlExpressionInstruction(
                startup, row.initial_model_output, row.name,
            ))
        end
        return ControlExpressionRuntime(program)
    end
    if any(runtime -> runtime.random_draw_count > 0, runtimes)
        DeckParser.deck_output_schedule_options(parsed).energization_count == 0 ||
            throw(ArgumentError("TACS RAN with statistical energization requires a shared switching stream"))
        # An output's reserved initial slot does not make its producing expression ready.
        pending_outputs = Set(runtime.program.output_name for runtime in runtimes)
        for runtime in runtimes
            program = runtime.program
            for name in program.input_names
                name in pending_outputs || continue
                throw(ArgumentError(
                    "TACS RAN requires producers before consumers: $(program.output_name) depends on $name",
                ))
            end
            delete!(pending_outputs, program.output_name)
        end
    end
    for (row, runtime) in zip(rows, runtimes)
        for input_name in runtime.program.input_names
            haskey(state.values, input_name) || throw(ArgumentError(
                "control expression $(row.name) on line $(row.line_no) references unknown signal $input_name",
            ))
        end
        state.values[row.name] = 0.0
    end
    return runtimes
end

function _initialize_scalar_model_outputs!(context::EMTStepContext, voltage)
    runtime = context.control_system_runtime
    runtime === nothing && return nothing
    switch_currents = nothing
    for expression in runtime.control_expressions
        initial = last(expression.program.instructions)
        _scalar_model_startup_operation(initial.operation) || continue
        runtime.state.values[initial.name] = initial.value
        if initial.operation == :model_startup_from_input
            for (name, node) in zip(
                runtime.network_voltage_source_names, runtime.network_voltage_source_node_indices,
            )
                name in expression.program.input_names || continue
                runtime.state.values[name] = Float64(voltage[node])
            end
            for observation in runtime.switch_observations
                observation.name in expression.program.input_names || continue
                card = observation.model_switch_card
                if card !== nothing
                    runtime.state.values[observation.name] = Float64(card.initially_closed)
                    continue
                end
                if switch_currents === nothing
                    switch_currents = _deck_time_switch_report_current_values!(context, voltage, 0.0)
                end
                runtime.state.values[observation.name] =
                    switch_currents[observation.ordinary_switch_index]
            end
            runtime.state.values[initial.name] = evaluate_control_expression!(
                expression, runtime.state.values; require_positive_log = true,
            )
        end
    end
    return nothing
end

function _has_scalar_model_output(runtime)
    runtime === nothing && return false
    return any(expression -> _scalar_model_startup_operation(
                   last(expression.program.instructions).operation,
               ), runtime.control_expressions)
end

function _advance_control_system_expressions!(
    runtimes::AbstractVector{ControlExpressionRuntime},
    state::ControlSystemExecutionState,
    step::Int,
)
    draws_per_step = sum(runtime -> runtime.random_draw_count, runtimes; init = 0)
    # Every expression runs once per accepted tick in deck order. Reconstructing
    # the stream from the absolute tick makes repeated trials and restart agree.
    stream = step > 0 && draws_per_step > 0 ?
        Ref(_advance_bpa_control_random_word(
            state.bpa_random_initial_word, step - 1, draws_per_step,
        )) : nothing
    for runtime in runtimes
        step == 0 && runtime.random_draw_count > 0 && continue
        state.values[runtime.program.output_name] =
            evaluate_control_expression!(runtime, state.values;
                bpa_random_stream = stream, require_positive_log = true)
    end
    return length(runtimes)
end

function _seed_deck_case_random_stream!(context::EMTStepContext, word::Int64)
    runtime = context.control_system_runtime
    runtime !== nothing && any(expr -> expr.random_draw_count > 0, runtime.control_expressions) ||
        throw(ArgumentError("TACS RAN requires a timestep-owned control expression runtime"))
    runtime.state.bpa_random_initial_word = word
    return nothing
end

function _deck_case_terminal_random_word(context::EMTStepContext)
    runtime = context.control_system_runtime
    draws_per_tick = sum(expr -> expr.random_draw_count, runtime.control_expressions; init = 0)
    return _advance_bpa_control_random_word(
        runtime.state.bpa_random_initial_word, context.step_index - 1, draws_per_tick,
    )
end
