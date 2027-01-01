function run_deck_emt(
    lines;
    dt_s::Float64 = 20e-6,
    t_end_s::Float64 = 0.0,
    source::AbstractString = "deck",
    historical_marti_real_projection::Bool = false,
    initial_voltage_source::Symbol = :none,
    saturated_transformer_branch_runtime_enabled::Bool = false,
    coupled_lumped_sequence_history_enabled::Bool = false,
    distributed_transposed_line_runtime_enabled::Bool = true,
    recorded_step_indices = nothing,
    series_rlc_alterations::AbstractVector{<:SeriesRLCAlteration} =
        SeriesRLCAlteration[],
    time_horizon::Symbol = :arguments,
    output_schedule::Symbol = :all_steps,
    synchronous_machine_output_runtime_enabled::Bool = false,
    source_signal_provider::AbstractSourceSignalProvider = IdentitySourceSignalProvider(),
)
    parsed = DeckParser.parse_deck_lines(
        lines; source, historical_marti_real_projection,
    )
    return run_deck_emt(
        parsed;
        dt_s = dt_s,
        t_end_s = t_end_s,
        initial_voltage_source = initial_voltage_source,
        saturated_transformer_branch_runtime_enabled =
            saturated_transformer_branch_runtime_enabled,
        coupled_lumped_sequence_history_enabled =
            coupled_lumped_sequence_history_enabled,
        distributed_transposed_line_runtime_enabled =
            distributed_transposed_line_runtime_enabled,
        recorded_step_indices = recorded_step_indices,
        time_horizon = time_horizon,
        output_schedule = output_schedule,
        synchronous_machine_output_runtime_enabled =
            synchronous_machine_output_runtime_enabled,
        source_signal_provider = source_signal_provider,
    )
end

function _deck_uses_type11_zero_state_initialization(
    parsed::DeckParser.DeckParseResult,
)
    source_rows = DeckParser.deck_over5a_source_rows(parsed)
    return !isempty(source_rows) && all(row -> abs(row.iform) == 11, source_rows)
end

function _deck_uses_node_condition_initialization(
    parsed::DeckParser.DeckParseResult,
)
    return any(
        row -> row.condition_kind == :node_voltage_initial_condition &&
               row.node_index > 0,
        DeckParser.deck_node_initial_condition_rows(parsed),
    )
end

function _deck_uses_fixed_voltage_source_runtime(parsed::DeckParser.DeckParseResult)
    return any(element -> element isa IdealTransformerVoltageConstraint, parsed.elements) ||
           any(
               iform -> -15 <= iform <= -11,
               DeckParser._deck_over5a_source_execution_iform_values(
                   DeckParser.deck_over5a_source_rows(parsed),
               ),
           )
end

function _deck_fixed_source_initial_voltage_sample(
    parsed::DeckParser.DeckParseResult,
    time_horizon::Symbol,
    initial_voltage_source::Symbol,
    saturated_transformer_intake,
)
    if initial_voltage_source in (:zero, :node_conditions)
        return _deck_runtime_initial_voltage_sample(parsed, initial_voltage_source)
    end
    initial_voltage_source == :none && time_horizon == :deck || return nothing

    # BPA's phasor pass admits started Type 14 sources. The transient
    # source transfer is evaluated by OVER16 only after recording this sample.
    if any(DeckParser._active_steady_state_frequency_source, DeckParser.deck_over5a_source_rows(parsed))
        phasor_sample = deck_steady_state_voltage_phasors(
            parsed; saturated_transformer_intake, bpa_fixed_source_startup = true,
        )
        return _apply_deck_node_voltage_conditions(parsed, phasor_sample)
    end
    node_conditions = _deck_node_voltage_initial_sample(parsed)
    return node_conditions === nothing ? _deck_zero_initial_voltage_sample(parsed) : node_conditions
end

function _apply_deck_node_voltage_conditions(parsed::DeckParser.DeckParseResult, phasor_sample)
    node_conditions = _deck_node_voltage_initial_sample(
        parsed, copy(phasor_sample.node_voltage_values),
        phasor_sample=phasor_sample,
    )
    node_conditions === nothing && return phasor_sample
    return merge(phasor_sample, (
        node_voltage_values = node_conditions.node_voltage_values,
        output_voltage_values = node_conditions.output_voltage_values,
        node_voltage_condition_count = node_conditions.node_voltage_condition_count,
        scalar_branch_initial_histories = node_conditions.scalar_branch_initial_histories,
        coupled_branch_initial_histories = node_conditions.coupled_branch_initial_histories,
        distributed_line_initial_histories = node_conditions.distributed_line_initial_histories,
        piecewise_inductor_initial_histories = node_conditions.piecewise_inductor_initial_histories,
        stage_node_voltage_history = node_conditions.stage_node_voltage_history,
    ))
end

function _deck_uses_current_zero_switching(parsed::DeckParser.DeckParseResult)
    return !isempty(_deck_current_zero_switch_names(parsed))
end

function _deck_has_branch_initial_history(parsed::DeckParser.DeckParseResult)
    return any(row -> row.condition_kind == :node_current_initial_condition,
        parsed.node_initial_condition_rows)
end

function _deck_uses_piecewise_dc_startup(parsed::DeckParser.DeckParseResult)
    return _deck_uses_type11_zero_state_initialization(parsed) &&
           isempty(parsed.control_system_source_rows) &&
           !_deck_has_other_nonlinear_runtime_owners(parsed) &&
           !isempty(parsed.piecewise_nonlinear_inductor_rows) &&
           all(row -> row.nonlinear_type == PIECEWISE_NONLINEAR_INDUCTOR_TYPE,
               parsed.piecewise_nonlinear_inductor_rows)
end

function _deck_has_started_sinusoidal_voltage_sources(parsed::DeckParser.DeckParseResult)
    sources = parsed.over5a_source_rows
    return any(DeckParser._active_steady_state_frequency_source, sources) &&
           all(source -> source.node_value > 0 &&
               (source.iform == 11 ||
                (source.iform == 14 && DeckParser._active_steady_state_frequency_source(source))),
               sources)
end

_deck_has_coupled_lumped_impedance(parsed::DeckParser.DeckParseResult) =
    any(row -> row.line_kind === :mutual_source_equivalent, parsed.coupled_line_rows)

function _deck_uses_switched_coupled_transformer_startup(parsed::DeckParser.DeckParseResult)
    _deck_has_coupled_lumped_impedance(parsed) &&
        get(parsed.card_counts, :fixed_card_saturated_transformer_intake, 0) > 0 ||
        return false
    sources = parsed.over5a_source_rows
    switches = filter(element -> element isa TimeSwitch, parsed.elements)
    switch_rows = parsed.over5_switch_rows
    line_states = DeckParser.deck_distributed_transposed_line_modal_branch_states(parsed)
    if isempty(line_states)
        length(sources) == length(switches) == 3 || return false
        all(row -> row.line_kind === :mutual_source_equivalent, parsed.coupled_line_rows) ||
            return false
        all(element -> element isa Union{CapacitorBranch,TheveninSource,TimeSwitch}, parsed.elements) ||
            return false
    else
        length(sources) == 6 && length(switches) == 4 && length(line_states) == 2 ||
            return false
        all(line -> line.phase_count == 3, line_states) || return false
        all(row -> row.line_kind in (:mutual_source_equivalent, :distributed_transmission_line) &&
                   !row.sampled_frequency_data_requested, parsed.coupled_line_rows) || return false
        all(element -> element isa Union{ConductanceBranch,SeriesRLBranch,TheveninSource,TimeSwitch,
                        DeckParser.DistributedTransposedLineCompanionAdmittance}, parsed.elements) ||
            return false
    end
    return all(source -> source.iform == 14 && source.node_value > 0 &&
                         source.tstart < 0.0 && source.sfreq == first(sources).sfreq, sources) &&
           all(switch -> switch.initially_closed, switches) &&
           length(switch_rows) == length(switches) &&
           all(row -> isfinite(row.open_time_s) && row.open_time_s > 0.0 &&
                      row.layout_kind !== :statistical_current_margin_opening, switch_rows) &&
           !_deck_has_nonlinear_runtime_owners(parsed) &&
           all(isempty, (
               parsed.node_initial_condition_rows, parsed.bergeron_line_rows,
               parsed.coupled_phase_pi_section_rows, parsed.sampled_frequency_line_rows,
               parsed.semlyen_line_groups, parsed.rational_frequency_line_groups,
               parsed.generator_equivalent_rows, parsed.universal_machine_definition_rows,
               parsed.control_system_source_rows, parsed.control_system_function_rows,
               parsed.control_system_expression_rows, parsed.control_system_device_rows,
           ))
end

function _deck_uses_coupled_rl_ac_startup(parsed::DeckParser.DeckParseResult)
    return _deck_has_started_sinusoidal_voltage_sources(parsed) &&
           all(row -> row.condition_kind == :node_voltage_initial_condition &&
               row.node_index > 0, parsed.node_initial_condition_rows) &&
           _deck_has_coupled_lumped_impedance(parsed) &&
           all(row -> row.line_kind == :mutual_source_equivalent, parsed.coupled_line_rows) &&
           all(element -> element isa Union{ConductanceBranch,TheveninSource}, parsed.elements) &&
           !_deck_has_nonlinear_runtime_owners(parsed) &&
           all(isempty, (
               parsed.bergeron_line_rows, parsed.coupled_phase_pi_section_rows,
               parsed.sampled_frequency_line_rows, parsed.semlyen_line_groups,
               parsed.rational_frequency_line_groups, parsed.generator_equivalent_rows,
               parsed.universal_machine_definition_rows, parsed.control_system_source_rows,
               parsed.control_system_function_rows, parsed.control_system_expression_rows,
               parsed.control_system_device_rows, parsed.over5_switch_rows,
           ))
end

function _deck_uses_type11_single_phase_line_startup(parsed::DeckParser.DeckParseResult)
    return _deck_uses_type11_zero_state_initialization(parsed) &&
           isempty(parsed.node_initial_condition_rows) &&
           !isempty(parsed.coupled_line_rows) &&
           all(row -> row.line_kind == :distributed_transmission_line &&
               row.phase_index == 1 && !row.sampled_frequency_data_requested,
               parsed.coupled_line_rows) &&
           all(element -> element isa Union{
               ConductanceBranch,TheveninSource,DeckParser.DistributedTransposedLineCompanionAdmittance,
           }, parsed.elements) &&
           !_deck_has_nonlinear_runtime_owners(parsed) &&
           all(isempty, (
               parsed.bergeron_line_rows, parsed.coupled_phase_pi_section_rows,
               parsed.generator_equivalent_rows, parsed.universal_machine_definition_rows,
               parsed.control_system_source_rows, parsed.control_system_function_rows,
               parsed.control_system_device_rows, parsed.control_system_expression_rows,
               parsed.over5_switch_rows,
           ))
end

function _deck_uses_coupled_ac_history_startup(parsed::DeckParser.DeckParseResult)
    return _deck_has_started_sinusoidal_voltage_sources(parsed) &&
           isempty(parsed.control_system_source_rows) &&
           (!isempty(parsed.coupled_phase_pi_section_rows) || !isempty(parsed.coupled_line_rows)) &&
           _deck_has_branch_initial_history(parsed)
end

function _deck_uses_harmonic_transposed_line_startup(parsed::DeckParser.DeckParseResult)
    return _deck_has_started_sinusoidal_voltage_sources(parsed) &&
           isempty(parsed.node_initial_condition_rows) &&
           !isempty(parsed.coupled_line_rows) &&
           all(row -> row.line_kind == :distributed_transmission_line &&
               !row.sampled_frequency_data_requested, parsed.coupled_line_rows) &&
           all(
               element -> element isa Union{
                   ConductanceBranch,TheveninSource,DeckParser.DistributedTransposedLineCompanionAdmittance,
               },
               parsed.elements,
           ) &&
           !_deck_has_nonlinear_runtime_owners(parsed) &&
           all(isempty, (
               parsed.bergeron_line_rows, parsed.coupled_phase_pi_section_rows,
               parsed.sampled_frequency_line_rows, parsed.semlyen_line_groups,
               parsed.rational_frequency_line_groups, parsed.generator_equivalent_rows,
               parsed.universal_machine_definition_rows, parsed.control_system_source_rows,
               parsed.control_system_function_rows, parsed.control_system_expression_rows,
               parsed.control_system_device_rows, parsed.over5_switch_rows,
           ))
end

function _deck_uses_scalar_reactive_ac_startup(parsed::DeckParser.DeckParseResult)
    return _deck_has_started_sinusoidal_voltage_sources(parsed) &&
           any(element -> element isa Union{SeriesRLBranch,SeriesRLCBranch,CapacitorBranch}, parsed.elements) &&
           all(element -> element isa Union{SeriesRLBranch,SeriesRLCBranch,CapacitorBranch,ConductanceBranch,TheveninSource},
               parsed.elements) &&
           !_deck_has_nonlinear_runtime_owners(parsed) &&
           all(isempty, (
               parsed.bergeron_line_rows, parsed.coupled_line_rows,
               parsed.coupled_phase_pi_section_rows, parsed.sampled_frequency_line_rows,
               parsed.semlyen_line_groups, parsed.rational_frequency_line_groups,
               parsed.generator_equivalent_rows, parsed.universal_machine_definition_rows,
               parsed.control_system_source_rows, parsed.control_system_function_rows,
               parsed.control_system_expression_rows, parsed.control_system_device_rows,
               parsed.over5_switch_rows,
           ))
end

function _deck_bpa_initial_sample(
    parsed::DeckParser.DeckParseResult,
    time_horizon::Symbol,
    initial_voltage_source::Symbol,
    saturated_transformer_intake = nothing,
)
    marti_lines = filter(element -> element isa HistoricalMartiLine, parsed.elements)
    if !isempty(marti_lines)
        initial_voltage_source == :none || throw(ArgumentError(
            "historical JMARTI uses its fixed-card source startup convention",
        ))
        length(marti_lines) == 1 &&
            all(element -> element isa Union{HistoricalMartiLine,ConductanceBranch,TheveninSource}, parsed.elements) &&
            isempty(parsed.over5_switch_rows) &&
            isempty(parsed.sampled_frequency_line_rows) &&
            isempty(parsed.rational_frequency_line_groups) &&
            isempty(parsed.semlyen_line_groups) ||
            throw(ArgumentError("historical JMARTI supports one fixed line with memoryless loads and sources"))
        sources = parsed.over5a_source_rows
        length(sources) == 3 && first(sources).sfreq > 0.0 &&
            sort!(getfield.(sources, :node_value)) == sort(only(marti_lines).line.from_nodes) &&
            all(row -> row.iform == 14 && row.sfreq == first(sources).sfreq, sources) ||
            throw(ArgumentError("historical JMARTI requires one fixed Type 14 source per sending node at one frequency"))
        all(row -> row.tstart == 0.0, sources) && return _deck_zero_initial_voltage_sample(parsed)
        all(row -> row.tstart < 0.0, sources) ||
            throw(ArgumentError("historical JMARTI sources must share cold or harmonic startup"))
        sample = deck_steady_state_voltage_phasors(parsed)
        return merge(sample, (exact_discrete_histories = true,))
    end
    time_horizon == :deck && initial_voltage_source == :none || return nothing
    if DeckParser._deck_supports_periodic_sampled_current_wave_group(parsed) ||
       (saturated_transformer_intake isa DeckParser.DeckSaturatedTransformerIntake &&
        saturated_transformer_intake.interconnection !== nothing)
        return _deck_fixed_source_initial_voltage_sample(
            parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
        )
    end
    if length(parsed.sampled_frequency_line_rows) == 1 &&
       any(row -> DeckParser._deck_sampled_line_pi_startup(
            parsed, parsed.coupled_line_rows[row.branch_row_index],
        ) !== nothing, parsed.sampled_frequency_line_rows) &&
       any(DeckParser._active_steady_state_frequency_source, parsed.over5a_source_rows)
        return _deck_fixed_source_initial_voltage_sample(
            parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
        )
    end
    if _deck_uses_piecewise_dc_startup(parsed)
        sample = _deck_node_voltage_initial_sample(parsed)
        sample === nothing && (sample = _deck_zero_initial_voltage_sample(parsed))
        return merge(sample, (piecewise_inductor_dc_startup = true,))
    end
    any(row -> row.condition_kind == :nonlinear_branch_initial_condition,
        parsed.node_initial_condition_rows) && throw(ArgumentError(
            "Type 4 nonlinear initial conditions require a Type 93 nonlinear network with Type 11 DC startup",
        ))
    # With the deck selecting startup, started TACS AC rows require the
    # harmonic solution even on the impedance-source network route.
    starts_in_ac = any(parsed.control_system_source_rows) do source
        source.activation_start_time_s < 0.0 &&
            (source.source_type == 14 ||
             (source.source_type in (90, 91) &&
              coalesce(source.amplitude, 0.0) == 0.0))
    end
    has_voltage_observations = any(source -> source.source_type == 90,
        parsed.control_system_source_rows)
    if !starts_in_ac && !has_voltage_observations
        if _deck_uses_harmonic_transposed_line_startup(parsed)
            sample = _deck_fixed_source_initial_voltage_sample(
                parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
            )
            return merge(sample, (stage_distributed_line_tick_zero = true,))
        end
        if _deck_uses_scalar_reactive_ac_startup(parsed) || _deck_uses_coupled_ac_history_startup(parsed) ||
           _deck_uses_coupled_rl_ac_startup(parsed) ||
           (!isempty(parsed.coupled_phase_pi_section_rows) &&
            any(DeckParser._active_steady_state_frequency_source, parsed.over5a_source_rows))
            return _deck_fixed_source_initial_voltage_sample(
                parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
            )
        end
        if _deck_uses_type11_single_phase_line_startup(parsed)
            return _deck_zero_initial_voltage_sample(parsed)
        end
        if _deck_uses_type11_zero_state_initialization(parsed) &&
           (_deck_has_branch_initial_history(parsed) ||
            !isempty(parsed.coupled_phase_pi_section_rows))
            sample = _deck_node_voltage_initial_sample(parsed)
            return sample === nothing ? _deck_zero_initial_voltage_sample(parsed) : sample
        end
        if (!isempty(parsed.coupled_phase_pi_section_rows) || !isempty(parsed.coupled_line_rows)) &&
           _deck_has_branch_initial_history(parsed)
            return _deck_node_voltage_initial_sample(parsed)
        end
        if _deck_has_coupled_lumped_impedance(parsed)
            sample = _deck_node_voltage_initial_sample(parsed)
            return sample === nothing ? _deck_zero_initial_voltage_sample(parsed) : sample
        end
        return nothing
    end
    sample = deck_steady_state_voltage_phasors(
        parsed; saturated_transformer_intake, bpa_control_startup = true,
    )
    startup = merge(sample, (bpa_control_startup = true,))
    return _apply_deck_node_voltage_conditions(parsed, startup)
end

function _deck_has_nonlinear_runtime_owners(
    parsed::DeckParser.DeckParseResult,
)
    return !isempty(DeckParser.deck_piecewise_nonlinear_inductor_rows(parsed)) ||
           _deck_has_other_nonlinear_runtime_owners(parsed)
end

function _deck_has_other_nonlinear_runtime_owners(parsed::DeckParser.DeckParseResult)
    return !isempty(DeckParser.deck_zinc_oxide_nonlinear_rows(parsed)) ||
           !isempty(DeckParser.deck_nonlinear_resistance_rows(parsed)) ||
           !isempty(DeckParser.deck_triggered_timed_resistance_rows(parsed)) ||
           !isempty(DeckParser.deck_switching_nonlinear_resistor_rows(parsed)) ||
           !isempty(DeckParser.deck_hysteretic_inductor_rows(parsed)) ||
           !isempty(DeckParser.deck_arrester_nonlinear_rows(parsed))
end

function _deck_uses_switched_nonlinear_runtime(
    parsed::DeckParser.DeckParseResult,
)
    return _deck_has_nonlinear_runtime_owners(parsed) &&
           deck_over16_boundary_plan(parsed).switch_count > 0
end

function _deck_uses_controlled_switch_nonlinear_runtime(
    parsed::DeckParser.DeckParseResult,
)
    return _deck_has_nonlinear_runtime_owners(parsed) &&
           !isempty(DeckParser.deck_control_system_switch_coupling_rows(parsed))
end

function _deck_uses_dynamic_nonlinear_runtime(
    parsed::DeckParser.DeckParseResult,
)
    return _deck_uses_switched_nonlinear_runtime(parsed) ||
           _deck_uses_controlled_switch_nonlinear_runtime(parsed)
end

function _deck_uses_control_system_feedback_runtime(
    parsed::DeckParser.DeckParseResult,
)
    isempty(DeckParser.deck_control_system_source_rows(parsed)) &&
    isempty(DeckParser.deck_control_system_function_rows(parsed)) &&
    isempty(DeckParser.deck_control_system_expression_rows(parsed)) &&
    isempty(DeckParser.deck_control_system_device_rows(parsed)) && return false
    return any(
        row -> abs(row.iform) == 17 || abs(row.iform) >= 60,
        DeckParser.deck_over5a_source_rows(parsed),
    ) || deck_over16_boundary_plan(parsed).source_tacs_override_count > 0
end

function _deck_current_zero_steady_state_supported(
    parsed::DeckParser.DeckParseResult,
)
    source_rows = DeckParser.deck_over5a_source_rows(parsed)
    !isempty(source_rows) && all(row -> abs(row.iform) in (11, 14), source_rows) ||
        return false
    current_zero_names = _deck_current_zero_switch_names(parsed)
    return any(
        row -> row.name in current_zero_names &&
               uppercase(strip(row.closed_marker)) == "CLOSED",
        DeckParser.deck_over5_switch_rows(parsed),
    )
end

function _deck_uses_primary_mixed_nonlinear_runtime(
    parsed::DeckParser.DeckParseResult,
)
    _deck_has_nonlinear_runtime_owners(parsed) || return false
    deck_over16_boundary_plan(parsed).switch_count == 0 || return false
    isempty(DeckParser.deck_universal_machine_definition_rows(parsed)) || return false
    isempty(DeckParser.deck_distributed_transposed_line_modal_branch_states(parsed)) ||
        return false
    isempty(parsed.control_system_function_rows) || return false
    isempty(parsed.control_system_expression_rows) || return false
    isempty(parsed.control_system_device_rows) || return false
    source_rows = DeckParser.deck_over5a_source_rows(parsed)
    return isempty(source_rows) || all(row -> abs(row.iform) in (11, 14), source_rows)
end

function _deck_uses_primary_gapless_zinc_oxide_runtime(parsed::DeckParser.DeckParseResult)
    zinc_oxide = DeckParser.deck_zinc_oxide_nonlinear_rows(parsed)
    initialization = DeckParser.deck_zinc_oxide_initialization_rows(parsed)
    return length(zinc_oxide) == 1 && length(initialization) == 1 &&
           only(zinc_oxide).source_kind != :copy_reference &&
           only(initialization).gap_voltage <= 0.0 &&
           isempty(DeckParser.deck_piecewise_nonlinear_inductor_rows(parsed)) &&
           isempty(DeckParser.deck_nonlinear_resistance_rows(parsed)) &&
           isempty(DeckParser.deck_triggered_timed_resistance_rows(parsed)) &&
           isempty(DeckParser.deck_switching_nonlinear_resistor_rows(parsed)) &&
           isempty(DeckParser.deck_hysteretic_inductor_rows(parsed)) &&
           isempty(DeckParser.deck_arrester_nonlinear_rows(parsed)) &&
           all(element -> element isa Union{ConductanceBranch,TheveninSource,CurrentInjection},
               parsed.elements) &&
           _deck_uses_primary_mixed_nonlinear_runtime(parsed)
end

function _deck_emt_execution_result(
    trace::DeckEMTTrace,
    parsed::DeckParser.DeckParseResult,
    ::Val{false};
    context=nothing,
    nonlinear_run=nothing,
)
    return trace
end

function _deck_emt_execution_result(
    trace::DeckEMTTrace,
    parsed::DeckParser.DeckParseResult,
    ::Val{true};
    context=nothing,
    nonlinear_run=nothing,
)
    return DeckEMTExecution(
        trace,
        electromagnetic_terminal_state(
            parsed,
            trace;
            context,
            nonlinear_run,
        ),
        context === nothing ?
            SeriesRLCAlterationRecord[] :
            copy(context.series_rlc_alteration_records),
    )
end

function _run_deck_emt(
    parsed::DeckParser.DeckParseResult;
    capture_terminal_state::Val{C}=Val(false),
    case_random_word::Union{Nothing,Base.RefValue{Int64}}=nothing,
    dt_s::Float64 = 20e-6,
    t_end_s::Float64 = 0.0,
    initial_voltage_source::Symbol = :none,
    saturated_transformer_branch_runtime_enabled::Bool = false,
    coupled_lumped_sequence_history_enabled::Bool = false,
    distributed_transposed_line_runtime_enabled::Bool = true,
    recorded_step_indices = nothing,
    series_rlc_alterations::AbstractVector{<:SeriesRLCAlteration} =
        SeriesRLCAlteration[],
    time_horizon::Symbol = :arguments,
    output_schedule::Symbol = :all_steps,
    synchronous_machine_output_runtime_enabled::Bool = false,
    source_signal_provider::AbstractSourceSignalProvider = IdentitySourceSignalProvider(),
) where {C}
    _check_study_access(active_solver_backend())
    _require_supported_semlyen_setup(parsed)
    _reject_clock_pair_emt(parsed)
    time_horizon in (:arguments, :deck) ||
        throw(ArgumentError("unsupported EMT time horizon $time_horizon"))
    saturated_transformer_branch_runtime_enabled |=
        get(parsed.card_counts, :fixed_card_saturated_transformer_interconnection, 0) > 0
    if time_horizon != :deck && any(
        row -> row.layout_kind === :statistical_current_margin_opening, parsed.over5_switch_rows,
    )
        throw(ArgumentError("declared STATISTICS opening requires the fixed deck horizon"))
    end
    output_schedule in (:all_steps, :print, :plot, :print_and_plot) ||
        throw(ArgumentError("unsupported EMT output schedule $output_schedule"))
    recorded_step_indices !== nothing && output_schedule != :all_steps &&
        throw(ArgumentError("recorded_step_indices and a deck output schedule cannot both be supplied"))
    universal_machine_definitions = [
        row for row in DeckParser.deck_universal_machine_definition_rows(parsed)
        if row.card_index == 1 && row.machine_type in 1:12
    ]
    universal_machine_outputs =
        DeckParser.deck_universal_machine_output_summary_rows(parsed)
    universal_machine_horizon_requested =
        time_horizon == :deck &&
        length(universal_machine_outputs) == 1 &&
        initial_voltage_source == :none &&
        !synchronous_machine_output_runtime_enabled &&
        isempty(series_rlc_alterations) &&
        source_signal_provider isa IdentitySourceSignalProvider
    if universal_machine_horizon_requested &&
       length(universal_machine_definitions) > 1 &&
       only(universal_machine_outputs).machine_count == length(universal_machine_definitions) &&
       all(row -> row.machine_type == 4, universal_machine_definitions)
        DeckParser.assert_deck_valid!(parsed)
        throw(ArgumentError(
            "the ordinary deck horizon does not support a coupled Type-4 induction-machine fleet",
        ))
    end
    if !isempty(DeckParser.deck_fixed_source_constraint_rows(parsed))
        parsed = apply_deck_fixed_source_load_flow(parsed).deck
    end
    timing =
        time_horizon == :deck ?
        deck_fixed_step_horizon(parsed) :
        (dt_s = dt_s, t_end_s = t_end_s)
    runtime_dt_s = Float64(timing.dt_s)
    runtime_t_end_s = Float64(timing.t_end_s)
    runtime_recorded_step_indices =
        recorded_step_indices === nothing && output_schedule != :all_steps ?
        deck_output_step_indices(
            parsed,
            runtime_dt_s,
            runtime_t_end_s;
            schedule = output_schedule,
        ) :
        recorded_step_indices
    if _deck_has_prearmed_switching_resistor(parsed) &&
       !(time_horizon == :deck && initial_voltage_source == :none &&
         !saturated_transformer_branch_runtime_enabled &&
         !coupled_lumped_sequence_history_enabled &&
         !synchronous_machine_output_runtime_enabled &&
         isempty(series_rlc_alterations) &&
         source_signal_provider isa IdentitySourceSignalProvider &&
         _deck_uses_primary_mixed_nonlinear_runtime(parsed))
        throw(ArgumentError("prearmed Type 99 requires the ordinary fixed-card nonlinear runtime"))
    end
    if universal_machine_horizon_requested &&
       length(universal_machine_definitions) == 1 &&
       only(universal_machine_outputs).machine_count == 1
        case_random_word === nothing ||
            throw(ArgumentError("TACS RAN requires a timestep-owned control expression runtime"))
        machine_horizon = run_deck_universal_machine_horizon(
            parsed;
            machine_index = universal_machine_definitions[1].machine_index,
            time_step_s = runtime_dt_s,
        )
        machine_trace = _deck_universal_machine_trace(parsed, machine_horizon)
        trace = runtime_recorded_step_indices === nothing ? machine_trace :
            scheduled_trace(machine_trace, runtime_recorded_step_indices)
        return _deck_emt_execution_result(
            trace,
            parsed,
            capture_terminal_state,
        )
    end
    synchronous_machine_indices = unique(
        row.machine_index
        for row in DeckParser.deck_synchronous_machine_terminal_voltage_rows(parsed)
    )
    if synchronous_machine_output_runtime_enabled &&
       length(synchronous_machine_indices) == 1 &&
       initial_voltage_source in (:none, :synchronous_machine_terminals) &&
       isempty(series_rlc_alterations) &&
       source_signal_provider isa IdentitySourceSignalProvider
        case_random_word === nothing ||
            throw(ArgumentError("TACS RAN requires a timestep-owned control expression runtime"))
        synchronous_step_count = fixed_step_count(runtime_dt_s, runtime_t_end_s)
        synchronous_step_count > 0 || throw(ArgumentError(
            "synchronous-machine runtime requires at least one dynamic step",
        ))
        synchronous_horizon = run_deck_synchronous_machine_horizon(
            parsed;
            time_step_s = runtime_dt_s,
            dynamic_step_count = synchronous_step_count,
            saturated_transformer_branch_runtime_enabled,
            coupled_lumped_sequence_history_enabled,
            recorded_step_indices = runtime_recorded_step_indices,
        )
        isempty(synchronous_horizon.deferred_effects) || throw(ArgumentError(
            "synchronous-machine runtime has unresolved effects: " *
            join(string.(synchronous_horizon.deferred_effects), ','),
        ))
        return _deck_emt_execution_result(
            synchronous_horizon.trace,
            parsed,
            capture_terminal_state,
        )
    elseif synchronous_machine_output_runtime_enabled &&
           !isempty(synchronous_machine_indices)
        throw(ArgumentError(
            "synchronous-machine runtime configuration is not owned by the native Julia horizon",
        ))
    end
    saturated_transformer_dynamic_runtime =
        saturated_transformer_branch_runtime_enabled &&
        let intake = _deck_runtime_saturated_transformer_intake(parsed)
            intake !== nothing && !isempty(intake.breakpoints)
        end
    fixed_voltage_source_runtime = _deck_uses_fixed_voltage_source_runtime(parsed)
    switched_nonlinear_dynamic_runtime =
        _deck_uses_dynamic_nonlinear_runtime(parsed) ||
        (time_horizon == :deck && initial_voltage_source == :none &&
         _deck_uses_piecewise_dc_startup(parsed))
    control_system_feedback_runtime =
        _deck_uses_control_system_feedback_runtime(parsed)
    if (
        distributed_transposed_line_runtime_enabled &&
        (
            _deck_has_dynamic_distributed_line(parsed) ||
            !isempty(DeckParser.deck_bergeron_line_rows(parsed)) ||
            _deck_has_frequency_dependent_line_runtime(parsed)
        ) ||
        saturated_transformer_dynamic_runtime ||
        fixed_voltage_source_runtime ||
        switched_nonlinear_dynamic_runtime ||
        control_system_feedback_runtime ||
        (time_horizon == :deck && runtime_t_end_s > 0.0 && _deck_has_coupled_lumped_impedance(parsed)) ||
        (runtime_t_end_s > 0.0 && !isempty(parsed.coupled_phase_pi_section_rows)) ||
        (time_horizon == :deck && initial_voltage_source == :none &&
         (_deck_uses_scalar_reactive_ac_startup(parsed) || _deck_uses_coupled_ac_history_startup(parsed))) ||
        (time_horizon == :deck && initial_voltage_source == :none &&
         _deck_uses_type11_zero_state_initialization(parsed) &&
         !isempty(parsed.coupled_line_rows) && _deck_has_branch_initial_history(parsed))
    ) &&
       (initial_voltage_source in (:none, :steady_state) ||
        (fixed_voltage_source_runtime && initial_voltage_source in (:zero, :node_conditions))) &&
       !synchronous_machine_output_runtime_enabled
        saturated_transformer_intake =
            _deck_runtime_saturated_transformer_intake(parsed)
        augmented_node_count =
            saturated_transformer_intake === nothing ?
            length(parsed.node_map) :
            _saturated_transformer_runtime_node_count(
                parsed,
                saturated_transformer_intake,
            )
        boundary_state = _deck_dynamic_timestep_state(
            parsed,
            augmented_node_count,
            runtime_dt_s,
        )
        infer_energized_inlet = time_horizon == :deck &&
            initial_voltage_source == :none &&
            saturated_transformer_intake !== nothing &&
            _deck_uses_switched_coupled_transformer_startup(parsed)
        initial_sample = fixed_voltage_source_runtime ?
            _deck_fixed_source_initial_voltage_sample(
                parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
            ) : nothing
        if initial_sample === nothing && !infer_energized_inlet
            initial_sample = _deck_bpa_initial_sample(
                parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
            )
        end
        boundary_run = run_deck_emt_with_over16_boundary(
            parsed,
            boundary_state;
            dt_s = runtime_dt_s,
            t_end_s = runtime_t_end_s,
            steady_state_initial_sample_enabled =
                initial_voltage_source == :steady_state || infer_energized_inlet,
            supplied_initial_sample = initial_sample,
            saturated_transformer_intake = saturated_transformer_intake,
            saturated_transformer_nonlinear_current_enabled =
                saturated_transformer_intake !== nothing,
            coupled_lumped_sequence_history_enabled =
                coupled_lumped_sequence_history_enabled ||
                !isempty(DeckParser.deck_coupled_lumped_sequence_impedances(parsed)),
            time_switch_event_delay_s =
                time_horizon == :deck ? runtime_dt_s : 0.0,
            current_zero_switching =
                time_horizon == :deck &&
                _deck_uses_current_zero_switching(parsed),
            recorded_step_indices = runtime_recorded_step_indices,
            series_rlc_alterations = series_rlc_alterations,
            store_step_updates = switched_nonlinear_dynamic_runtime,
            capture_terminal_owners = C,
            case_random_word,
            source_signal_provider = source_signal_provider,
        )
        requested_trace = _deck_requested_electrical_trace(parsed, boundary_run.trace)
        if switched_nonlinear_dynamic_runtime
            requested_trace = _append_deck_nonlinear_outputs(
                requested_trace,
                boundary_run,
            )
        end
        trace = _append_recorded_control_outputs(requested_trace, boundary_run.trace, parsed)
        case_random_word === nothing ||
            (case_random_word[] = _deck_case_terminal_random_word(boundary_run.context))
        return _deck_emt_execution_result(
            trace,
            parsed,
            capture_terminal_state;
            context = boundary_run.context,
            nonlinear_run = boundary_run,
        )
    end

    primary_mixed_nonlinear_runtime =
        (
            time_horizon == :deck ||
            !isempty(DeckParser.deck_triggered_timed_resistance_rows(parsed)) ||
            !isempty(DeckParser.deck_piecewise_nonlinear_inductor_rows(parsed))
        ) &&
        initial_voltage_source == :none &&
        !saturated_transformer_branch_runtime_enabled &&
        !coupled_lumped_sequence_history_enabled &&
        !synchronous_machine_output_runtime_enabled &&
        source_signal_provider isa IdentitySourceSignalProvider &&
        _deck_uses_primary_mixed_nonlinear_runtime(parsed)
    if primary_mixed_nonlinear_runtime
        nonlinear_run = _run_primary_nonlinear_deck(
            parsed;
            dt_s = runtime_dt_s,
            t_end_s = runtime_t_end_s,
            recorded_step_indices = runtime_recorded_step_indices,
            fixed_card_startup = time_horizon == :deck,
            source_signal_provider = source_signal_provider,
            case_random_word,
        )
        trace = _append_deck_nonlinear_outputs(nonlinear_run.trace, nonlinear_run)
        case_random_word === nothing ||
            (case_random_word[] = _deck_case_terminal_random_word(nonlinear_run.context))
        return _deck_emt_execution_result(
            trace,
            parsed,
            capture_terminal_state;
            context = nonlinear_run.context,
            nonlinear_run,
        )
    end
    isempty(DeckParser.deck_piecewise_nonlinear_inductor_rows(parsed)) ||
        throw(ArgumentError(
            "piecewise nonlinear inductors require the primary memoryless-network runtime",
        ))

    current_zero_switching =
        time_horizon == :deck &&
        initial_voltage_source in (:none, :zero, :steady_state) &&
        !saturated_transformer_branch_runtime_enabled &&
        !coupled_lumped_sequence_history_enabled &&
        _deck_uses_current_zero_switching(parsed)
    type11_zero_state_initialization =
        time_horizon == :deck &&
        initial_voltage_source == :none &&
        !current_zero_switching &&
        !saturated_transformer_branch_runtime_enabled &&
        !coupled_lumped_sequence_history_enabled &&
        _deck_uses_type11_zero_state_initialization(parsed)
    node_condition_initialization =
        time_horizon == :deck &&
        initial_voltage_source == :none &&
        !current_zero_switching &&
        !saturated_transformer_branch_runtime_enabled &&
        !coupled_lumped_sequence_history_enabled &&
        _deck_uses_node_condition_initialization(parsed)
    runtime_initial_voltage_source =
        current_zero_switching && initial_voltage_source == :none ?
        (_deck_current_zero_steady_state_supported(parsed) ? :steady_state : :zero) :
        node_condition_initialization ?
        :node_conditions :
        type11_zero_state_initialization ?
        :zero :
        initial_voltage_source
    initial_sample =
        _deck_runtime_initial_voltage_sample(parsed, runtime_initial_voltage_source)
    saturated_transformer_intake =
        saturated_transformer_branch_runtime_enabled ?
        _deck_runtime_saturated_transformer_intake(parsed) :
        nothing
    if initial_sample === nothing || type11_zero_state_initialization || node_condition_initialization
        deck_startup_sample = _deck_bpa_initial_sample(
            parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
        )
        deck_startup_sample === nothing || (initial_sample = deck_startup_sample)
    end
    context =
        saturated_transformer_intake !== nothing ?
        saturated_transformer_branch_augmented_step_context(
            parsed,
            saturated_transformer_intake;
            dt_s = runtime_dt_s,
            t_end_s = runtime_t_end_s,
            transformer_branch_shunt_capacitance_rows =
                _deck_transformer_branch_shunt_capacitance_rows(parsed, nothing),
            include_coupled_lumped_sequence_history =
                coupled_lumped_sequence_history_enabled,
            recorded_step_indices = runtime_recorded_step_indices,
            source_signal_provider = source_signal_provider,
        ) :
        coupled_lumped_sequence_history_enabled &&
        !isempty(DeckParser.deck_coupled_lumped_sequence_impedances(parsed)) ?
        coupled_lumped_sequence_augmented_step_context(
            parsed;
            dt_s = runtime_dt_s,
            t_end_s = runtime_t_end_s,
            recorded_step_indices = runtime_recorded_step_indices,
            source_signal_provider = source_signal_provider,
        ) :
        initialize_step_context(
            parsed;
            dt_s = runtime_dt_s,
            t_end_s = runtime_t_end_s,
            recorded_step_indices = runtime_recorded_step_indices,
            time_switch_event_delay_s =
                time_horizon == :deck ? runtime_dt_s : 0.0,
            current_zero_switching = current_zero_switching,
            source_signal_provider = source_signal_provider,
        )
    configure_series_rlc_alterations!(context, series_rlc_alterations)
    initial_sample = _initial_voltage_sample_for_context(
        initial_sample,
        context.system.node_count,
    )
    initial_control_voltage =
        initial_sample !== nothing &&
        hasproperty(initial_sample, :node_voltage_values) ?
        initial_sample.node_voltage_values :
        initial_sample
    initial_control_voltage === nothing ||
        _initialize_control_system_network_steady_state!(
            context,
            initial_control_voltage;
            parsed,
            steady_state_sample = initial_sample,
        )
    case_random_word === nothing || _seed_deck_case_random_stream!(context, case_random_word[])
    trace = run_deck_emt(context; initial_voltage_sample = initial_sample)
    trace = _append_deck_control_system_outputs(
        trace,
        parsed,
        initial_sample === nothing ? nothing : initial_control_voltage;
        steady_state_sample = initial_sample,
    )
    case_random_word === nothing ||
        (case_random_word[] = _deck_case_terminal_random_word(context))
    return _deck_emt_execution_result(
        trace,
        parsed,
        capture_terminal_state;
        context,
    )
end

function run_deck_emt(parsed::DeckParser.DeckParseResult; kwargs...)
    return _run_deck_emt(parsed; capture_terminal_state = Val(false), kwargs...)
end

function run_deck_emt_execution(parsed::DeckParser.DeckParseResult; kwargs...)
    return _run_deck_emt(parsed; capture_terminal_state = Val(true), kwargs...)
end

function prepare_emt_study(
    lines;
    source::AbstractString = "deck",
    historical_marti_real_projection::Bool = false,
    kwargs...,
)
    parsed = DeckParser.parse_deck_lines(lines; source, historical_marti_real_projection)
    return prepare_emt_study(parsed; kwargs...)
end

function prepare_emt_study(
    parsed::DeckParser.DeckParseResult;
    dt_s::Float64 = 20e-6,
    t_end_s::Float64 = 0.0,
    initial_voltage_source::Symbol = :none,
    initial_voltage_sample = nothing,
    saturated_transformer_branch_runtime_enabled::Bool = false,
    coupled_lumped_sequence_history_enabled::Bool = false,
    distributed_transposed_line_runtime_enabled::Bool = true,
    recorded_step_indices = nothing,
    series_rlc_alterations::AbstractVector{<:SeriesRLCAlteration} =
        SeriesRLCAlteration[],
    time_horizon::Symbol = :arguments,
    output_schedule::Symbol = :all_steps,
    source_signal_provider::AbstractSourceSignalProvider = IdentitySourceSignalProvider(),
    external_current_injection_provider = nothing,
)
    _check_study_access(active_solver_backend())
    _require_supported_semlyen_setup(parsed)
    if initial_voltage_sample !== nothing &&
       any(element -> element isa HistoricalMartiLine && _marti_uses_real_projection(element),
           parsed.elements)
        throw(ArgumentError("historical JMARTI real-projection replay requires fixed cold startup"))
    end
    _deck_has_prearmed_switching_resistor(parsed) &&
        throw(ArgumentError("prepared EMT does not support prearmed Type 99"))
    parsed = deepcopy(parsed)
    time_horizon in (:arguments, :deck) ||
        throw(ArgumentError("unsupported EMT time horizon $time_horizon"))
    saturated_transformer_branch_runtime_enabled |=
        get(parsed.card_counts, :fixed_card_saturated_transformer_interconnection, 0) > 0
    declared_statistical_opening = any(
        row -> row.layout_kind === :statistical_current_margin_opening, parsed.over5_switch_rows,
    )
    if declared_statistical_opening && time_horizon != :deck
        throw(ArgumentError("declared STATISTICS opening requires the fixed deck horizon"))
    end
    _reject_clock_pair_emt(parsed)
    output_schedule in (:all_steps, :print, :plot, :print_and_plot) ||
        throw(ArgumentError("unsupported EMT output schedule $output_schedule"))
    recorded_step_indices !== nothing && output_schedule != :all_steps &&
        throw(ArgumentError("recorded_step_indices and a deck output schedule cannot both be supplied"))
    fixed_voltage_source_runtime = _deck_uses_fixed_voltage_source_runtime(parsed)
    (initial_voltage_source in (:none, :steady_state) ||
     (fixed_voltage_source_runtime && initial_voltage_source in (:zero, :node_conditions))) ||
        throw(ArgumentError(
            "prepared dynamic EMT execution supports :none or :steady_state initialization, or :zero or :node_conditions with fixed voltage-source composition or an ideal transformer",
        ))
    initial_voltage_sample === nothing || initial_voltage_source == :none ||
        throw(ArgumentError(
            "an explicit initial voltage sample cannot be combined with initial_voltage_source",
        ))
    timing =
        time_horizon == :deck ?
        deck_fixed_step_horizon(parsed) :
        (dt_s = dt_s, t_end_s = t_end_s)
    runtime_dt_s = Float64(timing.dt_s)
    runtime_t_end_s = Float64(timing.t_end_s)
    runtime_recorded_step_indices =
        recorded_step_indices === nothing && output_schedule != :all_steps ?
        deck_output_step_indices(
            parsed,
            runtime_dt_s,
            runtime_t_end_s;
            schedule = output_schedule,
        ) :
        recorded_step_indices
    infer_energized_inlet = time_horizon == :deck && initial_voltage_source == :none &&
        initial_voltage_sample === nothing && _deck_uses_switched_coupled_transformer_startup(parsed)
    saturated_transformer_intake =
        saturated_transformer_branch_runtime_enabled || infer_energized_inlet ?
        _deck_runtime_saturated_transformer_intake(parsed) :
        nothing
    infer_energized_inlet &= saturated_transformer_intake !== nothing
    saturated_transformer_dynamic_runtime =
        saturated_transformer_intake !== nothing &&
        !isempty(saturated_transformer_intake.breakpoints)
    if declared_statistical_opening && initial_voltage_source == :none &&
       initial_voltage_sample === nothing && !fixed_voltage_source_runtime
        initial_voltage_sample = _deck_runtime_initial_voltage_sample(parsed, :zero)
    elseif fixed_voltage_source_runtime && initial_voltage_sample === nothing
        initial_voltage_sample = _deck_fixed_source_initial_voltage_sample(
            parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
        )
    end
    if initial_voltage_sample === nothing && !infer_energized_inlet
        initial_voltage_sample = _deck_bpa_initial_sample(
            parsed, time_horizon, initial_voltage_source, saturated_transformer_intake,
        )
    end
    primary_gapless_zinc_oxide =
        initial_voltage_source == :none && initial_voltage_sample === nothing &&
        saturated_transformer_intake === nothing && !coupled_lumped_sequence_history_enabled &&
        source_signal_provider isa IdentitySourceSignalProvider &&
        external_current_injection_provider === nothing && isempty(series_rlc_alterations) &&
        _deck_uses_primary_gapless_zinc_oxide_runtime(parsed)
    if primary_gapless_zinc_oxide
        initial_voltage_sample = _deck_runtime_initial_voltage_sample(parsed, :zero)
    end
    fixed_card_timed_resistance =
        time_horizon === :deck && initial_voltage_source === :none &&
        initial_voltage_sample === nothing && _deck_has_fixed_timed_resistance_inlet(parsed) &&
        _deck_uses_primary_mixed_nonlinear_runtime(parsed) &&
        !saturated_transformer_branch_runtime_enabled && !coupled_lumped_sequence_history_enabled &&
        source_signal_provider isa IdentitySourceSignalProvider &&
        external_current_injection_provider === nothing && isempty(series_rlc_alterations)
    dynamic_network_runtime =
        distributed_transposed_line_runtime_enabled &&
        (
            _deck_has_dynamic_distributed_line(parsed) ||
            !isempty(DeckParser.deck_bergeron_line_rows(parsed)) ||
            _deck_has_frequency_dependent_line_runtime(parsed)
        ) ||
        saturated_transformer_dynamic_runtime ||
        fixed_voltage_source_runtime ||
        _deck_uses_dynamic_nonlinear_runtime(parsed) ||
        fixed_card_timed_resistance ||
        _deck_uses_control_system_feedback_runtime(parsed) ||
        (runtime_t_end_s > 0.0 && !isempty(parsed.coupled_phase_pi_section_rows)) ||
        any(
            element -> element isa PowerSemiconductorSwitch ||
                element isa PowerSemiconductorBridgeLeg,
            parsed.elements,
        ) ||
        !isempty(series_rlc_alterations) ||
        initial_voltage_sample !== nothing ||
        external_current_injection_provider !== nothing
    dynamic_network_runtime || throw(ArgumentError(
        "prepared EMT execution currently requires the production dynamic network runtime",
    ))
    augmented_node_count =
        saturated_transformer_intake === nothing ?
        length(parsed.node_map) :
        _saturated_transformer_runtime_node_count(
            parsed,
            saturated_transformer_intake,
        )
    timestep_state = _deck_dynamic_timestep_state(
        parsed,
        augmented_node_count,
        runtime_dt_s,
    )
    runtime = _prepare_dynamic_deck_runtime(
        parsed,
        timestep_state;
        dt_s = runtime_dt_s,
        t_end_s = runtime_t_end_s,
        steady_state_initial_sample_enabled =
            initial_voltage_source == :steady_state || infer_energized_inlet,
        supplied_initial_sample = initial_voltage_sample,
        primary_gapless_zinc_oxide,
        fixed_card_timed_resistance,
        saturated_transformer_intake = saturated_transformer_intake,
        saturated_transformer_nonlinear_current_enabled =
            saturated_transformer_intake !== nothing,
        coupled_lumped_sequence_history_enabled =
            coupled_lumped_sequence_history_enabled ||
            !isempty(DeckParser.deck_coupled_lumped_sequence_impedances(parsed)),
        time_switch_event_delay_s =
            time_horizon == :deck ? runtime_dt_s : 0.0,
        current_zero_switching =
            time_horizon == :deck &&
            _deck_uses_current_zero_switching(parsed),
        recorded_step_indices = runtime_recorded_step_indices,
        series_rlc_alterations = series_rlc_alterations,
        store_step_updates = primary_gapless_zinc_oxide || _deck_uses_dynamic_nonlinear_runtime(parsed) ||
            hasproperty(initial_voltage_sample, :piecewise_inductor_dc_startup),
        source_signal_provider = source_signal_provider,
        over16_step_configs = external_current_injection_provider,
    )
    return PreparedEMTStudy(runtime, parsed)
end

@generated function _tuple_element_alias(
    elements::T,
    element_index::Int,
    expected,
) where {T<:Tuple}
    comparisons = [
        :(element_index == $index && elements[$index] === expected)
        for index in 1:fieldcount(T)
    ]
    return foldl(
        (left, right) -> :($left || $right),
        comparisons;
        init = :(false),
    )
end

function _tuple_element_alias(
    elements::NodalElementSequence,
    element_index::Int,
    expected,
)
    1 <= element_index <= length(elements) || return false
    return _nodal_element_index_alias(
        elements.contiguous_type_batches,
        element_index,
        0,
        expected,
    )
end

_nodal_element_index_alias(::Tuple{}, ::Int, ::Int, _expected) = false

function _nodal_element_index_alias(
    batches::Tuple,
    element_index::Int,
    preceding_count::Int,
    expected,
)
    batch = first(batches)
    final_index = preceding_count + length(batch)
    if element_index <= final_index
        return @inbounds batch[element_index - preceding_count] === expected
    end
    return _nodal_element_index_alias(
        Base.tail(batches),
        element_index,
        final_index,
        expected,
    )
end

_nodal_element_identity_alias(::Tuple{}, _expected) = false

function _nodal_element_identity_alias(batches::Tuple, expected)
    for element in first(batches)
        element === expected && return true
    end
    return _nodal_element_identity_alias(Base.tail(batches), expected)
end

_nodal_source_signal_alias(::Tuple{}, _signal) = false

function _nodal_source_signal_alias(batches::Tuple, signal)
    for element in first(batches)
        hasproperty(element, :value) && getproperty(element, :value) === signal &&
            return true
    end
    return _nodal_source_signal_alias(Base.tail(batches), signal)
end

function _check_prepared_runtime_aliases(runtime::PreparedDynamicDeckRuntime)
    step_configs = runtime.step_configs
    if step_configs isa DynamicDeckStepConfigProvider
        step_configs.timestep_state === runtime.timestep_state ||
            throw(ArgumentError("prepared timestep config must own the workspace timestep state"))
        step_configs.plan === runtime.plan ||
            throw(ArgumentError("prepared timestep config must own the workspace boundary plan"))
    end
    _check_emt_context_aliases(runtime.context)
    source_runtime = runtime.context.source_function_runtime
    if source_runtime !== nothing
        source_runtime.plan === runtime.plan || throw(ArgumentError(
            "prepared source-function runtime must alias the boundary plan",
        ))
    end
    return runtime
end

function _check_emt_context_aliases(context::EMTStepContext)
    elements = context.system.elements
    history_plan = context.electromagnetic_history_plan
    for index in eachindex(history_plan.element_indices)
        element_index = history_plan.element_indices[index]
        kind = history_plan.kinds[index]
        batch_index = history_plan.batch_indices[index]
        batch = if kind == SERIES_RL_HISTORY
            history_plan.series_rl_branches
        elseif kind == SERIES_RLC_HISTORY
            history_plan.series_rlc_branches
        elseif kind == CAPACITOR_HISTORY
            history_plan.capacitor_branches
        elseif kind == COUPLED_INDUCTIVE_HISTORY
            history_plan.coupled_inductive_branches
        elseif kind == COUPLED_SERIES_RL_HISTORY
            history_plan.coupled_series_rl_branches
        elseif kind == BREQIV_HISTORY
            history_plan.breqiv_injections
        else
            throw(ArgumentError(
                "prepared electromagnetic history kind has no alias owner",
            ))
        end
        _tuple_element_alias(elements, element_index, batch[batch_index]) ||
            throw(ArgumentError(
                "prepared electromagnetic history plan must alias the nodal element",
            ))
    end
    for branch in context.saturated_transformer_nonlinear_slope_branch_batch
        _nodal_element_identity_alias(
            elements.contiguous_type_batches,
            branch,
        ) || throw(ArgumentError(
            "prepared nonlinear slope batch must alias the nodal element",
        ))
    end
    for signal in context.analytic_source_signals
        _nodal_source_signal_alias(
            elements.contiguous_type_batches,
            signal,
        ) || throw(ArgumentError(
            "prepared analytic source list must alias the nodal source signal",
        ))
    end
    control_runtime = context.control_system_runtime
    if control_runtime !== nothing
        for observation in control_runtime.switch_observations
            _nodal_element_identity_alias(
                elements.contiguous_type_batches,
                observation.switch,
            ) ||
                throw(ArgumentError(
                    "prepared control observation must alias the nodal switch",
                ))
        end
        for switch in control_runtime.switch_elements
            _nodal_element_identity_alias(
                elements.contiguous_type_batches,
                switch,
            ) || throw(ArgumentError(
                "prepared control switch runtime must alias the nodal switch",
            ))
        end
    end
    return context
end

function _restore_prepared_dynamic_runtime!(
    runtime::PreparedDynamicDeckRuntime,
    template::PreparedDynamicDeckRuntime,
    restorer::TimestepStateRestorer,
)
    typeof(runtime) === typeof(template) || throw(ArgumentError(
        "prepared runtime and workspace types must match for in-place reset",
    ))
    restore_timestep_state!(runtime, template, restorer)
    return _check_prepared_runtime_aliases(runtime)
end

function EMTStudyWorkspace(prepared::PreparedEMTStudy{R,P}) where {R,P}
    runtime = _check_prepared_runtime_aliases(deepcopy(prepared.runtime_template))
    reduced_output_names = _deck_requested_electrical_output_names(prepared.parsed)
    switch_spec = _deck_control_system_switch_current_spec(prepared.parsed)
    switch_spec === nothing || append!(
        reduced_output_names,
        switch_spec.output_names,
    )
    append!(
        reduced_output_names,
        _deck_control_system_trace_output_names(prepared.parsed),
    )
    reduced_output_indices = Vector{Int}(undef, length(reduced_output_names))
    for index in eachindex(reduced_output_names)
        context_index = findfirst(
            ==(reduced_output_names[index]),
            runtime.context.output_channel_names,
        )
        context_index === nothing && throw(ArgumentError(
            "prepared reduced output channel $(reduced_output_names[index]) is missing from the context",
        ))
        reduced_output_indices[index] = context_index
    end
    source_names = runtime.plan.source_names
    source_signal_plan_indices = Vector{Int}(
        undef,
        length(runtime.context.analytic_source_names),
    )
    for signal_index in eachindex(source_signal_plan_indices)
        source_index = findfirst(
            ==(runtime.context.analytic_source_names[signal_index]),
            source_names,
        )
        source_signal_plan_indices[signal_index] =
            source_index === nothing ? 0 : source_index
    end
    return EMTStudyWorkspace{R,P}(
        runtime,
        prepared.parsed,
        reduced_output_indices,
        source_signal_plan_indices,
        0,
        0,
        true,
        :unselected,
        TimestepStateRestorer(),
    )
end

function reset_emt_study!(
    workspace::EMTStudyWorkspace{R,P},
    prepared::PreparedEMTStudy{R,P},
) where {R,P}
    _restore_prepared_dynamic_runtime!(
        workspace.runtime,
        prepared.runtime_template,
        workspace.reset_restorer,
    )
    workspace.parsed = prepared.parsed
    workspace.reset_count += 1
    workspace.ready = true
    workspace.execution_mode = :unselected
    return workspace
end

function EMTStudyBatch(
    prepared::PreparedEMTStudy;
    backend::AbstractEMTExecutionBackend=EMTCPUBackend(),
    workspace_count::Int=backend isa EMTCPUBackend && backend.threaded ?
        Threads.nthreads() : 1,
)
    workspace_count > 0 ||
        throw(ArgumentError("workspace_count must be positive"))
    workspaces = [EMTStudyWorkspace(prepared) for _ in 1:workspace_count]
    return EMTStudyBatch(workspaces, backend)
end

function emt_candidate_parameter_names(prepared::PreparedEMTStudy)
    return copy(prepared.runtime_template.plan.source_names)
end

function emt_candidate_parameter_names(workspace::EMTStudyWorkspace)
    return copy(workspace.runtime.plan.source_names)
end

function _append_emt_parameter_names!(
    names::Vector{Symbol},
    source_names::AbstractVector{Symbol},
    ::EMTSourceCrestCandidate,
)
    for source_name in source_names
        push!(names, Symbol(source_name, :_crest))
    end
    return names
end

function _append_emt_parameter_names!(
    names::Vector{Symbol},
    source_names::AbstractVector{Symbol},
    ::EMTSourceFrequencyRateParameter,
)
    for source_name in source_names
        push!(names, Symbol(source_name, :_frequency_or_rate))
    end
    return names
end

_append_emt_parameter_tuple_names!(
    names::Vector{Symbol},
    source_names::AbstractVector{Symbol},
    ::Tuple{},
) = names

function _append_emt_parameter_tuple_names!(
    names::Vector{Symbol},
    source_names::AbstractVector{Symbol},
    parameters::Tuple,
)
    _append_emt_parameter_names!(names, source_names, first(parameters))
    return _append_emt_parameter_tuple_names!(
        names,
        source_names,
        Base.tail(parameters),
    )
end

function emt_candidate_parameter_names(
    prepared::PreparedEMTStudy,
    candidate::EMTModelParameterCandidate,
)
    names = Symbol[]
    _append_emt_parameter_tuple_names!(
        names,
        prepared.runtime_template.plan.source_names,
        candidate.parameters,
    )
    return names
end

function _apply_source_crest_parameter!(
    workspace::EMTStudyWorkspace,
    candidate::EMTSourceCrestCandidate,
)
    workspace.ready || throw(ArgumentError(
        "EMT study workspace must be reset before candidate mutation",
    ))
    runtime = workspace.runtime
    source_crests = runtime.plan.source_crest_values
    length(candidate.crest_values) == length(source_crests) || throw(ArgumentError(
        "candidate crest count must match prepared source count",
    ))
    for index in eachindex(source_crests, candidate.crest_values)
        crest = candidate.crest_values[index]
        isfinite(crest) ||
            throw(ArgumentError("source crest candidates must be finite"))
        source_crests[index] = crest
    end
    signals = runtime.context.analytic_source_signals
    signal_plan_indices = workspace.source_signal_plan_indices
    @inbounds for signal_index in eachindex(signals, signal_plan_indices)
        source_index = signal_plan_indices[signal_index]
        source_index == 0 && continue
        signals[signal_index].crest = source_crests[source_index]
    end
    return workspace
end

function apply_emt_parameter!(
    workspace::EMTStudyWorkspace,
    candidate::EMTSourceCrestCandidate,
)
    return _apply_source_crest_parameter!(workspace, candidate)
end

function apply_emt_parameter!(
    workspace::EMTStudyWorkspace,
    parameter::EMTSourceFrequencyRateParameter,
)
    source_rates = workspace.runtime.plan.source_sfreq_values
    values = parameter.frequency_or_rate_values
    length(values) == length(source_rates) || throw(ArgumentError(
        "source frequency-or-rate count must match prepared source count",
    ))
    @inbounds for index in eachindex(source_rates, values)
        rate = values[index]
        isfinite(rate) || throw(ArgumentError(
            "source frequency-or-rate parameters must be finite",
        ))
        source_rates[index] = rate
    end
    signals = workspace.runtime.context.analytic_source_signals
    signal_plan_indices = workspace.source_signal_plan_indices
    @inbounds for signal_index in eachindex(signals, signal_plan_indices)
        source_index = signal_plan_indices[signal_index]
        source_index == 0 && continue
        signals[signal_index].angular_frequency_or_rate = source_rates[source_index]
    end
    return workspace
end

function apply_emt_candidate!(
    workspace::EMTStudyWorkspace,
    parameter::AbstractEMTModelParameter,
)
    workspace.ready || throw(ArgumentError(
        "EMT study workspace must be reset before candidate mutation",
    ))
    return apply_emt_parameter!(workspace, parameter)
end

_apply_emt_parameter_tuple!(workspace::EMTStudyWorkspace, ::Tuple{}) = workspace

function _apply_emt_parameter_tuple!(
    workspace::EMTStudyWorkspace,
    parameters::Tuple,
)
    apply_emt_parameter!(workspace, first(parameters))
    return _apply_emt_parameter_tuple!(workspace, Base.tail(parameters))
end

function apply_emt_candidate!(
    workspace::EMTStudyWorkspace,
    candidate::EMTModelParameterCandidate,
)
    workspace.ready || throw(ArgumentError(
        "EMT study workspace must be reset before candidate mutation",
    ))
    return _apply_emt_parameter_tuple!(workspace, candidate.parameters)
end

function evaluate_emt_candidate!(
    workspace::EMTStudyWorkspace,
    prepared::PreparedEMTStudy,
    candidate::AbstractEMTStudyCandidate,
)
    workspace.ready || reset_emt_study!(workspace, prepared)
    apply_emt_candidate!(workspace, candidate)
    return evaluate_emt_study!(workspace)
end

function _check_reducer_channel(
    channel_index::Int,
    output_values::AbstractMatrix,
)
    1 <= channel_index <= size(output_values, 1) || throw(ArgumentError(
        "output reducer channel index is outside the trace",
    ))
    size(output_values, 2) > 0 ||
        throw(ArgumentError("output reducer requires at least one sample"))
    return nothing
end

function reduce_emt_trace(reducer::EMTOutputRMSReducer, trace)
    output_values = trace.output_pu
    channel = reducer.channel_index
    _check_reducer_channel(channel, output_values)
    squared_sum = 0.0
    @inbounds for sample in axes(output_values, 2)
        squared_sum += abs2(output_values[channel, sample])
    end
    return sqrt(squared_sum / size(output_values, 2))
end

function reduce_emt_trace(reducer::EMTOutputRMSReducer, context::EMTStepContext)
    output_values = context.output_pu
    channel = reducer.channel_index
    _check_reducer_channel(channel, output_values)
    squared_sum = 0.0
    @inbounds for sample in axes(output_values, 2)
        squared_sum += abs2(output_values[channel, sample])
    end
    return sqrt(squared_sum / size(output_values, 2))
end

function reduce_emt_trace(reducer::EMTOutputPeakReducer, trace)
    output_values = trace.output_pu
    channel = reducer.channel_index
    _check_reducer_channel(channel, output_values)
    peak = 0.0
    @inbounds for sample in axes(output_values, 2)
        peak = max(peak, abs(output_values[channel, sample]))
    end
    return peak
end

function reduce_emt_trace(reducer::EMTOutputPeakReducer, context::EMTStepContext)
    output_values = context.output_pu
    channel = reducer.channel_index
    _check_reducer_channel(channel, output_values)
    peak = 0.0
    @inbounds for sample in axes(output_values, 2)
        peak = max(peak, abs(output_values[channel, sample]))
    end
    return peak
end

function _mapped_context_output_channel(
    channel_index::Int,
    reduced_output_indices::AbstractVector{Int},
    output_values::AbstractMatrix,
)
    1 <= channel_index <= length(reduced_output_indices) || throw(ArgumentError(
        "output reducer channel index is outside the prepared public trace",
    ))
    context_channel = reduced_output_indices[channel_index]
    _check_reducer_channel(context_channel, output_values)
    return context_channel
end

function _reduce_emt_context(
    reducer::EMTOutputRMSReducer,
    context::EMTStepContext,
    reduced_output_indices::AbstractVector{Int},
)
    output_values = context.output_pu
    channel = _mapped_context_output_channel(
        reducer.channel_index,
        reduced_output_indices,
        output_values,
    )
    squared_sum = 0.0
    @inbounds for sample in axes(output_values, 2)
        squared_sum += abs2(output_values[channel, sample])
    end
    return sqrt(squared_sum / size(output_values, 2))
end

function _reduce_emt_context(
    reducer::EMTOutputPeakReducer,
    context::EMTStepContext,
    reduced_output_indices::AbstractVector{Int},
)
    output_values = context.output_pu
    channel = _mapped_context_output_channel(
        reducer.channel_index,
        reduced_output_indices,
        output_values,
    )
    peak = 0.0
    @inbounds for sample in axes(output_values, 2)
        peak = max(peak, abs(output_values[channel, sample]))
    end
    return peak
end

function evaluate_emt_reduced!(
    workspace::EMTStudyWorkspace,
    reducer::AbstractEMTTraceReducer,
)
    workspace.ready || throw(ArgumentError(
        "EMT study workspace must be reset before another evaluation",
    ))
    workspace.ready = false
    _run_prepared_dynamic_deck!(
        workspace.runtime;
        collect_run_diagnostics = false,
    )
    workspace.evaluation_count += 1
    return _reduce_emt_context(
        reducer,
        workspace.runtime.context,
        workspace.reduced_output_indices,
    )
end

function _evaluate_emt_candidate_reduction!(
    results::AbstractVector,
    result_index::Int,
    workspace::EMTStudyWorkspace,
    prepared::PreparedEMTStudy,
    candidate::AbstractEMTStudyCandidate,
    reducer::AbstractEMTTraceReducer,
)
    workspace.ready || reset_emt_study!(workspace, prepared)
    apply_emt_candidate!(workspace, candidate)
    results[result_index] = evaluate_emt_reduced!(workspace, reducer)
    return nothing
end

function _prepare_emt_candidate!(
    workspace::EMTStudyWorkspace,
    prepared::PreparedEMTStudy,
    candidate::AbstractEMTStudyCandidate,
)
    workspace.ready || reset_emt_study!(workspace, prepared)
    apply_emt_candidate!(workspace, candidate)
    return workspace
end

function evaluate_emt_batch!(
    results::AbstractVector,
    batch::EMTStudyBatch{W,EMTCPUBackend},
    prepared::PreparedEMTStudy,
    candidates::AbstractVector{C},
    reducer::AbstractEMTTraceReducer,
) where {W,C<:AbstractEMTStudyCandidate}
    length(results) == length(candidates) || throw(ArgumentError(
        "batch result and candidate counts must match",
    ))
    isconcretetype(C) || throw(ArgumentError(
        "EMT batch candidates must have one concrete candidate type",
    ))
    isempty(candidates) && return results
    workspaces = batch.workspaces
    if batch.backend.threaded && Threads.nthreads() > 1 && length(workspaces) > 1
        workspace_count = length(workspaces)
        for wave_start in firstindex(candidates):workspace_count:lastindex(candidates)
            active_workspace_count = min(
                workspace_count,
                lastindex(candidates) - wave_start + 1,
            )
            # Reset and candidate mutation are setup operations. Keep them on
            # the caller thread and put a barrier before numerical execution;
            # this prevents mutable setup from overlapping another workspace's
            # timestep loop while retaining parallel solver work.
            for workspace_index in 1:active_workspace_count
                candidate_index = wave_start + workspace_index - 1
                _prepare_emt_candidate!(
                    workspaces[workspace_index],
                    prepared,
                    candidates[candidate_index],
                )
            end
            Threads.@threads :static for workspace_index in 1:active_workspace_count
                candidate_index = wave_start + workspace_index - 1
                results[candidate_index] = evaluate_emt_reduced!(
                    workspaces[workspace_index],
                    reducer,
                )
            end
        end
    else
        workspace = first(workspaces)
        for candidate_index in eachindex(candidates)
            _evaluate_emt_candidate_reduction!(
                results,
                candidate_index,
                workspace,
                prepared,
                candidates[candidate_index],
                reducer,
            )
        end
    end
    return results
end

function evaluate_emt_study!(workspace::EMTStudyWorkspace)
    workspace.ready || throw(ArgumentError(
        "EMT study workspace must be reset before another evaluation",
    ))
    workspace.execution_mode === :unselected || throw(ArgumentError(
        "EMT study workspace is already owned by $(workspace.execution_mode) execution",
    ))
    workspace.execution_mode = :monolithic
    workspace.ready = false
    boundary_run = _run_prepared_dynamic_deck!(workspace.runtime)
    requested_trace =
        _deck_requested_electrical_trace(
            workspace.parsed, boundary_run.trace;
            timed_resistance_output_index = _prepared_timed_resistance_output_index(workspace.runtime),
        )
    if _deck_uses_dynamic_nonlinear_runtime(workspace.parsed) ||
       (workspace.runtime.step_configs isa DynamicDeckStepConfigProvider &&
        workspace.runtime.step_configs.nonlinear_current_config !== nothing &&
        get(workspace.runtime.step_configs.nonlinear_current_config, :primary_gapless_zinc_oxide, false)) ||
       hasproperty(workspace.runtime.steady_state_initial_sample, :piecewise_inductor_dc_startup)
        requested_trace = _append_deck_nonlinear_outputs(
            requested_trace,
            boundary_run,
        )
    end
    trace = _append_recorded_control_outputs(
        requested_trace, boundary_run.trace, workspace.parsed,
    )
    workspace.evaluation_count += 1
    return trace
end

function run_deck_emt(
    context::EMTStepContext;
    initial_voltage_sample = nothing,
    current_injection_samples = nothing,
)
    _check_study_access(active_solver_backend())
    current_samples = _current_injection_samples_for_context(
        current_injection_samples,
        context.system.node_count,
        context.step_count + 1,
    )
    _apply_due_series_rlc_alterations!(context)
    if initial_voltage_sample !== nothing
        _seed_steady_state_network_state!(
            context,
            initial_voltage_sample;
            stage_imposed_branch_voltage =
                hasproperty(initial_voltage_sample, :stage_node_voltage_history) &&
                initial_voltage_sample.stage_node_voltage_history,
        )
        initial_output_values = _steady_state_initial_output_values(context)
        _apply_steady_state_initial_sample!(
            context,
            initial_voltage_sample,
            initial_output_values,
        )
        context.step_index = 1
        context.t_s = min(context.step_index, context.step_count) * context.dt_s
    end
    while context.step_index <= context.step_count
        if current_samples === nothing
            step!(context)
        else
            step!(context, @view current_samples[:, context.step_index + 1])
        end
    end
    return deck_trace(context)
end
