
"""
    parse_deck_file(path; sample_fixed_statistics=false)

Opt in to reproducible sampling of supported fixed-card STATISTICS closures.
Use the parsed case with `run_deck_emt_ensemble` and an explicit seed. A negative
fixed-card XMAXMX selects the historical SANDNM table supplied to the ensemble.

`historical_marti_real_projection=true` selects cold fixed JMARTI −4 replay
for a marked leading A1 pair with reduction disabled in that mode, real Yc,
and a constant real transform. The replay uses the historical real-slot
recurrence and the standard fixed-card EMT startup.
"""
function parse_deck_file(
    path::AbstractString;
    sample_fixed_statistics::Bool=false,
    include_root::Union{Nothing,AbstractString}=nothing,
    historical_marti_real_projection::Bool=false,
)
    return parse_deck_lines(
        readlines(path);
        source = String(path),
        source_path = abspath(path),
        sample_fixed_statistics,
        include_root,
        historical_marti_real_projection,
    )
end

function parse_deck_lines(
    lines;
    source::AbstractString="deck",
    source_path::Union{Nothing,AbstractString}=nothing,
    sample_fixed_statistics::Bool=false,
    include_root::Union{Nothing,AbstractString}=nothing,
    historical_marti_real_projection::Bool=false,
)
    expanded, origins = _expand_deck_includes(lines, source, source_path, include_root)
    origins = _order_deck_class_cards!(expanded, origins, source)
    _apply_deck_card_activity!(expanded, origins, source)
    result = _parse_deck_records(
        expanded; source, source_path, sample_fixed_statistics, historical_marti_real_projection,
    )
    return _bind_deck_include_diagnostics!(result, origins)
end

const _DECK_CLASS_CARD_TERMINATORS = Dict(
    "BRANCH" => :fixed_card_branch_section_end,
    "SWITCH" => :fixed_card_switch_section_end,
    "SOURCE" => :fixed_card_source_section_end,
    "OUTPUT" => :fixed_card_output_section_end,
    "TACS DATA" => :fixed_card_tacs_section_end,
)

# DATAIN inserts class rows before their named terminators and request rows
# before the case body. Preserve the stream length and physical source locations.
function _order_deck_class_cards!(cards::Vector{String}, origins, source::AbstractString)
    any(card -> startswith(card, "/"), cards) || return origins
    locations = origins === nothing ? ["$source:$row" for row in eachindex(cards)] : origins
    first_row = firstindex(cards)
    aborted = false
    for row in eachindex(cards)
        boundary = _case_sequence_boundary_kind(deck_tokens(cards[row]))
        boundary === nothing && continue
        if !aborted && boundary !== :abort_data_case
            _order_deck_card_classes!(cards, locations, first_row:(row - 1))
        end
        boundary === :run_termination && return locations
        aborted = boundary === :abort_data_case ||
            (aborted && boundary !== :new_data_case)
        first_row = row + 1
    end
    aborted || _order_deck_card_classes!(cards, locations, first_row:lastindex(cards))
    return locations
end

function _order_deck_card_classes!(cards, locations, rows::UnitRange{Int})
    # Collect every block before moving cards so repeated classes retain encounter order.
    headers = Int[]
    first_headers = Dict{String,Int}()
    payloads = Dict{String,Vector{Int}}()
    payload_indices = BitSet()
    anchors = Dict{Symbol,Vector{Int}}()
    current_class = nothing
    for row in rows
        card = cards[row]
        if startswith(card, "/")
            class = fixed_field(card, 2, 13)
            class == "REQUEST" || haskey(_DECK_CLASS_CARD_TERMINATORS, class) ||
                throw(ArgumentError(
                    "$(locations[row]): unsupported DATAIN card class $(strip(card))",
                ))
            current_class = class
            push!(headers, row)
            get!(first_headers, class, row)
            get!(payloads, class, Int[])
        elseif startswith(card, "BLANK ")
            current_class = nothing
            marker = fixed_card_section_marker(deck_tokens(card))
            for (class, kind) in _DECK_CLASS_CARD_TERMINATORS
                if marker !== nothing && marker.kind == kind && occursin(class, card) &&
                   (class == "TACS DATA" || !occursin("TACS", card))
                    push!(get!(anchors, kind, Int[]), row)
                end
            end
        elseif current_class !== nothing
            push!(payloads[current_class], row)
            push!(payload_indices, row)
        end
    end
    isempty(headers) && return nothing
    current_class === nothing || throw(ArgumentError(
        "$(locations[last(headers)]): /$current_class block must end before the case boundary",
    ))
    insertions = Dict{Int,Vector{Int}}(first(rows) => get(payloads, "REQUEST", Int[]))
    for (class, marker) in _DECK_CLASS_CARD_TERMINATORS
        haskey(payloads, class) || continue
        class_anchors = get(anchors, marker, Int[])
        length(class_anchors) == 1 || throw(ArgumentError(
            "$(locations[first_headers[class]]): /$class requires one named blank terminator",
        ))
        append!(get!(insertions, only(class_anchors), Int[]), payloads[class])
    end
    for row in headers
        cards[row] = ""
    end
    order = Int[]
    sizehint!(order, length(rows))
    for row in rows
        haskey(insertions, row) && append!(order, insertions[row])
        row ∈ payload_indices || push!(order, row)
    end
    cards[rows] = cards[order]
    locations[rows] = locations[order]
    return nothing
end

function _apply_deck_card_activity!(cards::Vector{String}, origins, source::AbstractString)
    # DATAIN expands include files before CIMAGE applies these directives.
    disabled_at = nothing
    location(row) = origins === nothing ? "$source:$row" : origins[row]
    for row in eachindex(cards)
        card = cards[row]
        if occursin(r"^\s*\$DISABLE\s*$"i, card)
            disabled_at = something(disabled_at, row)
            cards[row] = ""
        elseif occursin(r"^\s*\$ENABLE\s*$"i, card)
            disabled_at = nothing
            cards[row] = ""
        elseif disabled_at !== nothing
            _case_sequence_boundary_kind(deck_tokens(card)) === nothing || throw(ArgumentError(
                "$(location(row)): data case boundary inside a disabled block opened at $(location(disabled_at))",
            ))
            cards[row] = ""
        end
    end
    disabled_at === nothing || throw(ArgumentError(
        "$(location(disabled_at)): disabled deck block is missing \$ENABLE",
    ))
    return cards
end

const _FIXED_LMFS_TOPOLOGY_CARDS = (
    "NO. OF PHASES:", "SENDING END NODES:", "RECEIVING END NODES:",
)

function _record_fixed_lmfs_topology_card!(result, line, line_no, card, phase_count)
    integers = Int[]
    names = String[]
    if card == 1
        field = strip(fixed_field(line, 16, 80))
        count = tryparse(Int, field)
        if length(field) != 1 || count === nothing || !(1 <= count <= 9)
            add_issue!(result.validation, invalid_value(
                "line $line_no", "expected one LINE MODEL FREQ SCAN phase-count digit from 1 to 9",
            ))
            return 0
        end
        phase_count = count
        push!(integers, count)
    elseif phase_count > 0
        first_col = card == 2 ? 19 : 21
        for phase in 1:phase_count
            col = first_col + 6 * (phase - 1)
            push!(names, strip(fixed_field(line, col, col + 5)))
        end
        if any(isempty, names) || !isempty(strip(fixed_field(
            line, first_col + 6 * phase_count, 80,
        )))
            add_issue!(result.validation, invalid_value(
                "line $line_no",
                "expected exactly $phase_count nonblank six-column LINE MODEL FREQ SCAN node names",
            ))
            return phase_count
        end
    else
        return phase_count
    end
    kind = (:line_model_scan_phase_count, :line_model_scan_sending_nodes,
            :line_model_scan_receiving_nodes)[card]
    push!(result.study_option_request_rows, DeckStudyOptionRequestRow(
        line_no, kind, Float64[], integers, names, line,
    ))
    record_card!(result, :fixed_field)
    record_card!(result, kind)
    return phase_count
end

function _parse_deck_records(
    lines;
    source::AbstractString,
    source_path::Union{Nothing,AbstractString}=nothing,
    sample_fixed_statistics::Bool=false,
    historical_marti_real_projection::Bool=false,
)
    backing_path = source_path === nothing ? nothing : abspath(source_path)
    result = DeckParseResult(String(source), backing_path,
                             Any[], Int[], Dict{Symbol,Int}(), Symbol[],
                             DeckBergeronLineRow[],
                             DeckCoupledLineRow[],
                             DeckLineModalTransformRow[],
                             DeckCoupledPhasePiSectionRow[],
                             DeckCascadedPiRequestRow[],
                             DeckSampledFrequencyLineRow[],
                             DeckSemlyenLineGroupRow[],
                             DeckRationalLineGroupRow[],
                             DeckGeneratorEquivalentRow[],
                             DeckLineConstantsConductorCard[],
                             DeckLineConstantsFrequencyCard[],
                             DeckCableConstantsCase[],
                             DeckPowerFrequencyRequestRow[],
                             DeckUniversalMachineDimensionRequestRow[],
                             DeckUniversalMachineSectionRow[],
                             DeckUniversalMachineDefinitionRow[],
                             DeckUniversalMachineCoilRow[],
                             DeckUniversalMachineTerminalRow[],
                             DeckUniversalMachineGeneratedBranchRow[],
                             DeckUniversalMachineSpeedCapacitorRow[],
                             DeckUniversalMachineNodeSummaryRow[],
                             DeckUniversalMachineOutputSummaryRow[],
                             DeckSynchronousMachineTerminalVoltageRow[],
                             DeckSynchronousMachineToleranceRow[],
                             DeckSynchronousMachineParameterFittingRow[],
                             DeckSynchronousMachineModelParameterRow[],
                             DeckSynchronousMachineMassRow[],
                             DeckSynchronousMachineOutputRequestRow[],
                             DeckSynchronousMachineControlInterfaceRow[],
                             DeckSynchronousMachineOutputSummaryRow[],
                             DeckTACSDimensionRequestRow[],
                             DeckOutputWidthRequestRow[],
                             DeckPeakVoltageMonitorRequestRow[],
                             DeckDiagnosticPrintRequestRow[],
                             DeckTACSWarningLimitRequestRow[],
                             DeckPlotFileRequestRow[],
                             DeckSwitchLogicRequestRow[],
                             DeckSimulationControlRequestRow[],
                             DeckPrintoutFrequencyChangeRow[],
                             DeckStudyOptionRequestRow[],
                             DeckFixedSourceConstraintRow[],
                             DeckFixedSourceControlRow[],
                             DeckTimeHorizonControlRow[],
                             DeckOutputScheduleControlRow[],
                             DeckCaseBoundaryRow[],
                             DeckControlSystemFunctionRow[],
                             DeckControlSystemExpressionRow[],
                             DeckControlSystemSourceRow[],
                             DeckControlSystemDeviceRow[],
                             DeckControlSystemOutputRequestRow[],
                             DeckControlSystemSwitchRow[],
                             DeckNodeInitialConditionRow[],
                             DeckOVER2BranchRow[],
                             DeckZincOxideNonlinearRow[],
                             DeckZincOxideInitializationRow[],
                             DeckZincOxideBreakpointRow[],
                             DeckNonlinearResistanceRow[],
                             DeckNonlinearResistanceInitializationRow[],
                             DeckNonlinearResistancePointRow[],
                             DeckTriggeredTimedResistanceRow[],
                             DeckTriggeredTimedResistancePointRow[],
                             DeckSwitchingNonlinearResistorRow[],
                             DeckSwitchingNonlinearResistorPointRow[],
                             DeckPiecewiseNonlinearInductorRow[],
                             DeckPiecewiseNonlinearInductorPointRow[],
                             DeckHystereticInductorRow[],
                             DeckHystereticInductorPointRow[],
                             DeckArresterNonlinearRow[],
                             DeckArresterConstantRow[],
                             DeckOVER5ASourceRow[],
                             DeckOVER5SwitchRow[],
                             DeckOVER15OutputRequestRow[],
                             DeckOVER16OutputChannel[],
                             DeckOVER16BranchVoltageOutput[],
                             DeckOVER16BranchCurrentOutput[],
                             DeckOVER16BranchPowerOutput[],
                             DeckOVER16SourceCardRow[],
                             DeckOVER16SourceInterpolationRow[],
                             DeckOVER16SourceTACSOverrideRow[],
                             DeckOVER16SourceAnalyticRow[],
                             DeckControlCard[],
                             Dict{Symbol,Int}(),
                             Dict{Symbol,Vector{String}}(),
                             validation_result(source=String(source)))
    active_section = nothing
    fixed_miscellaneous_control_count = 0
    fixed_saturated_transformer_intake_active = false
    transformer_unit_override_seen = false
    pending_tacs_dimension_request = nothing
    pending_printout_frequency_change_request = nothing
    pending_zinc_oxide_table = nothing
    pending_nonlinear_resistance_table = nothing
    pending_triggered_timed_resistance_table = nothing
    pending_switching_nonlinear_resistor_table = nothing
    pending_piecewise_nonlinear_inductor_table = nothing
    pending_hysteretic_inductor_table = nothing
    hysteretic_unit_override_seen = false
    pending_arrester_constants = nothing
    pending_universal_machine_data = nothing
    pending_synchronous_machine_data = nothing
    pending_cable_constants = nothing
    pending_generator_equivalent = nothing
    pending_dc_simulator_source = nothing
    pending_cascaded_pi = nothing
    pending_sampled_frequency_line = nothing
    pending_semlyen_line = nothing
    pending_semlyen_setup = nothing
    semlyen_case_group_start = 1
    pending_rational_frequency_line = nothing
    semlyen_transform_imaginary_parts = true
    branch_unit_frequencies = nothing
    distributed_non_rlc_unit_lines = Set{Int}()
    preceding_steady_state_branch_inputs = 0
    machine_branch_units = nothing
    manual_dc_machine_definition_count = 0
    fixed_branch_vintage_mode = 0
    fixed_card_kc_lee_transform_active = false
    fixed_source_load_flow_requested = false
    abort_data_case_line = nothing
    statistics_output_cards = String[]
    statistics_output_line = 0
    sampled_section_end_pending = false
    scalar_model_cards = String[]
    scalar_model_line = 0
    lmfs_next_card = 1
    lmfs_phase_count = 0
    lmfs_header_line = 0
    for (line_no, line) in deck_logical_records!(result, lines)
        tokens = deck_tokens(line)
        if pending_semlyen_setup !== nothing
            pending_semlyen_setup = parse_semlyen_setup_continuation!(
                result, pending_semlyen_setup, lines[line_no], line_no,
            )
            continue
        elseif deck_phrase_match(tokens, ("semlyen", "setup"))
            record_card!(result, :semlyen_setup)
            pending_semlyen_setup = (line_no = line_no, raw = String(lines[line_no]), nodes = String[])
            continue
        end
        if scalar_model_line != 0
            if uppercase(strip(line)) == "ENDTACS"
                parse_scalar_control_model!(result, scalar_model_cards, scalar_model_line)
                empty!(scalar_model_cards)
                scalar_model_line = 0
                continue
            elseif begin_new_data_case_card(tokens)
                add_issue!(result.validation, missing_data(
                    "line $scalar_model_line", "expected ENDTACS before the next case",
                ))
                empty!(scalar_model_cards)
                scalar_model_line = 0
            else
                push!(scalar_model_cards, line)
                continue
            end
        elseif active_section == :blank_branch && uppercase(strip(line)) == "COPY"
            scalar_model_line = line_no
            continue
        end
        if !isempty(statistics_output_cards) && begin_new_data_case_card(tokens)
            add_issue!(result.validation, missing_data(
                "line $statistics_output_line", "expected a final STATISTICS output continuation card",
            ))
            empty!(statistics_output_cards)
        end
        if !isempty(tokens) && uppercase(tokens[1]) == "\$UNITS"
            branch_unit_frequencies = parse_fixed_branch_unit_request!(
                result, active_section, line, line_no,
            )
            continue
        end
        if active_section === nothing &&
           uppercase(fixed_field(fixed_image(line), 1, 32)) == "USER SUPPLIED SWITCH TIMES"
            unit = fixed_int_or_default!(result, fixed_image(line), line_no, 33, 40,
                "supplied switch-time unit", 24)
            if unit !== nothing
                if unit < 0
                    add_issue!(result.validation, invalid_value(
                        "line $line_no", "supplied switch-time unit must be nonnegative",
                    ))
                else
                    record_control_card!(
                        result, :fixed_supplied_switch_times, [string(iszero(unit) ? 24 : unit)], line_no,
                    )
                end
            end
            continue
        end
        if !isempty(result.control_system_switch_rows)
            delayed_arc_row = last(result.control_system_switch_rows)
            if delayed_arc_row.switching_delay_or_model !== missing &&
               delayed_arc_row.switching_delay_or_model == 7777.0 &&
               delayed_arc_row.delayed_arc === nothing &&
               line_no > delayed_arc_row.line_no
                parse_delayed_arc_switch_continuation!(
                    result,
                    length(result.control_system_switch_rows),
                    line,
                    line_no,
                )
                continue
            end
        end
        if pending_rational_frequency_line !== nothing
            pending_rational_frequency_line = parse_rational_frequency_line_card!(
                result,
                pending_rational_frequency_line,
                line,
                line_no,
            )
            continue
        elseif pending_semlyen_line !== nothing
            pending_semlyen_line = parse_semlyen_line_card!(
                result,
                pending_semlyen_line,
                line,
                line_no,
            )
            continue
        elseif pending_sampled_frequency_line !== nothing
            if pending_sampled_frequency_line.configuration === nothing
                pending_sampled_frequency_line =
                    parse_sampled_frequency_line_configuration!(
                        result,
                        pending_sampled_frequency_line,
                        line,
                        line_no,
                    )
            else
                pending_sampled_frequency_line =
                    parse_sampled_frequency_line_points!(
                        result,
                        pending_sampled_frequency_line,
                        line,
                        line_no,
                    )
            end
            continue
        elseif pending_cascaded_pi !== nothing &&
               pending_cascaded_pi.configuration === nothing &&
               coupled_phase_pi_numeric_continuation_row(fixed_image(line))
            append_coupled_phase_pi_continuation_row!(
                result,
                fixed_image(line),
                line_no,
                length(result.validation.issues),
            )
            continue
        elseif pending_cascaded_pi !== nothing &&
           pending_cascaded_pi.configuration === nothing &&
           pending_cascaded_pi.phase_count > 0 &&
           cascaded_pi_source_section_complete(result, pending_cascaded_pi)
            pending_cascaded_pi = parse_cascaded_pi_configuration!(
                result,
                pending_cascaded_pi,
                line,
                line_no,
            )
            continue
        elseif pending_cascaded_pi !== nothing &&
               pending_cascaded_pi.configuration !== nothing
            pending_cascaded_pi = parse_cascaded_pi_detail!(
                result,
                pending_cascaded_pi,
                line,
                line_no,
            )
            continue
        end
        semlyen_marker = semlyen_transform_imaginary_parts_marker(tokens)
        if semlyen_marker !== nothing
            semlyen_transform_imaginary_parts = semlyen_marker
            record_card!(
                result,
                semlyen_marker ?
                    :semlyen_complex_modal_transform_enabled :
                    :semlyen_real_modal_transform_enabled,
            )
            continue
        end
        if abort_data_case_line !== nothing && !begin_new_data_case_card(tokens)
            record_case_boundary!(result, :aborted_case_discarded_card, tokens, line_no)
            continue
        elseif abort_data_case_line !== nothing
            abort_data_case_line = nothing
        end
        if pending_generator_equivalent !== nothing
            finished = parse_generator_equivalent_card!(
                result,
                pending_generator_equivalent,
                line,
                line_no,
            )
            finished && (pending_generator_equivalent = nothing)
            continue
        end
        if pending_dc_simulator_source !== nothing
            parse_dc_simulator_secondary_card!(
                result,
                pending_dc_simulator_source,
                line,
                line_no,
            )
            pending_dc_simulator_source = nothing
            continue
        end
        if pending_tacs_dimension_request !== nothing
            parse_tacs_dimension_request_payload!(
                result,
                pending_tacs_dimension_request.allocation_kind,
                pending_tacs_dimension_request.line_no,
                pending_tacs_dimension_request.request_text,
                tokens,
                line_no,
            )
            pending_tacs_dimension_request = nothing
            continue
        end
        if pending_printout_frequency_change_request !== nothing
            parse_printout_frequency_change_payload!(
                result,
                pending_printout_frequency_change_request.line_no,
                pending_printout_frequency_change_request.request_text,
                tokens,
                line_no,
            )
            pending_printout_frequency_change_request = nothing
            continue
        end
        if pending_zinc_oxide_table !== nothing
            if zinc_oxide_table_sentinel(line)
                if !pending_zinc_oxide_table.initialization_read
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected zinc-oxide initialization row before table sentinel",
                        ),
                    )
                elseif pending_zinc_oxide_table.breakpoint_count == 0
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected at least one zinc-oxide breakpoint row before table sentinel",
                        ),
                    )
                else
                    record_card!(result, :fixed_field)
                    record_card!(result, :zinc_oxide_table_end)
                end
                pending_zinc_oxide_table = nothing
                continue
            end
            marker_before_table = fixed_card_section_marker(tokens)
            named_marker_before_table = fixed_card_named_section_marker(tokens)
            begins_new_card =
                !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            if marker_before_table !== nothing || named_marker_before_table !== nothing ||
               begins_new_card
                add_issue!(
                    result.validation,
                    missing_data(
                        "line $line_no",
                        "expected zinc-oxide table sentinel 9999. before the next deck section",
                    ),
                )
                pending_zinc_oxide_table = nothing
            elseif !pending_zinc_oxide_table.initialization_read
                parse_zinc_oxide_initialization_row!(
                    result,
                    line,
                    line_no,
                    pending_zinc_oxide_table.row_index,
                )
                pending_zinc_oxide_table = (
                    row_index = pending_zinc_oxide_table.row_index,
                    initialization_read = true,
                    breakpoint_count = pending_zinc_oxide_table.breakpoint_count,
                )
                continue
            else
                issues_before = length(result.validation.issues)
                parse_zinc_oxide_breakpoint_row!(
                    result,
                    line,
                    line_no,
                    pending_zinc_oxide_table.row_index,
                    pending_zinc_oxide_table.breakpoint_count + 1,
                )
                breakpoint_count =
                    length(result.validation.issues) == issues_before ?
                    pending_zinc_oxide_table.breakpoint_count + 1 :
                    pending_zinc_oxide_table.breakpoint_count
                pending_zinc_oxide_table = (
                    row_index = pending_zinc_oxide_table.row_index,
                    initialization_read = pending_zinc_oxide_table.initialization_read,
                    breakpoint_count = breakpoint_count,
                )
                continue
            end
        end
        if pending_piecewise_nonlinear_inductor_table !== nothing
            if nonlinear_resistance_table_sentinel(line)
                if pending_piecewise_nonlinear_inductor_table.point_count < 2
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected at least two nonlinear-inductor current/flux points before table sentinel",
                        ),
                    )
                else
                    record_card!(result, :fixed_field)
                    record_card!(result, :piecewise_nonlinear_inductor_table_end)
                end
                pending_piecewise_nonlinear_inductor_table = nothing
                continue
            end
            marker_before_table = fixed_card_section_marker(tokens)
            named_marker_before_table = fixed_card_named_section_marker(tokens)
            begins_new_card =
                !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            if marker_before_table !== nothing || named_marker_before_table !== nothing ||
               begins_new_card
                add_issue!(
                    result.validation,
                    missing_data(
                        "line $line_no",
                        "expected nonlinear-inductor table sentinel 9999. before the next deck section",
                    ),
                )
                pending_piecewise_nonlinear_inductor_table = nothing
            else
                issues_before = length(result.validation.issues)
                parse_piecewise_nonlinear_inductor_point_row!(
                    result,
                    line,
                    line_no,
                    pending_piecewise_nonlinear_inductor_table.row_index,
                    pending_piecewise_nonlinear_inductor_table.point_count + 1,
                )
                point_count =
                    length(result.validation.issues) == issues_before ?
                    pending_piecewise_nonlinear_inductor_table.point_count + 1 :
                    pending_piecewise_nonlinear_inductor_table.point_count
                pending_piecewise_nonlinear_inductor_table = (
                    row_index = pending_piecewise_nonlinear_inductor_table.row_index,
                    point_count = point_count,
                )
                continue
            end
        end
        if pending_hysteretic_inductor_table !== nothing
            if nonlinear_resistance_table_sentinel(line)
                if pending_hysteretic_inductor_table.point_count < 3
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected at least three type-96 current/flux points before table sentinel",
                        ),
                    )
                else
                    record_card!(result, :fixed_field)
                    record_card!(result, :hysteretic_inductor_table_end)
                end
                pending_hysteretic_inductor_table = nothing
                continue
            end
            marker_before_table = fixed_card_section_marker(tokens)
            named_marker_before_table = fixed_card_named_section_marker(tokens)
            begins_new_card =
                !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            if marker_before_table !== nothing || named_marker_before_table !== nothing ||
               begins_new_card
                add_issue!(
                    result.validation,
                    missing_data(
                        "line $line_no",
                        "expected type-96 table sentinel 9999. before the next deck section",
                    ),
                )
                pending_hysteretic_inductor_table = nothing
            else
                issues_before = length(result.validation.issues)
                parse_hysteretic_inductor_point_row!(
                    result,
                    line,
                    line_no,
                    pending_hysteretic_inductor_table.row_index,
                    pending_hysteretic_inductor_table.point_count + 1,
                )
                point_count =
                    length(result.validation.issues) == issues_before ?
                    pending_hysteretic_inductor_table.point_count + 1 :
                    pending_hysteretic_inductor_table.point_count
                pending_hysteretic_inductor_table = (
                    row_index = pending_hysteretic_inductor_table.row_index,
                    point_count = point_count,
                )
                continue
            end
        end
        if pending_nonlinear_resistance_table !== nothing
            if nonlinear_resistance_table_sentinel(line)
                if !pending_nonlinear_resistance_table.initialization_read
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected nonlinear resistance initialization row before table sentinel",
                        ),
                    )
                elseif pending_nonlinear_resistance_table.point_count < 2
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected at least two nonlinear resistance points before table sentinel",
                        ),
                    )
                else
                    record_card!(result, :fixed_field)
                    record_card!(result, :nonlinear_resistance_table_end)
                end
                pending_nonlinear_resistance_table = nothing
                continue
            end
            marker_before_table = fixed_card_section_marker(tokens)
            named_marker_before_table = fixed_card_named_section_marker(tokens)
            begins_new_card =
                !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            if marker_before_table !== nothing || named_marker_before_table !== nothing ||
               begins_new_card
                add_issue!(
                    result.validation,
                    missing_data(
                        "line $line_no",
                        "expected nonlinear resistance table sentinel 9999. before the next deck section",
                    ),
                )
                pending_nonlinear_resistance_table = nothing
            elseif !pending_nonlinear_resistance_table.initialization_read
                parse_nonlinear_resistance_initialization_row!(
                    result,
                    line,
                    line_no,
                    pending_nonlinear_resistance_table.row_index,
                )
                pending_nonlinear_resistance_table = (
                    row_index = pending_nonlinear_resistance_table.row_index,
                    initialization_read = true,
                    point_count = pending_nonlinear_resistance_table.point_count,
                )
                continue
            else
                issues_before = length(result.validation.issues)
                parse_nonlinear_resistance_point_row!(
                    result,
                    line,
                    line_no,
                    pending_nonlinear_resistance_table.row_index,
                    pending_nonlinear_resistance_table.point_count + 1,
                )
                point_count =
                    length(result.validation.issues) == issues_before ?
                    pending_nonlinear_resistance_table.point_count + 1 :
                    pending_nonlinear_resistance_table.point_count
                pending_nonlinear_resistance_table = (
                    row_index = pending_nonlinear_resistance_table.row_index,
                    initialization_read = pending_nonlinear_resistance_table.initialization_read,
                    point_count = point_count,
                )
                continue
            end
        end
        # A vintage directive changes later card decoding without ending the Type 97 table.
        if pending_triggered_timed_resistance_table !== nothing &&
           !(active_section == :blank_branch && fixed_card_branch_vintage_mode(tokens) !== nothing)
            if triggered_timed_resistance_table_sentinel(line)
                if pending_triggered_timed_resistance_table.point_count < 1
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected at least one timed-resistance schedule point before table sentinel",
                        ),
                    )
                else
                    record_card!(result, :fixed_field)
                    record_card!(result, :triggered_timed_resistance_table_end)
                end
                pending_triggered_timed_resistance_table = nothing
                continue
            end
            marker_before_table = fixed_card_section_marker(tokens)
            named_marker_before_table = fixed_card_named_section_marker(tokens)
            begins_new_card =
                !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            if marker_before_table !== nothing || named_marker_before_table !== nothing ||
               begins_new_card
                add_issue!(
                    result.validation,
                    missing_data(
                        "line $line_no",
                        "expected timed-resistance table sentinel 9999. before the next deck section",
                    ),
                )
                pending_triggered_timed_resistance_table = nothing
            else
                issues_before = length(result.validation.issues)
                parse_triggered_timed_resistance_point_row!(
                    result,
                    line,
                    line_no,
                    pending_triggered_timed_resistance_table.row_index,
                    pending_triggered_timed_resistance_table.point_count + 1,
                )
                point_count =
                    length(result.validation.issues) == issues_before ?
                    pending_triggered_timed_resistance_table.point_count + 1 :
                    pending_triggered_timed_resistance_table.point_count
                pending_triggered_timed_resistance_table = (
                    row_index = pending_triggered_timed_resistance_table.row_index,
                    point_count = point_count,
                )
                continue
            end
        end
        if pending_switching_nonlinear_resistor_table !== nothing
            sentinel = switching_nonlinear_resistor_table_sentinel(line)
            if sentinel !== nothing
                if pending_switching_nonlinear_resistor_table.point_count < 1
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $line_no",
                            "expected at least one switching nonlinear resistor V-I point before table sentinel",
                        ),
                    )
                else
                    finish_switching_nonlinear_resistor_table!(
                        result,
                        pending_switching_nonlinear_resistor_table.row_index,
                        sentinel.single_flash,
                    )
                    record_card!(result, :fixed_field)
                    record_card!(result, :switching_nonlinear_resistor_table_end)
                end
                pending_switching_nonlinear_resistor_table = nothing
                continue
            end
            marker_before_table = fixed_card_section_marker(tokens)
            named_marker_before_table = fixed_card_named_section_marker(tokens)
            begins_new_card =
                !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            if marker_before_table !== nothing || named_marker_before_table !== nothing ||
               begins_new_card
                add_issue!(
                    result.validation,
                    missing_data(
                        "line $line_no",
                        "expected switching nonlinear resistor table sentinel 9999. before the next deck section",
                    ),
                )
                pending_switching_nonlinear_resistor_table = nothing
            else
                issues_before = length(result.validation.issues)
                parse_switching_nonlinear_resistor_point_row!(
                    result,
                    line,
                    line_no,
                    pending_switching_nonlinear_resistor_table.row_index,
                    pending_switching_nonlinear_resistor_table.point_count + 1,
                )
                point_count =
                    length(result.validation.issues) == issues_before ?
                    pending_switching_nonlinear_resistor_table.point_count + 1 :
                    pending_switching_nonlinear_resistor_table.point_count
                pending_switching_nonlinear_resistor_table = (
                    row_index = pending_switching_nonlinear_resistor_table.row_index,
                    point_count = point_count,
                )
                continue
            end
        end
        if pending_synchronous_machine_data !== nothing
            finished = parse_synchronous_machine_data_card!(
                result,
                pending_synchronous_machine_data,
                line,
                tokens,
                line_no,
            )
            if finished
                pending_synchronous_machine_data = nothing
                active_section = :blank_source
            end
            continue
        elseif active_section == :blank_source &&
               synchronous_machine_terminal_voltage_card(line)
            pending_synchronous_machine_data = SynchronousMachineDataParseState(
                length(result.synchronous_machine_output_summary_rows) + 1,
            )
            parse_synchronous_machine_data_card!(
                result,
                pending_synchronous_machine_data,
                line,
                tokens,
                line_no,
            )
            active_section = :blank_source
            continue
        end
        if pending_cable_constants !== nothing
            finished = parse_cable_constants_card!(
                result,
                pending_cable_constants,
                line,
                tokens,
                line_no,
            )
            if finished
                pending_cable_constants = nothing
                active_section = nothing
            end
            continue
        end
        if active_section == :blank_source &&
           dc_simulator_primary_card_candidate(line)
            pending_dc_simulator_source =
                parse_dc_simulator_primary_card(result, line, line_no)
            continue
        end
        output_end_sentinels_before = get(result.card_counts, :bpa_fixed_output_end_sentinel, 0)
        section_marker = fixed_card_short_section_marker(active_section, tokens)
        if length(tokens) == 1 && normalized_deck_token(tokens[1]) == "blank" &&
           length(result.sampled_frequency_line_rows) == 1 &&
           length(result.coupled_line_rows) == 1
            section_marker = sampled_fixed_card_section_end(active_section)
            if section_marker !== nothing
                sampled_section_end_pending = true
            end
        end
        if section_marker === nothing
            section_marker = fixed_card_section_marker(tokens)
        end
        if section_marker !== nothing
            if !isempty(statistics_output_cards)
                add_issue!(result.validation, missing_data(
                    "line $statistics_output_line", "expected a final STATISTICS output continuation card",
                ))
                empty!(statistics_output_cards)
            end
            # OVER8 forms steady-state equivalents after source intake, before output cards.
            if section_marker.kind == :fixed_card_source_section_end &&
               steady_state_generated_branch_input_count(result) >
                   preceding_steady_state_branch_inputs + manual_dc_machine_definition_count
                active_units = fixed_branch_unit_override(result, branch_unit_frequencies)
                # Type 96 uses either declared SI flux/current or the SI
                # point selected by OVER2. OVER8 encodes and decodes the
                # generated reactance in its own branch basis.
                hysteretic_units_supported =
                    length(result.hysteretic_inductor_rows) == 1 &&
                    steady_state_generated_branch_input_count(result) == 1 &&
                    _hysteretic_inductor_has_si_startup(only(result.hysteretic_inductor_rows))
                if hysteretic_unit_override_seen && !hysteretic_units_supported
                    add_issue!(result.validation, unknown_field(
                        "line $line_no",
                        "\$UNITS with Type 96 requires one independent nonlinear owner",
                    ))
                elseif machine_branch_units !== nothing &&
                   machine_branch_units.override != active_units
                    add_issue!(result.validation, invalid_value(
                        "line $line_no",
                        "$(machine_branch_units.machine) requires the same \$UNITS basis at machine and steady-state branch insertion",
                    ))
                elseif active_units !== nothing && !hysteretic_units_supported &&
                       (machine_branch_units === nothing ||
                        machine_branch_units.generated_count != steady_state_generated_branch_input_count(result))
                    add_issue!(result.validation, unknown_field(
                        "line $line_no",
                        "\$UNITS is unsupported at steady-state machine or nonlinear branch insertion",
                    ))
                end
                machine_branch_units = nothing
            end
            if section_marker.kind == :fixed_card_plot_section_end
                sampled_section_end_pending = false
            end
            if section_marker.kind == :fixed_card_case_terminator
                record_case_boundary!(result, :run_termination, tokens, line_no)
            end
            record_control_card!(result, section_marker.kind, tokens, line_no)
            if active_section == :control_system_hybrid &&
               section_marker.kind == :fixed_card_tacs_section_end
                if control_system_function_coefficients_pending(result)
                    row = last(result.control_system_function_rows)
                    record_control_system_card_blocker!(
                        result,
                        :control_system_function_coefficients_incomplete,
                    )
                    add_issue!(
                        result.validation,
                        missing_data(
                            "line $(row.line_no)",
                            "order-$(row.order) control-system function $(row.name) " *
                            "requires numerator and denominator coefficient cards",
                        ),
                    )
                end
                record_card!(result, :control_system_card_input)
                record_card!(result, :control_system_section_end)
            end
            active_section =
                section_marker.kind == :fixed_card_source_section_end &&
                fixed_source_load_flow_requested ?
                :fixed_source_load_flow : section_marker.next_section
            if section_marker.kind == :fixed_card_plot_section_end &&
               (deck_output_schedule_options(result).energization_count < 0 ||
                haskey(result.card_counts, :fixed_statistics_sampling))
                active_section = :blank_statistics
            end
            fixed_saturated_transformer_intake_active = false
            fixed_branch_vintage_mode = 0
            fixed_card_kc_lee_transform_active = false
            continue
        end
        if active_section == :blank_statistics && begin_new_data_case_card(tokens)
            active_section = nothing
        elseif active_section == :blank_statistics
            isempty(statistics_output_cards) && (statistics_output_line = line_no)
            image = fixed_image(line)
            push!(statistics_output_cards, image)
            continued = image[75:80] == " CONT."
            # OVER29 owns 264 name slots. Continued cards consume ten.
            if continued && 10 * length(statistics_output_cards) + 11 > 264
                add_issue!(result.validation, invalid_value(
                    "line $statistics_output_line", "STATISTICS output exceeds the fixed field capacity",
                ))
                empty!(statistics_output_cards)
            elseif !continued
                parse_fixed_statistics_output_request!(result, statistics_output_cards, statistics_output_line)
                empty!(statistics_output_cards)
            end
            continue
        end
        if active_section == :fixed_source_load_flow
            if parse_fixed_source_load_flow_card!(result, line, line_no)
                active_section = :blank_initial_condition_or_output
                fixed_source_load_flow_requested = false
            end
            continue
        end
        named_section_marker = fixed_card_named_section_marker(tokens)
        if named_section_marker !== nothing
            record_control_card!(result, named_section_marker.kind, tokens, line_no)
            if named_section_marker.kind == :control_system_hybrid_section
                record_card!(result, :control_system_card_input)
                record_card!(result, :control_system_section_start)
            elseif named_section_marker.kind == :cable_constants_section
                pending_cable_constants = CableConstantsParseState(line_no)
                record_card!(result, :cable_constants_section_start)
            end
            active_section = named_section_marker.next_section
            fixed_saturated_transformer_intake_active = false
            fixed_branch_vintage_mode = 0
            fixed_card_kc_lee_transform_active = false
            continue
        end
        branch_unit_override = fixed_branch_unit_override(result, branch_unit_frequencies)
        transformer_header = active_section == :blank_branch &&
            fixed_card_saturated_transformer_header_card(tokens)
        transformer_units_card = transformer_header ||
            (fixed_saturated_transformer_intake_active &&
             _fixed_transformer_units_data_card(line, tokens))
        transformer_unit_override_seen |=
            active_section == :blank_branch && transformer_units_card && branch_unit_override !== nothing
        hysteretic_inductor_si_header = active_section == :blank_branch &&
            branch_unit_override !== nothing && fixed_branch_vintage_mode == 1 &&
            fixed_int_value(fixed_image(line), 1, 2) == 96
        if active_section == :blank_branch && branch_unit_override !== nothing &&
           !transformer_units_card &&
           !hysteretic_inductor_si_header &&
           fixed_card_branch_vintage_mode(tokens) === nothing &&
           !study_option_request_card(tokens)
            previous_rows = length(result.over2_branch_rows)
            previous_coupled_rows = length(result.coupled_line_rows)
            previous_phase_pi_rows = length(result.coupled_phase_pi_section_rows)
            continuation = coupled_lumped_numeric_continuation_row(result, fixed_image(line))
            accepted = parse_bpa_fixed_branch_card!(
                result, line, line_no;
                branch_vintage_mode = fixed_branch_vintage_mode,
                unit_frequencies = branch_unit_override,
            )
            scalar = length(result.over2_branch_rows) == previous_rows + 1 &&
                last(result.over2_branch_rows).source_kind == :scalar &&
                last(result.over2_branch_rows).layout_kind != :free_field
            grounded_rlc_copy = length(result.over2_branch_rows) == previous_rows + 1 &&
                last(result.over2_branch_rows).layout_kind == :fixed_grounded_scalar_branch_reference &&
                last(result.elements) isa SeriesRLCBranch
            coupled = length(result.coupled_line_rows) == previous_coupled_rows + 1 &&
                last(result.coupled_line_rows).line_kind == :mutual_source_equivalent
            phase_pi = length(result.coupled_phase_pi_section_rows) == previous_phase_pi_rows + 1
            distributed = length(result.coupled_line_rows) == previous_coupled_rows + 1 &&
                last(result.coupled_line_rows).line_kind == :distributed_transmission_line &&
                something(fixed_int_value(fixed_image(line), 53, 54), 0) == 0 &&
                something(fixed_int_value(fixed_image(line), 51, 52), 0) in (0, 1, 2)
            if distributed && something(fixed_int_value(fixed_image(line), 51, 52), 0) != 0
                push!(distributed_non_rlc_unit_lines, line_no)
            end
            if !accepted || !(scalar || grounded_rlc_copy || coupled || phase_pi || continuation || distributed)
                add_issue!(result.validation, unknown_field(
                    "line $line_no",
                    "\$UNITS is unsupported for this fixed-field branch layout",
                ))
            end
            continue
        end
        if active_section === nothing &&
           fixed_card_miscellaneous_control_candidate(tokens)
            parse_fixed_card_miscellaneous_control!(result, line, tokens, line_no)
            fixed_miscellaneous_control_count += 1
            if fixed_miscellaneous_control_count >= 2
                active_section = :blank_branch
            end
            continue
        end
        if active_section == :blank_branch &&
           coupled_lumped_numeric_continuation_row(result, fixed_image(line))
            append_coupled_lumped_continuation_row!(
                result,
                fixed_image(line),
                line_no,
                length(result.validation.issues),
            )
            continue
        end
        if active_section == :blank_branch &&
           fixed_miscellaneous_control_count == 2 &&
           isempty(result.elements) &&
           fixed_card_miscellaneous_control_candidate(tokens)
            if tryparse(Int, fixed_field(fixed_image(line), 1, 8)) == 4444
                record_fixed_clock_pair_statistics!(result, line, line_no)
            elseif deck_output_schedule_options(result).energization_count < 0
                record_fixed_statistics_bins!(result, line, line_no)
                itest = fixed_int_or_default!(result, fixed_image(line), line_no, 9, 16, "SYSTEMATIC ITEST", 0)
                if itest in (0, 1)
                    record_control_card!(result, :systematic_switch_options, [string(itest)], line_no)
                elseif itest !== nothing
                    add_issue!(result.validation, invalid_value("line $line_no",
                        "SYSTEMATIC ITEST must be 0 or 1"))
                end
            elseif deck_output_schedule_options(result).energization_count > 0 &&
                   (sample_fixed_statistics ||
                    something(fixed_float_value(fixed_image(line), 33, 40), 0.0) < 0.0)
                record_fixed_statistics_sampling!(result, line, line_no)
            else
                parse_fixed_card_miscellaneous_control!(result, line, tokens, line_no)
            end
            fixed_miscellaneous_control_count += 1
            continue
        end
        tacs_dimension_marker = tacs_dimension_request_marker(tokens)
        if tacs_dimension_marker !== nothing
            record_tacs_dimension_request_marker!(
                result,
                tacs_dimension_marker.allocation_kind,
                tokens,
                line_no,
            )
            pending_tacs_dimension_request = (
                allocation_kind = tacs_dimension_marker.allocation_kind,
                line_no = line_no,
                request_text = join(token_strings(tokens), " "),
            )
            active_section = next_deck_section(active_section, tokens)
            continue
        end
        if printout_frequency_change_request_marker(tokens)
            record_printout_frequency_change_request_marker!(result, tokens, line_no)
            pending_printout_frequency_change_request = (
                line_no = line_no,
                request_text = join(token_strings(tokens), " "),
            )
            active_section = next_deck_section(active_section, tokens)
            continue
        end
        if abort_data_case_card(tokens)
            parse_control_card!(result, tokens, line_no)
            abort_data_case_line = line_no
            active_section = nothing
            fixed_miscellaneous_control_count = 0
            fixed_saturated_transformer_intake_active = false
            pending_zinc_oxide_table = nothing
            pending_nonlinear_resistance_table = nothing
            pending_triggered_timed_resistance_table = nothing
            pending_switching_nonlinear_resistor_table = nothing
            pending_piecewise_nonlinear_inductor_table = nothing
            pending_arrester_constants = nothing
            pending_universal_machine_data = nothing
            pending_synchronous_machine_data = nothing
            pending_cable_constants = nothing
            pending_dc_simulator_source = nothing
            pending_cascaded_pi = nothing
            pending_sampled_frequency_line = nothing
            fixed_branch_vintage_mode = 0
            fixed_card_kc_lee_transform_active = false
            continue
        end
        if universal_machine_data_section_marker(tokens)
            pending_universal_machine_data = UniversalMachineDataParseState()
            record_control_card!(result, :universal_machine_data_section, tokens, line_no)
            record_card!(result, :universal_machine_data_section)
            active_section = :blank_universal_machine
            fixed_saturated_transformer_intake_active = false
            continue
        end
        if pending_universal_machine_data !== nothing
            # OVER5A generates the machine branches after the U.M. input terminator.
            if universal_machine_data_terminator(tokens) &&
               pending_universal_machine_data.phase in (:await_terminator, :await_detailed_machine_terminator)
                active_units = fixed_branch_unit_override(result, branch_unit_frequencies)
                terminal_rows = result.synchronous_machine_terminal_voltage_rows
                generated_count = steady_state_generated_branch_input_count(result)
                if pending_universal_machine_data.phase == :await_detailed_machine_terminator &&
                   length(result.universal_machine_section_rows) == 1 &&
                   length(terminal_rows) == 3 &&
                   all(row -> row.source_type == 59, terminal_rows) &&
                   generated_count == length(result.synchronous_machine_model_parameter_rows)
                    machine_branch_units = (
                        machine="detailed Type 59", override=active_units, generated_count=generated_count,
                    )
                elseif active_units !== nothing &&
                       length(result.universal_machine_section_rows) == 1 &&
                       only(result.universal_machine_section_rows).parameter_basis == :physical_si &&
                       pending_universal_machine_data.initialization_mode == :automatic &&
                       pending_universal_machine_data.machine_index == 1 &&
                       pending_universal_machine_data.machine_type == 9 &&
                       iszero(deck_fixed_time_horizon_options(result).x_frequency_hz) &&
                       length(result.universal_machine_generated_branch_rows) == 1 &&
                       any(row -> row.terminal_index == 3 &&
                           row.terminal_node == only(result.universal_machine_generated_branch_rows).from_node,
                           result.universal_machine_terminal_rows) &&
                       generated_count == length(result.universal_machine_definition_rows)
                    # Keep the generated armature branch in the winding's SI units.
                    machine_branch_units = (
                        machine="automatic Type 9", override=active_units, generated_count=generated_count,
                    )
                elseif active_units !== nothing &&
                       length(result.universal_machine_section_rows) == 1 &&
                       only(result.universal_machine_section_rows).parameter_basis == :physical_si &&
                       pending_universal_machine_data.initialization_mode == :manual &&
                       pending_universal_machine_data.machine_index == 1 &&
                       pending_universal_machine_data.machine_type == 9
                    # OVER5 skips branch allocation for INITUM=0, and OVER8
                    # has no steady-state machine pass for this manual Type 9.
                    manual_dc_machine_definition_count = length(result.universal_machine_definition_rows)
                elseif active_units !== nothing
                    add_issue!(result.validation, unknown_field(
                        "line $line_no",
                        "\$UNITS is unsupported at universal-machine branch insertion",
                    ))
                end
            end
            finished = parse_universal_machine_data_card!(
                result,
                pending_universal_machine_data,
                line,
                tokens,
                line_no,
            )
            if finished
                pending_universal_machine_data = nothing
                active_section = :blank_source
            else
                active_section = :blank_universal_machine
            end
            continue
        end
        if pending_arrester_constants !== nothing
            marker_before_constants = fixed_card_section_marker(tokens)
            named_marker_before_constants = fixed_card_named_section_marker(tokens)
            begins_new_card =
                !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            if marker_before_constants !== nothing ||
               named_marker_before_constants !== nothing ||
               begins_new_card
                add_issue!(
                    result.validation,
                    missing_data(
                        "line $line_no",
                        "expected arrester constants before the next deck section",
                    ),
                )
                pending_arrester_constants = nothing
            else
                issues_before = length(result.validation.issues)
                values_read = parse_arrester_constant_row!(
                    result,
                    line,
                    line_no,
                    pending_arrester_constants.row_index,
                    pending_arrester_constants.next_constant_index,
                )
                if length(result.validation.issues) == issues_before
                    next_constant_index =
                        pending_arrester_constants.next_constant_index + values_read
                    pending_arrester_constants = next_constant_index > 18 ? nothing : (
                        row_index = pending_arrester_constants.row_index,
                        next_constant_index = next_constant_index,
                    )
                end
                continue
            end
        end
        lmfs_card = findfirst(prefix -> startswith(line, prefix), _FIXED_LMFS_TOPOLOGY_CARDS)
        if lmfs_card !== nothing
            if active_section != :blank_branch || lmfs_card != lmfs_next_card ||
               !any(row -> row.request_kind === :line_model_frequency_scan,
                    result.study_option_request_rows)
                add_issue!(result.validation, invalid_value(
                    "line $line_no", "unexpected or out-of-order LINE MODEL FREQ SCAN topology card",
                ))
                continue
            end
            if lmfs_card == 1
                lmfs_header_line = line_no
                add_issue!(result.validation, invalid_value(
                    "line $line_no",
                    "fixed LINE MODEL FREQ SCAN execution requires the historical excitation include and raw modal records",
                ))
            end
            lmfs_phase_count = _record_fixed_lmfs_topology_card!(
                result, line, line_no, lmfs_card, lmfs_phase_count,
            )
            lmfs_next_card += 1
            continue
        elseif 2 <= lmfs_next_card <= 3
            expected = _FIXED_LMFS_TOPOLOGY_CARDS[lmfs_next_card]
            add_issue!(result.validation, missing_data(
                "line $line_no", "expected $expected in LINE MODEL FREQ SCAN topology",
            ))
            lmfs_next_card = 4
        end
        if transformer_header && _fixed_transformer_interconnection_card(line, tokens)
            record_card!(result, :fixed_card_saturated_transformer_interconnection)
        end
        if transformer_header && !fixed_saturated_transformer_intake_active
            fixed_saturated_transformer_intake_active = true
            record_card!(result, :fixed_field)
            record_card!(result, :fixed_card_saturated_transformer_intake)
            continue
        end
        if active_section == :blank_branch && generator_equivalent_header_card(line)
            pending_generator_equivalent =
                start_generator_equivalent_parse!(result, line, line_no)
            continue
        end
        if active_section == :blank_branch && cascaded_pi_header_card(line)
            pending_cascaded_pi = parse_cascaded_pi_header!(result, line, line_no)
            continue
        end
        if active_section == :blank_branch && semlyen_line_header_card(line)
            pending_semlyen_line = start_semlyen_line_parse!(
                result,
                line,
                line_no,
                semlyen_transform_imaginary_parts,
            )
            continue
        end
        if active_section == :blank_branch
            copy_source = semlyen_copy_source(result, line, semlyen_case_group_start)
            if copy_source !== nothing
                pending_semlyen_line = parse_semlyen_line_card!(
                    result, SemlyenLineCopyParseState(copy_source, DeckSemlyenModeRow[]), line, line_no,
                )
                continue
            end
        end
        if active_section == :blank_branch && rational_frequency_line_header_card(line)
            pending_rational_frequency_line = start_rational_frequency_line_parse!(
                result, line, line_no; historical_marti_real_projection,
            )
            continue
        end
        if active_section == :blank_branch && fixed_saturated_transformer_intake_active
            record_card!(result, :fixed_field)
            record_card!(result, :fixed_card_saturated_transformer_intake)
            continue
        end
        vintage_mode = fixed_card_branch_vintage_mode(tokens)
        if active_section == :blank_branch && vintage_mode !== nothing
            fixed_branch_vintage_mode = vintage_mode
            fixed_card_kc_lee_transform_active =
                vintage_mode == 0 &&
                get(result.card_counts, :fixed_card_kc_lee_untransposed_line_row, 0) > 0
            record_control_card!(
                result,
                vintage_mode == 0 ?
                :fixed_card_branch_vintage_mode_disabled :
                :fixed_card_branch_vintage_mode_enabled,
                tokens,
                line_no,
            )
            record_card!(result, :fixed_card_branch_vintage_mode)
            continue
        end
        if active_section == :blank_branch && fixed_card_kc_lee_transform_active &&
           fixed_card_kc_lee_transform_row_candidate(tokens)
            parse_fixed_card_kc_lee_transform_row!(result, tokens, line_no)
            continue
        end
        zinc_oxide_rows_before = length(result.zinc_oxide_nonlinear_rows)
        nonlinear_resistance_rows_before = length(result.nonlinear_resistance_rows)
        triggered_timed_resistance_rows_before =
            length(result.triggered_timed_resistance_rows)
        switching_resistor_rows_before = length(result.switching_nonlinear_resistor_rows)
        piecewise_nonlinear_inductor_rows_before =
            length(result.piecewise_nonlinear_inductor_rows)
        hysteretic_inductor_rows_before = length(result.hysteretic_inductor_rows)
        arrester_rows_before = length(result.arrester_nonlinear_rows)
        kc_lee_rows_before =
            get(result.card_counts, :fixed_card_kc_lee_untransposed_line_row, 0)
        coupled_line_rows_before = length(result.coupled_line_rows)
        if parse_fixed_field_section_card!(
            result,
            active_section,
            line,
            tokens,
            line_no;
            branch_vintage_mode = fixed_branch_vintage_mode,
        )
            if active_section == :blank_branch &&
               length(result.zinc_oxide_nonlinear_rows) > zinc_oxide_rows_before &&
               result.zinc_oxide_nonlinear_rows[end].source_kind != :copy_reference
                pending_zinc_oxide_table = (
                    row_index = length(result.zinc_oxide_nonlinear_rows),
                    initialization_read = false,
                    breakpoint_count = 0,
                )
            end
            if active_section == :blank_branch &&
               length(result.nonlinear_resistance_rows) > nonlinear_resistance_rows_before &&
               result.nonlinear_resistance_rows[end].source_kind != :copy_reference
                pending_nonlinear_resistance_table = (
                    row_index = length(result.nonlinear_resistance_rows),
                    initialization_read = false,
                    point_count = 0,
                )
            end
            if active_section == :blank_branch &&
               length(result.triggered_timed_resistance_rows) >
               triggered_timed_resistance_rows_before &&
               result.triggered_timed_resistance_rows[end].source_kind != :copy_reference
                pending_triggered_timed_resistance_table = (
                    row_index = length(result.triggered_timed_resistance_rows),
                    point_count = 0,
                )
            end
            if active_section == :blank_branch &&
               length(result.switching_nonlinear_resistor_rows) >
               switching_resistor_rows_before &&
               result.switching_nonlinear_resistor_rows[end].source_kind != :copy_reference
                pending_switching_nonlinear_resistor_table = (
                    row_index = length(result.switching_nonlinear_resistor_rows),
                    point_count = 0,
                )
            end
            if active_section == :blank_branch &&
               length(result.piecewise_nonlinear_inductor_rows) >
               piecewise_nonlinear_inductor_rows_before &&
               result.piecewise_nonlinear_inductor_rows[end].source_kind != :copy_reference
                pending_piecewise_nonlinear_inductor_table = (
                    row_index = length(result.piecewise_nonlinear_inductor_rows),
                    point_count = 0,
                )
            end
            if hysteretic_inductor_si_header &&
               length(result.hysteretic_inductor_rows) > hysteretic_inductor_rows_before
                hysteretic_unit_override_seen = true
            end
            if active_section == :blank_branch &&
               length(result.hysteretic_inductor_rows) > hysteretic_inductor_rows_before &&
               result.hysteretic_inductor_rows[end].source_kind != :copy_reference
                pending_hysteretic_inductor_table = (
                    row_index = length(result.hysteretic_inductor_rows),
                    point_count = 0,
                )
            end
            if active_section == :blank_branch &&
               length(result.arrester_nonlinear_rows) > arrester_rows_before &&
               result.arrester_nonlinear_rows[end].source_kind != :copy_reference
                pending_arrester_constants = (
                    row_index = length(result.arrester_nonlinear_rows),
                    next_constant_index = 1,
                )
            end
            if active_section == :blank_branch &&
               get(result.card_counts, :fixed_card_kc_lee_untransposed_line_row, 0) >
               kc_lee_rows_before
                fixed_card_kc_lee_transform_active = false
            end
            if active_section == :blank_branch &&
               length(result.coupled_line_rows) > coupled_line_rows_before &&
               result.coupled_line_rows[end].sampled_frequency_data_requested
                pending_sampled_frequency_line = start_sampled_frequency_line_parse(
                    result,
                    length(result.coupled_line_rows),
                )
            end
            if active_section == :blank_output &&
               get(result.card_counts, :bpa_fixed_output_end_sentinel, 0) > output_end_sentinels_before
                active_section = nothing
            else
                active_section = next_deck_section(active_section, tokens)
            end
            continue
        end
        parse_deck_card!(result, line, tokens, line_no)
        study_option_request_kind(tokens) == :fixed_source_declaration &&
            (fixed_source_load_flow_requested = true)
        active_section = next_deck_section(active_section, tokens)
        if !isempty(tokens) && normalized_deck_token(tokens[1]) == "begin"
            fixed_miscellaneous_control_count = 0
            fixed_saturated_transformer_intake_active = false
            pending_zinc_oxide_table = nothing
            pending_nonlinear_resistance_table = nothing
            pending_triggered_timed_resistance_table = nothing
            pending_switching_nonlinear_resistor_table = nothing
            pending_piecewise_nonlinear_inductor_table = nothing
            pending_hysteretic_inductor_table = nothing
            pending_arrester_constants = nothing
            pending_universal_machine_data = nothing
            pending_synchronous_machine_data = nothing
            pending_dc_simulator_source = nothing
            pending_semlyen_line = nothing
            semlyen_case_group_start = length(result.semlyen_line_groups) + 1
            pending_rational_frequency_line = nothing
            branch_unit_frequencies = nothing
            preceding_steady_state_branch_inputs = steady_state_generated_branch_input_count(result)
            machine_branch_units = nothing
            manual_dc_machine_definition_count = 0
            fixed_branch_vintage_mode = 0
            fixed_card_kc_lee_transform_active = false
        end
    end
    if pending_generator_equivalent !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "frequency-dependent generator-equivalent card sequence ended before both modal sentinels",
            ),
        )
    end
    if pending_dc_simulator_source !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "line $(pending_dc_simulator_source.line_no)",
                "expected the second DC-simulator source card",
            ),
        )
    end
    if pending_semlyen_setup !== nothing
        add_issue!(result.validation, missing_data(
            "line $(pending_semlyen_setup.line_no)", "incomplete SEMLYEN SETUP header",
        ))
    end
    if pending_tacs_dimension_request !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "line $(pending_tacs_dimension_request.line_no)",
                "expected numeric card after $(pending_tacs_dimension_request.allocation_kind) TACS dimension request",
            ),
        )
    end
    if pending_printout_frequency_change_request !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "line $(pending_printout_frequency_change_request.line_no)",
                "expected numeric card after printout frequency change request",
            ),
        )
    end
    if pending_zinc_oxide_table !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected zinc-oxide table sentinel 9999. after type-92 row",
            ),
        )
    end
    if pending_nonlinear_resistance_table !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected nonlinear resistance table sentinel 9999. after type-91/type-92 row",
            ),
        )
    end
    if pending_triggered_timed_resistance_table !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected timed-resistance table sentinel 9999. after the resistor row",
            ),
        )
    end
    if pending_switching_nonlinear_resistor_table !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected switching nonlinear resistor table sentinel 9999. after the resistor row",
            ),
        )
    end
    if pending_piecewise_nonlinear_inductor_table !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected nonlinear-inductor table sentinel 9999. after the inductor row",
            ),
        )
    end
    if pending_hysteretic_inductor_table !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected type-96 table sentinel 9999. after hysteretic-inductor row",
            ),
        )
    end
    if pending_arrester_constants !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected 18 arrester constants after type-94 row",
            ),
        )
    end
    if pending_universal_machine_data !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected BLANK card terminating all universal-machine data",
            ),
        )
    end
    if pending_synchronous_machine_data !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected FINISH terminating type-59 synchronous-machine data",
            ),
        )
    end
    if pending_cable_constants !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected BLANK CARD TERMINATING CABLE CONSTANTS CASES",
            ),
        )
    end
    if pending_cascaded_pi !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected a cascaded PI section configuration and STOP CASCADE terminator",
            ),
        )
    end
    if pending_sampled_frequency_line !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected sampled frequency-dependent line configuration and weighting points",
            ),
        )
    end
    if pending_semlyen_line !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                pending_semlyen_line isa SemlyenLineCopyParseState ?
                    "expected the remaining Semlyen COPY phase cards" :
                    "expected the remaining Semlyen modes and both modal transformation matrices",
            ),
        )
    end
    if pending_rational_frequency_line !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "end of deck",
                "expected the remaining rational line modes and complex modal transform",
            ),
        )
    end
    if abort_data_case_line !== nothing
        add_issue!(
            result.validation,
            missing_data(
                "line $(abort_data_case_line)",
                "expected BEGIN NEW DATA CASE after ABORT DATA CASE request",
            ),
        )
    end
    for row in result.control_system_switch_rows
        if row.switching_delay_or_model !== missing &&
           row.switching_delay_or_model == 7777.0 &&
           row.delayed_arc === nothing
            add_issue!(
                result.validation,
                missing_data(
                    "line $(row.line_no)",
                    "expected four-field delayed-arc continuation after the switch row",
                ),
            )
        end
    end
    pending_nonlinear_names =
        get(result.pending_fixed_owner_names, :nonlinear, String[])
    isempty(pending_nonlinear_names) || add_issue!(
        result.validation,
        missing_data(
            "end of deck",
            "expected a nonlinear owner after NONLIN NAME moniker " *
            join(pending_nonlinear_names, ','),
        ),
    )
    isempty(statistics_output_cards) || add_issue!(result.validation, missing_data(
        "line $statistics_output_line", "expected a final STATISTICS output continuation card",
    ))
    if 2 <= lmfs_next_card <= 3
        add_issue!(result.validation, missing_data(
            "line $lmfs_header_line",
            "expected $(_FIXED_LMFS_TOPOLOGY_CARDS[lmfs_next_card]) before the end of the case",
        ))
    end
    validate_over5a_controlled_source_rows!(result)
    if scalar_model_line != 0
        add_issue!(result.validation, missing_data(
            "line $scalar_model_line", "expected ENDTACS for the scalar MODEL/USE block",
        ))
    end
    validate_fixed_source_load_flow_rows!(result)
    if transformer_unit_override_seen ||
       get(result.card_counts, :fixed_card_saturated_transformer_interconnection, 0) > 0
        _retain_fixed_transformer_unit_records!(result, lines)
    end
    if machine_branch_units !== nothing && machine_branch_units.override !== nothing
        add_issue!(result.validation, missing_data(
            "end of deck", "$(machine_branch_units.machine) needs a source-section terminator to verify its \$UNITS basis",
        ))
    end
    if !isempty(distributed_non_rlc_unit_lines)
        for group in _distributed_transposed_line_row_groups(result.coupled_line_rows), row in group
            row.line_no in distributed_non_rlc_unit_lines || continue
            add_issue!(result.validation, unknown_field(
                "line $(row.line_no)",
                "\$UNITS on impedance/speed or impedance/delay requires a single-phase line",
            ))
        end
    end
    if any(card -> card.kind === :fixed_distributed_line_parameters, result.control_cards)
        single_phase_lines = Set(
            row.line_no for row in _single_phase_distributed_line_rows(result.coupled_line_rows)
        )
        filter!(result.control_cards) do card
            card.kind !== :fixed_distributed_line_parameters || card.line_no in single_phase_lines
        end
    end
    validate_coupled_line_rows!(result)
    clock_only = get(result.card_counts, :fixed_clock_pair_statistics, 0)
    supplied_times = get(result.card_counts, :fixed_supplied_switch_times, 0)
    if clock_only != supplied_times || clock_only > 1
        add_issue!(result.validation, invalid_value(
            "fixed STATISTICS", "clock-only statistics requires one USER SUPPLIED SWITCH TIMES card and one ISW=4444 card",
        ))
    end
    if sample_fixed_statistics && iszero(clock_only) &&
       !haskey(result.card_counts, :fixed_statistics_sampling) &&
       any(row -> uppercase(row.closed_marker * row.marker_text) == "STATISTICS",
           result.over5_switch_rows)
        add_issue!(result.validation, missing_data(
            "end of deck", "fixed STATISTICS sampling requires its supported miscellaneous control card",
        ))
    end
    if length(result.over5_switch_rows) > 1 &&
       any(row -> row.layout_kind === :statistical_current_margin_opening, result.over5_switch_rows)
        add_issue!(result.validation, invalid_value(
            "fixed STATISTICS", "declared opening requires a single independent type-0 switch",
        ))
    end
    _resolve_fixed_statistics_target!(result)
    validate_coupled_phase_pi_section_rows!(result)
    validate_cascaded_pi_requests!(result)
    validate_steady_state_frequency_networks!(result)
    validate_over16_output_channels!(result)
    validate_over16_branch_voltage_outputs!(result)
    validate_over16_branch_current_outputs!(result)
    validate_over16_branch_power_outputs!(result)
    if sampled_section_end_pending
        add_issue!(result.validation, missing_data(
            result.validation.source, "expected remaining fixed-card section terminators through plots",
        ))
    end
    return result
end

function _resolve_fixed_statistics_target!(result::DeckParseResult)
    target = deck_fixed_statistics_close_target(result)
    target === nothing && return
    if any(
        row -> row.layout_kind === :statistical_current_margin_opening,
        result.over5_switch_rows,
    )
        add_issue!(result.validation, invalid_value("fixed STATISTICS",
            "TARGET requires statistical closes without random openings"))
        return
    end
    center = only(row.raw_close_time_s for row in result.over5_switch_rows if row.name == target)
    dependencies = deck_fixed_statistics_close_dependencies(result)
    nominal_times = Dict{Symbol,Float64}()
    for (row_index, row) in enumerate(result.over5_switch_rows)
        row.closed_marker * row.marker_text == "STATISTICS" || continue
        # OVER12 resolves each base command using an already processed parent.
        parent = get(dependencies, row.name, nothing)
        nominal = parent === nothing ? center : nominal_times[parent] + row.raw_close_time_s
        if !isfinite(nominal)
            add_issue!(result.validation, invalid_value("line $(row.line_no)",
                "dependent STATISTICS absolute base close time must be finite"))
            return
        end
        nominal_times[row.name] = nominal
        index = findfirst(==(row.name), result.element_names)
        (result.elements[index]::TimeSwitch).close_time_s = nominal
        result.over5_switch_rows[row_index] = DeckOVER5SwitchRow(
            row.name, row.from_node, row.to_node, row.from_node_value, row.to_node_value,
            row.line_no, row.switch_type, row.output_code, row.layout_kind,
            row.raw_close_time_s, row.raw_open_time_s, nominal, row.open_time_s,
            row.initially_closed, row.measuring, row.closed_marker, row.marker_text,
            row.critical_current_a, row.random_opening_standard_deviation_s,
            row.on_conductance, row.off_conductance, row.systematic_close_count,
            row.systematic_close_spacing_s, row.systematic_reference_switch, row.systematic_target,
        )
    end
end

function _fixed_column_c_capacitance_card(line::AbstractString)::Bool
    return isempty(strip(fixed_field(line, 1, 2))) &&
           uppercase(strip(fixed_field(line, 3, 8))) == "C" &&
           fixed_float_value(line, 39, 44) !== nothing
end

function strip_deck_line(raw_line)::String
    line = String(raw_line)
    stripped = lstrip(line)
    if isempty(stripped)
        return ""
    end
    first_char = first(stripped)
    if first_char == '$' && !startswith(uppercase(stripped), "\$VINTAGE") &&
       !occursin(r"^\$UNITS(?:[\s,]|$)"i, stripped)
        return ""
    end
    if uppercase(first_char) == 'C' &&
       (length(stripped) == 1 || isspace(stripped[nextind(stripped, firstindex(stripped))])) &&
       !_fixed_column_c_capacitance_card(line)
        return ""
    end
    line = split(line, '#'; limit=2)[1]
    line = split(line, '!'; limit=2)[1]
    return rstrip(line)
end

deck_tokens(line::AbstractString) = split(replace(String(line), ',' => ' '))

const EXPLICIT_DECK_CARD_TOKENS = Set((
    "begin", "end", "section", "blank", "eldc", "last", "adc", "abort",
    "branch", "bpa_branch", "bus", "node",
    "source", "bpa_source", "current", "current_source", "source_current",
    "bpa_current_source", "conductance", "resistor", "rl", "inductor",
    "capacitor", "breqiv", "breqiv3", "bergeron_line", "line",
    "switch", "bpa_switch", "time_switch", "output", "bpa_output",
    "power", "absolute", "relative", "aumd", "atd", "rtd", "ow1", "ow8",
    "pvm", "peak", "adp", "alternate", "twl", "tacs", "custom", "msl",
    "modify",
    "obc", "cs", "mdc", "rte", "bpvs", "todr", "usst", "omit",
    "miscellaneous", "redefine", "time", "user", "printout",
    "fr", "file", "request", "cz", "convert", "hs", "hauer", "setup",
    "lmfs", "model", "freq", "scan",
    "tl", "type99", "ff", "free", "format", "pph", "plotter", "plpi", "printer", "mvo", "mode",
    "asu", "analytic", "lopo", "limit", "lbu", "linear", "an", "auto",
    "rb", "renumber", "fs", "frequency", "d", "diagnostic", "ui", "hr",
    "high", "ao", "average", "sos", "zo", "zinc", "fxs", "fix",
    "over16_output", "over16_voltage_output",
    "over16_branch_voltage", "over16_branch_voltage_output",
    "over16_branch_current", "over16_branch_current_output",
    "over16_branch_power", "over16_branch_power_output",
    "over16_branch_energy", "over16_branch_energy_output",
    "over16_source_card",
    "over16_source_interpolation", "over16_source_interpolation_values",
    "over16_source_interp", "over16_source_interp_values",
    "over16_source_tacs_override", "over16_vstacs_override",
    "over16_source_analytic", "over16_source_analytic_values",
))

const BPA_FIXED_SOURCE_CONDUCTANCE = 1.0e12
const BPA_FIXED_ACCEPTED_SOURCE_TYPES = Tuple(1:18)
const BPA_FIXED_VOLTBC_SOURCE_TYPES = Tuple(1:10)
const BPA_FIXED_ANALYTIC_SOURCE_TYPES = (11, 12, 13, 14, 15)
const BPA_FIXED_CONTROLLED_SOURCE_TYPES = (16, 17, 18)
const BPA_FIXED_INCREMENTAL_IFORM_SOURCE_TYPES = BPA_FIXED_VOLTBC_SOURCE_TYPES
const BPA_FIXED_INFINITE_STOP_SOURCE_TYPES = Tuple(1:15)

const BPA_FIXED_UNSUPPORTED_SECTION_BLOCKERS = Dict{Symbol,Tuple{Symbol,String}}(
    :blank_tacs => (
        :bpa_fixed_tacs_blocked,
        "Unsupported BPA fixed-field BLANK TACS row: TACS/NTACS/ELEC execution requires RC5 state ownership and oracle coverage",
    ),
    :blank_machine => (
        :bpa_fixed_machine_blocked,
        "Unsupported BPA fixed-field BLANK MACHINE row: machine deck rows require RC6 machine solve/coupling ownership and oracle coverage",
    ),
    :blank_synchronous_machine => (
        :bpa_fixed_machine_blocked,
        "Unsupported BPA fixed-field BLANK SYNCHRONOUS_MACHINE row: machine deck rows require RC6 machine solve/coupling ownership and oracle coverage",
    ),
    :blank_universal_machine => (
        :bpa_fixed_machine_blocked,
        "Unsupported BPA fixed-field BLANK UNIVERSAL_MACHINE row: machine deck rows require RC6 machine solve/coupling ownership and oracle coverage",
    ),
    :blank_line => (
        :bpa_fixed_line_transformer_network_blocked,
        "Unsupported BPA fixed-field BLANK LINE row: distributed, multiphase, and frequency-dependent line rows require RC7 line ownership and oracle coverage",
    ),
    :blank_transformer => (
        :bpa_fixed_line_transformer_network_blocked,
        "Unsupported BPA fixed-field BLANK TRANSFORMER row: transformer/network rows require translated branch or line ownership and oracle coverage",
    ),
    :blank_network => (
        :bpa_fixed_line_transformer_network_blocked,
        "Unsupported BPA fixed-field BLANK NETWORK row: network rows require translated topology/admittance ownership and oracle coverage",
    ),
    :blank_frequency => (
        :bpa_fixed_line_transformer_network_blocked,
        "Unsupported BPA fixed-field BLANK FREQUENCY row: frequency-scan and frequency-dependent line rows require RC7 ownership and oracle coverage",
    ),
    :blank_nonlinear => (
        :bpa_fixed_nonlinear_blocked,
        "Unsupported BPA fixed-field BLANK NONLINEAR row: nonlinear table/card rows require RC3 nonlinear ownership and oracle coverage",
    ),
    :blank_plot => (
        :bpa_fixed_report_plot_blocked,
        "Unsupported BPA fixed-field BLANK PLOT row: report/plot rows require RC8 report and plot ownership and oracle coverage",
    ),
    :blank_request => (
        :bpa_fixed_report_plot_blocked,
        "Unsupported BPA fixed-field BLANK REQUEST row: report/request rows require RC8 report ownership and oracle coverage",
    ),
    :blank_monitor => (
        :bpa_fixed_report_plot_blocked,
        "Unsupported BPA fixed-field BLANK MONITOR row: monitor/report rows require RC8 report ownership and oracle coverage",
    ),
    :blank_statistics => (
        :bpa_fixed_report_plot_blocked,
        "Unsupported BPA fixed-field BLANK STATISTICS row: statistical output rows require translated source/switch/report ownership and oracle coverage",
    ),
    :blank_load => (
        :bpa_fixed_deck_build_blocked,
        "Unsupported BPA fixed-field BLANK LOAD row: load rows require translated shared-model or branch/source ownership and BUILD* oracle coverage",
    ),
    :blank_data => (
        :bpa_fixed_deck_build_blocked,
        "Unsupported BPA fixed-field BLANK DATA row: general data rows require DATAIN/TREAD/BUILD* ownership and oracle coverage",
    ),
    :blank_misc => (
        :bpa_fixed_deck_build_blocked,
        "Unsupported BPA fixed-field BLANK MISC row: miscellaneous data rows require DATAIN/TREAD/BUILD* ownership and oracle coverage",
    ),
    :blank_miscellaneous => (
        :bpa_fixed_deck_build_blocked,
        "Unsupported BPA fixed-field BLANK MISCELLANEOUS row: miscellaneous data rows require DATAIN/TREAD/BUILD* ownership and oracle coverage",
    ),
    :blank_measurement => (
        :bpa_fixed_report_plot_blocked,
        "Unsupported BPA fixed-field BLANK MEASUREMENT row: measurement/output rows require translated report ownership and oracle coverage",
    ),
)

function bpa_fixed_source_type_accepted(source_type::Int)
    return source_type in BPA_FIXED_ACCEPTED_SOURCE_TYPES || source_type >= 60
end

function bpa_fixed_source_blocker(source_type::Int)
    if source_type == 19
        return (:bpa_fixed_source_blocked_tacs_machine_or_statistics,
                "Malformed OVER5A type-19 row: a universal-machine section marker is the standalone fixed-field value 19 or the explicit free-field form 19 UM")
    end
    return (:bpa_fixed_source_blocked_other,
            "Unsupported OVER5A fixed-field source type $source_type")
end

function next_deck_section(current_section, tokens)
    isempty(tokens) && return current_section
    card = normalized_deck_token(tokens[1])
    if card == "blank" && length(tokens) >= 2
        category = normalized_deck_token(tokens[2])
        kind = get(BPA_BLANK_SECTION_KINDS, category, nothing)
        return kind === nothing ? current_section : kind
    elseif card == "begin"
        return nothing
    elseif card == "end"
        return nothing
    end
    return current_section
end

function fixed_card_section_marker(tokens)
    isempty(tokens) && return nothing
    normalized_deck_token(tokens[1]) == "blank" || return nothing
    length(tokens) == 1 && return (kind = :fixed_card_case_terminator, next_section = nothing)
    # DATAIN passes an empty image for these annotated blanks. OVER44
    # consumes them within LINE CONSTANTS before returning to JMARTI SETUP.
    if length(tokens) == 11 && deck_phrase_match(tokens[2:3], ("card", "ending")) &&
       deck_phrase_match(tokens[5:end], ("cards", "of", "imbedded", "\"line", "constants\"", "data", "case"))
        kind = normalized_deck_token(tokens[4])
        kind == "conductor" &&
            return (kind = :fixed_card_conductor_section_end, next_section = :line_constants_frequency)
        kind == "frequency" &&
            return (kind = :fixed_card_frequency_section_end, next_section = :line_constants_conductor)
    elseif length(tokens) == 8 &&
           deck_phrase_match(tokens[2:end], ("card", "ending", "imbedded", "\"line", "constants\"", "data", "case"))
        return (kind = :fixed_card_line_constants_section_end, next_section = nothing)
    end
    all_tail = Set(normalized_deck_token(token) for token in tokens[2:end])
    if ("terminating" in all_tail || "ending" in all_tail) && "case" in all_tail
        return (kind = :fixed_card_case_terminator, next_section = nothing)
    end
    length(tokens) >= 3 || return nothing
    normalized_deck_token(tokens[2]) == "card" || return nothing
    tail = Set(normalized_deck_token(token) for token in tokens[3:end])
    if "tacs" in tail && "data" in tail
        return (kind = :fixed_card_tacs_section_end, next_section = :blank_branch)
    elseif "initial" in tail && "conditions" in tail
        return (kind = :fixed_card_initial_conditions_section_end, next_section = :blank_output)
    elseif "conductor" in tail || "conductors" in tail
        return (kind = :fixed_card_conductor_section_end, next_section = :line_constants_frequency)
    elseif "frequency" in tail
        return (kind = :fixed_card_frequency_section_end, next_section = :line_constants_conductor)
    elseif "line" in tail && "constants" in tail && "cases" in tail
        return (kind = :fixed_card_line_constants_section_end, next_section = nothing)
    elseif "branch" in tail || "branches" in tail
        return (kind = :fixed_card_branch_section_end, next_section = :blank_switch)
    elseif "switch" in tail || "switches" in tail
        return (kind = :fixed_card_switch_section_end, next_section = :blank_source)
    elseif "source" in tail || "sources" in tail
        return (kind = :fixed_card_source_section_end, next_section = :blank_initial_condition_or_output)
    elseif "statistics" in tail
        return (kind = :fixed_card_statistics_section_end, next_section = nothing)
    elseif "output" in tail || "outputs" in tail || "requests" in tail
        return (kind = :fixed_card_output_section_end, next_section = :blank_plot)
    elseif "plot" in tail || "plots" in tail
        return (kind = :fixed_card_plot_section_end, next_section = nothing)
    end
    return nothing
end

function parse_fixed_statistics_output_request!(result, images::Vector{String}, line_no)
    image = first(images)
    option = fixed_int_or_default!(result, image, line_no, 1, 2, "statistics output option", 0)
    base = fixed_float_or_default!(result, image, line_no, 3, 14, "statistics output base", 0.0)
    (option === nothing || base === nothing) && return
    raw_base = fixed_field(image, 3, 14)
    !occursin('.', raw_base) && (base *= 0.001) # OVER29 uses E12.3.
    iszero(base) && (base = 1.0)
    fields = [
        fixed_field(card, col, col + 5)
        for (index, card) in enumerate(images)
        for col in 15:6:(index == length(images) ? 75 : 69)
    ]
    if option in (-1, -2, -3, -4)
        last_field = findlast(!isempty, fields)
        incomplete_pair = any(
            i -> isempty(fields[i]) != isempty(fields[i + 1]),
            1:2:(length(fields) - 1),
        )
        if !isfinite(base) || base <= 0 || last_field === nothing ||
           isodd(last_field) || incomplete_pair || "CONT." in fields
            add_issue!(result.validation, invalid_value("line $line_no",
                "statistics branch output requires a positive base and complete endpoint pairs"))
            return
        end
        request_kind = (
            :fixed_branch_voltage_statistics_request, :fixed_current_statistics_request,
            :fixed_power_statistics_request, :fixed_energy_statistics_request,
        )[-option]
        record_control_card!(result, request_kind, [string(base); filter(!isempty, fields)], line_no)
        return
    end
    nodes = filter!(!isempty, fields)
    if option != 0 || !isfinite(base) || base <= 0.0 || "CONT." in nodes
        add_issue!(result.validation, invalid_value("line $line_no",
            "statistics output requires option 0 with named nodes or options -1 through -4 with named branch endpoint pairs"))
        return
    end
    if isempty(nodes)
        record_card!(result, :fixed_empty_statistics_request)
        return
    end
    record_control_card!(result, :fixed_voltage_statistics_request, [string(base); nodes], line_no)
end

function record_fixed_clock_pair_statistics!(result, line, line_no)
    image = fixed_image(line)
    itest = fixed_int_or_default!(result, image, line_no, 9, 16, "STATISTICS ITEST", 0)
    idist = fixed_int_or_default!(result, image, line_no, 17, 24, "STATISTICS IDIST", 0)
    increment = fixed_float_or_default!(result, image, line_no, 25, 32, "STATISTICS AINCR", 0.0)
    maximum = fixed_float_or_default!(result, image, line_no, 33, 40, "STATISTICS XMAXMX", 0.0)
    sigmax = fixed_float_or_default!(result, image, line_no, 65, 72, "STATISTICS SIGMAX", 0.0)
    all(!isnothing, (itest, idist, increment, maximum, sigmax)) || return
    if !(deck_output_schedule_options(result).energization_count > 0 &&
         itest == 1 && idist == 0 &&
         all(x -> isfinite(x) && x >= 0, (increment, maximum, sigmax)))
        add_issue!(result.validation, invalid_value(
            "line $line_no", "clock-only STATISTICS requires positive energizations, ITEST=1, IDIST=0 and nonnegative finite controls",
        ))
        return
    end
    step = iszero(increment) ? 0.05 : increment
    cutoff = iszero(sigmax) ? 4.0 : sigmax
    return record_control_card!(
        result, :fixed_clock_pair_statistics, string.([step, cutoff]), line_no,
    )
end

function record_fixed_statistics_sampling!(result, line, line_no)
    image = fixed_image(line)
    isw = fixed_int_or_default!(result, image, line_no, 1, 8, "STATISTICS ISW", 0)
    itest = fixed_int_or_default!(result, image, line_no, 9, 16, "STATISTICS ITEST", 0)
    idist = fixed_int_or_default!(result, image, line_no, 17, 24, "STATISTICS IDIST", 0)
    increment = fixed_float_or_default!(result, image, line_no, 25, 32, "STATISTICS AINCR", 0.0)
    maximum = fixed_float_or_default!(result, image, line_no, 33, 40, "STATISTICS XMAXMX", 0.0)
    sigmax = fixed_float_or_default!(result, image, line_no, 65, 72, "STATISTICS SIGMAX", 0.0)
    all(!isnothing, (isw, itest, idist, increment, maximum, sigmax)) || return
    phase_mode = (itest == 0 && maximum < 0.0) ||
        (itest in (2, 3) && maximum < 0.0 && idist == 1)
    if !(isw in (0, 1) && (itest == 1 || phase_mode) &&
         idist in (0, 1) && isfinite(maximum) &&
         all(x -> isfinite(x) && x >= 0, (increment, sigmax)))
        add_issue!(result.validation, invalid_value("line $line_no",
            "fixed STATISTICS requires supported ITEST controls, ISW and IDIST of 0 or 1, finite XMAXMX, and nonnegative AINCR and SIGMAX"))
        return
    end
    record_fixed_statistics_bins!(result, line, line_no)
    fields = [string(idist), string(iszero(sigmax) ? 4.0 : sigmax)]
    maximum < 0.0 && push!(fields, "SANDNM")
    if phase_mode
        minimum_deg = fixed_float_or_default!(result, image, line_no, 41, 48, "STATISTICS DEGMIN", 0.0)
        maximum_deg = fixed_float_or_default!(result, image, line_no, 49, 56, "STATISTICS DEGMAX", 0.0)
        frequency = fixed_float_or_default!(result, image, line_no, 57, 64, "STATISTICS frequency", 0.0)
        all(!isnothing, (minimum_deg, maximum_deg, frequency)) || return
        if !(isfinite(minimum_deg) && minimum_deg >= 0 && isfinite(maximum_deg) && isfinite(frequency))
            add_issue!(result.validation, invalid_value("line $line_no",
                "historical STATISTICS phase requires finite bounds and frequency and nonnegative DEGMIN"))
            return
        end
        end_deg = iszero(maximum_deg) ? 360.0 : maximum_deg
        extent_deg = end_deg < minimum_deg ? 360.0 : end_deg - minimum_deg
        append!(fields, string.((minimum_deg, extent_deg, frequency > 0 ? frequency : 60.0)))
        itest in (2, 3) && push!(fields, string(itest))
    end
    return record_control_card!(result, :fixed_statistics_sampling, fields, line_no)
end

function record_fixed_statistics_bins!(result, line, line_no)
    image = fixed_image(line)
    fields = [fixed_field(image, 25, 32), fixed_field(image, 33, 40)]
    return record_control_card!(result, :fixed_statistics_bins,
        [isempty(field) ? "0" : field for field in fields], line_no)
end

function sampled_fixed_card_section_end(section)
    section === :blank_branch && return (kind = :fixed_card_branch_section_end, next_section = :blank_switch)
    section === :blank_switch && return (kind = :fixed_card_switch_section_end, next_section = :blank_source)
    section === :blank_source &&
        return (kind = :fixed_card_source_section_end, next_section = :blank_initial_condition_or_output)
    section in (:blank_initial_condition_or_output, :blank_output) &&
        return (kind = :fixed_card_output_section_end, next_section = :blank_plot)
    section === :blank_plot && return (kind = :fixed_card_plot_section_end, next_section = nothing)
    return nothing
end

function fixed_card_short_section_marker(current_section, tokens)
    isempty(tokens) && return nothing
    normalized_deck_token(tokens[1]) == "blank" || return nothing
    length(tokens) == 2 || return nothing
    category = normalized_deck_token(tokens[2])
    if current_section == :blank_branch && category == "branch"
        return (kind = :fixed_card_branch_section_end, next_section = :blank_switch)
    elseif current_section == :blank_switch && category == "switch"
        return (kind = :fixed_card_switch_section_end, next_section = :blank_source)
    elseif current_section == :blank_source && category == "source"
        return (
            kind = :fixed_card_source_section_end,
            next_section = :blank_initial_condition_or_output,
        )
    elseif current_section in (:blank_initial_condition_or_output, :blank_output) &&
           category == "output"
        return (kind = :fixed_card_output_section_end, next_section = :blank_plot)
    elseif current_section == :blank_plot && category == "plot"
        return (kind = :fixed_card_plot_section_end, next_section = nothing)
    end
    return nothing
end

function fixed_card_named_section_marker(tokens)
    isempty(tokens) && return nothing
    card = normalized_deck_token(tokens[1])
    if card == "tacs" && length(tokens) == 2 &&
       normalized_deck_token(tokens[2]) == "hybrid"
        return (kind = :control_system_hybrid_section, next_section = :control_system_hybrid)
    elseif card == "tacs" && length(tokens) == 2 &&
           normalized_deck_token(tokens[2]) == "data"
        return (kind = :blank_tacs, next_section = :blank_tacs)
    elseif card == "line" && length(tokens) >= 2 &&
           normalized_deck_token(tokens[2]) == "constants"
        return (kind = :blank_line, next_section = :line_constants_conductor)
    elseif card == "cable" && length(tokens) >= 2 &&
           normalized_deck_token(tokens[2]) == "constants"
        return (kind = :cable_constants_section, next_section = :cable_constants)
    end
    return nothing
end

function fixed_card_miscellaneous_control_candidate(tokens)::Bool
    length(tokens) >= 2 || return false
    all(token -> tryparse_deck_float(String(token)) !== nothing, tokens[1:min(length(tokens), 4)])
end

function tacs_dimension_request_marker(tokens)
    isempty(tokens) && return nothing
    first_token = compact_deck_keyword(tokens[1])
    if first_token == "atd"
        return (allocation_kind = :absolute_tacs_dimension_request,)
    elseif first_token == "rtd"
        return (allocation_kind = :relative_tacs_dimension_request,)
    end
    length(tokens) >= 3 || return nothing
    third_token = compact_deck_keyword(tokens[3])
    third_token == "dimensions" || return nothing
    second_token = compact_deck_keyword(tokens[2])
    second_token == "tacs" || return nothing
    if first_token == "absolute"
        return (allocation_kind = :absolute_tacs_dimension_request,)
    elseif first_token == "relative"
        return (allocation_kind = :relative_tacs_dimension_request,)
    end
    return nothing
end
