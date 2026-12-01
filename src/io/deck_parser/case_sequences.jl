struct DeckGaplessArresterFitRequest
    line_no::Int
    from_node::String
    to_node::String
    reference_voltage_v::Float64
    voltage_multiplier::Float64
    current_multiplier::Float64
    minimum_current_a::Float64
    sample_voltage_v::Vector{Float64}
    sample_current_a::Vector{Float64}
end

"""
One independently parsed, executable data case from a physical deck stream.

`start_line_no` and `end_line_no` retain positions in the expanded card stream,
which the contained parse result also uses.
"""
struct DeckExecutableCase
    case_index::Int
    start_line_no::Int
    end_line_no::Int
    parsed::DeckParseResult
    arrester_fit_request::Union{Nothing,DeckGaplessArresterFitRequest}
    statistics_tabulation_id::Union{Nothing,Int}
end

DeckExecutableCase(case_index, start_line_no, end_line_no, parsed, arrester_fit_request=nothing) =
    DeckExecutableCase(case_index, start_line_no, end_line_no, parsed, arrester_fit_request, nothing)

"""
Ordered data cases and lifecycle mutations accepted from one deck stream.

Aborted cases are deliberately absent from `cases`; their count and discarded
card count remain explicit so orchestration cannot accidentally execute them.
"""
struct DeckCaseSequence
    source::String
    boundaries::Vector{DeckCaseBoundaryRow}
    cases::Vector{DeckExecutableCase}
    aborted_case_count::Int
    discarded_card_count::Int
    run_terminated::Bool
end

function _case_sequence_raw_text(tokens)
    return join(token_strings(tokens), " ")
end

function _case_sequence_boundary_kind(tokens)
    begin_new_data_case_card(tokens) && return :new_data_case
    abort_data_case_card(tokens) && return :abort_data_case
    end_last_data_case_card(tokens) && return :end_data_case
    if !isempty(tokens) &&
       normalized_deck_token(tokens[1]) == "end" &&
       length(tokens) >= 4 &&
       normalized_deck_token(tokens[2]) == "new" &&
       normalized_deck_token(tokens[3]) == "data" &&
       normalized_deck_token(tokens[4]) == "case"
        return :end_data_case
    end
    marker = fixed_card_section_marker(tokens)
    marker !== nothing && marker.kind == :fixed_card_case_terminator &&
        return :run_termination
    return nothing
end

function _case_sequence_payload_line(tokens)
    isempty(tokens) && return false
    first_token = normalized_deck_token(tokens[1])
    first_token in ("c", "\$", "comment") && return false
    _case_sequence_boundary_kind(tokens) === nothing || return false
    return true
end

# OVER42 generates a separate Type 92 deck fragment. Keep its input cards
# outside the transient parser and retain the sequence's physical offsets.
function _gapless_arrester_fit_request(lines, first_line, last_line, source, origins)
    rows = first_line:last_line
    first_payload = findfirst(line -> _case_sequence_payload_line(deck_tokens(lines[line])), rows)
    first_payload === nothing && return nothing
    marker = rows[first_payload]
    uppercase(strip(lines[marker])) == "SATURATION" || return nothing
    payload = [line for line in marker:last_line if _case_sequence_payload_line(deck_tokens(lines[line]))]
    fail(line, reason) = throw(ArgumentError(
        "$(origins === nothing ? "$source:$line" : origins[line]): $reason",
    ))
    length(payload) >= 7 || fail(marker, "incomplete SATURATION 77 arrester fit")
    _, frequency, terminals, settings, ratings = payload[1:5]
    freq = fixed_float_value(lines[frequency], 1, 8)
    freq == 77 && isempty(fixed_field(lines[frequency], 9, 80)) ||
        fail(frequency, "only the fixed-card SATURATION FREQ=77 arrester fit is supported")
    from_node = String(fixed_field(lines[terminals], 9, 14))
    to_node = String(fixed_field(lines[terminals], 15, 20))
    fixed_field(lines[terminals], 1, 6) == "BRANCH" &&
        occursin(r"^[A-Za-z0-9_]{1,6}$", from_node) &&
        (isempty(to_node) || occursin(r"^[A-Za-z0-9_]{1,6}$", to_node)) &&
        from_node != to_node &&
        isempty(fixed_field(lines[terminals], 21, 80)) ||
        fail(terminals, "arrester fit requires exactly one fixed BRANCH pair")
    function fields(line, count)
        all(isascii, lines[line]) || fail(line, "arrester fit card must be ASCII")
        values = [fixed_float_value(lines[line], 12 * field - 11, 12 * field)
                  for field in 1:count]
        all(value -> value !== nothing && isfinite(value), values) &&
            isempty(fixed_field(lines[line], 12 * count + 1, 80)) ||
            fail(line, "invalid fixed-column arrester fit operands")
        return Float64[value for value in values]
    end
    segments, phases, error_limit, print_level, reference_voltage, flashover = fields(settings, 6)
    (segments, phases, error_limit, flashover) == (1, 1, 0, 0) &&
        isinteger(print_level) && reference_voltage > 0.0 ||
        fail(settings, "arrester fit requires a single gapless law and positive reference voltage")
    old_rating, new_rating, v_multiplier, i_multiplier, blocks, minimum_current = fields(ratings, 6)
    all(>(0.0), (old_rating, new_rating, v_multiplier, i_multiplier, minimum_current)) &&
        blocks == 1 || fail(ratings, "invalid single-block arrester ratings")
    voltage_scale = new_rating / old_rating * v_multiplier
    isfinite(voltage_scale) && voltage_scale > 0.0 && isfinite(minimum_current * i_multiplier) ||
        fail(ratings, "scaled arrester ratings are outside the finite positive range")
    currents = Float64[]
    voltages = Float64[]
    terminated = false
    for line in (ratings + 1):last_line
        card = lines[line]
        if isempty(strip(card))
            terminated = true
            continue
        end
        _case_sequence_payload_line(deck_tokens(card)) || continue
        terminated && fail(line, "unexpected data after the arrester fit point list")
        current, voltage = fields(line, 2)
        current > (isempty(currents) ? 0.0 : currents[end]) &&
            voltage > (isempty(voltages) ? 0.0 : voltages[end]) ||
            fail(line, "arrester fit requires positive, increasing current and voltage")
        push!(currents, current)
        push!(voltages, voltage)
    end
    terminated && 2 <= length(currents) <= 200 ||
        fail(marker, "arrester fit requires 2 to 200 points followed by a blank card")
    return DeckGaplessArresterFitRequest(
        marker, from_node, to_node, reference_voltage, voltage_scale, i_multiplier,
        minimum_current * i_multiplier, voltages .* voltage_scale, currents .* i_multiplier,
    )
end

function _statistics_tabulation_id(lines, first_line, last_line, source, origins)
    rows = first_line:last_line
    first_payload = findfirst(line -> _case_sequence_payload_line(deck_tokens(lines[line])), rows)
    first_payload === nothing && return nothing
    marker = rows[first_payload]
    uppercase(strip(lines[marker])) == "TABULATE ENERGIZATION RESULTS" || return nothing
    fail(line, reason) = throw(ArgumentError(
        "$(origins === nothing ? "$source:$line" : origins[line]): $reason",
    ))
    settings, identifiers = marker + 1, marker + 2
    identifiers <= last_line || fail(marker, "TABULATE requires settings and a single archive ID")
    all(column -> isempty(fixed_field(lines[settings], column, column+7)) ||
                  fixed_float_value(lines[settings], column, column+7) == 0.0, 1:8:25) &&
        isempty(fixed_field(lines[settings], 33, 80)) ||
        fail(settings, "TABULATE currently supports default statistics settings")
    identifier = fixed_int_value(lines[identifiers], 1, 8)
    identifier !== nothing && 1 <= identifier <= 999 &&
        fixed_int_value(lines[identifiers], 9, 16) == 9999 &&
        isempty(fixed_field(lines[identifiers], 17, 80)) ||
        fail(identifiers, "TABULATE requires one ID in 1:999 followed by 9999")
    for line in (identifiers+1):last_line
        _case_sequence_payload_line(deck_tokens(lines[line])) || continue
        uppercase(strip(lines[line])) == "BLANK CARD ENDING STATISTICS OUTPUT" ||
            fail(line, "TABULATE only supports the implicit statistics report")
    end
    return identifier
end

function _parse_sequence_case(
    lines::Vector{String},
    source::String,
    case_index::Int,
    start_line_no::Int,
    end_line_no::Int,
    sample_fixed_statistics::Bool,
    historical_marti_real_projection::Bool,
    origins,
)
    arrester_fit_request =
        _gapless_arrester_fit_request(lines, start_line_no, end_line_no, source, origins)
    statistics_tabulation_id = _statistics_tabulation_id(lines, start_line_no, end_line_no, source, origins)
    padded = arrester_fit_request === nothing && statistics_tabulation_id === nothing ?
        vcat(fill("", start_line_no - 1), lines[start_line_no:end_line_no]) : String[]
    parsed = _parse_deck_records(
        padded;
        source="$(source)#case$(case_index):$(start_line_no)-$(end_line_no)",
        sample_fixed_statistics,
        historical_marti_real_projection,
    )
    _bind_deck_include_diagnostics!(parsed, origins)
    return DeckExecutableCase(
        case_index, start_line_no, end_line_no, parsed, arrester_fit_request, statistics_tabulation_id,
    )
end

"""
    parse_deck_case_sequence(lines; source="deck", sample_fixed_statistics=false)

Split a physical deck stream at DATAIN lifecycle boundaries, discard aborted
cases, and parse every surviving case with isolated model/state ownership.
"""
function parse_deck_case_sequence(
    lines;
    source::AbstractString="deck",
    sample_fixed_statistics::Bool=false,
    source_path::Union{Nothing,AbstractString}=nothing,
    include_root::Union{Nothing,AbstractString}=nothing,
    historical_marti_real_projection::Bool=false,
)
    physical_lines, origins = _expand_deck_includes(lines, source, source_path, include_root)
    origins = _order_deck_class_cards!(physical_lines, origins, source)
    _apply_deck_card_activity!(physical_lines, origins, source)
    source_text = String(source)
    boundaries = DeckCaseBoundaryRow[]
    cases = DeckExecutableCase[]
    case_start = 0
    case_has_payload = false
    aborted = false
    aborted_case_count = 0
    discarded_card_count = 0
    run_terminated = false
    sampled_branch_candidate = false

    function finish_case!(end_line_no::Int)
        if case_start > 0 && !aborted && case_has_payload && end_line_no >= case_start
            push!(
                cases,
                _parse_sequence_case(
                    physical_lines,
                    source_text,
                    length(cases) + 1,
                    case_start,
                    end_line_no,
                    sample_fixed_statistics,
                    historical_marti_real_projection,
                    origins,
                ),
            )
        end
        return nothing
    end

    for (line_no, line) in enumerate(physical_lines)
        tokens = deck_tokens(line)
        isempty(tokens) && continue
        boundary_kind = _case_sequence_boundary_kind(tokens)

        if aborted
            if boundary_kind == :new_data_case
                aborted = false
                case_start = line_no
                case_has_payload = false
                push!(
                    boundaries,
                    DeckCaseBoundaryRow(
                        line_no,
                        :new_data_case,
                        _case_sequence_raw_text(tokens),
                    ),
                )
            else
                discarded_card_count += 1
                push!(
                    boundaries,
                    DeckCaseBoundaryRow(
                        line_no,
                        :aborted_case_discarded_card,
                        _case_sequence_raw_text(tokens),
                    ),
                )
            end
            continue
        end

        if boundary_kind == :run_termination && length(tokens) == 1 &&
           sampled_branch_candidate && case_start > 0
            # The per-case parser owns section context. Only an ordinary scalar
            # sampled branch can make this otherwise terminal marker nonterminal.
            prefix = _parse_sequence_case(physical_lines, source_text, length(cases) + 1,
                case_start, line_no, sample_fixed_statistics,
                historical_marti_real_projection, origins).parsed
            ends_section = any(prefix.control_cards) do card
                card.line_no == line_no && card.kind in (
                    :fixed_card_branch_section_end,
                    :fixed_card_switch_section_end,
                    :fixed_card_source_section_end,
                    :fixed_card_output_section_end,
                    :fixed_card_plot_section_end,
                )
            end
            if ends_section
                boundary_kind = nothing
            end
        end

        if boundary_kind == :new_data_case
            sampled_branch_candidate = false
            finish_case!(line_no - 1)
            case_start = line_no
            case_has_payload = false
        elseif case_start == 0
            case_start = line_no
        end

        boundary_kind === nothing ||
            push!(
                boundaries,
                DeckCaseBoundaryRow(
                    line_no,
                    boundary_kind,
                    _case_sequence_raw_text(tokens),
                ),
            )

        if boundary_kind == :abort_data_case
            aborted_case_count += 1
            aborted = true
            sampled_branch_candidate = false
            case_has_payload = false
            continue
        end

        case_has_payload |= _case_sequence_payload_line(tokens)
        if startswith(line, "-1") && ncodeunits(line) >= 54
            sampled_branch_candidate |= something(fixed_int_value(fixed_image(line), 53, 54), 0) < 0
        end

        if boundary_kind == :end_data_case
            sampled_branch_candidate = false
            finish_case!(line_no)
            case_start = 0
            case_has_payload = false
            if end_last_data_case_card(tokens)
                run_terminated = true
                break
            end
        elseif boundary_kind == :run_termination
            finish_case!(line_no)
            case_start = 0
            case_has_payload = false
            run_terminated = true
            break
        end
    end

    !aborted && !run_terminated && finish_case!(length(physical_lines))
    return DeckCaseSequence(
        source_text,
        boundaries,
        cases,
        aborted_case_count,
        discarded_card_count,
        run_terminated,
    )
end

function parse_deck_file_sequence(
    path::AbstractString;
    sample_fixed_statistics::Bool=false,
    include_root::Union{Nothing,AbstractString}=nothing,
    historical_marti_real_projection::Bool=false,
)
    return parse_deck_case_sequence(
        readlines(path); source=String(path), source_path=path, sample_fixed_statistics,
        include_root, historical_marti_real_projection,
    )
end
