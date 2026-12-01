mutable struct RationalLineModeCardBuilder
    header_line_no::Int
    detail_line_numbers::Vector{Int}
    from_node::Symbol
    to_node::Symbol
    from_node_index::Int
    to_node_index::Int
    mode_index::Int
    pole_reduction_threshold::Float64
    characteristic_order::Int
    characteristic_direct_term::Float64
    characteristic_residues::Vector{Float64}
    characteristic_poles::Vector{Float64}
    propagation_order::Int
    travel_time_s::Float64
    propagation_residues::Vector{Float64}
    propagation_poles::Vector{Float64}
end

mutable struct RationalLineCardParseState
    phase_count::Int
    model_kind::Int
    historical_marti_real_projection::Bool
    modes::Vector{DeckRationalLineModeRow}
    marti_modes::Vector{DeckSemlyenModeRow}
    current_mode::Union{Nothing,RationalLineModeCardBuilder}
    stage::Symbol
    transform_row::Int
    transform_row_real_values::Vector{Float64}
    transform_row_imaginary_values::Vector{Float64}
    transform_real_values::Vector{Float64}
    transform_imaginary_values::Vector{Float64}
    transform_line_numbers::Vector{Int}
end

function _rational_line_fixed_integer(image::AbstractString, first::Int, last::Int)
    value = strip(rpad(String(image), last)[first:last])
    isempty(value) && return 0
    return tryparse(Int, value)
end

function rational_frequency_line_header_card(
    line::AbstractString;
    require_phase_count::Bool=true,
)
    image = rpad(String(line), 80)
    mode_type = _rational_line_fixed_integer(image, 1, 2)
    model_kind = _rational_line_fixed_integer(image, 53, 54)
    phase_count = _rational_line_fixed_integer(image, 55, 56)
    mode_type !== nothing && mode_type < 0 || return false
    (model_kind == -2 || (model_kind == -4 && phase_count !== nothing && phase_count > 0)) ||
        return false
    return !require_phase_count ||
        (mode_type == -1 && phase_count !== nothing && phase_count > 0)
end

function _rational_line_mode_builder!(
    result::DeckParseResult,
    line::AbstractString,
    line_no::Int,
    phase_count::Int,
    expected_mode::Int,
    model_kind::Int,
)
    rational_frequency_line_header_card(line; require_phase_count = false) ||
        throw(ArgumentError("expected a rational frequency-dependent line mode header"))
    image = rpad(String(line), 80)
    _rational_line_fixed_integer(image, 53, 54) == model_kind ||
        throw(ArgumentError("rational line modes mix incompatible header types"))
    if model_kind == -4
        _rational_line_fixed_integer(image, 57, 58) == 1 ||
            throw(ArgumentError("historical JMARTI requires the constant real transformation card form"))
    end
    mode_index = -something(_rational_line_fixed_integer(image, 1, 2), 0)
    mode_index == expected_mode || throw(ArgumentError(
        "rational frequency-dependent line modes must be ordered 1:$phase_count",
    ))
    declared_phase_count = something(_rational_line_fixed_integer(image, 55, 56), 0)
    if expected_mode == 1
        declared_phase_count == phase_count || throw(ArgumentError(
            "first rational line mode must declare the group phase count",
        ))
    elseif declared_phase_count != 0 && declared_phase_count != phase_count
        throw(ArgumentError("rational line mode phase counts do not match"))
    end
    from_node, from_index = _semlyen_node!(result, _semlyen_field(image, 3, 8))
    to_node, to_index = _semlyen_node!(result, _semlyen_field(image, 9, 14))
    pole_reduction_threshold = something(_semlyen_header_float(image, 33, 38), NaN)
    isfinite(pole_reduction_threshold) && pole_reduction_threshold >= 0.0 ||
        throw(ArgumentError("rational line pole-reduction threshold must be nonnegative"))
    return RationalLineModeCardBuilder(
        line_no,
        Int[],
        from_node,
        to_node,
        from_index,
        to_index,
        mode_index,
        pole_reduction_threshold,
        0,
        NaN,
        Float64[],
        Float64[],
        0,
        NaN,
        Float64[],
        Float64[],
    )
end

function start_rational_frequency_line_parse!(
    result::DeckParseResult,
    line::AbstractString,
    line_no::Int;
    historical_marti_real_projection::Bool=false,
)
    try
        image = rpad(String(line), 80)
        phase_count = something(_rational_line_fixed_integer(image, 55, 56), 0)
        1 <= phase_count <= 18 || throw(ArgumentError(
            "rational frequency-dependent line phase count must be in 1:18",
        ))
        kind = _rational_line_fixed_integer(image, 53, 54)
        kind == -4 && phase_count != 3 && throw(ArgumentError(
            "historical JMARTI currently requires three active phases",
        ))
        builder = _rational_line_mode_builder!(result, image, line_no, phase_count, 1, kind)
        record_card!(result, :marti_frequency_dependent_line_header)
        return RationalLineCardParseState(
            phase_count,
            kind,
            historical_marti_real_projection,
            DeckRationalLineModeRow[],
            DeckSemlyenModeRow[],
            builder,
            :characteristic_header,
            1,
            Float64[],
            Float64[],
            Float64[],
            Float64[],
            Int[],
        )
    catch err
        add_issue!(result.validation, invalid_value("line $line_no", sprint(showerror, err)))
        return nothing
    end
end

function _rational_line_order_and_value(line::AbstractString, label::AbstractString)
    image = rpad(String(line), 40)
    order_text = strip(image[1:8])
    value_text = replace(strip(image[9:40]), 'D' => 'E', 'd' => 'e')
    order = tryparse(Int, order_text)
    value = tryparse(Float64, value_text)
    order !== nothing && order >= 0 ||
        throw(ArgumentError("$label order must be a nonnegative integer"))
    value !== nothing && isfinite(value) ||
        throw(ArgumentError("$label value must be finite"))
    return order, value
end

function _append_exact_rational_values!(
    destination::Vector{Float64},
    line::AbstractString,
    expected_count::Int,
    label::AbstractString,
)
    values = _semlyen_numeric_values(line)
    isempty(values) && throw(ArgumentError("expected numeric $label values"))
    append!(destination, values)
    length(destination) <= expected_count ||
        throw(ArgumentError("too many $label values"))
    return length(destination) == expected_count
end

_historical_marti_has_marked_pair(table) =
    any(>=(1.0e14), table.poles) || any(residue -> abs(residue) >= 1.0e13, table.residues)

function _historical_marti_projected_pair(state, builder, characteristic, propagation)
    state.historical_marti_real_projection || throw(ArgumentError(
        "historical JMARTI complex pole encodings are unsupported without explicit real-projection replay",
    ))
    _historical_marti_has_marked_pair(characteristic) && throw(ArgumentError(
        "historical JMARTI real-projection replay requires real characteristic-admittance poles",
    ))
    builder.pole_reduction_threshold == 0.0 || throw(ArgumentError(
        "historical JMARTI real-projection replay requires PDT0=0 in the marked propagation mode",
    ))
    # The source compares stored residues and poles to widened default REAL
    # literals. The encoded pair occupies two leading slots in the admitted form.
    residues, poles = propagation.residues, propagation.poles
    marker = Float64(1.0f13)
    length(poles) >= 2 && all(>=(Float64(1.0f14)), view(poles, 1:2)) &&
        all(residue -> abs(residue) >= marker, view(residues, 1:2)) &&
        !_historical_marti_has_marked_pair((
            poles=view(poles, 3:length(poles)), residues=view(residues, 3:length(residues)),
        )) || throw(ArgumentError(
            "historical JMARTI real-projection replay requires one leading marked A1 pair",
        ))
    scale = Float64(1.0f15)
    return SemlyenRationalTerm(
        complex(poles[1], poles[2]) / scale,
        complex(residues[1], residues[2]) / scale;
        conjugate_pair=true,
    )
end

function _finish_rational_line_mode!(
    result::DeckParseResult,
    state::RationalLineCardParseState,
)
    builder = something(state.current_mode)
    characteristic_cards = PoleResidueTransfer(
        builder.characteristic_direct_term,
        builder.characteristic_residues,
        builder.characteristic_poles,
    )
    propagation_cards = PoleResidueTransfer(
        0.0,
        builder.propagation_residues,
        builder.propagation_poles,
    )
    timestep_s = deck_fixed_time_horizon_options(result).dt_s
    projected_pair = nothing
    if state.model_kind == -4
        builder.travel_time_s > timestep_s ||
            throw(ArgumentError("historical JMARTI travel time must exceed the timestep"))
        if _historical_marti_has_marked_pair(characteristic_cards) ||
           _historical_marti_has_marked_pair(propagation_cards)
            projected_pair = _historical_marti_projected_pair(
                state, builder, characteristic_cards, propagation_cards,
            )
            propagation_cards = PoleResidueTransfer(
                0.0, propagation_cards.residues[3:end], propagation_cards.poles[3:end],
            )
        end
    end
    characteristic_reduction = pole_residue_transfer_for_timestep(
        characteristic_cards,
        timestep_s,
        builder.pole_reduction_threshold;
        preserve_pole_order = state.model_kind == -4,
    )
    propagation_reduction = pole_residue_transfer_for_timestep(
        propagation_cards,
        timestep_s,
        builder.pole_reduction_threshold;
        preserve_pole_order = state.model_kind == -4,
    )
    if state.model_kind == -4
        parameters = historical_marti_mode_parameters(
            characteristic_reduction.response, propagation_reduction.response,
            builder.travel_time_s, _deck_nominal_steady_state_frequency_hz(result);
            projected_pair, timestep_s,
        )
        push!(state.marti_modes, DeckSemlyenModeRow(
            builder.header_line_no, copy(builder.detail_line_numbers),
            builder.from_node, builder.to_node, builder.from_node_index, builder.to_node_index,
            builder.mode_index, parameters,
        ))
        state.current_mode = nothing
        state.stage = length(state.marti_modes) == state.phase_count ? :marti_transform_header : :mode_header
        record_card!(result, :historical_marti_line_mode)
        return state
    end
    conversion = rational_frequency_dependent_mode_parameters(
        characteristic_reduction.response,
        propagation_reduction.response,
        builder.travel_time_s,
        _deck_nominal_steady_state_frequency_hz(result),
    )
    push!(
        state.modes,
        DeckRationalLineModeRow(
            builder.header_line_no,
            copy(builder.detail_line_numbers),
            builder.from_node,
            builder.to_node,
            builder.from_node_index,
            builder.to_node_index,
            builder.mode_index,
            conversion,
            characteristic_reduction,
            propagation_reduction,
        ),
    )
    record_card!(result, :marti_frequency_dependent_line_mode)
    state.current_mode = nothing
    state.stage = length(state.modes) == state.phase_count ? :transform_real : :mode_header
    return state
end

function _rational_line_transform_matrix(state::RationalLineCardParseState)
    expected = state.phase_count^2
    length(state.transform_real_values) == expected &&
        length(state.transform_imaginary_values) == expected ||
        throw(ArgumentError("rational line complex modal transform has the wrong value count"))
    values = complex.(state.transform_real_values, state.transform_imaginary_values)
    return Matrix(transpose(reshape(values, state.phase_count, state.phase_count)))
end

function _finish_rational_line_group!(
    result::DeckParseResult,
    state::RationalLineCardParseState,
)
    voltage_transform = _rational_line_transform_matrix(state)
    current_transform = inv(transpose(voltage_transform))
    parameters = [mode.conversion.parameters for mode in state.modes]
    semlyen_line_physical_checks(
        parameters,
        voltage_transform,
        current_transform;
        inactive_phase_indices = [
            index for index in eachindex(state.modes)
            if state.modes[index].from_node_index == 0 &&
                state.modes[index].to_node_index == 0
        ],
    )
    push!(
        result.rational_frequency_line_groups,
        DeckRationalLineGroupRow(
            Symbol(
                "rational_frequency_line_",
                length(result.rational_frequency_line_groups) + 1,
            ),
            state.phase_count,
            copy(state.modes),
            voltage_transform,
            current_transform,
            copy(state.transform_line_numbers),
            :marti_pole_residue_cards,
        ),
    )
    record_card!(result, :marti_frequency_dependent_line_group)
    return nothing
end

function _parse_rational_line_transform!(
    result::DeckParseResult,
    state::RationalLineCardParseState,
    line::AbstractString,
    line_no::Int,
)
    values = _semlyen_numeric_values(line)
    isempty(values) && throw(ArgumentError("expected rational line modal-transform values"))
    destination = state.stage == :transform_real ?
        state.transform_row_real_values : state.transform_row_imaginary_values
    append!(destination, values)
    length(destination) <= state.phase_count ||
        throw(ArgumentError("too many rational line modal-transform row values"))
    push!(state.transform_line_numbers, line_no)
    length(destination) < state.phase_count && return state
    if state.stage == :transform_real
        append!(state.transform_real_values, destination)
        empty!(destination)
        state.stage = :transform_imaginary
        return state
    end
    append!(state.transform_imaginary_values, destination)
    empty!(destination)
    if state.transform_row == state.phase_count
        return _finish_rational_line_group!(result, state)
    end
    state.transform_row += 1
    state.stage = :transform_real
    return state
end

function _parse_historical_marti_transform!(result, state, line, line_no)
    push!(state.transform_line_numbers, line_no)
    if state.stage == :marti_transform_header
        order, value = _rational_line_order_and_value(line, "JMARTI transform")
        order == 1 || throw(ArgumentError("historical JMARTI transform entries must be constant"))
        push!(state.transform_real_values, value)
        state.stage = :marti_transform_residue
    elseif state.stage == :marti_transform_residue
        values = _semlyen_numeric_values(line)
        values == [0.0] || throw(ArgumentError("historical JMARTI transform residues must be zero"))
        state.stage = :marti_transform_pole
    else
        values = _semlyen_numeric_values(line)
        length(values) == 1 && isfinite(only(values)) && only(values) > 0 ||
            throw(ArgumentError("invalid historical JMARTI transform pole"))
        if length(state.transform_real_values) == state.phase_count^2
            from_nodes = getfield.(state.marti_modes, :from_node_index)
            to_nodes = getfield.(state.marti_modes, :to_node_index)
            all(>(0), vcat(from_nodes, to_nodes)) && allunique(vcat(from_nodes, to_nodes)) ||
                throw(ArgumentError("historical JMARTI requires six distinct active terminals"))
            count(term -> term.conjugate_pair,
                  Iterators.flatten(row.parameters.propagation_terms for row in state.marti_modes)) <= 1 ||
                throw(ArgumentError("historical JMARTI real-projection replay supports one marked pair per line"))
            transform = reshape(copy(state.transform_real_values), state.phase_count, state.phase_count)
            model = historical_marti_line(
                from_nodes, to_nodes, getfield.(state.marti_modes, :parameters),
                transform, deck_fixed_time_horizon_options(result).dt_s,
            )
            record_card!(result, :historical_marti_line_group)
            push!(result.elements, model)
            push!(result.element_line_numbers, first(state.marti_modes).header_line_no)
            push!(result.element_names, Symbol("historical_marti_", result.card_counts[:historical_marti_line_group]))
            return nothing
        end
        state.stage = :marti_transform_header
    end
    return state
end

function parse_rational_frequency_line_card!(
    result::DeckParseResult,
    state::RationalLineCardParseState,
    line::AbstractString,
    line_no::Int,
)
    try
        if state.stage == :mode_header
            next_mode = length(state.modes) + length(state.marti_modes) + 1
            state.current_mode = _rational_line_mode_builder!(
                result,
                line,
                line_no,
                state.phase_count,
                next_mode,
                state.model_kind,
            )
            state.stage = :characteristic_header
            record_card!(result, :marti_frequency_dependent_line_header)
            return state
        elseif state.stage in (:transform_real, :transform_imaginary)
            return _parse_rational_line_transform!(result, state, line, line_no)
        elseif state.stage in (:marti_transform_header, :marti_transform_residue, :marti_transform_pole)
            return _parse_historical_marti_transform!(result, state, line, line_no)
        end

        builder = something(state.current_mode)
        push!(builder.detail_line_numbers, line_no)
        characteristic = state.model_kind == -4 ? "characteristic admittance" : "characteristic impedance"
        if state.stage == :characteristic_header
            order, infinity_value = _rational_line_order_and_value(
                line,
                characteristic,
            )
            builder.characteristic_order = order
            builder.characteristic_direct_term = infinity_value
            state.stage = order == 0 ? :propagation_header : :characteristic_residues
        elseif state.stage == :characteristic_residues
            _append_exact_rational_values!(
                builder.characteristic_residues,
                line,
                builder.characteristic_order,
                "$characteristic residue",
            ) && (state.stage = :characteristic_poles)
        elseif state.stage == :characteristic_poles
            _append_exact_rational_values!(
                builder.characteristic_poles,
                line,
                builder.characteristic_order,
                "$characteristic pole",
            ) && (state.stage = :propagation_header)
        elseif state.stage == :propagation_header
            order, delay = _rational_line_order_and_value(line, "propagation")
            builder.propagation_order = order
            builder.travel_time_s = delay
            state.stage = order == 0 ? :finish_mode : :propagation_residues
        elseif state.stage == :propagation_residues
            _append_exact_rational_values!(
                builder.propagation_residues,
                line,
                builder.propagation_order,
                "propagation residue",
            ) && (state.stage = :propagation_poles)
        elseif state.stage == :propagation_poles
            _append_exact_rational_values!(
                builder.propagation_poles,
                line,
                builder.propagation_order,
                "propagation pole",
            ) && (state.stage = :finish_mode)
        end
        state.stage == :finish_mode && _finish_rational_line_mode!(result, state)
        return state
    catch err
        add_issue!(result.validation, invalid_value("line $line_no", sprint(showerror, err)))
        return nothing
    end
end

function deck_rational_frequency_line_elements(result::DeckParseResult, timestep_s::Real)
    return SemlyenFrequencyDependentLine[
        semlyen_frequency_dependent_line(
            getfield.(group.modes, :from_node_index),
            getfield.(group.modes, :to_node_index),
            [mode.conversion.parameters for mode in group.modes],
            group.voltage_modal_to_phase,
            group.current_modal_to_phase,
            timestep_s,
        )
        for group in result.rational_frequency_line_groups
    ]
end

deck_rational_frequency_line_element_names(result::DeckParseResult) =
    getfield.(result.rational_frequency_line_groups, :name)
