const _DECK_INCLUDE_CARD = r"^\s*\$INCLUDE(?:[\s,]|$)"i
const _DECK_INCLUDE_QUALIFIER = r"^\s*\$(?:PREFIX|SUFFIX)(?:[\s,]|$)"i
const _DECK_INCLUDE_UNSUPPORTED_CARD = r"^\s*\$(?:LEVEL|DUMMY)(?:[\s,]|$)"i

using ..ValidationCore: ValidationIssue

mutable struct _DeckIncludeQualifiers
    entry_directory::String
    prefix::String
    suffix::String
end

function _include_pointer_row(line::String, location::String)
    isascii(line) || throw(ArgumentError("$location: include pointer cards must be ASCII"))
    values = Int[]
    for first_column in 5:3:77
        field = fixed_field(line, first_column, first_column + 2)
        value = isempty(field) ? 0 : tryparse(Int, field)
        value === nothing && throw(ArgumentError("$location: invalid include pointer field"))
        push!(values, value)
    end
    return values
end

function _include_pointer_vectors(cards::Vector{String}, site::String, file::String)
    # DATAIN stores five fixed I3 vectors, each with 25 entries per record.
    card_numbers = Int[]
    for row in 1:min(8, length(cards))
        values = _include_pointer_row(cards[row], "$site -> $file:$row")
        sentinel = findfirst(iszero, values)
        if sentinel !== nothing
            append!(card_numbers, values[1:(sentinel - 1)])
            break
        end
        append!(card_numbers, values)
    end
    count = length(card_numbers)
    rows_per_vector = cld(count, 25)
    0 < count <= 199 && issorted(card_numbers) && first(card_numbers) > 0 &&
        length(cards) >= 5 * rows_per_vector || throw(ArgumentError(
            "$site -> $file: invalid or incomplete include pointer vectors",
        ))
    vectors = [card_numbers]
    for vector_index in 1:4
        values = Int[]
        for row in (vector_index * rows_per_vector + 1):((vector_index + 1) * rows_per_vector)
            append!(values, _include_pointer_row(cards[row], "$site -> $file:$row"))
        end
        push!(vectors, values[1:count])
    end
    return zip(vectors...), 5 * rows_per_vector
end

function _substitute_deck_include_arguments!(
    cards::Vector{String}, arguments, site::String, file::String,
)
    isempty(arguments) && return 0
    length(arguments) <= 10 || throw(ArgumentError("$site: too many include arguments"))
    pointers, header_count = _include_pointer_vectors(cards, site, file)
    data_rows = Int[]
    for row in (header_count + 1):length(cards)
        startswith(cards[row], "\$EOF") && break
        startswith(cards[row], "C") || push!(data_rows, row)
    end
    for (card_number, index, start, stop, text_flag) in pointers
        card_number <= length(data_rows) || throw(ArgumentError(
            "$site -> $file: include argument refers to missing data card $card_number",
        ))
        row = data_rows[card_number]
        location = "$site -> $file:$row"
        1 <= index <= length(arguments) || throw(ArgumentError(
            "$location: unsupported or missing include argument $index",
        ))
        1 <= start <= stop <= 80 && text_flag in (0, 1) || throw(ArgumentError(
            "$location: invalid include substitution columns or text flag",
        ))
        argument = replace(arguments[index], '#' => ' ')
        width = stop - start + 1
        isascii(cards[row]) && isascii(argument) && length(argument) <= min(20, width) &&
            (text_flag == 0 || length(argument) == width) || throw(ArgumentError(
                "$location: include argument $index does not fit columns $start:$stop",
            ))
        card = rpad(cards[row], stop)
        cards[row] = card[1:(start - 1)] * lpad(argument, width) * card[(stop + 1):end]
    end
    return header_count
end

function _has_later_include_in_case(cards::Vector{String}, row::Int)
    for index in (row + 1):length(cards)
        card = cards[index]
        if startswith(card, "\$EOF") || begin_new_data_case_card(deck_tokens(card))
            return false
        end
        occursin(_DECK_INCLUDE_CARD, card) && return true
    end
    return false
end

function _collect_deck_include_cards!(
    expanded::Vector{String}, origins::Vector{String}, cards::Vector{String},
    root::String, file::String, site::String, stack::Set{String}, qualifiers::_DeckIncludeQualifiers;
    arguments=String[],
    qualifier_changes_allowed::Bool=true,
)
    header_count = _substitute_deck_include_arguments!(cards, arguments, site, file)
    saw_include = false
    for row in (header_count + 1):length(cards)
        card = cards[row]
        location = isempty(site) ? "$file:$row" : "$site -> $file:$row"
        if !isempty(site)
            startswith(card, "\$EOF") && break
            occursin(r"^C[0-9]", card) && continue # DATAIN's default comment level is −1.
        end
        occursin(_DECK_INCLUDE_UNSUPPORTED_CARD, card) && throw(ArgumentError(
            "$location: unsupported DATAIN include directive",
        ))
        if occursin(_DECK_INCLUDE_QUALIFIER, card)
            qualifier_changes_allowed && !saw_include || throw(ArgumentError(
                "$location: DATAIN qualifier changes with preceding or pending sibling includes are unsupported",
            ))
            fields = deck_tokens(card)
            length(fields) == 2 || throw(ArgumentError(
                "$location: DATAIN filename qualifier requires exactly one nonblank value",
            ))
            if uppercase(fields[1]) == "\$PREFIX"
                qualifiers.prefix = fields[2]
            else
                qualifiers.suffix = fields[2]
            end
        elseif occursin(_DECK_INCLUDE_CARD, card)
            fields = deck_tokens(card)
            length(fields) >= 2 || throw(ArgumentError("$location: missing include filename"))
            !isabspath(fields[2]) || throw(ArgumentError("$location: include filename must be relative"))
            name = qualifiers.prefix * fields[2] * qualifiers.suffix
            !isabspath(name) || throw(ArgumentError("$location: qualified include filename must be relative"))
            qualified = !isempty(qualifiers.prefix) || !isempty(qualifiers.suffix)
            directory = qualified ? qualifiers.entry_directory : dirname(file)
            path = joinpath(directory, name)
            isfile(path) || throw(ArgumentError("$location: include file does not exist: $path"))
            included = realpath(path)
            relative = relpath(included, root)
            !isabspath(relative) && first(splitpath(relative)) != ".." || throw(ArgumentError(
                "$location: include file is outside the deck root: $included",
            ))
            included in stack && throw(ArgumentError("$location: recursive include of $included"))
            push!(stack, included)
            _collect_deck_include_cards!(
                expanded, origins, readlines(included), root, included, location, stack, qualifiers;
                arguments=fields[3:end],
                qualifier_changes_allowed=qualifier_changes_allowed && !_has_later_include_in_case(cards, row),
            )
            delete!(stack, included)
            saw_include = true
        else
            push!(expanded, card)
            push!(origins, location)
            if saw_include && begin_new_data_case_card(deck_tokens(card))
                saw_include = false
            end
        end
    end
    return nothing
end

function _expand_deck_includes(lines, source, source_path, include_root)
    cards = String.(collect(lines))
    index = findfirst(card -> occursin(_DECK_INCLUDE_CARD, card), cards)
    index === nothing && return cards, nothing
    root = include_root === nothing && source_path !== nothing ? dirname(abspath(source_path)) : include_root
    root !== nothing && isdir(root) || throw(ArgumentError(
        "$source:$index: a deck include requires a source path or an existing include_root",
    ))
    root = realpath(root)
    file = source_path === nothing ? joinpath(root, basename(source)) : abspath(source_path)
    stack = isfile(file) ? Set([realpath(file)]) : Set{String}()
    expanded, origins = String[], String[]
    qualifiers = _DeckIncludeQualifiers(dirname(file), "", "")
    _collect_deck_include_cards!(expanded, origins, cards, root, file, "", stack, qualifiers)
    return expanded, origins
end

function _bind_deck_include_diagnostics!(result, origins)
    origins === nothing && return result
    for (index, issue) in pairs(result.validation.issues)
        line = match(r"^line ([0-9]+)$", issue.subject)
        line === nothing && continue
        row = parse(Int, line.captures[1])
        1 <= row <= length(origins) || continue
        result.validation.issues[index] = ValidationIssue(
            issue.code, issue.severity, issue.kind, origins[row], issue.message, issue.context,
        )
    end
    return result
end
