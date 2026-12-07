const EMT_STATISTICS_ARCHIVE_SCHEMA = "aimora.emt_statistics.v1"

struct EMTArchivedPeakChannel
    quantity::Symbol
    endpoints::Vector{Symbol}
    unit::String
    base_si::Float64
    signed_peaks_si::Vector{Float64}
end

struct EMTStatisticsArchiveReport
    identifier::Int
    schedules::Vector{EMTSwitchEventSchedule}
    channels::Vector{EMTArchivedPeakChannel}
    voltage_distributions::Vector{EMTPeakVoltageDistribution}
    current_distributions::Vector{EMTPeakCurrentDistribution}
end

function _statistics_salvage_id(parsed)
    requests = filter(row -> row.request_kind === :statistics_output_salvage,
                      DeckParser.deck_study_option_request_rows(parsed))
    isempty(requests) && return nothing
    length(requests) == 1 || throw(ArgumentError("expected exactly one SOS archive ID"))
    request = only(requests)
    return only(request.integer_values)
end

function _validate_statistics_salvage_scope(parsed, energizations)
    options = _fixed_peak_distribution_limits(parsed)
    default_options = (increment=0.05, limit=201, adaptive=false)
    energizations < 0 && _implicit_fixed_statistics_requested(parsed) && options == default_options ||
        throw(ArgumentError("SOS requires negative-NENERG SYSTEMATIC and the default implicit peak report"))
    return nothing
end

function _statistics_archive_path(directory, identifier)
    1 <= identifier <= 999 || throw(ArgumentError("statistics archive ID must be in 1:999"))
    directory === nothing && throw(ArgumentError("statistics archive requires a caller-supplied directory"))
    isdir(directory) || throw(ArgumentError("statistics archive directory does not exist: $directory"))
    return joinpath(directory, @sprintf("emt-statistics-%03d.toml", identifier))
end

_statistics_channel_identity(channel::EMTArchivedPeakChannel) =
    join((String(channel.quantity), String.(channel.endpoints)...), ":")

function _archived_peak_channels(result::EMTEnsembleResult)
    isempty(result.peak_power_energy_distributions) ||
        throw(ArgumentError("statistics archive currently supports voltage and current reports"))
    channels = EMTArchivedPeakChannel[]
    for distribution in result.peak_voltage_distributions
        if length(distribution.nodes) == 1
            push!(channels, EMTArchivedPeakChannel(
                :node_voltage, copy(distribution.nodes), "V", distribution.base_voltage_v,
                copy(distribution.signed_peak_samples_v),
            ))
        elseif length(distribution.branches) == 1
            push!(channels, EMTArchivedPeakChannel(
                :branch_voltage, collect(only(distribution.branches)), "V", distribution.base_voltage_v,
                copy(distribution.signed_peak_samples_v),
            ))
        end
    end
    for distribution in result.peak_current_distributions
        length(distribution.branches) == 1 || continue
        push!(channels, EMTArchivedPeakChannel(
            :branch_current, collect(only(distribution.branches)), "A", distribution.base_current_a,
            copy(distribution.signed_peak_samples_a),
        ))
    end
    return channels
end

function _statistics_archive_data(identifier, schedules, channels, options)
    return Dict(
        "schema" => EMT_STATISTICS_ARCHIVE_SCHEMA,
        "identifier" => identifier,
        "realization_count" => length(schedules),
        "switch_order" => String.(first(schedules).switch_names),
        "channel_order" => _statistics_channel_identity.(channels),
        "bin_increment" => options.increment,
        "bin_limit" => options.limit,
        "realizations" => [
            Dict("ordinal" => schedule.energization_index, "command_close_s" => schedule.event_times_s)
            for schedule in schedules
        ],
        "channels" => [
            Dict(
                "ordinal" => index, "quantity" => String(channel.quantity),
                "endpoints" => String.(channel.endpoints), "unit" => channel.unit,
                "base_si" => channel.base_si, "signed_peaks_si" => channel.signed_peaks_si,
            )
            for (index, channel) in enumerate(channels)
        ],
    )
end

function _statistics_archive_report(identifier, schedules, channels, options)
    voltage = EMTPeakVoltageDistribution[]
    current = EMTPeakCurrentDistribution[]
    for quantity in (:node_voltage, :branch_voltage, :branch_current)
        members = filter(channel -> channel.quantity === quantity, channels)
        isempty(members) && continue
        base = first(members).base_si
        all(channel -> channel.base_si == base, members) ||
            throw(ArgumentError("statistics archive has incompatible bases within a report group"))
        samples = getfield.(members, :signed_peaks_si)
        function append_distribution(group, values)
            bins = _peak_distribution_bins(values, base, options.increment, options.limit, quantity)
            if quantity === :node_voltage
                nodes = [only(channel.endpoints) for channel in group]
                push!(voltage, EMTPeakVoltageDistribution(nodes, base, values, bins...))
            else
                branches = [(channel.endpoints[1], channel.endpoints[2]) for channel in group]
                if quantity === :branch_voltage
                    push!(voltage, EMTPeakVoltageDistribution(Symbol[], base, values, bins..., branches))
                else
                    push!(current, EMTPeakCurrentDistribution(branches, base, values, bins...))
                end
            end
        end
        for (member, values) in zip(members, samples)
            append_distribution([member], values)
        end
        if length(members) > 1
            aggregate = reduce((left, right) ->
                map((x, y) -> abs(y) > abs(x) ? y : x, left, right), samples)
            append_distribution(members, aggregate)
        end
    end
    return EMTStatisticsArchiveReport(identifier, schedules, channels, voltage, current)
end

function _decode_statistics_archive(data, identifier)
    invalid(detail) = throw(ArgumentError("invalid statistics archive $identifier: $detail"))
    get(data, "schema", nothing) == EMT_STATISTICS_ARCHIVE_SCHEMA || invalid("unsupported schema")
    saved_id = get(data, "identifier", nothing)
    saved_id isa Integer && saved_id == identifier || invalid("identifier mismatch")
    count = get(data, "realization_count", nothing)
    count isa Int && count > 0 || invalid("invalid realization count")
    names = get(data, "switch_order", nothing)
    names isa Vector && 1 <= length(names) <= 10 && all(name -> name isa String && !isempty(name), names) &&
        allunique(names) || invalid("invalid switch membership")
    raw_runs = get(data, "realizations", nothing)
    raw_runs isa Vector && length(raw_runs) == count || invalid("missing realizations")
    schedules = EMTSwitchEventSchedule[]
    for (index, run) in enumerate(raw_runs)
        run isa Dict && get(run, "ordinal", nothing) === index || invalid("realization order mismatch")
        times = get(run, "command_close_s", nothing)
        times isa Vector && length(times) == length(names) &&
            all(t -> t isa Real && isfinite(t) && t >= 0.0, times) || invalid("missing or invalid command clocks")
        push!(schedules, EMTSwitchEventSchedule(index, Symbol.(names), fill(:close, length(names)), Float64.(times), true))
    end
    raw_channels = get(data, "channels", nothing)
    order = get(data, "channel_order", nothing)
    raw_channels isa Vector && order isa Vector && !isempty(order) &&
        length(raw_channels) == length(order) && allunique(order) || invalid("missing or duplicate channels")
    channels = EMTArchivedPeakChannel[]
    for (index, channel) in enumerate(raw_channels)
        channel isa Dict && get(channel, "ordinal", nothing) === index || invalid("channel order mismatch")
        quantity = get(channel, "quantity", nothing)
        quantity in ("node_voltage", "branch_voltage", "branch_current") || invalid("unknown channel quantity")
        endpoints = get(channel, "endpoints", nothing)
        endpoints isa Vector && length(endpoints) == (quantity == "node_voltage" ? 1 : 2) &&
            all(name -> name isa String && !isempty(name), endpoints) || invalid("invalid channel identity")
        unit = get(channel, "unit", nothing)
        unit == (quantity == "branch_current" ? "A" : "V") || invalid("invalid channel units")
        base = get(channel, "base_si", nothing)
        base isa Real && isfinite(base) && base > 0.0 || invalid("invalid channel base")
        peaks = get(channel, "signed_peaks_si", nothing)
        peaks isa Vector && length(peaks) == count &&
            all(value -> value isa Real && isfinite(value), peaks) || invalid("missing or invalid signed peak")
        item = EMTArchivedPeakChannel(Symbol(quantity), Symbol.(endpoints), unit, Float64(base), Float64.(peaks))
        _statistics_channel_identity(item) == order[index] || invalid("channel identity or order mismatch")
        push!(channels, item)
    end
    increment = get(data, "bin_increment", nothing)
    limit = get(data, "bin_limit", nothing)
    increment isa Real && isfinite(increment) && increment > 0.0 &&
        limit isa Int && 1 <= limit <= 100_000 || invalid("invalid supported bin range")
    return _statistics_archive_report(identifier, schedules, channels, (increment=increment, limit=limit))
end

function _write_statistics_archive(path, identifier, parsed, result::EMTEnsembleResult)
    result.physical_checks_passed || throw(ArgumentError("SOS requires a complete qualified ensemble"))
    options = _fixed_peak_distribution_limits(parsed)
    channels = _archived_peak_channels(result)
    schedules = result.schedules
    all(schedule -> schedule.switch_names == first(schedules).switch_names &&
                    all(==(:close), schedule.events), schedules) ||
        throw(ArgumentError("statistics archive requires fixed ordered SYSTEMATIC close commands"))
    data = _statistics_archive_data(identifier, schedules, channels, options)
    report = _decode_statistics_archive(data, identifier)
    mktemp(dirname(path)) do temporary, io
        TOML.print(io, data; sorted=true)
        close(io)
        # A link publishes the complete file without replacing an existing ID.
        hardlink(temporary, path)
    end
    return report
end

function _read_statistics_archive(path, identifier)
    isfile(path) || throw(ArgumentError("statistics archive $identifier is missing"))
    return _decode_statistics_archive(TOML.parsefile(path), identifier)
end
