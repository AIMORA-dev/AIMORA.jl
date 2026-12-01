using Random
using Statistics

export EMTSwitchTimingRule,
       EMTSwitchEventSchedule,
       EMTSwitchPairClockDistribution,
       EMTDistributionFit,
       EMTEnsembleRunResult,
       EMTEnsembleChannelStatistics,
       EMTEnsembleResult,
       EMTPeakVoltageDistribution,
       EMTPeakCurrentDistribution,
       EMTPeakPowerEnergyDistribution,
       emt_switch_schedules,
       run_deck_emt_ensemble

struct EMTSwitchTimingRule
    switch_name::Symbol
    event::Symbol
    mode::Symbol
    center_time_s::Union{Nothing,Float64}
    spread_s::Float64
    dependency_switch::Union{Nothing,Symbol}
    dependency_event::Symbol
    dependency_delay_s::Float64

    function EMTSwitchTimingRule(
        switch_name,
        event::Symbol;
        mode::Symbol = :fixed,
        center_time_s::Union{Nothing,Real} = nothing,
        spread_s::Real = 0.0,
        dependency_switch = nothing,
        dependency_event::Symbol = :close,
        dependency_delay_s::Real = 0.0,
    )
        name = Symbol(switch_name)
        isempty(String(name)) &&
            throw(ArgumentError("ensemble switch name must not be empty"))
        event in (:close, :open) ||
            throw(ArgumentError("ensemble switch event must be close or open"))
        mode in (:fixed, :normal, :uniform, :systematic, :dependent) ||
            throw(ArgumentError("unsupported ensemble switch timing mode $mode"))
        center = center_time_s === nothing ?
            nothing : Float64(center_time_s)
        center === nothing ||
            (isfinite(center) && center >= 0.0) ||
            throw(ArgumentError("ensemble switch center time must be finite and nonnegative"))
        spread = Float64(spread_s)
        isfinite(spread) && spread >= 0.0 ||
            throw(ArgumentError("ensemble switch spread must be finite and nonnegative"))
        dependency = dependency_switch === nothing ?
            nothing : Symbol(dependency_switch)
        dependency_event in (:close, :open) ||
            throw(ArgumentError("ensemble dependency event must be close or open"))
        delay = Float64(dependency_delay_s)
        isfinite(delay) ||
            throw(ArgumentError("ensemble dependency delay must be finite"))
        if mode == :dependent
            dependency === nothing &&
                throw(ArgumentError("dependent switch timing requires dependency_switch"))
        elseif dependency !== nothing
            throw(ArgumentError("dependency_switch is valid only for dependent timing"))
        end
        return new(
            name,
            event,
            mode,
            center,
            spread,
            dependency,
            dependency_event,
            delay,
        )
    end
end

struct EMTSwitchEventSchedule
    energization_index::Int
    switch_names::Vector{Symbol}
    events::Vector{Symbol}
    event_times_s::Vector{Float64}
    dependency_invariants_passed::Bool
    reference_angle_deg::Float64
    zero_time_fallback_switches::Vector{Symbol}
end

EMTSwitchEventSchedule(index, names, events, times, checked, angle_deg=0.0) =
    EMTSwitchEventSchedule(index, names, events, times, checked, angle_deg, Symbol[])

struct EMTSwitchPairClockDistribution
    switch_names::NTuple{2,Symbol}
    terminal_pairs::NTuple{2,Tuple{Symbol,Symbol}}
    supplied_close_times_s::Vector{NTuple{2,Float64}}
    mean_difference_s::Float64
    standard_deviation_s::Float64
    excluded_sample_count::Int
    standardized_time::Vector{Float64}
    empirical_cumulative_probability::Vector{Float64}
    theoretical_cumulative_probability::Vector{Float64}
end

_clock_pair_statistics_requested(parsed) =
    haskey(parsed.card_counts, :fixed_clock_pair_statistics)

function _reject_clock_pair_emt(parsed)
    _clock_pair_statistics_requested(parsed) && throw(ArgumentError(
        "clock-only STATISTICS requires explicit schedules in the auxiliary study",
    ))
end

function _switch_pair_clock_distribution(parsed, schedules)
    schedules === nothing && throw(ArgumentError(
        "clock-only STATISTICS requires explicit supplied switch schedules",
    ))
    count = DeckParser.deck_output_schedule_options(parsed).energization_count
    length(schedules) == count || throw(ArgumentError(
        "supplied switch schedule count must equal the declared energization count",
    ))
    rows = DeckParser.deck_over5_switch_rows(parsed)
    if length(rows) != 2 || !all(row -> row.switch_type == 0 &&
        row.closed_marker * row.marker_text == "STATISTICS" &&
        row.layout_kind in (:fixed_field, :statistical_dependent_close), rows)
        throw(ArgumentError("clock-only STATISTICS requires two type-0 statistical closes"))
    end
    first_switch, second_switch = rows
    names = (first_switch.name, second_switch.name)
    endpoints = ((first_switch.from_node, first_switch.to_node),
                 (second_switch.from_node, second_switch.to_node))
    center = first_switch.close_time_s - second_switch.close_time_s
    sigma = hypot(first_switch.raw_open_time_s, second_switch.raw_open_time_s)
    card = only(filter(card -> card.kind === :fixed_clock_pair_statistics, parsed.control_cards))
    increment, cutoff = parse.(Float64, card.tokens)
    half_width = cutoff / increment
    bin_size_s = sigma * increment
    cutoff_s = sigma * cutoff
    if !(1 <= half_width < typemax(Int) ÷ 2 && isinteger(half_width) &&
         isfinite(bin_size_s) && bin_size_s > 0 && isfinite(cutoff_s))
        throw(ArgumentError("clock-only STATISTICS requires a finite symmetric bin grid and positive spread"))
    end
    half_bins = Int(half_width)
    bin_count = 2 * half_bins
    supplied = NTuple{2,Float64}[]
    bins = Int[]
    for (run, schedule) in enumerate(schedules)
        if schedule.energization_index != run || length(schedule.switch_names) != 2 ||
           schedule.events != [:close, :close] || length(schedule.event_times_s) != 2 ||
           !all(name -> name in schedule.switch_names, names) ||
           !all(t -> isfinite(t) && t >= 0, schedule.event_times_s) ||
           !isempty(schedule.zero_time_fallback_switches)
            throw(ArgumentError("supplied switch schedule $run must contain the two named finite close commands"))
        end
        times = map(name -> schedule.event_times_s[findfirst(==(name), schedule.switch_names)], names)
        push!(supplied, times)
        difference = (times[1] - times[2]) - center
        abs(difference) <= cutoff_s || continue
        bin = trunc(Int, difference / bin_size_s) + half_bins + Int(difference >= 0)
        1 <= bin <= bin_count || throw(ArgumentError(
            "supplied switch schedule $run reaches a clock-pair cutoff bin outside the report table",
        ))
        push!(bins, bin)
    end
    counts = zeros(Int, bin_count)
    for bin in bins
        counts[bin] += 1
    end
    # OVER12 computes rows 2 through NCOMPT. Row 1 is storage, but its
    # observations still enter the cumulative value for row 2.
    grid = [(bin - half_bins) * increment for bin in 2:bin_count]
    return EMTSwitchPairClockDistribution(
        names, endpoints, supplied, center, sigma, count - length(bins),
        grid, cumsum(counts)[2:end] ./ count, _normal_cdf.(grid),
    )
end

struct EMTDistributionFit
    distribution::Symbol
    location::Float64
    scale::Float64
    kolmogorov_smirnov_statistic::Float64
    fit_valid::Bool
end

struct EMTEnsembleRunResult
    schedule::EMTSwitchEventSchedule
    node_maximum_values::Vector{Float64}
    node_maximum_times_s::Vector{Float64}
    node_minimum_values::Vector{Float64}
    node_minimum_times_s::Vector{Float64}
    output_maximum_values::Vector{Float64}
    output_maximum_times_s::Vector{Float64}
    output_minimum_values::Vector{Float64}
    output_minimum_times_s::Vector{Float64}
    terminal_state::EMTTerminalState
    extrema_recomputed::Bool
end

struct EMTEnsembleChannelStatistics
    name::Symbol
    quantity_kind::Symbol
    maximum_samples::Vector{Float64}
    minimum_samples::Vector{Float64}
    maximum_mean::Float64
    maximum_standard_deviation::Float64
    minimum_mean::Float64
    minimum_standard_deviation::Float64
    absolute_extreme::Float64
    sorted_maximum_samples::Vector{Float64}
    maximum_exceedance_probabilities::Vector{Float64}
    normal_fit::EMTDistributionFit
    gumbel_fit::EMTDistributionFit
    preferred_distribution::Symbol
end

struct EMTPeakVoltageDistribution
    nodes::Vector{Symbol}
    base_voltage_v::Float64
    signed_peak_samples_v::Vector{Float64}
    lower_bin_edges_pu::Vector{Float64}
    counts::Vector{Int}
    cumulative_counts::Vector{Int}
    ungrouped_mean_pu::Float64
    ungrouped_sample_variance_pu2::Union{Nothing,Float64}
    grouped_mean_pu::Float64
    grouped_sample_variance_pu2::Union{Nothing,Float64}
    branches::Vector{Tuple{Symbol,Symbol}}
end

EMTPeakVoltageDistribution(args::Vararg{Any,10}) =
    EMTPeakVoltageDistribution(args..., Tuple{Symbol,Symbol}[])

struct EMTPeakCurrentDistribution
    branches::Vector{Tuple{Symbol,Symbol}}
    base_current_a::Float64
    signed_peak_samples_a::Vector{Float64}
    lower_bin_edges_pu::Vector{Float64}
    counts::Vector{Int}
    cumulative_counts::Vector{Int}
    ungrouped_mean_pu::Float64
    ungrouped_sample_variance_pu2::Union{Nothing,Float64}
    grouped_mean_pu::Float64
    grouped_sample_variance_pu2::Union{Nothing,Float64}
end

struct EMTPeakPowerEnergyDistribution
    branches::Vector{Tuple{Symbol,Symbol}}
    quantity::Symbol
    unit::String
    base_si::Float64
    signed_peak_samples_si::Vector{Float64}
    lower_bin_edges_pu::Vector{Float64}
    counts::Vector{Int}
    cumulative_counts::Vector{Int}
    ungrouped_mean_pu::Float64
    ungrouped_sample_variance_pu2::Union{Nothing,Float64}
    grouped_mean_pu::Float64
    grouped_sample_variance_pu2::Union{Nothing,Float64}
end

struct EMTEnsembleResult
    source::String
    seed::UInt64
    energization_count::Int
    timing_rules::Vector{EMTSwitchTimingRule}
    schedules::Vector{EMTSwitchEventSchedule}
    runs::Vector{EMTEnsembleRunResult}
    channel_statistics::Vector{EMTEnsembleChannelStatistics}
    deterministic_replay_signature::UInt64
    dependency_invariants_passed::Bool
    extrema_recomputed::Bool
    complete_emt_path::Bool
    physical_checks_passed::Bool
    peak_voltage_distributions::Vector{EMTPeakVoltageDistribution}
    peak_current_distributions::Vector{EMTPeakCurrentDistribution}
    peak_power_energy_distributions::Vector{EMTPeakPowerEnergyDistribution}
end

EMTEnsembleResult(args::Vararg{Any,13}) =
    EMTEnsembleResult(args..., EMTPeakCurrentDistribution[])

EMTEnsembleResult(args::Vararg{Any,14}) =
    EMTEnsembleResult(args..., EMTPeakPowerEnergyDistribution[])

function _ensemble_switch_rows_by_name(parsed::DeckParser.DeckParseResult)
    rows = Dict{Symbol,Any}()
    for row in DeckParser.deck_over5_switch_rows(parsed)
        haskey(rows, row.name) &&
            throw(ArgumentError("ensemble switch names must be unique"))
        rows[row.name] = row
    end
    return rows
end

function _ensemble_base_event_time(row, event::Symbol)
    return event == :close ?
        Float64(row.close_time_s) :
        Float64(row.open_time_s)
end

function _ensemble_default_timing_rules(parsed::DeckParser.DeckParseResult)
    rules = EMTSwitchTimingRule[]
    for row in DeckParser.deck_over5_switch_rows(parsed)
        standard_deviation =
            Float64(row.random_opening_standard_deviation_s)
        standard_deviation > 0.0 || continue
        isfinite(row.open_time_s) ||
            throw(ArgumentError(
                "random-opening switch $(row.name) requires a finite base open time",
            ))
        push!(
            rules,
            EMTSwitchTimingRule(
                row.name,
                :open;
                mode = :normal,
                center_time_s = row.open_time_s,
                spread_s = standard_deviation,
            ),
        )
    end
    return rules
end

function _ensemble_checked_rule_order(
    parsed::DeckParser.DeckParseResult,
    timing_rules::AbstractVector{EMTSwitchTimingRule},
)
    rows = _ensemble_switch_rows_by_name(parsed)
    rules = collect(timing_rules)
    keys = Tuple{Symbol,Symbol}[]
    for rule in rules
        haskey(rows, rule.switch_name) ||
            throw(ArgumentError("ensemble rule references unknown switch $(rule.switch_name)"))
        key = (rule.switch_name, rule.event)
        key in keys &&
            throw(ArgumentError("ensemble switch event $key has duplicate timing rules"))
        push!(keys, key)
    end
    ordered = EMTSwitchTimingRule[]
    pending = copy(rules)
    while !isempty(pending)
        progress = false
        for index in reverse(eachindex(pending))
            rule = pending[index]
            if rule.mode != :dependent ||
               (rule.dependency_switch, rule.dependency_event) in [
                   (prior.switch_name, prior.event) for prior in ordered
               ]
                push!(ordered, rule)
                deleteat!(pending, index)
                progress = true
            end
        end
        progress ||
            throw(ArgumentError("ensemble switch timing dependencies contain a cycle or missing rule"))
    end
    return ordered, rows
end

function _ensemble_rule_time(
    rule::EMTSwitchTimingRule,
    run_index::Int,
    run_count::Int,
    rng::AbstractRNG,
    base_time_s::Float64,
    resolved_times::Dict{Tuple{Symbol,Symbol},Float64},
)
    center = rule.center_time_s === nothing ? base_time_s : rule.center_time_s
    if rule.mode != :dependent
        isfinite(center) ||
            throw(ArgumentError(
                "ensemble $(rule.event) event for $(rule.switch_name) requires a finite center time",
            ))
    end
    time = if rule.mode == :fixed
        center
    elseif rule.mode == :normal
        center + rule.spread_s * randn(rng)
    elseif rule.mode == :uniform
        center + rule.spread_s * (2.0 * rand(rng) - 1.0)
    elseif rule.mode == :systematic
        fraction = run_count == 1 ?
            0.0 : -1.0 + 2.0 * (run_index - 1) / (run_count - 1)
        center + rule.spread_s * fraction
    else
        dependency_key =
            (something(rule.dependency_switch), rule.dependency_event)
        haskey(resolved_times, dependency_key) ||
            throw(ArgumentError("ensemble dependent event is missing its upstream event"))
        resolved_times[dependency_key] + rule.dependency_delay_s
    end
    isfinite(time) ||
        throw(ArgumentError("ensemble switch event time must be finite"))
    return max(time, 0.0)
end

function _deck_systematic_switch_schedules(parsed::DeckParser.DeckParseResult, run_count::Int)
    rows = filter(
        row -> row.systematic_close_count > 0 || row.systematic_reference_switch !== nothing,
        DeckParser.deck_over5_switch_rows(parsed),
    )
    independent = findall(row -> row.systematic_reference_switch === nothing, rows)
    1 <= length(independent) <= 10 ||
        throw(ArgumentError("SYSTEMATIC switching requires one to ten independent switches"))
    count_product = foldl(Base.Checked.checked_mul,
        (rows[axis].systematic_close_count for axis in independent); init=1)
    run_count == count_product || throw(ArgumentError(
        "SYSTEMATIC energization count $run_count differs from independent switch count product $count_product",
    ))
    options = filter(card -> card.kind == :systematic_switch_options, parsed.control_cards)
    length(options) == 1 || throw(ArgumentError("SYSTEMATIC switching requires its statistics controls"))
    starts_at_center = only(only(options).tokens) == "1"
    names = [row.name for row in rows]
    positions = Dict(name => index for (index, name) in enumerate(names))
    references = [row.systematic_reference_switch === nothing ?
        0 : positions[row.systematic_reference_switch] for row in rows]
    dependent = findall(!iszero, references)
    target = findfirst(row -> row.systematic_target, rows)
    origins = zeros(length(rows))
    for axis in independent
        row = rows[axis]
        origins[axis] = row.close_time_s - (starts_at_center ? 0.0 :
            0.5 * (row.systematic_close_count - 1) * row.systematic_close_spacing_s)
    end
    if target !== nothing
        for axis in independent
            axis == target && continue
            row = rows[axis]
            origins[axis] = origins[target] +
                (0.5 - 0.5 * row.systematic_close_count) * row.systematic_close_spacing_s
        end
    end
    for axis in dependent
        origins[axis] = origins[references[axis]] + rows[axis].raw_close_time_s
    end
    all(x -> isfinite(x) && x >= 0.0, origins) ||
        throw(ArgumentError("SYSTEMATIC switch sweep contains an invalid close time"))

    # OVER12 advances the target counter last, or the first independent counter
    # when there is no target. The other counters advance in card order.
    events = fill(:close, length(rows))
    slowest_axis = target === nothing ? first(independent) : target
    axis_order = [[axis for axis in independent if axis != slowest_axis]; slowest_axis]
    schedules = EMTSwitchEventSchedule[]
    for run in 1:run_count
        index = run - 1
        times = copy(origins)
        offsets = zeros(Int, length(rows))
        for axis in axis_order
            count = rows[axis].systematic_close_count
            index, offsets[axis] = divrem(index, count)
            times[axis] += offsets[axis] * rows[axis].systematic_close_spacing_s
        end
        if target !== nothing
            for axis in independent
                axis == target && continue
                row = rows[axis]
                times[axis] = times[target] +
                    (offsets[axis] + 0.5 - 0.5 * row.systematic_close_count) *
                    row.systematic_close_spacing_s
            end
        end
        for axis in dependent
            times[axis] = times[references[axis]] + rows[axis].raw_close_time_s
        end
        all(isfinite, times) || throw(ArgumentError("SYSTEMATIC switch sweep overflow"))
        push!(schedules, EMTSwitchEventSchedule(run, copy(names), copy(events), times, true))
    end
    return schedules
end

function _fixed_statistics_sampling_options(parsed::DeckParser.DeckParseResult)
    index = findfirst(card -> card.kind == :fixed_statistics_sampling, parsed.control_cards)
    index === nothing && return nothing
    fields = parsed.control_cards[index].tokens
    return (
        mode = fields[1] == "1" ? :uniform : :normal,
        clip_sigma = parse(Float64, fields[2]),
        sandnm = length(fields) >= 3 && fields[3] == "SANDNM",
        phase = length(fields) >= 6 ? Tuple(parse.(Float64, fields[4:6])) : nothing,
        phase_applies_to_close = length(fields) < 7 || fields[7] == "2",
    )
end

function _fixed_statistics_timing_rules(parsed, options)
    rows = DeckParser.deck_over5_switch_rows(parsed)
    if any(row -> row.layout_kind === :statistical_current_margin_opening, rows)
        length(rows) == 1 || throw(ArgumentError(
            "declared STATISTICS opening requires a single independent type-0 switch",
        ))
    elseif any(row -> row.random_opening_standard_deviation_s > 0.0, rows)
        throw(ArgumentError("fixed STATISTICS sampling does not combine random opens with closes"))
    end
    target = DeckParser.deck_fixed_statistics_close_target(parsed)
    target_center = target === nothing ? nothing :
        only(row.raw_close_time_s for row in rows if row.name == target)
    rules = EMTSwitchTimingRule[]
    for row in rows
        uppercase(row.closed_marker * row.marker_text) == "STATISTICS" || continue
        opening = row.layout_kind === :statistical_current_margin_opening
        event = opening ? :open : :close
        center = if opening
            row.open_time_s
        elseif row.layout_kind === :statistical_dependent_close
            row.raw_close_time_s
        elseif target_center !== nothing
            target_center
        else
            row.close_time_s
        end
        sigma = row.raw_open_time_s
        spread = options.mode == :uniform ? sqrt(3.0) * sigma : sigma
        if !(options.sandnm && options.mode === :uniform && !opening)
            support = options.mode === :uniform ?
                (options.sandnm ? 1.732050808f0 * sigma : spread) : options.clip_sigma * sigma
            center >= support || throw(ArgumentError(
                "fixed STATISTICS $event support reaches negative time for $(row.name)",
            ))
        end
        push!(rules, EMTSwitchTimingRule(row.name, event; mode = options.mode,
            center_time_s = center, spread_s = spread))
    end
    isempty(rules) && throw(ArgumentError("fixed STATISTICS sampling requires a STATISTICS switch card"))
    return rules
end

function _fixed_statistics_normal_quantile(rng, clip_sigma)
    u = rand(rng)
    while u == 0.0 || u == 1.0
        u = rand(rng)
    end
    return _fixed_statistics_normal_quantile(u, clip_sigma)
end

function _fixed_statistics_normal_quantile(u::Float64, clip_sigma)
    tail = min(u, 1.0 - u)
    h = sqrt(log(inv(tail * tail)))
    numerator = 2.515517f0 + h * (0.802853f0 + h * 0.010328f0)
    denominator = 1.0 + h * (1.432788f0 + h * (0.189269f0 + h * 0.001308f0))
    quantile = min(clip_sigma, h - numerator / denominator)
    return u < 0.5 ? -quantile : quantile
end

function _fixed_statistics_schedules(parsed, options, count, seed)
    rules = _fixed_statistics_timing_rules(parsed, options)
    rng = MersenneTwister(seed)
    rand(rng) # OVER12 discards the draw returned by initialization.
    names = [rule.switch_name for rule in rules]
    events = fill(:close, length(rules))
    schedules = EMTSwitchEventSchedule[]
    for index in 1:count
        times = Float64[]
        for rule in rules
            deviation = options.mode == :uniform ? 2.0 * rand(rng) - 1.0 :
                _fixed_statistics_normal_quantile(rng, options.clip_sigma)
            push!(times, something(rule.center_time_s) + rule.spread_s * deviation)
        end
        push!(schedules, EMTSwitchEventSchedule(index, copy(names), copy(events), times, true))
    end
    return schedules
end

# Digest of the 100 single-precision values, in table order and network byte order.
const _BPA_SANDNM_DIGEST = "5263c179fc5338a9ef7ee9082052165ac6ef0d4078e0b4efa4348ee95573c6ab"

function _check_bpa_uniform_closing_support(parsed, rules, parent_by_switch, count)
    rows = Dict(row.name => row for row in DeckParser.deck_over5_switch_rows(parsed))
    earliest_close_s = Inf
    for rule in rules
        name = rule.switch_name
        center_s = 0.0
        sigma_s = 0.0
        # OVER5 walks from each switch back to its root, summing centers
        # and accumulating the root-sum-square of the card spreads.
        while true
            row = rows[name]
            parent = get(parent_by_switch, name, nothing)
            center_s += parent === nothing ? row.close_time_s : row.raw_close_time_s
            sigma_s = sqrt(sigma_s^2 + row.raw_open_time_s^2)
            parent === nothing && break
            name = parent
        end
        lower_s = center_s - 1.732050808f0 * sigma_s
        lower_s >= 0.0 || throw(ArgumentError(
            "fixed STATISTICS close support reaches negative time for $(rule.switch_name)",
        ))
        earliest_close_s = min(earliest_close_s, lower_s)
    end
    if count > 1
        horizon = deck_fixed_step_horizon(parsed)
        stop_boundary_s = horizon.requested_t_end_s - horizon.dt_s / 2
        earliest_close_s < stop_boundary_s || throw(ArgumentError(
            "historical STATISTICS closing support starts at or after the stop boundary",
        ))
    end
end

function _bpa_sandnm_schedules(parsed, options, count, table)
    rules = _fixed_statistics_timing_rules(parsed, options)
    parent_by_switch = DeckParser.deck_fixed_statistics_close_dependencies(parsed)
    if options.mode === :uniform && all(rule -> rule.event === :close, rules)
        _check_bpa_uniform_closing_support(parsed, rules, parent_by_switch, count)
    end
    table === nothing && throw(ArgumentError(
        "negative STATISTICS XMAXMX requires the historical bpa_sandnm_table input",
    ))
    words = [hton(reinterpret(UInt32, value)) for value in table]
    bytes2hex(sha256(reinterpret(UInt8, words))) == _BPA_SANDNM_DIGEST ||
        throw(ArgumentError("bpa_sandnm_table does not match the historical SANDNM data"))

    # OVER12 seeds at the first entry of each total-switch stride. The seed
    # return is discarded, and only the participating switches draw thereafter.
    switch_count = length(DeckParser.deck_over5_switch_rows(parsed))
    names = [rule.switch_name for rule in rules]
    events = [rule.event for rule in rules]
    parent_indices = map(names) do name
        parent = get(parent_by_switch, name, nothing)
        return parent === nothing ? 0 : findfirst(==(parent), names)::Int
    end
    dt_s = any(!iszero, parent_indices) ? deck_fixed_step_horizon(parsed).dt_s : 0.0
    phase = options.phase
    linear_bias = any(row -> row.request_kind == :linear_bias_usage, parsed.study_option_request_rows)
    if phase !== nothing &&
       (!isempty(DeckParser.deck_synchronous_machine_terminal_voltage_rows(parsed)) ||
        !isempty(parsed.universal_machine_definition_rows))
        throw(ArgumentError("historical STATISTICS phase with machine-selected frequency is unsupported"))
    end
    return map(1:count) do index
        offset = mod(index - 1, 100) * mod(switch_count, 100)
        angle_deg, delay_s, phase_draws = if phase === nothing
            (0.0, 0.0, 0)
        else
            minimum_deg, extent_deg, frequency_hz = phase
            fraction = linear_bias ? index / count :
                Float64(table[mod1(offset + 2, length(table))])
            angle = minimum_deg + fraction * extent_deg
            (angle, angle / (360.0 * frequency_hz), Int(!linear_bias))
        end
        times = Float64[]
        zero_time_fallback_switches = Symbol[]
        cursor = 1 + phase_draws
        for (ordinal, rule) in enumerate(rules)
            cursor += 1
            u = Float64(table[mod1(offset + cursor, length(table))])
            deviation = options.mode == :uniform ? 2.0 * u - 1.0 :
                _fixed_statistics_normal_quantile(u, options.clip_sigma)
            local_time = something(rule.center_time_s) + rule.spread_s * deviation
            parent = parent_indices[ordinal]
            event_delay_s = options.phase_applies_to_close ? delay_s : 0.0
            command = parent == 0 ? local_time + event_delay_s : times[parent] + local_time
            if parent != 0 && command < dt_s
                # OVER12 label 690 resets the table position for this realization,
                # discards the seed and first draw, and writes a zero command.
                cursor = 2
                command = 0.0
                push!(zero_time_fallback_switches, rule.switch_name)
            end
            push!(times, command)
        end
        return EMTSwitchEventSchedule(
            index, copy(names), copy(events), times, true, angle_deg, zero_time_fallback_switches,
        )
    end
end

function emt_switch_schedules(
    parsed::DeckParser.DeckParseResult;
    energization_count::Union{Nothing,Integer} = nothing,
    seed::Integer = 0,
    bpa_sandnm_table::Union{Nothing,NTuple{100,Float32}} = nothing,
    timing_rules::AbstractVector{EMTSwitchTimingRule} =
        EMTSwitchTimingRule[],
)
    DeckParser.assert_deck_valid!(parsed)
    _reject_clock_pair_emt(parsed)
    seed >= 0 ||
        throw(ArgumentError("EMT ensemble seed must be nonnegative"))
    deck_count = DeckParser.deck_output_schedule_options(parsed).energization_count
    if deck_count < 0
        isempty(timing_rules) || throw(ArgumentError("SYSTEMATIC deck timings cannot be overridden"))
        run_count = Base.Checked.checked_neg(deck_count)
        (energization_count === nothing || energization_count == run_count) ||
            throw(ArgumentError("SYSTEMATIC energization count cannot override the deck count"))
        return _deck_systematic_switch_schedules(parsed, run_count)
    end
    run_count = energization_count === nothing ? deck_count : Int(energization_count)
    run_count > 0 ||
        throw(ArgumentError("EMT ensemble energization_count must be positive"))
    options = _fixed_statistics_sampling_options(parsed)
    if options !== nothing
        isempty(timing_rules) || throw(ArgumentError("fixed STATISTICS timing rules cannot be overridden"))
        run_count == deck_count || throw(ArgumentError("fixed STATISTICS sampling requires the deck run count"))
        return options.sandnm ?
            _bpa_sandnm_schedules(parsed, options, run_count, bpa_sandnm_table) :
            _fixed_statistics_schedules(parsed, options, run_count, seed)
    end
    rules = isempty(timing_rules) ?
        _ensemble_default_timing_rules(parsed) :
        collect(timing_rules)
    ordered_rules, rows = _ensemble_checked_rule_order(parsed, rules)
    rng = MersenneTwister(seed)
    schedules = EMTSwitchEventSchedule[]
    for run_index in 1:run_count
        resolved_times = Dict{Tuple{Symbol,Symbol},Float64}()
        names = Symbol[]
        events = Symbol[]
        times = Float64[]
        dependency_checks = true
        for rule in ordered_rules
            row = rows[rule.switch_name]
            base_time = _ensemble_base_event_time(row, rule.event)
            time = _ensemble_rule_time(
                rule,
                run_index,
                run_count,
                rng,
                base_time,
                resolved_times,
            )
            key = (rule.switch_name, rule.event)
            resolved_times[key] = time
            push!(names, rule.switch_name)
            push!(events, rule.event)
            push!(times, time)
            if rule.mode == :dependent
                upstream =
                    resolved_times[
                        (something(rule.dependency_switch), rule.dependency_event)
                    ]
                dependency_checks &=
                    isapprox(
                        time,
                        max(upstream + rule.dependency_delay_s, 0.0);
                        atol = 16.0 * eps(Float64),
                        rtol = 0.0,
                    )
            end
        end
        push!(
            schedules,
            EMTSwitchEventSchedule(
                run_index,
                names,
                events,
                times,
                dependency_checks,
            ),
        )
    end
    return schedules
end

function _apply_ensemble_schedule!(
    parsed::DeckParser.DeckParseResult,
    schedule::EMTSwitchEventSchedule,
)
    length(schedule.switch_names) ==
        length(schedule.events) ==
        length(schedule.event_times_s) ||
        throw(ArgumentError("ensemble schedule vectors must have equal length"))
    if !isempty(schedule.zero_time_fallback_switches)
        dependencies = DeckParser.deck_fixed_statistics_close_dependencies(parsed)
        for name in schedule.zero_time_fallback_switches
            index = findfirst(==(name), schedule.switch_names)
            if index === nothing || !haskey(dependencies, name) ||
               schedule.events[index] != :close || !iszero(schedule.event_times_s[index])
                throw(ArgumentError("zero-time fallback requires a zero dependent closing command"))
            end
        end
    end
    for index in eachindex(schedule.switch_names)
        name = schedule.switch_names[index]
        element_index = findfirst(==(name), parsed.element_names)
        element_index === nothing &&
            throw(ArgumentError("ensemble schedule references unknown element $name"))
        element = parsed.elements[element_index]
        element isa TimeSwitch ||
            throw(ArgumentError("ensemble schedule element $name is not a time switch"))
        event = schedule.events[index]
        time = schedule.event_times_s[index]
        if schedule.energization_index > 1 && name in schedule.zero_time_fallback_switches
            # BPA restores subsequent realizations at the first positive step.
            time = deck_fixed_step_horizon(parsed).dt_s
        end
        event == :close ?
            (element.close_time_s = time) :
            event == :open ?
            (element.open_time_s = time) :
            throw(ArgumentError("ensemble schedule event must be close or open"))
    end
    for element in parsed.elements
        element isa TimeSwitch || continue
        if !element.initially_closed &&
           isfinite(element.close_time_s) &&
           isfinite(element.open_time_s) &&
           element.open_time_s < element.close_time_s
            throw(ArgumentError("ensemble switch opens before it closes"))
        end
    end
    return parsed
end

function _ensemble_extrema_recomputed(trace::DeckEMTTrace)
    node_maximum = vec(maximum(trace.voltage_pu; dims = 2))
    node_minimum = vec(minimum(trace.voltage_pu; dims = 2))
    output_maximum = isempty(trace.output_pu) ?
        Float64[] : vec(maximum(trace.output_pu; dims = 2))
    output_minimum = isempty(trace.output_pu) ?
        Float64[] : vec(minimum(trace.output_pu; dims = 2))
    return (
        node_maximum == trace.node_maximum_values &&
        node_minimum == trace.node_minimum_values &&
        output_maximum == trace.output_maximum_values &&
        output_minimum == trace.output_minimum_values
    )
end

function _normal_cdf(value::Float64)
    x = abs(value)
    t = inv(1.0 + 0.2316419 * x)
    density = 0.3989422804014327 * exp(-0.5 * x * x)
    polynomial =
        t * (
            0.319381530 +
            t * (
                -0.356563782 +
                t * (1.781477937 + t * (-1.821255978 + t * 1.330274429))
            )
        )
    upper = 1.0 - density * polynomial
    return value >= 0.0 ? upper : 1.0 - upper
end

function _ensemble_ks_statistic(
    samples::Vector{Float64},
    cdf::F,
) where {F}
    sorted = sort(samples)
    count = length(sorted)
    statistic = 0.0
    for (index, value) in enumerate(sorted)
        probability = clamp(cdf(value), 0.0, 1.0)
        statistic = max(
            statistic,
            abs(probability - (index - 1) / count),
            abs(index / count - probability),
        )
    end
    return statistic
end

function _ensemble_distribution_fits(samples::Vector{Float64})
    count = length(samples)
    count > 0 || throw(ArgumentError("ensemble distribution samples must not be empty"))
    location = mean(samples)
    sample_scale = count > 1 ? std(samples; corrected = true) : 0.0
    scale_floor = max(maximum(abs, samples; init = 0.0), 1.0) * eps(Float64)
    normal_scale = max(sample_scale, scale_floor)
    normal_ks = _ensemble_ks_statistic(
        samples,
        value -> _normal_cdf((value - location) / normal_scale),
    )
    normal = EMTDistributionFit(
        :normal,
        location,
        normal_scale,
        normal_ks,
        count >= 2 && sample_scale > 0.0,
    )
    gumbel_scale = max(sample_scale * sqrt(6.0) / pi, scale_floor)
    gumbel_location = location - 0.5772156649015329 * gumbel_scale
    gumbel_ks = _ensemble_ks_statistic(
        samples,
        value -> exp(-exp(-(value - gumbel_location) / gumbel_scale)),
    )
    gumbel = EMTDistributionFit(
        :gumbel,
        gumbel_location,
        gumbel_scale,
        gumbel_ks,
        count >= 2 && sample_scale > 0.0,
    )
    return normal, gumbel
end

function _ensemble_channel_statistics(
    name::Symbol,
    quantity_kind::Symbol,
    maximum_samples::Vector{Float64},
    minimum_samples::Vector{Float64},
)
    length(maximum_samples) == length(minimum_samples) > 0 ||
        throw(ArgumentError("ensemble channel extrema samples must be aligned and nonempty"))
    normal, gumbel = _ensemble_distribution_fits(maximum_samples)
    sorted_maximum = sort(maximum_samples)
    count = length(sorted_maximum)
    exceedance = Float64[
        1.0 - (index - 0.5) / count for index in 1:count
    ]
    preferred = normal.kolmogorov_smirnov_statistic <=
        gumbel.kolmogorov_smirnov_statistic ? :normal : :gumbel
    return EMTEnsembleChannelStatistics(
        name,
        quantity_kind,
        maximum_samples,
        minimum_samples,
        mean(maximum_samples),
        count > 1 ? std(maximum_samples; corrected = true) : 0.0,
        mean(minimum_samples),
        count > 1 ? std(minimum_samples; corrected = true) : 0.0,
        max(maximum(abs, maximum_samples), maximum(abs, minimum_samples)),
        sorted_maximum,
        exceedance,
        normal,
        gumbel,
        preferred,
    )
end

function _peak_distribution_bins(samples, base, increment, limit, quantity; maximum_magnitude = nothing)
    magnitudes = abs.(samples) ./ base
    raw_indices = magnitudes ./ increment .+ 1.0
    maximum(raw_indices) < limit + 1.0 ||
        throw(ArgumentError("peak $quantity is outside the statistics bin range"))
    indices = trunc.(Int, raw_indices)
    if maximum_magnitude !== nothing
        for i in eachindex(samples)
            abs(samples[i]) == maximum_magnitude && (indices[i] = limit)
        end
    end
    counts = zeros(Int, maximum(indices))
    for index in indices
        counts[index] += 1
    end
    edges = increment .* (0:(length(counts) - 1))
    grouped = edges[indices]
    has_variance = length(samples) > 1
    return (
        edges, counts, cumsum(counts),
        mean(magnitudes), has_variance ? var(magnitudes) : nothing,
        mean(grouped), has_variance ? var(grouped) : nothing,
    )
end

function _peak_voltage_distribution(nodes, requested_base, samples, options, envelope)
    base, increment, maximum_magnitude = _peak_distribution_scale(options, requested_base, envelope)
    return EMTPeakVoltageDistribution(
        nodes, base, samples,
        _peak_distribution_bins(samples, base, increment, options.limit, "voltage"; maximum_magnitude)...,
    )
end

function _fixed_peak_distribution_limits(parsed)
    increment, maximum_voltage = 0.05, 2.0
    for card in parsed.control_cards
        card.kind == :fixed_statistics_bins || continue
        increment_input, maximum_input = DeckParser.tryparse_deck_float.(card.tokens)
        (increment_input === nothing || maximum_input === nothing) &&
            throw(ArgumentError("invalid peak statistics bin options at line $(card.line_no)"))
        iszero(increment_input) || (increment = increment_input)
        iszero(maximum_input) || (maximum_voltage = abs(maximum_input))
    end
    increment >= 55.0 && (increment -= 55.0)
    iszero(increment) && (increment = 0.05)
    if increment < 0.0
        bin_count = -increment
        isfinite(bin_count) && 2.0 <= bin_count < typemax(Int) ||
            throw(ArgumentError("adaptive peak statistics require at least two bins"))
        return (increment = 0.0, limit = trunc(Int, bin_count), adaptive = true)
    end
    limit = 5.0 * maximum_voltage / increment + 1.0
    isfinite(limit) && 1.0 <= limit < typemax(Int) && increment > 0.0 ||
        throw(ArgumentError("peak statistics require a positive fixed bin width and range"))
    return (increment = increment, limit = trunc(Int, limit), adaptive = false)
end

function _peak_distribution_scale(options, requested_base, envelope)
    options.adaptive || return requested_base, options.increment, nothing
    minimum_magnitude = minimum(samples -> minimum(abs, samples), envelope)
    maximum_magnitude = maximum(samples -> maximum(abs, samples), envelope)
    minimum_magnitude > 0.0 ||
        throw(ArgumentError("adaptive peak statistics require a positive minimum peak magnitude"))
    increment = maximum_magnitude / minimum_magnitude / (options.limit - 1)
    isfinite(increment) && increment > 0.0 ||
        throw(ArgumentError("adaptive peak statistics bin width is outside the finite range"))
    return minimum_magnitude, increment, maximum_magnitude
end

function _fixed_peak_voltage_distributions(parsed, node_names, runs; implicit::Bool = false)
    distributions = EMTPeakVoltageDistribution[]
    voltage_outputs = DeckParser.deck_over16_output_node_names(parsed)
    requests = [
        (parse(Float64, card.tokens[1]), Symbol.(card.tokens[2:end]))
        for card in parsed.control_cards if card.kind === :fixed_voltage_statistics_request
    ]
    implicit_nodes = unique(voltage_outputs)
    omitted_base_implicit = !implicit && !isempty(requests) && !isempty(implicit_nodes) && any(
        row -> row.request_kind === :omit_base_case,
        DeckParser.deck_simulation_control_request_rows(parsed),
    )
    if (implicit || omitted_base_implicit) && !isempty(implicit_nodes)
        pushfirst!(requests, (1.0, implicit_nodes))
    end
    isempty(requests) && return distributions
    options = _fixed_peak_distribution_limits(parsed)
    implicit_group_size = 0
    duplicate_implicit = false
    for (request_index, (base, nodes)) in enumerate(requests)
        peaks = Vector{Float64}[]
        for node in nodes
            node in voltage_outputs || throw(ArgumentError("statistics voltage node $node requires a node voltage output request"))
            index = findfirst(==(node), node_names)
            index === nothing && throw(ArgumentError("unknown statistics voltage node $node"))
            samples = map(runs) do run
                upper = run.node_maximum_values[index]
                lower = run.node_minimum_values[index]
                abs(lower) > abs(upper) ? lower : upper
            end
            push!(peaks, samples)
            push!(distributions, _peak_voltage_distribution(
                [node], base, samples, options, [samples],
            ))
        end
        if length(nodes) > 1
            aggregate = reduce((left, right) ->
                map((x, y) -> abs(y) > abs(x) ? y : x, left, right), peaks)
            push!(distributions, _peak_voltage_distribution(
                nodes, base, aggregate, options, peaks,
            ))
        end
        if omitted_base_implicit
            if request_index == 1
                implicit_group_size = length(distributions)
            elseif base == 1.0 && length(nodes) == length(implicit_nodes) &&
                   Set(nodes) == Set(implicit_nodes)
                # Reordering requests can change the signed joint peak at a
                # magnitude tie. In that case both results carry information.
                duplicate_implicit |= isequal(
                    distributions[end].signed_peak_samples_v,
                    distributions[implicit_group_size].signed_peak_samples_v,
                )
            end
        end
    end
    duplicate_implicit && deleteat!(distributions, 1:implicit_group_size)
    return distributions
end

function _append_branch_peak_distributions!(
    distributions, quantity, branches, channels, runs, requested_base, options,
)
    peaks = Vector{Float64}[]
    function distribution(selected, samples, envelope)
        base, increment, maximum_magnitude = _peak_distribution_scale(options, requested_base, envelope)
        bins = _peak_distribution_bins(samples, base, increment, options.limit, quantity; maximum_magnitude)
        if quantity in (:power, :energy)
            unit = quantity === :power ? "W" : "J"
            return EMTPeakPowerEnergyDistribution(selected, quantity, unit, base, samples, bins...)
        elseif quantity === :current
            return EMTPeakCurrentDistribution(selected, base, samples, bins...)
        end
        return EMTPeakVoltageDistribution(Symbol[], base, samples, bins..., selected)
    end
    for (branch, channel) in zip(branches, channels)
        samples = map(runs) do run
            upper = run.output_maximum_values[channel]
            lower = run.output_minimum_values[channel]
            abs(lower) > abs(upper) ? lower : upper
        end
        push!(peaks, samples)
        push!(distributions, distribution([branch], samples, [samples]))
    end
    if length(branches) > 1
        aggregate = reduce((left, right) -> map((x, y) -> abs(y) > abs(x) ? y : x, left, right), peaks)
        push!(distributions, distribution(branches, aggregate, peaks))
    end
    return distributions
end

function _fixed_peak_branch_distributions(::Type{T}, quantity::Symbol, parsed, output_names, runs) where {T}
    distributions = T[]
    request_kind, output_requests = if quantity === :voltage
        :fixed_branch_voltage_statistics_request, parsed.over16_branch_voltage_outputs
    elseif quantity === :current
        :fixed_current_statistics_request, parsed.over16_branch_current_outputs
    elseif quantity === :power
        :fixed_power_statistics_request, parsed.over16_branch_power_outputs
    else
        :fixed_energy_statistics_request, parsed.over16_branch_power_outputs
    end
    requests = filter(card -> card.kind == request_kind, parsed.control_cards)
    isempty(requests) && return distributions
    options = _fixed_peak_distribution_limits(parsed)
    switch_rows = DeckParser.deck_over5_switch_rows(parsed)
    branch_rows = DeckParser.deck_over2_branch_rows(parsed)
    for request in requests
        requested_base = parse(Float64, request.tokens[1])
        endpoints = Symbol.(request.tokens[2:end])
        branches = [(endpoints[i], endpoints[i + 1]) for i in 1:2:length(endpoints)]
        channels = Int[]
        for branch in branches
            switches = filter(row -> (row.from_node, row.to_node) == branch, switch_rows)
            branches_at_pair = filter(row -> (row.from_node, row.to_node) == branch, branch_rows)
            length(switches) + length(branches_at_pair) == 1 || throw(ArgumentError(
                "statistics $quantity branch $branch requires an unambiguous oriented endpoint pair",
            ))
            if isempty(switches)
                name = only(branches_at_pair).name
                branch_outputs = filter(output -> output.branch == name, output_requests)
                channel_name = if length(branch_outputs) == 1
                    quantity in (:power, :energy) ? Symbol("branch_", quantity, "_", name) : only(branch_outputs).name
                else
                    nothing
                end
            else
                channel_name = Symbol("switch_", quantity, "_", only(switches).name)
            end
            channel = findfirst(==(channel_name), output_names)
            channel === nothing && throw(ArgumentError(
                "statistics $quantity branch $branch requires an unambiguous branch $quantity output request",
            ))
            push!(channels, channel)
        end
        _append_branch_peak_distributions!(
            distributions, quantity, branches, channels, runs, requested_base, options,
        )
    end
    return distributions
end

function _implicit_fixed_statistics_requested(parsed)
    return haskey(parsed.card_counts, :fixed_card_statistics_section_end) &&
        !any(kind -> haskey(parsed.card_counts, kind), (
            :fixed_empty_statistics_request, :fixed_voltage_statistics_request,
            :fixed_branch_voltage_statistics_request, :fixed_current_statistics_request,
            :fixed_power_statistics_request, :fixed_energy_statistics_request,
        ))
end

function _append_implicit_branch_statistics!(distributions, quantity, parsed, metadata, output_names, runs)
    branch_quantity = Symbol("branch_", quantity)
    channels = Int[]
    branches = Tuple{Symbol,Symbol}[]
    for (index, name) in enumerate(output_names)
        row = get(metadata, name, nothing)
        row === nothing && continue
        row.quantity === branch_quantity || continue
        push!(channels, index)
        push!(branches, (Symbol(row.upper_name), isempty(row.lower_name) ? :ground : Symbol(row.lower_name)))
    end
    isempty(channels) && return distributions
    return _append_branch_peak_distributions!(
        distributions, quantity, branches, channels, runs, 1.0, _fixed_peak_distribution_limits(parsed),
    )
end

function _ensemble_replay_signature(
    schedules::Vector{EMTSwitchEventSchedule},
)
    hash_value = UInt64(0xcbf29ce484222325)
    for schedule in schedules
        if !iszero(schedule.reference_angle_deg)
            hash_value = (hash_value ⊻ reinterpret(UInt64, schedule.reference_angle_deg)) *
                UInt64(0x100000001b3)
        end
        for index in eachindex(schedule.switch_names)
            for byte in codeunits(String(schedule.switch_names[index]))
                hash_value = (hash_value ⊻ UInt64(byte)) * UInt64(0x100000001b3)
            end
            for byte in codeunits(String(schedule.events[index]))
                hash_value = (hash_value ⊻ UInt64(byte)) * UInt64(0x100000001b3)
            end
            hash_value =
                (hash_value ⊻ reinterpret(UInt64, schedule.event_times_s[index])) *
                UInt64(0x100000001b3)
            if schedule.switch_names[index] in schedule.zero_time_fallback_switches
                hash_value = (hash_value ⊻ UInt64(1)) * UInt64(0x100000001b3)
            end
        end
    end
    return hash_value
end

function run_deck_emt_ensemble(
    parsed::DeckParser.DeckParseResult;
    energization_count::Union{Nothing,Integer} = nothing,
    seed::Integer = 0,
    bpa_sandnm_table::Union{Nothing,NTuple{100,Float32}} = nothing,
    timing_rules::AbstractVector{EMTSwitchTimingRule} =
        EMTSwitchTimingRule[],
    schedules::Union{Nothing,AbstractVector{EMTSwitchEventSchedule}} = nothing,
    execution_kwargs::NamedTuple = (time_horizon = :deck,),
)
    DeckParser.assert_deck_valid!(parsed)
    _reject_clock_pair_emt(parsed)
    seed >= 0 ||
        throw(ArgumentError("EMT ensemble seed must be nonnegative"))
    options = _fixed_statistics_sampling_options(parsed)
    resolved_rules = if !isempty(timing_rules)
        collect(timing_rules)
    elseif options !== nothing
        _fixed_statistics_timing_rules(parsed, options)
    else
        _ensemble_default_timing_rules(parsed)
    end
    resolved_schedules = schedules === nothing ?
        emt_switch_schedules(
            parsed;
            energization_count,
            seed,
            bpa_sandnm_table,
            timing_rules,
        ) :
        collect(schedules)
    !isempty(resolved_schedules) ||
        throw(ArgumentError("EMT ensemble schedules must not be empty"))
    for (index, schedule) in enumerate(resolved_schedules)
        schedule.energization_index == index ||
            throw(ArgumentError("EMT ensemble schedule indices must be consecutive"))
    end
    implicit_statistics = _implicit_fixed_statistics_requested(parsed)
    implicit_metadata = Dict{Symbol,DeckOutputChannelMetadata}()
    runs = EMTEnsembleRunResult[]
    node_names = Symbol[]
    output_names = Symbol[]
    for schedule in resolved_schedules
        run_deck = deepcopy(parsed)
        _apply_ensemble_schedule!(run_deck, schedule)
        execution = run_deck_emt_execution(run_deck; execution_kwargs...)
        trace = execution.trace
        if isempty(node_names)
            node_names = copy(trace.node_names)
            output_names = copy(trace.output_channel_names)
            if implicit_statistics
                implicit_metadata = _deck_output_channel_metadata_by_name(parsed, trace)
            end
        else
            node_names == trace.node_names &&
                output_names == trace.output_channel_names ||
                throw(ArgumentError("EMT ensemble runs changed their output schema"))
        end
        push!(
            runs,
            EMTEnsembleRunResult(
                schedule,
                copy(trace.node_maximum_values),
                copy(trace.node_maximum_times_s),
                copy(trace.node_minimum_values),
                copy(trace.node_minimum_times_s),
                copy(trace.output_maximum_values),
                copy(trace.output_maximum_times_s),
                copy(trace.output_minimum_values),
                copy(trace.output_minimum_times_s),
                execution.terminal_state,
                _ensemble_extrema_recomputed(trace),
            ),
        )
    end
    statistics = EMTEnsembleChannelStatistics[]
    for (channel, name) in enumerate(node_names)
        push!(
            statistics,
            _ensemble_channel_statistics(
                name,
                :node_voltage,
                Float64[run.node_maximum_values[channel] for run in runs],
                Float64[run.node_minimum_values[channel] for run in runs],
            ),
        )
    end
    for (channel, name) in enumerate(output_names)
        push!(
            statistics,
            _ensemble_channel_statistics(
                name,
                :output,
                Float64[run.output_maximum_values[channel] for run in runs],
                Float64[run.output_minimum_values[channel] for run in runs],
            ),
        )
    end
    dependency_checks = all(
        schedule -> schedule.dependency_invariants_passed,
        resolved_schedules,
    )
    extrema_checks = all(run -> run.extrema_recomputed, runs)
    complete_path = all(
        run -> run.terminal_state.physical_checks_passed,
        runs,
    )
    voltage_distributions = vcat(
        _fixed_peak_voltage_distributions(parsed, node_names, runs; implicit = implicit_statistics),
        _fixed_peak_branch_distributions(EMTPeakVoltageDistribution, :voltage, parsed, output_names, runs),
    )
    current_distributions = _fixed_peak_branch_distributions(
        EMTPeakCurrentDistribution, :current, parsed, output_names, runs,
    )
    power_energy_distributions = vcat(
        _fixed_peak_branch_distributions(EMTPeakPowerEnergyDistribution, :power, parsed, output_names, runs),
        _fixed_peak_branch_distributions(EMTPeakPowerEnergyDistribution, :energy, parsed, output_names, runs),
    )
    if implicit_statistics
        for (distributions, quantity) in (
            (voltage_distributions, :voltage), (current_distributions, :current),
            (power_energy_distributions, :power), (power_energy_distributions, :energy),
        )
            _append_implicit_branch_statistics!(
                distributions, quantity, parsed, implicit_metadata, output_names, runs,
            )
        end
    end
    return EMTEnsembleResult(
        parsed.source,
        UInt64(seed),
        length(resolved_schedules),
        resolved_rules,
        resolved_schedules,
        runs,
        statistics,
        _ensemble_replay_signature(resolved_schedules),
        dependency_checks,
        extrema_checks,
        complete_path,
        dependency_checks && extrema_checks && complete_path,
        voltage_distributions,
        current_distributions,
        power_energy_distributions,
    )
end
