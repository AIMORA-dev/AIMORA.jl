using ..Nonlinear: ZincOxideFitResult, _zinc_oxide_single_log_least_squares_fit

const DECK_CASE_SEQUENCE_SUMMARY_SCHEMA = "aimora.deck_case_sequence_summary.v1"

"""
The physical frequency points implied by an FS or LMFS request.

Linear schedules expose a physical step in hertz. Logarithmic schedules expose
the dimensionless geometric ratio without retaining overloaded compatibility
state.
"""
struct DeckFrequencyScanSchedule
    request_line_no::Int
    request_kind::Symbol
    minimum_frequency_hz::Float64
    maximum_frequency_hz::Float64
    points_per_decade::Int
    linear_step_hz::Union{Nothing,Float64}
    geometric_ratio::Float64
    frequencies_hz::Vector{Float64}
end

struct DeckNetworkFrequencyScanPoint
    frequency_hz::Float64
    node_voltage_phasors::Vector{ComplexF64}
    nodal_current_phasors::Vector{ComplexF64}
    source_injection_phasors::Vector{ComplexF64}
    output_voltage_phasors::Vector{ComplexF64}
    residual_max_abs::Float64
    relative_residual_max_abs::Float64
    admittance_symmetry_max_abs_error::Float64
    minimum_dissipative_eigenvalue_s::Float64
    physical_checks_passed::Bool
end

struct DeckNetworkFrequencyScanStudy
    request_line_no::Int
    node_names::Vector{Symbol}
    output_node_indices::Vector{Int}
    frequencies_hz::Vector{Float64}
    points::Vector{DeckNetworkFrequencyScanPoint}
    physical_checks_passed::Bool
end

struct DeckImpulseResponseFitControl
    fit_span_s::Float64
    time_step_s::Float64

    function DeckImpulseResponseFitControl(
        fit_span_s::Real,
        time_step_s::Real,
    )
        span = Float64(fit_span_s)
        step = Float64(time_step_s)
        isfinite(span) && span > 0.0 ||
            throw(ArgumentError("impulse-response fit span must be finite and positive"))
        isfinite(step) && step > 0.0 && step < span ||
            throw(ArgumentError("impulse-response timestep must be positive and shorter than the fit span"))
        return new(span, step)
    end
end

struct DeckLineFrequencyScanStudy
    line_name::Symbol
    mode_index::Int
    frequencies_hz::Vector{Float64}
    characteristic_impedance_ohm::Vector{ComplexF64}
    propagation_without_delay::Vector{ComplexF64}
    physical_checks_passed::Bool
end

struct DeckLineImpulseResponseStudy
    line_name::Symbol
    mode_index::Int
    frequencies_hz::Vector{Float64}
    propagation_fit::LineStepResponseExponentialFitResult
    characteristic_admittance_fit::Union{Nothing,LineStepResponseExponentialFitResult}
    characteristic_admittance_is_constant::Bool
    propagation_dc_value::Float64
    characteristic_admittance_dc_siemens::Float64
    physical_checks_passed::Bool
end

"""One named peak phasor in the fixed-card TACS AC steady-state report."""
struct DeckTACSACSteadyStateRow
    name::Symbol
    unit::Union{Nothing,Symbol}
    phasor::ComplexF64
    magnitude::Float64
    phase_deg::Float64
end

struct DeckTACSACSteadyStateReport
    frequency_hz::Float64
    rows::Vector{DeckTACSACSteadyStateRow}
end

"""A SATURATION 77 fit and its explicit Type 92 input card fragment."""
struct DeckGaplessArresterFitStudy
    request::DeckParser.DeckGaplessArresterFitRequest
    fit::ZincOxideFitResult
    knee_voltage_pu::Float64
    branch_cards::Vector{String}
end

function _run_gapless_arrester_fit(request::DeckParser.DeckGaplessArresterFitRequest)
    fit = _zinc_oxide_single_log_least_squares_fit(
        request.sample_current_a, request.sample_voltage_v, request.reference_voltage_v,
    )
    fit.fit_checks_passed && isfinite(fit.maximum_relative_current_error) || throw(ArgumentError(
        "SATURATION 77 did not produce a finite positive single-law fit",
    ))
    segment = only(fit.segments)
    coefficient = segment.current_coefficient_a
    exponent = segment.voltage_exponent
    knee = (request.minimum_current_a / coefficient)^(1.0 / exponent)
    isfinite(knee) && knee > 0.0 && exponent > 0.0 || throw(ArgumentError(
        "SATURATION 77 fit has no finite positive knee or exponent",
    ))
    cards = [
        "92" * rpad(request.from_node, 6) * rpad(request.to_node, 6) * " "^25 * "5555.",
        @sprintf("%25.15E%25.15E", request.reference_voltage_v, -100.0),
        @sprintf("%25.15E%25.15E%25.15E", coefficient, exponent, knee),
        " "^21 * "9999",
    ]
    return DeckGaplessArresterFitStudy(request, fit, knee, cards)
end

struct DeckAuxiliaryStudyRun
    schedules::Vector{DeckFrequencyScanSchedule}
    network_frequency_scans::Vector{DeckNetworkFrequencyScanStudy}
    line_frequency_scans::Vector{DeckLineFrequencyScanStudy}
    impulse_responses::Vector{DeckLineImpulseResponseStudy}
    line_constants::Union{Nothing,LineConstantsStudyResult}
    handled_requests::Vector{Symbol}
    compatibility_exclusions::Vector{Symbol}
    deferred_requests::Vector{Symbol}
    tacs_ac_steady_state::Union{Nothing,DeckTACSACSteadyStateReport}
    arrester_fit::Union{Nothing,DeckGaplessArresterFitStudy}
    switch_pair_clock_distribution::Union{Nothing,EMTSwitchPairClockDistribution}
end

DeckAuxiliaryStudyRun(args::Vararg{Any,8}) = DeckAuxiliaryStudyRun(args..., nothing, nothing, nothing)
DeckAuxiliaryStudyRun(args::Vararg{Any,9}) = DeckAuxiliaryStudyRun(args..., nothing, nothing)
DeckAuxiliaryStudyRun(args::Vararg{Any,10}) = DeckAuxiliaryStudyRun(args..., nothing)

"""A requested, oriented steady electrical output in peak SI units."""
struct DeckSteadyElectricalPhasorRow
    name::Symbol
    quantity::Symbol
    unit::Symbol
    phasor::ComplexF64
end

struct DeckSteadyElectricalReport
    frequency_hz::Float64
    rows::Vector{DeckSteadyElectricalPhasorRow}
end

struct DeckCaseRun
    case_index::Int
    start_line_no::Int
    end_line_no::Int
    execution_kind::Symbol
    trace::Union{Nothing,DeckEMTTrace}
    auxiliary::DeckAuxiliaryStudyRun
    initialization_report::Union{Nothing,EMTInitializationReport}
    initialization_failure::Union{Nothing,EMTInitializationFailure}
    initialization_source_case_index::Union{Nothing,Int}
    ensemble::Union{Nothing,EMTEnsembleResult}
    statistics_archive::Union{Nothing,EMTStatisticsArchiveReport}
    steady_electrical::Union{Nothing,DeckSteadyElectricalReport}
end

DeckCaseRun(args::Vararg{Any,9}) = DeckCaseRun(args..., nothing, nothing)
DeckCaseRun(args::Vararg{Any,10}) = DeckCaseRun(args..., nothing)
DeckCaseRun(args::Vararg{Any,11}) = DeckCaseRun(args..., nothing)

struct DeckCaseSequenceRun
    source::String
    cases::Vector{DeckCaseRun}
    aborted_case_count::Int
    discarded_card_count::Int
    run_terminated::Bool
    initialization_failure_count::Int
end

function _deck_case_initialization_timing(
    parsed::DeckParser.DeckParseResult,
    initialization::DeckCaseInitialization,
    dt_s::Float64,
    t_end_s::Float64,
    time_horizon::Symbol,
)
    time_horizon in (:arguments, :deck) || throw(ArgumentError(
        "unsupported EMT case-sequence time horizon $time_horizon",
    ))
    timing = time_horizon === :deck ? deck_fixed_step_horizon(parsed) :
        (dt_s=dt_s, t_end_s=t_end_s)
    request = initialization.request
    timestep = request.formulation isa TimestepMatchedFormulation ?
        request.formulation.timestep_s : Float64(timing.dt_s)
    isapprox(
        timestep,
        Float64(timing.dt_s);
        atol=0.0,
        rtol=64.0 * eps(Float64),
    ) || throw(ArgumentError(
        "case-sequence initialization timestep does not match the selected case horizon",
    ))
    horizon = max(Float64(timing.t_end_s), timestep)
    return (; timestep_s=timestep, t_end_s=horizon)
end

function _validate_case_initialization_source!(
    initialization::DeckCaseInitialization,
    case_index::Int,
    accepted_reports::Dict{Int,EMTInitializationReport},
)
    source_case = initialization.mapped_from_case_index
    source_case === nothing && return nothing
    source_case < case_index || throw(ArgumentError(
        "mapped initialization source case must precede its target case",
    ))
    source_report = get(accepted_reports, source_case, nothing)
    source_report === nothing && throw(ArgumentError(
        "mapped initialization source case has no accepted initialization state",
    ))
    operating_point = initialization.request.operating_point
    operating_point.source_state_signature ==
        source_report.deterministic_state_signature || throw(ArgumentError(
        "mapped initialization source-state signature is stale",
    ))
    return nothing
end

function _missing_case_initialization_source_failure(
    initialization::DeckCaseInitialization,
    case_index::Int,
    accepted_reports::Dict{Int,EMTInitializationReport},
)
    source_case = initialization.mapped_from_case_index
    source_case === nothing && return nothing
    source_case < case_index || throw(ArgumentError(
        "mapped initialization source case must precede its target case",
    ))
    haskey(accepted_reports, source_case) && return nothing
    return EMTInitializationFailure(
        :missing_source_initialization_state,
        :case_sequence_initialization,
        :source_state,
        "mapped initialization source case has no accepted initialization state",
        (
            source_case_index=source_case,
            target_case_index=case_index,
        ),
    )
end

function deck_frequency_scan_schedule(row::DeckParser.DeckStudyOptionRequestRow)
    row.request_kind in (:frequency_scan, :line_model_frequency_scan) ||
        throw(ArgumentError("request $(row.request_kind) is not a frequency scan"))
    length(row.numeric_values) == 3 && length(row.integer_values) == 1 ||
        throw(ArgumentError("frequency scan requires FMIN, DELF, FMAX, and N8"))
    fmin, requested_delta, fmax = row.numeric_values
    points_per_decade = only(row.integer_values)
    isfinite(fmin) && fmin > 0.0 ||
        throw(ArgumentError("minimum scan frequency must be finite and positive"))
    isfinite(fmax) && fmax > fmin ||
        throw(ArgumentError("maximum scan frequency must exceed the minimum"))
    points_per_decade >= 0 ||
        throw(ArgumentError("frequency-scan points per decade must be nonnegative"))

    frequencies = Float64[]
    if points_per_decade == 0
        isfinite(requested_delta) && requested_delta > 0.0 ||
            throw(ArgumentError("linear scan delta must be finite and positive"))
        step_count = floor(
            Int,
            (fmax - fmin) / requested_delta +
            32.0 * eps(Float64) * max(abs(fmax / requested_delta), 1.0),
        )
        frequencies = [fmin + index * requested_delta for index in 0:step_count]
        linear_step = requested_delta
        ratio = 1.0
    else
        ratio = exp(log(10.0) / points_per_decade)
        step_count = floor(
            Int,
            log(fmax / fmin) / log(ratio) +
            32.0 * eps(Float64) * max(abs(log(fmax / fmin) / log(ratio)), 1.0),
        )
        frequencies = [fmin * ratio^index for index in 0:step_count]
        linear_step = nothing
    end
    if last(frequencies) > fmax &&
       last(frequencies) <= fmax * (1.0 + 64.0 * eps(Float64))
        frequencies[end] = fmax
    end
    all(isfinite, frequencies) && all(>(0.0), frequencies) ||
        throw(ArgumentError("frequency scan generated invalid samples"))
    issorted(frequencies) && all(diff(frequencies) .> 0.0) ||
        throw(ArgumentError("frequency scan must be strictly increasing"))
    last(frequencies) <= fmax * (1.0 + 64.0 * eps(Float64)) ||
        throw(ArgumentError("frequency scan exceeds its upper bound"))
    return DeckFrequencyScanSchedule(
        row.line_no,
        row.request_kind,
        fmin,
        fmax,
        points_per_decade,
        linear_step,
        ratio,
        frequencies,
    )
end

function _impulse_response_schedule(schedules::Vector{DeckFrequencyScanSchedule})
    candidates = filter(
        schedule ->
            schedule.points_per_decade > 0 && length(schedule.frequencies_hz) >= 4,
        schedules,
    )
    isempty(candidates) && return nothing
    return first(candidates)
end

function _network_frequency_scan_partition(
    parsed::DeckParser.DeckParseResult,
    frequency_hz::Float64,
)
    base = DeckParser.deck_steady_state_frequency_partition(parsed)
    source_frequencies = copy(base.source_frequencies_hz)
    for source_index in base.active_source_row_indices
        source_frequencies[source_index] = frequency_hz
    end
    return DeckParser.DeckSteadyStateFrequencyPartition(
        copy(base.node_source_row_indices),
        fill(frequency_hz, length(base.node_frequencies_hz)),
        copy(base.active_source_row_indices),
        source_frequencies,
        copy(base.source_successor_indices),
        copy.(base.source_groups),
        fill(frequency_hz, length(base.subnetwork_frequencies_hz)),
        copy.(base.subnetwork_node_indices),
        copy(base.inactive_node_indices),
        base.scalar_branch_count,
        base.initially_closed_switch_count,
        copy(base.topology_kinds),
    )
end

function _network_frequency_scan_point(
    parsed::DeckParser.DeckParseResult,
    frequency_hz::Float64,
    output_node_indices::Vector{Int},
)
    node_count = maximum(values(parsed.node_map); init = 0)
    node_count > 0 ||
        throw(ArgumentError("whole-network frequency scan requires at least one network node"))
    partition = _network_frequency_scan_partition(parsed, frequency_hz)
    admittance, rhs, switch_representatives =
        _deck_steady_state_nodal_equations(
            parsed,
            node_count;
            frequency_partition = partition,
        )
    voltage = _solve_grouped_steady_state_admittance(
        admittance,
        rhs,
        switch_representatives,
    )
    nodal_current = admittance * voltage
    residual = nodal_current - rhs
    residual_max = maximum(abs, residual; init = 0.0)
    residual_scale = max(
        norm(rhs, Inf),
        norm(admittance, Inf) * norm(voltage, Inf),
        1.0,
    )
    relative_residual = residual_max / residual_scale
    symmetry_error = maximum(
        abs,
        admittance - transpose(admittance);
        init = 0.0,
    )
    dissipative = Hermitian(0.5 .* (admittance + adjoint(admittance)))
    minimum_dissipative_eigenvalue =
        minimum(eigvals(dissipative); init = 0.0)
    output_voltage = ComplexF64[
        node == 0 ? 0.0 + 0.0im : voltage[node]
        for node in output_node_indices
    ]
    finite_values =
        all(isfinite, real.(voltage)) &&
        all(isfinite, imag.(voltage)) &&
        all(isfinite, real.(nodal_current)) &&
        all(isfinite, imag.(nodal_current))
    physical_checks =
        finite_values &&
        relative_residual <= 1.0e-10 &&
        symmetry_error <= 1.0e-10
    physical_checks || throw(ArgumentError(
        "whole-network frequency scan failed its nodal residual or reciprocity check at $frequency_hz Hz",
    ))
    return DeckNetworkFrequencyScanPoint(
        frequency_hz,
        voltage,
        nodal_current,
        rhs,
        output_voltage,
        residual_max,
        relative_residual,
        symmetry_error,
        minimum_dissipative_eigenvalue,
        physical_checks,
    )
end

function _network_frequency_scan_study(
    parsed::DeckParser.DeckParseResult,
    schedule::DeckFrequencyScanSchedule,
)
    schedule.request_kind == :frequency_scan ||
        throw(ArgumentError("whole-network scan requires a FREQUENCY SCAN schedule"))
    output_node_indices = DeckParser.deck_over16_output_node_indices(parsed)
    points = DeckNetworkFrequencyScanPoint[
        _network_frequency_scan_point(
            parsed,
            frequency_hz,
            output_node_indices,
        )
        for frequency_hz in schedule.frequencies_hz
    ]
    checks =
        length(points) == length(schedule.frequencies_hz) &&
        all(point -> point.physical_checks_passed, points)
    checks ||
        throw(ArgumentError("whole-network frequency scan did not execute every requested point"))
    return DeckNetworkFrequencyScanStudy(
        schedule.request_line_no,
        ordered_node_names(parsed.node_map),
        output_node_indices,
        copy(schedule.frequencies_hz),
        points,
        checks,
    )
end

function _line_impulse_response_study(group, mode, schedule, fit_control)
    frequencies_hz = schedule.frequencies_hz
    angular_frequencies = 2.0 * pi .* vcat(0.0, frequencies_hz)
    propagation = mode.conversion.propagation_without_delay
    impedance = mode.conversion.characteristic_impedance
    propagation_values = Float64[
        real(pole_residue_transfer_value(propagation, im * omega))
        for omega in angular_frequencies
    ]
    admittance_values = Float64[
        real(inv(pole_residue_transfer_value(impedance, im * omega)))
        for omega in angular_frequencies
    ]
    propagation_dc = first(propagation_values)
    admittance_dc = first(admittance_values)
    propagation_dc > 0.0 && admittance_dc > 0.0 ||
        throw(ArgumentError("line impulse response requires positive DC transfer values"))
    propagation_fit = line_step_response_exponential_fit(
        angular_frequencies,
        propagation_values;
        final_value = propagation_dc,
        fit_span_s=fit_control.fit_span_s,
        time_step_s=fit_control.time_step_s,
    )
    admittance_is_constant = all(
        value -> isapprox(value, admittance_dc; rtol=1.0e-12, atol=1.0e-15),
        admittance_values,
    )
    admittance_fit = admittance_is_constant ?
        nothing :
        line_step_response_exponential_fit(
            angular_frequencies,
            admittance_values;
            final_value = admittance_dc,
            fit_span_s=fit_control.fit_span_s,
            time_step_s=fit_control.time_step_s,
            fit_control_mode = -1,
        )
    physical_checks_passed =
        mode.conversion.physical_checks_passed &&
        propagation_fit.fit_executed &&
        (admittance_is_constant || admittance_fit.fit_executed) &&
        isfinite(propagation_fit.normalized_square_error) &&
        (admittance_is_constant || isfinite(admittance_fit.normalized_square_error))
    physical_checks_passed ||
        throw(ArgumentError("line impulse-response physical checks did not pass"))
    return DeckLineImpulseResponseStudy(
        group.name,
        mode.mode_index,
        copy(frequencies_hz),
        propagation_fit,
        admittance_fit,
        admittance_is_constant,
        propagation_dc,
        admittance_dc,
        physical_checks_passed,
    )
end

function _line_frequency_scan_study(group, mode, schedule)
    frequencies_hz = schedule.frequencies_hz
    impedance = ComplexF64[
        pole_residue_transfer_value(
            mode.conversion.characteristic_impedance,
            2.0im * pi * frequency_hz,
        )
        for frequency_hz in frequencies_hz
    ]
    propagation = ComplexF64[
        pole_residue_transfer_value(
            mode.conversion.propagation_without_delay,
            2.0im * pi * frequency_hz,
        )
        for frequency_hz in frequencies_hz
    ]
    physical_checks_passed =
        mode.conversion.physical_checks_passed &&
        all(value -> isfinite(real(value)) && isfinite(imag(value)), impedance) &&
        all(value -> real(value) > 0.0, impedance) &&
        all(value -> isfinite(real(value)) && isfinite(imag(value)), propagation) &&
        all(value -> abs(value) <= 1.0 + 1.0e-10, propagation)
    physical_checks_passed ||
        throw(ArgumentError("line-model frequency-scan physical checks did not pass"))
    return DeckLineFrequencyScanStudy(
        group.name,
        mode.mode_index,
        copy(frequencies_hz),
        impedance,
        propagation,
        physical_checks_passed,
    )
end

const TACS_AC_BUILTIN_REPORT_ROWS = (
    (Symbol(""), nothing), (:TIMEX, :s), (:ISTEP, :dimensionless),
    (:DELTAT, :s), (:FREQHZ, :Hz), (:OMEGAR, :rad_per_s),
    (:ZERO, :dimensionless), (:PLUS1, :dimensionless), (:MINUS1, :dimensionless),
    (:UNITY, :dimensionless), (:INFNTY, :dimensionless), (:PI, :dimensionless),
)

function _deck_tacs_ac_steady_state_report(parsed, handled_requests, deferred_requests)
    request = findfirst(card -> card.kind === :fixed_card_steady_state_report_request,
                        parsed.control_cards)
    request === nothing && return nothing
    sources = parsed.control_system_source_rows
    any(sources) do row
        row.activation_start_time_s < 0.0 &&
            (row.source_type == 14 ||
             (row.source_type in (90, 91) && coalesce(row.amplitude, 0.0) == 0.0))
    end || return nothing
    push!(deferred_requests, :tacs_ac_steady_state_report)
    only(parsed.control_cards[request].tokens) == "1" || return nothing
    all(isempty, (parsed.control_system_function_rows, parsed.control_system_device_rows,
                  parsed.control_system_switch_rows, parsed.control_system_expression_rows)) ||
        return nothing
    all(row -> row.source_type in (11, 14, 24), sources) || return nothing
    active_cosines = filter(sources) do row
        row.source_type == 14 && row.activation_start_time_s < 0.0
    end
    length(active_cosines) == 1 || return nothing
    cosine = _deck_control_system_sinusoidal_signal(only(active_cosines))
    cosine.stop_time_s > 0.0 || return nothing

    # Units are established by the direct, unity-gain named current consumers.
    names = getfield.(sources, :name)
    builtin_names = first.(TACS_AC_BUILTIN_REPORT_ROWS)
    allunique(names) && !any(name -> name in builtin_names, names) || return nothing
    all(parsed.control_system_output_request_rows) do request
        all(name -> name in names || name in builtin_names, request.signal_names)
    end || return nothing
    injections = parsed.over5a_source_rows
    length(injections) == length(names) || return nothing
    all(injections) do row
        row.layout_kind == :fixed_field && row.iform == 60 &&
            row.node_value < 0 && row.crest == 1.0 && iszero(row.sfreq)
    end || return nothing
    Set(getfield.(injections, :node)) == Set(names) || return nothing

    # Builtins and the other independent source rows have no component at
    # the active cosine's AC frequency in the fixed-card steady-state table.
    rows = DeckTACSACSteadyStateRow[
        DeckTACSACSteadyStateRow(name, unit, 0.0im, 0.0, 0.0)
        for (name, unit) in TACS_AC_BUILTIN_REPORT_ROWS
    ]
    phasor = sinusoidal_control_signal_phasor(cosine)
    for name in names
        value = name == cosine.name ? phasor : 0.0im
        phase_deg = iszero(value) ? 0.0 : rad2deg(angle(value))
        push!(rows, DeckTACSACSteadyStateRow(name, :A, value, abs(value), phase_deg))
    end
    pop!(deferred_requests)
    push!(handled_requests, :tacs_ac_steady_state_report)
    return DeckTACSACSteadyStateReport(cosine.frequency_hz, rows)
end

function _require_supported_semlyen_setup(parsed::DeckParser.DeckParseResult)
    any(row -> row.request_kind === :semlyen_setup, parsed.study_option_request_rows) &&
        throw(ArgumentError("SEMLYEN SETUP coefficient generation is unsupported"))
    return nothing
end

function run_deck_auxiliary_studies(
    parsed::DeckParser.DeckParseResult;
    arrester_fit_request::Union{Nothing,DeckParser.DeckGaplessArresterFitRequest}=nothing,
    switch_clock_schedules::Union{Nothing,AbstractVector{EMTSwitchEventSchedule}}=nothing,
    impulse_response_fit_control::Union{
        Nothing,
        DeckImpulseResponseFitControl,
    }=nothing,
)
    assert_deck_valid!(parsed)
    _require_supported_semlyen_setup(parsed)
    if _clock_pair_statistics_requested(parsed)
        distribution = _switch_pair_clock_distribution(parsed, switch_clock_schedules)
        return DeckAuxiliaryStudyRun(
            DeckFrequencyScanSchedule[], DeckNetworkFrequencyScanStudy[],
            DeckLineFrequencyScanStudy[], DeckLineImpulseResponseStudy[], nothing,
            [:switch_pair_clock_statistics], Symbol[], Symbol[], nothing, nothing, distribution,
        )
    elseif switch_clock_schedules !== nothing
        throw(ArgumentError("supplied switch clock schedules require a clock-only STATISTICS case"))
    end
    rows = DeckParser.deck_study_option_request_rows(parsed)
    simulation_control_rows =
        DeckParser.deck_simulation_control_request_rows(parsed)
    schedules = DeckFrequencyScanSchedule[
        deck_frequency_scan_schedule(row)
        for row in rows
        if row.request_kind in (:frequency_scan, :line_model_frequency_scan)
    ]
    requested_kinds = Set(getfield.(rows, :request_kind))
    simulation_control_kinds =
        Set(getfield.(simulation_control_rows, :request_kind))
    groups = DeckParser.deck_rational_frequency_line_groups(parsed)
    network_frequency_scans = DeckNetworkFrequencyScanStudy[]
    line_frequency_scans = DeckLineFrequencyScanStudy[]
    impulse_responses = DeckLineImpulseResponseStudy[]
    handled_requests = Symbol[]
    compatibility_exclusions = Symbol[]
    deferred_requests = Symbol[]
    line_constants = if !isempty(
        DeckParser.deck_line_constants_physical_conductors(parsed),
    ) || !isempty(DeckParser.deck_line_constants_frequency_cards(parsed))
        run_line_constants_study(parsed)
    else
        nothing
    end

    if line_constants !== nothing
        if line_constants.modal_result !== nothing
            push!(handled_requests, :line_constants_modal_output)
        elseif line_constants.modal_output_unavailable !== nothing
            push!(deferred_requests, :line_constants_modal_output)
        end
    end

    line_model_schedules = filter(
        schedule -> schedule.request_kind == :line_model_frequency_scan,
        schedules,
    )
    if !isempty(line_model_schedules)
        if isempty(groups)
            push!(deferred_requests, :line_model_frequency_scan_model)
        else
            for schedule in line_model_schedules, group in groups, mode in group.modes
                push!(
                    line_frequency_scans,
                    _line_frequency_scan_study(group, mode, schedule),
                )
            end
        end
    end

    for schedule in schedules
        schedule.request_kind == :frequency_scan || continue
        push!(
            network_frequency_scans,
            _network_frequency_scan_study(parsed, schedule),
        )
        push!(handled_requests, :whole_network_frequency_scan)
    end

    if :hauer_impulse_response_setup in requested_kinds
        schedule = _impulse_response_schedule(schedules)
        if schedule === nothing
            push!(deferred_requests, :impulse_response_logarithmic_scan)
        elseif isempty(groups)
            push!(deferred_requests, :impulse_response_line_model)
        elseif impulse_response_fit_control === nothing
            push!(deferred_requests, :impulse_response_fit_control)
        else
            for group in groups, mode in group.modes
                push!(
                    impulse_responses,
                    _line_impulse_response_study(
                        group,
                        mode,
                        schedule,
                        impulse_response_fit_control,
                    ),
                )
            end
        end
    end
    # MIDOV1 only reset scratch/output units in the monolithic executable.
    # Each Julia study already owns isolated output streams and typed archives,
    # so the request is satisfied without emulating global file units.
    :file_request in requested_kinds &&
        push!(handled_requests, :isolated_output_file_lifecycle)
    # CONVERT ZNO rewrote pre-M37 card layouts and was never a simulation
    # model. Keep it visible as an explicit retired input-conversion utility,
    # not as a silently deferred production side effect.
    :zinc_oxide_format_conversion in requested_kinds &&
        push!(compatibility_exclusions, :pre_m37_zinc_oxide_card_converter)
    # CHANGE SWITCH (special request 37) invoked OVER41/CRDCHG only to
    # rewrite pre-M37 type-91/92/93 input cards into newer formats. It
    # never participated in a simulation. Keep the accepted request visible
    # as a retired input-conversion utility instead of treating CRDCHG as
    # transformer-parameter behavior or a deferred runtime effect.
    :switch_pseudononlinear_conversion in simulation_control_kinds &&
        push!(
            compatibility_exclusions,
            :pre_m37_switch_pseudononlinear_card_converter,
        )
    tacs_ac_steady_state =
        _deck_tacs_ac_steady_state_report(parsed, handled_requests, deferred_requests)
    arrester_fit = arrester_fit_request === nothing ? nothing :
        _run_gapless_arrester_fit(arrester_fit_request)
    arrester_fit === nothing || push!(handled_requests, :gapless_arrester_fit)
    return DeckAuxiliaryStudyRun(
        schedules,
        network_frequency_scans,
        line_frequency_scans,
        impulse_responses,
        line_constants,
        unique(handled_requests),
        unique(compatibility_exclusions),
        unique(deferred_requests),
        tacs_ac_steady_state,
        arrester_fit,
    )
end

function _case_execution_kind(
    parsed::DeckParser.DeckParseResult,
    auxiliary::DeckAuxiliaryStudyRun,
)
    has_auxiliary_request = !isempty(
        DeckParser.deck_study_option_request_rows(parsed),
    )
    if auxiliary.arrester_fit !== nothing
        return :gapless_arrester_fit
    elseif auxiliary.switch_pair_clock_distribution !== nothing
        return :switch_pair_clock_statistics
    elseif auxiliary.line_constants !== nothing
        return :line_constants
    elseif !isempty(parsed.elements)
        return has_auxiliary_request ? :emt_with_auxiliary : :emt
    elseif has_auxiliary_request
        return :auxiliary
    elseif isempty(parsed.node_map)
        return :metadata_only
    end
    throw(ArgumentError(
        "case $(parsed.source) has model nodes but no ordinary-network or auxiliary execution owner",
    ))
end

function _deck_scalar_rl_steady_report_branch(parsed, time_horizon)
    time_horizon === :deck && iszero(DeckParser.deck_fixed_time_horizon_options(parsed).tmax_s) ||
        return nothing
    _deck_uses_scalar_reactive_ac_startup(parsed) &&
        length(parsed.over5a_source_rows) == 1 &&
        length(parsed.over2_branch_rows) == 1 &&
        length(parsed.node_map) == 1 &&
        isempty(parsed.node_initial_condition_rows) &&
        isempty(DeckParser.deck_fixed_source_constraint_rows(parsed)) || return nothing
    source = only(parsed.over5a_source_rows)
    row = only(parsed.over2_branch_rows)
    source.layout_kind === :fixed_field && source.iform == 14 && source.tstart < 0.0 &&
        row.layout_kind === :fixed_compact_implied_decimal && row.branch_type == 0 &&
        row.output_code in (1, 2, 3) || return nothing
    branch = parsed.elements[findfirst(==(row.name), parsed.element_names)]
    branch isa SeriesRLBranch && branch.r > 0.0 && branch.l > 0.0 &&
        (branch.a, branch.b) in ((source.node_value, 0), (0, source.node_value)) ||
        return nothing
    return branch
end

function _deck_scalar_rl_steady_report(parsed, branch, sample)
    phasors = sample.node_voltage_phasors
    frequency = sample.steady_state_frequency_hz
    from = branch.a == 0 ? 0.0 : phasors[branch.a]
    to = branch.b == 0 ? 0.0 : phasors[branch.b]
    branch_voltage = from - to
    branch_current = branch_voltage / complex(branch.r, 2pi * frequency * branch.l)
    rows = DeckSteadyElectricalPhasorRow[
        DeckSteadyElectricalPhasorRow(channel.name, :node_voltage, :V, phasors[parsed.node_map[channel.node]])
        for channel in parsed.over16_output_channels
    ]
    append!(rows, [
        DeckSteadyElectricalPhasorRow(output.name, :branch_voltage, :V, branch_voltage)
        for output in parsed.over16_branch_voltage_outputs
    ])
    append!(rows, [
        DeckSteadyElectricalPhasorRow(output.name, :branch_current, :A, branch_current)
        for output in parsed.over16_branch_current_outputs
    ])
    return DeckSteadyElectricalReport(frequency, rows)
end

"""
Execute each case in deck order. A fixed-card ensemble uses its own deck horizon
and returns its realizations in `DeckCaseRun.ensemble`. Ordinary cases return a
single `DeckCaseRun.trace`. A supported SATURATION 77 case returns generated cards
in `DeckCaseRun.auxiliary.arrester_fit.branch_cards` for explicit use in a
separate EMT case. Ensemble seeding and optional SANDNM table input follow
`run_deck_emt_ensemble`. SOS and TABULATE use `statistics_archive_directory`
for complete, explicit-ID SYSTEMATIC archives. TABULATE returns a typed
`DeckCaseRun.statistics_archive` without executing an EMT case.
Supported zero-duration scalar R-L cases in the fixed deck horizon also
return the requested peak SI phasors in `DeckCaseRun.steady_electrical`.

Clock-only STATISTICS takes explicit `switch_clock_schedules` by case index
and returns the distribution in the auxiliary result. The deck's declared
unit identifies the supplied-time mode. The caller supplies the commands.
"""
function run_deck_case_sequence_emt(
    sequence::DeckParser.DeckCaseSequence;
    dt_s::Float64=20e-6,
    t_end_s::Float64=0.0,
    time_horizon::Symbol=:arguments,
    output_schedule::Symbol=:all_steps,
    ensemble_seed::Integer=0,
    statistics_archive_directory::Union{Nothing,AbstractString}=nothing,
    bpa_sandnm_table::Union{Nothing,NTuple{100,Float32}}=nothing,
    switch_clock_schedules::AbstractDict{<:Integer,<:AbstractVector{EMTSwitchEventSchedule}}=
        Dict{Int,Vector{EMTSwitchEventSchedule}}(),
    impulse_response_fit_control::Union{
        Nothing,
        DeckImpulseResponseFitControl,
    }=nothing,
    initializations::AbstractDict{<:Integer,<:DeckCaseInitialization}=
        Dict{Int,DeckCaseInitialization}(),
)
    random_cases = map(sequence.cases) do data_case
        rows = DeckParser.deck_control_system_expression_rows(data_case.parsed)
        return any(row -> occursin(r"\bRAN\s*\("i, row.expression), rows)
    end
    if any(random_cases) && any(
        data_case -> DeckParser.deck_output_schedule_options(data_case.parsed).energization_count != 0,
        sequence.cases,
    )
        throw(ArgumentError("TACS RAN with statistical energization requires a shared switching stream"))
    end
    random_word = Ref(Int64(1))
    runs = DeckCaseRun[]
    accepted_initialization_reports = Dict{Int,EMTInitializationReport}()
    known_case_indices = Set(data_case.case_index for data_case in sequence.cases)
    all(case_index -> Int(case_index) in known_case_indices, keys(initializations)) ||
        throw(ArgumentError(
            "case-sequence initialization map contains an unknown case index",
        ))
    all(case_index -> Int(case_index) in known_case_indices, keys(switch_clock_schedules)) ||
        throw(ArgumentError("supplied switch clock schedules contain an unknown case index"))
    for (data_case, uses_random) in zip(sequence.cases, random_cases)
        parsed = data_case.parsed
        assert_deck_valid!(parsed)
        auxiliary = run_deck_auxiliary_studies(
            parsed;
            arrester_fit_request = data_case.arrester_fit_request,
            impulse_response_fit_control,
            switch_clock_schedules=get(switch_clock_schedules, data_case.case_index, nothing),
        )
        execution_kind = _case_execution_kind(parsed, auxiliary)
        initialization = get(initializations, data_case.case_index, nothing)
        initialization_report = nothing
        initialization_failure = nothing
        initialization_source_case_index = nothing
        trace = nothing
        ensemble = nothing
        statistics_archive = nothing
        steady_electrical = nothing
        energizations = DeckParser.deck_output_schedule_options(parsed).energization_count
        salvage_id = _statistics_salvage_id(parsed)
        tabulation_id = data_case.statistics_tabulation_id
        if tabulation_id !== nothing
            initialization === nothing || throw(ArgumentError("TABULATE does not execute an EMT initialization"))
            path = _statistics_archive_path(statistics_archive_directory, tabulation_id)
            statistics_archive = _read_statistics_archive(path, tabulation_id)
            execution_kind = :statistics_tabulation
            push!(auxiliary.handled_requests, :statistics_tabulation)
        elseif execution_kind === :switch_pair_clock_statistics
            initialization === nothing || throw(ArgumentError(
                "case initialization was supplied for clock-only STATISTICS",
            ))
        elseif !iszero(energizations)
            execution_kind in (:emt, :emt_with_auxiliary) || throw(ArgumentError(
                "case $(data_case.case_index) declares energizations without an EMT model",
            ))
            initialization === nothing || throw(ArgumentError(
                "case-sequence initialization is unsupported for a fixed-card ensemble",
            ))
            if energizations > 0 && _fixed_statistics_sampling_options(parsed) === nothing
                throw(ArgumentError("positive energization count requires supported fixed STATISTICS sampling"))
            end
            archive_path = if salvage_id !== nothing
                _validate_statistics_salvage_scope(parsed, energizations)
                path = _statistics_archive_path(statistics_archive_directory, salvage_id)
                ispath(path) && throw(ArgumentError("statistics archive $salvage_id already exists"))
                path
            else
                nothing
            end
            ensemble = run_deck_emt_ensemble(
                parsed;
                seed=ensemble_seed,
                bpa_sandnm_table,
                execution_kwargs=(time_horizon=:deck, output_schedule=output_schedule),
            )
            execution_kind = :emt_ensemble
            if archive_path !== nothing
                statistics_archive = _write_statistics_archive(archive_path, salvage_id, parsed, ensemble)
                push!(auxiliary.handled_requests, :statistics_output_salvage)
            end
        elseif salvage_id !== nothing
            throw(ArgumentError("SOS requires a supported negative-NENERG SYSTEMATIC case"))
        elseif execution_kind in (:emt, :emt_with_auxiliary)
            case_random_word = uses_random ? random_word : nothing
            if initialization === nothing
                branch = _deck_scalar_rl_steady_report_branch(parsed, time_horizon)
                if branch === nothing
                    trace = _run_deck_emt(
                        parsed;
                        dt_s,
                        t_end_s,
                        time_horizon,
                        output_schedule,
                        case_random_word,
                    )
                else
                    workspace = EMTStudyWorkspace(prepare_emt_study(parsed;
                        dt_s, t_end_s, time_horizon, output_schedule))
                    trace = evaluate_emt_study!(workspace)
                    steady_electrical = _deck_scalar_rl_steady_report(
                        parsed, branch, workspace.runtime.steady_state_initial_sample,
                    )
                end
            else
                initialization_source_case_index =
                    initialization.mapped_from_case_index
                initialization_failure =
                    _missing_case_initialization_source_failure(
                        initialization,
                        data_case.case_index,
                        accepted_initialization_reports,
                    )
                if initialization_failure !== nothing
                    execution_kind = :emt_initialization_failed
                else
                    _validate_case_initialization_source!(
                        initialization,
                        data_case.case_index,
                        accepted_initialization_reports,
                    )
                    timing = _deck_case_initialization_timing(
                        parsed,
                        initialization,
                        dt_s,
                        t_end_s,
                        time_horizon,
                    )
                    initialized = initialize_emt_study(
                        parsed,
                        initialization.request;
                        t_end_s=timing.t_end_s,
                        output_schedule,
                    )
                    initialization_report = initialized.report
                    initialization_failure = initialized.failure
                    if initialization_accepted(initialized)
                        accepted_initialization_reports[data_case.case_index] =
                            initialized.report
                        workspace = EMTStudyWorkspace(initialized.prepared)
                        context = workspace.runtime.context
                        uses_random && _seed_deck_case_random_stream!(context, random_word[])
                        trace = evaluate_emt_study!(workspace)
                        uses_random && (random_word[] = _deck_case_terminal_random_word(context))
                        execution_kind = execution_kind === :emt ?
                            :initialized_emt : :initialized_emt_with_auxiliary
                    else
                        execution_kind = :emt_initialization_failed
                    end
                end
            end
        elseif initialization !== nothing
            throw(ArgumentError(
                "case initialization was supplied for a non-EMT case",
            ))
        end
        push!(
            runs,
            DeckCaseRun(
                data_case.case_index,
                data_case.start_line_no,
                data_case.end_line_no,
                execution_kind,
                trace,
                auxiliary,
                initialization_report,
                initialization_failure,
                initialization_source_case_index,
                ensemble,
                statistics_archive,
                steady_electrical,
            ),
        )
    end
    return DeckCaseSequenceRun(
        sequence.source,
        runs,
        sequence.aborted_case_count,
        sequence.discarded_card_count,
        sequence.run_terminated,
        count(data_case -> data_case.initialization_failure !== nothing, runs),
    )
end

function deck_case_sequence_result(run::DeckCaseSequenceRun; elapsed_s::Float64=0.0)
    executed_count = count(
        data_case -> data_case.trace !== nothing || data_case.ensemble !== nothing,
        run.cases,
    )
    schedule_count = sum(
        data_case -> length(data_case.auxiliary.schedules),
        run.cases;
        init=0,
    )
    line_frequency_scan_count = sum(
        data_case -> length(data_case.auxiliary.line_frequency_scans),
        run.cases;
        init=0,
    )
    network_frequency_scan_count = sum(
        data_case -> length(data_case.auxiliary.network_frequency_scans),
        run.cases;
        init=0,
    )
    impulse_response_count = sum(
        data_case -> length(data_case.auxiliary.impulse_responses),
        run.cases;
        init=0,
    )
    line_constants_count = count(
        data_case -> data_case.auxiliary.line_constants !== nothing,
        run.cases,
    )
    deferred = unique(vcat(
        [data_case.auxiliary.deferred_requests for data_case in run.cases]...,
        Symbol[],
    ))
    exclusions = unique(vcat(
        [data_case.auxiliary.compatibility_exclusions for data_case in run.cases]...,
        Symbol[],
    ))
    warnings = StudyWarning[
        study_warning(
            request,
            "The deck sequence retained an explicit deferred auxiliary request: $(request).",
        )
        for request in deferred
    ]
    append!(
        warnings,
        StudyWarning[
            study_warning(
                data_case.initialization_failure.code,
                data_case.initialization_failure.message,
            )
            for data_case in run.cases
            if data_case.initialization_failure !== nothing
        ],
    )
    append!(
        warnings,
        StudyWarning[
            study_warning(
                exclusion,
                "The request is an explicitly retired input-conversion utility, not a production simulation effect: $(exclusion).",
            )
            for exclusion in exclusions
        ],
    )
    return study_result(
        :emt;
        status=isempty(warnings) ? :ok : :warning,
        quantities=[
            result_quantity(:case_count, length(run.cases); unit="count"),
            result_quantity(:executed_emt_case_count, executed_count; unit="count"),
            result_quantity(:aborted_case_count, run.aborted_case_count; unit="count"),
            result_quantity(
                :initialization_failure_count,
                run.initialization_failure_count;
                unit="count",
            ),
            result_quantity(:frequency_scan_count, schedule_count; unit="count"),
            result_quantity(
                :whole_network_frequency_scan_count,
                network_frequency_scan_count;
                unit="count",
            ),
            result_quantity(
                :line_model_frequency_scan_count,
                line_frequency_scan_count;
                unit="count",
            ),
            result_quantity(
                :line_impulse_response_count,
                impulse_response_count;
                unit="count",
            ),
            result_quantity(
                :line_constants_case_count,
                line_constants_count;
                unit="count",
            ),
            result_quantity(:elapsed_s, elapsed_s; unit="s"),
        ],
        assumptions=[
            study_assumption(
                :case_state_ownership,
                "isolated";
                description="Every accepted data case owns a separate parsed model and runtime state.",
            ),
            study_assumption(
                :external_reference_in_runtime,
                false;
                description="The external reference executable is comparison evidence only.",
            ),
        ],
        warnings,
        metadata=Dict{Symbol,Any}(
            :source => run.source,
            :run_terminated => run.run_terminated,
            :discarded_card_count => run.discarded_card_count,
            :deferred_requests => deferred,
            :compatibility_exclusions => exclusions,
        ),
    )
end

_toml_text(value::AbstractString) = sprint(show, String(value))

function write_deck_case_sequence_summary(
    path::AbstractString,
    run::DeckCaseSequenceRun;
    elapsed_s::Float64=0.0,
)
    result = deck_case_sequence_result(run; elapsed_s)
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "schema = ", _toml_text(DECK_CASE_SEQUENCE_SUMMARY_SCHEMA))
        println(io, "source = ", _toml_text(run.source))
        println(io, "status = ", _toml_text(String(result.status)))
        println(io, "case_count = ", length(run.cases))
        println(io, "aborted_case_count = ", run.aborted_case_count)
        println(io, "discarded_card_count = ", run.discarded_card_count)
        println(io, "run_terminated = ", run.run_terminated)
        println(io, "initialization_failure_count = ", run.initialization_failure_count)
        println(io, "elapsed_s = ", elapsed_s)
        for data_case in run.cases
            println(io)
            println(io, "[[cases]]")
            println(io, "case_index = ", data_case.case_index)
            println(io, "start_line_no = ", data_case.start_line_no)
            println(io, "end_line_no = ", data_case.end_line_no)
            println(
                io,
                "execution_kind = ",
                _toml_text(String(data_case.execution_kind)),
            )
            println(io, "emt_executed = ", data_case.trace !== nothing || data_case.ensemble !== nothing)
            if data_case.ensemble !== nothing
                println(io, "ensemble_energization_count = ", data_case.ensemble.energization_count)
            end
            println(
                io,
                "initialization_status = ",
                _toml_text(
                    data_case.initialization_report !== nothing ?
                    String(data_case.initialization_report.status) :
                    data_case.initialization_failure !== nothing ? "failed" :
                    "not_requested",
                ),
            )
            println(
                io,
                "initialization_source_case_index = ",
                data_case.initialization_source_case_index === nothing ? 0 :
                    data_case.initialization_source_case_index,
            )
            println(
                io,
                "initialization_state_signature = ",
                _toml_text(
                    data_case.initialization_report === nothing ? "" :
                    data_case.initialization_report.deterministic_state_signature,
                ),
            )
            println(
                io,
                "initialization_failure_code = ",
                _toml_text(
                    data_case.initialization_failure === nothing ? "" :
                    String(data_case.initialization_failure.code),
                ),
            )
            println(
                io,
                "frequency_scan_count = ",
                length(data_case.auxiliary.schedules),
            )
            println(
                io,
                "whole_network_frequency_scan_count = ",
                length(data_case.auxiliary.network_frequency_scans),
            )
            println(
                io,
                "whole_network_frequency_sample_count = ",
                sum(
                    scan -> length(scan.points),
                    data_case.auxiliary.network_frequency_scans;
                    init=0,
                ),
            )
            println(
                io,
                "line_model_frequency_scan_count = ",
                length(data_case.auxiliary.line_frequency_scans),
            )
            println(
                io,
                "frequency_sample_count = ",
                sum(
                    scan -> length(scan.frequencies_hz),
                    data_case.auxiliary.line_frequency_scans;
                    init=0,
                ),
            )
            println(
                io,
                "frequency_schedules_hz = [",
                join(
                    [
                        "[" * join(string.(schedule.frequencies_hz), ", ") * "]"
                        for schedule in data_case.auxiliary.schedules
                    ],
                    ", ",
                ),
                "]",
            )
            println(
                io,
                "impulse_response_count = ",
                length(data_case.auxiliary.impulse_responses),
            )
            println(
                io,
                "impulse_response_fit_errors = [",
                join(
                    string.(
                        getfield.(
                            getfield.(
                                data_case.auxiliary.impulse_responses,
                                :propagation_fit,
                            ),
                            :normalized_square_error,
                        ),
                    ),
                    ", ",
                ),
                "]",
            )
            println(
                io,
                "handled_requests = [",
                join(
                    _toml_text.(String.(data_case.auxiliary.handled_requests)),
                    ", ",
                ),
                "]",
            )
            println(
                io,
                "compatibility_exclusions = [",
                join(
                    _toml_text.(
                        String.(data_case.auxiliary.compatibility_exclusions),
                    ),
                    ", ",
                ),
                "]",
            )
            println(
                io,
                "deferred_requests = [",
                join(
                    _toml_text.(String.(data_case.auxiliary.deferred_requests)),
                    ", ",
                ),
                "]",
            )
            tacs_report = data_case.auxiliary.tacs_ac_steady_state
            if tacs_report !== nothing
                println(io, "tacs_ac_frequency_hz = ", tacs_report.frequency_hz)
                println(io, "tacs_ac_rows = [")
                for row in tacs_report.rows
                    unit = row.unit === nothing ? "" : String(row.unit)
                    println(io, "  {name = ", _toml_text(String(row.name)),
                            ", unit = ", _toml_text(unit),
                            ", real = ", real(row.phasor), ", imaginary = ", imag(row.phasor),
                            ", magnitude = ", row.magnitude, ", phase_deg = ", row.phase_deg, "},")
                end
                println(io, "]")
            end
            electrical_report = data_case.steady_electrical
            if electrical_report !== nothing
                println(io, "steady_electrical_frequency_hz = ", electrical_report.frequency_hz)
                println(io, "steady_electrical_rows = [")
                for row in electrical_report.rows
                    println(io, "  {name = ", _toml_text(String(row.name)),
                            ", quantity = ", _toml_text(String(row.quantity)),
                            ", unit = ", _toml_text(String(row.unit)),
                            ", real = ", real(row.phasor), ", imaginary = ", imag(row.phasor),
                            ", magnitude = ", abs(row.phasor), ", phase_deg = ", rad2deg(angle(row.phasor)), "},")
                end
                println(io, "]")
            end
            if data_case.trace !== nothing
                println(
                    io,
                    "final_voltage_pu = [",
                    join(string.(data_case.trace.voltage_pu[:, end]), ", "),
                    "]",
                )
            end
        end
    end
    return path
end
