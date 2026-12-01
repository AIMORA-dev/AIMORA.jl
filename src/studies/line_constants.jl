module LineConstantsStudy

using Printf

using ..DeckParser:
    DeckLineConstantsFrequencyCard,
    DeckLineConstantsPhysicalConductor,
    DeckParseResult,
    assert_deck_valid!,
    deck_line_constants_frequency_cards,
    deck_line_constants_physical_conductors,
    line_constants_metric_units
using ..Lines:
    LINE_FOOT_LENGTH_M,
    LINE_INCH_LENGTH_M,
    LINE_MILE_LENGTH_M,
    OverheadLineConductor,
    OverheadLineConstants,
    cable_frequency_scan_loop_schedule,
    overhead_line_constants

export LineConstantsStudyResult,
       run_line_constants_study,
       write_line_constants_report

struct LineConstantsStudyResult
    source::String
    physical_conductors::Vector{DeckLineConstantsPhysicalConductor}
    frequency_results::Vector{OverheadLineConstants}
    physical_checks_passed::Bool
    metric_report::Bool
end

LineConstantsStudyResult(source, conductors, results, passed) =
    LineConstantsStudyResult(source, conductors, results, passed, false)

function _overhead_line_conductor(row::DeckLineConstantsPhysicalConductor)
    return OverheadLineConductor(
        row.phase_number,
        row.skin_effect_type,
        row.resistance_ohm_per_mile,
        row.reactance_type,
        row.reactance_or_gmr,
        row.diameter_inches * 0.0254,
        row.horizontal_ft * 0.3048,
        row.average_height_ft * 0.3048;
        name = row.conductor_name,
        relative_permeability = row.relative_permeability,
    )
end

function _line_constants_card_frequencies(card::DeckLineConstantsFrequencyCard)
    iszero(card.frequency_decade_count) && return [card.frequency_hz]
    if card.frequency_decade_count != 1 || card.points_per_decade <= 0 ||
       card.punch_request != 0 || card.line_model_punch_request != 0 ||
       card.modal_output_flag != 0 || card.transform_output_flag != 0 ||
       any(!iszero, card.alternate_punch_flags) ||
       card.historical_earth_layers !== nothing ||
       !(card.frequency_hz > 0 && isfinite(10.0 * card.frequency_hz))
        throw(ArgumentError(
            "line constants scan requires one positive geometric decade without punch, modal, transform or alternate output",
        ))
    end
    return cable_frequency_scan_loop_schedule(
        card.frequency_hz, card.frequency_decade_count, card.points_per_decade,
    ).frequencies_hz
end

function run_line_constants_study(parsed::DeckParseResult)
    assert_deck_valid!(parsed)
    physical_rows = deck_line_constants_physical_conductors(parsed)
    frequency_cards = deck_line_constants_frequency_cards(parsed)
    isempty(physical_rows) &&
        throw(ArgumentError("deck contains no accepted LINE CONSTANTS conductor rows"))
    isempty(frequency_cards) &&
        throw(ArgumentError("deck contains no accepted LINE CONSTANTS frequency rows"))
    conductors = OverheadLineConductor[
        _overhead_line_conductor(row) for row in physical_rows
    ]
    # Extracted fitting setup cards retain their three declared sample frequencies.
    # Their scan controls belong to the separate fitting setup owner.
    embedded = any(parsed.control_cards) do card
        card.kind === :fixed_card_line_constants_section_end &&
            any(token -> lowercase(token) == "imbedded", card.tokens)
    end
    has_scan = !embedded && any(card -> !iszero(card.frequency_decade_count), frequency_cards)
    if has_scan && (length(frequency_cards) != 1 || !isempty(parsed.elements))
        throw(ArgumentError("line constants scan requires a standalone study with one frequency card"))
    end
    frequencies_by_card = has_scan ? _line_constants_card_frequencies.(frequency_cards) :
        [[card.frequency_hz] for card in frequency_cards]
    results = OverheadLineConstants[
        overhead_line_constants(
            conductors,
            card.earth_resistivity_ohm_m,
            frequency;
            conductance_mho_per_mile = card.conductance_mho_per_mile,
            earth_return_correction_tolerance = card.carson_correction_factor,
            segmented_shield_wires = card.alternate_punch_flags[4] > 0,
            historical_earth_layers = card.historical_earth_layers,
            fixed_solid_skin_resistance = true,
        )
        for (card, frequencies) in zip(frequency_cards, frequencies_by_card)
        for frequency in frequencies
    ]
    checks =
        all(result -> result.physical_checks_passed, results) &&
        all(
            ((result, frequency),) -> result.frequency_hz == frequency,
            zip(results, Iterators.flatten(frequencies_by_card)),
        )
    return LineConstantsStudyResult(
        parsed.source,
        physical_rows,
        results,
        checks,
        line_constants_metric_units(parsed),
    )
end

function _write_real_matrix(
    io::IO,
    title::AbstractString,
    matrix::AbstractMatrix{<:Real},
    unit::AbstractString,
)
    println(io)
    println(io, title, " (", unit, ")")
    for row in axes(matrix, 1)
        @printf(io, "%3d", row)
        for column in axes(matrix, 2)
            @printf(io, " %16.8e", matrix[row, column])
        end
        println(io)
    end
    return nothing
end

function _write_complex_matrix(
    io::IO,
    title::AbstractString,
    matrix::AbstractMatrix{<:Complex},
    unit::AbstractString,
)
    println(io)
    println(io, title, " (", unit, ")")
    for row in axes(matrix, 1)
        @printf(io, "%3d", row)
        for column in axes(matrix, 2)
            @printf(
                io,
                " %16.8e%+16.8ej",
                real(matrix[row, column]),
                imag(matrix[row, column]),
            )
        end
        println(io)
    end
    return nothing
end

function _write_conductor_table(io::IO, result::LineConstantsStudyResult)
    println(io)
    println(io, "PHYSICAL CONDUCTORS")
    metric = result.metric_report
    per_length = metric ? 1000 / LINE_MILE_LENGTH_M : 1.0
    diameter_scale = metric ? 100 * LINE_INCH_LENGTH_M : 1.0
    position_scale = metric ? LINE_FOOT_LENGTH_M : 1.0
    heading = metric ? "R(OHM/KM) DIAMETER(CM) X(M) HEIGHT(M)" :
                       "R(OHM/MILE) DIAMETER(IN) X(FT) HEIGHT(FT)"
    println(io, "ROW PHASE BUNDLE ", heading, " NAME")
    for (index, row) in enumerate(result.physical_conductors)
        @printf(
            io,
            "%3d %5d %6d %11.6f %12.6f %10.4f %10.4f",
            index,
            row.phase_number,
            row.bundle_ordinal,
            row.resistance_ohm_per_mile * per_length,
            row.diameter_inches * diameter_scale,
            row.horizontal_ft * position_scale,
            row.average_height_ft * position_scale,
        )
        isempty(row.conductor_name) ? println(io) : println(io, ' ', row.conductor_name)
    end
    return nothing
end

function _write_frequency_result(io::IO, result::OverheadLineConstants, metric::Bool)
    length_unit = metric ? "KM" : "MILE"
    per_length = metric ? 1000 / LINE_MILE_LENGTH_M : 1.0
    println(io)
    println(io, "FREQUENCY RESULT")
    @printf(io, "FREQUENCY_HZ %.12g\n", result.frequency_hz)
    @printf(io, "EARTH_RESISTIVITY_OHM_M %.12g\n", result.earth_resistivity_ohm_m)
    @printf(
        io,
        "EARTH_RETURN_CORRECTION_TOLERANCE %.12g\n",
        result.earth_return_correction_tolerance,
    )
    println(
        io,
        "EARTH_RETURN_CORRECTION_APPLIED ",
        result.earth_return_correction_applied,
    )
    @printf(io, "CONDUCTANCE_MHO_PER_%s %.12g\n", length_unit,
            result.conductance_mho_per_mile * per_length)
    println(io, "PHASE_COUNT ", result.phase_count)
    println(io, "GROUNDED_CONDUCTOR_COUNT ", result.grounded_conductor_count)

    _write_real_matrix(
        io,
        "CAPACITANCE MATRIX FOR PHYSICAL CONDUCTORS",
        result.physical_capacitance_matrix_f_per_mile * per_length,
        "F/$length_unit",
    )
    _write_real_matrix(
        io,
        "CAPACITANCE MATRIX FOR EQUIVALENT PHASE CONDUCTORS",
        result.equivalent_phase_capacitance_matrix_f_per_mile * per_length,
        "F/$length_unit",
    )
    _write_complex_matrix(
        io,
        "CAPACITANCE MATRIX FOR SEQUENCE COMPONENTS",
        result.sequence_capacitance_matrix_f_per_mile * per_length,
        "F/$length_unit",
    )
    _write_complex_matrix(
        io,
        "IMPEDANCE MATRIX FOR PHYSICAL CONDUCTORS",
        result.physical_impedance_matrix_ohm_per_mile * per_length,
        "OHM/$length_unit",
    )
    _write_complex_matrix(
        io,
        "IMPEDANCE MATRIX FOR EQUIVALENT PHASE CONDUCTORS",
        result.equivalent_phase_impedance_matrix_ohm_per_mile * per_length,
        "OHM/$length_unit",
    )
    _write_complex_matrix(
        io,
        "IMPEDANCE MATRIX FOR SEQUENCE COMPONENTS",
        result.sequence_impedance_matrix_ohm_per_mile * per_length,
        "OHM/$length_unit",
    )
    _write_complex_matrix(
        io,
        "INVERTED IMPEDANCE MATRIX FOR PHYSICAL CONDUCTORS",
        result.physical_inverse_impedance_matrix_mho_mile / per_length,
        "MHO-$length_unit",
    )

    println(io)
    println(
        io,
        "SEQUENCE |ZC|(OHM) ANGLE(DEG) ATTEN(DB/$length_unit) VELOCITY($length_unit/S) " *
        "WAVELENGTH($length_unit) R(OHM/$length_unit) X(OHM/$length_unit) B(MHO/$length_unit)",
    )
    for row in result.sequence_constants
        @printf(
            io,
            "%-8s %12.5f %11.5f %15.7g %16.7g %16.7g %13.7g %13.7g %13.7g\n",
            String(row.sequence),
            row.surge_impedance_magnitude_ohm,
            row.surge_impedance_angle_deg,
            row.attenuation_db_per_mile * per_length,
            row.velocity_miles_per_s / per_length,
            row.wavelength_miles / per_length,
            row.resistance_ohm_per_mile * per_length,
            row.reactance_ohm_per_mile * per_length,
            row.susceptance_mho_per_mile * per_length,
        )
    end
    println(io, "PHYSICAL_CHECKS_PASSED ", result.physical_checks_passed)
    return nothing
end

function write_line_constants_report(
    path::AbstractString,
    result::LineConstantsStudyResult,
)
    result.physical_checks_passed ||
        throw(ArgumentError("line-constants study physical checks did not pass"))
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "AIMORA OVERHEAD LINE CONSTANTS")
        println(io, "SOURCE ", result.source)
        _write_conductor_table(io, result)
        for frequency_result in result.frequency_results
            _write_frequency_result(io, frequency_result, result.metric_report)
        end
    end
    return abspath(path)
end

end
