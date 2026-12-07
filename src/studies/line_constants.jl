module LineConstantsStudy

using Printf
using LinearAlgebra: Diagonal, diag, norm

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
    LineModalSolution,
    cable_frequency_scan_loop_schedule,
    line_modal_solution,
    overhead_line_constants

export LineConstantsStudyResult,
       LineConstantsModalResult,
       run_line_constants_study,
       write_line_constants_report

"""
Complex modal line constants in SI units. If `T = solution.transform.modal_to_phase`,
phase voltage is `T * modal_voltage` and phase current is `transpose(inv(T)) *
modal_current`. The transpose is the dual for reciprocal line equations.
"""
struct LineConstantsModalResult
    frequency_hz::Float64
    solution::LineModalSolution
    series_impedance_ohm_per_m::Vector{ComplexF64}
    shunt_admittance_s_per_m::Vector{ComplexF64}
    characteristic_impedance_ohm::Vector{ComplexF64}
end

struct LineConstantsStudyResult
    source::String
    physical_conductors::Vector{DeckLineConstantsPhysicalConductor}
    frequency_results::Vector{OverheadLineConstants}
    physical_checks_passed::Bool
    metric_report::Bool
    modal_result::Union{Nothing,LineConstantsModalResult}
    modal_output_unavailable::Union{Nothing,String}
end

LineConstantsStudyResult(source, conductors, results, passed) =
    LineConstantsStudyResult(source, conductors, results, passed, false)
LineConstantsStudyResult(source, conductors, results, passed, metric_report) =
    LineConstantsStudyResult(source, conductors, results, passed, metric_report, nothing, nothing)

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

function _line_constants_modal_result(result::OverheadLineConstants)
    series = result.equivalent_phase_impedance_matrix_ohm_per_mile / LINE_MILE_LENGTH_M
    # The ordinary overhead study uses a capacitive phase shunt, as
    # reflected in the accepted sequence rows. The frequency-card
    # conductance is retained for separate fitting and reporting callers.
    shunt = (im * result.angular_frequency_rad_s / LINE_MILE_LENGTH_M) *
        result.equivalent_phase_capacitance_matrix_f_per_mile
    solution = line_modal_solution(series * shunt, result.frequency_hz)
    voltage = solution.transform.modal_to_phase
    inverse_voltage = solution.transform.phase_to_modal
    modal_series = inverse_voltage * series * transpose(inverse_voltage)
    modal_shunt = transpose(voltage) * shunt * voltage
    z = diag(modal_series)
    y = diag(modal_shunt)
    roots = solution.propagation_roots
    # The independent modes must account for both accepted phase matrices.
    for (phase, reconstructed) in (
        (series, voltage * Diagonal(z) * transpose(voltage)),
        (shunt, transpose(inverse_voltage) * Diagonal(y) * inverse_voltage),
    )
        norm(phase - reconstructed, Inf) <= 1e-10 * norm(phase, Inf) ||
            throw(ArgumentError("LINE CONSTANTS modal transform does not reconstruct the phase matrices"))
    end
    return LineConstantsModalResult(result.frequency_hz, solution, z, y, z ./ roots)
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
    modal_requested = !embedded && any(frequency_cards) do card
        !iszero(card.modal_output_flag) || !iszero(card.transform_output_flag)
    end
    metric_report = line_constants_metric_units(parsed)
    modal_output_unavailable = nothing
    if modal_requested
        if length(frequency_cards) != 1 || !isempty(parsed.elements) || metric_report
            modal_output_unavailable = "Modal output requires a standalone English single-frequency study."
        else
            card = only(frequency_cards)
            phase_indices = Set(row.phase_number for row in physical_rows if row.phase_number > 0)
            if !(card.modal_output_flag == 1 && card.transform_output_flag == 0 &&
                 iszero(card.frequency_decade_count) && card.frequency_hz > 0 &&
                 iszero(card.punch_request) && iszero(card.line_model_punch_request) &&
                 all(iszero, card.alternate_punch_flags) && card.historical_earth_layers === nothing &&
                 phase_indices == Set(1:3))
                modal_output_unavailable = "Modal output requires IMODAL=1 and three phases without transform, earth-layer, scan or punch overrides."
            end
        end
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
        metric_report,
        modal_requested && modal_output_unavailable === nothing ?
            _line_constants_modal_result(only(results)) : nothing,
        modal_output_unavailable,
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

function _write_modal_result(io::IO, result::LineConstantsModalResult)
    println(io, "\nCOMPLEX MODAL LINE CONSTANTS")
    @printf(io, "FREQUENCY_HZ %.12g\n", result.frequency_hz)
    transform = result.solution.transform
    _write_complex_matrix(io, "PHASE VOLTAGE FROM MODAL VOLTAGE", transform.modal_to_phase, "1")
    _write_complex_matrix(io, "PHASE CURRENT FROM MODAL CURRENT",
        transpose(transform.phase_to_modal), "1")
    println(io, "\nMODE SERIES_Z(OHM/M) SHUNT_Y(S/M) CHARACTERISTIC_Z(OHM) PROPAGATION(1/M)")
    for i in eachindex(result.series_impedance_ohm_per_m)
        @printf(io, "%3d", i)
        for value in (result.series_impedance_ohm_per_m[i], result.shunt_admittance_s_per_m[i],
                      result.characteristic_impedance_ohm[i], result.solution.propagation_roots[i])
            @printf(io, " %16.8e%+16.8ej", real(value), imag(value))
        end
        println(io)
    end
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
        result.modal_result === nothing || _write_modal_result(io, result.modal_result)
        result.modal_output_unavailable === nothing ||
            println(io, "\nMODAL OUTPUT UNAVAILABLE ", result.modal_output_unavailable)
    end
    return abspath(path)
end

end
