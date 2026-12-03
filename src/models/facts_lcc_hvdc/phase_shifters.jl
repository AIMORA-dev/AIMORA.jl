export ThyristorSwitchedQuadratureTap,
       QuadraturePhaseShifterInitialState,
       SwitchingDetailedQuadraturePhaseShifterStudy,
       detailed_quadrature_phase_shifter_valve_signatures,
       quadrature_phase_shifter_constituent_signatures

struct ThyristorSwitchedQuadratureTap
    identity::Symbol
    polarity::Int8
    injection_ratio::Float64
    provenance::ParameterProvenance

    function ThyristorSwitchedQuadratureTap(
        identity::Symbol,
        polarity::Integer;
        injection_ratio::Real,
        provenance::ParameterProvenance,
    )
        isempty(String(identity)) && throw(ArgumentError(
            "quadrature phase-shifter tap identity must not be empty",
        ))
        polarity_value = Int8(polarity)
        polarity_value in (-1, 1) || throw(ArgumentError(
            "quadrature phase-shifter tap polarity must be -1 or +1",
        ))
        ratio = Float64(injection_ratio)
        isfinite(ratio) && 0.0 < ratio <= 0.5 || throw(ArgumentError(
            "quadrature phase-shifter injection ratio must lie in (0, 0.5]",
        ))
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "quadrature phase-shifter tap provenance must describe a physical parameter",
        ))
        return new(identity, polarity_value, ratio, provenance)
    end
end

struct QuadraturePhaseShifterInitialState
    line_current_a::NTuple{3,Float64}
    conducting_state::NTuple{12,Bool}

    function QuadraturePhaseShifterInitialState(;
        line_current_a=(0.0, 0.0, 0.0),
        conducting_state=ntuple(_ -> false, 12),
    )
        currents = Tuple(Float64.(line_current_a))
        conducting = Tuple(Bool.(conducting_state))
        length(currents) == 3 || throw(DimensionMismatch(
            "quadrature phase-shifter initial line current requires three phases",
        ))
        length(conducting) == 12 || throw(DimensionMismatch(
            "quadrature phase-shifter initial valve state requires twelve positions",
        ))
        all(isfinite, currents) || throw(ArgumentError(
            "quadrature phase-shifter initial line current must be finite",
        ))
        for phase in 1:3
            lead = conducting[(4phase - 3):(4phase - 2)]
            lag = conducting[(4phase - 1):(4phase)]
            count(lead) <= 1 && count(lag) <= 1 && !(any(lead) && any(lag)) ||
                throw(ArgumentError(
                    "one phase-shifter phase cannot conduct both directions or both tap polarities",
                ))
        end
        return new(currents, conducting)
    end
end

function detailed_quadrature_phase_shifter_valve_signatures(
    parameters::DetailedConverterSemiconductorParameters,
)
    body = repr(parameters)
    return ntuple(12) do position
        bytes2hex(sha256("quadrature_phase_shifter_thyristor_$(position)\n" * body))
    end
end

function quadrature_phase_shifter_constituent_signatures(
    parameters::DetailedConverterSemiconductorParameters,
    excitation_transformer::TransformerApparatusPreparation,
    injection_transformer::TransformerApparatusPreparation,
)
    return (
        detailed_quadrature_phase_shifter_valve_signatures(parameters)...,
        transformer_apparatus_signature(excitation_transformer.specification),
        excitation_transformer.preparation_signature_sha256,
        transformer_apparatus_signature(injection_transformer.specification),
        injection_transformer.preparation_signature_sha256,
    )
end

struct SwitchingDetailedQuadraturePhaseShifterStudy{X,I,T,D}
    specification::FACTSLCCSystemSpecification
    source_phase_peak_voltage_v::Float64
    source_frequency_hz::Float64
    source_resistance_ohm::Float64
    load_resistance_ohm::Float64
    load_inductance_h::Float64
    excitation_transformer::X
    injection_transformer::I
    taps::T
    initial_tap_identity::Symbol
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    initial_state::D
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedQuadraturePhaseShifterStudy(
        specification::FACTSLCCSystemSpecification;
        source_phase_peak_voltage_v::Real,
        source_frequency_hz::Real,
        source_resistance_ohm::Real,
        load_resistance_ohm::Real,
        load_inductance_h::Real,
        excitation_transformer::TransformerApparatusPreparation,
        injection_transformer::TransformerApparatusPreparation,
        taps,
        initial_tap_identity::Symbol,
        detailed_semiconductor::DetailedConverterSemiconductorParameters,
        initial_state::QuadraturePhaseShifterInitialState=
            QuadraturePhaseShifterInitialState(),
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        specification.selection.family ===
            ThyristorSwitchedQuadraturePhaseShifterSystem || throw(ArgumentError(
            "quadrature phase-shifter study requires its exact system family",
        ))
        for (label, preparation) in (
            (:excitation, excitation_transformer),
            (:injection, injection_transformer),
        )
            preparation.specification.phase_count == 3 || throw(ArgumentError(
                "$label phase-shifter transformer must be explicitly three-phase",
            ))
            preparation.specification.tier in (
                LowFrequencyTerminalTier,
                BCTRANTerminalTier,
            ) || throw(ArgumentError(
                "$label phase-shifter transformer requires a physical terminal-matrix transformer tier",
            ))
            length(preparation.terminal_order) == 9 || throw(DimensionMismatch(
                "$label phase-shifter transformer must expose exactly nine declared terminals",
            ))
            preparation.effective_linear_inductance_h !== nothing || throw(ArgumentError(
                "$label phase-shifter transformer must retain finite physical winding inductance",
            ))
        end
        tap_values = Tuple(taps)
        length(tap_values) == 2 &&
            all(tap -> tap isa ThyristorSwitchedQuadratureTap, tap_values) ||
            throw(ArgumentError(
                "quadrature phase shifter requires exactly one declared lead and one lag tap",
            ))
        identities = getfield.(tap_values, :identity)
        length(unique(identities)) == 2 && initial_tap_identity in identities ||
            throw(ArgumentError(
                "quadrature phase-shifter tap identities must be unique and include the initial tap",
            ))
        Set(Int.(getfield.(tap_values, :polarity))) == Set((-1, 1)) ||
            throw(ArgumentError(
                "quadrature phase-shifter tap set must contain one lead and one lag polarity",
            ))
        isapprox(
            tap_values[1].injection_ratio,
            tap_values[2].injection_ratio;
            atol=0.0,
            rtol=16eps(Float64),
        ) || throw(ArgumentError(
            "lead and lag phase-shifter taps must declare the same physical magnitude",
        ))
        required_signatures = quadrature_phase_shifter_constituent_signatures(
            detailed_semiconductor,
            excitation_transformer,
            injection_transformer,
        )
        all(signature -> signature in specification.constituent_signatures,
            required_signatures) || throw(ArgumentError(
            "quadrature phase-shifter specification does not bind every valve and transformer preparation",
        ))
        values = Float64.((
            source_phase_peak_voltage_v,
            source_frequency_hz,
            source_resistance_ohm,
            load_resistance_ohm,
            load_inductance_h,
            start_time_s,
            stop_time_s,
        ))
        all(isfinite, values) && all(>(0.0), values[1:5]) && values[6] >= 0.0 &&
            values[7] > values[6] || throw(ArgumentError(
            "quadrature phase-shifter source, load and horizon values must be finite with positive electrical data and increasing nonnegative time",
        ))
        isapprox(specification.timing.firing_frequency_hz, values[2];
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "quadrature phase-shifter firing calendar must bind the source frequency",
        ))
        step = specification.timing.fixed_step_s
        for preparation in (excitation_transformer, injection_transformer)
            isapprox(preparation.specification.settings.timestep_s, step;
                atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
                "quadrature phase-shifter transformers must bind the system fixed step",
            ))
            isapprox(preparation.initial_time_s, values[6];
                atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
                "quadrature phase-shifter transformer preparations must bind the study start time",
            ))
        end
        step <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "quadrature phase-shifter timestep must resolve the fastest admitted semiconductor state",
        ))
        steps = (values[7] - values[6]) / step
        isapprox(steps, round(steps); atol=1.0e-10, rtol=1.0e-10) ||
            throw(ArgumentError(
                "quadrature phase-shifter horizon must contain an integer number of fixed steps",
            ))
        allowed_polarities = Set(Int.(getfield.(tap_values, :polarity)))
        all(command -> command.kind in (
                FACTSLCCReferenceStep,
                FACTSLCCBlock,
                FACTSLCCDeblock,
            ), specification.event_commands) || throw(ArgumentError(
            "quadrature phase-shifter execution admits only tap-reference, block and deblock events",
        ))
        for command in specification.event_commands
            if command.kind === FACTSLCCReferenceStep
                command.target === :phase_shifter_tap &&
                    isinteger(command.value) && Int(command.value) in allowed_polarities ||
                    throw(ArgumentError(
                        "quadrature phase-shifter tap events require a declared lead or lag polarity",
                    ))
            else
                command.target === :phase_shifter || throw(ArgumentError(
                    "quadrature phase-shifter block events require the phase_shifter target",
                ))
            end
        end
        facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
            throw(ArgumentError("quadrature phase-shifter specification is not ready"))
        validate_facts_lcc_event_calendar(
            specification;
            start_time_s=values[6],
            stop_time_s=values[7],
            admitted_targets=(:phase_shifter_tap, :phase_shifter),
        )
        return new{
            typeof(excitation_transformer),
            typeof(injection_transformer),
            typeof(tap_values),
            typeof(initial_state),
        }(
            specification,
            values[1:5]...,
            excitation_transformer,
            injection_transformer,
            tap_values,
            initial_tap_identity,
            detailed_semiconductor,
            initial_state,
            values[6:7]...,
        )
    end
end
