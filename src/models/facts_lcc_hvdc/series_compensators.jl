export ThyristorControlledSeriesCapacitorParameters,
       SeriesCompensatorInitialState,
       SwitchingDetailedSeriesCompensatorStudy,
       detailed_series_compensator_valve_signatures

function detailed_series_compensator_valve_signatures(
    parameters::DetailedConverterSemiconductorParameters,
)
    body = repr(parameters)
    return ntuple(6) do position
        bytes2hex(sha256("tcsc_thyristor_$(position)\n" * body))
    end
end

struct ThyristorControlledSeriesCapacitorParameters
    capacitance_f::Float64
    reactor_resistance_ohm::Float64
    reactor_inductance_h::Float64
    firing_angle_rad::Float64
    provenance::ParameterProvenance

    function ThyristorControlledSeriesCapacitorParameters(;
        capacitance_f::Real,
        reactor_resistance_ohm::Real,
        reactor_inductance_h::Real,
        firing_angle_rad::Real,
        provenance::ParameterProvenance,
    )
        values = Float64.((
            capacitance_f,
            reactor_resistance_ohm,
            reactor_inductance_h,
            firing_angle_rad,
        ))
        all(isfinite, values) && values[1] > 0.0 && values[2] >= 0.0 &&
            values[3] > 0.0 && pi / 2 <= values[4] <= pi || throw(ArgumentError(
            "TCSC requires positive capacitance and reactor inductance, nonnegative resistance and firing angle from pi/2 through pi",
        ))
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "TCSC provenance must describe physical parameters",
        ))
        resonance = inv(sqrt(values[1] * values[3]))
        isfinite(resonance) && resonance > 0.0 || throw(ArgumentError(
            "TCSC capacitor-reactor resonance must be finite and positive",
        ))
        return new(values..., provenance)
    end
end

struct SeriesCompensatorInitialState
    line_current_a::NTuple{3,Float64}
    capacitor_voltage_v::NTuple{3,Float64}
    reactor_current_a::NTuple{3,Float64}
    reactor_conducting::NTuple{6,Bool}

    function SeriesCompensatorInitialState(;
        line_current_a=(0.0, 0.0, 0.0),
        capacitor_voltage_v=(0.0, 0.0, 0.0),
        reactor_current_a=(0.0, 0.0, 0.0),
        reactor_conducting=(false, false, false, false, false, false),
    )
        line_current = Tuple(Float64.(line_current_a))
        capacitor_voltage = Tuple(Float64.(capacitor_voltage_v))
        reactor_current = Tuple(Float64.(reactor_current_a))
        conducting = Tuple(Bool.(reactor_conducting))
        length(line_current) == length(capacitor_voltage) ==
            length(reactor_current) == 3 || throw(DimensionMismatch(
            "TCSC initial electrical state requires three phases",
        ))
        length(conducting) == 6 || throw(DimensionMismatch(
            "TCSC initial valve state requires six antiparallel positions",
        ))
        all(isfinite, (line_current..., capacitor_voltage..., reactor_current...)) ||
            throw(ArgumentError("TCSC initial state must be finite"))
        for phase in 1:3
            pair = conducting[(2phase - 1):(2phase)]
            count(pair) <= 1 || throw(ArgumentError(
                "one TCSC reactor phase cannot conduct through both antiparallel thyristors",
            ))
            current = reactor_current[phase]
            (current > 0.0 ? pair == (true, false) :
             current < 0.0 ? pair == (false, true) : true) || throw(ArgumentError(
                "TCSC reactor-current sign must match its conducting thyristor",
            ))
        end
        return new(line_current, capacitor_voltage, reactor_current, conducting)
    end
end

struct SwitchingDetailedSeriesCompensatorStudy{D}
    specification::FACTSLCCSystemSpecification
    source_phase_peak_voltage_v::Float64
    source_frequency_hz::Float64
    source_resistance_ohm::Float64
    load_resistance_ohm::Float64
    load_inductance_h::Float64
    tcsc::ThyristorControlledSeriesCapacitorParameters
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    initial_state::D
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedSeriesCompensatorStudy(
        specification::FACTSLCCSystemSpecification;
        source_phase_peak_voltage_v::Real,
        source_frequency_hz::Real,
        source_resistance_ohm::Real,
        load_resistance_ohm::Real,
        load_inductance_h::Real,
        tcsc::ThyristorControlledSeriesCapacitorParameters,
        detailed_semiconductor::DetailedConverterSemiconductorParameters,
        initial_state::SeriesCompensatorInitialState=SeriesCompensatorInitialState(),
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        specification.selection.family ===
            ThyristorControlledSeriesCapacitorSystem || throw(ArgumentError(
            "series-compensator study requires the TCSC family",
        ))
        expected_signatures = detailed_series_compensator_valve_signatures(
            detailed_semiconductor,
        )
        all(signature -> signature in specification.constituent_signatures,
            expected_signatures) || throw(ArgumentError(
            "TCSC specification does not bind every detailed thyristor identity",
        ))
        all(command -> command.kind in (FACTSLCCBypass, FACTSLCCBlock,
                FACTSLCCDeblock), specification.event_commands) || throw(ArgumentError(
            "TCSC execution admits only bypass, block and deblock events",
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
            "TCSC source, load and horizon values must be finite with positive electrical data and increasing nonnegative time",
        ))
        isapprox(specification.timing.firing_frequency_hz, values[2];
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "TCSC firing calendar must bind the source frequency",
        ))
        specification.timing.fixed_step_s <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "TCSC timestep must resolve the fastest admitted semiconductor state",
        ))
        steps = (values[7] - values[6]) / specification.timing.fixed_step_s
        isapprox(steps, round(steps); atol=1.0e-10, rtol=1.0e-10) ||
            throw(ArgumentError(
                "TCSC horizon must contain an integer number of fixed steps",
            ))
        facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
            throw(ArgumentError("TCSC specification is not ready"))
        validate_facts_lcc_event_calendar(
            specification;
            start_time_s=values[6],
            stop_time_s=values[7],
            admitted_targets=(:tcsc,),
        )
        return new{typeof(initial_state)}(
            specification,
            values[1:5]...,
            tcsc,
            detailed_semiconductor,
            initial_state,
            values[6:7]...,
        )
    end
end
