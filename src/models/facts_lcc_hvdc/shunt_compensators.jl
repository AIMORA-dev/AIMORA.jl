export ThyristorControlledReactorParameters,
       ThyristorSwitchedCapacitorParameters,
       ShuntCompensatorInitialState,
       SwitchingDetailedShuntCompensatorStudy,
       detailed_shunt_compensator_valve_signatures

struct ThyristorControlledReactorParameters
    resistance_ohm::Float64
    inductance_h::Float64
    firing_angle_rad::Float64
    provenance::ParameterProvenance

    function ThyristorControlledReactorParameters(;
        resistance_ohm::Real,
        inductance_h::Real,
        firing_angle_rad::Real,
        provenance::ParameterProvenance,
    )
        values = Float64.((resistance_ohm, inductance_h, firing_angle_rad))
        all(isfinite, values) && values[1] >= 0.0 && values[2] > 0.0 &&
            pi / 2 <= values[3] <= pi || throw(ArgumentError(
            "TCR requires finite nonnegative resistance, positive inductance and firing angle from pi/2 through pi",
        ))
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "TCR provenance must describe physical parameters",
        ))
        return new(values..., provenance)
    end
end

struct ThyristorSwitchedCapacitorParameters
    resistance_ohm::Float64
    damping_inductance_h::Float64
    capacitance_f::Float64
    connection_angle_rad::Float64
    provenance::ParameterProvenance

    function ThyristorSwitchedCapacitorParameters(;
        resistance_ohm::Real,
        damping_inductance_h::Real,
        capacitance_f::Real,
        connection_angle_rad::Real=pi / 2,
        provenance::ParameterProvenance,
    )
        values = Float64.((
            resistance_ohm,
            damping_inductance_h,
            capacitance_f,
            connection_angle_rad,
        ))
        all(isfinite, values) && values[1] >= 0.0 && values[2] >= 0.0 &&
            values[3] > 0.0 && 0.0 <= values[4] < 2pi || throw(ArgumentError(
            "TSC requires finite passive data, positive capacitance and a connection angle in [0, 2pi)",
        ))
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "TSC provenance must describe physical parameters",
        ))
        return new(values..., provenance)
    end
end

struct ShuntCompensatorInitialState
    tcr_current_a::NTuple{3,Float64}
    tsc_current_a::NTuple{3,Float64}
    tsc_capacitor_voltage_v::NTuple{3,Float64}
    tcr_conducting::NTuple{6,Bool}
    tsc_conducting::NTuple{6,Bool}

    function ShuntCompensatorInitialState(;
        tcr_current_a=(0.0, 0.0, 0.0),
        tsc_current_a=(0.0, 0.0, 0.0),
        tsc_capacitor_voltage_v=(0.0, 0.0, 0.0),
        tcr_conducting=(false, false, false, false, false, false),
        tsc_conducting=(false, false, false, false, false, false),
    )
        tcr_current = Tuple(Float64.(tcr_current_a))
        tsc_current = Tuple(Float64.(tsc_current_a))
        capacitor_voltage = Tuple(Float64.(tsc_capacitor_voltage_v))
        tcr_state = Tuple(Bool.(tcr_conducting))
        tsc_state = Tuple(Bool.(tsc_conducting))
        length(tcr_current) == length(tsc_current) == length(capacitor_voltage) == 3 ||
            throw(DimensionMismatch("shunt-compensator initial electrical state requires three phases"))
        length(tcr_state) == length(tsc_state) == 6 || throw(DimensionMismatch(
            "shunt-compensator initial valve state requires six antiparallel positions per branch family",
        ))
        all(isfinite, (tcr_current..., tsc_current..., capacitor_voltage...)) ||
            throw(ArgumentError("shunt-compensator initial state must be finite"))
        return new(tcr_current, tsc_current, capacitor_voltage, tcr_state, tsc_state)
    end
end

function detailed_shunt_compensator_valve_signatures(
    parameters::DetailedConverterSemiconductorParameters,
    family::FACTSLCCSystemFamily,
)
    valve_count = family === StaticVarCompensatorSystem ? 12 :
        family in (ThyristorControlledReactorSystem,
            ThyristorSwitchedCapacitorSystem) ? 6 : throw(ArgumentError(
            "detailed shunt-compensator valve signatures require TCR, TSC or SVC",
        ))
    body = repr(parameters)
    return ntuple(valve_count) do position
        bytes2hex(sha256("shunt_compensator_thyristor_$(position)\n" * body))
    end
end

struct SwitchingDetailedShuntCompensatorStudy{R,C,D}
    specification::FACTSLCCSystemSpecification
    source_phase_peak_voltage_v::Float64
    source_frequency_hz::Float64
    source_resistance_ohm::Float64
    tcr::R
    tsc::C
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    initial_state::D
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedShuntCompensatorStudy(
        specification::FACTSLCCSystemSpecification;
        source_phase_peak_voltage_v::Real,
        source_frequency_hz::Real,
        source_resistance_ohm::Real,
        tcr::Union{Nothing,ThyristorControlledReactorParameters}=nothing,
        tsc::Union{Nothing,ThyristorSwitchedCapacitorParameters}=nothing,
        detailed_semiconductor::DetailedConverterSemiconductorParameters,
        initial_state::ShuntCompensatorInitialState=ShuntCompensatorInitialState(),
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        family = specification.selection.family
        family in (
            ThyristorControlledReactorSystem,
            ThyristorSwitchedCapacitorSystem,
            StaticVarCompensatorSystem,
        ) || throw(ArgumentError(
            "shunt-compensator study requires TCR, TSC or TCR-plus-TSC SVC",
        ))
        (family === ThyristorControlledReactorSystem) == (tcr !== nothing && tsc === nothing) ||
            (family === ThyristorSwitchedCapacitorSystem) ==
                (tcr === nothing && tsc !== nothing) ||
            (family === StaticVarCompensatorSystem) ==
                (tcr !== nothing && tsc !== nothing) || throw(ArgumentError(
            "shunt-compensator family must bind its exact TCR and TSC branch set",
        ))
        expected_signatures = detailed_shunt_compensator_valve_signatures(
            detailed_semiconductor,
            family,
        )
        all(signature -> signature in specification.constituent_signatures,
            expected_signatures) || throw(ArgumentError(
            "shunt-compensator specification does not bind every detailed thyristor identity",
        ))
        for phase in 1:3
            tcr_pair = initial_state.tcr_conducting[(2phase - 1):(2phase)]
            tsc_pair = initial_state.tsc_conducting[(2phase - 1):(2phase)]
            count(tcr_pair) <= 1 && count(tsc_pair) <= 1 || throw(ArgumentError(
                "one shunt branch cannot conduct through both antiparallel thyristors",
            ))
            tcr_current = initial_state.tcr_current_a[phase]
            tsc_current = initial_state.tsc_current_a[phase]
            (tcr_current > 0.0 ? tcr_pair == (true, false) :
             tcr_current < 0.0 ? tcr_pair == (false, true) : true) ||
                throw(ArgumentError(
                    "initial TCR current sign must match its conducting thyristor direction",
                ))
            (tsc_current > 0.0 ? tsc_pair == (true, false) :
             tsc_current < 0.0 ? tsc_pair == (false, true) : true) ||
                throw(ArgumentError(
                    "initial TSC current sign must match its conducting thyristor direction",
                ))
        end
        tcr === nothing && (
            all(iszero, initial_state.tcr_current_a) &&
            !any(initial_state.tcr_conducting)
        ) || tcr !== nothing || throw(ArgumentError(
            "a study without a TCR cannot carry TCR initial state",
        ))
        tsc === nothing && (
            all(iszero, initial_state.tsc_current_a) &&
            all(iszero, initial_state.tsc_capacitor_voltage_v) &&
            !any(initial_state.tsc_conducting)
        ) || tsc !== nothing || throw(ArgumentError(
            "a study without a TSC cannot carry TSC initial state",
        ))
        all(command -> command.kind in (
                FACTSLCCReferenceStep,
                FACTSLCCBranchConnection,
                FACTSLCCBlock,
                FACTSLCCDeblock,
            ), specification.event_commands) || throw(ArgumentError(
            "the shunt-compensator slice admits only reference, branch-connection, block and deblock events",
        ))
        values = Float64.((
            source_phase_peak_voltage_v,
            source_frequency_hz,
            source_resistance_ohm,
            start_time_s,
            stop_time_s,
        ))
        all(isfinite, values) && values[1] > 0.0 && values[2] > 0.0 &&
            values[3] > 0.0 && values[4] >= 0.0 && values[5] > values[4] ||
            throw(ArgumentError(
                "shunt-compensator source and horizon values must be finite with positive source data and increasing nonnegative time",
            ))
        isapprox(specification.timing.firing_frequency_hz, values[2];
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "shunt-compensator firing calendar must bind the source frequency",
        ))
        specification.timing.fixed_step_s <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "shunt-compensator timestep must resolve the fastest admitted semiconductor state",
        ))
        steps = (values[5] - values[4]) / specification.timing.fixed_step_s
        isapprox(steps, round(steps); atol=1.0e-10, rtol=1.0e-10) ||
            throw(ArgumentError(
                "shunt-compensator horizon must contain an integer number of fixed steps",
            ))
        facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
            throw(ArgumentError("shunt-compensator specification is not ready"))
        validate_facts_lcc_event_calendar(
            specification;
            start_time_s=values[4],
            stop_time_s=values[5],
            admitted_targets=(:tcr, :tsc, :svc, :ac_bus),
        )
        return new{typeof(tcr),typeof(tsc),typeof(initial_state)}(
            specification,
            values[1:3]...,
            tcr,
            tsc,
            detailed_semiconductor,
            initial_state,
            values[4:5]...,
        )
    end
end
