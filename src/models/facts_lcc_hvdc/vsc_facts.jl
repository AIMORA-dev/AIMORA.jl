export SwitchingDetailedSTATCOMStudy,
       SwitchingDetailedSSSCStudy,
       detailed_vsc_facts_device_signatures,
       detailed_statcom_constituent_signatures,
       detailed_sssc_constituent_signatures

function detailed_vsc_facts_device_signatures(
    parameters::DetailedConverterSemiconductorParameters,
)
    controlled, freewheel = detailed_chopper_semiconductor_signatures(parameters)
    return ntuple(12) do position
        family = isodd(position) ? controlled : freewheel
        bytes2hex(sha256("vsc_facts_device_$(position)\n" * family))
    end
end

function detailed_statcom_constituent_signatures(
    parameters::DetailedConverterSemiconductorParameters,
    vsc_parameters::ExtendedVSCParameters,
    coupling_transformer::TransformerApparatusPreparation,
)
    return (
        detailed_vsc_facts_device_signatures(parameters)...,
        _facts_lcc_signature(:extended_vsc_parameters, vsc_parameters),
        transformer_apparatus_signature(coupling_transformer.specification),
        coupling_transformer.preparation_signature_sha256,
    )
end

function detailed_sssc_constituent_signatures(
    parameters::DetailedConverterSemiconductorParameters,
    vsc_parameters::ExtendedVSCParameters,
    injection_transformer::TransformerApparatusPreparation,
)
    return (
        detailed_vsc_facts_device_signatures(parameters)...,
        _facts_lcc_signature(:extended_vsc_parameters, vsc_parameters),
        transformer_apparatus_signature(injection_transformer.specification),
        injection_transformer.preparation_signature_sha256,
    )
end

struct SwitchingDetailedSTATCOMStudy{V,P,T}
    specification::FACTSLCCSystemSpecification
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    background_load_resistance_ohm::Float64
    vsc_parameters::V
    plant_request::P
    coupling_transformer::T
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedSTATCOMStudy(
        specification::FACTSLCCSystemSpecification;
        source_phase_peak_voltage_v::Real,
        source_resistance_ohm::Real,
        background_load_resistance_ohm::Real,
        vsc_parameters::ExtendedVSCParameters,
        plant_request::ExtendedVSCPlantRequest,
        coupling_transformer::TransformerApparatusPreparation,
        detailed_semiconductor::DetailedConverterSemiconductorParameters,
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        specification.selection.family ===
            TwoLevelStaticSynchronousCompensatorSystem || throw(ArgumentError(
            "STATCOM study requires the exact two-level STATCOM family",
        ))
        parameters = validate_extended_vsc_parameters(vsc_parameters)
        parameters.filter.family === SeriesLFilter || throw(ArgumentError(
            "the first physical STATCOM slice requires its explicit accepted series-L filter",
        ))
        parameters.wire_form === ThreeWireForm || throw(ArgumentError(
            "the first physical STATCOM slice requires an explicit three-wire bridge",
        ))
        coupling_transformer.specification.phase_count == 3 || throw(ArgumentError(
            "STATCOM coupling transformer must be explicitly three-phase",
        ))
        coupling_transformer.specification.tier in (
            LowFrequencyTerminalTier,
            BCTRANTerminalTier,
        ) || throw(ArgumentError(
            "STATCOM coupling transformer requires a physical terminal-matrix transformer tier",
        ))
        length(coupling_transformer.terminal_order) == 6 || throw(DimensionMismatch(
            "STATCOM coupling transformer must expose three converter and three grid terminals",
        ))
        coupling_transformer.effective_linear_inductance_h !== nothing ||
            throw(ArgumentError(
                "STATCOM coupling transformer must retain finite physical winding inductance",
            ))
        required_signatures = detailed_statcom_constituent_signatures(
            detailed_semiconductor,
            parameters,
            coupling_transformer,
        )
        all(signature -> signature in specification.constituent_signatures,
            required_signatures) || throw(ArgumentError(
            "STATCOM specification does not bind every device, controller and transformer preparation",
        ))
        values = Float64.((
            source_phase_peak_voltage_v,
            source_resistance_ohm,
            background_load_resistance_ohm,
            start_time_s,
            stop_time_s,
        ))
        all(isfinite, values) && all(>(0.0), values[1:3]) && values[4] >= 0.0 &&
            values[5] > values[4] || throw(ArgumentError(
            "STATCOM source, background load and horizon must be finite with positive electrical data and increasing nonnegative time",
        ))
        step = specification.timing.fixed_step_s
        isapprox(parameters.timestep_s, step; atol=0.0, rtol=16eps(Float64)) ||
            throw(ArgumentError("STATCOM VSC and system timesteps must agree"))
        isapprox(values[1], sqrt(2.0 / 3.0) * parameters.grid_line_line_rms_v;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM source peak and accepted VSC grid RMS voltage must agree",
        ))
        isapprox(values[2], parameters.grid_source_resistance_ohm;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM source and accepted VSC grid-source resistance must agree",
        ))
        isapprox(values[3], parameters.grid_load_resistance_ohm;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM background and accepted VSC grid-load resistance must agree",
        ))
        isapprox(parameters.frequency_hz, specification.timing.firing_frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM VSC frequency must bind the system firing calendar",
        ))
        isapprox(parameters.carrier_frequency_hz,
            specification.timing.carrier_frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM carrier frequency must bind the system timing policy",
        ))
        isapprox(parameters.controller.control_period_s,
            specification.timing.control_period_s;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM controller period must bind the system timing policy",
        ))
        isapprox(parameters.controller.control_delay_s,
            specification.timing.command_delay_s;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM delayed controller output must bind the system timing policy",
        ))
        isapprox(parameters.minimum_gate_pulse_width_s,
            specification.timing.minimum_pulse_s;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM minimum gate pulse must bind the system timing policy",
        ))
        isapprox(coupling_transformer.specification.settings.timestep_s, step;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM coupling transformer must bind the system fixed step",
        ))
        isapprox(coupling_transformer.initial_time_s, values[4];
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "STATCOM coupling-transformer preparation must bind the start time",
        ))
        step <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "STATCOM timestep must resolve the fastest admitted semiconductor state",
        ))
        all(value -> isapprox(value, round(value); atol=1.0e-10, rtol=1.0e-10), (
            (values[5] - values[4]) / step,
            parameters.controller.control_period_s / step,
            parameters.controller.control_delay_s / parameters.scheduler_tick_s,
            step / parameters.scheduler_tick_s,
            inv(parameters.carrier_frequency_hz * parameters.scheduler_tick_s),
        )) || throw(ArgumentError(
            "STATCOM horizon, control, delay, carrier and fixed-step calendars must be commensurate",
        ))
        plant_request.timestamp_s <= values[4] <= plant_request.valid_until_s ||
            throw(ArgumentError(
                "STATCOM initial plant request must be valid at the study start",
            ))
        all(command -> command.kind in (
                FACTSLCCReferenceStep,
                FACTSLCCBlock,
                FACTSLCCDeblock,
            ), specification.event_commands) || throw(ArgumentError(
            "STATCOM execution admits only reference, block and deblock events in this slice",
        ))
        for command in specification.event_commands
            if command.kind === FACTSLCCReferenceStep
                command.target in (
                    :active_power_reference,
                    :reactive_power_reference,
                    :voltage_reference,
                ) || throw(ArgumentError(
                    "STATCOM reference events require an admitted control target",
                ))
            else
                command.target === :statcom || throw(ArgumentError(
                    "STATCOM block events require the statcom target",
                ))
            end
        end
        facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
            throw(ArgumentError("STATCOM specification is not ready"))
        validate_facts_lcc_event_calendar(
            specification;
            start_time_s=values[4],
            stop_time_s=values[5],
            admitted_targets=(
                :active_power_reference,
                :reactive_power_reference,
                :voltage_reference,
                :statcom,
            ),
        )
        return new{
            typeof(parameters),
            typeof(plant_request),
            typeof(coupling_transformer),
        }(
            specification,
            values[1:3]...,
            parameters,
            plant_request,
            coupling_transformer,
            detailed_semiconductor,
            values[4:5]...,
        )
    end
end


struct SwitchingDetailedSSSCStudy{V,P,T}
    specification::FACTSLCCSystemSpecification
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    load_resistance_ohm::Float64
    load_inductance_h::Float64
    vsc_parameters::V
    plant_request::P
    injection_transformer::T
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedSSSCStudy(
        specification::FACTSLCCSystemSpecification;
        source_phase_peak_voltage_v::Real,
        source_resistance_ohm::Real,
        load_resistance_ohm::Real,
        load_inductance_h::Real,
        vsc_parameters::ExtendedVSCParameters,
        plant_request::ExtendedVSCPlantRequest,
        injection_transformer::TransformerApparatusPreparation,
        detailed_semiconductor::DetailedConverterSemiconductorParameters,
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        specification.selection.family ===
            TwoLevelStaticSynchronousSeriesCompensatorSystem || throw(ArgumentError(
            "SSSC study requires the exact two-level SSSC family",
        ))
        parameters = validate_extended_vsc_parameters(vsc_parameters)
        parameters.filter.family === SeriesLFilter || throw(ArgumentError(
            "SSSC requires its explicit accepted series-L converter filter",
        ))
        parameters.wire_form === ThreeWireForm || throw(ArgumentError(
            "SSSC requires an explicit three-wire two-level bridge",
        ))
        injection_transformer.specification.phase_count == 3 || throw(ArgumentError(
            "SSSC injection transformer must be explicitly three-phase",
        ))
        injection_transformer.specification.tier in (
            LowFrequencyTerminalTier,
            BCTRANTerminalTier,
        ) || throw(ArgumentError(
            "SSSC injection transformer requires a physical terminal-matrix transformer tier",
        ))
        length(injection_transformer.terminal_order) == 9 || throw(DimensionMismatch(
            "SSSC injection transformer must expose three converter and six series terminals",
        ))
        injection_transformer.effective_linear_inductance_h !== nothing ||
            throw(ArgumentError(
                "SSSC injection transformer must retain finite physical winding inductance",
            ))
        required_signatures = detailed_sssc_constituent_signatures(
            detailed_semiconductor,
            parameters,
            injection_transformer,
        )
        all(signature -> signature in specification.constituent_signatures,
            required_signatures) || throw(ArgumentError(
            "SSSC specification does not bind every device, controller and injection-transformer preparation",
        ))
        port_identities = getfield.(specification.ports, :identity)
        port_identities == (:sending_ac, :receiving_ac) || throw(ArgumentError(
            "SSSC specification requires ordered sending_ac and receiving_ac ports",
        ))
        values = Float64.((
            source_phase_peak_voltage_v,
            source_resistance_ohm,
            load_resistance_ohm,
            load_inductance_h,
            start_time_s,
            stop_time_s,
        ))
        all(isfinite, values) && all(>(0.0), values[1:4]) && values[5] >= 0.0 &&
            values[6] > values[5] || throw(ArgumentError(
            "SSSC source, load and horizon must be finite with positive electrical data and increasing nonnegative time",
        ))
        scenario = parameters.scenario
        if scenario.island_start_s <= values[6] && scenario.reconnect_time_s > values[5]
            connection = injection_transformer.specification.connection
            for phase in 1:3
                weights = zeros(9)
                weights[3 + phase] = 1.0
                weights[6 + phase] = 1.0
                transformer_terminal_current_cutset(connection, weights) || continue
                # The explicit graph has only a source at the sending port
                # and an inductive load at the receiving port. Clocked source
                # removal cannot guarantee zero load flux on this cutset.
                # Neither winding capacitance nor bridge snubbers provide a
                # common-mode interruption path through the series ports.
                throw(ArgumentError(
                    "scheduled SSSC source isolation has an inductive current cutset without an admitted interruption path or current-zero interlock",
                ))
            end
        end
        step = specification.timing.fixed_step_s
        isapprox(parameters.timestep_s, step; atol=0.0, rtol=16eps(Float64)) ||
            throw(ArgumentError("SSSC VSC and system timesteps must agree"))
        isapprox(values[1], sqrt(2.0 / 3.0) * parameters.grid_line_line_rms_v;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC source peak and accepted VSC grid RMS voltage must agree",
        ))
        isapprox(values[2], parameters.grid_source_resistance_ohm;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC source and accepted VSC grid-source resistance must agree",
        ))
        isapprox(values[3], parameters.grid_load_resistance_ohm;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC load and accepted VSC grid-load resistance must agree",
        ))
        isapprox(parameters.frequency_hz, specification.timing.firing_frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC VSC frequency must bind the system firing calendar",
        ))
        isapprox(parameters.carrier_frequency_hz,
            specification.timing.carrier_frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC carrier frequency must bind the system timing policy",
        ))
        isapprox(parameters.controller.control_period_s,
            specification.timing.control_period_s;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC controller period must bind the system timing policy",
        ))
        isapprox(parameters.controller.control_delay_s,
            specification.timing.command_delay_s;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC delayed controller output must bind the system timing policy",
        ))
        isapprox(parameters.minimum_gate_pulse_width_s,
            specification.timing.minimum_pulse_s;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC minimum gate pulse must bind the system timing policy",
        ))
        isapprox(injection_transformer.specification.settings.timestep_s, step;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC injection transformer must bind the system fixed step",
        ))
        isapprox(injection_transformer.initial_time_s, values[5];
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "SSSC injection-transformer preparation must bind the start time",
        ))
        step <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "SSSC timestep must resolve the fastest admitted semiconductor state",
        ))
        all(value -> isapprox(value, round(value); atol=1.0e-10, rtol=1.0e-10), (
            (values[6] - values[5]) / step,
            parameters.controller.control_period_s / step,
            parameters.controller.control_delay_s / parameters.scheduler_tick_s,
            step / parameters.scheduler_tick_s,
            inv(parameters.carrier_frequency_hz * parameters.scheduler_tick_s),
        )) || throw(ArgumentError(
            "SSSC horizon, control, delay, carrier and fixed-step calendars must be commensurate",
        ))
        plant_request.timestamp_s <= values[5] <= plant_request.valid_until_s ||
            throw(ArgumentError(
                "SSSC initial plant request must be valid at the study start",
            ))
        all(command -> command.kind in (
                FACTSLCCReferenceStep,
                FACTSLCCBlock,
                FACTSLCCDeblock,
            ), specification.event_commands) || throw(ArgumentError(
            "SSSC execution admits only reference, block and deblock events",
        ))
        for command in specification.event_commands
            if command.kind === FACTSLCCReferenceStep
                command.target in (
                    :active_power_reference,
                    :reactive_power_reference,
                    :voltage_reference,
                ) || throw(ArgumentError(
                    "SSSC reference events require an admitted control target",
                ))
            else
                command.target === :sssc || throw(ArgumentError(
                    "SSSC block events require the sssc target",
                ))
            end
        end
        facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
            throw(ArgumentError("SSSC specification is not ready"))
        validate_facts_lcc_event_calendar(
            specification;
            start_time_s=values[5],
            stop_time_s=values[6],
            admitted_targets=(
                :active_power_reference,
                :reactive_power_reference,
                :voltage_reference,
                :sssc,
            ),
        )
        return new{
            typeof(parameters),
            typeof(plant_request),
            typeof(injection_transformer),
        }(
            specification,
            values[1:4]...,
            parameters,
            plant_request,
            injection_transformer,
            detailed_semiconductor,
            values[5:6]...,
        )
    end
end
