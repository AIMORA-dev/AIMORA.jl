export VSCFACTSPlacement,
       ShuntVSCFACTSPlacement,
       SeriesVSCFACTSPlacement,
       SwitchingDetailedVSCFACTSUnit,
       SwitchingDetailedUPFCStudy,
       SwitchingDetailedIPFCStudy,
       detailed_vsc_facts_unit_signatures,
       detailed_upfc_constituent_signatures,
       detailed_ipfc_constituent_signatures

@enum VSCFACTSPlacement begin
    ShuntVSCFACTSPlacement
    SeriesVSCFACTSPlacement
end

function detailed_vsc_facts_unit_signatures(
    identity::Symbol,
    placement::VSCFACTSPlacement,
    semiconductor::DetailedConverterSemiconductorParameters,
    vsc_parameters::ExtendedVSCParameters,
    transformer::TransformerApparatusPreparation,
)
    controlled, freewheel = detailed_chopper_semiconductor_signatures(semiconductor)
    device_signatures = ntuple(12) do position
        family = isodd(position) ? controlled : freewheel
        bytes2hex(sha256(
            "$(identity):$(placement):device:$(position)\n$(family)",
        ))
    end
    return (
        device_signatures...,
        _facts_lcc_signature(identity, placement, :extended_vsc_parameters,
            vsc_parameters),
        _facts_lcc_signature(identity, placement,
            transformer_apparatus_signature(transformer.specification)),
        _facts_lcc_signature(identity, placement,
            transformer.preparation_signature_sha256),
    )
end

struct SwitchingDetailedVSCFACTSUnit{V,P,T}
    identity::Symbol
    placement::VSCFACTSPlacement
    vsc_parameters::V
    plant_request::P
    transformer::T
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    signatures::NTuple{15,String}

    function SwitchingDetailedVSCFACTSUnit(
        identity::Symbol,
        placement::VSCFACTSPlacement;
        vsc_parameters::ExtendedVSCParameters,
        plant_request::ExtendedVSCPlantRequest,
        transformer::TransformerApparatusPreparation,
        detailed_semiconductor::DetailedConverterSemiconductorParameters,
    )
        isempty(String(identity)) && throw(ArgumentError(
            "VSC FACTS unit identity must not be empty",
        ))
        parameters = validate_extended_vsc_parameters(vsc_parameters)
        parameters.filter.family === SeriesLFilter || throw(ArgumentError(
            "VSC FACTS units require their explicit accepted series-L converter filter",
        ))
        parameters.wire_form === ThreeWireForm || throw(ArgumentError(
            "VSC FACTS units require an explicit three-wire two-level bridge",
        ))
        transformer.specification.phase_count == 3 || throw(ArgumentError(
            "VSC FACTS unit transformer must be explicitly three-phase",
        ))
        transformer.specification.tier in (
            LowFrequencyTerminalTier,
            BCTRANTerminalTier,
        ) || throw(ArgumentError(
            "VSC FACTS unit transformer requires a physical terminal-matrix transformer tier",
        ))
        expected_terminal_count = placement === ShuntVSCFACTSPlacement ? 6 : 9
        length(transformer.terminal_order) == expected_terminal_count ||
            throw(DimensionMismatch(
                "$(placement) transformer requires $(expected_terminal_count) explicit terminals",
            ))
        transformer.effective_linear_inductance_h !== nothing ||
            throw(ArgumentError(
                "VSC FACTS unit transformer must retain finite physical winding inductance",
            ))
        parameters.timestep_s <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "VSC FACTS unit timestep must resolve its fastest admitted semiconductor state",
        ))
        plant_request.timestamp_s <= transformer.initial_time_s <=
            plant_request.valid_until_s || throw(ArgumentError(
            "VSC FACTS unit request must be valid at its transformer initial time",
        ))
        signatures = detailed_vsc_facts_unit_signatures(
            identity,
            placement,
            detailed_semiconductor,
            parameters,
            transformer,
        )
        return new{
            typeof(parameters),
            typeof(plant_request),
            typeof(transformer),
        }(
            identity,
            placement,
            parameters,
            plant_request,
            transformer,
            detailed_semiconductor,
            signatures,
        )
    end
end

detailed_upfc_constituent_signatures(units::NTuple{2,SwitchingDetailedVSCFACTSUnit}) =
    (units[1].signatures..., units[2].signatures...)

detailed_ipfc_constituent_signatures(units::NTuple{2,SwitchingDetailedVSCFACTSUnit}) =
    (units[1].signatures..., units[2].signatures...)

function _validate_multi_vsc_facts_common(
    specification,
    units,
    source_phase_peak_voltage_v,
    source_resistance_ohm,
    load_resistance_ohm,
    load_inductance_h,
    start_time_s,
    stop_time_s,
)
    identities = getfield.(units, :identity)
    length(unique(identities)) == length(identities) || throw(ArgumentError(
        "multi-converter FACTS unit identities must be unique",
    ))
    values = Float64.((
        source_phase_peak_voltage_v,
        source_resistance_ohm,
        load_resistance_ohm...,
        load_inductance_h...,
        start_time_s,
        stop_time_s,
    ))
    all(isfinite, values) && all(>(0.0), values[1:end-2]) &&
        values[end - 1] >= 0.0 && values[end] > values[end - 1] ||
        throw(ArgumentError(
            "multi-converter FACTS source, loads and horizon must be finite with positive electrical data and increasing nonnegative time",
        ))
    first_parameters = units[1].vsc_parameters
    step = specification.timing.fixed_step_s
    for unit in units
        parameters = unit.vsc_parameters
        isapprox(parameters.timestep_s, step; atol=0.0, rtol=16eps(Float64)) ||
            throw(ArgumentError("multi-converter FACTS unit timesteps must agree"))
        isapprox(parameters.frequency_hz, first_parameters.frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "multi-converter FACTS unit frequencies must agree",
        ))
        isapprox(parameters.carrier_frequency_hz,
            first_parameters.carrier_frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "multi-converter FACTS unit carrier frequencies must agree",
        ))
        isapprox(parameters.scheduler_tick_s, first_parameters.scheduler_tick_s;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "multi-converter FACTS unit scheduler ticks must agree",
        ))
        isapprox(unit.transformer.specification.settings.timestep_s, step;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "multi-converter FACTS transformers must bind the system fixed step",
        ))
        isapprox(unit.transformer.initial_time_s, values[end - 1];
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
            "multi-converter FACTS transformers must bind the system start time",
        ))
    end
    isapprox(values[1], sqrt(2.0 / 3.0) * first_parameters.grid_line_line_rms_v;
        atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
        "multi-converter FACTS source peak and accepted VSC grid RMS voltage must agree",
    ))
    isapprox(values[2], first_parameters.grid_source_resistance_ohm;
        atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
        "multi-converter FACTS source resistance must bind the VSC source model",
    ))
    all(value -> isapprox(value, round(value); atol=1.0e-10, rtol=1.0e-10), (
        (values[end] - values[end - 1]) / step,
        first_parameters.controller.control_period_s / step,
        first_parameters.controller.control_delay_s /
            first_parameters.scheduler_tick_s,
        step / first_parameters.scheduler_tick_s,
        inv(first_parameters.carrier_frequency_hz *
            first_parameters.scheduler_tick_s),
    )) || throw(ArgumentError(
        "multi-converter FACTS horizon, control, delay, carrier and fixed-step calendars must be commensurate",
    ))
    all(signature -> signature in specification.constituent_signatures,
        (units[1].signatures..., units[2].signatures...)) || throw(ArgumentError(
        "multi-converter FACTS specification does not bind every physical unit constituent",
    ))
    facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
        throw(ArgumentError("multi-converter FACTS specification is not ready"))
    return values
end

struct SwitchingDetailedUPFCStudy{U}
    specification::FACTSLCCSystemSpecification
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    load_resistance_ohm::Float64
    load_inductance_h::Float64
    units::U
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedUPFCStudy(
        specification::FACTSLCCSystemSpecification;
        source_phase_peak_voltage_v::Real,
        source_resistance_ohm::Real,
        load_resistance_ohm::Real,
        load_inductance_h::Real,
        units::NTuple{2,SwitchingDetailedVSCFACTSUnit},
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        specification.selection.family ===
            TwoLevelUnifiedPowerFlowControllerSystem || throw(ArgumentError(
            "UPFC study requires the exact two-level UPFC family",
        ))
        getfield.(units, :placement) == (
            ShuntVSCFACTSPlacement,
            SeriesVSCFACTSPlacement,
        ) || throw(ArgumentError(
            "UPFC requires ordered shunt and series VSC units",
        ))
        getfield.(specification.ports, :identity) ==
            (:sending_ac, :receiving_ac) || throw(ArgumentError(
            "UPFC requires ordered sending_ac and receiving_ac ports",
        ))
        values = _validate_multi_vsc_facts_common(
            specification,
            units,
            source_phase_peak_voltage_v,
            source_resistance_ohm,
            (load_resistance_ohm,),
            (load_inductance_h,),
            start_time_s,
            stop_time_s,
        )
        return new{typeof(units)}(
            specification,
            values[1],
            values[2],
            values[3],
            values[4],
            units,
            values[5],
            values[6],
        )
    end
end

struct SwitchingDetailedIPFCStudy{U}
    specification::FACTSLCCSystemSpecification
    source_phase_peak_voltage_v::Float64
    source_resistance_ohm::Float64
    line_load_resistance_ohm::NTuple{2,Float64}
    line_load_inductance_h::NTuple{2,Float64}
    units::U
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedIPFCStudy(
        specification::FACTSLCCSystemSpecification;
        source_phase_peak_voltage_v::Real,
        source_resistance_ohm::Real,
        line_load_resistance_ohm::NTuple{2,<:Real},
        line_load_inductance_h::NTuple{2,<:Real},
        units::NTuple{2,SwitchingDetailedVSCFACTSUnit},
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        specification.selection.family ===
            TwoLineInterlinePowerFlowControllerSystem || throw(ArgumentError(
            "IPFC study requires the exact two-line IPFC family",
        ))
        getfield.(units, :placement) == (
            SeriesVSCFACTSPlacement,
            SeriesVSCFACTSPlacement,
        ) || throw(ArgumentError(
            "IPFC requires exactly two ordered series VSC units",
        ))
        getfield.(specification.ports, :identity) ==
            (:sending_ac, :receiving_ac_line_1, :receiving_ac_line_2) ||
            throw(ArgumentError(
                "IPFC requires one sending and exactly two ordered receiving AC ports",
            ))
        values = _validate_multi_vsc_facts_common(
            specification,
            units,
            source_phase_peak_voltage_v,
            source_resistance_ohm,
            line_load_resistance_ohm,
            line_load_inductance_h,
            start_time_s,
            stop_time_s,
        )
        return new{typeof(units)}(
            specification,
            values[1],
            values[2],
            (values[3], values[4]),
            (values[5], values[6]),
            units,
            values[7],
            values[8],
        )
    end
end
