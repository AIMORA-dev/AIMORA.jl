export LCCHVDCVDCOLCharacteristic,
       lcc_vdcol_current_order_a,
       LCCHVDCTransformerGroup,
       LCCHVDCPoleParameters,
       SwitchingDetailedLCCHVDCStudy,
       lcc_hvdc_study_signature_sha256,
       lcc_hvdc_valve_signatures

struct LCCHVDCVDCOLCharacteristic
    dc_voltage_v::Vector{Float64}
    current_order_a::Vector{Float64}
    provenance::ParameterProvenance

    function LCCHVDCVDCOLCharacteristic(
        dc_voltage_v,
        current_order_a;
        provenance::ParameterProvenance,
    )
        voltage = Float64.(dc_voltage_v)
        current = Float64.(current_order_a)
        length(voltage) == length(current) >= 2 || throw(ArgumentError(
            "LCC VDCOL requires at least two voltage/current breakpoints",
        ))
        all(isfinite, voltage) && all(isfinite, current) &&
            all(>=(0.0), voltage) && all(>=(0.0), current) || throw(ArgumentError(
                "LCC VDCOL breakpoints must be finite and nonnegative",
            ))
        issorted(voltage) && length(unique(voltage)) == length(voltage) ||
            throw(ArgumentError(
                "LCC VDCOL voltage breakpoints must be strictly increasing",
            ))
        issorted(current) || throw(ArgumentError(
            "LCC VDCOL current order must be nondecreasing with DC voltage",
        ))
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "LCC VDCOL provenance must describe a physical control parameter",
        ))
        return new(voltage, current, provenance)
    end
end

function lcc_vdcol_current_order_a(
    characteristic::LCCHVDCVDCOLCharacteristic,
    dc_voltage_v::Real,
)
    voltage = Float64(dc_voltage_v)
    isfinite(voltage) && voltage >= 0.0 || throw(ArgumentError(
        "LCC VDCOL input voltage must be finite and nonnegative",
    ))
    points = characteristic.dc_voltage_v
    orders = characteristic.current_order_a
    voltage <= first(points) && return first(orders)
    voltage >= last(points) && return last(orders)
    upper = searchsortedfirst(points, voltage)
    lower = upper - 1
    fraction = (voltage - points[lower]) / (points[upper] - points[lower])
    return muladd(fraction, orders[upper] - orders[lower], orders[lower])
end

struct LCCHVDCTransformerGroup
    identity::Symbol
    phase_displacement_rad::Float64
    rectifier_transformer::TransformerApparatusPreparation
    inverter_transformer::TransformerApparatusPreparation
    provenance::ParameterProvenance

    function LCCHVDCTransformerGroup(
        identity::Symbol,
        phase_displacement_rad::Real,
        rectifier_transformer::TransformerApparatusPreparation,
        inverter_transformer::TransformerApparatusPreparation;
        provenance::ParameterProvenance,
    )
        isempty(String(identity)) && throw(ArgumentError(
            "LCC transformer-group identity must not be empty",
        ))
        displacement = Float64(phase_displacement_rad)
        isfinite(displacement) && abs(displacement) <= pi || throw(ArgumentError(
            "LCC transformer-group displacement must lie from -pi through pi",
        ))
        for preparation in (rectifier_transformer, inverter_transformer)
            length(preparation.terminal_order) == 6 || throw(ArgumentError(
                "LCC converter transformers require three primary and three secondary terminals",
            ))
            preparation.specification.phase_count == 3 || throw(ArgumentError(
                "LCC converter transformers must be explicitly three phase",
            ))
        end
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "LCC transformer-group provenance must describe a physical parameter",
        ))
        return new(
            identity,
            displacement,
            rectifier_transformer,
            inverter_transformer,
            provenance,
        )
    end
end

struct LCCHVDCPoleParameters{G<:Tuple,L}
    identity::Symbol
    polarity::Int8
    transformer_groups::G
    rectifier_firing_angle_rad::Float64
    inverter_firing_angle_rad::Float64
    commutating_inductance_h::Float64
    smoothing_resistance_ohm::Float64
    smoothing_inductance_h::Float64
    dc_line_resistance_ohm::Float64
    dc_line_inductance_h::Float64
    initial_current_a::Float64
    dc_line_preparation::L
    provenance::ParameterProvenance

    function LCCHVDCPoleParameters(
        identity::Symbol,
        polarity::Integer,
        transformer_groups;
        rectifier_firing_angle_rad::Real,
        inverter_firing_angle_rad::Real,
        commutating_inductance_h::Real,
        smoothing_resistance_ohm::Real,
        smoothing_inductance_h::Real,
        dc_line_resistance_ohm::Real,
        dc_line_inductance_h::Real,
        initial_current_a::Real,
        dc_line_preparation::Union{Nothing,CoupledLineRuntimePreparation}=nothing,
        provenance::ParameterProvenance,
    )
        isempty(String(identity)) && throw(ArgumentError(
            "LCC pole identity must not be empty",
        ))
        orientation = Int8(polarity)
        orientation in (-1, 1) || throw(ArgumentError(
            "LCC pole polarity must be exactly -1 or +1",
        ))
        groups = Tuple(transformer_groups)
        !isempty(groups) && all(group -> group isa LCCHVDCTransformerGroup, groups) ||
            throw(ArgumentError(
                "LCC poles require explicit typed converter-transformer groups",
            ))
        identities = getfield.(groups, :identity)
        length(unique(identities)) == length(identities) || throw(ArgumentError(
            "LCC transformer-group identities must be unique within one pole",
        ))
        values = Float64.((
            rectifier_firing_angle_rad,
            inverter_firing_angle_rad,
            commutating_inductance_h,
            smoothing_resistance_ohm,
            smoothing_inductance_h,
            dc_line_resistance_ohm,
            dc_line_inductance_h,
            initial_current_a,
        ))
        all(isfinite, values) || throw(ArgumentError(
            "LCC pole parameters must be finite",
        ))
        firing_minimum = 5pi / 180.0
        firing_maximum = 165pi / 180.0
        all(angle -> firing_minimum <= angle <= firing_maximum, values[1:2]) ||
            throw(ArgumentError(
                "LCC firing angles must lie from 5 through 165 electrical degrees",
            ))
        values[3] > 0.0 && values[4] >= 0.0 && values[5] > 0.0 &&
            values[6] >= 0.0 && values[7] > 0.0 && values[8] >= 0.0 ||
            throw(ArgumentError(
                "LCC commutation, smoothing, line and initial-current parameters are outside their physical domains",
            ))
        if dc_line_preparation !== nothing
            length(dc_line_preparation.phase_order) == 1 || throw(ArgumentError(
                "an LCC pole line preparation must contain exactly one physical conductor",
            ))
        end
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "LCC pole provenance must describe physical parameters",
        ))
        return new{typeof(groups),typeof(dc_line_preparation)}(
            identity,
            orientation,
            groups,
            values...,
            dc_line_preparation,
            provenance,
        )
    end
end

function lcc_hvdc_valve_signatures(
    parameters::DetailedConverterSemiconductorParameters,
    selection::FACTSLCCSystemSelection,
)
    selection.family === LineCommutatedConverterHVDCSystem || throw(ArgumentError(
        "LCC valve signatures require an LCC-HVDC selection",
    ))
    pole_count = selection.pole_mode === MetallicReturnMonopole ? 1 : 2
    valve_count = 2 * pole_count * selection.pulse_count
    body = repr(parameters)
    return ntuple(valve_count) do position
        bytes2hex(sha256("lcc_hvdc_detailed_valve_$(position)\n" * body))
    end
end

function _lcc_expected_ports(selection, ports)
    ac_count = count(port -> port.kind === AlternatingCurrentSystemPort, ports)
    pole_count = count(port -> port.kind === DirectCurrentPolePort, ports)
    return ac_count == 2 && pole_count ==
        (selection.pole_mode === MetallicReturnMonopole ? 1 : 2) &&
        count(port -> port.kind === MetallicReturnPort, ports) == 1
end

function _lcc_transformer_signatures(poles)
    signatures = String[]
    for pole in poles, group in pole.transformer_groups
        push!(signatures, group.rectifier_transformer.preparation_signature_sha256)
        push!(signatures, group.inverter_transformer.preparation_signature_sha256)
    end
    return signatures
end

function _validate_lcc_fault_calendar(selection, commands)
    allowed_dc_targets = selection.pole_mode === MetallicReturnMonopole ?
        Set((:positive_pole, :lcc)) :
        Set((:positive_pole, :negative_pole, :lcc))
    allowed_ac_targets = Set((:rectifier_ac, :inverter_ac))
    active = Dict{Tuple{FACTSLCCEventKind,Symbol},Bool}()
    for command in commands
        command.kind in (FACTSLCCAlternatingCurrentFault, FACTSLCCDirectCurrentFault) ||
            continue
        allowed = command.kind === FACTSLCCDirectCurrentFault ?
            allowed_dc_targets : allowed_ac_targets
        command.target in allowed || throw(ArgumentError(
            "LCC fault target is outside the explicit AC/DC terminal graph",
        ))
        command.value >= 0.0 || throw(ArgumentError(
            "LCC fault conductance must be nonnegative",
        ))
        key = (command.kind, command.target)
        engaged = get(active, key, false)
        if command.value > 0.0
            !engaged || throw(ArgumentError(
                "LCC fault application cannot overlap an active fault on the same target",
            ))
            active[key] = true
        else
            engaged || throw(ArgumentError(
                "LCC zero-conductance fault recovery requires a prior active fault",
            ))
            active[key] = false
        end
    end
    all(!, values(active)) || throw(ArgumentError(
        "every LCC fault application requires one later zero-conductance recovery event",
    ))
    return commands
end

struct SwitchingDetailedLCCHVDCStudy{P<:Tuple,L}
    specification::FACTSLCCSystemSpecification
    poles::P
    rectifier_source_phase_peak_voltage_v::Float64
    inverter_source_phase_peak_voltage_v::Float64
    inverter_source_angle_rad::Float64
    source_frequency_hz::Float64
    rectifier_source_resistance_ohm::Float64
    inverter_source_resistance_ohm::Float64
    detailed_semiconductor::DetailedConverterSemiconductorParameters
    vdcol::LCCHVDCVDCOLCharacteristic
    metallic_return_resistance_ohm::Float64
    metallic_return_inductance_h::Float64
    metallic_return_preparation::L
    extinction_margin_rad::Float64
    start_time_s::Float64
    stop_time_s::Float64

    function SwitchingDetailedLCCHVDCStudy(
        specification::FACTSLCCSystemSpecification;
        poles,
        rectifier_source_phase_peak_voltage_v::Real,
        inverter_source_phase_peak_voltage_v::Real,
        inverter_source_angle_rad::Real=0.0,
        source_frequency_hz::Real,
        rectifier_source_resistance_ohm::Real,
        inverter_source_resistance_ohm::Real,
        detailed_semiconductor::DetailedConverterSemiconductorParameters,
        vdcol::LCCHVDCVDCOLCharacteristic,
        metallic_return_resistance_ohm::Real,
        metallic_return_inductance_h::Real,
        metallic_return_preparation::Union{Nothing,CoupledLineRuntimePreparation}=nothing,
        extinction_margin_rad::Real=10pi / 180.0,
        start_time_s::Real=0.0,
        stop_time_s::Real,
    )
        selection = specification.selection
        selection.family === LineCommutatedConverterHVDCSystem || throw(ArgumentError(
            "switching-detailed LCC-HVDC study requires the LCC system family",
        ))
        facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
            throw(ArgumentError("LCC-HVDC specification is not ready"))
        _lcc_expected_ports(selection, specification.ports) || throw(ArgumentError(
            "LCC-HVDC requires explicit rectifier/inverter AC, pole and metallic-return ports",
        ))
        pole_values = Tuple(poles)
        expected_poles = selection.pole_mode === MetallicReturnMonopole ? 1 : 2
        length(pole_values) == expected_poles &&
            all(pole -> pole isa LCCHVDCPoleParameters, pole_values) ||
            throw(ArgumentError(
                "LCC-HVDC pole count does not match its explicit pole mode",
            ))
        expected_polarities = selection.pole_mode === MetallicReturnMonopole ?
            (Int8(1),) : (Int8(1), Int8(-1))
        getfield.(pole_values, :polarity) == expected_polarities || throw(ArgumentError(
            "LCC-HVDC pole order must be positive then negative for a symmetric bipole",
        ))
        _validate_lcc_fault_calendar(selection, specification.event_commands)
        expected_groups = selection.pulse_count ÷ 6
        all(pole -> length(pole.transformer_groups) == expected_groups, pole_values) ||
            throw(ArgumentError(
                "LCC-HVDC transformer-group count does not match its explicit pulse count",
            ))
        for pole in pole_values
            shifts = getfield.(pole.transformer_groups, :phase_displacement_rad)
            iszero(first(shifts)) || throw(ArgumentError(
                "each LCC pole must explicitly define its zero-displacement group first",
            ))
            if expected_groups == 2
                isapprox(abs(shifts[2] - shifts[1]), pi / 6;
                    atol=64eps(Float64), rtol=64eps(Float64)) || throw(ArgumentError(
                        "twelve-pulse LCC execution requires an explicit thirty-degree transformer displacement",
                    ))
            end
        end
        values = Float64.((
            rectifier_source_phase_peak_voltage_v,
            inverter_source_phase_peak_voltage_v,
            inverter_source_angle_rad,
            source_frequency_hz,
            rectifier_source_resistance_ohm,
            inverter_source_resistance_ohm,
            metallic_return_resistance_ohm,
            metallic_return_inductance_h,
            extinction_margin_rad,
            start_time_s,
            stop_time_s,
        ))
        all(isfinite, values) && all(>(0.0), values[[1, 2, 4, 5, 6]]) &&
            abs(values[3]) <= pi && values[7] >= 0.0 && values[8] > 0.0 &&
            0.0 < values[9] < pi / 3 && values[10] >= 0.0 &&
            values[11] > values[10] || throw(ArgumentError(
                "LCC-HVDC source, return, extinction and horizon values are outside their domains",
            ))
        isapprox(values[4], specification.rated_bases.frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
                "LCC-HVDC source frequency must equal its declared rated frequency",
            ))
        isapprox(values[4], specification.timing.firing_frequency_hz;
            atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
                "LCC-HVDC firing calendar must equal its physical source frequency",
            ))
        step = specification.timing.fixed_step_s
        count = (values[11] - values[10]) / step
        isapprox(count, round(count); atol=1.0e-10, rtol=1.0e-10) ||
            throw(ArgumentError(
                "LCC-HVDC horizon must contain an integer number of fixed steps",
            ))
        step <= min(
            detailed_semiconductor.recovered_charge_lifetime_s,
            detailed_semiconductor.turn_off_tail_time_s,
        ) / 10.0 || throw(ArgumentError(
            "LCC-HVDC timestep must resolve detailed thyristor recovery and tail state",
        ))
        for pole in pole_values, group in pole.transformer_groups,
            preparation in (group.rectifier_transformer, group.inverter_transformer)
            isapprox(preparation.specification.settings.timestep_s, step;
                atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
                    "LCC converter-transformer timestep must equal the system fixed step",
                ))
        end
        if metallic_return_preparation !== nothing
            length(metallic_return_preparation.phase_order) == 1 || throw(ArgumentError(
                "LCC metallic-return preparation must contain one explicit conductor",
            ))
            isapprox(metallic_return_preparation.settings.timestep_s, step;
                atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
                    "LCC metallic-return timestep must equal the system fixed step",
                ))
        end
        for pole in pole_values
            preparation = pole.dc_line_preparation
            preparation === nothing && continue
            isapprox(preparation.settings.timestep_s, step;
                atol=0.0, rtol=16eps(Float64)) || throw(ArgumentError(
                    "LCC pole-line timestep must equal the system fixed step",
                ))
        end
        signatures = Set(specification.constituent_signatures)
        transformer_signatures = _lcc_transformer_signatures(pole_values)
        all(signature -> signature in signatures, transformer_signatures) ||
            throw(ArgumentError(
                "LCC-HVDC specification does not bind every exact converter transformer",
            ))
        valve_signatures = lcc_hvdc_valve_signatures(
            detailed_semiconductor,
            selection,
        )
        all(signature -> signature in signatures, valve_signatures) ||
            throw(ArgumentError(
                "LCC-HVDC specification does not bind every detailed thyristor valve",
            ))
        return new{typeof(pole_values),typeof(metallic_return_preparation)}(
            specification,
            pole_values,
            values[1:6]...,
            detailed_semiconductor,
            vdcol,
            values[7:8]...,
            metallic_return_preparation,
            values[9:11]...,
        )
    end
end

function lcc_hvdc_study_signature_sha256(study::SwitchingDetailedLCCHVDCStudy)
    pole_records = map(study.poles) do pole
        group_records = map(pole.transformer_groups) do group
            (
                group.identity,
                group.phase_displacement_rad,
                group.rectifier_transformer.preparation_signature_sha256,
                group.inverter_transformer.preparation_signature_sha256,
            )
        end
        (
            pole.identity,
            pole.polarity,
            Tuple(group_records),
            pole.rectifier_firing_angle_rad,
            pole.inverter_firing_angle_rad,
            pole.commutating_inductance_h,
            pole.smoothing_resistance_ohm,
            pole.smoothing_inductance_h,
            pole.dc_line_resistance_ohm,
            pole.dc_line_inductance_h,
            pole.initial_current_a,
            pole.dc_line_preparation === nothing ? nothing :
                pole.dc_line_preparation.deterministic_signature_sha256,
        )
    end
    return _facts_lcc_signature(
        :aimora_switching_detailed_lcc_hvdc_study_v1,
        study.specification.signature_sha256,
        Tuple(pole_records),
        study.rectifier_source_phase_peak_voltage_v,
        study.inverter_source_phase_peak_voltage_v,
        study.inverter_source_angle_rad,
        study.source_frequency_hz,
        study.rectifier_source_resistance_ohm,
        study.inverter_source_resistance_ohm,
        repr(study.detailed_semiconductor),
        study.vdcol.dc_voltage_v,
        study.vdcol.current_order_a,
        study.metallic_return_resistance_ohm,
        study.metallic_return_inductance_h,
        study.metallic_return_preparation === nothing ? nothing :
            study.metallic_return_preparation.deterministic_signature_sha256,
        study.extinction_margin_rad,
        study.start_time_s,
        study.stop_time_s,
    )
end
