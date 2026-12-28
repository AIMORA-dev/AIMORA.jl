export FACTSLCCSystemFamily,
       ThyristorControlledReactorSystem,
       ThyristorSwitchedCapacitorSystem,
       StaticVarCompensatorSystem,
       ThyristorControlledSeriesCapacitorSystem,
       ThyristorSwitchedQuadraturePhaseShifterSystem,
       TwoLevelStaticSynchronousCompensatorSystem,
       TwoLevelStaticSynchronousSeriesCompensatorSystem,
       TwoLevelUnifiedPowerFlowControllerSystem,
       TwoLineInterlinePowerFlowControllerSystem,
       LineCommutatedConverterHVDCSystem,
       LCCPoleMode,
       MetallicReturnMonopole,
       SymmetricBipole,
       FACTSLCCPortKind,
       AlternatingCurrentSystemPort,
       DirectCurrentPolePort,
       MetallicReturnPort,
       FACTSLCCPortDefinition,
       FACTSLCCRatedBases,
       FACTSLCCTimingParameters,
       FACTSLCCControlLoop,
       FACTSLCCUncertaintyAlternative,
       facts_lcc_uncertain_parameter_value,
       FACTSLCCPeriodicInitializationPolicy,
       FACTSLCCEventKind,
       FACTSLCCReferenceStep,
       FACTSLCCBranchConnection,
       FACTSLCCBypass,
       FACTSLCCBlock,
       FACTSLCCDeblock,
       FACTSLCCAlternatingCurrentFault,
       FACTSLCCDirectCurrentFault,
       FACTSLCCValveMisfire,
       FACTSLCCEventCommand,
       FACTSLCCSystemSelection,
       FACTSLCCSystemSpecification,
       FACTSLCCSystemReadiness,
       facts_lcc_system_signature,
       facts_lcc_system_readiness,
       facts_lcc_system_is_ready,
       validate_facts_lcc_event_calendar,
       facts_lcc_commands_at_boundary

@enum FACTSLCCSystemFamily begin
    ThyristorControlledReactorSystem
    ThyristorSwitchedCapacitorSystem
    StaticVarCompensatorSystem
    ThyristorControlledSeriesCapacitorSystem
    ThyristorSwitchedQuadraturePhaseShifterSystem
    TwoLevelStaticSynchronousCompensatorSystem
    TwoLevelStaticSynchronousSeriesCompensatorSystem
    TwoLevelUnifiedPowerFlowControllerSystem
    TwoLineInterlinePowerFlowControllerSystem
    LineCommutatedConverterHVDCSystem
end

@enum LCCPoleMode begin
    MetallicReturnMonopole
    SymmetricBipole
end

@enum FACTSLCCPortKind begin
    AlternatingCurrentSystemPort
    DirectCurrentPolePort
    MetallicReturnPort
end

struct FACTSLCCPortDefinition
    identity::Symbol
    kind::FACTSLCCPortKind
    ordered_nodes::Tuple{Vararg{Int}}
    voltage_orientation::String
    current_orientation::String

    function FACTSLCCPortDefinition(
        identity::Symbol,
        kind::FACTSLCCPortKind,
        ordered_nodes;
        voltage_orientation::AbstractString,
        current_orientation::AbstractString="positive into the FACTS or LCC system",
    )
        isempty(String(identity)) && throw(ArgumentError(
            "FACTS/LCC port identity must not be empty",
        ))
        nodes = Tuple(Int.(ordered_nodes))
        length(nodes) >= 2 || throw(ArgumentError(
            "FACTS/LCC ports require at least two ordered nodes",
        ))
        all(>=(0), nodes) || throw(ArgumentError(
            "FACTS/LCC port nodes must be nonnegative",
        ))
        length(unique(nodes)) == length(nodes) || throw(ArgumentError(
            "FACTS/LCC port nodes must be unique",
        ))
        isempty(strip(voltage_orientation)) && throw(ArgumentError(
            "FACTS/LCC voltage orientation must not be empty",
        ))
        isempty(strip(current_orientation)) && throw(ArgumentError(
            "FACTS/LCC current orientation must not be empty",
        ))
        return new(
            identity,
            kind,
            nodes,
            String(voltage_orientation),
            String(current_orientation),
        )
    end
end

struct FACTSLCCRatedBases
    ac_line_line_rms_voltage_v::Float64
    dc_pole_to_return_voltage_v::Float64
    current_a::Float64
    power_va::Float64
    frequency_hz::Float64

    function FACTSLCCRatedBases(
        ac_line_line_rms_voltage_v,
        dc_pole_to_return_voltage_v,
        current_a,
        power_va,
        frequency_hz,
    )
        values = Float64.((
            ac_line_line_rms_voltage_v,
            dc_pole_to_return_voltage_v,
            current_a,
            power_va,
            frequency_hz,
        ))
        all(isfinite, values) && all(>(0.0), values) || throw(ArgumentError(
            "FACTS/LCC rated bases must be finite and positive",
        ))
        return new(values...)
    end
end

Base.@kwdef struct FACTSLCCTimingParameters
    fixed_step_s::Float64
    control_period_s::Float64
    firing_frequency_hz::Float64
    carrier_frequency_hz::Float64 = 0.0
    measurement_delay_s::Float64 = 0.0
    command_delay_s::Float64 = 0.0
    minimum_pulse_s::Float64 = 0.0
end

struct FACTSLCCControlLoop
    identity::Symbol
    measured_quantity::Symbol
    commanded_quantity::Symbol
    reference::Float64
    proportional_gain::Float64
    integral_gain_per_s::Float64
    lower_limit::Float64
    upper_limit::Float64
    provenance::ParameterProvenance

    function FACTSLCCControlLoop(
        identity::Symbol,
        measured_quantity::Symbol,
        commanded_quantity::Symbol;
        reference::Real,
        proportional_gain::Real,
        integral_gain_per_s::Real,
        lower_limit::Real,
        upper_limit::Real,
        provenance::ParameterProvenance,
    )
        all(name -> !isempty(String(name)),
            (identity, measured_quantity, commanded_quantity)) || throw(ArgumentError(
            "FACTS/LCC control identities must not be empty",
        ))
        values = Float64.((
            reference,
            proportional_gain,
            integral_gain_per_s,
            lower_limit,
            upper_limit,
        ))
        all(isfinite, values) || throw(ArgumentError(
            "FACTS/LCC control values must be finite",
        ))
        values[4] < values[5] || throw(ArgumentError(
            "FACTS/LCC control lower limit must be below its upper limit",
        ))
        values[4] <= values[1] <= values[5] || throw(ArgumentError(
            "FACTS/LCC control reference must lie inside its limits",
        ))
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "FACTS/LCC control provenance must describe a physical parameter",
        ))
        return new(identity, measured_quantity, commanded_quantity, values..., provenance)
    end
end

function _facts_lcc_splitmix64_uniform(seed::UInt64, draw_index::Int)
    draw_index > 0 || throw(ArgumentError(
        "FACTS/LCC uncertainty draw index must be positive",
    ))
    value = seed + UInt64(draw_index) * UInt64(0x9e3779b97f4a7c15)
    value = (value ⊻ (value >> 30)) * UInt64(0xbf58476d1ce4e5b9)
    value = (value ⊻ (value >> 27)) * UInt64(0x94d049bb133111eb)
    value = value ⊻ (value >> 31)
    return Float64(value >> 11) * 0x1.0p-53
end

"""One reproducible bounded physical-parameter alternative.

The selected SI value is generated by the versioned SplitMix64 recurrence from
the exact stream seed and positive draw index. This contract is deterministic,
portable, serializable, and contains no process-global random state.
"""
struct FACTSLCCUncertaintyAlternative
    identity::Symbol
    parameter_owner::Symbol
    parameter::Symbol
    nominal_value_si::Float64
    lower_value_si::Float64
    upper_value_si::Float64
    selected_value_si::Float64
    generator_algorithm::Symbol
    stream_identity::Symbol
    seed::UInt64
    draw_index::Int
    provenance::ParameterProvenance

    function FACTSLCCUncertaintyAlternative(
        identity::Symbol,
        parameter_owner::Symbol,
        parameter::Symbol;
        nominal_value_si::Real,
        lower_value_si::Real,
        upper_value_si::Real,
        stream_identity::Symbol,
        seed::Integer,
        draw_index::Integer,
        provenance::ParameterProvenance,
    )
        all(name -> !isempty(String(name)), (
            identity,
            parameter_owner,
            parameter,
            stream_identity,
        )) || throw(ArgumentError(
            "FACTS/LCC uncertainty identities must not be empty",
        ))
        nominal, lower, upper = Float64.((
            nominal_value_si,
            lower_value_si,
            upper_value_si,
        ))
        all(isfinite, (nominal, lower, upper)) && lower < upper &&
            lower <= nominal <= upper || throw(ArgumentError(
                "FACTS/LCC uncertainty bounds must be finite, ordered, and contain the nominal value",
            ))
        seed_value = UInt64(seed)
        index = Int(draw_index)
        fraction = _facts_lcc_splitmix64_uniform(seed_value, index)
        selected = lower + fraction * (upper - lower)
        lower <= selected <= upper || throw(ArgumentError(
            "FACTS/LCC uncertainty generator produced a value outside its declared bounds",
        ))
        provenance.nature === PhysicalModelParameter || throw(ArgumentError(
            "FACTS/LCC uncertainty provenance must describe a physical parameter",
        ))
        return new(
            identity,
            parameter_owner,
            parameter,
            nominal,
            lower,
            upper,
            selected,
            :splitmix64_uniform_v1,
            stream_identity,
            seed_value,
            index,
            provenance,
        )
    end
end

function facts_lcc_uncertain_parameter_value(
    alternative::FACTSLCCUncertaintyAlternative,
    parameter_owner::Symbol,
    parameter::Symbol,
)
    alternative.parameter_owner === parameter_owner &&
        alternative.parameter === parameter || throw(ArgumentError(
            "FACTS/LCC uncertainty alternative does not own the requested physical parameter",
        ))
    return alternative.selected_value_si
end

"""Numerical policy for an explicitly solved energized periodic FACTS/LCC state.

The period map executes the complete switching-detailed runtime. Convergence is
accepted only from a named state inventory and an independently repeated
first-step phase probe; the iterations are initialization evidence, not a
hidden output warm-up interval.
"""
struct FACTSLCCPeriodicInitializationPolicy
    maximum_iterations::Int
    absolute_state_tolerance::Float64
    relative_state_tolerance::Float64
    first_step_scaled_discontinuity_tolerance::Float64
    thermal_anderson_acceleration::Bool
    slow_state_anderson_acceleration::Bool
    subtick_pwm_resolution::Bool

    function FACTSLCCPeriodicInitializationPolicy(;
        maximum_iterations::Integer=24,
        absolute_state_tolerance::Real=1.0e-8,
        relative_state_tolerance::Real=1.0e-8,
        first_step_scaled_discontinuity_tolerance::Real=2.0e-8,
        thermal_anderson_acceleration::Bool=true,
        slow_state_anderson_acceleration::Bool=true,
        subtick_pwm_resolution::Bool=true,
    )
        iterations = Int(maximum_iterations)
        iterations >= 3 || throw(ArgumentError(
            "periodic FACTS/LCC initialization requires at least three iterations",
        ))
        tolerances = Float64.((
            absolute_state_tolerance,
            relative_state_tolerance,
            first_step_scaled_discontinuity_tolerance,
        ))
        all(value -> isfinite(value) && value > 0.0, tolerances) ||
            throw(ArgumentError(
                "periodic FACTS/LCC initialization tolerances must be finite and positive",
            ))
        return new(
            iterations,
            tolerances...,
            thermal_anderson_acceleration,
            slow_state_anderson_acceleration,
            subtick_pwm_resolution,
        )
    end
end

@enum FACTSLCCEventKind begin
    FACTSLCCReferenceStep
    FACTSLCCBranchConnection
    FACTSLCCBypass
    FACTSLCCBlock
    FACTSLCCDeblock
    FACTSLCCAlternatingCurrentFault
    FACTSLCCDirectCurrentFault
    FACTSLCCValveMisfire
end

function _facts_lcc_event_priority(kind::FACTSLCCEventKind)
    kind in (FACTSLCCAlternatingCurrentFault, FACTSLCCDirectCurrentFault) && return -50
    kind === FACTSLCCBlock && return -40
    kind === FACTSLCCValveMisfire && return -30
    kind === FACTSLCCBypass && return -20
    kind === FACTSLCCBranchConnection && return -10
    kind === FACTSLCCReferenceStep && return 0
    return 20
end

struct FACTSLCCEventCommand
    identity::Symbol
    kind::FACTSLCCEventKind
    time_s::Float64
    target::Symbol
    value::Float64
    reference_identity::Union{Nothing,Symbol}
    priority::Int

    function FACTSLCCEventCommand(
        identity::Symbol,
        kind::FACTSLCCEventKind,
        time_s::Real,
        target::Symbol;
        value::Real=0.0,
        reference_identity::Union{Nothing,Symbol}=nothing,
    )
        isempty(String(identity)) && throw(ArgumentError(
            "FACTS/LCC event identity must not be empty",
        ))
        isempty(String(target)) && throw(ArgumentError(
            "FACTS/LCC event target must not be empty",
        ))
        time = Float64(time_s)
        event_value = Float64(value)
        isfinite(time) && time >= 0.0 && isfinite(event_value) || throw(ArgumentError(
            "FACTS/LCC event time and value must be finite and time must be nonnegative",
        ))
        clearing = kind === FACTSLCCDeblock
        clearing == (reference_identity !== nothing) || throw(ArgumentError(
            "only a FACTS/LCC deblock event references one prior block event",
        ))
        return new(
            identity,
            kind,
            time,
            target,
            event_value,
            reference_identity,
            _facts_lcc_event_priority(kind),
        )
    end
end

_facts_lcc_event_order_key(command::FACTSLCCEventCommand) =
    (command.time_s, command.priority, String(command.identity))

function _validate_facts_lcc_event_commands(commands)
    ids = getfield.(commands, :identity)
    length(unique(ids)) == length(ids) || throw(ArgumentError(
        "FACTS/LCC event identities must be unique",
    ))
    issorted(_facts_lcc_event_order_key.(commands)) || throw(ArgumentError(
        "FACTS/LCC events must retain time, physical-priority and identity order",
    ))
    blocks = Dict{Symbol,FACTSLCCEventCommand}()
    released = Set{Symbol}()
    for command in commands
        if command.kind === FACTSLCCBlock
            blocks[command.identity] = command
        elseif command.kind === FACTSLCCDeblock
            block = get(blocks, command.reference_identity, nothing)
            block === nothing && throw(ArgumentError(
                "FACTS/LCC deblock references an unavailable prior block",
            ))
            block.time_s < command.time_s && block.target === command.target ||
                throw(ArgumentError(
                    "FACTS/LCC deblock must follow and target its referenced block",
                ))
            command.reference_identity in released && throw(ArgumentError(
                "each FACTS/LCC block may be released only once",
            ))
            push!(released, something(command.reference_identity))
        end
    end
    Set(keys(blocks)) == released || throw(ArgumentError(
        "every FACTS/LCC block requires exactly one later deblock",
    ))
    return commands
end

struct FACTSLCCSystemSelection
    family::FACTSLCCSystemFamily
    pulse_count::Int
    pole_mode::Union{Nothing,LCCPoleMode}
    thermal_stage_count::Int

    function FACTSLCCSystemSelection(
        family::FACTSLCCSystemFamily;
        pulse_count::Integer=0,
        pole_mode::Union{Nothing,LCCPoleMode}=nothing,
        thermal_stage_count::Integer=1,
    )
        pulses = Int(pulse_count)
        stages = Int(thermal_stage_count)
        1 <= stages <= 8 || throw(ArgumentError(
            "FACTS/LCC thermal stage count must lie from one through eight",
        ))
        if family === LineCommutatedConverterHVDCSystem
            pulses in (6, 12) || throw(ArgumentError(
                "LCC-HVDC requires exactly six or twelve pulses",
            ))
            pole_mode === nothing && throw(ArgumentError(
                "LCC-HVDC requires an explicit metallic-return monopole or symmetric-bipole mode",
            ))
        else
            pulses == 0 && pole_mode === nothing || throw(ArgumentError(
                "non-LCC FACTS systems cannot claim an LCC pulse count or pole mode",
            ))
        end
        return new(family, pulses, pole_mode, stages)
    end
end

struct FACTSLCCSystemSpecification{P<:Tuple,C<:Tuple,E<:Tuple,S<:Tuple,U<:Tuple}
    schema::Symbol
    identity::Symbol
    selection::FACTSLCCSystemSelection
    ports::P
    constituent_signatures::S
    rated_bases::FACTSLCCRatedBases
    timing::FACTSLCCTimingParameters
    controls::C
    event_commands::E
    provenance::Tuple{Vararg{ParameterProvenance}}
    uncertainty_alternatives::U
    validity_domain::ModelValidityDomain
    output_channels::Tuple{Vararg{Symbol}}
    signature_sha256::String
end

function _facts_lcc_signature(parts...)
    io = IOBuffer()
    for part in parts
        print(io, repr(part), '\n')
    end
    return bytes2hex(sha256(take!(io)))
end

function FACTSLCCSystemSpecification(
    identity::Symbol,
    selection::FACTSLCCSystemSelection,
    ports,
    constituent_signatures,
    rated_bases::FACTSLCCRatedBases,
    timing::FACTSLCCTimingParameters,
    controls,
    provenance,
    validity_domain::ModelValidityDomain;
    event_commands=FACTSLCCEventCommand[],
    uncertainty_alternatives=FACTSLCCUncertaintyAlternative[],
    output_channels=(
        :terminal_voltage_v,
        :terminal_current_a,
        :active_power_w,
        :reactive_power_var,
        :stored_energy_j,
    ),
)
    isempty(String(identity)) && throw(ArgumentError(
        "FACTS/LCC system identity must not be empty",
    ))
    port_values = Tuple(ports)
    !isempty(port_values) && all(port -> port isa FACTSLCCPortDefinition, port_values) ||
        throw(ArgumentError("FACTS/LCC systems require typed electrical ports"))
    port_ids = getfield.(port_values, :identity)
    length(unique(port_ids)) == length(port_ids) || throw(ArgumentError(
        "FACTS/LCC port identities must be unique",
    ))
    signatures = Tuple(String.(constituent_signatures))
    !isempty(signatures) && all(value -> !isempty(strip(value)), signatures) ||
        throw(ArgumentError(
            "FACTS/LCC systems require nonempty exact constituent signatures",
        ))
    controls_values = Tuple(controls)
    all(control -> control isa FACTSLCCControlLoop, controls_values) ||
        throw(ArgumentError("FACTS/LCC controls must be typed control loops"))
    control_ids = getfield.(controls_values, :identity)
    length(unique(control_ids)) == length(control_ids) || throw(ArgumentError(
        "FACTS/LCC control identities must be unique",
    ))
    commands = Tuple(event_commands)
    all(command -> command isa FACTSLCCEventCommand, commands) || throw(ArgumentError(
        "FACTS/LCC event calendar requires typed commands",
    ))
    _validate_facts_lcc_event_commands(commands)
    provenance_values = Tuple(provenance)
    !isempty(provenance_values) &&
        all(value -> value isa ParameterProvenance, provenance_values) ||
        throw(ArgumentError("FACTS/LCC systems require typed parameter provenance"))
    alternatives = Tuple(uncertainty_alternatives)
    all(value -> value isa FACTSLCCUncertaintyAlternative, alternatives) ||
        throw(ArgumentError(
            "FACTS/LCC uncertainty alternatives must use the typed deterministic contract",
        ))
    alternative_ids = getfield.(alternatives, :identity)
    length(unique(alternative_ids)) == length(alternative_ids) ||
        throw(ArgumentError(
            "FACTS/LCC uncertainty alternative identities must be unique",
        ))
    alternative_parameters = [
        (value.parameter_owner, value.parameter) for value in alternatives
    ]
    length(unique(alternative_parameters)) == length(alternative_parameters) ||
        throw(ArgumentError(
            "one FACTS/LCC specification cannot select two alternatives for the same physical parameter",
        ))
    outputs = Tuple(Symbol.(output_channels))
    !isempty(outputs) && length(unique(outputs)) == length(outputs) ||
        throw(ArgumentError("FACTS/LCC output channels must be nonempty and unique"))
    signature = _facts_lcc_signature(
        :aimora_facts_lcc_system_v1,
        identity,
        selection,
        port_values,
        signatures,
        rated_bases,
        timing,
        controls_values,
        commands,
        provenance_values,
        alternatives,
        validity_domain,
        outputs,
    )
    return FACTSLCCSystemSpecification(
        :aimora_facts_lcc_system_v1,
        identity,
        selection,
        port_values,
        signatures,
        rated_bases,
        timing,
        controls_values,
        commands,
        provenance_values,
        alternatives,
        validity_domain,
        outputs,
        signature,
    )
end

struct FACTSLCCSystemReadiness
    accepted::Bool
    reason::Symbol
    message::String
    family::FACTSLCCSystemFamily
    pulse_count::Int
    pole_mode::Union{Nothing,LCCPoleMode}
    specification_signature_sha256::String
end

facts_lcc_system_is_ready(readiness::FACTSLCCSystemReadiness) = readiness.accepted

function _facts_lcc_refusal(specification, reason, message)
    selection = specification.selection
    return FACTSLCCSystemReadiness(
        false,
        reason,
        message,
        selection.family,
        selection.pulse_count,
        selection.pole_mode,
        specification.signature_sha256,
    )
end

function facts_lcc_system_readiness(specification::FACTSLCCSystemSpecification)
    timing = specification.timing
    timing_values = (
        timing.fixed_step_s,
        timing.control_period_s,
        timing.firing_frequency_hz,
        timing.carrier_frequency_hz,
        timing.measurement_delay_s,
        timing.command_delay_s,
        timing.minimum_pulse_s,
    )
    all(isfinite, timing_values) || return _facts_lcc_refusal(
        specification,
        :invalid_timing,
        "FACTS/LCC timing values must be finite",
    )
    timing.fixed_step_s > 0.0 && timing.control_period_s > 0.0 &&
        timing.firing_frequency_hz > 0.0 || return _facts_lcc_refusal(
        specification,
        :invalid_timing,
        "fixed step, control period and firing frequency must be positive",
    )
    all(>=(0.0), timing_values[4:end]) || return _facts_lcc_refusal(
        specification,
        :invalid_timing,
        "carrier, delay and minimum-pulse values must be nonnegative",
    )
    active_frequency = max(timing.firing_frequency_hz, timing.carrier_frequency_hz)
    timing.fixed_step_s <= inv(40.0 * active_frequency) || return _facts_lcc_refusal(
        specification,
        :unresolved_switching,
        "fixed step must provide at least forty points per firing or carrier period",
    )
    timing.measurement_delay_s + timing.command_delay_s <= timing.control_period_s ||
        return _facts_lcc_refusal(
            specification,
            :invalid_control_delay,
            "measurement and command delay exceed the control period",
        )
    ac_ports = count(port -> port.kind === AlternatingCurrentSystemPort, specification.ports)
    ac_ports > 0 || return _facts_lcc_refusal(
        specification,
        :missing_ac_port,
        "FACTS/LCC systems require at least one explicit AC port",
    )
    family = specification.selection.family
    if family === LineCommutatedConverterHVDCSystem
        count(port -> port.kind === DirectCurrentPolePort, specification.ports) > 0 ||
            return _facts_lcc_refusal(
                specification,
                :missing_dc_port,
                "LCC-HVDC requires explicit DC pole ports",
            )
        count(port -> port.kind === MetallicReturnPort, specification.ports) == 1 ||
            return _facts_lcc_refusal(
                specification,
                :missing_metallic_return,
                "LCC-HVDC requires exactly one explicit metallic-return port",
            )
    elseif any(port -> port.kind !== AlternatingCurrentSystemPort, specification.ports)
        return _facts_lcc_refusal(
            specification,
            :unexpected_dc_port,
            "FACTS systems cannot claim an LCC DC pole or metallic-return port",
        )
    end
    return FACTSLCCSystemReadiness(
        true,
        :ready,
        "switching-detailed FACTS/LCC specification is ready for an activated production backend",
        family,
        specification.selection.pulse_count,
        specification.selection.pole_mode,
        specification.signature_sha256,
    )
end

facts_lcc_system_signature(specification::FACTSLCCSystemSpecification) =
    specification.signature_sha256

function validate_facts_lcc_event_calendar(
    specification::FACTSLCCSystemSpecification;
    start_time_s::Real,
    stop_time_s::Real,
    admitted_targets,
)
    start_time = Float64(start_time_s)
    stop_time = Float64(stop_time_s)
    isfinite(start_time) && isfinite(stop_time) && 0.0 <= start_time < stop_time ||
        throw(ArgumentError(
            "FACTS/LCC event horizon must be finite, nonnegative and increasing",
        ))
    targets = Set(Symbol.(admitted_targets))
    !isempty(targets) || throw(ArgumentError(
        "FACTS/LCC event calendar requires admitted targets",
    ))
    step = specification.timing.fixed_step_s
    for command in specification.event_commands
        start_time < command.time_s <= stop_time || throw(ArgumentError(
            "FACTS/LCC events must occur after the start and no later than the stop",
        ))
        command.target in targets || throw(ArgumentError(
            "FACTS/LCC event target is outside the prepared system",
        ))
        index = (command.time_s - start_time) / step
        isapprox(index, round(index); atol=1.0e-10, rtol=1.0e-10) ||
            throw(ArgumentError(
                "FACTS/LCC events must lie exactly on the fixed-step calendar",
            ))
    end
    return specification
end

function facts_lcc_commands_at_boundary(
    specification::FACTSLCCSystemSpecification,
    time_s::Real,
)
    time = Float64(time_s)
    isfinite(time) && time >= 0.0 || throw(ArgumentError(
        "FACTS/LCC event query time must be finite and nonnegative",
    ))
    tolerance = 16.0 * eps(Float64) *
        max(abs(time), specification.timing.fixed_step_s)
    return Tuple(command for command in specification.event_commands if
        abs(command.time_s - time) <= tolerance)
end
