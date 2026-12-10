using SHA: sha256

abstract type AbstractPowerSemiconductorFidelityComponent end

function _generic_semiconductor_provenance(
    units::AbstractString,
    validity_domain::AbstractString,
)
    return ParameterProvenance(
        "AIMORA generic caller-supplied semiconductor parameters",
        String(units),
        "converted explicitly to Float64 SI quantities without inferred device scaling",
        "unknown unless narrowed by the caller's parameter record",
        String(validity_domain),
        PhysicalModelParameter,
    )
end

function _validate_semiconductor_provenance(
    provenance::NonlinearParameterProvenance,
    owner::AbstractString,
)
    provenance.nature === PhysicalModelParameter || throw(ArgumentError(
        "$owner provenance must describe physical model parameters",
    ))
    isempty(strip(provenance.source)) && throw(ArgumentError(
        "$owner provenance source must not be empty",
    ))
    isempty(strip(provenance.units)) && throw(ArgumentError(
        "$owner provenance units must not be empty",
    ))
    isempty(strip(provenance.transformation)) && throw(ArgumentError(
        "$owner provenance transformation must not be empty",
    ))
    isempty(strip(provenance.uncertainty)) && throw(ArgumentError(
        "$owner provenance uncertainty must not be empty",
    ))
    isempty(strip(provenance.validity_domain)) && throw(ArgumentError(
        "$owner provenance validity domain must not be empty",
    ))
    return provenance
end

"""Latest observed reverse stored-charge removal episode, in seconds."""
struct PowerSemiconductorRecoveryEpisode
    status::Symbol
    onset_s::Union{Nothing,Float64}
    observed_time_s::Union{Nothing,Float64}
    duration_s::Union{Nothing,Float64}
end

function _power_semiconductor_recovery_episode(status, onset, observed)
    duration = status in (:active, :completed) ? observed - onset : nothing
    return PowerSemiconductorRecoveryEpisode(status, onset, observed, duration)
end

"""First-order stored-charge state for a diode or an explicitly selected antiparallel path."""
mutable struct RecoveredChargeFidelity <: AbstractPowerSemiconductorFidelityComponent
    lifetime_s::Float64
    stored_charge_c::Float64
    previous_stored_charge_c::Float64
    recovery_active::Bool
    last_recovery_current_a::Float64
    peak_reverse_current_a::Float64
    cumulative_recovered_charge_c::Float64
    recovery_start_time_s::Float64
    last_recovery_duration_s::Float64
    recovery_zero_event_count::Int
    last_recovery_zero_time_s::Float64
    episode::Union{Nothing,PowerSemiconductorRecoveryEpisode}
    provenance::NonlinearParameterProvenance
end

function RecoveredChargeFidelity(
    lifetime_s::Real;
    initial_charge_c::Real=0.0,
    provenance::NonlinearParameterProvenance=_generic_semiconductor_provenance(
        "second and coulomb",
        "first-order recovered charge with positive lifetime through 10 ms and charge from zero through 10 C",
    ),
)
    lifetime = Float64(lifetime_s)
    initial_charge = Float64(initial_charge_c)
    isfinite(lifetime) && 0.0 < lifetime <= 1.0e-2 || throw(ArgumentError(
        "recovered-charge lifetime must be finite, positive, and no greater than 10 ms",
    ))
    isfinite(initial_charge) && 0.0 <= initial_charge <= 10.0 || throw(ArgumentError(
        "initial recovered charge must be finite and between zero and 10 C",
    ))
    _validate_semiconductor_provenance(provenance, "recovered-charge")
    return RecoveredChargeFidelity(
        lifetime,
        initial_charge,
        initial_charge,
        false,
        0.0,
        0.0,
        0.0,
        Inf,
        0.0,
        0,
        -Inf,
        nothing,
        provenance,
    )
end

"""Positive continuous voltage-dependent junction charge with an accepted voltage history."""
mutable struct NonlinearJunctionChargeFidelity <: AbstractPowerSemiconductorFidelityComponent
    zero_bias_capacitance_f::Float64
    junction_voltage_v::Float64
    grading_exponent::Float64
    minimum_voltage_v::Float64
    maximum_voltage_v::Float64
    previous_voltage_v::Float64
    previous_charge_c::Float64
    last_capacitance_f::Float64
    last_charge_c::Float64
    last_displacement_current_a::Float64
    provenance::NonlinearParameterProvenance
end

function power_semiconductor_junction_capacitance(
    zero_bias_capacitance_f::Real,
    junction_voltage_v::Real,
    grading_exponent::Real,
    voltage_v::Real,
)
    capacitance = Float64(zero_bias_capacitance_f)
    junction_voltage = Float64(junction_voltage_v)
    exponent = Float64(grading_exponent)
    voltage = Float64(voltage_v)
    isfinite(capacitance) && capacitance > 0.0 || throw(ArgumentError(
        "zero-bias junction capacitance must be finite and positive",
    ))
    isfinite(junction_voltage) && junction_voltage > 0.0 || throw(ArgumentError(
        "junction voltage must be finite and positive",
    ))
    isfinite(exponent) && 0.0 <= exponent < 1.0 || throw(ArgumentError(
        "junction grading exponent must be finite and in [0, 1)",
    ))
    isfinite(voltage) || throw(ArgumentError("junction voltage evaluation must be finite"))
    return voltage >= 0.0 ? capacitance :
        capacitance * (1.0 - voltage / junction_voltage)^(-exponent)
end

function power_semiconductor_junction_charge(
    zero_bias_capacitance_f::Real,
    junction_voltage_v::Real,
    grading_exponent::Real,
    voltage_v::Real,
)
    capacitance = Float64(zero_bias_capacitance_f)
    junction_voltage = Float64(junction_voltage_v)
    exponent = Float64(grading_exponent)
    voltage = Float64(voltage_v)
    power_semiconductor_junction_capacitance(
        capacitance,
        junction_voltage,
        exponent,
        voltage,
    )
    voltage >= 0.0 && return capacitance * voltage
    normalized = 1.0 - voltage / junction_voltage
    return -capacitance * junction_voltage *
        (normalized^(1.0 - exponent) - 1.0) / (1.0 - exponent)
end

function _power_semiconductor_junction_charge_capacitance(
    fidelity::NonlinearJunctionChargeFidelity,
    voltage_v::Float64,
)
    fidelity.minimum_voltage_v <= voltage_v <= fidelity.maximum_voltage_v ||
        throw(DomainError(
            voltage_v,
            "junction voltage lies outside its declared domain",
        ))
    voltage_v == fidelity.previous_voltage_v && return (
        fidelity.previous_charge_c,
        fidelity.last_capacitance_f,
    )
    capacitance = fidelity.zero_bias_capacitance_f
    voltage_v >= 0.0 && return capacitance * voltage_v, capacitance
    normalized = 1.0 - voltage_v / fidelity.junction_voltage_v
    normalized_negative_power = normalized^(-fidelity.grading_exponent)
    charge = -capacitance * fidelity.junction_voltage_v * (
        normalized * normalized_negative_power - 1.0
    ) / (1.0 - fidelity.grading_exponent)
    return charge, capacitance * normalized_negative_power
end

function power_semiconductor_junction_stored_energy(
    zero_bias_capacitance_f::Real,
    junction_voltage_v::Real,
    grading_exponent::Real,
    voltage_v::Real,
)
    capacitance = Float64(zero_bias_capacitance_f)
    junction_voltage = Float64(junction_voltage_v)
    exponent = Float64(grading_exponent)
    voltage = Float64(voltage_v)
    power_semiconductor_junction_capacitance(
        capacitance,
        junction_voltage,
        exponent,
        voltage,
    )
    voltage >= 0.0 && return 0.5 * capacitance * voltage^2
    normalized = 1.0 - voltage / junction_voltage
    return capacitance * junction_voltage^2 * (
        (normalized^(2.0 - exponent) - 1.0) / (2.0 - exponent) -
        (normalized^(1.0 - exponent) - 1.0) / (1.0 - exponent)
    )
end

function NonlinearJunctionChargeFidelity(
    zero_bias_capacitance_f::Real,
    junction_voltage_v::Real,
    grading_exponent::Real;
    voltage_domain_v::Tuple{<:Real,<:Real}=(-20_000.0, 20_000.0),
    initial_voltage_v::Real=0.0,
    provenance::NonlinearParameterProvenance=_generic_semiconductor_provenance(
        "farad, volt, and dimensionless grading exponent",
        "continuous positive junction charge over one explicitly bounded terminal-voltage domain",
    ),
)
    capacitance = Float64(zero_bias_capacitance_f)
    junction_voltage = Float64(junction_voltage_v)
    exponent = Float64(grading_exponent)
    minimum_voltage, maximum_voltage = Float64.(voltage_domain_v)
    initial_voltage = Float64(initial_voltage_v)
    1.0e-12 <= capacitance <= 1.0e-2 || throw(ArgumentError(
        "zero-bias junction capacitance must be between 1 pF and 10 mF",
    ))
    isfinite(junction_voltage) && junction_voltage > 0.0 || throw(ArgumentError(
        "junction voltage must be finite and positive",
    ))
    isfinite(exponent) && 0.0 <= exponent < 1.0 || throw(ArgumentError(
        "junction grading exponent must be finite and in [0, 1)",
    ))
    isfinite(minimum_voltage) && isfinite(maximum_voltage) &&
        minimum_voltage < maximum_voltage || throw(ArgumentError(
        "junction voltage domain must be finite and increasing",
    ))
    minimum_voltage <= initial_voltage <= maximum_voltage || throw(ArgumentError(
        "initial junction voltage lies outside its declared domain",
    ))
    _validate_semiconductor_provenance(provenance, "nonlinear-junction-charge")
    initial_charge = power_semiconductor_junction_charge(
        capacitance,
        junction_voltage,
        exponent,
        initial_voltage,
    )
    initial_capacitance = power_semiconductor_junction_capacitance(
        capacitance,
        junction_voltage,
        exponent,
        initial_voltage,
    )
    return NonlinearJunctionChargeFidelity(
        capacitance,
        junction_voltage,
        exponent,
        minimum_voltage,
        maximum_voltage,
        initial_voltage,
        initial_charge,
        initial_capacitance,
        initial_charge,
        0.0,
        provenance,
    )
end

function power_semiconductor_junction_capacitance(
    fidelity::NonlinearJunctionChargeFidelity,
    voltage_v::Real,
)
    voltage = Float64(voltage_v)
    fidelity.minimum_voltage_v <= voltage <= fidelity.maximum_voltage_v || throw(DomainError(
        voltage,
        "junction voltage lies outside its declared domain",
    ))
    return power_semiconductor_junction_capacitance(
        fidelity.zero_bias_capacitance_f,
        fidelity.junction_voltage_v,
        fidelity.grading_exponent,
        voltage,
    )
end

function power_semiconductor_junction_charge(
    fidelity::NonlinearJunctionChargeFidelity,
    voltage_v::Real,
)
    voltage = Float64(voltage_v)
    fidelity.minimum_voltage_v <= voltage <= fidelity.maximum_voltage_v || throw(DomainError(
        voltage,
        "junction voltage lies outside its declared domain",
    ))
    return power_semiconductor_junction_charge(
        fidelity.zero_bias_capacitance_f,
        fidelity.junction_voltage_v,
        fidelity.grading_exponent,
        voltage,
    )
end

function power_semiconductor_junction_stored_energy(
    fidelity::NonlinearJunctionChargeFidelity,
    voltage_v::Real,
)
    voltage = Float64(voltage_v)
    fidelity.minimum_voltage_v <= voltage <= fidelity.maximum_voltage_v || throw(DomainError(
        voltage,
        "junction voltage lies outside its declared domain",
    ))
    return power_semiconductor_junction_stored_energy(
        fidelity.zero_bias_capacitance_f,
        fidelity.junction_voltage_v,
        fidelity.grading_exponent,
        voltage,
    )
end

"""Generic exponential forward-current tail active only after an accepted turn-off."""
mutable struct TurnOffTailFidelity <: AbstractPowerSemiconductorFidelityComponent
    decay_time_s::Float64
    cutoff_current_a::Float64
    active::Bool
    current_a::Float64
    initial_current_a::Float64
    turn_off_time_s::Float64
    last_duration_s::Float64
    cutoff_event_count::Int
    last_cutoff_time_s::Float64
    provenance::NonlinearParameterProvenance
end

function TurnOffTailFidelity(
    decay_time_s::Real;
    cutoff_current_a::Real=0.0,
    provenance::NonlinearParameterProvenance=_generic_semiconductor_provenance(
        "second and ampere",
        "generic nonnegative exponential forward-current tail through 10 ms",
    ),
)
    decay_time = Float64(decay_time_s)
    cutoff = Float64(cutoff_current_a)
    isfinite(decay_time) && 0.0 < decay_time <= 1.0e-2 || throw(ArgumentError(
        "turn-off-tail time constant must be finite, positive, and no greater than 10 ms",
    ))
    isfinite(cutoff) && cutoff >= 0.0 || throw(ArgumentError(
        "turn-off-tail cutoff current must be finite and nonnegative",
    ))
    _validate_semiconductor_provenance(provenance, "turn-off-tail")
    return TurnOffTailFidelity(
        decay_time,
        cutoff,
        false,
        0.0,
        0.0,
        Inf,
        0.0,
        0,
        -Inf,
        provenance,
    )
end

function _validate_energy_axis(axis::AbstractVector{<:Real}, name::AbstractString)
    values = Float64.(axis)
    2 <= length(values) <= 64 || throw(ArgumentError(
        "$name switching-energy axis must contain between two and 64 points",
    ))
    all(isfinite, values) || throw(ArgumentError("$name switching-energy axis must be finite"))
    all(diff(values) .> 0.0) || throw(ArgumentError(
        "$name switching-energy axis must be strictly increasing",
    ))
    return values
end

function _validate_energy_values(
    values::AbstractArray{<:Real,3},
    dimensions::NTuple{3,Int},
    name::AbstractString,
)
    size(values) == dimensions || throw(DimensionMismatch(
        "$name switching-energy table dimensions must match current, voltage, and temperature axes",
    ))
    energies = Float64.(values)
    all(value -> isfinite(value) && value >= 0.0, energies) || throw(ArgumentError(
        "$name switching-energy values must be finite and nonnegative",
    ))
    return energies
end

"""Deterministic trilinear turn-on, turn-off, and reverse-recovery event energy."""
mutable struct SwitchingEnergyTable <: AbstractPowerSemiconductorFidelityComponent
    current_axis_a::Vector{Float64}
    blocking_voltage_axis_v::Vector{Float64}
    junction_temperature_axis_k::Vector{Float64}
    turn_on_energy_j::Array{Float64,3}
    turn_off_energy_j::Array{Float64,3}
    reverse_recovery_energy_j::Array{Float64,3}
    cumulative_turn_on_energy_j::Float64
    cumulative_turn_off_energy_j::Float64
    cumulative_reverse_recovery_energy_j::Float64
    last_event_kind::Symbol
    last_event_energy_j::Float64
    last_event_transition_count::Int
    last_reverse_recovery_start_time_s::Float64
    provenance::NonlinearParameterProvenance
end

function SwitchingEnergyTable(
    current_axis_a::AbstractVector{<:Real},
    blocking_voltage_axis_v::AbstractVector{<:Real},
    junction_temperature_axis_k::AbstractVector{<:Real};
    turn_on_energy_j::AbstractArray{<:Real,3},
    turn_off_energy_j::AbstractArray{<:Real,3},
    reverse_recovery_energy_j::AbstractArray{<:Real,3},
    provenance::NonlinearParameterProvenance=_generic_semiconductor_provenance(
        "ampere, volt, kelvin, and joule",
        "deterministic nonnegative trilinear event energy with no extrapolation",
    ),
)
    current = _validate_energy_axis(current_axis_a, "current")
    voltage = _validate_energy_axis(blocking_voltage_axis_v, "blocking-voltage")
    temperature = _validate_energy_axis(junction_temperature_axis_k, "temperature")
    first(current) >= 0.0 || throw(ArgumentError(
        "switching-energy current axis must be nonnegative",
    ))
    first(voltage) >= 0.0 || throw(ArgumentError(
        "switching-energy blocking-voltage axis must be nonnegative",
    ))
    first(temperature) >= 200.0 && last(temperature) <= 600.0 || throw(ArgumentError(
        "switching-energy temperature axis must lie within 200 K through 600 K",
    ))
    dimensions = (length(current), length(voltage), length(temperature))
    on_energy = _validate_energy_values(turn_on_energy_j, dimensions, "turn-on")
    off_energy = _validate_energy_values(turn_off_energy_j, dimensions, "turn-off")
    recovery_energy = _validate_energy_values(
        reverse_recovery_energy_j,
        dimensions,
        "reverse-recovery",
    )
    _validate_semiconductor_provenance(provenance, "switching-energy")
    return SwitchingEnergyTable(
        current,
        voltage,
        temperature,
        on_energy,
        off_energy,
        recovery_energy,
        0.0,
        0.0,
        0.0,
        :none,
        0.0,
        0,
        Inf,
        provenance,
    )
end

function _energy_axis_cell(axis::Vector{Float64}, coordinate::Float64, name::AbstractString)
    first(axis) <= coordinate <= last(axis) || throw(DomainError(
        coordinate,
        "$name lies outside the switching-energy table domain; extrapolation is unavailable",
    ))
    coordinate == last(axis) && return length(axis) - 1, 1.0
    lower = searchsortedlast(axis, coordinate)
    lower = clamp(lower, 1, length(axis) - 1)
    fraction = (coordinate - axis[lower]) / (axis[lower + 1] - axis[lower])
    return lower, fraction
end

"""Distances to the declared axis limits and to the selected interpolation cell."""
struct SemiconductorEnergyAxisMargins
    domain_lower::Float64
    domain_upper::Float64
    cell_lower::Float64
    cell_upper::Float64
end

function _energy_axis_margins(axis, coordinate, index)
    return SemiconductorEnergyAxisMargins(
        coordinate - first(axis), last(axis) - coordinate,
        coordinate - axis[index], axis[index + 1] - coordinate,
    )
end

function _trilinear_energy(
    table::Array{Float64,3},
    current_axis::Vector{Float64},
    voltage_axis::Vector{Float64},
    temperature_axis::Vector{Float64},
    current_a::Float64,
    voltage_v::Float64,
    temperature_k::Float64,
    ::Val{Margins},
) where {Margins}
    current_index, current_fraction = _energy_axis_cell(current_axis, current_a, "current")
    voltage_index, voltage_fraction = _energy_axis_cell(voltage_axis, voltage_v, "blocking voltage")
    temperature_index, temperature_fraction = _energy_axis_cell(
        temperature_axis,
        temperature_k,
        "junction temperature",
    )
    energy = 0.0
    for current_offset in 0:1, voltage_offset in 0:1, temperature_offset in 0:1
        weight = (current_offset == 0 ? 1.0 - current_fraction : current_fraction) *
            (voltage_offset == 0 ? 1.0 - voltage_fraction : voltage_fraction) *
            (temperature_offset == 0 ? 1.0 - temperature_fraction : temperature_fraction)
        energy += weight * table[
            current_index + current_offset,
            voltage_index + voltage_offset,
            temperature_index + temperature_offset,
        ]
    end
    Margins || return energy
    return energy, (
        _energy_axis_margins(current_axis, current_a, current_index),
        _energy_axis_margins(voltage_axis, voltage_v, voltage_index),
        _energy_axis_margins(temperature_axis, temperature_k, temperature_index),
    )
end

function power_semiconductor_switching_energy(
    table::SwitchingEnergyTable,
    event_kind::Symbol,
    current_a::Real,
    blocking_voltage_v::Real,
    junction_temperature_k::Real,
)
    return _power_semiconductor_switching_energy(
        table, event_kind, current_a, blocking_voltage_v, junction_temperature_k, Val(false),
    )
end

function _power_semiconductor_switching_energy(
    table::SwitchingEnergyTable,
    event_kind::Symbol,
    current_a::Real,
    blocking_voltage_v::Real,
    junction_temperature_k::Real,
    margins::Val,
)
    current = Float64(current_a)
    voltage = Float64(blocking_voltage_v)
    temperature = Float64(junction_temperature_k)
    all(isfinite, (current, voltage, temperature)) || throw(ArgumentError(
        "switching-energy coordinates must be finite",
    ))
    current >= 0.0 && voltage >= 0.0 || throw(ArgumentError(
        "switching-energy current and blocking-voltage magnitudes must be nonnegative",
    ))
    values = if event_kind === :turn_on
        table.turn_on_energy_j
    elseif event_kind === :turn_off
        table.turn_off_energy_j
    elseif event_kind === :reverse_recovery
        table.reverse_recovery_energy_j
    else
        throw(ArgumentError("unknown switching-energy event kind $event_kind"))
    end
    return _trilinear_energy(
        values,
        table.current_axis_a,
        table.blocking_voltage_axis_v,
        table.junction_temperature_axis_k,
        current,
        voltage,
        temperature,
        margins,
    )
end

"""Passive one-through-eight-stage Cauer thermal state with ambient rejection."""
mutable struct CauerThermalFidelity <: AbstractPowerSemiconductorFidelityComponent
    capacitance_j_per_k::Vector{Float64}
    resistance_k_per_w::Vector{Float64}
    ambient_temperature_k::Float64
    node_temperature_k::Vector{Float64}
    minimum_temperature_k::Float64
    maximum_temperature_k::Float64
    last_loss_power_w::Float64
    last_ambient_heat_flow_w::Float64
    last_stored_energy_j::Float64
    cumulative_input_energy_j::Float64
    cumulative_ambient_energy_j::Float64
    provenance::NonlinearParameterProvenance
    trial_lower_conductance_w_per_k::Vector{Float64}
    trial_diagonal_conductance_w_per_k::Vector{Float64}
    trial_upper_conductance_w_per_k::Vector{Float64}
    trial_right_hand_side_w::Vector{Float64}
    trial_temperature_rise_k::Vector{Float64}
    trial_temperature_k::Vector{Float64}
    trial_storage_conductance_w_per_k::Vector{Float64}
    factorized_step_s::Float64
end

function CauerThermalFidelity(
    capacitance_j_per_k::AbstractVector{<:Real},
    resistance_k_per_w::AbstractVector{<:Real};
    ambient_temperature_k::Real=293.15,
    initial_temperature_k::AbstractVector{<:Real}=fill(
        Float64(ambient_temperature_k),
        length(capacitance_j_per_k),
    ),
    temperature_domain_k::Tuple{<:Real,<:Real}=(200.0, 600.0),
    provenance::NonlinearParameterProvenance=_generic_semiconductor_provenance(
        "joule per kelvin, kelvin per watt, kelvin, watt, and joule",
        "one-through-eight-stage passive lumped Cauer network over 200 K through 600 K",
    ),
)
    capacitance = Float64.(capacitance_j_per_k)
    resistance = Float64.(resistance_k_per_w)
    1 <= length(capacitance) <= 8 || throw(ArgumentError(
        "Cauer thermal network must contain between one and eight stages",
    ))
    length(resistance) == length(capacitance) || throw(DimensionMismatch(
        "Cauer network requires one resistance per thermal stage, including ambient rejection",
    ))
    all(value -> isfinite(value) && value > 0.0, capacitance) || throw(ArgumentError(
        "Cauer thermal capacitances must be finite and positive",
    ))
    all(value -> isfinite(value) && value > 0.0, resistance) || throw(ArgumentError(
        "Cauer thermal resistances must be finite and positive",
    ))
    ambient = Float64(ambient_temperature_k)
    temperatures = Float64.(initial_temperature_k)
    length(temperatures) == length(capacitance) || throw(DimensionMismatch(
        "initial thermal temperatures must cover every Cauer stage",
    ))
    minimum_temperature, maximum_temperature = Float64.(temperature_domain_k)
    200.0 <= minimum_temperature < maximum_temperature <= 600.0 || throw(ArgumentError(
        "thermal temperature domain must be increasing within 200 K through 600 K",
    ))
    minimum_temperature <= ambient <= maximum_temperature || throw(ArgumentError(
        "ambient temperature lies outside the declared thermal domain",
    ))
    all(temperature -> isfinite(temperature) &&
        minimum_temperature <= temperature <= maximum_temperature, temperatures) ||
        throw(ArgumentError("initial thermal-node temperature lies outside its domain"))
    _validate_semiconductor_provenance(provenance, "Cauer-thermal")
    rises = temperatures .- ambient
    stored_energy = sum(capacitance .* rises)
    ambient_flow = rises[end] / resistance[end]
    return CauerThermalFidelity(
        capacitance,
        resistance,
        ambient,
        temperatures,
        minimum_temperature,
        maximum_temperature,
        0.0,
        ambient_flow,
        stored_energy,
        0.0,
        0.0,
        provenance,
        zeros(Float64, max(0, length(capacitance) - 1)),
        zeros(Float64, length(capacitance)),
        zeros(Float64, max(0, length(capacitance) - 1)),
        zeros(Float64, length(capacitance)),
        zeros(Float64, length(capacitance)),
        copy(temperatures),
        zeros(Float64, length(capacitance)),
        NaN,
    )
end

function power_semiconductor_thermal_stored_energy(thermal::CauerThermalFidelity)
    stored_energy_j = 0.0
    for stage in eachindex(
        thermal.capacitance_j_per_k,
        thermal.node_temperature_k,
    )
        stored_energy_j += thermal.capacitance_j_per_k[stage] *
            (thermal.node_temperature_k[stage] - thermal.ambient_temperature_k)
    end
    return stored_energy_j
end

function _prepare_cauer_thermal_factorization!(
    thermal::CauerThermalFidelity,
    step_s::Float64,
)
    step_s == thermal.factorized_step_s && return thermal
    stage_count = length(thermal.capacitance_j_per_k)
    lower = thermal.trial_lower_conductance_w_per_k
    diagonal = thermal.trial_diagonal_conductance_w_per_k
    upper = thermal.trial_upper_conductance_w_per_k
    storage = thermal.trial_storage_conductance_w_per_k
    for stage in 1:stage_count
        storage[stage] = thermal.capacitance_j_per_k[stage] / step_s
        diagonal[stage] = storage[stage]
        if stage > 1
            coupling = inv(thermal.resistance_k_per_w[stage - 1])
            diagonal[stage] += coupling
            lower[stage - 1] = -coupling
        end
        if stage < stage_count
            coupling = inv(thermal.resistance_k_per_w[stage])
            diagonal[stage] += coupling
            upper[stage] = -coupling
        else
            diagonal[stage] += inv(thermal.resistance_k_per_w[stage])
        end
    end
    for stage in 2:stage_count
        elimination_factor = lower[stage - 1] / diagonal[stage - 1]
        lower[stage - 1] = elimination_factor
        diagonal[stage] -= elimination_factor * upper[stage - 1]
    end
    thermal.factorized_step_s = step_s
    return thermal
end

function _cauer_thermal_trial(
    thermal::CauerThermalFidelity,
    loss_power_w::Float64,
    step_s::Float64,
)
    isfinite(loss_power_w) && loss_power_w >= 0.0 || throw(ArgumentError(
        "accepted semiconductor thermal input power must be finite and nonnegative",
    ))
    isfinite(step_s) && step_s > 0.0 || throw(ArgumentError(
        "Cauer thermal timestep must be finite and positive",
    ))
    stage_count = length(thermal.capacitance_j_per_k)
    lower = thermal.trial_lower_conductance_w_per_k
    diagonal = thermal.trial_diagonal_conductance_w_per_k
    upper = thermal.trial_upper_conductance_w_per_k
    right_hand_side = thermal.trial_right_hand_side_w
    rise = thermal.trial_temperature_rise_k
    temperature = thermal.trial_temperature_k
    storage = thermal.trial_storage_conductance_w_per_k
    _prepare_cauer_thermal_factorization!(thermal, step_s)
    if stage_count == 4
        ambient = thermal.ambient_temperature_k
        @inbounds begin
            right_hand_side[1] = storage[1] *
                (thermal.node_temperature_k[1] - ambient) + loss_power_w
            right_hand_side[2] = storage[2] *
                (thermal.node_temperature_k[2] - ambient) -
                lower[1] * right_hand_side[1]
            right_hand_side[3] = storage[3] *
                (thermal.node_temperature_k[3] - ambient) -
                lower[2] * right_hand_side[2]
            right_hand_side[4] = storage[4] *
                (thermal.node_temperature_k[4] - ambient) -
                lower[3] * right_hand_side[3]
            rise[4] = right_hand_side[4] / diagonal[4]
            rise[3] = (right_hand_side[3] - upper[3] * rise[4]) / diagonal[3]
            rise[2] = (right_hand_side[2] - upper[2] * rise[3]) / diagonal[2]
            rise[1] = (right_hand_side[1] - upper[1] * rise[2]) / diagonal[1]
            temperature[1] = rise[1] + ambient
            temperature[2] = rise[2] + ambient
            temperature[3] = rise[3] + ambient
            temperature[4] = rise[4] + ambient
        end
        minimum_temperature = thermal.minimum_temperature_k
        maximum_temperature = thermal.maximum_temperature_k
        @inbounds valid_temperature =
            isfinite(temperature[1]) && minimum_temperature <= temperature[1] <= maximum_temperature &&
            isfinite(temperature[2]) && minimum_temperature <= temperature[2] <= maximum_temperature &&
            isfinite(temperature[3]) && minimum_temperature <= temperature[3] <= maximum_temperature &&
            isfinite(temperature[4]) && minimum_temperature <= temperature[4] <= maximum_temperature
        valid_temperature || throw(DomainError(
            copy(temperature),
            "Cauer thermal state left its declared domain",
        ))
        @inbounds stored_energy =
            thermal.capacitance_j_per_k[1] * rise[1] +
            thermal.capacitance_j_per_k[2] * rise[2] +
            thermal.capacitance_j_per_k[3] * rise[3] +
            thermal.capacitance_j_per_k[4] * rise[4]
        @inbounds ambient_heat_flow = rise[4] / thermal.resistance_k_per_w[4]
        return ambient_heat_flow, stored_energy
    end
    @inbounds for stage in 1:stage_count
        right_hand_side[stage] = storage[stage] *
            (thermal.node_temperature_k[stage] - thermal.ambient_temperature_k)
        if stage == 1
            right_hand_side[stage] += loss_power_w
        end
    end
    @inbounds for stage in 2:stage_count
        right_hand_side[stage] -= lower[stage - 1] * right_hand_side[stage - 1]
    end
    rise[stage_count] = right_hand_side[stage_count] / diagonal[stage_count]
    @inbounds for stage in (stage_count - 1):-1:1
        rise[stage] = (
            right_hand_side[stage] - upper[stage] * rise[stage + 1]
        ) / diagonal[stage]
    end
    stored_energy = 0.0
    @inbounds for stage in 1:stage_count
        stage_temperature = rise[stage] + thermal.ambient_temperature_k
        isfinite(stage_temperature) &&
            thermal.minimum_temperature_k <= stage_temperature <=
                thermal.maximum_temperature_k || throw(DomainError(
            stage_temperature,
            "Cauer thermal state left its declared domain",
        ))
        temperature[stage] = stage_temperature
        stored_energy += thermal.capacitance_j_per_k[stage] * rise[stage]
    end
    ambient_heat_flow = rise[end] / thermal.resistance_k_per_w[end]
    return ambient_heat_flow, stored_energy
end

function _accept_cauer_thermal_step!(
    thermal::CauerThermalFidelity,
    loss_power_w::Float64,
    step_s::Float64;
    delivered_energy_j::Float64=step_s * loss_power_w,
    endpoint_loss_power_w::Float64=loss_power_w,
)
    ambient_heat_flow, stored_energy = _cauer_thermal_trial(
        thermal,
        loss_power_w,
        step_s,
    )
    copyto!(thermal.node_temperature_k, thermal.trial_temperature_k)
    thermal.last_loss_power_w = endpoint_loss_power_w
    thermal.last_ambient_heat_flow_w = ambient_heat_flow
    thermal.last_stored_energy_j = stored_energy
    thermal.cumulative_input_energy_j += delivered_energy_j
    thermal.cumulative_ambient_energy_j += step_s * ambient_heat_flow
    return thermal
end

function accept_power_semiconductor_thermal_step!(
    thermal::CauerThermalFidelity,
    loss_power_w::Real,
    step_s::Real,
)
    return _accept_cauer_thermal_step!(
        thermal,
        Float64(loss_power_w),
        Float64(step_s),
    )
end

function _deposit_cauer_event_energy!(
    thermal::CauerThermalFidelity,
    energy_j::Float64,
)
    isfinite(energy_j) && energy_j >= 0.0 || throw(ArgumentError(
        "thermal event energy must be finite and nonnegative",
    ))
    temperature = thermal.node_temperature_k[1] +
        energy_j / thermal.capacitance_j_per_k[1]
    thermal.minimum_temperature_k <= temperature <= thermal.maximum_temperature_k ||
        throw(DomainError(temperature, "event energy leaves the thermal domain"))
    thermal.node_temperature_k[1] = temperature
    thermal.cumulative_input_energy_j += energy_j
    thermal.last_stored_energy_j = power_semiconductor_thermal_stored_energy(thermal)
    return thermal
end

const _EXPONENTIAL_TAIL_SUPERPOSITION_SCHEMA = :aimora_exponential_tail_superposition_v1
const _EXPONENTIAL_TAIL_SUPERPOSITION_SOURCE = "AIMORA exponential turn-off tail superposition"
const _EXPONENTIAL_TAIL_SUPERPOSITION_SHA256 = bytes2hex(sha256(
    "v1: a distinct positive forward-current turn-off adds max(I_forward, 0) to " *
    "I_previous*exp(-(t-t_previous)/tau); no fresh contribution preserves the " *
    "previous decay clock; decay ends at the declared current cutoff.",
))

"""Hash- and rights-bound identity for one supported AIMORA semiconductor equation schema."""
struct DeclaredSemiconductorModelIdentity
    schema::Symbol
    version::VersionNumber
    source_identity::String
    content_sha256::String
    licence::String
    redistribution::Symbol
    provenance::NonlinearParameterProvenance

    function DeclaredSemiconductorModelIdentity(
        schema::Symbol,
        version::VersionNumber,
        source_identity::AbstractString,
        content_sha256::AbstractString,
        licence::AbstractString,
        redistribution::Symbol,
        provenance::NonlinearParameterProvenance,
    )
        schema in (:aimora_generic_semiconductor_v1, _EXPONENTIAL_TAIL_SUPERPOSITION_SCHEMA) || throw(ArgumentError(
            "unsupported declared semiconductor equation schema $schema",
        ))
        version == v"1.0.0" || throw(ArgumentError(
            "unsupported declared semiconductor equation schema version $version for $schema",
        ))
        isempty(strip(source_identity)) && throw(ArgumentError(
            "declared semiconductor source identity must not be empty",
        ))
        occursin(r"^[0-9a-f]{64}$", lowercase(content_sha256)) || throw(ArgumentError(
            "declared semiconductor content hash must be 64 hexadecimal characters",
        ))
        isempty(strip(licence)) && throw(ArgumentError(
            "declared semiconductor licence must not be empty",
        ))
        redistribution in (:public, :private, :prohibited) || throw(ArgumentError(
            "declared semiconductor redistribution must be :public, :private, or :prohibited",
        ))
        if schema === _EXPONENTIAL_TAIL_SUPERPOSITION_SCHEMA
            source_identity == _EXPONENTIAL_TAIL_SUPERPOSITION_SOURCE &&
                lowercase(content_sha256) == _EXPONENTIAL_TAIL_SUPERPOSITION_SHA256 ||
                throw(ArgumentError("exponential tail superposition requires its exact equation identity"))
        end
        _validate_semiconductor_provenance(provenance, "declared-semiconductor-model")
        return new(
            schema,
            version,
            String(source_identity),
            lowercase(String(content_sha256)),
            String(licence),
            redistribution,
            provenance,
        )
    end
end

"""Declare the AIMORA exponential law that adds independent turn-off tail contributions."""
exponential_turn_off_tail_superposition(provenance::NonlinearParameterProvenance) =
    DeclaredSemiconductorModelIdentity(
        _EXPONENTIAL_TAIL_SUPERPOSITION_SCHEMA, v"1.0.0",
        _EXPONENTIAL_TAIL_SUPERPOSITION_SOURCE, _EXPONENTIAL_TAIL_SUPERPOSITION_SHA256,
        "PolyForm-Noncommercial-1.0.0", :public, provenance,
    )

"""
Inclusive terminal-current validity interval in amperes for an extended switch.
Positive current flows from terminal `a` to `b`, including the switch's own
snubber. This checks accepted companion endpoints and does not limit current.
"""
struct SemiconductorTerminalCurrentDomain
    minimum_a::Float64
    maximum_a::Float64

    function SemiconductorTerminalCurrentDomain(minimum_a::Real, maximum_a::Real)
        lower, upper = Float64(minimum_a), Float64(maximum_a)
        isfinite(lower) && isfinite(upper) && lower <= upper ||
            throw(ArgumentError("terminal current bounds must be finite and ordered"))
        return new(lower, upper)
    end
end

"""A declared deterministic coefficient interval in inverse kelvin, stored in binary64."""
struct MOSFETChannelCoefficientInterval
    lower_per_k::Float64
    upper_per_k::Float64
    provenance::ParameterProvenance

    function MOSFETChannelCoefficientInterval(lower_per_k::Real, upper_per_k::Real;
                                               provenance::ParameterProvenance)
        lower, upper = Float64(lower_per_k), Float64(upper_per_k)
        isfinite(upper) && 0.0 <= lower <= upper ||
            throw(ArgumentError("MOSFET coefficient bounds must be finite, nonnegative and ordered"))
        _validate_semiconductor_provenance(provenance, "MOSFET coefficient interval")
        return new(lower, upper, provenance)
    end
end

"""Declared nonnegative temperature coefficient for a closed ohmic MOSFET channel."""
struct MOSFETChannelTemperatureLaw
    alpha_per_k::Float64
    reference_temperature_k::Float64
    minimum_temperature_k::Float64
    maximum_temperature_k::Float64
    provenance::ParameterProvenance
    coefficient_interval::Union{Nothing,MOSFETChannelCoefficientInterval}

    function MOSFETChannelTemperatureLaw(
        alpha_per_k::Real,
        reference_temperature_k::Real,
        temperature_domain_k::Tuple{<:Real,<:Real};
        provenance::ParameterProvenance,
        coefficient_interval::Union{Nothing,MOSFETChannelCoefficientInterval}=nothing,
    )
        alpha, reference = Float64(alpha_per_k), Float64(reference_temperature_k)
        lower, upper = Float64.(temperature_domain_k)
        isfinite(alpha) && alpha >= 0.0 || throw(ArgumentError(
            "MOSFET channel resistance coefficient must be finite and nonnegative",
        ))
        200.0 <= lower <= reference <= upper <= 600.0 && lower < upper ||
            throw(ArgumentError("MOSFET channel temperature law requires an ordered 200–600 K domain containing its reference"))
        factors = (1.0 + alpha * (lower-reference), 1.0 + alpha * (upper-reference))
        all(factor -> isfinite(factor) && factor > 0.0, factors) || throw(ArgumentError(
            "MOSFET channel resistance factor must stay finite and positive throughout its declared domain",
        ))
        _validate_semiconductor_provenance(provenance, "MOSFET channel temperature law")
        if coefficient_interval !== nothing
            coefficient_interval.lower_per_k <= alpha <= coefficient_interval.upper_per_k ||
                throw(ArgumentError("nominal MOSFET coefficient must lie inside its declared interval"))
            for temperature in (lower, upper)
                _mosfet_uncertain_factor(coefficient_interval.upper_per_k, temperature, reference) > 0 ||
                    throw(ArgumentError("MOSFET coefficient interval includes nonpositive resistance"))
            end
        end
        return new(alpha, reference, lower, upper, provenance, coefficient_interval)
    end
end

"""The temperature and effective parameters actually used at the recorded channel side."""
struct MOSFETChannelTemperatureState
    side::Symbol
    temperature_used_k::Union{Nothing,Float64}
    resistance_ohm::Union{Nothing,Float64}
    conductance_s::Union{Nothing,Float64}
end

"""Evaluate the declared law at an assigned temperature, holding that temperature fixed."""
function mosfet_channel_at_temperature(law::MOSFETChannelTemperatureLaw, reference_conductance_s::Real, temperature_k::Real)
    reference = Float64(reference_conductance_s)
    temperature = Float64(temperature_k)
    law.minimum_temperature_k <= temperature <= law.maximum_temperature_k || throw(DomainError(
        temperature, "closed MOSFET channel temperature is outside its declared law domain",
    ))
    factor = 1.0 + law.alpha_per_k * (temperature-law.reference_temperature_k)
    # Preserve the authored conductance directly at the reference point and for zero coefficient.
    resistance = factor / reference
    conductance = reference / factor
    isfinite(resistance) && resistance > 0.0 && isfinite(conductance) && conductance > 0.0 ||
        throw(DomainError(reference, "declared MOSFET channel resistance and conductance must be finite and positive"))
    return (resistance_ohm=resistance, conductance_s=conductance)
end

_mosfet_uncertain_factor(alpha, temperature, reference) =
    1 + Rational{BigInt}(alpha) * (Rational{BigInt}(temperature) - Rational{BigInt}(reference))

function _validate_mosfet_coefficient_response(law, conductance)
    interval = law.coefficient_interval
    interval === nothing && return nothing
    g = Rational{BigInt}(conductance)
    smallest, largest = Rational{BigInt}(nextfloat(0.0)), Rational{BigInt}(floatmax(Float64))
    # The extrema of the bilinear factor on a rectangle are attained at its corners.
    for alpha in (interval.lower_per_k, interval.upper_per_k),
        temperature in (law.minimum_temperature_k, law.maximum_temperature_k)
        factor = _mosfet_uncertain_factor(alpha, temperature, law.reference_temperature_k)
        smallest <= factor / g <= largest && smallest <= g / factor <= largest ||
            throw(ArgumentError("MOSFET coefficient interval exceeds finite positive binary64 response limits"))
    end
    return nothing
end

"""Signed channel-current enclosure at held binary64 voltage and temperature, in SI units."""
struct MOSFETConditionalCurrentEnvelope
    voltage_ab_v::Float64
    temperature_k::Float64
    lower_current_a::Float64
    upper_current_a::Float64
    side::Symbol
    coefficient_interval::MOSFETChannelCoefficientInterval
end

function _outward_mosfet_current(value, upward)
    magnitude = abs(value)
    magnitude <= Rational{BigInt}(floatmax(Float64)) ||
        throw(DomainError(value,"conditional MOSFET current exceeds finite binary64 bounds"))
    # Nonnegative finite binary64 encodings are ordered by their unsigned bits.
    # Find the exact floor without depending on the ambient BigFloat precision.
    low, high = UInt64(0), reinterpret(UInt64, floatmax(Float64))
    while low < high
        middle = low + ((high - low + UInt64(1)) >> 1)
        if Rational{BigInt}(reinterpret(Float64,middle)) <= magnitude
            low = middle
        else
            high = middle - UInt64(1)
        end
    end
    floor = reinterpret(Float64,low)
    round_magnitude_up = upward != (value < 0)
    rounded = round_magnitude_up && Rational{BigInt}(floor) < magnitude ? nextfloat(floor) : floor
    return value < 0 ? -rounded : rounded
end

"""Propagate a declared coefficient interval at held Vab and T. Nothing denotes an undeclared interval."""
function mosfet_conditional_current_envelope(law::MOSFETChannelTemperatureLaw,
                                            reference_conductance_s::Real,
                                            voltage_ab_v::Real, temperature_k::Real)
    return _mosfet_conditional_current_envelope(
        law, Float64(reference_conductance_s), Float64(voltage_ab_v), Float64(temperature_k), :held_coordinates,
    )
end

function _mosfet_conditional_current_envelope(law, g, voltage, temperature, side)
    interval = law.coefficient_interval
    interval === nothing && return nothing
    mosfet_channel_at_temperature(law, g, temperature)
    _validate_mosfet_coefficient_response(law,g)
    isfinite(voltage) || throw(DomainError(voltage,"held MOSFET voltage must be finite"))
    numerator = Rational{BigInt}(voltage) * Rational{BigInt}(g)
    first = numerator / _mosfet_uncertain_factor(interval.lower_per_k, temperature, law.reference_temperature_k)
    second = numerator / _mosfet_uncertain_factor(interval.upper_per_k, temperature, law.reference_temperature_k)
    lower, upper = minmax(first,second)
    return MOSFETConditionalCurrentEnvelope(voltage, temperature,
        _outward_mosfet_current(lower,false), _outward_mosfet_current(upper,true), side, interval)
end

"""Compositional extended fidelity attached to one accepted semiconductor owner."""
mutable struct PowerSemiconductorExtendedFidelity
    recovered_charge::Union{Nothing,RecoveredChargeFidelity}
    junction_charge::Union{Nothing,NonlinearJunctionChargeFidelity}
    turn_off_tail::Union{Nothing,TurnOffTailFidelity}
    switching_energy::Union{Nothing,SwitchingEnergyTable}
    thermal::Union{Nothing,CauerThermalFidelity}
    declared_model::Union{Nothing,DeclaredSemiconductorModelIdentity}
    provenance::NonlinearParameterProvenance
    terminal_current_domain::Union{Nothing,SemiconductorTerminalCurrentDomain}
    channel_temperature_law::Union{Nothing,MOSFETChannelTemperatureLaw}
    last_channel_temperature::Union{Nothing,MOSFETChannelTemperatureState}
    candidate_time_s::Float64
    candidate_step_s::Float64
    candidate_method::Symbol
    candidate_prepared::Bool
    previous_terminal_voltage_v::Float64
    previous_terminal_current_a::Float64
    companion_energy_residual_j::Float64
    accepted_topology_transition_count::Int
    pending_event_current_a::Float64
    pending_event_blocking_voltage_v::Float64
    candidate_recovery_charge_c::Float64
end

function PowerSemiconductorExtendedFidelity(;
    recovered_charge::Union{Nothing,RecoveredChargeFidelity}=nothing,
    junction_charge::Union{Nothing,NonlinearJunctionChargeFidelity}=nothing,
    turn_off_tail::Union{Nothing,TurnOffTailFidelity}=nothing,
    switching_energy::Union{Nothing,SwitchingEnergyTable}=nothing,
    thermal::Union{Nothing,CauerThermalFidelity}=nothing,
    declared_model::Union{Nothing,DeclaredSemiconductorModelIdentity}=nothing,
    terminal_current_domain::Union{Nothing,SemiconductorTerminalCurrentDomain}=nothing,
    channel_temperature_law::Union{Nothing,MOSFETChannelTemperatureLaw}=nothing,
    provenance::NonlinearParameterProvenance=_generic_semiconductor_provenance(
        "component-specific SI units",
        "composition of explicitly selected generic semiconductor fidelity components",
    ),
)
    any(!isnothing, (
        recovered_charge,
        junction_charge,
        turn_off_tail,
        switching_energy,
        thermal,
        declared_model,
    )) || throw(ArgumentError(
        "extended semiconductor fidelity must select at least one component",
    ))
    if channel_temperature_law !== nothing
        thermal !== nothing && length(thermal.capacitance_j_per_k) == 1 || throw(ArgumentError(
            "MOSFET channel temperature feedback requires a one-stage Cauer network",
        ))
        all(isnothing, (recovered_charge, junction_charge, turn_off_tail, switching_energy, declared_model)) ||
            throw(ArgumentError("MOSFET channel temperature feedback does not support additional dynamic or mapped-energy components"))
        channel_temperature_law.minimum_temperature_k <= thermal.minimum_temperature_k &&
            thermal.maximum_temperature_k <= channel_temperature_law.maximum_temperature_k ||
            throw(ArgumentError("Cauer temperature domain must fit the declared MOSFET channel law"))
    end
    if declared_model !== nothing &&
       declared_model.schema === _EXPONENTIAL_TAIL_SUPERPOSITION_SCHEMA
        turn_off_tail !== nothing ||
            throw(ArgumentError("exponential tail superposition requires a turn-off tail"))
    end
    _validate_semiconductor_provenance(provenance, "extended-semiconductor")
    return PowerSemiconductorExtendedFidelity(
        recovered_charge,
        junction_charge,
        turn_off_tail,
        switching_energy,
        thermal,
        declared_model,
        provenance,
        terminal_current_domain,
        channel_temperature_law,
        nothing,
        0.0,
        0.0,
        :unprepared,
        false,
        junction_charge === nothing ? 0.0 : junction_charge.previous_voltage_v,
        0.0,
        0.0,
        0,
        0.0,
        0.0,
        recovered_charge === nothing ? 0.0 : recovered_charge.stored_charge_c,
    )
end

"""Versioned extended physical state that leaves the accepted baseline terminal state unchanged."""
struct PowerSemiconductorExtendedState
    schema_version::Int
    fidelity_components::Tuple{Vararg{Symbol}}
    conduction_direction::Int8
    gate_turn_off_disposition::Symbol
    recovery_active::Bool
    stored_recovery_charge_c::Float64
    recovery_current_a::Float64
    peak_reverse_current_a::Float64
    cumulative_recovered_charge_c::Float64
    recovery_zero_event_count::Int
    last_recovery_zero_time_s::Float64
    junction_capacitance_f::Float64
    junction_charge_c::Float64
    displacement_current_a::Float64
    junction_stored_energy_j::Float64
    companion_energy_residual_j::Float64
    tail_active::Bool
    tail_current_a::Float64
    tail_cutoff_event_count::Int
    last_tail_cutoff_time_s::Float64
    last_event_kind::Symbol
    last_event_energy_j::Float64
    cumulative_turn_on_energy_j::Float64
    cumulative_turn_off_energy_j::Float64
    cumulative_reverse_recovery_energy_j::Float64
    junction_temperature_k::Float64
    thermal_node_temperature_k::Vector{Float64}
    ambient_heat_flow_w::Float64
    thermal_stored_energy_j::Float64
end

const SemiconductorComponentProvenance = NamedTuple{
    (:recovered_charge, :junction_charge, :turn_off_tail, :switching_energy, :thermal,
        :declared_model),
    NTuple{6,Union{Nothing,ParameterProvenance}},
}

"""
Version-2 extended semiconductor result. The physical state retains its version-1 schema.
Provenance records are declarations from the device and each selected component.
"""
struct PowerSemiconductorExtendedResult
    schema_version::Int
    state::PowerSemiconductorExtendedState
    device_provenance::Union{Nothing,ParameterProvenance}
    component_provenance::Union{Nothing,SemiconductorComponentProvenance}
end

"""View an existing version-1 physical result with provenance explicitly unavailable."""
power_semiconductor_extended_result(state::PowerSemiconductorExtendedState) =
    PowerSemiconductorExtendedResult(2, state, nothing, nothing)

"""One committed energy-map lookup in an accepted network interval, in SI units."""
struct PowerSemiconductorEventLookup
    device_index::Int
    event_kind::Symbol
    event_time_s::Float64
    accepted_side::Symbol
    interval_start_s::Float64
    interval_end_s::Float64
    order::Int
    current_magnitude_a::Float64
    blocking_voltage_magnitude_v::Float64
    pre_impulse_temperature_k::Float64
    energy_j::Float64
end

"""Distances in A, V, and K, bound to the committed energy lookup that selected the cell."""
struct PowerSemiconductorEventMargins
    lookup::PowerSemiconductorEventLookup
    current_a::SemiconductorEnergyAxisMargins
    blocking_voltage_v::SemiconductorEnergyAxisMargins
    temperature_k::SemiconductorEnergyAxisMargins
end

"""Signed total terminal current and inclusive bound distances, all in amperes."""
struct SemiconductorTerminalCurrentMargins
    current_a::Float64
    lower_a::Float64
    upper_a::Float64
end

"""Current-step resolution of one installed device component, without a solver admission decision."""
struct PowerSemiconductorTimestepResolution
    device_index::Int
    component::Symbol
    interval_start_s::Float64
    interval_end_s::Float64
    step_s::Float64
    interval_method::Symbol
    publication_start_s::Float64
    publication_end_s::Float64
    law_evaluated::Bool
    participating::Bool
    participation::Symbol
    scale_source::Symbol
    scale_s::Union{Nothing,Float64}
    scale_over_step::Union{Nothing,Float64}
    meets_twenty_points::Union{Nothing,Bool}
end

"""Signed branch powers and accepted companion work for one positive-duration device substep."""
struct PowerSemiconductorComponentWork
    device_index::Int
    interval_start_s::Float64
    interval_end_s::Float64
    step_s::Float64
    method::Symbol
    publication_start_s::Float64
    publication_end_s::Float64
    channel_mode::Symbol
    reverse_charge_removed::Bool
    terminal_voltage_v::Float64
    terminal_current_a::Float64
    channel_current_a::Float64
    active_tail_current_a::Float64
    junction_displacement_current_a::Float64
    owned_snubber_current_a::Float64
    terminal_power_w::Float64
    channel_power_w::Float64
    tail_power_w::Float64
    junction_power_w::Float64
    owned_snubber_power_w::Float64
    prior_channel_tail_power_w::Float64
    prior_junction_power_w::Float64
    prior_owned_snubber_power_w::Float64
    channel_tail_work_j::Float64
    channel_work_j::Union{Nothing,Float64}
    tail_work_j::Union{Nothing,Float64}
    junction_work_j::Float64
    junction_stored_energy_change_j::Float64
    junction_numerical_work_j::Float64
    owned_snubber_work_j::Float64
    owned_snubber_resistor_heat_j::Float64
    owned_snubber_stored_energy_change_j::Float64
    owned_snubber_numerical_work_j::Float64
    terminal_work_j::Float64
    continuous_semiconductor_heat_j::Float64
end
