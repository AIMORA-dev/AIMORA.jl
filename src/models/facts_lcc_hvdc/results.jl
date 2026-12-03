export FACTSLCCEventRecord,
       FACTSLCCSystemState,
       FACTSLCCInitializationStateRecord,
       FACTSLCCInitializationReport,
       FACTSLCCSystemResult,
       SwitchingDetailedShuntCompensatorTrace,
       SwitchingDetailedSeriesCompensatorTrace,
       SwitchingDetailedQuadraturePhaseShifterTrace,
       SwitchingDetailedSTATCOMTrace,
       SwitchingDetailedSSSCTrace,
       SwitchingDetailedSharedDCVSCFACTSTrace,
       SwitchingDetailedLCCHVDCTrace,
       facts_lcc_system_result,
       facts_lcc_three_phase_harmonic_metrics,
       facts_lcc_dc_ripple_metrics

_facts_lcc_metric_key(prefix::Symbol, suffix) =
    Symbol(String(prefix), "_", String(suffix))

function _facts_lcc_periodic_window(time_s, frequency_hz)
    time = Float64.(time_s)
    frequency = Float64(frequency_hz)
    all(isfinite, time) && isfinite(frequency) && frequency > 0.0 ||
        throw(ArgumentError(
            "FACTS/LCC harmonic-window time and frequency must be finite with positive frequency",
        ))
    length(time) >= 2 || return nothing
    all(>(0.0), diff(time)) || throw(ArgumentError(
        "FACTS/LCC harmonic-window samples must be strictly increasing",
    ))
    step = time[2] - time[1]
    step_tolerance = 256eps(Float64) * max(abs(time[end]), step, 1.0)
    maximum(abs, diff(time) .- step; init=0.0) <= step_tolerance ||
        throw(ArgumentError(
            "FACTS/LCC harmonic-window samples must use one fixed step",
        ))
    samples_per_cycle_real = inv(frequency * step)
    samples_per_cycle = round(Int, samples_per_cycle_real)
    samples_per_cycle >= 8 || return nothing
    isapprox(
        samples_per_cycle_real,
        samples_per_cycle;
        atol=1.0e-9,
        rtol=1.0e-9,
    ) || return nothing
    length(time) >= samples_per_cycle || return nothing
    first_sample = length(time) - samples_per_cycle + 1
    return (
        indices=first_sample:length(time),
        step_s=step,
        sample_count=samples_per_cycle,
        duration_s=samples_per_cycle * step,
    )
end

function _facts_lcc_harmonic_window_metrics(prefix, time_s, frequency_hz)
    window = _facts_lcc_periodic_window(time_s, frequency_hz)
    metrics = Dict{Symbol,Float64}(
        _facts_lcc_metric_key(prefix, :harmonic_window_complete) =>
            (window === nothing ? 0.0 : 1.0),
        _facts_lcc_metric_key(prefix, :harmonic_window_available_samples) =>
            Float64(length(time_s)),
    )
    window === nothing && return metrics, nothing
    metrics[_facts_lcc_metric_key(prefix, :harmonic_window_samples)] =
        Float64(window.sample_count)
    metrics[_facts_lcc_metric_key(prefix, :harmonic_window_duration_s)] =
        window.duration_s
    return metrics, window
end

"""Compute coherent one-cycle fundamental, harmonic, THD, and sequence metrics.

The input is an ordered three-phase SI signal with samples in columns. A result
shorter than one coherent fundamental cycle reports an incomplete numeric window
status and does not invent spectral values.
"""
function facts_lcc_three_phase_harmonic_metrics(
    time_s,
    phase_values::AbstractMatrix{<:Real},
    frequency_hz::Real;
    prefix::Symbol,
    maximum_harmonic_order::Integer=25,
)
    size(phase_values, 1) == 3 || throw(DimensionMismatch(
        "FACTS/LCC three-phase harmonic input requires three ordered rows",
    ))
    size(phase_values, 2) == length(time_s) || throw(DimensionMismatch(
        "FACTS/LCC three-phase harmonic signal and time sample counts disagree",
    ))
    isempty(String(prefix)) && throw(ArgumentError(
        "FACTS/LCC harmonic metric prefix must not be empty",
    ))
    order_limit = Int(maximum_harmonic_order)
    order_limit >= 2 || throw(ArgumentError(
        "FACTS/LCC harmonic order limit must include at least the second harmonic",
    ))
    all(isfinite, phase_values) || throw(ArgumentError(
        "FACTS/LCC three-phase harmonic samples must be finite",
    ))
    metrics, window = _facts_lcc_harmonic_window_metrics(
        prefix,
        time_s,
        frequency_hz,
    )
    window === nothing && return metrics
    window.sample_count > 2order_limit || throw(ArgumentError(
        "FACTS/LCC harmonic window does not resolve the requested harmonic order",
    ))
    indices = window.indices
    times = Float64.(time_s[indices])
    values = Float64.(phase_values[:, indices])
    sample_count = window.sample_count
    frequency = Float64(frequency_hz)
    phase_labels = (:phase_a, :phase_b, :phase_c)
    phasors = zeros(ComplexF64, 3, order_limit)
    rms = zeros(Float64, 3, order_limit)
    for order in 1:order_limit
        kernel = exp.(-2im * pi * order * frequency .* times)
        for phase in 1:3
            phasors[phase, order] =
                2.0 / sample_count * sum(values[phase, :] .* kernel)
            rms[phase, order] = abs(phasors[phase, order]) / sqrt(2.0)
        end
    end
    thd = zeros(Float64, 3)
    for phase in 1:3
        signal = @view values[phase, :]
        mean_value = sum(signal) / sample_count
        total_ac_rms = sqrt(sum(abs2, signal .- mean_value) / sample_count)
        distortion_rms = sqrt(max(total_ac_rms^2 - rms[phase, 1]^2, 0.0))
        thd[phase] = distortion_rms / max(rms[phase, 1], eps(Float64))
        label = phase_labels[phase]
        metrics[_facts_lcc_metric_key(prefix, Symbol(label, :_fundamental_rms))] =
            rms[phase, 1]
        metrics[_facts_lcc_metric_key(prefix, Symbol(label, :_thd_ratio))] =
            thd[phase]
        metrics[_facts_lcc_metric_key(prefix, Symbol(label, :_total_ac_rms))] =
            total_ac_rms
    end
    rotation = cis(2pi / 3)
    positive_sequence = (
        phasors[1, 1] + rotation * phasors[2, 1] +
        rotation^2 * phasors[3, 1]
    ) / 3
    negative_sequence = (
        phasors[1, 1] + rotation^2 * phasors[2, 1] +
        rotation * phasors[3, 1]
    ) / 3
    zero_sequence = sum(phasors[:, 1]) / 3
    positive_scale = max(abs(positive_sequence), eps(Float64))
    metrics[_facts_lcc_metric_key(prefix, :fundamental_rms_max)] = maximum(rms[:, 1])
    metrics[_facts_lcc_metric_key(prefix, :thd_ratio_max)] = maximum(thd)
    metrics[_facts_lcc_metric_key(prefix, :positive_sequence_rms)] =
        abs(positive_sequence) / sqrt(2.0)
    metrics[_facts_lcc_metric_key(prefix, :negative_sequence_rms)] =
        abs(negative_sequence) / sqrt(2.0)
    metrics[_facts_lcc_metric_key(prefix, :zero_sequence_rms)] =
        abs(zero_sequence) / sqrt(2.0)
    metrics[_facts_lcc_metric_key(prefix, :negative_sequence_unbalance_ratio)] =
        abs(negative_sequence) / positive_scale
    metrics[_facts_lcc_metric_key(prefix, :zero_sequence_unbalance_ratio)] =
        abs(zero_sequence) / positive_scale
    for order in 2:order_limit
        metrics[_facts_lcc_metric_key(
            prefix,
            Symbol("harmonic_$(order)_rms_max"),
        )] = maximum(rms[:, order])
    end
    return metrics
end

"""Compute coherent one-cycle DC mean, ripple, and spectral ripple metrics."""
function facts_lcc_dc_ripple_metrics(
    time_s,
    values::AbstractVector{<:Real},
    frequency_hz::Real;
    prefix::Symbol,
    maximum_harmonic_order::Integer=25,
)
    length(values) == length(time_s) || throw(DimensionMismatch(
        "FACTS/LCC DC ripple signal and time sample counts disagree",
    ))
    isempty(String(prefix)) && throw(ArgumentError(
        "FACTS/LCC ripple metric prefix must not be empty",
    ))
    order_limit = Int(maximum_harmonic_order)
    order_limit >= 1 || throw(ArgumentError(
        "FACTS/LCC ripple order limit must be positive",
    ))
    all(isfinite, values) || throw(ArgumentError(
        "FACTS/LCC DC ripple samples must be finite",
    ))
    metrics, window = _facts_lcc_harmonic_window_metrics(
        prefix,
        time_s,
        frequency_hz,
    )
    window === nothing && return metrics
    window.sample_count > 2order_limit || throw(ArgumentError(
        "FACTS/LCC ripple window does not resolve the requested harmonic order",
    ))
    indices = window.indices
    times = Float64.(time_s[indices])
    signal = Float64.(values[indices])
    sample_count = window.sample_count
    frequency = Float64(frequency_hz)
    mean_value = sum(signal) / sample_count
    ripple_rms = sqrt(sum(abs2, signal .- mean_value) / sample_count)
    metrics[_facts_lcc_metric_key(prefix, :mean)] = mean_value
    metrics[_facts_lcc_metric_key(prefix, :rms)] =
        sqrt(sum(abs2, signal) / sample_count)
    metrics[_facts_lcc_metric_key(prefix, :ripple_rms)] = ripple_rms
    metrics[_facts_lcc_metric_key(prefix, :ripple_peak_to_peak)] =
        maximum(signal) - minimum(signal)
    metrics[_facts_lcc_metric_key(prefix, :ripple_factor)] =
        ripple_rms / max(abs(mean_value), eps(Float64))
    for order in 1:order_limit
        kernel = exp.(-2im * pi * order * frequency .* times)
        phasor = 2.0 / sample_count * sum(signal .* kernel)
        metrics[_facts_lcc_metric_key(
            prefix,
            Symbol("ripple_harmonic_$(order)_rms"),
        )] = abs(phasor) / sqrt(2.0)
    end
    return metrics
end

struct FACTSLCCEventRecord
    time_s::Float64
    kind::Symbol
    owner::Symbol
    accepted::Bool
    message::String

    function FACTSLCCEventRecord(
        time_s::Real,
        kind::Symbol,
        owner::Symbol,
        accepted::Bool;
        message::AbstractString="",
    )
        time = Float64(time_s)
        isfinite(time) && time >= 0.0 || throw(ArgumentError(
            "FACTS/LCC event-record time must be finite and nonnegative",
        ))
        isempty(String(kind)) && throw(ArgumentError(
            "FACTS/LCC event-record kind must not be empty",
        ))
        isempty(String(owner)) && throw(ArgumentError(
            "FACTS/LCC event-record owner must not be empty",
        ))
        return new(time, kind, owner, accepted, String(message))
    end
end

struct FACTSLCCSystemState
    time_s::Float64
    terminal_voltage_v::Vector{Float64}
    terminal_current_a::Vector{Float64}
    requested_valve_state::BitVector
    applied_valve_state::BitVector
    conducting_valve_state::BitVector
    capacitor_charge_c::Vector{Float64}
    inductor_flux_wb::Vector{Float64}
    thermal_energy_j::Vector{Float64}
    control_state::Vector{Float64}
    firing_angle_rad::Vector{Float64}
    overlap_angle_rad::Vector{Float64}
    extinction_angle_rad::Vector{Float64}
    stored_energy_j::Float64
    dissipated_energy_j::Float64
    accepted_step_count::Int
    event_count::Int
    deterministic_signature_sha256::String
end

"""One complete state owner included in a periodic FACTS/LCC initialization solve."""
struct FACTSLCCInitializationStateRecord
    owner::Symbol
    state_family::Symbol
    instance_count::Int
    initialization_basis::Symbol

    function FACTSLCCInitializationStateRecord(
        owner::Symbol,
        state_family::Symbol,
        instance_count::Integer,
        initialization_basis::Symbol,
    )
        count = Int(instance_count)
        count > 0 || throw(ArgumentError(
            "a FACTS/LCC initialization state record requires a positive instance count",
        ))
        return new(owner, state_family, count, initialization_basis)
    end
end

"""Accepted energized periodic-state evidence with no private factor objects."""
struct FACTSLCCInitializationReport
    schema::Symbol
    status::Symbol
    mode::Symbol
    period_s::Float64
    iteration_count::Int
    state_dimension::Int
    maximum_absolute_periodic_residual::Float64
    maximum_scaled_periodic_residual::Float64
    first_step_maximum_scaled_discontinuity::Float64
    maximum_initialization_kcl_residual_a::Float64
    state_inventory::Vector{FACTSLCCInitializationStateRecord}
    deterministic_state_signature_sha256::String
    warnings::Vector{String}
end

struct FACTSLCCSystemResult
    schema::Symbol
    specification_signature_sha256::String
    family::FACTSLCCSystemFamily
    pulse_count::Int
    pole_mode::Union{Nothing,LCCPoleMode}
    accepted::Bool
    status::Symbol
    initialization::Union{Nothing,FACTSLCCInitializationReport}
    state::FACTSLCCSystemState
    events::Vector{FACTSLCCEventRecord}
    maximum_kcl_residual_a::Float64
    relative_charge_residual::Float64
    relative_flux_residual::Float64
    relative_energy_residual::Float64
    harmonic_metrics::Dict{Symbol,Float64}
    warnings::Vector{String}
end

function facts_lcc_system_result(
    specification::FACTSLCCSystemSpecification,
    state::FACTSLCCSystemState;
    accepted::Bool,
    status::Symbol,
    initialization::Union{Nothing,FACTSLCCInitializationReport}=nothing,
    events=FACTSLCCEventRecord[],
    maximum_kcl_residual_a::Real,
    relative_charge_residual::Real,
    relative_flux_residual::Real,
    relative_energy_residual::Real,
    harmonic_metrics=Dict{Symbol,Float64}(),
    warnings=String[],
)
    facts_lcc_system_is_ready(facts_lcc_system_readiness(specification)) ||
        throw(ArgumentError(
            "a FACTS/LCC result cannot be built for a specification that is not ready",
        ))
    residuals = Float64.((
        maximum_kcl_residual_a,
        relative_charge_residual,
        relative_flux_residual,
        relative_energy_residual,
    ))
    all(isfinite, residuals) && all(>=(0.0), residuals) || throw(ArgumentError(
        "FACTS/LCC residual metrics must be finite and nonnegative",
    ))
    metrics = Dict{Symbol,Float64}(harmonic_metrics)
    all(isfinite, values(metrics)) || throw(ArgumentError(
        "FACTS/LCC harmonic and ripple metrics must be finite",
    ))
    selection = specification.selection
    return FACTSLCCSystemResult(
        :aimora_facts_lcc_system_result_v1,
        specification.signature_sha256,
        selection.family,
        selection.pulse_count,
        selection.pole_mode,
        accepted,
        status,
        initialization,
        state,
        collect(events),
        residuals...,
        metrics,
        String.(warnings),
    )
end

struct SwitchingDetailedShuntCompensatorTrace
    time_s::Vector{Float64}
    bus_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    tcr_current_a::Matrix{Float64}
    tsc_current_a::Matrix{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    reactive_power_var::Vector{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    junction_temperature_k::Matrix{Float64}
    result::FACTSLCCSystemResult
end

struct SwitchingDetailedSeriesCompensatorTrace
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    line_current_a::Matrix{Float64}
    capacitor_current_a::Matrix{Float64}
    reactor_current_a::Matrix{Float64}
    capacitor_voltage_v::Matrix{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    series_active_power_w::Vector{Float64}
    series_reactive_power_var::Vector{Float64}
    stored_energy_j::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    result::FACTSLCCSystemResult
end

struct SwitchingDetailedQuadraturePhaseShifterTrace
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Matrix{Float64}
    inserted_voltage_v::Matrix{Float64}
    excitation_tap_voltage_v::Matrix{Float64}
    injection_control_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    line_current_a::Matrix{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    tap_polarity::Matrix{Int8}
    line_active_power_w::Vector{Float64}
    line_reactive_power_var::Vector{Float64}
    stored_energy_j::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    result::FACTSLCCSystemResult
end

struct SwitchingDetailedSTATCOMTrace
    time_s::Vector{Float64}
    bus_voltage_v::Matrix{Float64}
    converter_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    converter_current_a::Matrix{Float64}
    dc_link_voltage_v::Vector{Float64}
    dc_source_current_a::Vector{Float64}
    dc_link_current_a::Vector{Float64}
    dc_link_energy_j::Vector{Float64}
    requested_gate_state::BitMatrix
    applied_gate_state::BitMatrix
    controlled_conducting_state::BitMatrix
    diode_conducting_state::BitMatrix
    active_power_w::Vector{Float64}
    reactive_power_var::Vector{Float64}
    controller_angle_rad::Vector{Float64}
    controller_frequency_hz::Vector{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    result::FACTSLCCSystemResult
end

struct SwitchingDetailedSSSCTrace
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Matrix{Float64}
    injected_voltage_v::Matrix{Float64}
    converter_voltage_v::Matrix{Float64}
    source_current_a::Matrix{Float64}
    line_current_a::Matrix{Float64}
    converter_current_a::Matrix{Float64}
    dc_link_voltage_v::Vector{Float64}
    dc_source_current_a::Vector{Float64}
    dc_link_current_a::Vector{Float64}
    dc_link_energy_j::Vector{Float64}
    requested_gate_state::BitMatrix
    applied_gate_state::BitMatrix
    controlled_conducting_state::BitMatrix
    diode_conducting_state::BitMatrix
    line_active_power_w::Vector{Float64}
    line_reactive_power_var::Vector{Float64}
    series_active_power_w::Vector{Float64}
    series_reactive_power_var::Vector{Float64}
    controller_angle_rad::Vector{Float64}
    controller_frequency_hz::Vector{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    result::FACTSLCCSystemResult
end

struct SwitchingDetailedSharedDCVSCFACTSTrace
    time_s::Vector{Float64}
    sending_voltage_v::Matrix{Float64}
    receiving_voltage_v::Array{Float64,3}
    injected_voltage_v::Array{Float64,3}
    converter_voltage_v::Array{Float64,3}
    source_current_a::Matrix{Float64}
    line_current_a::Array{Float64,3}
    converter_current_a::Array{Float64,3}
    dc_link_voltage_v::Vector{Float64}
    dc_source_current_a::Vector{Float64}
    dc_link_current_a::Vector{Float64}
    dc_link_energy_j::Vector{Float64}
    requested_gate_state::BitArray{3}
    applied_gate_state::BitArray{3}
    controlled_conducting_state::BitArray{3}
    diode_conducting_state::BitArray{3}
    line_active_power_w::Matrix{Float64}
    line_reactive_power_var::Matrix{Float64}
    converter_active_power_w::Matrix{Float64}
    converter_reactive_power_var::Matrix{Float64}
    controller_angle_rad::Matrix{Float64}
    controller_frequency_hz::Matrix{Float64}
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    result::FACTSLCCSystemResult
end

struct SwitchingDetailedLCCHVDCTrace
    time_s::Vector{Float64}
    rectifier_ac_voltage_v::Matrix{Float64}
    inverter_ac_voltage_v::Matrix{Float64}
    rectifier_ac_current_a::Matrix{Float64}
    inverter_ac_current_a::Matrix{Float64}
    rectifier_pole_voltage_v::Matrix{Float64}
    inverter_pole_voltage_v::Matrix{Float64}
    pole_current_a::Matrix{Float64}
    metallic_return_current_a::Vector{Float64}
    requested_firing_state::BitMatrix
    applied_firing_state::BitMatrix
    conducting_state::BitMatrix
    rectifier_firing_angle_rad::Matrix{Float64}
    inverter_firing_angle_rad::Matrix{Float64}
    rectifier_overlap_angle_rad::Matrix{Float64}
    inverter_overlap_angle_rad::Matrix{Float64}
    inverter_extinction_angle_rad::Matrix{Float64}
    vdcol_current_order_a::Matrix{Float64}
    commutation_failure::BitMatrix
    stored_energy_j::Vector{Float64}
    semiconductor_loss_w::Vector{Float64}
    kcl_residual_a::Vector{Float64}
    energy_residual_w::Vector{Float64}
    junction_temperature_k::Matrix{Float64}
    result::FACTSLCCSystemResult
end
