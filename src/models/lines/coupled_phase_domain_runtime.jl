using ..CoupledLineRuntime
using ..CoupledLineFitting: CoupledLineFitResult, CoupledLineDelayFitResult
using LinearAlgebra: dot
using TOML

import ..Branches:
    backward_euler_companion_supported,
    trace_output_channel_count,
    trace_output_channel_names!,
    trace_output_is_public,
    trace_output_values!

export CoupledFrequencyDependentLine,
       CoupledDelayedFrequencyDependentLine,
       coupled_frequency_dependent_line,
       initialize_coupled_frequency_dependent_line_deenergized!,
       initialize_coupled_frequency_dependent_line_sinusoidal!,
       CoupledFrequencyDependentLineSnapshot,
       coupled_frequency_dependent_line_snapshot,
       restore_coupled_frequency_dependent_line_snapshot!,
       write_coupled_frequency_dependent_line_snapshot,
       read_coupled_frequency_dependent_line_snapshot

mutable struct CoupledFrequencyDependentLine <: EMTElement
    from_nodes::Vector{Int}
    to_nodes::Vector{Int}
    port_nodes::Vector{Int}
    runtime_state::CoupledLineRuntimeState
    voltage_workspace_v::Vector{Float64}
end

backward_euler_companion_supported(::CoupledFrequencyDependentLine) = true

mutable struct CoupledDelayedFrequencyDependentLine <: EMTElement
    from_nodes::Vector{Int}
    to_nodes::Vector{Int}
    port_nodes::Vector{Int}
    runtime_state::CoupledLineDelayRuntimeState
    voltage_workspace_v::Vector{Float64}
end

const CoupledPhaseDomainLine = Union{CoupledFrequencyDependentLine,CoupledDelayedFrequencyDependentLine}

function _checked_coupled_line_runtime_nodes(
    preparation::Union{CoupledLineRuntimePreparation,CoupledLineDelayRuntimePreparation},
    from_nodes,
    to_nodes,
)
    phase_count = length(preparation.phase_order)
    length(from_nodes) == phase_count && length(to_nodes) == phase_count ||
        throw(ArgumentError(
            "coupled frequency-dependent line node counts must match its phases",
        ))
    sending = Int.(from_nodes)
    receiving = Int.(to_nodes)
    all(>=(0), sending) && all(>=(0), receiving) ||
        throw(ArgumentError(
            "coupled frequency-dependent line nodes must be nonnegative",
        ))
    all(index -> sending[index] != 0 || receiving[index] != 0, eachindex(sending)) ||
        throw(ArgumentError(
            "coupled frequency-dependent line cannot ground both ends of one phase",
        ))
    active_nodes = filter(!iszero, vcat(sending, receiving))
    length(unique(active_nodes)) == length(active_nodes) ||
        throw(ArgumentError(
            "coupled frequency-dependent line active terminal nodes must be unique",
        ))
    return sending, receiving, vcat(sending, receiving)
end

function coupled_frequency_dependent_line(
    preparation::Union{CoupledLineRuntimePreparation,CoupledLineDelayRuntimePreparation},
    from_nodes,
    to_nodes,
)
    sending, receiving, ports = _checked_coupled_line_runtime_nodes(
        preparation,
        from_nodes,
        to_nodes,
    )
    state = coupled_line_runtime_state(preparation)
    line_type = preparation isa CoupledLineDelayRuntimePreparation ?
        CoupledDelayedFrequencyDependentLine : CoupledFrequencyDependentLine
    return line_type(
        sending,
        receiving,
        ports,
        state,
        zeros(length(ports)),
    )
end

function coupled_frequency_dependent_line(
    fit::Union{CoupledLineFitResult,CoupledLineDelayFitResult},
    settings::CoupledLineRuntimeSettings,
    from_nodes,
    to_nodes,
)
    return coupled_frequency_dependent_line(
        prepare_coupled_line_runtime(fit, settings),
        from_nodes,
        to_nodes,
    )
end

function initialize_coupled_frequency_dependent_line_deenergized!(
    line::CoupledPhaseDomainLine,
)
    initialize_coupled_line_runtime_deenergized!(line.runtime_state)
    fill!(line.voltage_workspace_v, 0.0)
    return line
end

function initialize_coupled_frequency_dependent_line_sinusoidal!(
    line::CoupledFrequencyDependentLine,
    from_voltage_phasor_v::AbstractVector{<:Complex},
    to_voltage_phasor_v::AbstractVector{<:Complex},
    frequency_hz::Real,
)
    phase_count = length(line.from_nodes)
    length(from_voltage_phasor_v) == phase_count &&
        length(to_voltage_phasor_v) == phase_count ||
        throw(ArgumentError(
            "coupled frequency-dependent line initialization phasors must match phases",
        ))
    initialize_coupled_line_runtime_sinusoidal!(
        line.runtime_state,
        vcat(from_voltage_phasor_v, to_voltage_phasor_v),
        frequency_hz,
    )
    line.voltage_workspace_v .= line.runtime_state.terminal_voltage_v
    return line
end

function initialize_coupled_frequency_dependent_line_sinusoidal!(
    line::CoupledDelayedFrequencyDependentLine,
    from_voltage_phasor_v::AbstractVector{<:Complex},
    to_voltage_phasor_v::AbstractVector{<:Complex},
    frequency_hz::Real,
)
    throw(ArgumentError("explicit coupled delay lines require deenergized initialization"))
end

function _coupled_line_runtime_timestep_matches(
    line::CoupledPhaseDomainLine,
    timestep_s::Float64,
)
    expected = line.runtime_state.preparation.settings.timestep_s
    abs(timestep_s - expected) <=
        64.0 * eps(Float64) * max(abs(timestep_s), abs(expected), 1.0) ||
        throw(ArgumentError(
            "coupled frequency-dependent line timestep changed after preparation",
        ))
    return nothing
end

function _stamp_coupled_line_runtime_step!(admittance, rhs, line, step)
    state = line.runtime_state
    history = step.history_to_terminal_current *
        (step.history_state_output * state.rational_state +
            step.history_incident_output * state.previous_incident_wave)
    for column in eachindex(line.port_nodes), row in eachindex(line.port_nodes)
        stamp_admittance_entry!(admittance, line.port_nodes[row], 0,
            line.port_nodes[column], 0, step.companion_admittance_s[row, column])
    end
    for port in eachindex(line.port_nodes)
        stamp_history_current!(rhs, line.port_nodes[port], 0, history[port])
    end
    return nothing
end

function _update_coupled_line_runtime_step!(line, voltage, step)
    @inbounds for port in eachindex(line.port_nodes)
        node = line.port_nodes[port]
        line.voltage_workspace_v[port] = node == 0 ? 0.0 : voltage[node]
    end
    accept_coupled_line_runtime_step!(line.runtime_state, line.voltage_workspace_v, step)
    return nothing
end

function stamp!(
    admittance::AbstractMatrix{Float64},
    right_hand_side::AbstractVector{Float64},
    line::CoupledFrequencyDependentLine,
    _time_s::Float64,
    timestep_s::Float64;
    allow_event_substep::Bool=false,
)
    allow_event_substep || _coupled_line_runtime_timestep_matches(line, timestep_s)
    nominal = line.runtime_state.preparation.settings.timestep_s
    isfinite(timestep_s) && timestep_s > 0.0 ||
        throw(ArgumentError("coupled line timestep must be finite and positive"))
    if allow_event_substep && abs(timestep_s - nominal) > 64.0 * eps(Float64) * max(abs(timestep_s), nominal)
        step = coupled_line_runtime_step(line.runtime_state.preparation, timestep_s)
        return _stamp_coupled_line_runtime_step!(admittance, right_hand_side, line, step)
    end
    preparation = line.runtime_state.preparation
    CoupledLineRuntime._check_runtime_content(preparation)
    for column in eachindex(line.port_nodes), row in eachindex(line.port_nodes)
        stamp_admittance_entry!(
            admittance,
            line.port_nodes[row],
            0,
            line.port_nodes[column],
            0,
            preparation.companion_admittance_s[row, column],
        )
    end
    for port in eachindex(line.port_nodes)
        stamp_history_current!(
            right_hand_side,
            line.port_nodes[port],
            0,
            line.runtime_state.history_current_a[port],
        )
    end
    return nothing
end

function stamp!(
    admittance::AbstractMatrix{Float64},
    rhs::AbstractVector{Float64},
    line::CoupledFrequencyDependentLine,
    time_s::Float64,
    timestep_s::Float64,
    ::Val{Branches.TrapezoidalCompanion},
)
    return stamp!(admittance, rhs, line, time_s, timestep_s; allow_event_substep=true)
end

function stamp!(
    admittance::AbstractMatrix{Float64},
    right_hand_side::AbstractVector{Float64},
    line::CoupledDelayedFrequencyDependentLine,
    _time_s::Float64,
    timestep_s::Float64,
)
    _coupled_line_runtime_timestep_matches(line, timestep_s)
    preparation = line.runtime_state.preparation
    for column in eachindex(line.port_nodes), row in eachindex(line.port_nodes)
        stamp_admittance_entry!(
            admittance,
            line.port_nodes[row],
            0,
            line.port_nodes[column],
            0,
            preparation.companion_admittance_s[row, column],
        )
    end
    for port in eachindex(line.port_nodes)
        stamp_history_current!(
            right_hand_side,
            line.port_nodes[port],
            0,
            line.runtime_state.history_current_a[port],
        )
    end
    return nothing
end

function stamp!(
    admittance,
    rhs,
    line::CoupledFrequencyDependentLine,
    _time_s::Float64,
    timestep_s::Float64,
    ::Val{Branches.BackwardEulerCompanion},
)
    nominal = line.runtime_state.preparation.settings.timestep_s
    duration = abs(timestep_s - nominal) <= 64.0 * eps(Float64) *
        max(abs(timestep_s), nominal) ? nominal : timestep_s
    step = coupled_line_runtime_step(
        line.runtime_state.preparation,
        duration;
        backward_euler=true,
    )
    return _stamp_coupled_line_runtime_step!(admittance, rhs, line, step)
end

function update!(
    line::CoupledFrequencyDependentLine,
    voltage::AbstractVector{Float64},
    timestep_s::Float64;
    allow_event_substep::Bool=false,
)
    allow_event_substep || _coupled_line_runtime_timestep_matches(line, timestep_s)
    nominal = line.runtime_state.preparation.settings.timestep_s
    isfinite(timestep_s) && timestep_s > 0.0 ||
        throw(ArgumentError("coupled line timestep must be finite and positive"))
    if allow_event_substep && abs(timestep_s - nominal) > 64.0 * eps(Float64) * max(abs(timestep_s), nominal)
        step = coupled_line_runtime_step(line.runtime_state.preparation, timestep_s)
        return _update_coupled_line_runtime_step!(line, voltage, step)
    end
    @inbounds for port in eachindex(line.port_nodes)
        node = line.port_nodes[port]
        line.voltage_workspace_v[port] = node == 0 ? 0.0 : voltage[node]
    end
    accept_coupled_line_runtime_step!(line.runtime_state, line.voltage_workspace_v)
    return nothing
end

function update!(
    line::CoupledFrequencyDependentLine,
    voltage::AbstractVector{Float64},
    timestep_s::Float64,
    ::Val{Branches.TrapezoidalCompanion},
)
    return update!(line, voltage, timestep_s; allow_event_substep=true)
end

function update!(
    line::CoupledFrequencyDependentLine,
    voltage,
    timestep_s::Float64,
    ::Val{Branches.BackwardEulerCompanion},
)
    nominal = line.runtime_state.preparation.settings.timestep_s
    duration = abs(timestep_s - nominal) <= 64.0 * eps(Float64) *
        max(abs(timestep_s), nominal) ? nominal : timestep_s
    step = coupled_line_runtime_step(
        line.runtime_state.preparation,
        duration;
        backward_euler=true,
    )
    return _update_coupled_line_runtime_step!(line, voltage, step)
end

function update!(
    line::CoupledDelayedFrequencyDependentLine,
    voltage::AbstractVector{Float64},
    timestep_s::Float64,
)
    _coupled_line_runtime_timestep_matches(line, timestep_s)
    samples = [node == 0 ? 0.0 : voltage[node] for node in line.port_nodes]
    accept_coupled_line_runtime_step!(line.runtime_state, samples)
    line.voltage_workspace_v .= samples
    return nothing
end

line_terminal_voltages(line::CoupledPhaseDomainLine) = (
    from=copy(@view(line.runtime_state.terminal_voltage_v[1:length(line.from_nodes)])),
    to=copy(@view(line.runtime_state.terminal_voltage_v[(length(line.from_nodes) + 1):end])),
)

line_terminal_currents(line::CoupledPhaseDomainLine) = (
    from=copy(@view(line.runtime_state.terminal_current_a[1:length(line.from_nodes)])),
    to=copy(@view(line.runtime_state.terminal_current_a[(length(line.from_nodes) + 1):end])),
)

line_history_currents(line::CoupledPhaseDomainLine) = (
    from=copy(@view(line.runtime_state.history_current_a[1:length(line.from_nodes)])),
    to=copy(@view(line.runtime_state.history_current_a[(length(line.from_nodes) + 1):end])),
)

struct CoupledFrequencyDependentLineSnapshot
    schema_version::Int
    from_nodes::Vector{Int}
    to_nodes::Vector{Int}
    runtime_snapshot::CoupledLineRuntimeSnapshot
end

struct CoupledDelayedFrequencyDependentLineSnapshot
    schema_version::Int
    from_nodes::Vector{Int}
    to_nodes::Vector{Int}
    runtime_snapshot::CoupledLineRuntime.CoupledLineDelayRuntimeSnapshot
end

const CoupledPhaseDomainLineSnapshot = Union{
    CoupledFrequencyDependentLineSnapshot,CoupledDelayedFrequencyDependentLineSnapshot,
}

function coupled_frequency_dependent_line_snapshot(
    line::CoupledPhaseDomainLine,
)
    snapshot_type = line isa CoupledDelayedFrequencyDependentLine ?
        CoupledDelayedFrequencyDependentLineSnapshot : CoupledFrequencyDependentLineSnapshot
    return snapshot_type(
        1,
        copy(line.from_nodes),
        copy(line.to_nodes),
        coupled_line_runtime_snapshot(line.runtime_state),
    )
end

function restore_coupled_frequency_dependent_line_snapshot!(
    line::CoupledPhaseDomainLine,
    snapshot::CoupledPhaseDomainLineSnapshot,
)
    snapshot.schema_version == 1 || throw(ArgumentError(
        "coupled frequency-dependent line snapshot schema is unsupported",
    ))
    snapshot.from_nodes == line.from_nodes && snapshot.to_nodes == line.to_nodes ||
        throw(ArgumentError(
            "coupled frequency-dependent line snapshot terminal nodes are stale",
        ))
    (line isa CoupledDelayedFrequencyDependentLine) ==
        (snapshot isa CoupledDelayedFrequencyDependentLineSnapshot) ||
        throw(ArgumentError("coupled frequency-dependent line snapshot realization changed"))
    restore_coupled_line_runtime_snapshot!(line.runtime_state, snapshot.runtime_snapshot)
    line.voltage_workspace_v .= line.runtime_state.terminal_voltage_v
    return line
end

function write_coupled_frequency_dependent_line_snapshot(
    path::AbstractString,
    snapshot::CoupledPhaseDomainLineSnapshot,
)
    output_path = abspath(path)
    data = Dict{String,Any}(
        "schema" => "aimora.coupled_frequency_dependent_line_snapshot.v1",
        "schema_version" => snapshot.schema_version,
        "from_nodes" => snapshot.from_nodes,
        "to_nodes" => snapshot.to_nodes,
        "runtime" => CoupledLineRuntime._coupled_line_runtime_snapshot_dictionary(
            snapshot.runtime_snapshot,
        ),
    )
    mkpath(dirname(output_path))
    mktemp(dirname(output_path)) do temporary_path, io
        TOML.print(io, data; sorted=true)
        close(io)
        mv(temporary_path, output_path; force=true)
    end
    return output_path
end

function read_coupled_frequency_dependent_line_snapshot(path::AbstractString)
    isfile(path) || throw(ArgumentError(
        "coupled frequency-dependent line snapshot file does not exist",
    ))
    data = try
        TOML.parsefile(path)
    catch
        throw(ArgumentError(
            "coupled frequency-dependent line snapshot is not valid TOML",
        ))
    end
    get(data, "schema", "") ==
        "aimora.coupled_frequency_dependent_line_snapshot.v1" ||
        throw(ArgumentError(
            "coupled frequency-dependent line snapshot schema is unsupported",
        ))
    try
        runtime = data["runtime"]
        delayed = get(runtime,"schema","") in ("aimora.coupled_delay_line_snapshot.v1","aimora.coupled_delay_line_snapshot.v2")
        snapshot_type = delayed ? CoupledDelayedFrequencyDependentLineSnapshot :
            CoupledFrequencyDependentLineSnapshot
        state = delayed ? CoupledLineRuntime._coupled_delay_snapshot_from_dictionary(runtime) :
            CoupledLineRuntime._coupled_line_runtime_snapshot_from_dictionary(runtime)
        return snapshot_type(
            Int(data["schema_version"]),
            Int.(data["from_nodes"]),
            Int.(data["to_nodes"]),
            state,
        )
    catch error
        error isa ArgumentError && rethrow()
        throw(ArgumentError(
            "coupled frequency-dependent line snapshot is malformed",
        ))
    end
end

trace_output_channel_count(line::CoupledPhaseDomainLine) =
    8 * length(line.from_nodes) + 3

trace_output_is_public(::CoupledPhaseDomainLine) = true

function trace_output_channel_names!(
    names::Vector{Symbol},
    element_name::Symbol,
    line::CoupledPhaseDomainLine,
)
    phase_count = length(line.from_nodes)
    for phase in 1:phase_count
        append!(names, (
            Symbol(element_name, :_from_current_, phase, :_a),
            Symbol(element_name, :_to_current_, phase, :_a),
            Symbol(element_name, :_from_history_, phase, :_a),
            Symbol(element_name, :_to_history_, phase, :_a),
            Symbol(element_name, :_from_incident_wave_, phase),
            Symbol(element_name, :_to_incident_wave_, phase),
            Symbol(element_name, :_from_outgoing_wave_, phase),
            Symbol(element_name, :_to_outgoing_wave_, phase),
        ))
    end
    append!(names, (
        Symbol(element_name, :_terminal_power_w),
        Symbol(element_name, :_cumulative_supplied_energy_j),
        Symbol(element_name, :_maximum_kcl_residual_a),
    ))
    return names
end

function _coupled_line_trace_values(state::CoupledLineRuntimeState)
    return state.incident_wave,state.outgoing_wave,state.terminal_power_w,
        state.cumulative_supplied_energy_j
end

function _coupled_line_trace_values(state::CoupledLineDelayRuntimeState)
    reference = sqrt.(state.preparation.model.reference_impedance_ohm)
    voltage = state.terminal_voltage_v ./ reference
    current = state.terminal_current_a .* reference
    return (voltage+current)/2,(voltage-current)/2,
        dot(state.terminal_voltage_v,state.terminal_current_a),state.terminal_work_j
end

function trace_output_values!(
    output::AbstractMatrix{Float64},
    first_channel::Int,
    sample::Int,
    line::CoupledPhaseDomainLine,
    _voltage::AbstractVector{Float64},
)
    state = line.runtime_state
    incoming,outgoing,power,energy = _coupled_line_trace_values(state)
    phase_count = length(line.from_nodes)
    channel = first_channel
    for phase in 1:phase_count
        receiving = phase_count + phase
        output[channel, sample] = state.terminal_current_a[phase]
        output[channel + 1, sample] = state.terminal_current_a[receiving]
        output[channel + 2, sample] = state.history_current_a[phase]
        output[channel + 3, sample] = state.history_current_a[receiving]
        output[channel + 4, sample] = incoming[phase]
        output[channel + 5, sample] = incoming[receiving]
        output[channel + 6, sample] = outgoing[phase]
        output[channel + 7, sample] = outgoing[receiving]
        channel += 8
    end
    output[channel, sample] = power
    output[channel + 1, sample] = energy
    output[channel + 2, sample] = state.maximum_kcl_residual_a
    return channel + 3
end
