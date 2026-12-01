using LinearAlgebra: dot

"""Fixed-card JMARTI −4 current-wave companion with the historical RHS clock.

This owner is restricted to real poles, constant real phase transforms, and a
fixed timestep shorter than each travel time. The previous-voltage term in
the next Norton history uses the prior accepted voltage, as in OVER16.
"""
struct HistoricalMartiLine <: EMTElement
    line::SemlyenFrequencyDependentLine
    modal_admittance_s::Vector{Float64}
    delayed_from_current::Vector{Float64}
    delayed_to_current::Vector{Float64}
end

function historical_marti_line(from_nodes, to_nodes, modes, current_transform, timestep)
    all(isreal, current_transform) ||
        throw(ArgumentError("historical JMARTI requires a constant real transform"))
    line = semlyen_frequency_dependent_line(
        from_nodes, to_nodes, modes, inv(transpose(current_transform)), current_transform, timestep,
    )
    admittance = [
        state.parameters.characteristic_admittance_s +
        sum(coefficient -> real(coefficient.current_gain), state.admittance_coefficients; init=0.0)
        for state in line.modes
    ]
    all(y -> isfinite(y) && y > 0.0, admittance) ||
        throw(ArgumentError("historical JMARTI companion admittance must be positive"))
    T = line.runtime_current_modal_to_phase
    line.phase_admittance .= T * Diagonal(admittance) * transpose(T)
    return HistoricalMartiLine(line, admittance, zeros(length(admittance)), zeros(length(admittance)))
end

function historical_marti_mode_parameters(yc::PoleResidueTransfer, h::PoleResidueTransfer, delay, frequency)
    delay > 0 && frequency > 0 && yc.direct_term > 0 && h.direct_term == 0 ||
        throw(ArgumentError("invalid historical JMARTI characteristic admittance, delay or frequency"))
    s = 2pi * frequency * im
    y = pole_residue_transfer_value(yc, s)
    propagation = pole_residue_transfer_value(h, s)
    real(y) > 0 && 0 < abs(propagation) <= 1 + 64eps(Float64) ||
        throw(ArgumentError("historical JMARTI phasor operands fail passive limits"))
    length_factor = -log(propagation) + s * delay
    terms(response) = [SemlyenRationalTerm(pole, residue / pole)
                       for (pole, residue) in zip(response.poles, response.residues)]
    return SemlyenModeParameters(
        yc.direct_term, delay, length_factor / y, length_factor * y, frequency, terms(h), terms(yc),
    )
end

function stamp!(matrix::AbstractMatrix{Float64}, rhs::AbstractVector{Float64},
                model::HistoricalMartiLine, time_s::Float64, timestep_s::Float64)
    stamp!(matrix, rhs, model.line, time_s, timestep_s)
end

function _marti_delayed_current(state, history)
    near, far, _ = _semlyen_propagation_inputs(state, history)
    return (1.0 - state.delay_fraction) * near + state.delay_fraction * far
end

function _marti_advance_filter!(history, coefficients, current, previous)
    for (index, coefficient) in enumerate(coefficients)
        history[index] = coefficient.decay * history[index] +
                         coefficient.current_gain * current +
                         coefficient.delayed_gain * previous
    end
    return nothing
end

function _marti_next_local_history(history, coefficients, previous_voltage)
    return sum(eachindex(history); init=0.0) do index
        coefficient = coefficients[index]
        real(coefficient.decay * history[index] + coefficient.delayed_gain * previous_voltage)
    end
end

function update!(model::HistoricalMartiLine, voltage::AbstractVector{Float64}, timestep_s::Float64)
    line = model.line
    timestep_s == line.timestep_s || throw(ArgumentError("historical JMARTI timestep cannot change"))
    line.terminal_voltage_from .= view(voltage, line.from_nodes)
    line.terminal_voltage_to .= view(voltage, line.to_nodes)
    for (mode, state) in enumerate(line.modes)
        from_v = dot(view(line.phase_to_modal_voltage, mode, :), line.terminal_voltage_from)
        to_v = dot(view(line.phase_to_modal_voltage, mode, :), line.terminal_voltage_to)
        old_from_v = line.modal_voltage_from[mode]
        old_to_v = line.modal_voltage_to[mode]
        line.modal_current_from[mode] = model.modal_admittance_s[mode] * from_v + state.history_current_from
        line.modal_current_to[mode] = model.modal_admittance_s[mode] * to_v + state.history_current_to
        local_coefficients = state.admittance_coefficients
        _marti_advance_filter!(state.admittance_from_state, local_coefficients, from_v, old_from_v)
        _marti_advance_filter!(state.admittance_to_state, local_coefficients, to_v, old_to_v)
        y = state.parameters.characteristic_admittance_s
        source_from = y * from_v + _semlyen_state_sum(state.parameters.admittance_terms, state.admittance_from_state)
        source_to = y * to_v + _semlyen_state_sum(state.parameters.admittance_terms, state.admittance_to_state)
        state.outgoing_from_history[state.write_index] =
            2.0 * source_from - _semlyen_state_sum(state.parameters.propagation_terms, state.propagation_from_state)
        state.outgoing_to_history[state.write_index] =
            2.0 * source_to - _semlyen_state_sum(state.parameters.propagation_terms, state.propagation_to_state)
        delayed_from = _marti_delayed_current(state, state.outgoing_to_history)
        delayed_to = _marti_delayed_current(state, state.outgoing_from_history)
        propagation_coefficients = state.propagation_coefficients
        _marti_advance_filter!(state.propagation_from_state, propagation_coefficients,
                               delayed_from, model.delayed_from_current[mode])
        _marti_advance_filter!(state.propagation_to_state, propagation_coefficients,
                               delayed_to, model.delayed_to_current[mode])
        model.delayed_from_current[mode] = delayed_from
        model.delayed_to_current[mode] = delayed_to
        # Both history terms use the old voltage before the accepted voltage is
        # written below. The local pole state already includes the current sample.
        state.history_current_from =
            _marti_next_local_history(state.admittance_from_state, local_coefficients, old_from_v) -
            _semlyen_state_sum(state.parameters.propagation_terms, state.propagation_from_state)
        state.history_current_to =
            _marti_next_local_history(state.admittance_to_state, local_coefficients, old_to_v) -
            _semlyen_state_sum(state.parameters.propagation_terms, state.propagation_to_state)
        line.modal_history_current_from[mode] = state.history_current_from
        line.modal_history_current_to[mode] = state.history_current_to
        line.modal_voltage_from[mode] = from_v
        line.modal_voltage_to[mode] = to_v
        state.write_index = mod1(state.write_index + 1, length(state.outgoing_from_history))
    end
    T = line.runtime_current_modal_to_phase
    mul!(line.terminal_current_from, T, line.modal_current_from)
    mul!(line.terminal_current_to, T, line.modal_current_to)
    mul!(line.history_current_from, T, line.modal_history_current_from)
    mul!(line.history_current_to, T, line.modal_history_current_to)
    line.update_count += 1
    return nothing
end

function initialize_historical_marti_steady_state!(model::HistoricalMartiLine, from, to, frequency)
    line = model.line
    T = line.phase_to_modal_voltage
    modal_from, modal_to = T * from, T * to
    w = 2pi * frequency
    s = im * w
    previous_phase = cis(-w * line.timestep_s)
    for (index, state) in enumerate(line.modes)
        parameters = state.parameters
        y = parameters.characteristic_admittance_s + _rational_terms_value(parameters.admittance_terms, s)
        delay = cis(-w * parameters.travel_time_s)
        h = delay * _rational_terms_value(parameters.propagation_terms, s)
        from_v, to_v = modal_from[index], modal_to[index]
        outgoing_from = 2y * (from_v - h * to_v) / (1 - h^2)
        outgoing_to = 2y * (to_v - h * from_v) / (1 - h^2)
        line.modal_voltage_from[index] = real(from_v * previous_phase)
        line.modal_voltage_to[index] = real(to_v * previous_phase)
        for (pole_index, term) in enumerate(parameters.admittance_terms)
            gain = term.residue * term.pole / (term.pole + s)
            state.admittance_from_state[pole_index] = real(from_v * previous_phase * gain)
            state.admittance_to_state[pole_index] = real(to_v * previous_phase * gain)
        end
        for (pole_index, term) in enumerate(parameters.propagation_terms)
            gain = term.residue * term.pole / (term.pole + s) * delay
            state.propagation_from_state[pole_index] = real(outgoing_to * gain)
            state.propagation_to_state[pole_index] = real(outgoing_from * gain)
        end
        for lag in 1:(length(state.outgoing_from_history) - 1)
            phase = cis(-lag * w * line.timestep_s)
            slot = mod1(state.write_index - lag, length(state.outgoing_from_history))
            state.outgoing_from_history[slot] = real(outgoing_from * phase)
            state.outgoing_to_history[slot] = real(outgoing_to * phase)
        end
        model.delayed_from_current[index] = real(outgoing_to * delay)
        model.delayed_to_current[index] = real(outgoing_from * delay)
        g = model.modal_admittance_s[index]
        state.history_current_from = real((y-g) * from_v - h * outgoing_to)
        state.history_current_to = real((y-g) * to_v - h * outgoing_from)
    end
    voltage = zeros(max(maximum(line.from_nodes), maximum(line.to_nodes)))
    voltage[line.from_nodes] .= real.(from)
    voltage[line.to_nodes] .= real.(to)
    update!(model, voltage, line.timestep_s)
    return model
end

trace_output_channel_count(model::HistoricalMartiLine) = trace_output_channel_count(model.line)
trace_output_channel_names!(names::Vector{Symbol}, name::Symbol, model::HistoricalMartiLine) =
    trace_output_channel_names!(names, name, model.line)
trace_output_values!(output::AbstractMatrix{Float64}, channel::Int, sample::Int,
                     model::HistoricalMartiLine, voltage::AbstractVector{Float64}) =
    trace_output_values!(output, channel, sample, model.line, voltage)
trace_output_is_public(::HistoricalMartiLine) = true
