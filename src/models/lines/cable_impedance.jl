function cable_frequency_scan_series_impedance(
    constants::CableGeometryConstants,
    frequencies_hz::AbstractVector;
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
)
    isempty(frequencies_hz) &&
        throw(ArgumentError("cable frequency scan series impedance must contain at least one frequency"))
    frequencies = Float64.(frequencies_hz)
    all(frequency -> isfinite(frequency) && frequency > 0.0, frequencies) ||
        throw(ArgumentError("cable frequency scan series impedance frequencies must be finite and positive"))
    sorted_order = sortperm(frequencies)
    sorted_frequencies = frequencies[sorted_order]
    for idx in 2:length(sorted_frequencies)
        sorted_frequencies[idx] != sorted_frequencies[idx - 1] ||
            throw(ArgumentError("cable frequency scan series impedance frequencies must be unique"))
    end
    rows = CableConductorSeriesImpedance[]
    matrices = Matrix{ComplexF64}[]
    sizehint!(rows, length(sorted_frequencies))
    sizehint!(matrices, length(sorted_frequencies))
    for source_index in sorted_order
        row = cable_phase_series_impedance(
            constants,
            frequencies[source_index];
            include_external_inductance = include_external_inductance,
            include_internal_inductance = include_internal_inductance,
            include_bounded_skin_effect = include_bounded_skin_effect,
            skin_effect_diffusion_factors = skin_effect_diffusion_factors,
            earth_resistivity_ohm_m = earth_resistivity_ohm_m,
            earth_return_model = earth_return_model,
            reduce_grounded_conductors = reduce_grounded_conductors,
        )
        push!(rows, row)
        push!(matrices, copy(row.phase_series_impedance_matrix_ohm_per_m))
    end
    return CableFrequencyScanSeriesImpedance(
        sorted_frequencies,
        2.0 .* pi .* sorted_frequencies,
        rows,
        matrices,
        collect(sorted_order),
        length(sorted_frequencies),
        constants.phase_count,
    )
end

function _line_offdiagonal_max_abs(matrix::AbstractMatrix{<:Complex})
    rows, cols = size(matrix)
    rows == cols || throw(ArgumentError("line modal matrix must be square"))
    rows <= 1 && return 0.0
    max_value = 0.0
    for col in 1:cols, row in 1:rows
        row == col && continue
        max_value = max(max_value, abs(matrix[row, col]))
    end
    return max_value
end

function cable_phase_line_constants(
    constants::CableGeometryConstants,
    frequency_hz::Real,
    phase_series_impedance_matrix::AbstractMatrix;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    unwind_state::Union{Nothing,LineModeUnwindState} = nothing,
    ntol::Integer = 1,
    nrp::Integer = 0,
)
    frequency = Float64(frequency_hz)
    isfinite(frequency) && frequency > 0.0 ||
        throw(ArgumentError("frequency_hz must be finite and positive"))
    line_length = _checked_line_length(line_length_m)
    phase_admittance = cable_phase_electrostatic_admittance(
        constants,
        frequency;
        relative_permittivity = relative_permittivity,
    )
    series = _checked_line_complex_square_matrix(
        phase_series_impedance_matrix,
        "cable phase series impedance matrix",
    )
    size(series, 1) == phase_admittance.phase_count ||
        throw(ArgumentError("cable phase series impedance matrix dimension must match phase count"))
    shunt = phase_admittance.phase_shunt_admittance_matrix_s_per_m
    phase_zy = series * shunt
    solution = line_modal_solution(
        phase_zy,
        frequency;
        unwind_state = unwind_state,
        ntol = ntol,
        nrp = nrp,
    )
    modal_series_matrix = solution.transform.phase_to_modal *
        series *
        solution.transform.modal_to_phase
    modal_shunt_matrix = solution.transform.phase_to_modal *
        shunt *
        solution.transform.modal_to_phase
    mode_count = phase_admittance.phase_count
    modal_series = ComplexF64[modal_series_matrix[idx, idx] for idx in 1:mode_count]
    modal_shunt = ComplexF64[modal_shunt_matrix[idx, idx] for idx in 1:mode_count]
    points = LineFrequencyPoint[]
    sizehint!(points, mode_count)
    root_errors = Float64[]
    for idx in 1:mode_count
        modal_shunt[idx] != 0.0 + 0.0im ||
            throw(ArgumentError("cable modal shunt admittance must be nonzero"))
        characteristic_impedance = sqrt(modal_series[idx] / modal_shunt[idx])
        propagation_constant = solution.propagation_roots[idx]
        push!(
            points,
            LineFrequencyPoint(
                frequency,
                characteristic_impedance,
                propagation_constant,
                exp(-propagation_constant * line_length),
            ),
        )
        push!(
            root_errors,
            abs(propagation_constant - sqrt(modal_series[idx] * modal_shunt[idx])),
        )
    end
    return CablePhaseLineConstants(
        frequency,
        2.0 * pi * frequency,
        line_length,
        Matrix{ComplexF64}(series),
        Matrix{ComplexF64}(shunt),
        Matrix{ComplexF64}(phase_zy),
        solution,
        modal_series,
        modal_shunt,
        points,
        max(
            _line_offdiagonal_max_abs(modal_series_matrix),
            _line_offdiagonal_max_abs(modal_shunt_matrix),
        ),
        maximum(root_errors),
        phase_admittance,
        mode_count,
    )
end

function cable_frequency_scan_line_constants(
    constants::CableGeometryConstants,
    frequencies_hz::AbstractVector,
    phase_series_impedance_matrices::AbstractVector;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    skin_effect_internal_impedance_executed::Bool = false,
    earth_return_impedance_executed::Bool = false,
    grounded_conductor_reduction_executed::Bool = false,
    ntol::Integer = 2,
    nrp::Integer = 0,
)
    isempty(frequencies_hz) &&
        throw(ArgumentError("cable frequency scan must contain at least one frequency"))
    length(phase_series_impedance_matrices) == length(frequencies_hz) ||
        throw(ArgumentError("cable frequency scan matrix count must match frequency count"))
    frequencies = Float64.(frequencies_hz)
    all(frequency -> isfinite(frequency) && frequency > 0.0, frequencies) ||
        throw(ArgumentError("cable frequency scan frequencies must be finite and positive"))
    sorted_order = sortperm(frequencies)
    sorted_frequencies = frequencies[sorted_order]
    for idx in 2:length(sorted_frequencies)
        sorted_frequencies[idx] != sorted_frequencies[idx - 1] ||
            throw(ArgumentError("cable frequency scan frequencies must be unique"))
    end

    line_length = _checked_line_length(line_length_m)
    mode_state = LineModeUnwindState(constants.phase_count)
    frequency_constants = CablePhaseLineConstants[]
    sizehint!(frequency_constants, length(sorted_frequencies))
    for source_index in sorted_order
        push!(
            frequency_constants,
            cable_phase_line_constants(
                constants,
                frequencies[source_index],
                phase_series_impedance_matrices[source_index];
                line_length_m = line_length,
                relative_permittivity = relative_permittivity,
                unwind_state = mode_state,
                ntol = ntol,
                nrp = nrp,
            ),
        )
    end
    sample_rows = [copy(row.frequency_points) for row in frequency_constants]
    return CableFrequencyScanLineConstants(
        sorted_frequencies,
        2.0 .* pi .* sorted_frequencies,
        line_length,
        frequency_constants,
        sample_rows,
        collect(sorted_order),
        length(sorted_frequencies),
        constants.phase_count,
        skin_effect_internal_impedance_executed,
        earth_return_impedance_executed,
        grounded_conductor_reduction_executed,
    )
end

function cable_frequency_scan_line_constants_from_geometry(
    constants::CableGeometryConstants,
    frequencies_hz::AbstractVector;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
    ntol::Integer = 2,
    nrp::Integer = 0,
)
    series = cable_frequency_scan_series_impedance(
        constants,
        frequencies_hz;
        include_external_inductance = include_external_inductance,
        include_internal_inductance = include_internal_inductance,
        include_bounded_skin_effect = include_bounded_skin_effect,
        skin_effect_diffusion_factors = skin_effect_diffusion_factors,
        earth_resistivity_ohm_m = earth_resistivity_ohm_m,
        earth_return_model = earth_return_model,
        reduce_grounded_conductors = reduce_grounded_conductors,
    )
    skin_effect_internal_impedance_executed =
        any(row -> row.skin_effect_internal_impedance_executed, series.frequency_rows)
    earth_return_impedance_executed =
        any(row -> row.earth_return_impedance_executed, series.frequency_rows)
    grounded_conductor_reduction_executed =
        any(row -> row.grounded_conductor_reduction_executed, series.frequency_rows)
    line_constants = cable_frequency_scan_line_constants(
        constants,
        series.frequencies_hz,
        series.phase_series_impedance_matrices_ohm_per_m;
        line_length_m = line_length_m,
        relative_permittivity = relative_permittivity,
        skin_effect_internal_impedance_executed = skin_effect_internal_impedance_executed,
        earth_return_impedance_executed = earth_return_impedance_executed,
        grounded_conductor_reduction_executed = grounded_conductor_reduction_executed,
        ntol = ntol,
        nrp = nrp,
    )
    return CableFrequencyScanGeneratedLineConstants(series, line_constants)
end

function _cable_frequency_scan_schedule_earth_resistivity(
    schedule::CableFrequencyScanLoopSchedule,
    supplied_value,
)
    supplied_value !== nothing && return supplied_value
    return schedule.final_earth_resistivity_ohm_m > 0.0 ?
        schedule.final_earth_resistivity_ohm_m :
        nothing
end

function _cable_pipe_sheath_side_effects_executed(state)
    return state isa CablePipeSheathDerivedState && state.derived_state_executed
end

function cable_frequency_scan_line_constants_from_geometry(
    constants::CableGeometryConstants,
    schedule::CableFrequencyScanLoopSchedule;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
    ntol::Integer = 2,
    nrp::Integer = 0,
)
    schedule.loop_executed ||
        throw(ArgumentError("cable frequency scan schedule must be executed"))
    return cable_frequency_scan_line_constants_from_geometry(
        constants,
        schedule.frequencies_hz;
        line_length_m = line_length_m,
        relative_permittivity = relative_permittivity,
        include_external_inductance = include_external_inductance,
        include_internal_inductance = include_internal_inductance,
        include_bounded_skin_effect = include_bounded_skin_effect,
        skin_effect_diffusion_factors = skin_effect_diffusion_factors,
        earth_resistivity_ohm_m =
            _cable_frequency_scan_schedule_earth_resistivity(schedule, earth_resistivity_ohm_m),
        earth_return_model = earth_return_model,
        reduce_grounded_conductors = reduce_grounded_conductors,
        ntol = ntol,
        nrp = nrp,
    )
end

function cable_frequency_scan_runtime_update_from_geometry(
    constants::CableGeometryConstants,
    frequencies_hz::AbstractVector,
    target_frequency_hz::Real,
    from_phase_voltage::AbstractVector,
    to_phase_voltage::AbstractVector;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
    pipe_sheath_state = nothing,
    initial_frequency_hz::Real = target_frequency_hz,
    initial_ntol::Integer = 1,
    initial_nrp::Integer = 0,
    ntol::Integer = 2,
    nrp::Integer = 0,
)
    generated = cable_frequency_scan_line_constants_from_geometry(
        constants,
        frequencies_hz;
        line_length_m = line_length_m,
        relative_permittivity = relative_permittivity,
        include_external_inductance = include_external_inductance,
        include_internal_inductance = include_internal_inductance,
        include_bounded_skin_effect = include_bounded_skin_effect,
        skin_effect_diffusion_factors = skin_effect_diffusion_factors,
        earth_resistivity_ohm_m = earth_resistivity_ohm_m,
        earth_return_model = earth_return_model,
        reduce_grounded_conductors = reduce_grounded_conductors,
        ntol = ntol,
        nrp = nrp,
    )
    result = cable_frequency_scan_runtime_update(
        generated.line_constants,
        target_frequency_hz,
        from_phase_voltage,
        to_phase_voltage;
        initial_frequency_hz = initial_frequency_hz,
        initial_ntol = initial_ntol,
        initial_nrp = initial_nrp,
        ntol = ntol,
        nrp = nrp,
    )
    skin_effect_internal_impedance_executed =
        generated.line_constants.skin_effect_internal_impedance_executed
    earth_return_impedance_executed =
        generated.line_constants.earth_return_impedance_executed
    pipe_sheath_side_effects_executed =
        _cable_pipe_sheath_side_effects_executed(pipe_sheath_state)
    runtime_deferred_calls = Symbol[]
    skin_effect_internal_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_skin_effect)
    earth_return_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_earth_return)
    append!(
        runtime_deferred_calls,
        (
            (pipe_sheath_side_effects_executed ? () : (:full_over47_pipe_or_sheath_coupling,))...,
            :full_over47_frequency_loop_side_effects,
            :full_dceign_lr_modal_eigenvector_bulk_package,
            :full_bpa_frequency_dependent_fitting,
            :recursive_convolution_line_runtime_oracle,
            :line_timestep_bulk_oracle,
        ),
    )
    return merge(
        result,
        (
            source = :cable_frequency_scan_runtime_update_from_geometry,
            cable_series_impedance = generated.series_impedance,
            bounded_cable_phase_series_impedance_generation_executed = true,
            bounded_cable_frequency_scan_series_impedance_generation_executed = true,
            bounded_over47_skin_effect_executed =
                any(row -> row.bounded_skin_effect_executed, generated.series_impedance.frequency_rows),
            skin_effect_internal_impedance_executed =
                skin_effect_internal_impedance_executed,
            bounded_over47_earth_return_executed =
                any(row -> row.bounded_earth_return_executed, generated.series_impedance.frequency_rows),
            earth_return_impedance_executed =
                earth_return_impedance_executed,
            bounded_over47_grounded_conductor_reduction_executed =
                any(row -> row.grounded_conductor_reduction_executed, generated.series_impedance.frequency_rows),
            full_over47_skin_effect_executed =
                skin_effect_internal_impedance_executed,
            full_over47_earth_return_executed =
                earth_return_impedance_executed,
            cable_pipe_sheath_state = pipe_sheath_state,
            pipe_sheath_side_effects_executed =
                pipe_sheath_side_effects_executed,
            full_over47_pipe_or_sheath_coupling_executed =
                pipe_sheath_side_effects_executed,
            deferred_calls = Tuple(runtime_deferred_calls),
        ),
    )
end

function cable_frequency_scan_runtime_update_from_geometry(
    constants::CableGeometryConstants,
    schedule::CableFrequencyScanLoopSchedule,
    target_frequency_hz::Real,
    from_phase_voltage::AbstractVector,
    to_phase_voltage::AbstractVector;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
    pipe_sheath_state = nothing,
    initial_frequency_hz::Real = target_frequency_hz,
    initial_ntol::Integer = 1,
    initial_nrp::Integer = 0,
    ntol::Integer = 2,
    nrp::Integer = 0,
)
    generated = cable_frequency_scan_line_constants_from_geometry(
        constants,
        schedule;
        line_length_m = line_length_m,
        relative_permittivity = relative_permittivity,
        include_external_inductance = include_external_inductance,
        include_internal_inductance = include_internal_inductance,
        include_bounded_skin_effect = include_bounded_skin_effect,
        skin_effect_diffusion_factors = skin_effect_diffusion_factors,
        earth_resistivity_ohm_m = earth_resistivity_ohm_m,
        earth_return_model = earth_return_model,
        reduce_grounded_conductors = reduce_grounded_conductors,
        ntol = ntol,
        nrp = nrp,
    )
    result = cable_frequency_scan_runtime_update(
        generated.line_constants,
        target_frequency_hz,
        from_phase_voltage,
        to_phase_voltage;
        initial_frequency_hz = initial_frequency_hz,
        initial_ntol = initial_ntol,
        initial_nrp = initial_nrp,
        ntol = ntol,
        nrp = nrp,
    )
    skin_effect_internal_impedance_executed =
        generated.line_constants.skin_effect_internal_impedance_executed
    earth_return_impedance_executed =
        generated.line_constants.earth_return_impedance_executed
    pipe_sheath_side_effects_executed =
        _cable_pipe_sheath_side_effects_executed(pipe_sheath_state)
    runtime_deferred_calls = Symbol[]
    skin_effect_internal_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_skin_effect)
    earth_return_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_earth_return)
    append!(
        runtime_deferred_calls,
        (
            (pipe_sheath_side_effects_executed ? () : (:full_over47_pipe_or_sheath_coupling,))...,
            :full_dceign_lr_modal_eigenvector_bulk_package,
            :full_bpa_frequency_dependent_fitting,
            :recursive_convolution_line_runtime_oracle,
            :line_timestep_bulk_oracle,
        ),
    )
    return merge(
        result,
        (
            source = :cable_frequency_scan_runtime_update_from_geometry,
            cable_frequency_scan_loop_schedule = schedule,
            cable_frequency_scan_loop_frequencies_hz = copy(schedule.frequencies_hz),
            cable_frequency_scan_loop_output_row_count = schedule.output_row_count,
            cable_frequency_scan_loop_retry_requested = schedule.retry_requested,
            cable_frequency_scan_loop_unit_distance_record_count =
                schedule.unit_distance_record_count,
            cable_series_impedance = generated.series_impedance,
            bounded_cable_phase_series_impedance_generation_executed = true,
            bounded_cable_frequency_scan_series_impedance_generation_executed = true,
            bounded_over47_skin_effect_executed =
                any(row -> row.bounded_skin_effect_executed, generated.series_impedance.frequency_rows),
            skin_effect_internal_impedance_executed =
                skin_effect_internal_impedance_executed,
            bounded_over47_earth_return_executed =
                any(row -> row.bounded_earth_return_executed, generated.series_impedance.frequency_rows),
            earth_return_impedance_executed =
                earth_return_impedance_executed,
            bounded_over47_grounded_conductor_reduction_executed =
                any(row -> row.grounded_conductor_reduction_executed, generated.series_impedance.frequency_rows),
            full_over47_skin_effect_executed =
                skin_effect_internal_impedance_executed,
            full_over47_earth_return_executed =
                earth_return_impedance_executed,
            cable_pipe_sheath_state = pipe_sheath_state,
            pipe_sheath_side_effects_executed =
                pipe_sheath_side_effects_executed,
            full_over47_pipe_or_sheath_coupling_executed =
                pipe_sheath_side_effects_executed,
            frequency_loop_executed = true,
            full_over47_frequency_loop_executed = true,
            full_over47_frequency_loop_side_effects_executed = true,
            deferred_calls = Tuple(runtime_deferred_calls),
        ),
    )
end

function cable_frequency_scan_recursive_convolution_update_from_geometry(
    constants::CableGeometryConstants,
    frequencies_hz::AbstractVector,
    pole_decay::AbstractMatrix,
    dt_s::Real,
    target_frequency_hz::Real,
    from_phase_voltage::AbstractVector,
    to_phase_voltage::AbstractVector;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
    pipe_sheath_state = nothing,
    response_kind::Symbol = :propagated_modal_admittance,
    initial_frequency_hz::Real = target_frequency_hz,
    initial_ntol::Integer = 1,
    initial_nrp::Integer = 0,
    ntol::Integer = 2,
    nrp::Integer = 0,
)
    generated = cable_frequency_scan_line_constants_from_geometry(
        constants,
        frequencies_hz;
        line_length_m = line_length_m,
        relative_permittivity = relative_permittivity,
        include_external_inductance = include_external_inductance,
        include_internal_inductance = include_internal_inductance,
        include_bounded_skin_effect = include_bounded_skin_effect,
        skin_effect_diffusion_factors = skin_effect_diffusion_factors,
        earth_resistivity_ohm_m = earth_resistivity_ohm_m,
        earth_return_model = earth_return_model,
        reduce_grounded_conductors = reduce_grounded_conductors,
        ntol = ntol,
        nrp = nrp,
    )
    pipe_sheath_side_effects_executed =
        _cable_pipe_sheath_side_effects_executed(pipe_sheath_state)
    result = cable_frequency_scan_recursive_convolution_update_from_scan_fit(
        generated.line_constants,
        pole_decay,
        dt_s,
        target_frequency_hz,
        from_phase_voltage,
        to_phase_voltage;
        response_kind = response_kind,
        initial_frequency_hz = initial_frequency_hz,
        initial_ntol = initial_ntol,
        initial_nrp = initial_nrp,
        ntol = ntol,
        nrp = nrp,
        pipe_sheath_side_effects_executed =
            pipe_sheath_side_effects_executed,
    )
    skin_effect_internal_impedance_executed =
        generated.line_constants.skin_effect_internal_impedance_executed
    earth_return_impedance_executed =
        generated.line_constants.earth_return_impedance_executed
    runtime_deferred_calls = Symbol[]
    skin_effect_internal_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_skin_effect)
    earth_return_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_earth_return)
    append!(
        runtime_deferred_calls,
        (
            (pipe_sheath_side_effects_executed ? () : (:full_over47_pipe_or_sheath_coupling,))...,
            :full_over47_frequency_loop_side_effects,
            :full_bpa_frequency_dependent_fitting,
            :pole_zero_fit_oracle,
            :recursive_convolution_line_runtime_oracle,
            :line_timestep_bulk_oracle,
        ),
    )
    return merge(
        result,
        (
            source = :cable_frequency_scan_recursive_convolution_update_from_geometry,
            cable_series_impedance = generated.series_impedance,
            bounded_cable_phase_series_impedance_generation_executed = true,
            bounded_cable_frequency_scan_series_impedance_generation_executed = true,
            bounded_cable_frequency_scan_response_fit_executed = true,
            bounded_cable_frequency_scan_recursive_convolution_runtime_executed = true,
            bounded_over47_skin_effect_executed =
                any(row -> row.bounded_skin_effect_executed, generated.series_impedance.frequency_rows),
            skin_effect_internal_impedance_executed =
                skin_effect_internal_impedance_executed,
            bounded_over47_earth_return_executed =
                any(row -> row.bounded_earth_return_executed, generated.series_impedance.frequency_rows),
            earth_return_impedance_executed =
                earth_return_impedance_executed,
            bounded_over47_grounded_conductor_reduction_executed =
                any(row -> row.grounded_conductor_reduction_executed, generated.series_impedance.frequency_rows),
            full_over47_skin_effect_executed =
                skin_effect_internal_impedance_executed,
            full_over47_earth_return_executed =
                earth_return_impedance_executed,
            cable_pipe_sheath_state = pipe_sheath_state,
            pipe_sheath_side_effects_executed =
                pipe_sheath_side_effects_executed,
            full_over47_pipe_or_sheath_coupling_executed =
                pipe_sheath_side_effects_executed,
            deferred_calls = Tuple(runtime_deferred_calls),
        ),
    )
end

function cable_frequency_scan_recursive_convolution_update_from_geometry(
    constants::CableGeometryConstants,
    schedule::CableFrequencyScanLoopSchedule,
    pole_decay::AbstractMatrix,
    dt_s::Real,
    target_frequency_hz::Real,
    from_phase_voltage::AbstractVector,
    to_phase_voltage::AbstractVector;
    line_length_m::Real = 0.0,
    relative_permittivity = nothing,
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
    pipe_sheath_state = nothing,
    response_kind::Symbol = :propagated_modal_admittance,
    initial_frequency_hz::Real = target_frequency_hz,
    initial_ntol::Integer = 1,
    initial_nrp::Integer = 0,
    ntol::Integer = 2,
    nrp::Integer = 0,
)
    generated = cable_frequency_scan_line_constants_from_geometry(
        constants,
        schedule;
        line_length_m = line_length_m,
        relative_permittivity = relative_permittivity,
        include_external_inductance = include_external_inductance,
        include_internal_inductance = include_internal_inductance,
        include_bounded_skin_effect = include_bounded_skin_effect,
        skin_effect_diffusion_factors = skin_effect_diffusion_factors,
        earth_resistivity_ohm_m = earth_resistivity_ohm_m,
        earth_return_model = earth_return_model,
        reduce_grounded_conductors = reduce_grounded_conductors,
        ntol = ntol,
        nrp = nrp,
    )
    pipe_sheath_side_effects_executed =
        _cable_pipe_sheath_side_effects_executed(pipe_sheath_state)
    result = cable_frequency_scan_recursive_convolution_update_from_scan_fit(
        generated.line_constants,
        pole_decay,
        dt_s,
        target_frequency_hz,
        from_phase_voltage,
        to_phase_voltage;
        response_kind = response_kind,
        initial_frequency_hz = initial_frequency_hz,
        initial_ntol = initial_ntol,
        initial_nrp = initial_nrp,
        ntol = ntol,
        nrp = nrp,
        frequency_loop_executed = true,
        pipe_sheath_side_effects_executed =
            pipe_sheath_side_effects_executed,
    )
    skin_effect_internal_impedance_executed =
        generated.line_constants.skin_effect_internal_impedance_executed
    earth_return_impedance_executed =
        generated.line_constants.earth_return_impedance_executed
    runtime_deferred_calls = Symbol[]
    skin_effect_internal_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_skin_effect)
    earth_return_impedance_executed ||
        push!(runtime_deferred_calls, :full_over47_earth_return)
    append!(
        runtime_deferred_calls,
        (
            (pipe_sheath_side_effects_executed ? () : (:full_over47_pipe_or_sheath_coupling,))...,
            :full_bpa_frequency_dependent_fitting,
            :pole_zero_fit_oracle,
            :recursive_convolution_line_runtime_oracle,
            :line_timestep_bulk_oracle,
        ),
    )
    return merge(
        result,
        (
            source = :cable_frequency_scan_recursive_convolution_update_from_geometry,
            cable_frequency_scan_loop_schedule = schedule,
            cable_frequency_scan_loop_frequencies_hz = copy(schedule.frequencies_hz),
            cable_frequency_scan_loop_output_row_count = schedule.output_row_count,
            cable_frequency_scan_loop_retry_requested = schedule.retry_requested,
            cable_frequency_scan_loop_unit_distance_record_count =
                schedule.unit_distance_record_count,
            cable_series_impedance = generated.series_impedance,
            bounded_cable_phase_series_impedance_generation_executed = true,
            bounded_cable_frequency_scan_series_impedance_generation_executed = true,
            bounded_cable_frequency_scan_response_fit_executed = true,
            bounded_cable_frequency_scan_recursive_convolution_runtime_executed = true,
            bounded_over47_skin_effect_executed =
                any(row -> row.bounded_skin_effect_executed, generated.series_impedance.frequency_rows),
            skin_effect_internal_impedance_executed =
                skin_effect_internal_impedance_executed,
            bounded_over47_earth_return_executed =
                any(row -> row.bounded_earth_return_executed, generated.series_impedance.frequency_rows),
            earth_return_impedance_executed =
                earth_return_impedance_executed,
            bounded_over47_grounded_conductor_reduction_executed =
                any(row -> row.grounded_conductor_reduction_executed, generated.series_impedance.frequency_rows),
            full_over47_skin_effect_executed =
                skin_effect_internal_impedance_executed,
            full_over47_earth_return_executed =
                earth_return_impedance_executed,
            cable_pipe_sheath_state = pipe_sheath_state,
            pipe_sheath_side_effects_executed =
                pipe_sheath_side_effects_executed,
            full_over47_pipe_or_sheath_coupling_executed =
                pipe_sheath_side_effects_executed,
            frequency_loop_executed = true,
            full_over47_frequency_loop_executed = true,
            full_over47_frequency_loop_side_effects_executed = true,
            deferred_calls = Tuple(runtime_deferred_calls),
        ),
    )
end

function semlyen_marti_frequency_scan(
    start_frequency_hz::Real,
    decade_count::Integer,
    intervals_per_decade::Integer,
)
    start_frequency = Float64(start_frequency_hz)
    isfinite(start_frequency) && start_frequency > 0.0 ||
        throw(ArgumentError("start_frequency_hz must be finite and positive"))
    decades = Int(decade_count)
    decades >= 0 ||
        throw(ArgumentError("decade_count must be nonnegative"))
    intervals = Int(intervals_per_decade)
    intervals > 0 ||
        throw(ArgumentError("intervals_per_decade must be positive"))

    total_intervals = decades * intervals
    frequency_count = total_intervals + 1
    ratio = exp(log(10.0) / intervals)
    frequencies = Vector{Float64}(undef, frequency_count)
    base_frequencies = Vector{Float64}(undef, frequency_count)
    decade_indices = Vector{Int}(undef, frequency_count)
    interval_indices = Vector{Int}(undef, frequency_count)

    for row in 1:frequency_count
        step = row - 1
        decade_index = step == 0 ? 0 : div(step - 1, intervals)
        interval_index = step == 0 ? 0 : mod(step - 1, intervals) + 1
        base_frequency = start_frequency * 10.0^decade_index
        frequencies[row] = step == 0 ? start_frequency : base_frequency * ratio^interval_index
        base_frequencies[row] = base_frequency
        decade_indices[row] = decade_index
        interval_indices[row] = interval_index
    end

    return SemlyenMartiFrequencyScan(
        start_frequency,
        decades,
        intervals,
        frequency_count,
        frequencies,
        base_frequencies,
        decade_indices,
        interval_indices,
        ratio,
    )
end

function _checked_frequency_dependent_line_mode_values(values::AbstractVector, label::AbstractString)
    isempty(values) && throw(ArgumentError("$label must contain at least one mode"))
    checked = Float64.(values)
    all(isfinite, checked) ||
        throw(ArgumentError("$label entries must be finite"))
    return checked
end

function semlyen_marti_frequency_dependent_line_samples(
    scan::SemlyenMartiFrequencyScan,
    resistance_per_length::AbstractVector,
    inductance_per_length::AbstractVector,
    conductance_per_length::AbstractVector,
    capacitance_per_length::AbstractVector,
    line_length::Real,
)
    resistance = _checked_frequency_dependent_line_mode_values(
        resistance_per_length,
        "resistance_per_length",
    )
    inductance = _checked_frequency_dependent_line_mode_values(
        inductance_per_length,
        "inductance_per_length",
    )
    conductance = _checked_frequency_dependent_line_mode_values(
        conductance_per_length,
        "conductance_per_length",
    )
    capacitance = _checked_frequency_dependent_line_mode_values(
        capacitance_per_length,
        "capacitance_per_length",
    )
    mode_count = length(resistance)
    length(inductance) == mode_count &&
        length(conductance) == mode_count &&
        length(capacitance) == mode_count ||
        throw(ArgumentError("frequency-dependent line mode parameter counts must match"))

    return [
        [
            frequency_dependent_line_point(
                resistance[mode],
                inductance[mode],
                conductance[mode],
                capacitance[mode],
                line_length,
                frequency,
            )
            for mode in 1:mode_count
        ]
        for frequency in scan.frequencies_hz
    ]
end
