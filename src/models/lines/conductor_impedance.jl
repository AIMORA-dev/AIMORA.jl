function cable_homogeneous_earth_return_impedance_matrix(
    constants::CableGeometryConstants,
    frequency_hz::Real,
    earth_resistivity_ohm_m::Real,
)
    frequency = _checked_line_positive(frequency_hz, "earth-return frequency_hz")
    earth_resistivity = _checked_line_positive(earth_resistivity_ohm_m, "earth_resistivity_ohm_m")
    matrix = Matrix{ComplexF64}(undef, constants.conductor_count, constants.conductor_count)
    for row in 1:constants.conductor_count, col in 1:constants.conductor_count
        matrix[row, col] = cable_homogeneous_earth_return_impedance(
            constants.image_distance_m[row, col],
            constants.angle_rad[row, col],
            earth_resistivity,
            frequency,
        )
    end
    return matrix
end
function cable_bounded_earth_return_impedance_matrix(
    constants::CableGeometryConstants,
    frequency_hz::Real,
    earth_resistivity_ohm_m::Real,
)
    frequency = _checked_line_positive(frequency_hz, "earth-return frequency_hz")
    earth_resistivity = _checked_line_positive(earth_resistivity_ohm_m, "earth_resistivity_ohm_m")
    omega = 2.0 * pi * frequency
    equivalent_depth = sqrt(2.0 * earth_resistivity / (omega * LINE_VACUUM_PERMEABILITY_H_PER_M))
    matrix = Matrix{ComplexF64}(undef, constants.conductor_count, constants.conductor_count)
    for row in 1:constants.conductor_count, col in 1:constants.conductor_count
        dx = constants.horizontal_position_m[row] - constants.horizontal_position_m[col]
        image_distance = constants.image_distance_m[row, col]
        effective_image_distance = hypot(
            dx,
            constants.depth_m[row] + constants.depth_m[col] + 2.0 * equivalent_depth,
        )
        loss = earth_resistivity / (2.0 * pi * effective_image_distance^2)
        reactance = omega * (LINE_VACUUM_PERMEABILITY_H_PER_M / (2.0 * pi)) *
            log(effective_image_distance / image_distance)
        matrix[row, col] = ComplexF64(loss, reactance)
    end
    return matrix
end

function _checked_optional_cable_earth_resistivity(value)
    value === nothing && return nothing
    return _checked_line_positive(value, "earth_resistivity_ohm_m")
end

function _checked_cable_earth_return_model(model::Symbol)
    model in (:bounded, :homogeneous) ||
        throw(ArgumentError("earth_return_model must be :bounded or :homogeneous"))
    return model
end

function _cable_skin_effect_diffusion_factor_value(value)
    inner = nothing
    outer = nothing
    if value isa NamedTuple
        if haskey(value, :inner_diffusion_factor)
            inner = getproperty(value, :inner_diffusion_factor)
        elseif haskey(value, :inner)
            inner = getproperty(value, :inner)
        end
        if haskey(value, :outer_diffusion_factor)
            outer = getproperty(value, :outer_diffusion_factor)
        elseif haskey(value, :outer)
            outer = getproperty(value, :outer)
        end
    elseif value isa Pair
        inner = first(value)
        outer = last(value)
    elseif value isa Tuple || value isa AbstractVector
        length(value) == 2 ||
            throw(ArgumentError("skin-effect diffusion factor entries must have two values"))
        inner = value[1]
        outer = value[2]
    end
    (inner === nothing || outer === nothing) &&
        throw(ArgumentError("skin-effect diffusion factor requires inner and outer values"))
    inner_value = _checked_line_nonnegative(inner, "skin-effect inner diffusion factor")
    outer_value = _checked_line_positive(outer, "skin-effect outer diffusion factor")
    inner_value <= outer_value ||
        throw(ArgumentError("skin-effect inner diffusion factor must not exceed the outer factor"))
    return (
        inner_diffusion_factor = inner_value,
        outer_diffusion_factor = outer_value,
    )
end

function _cable_skin_effect_diffusion_factor_pair(
    skin_effect_diffusion_factors,
    conductor_index::Int,
    conductor_count::Int,
)
    skin_effect_diffusion_factors === nothing && return nothing
    factors = skin_effect_diffusion_factors
    if factors isa AbstractMatrix
        if size(factors, 1) == conductor_count && size(factors, 2) >= 2
            return _cable_skin_effect_diffusion_factor_value((
                factors[conductor_index, 1],
                factors[conductor_index, 2],
            ))
        elseif size(factors, 2) == conductor_count && size(factors, 1) >= 2
            return _cable_skin_effect_diffusion_factor_value((
                factors[1, conductor_index],
                factors[2, conductor_index],
            ))
        end
        throw(ArgumentError("skin-effect diffusion factor matrix must have two values per conductor"))
    elseif factors isa NamedTuple &&
           haskey(factors, :inner_diffusion_factors) &&
           haskey(factors, :outer_diffusion_factors)
        length(factors.inner_diffusion_factors) == conductor_count &&
            length(factors.outer_diffusion_factors) == conductor_count ||
            throw(ArgumentError("skin-effect diffusion factor vectors must match conductor count"))
        return _cable_skin_effect_diffusion_factor_value((
            factors.inner_diffusion_factors[conductor_index],
            factors.outer_diffusion_factors[conductor_index],
        ))
    elseif factors isa AbstractVector || factors isa Tuple
        length(factors) == conductor_count ||
            throw(ArgumentError("skin-effect diffusion factor count must match conductor count"))
        return _cable_skin_effect_diffusion_factor_value(factors[conductor_index])
    end
    throw(ArgumentError("skin-effect diffusion factors must be a vector, tuple, matrix, or named tuple"))
end

function _cable_active_conductor_count(constants::CableGeometryConstants)
    return constants.conductor_count - constants.grounded_conductor_count
end

function _cable_grounded_reduced_series_impedance(
    conductor_series::AbstractMatrix{ComplexF64},
    constants::CableGeometryConstants,
    reduce_grounded_conductors::Bool,
)
    active_count = _cable_active_conductor_count(constants)
    active_count == sum(constants.phase_conductor_counts) ||
        throw(ArgumentError("active cable conductor count must match phase conductor counts"))
    active_series = Matrix{ComplexF64}(conductor_series[1:active_count, 1:active_count])
    grounded = constants.grounded_conductor_count
    executed = reduce_grounded_conductors && grounded > 0
    if executed
        grounded_indices = (active_count + 1):constants.conductor_count
        zaa = conductor_series[1:active_count, 1:active_count]
        zag = conductor_series[1:active_count, grounded_indices]
        zgg = conductor_series[grounded_indices, grounded_indices]
        zga = conductor_series[grounded_indices, 1:active_count]
        active_series .= zaa .- zag * (zgg \ zga)
    end
    return active_series, executed
end

function cable_phase_electrostatic_admittance(
    constants::CableGeometryConstants,
    frequency_hz::Real;
    relative_permittivity = nothing,
)
    conductor_admittance = cable_geometry_electrostatic_admittance(
        constants,
        frequency_hz;
        relative_permittivity = relative_permittivity,
    )
    incidence = _cable_phase_conductor_matrix(constants)
    phase_capacitance = incidence *
        conductor_admittance.capacitance_matrix_f_per_m *
        transpose(incidence)
    phase_shunt = incidence *
        conductor_admittance.shunt_admittance_matrix_s_per_m *
        transpose(incidence)
    all(isfinite, phase_capacitance) ||
        throw(ArgumentError("cable phase capacitance matrix entries must be finite"))
    all(value -> isfinite(real(value)) && isfinite(imag(value)), phase_shunt) ||
        throw(ArgumentError("cable phase shunt-admittance matrix entries must be finite"))
    return CablePhaseElectrostaticAdmittance(
        conductor_admittance.frequency_hz,
        conductor_admittance.angular_frequency_rad_s,
        conductor_admittance.relative_permittivity,
        incidence,
        Matrix{Float64}(phase_capacitance),
        Matrix{ComplexF64}(phase_shunt),
        conductor_admittance,
        constants.conductor_count,
        constants.phase_count,
    )
end

function cable_phase_series_impedance(
    constants::CableGeometryConstants,
    frequency_hz::Real;
    include_external_inductance::Bool = true,
    include_internal_inductance::Bool = true,
    include_bounded_skin_effect::Bool = false,
    skin_effect_diffusion_factors = nothing,
    earth_resistivity_ohm_m = nothing,
    earth_return_model::Symbol = :bounded,
    reduce_grounded_conductors::Bool = true,
)
    frequency = Float64(frequency_hz)
    isfinite(frequency) && frequency > 0.0 ||
        throw(ArgumentError("cable series impedance frequency_hz must be finite and positive"))
    earth_resistivity = _checked_optional_cable_earth_resistivity(earth_resistivity_ohm_m)
    earth_model = _checked_cable_earth_return_model(earth_return_model)
    omega = 2.0 * pi * frequency
    conductor_count = constants.conductor_count
    external = zeros(ComplexF64, conductor_count, conductor_count)
    if include_external_inductance
        external .= ComplexF64.(
            0.0,
            omega * (LINE_VACUUM_PERMEABILITY_H_PER_M / (2.0 * pi)) .*
                constants.potential_log_matrix,
        )
    end
    earth_return = earth_resistivity === nothing ?
        zeros(ComplexF64, conductor_count, conductor_count) :
        earth_model == :homogeneous ?
        cable_homogeneous_earth_return_impedance_matrix(constants, frequency, earth_resistivity) :
        cable_bounded_earth_return_impedance_matrix(constants, frequency, earth_resistivity)
    earth_return_impedance_executed =
        earth_resistivity !== nothing && earth_model == :homogeneous
    internal = ComplexF64[]
    skin_delta = ComplexF64[]
    sizehint!(internal, conductor_count)
    sizehint!(skin_delta, conductor_count)
    skin_effect_internal_impedance_executed = false
    for idx in 1:conductor_count
        area_m2 = pi * constants.radius_m[idx]^2
        dc_impedance = ComplexF64(
            constants.resistivity_ohm_m[idx] / area_m2,
            include_internal_inductance ?
            omega * constants.permeability_h_per_m[idx] / (8.0 * pi) :
            0.0,
        )
        skin_factor = _cable_skin_effect_diffusion_factor_pair(
            skin_effect_diffusion_factors,
            idx,
            conductor_count,
        )
        skin_impedance =
            include_bounded_skin_effect && skin_factor !== nothing ?
            cable_skin_effect_internal_impedance(
                skin_factor.inner_diffusion_factor,
                skin_factor.outer_diffusion_factor,
                constants.relative_permeability[idx],
                frequency,
            ) :
            include_bounded_skin_effect ?
            cable_bounded_skin_effect_internal_impedance(
                constants.radius_m[idx],
                constants.resistivity_ohm_m[idx],
                constants.permeability_h_per_m[idx],
                frequency,
            ) :
            dc_impedance
        skin_effect_internal_impedance_executed |=
            include_bounded_skin_effect && skin_factor !== nothing
        if include_bounded_skin_effect && !include_internal_inductance
            skin_impedance = ComplexF64(real(skin_impedance), 0.0)
        end
        push!(internal, skin_impedance)
        push!(skin_delta, skin_impedance - dc_impedance)
    end
    conductor_series = external .+ earth_return
    for idx in 1:conductor_count
        conductor_series[idx, idx] += internal[idx]
    end
    average = _cable_phase_average_matrix(constants)
    active_series, grounded_reduction_executed =
        _cable_grounded_reduced_series_impedance(conductor_series, constants, reduce_grounded_conductors)
    active_count = _cable_active_conductor_count(constants)
    active_average = average[:, 1:active_count]
    phase_unreduced = average * conductor_series * transpose(average)
    phase_series = active_average * active_series * transpose(active_average)
    all(value -> isfinite(real(value)) && isfinite(imag(value)), conductor_series) ||
        throw(ArgumentError("cable conductor series impedance entries must be finite"))
    all(value -> isfinite(real(value)) && isfinite(imag(value)), active_series) ||
        throw(ArgumentError("cable active conductor series impedance entries must be finite"))
    all(value -> isfinite(real(value)) && isfinite(imag(value)), phase_series) ||
        throw(ArgumentError("cable phase series impedance entries must be finite"))
    return CableConductorSeriesImpedance(
        frequency,
        omega,
        external,
        internal,
        skin_delta,
        Matrix{ComplexF64}(earth_return),
        Matrix{ComplexF64}(conductor_series),
        Matrix{ComplexF64}(active_series),
        average,
        Matrix{ComplexF64}(phase_unreduced),
        Matrix{ComplexF64}(phase_series),
        include_bounded_skin_effect,
        skin_effect_internal_impedance_executed,
        earth_resistivity !== nothing,
        earth_return_impedance_executed,
        grounded_reduction_executed,
        earth_resistivity === nothing ? NaN : earth_resistivity,
        constants.grounded_conductor_count,
        conductor_count,
        constants.phase_count,
    )
end

function line_characteristic_impedance(r_per_length::Real, l_per_length::Real, g_per_length::Real, c_per_length::Real, frequency_hz::Real)
    omega = 2.0 * pi * Float64(frequency_hz)
    z = complex(Float64(r_per_length), omega * Float64(l_per_length))
    y = complex(Float64(g_per_length), omega * Float64(c_per_length))
    y != 0.0 + 0.0im || throw(ArgumentError("line shunt admittance must be nonzero"))
    return sqrt(z / y)
end

function line_propagation_constant(r_per_length::Real, l_per_length::Real, g_per_length::Real, c_per_length::Real, frequency_hz::Real)
    omega = 2.0 * pi * Float64(frequency_hz)
    z = complex(Float64(r_per_length), omega * Float64(l_per_length))
    y = complex(Float64(g_per_length), omega * Float64(c_per_length))
    return sqrt(z * y)
end

function frequency_dependent_line_point(
    r_per_length::Real,
    l_per_length::Real,
    g_per_length::Real,
    c_per_length::Real,
    length::Real,
    frequency_hz::Real,
)
    line_length = Float64(length)
    isfinite(line_length) && line_length >= 0.0 ||
        throw(ArgumentError("length must be finite and nonnegative"))
    freq = Float64(frequency_hz)
    isfinite(freq) && freq >= 0.0 ||
        throw(ArgumentError("frequency_hz must be finite and nonnegative"))
    zc = line_characteristic_impedance(r_per_length, l_per_length, g_per_length, c_per_length, freq)
    gamma = line_propagation_constant(r_per_length, l_per_length, g_per_length, c_per_length, freq)
    return LineFrequencyPoint(freq, zc, gamma, exp(-gamma * line_length))
end
