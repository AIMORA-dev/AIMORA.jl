const LINE_VACUUM_PERMITTIVITY_F_PER_M = 8.8541878128e-12
const LINE_VACUUM_PERMEABILITY_H_PER_M = 4.0e-7 * pi
const LINE_SKIN_EFFECT_I_APPROX_LIMIT = 3.75
const LINE_SKIN_EFFECT_K_APPROX_LIMIT = 2.0
const LINE_SKIN_EFFECT_EXPONENT_LIMIT = 43.0
const LINE_SKIN_EFFECT_DEFAULT_EPSILN = 1.0e-8
const LINE_EARTH_RETURN_EULER_SCALE = 1.781072417990
const LINE_EARTH_RETURN_SERIES_LIMIT = 5.0
const LINE_EARTH_RETURN_SERIES_TERMS = 21
const LINE_EARTH_RETURN_SERIES_CONVERGENCE = 1.0e-12
const CABLE_FREQUENCY_SCAN_LOG_DECADE = 2.302585093
const CABLE_FREQUENCY_SCAN_DISTANCE_RECORD_SCALE = 1.0e-3
const CABLE_PIPE_INFINITY = 1.0e20
const LINE_DEFAULT_LIGHT_SPEED_M_PER_S = 2.997925e8

function _checked_line_positive(value::Real, label::AbstractString)
    checked = Float64(value)
    isfinite(checked) && checked > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return checked
end

function _checked_line_nonnegative(value::Real, label::AbstractString)
    checked = Float64(value)
    isfinite(checked) && checked >= 0.0 ||
        throw(ArgumentError("$label must be finite and nonnegative"))
    return checked
end

function CableGeometryConductor(
    radius_m::Real,
    horizontal_position_m::Real,
    depth_m::Real;
    resistivity_ohm_m::Real = 1.724e-8,
    relative_permittivity::Real = 1.0,
    relative_permeability::Real = 1.0,
)
    radius = _checked_line_positive(radius_m, "cable conductor radius_m")
    horizontal = Float64(horizontal_position_m)
    isfinite(horizontal) ||
        throw(ArgumentError("cable conductor horizontal_position_m must be finite"))
    depth = _checked_line_positive(depth_m, "cable conductor depth_m")
    2.0 * depth > radius ||
        throw(ArgumentError("cable conductor image distance must exceed its radius"))
    resistivity = _checked_line_positive(resistivity_ohm_m, "cable conductor resistivity_ohm_m")
    epsilon_r = _checked_line_positive(relative_permittivity, "cable conductor relative_permittivity")
    mu_r = _checked_line_positive(relative_permeability, "cable conductor relative_permeability")
    return CableGeometryConductor(
        radius,
        horizontal,
        depth,
        resistivity,
        epsilon_r,
        mu_r,
    )
end

function _checked_cable_phase_counts(
    phase_conductor_counts,
    grounded_conductor_count::Integer,
    conductor_count::Int,
)
    grounded = Int(grounded_conductor_count)
    grounded >= 0 ||
        throw(ArgumentError("grounded_conductor_count must be nonnegative"))
    counts = phase_conductor_counts === nothing ?
        fill(1, conductor_count - grounded) : collect(Int.(phase_conductor_counts))
    !isempty(counts) || throw(ArgumentError("phase_conductor_counts must be nonempty"))
    all(>(0), counts) ||
        throw(ArgumentError("phase_conductor_counts entries must be positive"))
    sum(counts) + grounded == conductor_count ||
        throw(ArgumentError("phase_conductor_counts plus grounded_conductor_count must match conductor count"))
    return counts, grounded
end

function cable_geometry_constants(
    conductors::AbstractVector{CableGeometryConductor};
    phase_conductor_counts = nothing,
    grounded_conductor_count::Integer = 0,
)
    conductor_count = length(conductors)
    conductor_count > 0 ||
        throw(ArgumentError("cable geometry requires at least one conductor"))
    counts, grounded = _checked_cable_phase_counts(
        phase_conductor_counts,
        grounded_conductor_count,
        conductor_count,
    )
    radius = [conductor.radius_m for conductor in conductors]
    horizontal = [conductor.horizontal_position_m for conductor in conductors]
    depth = [conductor.depth_m for conductor in conductors]
    direct = Matrix{Float64}(undef, conductor_count, conductor_count)
    image = Matrix{Float64}(undef, conductor_count, conductor_count)
    angle = Matrix{Float64}(undef, conductor_count, conductor_count)
    potential_log = Matrix{Float64}(undef, conductor_count, conductor_count)
    for row in 1:conductor_count, col in 1:conductor_count
        dx = horizontal[row] - horizontal[col]
        dy = depth[row] - depth[col]
        direct_distance = row == col ? radius[row] : hypot(dx, dy)
        direct_distance > 0.0 ||
            throw(ArgumentError("cable conductor pair distance must be positive"))
        image_distance = hypot(dx, depth[row] + depth[col])
        image_distance > direct_distance ||
            throw(ArgumentError("cable image distance must exceed direct conductor distance"))
        direct[row, col] = direct_distance
        image[row, col] = image_distance
        angle[row, col] = row == col ? 0.0 :
            atan(abs(dx) / (depth[row] + depth[col]))
        potential_log[row, col] = log(image_distance / direct_distance)
    end
    resistivity = [conductor.resistivity_ohm_m for conductor in conductors]
    epsilon_r = [conductor.relative_permittivity for conductor in conductors]
    mu_r = [conductor.relative_permeability for conductor in conductors]
    return CableGeometryConstants(
        collect(conductors),
        counts,
        grounded,
        radius,
        horizontal,
        depth,
        direct,
        image,
        angle,
        potential_log,
        resistivity,
        inv.(resistivity),
        epsilon_r,
        LINE_VACUUM_PERMITTIVITY_F_PER_M .* epsilon_r,
        mu_r,
        LINE_VACUUM_PERMEABILITY_H_PER_M .* mu_r,
        conductor_count,
        length(counts),
    )
end

function _checked_cable_electrostatic_permittivity(
    constants::CableGeometryConstants,
    relative_permittivity,
)
    if relative_permittivity === nothing
        epsilon_r = constants.relative_permittivity[1]
        tolerance = max(1.0e-12, 64.0 * eps(Float64) * max(1.0, abs(epsilon_r)))
        all(value -> abs(value - epsilon_r) <= tolerance, constants.relative_permittivity) ||
            throw(ArgumentError("relative_permittivity must be supplied for nonhomogeneous cable dielectrics"))
        return epsilon_r
    end
    return _checked_line_positive(relative_permittivity, "cable electrostatic relative_permittivity")
end

function cable_geometry_electrostatic_admittance(
    constants::CableGeometryConstants,
    frequency_hz::Real;
    relative_permittivity = nothing,
)
    frequency = Float64(frequency_hz)
    isfinite(frequency) && frequency >= 0.0 ||
        throw(ArgumentError("frequency_hz must be finite and nonnegative"))
    epsilon_r = _checked_cable_electrostatic_permittivity(constants, relative_permittivity)
    scale = inv(2.0 * pi * LINE_VACUUM_PERMITTIVITY_F_PER_M * epsilon_r)
    potential = scale .* constants.potential_log_matrix
    all(isfinite, potential) ||
        throw(ArgumentError("cable potential coefficient matrix entries must be finite"))
    capacitance = inv(Symmetric(potential))
    all(isfinite, capacitance) ||
        throw(ArgumentError("cable capacitance matrix entries must be finite"))
    omega = 2.0 * pi * frequency
    shunt = ComplexF64.(0.0, omega .* capacitance)
    return CableElectrostaticAdmittance(
        frequency,
        omega,
        epsilon_r,
        Matrix{Float64}(potential),
        Matrix{Float64}(capacitance),
        shunt,
        constants.conductor_count,
        constants.phase_count,
    )
end

function _cable_phase_conductor_matrix(constants::CableGeometryConstants)
    incidence = zeros(Float64, constants.phase_count, constants.conductor_count)
    conductor = 1
    for phase in 1:constants.phase_count
        for _ in 1:constants.phase_conductor_counts[phase]
            incidence[phase, conductor] = 1.0
            conductor += 1
        end
    end
    return incidence
end

function _cable_phase_average_matrix(constants::CableGeometryConstants)
    average = _cable_phase_conductor_matrix(constants)
    for phase in 1:constants.phase_count
        average[phase, :] ./= constants.phase_conductor_counts[phase]
    end
    return average
end

function _line_skin_effect_bessel_i0_i1_k0_k1(x::ComplexF64, scaled::Bool)
    xa = abs(x)
    if xa <= LINE_SKIN_EFFECT_I_APPROX_LIMIT
        y = x / LINE_SKIN_EFFECT_I_APPROX_LIMIT
        y1 = y * y
        y2 = y1 * y1
        y3 = y2 * y1
        y4 = y3 * y1
        y5 = y4 * y1
        y6 = y5 * y1
        i0 = 1.0 + 3.5156229 * y1 + 3.0899424 * y2 + 1.2067492 * y3 +
            0.2659732 * y4 + 0.0360768 * y5 + 0.0045813 * y6
        i1 = x * (0.5 + 0.87890594 * y1 + 0.51498869 * y2 +
            0.15084934 * y3 + 0.02658733 * y4 + 0.00301532 * y5 +
            0.00032411 * y6)
    else
        y = x / LINE_SKIN_EFFECT_I_APPROX_LIMIT
        y0 = sqrt(x)
        scaled || (y0 *= exp(-x))
        y1 = inv(y)
        y2 = y1 / y
        y3 = y2 / y
        y4 = y3 / y
        y5 = y4 / y
        y6 = y5 / y
        y7 = y6 / y
        y8 = y7 / y
        i0 = (0.39894228 + 0.01328592 * y1 + 0.00225319 * y2 -
            0.00157565 * y3 + 0.00916281 * y4 - 0.02057706 * y5 +
            0.02635537 * y6 - 0.01647633 * y7 + 0.00392377 * y8) / y0
        i1 = (0.39894228 - 0.03988024 * y1 - 0.00362018 * y2 +
            0.00163801 * y3 - 0.01031555 * y4 + 0.02282967 * y5 -
            0.02895312 * y6 + 0.01787654 * y7 - 0.00420059 * y8) / y0
    end

    if xa <= LINE_SKIN_EFFECT_K_APPROX_LIMIT
        y = x / LINE_SKIN_EFFECT_K_APPROX_LIMIT
        y0 = log(y)
        y1 = y * y
        y2 = y1 * y1
        y3 = y2 * y1
        y4 = y3 * y1
        y5 = y4 * y1
        y6 = y5 * y1
        k0 = -y0 * i0 - 0.57721566 + 0.42278420 * y1 + 0.23069756 * y2 +
            0.03488590 * y3 + 0.00262698 * y4 + 0.00010750 * y5 +
            0.00000740 * y6
        k1 = y0 * i1 + (1.0 + 0.15443144 * y1 - 0.67278579 * y2 -
            0.18156897 * y3 - 0.01919402 * y4 - 0.00110404 * y5 -
            0.00004686 * y6) / x
    else
        y = ComplexF64(LINE_SKIN_EFFECT_K_APPROX_LIMIT) / x
        y0 = sqrt(x)
        scaled || (y0 *= exp(x))
        y1 = y * y
        y2 = y1 * y
        y3 = y2 * y
        y4 = y3 * y
        y5 = y4 * y
        k0 = (1.25331414 - 0.07832358 * y + 0.02189568 * y1 -
            0.01062446 * y2 + 0.00587872 * y3 - 0.00251540 * y4 +
            0.00053208 * y5) / y0
        k1 = (1.25331414 + 0.23498619 * y - 0.03655620 * y1 +
            0.01504268 * y2 - 0.00780353 * y3 + 0.00325614 * y4 -
            0.00068245 * y5) / y0
    end
    return ComplexF64(i0), ComplexF64(i1), ComplexF64(k0), ComplexF64(k1)
end

function cable_skin_effect_internal_impedance(
    inner_diffusion_factor::Real,
    outer_diffusion_factor::Real,
    relative_permeability::Real,
    frequency_hz::Real;
    epsiln::Real = LINE_SKIN_EFFECT_DEFAULT_EPSILN,
    exponent_limit::Real = LINE_SKIN_EFFECT_EXPONENT_LIMIT,
)
    inner = _checked_line_nonnegative(inner_diffusion_factor, "skin-effect inner diffusion factor")
    outer = _checked_line_positive(outer_diffusion_factor, "skin-effect outer diffusion factor")
    inner <= outer ||
        throw(ArgumentError("skin-effect inner diffusion factor must not exceed the outer factor"))
    permeability_ratio =
        _checked_line_positive(relative_permeability, "skin-effect relative_permeability")
    frequency = _checked_line_positive(frequency_hz, "skin-effect frequency_hz")
    tolerance = _checked_line_positive(epsiln, "skin-effect epsiln")
    overflow_limit =
        _checked_line_positive(exponent_limit, "skin-effect exponent_limit")

    omega = 2.0 * pi * frequency
    cjw = ComplexF64(0.0, omega)
    sjw = sqrt(cjw)
    u2p = LINE_VACUUM_PERMEABILITY_H_PER_M / (2.0 * pi)
    x2 = ComplexF64(outer) * sjw
    small_inner_threshold = 0.5 * tolerance / 1000.0 * 1.0e-3 / 100.0
    if inner < small_inner_threshold
        i0, i1, _, _ = _line_skin_effect_bessel_i0_i1_k0_k1(x2, true)
        return ComplexF64(cjw * u2p / x2 * i0 / i1 * permeability_ratio)
    end

    x1 = ComplexF64(inner) * sjw
    use_scaled = abs(x2) >= 10.0 && abs(x1) > LINE_SKIN_EFFECT_I_APPROX_LIMIT
    _, inner_i1, _, inner_k1 =
        _line_skin_effect_bessel_i0_i1_k0_k1(x1, use_scaled)
    outer_i0, outer_i1, outer_k0, outer_k1 =
        _line_skin_effect_bessel_i0_i1_k0_k1(x2, use_scaled)
    if use_scaled
        exponent = x2 - x1
        if abs(exponent) > overflow_limit
            return ComplexF64(cjw * u2p / x2 * outer_i0 / outer_i1 * permeability_ratio)
        end
        scale = exp(exponent)
        numerator = outer_i0 * inner_k1 * scale + outer_k0 * inner_i1 / scale
        denominator = outer_i1 * inner_k1 * scale - outer_k1 * inner_i1 / scale
        return ComplexF64(cjw * u2p / x2 * numerator / denominator * permeability_ratio)
    end
    numerator = outer_i0 * inner_k1 + outer_k0 * inner_i1
    denominator = outer_i1 * inner_k1 - outer_k1 * inner_i1
    return ComplexF64(cjw * u2p / x2 * numerator / denominator * permeability_ratio)
end

function cable_bounded_skin_effect_internal_impedance(
    radius_m::Real,
    resistivity_ohm_m::Real,
    permeability_h_per_m::Real,
    frequency_hz::Real,
)
    radius = _checked_line_positive(radius_m, "skin-effect conductor radius_m")
    resistivity = _checked_line_positive(resistivity_ohm_m, "skin-effect conductor resistivity_ohm_m")
    permeability = _checked_line_positive(permeability_h_per_m, "skin-effect conductor permeability_h_per_m")
    frequency = _checked_line_positive(frequency_hz, "skin-effect frequency_hz")
    omega = 2.0 * pi * frequency
    dc_resistance = resistivity / (pi * radius^2)
    low_frequency_reactance = omega * permeability / (8.0 * pi)
    skin_depth = sqrt(2.0 * resistivity / (omega * permeability))
    skin_ratio = radius / skin_depth
    surface_impedance = resistivity / (2.0 * pi * radius * skin_depth)
    blend = skin_ratio^4 / (1.0 + skin_ratio^4)
    low_frequency_resistance = dc_resistance * (1.0 + skin_ratio^4 / 48.0)
    low_frequency_internal_reactance = low_frequency_reactance / (1.0 + skin_ratio^4 / 48.0)
    resistance = (1.0 - blend) * low_frequency_resistance + blend * surface_impedance
    reactance = (1.0 - blend) * low_frequency_internal_reactance + blend * surface_impedance
    return ComplexF64(resistance, reactance)
end

function _line_homogeneous_earth_return_terms(e_value::Float64, angle_rad::Float64)
    if e_value <= LINE_EARTH_RETURN_SERIES_LIMIT
        r2 = e_value^4
        r1 = r2 / 16.0
        sn = e_value^2 / 8.0
        bn = r1 / 12.0
        cn = e_value / 3.0
        dn = 5.0 / 4.0
        en = e_value^3 / 45.0
        fn = 5.0 / 3.0
        a1 = 0.0
        a2 = 0.0
        a3 = 0.0
        a4 = 0.0
        b1 = 0.0
        b2 = 0.0
        b3 = 0.0
        b4 = 0.0
        evennn = 0.0
        for iteration in 1:LINE_EARTH_RETURN_SERIES_TERMS
            t = iteration - 1.0
            t1 = 2.0 * t
            t2 = 4.0 * t
            cs1 = cos((t2 + 2.0) * angle_rad)
            ss1 = sin((t2 + 2.0) * angle_rad)
            cs2 = cos((t2 + 4.0) * angle_rad)
            ss2 = sin((t2 + 4.0) * angle_rad)
            cs3 = cos((t2 + 1.0) * angle_rad)
            cs4 = cos((t2 + 3.0) * angle_rad)
            if iteration == 1
                a1 = sn * cs1
                a2 = sn * ss1
                a3 = bn * cs2
                a4 = bn * ss2
                b1 = cn * cs3
                b2 = dn * a1
                b3 = en * cs4
                b4 = fn * a3
                evennn = a1 + a2 + a3 + a4 + b1 + b2 + b3 + b4
                continue
            end
            t3 = -t1 * (t1 + 1.0)^2 * (t1 + 2.0)
            t4 = -(t1 + 1.0) * (t1 + 2.0)^2 * (t1 + 3.0)
            t5 = -(t2 - 1.0) * (t2 + 1.0)^2 * (t2 + 3.0)
            t6 = inv(t2) + inv(t1 + 1.0) + inv(t1 + 2.0) - inv(t2 + 4.0)
            t7 = -(t2 + 1.0) * (t2 + 3.0)^2 * (t2 + 5.0)
            t8 = inv(t2 + 2.0) + inv(t1 + 2.0) + inv(t1 + 3.0) -
                inv(t2 + 6.0)
            sn *= r1 / t3
            bn *= r1 / t4
            cn *= r2 / t5
            dn += t6
            en *= r2 / t7
            fn += t8
            a1 += sn * cs1
            a2 += sn * ss1
            a3 += bn * cs2
            a4 += bn * ss2
            b1 += cn * cs3
            b2 += dn * sn * cs1
            b3 += en * cs4
            b4 += fn * bn * cs2
            previous = evennn
            evennn = a1 + a2 + a3 + a4 + b1 + b2 + b3 + b4
            if evennn != 0.0 &&
               (1.0 - previous / evennn)^2 < LINE_EARTH_RETURN_SERIES_CONVERGENCE
                break
            end
        end
        euler_scale = 2.0 / LINE_EARTH_RETURN_EULER_SCALE
        sqrt_two = sqrt(2.0)
        p1 = pi * (1.0 - a3) / 4.0 + a1 * log(euler_scale / e_value) +
            angle_rad * a2 + b2 + sqrt_two * (b3 - b1)
        q1 = 0.5 + (1.0 - a3) * log(euler_scale / e_value) -
            angle_rad * a4 - pi * a1 / 4.0 - b4 + sqrt_two * (b1 + b3)
        return p1, q1
    end
    sqrt_two = sqrt(2.0)
    cs1 = sqrt_two * cos(angle_rad)
    cs2 = 2.0 * cos(2.0 * angle_rad)
    cs3 = sqrt_two * cos(3.0 * angle_rad)
    cs4 = 3.0 * sqrt_two * cos(5.0 * angle_rad)
    p1 = (cs1 + (cs4 / e_value^3 + cs3 / e_value - cs2) / e_value) / e_value
    q1 = (cs1 + (cs4 / e_value^2 - cs3) / e_value^2) / e_value
    return p1, q1
end

function cable_homogeneous_earth_return_impedance(
    image_distance_m::Real,
    image_angle_rad::Real,
    earth_resistivity_ohm_m::Real,
    frequency_hz::Real,
)
    image_distance = _checked_line_positive(image_distance_m, "earth-return image_distance_m")
    angle = Float64(image_angle_rad)
    isfinite(angle) ||
        throw(ArgumentError("earth-return image_angle_rad must be finite"))
    earth_resistivity = _checked_line_positive(earth_resistivity_ohm_m, "earth_resistivity_ohm_m")
    frequency = _checked_line_positive(frequency_hz, "earth-return frequency_hz")
    omega = 2.0 * pi * frequency
    e_value = image_distance * sqrt(LINE_VACUUM_PERMEABILITY_H_PER_M / earth_resistivity) *
        sqrt(omega)
    p1, q1 = _line_homogeneous_earth_return_terms(e_value, angle)
    scale = omega * (LINE_VACUUM_PERMEABILITY_H_PER_M / (2.0 * pi))
    return ComplexF64(scale * p1, scale * q1)
end
