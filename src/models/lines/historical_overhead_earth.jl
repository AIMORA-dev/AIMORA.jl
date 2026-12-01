# The OVER47 spectral law uses this reference speed for both the propagation
# term and the overhead capacitance. The modern layered-earth law is separate.
const HISTORICAL_OVERHEAD_LIGHT_SPEED_M_PER_S = 299792500.0
const HISTORICAL_OVERHEAD_QUADRATURE_RTOL = 5.0e-4

struct HistoricalOverheadEarthLayers
    interface_depths_m::NTuple{2,Float64}
    lower_resistivities_ohm_m::NTuple{2,Float64}
    relative_permeabilities::NTuple{3,Float64}
    relative_permittivities::NTuple{3,Float64}
end

function _historical_overhead_earth_integrand(
    wavenumber::Float64,
    separation_m::Float64,
    height_sum_m::Float64,
    shifts::NTuple{3,ComplexF64},
    layers::HistoricalOverheadEarthLayers,
)
    root = ntuple(layer -> sqrt(wavenumber^2 + shifts[layer]), 3)
    y1, y2, y3 = root ./ layers.relative_permeabilities
    depth1, depth2 = layers.interface_depths_m
    lower = ((y2 - y3) / (y2 + y3)) * exp(-2 * (depth2 - depth1) * root[2])
    reflected = exp(-2 * depth1 * root[1]) *
        ((y1 - y2) + (y1 + y2) * lower) / ((y1 + y2) + (y1 - y2) * lower)
    surface = 1 + reflected
    propagation = exp(-height_sum_m * wavenumber) * cos(separation_m * wavenumber)
    return 2im * propagation * surface /
        (wavenumber * surface + y1 * (1 - reflected))
end

function _historical_overhead_trapezoid(f, lower::Float64, upper::Float64, first, last)
    span = upper - lower
    estimate = (span / 2) * (first + last)
    # Bound unsupported/nonconvergent calculations without returning a partial
    # matrix. Successful panels still use the original relative stopping rule.
    for refinement in 0:16
        count = 1 << refinement
        step = span / count
        midpoints = zero(estimate)
        for k in 0:(count - 1)
            midpoints += f(lower + (k + 0.5) * step)
        end
        refined = estimate / 2 + (step / 2) * midpoints
        isfinite(refined) || throw(ArgumentError("nonfinite historical overhead earth quadrature"))
        if abs(refined - estimate) <= HISTORICAL_OVERHEAD_QUADRATURE_RTOL * abs(refined)
            return refined
        end
        estimate = refined
    end
    throw(ArgumentError("historical overhead earth quadrature did not converge"))
end

function _historical_overhead_earth_impedance(
    layers::HistoricalOverheadEarthLayers,
    top_resistivity_ohm_m::Float64,
    omega::Float64,
    height_sum_m::Float64,
    separation_m::Float64,
)
    resistivities = (top_resistivity_ohm_m, layers.lower_resistivities_ohm_m...)
    free_space_wavenumber = omega / HISTORICAL_OVERHEAD_LIGHT_SPEED_M_PER_S
    shifts = ntuple(3) do layer
        permeability = layers.relative_permeabilities[layer]
        permittivity = layers.relative_permittivities[layer]
        return ComplexF64(
            free_space_wavenumber^2 * (1.0 - permeability * permittivity),
            omega * LINE_VACUUM_PERMEABILITY_H_PER_M * permeability / resistivities[layer],
        )
    end
    all(isfinite, shifts) || throw(ArgumentError("nonfinite historical overhead earth operands"))
    integrand(wavenumber) =
        _historical_overhead_earth_integrand(wavenumber, separation_m, height_sum_m, shifts, layers)

    lower = 0.0
    upper_limit = 10.0 / height_sum_m
    first = integrand(lower)
    total = zero(first)
    for segment in 0:4095
        zero_crossing = separation_m == 0.0 ? Inf : (segment + 0.5) * pi / separation_m
        if zero_crossing >= upper_limit
            total += _historical_overhead_trapezoid(
                integrand, lower, upper_limit, first, integrand(upper_limit),
            )
            return (omega * LINE_VACUUM_PERMEABILITY_H_PER_M / (2pi)) * total
        end

        # The historical split treats the cosine-zero endpoint as exact zero.
        total += _historical_overhead_trapezoid(
            integrand, lower, zero_crossing, first, zero(first),
        )
        lower = zero_crossing
        first = zero(first)
    end
    throw(ArgumentError("historical overhead earth exceeds the supported spectral segmentation"))
end
