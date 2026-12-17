export LineConductorSection, line_conductor_section, connected_line_segment

"""One uniform section of unreduced conductor samples and explicit port connections.

The sending and receiving IDs refer to the same physical wire at each index.
Both currents are positive into the section. Grounded IDs denote prescribed
zero voltage at both ends. Retain every other conductor, including any neutral.
"""
struct LineConductorSection
    samples::Vector{Physical.Primitive}
    sending::Vector{Symbol}
    receiving::Vector{Symbol}
    retained::Vector{Symbol}
    grounded_both_ends::Vector{Symbol}
    source::LineParameterSource
    earth_method::Symbol
    soil_signature_sha256::String
    quadrature_relative_tolerance::Float64
    quadrature_error_ohm_per_m::Float64
    signature::String
end

function _section_ids(ids)
    v = collect(ids)
    v isa Vector{Symbol} && allunique(v) && all(id -> !isempty(String(id)), v) ||
        throw(ArgumentError("unique symbolic conductor or terminal IDs required"))
    return v
end

function _section_matrices(rows::Vector{OverheadLineConductor}, profile, f, tolerance)
    all(w -> 0 < _overhead_line_effective_radius(w, f) <= w.diameter_m / 2, rows) ||
        throw(ArgumentError("effective GMR must lie within the wire"))
    z, potential, error = _overhead_line_layered_conductor_matrices(rows, profile, f, tolerance)
    y = (2pi * f * im) .* inv(Symmetric(potential))
    return z, y, potential, error
end

function _section_matrices(geometry::CableGeometryConstants, profile, f, tolerance)
    z, error = _cable_layered_conductor_series(
        geometry, profile, f;
        include_external_inductance=true,
        include_internal_inductance=true,
        include_bounded_skin_effect=true,
        skin_effect_diffusion_factors=nothing,
        reduce_grounded_conductors=false,
        quadrature_relative_tolerance=tolerance,
    )
    electrostatic = cable_geometry_electrostatic_admittance(geometry, f)
    return z, electrostatic.shunt_admittance_matrix_s_per_m,
        electrostatic.potential_coefficient_matrix, error
end

function _section_signature(samples, metadata...)
    return Physical.digest(("line-section/1", Physical.identity_of.(samples), metadata))
end

"""Round wires with zero insulation leakage, SI per metre, exp(+jωt).

The cable uses the surface earth-return kernel with image distances and
bounded skin effect. Finite bonds and parallel bundles require a network.
"""
function line_conductor_section(
    id::Symbol, order, wires::AbstractVector{T}, profile::LineSoilProfile, frequencies_hz;
    length_m::Real, sending, receiving, retained, grounded_both_ends,
    source::LineParameterSource, quadrature_relative_tolerance::Real,
) where {T<:Union{OverheadLineConductor,CableGeometryConductor}}
    T in (OverheadLineConductor, CableGeometryConductor) ||
        throw(ArgumentError("one conductor family required per section"))
    length_m isa Bool && throw(ArgumentError("length in metres required"))
    quadrature_relative_tolerance isa Bool && throw(ArgumentError("numeric tolerance required"))
    rows = collect(wires)
    ids, send, receive, keep, ground = map(
        _section_ids, (order, sending, receiving, retained, grounded_both_ends),
    )
    length(rows) == length(ids) == length(send) == length(receive) &&
        isdisjoint(send, receive) || throw(ArgumentError("provide two distinct ports per wire"))
    !isempty(keep) && isdisjoint(keep, ground) && issetequal(ids, vcat(keep, ground)) ||
        throw(ArgumentError("explicitly retain or solidly ground each wire at both ends"))
    _clearance(rows)
    kind = T == OverheadLineConductor ? :overhead : :cable
    geometry = if kind == :overhead
        phases = [w.phase_number for w in rows if w.phase_number > 0]
        allunique(phases) || throw(ArgumentError("parallel phase bundles require an explicit map"))
        rows
    else
        cable_geometry_constants(rows)
    end
    frequencies = _line_parameter_frequencies(frequencies_hz)
    tolerance = _checked_line_positive(quadrature_relative_tolerance, "quadrature tolerance")
    soil = _line_soil_evaluation_signature(profile, tolerance)
    origin = Physical.digest(("surface-earth/1", soil, source, rows, :zero_leakage, kind))
    samples = Physical.Primitive[]
    maximum_error = 0.0
    for f in frequencies
        z, y, p, error = _section_matrices(geometry, profile, f, tolerance)
        push!(samples, Physical.primitive(id, kind, ids, length_m, f, z, y, p, origin))
        maximum_error = max(maximum_error, error)
    end
    args = (
        samples, send, receive, keep, ground, source,
        profile.method, soil, tolerance, maximum_error,
    )
    return LineConductorSection(args..., _section_signature(args...))
end

"""Return the ordered segment and maps from retained to eliminated series currents.

Solid grounding imposes zero longitudinal voltage on the eliminated wires
and zero end potentials for the shunts. No finite bond impedance is inferred.
"""
function connected_line_segment(section::LineConductorSection)
    s = section
    _section_signature(s.samples, s.sending, s.receiving, s.retained, s.grounded_both_ends,
        s.source, s.earth_method, s.soil_signature_sha256, s.quadrature_relative_tolerance,
        s.quadrature_error_ohm_per_m) == s.signature ||
        throw(ArgumentError("conductor data or end connections have changed"))
    first_sample = first(s.samples)
    k = _line_parameter_permutation(first_sample.order, vcat(s.retained, s.grounded_both_ends))[eachindex(s.retained)]
    z = Matrix{ComplexF64}[]
    y = Matrix{ComplexF64}[]
    recovery = Matrix{ComplexF64}[]
    ground = s.grounded_both_ends
    for p in s.samples
        Physical.rlgc(p)
        if isempty(ground)
            push!(z, p.z[k, k])
            push!(recovery, zeros(ComplexF64, 0, length(k)))
        else
            reduced = Physical.zero_drop_series(p, ground; assumption=:zero_longitudinal_voltage)
            permutation = _line_parameter_permutation(reduced.retained, s.retained)
            eliminated = _line_parameter_permutation(reduced.eliminated, ground)
            push!(z, reduced.z[permutation, permutation])
            push!(recovery, reduced.eliminated_currents[eliminated, permutation])
        end
        push!(y, p.y[k, k])
    end
    original = s.source
    derived = LineParameterSource(
        original.provenance, original.rights, s.signature, original.data_class,
    )
    segment = LineParameterSegment(
        first_sample.id, first_sample.kind, first_sample.length_m, s.retained,
        getfield.(s.samples, :frequency_hz), z, y, derived;
        soil_signature_sha256=s.soil_signature_sha256,
        quadrature_error_ohm_per_m=s.quadrature_error_ohm_per_m,
    )
    _check_line_parameter_segment(segment)
    return (; segment, sending=s.sending[k], receiving=s.receiving[k],
        eliminated=copy(ground), eliminated_currents=recovery,
        assumption=isempty(ground) ? :unreduced : :ideal_ground_both_ends)
end
