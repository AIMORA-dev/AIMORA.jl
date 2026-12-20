import ..PhysicalParameters as Physical

function _clearance(rows)
    isempty(rows) && throw(ArgumentError("missing geometry"))
    function geometry(w::CableGeometryConductor)
        all(v->isfinite(v) && v>0,(w.radius_m,w.resistivity_ohm_m,
            w.relative_permittivity,w.relative_permeability)) || throw(ArgumentError("invalid material"))
        (w.radius_m,w.horizontal_position_m,w.depth_m)
    end
    geometry(w::OverheadLineConductor)=(w.diameter_m/2,w.horizontal_position_m,w.average_height_m)
    for (i,w) in enumerate(rows)
        r,x,y=geometry(w)
        isfinite(x) && isfinite(y) && y>r || throw(ArgumentError("invalid surface clearance"))
        for j in 1:i-1
            r2,x2,y2=geometry(rows[j])
            hypot(x-x2,y-y2)>r+r2 || throw(ArgumentError("overlapping conductors"))
        end
    end
end

"""Preserve every wire, including neutral and shield. G is explicitly supplied in S/m."""
function overhead_primitive(id,order,conductors,length_m,frequency,soil_ohm_m,g;source)
    f = Float64(Physical.positive(frequency))
    rho = Float64(Physical.positive(soil_ohm_m))
    rows = collect(conductors)
    _clearance(rows)
    !isempty(rows) && size(g)==(length(rows),length(rows)) && isreal(g) ||
        throw(ArgumentError("supply the complete conductance matrix"))
    _overhead_line_geometry_checks(rows)
    all(w->0<_overhead_line_effective_radius(w,f)<=w.diameter_m/2,rows) ||
        throw(ArgumentError("invalid GMR"))
    p = _overhead_line_potential_coefficients(rows)
    z = _overhead_line_physical_impedance(rows,f,rho,true)/LINE_MILE_LENGTH_M
    y = real.(g) + (2pi*f*im)*Matrix(inv(Symmetric(p)))
    isempty(strip(source)) && throw(ArgumentError("source required"))
    Physical.primitive(id,:overhead,order,length_m,f,z,y,p,
        source*" overhead earth correction, SI "*Physical.digest((rows,rho,g)))
end

"""Round conductors in a homogeneous dielectric with homogeneous earth and bounded skin law."""
function cable_primitive(id,order,conductors,length_m,frequency,soil_ohm_m;source)
    isempty(strip(source)) && throw(ArgumentError("source required"))
    rows = collect(conductors)
    _clearance(rows)
    c = cable_geometry_constants(rows)
    e = cable_geometry_electrostatic_admittance(c,frequency)
    s = cable_phase_series_impedance(c,frequency;earth_resistivity_ohm_m=Physical.positive(soil_ohm_m),
        earth_return_model=:homogeneous,include_bounded_skin_effect=true,
        reduce_grounded_conductors=false)
    Physical.primitive(id,:cable,order,length_m,frequency,s.conductor_series_impedance_matrix_ohm_per_m,
        e.shunt_admittance_matrix_s_per_m,e.potential_coefficient_matrix,
        source*" homogeneous earth, lossless dielectric, bounded skin "*Physical.digest((rows,soil_ohm_m)))
end

"""Power-frequency modified Carson approximation, homogeneous earth.
Use measured AC resistance (Ω/mile in legacy conductor records) and explicit GMR.
No additional internal reactance, dielectric leakage or grounding is inferred.
"""
function modified_carson(id,order,conductors,length_m,frequency,soil_ohm_m,g;source)
    f = Float64(frequency)
    f in (50.,60.) || throw(ArgumentError("fundamental 50 or 60 Hz only"))
    rho = Physical.positive(soil_ohm_m)
    rows = collect(conductors)
    _clearance(rows)
    n = length(rows)
    n>0 && size(g)==(n,n) && isreal(g) && !isempty(strip(source)) ||
        throw(ArgumentError("source and full shunt conductance required"))
    _overhead_line_geometry_checks(rows)
    all(w->w.reactance_specification in (2,3) && w.average_height_m>w.diameter_m/2 &&
        0<_overhead_line_effective_radius(w,f)<=w.diameter_m/2,rows) ||
        throw(ArgumentError("explicit wire GMR and positive clearance required"))
    depth = 658.37*sqrt(rho/f)
    k = 2pi*f*2e-7
    z = zeros(ComplexF64,n,n)
    for i in eachindex(rows), j in 1:i
        a,b = rows[i],rows[j]
        d = i==j ? _overhead_line_effective_radius(a,f) :
            hypot(a.horizontal_position_m-b.horizontal_position_m,a.average_height_m-b.average_height_m)
        i==j || d>(a.diameter_m+b.diameter_m)/2 || throw(ArgumentError("overlapping wires"))
        r = i==j ? a.resistance_ohm_per_mile/LINE_MILE_LENGTH_M : 0.
        z[i,j] = z[j,i] = complex(r+k*pi/4,k*log(depth/d))
    end
    p = _overhead_line_potential_coefficients(rows)
    y = real.(g) + (2pi*f*im)*Matrix(inv(Symmetric(p)))
    Physical.primitive(id,:overhead,order,length_m,f,z,y,p,
        source*" modified Carson 658.37 m, AC resistance at input conditions "*Physical.digest((rows,rho,g)))
end
