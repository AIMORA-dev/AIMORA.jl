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
