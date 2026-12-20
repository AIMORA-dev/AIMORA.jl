module LineParameters
using LinearAlgebra
include("lines/conductor_types.jl")
include("lines/conductor_geometry.jl")
include("lines/conductor_impedance.jl")
include("lines/overhead_line_constants.jl")
include("lines/primitive.jl")

"""Round overhead wire. Supply AC resistance in Ω/m, GMR, diameter, horizontal position
and mean height in metres. The phase identifier is explicit. Zero denotes a shield.
"""
function overhead_wire(phase::Integer; resistance_ohm_m, gmr_m, diameter_m, x_m, height_m, name="")
    all(x -> x isa Real && !(x isa Bool) && isfinite(x),
        (resistance_ohm_m,gmr_m,diameter_m,x_m,height_m)) &&
        !(phase isa Bool) && 0 < gmr_m <= diameter_m/2 < height_m ||
        throw(ArgumentError("invalid wire geometry or resistance"))
    OverheadLineConductor(phase,0.,resistance_ohm_m*LINE_MILE_LENGTH_M,
        2,gmr_m/LINE_INCH_LENGTH_M,diameter_m,x_m,height_m;name)
end
end

@doc """Conductor constants in SI with explicit ground and frequency inputs, independent of EMT activation.""" LineParameters
