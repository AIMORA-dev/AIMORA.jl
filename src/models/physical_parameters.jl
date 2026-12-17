module PhysicalParameters
using SHA: sha256
using LinearAlgebra

const VERSION_ID = "physical/1"
digest(x) = bytes2hex(sha256(repr(x; context=:limit=>false)))
positive(x) = isfinite(x) && x > 0 ? x : throw(ArgumentError("positive value required"))

include("physical_parameters/conductors.jl")
end
