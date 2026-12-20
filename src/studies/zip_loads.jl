export ZIPFractions, ZIPProfile, ZIPTree, zip_power

const ZIP_TREE_CONTRACT = v"0.1.0"

"""Fractions of nominal demand in constant impedance, current and power order.
All three must be supplied, nonnegative and sum to one within Float64 rounding.
"""
struct ZIPFractions
    z::Float64
    i::Float64
    p::Float64
    function ZIPFractions(z::Real,i::Real,p::Real)
        any(x -> x isa Bool,(z,i,p)) && throw(ArgumentError("Require numeric ZIP fractions"))
        new(z,i,p)
    end
end

"""Voltage dependence of one ConductorLoad. Supply nominal RMS volts across
the named leg and independent active and reactive fractions, even for zero var.
At x = abs(Vphase − Vreturn)/nominal_v, each demand scales by z*x² + i*x + p.
The current component keeps its specified power factor relative to the local voltage.
"""
struct ZIPProfile
    load_id::String
    nominal_v::Float64
    active::ZIPFractions
    reactive::ZIPFractions
    function ZIPProfile(id::AbstractString,nominal_v::Real,active::ZIPFractions,reactive::ZIPFractions)
        nominal_v isa Bool && throw(ArgumentError("Require nominal RMS volts"))
        new(id,nominal_v,active,reactive)
    end
end

"""A conductor feeder with an explicit voltage law for every demand.
ConductorLoad.p_w and q_var are the demand at that leg's specified nominal voltage.
Associate profiles by load identity. Missing or duplicate profiles are invalid.
"""
struct ZIPTree{T}
    tree::ConductorTree{T}
    profiles::Vector{ZIPProfile}
end

signature(c::ZIPTree) = AIMORA.PhysicalParameters.digest((
    :zip_tree,ZIP_TREE_CONTRACT,signature(c.tree),c.profiles))

function valid_fractions(f::ZIPFractions)
    all(x -> 0 <= x <= 1,(f.z,f.i,f.p)) && abs(f.z+f.i+f.p-1) <= 8eps(Float64)
end

function zip_diagnostic(f::ZIPProfile)
    isfinite(f.nominal_v) && f.nominal_v > 0 ||
        return Diagnostic(:nominal_voltage,f.load_id,"Require positive finite leg RMS volts")
    valid_fractions(f.active) && valid_fractions(f.reactive) ||
        return Diagnostic(:zip_fraction,f.load_id,"Require nonnegative Z, I, P fractions summing to one separately for W and var")
    nothing
end

function validate_case(c::ZIPTree)
    errors = validate_case(c.tree)
    remaining = Set(l.id for l in c.tree.loads)
    for f in c.profiles
        if !(f.load_id in remaining)
            push!(errors,Diagnostic(:zip_profile,f.load_id,"Unknown or repeated ZIP load identity"))
        else
            delete!(remaining,f.load_id)
        end
        error = zip_diagnostic(f)
        isnothing(error) || push!(errors,error)
    end
    for id in sort!(collect(remaining))
        push!(errors,Diagnostic(:zip_profile,id,"Missing ZIP load profile"))
    end
    errors
end

# Resolve the three nominal powers once for both the public calculation and
# the backend. The nominal values and sign convention live with the load.
function zip_components(l::ConductorLoad,f::ZIPProfile)
    l.id == f.load_id && isfinite(l.p_w) && l.p_w >= 0 && isfinite(l.q_var) &&
        isnothing(zip_diagnostic(f)) || throw(ArgumentError("Invalid load or mismatched ZIP profile"))
    function component(value,fraction)
        product = value*fraction
        iszero(product) && !iszero(value) && !iszero(fraction) &&
            throw(ArgumentError("Unrepresentable ZIP component"))
        product
    end
    leg(a,r) = complex(component(l.p_w,a),component(l.q_var,r))
    a,r = f.active,f.reactive
    (z=leg(a.z,r.z),i=leg(a.i,r.i),p=leg(a.p,r.p))
end

"""Return signed complex VA absorbed by a load at a given RMS leg magnitude in volts."""
function zip_power(l::ConductorLoad,f::ZIPProfile,voltage_v::Real)
    v = Float64(voltage_v)
    !(voltage_v isa Bool) && isfinite(v) && v >= 0 ||
        throw(ArgumentError("Invalid RMS leg magnitude"))
    s = zip_components(l,f)
    iszero(s.z) && iszero(s.i) && return s.p
    x = v/f.nominal_v
    power = (s.z*x+s.i)*x+s.p
    isfinite(power) || throw(ArgumentError("Unrepresentable ZIP power"))
    power
end

conductor_identities(c::ZIPTree) = conductor_identities(c.tree)
