module PhysicalParameters

using LinearAlgebra
using ..StudyCore: ParameterProvenance, PhysicalModelParameter
import ..TransformerParameters
import ..PowerFlowStudy as PF

const VERSION_ID = "physical/1"
digest(x) = PF.output_identity(x)

struct Input
    value::Float64
    unit::Symbol
    origin::Symbol
    source::String
    locked::Bool
    function Input(value::Real, unit::Symbol, origin::Symbol, source::AbstractString; locked=false)
        origin in (:user,:manufacturer,:measured,:imported,:identified,:estimated,:override) ||
            throw(ArgumentError("unknown source class"))
        !isempty(strip(source)) || throw(ArgumentError("source required"))
        !(value isa Bool) && isfinite(Float64(value)) || throw(ArgumentError("invalid scalar"))
        new(value,unit,origin,source,locked)
    end
end

"""A directed, single-valued branch. Register inverses separately with their domains."""
struct Equation{F}
    target::Symbol
    dependencies::Tuple{Vararg{Symbol}}
    formula::String
    reference::String
    evaluate::F
end

struct Calculation
    signature::String
    values::NamedTuple
    provenance::NamedTuple
    inputs::NamedTuple
    dependencies::NamedTuple
end

freeze(d) = (; sort!(collect(d);by=first)...)

"""Rebuild from source inputs only. A changed input or method invalidates the old signature."""
function calculate(asset, revision, inputs, units, rules, requested;
                   domain, method_version, rtol=1e-10)
    all(s -> s isa AbstractString && !isempty(strip(s)), (asset,revision,domain,method_version)) ||
        throw(ArgumentError("equipment, revision, domain and method version required"))
    isfinite(rtol) && 0 <= rtol < 1 || throw(ArgumentError("invalid tolerance"))
    source = checked_inputs(inputs)
    vals = Dict{Symbol,Float64}()
    records = Dict{Symbol,ParameterProvenance}()
    deps = Dict{Symbol,Tuple}()
    for (name, x) in source
        get(units,name,nothing) == x.unit || throw(ArgumentError("unit mismatch for $name"))
        vals[name] = x.value
        records[name] = ParameterProvenance(x.source, string(x.unit), string(x.origin),
            "unknown",domain,PhysicalModelParameter)
    end
    for r in rules
        all(k -> haskey(units,k), (r.target,r.dependencies...)) ||
            throw(ArgumentError("undeclared quantity"))
        !isempty(strip(r.reference)) && !isempty(strip(r.formula)) ||
            throw(ArgumentError("equation and reference required"))
    end
    changed = true
    while changed
        changed = false
        for r in rules
            k = r.target
            all(d -> haskey(vals,d),r.dependencies) || continue
            proposed = r.evaluate((vals[d] for d in r.dependencies)...)
            proposed === nothing && continue # singular inverse, no unique output
            proposed isa Real && !(proposed isa Bool) && isfinite(Float64(proposed)) ||
                throw(ArgumentError("invalid result for $k"))
            v = Float64(proposed)
            if haskey(vals,k)
                isapprox(vals[k],v; rtol,atol=0) ||
                    throw(ArgumentError("contradiction for $k under $(r.formula)"))
                continue
            end
            vals[k] = v
            records[k] = ParameterProvenance(r.reference,string(units[k]),r.formula,
                "unknown",domain,PhysicalModelParameter)
            deps[k] = r.dependencies
            changed = true
        end
    end
    function missing_path(k, path)
        haskey(vals,k) && return
        k in path && throw(ArgumentError("unresolved cyclic dependency $path -> $k"))
        choices = [r for r in rules if r.target == k]
        isempty(choices) && throw(ArgumentError("missing input $k"))
        for r in choices, d in r.dependencies
            missing_path(d,(path...,k))
        end
        throw(ArgumentError("underdetermined $k"))
    end
    for k in requested
        missing_path(k,())
    end
    identity = (VERSION_ID,asset,revision,domain,method_version,rtol,
        sort(collect(units);by=first), sort(collect(source);by=first),
        [(r.target,r.dependencies,r.formula,r.reference) for r in rules],
        sort(collect(vals);by=first))
    Calculation(digest(identity),freeze(vals),freeze(records),freeze(source),freeze(deps))
end

function replace_input(calc::Calculation, key, value::Input)
    haskey(calc.inputs,key) && calc.inputs[key].locked && throw(ArgumentError("locked $key"))
    merge(Dict(pairs(calc.inputs)),Dict(key=>value))
end

include("physical_parameters/electrical.jl")
include("physical_parameters/editor.jl")
include("physical_parameters/conductors.jl")
end

@doc """Engineering equations shared by equipment editors and study realizations.""" PhysicalParameters
