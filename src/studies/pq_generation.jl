export PQGenerator, GenerationTree

const WINDING_GENERATION_CONTRACT = v"0.1.0"
const GENERATION_TREE_CONTRACT = v"0.1.0"

"""Fixed dispatch across one conductor pair. All ratings apply to this leg.

Positive generated W and var enter the network. Negative var denotes absorption.
For RMS leg voltage U, current delivered at phase is conj((P+jQ)/U). Both
id.terminal records retain the study's inward convention, so their combined
power is −P−jQ. No slack participation, voltage control or clipping is implied.
"""
struct PQGenerator
    id::String
    bus::String
    phase::Symbol
    return_conductor::Symbol
    p_w::Float64
    q_var::Float64
    p_max_w::Float64
    q_min_var::Float64
    q_max_var::Float64
    rating_va::Float64
    current_limit_a::Float64
    function PQGenerator(id::AbstractString,bus::AbstractString,phase::Symbol,ret::Symbol,
                         p_w::Real,q_var::Real,p_max_w::Real,q_min_var::Real,q_max_var::Real,
                         rating_va::Real,current_limit_a::Real)
        values = (p_w,q_var,p_max_w,q_min_var,q_max_var,rating_va,current_limit_a)
        any(v -> v isa Bool,values) && throw(ArgumentError("Require numeric generator inputs"))
        new(id,bus,phase,ret,p_w,q_var,p_max_w,q_min_var,q_max_var,rating_va,current_limit_a)
    end
end

"""Radial feeder with explicitly dispatched generators at receiving buses.

Transformers retain their local secondary reference. Generators may connect
directly at a secondary or at a receiving bus on either side of the transformer.
Fixed setpoints must satisfy the declared W, var and VA limits. An operating
point exceeding any generator's RMS current limit is refused in full.
"""
struct GenerationTree{T<:Union{ConductorTree,ZIPTree,ShuntTree,WindingTree}}
    feeder::T
    generators::Vector{PQGenerator}
end

network_case(c::GenerationTree) = network_case(c.feeder)
signature(c::GenerationTree) = AIMORA.PhysicalParameters.digest((
    :generation_tree,GENERATION_TREE_CONTRACT,signature(c.feeder),c.generators))

winding_devices(c) = ()
winding_devices(c::WindingTree) = c.transformers
winding_devices(c::GenerationTree) = winding_devices(c.feeder)

function receiving_wires(c)
    wires = Dict(x.to_bus=>x.line.order for x in network_case(c).spans)
    for t in winding_devices(c)
        wires[t.to_bus] = [:A,:B,:C,:N]
    end
    wires
end

function validate_case(c::GenerationTree)
    errors = validate_case(c.feeder)
    isempty(errors) || return errors
    wires = receiving_wires(c)
    ids = conductor_identities(c.feeder)
    for g in c.generators
        if isempty(strip(g.id)) || g.id in ids
            push!(errors,Diagnostic(:identity,g.id,"Require a distinct nonempty generator ID"))
        end
        push!(ids,g.id)
        if !haskey(wires,g.bus)
            push!(errors,Diagnostic(:generator_bus,g.id,"Require a receiving bus"))
        elseif !valid_conductor_pair(g,wires[g.bus])
            push!(errors,Diagnostic(:generator_conductors,g.id,"Require a phase and distinct local return"))
        end
        if !(all(isfinite,(g.p_w,g.q_var,g.p_max_w,g.q_min_var,g.q_max_var,
                           g.rating_va,g.current_limit_a)) &&
             g.p_max_w >= 0 && g.q_min_var <= g.q_max_var && g.rating_va > 0 && g.current_limit_a > 0)
            push!(errors,Diagnostic(:generator_data,g.id,"Check finite setpoints, ordered limits and positive VA and A ratings"))
        elseif !(0 <= g.p_w <= g.p_max_w && g.q_min_var <= g.q_var <= g.q_max_var &&
                 hypot(g.p_w,g.q_var) <= g.rating_va)
            push!(errors,Diagnostic(:generator_dispatch,g.id,"Dispatch outside W, var or VA limits"))
        end
    end
    errors
end

conductor_identities(c::GenerationTree) =
    union!(conductor_identities(c.feeder),(g.id for g in c.generators))
