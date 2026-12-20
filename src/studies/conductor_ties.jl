export ConductorTie, MeshedFeeder
const MESH_CONTRACT=v"0.1.0"

"""An energized nominal π line between two existing buses.
Its direction defines .from and .to only. The bus definitions own earth bonds.
"""
struct ConductorTie{T}
    from_bus::String
    to_bus::String
    line::T
end

"""Single fixed source, an energized tree and one or more additional lines.

All endpoints must already carry every named conductor. Specify new intermediate
buses in the spanning tree. The same source and local neutral declarations
govern every path, including parallel circuits.
"""
struct MeshedFeeder{T<:Union{ConductorTree,WindingTree,ZIPTree,GenerationTree,ShuntTree},L}
    feeder::T
    ties::Vector{ConductorTie{L}}
end
network_case(c::MeshedFeeder)=network_case(c.feeder)
signature(c::MeshedFeeder)=AIMORA.PhysicalParameters.digest((
    :meshed_feeder,MESH_CONTRACT,signature(c.feeder),c.ties))
conductor_identities(c::WindingTree)=union!(conductor_identities(c.tree),
    (t.id for t in c.transformers),(t.to_bus for t in c.transformers))
conductor_identities(c::MeshedFeeder)=union!(conductor_identities(c.feeder),
    (string(t.line.id) for t in c.ties))

function validate_case(c::MeshedFeeder)
    errors=validate_case(c.feeder)
    isempty(errors) || return errors
    tree=network_case(c)
    isempty(c.ties) && return [Diagnostic(:ties,tree.revision,"Declare a tie line")]
    ids=conductor_identities(c.feeder)
    wires=Dict(x.to_bus=>x.line.order for x in tree.spans)
    wires[tree.source_bus]=collect(keys(tree.source_v))
    if c.feeder isa WindingTree
        for t in c.feeder.transformers
            wires[t.to_bus]=[:A,:B,:C,:N]
        end
    end
    f=isempty(tree.spans) ? first(c.feeder.transformers).frequency_hz : first(tree.spans).line.frequency_hz
    for t in c.ties
        p=t.line
        if !(p isa AIMORA.PhysicalParameters.Primitive)
            push!(errors,Diagnostic(:invalid_line,t.to_bus,"Require a primitive tie line"))
            continue
        end
        id=string(p.id)
        if isempty(strip(id)) || id in ids
            push!(errors,Diagnostic(:identity,id,"Tie line IDs must be unique"))
        end
        push!(ids,id)
        if t.from_bus==t.to_bus || !all(b->haskey(wires,b) && issubset(p.order,wires[b]),(t.from_bus,t.to_bus))
            push!(errors,Diagnostic(:tie_endpoints,id,"Require distinct buses carrying all tie conductors"))
        end
        p.frequency_hz==f || push!(errors,Diagnostic(:frequency,id,"Tie frequency mismatch"))
        AIMORA.PhysicalParameters.identity_of(p)==p.signature ||
            push!(errors,Diagnostic(:stale_line,id,"Rebuild the changed tie"))
    end
    errors
end
