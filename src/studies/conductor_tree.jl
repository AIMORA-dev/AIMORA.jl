export ConductorTree, ConductorLoad, NeutralGround

const CONDUCTOR_TREE_CONTRACT = v"0.1.0"

"""One constant demand between two local conductors, in W and inductive var.

The current entering the first terminal is conj((P+jQ)/(Vphase−Vreturn)).
A delta is three independently named legs. Do not divide their powers by three.
"""
struct ConductorLoad
    id::String
    bus::String
    phase::Symbol
    return_conductor::Symbol
    p_w::Float64
    q_var::Float64
end

ConductorLoad(x::BusPhaseLoad) =
    ConductorLoad(x.load.id,x.bus,x.load.phase,:N,x.load.p_w,x.load.q_var)

"""Finite nonzero passive impedance in Ω from a receiving N to the 0 V earth reference.

The .terminal record reports current from N into this shunt and its absorbed VA.
Its power is included in total loss. The earth reference has no independent voltage.
"""
struct NeutralGround
    id::String
    bus::String
    z_ohm::ComplexF64
end

"""Energized radial nominal π feeder, one unreduced primitive per span.

Declare earth-referenced RMS source voltages and a solid 0 V source N. A child
span may carry any subset of its parent's phases, with or without the neutral.
Conductor labels identify physical connections regardless of local matrix order.
A missing wire is absent from that primitive, never a hidden Kron reduction.
Each receiving bus explicitly declares :isolated, :impedance or :absent for N.
Use .supply records on both named load conductors to recover the demand.
"""
struct ConductorTree{T}
    revision::String
    grid_id::String
    source_bus::String
    source_v::Dict{Symbol,ComplexF64}
    source_neutral::Symbol
    spans::Vector{FourWireSpan{T}}
    loads::Vector{ConductorLoad}
    grounds::Vector{NeutralGround}
end

ConductorTree(c::FourWireTree) = ConductorTree(c.revision,c.grid_id,c.source_bus,
    copy(c.source_v),c.source_neutral,deepcopy(c.spans),ConductorLoad.(c.loads),NeutralGround[])

signature(c::ConductorTree) = AIMORA.PhysicalParameters.digest((
    :conductor_tree,CONDUCTOR_TREE_CONTRACT,c.revision,c.grid_id,c.source_bus,
    sort!(collect(c.source_v);by=first),c.source_neutral,c.spans,c.loads,c.grounds))

function conductor_identities(c::ConductorTree)
    Set([c.grid_id,c.source_bus,[x.to_bus for x in c.spans]...,
        [string(x.line.id) for x in c.spans]...,[l.id for l in c.loads]...,
        [g.id for g in c.grounds]...])
end

valid_conductor_pair(leg,wires) = leg.phase in (:A,:B,:C) &&
    leg.phase != leg.return_conductor && leg.phase in wires && leg.return_conductor in wires

function validate_tree(c::ConductorTree; four_wire::Bool,transformers=())
    errors = Diagnostic[]
    issue(code,id,msg) = push!(errors,Diagnostic(code,id,msg))
    if isempty(c.spans) && isempty(transformers)
        issue(:missing_line,c.revision,"Require an energized span")
        return errors
    end
    buses = [x.to_bus for x in c.spans]
    append!(buses,(x.to_bus for x in transformers))
    if c.source_bus in buses || !allunique(buses)
        issue(:topology,c.revision,"Require exactly one incoming span per non-source bus")
        return errors
    end
    for x in c.spans
        x.line isa AIMORA.PhysicalParameters.Primitive ||
            issue(:invalid_line,x.to_bus,"Require a primitive conductor sample")
    end
    isempty(errors) || return errors
    ids = [c.grid_id,c.source_bus,buses...,[string(x.line.id) for x in c.spans]...,
        [l.id for l in c.loads]...,[g.id for g in c.grounds]...]
    append!(ids,(x.id for x in transformers))
    if !allunique(ids) || any(isempty ∘ strip,ids) || isempty(strip(c.revision))
        issue(:identity,c.revision,"Require unique bus and asset IDs and a revision")
    end
    parent = Dict(x.to_bus=>x.from_bus for x in c.spans)
    for x in transformers
        parent[x.to_bus] = x.from_bus
    end
    connected = Set([c.source_bus])
    for bus in buses
        path = Set{String}()
        while !(bus in connected)
            if bus in path || !haskey(parent,bus)
                issue(:topology,bus,"Cycle or missing connection to source")
                return errors
            end
            push!(path,bus)
            bus = parent[bus]
        end
        union!(connected,path)
    end

    abc = (:A,:B,:C)
    allowed = (:A,:B,:C,:N)
    source = collect(keys(c.source_v))
    if !issubset(source,allowed) || !any(in(abc),source) ||
            (four_wire && !issetequal(source,allowed))
        issue(:conductors,c.grid_id,"Invalid source conductor set")
    end
    if c.source_neutral !== :solid || !haskey(c.source_v,:N) || !iszero(c.source_v[:N])
        issue(:neutral,c.grid_id,"Require a solid 0 V source neutral")
    end
    all(k -> k === :N || (isfinite(abs(c.source_v[k])) && !iszero(c.source_v[k])),source) ||
        issue(:source,c.grid_id,"Require finite nonzero source phase voltages")

    wires = Dict(x.to_bus=>x.line.order for x in c.spans)
    wires[c.source_bus] = source
    for x in transformers
        wires[x.to_bus] = collect(allowed)
    end
    grounds = Set{String}()
    for g in c.grounds
        if !haskey(parent,g.bus) || g.bus in grounds
            issue(:ground_bus,g.id,"Require one declared grounding impedance per bonded receiving bus")
        end
        push!(grounds,g.bus)
        if !(isfinite(g.z_ohm) && real(g.z_ohm)>=0 && !iszero(g.z_ohm) &&
                isfinite(inv(g.z_ohm)) && !iszero(inv(g.z_ohm)))
            issue(:ground_impedance,g.id,"Require a finite, nonzero passive grounding impedance in ohms")
        end
    end
    frequency = isempty(c.spans) ? first(transformers).frequency_hz : first(c.spans).line.frequency_hz
    for x in transformers
        x.frequency_hz == frequency || issue(:frequency,x.id,"Transformer and line frequencies must agree")
        x.receiving_neutral === (x.to_bus in grounds ? :impedance : :solid) ||
            issue(:neutral,x.id,"Require a solid bond or a matching secondary grounding impedance")
        try
            connection = AIMORA.PhysicalParameters.winding_map(x)
            issubset(connection.order,wires[x.from_bus]) ||
                issue(:conductors,x.id,"Missing primary conductor")
        catch err
            err isa ArgumentError || rethrow()
            issue(:winding,x.id,sprint(showerror,err))
        end
    end
    for x in c.spans
        p = x.line
        id = string(p.id)
        p.frequency_hz == frequency || issue(:frequency,id,"All samples must have the same frequency")
        AIMORA.PhysicalParameters.identity_of(p) == p.signature ||
            issue(:stale_line,id,"Rebuild the changed primitive")
        if !allunique(p.order) || !any(in(abc),p.order) ||
                !issubset(p.order,wires[x.from_bus]) || !issubset(p.order,allowed) ||
                (four_wire && !issetequal(p.order,allowed))
            issue(:conductors,id,"Require actual conductors available at the sending bus")
        end
        bonded = x.to_bus in grounds
        expected = bonded ? :impedance : (:N in p.order ? :isolated : :absent)
        if x.receiving_neutral !== expected || (bonded && !(:N in p.order))
            issue(:neutral,id,"Neutral declaration must match the wires and grounding impedance")
        end
    end
    for l in c.loads
        if !haskey(parent,l.bus)
            issue(:load_bus,l.id,"Require a non-source bus")
        elseif !(valid_conductor_pair(l,wires[l.bus]) &&
                isfinite(l.p_w) && l.p_w>=0 && isfinite(l.q_var))
            issue(:load,l.id,"Require a phase and distinct local return, finite demand and nonnegative W")
        end
    end
    return errors
end
