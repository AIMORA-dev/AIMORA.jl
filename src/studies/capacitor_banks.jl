export CapacitorLeg, CapacitorBank, ShuntTree, switch_bank

const SHUNT_TREE_CONTRACT = v"0.1.0"

"""One ideal capacitor connected across two local conductors, in farads.

Two id.terminal records report RMS voltage and signed inward current on each
conductor. Their combined VA is −jωC|Vphase−Vreturn|² when connected.
"""
struct CapacitorLeg
    id::String
    phase::Symbol
    return_conductor::Symbol
    capacitance_f::Float64
    function CapacitorLeg(id::AbstractString,phase::Symbol,ret::Symbol,value::Real)
        value isa Bool && throw(ArgumentError("Require capacitance in farads"))
        new(id,phase,ret,value)
    end
end

"""One bank at a receiving bus. :fixed is permanently connected. :open and
:closed describe one explicitly switched group, with no automatic controller.
Every leg keeps its terminal identity and local voltages in the open state.
"""
struct CapacitorBank
    id::String
    bus::String
    state::Symbol
    legs::Vector{CapacitorLeg}
end

"""Return a switched bank for a new power flow without mutating the prior state."""
function switch_bank(bank::CapacitorBank,closed::Bool)
    bank.state in (:open,:closed) || throw(ArgumentError("Require a switchable capacitor bank"))
    CapacitorBank(bank.id,bank.bus,closed ? :closed : :open,copy(bank.legs))
end

"""Radial conductor snapshot with ideal capacitor banks and PQ or ZIP demand.

Use the primitive frequency for every capacitor. Signed capacitor var is
separate from line and ground loss. Switching is a new static operating point.
"""
struct ShuntTree{T<:Union{ConductorTree,ZIPTree}}
    feeder::T
    banks::Vector{CapacitorBank}
end

network_case(c::ShuntTree) = network_case(c.feeder)
signature(c::ShuntTree) = AIMORA.PhysicalParameters.digest((
    :shunt_tree,SHUNT_TREE_CONTRACT,signature(c.feeder),c.banks))

function validate_case(c::ShuntTree)
    errors = validate_case(c.feeder)
    isempty(errors) || return errors
    tree = network_case(c)
    wires = Dict(x.to_bus=>x.line.order for x in tree.spans)
    ids = conductor_identities(tree)
    function register(id)
        if isempty(strip(id)) || id in ids
            push!(errors,Diagnostic(:identity,id,"Require distinct nonempty asset and leg IDs"))
        end
        push!(ids,id)
    end
    frequency = first(tree.spans).line.frequency_hz
    for bank in c.banks
        register(bank.id)
        bank.state in (:fixed,:open,:closed) ||
            push!(errors,Diagnostic(:bank_state,bank.id,"Declare :fixed, :open or :closed"))
        isempty(bank.legs) && push!(errors,Diagnostic(:bank_legs,bank.id,"Require a capacitor leg"))
        if !haskey(wires,bank.bus)
            push!(errors,Diagnostic(:bank_bus,bank.id,"Require a receiving bus"))
            continue
        end
        available = wires[bank.bus]
        for leg in bank.legs
            register(leg.id)
            if !valid_conductor_pair(leg,available)
                push!(errors,Diagnostic(:bank_conductors,leg.id,"Require a phase and distinct local return"))
            end
            try
                AIMORA.PhysicalParameters.capacitive_susceptance(frequency,leg.capacitance_f)
            catch e
                e isa ArgumentError || rethrow()
                push!(errors,Diagnostic(:capacitance,leg.id,"Require positive farads and finite positive susceptance"))
            end
        end
    end
    errors
end

function conductor_identities(c::ShuntTree)
    ids = conductor_identities(c.feeder)
    for bank in c.banks
        push!(ids,bank.id)
        union!(ids,(l.id for l in bank.legs))
    end
    ids
end
