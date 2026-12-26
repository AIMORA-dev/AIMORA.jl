export FixedTap, RegulatorBank, RegulatedTree

const REGULATOR_TREE_CONTRACT = v"0.1.0"

"""One phase with a fixed, in-phase output/input LN voltage ratio.

Declare :boost above 1, :buck below 1 or :unity at 1. The polarity checks
the direction of the series winding. The ratio is already the net ratio.
"""
struct FixedTap
    phase::Symbol
    ratio::Float64
    polarity::Symbol
    function FixedTap(phase::Symbol,ratio::Real,polarity::Symbol)
        ratio isa Bool && throw(ArgumentError("Require a numeric LN ratio"))
        new(phase,ratio,polarity)
    end
end

tap_polarity(a) = a==1 ? :unity : a>1 ? :boost : :buck

"""Ideal fixed phase-neutral bank ahead of the sending shunt of one span.

The span's original sending bus feeds the bank. Its dedicated output_bus
joins bank.to to span.from on all wires, with the same physical neutral and
no extra bond. Declare every phase, including any at unity. Both bank ends
use inward RMS currents. This ideal connection has zero loss and no leakage,
excitation, phase shift, thermal or automatic control model.
"""
struct RegulatorBank
    id::String
    output_bus::String
    span::Symbol
    taps::Vector{FixedTap}
end

"""A fixed operating point. Each tap change requires a new solve."""
struct RegulatedTree{T<:Union{ConductorTree,ZIPTree,ShuntTree,GenerationTree}}
    feeder::T
    regulators::Vector{RegulatorBank}
end

network_case(c::RegulatedTree) = network_case(c.feeder)
signature(c::RegulatedTree) = AIMORA.PhysicalParameters.digest((
    :regulator_tree,REGULATOR_TREE_CONTRACT,signature(c.feeder),c.regulators))

function validate_case(c::RegulatedTree)
    errors = validate_case(c.feeder)
    isempty(errors) || return errors
    isempty(winding_devices(c.feeder)) || return [Diagnostic(:regulator_winding,
        network_case(c).revision,"Regulator placement on a transformer feeder is unsupported")]
    ids = conductor_identities(c.feeder)
    spans = Dict(x.line.id=>x.line.order for x in network_case(c).spans)
    for bank in c.regulators
        for id in (bank.id,bank.output_bus)
            if isempty(strip(id)) || id in ids
                push!(errors,Diagnostic(:identity,id,"Require distinct regulator and output bus IDs"))
            end
            push!(ids,id)
        end
        order = pop!(spans,bank.span,nothing)
        if isnothing(order)
            push!(errors,Diagnostic(:regulator_span,bank.id,"Require a distinct energized span per regulator"))
            continue
        end
        try
            AIMORA.PhysicalParameters.regulator_map(order,bank.taps)
        catch err
            err isa ArgumentError || rethrow()
            push!(errors,Diagnostic(:regulator_taps,bank.id,sprint(showerror,err)))
        end
    end
    errors
end
