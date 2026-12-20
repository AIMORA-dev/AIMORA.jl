export BusUnbalance, voltage_unbalance, current_unbalance

"""Fundamental earth-referenced RMS voltage components at one bus.

Phase order is always ABC, independent of primitive or terminal order.
Positive sequence is A, B lagging A by 120°, C leading A by 120°.
Missing phases are never synthesized. The ratio is unavailable when the
positive component does not resolve above the numerical cancellation floor.
"""
struct BusUnbalance
    bus::String
    phase_order::NTuple{3,Symbol}
    positive_v::Union{Nothing,ComplexF64}
    negative_v::Union{Nothing,ComplexF64}
    vuf_percent::Union{Nothing,Float64}
    status::Symbol
    result_digest::String
end

function bus_unbalance(bus,voltages,basis,digest)
    order=(:A,:B,:C)
    row(pos,neg,ratio,status)=BusUnbalance(bus,order,pos,neg,ratio,status,digest)
    all(k->haskey(voltages,k),order) || return row(nothing,nothing,nothing,:missing_phase)
    abc=ComplexF64[voltages[k] for k in order]
    scale=maximum(abs,abc)
    iszero(scale) && return row(0im,0im,nothing,:unresolved_positive)
    isfinite(scale) || return row(nothing,nothing,nothing,:unrepresentable)
    # Normalize before adding to avoid overflow. Reject a lost component
    # rather than returning a spurious zero or an infinite percentage.
    components=basis'*(abc./scale)./3
    a,b=components[2],components[3]
    pos,neg=a*scale,b*scale
    if !(isfinite(pos) && isfinite(neg) && iszero(pos)==iszero(a) && iszero(neg)==iszero(b))
        return row(nothing,nothing,nothing,:unrepresentable)
    end
    abs(a)<=64eps(Float64) && return row(pos,neg,nothing,:unresolved_positive)
    ratio=100*abs(b)/abs(a)
    isfinite(ratio) && (iszero(ratio)==iszero(b)) ||
        return row(pos,neg,nothing,:unrepresentable)
    row(pos,neg,ratio,:available)
end

"""Report 100|V₂|/|V₁| at every bus sorted by bus identity.

Uses all three ABC phase voltages, with or without a neutral. A common
voltage shift contributes zero sequence only. A positive component at or below
64 machine epsilons times the largest phase magnitude gives no percentage.
This is a numerical guard, not an instrument accuracy or compliance limit.
Use settled_feeder or dispatched_feeder and the corresponding result point
for a controlled study.
"""
function voltage_unbalance(c::ConductorStudyInput,r::FourWireResult)
    current_result(c,r) || throw(ArgumentError("Require a current conductor operating point"))
    bybus=Dict{String,Dict{Symbol,ComplexF64}}()
    for t in r.terminals
        v=get!(Dict{Symbol,ComplexF64},bybus,t.bus)
        isfinite(t.voltage_v) && get!(v,t.conductor,t.voltage_v)==t.voltage_v ||
            throw(ArgumentError("Inconsistent terminal potential at $(t.bus)"))
    end
    basis=AIMORA.PhysicalParameters.abc_basis()
    [bus_unbalance(bus,bybus[bus],basis,r.output_digest) for bus in sort!(collect(keys(bybus)))]
end

"""Reject a stale operating point or a changed, missing or reordered bus row."""
function current_unbalance(c::ConductorStudyInput,r::FourWireResult,rows::Vector{BusUnbalance})
    current_result(c,r) && isequal(rows,voltage_unbalance(c,r))
end
