export TerminalNetwork, VoltageBand, band_power
const TERMINAL_NETWORK_CONTRACT=v"0.1.0"

"""Explicit breakpoints in per-unit leg voltage. Below low, the nominal
impedance applies. Interpolate current magnitude coefficients up to the
nominal ZIP range [minimum,maximum]. Above maximum, hold the impedance
at that boundary. The voltage law is continuous at all three breakpoints."""
struct VoltageBand
    low::Float64
    minimum::Float64
    maximum::Float64
    function VoltageBand(a::Real,b::Real,c::Real)
        lo,mn,mx=Float64.((a,b,c))
        !any(x->x isa Bool,(a,b,c)) && 0<lo<mn<=1<=mx && isfinite(mx) ||
            throw(ArgumentError("Require finite ordered voltage breakpoints around 1 pu"))
        new(lo,mn,mx)
    end
end

function band_power(l::ConductorLoad,f::ZIPProfile,b::VoltageBand,v::Real)
    v isa Bool && throw(ArgumentError("Require RMS voltage"))
    positive(f.nominal_v) && nonnegative(v) || throw(ArgumentError("Invalid leg voltage"))
    x=v/f.nominal_v
    b.minimum<=x<=b.maximum && return zip_power(l,f,v)
    s=zip_components(l,f)
    nominal=s.z+s.i+s.p
    result=if x<=b.low
        nominal*x^2
    elseif x<b.minimum
        a=b.minimum
        start=nominal*b.low
        stop=s.z*a+s.i+s.p/a
        x*(start+(stop-start)*((x-b.low)/(a-b.low)))
    else
        a=b.maximum
        (s.z+s.i/a+s.p/a^2)*x^2
    end
    isfinite(result) || throw(ArgumentError("Unrepresentable voltage-dependent demand"))
    result
end

"""Single fixed bus and explicit passive multiports with voltage-dependent loads.

Every non-earth pin names a local conductor. :earth denotes the common
ideal zero-potential node, distinct from an explicit neutral :N. The source
bus prescribes the given RMS phase voltages. Represent a finite source
impedance by a separate multiport between that bus and the circuit.
Pin records use device ID followed by a dot and the one-based pin index.
Load records use .supply on both conductors. The .terminal grid records
carry negative real power during delivery. loss_va sums net complex power
into all passive multiports, including shunts and source impedance.
"""
struct TerminalNetwork{T}
    revision::String
    grid_id::String
    source_bus::String
    source_v::Dict{Symbol,ComplexF64}
    elements::Vector{T}
    loads::Vector{ConductorLoad}
    profiles::Vector{ZIPProfile}
    band::VoltageBand
end
signature(c::TerminalNetwork)=AIMORA.PhysicalParameters.digest((
    :terminal_network,TERMINAL_NETWORK_CONTRACT,c.revision,c.grid_id,c.source_bus,
    sort!(collect(c.source_v);by=first),c.elements,c.loads,c.profiles,c.band))

function validate_case(c::TerminalNetwork)
    errors=Diagnostic[]
    issue(id,msg)=push!(errors,Diagnostic(:terminal_data,id,msg))
    ids=Set([c.grid_id])
    if any(isempty∘strip,(c.revision,c.grid_id,c.source_bus)) || isempty(c.source_v) ||
        !all(k in (:A,:B,:C,:N) && isfinite(abs(v)) && (k===:N ? iszero(v) : !iszero(v))
            for (k,v) in c.source_v) || !any(k->k!==:N,keys(c.source_v))
        issue(c.grid_id,"Require a finite energized fixed bus")
    end
    isempty(c.elements) && issue(c.grid_id,"Missing passive circuit")
    pins=Set{Tuple{String,Symbol}}()
    freq=nothing
    for p in c.elements
        if !(p isa AIMORA.PhysicalParameters.TerminalAdmittance)
            issue(c.grid_id,"Require terminal admittances")
            continue
        end
        try
            AIMORA.PhysicalParameters.check_admittance(p)
        catch err
            err isa ArgumentError || rethrow()
            issue(p.id,string(err))
        end
        isnothing(freq) && (freq=p.frequency_hz)
        freq==p.frequency_hz || issue(p.id,"Mixed frequencies")
        p.id in ids && issue(p.id,"Repeated device")
        push!(ids,p.id)
        union!(pins,p.pins)
    end
    Set(k for (bus,k) in pins if bus==c.source_bus && k!==:earth)==Set(keys(c.source_v)) ||
        issue(c.grid_id,"Source pins differ from voltage declarations")
    byid=Dict(f.load_id=>f for f in c.profiles)
    length(byid)==length(c.profiles)==length(c.loads) || issue(c.grid_id,"Require one profile per load")
    for l in c.loads
        if isempty(strip(l.id)) || l.id in ids || l.bus==c.source_bus ||
            l.phase ∉ (:A,:B,:C) || l.phase==l.return_conductor ||
            !((l.bus,l.phase) in pins) ||
            !(l.return_conductor===:earth || (l.bus,l.return_conductor) in pins) ||
            !nonnegative(l.p_w) || !isfinite(l.q_var) || !haskey(byid,l.id)
            issue(l.id,"Check load identity, connections, demand and voltage law")
        else
            error=zip_diagnostic(byid[l.id])
            isnothing(error) || push!(errors,error)
        end
        push!(ids,l.id)
    end
    errors
end
