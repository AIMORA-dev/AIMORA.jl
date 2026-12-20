export ConductorRating, LegBase, ConductorLoading, LegDrop, SpanFlow, LoadingReport,
       conductor_loading, current_loading

"""Declared RMS ampacity in A for both ends of one physical conductor."""
struct ConductorRating
    span::Symbol
    conductor::Symbol
    ampacity_a::Float64
    function ConductorRating(span::Symbol,conductor::Symbol,a::Real)
        !(a isa Bool) && positive(Float64(a)) || throw(ArgumentError("Require positive finite ampacity in A"))
        new(span,conductor,a)
    end
end

"""Nominal RMS V for a local phase-neutral or phase-phase pair on a span."""
struct LegBase
    span::Symbol
    phase::Symbol
    return_conductor::Symbol
    nominal_v::Float64
    function LegBase(span::Symbol,phase::Symbol,ret::Symbol,v::Real)
        !(v isa Bool) && positive(Float64(v)) || throw(ArgumentError("Require positive finite nominal V"))
        new(span,phase,ret,v)
    end
end

"""Inward phasors including shunt current. Drop is the complex from minus to
voltage referred to earth. A missing ampacity leaves both percentages unknown.
"""
struct ConductorLoading
    span::Symbol
    conductor::Symbol
    from::ConductorTerminal
    to::ConductorTerminal
    drop_v::ComplexF64
    ampacity_a::Union{Nothing,Float64}
    from_percent::Union{Nothing,Float64}
    to_percent::Union{Nothing,Float64}
end

"""Local RMS leg voltages in AN, BN, CN, AB, BC or CA orientation.
Magnitude drop is |Ufrom| − |Uto|, negative for voltage rise. Its percentage
uses only the given nominal leg voltage, irrespective of phase-pair orientation.
"""
struct LegDrop
    span::Symbol
    phase::Symbol
    return_conductor::Symbol
    from_v::ComplexF64
    to_v::ComplexF64
    drop_v::ComplexF64
    magnitude_drop_v::Float64
    nominal_v::Union{Nothing,Float64}
    drop_percent::Union{Nothing,Float64}
end

"""Total inward complex power at each span end. Negative real from power
denotes reverse delivery upstream. Both ends can supply losses.
"""
struct SpanFlow
    span::Symbol
    from_va::ComplexF64
    to_va::ComplexF64
    reverse_delivery::Bool
end

"""Maximum loading is over rated ends only. Incomplete ratings or voltage
bases are signalled separately. This report does not enforce a thermal limit.
"""
struct LoadingReport
    signature::String
    conductors::Vector{ConductorLoading}
    legs::Vector{LegDrop}
    spans::Vector{SpanFlow}
    limiting::Union{Nothing,ConductorTerminal}
    maximum_percent::Union{Nothing,Float64}
    ratings_complete::Bool
    bases_complete::Bool
    output_digest::String
end

const LEG_PAIRS = ((:A,:N),(:B,:N),(:C,:N),(:A,:B),(:B,:C),(:C,:A))

function leg_key(span,phase,ret)
    (phase,ret) in LEG_PAIRS && return (span,phase,ret)
    phase !== :N && (ret,phase) in LEG_PAIRS && return (span,ret,phase)
    throw(ArgumentError("Invalid conductor pair on $span"))
end

loading_signature(r,ratings,bases) = output_identity((:conductor_loading,r.output_digest,ratings,bases))

"""Check the binding to the operating point, ratings, voltage bases and all report rows."""
function current_loading(c::SpanStudyInput,r::FourWireResult,ratings::Vector{ConductorRating},
                         bases::Vector{LegBase},report::LoadingReport)
    current_result(c,r) && report.signature == loading_signature(r,ratings,bases) &&
        report.output_digest == output_identity((report.signature,report.conductors,report.legs,
            report.spans,report.limiting,report.maximum_percent,report.ratings_complete,report.bases_complete))
end

function loading_percent(value,base)
    isnothing(base) && return nothing
    x = (value/base)*100
    isfinite(x) && (iszero(x)==iszero(value)) ||
        throw(ArgumentError("Unrepresentable percentage for declared base"))
    x
end

"""Report loading and voltage drop from an intact solved conductor case.

Supply explicit vectors, possibly empty. Missing entries retain raw phasors
and give nothing for the corresponding percentage. Each rating or base must
match exactly one span and conductor or pair. Equal maxima prefer the first
span in input order, then primitive order, then the from end.
"""
function conductor_loading(c::SpanStudyInput,r::FourWireResult,
                           ratings::Vector{ConductorRating},bases::Vector{LegBase})
    current_result(c,r) || throw(ArgumentError("Require a current converged conductor result"))
    network = network_case(c)
    tree = network isa ConductorCase ? as_tree(network) : network
    limits = Dict((a.span,a.conductor)=>a.ampacity_a for a in ratings)
    nominal = Dict(leg_key(b.span,b.phase,b.return_conductor)=>b.nominal_v for b in bases)
    length(limits)==length(ratings) && length(nominal)==length(bases) ||
        throw(ArgumentError("Duplicate conductor rating or leg base"))
    terminals = Dict((t.id,t.conductor)=>t for t in r.terminals)
    length(terminals)==length(r.terminals) || throw(ArgumentError("Repeated terminal"))
    conductors,legs,flows = ConductorLoading[],LegDrop[],SpanFlow[]
    limiting = maximum_percent = nothing
    outlets = c isa RegulatedTree ? Dict(b.span=>b.output_bus for b in c.regulators) : Dict{Symbol,String}()
    ties = c isa MeshedFeeder ? c.ties : ()
    for span in Iterators.flatten((tree.spans,ties))
        id = span.line.id
        function terminal(side,key)
            bus = side===:from ? get(outlets,id,span.from_bus) : span.to_bus
            t = get(terminals,(string(id,".",side),key),nothing)
            !isnothing(t) && t.bus==bus && all(isfinite,(t.voltage_v,t.current_a,t.power_va)) ||
                throw(ArgumentError("Invalid terminal on $id at $bus for $key"))
            t
        end
        sf = st = zero(ComplexF64)
        for key in span.line.order
            a,b = terminal(:from,key),terminal(:to,key)
            limit = pop!(limits,(id,key),nothing)
            pf = loading_percent(abs(a.current_a),limit)
            pt = loading_percent(abs(b.current_a),limit)
            for (t,p) in ((a,pf),(b,pt))
                if !isnothing(p) && (isnothing(maximum_percent) || p>maximum_percent)
                    limiting,maximum_percent = t,p
                end
            end
            drop = a.voltage_v-b.voltage_v
            isfinite(drop) || throw(ArgumentError("Invalid conductor voltage drop"))
            push!(conductors,ConductorLoading(id,key,a,b,drop,limit,pf,pt))
            sf += a.power_va
            st += b.power_va
        end
        all(isfinite,(sf,st)) || throw(ArgumentError("Invalid span power"))
        push!(flows,SpanFlow(id,sf,st,real(sf)<0))
        for (k,h) in LEG_PAIRS
            k in span.line.order && h in span.line.order || continue
            base = pop!(nominal,(id,k,h),nothing)
            u = terminal(:from,k).voltage_v-terminal(:from,h).voltage_v
            v = terminal(:to,k).voltage_v-terminal(:to,h).voltage_v
            delta = abs(u)-abs(v)
            all(isfinite,(u,v,u-v,delta)) || throw(ArgumentError("Invalid leg voltage"))
            push!(legs,LegDrop(id,k,h,u,v,u-v,delta,base,loading_percent(delta,base)))
        end
    end
    isempty(limits) && isempty(nominal) || throw(ArgumentError("Unmatched rating or voltage base"))
    data = (loading_signature(r,ratings,bases),conductors,legs,flows,limiting,maximum_percent,
            length(ratings)==length(conductors),length(bases)==length(legs))
    LoadingReport(data...,output_identity(data))
end
