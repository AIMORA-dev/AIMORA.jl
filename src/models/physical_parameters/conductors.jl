import ..CoupledLineFitting
"""One unreduced exp(+jωt) conductor sample. Earth reference, SI per metre."""
struct Primitive
    id::Symbol
    kind::Symbol
    order::Vector{Symbol}
    length_m::Float64
    frequency_hz::Float64
    z::Matrix{ComplexF64}
    y::Matrix{ComplexF64}
    potential::Matrix{Float64}
    source::String
    signature::String
end
identity_of(p) = digest((VERSION_ID,p.id,p.kind,p.order,p.length_m,p.frequency_hz,p.z,p.y,p.potential,p.source))

function primitive(id,kind,order,length_m,frequency,z,y,potential,source)
    n = length(order)
    n > 0 && allunique(order) && all(x -> x isa Symbol && !isempty(string(x)),order) ||
        throw(ArgumentError("unique conductor IDs required"))
    !isempty(strip(source)) && !isempty(string(id)) || throw(ArgumentError("missing source"))
    for m in (z,y,potential)
        size(m)==(n,n) && all(isfinite,m) && isapprox(m,transpose(m);rtol=1e-12) ||
            throw(ArgumentError("invalid reciprocal primitive matrix"))
        eigmin(Hermitian((m+m')/2)) >= -64eps(Float64)*opnorm(real(m),Inf) ||
            throw(ArgumentError("negative dissipation or potential"))
    end
    isposdef(Symmetric(potential)) || throw(ArgumentError("invalid electrostatic potential"))
    for m in (imag(z),imag(y))
        eigmin(Symmetric(m)) >= -64eps(Float64)*opnorm(m,Inf) ||
            throw(ArgumentError("invalid inductive or capacitive energy"))
    end
    isapprox(potential*(imag(y)/(2pi*positive(frequency))),I;rtol=1e-10) ||
        throw(ArgumentError("inconsistent electrostatic admittance"))
    args = (id,kind,collect(order),Float64(positive(length_m)),Float64(positive(frequency)),
        ComplexF64.(z),ComplexF64.(y),Float64.(potential),String(source))
    Primitive(args...,digest((VERSION_ID,args...)))
end

function rlgc(p::Primitive)
    identity_of(p)==p.signature || throw(ArgumentError("changed primitive"))
    w = 2pi*p.frequency_hz
    (r=real(p.z),l=imag(p.z)/w,g=real(p.y),c=imag(p.y)/w)
end

"""Uniform segment only. Preserve sending then receiving conductor order for EMT preparation."""
function terminal_response(samples::Vector{Primitive},reference_impedance_ohm)
    isempty(samples) && throw(ArgumentError("no samples"))
    p = first(samples)
    all(q -> identity_of(q)==q.signature && q.id==p.id && q.kind==p.kind &&
        q.order==p.order && q.length_m==p.length_m && q.source==p.source,samples) ||
        throw(ArgumentError("inconsistent segment or mutated matrices"))
    CoupledLineFitting.coupled_line_terminal_response(
        [q.frequency_hz for q in samples],[q.z for q in samples],[q.y for q in samples],
        p.length_m;phase_order=p.order,reference_impedance_ohm,
        source_signature_sha256=digest([q.signature for q in samples]),segment_id=p.id,
        segment_kind=p.kind)
end

"""Explicit ABC sequence basis [0,+,-]. Retain off-diagonal coupling."""
function sequences(p::Primitive)
    rlgc(p)
    p.order==[:A,:B,:C] || throw(ArgumentError("requires explicit ABC without other conductors"))
    a = cis(2pi/3)
    t = ComplexF64[1 1 1;1 a^2 a;1 a a^2]
    (z=t\(p.z*t), y=t\(p.y*t), transform=t, source=p.signature)
end

"""Eliminate conductors only for a prescribed zero longitudinal voltage drop.
Shunt/bond network and finite earth connections must be solved separately."""
function zero_drop_series(p::Primitive, eliminated; assumption)
    rlgc(p)
    assumption === :zero_longitudinal_voltage || throw(ArgumentError("unsupported bond constraint"))
    drop = collect(eliminated)
    allunique(drop) && !isempty(drop) && issubset(drop,p.order) && length(drop)<length(p.order) ||
        throw(ArgumentError("invalid elimination"))
    d = findall(in(drop),p.order)
    k = setdiff(eachindex(p.order),d)
    cond(p.z[d,d]) < 1/sqrt(eps()) || throw(ArgumentError("ill-conditioned reduction"))
    back = -(p.z[d,d]\p.z[d,k])
    (z=p.z[k,k]+p.z[k,d]*back, eliminated=p.order[d], retained=p.order[k],
        eliminated_currents=back,assumption=assumption,source=p.signature)
end

"""Nominal pi terminal currents in amperes into the line. No implicit neutral bond."""
function pi_currents(p::Primitive, order, from_v, to_v)
    rlgc(p)
    n = length(p.order)
    order==p.order && all(v -> v isa AbstractVector && length(v)==n && all(isfinite,v),
        (from_v,to_v)) || throw(ArgumentError("conductor identities or voltages invalid"))
    cond(p.z)<1/sqrt(eps()) || throw(ArgumentError("ill-conditioned series matrix"))
    i = p.z\((from_v-to_v)/p.length_m)
    a = i + p.y*from_v*(p.length_m/2)
    b = -i + p.y*to_v*(p.length_m/2)
    all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("invalid terminal currents"))
    (sending=a,receiving=b,series=i,loss_va=dot(a,from_v)+dot(b,to_v),source=p.signature)
end
