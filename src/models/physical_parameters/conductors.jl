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
    fields = Tuple{fieldtypes(Primitive)[1:9]...}
    args = convert(fields, (id,kind,collect(order),Float64(positive(length_m)),Float64(positive(frequency)),
        ComplexF64.(z),ComplexF64.(y),Float64.(potential),String(source)))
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

# Columns synthesize zero, positive and negative sequences in ABC order.
function abc_basis()
    a = cis(2pi/3)
    ComplexF64[1 1 1;1 a^2 a;1 a a^2]
end

"""Explicit ABC sequence basis [0,+,-]. Retain off-diagonal coupling."""
function sequences(p::Primitive)
    rlgc(p)
    p.order==[:A,:B,:C] || throw(ArgumentError("requires explicit ABC without other conductors"))
    t = abc_basis()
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

"""Voltage map T for an ideal fixed regulator in the supplied wire order.

Vout = T Vin, with Vout[k] − Vout[N] = a[k](Vin[k] − Vin[N]).
For currents inward at both ports, Iin = −T' Iout. Each row sums to one,
so input and output share the neutral potential, conserve current and
exchange zero net complex power. No earth connection is introduced.
"""
function regulator_map(order::AbstractVector{Symbol},taps::AbstractVector{PF.FixedTap})
    n = findfirst(==(:N),order)
    phases = filter(!=(:N),order)
    !isnothing(n) && !isempty(phases) && allunique(order) && issubset(phases,(:A,:B,:C)) ||
        throw(ArgumentError("Require distinct phases and a physical neutral"))
    length(taps)==length(phases) && issetequal((t.phase for t in taps),phases) ||
        throw(ArgumentError("Declare one fixed ratio per phase"))
    t = Matrix{Float64}(I,length(order),length(order))
    for tap in taps
        a = tap.ratio
        isfinite(a) && a>0 && isfinite(inv(a)) &&
            tap.polarity === PF.tap_polarity(a) ||
            throw(ArgumentError("Require a finite positive LN ratio and matching polarity"))
        i = findfirst(==(tap.phase),order)
        t[i,i],t[i,n] = a,1-a
    end
    cond(t) < inv(sqrt(eps())) || throw(ArgumentError("Ill-conditioned regulator map"))
    t
end

"""Return the primary terminal order and no-load transfer to the secondary
line-to-neutral coil voltages. The transpose maps delivered coil currents
back to inward primary terminal currents. The delta coil pairs are AB, BC, CA
for clock 11 and AC, BA, CB for clock 1 under positive ABC rotation.
"""
function winding_map(t::PF.PhaseTransformer)
    ratio = positive(t.secondary_v_ll)/positive(t.primary_v_ll)
    positive(t.frequency_hz)
    z = t.leakage_ohm
    size(z)==(3,3) && all(isfinite,z) && issymmetric(z) &&
        isposdef(Symmetric(real(z))) && eigmin(Symmetric(imag(z))) >= 0 &&
        cond(z)<1/sqrt(eps()) || throw(ArgumentError(
            "Require a reciprocal, dissipative and inductive ABC leakage matrix"))
    group = t.vector_group
    wye = group === :YNyn0
    wye || group in (:Dyn11,:Dyn1) || throw(ArgumentError("Unsupported vector group"))
    order = wye ? [:A,:B,:C,:N] : [:A,:B,:C]
    turns = positive(wye ? ratio : ratio/sqrt(3))
    map = zeros(3,length(order))
    for k in 1:3
        ret = wye ? 4 : mod1(k+(group === :Dyn11 ? 1 : -1),3)
        map[k,k] = turns
        map[k,ret] = -turns
    end
    (;order,map)
end

"""A reciprocal passive multiport at one frequency. Pin order follows the
rows and columns in siemens. Voltages reference earth and currents enter the
device. The matrix includes the declared fixed operating setting. No automatic
tap changes, geometry, hidden neutral reduction or frequency extrapolation."""
struct TerminalAdmittance
    id::String
    frequency_hz::Float64
    pins::Vector{Tuple{String,Symbol}}
    y_s::Matrix{ComplexF64}
    source::String
    signature::String
end
identity_of(p::TerminalAdmittance)=digest((VERSION_ID,:terminal_admittance,
    p.id,p.frequency_hz,p.pins,p.y_s,p.source))

function check_admittance(p::TerminalAdmittance)
    identity_of(p)==p.signature || throw(ArgumentError("Changed terminal data"))
    y=p.y_s
    n=length(p.pins)
    n>0 && size(y)==(n,n) && all(isfinite,y) && isfinite(p.frequency_hz) &&
        p.frequency_hz>0 && !isempty(strip(p.id)) && !isempty(strip(p.source)) &&
        all(k->!isempty(strip(first(k))) && last(k) in (:A,:B,:C,:N,:earth),p.pins) ||
        throw(ArgumentError("Require SI terminal data, ordered pins and source"))
    # Check reciprocity and the dissipative Hermitian part. Retain the
    # supplied coefficients, including roundoff, for terminal evaluation.
    scale=opnorm(y,Inf)
    isfinite(scale) && opnorm(y-transpose(y),Inf)<=128eps()*scale ||
        throw(ArgumentError("Nonreciprocal terminal data"))
    h=y/2+y'/2
    g=opnorm(h,Inf)
    isfinite(g) && eigmin(Hermitian(h))>=-128eps()*g ||
        throw(ArgumentError("Active terminal data"))
    p
end
function terminal_admittance(id,frequency,pins,y,source)
    fields=(String(id),Float64(positive(frequency)),Tuple{String,Symbol}[pins...],
        Matrix{ComplexF64}(y),String(source))
    check_admittance(TerminalAdmittance(fields...,digest((VERSION_ID,:terminal_admittance,fields...))))
end
