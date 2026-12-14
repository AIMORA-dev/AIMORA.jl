# Outward projected rows for a positive-capacitance, connected VSC sector.
# The assembled KCL determines the affine operator and forcing augmentation.
struct _VSCAffineInterval
    lo::BigFloat
    hi::BigFloat
end
_VSCAffineInterval(v::Real)=_VSCAffineInterval(BigFloat(v),BigFloat(v))
Base.convert(::Type{_VSCAffineInterval},v::Real)=_VSCAffineInterval(v)
Base.zero(::Type{_VSCAffineInterval})=_VSCAffineInterval(0)
Base.zero(::_VSCAffineInterval)=zero(_VSCAffineInterval)
Base.one(::Type{_VSCAffineInterval})=_VSCAffineInterval(1)
Base.one(::_VSCAffineInterval)=one(_VSCAffineInterval)
_vsc_affine_bounds(lo,hi)=_VSCAffineInterval(prevfloat(lo),nextfloat(hi))
_vsc_absmax(v::_VSCAffineInterval)=max(abs(v.lo),abs(v.hi))

Base.:+(a::_VSCAffineInterval,b::_VSCAffineInterval)=_vsc_affine_bounds(a.lo+b.lo,a.hi+b.hi)
Base.:-(a::_VSCAffineInterval,b::_VSCAffineInterval)=_vsc_affine_bounds(a.lo-b.hi,a.hi-b.lo)
# A one-sided operand fixes the extreme product endpoints by monotonicity.
function Base.:*(a::_VSCAffineInterval,b::_VSCAffineInterval)
    if a.lo>=0
        if b.lo>=0
            lo,hi=a.lo*b.lo,a.hi*b.hi
        elseif b.hi<=0
            lo,hi=a.hi*b.lo,a.lo*b.hi
        else
            lo,hi=a.hi*b.lo,a.hi*b.hi
        end
    elseif a.hi<=0
        if b.lo>=0
            lo,hi=a.lo*b.hi,a.hi*b.lo
        elseif b.hi<=0
            lo,hi=a.hi*b.hi,a.lo*b.lo
        else
            lo,hi=a.lo*b.hi,a.lo*b.lo
        end
    elseif b.lo>=0
        lo,hi=a.lo*b.hi,a.hi*b.hi
    elseif b.hi<=0
        lo,hi=a.hi*b.lo,a.lo*b.lo
    else
        lo,hi=min(a.lo*b.hi,a.hi*b.lo),max(a.lo*b.lo,a.hi*b.hi)
    end
    return _vsc_affine_bounds(lo,hi)
end
function Base.:/(a::_VSCAffineInterval,b::_VSCAffineInterval)
    (b.lo>0 || b.hi<0) || throw(ArgumentError("affine VSC interval contains a singular divisor"))
    return a*_vsc_affine_bounds(inv(b.hi),inv(b.lo))
end
for op in (:+,:-,:*,:/)
    @eval Base.$op(a::_VSCAffineInterval,b::Real)=Base.$op(a,_VSCAffineInterval(b))
    @eval Base.$op(a::Real,b::_VSCAffineInterval)=Base.$op(_VSCAffineInterval(a),b)
end

function _vsc_affine_trig(f,v)
    mid=v.lo+(v.hi-v.lo)/2
    radius=nextfloat(max(mid-v.lo,v.hi-mid))
    value=f(mid)
    return _vsc_affine_bounds(prevfloat(value)-radius,nextfloat(value)+radius)
end

function _vsc_affine_matvec(a,x)
    return [sum(a[i,j]*x[j] for j in axes(a,2)) for i in axes(a,1)]
end

function _vsc_affine_matmul(a,b)
    return [sum(a[i,k]*b[k,j] for k in axes(a,2)) for i in axes(a,1),j in axes(b,2)]
end

function _vsc_affine_exponential(generator,h)
    matrix=map(x->h*x,generator)
    halvings=0
    norm()=maximum(foldl((a,b)->nextfloat(a+_vsc_absmax(b)),row;init=BigFloat(0))
                   for row in eachrow(matrix))
    while norm()>0.25
        matrix=map(x->x/2,matrix)
        halvings+=1
    end
    identity=[_VSCAffineInterval(i==j ? 1 : 0) for i in axes(matrix,1),j in axes(matrix,2)]
    term,result=identity,copy(identity)
    order=24
    for k in 1:order
        term=map(x->x/k,_vsc_affine_matmul(term,matrix))
        result=result+term
    end
    r=_VSCAffineInterval(nextfloat(norm()))
    power=foldl(*,Iterators.repeated(r,order+1))
    tail=(power/factorial(big(order+1))/(1-r/(order+2))).hi
    result=map(x->x+_VSCAffineInterval(-tail,tail),result)
    for _ in 1:halvings
        result=_vsc_affine_matmul(result,result)
    end
    return result
end

function _vsc_affine_bernstein_range(poly)
    n=length(poly)-1
    coeff=[sum(poly[k+1]*binomial(j,k)/binomial(n,k) for k in 0:j)
           for j in 0:n]
    return _VSCAffineInterval(minimum(x->x.lo,coeff),maximum(x->x.hi,coeff))
end

# Enclose the common second moment once and project every signed port's
# work onto the same trajectory enclosure.
function _vsc_affine_signed_work(m,A,x,t,stop; duration=nothing)
    Z=_VSCAffineInterval
    h=duration===nothing ? Z(BigFloat(stop)-BigFloat(t)) : duration
    norm_a=max((maximum(foldl((s,z)->nextfloat(s+_vsc_absmax(z)),row;init=BigFloat(0))
                for row in slices) for slices in (eachrow(A),eachcol(A)))...)
    smallest=h
    depth=0
    while (2*Z(norm_a)*smallest).hi>BigFloat("0.25")
        smallest/=2
        depth+=1
    end
    scaled=A.*Ref(smallest)
    steps=[_vsc_affine_exponential(A,smallest)]
    for _ in 1:depth-1
        push!(steps,_vsc_affine_matmul(last(steps),last(steps)))
    end
    contraction=2*Z(norm_a)*smallest
    order=16
    remainder=(foldl(*,Iterators.repeated(contraction,order+1))/
               (factorial(big(order+1))*(1-contraction/(order+2)))).hi
    # Integrate one common second moment of the trajectory. Every
    # signed port is evaluated on this same enclosed orbit.
    term=[a*b for a in x,b in x]
    bound=(Z(maximum(_vsc_absmax,term))*remainder).hi
    moment=copy(term)
    for k in 1:order
        adv=_vsc_affine_matmul(scaled,term)
        term=(adv+PermutedDimsArray(adv,(2,1)))./k
        moment=moment+term./(k+1)
    end
    moment=(moment.+Ref(Z(-bound,bound))).*Ref(smallest)
    for step in steps[1:depth]
        moment=moment+_vsc_affine_matmul(_vsc_affine_matmul(step,moment),PermutedDimsArray(step,(2,1)))
    end
    return map(_vsc_affine_power_rows(m,A,t)) do (a,b)
        sum(u*v for (u,v) in zip(a,_vsc_affine_matvec(moment,b)))
    end
end
