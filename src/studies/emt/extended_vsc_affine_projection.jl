# Outward projected rows for a positive-capacitance, connected VSC sector.
# The assembled KCL determines the affine operator and forcing augmentation.
struct _VSCAffineInterval
    lo::BigFloat
    hi::BigFloat
end
const _VSC_MPFR_DN = Base.MPFR.MPFRRoundDown
const _VSC_MPFR_UP = Base.MPFR.MPFRRoundUp
const _VSC_MPFR_RN = Base.MPFR.MPFRRoundNearest
const _VSC_MPFR_RM = Base.MPFR.MPFRRoundingMode

@inline _vsc_bf_new(prec::Clong) = BigFloat(; precision=prec)
@inline _vsc_iv_iszero(a::_VSCAffineInterval) = iszero(a.lo) && iszero(a.hi)

@inline function _vsc_mpfr_set!(z::BigFloat, a::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_set, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, rm)
    return z
end
@inline function _vsc_mpfr_set_si!(z::BigFloat, a::Clong, rm::_VSC_MPFR_RM)
    ccall((:mpfr_set_si, :libmpfr), Int32, (Ref{BigFloat}, Clong, _VSC_MPFR_RM), z, a, rm)
    return z
end
@inline function _vsc_mpfr_set_z!(z::BigFloat, a::BigInt, rm::_VSC_MPFR_RM)
    ccall((:mpfr_set_z, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigInt}, _VSC_MPFR_RM), z, a, rm)
    return z
end
@inline function _vsc_mpfr_set_d!(z::BigFloat, a::Float64, rm::_VSC_MPFR_RM)
    ccall((:mpfr_set_d, :libmpfr), Int32, (Ref{BigFloat}, Cdouble, _VSC_MPFR_RM), z, a, rm)
    return z
end

function _vsc_iv_from_int(v::Integer, prec::Clong)
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    if v isa Signed && typemin(Clong) <= v <= typemax(Clong)
        c = Clong(v)
        _vsc_mpfr_set_si!(lo, c, _VSC_MPFR_DN)
        _vsc_mpfr_set_si!(hi, c, _VSC_MPFR_UP)
    else
        bz = v isa BigInt ? v : BigInt(v)
        _vsc_mpfr_set_z!(lo, bz, _VSC_MPFR_DN)
        _vsc_mpfr_set_z!(hi, bz, _VSC_MPFR_UP)
    end
    return _VSCAffineInterval(lo, hi)
end

function _VSCAffineInterval(v::BigFloat)
    prec = v.prec
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    _vsc_mpfr_set!(lo, v, _VSC_MPFR_DN)
    _vsc_mpfr_set!(hi, v, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end
function _VSCAffineInterval(v::BigInt)
    prec = Clong(precision(BigFloat))
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    _vsc_mpfr_set_z!(lo, v, _VSC_MPFR_DN)
    _vsc_mpfr_set_z!(hi, v, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end
_VSCAffineInterval(v::Integer) = _vsc_iv_from_int(v, Clong(precision(BigFloat)))
function _VSCAffineInterval(v::Float64)
    prec = Clong(precision(BigFloat))
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    _vsc_mpfr_set_d!(lo, v, _VSC_MPFR_DN)
    _vsc_mpfr_set_d!(hi, v, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end
function _VSCAffineInterval(v::Real)
    lo = setrounding(() -> BigFloat(v), BigFloat, RoundDown)
    hi = setrounding(() -> BigFloat(v), BigFloat, RoundUp)
    return _VSCAffineInterval(lo, hi)
end
Base.convert(::Type{_VSCAffineInterval},v::Real)=_VSCAffineInterval(v)
Base.zero(::Type{_VSCAffineInterval})=_VSCAffineInterval(0)
Base.zero(::_VSCAffineInterval)=zero(_VSCAffineInterval)
Base.one(::Type{_VSCAffineInterval})=_VSCAffineInterval(1)
Base.one(::_VSCAffineInterval)=one(_VSCAffineInterval)
_vsc_affine_bounds(lo,hi)=_VSCAffineInterval(prevfloat(lo),nextfloat(hi))
@inline function _vsc_mpfr_add!(z::BigFloat, a::BigFloat, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_add, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_sub!(z::BigFloat, a::BigFloat, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_sub, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_mul!(z::BigFloat, a::BigFloat, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_mul, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_div!(z::BigFloat, a::BigFloat, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_div, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_fma!(z::BigFloat, a::BigFloat, b::BigFloat, c::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_fma, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, c, rm)
    return z
end
@inline function _vsc_mpfr_mul_si!(z::BigFloat, a::BigFloat, b::Clong, rm::_VSC_MPFR_RM)
    ccall((:mpfr_mul_si, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Clong, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_div_si!(z::BigFloat, a::BigFloat, b::Clong, rm::_VSC_MPFR_RM)
    ccall((:mpfr_div_si, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Clong, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_add_d!(z::BigFloat, a::BigFloat, b::Float64, rm::_VSC_MPFR_RM)
    ccall((:mpfr_add_d, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Cdouble, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_sub_d!(z::BigFloat, a::BigFloat, b::Float64, rm::_VSC_MPFR_RM)
    ccall((:mpfr_sub_d, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Cdouble, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_d_sub!(z::BigFloat, a::Float64, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_d_sub, :libmpfr), Int32, (Ref{BigFloat}, Cdouble, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_mul_d!(z::BigFloat, a::BigFloat, b::Float64, rm::_VSC_MPFR_RM)
    ccall((:mpfr_mul_d, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Cdouble, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_div_d!(z::BigFloat, a::BigFloat, b::Float64, rm::_VSC_MPFR_RM)
    ccall((:mpfr_div_d, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Cdouble, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_d_div!(z::BigFloat, a::Float64, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_d_div, :libmpfr), Int32, (Ref{BigFloat}, Cdouble, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_min!(z::BigFloat, a::BigFloat, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_min, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_max!(z::BigFloat, a::BigFloat, b::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_max, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, b, rm)
    return z
end
@inline function _vsc_mpfr_abs!(z::BigFloat, a::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_abs, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, rm)
    return z
end
@inline function _vsc_mpfr_sqrt!(z::BigFloat, a::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_sqrt, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, rm)
    return z
end
@inline function _vsc_mpfr_exp!(z::BigFloat, a::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_exp, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, rm)
    return z
end
@inline function _vsc_mpfr_expm1!(z::BigFloat, a::BigFloat, rm::_VSC_MPFR_RM)
    ccall((:mpfr_expm1, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, _VSC_MPFR_RM), z, a, rm)
    return z
end
@inline function _vsc_mpfr_mul_2si!(z::BigFloat, a::BigFloat, k::Clong, rm::_VSC_MPFR_RM)
    ccall((:mpfr_mul_2si, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Clong, _VSC_MPFR_RM), z, a, k, rm)
    return z
end
@inline function _vsc_mpfr_get_d(a::BigFloat, rm::_VSC_MPFR_RM)
    return ccall((:mpfr_get_d, :libmpfr), Cdouble, (Ref{BigFloat}, _VSC_MPFR_RM), a, rm)
end

@inline function _vsc_mpfr_absmax!(out::BigFloat, a::_VSCAffineInterval, tmp::BigFloat)
    _vsc_mpfr_abs!(out, a.lo, _VSC_MPFR_UP)
    _vsc_mpfr_abs!(tmp, a.hi, _VSC_MPFR_UP)
    _vsc_mpfr_max!(out, out, tmp, _VSC_MPFR_UP)
    return out
end

@inline function _vsc_absmax(v::_VSCAffineInterval)
    prec = max(v.lo.prec, v.hi.prec)
    if v.lo >= 0
        return v.hi
    elseif v.hi <= 0
        out = _vsc_bf_new(prec)
        return _vsc_mpfr_abs!(out, v.lo, _VSC_MPFR_UP)
    else
        out = _vsc_bf_new(prec)
        _vsc_mpfr_abs!(out, v.lo, _VSC_MPFR_UP)
        return _vsc_mpfr_max!(out, out, v.hi, _VSC_MPFR_UP)
    end
end

# Accumulate [acc_lo, acc_hi] += a * b with exact directed MPFR rounding and zero allocations.
@inline function _vsc_iv_muladd!(acc_lo::BigFloat, acc_hi::BigFloat,
                                 a::_VSCAffineInterval, b::_VSCAffineInterval,
                                 t1::BigFloat, t2::BigFloat)
    if a.lo >= 0
        if b.lo >= 0
            _vsc_mpfr_fma!(acc_lo, a.lo, b.lo, acc_lo, _VSC_MPFR_DN)
            _vsc_mpfr_fma!(acc_hi, a.hi, b.hi, acc_hi, _VSC_MPFR_UP)
        elseif b.hi <= 0
            _vsc_mpfr_fma!(acc_lo, a.hi, b.lo, acc_lo, _VSC_MPFR_DN)
            _vsc_mpfr_fma!(acc_hi, a.lo, b.hi, acc_hi, _VSC_MPFR_UP)
        else
            _vsc_mpfr_fma!(acc_lo, a.hi, b.lo, acc_lo, _VSC_MPFR_DN)
            _vsc_mpfr_fma!(acc_hi, a.hi, b.hi, acc_hi, _VSC_MPFR_UP)
        end
    elseif a.hi <= 0
        if b.lo >= 0
            _vsc_mpfr_fma!(acc_lo, a.lo, b.hi, acc_lo, _VSC_MPFR_DN)
            _vsc_mpfr_fma!(acc_hi, a.hi, b.lo, acc_hi, _VSC_MPFR_UP)
        elseif b.hi <= 0
            _vsc_mpfr_fma!(acc_lo, a.hi, b.hi, acc_lo, _VSC_MPFR_DN)
            _vsc_mpfr_fma!(acc_hi, a.lo, b.lo, acc_hi, _VSC_MPFR_UP)
        else
            _vsc_mpfr_fma!(acc_lo, a.lo, b.hi, acc_lo, _VSC_MPFR_DN)
            _vsc_mpfr_fma!(acc_hi, a.lo, b.lo, acc_hi, _VSC_MPFR_UP)
        end
    elseif b.lo >= 0
        _vsc_mpfr_fma!(acc_lo, a.lo, b.hi, acc_lo, _VSC_MPFR_DN)
        _vsc_mpfr_fma!(acc_hi, a.hi, b.hi, acc_hi, _VSC_MPFR_UP)
    elseif b.hi <= 0
        _vsc_mpfr_fma!(acc_lo, a.hi, b.lo, acc_lo, _VSC_MPFR_DN)
        _vsc_mpfr_fma!(acc_hi, a.lo, b.lo, acc_hi, _VSC_MPFR_UP)
    else
        _vsc_mpfr_mul!(t1, a.lo, b.hi, _VSC_MPFR_DN)
        _vsc_mpfr_mul!(t2, a.hi, b.lo, _VSC_MPFR_DN)
        _vsc_mpfr_min!(t1, t1, t2, _VSC_MPFR_DN)
        _vsc_mpfr_add!(acc_lo, acc_lo, t1, _VSC_MPFR_DN)
        _vsc_mpfr_mul!(t1, a.lo, b.lo, _VSC_MPFR_UP)
        _vsc_mpfr_mul!(t2, a.hi, b.hi, _VSC_MPFR_UP)
        _vsc_mpfr_max!(t1, t1, t2, _VSC_MPFR_UP)
        _vsc_mpfr_add!(acc_hi, acc_hi, t1, _VSC_MPFR_UP)
    end
    return nothing
end

function Base.:+(a::_VSCAffineInterval, b::_VSCAffineInterval)
    _vsc_iv_iszero(a) && return b
    _vsc_iv_iszero(b) && return a
    prec = max(a.lo.prec, b.lo.prec)
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    _vsc_mpfr_add!(lo, a.lo, b.lo, _VSC_MPFR_DN)
    _vsc_mpfr_add!(hi, a.hi, b.hi, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end

function Base.:-(a::_VSCAffineInterval, b::_VSCAffineInterval)
    _vsc_iv_iszero(b) && return a
    prec = max(a.lo.prec, b.lo.prec)
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    _vsc_mpfr_sub!(lo, a.lo, b.hi, _VSC_MPFR_DN)
    _vsc_mpfr_sub!(hi, a.hi, b.lo, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end

# A one-sided operand fixes the extreme product endpoints by monotonicity.
function Base.:*(a::_VSCAffineInterval, b::_VSCAffineInterval)
    _vsc_iv_iszero(a) && return a
    _vsc_iv_iszero(b) && return b
    prec = max(a.lo.prec, b.lo.prec)
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    if a.lo >= 0
        if b.lo >= 0
            _vsc_mpfr_mul!(lo, a.lo, b.lo, _VSC_MPFR_DN)
            _vsc_mpfr_mul!(hi, a.hi, b.hi, _VSC_MPFR_UP)
        elseif b.hi <= 0
            _vsc_mpfr_mul!(lo, a.hi, b.lo, _VSC_MPFR_DN)
            _vsc_mpfr_mul!(hi, a.lo, b.hi, _VSC_MPFR_UP)
        else
            _vsc_mpfr_mul!(lo, a.hi, b.lo, _VSC_MPFR_DN)
            _vsc_mpfr_mul!(hi, a.hi, b.hi, _VSC_MPFR_UP)
        end
    elseif a.hi <= 0
        if b.lo >= 0
            _vsc_mpfr_mul!(lo, a.lo, b.hi, _VSC_MPFR_DN)
            _vsc_mpfr_mul!(hi, a.hi, b.lo, _VSC_MPFR_UP)
        elseif b.hi <= 0
            _vsc_mpfr_mul!(lo, a.hi, b.hi, _VSC_MPFR_DN)
            _vsc_mpfr_mul!(hi, a.lo, b.lo, _VSC_MPFR_UP)
        else
            _vsc_mpfr_mul!(lo, a.lo, b.hi, _VSC_MPFR_DN)
            _vsc_mpfr_mul!(hi, a.lo, b.lo, _VSC_MPFR_UP)
        end
    elseif b.lo >= 0
        _vsc_mpfr_mul!(lo, a.lo, b.hi, _VSC_MPFR_DN)
        _vsc_mpfr_mul!(hi, a.hi, b.hi, _VSC_MPFR_UP)
    elseif b.hi <= 0
        _vsc_mpfr_mul!(lo, a.hi, b.lo, _VSC_MPFR_DN)
        _vsc_mpfr_mul!(hi, a.lo, b.lo, _VSC_MPFR_UP)
    else
        t = _vsc_bf_new(prec)
        _vsc_mpfr_mul!(lo, a.lo, b.hi, _VSC_MPFR_DN)
        _vsc_mpfr_mul!(t, a.hi, b.lo, _VSC_MPFR_DN)
        _vsc_mpfr_min!(lo, lo, t, _VSC_MPFR_DN)
        _vsc_mpfr_mul!(hi, a.lo, b.lo, _VSC_MPFR_UP)
        _vsc_mpfr_mul!(t, a.hi, b.hi, _VSC_MPFR_UP)
        _vsc_mpfr_max!(hi, hi, t, _VSC_MPFR_UP)
    end
    return _VSCAffineInterval(lo, hi)
end

function Base.:/(a::_VSCAffineInterval, b::_VSCAffineInterval)
    (b.lo > 0 || b.hi < 0) || throw(ArgumentError("affine VSC interval contains a singular divisor"))
    _vsc_iv_iszero(a) && return a
    prec = max(a.lo.prec, b.lo.prec)
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    if b.lo > 0
        if a.lo >= 0
            _vsc_mpfr_div!(lo, a.lo, b.hi, _VSC_MPFR_DN)
            _vsc_mpfr_div!(hi, a.hi, b.lo, _VSC_MPFR_UP)
        elseif a.hi <= 0
            _vsc_mpfr_div!(lo, a.lo, b.lo, _VSC_MPFR_DN)
            _vsc_mpfr_div!(hi, a.hi, b.hi, _VSC_MPFR_UP)
        else
            _vsc_mpfr_div!(lo, a.lo, b.lo, _VSC_MPFR_DN)
            _vsc_mpfr_div!(hi, a.hi, b.lo, _VSC_MPFR_UP)
        end
    else
        if a.lo >= 0
            _vsc_mpfr_div!(lo, a.hi, b.hi, _VSC_MPFR_DN)
            _vsc_mpfr_div!(hi, a.lo, b.lo, _VSC_MPFR_UP)
        elseif a.hi <= 0
            _vsc_mpfr_div!(lo, a.hi, b.lo, _VSC_MPFR_DN)
            _vsc_mpfr_div!(hi, a.lo, b.hi, _VSC_MPFR_UP)
        else
            _vsc_mpfr_div!(lo, a.hi, b.hi, _VSC_MPFR_DN)
            _vsc_mpfr_div!(hi, a.lo, b.hi, _VSC_MPFR_UP)
        end
    end
    return _VSCAffineInterval(lo, hi)
end

# Fast direct scalar specializations avoiding temporary _VSCAffineInterval allocations.
function Base.:*(a::_VSCAffineInterval, k::Int)
    k == 1 && return a
    prec = a.lo.prec
    if !(typemin(Clong) <= k <= typemax(Clong))
        return a * _vsc_iv_from_int(k, prec)
    end
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    if k == 0
        _vsc_mpfr_set_si!(lo, Clong(0), _VSC_MPFR_RN)
        _vsc_mpfr_set_si!(hi, Clong(0), _VSC_MPFR_RN)
    elseif k > 0
        _vsc_mpfr_mul_si!(lo, a.lo, Clong(k), _VSC_MPFR_DN)
        _vsc_mpfr_mul_si!(hi, a.hi, Clong(k), _VSC_MPFR_UP)
    else
        _vsc_mpfr_mul_si!(lo, a.hi, Clong(k), _VSC_MPFR_DN)
        _vsc_mpfr_mul_si!(hi, a.lo, Clong(k), _VSC_MPFR_UP)
    end
    return _VSCAffineInterval(lo, hi)
end
Base.:*(k::Int, a::_VSCAffineInterval) = a * k

function Base.:/(a::_VSCAffineInterval, k::Int)
    k == 0 && throw(ArgumentError("affine VSC interval contains a singular divisor"))
    k == 1 && return a
    _vsc_iv_iszero(a) && return a
    prec = a.lo.prec
    if !(typemin(Clong) <= k <= typemax(Clong))
        return a / _vsc_iv_from_int(k, prec)
    end
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    if k > 0
        _vsc_mpfr_div_si!(lo, a.lo, Clong(k), _VSC_MPFR_DN)
        _vsc_mpfr_div_si!(hi, a.hi, Clong(k), _VSC_MPFR_UP)
    else
        _vsc_mpfr_div_si!(lo, a.hi, Clong(k), _VSC_MPFR_DN)
        _vsc_mpfr_div_si!(hi, a.lo, Clong(k), _VSC_MPFR_UP)
    end
    return _VSCAffineInterval(lo, hi)
end

function Base.:*(a::_VSCAffineInterval, x::Float64)
    x == 1.0 && return a
    prec = a.lo.prec
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    if x == 0.0
        _vsc_mpfr_set_si!(lo, Clong(0), _VSC_MPFR_RN)
        _vsc_mpfr_set_si!(hi, Clong(0), _VSC_MPFR_RN)
    elseif x > 0.0
        _vsc_mpfr_mul_d!(lo, a.lo, x, _VSC_MPFR_DN)
        _vsc_mpfr_mul_d!(hi, a.hi, x, _VSC_MPFR_UP)
    elseif x < 0.0
        _vsc_mpfr_mul_d!(lo, a.hi, x, _VSC_MPFR_DN)
        _vsc_mpfr_mul_d!(hi, a.lo, x, _VSC_MPFR_UP)
    else
        _vsc_mpfr_set_d!(lo, NaN, _VSC_MPFR_RN)
        _vsc_mpfr_set_d!(hi, NaN, _VSC_MPFR_RN)
    end
    return _VSCAffineInterval(lo, hi)
end
Base.:*(x::Float64, a::_VSCAffineInterval) = a * x

function Base.:/(a::_VSCAffineInterval, x::Float64)
    (x > 0.0 || x < 0.0) || throw(ArgumentError("affine VSC interval contains a singular divisor"))
    x == 1.0 && return a
    _vsc_iv_iszero(a) && return a
    prec = a.lo.prec
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    if x > 0.0
        _vsc_mpfr_div_d!(lo, a.lo, x, _VSC_MPFR_DN)
        _vsc_mpfr_div_d!(hi, a.hi, x, _VSC_MPFR_UP)
    else
        _vsc_mpfr_div_d!(lo, a.hi, x, _VSC_MPFR_DN)
        _vsc_mpfr_div_d!(hi, a.lo, x, _VSC_MPFR_UP)
    end
    return _VSCAffineInterval(lo, hi)
end

function Base.:+(a::_VSCAffineInterval, x::Float64)
    x == 0.0 && return a
    prec = a.lo.prec
    lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
    _vsc_mpfr_add_d!(lo, a.lo, x, _VSC_MPFR_DN)
    _vsc_mpfr_add_d!(hi, a.hi, x, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end
Base.:+(x::Float64, a::_VSCAffineInterval) = a + x

function Base.:-(a::_VSCAffineInterval, x::Float64)
    x == 0.0 && return a
    prec = a.lo.prec
    lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
    _vsc_mpfr_sub_d!(lo, a.lo, x, _VSC_MPFR_DN)
    _vsc_mpfr_sub_d!(hi, a.hi, x, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end
function Base.:-(x::Float64, a::_VSCAffineInterval)
    prec = a.lo.prec
    lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
    _vsc_mpfr_d_sub!(lo, x, a.hi, _VSC_MPFR_DN)
    _vsc_mpfr_d_sub!(hi, x, a.lo, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end

function Base.:+(a::_VSCAffineInterval, k::Int)
    k == 0 && return a
    prec = a.lo.prec
    if !(typemin(Clong) <= k <= typemax(Clong))
        return a + _vsc_iv_from_int(k, prec)
    end
    lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
    ccall((:mpfr_add_si, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Clong, _VSC_MPFR_RM), lo, a.lo, Clong(k), _VSC_MPFR_DN)
    ccall((:mpfr_add_si, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Clong, _VSC_MPFR_RM), hi, a.hi, Clong(k), _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end
Base.:+(k::Int, a::_VSCAffineInterval) = a + k

function Base.:-(a::_VSCAffineInterval, k::Int)
    k == 0 && return a
    prec = a.lo.prec
    if !(typemin(Clong) <= k <= typemax(Clong))
        return a - _vsc_iv_from_int(k, prec)
    end
    lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
    ccall((:mpfr_sub_si, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Clong, _VSC_MPFR_RM), lo, a.lo, Clong(k), _VSC_MPFR_DN)
    ccall((:mpfr_sub_si, :libmpfr), Int32, (Ref{BigFloat}, Ref{BigFloat}, Clong, _VSC_MPFR_RM), hi, a.hi, Clong(k), _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
end
function Base.:-(k::Int, a::_VSCAffineInterval)
    prec = a.lo.prec
    if !(typemin(Clong) <= k <= typemax(Clong))
        return _vsc_iv_from_int(k, prec) - a
    end
    lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
    ccall((:mpfr_si_sub, :libmpfr), Int32, (Ref{BigFloat}, Clong, Ref{BigFloat}, _VSC_MPFR_RM), lo, Clong(k), a.hi, _VSC_MPFR_DN)
    ccall((:mpfr_si_sub, :libmpfr), Int32, (Ref{BigFloat}, Clong, Ref{BigFloat}, _VSC_MPFR_RM), hi, Clong(k), a.lo, _VSC_MPFR_UP)
    return _VSCAffineInterval(lo, hi)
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

@inline function _vsc_zero_iv(prec::Clong)
    lo = _vsc_bf_new(prec)
    hi = _vsc_bf_new(prec)
    _vsc_mpfr_set_si!(lo, Clong(0), _VSC_MPFR_RN)
    _vsc_mpfr_set_si!(hi, Clong(0), _VSC_MPFR_RN)
    return _VSCAffineInterval(lo, hi)
end

function _vsc_affine_matvec(a::AbstractMatrix{_VSCAffineInterval}, x::AbstractVector{_VSCAffineInterval})
    Base.require_one_based_indexing(a, x)
    m, n = size(a)
    n == length(x) || throw(DimensionMismatch("matrix column count ($n) must match vector length ($(length(x)))"))
    prec = Clong(0)
    @inbounds for v in a
        p = max(v.lo.prec, v.hi.prec)
        p > prec && (prec = p)
    end
    @inbounds for v in x
        p = max(v.lo.prec, v.hi.prec)
        p > prec && (prec = p)
    end
    prec == 0 && (prec = Clong(precision(BigFloat)))
    out = Vector{_VSCAffineInterval}(undef, m)
    col_lo = Vector{BigFloat}(undef, m)
    col_hi = Vector{BigFloat}(undef, m)
    touched = falses(m)
    t1 = _vsc_bf_new(prec)
    t2 = _vsc_bf_new(prec)
    @inbounds for j in 1:n
        xj = x[j]
        _vsc_iv_iszero(xj) && continue
        for i in 1:m
            aij = a[i, j]
            _vsc_iv_iszero(aij) && continue
            if !touched[i]
                lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
                _vsc_mpfr_set_si!(lo, Clong(0), _VSC_MPFR_RN)
                _vsc_mpfr_set_si!(hi, Clong(0), _VSC_MPFR_RN)
                col_lo[i] = lo; col_hi[i] = hi
                touched[i] = true
            end
            _vsc_iv_muladd!(col_lo[i], col_hi[i], aij, xj, t1, t2)
        end
    end
    @inbounds for i in 1:m
        out[i] = touched[i] ? _VSCAffineInterval(col_lo[i], col_hi[i]) : _vsc_zero_iv(prec)
    end
    return out
end

function _vsc_affine_matvec(a, x)
    size(a, 2) == length(x) || throw(DimensionMismatch("matrix column count ($(size(a, 2))) must match vector length ($(length(x)))"))
    return [sum(a[i,j]*x[j] for j in axes(a,2)) for i in axes(a,1)]
end

function _vsc_affine_matmul(a::AbstractMatrix{_VSCAffineInterval}, b::AbstractMatrix{_VSCAffineInterval})
    Base.require_one_based_indexing(a, b)
    m, p = size(a)
    pb, q = size(b)
    p == pb || throw(DimensionMismatch("left matrix column count ($p) must match right matrix row count ($pb)"))
    prec = Clong(0)
    @inbounds for v in a
        pv = max(v.lo.prec, v.hi.prec)
        pv > prec && (prec = pv)
    end
    @inbounds for v in b
        pv = max(v.lo.prec, v.hi.prec)
        pv > prec && (prec = pv)
    end
    prec == 0 && (prec = Clong(precision(BigFloat)))
    out = Matrix{_VSCAffineInterval}(undef, m, q)
    # Precompute sparse columns of `a` once so the inner loop visits only nonzeros.
    a_nz_rows = Vector{Vector{Int}}(undef, p)
    @inbounds for k in 1:p
        rows_k = Int[]
        for i in 1:m
            _vsc_iv_iszero(a[i, k]) || push!(rows_k, i)
        end
        a_nz_rows[k] = rows_k
    end
    col_lo = Vector{BigFloat}(undef, m)
    col_hi = Vector{BigFloat}(undef, m)
    touched = falses(m)
    t1 = _vsc_bf_new(prec)
    t2 = _vsc_bf_new(prec)
    @inbounds for j in 1:q
        fill!(touched, false)
        for k in 1:p
            bkj = b[k, j]
            _vsc_iv_iszero(bkj) && continue
            rows_k = a_nz_rows[k]
            isempty(rows_k) && continue
            for i in rows_k
                if !touched[i]
                    lo = _vsc_bf_new(prec); hi = _vsc_bf_new(prec)
                    _vsc_mpfr_set_si!(lo, Clong(0), _VSC_MPFR_RN)
                    _vsc_mpfr_set_si!(hi, Clong(0), _VSC_MPFR_RN)
                    col_lo[i] = lo; col_hi[i] = hi
                    touched[i] = true
                end
                _vsc_iv_muladd!(col_lo[i], col_hi[i], a[i, k], bkj, t1, t2)
            end
        end
        for i in 1:m
            out[i, j] = touched[i] ? _VSCAffineInterval(col_lo[i], col_hi[i]) : _vsc_zero_iv(prec)
        end
    end
    return out
end

function _vsc_affine_matmul(a, b)
    size(a, 2) == size(b, 1) || throw(DimensionMismatch("left matrix column count ($(size(a, 2))) must match right matrix row count ($(size(b, 1)))"))
    return [sum(a[i,k]*b[k,j] for k in axes(a,2)) for i in axes(a,1),j in axes(b,2)]
end

# Sparse in-place linear combination of polynomial coefficient vectors: sum_i row[i] * poly[i].
function _vsc_affine_lincomb_poly(row::AbstractVector{_VSCAffineInterval},
                                  polynomial::AbstractVector{<:AbstractVector{_VSCAffineInterval}})
    Base.require_one_based_indexing(row, polynomial)
    n = length(row)
    n == length(polynomial) || throw(DimensionMismatch("row length ($n) must match polynomial vector length ($(length(polynomial)))"))
    n > 0 || throw(DimensionMismatch("polynomial linear combination requires at least one term"))
    Base.require_one_based_indexing(polynomial[1])
    deg1 = length(polynomial[1])
    deg1 > 0 || throw(DimensionMismatch("polynomial coefficient vectors must be non-empty"))
    prec = Clong(0)
    @inbounds for i in 1:n
        pi = polynomial[i]
        Base.require_one_based_indexing(pi)
        length(pi) == deg1 || throw(DimensionMismatch("polynomial[$i] length ($(length(pi))) must match $deg1"))
        pr = max(row[i].lo.prec, row[i].hi.prec)
        pr > prec && (prec = pr)
        for q in 1:deg1
            pq = max(pi[q].lo.prec, pi[q].hi.prec)
            pq > prec && (prec = pq)
        end
    end
    prec == 0 && (prec = Clong(precision(BigFloat)))
    out_lo = Vector{BigFloat}(undef, deg1)
    out_hi = Vector{BigFloat}(undef, deg1)
    @inbounds for q in 1:deg1
        lo = _vsc_bf_new(prec)
        hi = _vsc_bf_new(prec)
        _vsc_mpfr_set_si!(lo, Clong(0), _VSC_MPFR_RN)
        _vsc_mpfr_set_si!(hi, Clong(0), _VSC_MPFR_RN)
        out_lo[q] = lo
        out_hi[q] = hi
    end
    t1 = _vsc_bf_new(prec)
    t2 = _vsc_bf_new(prec)
    @inbounds for i in 1:n
        ri = row[i]
        _vsc_iv_iszero(ri) && continue
        pi = polynomial[i]
        for q in 1:deg1
            pq = pi[q]
            _vsc_iv_iszero(pq) && continue
            _vsc_iv_muladd!(out_lo[q], out_hi[q], ri, pq, t1, t2)
        end
    end
    return [_VSCAffineInterval(out_lo[q], out_hi[q]) for q in 1:deg1]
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

const _VSC_BERNSTEIN_CACHE_LOCK = ReentrantLock()
const _VSC_BERNSTEIN_TABLE_CACHE = Dict{Tuple{Clong,Int}, Tuple{Matrix{BigFloat}, Matrix{BigFloat}}}()
const _VSC_BERNSTEIN_CACHE_MAX_ENTRIES = 256

function _vsc_build_bernstein_weights(prec::Clong, n::Int)
    w_lo = Matrix{BigFloat}(undef, n + 1, n + 1)
    w_hi = Matrix{BigFloat}(undef, n + 1, n + 1)
    num_lo = _vsc_bf_new(prec)
    num_hi = _vsc_bf_new(prec)
    den_lo = _vsc_bf_new(prec)
    den_hi = _vsc_bf_new(prec)
    for j in 0:n, k in 0:j
        bj = binomial(big(j), big(k))
        bn = binomial(big(n), big(k))
        _vsc_mpfr_set_z!(num_lo, bj, _VSC_MPFR_DN)
        _vsc_mpfr_set_z!(num_hi, bj, _VSC_MPFR_UP)
        _vsc_mpfr_set_z!(den_lo, bn, _VSC_MPFR_DN)
        _vsc_mpfr_set_z!(den_hi, bn, _VSC_MPFR_UP)
        lo = _vsc_bf_new(prec)
        hi = _vsc_bf_new(prec)
        _vsc_mpfr_div!(lo, num_lo, den_hi, _VSC_MPFR_DN)
        _vsc_mpfr_div!(hi, num_hi, den_lo, _VSC_MPFR_UP)
        w_lo[j + 1, k + 1] = lo
        w_hi[j + 1, k + 1] = hi
    end
    return (w_lo, w_hi)
end

function _vsc_bernstein_weights(prec::Clong, n::Int)
    key = (prec, n)
    cached = lock(_VSC_BERNSTEIN_CACHE_LOCK) do
        get(_VSC_BERNSTEIN_TABLE_CACHE, key, nothing)
    end
    cached !== nothing && return cached
    table = _vsc_build_bernstein_weights(prec, n)
    return lock(_VSC_BERNSTEIN_CACHE_LOCK) do
        existing = get(_VSC_BERNSTEIN_TABLE_CACHE, key, nothing)
        if existing !== nothing
            return existing
        end
        length(_VSC_BERNSTEIN_TABLE_CACHE) >= _VSC_BERNSTEIN_CACHE_MAX_ENTRIES &&
            empty!(_VSC_BERNSTEIN_TABLE_CACHE)
        _VSC_BERNSTEIN_TABLE_CACHE[key] = table
        return table
    end
end

function _vsc_affine_bernstein_range(poly::AbstractVector{_VSCAffineInterval})
    Base.require_one_based_indexing(poly)
    isempty(poly) && throw(ArgumentError("polynomial must be non-empty"))
    n = length(poly) - 1
    prec = Clong(0)
    @inbounds for pk in poly
        p = max(pk.lo.prec, pk.hi.prec)
        p > prec && (prec = p)
    end
    prec == 0 && (prec = Clong(precision(BigFloat)))
    if n == 0
        res_lo = _vsc_bf_new(prec)
        res_hi = _vsc_bf_new(prec)
        _vsc_mpfr_set!(res_lo, poly[1].lo, _VSC_MPFR_DN)
        _vsc_mpfr_set!(res_hi, poly[1].hi, _VSC_MPFR_UP)
        return _VSCAffineInterval(res_lo, res_hi)
    end
    if n <= 48
        w_lo, w_hi = _vsc_bernstein_weights(prec, n)
        res_lo = _vsc_bf_new(prec)
        res_hi = _vsc_bf_new(prec)
        acc_lo = _vsc_bf_new(prec)
        acc_hi = _vsc_bf_new(prec)
        _vsc_mpfr_set!(res_lo, poly[1].lo, _VSC_MPFR_DN)
        _vsc_mpfr_set!(res_hi, poly[1].hi, _VSC_MPFR_UP)
        @inbounds for j in 1:n
            _vsc_mpfr_set!(acc_lo, poly[1].lo, _VSC_MPFR_DN)
            _vsc_mpfr_set!(acc_hi, poly[1].hi, _VSC_MPFR_UP)
            for k in 1:j
                pk = poly[k + 1]
                _vsc_iv_iszero(pk) && continue
                # w_lo[j+1, k+1] >= 0 and w_hi[j+1, k+1] >= 0
                wl = pk.lo >= 0 ? w_lo[j + 1, k + 1] : w_hi[j + 1, k + 1]
                wh = pk.hi >= 0 ? w_hi[j + 1, k + 1] : w_lo[j + 1, k + 1]
                _vsc_mpfr_fma!(acc_lo, pk.lo, wl, acc_lo, _VSC_MPFR_DN)
                _vsc_mpfr_fma!(acc_hi, pk.hi, wh, acc_hi, _VSC_MPFR_UP)
            end
            _vsc_mpfr_min!(res_lo, res_lo, acc_lo, _VSC_MPFR_DN)
            _vsc_mpfr_max!(res_hi, res_hi, acc_hi, _VSC_MPFR_UP)
        end
        return _VSCAffineInterval(res_lo, res_hi)
    end
    coeff = [sum(poly[k + 1] * _vsc_iv_from_int(binomial(big(j), big(k)), prec) /
                 _vsc_iv_from_int(binomial(big(n), big(k)), prec) for k in 0:j) for j in 0:n]
    return _VSCAffineInterval(minimum(x -> x.lo, coeff), maximum(x -> x.hi, coeff))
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
