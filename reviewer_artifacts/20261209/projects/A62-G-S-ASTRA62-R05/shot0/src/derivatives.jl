# Two independent directions with all second derivatives.
# In the EOS the first direction represents a relative density change.
# The second represents a composition or temperature change.
struct Jet
    v::Float64
    r::Float64
    c::Float64
    rr::Float64
    rc::Float64
    cc::Float64
end

@inline _rvar(v) = Jet(v, v, 0.0, 0.0, 0.0, 0.0)
@inline _cvar(v, d=1.0) = Jet(v, 0.0, d, 0.0, 0.0, 0.0)

@inline function Base.:+(a::Jet, b::Jet)
    Jet(a.v+b.v, a.r+b.r, a.c+b.c, a.rr+b.rr, a.rc+b.rc, a.cc+b.cc)
end

@inline Base.:+(a::Jet, b::Real) = Jet(a.v+b, a.r, a.c, a.rr, a.rc, a.cc)
@inline Base.:+(a::Real, b::Jet) = b+a
@inline Base.:-(a::Jet) = Jet(-a.v, -a.r, -a.c, -a.rr, -a.rc, -a.cc)
@inline Base.:-(a::Jet, b::Jet) = a+(-b)
@inline Base.:-(a::Jet, b::Real) = a+(-b)
@inline Base.:-(a::Real, b::Jet) = a+(-b)

@inline function Base.:*(a::Jet, b::Jet)
    Jet(a.v*b.v,
        a.r*b.v + a.v*b.r,
        a.c*b.v + a.v*b.c,
        a.rr*b.v + 2.0*a.r*b.r + a.v*b.rr,
        a.rc*b.v + a.r*b.c + a.c*b.r + a.v*b.rc,
        a.cc*b.v + 2.0*a.c*b.c + a.v*b.cc)
end

@inline function Base.:*(a::Jet, b::Real)
    Jet(a.v*b, a.r*b, a.c*b, a.rr*b, a.rc*b, a.cc*b)
end

@inline Base.:*(a::Real, b::Jet) = b*a

@inline function _unary(a::Jet, f, df, ddf)
    Jet(f, df*a.r, df*a.c,
        df*a.rr + ddf*a.r*a.r,
        df*a.rc + ddf*a.r*a.c,
        df*a.cc + ddf*a.c*a.c)
end

@inline function Base.inv(a::Jet)
    f = inv(a.v)
    _unary(a, f, -f*f, 2.0*f*f*f)
end

@inline Base.:/(a::Jet, b::Jet) = a*inv(b)
@inline Base.:/(a::Real, b::Jet) = a*inv(b)
@inline Base.:/(a::Jet, b::Real) = a*inv(Float64(b))

@inline function Base.exp(a::Jet)
    f = exp(a.v)
    _unary(a, f, f, f)
end

@inline function Base.log1p(a::Jet)
    d = inv(1.0+a.v)
    _unary(a, log1p(a.v), d, -d*d)
end

@inline _sq(a) = a*a
@inline _cube(a) = a*a*a