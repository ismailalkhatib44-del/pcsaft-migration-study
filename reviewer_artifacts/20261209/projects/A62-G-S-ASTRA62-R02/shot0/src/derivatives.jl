# Two independent differentiation directions, retaining the full Hessian.
# The r direction represents a linear relative density increment.
# The c direction represents composition or a relative temperature increment.
struct Jet
    v::Float64
    r::Float64
    c::Float64
    rr::Float64
    rc::Float64
    cc::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0, 0.0, 0.0, 0.0)
Jet(v::Real, r::Real, c::Real) =
    Jet(Float64(v), Float64(r), Float64(c), 0.0, 0.0, 0.0)

@inline function Base.:+(a::Jet, b::Jet)
    Jet(a.v+b.v, a.r+b.r, a.c+b.c,
        a.rr+b.rr, a.rc+b.rc, a.cc+b.cc)
end

@inline Base.:+(a::Jet, b::Real) =
    Jet(a.v+b, a.r, a.c, a.rr, a.rc, a.cc)
@inline Base.:+(a::Real, b::Jet) = b+a

@inline Base.:-(a::Jet) =
    Jet(-a.v, -a.r, -a.c, -a.rr, -a.rc, -a.cc)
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

@inline Base.:*(a::Jet, b::Real) =
    Jet(a.v*b, a.r*b, a.c*b, a.rr*b, a.rc*b, a.cc*b)
@inline Base.:*(a::Real, b::Jet) = b*a

@inline function _unary(a::Jet, value, first, second)
    Jet(value,
        first*a.r,
        first*a.c,
        first*a.rr + second*a.r*a.r,
        first*a.rc + second*a.r*a.c,
        first*a.cc + second*a.c*a.c)
end

@inline function Base.inv(a::Jet)
    y = inv(a.v)
    _unary(a, y, -y*y, 2.0*y*y*y)
end

@inline Base.:/(a::Jet, b::Jet) = a*inv(b)
@inline Base.:/(a::Jet, b::Real) = a*inv(Float64(b))
@inline Base.:/(a::Real, b::Jet) = a*inv(b)

@inline function Base.exp(a::Jet)
    y = exp(a.v)
    _unary(a, y, y, y)
end

@inline function Base.log1p(a::Jet)
    d = inv(1.0+a.v)
    _unary(a, log1p(a.v), d, -d*d)
end

@inline _sq(a) = a*a
@inline _cube(a) = a*a*a