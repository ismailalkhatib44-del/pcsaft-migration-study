# Second-order forward differentiation in two independent directions.
# The second derivatives are actual derivatives, without factorial scaling.
# r denotes a density direction and x denotes a composition or temperature
# direction. Keeping both directions permits exact mixed derivatives.

struct Jet
    v::Float64
    r::Float64
    x::Float64
    rr::Float64
    rx::Float64
    xx::Float64
end

@inline _jet(v, r=0.0, x=0.0) = Jet(v, r, x, 0.0, 0.0, 0.0)

@inline function Base.:+(a::Jet, b::Jet)
    Jet(a.v+b.v, a.r+b.r, a.x+b.x,
        a.rr+b.rr, a.rx+b.rx, a.xx+b.xx)
end

@inline function Base.:+(a::Jet, b::Real)
    Jet(a.v+b, a.r, a.x, a.rr, a.rx, a.xx)
end

@inline Base.:+(a::Real, b::Jet) = b + a

@inline function Base.:-(a::Jet)
    Jet(-a.v, -a.r, -a.x, -a.rr, -a.rx, -a.xx)
end

@inline Base.:-(a::Jet, b::Jet) = a + (-b)
@inline Base.:-(a::Jet, b::Real) = a + (-b)
@inline Base.:-(a::Real, b::Jet) = a + (-b)

@inline function Base.:*(a::Jet, b::Real)
    Jet(a.v*b, a.r*b, a.x*b, a.rr*b, a.rx*b, a.xx*b)
end

@inline Base.:*(a::Real, b::Jet) = b * a

@inline function Base.:*(a::Jet, b::Jet)
    Jet(a.v*b.v,
        a.r*b.v + a.v*b.r,
        a.x*b.v + a.v*b.x,
        a.rr*b.v + 2.0*a.r*b.r + a.v*b.rr,
        a.rx*b.v + a.r*b.x + a.x*b.r + a.v*b.rx,
        a.xx*b.v + 2.0*a.x*b.x + a.v*b.xx)
end

@inline function _unary(a::Jet, f, d, dd)
    Jet(f, d*a.r, d*a.x,
        d*a.rr + dd*a.r*a.r,
        d*a.rx + dd*a.r*a.x,
        d*a.xx + dd*a.x*a.x)
end

@inline function Base.inv(a::Jet)
    b = inv(a.v)
    _unary(a, b, -b*b, 2.0*b*b*b)
end

@inline Base.:/(a::Jet, b::Jet) = a * inv(b)
@inline Base.:/(a::Jet, b::Real) = a * inv(b)
@inline Base.:/(a::Real, b::Jet) = a * inv(b)

@inline function Base.exp(a::Jet)
    f = exp(a.v)
    _unary(a, f, f, f)
end

@inline function Base.log1p(a::Jet)
    d = inv(1.0 + a.v)
    _unary(a, log1p(a.v), d, -d*d)
end

@inline _sq(a) = a*a
@inline _cube(a) = a*a*a