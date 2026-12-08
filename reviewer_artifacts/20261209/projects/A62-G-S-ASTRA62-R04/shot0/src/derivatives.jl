# Second-order forward differentiation in two independent directions.
# r is a fractional density displacement. s is either an unconstrained
# binary composition displacement or a fractional temperature displacement.
# The second derivatives are actual derivatives, without factorial scaling.

struct Jet
    v::Float64
    r::Float64
    s::Float64
    rr::Float64
    rs::Float64
    ss::Float64
end

@inline _radial(v::Float64) = Jet(v, v, 0.0, 0.0, 0.0, 0.0)
@inline _secondary(v::Float64, d::Float64) = Jet(v, 0.0, d, 0.0, 0.0, 0.0)

@inline function Base.:+(a::Jet, b::Jet)
    Jet(a.v+b.v, a.r+b.r, a.s+b.s,
        a.rr+b.rr, a.rs+b.rs, a.ss+b.ss)
end

@inline function Base.:+(a::Jet, b::Real)
    Jet(a.v+b, a.r, a.s, a.rr, a.rs, a.ss)
end

@inline Base.:+(a::Real, b::Jet) = b + a

@inline function Base.:-(a::Jet)
    Jet(-a.v, -a.r, -a.s, -a.rr, -a.rs, -a.ss)
end

@inline Base.:-(a::Jet, b::Jet) = a + (-b)
@inline Base.:-(a::Jet, b::Real) = a + (-b)
@inline Base.:-(a::Real, b::Jet) = a + (-b)

@inline function Base.:*(a::Jet, b::Real)
    Jet(a.v*b, a.r*b, a.s*b, a.rr*b, a.rs*b, a.ss*b)
end

@inline Base.:*(a::Real, b::Jet) = b * a

@inline function Base.:*(a::Jet, b::Jet)
    Jet(a.v*b.v,
        a.r*b.v + a.v*b.r,
        a.s*b.v + a.v*b.s,
        a.rr*b.v + 2.0*a.r*b.r + a.v*b.rr,
        a.rs*b.v + a.r*b.s + a.s*b.r + a.v*b.rs,
        a.ss*b.v + 2.0*a.s*b.s + a.v*b.ss)
end

@inline function _compose(a::Jet, v::Float64, d::Float64, dd::Float64)
    Jet(v, d*a.r, d*a.s,
        d*a.rr + dd*a.r*a.r,
        d*a.rs + dd*a.r*a.s,
        d*a.ss + dd*a.s*a.s)
end

@inline function Base.inv(a::Jet)
    t = inv(a.v)
    _compose(a, t, -t*t, 2.0*t*t*t)
end

@inline Base.:/(a::Jet, b::Real) = a * inv(b)
@inline Base.:/(a::Real, b::Jet) = a * inv(b)
@inline Base.:/(a::Jet, b::Jet) = a * inv(b)

@inline function Base.exp(a::Jet)
    v = exp(a.v)
    _compose(a, v, v, v)
end

@inline function Base.log1p(a::Jet)
    d = inv(1.0+a.v)
    _compose(a, log1p(a.v), d, -d*d)
end