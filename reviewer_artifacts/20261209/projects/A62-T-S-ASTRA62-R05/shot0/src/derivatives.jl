# A second-order Taylor jet in two independent directions.
#
# r is a relative density perturbation or a relative temperature
# perturbation. x is an independent binary mole-fraction perturbation.
# The second derivatives have their ordinary, unscaled values.
#
# Keeping this small scalar type private allows the Helmholtz expression
# to be used for pressure, caloric properties, and phase equilibrium.

struct Jet
    v::Float64
    r::Float64
    x::Float64
    rr::Float64
    rx::Float64
    xx::Float64
end

@inline _radial(v::Float64) = Jet(v, v, 0.0, 0.0, 0.0, 0.0)
@inline _fraction(v::Float64, dx::Float64) = Jet(v, 0.0, dx, 0.0, 0.0, 0.0)

@inline function Base.:+(a::Jet, b::Jet)
    Jet(a.v + b.v, a.r + b.r, a.x + b.x,
        a.rr + b.rr, a.rx + b.rx, a.xx + b.xx)
end

@inline function Base.:+(a::Jet, b::Real)
    Jet(a.v + b, a.r, a.x, a.rr, a.rx, a.xx)
end

@inline Base.:+(a::Real, b::Jet) = b + a

@inline function Base.:-(a::Jet)
    Jet(-a.v, -a.r, -a.x, -a.rr, -a.rx, -a.xx)
end

@inline Base.:-(a::Jet, b::Jet) = a + (-b)
@inline Base.:-(a::Jet, b::Real) = a + (-b)
@inline Base.:-(a::Real, b::Jet) = (-b) + a

@inline function Base.:*(a::Jet, b::Jet)
    Jet(a.v * b.v,
        a.r * b.v + a.v * b.r,
        a.x * b.v + a.v * b.x,
        a.rr * b.v + 2.0 * a.r * b.r + a.v * b.rr,
        a.rx * b.v + a.r * b.x + a.x * b.r + a.v * b.rx,
        a.xx * b.v + 2.0 * a.x * b.x + a.v * b.xx)
end

@inline function Base.:*(a::Jet, b::Real)
    Jet(a.v * b, a.r * b, a.x * b,
        a.rr * b, a.rx * b, a.xx * b)
end

@inline Base.:*(a::Real, b::Jet) = b * a

@inline function _chain(a::Jet, f::Float64, fp::Float64, fpp::Float64)
    Jet(f, fp * a.r, fp * a.x,
        fp * a.rr + fpp * a.r * a.r,
        fp * a.rx + fpp * a.r * a.x,
        fp * a.xx + fpp * a.x * a.x)
end

@inline function Base.inv(a::Jet)
    z = inv(a.v)
    _chain(a, z, -z * z, 2.0 * z * z * z)
end

@inline Base.:/(a::Jet, b::Jet) = a * inv(b)
@inline Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
@inline Base.:/(a::Real, b::Jet) = a * inv(b)

@inline function Base.exp(a::Jet)
    z = exp(a.v)
    _chain(a, z, z, z)
end

@inline function Base.log1p(a::Jet)
    z = inv(1.0 + a.v)
    _chain(a, log1p(a.v), z, -z * z)
end