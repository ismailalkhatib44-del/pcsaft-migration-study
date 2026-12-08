# A second-order differential in two independent directions.
# Fields contain derivatives, not Taylor coefficients.
#
# In a composition calculation, r is a relative density increment
# (rho -> rho*(1+r)) and x transfers mole fraction from species 2 to 1.
# The second direction also serves as a temperature seed in caloric work.
struct Jet
    v::Float64
    r::Float64
    x::Float64
    rr::Float64
    rx::Float64
    xx::Float64
end

@inline Jet(v::Real, r::Real, x::Real) =
    Jet(Float64(v), Float64(r), Float64(x), 0.0, 0.0, 0.0)

@inline Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, a.r + b.r, a.x + b.x,
        a.rr + b.rr, a.rx + b.rx, a.xx + b.xx)

@inline Base.:+(a::Jet, b::Real) =
    Jet(a.v + b, a.r, a.x, a.rr, a.rx, a.xx)

@inline Base.:+(a::Real, b::Jet) = b + a

@inline Base.:-(a::Jet) =
    Jet(-a.v, -a.r, -a.x, -a.rr, -a.rx, -a.xx)

@inline Base.:-(a::Jet, b::Jet) = a + (-b)
@inline Base.:-(a::Jet, b::Real) = a + (-b)
@inline Base.:-(a::Real, b::Jet) = a + (-b)

@inline function Base.:*(a::Jet, b::Jet)
    return Jet(a.v * b.v,
               a.r * b.v + a.v * b.r,
               a.x * b.v + a.v * b.x,
               a.rr * b.v + 2.0 * a.r * b.r + a.v * b.rr,
               a.rx * b.v + a.r * b.x + a.x * b.r + a.v * b.rx,
               a.xx * b.v + 2.0 * a.x * b.x + a.v * b.xx)
end

@inline Base.:*(a::Jet, b::Real) =
    Jet(a.v * b, a.r * b, a.x * b, a.rr * b, a.rx * b, a.xx * b)

@inline Base.:*(a::Real, b::Jet) = b * a

# Compose a scalar function with a differential using its first
# and second derivatives evaluated at the scalar value.
@inline function _unary(a::Jet, value, first, second)
    return Jet(value,
               first * a.r,
               first * a.x,
               first * a.rr + second * a.r * a.r,
               first * a.rx + second * a.r * a.x,
               first * a.xx + second * a.x * a.x)
end

@inline function Base.inv(a::Jet)
    u = inv(a.v)
    return _unary(a, u, -u * u, 2.0 * u * u * u)
end

@inline Base.:/(a::Jet, b::Jet) = a * inv(b)
@inline Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
@inline Base.:/(a::Real, b::Jet) = a * inv(b)

@inline function Base.exp(a::Jet)
    u = exp(a.v)
    return _unary(a, u, u, u)
end

@inline function Base.log1p(a::Jet)
    u = inv(1.0 + a.v)
    return _unary(a, log1p(a.v), u, -u * u)
end

@inline _sq(a) = a * a
@inline _cube(a) = a * a * a