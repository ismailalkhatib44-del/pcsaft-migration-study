# A local second-order forward derivative. The fields hold the value,
# first derivative and actual second derivative along one scalar direction.
# All thermodynamic derivatives use the same Helmholtz expression.
struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

@inline Base.:+(x::Jet, y::Jet) =
    Jet(x.v + y.v, x.d + y.d, x.dd + y.dd)
@inline Base.:+(x::Jet, y::Real) = Jet(x.v + y, x.d, x.dd)
@inline Base.:+(x::Real, y::Jet) = y + x

@inline Base.:-(x::Jet) = Jet(-x.v, -x.d, -x.dd)
@inline Base.:-(x::Jet, y::Jet) =
    Jet(x.v - y.v, x.d - y.d, x.dd - y.dd)
@inline Base.:-(x::Jet, y::Real) = Jet(x.v - y, x.d, x.dd)
@inline Base.:-(x::Real, y::Jet) = Jet(x - y.v, -y.d, -y.dd)

@inline Base.:*(x::Jet, y::Jet) =
    Jet(x.v * y.v,
        x.d * y.v + x.v * y.d,
        x.dd * y.v + 2.0 * x.d * y.d + x.v * y.dd)
@inline Base.:*(x::Jet, y::Real) = Jet(x.v * y, x.d * y, x.dd * y)
@inline Base.:*(x::Real, y::Jet) = y * x

@inline function Base.inv(x::Jet)
    r = inv(x.v)
    return Jet(r, -x.d * r * r,
               (2.0 * x.d * x.d * r - x.dd) * r * r)
end

@inline Base.:/(x::Jet, y::Jet) = x * inv(y)
@inline Base.:/(x::Jet, y::Real) = x * inv(y)
@inline Base.:/(x::Real, y::Jet) = x * inv(y)

@inline function Base.exp(x::Jet)
    e = exp(x.v)
    return Jet(e, e * x.d, e * (x.dd + x.d * x.d))
end

@inline function Base.log1p(x::Jet)
    r = inv(1.0 + x.v)
    return Jet(log1p(x.v), x.d * r, x.dd * r - (x.d * r)^2)
end