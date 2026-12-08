# Second-order univariate forward differentiation.
# d and dd denote actual first and second derivatives, not Taylor coefficients.
# Density, temperature, and each unconstrained composition variable are seeded
# separately. No numerical differentiation is used for thermodynamic properties.

struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

Base.zero(::Jet) = Jet(0.0, 0.0, 0.0)
Base.zero(::Type{Jet}) = Jet(0.0, 0.0, 0.0)
Base.one(::Jet) = Jet(1.0, 0.0, 0.0)
Base.one(::Type{Jet}) = Jet(1.0, 0.0, 0.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = Jet(a.v - b.v, a.d - b.d, a.dd - b.dd)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = Jet(a - b.v, -b.d, -b.dd)

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd,
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    u = 1.0 / a.v
    return Jet(u, -a.d * u^2, 2.0 * a.d^2 * u^3 - a.dd * u^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * (1.0 / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n < 0 && return inv(a^(-n))
    result = one(a)
    base = a
    power = n
    while power > 0
        if isodd(power)
            result = result * base
        end
        power = power >> 1
        if power > 0
            base = base * base
        end
    end
    return result
end

function Base.exp(a::Jet)
    e = exp(a.v)
    return Jet(e, e * a.d, e * (a.dd + a.d^2))
end

function Base.log(a::Jet)
    u = 1.0 / a.v
    return Jet(log(a.v), a.d * u, a.dd * u - (a.d * u)^2)
end

function Base.log1p(a::Jet)
    u = 1.0 / (1.0 + a.v)
    return Jet(log1p(a.v), a.d * u, a.dd * u - (a.d * u)^2)
end