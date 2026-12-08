# A second-order scalar forward differential. Derivatives are actual
# derivatives, not Taylor coefficients. No finite differences are used
# for pressure, chemical potentials, or caloric properties.
struct Jet
    v::Float64
    d::Float64
    d2::Float64
end

Jet(v::Real, d::Real, d2::Real) =
    Jet(Float64(v), Float64(d), Float64(d2))

Base.zero(a::Jet) = Jet(0.0, 0.0, 0.0)
Base.one(a::Jet) = Jet(1.0, 0.0, 0.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.d2 + b.d2)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.d2)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.d2)
Base.:-(a::Real, b::Jet) = Jet(a - b.v, -b.d, -b.d2)

Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v,
        a.d * b.v + a.v * b.d,
        a.d2 * b.v + 2.0 * a.d * b.d + a.v * b.d2)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.d2 * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    r = inv(a.v)
    Jet(r, -a.d * r^2, 2.0 * a.d^2 * r^3 - a.d2 * r^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    Jet(a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.d2 +
        n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::Jet)
    e = exp(a.v)
    Jet(e, e * a.d, e * (a.d2 + a.d^2))
end

function Base.log(a::Jet)
    Jet(log(a.v), a.d / a.v, a.d2 / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::Jet)
    w = 1.0 + a.v
    Jet(log1p(a.v), a.d / w, a.d2 / w - (a.d / w)^2)
end