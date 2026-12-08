# A scalar second-order forward derivative. The third field is the
# second derivative, not a Taylor coefficient. This small internal type
# differentiates the same Helmholtz expression for every property.
struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)
seed(v::Real) = Jet(Float64(v), 1.0, 0.0)

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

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
    a.dd * b.v + 2 * a.d * b.d + a.v * b.dd,
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    w = inv(a.v)
    Jet(w, -a.d * w^2, 2 * a.d^2 * w^3 - a.dd * w^2)
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    Jet(a.v^n, n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::Jet)
    e = exp(a.v)
    Jet(e, e * a.d, e * (a.dd + a.d^2))
end

function Base.log(a::Jet)
    Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::Jet)
    w = 1 + a.v
    Jet(log1p(a.v), a.d / w, a.dd / w - (a.d / w)^2)
end