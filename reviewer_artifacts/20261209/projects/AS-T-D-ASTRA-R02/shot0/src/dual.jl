# Internal first-order directional differentiation. No external AD package.
# Directions are seeded separately for temperature, composition, and density.
struct Dual <: Number
    v::Float64
    d::Float64
end

Base.zero(::Dual) = Dual(0.0, 0.0)
Base.zero(::Type{Dual}) = Dual(0.0, 0.0)
Base.one(::Dual) = Dual(1.0, 0.0)
Base.one(::Type{Dual}) = Dual(1.0, 0.0)

Base.:+(a::Dual, b::Dual) = Dual(a.v + b.v, a.d + b.d)
Base.:+(a::Dual, b::Real) = Dual(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual) = Dual(-a.v, -a.d)
Base.:-(a::Dual, b::Dual) = Dual(a.v - b.v, a.d - b.d)
Base.:-(a::Dual, b::Real) = Dual(a.v - Float64(b), a.d)
Base.:-(a::Real, b::Dual) = Dual(Float64(a) - b.v, -b.d)

Base.:*(a::Dual, b::Dual) = Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::Dual, b::Real) = Dual(a.v * Float64(b), a.d * Float64(b))
Base.:*(a::Real, b::Dual) = b * a

function Base.:/(a::Dual, b::Dual)
    v = a.v / b.v
    return Dual(v, (a.d - v * b.d) / b.v)
end
Base.:/(a::Dual, b::Real) = Dual(a.v / Float64(b), a.d / Float64(b))
Base.:/(a::Real, b::Dual) = Dual(Float64(a), 0.0) / b

function Base.:^(a::Dual, n::Integer)
    n == 0 && return Dual(1.0, 0.0)
    return Dual(a.v^n, n * a.v^(n - 1) * a.d)
end

function Base.exp(a::Dual)
    v = exp(a.v)
    return Dual(v, v * a.d)
end

Base.log1p(a::Dual) = Dual(log1p(a.v), a.d / (1.0 + a.v))