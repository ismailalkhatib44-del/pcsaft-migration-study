# A scalar forward derivative. Used for temperature, density, and independent
# composition derivatives. No numerical differencing is used for properties.
struct D1 <: Number
    v::Float64
    d::Float64
end

Base.zero(::Type{D1}) = D1(0.0, 0.0)
Base.zero(::D1) = D1(0.0, 0.0)
Base.one(::Type{D1}) = D1(1.0, 0.0)
Base.one(::D1) = D1(1.0, 0.0)

Base.:+(a::D1, b::D1) = D1(a.v + b.v, a.d + b.d)
Base.:+(a::D1, b::Real) = D1(a.v + b, a.d)
Base.:+(a::Real, b::D1) = b + a
Base.:-(a::D1) = D1(-a.v, -a.d)
Base.:-(a::D1, b::D1) = D1(a.v - b.v, a.d - b.d)
Base.:-(a::D1, b::Real) = D1(a.v - b, a.d)
Base.:-(a::Real, b::D1) = D1(a - b.v, -b.d)

Base.:*(a::D1, b::D1) = D1(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::D1, b::Real) = D1(a.v * b, a.d * b)
Base.:*(a::Real, b::D1) = b * a

function Base.:/(a::D1, b::D1)
    v = a.v / b.v
    return D1(v, (a.d - v * b.d) / b.v)
end
Base.:/(a::D1, b::Real) = D1(a.v / b, a.d / b)
Base.:/(a::Real, b::D1) = D1(a / b.v, -(a / b.v) * b.d / b.v)
Base.inv(a::D1) = 1.0 / a

function Base.:^(a::D1, n::Integer)
    n == 0 && return one(a)
    return D1(a.v^n, n * a.v^(n - 1) * a.d)
end

Base.exp(a::D1) = D1(exp(a.v), exp(a.v) * a.d)
Base.log(a::D1) = D1(log(a.v), a.d / a.v)
Base.log1p(a::D1) = D1(log1p(a.v), a.d / (1.0 + a.v))