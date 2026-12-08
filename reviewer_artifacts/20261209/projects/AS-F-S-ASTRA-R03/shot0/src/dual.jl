# Small, internal forward derivative type. No numerical differentiation is
# used for the thermodynamic first derivatives.
struct D1 <: Number
    v::Float64
    d::Float64
end

_value(a::Real) = Float64(a)
_value(a::D1) = a.v

Base.zero(::Type{D1}) = D1(0.0, 0.0)
Base.zero(::D1) = D1(0.0, 0.0)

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
function Base.:/(a::Real, b::D1)
    v = a / b.v
    return D1(v, -v * b.d / b.v)
end

function Base.:^(a::D1, n::Integer)
    n == 0 && return D1(1.0, 0.0)
    n == 1 && return a
    return D1(a.v^n, n * a.v^(n - 1) * a.d)
end

function Base.exp(a::D1)
    v = exp(a.v)
    return D1(v, v * a.d)
end
Base.log(a::D1) = D1(log(a.v), a.d / a.v)
Base.log1p(a::D1) = D1(log1p(a.v), a.d / (1.0 + a.v))