# A scalar second-order directional derivative. The third field is the
# actual second derivative, not a Taylor-series coefficient.
struct D2
    v::Float64
    d::Float64
    dd::Float64
end

D2(a::Real) = D2(Float64(a), 0.0, 0.0)

Base.zero(::Type{D2}) = D2(0.0)
Base.zero(::D2) = D2(0.0)
Base.one(::Type{D2}) = D2(1.0)
Base.one(::D2) = D2(1.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::D2, b::Real) = D2(a.v + Float64(b), a.d, a.dd)
Base.:+(a::Real, b::D2) = b + a

Base.:-(a::D2) = D2(-a.v, -a.d, -a.dd)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:-(a::D2, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::D2) = D2(a) - b

function Base.:*(a::D2, b::D2)
    D2(a.v * b.v,
       a.d * b.v + a.v * b.d,
       a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
end

function Base.:*(a::D2, b::Real)
    c = Float64(b)
    D2(a.v * c, a.d * c, a.dd * c)
end

Base.:*(a::Real, b::D2) = b * a

function Base.inv(a::D2)
    q = inv(a.v)
    D2(q, -a.d * q^2, 2.0 * a.d^2 * q^3 - a.dd * q^2)
end

Base.:/(a::D2, b::D2) = a * inv(b)
Base.:/(a::D2, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::D2) = D2(a) * inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    D2(a.v^n,
       n * a.v^(n - 1) * a.d,
       n * (n - 1) * a.v^(n - 2) * a.d^2 +
       n * a.v^(n - 1) * a.dd)
end

function Base.exp(a::D2)
    e = exp(a.v)
    D2(e, e * a.d, e * (a.dd + a.d^2))
end

function Base.log(a::D2)
    q = inv(a.v)
    D2(log(a.v), a.d * q, a.dd * q - a.d^2 * q^2)
end

function Base.log1p(a::D2)
    q = inv(1.0 + a.v)
    D2(log1p(a.v), a.d * q, a.dd * q - a.d^2 * q^2)
end

Base.isfinite(a::D2) = isfinite(a.v) && isfinite(a.d) && isfinite(a.dd)