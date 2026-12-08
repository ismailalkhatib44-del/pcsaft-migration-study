# A scalar second-order forward derivative.
# d1 and d2 are derivatives, not Taylor coefficients.
# This small internal type avoids a dependency on an AD package.

struct Jet
    v::Float64
    d1::Float64
    d2::Float64
end

Jet(v::Real, d1::Real = 0.0, d2::Real = 0.0) =
    Jet(Float64(v), Float64(d1), Float64(d2))

Base.zero(::Type{Jet}) = Jet(0.0, 0.0, 0.0)
Base.zero(::Jet) = zero(Jet)
Base.one(::Type{Jet}) = Jet(1.0, 0.0, 0.0)
Base.one(::Jet) = one(Jet)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d1, a.d2)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d1, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d1, a.d2)
Base.:-(a::Real, b::Jet) = Jet(a - b.v, -b.d1, -b.d2)

Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v,
        a.d1 * b.v + a.v * b.d1,
        a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d1 * b, a.d2 * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    iv = inv(a.v)
    return Jet(iv, -a.d1 * iv^2,
               2.0 * a.d1^2 * iv^3 - a.d2 * iv^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n < 0 && return inv(a)^(-n)
    result = one(a)
    base = a
    k = n
    while k > 0
        if isodd(k)
            result = result * base
        end
        k = k ÷ 2
        if k > 0
            base = base * base
        end
    end
    return result
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v * a.d1, v * (a.d2 + a.d1^2))
end

function Base.log(a::Jet)
    return Jet(log(a.v), a.d1 / a.v,
               a.d2 / a.v - (a.d1 / a.v)^2)
end

function Base.log1p(a::Jet)
    denominator = 1.0 + a.v
    return Jet(log1p(a.v), a.d1 / denominator,
               a.d2 / denominator - (a.d1 / denominator)^2)
end