# First derivatives in N directions, plus the second derivative in direction 1.
# Direction 1 is density. No external differentiation package is required.
struct Jet{N}
    v::Float64
    g::NTuple{N,Float64}
    h::Float64
end

function _jet(v::Real, direction::Integer, ::Val{N}) where {N}
    Jet{N}(Float64(v), ntuple(i -> i == direction ? 1.0 : 0.0, N), 0.0)
end

Base.zero(::Type{Jet{N}}) where {N} =
    Jet{N}(0.0, ntuple(_ -> 0.0, N), 0.0)
Base.one(::Type{Jet{N}}) where {N} =
    Jet{N}(1.0, ntuple(_ -> 0.0, N), 0.0)
Base.zero(a::Jet{N}) where {N} = zero(Jet{N})
Base.one(a::Jet{N}) where {N} = one(Jet{N})

_value(a::Jet) = a.v
_value(a::Real) = Float64(a)

Base.isfinite(a::Jet) = isfinite(a.v) && all(isfinite, a.g) && isfinite(a.h)

function Base.:+(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N), a.h + b.h)
end
function Base.:+(a::Jet{N}, b::Real) where {N}
    Jet{N}(a.v + Float64(b), a.g, a.h)
end
Base.:+(a::Real, b::Jet) = b + a

function Base.:-(a::Jet{N}) where {N}
    Jet{N}(-a.v, ntuple(i -> -a.g[i], N), -a.h)
end
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::Jet) = (-b) + a

function Base.:*(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(
        a.v * b.v,
        ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N),
        a.h * b.v + 2.0 * a.g[1] * b.g[1] + a.v * b.h,
    )
end
function Base.:*(a::Jet{N}, b::Real) where {N}
    c = Float64(b)
    Jet{N}(a.v * c, ntuple(i -> a.g[i] * c, N), a.h * c)
end
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet{N}) where {N}
    q = inv(a.v)
    Jet{N}(
        q,
        ntuple(i -> -a.g[i] * q * q, N),
        2.0 * a.g[1]^2 * q^3 - a.h * q^2,
    )
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = Float64(a) * inv(b)

function Base.:^(a::Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    p = a.v^n
    p1 = Float64(n) * a.v^(n - 1)
    p2 = Float64(n) * Float64(n - 1) * a.v^(n - 2)
    Jet{N}(p, ntuple(i -> p1 * a.g[i], N), p1 * a.h + p2 * a.g[1]^2)
end

function Base.exp(a::Jet{N}) where {N}
    e = exp(a.v)
    Jet{N}(e, ntuple(i -> e * a.g[i], N), e * (a.h + a.g[1]^2))
end
function Base.log(a::Jet{N}) where {N}
    q = inv(a.v)
    Jet{N}(log(a.v), ntuple(i -> a.g[i] * q, N), a.h * q - a.g[1]^2 * q^2)
end
function Base.log1p(a::Jet{N}) where {N}
    q = inv(1.0 + a.v)
    Jet{N}(log1p(a.v), ntuple(i -> a.g[i] * q, N), a.h * q - a.g[1]^2 * q^2)
end