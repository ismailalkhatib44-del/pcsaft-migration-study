# Small forward differentiation implementation. Derivatives are stored in
# fixed-size tuples. No external differentiation package is required.

struct Jet{N} <: Number
    v::Float64
    d::NTuple{N,Float64}
end

function _seed(v::Real, ::Val{N}, index::Int) where {N}
    Jet{N}(Float64(v), ntuple(k -> k == index ? 1.0 : 0.0, Val(N)))
end

Base.zero(::Type{Jet{N}}) where {N} =
    Jet{N}(0.0, ntuple(_ -> 0.0, Val(N)))
Base.one(::Type{Jet{N}}) where {N} =
    Jet{N}(1.0, ntuple(_ -> 0.0, Val(N)))
Base.zero(a::Jet{N}) where {N} = zero(Jet{N})
Base.one(a::Jet{N}) where {N} = one(Jet{N})

Base.:+(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], Val(N)))
Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet{N}) where {N} =
    Jet{N}(-a.v, ntuple(i -> -a.d[i], Val(N)))
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = (-b) + a

Base.:*(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v * b.v,
           ntuple(i -> a.d[i] * b.v + a.v * b.d[i], Val(N)))
Base.:*(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v * Float64(b),
           ntuple(i -> a.d[i] * Float64(b), Val(N)))
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet{N}) where {N}
    v = inv(a.v)
    Jet{N}(v, ntuple(i -> -a.d[i] * v * v, Val(N)))
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    n == 1 && return a
    v = a.v^n
    factor = n * a.v^(n - 1)
    Jet{N}(v, ntuple(i -> factor * a.d[i], Val(N)))
end

function Base.exp(a::Jet{N}) where {N}
    v = exp(a.v)
    Jet{N}(v, ntuple(i -> v * a.d[i], Val(N)))
end

function Base.log(a::Jet{N}) where {N}
    Jet{N}(log(a.v), ntuple(i -> a.d[i] / a.v, Val(N)))
end

function Base.log1p(a::Jet{N}) where {N}
    Jet{N}(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), Val(N)))
end

Base.isfinite(a::Jet) = isfinite(a.v) && all(isfinite, a.d)