# Small, internal, second-order forward differentiation algebra.
# Derivatives are ordinary derivatives, not Taylor coefficients.
struct Jet{N} <: Number
    v::Float64
    d::NTuple{N,Float64}
    h::NTuple{N,NTuple{N,Float64}}
end

function constant_jet(v::Real, ::Val{N}) where {N}
    z = ntuple(i -> 0.0, Val(N))
    Jet{N}(Float64(v), z, ntuple(i -> z, Val(N)))
end

function variable_jet(v::Real, ::Val{N}, index::Int) where {N}
    z = ntuple(i -> 0.0, Val(N))
    d = ntuple(i -> i == index ? 1.0 : 0.0, Val(N))
    Jet{N}(Float64(v), d, ntuple(i -> z, Val(N)))
end

Base.zero(::Type{Jet{N}}) where {N} = constant_jet(0.0, Val(N))
Base.zero(::Jet{N}) where {N} = zero(Jet{N})
Base.one(::Type{Jet{N}}) where {N} = constant_jet(1.0, Val(N))
Base.one(::Jet{N}) where {N} = one(Jet{N})

function Base.:+(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.v + b.v,
        ntuple(i -> a.d[i] + b.d[i], Val(N)),
        ntuple(i -> ntuple(j -> a.h[i][j] + b.h[i][j], Val(N)), Val(N)))
end

Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v + Float64(b), a.d, a.h)
Base.:+(a::Real, b::Jet) = b + a

function Base.:-(a::Jet{N}) where {N}
    Jet{N}(-a.v, ntuple(i -> -a.d[i], Val(N)),
        ntuple(i -> ntuple(j -> -a.h[i][j], Val(N)), Val(N)))
end

Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.v * b.v,
        ntuple(i -> a.d[i] * b.v + a.v * b.d[i], Val(N)),
        ntuple(i -> ntuple(j ->
            a.h[i][j] * b.v + a.v * b.h[i][j] +
            a.d[i] * b.d[j] + a.d[j] * b.d[i], Val(N)), Val(N)))
end

function Base.:*(a::Jet{N}, b::Real) where {N}
    c = Float64(b)
    Jet{N}(a.v * c, ntuple(i -> a.d[i] * c, Val(N)),
        ntuple(i -> ntuple(j -> a.h[i][j] * c, Val(N)), Val(N)))
end

Base.:*(a::Real, b::Jet) = b * a

function compose_jet(a::Jet{N}, value, first, second) where {N}
    Jet{N}(value,
        ntuple(i -> first * a.d[i], Val(N)),
        ntuple(i -> ntuple(j ->
            first * a.h[i][j] + second * a.d[i] * a.d[j],
            Val(N)), Val(N)))
end

function Base.inv(a::Jet)
    v = inv(a.v)
    compose_jet(a, v, -v^2, 2.0 * v^3)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, k::Integer)
    k == 0 && return one(a)
    k == 1 && return a
    k < 0 && return inv(a)^(-k)
    compose_jet(a, a.v^k, k * a.v^(k - 1),
        k * (k - 1) * a.v^(k - 2))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    compose_jet(a, v, v, v)
end

Base.log(a::Jet) = compose_jet(a, log(a.v), inv(a.v), -inv(a.v)^2)
Base.log1p(a::Jet) =
    compose_jet(a, log1p(a.v), inv(1.0 + a.v), -inv(1.0 + a.v)^2)