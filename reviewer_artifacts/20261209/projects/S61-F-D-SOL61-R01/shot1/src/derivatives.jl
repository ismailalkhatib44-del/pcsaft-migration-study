# Small second-order forward differentiation implementation.
# A Jet carries derivatives with respect to independent scalar variables.
# Arrays in a Jet are never modified after construction.

struct Jet
    v::Float64
    g::Vector{Float64}
    h::Matrix{Float64}
end

function seed(v::Real, i::Int, n::Int)
    g = zeros(n)
    g[i] = 1.0
    return Jet(Float64(v), g, zeros(n, n))
end

value(a::Jet) = a.v
value(a::Real) = Float64(a)

Base.isfinite(a::Jet) =
    isfinite(a.v) && all(isfinite, a.g) && all(isfinite, a.h)

Base.zero(a::Jet) = Jet(0.0, zeros(length(a.g)), zeros(size(a.h)))

function Base.:+(a::Jet, b::Jet)
    length(a.g) == length(b.g) || throw(DimensionMismatch("Jet dimensions"))
    return Jet(a.v + b.v, a.g + b.g, a.h + b.h)
end
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.g, a.h)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.g, -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet, b::Jet)
    length(a.g) == length(b.g) || throw(DimensionMismatch("Jet dimensions"))
    g = b.v .* a.g + a.v .* b.g
    h = b.v .* a.h + a.v .* b.h +
        a.g * transpose(b.g) + b.g * transpose(a.g)
    return Jet(a.v * b.v, g, h)
end
function Base.:*(a::Jet, b::Real)
    c = Float64(b)
    return Jet(a.v * c, c .* a.g, c .* a.h)
end
Base.:*(a::Real, b::Jet) = b * a

function unary_jet(a::Jet, v::Float64, d1::Float64, d2::Float64)
    return Jet(v, d1 .* a.g,
               d1 .* a.h + d2 .* (a.g * transpose(a.g)))
end

function Base.inv(a::Jet)
    v = inv(a.v)
    return unary_jet(a, v, -v^2, 2.0 * v^3)
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))

function Base.:^(a::Jet, p::Integer)
    p == 0 && return Jet(1.0, zeros(length(a.g)), zeros(size(a.h)))
    p == 1 && return a
    return unary_jet(a, a.v^p, p * a.v^(p - 1),
                     p * (p - 1) * a.v^(p - 2))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return unary_jet(a, v, v, v)
end
Base.log(a::Jet) = unary_jet(a, log(a.v), inv(a.v), -inv(a.v)^2)
function Base.log1p(a::Jet)
    d = inv(1.0 + a.v)
    return unary_jet(a, log1p(a.v), d, -d^2)
end