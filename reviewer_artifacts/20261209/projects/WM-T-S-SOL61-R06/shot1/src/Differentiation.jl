# First-order forward differentiation, implemented locally using standard Julia.
# Independent coordinates are molar density, temperature, and unconstrained x_i.
struct Jet <: Number
    v::Float64
    g::Vector{Float64}
end

value(x::Real) = Float64(x)
value(x::Jet) = x.v

function seed(x::Real, n::Integer, k::Integer)
    g = zeros(Float64, n)
    g[k] = 1.0
    return Jet(Float64(x), g)
end

Base.zero(x::Jet) = Jet(0.0, zeros(length(x.g)))
Base.one(x::Jet) = Jet(1.0, zeros(length(x.g)))

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.g + b.g)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, copy(a.g))
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.g)
Base.:-(a::Jet, b::Jet) = Jet(a.v - b.v, a.g - b.g)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, copy(a.g))
Base.:-(a::Real, b::Jet) = Jet(a - b.v, -b.g)
Base.:*(a::Jet, b::Jet) = Jet(a.v * b.v, b.v * a.g + a.v * b.g)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.g * b)
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) =
    Jet(a.v / b.v, (a.g - (a.v / b.v) * b.g) / b.v)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.g / b)
Base.:/(a::Real, b::Jet) = Jet(a / b.v, (-a / b.v^2) * b.g)
Base.inv(a::Jet) = 1.0 / a

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    return Jet(a.v^n, (n * a.v^(n - 1)) * a.g)
end

Base.exp(a::Jet) = Jet(exp(a.v), exp(a.v) * a.g)
Base.log(a::Jet) = Jet(log(a.v), a.g / a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.g / (1 + a.v))
Base.sqrt(a::Jet) = Jet(sqrt(a.v), a.g / (2 * sqrt(a.v)))