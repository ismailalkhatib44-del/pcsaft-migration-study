# Small, internal forward derivative type. No third-party AD dependency.
struct D <: Number
    v::Float64
    g::Vector{Float64}
end

function seed(v::Real, n::Int, i::Int)
    g = zeros(n)
    g[i] = 1.0
    D(Float64(v), g)
end

value(a::D) = a.v
value(a::Real) = Float64(a)

Base.:+(a::D, b::D) = D(a.v + b.v, a.g + b.g)
Base.:+(a::D, b::Real) = D(a.v + b, copy(a.g))
Base.:+(a::Real, b::D) = b + a
Base.:-(a::D) = D(-a.v, -a.g)
Base.:-(a::D, b::D) = D(a.v - b.v, a.g - b.g)
Base.:-(a::D, b::Real) = D(a.v - b, copy(a.g))
Base.:-(a::Real, b::D) = D(a - b.v, -b.g)
Base.:*(a::D, b::D) = D(a.v * b.v, b.v * a.g + a.v * b.g)
Base.:*(a::D, b::Real) = D(a.v * b, a.g * b)
Base.:*(a::Real, b::D) = b * a
Base.:/(a::D, b::D) = D(a.v / b.v, (a.g - (a.v / b.v) * b.g) / b.v)
Base.:/(a::D, b::Real) = D(a.v / b, a.g / b)
Base.:/(a::Real, b::D) = D(a / b.v, (-a / b.v^2) * b.g)

function Base.:^(a::D, b::Integer)
    b == 0 && return D(1.0, zeros(length(a.g)))
    D(a.v^b, (b * a.v^(b - 1)) * a.g)
end

Base.exp(a::D) = D(exp(a.v), exp(a.v) * a.g)
Base.log(a::D) = D(log(a.v), a.g / a.v)
Base.log1p(a::D) = D(log1p(a.v), a.g / (1 + a.v))
Base.sqrt(a::D) = D(sqrt(a.v), a.g / (2 * sqrt(a.v)))