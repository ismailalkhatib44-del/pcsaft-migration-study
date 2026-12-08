# A scalar and its first two derivatives along a specified direction.
# The second entry is the actual derivative, and the third is the
# actual second derivative (without a factorial).
struct Jet
    value::Float64
    d::Float64
    dd::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)

@inline Base.:+(a::Jet, b::Jet) =
    Jet(a.value + b.value, a.d + b.d, a.dd + b.dd)
@inline Base.:+(a::Jet, b::Real) = Jet(a.value + b, a.d, a.dd)
@inline Base.:+(a::Real, b::Jet) = b + a

@inline Base.:-(a::Jet) = Jet(-a.value, -a.d, -a.dd)
@inline Base.:-(a::Jet, b::Jet) =
    Jet(a.value - b.value, a.d - b.d, a.dd - b.dd)
@inline Base.:-(a::Jet, b::Real) = Jet(a.value - b, a.d, a.dd)
@inline Base.:-(a::Real, b::Jet) = Jet(a - b.value, -b.d, -b.dd)

@inline function Base.:*(a::Jet, b::Jet)
    Jet(a.value * b.value,
        a.d * b.value + a.value * b.d,
        a.dd * b.value + 2.0 * a.d * b.d + a.value * b.dd)
end

@inline Base.:*(a::Jet, b::Real) =
    Jet(a.value * b, a.d * b, a.dd * b)
@inline Base.:*(a::Real, b::Jet) = b * a

@inline function Base.inv(a::Jet)
    v = inv(a.value)
    Jet(v, -a.d * v * v, (2.0 * a.d * a.d * v - a.dd) * v * v)
end

@inline Base.:/(a::Jet, b::Jet) = a * inv(b)
@inline Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
@inline Base.:/(a::Real, b::Jet) = a * inv(b)

@inline function Base.exp(a::Jet)
    v = exp(a.value)
    Jet(v, v * a.d, v * (a.dd + a.d * a.d))
end

@inline function Base.log1p(a::Jet)
    w = inv(1.0 + a.value)
    Jet(log1p(a.value), a.d * w, (a.dd - a.d * a.d * w) * w)
end

@inline _square(a) = a * a
@inline _cube(a) = a * a * a