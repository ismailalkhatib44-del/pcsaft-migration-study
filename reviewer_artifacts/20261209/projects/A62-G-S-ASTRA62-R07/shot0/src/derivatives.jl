# A scalar carrying its first and second ordinary directional derivatives.
# The same Helmholtz expression supplies all thermodynamic derivatives.
struct _Jet
    value::Float64
    first::Float64
    second::Float64
end

_seed(x::Real) = _Jet(Float64(x), 1.0, 0.0)

Base.:+(a::_Jet, b::_Jet) =
    _Jet(a.value + b.value, a.first + b.first, a.second + b.second)

Base.:+(a::_Jet, b::Real) = _Jet(a.value + b, a.first, a.second)
Base.:+(a::Real, b::_Jet) = b + a

Base.:-(a::_Jet) = _Jet(-a.value, -a.first, -a.second)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.value * b.value,
    a.first * b.value + a.value * b.first,
    a.second * b.value + 2.0 * a.first * b.first + a.value * b.second
)

Base.:*(a::_Jet, b::Real) =
    _Jet(a.value * b, a.first * b, a.second * b)

Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    v = inv(a.value)
    d = -a.first * v * v
    return _Jet(v, d, 2.0 * a.first * a.first * v * v * v - a.second * v * v)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.exp(a::_Jet)
    v = exp(a.value)
    return _Jet(v, v * a.first, v * (a.second + a.first * a.first))
end

function Base.log1p(a::_Jet)
    v = inv(1.0 + a.value)
    return _Jet(log1p(a.value), a.first * v,
                a.second * v - (a.first * v) * (a.first * v))
end

_sq(a) = a * a
_cube(a) = a * a * a
_fourth(a) = _sq(_sq(a))