# Directional forward differentiation. Derivatives are propagated through the
# same Helmholtz expression used for ordinary floating-point evaluations.
struct _Dual <: Number
    v::Float64
    d::Float64
end

Base.zero(::Type{_Dual}) = _Dual(0.0, 0.0)
Base.one(::Type{_Dual}) = _Dual(1.0, 0.0)
Base.zero(::_Dual) = zero(_Dual)
Base.one(::_Dual) = one(_Dual)

Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.d + b.d)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.d - b.d)
Base.:-(a::_Dual) = _Dual(-a.v, -a.d)
Base.:+(a::_Dual) = a
Base.:*(a::_Dual, b::_Dual) =
    _Dual(a.v * b.v, a.d * b.v + a.v * b.d)
function Base.:/(a::_Dual, b::_Dual)
    v = a.v / b.v
    return _Dual(v, (a.d - v * b.d) / b.v)
end

Base.:+(a::_Dual, b::Real) = a + _Dual(Float64(b), 0.0)
Base.:+(a::Real, b::_Dual) = _Dual(Float64(a), 0.0) + b
Base.:-(a::_Dual, b::Real) = a - _Dual(Float64(b), 0.0)
Base.:-(a::Real, b::_Dual) = _Dual(Float64(a), 0.0) - b
Base.:*(a::_Dual, b::Real) = a * _Dual(Float64(b), 0.0)
Base.:*(a::Real, b::_Dual) = _Dual(Float64(a), 0.0) * b
Base.:/(a::_Dual, b::Real) = a / _Dual(Float64(b), 0.0)
Base.:/(a::Real, b::_Dual) = _Dual(Float64(a), 0.0) / b

function Base.:^(a::_Dual, n::Integer)
    n == 0 && return one(_Dual)
    return _Dual(a.v^n, n * a.v^(n - 1) * a.d)
end

Base.exp(a::_Dual) = begin
    v = exp(a.v)
    _Dual(v, v * a.d)
end
Base.log(a::_Dual) = _Dual(log(a.v), a.d / a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.d / (1.0 + a.v))
Base.sqrt(a::_Dual) = begin
    v = sqrt(a.v)
    _Dual(v, a.d / (2.0 * v))
end
Base.isfinite(a::_Dual) = isfinite(a.v) && isfinite(a.d)