# Internal forward differentiation. The gradient coordinates are
# T, log(rho), x_1, x_2. The final scalar stores the second log-density
# derivative, sufficient for analytic pressure stiffness.
struct _D
    v::Float64
    g::NTuple{4,Float64}
    h::Float64
end

_D(v::Real) = _D(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)

function _seed(v::Real, coordinate::Int; curvature=0.0)
    value = Float64(v)
    gradient = ntuple(i -> i == coordinate ? 1.0 : 0.0, 4)
    return _D(value, gradient, Float64(curvature))
end

function _density_seed(v::Real)
    value = Float64(v)
    return _D(value, (0.0, value, 0.0, 0.0), value)
end

function _lift(a::_D, value, first_derivative, second_derivative)
    gradient = ntuple(i -> first_derivative * a.g[i], 4)
    curvature = first_derivative * a.h +
                second_derivative * a.g[2]^2
    return _D(Float64(value), gradient, curvature)
end

Base.:+(a::_D, b::_D) =
    _D(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4), a.h + b.h)
Base.:+(a::_D, b::Real) = a + _D(b)
Base.:+(a::Real, b::_D) = _D(a) + b

Base.:-(a::_D) = _D(-a.v, ntuple(i -> -a.g[i], 4), -a.h)
Base.:-(a::_D, b::_D) = a + (-b)
Base.:-(a::_D, b::Real) = a - _D(b)
Base.:-(a::Real, b::_D) = _D(a) - b

function Base.:*(a::_D, b::_D)
    gradient = ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4)
    curvature = a.h * b.v + 2.0 * a.g[2] * b.g[2] + a.v * b.h
    return _D(a.v * b.v, gradient, curvature)
end
Base.:*(a::_D, b::Real) = a * _D(b)
Base.:*(a::Real, b::_D) = _D(a) * b

function Base.inv(a::_D)
    r = inv(a.v)
    return _lift(a, r, -r^2, 2.0 * r^3)
end

Base.:/(a::_D, b::_D) = a * inv(b)
Base.:/(a::_D, b::Real) = a / _D(b)
Base.:/(a::Real, b::_D) = _D(a) / b

function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0)
    n == 1 && return a
    return _lift(a, a.v^n, n * a.v^(n - 1),
                 n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::_D)
    v = exp(a.v)
    return _lift(a, v, v, v)
end

function Base.log(a::_D)
    return _lift(a, log(a.v), inv(a.v), -inv(a.v)^2)
end

function Base.log1p(a::_D)
    r = inv(1.0 + a.v)
    return _lift(a, log1p(a.v), r, -r^2)
end