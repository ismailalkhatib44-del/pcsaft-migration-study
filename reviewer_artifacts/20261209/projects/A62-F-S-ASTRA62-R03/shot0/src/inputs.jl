# Parameters are copied into immutable tuples so calculations do not modify
# caller-owned arrays. The only independent binary interaction is k12.
struct Fluid{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    epsilon::NTuple{N,Float64}
    k12::Float64
end

function _realnumber(a, name)
    a isa Real || throw(ArgumentError("$name must be real"))
    b = Float64(a)
    isfinite(b) || throw(ArgumentError("$name must be finite"))
    return b
end

function _positive(a, name)
    b = _realnumber(a, name)
    b > 0.0 || throw(ArgumentError("$name must be positive"))
    return b
end

function _vectorcheck(a, name)
    (a isa AbstractVector || a isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    return length(a)
end

function _positive_vector(a, n, name)
    _vectorcheck(a, name) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
    return ntuple(i -> _positive(a[i], "$name[$i]"), n)
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    n = _vectorcheck(x, "composition")
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))

    fractions = ntuple(i -> _realnumber(x[i], "x[$i]"), n)
    all(v -> 0.0 <= v <= 1.0, fractions) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx = ntuple(i -> fractions[i] / total, n)

    mm = _positive_vector(m, n, "m")
    ss = _positive_vector(sigma_A, n, "sigma_A")
    ee = _positive_vector(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n,$n)"))
    for i in 1:n
        _realnumber(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have zero diagonal"))
    end

    k = 0.0
    if n == 2
        k1 = _realnumber(kij[1, 2], "kij[1,2]")
        k2 = _realnumber(kij[2, 1], "kij[2,1]")
        isapprox(k1, k2; rtol=1.0e-12, atol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k1 + 0.5 * k2
    end

    return T, xx, Fluid(mm, ss, ee, k)
end