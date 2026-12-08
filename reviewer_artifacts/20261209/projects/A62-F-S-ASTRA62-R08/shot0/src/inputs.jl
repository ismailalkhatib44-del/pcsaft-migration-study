# Internally a pure fluid occupies the first slot, with a duplicate segment
# in the second slot at zero mole fraction. This keeps the mixing rules uniform.

struct Segment
    m::Float64
    sigma::Float64
    epsilon::Float64
end

struct Mixture
    first::Segment
    second::Segment
    kij::Float64
    n::Int
end

function _finite_real(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$label must be finite"))
    return v
end

function _positive(value, label)
    v = _finite_real(value, label)
    v > 0.0 || throw(ArgumentError("$label must be positive"))
    return v
end

function _check_vector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$label must have length $n"))
    return nothing
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "Temperature")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("Composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("Exactly one or two components are supported"))

    _check_vector(m, n, "m")
    _check_vector(sigma_A, n, "sigma_A")
    _check_vector(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))

    for i in 1:n
        _finite_real(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end

    k = 0.0
    if n == 2
        k12 = _finite_real(kij[1, 2], "kij[1,2]")
        k21 = _finite_real(kij[2, 1], "kij[2,1]")
        isapprox(k12, k21; rtol=1.0e-12, atol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k12 + 0.5 * k21
    end

    x1 = _finite_real(x[1], "x[1]")
    x2 = n == 2 ? _finite_real(x[2], "x[2]") : 0.0
    (x1 >= 0.0 && x2 >= 0.0) ||
        throw(ArgumentError("Mole fractions must be nonnegative"))
    total = x1 + x2
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("Mole fractions must sum to one"))

    s1 = Segment(_positive(m[1], "m[1]"),
                 _positive(sigma_A[1], "sigma_A[1]"),
                 _positive(epsilon_K[1], "epsilon_K[1]"))
    s2 = s1
    if n == 2
        s2 = Segment(_positive(m[2], "m[2]"),
                     _positive(sigma_A[2], "sigma_A[2]"),
                     _positive(epsilon_K[2], "epsilon_K[2]"))
    end
    return T, (x1 / total, x2 / total), Mixture(s1, s2, k, n)
end

function _molar_mass(mass, x, n)
    _check_vector(mass, n, "molar_mass_g_mol")
    m1 = _positive(mass[1], "molar_mass_g_mol[1]")
    m2 = n == 2 ? _positive(mass[2], "molar_mass_g_mol[2]") : m1
    return 0.001 * (x[1] * m1 + x[2] * m2)
end