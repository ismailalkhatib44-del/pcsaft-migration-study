module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const MOL_TO_NUMBER_A3 = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const COMPLEX_STEP = 1.0e-20

# Pair matrices contain the temperature-independent portions of the
# first and second dispersion moments, including segment multiplicities.
struct Fluid
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _finite_number(value, name)
    if !(value isa Real) || value isa Bool
        throw(ArgumentError("$name must be a real number"))
    end
    result = Float64(value)
    isfinite(result) || throw(ArgumentError("$name must be finite"))
    return result
end

function _positive(value, name)
    result = _finite_number(value, name)
    result > 0.0 || throw(ArgumentError("$name must be positive"))
    return result
end

function _vector_input(values, n, name)
    if !(values isa AbstractVector || values isa Tuple)
        throw(ArgumentError("$name must be a vector"))
    end
    length(values) == n ||
        throw(ArgumentError("$name must contain $n entries"))
    return Float64[_finite_number(v, name) for v in values]
end

function _positive_vector(values, n, name)
    result = _vector_input(values, n, name)
    all(v -> v > 0.0, result) ||
        throw(ArgumentError("every entry of $name must be positive"))
    return result
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    if !(x isa AbstractVector || x isa Tuple)
        throw(ArgumentError("x must be a mole-fraction vector"))
    end
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))

    fractions = _vector_input(x, n, "x")
    all(v -> 0.0 <= v <= 1.0, fractions) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    fractions ./= total

    segments = _positive_vector(m, n, "m")
    diameters = _positive_vector(sigma_A, n, "sigma_A")
    energies = _positive_vector(epsilon_K, n, "epsilon_K")

    if !(kij isa AbstractMatrix) || size(kij) != (n, n)
        throw(ArgumentError("kij must be an $n by $n matrix"))
    end
    interactions = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        interactions[i, j] = _finite_number(kij[i, j], "kij")
    end
    for i in 1:n
        iszero(interactions[i, i]) ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            interactions[i, j] == interactions[j, i] ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    pair1 = Matrix{Float64}(undef, n, n)
    pair2 = similar(pair1)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (diameters[i] + diameters[j])
        epsilonij = sqrt(energies[i] * energies[j]) *
                    (1.0 - interactions[i, j])
        weight = segments[i] * segments[j] * sigmaij^3
        pair1[i, j] = weight * epsilonij
        pair2[i, j] = weight * epsilonij^2
    end
    all(isfinite, pair1) && all(isfinite, pair2) ||
        throw(ArgumentError("pair parameters exceed numerical range"))

    return T, fractions, Fluid(segments, diameters, energies, pair1, pair2)
end

include("eos.jl")
include("states.jl")
include("bubble.jl")

end