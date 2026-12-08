# Gross and Sadowski (2001), Table 1, using the additional digits in PERTPAR.
# The original second-integral coefficients include the indicated row factors.
const A_COEFF = (
    (   0.91056314451539,  -0.30840169182720, -0.09061483509767),
    (   0.63612814494991,   0.18605311591713,  0.45278428063920),
    (   2.68613478913903,  -2.50300472586548,  0.59627007280101),
    ( -26.5473624914884,   21.4197936296668,  -1.72418291311787),
    (  97.7592087835073,  -65.2558853303492,  -4.13021125311661),
    (-159.591540865600,    83.3186804808856,  13.7766318697211),
    (  91.2977740839123,  -33.7469229297323,  -8.67284703679646)
)

const B_COEFF = (
    (  0.72409469413165,     -0.57554980753450,     0.09768831158356),
    (  1.11913959304690 * 2,  0.34975477607218 * 2, -0.12787874908050 * 2),
    ( -1.33419498282114 * 3,  1.29752244631769 * 3, -3.05195205099107 * 3),
    ( -5.25089420371162 * 4, -4.30386791194303 * 4,  5.16051899359931 * 4),
    (  5.37112827253230 * 5, 38.5344528930499 * 5,  -7.76088601041257 * 5),
    ( 34.4252230677698 * 6, -26.9710769414608 * 6,  15.6044623461691 * 6),
    (-50.8003365888685 * 7, -23.6010990650801 * 7,  -4.23812936930675 * 7)
)

struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    epsilon::NTuple{2,Float64}
    kij::Float64
end

function _realvalue(a, name)
    (a isa Real && !(a isa Bool)) ||
        throw(ArgumentError("$name must be a real number"))
    v = Float64(a)
    isfinite(v) || throw(ArgumentError("$name must be finite"))
    return v
end

function _positive(a, name)
    v = _realvalue(a, name)
    v > 0.0 || throw(ArgumentError("$name must be positive"))
    return v
end

function _checkvector(v, n, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$name must contain $n entries"))
    return nothing
end

# Duplicate the pure component internally with a zero second mole fraction.
# This permits one equation kernel for both supported system sizes.
function _positive_pair(v, n, name)
    _checkvector(v, n, name)
    a = _positive(v[1], name)
    b = n == 1 ? a : _positive(v[2], name)
    return (a, b)
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("x must be a mole-fraction vector"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))

    x1 = _realvalue(x[1], "mole fraction")
    x2 = n == 1 ? 0.0 : _realvalue(x[2], "mole fraction")
    (0.0 <= x1 <= 1.0 && 0.0 <= x2 <= 1.0) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = x1 + x2
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    fractions = (x1 / total, x2 / total)

    mp = _positive_pair(m, n, "m")
    sp = _positive_pair(sigma_A, n, "sigma_A")
    ep = _positive_pair(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n
        _realvalue(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _realvalue(kij[1, 2], "kij")
        k21 = _realvalue(kij[2, 1], "kij")
        isapprox(k12, k21; atol=1.0e-12, rtol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k12 + 0.5 * k21
    end
    return Fluid(n, mp, sp, ep, k), fractions
end