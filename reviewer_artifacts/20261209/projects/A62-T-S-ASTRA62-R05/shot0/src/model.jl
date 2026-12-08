# Gross and Sadowski (2001), Table 1.
# Each row contains the three chain-length coefficients for one power
# of the packing fraction, starting with power zero.
const COEFF_A = (
    (   0.9105631445,  -0.3084016918, -0.0906148351),
    (   0.6361281449,   0.1860531159,  0.4527842806),
    (   2.6861347891,  -2.5030047259,  0.5962700728),
    ( -26.547362491,   21.419793629,  -1.7241829131),
    (  97.759208784,  -65.255885330,  -4.1302112531),
    (-159.59154087,    83.318680481,  13.776631870),
    (  91.297774084,  -33.746922930,  -8.6728470368)
)

const COEFF_B = (
    (   0.7240946941,  -0.5755498075,   0.0976883116),
    (   2.2382791861,   0.6995095521,  -0.2557574982),
    (  -4.0025849485,   3.8925673390,  -9.1558561530),
    ( -21.003576815,  -17.215471648,   20.642075974),
    (  26.855641363,  192.67226447,   -38.804430052),
    ( 206.55133841,  -161.82646165,    93.626774077),
    (-355.60235612,  -165.20769346,   -29.666905585)
)

struct Model{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    epsilon::NTuple{N,Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _positive(z, name)
    z isa Real || throw(ArgumentError("$name must be a real number"))
    a = Float64(z)
    isfinite(a) && a > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return a
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64[z for z in v]
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _positive_vector(v, n, name)
    a = _vector(v, name)
    length(a) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
    all(z -> z > 0.0, a) ||
        throw(ArgumentError("$name entries must be strictly positive"))
    return a
end

_masses(v, n) = _positive_vector(v, n, "molar_mass_g_mol")

function _model(x, m, sigma_A, epsilon_K, kij)
    fractions = _vector(x, "x")
    n = length(fractions)
    n in (1, 2) ||
        throw(DimensionMismatch("Only one or two components are supported"))
    all(z -> 0.0 <= z <= 1.0, fractions) ||
        throw(ArgumentError("Mole fractions must lie in [0, 1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    fractions ./= total

    segments = _positive_vector(m, n, "m")
    sigma = _positive_vector(sigma_A, n, "sigma_A")
    energy = _positive_vector(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(z -> z isa Real && isfinite(z), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) || throw(ArgumentError("kij is outside Float64 range"))

    for i in 1:n
        iszero(K[i, i]) ||
            throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:(i - 1)
            isapprox(K[i, j], K[j, i], atol=1.0e-13, rtol=1.0e-13) ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * (K[i, j] + K[j, i])
            K[i, j] = k
            K[j, i] = k
        end
    end

    # A.12-A.15, with the temperature denominators applied later.
    pair1 = zeros(n, n)
    pair2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(energy[i] * energy[j]) * (1.0 - K[i, j])
        w = segments[i] * segments[j] * sij^3
        pair1[i, j] = w * eij
        pair2[i, j] = w * eij * eij
    end
    all(isfinite, pair1) && all(isfinite, pair2) ||
        throw(ArgumentError("Component parameters overflow the mixing rules"))

    return Tuple(fractions), Model(Tuple(segments), Tuple(sigma),
                                   Tuple(energy), pair1, pair2)
end

function _check_packing(eta)
    isfinite(eta) && 0.0 < eta <= MAX_ETA ||
        throw(DomainError(eta, "Packing fraction must be positive and at most pi/(3*sqrt(2))"))
    return nothing
end

_active_composition(x::NTuple{1,Float64}) = x

function _active_composition(x::NTuple{2,Float64})
    return (_fraction(x[1], 1.0), _fraction(x[2], -1.0))
end

@inline function _coefficients(table, mbar)
    u = (mbar - 1.0) / mbar
    v = u * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + u * table[i][2] + v * table[i][3], 7)
end

@inline function _polynomial(coeff, eta)
    p = coeff[7]
    for i in 6:-1:1
        p = p * eta + coeff[i]
    end
    return p
end

# Prepare all density-independent terms. The same expression accepts
# real scalars or jets carrying temperature or composition derivatives.
function _isotherm(T, x, model::Model{N}) where {N}
    d = ntuple(i -> model.sigma[i] *
               (1.0 - 0.12 * exp((-3.0 * model.epsilon[i]) / T)), N)

    m0 = 0.0 * x[1]
    m1 = m0 + 0.0 * d[1]
    m2 = m1
    m3 = m1
    s1 = m0
    s2 = m0

    for i in 1:N
        w = x[i] * model.m[i]
        di = d[i]
        m0 = m0 + w
        m1 = m1 + w * di
        m2 = m2 + w * di * di
        m3 = m3 + w * di * di * di
        for j in 1:N
            xx = x[i] * x[j]
            s1 = s1 + xx * model.pair1[i, j]
            s2 = s2 + xx * model.pair2[i, j]
        end
    end

    # Mixture moments allow the removable zero-density singularities
    # in the original hard-sphere expression to be cancelled exactly.
    u = 3.0 * m1 * m2 / (m0 * m3)
    v = m2 * m2 * m2 / (m0 * m3 * m3)
    contact = ntuple(i -> 0.5 * d[i] * m2 / m3, N)
    links = ntuple(i -> x[i] * (model.m[i] - 1.0), N)
    D = PACKING_FACTOR * m3

    p1 = 12.0 * s1 / (m3 * T)
    p2 = 6.0 * m0 * s2 / (m3 * T * T)

    return (D=D, mbar=m0, u=u, v=v, contact=contact, links=links,
            p1=p1, p2=p2, a=_coefficients(COEFF_A, m0),
            b=_coefficients(COEFF_B, m0))
end

# Dimensionless residual Helmholtz energy Ares/(RT).
# Gross and Sadowski (2001), Appendix A, A.3-A.19.
@inline function _energy(s, eta)
    q = inv(1.0 - eta)
    t = eta * q
    lq = log1p(-eta)

    # A.6 in terms of ratios of moments.
    ahs = s.u * t + s.v * t * q + (s.v - 1.0) * lq
    ahc = s.mbar * ahs

    # A.7 factorizes as g_ii = q*(1+b*t)*(1+2*b*t).
    for i in eachindex(s.links)
        z = s.contact[i] * t
        logg = log1p(z) + log1p(2.0 * z) - lq
        ahc = ahc - s.links[i] * logg
    end

    q2 = q * q
    q4 = q2 * q2
    h = inv(2.0 - eta)
    f1 = eta * (8.0 - 2.0 * eta) * q4
    f2 = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) *
         q2 * h * h
    C1 = inv(1.0 + s.mbar * f1 + (1.0 - s.mbar) * f2)

    I1 = _polynomial(s.a, eta)
    I2 = _polynomial(s.b, eta)
    adisp = -eta * (s.p1 * I1 + s.p2 * C1 * I2)
    return ahc + adisp
end

# A.33 in a normalized binary coordinate. Differentiating the entire
# chain term includes the explicit derivative of x_i*(m_i-1)*log(g_ii).
function _chemical_potentials(a::Jet, x::NTuple{1,Float64})
    return (a.v + a.r,)
end

function _chemical_potentials(a::Jet, x::NTuple{2,Float64})
    base = a.v + a.r
    return (base + x[2] * a.x, base - x[1] * a.x)
end