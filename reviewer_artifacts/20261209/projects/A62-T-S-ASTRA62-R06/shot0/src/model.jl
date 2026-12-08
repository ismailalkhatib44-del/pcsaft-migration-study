# Gross and Sadowski (2001), Table 1.
# Rows correspond to powers of the packing fraction from zero through six.
const A_TABLE = (
    (   0.9105631445,  -0.3084016918, -0.0906148351),
    (   0.6361281449,   0.1860531159,  0.4527842806),
    (   2.6861347891,  -2.5030047259,  0.5962700728),
    ( -26.547362491,   21.419793629,  -1.7241829131),
    (  97.759208784,  -65.255885330,  -4.1302112531),
    (-159.59154087,    83.318680481,  13.776631870),
    (  91.297774084,  -33.746922930,  -8.6728470368)
)

const B_TABLE = (
    (   0.7240946941,   -0.5755498075,   0.0976883116),
    (   2.2382791861,    0.6995095521,  -0.2557574982),
    (  -4.0025849485,    3.8925673390,  -9.1558561530),
    ( -21.003576815,   -17.215471648,   20.642075974),
    (  26.855641363,   192.67226447,   -38.804430052),
    ( 206.55133841,   -161.82646165,    93.626774077),
    (-355.60235612,   -165.20769346,   -29.666905585)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(values, n, name)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    length(values) == n ||
        throw(DimensionMismatch("$name must contain $n entries"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64[v for v in values]
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _positive_vector(values, n, name)
    v = _vector(values, n, name)
    all(t -> t > 0.0, v) ||
        throw(ArgumentError("$name entries must be positive"))
    return v
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("x must be a mole fraction vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("Exactly one or two components are supported"))

    composition = _vector(x, n, "x")
    all(v -> 0.0 <= v <= 1.0, composition) ||
        throw(ArgumentError("Mole fractions must lie in [0, 1]"))
    total = sum(composition)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    composition ./= total

    segments = _positive_vector(m, n, "m")
    diameters = _positive_vector(sigma_A, n, "sigma_A")
    energies = _positive_vector(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real values"))
    k = Matrix{Float64}(kij)
    all(isfinite, k) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        iszero(k[i, i]) ||
            throw(ArgumentError("The diagonal of kij must be zero"))
        for j in 1:(i - 1)
            k[i, j] == k[j, i] ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return composition, Parameters(segments, diameters, energies, k)
end

function _coefficients(table, mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + f1 * table[i][2] +
                       f2 * table[i][3], 7)
end

# Evaluate a polynomial and its first derivative simultaneously.
@inline function _poly(c, t)
    value = c[7] + zero(t)
    derivative = zero(value)
    for j in 6:-1:1
        derivative = derivative * t + value
        value = value * t + c[j]
    end
    return value, derivative
end

# Prepare the density-independent quantities for an isotherm and composition.
# The arithmetic also supports complex perturbations of T or x.
function _isotherm(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    w = [x[i] * p.m[i] for i in 1:n]
    mbar = sum(w)
    M1 = sum(w[i] * d[i] for i in 1:n)
    M2 = sum(w[i] * d[i]^2 for i in 1:n)
    M3 = sum(w[i] * d[i]^3 for i in 1:n)

    # eta = pack * rho_mol_m3, with segment diameters in angstroms.
    pack = (pi / 6.0) * NUMBER_DENSITY_FACTOR * M3

    # Ratios of diameter moments remove apparent singularities at zero density.
    H = 3.0 * M1 * M2 / (mbar * M3)
    B = M2^3 / (mbar * M3^2)
    c = [0.5 * d[i] * M2 / M3 for i in 1:n]
    links = [x[i] * (p.m[i] - 1.0) for i in 1:n]

    # A.12-A.15, including both orders of every unlike pair.
    S1 = zero(T * x[1])
    S2 = zero(T * x[1])
    for i in 1:n
        for j in 1:n
            sij = 0.5 * (p.sigma[i] + p.sigma[j])
            eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
                  (1.0 - p.kij[i, j]) / T
            weight = w[i] * w[j] * sij^3
            S1 += weight * eij
            S2 += weight * eij^2
        end
    end

    # pi * number_density = 6 * eta / M3.
    D1 = 12.0 * S1 / M3
    D2 = 6.0 * mbar * S2 / M3
    ca = _coefficients(A_TABLE, mbar)
    cb = _coefficients(B_TABLE, mbar)

    return (pack=pack, mbar=mbar, H=H, B=B, c=c, links=links,
            D1=D1, D2=D2, ca=ca, cb=cb)
end

# Inverse hard-chain compressibility correction and its eta derivative.
# Gross and Sadowski, A.11 and A.31.
@inline function _correction(mbar, t)
    u = 1.0 - t
    v = 2.0 - t
    f = t * (8.0 - 2.0 * t) / u^4
    g = t * (20.0 + t * (-27.0 + t * (12.0 - 2.0 * t))) /
        (u * v)^2
    C = inv(1.0 + mbar * f + (1.0 - mbar) * g)

    df = (8.0 + t * (20.0 - 4.0 * t)) / u^5
    dg = (40.0 + t * (-48.0 + t * (12.0 + 2.0 * t))) /
         (u * v)^3
    dC = -C^2 * (mbar * df + (1.0 - mbar) * dg)
    return C, dC
end

@inline _logone(z::Real) = log1p(z)
@inline _logone(z::Complex) = log(1.0 + z)

# Dimensionless residual molar Helmholtz energy Ares/(R*T).
# The contact value in A.7 factors into
# g_ii = (1 + c_i*v)*(1 + 2*c_i*v)/(1 - eta), v = eta/(1 - eta).
function _helmholtz(q, t)
    u = inv(1.0 - t)
    v = t * u
    logfree = _logone(-t)

    ahs = q.H * v + q.B * t * u^2 + (q.B - 1.0) * logfree
    ahc = q.mbar * ahs
    for i in eachindex(q.c)
        cv = q.c[i] * v
        logg = -logfree + _logone(cv) + _logone(2.0 * cv)
        ahc -= q.links[i] * logg
    end

    I1, _ = _poly(q.ca, t)
    I2, _ = _poly(q.cb, t)
    C, _ = _correction(q.mbar, t)
    adisp = -t * (q.D1 * I1 + q.D2 * C * I2)
    return ahc + adisp
end

# Analytic logarithmic density derivative of the Helmholtz energy.
# Returns the full compressibility factor, including the ideal term.
function _compressibility(q, t)
    u = inv(1.0 - t)
    v = t * u

    zhs = v + q.H * t * u^2 + q.B * (3.0 - t) * t^2 * u^3
    zhc = q.mbar * zhs
    for i in eachindex(q.c)
        c = q.c[i]
        cv = c * v
        dlogg = v + v * u * (c / (1.0 + cv) +
                              2.0 * c / (1.0 + 2.0 * cv))
        zhc -= q.links[i] * dlogg
    end

    I1, dI1 = _poly(q.ca, t)
    I2, dI2 = _poly(q.cb, t)
    C, dC = _correction(q.mbar, t)
    zdisp = -t * (q.D1 * (I1 + t * dI1) +
                  q.D2 * (C * (I2 + t * dI2) + t * dC * I2))
    return 1.0 + zhc + zdisp
end

# Complex-step differentiation avoids subtracting nearly equal energies.
# rho is held fixed, so a temperature or composition change also changes eta.
function _temperature_derivative(T, rho, x, p)
    qt = _isotherm(complex(T, T * CS_STEP), x, p)
    return imag(_helmholtz(qt, qt.pack * rho)) / CS_STEP
end

# The binary composition derivative is along (dx1, dx2) = (ds, -ds).
# It equals the difference of the two unconstrained partial derivatives
# in A.33, including the explicit derivative of the chain weights in A.4.
function _composition_derivative(T, rho, x, p)
    xc = ComplexF64[complex(x[1], CS_STEP), complex(x[2], -CS_STEP)]
    qx = _isotherm(T, xc, p)
    return imag(_helmholtz(qx, qx.pack * rho)) / CS_STEP
end

function _chemical(T, rho, x, p, q, z)
    a = _helmholtz(q, q.pack * rho)
    common = a + (z - 1.0)
    if length(x) == 1
        return a, [common]
    end
    da = _composition_derivative(T, rho, x, p)
    return a, [common + x[2] * da, common - x[1] * da]
end