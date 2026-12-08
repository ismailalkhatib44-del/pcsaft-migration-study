# Gross and Sadowski (2001), Table 1.
# Each row contains the three chain-length coefficients for one
# power of the packing fraction, starting with power zero.
const A_COEF = (
    (   0.9105631445,  -0.3084016918, -0.0906148351),
    (   0.6361281449,   0.1860531159,  0.4527842806),
    (   2.6861347891,  -2.5030047259,  0.5962700728),
    ( -26.547362491,   21.419793629,  -1.7241829131),
    (  97.759208784,  -65.255885330,  -4.1302112531),
    (-159.59154087,    83.318680481,  13.776631870),
    (  91.297774084,  -33.746922930,  -8.6728470368)
)

const B_COEF = (
    (   0.7240946941,   -0.5755498075,   0.0976883116),
    (   2.2382791861,    0.6995095521,  -0.2557574982),
    (  -4.0025849485,    3.8925673390,  -9.1558561530),
    ( -21.003576815,   -17.215471648,   20.642075974),
    (  26.855641363,   192.67226447,   -38.804430052),
    ( 206.55133841,   -161.82646165,    93.626774077),
    (-355.60235612,   -165.20769346,   -29.666905585)
)

struct Fluid
    m::Vector{Float64}
    sigma::Vector{Float64}
    energy::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(values, name)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64[v for v in values]
    all(isfinite, result) ||
        throw(ArgumentError("$name contains a nonfinite value"))
    return result
end

function _positive_vector(values, n, name)
    v = _vector(values, name)
    length(v) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
    all(t -> t > 0.0, v) ||
        throw(ArgumentError("$name must contain positive values"))
    return v
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    fractions = _vector(x, "composition")
    n = length(fractions)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    all(v -> 0.0 <= v <= 1.0, fractions) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-9 ||
        throw(ArgumentError("mole fractions must sum to one"))
    fractions ./= total

    segments = _positive_vector(m, n, "m")
    diameters = _positive_vector(sigma_A, n, "sigma_A")
    energies = _positive_vector(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be a $n by $n matrix"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    k = Matrix{Float64}(kij)
    all(isfinite, k) ||
        throw(ArgumentError("kij contains a nonfinite value"))
    for i in 1:n
        abs(k[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        k[i, i] = 0.0
        for j in (i + 1):n
            abs(k[i, j] - k[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k[i, j] = k[j, i] = (k[i, j] + k[j, i]) / 2.0
        end
    end
    return Fluid(segments, diameters, energies, k), fractions
end

@inline function _coefficients(table, mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + f1 * table[i][2] +
                       f2 * table[i][3], 7)
end

# Precompute all terms independent of density. T and x may be complex
# for differentiation. No normalization is applied inside the model.
function _isotherm(f::Fluid, T, x)
    n = length(f.m)
    d = [f.sigma[i] * (1.0 - 0.12 * exp(-3.0 * f.energy[i] / T))
         for i in 1:n]
    w = [x[i] * f.m[i] for i in 1:n]
    mbar = sum(w)
    s1 = sum(w[i] * d[i] for i in 1:n)
    s2 = sum(w[i] * d[i]^2 for i in 1:n)
    s3 = sum(w[i] * d[i]^3 for i in 1:n)

    # eta = volume * molar density, with volume in m^3/mol.
    volume = PACKING_FACTOR * s3

    # Density-independent moment ratios in the BMCSL expression.
    ah = 3.0 * s1 * s2 / (mbar * s3)
    bh = s2^3 / (mbar * s3^2)
    contact = [0.5 * d[i] * s2 / s3 for i in 1:n]
    bonds = [x[i] * (f.m[i] - 1.0) for i in 1:n]

    # A.12-A.15. The energy parameters are already divided by k_B.
    pair1 = zero(T + mbar)
    pair2 = zero(T + mbar)
    for i in 1:n
        for j in 1:n
            sigmaij = 0.5 * (f.sigma[i] + f.sigma[j])
            eij = sqrt(f.energy[i] * f.energy[j]) *
                  (1.0 - f.kij[i, j]) / T
            weight = w[i] * w[j] * sigmaij^3
            pair1 += weight * eij
            pair2 += weight * eij^2
        end
    end

    # Substitute number density = 6 eta / (pi s3) into A.10.
    disp1 = 12.0 * pair1 / s3
    disp2 = 6.0 * mbar * pair2 / s3

    return (volume=volume, mbar=mbar, ah=ah, bh=bh,
            contact=contact, bonds=bonds, disp1=disp1, disp2=disp2,
            a=_coefficients(A_COEF, mbar),
            b=_coefficients(B_COEF, mbar))
end

# Horner evaluation of I and d(eta I)/deta, including the constant term.
@inline function _integral(c, eta)
    p = c[7] + zero(eta)
    dp = zero(p)
    for i in 6:-1:1
        dp = dp * eta + p
        p = p * eta + c[i]
    end
    return p, p + eta * dp
end

# A.11 and A.31. The one-fluid compressibility correction is reciprocal.
@inline function _correction(eta, mbar)
    q = 1.0 - eta
    u = q * (2.0 - eta)
    f1 = eta * (8.0 - 2.0 * eta) / q^4
    f2 = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) / u^2
    c1 = inv(1.0 + mbar * f1 + (1.0 - mbar) * f2)
    df1 = (8.0 + eta * (20.0 - 4.0 * eta)) / q^5
    df2 = (40.0 + eta * (-48.0 + eta * (12.0 + 2.0 * eta))) / u^3
    c2 = -c1^2 * (mbar * df1 + (1.0 - mbar) * df2)
    return c1, c2
end

@inline _logone(x::Real) = log1p(x)
@inline _logone(x::Complex) = log(one(x) + x)

# Return a = Ares/(RT) and Z-1. The moment-ratio form is regular at
# zero density and avoids division by small powers of the packing fraction.
# The energy calculation can be skipped during pressure root searches.
function _eos(s, eta, energy::Bool=true)
    t = eta / (1.0 - eta)
    h = 1.0 + t

    # A.6 and A.26, with t = eta/(1-eta).
    zhs = t + s.ah * t * h + s.bh * t^2 * (3.0 + 2.0 * t)
    zhc = s.mbar * zhs
    ahc = zero(zhc)
    if energy
        ahs = s.ah * t + s.bh * t * h + (1.0 - s.bh) * _logone(t)
        ahc = s.mbar * ahs
    end

    # A.7 for identical segments factors into
    # g_ii = (1+t)(1+v)(1+2v), v = d_i*zeta_2/(2*(1-eta)).
    for i in eachindex(s.bonds)
        v = s.contact[i] * t
        zcontact = t + h * (v / (1.0 + v) + 2.0 * v / (1.0 + 2.0 * v))
        zhc -= s.bonds[i] * zcontact
        if energy
            logg = _logone(t) + _logone(v) + _logone(2.0 * v)
            ahc -= s.bonds[i] * logg
        end
    end

    i1, di1 = _integral(s.a, eta)
    i2, di2 = _integral(s.b, eta)
    c1, c2 = _correction(eta, s.mbar)
    zdisp = -eta * (s.disp1 * di1 +
                    s.disp2 * (c1 * di2 + c2 * eta * i2))
    adisp = -eta * (s.disp1 * i1 + s.disp2 * c1 * i2)
    return ahc + adisp, zhc + zdisp
end

@inline function _scaled_pressure(s, eta)
    _, zr = _eos(s, eta, false)
    return eta * (1.0 + zr)
end

# The derivative of eta*Z equals (dP/drho)_T / (RT).
# Complex-step differentiation avoids subtracting adjacent pressures.
@inline function _pressure_slope(s, eta::Float64)
    p = _scaled_pressure(s, complex(eta, CS_STEP))
    return real(p), imag(p) / CS_STEP
end

# Binary constrained composition derivative at fixed molar density.
# a_x = da/dx1 - da/dx2, with unconstrained derivatives on the right.
# This automatically includes the explicit chain-bond derivative of A.4.
function _composition_derivatives(f::Fluid, T, x, rho)
    if length(x) == 1
        return 0.0, 0.0
    end
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    sc = _isotherm(f, T, xc)
    a, zr = _eos(sc, rho * sc.volume)
    return imag(a) / CS_STEP, imag(zr) / CS_STEP
end

# The temperature derivative includes the change in eta caused by d_i(T).
function _temperature_derivative(f::Fluid, T, x, rho)
    step = T * CS_STEP
    sc = _isotherm(f, complex(T, step), x)
    a, _ = _eos(sc, rho * sc.volume)
    return imag(a) / step
end