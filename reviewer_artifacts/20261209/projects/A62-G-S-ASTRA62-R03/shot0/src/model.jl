# Universal coefficients from Gross's PERTPAR routine.
# Rows correspond to polynomial degrees 0 through 6.
const A_ROWS = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

# The source stores the second series with a row multiplier of i+1.
const B_RAW = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690, 0.34975477607218, -0.12787874908050),
    (-1.33419498282114, 1.29752244631769, -3.05195205099107),
    (-5.25089420371162, -4.30386791194303, 5.16051899359931),
    (5.37112827253230, 38.5344528930499, -7.76088601041257),
    (34.4252230677698, -26.9710769414608, 15.6044623461691),
    (-50.8003365888685, -23.6010990650801, -4.23812936930675)
)

const B_ROWS = ntuple(i -> ntuple(j -> i * B_RAW[i][j], 3), 7)

struct Fluid{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    epsilon::NTuple{N,Float64}
    k12::Float64
end

function finite_number(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$label must be finite"))
    return v
end

function positive(value, label)
    v = finite_number(value, label)
    v > 0.0 || throw(ArgumentError("$label must be positive"))
    return v
end

function check_vector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    return nothing
end

function positive_vector(v, n, label)
    check_vector(v, n, label)
    return ntuple(i -> positive(v[i], label), n)
end

function inputs(x, m, sigma, epsilon, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("Composition must be a vector"))
    n = length(x)
    n in (1, 2) || throw(DimensionMismatch("Expected one or two components"))
    xx = ntuple(i -> finite_number(x[i], "mole fraction"), n)
    all(v -> 0.0 <= v <= 1.0, xx) ||
        throw(ArgumentError("Mole fractions must lie between zero and one"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    xx = ntuple(i -> xx[i] / sx, n)

    mm = positive_vector(m, n, "segment number")
    ss = positive_vector(sigma, n, "segment diameter")
    ee = positive_vector(epsilon, n, "epsilon/k")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n
        abs(finite_number(kij[i, i], "kij diagonal")) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
    end
    k = 0.0
    if n == 2
        k1 = finite_number(kij[1, 2], "kij")
        k2 = finite_number(kij[2, 1], "kij")
        isapprox(k1, k2; rtol=1.0e-12, atol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k1 + 0.5 * k2
    end
    return Fluid(mm, ss, ee, k), xx
end

function check_packing(eta)
    isfinite(eta) && 0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "Packing fraction exceeds the physical range"))
    return nothing
end

@inline function coefficients(rows, mean_m)
    r = 1.0 - inv(mean_m)
    s = r * (1.0 - 2.0 / mean_m)
    return ntuple(i -> rows[i][1] + r * rows[i][2] + s * rows[i][3], Val(7))
end

@inline function polynomial(coeff, e)
    p = coeff[7]
    for i in 6:-1:1
        p = coeff[i] + e * p
    end
    return p
end

# Temperature and composition may carry derivative seeds. Pure-component
# parameters and the binary interaction parameter remain constant.
function prepare(f::Fluid{N}, T, x) where {N}
    d = ntuple(i -> f.sigma[i] *
               (1.0 - 0.12 * exp((-3.0 * f.epsilon[i]) / T)), Val(N))
    xm = ntuple(i -> x[i] * f.m[i], Val(N))
    weights = ntuple(i -> x[i] * (1.0 - f.m[i]), Val(N))

    m0 = xm[1]
    m1 = xm[1] * d[1]
    m2 = m1 * d[1]
    m3 = m2 * d[1]
    if N == 2
        m0 = m0 + xm[2]
        m1 = m1 + xm[2] * d[2]
        m2 = m2 + xm[2] * d[2] * d[2]
        m3 = m3 + xm[2] * d[2] * d[2] * d[2]
    end

    # A.12-A.15. The unlike pair occurs twice in the double sum.
    u11 = f.epsilon[1] / T
    w11 = xm[1] * xm[1] * f.sigma[1]^3
    order1 = w11 * u11
    order2 = w11 * u11 * u11
    if N == 2
        u22 = f.epsilon[2] / T
        u12 = (sqrt(f.epsilon[1]) * sqrt(f.epsilon[2]) * (1.0 - f.k12)) / T
        w22 = xm[2] * xm[2] * f.sigma[2]^3
        w12 = 2.0 * xm[1] * xm[2] * (0.5 * (f.sigma[1] + f.sigma[2]))^3
        order1 = order1 + w22 * u22 + w12 * u12
        order2 = order2 + w22 * u22 * u22 + w12 * u12 * u12
    end

    return (mean_m=m0, volume=PACK_FACTOR * m3, m3=m3,
            hs1=3.0 * m1 * m2 / m3,
            hs2=m2 * m2 * m2 / (m3 * m3),
            contact=ntuple(i -> 0.5 * d[i] * m2 / m3, Val(N)),
            weights=weights, order1=order1, order2=order2,
            ac=coefficients(A_ROWS, m0), bc=coefficients(B_ROWS, m0))
end

# Reduced molar residual Helmholtz energy, Ares/(RT).
# Factoring the density moments removes the 0/0 terms of A.6 at zero density.
@inline function helmholtz(c, e)
    s = 1.0 - e
    q = e / s
    logs = log1p(-e)
    hs = c.hs1 * q + c.hs2 * q / s + (c.hs2 - c.mean_m) * logs
    hc = hs
    for i in eachindex(c.weights)
        t = c.contact[i] * q
        # g_ii = (1+t)(1+2t)/(1-eta)
        logg = log1p(t) + log1p(2.0 * t) - logs
        hc = hc + c.weights[i] * logg
    end

    # Corrected reciprocal in A.11, consistent with equations 13 and 25.
    s2 = s * s
    b = s * (2.0 - e)
    h1 = e * (8.0 - 2.0 * e) / (s2 * s2)
    h2 = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) / (b * b)
    C1 = inv(1.0 + c.mean_m * h1 + (1.0 - c.mean_m) * h2)
    I1 = polynomial(c.ac, e)
    I2 = polynomial(c.bc, e)
    disp = -6.0 * (e / c.m3) *
           (2.0 * I1 * c.order1 + c.mean_m * C1 * I2 * c.order2)
    return hc + disp
end

# Seeding eta*(1+t) gives eta*a_eta and eta^2*a_etaeta.
@inline density_energy(c, eta) = helmholtz(c, Jet(eta, eta, 0.0))

@inline function pressure_curve(c, eta)
    a = density_energy(c, eta)
    return eta * (1.0 + a.d), 1.0 + 2.0 * a.d + a.dd
end

# The constrained binary composition derivative equals the difference of
# the unconstrained derivatives in A.33. Density is held fixed.
@inline function composition_mix(f::Fluid{2}, T, x)
    return prepare(f, T, (Jet(x[1], 1.0, 0.0), Jet(x[2], -1.0, 0.0)))
end

@inline function composition_energy(f::Fluid{2}, T, x, rho)
    cx = composition_mix(f, T, x)
    return helmholtz(cx, rho * cx.volume)
end

# The mixed derivative follows by polarization of the second differential.
# D = (dP/drho)/(RT), W = dZ/dx1 at constant rho.
function phase_derivatives(f::Fluid{2}, T, x, rho, c)
    e = rho * c.volume
    ar = density_energy(c, e)
    cx = composition_mix(f, T, x)
    ex = rho * cx.volume
    ax = helmholtz(cx, ex)
    both = helmholtz(cx, ex * Jet(1.0, 1.0, 0.0))
    W = 0.5 * (both.dd - ax.dd - ar.dd)
    D = 1.0 + 2.0 * ar.d + ar.dd
    return (a=ar.v, zr=ar.d, Z=1.0 + ar.d, D=D,
            g=ax.d, g2=ax.dd, W=W, eta=e)
end