# Gross and Sadowski (2001), Table 1, using the additional digits
# retained by PERTPAR in the supplied Gross implementation.
# Rows are ordered by increasing power of the packing fraction.
const _A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const _B = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218, -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769, -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303, 4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499, -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608, 6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801, -7.0 * 4.23812936930675)
)

function _finite_number(v, name)
    v isa Real && !(v isa Bool) ||
        throw(ArgumentError("$name must be a real number"))
    f = Float64(v)
    isfinite(f) || throw(ArgumentError("$name must be finite"))
    return f
end

function _positive(v, name)
    f = _finite_number(v, name)
    f > 0.0 || throw(ArgumentError("$name must be positive"))
    return f
end

function _vector_length(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    return length(v)
end

function _positive_vector(v, n, name)
    _vector_length(v, name) == n ||
        throw(DimensionMismatch("$name must contain $n entries"))
    return ntuple(i -> _positive(v[i], "$name[$i]"), n)
end

function _composition(x, n)
    _vector_length(x, "composition") == n ||
        throw(DimensionMismatch("composition must contain $n entries"))
    z = ntuple(i -> _finite_number(x[i], "x[$i]"), n)
    all(v -> 0.0 <= v <= 1.0, z) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    s = sum(z)
    abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return ntuple(i -> z[i] / s, n)
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    n = _vector_length(m, "m")
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    z = _composition(x, n)
    ms = _positive_vector(m, n, "m")
    sig = _positive_vector(sigma_A, n, "sigma_A")
    epsk = _positive_vector(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be a $n by $n matrix"))
    for i in 1:n
        _finite_number(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _finite_number(kij[1, 2], "kij[1,2]")
        k21 = _finite_number(kij[2, 1], "kij[2,1]")
        isapprox(k12, k21; atol=1.0e-14, rtol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k12 + 0.5 * k21
    end
    return T, z, (m=ms, sigma=sig, epsilon=epsk, k=k)
end

function _coefficients(table, mbar)
    f = 1.0 - inv(mbar)
    g = f * (1.0 - 2.0 / mbar)
    return ntuple(i -> table[i][1] + f * table[i][2] + g * table[i][3], 7)
end

# Density-independent mixture parameters. Keeping the third diameter
# moment separate makes eta = volume * rho_mol_m3.
function _prepare(T, x, p)
    n = length(x)
    d = ntuple(i -> p.sigma[i] *
                (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)), n)

    m0 = x[1] * p.m[1]
    m1 = m0 * d[1]
    m2 = m0 * _sq(d[1])
    m3 = m0 * _cube(d[1])
    for i in 2:n
        w = x[i] * p.m[i]
        m0 = m0 + w
        m1 = m1 + w * d[i]
        m2 = m2 + w * _sq(d[i])
        m3 = m3 + w * _cube(d[i])
    end

    # Equations A.12-A.15, including both orders of unlike pairs.
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (p.sigma[i] + p.sigma[j])
        kij = i == j ? 0.0 : p.k
        uij = (1.0 - kij) * sqrt(p.epsilon[i] * p.epsilon[j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * _cube(sigmaij)
        order1 = order1 + weight * uij
        order2 = order2 + weight * _sq(uij)
    end

    return (
        volume=(pi / 6.0) * NUMBER_DENSITY_FACTOR * m3,
        mbar=m0,
        hs1=3.0 * m1 * m2 / m3,
        hs2=_cube(m2) / _sq(m3),
        contact=ntuple(i -> 0.5 * d[i] * m2 / m3, n),
        chain=ntuple(i -> x[i] * (1.0 - p.m[i]), n),
        disp1=12.0 * order1 / m3,
        disp2=6.0 * m0 * order2 / m3,
        a=_coefficients(_A, m0),
        b=_coefficients(_B, m0)
    )
end

function _polynomial(a, e)
    s = a[7]
    for i in 6:-1:1
        s = a[i] + e * s
    end
    return s
end

# Reciprocal compressibility expression, using the correction to
# Eq. A.11 documented in Gross's source.
function _c1(e, mbar)
    q = 1.0 - e
    h1 = e * (8.0 - 2.0 * e) / _fourth(q)
    h2 = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) /
         _sq(q * (2.0 - e))
    return inv(1.0 + mbar * h1 + (1.0 - mbar) * h2)
end

# Dimensionless residual Helmholtz energy Ares/(RT).
# Factoring out eta analytically removes zero-density singularities.
function _energy(c, e)
    q = 1.0 - e
    lq = log1p(-e)
    ahs = c.hs1 * e / q + c.hs2 * e / _sq(q) +
          (c.hs2 - c.mbar) * lq

    # At contact g_ii = (1 + u)(1 + 2u)/(1-eta),
    # with u = contact[i]*eta/(1-eta).
    ahc = ahs
    for i in eachindex(c.chain)
        b = c.contact[i]
        lng = log1p((b - 1.0) * e) +
              log1p((2.0 * b - 1.0) * e) - 3.0 * lq
        ahc = ahc + c.chain[i] * lng
    end

    i1 = _polynomial(c.a, e)
    i2 = _polynomial(c.b, e)
    adisp = -e * (c.disp1 * i1 + c.disp2 * _c1(e, c.mbar) * i2)
    return ahc + adisp
end

# D = (dP/drho)/(RT) at constant T and composition.
function _mechanical(c, e::Float64)
    a = _energy(c, _seed(e))
    z = 1.0 + e * a.first
    d = z + e * (a.first + e * a.second)
    return (a=a.value, Z=z, D=d)
end

function _composition_model(T, x, p)
    return _prepare(T, (_Jet(x[1], 1.0, 0.0),
                        _Jet(x[2], -1.0, 0.0)), p)
end

# Derivatives along x1 increasing and x2 decreasing, at fixed molar
# density. This direction directly gives the chemical potential difference.
function _composition_energy(cx, rho)
    return _energy(cx, rho * cx.volume)
end

# Recover the mixed density-composition derivative from the second
# derivative along the simultaneous direction (rho',x1') = (rho,1).
function _composition_derivatives(cx, rho, mech)
    e = rho * cx.volume
    a = _energy(cx, e)
    both = _energy(cx, e * _Jet(1.0, 1.0, 0.0))
    rr = mech.D - 2.0 * mech.Z + 1.0
    zx = 0.5 * (both.second - a.second - rr)
    return (ax=a.first, axx=a.second, zx=zx)
end