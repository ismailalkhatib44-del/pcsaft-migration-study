# Gross and Sadowski (2001), Table 1. Entries are ordered by
# increasing power of the packing fraction, starting at zero.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(DimensionMismatch("$label must have $n entries"))
    return ntuple(i -> begin
        v[i] isa Real || throw(ArgumentError("$label must contain real values"))
        a = Float64(v[i])
        isfinite(a) || throw(ArgumentError("$label must contain finite values"))
        a
    end, n)
end

function _positive_vector(v, n, label)
    a = _vector(v, n, label)
    all(t -> t > 0.0, a) ||
        throw(ArgumentError("$label entries must be positive"))
    return a
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    (m isa AbstractVector || m isa Tuple) ||
        throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) || throw(DimensionMismatch("one or two components are required"))
    mv = _positive_vector(m, n, "m")
    sv = _positive_vector(sigma_A, n, "sigma_A")
    ev = _positive_vector(epsilon_K, n, "epsilon_K")
    xv = _vector(x, n, "composition")
    all(t -> 0.0 <= t <= 1.0, xv) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    sx = sum(xv)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xn = ntuple(i -> xv[i] / sx, n)

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n, j in 1:n
        a = kij[i,j]
        a isa Real && isfinite(Float64(a)) ||
            throw(ArgumentError("kij must contain finite real values"))
        if i == j
            abs(a) <= 1.0e-14 ||
                throw(ArgumentError("kij must have a zero diagonal"))
        end
    end
    k = 0.0
    if n == 2
        kab = Float64(kij[1,2])
        kba = Float64(kij[2,1])
        isapprox(kab, kba; rtol=1.0e-12, atol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k = (kab + kba) / 2.0
    end
    return T, xn, (m=mv, sigma=sv, energy=ev, k=k)
end

# Hold temperature and composition fixed while varying eta.
# D_n denotes sum_i x_i m_i d_i^n. Factoring the zeta moments
# into ratios of D_n avoids division by density in the dilute limit.
# Arithmetic is also valid for infinitesimal complex perturbations.
function _curve(T, x::NTuple{N,S}, p) where {N,S}
    d = ntuple(i -> p.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * p.energy[i] / T)), N)
    w = ntuple(i -> x[i] * p.m[i], N)
    bonds = ntuple(i -> x[i] * (p.m[i] - 1.0), N)
    mb = sum(w)
    D1 = zero(d[1] * w[1])
    D2 = zero(D1)
    D3 = zero(D1)
    for i in 1:N
        wd = w[i] * d[i]
        D1 += wd
        D2 += wd * d[i]
        D3 += wd * d[i]^2
    end

    # A.12-A.15. Energy inputs already contain division by k_B.
    M1 = zero(D1)
    M2 = zero(D1)
    for i in 1:N, j in 1:N
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = i == j ? p.energy[i] :
            sqrt(p.energy[i] * p.energy[j]) * (1.0 - p.k)
        uij = eij / T
        pair = w[i] * w[j] * sij^3
        M1 += pair * uij
        M2 += pair * uij^2
    end

    f = (mb - 1.0) / mb
    g = f * (mb - 2.0) / mb
    a = ntuple(i -> A0[i] + f * A1[i] + g * A2[i], 7)
    b = ntuple(i -> B0[i] + f * B1[i] + g * B2[i], 7)
    contact = ntuple(i -> 0.5 * d[i] * D2 / D3, N)

    return (
        scale=(pi / 6.0) * NUMBER_FACTOR * D3,
        mb=mb,
        shape1=D1 * D2 / (mb * D3),
        shape2=D2^3 / (mb * D3^2),
        contact=contact,
        bonds=bonds,
        a=a,
        b=b,
        disp1=12.0 * M1 / D3,
        disp2=6.0 * mb * M2 / D3
    )
end

@inline function _poly(c, e)
    v = c[7]
    for j in 6:-1:1
        v = v * e + c[j]
    end
    return v
end

# Return I and d(eta*I)/deta in one Horner pass.
@inline function _poly_pressure(c, e)
    v = c[7]
    s = 7.0 * c[7]
    for j in 6:-1:1
        v = v * e + c[j]
        s = s * e + j * c[j]
    end
    return v, s
end

@inline function _c1(mb, e)
    q = 1.0 - e
    h = q * (2.0 - e)
    a = e * (8.0 - 2.0 * e) / q^4
    b = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) / h^2
    return inv(1.0 + mb * a + (1.0 - mb) * b)
end

@inline function _c2(mb, e, c1)
    q = 1.0 - e
    h = q * (2.0 - e)
    da = (8.0 + e * (20.0 - 4.0 * e)) / q^5
    db = (40.0 + e * (-48.0 + e * (12.0 + 2.0 * e))) / h^3
    return -c1^2 * (mb * da + (1.0 - mb) * db)
end

@inline _log_one_plus(t::Real) = log1p(t)
@inline _log_one_plus(t::Complex) = log(1.0 + t)

# Reduced residual Helmholtz energy Ares/(nRT), A.3-A.19.
# For self contacts, g_ii = (1+t_i)(1+2t_i)/(1-eta).
@inline function _alpha(c, e)
    q = 1.0 - e
    u = e / q
    lq = _log_one_plus(-e)
    hs = 3.0 * c.shape1 * u + c.shape2 * u / q +
         (c.shape2 - 1.0) * lq
    hc = c.mb * hs
    for i in eachindex(c.bonds)
        t = c.contact[i] * u
        lng = _log_one_plus(t) + _log_one_plus(2.0 * t) - lq
        hc -= c.bonds[i] * lng
    end
    i1 = _poly(c.a, e)
    i2 = _poly(c.b, e)
    disp = -e * (c.disp1 * i1 + c.disp2 * _c1(c.mb, e) * i2)
    return hc + disp
end

# Analytic logarithmic density derivative of _alpha, A.22-A.31.
@inline function _zres(c, e)
    q = 1.0 - e
    u = e / q
    zhs = u + 3.0 * c.shape1 * u / q +
          c.shape2 * (3.0 - e) * u^2 / q
    zhc = c.mb * zhs
    for i in eachindex(c.bonds)
        t = c.contact[i] * u
        dlng = u + (t / q) * (inv(1.0 + t) + 2.0 / (1.0 + 2.0 * t))
        zhc -= c.bonds[i] * dlng
    end
    _, j1 = _poly_pressure(c.a, e)
    i2, j2 = _poly_pressure(c.b, e)
    c1 = _c1(c.mb, e)
    c2 = _c2(c.mb, e, c1)
    zdisp = -e * (c.disp1 * j1 +
                 c.disp2 * (c1 * j2 + e * c2 * i2))
    return zhc + zdisp
end

@inline _reduced_pressure(c, e) = e * (1.0 + _zres(c, e))

@inline function _slope(c, e)
    return imag(_reduced_pressure(c, complex(e, CS_STEP))) / CS_STEP
end

# Temperature and composition derivatives use complex-step
# differentiation of the complete Helmholtz expression. Rebuilding
# eta at fixed molar density includes the change of effective diameters.
function _internal_energy_RT(T, rho, x, p)
    tc = complex(T, T * CS_STEP)
    c = _curve(tc, x, p)
    return -imag(_alpha(c, rho * c.scale)) / CS_STEP
end

function _composition_derivative(T, rho, x, p)
    length(x) == 1 && return 0.0
    xc = (complex(x[1], CS_STEP), complex(x[2], -CS_STEP))
    c = _curve(T, xc, p)
    return imag(_alpha(c, rho * c.scale)) / CS_STEP
end

# At fixed T and rho, the binary directional derivative equals
# partial alpha/partial x1 - partial alpha/partial x2.
# A.33 then gives the two residual chemical potentials directly.
function _chemical(T, x, p, c, e)
    a = _alpha(c, e)
    zr = _zres(c, e)
    rho = e / c.scale
    base = a + zr
    if length(x) == 1
        return (rho=rho, a=a, zr=zr, diff=0.0, mu=(base,))
    end
    d = _composition_derivative(T, rho, x, p)
    mu = (base + x[2] * d, base - x[1] * d)
    return (rho=rho, a=a, zr=zr, diff=d, mu=mu)
end

function _checked_curve(T, x, p)
    c = _curve(T, x, p)
    isfinite(c.scale) && c.scale > 0.0 &&
        isfinite(c.disp1) && isfinite(c.disp2) ||
        throw(ArgumentError("parameters outside the representable numerical range"))
    return c
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state at a specified molar density.
The zero-density ideal-gas limit is supported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xn, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _checked_curve(T, xn, p)
    e = rho * c.scale
    e <= ETA_MAX || throw(DomainError(e, "packing fraction exceeds close packing"))
    z = 1.0 + _zres(c, e)
    a = R * T * _alpha(c, e)
    pressure = rho * R * T * z
    ok = isfinite(z) && isfinite(a) && isfinite(pressure)
    return (P_Pa=pressure, Z=z, Ares_J_mol=a, converged=ok)
end