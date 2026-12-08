# Table 1, Gross and Sadowski (2001). Rows correspond to chain-length
# coefficients 0, 1, 2; entries within each row correspond to powers 0:6.
const _A = (
    (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
     97.759208784, -159.59154087, 91.297774084),
    (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
     -65.255885330, 83.318680481, -33.746922930),
    (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
     -4.1302112531, 13.776631870, -8.6728470368)
)

const _B = (
    (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
     26.855641363, 206.55133841, -355.60235612),
    (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
     192.67226447, -161.82646165, -165.20769346),
    (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
     -38.804430052, 93.626774077, -29.666905585)
)

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, label)
    value isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter vectors must match x"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Remove only normalization roundoff, not an arbitrary composition error.
    xx ./= sx
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K values must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return xx, _Parameters(mm, ss, ee, kk)
end

function _masses(molar_mass_g_mol, n)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar masses must match the component count"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    value = lowercase(strip(String(phase)))
    value in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return value
end

function _poly(coefficients, value)
    result = coefficients[end]
    for j in (length(coefficients) - 1):-1:1
        result = coefficients[j] + value * result
    end
    return result
end

# x may carry independent composition derivatives and need not sum to one
# inside this internal expression. Public inputs are always normalized.
function _prepare(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n)
               for j in 0:3]
    s0, s1, s2, s3 = moments
    r1 = (s0 - 1.0) / s0
    r2 = r1 * (s0 - 2.0) / s0
    aa = [_A[1][j] + r1 * _A[2][j] + r2 * _A[3][j]
          for j in 1:7]
    bb = [_B[1][j] + r1 * _B[2][j] + r2 * _B[3][j]
          for j in 1:7]
    daa = [j * aa[j] for j in 1:7]
    dbb = [j * bb[j] for j in 1:7]
    w1 = zero(T + x[1])
    w2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1.0 - p.kij[i, j])
        prefactor = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        w1 = w1 + prefactor * (eij / T)
        w2 = w2 + prefactor * (eij / T)^2
    end
    return (
        T=T, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
        shape1=s1 * s2 / (s0 * s3),
        shape2=s2^3 / (s0 * s3^2),
        chain=[x[i] * (p.m[i] - 1.0) for i in 1:n],
        aa=aa, bb=bb, daa=daa, dbb=dbb, w1=w1, w2=w2
    )
end

# n is molecular number density in inverse cubic angstrom.
# Rewriting A.6 in terms of moments removes divisions by number density.
function _helmholtz(n, c)
    eta = (PI / 6.0) * n * c.s3
    u = 1.0 - eta
    u2 = u^2
    u3 = u^3
    u4 = u^4
    eta2 = eta^2
    z2 = eta * c.s2 / c.s3

    ahs = 3.0 * c.shape1 * eta / u +
          c.shape2 * eta / u2 +
          (c.shape2 - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * c.shape1 * eta / u2 +
          c.shape2 * eta2 * (3.0 - eta) / u3

    chain_a = zero(eta + c.s0)
    chain_z = zero(eta + c.s0)
    for i in eachindex(c.d)
        q = 0.5 * c.d[i]
        gm1 = eta / u +
              3.0 * q * z2 / u2 +
              2.0 * q^2 * z2^2 / u3
        g = 1.0 + gm1
        rho_dg = eta / u2 +
                 q * (3.0 * z2 / u2 + 6.0 * z2 * eta / u3) +
                 q^2 * (4.0 * z2^2 / u3 + 6.0 * z2^2 * eta / u4)
        chain_a = chain_a + c.chain[i] * log1p(gm1)
        chain_z = chain_z + c.chain[i] * rho_dg / g
    end
    ahc = c.s0 * ahs - chain_a
    zhc = c.s0 * zhs - chain_z

    f1 = (8.0 * eta - 2.0 * eta2) / u4
    f2 = (20.0 * eta - 27.0 * eta2 + 12.0 * eta^3 -
          2.0 * eta^4) / (u2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + c.s0 * f1 + (1.0 - c.s0) * f2)
    c2 = -c1^2 * (
        c.s0 * (-4.0 * eta2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c.s0) *
        (2.0 * eta^3 + 12.0 * eta2 - 48.0 * eta + 40.0) /
        (u3 * (2.0 - eta)^3)
    )

    i1 = _poly(c.aa, eta)
    i2 = _poly(c.bb, eta)
    j1 = _poly(c.daa, eta)
    j2 = _poly(c.dbb, eta)

    adisp = -2.0 * PI * n * i1 * c.w1 -
             PI * n * c.s0 * c1 * i2 * c.w2
    zdisp = -2.0 * PI * n * j1 * c.w1 -
             PI * n * c.s0 * (c1 * j2 + c2 * eta * i2) * c.w2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _pressure_eta(eta, c)
    n = 6.0 * eta / (PI * c.s3)
    eos = _helmholtz(n, c)
    return R * c.T * n * eos.Z / NUMBER_DENSITY_SCALE
end

function _pressure_gradient(eta::Float64, c)
    value = _pressure_eta(_Dual(eta, 1.0), c)
    return value.v, value.d
end

_eta_to_rho(eta, c) = 6.0 * eta / (PI * c.s3 * NUMBER_DENSITY_SCALE)

function _chemical(T, rho_mol, x, p)
    n = rho_mol * NUMBER_DENSITY_SCALE
    point = _helmholtz(n, _prepare(T, x, p))
    point.Z > 0.0 && isfinite(point.Z) ||
        return nothing
    ax = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xd = [_Dual(x[j], j == k ? 1.0 : 0.0) for j in eachindex(x)]
        ax[k] = _helmholtz(n, _prepare(T, xd, p)).a.d
    end
    weighted = sum(x .* ax)
    mu = [point.a + point.Z - 1.0 + ax[k] - weighted
          for k in eachindex(x)]
    lnphi = mu .- log(point.Z)
    all(isfinite, lnphi) && isfinite(point.a) ||
        return nothing
    return (a=point.a, Z=point.Z, eta=point.eta,
            mu=mu, lnphi=lnphi)
end

function _properties(T, rho_mol, x, p, masses)
    chemical = _chemical(T, rho_mol, x, p)
    chemical === nothing && return nothing
    n = rho_mol * NUMBER_DENSITY_SCALE
    aT = _helmholtz(n, _prepare(_Dual(T, 1.0), x, p)).a.d
    a = chemical.a
    z = chemical.Z
    A = R * T * a
    H = R * T * (-T * aT + z - 1.0)
    # The supplied public entropy uses the ideal gas at the same T and
    # density (or molar volume). A.47 converts it to the same-T,P convention.
    S = R * (-a - T * aT)
    S_TP = S + R * log(z)
    mass_density = rho_mol * sum(x .* masses) * 1.0e-3
    pressure = R * T * rho_mol * z
    good = all(isfinite, (A, H, S, S_TP, mass_density, pressure))
    return (
        rho_mol_m3=rho_mol,
        rho_kg_m3=mass_density,
        P_Pa=pressure,
        Z=z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_TP_J_mol_K=S_TP,
        lnphi=chemical.lnphi,
        mu_res_over_RT=chemical.mu,
        eta=chemical.eta,
        converged=good
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified positive molar density.
Inputs use K, mol/m³, and angstrom for sigma_A. epsilon_K is epsilon/k.
Returns P_Pa, total Z, Ares_J_mol, eta, and converged. Computed pressure
may be negative in an unphysical or mechanically unstable homogeneous region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, p)
    eta = (PI / 6.0) * rho * NUMBER_DENSITY_SCALE * c.s3
    isfinite(eta) && 0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie between zero and closest packing"))
    eos = _helmholtz(rho * NUMBER_DENSITY_SCALE, c)
    P = R * T * rho * eos.Z
    A = R * T * eos.a
    good = all(isfinite, (P, eos.Z, A))
    return (P_Pa=P, Z=eos.Z, Ares_J_mol=A,
            eta=eta, converged=good)
end