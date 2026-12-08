# Gross and Sadowski (2001), Table 1.
# Outer index: chain-length coefficient 0, 1, 2.
# Inner index: polynomial power 0 through 6.
const A_COEFF = (
    (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
     97.759208784, -159.59154087, 91.297774084),
    (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
     -65.255885330, 83.318680481, -33.746922930),
    (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
     -4.1302112531, 13.776631870, -8.6728470368)
)

const B_COEFF = (
    (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
     26.855641363, 206.55133841, -355.60235612),
    (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
     192.67226447, -161.82646165, -165.20769346),
    (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
     -38.804430052, 93.626774077, -29.666905585)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _number(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    f = Float64(v)
    isfinite(f) || throw(ArgumentError("$label must be finite"))
    return f
end

function _numbers(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    return [_number(t, label) for t in v]
end

function _input_model(T_K, x_in, m_in, sigma_in, epsilon_in, kij_in)
    T = _number(T_K, "T_K")
    T > 0.0 || throw(DomainError(T, "T_K must be positive"))

    x = _numbers(x_in, "x")
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(t -> t >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(x)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Remove input roundoff only. The differentiated kernel never normalizes x.
    x = x ./ sx

    m = _numbers(m_in, "m")
    sigma = _numbers(sigma_in, "sigma_A")
    epsilon = _numbers(epsilon_in, "epsilon_K")
    for (v, label) in ((m, "m"), (sigma, "sigma_A"), (epsilon, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$label has the wrong length"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$label entries must be positive"))
    end

    kij_in isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij_in) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kij = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        kij[i, j] = _number(kij_in[i, j], "kij")
    end
    for i in 1:n
        abs(kij[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kij[i, i] = 0.0
        for j in (i + 1):n
            tol = 1.0e-12 * max(1.0, abs(kij[i, j]), abs(kij[j, i]))
            abs(kij[i, j] - kij[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * kij[i, j] + 0.5 * kij[j, i]
            kij[i, j] = k
            kij[j, i] = k
        end
    end
    return T, x, Parameters(m, sigma, epsilon, kij)
end

function _mass_vector(v, n)
    masses = _numbers(v, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(t -> t > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

function _positive_pressure(P_in)
    P = _number(P_in, "P_Pa")
    P > 0.0 || throw(DomainError(P, "P_Pa must be positive"))
    return P
end

function _phase_name(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    name = lowercase(strip(phase))
    name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return name
end

# This preparation accepts either Float64 or internal Dual arguments.
# Composition arguments are independent coordinates here, including off-simplex
# directional evaluations needed by the residual chemical potential identity.
function _prepare(T, x, par::Parameters)
    n = length(x)
    d = [par.sigma[i] * (1.0 - 0.12 * exp(-3.0 * par.epsilon[i] / T))
         for i in 1:n]

    s0 = zero(T + x[1])
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    s3 = zero(T + x[1])
    for i in 1:n
        w = x[i] * par.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    mbar = s0
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = [A_COEFF[1][j] + f1 * A_COEFF[2][j] + f2 * A_COEFF[3][j]
          for j in 1:7]
    bi = [B_COEFF[1][j] + f1 * B_COEFF[2][j] + f2 * B_COEFF[3][j]
          for j in 1:7]

    mix1 = zero(T + x[1])
    mix2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sig = 0.5 * par.sigma[i] + 0.5 * par.sigma[j]
        epsij = sqrt(par.epsilon[i]) * sqrt(par.epsilon[j]) *
                (1.0 - par.kij[i, j])
        w = x[i] * x[j] * par.m[i] * par.m[j] * sig^3
        eT = epsij / T
        mix1 += w * eT
        mix2 += w * eT^2
    end

    # eta = scale * rho_mol_m3.
    scale = (pi / 6.0) * N_A * ANGSTROM3 * s3
    t = 3.0 * s1 * s2 / (s0 * s3)
    q = s2^3 / (s0 * s3^2)
    return (T=T, x=x, m=par.m, d=d, mbar=mbar, s2=s2, s3=s3,
            t=t, q=q, ai=ai, bi=bi, mix1=mix1, mix2=mix2, scale=scale)
end

function _check_prepared(p)
    all(isfinite, (p.scale, p.mbar, p.s2, p.s3, p.t, p.q,
                   p.mix1, p.mix2)) ||
        throw(ConvergenceError("parameters exceed the finite numerical range"))
    p.scale > 0.0 ||
        throw(ConvergenceError("packing-fraction conversion is not positive"))
    return p
end

# Residual dimensionless Helmholtz energy and analytical compressibility.
# The moment-ratio form is algebraically identical to Appendix A but avoids
# divisions by density, so it also has a regular zero-density limit.
function _core(p, eta)
    u = 1.0 - eta
    z2 = eta * p.s2 / p.s3
    ahs = p.t * eta / u + p.q * eta / u^2 +
          (p.q - 1.0) * log1p(-eta)
    zhs = eta / u + p.t * eta / u^2 +
          p.q * eta^2 * (3.0 - eta) / u^3

    ahc = p.mbar * ahs
    zhc = p.mbar * zhs
    for i in eachindex(p.x)
        h = 0.5 * p.d[i]
        gm1 = eta / u + h * 3.0 * z2 / u^2 +
              h^2 * 2.0 * z2^2 / u^3
        rdg = eta / u^2 +
              h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
              h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        w = p.x[i] * (p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rdg / (1.0 + gm1)
    end

    c1 = 1.0 / (1.0 +
         p.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - p.mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2))

    c2 = -c1^2 * (
         p.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
         (1.0 - p.mbar) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (u^3 * (2.0 - eta)^3))

    i1 = zero(eta + p.mbar)
    i2 = zero(eta + p.mbar)
    j1 = zero(eta + p.mbar)
    j2 = zero(eta + p.mbar)
    for j in 7:-1:1
        i1 = i1 * eta + p.ai[j]
        i2 = i2 * eta + p.bi[j]
        j1 = j1 * eta + j * p.ai[j]
        j2 = j2 * eta + j * p.bi[j]
    end

    # Molecular number density in inverse cubic angstroms.
    number_density = 6.0 * eta / (pi * p.s3)
    adisp = -pi * number_density *
            (2.0 * i1 * p.mix1 + p.mbar * c1 * i2 * p.mix2)
    zdisp = -pi * number_density *
            (2.0 * j1 * p.mix1 +
             p.mbar * (c1 * j2 + c2 * eta * i2) * p.mix2)

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified molar density.
Returns P_Pa, Z, Ares_J_mol, and converged. Zero density is supported.
A negative computed pressure is permitted for a tensile/unstable EOS state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, par = _input_model(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _number(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(DomainError(rho, "density must be nonnegative"))
    p = _check_prepared(_prepare(T, xx, par))
    eta = rho * p.scale
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    c = _core(p, eta)
    P = R * T * rho * c.Z
    A = R * T * c.a
    all(isfinite, (P, c.Z, A)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    return (P_Pa=P, Z=c.Z, Ares_J_mol=A, eta=eta, converged=true)
end

function _chemical(T, rho, x, par, a, Z)
    Z > 0.0 || throw(ConvergenceError("fugacity requires positive Z"))
    n = length(x)
    ax = zeros(n)
    for k in 1:n
        xd = [Dual(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        pd = _prepare(T, xd, par)
        # rho, and hence molecular number density, is held fixed.
        cd = _core(pd, rho * pd.scale)
        ax[k] = cd.a.d
    end
    weighted = sum(x[j] * ax[j] for j in 1:n)
    mu = [a + Z - 1.0 + ax[k] - weighted for k in 1:n]
    lnphi = [v - log(Z) for v in mu]
    all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite residual chemical potential"))
    return (mu=mu, lnphi=lnphi)
end

function _state_properties(T, P, x, par, masses, root, phase, nroots)
    rho = root.rho
    a = root.a
    Z = root.Z
    chem = _chemical(T, rho, x, par, a, Z)

    pt = _prepare(Dual(T, 1.0), x, par)
    ct = _core(pt, rho * pt.scale)
    aT = ct.a.d

    A = R * T * a
    H = R * T * (-T * aT + Z - 1.0)
    S_rho = R * (-a - T * aT)
    S_P = S_rho + R * log(Z)
    G = R * T * (a + Z - 1.0 - log(Z))
    rho_mass = rho * sum(x[i] * masses[i] for i in eachindex(x)) * 1.0e-3

    all(isfinite, (rho, Z, A, H, S_rho, S_P, G, rho_mass)) ||
        throw(ConvergenceError("nonfinite state property"))

    return (rho_mol_m3=rho, rho_mass_kg_m3=rho_mass, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S_rho,
            Sres_TP_J_mol_K=S_P, Gres_J_mol=G,
            lnphi=chem.lnphi, mu_res_over_RT=chem.mu,
            eta=root.eta, P_calculated_Pa=root.P,
            pressure_residual_Pa=root.P - P,
            phase=phase, homogeneous_root_count=nroots, converged=true)
end