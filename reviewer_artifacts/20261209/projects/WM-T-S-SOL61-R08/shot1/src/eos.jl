function positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    z
end

function phasecheck(phase; stable=true)
    p = String(phase)
    allowed = stable ? ("liquid", "vapor", "stable") : ("liquid", "vapor")
    p in allowed || throw(ArgumentError("phase must be one of $(allowed)"))
    p
end

function composition(x, n)
    y = Float64.(collect(x))
    length(y) == n && n > 0 || throw(ArgumentError("composition dimensions are invalid"))
    all(isfinite, y) && all(v -> v >= 0, y) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(y)
    abs(s - 1) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one; received $s"))
    y / s
end

function parameters(x, m, sigma, epsilon, kij; mass=nothing)
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(mm)
    n > 0 && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("parameter vectors must have equal nonzero lengths"))
    all(v -> isfinite(v) && v > 0, mm) &&
    all(v -> isfinite(v) && v > 0, ss) &&
    all(v -> isfinite(v) && v > 0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be finite and positive"))
    xx = composition(x, n)
    kk = Matrix{Float64}(kij)
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk - transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diagvalues(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    # Use exactly symmetric values after accepting numerical roundoff.
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    masses = mass === nothing ? nothing : Float64.(collect(mass))
    if masses !== nothing
        length(masses) == n && all(v -> isfinite(v) && v > 0, masses) ||
            throw(ArgumentError("molar masses must have length n and be finite and positive"))
    end
    (x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk, mass=masses)
end

diagvalues(a) = [a[i, i] for i in axes(a, 1)]

function weighted(x, y)
    s = 0.0
    for i in eachindex(x)
        s = s + x[i] * y[i]
    end
    s
end

function moments(T, x, m, sigma, epsilon)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in eachindex(x)]
    M = [weighted(x, [m[i] * d[i]^j for i in eachindex(x)]) for j in 0:3]
    d, M
end

# Source equations, with algebraically rescaled hard-sphere moments to avoid
# division by very small number densities. T, number density, and x may be D.
function parts(T, number, x, m, sigma, epsilon, kij)
    d, M = moments(T, x, m, sigma, epsilon)
    mb = M[1]
    eta = (pi / 6) * number * M[4]
    etav = value(eta)
    0 < etav < ETA_MAX ||
        throw(DomainError(etav, "packing fraction must lie between zero and closest packing"))
    u = 1 - eta
    z2 = (pi / 6) * number * M[3]
    r = M[2] * M[3] / (M[1] * M[4])
    c = M[3]^3 / (M[1] * M[4]^2)
    ahs = 3 * eta * r / u + c * eta / u^2 + (c - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * r / u^2 + c * eta^2 * (3 - eta) / u^3
    ahc = mb * ahs
    zhc = mb * zhs
    for i in eachindex(x)
        h = d[i] / 2
        g = 1 / u + h * 3 * z2 / u^2 + h^2 * 2 * z2^2 / u^3
        rg = eta / u^2 +
             h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
             h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        ahc = ahc - x[i] * (m[i] - 1) * log(g)
        zhc = zhc - x[i] * (m[i] - 1) * rg / g
    end
    F = (8 * eta - 2 * eta^2) / u^4
    G = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) / (u^2 * (2 - eta)^2)
    C1 = 1 / (1 + mb * F + (1 - mb) * G)
    C2 = -C1^2 * (
        mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3))
    I1 = 0.0
    I2 = 0.0
    J1 = 0.0
    J2 = 0.0
    for j in 0:6
        a = AC[j + 1, 1] + (mb - 1) / mb * AC[j + 1, 2] +
            (mb - 1) * (mb - 2) / mb^2 * AC[j + 1, 3]
        b = BC[j + 1, 1] + (mb - 1) / mb * BC[j + 1, 2] +
            (mb - 1) * (mb - 2) / mb^2 * BC[j + 1, 3]
        I1 = I1 + a * eta^j
        I2 = I2 + b * eta^j
        J1 = J1 + (j + 1) * a * eta^j
        J2 = J2 + (j + 1) * b * eta^j
    end
    S1 = 0.0
    S2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sig = (sigma[i] + sigma[j]) / 2
        eps = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sig^3
        S1 = S1 + w * eps / T
        S2 = S2 + w * (eps / T)^2
    end
    adisp = -2 * pi * number * I1 * S1 - pi * number * mb * C1 * I2 * S2
    zdisp = -2 * pi * number * J1 * S1 -
            pi * number * mb * (C1 * J2 + C2 * eta * I2) * S2
    (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta,
     a_hc=ahc, a_disp=adisp, Z_hc=zhc, Z_disp=zdisp)
end

function pz(T, rho_mol, p; Rp=R)
    r = parts(T, rho_mol * NUMBER_PER_MOLAR, p.x, p.m, p.sigma, p.epsilon, p.kij)
    (P=r.Z * Rp * T * rho_mol, Z=r.Z, a=r.a, eta=r.eta)
end

function rawstate(T, rho_mol, p; Rp=R, Re=R)
    n = length(p.x)
    number = rho_mol * NUMBER_PER_MOLAR
    nd = seed(number, n + 2, 1)
    td = seed(T, n + 2, 2)
    xd = [seed(p.x[i], n + 2, i + 2) for i in 1:n]
    r = parts(td, nd, xd, p.m, p.sigma, p.epsilon, p.kij)
    a = r.a.v
    Z = r.Z.v
    gx = r.a.g[3:end]
    mu = [a + Z - 1 + gx[i] - weighted(p.x, gx) for i in 1:n]
    logZ = Z > 0 ? log(Z) : NaN
    lnphi = mu .- logZ
    ht = -T * r.a.g[2] + Z - 1
    # The public Sres convention is the ideal-gas reference at the same
    # temperature and density: s_res/R = -a - T*a_T.
    # Appendix A.47 converts it to the same-P,T reference by adding log(Z).
    st = -T * r.a.g[2] - a
    (T_K=T, P_Pa=Z * Rp * T * rho_mol, rho_mol_m3=rho_mol,
     Z=Z, Ares_J_mol=Re * T * a, Hres_J_mol=Re * T * ht,
     Sres_J_mol_K=Re * st, Sres_PT_J_mol_K=Re * (st + logZ),
     lnphi=lnphi, phi=exp.(lnphi),
     muskT_k=mu, eta=r.eta.v, a_reduced=a,
     da_dT=r.a.g[2], da_dnumber=r.a.g[1], da_dx=gx,
     Z_hc=r.Z_hc.v, Z_disp=r.Z_disp.v)
end

function statefailure(n, reason)
    (converged=false, reason=String(reason), T_K=NaN, P_Pa=NaN,
     rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
     Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
     lnphi=fill(NaN, n), phi=fill(NaN, n),
     muskT_k=fill(NaN, n), eta=NaN, a_reduced=NaN,
     da_dT=NaN, da_dnumber=NaN, da_dx=fill(NaN, n),
     Z_hc=NaN, Z_disp=NaN, roots_count=0)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    rho = positive(rho_mol_m3, "rho_mol_m3")
    p = parameters(x, m, sigma_A, epsilon_K, kij)
    z = pz(T, rho, p)
    ok = isfinite(z.P) && isfinite(z.Z) && isfinite(z.a)
    (P_Pa=z.P, Z=z.Z, Ares_J_mol=R * T * z.a,
     eta=z.eta, converged=ok,
     reason=ok ? "" : "nonfinite equation-of-state evaluation")
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K, "T_K")
    P = positive(P_Pa, "P_Pa")
    ph = phasecheck(phase)
    p = parameters(x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    s = homogeneous(T, P, p, ph)
    M = weighted(p.x, p.mass) / 1000
    merge(s, (rho_kg_m3=s.rho_mol_m3 * M,))
end