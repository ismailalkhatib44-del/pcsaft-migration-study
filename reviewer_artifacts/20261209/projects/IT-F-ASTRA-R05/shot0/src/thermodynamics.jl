# Non-associating PC-SAFT: Gross and Sadowski (2001), Table 1 and
# Appendix A. Titan parameter conventions follow the supplied Cordier code.
# No component-name database or persistent calculation state is used.

const ACOEF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)

const BCOEF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) && w > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return w
end

function _vector(v, label; n=nothing, positive=false)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    n === nothing || length(v) == n ||
        throw(ArgumentError("$label has an incorrect length"))
    all(t -> t isa Real && isfinite(t), v) ||
        throw(ArgumentError("$label must contain finite real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$label exceeds Float64 range"))
    if positive
        all(t -> t > 0, w) ||
            throw(ArgumentError("$label must contain positive values"))
    end
    return w
end

function _inputs(x, m, sigma, epsilon, kij)
    mv = _vector(m, "m"; positive=true)
    n = length(mv)
    1 <= n <= 2 ||
        throw(ArgumentError("this interface supports one or two components"))
    sv = _vector(sigma, "sigma_A"; n=n, positive=true)
    ev = _vector(epsilon, "epsilon_K"; n=n, positive=true)
    xv = _vector(x, "x"; n=n)
    all(t -> 0 <= t <= 1, xv) ||
        throw(ArgumentError("mole fractions must lie between zero and one"))
    sx = sum(xv)
    abs(sx - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij exceeds Float64 range"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kv[i, j] + kv[j, i]) / 2
            kv[i, j] = v
            kv[j, i] = v
        end
    end
    return xv, Parameters(mv, sv, ev, kv)
end

# This kernel deliberately accepts complex T, density, and composition.
# Its analytic extension enables complex-step first derivatives without
# subtractive finite differences or additional package dependencies.
# Composition is NOT normalized inside the kernel: Appendix A.33 requires
# independent composition derivatives at fixed total molecular density.
function _core(T, rho, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    q = [sum(x[i] * p.m[i] * d[i]^k for i in 1:n) for k in 0:3]
    q0, q1, q2, q3 = q
    number_density = rho * N_A * ANGSTROM3
    eta = (pi / 6) * number_density * q3
    zeta2 = (pi / 6) * number_density * q2
    u = 1 - eta
    mbar = q0
    r12 = q1 * q2 / (q0 * q3)
    r222 = q2^3 / (q0 * q3^2)

    # Algebraic form of A.6 with no divisions by density. It also gives
    # the exact zero-density limit and uses log1p for dilute states.
    ahs = 3 * eta * r12 / u + r222 * eta / u^2 +
          (r222 - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * r12 / u^2 +
          r222 * eta^2 * (3 - eta) / u^3

    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in 1:n
        di = d[i]
        gminus1 = eta / u + 1.5 * di * zeta2 / u^2 +
                  0.5 * di^2 * zeta2^2 / u^3
        g = 1 + gminus1
        rhodg = eta / u^2 +
                (di / 2) * (3 * zeta2 / u^2 +
                            6 * zeta2 * eta / u^3) +
                (di / 2)^2 * (4 * zeta2^2 / u^3 +
                              6 * zeta2^2 * eta / u^4)
        ahc -= x[i] * (p.m[i] - 1) * log1p(gminus1)
        zhc -= x[i] * (p.m[i] - 1) * rhodg / g
    end

    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    i1 = zero(eta + mbar)
    i2 = zero(eta + mbar)
    di1 = zero(eta + mbar)
    di2 = zero(eta + mbar)
    power = one(eta)
    for k in 0:6
        aa = ACOEF[k + 1]
        bb = BCOEF[k + 1]
        ai = aa[1] + f1 * aa[2] + f2 * aa[3]
        bi = bb[1] + f1 * bb[2] + f2 * bb[3]
        i1 += ai * power
        i2 += bi * power
        di1 += (k + 1) * ai * power
        di2 += (k + 1) * bi * power
        power *= eta
    end

    c1 = 1 / (1 + mbar * (8 * eta - 2 * eta^2) / u^4 +
              (1 - mbar) *
              (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (u^2 * (2 - eta)^2))
    c2 = -c1^2 *
         (mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))

    s1 = zero(T + eta + mbar)
    s2 = zero(T + eta + mbar)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eijT = sqrt(p.epsilon[i] * p.epsilon[j]) *
               (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        s1 += weight * eijT
        s2 += weight * eijT^2
    end
    adisp = -2 * pi * number_density * i1 * s1 -
            pi * number_density * mbar * c1 * i2 * s2
    zdisp = -2 * pi * number_density * di1 * s1 -
            pi * number_density * mbar *
            (c1 * di2 + c2 * eta * i2) * s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta,
            ahc=ahc, adisp=adisp)
end

function _packing_factor(T, x, p)
    q3 = sum(x[i] * p.m[i] *
             (p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)))^3
             for i in eachindex(x))
    return (pi / 6) * N_A * ANGSTROM3 * q3
end

function _chemical(T, rho, x, p)
    c = _core(T, rho, x, p)
    if length(x) == 1
        return [c.a + c.Z - 1], c
    end
    h = 1.0e-20
    dx = zeros(length(x))
    for k in eachindex(x)
        xc = complex.(x)
        xc[k] += im * h
        dx[k] = imag(_core(T, rho, xc, p).a) / h
    end
    projection = sum(x .* dx)
    mu = [c.a + c.Z - 1 + dx[k] - projection for k in eachindex(x)]
    return mu, c
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous fixed-density state. Density is mol/m³ and may be
zero, which returns the exact ideal-gas limit. Negative calculated pressures
are retained for mathematical homogeneous states inside coexistence regions.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xv, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    eta = rho * _packing_factor(T, xv, p)
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported fluid domain"))
    c = _core(T, rho, xv, p)
    P = rho * R * T * c.Z
    ar = R * T * c.a
    ok = all(isfinite, (P, c.Z, ar))
    return (P_Pa=P, Z=c.Z, Ares_J_mol=ar, eta=eta,
            converged=ok, status=ok ? "ok" : "nonfinite EOS result")
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
            lnphi=fill(NaN, n), mu_res_over_RT=fill(NaN, n),
            P_Pa=NaN, eta=NaN, converged=false, status=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "stable", "vapor", or "liquid". Vapor/liquid select the
lowest/highest mechanically stable density root. Stable selects the lowest
molar Gibbs energy among the homogeneous roots at the supplied composition.

`Sres_J_mol_K` uses the fixed-temperature, fixed-density ideal-gas reference
of the supplied public table. `Sres_PT_J_mol_K` additionally supplies the
same-temperature, same-pressure residual entropy (Appendix A.48).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xv, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _vector(molar_mass_g_mol, "molar_mass_g_mol";
                   n=length(xv), positive=true)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    topo = _topology(T, xv, p)
    roots = _density_roots(T, P, xv, p, topo)
    isempty(roots) &&
        return _state_failure(length(xv), "no mechanically stable density root found")
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([_gibbs(T, P, r, xv, p) for r in roots])
    end
    rho = roots[index]
    mu, c = _chemical(T, rho, xv, p)
    if !(isfinite(c.Z) && c.Z > 0)
        return _state_failure(length(xv), "selected root has nonpositive Z")
    end

    ht = 1.0e-20 * max(T, 1.0)
    aT = imag(_core(T + im * ht, rho, xv, p).a) / ht
    ar = R * T * c.a
    hr = R * T * (-T * aT + c.Z - 1)
    sr = -R * (c.a + T * aT)
    srpt = sr + R * log(c.Z)
    lnphi = mu .- log(c.Z)
    pcalc = rho * R * T * c.Z
    ok = all(isfinite, (rho, ar, hr, sr, srpt)) &&
         all(isfinite, lnphi) &&
         abs(pcalc - P) <= max(1.0e-5, 1.0e-8 * P)

    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(xv .* mass) / 1000,
            Z=c.Z, Ares_J_mol=ar, Hres_J_mol=hr,
            Sres_J_mol_K=sr, Sres_PT_J_mol_K=srpt,
            lnphi=lnphi, mu_res_over_RT=mu, P_Pa=pcalc, eta=c.eta,
            converged=ok, status=ok ? "ok" : "pressure residual or numerical failure")
end