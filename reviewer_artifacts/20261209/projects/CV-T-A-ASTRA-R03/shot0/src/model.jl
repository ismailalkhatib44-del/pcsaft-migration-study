# Gross and Sadowski (2001), Table 1; polynomial order is 0 through 6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
    -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
    -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
    -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
    -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077, -29.666905585)

function positive_scalar(name, value)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function positive_vector(name, values, n)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(values) == n ||
        throw(DimensionMismatch("$name must have $n entries"))
    [positive_scalar(name, v) for v in values]
end

function prepare_inputs(x, m, sigma, epsilon, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n > 0 || throw(ArgumentError("at least one component is required"))
    all(v -> v isa Real, x) || throw(ArgumentError("x must be real"))
    xx = Float64.(x)
    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = positive_vector("m", m, n)
    ss = positive_vector("sigma_A", sigma, n)
    ee = positive_vector("epsilon_K", epsilon, n)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real values"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij is outside Float64 range"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

# This function deliberately does not normalize x: independent composition
# derivatives in Appendix A are taken before imposing sum(x) = 1.
function thermal_terms(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:n]
    M0 = sum(x[i] * p.m[i] for i in 1:n)
    M1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    M2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    M3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)

    rho_scale = 1.0 / ((pi / 6.0) * NUMBER_DENSITY_FACTOR * M3)
    q1 = M1 * M2 / (M0 * M3)
    q3 = M2^3 / (M0 * M3^2)
    weights = [x[i] * (p.m[i] - 1.0) for i in 1:n]
    g2 = [1.5 * d[i] * M2 / M3 for i in 1:n]
    g3 = [0.5 * (d[i] * M2 / M3)^2 for i in 1:n]
    f1 = (M0 - 1.0) / M0
    f2 = f1 * (M0 - 2.0) / M0
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    s1 = zero(M0 + T)
    s2 = zero(M0 + T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
            (1.0 - p.kij[i, j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        eT = eij / T
        s1 = s1 + w * eT
        s2 = s2 + w * eT^2
    end
    u1 = -2.0 * pi * NUMBER_DENSITY_FACTOR * rho_scale * s1
    u2 = -pi * NUMBER_DENSITY_FACTOR * rho_scale * M0 * s2
    (rho_scale=rho_scale, mbar=M0, q1=q1, q3=q3,
        weights=weights, g2=g2, g3=g3, aa=aa, bb=bb, u1=u1, u2=u2)
end

function polynomial7(coefficients, eta)
    v = coefficients[7]
    for i in 6:-1:1
        v = v * eta + coefficients[i]
    end
    v
end

# Reduced residual Helmholtz energy Ares/(nRT).
# Moment ratios remove the apparent singularities of A.6 at zero density.
function free_energy(eta, t)
    om = 1.0 - eta
    ahs = 3.0 * t.q1 * eta / om +
        t.q3 * eta / om^2 + (t.q3 - 1.0) * log1p(-eta)
    ahc = t.mbar * ahs
    for i in eachindex(t.weights)
        gm1 = eta / om + t.g2[i] * eta / om^2 +
            t.g3[i] * eta^2 / om^3
        ahc = ahc - t.weights[i] * log1p(gm1)
    end
    c1 = 1.0 / (1.0 +
        t.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - t.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2))
    i1 = polynomial7(t.aa, eta)
    i2 = polynomial7(t.bb, eta)
    ahc + eta * (t.u1 * i1 + t.u2 * c1 * i2)
end

# Fast isotherm evaluation, with derivatives with respect to eta.
function curve(T, eta, t)
    aj = free_energy(variable_jet(eta, Val(1), 1), t)
    z = 1.0 + eta * aj.d[1]
    D = 1.0 + 2.0 * eta * aj.d[1] + eta^2 * aj.h[1][1]
    pressure = R * T * t.rho_scale * eta * z
    (P=pressure, Z=z, a=aj.v, D=D)
end

# Full differentiation coordinates: molar density, temperature, then the
# independent mole fractions. The Hessian also supplies equilibrium Jacobians.
function raw_state(T, rho, x, p)
    n = length(x)
    dim = Val(n + 2)
    rj = variable_jet(rho, dim, 1)
    tj = variable_jet(T, dim, 2)
    xj = [variable_jet(x[i], dim, i + 2) for i in 1:n]
    terms = thermal_terms(tj, xj, p)
    eta = rho / terms.rho_scale.v
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    a = free_energy(rj / terms.rho_scale, terms)
    z = 1.0 + rho * a.d[1]
    D = 1.0 + 2.0 * rho * a.d[1] + rho^2 * a.h[1][1]
    mean_ax = sum(x[i] * a.d[i + 2] for i in 1:n)
    mu = [a.v + z - 1.0 + a.d[i + 2] - mean_ax for i in 1:n]
    (jet=a, a=a.v, Z=z, D=D, P=rho * R * T * z, mu=mu, eta=eta)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Zero density is accepted as the analytic ideal-gas limit. Negative pressures
on metastable/unstable parts of an isotherm are returned without taking log(Z).
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar("T_K", T_K)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    xx, p = prepare_inputs(x, m, sigma_A, epsilon_K, kij)
    t = thermal_terms(T, xx, p)
    eta = rho / t.rho_scale
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    c = curve(T, eta, t)
    ok = all(isfinite, (c.P, c.Z, c.a, c.D))
    (P_Pa=c.P, Z=c.Z, Ares_J_mol=R * T * c.a,
        rho_mol_m3=rho, eta=eta, dP_drho_T=R * T * c.D,
        mechanically_stable=c.D > 0.0, converged=ok)
end

function state_result(T, P, rho, x, p, masses, phase, root_count)
    s = raw_state(T, rho, x, p)
    s.Z > 0.0 || throw(DomainError(s.Z, "positive-pressure state requires Z > 0"))
    lnphi = s.mu .- log(s.Z)
    A = R * T * s.a
    H = R * T * (-T * s.jet.d[2] + s.Z - 1.0)
    # The public reference's entropy is the departure at equal T and density.
    S_density = -R * (s.a + T * s.jet.d[2])
    S_pressure = S_density + R * log(s.Z)
    G = R * T * (s.a + s.Z - 1.0 - log(s.Z))
    Cv_res = -R * (2.0 * T * s.jet.d[2] + T^2 * s.jet.h[2][2])
    dP_drho = R * T * s.D
    dP_dT = rho * R * (s.Z + T * rho * s.jet.h[1][2])
    residual = (s.P - P) / P
    finite = all(isfinite, (rho, s.Z, A, H, S_density, G)) &&
        all(isfinite, lnphi)
    ok = finite && abs(s.P - P) <= 1.0e-7 + 1.0e-8 * P && s.D > 0.0
    (T_K=T, P_Pa=s.P, rho_mol_m3=rho,
        rho_kg_m3=rho * sum(x .* masses) / 1000.0,
        Z=s.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=S_density, Sres_PT_J_mol_K=S_pressure,
        Gres_J_mol=G, Cvres_J_mol_K=Cv_res,
        lnphi=lnphi, phi=exp.(lnphi), mu_res_over_RT=s.mu,
        eta=s.eta, dP_drho_T=dP_drho, dP_dT_rho=dP_dT,
        alpha_V_per_K=dP_dT / (rho * dP_drho),
        pressure_residual=residual, root_count=root_count,
        phase=phase, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/
highest mechanically stable density root. Stable minimizes homogeneous
molar Gibbs energy over the stable density roots at the supplied composition.

`Sres_J_mol_K` follows the supplied public table: equal-temperature,
equal-density residual entropy. `Sres_PT_J_mol_K` additionally provides the
equal-temperature, equal-pressure convention of Gross A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase)
    T = positive_scalar("T_K", T_K)
    P = positive_scalar("P_Pa", P_Pa)
    xx, p = prepare_inputs(x, m, sigma_A, epsilon_K, kij)
    masses = positive_vector("molar_mass_g_mol", molar_mass_g_mol, length(xx))
    ph = phase isa AbstractString || phase isa Symbol ? lowercase(string(phase)) : ""
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    t = thermal_terms(T, xx, p)
    bounds = stationary_bounds(T, t)
    roots = density_roots(T, P, t, bounds)
    isempty(roots) &&
        throw(ErrorException("No mechanically stable density root in the fluid domain"))
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        scores = map(roots) do eta
            c = curve(T, eta, t)
            c.a + c.Z - 1.0 - log(c.Z)
        end
        argmin(scores)
    end
    rho = roots[index] * t.rho_scale
    state_result(T, P, rho, xx, p, masses, ph, length(roots))
end