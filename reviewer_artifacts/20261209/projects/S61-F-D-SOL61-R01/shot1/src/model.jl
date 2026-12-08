# Gross and Sadowski (2001), Table 1. Tuple index k corresponds to power k-1.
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

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    epsilon_pair::Matrix{Float64}
end

function number(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    q = Float64(v)
    isfinite(q) || throw(ArgumentError("$label must be finite"))
    return q
end

function positive_number(v, label)
    q = number(v, label)
    q > 0.0 || throw(ArgumentError("$label must be positive"))
    return q
end

function numeric_vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    return [number(q, label) for q in v]
end

function validate_inputs(T, x, m, sigma, epsilon, kij; masses=nothing)
    t = positive_number(T, "temperature")
    xv = numeric_vector(x, "composition")
    n = length(xv)
    n in (1, 2) || throw(ArgumentError("Use one or two components"))
    all(q -> q >= 0.0, xv) ||
        throw(ArgumentError("Composition entries must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("Composition must sum to one"))
    xv ./= sx

    mv = numeric_vector(m, "m")
    sv = numeric_vector(sigma, "sigma_A")
    ev = numeric_vector(epsilon, "epsilon_K")
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("Parameter lengths must match composition"))
    all(q -> q > 0.0, mv) && all(q -> q > 0.0, sv) &&
        all(q -> q > 0.0, ev) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match composition"))
    kv = [number(kij[i, j], "kij") for i in 1:n, j in 1:n]
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            tol = 1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i]))
            abs(kv[i, j] - kv[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            c = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = c
            kv[j, i] = c
        end
    end

    massv = nothing
    if masses !== nothing
        massv = numeric_vector(masses, "molar_mass_g_mol")
        length(massv) == n ||
            throw(ArgumentError("Molar mass length must match composition"))
        all(q -> q > 0.0, massv) ||
            throw(ArgumentError("Molar masses must be positive"))
    end

    s3 = zeros(n, n)
    ep = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * sv[i] + 0.5 * sv[j]
        s3[i, j] = sij^3
        ep[i, j] = sqrt(ev[i]) * sqrt(ev[j]) * (1.0 - kv[i, j])
    end
    all(isfinite, s3) && all(isfinite, ep) ||
        throw(ArgumentError("Parameters exceed the numerical range"))
    return t, xv, Model(mv, sv, ev, kv, s3, ep), massv
end

function single_model(model::Model, i::Int)
    return Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
                 zeros(1, 1), reshape([model.sigma3[i, i]], 1, 1),
                 reshape([model.epsilon[i]], 1, 1))
end

diameters(T, model::Model) =
    [model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
     for i in eachindex(model.m)]

function eta_scale(T, x, model::Model)
    d = diameters(T, model)
    q = 0.0
    for i in eachindex(x)
        q += x[i] * model.m[i] * d[i]^3
    end
    q *= (pi / 6.0) * NUMBER_DENSITY_FACTOR
    isfinite(q) && q > 0.0 ||
        throw(DomainError(q, "Invalid packing-fraction scale"))
    return q
end

# Reduced residual Helmholtz energy a = Ares/(N k T).
# x is deliberately unconstrained inside this function. Normalization belongs
# at the public interface, not inside composition differentiation.
function helmholtz(T, rho, x, model::Model)
    n = length(x)
    d = diameters(T, model)
    M0 = x[1] * model.m[1]
    M1 = M0 * d[1]
    M2 = M0 * d[1]^2
    M3 = M0 * d[1]^3
    for i in 2:n
        w = x[i] * model.m[i]
        M0 += w
        M1 += w * d[i]
        M2 += w * d[i]^2
        M3 += w * d[i]^3
    end

    rn = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * rn * M3
    e = value(eta)
    isfinite(e) && 0.0 <= e < ETA_MAX ||
        throw(DomainError(e, "Packing fraction must be below close packing"))
    u = 1.0 - eta

    # Algebraic rewriting of A.6 avoids all divisions by eta and is exact
    # at rho=0. Ratios depend on composition and temperature, not density.
    r1 = (M1 / M0) * (M2 / M3)
    r2 = (M2 / M3)^2 * (M2 / M0)
    ahs = 3.0 * r1 * eta / u +
          r2 * eta / u^2 + (r2 - 1.0) * log1p(-eta)
    ahc = M0 * ahs
    zeta2 = (pi / 6.0) * rn * M2
    for i in 1:n
        q = 0.5 * d[i]
        gm1 = eta / u + 3.0 * q * zeta2 / u^2 +
              2.0 * q^2 * zeta2^2 / u^3
        ahc -= x[i] * (model.m[i] - 1.0) * log1p(gm1)
    end

    f1 = (M0 - 1.0) / M0
    f2 = f1 * (M0 - 2.0) / M0
    I1 = A0[7] + f1 * A1[7] + f2 * A2[7]
    I2 = B0[7] + f1 * B1[7] + f2 * B2[7]
    for k in 6:-1:1
        I1 = I1 * eta + A0[k] + f1 * A1[k] + f2 * A2[k]
        I2 = I2 * eta + B0[k] + f1 * B1[k] + f2 * B2[k]
    end
    F = (8.0 * eta - 2.0 * eta^2) / u^4
    G = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    C1 = inv(1.0 + M0 * F + (1.0 - M0) * G)

    S1 = 0.0
    S2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        q = model.epsilon_pair[i, j] / T
        S1 += w * q
        S2 += w * q^2
    end
    adisp = -2.0 * pi * rn * I1 * S1 -
            pi * rn * M0 * C1 * I2 * S2
    return ahc + adisp
end

function density_point(T, rho, x, model::Model)
    a = helmholtz(T, seed(rho, 1, 1), x, model)
    isfinite(a) || throw(DomainError(rho, "Nonfinite EOS derivatives"))
    Z = 1.0 + rho * a.g[1]
    slope = 1.0 + 2.0 * rho * a.g[1] + rho^2 * a.h[1, 1]
    P = (R * T) * rho * Z
    all(isfinite, (Z, slope, P)) ||
        throw(DomainError(rho, "Nonfinite pressure"))
    return (rho=rho, eta=eta_scale(T, x, model) * rho,
            a=a.v, Z=Z, P=P, slope=slope, dpdrho=R * T * slope)
end

function try_density_point(T, rho, x, model)
    try
        return density_point(T, rho, x, model)
    catch err
        if err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

# Derivatives needed by the coexistence Newton solver at fixed T.
function phase_point(T, rho, x, model::Model)
    n = length(x)
    xx = [seed(x[i], i + 1, n + 1) for i in 1:n]
    a = helmholtz(T, seed(rho, 1, n + 1), xx, model)
    isfinite(a) || throw(DomainError(rho, "Nonfinite phase derivatives"))
    ax = a.g[2:(n + 1)]
    weighted = dot(x, ax)
    weighted_rho = dot(x, view(a.h, 2:(n + 1), 1))
    mu = zeros(n)
    muu = zeros(n)
    mux = zeros(n, n)
    for i in 1:n
        mu[i] = a.v + rho * a.g[1] + ax[i] - weighted
        muu[i] = rho * (2.0 * a.g[1] + rho * a.h[1, 1] +
                        a.h[i + 1, 1] - weighted_rho)
        for k in 1:n
            mux[i, k] = rho * a.h[1, k + 1] + a.h[i + 1, k + 1] -
                        dot(x, view(a.h, 2:(n + 1), k + 1))
        end
    end
    Z = 1.0 + rho * a.g[1]
    slope = 1.0 + 2.0 * rho * a.g[1] + rho^2 * a.h[1, 1]
    px_RT = [rho^2 * a.h[1, k + 1] for k in 1:n]
    P = R * T * rho * Z
    all(isfinite, mu) && all(isfinite, muu) && all(isfinite, mux) &&
        all(isfinite, px_RT) && all(isfinite, (Z, slope, P)) ||
        throw(DomainError(rho, "Nonfinite phase properties"))
    return (rho=rho, eta=eta_scale(T, x, model) * rho, P=P, Z=Z,
            mu=mu, muu=muu, mux=mux, px_RT=px_RT, slope=slope)
end

pressure_failure(message) =
    (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false, message=message)

state_failure(n, message) =
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
     Hres_J_mol=NaN, Sres_J_mol_K=NaN, lnphi=fill(NaN, n),
     converged=false, message=message)

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Zero density is allowed.
A finite negative pressure or negative compressibility slope describes an EOS
state outside mechanical stability; it is not a numerical failure.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, model, _ =
        validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("Molar density must be nonnegative"))
    eta = eta_scale(T, xv, model) * rho
    eta < ETA_MAX ||
        throw(DomainError(eta, "Density exceeds close packing"))
    q = try_density_point(T, rho, xv, model)
    q === nothing && return pressure_failure("EOS evaluation failed")
    A = R * T * q.a
    isfinite(A) || return pressure_failure("Nonfinite Helmholtz energy")
    return (P_Pa=q.P, Z=q.Z, Ares_J_mol=A, converged=true,
            packing_fraction=q.eta, dP_drho=R * T * q.slope)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable". Sres_J_mol_K uses the (T,v) ideal-gas reference,
matching the supplied public entropy values. Sres_TP_J_mol_K supplies the
(T,P) reference related by Appendix A.47.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, model, masses =
        validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                        masses=molar_mass_g_mol)
    P = positive_number(P_Pa, "pressure")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    n = length(xv)
    roots = density_roots(T, P, xv, model)
    isempty(roots) &&
        return state_failure(n, "No mechanically stable density root found")

    index = 1
    if phase == "liquid"
        index = length(roots)
    elseif phase == "stable"
        gs = [q.a + P / (R * T * q.rho) - 1.0 -
              log(P / (R * T * q.rho)) for q in roots]
        index = argmin(gs)
    end
    rho = roots[index].rho
    nv = n + 2
    xx = [seed(xv[i], i + 2, nv) for i in 1:n]
    a = try
        helmholtz(seed(T, 1, nv), seed(rho, 2, nv), xx, model)
    catch err
        if err isa DomainError || err isa OverflowError
            return state_failure(n, "Property differentiation failed")
        end
        rethrow()
    end
    isfinite(a) ||
        return state_failure(n, "Nonfinite property derivatives")

    # Using the prescribed pressure avoids loss of digits in Z when a dense
    # liquid's positive pressure is obtained by cancellation of EOS terms.
    Z = P / (R * T * rho)
    ax = a.g[3:nv]
    mur = a.v + rho * a.g[2] .+ ax .- dot(xv, ax)
    lnphi = mur .- log(Z)
    A = R * T * a.v
    H = R * T * (-T * a.g[1] + Z - 1.0)
    # The public entropy uses the ideal gas at the same T and molar volume.
    # Appendix A.47 converts it to the same-T,P reference by adding R ln Z.
    S = R * (-T * a.g[1] - a.v)
    S_TP = S + R * log(Z)
    G = R * T * (a.v + Z - 1.0 - log(Z))
    massrho = rho * dot(xv, masses) / 1000.0
    all(isfinite, (Z, A, H, S, S_TP, G, massrho)) && all(isfinite, lnphi) ||
        return state_failure(n, "Nonfinite state properties")
    return (rho_mol_m3=rho, rho_mass_kg_m3=massrho, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=S_TP,
            Gres_J_mol=G, lnphi=lnphi, converged=true,
            packing_fraction=eta_scale(T, xv, model) * rho,
            root_count=length(roots),
            pressure_error_Pa=roots[index].P - P)
end