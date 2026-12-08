module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

# Rows are a0, a1, a2; columns correspond to powers 0:6.
const ACOEFF = [
      0.9105631445     0.6361281449      2.6861347891   -26.547362491    97.759208784   -159.59154087     91.297774084;
     -0.3084016918     0.1860531159     -2.5030047259    21.419793629   -65.255885330     83.318680481   -33.746922930;
     -0.0906148351     0.4527842806      0.5962700728    -1.7241829131   -4.1302112531    13.776631870    -8.6728470368
]

# Rows are b0, b1, b2; columns correspond to powers 0:6.
const BCOEFF = [
      0.7240946941     2.2382791861     -4.0025849485   -21.003576815    26.855641363    206.55133841   -355.60235612;
     -0.5755498075     0.6995095521      3.8925673390   -17.215471648   192.67226447    -161.82646165   -165.20769346;
      0.0976883116    -0.2557574982     -9.1558561530    20.642075974   -38.804430052     93.626774077   -29.666905585
]

function _vector(values, name)
    result = Float64.(collect(values))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _validate_model(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))

    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    n = length(xv)

    length(mv) == n || throw(DimensionMismatch("m and x must have the same length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have the same length"))
    any(v -> v <= 0.0, mv) && throw(ArgumentError("all segment numbers must be positive"))
    any(v -> v <= 0.0, sv) && throw(ArgumentError("all segment diameters must be positive"))
    any(v -> v <= 0.0, ev) && throw(ArgumentError("all segment energies must be positive"))
    any(v -> v < 0.0, xv) && throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    K = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        K[i, j] = Float64(kij[i, j])
        isfinite(K[i, j]) || throw(ArgumentError("kij must contain finite values"))
    end
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, K
end

function _validate_molar_mass(values, n)
    M = _vector(values, "molar_mass_g_mol")
    length(M) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have the same length"))
    any(v -> v <= 0.0, M) &&
        throw(ArgumentError("all molar masses must be positive"))
    return M
end

"""
Evaluate the reduced residual Helmholtz energy and compressibility factor.

`rho_mol_m3` is molecular molar density. Segment lengths are in angstrom
internally, so number density is converted to molecules per cubic angstrom.
"""
function _ares_z(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 > 0.0 || throw(ArgumentError("molar density must be positive"))
    ncomp = length(x)
    rhoN = rho_mol_m3 * N_A / ANGSTROM3_PER_M3

    d = similar(x)
    for i in 1:ncomp
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    sums = zeros(4)
    for p in 0:3
        s = 0.0
        for i in 1:ncomp
            s += x[i] * m[i] * d[i]^p
        end
        sums[p + 1] = s
    end

    zeta = (π / 6.0) .* rhoN .* sums
    z0, z1, z2, eta = zeta
    0.0 < eta < 1.0 || throw(DomainError(eta, "packing fraction is outside (0,1)"))
    om = 1.0 - eta
    mbar = dot(x, m)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    gii = similar(x)
    rho_dgii = similar(x)
    for i in 1:ncomp
        halfd = d[i] / 2.0
        gii[i] = 1.0 / om +
                 halfd * 3.0 * z2 / om^2 +
                 halfd^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] = eta / om^2 +
                      halfd * (3.0 * z2 / om^2 +
                               6.0 * z2 * eta / om^3) +
                      halfd^2 * (4.0 * z2^2 / om^3 +
                                 6.0 * z2^2 * eta / om^4)
    end

    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    zhc = mbar * zhs
    for i in 1:ncomp
        zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    C1 = inv(c1den)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    ai = zeros(7)
    bi = zeros(7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    for j in 1:7
        ai[j] = ACOEFF[1, j] + f1 * ACOEFF[2, j] + f2 * ACOEFF[3, j]
        bi[j] = BCOEFF[1, j] + f1 * BCOEFF[2, j] + f2 * BCOEFF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += ai[j + 1] * ep
        I2 += bi[j + 1] * ep
        detaI1 += ai[j + 1] * (j + 1.0) * ep
        detaI2 += bi[j + 1] * (j + 1.0) * ep
    end

    e1 = 0.0
    e2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = (sigma[i] + sigma[j]) / 2.0
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        e1 += common * reduced_epsilon
        e2 += common * reduced_epsilon^2
    end

    adisp = -2.0 * π * rhoN * I1 * e1 -
            π * rhoN * mbar * C1 * I2 * e2

    zdisp = -2.0 * π * rhoN * detaI1 * e1 -
            π * rhoN * mbar *
            (C1 * detaI2 + C2 * eta * I2) * e2

    return (a = ahc + adisp,
            Z = 1.0 + zhc + zdisp,
            eta = eta)
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * q.Z, q
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    sumd3 = 0.0
    for i in eachindex(x)
        d = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        sumd3 += x[i] * m[i] * d^3
    end
    rhoN = 6.0 * eta / (π * sumd3)
    return rhoN * ANGSTROM3_PER_M3 / N_A
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    etas = Float64[]
    append!(etas, 10.0 .^ collect(range(-12.0, -2.0, length = 120)))
    append!(etas, collect(range(0.0101, MAX_ETA, length = 360)))

    roots = Float64[]
    previous_eta = etas[1]
    previous_rho = _rho_from_eta(previous_eta, T, x, m, sigma, epsilon)
    previous_f = first(_pressure_raw(T, previous_rho, x, m, sigma, epsilon, kij)) - P

    for index in 2:length(etas)
        eta = etas[index]
        rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
        f = first(_pressure_raw(T, rho, x, m, sigma, epsilon, kij)) - P

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif signbit(previous_f) != signbit(f)
                lo = previous_eta
                hi = eta
                flo = previous_f
                mid = (lo + hi) / 2.0
                for _ in 1:100
                    mid = (lo + hi) / 2.0
                    mrho = _rho_from_eta(mid, T, x, m, sigma, epsilon)
                    fm = first(_pressure_raw(T, mrho, x, m, sigma, epsilon, kij)) - P
                    if abs(fm) <= max(1.0e-6, 1.0e-11 * P) ||
                       abs(hi - lo) <= 1.0e-12 * max(mid, 1.0e-12)
                        break
                    end
                    if signbit(flo) == signbit(fm)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                end
                push!(roots, _rho_from_eta(mid, T, x, m, sigma, epsilon))
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-7 * max(root, unique_roots[end], 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _positive_slope(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-5
    rlo = rho * (1.0 - h)
    rhi = rho * (1.0 + h)
    plo = first(_pressure_raw(T, rlo, x, m, sigma, epsilon, kij))
    phi = first(_pressure_raw(T, rhi, x, m, sigma, epsilon, kij))
    return phi > plo
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false, 0

    stable_roots = [
        rho for rho in roots
        if _positive_slope(T, rho, x, m, sigma, epsilon, kij)
    ]
    candidates = isempty(stable_roots) ? roots : stable_roots

    if phase == "vapor"
        return first(candidates), true, length(roots)
    elseif phase == "liquid"
        return last(candidates), true, length(roots)
    elseif phase == "stable"
        best_rho = first(candidates)
        best_g = Inf
        for rho in candidates
            q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
            q.Z > 0.0 || continue
            gres = q.a + q.Z - 1.0 - log(q.Z)
            if gres < best_g
                best_g = gres
                best_rho = rho
            end
        end
        return best_rho, isfinite(best_g), length(roots)
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    base_n = copy(x)
    base_f = _ares_z(T, rho, x, m, sigma, epsilon, kij).a
    result = zeros(ncomp)
    h = 1.0e-6

    function total_residual(nvec)
        ntotal = sum(nvec)
        composition = nvec ./ ntotal
        density = rho * ntotal
        return ntotal * _ares_z(
            T, density, composition, m, sigma, epsilon, kij
        ).a
    end

    for k in 1:ncomp
        if base_n[k] > 2.0 * h
            nm2 = copy(base_n)
            nm1 = copy(base_n)
            np1 = copy(base_n)
            np2 = copy(base_n)
            nm2[k] -= 2.0 * h
            nm1[k] -= h
            np1[k] += h
            np2[k] += 2.0 * h
            mu_res = (
                total_residual(nm2) -
                8.0 * total_residual(nm1) +
                8.0 * total_residual(np1) -
                total_residual(np2)
            ) / (12.0 * h)
        else
            np1 = copy(base_n)
            np2 = copy(base_n)
            np1[k] += h
            np2[k] += 2.0 * h
            mu_res = (
                -3.0 * base_f +
                4.0 * total_residual(np1) -
                total_residual(np2)
            ) / (2.0 * h)
        end
        result[k] = mu_res - log(Z)
    end
    return result
end

function _basic_state(T, P, x, m, sigma, epsilon, kij, phase)
    rho, converged, nroots =
        _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    converged || return nothing
    q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    isfinite(q.Z) && q.Z > 0.0 || return nothing
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, q.Z)
    all(isfinite, lnphi) || return nothing
    return (rho = rho, q = q, lnphi = lnphi, nroots = nroots)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, K = _validate_model(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    P, q = _pressure_raw(T, rho, xv, mv, sv, ev, K)
    valid = isfinite(P) && isfinite(q.Z) && isfinite(q.a) &&
            0.0 < q.eta < MAX_ETA
    return (
        P_Pa = P,
        Z = q.Z,
        Ares_J_mol = R * T * q.a,
        converged = valid
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a pressure-temperature state. `phase` is `"stable"`, `"vapor"`,
or `"liquid"`. The latter two permit selection of metastable outer roots.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, K = _validate_model(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    M = _validate_molar_mass(molar_mass_g_mol, length(xv))
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_string = lowercase(String(phase))
    phase_string in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    state = _basic_state(T, P, xv, mv, sv, ev, K, phase_string)
    state === nothing && return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, length(xv)),
        converged = false
    )

    rho = state.rho
    q = state.q
    relative_step = 1.0e-4
    aminus = _ares_z(
        T * (1.0 - relative_step), rho, xv, mv, sv, ev, K
    ).a
    aplus = _ares_z(
        T * (1.0 + relative_step), rho, xv, mv, sv, ev, K
    ).a
    dadt = (aplus - aminus) / (2.0 * relative_step * T)

    Ares = R * T * q.a
    Hres = R * T * (-T * dadt + q.Z - 1.0)

    # Fixed-volume residual entropy: Sres/R = -T dares/dT - ares.
    Sres = R * (-T * dadt - q.a)
    mean_molar_mass = dot(xv, M) / 1000.0

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * mean_molar_mass,
        Z = q.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = state.lnphi,
        converged = true
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    liquid = _basic_state(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing &&
        return (ok = false, residual = NaN, y = fill(NaN, 2),
                rhoL = NaN, rhoV = NaN)

    y = copy(x)
    vapor = nothing
    S = NaN
    converged_inner = false

    for _ in 1:60
        vapor = _basic_state(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing &&
            return (ok = false, residual = NaN, y = fill(NaN, 2),
                    rhoL = NaN, rhoV = NaN)

        Kvalues = similar(x)
        for i in eachindex(x)
            Kvalues[i] = exp(clamp(
                liquid.lnphi[i] - vapor.lnphi[i], -80.0, 80.0
            ))
        end

        unnormalized = x .* Kvalues
        S = sum(unnormalized)
        isfinite(S) && S > 0.0 ||
            return (ok = false, residual = NaN, y = fill(NaN, 2),
                    rhoL = NaN, rhoV = NaN)

        ynew = unnormalized ./ S
        if maximum(abs.(ynew .- y)) < 1.0e-10
            y = ynew
            converged_inner = true
            break
        end
        y .= 0.7 .* ynew .+ 0.3 .* y
        y ./= sum(y)
    end

    converged_inner ||
        return (ok = false, residual = NaN, y = y,
                rhoL = liquid.rho,
                rhoV = vapor === nothing ? NaN : vapor.rho)

    vapor = _basic_state(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing &&
        return (ok = false, residual = NaN, y = y,
                rhoL = liquid.rho, rhoV = NaN)

    Kvalues = [
        exp(clamp(liquid.lnphi[i] - vapor.lnphi[i], -80.0, 80.0))
        for i in eachindex(x)
    ]
    S = sum(x .* Kvalues)
    y = x .* Kvalues ./ S

    separated = liquid.rho > 1.01 * vapor.rho
    return (
        ok = separated && isfinite(S) && S > 0.0,
        residual = log(S),
        y = y,
        rhoL = liquid.rho,
        rhoV = vapor.rho
    )
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities. The returned densities are molar densities in mol/m³.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, K = _validate_model(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point supports exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    bracket = nothing
    previous = nothing
    log_pressures = range(log(1.0), log(1.0e9), length = 72)

    for logP in log_pressures
        P = exp(logP)
        trial = _bubble_residual(T, P, x, mv, sv, ev, K)
        if trial.ok
            if abs(trial.residual) < 1.0e-8
                return (
                    P_Pa = P,
                    y_vapor = trial.y ./ sum(trial.y),
                    rho_liquid_mol_m3 = trial.rhoL,
                    rho_vapor_mol_m3 = trial.rhoV,
                    converged = true
                )
            end
            if previous !== nothing &&
               signbit(previous.trial.residual) != signbit(trial.residual)
                bracket = (
                    lo = previous.logP,
                    hi = logP,
                    flo = previous.trial.residual,
                    left = previous.trial,
                    right = trial
                )
                break
            end
            previous = (logP = logP, trial = trial)
        else
            previous = nothing
        end
    end

    bracket === nothing && return _failed_bubble()

    lo = bracket.lo
    hi = bracket.hi
    flo = bracket.flo
    solution = bracket.right

    for _ in 1:80
        mid = (lo + hi) / 2.0
        trial = _bubble_residual(T, exp(mid), x, mv, sv, ev, K)
        trial.ok || return _failed_bubble()
        solution = trial

        if abs(trial.residual) < 1.0e-8 || abs(hi - lo) < 1.0e-10
            lo = mid
            hi = mid
            break
        end

        if signbit(flo) == signbit(trial.residual)
            lo = mid
            flo = trial.residual
        else
            hi = mid
        end
    end

    logP = (lo + hi) / 2.0
    final = _bubble_residual(T, exp(logP), x, mv, sv, ev, K)
    final.ok || return _failed_bubble()

    return (
        P_Pa = exp(logP),
        y_vapor = final.y ./ sum(final.y),
        rho_liquid_mol_m3 = final.rhoL,
        rho_vapor_mol_m3 = final.rhoV,
        converged = abs(final.residual) < 1.0e-6
    )
end

end