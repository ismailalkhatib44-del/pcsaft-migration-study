module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.74045

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const ACOEF = [
      0.91056314451539   -0.30840169182720   -0.09061483509767;
      0.63612814494991    0.18605311591713    0.45278428063920;
      2.68613478913903   -2.50300472586548    0.59627007280101;
    -26.5473624914884    21.4197936296668    -1.72418291311787;
     97.7592087835073   -65.2558853303492    -4.13021125311661;
   -159.591540865600     83.3186804808856    13.7766318697211;
     91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEF = [
      0.72409469413165   -0.57554980753450    0.09768831158356;
      2.23827918609380    0.69950955214436   -0.25575749816100;
     -4.00258494846342    3.89256733895307   -9.15585615297321;
    -21.0035768148465   -17.2154716477721    20.6420759743972;
     26.8556413626615   192.672264465250    -38.8044300519618;
    206.551338406619   -161.826461648765     93.6267740770146;
   -355.602356122080   -165.207693455561    -29.6669055851473
]

function _normalize_composition(x)
    xx = Float64.(collect(x))
    isempty(xx) && throw(ArgumentError("composition must not be empty"))
    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    any(v -> v < 0.0, xx) &&
        throw(DomainError(xx, "mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(DomainError(sx, "composition sum must be positive"))
    xx ./= sx
    return xx
end

function _validate_inputs(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T, "temperature must be positive and finite"))

    xx = _normalize_composition(x)
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(xx)

    length(mm) == n || throw(DimensionMismatch("m and x lengths differ"))
    length(ss) == n || throw(DimensionMismatch("sigma_A and x lengths differ"))
    length(ee) == n || throw(DimensionMismatch("epsilon_K and x lengths differ"))
    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(DomainError(mm, "segment numbers must be positive and finite"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(DomainError(ss, "segment diameters must be positive and finite"))
    all(isfinite, ee) && all(v -> v > 0.0, ee) ||
        throw(DomainError(ee, "energy parameters must be positive and finite"))

    kk = Float64.(kij)
    ndims(kk) == 2 && size(kk) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(kk[i, i]) for i in 1:n) <= 1.0e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))

    return xx, mm, ss, ee, kk
end

function _coefficients(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    @inbounds for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] + q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] + q2 * BCOEF[i, 3]
    end
    return a, b
end

"""
Return dimensionless residual Helmholtz energy and the compressibility
factor at fixed temperature, molar density, and composition.
"""
function _core(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || throw(DomainError(rho, "molar density must be positive"))

    ncomp = length(x)
    number_density = rho * N_A * 1.0e-30
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    mbar = sum(x .* m)

    z0 = 0.0
    z1 = 0.0
    z2 = 0.0
    z3 = 0.0
    @inbounds for i in 1:ncomp
        c = (pi / 6.0) * number_density * x[i] * m[i]
        z0 += c
        z1 += c * d[i]
        z2 += c * d[i]^2
        z3 += c * d[i]^3
    end
    eta = z3
    0.0 < eta < ETA_LIMIT ||
        return (alpha = NaN, Z = NaN, eta = eta, valid = false)

    om = 1.0 - eta
    logom = log1p(-eta)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * logom
    ) / z0

    gij = Matrix{Float64}(undef, ncomp, ncomp)
    dg_deta = Matrix{Float64}(undef, ncomp, ncomp)
    @inbounds for i in 1:ncomp, j in 1:ncomp
        dij = d[i] * d[j] / (d[i] + d[j])
        dz = dij * z2
        gij[i, j] = 1.0 / om + 3.0 * dz / om^2 +
                    2.0 * dz^2 / om^3
        dg_deta[i, j] =
            1.0 / om^2 +
            3.0 * dij * z2 * (1.0 + eta) / (eta * om^3) +
            (dij * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    ahc = mbar * ahs
    @inbounds for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    epow = 1.0
    @inbounds for j in 0:6
        I1 += acoef[j + 1] * epow
        I2 += bcoef[j + 1] * epow
        d_eta_I1 += (j + 1.0) * acoef[j + 1] * epow
        d_eta_I2 += (j + 1.0) * bcoef[j + 1] * epow
        epow *= eta
    end

    cden =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    C1 = 1.0 / cden
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    S1 = 0.0
    S2 = 0.0
    @inbounds for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        S1 += weight * reduced_epsilon
        S2 += weight * reduced_epsilon^2
    end

    adisp = -2.0 * pi * number_density * I1 * S1 -
            pi * number_density * mbar * C1 * I2 * S2
    alpha = ahc + adisp

    zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    zhc = 0.0
    @inbounds for i in 1:ncomp
        zhc += x[i] * (1.0 - m[i]) * eta *
               dg_deta[i, i] / gij[i, i]
    end

    zdisp = -2.0 * pi * number_density * d_eta_I1 * S1 -
            pi * number_density * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * S2

    Z = 1.0 + zhs + zhc + zdisp
    valid = isfinite(alpha) && isfinite(Z)
    return (alpha = alpha, Z = Z, eta = eta, valid = valid)
end

function _eta_factor(T, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    return (pi / 6.0) * N_A * 1.0e-30 * sum(x .* m .* d.^3)
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij)
    q = _core(T, rho, x, m, sigma, epsilon, kij)
    q.valid || return NaN
    return rho * R * T * q.Z
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    cf = _eta_factor(T, x, m, sigma, epsilon)
    etas = vcat(
        exp.(range(log(1.0e-12), log(0.02), length = 100)),
        collect(range(0.0201, ETA_LIMIT - 1.0e-8, length = 280)),
    )

    f(eta) = _pressure_value(T, eta / cf, x, m, sigma, epsilon, kij) - P
    roots = Float64[]
    ea = etas[1]
    fa = f(ea)

    for ib in 2:length(etas)
        eb = etas[ib]
        fb = f(eb)
        if isfinite(fa) && isfinite(fb) &&
           (fa == 0.0 || signbit(fa) != signbit(fb))
            lo = ea
            hi = eb
            flo = fa
            root = 0.5 * (lo + hi)
            for _ in 1:90
                root = 0.5 * (lo + hi)
                fm = f(root)
                if !isfinite(fm)
                    hi = root
                elseif abs(fm) <= max(1.0e-7, 1.0e-12 * P)
                    break
                elseif signbit(flo) == signbit(fm)
                    lo = root
                    flo = fm
                else
                    hi = root
                end
                hi - lo <= 2.0e-13 * max(root, 1.0e-8) && break
            end
            if isempty(roots) ||
               abs(root - roots[end]) >
               1.0e-7 * max(root, roots[end], 1.0e-10)
                push!(roots, root)
            end
        end
        ea = eb
        fa = fb
    end

    stable_roots = Float64[]
    for eta in roots
        h = max(1.0e-8, 1.0e-5 * eta)
        elo = max(eta - h, 1.0e-12)
        ehi = min(eta + h, ETA_LIMIT - 1.0e-8)
        derivative = (f(ehi) - f(elo)) / (ehi - elo)
        if isfinite(derivative) && derivative > 0.0
            push!(stable_roots, eta / cf)
        end
    end
    return stable_roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    ph = lowercase(String(phase))
    if ph == "vapor"
        return first(roots), true
    elseif ph == "liquid"
        return last(roots), true
    elseif ph == "stable"
        best = first(roots)
        bestg = Inf
        for rho in roots
            q = _core(T, rho, x, m, sigma, epsilon, kij)
            if q.valid && q.Z > 0.0
                gres = q.alpha + q.Z - 1.0 - log(q.Z)
                if gres < bestg
                    bestg = gres
                    best = rho
                end
            end
        end
        return best, isfinite(bestg)
    else
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\"",
        ))
    end
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-4 * T)
    if T > 2.1 * h
        fm2 = _core(T - 2.0 * h, rho, x, m, sigma, epsilon, kij).alpha
        fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).alpha
        fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).alpha
        fp2 = _core(T + 2.0 * h, rho, x, m, sigma, epsilon, kij).alpha
        return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
    end
    f0 = _core(T, rho, x, m, sigma, epsilon, kij).alpha
    f1 = _core(T + h, rho, x, m, sigma, epsilon, kij).alpha
    f2 = _core(T + 2.0 * h, rho, x, m, sigma, epsilon, kij).alpha
    return (-3.0 * f0 + 4.0 * f1 - f2) / (2.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    q = _core(T, rho, x, m, sigma, epsilon, kij)
    q.valid && q.Z > 0.0 || return fill(NaN, length(x))

    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    ftotal(nvec) = begin
        nt = sum(nvec)
        xx = nvec ./ nt
        nt * _core(T, rho * nt, xx, m, sigma, epsilon, kij).alpha
    end

    nbase = copy(x)
    f0 = q.alpha
    @inbounds for k in 1:ncomp
        h = min(1.0e-5, max(1.0e-7, 0.2 * nbase[k]))
        if nbase[k] > 1.1 * h
            np = copy(nbase)
            nm = copy(nbase)
            np[k] += h
            nm[k] -= h
            mu = (ftotal(np) - ftotal(nm)) / (2.0 * h)
        else
            h = 1.0e-6
            n1 = copy(nbase)
            n2 = copy(nbase)
            n1[k] += h
            n2[k] += 2.0 * h
            mu = (-3.0 * f0 + 4.0 * ftotal(n1) - ftotal(n2)) /
                 (2.0 * h)
        end
        result[k] = mu - log(q.Z)
    end
    return result
end

function _failed_state()
    return (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = Float64[],
        phi = Float64[],
        converged = false,
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(rho, "molar density must be positive and finite"))

    xx, mm, ss, ee, kk =
        _validate_inputs(T, x, m, sigma_A, epsilon_K, kij)
    q = _core(T, rho, xx, mm, ss, ee, kk)
    if !q.valid
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false,
        )
    end

    return (
        P_Pa = rho * R * T * q.Z,
        Z = q.Z,
        Ares_J_mol = R * T * q.alpha,
        converged = isfinite(q.Z) && q.Z > 0.0,
    )
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase,
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(P, "pressure must be positive and finite"))

    xx, mm, ss, ee, kk =
        _validate_inputs(T, x, m, sigma_A, epsilon_K, kij)
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == length(xx) ||
        throw(DimensionMismatch("molar_mass_g_mol and x lengths differ"))
    all(isfinite, masses) && all(v -> v > 0.0, masses) ||
        throw(DomainError(masses, "molar masses must be positive and finite"))

    rho, ok = _select_density(T, P, xx, mm, ss, ee, kk, phase)
    ok || return _failed_state()

    q = _core(T, rho, xx, mm, ss, ee, kk)
    q.valid && q.Z > 0.0 || return _failed_state()

    alpha_T = _temperature_derivative(T, rho, xx, mm, ss, ee, kk)
    isfinite(alpha_T) || return _failed_state()

    hres = R * T * (-T * alpha_T + q.Z - 1.0)

    # Fixed-volume residual entropy, matching the supplied legacy/public
    # convention. The fixed-pressure residual entropy is this value plus
    # R*log(Z).
    sres = R * (-T * alpha_T - q.alpha)

    lphi = _lnphi(T, rho, xx, mm, ss, ee, kk)
    all(isfinite, lphi) || return _failed_state()

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = rho * sum(xx .* masses) / 1000.0,
        Z = q.Z,
        Ares_J_mol = R * T * q.alpha,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lphi,
        phi = exp.(lphi),
        converged = true,
    )
end

function _phase_data(T, P, x, m, sigma, epsilon, kij, phase)
    rho, ok = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    ok || return nothing

    q = _core(T, rho, x, m, sigma, epsilon, kij)
    q.valid && q.Z > 0.0 || return nothing

    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    all(isfinite, lp) || return nothing
    return (rho = rho, lnphi = lp)
end

function _failed_bubble(y)
    return (
        P_Pa = NaN,
        y_vapor = copy(y),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T = Float64(T_K)
    xx, mm, ss, ee, kk =
        _validate_inputs(T, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point supports binary systems only"))

    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must contain two entries"))
    all(isfinite, masses) && all(v -> v > 0.0, masses) ||
        throw(DomainError(masses, "molar masses must be positive and finite"))

    y = copy(xx)
    best = nothing
    bestscore = Inf

    for lp in range(log(1.0), log(1.0e9), length = 55)
        P = exp(lp)
        liquid = _phase_data(T, P, xx, mm, ss, ee, kk, "liquid")
        vapor = _phase_data(T, P, y, mm, ss, ee, kk, "vapor")
        if liquid !== nothing && vapor !== nothing &&
           liquid.rho > 1.02 * vapor.rho
            lnK = liquid.lnphi .- vapor.lnphi
            K = exp.(clamp.(lnK, -100.0, 100.0))
            S = sum(xx .* K)
            if isfinite(S) && S > 0.0
                score = abs(log(S))
                if score < bestscore
                    bestscore = score
                    best = (P = P, y = (xx .* K) ./ S)
                end
            end
        end
    end

    best === nothing && return _failed_bubble(y)
    P = best.P
    y = best.y

    best_result = nothing
    best_residual = Inf

    for _ in 1:100
        liquid = _phase_data(T, P, xx, mm, ss, ee, kk, "liquid")
        vapor = _phase_data(T, P, y, mm, ss, ee, kk, "vapor")
        if liquid === nothing || vapor === nothing ||
           liquid.rho <= 1.001 * vapor.rho
            break
        end

        lnK = liquid.lnphi .- vapor.lnphi
        K = exp.(clamp.(lnK, -100.0, 100.0))
        S = sum(xx .* K)
        isfinite(S) && S > 0.0 || break
        target_y = (xx .* K) ./ S

        residual = max(abs(log(S)), maximum(abs.(target_y .- y)))
        if residual < best_residual
            best_residual = residual
            best_result = (
                P = P,
                y = copy(target_y),
                rhol = liquid.rho,
                rhov = vapor.rho,
            )
        end

        if residual < 2.0e-8
            return (
                P_Pa = P,
                y_vapor = target_y,
                rho_liquid_mol_m3 = liquid.rho,
                rho_vapor_mol_m3 = vapor.rho,
                converged = true,
            )
        end

        logPnew = log(P) + clamp(log(S), -0.7, 0.7)
        P = exp(0.35 * log(P) + 0.65 * logPnew)
        y = 0.35 .* y .+ 0.65 .* target_y
        y ./= sum(y)
    end

    if best_result !== nothing && best_residual < 2.0e-6
        return (
            P_Pa = best_result.P,
            y_vapor = best_result.y,
            rho_liquid_mol_m3 = best_result.rhol,
            rho_vapor_mol_m3 = best_result.rhov,
            converged = true,
        )
    end

    return _failed_bubble(y)
end

end