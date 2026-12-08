module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, selfcheck
export R_GAS, N_AVOGADRO

const R_GAS = 8.31446261815324
const N_AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING_FRACTION = 0.74048

const A_COEFF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const B_COEFF = [
     0.7240946941   -0.5755498075     0.0976883116;
     2.2382791861    0.6995095521    -0.2557574982;
    -4.0025849485    3.8925673390    -9.1558561530;
   -21.003576815   -17.215471648     20.642075974;
    26.855641363   192.67226447     -38.804430052;
   206.55133841   -161.82646165      93.626774077;
  -355.60235612   -165.20769346     -29.666905585
]

function _prepare_inputs(T, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T, "temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(z -> z >= 0.0, xv) ||
        throw(DomainError(x, "mole fractions must be finite and nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(DomainError(x, "composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(DomainError(sx, "composition must sum to one"))
    xv ./= sx

    all(z -> isfinite(z) && z > 0.0, mv) ||
        throw(DomainError(m, "segment numbers must be finite and positive"))
    all(z -> isfinite(z) && z > 0.0, sv) ||
        throw(DomainError(sigma_A, "segment diameters must be finite and positive"))
    all(z -> isfinite(z) && z > 0.0, ev) ||
        throw(DomainError(epsilon_K, "epsilon/k values must be finite and positive"))

    ndims(kij) == 2 && size(kij, 1) == n && size(kij, 2) == n ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    kv = Float64.(kij)
    all(isfinite, kv) || throw(DomainError(kij, "kij entries must be finite"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, kv
end

function _validate_molar_masses(molar_mass_g_mol, n)
    M = Float64.(collect(molar_mass_g_mol))
    length(M) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must match the component count"))
    all(z -> isfinite(z) && z > 0.0, M) ||
        throw(DomainError(molar_mass_g_mol,
                          "molar masses must be finite and positive"))
    return M
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _mixture_data(T, rho, x, m, sigma, epsilon, kij)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(rho, "molar density must be finite and positive"))

    d = _diameters(T, sigma, epsilon)
    rho_number = rho * N_AVOGADRO / ANGSTROM3_PER_M3
    xi = zeros(Float64, 4)

    for p in 0:3
        s = 0.0
        for i in eachindex(x)
            s += x[i] * m[i] * d[i]^p
        end
        xi[p + 1] = (pi / 6.0) * rho_number * s
    end

    eta = xi[4]
    eta < MAX_PACKING_FRACTION ||
        throw(DomainError(eta, "packing fraction exceeds the physical limit"))

    mbar = sum(x .* m)
    n = length(x)
    sigma_ij = Matrix{Float64}(undef, n, n)
    epsilon_ij = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        sigma_ij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        epsilon_ij[i, j] > 0.0 ||
            throw(DomainError(epsilon_ij[i, j],
                              "combined epsilon/k must be positive"))
    end

    return d, rho_number, xi, eta, mbar, sigma_ij, epsilon_ij
end

@inline function _g_hs(di, dj, xi2, eta)
    om = 1.0 - eta
    q = di * dj / (di + dj)
    return 1.0 / om + q * 3.0 * xi2 / om^2 +
           q^2 * 2.0 * xi2^2 / om^3
end

@inline function _rho_dg_hs(di, dj, xi2, eta)
    om = 1.0 - eta
    q = di * dj / (di + dj)
    return eta / om^2 +
           q * (3.0 * xi2 / om^2 + 6.0 * xi2 * eta / om^3) +
           q^2 * (4.0 * xi2^2 / om^3 +
                  6.0 * xi2^2 * eta / om^4)
end

function _chain_coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)

    for i in 1:7
        a[i] = A_COEFF[i, 1] + f1 * A_COEFF[i, 2] +
               f2 * A_COEFF[i, 3]
        b[i] = B_COEFF[i, 1] + f1 * B_COEFF[i, 2] +
               f2 * B_COEFF[i, 3]
    end
    return a, b
end

function _dispersion_moments(T, x, m, sigma_ij, epsilon_ij)
    M1 = 0.0
    M2 = 0.0
    n = length(x)

    for i in 1:n, j in 1:n
        common = x[i] * x[j] * m[i] * m[j] * sigma_ij[i, j]^3
        reduced_epsilon = epsilon_ij[i, j] / T
        M1 += common * reduced_epsilon
        M2 += common * reduced_epsilon^2
    end
    return M1, M2
end

@inline function _C1_C2(eta, mbar)
    om = 1.0 - eta
    q = 2.0 - eta
    term1 = mbar * (8.0 * eta - 2.0 * eta^2) / om^4
    term2 = (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om * q)^2
    C1 = 1.0 / (1.0 + term1 + term2)

    derivative_denominator =
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * q)^3
    C2 = -C1^2 * derivative_denominator
    return C1, C2
end

function _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    d, rho_number, xi, eta, mbar, sigma_ij, epsilon_ij =
        _mixture_data(T, rho, x, m, sigma, epsilon, kij)

    xi0, xi1, xi2 = xi[1], xi[2], xi[3]
    om = 1.0 - eta

    ahs = (3.0 * xi1 * xi2 / om +
           xi2^3 / (eta * om^2) +
           (xi2^3 / eta^2 - xi0) * log1p(-eta)) / xi0

    ahc = mbar * ahs
    for i in eachindex(x)
        gii = _g_hs(d[i], d[i], xi2, eta)
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    acoef, bcoef = _chain_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    power = 1.0
    for j in 0:6
        I1 += acoef[j + 1] * power
        I2 += bcoef[j + 1] * power
        power *= eta
    end

    C1, _ = _C1_C2(eta, mbar)
    M1, M2 = _dispersion_moments(T, x, m, sigma_ij, epsilon_ij)
    adisp = -2.0 * pi * rho_number * I1 * M1 -
            pi * rho_number * mbar * C1 * I2 * M2

    return ahc + adisp
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    d, rho_number, xi, eta, mbar, sigma_ij, epsilon_ij =
        _mixture_data(T, rho, x, m, sigma, epsilon, kij)

    xi0, xi1, xi2 = xi[1], xi[2], xi[3]
    om = 1.0 - eta

    Zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          xi2^3 * (3.0 - eta) / (xi0 * om^3)

    Zhc = mbar * Zhs
    for i in eachindex(x)
        gii = _g_hs(d[i], d[i], xi2, eta)
        rdg = _rho_dg_hs(d[i], d[i], xi2, eta)
        Zhc -= x[i] * (m[i] - 1.0) * rdg / gii
    end

    acoef, bcoef = _chain_coefficients(mbar)
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    power = 1.0
    for j in 0:6
        detaI1 += acoef[j + 1] * (j + 1) * power
        detaI2 += bcoef[j + 1] * (j + 1) * power
        I2 += bcoef[j + 1] * power
        power *= eta
    end

    C1, C2 = _C1_C2(eta, mbar)
    M1, M2 = _dispersion_moments(T, x, m, sigma_ij, epsilon_ij)

    Zdisp = -2.0 * pi * rho_number * detaI1 * M1 -
            pi * rho_number * mbar *
            (C1 * detaI2 + C2 * eta * I2) * M2

    Z = 1.0 + Zhc + Zdisp
    ares = _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    P = Z * rho * R_GAS * T
    return P, Z, ares
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, kv =
        _prepare_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    P, Z, ares = _pressure_raw(T, rho, xv, mv, sv, ev, kv)
    ok = isfinite(P) && isfinite(Z) && isfinite(ares)
    return (P_Pa=P,
            Z=Z,
            Ares_J_mol=R_GAS * T * ares,
            converged=ok)
end

@inline function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    diameter_moment = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * diameter_moment)
    return rho_number * ANGSTROM3_PER_M3 / N_AVOGADRO
end

function _bisect_density(T, targetP, x, m, sigma, epsilon, kij,
                         eta_lo, eta_hi)
    flo = _pressure_raw(T, _rho_from_eta(T, eta_lo, x, m, sigma, epsilon),
                        x, m, sigma, epsilon, kij)[1] - targetP

    for iteration in 1:100
        eta_mid = 0.5 * (eta_lo + eta_hi)
        rho_mid = _rho_from_eta(T, eta_mid, x, m, sigma, epsilon)
        fmid = _pressure_raw(T, rho_mid, x, m, sigma, epsilon, kij)[1] -
               targetP

        if abs(fmid) <= max(1.0e-6 * targetP, 1.0e-3) ||
           abs(eta_hi - eta_lo) <= 2.0e-13 * max(eta_mid, 1.0e-12)
            return rho_mid
        end

        if signbit(flo) == signbit(fmid)
            eta_lo = eta_mid
            flo = fmid
        else
            eta_hi = eta_mid
        end
    end

    eta_mid = 0.5 * (eta_lo + eta_hi)
    return _rho_from_eta(T, eta_mid, x, m, sigma, epsilon)
end

function _density_roots(T, targetP, x, m, sigma, epsilon, kij)
    targetP > 0.0 || throw(DomainError(targetP, "pressure must be positive"))

    etas = Float64[]
    eta_ceiling = MAX_PACKING_FRACTION * (1.0 - 1.0e-10)
    log_min = log(1.0e-13)
    log_max = log(eta_ceiling)

    for k in 0:500
        push!(etas, exp(log_min + (log_max - log_min) * k / 500.0))
    end
    for k in 1:500
        push!(etas, eta_ceiling * k / 500.0)
    end
    sort!(etas)

    roots = Float64[]
    previous_eta = etas[1]
    previous_rho = _rho_from_eta(T, previous_eta, x, m, sigma, epsilon)
    previous_f = _pressure_raw(T, previous_rho, x, m, sigma, epsilon, kij)[1] -
                 targetP

    for q in 2:length(etas)
        eta = etas[q]
        if eta == previous_eta
            continue
        end
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)[1] - targetP

        if isfinite(previous_f) && isfinite(f) &&
           signbit(previous_f) != signbit(f)
            root = _bisect_density(T, targetP, x, m, sigma, epsilon, kij,
                                   previous_eta, eta)
            if isempty(roots) || abs(root - roots[end]) >
                                 1.0e-7 * max(root, roots[end])
                push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    return roots
end

function _select_density(T, targetP, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, targetP, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return minimum(roots), true
    elseif phase == "liquid"
        return maximum(roots), true
    end

    scores = Float64[]
    for rho in roots
        _, Z, ares = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
        push!(scores, log(rho) + ares + Z)
    end
    return roots[argmin(scores)], true
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-3 * T)
    if T <= 2.1 * h
        h = 0.2 * T
    end
    fm2 = _ares_raw(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_raw(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_raw(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_raw(T + 2.0h, rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _lnphi_raw(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    lnphi = Vector{Float64}(undef, n)
    f0 = _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-6

    for k in 1:n
        if x[k] > 2.5h
            np = copy(x)
            nm = copy(x)
            np[k] += h
            nm[k] -= h

            total_p = 1.0 + h
            total_m = 1.0 - h
            fp = total_p * _ares_raw(T, rho * total_p, np ./ total_p,
                                      m, sigma, epsilon, kij)
            fm = total_m * _ares_raw(T, rho * total_m, nm ./ total_m,
                                      m, sigma, epsilon, kij)
            mu_res = (fp - fm) / (2.0h)
        else
            n1 = copy(x)
            n2 = copy(x)
            n1[k] += h
            n2[k] += 2.0h
            f1 = (1.0 + h) *
                 _ares_raw(T, rho * (1.0 + h), n1 ./ (1.0 + h),
                           m, sigma, epsilon, kij)
            f2 = (1.0 + 2.0h) *
                 _ares_raw(T, rho * (1.0 + 2.0h), n2 ./ (1.0 + 2.0h),
                           m, sigma, epsilon, kij)
            mu_res = (-3.0 * f0 + 4.0 * f1 - f2) / (2.0h)
        end
        lnphi[k] = mu_res - log(Z)
    end

    return lnphi
end

function _failed_state(n)
    return (rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n),
            phi=fill(NaN, n),
            converged=false)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, kv =
        _prepare_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(P, "pressure must be finite and positive"))
    M = _validate_molar_masses(molar_mass_g_mol, length(xv))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho, ok = _select_density(T, P, xv, mv, sv, ev, kv, phase_name)
    ok || return _failed_state(length(xv))

    Pcalc, Z, ares = _pressure_raw(T, rho, xv, mv, sv, ev, kv)
    if !(isfinite(Pcalc) && isfinite(Z) && Z > 0.0 && isfinite(ares))
        return _failed_state(length(xv))
    end

    da_dT = _temperature_derivative(T, rho, xv, mv, sv, ev, kv)
    Ares = R_GAS * T * ares
    Hres = R_GAS * T * (-T * da_dT + Z - 1.0)
    Sres = R_GAS * (-T * da_dT - ares)
    lnphi = _lnphi_raw(T, rho, xv, mv, sv, ev, kv, Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    rho_mass = rho * sum(xv .* M) / 1000.0

    converged = all(isfinite, lnphi) &&
                abs(Pcalc - P) <= max(2.0e-6 * P, 1.0)

    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho_mass,
            mass_density_kg_m3=rho_mass,
            Z=Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lnphi,
            phi=phi,
            converged=converged)
end

function _phase_lnphi(T, P, composition, m, sigma, epsilon, kij, phase)
    rho, ok = _select_density(T, P, composition, m, sigma, epsilon,
                              kij, phase)
    ok || return fill(NaN, length(composition)), NaN, false
    _, Z, _ = _pressure_raw(T, rho, composition, m, sigma, epsilon, kij)
    isfinite(Z) && Z > 0.0 ||
        return fill(NaN, length(composition)), NaN, false
    lnphi = _lnphi_raw(T, rho, composition, m, sigma, epsilon, kij, Z)
    return lnphi, rho, all(isfinite, lnphi)
end

function _bubble_residual(T, P, x, y_start, m, sigma, epsilon, kij)
    lnphi_l, rho_l, ok_l =
        _phase_lnphi(T, P, x, m, sigma, epsilon, kij, "liquid")
    ok_l || return NaN, copy(y_start), NaN, NaN, false

    y = copy(y_start)
    y ./= sum(y)
    rho_v = NaN
    S = NaN
    converged_y = false

    for iteration in 1:60
        lnphi_v, rho_v, ok_v =
            _phase_lnphi(T, P, y, m, sigma, epsilon, kij, "vapor")
        ok_v || return NaN, y, rho_l, NaN, false

        lnK = clamp.(lnphi_l .- lnphi_v, -100.0, 100.0)
        unnormalized = x .* exp.(lnK)
        S = sum(unnormalized)
        isfinite(S) && S > 0.0 ||
            return NaN, y, rho_l, rho_v, false

        target = unnormalized ./ S
        error = maximum(abs.(target .- y))
        y .= 0.45 .* y .+ 0.55 .* target
        y ./= sum(y)

        if error < 2.0e-9
            converged_y = true
            break
        end
    end

    converged_y || return NaN, y, rho_l, rho_v, false
    rho_l > 1.01 * rho_v ||
        return NaN, y, rho_l, rho_v, false

    lnphi_v, rho_v, ok_v =
        _phase_lnphi(T, P, y, m, sigma, epsilon, kij, "vapor")
    ok_v || return NaN, y, rho_l, rho_v, false
    lnK = clamp.(lnphi_l .- lnphi_v, -100.0, 100.0)
    unnormalized = x .* exp.(lnK)
    S = sum(unnormalized)
    y = unnormalized ./ S

    return log(S), y, rho_l, rho_v, true
end

function _failed_bubble()
    return (P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, kv =
        _prepare_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(z -> z > 0.0, x) ||
        throw(DomainError(x_liquid,
                          "binary bubble-point mole fractions must be positive"))
    _validate_molar_masses(molar_mass_g_mol, 2)

    P = 1.0e5
    y = copy(x)

    for iteration in 1:70
        residual, ynew, rho_l, rho_v, ok =
            _bubble_residual(T, P, x, y, mv, sv, ev, kv)
        if ok
            if abs(residual) < 2.0e-8 &&
               maximum(abs.(ynew .- y)) < 2.0e-7
                return (P_Pa=P,
                        y_vapor=ynew ./ sum(ynew),
                        rho_liquid_mol_m3=rho_l,
                        rho_vapor_mol_m3=rho_v,
                        converged=true)
            end
            y = ynew
            log_step = clamp(0.65 * residual, -1.25, 1.25)
            P = clamp(P * exp(log_step), 100.0, 1.0e9)
        else
            break
        end
    end

    previous_valid = false
    previous_logP = NaN
    previous_residual = NaN
    previous_y = copy(x)
    bracket = nothing

    for logP in range(log(100.0), log(1.0e9), length=60)
        trialP = exp(logP)
        residual, trial_y, rho_l, rho_v, ok =
            _bubble_residual(T, trialP, x, previous_y, mv, sv, ev, kv)
        if ok
            if abs(residual) < 1.0e-8
                return (P_Pa=trialP,
                        y_vapor=trial_y ./ sum(trial_y),
                        rho_liquid_mol_m3=rho_l,
                        rho_vapor_mol_m3=rho_v,
                        converged=true)
            end
            if previous_valid && signbit(previous_residual) != signbit(residual)
                bracket = (previous_logP, logP, previous_residual,
                           residual, copy(previous_y), copy(trial_y))
                break
            end
            previous_valid = true
            previous_logP = logP
            previous_residual = residual
            previous_y = trial_y
        end
    end

    bracket === nothing && return _failed_bubble()

    lo, hi, flo, fhi, ylo, yhi = bracket
    final_y = copy(ylo)
    final_rho_l = NaN
    final_rho_v = NaN

    for iteration in 1:70
        mid = 0.5 * (lo + hi)
        trialP = exp(mid)
        yseed = 0.5 .* (ylo .+ yhi)
        residual, trial_y, rho_l, rho_v, ok =
            _bubble_residual(T, trialP, x, yseed, mv, sv, ev, kv)

        if !ok
            return _failed_bubble()
        end

        final_y = trial_y
        final_rho_l = rho_l
        final_rho_v = rho_v

        if abs(residual) < 2.0e-8 || abs(hi - lo) < 2.0e-9
            return (P_Pa=trialP,
                    y_vapor=final_y ./ sum(final_y),
                    rho_liquid_mol_m3=final_rho_l,
                    rho_vapor_mol_m3=final_rho_v,
                    converged=true)
        end

        if signbit(flo) == signbit(residual)
            lo = mid
            flo = residual
            ylo = trial_y
        else
            hi = mid
            fhi = residual
            yhi = trial_y
        end
    end

    return _failed_bubble()
end

function selfcheck()
    result = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable",
    )

    density_ok = result.converged &&
                 abs(result.rho_mol_m3 - 411.07) / 411.07 < 0.01
    z_ok = abs(result.Z - 0.9813) < 0.005
    ares_ok = abs(result.Ares_J_mol - (-46.8815)) < 2.0
    sres_ok = abs(result.Sres_J_mol_K - (-0.2367)) < 0.01

    return (passed=density_ok && z_ok && ares_ok && sres_ok,
            density_ok=density_ok,
            Z_ok=z_ok,
            Ares_ok=ares_ok,
            Sres_ok=sres_ok,
            result=result)
end

end