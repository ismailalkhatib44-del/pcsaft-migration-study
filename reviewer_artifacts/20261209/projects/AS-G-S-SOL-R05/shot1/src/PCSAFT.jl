module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.7404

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
     0.72409469413165    -0.57554980753450     0.09768831158356;
     2.23827918609380     0.69950955214436    -0.25575749816100;
    -4.00258494846342     3.89256733995307    -9.15585615297321;
   -21.0035768148465    -17.2154716477721     20.6420759743972;
    26.8556413626615    192.672264465249     -38.8044300620579;
   206.551338406619    -161.826461648765      93.6267740763291;
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _vector(name, value)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(value))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    any(v -> !isfinite(v), result) &&
        throw(ArgumentError("$name contains a non-finite value"))
    return result
end

function _inputs(T, x0, m0, sigma0, epsilon0, kij0)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    x = _vector("x", x0)
    m = _vector("m", m0)
    sigma = _vector("sigma_A", sigma0)
    epsilon = _vector("epsilon_K", epsilon0)
    n = length(x)

    length(m) == n && length(sigma) == n && length(epsilon) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    n <= 2 || throw(ArgumentError("only one- and two-component systems are supported"))

    any(v -> v < 0.0, x) &&
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(x)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    x ./= sx

    any(v -> v <= 0.0, m) &&
        throw(ArgumentError("segment numbers must be positive"))
    any(v -> v <= 0.0, sigma) &&
        throw(ArgumentError("segment diameters must be positive"))
    any(v -> v <= 0.0, epsilon) &&
        throw(ArgumentError("energy parameters must be positive"))

    kij0 isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij0) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kij = Float64.(Array(kij0))
    any(v -> !isfinite(v), kij) &&
        throw(ArgumentError("kij contains a non-finite value"))

    for i in 1:n
        abs(kij[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in (i + 1):n
            abs(kij[i, j] - kij[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, x, m, sigma, epsilon, kij
end

function _molar_masses(mw0, n)
    mw = _vector("molar_mass_g_mol", mw0)
    length(mw) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    any(v -> v <= 0.0, mw) &&
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficient_vectors(mbar)
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    a = ACOEF[:, 1] .+ q1 .* ACOEF[:, 2] .+ q2 .* ACOEF[:, 3]
    b = BCOEF[:, 1] .+ q1 .* BCOEF[:, 2] .+ q2 .* BCOEF[:, 3]
    return a, b
end

function _eta_scale(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    volume_sum = sum(x .* m .* d.^3)
    return (pi / 6.0) * (N_A / 1.0e30) * volume_sum
end

function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol >= 0.0 || return (NaN, NaN, NaN)
    if rho_mol == 0.0
        return (0.0, 1.0, 0.0)
    end

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_num = rho_mol * N_A / 1.0e30

    zeta0 = 0.0
    zeta1 = 0.0
    zeta2 = 0.0
    zeta3 = 0.0
    for i in 1:n
        w = x[i] * m[i]
        zeta0 += w
        zeta1 += w * d[i]
        zeta2 += w * d[i]^2
        zeta3 += w * d[i]^3
    end
    zeta0 *= (pi / 6.0) * rho_num
    zeta1 *= (pi / 6.0) * rho_num
    zeta2 *= (pi / 6.0) * rho_num
    zeta3 *= (pi / 6.0) * rho_num

    eta = zeta3
    if !(isfinite(eta) && eta > 0.0 && eta < ETA_LIMIT)
        return (NaN, NaN, eta)
    end

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (eta * om^2) +
        (zeta2^3 / eta^2 - zeta0) * log(om)
    ) / zeta0

    gdiag = zeros(Float64, n)
    dgdiag = zeros(Float64, n)
    ahc = mbar * ahs

    for i in 1:n
        dij = 0.5 * d[i]
        q = dij * zeta2
        g = 1.0 / om + 3.0 * q / om^2 + 2.0 * q^2 / om^3
        dg = 1.0 / om^2 +
             3.0 * dij * zeta2 * (1.0 + eta) / (eta * om^3) +
             (dij * zeta2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
        gdiag[i] = g
        dgdiag[i] = dg
        ahc -= x[i] * (m[i] - 1.0) * log(g)
    end

    acoef, bcoef = _coefficient_vectors(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    eta_power = 1.0
    for j in 0:6
        I1 += acoef[j + 1] * eta_power
        I2 += bcoef[j + 1] * eta_power
        d_eta_I1 += (j + 1) * acoef[j + 1] * eta_power
        d_eta_I2 += (j + 1) * bcoef[j + 1] * eta_power
        eta_power *= eta
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_energy = epsilonij / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    cden = 1.0 +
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

    adisp = -2.0 * pi * rho_num * I1 * order1 -
             pi * rho_num * mbar * C1 * I2 * order2
    ares = ahc + adisp

    zhs = mbar * (
        eta / om +
        3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
        zeta2^3 * (3.0 - eta) / (zeta0 * om^3)
    )

    zhc = 0.0
    for i in 1:n
        zhc += x[i] * (1.0 - m[i]) * eta * dgdiag[i] / gdiag[i]
    end

    zdisp = -2.0 * pi * rho_num * d_eta_I1 * order1 -
        pi * rho_num * order2 * mbar *
        (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + zhs + zhc + zdisp
    return ares, Z, eta
end

function _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    ares, Z, eta = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    P = Z * rho * R * T
    return P, Z, ares, eta
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4 * T, 1.0e-4)
    if T - 2.0h <= 0.0
        h = 0.2 * T
    end
    fmm = _ares_z(T - 2.0h, rho, x, m, sigma, epsilon, kij)[1]
    fm  = _ares_z(T - h, rho, x, m, sigma, epsilon, kij)[1]
    fp  = _ares_z(T + h, rho, x, m, sigma, epsilon, kij)[1]
    fpp = _ares_z(T + 2.0h, rho, x, m, sigma, epsilon, kij)[1]
    return (fmm - 8.0fm + 8.0fp - fpp) / (12.0h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    a0, Z, eta = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(a0) && isfinite(Z) && Z > 0.0 && eta < ETA_LIMIT)
        return fill(NaN, n)
    end

    result = zeros(Float64, n)
    V = 1.0 / rho
    h = 1.0e-4

    function total_residual(k, delta)
        amounts = copy(x)
        amounts[k] += delta
        nt = sum(amounts)
        if nt <= 0.0 || amounts[k] < 0.0
            return NaN
        end
        composition = amounts ./ nt
        density = nt / V
        av = _ares_z(T, density, composition, m, sigma, epsilon, kij)[1]
        return nt * av
    end

    for k in 1:n
        chemical = if x[k] > 2.0h
            (total_residual(k, -2.0h) -
             8.0 * total_residual(k, -h) +
             8.0 * total_residual(k, h) -
             total_residual(k, 2.0h)) / (12.0h)
        else
            f0 = a0
            f1 = total_residual(k, h)
            f2 = total_residual(k, 2.0h)
            f3 = total_residual(k, 3.0h)
            f4 = total_residual(k, 4.0h)
            (-25.0f0 + 48.0f1 - 36.0f2 + 16.0f3 - 3.0f4) / (12.0h)
        end
        result[k] = chemical - log(Z)
    end
    return result
end

function _eta_to_density(eta, T, x, m, sigma, epsilon)
    scale = _eta_scale(T, x, m, sigma, epsilon)
    return eta / scale
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    eta_grid = Float64[]
    for q in range(-12.0, -3.0; length=100)
        push!(eta_grid, 10.0^q)
    end
    append!(eta_grid, range(0.001, ETA_LIMIT - 1.0e-7; length=700))
    sort!(unique!(eta_grid))

    roots = Float64[]
    previous_eta = eta_grid[1]
    previous_rho = _eta_to_density(previous_eta, T, x, m, sigma, epsilon)
    previous_f = _pressure_core(T, previous_rho, x, m, sigma, epsilon, kij)[1] -
                 Ptarget

    for index in 2:length(eta_grid)
        current_eta = eta_grid[index]
        current_rho = _eta_to_density(current_eta, T, x, m, sigma, epsilon)
        current_f = _pressure_core(T, current_rho, x, m, sigma, epsilon, kij)[1] -
                    Ptarget

        if isfinite(previous_f) && isfinite(current_f) &&
           (previous_f == 0.0 || current_f == 0.0 ||
            signbit(previous_f) != signbit(current_f))
            lo = previous_eta
            hi = current_eta
            flo = previous_f

            for iteration in 1:100
                mid = 0.5 * (lo + hi)
                rho_mid = _eta_to_density(mid, T, x, m, sigma, epsilon)
                fmid = _pressure_core(
                    T, rho_mid, x, m, sigma, epsilon, kij
                )[1] - Ptarget

                if !isfinite(fmid)
                    hi = mid
                    continue
                end
                if abs(fmid) <= max(1.0e-8 * Ptarget, 1.0e-5) ||
                   hi - lo <= 1.0e-13
                    lo = mid
                    hi = mid
                    break
                elseif signbit(fmid) == signbit(flo)
                    lo = mid
                    flo = fmid
                else
                    hi = mid
                end
            end

            eta_root = 0.5 * (lo + hi)
            rho_root = _eta_to_density(eta_root, T, x, m, sigma, epsilon)
            if isempty(roots) ||
               abs(rho_root - roots[end]) > 1.0e-7 * max(1.0, rho_root)
                push!(roots, rho_root)
            end
        end

        previous_eta = current_eta
        previous_f = current_f
    end

    sort!(roots)
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return first(roots), true
    elseif phase == "liquid"
        return last(roots), true
    end

    best = first(roots)
    best_g = Inf
    for rho in roots
        _, Z, ares, _ = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(Z) && Z > 0.0
            gres = ares + Z - 1.0 - log(Z)
            if gres < best_g
                best_g = gres
                best = rho
            end
        end
    end
    return best, isfinite(best_g)
end

function _state_result(T, rho, x, m, sigma, epsilon, mw, kij, converged)
    Pcalc, Z, ares, eta = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    if !converged || !(isfinite(Pcalc) && isfinite(Z) && isfinite(ares))
        return (
            rho_mol_m3=NaN,
            molar_density_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(x)),
            phi=fill(NaN, length(x)),
            converged=false
        )
    end

    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    Ares = R * T * ares
    Hres = R * T * (-T * dadt + Z - 1.0)
    Sres = R * (-T * dadt - ares + log(Z))
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    phi = exp.(lnphi)
    mass_density = rho * sum(x .* mw) / 1000.0
    ok = all(isfinite, (rho, Z, Ares, Hres, Sres)) &&
         all(isfinite, lnphi) && eta < ETA_LIMIT

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x0, m0, sigma_A0, epsilon_K0, kij0
)
    T, x, m, sigma, epsilon, kij =
        _inputs(T_K, x0, m0, sigma_A0, epsilon_K0, kij0)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    P, Z, ares, eta = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    ok = isfinite(P) && isfinite(Z) && isfinite(ares) &&
         P > 0.0 && Z > 0.0 && eta < ETA_LIMIT
    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=R * T * ares,
        rho_mol_m3=rho,
        converged=ok
    )
end

function evaluate_state(
    T_K, P_Pa, x0, m0, sigma_A0, epsilon_K0,
    molar_mass_g_mol0, kij0, phase0
)
    T, x, m, sigma, epsilon, kij =
        _inputs(T_K, x0, m0, sigma_A0, epsilon_K0, kij0)
    mw = _molar_masses(molar_mass_g_mol0, length(x))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase = lowercase(String(phase0))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho, converged = _select_density(
        T, P, x, m, sigma, epsilon, kij, phase
    )
    return _state_result(
        T, rho, x, m, sigma, epsilon, mw, kij, converged
    )
end

function _bubble_residual(T, P, x, y0, m, sigma, epsilon, kij)
    y = copy(y0)
    y ./= sum(y)

    rho_l, ok_l = _select_density(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    ok_l || return (NaN, y, NaN, NaN, false)

    lnphi_l = _lnphi(T, rho_l, x, m, sigma, epsilon, kij)
    all(isfinite, lnphi_l) || return (NaN, y, NaN, NaN, false)

    rho_v = NaN
    logS = NaN
    converged_y = false

    for iteration in 1:120
        rho_v, ok_v = _select_density(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        ok_v || return (NaN, y, rho_l, NaN, false)

        lnphi_v = _lnphi(T, rho_v, y, m, sigma, epsilon, kij)
        all(isfinite, lnphi_v) ||
            return (NaN, y, rho_l, rho_v, false)

        log_terms = log.(max.(x, 1.0e-300)) .+ lnphi_l .- lnphi_v
        shift = maximum(log_terms)
        weights = exp.(log_terms .- shift)
        Sscaled = sum(weights)
        ynew = weights ./ Sscaled
        logS = shift + log(Sscaled)

        error = maximum(abs.(ynew .- y))
        if error < 2.0e-10
            y = ynew
            converged_y = true
            break
        end
        y = 0.55 .* ynew .+ 0.45 .* y
        y ./= sum(y)
    end

    if !converged_y || !(rho_l > 1.005 * rho_v)
        return (logS, y, rho_l, rho_v, false)
    end
    return (logS, y, rho_l, rho_v, true)
end

function bubble_point(
    T_K, x_liquid0, m0, sigma_A0, epsilon_K0,
    molar_mass_g_mol0, kij0
)
    T, x, m, sigma, epsilon, kij =
        _inputs(T_K, x_liquid0, m0, sigma_A0, epsilon_K0, kij0)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _molar_masses(molar_mass_g_mol0, length(x))

    pressures = exp.(range(log(1.0), log(1.0e9); length=72))
    previous = nothing
    bracket = nothing

    for P in pressures
        residual, y, rho_l, rho_v, ok =
            _bubble_residual(T, P, x, x, m, sigma, epsilon, kij)
        if ok && isfinite(residual)
            current = (P=P, f=residual, y=y, rl=rho_l, rv=rho_v)
            if abs(residual) < 1.0e-8
                return (
                    P_Pa=P,
                    y_vapor=y,
                    rho_liquid_mol_m3=rho_l,
                    rho_vapor_mol_m3=rho_v,
                    converged=true
                )
            end
            if previous !== nothing &&
               signbit(previous.f) != signbit(current.f)
                bracket = (previous, current)
                break
            end
            previous = current
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    low, high = bracket
    if low.P > high.P
        low, high = high, low
    end
    best = abs(low.f) < abs(high.f) ? low : high

    for iteration in 1:70
        logP = 0.5 * (log(low.P) + log(high.P))
        P = exp(logP)
        yseed = 0.5 .* (low.y .+ high.y)
        residual, y, rho_l, rho_v, ok =
            _bubble_residual(T, P, x, yseed, m, sigma, epsilon, kij)
        if !ok || !isfinite(residual)
            P = sqrt(P * low.P)
            residual, y, rho_l, rho_v, ok =
                _bubble_residual(T, P, x, low.y, m, sigma, epsilon, kij)
            ok || break
        end

        current = (P=P, f=residual, y=y, rl=rho_l, rv=rho_v)
        if abs(current.f) < abs(best.f)
            best = current
        end
        if abs(residual) < 2.0e-9 ||
           abs(log(high.P / low.P)) < 2.0e-10
            best = current
            break
        end
        if signbit(residual) == signbit(low.f)
            low = current
        else
            high = current
        end
    end

    ok = isfinite(best.P) && all(isfinite, best.y) &&
         isfinite(best.rl) && isfinite(best.rv) &&
         abs(best.f) < 2.0e-6 && best.rl > 1.005 * best.rv

    return (
        P_Pa=best.P,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.rl,
        rho_vapor_mol_m3=best.rv,
        converged=ok
    )
end

end