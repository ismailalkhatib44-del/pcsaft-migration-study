module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI = π
const ANGSTROM3_TO_M3 = 1.0e-30
const MAX_ETA = 0.7405

const ACOEF = [
    0.91056314451539  -0.30840169182720  -0.09061483509767
    0.63612814494991   0.18605311591713   0.45278428063920
    2.68613478913903  -2.50300472586548   0.59627007280101
  -26.5473624914884   21.4197936296668   -1.72418291311787
   97.7592087835073  -65.2558853303492   -4.13021125311661
 -159.591540865600    83.3186804808856   13.7766318697211
   91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BCOEF = [
    0.72409469413165  -0.57554980753450   0.09768831158356
    2.23827918609380   0.69950955214436  -0.25575749824020
   -4.00258494846342   3.89256733895307  -9.15585615312610
  -21.0035768148465  -17.2154716477721   20.6420759741261
   26.8556413638562  192.672264465249    -38.8044300521325
  206.551338406619  -161.826461651045     93.6267740778390
 -355.602356121780  -165.207693460566    -29.6669055851473
]

function _as_vector(value, name)
    if value isa Number
        return [Float64(value)]
    end
    result = Float64.(collect(value))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    return result
end

function _validate(T, x, m, sigma, eps, kij;
                   pressure=nothing, rho=nothing, molar_mass=nothing)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("T_K must be positive and finite"))

    if pressure !== nothing
        isfinite(pressure) && pressure > 0 ||
            throw(ArgumentError("P_Pa must be positive and finite"))
    end

    if rho !== nothing
        isfinite(rho) && rho > 0 ||
            throw(ArgumentError("rho_mol_m3 must be positive and finite"))
    end

    xx = _as_vector(x, "x")
    mm = _as_vector(m, "m")
    ss = _as_vector(sigma, "sigma_A")
    ee = _as_vector(eps, "epsilon_K")
    n = length(xx)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    kk = if kij isa Number
        n == 1 && abs(Float64(kij)) <= 1e-10 ||
            throw(ArgumentError("scalar kij is only valid for a one-component system"))
        zeros(n, n)
    else
        Float64.(collect(kij))
    end

    size(kk) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))

    all(v -> isfinite(v) && v >= 0, xx) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sum(xx) > 0 ||
        throw(ArgumentError("composition sum must be positive"))
    xx ./= sum(xx)

    all(v -> isfinite(v) && v > 0, mm) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(v -> isfinite(v) && v > 0, ss) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(v -> isfinite(v) && v > 0, ee) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))

    if molar_mass !== nothing
        masses = _as_vector(molar_mass, "molar_mass_g_mol")
        length(masses) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(v -> isfinite(v) && v > 0, masses) ||
            throw(ArgumentError("molar_mass_g_mol must contain positive finite values"))
    end

    for i in 1:n
        abs(kk[i, i]) <= 1e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xx, mm, ss, ee, kk
end

function _diameter(T, sigma, eps)
    sigma .* (1 .- 0.12 .* exp.(-3.0 .* eps ./ T))
end

function _coefficients(mbar)
    u = (mbar - 1.0) / mbar
    v = u * (mbar - 2.0) / mbar
    a = [ACOEF[i, 1] + u * ACOEF[i, 2] + v * ACOEF[i, 3]
         for i in 1:7]
    b = [BCOEF[i, 1] + u * BCOEF[i, 2] + v * BCOEF[i, 3]
         for i in 1:7]
    return a, b
end

function _poly(c, eta)
    value = 0.0
    first_derivative = 0.0
    second_derivative = 0.0

    for j in 0:6
        value += c[j + 1] * eta^j
        first_derivative += c[j + 1] * (j + 1) * eta^j
        if j > 0
            second_derivative += c[j + 1] * j * (j + 1) * eta^(j - 1)
        end
    end

    return value, first_derivative, second_derivative
end

function _thermo(T, eta, x, m, sigma, eps, kij)
    0.0 < eta < MAX_ETA ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    n = length(x)
    d = _diameter(T, sigma, eps)
    mbar = sum(x[i] * m[i] for i in 1:n)

    z0t = PI / 6.0 * sum(x[i] * m[i] for i in 1:n)
    z1t = PI / 6.0 * sum(x[i] * m[i] * d[i] for i in 1:n)
    z2t = PI / 6.0 * sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    z3t = PI / 6.0 * sum(x[i] * m[i] * d[i]^3 for i in 1:n)

    rho = eta / z3t
    z0 = rho * z0t
    z1 = rho * z1t
    z2 = rho * z2t
    zms = 1.0 - eta

    g = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)

    for i in 1:n
        for j in 1:n
            dab = d[i] * d[j] / (d[i] + d[j])
            q = dab * z2

            g[i, j] = 1.0 / zms +
                      3.0 * q / zms^2 +
                      2.0 * q^2 / zms^3

            dg[i, j] = 1.0 / zms^2 +
                       3.0 * dab * z2 * (1.0 + eta) /
                       (eta * zms^3) +
                       (dab * z2 / zms^2)^2 *
                       (4.0 + 2.0 * eta) / eta

            d2g[i, j] = 2.0 / zms^3 +
                        6.0 * dab * z2 * (2.0 + eta) /
                        (eta * zms^4) +
                        (2.0 * dab * z2 / eta)^2 *
                        (1.0 + 4.0 * eta + eta^2) / zms^5
        end
    end

    ahs = (3.0 * z1 * z2 / zms +
           z2^3 / (eta * zms^2) +
           (z2^3 / eta^2 - z0) * log1p(-eta)) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(g[i, i]) for i in 1:n)

    acoeff, bcoeff = _coefficients(mbar)
    i1, di1, d2i1 = _poly(acoeff, eta)
    i2, di2, d2i2 = _poly(bcoeff, eta)

    order1 = 0.0
    order2 = 0.0

    for i in 1:n
        for j in 1:n
            sij = (sigma[i] + sigma[j]) / 2.0
            eij = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j])
            base = x[i] * x[j] * m[i] * m[j] * sij^3
            order1 += base * eij / T
            order2 += base * (eij / T)^2
        end
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (zms * (2.0 - eta))^2

    c1 = 1.0 / cden

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
        (1.0 - mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) /
        (zms * (2.0 - eta))^4
    )

    adisp = -2.0 * PI * rho * i1 * order1 -
            PI * rho * mbar * c1 * i2 * order2
    ares = ahc + adisp

    zhs = mbar * (
        eta / zms +
        3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 / z0 * (3.0 - eta) / zms^3
    )

    zhsd = mbar * (
        1.0 / zms^2 +
        3.0 * z1 * z2 / (z0 * eta) * (1.0 + eta) / zms^3 +
        6.0 * z2^3 / (z0 * eta * zms^4)
    )

    zhc = 0.0
    zhcd = 0.0

    for i in 1:n
        weight = x[i] * (1.0 - m[i])
        ratio = dg[i, i] / g[i, i]
        zhc += weight * eta * ratio
        zhcd += weight * (-eta * ratio^2 +
                          ratio +
                          eta * d2g[i, i] / g[i, i])
    end

    zdsp = -2.0 * PI * rho * di1 * order1 -
           PI * rho * order2 * mbar *
           (c2 * i2 * eta + c1 * di2)

    zdsp_d = zdsp / eta -
             2.0 * PI * rho * d2i1 * order1 -
             PI * rho * order2 * mbar *
             (c3 * i2 * eta + 2.0 * c2 * di2 + c1 * d2i2)

    z = 1.0 + zhs + zhc + zdsp
    zd = zhsd + zhcd + zdsp_d

    return (
        ares=ares,
        z=z,
        zd=zd,
        rho=rho,
        eta=eta,
        mbar=mbar
    )
end

function _eta_from_rho(T, rho_mol, x, m, sigma, eps)
    d = _diameter(T, sigma, eps)
    rho_particle = rho_mol / (NA * 1.0e30)
    PI / 6.0 * rho_particle *
    sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    q = _thermo(T, eta, x, m, sigma, eps, kij)
    q.z * q.rho * NA * 1.0e30 * KB * T
end

function _safe_pressure(T, eta, x, m, sigma, eps, kij)
    try
        value = _pressure_eta(T, eta, x, m, sigma, eps, kij)
        return isfinite(value) ? value : NaN
    catch
        return NaN
    end
end

function _bisect_pressure(T, P, lo, hi, x, m, sigma, eps, kij)
    flo = _safe_pressure(T, lo, x, m, sigma, eps, kij) - P
    fhi = _safe_pressure(T, hi, x, m, sigma, eps, kij) - P

    isfinite(flo) && isfinite(fhi) || return NaN

    for _ in 1:110
        mid = (lo + hi) / 2.0
        fm = _safe_pressure(T, mid, x, m, sigma, eps, kij) - P

        if !isfinite(fm)
            hi = mid
            continue
        end

        if abs(fm) <= 1.0e-12 * max(P, 1.0) ||
           hi - lo <= 1.0e-13 * max(mid, 1.0)
            return mid
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    return (lo + hi) / 2.0
end

function _roots(T, P, x, m, sigma, eps, kij)
    grid = Float64[]

    for exponent in range(-14.0, -3.0, length=150)
        push!(grid, 10.0^exponent)
    end
    append!(grid, collect(range(0.001, MAX_ETA - 0.00015, length=500)))
    sort!(grid)

    values = [_safe_pressure(T, eta, x, m, sigma, eps, kij) - P
              for eta in grid]

    roots = Float64[]

    for i in 1:length(grid)-1
        fa = values[i]
        fb = values[i + 1]

        if isfinite(fa) && abs(fa) <= 1.0e-11 * max(P, 1.0)
            push!(roots, grid[i])
        end

        if isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)
            root = _bisect_pressure(
                T, P, grid[i], grid[i + 1],
                x, m, sigma, eps, kij
            )
            isfinite(root) && push!(roots, root)
        end
    end

    if isfinite(values[end]) &&
       abs(values[end]) <= 1.0e-11 * max(P, 1.0)
        push!(roots, grid[end])
    end

    if isempty(roots)
        d = _diameter(T, sigma, eps)
        z3t = PI / 6.0 * sum(x[i] * m[i] * d[i]^3
                             for i in eachindex(x))
        eta = clamp(P * z3t / (NA * 1.0e30 * KB * T),
                    1.0e-14, MAX_ETA - 1.0e-8)

        for _ in 1:100
            pnow = _safe_pressure(T, eta, x, m, sigma, eps, kij)
            isfinite(pnow) || break

            delta = max(eta * 1.0e-5, 1.0e-8)
            left = max(eta - delta, 1.0e-14)
            right = min(eta + delta, MAX_ETA - 1.0e-8)
            pl = _safe_pressure(T, left, x, m, sigma, eps, kij)
            pr = _safe_pressure(T, right, x, m, sigma, eps, kij)
            isfinite(pl) && isfinite(pr) || break

            derivative = (pr - pl) / (right - left)
            abs(derivative) > 0 || break

            next_eta = clamp(
                eta - (pnow - P) / derivative,
                1.0e-14,
                MAX_ETA - 1.0e-8
            )

            if abs(pnow - P) <= 1.0e-10 * max(P, 1.0)
                push!(roots, eta)
                break
            end

            abs(next_eta - eta) <= 1.0e-13 * max(eta, 1.0) &&
                push!(roots, next_eta)

            eta = next_eta
        end
    end

    sort!(roots)
    unique_roots = Float64[]

    for root in roots
        if all(abs(root - old) > 1.0e-7 * max(root, old)
               for old in unique_roots)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _phase_q(T, P, x, m, sigma, eps, kij, phase)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, x, m, sigma, eps, kij)
    isempty(roots) && return nothing

    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        best = first(roots)
        best_g = Inf

        for candidate in roots
            q = _thermo(T, candidate, x, m, sigma, eps, kij)
            if q.z > 0.0
                gres = q.ares + q.z - 1.0 - log(q.z)
                if gres < best_g
                    best_g = gres
                    best = candidate
                end
            end
        end

        best
    end

    return _thermo(T, eta, x, m, sigma, eps, kij)
end

function _ares_at_rho(T, rho_particle, x, m, sigma, eps, kij)
    d = _diameter(T, sigma, eps)
    eta = PI / 6.0 * rho_particle *
          sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    _thermo(T, eta, x, m, sigma, eps, kij).ares
end

function _lnphi(T, q, x, m, sigma, eps, kij)
    n = length(x)
    partial = zeros(n)
    step = 1.0e-6

    for k in 1:n
        xp = copy(x)
        xp[k] += step

        if x[k] > step
            xm = copy(x)
            xm[k] -= step
            partial[k] = (
                _ares_at_rho(T, q.rho, xp, m, sigma, eps, kij) -
                _ares_at_rho(T, q.rho, xm, m, sigma, eps, kij)
            ) / (2.0 * step)
        else
            partial[k] = (
                _ares_at_rho(T, q.rho, xp, m, sigma, eps, kij) -
                q.ares
            ) / step
        end
    end

    common = q.ares + q.z - 1.0 - dot(x, partial) - log(q.z)
    [common + partial[i] for i in 1:n]
end

function _failed_state(n)
    (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)

    xx, mm, ss, ee, kk = _validate(
        T, x, m, sigma_A, epsilon_K, kij;
        pressure=P, molar_mass=molar_mass_g_mol
    )

    q = _phase_q(T, P, xx, mm, ss, ee, kk, phase)
    q === nothing && return _failed_state(length(xx))

    masses = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
    rho_mol = q.rho * NA * 1.0e30
    mass_density = rho_mol * dot(xx, masses) / 1000.0

    dt = min(max(1.0e-5, 1.0e-4 * T), 0.5 * T)
    ap = _ares_at_rho(T + dt, q.rho, xx, mm, ss, ee, kk)
    am = _ares_at_rho(T - dt, q.rho, xx, mm, ss, ee, kk)
    da_dT = (ap - am) / (2.0 * dt)

    ares = R * T * q.ares
    hres = R * T * (-T * da_dT + q.z - 1.0)
    sres = R * (-q.ares - T * da_dT + log(q.z))
    lnphi = _lnphi(T, q, xx, mm, ss, ee, kk)

    finite = all(isfinite, (
        rho_mol, mass_density, q.z, ares, hres, sres
    )) && all(isfinite, lnphi)

    (
        rho_mol_m3=rho_mol,
        molar_density_mol_m3=rho_mol,
        mass_density_kg_m3=mass_density,
        Z=q.z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=exp.(lnphi),
        lnphi=lnphi,
        converged=finite
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho_mol = Float64(rho_mol_m3)

    xx, mm, ss, ee, kk = _validate(
        T, x, m, sigma_A, epsilon_K, kij;
        rho=rho_mol
    )

    eta = _eta_from_rho(T, rho_mol, xx, mm, ss, ee)
    q = _thermo(T, eta, xx, mm, ss, ee, kk)
    pressure = q.z * rho_mol * R * T

    (
        P_Pa=pressure,
        Z=q.z,
        Ares_J_mol=R * T * q.ares,
        converged=isfinite(pressure) && isfinite(q.z)
    )
end

function _bubble_at_pressure(T, P, x, m, sigma, eps, kij)
    roots = _roots(T, P, x, m, sigma, eps, kij)
    length(roots) >= 2 || return nothing

    liquid_eta = last(roots)
    vapor_eta = first(roots)
    liquid_eta - vapor_eta > 1.0e-7 || return nothing

    ql = _thermo(T, liquid_eta, x, m, sigma, eps, kij)
    lnl = _lnphi(T, ql, x, m, sigma, eps, kij)

    y = copy(x)
    converged = false

    for _ in 1:160
        vapor_roots = _roots(T, P, y, m, sigma, eps, kij)
        isempty(vapor_roots) && return nothing

        qv = _thermo(T, first(vapor_roots), y, m, sigma, eps, kij)
        lnv = _lnphi(T, qv, y, m, sigma, eps, kij)

        raw = [
            x[i] * exp(clamp(lnl[i] - lnv[i], -700.0, 700.0))
            for i in eachindex(x)
        ]
        ynew = raw ./ sum(raw)

        if maximum(abs.(ynew .- y)) < 1.0e-9
            y = ynew
            converged = true
            break
        end

        y = 0.5 .* y .+ 0.5 .* ynew
    end

    converged || return nothing

    final_roots = _roots(T, P, y, m, sigma, eps, kij)
    isempty(final_roots) && return nothing

    qv = _thermo(T, first(final_roots), y, m, sigma, eps, kij)
    lnv = _lnphi(T, qv, y, m, sigma, eps, kij)

    residual = log(sum(
        x[i] * exp(clamp(lnl[i] - lnv[i], -700.0, 700.0))
        for i in eachindex(x)
    ))

    return residual, y, ql, qv
end

function _failed_bubble(x)
    (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)

    xx, mm, ss, ee, kk = _validate(
        T, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    pressures = [10.0^v for v in range(-2.0, 10.0, length=150)]
    values = Union{Nothing, Float64}[]

    for pressure in pressures
        result = _bubble_at_pressure(
            T, pressure, xx, mm, ss, ee, kk
        )
        push!(values, result === nothing ? nothing : result[1])
    end

    bracket = nothing

    for i in 1:length(pressures)-1
        if values[i] !== nothing &&
           values[i + 1] !== nothing &&
           signbit(values[i]) != signbit(values[i + 1])
            bracket = (log(pressures[i]), log(pressures[i + 1]))
            break
        end
    end

    bracket === nothing && return _failed_bubble(xx)

    lo, hi = bracket
    low = _bubble_at_pressure(
        T, exp(lo), xx, mm, ss, ee, kk
    )
    low === nothing && return _failed_bubble(xx)
    flo = low[1]

    for _ in 1:100
        mid = (lo + hi) / 2.0
        result = _bubble_at_pressure(
            T, exp(mid), xx, mm, ss, ee, kk
        )
        result === nothing && return _failed_bubble(xx)

        fm = result[1]

        if abs(fm) < 1.0e-9
            lo = mid
            hi = mid
            break
        elseif signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    pressure = exp((lo + hi) / 2.0)
    result = _bubble_at_pressure(
        T, pressure, xx, mm, ss, ee, kk
    )
    result === nothing && return _failed_bubble(xx)

    _, y, ql, qv = result

    (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=ql.rho * NA * 1.0e30,
        rho_vapor_mol_m3=qv.rho * NA * 1.0e30,
        converged=true
    )
end

end