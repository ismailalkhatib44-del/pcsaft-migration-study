module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PI = π

const ACOEF = [
    0.91056314451539 -0.30840169182720 -0.09061483509767
    0.63612814494991  0.18605311591713  0.45278428063920
    2.68613478913903 -2.50300472586548  0.59627007280101
   -26.5473624914884 21.4197936296668 -1.72418291311787
    97.7592087835073 -65.2558853303492 -4.13021125311661
  -159.591540865600 83.3186804808856 13.7766318697211
    91.2977740839123 -33.7469229297323 -8.67284703679646
]

const BCOEF = [
    0.72409469413165 -0.57554980753450  0.09768831158356
    2.23827918609380  0.69950955214436 -0.25575749824020
   -4.00258494846342  3.89256733895307 -9.15585615297321
   -21.0035768148465 -17.2154716477721 20.6420759731261
    26.8556413638562 192.672264465249 -38.8044300521325
    206.551338406619 -161.826461651045 93.6267740778390
  -355.602356121780 -165.207693460566 -29.6669055851473
]

function _validate(T, x, m, sigma, eps, kij;
                   pressure=nothing, rho=nothing, molar_mass=nothing)
    T > 0 && isfinite(T) || throw(ArgumentError("T_K must be positive"))
    pressure === nothing || (pressure > 0 && isfinite(pressure)) ||
        throw(ArgumentError("P_Pa must be positive"))
    rho === nothing || (rho > 0 && isfinite(rho)) ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    n = length(x)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(eps) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(eps))
    kk = Float64.(kij)

    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sum(xx) > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xx ./= sum(xx)

    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(v -> isfinite(v) && v > 0.0, ss) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(v -> isfinite(v) && v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))

    if molar_mass !== nothing
        length(molar_mass) == n ||
            throw(ArgumentError("molar_mass has the wrong length"))
        all(v -> isfinite(v) && v > 0.0, molar_mass) ||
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

function _diameters(T, sigma, eps)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
end

function _poly_derivatives(c, eta)
    value = 0.0
    first = 0.0
    second = 0.0
    for i in 0:6
        value += c[i + 1] * eta^i
        first += c[i + 1] * (i + 1) * eta^i
        i >= 1 && (second += c[i + 1] * (i + 1) * i * eta^(i - 1))
    end
    return value, first, second
end

function _coefficients(mbar)
    a = zeros(7)
    b = zeros(7)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] + q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] + q2 * BCOEF[i, 3]
    end
    return a, b
end

function _thermo_eta(T, eta, x, m, sigma, eps, kij)
    0.0 < eta < 0.7405 ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    n = length(x)
    d = _diameters(T, sigma, eps)
    mbar = sum(x[i] * m[i] for i in 1:n)

    z0t = PI / 6.0 * sum(x[i] * m[i] for i in 1:n)
    z1t = PI / 6.0 * sum(x[i] * m[i] * d[i] for i in 1:n)
    z2t = PI / 6.0 * sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    z3t = PI / 6.0 * sum(x[i] * m[i] * d[i]^3 for i in 1:n)

    rho = eta / z3t
    z0 = rho * z0t
    z1 = rho * z1t
    z2 = rho * z2t
    z3 = eta
    zms = 1.0 - eta

    dij = zeros(n, n)
    sij = zeros(n, n)
    eij = zeros(n, n)

    for i in 1:n, j in 1:n
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        eij[i, j] = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j])
    end

    g = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)

    for i in 1:n, j in 1:n
        q = dij[i, j] * z2
        g[i, j] = 1.0 / zms + 3.0 * q / zms^2 + 2.0 * q^2 / zms^3
        dg[i, j] = 1.0 / zms^2 +
                   3.0 * dij[i, j] * z2 * (1.0 + eta) / (eta * zms^3) +
                   (dij[i, j] * z2 / zms^2)^2 * (4.0 + 2.0 * eta) / eta
        d2g[i, j] = 2.0 / zms^3 +
                    6.0 * dij[i, j] * z2 * (2.0 + eta) / (eta * zms^4) +
                    (2.0 * dij[i, j] * z2 / eta)^2 *
                    (1.0 + 4.0 * eta + eta^2) / zms^5
    end

    ahs = (3.0 * z1 * z2 / zms +
           z2^3 / (z3 * zms^2) +
           (z2^3 / z3^2 - z0) * log1p(-eta)) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(g[i, i]) for i in 1:n)

    acoef, bcoef = _coefficients(mbar)
    I1, dI1, d2I1 = _poly_derivatives(acoef, eta)
    I2, dI2, d2I2 = _poly_derivatives(bcoef, eta)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        term = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        order1 += term * eij[i, j] / T
        order2 += term * (eij[i, j] / T)^2
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
           (1.0 - mbar) * (20.0 * eta - 27.0 * eta^2 +
           12.0 * eta^3 - 2.0 * eta^4) / (zms * (2.0 - eta))^2
    c1 = 1.0 / cden

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
        48.0 * eta + 40.0) / (zms * (2.0 - eta))^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
        (1.0 - mbar) * (-6.0 * eta^4 - 48.0 * eta^3 +
        288.0 * eta^2 - 480.0 * eta + 264.0) /
        (zms * (2.0 - eta))^4
    )

    adisp = -2.0 * PI * rho * I1 * order1 -
            PI * rho * mbar * c1 * I2 * order2
    ares = ahc + adisp

    zhs = mbar * (
        z3 / zms +
        3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 / z0 * (3.0 - z3) / zms^3
    )

    zhsd = mbar * (
        1.0 / zms^2 +
        3.0 * z1 * z2 / (z0 * z3) * (1.0 + z3) / zms^3 +
        6.0 * z2^3 / (z0 * z3 * zms^4)
    )

    zhc = 0.0
    zhcd = 0.0
    for i in 1:n
        q = x[i] * (1.0 - m[i])
        zhc += q * eta / g[i, i] * dg[i, i]
        zhcd += q * (
            -eta * (dg[i, i] / g[i, i])^2 +
            dg[i, i] / g[i, i] +
            eta * d2g[i, i] / g[i, i]
        )
    end

    zdsp = -2.0 * PI * rho * dI1 * order1 -
           PI * rho * order2 * mbar * (c2 * I2 * eta + c1 * dI2)

    zdspp = zdsp / eta -
            2.0 * PI * rho * d2I1 * order1 -
            PI * rho * order2 * mbar *
            (c3 * I2 * eta + 2.0 * c2 * dI2 + c1 * d2I2)

    z = 1.0 + zhs + zhc + zdsp
    zd = zhsd + zhcd + zdspp

    return (ares=ares, z=z, zd=zd, rho=rho, eta=eta, g=g,
            mbar=mbar, d=d, z3t=z3t)
end

function _a_at_rho(T, rho, x, m, sigma, eps, kij)
    d = _diameters(T, sigma, eps)
    eta = PI / 6.0 * rho *
          sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    _thermo_eta(T, eta, x, m, sigma, eps, kij).ares
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    q = _thermo_eta(T, eta, x, m, sigma, eps, kij)
    rho_mol = q.rho * NA * 1.0e30
    q.z * rho_mol * R * T
end

function _root_candidates(T, P, x, m, sigma, eps, kij)
    etas = [10.0^v for v in range(-25.0, -3.0, length=120)]
    append!(etas, collect(range(0.001, 0.74035, length=180)))
    sort!(etas)

    values = similar(etas)
    for i in eachindex(etas)
        values[i] = _pressure_eta(T, etas[i], x, m, sigma, eps, kij) - P
    end

    roots = Float64[]
    for i in 1:length(etas)-1
        fa = values[i]
        fb = values[i + 1]
        if isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)
            lo = etas[i]
            hi = etas[i + 1]
            flo = fa

            for _ in 1:90
                mid = 0.5 * (lo + hi)
                fm = _pressure_eta(T, mid, x, m, sigma, eps, kij) - P
                if abs(fm) / P < 1e-11 ||
                   hi - lo < 1e-13 * max(1.0, mid)
                    lo = mid
                    hi = mid
                    break
                end

                if signbit(flo) == signbit(fm)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end

            root = 0.5 * (lo + hi)
            if all(abs(root - r) > 1e-7 * max(root, r) for r in roots)
                push!(roots, root)
            end
        end
    end

    if isempty(roots)
        d = _diameters(T, sigma, eps)
        z3t = PI / 6.0 *
              sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
        mol_per_eta = NA * 1.0e30 / z3t
        eta = clamp(P / (R * T * mol_per_eta), 1e-20, 0.739)

        for _ in 1:100
            q = _thermo_eta(T, eta, x, m, sigma, eps, kij)
            pcalc = q.z * q.rho * NA * 1.0e30 * R * T
            dp = (q.z + eta * q.zd) * mol_per_eta * R * T
            abs(dp) > 0.0 || break

            next_eta = clamp(
                eta - (pcalc - P) / dp,
                1e-20, 0.74035
            )

            if abs(next_eta - eta) < 1e-12 * max(1.0, eta)
                eta = next_eta
                break
            end
            eta = next_eta
        end

        if abs(_pressure_eta(T, eta, x, m, sigma, eps, kij) - P) / P < 1e-7
            push!(roots, eta)
        end
    end

    sort!(roots)
    roots
end

function _phase_solution(T, P, x, m, sigma, eps, kij, phase)
    roots = _root_candidates(T, P, x, m, sigma, eps, kij)
    isempty(roots) && return nothing

    ph = lowercase(String(phase))
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    elseif ph == "stable"
        best = roots[1]
        bestg = Inf
        for root in roots
            q = _thermo_eta(T, root, x, m, sigma, eps, kij)
            gr = q.ares + q.z - 1.0 - log(q.z)
            if gr < bestg
                bestg = gr
                best = root
            end
        end
        best
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end

    _thermo_eta(T, eta, x, m, sigma, eps, kij)
end

function _lnphi(T, q, x, m, sigma, eps, kij)
    n = length(x)
    partials = zeros(n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h

        if x[k] > h
            xm[k] -= h
            partials[k] = (
                _a_at_rho(T, q.rho, xp, m, sigma, eps, kij) -
                _a_at_rho(T, q.rho, xm, m, sigma, eps, kij)
            ) / (2.0 * h)
        else
            partials[k] = (
                _a_at_rho(T, q.rho, xp, m, sigma, eps, kij) - q.ares
            ) / h
        end
    end

    common = q.ares + q.z - 1.0 - dot(x, partials)
    [common + partials[i] - log(q.z) for i in 1:n]
end

function _failed_state(n)
    return (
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
    xx, mm, ss, ee, kk = _validate(
        Float64(T_K), x, m, sigma_A, epsilon_K, kij;
        pressure=Float64(P_Pa),
        molar_mass=molar_mass_g_mol
    )

    T = Float64(T_K)
    P = Float64(P_Pa)
    q = _phase_solution(T, P, xx, mm, ss, ee, kk, phase)
    q === nothing && return _failed_state(length(xx))

    rho_mol = q.rho * NA * 1.0e30
    mass = Float64.(collect(molar_mass_g_mol))
    mass_density = rho_mol * dot(xx, mass) / 1000.0

    hT = min(0.01 * T, max(1.0e-3, 1.0e-4 * T))
    ap = _a_at_rho(T + hT, q.rho, xx, mm, ss, ee, kk)
    am = _a_at_rho(T - hT, q.rho, xx, mm, ss, ee, kk)
    da_dT = (ap - am) / (2.0 * hT)

    hres = R * T * (-T * da_dT + q.z - 1.0)
    sres = R * (-q.ares - T * da_dT + log(q.z))
    lnphi = _lnphi(T, q, xx, mm, ss, ee, kk)

    return (
        rho_mol_m3=rho_mol,
        molar_density_mol_m3=rho_mol,
        mass_density_kg_m3=mass_density,
        Z=q.z,
        Ares_J_mol=R * T * q.ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=exp.(lnphi),
        lnphi=lnphi,
        converged=true
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, mm, ss, ee, kk = _validate(
        Float64(T_K), x, m, sigma_A, epsilon_K, kij;
        rho=Float64(rho_mol_m3)
    )

    T = Float64(T_K)
    rho_mol = Float64(rho_mol_m3)
    rho_particle = rho_mol / (NA * 1.0e30)
    d = _diameters(T, ss, ee)
    eta = PI / 6.0 * rho_particle *
          sum(xx[i] * mm[i] * d[i]^3 for i in eachindex(xx))

    q = _thermo_eta(T, eta, xx, mm, ss, ee, kk)
    P = q.z * rho_mol * R * T

    return (
        P_Pa=P,
        Z=q.z,
        Ares_J_mol=R * T * q.ares,
        converged=isfinite(P)
    )
end

function _bubble_residual(T, P, x, m, sigma, eps, kij)
    roots = _root_candidates(T, P, x, m, sigma, eps, kij)
    length(roots) >= 2 || return nothing

    qv = _thermo_eta(T, first(roots), x, m, sigma, eps, kij)
    ql = _thermo_eta(T, last(roots), x, m, sigma, eps, kij)
    abs(ql.eta - qv.eta) > 1e-7 || return nothing

    lnl = _lnphi(T, ql, x, m, sigma, eps, kij)
    lnv = _lnphi(T, qv, x, m, sigma, eps, kij)

    weights = [
        x[i] * exp(clamp(lnl[i] - lnv[i], -700.0, 700.0))
        for i in eachindex(x)
    ]

    log(sum(weights)), ql, qv, lnl, lnv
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
    xx, mm, ss, ee, kk = _validate(
        Float64(T_K), x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    T = Float64(T_K)
    pressures = [10.0^v for v in range(0.0, 9.0, length=90)]
    values = Vector{Union{Nothing, Float64}}(undef, length(pressures))

    for i in eachindex(pressures)
        result = _bubble_residual(T, pressures[i], xx, mm, ss, ee, kk)
        values[i] = result === nothing ? nothing : result[1]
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
    rlo = _bubble_residual(T, exp(lo), xx, mm, ss, ee, kk)
    rlo === nothing && return _failed_bubble(xx)
    flo = rlo[1]

    for _ in 1:80
        mid = 0.5 * (lo + hi)
        result = _bubble_residual(T, exp(mid), xx, mm, ss, ee, kk)
        result === nothing && return _failed_bubble(xx)
        fm = result[1]

        if abs(fm) < 1e-9
            lo = mid
            hi = mid
            break
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    P = exp(0.5 * (lo + hi))
    result = _bubble_residual(T, P, xx, mm, ss, ee, kk)
    result === nothing && return _failed_bubble(xx)

    _, ql, qv, lnl, lnv = result
    weights = [
        xx[i] * exp(clamp(lnl[i] - lnv[i], -700.0, 700.0))
        for i in 1:2
    ]
    y = weights ./ sum(weights)

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=ql.rho * NA * 1.0e30,
        rho_vapor_mol_m3=qv.rho * NA * 1.0e30,
        converged=abs(sum(weights) - 1.0) < 2e-6
    )
end

end