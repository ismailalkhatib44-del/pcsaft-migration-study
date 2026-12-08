module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PI = π

const ACOEF = [
  0.91056314451539 -0.30840169182720 -0.09061483509767
  0.63612814494991  0.18605311591713  0.45278428063920
  2.68613478913903 -2.50300472586548  0.59627007280101
 -26.5473624914884  21.4197936296668 -1.72418291311787
 97.7592087835073 -65.2558853303492 -4.13021125311661
 -159.591540865600 83.3186804808856 13.7766318697211
 91.2977740839123 -33.7469229297323 -8.67284703679646
]

const BCOEF = [
  0.72409469413165 -0.57554980753450  0.09768831158356
  2.23827918609380  0.69950955214436 -0.25575749824020
 -4.00258494846342  3.89256733895307 -9.1558561531261
 -21.0035768148465 -17.2154716477721 20.6420759741261
 26.8556413638562 192.672264465249 -38.8044300521325
 206.551338406619 -161.826461651045 93.6267740778390
 -355.602356121780 -165.207693460566 -29.6669055851473
]

function _validated(T, x, m, sigma, eps, kij;
                    pressure=nothing, rho=nothing, molar_mass=nothing)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("T_K must be positive and finite"))

    pressure === nothing || (isfinite(pressure) && pressure > 0) ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    rho === nothing || (isfinite(rho) && rho > 0) ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    n = length(x)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(eps) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(eps))
    kk = Float64.(kij)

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
        length(molar_mass) == n ||
            throw(ArgumentError("molar_mass has the wrong length"))
        all(v -> isfinite(v) && v > 0, molar_mass) ||
            throw(ArgumentError(
                "molar_mass_g_mol must contain positive finite values"))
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

_diameter(T, sigma, eps) = sigma .* (1 .- 0.12 .* exp.(-3 .* eps ./ T))

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar

    a = [ACOEF[i, 1] + q1 * ACOEF[i, 2] + q2 * ACOEF[i, 3]
         for i in 1:7]
    b = [BCOEF[i, 1] + q1 * BCOEF[i, 2] + q2 * BCOEF[i, 3]
         for i in 1:7]

    return a, b
end

function _poly(c, eta)
    value = 0.0
    first_eta_times = 0.0
    second_eta_times = 0.0

    for i in 0:6
        value += c[i + 1] * eta^i
        first_eta_times += c[i + 1] * (i + 1) * eta^i
        if i > 0
            second_eta_times += c[i + 1] * i * (i + 1) * eta^(i - 1)
        end
    end

    return value, first_eta_times, second_eta_times
end

function _thermo(T, eta, x, m, sigma, eps, kij)
    0 < eta < 0.7405 ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    n = length(x)
    d = _diameter(T, sigma, eps)
    mbar = sum(x[i] * m[i] for i in 1:n)

    z0t = PI / 6 * sum(x[i] * m[i] for i in 1:n)
    z1t = PI / 6 * sum(x[i] * m[i] * d[i] for i in 1:n)
    z2t = PI / 6 * sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    z3t = PI / 6 * sum(x[i] * m[i] * d[i]^3 for i in 1:n)

    rho = eta / z3t
    z0 = rho * z0t
    z1 = rho * z1t
    z2 = rho * z2t
    zms = 1 - eta

    dab = zeros(n, n)
    sij = zeros(n, n)
    eij = zeros(n, n)
    g = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)

    for i in 1:n, j in 1:n
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])
        sij[i, j] = (sigma[i] + sigma[j]) / 2
        eij[i, j] = sqrt(eps[i] * eps[j]) * (1 - kij[i, j])

        q = dab[i, j] * z2
        g[i, j] = 1 / zms + 3 * q / zms^2 + 2 * q^2 / zms^3

        dg[i, j] = 1 / zms^2 +
                   3 * dab[i, j] * z2 * (1 + eta) /
                   (eta * zms^3) +
                   (dab[i, j] * z2 / zms^2)^2 *
                   (4 + 2 * eta) / eta

        d2g[i, j] = 2 / zms^3 +
                    6 * dab[i, j] * z2 * (2 + eta) /
                    (eta * zms^4) +
                    (2 * dab[i, j] * z2 / eta)^2 *
                    (1 + 4 * eta + eta^2) / zms^5
    end

    ahs = (3 * z1 * z2 / zms +
           z2^3 / (eta * zms^2) +
           (z2^3 / eta^2 - z0) * log1p(-eta)) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1) * log(g[i, i]) for i in 1:n)

    acoef, bcoef = _coefficients(mbar)
    I1, eI1, e2I1 = _poly(acoef, eta)
    I2, eI2, e2I2 = _poly(bcoef, eta)

    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        term = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        order1 += term * eij[i, j] / T
        order2 += term * (eij[i, j] / T)^2
    end

    cden = 1 +
           mbar * (8 * eta - 2 * eta^2) / zms^4 +
           (1 - mbar) *
           (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
           (zms * (2 - eta))^2

    c1 = 1 / cden

    c2 = -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / zms^5 +
        (1 - mbar) *
        (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (zms * (2 - eta))^3
    )

    c3 = 2 * c2^2 / c1 - c1^2 * (
        mbar * (-12 * eta^2 + 72 * eta + 60) / zms^6 +
        (1 - mbar) *
        (-6 * eta^4 - 48 * eta^3 + 288 * eta^2 -
         480 * eta + 264) /
        (zms * (2 - eta))^4
    )

    adisp = -2 * PI * rho * I1 * order1 -
            PI * rho * mbar * c1 * I2 * order2

    ares = ahc + adisp

    zhs = mbar * (
        eta / zms +
        3 * z1 * z2 / (z0 * zms^2) +
        z2^3 / z0 * (3 - eta) / zms^3
    )

    zhsd = mbar * (
        1 / zms^2 +
        3 * z1 * z2 / (z0 * eta) * (1 + eta) / zms^3 +
        6 * z2^3 / (z0 * eta * zms^4)
    )

    zhc = 0.0
    zhcd = 0.0

    for i in 1:n
        w = x[i] * (1 - m[i])
        zhc += w * eta / g[i, i] * dg[i, i]
        zhcd += w * (
            -eta * (dg[i, i] / g[i, i])^2 +
            dg[i, i] / g[i, i] +
            eta * d2g[i, i] / g[i, i]
        )
    end

    zdsp = -2 * PI * rho * eI1 * order1 -
           PI * rho * order2 * mbar *
           (c2 * I2 * eta + c1 * eI2)

    zdsp_d = zdsp / eta -
             2 * PI * rho * e2I1 * order1 -
             PI * rho * order2 * mbar *
             (c3 * I2 * eta + 2 * c2 * eI2 + c1 * e2I2)

    z = 1 + zhs + zhc + zdsp
    zd = zhsd + zhcd + zdsp_d

    return (
        ares=ares,
        z=z,
        zd=zd,
        rho=rho,
        eta=eta,
        g=g,
        mbar=mbar
    )
end

function _eta_from_rho(T, rho_mol, x, m, sigma, eps)
    d = _diameter(T, sigma, eps)
    rho_particle = rho_mol / (NA * 1e30)

    PI / 6 * rho_particle *
    sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    q = _thermo(T, eta, x, m, sigma, eps, kij)

    # q.rho is molecules per Å^3.  Convert to molecules per m^3
    # and use k_B = R / N_A.
    q.z * q.rho * 1e30 * (R / NA) * T
end

function _roots(T, P, x, m, sigma, eps, kij)
    grid = [10.0^v for v in range(-24.0, -3.0, length=150)]
    append!(grid, collect(range(0.001, 0.74035, length=220)))
    sort!(grid)

    vals = Float64[]
    for eta in grid
        value = _pressure_eta(T, eta, x, m, sigma, eps, kij) - P
        push!(vals, value)
    end

    roots = Float64[]

    for i in 1:length(grid)-1
        fa = vals[i]
        fb = vals[i + 1]

        if isfinite(fa) && abs(fa) / max(P, 1.0) < 1e-12
            push!(roots, grid[i])
        end

        if isfinite(fa) && isfinite(fb) &&
           signbit(fa) != signbit(fb)
            lo = grid[i]
            hi = grid[i + 1]
            flo = fa

            for _ in 1:100
                mid = (lo + hi) / 2
                fm = _pressure_eta(T, mid, x, m, sigma, eps, kij) - P

                if !isfinite(fm)
                    break
                end

                if abs(fm) / max(P, 1.0) < 1e-12 ||
                   hi - lo < 1e-13 * max(mid, 1.0)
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

            push!(roots, (lo + hi) / 2)
        end
    end

    if isfinite(vals[end]) &&
       abs(vals[end]) / max(P, 1.0) < 1e-12
        push!(roots, grid[end])
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if all(abs(root - old) > 1e-7 * max(root, old)
               for old in unique_roots)
            push!(unique_roots, root)
        end
    end

    unique_roots
end

function _phase_q(T, P, x, m, sigma, eps, kij, phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, x, m, sigma, eps, kij)
    isempty(roots) && return nothing

    eta = if p == "vapor"
        first(roots)
    elseif p == "liquid"
        last(roots)
    else
        best = first(roots)
        bestg = Inf

        for candidate in roots
            q = _thermo(T, candidate, x, m, sigma, eps, kij)
            if q.z > 0
                gr = q.ares + q.z - 1 - log(q.z)
                if gr < bestg
                    bestg = gr
                    best = candidate
                end
            end
        end

        best
    end

    _thermo(T, eta, x, m, sigma, eps, kij)
end

function _ares_at_rho(T, rho_particle, x, m, sigma, eps, kij)
    d = _diameter(T, sigma, eps)
    eta = PI / 6 * rho_particle *
          sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))

    _thermo(T, eta, x, m, sigma, eps, kij).ares
end

function _lnphi(T, q, x, m, sigma, eps, kij)
    n = length(x)
    partial = zeros(n)
    h = 1e-6

    for k in 1:n
        xp = copy(x)
        xp[k] += h

        if x[k] > h
            xm = copy(x)
            xm[k] -= h

            partial[k] = (
                _ares_at_rho(T, q.rho, xp, m, sigma, eps, kij) -
                _ares_at_rho(T, q.rho, xm, m, sigma, eps, kij)
            ) / (2h)
        else
            partial[k] = (
                _ares_at_rho(T, q.rho, xp, m, sigma, eps, kij) -
                q.ares
            ) / h
        end
    end

    common = q.ares + q.z - 1 - dot(x, partial) - log(q.z)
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

    xx, mm, ss, ee, kk = _validated(
        T, x, m, sigma_A, epsilon_K, kij;
        pressure=P,
        molar_mass=molar_mass_g_mol
    )

    q = _phase_q(T, P, xx, mm, ss, ee, kk, phase)
    q === nothing && return _failed_state(length(xx))

    rho_mol = q.rho * NA * 1e30
    masses = Float64.(collect(molar_mass_g_mol))
    mass_density = rho_mol * dot(xx, masses) / 1000

    h = min(max(1e-5, 1e-4 * T), 0.5 * T)
    ap = _ares_at_rho(T + h, q.rho, xx, mm, ss, ee, kk)
    am = _ares_at_rho(T - h, q.rho, xx, mm, ss, ee, kk)
    da_dT = (ap - am) / (2h)

    hres = R * T * (-T * da_dT + q.z - 1)
    sres = R * (-q.ares - T * da_dT + log(q.z))
    lnphi = _lnphi(T, q, xx, mm, ss, ee, kk)

    (
        rho_mol_m3=rho_mol,
        molar_density_mol_m3=rho_mol,
        mass_density_kg_m3=mass_density,
        Z=q.z,
        Ares_J_mol=R * T * q.ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=exp.(lnphi),
        lnphi=lnphi,
        converged=isfinite(rho_mol) && isfinite(q.z)
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho_mol = Float64(rho_mol_m3)

    xx, mm, ss, ee, kk = _validated(
        T, x, m, sigma_A, epsilon_K, kij;
        rho=rho_mol
    )

    eta = _eta_from_rho(T, rho_mol, xx, mm, ss, ee)
    q = _thermo(T, eta, xx, mm, ss, ee, kk)
    P = q.z * rho_mol * R * T

    (
        P_Pa=P,
        Z=q.z,
        Ares_J_mol=R * T * q.ares,
        converged=isfinite(P) && isfinite(q.z)
    )
end

function _bubble_at_pressure(T, P, x, m, sigma, eps, kij)
    roots = _roots(T, P, x, m, sigma, eps, kij)
    length(roots) >= 2 || return nothing

    ql = _thermo(T, last(roots), x, m, sigma, eps, kij)
    abs(last(roots) - first(roots)) > 1e-7 || return nothing
    lnl = _lnphi(T, ql, x, m, sigma, eps, kij)

    y = copy(x)

    for _ in 1:100
        vapor_roots = _roots(T, P, y, m, sigma, eps, kij)
        isempty(vapor_roots) && return nothing

        qv = _thermo(T, first(vapor_roots), y, m, sigma, eps, kij)
        lnv = _lnphi(T, qv, y, m, sigma, eps, kij)

        raw = [
            x[i] * exp(clamp(lnl[i] - lnv[i], -700, 700))
            for i in eachindex(x)
        ]

        ynew = raw ./ sum(raw)

        if maximum(abs.(ynew .- y)) < 1e-9
            y = ynew
            break
        end

        y = 0.5 .* y .+ 0.5 .* ynew
    end

    final_roots = _roots(T, P, y, m, sigma, eps, kij)
    isempty(final_roots) && return nothing

    qv = _thermo(T, first(final_roots), y, m, sigma, eps, kij)
    lnv = _lnphi(T, qv, y, m, sigma, eps, kij)

    residual = log(sum(
        x[i] * exp(clamp(lnl[i] - lnv[i], -700, 700))
        for i in eachindex(x)
    ))

    residual, y, ql, qv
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

    xx, mm, ss, ee, kk = _validated(
        T, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    pressures = [10.0^v for v in range(-1.0, 10.0, length=100)]
    values = Vector{Union{Nothing, Float64}}(undef, length(pressures))

    for i in eachindex(pressures)
        result = _bubble_at_pressure(
            T, pressures[i], xx, mm, ss, ee, kk
        )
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
    low_result = _bubble_at_pressure(
        T, exp(lo), xx, mm, ss, ee, kk
    )
    low_result === nothing && return _failed_bubble(xx)

    flo = low_result[1]

    for _ in 1:90
        mid = (lo + hi) / 2
        result = _bubble_at_pressure(
            T, exp(mid), xx, mm, ss, ee, kk
        )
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

    pressure = exp((lo + hi) / 2)
    result = _bubble_at_pressure(
        T, pressure, xx, mm, ss, ee, kk
    )
    result === nothing && return _failed_bubble(xx)

    _, y, ql, qv = result

    (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=ql.rho * NA * 1e30,
        rho_vapor_mol_m3=qv.rho * NA * 1e30,
        converged=true
    )
end

end