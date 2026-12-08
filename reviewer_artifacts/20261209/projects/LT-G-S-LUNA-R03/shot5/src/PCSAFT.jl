module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const FAC = pi / 6.0
const ETA_MAX = 0.74045

const ACOEF = [
  0.91056314451539  -0.30840169182720  -0.09061483509767
  0.63612814494991   0.18605311591713   0.45278428063920
  2.68613478913903  -2.50300472586548   0.59627007280101
 -26.5473624914884   21.4197936296668  -1.72418291311787
 97.7592087835073   -65.2558853303492  -4.13021125311661
 -159.591540865600   83.3186804808856   13.7766318697211
 91.2977740839123   -33.7469229297323  -8.67284703679646
]

const BCOEF = [
  0.72409469413165  -0.57554980753450   0.09768831158356
  2.23827918609380   0.69950955214436  -0.25575749820000
 -4.00258494846342   3.89256733905307  -9.15585615397321
 -21.0035768148465  -17.2154716477721   20.6420759743972
 26.8556413639980   192.672264465249   -38.8044300520628
 206.551338406619  -161.826461651765    93.6267740770146
 -355.602356122080  -165.207693460560   -29.6669055851473
]

function _validate(T, x, m, sigma, epsilon, mass, kij; pressure=nothing)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    n = length(x)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mass) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(epsilon)
    mw = Float64.(mass)
    kk = Float64.(kij)

    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mm) && all(isfinite, ss) &&
    all(isfinite, ee) && all(isfinite, mw) ||
        throw(ArgumentError("component parameters must be finite"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition must be nonnegative"))

    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have positive sum"))
    abs(sx - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must sum to one"))

    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v > 0.0, mw) ||
        throw(ArgumentError("molar mass must be positive"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if pressure !== nothing
        isfinite(pressure) && pressure > 0.0 ||
            throw(ArgumentError("pressure must be positive and finite"))
    end

    return xx ./ sx, mm, ss, ee, mw, kk
end

function _coefficients(mbar)
    u = 1.0 - 1.0 / mbar
    v = 1.0 - 2.0 / mbar
    a = zeros(7)
    b = zeros(7)

    for i in 1:7
        a[i] = ACOEF[i, 1] + u * ACOEF[i, 2] + u * v * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + u * BCOEF[i, 2] + u * v * BCOEF[i, 3]
    end

    return a, b
end

function _mixdata(T, x, m, sigma, epsilon, kij)
    n = length(x)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sij = zeros(n, n)
    uij = zeros(n, n)
    dab = zeros(n, n)

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (sigma[i] + sigma[j])
            uij[i, j] = (1.0 - kij[i, j]) *
                         sqrt(epsilon[i] * epsilon[j])
            dab[i, j] = d[i] * d[j] / (d[i] + d[j])
        end
    end

    mbar = sum(x .* m)
    z0t = FAC * sum(x .* m)
    z1t = FAC * sum(x .* m .* d)
    z2t = FAC * sum(x .* m .* d.^2)
    z3t = FAC * sum(x .* m .* d.^3)

    a, b = _coefficients(mbar)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            q = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
            order1 += q * uij[i, j] / T
            order2 += q * (uij[i, j] / T)^2
        end
    end

    return (
        d=d, sij=sij, uij=uij, dab=dab, mbar=mbar,
        z0t=z0t, z1t=z1t, z2t=z2t, z3t=z3t,
        a=a, b=b, order1=order1, order2=order2
    )
end

function _c1(eta, mbar)
    s = 1.0 - eta
    den = 1.0 +
          mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
          (1.0 - mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (s * (2.0 - eta))^2
    return 1.0 / den
end

function _ares_eta(eta, data, x, m)
    s = 1.0 - eta
    rho = eta / data.z3t
    z0 = rho * data.z0t
    z1 = rho * data.z1t
    z2 = rho * data.z2t

    fhs = data.mbar * (
        3.0 * z1 * z2 / s +
        z2^3 / (eta * s^2) +
        (z2^3 / eta^2 - z0) * log(s)
    ) / z0

    fhc = 0.0
    for i in eachindex(x)
        q = data.dab[i, i]
        gii = 1.0 / s +
              3.0 * q * z2 / s^2 +
              2.0 * (q * z2)^2 / s^3
        fhc += x[i] * (1.0 - m[i]) * log(gii)
    end

    I1 = 0.0
    I2 = 0.0
    for q in 0:6
        I1 += data.a[q + 1] * eta^q
        I2 += data.b[q + 1] * eta^q
    end

    fdsp = -2.0 * pi * rho * I1 * data.order1 -
           pi * rho * _c1(eta, data.mbar) *
           data.mbar * I2 * data.order2

    return fhs + fhc + fdsp
end

function _eos_eta(T, eta, x, m, sigma, epsilon, kij)
    data = _mixdata(T, x, m, sigma, epsilon, kij)
    s = 1.0 - eta
    rho = eta / data.z3t
    z0 = rho * data.z0t
    z1 = rho * data.z1t
    z2 = rho * data.z2t

    n = length(x)
    g = zeros(n, n)
    dg = zeros(n, n)
    dg2 = zeros(n, n)

    for i in 1:n
        for j in 1:n
            q = data.dab[i, j]

            g[i, j] = 1.0 / s +
                      3.0 * q * z2 / s^2 +
                      2.0 * (q * z2)^2 / s^3

            dg[i, j] = 1.0 / s^2 +
                       3.0 * q * z2 * (1.0 + eta) /
                       (eta * s^3) +
                       (q * z2 / s^2)^2 *
                       (4.0 + 2.0 * eta) / eta

            dg2[i, j] = 2.0 / s^3 +
                        6.0 * q * z2 / (eta * s^4) *
                        (2.0 + eta) +
                        (2.0 * q * z2 / eta)^2 *
                        (1.0 + 4.0 * eta + eta^2) / s^5
        end
    end

    zhs = data.mbar * (
        eta / s +
        3.0 * z1 * z2 / (z0 * s^2) +
        z2^3 / z0 * (3.0 - eta) / s^3
    )

    zhsd = data.mbar * (
        1.0 / s^2 +
        3.0 * z1 * z2 / (z0 * eta) *
        (1.0 + eta) / s^3 +
        6.0 * z2^3 / (z0 * eta * s^4)
    )

    zhc = 0.0
    zhcd = 0.0
    for i in 1:n
        q = x[i] * (1.0 - m[i])
        zhc += q * eta / g[i, i] * dg[i, i]
        zhcd += q * (
            -eta * (dg[i, i] / g[i, i])^2 +
            dg[i, i] / g[i, i] +
            eta / g[i, i] * dg2[i, i]
        )
    end

    I1 = 0.0
    I2 = 0.0
    eI1 = 0.0
    eI2 = 0.0
    eI1d = 0.0
    eI2d = 0.0

    for q in 0:6
        I1 += data.a[q + 1] * eta^q
        I2 += data.b[q + 1] * eta^q
        eI1 += data.a[q + 1] * (q + 1) * eta^q
        eI2 += data.b[q + 1] * (q + 1) * eta^q
        if q > 0
            eI1d += data.a[q + 1] * (q + 1) * q * eta^(q - 1)
            eI2d += data.b[q + 1] * (q + 1) * q * eta^(q - 1)
        end
    end

    c1 = _c1(eta, data.mbar)
    c2 = -c1^2 * (
        data.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - data.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (s * (2.0 - eta))^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        data.mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / s^6 +
        (1.0 - data.mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) /
        (s * (2.0 - eta))^4
    )

    zdsp = -2.0 * pi * rho * eI1 * data.order1 -
           pi * rho * data.order2 * data.mbar *
           (c2 * I2 * eta + c1 * eI2)

    zdspd = zdsp / eta -
            2.0 * pi * rho * eI1d * data.order1 -
            pi * rho * data.order2 * data.mbar *
            (c3 * I2 * eta + 2.0 * c2 * eI2 + c1 * eI2d)

    Z = 1.0 + zhs + zhc + zdsp
    dZdeta = zhsd + zhcd + zdspd

    P = Z * rho * KB * T * 1.0e30
    dP = KB * T * 1.0e30 / data.z3t *
         (Z + eta * dZdeta)

    return (
        P=P,
        dP=dP,
        Z=Z,
        ares=_ares_eta(eta, data, x, m),
        data=data
    )
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = Float64[]
    for i in 0:360
        push!(grid, 10.0^(-10.0 + i *
              (log10(ETA_MAX) + 10.0) / 360.0))
    end
    for i in 1:360
        push!(grid, ETA_MAX * i / 360.0)
    end
    sort!(grid)

    roots = Float64[]
    lo = grid[1]
    flo = _eos_eta(T, lo, x, m, sigma, epsilon, kij).P - P

    for hi in grid[2:end]
        fhi = _eos_eta(T, hi, x, m, sigma, epsilon, kij).P - P

        if isfinite(flo) && isfinite(fhi) &&
           (flo == 0.0 || fhi == 0.0 || signbit(flo) != signbit(fhi))

            a = lo
            b = hi
            fa = flo
            fb = fhi

            if fa == 0.0
                push!(roots, a)
            elseif fb == 0.0
                push!(roots, b)
            else
                for _ in 1:100
                    c = 0.5 * (a + b)
                    fc = _eos_eta(T, c, x, m, sigma, epsilon, kij).P - P

                    if abs(fc) <= 1.0e-11 * max(P, 1.0)
                        a = c
                        b = c
                        break
                    elseif signbit(fa) != signbit(fc)
                        b = c
                        fb = fc
                    else
                        a = c
                        fa = fc
                    end
                end
                push!(roots, 0.5 * (a + b))
            end
        end

        lo = hi
        flo = fhi
    end

    unique_roots = Float64[]
    for root in sort(roots)
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-6
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _ares_rho(T, rho_A3, x, m, sigma, epsilon, kij)
    data = _mixdata(T, x, m, sigma, epsilon, kij)
    eta = rho_A3 * data.z3t

    if !(eta > 0.0 && eta < ETA_MAX)
        return NaN
    end

    return _ares_eta(eta, data, x, m)
end

function _nan_state(n, phase)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false,
        eta=NaN,
        phase=phase
    )
end

function _state_at_eta(T, eta, x, m, sigma, epsilon, mass, kij, phase)
    e = _eos_eta(T, eta, x, m, sigma, epsilon, kij)

    isfinite(e.Z) && e.Z > 0.0 ||
        return _nan_state(length(x), phase)

    rho_A3 = eta / e.data.z3t
    rho = rho_A3 * 1.0e30 / NA
    mass_density = rho * dot(x, mass) / 1000.0
    a = e.ares

    ht = min(max(1.0e-3, 1.0e-4 * T), 0.25 * T)
    ap = _ares_rho(T + ht, rho_A3, x, m, sigma, epsilon, kij)
    am = _ares_rho(T - ht, rho_A3, x, m, sigma, epsilon, kij)
    da_dT = (ap - am) / (2.0 * ht)

    Hres = R * T * (-T * da_dT + e.Z - 1.0)
    Sres = R * (-T * da_dT - a + log(e.Z))

    n = length(x)
    deriv = zeros(n)
    h = 2.0e-6

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h

        if xm[k] > 0.0
            deriv[k] = (
                _ares_rho(T, rho_A3, xp, m, sigma, epsilon, kij) -
                _ares_rho(T, rho_A3, xm, m, sigma, epsilon, kij)
            ) / (2.0 * h)
        else
            deriv[k] = (
                _ares_rho(T, rho_A3, xp, m, sigma, epsilon, kij) - a
            ) / h
        end
    end

    lnphi = zeros(n)
    for k in 1:n
        mu = a + e.Z - 1.0 + deriv[k] - dot(x, deriv)
        lnphi[k] = mu - log(e.Z)
    end

    good = isfinite(rho) && rho > 0.0 &&
           isfinite(mass_density) &&
           isfinite(a) &&
           isfinite(Hres) &&
           isfinite(Sres) &&
           all(isfinite, lnphi)

    good || return _nan_state(n, phase)

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=e.Z,
        Ares_J_mol=R * T * a,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=exp.(lnphi),
        lnphi=lnphi,
        converged=true,
        eta=eta,
        phase=phase
    )
end

function _state_result(T, P, x, m, sigma, epsilon, mass, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return _nan_state(length(x), phase)

    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        selected = first(roots)
        lowest = Inf

        for root in roots
            e = _eos_eta(T, root, x, m, sigma, epsilon, kij)
            if isfinite(e.Z) && e.Z > 0.0
                g = e.ares + e.Z - 1.0 - log(e.Z)
                if g < lowest
                    lowest = g
                    selected = root
                end
            end
        end

        selected
    end

    return _state_at_eta(
        T, eta, x, m, sigma, epsilon, mass, kij, phase
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase="stable"
)
    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    T = Float64(T_K)
    P = Float64(P_Pa)

    xx, mm, ss, ee, mw, kk = _validate(
        T, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij;
        pressure=P
    )

    return _state_result(T, P, xx, mm, ss, ee, mw, kk, ph)
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("density must be positive and finite"))

    xx, mm, ss, ee, _, kk = _validate(
        T, x, m, sigma_A, epsilon_K,
        ones(Float64, length(x)), kij
    )

    data = _mixdata(T, xx, mm, ss, ee, kk)
    rho_A3 = rho * NA * 1.0e-30
    eta = rho_A3 * data.z3t

    if !(eta > 0.0 && eta < ETA_MAX)
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    e = _eos_eta(T, eta, xx, mm, ss, ee, kk)
    good = isfinite(e.P) && e.P > 0.0 &&
           isfinite(e.Z) && e.Z > 0.0 &&
           isfinite(e.ares)

    return (
        P_Pa=good ? e.P : NaN,
        Z=good ? e.Z : NaN,
        Ares_J_mol=good ? R * T * e.ares : NaN,
        converged=good
    )
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, mass, kij)
    lroots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    length(lroots) >= 2 || return nothing

    liquid = _state_at_eta(
        T, last(lroots), x, m, sigma, epsilon, mass, kij, "liquid"
    )
    liquid.converged || return nothing

    y = copy(x)
    vapor = nothing
    K = nothing

    for _ in 1:100
        vroots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vroots) && return nothing

        vapor_new = _state_at_eta(
            T, first(vroots), y, m, sigma, epsilon, mass, kij, "vapor"
        )
        vapor_new.converged || return nothing

        Knew = exp.(clamp.(
            liquid.lnphi .- vapor_new.lnphi,
            -700.0, 700.0
        ))

        yn = x .* Knew
        sy = sum(yn)
        sy > 0.0 && isfinite(sy) || return nothing
        yn ./= sy

        vapor = vapor_new
        K = Knew

        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    vapor === nothing && return nothing
    K === nothing && return nothing

    return (
        value=dot(x, K) - 1.0,
        liquid=liquid,
        vapor=vapor,
        y=y
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    length(x_liquid) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))

    T = Float64(T_K)
    xx, mm, ss, ee, mw, kk = _validate(
        T, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

    all(v -> v > 0.0, xx) ||
        throw(ArgumentError("bubble composition must be interior"))

    pressures = exp.(range(
        log(1.0e-2), log(1.0e10), length=180
    ))

    previous = nothing
    bracket = nothing

    for P in pressures
        result = _bubble_at_pressure(
            T, P, xx, mm, ss, ee, mw, kk
        )

        if result !== nothing && isfinite(result.value)
            if previous !== nothing &&
               signbit(previous.value) != signbit(result.value)
                bracket = (previous.P, P)
                break
            end
            previous = (P=P, value=result.value)
        end
    end

    bracket === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    lo, hi = bracket

    for _ in 1:80
        mid = sqrt(lo * hi)
        left = _bubble_at_pressure(
            T, lo, xx, mm, ss, ee, mw, kk
        )
        middle = _bubble_at_pressure(
            T, mid, xx, mm, ss, ee, mw, kk
        )

        if left === nothing || middle === nothing
            break
        elseif signbit(left.value) != signbit(middle.value)
            hi = mid
        else
            lo = mid
        end
    end

    P = sqrt(lo * hi)
    result = _bubble_at_pressure(
        T, P, xx, mm, ss, ee, mw, kk
    )

    result === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    y = result.y ./ sum(result.y)

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=result.liquid.rho_mol_m3,
        rho_vapor_mol_m3=result.vapor.rho_mol_m3,
        converged=true
    )
end

end