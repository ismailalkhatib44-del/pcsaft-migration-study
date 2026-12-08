module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ANGSTROM3_M3 = 1.0e-30
const PI6 = π / 6.0

const ACOEF = [
    0.91056314451539  -0.30840169182720  -0.09061483509767
    0.63612814494991   0.18605311591713   0.45278428063920
    2.68613478913903  -2.50300472586548   0.59627007280101
  -26.5473624914884   21.4197936296668   -1.72418291311787
   97.7592087835073  -65.2558853303492   -4.13021125311661
 -159.591540865600   83.3186804808856   13.7766318697211
   91.2977740839123  -33.7469229307323   -8.67284703679646
]

const BCOEF = [
    0.72409469413165  -0.57554980753450   0.09768831158356
    2.23827918613800   0.69950955214436  -0.25575749819814
   -4.00258494846342   3.89256733815307  -9.15585615297321
  -21.0035768148465  -17.2154716477721   20.6420759739964
   26.8556413635565  192.672264465249   -38.8044300520629
  206.551338406619  -161.826461651309    93.626774346461
 -355.602356121080  -165.207693455254   -29.6669055851473
]

function _vectors(x, m, sigma, eps, mm)
    xx = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(eps))
    mw = Float64.(collect(mm))
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, xx) && all(isfinite, mv) && all(isfinite, sv) &&
        all(isfinite, ev) && all(isfinite, mw) ||
        throw(ArgumentError("all component inputs must be finite"))
    all(xx .>= 0.0) || throw(ArgumentError("compositions must be nonnegative"))
    abs(sum(xx) - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must be normalized to sum to one"))
    all(mv .> 0.0) || throw(ArgumentError("m must be positive"))
    all(sv .> 0.0) || throw(ArgumentError("sigma_A must be positive"))
    all(ev .> 0.0) || throw(ArgumentError("epsilon_K must be positive"))
    all(mw .> 0.0) || throw(ArgumentError("molar masses must be positive"))
    xx, mv, sv, ev, mw
end

function _kij_matrix(kij, n)
    ndims(kij) == 2 || throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    k = Float64.(kij)
    all(isfinite, k) || throw(ArgumentError("kij must be finite"))
    for i in 1:n, j in 1:n
        abs(k[i, j] - k[j, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must be symmetric"))
    end
    for i in 1:n
        abs(k[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end
    k
end

function _diameters(T, sigma, eps)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
end

function _mixcoeff(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    u = 1.0 - 1.0 / mbar
    v = 1.0 - 2.0 / mbar
    for i in 1:7
        a[i] = ACOEF[i, 1] + u * ACOEF[i, 2] + u * v * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + u * BCOEF[i, 2] + u * v * BCOEF[i, 3]
    end
    a, b
end

function _core(T, rho, x, m, sigma, eps, kij)
    rho > 0.0 || throw(ArgumentError("density must be positive"))
    d = _diameters(T, sigma, eps)
    q = rho * NA * ANGSTROM3_M3
    zeta = zeros(4)
    for n in 0:3
        zeta[n + 1] = PI6 * q * sum(x .* m .* (d .^ n))
    end
    eta = zeta[4]
    eta < 0.999999 ||
        throw(ArgumentError("density is beyond the numerical range of PC-SAFT"))
    mbar = sum(x .* m)
    z0, z1, z2, z3 = zeta

    zms = 1.0 - eta
    fhs = mbar * (
        3.0 * z1 * z2 / zms +
        z2^3 / (eta * zms^2) +
        (z2^3 / eta^2 - z0) * log(zms)
    ) / z0

    gij = zeros(length(x), length(x))
    dg = zeros(length(x), length(x))
    for i in eachindex(x), j in eachindex(x)
        dij = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] = 1.0 / zms +
            dij * 3.0 * z2 / zms^2 +
            dij^2 * 2.0 * z2^2 / zms^3
        dg[i, j] = 1.0 / zms^2 +
            3.0 * dij * z2 * (1.0 + eta) / (eta * zms^3) +
            (dij * z2 / zms^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    fhc = sum(x[i] * (1.0 - m[i]) * log(gij[i, i]) for i in eachindex(x))

    acoef, bcoef = _mixcoeff(mbar)
    I1 = sum(acoef[i] * eta^(i - 1) for i in 1:7)
    I2 = sum(bcoef[i] * eta^(i - 1) for i in 1:7)
    d_eta_eta_I1 = sum(acoef[i] * i * eta^(i - 1) for i in 1:7)
    d_eta_eta_I2 = sum(bcoef[i] * i * eta^(i - 1) for i in 1:7)

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
        (1.0 - mbar) * (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) / (zms * (2.0 - eta))^2
    )
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
            48.0 * eta + 40.0) / (zms * (2.0 - eta))^3
    )

    order1 = 0.0
    order2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j])
        term = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 += term * eij / T
        order2 += term * (eij / T)^2
    end

    fdsp = -2.0 * π * q * order1 * I1 -
        π * q * mbar * c1 * order2 * I2

    zhs = mbar * (
        eta / zms +
        3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 / z0 * (3.0 - eta) / zms^3
    )
    zhc = 0.0
    for i in 1:n
        zhc += x[i] * (1.0 - m[i]) * eta / gij[i, i] * dg[i, i]
    end
    zdsp = -2.0 * π * q * order1 * d_eta_eta_I1 -
        π * q * mbar * order2 * (c2 * I2 * eta + c1 * d_eta_eta_I2)

    ares = fhs + fhc + fdsp
    Z = 1.0 + zhs + zhc + zdsp

    (
        ares = ares,
        Z = Z,
        zeta = zeta,
        eta = eta,
        mbar = mbar,
        d = d,
        gij = gij,
        q = q,
        acoef = acoef,
        bcoef = bcoef,
        order1 = order1,
        order2 = order2
    )
end

function _pressure_from_eta(T, eta, x, m, sigma, eps, kij)
    d = _diameters(T, sigma, eps)
    z3t = PI6 * sum(x .* m .* d.^3)
    rho = eta / (z3t * NA * ANGSTROM3_M3)
    c = _core(T, rho, x, m, sigma, eps, kij)
    c.Z * c.q * KB * T / ANGSTROM3_M3, rho
end

function _density_roots(T, P, x, m, sigma, eps, kij)
    grid = collect(10.0 .^ range(-12.0, -3.0, length = 120))
    append!(grid, collect(range(0.001, 0.7400, length = 300)))
    vals = Vector{Float64}(undef, length(grid))
    good = trues(length(grid))

    for i in eachindex(grid)
        try
            vals[i] = first(_pressure_from_eta(T, grid[i], x, m, sigma, eps, kij)) - P
            good[i] = isfinite(vals[i])
        catch
            vals[i] = NaN
            good[i] = false
        end
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        good[i] && good[i + 1] || continue
        vals[i] == 0.0 && push!(roots, grid[i])
        vals[i] * vals[i + 1] < 0.0 || continue
        lo, hi = grid[i], grid[i + 1]
        flo, fhi = vals[i], vals[i + 1]
        for _ in 1:75
            mid = 0.5 * (lo + hi)
            fm = try
                first(_pressure_from_eta(T, mid, x, m, sigma, eps, kij)) - P
            catch
                NaN
            end
            isfinite(fm) || break
            if abs(fm) < max(1.0e-5, 1.0e-11 * P)
                lo = mid
                hi = mid
                break
            elseif flo * fm <= 0.0
                hi = mid
                fhi = fm
            else
                lo = mid
                flo = fm
            end
        end
        push!(roots, 0.5 * (lo + hi))
    end

    sort!(roots)
    unique!(r -> abs(r - roots[findfirst(==(r), roots)]) < 1.0e-7, roots)
    roots
end

function _select_eta(roots, phase, T, P, x, m, sigma, eps, kij)
    isempty(roots) && return nothing
    ph = lowercase(String(phase))
    if ph == "vapor"
        return first(roots)
    elseif ph == "liquid"
        return last(roots)
    elseif ph == "stable"
        best = first(roots)
        bestg = Inf
        for eta in roots
            _, rho = _pressure_from_eta(T, eta, x, m, sigma, eps, kij)
            c = _core(T, rho, x, m, sigma, eps, kij)
            g = c.ares + c.Z - 1.0 - log(c.Z)
            if g < bestg
                bestg = g
                best = eta
            end
        end
        return best
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
end

function _lnphi(T, rho, x, m, sigma, eps, kij, c)
    n = length(x)
    deriv = zeros(n)
    for k in 1:n
        h = 1.0e-5 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        if x[k] > h
            xp[k] += h
            xm[k] -= h
            deriv[k] = (
                _core(T, rho, xp, m, sigma, eps, kij).ares -
                _core(T, rho, xm, m, sigma, eps, kij).ares
            ) / (2.0 * h)
        else
            xp[k] += h
            deriv[k] = (
                _core(T, rho, xp, m, sigma, eps, kij).ares - c.ares
            ) / h
        end
    end
    common = c.ares + c.Z - 1.0 - sum(x .* deriv)
    common .+ deriv .- log(c.Z)
end

function _temperature_derivative(T, rho, x, m, sigma, eps, kij)
    h = max(1.0e-4, 1.0e-4 * T)
    (_core(T - 2h, rho, x, m, sigma, eps, kij).ares -
     8.0 * _core(T - h, rho, x, m, sigma, eps, kij).ares +
     8.0 * _core(T + h, rho, x, m, sigma, eps, kij).ares -
     _core(T + 2h, rho, x, m, sigma, eps, kij).ares) / (12.0 * h)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    P > 0.0 || throw(ArgumentError("pressure must be positive"))
    xx, mm, ss, ee, mw = _vectors(x, m, sigma_A, epsilon_K, molar_mass_g_mol)
    kk = _kij_matrix(kij, length(xx))

    roots = _density_roots(T, P, xx, mm, ss, ee, kk)
    eta = _select_eta(roots, phase, T, P, xx, mm, ss, ee, kk)
    if eta === nothing
        n = length(xx)
        return (
            rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, Z = NaN,
            Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
            lnphi = fill(NaN, n), phi = fill(NaN, n),
            converged = false, phase = lowercase(String(phase))
        )
    end

    _, rho = _pressure_from_eta(T, eta, xx, mm, ss, ee, kk)
    c = _core(T, rho, xx, mm, ss, ee, kk)
    lp = _lnphi(T, rho, xx, mm, ss, ee, kk, c)
    dadt = _temperature_derivative(T, rho, xx, mm, ss, ee, kk)
    Hres = R * T * (-T * dadt + c.Z - 1.0)
    Sres = R * (-T * dadt - c.ares + log(c.Z))
    mwmix = sum(xx .* mw) / 1000.0

    (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * mwmix,
        Z = c.Z,
        Ares_J_mol = R * T * c.ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lp,
        phi = exp.(lp),
        converged = isfinite(rho) && isfinite(c.Z) && c.Z > 0.0,
        phase = lowercase(String(phase))
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("density must be positive"))
    xx, mm, ss, ee, _ = _vectors(x, m, sigma_A, epsilon_K,
                                  ones(length(collect(x))))
    kk = _kij_matrix(kij, length(xx))
    c = _core(T, rho, xx, mm, ss, ee, kk)
    P = c.Z * c.q * KB * T / ANGSTROM3_M3
    (
        P_Pa = P,
        Z = c.Z,
        Ares_J_mol = R * T * c.ares,
        converged = isfinite(P) && isfinite(c.Z) && c.Z > 0.0
    )
end

function _phase_values(T, P, x, m, sigma, eps, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, eps, kij)
    eta = _select_eta(roots, phase, T, P, x, m, sigma, eps, kij)
    eta === nothing && return nothing
    _, rho = _pressure_from_eta(T, eta, x, m, sigma, eps, kij)
    c = _core(T, rho, x, m, sigma, eps, kij)
    (rho = rho, core = c, lnphi = _lnphi(T, rho, x, m, sigma, eps, kij, c))
end

function _bubble_at(T, P, xl, m, sigma, eps, kij, seed)
    liquid = _phase_values(T, P, xl, m, sigma, eps, kij, "liquid")
    liquid === nothing && return nothing
    y = copy(seed)

    for _ in 1:25
        vapor = _phase_values(T, P, y, m, sigma, eps, kij, "vapor")
        vapor === nothing && return nothing
        lnK = liquid.lnphi .- vapor.lnphi
        raw = xl .* exp.(clamp.(lnK, -100.0, 100.0))
        yn = raw ./ sum(raw)
        yn = 0.5 .* y .+ 0.5 .* yn
        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            break
        end
        y = yn
    end

    vapor = _phase_values(T, P, y, m, sigma, eps, kij, "vapor")
    vapor === nothing && return nothing
    lnK = liquid.lnphi .- vapor.lnphi
    logS = log(sum(xl .* exp.(clamp.(lnK, -100.0, 100.0))))
    (g = logS, y = y, liquid = liquid, vapor = vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    xx, mm, ss, ee, _ = _vectors(x_liquid, m, sigma_A, epsilon_K,
                                  molar_mass_g_mol)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))
    0.0 < xx[1] < 1.0 || throw(ArgumentError("liquid composition must be strictly binary"))
    kk = _kij_matrix(kij, 2)

    pressures = exp.(range(log(1.0), log(1.0e9), length = 56))
    seed = copy(xx)
    previous = nothing
    bracket = nothing

    for P in pressures
        current = _bubble_at(T, P, xx, mm, ss, ee, kk, seed)
        current === nothing && continue
        seed = current.y
        if previous !== nothing && previous.g * current.g <= 0.0
            bracket = (previous, current)
            break
        end
        previous = (P = P, g = current.g, result = current)
    end

    if bracket === nothing
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    lo = bracket[1].P
    hi = bracket[2].P
    flo = bracket[1].g
    best = bracket[2].result

    for _ in 1:50
        mid = sqrt(lo * hi)
        trial = _bubble_at(T, mid, xx, mm, ss, ee, kk, best.y)
        trial === nothing && break
        best = trial
        if abs(trial.g) < 1.0e-8
            lo = mid
            hi = mid
            break
        elseif flo * trial.g <= 0.0
            hi = mid
        else
            lo = mid
            flo = trial.g
        end
    end

    P = sqrt(lo * hi)
    final = _bubble_at(T, P, xx, mm, ss, ee, kk, best.y)
    final === nothing && (final = best)

    (
        P_Pa = P,
        y_vapor = final.y ./ sum(final.y),
        rho_liquid_mol_m3 = final.liquid.rho,
        rho_vapor_mol_m3 = final.vapor.rho,
        converged = isfinite(P) && abs(final.g) < 1.0e-5
    )
end

end