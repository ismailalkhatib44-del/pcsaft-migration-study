module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI = π
const ETA_MAX = 0.74045

const ACOEF = [
    0.91056314451539 -0.30840169182720 -0.09061483509767
    0.63612814494991  0.18605311591713  0.45278428063920
    2.68613478913903 -2.50300472586548  0.59627007280101
  -26.5473624914884  21.4197936296668 -1.72418291311787
   97.7592087835073 -65.2558853303492 -4.13021125311661
 -159.591540865600  83.3186804808856 13.7766318697211
   91.2977740839123 -33.7469229297323 -8.67284703679646
]

const BCOEF = [
    0.72409469413165 -0.57554980753450  0.09768831158356
    2.23827918609380  0.69950955214436 -0.25575749816100
   -4.00258494846342  3.89256733908070 -9.15585615297321
  -21.0035768148465 -17.2154716477721 20.6420759743724
   26.8556413635561 192.672264465542 -38.8044300523650
  206.551338406025 -161.826461652982 93.6267740770146
 -355.602356121079 -165.207693460115 -29.6669055851473
]

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mw::Vector{Float64}
    kij::Matrix{Float64}
end

function _prepare(x0, m0, sigma0, epsilon0, mw0, kij0)
    x = collect(Float64.(x0))
    m = collect(Float64.(m0))
    sigma = collect(Float64.(sigma0))
    epsilon = collect(Float64.(epsilon0))
    mw = collect(Float64.(mw0))
    n = length(x)

    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    ndims(kij0) == 2 && size(kij0) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kij = Array{Float64}(Float64.(kij0))

    all(isfinite, x) && all(isfinite, m) && all(isfinite, sigma) &&
        all(isfinite, epsilon) && all(isfinite, mw) ||
        throw(ArgumentError("all inputs must be finite"))
    all(>(0.0), m) || throw(ArgumentError("m must be positive"))
    all(>(0.0), sigma) || throw(ArgumentError("sigma_A must be positive"))
    all(>(0.0), epsilon) || throw(ArgumentError("epsilon_K must be positive"))
    all(>(0.0), mw) || throw(ArgumentError("molar mass must be positive"))
    all(>(0.0), x) || throw(ArgumentError("composition entries must be positive"))
    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    x ./= sx

    for i in 1:n
        abs(kij[i, i]) < 1e-10 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in i+1:n
            abs(kij[i, j] - kij[j, i]) < 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return x, Model(m, sigma, epsilon, mw, kij)
end

function _pair_data(T, model)
    n = length(model.m)
    d = similar(model.sigma)
    for i in 1:n
        d[i] = model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
    end
    dij = zeros(n, n)
    sij = zeros(n, n)
    uij = zeros(n, n)
    for i in 1:n, j in 1:n
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        sij[i, j] = 0.5 * (model.sigma[i] + model.sigma[j])
        uij[i, j] = (1.0 - model.kij[i, j]) *
                    sqrt(model.epsilon[i] * model.epsilon[j])
    end
    return d, dij, sij, uij
end

function _coefficients(mbar)
    a = zeros(7)
    b = zeros(7)
    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar
    for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] + q1 * q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] + q1 * q2 * BCOEF[i, 3]
    end
    return a, b
end

function _mixture_orders(x, model, sij, uij, T)
    n = length(x)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        q = x[i] * x[j] * model.m[i] * model.m[j] * sij[i, j]^3
        e = uij[i, j] / T
        order1 += q * e
        order2 += q * e^2
    end
    return order1, order2
end

function _c_terms(eta, mbar)
    zms = 1.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / zms^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (zms * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)

    q = mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    c2 = -c1^2 * q

    q3 = mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
         (1.0 - mbar) *
         (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 - 480.0 * eta + 264.0) /
         (zms * (2.0 - eta))^4
    c3 = 2.0 * c2^2 / c1 - c1^2 * q3
    return c1, c2, c3
end

function _calc(T, rho_particle, x, model; need_pressure=true)
    d, dij, sij, uij = _pair_data(T, model)
    n = length(x)

    moments = zeros(4)
    for i in 1:n
        for k in 0:3
            moments[k + 1] += x[i] * model.m[i] * d[i]^k
        end
    end
    moments .*= PI / 6.0
    z0 = rho_particle * moments[1]
    z1 = rho_particle * moments[2]
    z2 = rho_particle * moments[3]
    eta = rho_particle * moments[4]
    eta > 0.0 && eta < 1.0 ||
        return (valid=false, eta=eta, ares=NaN, Z=NaN, P=NaN,
                z3t=moments[4], d=d, dij=dij, sij=sij, uij=uij)

    zms = 1.0 - eta
    mbar = sum(x .* model.m)
    a, b = _coefficients(mbar)

    fhs = (3.0 * z1 * z2 / zms +
           z2^3 / (eta * zms^2) +
           (z2^3 / eta^2 - z0) * log(zms)) / moments[1]

    gij = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)
    for i in 1:n, j in 1:n
        gij[i, j] = 1.0 / zms +
                    3.0 * dij[i, j] * z2 / zms^2 +
                    2.0 * (dij[i, j] * z2)^2 / zms^3
        dg[i, j] = 1.0 / zms^2 +
                   3.0 * dij[i, j] * z2 * (1.0 + eta) / (eta * zms^3) +
                   (dij[i, j] * z2 / zms^2)^2 * (4.0 + 2.0 * eta) / eta
        d2g[i, j] = 2.0 / zms^3 +
                    6.0 * dij[i, j] * z2 * (2.0 + eta) / (eta * zms^4) +
                    (2.0 * dij[i, j] * z2 / eta)^2 *
                    (1.0 + 4.0 * eta + eta^2) / zms^5
    end

    fhc = 0.0
    for i in 1:n
        fhc += x[i] * (1.0 - model.m[i]) * log(gij[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    eI1 = 0.0
    eI2 = 0.0
    e2I1 = 0.0
    e2I2 = 0.0
    for k in 0:6
        I1 += a[k + 1] * eta^k
        I2 += b[k + 1] * eta^k
        eI1 += a[k + 1] * (k + 1) * eta^k
        eI2 += b[k + 1] * (k + 1) * eta^k
        if k > 0
            e2I1 += a[k + 1] * (k + 1) * k * eta^(k - 1)
            e2I2 += b[k + 1] * (k + 1) * k * eta^(k - 1)
        end
    end

    order1, order2 = _mixture_orders(x, model, sij, uij, T)
    c1, c2, c3 = _c_terms(eta, mbar)
    fdsp = -2.0 * PI * rho_particle * I1 * order1 -
           PI * rho_particle * c1 * mbar * I2 * order2
    ares = fhs + fhc + fdsp

    zhs = mbar * (eta / zms +
          3.0 * z1 * z2 / (z0 * zms^2) +
          z2^3 / z0 * (3.0 - eta) / zms^3)
    zhsd = mbar * (1.0 / zms^2 +
           3.0 * z1 * z2 / (z0 * eta) * (1.0 + eta) / zms^3 +
           6.0 * z2^3 / (z0 * eta * zms^4))

    zhc = 0.0
    zhcd = 0.0
    for i in 1:n
        q = x[i] * (1.0 - model.m[i])
        zhc += q * eta / gij[i, i] * dg[i, i]
        zhcd += q * (-eta * (dg[i, i] / gij[i, i])^2 +
                      dg[i, i] / gij[i, i] +
                      eta / gij[i, i] * d2g[i, i])
    end

    zdsp = -2.0 * PI * rho_particle * eI1 * order1 -
           PI * rho_particle * order2 * mbar * (c2 * I2 * eta + c1 * eI2)
    zdspd = zdsp / eta -
            2.0 * PI * rho_particle * e2I1 * order1 -
            PI * rho_particle * order2 * mbar *
            (c3 * I2 * eta + 2.0 * c2 * eI2 + c1 * e2I2)

    Z = 1.0 + zhs + zhc + zdsp
    P = Z * rho_particle * KB * T * 1.0e30
    dPdeta = ((zhsd + zhcd + zdspd) * rho_particle +
              Z * rho_particle / eta) * KB * T * 1.0e30

    return (valid=true, eta=eta, ares=ares, Z=Z, P=P, dPdeta=dPdeta,
            z3t=moments[4], d=d, dij=dij, sij=sij, uij=uij, gij=gij)
end

function _ares_rho(T, rho_particle, x, model)
    return _calc(T, rho_particle, x, model; need_pressure=false).ares
end

function _lnphi(T, rho_particle, x, model, base)
    n = length(x)
    deriv = zeros(n)
    for k in 1:n
        h = min(1.0e-5, 0.25 * x[k])
        h = max(h, 1.0e-8)
        xp = copy(x)
        xm = copy(x)
        if x[k] > h
            xp[k] += h
            xm[k] -= h
            deriv[k] = (_ares_rho(T, rho_particle, xp, model) -
                        _ares_rho(T, rho_particle, xm, model)) / (2.0 * h)
        else
            xp[k] += h
            deriv[k] = (_ares_rho(T, rho_particle, xp, model) - base.ares) / h
        end
    end
    common = base.ares + base.Z - 1.0 - dot(x, deriv)
    return [common + deriv[i] - log(base.Z) for i in 1:n]
end

function _density_roots(T, P, x, model)
    z3t = _calc(T, 1.0, x, model).z3t
    grid = Float64[]
    append!(grid, 10.0 .^ range(-11.0, -2.0; length=180))
    append!(grid, collect(range(0.010, ETA_MAX; length=420)))

    roots = Float64[]
    prevη = grid[1]
    prevf = _calc(T, prevη / z3t, x, model).P - P
    for η in grid[2:end]
        f = _calc(T, η / z3t, x, model).P - P
        if isfinite(prevf) && isfinite(f)
            if f == 0.0
                push!(roots, η)
            elseif signbit(prevf) != signbit(f)
                lo, hi = prevη, η
                flo = prevf
                for _ in 1:90
                    mid = 0.5 * (lo + hi)
                    fm = _calc(T, mid / z3t, x, model).P - P
                    if abs(fm) < max(1.0e-5, 1.0e-11 * P)
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(flo) != signbit(fm)
                        hi = mid
                    else
                        lo = mid
                        flo = fm
                    end
                end
                push!(roots, 0.5 * (lo + hi))
            end
        end
        prevη, prevf = η, f
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-6 ||
            continue
        push!(unique_roots, r)
    end
    return unique_roots, z3t
end

function _density_solution(T, P, x, model, phase)
    roots, z3t = _density_roots(T, P, x, model)
    converged = !isempty(roots)

    if isempty(roots)
        seed = lowercase(String(phase)) == "vapor" ? 1.0e-5 : 0.50
        η = seed
        for _ in 1:120
            c = _calc(T, η / z3t, x, model)
            f = c.P - P
            abs(f) / max(P, 1.0) < 1.0e-9 && (converged = true; break)
            h = min(1.0e-4, 0.02 * η)
            cp = _calc(T, (η + h) / z3t, x, model)
            cm = _calc(T, (η - h) / z3t, x, model)
            slope = (cp.P - cm.P) / (2.0 * h)
            isfinite(slope) && abs(slope) > 1.0e-12 || break
            η = clamp(η - f / slope, 1.0e-10, ETA_MAX)
        end
        roots = [η]
    end

    ph = lowercase(String(phase))
    η = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    elseif ph == "stable"
        best = roots[1]
        bestg = Inf
        for r in roots
            c = _calc(T, r / z3t, x, model)
            g = c.ares + c.Z - 1.0 - log(c.Z)
            if isfinite(g) && g < bestg
                best, bestg = r, g
            end
        end
        best
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end

    rho_particle = η / z3t
    c = _calc(T, rho_particle, x, model)
    relerr = abs(c.P - P) / max(P, 1.0)
    converged &= relerr < 2.0e-7
    return c, rho_particle, converged
end

function _state_internal(T, P, x, model, phase)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    base, rho_particle, conv = _density_solution(T, P, x, model, phase)
    rho = rho_particle * 1.0e30 / NA
    lnphi = _lnphi(T, rho_particle, x, model, base)

    ht = max(1.0e-3, 2.0e-5 * T)
    ap = _ares_rho(T + ht, rho_particle, x, model)
    am = _ares_rho(T - ht, rho_particle, x, model)
    da_dT = (ap - am) / (2.0 * ht)

    hres = R * T * (-T * da_dT + base.Z - 1.0)
    sres = R * (-T * da_dT - base.ares + log(base.Z))
    mass_density = rho * sum(x .* model.mw) / 1000.0

    return (rho_mol_m3=rho, mass_density_kg_m3=mass_density,
            Z=base.Z, Ares_J_mol=R * T * base.ares,
            Hres_J_mol=hres, Sres_J_mol_K=sres, lnphi=lnphi,
            phi=exp.(lnphi), converged=conv, eta=base.eta,
            phase=String(phase))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    xx, model = _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    return _state_internal(T, P, xx, model, phase)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))
    xx, model = _prepare(x, m, sigma_A, epsilon_K,
                         ones(length(collect(m))), kij)

    z3t = _calc(T, 1.0, xx, model).z3t
    rho_particle = rho * NA * 1.0e-30
    eta = rho_particle * z3t
    eta < ETA_MAX || throw(ArgumentError("density exceeds the physical packing limit"))
    c = _calc(T, rho_particle, xx, model)
    return (P_Pa=c.P, Z=c.Z, Ares_J_mol=R * T * c.ares,
            converged=c.valid && isfinite(c.P))
end

function _bubble_at(T, P, x, model, yseed)
    liquid, rhol, cl = _state_internal(T, P, x, model, "liquid")
    y = copy(yseed)
    vapor = nothing
    cv = false

    for _ in 1:80
        vapor, _, cv = _state_internal(T, P, y, model, "vapor")
        logK = liquid.lnphi .- vapor.lnphi
        logK = clamp.(logK, -60.0, 60.0)
        yn = x .* exp.(logK)
        yn ./= sum(yn)
        if maximum(abs.(yn .- y)) < 2.0e-9
            y = yn
            break
        end
        y = 0.5 .* y .+ 0.5 .* yn
        y .= max.(y, 1.0e-14)
        y ./= sum(y)
    end

    vapor, rhov, cv = _state_internal(T, P, y, model, "vapor")
    logK = liquid.lnphi .- vapor.lnphi
    residual = log(sum(x .* exp.(clamp.(logK, -60.0, 60.0))))
    return residual, y, liquid, vapor, cl && cv, rhol, rhov
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    x, model = _prepare(x_liquid, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))

    pressures = 10.0 .^ range(1.0, 9.0; length=72)
    values = Float64[]
    lasty = copy(x)
    lo = hi = NaN
    flo = fhi = NaN

    for P in pressures
        f, y, _, _, ok, _, _ = _bubble_at(T, P, x, model, lasty)
        push!(values, f)
        if isfinite(f) && ok
            if !isnan(flo) && signbit(flo) != signbit(f)
                lo, hi, fhi = pressures[length(values)-1], P, f
                flo = values[length(values)-1]
                break
            end
            flo = f
            lasty = y
        end
    end

    if isnan(lo)
        P = 1.0e5
        y = copy(x)
        success = false
        for _ in 1:120
            f, yn, _, _, ok, _, _ = _bubble_at(T, P, x, model, y)
            y = yn
            if isfinite(f)
                Pn = clamp(P * exp(f), 1.0, 1.0e10)
                abs(f) < 2.0e-7 && ok && (success = true; P = Pn; break)
                P = 0.5 * P + 0.5 * Pn
            end
        end
        f, y, _, _, ok, rhol, rhov = _bubble_at(T, P, x, model, y)
        return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=rhol,
                rho_vapor_mol_m3=rhov, converged=success && ok && abs(f) < 1e-5)
    end

    for _ in 1:70
        mid = sqrt(lo * hi)
        fm, ym, _, _, ok, _, _ = _bubble_at(T, mid, x, model, x)
        if !isfinite(fm) || !ok
            break
        elseif abs(fm) < 2.0e-8
            lo = mid
            hi = mid
            break
        elseif signbit(flo) != signbit(fm)
            hi, fhi = mid, fm
        else
            lo, flo = mid, fm
        end
    end

    P = sqrt(lo * hi)
    f, y, _, _, ok, rhol, rhov = _bubble_at(T, P, x, model, x)
    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=rhol,
            rho_vapor_mol_m3=rhov,
            converged=ok && isfinite(f) && abs(f) < 2.0e-5)
end

end