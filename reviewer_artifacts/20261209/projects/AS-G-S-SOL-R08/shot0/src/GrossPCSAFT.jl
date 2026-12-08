module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const A0 = (
     0.91056314451539,
     0.63612814494991,
     2.68613478913903,
   -26.5473624914884,
    97.7592087835073,
  -159.591540865600,
    91.2977740839123
)
const A1 = (
    -0.30840169182720,
     0.18605311591713,
    -2.50300472586548,
    21.4197936296668,
   -65.2558853303492,
    83.3186804808856,
   -33.7469229297323
)
const A2 = (
    -0.09061483509767,
     0.45278428063920,
     0.59627007280101,
    -1.72418291311787,
    -4.13021125311661,
    13.7766318697211,
    -8.67284703679646
)
const B0 = (
      0.72409469413165,
      2.23827918609380,
     -4.00258494846342,
    -21.0035768148465,
     26.8556413626615,
    206.551338406619,
   -355.602356122079
)
const B1 = (
     -0.57554980753450,
      0.69950955214436,
      3.89256733995307,
    -17.2154716477721,
    192.672264465250,
   -161.826461648405,
   -165.207693455561
)
const B2 = (
      0.09768831158356,
     -0.25575749816100,
     -9.15585615297321,
     20.6420759743972,
    -38.8044300515629,
     93.6267740769846,
    -29.6669055851473
)

function _validate(T, x, m, sigma_A, epsilon_K, kij)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be finite and positive"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("PC-SAFT supports one or two components"))
    length(m) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sigma_A) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(epsilon_K) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    kk = Float64.(Matrix(kij))

    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0, xx) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx

    all(v -> isfinite(v) && v > 0, mm) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0, ss) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0, ee) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return xx, mm, ss, ee, kk
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _eta_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * (N_A / 1.0e30) * sum(x .* m .* d.^3)
end

function _ares_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0 || return 0.0
    eta < 1 || return Inf

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    moment0 = sum(x .* m)
    moment1 = sum(x .* m .* d)
    moment2 = sum(x .* m .* d.^2)
    moment3 = sum(x .* m .* d.^3)

    rho_A3 = 6.0 * eta / (pi * moment3)
    xi0 = (pi / 6.0) * rho_A3 * moment0
    xi1 = (pi / 6.0) * rho_A3 * moment1
    xi2 = (pi / 6.0) * rho_A3 * moment2
    xi3 = eta
    om = 1.0 - eta

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (xi3 * om^2) +
        (xi2^3 / xi3^2 - xi0) * log1p(-eta)
    ) / xi0

    ahc = moment0 * ahs
    for i in 1:n
        dij = 0.5 * d[i]
        gii = 1.0 / om +
              3.0 * dij * xi2 / om^2 +
              2.0 * dij^2 * xi2^2 / om^3
        ahc += x[i] * (1.0 - m[i]) * log(gii)
    end

    invm = 1.0 / moment0
    f1 = 1.0 - invm
    f2 = f1 * (1.0 - 2.0 * invm)
    ai = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bi = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)

    I1 = 0.0
    I2 = 0.0
    epow = 1.0
    for j in 1:7
        I1 += ai[j] * epow
        I2 += bi[j] * epow
        epow *= eta
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigma_ij = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_epsilon = epsilon_ij / T
        order1 += weight * reduced_epsilon
        order2 += weight * reduced_epsilon^2
    end

    c1 = inv(
        1.0 +
        moment0 * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - moment0) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((om * (2.0 - eta))^2)
    )

    adisp = -2.0 * pi * rho_A3 * I1 * order1 -
            pi * rho_A3 * moment0 * c1 * I2 * order2
    return ahc + adisp
end

function _ares_rho(T, rho, x, m, sigma, epsilon, kij)
    rho >= 0 || return NaN
    eta = _eta_factor(T, x, m, sigma, epsilon) * rho
    eta < ETA_MAX || return Inf
    return _ares_eta(T, eta, x, m, sigma, epsilon, kij)
end

function _log_derivative(f, value)
    value > 0 || return NaN
    h = 1.0e-4
    fm2 = f(value * exp(-2h))
    fm1 = f(value * exp(-h))
    fp1 = f(value * exp(h))
    fp2 = f(value * exp(2h))
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _thermo_raw(T, rho, x, m, sigma, epsilon, kij; caloric=false)
    eta = _eta_factor(T, x, m, sigma, epsilon) * rho
    if !(isfinite(eta) && eta > 0 && eta < ETA_MAX)
        return (a=NaN, Z=NaN, P=NaN, H=NaN, S=NaN, eta=eta)
    end

    afun = r -> _ares_rho(T, r, x, m, sigma, epsilon, kij)
    a = afun(rho)
    zres = _log_derivative(afun, rho)
    Z = 1.0 + zres
    P = rho * R * T * Z

    if caloric && isfinite(a) && isfinite(Z) && Z > 0
        tfun = temp -> _ares_rho(temp, rho, x, m, sigma, epsilon, kij)
        daldT = _log_derivative(tfun, T)
        H = R * T * (-daldT + zres)
        S = R * (-daldT - a + log(Z))
    else
        H = NaN
        S = NaN
    end
    return (a=a, Z=Z, P=P, H=H, S=S, eta=eta)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be finite and positive"))
    xx, mm, ss, ee, kk = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    th = _thermo_raw(Float64(T_K), Float64(rho_mol_m3), xx, mm, ss, ee, kk)
    ok = isfinite(th.P) && isfinite(th.Z) && isfinite(th.a)
    return (
        P_Pa=th.P,
        Z=th.Z,
        Ares_J_mol=R * Float64(T_K) * th.a,
        converged=ok
    )
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    q = _eta_factor(T, x, m, sigma, epsilon)
    f(eta) = begin
        rho = eta / q
        _thermo_raw(T, rho, x, m, sigma, epsilon, kij).P - Ptarget
    end

    lowgrid = 10.0 .^ collect(range(-12.0, log10(0.05), length=120))
    highgrid = collect(range(0.05, ETA_MAX, length=240))
    etas = unique(vcat(lowgrid, highgrid))

    roots = Float64[]
    previous_eta = etas[1]
    previous_f = f(previous_eta)

    for k in 2:length(etas)
        current_eta = etas[k]
        current_f = f(current_eta)
        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0.0
                push!(roots, previous_eta)
            elseif current_f == 0.0
                push!(roots, current_eta)
            elseif signbit(previous_f) != signbit(current_f)
                lo = previous_eta
                hi = current_eta
                flo = previous_f
                for iteration in 1:100
                    mid = 0.5 * (lo + hi)
                    fm = f(mid)
                    if !isfinite(fm)
                        hi = mid
                        continue
                    end
                    if abs(fm) <= max(1.0e-7 * Ptarget, 1.0e-4)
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
        previous_eta = current_eta
        previous_f = current_f
    end

    sort!(roots)
    distinct = Float64[]
    for eta in roots
        if isempty(distinct) || abs(eta - distinct[end]) > 1.0e-7 * max(eta, 1.0e-8)
            push!(distinct, eta)
        end
    end
    return distinct ./ q
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        rho = first(roots)
    elseif phase == "liquid"
        rho = last(roots)
    else
        scores = Float64[]
        for r in roots
            th = _thermo_raw(T, r, x, m, sigma, epsilon, kij)
            push!(scores, log(r) + th.a + th.Z)
        end
        rho = roots[argmin(scores)]
    end

    th = _thermo_raw(T, rho, x, m, sigma, epsilon, kij)
    error = abs(th.P - P) / max(P, 1.0)
    return rho, isfinite(error) && error < 2.0e-7
end

function _extensive_ares(T, rho0, nvec, m, sigma, epsilon, kij)
    nt = sum(nvec)
    nt > 0 || return NaN
    all(v -> v >= 0, nvec) || return NaN
    xn = nvec ./ nt
    return nt * _ares_rho(T, rho0 * nt, xn, m, sigma, epsilon, kij)
end

function _fugacity(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    mu = zeros(Float64, ncomp)
    h = 2.0e-5

    for k in 1:ncomp
        f(delta) = begin
            nv = copy(x)
            nv[k] += delta
            _extensive_ares(T, rho, nv, m, sigma, epsilon, kij)
        end

        if x[k] > 2.1h
            mu[k] = (f(-2h) - 8.0 * f(-h) + 8.0 * f(h) - f(2h)) / (12.0h)
        else
            f0 = f(0.0)
            f1 = f(h)
            f2 = f(2h)
            f3 = f(3h)
            f4 = f(4h)
            mu[k] = (-25.0f0 + 48.0f1 - 36.0f2 + 16.0f3 - 3.0f4) / (12.0h)
        end
    end

    lnphi = mu .- log(Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    return lnphi, phi
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    xx, mm, ss, ee, kk = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    n = length(xx)
    length(molar_mass_g_mol) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    mw = Float64.(collect(molar_mass_g_mol))
    all(v -> isfinite(v) && v > 0, mw) ||
        throw(ArgumentError("all molar masses must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    T = Float64(T_K)
    P = Float64(P_Pa)
    rho, root_ok = _select_density(T, P, xx, mm, ss, ee, kk, ph)

    if !root_ok || !isfinite(rho)
        nanvec = fill(NaN, n)
        return (
            rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanvec,
            phi=nanvec,
            converged=false
        )
    end

    th = _thermo_raw(T, rho, xx, mm, ss, ee, kk; caloric=true)
    ok = root_ok && isfinite(th.a) && isfinite(th.Z) && th.Z > 0 &&
         isfinite(th.H) && isfinite(th.S)
    if ok
        lnphi, phi = _fugacity(T, rho, xx, mm, ss, ee, kk, th.Z)
        ok = all(isfinite, lnphi) && all(isfinite, phi)
    else
        lnphi = fill(NaN, n)
        phi = fill(NaN, n)
    end

    mean_molar_mass_kg_mol = sum(xx .* mw) / 1000.0
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * mean_molar_mass_kg_mol,
        Z=th.Z,
        Ares_J_mol=R * T * th.a,
        Hres_J_mol=th.H,
        Sres_J_mol_K=th.S,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function _phase_fugacity(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    rho = phase == "vapor" ? first(roots) : last(roots)
    th = _thermo_raw(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(th.Z) && th.Z > 0)
        return nothing
    end
    lnphi, phi = _fugacity(T, rho, x, m, sigma, epsilon, kij, th.Z)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, lnphi=lnphi, phi=phi, roots=length(roots))
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    liquid = _phase_fugacity(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return (ok=false, F=NaN, y=fill(NaN, 2), rl=NaN, rv=NaN)

    y = copy(x)
    vapor = nothing
    composition_ok = false

    for iteration in 1:80
        vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing &&
            return (ok=false, F=NaN, y=fill(NaN, 2), rl=NaN, rv=NaN)

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -80.0, 80.0)
        raw = x .* exp.(logK)
        total = sum(raw)
        isfinite(total) && total > 0 ||
            return (ok=false, F=NaN, y=fill(NaN, 2), rl=NaN, rv=NaN)

        ynew = raw ./ total
        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            composition_ok = true
            break
        end
        y = 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    composition_ok ||
        return (ok=false, F=NaN, y=y, rl=liquid.rho,
                rv=vapor === nothing ? NaN : vapor.rho)

    vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing &&
        return (ok=false, F=NaN, y=y, rl=liquid.rho, rv=NaN)

    logK = clamp.(liquid.lnphi .- vapor.lnphi, -80.0, 80.0)
    F = sum(x .* exp.(logK)) - 1.0
    separated = liquid.rho > 1.001 * vapor.rho
    return (ok=separated && isfinite(F), F=F, y=y,
            rl=liquid.rho, rv=vapor.rho)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xx, mm, ss, ee, kk = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    length(molar_mass_g_mol) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    mw = Float64.(collect(molar_mass_g_mol))
    all(v -> isfinite(v) && v > 0, mw) ||
        throw(ArgumentError("all molar masses must be finite and positive"))

    T = Float64(T_K)
    valid = NamedTuple[]
    for logP in range(log(10.0), log(1.0e9), length=90)
        P = exp(logP)
        r = _bubble_residual(T, P, xx, mm, ss, ee, kk)
        r.ok && push!(valid, (P=P, F=r.F, y=r.y, rl=r.rl, rv=r.rv))
    end

    if isempty(valid)
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    best = valid[argmin(abs.([v.F for v in valid]))]
    lo = nothing
    hi = nothing
    for i in 1:(length(valid) - 1)
        if valid[i].F == 0.0
            best = valid[i]
            lo = best
            hi = best
            break
        elseif signbit(valid[i].F) != signbit(valid[i + 1].F)
            lo = valid[i]
            hi = valid[i + 1]
            break
        end
    end

    if lo === nothing
        ok = abs(best.F) < 2.0e-5
        return (
            P_Pa=best.P,
            y_vapor=best.y ./ sum(best.y),
            rho_liquid_mol_m3=best.rl,
            rho_vapor_mol_m3=best.rv,
            converged=ok
        )
    end

    if lo.P != hi.P
        for iteration in 1:70
            Pmid = sqrt(lo.P * hi.P)
            midraw = _bubble_residual(T, Pmid, xx, mm, ss, ee, kk)
            if !midraw.ok
                break
            end
            mid = (P=Pmid, F=midraw.F, y=midraw.y, rl=midraw.rl, rv=midraw.rv)
            abs(mid.F) < abs(best.F) && (best = mid)
            if abs(mid.F) < 1.0e-8 || abs(log(hi.P / lo.P)) < 1.0e-9
                best = mid
                break
            elseif signbit(lo.F) != signbit(mid.F)
                hi = mid
            else
                lo = mid
            end
        end
    end

    return (
        P_Pa=best.P,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.rl,
        rho_vapor_mol_m3=best.rv,
        converged=isfinite(best.F) && abs(best.F) < 2.0e-6
    )
end

end