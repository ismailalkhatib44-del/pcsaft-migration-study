module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = 0.7405

const ACOEF = [
    0.9105631445   0.6361281449    2.6861347891  -26.5473624910   97.7592087840  -159.5915408700   91.2977740840
   -0.3084016918   0.1860531159   -2.5030047259   21.4197936290  -65.2558853300    83.3186804810  -33.7469229300
   -0.0906148351   0.4527842806    0.5962700728   -1.7241829131   -4.1302112531    13.7766318700   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.0035768150   26.8556413630  206.5513384100  -355.6023561200
    -0.5755498075    0.6995095521    3.8925673390  -17.2154716480  192.6722644700 -161.8264616500  -165.2076934600
     0.0976883116   -0.2557574982   -9.1558561530   20.6420759740  -38.8044300520    93.6267740770  -29.6669055850
]

function _validate(T, x0, m0, s0, e0, mass0, kij0)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    x = Float64.(collect(x0))
    m = Float64.(collect(m0))
    s = Float64.(collect(s0))
    e = Float64.(collect(e0))
    mass = Float64.(collect(mass0))
    kij = Float64.(kij0)

    n = length(x)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(s) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(e) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mass) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, x) || throw(ArgumentError("composition contains non-finite values"))
    all(isfinite, m) || throw(ArgumentError("m contains non-finite values"))
    all(isfinite, s) || throw(ArgumentError("sigma_A contains non-finite values"))
    all(isfinite, e) || throw(ArgumentError("epsilon_K contains non-finite values"))
    all(isfinite, mass) || throw(ArgumentError("molar masses contain non-finite values"))
    all(isfinite, kij) || throw(ArgumentError("kij contains non-finite values"))

    all(x .>= 0) || throw(ArgumentError("composition must be nonnegative"))
    abs(sum(x) - 1.0) <= 1e-7 || throw(ArgumentError("composition must be sum-normalized"))
    all(m .> 0) || throw(ArgumentError("segment numbers must be positive"))
    all(s .> 0) || throw(ArgumentError("segment diameters must be positive"))
    all(e .> 0) || throw(ArgumentError("segment energies must be positive"))
    all(mass .> 0) || throw(ArgumentError("molar masses must be positive"))

    for i in 1:n
        abs(kij[i, i]) <= 1e-10 || throw(ArgumentError("kij must have zero diagonal"))
        for j in (i + 1):n
            abs(kij[i, j] - kij[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return x, m, s, e, mass, kij
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    isfinite(rho) && rho > 0 || return nothing

    d = _diameters(T, sigma, epsilon)
    rho_num = rho * NA * ANGSTROM3
    moments = [sum(x .* m .* d.^q) for q in 0:3]
    moments[4] > 0 || return nothing

    zeta = (π / 6.0) .* rho_num .* moments
    eta = zeta[4]
    0.0 < eta < ETA_MAX || return nothing

    mbar = dot(x, m)
    mbar > 0 || return nothing

    om = 1.0 - eta

    zhs = eta / om +
          3.0 * zeta[2] * zeta[3] / (zeta[1] * om^2) +
          (3.0 * zeta[3]^3 - eta * zeta[3]^3) / (zeta[1] * om^3)

    n = length(x)
    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        dij = d[i] / 2.0
        gii[i] = 1.0 / om +
                 3.0 * dij * zeta[3] / om^2 +
                 2.0 * dij^2 * zeta[3]^2 / om^3

        rho_dgii[i] = eta / om^2 +
                      dij * (3.0 * zeta[3] / om^2 +
                             6.0 * zeta[3] * eta / om^3) +
                      dij^2 * (4.0 * zeta[3]^2 / om^3 +
                                6.0 * zeta[3]^2 * eta / om^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    sigmaij = zeros(n, n)
    epsilonij = zeros(n, n)
    q1 = 0.0
    q2 = 0.0

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        epsilonij[i, j] > 0 || return nothing

        w = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        q1 += w * epsilonij[i, j] / T
        q2 += w * (epsilonij[i, j] / T)^2
    end

    ai = zeros(7)
    bi = zeros(7)

    for k in 0:6
        ai[k + 1] = ACOEF[1, k + 1] +
                    (mbar - 1.0) / mbar * ACOEF[2, k + 1] +
                    (mbar - 1.0) * (mbar - 2.0) / mbar^2 * ACOEF[3, k + 1]

        bi[k + 1] = BCOEF[1, k + 1] +
                    (mbar - 1.0) / mbar * BCOEF[2, k + 1] +
                    (mbar - 1.0) * (mbar - 2.0) / mbar^2 * BCOEF[3, k + 1]
    end

    i1 = sum(ai[k + 1] * eta^k for k in 0:6)
    i2 = sum(bi[k + 1] * eta^k for k in 0:6)

    di1 = sum(ai[k + 1] * (k + 1) * eta^k for k in 0:6)
    di2 = sum(bi[k + 1] * (k + 1) * eta^k for k in 0:6)

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)

    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    zdisp = -2.0 * π * rho_num * di1 * q1 -
            π * rho_num * mbar * (c1 * di2 + c2 * eta * i2) * q2

    Z = 1.0 + zhc + zdisp
    isfinite(Z) || return nothing
    Z > 0 || return nothing

    ahs = (
        3.0 * zeta[2] * zeta[3] / om +
        zeta[3]^3 / (eta * om^2) +
        (zeta[3]^3 / eta^2 - zeta[1]) * log(om)
    ) / zeta[1]

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * π * rho_num * i1 * q1 -
             π * rho_num * mbar * c1 * i2 * q2

    a = ahc + adisp
    isfinite(a) || return nothing

    return (a=a, Z=Z, eta=eta, rho=rho, rho_num=rho_num, d=d)
end

function _core_eta(T, eta, x, m, sigma, epsilon, kij)
    0.0 < eta < ETA_MAX || return nothing

    d = _diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    s3 > 0 || return nothing

    rho_num = 6.0 * eta / (π * s3)
    rho = rho_num / (NA * ANGSTROM3)
    return _core(T, rho, x, m, sigma, epsilon, kij)
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    c = _core_eta(T, eta, x, m, sigma, epsilon, kij)
    c === nothing && return NaN
    return c.Z * R * T * c.rho
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = exp.(collect(range(log(1e-10), log(ETA_MAX * (1.0 - 1e-10)); length=1800)))
    roots = Float64[]

    last_eta = NaN
    last_f = NaN

    for eta in grid
        p = _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
        isfinite(p) || continue
        f = p - P

        if isfinite(last_f) && last_f * f < 0.0
            lo = last_eta
            hi = eta
            flo = last_f

            for _ in 1:100
                mid = 0.5 * (lo + hi)
                pmid = _pressure_eta(T, mid, x, m, sigma, epsilon, kij)
                isfinite(pmid) || break
                fmid = pmid - P

                if abs(fmid) <= 1e-12 * max(P, 1.0)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fmid <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fmid
                end
            end

            push!(roots, 0.5 * (lo + hi))
        end

        last_eta = eta
        last_f = f
    end

    sort!(roots)

    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) || abs(r - unique_roots[end]) > 1e-6
            push!(unique_roots, r)
        end
    end

    return unique_roots
end

function _phase(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) &&
        return (ok=false, core=nothing, rho=NaN, eta=NaN, lnphi=Float64[])

    eta = phase == "liquid" ? last(roots) : first(roots)

    if phase == "stable" && length(roots) > 1
        best_g = Inf
        best_eta = first(roots)

        for r in roots
            cr = _core_eta(T, r, x, m, sigma, epsilon, kij)
            cr === nothing && continue
            g = cr.a + cr.Z - 1.0 - log(cr.Z)
            if g < best_g
                best_g = g
                best_eta = r
            end
        end

        eta = best_eta
    end

    c = _core_eta(T, eta, x, m, sigma, epsilon, kij)
    c === nothing &&
        return (ok=false, core=nothing, rho=NaN, eta=NaN, lnphi=Float64[])

    n = length(x)
    da = zeros(n)
    h = 1e-6

    for k in 1:n
        step = h * max(1.0, abs(x[k]))

        if x[k] > 2.0 * step
            xm = copy(x)
            xp = copy(x)
            xm[k] -= step
            xp[k] += step

            cm = _core(T, c.rho, xm, m, sigma, epsilon, kij)
            cp = _core(T, c.rho, xp, m, sigma, epsilon, kij)

            if cm === nothing || cp === nothing
                return (ok=false, core=nothing, rho=NaN, eta=NaN, lnphi=Float64[])
            end

            da[k] = (cp.a - cm.a) / (2.0 * step)
        else
            xp = copy(x)
            xpp = copy(x)
            xp[k] += step
            xpp[k] += 2.0 * step

            cp = _core(T, c.rho, xp, m, sigma, epsilon, kij)
            cpp = _core(T, c.rho, xpp, m, sigma, epsilon, kij)

            if cp === nothing || cpp === nothing
                return (ok=false, core=nothing, rho=NaN, eta=NaN, lnphi=Float64[])
            end

            da[k] = (-3.0 * c.a + 4.0 * cp.a - cpp.a) / (2.0 * step)
        end
    end

    all(isfinite, da) || return (ok=false, core=nothing, rho=NaN, eta=NaN, lnphi=Float64[])

    lnphi = c.a .+ c.Z .- 1.0 .+ da .- dot(x, da) .- log(c.Z)

    return (ok=true, core=c, rho=c.rho, eta=c.eta, lnphi=lnphi)
end

function _thermo(T, rho, x, m, sigma, epsilon, kij, c)
    dt = min(0.25 * T, max(1e-3, 1e-4 * T))
    cm = _core(T - dt, rho, x, m, sigma, epsilon, kij)
    cp = _core(T + dt, rho, x, m, sigma, epsilon, kij)

    if cm === nothing || cp === nothing
        return (ok=false, h=NaN, s=NaN)
    end

    dadT = (cp.a - cm.a) / (2.0 * dt)
    hres = R * T * (-T * dadT + c.Z - 1.0)
    sres = R * (-T * dadT - c.a + log(c.Z))

    return (ok=isfinite(hres) && isfinite(sres), h=hres, s=sres)
end

function _failure(n, message)
    v = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=v,
        phi=copy(v),
        converged=false,
        message=message
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    xv, mv, sv, ev, mass, kv =
        _validate(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    sol = _phase(T_K, P_Pa, xv, mv, sv, ev, kv, ph)
    sol.ok || return _failure(length(xv), "density root was not found")

    th = _thermo(T_K, sol.rho, xv, mv, sv, ev, kv, sol.core)
    th.ok || return _failure(length(xv), "caloric-property derivative failed")

    phi = exp.(sol.lnphi)

    return (
        rho_mol_m3=sol.rho,
        mass_density_kg_m3=sol.rho * dot(xv, mass) / 1000.0,
        Z=sol.core.Z,
        Ares_J_mol=R * T_K * sol.core.a,
        Hres_J_mol=th.h,
        Sres_J_mol_K=th.s,
        lnphi=sol.lnphi,
        phi=phi,
        converged=true,
        message="converged"
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    xv, mv, sv, ev, _, kv =
        _validate(T_K, x, m, sigma_A, epsilon_K,
                  ones(length(collect(x))), kij)

    c = _core(T_K, rho_mol_m3, xv, mv, sv, ev, kv)

    c === nothing && return (
        P_Pa=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        converged=false,
        message="density is outside the physical range"
    )

    return (
        P_Pa=c.Z * R * T_K * rho_mol_m3,
        Z=c.Z,
        Ares_J_mol=R * T_K * c.a,
        converged=true,
        message="converged"
    )
end

function _logistic(v)
    z = clamp(v, -40.0, 40.0)
    return 1.0 / (1.0 + exp(-z))
end

function _logit(y)
    q = clamp(y, 1e-12, 1.0 - 1e-12)
    return log(q / (1.0 - q))
end

function _bubble_residual(T, P, y, x, m, sigma, epsilon, kij)
    liquid = _phase(T, P, x, m, sigma, epsilon, kij, "liquid")
    vapor = _phase(T, P, y, m, sigma, epsilon, kij, "vapor")

    liquid.ok && vapor.ok || return nothing

    r = [
        log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]

    return r, liquid, vapor
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xr = Float64.(collect(x_liquid))
    length(xr) == 2 || throw(ArgumentError("bubble_point requires a binary composition"))
    all(isfinite, xr) && all(xr .> 0) ||
        throw(ArgumentError("bubble composition must be finite and interior"))
    abs(sum(xr) - 1.0) <= 1e-7 ||
        throw(ArgumentError("liquid composition must be sum-normalized"))

    xv, mv, sv, ev, _, kv =
        _validate(T_K, xr, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    P = max(1e5, R * T_K * 1000.0)
    y = copy(xv)
    u = log(P)
    v = _logit(y[1])
    best = nothing

    for _ in 1:80
        pnow = exp(clamp(u, log(1e-3), log(1e12)))
        ynow = _logistic(v)
        result = _bubble_residual(T_K, pnow, [ynow, 1.0 - ynow],
                                 xv, mv, sv, ev, kv)
        result === nothing && break

        residual, liquid, vapor = result
        normr = maximum(abs.(residual))
        best = (P=pnow, y=[ynow, 1.0 - ynow],
                liquid=liquid, vapor=vapor, norm=normr)

        normr < 1e-8 && return (
            P_Pa=pnow,
            y_vapor=[ynow, 1.0 - ynow],
            rho_liquid_mol_m3=liquid.rho,
            rho_vapor_mol_m3=vapor.rho,
            converged=true,
            message="converged"
        )

        du = 1e-4
        dv = 1e-4

        rp = _bubble_residual(T_K, exp(clamp(u + du, log(1e-3), log(1e12))),
                              [ynow, 1.0 - ynow], xv, mv, sv, ev, kv)
        rm = _bubble_residual(T_K, exp(clamp(u - du, log(1e-3), log(1e12))),
                              [ynow, 1.0 - ynow], xv, mv, sv, ev, kv)
        sp = _bubble_residual(T_K, pnow,
                              [_logistic(v + dv), 1.0 - _logistic(v + dv)],
                              xv, mv, sv, ev, kv)
        sm = _bubble_residual(T_K, pnow,
                              [_logistic(v - dv), 1.0 - _logistic(v - dv)],
                              xv, mv, sv, ev, kv)

        if rp === nothing || rm === nothing || sp === nothing || sm === nothing
            break
        end

        j11 = (rp[1][1] - rm[1][1]) / (2.0 * du)
        j21 = (rp[1][2] - rm[1][2]) / (2.0 * du)
        j12 = (sp[1][1] - sm[1][1]) / (2.0 * dv)
        j22 = (sp[1][2] - sm[1][2]) / (2.0 * dv)

        det = j11 * j22 - j12 * j21
        isfinite(det) && abs(det) > 1e-14 || break

        su = (-residual[1] * j22 + j12 * residual[2]) / det
        sv = (j21 * residual[1] - j11 * residual[2]) / det

        accepted = false
        scale = 1.0

        for _ in 1:20
            un = u + scale * su
            vn = v + scale * sv
            pn = exp(clamp(un, log(1e-3), log(1e12)))
            yn = _logistic(vn)

            trial = _bubble_residual(T_K, pn, [yn, 1.0 - yn],
                                     xv, mv, sv, ev, kv)

            if trial !== nothing &&
               maximum(abs.(trial[1])) < normr
                u = un
                v = vn
                accepted = true
                break
            end

            scale *= 0.5
        end

        accepted || break
    end

    if best === nothing
        return (
            P_Pa=exp(u),
            y_vapor=[_logistic(v), 1.0 - _logistic(v)],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
            message="bubble-point iteration did not converge"
        )
    end

    return (
        P_Pa=best.P,
        y_vapor=best.y,
        rho_liquid_mol_m3=best.liquid.rho,
        rho_vapor_mol_m3=best.vapor.rho,
        converged=false,
        message="bubble-point iteration did not converge"
    )
end

end