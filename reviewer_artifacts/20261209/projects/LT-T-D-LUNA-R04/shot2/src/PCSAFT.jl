module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const PI = π
const ETA_MAX = 0.7405

const ACOEF = [
    0.9105631445   0.6361281449    2.6861347891  -26.5473624910   97.7592087840  -159.5915408700   91.2977740840
   -0.3084016918   0.1860531159   -2.5030047259   21.4197936290  -65.2558853300    83.3186804810  -33.7469229300
   -0.0906148351   0.4527842806    0.5962700728   -1.7241829131   -4.1302112531    13.7766318700   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.0035768150   26.8556413630   206.5513384100  -355.6023561200
    -0.5755498075    0.6995095521    3.8925673390  -17.2154716480  192.6722644700  -161.8264616500  -165.2076934600
     0.0976883116   -0.2557574982   -9.1558561530   20.6420759740  -38.8044300520    93.6267740770  -29.6669055850
]

function _validate(T, P, x0, m0, s0, e0, mass0, kij0; rho=nothing)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be finite and positive"))
    isfinite(P) && P > 0 || throw(ArgumentError("pressure must be finite and positive"))

    x = Float64.(collect(x0))
    m = Float64.(collect(m0))
    sigma = Float64.(collect(s0))
    epsilon = Float64.(collect(e0))
    mass = Float64.(collect(mass0))
    kij = Float64.(kij0)

    n = length(x)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mass) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, x) || throw(ArgumentError("composition contains non-finite values"))
    all(isfinite, m) || throw(ArgumentError("m contains non-finite values"))
    all(isfinite, sigma) || throw(ArgumentError("sigma_A contains non-finite values"))
    all(isfinite, epsilon) || throw(ArgumentError("epsilon_K contains non-finite values"))
    all(isfinite, mass) || throw(ArgumentError("molar masses contain non-finite values"))
    all(isfinite, kij) || throw(ArgumentError("kij contains non-finite values"))

    all(x .>= 0) || throw(ArgumentError("composition must be nonnegative"))
    sx = sum(x)
    sx > 0 || throw(ArgumentError("composition must have positive sum"))
    abs(sx - 1) <= 1e-7 || throw(ArgumentError("composition must be sum-normalized"))
    x ./= sx

    all(m .> 0) || throw(ArgumentError("segment numbers must be positive"))
    all(sigma .> 0) || throw(ArgumentError("segment diameters must be positive"))
    all(epsilon .> 0) || throw(ArgumentError("segment energies must be positive"))
    all(mass .> 0) || throw(ArgumentError("molar masses must be positive"))

    for i in 1:n
        abs(kij[i, i]) <= 1e-10 || throw(ArgumentError("kij must have zero diagonal"))
        for j in (i + 1):n
            abs(kij[i, j] - kij[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if rho !== nothing
        isfinite(rho) && rho > 0 ||
            throw(ArgumentError("molar density must be finite and positive"))
    end

    return T, P, x, m, sigma, epsilon, mass, kij
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    rho_num = rho * NA * ANGSTROM3
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))

    moments = [sum(x .* m .* d.^q) for q in 0:3]
    moments[4] > 0 || return nothing

    zeta = (PI / 6) .* rho_num .* moments
    eta = zeta[4]
    0 < eta < ETA_MAX || return nothing

    mbar = sum(x .* m)
    mbar > 0 || return nothing
    om = 1 - eta

    zhs = eta / om +
          3 * zeta[2] * zeta[3] / (zeta[1] * om^2) +
          (3 * zeta[3]^3 - eta * zeta[3]^3) / (zeta[1] * om^3)

    n = length(x)
    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        dij = d[i] / 2
        gii[i] = 1 / om + 3 * dij * zeta[3] / om^2 +
                 2 * dij^2 * zeta[3]^2 / om^3
        rho_dgii[i] = eta / om^2 +
                      dij * (3 * zeta[3] / om^2 + 6 * zeta[3] * eta / om^3) +
                      dij^2 * (4 * zeta[3]^2 / om^3 +
                                6 * zeta[3]^2 * eta / om^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1) * rho_dgii[i] / gii[i]
    end

    sigmaij = zeros(n, n)
    epsilonij = zeros(n, n)
    q1 = 0.0
    q2 = 0.0

    for i in 1:n, j in 1:n
        sigmaij[i, j] = (sigma[i] + sigma[j]) / 2
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        epsilonij[i, j] > 0 || return nothing

        w = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        q1 += w * epsilonij[i, j] / T
        q2 += w * (epsilonij[i, j] / T)^2
    end

    ai = zeros(7)
    bi = zeros(7)
    for k in 0:6
        ai[k + 1] = ACOEF[1, k + 1] +
                    (mbar - 1) / mbar * ACOEF[2, k + 1] +
                    (mbar - 1) * (mbar - 2) / mbar^2 * ACOEF[3, k + 1]
        bi[k + 1] = BCOEF[1, k + 1] +
                    (mbar - 1) / mbar * BCOEF[2, k + 1] +
                    (mbar - 1) * (mbar - 2) / mbar^2 * BCOEF[3, k + 1]
    end

    i1 = sum(ai[k + 1] * eta^k for k in 0:6)
    i2 = sum(bi[k + 1] * eta^k for k in 0:6)
    di1 = sum(ai[k + 1] * (k + 1) * eta^k for k in 0:6)
    di2 = sum(bi[k + 1] * (k + 1) * eta^k for k in 0:6)

    c1den = 1 +
            mbar * (8 * eta - 2 * eta^2) / om^4 +
            (1 - mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
            (om^2 * (2 - eta)^2)
    c1 = 1 / c1den

    c2 = -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / om^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (om^3 * (2 - eta)^3)
    )

    zdisp = -2 * PI * rho_num * di1 * q1 -
            PI * rho_num * mbar * (c1 * di2 + c2 * eta * i2) * q2
    Z = 1 + zhc + zdisp
    isfinite(Z) || return nothing

    ahs = (
        3 * zeta[2] * zeta[3] / om +
        zeta[3]^3 / (eta * om^2) +
        (zeta[3]^3 / eta^2 - zeta[1]) * log(om)
    ) / zeta[1]

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1) * log(gii[i]) for i in 1:n)

    adisp = -2 * PI * rho_num * i1 * q1 -
             PI * rho_num * mbar * c1 * i2 * q2
    a = ahc + adisp

    isfinite(a) || return nothing
    return (a=a, Z=Z, eta=eta, rho_num=rho_num, d=d)
end

function _core_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0 && eta < ETA_MAX || return nothing
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    s3 = sum(x .* m .* d.^3)
    s3 > 0 || return nothing
    rho = (6 * eta / (PI * s3)) / (NA * ANGSTROM3)
    return _core(T, rho, x, m, sigma, epsilon, kij)
end

_pressure(T, eta, x, m, sigma, epsilon, kij) =
    let c = _core_eta(T, eta, x, m, sigma, epsilon, kij)
        c === nothing ? NaN : c.Z * R * T * c.rho_num / ANGSTROM3 / NA
    end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = exp.(collect(range(log(1e-12), log(ETA_MAX - 1e-7); length=700)))
    roots = Float64[]
    last_eta = NaN
    last_f = NaN

    for eta in grid
        p = _pressure(T, eta, x, m, sigma, epsilon, kij)
        isfinite(p) || continue
        f = p - P

        if isfinite(last_f) && f * last_f < 0
            lo, hi, flo = last_eta, eta, last_f
            for _ in 1:90
                mid = (lo + hi) / 2
                pm = _pressure(T, mid, x, m, sigma, epsilon, kij)
                isfinite(pm) || break
                fm = pm - P
                if flo * fm <= 0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, (lo + hi) / 2)
        elseif abs(f) <= max(1e-3, 1e-11 * P)
            push!(roots, eta)
        end

        last_eta = eta
        last_f = f
    end

    sort!(roots)
    out = Float64[]
    for r in roots
        isempty(out) || abs(r - out[end]) < 1e-6 && continue
        push!(out, r)
    end
    return out
end

function _phase(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return (ok=false, core=nothing, rho=NaN, lnphi=Float64[])

    eta = phase == "liquid" ? last(roots) : first(roots)

    if phase == "stable" && length(roots) > 1
        best = Inf
        for r in roots
            c = _core_eta(T, r, x, m, sigma, epsilon, kij)
            c === nothing && continue
            g = c.a + c.Z - 1 - log(abs(c.Z))
            if g < best
                best = g
                eta = r
            end
        end
    end

    c = _core_eta(T, eta, x, m, sigma, epsilon, kij)
    c === nothing || c.Z <= 0 || return (ok=false, core=nothing, rho=NaN, lnphi=Float64[])

    rho = c.rho_num / (NA * ANGSTROM3)
    n = length(x)
    da = zeros(n)
    h = 1e-6

    for k in 1:n
        step = h * max(1, abs(x[k]))
        if x[k] > 2 * step
            xm = copy(x)
            xp = copy(x)
            xm[k] -= step
            xp[k] += step
            cm = _core(T, rho, xm, m, sigma, epsilon, kij)
            cp = _core(T, rho, xp, m, sigma, epsilon, kij)
            cm === nothing || cp === nothing || (da[k] = (cp.a - cm.a) / (2 * step))
        else
            xp = copy(x)
            xpp = copy(x)
            xp[k] += step
            xpp[k] += 2 * step
            cp = _core(T, rho, xp, m, sigma, epsilon, kij)
            cpp = _core(T, rho, xpp, m, sigma, epsilon, kij)
            cp === nothing || cpp === nothing || (da[k] = (-3 * c.a + 4 * cp.a - cpp.a) / (2 * step))
        end
    end

    all(isfinite, da) || return (ok=false, core=nothing, rho=NaN, lnphi=Float64[])
    lnphi = c.a .+ c.Z .- 1 .+ da .- dot(x, da) .- log(c.Z)
    return (ok=true, core=c, rho=rho, lnphi=lnphi)
end

function _thermo(T, rho, x, m, sigma, epsilon, kij, c)
    dt = max(1e-3, 1e-4 * T)
    cm = _core(T - dt, rho, x, m, sigma, epsilon, kij)
    cp = _core(T + dt, rho, x, m, sigma, epsilon, kij)
    cm === nothing || cp === nothing && return (NaN, NaN)
    dadT = (cp.a - cm.a) / (2 * dt)
    return (
        R * T * (-T * dadT + c.Z - 1),
        R * (-T * dadT - c.a + log(c.Z))
    )
end

function _failure(n, message)
    v = fill(NaN, n)
    return (
        rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        lnphi=v, phi=v, converged=false, message=message
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    T, P, xv, mv, sv, ev, mass, kv =
        _validate(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    sol = _phase(T, P, xv, mv, sv, ev, kv, ph)
    sol.ok || return _failure(length(xv), "density root was not found")

    hres, sres = _thermo(T, sol.rho, xv, mv, sv, ev, kv, sol.core)
    isfinite(hres) && isfinite(sres) ||
        return _failure(length(xv), "caloric-property derivative failed")

    phi = exp.(sol.lnphi)
    return (
        rho_mol_m3=sol.rho,
        mass_density_kg_m3=sol.rho * dot(xv, mass) / 1000,
        Z=sol.core.Z,
        Ares_J_mol=R * T * sol.core.a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=sol.lnphi,
        phi=phi,
        converged=true,
        message="converged"
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, _, xv, mv, sv, ev, _, kv =
        _validate(T_K, 1.0, x, m, sigma_A, epsilon_K,
                  ones(length(collect(x))), kij; rho=rho_mol_m3)

    c = _core(T, rho_mol_m3, xv, mv, sv, ev, kv)
    c === nothing && return (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
        converged=false, message="density is outside the physical range"
    )

    return (
        P_Pa=c.Z * R * T * rho_mol_m3,
        Z=c.Z,
        Ares_J_mol=R * T * c.a,
        converged=true,
        message="converged"
    )
end

function _logistic(v)
    1 / (1 + exp(-clamp(v, -40, 40)))
end

function _logit(y)
    z = clamp(y, 1e-12, 1 - 1e-12)
    log(z / (1 - z))
end

function _pure_sat(T, m, sigma, epsilon)
    x = [1.0]
    mm = [m]
    ss = [sigma]
    ee = [epsilon]
    kk = zeros(1, 1)

    pressures = exp.(collect(range(log(1.0), log(1e8); length=180)))
    previous_p = NaN
    previous_f = NaN

    for p in pressures
        l = _phase(T, p, x, mm, ss, ee, kk, "liquid")
        v = _phase(T, p, x, mm, ss, ee, kk, "vapor")
        l.ok && v.ok || continue
        f = l.lnphi[1] - v.lnphi[1]

        if isfinite(previous_f) && f * previous_f < 0
            lo = log(previous_p)
            hi = log(p)
            flo = previous_f
            for _ in 1:70
                mid = (lo + hi) / 2
                pm = exp(mid)
                lm = _phase(T, pm, x, mm, ss, ee, kk, "liquid")
                vm = _phase(T, pm, x, mm, ss, ee, kk, "vapor")
                lm.ok && vm.ok || break
                fm = lm.lnphi[1] - vm.lnphi[1]
                if flo * fm <= 0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            return exp((lo + hi) / 2)
        end

        previous_p = p
        previous_f = f
    end
    return NaN
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xr = Float64.(collect(x_liquid))
    length(xr) == 2 || throw(ArgumentError("bubble_point requires a binary composition"))
    all(isfinite, xr) && all(xr .> 0) ||
        throw(ArgumentError("bubble composition must be finite and interior"))
    abs(sum(xr) - 1) <= 1e-7 ||
        throw(ArgumentError("liquid composition must be sum-normalized"))

    T, _, x, mv, sv, ev, _, kv =
        _validate(T_K, 1.0, xr, m, sigma_A, epsilon_K,
                  molar_mass_g_mol, kij)

    p1 = _pure_sat(T, mv[1], sv[1], ev[1])
    p2 = _pure_sat(T, mv[2], sv[2], ev[2])
    p0 = isfinite(p1) && isfinite(p2) ? x[1] * p1 + x[2] * p2 : 1e5
    y0 = isfinite(p1) && isfinite(p2) ? clamp(x[1] * p1 / p0, 1e-8, 1 - 1e-8) : x[1]

    u = log(max(p0, 1e-8))
    v = _logit(y0)
    last = nothing

    for _ in 1:70
        P = exp(clamp(u, log(1e-12), log(1e20)))
        y = [_logistic(v), 1 - _logistic(v)]
        l = _phase(T, P, x, mv, sv, ev, kv, "liquid")
        w = _phase(T, P, y, mv, sv, ev, kv, "vapor")
        l.ok && w.ok || break

        r = [
            log(x[1]) + l.lnphi[1] - log(y[1]) - w.lnphi[1],
            log(x[2]) + l.lnphi[2] - log(y[2]) - w.lnphi[2]
        ]
        last = (P=P, y=y, l=l, w=w, r=r)

        maximum(abs.(r)) < 1e-8 && return (
            P_Pa=P,
            y_vapor=y,
            rho_liquid_mol_m3=l.rho,
            rho_vapor_mol_m3=w.rho,
            converged=true,
            message="converged"
        )

        du = 1e-4
        dv = 1e-4
        function residual(uu, vv)
            pp = exp(clamp(uu, log(1e-12), log(1e20)))
            yy = [_logistic(vv), 1 - _logistic(vv)]
            ll = _phase(T, pp, x, mv, sv, ev, kv, "liquid")
            ww = _phase(T, pp, yy, mv, sv, ev, kv, "vapor")
            ll.ok && ww.ok ||
                return nothing
            return [
                log(x[1]) + ll.lnphi[1] - log(yy[1]) - ww.lnphi[1],
                log(x[2]) + ll.lnphi[2] - log(yy[2]) - ww.lnphi[2]
            ]
        end

        rp, rm = residual(u + du, v), residual(u - du, v)
        sp, sm = residual(u, v + dv), residual(u, v - dv)
        rp === nothing || rm === nothing || sp === nothing || sm === nothing && break

        j11 = (rp[1] - rm[1]) / (2du)
        j21 = (rp[2] - rm[2]) / (2du)
        j12 = (sp[1] - sm[1]) / (2dv)
        j22 = (sp[2] - sm[2]) / (2dv)
        det = j11 * j22 - j12 * j21
        isfinite(det) && abs(det) > 1e-14 || break

        su = (-r[1] * j22 + j12 * r[2]) / det
        sv = (j21 * r[1] - j11 * r[2]) / det
        accepted = false
        scale = 1.0

        for _ in 1:16
            un, vn = u + scale * su, v + scale * sv
            rr = residual(un, vn)
            if rr !== nothing && maximum(abs.(rr)) < maximum(abs.(r))
                u, v = un, vn
                accepted = true
                break
            end
            scale /= 2
        end
        accepted || break
    end

    if last === nothing
        return (
            P_Pa=exp(u), y_vapor=[_logistic(v), 1 - _logistic(v)],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message="bubble-point iteration did not converge"
        )
    end

    return (
        P_Pa=last.P,
        y_vapor=last.y,
        rho_liquid_mol_m3=last.l.rho,
        rho_vapor_mol_m3=last.w.rho,
        converged=false,
        message="bubble-point iteration did not converge"
    )
end

end