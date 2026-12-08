module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_M3 = 1.0e-30
const K_B = R / N_A

const ACOEF = [
    0.9105631445  0.6361281449   2.6861347891  -26.547362491   97.759208784  -159.59154087   91.297774084
   -0.3084016918  0.1860531159  -2.5030047259   21.419793629  -65.255885330    83.318680481  -33.746922930
   -0.0906148351  0.4527842806   0.5962700728   -1.7241829131  -4.1302112531    13.776631870   -8.6728470368
]

const BCOEF = [
     0.7240946941   2.2382791861  -4.0025849485  -21.003576815   26.855641363   206.55133841  -355.60235612
    -0.5755498075   0.6995095521   3.8925673390  -17.215471648  192.67226447  -161.82646165  -165.20769346
     0.0976883116  -0.2557574982  -9.1558561530   20.642075974  -38.804430052    93.626774077   -29.666905585
]

function _validate_inputs(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    mw = Float64.(collect(molar_mass_g_mol))
    kk = Float64.(kij)

    n = length(xx)
    n > 0 || throw(ArgumentError("composition must contain at least one component"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n-by-n matrix"))

    all(isfinite, xx) || throw(ArgumentError("composition contains nonfinite values"))
    all(xx .>= 0.0) || throw(ArgumentError("composition cannot contain negative values"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must be sum-normalized"))

    all(isfinite, mm) && all(mm .> 0.0) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, ss) && all(ss .> 0.0) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, ee) && all(ee .> 0.0) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))
    all(isfinite, mw) && all(mw .> 0.0) ||
        throw(ArgumentError("molar masses must be positive finite values"))
    all(isfinite, kk) || throw(ArgumentError("kij contains nonfinite values"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
            1.0 - kk[i, j] > 0.0 ||
                throw(ArgumentError("kij produces a nonpositive unlike-segment energy"))
        end
    end

    return (x=xx, m=mm, sigma=ss, eps=ee, mw=mw, kij=kk)
end

function _core(T, rho, x, m, sigma, epsK, kij)
    T > 0.0 || throw(DomainError(T, "temperature must be positive"))
    rho > 0.0 || throw(DomainError(rho, "molar density must be positive"))

    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsK ./ T))
    s = zeros(4)

    for i in 1:n
        s[1] += x[i] * m[i]
        s[2] += x[i] * m[i] * d[i]
        s[3] += x[i] * m[i] * d[i]^2
        s[4] += x[i] * m[i] * d[i]^3
    end

    rhoN = rho * N_A * ANGSTROM3_M3
    zeta = (pi / 6.0) .* rhoN .* s
    z0, z1, z2, z3 = zeta

    z3 < 0.7405 || throw(DomainError(z3, "packing fraction exceeds the physical limit"))

    om = 1.0 - z3
    zhs = z3 / om +
          3.0 * z1 * z2 / z0 / om^2 +
          (3.0 * z2^3 - z3 * z2^3) / z0 / om^3

    gii = zeros(n)
    rhodg = zeros(n)

    for i in 1:n
        h = d[i] / 2.0
        gii[i] = 1.0 / om + h * 3.0 * z2 / om^2 +
                  h^2 * 2.0 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                   h * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                   h^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    mbar = dot(x, m)
    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    eta = z3
    f1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta)^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    aa = zeros(7)
    bb = zeros(7)
    for q in 1:7
        aa[q] = ACOEF[1, q] +
                 (mbar - 1.0) / mbar * ACOEF[2, q] +
                 (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * ACOEF[3, q]
        bb[q] = BCOEF[1, q] +
                 (mbar - 1.0) / mbar * BCOEF[2, q] +
                 (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * BCOEF[3, q]
    end

    powers = [eta^q for q in 0:6]
    i1 = dot(aa, powers)
    i2 = dot(bb, powers)
    di1 = sum(aa[q + 1] * (q + 1.0) * eta^q for q in 0:6)
    di2 = sum(bb[q + 1] * (q + 1.0) * eta^q for q in 0:6)

    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsK[i] * epsK[j]) * (1.0 - kij[i, j])
        wij = x[i] * x[j] * m[i] * m[j] * sij^3
        e1 += wij * eij / T
        e2 += wij * (eij / T)^2
    end

    zdisp = -2.0 * pi * rhoN * di1 * e1 -
            pi * rhoN * mbar * (c1 * di2 + c2 * eta * i2) * e2

    ahs = (3.0 * z1 * z2 / om +
           z2^3 / z3 / om^2 +
           (z2^3 / z3^2 - z0) * log(om)) / z0
    ahc = mbar * ahs - sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)
    adisp = -2.0 * pi * rhoN * i1 * e1 -
            pi * rhoN * mbar * c1 * i2 * e2
    a = ahc + adisp

    z = 1.0 + zhc + zdisp
    p = z * R * T * rho

    return (P=p, Z=z, a=a, eta=eta, d=d, gii=gii, mbar=mbar)
end

function _density_roots(T, P, x, m, sigma, epsK, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsK ./ T))
    d3 = dot(x .* m, d .^ 3)
    rhoNmax = 6.0 / pi * 0.7395 / d3
    rhomax = rhoNmax / (N_A * ANGSTROM3_M3)

    lo = 1.0e-8
    hi = rhomax
    gridn = 360
    roots = Float64[]

    prevρ = lo
    prevf = NaN

    for q in 0:gridn
        ρ = exp(log(lo) + q / gridn * (log(hi) - log(lo)))
        f = try
            _core(T, ρ, x, m, sigma, epsK, kij).P - P
        catch
            NaN
        end

        if isfinite(f)
            if isfinite(prevf) && f * prevf < 0.0
                a = prevρ
                b = ρ
                fa = prevf
                for _ in 1:90
                    c = 0.5 * (a + b)
                    fc = try
                        _core(T, c, x, m, sigma, epsK, kij).P - P
                    catch
                        NaN
                    end
                    isfinite(fc) || break
                    if abs(fc) <= max(1.0e-8 * P, 1.0e-5)
                        a = c
                        b = c
                        break
                    elseif fa * fc <= 0.0
                        b = c
                    else
                        a = c
                        fa = fc
                    end
                end
                push!(roots, 0.5 * (a + b))
            elseif f == 0.0
                push!(roots, ρ)
            end
            prevρ = ρ
            prevf = f
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) / r > 1.0e-6 || continue
        push!(unique_roots, r)
    end

    return unique_roots
end

function _choose_root(roots, phase, T, P, x, m, sigma, epsK, kij)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = nothing
    bestg = Inf
    for ρ in roots
        c = try
            _core(T, ρ, x, m, sigma, epsK, kij)
        catch
            nothing
        end
        c === nothing && continue
        c.Z > 0.0 || continue
        gres = c.a + c.Z - 1.0 - log(c.Z)
        if gres < bestg
            bestg = gres
            best = ρ
        end
    end
    return best === nothing ? first(roots) : best
end

function _composition_mu(T, rho, x, m, sigma, epsK, kij)
    c = _core(T, rho, x, m, sigma, epsK, kij)
    n = length(x)
    n == 1 && return [c.a + c.Z - 1.0]

    da = zeros(n)
    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            ap = _core(T, rho, xp, m, sigma, epsK, kij).a
            am = _core(T, rho, xm, m, sigma, epsK, kij).a
            da[k] = (ap - am) / (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h
            ap = _core(T, rho, xp, m, sigma, epsK, kij).a
            da[k] = (ap - c.a) / h
        end
    end
    return c.a + c.Z - 1.0 .+ da .- dot(x, da)
end

function _temperature_derivative(T, rho, x, m, sigma, epsK, kij)
    h = 1.0e-4 * T
    ap = _core(T + h, rho, x, m, sigma, epsK, kij).a
    am = _core(T - h, rho, x, m, sigma, epsK, kij).a
    return (ap - am) / (2.0 * h)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    v = _validate_inputs(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, v.x, v.m, v.sigma, v.eps, v.kij)
    rho = _choose_root(roots, ph, T, P, v.x, v.m, v.sigma, v.eps, v.kij)

    rho === nothing && return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        lnphi=fill(NaN, length(v.x)), phi=fill(NaN, length(v.x)),
        converged=false
    )

    c = _core(T, rho, v.x, v.m, v.sigma, v.eps, v.kij)
    mu = _composition_mu(T, rho, v.x, v.m, v.sigma, v.eps, v.kij)
    lnphi = mu .- log(c.Z)
    dadt = _temperature_derivative(T, rho, v.x, v.m, v.sigma, v.eps, v.kij)

    ares = R * T * c.a
    hres = R * T * (-T * dadt + c.Z - 1.0)
    sres = R * (-c.a - T * dadt)
    mwkg = dot(v.x, v.mw) / 1000.0

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * mwkg,
        Z=c.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=true
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    v = _validate_inputs(x, m, sigma_A, epsilon_K, ones(length(m)), kij)
    c = _core(T, rho, v.x, v.m, v.sigma, v.eps, v.kij)

    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.a,
        converged=isfinite(c.P) && isfinite(c.Z)
    )
end

function _phase_values(T, P, x, m, sigma, epsK, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsK, kij)
    rho = _choose_root(roots, phase, T, P, x, m, sigma, epsK, kij)
    rho === nothing && return nothing
    c = _core(T, rho, x, m, sigma, epsK, kij)
    mu = _composition_mu(T, rho, x, m, sigma, epsK, kij)
    return (rho=rho, lnphi=mu .- log(c.Z))
end

function _pure_saturation(T, mi, si, ei)
    Tc = ei * (1.25 + 0.35 * max(mi - 1.0, 0.0))
    T >= Tc && return nothing
    Pc = 4.0e6
    guess = min(0.8 * Pc, 1.0e5 * exp(6.0 * (1.0 - T / Tc)))

    mm = [mi]
    ss = [si]
    ee = [ei]
    xx = [1.0]
    kk = zeros(1, 1)
    roots = _density_roots(T, guess, xx, mm, ss, ee, kk)

    if length(roots) >= 2
        rv, rl = first(roots), last(roots)
    else
        rv = max(guess / (R * T), 1.0e-4)
        d = si * (1.0 - 0.12 * exp(-3.0 * ei / T))
        rl = 0.35 * (6.0 / pi * 0.5 / (d^3)) / (N_A * ANGSTROM3_M3)
    end

    u = log(rv)
    w = log(rl)
    for _ in 1:80
        rv = exp(u)
        rl = exp(w)
        cv = try _core(T, rv, xx, mm, ss, ee, kk) catch; nothing end
        cl = try _core(T, rl, xx, mm, ss, ee, kk) catch; nothing end
        (cv === nothing || cl === nothing || cv.Z <= 0.0 || cl.Z <= 0.0) && break

        f = [
            log(cv.P / cl.P),
            log(rv / rl) + cv.a + cv.Z - 1.0 - (cl.a + cl.Z - 1.0)
        ]
        maximum(abs, f) < 1.0e-8 && return 0.5 * (cv.P + cl.P)

        h = 1.0e-4
        c1 = try _core(T, exp(u + h), xx, mm, ss, ee, kk) catch; nothing end
        c2 = try _core(T, exp(w + h), xx, mm, ss, ee, kk) catch; nothing end
        (c1 === nothing || c2 === nothing) && break
        j = zeros(2, 2)
        fp = [
            log(c1.P / cl.P),
            log(exp(u + h) / rl) + c1.a + c1.Z - 1.0 - (cl.a + cl.Z - 1.0)
        ]
        fq = [
            log(cv.P / c2.P),
            log(rv / exp(w + h)) + cv.a + cv.Z - 1.0 - (c2.a + c2.Z - 1.0)
        ]
        j[:, 1] = (fp .- f) ./ h
        j[:, 2] = (fq .- f) ./ h
        step = try j \ (-f) catch; break end
        u += clamp(step[1], -1.0, 1.0)
        w += clamp(step[2], -1.0, 1.0)
    end
    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    v = _validate_inputs(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(v.x) == 2 || throw(ArgumentError("bubble_point currently requires two components"))
    v.x[1] > 0.0 && v.x[2] > 0.0 ||
        throw(ArgumentError("bubble_point requires both liquid mole fractions to be positive"))

    ps = [ _pure_saturation(T, v.m[i], v.sigma[i], v.eps[i]) for i in 1:2 ]
    pguess = 1.0e5
    for i in 1:2
        ps[i] === nothing || (pguess += v.x[i] * ps[i])
    end
    pguess = max(pguess, 1.0e3)
    y = copy(v.x)

    best = nothing
    for _ in 1:100
        l = _phase_values(T, pguess, v.x, v.m, v.sigma, v.eps, v.kij, "liquid")
        q = _phase_values(T, pguess, y, v.m, v.sigma, v.eps, v.kij, "vapor")
        (l === nothing || q === nothing) && break

        logK = l.lnphi .- q.lnphi
        sy = sum(v.x .* exp.(logK))
        ynew = v.x .* exp.(logK) ./ sy
        pnew = pguess * sy

        if maximum(abs, log.(ynew) .- log.(y)) < 1.0e-8 &&
           abs(log(pnew / pguess)) < 1.0e-8
            best = (p=pnew, y=ynew)
            break
        end
        y = 0.5 .* y .+ 0.5 .* ynew
        pguess = exp(0.5 * log(pguess) + 0.5 * log(pnew))
    end

    best === nothing && (best = (p=pguess, y=y))

    u = log(best.p)
    w = log(best.y[1] / best.y[2])
    converged = false

    for _ in 1:60
        y1 = 1.0 / (1.0 + exp(-w))
        y = [y1, 1.0 - y1]
        l = _phase_values(T, exp(u), v.x, v.m, v.sigma, v.eps, v.kij, "liquid")
        q = _phase_values(T, exp(u), y, v.m, v.sigma, v.eps, v.kij, "vapor")
        (l === nothing || q === nothing) && break

        f = v.x .* 0.0
        f[1] = log(v.x[1]) + l.lnphi[1] - log(y[1]) - q.lnphi[1]
        f[2] = log(v.x[2]) + l.lnphi[2] - log(y[2]) - q.lnphi[2]
        maximum(abs, f) < 1.0e-7 && (converged = true; break)

        h = 1.0e-4
        function residual(uu, ww)
            yy1 = 1.0 / (1.0 + exp(-ww))
            yy = [yy1, 1.0 - yy1]
            ll = _phase_values(T, exp(uu), v.x, v.m, v.sigma, v.eps, v.kij, "liquid")
            qq = _phase_values(T, exp(uu), yy, v.m, v.sigma, v.eps, v.kij, "vapor")
            (ll === nothing || qq === nothing) && return nothing
            return [
                log(v.x[1]) + ll.lnphi[1] - log(yy[1]) - qq.lnphi[1],
                log(v.x[2]) + ll.lnphi[2] - log(yy[2]) - qq.lnphi[2]
            ]
        end

        fu = residual(u + h, w)
        fw = residual(u, w + h)
        (fu === nothing || fw === nothing) && break
        J = hcat((fu .- f) ./ h, (fw .- f) ./ h)
        step = try J \ (-f) catch; break end
        u += clamp(step[1], -1.0, 1.0)
        w += clamp(step[2], -1.0, 1.0)
    end

    P = exp(u)
    y1 = 1.0 / (1.0 + exp(-w))
    y = [y1, 1.0 - y1]
    l = _phase_values(T, P, v.x, v.m, v.sigma, v.eps, v.kij, "liquid")
    q = _phase_values(T, P, y, v.m, v.sigma, v.eps, v.kij, "vapor")

    if l === nothing || q === nothing
        return (
            P_Pa=P,
            y_vapor=y,
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    return (
        P_Pa=P,
        y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=l.rho,
        rho_vapor_mol_m3=q.rho,
        converged=converged
    )
end

end