module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.0221413e23

const ACOEFF = [
    0.9105631445  -0.3084016918  -0.0906148351
    0.6361281449   0.1860531159   0.4527842806
    2.6861347891  -2.5030047259   0.5962700728
  -26.547362491   21.419793629  -1.7241829131
   97.759208784  -65.255885330  -4.1302112531
 -159.59154087    83.318680481  13.776631870
   91.297774084  -33.746922930  -8.6728470368
]

const BCOEFF = [
    0.7240946941  -0.5755498075   0.0976883116
    2.2382791861   0.6995095521  -0.2557574982
   -4.0025849485   3.8925673390  -9.1558561530
  -21.003576815  -17.215471648  20.642075974
   26.855641363  192.67226447  -38.804430052
  206.55133841  -161.82646165   93.626774077
 -355.60235612  -165.20769346  -29.666905585
]

function _phase(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return p
end

function _inputs(x, m, sigma, epsilon, masses, kij)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    wv = Float64.(collect(masses))
    n = length(xv)

    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(wv) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, xv) && all(isfinite, mv) && all(isfinite, sv) &&
    all(isfinite, ev) && all(isfinite, wv) ||
        throw(ArgumentError("all inputs must be finite"))

    all(xv .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("mole fractions must have a positive sum"))
    xv ./= sx

    all(mv .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(sv .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ev .> 0.0) || throw(ArgumentError("epsilon_K values must be positive"))
    all(wv .> 0.0) || throw(ArgumentError("molar masses must be positive"))

    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(kv[i, j] - kv[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return xv, mv, sv, ev, wv, kv
end

function _residual(T, rho, x, m, sigma, epsilon, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    n = length(x)
    mbar = sum(x .* m)
    mbar > 0.0 || throw(ArgumentError("mean segment number must be positive"))

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    rho_num = rho * AVOGADRO * 1e-30
    z0 = (pi / 6.0) * rho_num * sum(x .* m)
    z1 = (pi / 6.0) * rho_num * sum(x .* m .* d)
    z2 = (pi / 6.0) * rho_num * sum(x .* m .* d.^2)
    z3 = (pi / 6.0) * rho_num * sum(x .* m .* d.^3)

    0.0 < z3 < 0.7405 ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    q = 1.0 - z3
    zhs = z3 / q +
          3.0 * z1 * z2 / (z0 * q^2) +
          z2^3 * (3.0 - z3) / (z0 * q^3)

    gii = zeros(n)
    rhodg = zeros(n)
    for i in 1:n
        dij = d[i] / 2.0
        gii[i] = 1.0 / q +
                 dij * 3.0 * z2 / q^2 +
                 dij^2 * 2.0 * z2^2 / q^3
        rhodg[i] = z3 / q^2 +
                   dij * (3.0 * z2 / q^2 + 6.0 * z2 * z3 / q^3) +
                   dij^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * z3 / q^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    eta = z3
    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    )

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    ai = ACOEFF[:, 1] .+
         ((mbar - 1.0) / mbar) .* ACOEFF[:, 2] .+
         ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* ACOEFF[:, 3]
    bi = BCOEFF[:, 1] .+
         ((mbar - 1.0) / mbar) .* BCOEFF[:, 2] .+
         ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* BCOEFF[:, 3]

    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0
    for j in 0:6
        p = eta^j
        i1 += ai[j + 1] * p
        i2 += bi[j + 1] * p
        di1 += ai[j + 1] * (j + 1.0) * p
        di2 += bi[j + 1] * (j + 1.0) * p
    end

    m2es3 = 0.0
    m2e2s3 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        m2es3 += x[i] * x[j] * m[i] * m[j] * (eij / T) * sij^3
        m2e2s3 += x[i] * x[j] * m[i] * m[j] * (eij / T)^2 * sij^3
    end

    zdisp = -2.0 * pi * rho_num * di1 * m2es3 -
            pi * rho_num * mbar * (c1 * di2 + c2 * eta * i2) * m2e2s3

    ahs = (
        3.0 * z1 * z2 / (1.0 - z3) +
        z2^3 / (z3 * (1.0 - z3)^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho_num * i1 * m2es3 -
            pi * rho_num * mbar * c1 * i2 * m2e2s3

    a = ahc + adisp
    z = 1.0 + zhc + zdisp
    return (a=a, Z=z, eta=eta, rho_num=rho_num, d=d)
end

function _at_eta(T, eta, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    denom = sum(x .* m .* d.^3)
    rho_num = 6.0 * eta / (pi * denom)
    rho = rho_num / (AVOGADRO * 1e-30)
    q = _residual(T, rho, x, m, sigma, epsilon, kij)
    return rho, q.Z * R * T * rho, q
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = Float64[]
    append!(grid, [10.0^(-12.0 + 12.0 * i / 180.0) for i in 0:180])
    append!(grid, collect(range(1e-8, 0.7404, length=420)))
    sort!(unique!(grid))

    vals = fill(NaN, length(grid))
    for i in eachindex(grid)
        try
            vals[i] = _at_eta(T, grid[i], x, m, sigma, epsilon, kij)[2] - P
        catch
        end
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        a = vals[i]
        b = vals[i + 1]
        isfinite(a) && isfinite(b) || continue
        if a == 0.0
            push!(roots, grid[i])
        elseif a * b < 0.0
            lo, hi = grid[i], grid[i + 1]
            flo = a
            for _ in 1:90
                mid = 0.5 * (lo + hi)
                fm = try
                    _at_eta(T, mid, x, m, sigma, epsilon, kij)[2] - P
                catch
                    NaN
                end
                isfinite(fm) || break
                if abs(fm) < max(1e-6, 1e-11 * P) ||
                   hi - lo < 1e-12 * max(1.0, mid)
                    lo = mid
                    hi = mid
                    break
                end
                if flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, 0.5 * (lo + hi))
        end
    end
    sort!(unique!(roots))
    return roots
end

function _mu_res(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    mu = zeros(n)
    if n == 1
        mu[1] = base.a + base.Z - 1.0
        return mu
    end

    for k in 1:n
        h = min(1e-5, max(1e-8, 1e-4 * max(abs(x[k]), 1e-3)))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        if x[k] >= h
            xm[k] -= h
            ap = _residual(T, rho, xp, m, sigma, epsilon, kij).a
            am = _residual(T, rho, xm, m, sigma, epsilon, kij).a
            da = (ap - am) / (2.0 * h)
        else
            ap = _residual(T, rho, xp, m, sigma, epsilon, kij).a
            da = (ap - base.a) / h
        end
        mu[k] = da
    end

    weighted = sum(x .* mu)
    return base.a .+ (base.Z - 1.0) .+ mu .- weighted
end

function _state_internal(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    idx = if phase == "vapor"
        firstindex(roots)
    elseif phase == "liquid"
        lastindex(roots)
    else
        best = firstindex(roots)
        bestg = Inf
        for i in eachindex(roots)
            rho, _, q = _at_eta(T, roots[i], x, m, sigma, epsilon, kij)
            g = q.a + q.Z - 1.0 - log(q.Z)
            if isfinite(g) && g < bestg
                best = i
                bestg = g
            end
        end
        best
    end

    rho, _, base = _at_eta(T, roots[idx], x, m, sigma, epsilon, kij)
    mu = _mu_res(T, rho, x, m, sigma, epsilon, kij, base)
    lnphi = mu .- log(base.Z)

    dt = max(1e-3, 1e-4 * T)
    am = _residual(T - dt, rho, x, m, sigma, epsilon, kij).a
    ap = _residual(T + dt, rho, x, m, sigma, epsilon, kij).a
    daT = (ap - am) / (2.0 * dt)

    hres = R * T * (-T * daT + base.Z - 1.0)
    sres = R * (-T * daT - base.a)

    return (
        rho_mol_m3=rho,
        Z=base.Z,
        Ares_J_mol=R * T * base.a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        eta=base.eta,
        a=base.a,
        d=base.d,
        converged=true
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    P > 0.0 || throw(ArgumentError("P_Pa must be positive"))
    ph = _phase(phase)
    xv, mv, sv, ev, masses, kv = _inputs(x, m, sigma_A, epsilon_K,
                                           molar_mass_g_mol, kij)

    result = _state_internal(T, P, xv, mv, sv, ev, kv, ph)
    if result === nothing
        n = length(xv)
        return (
            rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            converged=false, phase=ph
        )
    end

    mbar_mass = sum(xv .* masses)
    return merge(result, (
        rho_kg_m3=result.rho_mol_m3 * mbar_mass / 1000.0,
        phase=ph
    ))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    rho > 0.0 || throw(ArgumentError("rho_mol_m3 must be positive"))

    xv, mv, sv, ev, _, kv = _inputs(x, m, sigma_A, epsilon_K,
                                     ones(length(collect(x))), kij)
    q = _residual(T, rho, xv, mv, sv, ev, kv)
    return (
        P_Pa=q.Z * R * T * rho,
        Z=q.Z,
        Ares_J_mol=R * T * q.a,
        converged=isfinite(q.Z) && isfinite(q.a)
    )
end

function _logistic(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    else
        ev = exp(v)
        return ev / (1.0 + ev)
    end
end

function _bubble_attempt(T, xl, m, sigma, epsilon, masses, kij, p0)
    x1 = xl[1]
    u = log(p0)
    v = log(x1 / (1.0 - x1))

    function residuals(uu, vv)
        P = exp(uu)
        y1 = clamp(_logistic(vv), 1e-12, 1.0 - 1e-12)
        y = [y1, 1.0 - y1]
        l = _state_internal(T, P, xl, m, sigma, epsilon, kij, "liquid")
        g = _state_internal(T, P, y,  m, sigma, epsilon, kij, "vapor")
        (l === nothing || g === nothing) && return nothing
        f1 = log(xl[1]) + l.lnphi[1] - log(y[1]) - g.lnphi[1]
        f2 = log(xl[2]) + l.lnphi[2] - log(y[2]) - g.lnphi[2]
        return f1, f2, l, g, y
    end

    for _ in 1:70
        r = residuals(u, v)
        r === nothing && return nothing
        f1, f2, liquid, vapor, y = r
        max(abs(f1), abs(f2)) < 1e-8 &&
            return (P_Pa=exp(u), y_vapor=y,
                    rho_liquid_mol_m3=liquid.rho_mol_m3,
                    rho_vapor_mol_m3=vapor.rho_mol_m3,
                    converged=true)

        h = 1e-4
        rp = residuals(u + h, v)
        rm = residuals(u - h, v)
        ryp = residuals(u, v + h)
        rym = residuals(u, v - h)
        (rp === nothing || rm === nothing || ryp === nothing || rym === nothing) &&
            return nothing

        j11 = (rp[1] - rm[1]) / (2.0 * h)
        j21 = (rp[2] - rm[2]) / (2.0 * h)
        j12 = (ryp[1] - rym[1]) / (2.0 * h)
        j22 = (ryp[2] - rym[2]) / (2.0 * h)
        det = j11 * j22 - j12 * j21
        abs(det) > 1e-14 || return nothing

        du = (-f1 * j22 + j12 * f2) / det
        dv = (j21 * f1 - j11 * f2) / det
        du = clamp(du, -2.0, 2.0)
        dv = clamp(dv, -2.0, 2.0)

        accepted = false
        scale = 1.0
        oldnorm = max(abs(f1), abs(f2))
        for _ in 1:12
            trial = residuals(u + scale * du, v + scale * dv)
            if trial !== nothing &&
               max(abs(trial[1]), abs(trial[2])) < oldnorm
                u += scale * du
                v += scale * dv
                accepted = true
                break
            end
            scale *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    xl, mv, sv, ev, masses, kv = _inputs(x_liquid, m, sigma_A, epsilon_K,
                                           molar_mass_g_mol, kij)
    length(xl) == 2 || throw(ArgumentError("bubble_point requires two components"))
    0.0 < xl[1] < 1.0 ||
        throw(ArgumentError("bubble_point requires both liquid components to be present"))

    for p0 in (1e5, 1e4, 1e6, 1e7)
        result = _bubble_attempt(T, xl, mv, sv, ev, masses, kv, p0)
        result !== nothing && return result
    end

    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

end