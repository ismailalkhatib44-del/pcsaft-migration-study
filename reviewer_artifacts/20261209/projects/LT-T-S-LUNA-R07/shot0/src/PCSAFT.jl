module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const BAR = 1.0e5
const PI = π

const A0 = [
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
]
const A1 = [
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
]
const A2 = [
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
]
const B0 = [
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
]
const B1 = [
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
]
const B2 = [
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
]

function _inputs(x, m, sigma, eps, mass, kij)
    n = length(x)
    n > 0 || throw(ArgumentError("the composition must not be empty"))
    length(m) == n || throw(ArgumentError("m and x must have equal lengths"))
    length(sigma) == n || throw(ArgumentError("sigma_A and x must have equal lengths"))
    length(eps) == n || throw(ArgumentError("epsilon_K and x must have equal lengths"))
    length(mass) == n || throw(ArgumentError("molar_mass_g_mol and x must have equal lengths"))
    ndims(kij) == 2 || throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have dimensions length(x) × length(x)"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(eps)
    mw = Float64.(mass)
    kk = Float64.(kij)

    all(isfinite, xx) || throw(ArgumentError("composition contains non-finite values"))
    all(v -> v >= 0.0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("the composition sum must be positive"))
    xx ./= sx

    all(isfinite, mm) && all(>(0.0), mm) || throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, ss) && all(>(0.0), ss) || throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, ee) && all(>(0.0), ee) || throw(ArgumentError("epsilon_K must contain positive finite values"))
    all(isfinite, mw) && all(>(0.0), mw) || throw(ArgumentError("molar masses must be positive finite values"))
    all(isfinite, kk) || throw(ArgumentError("kij contains non-finite values"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            scale = max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xx, mm, ss, ee, mw, kk
end

function _base(T, rho, x, m, sigma, eps, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    n = length(x)
    mb = sum(x .* m)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
    rhoN = rho / NA * 1.0e-30
    zeta = (PI / 6.0) .* rhoN .* [
        sum(x .* m),
        sum(x .* m .* d),
        sum(x .* m .* d.^2),
        sum(x .* m .* d.^3)
    ]
    eta = zeta[4]

    eta < 0.999999 ||
        throw(ArgumentError("packing fraction is outside the fluid range"))

    z0, z1, z2, z3 = zeta
    om = 1.0 - z3

    zhs = z3 / om +
          3.0 * z1 * z2 / z0 / om^2 +
          (3.0 * z2^3 - z3 * z2^3) / z0 / om^3

    gii = similar(d)
    rhodg = similar(d)
    for i in 1:n
        di = d[i] / 2.0
        gii[i] = 1.0 / om +
                 di * 3.0 * z2 / om^2 +
                 di^2 * 2.0 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                   di * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                   di^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    zhc = mb * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) / gii[i] * rhodg[i]
    end

    f1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + mb * f1 + (1.0 - mb) * f2)

    ai = A0 .+ ((mb - 1.0) / mb) .* A1 .+
         (((mb - 1.0) / mb) * ((mb - 2.0) / mb)) .* A2
    bi = B0 .+ ((mb - 1.0) / mb) .* B1 .+
         (((mb - 1.0) / mb) * ((mb - 2.0) / mb)) .* B2

    i1 = sum(ai[k + 1] * eta^k for k in 0:6)
    i2 = sum(bi[k + 1] * eta^k for k in 0:6)
    di1 = sum(ai[k + 1] * (k + 1.0) * eta^k for k in 0:6)
    di2 = sum(bi[k + 1] * (k + 1.0) * eta^k for k in 0:6)

    c2 = -c1^2 * (
        mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mb) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    sij = Matrix{Float64}(undef, n, n)
    eij = Matrix{Float64}(undef, n, n)
    moment1 = 0.0
    moment2 = 0.0

    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        eij[i, j] = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        moment1 += weight * eij[i, j] / T
        moment2 += weight * (eij[i, j] / T)^2
    end

    zdisp = -2.0 * PI * rhoN * di1 * moment1 -
            PI * rhoN * mb * (c1 * di2 + c2 * eta * i2) * moment2

    ahs = (3.0 * z1 * z2 / om +
           z2^3 / z3 / om^2 +
           (z2^3 / z3^2 - z0) * log(om)) / z0

    ahc = mb * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * PI * rhoN * i1 * moment1 -
            PI * rhoN * mb * c1 * i2 * moment2

    a = ahc + adisp
    z = 1.0 + zhc + zdisp
    p = rho * R * T * z

    return (
        a = a,
        Z = z,
        P = p,
        eta = eta,
        rhoN = rhoN,
        d = d,
        mb = mb
    )
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    mb = sum(x .* m)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
    denom = sum(x .* m .* d.^3)
    rhoN = 6.0 * eta / (PI * denom)
    rho = rhoN * NA * 1.0e30
    return _base(T, rho, x, m, sigma, eps, kij).P
end

function _roots(T, P, x, m, sigma, eps, kij)
    grid = 10.0 .^ range(-18.0, log10(0.7404), length=700)
    roots = Float64[]
    previous_eta = grid[1]
    previous_f = _pressure_eta(T, previous_eta, x, m, sigma, eps, kij) - P

    for eta in grid[2:end]
        current_f = _pressure_eta(T, eta, x, m, sigma, eps, kij) - P
        if isfinite(previous_f) && isfinite(current_f)
            if current_f == 0.0
                push!(roots, eta)
            elseif previous_f == 0.0
                push!(roots, previous_eta)
            elseif signbit(previous_f) != signbit(current_f)
                lo, hi = previous_eta, eta
                flo = previous_f
                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    fm = _pressure_eta(T, mid, x, m, sigma, eps, kij) - P
                    if abs(fm) < max(1.0e-8 * P, 1.0e-5)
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
        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-6 * max(r, 1.0e-12) || continue
        push!(unique_roots, r)
    end
    return unique_roots
end

function _failure(n)
    ln = fill(NaN, n)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = ln,
        phi = exp.(ln),
        converged = false
    )
end

function _lnphi(T, rho, x, m, sigma, eps, kij, a, z)
    n = length(x)
    derivatives = zeros(n)

    for k in 1:n
        h = max(1.0e-8, min(1.0e-5, 0.1 * max(x[k], 1.0e-6)))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        derivatives[k] = (
            _base(T, rho, xp, m, sigma, eps, kij).a -
            _base(T, rho, xm, m, sigma, eps, kij).a
        ) / (2.0 * h)
    end

    mu = a .+ (z - 1.0) .+ derivatives .- sum(x .* derivatives)
    lnphi = mu .- log(z)
    return lnphi
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    P > 0.0 || throw(ArgumentError("P_Pa must be positive"))

    xx, mm, ss, ee, mw, kk = _inputs(
        x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )
    n = length(xx)
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, xx, mm, ss, ee, kk)
    isempty(roots) && return _failure(n)

    chosen = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        scores = Float64[]
        for eta in roots
            mb = sum(xx .* mm)
            d = ss .* (1.0 .- 0.12 .* exp.(-3.0 .* ee ./ T))
            rhoN = 6.0 * eta / (PI * sum(xx .* mm .* d.^3))
            rho = rhoN * NA * 1.0e30
            q = _base(T, rho, xx, mm, ss, ee, kk)
            push!(scores, log(rhoN) + q.a + q.Z - 1.0 - log(q.Z))
        end
        roots[argmin(scores)]
    end

    d = ss .* (1.0 .- 0.12 .* exp.(-3.0 .* ee ./ T))
    rhoN = 6.0 * chosen / (PI * sum(xx .* mm .* d.^3))
    rho = rhoN * NA * 1.0e30
    q = _base(T, rho, xx, mm, ss, ee, kk)

    dt = T * 1.0e-4
    qp = _base(T + dt, rho, xx, mm, ss, ee, kk)
    qm = _base(T - dt, rho, xx, mm, ss, ee, kk)
    dadT = (qp.a - qm.a) / (2.0 * dt)

    Ares = R * T * q.a
    Hres = R * T * (-T * dadT + q.Z - 1.0)
    Sres = -R * (q.a + T * dadT)
    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk, q.a, q.Z)

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * sum(xx .* mw) / 1000.0,
        Z = q.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        converged = true,
        eta = chosen,
        phase = ph
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                           kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    rho > 0.0 || throw(ArgumentError("rho_mol_m3 must be positive"))

    xx, mm, ss, ee, mw, kk = _inputs(
        x, m, sigma_A, epsilon_K, ones(length(x)), kij
    )
    q = _base(T, rho, xx, mm, ss, ee, kk)

    return (
        P_Pa = q.P,
        Z = q.Z,
        Ares_J_mol = R * T * q.a,
        converged = isfinite(q.P) && isfinite(q.Z)
    )
end

function _logit(y)
    log(y / (1.0 - y))
end

function _logistic(v)
    if v >= 0.0
        e = exp(-v)
        return 1.0 / (1.0 + e)
    else
        e = exp(v)
        return e / (1.0 + e)
    end
end

function _bubble_residual(T, P, y1, x, m, sigma, eps, mass, kij)
    y = [y1, 1.0 - y1]
    sl = evaluate_state(T, P, x, m, sigma, eps, mass, kij, "liquid")
    sv = evaluate_state(T, P, y, m, sigma, eps, mass, kij, "vapor")
    sl.converged && sv.converged || return nothing

    r = [
        log(x[1]) + sl.lnphi[1] - log(y[1]) - sv.lnphi[1],
        log(x[2]) + sl.lnphi[2] - log(y[2]) - sv.lnphi[2]
    ]
    return r, sl, sv
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))

    xx, mm, ss, ee, mw, kk = _inputs(
        x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )
    length(xx) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    0.0 < xx[1] < 1.0 ||
        throw(ArgumentError("bubble_point requires an interior liquid composition"))

    P = 1.0e5
    v = _logit(clamp(xx[1], 1.0e-8, 1.0 - 1.0e-8))
    best = nothing

    for _ in 1:60
        y1 = _logistic(v)
        ev = _bubble_residual(T, P, y1, xx, mm, ss, ee, mw, kk)
        ev === nothing && break
        r, sl, sv = ev
        nr = maximum(abs.(r))
        best = (P, y1, sl, sv, nr)
        nr < 1.0e-7 && return (
            P_Pa = P,
            y_vapor = [y1, 1.0 - y1],
            rho_liquid_mol_m3 = sl.rho_mol_m3,
            rho_vapor_mol_m3 = sv.rho_mol_m3,
            converged = true
        )

        h = 1.0e-4
        e1 = _bubble_residual(T, exp(log(P) + h), y1, xx, mm, ss, ee, mw, kk)
        e2 = _bubble_residual(T, P, _logistic(v + h), xx, mm, ss, ee, mw, kk)
        (e1 === nothing || e2 === nothing) && break

        j11 = (e1[1][1] - r[1]) / h
        j21 = (e1[1][2] - r[2]) / h
        j12 = (e2[1][1] - r[1]) / h
        j22 = (e2[1][2] - r[2]) / h
        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || break

        dlogp = (-r[1] * j22 + j12 * r[2]) / det
        dv = (-j11 * r[2] + r[1] * j21) / det
        dlogp = clamp(dlogp, -2.0, 2.0)
        dv = clamp(dv, -2.0, 2.0)

        accepted = false
        for damping in (1.0, 0.5, 0.25, 0.1)
            trialP = clamp(P * exp(damping * dlogp), 1.0e-2, 1.0e10)
            trialv = clamp(v + damping * dv, -25.0, 25.0)
            trial = _bubble_residual(
                T, trialP, _logistic(trialv), xx, mm, ss, ee, mw, kk
            )
            if trial !== nothing && maximum(abs.(trial[1])) < nr
                P = trialP
                v = trialv
                accepted = true
                break
            end
        end
        accepted || break
    end

    function fixed_y(p)
        y = copy(xx)
        for _ in 1:40
            sl = evaluate_state(T, p, xx, mm, ss, ee, mw, kk, "liquid")
            sv = evaluate_state(T, p, y, mm, ss, ee, mw, kk, "vapor")
            sl.converged && sv.converged || return nothing
            kval = exp.(sl.lnphi .- sv.lnphi)
            raw = xx .* kval
            yn = raw ./ sum(raw)
            maximum(abs.(yn .- y)) < 1.0e-8 &&
                return log(sum(raw)), yn, sl, sv
            y = yn
        end
        sl = evaluate_state(T, p, xx, mm, ss, ee, mw, kk, "liquid")
        sv = evaluate_state(T, p, y, mm, ss, ee, mw, kk, "vapor")
        sl.converged && sv.converged || return nothing
        raw = xx .* exp.(sl.lnphi .- sv.lnphi)
        return log(sum(raw)), raw ./ sum(raw), sl, sv
    end

    logs = range(log(1.0e2), log(1.0e9), length=80)
    previous = nothing
    for lp in logs
        current = fixed_y(exp(lp))
        current === nothing && continue
        if previous !== nothing && signbit(previous[2][1]) != signbit(current[1])
            lo, hi = previous[1], lp
            answer = current
            for _ in 1:60
                mid = 0.5 * (lo + hi)
                emid = fixed_y(exp(mid))
                emid === nothing && break
                answer = emid
                if signbit(previous[2][1]) != signbit(emid[1])
                    hi = mid
                else
                    lo = mid
                    previous = (mid, emid)
                end
            end
            pfinal = exp(0.5 * (lo + hi))
            final = fixed_y(pfinal)
            final === nothing && return (
                P_Pa = NaN,
                y_vapor = [NaN, NaN],
                rho_liquid_mol_m3 = NaN,
                rho_vapor_mol_m3 = NaN,
                converged = false
            )
            return (
                P_Pa = pfinal,
                y_vapor = final[2],
                rho_liquid_mol_m3 = final[3].rho_mol_m3,
                rho_vapor_mol_m3 = final[4].rho_mol_m3,
                converged = abs(final[1]) < 1.0e-6
            )
        end
        previous = (lp, current)
    end

    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

end