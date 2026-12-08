module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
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
    ndims(kij) == 2 || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be length(x) by length(x)"))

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

    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, ee) && all(v -> v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))
    all(isfinite, mw) && all(v -> v > 0.0, mw) ||
        throw(ArgumentError("molar masses must contain positive finite values"))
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
    mbar = sum(x .* m)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))

    # mol/m^3 -> molecules/angstrom^3
    rhoN = rho * NA / ANGSTROM3_PER_M3

    zeta = (PI / 6.0) .* rhoN .* [
        sum(x .* m),
        sum(x .* m .* d),
        sum(x .* m .* d.^2),
        sum(x .* m .* d.^3)
    ]

    z0, z1, z2, z3 = zeta
    z3 < 0.999999 || throw(ArgumentError("packing fraction is outside the fluid range"))
    z0 > 0.0 || throw(ArgumentError("invalid segment density"))

    om = 1.0 - z3

    zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = similar(d)
    rhodg = similar(d)

    for i in 1:n
        dij = d[i] / 2.0
        gii[i] = 1.0 / om +
                 3.0 * dij * z2 / om^2 +
                 2.0 * dij^2 * z2^2 / om^3

        rhodg[i] = z3 / om^2 +
                   dij * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                   dij^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    f1 = (8.0 * z3 - 2.0 * z3^2) / (1.0 - z3)^4
    f2 = (20.0 * z3 - 27.0 * z3^2 + 12.0 * z3^3 - 2.0 * z3^4) /
         ((1.0 - z3) * (2.0 - z3))^2

    c1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    ai = A0 .+ ((mbar - 1.0) / mbar) .* A1 .+
         (((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar)) .* A2
    bi = B0 .+ ((mbar - 1.0) / mbar) .* B1 .+
         (((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar)) .* B2

    i1 = sum(ai[k + 1] * z3^k for k in 0:6)
    i2 = sum(bi[k + 1] * z3^k for k in 0:6)
    di1 = sum(ai[k + 1] * (k + 1.0) * z3^k for k in 0:6)
    di2 = sum(bi[k + 1] * (k + 1.0) * z3^k for k in 0:6)

    c2 = -c1^2 * (
        mbar * (-4.0 * z3^2 + 20.0 * z3 + 8.0) / (1.0 - z3)^5 +
        (1.0 - mbar) * (2.0 * z3^3 + 12.0 * z3^2 - 48.0 * z3 + 40.0) /
        ((1.0 - z3) * (2.0 - z3))^3
    )

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    moment1 = 0.0
    moment2 = 0.0

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j])

        w = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        moment1 += w * epsilonij[i, j] / T
        moment2 += w * (epsilonij[i, j] / T)^2
    end

    zdisp = -2.0 * PI * rhoN * di1 * moment1 -
            PI * rhoN * mbar * (c1 * di2 + c2 * z3 * i2) * moment2

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * PI * rhoN * i1 * moment1 -
            PI * rhoN * mbar * c1 * i2 * moment2

    a = ahc + adisp
    z = 1.0 + zhc + zdisp
    p = rho * R * T * z

    return (
        a = a,
        Z = z,
        P = p,
        eta = z3,
        rhoN = rhoN,
        d = d,
        mbar = mbar
    )
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    eta > 0.0 || throw(ArgumentError("packing fraction must be positive"))

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
    denom = sum(x .* m .* d.^3)
    denom > 0.0 || throw(ArgumentError("invalid segment-volume moment"))

    rhoN = 6.0 * eta / (PI * denom)
    rho = rhoN * ANGSTROM3_PER_M3 / NA

    return _base(T, rho, x, m, sigma, eps, kij).P
end

function _bisect_pressure(T, P, lo, hi, x, m, sigma, eps, kij)
    flo = _pressure_eta(T, lo, x, m, sigma, eps, kij) - P

    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fm = _pressure_eta(T, mid, x, m, sigma, eps, kij) - P

        if abs(fm) <= max(1.0e-10 * P, 1.0e-7)
            return mid
        end

        if signbit(flo) != signbit(fm)
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end

    return 0.5 * (lo + hi)
end

function _roots(T, P, x, m, sigma, eps, kij)
    eta_min = 1.0e-12
    eta_max = 0.7404

    grid = 10.0 .^ range(log10(eta_min), log10(eta_max), length=900)
    roots = Float64[]

    previous_eta = grid[1]
    previous_f = _pressure_eta(T, previous_eta, x, m, sigma, eps, kij) - P

    for eta in grid[2:end]
        current_f = _pressure_eta(T, eta, x, m, sigma, eps, kij) - P

        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0.0
                push!(roots, previous_eta)
            elseif current_f == 0.0
                push!(roots, eta)
            elseif signbit(previous_f) != signbit(current_f)
                push!(roots, _bisect_pressure(
                    T, P, previous_eta, eta, x, m, sigma, eps, kij
                ))
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-6 * max(root, 1.0e-12)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _failure(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = nanvec,
        phi = nanvec,
        converged = false
    )
end

function _lnphi(T, rho, x, m, sigma, eps, kij, a, z)
    n = length(x)
    derivatives = zeros(n)

    for k in 1:n
        h = min(1.0e-5, max(1.0e-8, 1.0e-4 * max(x[k], 1.0)))
        xp = copy(x)
        xm = copy(x)

        if x[k] >= h
            xp[k] += h
            xm[k] -= h
            derivatives[k] = (
                _base(T, rho, xp, m, sigma, eps, kij).a -
                _base(T, rho, xm, m, sigma, eps, kij).a
            ) / (2.0 * h)
        else
            xp[k] += h
            derivatives[k] = (
                _base(T, rho, xp, m, sigma, eps, kij).a - a
            ) / h
        end
    end

    mu = a .+ (z - 1.0) .+ derivatives .- sum(x .* derivatives)
    return mu .- log(z)
end

function _temperature_derivative(T, rho, x, m, sigma, eps, kij)
    dt = max(1.0e-5, 1.0e-4 * T)

    if T > dt
        qp = _base(T + dt, rho, x, m, sigma, eps, kij)
        qm = _base(T - dt, rho, x, m, sigma, eps, kij)
        return (qp.a - qm.a) / (2.0 * dt)
    else
        q0 = _base(T, rho, x, m, sigma, eps, kij)
        qp = _base(T + dt, rho, x, m, sigma, eps, kij)
        return (qp.a - q0) / dt
    end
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

    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, xx, mm, ss, ee, kk)
    isempty(roots) && return _failure(length(xx))

    chosen = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        scores = Float64[]
        valid_roots = Float64[]

        for eta in roots
            d = ss .* (1.0 .- 0.12 .* exp.(-3.0 .* ee ./ T))
            rhoN = 6.0 * eta / (PI * sum(xx .* mm .* d.^3))
            rho = rhoN * ANGSTROM3_PER_M3 / NA
            q = _base(T, rho, xx, mm, ss, ee, kk)

            if q.Z > 0.0 && isfinite(q.Z)
                push!(valid_roots, eta)
                push!(scores, q.a + q.Z - 1.0 - log(q.Z))
            end
        end

        isempty(valid_roots) && return _failure(length(xx))
        valid_roots[argmin(scores)]
    end

    d = ss .* (1.0 .- 0.12 .* exp.(-3.0 .* ee ./ T))
    rhoN = 6.0 * chosen / (PI * sum(xx .* mm .* d.^3))
    rho = rhoN * ANGSTROM3_PER_M3 / NA

    q = _base(T, rho, xx, mm, ss, ee, kk)
    q.Z > 0.0 || return _failure(length(xx))

    dadT = _temperature_derivative(T, rho, xx, mm, ss, ee, kk)

    Ares = R * T * q.a
    Hres = R * T * (-T * dadT + q.Z - 1.0)
    Sres = -R * (q.a + T * dadT)

    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk, q.a, q.Z)
    phi = exp.(lnphi)

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * sum(xx .* mw) / 1000.0,
        Z = q.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        converged = true,
        eta = chosen,
        phase = ph
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    rho > 0.0 || throw(ArgumentError("rho_mol_m3 must be positive"))

    n = length(x)
    xx, mm, ss, ee, _, kk = _inputs(
        x, m, sigma_A, epsilon_K, ones(n), kij
    )

    q = _base(T, rho, xx, mm, ss, ee, kk)

    return (
        P_Pa = q.P,
        Z = q.Z,
        Ares_J_mol = R * T * q.a,
        converged = isfinite(q.P) && isfinite(q.Z)
    )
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
    sl.Z > 0.0 && sv.Z > 0.0 || return nothing

    residual = [
        log(x[1]) + sl.lnphi[1] - log(y[1]) - sv.lnphi[1],
        log(x[2]) + sl.lnphi[2] - log(y[2]) - sv.lnphi[2]
    ]

    return residual, sl, sv
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))

    xx, mm, ss, ee, mw, kk = _inputs(
        x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    0.0 < xx[1] < 1.0 ||
        throw(ArgumentError("bubble_point requires an interior liquid composition"))

    logP = log(1.0e5)
    v = log(xx[1] / (1.0 - xx[1]))

    for _ in 1:70
        P = exp(logP)
        y1 = _logistic(v)
        current = _bubble_residual(T, P, y1, xx, mm, ss, ee, mw, kk)

        current === nothing && break

        r, sl, sv = current
        normr = maximum(abs.(r))

        normr < 1.0e-7 && return (
            P_Pa = P,
            y_vapor = [y1, 1.0 - y1],
            rho_liquid_mol_m3 = sl.rho_mol_m3,
            rho_vapor_mol_m3 = sv.rho_mol_m3,
            converged = true
        )

        h = 1.0e-4
        ep = _bubble_residual(
            T, exp(logP + h), y1, xx, mm, ss, ee, mw, kk
        )
        ev = _bubble_residual(
            T, P, _logistic(v + h), xx, mm, ss, ee, mw, kk
        )

        (ep === nothing || ev === nothing) && break

        jp11 = (ep[1][1] - r[1]) / h
        jp21 = (ep[1][2] - r[2]) / h
        jv12 = (ev[1][1] - r[1]) / h
        jv22 = (ev[1][2] - r[2]) / h

        det = jp11 * jv22 - jv12 * jp21
        abs(det) > 1.0e-14 || break

        dlogP = (-r[1] * jv22 + jv12 * r[2]) / det
        dv = (-jp11 * r[2] + r[1] * jp21) / det

        dlogP = clamp(dlogP, -2.0, 2.0)
        dv = clamp(dv, -2.0, 2.0)

        accepted = false

        for damping in (1.0, 0.5, 0.25, 0.1)
            trial_logP = clamp(logP + damping * dlogP, log(1.0e-3), log(1.0e11))
            trial_v = clamp(v + damping * dv, -28.0, 28.0)

            trial = _bubble_residual(
                T, exp(trial_logP), _logistic(trial_v),
                xx, mm, ss, ee, mw, kk
            )

            if trial !== nothing &&
               maximum(abs.(trial[1])) < normr
                logP = trial_logP
                v = trial_v
                accepted = true
                break
            end
        end

        accepted || break
    end

    function fixed_y(p)
        y = copy(xx)

        for _ in 1:80
            sl = evaluate_state(T, p, xx, mm, ss, ee, mw, kk, "liquid")
            sv = evaluate_state(T, p, y, mm, ss, ee, mw, kk, "vapor")

            sl.converged && sv.converged || return nothing

            raw = xx .* exp.(sl.lnphi .- sv.lnphi)
            yn = raw ./ sum(raw)

            if maximum(abs.(yn .- y)) < 1.0e-9
                return log(sum(raw)), yn, sl, sv
            end

            y = yn
        end

        sl = evaluate_state(T, p, xx, mm, ss, ee, mw, kk, "liquid")
        sv = evaluate_state(T, p, y, mm, ss, ee, mw, kk, "vapor")
        sl.converged && sv.converged || return nothing

        raw = xx .* exp.(sl.lnphi .- sv.lnphi)
        return log(sum(raw)), raw ./ sum(raw), sl, sv
    end

    pressure_grid = exp.(range(log(1.0e2), log(1.0e10), length=100))
    previous = nothing

    for p in pressure_grid
        current = fixed_y(p)
        current === nothing && continue

        if previous !== nothing && signbit(previous[2]) != signbit(current[1])
            lo = previous[1]
            hi = p
            glo = previous[2]
            answer = current

            for _ in 1:80
                mid = sqrt(lo * hi)
                emid = fixed_y(mid)
                emid === nothing && break

                answer = emid

                if signbit(glo) != signbit(emid[1])
                    hi = mid
                else
                    lo = mid
                    glo = emid[1]
                end
            end

            finalP = sqrt(lo * hi)
            final = fixed_y(finalP)

            final === nothing && return (
                P_Pa = NaN,
                y_vapor = [NaN, NaN],
                rho_liquid_mol_m3 = NaN,
                rho_vapor_mol_m3 = NaN,
                converged = false
            )

            return (
                P_Pa = finalP,
                y_vapor = final[2],
                rho_liquid_mol_m3 = final[3].rho_mol_m3,
                rho_vapor_mol_m3 = final[4].rho_mol_m3,
                converged = abs(final[1]) < 1.0e-6
            )
        end

        previous = (p, current[1], current[2])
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