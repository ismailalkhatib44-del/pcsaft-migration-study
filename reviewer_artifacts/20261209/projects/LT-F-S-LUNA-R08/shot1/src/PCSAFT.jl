module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PI = Base.MathConstants.pi
const A3_PER_M3 = 1.0e30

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

_asvec(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _prepare(x, m, sigma, epsilon, molar_mass, kij)
    xv = _asvec(x)
    mv = _asvec(m)
    sv = _asvec(sigma)
    ev = _asvec(epsilon)
    Mv = _asvec(molar_mass)
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    all(length(v) == n for v in (mv, sv, ev, Mv)) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition cannot contain negative values"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    all(isfinite, mv) && all(mv .> 0.0) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, sv) && all(sv .> 0.0) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, ev) && all(ev .> 0.0) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))
    all(isfinite, Mv) && all(Mv .> 0.0) ||
        throw(ArgumentError("molar_mass_g_mol must contain positive finite values"))

    K = if kij isa Number
        n == 2 || Float64(kij) == 0.0 ||
            throw(ArgumentError("scalar kij is only supported for binary systems"))
        Q = zeros(n, n)
        if n == 2
            Q[1, 2] = Float64(kij)
            Q[2, 1] = Float64(kij)
        end
        Q
    else
        Q = Float64.(Array(kij))
        size(Q) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
        Q
    end

    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) < 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) < 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xv, mv, sv, ev, Mv, K
end

function _coefficients(mbar)
    aa = similar(A0)
    bb = similar(B0)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar

    for i in eachindex(aa)
        aa[i] = A0[i] + q1 * A1[i] + q2 * A2[i]
        bb[i] = B0[i] + q1 * B1[i] + q2 * B2[i]
    end

    return aa, bb
end

function _diameters(T, sigma, epsilon)
    d = similar(sigma)
    for i in eachindex(d)
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end
    return d
end

function _hard_sphere_terms(rhoa, x, m, d)
    xi0 = (PI / 6.0) * rhoa * sum(x .* m)
    xi1 = (PI / 6.0) * rhoa * sum(x .* m .* d)
    xi2 = (PI / 6.0) * rhoa * sum(x .* m .* d.^2)
    xi3 = (PI / 6.0) * rhoa * sum(x .* m .* d.^3)

    eta = xi3
    eta < 0.7405 || throw(ArgumentError("packing fraction exceeds the physical range"))

    den = 1.0 - eta
    zhs = eta / den +
          3.0 * xi1 * xi2 / (xi0 * den^2) +
          (3.0 * xi2^3 - xi3 * xi2^3) / (xi0 * den^3)

    ahs = (
        3.0 * xi1 * xi2 / den +
        xi2^3 / (xi3 * den^2) +
        (xi2^3 / xi3^2 - xi0) * log(den)
    ) / xi0

    n = length(x)
    gij = zeros(n, n)
    rhodg = zeros(n, n)

    for i in 1:n
        for j in 1:n
            q = d[i] * d[j] / (d[i] + d[j])
            gij[i, j] = 1.0 / den +
                q * 3.0 * xi2 / den^2 +
                q^2 * 2.0 * xi2^2 / den^3

            rhodg[i, j] = xi3 / den^2 +
                q * (3.0 * xi2 / den^2 + 6.0 * xi2 * xi3 / den^3) +
                q^2 * (4.0 * xi2^2 / den^3 + 6.0 * xi2^2 * xi3 / den^4)
        end
    end

    return xi0, xi1, xi2, xi3, eta, zhs, ahs, gij, rhodg
end

function _calc(T, rho, x, m, sigma, epsilon, K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("density must be positive"))

    d = _diameters(T, sigma, epsilon)

    # Convert mol/m^3 to molecular number density in Å^-3.
    rhoa = rho * NA / A3_PER_M3

    xi0, xi1, xi2, xi3, eta, zhs, ahs, gij, rhodg =
        _hard_sphere_terms(rhoa, x, m, d)

    mbar = sum(x .* m)

    zhc = mbar * zhs
    ahc = mbar * ahs

    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i, i] / gij[i, i]
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    den = 1.0 - eta
    den2 = den * (2.0 - eta)

    c1inv = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / den^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / den2^2

    c1 = 1.0 / c1inv
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / den^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / den2^3
    )

    aa, bb = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    dI1 = 0.0
    dI2 = 0.0

    for i in 0:6
        I1 += aa[i + 1] * eta^i
        I2 += bb[i + 1] * eta^i
        if i > 0
            dI1 += i * aa[i + 1] * eta^(i - 1)
            dI2 += i * bb[i + 1] * eta^(i - 1)
        end
    end

    M1 = 0.0
    M2 = 0.0
    n = length(x)

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - K[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3

            M1 += weight * eij / T
            M2 += weight * (eij / T)^2
        end
    end

    adisp = -2.0 * PI * rhoa * I1 * M1 -
        PI * rhoa * mbar * c1 * I2 * M2

    ares = ahc + adisp

    # Derivative of eta*I(eta), as required by the pressure relation.
    d_eta_I1 = I1 + eta * dI1
    d_eta_I2 = I2 + eta * dI2

    zdisp = -2.0 * PI * rhoa * d_eta_I1 * M1 -
        PI * rhoa * mbar *
        (c1 * d_eta_I2 + c2 * eta * I2) * M2

    z = 1.0 + zhc + zdisp
    P = z * R * T * rho

    return (
        P = P,
        Z = z,
        ares = ares,
        ahc = ahc,
        adisp = adisp,
        eta = eta,
        rhoa = rhoa,
        d = d,
        mbar = mbar
    )
end

function _rho_from_eta(eta, x, m, d)
    den = sum(x .* m .* d.^3)

    # Convert molecular density in Å^-3 to mol/m^3.
    return (6.0 * eta / (PI * den)) * A3_PER_M3 / NA
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, K)
    Ptarget > 0.0 || throw(ArgumentError("pressure must be positive"))

    maxeta = 0.7404
    ngrid = 260
    etas = [
        exp(log(1.0e-12) +
            (log(maxeta) - log(1.0e-12)) * j / ngrid)
        for j in 0:ngrid
    ]

    vals = Float64[]

    for eta in etas
        rho = _rho_from_eta(eta, x, m, _diameters(T, sigma, epsilon))
        value = try
            _calc(T, rho, x, m, sigma, epsilon, K).P - Ptarget
        catch
            NaN
        end
        push!(vals, value)
    end

    roots_eta = Float64[]

    for j in 1:ngrid
        f1 = vals[j]
        f2 = vals[j + 1]

        if isfinite(f1) && f1 == 0.0
            push!(roots_eta, etas[j])
        elseif isfinite(f1) && isfinite(f2) && f1 * f2 < 0.0
            lo = etas[j]
            hi = etas[j + 1]
            flo = f1

            for _ in 1:70
                mid = 0.5 * (lo + hi)
                rho = _rho_from_eta(mid, x, m, _diameters(T, sigma, epsilon))
                fm = _calc(T, rho, x, m, sigma, epsilon, K).P - Ptarget

                if flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end

            push!(roots_eta, 0.5 * (lo + hi))
        end
    end

    unique_roots = Float64[]

    for r in roots_eta
        if isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-7
            push!(unique_roots, r)
        end
    end

    d = _diameters(T, sigma, epsilon)
    return [_rho_from_eta(e, x, m, d) for e in unique_roots]
end

function _density_for_pressure(T, P, x, m, sigma, epsilon, K, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, K)
    isempty(roots) && return (rho = NaN, converged = false)

    ph = lowercase(String(phase))

    if ph == "vapor"
        return (rho = first(roots), converged = true)
    elseif ph == "liquid"
        return (rho = last(roots), converged = true)
    elseif ph == "stable"
        best = first(roots)
        bestg = Inf

        for rho in roots
            c = _calc(T, rho, x, m, sigma, epsilon, K)
            if c.Z > 0.0
                g = c.ares + c.Z - 1.0 - log(c.Z)
                if g < bestg
                    bestg = g
                    best = rho
                end
            end
        end

        return (rho = best, converged = true)
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
end

function _lnphi(T, rho, x, m, sigma, epsilon, K)
    c = _calc(T, rho, x, m, sigma, epsilon, K)
    c.Z > 0.0 || throw(ArgumentError("compressibility factor must be positive"))

    n = length(x)
    partial = zeros(n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xp[k] += h
        cp = _calc(T, rho, xp, m, sigma, epsilon, K)

        if x[k] >= h
            xm = copy(x)
            xm[k] -= h
            cm = _calc(T, rho, xm, m, sigma, epsilon, K)
            partial[k] = (cp.ares - cm.ares) / (2.0 * h)
        else
            partial[k] = (cp.ares - c.ares) / h
        end
    end

    common = dot(x, partial)
    lp = zeros(n)

    for k in 1:n
        lp[k] = c.ares + c.Z - 1.0 +
                partial[k] - common - log(c.Z)
    end

    return lp
end

function _state_prepared(T, P, x, m, sigma, epsilon, M, K, phase)
    dres = _density_for_pressure(T, P, x, m, sigma, epsilon, K, phase)
    dres.converged || return nothing

    rho = dres.rho
    c = _calc(T, rho, x, m, sigma, epsilon, K)
    c.Z > 0.0 || return nothing

    hT = max(1.0e-4, abs(T) * 1.0e-4)
    if T - hT <= 0.0
        hT = 0.25 * T
    end

    cp = _calc(T + hT, rho, x, m, sigma, epsilon, K)
    cm = _calc(T - hT, rho, x, m, sigma, epsilon, K)
    dadt = (cp.ares - cm.ares) / (2.0 * hT)

    Hres = R * T * (-T * dadt + c.Z - 1.0)
    Sres = R * (-T * dadt - c.ares + log(c.Z))
    lp = _lnphi(T, rho, x, m, sigma, epsilon, K)

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = rho * sum(x .* M) / 1000.0,
        Z = c.Z,
        Ares_J_mol = R * T * c.ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lp,
        phi = exp.(lp),
        converged = true
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase = "stable"
)
    T_K > 0.0 || throw(ArgumentError("T_K must be positive"))
    P_Pa > 0.0 || throw(ArgumentError("P_Pa must be positive"))

    xv, mv, sv, ev, Mv, K =
        _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    result = _state_prepared(T_K, P_Pa, xv, mv, sv, ev, Mv, K, phase)

    result === nothing &&
        return (
            rho_mol_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = fill(NaN, length(xv)),
            phi = fill(NaN, length(xv)),
            converged = false
        )

    return result
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T_K > 0.0 || throw(ArgumentError("T_K must be positive"))
    rho_mol_m3 > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    xv = _asvec(x)
    dummy_mass = fill(1.0, length(xv))
    xv, mv, sv, ev, Mv, K =
        _prepare(x, m, sigma_A, epsilon_K, dummy_mass, kij)

    c = _calc(T_K, rho_mol_m3, xv, mv, sv, ev, K)

    return (
        P_Pa = c.P,
        Z = c.Z,
        Ares_J_mol = R * T_K * c.ares,
        converged = isfinite(c.P) && isfinite(c.Z)
    )
end

function _logsumexp(v)
    q = maximum(v)
    q + log(sum(exp.(v .- q)))
end

function _bubble_at_pressure(T, P, xL, m, sigma, epsilon, M, K)
    sl = _state_prepared(T, P, xL, m, sigma, epsilon, M, K, "liquid")
    sl === nothing &&
        return (ok = false, f = NaN, y = copy(xL),
                rL = NaN, rV = NaN)

    y = copy(xL)

    for _ in 1:80
        sv = _state_prepared(T, P, y, m, sigma, epsilon, M, K, "vapor")
        sv === nothing &&
            return (ok = false, f = NaN, y = y,
                    rL = sl.rho_mol_m3, rV = NaN)

        lv = similar(y)

        for i in eachindex(y)
            lv[i] = log(max(xL[i], floatmin(Float64))) +
                    sl.lnphi[i] - sv.lnphi[i]
        end

        f = _logsumexp(lv)
        yn = exp.(lv .- f)

        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    sv = _state_prepared(T, P, y, m, sigma, epsilon, M, K, "vapor")
    sv === nothing &&
        return (ok = false, f = NaN, y = y,
                rL = sl.rho_mol_m3, rV = NaN)

    lv = [
        log(max(xL[i], floatmin(Float64))) +
        sl.lnphi[i] - sv.lnphi[i]
        for i in eachindex(y)
    ]

    f = _logsumexp(lv)
    y = exp.(lv .- f)

    return (
        ok = true,
        f = f,
        y = y,
        rL = sl.rho_mol_m3,
        rV = sv.rho_mol_m3
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T_K > 0.0 || throw(ArgumentError("T_K must be positive"))

    xv, mv, sv, ev, Mv, K =
        _prepare(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    pressures = [
        exp(log(1.0e2) +
            (log(1.0e9) - log(1.0e2)) * j / 80.0)
        for j in 0:80
    ]

    previous = nothing
    bracket = nothing

    for P in pressures
        q = _bubble_at_pressure(T_K, P, xv, mv, sv, ev, Mv, K)

        if q.ok && isfinite(q.f)
            if q.f == 0.0
                bracket = (P, P)
                break
            elseif previous !== nothing && previous[2] * q.f < 0.0
                bracket = (previous[1], P)
                break
            end

            previous = (P, q.f)
        end
    end

    bracket === nothing &&
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )

    lo, hi = bracket

    if lo != hi
        flo = _bubble_at_pressure(
            T_K, lo, xv, mv, sv, ev, Mv, K
        ).f

        for _ in 1:65
            mid = sqrt(lo * hi)
            qm = _bubble_at_pressure(
                T_K, mid, xv, mv, sv, ev, Mv, K
            )

            qm.ok || break

            if flo * qm.f <= 0.0
                hi = mid
            else
                lo = mid
                flo = qm.f
            end
        end
    end

    P = sqrt(lo * hi)
    q = _bubble_at_pressure(T_K, P, xv, mv, sv, ev, Mv, K)

    return (
        P_Pa = P,
        y_vapor = q.y ./ sum(q.y),
        rho_liquid_mol_m3 = q.rL,
        rho_vapor_mol_m3 = q.rV,
        converged = q.ok && isfinite(q.f) && abs(q.f) < 1.0e-6
    )
end

end