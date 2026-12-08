module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.02214076e23
const ETA_MAX = 0.7405

const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

function _vec(v)
    return v isa Number ? [Float64(v)] : Float64.(collect(v))
end

function _kij(kij, n)
    if kij isa Number
        if n == 1
            return reshape([Float64(kij)], 1, 1)
        elseif n == 2
            k = zeros(2, 2)
            k[1, 2] = Float64(kij)
            k[2, 1] = Float64(kij)
            return k
        end
    end
    k = Float64.(collect(kij))
    size(k) == (n, n) ||
        throw(ArgumentError("kij must be an n×n matrix"))
    return k
end

function _prepare(x, m, sigma, epsilon_K, MW, kij)
    xx = _vec(x)
    mm = _vec(m)
    ss = _vec(sigma)
    ee = _vec(epsilon_K)
    ww = _vec(MW)
    n = length(xx)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(ww) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mm) && all(isfinite, ss) &&
    all(isfinite, ee) && all(isfinite, ww) ||
        throw(ArgumentError("component parameters must be finite"))
    all(xx .>= 0.0) || throw(ArgumentError("composition cannot be negative"))
    sum(xx) > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sum(xx)

    all(mm .> 0.0) || throw(ArgumentError("m must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("sigma_A must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("epsilon_K must be positive"))
    all(ww .> 0.0) || throw(ArgumentError("molar mass must be positive"))

    kk = _kij(kij, n)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kk[i, i]) < 1e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) < 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xx, mm, ss, ee, ww, kk
end

function _phase(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

_diameter(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _moments(rho, x, m, d)
    z = zeros(4)
    for n in 0:3
        z[n + 1] = pi * rho / 6.0 *
                   sum(x[i] * m[i] * d[i]^n for i in eachindex(x))
    end
    return z
end

function _zhs(z)
    z0, z1, z2, z3 = z
    q = 1.0 - z3
    z0 > 0.0 || throw(DomainError(z0, "invalid density"))
    return z3 / q +
           3.0 * z1 * z2 / (z0 * q^2) +
           (3.0 - z3) * z2^3 / (z0 * q^3)
end

function _ahs(z)
    z0, z1, z2, z3 = z
    z0 > 0.0 || return 0.0
    z3 < 1.0 || throw(DomainError(z3, "packing fraction must be below one"))
    z3 < 1e-10 && return 0.0
    q = 1.0 - z3
    return (
        3.0 * z1 * z2 / q +
        z2^3 / (z3 * q^2) +
        (z2^3 / z3^2 - z0) * log(q)
    ) / z0
end

function _ghs(i, j, z, d)
    z2 = z[3]
    z3 = z[4]
    q = 1.0 - z3
    dij = d[i] * d[j] / (d[i] + d[j])
    return 1.0 / q +
           3.0 * dij * z2 / q^2 +
           2.0 * dij^2 * z2^2 / q^3
end

function _rho_dg(i, j, z, d)
    z2 = z[3]
    z3 = z[4]
    q = 1.0 - z3
    dij = d[i] * d[j] / (d[i] + d[j])
    return z3 / q^2 +
           dij * (3.0 * z2 / q^2 + 6.0 * z2 * z3 / q^3) +
           dij^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * z3 / q^4)
end

function _zhc(z, x, m, d)
    mb = dot(x, m)
    value = mb * _zhs(z)
    for i in eachindex(x)
        g = _ghs(i, i, z, d)
        value -= x[i] * (m[i] - 1.0) * _rho_dg(i, i, z, d) / g
    end
    return value
end

function _c1(eta, mb)
    q = 1.0 - eta
    w = 2.0 - eta
    return 1.0 / (
        1.0 +
        mb * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - mb) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * w)^2
    )
end

function _c2(eta, mb, c1)
    q = 1.0 - eta
    w = 2.0 - eta
    return -c1^2 * (
        mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mb) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q * w)^3
    )
end

function _coeff(mb, c0, c1, c2)
    u = (mb - 1.0) / mb
    return c0 + u * c1 + u * (mb - 2.0) / mb * c2
end

function _integrals(eta, mb)
    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0
    for i in 0:6
        a = _coeff(mb, A0[i+1], A1[i+1], A2[i+1])
        b = _coeff(mb, B0[i+1], B1[i+1], B2[i+1])
        i1 += a * eta^i
        i2 += b * eta^i
        di1 += a * (i + 1) * eta^i
        di2 += b * (i + 1) * eta^i
    end
    return i1, i2, di1, di2
end

function _segment_sums(T, x, m, sigma, epsilon, kij)
    n = length(x)
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += w * eij / T
        s2 += w * (eij / T)^2
    end
    return s1, s2
end

function _primitive(T, rho, x, m, sigma, epsilon, kij)
    d = _diameter(T, sigma, epsilon)
    z = _moments(rho, x, m, d)
    eta = z[4]
    0.0 < eta < 1.0 ||
        throw(DomainError(eta, "invalid packing fraction"))

    mb = dot(x, m)
    zhc = _zhc(z, x, m, d)
    ahc = mb * _ahs(z)

    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(_ghs(i, i, z, d))
    end

    i1, i2, di1, di2 = _integrals(eta, mb)
    c1 = _c1(eta, mb)
    c2 = _c2(eta, mb, c1)
    s1, s2 = _segment_sums(T, x, m, sigma, epsilon, kij)

    ad = -2.0 * pi * rho * i1 * s1 -
         pi * rho * mb * c1 * i2 * s2
    zd = -2.0 * pi * rho * di1 * s1 -
         pi * rho * mb * (c1 * di2 + c2 * eta * i2) * s2

    return (
        rho = rho, z = z, eta = eta, mb = mb, zhc = zhc,
        ahc = ahc, adisp = ad, a = ahc + ad,
        zdisp = zd, Z = 1.0 + zhc + zd
    )
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    d = _diameter(T, sigma, epsilon)
    denom = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    rhoA = 6.0 * eta / (pi * denom)
    p = _primitive(T, rhoA, x, m, sigma, epsilon, kij)
    rho = rhoA * 1e30 / NAV
    return rho * R * T * p.Z, rhoA, p
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    lo = 1e-10
    hi = ETA_MAX - 1e-8
    grid = [
        10.0^(log10(lo) + (log10(hi) - log10(lo)) * i / 900.0)
        for i in 0:900
    ]

    roots = Float64[]
    prev_eta = grid[1]
    prev_f = NaN

    for eta in grid
        f = try
            _pressure_eta(T, eta, x, m, sigma, epsilon, kij)[1] - P
        catch
            NaN
        end

        if isfinite(f)
            if f == 0.0
                push!(roots, eta)
            elseif isfinite(prev_f) && prev_f * f < 0.0
                a = prev_eta
                b = eta
                fa = prev_f
                for _ in 1:100
                    c = 0.5 * (a + b)
                    fc = _pressure_eta(T, c, x, m, sigma, epsilon, kij)[1] - P
                    if abs(fc) < max(1e-5, 1e-10 * P) ||
                       abs(b - a) < 1e-12
                        a = c
                        b = c
                        break
                    end
                    if fa * fc <= 0.0
                        b = c
                    else
                        a = c
                        fa = fc
                    end
                end
                push!(roots, 0.5 * (a + b))
            end
            prev_eta = eta
            prev_f = f
        end
    end

    sort!(roots)
    unique!(roots)
    return roots
end

function _failed(n)
    return (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false
    )
end

function _ares(T, rho, x, m, sigma, epsilon, kij)
    return _primitive(T, rho, x, m, sigma, epsilon, kij).a
end

function _dadt(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-3, 1e-5 * T)
    tp = T + h
    tm = max(0.5 * T, T - h)
    return (_ares(tp, rho, x, m, sigma, epsilon, kij) -
            _ares(tm, rho, x, m, sigma, epsilon, kij)) / (tp - tm)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, p)
    n = length(x)
    der = zeros(n)
    h = 1e-6
    a0 = p.a

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        if x[k] > h
            xm[k] -= h
            der[k] = (_ares(T, rho, xp, m, sigma, epsilon, kij) -
                      _ares(T, rho, xm, m, sigma, epsilon, kij)) / (2h)
        else
            der[k] = (_ares(T, rho, xp, m, sigma, epsilon, kij) - a0) / h
        end
    end

    correction = dot(x, der)
    return [
        a0 + p.Z - 1.0 + der[k] - correction - log(p.Z)
        for k in 1:n
    ]
end

function _result(T, rho, x, m, sigma, epsilon, MW, kij, p)
    logphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, p)
    dadt = _dadt(T, rho, x, m, sigma, epsilon, kij)
    rho_mol = rho * 1e30 / NAV
    massrho = rho_mol * dot(x, MW) / 1000.0

    return (
        rho_mol_m3 = rho_mol,
        mass_density_kg_m3 = massrho,
        rho_mass_kg_m3 = massrho,
        Z = p.Z,
        Ares_J_mol = R * T * p.a,
        Hres_J_mol = R * T * (-T * dadt + p.Z - 1.0),
        Sres_J_mol_K = R * (-T * dadt - p.a + log(p.Z)),
        lnphi = logphi,
        phi = exp.(logphi),
        converged = true
    )
end

function _state(T, P, x, m, sigma, epsilon, MW, kij, phase)
    rs = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(rs) && return _failed(length(x))

    candidates = NamedTuple[]
    for eta in rs
        try
            pressure, rho, p = _pressure_eta(
                T, eta, x, m, sigma, epsilon, kij
            )
            if isfinite(pressure) && p.Z > 0.0
                push!(candidates, (rho = rho, p = p))
            end
        catch
        end
    end

    isempty(candidates) && return _failed(length(x))

    selected = if phase == "vapor"
        candidates[argmin([q.rho for q in candidates])]
    elseif phase == "liquid"
        candidates[argmax([q.rho for q in candidates])]
    else
        candidates[argmin([
            q.p.a + q.p.Z - 1.0 - log(q.p.Z)
            for q in candidates
        ])]
    end

    return _result(T, selected.rho, x, m, sigma, epsilon, MW, kij, selected.p)
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 && isfinite(T) ||
        throw(ArgumentError("temperature must be positive"))
    P > 0.0 && isfinite(P) ||
        throw(ArgumentError("pressure must be positive"))

    xx, mm, ss, ee, MW, kk = _prepare(
        x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )
    return _state(T, P, xx, mm, ss, ee, MW, kk, _phase(phase))
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T = Float64(T_K)
    rho_mol = Float64(rho_mol_m3)
    T > 0.0 && isfinite(T) ||
        throw(ArgumentError("temperature must be positive"))
    rho_mol > 0.0 && isfinite(rho_mol) ||
        throw(ArgumentError("molar density must be positive"))

    n = x isa Number ? 1 : length(collect(x))
    xx, mm, ss, ee, MW, kk = _prepare(
        x, m, sigma_A, epsilon_K, ones(n), kij
    )
    rho = rho_mol * NAV / 1e30
    p = _primitive(T, rho, xx, mm, ss, ee, kk)

    return (
        P_Pa = rho_mol * R * T * p.Z,
        pressure_Pa = rho_mol * R * T * p.Z,
        Z = p.Z,
        Ares_J_mol = R * T * p.a,
        converged = isfinite(p.Z)
    )
end

function _logistic(v)
    if v >= 0.0
        q = exp(-v)
        return 1.0 / (1.0 + q)
    else
        q = exp(v)
        return q / (1.0 + q)
    end
end

function _bubble_residual(z, T, xl, m, sigma, epsilon, MW, kij)
    P = exp(z[1])
    y1 = _logistic(z[2])
    y = [y1, 1.0 - y1]

    P < 1e11 || return nothing

    l = _state(T, P, xl, m, sigma, epsilon, MW, kij, "liquid")
    v = _state(T, P, y, m, sigma, epsilon, MW, kij, "vapor")
    l.converged && v.converged || return nothing

    return (
        r = [
            log(xl[1]) + l.lnphi[1] - log(y[1]) - v.lnphi[1],
            log(xl[2]) + l.lnphi[2] - log(y[2]) - v.lnphi[2]
        ],
        P = P,
        y = y,
        liquid = l,
        vapor = v
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    T > 0.0 && isfinite(T) ||
        throw(ArgumentError("temperature must be positive"))

    xl, mm, ss, ee, MW, kk = _prepare(
        x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )
    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    0.0 < xl[1] < 1.0 ||
        throw(ArgumentError("both liquid fractions must be positive"))

    starts = [
        [log(p), log(y / (1.0 - y))]
        for p in (1e3, 1e4, 1e5, 1e6, 1e7, 5e7),
        y in (0.01, 0.05, 0.2, xl[1], 0.8, 0.95, 0.99)
    ]

    best = nothing
    bestnorm = Inf

    for start in starts
        q = _bubble_residual(start, T, xl, mm, ss, ee, MW, kk)
        if q !== nothing
            nr = sqrt(sum(abs2, q.r))
            if nr < bestnorm
                best = (z = start, q = q)
                bestnorm = nr
            end
        end
    end

    best === nothing && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    z = copy(best.z)
    q = best.q

    for _ in 1:80
        nr = sqrt(sum(abs2, q.r))
        nr < 1e-7 && return (
            P_Pa = q.P,
            y_vapor = q.y,
            rho_liquid_mol_m3 = q.liquid.rho_mol_m3,
            rho_vapor_mol_m3 = q.vapor.rho_mol_m3,
            converged = true
        )

        h = 1e-4
        J = zeros(2, 2)
        good = true

        for k in 1:2
            zp = copy(z)
            zm = copy(z)
            zp[k] += h
            zm[k] -= h
            qp = _bubble_residual(zp, T, xl, mm, ss, ee, MW, kk)
            qm = _bubble_residual(zm, T, xl, mm, ss, ee, MW, kk)
            if qp === nothing || qm === nothing
                good = false
                break
            end
            J[:, k] .= (qp.r .- qm.r) ./ (2h)
        end

        good || break
        detj = J[1,1] * J[2,2] - J[1,2] * J[2,1]
        abs(detj) > 1e-12 || break

        step = [
            (-J[2,2] * q.r[1] + J[1,2] * q.r[2]) / detj,
            ( J[2,1] * q.r[1] - J[1,1] * q.r[2]) / detj
        ]

        accepted = false
        λ = 1.0
        for _ in 1:14
            zn = z .+ λ .* step
            zn[1] = clamp(zn[1], log(1e-3), log(1e11))
            zn[2] = clamp(zn[2], -25.0, 25.0)
            qn = _bubble_residual(zn, T, xl, mm, ss, ee, MW, kk)
            if qn !== nothing &&
               sqrt(sum(abs2, qn.r)) < nr
                z = zn
                q = qn
                accepted = true
                break
            end
            λ *= 0.5
        end
        accepted || break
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