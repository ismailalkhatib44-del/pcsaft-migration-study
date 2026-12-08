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

_as_vector(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _vector_norm(v)
    return sqrt(sum(abs2, v))
end

function _matrix(kij, n)
    if kij isa Number
        n == 1 || throw(ArgumentError("kij must be an n×n matrix"))
        return reshape([Float64(kij)], 1, 1)
    end
    k = Float64.(Array(kij))
    size(k) == (n, n) || throw(ArgumentError("kij must be an n×n matrix"))
    return k
end

function _prepare(x, m, sigma, epsilon_K, molar_mass_g_mol, kij)
    xx = _as_vector(x)
    mm = _as_vector(m)
    ss = _as_vector(sigma)
    ee = _as_vector(epsilon_K)
    MW = _as_vector(molar_mass_g_mol)
    n = length(xx)

    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(MW) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xx) || throw(ArgumentError("composition contains nonfinite values"))
    all(isfinite, mm) && all(isfinite, ss) && all(isfinite, ee) &&
        all(isfinite, MW) ||
        throw(ArgumentError("component parameters must be finite"))
    any(xx .< 0.0) &&
        throw(ArgumentError("composition cannot contain negative values"))

    sumx = sum(xx)
    sumx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sumx

    all(mm .> 0.0) || throw(ArgumentError("m must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("sigma_A must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("epsilon_K must be positive"))
    all(MW .> 0.0) ||
        throw(ArgumentError("molar mass must be positive"))

    K = _matrix(kij, n)
    all(isfinite, K) || throw(ArgumentError("kij contains nonfinite values"))

    for i in 1:n
        abs(K[i, i]) < 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) < 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xx, mm, ss, ee, MW, K
end

function _phase_name(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

function _diameters(T, sigma, epsilon_K)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))
end

function _moments(rho, x, m, d)
    ξ = zeros(Float64, 4)
    for n in 0:3
        s = 0.0
        for i in eachindex(x)
            s += x[i] * m[i] * d[i]^n
        end
        ξ[n + 1] = (pi / 6.0) * rho * s
    end
    return ξ
end

function _z_hs(ξ)
    ξ0, ξ1, ξ2, ξ3 = ξ
    q = 1.0 - ξ3
    ξ0 > 0.0 || throw(DomainError(ξ0, "invalid zero-density moment"))
    return ξ3 / q +
           3.0 * ξ1 * ξ2 / (ξ0 * q^2) +
           (3.0 * ξ2^3 - ξ3 * ξ2^3) / (ξ0 * q^3)
end

function _a_hs(ξ)
    ξ0, ξ1, ξ2, ξ3 = ξ
    ξ0 > 0.0 || return 0.0
    ξ3 < 1.0 ||
        throw(DomainError(ξ3, "packing fraction must be below one"))
    ξ3 < 1.0e-10 && return 0.0

    q = 1.0 - ξ3
    return (
        3.0 * ξ1 * ξ2 / q +
        ξ2^3 / (ξ3 * q^2) +
        (ξ2^3 / ξ3^2 - ξ0) * log(q)
    ) / ξ0
end

function _g_hs(i, j, ξ, d)
    ξ2 = ξ[3]
    ξ3 = ξ[4]
    q = 1.0 - ξ3
    dij = d[i] * d[j] / (d[i] + d[j])

    return 1.0 / q +
           dij * 3.0 * ξ2 / q^2 +
           dij^2 * 2.0 * ξ2^2 / q^3
end

function _rho_dg_hs(i, j, ξ, d)
    ξ2 = ξ[3]
    ξ3 = ξ[4]
    q = 1.0 - ξ3
    dij = d[i] * d[j] / (d[i] + d[j])

    return ξ3 / q^2 +
           dij * (3.0 * ξ2 / q^2 + 6.0 * ξ2 * ξ3 / q^3) +
           dij^2 * (4.0 * ξ2^2 / q^3 + 6.0 * ξ2^2 * ξ3 / q^4)
end

function _z_hc(ξ, x, m, d)
    mbar = dot(x, m)
    zhs = _z_hs(ξ)
    chain = 0.0

    for i in eachindex(x)
        gii = _g_hs(i, i, ξ, d)
        chain += x[i] * (m[i] - 1.0) *
                  _rho_dg_hs(i, i, ξ, d) / gii
    end

    return mbar * zhs - chain
end

function _c1(eta, mbar)
    q = 1.0 - eta
    w = 2.0 - eta
    den = (q * w)^2

    return 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / den
    )
end

function _c2(eta, mbar, c1)
    q = 1.0 - eta
    w = 2.0 - eta

    return -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q * w)^3
    )
end

function _series_coeff(mbar, a0, a1, a2)
    u = (mbar - 1.0) / mbar
    return a0 + u * a1 + u * ((mbar - 2.0) / mbar) * a2
end

function _integrals(eta, mbar)
    I1 = 0.0
    I2 = 0.0

    for i in 0:6
        I1 += _series_coeff(
            mbar, A0[i + 1], A1[i + 1], A2[i + 1]
        ) * eta^i
        I2 += _series_coeff(
            mbar, B0[i + 1], B1[i + 1], B2[i + 1]
        ) * eta^i
    end

    return I1, I2
end

function _integral_eta_derivative(eta, mbar, first)
    result = 0.0

    for i in 0:6
        c = first ?
            _series_coeff(mbar, A0[i + 1], A1[i + 1], A2[i + 1]) :
            _series_coeff(mbar, B0[i + 1], B1[i + 1], B2[i + 1])
        result += c * (i + 1) * eta^i
    end

    return result
end

function _segment_sums(T, x, m, sigma, epsilon_K, kij)
    n = length(x)
    eij = zeros(Float64, n, n)
    sij = zeros(Float64, n, n)
    S1 = 0.0
    S2 = 0.0

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (sigma[i] + sigma[j])
            eij[i, j] =
                sqrt(epsilon_K[i] * epsilon_K[j]) *
                (1.0 - kij[i, j])

            w = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
            S1 += w * eij[i, j] / T
            S2 += w * (eij[i, j] / T)^2
        end
    end

    return S1, S2
end

function _primitive(T, rho, x, m, sigma, epsilon_K, kij)
    d = _diameters(T, sigma, epsilon_K)
    ξ = _moments(rho, x, m, d)
    η = ξ[4]

    0.0 < η < 1.0 ||
        throw(DomainError(η, "invalid packing fraction"))

    mbar = dot(x, m)
    zhc = _z_hc(ξ, x, m, d)
    ahs = _a_hs(ξ)

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) *
               log(_g_hs(i, i, ξ, d))
    end

    I1, I2 = _integrals(η, mbar)
    d_eta_I1 = _integral_eta_derivative(η, mbar, true)
    d_eta_I2 = _integral_eta_derivative(η, mbar, false)

    c1 = _c1(η, mbar)
    c2 = _c2(η, mbar, c1)
    S1, S2 = _segment_sums(T, x, m, sigma, epsilon_K, kij)

    adisp = -2.0 * pi * rho * I1 * S1 -
            pi * rho * mbar * c1 * I2 * S2

    zdisp = -2.0 * pi * rho * d_eta_I1 * S1 -
            pi * rho * mbar *
            (c1 * d_eta_I2 + c2 * η * I2) * S2

    a = ahc + adisp
    Z = 1.0 + zhc + zdisp

    return (
        rho = rho,
        d = d,
        ξ = ξ,
        eta = η,
        mbar = mbar,
        ahc = ahc,
        adisp = adisp,
        a = a,
        zhc = zhc,
        zdisp = zdisp,
        Z = Z,
        c1 = c1,
        c2 = c2,
        I1 = I1,
        I2 = I2
    )
end

function _ares_dimensionless(T, rho, x, m, sigma, epsilon_K, kij)
    return _primitive(T, rho, x, m, sigma, epsilon_K, kij).a
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon_K, kij)
    h = max(1.0e-3, 1.0e-5 * T)
    tp = T + h
    tm = max(T - h, 0.5 * T)

    tp == tm && return 0.0

    ap = _ares_dimensionless(tp, rho, x, m, sigma, epsilon_K, kij)
    am = _ares_dimensionless(tm, rho, x, m, sigma, epsilon_K, kij)

    return (ap - am) / (tp - tm)
end

function _lnphi(T, rho, x, m, sigma, epsilon_K, kij, p)
    n = length(x)
    deriv = zeros(Float64, n)
    a0 = p.a

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            deriv[k] = (
                _ares_dimensionless(T, rho, xp, m, sigma, epsilon_K, kij) -
                _ares_dimensionless(T, rho, xm, m, sigma, epsilon_K, kij)
            ) / (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h

            deriv[k] = (
                _ares_dimensionless(T, rho, xp, m, sigma, epsilon_K, kij) -
                a0
            ) / h
        end
    end

    correction = dot(x, deriv)
    result = zeros(Float64, n)

    for k in 1:n
        μ = a0 + (p.Z - 1.0) + deriv[k] - correction
        result[k] = μ - log(p.Z)
    end

    return result
end

function _state_result(T, rho, x, m, sigma, epsilon_K, MW, kij, p)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon_K, kij, p)
    da_dT = _temperature_derivative(
        T, rho, x, m, sigma, epsilon_K, kij
    )

    Ares = R * T * p.a
    Hres = R * T * (-T * da_dT + p.Z - 1.0)
    Sres = R * (-T * da_dT - p.a + log(p.Z))

    rho_mol = rho * 1.0e30 / NAV
    massrho = rho_mol * dot(x, MW) / 1000.0

    return (
        rho_mol_m3 = rho_mol,
        mass_density_kg_m3 = massrho,
        rho_mass_kg_m3 = massrho,
        Z = p.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        converged = true
    )
end

function _failed_state(n)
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

function _pressure_at_eta(T, eta, x, m, sigma, epsilon_K, kij)
    d = _diameters(T, sigma, epsilon_K)
    denom = 0.0

    for i in eachindex(x)
        denom += x[i] * m[i] * d[i]^3
    end

    rho = (6.0 / pi) * eta / denom
    p = _primitive(T, rho, x, m, sigma, epsilon_K, kij)

    rho_mol = rho * 1.0e30 / NAV
    return rho_mol * R * T * p.Z, rho, p
end

function _density_roots(T, P, x, m, sigma, epsilon_K, kij)
    lo = 1.0e-10
    hi = ETA_MAX - 1.0e-7

    grid = [
        10.0^(
            log10(lo) + (log10(hi) - log10(lo)) * i / 720.0
        )
        for i in 0:720
    ]

    roots = Float64[]
    previous_eta = grid[1]
    previous_value = NaN

    for eta in grid
        current_value = try
            _pressure_at_eta(
                T, eta, x, m, sigma, epsilon_K, kij
            )[1] - P
        catch
            NaN
        end

        if isfinite(current_value)
            if current_value == 0.0
                push!(roots, eta)
            elseif isfinite(previous_value) &&
                   previous_value * current_value < 0.0
                a = previous_eta
                b = eta
                fa = previous_value

                for _ in 1:100
                    c = 0.5 * (a + b)
                    fc = try
                        _pressure_at_eta(
                            T, c, x, m, sigma, epsilon_K, kij
                        )[1] - P
                    catch
                        NaN
                    end

                    isfinite(fc) || break

                    if abs(fc) < max(1.0e-5, 1.0e-10 * P) ||
                       abs(b - a) < 1.0e-11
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

            previous_eta = eta
            previous_value = current_value
        end
    end

    sort!(roots)

    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-6
            push!(unique_roots, r)
        end
    end

    return unique_roots
end

function _state_core(T, P, x, m, sigma, epsilon_K, MW, kij, phase)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon_K, kij
    )
    isempty(roots) && return _failed_state(length(x))

    candidates = NamedTuple[]

    for eta in roots
        try
            pressure, rho, p = _pressure_at_eta(
                T, eta, x, m, sigma, epsilon_K, kij
            )

            if isfinite(pressure) && p.Z > 0.0
                push!(candidates, (rho = rho, p = p))
            end
        catch
        end
    end

    isempty(candidates) && return _failed_state(length(x))

    selected = if phase == "vapor"
        candidates[argmin([c.rho for c in candidates])]
    elseif phase == "liquid"
        candidates[argmax([c.rho for c in candidates])]
    else
        valid = [c for c in candidates if c.p.Z > 0.0]
        valid[argmin([
            c.p.a + c.p.Z - 1.0 - log(c.p.Z)
            for c in valid
        ])]
    end

    return _state_result(
        T, selected.rho, x, m, sigma, epsilon_K, MW, kij, selected.p
    )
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

    ph = _phase_name(phase)
    xx, mm, ss, ee, MW, K = _prepare(
        x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    return _state_core(T, P, xx, mm, ss, ee, MW, K, ph)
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

    xvec = _as_vector(x)
    xx, mm, ss, ee, MW, K = _prepare(
        x, m, sigma_A, epsilon_K, ones(length(xvec)), kij
    )

    rho = rho_mol * NAV / 1.0e30
    p = _primitive(T, rho, xx, mm, ss, ee, K)
    P = rho_mol * R * T * p.Z

    return (
        P_Pa = P,
        Z = p.Z,
        Ares_J_mol = R * T * p.a,
        converged = isfinite(P) && isfinite(p.Z)
    )
end

function _logistic(v)
    if v >= 0.0
        z = exp(-v)
        return 1.0 / (1.0 + z)
    else
        z = exp(v)
        return z / (1.0 + z)
    end
end

function _bubble_residual(z, T, xl, m, sigma, epsilon_K, MW, kij)
    u, v = z
    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    P > 0.0 && P < 1.0e11 || return nothing

    liquid = _state_core(
        T, P, xl, m, sigma, epsilon_K, MW, kij, "liquid"
    )
    vapor = _state_core(
        T, P, y, m, sigma, epsilon_K, MW, kij, "vapor"
    )

    liquid.converged && vapor.converged || return nothing

    r = [
        log(xl[1]) + liquid.lnphi[1] -
        log(y[1]) - vapor.lnphi[1],
        log(xl[2]) + liquid.lnphi[2] -
        log(y[2]) - vapor.lnphi[2]
    ]

    return (
        r = r,
        P = P,
        y = y,
        liquid = liquid,
        vapor = vapor
    )
end

function _bubble_failure()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    T > 0.0 && isfinite(T) ||
        throw(ArgumentError("temperature must be positive"))

    xl, mm, ss, ee, MW, K = _prepare(
        x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    0.0 < xl[1] < 1.0 ||
        throw(ArgumentError(
            "bubble_point requires both liquid component fractions to be positive"
        ))

    pressures = (
        1.0e3, 1.0e4, 1.0e5,
        1.0e6, 1.0e7, 5.0e7
    )
    vapor_guesses = (
        0.01, 0.05, 0.2,
        xl[1], 0.8, 0.95, 0.99
    )

    best = nothing
    bestnorm = Inf

    for P0 in pressures
        for y0 in vapor_guesses
            z = [
                log(P0),
                log(y0 / (1.0 - y0))
            ]
            q = _bubble_residual(
                z, T, xl, mm, ss, ee, MW, K
            )

            if q !== nothing
                nr = _vector_norm(q.r)
                if nr < bestnorm
                    best = (z = z, q = q)
                    bestnorm = nr
                end
            end
        end
    end

    best === nothing && return _bubble_failure()

    starts = [(best.z, best.q)]
    for P0 in pressures
        for y0 in vapor_guesses
            push!(starts, (
                [log(P0), log(y0 / (1.0 - y0))],
                nothing
            ))
        end
    end

    for start in starts
        z = copy(start[1])
        q = start[2]

        for _ in 1:70
            q = q === nothing ?
                _bubble_residual(z, T, xl, mm, ss, ee, MW, K) :
                q
            q === nothing && break

            nr = _vector_norm(q.r)
            if nr < 1.0e-7
                return (
                    P_Pa = q.P,
                    y_vapor = q.y ./ sum(q.y),
                    rho_liquid_mol_m3 =
                        q.liquid.rho_mol_m3,
                    rho_vapor_mol_m3 =
                        q.vapor.rho_mol_m3,
                    converged = true
                )
            end

            h = 1.0e-4
            J = zeros(2, 2)
            valid = true

            for k in 1:2
                zp = copy(z)
                zm = copy(z)
                zp[k] += h
                zm[k] -= h

                rp = _bubble_residual(
                    zp, T, xl, mm, ss, ee, MW, K
                )
                rm = _bubble_residual(
                    zm, T, xl, mm, ss, ee, MW, K
                )

                if rp === nothing || rm === nothing
                    valid = false
                    break
                end

                J[:, k] .= (rp.r .- rm.r) ./ (2.0 * h)
            end

            valid || break

            detJ = J[1, 1] * J[2, 2] -
                   J[1, 2] * J[2, 1]
            abs(detJ) > 1.0e-12 || break

            step = [
                (-J[2, 2] * q.r[1] +
                 J[1, 2] * q.r[2]) / detJ,
                ( J[2, 1] * q.r[1] -
                 J[1, 1] * q.r[2]) / detJ
            ]

            maximum(abs.(step)) < 1.0e-10 && break

            accepted = false
            λ = 1.0

            for _ in 1:12
                zn = z .+ λ .* step
                zn[1] = clamp(
                    zn[1], log(1.0e-3), log(1.0e11)
                )
                zn[2] = clamp(zn[2], -25.0, 25.0)

                qn = _bubble_residual(
                    zn, T, xl, mm, ss, ee, MW, K
                )

                if qn !== nothing &&
                   _vector_norm(qn.r) < nr
                    z = zn
                    q = qn
                    accepted = true
                    break
                end

                λ *= 0.5
            end

            accepted || break
        end
    end

    return _bubble_failure()
end

end