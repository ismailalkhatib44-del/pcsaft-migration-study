module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74045
const PI6 = pi / 6.0

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -29.666905585]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _vector(v, name)
    if v isa Number
        return [Float64(v)]
    end
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    return a
end

function _validate_inputs(T, x0, m0, sigma0, eps0, M0, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))

    x = _vector(x0, "composition")
    m = _vector(m0, "m")
    sigma = _vector(sigma0, "sigma_A")
    eps = _vector(eps0, "epsilon_K")
    M = _vector(M0, "molar_mass_g_mol")
    n = length(x)

    length(m) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sigma) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(eps) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))
    length(M) == n || throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))

    all(isfinite, x) || throw(ArgumentError("composition must be finite"))
    all(isfinite, m) || throw(ArgumentError("m must be finite"))
    all(isfinite, sigma) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, eps) || throw(ArgumentError("epsilon_K must be finite"))
    all(isfinite, M) || throw(ArgumentError("molar masses must be finite"))

    all(v -> v >= 0.0, x) || throw(ArgumentError("composition must be nonnegative"))
    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition must have positive sum"))
    x ./= sx

    all(v -> v > 0.0, m) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sigma) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, eps) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v > 0.0, M) || throw(ArgumentError("molar masses must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    K = Float64.(kij)
    size(K) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in 1:i-1
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return x, m, sigma, eps, M, K
end

function _phase_name(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

function _diameters(T, sigma, eps)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
end

function _coefficients(q, mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    return A0[q] + f1 * A1[q] + f2 * A2[q],
           B0[q] + f1 * B1[q] + f2 * B2[q]
end

function _zeta(eta, x, m, d)
    s3 = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    s3 > 0.0 || throw(DomainError(s3, "segment moment is nonpositive"))
    ntuple(n -> eta * sum(x[i] * m[i] * d[i]^n for i in eachindex(x)) / s3, 4)
end

function _hard_sphere_free_energy(z)
    z0, z1, z2, z3 = z
    z3 < 1.0 || return Inf
    z3 > 0.0 || return 0.0

    (
        3.0 * z1 * z2 / (1.0 - z3) +
        z2^3 / (z3 * (1.0 - z3)^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0
end

function _g_hs(di, dj, z2, z3)
    q = di * dj / (di + dj)
    den = 1.0 - z3
    1.0 / den +
    3.0 * q * z2 / den^2 +
    2.0 * q^2 * z2^2 / den^3
end

function _c1(eta, mbar)
    den = (1.0 - eta) * (2.0 - eta)
    q = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / den^2
    1.0 / q
end

function _pair_moments(T, x, m, sigma, eps, kij)
    s1 = 0.0
    s2 = 0.0

    for i in eachindex(x), j in eachindex(x)
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j])
        tij = eij / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += w * tij
        s2 += w * tij^2
    end

    s1, s2
end

function _eta_scale(x, m, d)
    q = PI6 * sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    q > 0.0 || throw(DomainError(q, "packing-density scale is nonpositive"))
    q
end

function _ares_eta(T, eta, x, m, sigma, eps, kij)
    eta > 0.0 || return 0.0
    eta < 1.0 || return Inf

    d = _diameters(T, sigma, eps)
    mbar = sum(x[i] * m[i] for i in eachindex(x))
    z = _zeta(eta, x, m, d)

    hc = mbar * _hard_sphere_free_energy(z)

    for i in eachindex(x)
        gii = _g_hs(d[i], d[i], z[3], z[4])
        hc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    scale = _eta_scale(x, m, d)
    rhoa = eta / scale

    ac = zeros(7)
    bc = zeros(7)

    for q in 1:7
        ac[q], bc[q] = _coefficients(q, mbar)
    end

    I1 = sum(ac[q] * eta^(q - 1) for q in 1:7)
    I2 = sum(bc[q] * eta^(q - 1) for q in 1:7)
    C1 = _c1(eta, mbar)
    s1, s2 = _pair_moments(T, x, m, sigma, eps, kij)

    hc -
    2.0 * pi * rhoa * I1 * s1 -
    pi * rhoa * mbar * C1 * I2 * s2
end

function _deta_ares(T, eta, x, m, sigma, eps, kij)
    eta > 0.0 || return 0.0

    h = max(1.0e-12, 2.0e-4 * eta)
    h = min(h, (ETA_MAX - eta) / 3.0)
    h > 0.0 || return NaN

    if eta > 2.0 * h
        f1 = _ares_eta(T, eta - 2.0 * h, x, m, sigma, eps, kij)
        f2 = _ares_eta(T, eta - h, x, m, sigma, eps, kij)
        f3 = _ares_eta(T, eta + h, x, m, sigma, eps, kij)
        f4 = _ares_eta(T, eta + 2.0 * h, x, m, sigma, eps, kij)
        return (f1 - 8.0 * f2 + 8.0 * f3 - f4) / (12.0 * h)
    end

    f0 = _ares_eta(T, eta, x, m, sigma, eps, kij)
    f1 = _ares_eta(T, eta + h, x, m, sigma, eps, kij)
    f2 = _ares_eta(T, eta + 2.0 * h, x, m, sigma, eps, kij)
    f3 = _ares_eta(T, eta + 3.0 * h, x, m, sigma, eps, kij)
    f4 = _ares_eta(T, eta + 4.0 * h, x, m, sigma, eps, kij)

    (
        -25.0 * f0 +
        48.0 * f1 -
        36.0 * f2 +
        16.0 * f3 -
        3.0 * f4
    ) / (12.0 * h)
end

function _rho_from_eta(eta, T, x, m, sigma, eps)
    d = _diameters(T, sigma, eps)
    rho_a = eta / _eta_scale(x, m, d)
    rho_a * ANGSTROM3_PER_M3 / NAV
end

function _state_eta(T, eta, x, m, sigma, eps, M, kij)
    d = _diameters(T, sigma, eps)
    rho = _rho_from_eta(eta, T, x, m, sigma, eps)
    a = _ares_eta(T, eta, x, m, sigma, eps, kij)
    da = _deta_ares(T, eta, x, m, sigma, eps, kij)
    Z = 1.0 + eta * da

    (
        eta = eta,
        rho = rho,
        Z = Z,
        P = Z * R * T * rho,
        a = a,
        d = d
    )
end

function _eta_grid()
    v = Float64[]

    for i in 0:260
        push!(
            v,
            10.0^(
                -12.0 +
                i * (log10(ETA_MAX - 1.0e-6) + 12.0) / 260.0
            )
        )
    end

    for i in 0:320
        push!(v, 1.0e-8 + i * (ETA_MAX - 2.0e-8) / 320.0)
    end

    sort!(unique!(v))
end

const ETA_GRID = _eta_grid()

function _bisect_pressure(T, target, lo, hi, x, m, sigma, eps, M, kij)
    flo = _state_eta(T, lo, x, m, sigma, eps, M, kij).P - target

    for _ in 1:120
        mid = 0.5 * (lo + hi)
        sm = _state_eta(T, mid, x, m, sigma, eps, M, kij)
        fm = sm.P - target

        if abs(fm) <= max(1.0e-9 * target, 1.0e-3)
            return sm
        end

        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end

        abs(hi - lo) <= 1.0e-12 * max(1.0, mid) && return sm
    end

    _state_eta(T, 0.5 * (lo + hi), x, m, sigma, eps, M, kij)
end

function _pressure_roots(T, target, x, m, sigma, eps, M, kij)
    roots = NamedTuple[]
    previous_eta = ETA_GRID[1]
    previous = _state_eta(
        T, previous_eta, x, m, sigma, eps, M, kij
    ).P - target

    for eta in ETA_GRID[2:end]
        current = _state_eta(
            T, eta, x, m, sigma, eps, M, kij
        ).P - target

        if isfinite(previous) && isfinite(current)
            if previous == 0.0
                push!(
                    roots,
                    _state_eta(T, previous_eta, x, m, sigma, eps, M, kij)
                )
            elseif signbit(previous) != signbit(current)
                push!(
                    roots,
                    _bisect_pressure(
                        T, target, previous_eta, eta,
                        x, m, sigma, eps, M, kij
                    )
                )
            end
        end

        previous_eta = eta
        previous = current
    end

    filtered = NamedTuple[]

    for r in roots
        if r.eta > 0.0 &&
           r.eta < ETA_MAX &&
           r.Z > 0.0 &&
           isfinite(r.P) &&
           isfinite(r.a)
            push!(filtered, r)
        end
    end

    sort!(filtered, by = r -> r.eta)

    unique_roots = NamedTuple[]

    for r in filtered
        if isempty(unique_roots) ||
           abs(r.eta - unique_roots[end].eta) > 1.0e-8
            push!(unique_roots, r)
        end
    end

    unique_roots
end

function _select_root(roots, phase)
    isempty(roots) && return nothing

    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]

    best = roots[1]
    bestg = best.a + best.Z - 1.0 - log(best.Z)

    for r in roots[2:end]
        g = r.a + r.Z - 1.0 - log(r.Z)
        if g < bestg
            best = r
            bestg = g
        end
    end

    best
end

function _temperature_derivative_eta(T, eta, x, m, sigma, eps, kij)
    h = max(1.0e-4, 2.0e-4 * T)

    f1 = _ares_eta(T - 2.0 * h, eta, x, m, sigma, eps, kij)
    f2 = _ares_eta(T - h, eta, x, m, sigma, eps, kij)
    f3 = _ares_eta(T + h, eta, x, m, sigma, eps, kij)
    f4 = _ares_eta(T + 2.0 * h, eta, x, m, sigma, eps, kij)

    (f1 - 8.0 * f2 + 8.0 * f3 - f4) / (12.0 * h)
end

function _eta_temperature_derivative(T, eta, x, m, sigma, eps)
    d = _diameters(T, sigma, eps)
    dt = -0.36 .* sigma .* eps ./ T^2 .* exp.(-3.0 .* eps ./ T)
    scale = _eta_scale(x, m, d)
    scalet = PI6 * sum(
        x[i] * m[i] * 3.0 * d[i]^2 * dt[i]
        for i in eachindex(x)
    )
    eta * scalet / scale
end

function _temperature_derivative_rho(T, root, x, m, sigma, eps, kij)
    _temperature_derivative_eta(
        T, root.eta, x, m, sigma, eps, kij
    ) +
    _deta_ares(
        T, root.eta, x, m, sigma, eps, kij
    ) *
    _eta_temperature_derivative(
        T, root.eta, x, m, sigma, eps
    )
end

function _ares_at_rho(T, rho, x, m, sigma, eps, kij)
    d = _diameters(T, sigma, eps)
    eta = rho * NAV / ANGSTROM3_PER_M3 * _eta_scale(x, m, d)
    _ares_eta(T, eta, x, m, sigma, eps, kij)
end

function _composition_derivative(T, rho, x, m, sigma, eps, kij, k)
    h = max(1.0e-7, 2.0e-5 * max(x[k], 1.0))

    if x[k] > 2.0 * h
        xm2 = copy(x)
        xm1 = copy(x)
        xp1 = copy(x)
        xp2 = copy(x)

        xm2[k] -= 2.0 * h
        xm1[k] -= h
        xp1[k] += h
        xp2[k] += 2.0 * h

        return (
            _ares_at_rho(T, rho, xm2, m, sigma, eps, kij) -
            8.0 * _ares_at_rho(T, rho, xm1, m, sigma, eps, kij) +
            8.0 * _ares_at_rho(T, rho, xp1, m, sigma, eps, kij) -
            _ares_at_rho(T, rho, xp2, m, sigma, eps, kij)
        ) / (12.0 * h)
    end

    xp1 = copy(x)
    xp2 = copy(x)
    xp3 = copy(x)
    xp4 = copy(x)

    xp1[k] += h
    xp2[k] += 2.0 * h
    xp3[k] += 3.0 * h
    xp4[k] += 4.0 * h

    f0 = _ares_at_rho(T, rho, x, m, sigma, eps, kij)

    (
        -25.0 * f0 +
        48.0 * _ares_at_rho(T, rho, xp1, m, sigma, eps, kij) -
        36.0 * _ares_at_rho(T, rho, xp2, m, sigma, eps, kij) +
        16.0 * _ares_at_rho(T, rho, xp3, m, sigma, eps, kij) -
        3.0 * _ares_at_rho(T, rho, xp4, m, sigma, eps, kij)
    ) / (12.0 * h)
end

function _lnphi(T, root, x, m, sigma, eps, kij)
    dx = [
        _composition_derivative(
            T, root.rho, x, m, sigma, eps, kij, k
        )
        for k in eachindex(x)
    ]

    common = sum(x[k] * dx[k] for k in eachindex(x))

    [
        root.a + root.Z - 1.0 + dx[k] - common - log(root.Z)
        for k in eachindex(x)
    ]
end

function _failure_state(n)
    (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    x, m, sigma, eps, M, K = _validate_inputs(
        T, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )
    p = _phase_name(phase)

    roots = _pressure_roots(T, P, x, m, sigma, eps, M, K)
    root = _select_root(roots, p)
    root === nothing && return _failure_state(length(x))

    at = _temperature_derivative_rho(
        T, root, x, m, sigma, eps, K
    )

    H = R * T * (-T * at + root.Z - 1.0)
    S = R * (-T * at - root.a + log(root.Z))

    lnphi = _lnphi(T, root, x, m, sigma, eps, K)
    phi = exp.(lnphi)
    massrho = root.rho * sum(
        x[i] * M[i] for i in eachindex(x)
    ) / 1000.0

    good = isfinite(root.rho) &&
           isfinite(root.Z) &&
           root.Z > 0.0 &&
           isfinite(root.a) &&
           isfinite(H) &&
           isfinite(S) &&
           all(isfinite, lnphi)

    (
        rho_mol_m3 = root.rho,
        mass_density_kg_m3 = massrho,
        Z = root.Z,
        Ares_J_mol = R * T * root.a,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        lnphi = lnphi,
        phi = phi,
        converged = good
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    rho > 0.0 || throw(ArgumentError("density must be positive"))

    xv = _vector(x, "composition")
    x, m, sigma, eps, _, K = _validate_inputs(
        T, xv, m, sigma_A, epsilon_K,
        fill(1.0, length(xv)), kij
    )

    d = _diameters(T, sigma, eps)
    eta = rho * NAV / ANGSTROM3_PER_M3 * _eta_scale(x, m, d)

    if !(eta > 0.0 && eta < ETA_MAX)
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )
    end

    root = _state_eta(T, eta, x, m, sigma, eps, nothing, K)
    good = isfinite(root.P) &&
           isfinite(root.Z) &&
           root.Z > 0.0 &&
           isfinite(root.a)

    (
        P_Pa = root.P,
        Z = root.Z,
        Ares_J_mol = R * T * root.a,
        converged = good
    )
end

function _logsumexp(v)
    q = maximum(v)
    q + log(sum(exp.(v .- q)))
end

function _bubble_at_pressure(T, P, xl, m, sigma, eps, M, K)
    lroots = _pressure_roots(T, P, xl, m, sigma, eps, M, K)
    lroot = _select_root(lroots, "liquid")
    lroot === nothing && return nothing

    lnphil = _lnphi(T, lroot, xl, m, sigma, eps, K)
    y = copy(xl)

    for _ in 1:80
        vroots = _pressure_roots(T, P, y, m, sigma, eps, M, K)
        vroot = _select_root(vroots, "vapor")
        vroot === nothing && return nothing

        lnphiv = _lnphi(T, vroot, y, m, sigma, eps, K)
        lnraw = log.(xl) .+ lnphil .- lnphiv
        ynew = exp.(lnraw .- _logsumexp(lnraw))
        ymix = 0.5 .* y .+ 0.5 .* ynew

        if maximum(abs.(ymix .- y)) < 1.0e-10
            y = ymix
            break
        end

        y = ymix
    end

    vroots = _pressure_roots(T, P, y, m, sigma, eps, M, K)
    vroot = _select_root(vroots, "vapor")
    vroot === nothing && return nothing

    lnphiv = _lnphi(T, vroot, y, m, sigma, eps, K)
    residual = _logsumexp(log.(xl) .+ lnphil .- lnphiv)

    (
        residual = residual,
        y = y,
        rho_l = lroot.rho,
        rho_v = vroot.rho
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))

    xl, m, sigma, eps, M, K = _validate_inputs(
        T, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires a binary system"))

    all(v -> v > 0.0, xl) ||
        throw(ArgumentError("binary bubble-point composition must be interior"))

    pressures = 10.0 .^ range(-1.0, stop = 12.0, length = 81)
    previous = nothing
    previous_P = NaN

    for P in pressures
        result = _bubble_at_pressure(
            T, P, xl, m, sigma, eps, M, K
        )
        result === nothing && continue

        if previous !== nothing &&
           signbit(previous.residual) != signbit(result.residual)
            lo = previous_P
            hi = P
            rlo = previous

            for _ in 1:90
                mid = sqrt(lo * hi)
                rm = _bubble_at_pressure(
                    T, mid, xl, m, sigma, eps, M, K
                )
                rm === nothing && break

                if abs(rm.residual) < 1.0e-9
                    return (
                        P_Pa = mid,
                        y_vapor = rm.y ./ sum(rm.y),
                        rho_liquid_mol_m3 = rm.rho_l,
                        rho_vapor_mol_m3 = rm.rho_v,
                        converged = true
                    )
                end

                if signbit(rm.residual) == signbit(rlo.residual)
                    lo = mid
                    rlo = rm
                else
                    hi = mid
                end
            end

            mid = sqrt(lo * hi)
            rm = _bubble_at_pressure(
                T, mid, xl, m, sigma, eps, M, K
            )

            if rm !== nothing
                return (
                    P_Pa = mid,
                    y_vapor = rm.y ./ sum(rm.y),
                    rho_liquid_mol_m3 = rm.rho_l,
                    rho_vapor_mol_m3 = rm.rho_v,
                    converged = abs(rm.residual) < 1.0e-6
                )
            end
        end

        previous = result
        previous_P = P
    end

    (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

end