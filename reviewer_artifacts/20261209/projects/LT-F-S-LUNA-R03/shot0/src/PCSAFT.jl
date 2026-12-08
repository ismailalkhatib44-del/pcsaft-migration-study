module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING = 0.7405

const A0 = [
    0.9105631445, 0.6361281449, 2.6861347891,
   -26.547362491, 97.759208784, -159.59154087, 91.297774084
]
const A1 = [
   -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481, -33.746922930
]
const A2 = [
   -0.0906148351, 0.4527842806, 0.5962700728,
   -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368
]
const B0 = [
    0.7240946941, 2.2382791861, -4.0025849485,
   -21.003576815, 26.855641363, 206.55133841, -355.60235612
]
const B1 = [
   -0.5755498075, 0.6995095521, 3.8925673390,
   -17.215471648, 192.67226447, -161.82646165, -165.20769346
]
const B2 = [
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077, -29.666905585
]

function _common_inputs(x, m, sigma, epsilon, kij)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))

    n = length(xv)
    n > 0 || throw(ArgumentError("composition must not be empty"))
    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    ndims(kij) == 2 || throw(ArgumentError("kij must be a square matrix"))
    size(kij, 1) == n && size(kij, 2) == n ||
        throw(ArgumentError("kij must have dimensions length(x) × length(x)"))

    all(isfinite, xv) && all(isfinite, mv) && all(isfinite, sv) &&
        all(isfinite, ev) || throw(ArgumentError("all inputs must be finite"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have positive sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("all epsilon_K values must be positive"))

    K = Float64.(kij)
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            scale = max(1.0, abs(K[i, j]), abs(K[j, i]))
            abs(K[i, j] - K[j, i]) <= 1.0e-10 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return xv, mv, sv, ev, K
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _packing(rho, x, m, d)
    rhoa = rho * NAV / ANGSTROM3_PER_M3
    zeta = zeros(Float64, 4)
    for n in 0:3
        s = 0.0
        for i in eachindex(x)
            s += x[i] * m[i] * d[i]^n
        end
        zeta[n + 1] = pi / 6.0 * rhoa * s
    end
    return rhoa, zeta
end

function _pair_g(d1, d2, zeta3, zeta2)
    q = d1 * d2 / (d1 + d2)
    return 1.0 / (1.0 - zeta3) +
           q * 3.0 * zeta2 / (1.0 - zeta3)^2 +
           q^2 * 2.0 * zeta2^2 / (1.0 - zeta3)^3
end

function _coefficients(mbar)
    aa = zeros(Float64, 7)
    bb = zeros(Float64, 7)
    u = (mbar - 1.0) / mbar
    v = (mbar - 2.0) / mbar
    for j in 1:7
        aa[j] = A0[j] + u * A1[j] + u * v * A2[j]
        bb[j] = B0[j] + u * B1[j] + u * v * B2[j]
    end
    return aa, bb
end

function _c1(mbar, eta)
    q = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    s = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    den = 1.0 + mbar * q + (1.0 - mbar) * s
    return 1.0 / den
end

function _ares(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return 0.0
    d = _diameters(T, sigma, epsilon)
    rhoa, zeta = _packing(rho, x, m, d)
    z0, z1, z2, z3 = zeta
    if !(isfinite(z3) && z3 > 0.0 && z3 < MAX_PACKING)
        return NaN
    end

    ahs = (
        3.0 * z1 * z2 / (1.0 - z3) +
        z2^3 / (z3 * (1.0 - z3)^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ach = (sum(x .* m)) * ahs
    for i in eachindex(x)
        gii = _pair_g(d[i], d[i], z3, z2)
        ach -= x[i] * (m[i] - 1.0) * log(gii)
    end

    mbar = sum(x .* m)
    eta = z3
    aa, bb = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    for j in 1:7
        p = j - 1
        I1 += aa[j] * eta^p
        I2 += bb[j] * eta^p
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in eachindex(x)
        for j in eachindex(x)
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            eij > 0.0 || return NaN
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            mix1 += weight * (eij / T)
            mix2 += weight * (eij / T)^2
        end
    end

    c1 = _c1(mbar, eta)
    adisp = -2.0 * pi * rhoa * I1 * mix1 -
            pi * rhoa * mbar * c1 * I2 * mix2
    return ach + adisp
end

function _max_density(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = (pi / 6.0) * sum(x .* m .* d.^3)
    return MAX_PACKING / denom / (NAV / ANGSTROM3_PER_M3)
end

function _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return 0.0
    a0 = _ares(T, rho, x, m, sigma, epsilon, kij)
    isfinite(a0) || return NaN

    rmax = _max_density(T, x, m, sigma, epsilon)
    h = min(max(2.0e-4 * rho, 1.0e-8), rho / 5.0, (rmax - rho) / 5.0)
    h > 0.0 || return NaN

    deriv = 0.0
    if rho - 2.0h > 0.0 && rho + 2.0h < rmax
        fm2 = _ares(T, rho - 2.0h, x, m, sigma, epsilon, kij)
        fm1 = _ares(T, rho - h, x, m, sigma, epsilon, kij)
        fp1 = _ares(T, rho + h, x, m, sigma, epsilon, kij)
        fp2 = _ares(T, rho + 2.0h, x, m, sigma, epsilon, kij)
        deriv = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
    elseif rho + 4.0h < rmax
        f1 = _ares(T, rho + h, x, m, sigma, epsilon, kij)
        f2 = _ares(T, rho + 2.0h, x, m, sigma, epsilon, kij)
        f3 = _ares(T, rho + 3.0h, x, m, sigma, epsilon, kij)
        f4 = _ares(T, rho + 4.0h, x, m, sigma, epsilon, kij)
        deriv = (-25.0 * a0 + 48.0 * f1 - 36.0 * f2 + 16.0 * f3 - 3.0 * f4) / (12.0h)
    else
        f1 = _ares(T, rho - h, x, m, sigma, epsilon, kij)
        f2 = _ares(T, rho - 2.0h, x, m, sigma, epsilon, kij)
        f3 = _ares(T, rho - 3.0h, x, m, sigma, epsilon, kij)
        f4 = _ares(T, rho - 4.0h, x, m, sigma, epsilon, kij)
        deriv = (25.0 * a0 - 48.0 * f1 + 36.0 * f2 - 16.0 * f3 + 3.0 * f4) / (12.0h)
    end

    Z = 1.0 + rho * deriv
    return Z * R * T * rho
end

function _bisect_density(T, P, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_at_density(T, lo, x, m, sigma, epsilon, kij) - P
    fhi = _pressure_at_density(T, hi, x, m, sigma, epsilon, kij) - P
    isfinite(flo) && isfinite(fhi) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    flo * fhi <= 0.0 || return NaN

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fmid = _pressure_at_density(T, mid, x, m, sigma, epsilon, kij) - P
        isfinite(fmid) || return NaN
        if abs(fmid) <= max(1.0e-7 * P, 1.0e-3)
            return mid
        end
        if flo * fmid <= 0.0
            hi = mid
            fhi = fmid
        else
            lo = mid
            flo = fmid
        end
        abs(hi - lo) <= 1.0e-11 * max(mid, 1.0) && return 0.5 * (lo + hi)
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    rmax = _max_density(T, x, m, sigma, epsilon) * 0.999999
    rmin = max(P / (R * T) * 1.0e-8, 1.0e-10)
    rmin < rmax || return Float64[]

    grid = exp.(range(log(rmin), log(rmax), length=260))
    roots = Float64[]
    prev_r = grid[1]
    prev_f = _pressure_at_density(T, prev_r, x, m, sigma, epsilon, kij) - P
    prev_ok = isfinite(prev_f)

    for r in grid[2:end]
        f = _pressure_at_density(T, r, x, m, sigma, epsilon, kij) - P
        ok = isfinite(f)
        if ok && prev_ok
            if f == 0.0
                push!(roots, r)
            elseif prev_f == 0.0
                push!(roots, prev_r)
            elseif f * prev_f < 0.0
                root = _bisect_density(T, P, prev_r, r, x, m, sigma, epsilon, kij)
                isfinite(root) && push!(roots, root)
            end
        end
        prev_r = r
        prev_f = f
        prev_ok = ok
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-6 * max(r, 1.0) ||
            continue
        push!(unique_roots, r)
    end
    return unique_roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z, at)
    n = length(x)
    partial = zeros(Float64, n)
    for k in 1:n
        h = max(1.0e-6, 1.0e-5 * max(1.0, abs(x[k])))
        if x[k] > 4.0h
            xm2 = copy(x); xm2[k] -= 2.0h
            xm1 = copy(x); xm1[k] -= h
            xp1 = copy(x); xp1[k] += h
            xp2 = copy(x); xp2[k] += 2.0h
            partial[k] = (
                _ares(T, rho, xm2, m, sigma, epsilon, kij) -
                8.0 * _ares(T, rho, xm1, m, sigma, epsilon, kij) +
                8.0 * _ares(T, rho, xp1, m, sigma, epsilon, kij) -
                _ares(T, rho, xp2, m, sigma, epsilon, kij)
            ) / (12.0h)
        else
            xp1 = copy(x); xp1[k] += h
            xp2 = copy(x); xp2[k] += 2.0h
            xp3 = copy(x); xp3[k] += 3.0h
            xp4 = copy(x); xp4[k] += 4.0h
            f0 = _ares(T, rho, x, m, sigma, epsilon, kij)
            partial[k] = (
                -25.0 * f0 +
                48.0 * _ares(T, rho, xp1, m, sigma, epsilon, kij) -
                36.0 * _ares(T, rho, xp2, m, sigma, epsilon, kij) +
                16.0 * _ares(T, rho, xp3, m, sigma, epsilon, kij) -
                3.0 * _ares(T, rho, xp4, m, sigma, epsilon, kij)
            ) / (12.0h)
        end
    end

    weighted = sum(x .* partial)
    lnφ = zeros(Float64, n)
    for k in 1:n
        lnφ[k] = at + (Z - 1.0) + partial[k] - weighted - log(Z)
    end
    return lnφ
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev, K = _common_inputs(x, m, sigma_A, epsilon_K, kij)
    mm = Float64.(collect(molar_mass_g_mol))
    length(mm) == length(xv) || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    isempty(roots) && return _failed_state(length(xv))

    rho = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    elseif length(roots) == 1
        roots[1]
    else
        scores = [
            _ares(T, r, xv, mv, sv, ev, K) +
            log(r) +
            (_pressure_at_density(T, r, xv, mv, sv, ev, K) / (R * T * r)) - 1.0
            for r in roots
        ]
        roots[argmin(scores)]
    end

    at = _ares(T, rho, xv, mv, sv, ev, K)
    Pcalc = _pressure_at_density(T, rho, xv, mv, sv, ev, K)
    Z = Pcalc / (R * T * rho)
    isfinite(at) && isfinite(Z) || return _failed_state(length(xv))

    ht = max(1.0e-3, 2.0e-4 * T)
    if T - 2.0ht > 0.0
        am2 = _ares(T - 2.0ht, rho, xv, mv, sv, ev, K)
        am1 = _ares(T - ht, rho, xv, mv, sv, ev, K)
        ap1 = _ares(T + ht, rho, xv, mv, sv, ev, K)
        ap2 = _ares(T + 2.0ht, rho, xv, mv, sv, ev, K)
        datdT = (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0ht)
    else
        ap1 = _ares(T + ht, rho, xv, mv, sv, ev, K)
        ap2 = _ares(T + 2.0ht, rho, xv, mv, sv, ev, K)
        ap3 = _ares(T + 3.0ht, rho, xv, mv, sv, ev, K)
        ap4 = _ares(T + 4.0ht, rho, xv, mv, sv, ev, K)
        datdT = (-25.0 * at + 48.0 * ap1 - 36.0 * ap2 + 16.0 * ap3 - 3.0 * ap4) / (12.0ht)
    end

    lnφ = _lnphi(T, rho, xv, mv, sv, ev, K, Z, at)
    φ = exp.(lnφ)
    Ares = R * T * at
    Hres = R * T * (-T * datdT + Z - 1.0)
    Sres = R * (-T * datdT - at + log(Z))
    massrho = rho * sum(xv .* mm) / 1000.0

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = massrho,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnφ,
        phi = φ,
        converged = true
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    xv, mv, sv, ev, K = _common_inputs(x, m, sigma_A, epsilon_K, kij)
    at = _ares(T, rho, xv, mv, sv, ev, K)
    P = _pressure_at_density(T, rho, xv, mv, sv, ev, K)
    if !(isfinite(at) && isfinite(P) && P > 0.0)
        return (P_Pa = NaN, Z = NaN, Ares_J_mol = NaN, converged = false)
    end
    Z = P / (R * T * rho)
    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = R * T * at,
        converged = true
    )
end

function _bubble_at(T, P, xl, m, sigma, epsilon, kij)
    roots = _density_roots(T, P, xl, m, sigma, epsilon, kij)
    length(roots) >= 2 || return nothing

    rv = roots[1]
    rl = roots[end]
    av = _ares(T, rv, xl, m, sigma, epsilon, kij)
    al = _ares(T, rl, xl, m, sigma, epsilon, kij)
    zv = _pressure_at_density(T, rv, xl, m, sigma, epsilon, kij) / (R * T * rv)
    zl = _pressure_at_density(T, rl, xl, m, sigma, epsilon, kij) / (R * T * rl)
    isfinite(av) && isfinite(al) && isfinite(zv) && isfinite(zl) || return nothing

    lnv = _lnphi(T, rv, xl, m, sigma, epsilon, kij, zv, av)
    lnl = _lnphi(T, rl, xl, m, sigma, epsilon, kij, zl, al)
    ratio = zeros(Float64, 2)
    for i in 1:2
        ratio[i] = xl[i] * exp(clamp(lnl[i] - lnv[i], -700.0, 700.0))
    end
    total = sum(ratio)
    isfinite(total) && total > 0.0 || return nothing
    y = ratio ./ total
    return (f = total - 1.0, y = y, rho_l = rl, rho_v = rv)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    length(x_liquid) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))

    xl, mv, sv, ev, K = _common_inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    mm = Float64.(collect(molar_mass_g_mol))
    length(mm) == 2 || throw(ArgumentError("molar_mass_g_mol must have length two"))
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be finite and positive"))

    pressures = exp.(range(log(1.0e-2), log(1.0e10), length=80))
    previous = nothing
    bracket = nothing

    for P in pressures
        current = _bubble_at(T, P, xl, mv, sv, ev, K)
        current === nothing && continue
        if current.f == 0.0
            return (
                P_Pa = P,
                y_vapor = current.y,
                rho_liquid_mol_m3 = current.rho_l,
                rho_vapor_mol_m3 = current.rho_v,
                converged = true
            )
        end
        if previous !== nothing && previous.f * current.f < 0.0
            bracket = (previous.P, P, previous, current)
            break
        end
        previous = (P = P, f = current.f, y = current.y,
                    rho_l = current.rho_l, rho_v = current.rho_v)
    end

    bracket === nothing && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    plo, phi, elo, ehi = bracket
    best = elo
    for _ in 1:80
        pmid = sqrt(plo * phi)
        emid = _bubble_at(T, pmid, xl, mv, sv, ev, K)
        emid === nothing && break
        best = emid
        abs(emid.f) < 1.0e-9 && return (
            P_Pa = pmid,
            y_vapor = emid.y,
            rho_liquid_mol_m3 = emid.rho_l,
            rho_vapor_mol_m3 = emid.rho_v,
            converged = true
        )
        if elo.f * emid.f <= 0.0
            phi = pmid
            ehi = emid
        else
            plo = pmid
            elo = emid
        end
        abs(log(phi / plo)) < 1.0e-9 && break
    end

    Pfinal = sqrt(plo * phi)
    afinal = _bubble_at(T, Pfinal, xl, mv, sv, ev, K)
    afinal === nothing && (afinal = best)
    return (
        P_Pa = Pfinal,
        y_vapor = afinal.y,
        rho_liquid_mol_m3 = afinal.rho_l,
        rho_vapor_mol_m3 = afinal.rho_v,
        converged = abs(afinal.f) < 1.0e-6
    )
end

end