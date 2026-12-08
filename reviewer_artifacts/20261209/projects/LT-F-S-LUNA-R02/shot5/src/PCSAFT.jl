module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491, 97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629, -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815, 26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648, 192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974, -38.804430052, 93.626774077]

_vec(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _kij(v, n)
    if v isa Number
        n == 1 || throw(ArgumentError("kij must be an n x n matrix"))
        return reshape([Float64(v)], 1, 1)
    end
    a = Float64.(v)
    size(a) == (n, n) || throw(ArgumentError("kij must be an $n x $n matrix"))
    return a
end

function _validate(T, x, m, sigma, epsilon, mw, kij)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))

    xx = _vec(x)
    mm = _vec(m)
    ss = _vec(sigma)
    ee = _vec(epsilon)
    ww = _vec(mw)

    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(ww) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xx) && all(>=(0.0), xx) || throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition must contain a positive amount"))
    xx ./= sx

    all(isfinite, mm) && all(>(0.0), mm) || throw(ArgumentError("m must contain finite positive values"))
    all(isfinite, ss) && all(>(0.0), ss) || throw(ArgumentError("sigma_A must contain finite positive values"))
    all(isfinite, ee) && all(>(0.0), ee) || throw(ArgumentError("epsilon_K must contain finite positive values"))
    all(isfinite, ww) && all(>(0.0), ww) || throw(ArgumentError("molar masses must contain finite positive values"))

    kk = _kij(kij, n)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n, j in 1:n
        abs(kk[i, j] - kk[j, i]) <= 1.0e-10 || throw(ArgumentError("kij must be symmetric"))
    end
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 || throw(ArgumentError("kij must have a zero diagonal"))
    end

    return Float64(T), xx, mm, ss, ee, ww, kk
end

function _coef(mbar, i, c0, c1, c2)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar
    c0[i] + q1 * c1[i] + q1 * q2 * c2[i]
end

_diameters(T, sigma, epsilon) = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _core(eta, T, x, m, sigma, epsilon, kij)
    eta > 0.0 && eta < ETA_MAX || throw(DomainError(eta, "packing fraction is outside the physical range"))

    d = _diameters(T, sigma, epsilon)
    mbar = sum(x .* m)
    moments = [sum(x .* m .* d .^ n) for n in 0:3]
    c0 = moments[1] / moments[4]
    c1m = moments[2] / moments[4]
    c2m = moments[3] / moments[4]
    q = 1.0 - eta

    ahs = (
        3.0 * eta * c1m * c2m / q +
        eta * c2m^3 / q^2 +
        (c2m^3 - c0) * log(q)
    ) / c0

    dahs = (
        3.0 * c1m * c2m / q^2 +
        c2m^3 * (1.0 + eta) / q^3 -
        (c2m^3 - c0) / q
    ) / c0

    gh = similar(d)
    for i in eachindex(d)
        u = d[i] / 2.0
        gh[i] = 1.0 / q + 3.0 * u * eta * c2m / q^2 + 2.0 * u^2 * eta^2 * c2m^2 / q^3
    end

    ahc = mbar * ahs - sum(x .* (m .- 1.0) .* log.(gh))
    dgh = similar(d)
    for i in eachindex(d)
        u = d[i] / 2.0
        dgh[i] =
            1.0 / q^2 +
            3.0 * u * c2m * (1.0 + eta) / q^3 +
            2.0 * u^2 * c2m^2 * eta * (2.0 + eta) / q^4
    end
    dahc = mbar * dahs - sum(x .* (m .- 1.0) .* dgh ./ gh)

    ac = [_coef(mbar, i, A0, A1, A2) for i in 1:7]
    bc = [_coef(mbar, i, B0, B1, B2) for i in 1:7]
    I1 = sum(ac[i] * eta^(i - 1) for i in 1:7)
    I2 = sum(bc[i] * eta^(i - 1) for i in 1:7)
    dI1 = sum((i - 1) * ac[i] * eta^(i - 2) for i in 2:7)
    dI2 = sum((i - 1) * bc[i] * eta^(i - 2) for i in 2:7)

    n1 = 8.0 * eta - 2.0 * eta^2
    dn1 = 8.0 - 4.0 * eta
    f1 = n1 / q^4
    df1 = dn1 / q^4 + 4.0 * n1 / q^5

    n2 = 20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4
    dn2 = 20.0 - 54.0 * eta + 36.0 * eta^2 - 8.0 * eta^3
    den = q * (2.0 - eta)
    dden = -3.0 + 2.0 * eta
    f2 = n2 / den^2
    df2 = dn2 / den^2 - 2.0 * n2 * dden / den^3

    cinv = 1.0 + mbar * f1 + (1.0 - mbar) * f2
    dcinv = mbar * df1 + (1.0 - mbar) * df2
    cdisp = 1.0 / cinv
    dcdisp = -dcinv / cinv^2

    rhoA = 6.0 * eta / (pi * moments[4])
    pair1 = 0.0
    pair2 = 0.0
    ncomp = length(x)
    for i in 1:ncomp, j in 1:ncomp
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        pair1 += w * eij / T
        pair2 += w * (eij / T)^2
    end

    adisp = -12.0 * eta * I1 * pair1 / moments[4] -
        6.0 * eta * mbar * cdisp * I2 * pair2 / moments[4]
    dadisp = -12.0 * (I1 + eta * dI1) * pair1 / moments[4] -
        6.0 * mbar * pair2 *
        (cdisp * I2 + eta * dcdisp * I2 + eta * cdisp * dI2) / moments[4]

    (a = ahc + adisp, da = dahc + dadisp)
end

function _eta_from_rho(rho, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rhoA = rho * NAV / ANGSTROM3_PER_M3
    pi / 6.0 * rhoA * sum(x .* m .* d.^3)
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rhoA = 6.0 * eta / (pi * sum(x .* m .* d.^3))
    rhoA * ANGSTROM3_PER_M3 / NAV
end

function _a_at_rho(rho, T, x, m, sigma, epsilon, kij)
    eta = _eta_from_rho(rho, T, x, m, sigma, epsilon)
    _core(eta, T, x, m, sigma, epsilon, kij).a
end

function _temperature_derivative(rho, T, x, m, sigma, epsilon, kij)
    h = min(max(1.0e-3, T * 1.0e-4), T / 5.0)
    f(t) = _a_at_rho(rho, t, x, m, sigma, epsilon, kij)
    (f(T - 2.0h) - 8.0 * f(T - h) + 8.0 * f(T + h) - f(T + 2.0h)) / (12.0h)
end

function _composition_derivatives(rho, T, x, m, sigma, epsilon, kij)
    h = 1.0e-6
    out = zeros(Float64, length(x))
    for k in eachindex(x)
        xp2 = copy(x); xp1 = copy(x); xm1 = copy(x); xm2 = copy(x)
        xp2[k] += 2.0h
        xp1[k] += h
        xm1[k] -= h
        xm2[k] -= 2.0h
        out[k] = (
            _a_at_rho(rho, T, xp2, m, sigma, epsilon, kij) -
            8.0 * _a_at_rho(rho, T, xp1, m, sigma, epsilon, kij) +
            8.0 * _a_at_rho(rho, T, xm1, m, sigma, epsilon, kij) -
            _a_at_rho(rho, T, xm2, m, sigma, epsilon, kij)
        ) / (12.0h)
    end
    out
end

function _state_at_rho(rho, T, x, m, sigma, epsilon, kij)
    eta = _eta_from_rho(rho, T, x, m, sigma, epsilon)
    core = _core(eta, T, x, m, sigma, epsilon, kij)
    z = 1.0 + eta * core.da
    at = _temperature_derivative(rho, T, x, m, sigma, epsilon, kij)

    if z > 0.0 && isfinite(z)
        da = _composition_derivatives(rho, T, x, m, sigma, epsilon, kij)
        weighted = sum(x .* da)
        lnphi = [core.a + z - 1.0 + da[i] - weighted - log(z) for i in eachindex(x)]
        phi = exp.(lnphi)
    else
        lnphi = fill(NaN, length(x))
        phi = fill(NaN, length(x))
    end

    (
        rho = rho,
        eta = eta,
        Z = z,
        a = core.a,
        Ares = R * T * core.a,
        Hres = R * T * (-T * at + z - 1.0),
        Sres = R * (-T * at - core.a),
        lnphi = lnphi,
        phi = phi
    )
end

_pressure_eta(eta, T, x, m, sigma, epsilon, kij) =
    (1.0 + eta * _core(eta, T, x, m, sigma, epsilon, kij).da) *
    R * T * _rho_from_eta(eta, T, x, m, sigma, epsilon)

function _bisect_eta(lo, hi, target, T, x, m, sigma, epsilon, kij)
    flo = _pressure_eta(lo, T, x, m, sigma, epsilon, kij) - target
    for _ in 1:120
        mid = (lo + hi) / 2.0
        fm = _pressure_eta(mid, T, x, m, sigma, epsilon, kij) - target
        if abs(fm) <= max(abs(target) * 1.0e-12, 1.0e-5)
            return mid
        end
        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    (lo + hi) / 2.0
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    ngrid = 500
    emin = 1.0e-9
    emax = ETA_MAX * (1.0 - 1.0e-10)
    grid = [exp(log(emin) + (i - 1) * (log(emax) - log(emin)) / (ngrid - 1)) for i in 1:ngrid]
    vals = [_pressure_eta(e, T, x, m, sigma, epsilon, kij) - P for e in grid]
    roots = Float64[]

    for i in 1:(ngrid - 1)
        f1 = vals[i]
        f2 = vals[i + 1]
        if isfinite(f1) && isfinite(f2)
            if f1 == 0.0
                push!(roots, grid[i])
            elseif signbit(f1) != signbit(f2)
                push!(roots, _bisect_eta(grid[i], grid[i + 1], P, T, x, m, sigma, epsilon, kij))
            end
        end
    end

    sort!(roots)
    result = Float64[]
    for r in roots
        isempty(result) || abs(r - result[end]) <= 1.0e-7 || push!(result, r)
        isempty(result) && push!(result, r)
    end
    result
end

function _select_root(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    ph = phase isa Symbol ? String(phase) : String(phase)
    ph == "vapor" && return first(roots)
    ph == "liquid" && return last(roots)
    ph == "stable" || throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    length(roots) == 1 && return roots[1]

    best = first(roots)
    bestg = Inf
    for eta in roots
        rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
        st = _state_at_rho(rho, T, x, m, sigma, epsilon, kij)
        if st.Z > 0.0
            g = log(rho) + st.a + st.Z - 1.0 - log(st.Z)
            if g < bestg
                bestg = g
                best = eta
            end
        end
    end
    best
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 || throw(ArgumentError("rho_mol_m3 must be finite and positive"))
    n = length(_vec(x))
    T, xx, mm, ss, ee, _, kk = _validate(T_K, x, m, sigma_A, epsilon_K, ones(n), kij)
    eta = _eta_from_rho(rho_mol_m3, T, xx, mm, ss, ee)
    if !(eta > 0.0 && eta < ETA_MAX)
        return (P_Pa = NaN, Z = NaN, Ares_J_mol = NaN, converged = false)
    end
    st = _state_at_rho(rho_mol_m3, T, xx, mm, ss, ee, kk)
    p = st.Z * R * T * rho_mol_m3
    (P_Pa = p, Z = st.Z, Ares_J_mol = st.Ares, converged = isfinite(p) && st.Z > 0.0)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, mw, kk = _validate(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    isfinite(P_Pa) && P_Pa > 0.0 || throw(ArgumentError("P_Pa must be finite and positive"))
    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") || throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P_Pa, xx, mm, ss, ee, kk)
    selected = _select_root(roots, ph, T, xx, mm, ss, ee, kk)
    if selected === nothing
        n = length(xx)
        return (
            rho_mol_m3 = NaN, mass_density_kg_m3 = NaN, Z = NaN,
            Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
            lnphi = fill(NaN, n), phi = fill(NaN, n), converged = false
        )
    end

    rho = _rho_from_eta(selected, T, xx, mm, ss, ee)
    st = _state_at_rho(rho, T, xx, mm, ss, ee, kk)
    mass_density = rho * sum(xx .* mw) * 1.0e-3
    good = isfinite(rho) && isfinite(mass_density) && isfinite(st.Z) && st.Z > 0.0 &&
        isfinite(st.Ares) && isfinite(st.Hres) && isfinite(st.Sres) &&
        all(isfinite, st.lnphi)

    (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = mass_density,
        Z = st.Z,
        Ares_J_mol = st.Ares,
        Hres_J_mol = st.Hres,
        Sres_J_mol_K = st.Sres,
        lnphi = st.lnphi,
        phi = st.phi,
        converged = good
    )
end

function _bubble_at_pressure(P, T, xl, m, sigma, epsilon, kij)
    roots_l = _density_roots(T, P, xl, m, sigma, epsilon, kij)
    isempty(roots_l) && return nothing
    rhol = _rho_from_eta(last(roots_l), T, xl, m, sigma, epsilon)
    sl = _state_at_rho(rhol, T, xl, m, sigma, epsilon, kij)

    y = copy(xl)
    iter_ok = false
    for _ in 1:150
        roots_v = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(roots_v) && return nothing
        rhov = _rho_from_eta(first(roots_v), T, y, m, sigma, epsilon)
        sv = _state_at_rho(rhov, T, y, m, sigma, epsilon, kij)
        w = xl .* exp.(sl.lnphi .- sv.lnphi)
        yn = w ./ sum(w)
        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            iter_ok = true
            break
        end
        y = 0.5 .* y .+ 0.5 .* yn
    end

    roots_v = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(roots_v) && return nothing
    rhov = _rho_from_eta(first(roots_v), T, y, m, sigma, epsilon)
    sv = _state_at_rho(rhov, T, y, m, sigma, epsilon, kij)
    w = xl .* exp.(sl.lnphi .- sv.lnphi)
    (residual = log(sum(w)), y = w ./ sum(w), rho_liquid = rhol, rho_vapor = rhov, iter_ok = iter_ok)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T, xl, mm, ss, ee, _, kk = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(xl) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))
    0.0 < xl[1] < 1.0 || throw(ArgumentError("bubble_point requires both liquid components"))

    grid = collect(range(log(100.0), log(5.0e8), length = 80))
    vals = [_bubble_at_pressure(exp(p), T, xl, mm, ss, ee, kk) for p in grid]
    lo = 0
    hi = 0
    for i in 1:(length(grid) - 1)
        a = vals[i]; b = vals[i + 1]
        if a !== nothing && b !== nothing && signbit(a.residual) != signbit(b.residual)
            lo = i; hi = i + 1
            break
        end
    end

    if lo == 0
        return (P_Pa = NaN, y_vapor = fill(NaN, 2), rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN, converged = false)
    end

    flo = vals[lo].residual
    final = vals[lo]
    pfinal = exp(grid[lo])
    for _ in 1:90
        mid = (grid[lo] + grid[hi]) / 2.0
        emid = _bubble_at_pressure(exp(mid), T, xl, mm, ss, ee, kk)
        emid === nothing && break
        fm = emid.residual
        final = emid
        pfinal = exp(mid)
        abs(fm) < 1.0e-10 && break
        if signbit(flo) == signbit(fm)
            grid[lo] = mid
            flo = fm
        else
            grid[hi] = mid
        end
    end

    (
        P_Pa = pfinal,
        y_vapor = final.y,
        rho_liquid_mol_m3 = final.rho_liquid,
        rho_vapor_mol_m3 = final.rho_vapor,
        converged = final.iter_ok && isfinite(pfinal) && all(isfinite, final.y) &&
            abs(sum(final.y) - 1.0) < 1.0e-8 && abs(final.residual) < 1.0e-7
    )
end

end