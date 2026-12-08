module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

const A0 = [
    0.9105631445, 0.6361281449, 2.6861347891,
   -26.547362491, 97.759208784, -159.59154087,
    91.297774084
]
const A1 = [
   -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481,
   -33.746922930
]
const A2 = [
   -0.0906148351, 0.4527842806, 0.5962700728,
   -1.7241829131, -4.1302112531, 13.776631870,
   -8.6728470368
]
const B0 = [
    0.7240946941, 2.2382791861, -4.0025849485,
   -21.003576815, 26.855641363, 206.55133841,
   -355.60235612
]
const B1 = [
   -0.5755498075, 0.6995095521, 3.8925673390,
   -17.215471648, 192.67226447, -161.82646165,
   -165.20769346
]
const B2 = [
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077
]

function _as_vector(v)
    v isa Number && return [Float64(v)]
    a = Float64.(collect(v))
    ndims(a) == 1 || throw(ArgumentError("component data must be vectors"))
    return a
end

function _matrix(v, n)
    v isa Number && n == 1 && return reshape([Float64(v)], 1, 1)
    a = Float64.(v)
    size(a) == (n, n) ||
        throw(ArgumentError("kij must be an $n x $n matrix"))
    return a
end

function _validate(T, x, m, sigma, epsilon, mw, kij)
    T isa Real && isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xx = _as_vector(x)
    mm = _as_vector(m)
    ss = _as_vector(sigma)
    ee = _as_vector(epsilon)
    ww = _as_vector(mw)

    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(ww) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xx) && all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition must contain a positive amount"))
    xx ./= sx

    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("m must contain finite positive values"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(ArgumentError("sigma_A must contain finite positive values"))
    all(isfinite, ee) && all(v -> v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K must contain finite positive values"))
    all(isfinite, ww) && all(v -> v > 0.0, ww) ||
        throw(ArgumentError("molar_mass_g_mol must contain finite positive values"))

    kk = _matrix(kij, n)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))

    for i in 1:n, j in 1:n
        abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must be symmetric"))
    end
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end

    return Float64(T), xx, mm, ss, ee, ww, kk
end

function _coeff(mbar, i, c0, c1, c2)
    q = (mbar - 1.0) / mbar
    return c0[i] + q * c1[i] + q * ((mbar - 2.0) / mbar) * c2[i]
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _helmholtz_eta(eta, T, x, m, sigma, epsilon, kij)
    eta > 0.0 && eta < 1.0 ||
        throw(DomainError(eta, "packing fraction must be between zero and one"))

    d = _diameters(T, sigma, epsilon)
    mbar = sum(x .* m)
    moments = [sum(x .* m .* d .^ n) for n in 0:3]

    xi0 = eta * moments[1] / moments[4]
    xi1 = eta * moments[2] / moments[4]
    xi2 = eta * moments[3] / moments[4]
    xi3 = eta
    om = 1.0 - xi3

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (xi3 * om^2) +
        (xi2^3 / xi3^2 - xi0) * log(om)
    ) / xi0

    gh = similar(d)
    for i in eachindex(d)
        q = d[i] / 2.0
        gh[i] =
            1.0 / om +
            q * 3.0 * xi2 / om^2 +
            q^2 * 2.0 * xi2^2 / om^3
    end

    ahc = mbar * ahs - sum(x .* (m .- 1.0) .* log.(gh))

    ac = [_coeff(mbar, i, A0, A1, A2) for i in 1:7]
    bc = [_coeff(mbar, i, B0, B1, B2) for i in 1:7]

    I1 = sum(ac[i] * eta^(i - 1) for i in 1:7)
    I2 = sum(bc[i] * eta^(i - 1) for i in 1:7)

    c1inv =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    c1 = 1.0 / c1inv

    rhoA = 6.0 * eta / (pi * moments[4])
    pair1 = 0.0
    pair2 = 0.0

    n = length(x)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        pair1 += w * (eij / T)
        pair2 += w * (eij / T)^2
    end

    adisp =
        -2.0 * pi * rhoA * I1 * pair1 -
        pi * rhoA * mbar * c1 * I2 * pair2

    return ahc + adisp
end

function _eta_from_rho(rho, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rhoA = rho * NAV / ANGSTROM3_PER_M3
    return pi / 6.0 * rhoA * sum(x .* m .* d.^3)
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rhoA = 6.0 * eta / (pi * sum(x .* m .* d.^3))
    return rhoA * ANGSTROM3_PER_M3 / NAV
end

function _derivative_eta(eta, T, x, m, sigma, epsilon, kij)
    h = min(1.0e-4, eta / 5.0, (1.0 - eta) / 5.0)
    f0 = _helmholtz_eta(eta, T, x, m, sigma, epsilon, kij)
    fm1 = _helmholtz_eta(eta - h, T, x, m, sigma, epsilon, kij)
    fp1 = _helmholtz_eta(eta + h, T, x, m, sigma, epsilon, kij)
    fm2 = _helmholtz_eta(eta - 2.0h, T, x, m, sigma, epsilon, kij)
    fp2 = _helmholtz_eta(eta + 2.0h, T, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
end

function _derivative_T(rho, T, x, m, sigma, epsilon, kij)
    h = min(max(1.0e-3, T * 1.0e-4), T / 5.0)

    function f(temp)
        eta = _eta_from_rho(rho, temp, x, m, sigma, epsilon)
        return _helmholtz_eta(eta, temp, x, m, sigma, epsilon, kij)
    end

    fm2 = f(T - 2.0h)
    fm1 = f(T - h)
    fp1 = f(T + h)
    fp2 = f(T + 2.0h)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
end

function _z_eta(eta, T, x, m, sigma, epsilon, kij)
    return 1.0 + eta * _derivative_eta(eta, T, x, m, sigma, epsilon, kij)
end

function _pressure_eta(eta, T, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
    return _z_eta(eta, T, x, m, sigma, epsilon, kij) * R * T * rho
end

function _composition_derivatives(rho, T, x, m, sigma, epsilon, kij)
    h = 1.0e-6
    out = zeros(Float64, length(x))

    for k in eachindex(x)
        xp2 = copy(x)
        xp1 = copy(x)
        xm1 = copy(x)
        xm2 = copy(x)

        xp2[k] += 2.0h
        xp1[k] += h
        xm1[k] -= h
        xm2[k] -= 2.0h

        out[k] = (
            _helmholtz_eta(
                _eta_from_rho(rho, T, xp2, m, sigma, epsilon),
                T, xp2, m, sigma, epsilon, kij
            ) -
            8.0 * _helmholtz_eta(
                _eta_from_rho(rho, T, xp1, m, sigma, epsilon),
                T, xp1, m, sigma, epsilon, kij
            ) +
            8.0 * _helmholtz_eta(
                _eta_from_rho(rho, T, xm1, m, sigma, epsilon),
                T, xm1, m, sigma, epsilon, kij
            ) -
            _helmholtz_eta(
                _eta_from_rho(rho, T, xm2, m, sigma, epsilon),
                T, xm2, m, sigma, epsilon, kij
            )
        ) / (12.0h)
    end

    return out
end

function _state_at_rho(rho, T, x, m, sigma, epsilon, kij)
    eta = _eta_from_rho(rho, T, x, m, sigma, epsilon)
    a = _helmholtz_eta(eta, T, x, m, sigma, epsilon, kij)
    z = _z_eta(eta, T, x, m, sigma, epsilon, kij)
    at = _derivative_T(rho, T, x, m, sigma, epsilon, kij)

    da = _composition_derivatives(rho, T, x, m, sigma, epsilon, kij)
    weighted = sum(x .* da)

    lnphi = [
        a + z - 1.0 + da[i] - weighted - log(z)
        for i in eachindex(x)
    ]

    return (
        rho = rho,
        Z = z,
        a = a,
        Ares = R * T * a,
        Hres = R * T * (-T * at + z - 1.0),
        Sres = R * (-T * at - a),
        lnphi = lnphi,
        phi = exp.(lnphi),
        eta = eta
    )
end

function _bisect_eta(lo, hi, target, T, x, m, sigma, epsilon, kij)
    flo = _pressure_eta(lo, T, x, m, sigma, epsilon, kij) - target

    for _ in 1:140
        mid = (lo + hi) / 2.0
        fm = _pressure_eta(mid, T, x, m, sigma, epsilon, kij) - target

        if abs(fm) <= max(abs(target) * 1.0e-11, 1.0e-5)
            return mid
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    return (lo + hi) / 2.0
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    emin = 1.0e-9
    ngrid = 900
    emax = ETA_MAX * (1.0 - 1.0e-10)

    grid = [
        exp(log(emin) + (i - 1) * (log(emax) - log(emin)) / (ngrid - 1))
        for i in 1:ngrid
    ]

    vals = [
        _pressure_eta(e, T, x, m, sigma, epsilon, kij) - P
        for e in grid
    ]

    roots = Float64[]

    for i in 1:(ngrid - 1)
        f1 = vals[i]
        f2 = vals[i + 1]

        if isfinite(f1) && isfinite(f2)
            if f1 == 0.0
                push!(roots, grid[i])
            elseif signbit(f1) != signbit(f2)
                push!(
                    roots,
                    _bisect_eta(
                        grid[i], grid[i + 1], P, T, x, m, sigma, epsilon, kij
                    )
                )
            end
        end
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-7
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _select_root(roots, phase, T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    ph = phase isa Symbol ? String(phase) : String(phase)

    ph == "vapor" && return first(roots)
    ph == "liquid" && return last(roots)

    ph == "stable" || throw(ArgumentError(
        "phase must be \"stable\", \"vapor\", or \"liquid\""
    ))

    length(roots) == 1 && return roots[1]

    best = first(roots)
    bestg = Inf

    for eta in roots
        rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
        st = _state_at_rho(rho, T, x, m, sigma, epsilon, kij)

        if st.Z > 0.0 && isfinite(st.Z)
            g = log(rho) + st.a + st.Z - 1.0 - log(st.Z)

            if g < bestg
                bestg = g
                best = eta
            end
        end
    end

    return best
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real &&
    isfinite(rho_mol_m3) &&
    rho_mol_m3 > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    n = length(_as_vector(x))
    T, xx, mm, ss, ee, _, kk =
        _validate(T_K, x, m, sigma_A, epsilon_K, ones(n), kij)

    st = _state_at_rho(rho_mol_m3, T, xx, mm, ss, ee, kk)
    p = st.Z * R * T * rho_mol_m3

    return (
        P_Pa = p,
        Z = st.Z,
        Ares_J_mol = st.Ares,
        converged = isfinite(p) && isfinite(st.Z) && st.Z > 0.0
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T, xx, mm, ss, ee, mw, kk =
        _validate(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    P_Pa isa Real && isfinite(P_Pa) && P_Pa > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P_Pa, xx, mm, ss, ee, kk)
    selected = _select_root(roots, ph, T, P_Pa, xx, mm, ss, ee, kk)

    if selected === nothing
        nanv = fill(NaN, length(xx))
        return (
            rho_mol_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = nanv,
            phi = nanv,
            converged = false
        )
    end

    rho = _rho_from_eta(selected, T, xx, mm, ss, ee)
    st = _state_at_rho(rho, T, xx, mm, ss, ee, kk)
    mass_density = rho * sum(xx .* mw) * 1.0e-3

    good =
        isfinite(rho) &&
        isfinite(mass_density) &&
        isfinite(st.Z) &&
        st.Z > 0.0 &&
        isfinite(st.Ares) &&
        isfinite(st.Hres) &&
        isfinite(st.Sres) &&
        all(isfinite, st.lnphi)

    return (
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
    lr = _density_roots(T, P, xl, m, sigma, epsilon, kij)
    isempty(lr) && return nothing

    rhol = _rho_from_eta(last(lr), T, xl, m, sigma, epsilon)
    sl = _state_at_rho(rhol, T, xl, m, sigma, epsilon, kij)

    y = copy(xl)
    iter_converged = false

    for _ in 1:180
        vr = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vr) && return nothing

        rhov = _rho_from_eta(first(vr), T, y, m, sigma, epsilon)
        sv = _state_at_rho(rhov, T, y, m, sigma, epsilon, kij)

        w = xl .* exp.(sl.lnphi .- sv.lnphi)
        yn = w ./ sum(w)

        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            iter_converged = true
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    vr = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(vr) && return nothing

    rhov = _rho_from_eta(first(vr), T, y, m, sigma, epsilon)
    sv = _state_at_rho(rhov, T, y, m, sigma, epsilon, kij)
    w = xl .* exp.(sl.lnphi .- sv.lnphi)
    residual = log(sum(w))

    return (
        residual = residual,
        y = w ./ sum(w),
        rho_liquid = rhol,
        rho_vapor = rhov,
        iter_converged = iter_converged
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T, xl, mm, ss, ee, mw, kk =
        _validate(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))
    0.0 < xl[1] < 1.0 ||
        throw(ArgumentError("bubble_point requires both liquid components"))

    lp = collect(range(log(100.0), log(5.0e8), length=100))
    ev = [
        _bubble_at_pressure(exp(v), T, xl, mm, ss, ee, kk)
        for v in lp
    ]

    lo = 0
    hi = 0

    for i in 1:(length(lp) - 1)
        a = ev[i]
        b = ev[i + 1]

        if a !== nothing &&
           b !== nothing &&
           isfinite(a.residual) &&
           isfinite(b.residual) &&
           signbit(a.residual) != signbit(b.residual)

            lo = i
            hi = i + 1
            break
        end
    end

    if lo == 0
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    flo = ev[lo].residual
    final = ev[lo]
    pfinal = exp(lp[lo])

    for _ in 1:100
        mid = (lp[lo] + lp[hi]) / 2.0
        pmid = exp(mid)
        emid = _bubble_at_pressure(pmid, T, xl, mm, ss, ee, kk)

        emid === nothing && break

        fm = emid.residual
        final = emid
        pfinal = pmid

        if abs(fm) < 1.0e-10
            break
        end

        if signbit(flo) == signbit(fm)
            lp[lo] = mid
            flo = fm
        else
            lp[hi] = mid
        end
    end

    return (
        P_Pa = pfinal,
        y_vapor = final.y,
        rho_liquid_mol_m3 = final.rho_liquid,
        rho_vapor_mol_m3 = final.rho_vapor,
        converged =
            isfinite(pfinal) &&
            all(isfinite, final.y) &&
            abs(sum(final.y) - 1.0) < 1.0e-8 &&
            isfinite(final.residual) &&
            abs(final.residual) < 1.0e-7
    )
end

end