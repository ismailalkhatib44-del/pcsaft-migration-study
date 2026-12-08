module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.7404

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

function _inputs(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n ||
        throw(DimensionMismatch("m and x must have the same length"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have the same length"))

    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive and finite"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive and finite"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("epsilon/k values must be positive and finite"))

    kv = Float64.(kij)
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))

    return T, xv, mv, sv, ev, kv
end

_diameters(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _coefficients(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    for q in 1:7
        a[q] = A0[q] + f1 * A1[q] + f2 * A2[q]
        b[q] = B0[q] + f1 * B1[q] + f2 * B2[q]
    end
    return a, b
end

function _moments(rho_num, x, m, d)
    z = zeros(Float64, 4)
    pref = pi * rho_num / 6.0
    for q in 0:3
        z[q + 1] = pref * sum(x .* m .* d.^q)
    end
    return z
end

function _contact(di, dj, z)
    eta = z[4]
    q = di * dj / (di + dj)
    return 1.0 / (1.0 - eta) +
           q * 3.0 * z[3] / (1.0 - eta)^2 +
           q^2 * 2.0 * z[3]^2 / (1.0 - eta)^3
end

function _ahs(z)
    z0, z1, z2, eta = z
    l = log1p(-eta)
    return (
        3.0 * z1 * z2 / (1.0 - eta) +
        z2^3 / (eta * (1.0 - eta)^2) +
        (z2^3 / eta^2 - z0) * l
    ) / z0
end

function _c1_c2(eta, mbar)
    q1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    q2 = (
        20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4
    ) / ((1.0 - eta) * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + mbar * q1 + (1.0 - mbar) * q2)

    dq1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5
    dq2 = (
        2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0
    ) / ((1.0 - eta) * (2.0 - eta))^3
    c2 = -c1^2 * (mbar * dq1 + (1.0 - mbar) * dq2)
    return c1, c2
end

function _dispersion_sums(T, x, m, sigma, epsilon, kij)
    s1 = 0.0
    s2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij_T = sqrt(epsilon[i] * epsilon[j]) *
                (1.0 - kij[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += w * eij_T
        s2 += w * eij_T^2
    end
    return s1, s2
end

function _poly_integrals(eta, mbar)
    a, b = _coefficients(mbar)
    i1 = 0.0
    i2 = 0.0
    de1 = 0.0
    de2 = 0.0
    for q in 0:6
        ep = eta^q
        i1 += a[q + 1] * ep
        i2 += b[q + 1] * ep
        de1 += (q + 1) * a[q + 1] * ep
        de2 += (q + 1) * b[q + 1] * ep
    end
    return i1, i2, de1, de2
end

function _ares_core(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    rho_num = rho_mol * N_A * 1.0e-30
    d = _diameters(T, sigma, epsilon)
    zmom = _moments(rho_num, x, m, d)
    eta = zmom[4]
    0.0 < eta < ETA_LIMIT || return NaN

    mbar = dot(x, m)
    ahc = mbar * _ahs(zmom)
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) *
               log(_contact(d[i], d[i], zmom))
    end

    i1, i2, _, _ = _poly_integrals(eta, mbar)
    c1, _ = _c1_c2(eta, mbar)
    mix1, mix2 = _dispersion_sums(T, x, m, sigma, epsilon, kij)

    adisp = -2.0 * pi * rho_num * i1 * mix1 -
            pi * rho_num * mbar * c1 * i2 * mix2
    return ahc + adisp
end

function _zfactor(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_num = rho_mol * N_A * 1.0e-30
    d = _diameters(T, sigma, epsilon)
    zmom = _moments(rho_num, x, m, d)
    z0, z1, z2, eta = zmom
    0.0 < eta < ETA_LIMIT || return NaN

    mbar = dot(x, m)
    zhs = eta / (1.0 - eta) +
          3.0 * z1 * z2 / (z0 * (1.0 - eta)^2) +
          (3.0 - eta) * z2^3 / (z0 * (1.0 - eta)^3)

    zhc = mbar * zhs
    for i in eachindex(x)
        q = d[i] / 2.0
        gii = _contact(d[i], d[i], zmom)
        rhodg = eta / (1.0 - eta)^2 +
                q * (
                    3.0 * z2 / (1.0 - eta)^2 +
                    6.0 * z2 * eta / (1.0 - eta)^3
                ) +
                q^2 * (
                    4.0 * z2^2 / (1.0 - eta)^3 +
                    6.0 * z2^2 * eta / (1.0 - eta)^4
                )
        zhc -= x[i] * (m[i] - 1.0) * rhodg / gii
    end

    i1, i2, de1, de2 = _poly_integrals(eta, mbar)
    c1, c2 = _c1_c2(eta, mbar)
    mix1, mix2 = _dispersion_sums(T, x, m, sigma, epsilon, kij)

    zdisp = -2.0 * pi * rho_num * de1 * mix1 -
            pi * rho_num * mbar *
            (c1 * de2 + c2 * eta * i2) * mix2

    return 1.0 + zhc + zdisp
end

function _raw_pressure(T, rho, x, m, sigma, epsilon, kij)
    z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * z, z
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv =
        _inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    p, z = _raw_pressure(T, rho, xv, mv, sv, ev, kv)
    a = _ares_core(T, rho, xv, mv, sv, ev, kv)
    ok = isfinite(p) && p > 0.0 &&
         isfinite(z) && z > 0.0 && isfinite(a)

    return (
        P_Pa = p,
        Z = z,
        Ares_J_mol = R * T * a,
        converged = ok
    )
end

function _eta_coefficient(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return pi / 6.0 * N_A * 1.0e-30 *
           sum(x .* m .* d.^3)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    ceta = _eta_coefficient(T, x, m, sigma, epsilon)
    rhomax = ETA_LIMIT / ceta

    etagrid = collect(
        10.0 .^ range(-12.0, log10(0.01), length=64)
    )
    append!(etagrid, collect(range(0.01, ETA_LIMIT, length=260)))
    sort!(unique!(etagrid))

    roots = Float64[]
    last_r = etagrid[1] / ceta
    last_f = _raw_pressure(
        T, last_r, x, m, sigma, epsilon, kij
    )[1] - P

    for eta in etagrid[2:end]
        r = eta / ceta
        f = _raw_pressure(T, r, x, m, sigma, epsilon, kij)[1] - P

        if isfinite(last_f) && isfinite(f) &&
           (f == 0.0 || signbit(f) != signbit(last_f))
            lo, hi = last_r, r
            flo = last_f

            if f == 0.0
                root = r
            else
                for _ in 1:90
                    mid = 0.5 * (lo + hi)
                    fm = _raw_pressure(
                        T, mid, x, m, sigma, epsilon, kij
                    )[1] - P

                    if !isfinite(fm)
                        hi = mid
                        continue
                    end

                    if signbit(fm) == signbit(flo)
                        lo, flo = mid, fm
                    else
                        hi = mid
                    end

                    abs(hi - lo) <=
                        2.0e-12 * max(mid, 1.0) && break
                end
                root = 0.5 * (lo + hi)
            end

            if isempty(roots) ||
               abs(root - roots[end]) >
               1.0e-7 * max(root, 1.0)
                push!(roots, root)
            end
        end

        last_r, last_f = r, f
    end

    filter!(r -> isfinite(r) && 0.0 < r < rhomax, roots)
    return roots
end

function _select_root(T, roots, phase, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    if phase == "stable"
        best = roots[1]
        bestg = Inf
        for r in roots
            a = _ares_core(T, r, x, m, sigma, epsilon, kij)
            z = _zfactor(T, r, x, m, sigma, epsilon, kij)
            g = log(r) + a + z - 1.0
            if isfinite(g) && g < bestg
                bestg = g
                best = r
            end
        end
        return best
    end

    throw(ArgumentError(
        "phase must be \"stable\", \"vapor\", or \"liquid\""
    ))
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    nbase = copy(x)

    function extensive(nvec)
        nt = sum(nvec)
        xx = nvec ./ nt
        return nt * _ares_core(
            T, rho * nt, xx, m, sigma, epsilon, kij
        )
    end

    f0 = extensive(nbase)
    for i in 1:ncomp
        h = 1.0e-6
        np = copy(nbase)
        np[i] += h

        if nbase[i] > 2.0h
            nm = copy(nbase)
            nm[i] -= h
            mu = (extensive(np) - extensive(nm)) / (2.0h)
        else
            mu = (extensive(np) - f0) / h
        end
        result[i] = mu - log(z)
    end
    return result
end

function _state_from_density(
    T, P, rho, x, m, sigma, epsilon, molar_mass, kij
)
    z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    a = _ares_core(T, rho, x, m, sigma, epsilon, kij)

    dt = max(1.0e-3, 1.0e-4 * T)
    if T > dt
        ap = _ares_core(T + dt, rho, x, m, sigma, epsilon, kij)
        am = _ares_core(T - dt, rho, x, m, sigma, epsilon, kij)
        da_dT = (ap - am) / (2.0 * dt)
    else
        ap = _ares_core(T + dt, rho, x, m, sigma, epsilon, kij)
        da_dT = (ap - a) / dt
    end

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    hres = R * T * (-T * da_dT + z - 1.0)

    # The public interoperability convention reports the residual entropy
    # referenced at the calculated molar volume:
    # s_res/R = -T*(partial a_res/partial T)_rho,x - a_res.
    sres = R * (-T * da_dT - a)

    pcalc = rho * R * T * z
    mw = dot(x, molar_mass) / 1000.0

    ok = all(isfinite, (rho, z, a, hres, sres, pcalc)) &&
         all(isfinite, lnphi) &&
         rho > 0.0 && z > 0.0 &&
         abs(pcalc - P) <= max(1.0e-5 * P, 1.0)

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * mw,
        Z = z,
        Ares_J_mol = R * T * a,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        converged = ok
    )
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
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
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T, xv, mv, sv, ev, kv =
        _inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == length(xv) ||
        throw(DimensionMismatch(
            "molar_mass_g_mol and x must have the same length"
        ))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    roots = _density_roots(T, P, xv, mv, sv, ev, kv)
    rho = _select_root(T, roots, ph, xv, mv, sv, ev, kv)
    isfinite(rho) || return _failed_state(length(xv))

    return _state_from_density(
        T, P, rho, xv, mv, sv, ev, mw, kv
    )
end

function _phase_at_pressure(
    T, P, x, m, sigma, epsilon, kij, phase
)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    rho = _select_root(
        T, roots, phase, x, m, sigma, epsilon, kij
    )

    isfinite(rho) ||
        return false, NaN, fill(NaN, length(x))

    z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(z) && z > 0.0)
        return false, NaN, fill(NaN, length(x))
    end

    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    return all(isfinite, lp), rho, lp
end

function _bubble_residual_seed(
    T, P, x, m, sigma, epsilon, kij, ystart, relax
)
    okL, rhoL, lpL = _phase_at_pressure(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    okL ||
        return false, NaN, fill(NaN, 2), NaN, NaN

    y = Float64.(ystart)
    y .= clamp.(y, 1.0e-12, 1.0)
    y ./= sum(y)

    fixed = false
    rhoV = NaN
    lpV = fill(NaN, 2)

    for _ in 1:140
        okV, rhoV, lpV = _phase_at_pressure(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        okV ||
            return false, NaN, y, rhoL, NaN

        logq = log.(max.(x, 1.0e-300)) .+ lpL .- lpV
        shift = maximum(logq)
        qscaled = exp.(logq .- shift)
        ynext = qscaled ./ sum(qscaled)
        err = maximum(abs.(ynext .- y))

        y = relax .* ynext .+ (1.0 - relax) .* y
        y ./= sum(y)

        if err < 2.0e-10
            fixed = true
            break
        end
    end

    okV, rhoV, lpV = _phase_at_pressure(
        T, P, y, m, sigma, epsilon, kij, "vapor"
    )
    okV ||
        return false, NaN, y, rhoL, NaN

    logq = log.(max.(x, 1.0e-300)) .+ lpL .- lpV
    shift = maximum(logq)
    qscaled = exp.(logq .- shift)
    ynext = qscaled ./ sum(qscaled)
    fp_error = maximum(abs.(ynext .- y))

    (fixed || fp_error < 2.0e-8) ||
        return false, NaN, y, rhoL, rhoV
    rhoL > 1.15 * rhoV ||
        return false, NaN, y, rhoL, rhoV

    logsum = shift + log(sum(qscaled))
    yfinal = exp.(logq .- logsum)
    return true, logsum, yfinal, rhoL, rhoV
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    starts = (
        x,
        [0.999, 0.001],
        [0.97, 0.03],
        [0.90, 0.10],
        [0.75, 0.25],
        [0.50, 0.50],
        [0.25, 0.75],
        [0.10, 0.90],
        [0.03, 0.97],
        [0.001, 0.999]
    )

    best = nothing
    for y0 in starts
        for relax in (0.55, 0.25, 0.10)
            ok, f, y, rl, rv = _bubble_residual_seed(
                T, P, x, m, sigma, epsilon, kij, y0, relax
            )
            if ok
                if best === nothing || abs(f) < abs(best[2])
                    best = (ok, f, y, rl, rv)
                end
                abs(f) < 0.2 && return ok, f, y, rl, rv
            end
        end
    end

    best === nothing &&
        return false, NaN, fill(NaN, 2), NaN, NaN
    return best
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T, x, mv, sv, ev, kv =
        _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble compositions must both be positive"
        ))

    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == 2 ||
        throw(DimensionMismatch("two molar masses are required"))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    pressures = 10.0 .^ range(3.0, 9.0, length=121)
    have_previous = false
    prevP = NaN
    prevF = NaN
    bracket = nothing
    best = (Inf, NaN, fill(NaN, 2), NaN, NaN)

    for P in pressures
        ok, f, y, rl, rv =
            _bubble_residual(T, P, x, mv, sv, ev, kv)

        if ok
            if abs(f) < best[1]
                best = (abs(f), P, y, rl, rv)
            end

            if have_previous && signbit(f) != signbit(prevF)
                bracket = (prevP, P, prevF, f)
                break
            end

            have_previous = true
            prevP, prevF = P, f
        end
    end

    if bracket === nothing
        if best[1] < 2.0e-6
            return (
                P_Pa = best[2],
                y_vapor = best[3] ./ sum(best[3]),
                rho_liquid_mol_m3 = best[4],
                rho_vapor_mol_m3 = best[5],
                converged = true
            )
        end

        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    lo, hi, flo, fhi = bracket
    final = nothing

    for _ in 1:80
        if isfinite(flo) && isfinite(fhi) && fhi != flo
            trial = exp(
                (log(lo) * fhi - log(hi) * flo) /
                (fhi - flo)
            )
            mid = lo < trial < hi ? trial : sqrt(lo * hi)
        else
            mid = sqrt(lo * hi)
        end

        ok, fm, y, rl, rv =
            _bubble_residual(T, mid, x, mv, sv, ev, kv)

        if !ok
            mid = sqrt(lo * hi)
            ok, fm, y, rl, rv =
                _bubble_residual(T, mid, x, mv, sv, ev, kv)
            ok || break
        end

        final = (mid, fm, y, rl, rv)

        if abs(fm) < 2.0e-10 ||
           abs(hi - lo) < 2.0e-9 * mid
            break
        end

        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end

    final === nothing && return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    P, f, y, rl, rv = final
    yn = y ./ sum(y)

    return (
        P_Pa = P,
        y_vapor = yn,
        rho_liquid_mol_m3 = rl,
        rho_vapor_mol_m3 = rv,
        converged = isfinite(P) &&
                    P > 0.0 &&
                    abs(f) < 2.0e-6 &&
                    all(isfinite, yn) &&
                    all(v -> v > 0.0, yn) &&
                    rl > rv > 0.0
    )
end

end