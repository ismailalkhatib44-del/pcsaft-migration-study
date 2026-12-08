module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.022e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0)) - 1.0e-8

const ACOEF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const BCOEF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

function _vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _common_inputs(x, m, sigma, epsilon, kij)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)

    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))

    any(v -> v < 0.0, xv) && throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-6 || throw(ArgumentError("composition must be sum-normalized"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))

    kv = Float64.(kij)
    size(kv) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-8 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in 1:n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-8 ||
                throw(ArgumentError("kij must be symmetric"))
            1.0 - kv[i, j] > 0.0 ||
                throw(ArgumentError("all effective dispersion energies must be positive"))
        end
    end

    return xv, mv, sv, ev, kv
end

function _molar_masses(mw, n)
    w = _vector(mw, "molar_mass_g_mol")
    length(w) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(v -> v > 0.0, w) || throw(ArgumentError("molar masses must be positive"))
    return w
end

_segment_diameters(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _series_coefficients(mbar, table)
    c = Vector{Float64}(undef, 7)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar
    for j in 0:6
        row = table[j + 1]
        c[j + 1] = row[1] + q1 * row[2] + q1 * q2 * row[3]
    end
    return c
end

function _hard_sphere_values(xi, d)
    xi0, xi1, xi2, xi3 = xi
    xi0 > 0.0 || throw(DomainError(xi0, "zeroth moment must be positive"))
    xi3 > 0.0 || throw(DomainError(xi3, "packing fraction must be positive"))

    om = 1.0 - xi3
    om > 0.0 || throw(DomainError(xi3, "packing fraction is too large"))

    zhs = xi3 / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          (3.0 * xi2^3 - xi3 * xi2^3) / (xi0 * om^3)

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (xi3 * om^2) +
        (xi2^3 / xi3^2 - xi0) * log(om)
    ) / xi0

    return zhs, ahs
end

function _gii_and_derivative(xi, di)
    _, xi1, xi2, xi3 = xi
    om = 1.0 - xi3
    q = di / 2.0

    g = 1.0 / om +
        q * 3.0 * xi2 / om^2 +
        q^2 * 2.0 * xi2^2 / om^3

    rho_dg_over_g = (
        xi3 / om^2 +
        q * (3.0 * xi2 / om^2 + 6.0 * xi2 * xi3 / om^3) +
        q^2 * (4.0 * xi2^2 / om^3 + 6.0 * xi2^2 * xi3 / om^4)
    ) / g

    return g, rho_dg_over_g
end

function _c1_c2(mbar, eta)
    om = 1.0 - eta
    q1 = (8.0 * eta - 2.0 * eta^2) / om^4
    q2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2

    denom = 1.0 + mbar * q1 + (1.0 - mbar) * q2
    c1 = 1.0 / denom

    dq1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5
    dq2 = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          ((1.0 - eta) * (2.0 - eta))^3

    c2 = -c1^2 * (mbar * dq1 + (1.0 - mbar) * dq2)
    return c1, c2
end

function _calculate(T, rho, x, m, sigma, epsilon, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("density must be positive"))

    d = _segment_diameters(T, sigma, epsilon)
    rho_a3 = rho * N_A / ANGSTROM3_PER_M3
    mbar = dot(x, m)

    xi = Vector{Float64}(undef, 4)
    for n in 0:3
        xi[n + 1] = pi / 6.0 * rho_a3 * sum(x .* m .* (d .^ n))
    end

    eta = xi[4]
    eta > 0.0 || throw(DomainError(eta, "packing fraction must be positive"))
    eta < 1.0 || throw(DomainError(eta, "packing fraction must be below one"))

    zhs, ahs = _hard_sphere_values(xi, d)

    zchain_correction = 0.0
    chain_log_term = 0.0
    for i in eachindex(x)
        gii, rg = _gii_and_derivative(xi, d[i])
        gii > 0.0 || throw(DomainError(gii, "radial distribution function must be positive"))
        chain_log_term += x[i] * (m[i] - 1.0) * log(gii)
        zchain_correction += x[i] * (m[i] - 1.0) * rg
    end

    zhc = mbar * zhs - zchain_correction
    ahc = mbar * ahs - chain_log_term

    c1, c2 = _c1_c2(mbar, eta)
    ac = _series_coefficients(mbar, ACOEF)
    bc = _series_coefficients(mbar, BCOEF)

    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0
    for j in 0:6
        i1 += ac[j + 1] * eta^j
        i2 += bc[j + 1] * eta^j
        if j > 0
            di1 += j * ac[j + 1] * eta^(j - 1)
            di2 += j * bc[j + 1] * eta^(j - 1)
        end
    end

    s1 = 0.0
    s2 = 0.0
    n = length(x)
    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            s1 += x[i] * x[j] * m[i] * m[j] * (eij / T) * sij^3
            s2 += x[i] * x[j] * m[i] * m[j] * (eij / T)^2 * sij^3
        end
    end

    daeta1 = i1 + eta * di1
    zdisp = -2.0 * pi * rho_a3 * daeta1 * s1 -
            pi * rho_a3 * mbar *
            (c1 * (i2 + eta * di2) + eta * c2 * i2) * s2

    adisp = -2.0 * pi * rho_a3 * i1 * s1 -
            pi * rho_a3 * mbar * c1 * i2 * s2

    ares = ahc + adisp
    z = 1.0 + zhc + zdisp

    return (
        d = d,
        rho_a3 = rho_a3,
        xi = xi,
        eta = eta,
        mbar = mbar,
        zhs = zhs,
        zhc = zhc,
        zdisp = zdisp,
        ahc = ahc,
        adisp = adisp,
        ares = ares,
        z = z
    )
end

function _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
    try
        c = _calculate(T, rho, x, m, sigma, epsilon, kij)
        p = c.z * rho * R * T
        return isfinite(p) ? p : NaN
    catch
        return NaN
    end
end

function _density_limit(x, m, sigma, epsilon, T)
    d = _segment_diameters(T, sigma, epsilon)
    denom = N_A / ANGSTROM3_PER_M3 * sum(x .* m .* d.^3)
    return ETA_LIMIT * 6.0 / (pi * denom)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    rhomax = _density_limit(x, m, sigma, epsilon, T)
    rhomax > 0.0 || return Float64[]

    rhomin = max(1.0e-10, rhomax * 1.0e-12)
    grid = range(log(rhomin), log(rhomax), length = 900)

    roots = Float64[]
    last_rho = 0.0
    last_f = NaN

    for lg in grid
        rho = exp(lg)
        p = _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
        f = p - P

        if isfinite(f)
            if isfinite(last_f) && last_f * f <= 0.0
                lo = last_rho
                hi = rho
                flo = last_f

                for _ in 1:120
                    mid = 0.5 * (lo + hi)
                    fmid = _pressure_at_density(T, mid, x, m, sigma, epsilon, kij) - P
                    isfinite(fmid) || break

                    if abs(fmid) <= max(1.0e-10 * P, 1.0e-6)
                        lo = mid
                        hi = mid
                        break
                    end

                    if flo * fmid <= 0.0
                        hi = mid
                    else
                        lo = mid
                        flo = fmid
                    end
                end

                root = 0.5 * (lo + hi)
                if all(r -> abs(r - root) > 1.0e-6 * max(r, root), roots)
                    push!(roots, root)
                end
            end

            last_rho = rho
            last_f = f
        else
            last_rho = 0.0
            last_f = NaN
        end
    end

    sort!(roots)
    return roots
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    ph = lowercase(phase)
    if ph == "vapor"
        rho = first(roots)
    elseif ph == "liquid"
        rho = last(roots)
    elseif ph == "stable"
        best = nothing
        best_g = Inf
        for r in roots
            c = _calculate(T, r, x, m, sigma, epsilon, kij)
            if c.z > 0.0
                gres = c.ares + c.z - 1.0 - log(c.z)
                if gres < best_g
                    best_g = gres
                    best = r
                end
            end
        end
        best === nothing && return nothing
        rho = best
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end

    return (rho = rho, calc = _calculate(T, rho, x, m, sigma, epsilon, kij))
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _calculate(T, rho, x, m, sigma, epsilon, kij)
    base.z > 0.0 || throw(DomainError(base.z, "compressibility factor must be positive"))

    n = length(x)
    deriv = Vector{Float64}(undef, n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xp[k] += h

        if x[k] > h
            xm = copy(x)
            xm[k] -= h
            ap = _calculate(T, rho, xp, m, sigma, epsilon, kij).ares
            am = _calculate(T, rho, xm, m, sigma, epsilon, kij).ares
            deriv[k] = (ap - am) / (2.0 * h)
        else
            ap = _calculate(T, rho, xp, m, sigma, epsilon, kij).ares
            deriv[k] = (ap - base.ares) / h
        end
    end

    correction = dot(x, deriv)
    lnphi = Vector{Float64}(undef, n)
    for k in 1:n
        mu = base.ares + (base.z - 1.0) + deriv[k] - correction
        lnphi[k] = mu - log(base.z)
    end
    return lnphi
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(1.0e-4 * max(T, 1.0), 0.2 * T)
    h > 0.0 || throw(ArgumentError("invalid temperature derivative step"))

    fm2 = _calculate(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _calculate(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _calculate(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _calculate(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares

    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _failed_state(T, P, x, phase)
    n = length(x)
    nanv = fill(NaN, n)
    return (
        T_K = T,
        P_Pa = P,
        phase = phase,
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

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    xv, mv, sv, ev, kv = _common_inputs(x, m, sigma_A, epsilon_K, kij)
    c = _calculate(T, rho, xv, mv, sv, ev, kv)
    c.eta < ETA_LIMIT + 1.0e-8 ||
        throw(ArgumentError("density exceeds the physical closest-packing limit"))

    return (
        P_Pa = c.z * rho * R * T,
        Z = c.z,
        Ares_J_mol = R * T * c.ares,
        converged = isfinite(c.z)
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    xv, mv, sv, ev, kv = _common_inputs(x, m, sigma_A, epsilon_K, kij)
    mw = _molar_masses(molar_mass_g_mol, length(xv))
    ph = lowercase(phase isa Symbol ? String(phase) : String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    selected = _select_root(T, P, xv, mv, sv, ev, kv, ph)
    selected === nothing && return _failed_state(T, P, xv, ph)

    rho = selected.rho
    c = selected.calc

    try
        lnphi = _lnphi(T, rho, xv, mv, sv, ev, kv)
        dadT = _temperature_derivative(T, rho, xv, mv, sv, ev, kv)
        hres = R * T * (-T * dadT + c.z - 1.0)
        sres = R * (-T * dadT - c.ares + log(c.z))
        mass_density = rho * dot(xv, mw) / 1000.0

        return (
            T_K = T,
            P_Pa = P,
            phase = ph,
            rho_mol_m3 = rho,
            mass_density_kg_m3 = mass_density,
            Z = c.z,
            Ares_J_mol = R * T * c.ares,
            Hres_J_mol = hres,
            Sres_J_mol_K = sres,
            lnphi = lnphi,
            phi = exp.(lnphi),
            converged = true
        )
    catch
        return _failed_state(T, P, xv, ph)
    end
end

function _logsumexp(v)
    vmax = maximum(v)
    isfinite(vmax) || return NaN
    return vmax + log(sum(exp.(v .- vmax)))
end

function _bubble_value(T, P, x, m, sigma, epsilon, kij)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    length(roots) >= 2 || return nothing

    rv = first(roots)
    rl = last(roots)

    try
        lnphil = _lnphi(T, rl, x, m, sigma, epsilon, kij)
        lnphiv = _lnphi(T, rv, x, m, sigma, epsilon, kij)
        lnK = lnphil .- lnphiv
        value = _logsumexp(log.(x) .+ lnK)

        return (
            value = value,
            rho_liquid = rl,
            rho_vapor = rv,
            lnK = lnK
        )
    catch
        return nothing
    end
end

function _failed_bubble()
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
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))

    xv, mv, sv, ev, kv = _common_inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(xv) == 2 || throw(ArgumentError("bubble_point requires a binary system"))
    _molar_masses(molar_mass_g_mol, 2)

    all(v -> v > 0.0, xv) ||
        throw(ArgumentError("bubble_point requires an interior liquid composition"))

    log_grid = collect(range(log(1.0e-3), log(1.0e12), length = 220))
    previous = nothing
    bracket = nothing

    for lp in log_grid
        P = exp(lp)
        current = _bubble_value(T, P, xv, mv, sv, ev, kv)

        if current === nothing || !isfinite(current.value)
            previous = nothing
            continue
        end

        if previous !== nothing && previous.value * current.value <= 0.0
            bracket = (previous, (P = P, data = current))
            break
        end

        previous = (P = P, data = current)
    end

    bracket === nothing && return _failed_bubble()

    plo = bracket[1].P
    phi = bracket[2].P
    flo = bracket[1].data.value
    solution = nothing

    for _ in 1:120
        pmid = sqrt(plo * phi)
        mid = _bubble_value(T, pmid, xv, mv, sv, ev, kv)
        mid === nothing && break

        solution = (P = pmid, data = mid)
        if abs(mid.value) < 1.0e-9
            break
        end

        if flo * mid.value <= 0.0
            phi = pmid
        else
            plo = pmid
            flo = mid.value
        end
    end

    solution === nothing && return _failed_bubble()

    data = solution.data
    y = xv .* exp.(data.lnK)
    sy = sum(y)
    sy > 0.0 || return _failed_bubble()
    y ./= sy

    return (
        P_Pa = solution.P,
        y_vapor = y,
        rho_liquid_mol_m3 = data.rho_liquid,
        rho_vapor_mol_m3 = data.rho_vapor,
        converged = isfinite(solution.P) && abs(data.value) < 1.0e-6
    )
end

end