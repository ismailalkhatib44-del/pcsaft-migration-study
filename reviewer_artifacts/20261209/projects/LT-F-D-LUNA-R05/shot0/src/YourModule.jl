module YourModule

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.02214076e23
const ETA_MAX = 0.7404

const ACOEF = [
    0.9105631445   -0.3084016918   -0.0906148351
    0.6361281449    0.1860531159    0.4527842806
    2.6861347891   -2.5030047259    0.5962700728
  -26.547362491    21.419793629   -1.7241829131
   97.759208784   -65.255885330   -4.1302112531
 -159.59154087     83.318680481   13.776631870
   91.297774084   -33.746922930   -8.6728470368
]

const BCOEF = [
    0.7240946941   -0.5755498075    0.0976883116
    2.2382791861    0.6995095521   -0.2557574982
   -4.0025849485    3.8925673390   -9.1558561530
  -21.003576815   -17.215471648   20.642075974
   26.855641363   192.67226447   -38.804430052
  206.55133841   -161.82646165   93.626774077
 -355.60235612   -165.20769346  -29.666905585
]

function _bad(message)
    throw(ArgumentError(message))
end

function _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
                  require_mass::Bool=true)
    x0 = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    masses = Float64.(collect(molar_mass_g_mol))

    n = length(x0)
    n == 1 || n == 2 || _bad("only one- and two-component systems are supported")
    length(mm) == n || _bad("m and x must have the same length")
    length(ss) == n || _bad("sigma_A and x must have the same length")
    length(ee) == n || _bad("epsilon_K and x must have the same length")
    require_mass && length(masses) != n && _bad("molar_mass_g_mol and x must have the same length")
    require_mass || (masses = ones(Float64, n))
    length(masses) == n || _bad("molar_mass_g_mol and x must have the same length")
    kij isa AbstractMatrix || _bad("kij must be a square matrix")
    size(kij, 1) == n && size(kij, 2) == n || _bad("kij must have dimensions n by n")

    all(isfinite, x0) || _bad("composition contains a non-finite value")
    all(isfinite, mm) && all(isfinite, ss) && all(isfinite, ee) &&
        all(isfinite, masses) || _bad("component parameters must be finite")
    all(x0 .>= 0.0) || _bad("composition entries must be nonnegative")
    sx = sum(x0)
    sx > 0.0 || _bad("composition must contain a positive amount")
    x0 ./= sx
    all(mm .> 0.0) || _bad("m must be positive")
    all(ss .> 0.0) || _bad("sigma_A must be positive")
    all(ee .> 0.0) || _bad("epsilon_K must be positive")
    all(masses .> 0.0) || _bad("molar masses must be positive")

    kk = Float64.(kij)
    all(isfinite, kk) || _bad("kij contains a non-finite value")
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 || _bad("kij diagonal must be zero")
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
                _bad("kij must be symmetric")
            (1.0 - kk[i, j]) > 0.0 ||
                _bad("all unlike segment energies must be positive")
        end
    end

    return x0, mm, ss, ee, masses, kk
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _moments(rho_A3, x, m, d)
    ξ = zeros(Float64, 4)
    fac = π * rho_A3 / 6.0
    for n in 0:3
        ξ[n + 1] = fac * sum(x[i] * m[i] * d[i]^n for i in eachindex(x))
    end
    return ξ
end

function _ahardsphere(ξ)
    ξ0, ξ1, ξ2, ξ3 = ξ
    ξ3 < 1.0 || return NaN
    one_minus = 1.0 - ξ3
    ξ0 > 0.0 || return NaN
    return (3.0 * ξ1 * ξ2 / one_minus +
            ξ2^3 / (ξ3 * one_minus^2) +
            (ξ2^3 / ξ3^2 - ξ0) * log(one_minus)) / ξ0
end

function _zhardsphere(ξ)
    ξ0, ξ1, ξ2, ξ3 = ξ
    ξ3 < 1.0 || return NaN
    one_minus = 1.0 - ξ3
    ξ0 > 0.0 || return NaN
    return ξ3 / one_minus +
           3.0 * ξ1 * ξ2 / (ξ0 * one_minus^2) +
           (3.0 * ξ2^3 - ξ3 * ξ2^3) / (ξ0 * one_minus^3)
end

function _g_hs(ξ, di, dj)
    ξ2 = ξ[3]
    ξ3 = ξ[4]
    ξ3 < 1.0 || return NaN
    q = di * dj / (di + dj)
    om = 1.0 - ξ3
    return 1.0 / om +
           q * 3.0 * ξ2 / om^2 +
           q^2 * 2.0 * ξ2^2 / om^3
end

function _rho_dg_hs(ξ, di, dj)
    ξ2 = ξ[3]
    ξ3 = ξ[4]
    ξ3 < 1.0 || return NaN
    q = di * dj / (di + dj)
    om = 1.0 - ξ3
    return ξ3 / om^2 +
           q * 3.0 * (ξ2 / om^2 + 2.0 * ξ2 * ξ3 / om^3) +
           q^2 * 2.0 * (2.0 * ξ2^2 / om^3 +
                        3.0 * ξ2^2 * ξ3 / om^4)
end

function _c1(η, mbar)
    η < 1.0 || return NaN
    om = 1.0 - η
    first = (8.0 * η - 2.0 * η^2) / om^4
    second = (20.0 * η - 27.0 * η^2 + 12.0 * η^3 - 2.0 * η^4) /
             (om * (2.0 - η))^2
    return 1.0 / (1.0 + mbar * first + (1.0 - mbar) * second)
end

function _polynomial_coefficients(mbar, table)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    return [table[i, 1] + q1 * table[i, 2] + q2 * table[i, 3]
            for i in 1:7]
end

function _polyvalue(coeff, η)
    return sum(coeff[i] * η^(i - 1) for i in 1:7)
end

function _pair_sums(T, x, m, sigma, epsilon, kij)
    n = length(x)
    q1 = 0.0
    q2 = 0.0
    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            term = x[i] * x[j] * m[i] * m[j] * sij^3
            q1 += term * (eij / T)
            q2 += term * (eij / T)^2
        end
    end
    return q1, q2
end

function _ares_raw(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 <= 0.0 && return 0.0
    rho_A3 = rho_mol_m3 * NAV * 1.0e-30
    d = _diameters(T, sigma, epsilon)
    ξ = _moments(rho_A3, x, m, d)
    η = ξ[4]
    η < 0.999 || return NaN

    ahs = _ahardsphere(ξ)
    zhs = _zhardsphere(ξ)
    (isfinite(ahs) && isfinite(zhs)) || return NaN

    mbar = sum(x[i] * m[i] for i in eachindex(x))
    achain = mbar * ahs
    for i in eachindex(x)
        gii = _g_hs(ξ, d[i], d[i])
        gii > 0.0 || return NaN
        achain -= x[i] * (m[i] - 1.0) * log(gii)
    end

    c1 = _c1(η, mbar)
    acoeff = _polynomial_coefficients(mbar, ACOEF)
    bcoeff = _polynomial_coefficients(mbar, BCOEF)
    i1 = _polyvalue(acoeff, η)
    i2 = _polyvalue(bcoeff, η)
    q1, q2 = _pair_sums(T, x, m, sigma, epsilon, kij)

    adisp = -2.0 * π * rho_A3 * i1 * q1 -
            π * rho_A3 * mbar * c1 * i2 * q2
    return achain + adisp
end

function _dlogrho_ares(T, rho, x, m, sigma, epsilon, kij)
    rho <= 0.0 && return 0.0
    h = 1.0e-4
    fm2 = _ares_raw(T, rho * exp(-2.0 * h), x, m, sigma, epsilon, kij)
    fm1 = _ares_raw(T, rho * exp(-h), x, m, sigma, epsilon, kij)
    fp1 = _ares_raw(T, rho * exp(h), x, m, sigma, epsilon, kij)
    fp2 = _ares_raw(T, rho * exp(2.0 * h), x, m, sigma, epsilon, kij)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _dlogT_ares(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4
    fm2 = _ares_raw(T * exp(-2.0 * h), rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_raw(T * exp(-h), rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_raw(T * exp(h), rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_raw(T * exp(2.0 * h), rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _z_ares(T, rho, x, m, sigma, epsilon, kij)
    a = _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    isfinite(a) || return NaN, NaN
    return 1.0 + _dlogrho_ares(T, rho, x, m, sigma, epsilon, kij), a
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, a, z)
    n = length(x)
    partials = zeros(Float64, n)
    h = 1.0e-6

    for k in 1:n
        if x[k] > 10.0 * h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            ap = _ares_raw(T, rho, xp, m, sigma, epsilon, kij)
            am = _ares_raw(T, rho, xm, m, sigma, epsilon, kij)
            partials[k] = (ap - am) / (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h
            ap = _ares_raw(T, rho, xp, m, sigma, epsilon, kij)
            partials[k] = (ap - a) / h
        end
    end

    common = a + z - 1.0 - sum(x[i] * partials[i] for i in 1:n)
    return [common + partials[i] for i in 1:n]
end

function _rho_from_eta(η, x, m, d)
    denom = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    return (6.0 * η / (π * denom)) * 1.0e30 / NAV
end

function _pressure_eta(T, η, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho = _rho_from_eta(η, x, m, d)
    z, _ = _z_ares(T, rho, x, m, sigma, epsilon, kij)
    return z * R * T * rho
end

function _bisect_eta(T, target, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_eta(T, lo, x, m, sigma, epsilon, kij) - target
    fhi = _pressure_eta(T, hi, x, m, sigma, epsilon, kij) - target
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fmid = _pressure_eta(T, mid, x, m, sigma, epsilon, kij) - target
        abs(fmid) <= max(1.0e-8 * target, 1.0e-3) && return mid
        if flo * fmid <= 0.0
            hi = mid
            fhi = fmid
        else
            lo = mid
            flo = fmid
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    low_grid = collect(10.0 .^ range(-18.0, -3.0, length=90))
    high_grid = collect(range(1.0e-3, ETA_MAX, length=300))
    etas = vcat(low_grid, high_grid)
    values = [_pressure_eta(T, η, x, m, sigma, epsilon, kij) - P for η in etas]
    roots = Float64[]

    for i in 1:(length(etas) - 1)
        f1 = values[i]
        f2 = values[i + 1]
        if isfinite(f1) && abs(f1) <= max(1.0e-8 * P, 1.0e-3)
            push!(roots, etas[i])
        elseif isfinite(f1) && isfinite(f2) && f1 * f2 < 0.0
            push!(roots, _bisect_eta(T, P, etas[i], etas[i + 1],
                                     x, m, sigma, epsilon, kij))
        end
    end

    lastvalue = values[end]
    if isfinite(lastvalue) && abs(lastvalue) <= max(1.0e-8 * P, 1.0e-3)
        push!(roots, etas[end])
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) < 1.0e-6 && continue
        push!(unique_roots, r)
    end
    return unique_roots
end

function _failure_state(n, phase)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false,
        phase = phase
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || _bad("temperature must be positive")
    P > 0.0 || _bad("pressure must be positive")

    phase_string = lowercase(String(phase))
    phase_string in ("stable", "vapor", "liquid") ||
        _bad("phase must be stable, vapor, or liquid")

    xx, mm, ss, ee, masses, kk =
        _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    n = length(xx)
    roots = _density_roots(T, P, xx, mm, ss, ee, kk)
    isempty(roots) && return _failure_state(n, phase_string)

    selected = if phase_string == "vapor"
        first(roots)
    elseif phase_string == "liquid"
        last(roots)
    else
        best = first(roots)
        bestg = Inf
        for η in roots
            d = _diameters(T, ss, ee)
            rho_test = _rho_from_eta(η, xx, mm, d)
            z_test, a_test = _z_ares(T, rho_test, xx, mm, ss, ee, kk)
            if isfinite(z_test) && z_test > 0.0
                gtest = a_test + z_test - 1.0 - log(z_test)
                if gtest < bestg
                    best = η
                    bestg = gtest
                end
            end
        end
        best
    end

    d = _diameters(T, ss, ee)
    rho = _rho_from_eta(selected, xx, mm, d)
    z, a = _z_ares(T, rho, xx, mm, ss, ee, kk)
    isfinite(z) && isfinite(a) || return _failure_state(n, phase_string)

    dlogT = _dlogT_ares(T, rho, xx, mm, ss, ee, kk)
    hres = R * T * (-dlogT + z - 1.0)
    sres = R * (-dlogT - a)
    lnϕ = _lnphi(T, rho, xx, mm, ss, ee, kk, a, z)
    all(isfinite, lnϕ) || return _failure_state(n, phase_string)

    mass_density = rho * sum(xx[i] * masses[i] / 1000.0 for i in 1:n)
    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = mass_density,
        Z = z,
        Ares_J_mol = R * T * a,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnϕ,
        phi = exp.(clamp.(lnϕ, -700.0, 700.0)),
        converged = true,
        phase = phase_string
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || _bad("temperature must be positive")
    rho >= 0.0 || _bad("molar density must be nonnegative")

    xx, mm, ss, ee, _, kk = _prepare(x, m, sigma_A, epsilon_K, ones(length(x)), kij;
                                      require_mass=false)
    z, a = _z_ares(T, rho, xx, mm, ss, ee, kk)
    isfinite(z) && isfinite(a) || return (
        P_Pa = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        converged = false
    )

    return (
        P_Pa = z * R * T * rho,
        Z = z,
        Ares_J_mol = R * T * a,
        converged = true
    )
end

function _failure_bubble(y)
    return (
        P_Pa = NaN,
        y_vapor = copy(y),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || _bad("temperature must be positive")
    length(x_liquid) == 2 || _bad("bubble_point requires a binary system")

    xl, mm, ss, ee, _, kk =
        _prepare(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    all(xl .> 0.0) ||
        _bad("bubble_point requires positive amounts of both liquid components")

    y = copy(xl)
    P = 1.0e5
    last_liq = nothing
    last_vap = nothing

    for _ in 1:100
        liq = evaluate_state(T, P, xl, mm, ss, ee,
                             molar_mass_g_mol, kk, "liquid")
        vap = evaluate_state(T, P, y, mm, ss, ee,
                             molar_mass_g_mol, kk, "vapor")

        if !liq.converged
            P = min(P * 2.0, 1.0e10)
            continue
        end
        if !vap.converged
            P = max(P / 2.0, 1.0)
            continue
        end

        last_liq = liq
        last_vap = vap
        lnK = liq.lnphi .- vap.lnphi
        K = exp.(clamp.(lnK, -100.0, 100.0))
        sK = sum(xl[i] * K[i] for i in 1:2)
        isfinite(sK) && sK > 0.0 || return _failure_bubble(y)

        ytarget = [xl[i] * K[i] / sK for i in 1:2]
        ynew = [0.5 * y[i] + 0.5 * ytarget[i] for i in 1:2]
        ynew ./= sum(ynew)

        Pnew = P * sqrt(sK)
        Pnew = clamp(Pnew, 1.0, 1.0e10)

        dy = maximum(abs.(ynew .- y))
        dp = abs(log(Pnew / P))
        y = ynew
        P = Pnew

        if dy < 2.0e-7 && dp < 2.0e-7
            liq2 = evaluate_state(T, P, xl, mm, ss, ee,
                                  molar_mass_g_mol, kk, "liquid")
            vap2 = evaluate_state(T, P, y, mm, ss, ee,
                                  molar_mass_g_mol, kk, "vapor")
            if liq2.converged && vap2.converged
                return (
                    P_Pa = P,
                    y_vapor = y,
                    rho_liquid_mol_m3 = liq2.rho_mol_m3,
                    rho_vapor_mol_m3 = vap2.rho_mol_m3,
                    converged = true
                )
            end
        end
    end

    if last_liq !== nothing && last_vap !== nothing
        return (
            P_Pa = P,
            y_vapor = y,
            rho_liquid_mol_m3 = last_liq.rho_mol_m3,
            rho_vapor_mol_m3 = last_vap.rho_mol_m3,
            converged = false
        )
    end
    return _failure_bubble(y)
end

end