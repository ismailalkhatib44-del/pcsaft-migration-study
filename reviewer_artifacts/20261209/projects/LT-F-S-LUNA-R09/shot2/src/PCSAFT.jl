module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.022e23
const ANGSTROM3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7404

const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
           -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
           21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
           -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)

const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
           -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
           -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
           20.642075974, -38.804430052, 93.626774077, -29.666905585)

_asvec(v, name) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _validate_inputs(T, x, m, sigma, eps, mass, kij)
    T > 0 || throw(ArgumentError("temperature must be positive"))

    xv = _asvec(x, "x")
    mv = _asvec(m, "m")
    sv = _asvec(sigma, "sigma_A")
    ev = _asvec(eps, "epsilon_K")
    wv = _asvec(mass, "molar_mass_g_mol")

    n = length(xv)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(wv) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(isfinite, xv) || throw(ArgumentError("composition contains non-finite values"))
    all(xv .>= 0) || throw(ArgumentError("composition entries must be nonnegative"))
    abs(sum(xv) - 1.0) <= 1e-8 ||
        throw(ArgumentError("composition must sum to one"))

    all(isfinite, mv) && all(mv .> 0) ||
        throw(ArgumentError("m must be positive and finite"))
    all(isfinite, sv) && all(sv .> 0) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ev) && all(ev .> 0) ||
        throw(ArgumentError("epsilon_K must be positive and finite"))
    all(isfinite, wv) && all(wv .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    K = if kij isa Number
        n == 1 || throw(ArgumentError("kij must be an n-by-n matrix"))
        reshape([Float64(kij)], 1, 1)
    else
        Float64.(Array(kij))
    end

    size(K) == (n, n) || throw(ArgumentError("kij must be an n-by-n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij contains non-finite values"))

    for i in 1:n, j in 1:n
        abs(K[i, j] - K[j, i]) <= 1e-10 ||
            throw(ArgumentError("kij must be symmetric"))
    end
    for i in 1:n
        abs(K[i, i]) <= 1e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    return xv, mv, sv, ev, wv, K
end

function _phase_symbol(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return Symbol(p)
end

function _diameters(T, sigma, eps)
    sigma .* (1 .- 0.12 .* exp.(-3.0 .* eps ./ T))
end

function _pair_parameters(T, sigma, eps, kij)
    n = length(sigma)
    d = _diameters(T, sigma, eps)
    sij = zeros(n, n)
    eij = zeros(n, n)

    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        eij[i, j] = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j]) / T
    end

    return d, sij, eij
end

function _coefficients(mbar)
    aa = zeros(7)
    bb = zeros(7)

    for q in 0:6
        aa[q + 1] = A0[q + 1] +
                    (mbar - 1.0) / mbar * A1[q + 1] +
                    (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * A2[q + 1]

        bb[q + 1] = B0[q + 1] +
                    (mbar - 1.0) / mbar * B1[q + 1] +
                    (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * B2[q + 1]
    end

    return aa, bb
end

function _core(T, rhoA, x, m, sigma, eps, kij)
    d, sij, eij = _pair_parameters(T, sigma, eps, kij)
    n = length(x)

    zeta = zeros(4)
    for q in 0:3
        zeta[q + 1] = pi / 6.0 * rhoA *
                      sum(x[i] * m[i] * d[i]^q for i in 1:n)
    end

    z0, z1, z2, eta = zeta
    eta > 0.0 && eta < ETA_MAX ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    mbar = sum(x .* m)

    zhs = eta / (1.0 - eta) +
          3.0 * z1 * z2 / (z0 * (1.0 - eta)^2) +
          z2^3 * (3.0 - eta) / (z0 * (1.0 - eta)^3)

    g = zeros(n, n)
    rhodg = zeros(n, n)

    for i in 1:n, j in 1:n
        l = d[i] * d[j] / (d[i] + d[j])

        g[i, j] = 1.0 / (1.0 - eta) +
                  l * 3.0 * z2 / (1.0 - eta)^2 +
                  l^2 * 2.0 * z2^2 / (1.0 - eta)^3

        rhodg[i, j] = eta / (1.0 - eta)^2 +
                      l * (3.0 * z2 / (1.0 - eta)^2 +
                           6.0 * z2 * eta / (1.0 - eta)^3) +
                      l^2 * (4.0 * z2^2 / (1.0 - eta)^3 +
                             6.0 * z2^2 * eta / (1.0 - eta)^4)
    end

    zhc = mbar * zhs -
          sum(x[i] * (m[i] - 1.0) * rhodg[i, i] / g[i, i]
              for i in 1:n)

    dhc = 1.0 +
          mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
          (1.0 - mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          ((1.0 - eta) * (2.0 - eta))^2

    c1 = 1.0 / dhc

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    ahs = (
        3.0 * z1 * z2 / (1.0 - eta) +
        z2^3 / (eta * (1.0 - eta)^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(g[i, i]) for i in 1:n)

    aa, bb = _coefficients(mbar)

    I1 = sum(aa[q + 1] * eta^q for q in 0:6)
    I2 = sum(bb[q + 1] * eta^q for q in 0:6)

    d_eta_I1 = sum(aa[q + 1] * (q + 1) * eta^q for q in 0:6)
    d_eta_I2 = sum(bb[q + 1] * (q + 1) * eta^q for q in 0:6)

    M1 = sum(
        x[i] * x[j] * m[i] * m[j] *
        eij[i, j] * sij[i, j]^3
        for i in 1:n, j in 1:n
    )

    M2 = sum(
        x[i] * x[j] * m[i] * m[j] *
        eij[i, j]^2 * sij[i, j]^3
        for i in 1:n, j in 1:n
    )

    adisp = -2.0 * pi * rhoA * I1 * M1 -
            pi * rhoA * mbar * c1 * I2 * M2

    zdisp = -2.0 * pi * rhoA * d_eta_I1 * M1 -
            pi * rhoA * mbar *
            (c1 * d_eta_I2 + c2 * eta * I2) * M2

    a = ahc + adisp
    z = 1.0 + zhc + zdisp

    return (
        a = a,
        z = z,
        zhc = zhc,
        zdisp = zdisp,
        ahc = ahc,
        adisp = adisp,
        eta = eta,
        mbar = mbar,
        d = d,
        g = g
    )
end

function _rho_from_eta(eta, T, x, m, sigma, eps)
    d = _diameters(T, sigma, eps)
    denom = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    return 6.0 * eta / (pi * denom)
end

function _pressure_at_eta(eta, T, x, m, sigma, eps, kij)
    rhoA = _rho_from_eta(eta, T, x, m, sigma, eps)
    c = _core(T, rhoA, x, m, sigma, eps, kij)
    rho = rhoA / (N_A * ANGSTROM3_TO_M3)
    return rho * R * T * c.z
end

function _density_roots(T, P, x, m, sigma, eps, kij)
    P > 0 || throw(ArgumentError("pressure must be positive"))

    ng = 360
    upper_eta = ETA_MAX - 1.0e-10
    etas = zeros(ng + 1)
    vals = zeros(ng + 1)

    for j in 0:ng
        eta = j == 0 ? 1.0e-12 : upper_eta * (j / ng)^2
        etas[j + 1] = eta
        vals[j + 1] = _pressure_at_eta(eta, T, x, m, sigma, eps, kij) - P
    end

    roots = Float64[]

    for j in 1:ng
        f1 = vals[j]
        f2 = vals[j + 1]

        if f1 == 0.0
            push!(roots, etas[j])
        elseif f1 * f2 < 0.0
            lo = etas[j]
            hi = etas[j + 1]
            flo = f1

            for _ in 1:80
                mid = 0.5 * (lo + hi)
                fm = _pressure_at_eta(mid, T, x, m, sigma, eps, kij) - P

                if abs(fm) < max(1.0e-7, 1.0e-11 * P)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end

            push!(roots, 0.5 * (lo + hi))
        end
    end

    sort!(roots)

    out = Float64[]
    for eta in roots
        if isempty(out) || abs(eta - out[end]) >= 1.0e-7
            push!(out, eta)
        end
    end

    return out
end

function _a_res(T, rhoA, x, m, sigma, eps, kij)
    return _core(T, rhoA, x, m, sigma, eps, kij).a
end

function _temperature_derivative(T, rhoA, x, m, sigma, eps, kij)
    h = max(1.0e-3, 1.0e-4 * T)

    return (
        _a_res(T - 2.0 * h, rhoA, x, m, sigma, eps, kij) -
        8.0 * _a_res(T - h, rhoA, x, m, sigma, eps, kij) +
        8.0 * _a_res(T + h, rhoA, x, m, sigma, eps, kij) -
        _a_res(T + 2.0 * h, rhoA, x, m, sigma, eps, kij)
    ) / (12.0 * h)
end

function _lnphi(T, rhoA, x, m, sigma, eps, kij)
    c = _core(T, rhoA, x, m, sigma, eps, kij)
    n = length(x)
    der = zeros(n)

    for k in 1:n
        h = 1.0e-6

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            der[k] = (
                _a_res(T, rhoA, xp, m, sigma, eps, kij) -
                _a_res(T, rhoA, xm, m, sigma, eps, kij)
            ) / (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h

            der[k] = (
                _a_res(T, rhoA, xp, m, sigma, eps, kij) - c.a
            ) / h
        end
    end

    common = c.a + c.z - 1.0
    return common .+ der .- sum(x .* der)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 > 0 || throw(ArgumentError("density must be positive"))

    n = length(_asvec(x, "x"))
    xv, mv, sv, ev, _, K = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, ones(n), kij
    )

    rhoA = rho_mol_m3 * N_A * ANGSTROM3_TO_M3
    c = _core(T_K, rhoA, xv, mv, sv, ev, K)
    P = rho_mol_m3 * R * T_K * c.z

    return (
        P_Pa = P,
        Z = c.z,
        Ares_J_mol = R * T_K * c.a,
        converged = isfinite(P)
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    P_Pa > 0 || throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev, wv, K = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    ph = _phase_symbol(phase)
    roots = _density_roots(T_K, P_Pa, xv, mv, sv, ev, K)

    isempty(roots) && throw(ErrorException("density calculation did not converge"))

    eta = if ph == :vapor
        first(roots)
    elseif ph == :liquid
        last(roots)
    else
        best_eta = first(roots)
        best_g = Inf

        for root in roots
            rhoA_trial = _rho_from_eta(root, T_K, xv, mv, sv, ev)
            c_trial = _core(T_K, rhoA_trial, xv, mv, sv, ev, K)

            if c_trial.z > 0.0
                g_trial = c_trial.a + c_trial.z - 1.0 - log(c_trial.z)

                if g_trial < best_g
                    best_g = g_trial
                    best_eta = root
                end
            end
        end

        best_eta
    end

    rhoA = _rho_from_eta(eta, T_K, xv, mv, sv, ev)
    rho = rhoA / (N_A * ANGSTROM3_TO_M3)
    c = _core(T_K, rhoA, xv, mv, sv, ev, K)

    dadt = _temperature_derivative(T_K, rhoA, xv, mv, sv, ev, K)
    lnph = _lnphi(T_K, rhoA, xv, mv, sv, ev, K)

    hres = R * T_K * (-T_K * dadt + c.z - 1.0)
    sres = R * (-T_K * dadt - c.a + log(c.z))
    massrho = rho * sum(xv .* wv) / 1000.0

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = massrho,
        Z = c.z,
        Ares_J_mol = R * T_K * c.a,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnph,
        phi = exp.(lnph),
        converged = true,
        phase = String(ph)
    )
end

function _bubble_eval(T, P, xl, m, sigma, eps, kij)
    lroots = _density_roots(T, P, xl, m, sigma, eps, kij)
    isempty(lroots) && return nothing

    eta_l = last(lroots)
    rho_lA = _rho_from_eta(eta_l, T, xl, m, sigma, eps)
    lnphi_l = _lnphi(T, rho_lA, xl, m, sigma, eps, kij)

    y = copy(xl)

    for _ in 1:60
        vroots = _density_roots(T, P, y, m, sigma, eps, kij)
        isempty(vroots) && return nothing

        eta_v = first(vroots)
        rho_vA = _rho_from_eta(eta_v, T, y, m, sigma, eps)
        lnphi_v = _lnphi(T, rho_vA, y, m, sigma, eps, kij)

        lnK = lnphi_l .- lnphi_v
        ytrial = xl .* exp.(clamp.(lnK, -60.0, 60.0))
        sy = sum(ytrial)

        isfinite(sy) && sy > 0.0 || return nothing

        yn = ytrial ./ sy
        ynew = 0.5 .* y .+ 0.5 .* yn

        if maximum(abs.(ynew .- y)) < 1.0e-9
            y = ynew
            break
        end

        y = ynew
    end

    vroots = _density_roots(T, P, y, m, sigma, eps, kij)
    isempty(vroots) && return nothing

    eta_v = first(vroots)
    rho_vA = _rho_from_eta(eta_v, T, y, m, sigma, eps)
    lnphi_v = _lnphi(T, rho_vA, y, m, sigma, eps, kij)

    lnK = lnphi_l .- lnphi_v
    yraw = xl .* exp.(clamp.(lnK, -60.0, 60.0))
    residual = sum(yraw) - 1.0

    return (
        residual = residual,
        y = y,
        rho_l = rho_lA / (N_A * ANGSTROM3_TO_M3),
        rho_v = rho_vA / (N_A * ANGSTROM3_TO_M3)
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    xv, mv, sv, ev, _, K = _validate_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))
    all(xv .> 0.0) ||
        throw(ArgumentError("bubble_point requires both liquid components to be present"))

    logs = collect(range(-1.0, stop = 10.0, length = 100))
    previous = nothing
    best = nothing
    bracket = nothing

    for lp in logs
        P = 10.0^lp
        q = _bubble_eval(T_K, P, xv, mv, sv, ev, K)
        q === nothing && continue

        if best === nothing || abs(q.residual) < abs(best.q.residual)
            best = (P = P, q = q)
        end

        if previous !== nothing &&
           previous.q.residual * q.residual <= 0.0
            bracket = (previous.P, P, previous.q.residual, q.residual)
            break
        end

        previous = (P = P, q = q)
    end

    if bracket === nothing
        if best === nothing
            return (
                P_Pa = NaN,
                y_vapor = [NaN, NaN],
                rho_liquid_mol_m3 = NaN,
                rho_vapor_mol_m3 = NaN,
                converged = false
            )
        end

        return (
            P_Pa = best.P,
            y_vapor = best.q.y,
            rho_liquid_mol_m3 = best.q.rho_l,
            rho_vapor_mol_m3 = best.q.rho_v,
            converged = abs(best.q.residual) < 1.0e-6
        )
    end

    lo, hi, flo, fhi = bracket
    ans = nothing

    for _ in 1:60
        mid = sqrt(lo * hi)
        q = _bubble_eval(T_K, mid, xv, mv, sv, ev, K)
        q === nothing && break

        ans = (P = mid, q = q)

        abs(q.residual) < 1.0e-8 && break

        if flo * q.residual <= 0.0
            hi = mid
            fhi = q.residual
        else
            lo = mid
            flo = q.residual
        end
    end

    ans === nothing && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    return (
        P_Pa = ans.P,
        y_vapor = ans.q.y,
        rho_liquid_mol_m3 = ans.q.rho_l,
        rho_vapor_mol_m3 = ans.q.rho_v,
        converged = abs(ans.q.residual) < 1.0e-6
    )
end

end