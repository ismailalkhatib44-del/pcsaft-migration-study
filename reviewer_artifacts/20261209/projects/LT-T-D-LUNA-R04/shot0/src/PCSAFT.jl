module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM = 1.0e-10
const PI = π
const ETA_MAX = 0.7404

const ACOEF = [
     0.9105631445   0.6361281449    2.6861347891  -26.5473624910   97.7592087840  -159.5915408700   91.2977740840;
    -0.3084016918   0.1860531159   -2.5030047259   21.4197936290  -65.2558853300    83.3186804810  -33.7469229300;
    -0.0906148351   0.4527842806    0.5962700728   -1.7241829131   -4.1302112531    13.7766318700   -8.6728470368
]

const BCOEF = [
      0.7240946941    2.2382791861   -4.0025849485  -21.0035768150   26.8556413630   206.5513384100  -355.6023561200;
     -0.5755498075    0.6995095521    3.8925673390  -17.2154716480  192.6722644700  -161.8264616500  -165.2076934600;
      0.0976883116   -0.2557574982   -9.1558561530   20.6420759740  -38.8044300520    93.6267740770   -29.6669055850
]

function _prepare(T, P, x_in, m_in, sigma_in, epsilon_in, mass_in, kij_in;
                  rho = nothing)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be finite and positive"))

    x = Float64.(collect(x_in))
    m = Float64.(collect(m_in))
    sigma = Float64.(collect(sigma_in))
    epsilon = Float64.(collect(epsilon_in))
    mass = Float64.(collect(mass_in))
    kij = Matrix{Float64}(kij_in)

    n = length(x)
    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mass) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, x) || throw(ArgumentError("composition contains non-finite values"))
    all(isfinite, m) || throw(ArgumentError("m contains non-finite values"))
    all(isfinite, sigma) || throw(ArgumentError("sigma_A contains non-finite values"))
    all(isfinite, epsilon) || throw(ArgumentError("epsilon_K contains non-finite values"))
    all(isfinite, mass) || throw(ArgumentError("molar masses contain non-finite values"))
    all(isfinite, kij) || throw(ArgumentError("kij contains non-finite values"))

    all(x .>= 0.0) || throw(ArgumentError("composition must be nonnegative"))
    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must be sum-normalized"))
    x ./= sx

    all(m .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(sigma .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(epsilon .> 0.0) || throw(ArgumentError("segment energies must be positive"))
    all(mass .> 0.0) || throw(ArgumentError("molar masses must be positive"))

    for i in 1:n
        abs(kij[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(kij[i, j] - kij[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if rho !== nothing
        isfinite(rho) && rho > 0.0 ||
            throw(ArgumentError("molar density must be finite and positive"))
    end

    return T, P, x, m, sigma, epsilon, mass, kij
end

function _core_rho(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    rho_num = rho * ANGSTROM^3 / NA

    moments = zeros(Float64, 4)
    for q in 0:3
        moments[q + 1] = sum(x .* m .* d.^q)
    end

    moments[4] > 0.0 || return nothing
    zeta = (PI / 6.0) .* rho_num .* moments
    eta = zeta[4]

    eta > 0.0 && eta < ETA_MAX || return nothing
    zeta[1] > 0.0 || return nothing

    mbar = sum(x .* m)
    mbar > 0.0 || return nothing

    one_minus_eta = 1.0 - eta
    zhs = eta / one_minus_eta +
          3.0 * zeta[2] * zeta[3] / zeta[1] / one_minus_eta^2 +
          (3.0 * zeta[3]^3 - eta * zeta[3]^3) /
          zeta[1] / one_minus_eta^3

    gii = zeros(Float64, n)
    rho_dgii = zeros(Float64, n)

    for i in 1:n
        dij = 0.5 * d[i]
        gii[i] = 1.0 / one_minus_eta +
                 dij * 3.0 * zeta[3] / one_minus_eta^2 +
                 dij^2 * 2.0 * zeta[3]^2 / one_minus_eta^3

        rho_dgii[i] = eta / one_minus_eta^2 +
                      dij * (3.0 * zeta[3] / one_minus_eta^2 +
                             6.0 * zeta[3] * eta / one_minus_eta^3) +
                      dij^2 * (4.0 * zeta[3]^2 / one_minus_eta^3 +
                               6.0 * zeta[3]^2 * eta / one_minus_eta^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) / gii[i] * rho_dgii[i]
    end

    sigmaij = zeros(Float64, n, n)
    epsilonij = zeros(Float64, n, n)
    moment1 = 0.0
    moment2 = 0.0

    for i in 1:n
        for j in 1:n
            sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
            epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            epsilonij[i, j] > 0.0 || return nothing

            weight = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
            moment1 += weight * epsilonij[i, j] / T
            moment2 += weight * (epsilonij[i, j] / T)^2
        end
    end

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    c1term = 0.0
    c2term = 0.0

    for k in 0:6
        ai[k + 1] = ACOEF[1, k + 1] +
                    (mbar - 1.0) / mbar * ACOEF[2, k + 1] +
                    (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * ACOEF[3, k + 1]
        bi[k + 1] = BCOEF[1, k + 1] +
                    (mbar - 1.0) / mbar * BCOEF[2, k + 1] +
                    (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * BCOEF[3, k + 1]
    end

    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0
    for k in 0:6
        i1 += ai[k + 1] * eta^k
        i2 += bi[k + 1] * eta^k
        di1 += ai[k + 1] * (k + 1.0) * eta^k
        di2 += bi[k + 1] * (k + 1.0) * eta^k
    end

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (one_minus_eta^2 * (2.0 - eta)^2)
    )

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus_eta^3 * (2.0 - eta)^3)
    )

    zdisp = -2.0 * PI * rho_num * di1 * moment1 -
            PI * rho_num * mbar * (c1 * di2 + c2 * eta * i2) * moment2

    z = 1.0 + zhc + zdisp
    isfinite(z) && z > 0.0 || return nothing

    ahs = (
        3.0 * zeta[2] * zeta[3] / one_minus_eta +
        zeta[3]^3 / eta / one_minus_eta^2 +
        (zeta[3]^3 / eta^2 - zeta[1]) * log(one_minus_eta)
    ) / zeta[1]

    ahc = mbar * ahs
    for i in 1:n
        gii[i] > 0.0 || return nothing
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * PI * rho_num * i1 * moment1 -
            PI * rho_num * mbar * c1 * i2 * moment2
    a = ahc + adisp

    isfinite(a) || return nothing

    return (
        a = a,
        Z = z,
        eta = eta,
        rho_num = rho_num,
        d = d,
        mbar = mbar
    )
end

function _core_eta(T, eta, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sum3 = sum(x .* m .* d.^3)
    sum3 > 0.0 || return nothing
    rho_num = 6.0 * eta / (PI * sum3)
    rho = rho_num * NA / ANGSTROM^3
    return _core_rho(T, rho, x, m, sigma, epsilon, kij)
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    core = _core_eta(T, eta, x, m, sigma, epsilon, kij)
    core === nothing && return NaN
    rho = core.rho_num * NA / ANGSTROM^3
    return core.Z * R * T * rho
end

function _eta_grid()
    low = 10.0 .^ collect(range(-12.0, -2.0; length = 100))
    high = collect(range(0.01, ETA_MAX; length = 320))
    return vcat(low, high)
end

function _find_roots(T, P, x, m, sigma, epsilon, kij)
    grid = _eta_grid()
    roots = Float64[]

    previous_eta = NaN
    previous_f = NaN

    for eta in grid
        p = _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
        isfinite(p) || continue
        f = p - P

        if abs(f) <= max(1.0e-5, 1.0e-8 * P)
            push!(roots, eta)
        end

        if isfinite(previous_f) && f * previous_f < 0.0
            lo = previous_eta
            hi = eta
            flo = previous_f

            for _ in 1:80
                mid = 0.5 * (lo + hi)
                pmid = _pressure_eta(T, mid, x, m, sigma, epsilon, kij)
                isfinite(pmid) || break
                fmid = pmid - P

                if abs(fmid) <= max(1.0e-5, 1.0e-10 * P)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fmid <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fmid
                end
            end

            push!(roots, 0.5 * (lo + hi))
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-6
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _newton_eta(T, P, x, m, sigma, epsilon, kij, phase)
    eta = phase == "vapor" ? 1.0e-5 : 0.5

    for _ in 1:100
        p = _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
        isfinite(p) || return NaN
        abs(p / P - 1.0) < 1.0e-9 && return eta

        h = max(1.0e-7, eta * 1.0e-4)
        lo = max(1.0e-12, eta - h)
        hi = min(ETA_MAX, eta + h)
        p1 = _pressure_eta(T, lo, x, m, sigma, epsilon, kij)
        p2 = _pressure_eta(T, hi, x, m, sigma, epsilon, kij)
        isfinite(p1) && isfinite(p2) || return NaN

        dp = (p2 - p1) / (hi - lo)
        isfinite(dp) && abs(dp) > 0.0 || return NaN

        candidate = clamp(eta - (p - P) / dp, 1.0e-12, ETA_MAX)
        pcandidate = _pressure_eta(T, candidate, x, m, sigma, epsilon, kij)

        if isfinite(pcandidate) && abs(pcandidate - P) < abs(p - P)
            eta = candidate
        else
            eta = 0.5 * (eta + candidate)
        end
    end

    return NaN
end

function _lnphi_from_core(T, rho, x, m, sigma, epsilon, kij, core)
    n = length(x)
    da = zeros(Float64, n)
    h = 1.0e-6

    for k in 1:n
        step = h * max(1.0, abs(x[k]))

        if x[k] > 2.0 * step
            xm = copy(x)
            xp = copy(x)
            xm[k] -= step
            xp[k] += step

            cm = _core_rho(T, rho, xm, m, sigma, epsilon, kij)
            cp = _core_rho(T, rho, xp, m, sigma, epsilon, kij)
            if cm === nothing || cp === nothing
                da[k] = NaN
            else
                da[k] = (cp.a - cm.a) / (2.0 * step)
            end
        else
            x1 = copy(x)
            x2 = copy(x)
            x1[k] += step
            x2[k] += 2.0 * step

            c1 = _core_rho(T, rho, x1, m, sigma, epsilon, kij)
            c2 = _core_rho(T, rho, x2, m, sigma, epsilon, kij)
            if c1 === nothing || c2 === nothing
                da[k] = NaN
            else
                da[k] = (-3.0 * core.a + 4.0 * c1.a - c2.a) / (2.0 * step)
            end
        end
    end

    all(isfinite, da) || return nothing
    common = core.a + core.Z - 1.0 - dot(x, da)
    lnphi = common .+ da .- log(core.Z)
    all(isfinite, lnphi) || return nothing
    return lnphi
end

function _phase_solution(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _find_roots(T, P, x, m, sigma, epsilon, kij)

    if isempty(roots) && phase != "stable"
        fallback = _newton_eta(T, P, x, m, sigma, epsilon, kij, phase)
        isfinite(fallback) && push!(roots, fallback)
    end

    if isempty(roots)
        return (ok = false, core = nothing, rho = NaN, lnphi = Float64[])
    end

    eta = first(roots)

    if phase == "liquid"
        eta = last(roots)
    elseif phase == "stable"
        best_g = Inf
        best_eta = NaN
        for candidate in roots
            c = _core_eta(T, candidate, x, m, sigma, epsilon, kij)
            c === nothing && continue
            g = c.a + c.Z - 1.0 - log(c.Z)
            if g < best_g
                best_g = g
                best_eta = candidate
            end
        end
        isfinite(best_eta) || return (ok = false, core = nothing, rho = NaN, lnphi = Float64[])
        eta = best_eta
    end

    core = _core_eta(T, eta, x, m, sigma, epsilon, kij)
    core === nothing && return (ok = false, core = nothing, rho = NaN, lnphi = Float64[])

    rho = core.rho_num * NA / ANGSTROM^3
    lnphi = _lnphi_from_core(T, rho, x, m, sigma, epsilon, kij, core)
    lnphi === nothing && return (ok = false, core = nothing, rho = NaN, lnphi = Float64[])

    return (ok = true, core = core, rho = rho, lnphi = lnphi)
end

function _thermo(T, rho, x, m, sigma, epsilon, kij, core)
    hT = 1.0e-4 * T
    cminus = _core_rho(T - hT, rho, x, m, sigma, epsilon, kij)
    cplus = _core_rho(T + hT, rho, x, m, sigma, epsilon, kij)

    if cminus === nothing || cplus === nothing
        return NaN, NaN
    end

    dadT = (cplus.a - cminus.a) / (2.0 * hT)
    hres = R * T * (-T * dadT + core.Z - 1.0)
    sres = R * (-T * dadT - core.a + log(core.Z))

    return hres, sres
end

function _state_failure(n, message)
    nanv = fill(NaN, n)
    return (
        rho_mol_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = nanv,
        phi = nanv,
        converged = false,
        message = message
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    phase_s = phase isa Symbol ? String(phase) : String(phase)
    phase_s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    T, P, xv, mv, sv, ev, massv, kv =
        _prepare(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    sol = _phase_solution(T, P, xv, mv, sv, ev, kv, phase_s)
    sol.ok || return _state_failure(length(xv), "density root was not found")

    hres, sres = _thermo(T, sol.rho, xv, mv, sv, ev, kv, sol.core)
    isfinite(hres) && isfinite(sres) ||
        return _state_failure(length(xv), "caloric-property derivative failed")

    phi = exp.(sol.lnphi)

    return (
        rho_mol_m3 = sol.rho,
        Z = sol.core.Z,
        Ares_J_mol = R * T * sol.core.a,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = sol.lnphi,
        phi = phi,
        converged = true,
        message = "converged"
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                           kij)
    T, _, xv, mv, sv, ev, massv, kv =
        _prepare(T_K, 1.0, x, m, sigma_A, epsilon_K,
                 ones(length(collect(x))), kij; rho = rho_mol_m3)

    core = _core_rho(T, rho_mol_m3, xv, mv, sv, ev, kv)
    core === nothing && return (
        P_Pa = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        converged = false,
        message = "density is outside the physical PC-SAFT range"
    )

    return (
        P_Pa = core.Z * R * T * rho_mol_m3,
        Z = core.Z,
        Ares_J_mol = R * T * core.a,
        converged = true,
        message = "converged"
    )
end

function _logistic(v)
    vc = clamp(v, -40.0, 40.0)
    return 1.0 / (1.0 + exp(-vc))
end

function _logit(y)
    yc = clamp(y, 1.0e-12, 1.0 - 1.0e-12)
    return log(yc / (1.0 - yc))
end

function _pure_saturation(T, mi, si, ei, massi)
    x = [1.0]
    m = [mi]
    sigma = [si]
    epsilon = [ei]
    mass = [massi]
    kij = zeros(1, 1)

    pressures = exp.(collect(range(log(1.0), log(1.0e8); length = 100)))
    previous_p = NaN
    previous_f = NaN

    for p in pressures
        liq = _phase_solution(T, p, x, m, sigma, epsilon, kij, "liquid")
        vap = _phase_solution(T, p, x, m, sigma, epsilon, kij, "vapor")

        if liq.ok && vap.ok
            f = liq.lnphi[1] - vap.lnphi[1]

            if isfinite(previous_f) && f * previous_f < 0.0
                lo = log(previous_p)
                hi = log(p)
                flo = previous_f

                for _ in 1:60
                    mid = 0.5 * (lo + hi)
                    pmid = exp(mid)
                    lmid = _phase_solution(T, pmid, x, m, sigma, epsilon, kij, "liquid")
                    vmid = _phase_solution(T, pmid, x, m, sigma, epsilon, kij, "vapor")
                    if !lmid.ok || !vmid.ok
                        break
                    end

                    fmid = lmid.lnphi[1] - vmid.lnphi[1]
                    if abs(fmid) < 1.0e-9
                        return pmid
                    elseif flo * fmid <= 0.0
                        hi = mid
                    else
                        lo = mid
                        flo = fmid
                    end
                end
                return exp(0.5 * (lo + hi))
            end

            previous_p = p
            previous_f = f
        end
    end

    return NaN
end

function _bubble_residual(u, v, T, xliq, m, sigma, epsilon, mass, kij)
    P = exp(clamp(u, log(1.0e-12), log(1.0e20)))
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    liq = _phase_solution(T, P, xliq, m, sigma, epsilon, kij, "liquid")
    vap = _phase_solution(T, P, y, m, sigma, epsilon, kij, "vapor")

    liq.ok && vap.ok || return (ok = false, r = [NaN, NaN], y = y, liq = liq, vap = vap)

    r = [
        log(xliq[1]) + liq.lnphi[1] - log(y[1]) - vap.lnphi[1],
        log(xliq[2]) + liq.lnphi[2] - log(y[2]) - vap.lnphi[2]
    ]

    return (ok = true, r = r, y = y, liq = liq, vap = vap)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xraw = Float64.(collect(x_liquid))
    length(xraw) == 2 ||
        throw(ArgumentError("bubble_point requires a binary liquid composition"))

    all(isfinite, xraw) || throw(ArgumentError("liquid composition is non-finite"))
    all(xraw .> 0.0) || throw(ArgumentError("bubble composition must be interior"))
    abs(sum(xraw) - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("liquid composition must be sum-normalized"))
    xliq = xraw ./ sum(xraw)

    T, _, _, mv, sv, ev, massv, kv =
        _prepare(T_K, 1.0, xliq, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

    psat1 = _pure_saturation(T, mv[1], sv[1], ev[1], massv[1])
    psat2 = _pure_saturation(T, mv[2], sv[2], ev[2], massv[2])

    if isfinite(psat1) && isfinite(psat2)
        p0 = xliq[1] * psat1 + xliq[2] * psat2
        y0 = clamp(xliq[1] * psat1 / p0, 1.0e-8, 1.0 - 1.0e-8)
    else
        p0 = 1.0e5
        y0 = xliq[1]
    end

    u = log(max(p0, 1.0e-8))
    v = _logit(y0)
    last = _bubble_residual(u, v, T, xliq, mv, sv, ev, massv, kv)

    for _ in 1:60
        last.ok || break
        normr = maximum(abs.(last.r))
        normr < 1.0e-8 && return (
            P_Pa = exp(u),
            y_vapor = last.y,
            rho_liquid_mol_m3 = last.liq.rho,
            rho_vapor_mol_m3 = last.vap.rho,
            converged = true,
            message = "converged"
        )

        du = 1.0e-4
        dv = 1.0e-4
        rp = _bubble_residual(u + du, v, T, xliq, mv, sv, ev, massv, kv)
        rm = _bubble_residual(u - du, v, T, xliq, mv, sv, ev, massv, kv)
        sp = _bubble_residual(u, v + dv, T, xliq, mv, sv, ev, massv, kv)
        sm = _bubble_residual(u, v - dv, T, xliq, mv, sv, ev, massv, kv)

        rp.ok && rm.ok && sp.ok && sm.ok || break

        j11 = (rp.r[1] - rm.r[1]) / (2.0 * du)
        j21 = (rp.r[2] - rm.r[2]) / (2.0 * du)
        j12 = (sp.r[1] - sm.r[1]) / (2.0 * dv)
        j22 = (sp.r[2] - sm.r[2]) / (2.0 * dv)

        det = j11 * j22 - j12 * j21
        isfinite(det) && abs(det) > 1.0e-14 || break

        step_u = (-last.r[1] * j22 + j12 * last.r[2]) / det
        step_v = (j21 * last.r[1] - j11 * last.r[2]) / det

        accepted = false
        scale = 1.0

        for _ in 1:14
            un = u + scale * step_u
            vn = v + scale * step_v
            trial = _bubble_residual(un, vn, T, xliq, mv, sv, ev, massv, kv)

            if trial.ok && maximum(abs.(trial.r)) < normr
                u = un
                v = vn
                last = trial
                accepted = true
                break
            end
            scale *= 0.5
        end

        accepted || break
    end

    yout = last.ok ? last.y : [y0, 1.0 - y0]
    rhol = last.ok ? last.liq.rho : NaN
    rhov = last.ok ? last.vap.rho : NaN

    return (
        P_Pa = exp(u),
        y_vapor = yout ./ sum(yout),
        rho_liquid_mol_m3 = rhol,
        rho_vapor_mol_m3 = rhov,
        converged = false,
        message = "bubble-point iteration did not converge"
    )
end

end