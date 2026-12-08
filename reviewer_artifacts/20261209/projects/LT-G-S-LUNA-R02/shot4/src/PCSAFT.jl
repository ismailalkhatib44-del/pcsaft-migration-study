module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7405

const ACOEFF = [
    0.91056314451539  -0.30840169182720  -0.09061483509767
    0.63612814494991   0.18605311591713   0.45278428063920
    2.68613478913903  -2.50300472586548   0.59627007280101
  -26.5473624914884   21.4197936296668   -1.72418291311787
   97.7592087835073  -65.2558853303492   -4.13021125311661
 -159.591540865600   83.3186804808856   13.7766318697211
   91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BCOEFF = [
    0.72409469413165  -0.57554980753450   0.09768831158356
    2.23827918610000   0.69950955210000  -0.25575749820000
   -4.00258494850000   3.89256733900000  -9.15585615300000
  -21.0035768150000  -17.2154716480000   20.6420759740000
   26.8556413630000  192.6722644700000  -38.8044300520000
  206.551338410000  -161.826461650000   93.6267740770000
 -355.602356120000  -165.207693460000   -29.6669055850000
]

function _vector(v, name)
    v isa Number && throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _prepare(T, x, m, sigma_A, epsilon_K, kij)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive"))

    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")

    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(mm) == n || throw(ArgumentError("m has the wrong dimension"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong dimension"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong dimension"))

    all(xx .>= 0) || throw(ArgumentError("composition cannot be negative"))
    all(mm .> 0) || throw(ArgumentError("m must be positive"))
    all(ss .> 0) || throw(ArgumentError("sigma_A must be positive"))
    all(ee .> 0) || throw(ArgumentError("epsilon_K must be positive"))

    total_x = sum(xx)
    total_x > 0 || throw(ArgumentError("composition must have positive sum"))
    xx ./= total_x

    kk = Float64.(kij)
    size(kk) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xx, mm, ss, ee, kk
end

function _parameters(T, m, sigma, epsilon, kij)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    all(d .> 0) || throw(ArgumentError("effective segment diameter must be positive"))

    n = length(m)
    sij = zeros(n, n)
    uij = zeros(n, n)

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (sigma[i] + sigma[j])
            uij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        end
    end

    return (
        m = copy(m),
        sigma = copy(sigma),
        epsilon = copy(epsilon),
        d = d,
        sij = sij,
        uij = uij,
        kij = copy(kij)
    )
end

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    aa = zeros(7)
    bb = zeros(7)

    for i in 1:7
        aa[i] = ACOEFF[i, 1] + q1 * ACOEFF[i, 2] + q2 * ACOEFF[i, 3]
        bb[i] = BCOEFF[i, 1] + q1 * BCOEFF[i, 2] + q2 * BCOEFF[i, 3]
    end

    return aa, bb
end

function _c1(eta, mbar)
    s = 1 - eta
    q = 20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4
    denominator = 1 +
        mbar * (8 * eta - 2 * eta^2) / s^4 +
        (1 - mbar) * q / (s * (2 - eta))^2
    return 1 / denominator
end

function _c2(eta, mbar, c1)
    s = 1 - eta
    return -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / s^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (s * (2 - eta))^3
    )
end

function _raw(T, rho_mol_m3, x, p)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("density must be positive"))

    n = length(p.m)
    mbar = dot(x, p.m)
    mbar > 0 || throw(ArgumentError("mean segment number must be positive"))

    rho_A3 = rho_mol_m3 * NA * ANGSTROM3_TO_M3

    z0 = (π / 6) * rho_A3 * dot(x, p.m)
    z1 = (π / 6) * rho_A3 * dot(x, p.m .* p.d)
    z2 = (π / 6) * rho_A3 * dot(x, p.m .* p.d.^2)
    eta = (π / 6) * rho_A3 * dot(x, p.m .* p.d.^3)

    0 < eta < ETA_MAX ||
        throw(ArgumentError("density is outside the physical packing range"))

    s = 1 - eta

    fhs = mbar * (
        3 * z1 * z2 / s +
        z2^3 / (eta * s^2) +
        (z2^3 / eta^2 - z0) * log(s)
    ) / z0

    gij = zeros(n, n)
    dgij_drho = zeros(n, n)

    for i in 1:n
        for j in 1:n
            dij = p.d[i] * p.d[j] / (p.d[i] + p.d[j])

            gij[i, j] =
                1 / s +
                3 * dij * z2 / s^2 +
                2 * (dij * z2)^2 / s^3

            dgij_drho[i, j] =
                1 / s^2 +
                3 * dij * z2 * (1 + eta) / (eta * s^3) +
                (dij * z2 / s^2)^2 * (4 + 2 * eta) / eta
        end
    end

    fhc = 0.0
    for i in 1:n
        fhc += x[i] * (1 - p.m[i]) * log(gij[i, i])
    end

    aa, bb = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 0:6
        I1 += aa[j + 1] * eta^j
        I2 += bb[j + 1] * eta^j
        d_eta_I1 += aa[j + 1] * (j + 1) * eta^j
        d_eta_I2 += bb[j + 1] * (j + 1) * eta^j
    end

    order1 = 0.0
    order2 = 0.0

    for i in 1:n
        for j in 1:n
            term = x[i] * x[j] * p.m[i] * p.m[j] * p.sij[i, j]^3
            order1 += term * p.uij[i, j] / T
            order2 += term * (p.uij[i, j] / T)^2
        end
    end

    c1 = _c1(eta, mbar)
    c2 = _c2(eta, mbar, c1)

    fdsp =
        -2 * π * rho_A3 * I1 * order1 -
        π * rho_A3 * mbar * c1 * I2 * order2

    ares = fhs + fhc + fdsp

    zhs = mbar * (
        eta / s +
        3 * z1 * z2 / (z0 * s^2) +
        z2^3 / z0 * (3 - eta) / s^3
    )

    zhc = 0.0
    for i in 1:n
        zhc += x[i] * (1 - p.m[i]) * eta *
               dgij_drho[i, i] / gij[i, i]
    end

    zdsp =
        -2 * π * rho_A3 * d_eta_I1 * order1 -
        π * rho_A3 * mbar * order2 *
        (c2 * I2 * eta + c1 * d_eta_I2)

    return (
        a = ares,
        Z = 1 + zhs + zhc + zdsp,
        eta = eta,
        gij = gij
    )
end

function _pressure_from_eta(T, eta, x, p)
    z3t = (π / 6) * dot(x, p.m .* p.d.^3)
    z3t > 0 || throw(ArgumentError("segment volume must be positive"))

    rho_A3 = eta / z3t
    rho_mol_m3 = rho_A3 / (NA * ANGSTROM3_TO_M3)
    c = _raw(T, rho_mol_m3, x, p)

    return c.Z * rho_mol_m3 * R * T, rho_mol_m3, c
end

function _add_root!(roots, root_eta, root_rho, root_c)
    isfinite(root_eta) && isfinite(root_rho) &&
    isfinite(root_c.Z) && root_c.Z > 0 || return

    for old in roots
        abs(old.eta - root_eta) <= 1.0e-8 && return
    end

    push!(roots, (eta = root_eta, rho = root_rho, c = root_c))
end

function _roots(T, P, x, p)
    eta_hi = ETA_MAX * (1 - 1.0e-10)
    grid = vcat(
        collect(10.0 .^ range(-12.0, -3.0, length = 360)),
        collect(range(1.0e-3, eta_hi, length = 1200))
    )

    roots = NamedTuple[]
    last_eta = NaN
    last_f = NaN

    for eta in grid
        q = try
            _pressure_from_eta(T, eta, x, p)
        catch
            nothing
        end
        q === nothing && continue

        pressure, rho, c = q
        f = pressure - P
        isfinite(f) && isfinite(c.Z) || continue

        if f == 0
            _add_root!(roots, eta, rho, c)
        elseif isfinite(last_f) && signbit(f) != signbit(last_f)
            lo = last_eta
            hi = eta
            flo = last_f
            root_eta = (lo + hi) / 2

            for _ in 1:160
                mid = (lo + hi) / 2
                pm, _, _ = _pressure_from_eta(T, mid, x, p)
                fm = pm - P
                root_eta = mid

                if abs(fm) / max(P, 1.0) < 1.0e-13 ||
                   hi - lo < 1.0e-14
                    break
                end

                if signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end

            pr, rr, cr = _pressure_from_eta(T, root_eta, x, p)
            _add_root!(roots, root_eta, rr, cr)
        end

        last_eta = eta
        last_f = f
    end

    return roots
end

function _state_at_root(T, x, p, selected)
    rho = selected.rho
    c = selected.c

    hT = min(0.01, 0.01 * T)
    hT = max(hT, 1.0e-8)
    while T - 2 * hT <= 0
        hT *= 0.5
    end

    pm2 = _parameters(T - 2 * hT, p.m, p.sigma, p.epsilon, p.kij)
    pm1 = _parameters(T - hT, p.m, p.sigma, p.epsilon, p.kij)
    pp1 = _parameters(T + hT, p.m, p.sigma, p.epsilon, p.kij)
    pp2 = _parameters(T + 2 * hT, p.m, p.sigma, p.epsilon, p.kij)

    am2 = _raw(T - 2 * hT, rho, x, pm2).a
    am1 = _raw(T - hT, rho, x, pm1).a
    ap1 = _raw(T + hT, rho, x, pp1).a
    ap2 = _raw(T + 2 * hT, rho, x, pp2).a

    dadt = (am2 - 8 * am1 + 8 * ap1 - ap2) / (12 * hT)

    n = length(x)
    dadx = zeros(n)

    for k in 1:n
        hx = min(1.0e-6, max(x[k] * 0.5, 1.0e-8))

        if x[k] >= hx
            xp = copy(x)
            xm = copy(x)
            xp[k] += hx
            xm[k] -= hx
            dadx[k] = (
                _raw(T, rho, xp, p).a -
                _raw(T, rho, xm, p).a
            ) / (2 * hx)
        else
            xp = copy(x)
            xp[k] += hx
            dadx[k] = (
                _raw(T, rho, xp, p).a -
                _raw(T, rho, x, p).a
            ) / hx
        end
    end

    correction = dot(x, dadx)
    lnphi = fill(c.a + c.Z - 1 - log(c.Z), n) .+ dadx .- correction

    hres = R * T * (-T * dadt + c.Z - 1)
    sres = R * (-T * dadt - c.a + log(c.Z))

    return (
        rho = rho,
        Z = c.Z,
        a = c.a,
        lnphi = lnphi,
        Ares = R * T * c.a,
        Hres = hres,
        Sres = sres,
        eta = selected.eta
    )
end

function _select_state(T, P, x, p, phase)
    isfinite(P) && P > 0 ||
        throw(ArgumentError("pressure must be positive"))

    key = lowercase(String(phase))
    key in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, x, p)
    isempty(roots) && return nothing

    selected =
        if key == "vapor"
            roots[argmin([q.eta for q in roots])]
        elseif key == "liquid"
            roots[argmax([q.eta for q in roots])]
        else
            roots[argmin([
                q.c.a + q.c.Z - 1 - log(q.c.Z) for q in roots
            ])]
        end

    return _state_at_root(T, x, p, selected)
end

function _invalid_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = fill(NaN, n),
        lnphi = fill(NaN, n),
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)

    xx, mm, ss, ee, kk = _prepare(T, x, m, sigma_A, epsilon_K, kij)

    mw = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mw) == length(xx) ||
        throw(ArgumentError("molar mass has the wrong dimension"))
    all(mw .> 0) ||
        throw(ArgumentError("molar mass must be positive"))

    p = _parameters(T, mm, ss, ee, kk)
    result = _select_state(T, P, xx, p, phase)

    result === nothing && return _invalid_state(length(xx))

    phi = exp.(result.lnphi)
    mwmix = dot(xx, mw) / 1000.0

    finite_result = all(isfinite, (
        result.rho,
        result.Z,
        result.Ares,
        result.Hres,
        result.Sres
    )) && all(isfinite, result.lnphi)

    return (
        rho_mol_m3 = result.rho,
        rho_mass_kg_m3 = result.rho * mwmix,
        Z = result.Z,
        Ares_J_mol = result.Ares,
        Hres_J_mol = result.Hres,
        Sres_J_mol_K = result.Sres,
        phi = phi,
        lnphi = result.lnphi,
        converged = finite_result
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    xx, mm, ss, ee, kk = _prepare(T, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("density must be positive"))

    p = _parameters(T, mm, ss, ee, kk)
    c = _raw(T, rho, xx, p)

    return (
        P_Pa = c.Z * rho * R * T,
        Z = c.Z,
        Ares_J_mol = R * T * c.a,
        converged = isfinite(c.Z) && isfinite(c.a)
    )
end

function _bubble_at(T, P, x_liquid, p)
    liquid = _select_state(T, P, x_liquid, p, "liquid")
    liquid === nothing && return nothing

    y = copy(x_liquid)

    for _ in 1:240
        vapor = _select_state(T, P, y, p, "vapor")
        vapor === nothing && return nothing

        Kx = x_liquid .* exp.(
            clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
        )
        total = sum(Kx)
        total > 0 && isfinite(total) || return nothing

        yn = Kx ./ total
        ynew = 0.5 .* y .+ 0.5 .* yn

        if maximum(abs.(ynew .- y)) < 1.0e-11
            vapor = _select_state(T, P, yn, p, "vapor")
            vapor === nothing && return nothing

            Kx = x_liquid .* exp.(
                clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
            )
            total = sum(Kx)

            return (
                f = total - 1,
                y = Kx ./ total,
                liquid = liquid,
                vapor = vapor
            )
        end

        y = ynew
    end

    vapor = _select_state(T, P, y, p, "vapor")
    vapor === nothing && return nothing

    Kx = x_liquid .* exp.(
        clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
    )
    total = sum(Kx)

    return (
        f = total - 1,
        y = Kx ./ total,
        liquid = liquid,
        vapor = vapor
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    raw_x =
        x_liquid isa Number ?
        [Float64(x_liquid), 1.0 - Float64(x_liquid)] :
        Float64.(collect(x_liquid))

    length(raw_x) == 2 ||
        throw(ArgumentError("bubble point requires a binary liquid"))

    T = Float64(T_K)
    x, mm, ss, ee, kk = _prepare(T, raw_x, m, sigma_A, epsilon_K, kij)

    mw = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mw) == 2 ||
        throw(ArgumentError("molar mass must have length two"))
    all(mw .> 0) ||
        throw(ArgumentError("molar mass must be positive"))

    p = _parameters(T, mm, ss, ee, kk)

    pressure_grid = collect(10.0 .^ range(-1.0, 10.0, length = 240))
    previous_pressure = NaN
    previous_f = NaN
    bracket = nothing

    for pressure in pressure_grid
        q = _bubble_at(T, pressure, x, p)
        q === nothing && continue
        isfinite(q.f) || continue

        if q.f == 0
            bracket = (pressure, pressure, q.f)
            break
        elseif isfinite(previous_f) &&
               signbit(previous_f) != signbit(q.f)
            bracket = (previous_pressure, pressure, previous_f)
            break
        end

        previous_pressure = pressure
        previous_f = q.f
    end

    bracket === nothing && return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    lo, hi, flo = bracket

    if lo == hi
        q = _bubble_at(T, lo, x, p)
        q === nothing && return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
        best = (lo, q)
    else
        best = nothing

        for _ in 1:160
            mid = sqrt(lo * hi)
            q = _bubble_at(T, mid, x, p)
            q === nothing && break

            best = (mid, q)
            abs(q.f) < 1.0e-11 && break

            if signbit(flo) == signbit(q.f)
                lo = mid
                flo = q.f
            else
                hi = mid
            end
        end

        best === nothing && return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    pressure, q = best

    return (
        P_Pa = pressure,
        y_vapor = q.y,
        rho_liquid_mol_m3 = q.liquid.rho,
        rho_vapor_mol_m3 = q.vapor.rho,
        converged = isfinite(q.f) && abs(q.f) < 1.0e-7
    )
end

end