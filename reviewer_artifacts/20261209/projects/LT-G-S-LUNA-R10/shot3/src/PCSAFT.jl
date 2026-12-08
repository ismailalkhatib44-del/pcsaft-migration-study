module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI = π
const ETA_MAX = 0.7405

const ACOEF = [
    0.91056314451539 -0.30840169182720 -0.09061483509767
    0.63612814494991  0.18605311591713  0.45278428063920
    2.68613478913903 -2.50300472586548  0.59627007280101
  -26.5473624914884  21.4197936296668 -1.72418291311787
   97.7592087835073 -65.2558853303492 -4.13021125311661
 -159.591540865600  83.3186804808856  13.7766318697211
   91.2977740839123 -33.7469229297323 -8.67284703679646
]

const BCOEF = [
    0.72409469413165 -0.57554980753450  0.09768831158356
    2.23827918609380  0.69950955214436 -0.25575749816100
   -4.00258494846342  3.89256733908070 -9.15585615297321
  -21.0035768148465 -17.2154716477721 20.6420759743724
   26.8556413635561 192.672264465542  -38.8044300523650
  206.551338406025 -161.826461652982  93.6267740770146
 -355.602356121079 -165.207693460115 -29.6669055851473
]

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mw::Vector{Float64}
    kij::Matrix{Float64}
end

function _vec(v, name)
    if v isa Number
        return [Float64(v)]
    end
    try
        return Float64.(collect(v))
    catch
        throw(ArgumentError(string(name, " must be a numeric vector")))
    end
end

function _prepare(x0, m0, sigma0, epsilon0, mw0, kij0)
    x = _vec(x0, "x")
    m = _vec(m0, "m")
    sigma = _vec(sigma0, "sigma_A")
    epsilon = _vec(epsilon0, "epsilon_K")
    mw = _vec(mw0, "molar_mass_g_mol")

    n = length(x)
    (n == 1 || n == 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(m) == n ||
        throw(ArgumentError("m has the wrong length"))
    length(sigma) == n ||
        throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n ||
        throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    kij = if n == 1 && kij0 isa Number
        zeros(1, 1)
    else
        try
            Matrix{Float64}(Float64.(kij0))
        catch
            throw(ArgumentError("kij must be a numeric n by n matrix"))
        end
    end

    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, x) && all(isfinite, m) && all(isfinite, sigma) &&
        all(isfinite, epsilon) && all(isfinite, mw) && all(isfinite, kij) ||
        throw(ArgumentError("all inputs must be finite"))

    all(>(0.0), x) ||
        throw(ArgumentError("composition entries must be positive"))
    all(>(0.0), m) ||
        throw(ArgumentError("m must be positive"))
    all(>(0.0), sigma) ||
        throw(ArgumentError("sigma_A must be positive"))
    all(>(0.0), epsilon) ||
        throw(ArgumentError("epsilon_K must be positive"))
    all(>(0.0), mw) ||
        throw(ArgumentError("molar mass must be positive"))

    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    x ./= sx

    for i in 1:n
        abs(kij[i, i]) < 1.0e-10 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in (i + 1):n
            abs(kij[i, j] - kij[j, i]) < 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return x, Model(m, sigma, epsilon, mw, kij)
end

function _pair_data(T, model)
    n = length(model.m)
    d = zeros(n)
    dij = zeros(n, n)
    sij = zeros(n, n)
    uij = zeros(n, n)

    for i in 1:n
        d[i] = model.sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
    end

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (model.sigma[i] + model.sigma[j])
            dij[i, j] = d[i] * d[j] / (d[i] + d[j])
            uij[i, j] = (1.0 - model.kij[i, j]) *
                        sqrt(model.epsilon[i] * model.epsilon[j])
        end
    end

    return d, dij, sij, uij
end

function _coefficients(mbar)
    a = zeros(7)
    b = zeros(7)
    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar

    for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] +
               q1 * q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] +
               q1 * q2 * BCOEF[i, 3]
    end

    return a, b
end

function _orders(x, model, sij, uij, T)
    o1 = 0.0
    o2 = 0.0
    n = length(x)

    for i in 1:n
        for j in 1:n
            q = x[i] * x[j] * model.m[i] * model.m[j] * sij[i, j]^3
            e = uij[i, j] / T
            o1 += q * e
            o2 += q * e^2
        end
    end

    return o1, o2
end

function _c_terms(eta, mbar)
    om = 1.0 - eta

    f = (8.0 * eta - 2.0 * eta^2) / om^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2

    c1 = 1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)

    q2 = mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
         (1.0 - mbar) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (om * (2.0 - eta))^3
    c2 = -c1^2 * q2

    q3 = mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / om^6 +
         (1.0 - mbar) *
         (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
          480.0 * eta + 264.0) /
         (om * (2.0 - eta))^4
    c3 = 2.0 * c2^2 / c1 - c1^2 * q3

    return c1, c2, c3
end

function _calc(T, rho_particle, x, model)
    d, dij, sij, uij = _pair_data(T, model)
    n = length(x)

    moments = zeros(4)
    for i in 1:n
        for k in 0:3
            moments[k + 1] += x[i] * model.m[i] * d[i]^k
        end
    end
    moments .*= PI / 6.0

    z0 = rho_particle * moments[1]
    z1 = rho_particle * moments[2]
    z2 = rho_particle * moments[3]
    eta = rho_particle * moments[4]

    if !(isfinite(eta) && eta > 0.0 && eta < 1.0)
        return (
            valid = false,
            eta = eta,
            ares = NaN,
            Z = NaN,
            P = NaN,
            z3t = moments[4],
            d = d,
            dij = dij,
            sij = sij,
            uij = uij
        )
    end

    om = 1.0 - eta
    mbar = sum(x .* model.m)
    a, b = _coefficients(mbar)

    fhs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / moments[1]

    gij = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)

    for i in 1:n
        for j in 1:n
            q = dij[i, j] * z2

            gij[i, j] = 1.0 / om +
                        3.0 * q / om^2 +
                        2.0 * q^2 / om^3

            dg[i, j] = 1.0 / om^2 +
                       3.0 * dij[i, j] * z2 * (1.0 + eta) /
                       (eta * om^3) +
                       (q / om^2)^2 * (4.0 + 2.0 * eta) / eta

            d2g[i, j] = 2.0 / om^3 +
                        6.0 * dij[i, j] * z2 * (2.0 + eta) /
                        (eta * om^4) +
                        (2.0 * dij[i, j] * z2 / eta)^2 *
                        (1.0 + 4.0 * eta + eta^2) / om^5
        end
    end

    fhc = 0.0
    for i in 1:n
        fhc += x[i] * (1.0 - model.m[i]) * log(gij[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    eI1 = 0.0
    eI2 = 0.0
    e2I1 = 0.0
    e2I2 = 0.0

    for k in 0:6
        I1 += a[k + 1] * eta^k
        I2 += b[k + 1] * eta^k
        eI1 += a[k + 1] * (k + 1) * eta^k
        eI2 += b[k + 1] * (k + 1) * eta^k

        if k > 0
            e2I1 += a[k + 1] * (k + 1) * k * eta^(k - 1)
            e2I2 += b[k + 1] * (k + 1) * k * eta^(k - 1)
        end
    end

    order1, order2 = _orders(x, model, sij, uij, T)
    c1, c2, c3 = _c_terms(eta, mbar)

    fdsp = -2.0 * PI * rho_particle * I1 * order1 -
           PI * rho_particle * c1 * mbar * I2 * order2
    ares = fhs + fhc + fdsp

    zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 / z0 * (3.0 - eta) / om^3
    )

    zhsd = mbar * (
        1.0 / om^2 +
        3.0 * z1 * z2 / (z0 * eta) * (1.0 + eta) / om^3 +
        6.0 * z2^3 / (z0 * eta * om^4)
    )

    zhc = 0.0
    zhcd = 0.0

    for i in 1:n
        q = x[i] * (1.0 - model.m[i])
        zhc += q * eta / gij[i, i] * dg[i, i]
        zhcd += q * (
            -eta * (dg[i, i] / gij[i, i])^2 +
            dg[i, i] / gij[i, i] +
            eta * d2g[i, i] / gij[i, i]
        )
    end

    zdsp = -2.0 * PI * rho_particle * eI1 * order1 -
           PI * rho_particle * order2 * mbar *
           (c2 * I2 * eta + c1 * eI2)

    zdspd = zdsp / eta -
            2.0 * PI * rho_particle * e2I1 * order1 -
            PI * rho_particle * order2 * mbar *
            (c3 * I2 * eta + 2.0 * c2 * eI2 + c1 * e2I2)

    Z = 1.0 + zhs + zhc + zdsp
    P = Z * rho_particle * KB * T * 1.0e30

    dPdeta = (
        (zhsd + zhcd + zdspd) * rho_particle +
        Z * rho_particle / eta
    ) * KB * T * 1.0e30

    return (
        valid = isfinite(P) && isfinite(Z) && isfinite(ares),
        eta = eta,
        ares = ares,
        Z = Z,
        P = P,
        dPdeta = dPdeta,
        z3t = moments[4],
        d = d,
        dij = dij,
        sij = sij,
        uij = uij,
        gij = gij
    )
end

function _ares(T, rho_particle, x, model)
    return _calc(T, rho_particle, x, model).ares
end

function _lnphi(T, rho_particle, x, model, base)
    n = length(x)
    deriv = zeros(n)

    for k in 1:n
        h = max(1.0e-8, min(1.0e-5, 0.25 * x[k]))
        xp = copy(x)
        xm = copy(x)

        if x[k] > h
            xp[k] += h
            xm[k] -= h
            deriv[k] = (
                _ares(T, rho_particle, xp, model) -
                _ares(T, rho_particle, xm, model)
            ) / (2.0 * h)
        else
            xp[k] += h
            deriv[k] = (
                _ares(T, rho_particle, xp, model) -
                base.ares
            ) / h
        end
    end

    common = base.ares + base.Z - 1.0 - dot(x, deriv)
    return [common + deriv[i] - log(base.Z) for i in 1:n]
end

function _density_roots(T, P, x, model)
    probe = _calc(T, 1.0, x, model)
    z3t = probe.z3t

    grid = Float64[]
    append!(grid, 10.0 .^ collect(range(-13.0, -2.0; length = 220)))
    append!(grid, collect(range(0.01, ETA_MAX; length = 520)))

    roots = Float64[]
    prev_eta = grid[1]
    prev_f = _calc(T, prev_eta / z3t, x, model).P - P

    for eta in grid[2:end]
        f = _calc(T, eta / z3t, x, model).P - P

        if isfinite(prev_f) && isfinite(f) &&
           (f == 0.0 || signbit(prev_f) != signbit(f))

            lo = prev_eta
            hi = eta
            flo = prev_f

            if f != 0.0
                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    fm = _calc(T, mid / z3t, x, model).P - P

                    if !isfinite(fm)
                        break
                    elseif abs(fm) < max(1.0e-5, 1.0e-12 * P)
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(flo) != signbit(fm)
                        hi = mid
                    else
                        lo = mid
                        flo = fm
                    end
                end
            else
                lo = eta
                hi = eta
            end

            push!(roots, 0.5 * (lo + hi))
        end

        prev_eta = eta
        prev_f = f
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >= 1.0e-7
            push!(unique_roots, root)
        end
    end

    return unique_roots, z3t
end

function _density_solution(T, P, x, model, phase)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots, z3t = _density_roots(T, P, x, model)
    converged = !isempty(roots)

    if isempty(roots)
        eta = ph == "vapor" ? 1.0e-6 : 0.5

        for _ in 1:180
            c = _calc(T, eta / z3t, x, model)
            if !c.valid
                break
            end

            f = c.P - P
            if abs(f) / max(P, 1.0) < 1.0e-10
                converged = true
                break
            end

            h = min(1.0e-4, 0.02 * eta)
            lo_eta = max(1.0e-12, eta - h)
            hi_eta = min(ETA_MAX, eta + h)

            cp = _calc(T, hi_eta / z3t, x, model)
            cm = _calc(T, lo_eta / z3t, x, model)
            slope = (cp.P - cm.P) / (hi_eta - lo_eta)

            if !(isfinite(slope) && abs(slope) > 1.0e-12)
                break
            end

            eta = clamp(eta - f / slope, 1.0e-12, ETA_MAX)
        end

        roots = [eta]
    end

    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        best = first(roots)
        bestg = Inf

        for root in roots
            c = _calc(T, root / z3t, x, model)
            if c.valid && c.Z > 0.0
                g = c.ares + c.Z - 1.0 - log(c.Z)
                if isfinite(g) && g < bestg
                    best = root
                    bestg = g
                end
            end
        end

        best
    end

    rho_particle = eta / z3t
    c = _calc(T, rho_particle, x, model)

    converged = converged &&
                c.valid &&
                abs(c.P - P) / max(P, 1.0) < 2.0e-7

    return c, rho_particle, converged
end

function _state_internal(T, P, x, model, phase)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    base, rho_particle, conv = _density_solution(T, P, x, model, phase)

    if !(base.valid && base.Z > 0.0)
        n = length(x)
        return (
            rho_mol_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = fill(NaN, n),
            phi = fill(NaN, n),
            converged = false,
            eta = base.eta,
            phase = String(phase)
        )
    end

    lnphi = _lnphi(T, rho_particle, x, model, base)

    ht = max(1.0e-3, 2.0e-5 * T)
    da_dT = (
        _ares(T + ht, rho_particle, x, model) -
        _ares(T - ht, rho_particle, x, model)
    ) / (2.0 * ht)

    hres = R * T * (-T * da_dT + base.Z - 1.0)
    sres = R * (-T * da_dT - base.ares + log(base.Z))

    rho = rho_particle * 1.0e30 / NA
    mass_density = rho * sum(x .* model.mw) / 1000.0

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = mass_density,
        Z = base.Z,
        Ares_J_mol = R * T * base.ares,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        converged = conv,
        eta = base.eta,
        phase = String(phase)
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && isfinite(P) ||
        throw(ArgumentError("temperature and pressure must be finite"))

    xx, model = _prepare(
        x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    return _state_internal(T, P, xx, model, phase)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && isfinite(rho) ||
        throw(ArgumentError("temperature and density must be finite"))
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    mvec = _vec(m, "m")
    mw = ones(length(mvec))

    xx, model = _prepare(x, mvec, sigma_A, epsilon_K, mw, kij)
    rho_particle = rho * NA * 1.0e-30
    c = _calc(T, rho_particle, xx, model)

    c.valid && c.eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the physical packing limit"))

    return (
        P_Pa = c.P,
        Z = c.Z,
        Ares_J_mol = R * T * c.ares,
        converged = c.valid && isfinite(c.P)
    )
end

function _bubble_at(T, P, x, model, yseed)
    liquid, rhol, cl =
        _state_internal(T, P, x, model, "liquid")

    y = copy(yseed)
    converged_y = false

    for _ in 1:120
        vapor, _, cv =
            _state_internal(T, P, y, model, "vapor")

        if !(cv && all(isfinite, vapor.lnphi))
            return NaN, y, liquid, vapor, false, rhol, NaN
        end

        logK = clamp.(
            liquid.lnphi .- vapor.lnphi,
            -60.0,
            60.0
        )

        yn = x .* exp.(logK)
        yn ./= sum(yn)

        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            converged_y = true
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
        y .= max.(y, 1.0e-14)
        y ./= sum(y)
    end

    vapor, rhov, cv =
        _state_internal(T, P, y, model, "vapor")

    if !(cl && cv)
        return NaN, y, liquid, vapor, false, rhol, rhov
    end

    logK = clamp.(
        liquid.lnphi .- vapor.lnphi,
        -60.0,
        60.0
    )

    residual = log(sum(x .* exp.(logK)))

    return (
        residual,
        y,
        liquid,
        vapor,
        converged_y && isfinite(residual),
        rhol,
        rhov
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))

    x, model = _prepare(
        x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    pressures = 10.0 .^ collect(range(0.0, 10.0; length = 120))

    previous_f = NaN
    previous_p = NaN
    previous_y = copy(x)

    lo = NaN
    hi = NaN
    flo = NaN

    for pressure in pressures
        f, y, _, _, ok, _, _ =
            _bubble_at(T, pressure, x, model, previous_y)

        if ok && isfinite(f)
            if isfinite(previous_f) &&
               signbit(previous_f) != signbit(f)
                lo = previous_p
                hi = pressure
                flo = previous_f
                break
            end

            previous_f = f
            previous_p = pressure
            previous_y = y
        end
    end

    if !isfinite(lo)
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    y = copy(previous_y)

    for _ in 1:100
        mid = sqrt(lo * hi)
        fm, ym, _, _, ok, _, _ =
            _bubble_at(T, mid, x, model, y)

        if !(ok && isfinite(fm))
            break
        end

        y = ym

        if abs(fm) < 1.0e-9
            lo = mid
            hi = mid
            break
        elseif signbit(flo) != signbit(fm)
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end

    pressure = sqrt(lo * hi)
    f, y, _, _, ok, rhol, rhov =
        _bubble_at(T, pressure, x, model, y)

    return (
        P_Pa = pressure,
        y_vapor = y,
        rho_liquid_mol_m3 = rhol,
        rho_vapor_mol_m3 = rhov,
        converged = ok && isfinite(f) && abs(f) < 2.0e-6
    )
end

end