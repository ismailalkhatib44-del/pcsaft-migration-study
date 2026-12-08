module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI6 = pi / 6.0
const A3 = 1.0e-30

const ACOEF = [
    0.91056314451539  -0.30840169182720  -0.09061483509767
    0.63612814494991   0.18605311591713   0.45278428063920
    2.68613478913903  -2.50300472586548   0.59627007280101
  -26.5473624914884    21.4197936296668  -1.72418291311787
   97.7592087835073  -65.2558853303492   -4.13021125311661
 -159.591540865600     83.3186804808856  13.7766318697211
   91.2977740839123  -33.7469229307323  -8.67284703679646
]

const BCOEF = [
    0.72409469413165  -0.57554980753450   0.09768831158356
    2.23827918609380   0.69950955214436  -0.25575749816100
   -4.00258494846342   3.89256733995307  -9.15585615397210
  -21.003576814650   -17.2154716477721   20.64207597439724
   26.8556413636615  192.6722644652495  -38.80443005206285
  206.5513384066188 -161.8264616487648   93.6267740770146
 -355.6023561220795 -165.2076934555607  -29.66690558514725
]

struct Data
    n::Int
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sij::Matrix{Float64}
    uij::Matrix{Float64}
    dab::Matrix{Float64}
    mbar::Float64
    z0t::Float64
    z1t::Float64
    z2t::Float64
    z3t::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    order1::Float64
    order2::Float64
end

function _vector(name, value)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    y = Float64.(collect(value))
    isempty(y) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, y) ||
        throw(ArgumentError("$name must contain finite values"))
    return y
end

function _matrix_kij(value, n)
    value isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(value) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))

    k = Float64.(value)
    all(isfinite, k) ||
        throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(k[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(k[i, j] - k[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return k
end

function _data(Tvalue, xvalue, mvalue, sigmavalue, epsvalue, kijvalue)
    Tvalue isa Real ||
        throw(ArgumentError("temperature must be real"))
    T = Float64(Tvalue)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    x = _vector("x", xvalue)
    m = _vector("m", mvalue)
    sigma = _vector("sigma_A", sigmavalue)
    epsilon = _vector("epsilon_K", epsvalue)
    n = length(x)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n ||
        throw(ArgumentError("m has the wrong length"))
    length(sigma) == n ||
        throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n ||
        throw(ArgumentError("epsilon_K has the wrong length"))

    all(v -> v >= 0.0, x) ||
        throw(ArgumentError("composition must be nonnegative"))
    sx = sum(x)
    sx > 0.0 ||
        throw(ArgumentError("composition sum must be positive"))
    x ./= sx

    all(v -> v > 0.0, m) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sigma) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, epsilon) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))

    kij = _matrix_kij(kijvalue, n)

    d = sigma .* (1.0 .- 0.12 .* exp.((-3.0 .* epsilon) ./ T))
    all(v -> v > 0.0, d) ||
        throw(ArgumentError("effective segment diameter must be positive"))

    sij = zeros(n, n)
    uij = zeros(n, n)
    dab = zeros(n, n)

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (sigma[i] + sigma[j])
            uij[i, j] = (1.0 - kij[i, j]) *
                sqrt(epsilon[i] * epsilon[j])
            dab[i, j] = d[i] * d[j] / (d[i] + d[j])
        end
    end

    mbar = sum(x .* m)
    z0t = PI6 * sum(x .* m)
    z1t = PI6 * sum(x .* m .* d)
    z2t = PI6 * sum(x .* m .* d .^ 2)
    z3t = PI6 * sum(x .* m .* d .^ 3)

    a = zeros(7)
    b = zeros(7)
    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar

    for i in 1:7
        a[i] = ACOEF[i, 1] +
            q1 * ACOEF[i, 2] +
            q1 * q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] +
            q1 * BCOEF[i, 2] +
            q1 * q2 * BCOEF[i, 3]
    end

    order1 = 0.0
    order2 = 0.0

    for i in 1:n
        for j in 1:n
            v = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
            order1 += v * uij[i, j] / T
            order2 += v * (uij[i, j] / T)^2
        end
    end

    return Data(
        n, T, x, m, sigma, epsilon, kij, d, sij, uij, dab,
        mbar, z0t, z1t, z2t, z3t, a, b, order1, order2
    )
end

function _polynomial(c, eta)
    value = 0.0
    first = 0.0
    second = 0.0

    for i in 1:7
        j = i - 1
        value += c[i] * eta^j
        first += c[i] * (j + 1) * eta^j
        if j > 0
            second += c[i] * j * (j + 1) * eta^(j - 1)
        end
    end

    return value, first, second
end

function _cvalues(mbar, eta)
    s = 1.0 - eta

    f = (8.0 * eta - 2.0 * eta^2) / s^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (s * (2.0 - eta))^2

    c1 = 1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (s * (2.0 - eta))^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / s^6 +
        (1.0 - mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) /
        (s * (2.0 - eta))^4
    )

    return c1, c2, c3
end

function _eos(d::Data, eta)
    0.0 < eta < 0.7405 ||
        throw(DomainError(eta, "packing fraction outside physical range"))

    rhoA = eta / d.z3t
    z0 = d.z0t * rhoA
    z1 = d.z1t * rhoA
    z2 = d.z2t * rhoA
    s = 1.0 - eta

    gij = zeros(d.n, d.n)
    dg = zeros(d.n, d.n)
    dg2 = zeros(d.n, d.n)

    for i in 1:d.n
        for j in 1:d.n
            q = d.dab[i, j]

            gij[i, j] = 1.0 / s +
                3.0 * q * z2 / s^2 +
                2.0 * (q * z2)^2 / s^3

            dg[i, j] = 1.0 / s^2 +
                3.0 * q * z2 * (1.0 + eta) / (eta * s^3) +
                (q * z2 / s^2)^2 * (4.0 + 2.0 * eta) / eta

            dg2[i, j] = 2.0 / s^3 +
                6.0 * q * z2 * (2.0 + eta) / (eta * s^4) +
                (2.0 * q * z2 / eta)^2 *
                (1.0 + 4.0 * eta + eta^2) / s^5
        end
    end

    zhs = d.mbar * (
        eta / s +
        3.0 * z1 * z2 / (z0 * s^2) +
        z2^3 * (3.0 - eta) / (z0 * s^3)
    )

    zhsd = d.mbar * (
        1.0 / s^2 +
        3.0 * z1 * z2 * (1.0 + eta) /
        (z0 * eta * s^3) +
        6.0 * z2^3 / (z0 * eta * s^4)
    )

    zhc = 0.0
    zhcd = 0.0

    for i in 1:d.n
        factor = d.x[i] * (1.0 - d.m[i])
        g = gij[i, i]
        gd = dg[i, i]

        zhc += factor * eta * gd / g
        zhcd += factor * (
            -eta * (gd / g)^2 +
            gd / g +
            eta * dg2[i, i] / g
        )
    end

    I1, dI1, d2I1 = _polynomial(d.a, eta)
    I2, dI2, d2I2 = _polynomial(d.b, eta)
    c1, c2, c3 = _cvalues(d.mbar, eta)

    zdsp = -2.0 * pi * rhoA * d.order1 * dI1 -
        pi * rhoA * d.order2 * d.mbar *
        (c2 * I2 * eta + c1 * dI2)

    zdspd = zdsp / eta -
        2.0 * pi * rhoA * d.order1 * d2I1 -
        pi * rhoA * d.order2 * d.mbar *
        (c3 * I2 * eta + 2.0 * c2 * dI2 + c1 * d2I2)

    Z = 1.0 + zhs + zhc + zdsp
    dZ = zhsd + zhcd + zdspd

    P = Z * rhoA * KB * d.T / A3
    dP = (dZ * rhoA + Z * rhoA / eta) * KB * d.T / A3

    fhs = d.mbar / z0 * (
        3.0 * z1 * z2 / s +
        z2^3 / (eta * s^2) +
        (z2^3 / eta^2 - z0) * log(s)
    )

    fhc = 0.0
    for i in 1:d.n
        fhc += d.x[i] * (1.0 - d.m[i]) * log(gij[i, i])
    end

    fdsp = -2.0 * pi * rhoA * I1 * d.order1 -
        pi * rhoA * c1 * d.mbar * I2 * d.order2

    return (
        rhoA = rhoA,
        gij = gij,
        I1 = I1,
        I2 = I2,
        c1 = c1,
        Z = Z,
        dP = dP,
        P = P,
        fres = fhs + fhc + fdsp
    )
end

function _roots(d::Data, pressure)
    grid = Float64[]

    for i in 0:800
        f = i / 800.0
        push!(
            grid,
            exp(log(1.0e-12) +
                f * (log(0.7404) - log(1.0e-12)))
        )
    end

    values = Float64[]
    for eta in grid
        push!(values, _eos(d, eta).P - pressure)
    end

    roots = Float64[]

    for i in 1:(length(grid) - 1)
        lo = grid[i]
        hi = grid[i + 1]
        flo = values[i]
        fhi = values[i + 1]

        if abs(flo) <= max(1.0e-4, 1.0e-11 * pressure)
            push!(roots, lo)
        elseif isfinite(flo) && isfinite(fhi) && flo * fhi < 0.0
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = _eos(d, mid).P - pressure

                if abs(fm) <= max(1.0e-4, 1.0e-12 * pressure)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                    fhi = fm
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, 0.5 * (lo + hi))
        end
    end

    if abs(values[end]) <= max(1.0e-4, 1.0e-11 * pressure)
        push!(roots, grid[end])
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

function _root(d::Data, pressure, phase)
    roots = _roots(d, pressure)
    isempty(roots) && return nothing

    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    best_value = Inf

    for eta in roots
        e = _eos(d, eta)
        if e.Z > 0.0
            value = e.fres + e.Z - 1.0 - log(e.Z)
            if value < best_value
                best_value = value
                best = eta
            end
        end
    end

    return best
end

function _at_density(T, rho, x, m, sigma, epsilon, kij)
    d = _data(T, x, m, sigma, epsilon, kij)

    # rho is mol/m³; NA*A3 converts it to molecules/Å³.
    eta = rho * NA * A3 * d.z3t

    return d, _eos(d, eta)
end

function _lnphi(d::Data, e)
    base = e.fres + e.Z - 1.0 - log(e.Z)

    if d.n == 1
        return [base]
    end

    x1 = d.x[1]
    x2 = d.x[2]
    rho = e.rhoA / (NA * A3)

    h = min(1.0e-5, 0.25 * x1, 0.25 * x2)

    if h > 0.0
        xp = [x1 + h, x2 - h]
        xm = [x1 - h, x2 + h]

        _, ep = _at_density(
            d.T, rho, xp, d.m, d.sigma, d.epsilon, d.kij
        )
        _, em = _at_density(
            d.T, rho, xm, d.m, d.sigma, d.epsilon, d.kij
        )

        derivative = (ep.fres - em.fres) / (2.0 * h)

        return [
            e.fres + e.Z - 1.0 + x2 * derivative - log(e.Z),
            e.fres + e.Z - 1.0 - x1 * derivative - log(e.Z)
        ]
    elseif x1 <= 0.0 && x2 > 0.0
        h = min(1.0e-5, 0.25 * x2)
        xp = [h, 1.0 - h]

        _, ep = _at_density(
            d.T, rho, xp, d.m, d.sigma, d.epsilon, d.kij
        )
        derivative = (ep.fres - e.fres) / h

        return [base + derivative, base]
    elseif x2 <= 0.0 && x1 > 0.0
        h = min(1.0e-5, 0.25 * x1)
        xm = [1.0 - h, h]

        _, em = _at_density(
            d.T, rho, xm, d.m, d.sigma, d.epsilon, d.kij
        )
        derivative = (e.fres - em.fres) / h

        return [base, base - derivative]
    else
        return [base, base]
    end
end

function _caloric(d::Data, e)
    rho = e.rhoA / (NA * A3)
    h = max(1.0e-4, 1.0e-5 * d.T)

    if d.T > h
        _, ep = _at_density(
            d.T + h, rho, d.x, d.m, d.sigma, d.epsilon, d.kij
        )
        _, em = _at_density(
            d.T - h, rho, d.x, d.m, d.sigma, d.epsilon, d.kij
        )
        dfdt = (ep.fres - em.fres) / (2.0 * h)
    else
        _, ep = _at_density(
            d.T + h, rho, d.x, d.m, d.sigma, d.epsilon, d.kij
        )
        dfdt = (ep.fres - e.fres) / h
    end

    # The supplied reference reports residual entropy at fixed volume.
    sres = R * (-d.T * dfdt - e.fres)
    hres = R * d.T * (-d.T * dfdt + e.Z - 1.0)

    return hres, sres, hres - d.T * sres
end

function _failure(n, phase, status)
    q = fill(NaN, n)

    return (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Gres_J_mol = NaN,
        phi = q,
        lnphi = copy(q),
        converged = false,
        status = status,
        phase = phase
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    P_Pa isa Real ||
        throw(ArgumentError("pressure must be real"))
    pressure = Float64(P_Pa)
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    d = _data(T_K, x, m, sigma_A, epsilon_K, kij)

    M = _vector("molar_mass_g_mol", molar_mass_g_mol)
    length(M) == d.n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(v -> v > 0.0, M) ||
        throw(ArgumentError("molar masses must be positive"))

    eta = _root(d, pressure, ph)
    eta === nothing &&
        return _failure(d.n, ph, :density_nonconvergence)

    e = _eos(d, eta)
    e.Z > 0.0 && isfinite(e.Z) ||
        return _failure(d.n, ph, :nonpositive_compressibility)

    lnphi = _lnphi(d, e)
    hres, sres, gres = _caloric(d, e)

    rho = e.rhoA / (NA * A3)
    massrho = rho * dot(d.x, M) / 1000.0
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    good = all(
        isfinite,
        (rho, massrho, e.Z, e.fres, hres, sres, gres)
    ) && all(isfinite, lnphi)

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = massrho,
        Z = e.Z,
        Ares_J_mol = R * d.T * e.fres,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        Gres_J_mol = gres,
        phi = phi,
        lnphi = lnphi,
        converged = good,
        status = good ? :ok : :property_nonconvergence,
        phase = ph
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    d = _data(T_K, x, m, sigma_A, epsilon_K, kij)
    eta = rho * NA * A3 * d.z3t

    if !(0.0 < eta < 0.7405)
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            rho_mol_m3 = rho,
            converged = false,
            status = :invalid_packing_fraction
        )
    end

    e = _eos(d, eta)
    good = isfinite(e.P) && isfinite(e.Z) && isfinite(e.fres)

    return (
        P_Pa = e.P,
        Z = e.Z,
        Ares_J_mol = R * d.T * e.fres,
        rho_mol_m3 = rho,
        converged = good,
        status = good ? :ok : :property_nonconvergence
    )
end

function _logistic(q)
    z = clamp(Float64(q), -40.0, 40.0)

    return z >= 0.0 ?
        1.0 / (1.0 + exp(-z)) :
        exp(z) / (1.0 + exp(z))
end

function _bubble_eval(dliq, xliq, pressure, q)
    elroot = _root(dliq, pressure, "liquid")
    elroot === nothing && return nothing

    el = _eos(dliq, elroot)

    y1 = _logistic(q)
    y = [y1, 1.0 - y1]

    dv = _data(
        dliq.T, y, dliq.m, dliq.sigma,
        dliq.epsilon, dliq.kij
    )

    evroot = _root(dv, pressure, "vapor")
    evroot === nothing && return nothing

    ev = _eos(dv, evroot)

    el.Z > 0.0 && ev.Z > 0.0 ||
        return nothing

    ll = _lnphi(dliq, el)
    lv = _lnphi(dv, ev)

    residual = [
        log(xliq[i]) + ll[i] - log(y[i]) - lv[i]
        for i in 1:2
    ]

    return (
        r = residual,
        y = y,
        rho_l = el.rhoA / (NA * A3),
        rho_v = ev.rhoA / (NA * A3)
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    dliq = _data(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    dliq.n == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    M = _vector("molar_mass_g_mol", molar_mass_g_mol)
    length(M) == 2 ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(v -> v > 0.0, M) ||
        throw(ArgumentError("molar masses must be positive"))

    xliq = dliq.x
    all(v -> v > 0.0, xliq) ||
        throw(ArgumentError("bubble composition must contain both components"))

    q = log(xliq[1] / xliq[2])
    lo = log(1.0)
    hi = log(1.0e8)

    best = nothing
    bestnorm = Inf

    for i in 0:80
        lp = lo + (hi - lo) * i / 80.0
        trial = _bubble_eval(dliq, xliq, exp(lp), q)

        if trial !== nothing
            nr = hypot(trial.r[1], trial.r[2])
            if nr < bestnorm
                best = (lp = lp, q = q, value = trial)
                bestnorm = nr
            end
        end
    end

    best === nothing &&
        return (
            P_Pa = NaN,
            y_vapor = [NaN, NaN],
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false,
            status = :bubble_nonconvergence
        )

    lp = best.lp
    q = best.q
    current = best.value

    for _ in 1:80
        norm0 = hypot(current.r[1], current.r[2])
        norm0 < 1.0e-8 && break

        h = 1.0e-4
        ep = _bubble_eval(dliq, xliq, exp(lp + h), q)
        em = _bubble_eval(dliq, xliq, exp(lp - h), q)
        qp = _bubble_eval(dliq, xliq, exp(lp), q + h)
        qm = _bubble_eval(dliq, xliq, exp(lp), q - h)

        (
            ep === nothing ||
            em === nothing ||
            qp === nothing ||
            qm === nothing
        ) && break

        j11 = (ep.r[1] - em.r[1]) / (2.0 * h)
        j21 = (ep.r[2] - em.r[2]) / (2.0 * h)
        j12 = (qp.r[1] - qm.r[1]) / (2.0 * h)
        j22 = (qp.r[2] - qm.r[2]) / (2.0 * h)

        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || break

        dl = (-current.r[1] * j22 + j12 * current.r[2]) / det
        dq = (j21 * current.r[1] - j11 * current.r[2]) / det

        scale = max(1.0, abs(dl) / 2.0, abs(dq) / 2.0)
        dl /= scale
        dq /= scale

        accepted = false
        alpha = 1.0

        while alpha >= 1.0 / 128.0
            trial = _bubble_eval(
                dliq, xliq, exp(lp + alpha * dl), q + alpha * dq
            )

            if trial !== nothing &&
                hypot(trial.r[1], trial.r[2]) < norm0
                lp += alpha * dl
                q += alpha * dq
                current = trial
                accepted = true
                break
            end

            alpha /= 2.0
        end

        accepted || break
    end

    final = _bubble_eval(dliq, xliq, exp(lp), q)

    final === nothing &&
        return (
            P_Pa = NaN,
            y_vapor = [NaN, NaN],
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false,
            status = :bubble_nonconvergence
        )

    ok = hypot(final.r[1], final.r[2]) < 1.0e-7

    return (
        P_Pa = exp(lp),
        y_vapor = final.y,
        rho_liquid_mol_m3 = final.rho_l,
        rho_vapor_mol_m3 = final.rho_v,
        converged = ok,
        status = ok ? :ok : :bubble_nonconvergence
    )
end

end