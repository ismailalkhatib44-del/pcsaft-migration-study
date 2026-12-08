module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const MOL_TO_A3 = N_A * 1.0e-30
const ETA_LIMIT = 0.7405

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
    20.642075974, -38.804430052, 93.626774077,
    -29.666905585
]

function _vector(values, name)
    result = Float64.(collect(values))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _prepare(x, m, sigma_A, epsilon_K, kij; masses=nothing)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(DimensionMismatch("m and x lengths differ"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x lengths differ"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x lengths differ"))

    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all energy parameters must be positive"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    rawK = Array(kij)
    ndims(rawK) == 2 || throw(DimensionMismatch("kij must be a matrix"))
    size(rawK) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))

    K = Float64.(rawK)
    all(isfinite, K) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(K[i, i]) for i in 1:n) <= 1.0e-10 ||
        throw(ArgumentError("the diagonal of kij must be zero"))

    if masses === nothing
        return xv, mv, sv, ev, K
    end

    massv = _vector(masses, "molar_mass_g_mol")
    length(massv) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x lengths differ"))
    all(v -> v > 0.0, massv) ||
        throw(ArgumentError("molar masses must be positive"))

    return xv, mv, sv, ev, massv, K
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    return A0 .+ f1 .* A1 .+ f2 .* A2,
           B0 .+ f1 .* B1 .+ f2 .* B2
end

@inline function _poly_and_derivative(c, eta)
    value = 0.0
    derivative_eta_times = 0.0
    power = 1.0

    @inbounds for j in 0:6
        value += c[j + 1] * power
        derivative_eta_times += (j + 1) * c[j + 1] * power
        power *= eta
    end

    return value, derivative_eta_times
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho_mol > 0.0 || throw(ArgumentError("molar density must be positive"))

    ncomp = length(x)
    rho = rho_mol * MOL_TO_A3
    d = _diameters(T, sigma, epsilon)
    zeta = zeros(Float64, 4)

    @inbounds for q in 0:3
        total = 0.0
        for i in 1:ncomp
            total += x[i] * m[i] * d[i]^q
        end
        zeta[q + 1] = (pi / 6.0) * rho * total
    end

    z0, z1, z2, z3 = zeta
    eta = z3
    (0.0 < eta < ETA_LIMIT) ||
        throw(DomainError(
            eta,
            "packing fraction must lie between zero and $ETA_LIMIT"
        ))

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    gii = zeros(Float64, ncomp)
    rho_dgii = zeros(Float64, ncomp)

    @inbounds for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] =
            1.0 / om +
            q * 3.0 * z2 / om^2 +
            q^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] =
            z3 / om^2 +
            q * (
                3.0 * z2 / om^2 +
                6.0 * z2 * z3 / om^3
            ) +
            q^2 * (
                4.0 * z2^2 / om^3 +
                6.0 * z2^2 * z3 / om^4
            )
    end

    ahc = mbar * ahs
    @inbounds for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    ca, cb = _coefficients(mbar)
    I1, detaI1 = _poly_and_derivative(ca, eta)
    I2, detaI2 = _poly_and_derivative(cb, eta)

    cden =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (
            20.0 * eta -
            27.0 * eta^2 +
            12.0 * eta^3 -
            2.0 * eta^4
        ) / ((1.0 - eta) * (2.0 - eta))^2

    C1 = inv(cden)

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / ((1.0 - eta) * (2.0 - eta))^3
    )

    mix1 = 0.0
    mix2 = 0.0

    @inbounds for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        mix1 += weight * reduced_epsilon
        mix2 += weight * reduced_epsilon^2
    end

    adisp =
        -2.0 * pi * rho * I1 * mix1 -
        pi * rho * mbar * C1 * I2 * mix2

    ares = ahc + adisp

    Zhs =
        z3 / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        (3.0 - z3) * z2^3 / (z0 * om^3)

    Zhc = mbar * Zhs
    @inbounds for i in 1:ncomp
        Zhc -=
            x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    Zdisp =
        -2.0 * pi * rho * detaI1 * mix1 -
        pi * rho * mbar *
        (C1 * detaI2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp
    P = rho_mol * R * T * Z

    return (
        ares=ares,
        ahc=ahc,
        adisp=adisp,
        Z=Z,
        Zhc=Zhc,
        Zdisp=Zdisp,
        P=P,
        eta=eta
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    segment_volume = sum(x .* m .* d.^3)
    return 6.0 * eta / (pi * MOL_TO_A3 * segment_volume)
end

function _pressure_error_eta(
    T,
    eta,
    targetP,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    return _core(T, rho, x, m, sigma, epsilon, kij).P - targetP
end

function _bisect_density(
    T,
    targetP,
    x,
    m,
    sigma,
    epsilon,
    kij,
    ea,
    eb,
    fa,
    fb
)
    ((fa <= 0.0 && fb >= 0.0) ||
     (fa >= 0.0 && fb <= 0.0)) || return NaN, false

    a, b = ea, eb
    left = fa

    for _ in 1:120
        c = 0.5 * (a + b)
        fc = _pressure_error_eta(
            T, c, targetP, x, m, sigma, epsilon, kij
        )

        if abs(fc) <= max(1.0e-5, 1.0e-11 * targetP) ||
           abs(b - a) <= 1.0e-13 * max(c, 1.0e-8)
            return _rho_from_eta(
                T, c, x, m, sigma, epsilon
            ), true
        end

        if (left <= 0.0 && fc >= 0.0) ||
           (left >= 0.0 && fc <= 0.0)
            b = c
        else
            a, left = c, fc
        end
    end

    eta = 0.5 * (a + b)
    return _rho_from_eta(T, eta, x, m, sigma, epsilon), true
end

function _density_for_phase(
    T,
    targetP,
    x,
    m,
    sigma,
    epsilon,
    kij,
    phase
)
    targetP > 0.0 || throw(ArgumentError("pressure must be positive"))

    if phase == :vapor
        eprev = 1.0e-14
        fprev = _pressure_error_eta(
            T, eprev, targetP, x, m, sigma, epsilon, kij
        )

        while eprev < 0.7404
            enext = min(
                0.7404,
                max(1.35 * eprev, eprev + 1.0e-12)
            )
            fnext = _pressure_error_eta(
                T, enext, targetP, x, m, sigma, epsilon, kij
            )

            if (fprev <= 0.0 && fnext >= 0.0) ||
               (fprev >= 0.0 && fnext <= 0.0)
                return _bisect_density(
                    T, targetP, x, m, sigma, epsilon, kij,
                    eprev, enext, fprev, fnext
                )
            end

            enext == 0.7404 && break
            eprev, fprev = enext, fnext
        end

        return NaN, false
    elseif phase == :liquid
        ehigh = 0.7404
        fhigh = _pressure_error_eta(
            T, ehigh, targetP, x, m, sigma, epsilon, kij
        )
        fhigh >= 0.0 || return NaN, false

        while ehigh > 1.0e-14
            elow = max(1.0e-14, 0.97 * ehigh)
            flow = _pressure_error_eta(
                T, elow, targetP, x, m, sigma, epsilon, kij
            )

            if flow <= 0.0 && fhigh >= 0.0
                return _bisect_density(
                    T, targetP, x, m, sigma, epsilon, kij,
                    elow, ehigh, flow, fhigh
                )
            end

            elow == 1.0e-14 && break
            ehigh, fhigh = elow, flow
        end

        return NaN, false
    else
        throw(ArgumentError("unknown phase selector"))
    end
end

function _stable_density(T, P, x, m, sigma, epsilon, kij)
    rhov, okv = _density_for_phase(
        T, P, x, m, sigma, epsilon, kij, :vapor
    )
    rhol, okl = _density_for_phase(
        T, P, x, m, sigma, epsilon, kij, :liquid
    )

    !okv && !okl && return NaN, false
    !okv && return rhol, okl
    !okl && return rhov, okv

    abs(rhol - rhov) <=
        1.0e-8 * max(rhol, rhov) && return rhov, true

    cv = _core(T, rhov, x, m, sigma, epsilon, kij)
    cl = _core(T, rhol, x, m, sigma, epsilon, kij)

    gv = cv.ares + cv.Z - 1.0 - log(cv.Z)
    gl = cl.ares + cl.Z - 1.0 - log(cl.Z)

    return gl < gv ? (rhol, true) : (rhov, true)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _core(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0.0 || return fill(NaN, length(x))

    ncomp = length(x)
    result = zeros(Float64, ncomp)

    @inbounds for k in 1:ncomp
        if x[k] > 1.0e-10
            h = min(1.0e-6, 0.2 * x[k])

            np = copy(x)
            np[k] += h
            ntp = 1.0 + h
            xp = np ./ ntp
            ap = _core(
                T, rho * ntp, xp, m, sigma, epsilon, kij
            ).ares

            nm = copy(x)
            nm[k] -= h
            ntm = 1.0 - h
            xm = nm ./ ntm
            am = _core(
                T, rho * ntm, xm, m, sigma, epsilon, kij
            ).ares

            mu_res = (ntp * ap - ntm * am) / (2.0 * h)
            result[k] = mu_res - log(base.Z)
        else
            h = 1.0e-7
            np = copy(x)
            np[k] += h
            ntp = 1.0 + h
            xp = np ./ ntp
            ap = _core(
                T, rho * ntp, xp, m, sigma, epsilon, kij
            ).ares

            mu_res = (ntp * ap - base.ares) / h
            result[k] = mu_res - log(base.Z)
        end
    end

    return result
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    xv, mv, sv, ev, K =
        _prepare(x, m, sigma_A, epsilon_K, kij)

    c = _core(T, rho, xv, mv, sv, ev, K)

    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=isfinite(c.P) && isfinite(c.Z) && isfinite(c.ares)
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
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    xv, mv, sv, ev, massv, K =
        _prepare(
            x, m, sigma_A, epsilon_K, kij;
            masses=molar_mass_g_mol
        )

    phase_name = lowercase(String(phase))

    rho, ok = if phase_name == "stable"
        _stable_density(T, P, xv, mv, sv, ev, K)
    elseif phase_name == "vapor"
        _density_for_phase(T, P, xv, mv, sv, ev, K, :vapor)
    elseif phase_name == "liquid"
        _density_for_phase(T, P, xv, mv, sv, ev, K, :liquid)
    else
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    end

    ok || return _failed_state(length(xv))

    c = _core(T, rho, xv, mv, sv, ev, K)
    c.Z > 0.0 || return _failed_state(length(xv))

    dT = max(1.0e-4, 1.0e-5 * T)
    cp = _core(T + dT, rho, xv, mv, sv, ev, K)
    cm = _core(T - dT, rho, xv, mv, sv, ev, K)
    da_dT = (cp.ares - cm.ares) / (2.0 * dT)

    Ares = R * T * c.ares
    Hres = R * T * (-T * da_dT + c.Z - 1.0)
    Sres = R * (-T * da_dT - c.ares)

    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K)
    phi = exp.(lnphi)
    rho_mass = rho * sum(xv .* massv) / 1000.0

    pressure_ok =
        abs(c.P - P) <= max(1.0e-3, 1.0e-8 * P)

    finite_ok =
        all(isfinite, lnphi) &&
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho_mass,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok && pressure_ok && finite_ok
    )
end

function _logsumexp_weighted(x, logK)
    values = similar(logK)

    @inbounds for i in eachindex(x)
        values[i] =
            x[i] > 0.0 ? log(x[i]) + logK[i] : -Inf
    end

    vmax = maximum(values)
    isfinite(vmax) || return NaN

    total = 0.0
    @inbounds for value in values
        total += exp(value - vmax)
    end

    return vmax + log(total)
end

function _invalid_vapor_trial(y)
    return (
        ok=false,
        g=NaN,
        F=NaN,
        y=copy(y),
        rhov=NaN,
        lnphiv=fill(NaN, 2)
    )
end

function _binary_vapor_trial(
    T,
    P,
    y1,
    x,
    lnphil,
    m,
    sigma,
    epsilon,
    kij
)
    if !(isfinite(y1) && 0.0 < y1 < 1.0)
        return _invalid_vapor_trial([NaN, NaN])
    end

    y = [y1, 1.0 - y1]
    rhov, okv = _density_for_phase(
        T, P, y, m, sigma, epsilon, kij, :vapor
    )
    okv || return _invalid_vapor_trial(y)

    lnphiv = _lnphi(T, rhov, y, m, sigma, epsilon, kij)
    all(isfinite, lnphiv) || return _invalid_vapor_trial(y)

    lambda1 =
        log(x[1]) + lnphil[1] -
        log(y[1]) - lnphiv[1]
    lambda2 =
        log(x[2]) + lnphil[2] -
        log(y[2]) - lnphiv[2]

    return (
        ok=isfinite(lambda1) && isfinite(lambda2),
        g=lambda1 - lambda2,
        F=0.5 * (lambda1 + lambda2),
        y=y,
        rhov=rhov,
        lnphiv=lnphiv
    )
end

function _solve_vapor_composition(
    T,
    P,
    x,
    lnphil,
    rhol,
    m,
    sigma,
    epsilon,
    kij
)
    y = max.(copy(x), 1.0e-14)
    y ./= sum(y)

    for _ in 1:240
        trial = _binary_vapor_trial(
            T, P, y[1], x, lnphil, m, sigma, epsilon, kij
        )
        trial.ok || break

        logK = lnphil .- trial.lnphiv
        logS = _logsumexp_weighted(x, logK)
        isfinite(logS) || break

        mapped = x .* exp.(logK .- logS)
        mapped ./= sum(mapped)
        delta = maximum(abs.(mapped .- y))

        if delta < 1.0e-10
            final = _binary_vapor_trial(
                T, P, mapped[1], x, lnphil,
                m, sigma, epsilon, kij
            )
            if final.ok &&
               rhol > 1.0001 * final.rhov
                return (
                    ok=true,
                    F=final.F,
                    y=final.y,
                    rhov=final.rhov
                )
            end
            break
        end

        y .= 0.5 .* y .+ 0.5 .* mapped
        y[1] = clamp(y[1], 1.0e-13, 1.0 - 1.0e-13)
        y[2] = 1.0 - y[1]
    end

    previous = nothing
    bracket = nothing

    for u in range(-20.0, 20.0; length=121)
        y1 = 1.0 / (1.0 + exp(-u))
        trial = _binary_vapor_trial(
            T, P, y1, x, lnphil, m, sigma, epsilon, kij
        )

        if !trial.ok
            previous = nothing
            continue
        end

        if trial.g == 0.0 &&
           rhol > 1.0001 * trial.rhov
            return (
                ok=true,
                F=trial.F,
                y=trial.y,
                rhov=trial.rhov
            )
        end

        if previous !== nothing
            y0, t0 = previous
            if (t0.g <= 0.0 && trial.g >= 0.0) ||
               (t0.g >= 0.0 && trial.g <= 0.0)
                bracket = (y0, y1, t0, trial)
                break
            end
        end

        previous = (y1, trial)
    end

    bracket === nothing && return (
        ok=false,
        F=NaN,
        y=copy(y),
        rhov=NaN
    )

    ya, yb, ta, tb = bracket
    best = abs(ta.g) < abs(tb.g) ? ta : tb

    for _ in 1:90
        ym = 0.5 * (ya + yb)
        tm = _binary_vapor_trial(
            T, P, ym, x, lnphil, m, sigma, epsilon, kij
        )
        tm.ok || return (
            ok=false,
            F=NaN,
            y=copy(y),
            rhov=NaN
        )

        if abs(tm.g) < abs(best.g)
            best = tm
        end

        if abs(tm.g) < 1.0e-11 ||
           abs(yb - ya) < 1.0e-12
            best = tm
            break
        end

        if (ta.g <= 0.0 && tm.g >= 0.0) ||
           (ta.g >= 0.0 && tm.g <= 0.0)
            yb, tb = ym, tm
        else
            ya, ta = ym, tm
        end
    end

    distinct = rhol > 1.0001 * best.rhov
    return (
        ok=distinct && isfinite(best.F),
        F=best.F,
        y=best.y,
        rhov=best.rhov
    )
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij)
    rhol, okl = _density_for_phase(
        T, P, x, m, sigma, epsilon, kij, :liquid
    )

    okl || return (
        ok=false,
        F=NaN,
        y=copy(x),
        rhol=NaN,
        rhov=NaN
    )

    lnphil = _lnphi(T, rhol, x, m, sigma, epsilon, kij)

    all(isfinite, lnphil) || return (
        ok=false,
        F=NaN,
        y=copy(x),
        rhol=rhol,
        rhov=NaN
    )

    vapor = _solve_vapor_composition(
        T, P, x, lnphil, rhol, m, sigma, epsilon, kij
    )

    vapor.ok || return (
        ok=false,
        F=NaN,
        y=vapor.y,
        rhol=rhol,
        rhov=vapor.rhov
    )

    return (
        ok=true,
        F=vapor.F,
        y=vapor.y,
        rhol=rhol,
        rhov=vapor.rhov
    )
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

@inline function _logistic(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    else
        e = exp(v)
        return e / (1.0 + e)
    end
end

@inline function _logit(y)
    z = clamp(y, 1.0e-13, 1.0 - 1.0e-13)
    return log(z / (1.0 - z))
end

function _direct_bubble_trial(
    T,
    u,
    v,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    if !(isfinite(u) && isfinite(v)) ||
       u < log(1.0e-2) || u > log(1.0e10)
        return (
            ok=false,
            r1=NaN,
            r2=NaN,
            norm=Inf,
            P=NaN,
            y=[NaN, NaN],
            rhol=NaN,
            rhov=NaN
        )
    end

    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    rhol, okl = _density_for_phase(
        T, P, x, m, sigma, epsilon, kij, :liquid
    )
    okl || return (
        ok=false,
        r1=NaN,
        r2=NaN,
        norm=Inf,
        P=P,
        y=y,
        rhol=NaN,
        rhov=NaN
    )

    rhov, okv = _density_for_phase(
        T, P, y, m, sigma, epsilon, kij, :vapor
    )
    if !okv || !(rhol > 1.0001 * rhov)
        return (
            ok=false,
            r1=NaN,
            r2=NaN,
            norm=Inf,
            P=P,
            y=y,
            rhol=rhol,
            rhov=rhov
        )
    end

    lnphil = _lnphi(T, rhol, x, m, sigma, epsilon, kij)
    lnphiv = _lnphi(T, rhov, y, m, sigma, epsilon, kij)

    if !(all(isfinite, lnphil) && all(isfinite, lnphiv))
        return (
            ok=false,
            r1=NaN,
            r2=NaN,
            norm=Inf,
            P=P,
            y=y,
            rhol=rhol,
            rhov=rhov
        )
    end

    r1 =
        log(x[1]) + lnphil[1] -
        log(y[1]) - lnphiv[1]
    r2 =
        log(x[2]) + lnphil[2] -
        log(y[2]) - lnphiv[2]

    return (
        ok=isfinite(r1) && isfinite(r2),
        r1=r1,
        r2=r2,
        norm=max(abs(r1), abs(r2)),
        P=P,
        y=y,
        rhol=rhol,
        rhov=rhov
    )
end

function _direct_bubble_result(T, x, m, sigma, epsilon, kij)
    pressure_seeds = [
        2.0e6, 5.0e6, 7.0e6, 1.0e6, 1.0e7,
        5.0e5, 2.0e7, 2.0e5, 5.0e7, 5.0e4
    ]
    y_seeds = [
        0.95, 0.80, x[1], 0.50, 0.20, 0.05, 0.99, 0.01
    ]

    global_best = nothing

    for Pseed in pressure_seeds, yseed in y_seeds
        u = log(Pseed)
        v = _logit(yseed)
        local_best = nothing

        for _ in 1:140
            trial = try
                _direct_bubble_trial(
                    T, u, v, x, m, sigma, epsilon, kij
                )
            catch
                (
                    ok=false,
                    r1=NaN,
                    r2=NaN,
                    norm=Inf,
                    P=NaN,
                    y=[NaN, NaN],
                    rhol=NaN,
                    rhov=NaN
                )
            end

            trial.ok || break

            if local_best === nothing ||
               trial.norm < local_best.norm
                local_best = trial
            end
            if global_best === nothing ||
               trial.norm < global_best.norm
                global_best = trial
            end

            if trial.norm < 2.0e-9
                return (
                    P_Pa=trial.P,
                    y_vapor=trial.y ./ sum(trial.y),
                    rho_liquid_mol_m3=trial.rhol,
                    rho_vapor_mol_m3=trial.rhov,
                    converged=true
                )
            end

            y = trial.y
            logK = [
                trial.r1 + log(y[1] / x[1]),
                trial.r2 + log(y[2] / x[2])
            ]
            logS = _logsumexp_weighted(x, logK)
            isfinite(logS) || break

            mapped = x .* exp.(logK .- logS)
            mapped ./= sum(mapped)

            du = clamp(logS, -1.0, 1.0)
            dv = clamp(_logit(mapped[1]) - v, -2.0, 2.0)

            accepted = false
            alpha = 0.5
            for _ in 1:8
                unew = u + alpha * du
                vnew = v + alpha * dv
                candidate = try
                    _direct_bubble_trial(
                        T, unew, vnew,
                        x, m, sigma, epsilon, kij
                    )
                catch
                    (
                        ok=false,
                        r1=NaN,
                        r2=NaN,
                        norm=Inf,
                        P=NaN,
                        y=[NaN, NaN],
                        rhol=NaN,
                        rhov=NaN
                    )
                end

                if candidate.ok
                    u, v = unew, vnew
                    accepted = true
                    break
                end
                alpha *= 0.5
            end

            accepted || break
        end

        local_best === nothing && continue
        u = log(local_best.P)
        v = _logit(local_best.y[1])

        for _ in 1:45
            trial = try
                _direct_bubble_trial(
                    T, u, v, x, m, sigma, epsilon, kij
                )
            catch
                (
                    ok=false,
                    r1=NaN,
                    r2=NaN,
                    norm=Inf,
                    P=NaN,
                    y=[NaN, NaN],
                    rhol=NaN,
                    rhov=NaN
                )
            end
            trial.ok || break

            if global_best === nothing ||
               trial.norm < global_best.norm
                global_best = trial
            end

            if trial.norm < 2.0e-9
                return (
                    P_Pa=trial.P,
                    y_vapor=trial.y ./ sum(trial.y),
                    rho_liquid_mol_m3=trial.rhol,
                    rho_vapor_mol_m3=trial.rhov,
                    converged=true
                )
            end

            hu = 1.0e-4
            hv = 1.0e-4
            up = _direct_bubble_trial(
                T, u + hu, v, x, m, sigma, epsilon, kij
            )
            um = _direct_bubble_trial(
                T, u - hu, v, x, m, sigma, epsilon, kij
            )
            vp = _direct_bubble_trial(
                T, u, v + hv, x, m, sigma, epsilon, kij
            )
            vm = _direct_bubble_trial(
                T, u, v - hv, x, m, sigma, epsilon, kij
            )

            if !(up.ok && um.ok && vp.ok && vm.ok)
                break
            end

            j11 = (up.r1 - um.r1) / (2.0 * hu)
            j21 = (up.r2 - um.r2) / (2.0 * hu)
            j12 = (vp.r1 - vm.r1) / (2.0 * hv)
            j22 = (vp.r2 - vm.r2) / (2.0 * hv)
            det = j11 * j22 - j12 * j21

            if !isfinite(det) || abs(det) < 1.0e-12
                break
            end

            du = (-trial.r1 * j22 + j12 * trial.r2) / det
            dv = (j21 * trial.r1 - j11 * trial.r2) / det
            du = clamp(du, -1.0, 1.0)
            dv = clamp(dv, -2.5, 2.5)

            improved = false
            alpha = 1.0
            for _ in 1:12
                candidate = _direct_bubble_trial(
                    T,
                    u + alpha * du,
                    v + alpha * dv,
                    x, m, sigma, epsilon, kij
                )
                if candidate.ok && candidate.norm < trial.norm
                    u += alpha * du
                    v += alpha * dv
                    improved = true
                    break
                end
                alpha *= 0.5
            end

            improved || break
        end
    end

    if global_best !== nothing && global_best.norm < 1.0e-7
        return (
            P_Pa=global_best.P,
            y_vapor=global_best.y ./ sum(global_best.y),
            rho_liquid_mol_m3=global_best.rhol,
            rho_vapor_mol_m3=global_best.rhov,
            converged=true
        )
    end

    return _failed_bubble()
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
    T = Float64(T_K)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    x, mv, sv, ev, _, K =
        _prepare(
            x_liquid, m, sigma_A, epsilon_K, kij;
            masses=molar_mass_g_mol
        )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble-point mole fractions must be positive"
        ))

    previous = nothing
    bracket = nothing

    for exponent in range(0.0, 9.0; length=181)
        P = 10.0^exponent

        trial = try
            _bubble_at_pressure(T, P, x, mv, sv, ev, K)
        catch
            (
                ok=false,
                F=NaN,
                y=copy(x),
                rhol=NaN,
                rhov=NaN
            )
        end

        if !trial.ok
            previous = nothing
            continue
        end

        if previous !== nothing
            p0, t0 = previous

            if (t0.F <= 0.0 && trial.F >= 0.0) ||
               (t0.F >= 0.0 && trial.F <= 0.0)
                bracket = (p0, P, t0, trial)
                break
            end
        end

        previous = (P, trial)
    end

    if bracket === nothing
        return _direct_bubble_result(T, x, mv, sv, ev, K)
    end

    plo, phi, tlo, thi = bracket
    llo, lhi = log(plo), log(phi)
    best =
        abs(tlo.F) < abs(thi.F) ?
        (plo, tlo) :
        (phi, thi)

    for _ in 1:90
        lmid = 0.5 * (llo + lhi)
        Pmid = exp(lmid)

        tm = try
            _bubble_at_pressure(T, Pmid, x, mv, sv, ev, K)
        catch
            (
                ok=false,
                F=NaN,
                y=copy(x),
                rhol=NaN,
                rhov=NaN
            )
        end

        if !tm.ok
            return _direct_bubble_result(T, x, mv, sv, ev, K)
        end

        if abs(tm.F) < abs(best[2].F)
            best = (Pmid, tm)
        end

        if abs(tm.F) < 1.0e-10 ||
           abs(lhi - llo) < 1.0e-11
            best = (Pmid, tm)
            break
        end

        if (tlo.F <= 0.0 && tm.F >= 0.0) ||
           (tlo.F >= 0.0 && tm.F <= 0.0)
            lhi, thi = lmid, tm
        else
            llo, tlo = lmid, tm
        end
    end

    P, result = best
    final = try
        _bubble_at_pressure(T, P, x, mv, sv, ev, K)
    catch
        (
            ok=false,
            F=NaN,
            y=copy(x),
            rhol=NaN,
            rhov=NaN
        )
    end

    if !final.ok
        return _direct_bubble_result(T, x, mv, sv, ev, K)
    end

    ynorm = final.y ./ sum(final.y)
    converged =
        abs(final.F) < 1.0e-7 &&
        final.rhol > final.rhov &&
        all(v -> isfinite(v) && v > 0.0, ynorm)

    if !converged
        return _direct_bubble_result(T, x, mv, sv, ev, K)
    end

    return (
        P_Pa=P,
        y_vapor=ynorm,
        rho_liquid_mol_m3=final.rhol,
        rho_vapor_mol_m3=final.rhov,
        converged=true
    )
end

end