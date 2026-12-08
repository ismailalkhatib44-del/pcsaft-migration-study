module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

const ACOEF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEF = [
     0.72409469413165   -0.57554980753450     0.09768831158356
     2.23827918609380    0.69950955214436    -0.25575749816100
    -4.00258494846342    3.89256733895307    -9.15585615297321
   -21.0035768148465   -17.2154716477721     20.6420759743972
    26.8556413626615   192.672264465249     -38.8044300520629
   206.551338406619   -161.826461648765      93.6267740770146
  -355.602356122080   -165.207693455561     -29.6669055851473
]

function _vector(name, value)
    result = Float64.(collect(value))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _validate_eos(T, x_in, m_in, sigma_in, epsilon_in, kij_in)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    x = _vector("x", x_in)
    m = _vector("m", m_in)
    sigma = _vector("sigma_A", sigma_in)
    epsilon = _vector("epsilon_K", epsilon_in)
    n = length(x)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n ||
        throw(DimensionMismatch("m must have the same length as x"))
    length(sigma) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(epsilon) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as x"))
    all(v -> v > 0, m) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, sigma) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, epsilon) ||
        throw(ArgumentError("energy parameters must be positive"))
    all(v -> v >= 0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    isfinite(sx) && sx > 0 ||
        throw(ArgumentError("composition must have a positive sum"))
    x ./= sx

    size(kij_in) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    kij = Float64.(kij_in)
    all(isfinite, kij) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kij .- transpose(kij))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(kij[i, i]) for i in 1:n) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return x, m, sigma, epsilon, kij
end

function _parameters(T, x, m, sigma, epsilon, kij, rho_number)
    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] =
            sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    zeta = zeros(4)
    for q in 0:3
        total = 0.0
        for i in 1:n
            total += x[i] * m[i] * d[i]^q
        end
        zeta[q + 1] = (pi / 6.0) * rho_number * total
    end

    mbar = sum(x[i] * m[i] for i in eachindex(x))
    invm = 1.0 / mbar
    f1 = 1.0 - invm
    f2 = f1 * (1.0 - 2.0 * invm)

    apar = Vector{Float64}(undef, 7)
    bpar = Vector{Float64}(undef, 7)
    for q in 1:7
        apar[q] =
            ACOEF[q, 1] + f1 * ACOEF[q, 2] + f2 * ACOEF[q, 3]
        bpar[q] =
            BCOEF[q, 1] + f1 * BCOEF[q, 2] + f2 * BCOEF[q, 3]
    end

    dij = Matrix{Float64}(undef, n, n)
    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_energy = epsilonij / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    return (
        d=d,
        zeta=zeta,
        eta=zeta[4],
        mbar=mbar,
        apar=apar,
        bpar=bpar,
        dij=dij,
        order1=order1,
        order2=order2
    )
end

function _integrals(eta, apar, bpar)
    I1 = 0.0
    I2 = 0.0
    eI1 = 0.0
    eI2 = 0.0
    power = 1.0

    for q in 0:6
        I1 += apar[q + 1] * power
        I2 += bpar[q + 1] * power
        eI1 += (q + 1) * apar[q + 1] * power
        eI2 += (q + 1) * bpar[q + 1] * power
        power *= eta
    end

    return I1, I2, eI1, eI2
end

function _c1_c2(eta, mbar)
    s = 1.0 - eta
    q = s * (2.0 - eta)

    denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        q^2

    C1 = 1.0 / denominator

    derivative =
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        q^3

    C2 = -C1^2 * derivative
    return C1, C2
end

# Ares/(nRT). Composition is intentionally not normalized here because
# the fugacity calculation requires unconstrained composition derivatives.
function _ares_raw(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_number = rho_mol * N_A / ANGSTROM3_PER_M3
    p = _parameters(T, x, m, sigma, epsilon, kij, rho_number)
    z0, z1, z2, eta = p.zeta

    if !(rho_number > 0.0 && z0 > 0.0 && eta > 0.0 && eta < 1.0)
        return NaN
    end

    s = 1.0 - eta
    ahs_segment =
        (
            3.0 * z1 * z2 / s +
            z2^3 / (eta * s^2) +
            (z2^3 / eta^2 - z0) * log(s)
        ) / z0
    ahs = p.mbar * ahs_segment

    ahc = 0.0
    for i in eachindex(x)
        gii =
            1.0 / s +
            3.0 * p.dij[i, i] * z2 / s^2 +
            2.0 * (p.dij[i, i] * z2)^2 / s^3
        gii > 0.0 || return NaN
        ahc += x[i] * (1.0 - m[i]) * log(gii)
    end

    I1, I2, _, _ = _integrals(eta, p.apar, p.bpar)
    C1, _ = _c1_c2(eta, p.mbar)

    adisp =
        -2.0 * pi * rho_number * I1 * p.order1 -
        pi * rho_number * C1 * p.mbar * I2 * p.order2

    return ahs + ahc + adisp
end

function _pressure_raw(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_number = rho_mol * N_A / ANGSTROM3_PER_M3
    p = _parameters(T, x, m, sigma, epsilon, kij, rho_number)
    z0, z1, z2, eta = p.zeta

    if !(rho_number > 0.0 && z0 > 0.0 && eta > 0.0 && eta < 1.0)
        return (P=NaN, Z=NaN, ares=NaN, eta=eta)
    end

    s = 1.0 - eta
    zhs = p.mbar * (
        eta / s +
        3.0 * z1 * z2 / (z0 * s^2) +
        z2^3 * (3.0 - eta) / (z0 * s^3)
    )

    zhc = 0.0
    for i in eachindex(x)
        q = p.dij[i, i]
        gii =
            1.0 / s +
            3.0 * q * z2 / s^2 +
            2.0 * (q * z2)^2 / s^3

        dg_deta =
            1.0 / s^2 +
            3.0 * q * z2 * (1.0 + eta) / (eta * s^3) +
            (q * z2 / s^2)^2 * (4.0 + 2.0 * eta) / eta

        zhc += x[i] * (1.0 - m[i]) * eta * dg_deta / gii
    end

    I1, I2, eI1, eI2 = _integrals(eta, p.apar, p.bpar)
    C1, C2 = _c1_c2(eta, p.mbar)

    zdisp =
        -2.0 * pi * rho_number * eI1 * p.order1 -
        pi * rho_number * p.order2 * p.mbar *
        (C2 * I2 * eta + C1 * eI2)

    Z = 1.0 + zhs + zhc + zdisp
    ares = _ares_raw(T, rho_mol, x, m, sigma, epsilon, kij)
    pressure = Z * rho_mol * R * T

    return (P=pressure, Z=Z, ares=ares, eta=eta)
end

function _lnphi(T, rho_mol, x, m, sigma, epsilon, kij, Z, ares)
    n = length(x)
    deriv = zeros(n)

    for k in 1:n
        h = 2.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xp[k] += h
        ap = _ares_raw(T, rho_mol, xp, m, sigma, epsilon, kij)

        if x[k] > h
            xm = copy(x)
            xm[k] -= h
            am = _ares_raw(T, rho_mol, xm, m, sigma, epsilon, kij)
            deriv[k] = (ap - am) / (2.0 * h)
        else
            deriv[k] = (ap - ares) / h
        end
    end

    correction = sum(x[i] * deriv[i] for i in eachindex(x))
    result = similar(x)

    for k in eachindex(x)
        result[k] =
            ares + (Z - 1.0) + deriv[k] - correction - log(Z)
    end

    return result
end

function _eta_factor(T, x, m, sigma, epsilon)
    total = 0.0
    for i in eachindex(x)
        d =
            sigma[i] *
            (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        total += x[i] * m[i] * d^3
    end
    return (pi / 6.0) * (N_A / ANGSTROM3_PER_M3) * total
end

function _bisect_eta(f, left, right)
    fl = f(left)
    fr = f(right)

    if fl == 0.0
        return left
    elseif fr == 0.0
        return right
    end

    for _ in 1:100
        middle = 0.5 * (left + right)
        fm = f(middle)

        if !isfinite(fm)
            right = middle
            continue
        end

        if abs(right - left) <=
           2.0e-13 * max(1.0, abs(middle))
            return middle
        end

        if signbit(fl) == signbit(fm)
            left = middle
            fl = fm
        else
            right = middle
            fr = fm
        end
    end

    return 0.5 * (left + right)
end

function _density_roots(T, target_pressure, x, m, sigma, epsilon, kij)
    factor = _eta_factor(T, x, m, sigma, epsilon)
    roots = Float64[]
    etas = Float64[]

    loglo = log(1.0e-12)
    loghi = log(0.02)
    for q in 0:420
        push!(
            etas,
            exp(loglo + (loghi - loglo) * q / 420.0)
        )
    end
    for q in 1:760
        push!(
            etas,
            0.02 + (ETA_MAX - 0.02) * q / 760.0
        )
    end

    f(eta) =
        _pressure_raw(
            T,
            eta / factor,
            x,
            m,
            sigma,
            epsilon,
            kij
        ).P - target_pressure

    previous_eta = etas[1]
    previous_f = f(previous_eta)

    for idx in 2:length(etas)
        eta = etas[idx]
        current_f = f(eta)

        if isfinite(previous_f) && isfinite(current_f)
            if current_f == 0.0
                push!(roots, eta)
            elseif signbit(previous_f) != signbit(current_f)
                push!(
                    roots,
                    _bisect_eta(f, previous_eta, eta)
                )
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) > 1.0e-8
            push!(distinct, root)
        end
    end

    return distinct, factor
end

function _phase_data(T, pressure, x, m, sigma, epsilon, kij, phase)
    roots, factor =
        _density_roots(T, pressure, x, m, sigma, epsilon, kij)

    isempty(roots) && return (ok=false,)

    selected = 1
    if phase == :liquid
        selected = length(roots)
    elseif phase == :stable
        gvalues = fill(Inf, length(roots))
        for i in eachindex(roots)
            rho = roots[i] / factor
            pr = _pressure_raw(
                T,
                rho,
                x,
                m,
                sigma,
                epsilon,
                kij
            )
            if isfinite(pr.ares) && pr.Z > 0.0
                gvalues[i] =
                    pr.ares + pr.Z - 1.0 - log(pr.Z)
            end
        end
        selected = argmin(gvalues)
    end

    eta = roots[selected]
    rho = eta / factor
    pr = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)

    if !(isfinite(pr.P) &&
         isfinite(pr.Z) &&
         pr.Z > 0.0 &&
         isfinite(pr.ares))
        return (ok=false,)
    end

    lnphi =
        _lnphi(
            T,
            rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
            pr.Z,
            pr.ares
        )
    all(isfinite, lnphi) || return (ok=false,)

    return (
        ok=true,
        rho=rho,
        Z=pr.Z,
        ares=pr.ares,
        lnphi=lnphi,
        eta=eta,
        root_count=length(roots)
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
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError(
            "molar density must be positive and finite"
        ))

    xn, mn, sn, en, kn =
        _validate_eos(T_K, x, m, sigma_A, epsilon_K, kij)

    result = _pressure_raw(
        Float64(T_K),
        Float64(rho_mol_m3),
        xn,
        mn,
        sn,
        en,
        kn
    )

    ok =
        isfinite(result.P) &&
        isfinite(result.Z) &&
        isfinite(result.ares) &&
        result.eta > 0.0 &&
        result.eta < ETA_MAX

    return (
        P_Pa=result.P,
        Z=result.Z,
        Ares_J_mol=R * Float64(T_K) * result.ares,
        converged=ok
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
    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    xn, mn, sn, en, kn =
        _validate_eos(T_K, x, m, sigma_A, epsilon_K, kij)

    mw = _vector("molar_mass_g_mol", molar_mass_g_mol)
    length(mw) == length(xn) ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must have the same length as x"
        ))
    all(v -> v > 0, mw) ||
        throw(ArgumentError("molar masses must be positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    data = _phase_data(
        Float64(T_K),
        Float64(P_Pa),
        xn,
        mn,
        sn,
        en,
        kn,
        Symbol(phase_name)
    )

    if !data.ok
        nanphi = fill(NaN, length(xn))
        return (
            rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanphi,
            phi=nanphi,
            converged=false
        )
    end

    T = Float64(T_K)
    dt = max(1.0e-3, 1.0e-4 * T)
    aminus =
        _ares_raw(T - dt, data.rho, xn, mn, sn, en, kn)
    aplus =
        _ares_raw(T + dt, data.rho, xn, mn, sn, en, kn)
    da_dT = (aplus - aminus) / (2.0 * dt)

    Ares = R * T * data.ares
    Hres = R * T * (-T * da_dT + data.Z - 1.0)
    Sres = R * (-T * da_dT - data.ares)

    phi = exp.(data.lnphi)
    pressure_error =
        abs(data.Z * data.rho * R * T - P_Pa) /
        max(Float64(P_Pa), 1.0)

    ok =
        all(isfinite, phi) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        pressure_error < 1.0e-8

    mean_molar_mass =
        sum(xn[i] * mw[i] for i in eachindex(xn))

    return (
        rho_mol_m3=data.rho,
        rho_mass_kg_m3=
            data.rho * mean_molar_mass / 1000.0,
        Z=data.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=data.lnphi,
        phi=phi,
        converged=ok
    )
end

function _logsumexp(values)
    vmax = maximum(values)
    isfinite(vmax) || return vmax
    return vmax + log(sum(exp(v - vmax) for v in values))
end

function _bubble_scalar_fallback(
    T,
    pressure,
    x,
    m,
    sigma,
    epsilon,
    kij,
    liquid
)
    function residual_at(y1)
        if !(isfinite(y1) && 0.0 < y1 < 1.0)
            return (ok=false,)
        end

        y = [y1, 1.0 - y1]
        vapor =
            _phase_data(
                T,
                pressure,
                y,
                m,
                sigma,
                epsilon,
                kij,
                :vapor
            )

        if !vapor.ok ||
           liquid.rho <= 1.0001 * vapor.rho
            return (ok=false,)
        end

        r1 =
            log(x[1]) + liquid.lnphi[1] -
            log(y[1]) - vapor.lnphi[1]
        r2 =
            log(x[2]) + liquid.lnphi[2] -
            log(y[2]) - vapor.lnphi[2]

        return (
            ok=isfinite(r1) && isfinite(r2),
            h=r1 - r2,
            common=0.5 * (r1 + r2),
            y=y,
            vapor=vapor
        )
    end

    previous = nothing
    bracket = nothing
    best = nothing
    best_abs = Inf

    for q in 0:120
        logit = -20.0 + 40.0 * q / 120.0
        y1 = 1.0 / (1.0 + exp(-logit))
        trial = residual_at(y1)

        if !trial.ok
            continue
        end

        ah = abs(trial.h)
        if ah < best_abs
            best_abs = ah
            best = trial
        end

        if previous !== nothing &&
           signbit(previous.h) != signbit(trial.h)
            bracket = (previous, trial)
            break
        end

        previous = trial
    end

    if bracket === nothing
        if best !== nothing && best_abs < 2.0e-9
            return (
                ok=true,
                residual=best.common,
                y=best.y,
                rho_liquid=liquid.rho,
                rho_vapor=best.vapor.rho
            )
        end
        return (ok=false,)
    end

    left, right = bracket
    final = abs(left.h) < abs(right.h) ? left : right

    for _ in 1:80
        ymid = 0.5 * (left.y[1] + right.y[1])
        middle = residual_at(ymid)
        middle.ok || return (ok=false,)
        final = middle

        if abs(middle.h) < 2.0e-11 ||
           abs(right.y[1] - left.y[1]) < 2.0e-12
            break
        elseif signbit(left.h) == signbit(middle.h)
            left = middle
        else
            right = middle
        end
    end

    return (
        ok=true,
        residual=final.common,
        y=final.y,
        rho_liquid=liquid.rho,
        rho_vapor=final.vapor.rho
    )
end

function _bubble_at_pressure(
    T,
    pressure,
    x,
    m,
    sigma,
    epsilon,
    kij;
    y_start=x
)
    liquid =
        _phase_data(
            T,
            pressure,
            x,
            m,
            sigma,
            epsilon,
            kij,
            :liquid
        )
    liquid.ok || return (ok=false,)

    y = copy(y_start)
    y ./= sum(y)
    previous_change = Inf
    damping = 0.50

    for _ in 1:400
        vapor =
            _phase_data(
                T,
                pressure,
                y,
                m,
                sigma,
                epsilon,
                kij,
                :vapor
            )
        vapor.ok || break

        logs = similar(x)
        for i in eachindex(x)
            logs[i] =
                log(x[i]) +
                liquid.lnphi[i] -
                vapor.lnphi[i]
        end

        logS = _logsumexp(logs)
        isfinite(logS) || break

        ynew = exp.(logs .- logS)
        change = maximum(abs.(ynew .- y))

        if change > 0.98 * previous_change
            damping = max(0.15, 0.5 * damping)
        elseif change < 0.50 * previous_change
            damping = min(0.50, 1.10 * damping)
        end

        y .= damping .* ynew .+ (1.0 - damping) .* y
        y ./= sum(y)
        previous_change = change

        if change < 2.0e-11
            vapor =
                _phase_data(
                    T,
                    pressure,
                    y,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    :vapor
                )
            vapor.ok || break

            for i in eachindex(x)
                logs[i] =
                    log(x[i]) +
                    liquid.lnphi[i] -
                    vapor.lnphi[i]
            end

            logS = _logsumexp(logs)
            y .= exp.(logs .- logS)
            y ./= sum(y)

            if liquid.rho <= 1.0001 * vapor.rho
                break
            end

            return (
                ok=true,
                residual=logS,
                y=copy(y),
                rho_liquid=liquid.rho,
                rho_vapor=vapor.rho
            )
        end
    end

    return _bubble_scalar_fallback(
        T,
        pressure,
        x,
        m,
        sigma,
        epsilon,
        kij,
        liquid
    )
end

function _solve3(A, b)
    aug = Matrix{Float64}(undef, 3, 4)
    for i in 1:3
        for j in 1:3
            aug[i, j] = A[i, j]
        end
        aug[i, 4] = b[i]
    end

    for col in 1:3
        pivot = col
        best = abs(aug[col, col])
        for row in (col + 1):3
            candidate = abs(aug[row, col])
            if candidate > best
                best = candidate
                pivot = row
            end
        end
        if !isfinite(best) || best < 1.0e-12
            return nothing
        end
        if pivot != col
            for j in col:4
                temporary = aug[col, j]
                aug[col, j] = aug[pivot, j]
                aug[pivot, j] = temporary
            end
        end
        for row in (col + 1):3
            multiplier = aug[row, col] / aug[col, col]
            for j in col:4
                aug[row, j] -= multiplier * aug[col, j]
            end
        end
    end

    result = zeros(3)
    for i in 3:-1:1
        value = aug[i, 4]
        for j in (i + 1):3
            value -= aug[i, j] * result[j]
        end
        result[i] = value / aug[i, i]
    end
    all(isfinite, result) || return nothing
    return result
end

# Simultaneous density/composition formulation used when a pressure-root
# scan encounters a narrow two-phase interval. Unknowns are log liquid
# density, log vapor density, and vapor-composition logit.
function _bubble_coupled_state(
    T,
    u,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    if length(u) != 3 || !all(isfinite, u)
        return (ok=false,)
    end

    rho_l = exp(u[1])
    rho_v = exp(u[2])
    if !(isfinite(rho_l) && isfinite(rho_v) &&
         rho_l > 1.0001 * rho_v && rho_v > 0.0)
        return (ok=false,)
    end

    q = clamp(u[3], -35.0, 35.0)
    y1 = 1.0 / (1.0 + exp(-q))
    y = [y1, 1.0 - y1]

    pl = _pressure_raw(T, rho_l, x, m, sigma, epsilon, kij)
    pv = _pressure_raw(T, rho_v, y, m, sigma, epsilon, kij)

    if !(isfinite(pl.P) && isfinite(pv.P) &&
         pl.P > 0.0 && pv.P > 0.0 &&
         isfinite(pl.Z) && isfinite(pv.Z) &&
         pl.Z > 0.0 && pv.Z > 0.0 &&
         isfinite(pl.ares) && isfinite(pv.ares) &&
         0.0 < pl.eta < ETA_MAX &&
         0.0 < pv.eta < ETA_MAX)
        return (ok=false,)
    end

    lnl =
        _lnphi(
            T, rho_l, x, m, sigma, epsilon, kij,
            pl.Z, pl.ares
        )
    lnv =
        _lnphi(
            T, rho_v, y, m, sigma, epsilon, kij,
            pv.Z, pv.ares
        )
    if !all(isfinite, lnl) || !all(isfinite, lnv)
        return (ok=false,)
    end

    residual = [
        log(pl.P / pv.P),
        log(x[1]) + lnl[1] - log(y[1]) - lnv[1],
        log(x[2]) + lnl[2] - log(y[2]) - lnv[2]
    ]
    all(isfinite, residual) || return (ok=false,)

    return (
        ok=true,
        residual=residual,
        pressure=0.5 * (pl.P + pv.P),
        pressure_l=pl.P,
        pressure_v=pv.P,
        y=y,
        rho_liquid=rho_l,
        rho_vapor=rho_v
    )
end

function _bubble_coupled_seed(
    T,
    seed,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    u = copy(seed)
    state =
        _bubble_coupled_state(
            T, u, x, m, sigma, epsilon, kij
        )
    state.ok || return (ok=false,)

    for _ in 1:55
        r = state.residual
        rnorm = maximum(abs.(r))
        if rnorm < 2.0e-9
            if state.rho_liquid > 1.001 * state.rho_vapor
                return state
            end
            return (ok=false,)
        end

        jac = Matrix{Float64}(undef, 3, 3)
        jacobian_ok = true
        for j in 1:3
            h = 2.0e-5 * max(1.0, abs(u[j]))
            up = copy(u)
            up[j] += h
            sp =
                _bubble_coupled_state(
                    T, up, x, m, sigma, epsilon, kij
                )
            if sp.ok
                for i in 1:3
                    jac[i, j] =
                        (sp.residual[i] - r[i]) / h
                end
            else
                um = copy(u)
                um[j] -= h
                sm =
                    _bubble_coupled_state(
                        T, um, x, m, sigma, epsilon, kij
                    )
                if !sm.ok
                    jacobian_ok = false
                    break
                end
                for i in 1:3
                    jac[i, j] =
                        (r[i] - sm.residual[i]) / h
                end
            end
        end
        jacobian_ok || return (ok=false,)

        step = _solve3(jac, -r)
        step === nothing && return (ok=false,)
        for i in 1:3
            step[i] = clamp(step[i], -2.0, 2.0)
        end

        accepted = false
        alpha = 1.0
        for _ in 1:20
            candidate_u = u .+ alpha .* step
            candidate =
                _bubble_coupled_state(
                    T,
                    candidate_u,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij
                )
            if candidate.ok &&
               maximum(abs.(candidate.residual)) <
               rnorm * (1.0 - 1.0e-4 * alpha)
                u = candidate_u
                state = candidate
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return (ok=false,)
    end

    if state.ok &&
       maximum(abs.(state.residual)) < 2.0e-7 &&
       state.rho_liquid > 1.001 * state.rho_vapor
        return state
    end
    return (ok=false,)
end

function _bubble_coupled_fallback(
    T,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    factor_l = _eta_factor(T, x, m, sigma, epsilon)
    factor_l > 0.0 || return (ok=false,)

    score1 = m[1] * epsilon[1]
    score2 = m[2] * epsilon[2]
    direction = score1 <= score2 ? 1.0 : -1.0
    base_logit = log(x[1] / x[2])

    eta_seeds = (0.35, 0.28, 0.43, 0.52, 0.20)
    ratio_seeds = (0.30, 0.15, 0.50, 0.06)
    shift_seeds = (
        2.5 * direction,
        4.0 * direction,
        1.2 * direction,
        0.0
    )

    best = nothing
    best_norm = Inf

    for eta_l in eta_seeds
        rho_l = eta_l / factor_l
        for ratio in ratio_seeds
            rho_v = ratio * rho_l
            for shift in shift_seeds
                seed = [
                    log(rho_l),
                    log(rho_v),
                    base_logit + shift
                ]
                trial =
                    _bubble_coupled_seed(
                        T,
                        seed,
                        x,
                        m,
                        sigma,
                        epsilon,
                        kij
                    )
                if trial.ok
                    trial_norm =
                        maximum(abs.(trial.residual))
                    if trial_norm < best_norm
                        best = trial
                        best_norm = trial_norm
                    end
                    if trial_norm < 2.0e-9
                        return trial
                    end
                end
            end
        end
    end

    best === nothing && return (ok=false,)
    return best
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _bubble_from_coupled(trial)
    if !trial.ok
        return _bubble_failure()
    end

    y = trial.y ./ sum(trial.y)
    pressure_difference =
        abs(trial.pressure_l - trial.pressure_v) /
        max(trial.pressure, 1.0)
    converged =
        all(isfinite, y) &&
        all(v -> v > 0.0, y) &&
        isfinite(trial.pressure) &&
        trial.pressure > 0.0 &&
        trial.rho_liquid > 1.0001 * trial.rho_vapor &&
        pressure_difference < 2.0e-7 &&
        maximum(abs.(trial.residual)) < 2.0e-7

    return (
        P_Pa=trial.pressure,
        y_vapor=y,
        rho_liquid_mol_m3=trial.rho_liquid,
        rho_vapor_mol_m3=trial.rho_vapor,
        converged=converged
    )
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
    xn, mn, sn, en, kn =
        _validate_eos(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    length(xn) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(v -> v > 0.0, xn) ||
        throw(ArgumentError(
            "binary bubble compositions must be strictly positive"
        ))

    mw = _vector("molar_mass_g_mol", molar_mass_g_mol)
    length(mw) == 2 ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must contain two values"
        ))
    all(v -> v > 0, mw) ||
        throw(ArgumentError("molar masses must be positive"))

    T = Float64(T_K)

    # A moderately fine logarithmic scan avoids skipping the narrowing
    # coexistence interval as a mixture approaches a critical endpoint.
    log_pressures =
        range(log(1.0e-2), log(1.0e10), length=385)

    have_previous = false
    previous_logp = NaN
    previous_value = NaN
    previous_y = copy(xn)
    bracket = nothing
    best = nothing
    best_abs = Inf

    for logp in log_pressures
        pressure = exp(logp)
        trial =
            _bubble_at_pressure(
                T,
                pressure,
                xn,
                mn,
                sn,
                en,
                kn;
                y_start=previous_y
            )

        if trial.ok
            av = abs(trial.residual)
            if av < best_abs
                best_abs = av
                best = (logp=logp, trial=trial)
            end

            if have_previous &&
               signbit(previous_value) != signbit(trial.residual)
                bracket = (
                    previous_logp,
                    logp,
                    previous_value,
                    trial.residual,
                    copy(previous_y),
                    copy(trial.y)
                )
                break
            end

            previous_logp = logp
            previous_value = trial.residual
            previous_y = copy(trial.y)
            have_previous = true
        else
            have_previous = false
            previous_y = copy(xn)
        end
    end

    if bracket === nothing
        if best !== nothing && best_abs < 2.0e-7
            pressure = exp(best.logp)
            trial = best.trial
            return (
                P_Pa=pressure,
                y_vapor=trial.y ./ sum(trial.y),
                rho_liquid_mol_m3=trial.rho_liquid,
                rho_vapor_mol_m3=trial.rho_vapor,
                converged=true
            )
        end
        return _bubble_from_coupled(
            _bubble_coupled_fallback(
                T, xn, mn, sn, en, kn
            )
        )
    end

    left, right, fleft, fright, yleft, yright = bracket
    final_trial = nothing
    final_logp = 0.5 * (left + right)

    for _ in 1:80
        middle = 0.5 * (left + right)
        pressure = exp(middle)
        weight = (middle - left) / (right - left)
        ystart =
            (1.0 - weight) .* yleft .+ weight .* yright
        ystart ./= sum(ystart)

        trial =
            _bubble_at_pressure(
                T,
                pressure,
                xn,
                mn,
                sn,
                en,
                kn;
                y_start=ystart
            )
        if !trial.ok
            return _bubble_from_coupled(
                _bubble_coupled_fallback(
                    T, xn, mn, sn, en, kn
                )
            )
        end

        final_trial = trial
        final_logp = middle
        fm = trial.residual

        if abs(fm) < 2.0e-10 ||
           abs(right - left) < 2.0e-10
            break
        elseif signbit(fleft) == signbit(fm)
            left = middle
            fleft = fm
            yleft = copy(trial.y)
        else
            right = middle
            fright = fm
            yright = copy(trial.y)
        end
    end

    if final_trial === nothing
        return _bubble_from_coupled(
            _bubble_coupled_fallback(
                T, xn, mn, sn, en, kn
            )
        )
    end

    pressure = exp(final_logp)
    ynormalized = final_trial.y ./ sum(final_trial.y)

    converged =
        abs(final_trial.residual) < 2.0e-7 &&
        final_trial.rho_liquid > final_trial.rho_vapor &&
        all(v -> isfinite(v) && v > 0.0, ynormalized)

    if !converged
        return _bubble_from_coupled(
            _bubble_coupled_fallback(
                T, xn, mn, sn, en, kn
            )
        )
    end

    return (
        P_Pa=pressure,
        y_vapor=ynormalized,
        rho_liquid_mol_m3=final_trial.rho_liquid,
        rho_vapor_mol_m3=final_trial.rho_vapor,
        converged=true
    )
end

end