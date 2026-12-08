module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.74048
const ETA_SCAN_LIMIT = 0.74040

const A_COEFF = [
     0.91056314451539    -0.30840169182720   -0.09061483509767
     0.63612814494991     0.18605311591713    0.45278428063920
     2.68613478913903    -2.50300472586548    0.59627007280101
   -26.5473624914884     21.4197936296668    -1.72418291311787
    97.7592087835073    -65.2558853303492    -4.13021125311661
  -159.591540865600      83.3186804808856    13.7766318697211
    91.2977740839123    -33.7469229297323    -8.67284703679646
]

const B_COEFF = [
     0.72409469413165    -0.57554980753450     0.09768831158356
     2.23827918609380     0.69950955214436    -0.25575749816100
    -4.00258494846342     3.89256733895307    -9.15585615297321
   -21.0035768148465    -17.2154716477721     20.6420759743972
    26.8556413626615    192.672264465250     -38.8044300520629
   206.551338406619    -161.826461648765      93.6267740770146
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _finite_vector(values, name::AbstractString)
    v = Float64.(collect(values))
    isempty(v) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, v) ||
        throw(ArgumentError("$name must contain only finite values"))
    return v
end

function _prepare(T, x, m, sigma, epsilon, kij; masses=nothing)
    Tv = Float64(T)
    isfinite(Tv) && Tv > 0.0 ||
        throw(DomainError(Tv, "temperature must be finite and positive"))

    xv = _finite_vector(x, "composition")
    mv = _finite_vector(m, "m")
    sv = _finite_vector(sigma, "sigma_A")
    ev = _finite_vector(epsilon, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(v -> v >= 0.0, xv) ||
        throw(DomainError(xv, "mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(DomainError(xv, "composition must have a positive sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) ||
        throw(DomainError(mv, "segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(DomainError(sv, "segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(DomainError(ev, "epsilon_K values must be positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kv = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        kv[i, j] = Float64(kij[i, j])
        isfinite(kv[i, j]) ||
            throw(ArgumentError("kij must contain only finite values"))
    end
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    massv = nothing
    if masses !== nothing
        massv = _finite_vector(masses, "molar_mass_g_mol")
        length(massv) == n ||
            throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
        all(v -> v > 0.0, massv) ||
            throw(DomainError(massv, "molar masses must be positive"))
    end

    return Tv, xv, mv, sv, ev, kv, massv
end

function _diameters(T, sigma, epsilon)
    d = Vector{Float64}(undef, length(sigma))
    for i in eachindex(d)
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end
    return d
end

function _series_coefficients(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    for j in 1:7
        a[j] = A_COEFF[j, 1] + f1 * A_COEFF[j, 2] +
               f2 * A_COEFF[j, 3]
        b[j] = B_COEFF[j, 1] + f1 * B_COEFF[j, 2] +
               f2 * B_COEFF[j, 3]
    end
    return a, b
end

function _poly_and_density_derivatives(coeff, eta)
    value = 0.0
    first_eta_product = 0.0
    second_eta_product = 0.0
    power = 1.0
    for j in 0:6
        c = coeff[j + 1]
        value += c * power
        first_eta_product += c * (j + 1) * power
        if j > 0
            second_eta_product +=
                c * (j + 1) * j * eta^(j - 1)
        end
        power *= eta
    end
    return value, first_eta_product, second_eta_product
end

function _thermo(T, rho_mol, x, m, sigma, epsilon, kij)
    rho = Float64(rho_mol)
    if rho == 0.0
        return 0.0, 1.0, 0.0, 0.0
    end
    if !isfinite(rho) || rho < 0.0
        return NaN, NaN, NaN, NaN
    end

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rhoN = rho * N_A / 1.0e30

    moments = zeros(Float64, 4)
    mbar = 0.0
    for i in 1:n
        xm = x[i] * m[i]
        mbar += xm
        moments[1] += xm
        moments[2] += xm * d[i]
        moments[3] += xm * d[i]^2
        moments[4] += xm * d[i]^3
    end

    zeta = (pi / 6.0) .* rhoN .* moments
    z0, z1, z2, eta = zeta
    if !(0.0 < eta < ETA_LIMIT) || z0 <= 0.0
        return NaN, NaN, eta, rhoN
    end

    om = 1.0 - eta
    gij = Matrix{Float64}(undef, n, n)
    dg_deta = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        dij = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] =
            1.0 / om +
            3.0 * dij * z2 / om^2 +
            2.0 * (dij * z2)^2 / om^3
        dg_deta[i, j] =
            1.0 / om^2 +
            3.0 * dij * z2 * (1.0 + eta) / (eta * om^3) +
            (dij * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    zhc = 0.0
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
        zhc += x[i] * (1.0 - m[i]) * eta *
               dg_deta[i, i] / gij[i, i]
    end

    zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    acoef, bcoef = _series_coefficients(mbar)
    I1, edI1, _ = _poly_and_density_derivatives(acoef, eta)
    I2, edI2, _ = _poly_and_density_derivatives(bcoef, eta)

    cden =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 -
         48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_energy = epsilonij / T
        order1 += weight * reduced_energy
        order2 += weight * reduced_energy^2
    end

    adisp =
        -2.0 * pi * rhoN * I1 * order1 -
        pi * rhoN * mbar * C1 * I2 * order2

    zdisp =
        -2.0 * pi * rhoN * edI1 * order1 -
        pi * rhoN * mbar * order2 *
        (C2 * I2 * eta + C1 * edI2)

    ares = ahc + adisp
    Z = 1.0 + zhs + zhc + zdisp
    return ares, Z, eta, rhoN
end

function _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    return _thermo(T, rho, x, m, sigma, epsilon, kij)[1]
end

function _composition_partials(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    result = Vector{Float64}(undef, n)
    h = 1.0e-5
    work = copy(x)

    for k in 1:n
        x0 = work[k]

        work[k] = x0 + 2.0 * h
        fp2 = _ares_raw(T, rho, work, m, sigma, epsilon, kij)
        work[k] = x0 + h
        fp1 = _ares_raw(T, rho, work, m, sigma, epsilon, kij)
        work[k] = x0 - h
        fm1 = _ares_raw(T, rho, work, m, sigma, epsilon, kij)
        work[k] = x0 - 2.0 * h
        fm2 = _ares_raw(T, rho, work, m, sigma, epsilon, kij)
        work[k] = x0

        result[k] =
            (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0 * h)
    end
    return result
end

function _weighted_sum(a, b)
    length(a) == length(b) ||
        throw(DimensionMismatch("vectors have different lengths"))
    value = 0.0
    for i in eachindex(a, b)
        value += a[i] * b[i]
    end
    return value
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, ares, Z)
    if !(isfinite(ares) && isfinite(Z) && Z > 0.0)
        return fill(NaN, length(x))
    end

    partials =
        _composition_partials(T, rho, x, m, sigma, epsilon, kij)
    correction = _weighted_sum(x, partials)
    lnZ = log(Z)
    result = Vector{Float64}(undef, length(x))

    for k in eachindex(x)
        result[k] =
            ares + (Z - 1.0) + partials[k] - correction - lnZ
    end
    return result
end

function _eta_density_scale(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    s3 = 0.0
    for i in eachindex(x)
        s3 += x[i] * m[i] * d[i]^3
    end
    return (pi / 6.0) * (N_A / 1.0e30) * s3
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    scale = _eta_density_scale(T, x, m, sigma, epsilon)
    (!isfinite(scale) || scale <= 0.0) && return Float64[]

    etas = Float64[]
    for k in 0:120
        push!(etas, 10.0^(-12.0 + 10.0 * k / 120.0))
    end
    for k in 1:750
        push!(
            etas,
            0.01 + (ETA_SCAN_LIMIT - 0.01) * k / 750.0,
        )
    end

    roots = Float64[]
    previous_rho = etas[1] / scale
    previous_Z =
        _thermo(T, previous_rho, x, m, sigma, epsilon, kij)[2]
    previous_f = previous_Z * R * T * previous_rho - P

    for q in 2:length(etas)
        rho = etas[q] / scale
        Z = _thermo(T, rho, x, m, sigma, epsilon, kij)[2]
        f = Z * R * T * rho - P

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif previous_f == 0.0
                push!(roots, previous_rho)
            elseif signbit(previous_f) != signbit(f)
                lo = previous_rho
                hi = rho
                flo = previous_f

                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    zmid =
                        _thermo(T, mid, x, m, sigma, epsilon, kij)[2]
                    fmid = zmid * R * T * mid - P
                    if !isfinite(fmid)
                        hi = mid
                        continue
                    end
                    if abs(fmid) <= max(1.0e-10 * P, 1.0e-6)
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(flo) != signbit(fmid)
                        hi = mid
                    else
                        lo = mid
                        flo = fmid
                    end
                end
                push!(roots, 0.5 * (lo + hi))
            end
        end

        previous_rho = rho
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
           1.0e-7 * max(root, 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        rho = first(roots)
    elseif phase == "liquid"
        rho = last(roots)
    else
        rho = roots[1]
        best_score = Inf
        for candidate in roots
            ares, Z, _, _ =
                _thermo(T, candidate, x, m, sigma, epsilon, kij)
            score = log(candidate) + ares + Z
            if isfinite(score) && score < best_score
                best_score = score
                rho = candidate
            end
        end
    end

    ares, Z, _, _ =
        _thermo(T, rho, x, m, sigma, epsilon, kij)
    pcalc = Z * R * T * rho
    ok =
        isfinite(ares) &&
        isfinite(pcalc) &&
        abs(pcalc - P) <= max(2.0e-8 * P, 2.0e-4)
    return rho, ok
end

function _phase_core(T, P, x, m, sigma, epsilon, kij, phase)
    rho, ok =
        _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    if !ok
        return (
            rho=NaN,
            ares=NaN,
            Z=NaN,
            lnphi=fill(NaN, length(x)),
            ok=false,
        )
    end

    ares, Z, _, _ =
        _thermo(T, rho, x, m, sigma, epsilon, kij)
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij, ares, Z)
    ok =
        all(isfinite, lp) &&
        isfinite(ares) &&
        isfinite(Z) &&
        Z > 0.0

    return (rho=rho, ares=ares, Z=Z, lnphi=lp, ok=ok)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-4 * T)
    fp2 = _ares_raw(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_raw(T + h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_raw(T - h, rho, x, m, sigma, epsilon, kij)
    fm2 = _ares_raw(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    return (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) /
           (12.0 * h)
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)
    T, xv, mv, sv, ev, kv, _ =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(
            rho,
            "molar density must be finite and nonnegative",
        ))

    if rho == 0.0
        return (
            P_Pa=0.0,
            Z=1.0,
            Ares_J_mol=0.0,
            converged=true,
        )
    end

    ares, Z, eta, _ =
        _thermo(T, rho, xv, mv, sv, ev, kv)
    ok =
        isfinite(ares) &&
        isfinite(Z) &&
        0.0 < eta < ETA_LIMIT

    if !ok
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false,
        )
    end

    return (
        P_Pa=Z * R * T * rho,
        Z=Z,
        Ares_J_mol=R * T * ares,
        converged=true,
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
    phase,
)
    T, xv, mv, sv, ev, kv, masses =
        _prepare(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij;
            masses=molar_mass_g_mol,
        )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(P, "pressure must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\"",
        ))

    core =
        _phase_core(T, P, xv, mv, sv, ev, kv, phase_name)

    if !core.ok
        return (
            rho_mol_m3=NaN,
            molar_density_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            phi=fill(NaN, length(xv)),
            lnphi=fill(NaN, length(xv)),
            converged=false,
        )
    end

    dadT =
        _temperature_derivative(
            T,
            core.rho,
            xv,
            mv,
            sv,
            ev,
            kv,
        )

    hres = R * T * (-T * dadT + core.Z - 1.0)
    sres = R * (-T * dadT - core.ares + log(core.Z))
    mean_mass_kg_mol = _weighted_sum(xv, masses) / 1000.0
    mass_density = core.rho * mean_mass_kg_mol

    ok =
        isfinite(dadT) &&
        isfinite(hres) &&
        isfinite(sres) &&
        all(isfinite, core.lnphi)

    return (
        rho_mol_m3=core.rho,
        molar_density_mol_m3=core.rho,
        rho_mass_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=core.Z,
        Ares_J_mol=R * T * core.ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=exp.(core.lnphi),
        lnphi=core.lnphi,
        converged=ok,
    )
end

function _bubble_trial(
    logP,
    T,
    x,
    m,
    sigma,
    epsilon,
    kij,
    initial_y,
)
    P = exp(logP)
    liquid =
        _phase_core(T, P, x, m, sigma, epsilon, kij, "liquid")

    if !liquid.ok
        return (
            ok=false,
            f=NaN,
            P=P,
            y=copy(initial_y),
            rhoL=NaN,
            rhoV=NaN,
        )
    end

    y = copy(initial_y)
    y ./= sum(y)
    converged = false

    for _ in 1:70
        vapor =
            _phase_core(T, P, y, m, sigma, epsilon, kij, "vapor")
        if !vapor.ok
            return (
                ok=false,
                f=NaN,
                P=P,
                y=y,
                rhoL=liquid.rho,
                rhoV=NaN,
            )
        end

        raw = similar(y)
        total = 0.0
        for i in eachindex(y)
            lnK =
                clamp(
                    liquid.lnphi[i] - vapor.lnphi[i],
                    -80.0,
                    80.0,
                )
            raw[i] = x[i] * exp(lnK)
            total += raw[i]
        end

        if !(isfinite(total) && total > 0.0)
            return (
                ok=false,
                f=NaN,
                P=P,
                y=y,
                rhoL=liquid.rho,
                rhoV=vapor.rho,
            )
        end

        target = raw ./ total
        change = maximum(abs.(target .- y))
        if change < 2.0e-10
            y = target
            converged = true
            break
        end

        y .= 0.35 .* y .+ 0.65 .* target
        y ./= sum(y)
    end

    if !converged
        return (
            ok=false,
            f=NaN,
            P=P,
            y=y,
            rhoL=liquid.rho,
            rhoV=NaN,
        )
    end

    vapor =
        _phase_core(T, P, y, m, sigma, epsilon, kij, "vapor")
    if !vapor.ok
        return (
            ok=false,
            f=NaN,
            P=P,
            y=y,
            rhoL=liquid.rho,
            rhoV=NaN,
        )
    end

    total = 0.0
    for i in eachindex(y)
        lnK =
            clamp(
                liquid.lnphi[i] - vapor.lnphi[i],
                -80.0,
                80.0,
            )
        total += x[i] * exp(lnK)
    end

    separated = liquid.rho > vapor.rho * 1.0001
    ok = separated && isfinite(total) && total > 0.0

    return (
        ok=ok,
        f=ok ? log(total) : NaN,
        P=P,
        y=y,
        rhoL=liquid.rho,
        rhoV=vapor.rho,
    )
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, xv, mv, sv, ev, kv, _ =
        _prepare(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij;
            masses=molar_mass_g_mol,
        )

    length(xv) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components",
        ))

    logP_min = log(0.1)
    logP_max = log(2.0e9)
    previous = nothing
    best = nothing
    bracket = nothing
    yseed = copy(xv)

    for q in 0:72
        lp =
            logP_min +
            (logP_max - logP_min) * q / 72.0
        trial =
            _bubble_trial(
                lp,
                T,
                xv,
                mv,
                sv,
                ev,
                kv,
                yseed,
            )

        if trial.ok
            yseed = trial.y
            if best === nothing || abs(trial.f) < abs(best.f)
                best = (logP=lp, trial=trial, f=trial.f)
            end

            if abs(trial.f) < 1.0e-9
                return (
                    P_Pa=trial.P,
                    y_vapor=trial.y ./ sum(trial.y),
                    rho_liquid_mol_m3=trial.rhoL,
                    rho_vapor_mol_m3=trial.rhoV,
                    converged=true,
                )
            end

            if previous !== nothing &&
               signbit(previous.f) != signbit(trial.f)
                bracket =
                    (previous.logP, lp, previous.f, trial.f)
                break
            end
            previous = (logP=lp, f=trial.f, y=trial.y)
        else
            previous = nothing
            yseed = copy(xv)
        end
    end

    if bracket === nothing
        if best !== nothing && abs(best.f) < 1.0e-7
            trial = best.trial
            return (
                P_Pa=trial.P,
                y_vapor=trial.y ./ sum(trial.y),
                rho_liquid_mol_m3=trial.rhoL,
                rho_vapor_mol_m3=trial.rhoV,
                converged=true,
            )
        end
        return _bubble_failure()
    end

    lo, hi, flo, _ = bracket
    final_trial = nothing
    yseed = copy(xv)

    for _ in 1:70
        mid = 0.5 * (lo + hi)
        trial =
            _bubble_trial(
                mid,
                T,
                xv,
                mv,
                sv,
                ev,
                kv,
                yseed,
            )

        trial.ok || return _bubble_failure()
        final_trial = trial
        yseed = trial.y

        if abs(trial.f) < 1.0e-9 ||
           abs(hi - lo) < 1.0e-10
            break
        elseif signbit(flo) != signbit(trial.f)
            hi = mid
        else
            lo = mid
            flo = trial.f
        end
    end

    if final_trial === nothing ||
       !final_trial.ok ||
       abs(final_trial.f) > 2.0e-7
        return _bubble_failure()
    end

    return (
        P_Pa=final_trial.P,
        y_vapor=final_trial.y ./ sum(final_trial.y),
        rho_liquid_mol_m3=final_trial.rhoL,
        rho_vapor_mol_m3=final_trial.rhoV,
        converged=true,
    )
end

end