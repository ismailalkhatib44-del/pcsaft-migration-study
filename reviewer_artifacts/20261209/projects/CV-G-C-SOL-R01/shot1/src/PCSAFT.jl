module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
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
      0.72409469413165    -0.57554980753450     0.09768831158356
      2.23827918609380     0.69950955214436    -0.25575749816100
     -4.00258494846342     3.89256733895307    -9.15585615297321
    -21.0035768148465    -17.2154716477721     20.6420759743972
     26.8556413626615    192.672264465249     -38.8044300520629
    206.551338406619    -161.826461648765      93.6267740770146
   -355.602356119079    -165.207693455561     -29.6669055851473
]

function _vector(values, name::AbstractString)
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _validate_inputs(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _vector(x, "composition")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal length"))
    all(v -> v > 0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("mole fractions cannot be negative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    K = Float64.(Matrix(kij))
    all(isfinite, K) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(K .- transpose(K))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(K[i, i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return xv, mv, sv, ev, K
end

function _parameters(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T))
    end

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            (1 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    mbar = sum(x .* m)
    z0t = (pi / 6) * sum(x .* m)
    z1t = (pi / 6) * sum(x .* m .* d)
    z2t = (pi / 6) * sum(x .* m .* d.^2)
    z3t = (pi / 6) * sum(x .* m .* d.^3)

    apar = Vector{Float64}(undef, 7)
    bpar = Vector{Float64}(undef, 7)
    f1 = 1 - 1 / mbar
    f2 = f1 * (1 - 2 / mbar)
    for q in 1:7
        apar[q] =
            ACOEF[q, 1] + f1 * ACOEF[q, 2] + f2 * ACOEF[q, 3]
        bpar[q] =
            BCOEF[q, 1] + f1 * BCOEF[q, 2] + f2 * BCOEF[q, 3]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        common =
            x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        ured = epsilonij[i, j] / T
        order1 += common * ured
        order2 += common * ured^2
    end

    return (
        T=T,
        x=x,
        m=m,
        sigma=sigma,
        epsilon=epsilon,
        kij=kij,
        d=d,
        sigmaij=sigmaij,
        epsilonij=epsilonij,
        dij=dij,
        mbar=mbar,
        z0t=z0t,
        z1t=z1t,
        z2t=z2t,
        z3t=z3t,
        apar=apar,
        bpar=bpar,
        order1=order1,
        order2=order2
    )
end

function _eos_eta(eta, p)
    0 < eta < 1 ||
        return (
            rho_num=NaN,
            rho_mol=NaN,
            ares=NaN,
            Z=NaN,
            P=NaN
        )

    rho = eta / p.z3t
    z0 = p.z0t * rho
    z1 = p.z1t * rho
    z2 = p.z2t * rho
    z3 = eta
    s = 1 - eta

    n = length(p.x)
    gij = Matrix{Float64}(undef, n, n)
    dg = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        dij = p.dij[i, j]
        gij[i, j] =
            1 / s +
            3 * dij * z2 / s^2 +
            2 * (dij * z2)^2 / s^3
        dg[i, j] =
            1 / s^2 +
            3 * dij * z2 * (1 + eta) / (eta * s^3) +
            (dij * z2 / s^2)^2 * (4 + 2eta) / eta
    end

    fhs = p.mbar * (
        3 * z1 * z2 / s +
        z2^3 / (z3 * s^2) +
        (z2^3 / z3^2 - z0) * log(s)
    ) / z0

    fhc = 0.0
    for i in 1:n
        fhc += p.x[i] * (1 - p.m[i]) * log(gij[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for q in 0:6
        ep = eta^q
        I1 += p.apar[q + 1] * ep
        I2 += p.bpar[q + 1] * ep
        d_eta_I1 += p.apar[q + 1] * (q + 1) * ep
        d_eta_I2 += p.bpar[q + 1] * (q + 1) * ep
    end

    cden =
        1 +
        p.mbar * (8eta - 2eta^2) / s^4 +
        (1 - p.mbar) *
        (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
        (s * (2 - eta))^2
    C1 = 1 / cden
    C2 = -C1^2 * (
        p.mbar * (-4eta^2 + 20eta + 8) / s^5 +
        (1 - p.mbar) *
        (2eta^3 + 12eta^2 - 48eta + 40) /
        (s * (2 - eta))^3
    )

    fdsp =
        -2pi * rho * I1 * p.order1 -
        pi * rho * C1 * p.mbar * I2 * p.order2
    ares = fhs + fhc + fdsp

    zhs = p.mbar * (
        eta / s +
        3 * z1 * z2 / (z0 * s^2) +
        z2^3 * (3 - eta) / (z0 * s^3)
    )

    zhc = 0.0
    for i in 1:n
        zhc +=
            p.x[i] * (1 - p.m[i]) *
            eta * dg[i, i] / gij[i, i]
    end

    zdsp =
        -2pi * rho * d_eta_I1 * p.order1 -
        pi * rho * p.order2 * p.mbar *
        (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1 + zhs + zhc + zdsp
    rho_mol = rho / (N_A * 1e-30)
    pressure = Z * rho_mol * R * p.T

    return (
        rho_num=rho,
        rho_mol=rho_mol,
        ares=ares,
        Z=Z,
        P=pressure
    )
end

function _at_density(T, rho_mol, x, m, sigma, epsilon, kij)
    p = _parameters(T, x, m, sigma, epsilon, kij)
    rho_num = rho_mol * N_A * 1e-30
    eta = rho_num * p.z3t
    if !(0 < eta < ETA_MAX)
        return (
            rho_num=rho_num,
            rho_mol=rho_mol,
            ares=NaN,
            Z=NaN,
            P=NaN,
            eta=eta,
            parameters=p
        )
    end
    e = _eos_eta(eta, p)
    return merge(e, (eta=eta, parameters=p))
end

function _eta_grid()
    low = [
        10.0^u
        for u in range(-12.0, log10(0.01), length=180)
    ]
    high = collect(range(0.0102, ETA_MAX, length=420))
    return vcat(low, high)
end

function _bisect_eta(target, p, a, b, fa, fb)
    left, right = a, b
    fl, fr = fa, fb
    for _ in 1:100
        mid = 0.5 * (left + right)
        fm = _eos_eta(mid, p).P - target
        if !isfinite(fm)
            right = mid
            continue
        end
        if abs(fm) <= max(1e-5, 1e-11 * target) ||
           (right - left) <= 2e-13 * max(mid, 1e-8)
            return mid
        end
        if (fl <= 0 && fm >= 0) || (fl >= 0 && fm <= 0)
            right, fr = mid, fm
        else
            left, fl = mid, fm
        end
    end
    return 0.5 * (left + right)
end

function _density_roots(target, p)
    roots = Float64[]
    grid = _eta_grid()

    prev_eta = grid[1]
    prev_f = _eos_eta(prev_eta, p).P - target
    for k in 2:length(grid)
        eta = grid[k]
        f = _eos_eta(eta, p).P - target

        if isfinite(prev_f) && isfinite(f)
            if f == 0
                push!(roots, eta)
            elseif (prev_f < 0 && f > 0) ||
                   (prev_f > 0 && f < 0)
                push!(
                    roots,
                    _bisect_eta(
                        target,
                        p,
                        prev_eta,
                        eta,
                        prev_f,
                        f
                    )
                )
            end
        end
        prev_eta, prev_f = eta, f
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) >
           1e-8 * max(r, 1e-6)
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

_gres(e) = e.ares + (e.Z - 1) - log(e.Z)

function _select_root(roots, p, phase)
    isempty(roots) && return nothing
    if phase == "vapor"
        return roots[1]
    elseif phase == "liquid"
        return roots[end]
    end

    values = Float64[]
    for eta in roots
        e = _eos_eta(eta, p)
        push!(values, e.Z > 0 ? _gres(e) : Inf)
    end
    return roots[argmin(values)]
end

function _ares_temperature_derivative(
    T,
    rho_mol,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    h = max(1e-3, 1e-4 * T)
    if T - h <= 0
        h = 0.25T
    end
    ap = _at_density(
        T + h,
        rho_mol,
        x,
        m,
        sigma,
        epsilon,
        kij
    ).ares
    am = _at_density(
        T - h,
        rho_mol,
        x,
        m,
        sigma,
        epsilon,
        kij
    ).ares
    return (ap - am) / (2h)
end

function _chemical_potentials(
    T,
    rho_mol,
    x,
    m,
    sigma,
    epsilon,
    kij,
    ares
)
    ncomp = length(x)
    mu = Vector{Float64}(undef, ncomp)
    h = 2e-6

    for k in 1:ncomp
        if x[k] > 2h
            np = copy(x)
            nm = copy(x)
            np[k] += h
            nm[k] -= h
            Np = 1 + h
            Nm = 1 - h
            xp = np ./ Np
            xm = nm ./ Nm
            ap = _at_density(
                T,
                rho_mol * Np,
                xp,
                m,
                sigma,
                epsilon,
                kij
            ).ares
            am = _at_density(
                T,
                rho_mol * Nm,
                xm,
                m,
                sigma,
                epsilon,
                kij
            ).ares
            mu[k] = (Np * ap - Nm * am) / (2h)
        else
            n1 = copy(x)
            n2 = copy(x)
            n1[k] += h
            n2[k] += 2h
            N1 = 1 + h
            N2 = 1 + 2h
            a1 = _at_density(
                T,
                rho_mol * N1,
                n1 ./ N1,
                m,
                sigma,
                epsilon,
                kij
            ).ares
            a2 = _at_density(
                T,
                rho_mol * N2,
                n2 ./ N2,
                m,
                sigma,
                epsilon,
                kij
            ).ares
            mu[k] =
                (-3ares + 4N1 * a1 - N2 * a2) / (2h)
        end
    end
    return mu
end

function _failed_state(n)
    mass = NaN
    return (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        rho_mass_kg_m3=mass,
        mass_density_kg_m3=mass,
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
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(
            ArgumentError(
                "rho_mol_m3 must be finite and positive"
            )
        )
    xv, mv, sv, ev, K = _validate_inputs(
        T_K,
        x,
        m,
        sigma_A,
        epsilon_K,
        kij
    )
    e = _at_density(
        Float64(T_K),
        Float64(rho_mol_m3),
        xv,
        mv,
        sv,
        ev,
        K
    )
    ok =
        isfinite(e.P) &&
        isfinite(e.Z) &&
        e.Z > 0 &&
        isfinite(e.ares) &&
        e.eta < ETA_MAX
    return (
        P_Pa=e.P,
        Z=e.Z,
        Ares_J_mol=R * Float64(T_K) * e.ares,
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
        throw(
            ArgumentError(
                "P_Pa must be finite and positive"
            )
        )
    phase_string = lowercase(String(phase))
    phase_string in ("stable", "vapor", "liquid") ||
        throw(
            ArgumentError(
                "phase must be stable, vapor, or liquid"
            )
        )

    xv, mv, sv, ev, K = _validate_inputs(
        T_K,
        x,
        m,
        sigma_A,
        epsilon_K,
        kij
    )
    masses = _vector(
        molar_mass_g_mol,
        "molar_mass_g_mol"
    )
    length(masses) == length(xv) ||
        throw(
            DimensionMismatch(
                "molar_mass_g_mol must match composition"
            )
        )
    all(v -> v > 0, masses) ||
        throw(
            ArgumentError(
                "all molar masses must be positive"
            )
        )

    T = Float64(T_K)
    target = Float64(P_Pa)
    pars = _parameters(T, xv, mv, sv, ev, K)
    roots = _density_roots(target, pars)
    eta = _select_root(roots, pars, phase_string)
    eta === nothing &&
        return _failed_state(length(xv))

    e = _eos_eta(eta, pars)
    residual = abs(e.P - target) / target
    if !(
        isfinite(e.Z) &&
        e.Z > 0 &&
        isfinite(e.ares)
    )
        return _failed_state(length(xv))
    end

    da_dT = _ares_temperature_derivative(
        T,
        e.rho_mol,
        xv,
        mv,
        sv,
        ev,
        K
    )
    if !isfinite(da_dT)
        return _failed_state(length(xv))
    end

    Hres = R * T * (-T * da_dT + e.Z - 1)
    Sres = R * (-T * da_dT - e.ares + log(e.Z))
    mu_res = _chemical_potentials(
        T,
        e.rho_mol,
        xv,
        mv,
        sv,
        ev,
        K,
        e.ares
    )
    lnphi = mu_res .- log(e.Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    rho_mass =
        e.rho_mol * sum(xv .* masses) / 1000

    ok =
        residual <= 2e-7 &&
        all(isfinite, lnphi) &&
        isfinite(Hres) &&
        isfinite(Sres)

    return (
        rho_mol_m3=e.rho_mol,
        molar_density_mol_m3=e.rho_mol,
        rho_mass_kg_m3=rho_mass,
        mass_density_kg_m3=rho_mass,
        Z=e.Z,
        Ares_J_mol=R * T * e.ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function _phase_data(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    phase
)
    pars = _parameters(
        T,
        x,
        m,
        sigma,
        epsilon,
        kij
    )
    roots = _density_roots(P, pars)
    eta =
        phase == :liquid ?
        (isempty(roots) ? nothing : roots[end]) :
        (isempty(roots) ? nothing : roots[1])
    eta === nothing && return nothing

    e = _eos_eta(eta, pars)
    isfinite(e.Z) && e.Z > 0 || return nothing
    mu = _chemical_potentials(
        T,
        e.rho_mol,
        x,
        m,
        sigma,
        epsilon,
        kij,
        e.ares
    )
    lnphi = mu .- log(e.Z)
    all(isfinite, lnphi) || return nothing
    return (
        rho=e.rho_mol,
        lnphi=lnphi,
        roots=length(roots)
    )
end

function _pure_saturation(T, mi, si, ei)
    x = [1.0]
    m = [mi]
    sigma = [si]
    epsilon = [ei]
    kij = zeros(1, 1)
    pars = _parameters(
        T,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    previous = nothing
    pressures = [
        10.0^u
        for u in range(2.0, 8.5, length=90)
    ]
    for P in pressures
        roots = _density_roots(P, pars)
        if length(roots) >= 2
            vapor = _eos_eta(roots[1], pars)
            liquid = _eos_eta(roots[end], pars)
            if vapor.Z > 0 && liquid.Z > 0
                f = _gres(liquid) - _gres(vapor)
                if previous !== nothing
                    P0, f0 = previous
                    if f == 0 ||
                       (f0 < 0 && f > 0) ||
                       (f0 > 0 && f < 0)
                        lo, hi = P0, P
                        flo = f0
                        for _ in 1:65
                            mid = sqrt(lo * hi)
                            rmid =
                                _density_roots(mid, pars)
                            length(rmid) >= 2 ||
                                break
                            ev =
                                _eos_eta(rmid[1], pars)
                            el =
                                _eos_eta(rmid[end], pars)
                            fm = _gres(el) - _gres(ev)
                            if abs(fm) < 2e-9
                                return mid
                            end
                            if (flo <= 0 && fm >= 0) ||
                               (flo >= 0 && fm <= 0)
                                hi = mid
                            else
                                lo, flo = mid, fm
                            end
                        end
                        return sqrt(lo * hi)
                    end
                end
                previous = (P, f)
            end
        end
    end
    return NaN
end

function _failed_bubble(n)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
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
    xv, mv, sv, ev, K = _validate_inputs(
        T_K,
        x_liquid,
        m,
        sigma_A,
        epsilon_K,
        kij
    )
    length(xv) == 2 ||
        throw(
            ArgumentError(
                "bubble_point requires exactly two components"
            )
        )
    masses = _vector(
        molar_mass_g_mol,
        "molar_mass_g_mol"
    )
    length(masses) == 2 ||
        throw(
            DimensionMismatch(
                "molar_mass_g_mol must have length two"
            )
        )
    all(v -> v > 0, masses) ||
        throw(
            ArgumentError(
                "all molar masses must be positive"
            )
        )

    T = Float64(T_K)
    psat = [
        _pure_saturation(
            T,
            mv[i],
            sv[i],
            ev[i]
        )
        for i in 1:2
    ]

    if all(isfinite, psat)
        P = sum(xv .* psat)
        y = xv .* psat
        y ./= sum(y)
    else
        P = 1.0e5
        volatility = exp.(-ev ./ T)
        y = xv .* volatility
        if sum(y) <= 0
            y = copy(xv)
        else
            y ./= sum(y)
        end
    end

    P = clamp(P, 100.0, 3.0e9)
    liquid = nothing
    vapor = nothing
    converged = false

    for _ in 1:120
        liquid = _phase_data(
            T,
            P,
            xv,
            mv,
            sv,
            ev,
            K,
            :liquid
        )
        vapor = _phase_data(
            T,
            P,
            y,
            mv,
            sv,
            ev,
            K,
            :vapor
        )

        if liquid === nothing || vapor === nothing
            P = clamp(P * 1.35, 100.0, 3.0e9)
            continue
        end

        logK = clamp.(
            liquid.lnphi .- vapor.lnphi,
            -80.0,
            80.0
        )
        unnormalized = xv .* exp.(logK)
        S = sum(unnormalized)
        if !(isfinite(S) && S > 0)
            break
        end

        y_target = unnormalized ./ S
        comp_error =
            maximum(abs.(y_target .- y))
        pressure_error = abs(log(S))

        if pressure_error < 2e-8 &&
           comp_error < 2e-8
            y = y_target
            converged = true
            break
        end

        logP =
            log(P) +
            0.65 * clamp(log(S), -0.7, 0.7)
        P = clamp(exp(logP), 100.0, 3.0e9)
        y = 0.45 .* y .+ 0.55 .* y_target
        y ./= sum(y)
    end

    liquid = _phase_data(
        T,
        P,
        xv,
        mv,
        sv,
        ev,
        K,
        :liquid
    )
    vapor = _phase_data(
        T,
        P,
        y,
        mv,
        sv,
        ev,
        K,
        :vapor
    )
    if liquid === nothing || vapor === nothing
        return _failed_bubble(2)
    end

    logK = clamp.(
        liquid.lnphi .- vapor.lnphi,
        -80.0,
        80.0
    )
    ycheck = xv .* exp.(logK)
    S = sum(ycheck)
    if isfinite(S) && S > 0
        ycheck ./= S
        final_error = max(
            abs(log(S)),
            maximum(abs.(ycheck .- y))
        )
        y = ycheck
        separated =
            abs(liquid.rho - vapor.rho) >
            1e-4 *
            max(liquid.rho, vapor.rho, 1.0)
        converged =
            converged &&
            final_error < 2e-6 &&
            separated
    else
        converged = false
    end

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=converged
    )
end

end