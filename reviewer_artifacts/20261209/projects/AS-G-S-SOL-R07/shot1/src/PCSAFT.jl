module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point,
       GAS_CONSTANT, AVOGADRO_CONSTANT

const GAS_CONSTANT = 8.31446261815324
const AVOGADRO_CONSTANT = 6.02214076e23
const ANGSTROM3_TO_M3 = 1.0e-30
const MAX_PACKING_FRACTION = 0.7404
const ROOT_SCAN_MAX_PACKING_FRACTION =
    MAX_PACKING_FRACTION * (1.0 - 1.0e-12)

const ACOEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEFF = [
     0.72409469413165   -0.57554980753450     0.09768831158356
     2.23827918609380    0.69950955214436    -0.25575749816100
    -4.00258494846342    3.89256733895307    -9.15585615297321
   -21.0035768148465   -17.2154716477721     20.6420759743972
    26.8556413626615   192.672264465249     -38.8044300520628
   206.551338406619   -161.826461648765      93.6267740770146
  -355.602356122080   -165.207693455561     -29.6669055851473
]

struct ModelInput
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(name, value, n::Union{Nothing,Int}=nothing)
    v = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a finite real vector"))
    end
    if n !== nothing && length(v) != n
        throw(ArgumentError("$name must have length $n"))
    end
    isempty(v) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, v) ||
        throw(ArgumentError("$name must contain only finite values"))
    return v
end

function _model(x, m, sigma_A, epsilon_K, kij; require_binary=false)
    xv = _vector("x", x)
    n = length(xv)
    require_binary && n != 2 &&
        throw(ArgumentError("bubble_point requires exactly two components"))
    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 ||
        throw(ArgumentError("mole fractions must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must be sum-normalized"))
    xv ./= sx

    mv = _vector("m", m, n)
    sv = _vector("sigma_A", sigma_A, n)
    ev = _vector("epsilon_K", epsilon_K, n)
    any(v -> v <= 0.0, mv) &&
        throw(ArgumentError("all segment numbers m must be positive"))
    any(v -> v <= 0.0, sv) &&
        throw(ArgumentError("all sigma_A values must be positive"))
    any(v -> v <= 0.0, ev) &&
        throw(ArgumentError("all epsilon_K values must be positive"))

    km = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a finite square matrix"))
    end
    size(km) == (n, n) ||
        throw(ArgumentError("kij must be an $n by $n matrix"))
    all(isfinite, km) ||
        throw(ArgumentError("kij must contain only finite values"))

    for i in 1:n
        abs(km[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(km[i, j] - km[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return ModelInput(xv, mv, sv, ev, km)
end

function _diameters(T, model::ModelInput)
    return model.sigma .*
           (1.0 .- 0.12 .* exp.(-3.0 .* model.epsilon ./ T))
end

function _mixture_terms(T, rho, model::ModelInput)
    x = model.x
    m = model.m
    sigma = model.sigma
    epsilon = model.epsilon
    kij = model.kij
    n = length(x)

    d = _diameters(T, model)
    number_density = rho * AVOGADRO_CONSTANT * ANGSTROM3_TO_M3
    prefactor = pi * number_density / 6.0

    moments = zeros(4)
    for power in 0:3
        moments[power + 1] =
            prefactor * sum(x .* m .* d.^power)
    end
    zeta0, zeta1, zeta2, eta = moments

    eta < MAX_PACKING_FRACTION ||
        throw(DomainError(
            eta,
            "packing fraction is at or above close packing"
        ))
    eta > 0.0 ||
        throw(DomainError(eta, "packing fraction must be positive"))

    mbar = sum(x .* m)
    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dab = Matrix{Float64}(undef, n, n)
    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])

        pair =
            x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += pair * reduced_energy
        order2 += pair * reduced_energy^2
    end

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)

    for i in 1:7
        a[i] =
            ACOEFF[i, 1] +
            f1 * ACOEFF[i, 2] +
            f2 * ACOEFF[i, 3]
        b[i] =
            BCOEFF[i, 1] +
            f1 * BCOEFF[i, 2] +
            f2 * BCOEFF[i, 3]
    end

    return (
        d=d,
        number_density=number_density,
        zeta0=zeta0,
        zeta1=zeta1,
        zeta2=zeta2,
        eta=eta,
        mbar=mbar,
        sigmaij=sigmaij,
        epsilonij=epsilonij,
        dab=dab,
        order1=order1,
        order2=order2,
        a=a,
        b=b
    )
end

function _c1_c2(eta, mbar)
    om = 1.0 - eta
    q = om * (2.0 - eta)

    denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (
            20.0 * eta -
            27.0 * eta^2 +
            12.0 * eta^3 -
            2.0 * eta^4
        ) / q^2

    c1 = inv(denominator)
    c2 = -c1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / q^3
    )

    return c1, c2
end

function _radial_distribution(terms)
    n = size(terms.dab, 1)
    eta = terms.eta
    zeta2 = terms.zeta2
    om = 1.0 - eta
    gij = Matrix{Float64}(undef, n, n)
    dg = Matrix{Float64}(undef, n, n)
    q2 = zeta2 / eta

    for i in 1:n, j in 1:n
        a = terms.dab[i, j] * q2
        gij[i, j] =
            1.0 / om +
            3.0 * a * eta / om^2 +
            2.0 * (a * eta)^2 / om^3
        dg[i, j] =
            1.0 / om^2 +
            3.0 * a * (1.0 + eta) / om^3 +
            a^2 * eta * (4.0 + 2.0 * eta) / om^4
    end

    return gij, dg
end

function _helmholtz_and_z(T, rho, model::ModelInput)
    terms = _mixture_terms(T, rho, model)
    x = model.x
    m = model.m
    eta = terms.eta
    om = 1.0 - eta
    z0 = terms.zeta0
    z1 = terms.zeta1
    z2 = terms.zeta2
    z3 = eta
    mbar = terms.mbar

    gij, dg = _radial_distribution(terms)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -=
            x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 0:6
        ep = eta^j
        I1 += terms.a[j + 1] * ep
        I2 += terms.b[j + 1] * ep
        d_eta_I1 += terms.a[j + 1] * (j + 1) * ep
        d_eta_I2 += terms.b[j + 1] * (j + 1) * ep
    end

    c1, c2 = _c1_c2(eta, mbar)

    adisp =
        -2.0 * pi *
        terms.number_density *
        I1 *
        terms.order1 -
        pi *
        terms.number_density *
        mbar *
        c1 *
        I2 *
        terms.order2

    ares = ahc + adisp

    zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    zhc = 0.0
    for i in eachindex(x)
        zhc +=
            x[i] *
            (1.0 - m[i]) *
            eta *
            dg[i, i] /
            gij[i, i]
    end

    zdisp =
        -2.0 * pi *
        terms.number_density *
        terms.order1 *
        d_eta_I1 -
        pi *
        terms.number_density *
        terms.order2 *
        mbar *
        (c2 * I2 * eta + c1 * d_eta_I2)

    Z = 1.0 + zhs + zhc + zdisp
    return ares, Z
end

function _pressure_raw(T, rho, model::ModelInput)
    ares, Z = _helmholtz_and_z(T, rho, model)
    P = Z * rho * GAS_CONSTANT * T
    return P, Z, ares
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
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be positive and finite"
        ))

    model = _model(x, m, sigma_A, epsilon_K, kij)
    P, Z, ares = _pressure_raw(T, rho, model)
    ok = isfinite(P) && isfinite(Z) && isfinite(ares)

    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=GAS_CONSTANT * T * ares,
        converged=ok
    )
end

function _eta_scale(T, model::ModelInput)
    d = _diameters(T, model)
    return (
        pi / 6.0 *
        AVOGADRO_CONSTANT *
        ANGSTROM3_TO_M3 *
        sum(model.x .* model.m .* d.^3)
    )
end

function _bisect_eta(
    T,
    Ptarget,
    model,
    lo,
    hi,
    flo,
    fhi
)
    left = lo
    right = hi
    fl = flo
    fr = fhi

    for _ in 1:100
        mid = 0.5 * (left + right)
        rho = mid / _eta_scale(T, model)
        fm = _pressure_raw(T, rho, model)[1] - Ptarget

        if !isfinite(fm)
            right = mid
            continue
        end

        if abs(fm) <= max(1.0e-7 * Ptarget, 1.0e-4)
            return mid
        end

        if signbit(fl) == signbit(fm)
            left = mid
            fl = fm
        else
            right = mid
            fr = fm
        end
    end

    return 0.5 * (left + right)
end

function _density_roots(T, Ptarget, model::ModelInput)
    scale = _eta_scale(T, model)
    etas = Float64[]

    append!(
        etas,
        exp.(range(
            log(1.0e-12),
            log(1.0e-3),
            length=55
        ))
    )
    append!(
        etas,
        range(
            1.0e-3,
            ROOT_SCAN_MAX_PACKING_FRACTION,
            length=260
        )
    )
    sort!(unique!(etas))

    roots = Float64[]
    previous_eta = etas[1]
    previous_f =
        _pressure_raw(T, previous_eta / scale, model)[1] -
        Ptarget

    for eta in etas[2:end]
        f = _pressure_raw(T, eta / scale, model)[1] - Ptarget

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0 || signbit(previous_f) != signbit(f)
                root_eta =
                    f == 0.0 ?
                    eta :
                    _bisect_eta(
                        T,
                        Ptarget,
                        model,
                        previous_eta,
                        eta,
                        previous_f,
                        f
                    )

                if isempty(roots) ||
                   abs(root_eta - roots[end]) > 1.0e-7
                    push!(roots, root_eta)
                end
            end
        end

        previous_eta = eta
        previous_f = f
    end

    stable = Float64[]
    for eta in roots
        delta = max(eta * 1.0e-5, 1.0e-8)
        elo = max(eta - delta, 1.0e-12)
        ehi = min(
            eta + delta,
            ROOT_SCAN_MAX_PACKING_FRACTION
        )

        plo = _pressure_raw(T, elo / scale, model)[1]
        phi = _pressure_raw(T, ehi / scale, model)[1]

        if isfinite(plo) && isfinite(phi) && phi > plo
            push!(stable, eta / scale)
        end
    end

    sort!(stable)
    return stable
end

function _select_density(T, P, model::ModelInput, phase)
    roots = _density_roots(T, P, model)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return first(roots), true
    elseif phase == "liquid"
        return last(roots), true
    end

    best_rho = roots[1]
    best_g = Inf

    for rho in roots
        ares, Z = _helmholtz_and_z(T, rho, model)
        if Z > 0.0
            gres = ares + Z - 1.0 - log(Z)
            if gres < best_g
                best_g = gres
                best_rho = rho
            end
        end
    end

    return best_rho, isfinite(best_g)
end

function _temperature_derivative(T, rho, model)
    h = max(1.0e-3, 1.0e-4 * T)
    if T <= 2.1 * h
        h = T / 5.0
    end

    fm2 = _helmholtz_and_z(T - 2.0h, rho, model)[1]
    fm1 = _helmholtz_and_z(T - h, rho, model)[1]
    fp1 = _helmholtz_and_z(T + h, rho, model)[1]
    fp2 = _helmholtz_and_z(T + 2.0h, rho, model)[1]

    return (
        fm2 -
        8.0fm1 +
        8.0fp1 -
        fp2
    ) / (12.0h)
end

function _ares_total_for_amounts(
    T,
    rho0,
    nvec,
    template::ModelInput
)
    ntotal = sum(nvec)
    ntotal > 0.0 || return NaN
    any(v -> v < 0.0, nvec) && return NaN

    xn = nvec ./ ntotal
    model = ModelInput(
        xn,
        template.m,
        template.sigma,
        template.epsilon,
        template.kij
    )
    rho = rho0 * ntotal

    return ntotal * _helmholtz_and_z(T, rho, model)[1]
end

function _chemical_potentials(T, rho, model::ModelInput)
    ncomp = length(model.x)
    mu = Vector{Float64}(undef, ncomp)
    base = copy(model.x)

    for k in 1:ncomp
        if base[k] > 4.0e-5
            h = min(1.0e-5, base[k] / 4.0)

            nm2 = copy(base)
            nm2[k] -= 2.0h
            nm1 = copy(base)
            nm1[k] -= h
            np1 = copy(base)
            np1[k] += h
            np2 = copy(base)
            np2[k] += 2.0h

            fm2 = _ares_total_for_amounts(
                T, rho, nm2, model
            )
            fm1 = _ares_total_for_amounts(
                T, rho, nm1, model
            )
            fp1 = _ares_total_for_amounts(
                T, rho, np1, model
            )
            fp2 = _ares_total_for_amounts(
                T, rho, np2, model
            )

            mu[k] = (
                fm2 -
                8.0fm1 +
                8.0fp1 -
                fp2
            ) / (12.0h)
        else
            h = 1.0e-6
            f0 = _ares_total_for_amounts(
                T, rho, base, model
            )
            values = Vector{Float64}(undef, 4)

            for j in 1:4
                np = copy(base)
                np[k] += j * h
                values[j] = _ares_total_for_amounts(
                    T, rho, np, model
                )
            end

            mu[k] = (
                -25.0f0 +
                48.0values[1] -
                36.0values[2] +
                16.0values[3] -
                3.0values[4]
            ) / (12.0h)
        end
    end

    return mu
end

function _lnphi(T, rho, model::ModelInput)
    _, Z = _helmholtz_and_z(T, rho, model)
    Z > 0.0 ||
        return fill(NaN, length(model.x))

    return _chemical_potentials(T, rho, model) .- log(Z)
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
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    model = _model(x, m, sigma_A, epsilon_K, kij)
    molar_mass = _vector(
        "molar_mass_g_mol",
        molar_mass_g_mol,
        length(model.x)
    )
    any(v -> v <= 0.0, molar_mass) &&
        throw(ArgumentError(
            "all molar masses must be positive"
        ))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    rho, density_ok =
        _select_density(T, P, model, phase_name)
    density_ok ||
        return _failed_state(length(model.x))

    ares, Z = _helmholtz_and_z(T, rho, model)
    dadt = _temperature_derivative(T, rho, model)

    Ares = GAS_CONSTANT * T * ares
    Hres =
        GAS_CONSTANT *
        T *
        (-T * dadt + Z - 1.0)
    Sres =
        -GAS_CONSTANT *
        (ares + T * dadt)

    lnphi = _lnphi(T, rho, model)
    phi = exp.(lnphi)
    mass_density =
        rho *
        sum(model.x .* molar_mass) /
        1000.0

    ok =
        all(isfinite, (
            rho,
            Z,
            Ares,
            Hres,
            Sres,
            mass_density
        )) &&
        all(isfinite, lnphi) &&
        Z > 0.0

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function _phase_lnphi(T, P, model, phase)
    rho, ok = _select_density(T, P, model, phase)
    ok ||
        return fill(NaN, length(model.x)), NaN, false

    lnphi = _lnphi(T, rho, model)
    return lnphi, rho, all(isfinite, lnphi)
end

function _bubble_residual(
    T,
    P,
    liquid_model,
    y_initial
)
    lnphi_l, rho_l, ok_l =
        _phase_lnphi(T, P, liquid_model, "liquid")
    ok_l ||
        return NaN, fill(NaN, 2), NaN, NaN, false

    y = copy(y_initial)
    y ./= sum(y)
    rho_v = NaN
    converged_y = false

    for _ in 1:60
        vapor_model = ModelInput(
            y,
            liquid_model.m,
            liquid_model.sigma,
            liquid_model.epsilon,
            liquid_model.kij
        )
        lnphi_v, rho_v, ok_v =
            _phase_lnphi(T, P, vapor_model, "vapor")
        ok_v ||
            return NaN, y, rho_l, NaN, false

        logK = clamp.(
            lnphi_l .- lnphi_v,
            -100.0,
            100.0
        )
        yn = liquid_model.x .* exp.(logK)
        total = sum(yn)

        isfinite(total) && total > 0.0 ||
            return NaN, y, rho_l, rho_v, false
        yn ./= total

        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            converged_y = true
            break
        end

        y .= 0.5 .* y .+ 0.5 .* yn
        y ./= sum(y)
    end

    converged_y ||
        return NaN, y, rho_l, rho_v, false

    vapor_model = ModelInput(
        y,
        liquid_model.m,
        liquid_model.sigma,
        liquid_model.epsilon,
        liquid_model.kij
    )
    lnphi_v, rho_v, ok_v =
        _phase_lnphi(T, P, vapor_model, "vapor")
    ok_v ||
        return NaN, y, rho_l, rho_v, false

    rho_l > 1.02 * rho_v ||
        return NaN, y, rho_l, rho_v, false

    logK = clamp.(
        lnphi_l .- lnphi_v,
        -100.0,
        100.0
    )
    summation =
        sum(liquid_model.x .* exp.(logK))
    residual = log(summation)

    return (
        residual,
        y,
        rho_l,
        rho_v,
        isfinite(residual)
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
        throw(ArgumentError("T_K must be positive and finite"))

    model = _model(
        x_liquid,
        m,
        sigma_A,
        epsilon_K,
        kij;
        require_binary=true
    )

    masses = _vector(
        "molar_mass_g_mol",
        molar_mass_g_mol,
        2
    )
    any(v -> v <= 0.0, masses) &&
        throw(ArgumentError(
            "all molar masses must be positive"
        ))
    all(v -> v > 0.0, model.x) ||
        throw(ArgumentError(
            "binary bubble-point mole fractions must both be positive"
        ))

    pressures =
        exp.(range(log(100.0), log(1.0e9), length=90))
    previous = nothing
    bracket = nothing

    for P in pressures
        residual, y, rho_l, rho_v, ok =
            _bubble_residual(
                T,
                P,
                model,
                model.x
            )

        if ok
            current = (
                P=P,
                residual=residual,
                y=y,
                rho_l=rho_l,
                rho_v=rho_v
            )

            if abs(residual) < 1.0e-8
                return (
                    P_Pa=P,
                    y_vapor=y ./ sum(y),
                    rho_liquid_mol_m3=rho_l,
                    rho_vapor_mol_m3=rho_v,
                    converged=true
                )
            end

            if previous !== nothing &&
               signbit(previous.residual) !=
               signbit(current.residual)
                bracket = (previous, current)
                break
            end

            previous = current
        else
            previous = nothing
        end
    end

    bracket === nothing &&
        return _failed_bubble()

    left, right = bracket
    if left.P > right.P
        left, right = right, left
    end

    best =
        abs(left.residual) < abs(right.residual) ?
        left :
        right

    for _ in 1:70
        Pmid = sqrt(left.P * right.P)
        yguess = best.y

        residual, y, rho_l, rho_v, ok =
            _bubble_residual(
                T,
                Pmid,
                model,
                yguess
            )

        if !ok
            Pmid = 0.5 * (left.P + right.P)
            residual, y, rho_l, rho_v, ok =
                _bubble_residual(
                    T,
                    Pmid,
                    model,
                    model.x
                )
            ok || return _failed_bubble()
        end

        current = (
            P=Pmid,
            residual=residual,
            y=y,
            rho_l=rho_l,
            rho_v=rho_v
        )

        if abs(residual) < abs(best.residual)
            best = current
        end

        if abs(residual) < 1.0e-9 ||
           abs(log(right.P / left.P)) < 1.0e-10
            best = current
            break
        end

        if signbit(left.residual) ==
           signbit(residual)
            left = current
        else
            right = current
        end
    end

    success =
        isfinite(best.P) &&
        abs(best.residual) < 1.0e-6 &&
        best.rho_l > best.rho_v

    return (
        P_Pa=best.P,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.rho_l,
        rho_vapor_mol_m3=best.rho_v,
        converged=success
    )
end

end