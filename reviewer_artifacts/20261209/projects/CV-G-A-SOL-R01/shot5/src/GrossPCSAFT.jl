module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74045
const ETA_UPPER = ETA_MAX - 1.0e-8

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
     0.72409469413165    -0.57554980753450     0.09768831158356
     2.23827918609380     0.69950955214436    -0.25575749816100
    -4.00258494846342     3.89256733895307    -9.15585615297321
   -21.0035768148465    -17.2154716477721     20.6420759743972
    26.8556413626615    192.672264465250     -38.8044300520629
   206.551338406619    -161.826461648765      93.6267740770146
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _asvector(value, name::AbstractString)
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name contains a non-finite value"))
    return result
end

function _validate_inputs(T, x, m, sigma, epsilon, kij)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _asvector(x, "x")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("non-associating PC-SAFT supports one or two components"))
    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(xv)
    sx > 0.0 ||
        throw(ArgumentError("mole fractions must have a positive sum"))
    xv ./= sx

    mv = _asvector(m, "m")
    sv = _asvector(sigma, "sigma_A")
    ev = _asvector(epsilon, "epsilon_K")

    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all energy parameters must be positive"))

    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end

    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij contains a non-finite value"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        if i < n
            for j in (i + 1):n
                abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                    throw(ArgumentError("kij must be symmetric"))
            end
        end
    end

    return Tf, xv, mv, sv, ev, K
end

function _parameters(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

    S0 = sum(x .* m)
    S1 = sum(x .* m .* d)
    S2 = sum(x .* m .* d.^2)
    S3 = sum(x .* m .* d.^3)
    mbar = S0

    dij = Matrix{Float64}(undef, n, n)
    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)

    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])

        weight = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += weight * reduced_energy
        order2 += weight * reduced_energy^2
    end

    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)

    a = ACOEFF[:, 1] .+
        q1 .* ACOEFF[:, 2] .+
        q2 .* ACOEFF[:, 3]

    b = BCOEFF[:, 1] .+
        q1 .* BCOEFF[:, 2] .+
        q2 .* BCOEFF[:, 3]

    eta_per_density = (pi / 6.0) * N_A * 1.0e-30 * S3

    return (
        T=T,
        x=x,
        m=m,
        sigma=sigma,
        epsilon=epsilon,
        kij=kij,
        d=d,
        S0=S0,
        S1=S1,
        S2=S2,
        S3=S3,
        mbar=mbar,
        dij=dij,
        sigmaij=sigmaij,
        epsilonij=epsilonij,
        order1=order1,
        order2=order2,
        a=a,
        b=b,
        eta_per_density=eta_per_density
    )
end

function _c1(eta, mbar)
    om = 1.0 - eta
    denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2

    return 1.0 / denominator
end

function _c2(eta, mbar, C1)
    om = 1.0 - eta
    derivative =
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3

    return -C1^2 * derivative
end

function _integrals(eta, a, b)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for degree in 0:6
        power = eta^degree
        I1 += a[degree + 1] * power
        I2 += b[degree + 1] * power
        d_eta_I1 += (degree + 1) * a[degree + 1] * power
        d_eta_I2 += (degree + 1) * b[degree + 1] * power
    end

    return I1, I2, d_eta_I1, d_eta_I2
end

function _ares(rho, p)
    rho >= 0.0 || throw(ArgumentError("density must be nonnegative"))
    rho == 0.0 && return 0.0

    rho_number = rho * N_A * 1.0e-30
    z0 = (pi / 6.0) * rho_number * p.S0
    z1 = (pi / 6.0) * rho_number * p.S1
    z2 = (pi / 6.0) * rho_number * p.S2
    eta = (pi / 6.0) * rho_number * p.S3

    0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction lies outside the fluid domain"))

    om = 1.0 - eta

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    ahc = p.mbar * ahs
    for i in eachindex(p.x)
        gii =
            1.0 / om +
            3.0 * p.dij[i, i] * z2 / om^2 +
            2.0 * (p.dij[i, i] * z2)^2 / om^3

        ahc -= p.x[i] * (p.m[i] - 1.0) * log(gii)
    end

    I1, I2, _, _ = _integrals(eta, p.a, p.b)
    C1 = _c1(eta, p.mbar)

    adisp =
        -2.0 * pi * rho_number * I1 * p.order1 -
        pi * rho_number * p.mbar * C1 * I2 * p.order2

    return ahc + adisp
end

function _eos_at_density(rho, p)
    rho >= 0.0 || throw(ArgumentError("density must be nonnegative"))

    if rho == 0.0
        return (P=0.0, Z=1.0, ares=0.0, eta=0.0)
    end

    rho_number = rho * N_A * 1.0e-30
    z0 = (pi / 6.0) * rho_number * p.S0
    z1 = (pi / 6.0) * rho_number * p.S1
    z2 = (pi / 6.0) * rho_number * p.S2
    eta = (pi / 6.0) * rho_number * p.S3

    0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction lies outside the fluid domain"))

    om = 1.0 - eta

    zhs = p.mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    zhc = 0.0
    for i in eachindex(p.x)
        q = p.dij[i, i]

        g =
            1.0 / om +
            3.0 * q * z2 / om^2 +
            2.0 * (q * z2)^2 / om^3

        dg =
            1.0 / om^2 +
            3.0 * q * z2 * (1.0 + eta) / (eta * om^3) +
            (q * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta

        zhc += p.x[i] * (1.0 - p.m[i]) * eta * dg / g
    end

    _, I2, d_eta_I1, d_eta_I2 =
        _integrals(eta, p.a, p.b)

    C1 = _c1(eta, p.mbar)
    C2 = _c2(eta, p.mbar, C1)

    zdisp =
        -2.0 * pi * rho_number * d_eta_I1 * p.order1 -
        pi * rho_number * p.order2 * p.mbar *
        (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + zhs + zhc + zdisp
    pressure = Z * rho * R * p.T

    return (
        P=pressure,
        Z=Z,
        ares=_ares(rho, p),
        eta=eta
    )
end

function _safe_pressure_residual(eta, Ptarget, p)
    if !(0.0 <= eta <= ETA_UPPER)
        return NaN
    end

    if eta == 0.0
        return -Ptarget
    end

    try
        return _eos_at_density(eta / p.eta_per_density, p).P - Ptarget
    catch error
        if error isa DomainError || error isa OverflowError
            return NaN
        end
        rethrow()
    end
end

function _bisect_density(Ptarget, p, eta_lo, eta_hi)
    flo = _safe_pressure_residual(eta_lo, Ptarget, p)
    fhi = _safe_pressure_residual(eta_hi, Ptarget, p)

    isfinite(flo) && isfinite(fhi) || return nothing
    flo <= 0.0 && fhi >= 0.0 || return nothing

    eta_mid = 0.5 * (eta_lo + eta_hi)

    for _ in 1:160
        eta_mid = 0.5 * (eta_lo + eta_hi)
        fmid = _safe_pressure_residual(eta_mid, Ptarget, p)

        isfinite(fmid) || return nothing

        if abs(fmid) <= max(1.0e-10 * Ptarget, 1.0e-5)
            return eta_mid / p.eta_per_density
        elseif fmid >= 0.0
            eta_hi = eta_mid
        else
            eta_lo = eta_mid
        end

        if abs(eta_hi - eta_lo) <=
           2.0e-15 * max(1.0, abs(eta_mid))
            break
        end
    end

    return 0.5 * (eta_lo + eta_hi) / p.eta_per_density
end

function _density_root(Ptarget, p, phase::Symbol)
    Ptarget > 0.0 || return nothing

    if phase === :vapor
        eta_lo = 0.0
        eta_ideal = Ptarget * p.eta_per_density / (R * p.T)
        eta = clamp(0.25 * eta_ideal, 1.0e-14, 0.05)

        while eta <= ETA_UPPER
            f = _safe_pressure_residual(eta, Ptarget, p)

            if isfinite(f) && f >= 0.0
                return _bisect_density(Ptarget, p, eta_lo, eta)
            end

            if isfinite(f)
                eta_lo = eta
            end

            eta_next = min(eta * 1.12 + 1.0e-15, ETA_UPPER)
            eta_next > eta || break
            eta = eta_next
        end

        return nothing

    elseif phase === :liquid
        eta = ETA_UPPER
        positive_eta = nothing

        while eta > 1.0e-14
            f = _safe_pressure_residual(eta, Ptarget, p)

            if isfinite(f)
                if f >= 0.0
                    positive_eta = eta
                elseif positive_eta !== nothing
                    return _bisect_density(Ptarget, p, eta, positive_eta)
                end
            end

            eta_next = max(eta * 0.995, 1.0e-14)
            eta_next < eta || break
            eta = eta_next
        end

        return nothing
    end

    throw(ArgumentError("unknown density-root selector"))
end

function _select_density(Ptarget, p, phase::AbstractString)
    if phase == "vapor"
        vapor = _density_root(Ptarget, p, :vapor)
        return vapor === nothing ?
            _density_root(Ptarget, p, :liquid) :
            vapor
    elseif phase == "liquid"
        liquid = _density_root(Ptarget, p, :liquid)
        return liquid === nothing ?
            _density_root(Ptarget, p, :vapor) :
            liquid
    elseif phase != "stable"
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    end

    vapor = _density_root(Ptarget, p, :vapor)
    liquid = _density_root(Ptarget, p, :liquid)

    vapor === nothing && liquid === nothing && return nothing
    vapor === nothing && return liquid
    liquid === nothing && return vapor

    if abs(liquid - vapor) <=
       1.0e-7 * max(1.0, liquid, vapor)
        return 0.5 * (liquid + vapor)
    end

    ev = _eos_at_density(vapor, p)
    el = _eos_at_density(liquid, p)

    gv = ev.Z > 0.0 ?
        ev.ares + ev.Z - 1.0 - log(ev.Z) :
        Inf

    gl = el.Z > 0.0 ?
        el.ares + el.Z - 1.0 - log(el.Z) :
        Inf

    return gl < gv ? liquid : vapor
end

function _lnphi(rho, p)
    base = _eos_at_density(rho, p)
    base.Z > 0.0 ||
        return fill(NaN, length(p.x))

    n = length(p.x)
    result = Vector{Float64}(undef, n)
    h = 1.0e-6

    for k in 1:n
        if p.x[k] > 2.0 * h
            nplus = copy(p.x)
            nminus = copy(p.x)
            nplus[k] += h
            nminus[k] -= h

            xplus = nplus ./ (1.0 + h)
            xminus = nminus ./ (1.0 - h)

            pp = _parameters(
                p.T,
                xplus,
                p.m,
                p.sigma,
                p.epsilon,
                p.kij
            )

            pm = _parameters(
                p.T,
                xminus,
                p.m,
                p.sigma,
                p.epsilon,
                p.kij
            )

            extensive_plus =
                (1.0 + h) *
                _ares(rho * (1.0 + h), pp)

            extensive_minus =
                (1.0 - h) *
                _ares(rho * (1.0 - h), pm)

            mures =
                (extensive_plus - extensive_minus) /
                (2.0 * h)
        else
            nplus = copy(p.x)
            nplus[k] += h
            xplus = nplus ./ (1.0 + h)

            pp = _parameters(
                p.T,
                xplus,
                p.m,
                p.sigma,
                p.epsilon,
                p.kij
            )

            extensive_plus =
                (1.0 + h) *
                _ares(rho * (1.0 + h), pp)

            mures =
                (extensive_plus - base.ares) / h
        end

        result[k] = mures - log(base.Z)
    end

    return result
end

function _temperature_derivative(rho, p)
    dt = max(1.0e-3, 1.0e-5 * p.T)
    dt = min(dt, 0.25 * p.T)

    pp = _parameters(
        p.T + dt,
        p.x,
        p.m,
        p.sigma,
        p.epsilon,
        p.kij
    )

    pm = _parameters(
        p.T - dt,
        p.x,
        p.m,
        p.sigma,
        p.epsilon,
        p.kij
    )

    return (
        _ares(rho, pp) -
        _ares(rho, pm)
    ) / (2.0 * dt)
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
    T, xv, mv, sv, ev, K =
        _validate_inputs(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError(
            "molar density must be finite and nonnegative"
        ))

    p = _parameters(T, xv, mv, sv, ev, K)
    eos = _eos_at_density(rho, p)

    return (
        P_Pa=eos.P,
        Z=eos.Z,
        Ares_J_mol=eos.ares * R * T,
        converged=
            isfinite(eos.P) &&
            isfinite(eos.Z) &&
            isfinite(eos.ares) &&
            eos.Z > 0.0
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
    T, xv, mv, sv, ev, K =
        _validate_inputs(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    Ptarget = Float64(P_Pa)
    isfinite(Ptarget) && Ptarget > 0.0 ||
        throw(ArgumentError(
            "pressure must be finite and positive"
        ))

    masses =
        _asvector(
            molar_mass_g_mol,
            "molar_mass_g_mol"
        )

    length(masses) == length(xv) ||
        throw(DimensionMismatch(
            "molar_mass_g_mol has the wrong length"
        ))

    all(v -> v > 0.0, masses) ||
        throw(ArgumentError(
            "all molar masses must be positive"
        ))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    p = _parameters(T, xv, mv, sv, ev, K)
    rho = _select_density(Ptarget, p, phase_name)

    if rho === nothing
        return (
            rho_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)),
            phi=fill(NaN, length(xv)),
            converged=false
        )
    end

    eos = _eos_at_density(rho, p)
    dadt = _temperature_derivative(rho, p)

    Ares = eos.ares * R * T
    Hres =
        (-T * dadt + eos.Z - 1.0) * R * T
    Sres =
        R * (-T * dadt - eos.ares)

    lnphi = _lnphi(rho, p)
    phi = exp.(lnphi)

    mass_density =
        rho * sum(xv .* masses) / 1000.0

    pressure_residual =
        abs(eos.P / Ptarget - 1.0)

    ok =
        pressure_residual <= 2.0e-6 &&
        eos.Z > 0.0 &&
        all(isfinite, lnphi) &&
        all(isfinite, phi) &&
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        isfinite(mass_density)

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=eos.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function _bubble_evaluation(
    Ptarget,
    yinitial,
    liquid_parameters
)
    rho_l =
        _density_root(
            Ptarget,
            liquid_parameters,
            :liquid
        )

    rho_l === nothing && return nothing

    lnphi_l =
        _lnphi(rho_l, liquid_parameters)

    all(isfinite, lnphi_l) || return nothing

    y = copy(yinitial)
    y ./= sum(y)

    rho_v = nothing
    lnphi_v = nothing

    for _ in 1:180
        vapor_parameters = _parameters(
            liquid_parameters.T,
            y,
            liquid_parameters.m,
            liquid_parameters.sigma,
            liquid_parameters.epsilon,
            liquid_parameters.kij
        )

        rho_v =
            _density_root(
                Ptarget,
                vapor_parameters,
                :vapor
            )

        rho_v === nothing && return nothing

        lnphi_v =
            _lnphi(rho_v, vapor_parameters)

        all(isfinite, lnphi_v) || return nothing

        logK = lnphi_l .- lnphi_v
        weights =
            liquid_parameters.x .*
            exp.(clamp.(logK, -600.0, 600.0))

        S = sum(weights)
        isfinite(S) && S > 0.0 || return nothing

        target = weights ./ S
        error = maximum(abs.(target .- y))

        y = 0.30 .* y .+ 0.70 .* target
        y ./= sum(y)

        error < 5.0e-12 && break
    end

    for _ in 1:5
        vapor_parameters = _parameters(
            liquid_parameters.T,
            y,
            liquid_parameters.m,
            liquid_parameters.sigma,
            liquid_parameters.epsilon,
            liquid_parameters.kij
        )

        rho_v =
            _density_root(
                Ptarget,
                vapor_parameters,
                :vapor
            )

        rho_v === nothing && return nothing

        lnphi_v =
            _lnphi(rho_v, vapor_parameters)

        all(isfinite, lnphi_v) || return nothing

        weights =
            liquid_parameters.x .* exp.(
                clamp.(
                    lnphi_l .- lnphi_v,
                    -600.0,
                    600.0
                )
            )

        S = sum(weights)
        isfinite(S) && S > 0.0 || return nothing

        ynew = weights ./ S

        if maximum(abs.(ynew .- y)) < 1.0e-12
            y = ynew
            break
        end

        y = ynew
    end

    vapor_parameters = _parameters(
        liquid_parameters.T,
        y,
        liquid_parameters.m,
        liquid_parameters.sigma,
        liquid_parameters.epsilon,
        liquid_parameters.kij
    )

    rho_v =
        _density_root(
            Ptarget,
            vapor_parameters,
            :vapor
        )

    rho_v === nothing && return nothing

    lnphi_v =
        _lnphi(rho_v, vapor_parameters)

    all(isfinite, lnphi_v) || return nothing

    weights =
        liquid_parameters.x .* exp.(
            clamp.(
                lnphi_l .- lnphi_v,
                -600.0,
                600.0
            )
        )

    S = sum(weights)
    isfinite(S) && S > 0.0 || return nothing

    y = weights ./ S

    rho_l > 1.000001 * rho_v || return nothing

    residuals =
        log.(liquid_parameters.x) .+
        lnphi_l .-
        log.(y) .-
        lnphi_v

    return (
        objective=log(S),
        y=y,
        rho_l=rho_l,
        rho_v=rho_v,
        residual=maximum(abs.(residuals))
    )
end

function _opposite_sign(a, b)
    return a == 0.0 || b == 0.0 || signbit(a) != signbit(b)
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
    T, xv, mv, sv, ev, K =
        _validate_inputs(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    length(xv) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    all(v -> v > 0.0, xv) ||
        throw(ArgumentError(
            "binary bubble compositions must be strictly positive"
        ))

    masses =
        _asvector(
            molar_mass_g_mol,
            "molar_mass_g_mol"
        )

    length(masses) == 2 ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must contain two values"
        ))

    all(v -> v > 0.0, masses) ||
        throw(ArgumentError(
            "all molar masses must be positive"
        ))

    liquid_parameters =
        _parameters(T, xv, mv, sv, ev, K)

    yguess = copy(xv)
    previous_valid = nothing
    bracket_low = nothing
    bracket_high = nothing
    pressure = 10.0

    while pressure <= 2.0e9
        current =
            _bubble_evaluation(
                pressure,
                yguess,
                liquid_parameters
            )

        if current !== nothing
            yguess = current.y

            if abs(current.objective) <= 1.0e-13
                bracket_low =
                    (P=pressure, result=current)
                bracket_high = bracket_low
                break
            end

            if previous_valid !== nothing &&
               _opposite_sign(
                   previous_valid.result.objective,
                   current.objective
               )
                bracket_low = previous_valid
                bracket_high =
                    (P=pressure, result=current)
                break
            end

            previous_valid =
                (P=pressure, result=current)
        elseif previous_valid !== nothing
            # A coarse logarithmic pressure scan can step directly from a
            # valid two-root state past the vapor-branch limit. Resolve that
            # final interval before abandoning it; the bubble objective may
            # cross zero in the narrow valid portion of the interval.
            interval_start = previous_valid
            refined_previous = previous_valid
            refined_y = copy(previous_valid.result.y)
            log_span = log(pressure / interval_start.P)

            for subdivision in 1:32
                trial_pressure =
                    interval_start.P *
                    exp(log_span * subdivision / 32.0)

                trial =
                    _bubble_evaluation(
                        trial_pressure,
                        refined_y,
                        liquid_parameters
                    )

                trial === nothing && continue

                refined_y = trial.y
                refined =
                    (P=trial_pressure, result=trial)

                if abs(trial.objective) <= 1.0e-13
                    bracket_low = refined
                    bracket_high = refined
                    break
                end

                if _opposite_sign(
                    refined_previous.result.objective,
                    trial.objective
                )
                    bracket_low = refined_previous
                    bracket_high = refined
                    break
                end

                refined_previous = refined
            end

            bracket_low !== nothing && break

            previous_valid = refined_previous
            yguess = copy(refined_previous.result.y)
        end

        pressure *= 1.20
    end

    if bracket_low === nothing ||
       bracket_high === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(xv),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    if bracket_low.P == bracket_high.P
        final_pressure = bracket_low.P
        final = bracket_low.result
    else
        positive = bracket_low
        negative = bracket_high

        if positive.result.objective < 0.0
            positive, negative = negative, positive
        end

        final_pressure =
            sqrt(positive.P * negative.P)
        final = nothing

        for _ in 1:100
            middle_pressure =
                sqrt(positive.P * negative.P)

            initial_y =
                0.5 .* (
                    positive.result.y .+
                    negative.result.y
                )

            middle =
                _bubble_evaluation(
                    middle_pressure,
                    initial_y,
                    liquid_parameters
                )

            if middle === nothing
                middle_pressure =
                    0.5 * (
                        positive.P +
                        negative.P
                    )

                middle =
                    _bubble_evaluation(
                        middle_pressure,
                        initial_y,
                        liquid_parameters
                    )

                if middle === nothing
                    break
                end
            end

            final_pressure = middle_pressure
            final = middle

            if middle.objective > 0.0
                positive =
                    (P=middle_pressure, result=middle)
            else
                negative =
                    (P=middle_pressure, result=middle)
            end

            if abs(middle.objective) < 5.0e-11 ||
               abs(
                   negative.P / positive.P - 1.0
               ) < 5.0e-11
                break
            end
        end

        if final === nothing
            if abs(positive.result.objective) <=
               abs(negative.result.objective)
                final = positive.result
                final_pressure = positive.P
            else
                final = negative.result
                final_pressure = negative.P
            end
        end
    end

    final_check =
        _bubble_evaluation(
            final_pressure,
            final.y,
            liquid_parameters
        )

    final_check !== nothing &&
        (final = final_check)

    ok =
        final !== nothing &&
        isfinite(final_pressure) &&
        all(isfinite, final.y) &&
        abs(sum(final.y) - 1.0) < 1.0e-10 &&
        abs(final.objective) < 3.0e-6 &&
        final.residual < 3.0e-5 &&
        final.rho_l > final.rho_v &&
        final.rho_v > 0.0

    return (
        P_Pa=final_pressure,
        y_vapor=final.y ./ sum(final.y),
        rho_liquid_mol_m3=final.rho_l,
        rho_vapor_mol_m3=final.rho_v,
        converged=ok
    )
end

end