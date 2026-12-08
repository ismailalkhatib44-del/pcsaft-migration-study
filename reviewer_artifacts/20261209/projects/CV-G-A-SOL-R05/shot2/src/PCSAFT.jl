module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

const A_COEFF = [
     0.91056314451539  -0.30840169182720  -0.09061483509767
     0.63612814494991   0.18605311591713   0.45278428063920
     2.68613478913903  -2.50300472586548   0.59627007280101
   -26.5473624914884   21.4197936296668   -1.72418291311787
    97.7592087835073  -65.2558853303492   -4.13021125311661
  -159.591540865600    83.3186804808856   13.7766318697211
    91.2977740839123  -33.7469229297323   -8.67284703679646
]

const B_COEFF = [
     0.72409469413165   -0.57554980753450    0.09768831158356
     2.23827918609380    0.69950955214436   -0.25575749816100
    -4.00258494846342    3.89256733895307   -9.15585615297321
   -21.0035768148465   -17.2154716477721    20.6420759743972
    26.8556413626615   192.672264465250    -38.8044300520629
   206.551338406619   -161.826461648765     93.6267740770146
  -355.602356122080   -165.207693455561    -29.6669055851473
]

function _vector(name, value, n=nothing)
    result = Float64.(collect(value))
    if n !== nothing && length(result) != n
        throw(DimensionMismatch("$name must have length $n"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _prepare(T, x_in, m_in, sigma_in, epsilon_in, kij_in;
                  molar_mass=nothing)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    x = _vector("x", x_in)
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    all(v -> v >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(x)
    sx > 0.0 ||
        throw(ArgumentError("the composition sum must be positive"))
    x ./= sx

    m = _vector("m", m_in, n)
    sigma = _vector("sigma_A", sigma_in, n)
    epsilon = _vector("epsilon_K", epsilon_in, n)

    all(v -> v > 0.0, m) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sigma) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, epsilon) ||
        throw(ArgumentError("all energy parameters must be positive"))

    size(kij_in) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    kij = Matrix{Float64}(kij_in)
    all(isfinite, kij) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kij .- transpose(kij))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kij))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    mass = nothing
    if molar_mass !== nothing
        mass = _vector("molar_mass_g_mol", molar_mass, n)
        all(v -> v > 0.0, mass) ||
            throw(ArgumentError("all molar masses must be positive"))
    end

    return T, x, m, sigma, epsilon, kij, mass
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)

    @inbounds for q in 1:7
        a[q] = A_COEFF[q, 1] +
               f1 * A_COEFF[q, 2] +
               f2 * A_COEFF[q, 3]
        b[q] = B_COEFF[q, 1] +
               f1 * B_COEFF[q, 2] +
               f2 * B_COEFF[q, 3]
    end

    return a, b
end

function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_number = rho_mol * N_A / ANGSTROM3_PER_M3
    d = _diameters(T, sigma, epsilon)
    mbar = dot(x, m)

    zeta0 = (pi / 6.0) * rho_number * sum(x .* m)
    zeta1 = (pi / 6.0) * rho_number * sum(x .* m .* d)
    zeta2 = (pi / 6.0) * rho_number * sum(x .* m .* d.^2)
    eta = (pi / 6.0) * rho_number * sum(x .* m .* d.^3)

    if !(isfinite(eta) && eta > 0.0 && eta < 1.0 && zeta0 > 0.0)
        return NaN, NaN, eta
    end

    om = 1.0 - eta
    n = length(x)

    dij = Matrix{Float64}(undef, n, n)
    gij = Matrix{Float64}(undef, n, n)
    dgij = Matrix{Float64}(undef, n, n)
    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)

    @inbounds for i in 1:n, j in 1:n
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])

        dz = dij[i, j]
        gij[i, j] =
            1.0 / om +
            3.0 * dz * zeta2 / om^2 +
            2.0 * (dz * zeta2)^2 / om^3

        dgij[i, j] =
            1.0 / om^2 +
            3.0 * dz * zeta2 * (1.0 + eta) / (eta * om^3) +
            (dz * zeta2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    hs_bracket =
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (eta * om^2) +
        (zeta2^3 / eta^2 - zeta0) * log(om)

    ahs = mbar * hs_bracket / zeta0

    achain = 0.0
    @inbounds for i in 1:n
        achain += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end
    ahc = ahs + achain

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    edI1 = 0.0
    edI2 = 0.0
    etapow = 1.0

    @inbounds for q in 1:7
        I1 += acoef[q] * etapow
        I2 += bcoef[q] * etapow
        edI1 += acoef[q] * q * etapow
        edI2 += bcoef[q] * q * etapow
        etapow *= eta
    end

    order1 = 0.0
    order2 = 0.0

    @inbounds for i in 1:n, j in 1:n
        common =
            x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    c1den =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((om * (2.0 - eta))^2)

    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((om * (2.0 - eta))^3)
    )

    adisp =
        -2.0 * pi * rho_number * I1 * order1 -
        pi * rho_number * mbar * c1 * I2 * order2

    ares = ahc + adisp

    zhs = mbar * (
        eta / om +
        3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
        zeta2^3 * (3.0 - eta) / (zeta0 * om^3)
    )

    zchain = 0.0
    @inbounds for i in 1:n
        zchain +=
            x[i] * (1.0 - m[i]) * eta *
            dgij[i, i] / gij[i, i]
    end

    zdisp =
        -2.0 * pi * rho_number * edI1 * order1 -
        pi * rho_number * order2 * mbar *
        (c2 * I2 * eta + c1 * edI2)

    Z = 1.0 + zhs + zchain + zdisp
    return ares, Z, eta
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    ares, Z, eta =
        _ares_z(T, rho, x, m, sigma, epsilon, kij)
    P = Z * rho * R * T
    return P, Z, ares, eta
end

function _eta_coefficient(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * N_A / ANGSTROM3_PER_M3 *
           sum(x .* m .* d.^3)
end

function _bisect_density(T, Ptarget, x, m, sigma, epsilon, kij,
                         coefficient, elo, ehi, flo, fhi)
    if !(flo <= 0.0 && fhi >= 0.0)
        return NaN, false
    end

    emid = 0.5 * (elo + ehi)

    for _ in 1:80
        emid = 0.5 * (elo + ehi)
        rho = emid / coefficient
        pcalc, _, _, _ =
            _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
        fmid = pcalc - Ptarget
        isfinite(fmid) || return NaN, false

        if abs(fmid) <= max(1.0e-8 * Ptarget, 1.0e-4) ||
           ehi - elo <= 2.0e-13
            return rho, true
        end

        if fmid >= 0.0
            ehi = emid
            fhi = fmid
        else
            elo = emid
            flo = fmid
        end
    end

    rho = emid / coefficient
    pcalc, _, _, _ =
        _pressure_raw(T, rho, x, m, sigma, epsilon, kij)

    return rho,
           isfinite(pcalc) &&
           abs(pcalc - Ptarget) <= max(1.0e-6 * Ptarget, 1.0)
end

function _density_branch(T, Ptarget, x, m, sigma, epsilon, kij, phase)
    coefficient = _eta_coefficient(T, x, m, sigma, epsilon)
    coefficient > 0.0 || return NaN, false

    if phase == "vapor"
        ideal_eta =
            max(coefficient * Ptarget / (R * T), 1.0e-12)
        eta = min(max(ideal_eta, 1.0e-12), MAX_ETA)
        last_eta = 0.0
        last_f = -Ptarget

        while true
            rho = eta / coefficient
            pcalc, _, _, _ =
                _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
            f = pcalc - Ptarget
            isfinite(f) || return NaN, false

            if f >= 0.0
                return _bisect_density(
                    T, Ptarget, x, m, sigma, epsilon, kij,
                    coefficient, last_eta, eta, last_f, f
                )
            end

            eta >= MAX_ETA && break
            last_eta = eta
            last_f = f
            eta = min(MAX_ETA, max(eta * 1.15, eta + 1.0e-8))
        end

        return NaN, false

    elseif phase == "liquid"
        eta_hi = MAX_ETA
        rho_hi = eta_hi / coefficient
        p_hi, _, _, _ =
            _pressure_raw(T, rho_hi, x, m, sigma, epsilon, kij)
        f_hi = p_hi - Ptarget
        isfinite(f_hi) && f_hi >= 0.0 || return NaN, false

        eta = eta_hi - 0.002

        while eta > 1.0e-12
            rho = eta / coefficient
            pcalc, _, _, _ =
                _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
            f = pcalc - Ptarget
            isfinite(f) || return NaN, false

            if f <= 0.0
                return _bisect_density(
                    T, Ptarget, x, m, sigma, epsilon, kij,
                    coefficient, eta, eta_hi, f, f_hi
                )
            end

            eta_hi = eta
            f_hi = f
            eta -= 0.002
        end

        return NaN, false
    end

    throw(ArgumentError(
        "phase must be \"stable\", \"vapor\", or \"liquid\""
    ))
end

function _density(T, Ptarget, x, m, sigma, epsilon, kij, phase)
    if phase == "vapor" || phase == "liquid"
        return _density_branch(
            T, Ptarget, x, m, sigma, epsilon, kij, phase
        )
    elseif phase != "stable"
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    end

    rv, cv = _density_branch(
        T, Ptarget, x, m, sigma, epsilon, kij, "vapor"
    )
    rl, cl = _density_branch(
        T, Ptarget, x, m, sigma, epsilon, kij, "liquid"
    )

    !cv && return rl, cl
    !cl && return rv, cv

    if abs(rl - rv) <= 1.0e-7 * max(rl, rv)
        return 0.5 * (rl + rv), true
    end

    av, zv, _ = _ares_z(T, rv, x, m, sigma, epsilon, kij)
    al, zl, _ = _ares_z(T, rl, x, m, sigma, epsilon, kij)

    if !(isfinite(av) && isfinite(al) && zv > 0.0 && zl > 0.0)
        return NaN, false
    end

    gv = av + zv - 1.0 - log(zv)
    gl = al + zl - 1.0 - log(zl)

    return gv <= gl ? (rv, true) : (rl, true)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    ares, Z, _ =
        _ares_z(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)

    if !(isfinite(ares) && isfinite(Z) && Z > 0.0)
        return fill(NaN, n)
    end

    da = Vector{Float64}(undef, n)

    @inbounds for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h

        ap, _, _ =
            _ares_z(T, rho, xp, m, sigma, epsilon, kij)
        am, _, _ =
            _ares_z(T, rho, xm, m, sigma, epsilon, kij)

        da[k] = (ap - am) / (2.0 * h)
    end

    correction = dot(x, da)
    return ares .+ (Z - 1.0) .+ da .- correction .- log(Z)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-4 * T)

    if T - 2.0 * h <= 0.0
        h = 0.2 * T
    end

    am2, _, _ =
        _ares_z(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    am1, _, _ =
        _ares_z(T - h, rho, x, m, sigma, epsilon, kij)
    ap1, _, _ =
        _ares_z(T + h, rho, x, m, sigma, epsilon, kij)
    ap2, _, _ =
        _ares_z(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)

    return (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0 * h)
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        molar_density_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        pressure_residual = NaN,
        converged = false,
    )
end

function evaluate_state(T_K, P_Pa, x_in, m_in, sigma_in, epsilon_in,
                        molar_mass_in, kij_in, phase)
    T, x, m, sigma, epsilon, kij, mass =
        _prepare(
            T_K, x_in, m_in, sigma_in, epsilon_in, kij_in;
            molar_mass=molar_mass_in
        )

    Ptarget = Float64(P_Pa)
    isfinite(Ptarget) && Ptarget > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    rho, density_ok = _density(
        T, Ptarget, x, m, sigma, epsilon, kij, phase_name
    )
    density_ok || return _failed_state(length(x))

    pcalc, Z, ares, eta =
        _pressure_raw(T, rho, x, m, sigma, epsilon, kij)

    if !(isfinite(pcalc) && isfinite(Z) && Z > 0.0 &&
         isfinite(ares) && eta < MAX_ETA + 1.0e-8)
        return _failed_state(length(x))
    end

    dadT =
        _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)

    hres = R * T * (-T * dadT + Z - 1.0)
    sres = R * (-T * dadT - ares)
    sres_tp = sres + R * log(Z)

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    phi = exp.(lnphi)
    residual = (pcalc - Ptarget) / Ptarget
    rho_mass = rho * dot(x, mass) / 1000.0

    ok =
        all(isfinite, lnphi) &&
        all(isfinite, phi) &&
        isfinite(dadT) &&
        abs(residual) <= 1.0e-6

    return (
        rho_mol_m3 = rho,
        molar_density_mol_m3 = rho,
        rho_kg_m3 = rho_mass,
        mass_density_kg_m3 = rho_mass,
        Z = Z,
        Ares_J_mol = ares * R * T,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        Sres_TP_J_mol_K = sres_tp,
        lnphi = lnphi,
        phi = phi,
        pressure_residual = residual,
        converged = ok,
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x_in, m_in, sigma_in,
                           epsilon_in, kij_in)
    T, x, m, sigma, epsilon, kij, _ =
        _prepare(
            T_K, x_in, m_in, sigma_in, epsilon_in, kij_in
        )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "molar density must be finite and positive"
        ))

    P, Z, ares, eta =
        _pressure_raw(T, rho, x, m, sigma, epsilon, kij)

    ok =
        isfinite(P) &&
        isfinite(Z) &&
        Z > 0.0 &&
        isfinite(ares) &&
        eta > 0.0 &&
        eta < MAX_ETA

    return (
        P_Pa = ok ? P : NaN,
        Z = ok ? Z : NaN,
        Ares_J_mol = ok ? ares * R * T : NaN,
        packing_fraction = eta,
        converged = ok,
    )
end

function _phase_lnphi(T, P, composition, m, sigma, epsilon, kij, phase)
    rho, ok = _density_branch(
        T, P, composition, m, sigma, epsilon, kij, phase
    )
    ok || return fill(NaN, length(composition)), NaN, false

    lnphi =
        _lnphi(T, rho, composition, m, sigma, epsilon, kij)

    return lnphi, rho, all(isfinite, lnphi)
end

function _logsumexp(v)
    vmax = maximum(v)
    return vmax + log(sum(exp.(v .- vmax)))
end

function _bubble_residual(T, P, x, y0, m, sigma, epsilon, kij)
    lnphil, rhol, okl =
        _phase_lnphi(T, P, x, m, sigma, epsilon, kij, "liquid")
    okl || return NaN, copy(y0), NaN, NaN, false

    y = max.(copy(y0), 1.0e-14)
    y ./= sum(y)
    logS = NaN
    rhov = NaN
    y_converged = false

    for _ in 1:100
        lnphiv, rhov, okv =
            _phase_lnphi(
                T, P, y, m, sigma, epsilon, kij, "vapor"
            )
        okv || return NaN, y, rhol, NaN, false

        lograw = log.(x) .+ lnphil .- lnphiv
        logS = _logsumexp(lograw)
        ynew = exp.(lograw .- logS)
        delta = maximum(abs.(ynew .- y))

        y .= 0.3 .* y .+ 0.7 .* ynew
        y ./= sum(y)

        if delta < 2.0e-11
            y_converged = true
            break
        end
    end

    lnphiv, rhov, okv =
        _phase_lnphi(T, P, y, m, sigma, epsilon, kij, "vapor")
    okv || return NaN, y, rhol, NaN, false

    lograw = log.(x) .+ lnphil .- lnphiv
    logS = _logsumexp(lograw)
    ynew = exp.(lograw .- logS)
    delta = maximum(abs.(ynew .- y))
    y .= ynew
    y ./= sum(y)

    distinct =
        isfinite(rhol) &&
        isfinite(rhov) &&
        rhol > 1.02 * rhov &&
        rhol > 0.0 &&
        rhov > 0.0

    return logS, y, rhol, rhov,
           distinct && (y_converged || delta < 1.0e-7)
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        fugacity_residual = [NaN, NaN],
        converged = false,
    )
end

function bubble_point(T_K, x_in, m_in, sigma_in, epsilon_in,
                      molar_mass_in, kij_in)
    T, x, m, sigma, epsilon, kij, _ =
        _prepare(
            T_K, x_in, m_in, sigma_in, epsilon_in, kij_in;
            molar_mass=molar_mass_in
        )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "bubble-point liquid mole fractions must be positive"
        ))

    pressures = exp.(range(log(100.0), log(1.0e9), length=96))
    yguess = copy(x)

    have_positive = false
    plo = NaN
    rlo = NaN
    ylo = copy(yguess)
    bracket_found = false
    phi = NaN
    rhi = NaN
    yhi = copy(yguess)

    best_abs = Inf
    best = nothing

    for P in pressures
        residual, y, rhol, rhov, ok =
            _bubble_residual(
                T, P, x, yguess, m, sigma, epsilon, kij
            )

        if !ok
            if have_positive && isfinite(plo) && P > plo
                pbad = P
                ytrial = copy(ylo)

                for _ in 1:64
                    ptry = sqrt(plo * pbad)
                    residual_try, y_try, rhol_try, rhov_try, ok_try =
                        _bubble_residual(
                            T, ptry, x, ytrial,
                            m, sigma, epsilon, kij
                        )

                    if ok_try
                        ytrial = y_try

                        if abs(residual_try) < best_abs
                            best_abs = abs(residual_try)
                            best = (
                                ptry,
                                copy(y_try),
                                rhol_try,
                                rhov_try,
                                residual_try,
                            )
                        end

                        if residual_try > 0.0
                            plo = ptry
                            rlo = residual_try
                            ylo = copy(y_try)
                        else
                            phi = ptry
                            rhi = residual_try
                            yhi = copy(y_try)
                            bracket_found = true
                            break
                        end
                    else
                        pbad = ptry
                    end

                    if log(pbad / plo) < 1.0e-12
                        break
                    end
                end

                bracket_found && break
            end
            continue
        end

        yguess = y

        if abs(residual) < best_abs
            best_abs = abs(residual)
            best = (P, copy(y), rhol, rhov, residual)
        end

        if residual > 0.0
            have_positive = true
            plo = P
            rlo = residual
            ylo = copy(y)
        elseif residual <= 0.0 && have_positive
            phi = P
            rhi = residual
            yhi = copy(y)
            bracket_found = true
            break
        end
    end

    if !bracket_found
        if best !== nothing && best_abs < 2.0e-5
            P, y, rhol, rhov, _ = best
            lnphil, _, okl =
                _phase_lnphi(
                    T, P, x, m, sigma, epsilon, kij, "liquid"
                )
            lnphiv, _, okv =
                _phase_lnphi(
                    T, P, y, m, sigma, epsilon, kij, "vapor"
                )
            fugres =
                log.(x) .+ lnphil .- log.(y) .- lnphiv

            return (
                P_Pa = P,
                y_vapor = y,
                rho_liquid_mol_m3 = rhol,
                rho_vapor_mol_m3 = rhov,
                fugacity_residual = fugres,
                converged =
                    okl &&
                    okv &&
                    maximum(abs.(fugres)) < 1.0e-5,
            )
        end

        return _failed_bubble()
    end

    finalP = sqrt(plo * phi)
    finaly = 0.5 .* (ylo .+ yhi)
    finaly ./= sum(finaly)
    finalrhol = NaN
    finalrhov = NaN
    finalres = NaN
    finalok = false

    for _ in 1:60
        finalP = sqrt(plo * phi)
        ystart = 0.5 .* (ylo .+ yhi)
        ystart ./= sum(ystart)

        residual, y, rhol, rhov, ok =
            _bubble_residual(
                T, finalP, x, ystart, m, sigma, epsilon, kij
            )

        if !ok
            finalP = 0.5 * (plo + phi)
            residual, y, rhol, rhov, ok =
                _bubble_residual(
                    T, finalP, x, ystart, m, sigma, epsilon, kij
                )
        end

        ok || return _failed_bubble()

        finaly = y
        finalrhol = rhol
        finalrhov = rhov
        finalres = residual
        finalok = ok

        if residual > 0.0
            plo = finalP
            rlo = residual
            ylo = copy(y)
        else
            phi = finalP
            rhi = residual
            yhi = copy(y)
        end

        if abs(residual) < 2.0e-10 ||
           abs(phi - plo) / finalP < 2.0e-10
            break
        end
    end

    finalres, finaly, finalrhol, finalrhov, finalok =
        _bubble_residual(
            T, finalP, x, finaly, m, sigma, epsilon, kij
        )
    finalok || return _failed_bubble()

    lnphil, _, okl =
        _phase_lnphi(
            T, finalP, x, m, sigma, epsilon, kij, "liquid"
        )
    lnphiv, _, okv =
        _phase_lnphi(
            T, finalP, finaly, m, sigma, epsilon, kij, "vapor"
        )

    fugres =
        log.(x) .+ lnphil .- log.(finaly) .- lnphiv

    converged =
        okl &&
        okv &&
        abs(finalres) < 2.0e-7 &&
        maximum(abs.(fugres)) < 2.0e-6 &&
        finalrhol > finalrhov &&
        finalrhov > 0.0

    return (
        P_Pa = finalP,
        y_vapor = finaly ./ sum(finaly),
        rho_liquid_mol_m3 = finalrhol,
        rho_vapor_mol_m3 = finalrhov,
        fugacity_residual = fugres,
        converged = converged,
    )
end

end