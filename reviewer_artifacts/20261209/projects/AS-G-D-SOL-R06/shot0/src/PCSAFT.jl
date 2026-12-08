module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7405
const ETA_SCAN_MAX = 0.7404

# Gross and Sadowski universal coefficients. Rows correspond to powers 0:6.
const A_COEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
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

function _float_vector(name::AbstractString, value)
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a finite numeric vector"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _base_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = try
        Float64(T_K)
    catch
        throw(ArgumentError("T_K must be a finite positive number"))
    end
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xv = _float_vector("x", x)
    mv = _float_vector("m", m)
    sv = _float_vector("sigma_A", sigma_A)
    ev = _float_vector("epsilon_K", epsilon_K)

    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m must have length $n"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must have length $n"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must have length $n"))

    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive finite sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    xv ./= sx

    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters sigma_A must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a finite numeric matrix"))
    end
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be a $n by $n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <=
                1.0e-12 * max(1.0, abs(K[i, j]), abs(K[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, K
end

function _mass_vector(molar_mass_g_mol, n::Int)
    mass = _float_vector("molar_mass_g_mol", molar_mass_g_mol)
    length(mass) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must have length $n"))
    all(v -> v > 0.0, mass) ||
        throw(ArgumentError("all molar masses must be positive"))
    return mass
end

function _diameters(T, sigma, epsilon_K)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))
end

function _coefficient_vectors(mbar)
    invm = 1.0 / mbar
    f1 = 1.0 - invm
    f2 = f1 * (1.0 - 2.0 * invm)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for k in 1:7
        a[k] = A_COEFF[k, 1] + f1 * A_COEFF[k, 2] +
               f2 * A_COEFF[k, 3]
        b[k] = B_COEFF[k, 1] + f1 * B_COEFF[k, 2] +
               f2 * B_COEFF[k, 3]
    end
    return a, b
end

"""
Evaluate dimensionless residual Helmholtz energy and the analytic
compressibility factor at a specified molar density.
"""
function _model(T, rho_mol, x, m, sigma, epsilon_K, kij)
    if !(isfinite(rho_mol) && rho_mol >= 0.0)
        return nothing
    end
    if rho_mol == 0.0
        return (ares = 0.0, Z = 1.0, eta = 0.0)
    end

    n = length(x)
    d = _diameters(T, sigma, epsilon_K)
    rho_num = rho_mol * AVOGADRO / ANGSTROM3_PER_M3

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

    prefactor = pi * rho_num / 6.0
    z0 = prefactor * moments[1]
    z1 = prefactor * moments[2]
    z2 = prefactor * moments[3]
    z3 = prefactor * moments[4]
    eta = z3

    if !(isfinite(eta) && 0.0 < eta < ETA_MAX)
        return nothing
    end

    one_minus_eta = 1.0 - eta
    log_one_minus_eta = log1p(-eta)

    # Boublik-Mansoori-Carnahan-Starling-Leland hard-sphere energy.
    ahs_segment = (
        3.0 * z1 * z2 / one_minus_eta +
        z2^3 / (z3 * one_minus_eta^2) +
        (z2^3 / z3^2 - z0) * log_one_minus_eta
    ) / z0

    # Contact radial distribution functions and chain contribution.
    gdiag = Vector{Float64}(undef, n)
    dgdiag_deta = Vector{Float64}(undef, n)
    z2_over_eta = z2 / eta
    for i in 1:n
        dij = 0.5 * d[i]
        q = dij * z2
        gdiag[i] = 1.0 / one_minus_eta +
                   3.0 * dij * z2 / one_minus_eta^2 +
                   2.0 * q^2 / one_minus_eta^3

        dgdiag_deta[i] =
            1.0 / one_minus_eta^2 +
            3.0 * dij * z2_over_eta *
                (1.0 / one_minus_eta^2 +
                 2.0 * eta / one_minus_eta^3) +
            4.0 * dij^2 * z2_over_eta^2 * eta / one_minus_eta^3 +
            6.0 * dij^2 * z2_over_eta^2 * eta^2 / one_minus_eta^4
    end

    ahc = mbar * ahs_segment
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    acoef, bcoef = _coefficient_vectors(mbar)
    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 0:6
        eta_j = eta^j
        I1 += acoef[j + 1] * eta_j
        I2 += bcoef[j + 1] * eta_j
        detaI1 += (j + 1.0) * acoef[j + 1] * eta_j
        detaI2 += (j + 1.0) * bcoef[j + 1] * eta_j
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            sigma_ij = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij = sqrt(epsilon_K[i] * epsilon_K[j]) *
                         (1.0 - kij[i, j])
            common = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            reduced_epsilon = epsilon_ij / T
            order1 += common * reduced_epsilon
            order2 += common * reduced_epsilon^2
        end
    end

    c1den =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (one_minus_eta * (2.0 - eta))^2
    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) /
            one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus_eta * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rho_num * I1 * order1 -
            pi * rho_num * mbar * c1 * I2 * order2
    ares = ahc + adisp

    # Analytic density derivative, equivalent to Appendix A.24-A.31.
    zhs = mbar * (
        eta / one_minus_eta +
        3.0 * z1 * z2 / (z0 * one_minus_eta^2) +
        z2^3 * (3.0 - eta) / (z0 * one_minus_eta^3)
    )

    zchain = 0.0
    for i in 1:n
        zchain += x[i] * (1.0 - m[i]) * eta *
                  dgdiag_deta[i] / gdiag[i]
    end

    zdisp = -2.0 * pi * rho_num * detaI1 * order1 -
            pi * rho_num * mbar *
            (c2 * eta * I2 + c1 * detaI2) * order2

    Z = 1.0 + zhs + zchain + zdisp
    if !(isfinite(ares) && isfinite(Z))
        return nothing
    end
    return (ares = ares, Z = Z, eta = eta)
end

function _packing_coefficient(T, x, m, sigma, epsilon_K)
    d = _diameters(T, sigma, epsilon_K)
    moment3 = 0.0
    for i in eachindex(x)
        moment3 += x[i] * m[i] * d[i]^3
    end
    return pi * AVOGADRO * 1.0e-30 * moment3 / 6.0
end

function _pressure_at_eta(T, eta, qeta, x, m, sigma, epsilon_K, kij)
    eta <= 0.0 && return 0.0
    rho = eta / qeta
    result = _model(T, rho, x, m, sigma, epsilon_K, kij)
    result === nothing && return NaN
    return result.Z * rho * R_GAS * T
end

function _bisect_eta(T, P, lo, hi, qeta, x, m, sigma, epsilon_K, kij)
    flo = _pressure_at_eta(T, lo, qeta, x, m, sigma, epsilon_K, kij) - P
    fhi = _pressure_at_eta(T, hi, qeta, x, m, sigma, epsilon_K, kij) - P
    if !(isfinite(flo) && isfinite(fhi))
        return nothing
    end
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    elseif signbit(flo) == signbit(fhi)
        return nothing
    end

    for _ in 1:110
        mid = 0.5 * (lo + hi)
        fmid = _pressure_at_eta(
            T, mid, qeta, x, m, sigma, epsilon_K, kij
        ) - P
        isfinite(fmid) || return nothing

        if abs(fmid) <= max(1.0e-5, 1.0e-10 * P) ||
           abs(hi - lo) <= 1.0e-13 * max(1.0, mid)
            return mid
        end

        if signbit(flo) != signbit(fmid)
            hi = mid
            fhi = fmid
        else
            lo = mid
            flo = fmid
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon_K, kij)
    qeta = _packing_coefficient(T, x, m, sigma, epsilon_K)
    if !(isfinite(qeta) && qeta > 0.0)
        return Float64[]
    end

    eta_ideal = qeta * P / (R_GAS * T)
    eta_start = max(min(0.01 * eta_ideal, 1.0e-4), 1.0e-16)

    grid = Float64[0.0]
    if eta_start < 1.0e-3
        for value in range(log(eta_start), log(1.0e-3), length = 220)
            push!(grid, exp(value))
        end
    else
        push!(grid, 1.0e-3)
    end
    for value in range(1.0e-3, ETA_SCAN_MAX, length = 700)
        push!(grid, value)
    end

    eta_roots = Float64[]
    previous_eta = grid[1]
    previous_f = -P

    for eta in @view grid[2:end]
        f = _pressure_at_eta(T, eta, qeta, x, m, sigma, epsilon_K, kij) - P
        if isfinite(f) && isfinite(previous_f)
            if abs(f) <= max(1.0e-5, 1.0e-10 * P)
                push!(eta_roots, eta)
            elseif signbit(f) != signbit(previous_f)
                root = _bisect_eta(
                    T, P, previous_eta, eta, qeta,
                    x, m, sigma, epsilon_K, kij
                )
                root === nothing || push!(eta_roots, root)
            end
        end
        previous_eta = eta
        previous_f = f
    end

    sort!(eta_roots)
    unique_eta = Float64[]
    for eta in eta_roots
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) >
               1.0e-7 * max(1.0e-8, abs(eta), abs(unique_eta[end]))
            push!(unique_eta, eta)
        end
    end
    return unique_eta ./ qeta
end

function _total_residual_helmholtz(
    T, volume, mole_numbers, m, sigma, epsilon_K, kij
)
    ntotal = sum(mole_numbers)
    ntotal > 0.0 || return NaN
    composition = mole_numbers ./ ntotal
    rho = ntotal / volume
    result = _model(T, rho, composition, m, sigma, epsilon_K, kij)
    result === nothing && return NaN
    return ntotal * result.ares
end

function _lnphi(T, rho, x, m, sigma, epsilon_K, kij, model_result)
    n = length(x)
    volume = 1.0 / rho
    base_moles = copy(x)
    f0 = _total_residual_helmholtz(
        T, volume, base_moles, m, sigma, epsilon_K, kij
    )
    mu_res = Vector{Float64}(undef, n)

    for i in 1:n
        if base_moles[i] > 2.0e-5
            h = 1.0e-5
            nm2 = copy(base_moles)
            nm1 = copy(base_moles)
            np1 = copy(base_moles)
            np2 = copy(base_moles)
            nm2[i] -= 2.0 * h
            nm1[i] -= h
            np1[i] += h
            np2[i] += 2.0 * h
            fm2 = _total_residual_helmholtz(
                T, volume, nm2, m, sigma, epsilon_K, kij
            )
            fm1 = _total_residual_helmholtz(
                T, volume, nm1, m, sigma, epsilon_K, kij
            )
            fp1 = _total_residual_helmholtz(
                T, volume, np1, m, sigma, epsilon_K, kij
            )
            fp2 = _total_residual_helmholtz(
                T, volume, np2, m, sigma, epsilon_K, kij
            )
            mu_res[i] = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) /
                        (12.0 * h)
        else
            h = 1.0e-6
            np1 = copy(base_moles)
            np2 = copy(base_moles)
            np1[i] += h
            np2[i] += 2.0 * h
            fp1 = _total_residual_helmholtz(
                T, volume, np1, m, sigma, epsilon_K, kij
            )
            fp2 = _total_residual_helmholtz(
                T, volume, np2, m, sigma, epsilon_K, kij
            )
            mu_res[i] = (-3.0 * f0 + 4.0 * fp1 - fp2) / (2.0 * h)
        end
    end

    if !(model_result.Z > 0.0) || !all(isfinite, mu_res)
        return fill(NaN, n)
    end
    return mu_res .- log(model_result.Z)
end

function _phase_point(T, P, x, m, sigma, epsilon_K, kij, phase::Symbol)
    roots = _density_roots(T, P, x, m, sigma, epsilon_K, kij)
    isempty(roots) && return nothing

    index = if phase === :vapor
        1
    elseif phase === :liquid
        length(roots)
    else
        values = Float64[]
        for rho in roots
            result = _model(T, rho, x, m, sigma, epsilon_K, kij)
            if result === nothing || !(result.Z > 0.0)
                push!(values, Inf)
            else
                push!(
                    values,
                    result.ares + result.Z - 1.0 - log(result.Z)
                )
            end
        end
        argmin(values)
    end

    rho = roots[index]
    result = _model(T, rho, x, m, sigma, epsilon_K, kij)
    result === nothing && return nothing
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon_K, kij, result)
    all(isfinite, lnphi) || return nothing
    return (rho = rho, model = result, lnphi = lnphi, roots = roots)
end

function _nan_state(n)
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

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate PC-SAFT at fixed molar density. Inputs and outputs use SI units,
except that `sigma_A` is in angstrom and `epsilon_K` is epsilon/k in kelvin.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, K =
        _base_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = try
        Float64(rho_mol_m3)
    catch
        throw(ArgumentError("rho_mol_m3 must be a finite positive number"))
    end
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    result = _model(T, rho, xv, mv, sv, ev, K)
    result === nothing && return (
        P_Pa = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        converged = false
    )

    pressure = result.Z * rho * R_GAS * T
    converged = isfinite(pressure) && isfinite(result.ares)
    return (
        P_Pa = pressure,
        Z = result.Z,
        Ares_J_mol = R_GAS * T * result.ares,
        converged = converged
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, K =
        _base_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    mass = _mass_vector(molar_mass_g_mol, length(xv))

    P = try
        Float64(P_Pa)
    catch
        throw(ArgumentError("P_Pa must be a finite positive number"))
    end
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = try
        lowercase(String(phase))
    catch
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase_symbol = Symbol(phase_name)

    point = _phase_point(T, P, xv, mv, sv, ev, K, phase_symbol)
    point === nothing && return _nan_state(length(xv))

    rho = point.rho
    result = point.model
    hT = max(1.0e-6, 1.0e-4 * T)
    hT = min(hT, 0.25 * T)

    plus = _model(T + hT, rho, xv, mv, sv, ev, K)
    minus = _model(T - hT, rho, xv, mv, sv, ev, K)
    if plus === nothing || minus === nothing || !(result.Z > 0.0)
        return _nan_state(length(xv))
    end

    dares_dT = (plus.ares - minus.ares) / (2.0 * hT)
    Ares = R_GAS * T * result.ares
    Hres = R_GAS * T * (-T * dares_dT + result.Z - 1.0)
    Sres = R_GAS * (
        -T * dares_dT - result.ares + log(result.Z)
    )
    phi = exp.(point.lnphi)
    molar_mass_mix_kg_mol = dot(xv, mass) * 1.0e-3

    pressure_check = result.Z * rho * R_GAS * T
    converged =
        all(isfinite, phi) &&
        isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
        abs(pressure_check / P - 1.0) <= 1.0e-7

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * molar_mass_mix_kg_mol,
        Z = result.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        phi = phi,
        lnphi = point.lnphi,
        converged = converged
    )
end

function _bubble_trial(T, P, x, m, sigma, epsilon_K, kij, y_initial)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon_K, kij)
    length(liquid_roots) >= 2 || return nothing
    rho_liquid = liquid_roots[end]
    rho_liquid > 1.01 * liquid_roots[1] || return nothing

    liquid_model = _model(
        T, rho_liquid, x, m, sigma, epsilon_K, kij
    )
    liquid_model === nothing && return nothing
    lnphi_liquid = _lnphi(
        T, rho_liquid, x, m, sigma, epsilon_K, kij, liquid_model
    )
    all(isfinite, lnphi_liquid) || return nothing

    y = max.(Float64.(y_initial), 0.0)
    sy = sum(y)
    sy > 0.0 || (y .= x; sy = 1.0)
    y ./= sy

    last_residual = NaN
    last_rho_vapor = NaN
    for _ in 1:100
        vapor_roots = _density_roots(
            T, P, y, m, sigma, epsilon_K, kij
        )
        isempty(vapor_roots) && return nothing
        rho_vapor = vapor_roots[1]
        rho_liquid > 1.001 * rho_vapor || return nothing

        vapor_model = _model(
            T, rho_vapor, y, m, sigma, epsilon_K, kij
        )
        vapor_model === nothing && return nothing
        lnphi_vapor = _lnphi(
            T, rho_vapor, y, m, sigma, epsilon_K, kij, vapor_model
        )
        all(isfinite, lnphi_vapor) || return nothing

        logK = clamp.(lnphi_liquid .- lnphi_vapor, -50.0, 50.0)
        weights = x .* exp.(logK)
        total = sum(weights)
        isfinite(total) && total > 0.0 || return nothing
        target = weights ./ total
        error = maximum(abs.(target .- y))

        last_residual = log(total)
        last_rho_vapor = rho_vapor
        if error <= 2.0e-9
            return (
                residual = last_residual,
                y = target,
                rho_liquid = rho_liquid,
                rho_vapor = last_rho_vapor
            )
        end

        y .= 0.5 .* y .+ 0.5 .* target
        y ./= sum(y)
    end
    return nothing
end

function _bubble_result(P, trial; converged = true)
    return (
        P_Pa = P,
        y_vapor = trial.y ./ sum(trial.y),
        rho_liquid_mol_m3 = trial.rho_liquid,
        rho_vapor_mol_m3 = trial.rho_vapor,
        converged = converged
    )
end

function _nan_bubble()
    return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point using equality of component
fugacities. The molar-mass input is validated for interface consistency.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, K =
        _base_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _mass_vector(molar_mass_g_mol, 2)

    pressure_grid = exp.(
        range(log(1.0e-2), log(1.0e10), length = 180)
    )
    previous = nothing

    for P in pressure_grid
        trial = _bubble_trial(T, P, x, mv, sv, ev, K, x)
        if trial === nothing
            previous = nothing
            continue
        end

        if abs(trial.residual) <= 1.0e-8
            return _bubble_result(P, trial)
        end

        if previous !== nothing &&
           signbit(previous.trial.residual) != signbit(trial.residual)
            loP = previous.P
            hiP = P
            lo = previous.trial
            hi = trial
            flo = lo.residual

            for _ in 1:80
                midP = sqrt(loP * hiP)
                yseed = 0.5 .* (lo.y .+ hi.y)
                mid = _bubble_trial(
                    T, midP, x, mv, sv, ev, K, yseed
                )
                if mid === nothing
                    mid = _bubble_trial(
                        T, midP, x, mv, sv, ev, K, x
                    )
                end
                mid === nothing && return _nan_bubble()

                if abs(mid.residual) <= 1.0e-8
                    return _bubble_result(midP, mid)
                end

                if signbit(flo) != signbit(mid.residual)
                    hiP = midP
                    hi = mid
                else
                    loP = midP
                    lo = mid
                    flo = mid.residual
                end

                if abs(log(hiP / loP)) <= 1.0e-9
                    if abs(lo.residual) <= abs(hi.residual)
                        return _bubble_result(loP, lo)
                    else
                        return _bubble_result(hiP, hi)
                    end
                end
            end

            if abs(lo.residual) <= abs(hi.residual)
                return _bubble_result(
                    loP, lo; converged = abs(lo.residual) <= 1.0e-6
                )
            else
                return _bubble_result(
                    hiP, hi; converged = abs(hi.residual) <= 1.0e-6
                )
            end
        end

        previous = (P = P, trial = trial)
    end

    return _nan_bubble()
end

end # module