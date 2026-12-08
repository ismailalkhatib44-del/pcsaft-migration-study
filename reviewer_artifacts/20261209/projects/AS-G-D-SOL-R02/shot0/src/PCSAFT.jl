module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74048
const ETA_SCAN_MAX = 0.74045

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
    26.8556413626615    192.672264465249     -38.8044300520629
   206.551338406619    -161.826461652765      93.6267740770146
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _float_vector(values, name::String)
    local result
    try
        result = Float64[value for value in values]
    catch
        throw(ArgumentError("$name must be a one-dimensional collection"))
    end
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _validate_core(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _float_vector(x, "x")
    mv = _float_vector(m, "m")
    sv = _float_vector(sigma_A, "sigma_A")
    ev = _float_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m and x must have equal length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have equal length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have equal length"))

    any(value -> value < 0.0, xv) &&
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("mole fractions must have a positive sum"))
    xv ./= sx

    all(value -> value > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(value -> value > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(value -> value > 0.0, ev) ||
        throw(ArgumentError("all energy parameters must be positive"))

    local K
    try
        K = Float64.(kij)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end
    ndims(K) == 2 || throw(DimensionMismatch("kij must be a matrix"))
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-component square matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, Matrix{Float64}(K)
end

function _validate_molar_mass(molar_mass_g_mol, n::Int)
    mm = _float_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mm) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have equal length"))
    all(value -> value > 0.0, mm) ||
        throw(ArgumentError("all molar masses must be positive"))
    return mm
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _packing_coefficient(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * N_A * 1.0e-30 * sum(x .* m .* d .^ 3)
end

"""
Internal PC-SAFT Helmholtz and pressure kernel.

`rho` is molar molecular density in mol/m^3. Segment lengths are in
angstrom, so `rhoN` is the molecular number density in inverse cubic
angstrom. `ares` is Ares/(nRT).
"""
function _calc(T, rho, x, m, sigma, epsilon, kij)
    rhoN = rho * N_A / ANGSTROM3_PER_M3
    d = _diameters(T, sigma, epsilon)
    mbar = sum(x .* m)

    if !(isfinite(rhoN) && rhoN > 0.0 && isfinite(mbar) && mbar > 0.0)
        return (ares=NaN, Z=NaN, eta=NaN)
    end

    xi0 = (pi / 6.0) * rhoN * sum(x .* m)
    xi1 = (pi / 6.0) * rhoN * sum(x .* m .* d)
    xi2 = (pi / 6.0) * rhoN * sum(x .* m .* d .^ 2)
    eta = (pi / 6.0) * rhoN * sum(x .* m .* d .^ 3)

    if !(isfinite(eta) && eta > 0.0 && eta < ETA_LIMIT)
        return (ares=NaN, Z=NaN, eta=eta)
    end

    zms = 1.0 - eta
    logzms = log1p(-eta)

    ahs_segment =
        (3.0 * xi1 * xi2 / zms +
         xi2^3 / (eta * zms^2) +
         (xi2^3 / eta^2 - xi0) * logzms) / xi0
    ahs = mbar * ahs_segment

    n = length(x)
    gdiag = Vector{Float64}(undef, n)
    dgdiag = Vector{Float64}(undef, n)

    for i in 1:n
        dij = 0.5 * d[i]
        gdiag[i] =
            1.0 / zms +
            3.0 * dij * xi2 / zms^2 +
            2.0 * (dij * xi2)^2 / zms^3

        dgdiag[i] =
            1.0 / zms^2 +
            3.0 * dij * xi2 * (1.0 + eta) / (eta * zms^3) +
            (dij * xi2 / zms^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    ahc = 0.0
    for i in 1:n
        if !(isfinite(gdiag[i]) && gdiag[i] > 0.0)
            return (ares=NaN, Z=NaN, eta=eta)
        end
        ahc += x[i] * (1.0 - m[i]) * log(gdiag[i])
    end

    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    avec = Vector{Float64}(undef, 7)
    bvec = Vector{Float64}(undef, 7)
    for j in 1:7
        avec[j] = A_COEFF[j, 1] + q1 * A_COEFF[j, 2] + q2 * A_COEFF[j, 3]
        bvec[j] = B_COEFF[j, 1] + q1 * B_COEFF[j, 2] + q2 * B_COEFF[j, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 0:6
        power = eta^j
        I1 += avec[j + 1] * power
        I2 += bvec[j + 1] * power
        d_eta_I1 += avec[j + 1] * (j + 1) * power
        d_eta_I2 += bvec[j + 1] * (j + 1) * power
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        order1 += common * epsilonij / T
        order2 += common * (epsilonij / T)^2
    end

    C1den =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (zms * (2.0 - eta))^2
    C1 = 1.0 / C1den

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    )

    adisp =
        -2.0 * pi * rhoN * I1 * order1 -
        pi * rhoN * mbar * C1 * I2 * order2

    ares = ahs + ahc + adisp

    Zhs = mbar * (
        eta / zms +
        3.0 * xi1 * xi2 / (xi0 * zms^2) +
        xi2^3 * (3.0 - eta) / (xi0 * zms^3)
    )

    Zhc = 0.0
    for i in 1:n
        Zhc += x[i] * (1.0 - m[i]) * eta * dgdiag[i] / gdiag[i]
    end

    Zdisp =
        -2.0 * pi * rhoN * d_eta_I1 * order1 -
        pi * rhoN * order2 * mbar *
        (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + Zhs + Zhc + Zdisp
    return (ares=ares, Z=Z, eta=eta)
end

_ares_only(T, rho, x, m, sigma, epsilon, kij) =
    _calc(T, rho, x, m, sigma, epsilon, kij).ares

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    h0 = 1.0e-5

    for k in 1:ncomp
        function total_ares(delta)
            nvec = copy(x)
            nvec[k] += delta
            ntotal = sum(nvec)
            if !(isfinite(ntotal) && ntotal > 0.0)
                return NaN
            end
            xtrial = nvec ./ ntotal
            atrial = _ares_only(
                T, rho * ntotal, xtrial, m, sigma, epsilon, kij
            )
            return ntotal * atrial
        end

        h = h0
        mu = NaN
        for unused in 1:8
            if x[k] > 2.0 * h
                fm2 = total_ares(-2.0 * h)
                fm1 = total_ares(-h)
                fp1 = total_ares(h)
                fp2 = total_ares(2.0 * h)
                if all(isfinite, (fm2, fm1, fp1, fp2))
                    mu = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
                    break
                end
            else
                f0 = total_ares(0.0)
                f1 = total_ares(h)
                f2 = total_ares(2.0 * h)
                f3 = total_ares(3.0 * h)
                f4 = total_ares(4.0 * h)
                if all(isfinite, (f0, f1, f2, f3, f4))
                    mu = (-25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
                          16.0 * f3 - 3.0 * f4) / (12.0 * h)
                    break
                end
            end
            h *= 0.25
        end
        result[k] = mu - log(Z)
    end

    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-4 * T)
    fm2 = _ares_only(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_only(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_only(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_only(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    cpack = _packing_coefficient(T, x, m, sigma, epsilon)
    eta_ideal = cpack * P / (R * T)
    eta_min = max(1.0e-30, min(1.0e-8, eta_ideal * 1.0e-4))

    grid = collect(exp.(range(log(eta_min), log(0.02), length=150)))
    append!(grid, collect(range(0.02, ETA_SCAN_MAX, length=321))[2:end])

    function residual(eta)
        rho = eta / cpack
        value = _calc(T, rho, x, m, sigma, epsilon, kij)
        return rho * R * T * value.Z - P
    end

    roots = Float64[]
    previous_eta = grid[1]
    previous_f = residual(previous_eta)

    for index in 2:length(grid)
        eta = grid[index]
        f = residual(eta)

        if isfinite(previous_f) && isfinite(f)
            crossed = (previous_f < 0.0 && f > 0.0) ||
                      (previous_f > 0.0 && f < 0.0) ||
                      previous_f == 0.0 || f == 0.0

            if crossed
                lo = previous_eta
                hi = eta
                flo = previous_f
                mid = 0.5 * (lo + hi)

                for unused in 1:110
                    mid = 0.5 * (lo + hi)
                    fm = residual(mid)
                    if !isfinite(fm)
                        hi = mid
                        continue
                    end
                    if abs(fm) <= max(1.0e-8, 1.0e-11 * P) ||
                       hi - lo <= 1.0e-12 * max(mid, 1.0e-12)
                        break
                    end
                    if (flo <= 0.0 && fm >= 0.0) ||
                       (flo >= 0.0 && fm <= 0.0)
                        hi = mid
                    else
                        lo = mid
                        flo = fm
                    end
                end

                rho_root = mid / cpack
                if isempty(roots) ||
                   abs(rho_root - roots[end]) >
                       1.0e-7 * max(rho_root, roots[end], 1.0)
                    push!(roots, rho_root)
                end
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    return roots
end

function _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best_rho = first(roots)
    best_g = Inf
    for rho in roots
        value = _calc(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(value.ares) && isfinite(value.Z) && value.Z > 0.0
            gres = value.ares + value.Z - 1.0 - log(value.Z)
            if gres < best_g
                best_g = gres
                best_rho = rho
            end
        end
    end
    return best_rho
end

function _failed_state(ncomp)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, ncomp),
        phi=fill(NaN, ncomp),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. External
units are K, mol/m^3, Pa, and J/mol. `sigma_A` is in angstrom and
`epsilon_K` is epsilon/k in kelvin.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, K =
        _validate_core(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    value = _calc(T, rho, xv, mv, sv, ev, K)
    pressure = rho * R * T * value.Z
    converged =
        isfinite(value.ares) && isfinite(value.Z) &&
        isfinite(pressure) && pressure > 0.0

    return (
        P_Pa=converged ? pressure : NaN,
        Z=converged ? value.Z : NaN,
        Ares_J_mol=converged ? R * T * value.ares : NaN,
        converged=converged
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, K =
        _validate_core(T_K, x, m, sigma_A, epsilon_K, kij)
    mm = _validate_molar_mass(molar_mass_g_mol, length(xv))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(strip(String(phase)))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    isempty(roots) && return _failed_state(length(xv))

    rho = _select_density(
        roots, phase_name, T, xv, mv, sv, ev, K
    )
    value = _calc(T, rho, xv, mv, sv, ev, K)

    if !(isfinite(value.ares) && isfinite(value.Z) && value.Z > 0.0)
        return _failed_state(length(xv))
    end

    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K, value.Z)
    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, K)

    Ares = R * T * value.ares
    Hres = R * T * (-T * dadt + value.Z - 1.0)
    Sres = R * (-T * dadt - value.ares)
    mass_density = rho * sum(xv .* mm) / 1000.0

    converged =
        isfinite(rho) && all(isfinite, lnphi) &&
        all(isfinite, (Ares, Hres, Sres, mass_density))

    if !converged
        return _failed_state(length(xv))
    end

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=value.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        converged=true
    )
end

function _normalized_k_update(x, lnK)
    logs = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        logs[i] = x[i] == 0.0 ? -Inf : log(x[i]) + lnK[i]
    end
    maximum_log = maximum(logs)
    isfinite(maximum_log) || return NaN, fill(NaN, length(x))
    weights = exp.(logs .- maximum_log)
    weight_sum = sum(weights)
    logsum = maximum_log + log(weight_sum)
    return logsum, weights ./ weight_sum
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij, y0)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(liquid_roots) && return (valid=false,)

    rhoL = last(liquid_roots)
    liquid_value = _calc(T, rhoL, x, m, sigma, epsilon, kij)
    if !(isfinite(liquid_value.Z) && liquid_value.Z > 0.0)
        return (valid=false,)
    end
    lnphiL = _lnphi(
        T, rhoL, x, m, sigma, epsilon, kij, liquid_value.Z
    )
    all(isfinite, lnphiL) || return (valid=false,)

    y = max.(copy(y0), 0.0)
    sy = sum(y)
    y = sy > 0.0 ? y ./ sy : copy(x)

    fixed_point_converged = false
    rhoV = NaN
    lnphiV = fill(NaN, length(x))

    for unused in 1:100
        vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return (valid=false,)
        rhoV = first(vapor_roots)
        vapor_value = _calc(T, rhoV, y, m, sigma, epsilon, kij)
        if !(isfinite(vapor_value.Z) && vapor_value.Z > 0.0)
            return (valid=false,)
        end

        lnphiV = _lnphi(
            T, rhoV, y, m, sigma, epsilon, kij, vapor_value.Z
        )
        all(isfinite, lnphiV) || return (valid=false,)

        logsum, target = _normalized_k_update(x, lnphiL .- lnphiV)
        isfinite(logsum) || return (valid=false,)

        if maximum(abs.(target .- y)) < 2.0e-10
            y = target
            fixed_point_converged = true
            break
        end

        y = 0.5 .* y .+ 0.5 .* target
        y ./= sum(y)
    end

    fixed_point_converged || return (valid=false,)

    vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(vapor_roots) && return (valid=false,)
    rhoV = first(vapor_roots)
    vapor_value = _calc(T, rhoV, y, m, sigma, epsilon, kij)
    if !(isfinite(vapor_value.Z) && vapor_value.Z > 0.0)
        return (valid=false,)
    end
    lnphiV = _lnphi(
        T, rhoV, y, m, sigma, epsilon, kij, vapor_value.Z
    )
    all(isfinite, lnphiV) || return (valid=false,)

    residual, ynormal = _normalized_k_update(x, lnphiL .- lnphiV)
    isfinite(residual) || return (valid=false,)

    rhoL > rhoV * (1.0 + 1.0e-5) || return (valid=false,)

    return (
        valid=true,
        residual=residual,
        y=ynormal,
        rho_liquid=rhoL,
        rho_vapor=rhoV
    )
end

function _failed_bubble(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _bubble_result(P, value, converged)
    return (
        P_Pa=P,
        y_vapor=value.y ./ sum(value.y),
        rho_liquid_mol_m3=value.rho_liquid,
        rho_vapor_mol_m3=value.rho_vapor,
        converged=converged
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities. A failed or supercritical solve is returned with
`converged=false`.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, K =
        _validate_core(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    cpack = _packing_coefficient(T, x, mv, sv, ev)
    rho_dense = 0.70 / cpack
    dense_value = _calc(T, rho_dense, x, mv, sv, ev, K)
    dense_pressure = rho_dense * R * T * dense_value.Z

    pressure_high = max(
        1.0e8,
        2.0 * abs(dense_pressure),
        R * T * 1.0e5
    )
    pressure_low = max(1.0e-6, pressure_high * 1.0e-14)
    pressures = exp.(
        range(log(pressure_low), log(pressure_high), length=120)
    )

    previous = nothing
    bracket = nothing
    best = nothing
    yseed = copy(x)

    for P in pressures
        value = _bubble_at_pressure(T, P, x, mv, sv, ev, K, yseed)
        if !value.valid
            continue
        end

        yseed = value.y
        if best === nothing ||
           abs(value.residual) < abs(best.value.residual)
            best = (P=P, value=value)
        end

        if abs(value.residual) < 1.0e-8
            return _bubble_result(P, value, true)
        end

        if previous !== nothing
            r1 = previous.value.residual
            r2 = value.residual
            if (r1 < 0.0 && r2 > 0.0) || (r1 > 0.0 && r2 < 0.0)
                bracket = (low=previous, high=(P=P, value=value))
                break
            end
        end
        previous = (P=P, value=value)
    end

    if bracket === nothing
        if best !== nothing && abs(best.value.residual) < 1.0e-6
            return _bubble_result(best.P, best.value, true)
        end
        return _failed_bubble(x)
    end

    low = bracket.low
    high = bracket.high
    best_local =
        abs(low.value.residual) < abs(high.value.residual) ? low : high

    for unused in 1:80
        midpoint_pressure = sqrt(low.P * high.P)
        midpoint_seed = 0.5 .* (low.value.y .+ high.value.y)
        midpoint = _bubble_at_pressure(
            T, midpoint_pressure, x, mv, sv, ev, K, midpoint_seed
        )

        if !midpoint.valid
            midpoint = _bubble_at_pressure(
                T, midpoint_pressure, x, mv, sv, ev, K, x
            )
            midpoint.valid || break
        end

        current = (P=midpoint_pressure, value=midpoint)
        if abs(midpoint.residual) < abs(best_local.value.residual)
            best_local = current
        end

        if abs(midpoint.residual) < 1.0e-8 ||
           log(high.P / low.P) < 1.0e-9
            return _bubble_result(midpoint_pressure, midpoint, true)
        end

        rlow = low.value.residual
        rmid = midpoint.residual
        if (rlow <= 0.0 && rmid >= 0.0) ||
           (rlow >= 0.0 && rmid <= 0.0)
            high = current
        else
            low = current
        end
    end

    if abs(best_local.value.residual) < 1.0e-6
        return _bubble_result(best_local.P, best_local.value, true)
    end
    return _failed_bubble(x)
end

end