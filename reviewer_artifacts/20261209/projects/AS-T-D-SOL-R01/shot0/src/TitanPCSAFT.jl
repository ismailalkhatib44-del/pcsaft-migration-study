module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING_FRACTION = 0.7405
const ROOT_PACKING_LIMIT = 0.7404

const A0 = (
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.547362491,
    97.759208784,
   -159.59154087,
    91.297774084,
)
const A1 = (
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930,
)
const A2 = (
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
    13.776631870,
   -8.6728470368,
)
const B0 = (
    0.7240946941,
    2.2382791861,
   -4.0025849485,
   -21.003576815,
    26.855641363,
    206.55133841,
   -355.60235612,
)
const B1 = (
   -0.5755498075,
    0.6995095521,
    3.8925673390,
   -17.215471648,
    192.67226447,
   -161.82646165,
   -165.20769346,
)
const B2 = (
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
    20.642075974,
   -38.804430052,
    93.626774077,
   -29.666905585,
)

function _float_vector(values, label)
    result = try
        Float64.(collect(values))
    catch
        throw(ArgumentError("$label must be a vector of real numbers"))
    end
    isempty(result) && throw(ArgumentError("$label must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$label contains a non-finite value"))
    return result
end

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = try
        Float64(T_K)
    catch
        throw(ArgumentError("temperature must be a real number"))
    end
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xx = _float_vector(x, "x")
    mm = _float_vector(m, "m")
    sigma = _float_vector(sigma_A, "sigma_A")
    epsilon = _float_vector(epsilon_K, "epsilon_K")
    n = length(xx)

    length(mm) == n || throw(DimensionMismatch("m and x must have equal lengths"))
    length(sigma) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(epsilon) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal lengths"))

    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("at least one mole fraction must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> v > 0.0, sigma) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, epsilon) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a real matrix"))
    end
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be a square matrix matching x"))

    all(isfinite, K) || throw(ArgumentError("kij contains a non-finite value"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            scale = max(1.0, abs(K[i, j]), abs(K[j, i]))
            abs(K[i, j] - K[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xx, mm, sigma, epsilon, K
end

function _validate_molar_masses(values, n)
    masses = _float_vector(values, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have equal lengths"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be positive"))
    return masses
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _eta_coefficient(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * (AVOGADRO / ANGSTROM3_PER_M3) *
           sum(x .* m .* d.^3)
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon_pure, kij)
    rho_mol_m3 > 0.0 && isfinite(rho_mol_m3) ||
        throw(ArgumentError("molar density must be positive and finite"))

    ncomp = length(x)
    rho_number = rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3
    d = _diameters(T, sigma, epsilon_pure)
    mbar = sum(x .* m)

    zeta = zeros(Float64, 4)
    for power in 0:3
        zeta[power + 1] =
            (pi / 6.0) * rho_number * sum(x .* m .* d.^power)
    end
    z0, z1, z2, eta = zeta

    0.0 < eta < MAX_PACKING_FRACTION ||
        throw(DomainError(eta, "packing fraction lies outside the physical range"))
    om = 1.0 - eta

    gii = similar(x)
    rho_dgii = similar(x)
    for i in eachindex(x)
        halfd = 0.5 * d[i]
        gii[i] = 1.0 / om +
                 halfd * 3.0 * z2 / om^2 +
                 halfd^2 * 2.0 * z2^2 / om^3
        rho_dgii[i] = eta / om^2 +
                      halfd * (3.0 * z2 / om^2 +
                               6.0 * z2 * eta / om^3) +
                      halfd^2 * (4.0 * z2^2 / om^3 +
                                 6.0 * z2^2 * eta / om^4)
    end

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    Zhc = mbar * Zhs
    for i in eachindex(x)
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    ahs = (3.0 * z1 * z2 / om +
           z2^3 / (eta * om^2) +
           (z2^3 / eta^2 - z0) * log(om)) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    sigma_ij = Matrix{Float64}(undef, ncomp, ncomp)
    epsilon_ij = Matrix{Float64}(undef, ncomp, ncomp)
    for i in 1:ncomp, j in 1:ncomp
        sigma_ij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij[i, j] =
            sqrt(epsilon_pure[i] * epsilon_pure[j]) * (1.0 - kij[i, j])
        epsilon_ij[i, j] > 0.0 ||
            throw(DomainError(epsilon_ij[i, j],
                              "an unlike-segment energy is nonpositive"))
    end

    acoef = zeros(Float64, 7)
    bcoef = zeros(Float64, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    for q in 1:7
        acoef[q] = A0[q] + f1 * A1[q] + f2 * A2[q]
        bcoef[q] = B0[q] + f1 * B1[q] + f2 * B2[q]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for q in 0:6
        I1 += acoef[q + 1] * eta^q
        I2 += bcoef[q + 1] * eta^q
        detaI1 += acoef[q + 1] * (q + 1.0) * eta^q
        detaI2 += bcoef[q + 1] * (q + 1.0) * eta^q
    end

    C1 = inv(1.0 +
             mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
             (1.0 - mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (om^2 * (2.0 - eta)^2))

    C2 = -C1^2 *
         (mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
          (1.0 - mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (om^3 * (2.0 - eta)^3))

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        common = x[i] * x[j] * m[i] * m[j] * sigma_ij[i, j]^3
        reduced_energy = epsilon_ij[i, j] / T
        mix1 += common * reduced_energy
        mix2 += common * reduced_energy^2
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * mbar * C1 * I2 * mix2

    Zdisp = -2.0 * pi * rho_number * detaI1 * mix1 -
            pi * rho_number * mbar *
            (C1 * detaI2 + C2 * eta * I2) * mix2

    ares = ahc + adisp
    Z = 1.0 + Zhc + Zdisp
    P = rho_mol_m3 * R_GAS * T * Z

    all(isfinite, (ares, Z, P, eta)) ||
        throw(DomainError(eta, "PC-SAFT evaluation produced a non-finite result"))

    return (
        ares = ares,
        Z = Z,
        P = P,
        eta = eta,
        ahc = ahc,
        adisp = adisp,
        Zhc = Zhc,
        Zdisp = Zdisp,
    )
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(max(1.0e-4 * T, 1.0e-4), 0.1 * T)
    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _total_residual_helmholtz(delta, k, T, rho, x, m, sigma,
                                   epsilon, kij)
    amounts = copy(x)
    amounts[k] += delta
    minimum(amounts) >= 0.0 ||
        throw(DomainError(delta, "negative component amount in derivative"))
    ntotal = sum(amounts)
    ntotal > 0.0 || throw(DomainError(ntotal, "nonpositive total amount"))
    composition = amounts ./ ntotal
    shifted_density = rho * ntotal
    return ntotal *
           _core(T, shifted_density, composition, m, sigma, epsilon, kij).ares
end

function _residual_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = zeros(Float64, ncomp)
    h = 1.0e-5

    for k in 1:ncomp
        if x[k] > 2.0h
            fm2 = _total_residual_helmholtz(-2.0h, k, T, rho, x, m,
                                            sigma, epsilon, kij)
            fm1 = _total_residual_helmholtz(-h, k, T, rho, x, m,
                                            sigma, epsilon, kij)
            fp1 = _total_residual_helmholtz(h, k, T, rho, x, m,
                                            sigma, epsilon, kij)
            fp2 = _total_residual_helmholtz(2.0h, k, T, rho, x, m,
                                            sigma, epsilon, kij)
            result[k] = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
        else
            f0 = _total_residual_helmholtz(0.0, k, T, rho, x, m,
                                           sigma, epsilon, kij)
            f1 = _total_residual_helmholtz(h, k, T, rho, x, m,
                                           sigma, epsilon, kij)
            f2 = _total_residual_helmholtz(2.0h, k, T, rho, x, m,
                                           sigma, epsilon, kij)
            f3 = _total_residual_helmholtz(3.0h, k, T, rho, x, m,
                                           sigma, epsilon, kij)
            f4 = _total_residual_helmholtz(4.0h, k, T, rho, x, m,
                                           sigma, epsilon, kij)
            result[k] =
                (-25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
                 16.0 * f3 - 3.0 * f4) / (12.0h)
        end
    end
    return result
end

function _pressure_difference(eta, eta_coefficient, target_pressure,
                              T, x, m, sigma, epsilon, kij)
    return try
        rho = eta / eta_coefficient
        _core(T, rho, x, m, sigma, epsilon, kij).P - target_pressure
    catch
        NaN
    end
end

function _bisect_eta(f, lower, upper, flower, target_pressure)
    lo = lower
    hi = upper
    flo = flower
    mid = 0.5 * (lo + hi)

    for _ in 1:140
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        isfinite(fm) || return NaN

        if abs(fm) <= max(1.0e-6, 1.0e-11 * target_pressure) ||
           abs(hi - lo) <= 1.0e-13 * max(mid, 1.0e-8)
            return mid
        end

        if signbit(flo) != signbit(fm)
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end
    return mid
end

function _density_roots(T, target_pressure, x, m, sigma, epsilon, kij)
    eta_coefficient = _eta_coefficient(T, x, m, sigma, epsilon)
    ideal_eta = target_pressure * eta_coefficient / (R_GAS * T)
    eta_min = max(min(ideal_eta * 1.0e-6, 1.0e-7), 1.0e-18)

    grid = Float64[]
    for q in range(log10(eta_min), log10(0.02); length = 180)
        push!(grid, 10.0^q)
    end
    append!(grid, range(0.02001, ROOT_PACKING_LIMIT; length = 520))
    sort!(unique!(grid))

    f(eta) = _pressure_difference(eta, eta_coefficient, target_pressure,
                                  T, x, m, sigma, epsilon, kij)

    eta_roots = Float64[]
    have_previous = false
    previous_eta = 0.0
    previous_value = 0.0

    for eta in grid
        value = f(eta)
        if !isfinite(value)
            have_previous = false
            continue
        end

        if have_previous
            if value == 0.0
                push!(eta_roots, eta)
            elseif previous_value == 0.0
                push!(eta_roots, previous_eta)
            elseif signbit(previous_value) != signbit(value)
                root = _bisect_eta(f, previous_eta, eta, previous_value,
                                   target_pressure)
                isfinite(root) && push!(eta_roots, root)
            end
        end

        previous_eta = eta
        previous_value = value
        have_previous = true
    end

    sort!(eta_roots)
    distinct = Float64[]
    for eta in eta_roots
        if isempty(distinct) ||
           abs(eta - distinct[end]) >
           1.0e-9 * max(abs(eta), abs(distinct[end]), 1.0e-6)
            push!(distinct, eta)
        end
    end

    return distinct ./ eta_coefficient
end

function _failed_state(n, selected_phase)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        selected_phase = selected_phase,
        converged = false,
    )
end

function _properties_at_density(T, rho, x, m, sigma, epsilon, masses, kij,
                                selected_phase)
    core = _core(T, rho, x, m, sigma, epsilon, kij)
    core.Z > 0.0 ||
        return _failed_state(length(x), selected_phase)

    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    chemical_potential =
        _residual_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    lnphi = chemical_potential .- log(core.Z)
    phi = exp.(lnphi)

    Ares = R_GAS * T * core.ares
    Hres = R_GAS * T * (-T * dadt + core.Z - 1.0)
    Sres = -R_GAS * (core.ares + T * dadt)
    mean_molar_mass_kg_mol = sum(x .* masses) * 1.0e-3

    success = all(isfinite, lnphi) &&
              all(isfinite, phi) &&
              all(isfinite, (Ares, Hres, Sres, core.Z, rho))

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * mean_molar_mass_kg_mol,
        Z = core.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        selected_phase = selected_phase,
        converged = success,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. Inputs use
kelvin, mol/m^3, and angstrom for `sigma_A`. The returned residual Helmholtz
energy is in J/mol.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, sigma, epsilon, K =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = try
        Float64(rho_mol_m3)
    catch
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    end
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    core = _core(T, rho, xx, mm, sigma, epsilon, K)
    return (
        P_Pa = core.P,
        Z = core.Z,
        Ares_J_mol = R_GAS * T * core.ares,
        converged = all(isfinite, (core.P, core.Z, core.ares)),
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"vapor"`,
`"liquid"`, or `"stable"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, sigma, epsilon, K =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = _validate_molar_masses(molar_mass_g_mol, length(xx))

    pressure = try
        Float64(P_Pa)
    catch
        throw(ArgumentError("P_Pa must be a real number"))
    end
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    requested_phase = lowercase(String(phase))
    requested_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, pressure, xx, mm, sigma, epsilon, K)
    isempty(roots) && return _failed_state(length(xx), requested_phase)

    selected_density = if requested_phase == "vapor"
        first(roots)
    elseif requested_phase == "liquid"
        last(roots)
    else
        best_density = first(roots)
        best_gibbs = Inf
        for rho in roots
            core = _core(T, rho, xx, mm, sigma, epsilon, K)
            if core.Z > 0.0
                gres = core.ares + core.Z - 1.0 - log(core.Z)
                if gres < best_gibbs
                    best_gibbs = gres
                    best_density = rho
                end
            end
        end
        best_density
    end

    result = _properties_at_density(T, selected_density, xx, mm, sigma,
                                    epsilon, masses, K, requested_phase)
    if result.converged
        calculated_pressure =
            result.rho_mol_m3 * R_GAS * T * result.Z
        if abs(calculated_pressure - pressure) >
           max(1.0e-3, 1.0e-8 * pressure)
            return _failed_state(length(xx), requested_phase)
        end
    end
    return result
end

function _pure_saturation_residual(T, pressure, m, sigma, epsilon)
    x = [1.0]
    K = zeros(1, 1)
    roots = _density_roots(T, pressure, x, m, sigma, epsilon, K)
    if length(roots) < 2 ||
       last(roots) <= 1.0001 * first(roots)
        return (ok = false, residual = NaN, rho_v = NaN, rho_l = NaN)
    end

    rho_v = first(roots)
    rho_l = last(roots)
    vapor = _core(T, rho_v, x, m, sigma, epsilon, K)
    liquid = _core(T, rho_l, x, m, sigma, epsilon, K)
    if vapor.Z <= 0.0 || liquid.Z <= 0.0
        return (ok = false, residual = NaN, rho_v = NaN, rho_l = NaN)
    end

    lnphi_v = vapor.ares + vapor.Z - 1.0 - log(vapor.Z)
    lnphi_l = liquid.ares + liquid.Z - 1.0 - log(liquid.Z)
    return (
        ok = true,
        residual = lnphi_l - lnphi_v,
        rho_v = rho_v,
        rho_l = rho_l,
    )
end

function _pure_saturation(T, mvalue, sigmavalue, epsilonvalue)
    m = [mvalue]
    sigma = [sigmavalue]
    epsilon = [epsilonvalue]

    previous_ok = false
    previous_q = 0.0
    previous_residual = 0.0
    bracket = nothing

    for q in range(log(1.0e-2), log(1.0e8); length = 180)
        pressure = exp(q)
        state = _pure_saturation_residual(T, pressure, m, sigma, epsilon)
        if state.ok
            if state.residual == 0.0
                bracket = (q, q)
                break
            elseif previous_ok &&
                   signbit(previous_residual) != signbit(state.residual)
                bracket = (previous_q, q)
                break
            end
            previous_ok = true
            previous_q = q
            previous_residual = state.residual
        else
            previous_ok = false
        end
    end

    bracket === nothing &&
        return (ok = false, P = NaN, rho_v = NaN, rho_l = NaN)

    qlo, qhi = bracket
    if qlo != qhi
        slo = _pure_saturation_residual(T, exp(qlo), m, sigma, epsilon)
        slo.ok ||
            return (ok = false, P = NaN, rho_v = NaN, rho_l = NaN)
        flo = slo.residual

        for _ in 1:100
            qmid = 0.5 * (qlo + qhi)
            smid = _pure_saturation_residual(T, exp(qmid), m, sigma, epsilon)
            smid.ok ||
                return (ok = false, P = NaN, rho_v = NaN, rho_l = NaN)

            if abs(smid.residual) <= 1.0e-10 ||
               abs(qhi - qlo) <= 1.0e-11
                qlo = qmid
                qhi = qmid
                break
            end

            if signbit(flo) != signbit(smid.residual)
                qhi = qmid
            else
                qlo = qmid
                flo = smid.residual
            end
        end
    end

    pressure = exp(0.5 * (qlo + qhi))
    final_state = _pure_saturation_residual(T, pressure, m, sigma, epsilon)
    final_state.ok ||
        return (ok = false, P = NaN, rho_v = NaN, rho_l = NaN)

    return (
        ok = true,
        P = pressure,
        rho_v = final_state.rho_v,
        rho_l = final_state.rho_l,
    )
end

function _logistic(w)
    if w >= 0.0
        return 1.0 / (1.0 + exp(-w))
    else
        ew = exp(w)
        return ew / (1.0 + ew)
    end
end

function _bubble_residual(q, w, T, x, m, sigma, epsilon, kij)
    pressure = exp(q)
    y1 = _logistic(w)
    y = [y1, 1.0 - y1]

    liquid_roots = _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    vapor_roots = _density_roots(T, pressure, y, m, sigma, epsilon, kij)
    if isempty(liquid_roots) || isempty(vapor_roots)
        return (ok = false, r1 = NaN, r2 = NaN,
                P = pressure, y = y, rho_l = NaN, rho_v = NaN)
    end

    rho_l = last(liquid_roots)
    rho_v = first(vapor_roots)
    if rho_l <= 1.00001 * rho_v
        return (ok = false, r1 = NaN, r2 = NaN,
                P = pressure, y = y, rho_l = rho_l, rho_v = rho_v)
    end

    core_l = _core(T, rho_l, x, m, sigma, epsilon, kij)
    core_v = _core(T, rho_v, y, m, sigma, epsilon, kij)
    if core_l.Z <= 0.0 || core_v.Z <= 0.0
        return (ok = false, r1 = NaN, r2 = NaN,
                P = pressure, y = y, rho_l = rho_l, rho_v = rho_v)
    end

    mu_l = _residual_chemical_potentials(T, rho_l, x, m, sigma,
                                         epsilon, kij)
    mu_v = _residual_chemical_potentials(T, rho_v, y, m, sigma,
                                         epsilon, kij)
    lnphi_l = mu_l .- log(core_l.Z)
    lnphi_v = mu_v .- log(core_v.Z)

    r1 = log(x[1]) + lnphi_l[1] - log(y[1]) - lnphi_v[1]
    r2 = log(x[2]) + lnphi_l[2] - log(y[2]) - lnphi_v[2]

    return (
        ok = all(isfinite, (r1, r2)),
        r1 = r1,
        r2 = r2,
        P = pressure,
        y = y,
        rho_l = rho_l,
        rho_v = rho_v,
    )
end

function _bubble_jacobian_column(q, w, column, h, base, T, x, m,
                                 sigma, epsilon, kij)
    if column == 1
        plus = _bubble_residual(q + h, w, T, x, m, sigma, epsilon, kij)
        minus = _bubble_residual(q - h, w, T, x, m, sigma, epsilon, kij)
    else
        plus = _bubble_residual(q, w + h, T, x, m, sigma, epsilon, kij)
        minus = _bubble_residual(q, w - h, T, x, m, sigma, epsilon, kij)
    end

    if plus.ok && minus.ok
        return (
            ok = true,
            d1 = (plus.r1 - minus.r1) / (2.0h),
            d2 = (plus.r2 - minus.r2) / (2.0h),
        )
    elseif plus.ok
        return (
            ok = true,
            d1 = (plus.r1 - base.r1) / h,
            d2 = (plus.r2 - base.r2) / h,
        )
    elseif minus.ok
        return (
            ok = true,
            d1 = (base.r1 - minus.r1) / h,
            d2 = (base.r2 - minus.r2) / h,
        )
    else
        return (ok = false, d1 = NaN, d2 = NaN)
    end
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of component
fugacities. Density outputs use mol/m^3 and pressure uses Pa.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, sigma, epsilon, K =
        _validate_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires exactly two components"))
    _validate_molar_masses(molar_mass_g_mol, 2)

    active = count(v -> v > 1.0e-14, x)
    if active == 1
        component = something(findfirst(v -> v > 1.0e-14, x), 1)
        saturation =
            _pure_saturation(T, mm[component], sigma[component],
                             epsilon[component])
        saturation.ok || return _failed_bubble()

        roots = _density_roots(T, saturation.P, x, mm, sigma, epsilon, K)
        length(roots) >= 2 || return _failed_bubble()
        return (
            P_Pa = saturation.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = last(roots),
            rho_vapor_mol_m3 = first(roots),
            converged = true,
        )
    end

    sat1 = _pure_saturation(T, mm[1], sigma[1], epsilon[1])
    sat2 = _pure_saturation(T, mm[2], sigma[2], epsilon[2])

    p1 = sat1.ok ? sat1.P : 5.0e6
    p2 = sat2.ok ? sat2.P : 5.0e6
    pressure_guess = clamp(x[1] * p1 + x[2] * p2, 1.0e-2, 1.0e9)

    weights = [x[1] * p1, x[2] * p2]
    if sum(weights) > 0.0
        y_guess = clamp(weights[1] / sum(weights), 1.0e-6, 1.0 - 1.0e-6)
    else
        y_guess = clamp(x[1], 1.0e-6, 1.0 - 1.0e-6)
    end

    pressure_seeds = unique(clamp.(
        [pressure_guess, 0.4 * pressure_guess, 2.5 * pressure_guess,
         1.0e4, 1.0e5, 1.0e6, 1.0e7],
        1.0e-2, 1.0e9,
    ))
    y_seeds = unique(clamp.(
        [y_guess, x[1], 0.05, 0.25, 0.5, 0.75, 0.95],
        1.0e-6, 1.0 - 1.0e-6,
    ))

    for pressure_seed in pressure_seeds
        for y_seed in y_seeds
            q = log(pressure_seed)
            w = log(y_seed / (1.0 - y_seed))
            state = _bubble_residual(q, w, T, x, mm, sigma, epsilon, K)

            for _ in 1:35
                state.ok || break
                residual_norm = max(abs(state.r1), abs(state.r2))
                if residual_norm <= 1.0e-8
                    return (
                        P_Pa = state.P,
                        y_vapor = state.y ./ sum(state.y),
                        rho_liquid_mol_m3 = state.rho_l,
                        rho_vapor_mol_m3 = state.rho_v,
                        converged = true,
                    )
                end

                jq = _bubble_jacobian_column(q, w, 1, 1.0e-4, state,
                                             T, x, mm, sigma, epsilon, K)
                jw = _bubble_jacobian_column(q, w, 2, 1.0e-4, state,
                                             T, x, mm, sigma, epsilon, K)
                jq.ok && jw.ok || break

                determinant = jq.d1 * jw.d2 - jw.d1 * jq.d2
                isfinite(determinant) && abs(determinant) > 1.0e-12 || break

                delta_q =
                    (-state.r1 * jw.d2 + jw.d1 * state.r2) / determinant
                delta_w =
                    (-jq.d1 * state.r2 + state.r1 * jq.d2) / determinant
                delta_q = clamp(delta_q, -2.0, 2.0)
                delta_w = clamp(delta_w, -4.0, 4.0)

                accepted = false
                for line_search in 0:12
                    fraction = 0.5^line_search
                    trial_q = clamp(q + fraction * delta_q,
                                    log(1.0e-2), log(1.0e9))
                    trial_w = clamp(w + fraction * delta_w, -25.0, 25.0)
                    trial = _bubble_residual(trial_q, trial_w, T, x, mm,
                                             sigma, epsilon, K)
                    if trial.ok &&
                       max(abs(trial.r1), abs(trial.r2)) < residual_norm
                        q = trial_q
                        w = trial_w
                        state = trial
                        accepted = true
                        break
                    end
                end
                accepted || break
            end

            if state.ok && max(abs(state.r1), abs(state.r2)) <= 1.0e-6
                return (
                    P_Pa = state.P,
                    y_vapor = state.y ./ sum(state.y),
                    rho_liquid_mol_m3 = state.rho_l,
                    rho_vapor_mol_m3 = state.rho_v,
                    converged = true,
                )
            end
        end
    end

    return _failed_bubble()
end

end