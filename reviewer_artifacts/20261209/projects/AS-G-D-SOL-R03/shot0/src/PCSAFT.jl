module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.74045

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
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
    -4.00258494846342     3.89256733995307    -9.15585615297321
   -21.0035768148465    -17.2154716477721     20.6420759743972
    26.8556413626615    192.672264465249     -38.8044300520628
   206.551338406619    -161.826461648765      93.6267740770146
  -355.602356122079    -165.207693455561     -29.6669055851473
]

function _validated_inputs(T, x, m, sigma_A, epsilon_K, kij;
                           P = nothing, molar_mass = nothing)
    Tval = Float64(T)
    isfinite(Tval) && Tval > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("PC-SAFT implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))

    kij isa AbstractMatrix ||
        throw(DimensionMismatch("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-component square matrix"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol = 1.0e-12, rtol = 1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            kv[i, j] < 1.0 ||
                throw(ArgumentError("off-diagonal kij values must be less than one"))
            value = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = value
            kv[j, i] = value
        end
    end

    if P !== nothing
        pval = Float64(P)
        isfinite(pval) && pval > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end

    mmv = nothing
    if molar_mass !== nothing
        mmv = Float64.(collect(molar_mass))
        length(mmv) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
        all(isfinite, mmv) && all(v -> v > 0.0, mmv) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return Tval, xv, mv, sv, ev, kv, mmv
end

function _mixture(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    mbar = sum(x .* m)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for k in 1:7
        a[k] = ACOEF[k, 1] + f1 * ACOEF[k, 2] + f2 * ACOEF[k, 3]
        b[k] = BCOEF[k, 1] + f1 * BCOEF[k, 2] + f2 * BCOEF[k, 3]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        common = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    sum_xmd3 = sum(x .* m .* d.^3)
    eta_per_rho = (pi / 6.0) * AVOGADRO * 1.0e-30 * sum_xmd3

    return (; x, m, sigma, epsilon, kij, d, dij, mbar, a, b,
            order1, order2, eta_per_rho)
end

function _poly_and_eta_derivative(coeff, eta)
    value = 0.0
    derivative_eta_times_poly = 0.0
    power = 1.0
    for j in 0:6
        value += coeff[j + 1] * power
        derivative_eta_times_poly += (j + 1) * coeff[j + 1] * power
        power *= eta
    end
    return value, derivative_eta_times_poly
end

function _ares_z_from_mix(rho_mol_m3, mix)
    rho = Float64(rho_mol_m3)
    if rho == 0.0
        return (ares = 0.0, Z = 1.0, eta = 0.0)
    end

    rho_number = rho * AVOGADRO / ANGSTROM3_PER_M3
    x = mix.x
    m = mix.m
    d = mix.d
    n = length(x)

    zeta0 = 0.0
    zeta1 = 0.0
    zeta2 = 0.0
    zeta3 = 0.0
    for i in 1:n
        weight = (pi / 6.0) * rho_number * x[i] * m[i]
        zeta0 += weight
        zeta1 += weight * d[i]
        zeta2 += weight * d[i]^2
        zeta3 += weight * d[i]^3
    end
    eta = zeta3
    eta < MAX_ETA ||
        return (ares = NaN, Z = NaN, eta = eta)

    one_minus_eta = 1.0 - eta
    logterm = log1p(-eta)

    ahs = (
        3.0 * zeta1 * zeta2 / one_minus_eta +
        zeta2^3 / (zeta3 * one_minus_eta^2) +
        (zeta2^3 / zeta3^2 - zeta0) * logterm
    ) / zeta0

    gij = Matrix{Float64}(undef, n, n)
    dg_deta = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        q = mix.dij[i, j]
        gij[i, j] = 1.0 / one_minus_eta +
                    3.0 * q * zeta2 / one_minus_eta^2 +
                    2.0 * (q * zeta2)^2 / one_minus_eta^3

        dg_deta[i, j] =
            1.0 / one_minus_eta^2 +
            3.0 * q * zeta2 * (1.0 + eta) /
                (eta * one_minus_eta^3) +
            (q * zeta2 / one_minus_eta^2)^2 *
                (4.0 + 2.0 * eta) / eta
    end

    ahc = mix.mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    I1, detaI1 = _poly_and_eta_derivative(mix.a, eta)
    I2, detaI2 = _poly_and_eta_derivative(mix.b, eta)

    c1_denominator =
        1.0 +
        mix.mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mix.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((one_minus_eta) * (2.0 - eta))^2
    C1 = 1.0 / c1_denominator

    C2 = -C1^2 * (
        mix.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) /
            one_minus_eta^5 +
        (1.0 - mix.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
            ((one_minus_eta) * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rho_number * I1 * mix.order1 -
            pi * rho_number * mix.mbar * C1 * I2 * mix.order2
    ares = ahc + adisp

    zhs = mix.mbar * (
        eta / one_minus_eta +
        3.0 * zeta1 * zeta2 /
            (zeta0 * one_minus_eta^2) +
        zeta2^3 * (3.0 - eta) /
            (zeta0 * one_minus_eta^3)
    )

    zhc = 0.0
    for i in 1:n
        zhc += x[i] * (1.0 - m[i]) * eta *
               dg_deta[i, i] / gij[i, i]
    end

    zdisp = -2.0 * pi * rho_number * detaI1 * mix.order1 -
            pi * rho_number * mix.mbar *
            (C2 * I2 * eta + C1 * detaI2) * mix.order2

    Z = 1.0 + zhs + zhc + zdisp
    return (; ares, Z, eta)
end

function _pressure_from_mix(T, rho, mix)
    az = _ares_z_from_mix(rho, mix)
    P = az.Z * rho * R_GAS * T
    return (; P, az.Z, az.ares, az.eta)
end

function _pressure_at_eta(T, eta, mix)
    rho = eta / mix.eta_per_rho
    result = _pressure_from_mix(T, rho, mix)
    return result.P, rho, result
end

function _density_roots(T, Ptarget, mix)
    grid = Float64[0.0]
    append!(grid, 10.0 .^ collect(range(-12.0, -2.0; length = 150)))
    append!(grid, collect(range(0.0101, MAX_ETA; length = 340)))
    sort!(unique!(grid))

    brackets = Tuple{Float64,Float64}[]
    exact = Float64[]
    previous_eta = nothing
    previous_f = 0.0

    for eta in grid
        pcalc, _, _ = _pressure_at_eta(T, eta, mix)
        f = pcalc - Ptarget
        if !isfinite(f)
            previous_eta = nothing
            continue
        end
        if abs(f) <= max(1.0e-9 * Ptarget, 1.0e-5)
            push!(exact, eta)
        end
        if previous_eta !== nothing && signbit(f) != signbit(previous_f)
            push!(brackets, (previous_eta, eta))
        end
        previous_eta = eta
        previous_f = f
    end

    etaroots = copy(exact)
    for (left0, right0) in brackets
        left = left0
        right = right0
        fleft = _pressure_at_eta(T, left, mix)[1] - Ptarget

        for _ in 1:100
            middle = 0.5 * (left + right)
            fmiddle = _pressure_at_eta(T, middle, mix)[1] - Ptarget
            if !isfinite(fmiddle)
                right = middle
                continue
            end
            if abs(fmiddle) <= max(1.0e-11 * Ptarget, 1.0e-7) ||
               right - left <= 1.0e-13
                left = middle
                right = middle
                break
            elseif signbit(fmiddle) == signbit(fleft)
                left = middle
                fleft = fmiddle
            else
                right = middle
            end
        end
        push!(etaroots, 0.5 * (left + right))
    end

    sort!(etaroots)
    unique_roots = Float64[]
    for eta in etaroots
        if isempty(unique_roots) ||
           abs(eta - unique_roots[end]) >
               1.0e-8 * max(abs(eta), abs(unique_roots[end]), 1.0e-6)
            push!(unique_roots, eta)
        end
    end

    roots = NamedTuple[]
    unstable = NamedTuple[]
    for eta in unique_roots
        pcalc, rho, state = _pressure_at_eta(T, eta, mix)
        if !(isfinite(pcalc) && isfinite(state.Z) && isfinite(state.ares) &&
             state.Z > 0.0 && rho > 0.0)
            continue
        end

        h = max(1.0e-8, 1.0e-5 * eta)
        lo = max(0.0, eta - h)
        hi = min(MAX_ETA, eta + h)
        plo = _pressure_at_eta(T, lo, mix)[1]
        phi = _pressure_at_eta(T, hi, mix)[1]
        dpdeta = (phi - plo) / (hi - lo)
        gres_rt = state.ares + state.Z - 1.0 - log(state.Z)
        item = (; rho, eta, Z = state.Z, ares = state.ares,
                g = gres_rt, dpdeta)
        push!(unstable, item)
        if isfinite(dpdeta) && dpdeta > 0.0
            push!(roots, item)
        end
    end

    if isempty(roots)
        roots = unstable
    end
    sort!(roots; by = r -> r.rho)
    return roots
end

function _ares_at_q(T, rho, q, m, sigma, epsilon, kij)
    composition = [q, 1.0 - q]
    mix = _mixture(T, composition, m, sigma, epsilon, kij)
    return _ares_z_from_mix(rho, mix).ares
end

function _binary_composition_derivative(T, rho, x, m, sigma, epsilon, kij)
    q = x[1]
    h = 1.0e-5
    f(qvalue) = _ares_at_q(T, rho, qvalue, m, sigma, epsilon, kij)

    if q >= 2.0h && q <= 1.0 - 2.0h
        return (-f(q + 2.0h) + 8.0 * f(q + h) -
                8.0 * f(q - h) + f(q - 2.0h)) / (12.0h)
    elseif q < 2.0h
        step = min(h, (1.0 - q) / 2.1)
        step > 0.0 || return 0.0
        return (-3.0 * f(q) + 4.0 * f(q + step) -
                f(q + 2.0 * step)) / (2.0 * step)
    else
        step = min(h, q / 2.1)
        step > 0.0 || return 0.0
        return (3.0 * f(q) - 4.0 * f(q - step) +
                f(q - 2.0 * step)) / (2.0 * step)
    end
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, ares, Z)
    common = ares + Z - 1.0
    if length(x) == 1
        return [common - log(Z)]
    end

    derivative = _binary_composition_derivative(
        T, rho, x, m, sigma, epsilon, kij
    )
    q = x[1]
    mu1 = common + (1.0 - q) * derivative
    mu2 = common - q * derivative
    return [mu1 - log(Z), mu2 - log(Z)]
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(max(2.0e-5 * T, 1.0e-5), 0.2 * T)
    function f(temp)
        mix = _mixture(temp, x, m, sigma, epsilon, kij)
        return _ares_z_from_mix(rho, mix).ares
    end
    return (-f(T + 2.0h) + 8.0 * f(T + h) -
            8.0 * f(T - h) + f(T - 2.0h)) / (12.0h)
end

function _failed_state(n)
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

Evaluate non-associating PC-SAFT at a fixed molar density. Inputs use K,
mol/m^3, and angstrom for `sigma_A`. Results use Pa and J/mol.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, kv, _ =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))

    mix = _mixture(T, xv, mv, sv, ev, kv)
    state = _pressure_from_mix(T, rho, mix)
    good = isfinite(state.P) && isfinite(state.Z) &&
           isfinite(state.ares) && state.Z > 0.0 &&
           state.eta < MAX_ETA

    return (
        P_Pa = good ? state.P : NaN,
        Z = good ? state.Z : NaN,
        Ares_J_mol = good ? R_GAS * T * state.ares : NaN,
        converged = good
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous PC-SAFT state. `phase` is `"stable"`, `"vapor"`, or
`"liquid"`. All returned thermodynamic quantities use SI units.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, kv, mm =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                          P = P_Pa, molar_mass = molar_mass_g_mol)
    P = Float64(P_Pa)

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    mix = _mixture(T, xv, mv, sv, ev, kv)
    roots = _density_roots(T, P, mix)
    isempty(roots) && return _failed_state(length(xv))

    root = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        roots[argmin([item.g for item in roots])]
    end

    lnphi = _lnphi(T, root.rho, xv, mv, sv, ev, kv,
                   root.ares, root.Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    dadT = _temperature_derivative(T, root.rho, xv, mv, sv, ev, kv)

    Ares = R_GAS * T * root.ares
    Hres = R_GAS * T * (-T * dadT + root.Z - 1.0)
    Sres = R_GAS * (-T * dadT - root.ares + log(root.Z))
    average_molar_mass_kg_mol = sum(xv .* mm) / 1000.0
    rho_mass = root.rho * average_molar_mass_kg_mol

    good = all(isfinite, lnphi) && isfinite(Ares) &&
           isfinite(Hres) && isfinite(Sres) && root.Z > 0.0

    return (
        rho_mol_m3 = good ? root.rho : NaN,
        rho_mass_kg_m3 = good ? rho_mass : NaN,
        Z = good ? root.Z : NaN,
        Ares_J_mol = good ? Ares : NaN,
        Hres_J_mol = good ? Hres : NaN,
        Sres_J_mol_K = good ? Sres : NaN,
        phi = good ? phi : fill(NaN, length(xv)),
        lnphi = good ? lnphi : fill(NaN, length(xv)),
        converged = good
    )
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, which)
    mix = _mixture(T, x, m, sigma, epsilon, kij)
    roots = _density_roots(T, P, mix)
    isempty(roots) && return nothing
    root = which == :vapor ? first(roots) : last(roots)
    lnphi = _lnphi(T, root.rho, x, m, sigma, epsilon, kij,
                   root.ares, root.Z)
    all(isfinite, lnphi) || return nothing
    return (; rho = root.rho, lnphi)
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, yguess)
    liquid = _phase_state(T, P, x, m, sigma, epsilon, kij, :liquid)
    liquid === nothing && return nothing

    y = max.(Float64.(yguess), 0.0)
    sy = sum(y)
    y = sy > 0.0 ? y ./ sy : copy(x)

    last_sum = NaN
    vapor = nothing
    for _ in 1:100
        vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, :vapor)
        vapor === nothing && return nothing

        lnK = liquid.lnphi .- vapor.lnphi
        weights = x .* exp.(clamp.(lnK, -100.0, 100.0))
        total = sum(weights)
        isfinite(total) && total > 0.0 || return nothing
        ynew = weights ./ total
        last_sum = total

        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, :vapor)
            vapor === nothing && return nothing
            lnK = liquid.lnphi .- vapor.lnphi
            weights = x .* exp.(clamp.(lnK, -100.0, 100.0))
            last_sum = sum(weights)
            y = weights ./ last_sum
            break
        end
        y .= 0.5 .* y .+ 0.5 .* ynew
    end

    isfinite(last_sum) && last_sum > 0.0 || return nothing
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing

    return (
        residual = log(last_sum),
        y = y ./ sum(y),
        rhoL = liquid.rho,
        rhoV = vapor.rho
    )
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from fugacity equality.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, kv, _ =
        _validated_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                          molar_mass = molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    pressure_grid = 10.0 .^ collect(range(0.0, 9.3; length = 78))
    previous = nothing
    bracket = nothing
    yguess = copy(x)

    for P in pressure_grid
        result = _bubble_residual(T, P, x, mv, sv, ev, kv, yguess)
        result === nothing && continue
        yguess = result.y

        if abs(result.residual) < 1.0e-9
            return (
                P_Pa = P,
                y_vapor = result.y,
                rho_liquid_mol_m3 = result.rhoL,
                rho_vapor_mol_m3 = result.rhoV,
                converged = true
            )
        end

        if previous !== nothing &&
           signbit(previous.result.residual) != signbit(result.residual)
            bracket = (previous.P, P, previous.result, result)
            break
        end
        previous = (; P, result)
    end

    bracket === nothing && return _failed_bubble()
    Plo, Phi, rlo, rhi = bracket
    bestP = sqrt(Plo * Phi)
    best = nothing

    for _ in 1:80
        Pmid = sqrt(Plo * Phi)
        guess = abs(log(Pmid / Plo)) < abs(log(Phi / Pmid)) ?
                rlo.y : rhi.y
        rmid = _bubble_residual(T, Pmid, x, mv, sv, ev, kv, guess)
        rmid === nothing && return _failed_bubble()

        bestP = Pmid
        best = rmid
        if abs(rmid.residual) < 1.0e-9 ||
           abs(log(Phi / Plo)) < 1.0e-10
            break
        end

        if signbit(rmid.residual) == signbit(rlo.residual)
            Plo = Pmid
            rlo = rmid
        else
            Phi = Pmid
            rhi = rmid
        end
    end

    best === nothing && return _failed_bubble()
    good = abs(best.residual) < 1.0e-7 &&
           isfinite(bestP) && bestP > 0.0 &&
           all(isfinite, best.y) &&
           isfinite(best.rhoL) && isfinite(best.rhoV)

    return (
        P_Pa = good ? bestP : NaN,
        y_vapor = good ? best.y : [NaN, NaN],
        rho_liquid_mol_m3 = good ? best.rhoL : NaN,
        rho_vapor_mol_m3 = good ? best.rhoV : NaN,
        converged = good
    )
end

end