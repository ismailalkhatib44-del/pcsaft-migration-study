__precompile__(true)

module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const GAS_CONSTANT = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))

# Rows correspond to powers 0:6. Columns are the 0, 1, and 2
# chain-length coefficients in Gross and Sadowski, Table 1.
const A_COEFFICIENTS = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const B_COEFFICIENTS = [
     0.72409469413165    -0.57554980753450     0.09768831158356;
     2.23827918609380     0.69950955214436    -0.25575749816100;
    -4.00258494846342     3.89256733895307    -9.15585615301921;
   -21.0035768148465    -17.2154716477721     20.6420759743972;
    26.8556413626615    192.672264465249     -38.8044300520624;
   206.551338406619    -161.826461652856      93.6267740769660;
  -355.602356122079    -165.207693455561     -29.6669055851473
]

function _normalize_composition(x, n::Int)
    length(x) == n ||
        throw(ArgumentError("composition and parameter vectors must have equal length"))
    xv = Float64.(collect(x))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    total = sum(xv)
    total > 0.0 || throw(ArgumentError("composition must have positive sum"))
    xv ./= total
    return xv
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij;
                  P_Pa=nothing, molar_mass=nothing)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(mv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("m, sigma_A, and epsilon_K dimensions must agree"))
    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("energy parameters must be finite and positive"))

    xv = _normalize_composition(x, n)

    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n-by-n matrix"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    pressure = nothing
    if P_Pa !== nothing
        pressure = Float64(P_Pa)
        isfinite(pressure) && pressure > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end

    masses = nothing
    if molar_mass !== nothing
        masses = Float64.(collect(molar_mass))
        length(masses) == n ||
            throw(ArgumentError("molar-mass vector has the wrong length"))
        all(isfinite, masses) && all(v -> v > 0.0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return (T=T, x=xv, m=mv, sigma=sv, epsilon=ev, kij=kv,
            P=pressure, masses=masses)
end

function _chain_coefficients(mean_m)
    f1 = 1.0 - 1.0 / mean_m
    f2 = f1 * (1.0 - 2.0 / mean_m)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for i in 1:7
        a[i] = A_COEFFICIENTS[i, 1] +
               f1 * A_COEFFICIENTS[i, 2] +
               f2 * A_COEFFICIENTS[i, 3]
        b[i] = B_COEFFICIENTS[i, 1] +
               f1 * B_COEFFICIENTS[i, 2] +
               f2 * B_COEFFICIENTS[i, 3]
    end
    return a, b
end

"""
Internal PC-SAFT evaluation at fixed molar density.

The residual Helmholtz energy is returned as Ares/(nRT). Density is
converted to molecular number density in inverse cubic angstrom.
"""
function _eos(T, rho_mol, x, m, sigma, epsilon, kij)
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return nothing
    end

    n = length(x)
    rho_number = rho_mol * AVOGADRO * 1.0e-30

    diameter = Vector{Float64}(undef, n)
    for i in 1:n
        diameter[i] =
            sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    moments = zeros(Float64, 4)
    for power in 0:3
        moments[power + 1] =
            sum(x[i] * m[i] * diameter[i]^power for i in 1:n)
    end

    factor = (pi / 6.0) * rho_number
    z0 = factor * moments[1]
    z1 = factor * moments[2]
    z2 = factor * moments[3]
    eta = factor * moments[4]

    if !(isfinite(eta) && eta > 0.0 && eta < ETA_LIMIT)
        return nothing
    end

    mean_m = moments[1]
    one_minus_eta = 1.0 - eta
    invw = 1.0 / one_minus_eta

    gdiag = Vector{Float64}(undef, n)
    dgdiag = Vector{Float64}(undef, n)
    for i in 1:n
        dij = 0.5 * diameter[i]
        gdiag[i] =
            invw +
            3.0 * dij * z2 * invw^2 +
            2.0 * (dij * z2)^2 * invw^3

        dgdiag[i] =
            invw^2 +
            3.0 * dij * z2 * (1.0 + eta) /
                (eta * one_minus_eta^3) +
            (dij * z2 / one_minus_eta^2)^2 *
                (4.0 + 2.0 * eta) / eta
    end

    ahs = mean_m * (
        3.0 * z1 * z2 * invw +
        z2^3 / eta * invw^2 +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    ahc = ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    zhs = mean_m * (
        eta * invw +
        3.0 * z1 * z2 / z0 * invw^2 +
        z2^3 / z0 * (3.0 - eta) * invw^3
    )

    zhc = zhs
    for i in 1:n
        zhc += x[i] * (1.0 - m[i]) *
               eta * dgdiag[i] / gdiag[i]
    end

    acoef, bcoef = _chain_coefficients(mean_m)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 0:6
        eta_power = eta^j
        I1 += acoef[j + 1] * eta_power
        I2 += bcoef[j + 1] * eta_power
        d_eta_I1 += (j + 1.0) * acoef[j + 1] * eta_power
        d_eta_I2 += (j + 1.0) * bcoef[j + 1] * eta_power
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigma_ij = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_energy = epsilon_ij / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    cden =
        1.0 +
        mean_m * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mean_m) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (one_minus_eta * (2.0 - eta))^2
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mean_m * (-4.0 * eta^2 + 20.0 * eta + 8.0) /
            one_minus_eta^5 +
        (1.0 - mean_m) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus_eta * (2.0 - eta))^3
    )

    adisp =
        -2.0 * pi * rho_number * I1 * order1 -
        pi * rho_number * mean_m * C1 * I2 * order2

    zdisp =
        -2.0 * pi * rho_number * d_eta_I1 * order1 -
        pi * rho_number * mean_m * order2 *
        (C2 * I2 * eta + C1 * d_eta_I2)

    ares = ahc + adisp
    Z = 1.0 + zhc + zdisp

    if !(isfinite(ares) && isfinite(Z))
        return nothing
    end

    return (ares=ares, Z=Z, eta=eta, diameter=diameter,
            ahc=ahc, adisp=adisp, zhc=zhc, zdisp=zdisp)
end

function _ares_value(T, rho, x, m, sigma, epsilon, kij)
    result = _eos(T, rho, x, m, sigma, epsilon, kij)
    result === nothing && return NaN
    return result.ares
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    diameter_moment = 0.0
    for i in eachindex(x)
        d = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        diameter_moment += x[i] * m[i] * d^3
    end
    denominator =
        (pi / 6.0) * AVOGADRO * 1.0e-30 * diameter_moment
    return eta / denominator
end

function _calculated_pressure(T, rho, x, m, sigma, epsilon, kij)
    result = _eos(T, rho, x, m, sigma, epsilon, kij)
    result === nothing && return NaN
    return result.Z * rho * GAS_CONSTANT * T
end

function _eta_grid()
    values = Float64[]
    for q in range(log(1.0e-12), log(0.05), length=150)
        push!(values, exp(q))
    end
    for eta in range(0.05, ETA_LIMIT * (1.0 - 1.0e-8), length=520)
        if isempty(values) || eta > values[end]
            push!(values, eta)
        end
    end
    return values
end

function _bisect_density_root(T, target_pressure, x, m, sigma,
                              epsilon, kij, eta_left, eta_right)
    left = eta_left
    right = eta_right
    rho_left = _rho_from_eta(T, left, x, m, sigma, epsilon)
    fleft =
        _calculated_pressure(T, rho_left, x, m, sigma, epsilon, kij) -
        target_pressure

    for iteration in 1:120
        middle = 0.5 * (left + right)
        rho_middle = _rho_from_eta(T, middle, x, m, sigma, epsilon)
        fmiddle =
            _calculated_pressure(T, rho_middle, x, m, sigma,
                                 epsilon, kij) - target_pressure

        if !isfinite(fmiddle)
            right = middle
            continue
        end
        if abs(fmiddle) <= max(1.0e-10 * target_pressure, 1.0e-5) ||
           abs(right - left) <= 1.0e-13
            return rho_middle
        end
        if signbit(fleft) == signbit(fmiddle)
            left = middle
            fleft = fmiddle
        else
            right = middle
        end
    end

    eta = 0.5 * (left + right)
    return _rho_from_eta(T, eta, x, m, sigma, epsilon)
end

function _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    roots = Float64[]
    previous_eta = NaN
    previous_value = NaN

    for eta in _eta_grid()
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        value =
            _calculated_pressure(T, rho, x, m, sigma, epsilon, kij) -
            pressure
        if !isfinite(value)
            previous_eta = NaN
            previous_value = NaN
            continue
        end

        if isfinite(previous_value)
            if value == 0.0
                push!(roots, rho)
            elseif signbit(value) != signbit(previous_value)
                push!(roots,
                      _bisect_density_root(T, pressure, x, m, sigma,
                                           epsilon, kij,
                                           previous_eta, eta))
            end
        end
        previous_eta = eta
        previous_value = value
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
               1.0e-7 * max(root, unique_roots[end], 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    selector = lowercase(String(phase))
    if selector == "vapor"
        return first(roots)
    elseif selector == "liquid"
        return last(roots)
    elseif selector != "stable"
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end

    best_density = first(roots)
    best_gibbs = Inf
    for rho in roots
        result = _eos(T, rho, x, m, sigma, epsilon, kij)
        if result !== nothing && result.Z > 0.0
            # Appendix A.50: residual Gibbs energy at fixed T and P.
            gres = result.ares + (result.Z - 1.0) - log(result.Z)
            if gres < best_gibbs
                best_gibbs = gres
                best_density = rho
            end
        end
    end
    return best_density
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    step = max(1.0e-4, 1.0e-3 * T)
    if T - 2.0 * step <= 0.0
        step = 0.2 * T
    end

    fm2 = _ares_value(T - 2.0 * step, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_value(T - step, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_value(T + step, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_value(T + 2.0 * step, rho, x, m, sigma, epsilon, kij)

    all(isfinite, (fm2, fm1, fp1, fp2)) || return NaN
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) /
           (12.0 * step)
end

function _ln_fugacity_coefficients(T, rho, x, m, sigma, epsilon, kij)
    base = _eos(T, rho, x, m, sigma, epsilon, kij)
    if base === nothing || !(base.Z > 0.0)
        return fill(NaN, length(x))
    end

    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    step = 1.0e-5

    function total_residual(delta, component)
        mole_numbers = copy(x)
        mole_numbers[component] += delta
        any(v -> v < 0.0, mole_numbers) && return NaN
        ntotal = sum(mole_numbers)
        ntotal > 0.0 || return NaN
        composition = mole_numbers ./ ntotal
        density = rho * ntotal
        value =
            _ares_value(T, density, composition, m, sigma, epsilon, kij)
        return ntotal * value
    end

    for k in 1:ncomp
        chemical_potential = NaN
        if x[k] > 2.0 * step
            fm2 = total_residual(-2.0 * step, k)
            fm1 = total_residual(-step, k)
            fp1 = total_residual(step, k)
            fp2 = total_residual(2.0 * step, k)
            if all(isfinite, (fm2, fm1, fp1, fp2))
                chemical_potential =
                    (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) /
                    (12.0 * step)
            end
        else
            f0 = total_residual(0.0, k)
            f1 = total_residual(step, k)
            f2 = total_residual(2.0 * step, k)
            f3 = total_residual(3.0 * step, k)
            f4 = total_residual(4.0 * step, k)
            if all(isfinite, (f0, f1, f2, f3, f4))
                chemical_potential =
                    (-25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
                     16.0 * f3 - 3.0 * f4) / (12.0 * step)
            end
        end
        result[k] = chemical_potential - log(base.Z)
    end

    return result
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

function _state_at_density(T, rho, x, m, sigma, epsilon, masses, kij)
    eos = _eos(T, rho, x, m, sigma, epsilon, kij)
    eos === nothing && return _failed_state(length(x))
    eos.Z > 0.0 || return _failed_state(length(x))

    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    lnphi = _ln_fugacity_coefficients(T, rho, x, m, sigma, epsilon, kij)
    if !isfinite(dadt) || !all(isfinite, lnphi)
        return _failed_state(length(x))
    end

    Ares = GAS_CONSTANT * T * eos.ares
    Hres =
        GAS_CONSTANT * T *
        (-T * dadt + (eos.Z - 1.0))
    Sres =
        GAS_CONSTANT *
        (-T * dadt - eos.ares + log(eos.Z))

    mean_molar_mass_g_mol =
        sum(x[i] * masses[i] for i in eachindex(x))
    mass_density = rho * mean_molar_mass_g_mol / 1000.0
    phi = [exp(clamp(value, -700.0, 700.0)) for value in lnphi]

    valid =
        all(isfinite, (rho, mass_density, eos.Z, Ares, Hres, Sres)) &&
        all(isfinite, phi)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=eos.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=valid
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units
are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                           epsilon_K, kij)
    prepared =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    eos = _eos(prepared.T, rho, prepared.x, prepared.m,
               prepared.sigma, prepared.epsilon, prepared.kij)
    if eos === nothing || !(eos.Z > 0.0)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end

    pressure = eos.Z * rho * GAS_CONSTANT * prepared.T
    Ares = GAS_CONSTANT * prepared.T * eos.ares
    valid = all(isfinite, (pressure, eos.Z, Ares)) && pressure > 0.0
    return (
        P_Pa=pressure,
        Z=eos.Z,
        Ares_J_mol=Ares,
        converged=valid
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Calculate a homogeneous non-associating PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    prepared =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij;
                 P_Pa=P_Pa, molar_mass=molar_mass_g_mol)

    selector = lowercase(String(phase))
    selector in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots =
        _density_roots(prepared.T, prepared.P, prepared.x, prepared.m,
                       prepared.sigma, prepared.epsilon, prepared.kij)
    rho =
        _select_density(roots, selector, prepared.T, prepared.x,
                        prepared.m, prepared.sigma, prepared.epsilon,
                        prepared.kij)
    rho === nothing && return _failed_state(length(prepared.x))

    state =
        _state_at_density(prepared.T, rho, prepared.x, prepared.m,
                          prepared.sigma, prepared.epsilon,
                          prepared.masses, prepared.kij)
    state.converged || return state

    calculated =
        state.Z * state.rho_mol_m3 * GAS_CONSTANT * prepared.T
    if abs(calculated - prepared.P) >
       max(1.0e-7 * prepared.P, 1.0e-2)
        return merge(state, (converged=false,))
    end
    return state
end

function _bubble_residual(T, pressure, x, m, sigma, epsilon, kij;
                          initial_y=x)
    liquid_roots = _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    length(liquid_roots) >= 2 || return nothing
    rho_liquid = last(liquid_roots)

    lnphi_liquid =
        _ln_fugacity_coefficients(T, rho_liquid, x, m, sigma,
                                  epsilon, kij)
    all(isfinite, lnphi_liquid) || return nothing

    y = copy(initial_y)
    y ./= sum(y)

    for iteration in 1:120
        vapor_roots =
            _density_roots(T, pressure, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return nothing
        rho_vapor = first(vapor_roots)
        rho_liquid > 1.001 * rho_vapor || return nothing

        lnphi_vapor =
            _ln_fugacity_coefficients(T, rho_vapor, y, m, sigma,
                                      epsilon, kij)
        all(isfinite, lnphi_vapor) || return nothing

        raw = Vector{Float64}(undef, 2)
        for i in 1:2
            logK = clamp(lnphi_liquid[i] - lnphi_vapor[i], -80.0, 80.0)
            raw[i] = x[i] * exp(logK)
        end
        total = sum(raw)
        isfinite(total) && total > 0.0 || return nothing
        next_y = raw ./ total

        if maximum(abs.(next_y .- y)) < 1.0e-10
            return (
                residual=log(total),
                y=next_y,
                rho_liquid=rho_liquid,
                rho_vapor=rho_vapor
            )
        end

        y = 0.5 .* y .+ 0.5 .* next_y
        y ./= sum(y)
    end

    return nothing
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

function _bubble_result(pressure, data, converged)
    return (
        P_Pa=pressure,
        y_vapor=data.y ./ sum(data.y),
        rho_liquid_mol_m3=data.rho_liquid,
        rho_vapor_mol_m3=data.rho_vapor,
        converged=converged
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point. The returned liquid and
vapor densities are in mol/m^3 and pressure is in Pa.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    prepared =
        _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                 molar_mass=molar_mass_g_mol)
    length(prepared.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    previous_pressure = NaN
    previous_data = nothing
    bracket = nothing

    for logpressure in range(log(1.0e-2), log(1.0e10), length=120)
        pressure = exp(logpressure)
        data =
            _bubble_residual(prepared.T, pressure, prepared.x,
                             prepared.m, prepared.sigma,
                             prepared.epsilon, prepared.kij)
        if data === nothing || !isfinite(data.residual)
            previous_pressure = NaN
            previous_data = nothing
            continue
        end

        if abs(data.residual) < 1.0e-8
            return _bubble_result(pressure, data, true)
        end

        if previous_data !== nothing &&
           signbit(previous_data.residual) != signbit(data.residual)
            bracket =
                (previous_pressure, pressure, previous_data, data)
            break
        end

        previous_pressure = pressure
        previous_data = data
    end

    bracket === nothing && return _failed_bubble()

    lower_pressure, upper_pressure, lower_data, upper_data = bracket
    best_pressure = NaN
    best_data = nothing

    for iteration in 1:90
        midpoint_log =
            0.5 * (log(lower_pressure) + log(upper_pressure))
        pressure = exp(midpoint_log)
        data =
            _bubble_residual(prepared.T, pressure, prepared.x,
                             prepared.m, prepared.sigma,
                             prepared.epsilon, prepared.kij)
        data === nothing && return _failed_bubble()

        best_pressure = pressure
        best_data = data
        if abs(data.residual) < 1.0e-8 ||
           abs(log(upper_pressure / lower_pressure)) < 1.0e-10
            return _bubble_result(pressure, data,
                                  abs(data.residual) < 1.0e-6)
        end

        if signbit(data.residual) == signbit(lower_data.residual)
            lower_pressure = pressure
            lower_data = data
        else
            upper_pressure = pressure
            upper_data = data
        end
    end

    best_data === nothing && return _failed_bubble()
    return _bubble_result(best_pressure, best_data,
                          abs(best_data.residual) < 1.0e-6)
end

end # module