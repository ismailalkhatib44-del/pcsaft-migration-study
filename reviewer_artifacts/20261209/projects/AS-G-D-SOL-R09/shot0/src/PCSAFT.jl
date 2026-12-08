module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const NUMBER_DENSITY_FACTOR = AVOGADRO / ANGSTROM3_PER_M3
const ETA_MAX = 0.740480489693061

const A0 = Float64[
    0.91056314451539,
    0.63612814494991,
    2.68613478913903,
   -26.5473624914884,
    97.7592087835073,
   -159.591540865600,
    91.2977740839123
]

const A1 = Float64[
   -0.30840169182720,
    0.18605311591713,
   -2.50300472586548,
    21.4197936296668,
   -65.2558853303492,
    83.3186804808856,
   -33.7469229297323
]

const A2 = Float64[
   -0.09061483509767,
    0.45278428063920,
    0.59627007280101,
   -1.72418291311787,
   -4.13021125311661,
    13.7766318697211,
   -8.67284703679646
]

const B0 = Float64[
    0.72409469413165,
    2.23827918609380,
   -4.00258494846342,
   -21.0035768148465,
    26.8556413626615,
    206.551338406619,
   -355.602356122079
]

const B1 = Float64[
   -0.57554980753450,
    0.69950955214436,
    3.89256733995307,
   -17.2154716477725,
    192.672264465249,
   -161.826461652470,
   -165.207693456561
]

const B2 = Float64[
    0.09768831158356,
   -0.25575749816100,
   -9.15585615297321,
    20.6420759743972,
   -38.8044300515829,
    93.6267740770146,
   -29.6669055851473
]

const BASE_ETA_GRID = let values = Float64[]
    for q in range(-16.0, -3.0; length=260)
        push!(values, 10.0^q)
    end
    for eta in range(0.001, ETA_MAX * (1.0 - 1.0e-9); length=1000)
        push!(values, eta)
    end
    sort!(values)
    unique!(values)
    values
end

struct PreparedState
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sigmaij::Matrix{Float64}
    epsilonij::Matrix{Float64}
    mbar::Float64
    s0::Float64
    s1::Float64
    s2::Float64
    s3::Float64
    acoef::Vector{Float64}
    bcoef::Vector{Float64}
    order1::Float64
    order2::Float64
    eta_per_molar_density::Float64
end

function _float_vector(values, name::AbstractString)
    result = try
        collect(Float64, values)
    catch
        throw(ArgumentError("$name must be a finite numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _validate_base(T_K, x, m, sigma_A, epsilon_K, kij)
    T = try
        Float64(T_K)
    catch
        throw(ArgumentError("T_K must be a finite positive number"))
    end
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xv = _float_vector(x, "x")
    mv = _float_vector(m, "m")
    sv = _float_vector(sigma_A, "sigma_A")
    ev = _float_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m and x must have equal lengths"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal lengths"))

    all(v -> v > 0.0, mv) || throw(ArgumentError("all m values must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))

    total_x = sum(xv)
    isfinite(total_x) && total_x > 0.0 ||
        throw(ArgumentError("composition must have a positive finite sum"))
    xv ./= total_x

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    K = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        value = try
            Float64(kij[i, j])
        catch
            throw(ArgumentError("kij must contain finite numeric values"))
        end
        isfinite(value) || throw(ArgumentError("kij must contain finite values"))
        K[i, j] = value
    end
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        K[i, i] = 0.0
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * (K[i, j] + K[j, i])
            K[i, j] = average
            K[j, i] = average
        end
    end

    return T, xv, mv, sv, ev, K
end

function _validate_molar_mass(molar_mass_g_mol, n::Int)
    mass = _float_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mass) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have equal lengths"))
    all(v -> v > 0.0, mass) ||
        throw(ArgumentError("all molar masses must be positive"))
    return mass
end

function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        weight = x[i] * m[i]
        s0 += weight
        s1 += weight * d[i]
        s2 += weight * d[i]^2
        s3 += weight * d[i]^3
    end
    mbar = s0

    acoef = Vector{Float64}(undef, 7)
    bcoef = Vector{Float64}(undef, 7)
    first_chain_factor = 1.0 - 1.0 / mbar
    second_chain_factor = first_chain_factor * (1.0 - 2.0 / mbar)
    for i in 1:7
        acoef[i] = A0[i] + first_chain_factor * A1[i] +
                   second_chain_factor * A2[i]
        bcoef[i] = B0[i] + first_chain_factor * B1[i] +
                   second_chain_factor * B2[i]
    end

    eta_per_molar_density = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3
    return PreparedState(
        T, x, m, sigma, epsilon, kij, d, sigmaij, epsilonij,
        mbar, s0, s1, s2, s3, acoef, bcoef, order1, order2,
        eta_per_molar_density
    )
end

function _thermo_prepared(prepared::PreparedState, rho_mol_m3::Float64)
    rho_mol_m3 > 0.0 && isfinite(rho_mol_m3) || return nothing

    rho_number = rho_mol_m3 * NUMBER_DENSITY_FACTOR
    eta = rho_mol_m3 * prepared.eta_per_molar_density
    eta > 0.0 && eta < ETA_MAX || return nothing

    z0 = (pi / 6.0) * rho_number * prepared.s0
    z1 = (pi / 6.0) * rho_number * prepared.s1
    z2 = (pi / 6.0) * rho_number * prepared.s2
    z3 = eta
    free_volume = 1.0 - eta

    hs_numerator =
        3.0 * z1 * z2 / free_volume +
        z2^3 / (z3 * free_volume^2) +
        (z2^3 / z3^2 - z0) * log1p(-eta)
    ahs_segment = hs_numerator / z0
    ahs = prepared.mbar * ahs_segment

    n = length(prepared.x)
    gdiag = Vector{Float64}(undef, n)
    ahc = ahs
    for i in 1:n
        diameter_factor = 0.5 * prepared.d[i]
        gdiag[i] =
            1.0 / free_volume +
            3.0 * diameter_factor * z2 / free_volume^2 +
            2.0 * (diameter_factor * z2)^2 / free_volume^3
        gdiag[i] > 0.0 && isfinite(gdiag[i]) || return nothing
        ahc += prepared.x[i] * (1.0 - prepared.m[i]) * log(gdiag[i])
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for power in 0:6
        eta_power = eta^power
        I1 += prepared.acoef[power + 1] * eta_power
        I2 += prepared.bcoef[power + 1] * eta_power
        d_eta_I1 +=
            prepared.acoef[power + 1] * (power + 1.0) * eta_power
        d_eta_I2 +=
            prepared.bcoef[power + 1] * (power + 1.0) * eta_power
    end

    c1_denominator =
        1.0 +
        prepared.mbar * (8.0 * eta - 2.0 * eta^2) / free_volume^4 +
        (1.0 - prepared.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (free_volume * (2.0 - eta))^2
    c1_denominator != 0.0 && isfinite(c1_denominator) || return nothing
    c1 = 1.0 / c1_denominator

    c2 = -c1^2 * (
        prepared.mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / free_volume^5 +
        (1.0 - prepared.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (free_volume * (2.0 - eta))^3
    )

    adisp =
        -2.0 * pi * rho_number * I1 * prepared.order1 -
        pi * rho_number * prepared.mbar * c1 * I2 * prepared.order2
    ares = ahc + adisp

    zhs = prepared.mbar * (
        eta / free_volume +
        3.0 * z1 * z2 / (z0 * free_volume^2) +
        z2^3 * (3.0 - eta) / (z0 * free_volume^3)
    )

    zhc = 0.0
    z2_over_eta = z2 / eta
    for i in 1:n
        diameter_factor = 0.5 * prepared.d[i]
        q = diameter_factor * z2_over_eta
        dg_deta =
            1.0 / free_volume^2 +
            3.0 * q * (1.0 + eta) / free_volume^3 +
            2.0 * q^2 * eta * (2.0 + eta) / free_volume^4
        zhc += prepared.x[i] * (1.0 - prepared.m[i]) *
               eta * dg_deta / gdiag[i]
    end

    zdisp =
        -2.0 * pi * rho_number * d_eta_I1 * prepared.order1 -
        pi * rho_number * prepared.order2 * prepared.mbar *
        (c2 * I2 * eta + c1 * d_eta_I2)

    Z = 1.0 + zhs + zhc + zdisp
    pressure = rho_mol_m3 * R_GAS * prepared.T * Z

    all(isfinite, (ares, Z, pressure)) || return nothing
    return (
        ares=ares,
        Z=Z,
        P=pressure,
        eta=eta,
        ahc=ahc,
        adisp=adisp
    )
end

function _thermo(T, rho, x, m, sigma, epsilon, kij)
    prepared = _prepare(T, x, m, sigma, epsilon, kij)
    return _thermo_prepared(prepared, Float64(rho))
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-8, 2.0e-4 * T)
    if 2.0 * h >= T
        h = T / 4.0
    end

    for _ in 1:10
        temperatures = (T - 2.0h, T - h, T + h, T + 2.0h)
        values = ntuple(4) do index
            state = _thermo(
                temperatures[index], rho, x, m, sigma, epsilon, kij
            )
            state === nothing ? nothing : state.ares
        end
        if all(value -> value !== nothing && isfinite(value), values)
            derivative =
                (values[1] - 8.0 * values[2] +
                 8.0 * values[3] - values[4]) / (12.0 * h)
            return derivative, isfinite(derivative)
        end
        h *= 0.25
    end
    return NaN, false
end

function _extensive_ares(delta, component, T, rho, x, m, sigma, epsilon, kij)
    mole_numbers = copy(x)
    mole_numbers[component] += delta
    any(value -> value < 0.0, mole_numbers) && return nothing
    total_moles = sum(mole_numbers)
    total_moles > 0.0 || return nothing
    perturbed_x = mole_numbers ./ total_moles
    perturbed_rho = rho * total_moles
    state = _thermo(T, perturbed_rho, perturbed_x, m, sigma, epsilon, kij)
    state === nothing && return nothing
    value = total_moles * state.ares
    return isfinite(value) ? value : nothing
end

function _chemical_lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    Z > 0.0 && isfinite(Z) || return fill(NaN, n), false
    chemical_potential = fill(NaN, n)

    for component in 1:n
        h = 2.0e-5
        success = false
        for _ in 1:12
            if x[component] > 2.1 * h
                deltas = (-2.0h, -h, h, 2.0h)
                values = ntuple(4) do index
                    _extensive_ares(
                        deltas[index], component, T, rho, x, m,
                        sigma, epsilon, kij
                    )
                end
                if all(value -> value !== nothing && isfinite(value), values)
                    chemical_potential[component] =
                        (values[1] - 8.0 * values[2] +
                         8.0 * values[3] - values[4]) / (12.0 * h)
                    success = isfinite(chemical_potential[component])
                end
            else
                values = ntuple(5) do index
                    _extensive_ares(
                        (index - 1) * h, component, T, rho, x, m,
                        sigma, epsilon, kij
                    )
                end
                if all(value -> value !== nothing && isfinite(value), values)
                    chemical_potential[component] =
                        (-25.0 * values[1] + 48.0 * values[2] -
                         36.0 * values[3] + 16.0 * values[4] -
                         3.0 * values[5]) / (12.0 * h)
                    success = isfinite(chemical_potential[component])
                end
            end
            success && break
            h *= 0.25
        end
        success || return fill(NaN, n), false
    end

    lnphi = chemical_potential .- log(Z)
    return lnphi, all(isfinite, lnphi)
end

function _eta_grid(prepared::PreparedState, target_pressure::Float64)
    values = copy(BASE_ETA_GRID)
    ideal_eta =
        target_pressure * prepared.eta_per_molar_density /
        (R_GAS * prepared.T)
    for factor in (0.1, 0.5, 1.0, 2.0, 10.0)
        candidate = factor * ideal_eta
        if candidate > 0.0 && candidate < ETA_MAX
            push!(values, candidate)
        end
    end
    sort!(values)
    unique!(values)
    return values
end

function _pressure_error(
    prepared::PreparedState, eta::Float64, target_pressure::Float64
)
    rho = eta / prepared.eta_per_molar_density
    state = _thermo_prepared(prepared, rho)
    state === nothing && return NaN
    return state.P - target_pressure
end

function _bisect_eta(
    prepared::PreparedState,
    target_pressure::Float64,
    lower::Float64,
    upper::Float64,
    flower::Float64,
    fupper::Float64
)
    if lower > upper
        lower, upper = upper, lower
        flower, fupper = fupper, flower
    end
    tolerance = max(1.0e-9, 1.0e-11 * target_pressure)

    for _ in 1:120
        midpoint = 0.5 * (lower + upper)
        fmid = _pressure_error(prepared, midpoint, target_pressure)
        isfinite(fmid) || return nothing
        if abs(fmid) <= tolerance ||
           upper - lower <= 2.0e-14 * max(1.0, midpoint)
            return midpoint
        end
        if signbit(flower) == signbit(fmid)
            lower = midpoint
            flower = fmid
        else
            upper = midpoint
            fupper = fmid
        end
    end
    return 0.5 * (lower + upper)
end

function _density_roots(
    T, target_pressure, x, m, sigma, epsilon, kij
)
    prepared = _prepare(T, x, m, sigma, epsilon, kij)
    grid = _eta_grid(prepared, target_pressure)
    roots = Float64[]

    previous_eta = grid[1]
    previous_error = _pressure_error(prepared, previous_eta, target_pressure)
    for index in 2:length(grid)
        eta = grid[index]
        error = _pressure_error(prepared, eta, target_pressure)
        if isfinite(previous_error) && isfinite(error)
            if error == 0.0 || signbit(previous_error) != signbit(error)
                root_eta = error == 0.0 ? eta :
                    _bisect_eta(
                        prepared, target_pressure, previous_eta, eta,
                        previous_error, error
                    )
                if root_eta !== nothing
                    rho = root_eta / prepared.eta_per_molar_density
                    if isempty(roots) ||
                       abs(rho - roots[end]) >
                       1.0e-8 * max(1.0, abs(rho))
                        push!(roots, rho)
                    end
                end
            end
        end
        previous_eta = eta
        previous_error = error
    end
    return roots
end

function _phase_root(
    T, target_pressure, x, m, sigma, epsilon, kij, phase::Symbol
)
    prepared = _prepare(T, x, m, sigma, epsilon, kij)
    grid = _eta_grid(prepared, target_pressure)

    if phase == :vapor
        previous_eta = grid[1]
        previous_error =
            _pressure_error(prepared, previous_eta, target_pressure)
        for index in 2:length(grid)
            eta = grid[index]
            error = _pressure_error(prepared, eta, target_pressure)
            if isfinite(previous_error) && isfinite(error) &&
               (error == 0.0 || signbit(previous_error) != signbit(error))
                root_eta = error == 0.0 ? eta :
                    _bisect_eta(
                        prepared, target_pressure, previous_eta, eta,
                        previous_error, error
                    )
                root_eta === nothing && return nothing
                return root_eta / prepared.eta_per_molar_density
            end
            previous_eta = eta
            previous_error = error
        end
    elseif phase == :liquid
        previous_eta = grid[end]
        previous_error =
            _pressure_error(prepared, previous_eta, target_pressure)
        for index in (length(grid) - 1):-1:1
            eta = grid[index]
            error = _pressure_error(prepared, eta, target_pressure)
            if isfinite(previous_error) && isfinite(error) &&
               (error == 0.0 || signbit(previous_error) != signbit(error))
                root_eta = error == 0.0 ? eta :
                    _bisect_eta(
                        prepared, target_pressure, eta, previous_eta,
                        error, previous_error
                    )
                root_eta === nothing && return nothing
                return root_eta / prepared.eta_per_molar_density
            end
            previous_eta = eta
            previous_error = error
        end
    else
        throw(ArgumentError("internal phase must be :vapor or :liquid"))
    end
    return nothing
end

function _failed_state(n::Int)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. Inputs and
outputs use SI units except for `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, K =
        _validate_base(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = try
        Float64(rho_mol_m3)
    catch
        throw(ArgumentError("rho_mol_m3 must be a finite positive number"))
    end
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    state = _thermo(T, rho, xv, mv, sv, ev, K)
    if state === nothing
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end
    return (
        P_Pa=state.P,
        Z=state.Z,
        Ares_J_mol=R_GAS * T * state.ares,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, K =
        _validate_base(T_K, x, m, sigma_A, epsilon_K, kij)
    mass = _validate_molar_mass(molar_mass_g_mol, length(xv))

    pressure = try
        Float64(P_Pa)
    catch
        throw(ArgumentError("P_Pa must be a finite positive number"))
    end
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, pressure, xv, mv, sv, ev, K)
    isempty(roots) && return _failed_state(length(xv))

    candidates = Tuple{Float64, Any}[]
    for rho in roots
        state = _thermo(T, rho, xv, mv, sv, ev, K)
        if state !== nothing && state.Z > 0.0
            push!(candidates, (rho, state))
        end
    end
    isempty(candidates) && return _failed_state(length(xv))

    selected = if phase_name == "vapor"
        candidates[1]
    elseif phase_name == "liquid"
        candidates[end]
    else
        best_index = 1
        best_gibbs = Inf
        for index in eachindex(candidates)
            state = candidates[index][2]
            reduced_gibbs =
                state.ares + state.Z - 1.0 - log(state.Z)
            if reduced_gibbs < best_gibbs
                best_gibbs = reduced_gibbs
                best_index = index
            end
        end
        candidates[best_index]
    end

    rho = selected[1]
    state = selected[2]
    dadt, derivative_ok =
        _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    lnphi, fugacity_ok =
        _chemical_lnphi(T, rho, xv, mv, sv, ev, K, state.Z)

    if derivative_ok
        Hres = R_GAS * T * (-T * dadt + state.Z - 1.0)
        Sres = R_GAS *
               (-T * dadt - state.ares + log(state.Z))
    else
        Hres = NaN
        Sres = NaN
    end

    phi = exp.(lnphi)
    mean_molar_mass_kg_mol = dot(xv, mass) / 1000.0
    converged =
        derivative_ok && fugacity_ok &&
        all(isfinite, (rho, state.Z, state.ares, Hres, Sres))

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * mean_molar_mass_kg_mol,
        Z=state.Z,
        Ares_J_mol=R_GAS * T * state.ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=phi,
        lnphi=lnphi,
        converged=converged
    )
end

function _phase_with_lnphi(
    T, pressure, x, m, sigma, epsilon, kij, phase::Symbol
)
    rho = _phase_root(T, pressure, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    state = _thermo(T, rho, x, m, sigma, epsilon, kij)
    state === nothing && return nothing
    state.Z > 0.0 || return nothing
    lnphi, ok =
        _chemical_lnphi(T, rho, x, m, sigma, epsilon, kij, state.Z)
    ok || return nothing
    return (rho=rho, state=state, lnphi=lnphi)
end

function _vapor_composition_equation(
    y1, T, pressure, liquid, x, m, sigma, epsilon, kij
)
    y = Float64[y1, 1.0 - y1]
    vapor =
        _phase_with_lnphi(T, pressure, y, m, sigma, epsilon, kij, :vapor)
    vapor === nothing && return nothing
    target =
        log(x[1]) - log(x[2]) +
        liquid.lnphi[1] - liquid.lnphi[2] -
        vapor.lnphi[1] + vapor.lnphi[2]
    equation = log(y1) - log1p(-y1) - target
    isfinite(equation) || return nothing
    return (value=equation, vapor=vapor, y=y)
end

function _bubble_at_pressure(
    T, pressure, x, m, sigma, epsilon, kij
)
    liquid =
        _phase_with_lnphi(T, pressure, x, m, sigma, epsilon, kij, :liquid)
    liquid === nothing && return nothing

    lower_y = 1.0e-14
    upper_y = 1.0 - 1.0e-14
    lower = _vapor_composition_equation(
        lower_y, T, pressure, liquid, x, m, sigma, epsilon, kij
    )
    upper = _vapor_composition_equation(
        upper_y, T, pressure, liquid, x, m, sigma, epsilon, kij
    )
    lower === nothing && return nothing
    upper === nothing && return nothing
    signbit(lower.value) != signbit(upper.value) || return nothing

    final = nothing
    for _ in 1:80
        midpoint_y = 0.5 * (lower_y + upper_y)
        middle = _vapor_composition_equation(
            midpoint_y, T, pressure, liquid, x, m, sigma, epsilon, kij
        )
        middle === nothing && return nothing
        final = middle
        if abs(middle.value) < 1.0e-11 ||
           upper_y - lower_y < 1.0e-13
            break
        end
        if signbit(lower.value) == signbit(middle.value)
            lower_y = midpoint_y
            lower = middle
        else
            upper_y = midpoint_y
            upper = middle
        end
    end
    final === nothing && return nothing

    vapor = final.vapor
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing

    logterm1 =
        log(x[1]) + liquid.lnphi[1] - vapor.lnphi[1]
    logterm2 =
        log(x[2]) + liquid.lnphi[2] - vapor.lnphi[2]
    maximum_term = max(logterm1, logterm2)
    residual =
        maximum_term +
        log(exp(logterm1 - maximum_term) +
            exp(logterm2 - maximum_term))

    r1 =
        log(x[1]) + liquid.lnphi[1] -
        log(final.y[1]) - vapor.lnphi[1]
    r2 =
        log(x[2]) + liquid.lnphi[2] -
        log(final.y[2]) - vapor.lnphi[2]

    return (
        residual=residual,
        y=final.y,
        rho_liquid=liquid.rho,
        rho_vapor=vapor.rho,
        fugacity_residual=max(abs(r1), abs(r2))
    )
end

function _pure_at_pressure(
    T, pressure, m, sigma, epsilon
)
    x = Float64[1.0]
    K = zeros(1, 1)
    roots = _density_roots(T, pressure, x, m, sigma, epsilon, K)
    length(roots) >= 2 || return nothing
    rho_vapor = roots[1]
    rho_liquid = roots[end]
    rho_liquid > rho_vapor * (1.0 + 1.0e-6) || return nothing

    vapor_state = _thermo(T, rho_vapor, x, m, sigma, epsilon, K)
    liquid_state = _thermo(T, rho_liquid, x, m, sigma, epsilon, K)
    vapor_state === nothing && return nothing
    liquid_state === nothing && return nothing
    vapor_state.Z > 0.0 && liquid_state.Z > 0.0 || return nothing

    vapor_lnphi, vapor_ok =
        _chemical_lnphi(
            T, rho_vapor, x, m, sigma, epsilon, K, vapor_state.Z
        )
    liquid_lnphi, liquid_ok =
        _chemical_lnphi(
            T, rho_liquid, x, m, sigma, epsilon, K, liquid_state.Z
        )
    vapor_ok && liquid_ok || return nothing

    residual = liquid_lnphi[1] - vapor_lnphi[1]
    return (
        residual=residual,
        rho_liquid=rho_liquid,
        rho_vapor=rho_vapor,
        fugacity_residual=abs(residual)
    )
end

function _pressure_grid(T, x, m, sigma)
    segment_volume = 0.0
    segment_count = 0.0
    for i in eachindex(x)
        segment_volume += x[i] * m[i] * sigma[i]^3
        segment_count += x[i] * m[i]
    end
    mean_segment_volume = segment_volume / segment_count
    pressure_scale =
        R_GAS * T / (AVOGADRO * 1.0e-30 * mean_segment_volume)
    isfinite(pressure_scale) && pressure_scale > 0.0 || return Float64[]

    minimum_pressure = max(1.0e-4, pressure_scale * 1.0e-12)
    maximum_pressure =
        max(minimum_pressure * 1.0e8, pressure_scale * 1.0e3)
    log_minimum = log(minimum_pressure)
    log_maximum = log(maximum_pressure)
    return [
        exp(log_minimum + fraction * (log_maximum - log_minimum))
        for fraction in range(0.0, 1.0; length=190)
    ]
end

function _refine_pressure(eval_function, lower_pressure, upper_pressure,
                          lower_result, upper_result)
    lower = lower_pressure
    upper = upper_pressure
    flower = lower_result.residual
    best = abs(lower_result.residual) < abs(upper_result.residual) ?
        (lower_pressure, lower_result) : (upper_pressure, upper_result)

    for _ in 1:90
        midpoint = exp(0.5 * (log(lower) + log(upper)))
        middle_result = eval_function(midpoint)
        middle_result === nothing && return nothing

        if abs(middle_result.residual) < abs(best[2].residual)
            best = (midpoint, middle_result)
        end
        if abs(middle_result.residual) < 1.0e-10
            return midpoint, middle_result
        end

        if signbit(flower) == signbit(middle_result.residual)
            lower = midpoint
            flower = middle_result.residual
        else
            upper = midpoint
        end
        if log(upper / lower) < 1.0e-11
            break
        end
    end
    return abs(best[2].residual) <= 1.0e-7 ? best : nothing
end

function _find_pressure_solution(eval_function, pressure_grid)
    previous_pressure = NaN
    previous_result = nothing
    best = nothing

    for pressure in pressure_grid
        result = eval_function(pressure)
        if result === nothing
            previous_result = nothing
            continue
        end
        if best === nothing || abs(result.residual) < abs(best[2].residual)
            best = (pressure, result)
        end
        if abs(result.residual) < 1.0e-10
            return pressure, result
        end
        if previous_result !== nothing &&
           signbit(previous_result.residual) != signbit(result.residual)
            refined = _refine_pressure(
                eval_function, previous_pressure, pressure,
                previous_result, result
            )
            refined !== nothing && return refined
        end
        previous_pressure = pressure
        previous_result = result
    end

    if best !== nothing && abs(best[2].residual) <= 1.0e-7
        return best
    end
    return nothing
end

function _failed_bubble(n::Int)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point for the specified liquid
composition. The result contains pressure, vapor composition, and both
coexisting molar densities.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, K =
        _validate_base(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    pressure_grid = _pressure_grid(T, x, mv, sv)
    isempty(pressure_grid) && return _failed_bubble(2)

    active = findall(value -> value > 1.0e-12, x)
    if length(active) == 1
        component = active[1]
        pure_m = Float64[mv[component]]
        pure_sigma = Float64[sv[component]]
        pure_epsilon = Float64[ev[component]]
        evaluator = pressure -> _pure_at_pressure(
            T, pressure, pure_m, pure_sigma, pure_epsilon
        )
        solution = _find_pressure_solution(evaluator, pressure_grid)
        solution === nothing && return _failed_bubble(2)
        pressure, result = solution
        converged =
            abs(result.residual) <= 1.0e-7 &&
            result.rho_liquid > result.rho_vapor
        return (
            P_Pa=pressure,
            y_vapor=copy(x),
            rho_liquid_mol_m3=result.rho_liquid,
            rho_vapor_mol_m3=result.rho_vapor,
            converged=converged
        )
    end

    evaluator = pressure ->
        _bubble_at_pressure(T, pressure, x, mv, sv, ev, K)
    solution = _find_pressure_solution(evaluator, pressure_grid)
    solution === nothing && return _failed_bubble(2)

    pressure, result = solution
    y = result.y ./ sum(result.y)
    converged =
        isfinite(pressure) && pressure > 0.0 &&
        all(isfinite, y) &&
        abs(sum(y) - 1.0) <= 1.0e-10 &&
        abs(result.residual) <= 1.0e-7 &&
        result.fugacity_residual <= 1.0e-6 &&
        result.rho_liquid > result.rho_vapor

    return (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=result.rho_liquid,
        rho_vapor_mol_m3=result.rho_vapor,
        converged=converged
    )
end

end