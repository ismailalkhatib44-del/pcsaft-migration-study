module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74045
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Index 1 corresponds to i = 0.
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

function _as_vector(values, name::String)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(values))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xv = _as_vector(x, "x")
    mv = _as_vector(m, "m")
    sv = _as_vector(sigma_A, "sigma_A")
    ev = _as_vector(epsilon_K, "epsilon_K")

    n = length(xv)
    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n ||
        throw(DimensionMismatch("m and x must have the same length"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have the same length"))

    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("the composition must have a positive sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters sigma_A must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain only finite values"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = value
            kv[j, i] = value
        end
    end

    return T, xv, mv, sv, ev, kv
end

function _validate_molar_mass(molar_mass_g_mol, n::Int)
    masses = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch(
            "molar_mass_g_mol and composition must have the same length"
        ))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be positive"))
    return masses
end

function _diameters(T, sigma, epsilon_K)
    result = Vector{Float64}(undef, length(sigma))
    for i in eachindex(result)
        result[i] =
            sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon_K[i] / T))
    end
    return result
end

"""
Dimensionless residual Helmholtz energy Ares/(N*k*T).

`rho_mol_m3` may be complex so this function can also serve as an
analytic kernel for complex-step thermodynamic derivatives.
"""
function _ares_raw(T, rho_mol_m3, x, m, sigma, epsilon_K, kij)
    Q = promote_type(
        typeof(T),
        typeof(rho_mol_m3),
        eltype(x),
        eltype(m),
        eltype(sigma),
        eltype(epsilon_K),
        Float64,
    )
    oneq = one(Q)
    rho_number_A3 = rho_mol_m3 * (N_A / ANGSTROM3_PER_M3)
    ncomp = length(x)

    d = Vector{Q}(undef, ncomp)
    for i in 1:ncomp
        d[i] = sigma[i] *
               (oneq - 0.12 * exp(-3.0 * epsilon_K[i] / T))
    end

    zeta = zeros(Q, 4)
    prefactor = (pi / 6.0) * rho_number_A3
    for power in 0:3
        value = zero(Q)
        for i in 1:ncomp
            value += x[i] * m[i] * d[i]^power
        end
        zeta[power + 1] = prefactor * value
    end

    z0, z1, z2, eta = zeta
    ometa = oneq - eta

    a_hs = (
        3.0 * z1 * z2 / ometa +
        z2^3 / (eta * ometa^2) +
        (z2^3 / eta^2 - z0) * log(ometa)
    ) / z0

    mbar = zero(Q)
    for i in 1:ncomp
        mbar += x[i] * m[i]
    end

    chain_sum = zero(Q)
    for i in 1:ncomp
        q = d[i] / 2.0
        gii =
            oneq / ometa +
            q * 3.0 * z2 / ometa^2 +
            q^2 * 2.0 * z2^2 / ometa^3
        chain_sum += x[i] * (m[i] - 1.0) * log(gii)
    end
    a_hc = mbar * a_hs - chain_sum

    u = (mbar - oneq) / mbar
    v = u * (mbar - 2.0) / mbar

    I1 = zero(Q)
    I2 = zero(Q)
    eta_power = oneq
    for index in 1:7
        ai = A0[index] + u * A1[index] + v * A2[index]
        bi = B0[index] + u * B1[index] + v * B2[index]
        I1 += ai * eta_power
        I2 += bi * eta_power
        eta_power *= eta
    end

    c1_denominator =
        oneq +
        mbar * (8.0 * eta - 2.0 * eta^2) / ometa^4 +
        (oneq - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((oneq - eta) * (2.0 - eta))^2
    C1 = inv(c1_denominator)

    mixed1 = zero(Q)
    mixed2 = zero(Q)
    for i in 1:ncomp
        for j in 1:ncomp
            sigma_ij = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij =
                sqrt(epsilon_K[i] * epsilon_K[j]) * (1.0 - kij[i, j])
            common =
                x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            reduced_epsilon = epsilon_ij / T
            mixed1 += common * reduced_epsilon
            mixed2 += common * reduced_epsilon^2
        end
    end

    a_disp =
        -2.0 * pi * rho_number_A3 * I1 * mixed1 -
        pi * rho_number_A3 * mbar * C1 * I2 * mixed2

    return a_hc + a_disp
end

function _packing_fraction(T, rho, x, m, sigma, epsilon_K)
    d = _diameters(T, sigma, epsilon_K)
    moment3 = 0.0
    for i in eachindex(x)
        moment3 += x[i] * m[i] * d[i]^3
    end
    return (pi / 6.0) * rho * (N_A / ANGSTROM3_PER_M3) * moment3
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
    d = _diameters(T, sigma, epsilon_K)
    moment3 = 0.0
    for i in eachindex(x)
        moment3 += x[i] * m[i] * d[i]^3
    end
    return 6.0 * eta /
           (pi * (N_A / ANGSTROM3_PER_M3) * moment3)
end

function _z_from_rho(T, rho, x, m, sigma, epsilon_K, kij)
    rho == 0.0 && return 1.0
    step = COMPLEX_STEP * max(abs(rho), 1.0)
    perturbed = complex(rho, step)
    value = _ares_raw(T, perturbed, x, m, sigma, epsilon_K, kij)
    return 1.0 + rho * imag(value) / step
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon_K, kij)
    step = COMPLEX_STEP * max(abs(T), 1.0)
    value = _ares_raw(
        complex(T, step),
        rho,
        x,
        m,
        sigma,
        epsilon_K,
        kij,
    )
    return imag(value) / step
end

function _lnphi(T, rho, x, m, sigma, epsilon_K, kij, Z)
    ncomp = length(x)
    volume = 1.0 / rho
    result = Vector{Float64}(undef, ncomp)
    step = COMPLEX_STEP

    for k in 1:ncomp
        mole_numbers = ComplexF64.(x)
        mole_numbers[k] += complex(0.0, step)
        total_moles = sum(mole_numbers)
        xc = mole_numbers ./ total_moles
        rhoc = total_moles / volume
        total_ares = total_moles *
                     _ares_raw(
                         T,
                         rhoc,
                         xc,
                         m,
                         sigma,
                         epsilon_K,
                         kij,
                     )
        mu_res_over_RT = imag(total_ares) / step
        result[k] = mu_res_over_RT - log(Z)
    end

    return result
end

function _pressure_at_density(T, rho, x, m, sigma, epsilon_K, kij)
    if rho == 0.0
        return 0.0, 1.0, 0.0
    end
    ares = real(_ares_raw(T, rho, x, m, sigma, epsilon_K, kij))
    Z = _z_from_rho(T, rho, x, m, sigma, epsilon_K, kij)
    pressure = Z * rho * R * T
    return pressure, Z, ares
end

function _pressure_of_eta(T, eta, x, m, sigma, epsilon_K, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
    pressure, _, _ =
        _pressure_at_density(T, rho, x, m, sigma, epsilon_K, kij)
    return pressure
end

function _eta_grid()
    dilute = 10.0 .^ collect(range(-12.0, -3.0, length = 90))
    dense = collect(range(0.001, ETA_MAX, length = 280))
    return vcat(dilute, dense)
end

function _bisect_eta(
    T,
    target_pressure,
    lo,
    hi,
    flo,
    fhi,
    x,
    m,
    sigma,
    epsilon_K,
    kij,
)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    for _ in 1:110
        mid = 0.5 * (lo + hi)
        fmid =
            _pressure_of_eta(T, mid, x, m, sigma, epsilon_K, kij) -
            target_pressure

        if !isfinite(fmid)
            hi = mid
            continue
        end
        if abs(fmid) <= max(1.0e-7, 1.0e-11 * target_pressure)
            return mid
        end
        if abs(hi - lo) <= 1.0e-14 * max(abs(mid), 1.0e-6)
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

function _density_roots(T, pressure, x, m, sigma, epsilon_K, kij)
    grid = _eta_grid()
    roots_eta = Float64[]

    previous_eta = grid[1]
    previous_f =
        _pressure_of_eta(
            T,
            previous_eta,
            x,
            m,
            sigma,
            epsilon_K,
            kij,
        ) - pressure

    for eta in @view(grid[2:end])
        current_f =
            _pressure_of_eta(T, eta, x, m, sigma, epsilon_K, kij) -
            pressure

        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0.0
                push!(roots_eta, previous_eta)
            elseif current_f == 0.0
                push!(roots_eta, eta)
            elseif signbit(previous_f) != signbit(current_f)
                root = _bisect_eta(
                    T,
                    pressure,
                    previous_eta,
                    eta,
                    previous_f,
                    current_f,
                    x,
                    m,
                    sigma,
                    epsilon_K,
                    kij,
                )
                push!(roots_eta, root)
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        tolerance = 1.0e-9 * max(abs(eta), 1.0e-6)
        if isempty(unique_eta) || abs(eta - unique_eta[end]) > tolerance
            push!(unique_eta, eta)
        end
    end

    return [
        _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
        for eta in unique_eta
    ]
end

function _select_density(
    T,
    pressure,
    x,
    m,
    sigma,
    epsilon_K,
    kij,
    phase::String,
)
    roots = _density_roots(T, pressure, x, m, sigma, epsilon_K, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best_density = nothing
    best_gibbs = Inf
    for rho in roots
        _, Z, ares =
            _pressure_at_density(T, rho, x, m, sigma, epsilon_K, kij)
        if isfinite(Z) && Z > 0.0 && isfinite(ares)
            gibbs_departure = ares + (Z - 1.0) - log(Z)
            if gibbs_departure < best_gibbs
                best_gibbs = gibbs_departure
                best_density = rho
            end
        end
    end
    return best_density
end

function _failed_state(n::Int)
    return (
        rho_mol_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = fill(NaN, n),
        lnphi = fill(NaN, n),
        converged = false,
    )
end

function _state_properties(T, rho, x, m, sigma, epsilon_K, kij)
    _, Z, ares =
        _pressure_at_density(T, rho, x, m, sigma, epsilon_K, kij)
    if !(isfinite(Z) && Z > 0.0 && isfinite(ares))
        return _failed_state(length(x))
    end

    dadt =
        _temperature_derivative(T, rho, x, m, sigma, epsilon_K, kij)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon_K, kij, Z)

    Ares = R * T * ares
    Hres = R * T * (-T * dadt + Z - 1.0)
    Sres = R * (-T * dadt - ares + log(Z))
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    success =
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        all(isfinite, lnphi)

    return (
        rho_mol_m3 = rho,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        phi = phi,
        lnphi = lnphi,
        converged = success,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density.
External units are K, mol/m^3, Pa, and J/mol. Segment diameters are
the explicitly non-SI input and are supplied in angstrom.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))

    if rho == 0.0
        return (
            P_Pa = 0.0,
            Z = 1.0,
            Ares_J_mol = 0.0,
            converged = true,
        )
    end

    eta = _packing_fraction(T, rho, xv, mv, sv, ev)
    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX)
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false,
        )
    end

    pressure, Z, ares =
        _pressure_at_density(T, rho, xv, mv, sv, ev, kv)
    success = isfinite(pressure) && isfinite(Z) && isfinite(ares)

    return (
        P_Pa = pressure,
        Z = Z,
        Ares_J_mol = R * T * ares,
        converged = success,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` must
be `"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase,
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    _validate_molar_mass(molar_mass_g_mol, length(xv))

    pressure = Float64(P_Pa)
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    rho = _select_density(
        T,
        pressure,
        xv,
        mv,
        sv,
        ev,
        kv,
        phase_name,
    )
    rho === nothing && return _failed_state(length(xv))

    return _state_properties(T, rho, xv, mv, sv, ev, kv)
end

function _failed_bubble_evaluation()
    return (
        ok = false,
        F = NaN,
        y = [NaN, NaN],
        rho_liquid = NaN,
        rho_vapor = NaN,
    )
end

function _logsumexp(values)
    maximum_value = maximum(values)
    return maximum_value +
           log(sum(exp(value - maximum_value) for value in values))
end

function _bubble_at_pressure(
    T,
    pressure,
    x,
    m,
    sigma,
    epsilon_K,
    kij,
)
    rho_liquid = _select_density(
        T,
        pressure,
        x,
        m,
        sigma,
        epsilon_K,
        kij,
        "liquid",
    )
    rho_liquid === nothing && return _failed_bubble_evaluation()

    _, ZL, _ =
        _pressure_at_density(
            T,
            rho_liquid,
            x,
            m,
            sigma,
            epsilon_K,
            kij,
        )
    isfinite(ZL) && ZL > 0.0 ||
        return _failed_bubble_evaluation()
    lnphi_liquid =
        _lnphi(T, rho_liquid, x, m, sigma, epsilon_K, kij, ZL)
    all(isfinite, lnphi_liquid) ||
        return _failed_bubble_evaluation()

    y = copy(x)
    last_F = NaN
    last_rho_vapor = NaN

    for _ in 1:60
        rho_vapor = _select_density(
            T,
            pressure,
            y,
            m,
            sigma,
            epsilon_K,
            kij,
            "vapor",
        )
        rho_vapor === nothing && return _failed_bubble_evaluation()
        rho_liquid > 1.001 * rho_vapor ||
            return _failed_bubble_evaluation()

        _, ZV, _ =
            _pressure_at_density(
                T,
                rho_vapor,
                y,
                m,
                sigma,
                epsilon_K,
                kij,
            )
        isfinite(ZV) && ZV > 0.0 ||
            return _failed_bubble_evaluation()

        lnphi_vapor =
            _lnphi(T, rho_vapor, y, m, sigma, epsilon_K, kij, ZV)
        all(isfinite, lnphi_vapor) ||
            return _failed_bubble_evaluation()

        log_weights =
            log.(x) .+ lnphi_liquid .- lnphi_vapor
        log_sum = _logsumexp(log_weights)
        target_y = exp.(log_weights .- log_sum)
        target_y ./= sum(target_y)

        last_F = log_sum
        last_rho_vapor = rho_vapor

        if maximum(abs.(target_y .- y)) < 2.0e-10
            return (
                ok = true,
                F = log_sum,
                y = target_y,
                rho_liquid = rho_liquid,
                rho_vapor = rho_vapor,
            )
        end

        # Geometric damping retains positivity and is effective for
        # highly asymmetric K values.
        log_y = 0.5 .* (log.(y) .+ log.(target_y))
        normalization = _logsumexp(log_y)
        y = exp.(log_y .- normalization)
    end

    return (
        ok = false,
        F = last_F,
        y = y,
        rho_liquid = rho_liquid,
        rho_vapor = last_rho_vapor,
    )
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

function _bubble_result(pressure, evaluation, converged)
    y = copy(evaluation.y)
    y ./= sum(y)
    return (
        P_Pa = pressure,
        y_vapor = y,
        rho_liquid_mol_m3 = evaluation.rho_liquid,
        rho_vapor_mol_m3 = evaluation.rho_vapor,
        converged = converged,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point using equality of
component fugacities. Both liquid mole fractions must be positive.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, x, mv, sv, ev, kv =
        _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)
    all(value -> value > 0.0, x) ||
        throw(ArgumentError(
            "both liquid mole fractions must be positive for a binary bubble point"
        ))

    pressure_grid =
        10.0 .^ collect(range(0.0, 10.0, length = 72))

    previous_pressure = NaN
    previous_evaluation = _failed_bubble_evaluation()
    have_previous = false

    bracket_found = false
    pressure_lo = NaN
    pressure_hi = NaN
    f_lo = NaN
    f_hi = NaN

    for pressure in pressure_grid
        evaluation =
            _bubble_at_pressure(T, pressure, x, mv, sv, ev, kv)

        if !evaluation.ok || !isfinite(evaluation.F)
            have_previous = false
            continue
        end

        if abs(evaluation.F) < 1.0e-8
            return _bubble_result(pressure, evaluation, true)
        end

        if have_previous &&
           signbit(previous_evaluation.F) != signbit(evaluation.F)
            pressure_lo = previous_pressure
            pressure_hi = pressure
            f_lo = previous_evaluation.F
            f_hi = evaluation.F
            bracket_found = true
            break
        end

        previous_pressure = pressure
        previous_evaluation = evaluation
        have_previous = true
    end

    bracket_found || return _failed_bubble()

    best_pressure = NaN
    best_evaluation = _failed_bubble_evaluation()

    for _ in 1:80
        pressure_mid =
            exp(0.5 * (log(pressure_lo) + log(pressure_hi)))
        evaluation =
            _bubble_at_pressure(T, pressure_mid, x, mv, sv, ev, kv)
        evaluation.ok && isfinite(evaluation.F) ||
            return _failed_bubble()

        best_pressure = pressure_mid
        best_evaluation = evaluation

        if abs(evaluation.F) < 1.0e-8 ||
           abs(log(pressure_hi / pressure_lo)) < 1.0e-10
            return _bubble_result(
                pressure_mid,
                evaluation,
                abs(evaluation.F) < 1.0e-6,
            )
        end

        if signbit(f_lo) != signbit(evaluation.F)
            pressure_hi = pressure_mid
            f_hi = evaluation.F
        else
            pressure_lo = pressure_mid
            f_lo = evaluation.F
        end
    end

    if best_evaluation.ok
        return _bubble_result(
            best_pressure,
            best_evaluation,
            abs(best_evaluation.F) < 1.0e-6,
        )
    end
    return _failed_bubble()
end

end # module PCSAFT