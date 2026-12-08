module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const N_AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING_FRACTION = 0.74048

# Gross and Sadowski (2001), Table 1. The index in each tuple is i + 1.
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

function _as_vector(name, value)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _as_matrix(name, value)
    value isa AbstractMatrix ||
        throw(ArgumentError("$name must be a matrix"))
    result = Float64.(value)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _validate_parameters(
    T_K,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij;
    P_Pa=nothing,
    rho_mol_m3=nothing,
    molar_mass_g_mol=nothing,
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xx = _as_vector("x", x)
    mm = _as_vector("m", m)
    ss = _as_vector("sigma_A", sigma_A)
    ee = _as_vector("epsilon_K", epsilon_K)
    kk = _as_matrix("kij", kij)

    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mm) == n ||
        throw(DimensionMismatch("m and x must have the same length"))
    length(ss) == n ||
        throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ee) == n ||
        throw(DimensionMismatch("epsilon_K and x must have the same length"))
    size(kk) == (n, n) ||
        throw(DimensionMismatch("kij must be a square matrix matching x"))

    any(v -> v < 0.0, xx) &&
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("the composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("x must be sum-normalized"))
    xx ./= sx

    any(v -> v <= 0.0, mm) &&
        throw(ArgumentError("all segment numbers m must be positive"))
    any(v -> v <= 0.0, ss) &&
        throw(ArgumentError("all segment diameters sigma_A must be positive"))
    any(v -> v <= 0.0, ee) &&
        throw(ArgumentError("all epsilon_K values must be positive"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            scale = max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = average
            kk[j, i] = average
        end
    end

    if P_Pa !== nothing
        pressure = Float64(P_Pa)
        isfinite(pressure) && pressure > 0.0 ||
            throw(ArgumentError("P_Pa must be finite and positive"))
    end

    if rho_mol_m3 !== nothing
        density = Float64(rho_mol_m3)
        isfinite(density) && density > 0.0 ||
            throw(ArgumentError("rho_mol_m3 must be finite and positive"))
    end

    masses = nothing
    if molar_mass_g_mol !== nothing
        masses = _as_vector("molar_mass_g_mol", molar_mass_g_mol)
        length(masses) == n ||
            throw(DimensionMismatch(
                "molar_mass_g_mol and x must have the same length",
            ))
        any(v -> v <= 0.0, masses) &&
            throw(ArgumentError("all molar masses must be positive"))
    end

    return T, xx, mm, ss, ee, kk, masses
end

@inline function _segment_diameters(T, sigma_A, epsilon_K)
    return sigma_A .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))
end

function _kernel(T, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    n = length(x)
    d = _segment_diameters(T, sigma_A, epsilon_K)
    rho_number = rho_mol_m3 * N_AVOGADRO / ANGSTROM3_PER_M3
    prefactor = (pi / 6.0) * rho_number

    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    mbar = 0.0
    for i in 1:n
        xm = x[i] * m[i]
        mbar += xm
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    z0 = prefactor * s0
    z1 = prefactor * s1
    z2 = prefactor * s2
    z3 = prefactor * s3
    eta = z3

    isfinite(eta) && eta > 0.0 ||
        throw(DomainError(eta, "packing fraction is not positive and finite"))
    eta < MAX_PACKING_FRACTION ||
        throw(DomainError(eta, "packing fraction exceeds the physical limit"))

    one_minus_eta = 1.0 - eta

    Z_hs =
        eta / one_minus_eta +
        3.0 * z1 * z2 / (z0 * one_minus_eta^2) +
        z2^3 * (3.0 - eta) / (z0 * one_minus_eta^3)

    gii = Vector{Float64}(undef, n)
    rho_dgii = Vector{Float64}(undef, n)
    for i in 1:n
        half_d = 0.5 * d[i]
        gii[i] =
            1.0 / one_minus_eta +
            half_d * 3.0 * z2 / one_minus_eta^2 +
            half_d^2 * 2.0 * z2^2 / one_minus_eta^3

        rho_dgii[i] =
            eta / one_minus_eta^2 +
            half_d * (
                3.0 * z2 / one_minus_eta^2 +
                6.0 * z2 * eta / one_minus_eta^3
            ) +
            half_d^2 * (
                4.0 * z2^2 / one_minus_eta^3 +
                6.0 * z2^2 * eta / one_minus_eta^4
            )
    end

    Z_hc = mbar * Z_hs
    for i in 1:n
        Z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    for q in 1:7
        ai[q] = A0[q] + chain1 * A1[q] + chain2 * A2[q]
        bi[q] = B0[q] + chain1 * B1[q] + chain2 * B2[q]
    end

    I1 = 0.0
    I2 = 0.0
    derivative_eta_I1 = 0.0
    derivative_eta_I2 = 0.0
    eta_power = 1.0
    for j in 0:6
        q = j + 1
        I1 += ai[q] * eta_power
        I2 += bi[q] * eta_power
        derivative_eta_I1 += ai[q] * (j + 1.0) * eta_power
        derivative_eta_I2 += bi[q] * (j + 1.0) * eta_power
        eta_power *= eta
    end

    compressibility_denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (one_minus_eta^2 * (2.0 - eta)^2)
    C1 = inv(compressibility_denominator)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) /
        one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus_eta^3 * (2.0 - eta)^3)
    )

    moment1 = 0.0
    moment2 = 0.0
    for i in 1:n
        for j in 1:n
            sigma_ij = 0.5 * (sigma_A[i] + sigma_A[j])
            epsilon_ij =
                sqrt(epsilon_K[i] * epsilon_K[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            reduced_epsilon = epsilon_ij / T
            moment1 += weight * reduced_epsilon
            moment2 += weight * reduced_epsilon^2
        end
    end

    Z_disp =
        -2.0 * pi * rho_number * derivative_eta_I1 * moment1 -
        pi * rho_number * mbar *
        (C1 * derivative_eta_I2 + C2 * eta * I2) * moment2

    Z = 1.0 + Z_hc + Z_disp
    P_Pa = Z * rho_mol_m3 * R_GAS * T

    a_hs = (
        3.0 * z1 * z2 / one_minus_eta +
        z2^3 / (eta * one_minus_eta^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    chain_sum = 0.0
    for i in 1:n
        chain_sum += x[i] * (m[i] - 1.0) * log(gii[i])
    end
    a_hc = mbar * a_hs - chain_sum

    a_disp =
        -2.0 * pi * rho_number * I1 * moment1 -
        pi * rho_number * mbar * C1 * I2 * moment2

    ares = a_hc + a_disp

    return (
        P_Pa=P_Pa,
        Z=Z,
        ares=ares,
        eta=eta,
        a_hc=a_hc,
        a_disp=a_disp,
        Z_hc=Z_hc,
        Z_disp=Z_disp,
    )
end

@inline function _ares_only(T, rho, x, m, sigma, epsilon, kij)
    return _kernel(T, rho, x, m, sigma, epsilon, kij).ares
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    result = Vector{Float64}(undef, n)
    h = 1.0e-4

    for k in 1:n
        xm2 = copy(x)
        xm1 = copy(x)
        xp1 = copy(x)
        xp2 = copy(x)
        xm2[k] -= 2.0 * h
        xm1[k] -= h
        xp1[k] += h
        xp2[k] += 2.0 * h

        fm2 = _ares_only(T, rho, xm2, m, sigma, epsilon, kij)
        fm1 = _ares_only(T, rho, xm1, m, sigma, epsilon, kij)
        fp1 = _ares_only(T, rho, xp1, m, sigma, epsilon, kij)
        fp2 = _ares_only(T, rho, xp2, m, sigma, epsilon, kij)

        result[k] = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
    end
    return result
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, core)
    derivatives =
        _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    weighted_derivative = sum(x .* derivatives)
    common = core.ares + core.Z - 1.0 - weighted_derivative
    return common .+ derivatives .- log(core.Z)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4 * T
    fm2 = _ares_only(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_only(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_only(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_only(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _eta_to_density(T, eta, x, m, sigma, epsilon)
    d = _segment_diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * s3)
    return rho_number * ANGSTROM3_PER_M3 / N_AVOGADRO
end

function _pressure_difference(T, P, eta, x, m, sigma, epsilon, kij)
    rho = _eta_to_density(T, eta, x, m, sigma, epsilon)
    value = _kernel(T, rho, x, m, sigma, epsilon, kij).P_Pa - P
    return value
end

function _bisect_eta(T, P, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_difference(T, P, lo, x, m, sigma, epsilon, kij)
    fhi = _pressure_difference(T, P, hi, x, m, sigma, epsilon, kij)
    signbit(flo) == signbit(fhi) && return NaN

    mid = 0.5 * (lo + hi)
    for _ in 1:180
        mid = 0.5 * (lo + hi)
        fmid = _pressure_difference(T, P, mid, x, m, sigma, epsilon, kij)
        isfinite(fmid) || return NaN

        if abs(fmid) <= max(1.0e-7, 1.0e-11 * P)
            return mid
        end

        if signbit(flo) == signbit(fmid)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end

        if abs(hi - lo) <= max(1.0e-14, 1.0e-11 * abs(mid))
            return 0.5 * (lo + hi)
        end
    end
    return mid
end

function _eta_grid()
    low = collect(10.0 .^ range(-14.0, -3.0; length=150))
    high = collect(range(0.00102, 0.74040; length=900))
    return vcat(low, high)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    roots_eta = Float64[]
    grid = _eta_grid()

    previous_eta = grid[1]
    previous_value =
        _pressure_difference(T, P, previous_eta, x, m, sigma, epsilon, kij)

    for q in 2:length(grid)
        current_eta = grid[q]
        current_value =
            _pressure_difference(T, P, current_eta, x, m, sigma, epsilon, kij)

        if isfinite(previous_value) && isfinite(current_value)
            if current_value == 0.0
                push!(roots_eta, current_eta)
            elseif signbit(previous_value) != signbit(current_value)
                root = _bisect_eta(
                    T,
                    P,
                    previous_eta,
                    current_eta,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                )
                isfinite(root) && push!(roots_eta, root)
            end
        end

        previous_eta = current_eta
        previous_value = current_value
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for root in roots_eta
        if isempty(unique_eta) ||
           abs(root - unique_eta[end]) >
           1.0e-8 * max(abs(root), abs(unique_eta[end]), 1.0e-10)
            push!(unique_eta, root)
        end
    end

    return [
        _eta_to_density(T, eta, x, m, sigma, epsilon) for eta in unique_eta
    ]
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, 0

    if phase == "vapor"
        return roots[1], length(roots)
    elseif phase == "liquid"
        return roots[end], length(roots)
    end

    scores = Float64[]
    for rho in roots
        core = _kernel(T, rho, x, m, sigma, epsilon, kij)
        push!(scores, core.ares + core.Z - 1.0 - log(core.Z))
    end
    index = findmin(scores)[2]
    return roots[index], length(roots)
end

function _failed_state(n, phase)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        converged=false,
        phase=phase,
        roots_found=0,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a one- or two-component non-associating PC-SAFT state. `phase`
must be `"stable"`, `"vapor"`, or `"liquid"`.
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
    T, xx, mm, ss, ee, kk, masses = _validate_parameters(
        T_K,
        x,
        m,
        sigma_A,
        epsilon_K,
        kij;
        P_Pa=P_Pa,
        molar_mass_g_mol=molar_mass_g_mol,
    )
    P = Float64(P_Pa)
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho, root_count =
        _select_density(T, P, xx, mm, ss, ee, kk, phase_name)
    isfinite(rho) || return _failed_state(length(xx), phase_name)

    core = _kernel(T, rho, xx, mm, ss, ee, kk)
    if !(isfinite(core.Z) && core.Z > 0.0)
        return _failed_state(length(xx), phase_name)
    end

    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk, core)
    dares_dT = _temperature_derivative(T, rho, xx, mm, ss, ee, kk)

    Ares = R_GAS * T * core.ares
    Hres = R_GAS * T * (-T * dares_dT + core.Z - 1.0)

    # Residual entropy at fixed molar volume/density:
    # s^res/R = -T*(d a_tilde^res/dT)_rho,x - a_tilde^res.
    Sres = R_GAS * (-T * dares_dT - core.ares)

    mean_molar_mass_kg_mol = sum(xx .* masses) * 1.0e-3
    rho_mass = rho * mean_molar_mass_kg_mol
    pressure_error = abs(core.P_Pa - P)
    converged =
        all(isfinite, lnphi) &&
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        pressure_error <= max(1.0e-2, 1.0e-8 * P)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho_mass,
        Z=core.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        converged=converged,
        phase=phase_name,
        roots_found=root_count,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at fixed molar density.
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
    T, xx, mm, ss, ee, kk, _ = _validate_parameters(
        T_K,
        x,
        m,
        sigma_A,
        epsilon_K,
        kij;
        rho_mol_m3=rho_mol_m3,
    )
    rho = Float64(rho_mol_m3)

    try
        core = _kernel(T, rho, xx, mm, ss, ee, kk)
        valid =
            isfinite(core.P_Pa) &&
            isfinite(core.Z) &&
            isfinite(core.ares) &&
            core.eta < MAX_PACKING_FRACTION
        return (
            P_Pa=core.P_Pa,
            Z=core.Z,
            Ares_J_mol=R_GAS * T * core.ares,
            converged=valid,
        )
    catch error
        if error isa DomainError
            return (
                P_Pa=NaN,
                Z=NaN,
                Ares_J_mol=NaN,
                converged=false,
            )
        end
        rethrow()
    end
end

function _basic_phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    rho, root_count =
        _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    isfinite(rho) || return nothing

    core = _kernel(T, rho, x, m, sigma, epsilon, kij)
    isfinite(core.Z) && core.Z > 0.0 || return nothing
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, core)
    all(isfinite, lnphi) || return nothing

    return (
        rho=rho,
        lnphi=lnphi,
        roots=root_count,
        gres=core.ares + core.Z - 1.0 - log(core.Z),
    )
end

@inline function _logsumexp2(a, b)
    maximum_value = max(a, b)
    return maximum_value + log(exp(a - maximum_value) + exp(b - maximum_value))
end

@inline function _logistic(u)
    if u >= 0.0
        e = exp(-u)
        return 1.0 / (1.0 + e)
    else
        e = exp(u)
        return e / (1.0 + e)
    end
end

function _pressure_grid(T, x, sigma)
    log_sigma = sum(x .* log.(sigma))
    representative_sigma_m = exp(log_sigma) * 1.0e-10
    pressure_scale =
        (R_GAS / N_AVOGADRO) * T / representative_sigma_m^3

    pmin = max(1.0e-12, pressure_scale * 1.0e-16)
    pmax = min(
        1.0e15,
        max(pmin * 1.0e8, pressure_scale * 30.0),
    )
    return exp.(range(log(pmin), log(pmax); length=110))
end

function _bubble_residual_at_pressure(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    y_seed,
)
    liquid = _basic_phase_state(
        T,
        P,
        x,
        m,
        sigma,
        epsilon,
        kij,
        "liquid",
    )
    liquid === nothing && return nothing

    # Reject the trivial single-root solution before iterating on composition.
    liquid_vapor_root = _basic_phase_state(
        T,
        P,
        x,
        m,
        sigma,
        epsilon,
        kij,
        "vapor",
    )
    liquid_vapor_root === nothing && return nothing
    liquid.rho > liquid_vapor_root.rho * (1.0 + 1.0e-5) ||
        return nothing

    y1 = clamp(y_seed[1], 1.0e-12, 1.0 - 1.0e-12)
    u = log(y1 / (1.0 - y1))
    liquid_ratio = log(x[1] / x[2])
    inner_converged = false

    for _ in 1:80
        y1 = _logistic(u)
        y = [y1, 1.0 - y1]
        vapor = _basic_phase_state(
            T,
            P,
            y,
            m,
            sigma,
            epsilon,
            kij,
            "vapor",
        )
        vapor === nothing && return nothing

        target =
            liquid_ratio +
            (liquid.lnphi[1] - vapor.lnphi[1]) -
            (liquid.lnphi[2] - vapor.lnphi[2])
        error = target - u
        if abs(error) < 2.0e-10
            inner_converged = true
            break
        end
        u += 0.55 * clamp(error, -4.0, 4.0)
        u = clamp(u, -30.0, 30.0)
    end

    y1 = _logistic(u)
    y = [y1, 1.0 - y1]
    vapor = _basic_phase_state(
        T,
        P,
        y,
        m,
        sigma,
        epsilon,
        kij,
        "vapor",
    )
    vapor === nothing && return nothing

    lnK1 = liquid.lnphi[1] - vapor.lnphi[1]
    lnK2 = liquid.lnphi[2] - vapor.lnphi[2]
    logw1 = log(x[1]) + lnK1
    logw2 = log(x[2]) + lnK2
    logS = _logsumexp2(logw1, logw2)

    target =
        liquid_ratio +
        (liquid.lnphi[1] - vapor.lnphi[1]) -
        (liquid.lnphi[2] - vapor.lnphi[2])
    inner_converged |= abs(target - u) < 2.0e-8

    return (
        F=logS,
        y=y,
        liquid=liquid,
        vapor=vapor,
        inner_converged=inner_converged,
    )
end

function _bubble_output(P, x, result)
    y = result.y ./ sum(result.y)
    residual = 0.0
    for i in 1:2
        value =
            log(x[i]) + result.liquid.lnphi[i] -
            log(y[i]) - result.vapor.lnphi[i]
        residual = max(residual, abs(value))
    end

    separated =
        result.liquid.rho >
        result.vapor.rho * (1.0 + 1.0e-5)
    converged =
        result.inner_converged &&
        abs(result.F) < 1.0e-7 &&
        residual < 2.0e-6 &&
        separated

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=result.liquid.rho,
        rho_vapor_mol_m3=result.vapor.rho,
        converged=converged,
    )
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

function _pure_saturation(T, x, m, sigma, epsilon, kij, active)
    previous = nothing
    bracket = nothing

    for P in _pressure_grid(T, x, sigma)
        roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
        length(roots) >= 2 || continue

        vapor = _basic_phase_state(
            T,
            P,
            x,
            m,
            sigma,
            epsilon,
            kij,
            "vapor",
        )
        liquid = _basic_phase_state(
            T,
            P,
            x,
            m,
            sigma,
            epsilon,
            kij,
            "liquid",
        )
        vapor === nothing && continue
        liquid === nothing && continue
        liquid.rho > vapor.rho * (1.0 + 1.0e-5) || continue

        value = liquid.lnphi[active] - vapor.lnphi[active]
        current = (P=P, value=value, liquid=liquid, vapor=vapor)

        if abs(value) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=copy(x),
                rho_liquid_mol_m3=liquid.rho,
                rho_vapor_mol_m3=vapor.rho,
                converged=true,
            )
        end

        if previous !== nothing &&
           signbit(previous.value) != signbit(current.value)
            bracket = (previous, current)
            break
        end
        previous = current
    end

    bracket === nothing && return _failed_bubble()
    left, right = bracket
    best = abs(left.value) < abs(right.value) ? left : right

    for _ in 1:90
        log_mid = 0.5 * (log(left.P) + log(right.P))
        P = exp(log_mid)
        vapor = _basic_phase_state(
            T,
            P,
            x,
            m,
            sigma,
            epsilon,
            kij,
            "vapor",
        )
        liquid = _basic_phase_state(
            T,
            P,
            x,
            m,
            sigma,
            epsilon,
            kij,
            "liquid",
        )
        (vapor === nothing || liquid === nothing) &&
            return _failed_bubble()

        value = liquid.lnphi[active] - vapor.lnphi[active]
        current = (P=P, value=value, liquid=liquid, vapor=vapor)
        abs(value) < abs(best.value) && (best = current)

        if abs(value) < 1.0e-9 ||
           abs(log(right.P) - log(left.P)) < 1.0e-10
            best = current
            break
        end

        if signbit(left.value) == signbit(value)
            left = current
        else
            right = current
        end
    end

    return (
        P_Pa=best.P,
        y_vapor=copy(x),
        rho_liquid_mol_m3=best.liquid.rho,
        rho_vapor_mol_m3=best.vapor.rho,
        converged=abs(best.value) < 1.0e-6,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities in the liquid and vapor phases.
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
    T, x, mm, ss, ee, kk, _ = _validate_parameters(
        T_K,
        x_liquid,
        m,
        sigma_A,
        epsilon_K,
        kij;
        molar_mass_g_mol=molar_mass_g_mol,
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    if x[1] <= 1.0e-14
        return _pure_saturation(T, x, mm, ss, ee, kk, 2)
    elseif x[2] <= 1.0e-14
        return _pure_saturation(T, x, mm, ss, ee, kk, 1)
    end

    previous = nothing
    bracket = nothing
    y_seed = copy(x)

    for P in _pressure_grid(T, x, ss)
        result = _bubble_residual_at_pressure(
            T,
            P,
            x,
            mm,
            ss,
            ee,
            kk,
            y_seed,
        )
        result === nothing && continue
        result.inner_converged || continue
        y_seed = result.y

        if abs(result.F) < 1.0e-8
            output = _bubble_output(P, x, result)
            output.converged && return output
        end

        current = (P=P, result=result)
        if previous !== nothing &&
           signbit(previous.result.F) != signbit(current.result.F)
            bracket = (previous, current)
            break
        end
        previous = current
    end

    bracket === nothing && return _failed_bubble()
    left, right = bracket
    best =
        abs(left.result.F) < abs(right.result.F) ? left : right

    for _ in 1:90
        P = exp(0.5 * (log(left.P) + log(right.P)))
        seed = 0.5 .* (left.result.y .+ right.result.y)
        result = _bubble_residual_at_pressure(
            T,
            P,
            x,
            mm,
            ss,
            ee,
            kk,
            seed,
        )
        result === nothing && return _failed_bubble()
        result.inner_converged || return _failed_bubble()

        current = (P=P, result=result)
        abs(result.F) < abs(best.result.F) && (best = current)

        if abs(result.F) < 1.0e-9 ||
           abs(log(right.P) - log(left.P)) < 1.0e-10
            best = current
            break
        end

        if signbit(left.result.F) == signbit(result.F)
            left = current
        else
            right = current
        end
    end

    return _bubble_output(best.P, x, best.result)
end

end # module