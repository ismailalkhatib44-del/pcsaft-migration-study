module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7404

# Gross and Sadowski (2001), Table 1. Tuple index j + 1 corresponds
# to polynomial exponent j = 0,...,6.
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

_positive_finite(v) = isfinite(v) && v > 0.0

function _prepare_inputs(
    x,
    m,
    sigma_A,
    epsilon_K,
    kij;
    molar_mass_g_mol = nothing,
    required_n = nothing,
)
    xf = Float64.(collect(x))
    mf = Float64.(collect(m))
    sf = Float64.(collect(sigma_A))
    ef = Float64.(collect(epsilon_K))
    n = length(xf)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    required_n === nothing || n == required_n ||
        throw(ArgumentError("this calculation requires $required_n components"))
    length(mf) == n ||
        throw(DimensionMismatch("m must have the same length as x"))
    length(sf) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ef) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as x"))

    all(isfinite, xf) || throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0.0, xf) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xf)
    _positive_finite(sx) || throw(ArgumentError("composition has zero total"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xf ./= sx

    all(_positive_finite, mf) ||
        throw(ArgumentError("all segment numbers m must be positive and finite"))
    all(_positive_finite, sf) ||
        throw(ArgumentError("all segment diameters must be positive and finite"))
    all(_positive_finite, ef) ||
        throw(ArgumentError("all epsilon_K values must be positive and finite"))

    kf = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end
    size(kf) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, kf) || throw(ArgumentError("kij contains a nonfinite value"))
    maximum(abs.(kf .- transpose(kf))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(kf[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        kf[i, i] = 0.0
    end

    molar = nothing
    if molar_mass_g_mol !== nothing
        molar = Float64.(collect(molar_mass_g_mol))
        length(molar) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have the same length as x"))
        all(_positive_finite, molar) ||
            throw(ArgumentError("all molar masses must be positive and finite"))
    end

    return xf, mf, sf, ef, molar, kf
end

function _diameters(T, sigma, epsilon)
    return [
        sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        for i in eachindex(sigma)
    ]
end

function _eta_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    s3 = 0.0
    for i in eachindex(x)
        s3 += x[i] * m[i] * d[i]^3
    end
    # eta = rho_mol_m3 * factor
    return (pi / 6.0) * AVOGADRO * 1.0e-30 * s3
end

"""
Internal PC-SAFT evaluation at fixed temperature, molar density, and
normalized composition. Density is in mol/m^3; sigma and all internal
diameters are in angstrom.
"""
function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    _positive_finite(T) || throw(DomainError(T, "temperature must be positive"))
    _positive_finite(rho_mol) ||
        throw(DomainError(rho_mol, "molar density must be positive"))

    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_num = rho_mol * AVOGADRO / ANGSTROM3_PER_M3

    mbar = 0.0
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:ncomp
        xim = x[i] * m[i]
        mbar += xim
        s0 += xim
        s1 += xim * d[i]
        s2 += xim * d[i]^2
        s3 += xim * d[i]^3
    end

    fac = (pi / 6.0) * rho_num
    zeta0 = fac * s0
    zeta1 = fac * s1
    zeta2 = fac * s2
    zeta3 = fac * s3
    eta = zeta3

    (isfinite(eta) && eta > 0.0 && eta < ETA_LIMIT) ||
        throw(DomainError(eta, "packing fraction is outside the physical domain"))

    om = 1.0 - eta
    gii = zeros(Float64, ncomp)
    rho_dgii = zeros(Float64, ncomp)

    for i in 1:ncomp
        q = 0.5 * d[i]
        gii[i] =
            1.0 / om +
            3.0 * q * zeta2 / om^2 +
            2.0 * q^2 * zeta2^2 / om^3

        rho_dgii[i] =
            eta / om^2 +
            q * (3.0 * zeta2 / om^2 + 6.0 * zeta2 * eta / om^3) +
            q^2 * (4.0 * zeta2^2 / om^3 + 6.0 * zeta2^2 * eta / om^4)
    end

    Z_hs =
        eta / om +
        3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
        zeta2^3 * (3.0 - eta) / (zeta0 * om^3)

    Z_hc = mbar * Z_hs
    for i in 1:ncomp
        Z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    C1den =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)
    C1 = inv(C1den)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 0:6
        ai = A0[j + 1] + f1 * A1[j + 1] + f2 * A2[j + 1]
        bi = B0[j + 1] + f1 * B1[j + 1] + f2 * B2[j + 1]
        ep = eta^j
        I1 += ai * ep
        I2 += bi * ep
        detaI1 += ai * (j + 1.0) * ep
        detaI2 += bi * (j + 1.0) * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp
        for j in 1:ncomp
            sigmaij = 0.5 * (sigma[i] + sigma[j])
            epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
            reduced_epsilon = epsilonij / T
            mix1 += common * reduced_epsilon
            mix2 += common * reduced_epsilon^2
        end
    end

    Z_disp =
        -2.0 * pi * rho_num * detaI1 * mix1 -
        pi * rho_num * mbar * (C1 * detaI2 + C2 * eta * I2) * mix2

    Z = 1.0 + Z_hc + Z_disp
    pressure = rho_mol * R_GAS * T * Z

    # Gross and Sadowski (2001), eqs. A.6, A.4, and A.10.
    a_hs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (eta * om^2) +
        (zeta2^3 / eta^2 - zeta0) * log1p(-eta)
    ) / zeta0

    a_hc = mbar * a_hs
    for i in 1:ncomp
        a_hc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    a_disp =
        -2.0 * pi * rho_num * I1 * mix1 -
        pi * rho_num * mbar * C1 * I2 * mix2

    alpha = a_hc + a_disp

    all(isfinite, (alpha, Z, pressure)) ||
        throw(DomainError(eta, "PC-SAFT evaluation produced a nonfinite result"))

    return (
        alpha = alpha,
        Z = Z,
        P_Pa = pressure,
        eta = eta,
    )
end

function _safe_core(T, rho, x, m, sigma, epsilon, kij)
    try
        return _core(T, rho, x, m, sigma, epsilon, kij)
    catch err
        if err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4 * T, 1.0e-4)
    if T - 2.0 * h <= 0.0
        h = T / 4.1
    end

    fm2 = _core(T - 2.0 * h, rho, x, m, sigma, epsilon, kij).alpha
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).alpha
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).alpha
    fp2 = _core(T + 2.0 * h, rho, x, m, sigma, epsilon, kij).alpha

    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

"""
Calculate residual chemical potentials divided by RT by differentiating
the extensive residual Helmholtz energy with respect to mole number at
fixed T, V, and all other mole numbers. A five-point formula is used.
"""
function _mu_res_over_RT(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = zeros(Float64, ncomp)
    h = 1.0e-5

    function extensive_alpha(k, delta)
        amounts = copy(x)
        amounts[k] += delta
        ntotal = sum(amounts)
        ntotal > 0.0 ||
            throw(DomainError(ntotal, "nonpositive perturbed mole number"))
        all(v -> v >= 0.0, amounts) ||
            throw(DomainError(amounts[k], "negative perturbed mole number"))
        composition = amounts ./ ntotal
        perturbed_rho = rho * ntotal
        return ntotal *
               _core(
                   T,
                   perturbed_rho,
                   composition,
                   m,
                   sigma,
                   epsilon,
                   kij,
               ).alpha
    end

    for k in 1:ncomp
        if x[k] > 2.0 * h
            fm2 = extensive_alpha(k, -2.0 * h)
            fm1 = extensive_alpha(k, -h)
            fp1 = extensive_alpha(k, h)
            fp2 = extensive_alpha(k, 2.0 * h)
            result[k] = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
        else
            f0 = extensive_alpha(k, 0.0)
            f1 = extensive_alpha(k, h)
            f2 = extensive_alpha(k, 2.0 * h)
            f3 = extensive_alpha(k, 3.0 * h)
            f4 = extensive_alpha(k, 4.0 * h)
            result[k] =
                (-25.0 * f0 + 48.0 * f1 - 36.0 * f2 + 16.0 * f3 - 3.0 * f4) /
                (12.0 * h)
        end
    end

    return result
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    Z > 0.0 || throw(DomainError(Z, "fugacity requires positive Z"))
    return _mu_res_over_RT(T, rho, x, m, sigma, epsilon, kij) .- log(Z)
end

function _eta_grid()
    values = Float64[]
    append!(values, exp.(range(log(1.0e-14), log(0.04); length = 100)))
    append!(values, range(0.04, ETA_LIMIT; length = 280))
    sort!(unique!(values))
    return values
end

function _bisect_eta(residual, lo, hi, flo, fhi, target_pressure)
    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fm = residual(mid)
        isfinite(fm) || return nothing

        if abs(fm) <= max(1.0e-7, 1.0e-11 * target_pressure) ||
           abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-12)
            return mid
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, target_pressure, x, m, sigma, epsilon, kij)
    eta_factor = _eta_factor(T, x, m, sigma, epsilon)
    grid = _eta_grid()

    function residual(eta)
        rho = eta / eta_factor
        state = _safe_core(T, rho, x, m, sigma, epsilon, kij)
        return state === nothing ? NaN : state.P_Pa - target_pressure
    end

    roots_eta = Float64[]
    previous_eta = grid[1]
    previous_f = residual(previous_eta)
    previous_valid = isfinite(previous_f)

    if previous_valid && previous_f == 0.0
        push!(roots_eta, previous_eta)
    end

    for q in 2:length(grid)
        eta = grid[q]
        f = residual(eta)
        valid = isfinite(f)

        if valid
            if f == 0.0
                push!(roots_eta, eta)
            elseif previous_valid && signbit(previous_f) != signbit(f)
                root = _bisect_eta(
                    residual,
                    previous_eta,
                    eta,
                    previous_f,
                    f,
                    target_pressure,
                )
                root === nothing || push!(roots_eta, root)
            end
        end

        previous_eta = eta
        previous_f = f
        previous_valid = valid
    end

    densities = sort([eta / eta_factor for eta in roots_eta])
    unique_densities = Float64[]
    for rho in densities
        if isempty(unique_densities) ||
           abs(rho - unique_densities[end]) >
           1.0e-7 * max(rho, unique_densities[end], 1.0)
            push!(unique_densities, rho)
        end
    end
    return unique_densities
end

function _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best_rho = nothing
    best_g = Inf
    for rho in roots
        state = _safe_core(T, rho, x, m, sigma, epsilon, kij)
        state === nothing && continue
        state.Z > 0.0 || continue
        # Residual Gibbs energy at fixed T, P, and composition, eq. A.50.
        gres_over_RT = state.alpha + state.Z - 1.0 - log(state.Z)
        if gres_over_RT < best_g
            best_g = gres_over_RT
            best_rho = rho
        end
    end
    return best_rho
end

_state_failure(n) = (
    rho_mol_m3 = NaN,
    rho_kg_m3 = NaN,
    Z = NaN,
    Ares_J_mol = NaN,
    Hres_J_mol = NaN,
    Sres_J_mol_K = NaN,
    lnphi = fill(NaN, n),
    phi = fill(NaN, n),
    converged = false,
)

_pressure_failure() = (
    P_Pa = NaN,
    Z = NaN,
    Ares_J_mol = NaN,
    converged = false,
)

_bubble_failure() = (
    P_Pa = NaN,
    y_vapor = fill(NaN, 2),
    rho_liquid_mol_m3 = NaN,
    rho_vapor_mol_m3 = NaN,
    converged = false,
)

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m^3, Pa, and J/mol. `sigma_A` is in angstrom.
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
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    _positive_finite(T) || throw(ArgumentError("T_K must be positive and finite"))
    _positive_finite(rho) ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    xf, mf, sf, ef, _, kf =
        _prepare_inputs(x, m, sigma_A, epsilon_K, kij)

    state = _safe_core(T, rho, xf, mf, sf, ef, kf)
    state === nothing && return _pressure_failure()

    return (
        P_Pa = state.P_Pa,
        Z = state.Z,
        Ares_J_mol = R_GAS * T * state.alpha,
        converged = isfinite(state.P_Pa) && state.Z > 0.0,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component non-associating PC-SAFT state.
`phase` must be `"stable"`, `"vapor"`, or `"liquid"`.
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
    T = Float64(T_K)
    pressure = Float64(P_Pa)
    _positive_finite(T) || throw(ArgumentError("T_K must be positive and finite"))
    _positive_finite(pressure) ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    xf, mf, sf, ef, molar, kf = _prepare_inputs(
        x,
        m,
        sigma_A,
        epsilon_K,
        kij;
        molar_mass_g_mol = molar_mass_g_mol,
    )

    roots = _density_roots(T, pressure, xf, mf, sf, ef, kf)
    rho = _select_density(
        roots,
        phase_name,
        T,
        xf,
        mf,
        sf,
        ef,
        kf,
    )
    rho === nothing && return _state_failure(length(xf))

    try
        state = _core(T, rho, xf, mf, sf, ef, kf)
        dadt = _temperature_derivative(T, rho, xf, mf, sf, ef, kf)
        lnphi = _lnphi(T, rho, xf, mf, sf, ef, kf, state.Z)
        phi = [exp(clamp(v, -700.0, 700.0)) for v in lnphi]

        Ares = R_GAS * T * state.alpha
        Hres = R_GAS * T * (-T * dadt + state.Z - 1.0)

        # Entropy departure associated with the residual Helmholtz
        # convention used by the supplied reference data:
        # Sres = -(d Ares / dT) at fixed molar density and composition.
        Sres = -R_GAS * (state.alpha + T * dadt)

        mean_molar_mass_kg_mol = sum(xf .* molar) / 1000.0
        mass_density = rho * mean_molar_mass_kg_mol

        pressure_error =
            abs(state.P_Pa - pressure) / max(pressure, 1.0)

        return (
            rho_mol_m3 = rho,
            rho_kg_m3 = mass_density,
            Z = state.Z,
            Ares_J_mol = Ares,
            Hres_J_mol = Hres,
            Sres_J_mol_K = Sres,
            lnphi = lnphi,
            phi = phi,
            converged = (
                all(isfinite, (rho, state.Z, Ares, Hres, Sres)) &&
                all(isfinite, lnphi) &&
                state.Z > 0.0 &&
                pressure_error <= 1.0e-8
            ),
        )
    catch err
        if err isa DomainError || err isa OverflowError
            return _state_failure(length(xf))
        end
        rethrow()
    end
end

function _phase_eval(T, pressure, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    rho = _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    rho === nothing && return nothing

    try
        state = _core(T, rho, x, m, sigma, epsilon, kij)
        state.Z > 0.0 || return nothing
        lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, state.Z)
        all(isfinite, lnphi) || return nothing
        return (
            rho = rho,
            Z = state.Z,
            lnphi = lnphi,
            root_count = length(roots),
        )
    catch err
        if err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _logsumexp(values)
    vmax = maximum(values)
    isfinite(vmax) || return vmax
    return vmax + log(sum(exp(v - vmax) for v in values))
end

function _seed_composition(seed, liquid_x)
    y = Float64.(collect(seed))
    length(y) == length(liquid_x) || (y = copy(liquid_x))

    for i in eachindex(y)
        if liquid_x[i] == 0.0
            y[i] = 0.0
        elseif !isfinite(y[i]) || y[i] <= 0.0
            y[i] = liquid_x[i]
        end
    end

    sy = sum(y)
    if !(isfinite(sy) && sy > 0.0)
        y = copy(liquid_x)
        sy = sum(y)
    end
    y ./= sy
    return y
end

"""
At fixed pressure, solve the vapor-composition fixed point and return
log(sum(x_i K_i)), whose zero is the bubble condition.
"""
function _bubble_at_pressure(
    T,
    pressure,
    liquid_x,
    m,
    sigma,
    epsilon,
    kij,
    seed,
)
    liquid = _phase_eval(
        T,
        pressure,
        liquid_x,
        m,
        sigma,
        epsilon,
        kij,
        "liquid",
    )
    liquid === nothing && return nothing

    y = _seed_composition(seed, liquid_x)
    previous_error = Inf

    for _ in 1:100
        vapor = _phase_eval(
            T,
            pressure,
            y,
            m,
            sigma,
            epsilon,
            kij,
            "vapor",
        )
        vapor === nothing && return nothing

        logterms = fill(-Inf, length(liquid_x))
        for i in eachindex(liquid_x)
            if liquid_x[i] > 0.0
                logterms[i] =
                    log(liquid_x[i]) + liquid.lnphi[i] - vapor.lnphi[i]
            end
        end

        logS = _logsumexp(logterms)
        isfinite(logS) || return nothing

        ynew = zeros(Float64, length(y))
        for i in eachindex(y)
            if isfinite(logterms[i])
                ynew[i] = exp(logterms[i] - logS)
            end
        end

        err = maximum(abs.(ynew .- y))
        if err <= 2.0e-10
            y = ynew
            vapor = _phase_eval(
                T,
                pressure,
                y,
                m,
                sigma,
                epsilon,
                kij,
                "vapor",
            )
            vapor === nothing && return nothing

            for i in eachindex(liquid_x)
                if liquid_x[i] > 0.0
                    logterms[i] =
                        log(liquid_x[i]) +
                        liquid.lnphi[i] -
                        vapor.lnphi[i]
                else
                    logterms[i] = -Inf
                end
            end
            logS = _logsumexp(logterms)

            # A genuine two-phase solution must have distinguishable
            # liquid and vapor densities.
            liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing

            return (
                logS = logS,
                y = y,
                liquid = liquid,
                vapor = vapor,
            )
        end

        damping = err > previous_error ? 0.25 : 0.5
        y .= (1.0 - damping) .* y .+ damping .* ynew
        y ./= sum(y)
        previous_error = err
    end

    return nothing
end

function _bubble_result(pressure, evaluation)
    return (
        P_Pa = pressure,
        y_vapor = evaluation.y ./ sum(evaluation.y),
        rho_liquid_mol_m3 = evaluation.liquid.rho,
        rho_vapor_mol_m3 = evaluation.vapor.rho,
        converged = (
            isfinite(pressure) &&
            pressure > 0.0 &&
            abs(evaluation.logS) <= 1.0e-7 &&
            evaluation.liquid.rho > evaluation.vapor.rho
        ),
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
    T = Float64(T_K)
    _positive_finite(T) || throw(ArgumentError("T_K must be positive and finite"))

    x, mf, sf, ef, _, kf = _prepare_inputs(
        x_liquid,
        m,
        sigma_A,
        epsilon_K,
        kij;
        molar_mass_g_mol = molar_mass_g_mol,
        required_n = 2,
    )

    eta_factor = _eta_factor(T, x, mf, sf, ef)
    pressure_scale = R_GAS * T / eta_factor
    pressure_min = max(1.0e-6, pressure_scale * 1.0e-12)
    pressure_max = max(pressure_scale * 1.0e3, pressure_min * 1.0e12)

    previous = nothing
    bracket = nothing
    seed = copy(x)

    for logpressure in range(
        log(pressure_min),
        log(pressure_max);
        length = 141,
    )
        pressure = exp(logpressure)
        evaluation = _bubble_at_pressure(
            T,
            pressure,
            x,
            mf,
            sf,
            ef,
            kf,
            seed,
        )

        if evaluation === nothing
            previous = nothing
            seed = copy(x)
            continue
        end

        seed = evaluation.y
        if abs(evaluation.logS) <= 1.0e-8
            return _bubble_result(pressure, evaluation)
        end

        current = (pressure = pressure, evaluation = evaluation)
        if previous !== nothing &&
           signbit(previous.evaluation.logS) != signbit(evaluation.logS)
            bracket = (previous, current)
            break
        end
        previous = current
    end

    bracket === nothing && return _bubble_failure()

    low = bracket[1]
    high = bracket[2]
    middle = nothing

    for _ in 1:100
        logmid = 0.5 * (log(low.pressure) + log(high.pressure))
        pressure = exp(logmid)
        seed = 0.5 .* (low.evaluation.y .+ high.evaluation.y)
        evaluation = _bubble_at_pressure(
            T,
            pressure,
            x,
            mf,
            sf,
            ef,
            kf,
            seed,
        )

        if evaluation === nothing
            evaluation = _bubble_at_pressure(
                T,
                pressure,
                x,
                mf,
                sf,
                ef,
                kf,
                low.evaluation.y,
            )
        end
        evaluation === nothing && return _bubble_failure()

        middle = (pressure = pressure, evaluation = evaluation)

        if abs(evaluation.logS) <= 1.0e-9 ||
           abs(log(high.pressure) - log(low.pressure)) <= 1.0e-10
            return _bubble_result(pressure, evaluation)
        end

        if signbit(low.evaluation.logS) == signbit(evaluation.logS)
            low = middle
        else
            high = middle
        end
    end

    best = abs(low.evaluation.logS) <= abs(high.evaluation.logS) ? low : high
    abs(best.evaluation.logS) <= 1.0e-7 || return _bubble_failure()
    return _bubble_result(best.pressure, best.evaluation)
end

end # module