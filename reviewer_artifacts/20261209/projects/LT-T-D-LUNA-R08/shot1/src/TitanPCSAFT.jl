module TitanPCSAFT

using LinearAlgebra
using Printf

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM_CUBED_PER_METER_CUBED = 1.0e30
const ETA_MAX = 0.7404
const TINY = 1.0e-14

const A_UNIVERSAL = [
     0.9105631445  -0.3084016918  -0.0906148351
     0.6361281449   0.1860531159   0.4527842806
     2.6861347891  -2.5030047259   0.5962700728
   -26.547362491   21.419793629  -1.7241829131
    97.759208784  -65.255885330  -4.1302112531
  -159.59154087    83.318680481  13.776631870
    91.297774084  -33.746922930  -8.6728470368
]

const B_UNIVERSAL = [
     0.7240946941  -0.5755498075   0.0976883116
     2.2382791861   0.6995095521  -0.2557574982
    -4.0025849485   3.8925673390  -9.1558561530
   -21.003576815  -17.215471648  20.642075974
    26.855641363  192.67226447  -38.804430052
   206.55133841  -161.82646165   93.626774077
  -355.60235612  -165.20769346  -29.666905585
]

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(value))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$name contains a non-finite value"))
    return result
end

function _validate_inputs(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
                          require_mass::Bool)
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    n = length(xv)

    length(mv) == n || throw(DimensionMismatch("x and m have different lengths"))
    length(sv) == n || throw(DimensionMismatch("x and sigma_A have different lengths"))
    length(ev) == n || throw(DimensionMismatch("x and epsilon_K have different lengths"))

    any(v -> v <= 0.0, mv) && throw(ArgumentError("all segment numbers m must be positive"))
    any(v -> v <= 0.0, sv) && throw(ArgumentError("all segment diameters must be positive"))
    any(v -> v <= 0.0, ev) && throw(ArgumentError("all epsilon/k values must be positive"))

    any(v -> v < 0.0, xv) && throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("mole fractions must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xv ./= sx

    massv = nothing
    if require_mass
        massv = _vector(molar_mass_g_mol, "molar_mass_g_mol")
        length(massv) == n ||
            throw(DimensionMismatch("x and molar_mass_g_mol have different lengths"))
        any(v -> v <= 0.0, massv) &&
            throw(ArgumentError("all molar masses must be positive"))
    end

    size(kij, 1) == n && size(kij, 2) == n ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    K = Matrix{Float64}(Float64.(kij))
    all(isfinite, K) || throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return xv, mv, sv, ev, massv, K
end

function _check_temperature_pressure(T_K, P_Pa)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))
    return T, P
end

function _check_temperature_density(T_K, rho_mol_m3)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive"))
    return T, rho
end

function _segment_diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar, table)
    r1 = (mbar - 1.0) / mbar
    r2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    result = Vector{Float64}(undef, 7)
    for i in 1:7
        result[i] = table[i, 1] + r1 * table[i, 2] + r2 * table[i, 3]
    end
    return result
end

function _core_from_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0.0 && eta < 1.0 || throw(DomainError(eta, "packing fraction is outside (0,1)"))

    n = length(x)
    d = _segment_diameters(T, sigma, epsilon)
    mbar = dot(x, m)
    moments = zeros(Float64, 4)

    for order in 0:3
        moments[order + 1] = sum(x[i] * m[i] * d[i]^order for i in 1:n)
    end

    moments[4] > 0.0 || throw(DomainError(moments[4], "segment-volume moment is nonpositive"))

    rho_num_A3 = 6.0 * eta / (pi * moments[4])
    rho_mol_m3 = rho_num_A3 * ANGSTROM_CUBED_PER_METER_CUBED / AVOGADRO

    zeta = zeros(Float64, 4)
    for order in 0:3
        zeta[order + 1] = pi / 6.0 * rho_num_A3 * moments[order + 1]
    end

    z0, z1, z2, z3 = zeta
    one_minus = 1.0 - z3
    one_minus > 0.0 || throw(DomainError(z3, "packing fraction is too large"))

    zhs = z3 / one_minus +
          3.0 * z1 * z2 / z0 / one_minus^2 +
          (3.0 * z2^3 - z3 * z2^3) / z0 / one_minus^3

    gii = zeros(Float64, n)
    rho_dgii = zeros(Float64, n)

    for i in 1:n
        dij = d[i] * d[i] / (d[i] + d[i])
        gii[i] = 1.0 / one_minus +
                 dij * 3.0 * z2 / one_minus^2 +
                 dij^2 * 2.0 * z2^2 / one_minus^3

        rho_dgii[i] = z3 / one_minus^2 +
                      dij * (3.0 * z2 / one_minus^2 +
                             6.0 * z2 * z3 / one_minus^3) +
                      dij^2 * (4.0 * z2^2 / one_minus^3 +
                               6.0 * z2^2 * z3 / one_minus^4)
    end

    zhc = mbar * zhs -
          sum(x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i] for i in 1:n)

    sigma_ij = Matrix{Float64}(undef, n, n)
    epsilon_ij = Matrix{Float64}(undef, n, n)

    for i in 1:n
        for j in 1:n
            sigma_ij[i, j] = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij[i, j] =
                sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        end
    end

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (one_minus^2 * (2.0 - eta)^2)
    )

    acoef = _coefficients(mbar, A_UNIVERSAL)
    bcoef = _coefficients(mbar, B_UNIVERSAL)

    I1 = sum(acoef[i] * eta^(i - 1) for i in 1:7)
    I2 = sum(bcoef[i] * eta^(i - 1) for i in 1:7)

    d_eta_eta_I1 = sum(acoef[i] * i * eta^(i - 1) for i in 1:7)
    d_eta_eta_I2 = sum(bcoef[i] * i * eta^(i - 1) for i in 1:7)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_minus^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus^3 * (2.0 - eta)^3)
    )

    m2_e_sigma3 = 0.0
    m2_e2_sigma3 = 0.0

    for i in 1:n
        for j in 1:n
            sij3 = sigma_ij[i, j]^3
            e_over_t = epsilon_ij[i, j] / T
            weight = x[i] * x[j] * m[i] * m[j] * sij3
            m2_e_sigma3 += weight * e_over_t
            m2_e2_sigma3 += weight * e_over_t^2
        end
    end

    zdisp = -2.0 * pi * rho_num_A3 * d_eta_eta_I1 * m2_e_sigma3 -
            pi * rho_num_A3 * mbar *
            (c1 * d_eta_eta_I2 + c2 * eta * I2) * m2_e2_sigma3

    Z = 1.0 + zhc + zdisp
    isfinite(Z) || throw(DomainError(Z, "non-finite compressibility factor"))
    Z > 0.0 || throw(DomainError(Z, "nonpositive compressibility factor"))

    ahs = (
        3.0 * z1 * z2 / one_minus +
        z2^3 / z3 / one_minus^2 +
        (z2^3 / z3^2 - z0) * log(one_minus)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * pi * rho_num_A3 * I1 * m2_e_sigma3 -
            pi * rho_num_A3 * mbar * c1 * I2 * m2_e2_sigma3

    ares = ahc + adisp
    P = Z * R_GAS * T * rho_mol_m3

    return (
        P_Pa = P,
        Z = Z,
        a = ares,
        Ares_J_mol = R_GAS * T * ares,
        rho_num_A3 = rho_num_A3,
        rho_mol_m3 = rho_mol_m3,
        eta = eta,
        d = d,
        zeta = zeta,
        mbar = mbar,
        gii = gii,
        zhc = zhc,
        zdisp = zdisp,
        I1 = I1,
        I2 = I2,
        C1 = c1,
        C2 = c2
    )
end

function _core_from_density(T, rho_num_A3, x, m, sigma, epsilon, kij)
    rho_num_A3 > 0.0 || throw(DomainError(rho_num_A3, "number density must be positive"))
    d = _segment_diameters(T, sigma, epsilon)
    segment_volume = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    eta = pi / 6.0 * rho_num_A3 * segment_volume
    return _core_from_eta(T, eta, x, m, sigma, epsilon, kij)
end

function _pressure_at_eta(T, eta, Ptarget, x, m, sigma, epsilon, kij)
    try
        state = _core_from_eta(T, eta, x, m, sigma, epsilon, kij)
        return state.P_Pa / Ptarget - 1.0
    catch
        return NaN
    end
end

function _bisect_eta(T, lo, hi, flo, fhi, Ptarget, x, m, sigma, epsilon, kij)
    for _ in 1:120
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, Ptarget, x, m, sigma, epsilon, kij)

        if isfinite(fm) && abs(fm) < 1.0e-11
            return mid
        end

        if !isfinite(fm)
            hi = mid
            fhi = fm
            continue
        end

        if abs(hi - lo) / max(mid, 1.0e-12) < 1.0e-11
            return mid
        end

        if flo == 0.0
            return lo
        elseif fhi == 0.0
            return hi
        elseif flo * fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _newton_eta(T, guess, Ptarget, x, m, sigma, epsilon, kij)
    eta = clamp(guess, 1.0e-12, ETA_MAX)
    for _ in 1:80
        f = _pressure_at_eta(T, eta, Ptarget, x, m, sigma, epsilon, kij)
        isfinite(f) || return nothing
        abs(f) < 1.0e-9 && return eta

        h = max(eta * 1.0e-4, 1.0e-10)
        elo = max(eta - h, 1.0e-12)
        ehi = min(eta + h, ETA_MAX)
        flo = _pressure_at_eta(T, elo, Ptarget, x, m, sigma, epsilon, kij)
        fhi = _pressure_at_eta(T, ehi, Ptarget, x, m, sigma, epsilon, kij)

        isfinite(flo) && isfinite(fhi) || return nothing
        derivative = (fhi - flo) / (ehi - elo)
        isfinite(derivative) && abs(derivative) > 1.0e-14 || return nothing

        next_eta = eta - f / derivative
        next_eta > 1.0e-12 && next_eta < ETA_MAX || return nothing
        eta = next_eta
    end
    return nothing
end

function _find_density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    grid = collect(exp.(range(log(1.0e-12), log(ETA_MAX), length = 360)))
    roots = Float64[]

    previous_eta = grid[1]
    previous_f = _pressure_at_eta(
        T, previous_eta, Ptarget, x, m, sigma, epsilon, kij
    )

    for eta in grid[2:end]
        f = _pressure_at_eta(T, eta, Ptarget, x, m, sigma, epsilon, kij)

        if isfinite(previous_f) && isfinite(f)
            if abs(previous_f) < 1.0e-11
                push!(roots, previous_eta)
            elseif previous_f * f < 0.0
                push!(
                    roots,
                    _bisect_eta(
                        T, previous_eta, eta, previous_f, f,
                        Ptarget, x, m, sigma, epsilon, kij
                    )
                )
            end
        end

        previous_eta = eta
        previous_f = f
    end

    for guess in (1.0e-10, 1.0e-7, 1.0e-4, 1.0e-2, 0.05, 0.2, 0.5, 0.7)
        candidate = _newton_eta(
            T, guess, Ptarget, x, m, sigma, epsilon, kij
        )
        candidate === nothing || push!(roots, candidate)
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if root > 0.0 && root < ETA_MAX &&
           all(abs(root - old) > 1.0e-7 * max(root, old, 1.0e-8)
               for old in unique_roots)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _reduced_mu(T, rho_num_A3, core, x, m, sigma, epsilon, kij)
    n = length(x)
    n == 1 && return [core.a + core.Z - 1.0]

    derivatives = zeros(Float64, n)

    for k in 1:n
        if x[k] > 1.0e-7
            h = min(1.0e-6, 0.25 * x[k])
            h = max(h, 1.0e-10)
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            plus = _core_from_density(
                T, rho_num_A3, xp, m, sigma, epsilon, kij
            )
            minus = _core_from_density(
                T, rho_num_A3, xm, m, sigma, epsilon, kij
            )
            derivatives[k] = (plus.a - minus.a) / (2.0 * h)
        else
            h = 1.0e-8
            xp = copy(x)
            xp[k] += h
            plus = _core_from_density(
                T, rho_num_A3, xp, m, sigma, epsilon, kij
            )
            derivatives[k] = (plus.a - core.a) / h
        end
    end

    weighted_derivative = dot(x, derivatives)
    return core.a .+ core.Z .- 1.0 .+ derivatives .- weighted_derivative
end

function _failed_state(n, phase_name, message)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        mu_res_J_mol = fill(NaN, n),
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        eta = NaN,
        converged = false,
        phase = phase_name,
        message = message
    )
end

function _state_from_core(T, core, x, m, mass_g_mol, sigma, epsilon, kij,
                          phase_name; caloric::Bool)
    rho_num = core.rho_num_A3
    mu_reduced = _reduced_mu(
        T, rho_num, core, x, m, sigma, epsilon, kij
    )
    lnphi = mu_reduced .- log(core.Z)
    phi = exp.(lnphi)

    Hres = NaN
    Sres = NaN

    if caloric
        h = max(1.0e-4 * T, 1.0e-3)
        plus = _core_from_density(
            T + h, rho_num, x, m, sigma, epsilon, kij
        )
        minus = _core_from_density(
            T - h, rho_num, x, m, sigma, epsilon, kij
        )
        da_dT = (plus.a - minus.a) / (2.0 * h)

        Hres = R_GAS * T * (-T * da_dT + core.Z - 1.0)
        Sres = R_GAS * (-T * da_dT - core.a + log(core.Z))
    end

    mean_mass_kg_mol = dot(x, mass_g_mol) / 1000.0
    rho_mass = core.rho_mol_m3 * mean_mass_kg_mol

    return (
        rho_mol_m3 = core.rho_mol_m3,
        rho_mass_kg_m3 = rho_mass,
        rho_kg_m3 = rho_mass,
        Z = core.Z,
        Ares_J_mol = core.Ares_J_mol,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        mu_res_J_mol = R_GAS * T .* mu_reduced,
        lnphi = lnphi,
        phi = phi,
        eta = core.eta,
        converged = true,
        phase = phase_name,
        message = "converged"
    )
end

function _state_eval(T, P, x, m, sigma, epsilon, mass_g_mol, kij,
                     phase_name; caloric::Bool)
    roots = _find_density_roots(T, P, x, m, sigma, epsilon, kij)

    isempty(roots) &&
        return _failed_state(length(x), phase_name, "no physical density root found")

    selected_eta = if phase_name == "vapor"
        minimum(roots)
    elseif phase_name == "liquid"
        maximum(roots)
    else
        candidates = [
            _core_from_eta(T, eta, x, m, sigma, epsilon, kij)
            for eta in roots
        ]
        gibbs = [
            candidate.a + candidate.Z - 1.0 - log(candidate.Z)
            for candidate in candidates
        ]
        roots[argmin(gibbs)]
    end

    core = _core_from_eta(
        T, selected_eta, x, m, sigma, epsilon, kij
    )

    return _state_from_core(
        T, core, x, m, mass_g_mol, sigma, epsilon, kij,
        phase_name; caloric = caloric
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, P = _check_temperature_pressure(T_K, P_Pa)
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    xv, mv, sv, ev, massv, K = _validate_inputs(
        x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
        require_mass = true
    )

    return _state_eval(
        T, P, xv, mv, sv, ev, massv, K, phase_name;
        caloric = true
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, rho_mol = _check_temperature_density(T_K, rho_mol_m3)

    xv, mv, sv, ev, _, K = _validate_inputs(
        x, m, sigma_A, epsilon_K, nothing, kij;
        require_mass = false
    )

    rho_num_A3 = rho_mol * AVOGADRO / ANGSTROM_CUBED_PER_METER_CUBED
    core = _core_from_density(
        T, rho_num_A3, xv, mv, sv, ev, K
    )

    return (
        P_Pa = core.P_Pa,
        Z = core.Z,
        Ares_J_mol = core.Ares_J_mol,
        rho_mol_m3 = rho_mol,
        eta = core.eta,
        converged = true,
        message = "converged"
    )
end

function _logit(p)
    p > 0.0 && p < 1.0 || throw(ArgumentError("composition must be strictly between zero and one"))
    return log(p / (1.0 - p))
end

function _logistic(q)
    q = clamp(q, -40.0, 40.0)
    if q >= 0.0
        e = exp(-q)
        return 1.0 / (1.0 + e)
    else
        e = exp(q)
        return e / (1.0 + e)
    end
end

function _bubble_residual(T, logP, q, xl, m, sigma, epsilon, mass, kij)
    P = exp(logP)
    y1 = _logistic(q)
    y = [y1, 1.0 - y1]

    liquid = _state_eval(
        T, P, xl, m, sigma, epsilon, mass, kij, "liquid";
        caloric = false
    )
    vapor = _state_eval(
        T, P, y, m, sigma, epsilon, mass, kij, "vapor";
        caloric = false
    )

    liquid.converged && vapor.converged || return nothing

    residual = [
        log(xl[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(xl[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]

    return residual, liquid, vapor, y
end

function _bubble_attempt(T, P0, q0, xl, m, sigma, epsilon, mass, kij)
    logP = log(P0)
    q = q0

    for iteration in 1:50
        current = _bubble_residual(
            T, logP, q, xl, m, sigma, epsilon, mass, kij
        )
        current === nothing && return nothing

        residual, liquid, vapor, y = current
        residual_norm = norm(residual)

        if residual_norm < 1.0e-8
            return (
                P_Pa = exp(logP),
                y_vapor = y,
                rho_liquid_mol_m3 = liquid.rho_mol_m3,
                rho_vapor_mol_m3 = vapor.rho_mol_m3,
                iterations = iteration,
                converged = true,
                message = "converged"
            )
        end

        du = 1.0e-4
        dq = 1.0e-4

        rp_data = _bubble_residual(
            T, logP + du, q, xl, m, sigma, epsilon, mass, kij
        )
        rm_data = _bubble_residual(
            T, logP - du, q, xl, m, sigma, epsilon, mass, kij
        )
        rq_data = _bubble_residual(
            T, logP, q + dq, xl, m, sigma, epsilon, mass, kij
        )
        rmq_data = _bubble_residual(
            T, logP, q - dq, xl, m, sigma, epsilon, mass, kij
        )

        any(data -> data === nothing,
            (rp_data, rm_data, rq_data, rmq_data)) && return nothing

        rp = rp_data[1]
        rm = rm_data[1]
        rq = rq_data[1]
        rmq = rmq_data[1]

        j11 = (rp[1] - rm[1]) / (2.0 * du)
        j21 = (rp[2] - rm[2]) / (2.0 * du)
        j12 = (rq[1] - rmq[1]) / (2.0 * dq)
        j22 = (rq[2] - rmq[2]) / (2.0 * dq)

        determinant = j11 * j22 - j12 * j21
        isfinite(determinant) && abs(determinant) > 1.0e-14 || return nothing

        step_logP = (-residual[1] * j22 + j12 * residual[2]) / determinant
        step_q = (-j11 * residual[2] + residual[1] * j21) / determinant

        step_logP = clamp(step_logP, -2.0, 2.0)
        step_q = clamp(step_q, -4.0, 4.0)

        accepted = false
        scale = 1.0

        while scale >= 1.0 / 128.0
            trial = _bubble_residual(
                T,
                logP + scale * step_logP,
                q + scale * step_q,
                xl, m, sigma, epsilon, mass, kij
            )

            if trial !== nothing && norm(trial[1]) < residual_norm
                logP += scale * step_logP
                q += scale * step_q
                accepted = true
                break
            end

            scale *= 0.5
        end

        accepted || return nothing
    end

    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))

    xl, mv, sv, ev, massv, K = _validate_inputs(
        x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
        require_mass = true
    )

    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires a binary liquid composition"))
    xl[1] > 0.0 && xl[1] < 1.0 ||
        throw(ArgumentError("binary liquid composition must contain two positive fractions"))

    q0 = _logit(xl[1])
    pressure_seeds = (1.0e2, 1.0e3, 1.0e4, 1.0e5,
                      1.0e6, 1.0e7, 1.0e8)
    composition_seeds = (q0, 0.0, _logit(0.1), _logit(0.9))

    for pressure_seed in pressure_seeds
        for composition_seed in composition_seeds
            result = _bubble_attempt(
                T, pressure_seed, composition_seed,
                xl, mv, sv, ev, massv, K
            )
            result === nothing || return result
        end
    end

    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        iterations = 0,
        converged = false,
        message = "bubble-point iteration did not converge"
    )
end

end