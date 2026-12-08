module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

# Rows correspond to polynomial powers 0:6. Columns contain
# a_0i, a_1i, a_2i and b_0i, b_1i, b_2i, respectively.
const ACOEFF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEFF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _validate_inputs(
    T_K,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij;
    masses = nothing,
    pressure = nothing,
    density = nothing,
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(isfinite, mv) &&
        all(isfinite, sv) && all(isfinite, ev) ||
        throw(ArgumentError("all component inputs must be finite"))
    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("mole fractions must be nonnegative"))
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be positive"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    K = Float64.(collect(kij))
    ndims(K) == 2 && size(K) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij entries must be finite"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(K[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))

    MM = nothing
    if masses !== nothing
        MM = Float64.(collect(masses))
        length(MM) == n ||
            throw(ArgumentError("molar_mass_g_mol must have one entry per component"))
        all(isfinite, MM) && all(v -> v > 0.0, MM) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    if pressure !== nothing
        p = Float64(pressure)
        isfinite(p) && p > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end
    if density !== nothing
        rho = Float64(density)
        isfinite(rho) && rho > 0.0 ||
            throw(ArgumentError("molar density must be finite and positive"))
    end

    return T, xv, mv, sv, ev, K, MM
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _chain_coefficients(mbar)
    u1 = (mbar - 1.0) / mbar
    u2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for r in 1:7
        a[r] = ACOEFF[r, 1] + u1 * ACOEFF[r, 2] + u2 * ACOEFF[r, 3]
        b[r] = BCOEFF[r, 1] + u1 * BCOEFF[r, 2] + u2 * BCOEFF[r, 3]
    end
    return a, b
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho = rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3
    d = _diameters(T, sigma, epsilon)
    prefactor = (pi / 6.0) * rho

    xi0 = prefactor * sum(x .* m)
    xi1 = prefactor * sum(x .* m .* d)
    xi2 = prefactor * sum(x .* m .* d .^ 2)
    xi3 = prefactor * sum(x .* m .* d .^ 3)
    eta = xi3

    isfinite(eta) && eta > 0.0 && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical domain"))

    one_minus_eta = 1.0 - eta
    log_one_minus_eta = log1p(-eta)
    mbar = sum(x .* m)

    ahs = (
        3.0 * xi1 * xi2 / one_minus_eta +
        xi2^3 / (eta * one_minus_eta^2) +
        (xi2^3 / eta^2 - xi0) * log_one_minus_eta
    ) / xi0

    chain_sum = 0.0
    gdiag = Vector{Float64}(undef, length(x))
    rhodgdiag = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        q = d[i] / 2.0
        g = 1.0 / one_minus_eta +
            q * 3.0 * xi2 / one_minus_eta^2 +
            q^2 * 2.0 * xi2^2 / one_minus_eta^3
        rhodg = eta / one_minus_eta^2 +
            q * (
                3.0 * xi2 / one_minus_eta^2 +
                6.0 * xi2 * eta / one_minus_eta^3
            ) +
            q^2 * (
                4.0 * xi2^2 / one_minus_eta^3 +
                6.0 * xi2^2 * eta / one_minus_eta^4
            )
        gdiag[i] = g
        rhodgdiag[i] = rhodg
        chain_sum += x[i] * (m[i] - 1.0) * log(g)
    end
    ahc = mbar * ahs - chain_sum

    zhs = eta / one_minus_eta +
        3.0 * xi1 * xi2 / (xi0 * one_minus_eta^2) +
        xi2^3 * (3.0 - eta) / (xi0 * one_minus_eta^3)

    zhc = mbar * zhs
    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1.0) * rhodgdiag[i] / gdiag[i]
    end

    acoef, bcoef = _chain_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for r in 1:7
        j = r - 1
        epow = eta^j
        I1 += acoef[r] * epow
        I2 += bcoef[r] * epow
        detaI1 += r * acoef[r] * epow
        detaI2 += r * bcoef[r] * epow
    end

    cden = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    mix1 = 0.0
    mix2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = (sigma[i] + sigma[j]) / 2.0
        epsilonij_over_T =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsilonij_over_T
        mix2 += weight * epsilonij_over_T^2
    end

    adisp = -2.0 * pi * rho * I1 * mix1 -
        pi * rho * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    zdisp = -2.0 * pi * rho * detaI1 * mix1 -
        pi * rho * mbar * (C1 * detaI2 + C2 * eta * I2) * mix2
    Z = 1.0 + zhc + zdisp
    P = Z * R_GAS * T * rho_mol_m3

    return (
        ares = ares,
        ahc = ahc,
        adisp = adisp,
        Z = Z,
        zhc = zhc,
        zdisp = zdisp,
        P = P,
        eta = eta,
    )
end

@inline function _ares(T, rho, x, m, sigma, epsilon, kij)
    return _core(T, rho, x, m, sigma, epsilon, kij).ares
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(max(2.0e-5 * T, 1.0e-6), 0.2 * T)
    for _ in 1:12
        try
            fm2 = _ares(T - 2.0h, rho, x, m, sigma, epsilon, kij)
            fm1 = _ares(T - h, rho, x, m, sigma, epsilon, kij)
            fp1 = _ares(T + h, rho, x, m, sigma, epsilon, kij)
            fp2 = _ares(T + 2.0h, rho, x, m, sigma, epsilon, kij)
            value = (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
            isfinite(value) && return value
        catch
        end
        h *= 0.5
    end
    return NaN
end

function _extensive_ares(nvec, T, volume, m, sigma, epsilon, kij)
    ntotal = sum(nvec)
    ntotal > 0.0 || throw(DomainError(ntotal))
    any(v -> v < 0.0, nvec) && throw(DomainError(nvec))
    composition = nvec ./ ntotal
    rho = ntotal / volume
    return ntotal * _ares(T, rho, composition, m, sigma, epsilon, kij)
end

function _mu_residual_component(i, T, rho, x, m, sigma, epsilon, kij)
    nbase = copy(x)
    volume = 1.0 / rho
    h = 2.0e-6

    for _ in 1:12
        try
            if nbase[i] > 2.0h
                nm2 = copy(nbase)
                nm1 = copy(nbase)
                np1 = copy(nbase)
                np2 = copy(nbase)
                nm2[i] -= 2.0h
                nm1[i] -= h
                np1[i] += h
                np2[i] += 2.0h
                fm2 = _extensive_ares(nm2, T, volume, m, sigma, epsilon, kij)
                fm1 = _extensive_ares(nm1, T, volume, m, sigma, epsilon, kij)
                fp1 = _extensive_ares(np1, T, volume, m, sigma, epsilon, kij)
                fp2 = _extensive_ares(np2, T, volume, m, sigma, epsilon, kij)
                value = (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
                isfinite(value) && return value
            else
                values = Vector{Float64}(undef, 5)
                for q in 0:4
                    nq = copy(nbase)
                    nq[i] += q * h
                    values[q + 1] =
                        _extensive_ares(nq, T, volume, m, sigma, epsilon, kij)
                end
                value = (
                    -25.0 * values[1] +
                    48.0 * values[2] -
                    36.0 * values[3] +
                    16.0 * values[4] -
                    3.0 * values[5]
                ) / (12.0h)
                isfinite(value) && return value
            end
        catch
        end
        h *= 0.5
    end
    return NaN
end

function _lnfugacity(T, rho, x, m, sigma, epsilon, kij, Z)
    Z > 0.0 && isfinite(Z) ||
        return fill(NaN, length(x))
    mu = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        mu[i] = _mu_residual_component(
            i, T, rho, x, m, sigma, epsilon, kij
        )
    end
    return mu .- log(Z)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denominator = sum(x .* m .* d .^ 3)
    rho_number = 6.0 * eta / (pi * denominator)
    return rho_number * ANGSTROM3_PER_M3 / AVOGADRO
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    return _core(T, rho, x, m, sigma, epsilon, kij).P
end

function _bisect_eta(T, Ptarget, left, right, x, m, sigma, epsilon, kij)
    fl = _pressure_at_eta(T, left, x, m, sigma, epsilon, kij) - Ptarget
    fr = _pressure_at_eta(T, right, x, m, sigma, epsilon, kij) - Ptarget
    signbit(fl) == signbit(fr) && return NaN

    tolerance = max(1.0e-6, 1.0e-10 * Ptarget)
    for _ in 1:120
        middle = (left + right) / 2.0
        fm = _pressure_at_eta(T, middle, x, m, sigma, epsilon, kij) - Ptarget
        if abs(fm) <= tolerance ||
           abs(right - left) <= 1.0e-12 * max(middle, 1.0e-12)
            return middle
        end
        if signbit(fl) == signbit(fm)
            left = middle
            fl = fm
        else
            right = middle
            fr = fm
        end
    end
    return (left + right) / 2.0
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    eta_ideal = (pi / 6.0) *
        (Ptarget / (R_GAS * T)) *
        (AVOGADRO / ANGSTROM3_PER_M3) *
        sum(x .* m .* d .^ 3)
    lower = max(1.0e-30, min(1.0e-8, eta_ideal * 1.0e-4))

    etas = Float64[]
    append!(etas, exp.(range(log(lower), log(1.0e-2), length = 180)))
    append!(etas, range(0.01005, ETA_MAX, length = 1000))
    for factor in (0.01, 0.1, 0.5, 1.0, 2.0, 10.0, 100.0)
        candidate = factor * eta_ideal
        if 0.0 < candidate < ETA_MAX
            push!(etas, candidate)
        end
    end
    sort!(etas)
    unique!(etas)

    roots = Float64[]
    previous_eta = NaN
    previous_f = NaN
    tolerance = max(1.0e-6, 1.0e-10 * Ptarget)

    for eta in etas
        f = try
            _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - Ptarget
        catch
            NaN
        end
        if !isfinite(f)
            previous_eta = NaN
            previous_f = NaN
            continue
        end

        if abs(f) <= tolerance
            push!(roots, eta)
        elseif isfinite(previous_f) && signbit(f) != signbit(previous_f)
            root = try
                _bisect_eta(
                    T, Ptarget, previous_eta, eta,
                    x, m, sigma, epsilon, kij
                )
            catch
                NaN
            end
            isfinite(root) && push!(roots, root)
        end
        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    distinct = Float64[]
    for eta in roots
        if isempty(distinct) ||
           abs(eta - distinct[end]) >
           1.0e-7 * max(eta, distinct[end], 1.0e-12)
            push!(distinct, eta)
        end
    end
    return distinct
end

function _select_eta(
    roots, phase, T, x, m, sigma, epsilon, kij
)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best_eta = first(roots)
    best_g = Inf
    for eta in roots
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        core = _core(T, rho, x, m, sigma, epsilon, kij)
        if core.Z > 0.0
            gres = core.ares + core.Z - 1.0 - log(core.Z)
            if isfinite(gres) && gres < best_g
                best_eta = eta
                best_g = gres
            end
        end
    end
    return best_eta
end

function _state_failure(n)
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

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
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
    T, xv, mv, sv, ev, K, _ = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        density = rho_mol_m3,
    )
    rho = Float64(rho_mol_m3)
    core = try
        _core(T, rho, xv, mv, sv, ev, K)
    catch
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false,
        )
    end

    converged = isfinite(core.P) && isfinite(core.Z) &&
        isfinite(core.ares)
    return (
        P_Pa = core.P,
        Z = core.Z,
        Ares_J_mol = R_GAS * T * core.ares,
        converged = converged,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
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
    T, xv, mv, sv, ev, K, MM = _validate_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        masses = molar_mass_g_mol,
        pressure = P_Pa,
    )
    Ptarget = Float64(P_Pa)
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, Ptarget, xv, mv, sv, ev, K)
    isempty(roots) && return _state_failure(length(xv))
    eta = _select_eta(
        roots, phase_name, T, xv, mv, sv, ev, K
    )
    isfinite(eta) || return _state_failure(length(xv))

    rho = _rho_from_eta(T, eta, xv, mv, sv, ev)
    core = try
        _core(T, rho, xv, mv, sv, ev, K)
    catch
        return _state_failure(length(xv))
    end
    core.Z > 0.0 || return _state_failure(length(xv))

    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    lnphi = _lnfugacity(T, rho, xv, mv, sv, ev, K, core.Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    Ares = R_GAS * T * core.ares
    Hres = R_GAS * T * (-T * dadt + core.Z - 1.0)

    # This is the residual entropy relative to an ideal gas at the same
    # temperature and molar density, matching the supplied reference rows.
    Sres = R_GAS * (-T * dadt - core.ares)

    converged = isfinite(rho) && isfinite(core.Z) &&
        isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
        all(isfinite, lnphi)

    return (
        rho_mol_m3 = rho,
        Z = core.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        phi = phi,
        lnphi = lnphi,
        rho_mass_kg_m3 =
            rho * sum(xv .* MM) / 1000.0,
        converged = converged,
    )
end

function _phase_fugacity(
    T, P, x, m, sigma, epsilon, kij, phase
)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    eta = _select_eta(roots, phase, T, x, m, sigma, epsilon, kij)
    isfinite(eta) || return nothing
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    core = try
        _core(T, rho, x, m, sigma, epsilon, kij)
    catch
        return nothing
    end
    core.Z > 0.0 || return nothing
    lnphi = _lnfugacity(T, rho, x, m, sigma, epsilon, kij, core.Z)
    all(isfinite, lnphi) || return nothing
    return (rho = rho, Z = core.Z, lnphi = lnphi)
end

function _bubble_failure()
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

Calculate an isothermal binary bubble point by enforcing equality of each
component fugacity in the liquid and vapor phases.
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
    T, x, mv, sv, ev, K, _ = _validate_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        masses = molar_mass_g_mol,
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    d = _diameters(T, sv, ev)
    rho_scale = _rho_from_eta(T, 0.1, x, mv, sv, ev)
    pressure_scale = max(R_GAS * T * rho_scale, 1.0)

    exponents = collect(range(-12.0, 1.0, length = 53))
    sort!(exponents, by = q -> abs(q + 2.0))

    seeds = Vector{Vector{Float64}}()
    push!(seeds, copy(x))
    if all(v -> v > 0.0, x)
        push!(seeds, [0.9, 0.1])
        push!(seeds, [0.1, 0.9])
        if ev[1] <= ev[2]
            push!(seeds, [0.97, 0.03])
        else
            push!(seeds, [0.03, 0.97])
        end
    end

    active = findall(v -> v > 0.0, x)

    for q in exponents
        Pstart = max(pressure_scale * 10.0^q, 1.0e-8)
        for seed in seeds
            y = copy(seed)
            y ./= sum(y)
            P = Pstart

            for _ in 1:100
                liquid = _phase_fugacity(
                    T, P, x, mv, sv, ev, K, "liquid"
                )
                vapor = _phase_fugacity(
                    T, P, y, mv, sv, ev, K, "vapor"
                )
                (liquid === nothing || vapor === nothing) && break

                liquid.rho > vapor.rho * (1.0 + 1.0e-5) || break

                lnK = liquid.lnphi .- vapor.lnphi
                weights = x .* exp.(clamp.(lnK, -700.0, 700.0))
                S = sum(weights)
                isfinite(S) && S > 0.0 || break
                ynew = weights ./ S

                if abs(log(S)) < 2.0e-9 &&
                   maximum(abs.(ynew .- y)) < 2.0e-9
                    vapor_final = _phase_fugacity(
                        T, P, ynew, mv, sv, ev, K, "vapor"
                    )
                    vapor_final === nothing && break
                    liquid.rho >
                        vapor_final.rho * (1.0 + 1.0e-5) || break

                    fugacity_error = 0.0
                    for i in active
                        residual = log(x[i]) + liquid.lnphi[i] -
                            log(ynew[i]) - vapor_final.lnphi[i]
                        fugacity_error = max(fugacity_error, abs(residual))
                    end
                    if fugacity_error < 1.0e-7
                        return (
                            P_Pa = P,
                            y_vapor = ynew,
                            rho_liquid_mol_m3 = liquid.rho,
                            rho_vapor_mol_m3 = vapor_final.rho,
                            converged = true,
                        )
                    end
                end

                log_step = 0.65 * clamp(log(S), -1.5, 1.5)
                P *= exp(log_step)
                isfinite(P) && P > 0.0 || break
                y .= 0.5 .* y .+ 0.5 .* ynew
                y ./= sum(y)
            end
        end
    end

    return _bubble_failure()
end

end