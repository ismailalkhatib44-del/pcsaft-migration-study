module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74045

# Rows correspond to polynomial powers 0:6. Columns are the
# zeroth-, first-, and second-chain-length coefficients.
const A_COEFF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const B_COEFF = [
     0.7240946941   -0.5755498075     0.0976883116;
     2.2382791861    0.6995095521    -0.2557574982;
    -4.0025849485    3.8925673390    -9.1558561530;
   -21.003576815   -17.215471648     20.642075974;
    26.855641363   192.67226447     -38.804430052;
   206.55133841   -161.82646165      93.626774077;
  -355.60235612   -165.20769346     -29.666905585
]

function _as_float_vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(v))
    all(isfinite, result) || throw(ArgumentError("$name contains a nonfinite value"))
    return result
end

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xf = _as_float_vector(x, "x")
    mf = _as_float_vector(m, "m")
    sf = _as_float_vector(sigma_A, "sigma_A")
    ef = _as_float_vector(epsilon_K, "epsilon_K")
    n = length(xf)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mf) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sf) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ef) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(z -> z >= 0.0, xf) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xf)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have positive sum"))
    abs(sx - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must sum to one"))
    xf ./= sx

    all(z -> z > 0.0, mf) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, sf) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z > 0.0, ef) ||
        throw(ArgumentError("energy parameters must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij has the wrong dimensions"))
    kf = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        kf[i, j] = Float64(kij[i, j])
    end
    all(isfinite, kf) || throw(ArgumentError("kij contains a nonfinite value"))

    for i in 1:n
        abs(kf[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        kf[i, i] = 0.0
        for j in (i + 1):n
            abs(kf[i, j] - kf[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            kf[i, j] < 1.0 ||
                throw(ArgumentError("kij must give a positive unlike energy"))
            value = 0.5 * (kf[i, j] + kf[j, i])
            kf[i, j] = value
            kf[j, i] = value
        end
    end

    return T, xf, mf, sf, ef, kf
end

function _validate_molar_mass(molar_mass_g_mol, n)
    mm = _as_float_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mm) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

_segment_diameters(T, sigma, epsilon_K) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))

function _density_scale(T, x, m, sigma, epsilon_K)
    d = _segment_diameters(T, sigma, epsilon_K)
    # eta = density_scale * rho_mol_m3
    return (pi / 6.0) * N_AV * 1.0e-30 * sum(x .* m .* d.^3)
end

function _chain_coefficients(mbar, table)
    c = Vector{Float64}(undef, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    for i in 1:7
        c[i] = table[i, 1] + f1 * table[i, 2] + f2 * table[i, 3]
    end
    return c
end

function _poly_eta(coeff, eta)
    value = coeff[end]
    for i in (length(coeff) - 1):-1:1
        value = muladd(value, eta, coeff[i])
    end
    return value
end

function _ares_reduced(T, rho, x, m, sigma, epsilon_K, kij)
    rho >= 0.0 || throw(DomainError(rho, "density must be nonnegative"))
    rho == 0.0 && return 0.0

    ncomp = length(x)
    rho_number = rho * N_AV * 1.0e-30 # molecules per cubic angstrom
    d = _segment_diameters(T, sigma, epsilon_K)

    xi0 = (pi / 6.0) * rho_number * sum(x .* m)
    xi1 = (pi / 6.0) * rho_number * sum(x .* m .* d)
    xi2 = (pi / 6.0) * rho_number * sum(x .* m .* d.^2)
    xi3 = (pi / 6.0) * rho_number * sum(x .* m .* d.^3)
    eta = xi3

    (isfinite(eta) && eta > 0.0 && eta < 0.999) ||
        throw(DomainError(eta, "packing fraction is outside the EOS domain"))

    one_minus = 1.0 - eta
    log_one_minus = log1p(-eta)

    ahs = (
        3.0 * xi1 * xi2 / one_minus +
        xi2^3 / (eta * one_minus^2) +
        (xi2^3 / eta^2 - xi0) * log_one_minus
    ) / xi0

    mbar = sum(x .* m)
    chain_sum = 0.0
    for i in 1:ncomp
        ratio = 0.5 * d[i]
        gii = 1.0 / one_minus +
              ratio * 3.0 * xi2 / one_minus^2 +
              ratio^2 * 2.0 * xi2^2 / one_minus^3
        (isfinite(gii) && gii > 0.0) ||
            throw(DomainError(gii, "invalid hard-sphere contact value"))
        chain_sum += x[i] * (m[i] - 1.0) * log(gii)
    end
    ahc = mbar * ahs - chain_sum

    avec = _chain_coefficients(mbar, A_COEFF)
    bvec = _chain_coefficients(mbar, B_COEFF)
    I1 = _poly_eta(avec, eta)
    I2 = _poly_eta(bvec, eta)

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / one_minus^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((one_minus * (2.0 - eta))^2)
    (isfinite(cden) && abs(cden) > eps(Float64)) ||
        throw(DomainError(cden, "invalid dispersion compressibility factor"))
    C1 = inv(cden)

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigma_ij = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij = sqrt(epsilon_K[i] * epsilon_K[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_epsilon = epsilon_ij / T
        mix1 += weight * reduced_epsilon
        mix2 += weight * reduced_epsilon^2
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * mbar * C1 * I2 * mix2

    result = ahc + adisp
    isfinite(result) || throw(DomainError(result, "nonfinite residual Helmholtz energy"))
    return result
end

function _pressure_core(T, rho, x, m, sigma, epsilon_K, kij)
    rho > 0.0 || throw(DomainError(rho, "density must be positive"))
    h = 1.0e-5
    rp = rho * exp(h)
    rm = rho * exp(-h)
    ap = _ares_reduced(T, rp, x, m, sigma, epsilon_K, kij)
    am = _ares_reduced(T, rm, x, m, sigma, epsilon_K, kij)
    d_a_d_logrho = (ap - am) / (2.0 * h)
    Z = 1.0 + d_a_d_logrho
    P = rho * R * T * Z
    a = _ares_reduced(T, rho, x, m, sigma, epsilon_K, kij)
    return P, Z, a
end

function _pressure_failure()
    return (
        P_Pa = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        converged = false
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xf, mf, sf, ef, kf =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    eta = _density_scale(T, xf, mf, sf, ef) * rho
    eta < ETA_MAX || return _pressure_failure()

    try
        P, Z, a = _pressure_core(T, rho, xf, mf, sf, ef, kf)
        ok = isfinite(P) && isfinite(Z) && isfinite(a) && P > 0.0 && Z > 0.0
        ok || return _pressure_failure()
        return (
            P_Pa = P,
            Z = Z,
            Ares_J_mol = R * T * a,
            converged = true
        )
    catch error
        error isa DomainError || rethrow()
        return _pressure_failure()
    end
end

function _bisect_density(T, Ptarget, x, m, sigma, epsilon_K, kij,
                         eta_factor, eta_lo, eta_hi, f_lo, f_hi)
    lo = eta_lo
    hi = eta_hi
    flo = f_lo
    fhi = f_hi

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        rho_mid = mid / eta_factor
        Pmid, _, _ = _pressure_core(T, rho_mid, x, m, sigma, epsilon_K, kij)
        fm = Pmid - Ptarget

        if !isfinite(fm)
            hi = mid
            continue
        end
        if abs(fm) <= max(1.0e-5, 1.0e-10 * Ptarget) ||
           abs(hi - lo) <= 1.0e-12 * max(mid, 1.0e-12)
            return rho_mid
        end

        if signbit(flo) != signbit(fm)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return 0.5 * (lo + hi) / eta_factor
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon_K, kij)
    eta_factor = _density_scale(T, x, m, sigma, epsilon_K)
    eta_factor > 0.0 || return Float64[]

    etas = collect(exp.(range(log(1.0e-12), stop=log(1.0e-2), length=120)))
    append!(etas, range(0.0101, stop=ETA_MAX, length=420))
    sort!(etas)
    unique!(etas)

    roots = Float64[]
    previous_eta = etas[1]
    previous_f = NaN

    try
        rho = previous_eta / eta_factor
        previous_f = _pressure_core(T, rho, x, m, sigma, epsilon_K, kij)[1] - Ptarget
    catch
        previous_f = NaN
    end

    for index in 2:length(etas)
        eta = etas[index]
        f = NaN
        try
            rho = eta / eta_factor
            f = _pressure_core(T, rho, x, m, sigma, epsilon_K, kij)[1] - Ptarget
        catch
            f = NaN
        end

        if isfinite(previous_f) && isfinite(f)
            tolerance = max(1.0e-5, 1.0e-10 * Ptarget)
            if abs(previous_f) <= tolerance
                push!(roots, previous_eta / eta_factor)
            elseif signbit(previous_f) != signbit(f)
                root = _bisect_density(
                    T, Ptarget, x, m, sigma, epsilon_K, kij,
                    eta_factor, previous_eta, eta, previous_f, f
                )
                push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) > 1.0e-7 * max(root, distinct[end], 1.0)
            push!(distinct, root)
        end
    end
    return distinct
end

function _mechanically_stable(T, rho, x, m, sigma, epsilon_K, kij)
    h = 1.0e-4
    try
        pp = _pressure_core(T, rho * exp(h), x, m, sigma, epsilon_K, kij)[1]
        pm = _pressure_core(T, rho * exp(-h), x, m, sigma, epsilon_K, kij)[1]
        return isfinite(pp) && isfinite(pm) && pp > pm
    catch
        return false
    end
end

function _chemical_potentials_reduced(T, rho, x, m, sigma, epsilon_K, kij)
    ncomp = length(x)
    base_a = _ares_reduced(T, rho, x, m, sigma, epsilon_K, kij)
    base_f = base_a # total amount is chosen as one mole
    delta = 2.0e-6
    mu = Vector{Float64}(undef, ncomp)

    for k in 1:ncomp
        if x[k] > 2.5 * delta
            np = copy(x)
            nm = copy(x)
            np[k] += delta
            nm[k] -= delta

            total_p = 1.0 + delta
            total_m = 1.0 - delta
            xp = np ./ total_p
            xm = nm ./ total_m
            rhop = rho * total_p
            rhom = rho * total_m

            fp = total_p * _ares_reduced(
                T, rhop, xp, m, sigma, epsilon_K, kij
            )
            fm = total_m * _ares_reduced(
                T, rhom, xm, m, sigma, epsilon_K, kij
            )
            mu[k] = (fp - fm) / (2.0 * delta)
        else
            n1 = copy(x)
            n2 = copy(x)
            n1[k] += delta
            n2[k] += 2.0 * delta

            total1 = 1.0 + delta
            total2 = 1.0 + 2.0 * delta
            f1 = total1 * _ares_reduced(
                T, rho * total1, n1 ./ total1, m, sigma, epsilon_K, kij
            )
            f2 = total2 * _ares_reduced(
                T, rho * total2, n2 ./ total2, m, sigma, epsilon_K, kij
            )
            mu[k] = (-3.0 * base_f + 4.0 * f1 - f2) / (2.0 * delta)
        end
    end
    return mu
end

function _state_at_density(T, rho, x, m, sigma, epsilon_K, kij)
    P, Z, a = _pressure_core(T, rho, x, m, sigma, epsilon_K, kij)
    isfinite(Z) && Z > 0.0 ||
        throw(DomainError(Z, "state has a nonpositive compressibility factor"))

    hT = 1.0e-5
    ap = _ares_reduced(T * exp(hT), rho, x, m, sigma, epsilon_K, kij)
    am = _ares_reduced(T * exp(-hT), rho, x, m, sigma, epsilon_K, kij)
    d_a_d_logT = (ap - am) / (2.0 * hT)

    Ares = R * T * a
    Hres = R * T * (-d_a_d_logT + Z - 1.0)
    Sres = R * (-d_a_d_logT - a + log(Z))

    mu_res = _chemical_potentials_reduced(
        T, rho, x, m, sigma, epsilon_K, kij
    )
    lnphi = mu_res .- log(Z)

    all(isfinite, lnphi) ||
        throw(DomainError(lnphi, "nonfinite fugacity coefficient"))

    return (
        rho_mol_m3 = rho,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        converged = true
    )
end

function _state_failure(n)
    return (
        rho_mol_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xf, mf, sf, ef, kf =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    _validate_molar_mass(molar_mass_g_mol, length(xf))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P, xf, mf, sf, ef, kf)
    isempty(roots) && return _state_failure(length(xf))

    stable_roots = [
        rho for rho in roots
        if _mechanically_stable(T, rho, xf, mf, sf, ef, kf)
    ]
    candidates = isempty(stable_roots) ? roots : stable_roots

    rho = if phase_name == "vapor"
        first(candidates)
    elseif phase_name == "liquid"
        last(candidates)
    else
        gibbs = Float64[]
        for value in candidates
            try
                _, Z, a = _pressure_core(T, value, xf, mf, sf, ef, kf)
                push!(gibbs, a + Z - 1.0 - log(Z))
            catch
                push!(gibbs, Inf)
            end
        end
        candidates[argmin(gibbs)]
    end

    try
        return _state_at_density(T, rho, xf, mf, sf, ef, kf)
    catch error
        (error isa DomainError || error isa OverflowError) || rethrow()
        return _state_failure(length(xf))
    end
end

function _initial_vapor_composition(T, x, m, epsilon_K)
    scores = .-(m .* epsilon_K) ./ T
    scores .-= maximum(scores)
    weights = x .* exp.(clamp.(scores, -30.0, 30.0))
    total = sum(weights)
    if !(isfinite(total) && total > 0.0)
        return copy(x)
    end
    return weights ./ total
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon_K, molar_mass, kij)
    liquid = evaluate_state(
        T, P, x, m, sigma, epsilon_K, molar_mass, kij, "liquid"
    )
    liquid.converged || return nothing

    y = _initial_vapor_composition(T, x, m, epsilon_K)
    vapor = nothing

    for _ in 1:80
        vapor = evaluate_state(
            T, P, y, m, sigma, epsilon_K, molar_mass, kij, "vapor"
        )
        vapor.converged || return nothing

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0)
        K = exp.(logK)
        S = sum(x .* K)
        isfinite(S) && S > 0.0 || return nothing
        ynew = x .* K ./ S

        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            vapor = evaluate_state(
                T, P, y, m, sigma, epsilon_K, molar_mass, kij, "vapor"
            )
            vapor.converged || return nothing
            logK = clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0)
            K = exp.(logK)
            S = sum(x .* K)
            isfinite(S) && S > 0.0 || return nothing
            y = x .* K ./ S
            return (
                residual = log(S),
                y = y ./ sum(y),
                rho_liquid = liquid.rho_mol_m3,
                rho_vapor = vapor.rho_mol_m3
            )
        end

        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end
    return nothing
end

function _bubble_failure()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function _bubble_success(P, result)
    return (
        P_Pa = P,
        y_vapor = result.y ./ sum(result.y),
        rho_liquid_mol_m3 = result.rho_liquid,
        rho_vapor_mol_m3 = result.rho_vapor,
        converged = true
    )
end

function _bisect_bubble(T, x, m, sigma, epsilon_K, molar_mass, kij,
                        Plo, Phi, flo, fhi)
    loglo = log(Plo)
    loghi = log(Phi)
    best = nothing
    bestP = NaN

    for _ in 1:70
        logmid = 0.5 * (loglo + loghi)
        Pmid = exp(logmid)
        result = _bubble_at_pressure(
            T, Pmid, x, m, sigma, epsilon_K, molar_mass, kij
        )
        result === nothing && return nothing

        # Reject a numerically identical single-phase root.
        result.rho_liquid > result.rho_vapor * (1.0 + 1.0e-5) ||
            return nothing

        fm = result.residual
        best = result
        bestP = Pmid
        if abs(fm) < 2.0e-8 || abs(loghi - loglo) < 2.0e-9
            return _bubble_success(Pmid, result)
        end

        if signbit(flo) != signbit(fm)
            loghi = logmid
            fhi = fm
        else
            loglo = logmid
            flo = fm
        end
    end

    best === nothing && return nothing
    abs(best.residual) < 1.0e-6 || return nothing
    return _bubble_success(bestP, best)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mf, sf, ef, kf =
        _validate_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(z -> z > 0.0, x) ||
        throw(ArgumentError("binary bubble composition must contain both components"))
    mm = _validate_molar_mass(molar_mass_g_mol, 2)

    pressures = exp.(range(log(1.0), stop=log(1.0e10), length=100))
    previousP = NaN
    previousF = NaN

    for P in pressures
        result = _bubble_at_pressure(T, P, x, mf, sf, ef, mm, kf)
        valid = result !== nothing &&
                isfinite(result.residual) &&
                result.rho_liquid > result.rho_vapor * (1.0 + 1.0e-5)

        if !valid
            previousP = NaN
            previousF = NaN
            continue
        end

        f = result.residual
        if abs(f) < 2.0e-8
            return _bubble_success(P, result)
        end

        if isfinite(previousF) && signbit(previousF) != signbit(f)
            answer = _bisect_bubble(
                T, x, mf, sf, ef, mm, kf,
                previousP, P, previousF, f
            )
            answer === nothing || return answer
        end

        previousP = P
        previousF = f
    end

    return _bubble_failure()
end

end