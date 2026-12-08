module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM_M = 1.0e-10
const ANGSTROM3_TO_M3 = 1.0e-30

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]

const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _check_inputs(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    n = length(x)
    n > 0 || throw(ArgumentError("composition must not be empty"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(epsilon)
    kk = Float64.(kij)

    all(isfinite, xx) || throw(ArgumentError("composition contains nonfinite values"))
    all(isfinite, mm) && all(mm .> 0.0) ||
        throw(ArgumentError("m must be positive and finite"))
    all(isfinite, ss) && all(ss .> 0.0) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ee) && all(ee .> 0.0) ||
        throw(ArgumentError("epsilon_K must be positive and finite"))
    all(isfinite, kk) || throw(ArgumentError("kij contains nonfinite values"))
    all(xx .>= 0.0) || throw(ArgumentError("composition cannot be negative"))

    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive finite sum"))
    xx ./= sx

    for i in 1:n
        abs(kk[i, i]) < 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) < 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xx, mm, ss, ee, kk
end

function _diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    return A0 .+ f1 .* A1 .+ f2 .* A2,
           B0 .+ f1 .* B1 .+ f2 .* B2
end

function _poly(c, eta)
    value = 0.0
    for i in length(c):-1:1
        value = value * eta + c[i]
    end
    value
end

function _dpoly(c, eta)
    value = 0.0
    for i in length(c):-1:2
        value = value * eta + (i - 1) * c[i]
    end
    value
end

function _c1(mbar, eta)
    one_minus = 1.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / one_minus^4
    numerator = 20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4
    denominator = (one_minus * (2.0 - eta))^2
    g = numerator / denominator
    1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)
end

function _dc1(mbar, eta)
    one_minus = 1.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / one_minus^4
    df = (8.0 - 4.0 * eta) / one_minus^4 +
         4.0 * (8.0 * eta - 2.0 * eta^2) / one_minus^5

    numerator = 20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4
    dnumerator = 20.0 - 54.0 * eta + 36.0 * eta^2 - 8.0 * eta^3
    denominator0 = (1.0 - eta) * (2.0 - eta)
    ddenominator0 = -3.0 + 2.0 * eta
    g = numerator / denominator0^2
    dg = dnumerator / denominator0^2 -
         2.0 * numerator * ddenominator0 / denominator0^3

    c = _c1(mbar, eta)
    -c^2 * (mbar * df + (1.0 - mbar) * dg)
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be nonnegative and finite"))

    d = _diameters(T, sigma, epsilon)
    rhoA = rho * NA * ANGSTROM3_TO_M3

    xi = zeros(4)
    for n in 0:3
        total = 0.0
        for i in eachindex(x)
            total += x[i] * m[i] * d[i]^n
        end
        xi[n + 1] = (pi / 6.0) * rhoA * total
    end

    if rho == 0.0
        return (alpha = 0.0, zhc = 0.0, zdisp = 0.0, z = 1.0,
                eta = 0.0, d = d)
    end

    xi0, xi1, xi2, eta = xi
    eta < 0.7405 ||
        throw(ArgumentError("packing fraction exceeds hard-sphere limit"))

    one_minus = 1.0 - eta

    zhs = eta / one_minus +
          3.0 * xi1 * xi2 / (xi0 * one_minus^2) +
          (3.0 * xi2^3 - eta * xi2^3) / (xi0 * one_minus^3)

    gdiag = zeros(length(x))
    chain_term = 0.0

    for i in eachindex(x)
        q = d[i] / 2.0
        g = 1.0 / one_minus +
            3.0 * q * xi2 / one_minus^2 +
            2.0 * q^2 * xi2^2 / one_minus^3

        rhodg = eta / one_minus^2 +
                3.0 * q * (xi2 / one_minus^2 +
                           2.0 * xi2 * eta / one_minus^3) +
                2.0 * q^2 * (2.0 * xi2^2 / one_minus^3 +
                             3.0 * xi2^2 * eta / one_minus^4)

        gdiag[i] = g
        chain_term += x[i] * (m[i] - 1.0) * rhodg / g
    end

    mbar = sum(x .* m)
    zhc = mbar * zhs - chain_term

    ahs = (3.0 * xi1 * xi2 / one_minus +
           xi2^3 / (eta * one_minus^2) +
           (xi2^3 / eta^2 - xi0) * log(one_minus)) / xi0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    acoef, bcoef = _coefficients(mbar)
    i1 = _poly(acoef, eta)
    i2 = _poly(bcoef, eta)
    di1 = _dpoly(acoef, eta)
    di2 = _dpoly(bcoef, eta)

    m2es3 = 0.0
    m2e2s3 = 0.0

    for i in eachindex(x), j in eachindex(x)
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        eij > 0.0 ||
            throw(ArgumentError("kij produces a nonpositive unlike energy"))

        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        m2es3 += weight * eij / T
        m2e2s3 += weight * (eij / T)^2
    end

    c1 = _c1(mbar, eta)
    dc1 = _dc1(mbar, eta)

    # The perturbation equations use molecular number density in Å⁻³.
    # rhoA is therefore required here, rather than the external molar density.
    adisp = -2.0 * pi * rhoA * i1 * m2es3 -
             pi * rhoA * mbar * c1 * i2 * m2e2s3

    zdisp = -2.0 * pi * rhoA * m2es3 * (i1 + eta * di1) -
            pi * rhoA * mbar * m2e2s3 *
            (c1 * i2 + eta * (dc1 * i2 + c1 * di2))

    alpha = ahc + adisp

    return (alpha = alpha, zhc = zhc, zdisp = zdisp,
            z = 1.0 + zhc + zdisp, eta = eta, d = d)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    segment_volume = sum(x .* m .* d.^3)
    eta * 6.0 / (pi * segment_volume * NA * ANGSTROM3_TO_M3)
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    R * T * rho * c.z, rho
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    etas = Float64[]
    for q in range(-12.0, -2.0, length = 360)
        push!(etas, 10.0^q)
    end
    for eta in range(0.010001, 0.74049, length = 900)
        push!(etas, eta)
    end

    roots = Float64[]
    previous_eta = etas[1]
    previous_p, _ = _pressure_at_eta(T, previous_eta, x, m, sigma, epsilon, kij)
    previous_f = previous_p - P

    for eta in etas[2:end]
        current_p, _ = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
        current_f = current_p - P

        if isfinite(current_f) && abs(current_f) <= max(1.0e-9 * P, 1.0e-5)
            push!(roots, eta)
        elseif isfinite(previous_f) && isfinite(current_f) &&
               previous_f * current_f < 0.0

            lo = previous_eta
            hi = eta
            flo = previous_f

            for _ in 1:90
                mid = 0.5 * (lo + hi)
                pmid, _ = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij)
                fmid = pmid - P

                if abs(fmid) <= max(1.0e-11 * P, 1.0e-7)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fmid <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fmid
                end
            end

            push!(roots, 0.5 * (lo + hi))
        end

        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots)
    unique_roots = Float64[]

    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-6 * max(1.0, root)
            push!(unique_roots, root)
        end
    end

    unique_roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, c)
    n = length(x)
    partial = zeros(n)
    h = 1.0e-6

    for k in 1:n
        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            partial[k] = (_core(T, rho, xp, m, sigma, epsilon, kij).alpha -
                          _core(T, rho, xm, m, sigma, epsilon, kij).alpha) /
                         (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h
            partial[k] = (_core(T, rho, xp, m, sigma, epsilon, kij).alpha -
                          c.alpha) / h
        end
    end

    c.z > 0.0 || return fill(NaN, n)

    base = c.alpha + c.z - 1.0
    mu = base .+ partial .- sum(x .* partial)
    mu .- log(c.z)
end

function _state_at_density(T, rho, x, m, sigma, epsilon, molar_mass, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)

    hT = max(1.0e-3, 1.0e-5 * T)
    cp = _core(T + hT, rho, x, m, sigma, epsilon, kij)
    cm = _core(T - hT, rho, x, m, sigma, epsilon, kij)
    dadt = (cp.alpha - cm.alpha) / (2.0 * hT)

    hres = R * T * (-T * dadt + c.z - 1.0)
    sres = -R * (c.alpha + T * dadt)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, c)
    mass_density = rho * sum(x .* molar_mass) / 1000.0

    return (rho_mol_m3 = rho,
            molar_density_mol_m3 = rho,
            rho_mass_kg_m3 = mass_density,
            mass_density_kg_m3 = mass_density,
            Z = c.z,
            Ares_J_mol = R * T * c.alpha,
            Hres_J_mol = hres,
            Sres_J_mol_K = sres,
            lnphi = lnphi,
            phi = exp.(lnphi),
            converged = all(isfinite, lnphi) && isfinite(c.z))
end

function _failed_state(n)
    nanv = fill(NaN, n)
    return (rho_mol_m3 = NaN,
            molar_density_mol_m3 = NaN,
            rho_mass_kg_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = nanv,
            phi = nanv,
            converged = false)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    xx, mm, ss, ee, kk = _check_inputs(T, x, m, sigma_A, epsilon_K, kij)

    M = Float64.(molar_mass_g_mol)
    length(M) == length(xx) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(M .> 0.0) ||
        throw(ArgumentError("molar mass must be positive and finite"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xx, mm, ss, ee, kk)
    isempty(roots) && return _failed_state(length(xx))

    selected = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        best = first(roots)
        best_g = Inf

        for eta in roots
            rho = _rho_from_eta(T, eta, xx, mm, ss, ee)
            c = _core(T, rho, xx, mm, ss, ee, kk)
            if c.z > 0.0
                gres = c.alpha + c.z - 1.0 - log(c.z)
                if gres < best_g
                    best_g = gres
                    best = eta
                end
            end
        end

        best
    end

    rho = _rho_from_eta(T, selected, xx, mm, ss, ee)
    _state_at_density(T, rho, xx, mm, ss, ee, M, kk)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be nonnegative and finite"))

    xx, mm, ss, ee, kk = _check_inputs(T, x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, xx, mm, ss, ee, kk)

    return (P_Pa = R * T * rho * c.z,
            Z = c.z,
            Ares_J_mol = R * T * c.alpha,
            converged = isfinite(c.z))
end

function _bubble_trial(T, P, x, m, sigma, epsilon, M, kij)
    liquid = evaluate_state(T, P, x, m, sigma, epsilon, M, kij, "liquid")
    liquid.converged || return nothing

    y = copy(x)

    for _ in 1:120
        vapor = evaluate_state(T, P, y, m, sigma, epsilon, M, kij, "vapor")
        vapor.converged || return nothing

        kval = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0))
        yn = x .* kval
        sy = sum(yn)
        sy > 0.0 && isfinite(sy) || return nothing
        yn ./= sy

        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    vapor = evaluate_state(T, P, y, m, sigma, epsilon, M, kij, "vapor")
    vapor.converged || return nothing

    kval = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0))

    return (f = sum(x .* kval) - 1.0,
            y = y,
            rho_liquid = liquid.rho_mol_m3,
            rho_vapor = vapor.rho_mol_m3)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    xx, mm, ss, ee, kk = _check_inputs(T, x_liquid, m, sigma_A, epsilon_K, kij)

    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))
    all(xx .> 0.0) ||
        throw(ArgumentError("liquid composition must be interior"))

    M = Float64.(molar_mass_g_mol)
    length(M) == 2 ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(M .> 0.0) ||
        throw(ArgumentError("molar mass must be positive and finite"))

    previous = nothing
    bracket = nothing

    for q in range(0.0, 9.0, length = 120)
        P = 10.0^q
        trial = _bubble_trial(T, P, xx, mm, ss, ee, M, kk)
        trial === nothing && continue

        if abs(trial.f) < 1.0e-8
            return (P_Pa = P,
                    y_vapor = trial.y ./ sum(trial.y),
                    rho_liquid_mol_m3 = trial.rho_liquid,
                    rho_vapor_mol_m3 = trial.rho_vapor,
                    converged = true)
        end

        if previous !== nothing && previous.f * trial.f < 0.0
            bracket = (previous.P, P, previous.f, trial.f)
            break
        end

        previous = (P = P, f = trial.f)
    end

    bracket === nothing &&
        return (P_Pa = NaN,
                y_vapor = fill(NaN, 2),
                rho_liquid_mol_m3 = NaN,
                rho_vapor_mol_m3 = NaN,
                converged = false)

    plo, phi, flo, fhi = bracket
    final_trial = nothing

    for _ in 1:80
        pmid = sqrt(plo * phi)
        trial = _bubble_trial(T, pmid, xx, mm, ss, ee, M, kk)
        trial === nothing && break

        final_trial = trial

        if abs(trial.f) < 1.0e-8
            plo = pmid
            phi = pmid
            break
        elseif flo * trial.f <= 0.0
            phi = pmid
            fhi = trial.f
        else
            plo = pmid
            flo = trial.f
        end
    end

    final_trial === nothing &&
        return (P_Pa = NaN,
                y_vapor = fill(NaN, 2),
                rho_liquid_mol_m3 = NaN,
                rho_vapor_mol_m3 = NaN,
                converged = false)

    Pout = sqrt(plo * phi)
    result = _bubble_trial(T, Pout, xx, mm, ss, ee, M, kk)
    result === nothing && (result = final_trial)

    return (P_Pa = Pout,
            y_vapor = result.y ./ sum(result.y),
            rho_liquid_mol_m3 = result.rho_liquid,
            rho_vapor_mol_m3 = result.rho_vapor,
            converged = true)
end

end