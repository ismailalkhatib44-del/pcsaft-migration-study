module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_AV / 1.0e30
const ETA_MAX = 0.74048

const ACOEF = [
     0.9105631445   -0.3084016918   -0.0906148351
     0.6361281449    0.1860531159    0.4527842806
     2.6861347891   -2.5030047259    0.5962700728
   -26.547362491    21.419793629    -1.7241829131
    97.759208784   -65.255885330    -4.1302112531
  -159.59154087     83.318680481    13.776631870
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEF = [
     0.7240946941   -0.5755498075    0.0976883116
     2.2382791861    0.6995095521   -0.2557574982
    -4.0025849485    3.8925673390   -9.1558561530
   -21.003576815   -17.215471648    20.642075974
    26.855641363   192.67226447    -38.804430052
   206.55133841   -161.82646165     93.626774077
  -355.60235612   -165.20769346    -29.666905585
]

function _inputs(x, m, sigma_A, epsilon_K, kij; molar_mass=nothing,
                 require_binary=false)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    n = length(xx)

    if require_binary
        n == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    else
        n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    end
    length(mm) == n || throw(DimensionMismatch("m must match x"))
    length(ss) == n || throw(DimensionMismatch("sigma_A must match x"))
    length(ee) == n || throw(DimensionMismatch("epsilon_K must match x"))
    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xx) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must be sum-normalized"))
    xx ./= sx
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> isfinite(v) && v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> isfinite(v) && v > 0.0, ee) ||
        throw(ArgumentError("all epsilon/k values must be positive"))

    kk = Matrix{Float64}(kij)
    size(kk) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs, kk .- transpose(kk)) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs, diag(kk)) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    masses = nothing
    if molar_mass !== nothing
        masses = Float64.(collect(molar_mass))
        length(masses) == n || throw(DimensionMismatch("molar masses must match x"))
        all(v -> isfinite(v) && v > 0.0, masses) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return xx, mm, ss, ee, kk, masses
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _chain_coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    aa = ACOEF[:, 1] .+ q1 .* ACOEF[:, 2] .+ q2 .* ACOEF[:, 3]
    bb = BCOEF[:, 1] .+ q1 .* BCOEF[:, 2] .+ q2 .* BCOEF[:, 3]
    return aa, bb
end

function _moments(rhoN, x, m, d)
    prefactor = pi * rhoN / 6.0
    return ntuple(k -> prefactor * sum(x .* m .* (d .^ (k - 1))), 4)
end

function _mixing_sums(T, x, m, sigma, epsilon, kij)
    n = length(x)
    M1 = 0.0
    M2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        M1 += weight * epsilonij_T
        M2 += weight * epsilonij_T^2
    end
    return M1, M2
end

function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    rhoN = rho_mol * NUMBER_DENSITY_FACTOR
    d = _diameters(T, sigma, epsilon)
    xi0, xi1, xi2, eta = _moments(rhoN, x, m, d)

    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX)
        return (ares=NaN, Z=NaN, eta=eta)
    end

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (eta * om^2) +
        (xi2^3 / eta^2 - xi0) * log(om)
    ) / xi0

    n = length(x)
    gdiag = zeros(Float64, n)
    rhodgdiag = zeros(Float64, n)
    for i in 1:n
        q = 0.5 * d[i]
        gdiag[i] = 1.0 / om + q * 3.0 * xi2 / om^2 +
                   q^2 * 2.0 * xi2^2 / om^3
        rhodgdiag[i] =
            eta / om^2 +
            q * (3.0 * xi2 / om^2 + 6.0 * xi2 * eta / om^3) +
            q^2 * (4.0 * xi2^2 / om^3 + 6.0 * xi2^2 * eta / om^4)
    end

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    aa, bb = _chain_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    D1 = 0.0
    D2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += aa[j + 1] * ep
        I2 += bb[j + 1] * ep
        D1 += aa[j + 1] * (j + 1) * ep
        D2 += bb[j + 1] * (j + 1) * ep
    end

    first_fraction = (8.0 * eta - 2.0 * eta^2) / om^4
    second_num = 20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4
    second_den = (om * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + mbar * first_fraction +
                (1.0 - mbar) * second_num / second_den)

    c2_inner =
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    C2 = -C1^2 * c2_inner

    M1, M2 = _mixing_sums(T, x, m, sigma, epsilon, kij)
    adisp = -2.0 * pi * rhoN * I1 * M1 -
            pi * rhoN * mbar * C1 * I2 * M2
    ares = ahc + adisp

    Zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          (3.0 - eta) * xi2^3 / (xi0 * om^3)

    Zhc = mbar * Zhs
    for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) * rhodgdiag[i] / gdiag[i]
    end

    Zdisp = -2.0 * pi * rhoN * D1 * M1 -
            pi * rhoN * mbar * (C1 * D2 + C2 * eta * I2) * M2
    return (ares=ares, Z=1.0 + Zhc + Zdisp, eta=eta)
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * q.Z, q
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    eta_per_rho = pi / 6.0 * NUMBER_DENSITY_FACTOR * sum(x .* m .* d.^3)

    f(eta) = begin
        rho = eta / eta_per_rho
        pressure, _ = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
        pressure - P
    end

    etas = vcat(
        10.0 .^ collect(range(-11.0, -2.0, length=72)),
        collect(range(0.001, 0.74045, length=440))
    )
    sort!(etas)
    roots_eta = Float64[]
    left = etas[1]
    fleft = f(left)

    for right in etas[2:end]
        fright = f(right)
        if isfinite(fleft) && isfinite(fright)
            if fleft == 0.0
                push!(roots_eta, left)
            elseif signbit(fleft) != signbit(fright)
                lo, hi = left, right
                flo = fleft
                for _ in 1:90
                    mid = 0.5 * (lo + hi)
                    fm = f(mid)
                    if !isfinite(fm)
                        hi = mid
                    elseif signbit(flo) == signbit(fm)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                    abs(hi - lo) <= 2.0e-13 * max(1.0, mid) && break
                end
                push!(roots_eta, 0.5 * (lo + hi))
            end
        end
        left = right
        fleft = fright
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for value in roots_eta
        if isempty(unique_eta) || abs(value - unique_eta[end]) >
                                  1.0e-7 * max(value, unique_eta[end], 1.0e-8)
            push!(unique_eta, value)
        end
    end
    return [value / eta_per_rho for value in unique_eta]
end

function _dadt(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-4 * T)
    f(t) = _ares_z(t, rho, x, m, sigma, epsilon, kij).ares
    return (f(T - 2h) - 8.0 * f(T - h) + 8.0 * f(T + h) -
            f(T + 2h)) / (12.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    partials = zeros(Float64, n)
    h = 2.0e-5
    for k in 1:n
        function f(offset)
            xp = copy(x)
            xp[k] += offset
            return _ares_z(T, rho, xp, m, sigma, epsilon, kij).ares
        end
        partials[k] = (f(-2h) - 8.0 * f(-h) + 8.0 * f(h) -
                       f(2h)) / (12.0 * h)
    end
    correction = dot(x, partials)
    mu_res = base.ares .+ (base.Z - 1.0) .+ partials .- correction
    return mu_res .- log(base.Z)
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best_rho = first(roots)
        best_g = Inf
        for rho in roots
            q = _ares_z(T, rho, x, m, sigma, epsilon, kij)
            if isfinite(q.ares) && q.Z > 0.0
                reduced_g = log(rho) + q.ares + q.Z - 1.0
                if reduced_g < best_g
                    best_g = reduced_g
                    best_rho = rho
                end
            end
        end
        return best_rho
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("density must be positive"))
    xx, mm, ss, ee, kk, _ = _inputs(x, m, sigma_A, epsilon_K, kij)
    pressure, q = _pressure_raw(T, rho, xx, mm, ss, ee, kk)
    good = isfinite(pressure) && isfinite(q.Z) && q.Z > 0.0 &&
           q.eta < ETA_MAX
    return (
        P_Pa = good ? pressure : NaN,
        Z = good ? q.Z : NaN,
        Ares_J_mol = good ? q.ares * R * T : NaN,
        converged = good
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))
    ph = string(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    xx, mm, ss, ee, kk, masses =
        _inputs(x, m, sigma_A, epsilon_K, kij;
                molar_mass=molar_mass_g_mol)
    rho = _select_density(T, P, xx, mm, ss, ee, kk, ph)
    if rho === nothing
        nanvec = fill(NaN, length(xx))
        return (
            rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            phi=nanvec, lnphi=nanvec, converged=false
        )
    end

    q = _ares_z(T, rho, xx, mm, ss, ee, kk)
    dadt = _dadt(T, rho, xx, mm, ss, ee, kk)
    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk)
    good = isfinite(q.Z) && q.Z > 0.0 && all(isfinite, lnphi)
    mean_mass_kg_mol = dot(xx, masses) / 1000.0

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * mean_mass_kg_mol,
        Z = q.Z,
        Ares_J_mol = q.ares * R * T,
        Hres_J_mol = R * T * (-T * dadt + q.Z - 1.0),
        Sres_J_mol_K = -R * (q.ares + T * dadt),
        phi = exp.(lnphi),
        lnphi = lnphi,
        converged = good
    )
end

function _phase_fugacity(T, P, composition, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, composition, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    q = _ares_z(T, rho, composition, m, sigma, epsilon, kij)
    q.Z > 0.0 || return nothing
    lp = _lnphi(T, rho, composition, m, sigma, epsilon, kij)
    all(isfinite, lp) || return nothing
    return (rho=rho, lnphi=lp)
end

function _bubble_fixed_pressure(T, P, x, m, sigma, epsilon, kij;
                                initial_y=x)
    liquid = _phase_fugacity(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = max.(Float64.(initial_y), 1.0e-14)
    y ./= sum(y)
    lastS = NaN
    vapor = nothing

    for _ in 1:70
        vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        logK = clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0)
        weights = x .* exp.(logK)
        S = sum(weights)
        isfinite(S) && S > 0.0 || return nothing
        yn = weights ./ S
        if maximum(abs.(yn .- y)) < 2.0e-10
            y = yn
            vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, "vapor")
            vapor === nothing && return nothing
            logK = clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0)
            S = sum(x .* exp.(logK))
            return (residual=log(S), y=y, liquid=liquid, vapor=vapor)
        end
        y .= 0.45 .* y .+ 0.55 .* yn
        y ./= sum(y)
        lastS = S
    end

    vapor === nothing && return nothing
    return (residual=log(lastS), y=y, liquid=liquid, vapor=vapor)
end

function _bubble_successive(T, x, m, sigma, epsilon, kij)
    P = 1.0e6
    y = copy(x)
    for _ in 1:100
        liquid = _phase_fugacity(T, P, x, m, sigma, epsilon, kij, "liquid")
        vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, "vapor")
        if liquid === nothing || vapor === nothing
            P *= 0.75
            continue
        end

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0)
        weights = x .* exp.(logK)
        S = sum(weights)
        isfinite(S) && S > 0.0 || return nothing
        yn = weights ./ S
        logPnew = log(P) + log(S)

        equilibrium_error = 0.0
        for i in eachindex(x)
            if x[i] > 0.0 && y[i] > 0.0
                r = log(x[i]) + liquid.lnphi[i] -
                    log(y[i]) - vapor.lnphi[i]
                equilibrium_error = max(equilibrium_error, abs(r))
            end
        end

        if abs(log(S)) < 2.0e-9 &&
           maximum(abs.(yn .- y)) < 2.0e-9 &&
           equilibrium_error < 2.0e-8
            final = _bubble_fixed_pressure(T, P, x, m, sigma, epsilon, kij;
                                           initial_y=yn)
            if final !== nothing &&
               final.liquid.rho > 1.01 * final.vapor.rho
                return (P=P, result=final)
            end
        end

        P = exp(0.55 * logPnew + 0.45 * log(P))
        P = clamp(P, 100.0, 5.0e8)
        y .= 0.55 .* yn .+ 0.45 .* y
        y ./= sum(y)
    end
    return nothing
end

function _bubble_bracketed(T, x, m, sigma, epsilon, kij)
    pressures = 10.0 .^ collect(range(3.0, log10(2.0e8), length=84))
    previous = nothing

    for P in pressures
        current = _bubble_fixed_pressure(T, P, x, m, sigma, epsilon, kij)
        if current !== nothing &&
           current.liquid.rho > 1.01 * current.vapor.rho
            if previous !== nothing &&
               signbit(previous.result.residual) != signbit(current.residual)
                lo = previous.P
                hi = P
                flo = previous.result.residual
                best = current
                for _ in 1:65
                    mid = sqrt(lo * hi)
                    trial = _bubble_fixed_pressure(
                        T, mid, x, m, sigma, epsilon, kij;
                        initial_y=best.y
                    )
                    trial === nothing && break
                    best = trial
                    if abs(trial.residual) < 2.0e-10
                        return (P=mid, result=trial)
                    elseif signbit(flo) == signbit(trial.residual)
                        lo = mid
                        flo = trial.residual
                    else
                        hi = mid
                    end
                    abs(log(hi / lo)) < 2.0e-10 &&
                        return (P=sqrt(lo * hi), result=best)
                end
                return (P=sqrt(lo * hi), result=best)
            end
            previous = (P=P, result=current)
        end
    end
    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    x, mm, ss, ee, kk, _ =
        _inputs(x_liquid, m, sigma_A, epsilon_K, kij;
                molar_mass=molar_mass_g_mol, require_binary=true)

    solution = _bubble_successive(T, x, mm, ss, ee, kk)
    solution === nothing &&
        (solution = _bubble_bracketed(T, x, mm, ss, ee, kk))

    if solution === nothing
        return (
            P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    P = solution.P
    result = _bubble_fixed_pressure(
        T, P, x, mm, ss, ee, kk; initial_y=solution.result.y
    )
    if result === nothing
        return (
            P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    y = result.y ./ sum(result.y)
    good = isfinite(P) && P > 0.0 && all(isfinite, y) &&
           result.liquid.rho > result.vapor.rho &&
           abs(result.residual) < 2.0e-6

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=result.liquid.rho,
        rho_vapor_mol_m3=result.vapor.rho,
        converged=good
    )
end

end