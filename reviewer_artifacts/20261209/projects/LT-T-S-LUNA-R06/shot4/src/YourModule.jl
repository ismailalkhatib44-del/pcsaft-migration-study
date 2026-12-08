module YourModule

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANG3_TO_M3 = 1.0e-30

const ACONST = [
    0.9105631445   0.6361281449   2.6861347891  -26.547362491   97.759208784  -159.59154087    91.297774084;
   -0.3084016918   0.1860531159  -2.5030047259   21.419793629  -65.255885330    83.318680481   -33.746922930;
   -0.0906148351   0.4527842806   0.5962700728   -1.7241829131   -4.1302112531    13.776631870   -8.6728470368
]

const BCONST = [
     0.7240946941   2.2382791861  -4.0025849485  -21.003576815   26.855641363   206.55133841  -355.60235612;
    -0.5755498075   0.6995095521   3.8925673390  -17.215471648  192.67226447  -161.82646165   -165.20769346;
     0.0976883116  -0.2557574982  -9.1558561530   20.642075974  -38.804430052    93.626774077   -29.666905585
]

_vec(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _prepare(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive and finite"))

    xx = _vec(x)
    mm = _vec(m)
    ss = _vec(sigma)
    ee = _vec(epsilon)
    n = length(xx)

    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong dimension"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong dimension"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong dimension"))

    all(isfinite, xx) && all(xx .>= 0) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    all(isfinite, mm) && all(mm .> 0) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, ss) && all(ss .> 0) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, ee) && all(ee .> 0) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))

    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1e-6 ||
        throw(ArgumentError("mole fractions must be sum-normalized"))
    xx ./= sx

    if kij === nothing
        K = zeros(Float64, n, n)
    elseif kij isa Number
        n == 1 || throw(ArgumentError("kij must be an n×n matrix"))
        K = reshape([Float64(kij)], 1, 1)
    else
        K = Float64.(kij)
    end

    size(K) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    all(isfinite, K) || throw(ArgumentError("kij contains non-finite values"))

    for i in 1:n, j in 1:n
        abs(K[i, j] - K[j, i]) <= 1e-8 ||
            throw(ArgumentError("kij must be symmetric"))
    end
    for i in 1:n
        abs(K[i, i]) <= 1e-8 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        K[i, i] = 0.0
    end

    return xx, mm, ss, ee, K
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, K)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    mbar = dot(x, m)
    mbar > 0 || throw(ArgumentError("mean segment number must be positive"))

    rho = rho_mol_m3 * NA * ANG3_TO_M3
    moments = [dot(x .* m, d .^ q) for q in 0:3]
    eta = π * rho * moments[4] / 6

    eta > 0 || throw(ArgumentError("packing fraction must be positive"))
    eta < 0.7405 || throw(ArgumentError("density exceeds the PC-SAFT packing limit"))

    z0 = π * rho * moments[1] / 6
    z1 = π * rho * moments[2] / 6
    z2 = π * rho * moments[3] / 6
    z3 = eta
    om = 1 - z3

    zhs = z3 / om +
          3 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3 - z3) / (z0 * om^3)

    n = length(x)
    gii = zeros(Float64, n)
    rhodg = zeros(Float64, n)

    for i in 1:n
        delta = d[i] / 2
        gii[i] = 1 / om +
                 3 * delta * z2 / om^2 +
                 2 * delta^2 * z2^2 / om^3

        rhodg[i] = z3 / om^2 +
                   delta * (3 * z2 / om^2 + 6 * z2 * z3 / om^3) +
                   delta^2 * (4 * z2^2 / om^3 + 6 * z2^2 * z3 / om^4)
    end

    zhc = mbar * zhs -
          sum(x[i] * (m[i] - 1) * rhodg[i] / gii[i] for i in 1:n)

    c1den = 1 +
            mbar * (8 * eta - 2 * eta^2) / (1 - eta)^4 +
            (1 - mbar) *
            (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
            ((1 - eta)^2 * (2 - eta)^2)
    c1 = 1 / c1den

    c2 = -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / (1 - eta)^5 +
        (1 - mbar) *
        (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        ((1 - eta)^3 * (2 - eta)^3)
    )

    sigmaij = zeros(Float64, n, n)
    epsilonij = zeros(Float64, n, n)
    e1 = 0.0
    e2 = 0.0

    for i in 1:n, j in 1:n
        sigmaij[i, j] = (sigma[i] + sigma[j]) / 2
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1 - K[i, j])

        e1 += x[i] * x[j] * m[i] * m[j] *
              (epsilonij[i, j] / T) * sigmaij[i, j]^3
        e2 += x[i] * x[j] * m[i] * m[j] *
              (epsilonij[i, j] / T)^2 * sigmaij[i, j]^3
    end

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)

    for q in 0:6
        ai[q + 1] = ACONST[1, q + 1] +
                    (mbar - 1) / mbar * ACONST[2, q + 1] +
                    (mbar - 1) * (mbar - 2) / mbar^2 * ACONST[3, q + 1]

        bi[q + 1] = BCONST[1, q + 1] +
                    (mbar - 1) / mbar * BCONST[2, q + 1] +
                    (mbar - 1) * (mbar - 2) / mbar^2 * BCONST[3, q + 1]
    end

    I1 = sum(ai[q + 1] * eta^q for q in 0:6)
    I2 = sum(bi[q + 1] * eta^q for q in 0:6)
    d_eta_I1 = sum(ai[q + 1] * (q + 1) * eta^q for q in 0:6)
    d_eta_I2 = sum(bi[q + 1] * (q + 1) * eta^q for q in 0:6)

    zdisp = -2 * π * rho * d_eta_I1 * e1 -
            π * rho * mbar * (c1 * d_eta_I2 + c2 * eta * I2) * e2

    Z = 1 + zhc + zdisp

    ahs = (
        3 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1) * log(gii[i]) for i in 1:n)

    adisp = -2 * π * rho * I1 * e1 -
            π * rho * mbar * c1 * I2 * e2

    ared = ahc + adisp
    pressure = Z * R * T * rho_mol_m3

    return (P = pressure, Z = Z, Ared = ared, eta = eta, rho = rho_mol_m3)
end

function _rho_for_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    d3sum = dot(x .* m, d .^ 3)
    eta * 6 / (π * d3sum * NA * ANG3_TO_M3)
end

function _chemical_potentials(T, rho, x, m, sigma, epsilon, K)
    base = _core(T, rho, x, m, sigma, epsilon, K)
    n = length(x)
    deriv = zeros(Float64, n)

    for k in 1:n
        h = 1e-6 * max(1.0, abs(x[k]))

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            deriv[k] = (
                _core(T, rho, xp, m, sigma, epsilon, K).Ared -
                _core(T, rho, xm, m, sigma, epsilon, K).Ared
            ) / (2 * h)
        else
            xp = copy(x)
            xp[k] += h
            deriv[k] = (
                _core(T, rho, xp, m, sigma, epsilon, K).Ared -
                base.Ared
            ) / h
        end
    end

    weighted = dot(x, deriv)
    mu = base.Ared .+ (base.Z - 1) .+ deriv .- weighted
    return base, mu
end

function _thermo(T, rho, x, m, sigma, epsilon, K)
    base, mu = _chemical_potentials(T, rho, x, m, sigma, epsilon, K)

    h = max(1e-4 * T, 1e-3)
    if T > h
        plus = _core(T + h, rho, x, m, sigma, epsilon, K)
        minus = _core(T - h, rho, x, m, sigma, epsilon, K)
        aT = (plus.Ared - minus.Ared) / (2 * h)
    else
        plus = _core(T + h, rho, x, m, sigma, epsilon, K)
        aT = (plus.Ared - base.Ared) / h
    end

    hrt = -T * aT + base.Z - 1
    s_over_r = -T * aT - base.Ared + log(base.Z)
    lnphi = mu .- log(base.Z)

    return (
        rho_mol_m3 = rho,
        Z = base.Z,
        Ares_J_mol = R * T * base.Ared,
        Hres_J_mol = R * T * hrt,
        Sres_J_mol_K = R * s_over_r,
        lnphi = lnphi,
        phi = exp.(lnphi),
        eta = base.eta
    )
end

function _roots(T, Ptarget, x, m, sigma, epsilon, K)
    grid = Float64[]
    append!(grid, [10.0^(-12.0 + 10.0 * i / 180.0) for i in 0:180])
    append!(grid, collect(range(0.01, 0.7404, length = 320)))
    sort!(grid)

    values = fill(NaN, length(grid))
    good = falses(length(grid))

    for i in eachindex(grid)
        try
            rho = _rho_for_eta(T, grid[i], x, m, sigma, epsilon)
            values[i] = _core(T, rho, x, m, sigma, epsilon, K).P - Ptarget
            good[i] = isfinite(values[i])
        catch
            good[i] = false
        end
    end

    roots = Float64[]

    for i in 1:(length(grid) - 1)
        good[i] && good[i + 1] || continue
        fa = values[i]
        fb = values[i + 1]

        if fa == 0.0
            push!(roots, grid[i])
        elseif fa * fb < 0.0
            lo = grid[i]
            hi = grid[i + 1]
            flo = fa

            for _ in 1:120
                mid = (lo + hi) / 2
                rho = _rho_for_eta(T, mid, x, m, sigma, epsilon)
                fm = _core(T, rho, x, m, sigma, epsilon, K).P - Ptarget

                if abs(fm) <= max(1e-3, abs(Ptarget) * 1e-12)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end

            push!(roots, (lo + hi) / 2)
        end
    end

    sort!(roots)
    unique_roots = Float64[]

    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1e-7 * max(abs(r), 1e-6)
            push!(unique_roots, r)
        end
    end

    unique_roots
end

function _phase_state(T, P, x, m, sigma, epsilon, K, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, K)
    isempty(roots) && return nothing

    chosen = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        best = first(roots)
        bestg = Inf

        for eta in roots
            rho = _rho_for_eta(T, eta, x, m, sigma, epsilon)
            c = _core(T, rho, x, m, sigma, epsilon, K)

            if c.Z > 0.0
                g = c.Ared + c.Z - 1.0 - log(c.Z)
                if g < bestg
                    bestg = g
                    best = eta
                end
            end
        end

        best
    end

    rho = _rho_for_eta(T, chosen, x, m, sigma, epsilon)
    _thermo(T, rho, x, m, sigma, epsilon, K)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, mm, ss, ee, K = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    c = _core(T_K, rho_mol_m3, xx, mm, ss, ee, K)

    return (
        P_Pa = c.P,
        Z = c.Z,
        Ares_J_mol = R * T_K * c.Ared,
        converged = isfinite(c.P) && isfinite(c.Z) && isfinite(c.Ared)
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    xx, mm, ss, ee, K = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = _vec(molar_mass_g_mol)

    length(masses) == length(xx) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong dimension"))
    all(isfinite, masses) && all(masses .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    result = _phase_state(T_K, P_Pa, xx, mm, ss, ee, K, ph)

    if result === nothing
        n = length(xx)
        nanvec = fill(NaN, n)
        return (
            rho_mol_m3 = NaN,
            molar_density_mol_m3 = NaN,
            rho_kg_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = nanvec,
            phi = nanvec,
            converged = false
        )
    end

    mass_density = result.rho_mol_m3 * dot(xx, masses) / 1000.0

    return merge(result, (
        molar_density_mol_m3 = result.rho_mol_m3,
        rho_kg_m3 = mass_density,
        mass_density_kg_m3 = mass_density,
        converged = true
    ))
end

function _bubble_at_pressure(T, P, xl, m, sigma, epsilon, K)
    liquid = _phase_state(T, P, xl, m, sigma, epsilon, K, "liquid")
    liquid === nothing && return nothing

    y = copy(xl)

    for _ in 1:100
        vapor = _phase_state(T, P, y, m, sigma, epsilon, K, "vapor")
        vapor === nothing && return nothing

        kval = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0))
        yn = xl .* kval
        sy = sum(yn)
        sy > 0.0 || return nothing
        yn ./= sy

        ynew = 0.5 .* y .+ 0.5 .* yn
        if maximum(abs.(ynew .- y)) < 1e-10
            y = ynew
            break
        end
        y = ynew
    end

    vapor = _phase_state(T, P, y, m, sigma, epsilon, K, "vapor")
    vapor === nothing && return nothing

    kval = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0))
    sum(xl .* kval) - 1.0, y, liquid, vapor
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xx, mm, ss, ee, K = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))

    masses = _vec(molar_mass_g_mol)
    length(masses) == 2 ||
        throw(ArgumentError("molar masses must have length two"))
    all(isfinite, masses) && all(masses .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    pressures = exp.(range(log(1e-2), log(1e10), length = 120))
    valid = Tuple{Float64, Any}[]

    for p in pressures
        result = _bubble_at_pressure(T_K, p, xx, mm, ss, ee, K)
        result === nothing || push!(valid, (log(p), result))
    end

    bracket = nothing
    for i in 1:(length(valid) - 1)
        f1 = valid[i][2][1]
        f2 = valid[i + 1][2][1]
        if f1 == 0.0 || f1 * f2 < 0.0
            bracket = (valid[i][1], valid[i + 1][1])
            break
        end
    end

    bracket === nothing && return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    lo, hi = bracket
    best = nothing

    for _ in 1:100
        mid = (lo + hi) / 2
        result = _bubble_at_pressure(T_K, exp(mid), xx, mm, ss, ee, K)
        result === nothing && break

        best = (mid, result)
        fm = result[1]

        abs(fm) < 1e-8 && break
        abs(hi - lo) < 1e-10 && break

        low_result = _bubble_at_pressure(T_K, exp(lo), xx, mm, ss, ee, K)
        low_result === nothing && break

        if low_result[1] * fm <= 0.0
            hi = mid
        else
            lo = mid
        end
    end

    best === nothing && return (
        P_Pa = NaN,
        y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    lp, result = best
    _, y, liquid, vapor = result

    return (
        P_Pa = exp(lp),
        y_vapor = y ./ sum(y),
        rho_liquid_mol_m3 = liquid.rho_mol_m3,
        rho_vapor_mol_m3 = vapor.rho_mol_m3,
        converged = true
    )
end

end