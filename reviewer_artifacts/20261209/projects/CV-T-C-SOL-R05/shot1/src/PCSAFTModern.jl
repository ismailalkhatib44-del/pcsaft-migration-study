module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30

const ACOEF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _validate_core(T, x, m, sigma, epsilon, kij)
    T > 0 && isfinite(T) ||
        throw(DomainError(T, "temperature must be finite and positive"))

    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sigma) == n ||
        throw(DimensionMismatch("sigma_A has the wrong length"))
    length(epsilon) == n ||
        throw(DimensionMismatch("epsilon_K has the wrong length"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))

    all(isfinite, x) && all(v -> v >= 0, x) ||
        throw(DomainError(x, "mole fractions must be finite and nonnegative"))
    sx = sum(x)
    isfinite(sx) && sx > 0 ||
        throw(DomainError(x, "composition must have a positive finite sum"))
    abs(sx - 1.0) <= 1e-7 ||
        throw(ArgumentError("mole fractions must sum to one"))

    all(v -> isfinite(v) && v > 0, m) ||
        throw(DomainError(m, "segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0, sigma) ||
        throw(DomainError(sigma, "segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0, epsilon) ||
        throw(DomainError(epsilon, "segment energies must be finite and positive"))
    all(isfinite, kij) || throw(DomainError(kij, "kij must be finite"))

    maximum(abs, kij - transpose(kij)) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(kij[i, i]) for i in 1:n) <= 1e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return Float64.(x) ./ sx
end

_diameters(T, sigma, epsilon) =
    sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))

"""
Return reduced residual Helmholtz energy, compressibility factor, and
packing fraction at a specified molar density.
"""
function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0 && isfinite(rho_mol) ||
        throw(DomainError(rho_mol, "molar density must be finite and positive"))

    nc = length(x)
    d = _diameters(T, sigma, epsilon)
    rho = rho_mol * NA / ANGSTROM3_PER_M3
    mbar = sum(x .* m)

    zeta = zeros(Float64, 4)
    for n in 0:3
        zeta[n + 1] = (pi / 6) * rho * sum(x .* m .* d.^n)
    end
    z0, z1, z2, eta = zeta

    eta > 0 ||
        throw(DomainError(eta, "packing fraction must be positive"))
    eta < 0.74048 ||
        throw(DomainError(eta, "packing fraction is at or above close packing"))

    om = 1 - eta
    zhs = eta / om +
          3 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3 - eta) / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    for i in eachindex(x)
        q = d[i] / 2
        gii[i] = 1 / om + q * 3z2 / om^2 + q^2 * 2z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (3z2 / om^2 + 6z2 * eta / om^3) +
                   q^2 * (4z2^2 / om^3 + 6z2^2 * eta / om^4)
    end

    zhc = mbar * zhs
    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1) * rhodg[i] / gii[i]
    end

    c1den = 1 +
            mbar * (8eta - 2eta^2) / om^4 +
            (1 - mbar) *
            (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
            ((1 - eta)^2 * (2 - eta)^2)
    c1 = inv(c1den)

    c2 = -c1^2 * (
        mbar * (-4eta^2 + 20eta + 8) / om^5 +
        (1 - mbar) *
        (2eta^3 + 12eta^2 - 48eta + 40) /
        ((1 - eta)^3 * (2 - eta)^3)
    )

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar

    for q in 1:7
        ai[q] = ACOEF[q, 1] + f1 * ACOEF[q, 2] + f2 * ACOEF[q, 3]
        bi[q] = BCOEF[q, 1] + f1 * BCOEF[q, 2] + f2 * BCOEF[q, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_etaI1 = 0.0
    d_etaI2 = 0.0

    for q in 0:6
        eq = eta^q
        I1 += ai[q + 1] * eq
        I2 += bi[q + 1] * eq
        d_etaI1 += (q + 1) * ai[q + 1] * eq
        d_etaI2 += (q + 1) * bi[q + 1] * eq
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:nc, j in 1:nc
        sigmaij = (sigma[i] + sigma[j]) / 2
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += w * epsilonij / T
        mix2 += w * (epsilonij / T)^2
    end

    zdisp = -2pi * rho * d_etaI1 * mix1 -
            pi * rho * mbar *
            (c1 * d_etaI2 + c2 * eta * I2) * mix2
    Z = 1 + zhc + zdisp

    ahs = (
        3z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1) * log(gii[i])
    end

    adisp = -2pi * rho * I1 * mix1 -
            pi * rho * mbar * c1 * I2 * mix2

    return ahc + adisp, Z, eta
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xn = _validate_core(T_K, x, m, sigma_A, epsilon_K, kij)

    a, Z, eta = _ares_z(
        Float64(T_K),
        Float64(rho_mol_m3),
        xn,
        Float64.(m),
        Float64.(sigma_A),
        Float64.(epsilon_K),
        Float64.(kij)
    )

    P = Float64(rho_mol_m3) * R * Float64(T_K) * Z
    ok = isfinite(P) && isfinite(Z) && isfinite(a) && P > 0 && Z > 0

    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = R * Float64(T_K) * a,
        packing_fraction = eta,
        converged = ok
    )
end

function _rho_upper(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = sum(x .* m .* d.^3)
    return 0.70 * 6 / (pi * denom) * ANGSTROM3_PER_M3 / NA
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    try
        a, Z, eta = _ares_z(T, rho, x, m, sigma, epsilon, kij)
        P = rho * R * T * Z
        return P, Z, a, eta
    catch
        return NaN, NaN, NaN, NaN
    end
end

function _bisect_density(T, target, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_raw(T, lo, x, m, sigma, epsilon, kij)[1] - target

    for _ in 1:120
        mid = sqrt(lo * hi)
        fm = _pressure_raw(T, mid, x, m, sigma, epsilon, kij)[1] - target

        if !isfinite(fm)
            hi = mid
            continue
        end

        if abs(fm) <= max(1e-9 * target, 1e-5) || hi / lo - 1 < 2e-12
            return mid
        end

        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    return sqrt(lo * hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    upper = _rho_upper(T, x, m, sigma, epsilon)
    lower = max(1e-12, P / (R * T) * 1e-8)
    grid = exp.(range(log(lower), log(upper), length=1200))

    roots = Float64[]
    rprev = grid[1]
    fprev = _pressure_raw(T, rprev, x, m, sigma, epsilon, kij)[1] - P

    for q in 2:length(grid)
        rnow = grid[q]
        fnow = _pressure_raw(T, rnow, x, m, sigma, epsilon, kij)[1] - P

        if isfinite(fprev) && isfinite(fnow)
            if fnow == 0 || signbit(fnow) != signbit(fprev)
                root = _bisect_density(
                    T, P, rprev, rnow, x, m, sigma, epsilon, kij
                )
                if isempty(roots) || abs(root / roots[end] - 1) > 1e-7
                    push!(roots, root)
                end
            end
        end

        rprev = rnow
        fprev = fnow
    end

    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false, roots

    if phase == "vapor"
        return first(roots), true, roots
    elseif phase == "liquid"
        return last(roots), true, roots
    elseif phase == "stable"
        best = roots[1]
        bestg = Inf

        for rho in roots
            a, Z, _ = _ares_z(T, rho, x, m, sigma, epsilon, kij)
            if Z > 0
                gdep = a + Z - 1 - log(Z)
                if isfinite(gdep) && gdep < bestg
                    bestg = gdep
                    best = rho
                end
            end
        end

        return best, isfinite(bestg), roots
    else
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    end
end

function _mu_residual(T, rho, x, m, sigma, epsilon, kij)
    nc = length(x)
    V = 1 / rho
    nvec = copy(x)
    mu = zeros(Float64, nc)

    function total_reduced_ares(ntrial)
        nt = sum(ntrial)
        xt = ntrial ./ nt
        rhot = nt / V
        a, _, _ = _ares_z(T, rhot, xt, m, sigma, epsilon, kij)
        return nt * a
    end

    for k in 1:nc
        h = min(2e-6, max(2e-8, 0.2 * nvec[k]))
        if nvec[k] > h
            np = copy(nvec)
            nm = copy(nvec)
            np[k] += h
            nm[k] -= h
            mu[k] =
                (total_reduced_ares(np) - total_reduced_ares(nm)) / (2h)
        else
            np = copy(nvec)
            np[k] += h
            mu[k] =
                (total_reduced_ares(np) - total_reduced_ares(nvec)) / h
        end
    end

    return mu
end

function _state_internal(T, P, x, m, sigma, epsilon, kij, phase)
    rho, rootok, roots =
        _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    rootok || return nothing, roots

    a, Z, eta = _ares_z(T, rho, x, m, sigma, epsilon, kij)

    dt = max(1e-4 * T, 1e-5)
    am, _, _ = _ares_z(T - dt, rho, x, m, sigma, epsilon, kij)
    ap, _, _ = _ares_z(T + dt, rho, x, m, sigma, epsilon, kij)
    dadt = (ap - am) / (2dt)

    Ares = R * T * a
    Hres = R * T * (-T * dadt + Z - 1)
    Sres = -R * (a + T * dadt)

    mu = _mu_residual(T, rho, x, m, sigma, epsilon, kij)
    lnphi = mu .- log(Z)

    ok = all(isfinite, lnphi) &&
         all(isfinite, (rho, Z, Ares, Hres, Sres)) &&
         rho > 0 && Z > 0

    return (
        rho = rho,
        Z = Z,
        a = a,
        Ares = Ares,
        Hres = Hres,
        Sres = Sres,
        lnphi = lnphi,
        eta = eta,
        converged = ok
    ), roots
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    P_Pa > 0 && isfinite(P_Pa) ||
        throw(DomainError(P_Pa, "pressure must be finite and positive"))

    xn = _validate_core(T_K, x, m, sigma_A, epsilon_K, kij)

    length(molar_mass_g_mol) == length(xn) ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(v -> isfinite(v) && v > 0, molar_mass_g_mol) ||
        throw(DomainError(
            molar_mass_g_mol,
            "molar masses must be finite and positive"
        ))

    T = Float64(T_K)
    P = Float64(P_Pa)
    mm = Float64.(m)
    ss = Float64.(sigma_A)
    ee = Float64.(epsilon_K)
    kk = Float64.(kij)

    result, _ =
        _state_internal(T, P, xn, mm, ss, ee, kk, String(phase))

    if result === nothing
        badphi = fill(NaN, length(xn))
        return (
            rho_mol_m3 = NaN,
            molar_density_mol_m3 = NaN,
            rho_kg_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = badphi,
            phi = copy(badphi),
            converged = false
        )
    end

    molarmass_kg = sum(xn .* Float64.(molar_mass_g_mol)) / 1000
    massdensity = result.rho * molarmass_kg

    return (
        rho_mol_m3 = result.rho,
        molar_density_mol_m3 = result.rho,
        rho_kg_m3 = massdensity,
        mass_density_kg_m3 = massdensity,
        Z = result.Z,
        Ares_J_mol = result.Ares,
        Hres_J_mol = result.Hres,
        Sres_J_mol_K = result.Sres,
        lnphi = result.lnphi,
        phi = exp.(result.lnphi),
        packing_fraction = result.eta,
        converged = result.converged
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    liquid, _ =
        _state_internal(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    volatility = exp.(-3 .* (epsilon .- minimum(epsilon)) ./ T)
    y = x .* volatility
    y ./= sum(y)

    converged_y = false
    for _ in 1:100
        vapor, _ =
            _state_internal(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing

        logK = liquid.lnphi .- vapor.lnphi
        shift = maximum(logK)
        rawscaled = x .* exp.(logK .- shift)
        scaled_sum = sum(rawscaled)

        isfinite(scaled_sum) && scaled_sum > 0 || return nothing
        ynew = rawscaled ./ scaled_sum
        err = maximum(abs, ynew - y)

        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)

        if err < 2e-9
            converged_y = true
            break
        end
    end

    vapor, _ =
        _state_internal(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing && return nothing

    logK = liquid.lnphi .- vapor.lnphi
    shift = maximum(logK)
    scaled_sum = sum(x .* exp.(logK .- shift))
    isfinite(scaled_sum) && scaled_sum > 0 || return nothing

    logS = shift + log(scaled_sum)
    return logS, y, liquid.rho, vapor.rho, converged_y
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    xn = _validate_core(T_K, x_liquid, m, sigma_A, epsilon_K, kij)

    length(xn) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0, xn) ||
        throw(ArgumentError(
            "binary bubble-point mole fractions must be strictly positive"
        ))
    length(molar_mass_g_mol) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(v -> isfinite(v) && v > 0, molar_mass_g_mol) ||
        throw(DomainError(
            molar_mass_g_mol,
            "molar masses must be finite and positive"
        ))

    T = Float64(T_K)
    mm = Float64.(m)
    ss = Float64.(sigma_A)
    ee = Float64.(epsilon_K)
    kk = Float64.(kij)

    pressures = exp.(range(log(10.0), log(1.0e9), length=240))
    bracket = nothing
    previous = nothing

    for P in pressures
        value = _bubble_residual(T, P, xn, mm, ss, ee, kk)
        value === nothing && continue
        f = value[1]

        if previous !== nothing
            P0, f0 = previous
            if f == 0 || signbit(f) != signbit(f0)
                bracket = (P0, P)
                break
            end
        end

        previous = (P, f)
    end

    if bracket === nothing
        return (
            P_Pa = NaN,
            y_vapor = [NaN, NaN],
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    lo, hi = bracket
    lowvalue = _bubble_residual(T, lo, xn, mm, ss, ee, kk)
    lowvalue === nothing && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
    flo = lowvalue[1]

    for _ in 1:100
        mid = sqrt(lo * hi)
        value = _bubble_residual(T, mid, xn, mm, ss, ee, kk)

        if value === nothing
            hi = mid
            continue
        end

        fm = value[1]
        if abs(fm) < 2e-9 || hi / lo - 1 < 2e-10
            lo = mid
            hi = mid
            break
        elseif signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    P = sqrt(lo * hi)
    final = _bubble_residual(T, P, xn, mm, ss, ee, kk)

    if final === nothing
        return (
            P_Pa = P,
            y_vapor = [NaN, NaN],
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    f, y, rhol, rhov, yok = final
    y = y ./ sum(y)

    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = rhol,
        rho_vapor_mol_m3 = rhov,
        converged =
            yok && abs(f) < 2e-6 && all(isfinite, y) &&
            isfinite(rhol) && isfinite(rhov)
    )
end

end