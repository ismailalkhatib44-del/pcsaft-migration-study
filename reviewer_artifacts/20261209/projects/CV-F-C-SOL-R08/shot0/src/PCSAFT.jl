module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = R / 1.380649e-23
const NUMBER_DENSITY_FACTOR = AVOGADRO / 1.0e30
const ETA_LIMIT = 0.7405

const A0 = (
     0.9105631445,   0.6361281449,   2.6861347891,
   -26.547362491,   97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,  -2.5030047259,
    21.419793629,  -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,   0.5962700728,
    -1.7241829131,  -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,  -4.0025849485,
   -21.003576815,   26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,   3.8925673390,
   -17.215471648,  192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,  -9.1558561530,
    20.642075974, -38.804430052,    93.626774077,
   -29.666905585
)

function _normalized_composition(x)
    xv = Float64.(collect(x))
    isempty(xv) && throw(ArgumentError("composition must not be empty"))
    all(isfinite, xv) ||
        throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx
    return xv
end

function _validate_model(x, m, sigma_A, epsilon_K, kij)
    xv = _normalized_composition(x)
    n = length(xv)
    length(m) == n ||
        throw(DimensionMismatch("m and composition lengths differ"))
    length(sigma_A) == n ||
        throw(DimensionMismatch("sigma_A and composition lengths differ"))
    length(epsilon_K) == n ||
        throw(DimensionMismatch("epsilon_K and composition lengths differ"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    kv = Float64.(kij)

    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))
    all(isfinite, kv) || throw(ArgumentError("kij contains a non-finite value"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return xv, mv, sv, ev, kv
end

function _temperature_diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _moments(rhonum, x, m, d)
    c = (pi / 6.0) * rhonum
    s0 = sum(x .* m)
    s1 = sum(x .* m .* d)
    s2 = sum(x .* m .* d .^ 2)
    s3 = sum(x .* m .* d .^ 3)
    return c * s0, c * s1, c * s2, c * s3
end

@inline function _ghs(di, dj, xi2, xi3)
    om = 1.0 - xi3
    q = di * dj / (di + dj)
    return 1.0 / om + 3.0 * q * xi2 / om^2 +
           2.0 * q^2 * xi2^2 / om^3
end

@inline function _rho_dghs(di, dj, xi2, xi3)
    om = 1.0 - xi3
    q = di * dj / (di + dj)
    return xi3 / om^2 +
           q * (3.0 * xi2 / om^2 + 6.0 * xi2 * xi3 / om^3) +
           q^2 * (4.0 * xi2^2 / om^3 +
                  6.0 * xi2^2 * xi3 / om^4)
end

function _chain_coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return a, b
end

function _series_values(eta, coefficients)
    value = 0.0
    derivative_eta_times = 0.0
    power = 1.0
    for j in 0:6
        c = coefficients[j + 1]
        value += c * power
        derivative_eta_times += (j + 1) * c * power
        power *= eta
    end
    return value, derivative_eta_times
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    rhonum = rho * NUMBER_DENSITY_FACTOR
    d = _temperature_diameters(T, sigma, epsilon)
    xi0, xi1, xi2, eta = _moments(rhonum, x, m, d)

    if !(rho > 0.0 && isfinite(rho) && 0.0 < eta < ETA_LIMIT)
        return (ares=NaN, Z=NaN, eta=eta, ahc=NaN, adisp=NaN)
    end

    om = 1.0 - eta
    logom = log1p(-eta)
    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (eta * om^2) +
        (xi2^3 / eta^2 - xi0) * logom
    ) / xi0

    mbar = sum(x .* m)
    chain_sum = 0.0
    for i in eachindex(x)
        gii = _ghs(d[i], d[i], xi2, eta)
        gii > 0.0 || return (ares=NaN, Z=NaN, eta=eta,
                             ahc=NaN, adisp=NaN)
        chain_sum += x[i] * (m[i] - 1.0) * log(gii)
    end
    ahc = mbar * ahs - chain_sum

    acoef, bcoef = _chain_coefficients(mbar)
    I1, d_eta_I1 = _series_values(eta, acoef)
    I2, d_eta_I2 = _series_values(eta, bcoef)

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) /
           ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / cden

    e1 = 0.0
    e2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        e1 += weight * reduced_epsilon
        e2 += weight * reduced_epsilon^2
    end

    adisp = -2.0 * pi * rhonum * I1 * e1 -
            pi * rhonum * mbar * C1 * I2 * e2

    Zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          xi2^3 * (3.0 - eta) / (xi0 * om^3)

    Zhc = mbar * Zhs
    for i in eachindex(x)
        gii = _ghs(d[i], d[i], xi2, eta)
        rdg = _rho_dghs(d[i], d[i], xi2, eta)
        Zhc -= x[i] * (m[i] - 1.0) * rdg / gii
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    Zdisp = -2.0 * pi * rhonum * d_eta_I1 * e1 -
            pi * rhonum * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * e2

    ares = ahc + adisp
    Z = 1.0 + Zhc + Zdisp
    return (ares=ares, Z=Z, eta=eta, ahc=ahc, adisp=adisp)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-4 * T)
    if T <= 2.1h
        h = T / 5.0
    end
    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, core)
    ncomp = length(x)
    if ncomp == 1
        return [core.ares + core.Z - 1.0 - log(core.Z)]
    end
    core.Z > 0.0 || return fill(NaN, ncomp)

    volume = 1.0 / rho
    amounts = copy(x)

    function total_residual_helmholtz(ns)
        nt = sum(ns)
        nt > 0.0 || return NaN
        composition = ns ./ nt
        density = nt / volume
        return nt * _core(T, density, composition, m,
                          sigma, epsilon, kij).ares
    end

    mu = Vector{Float64}(undef, ncomp)
    for i in 1:ncomp
        h = 1.0e-6 * max(1.0, amounts[i])
        if amounts[i] > 2.1h
            nm2 = copy(amounts); nm2[i] -= 2.0h
            nm1 = copy(amounts); nm1[i] -= h
            np1 = copy(amounts); np1[i] += h
            np2 = copy(amounts); np2[i] += 2.0h
            mu[i] = (
                total_residual_helmholtz(nm2) -
                8.0 * total_residual_helmholtz(nm1) +
                8.0 * total_residual_helmholtz(np1) -
                total_residual_helmholtz(np2)
            ) / (12.0h)
        else
            f0 = total_residual_helmholtz(amounts)
            vals = Vector{Float64}(undef, 4)
            for k in 1:4
                np = copy(amounts)
                np[i] += k * h
                vals[k] = total_residual_helmholtz(np)
            end
            mu[i] = (-25.0f0 + 48.0vals[1] - 36.0vals[2] +
                     16.0vals[3] - 3.0vals[4]) / (12.0h)
        end
    end
    return mu .- log(core.Z)
end

function _maximum_density(T, x, m, sigma, epsilon)
    d = _temperature_diameters(T, sigma, epsilon)
    segment_volume = sum(x .* m .* d .^ 3)
    return (6.0 * (ETA_LIMIT * 0.999999) /
            (pi * segment_volume)) / NUMBER_DENSITY_FACTOR
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return c.Z * rho * R * T
end

function _bisect_density(T, target, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_value(T, lo, x, m, sigma, epsilon, kij) - target
    fhi = _pressure_value(T, hi, x, m, sigma, epsilon, kij) - target
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    end
    for _ in 1:90
        mid = 0.5 * (lo + hi)
        fm = _pressure_value(T, mid, x, m, sigma, epsilon, kij) - target
        if !isfinite(fm)
            hi = mid
            continue
        end
        if abs(hi - lo) <= 2.0e-12 * max(1.0, mid)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    ideal = P / (R * T)
    rho_max = _maximum_density(T, x, m, sigma, epsilon)
    lo = max(1.0e-12, min(1.0e-4, ideal * 1.0e-7))
    hi = rho_max
    lo < hi || return Float64[]

    grid = exp.(range(log(lo), log(hi), length=520))
    roots = Float64[]
    previous_rho = grid[1]
    previous_f = _pressure_value(T, previous_rho, x, m,
                                 sigma, epsilon, kij) - P

    for k in 2:length(grid)
        rho = grid[k]
        f = _pressure_value(T, rho, x, m, sigma, epsilon, kij) - P
        if isfinite(previous_f) && isfinite(f)
            if previous_f == 0.0
                push!(roots, previous_rho)
            elseif f == 0.0 || signbit(f) != signbit(previous_f)
                push!(roots, _bisect_density(T, P, previous_rho, rho,
                                             x, m, sigma, epsilon, kij))
            end
        end
        previous_rho = rho
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) >
           1.0e-7 * max(1.0, r, unique_roots[end])
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    selected = roots[1]
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if c.Z > 0.0
            gres = c.ares + c.Z - 1.0 - log(c.Z)
            if gres < best_g
                best_g = gres
                selected = rho
            end
        end
    end
    return selected
end

function _phase_basic(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    if !isfinite(rho)
        return (rho=NaN, Z=NaN, ares=NaN,
                lnphi=fill(NaN, length(x)), converged=false)
    end
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    ok = isfinite(c.ares) && isfinite(c.Z) && c.Z > 0.0
    lp = ok ? _lnphi(T, rho, x, m, sigma, epsilon, kij, c) :
              fill(NaN, length(x))
    ok &= all(isfinite, lp)
    return (rho=rho, Z=c.Z, ares=c.ares,
            lnphi=lp, converged=ok)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Inputs use kelvin,
mol/m³, and angstrom for `sigma_A`; pressure and energy outputs are SI.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    xv, mv, sv, ev, kv =
        _validate_model(x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, xv, mv, sv, ev, kv)
    P = c.Z * rho * R * T
    ok = isfinite(P) && isfinite(c.Z) && c.Z > 0.0 &&
         isfinite(c.ares) && c.eta < ETA_LIMIT
    return (
        P_Pa=P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_string = String(phase)
    phase_string in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    xv, mv, sv, ev, kv =
        _validate_model(x, m, sigma_A, epsilon_K, kij)
    length(molar_mass_g_mol) == length(xv) ||
        throw(DimensionMismatch("molar-mass and composition lengths differ"))
    masses = Float64.(collect(molar_mass_g_mol))
    all(isfinite, masses) && all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be finite and positive"))

    rho = _select_density(T, P, xv, mv, sv, ev, kv, phase_string)
    if !isfinite(rho)
        return (
            rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            phi=fill(NaN, length(xv)),
            lnphi=fill(NaN, length(xv)),
            converged=false
        )
    end

    c = _core(T, rho, xv, mv, sv, ev, kv)
    if !(isfinite(c.Z) && c.Z > 0.0 && isfinite(c.ares))
        return (
            rho_mol_m3=rho, Z=c.Z, Ares_J_mol=R*T*c.ares,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            phi=fill(NaN, length(xv)),
            lnphi=fill(NaN, length(xv)),
            converged=false
        )
    end

    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, kv)
    Ares = R * T * c.ares
    Hres = R * T * (-T * dadt + c.Z - 1.0)
    Sres = R * (-T * dadt - c.ares + log(c.Z))
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, kv, c)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    pressure_error = abs(c.Z * rho * R * T - P) / P
    ok = isfinite(dadt) && isfinite(Ares) && isfinite(Hres) &&
         isfinite(Sres) && all(isfinite, lnphi) &&
         pressure_error < 1.0e-8

    return (
        rho_mol_m3=rho,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=phi,
        lnphi=lnphi,
        converged=ok
    )
end

function _pure_fugacity_difference(T, P, m, sigma, epsilon)
    x = [1.0]
    mv = [m]
    sv = [sigma]
    ev = [epsilon]
    kv = zeros(1, 1)
    roots = _density_roots(T, P, x, mv, sv, ev, kv)
    length(roots) >= 2 || return NaN
    cv = _core(T, first(roots), x, mv, sv, ev, kv)
    cl = _core(T, last(roots), x, mv, sv, ev, kv)
    if !(cv.Z > 0.0 && cl.Z > 0.0)
        return NaN
    end
    lnphiv = cv.ares + cv.Z - 1.0 - log(cv.Z)
    lnphil = cl.ares + cl.Z - 1.0 - log(cl.Z)
    return lnphil - lnphiv
end

function _pure_psat(T, m, sigma, epsilon)
    pressures = exp.(range(log(1.0), log(1.0e9), length=90))
    previous_P = NaN
    previous_f = NaN
    best_P = NaN
    best_abs = Inf

    for P in pressures
        f = _pure_fugacity_difference(T, P, m, sigma, epsilon)
        if isfinite(f)
            if abs(f) < best_abs
                best_abs = abs(f)
                best_P = P
            end
            if isfinite(previous_f) && signbit(f) != signbit(previous_f)
                lo = previous_P
                hi = P
                flo = previous_f
                for _ in 1:70
                    mid = sqrt(lo * hi)
                    fm = _pure_fugacity_difference(T, mid, m, sigma, epsilon)
                    if !isfinite(fm)
                        hi = mid
                    elseif abs(fm) < 1.0e-11
                        return mid
                    elseif signbit(fm) == signbit(flo)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                end
                return sqrt(lo * hi)
            end
            previous_P = P
            previous_f = f
        end
    end
    return best_abs < 0.05 ? best_P : NaN
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by fugacity equality. The liquid
composition is normalized, and the returned vapor composition is normalized.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    x, mv, sv, ev, kv =
        _validate_model(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    length(molar_mass_g_mol) == 2 ||
        throw(DimensionMismatch("two molar masses are required"))
    masses = Float64.(collect(molar_mass_g_mol))
    all(isfinite, masses) && all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be finite and positive"))

    psat = [
        _pure_psat(T, mv[1], sv[1], ev[1]),
        _pure_psat(T, mv[2], sv[2], ev[2])
    ]

    if x[1] < 1.0e-14 || x[2] < 1.0e-14
        active = x[1] >= x[2] ? 1 : 2
        P = psat[active]
        if !isfinite(P)
            return (
                P_Pa=NaN,
                y_vapor=copy(x),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false
            )
        end
        liquid = _phase_basic(T, P, x, mv, sv, ev, kv, "liquid")
        vapor = _phase_basic(T, P, x, mv, sv, ev, kv, "vapor")
        return (
            P_Pa=P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=liquid.rho,
            rho_vapor_mol_m3=vapor.rho,
            converged=liquid.converged && vapor.converged
        )
    end

    guesses = [isfinite(psat[i]) ? psat[i] : 1.0e5 for i in 1:2]
    P = max(1.0, sum(x .* guesses))
    y = x .* guesses
    sy = sum(y)
    y = sy > 0.0 ? y ./ sy : copy(x)

    last_liquid_rho = NaN
    last_vapor_rho = NaN

    for _ in 1:120
        liquid = _phase_basic(T, P, x, mv, sv, ev, kv, "liquid")
        vapor = _phase_basic(T, P, y, mv, sv, ev, kv, "vapor")
        last_liquid_rho = liquid.rho
        last_vapor_rho = vapor.rho

        if !(liquid.converged && vapor.converged)
            P = clamp(P * 1.2, 1.0, 1.0e10)
            continue
        end

        lnK = liquid.lnphi .- vapor.lnphi
        K = exp.(clamp.(lnK, -100.0, 100.0))
        q = x .* K
        S = sum(q)
        if !(isfinite(S) && S > 0.0)
            break
        end
        ynew = q ./ S
        residual = abs(log(S))
        composition_change = maximum(abs.(ynew .- y))

        if residual < 2.0e-9 && composition_change < 2.0e-9
            return (
                P_Pa=P,
                y_vapor=ynew ./ sum(ynew),
                rho_liquid_mol_m3=liquid.rho,
                rho_vapor_mol_m3=vapor.rho,
                converged=true
            )
        end

        log_step = clamp(0.7 * log(S), -1.5, 1.5)
        P = clamp(P * exp(log_step), 1.0, 1.0e10)
        y = 0.35 .* y .+ 0.65 .* ynew
        y ./= sum(y)
    end

    return (
        P_Pa=P,
        y_vapor=y ./ sum(y),
        rho_liquid_mol_m3=last_liquid_rho,
        rho_vapor_mol_m3=last_vapor_rho,
        converged=false
    )
end

end