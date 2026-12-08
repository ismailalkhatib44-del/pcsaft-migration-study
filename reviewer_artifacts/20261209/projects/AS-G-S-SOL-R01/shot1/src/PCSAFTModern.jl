module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = 0.7404

const A0 = [
    0.91056314451539,
    0.63612814494991,
    2.68613478913903,
   -26.5473624914884,
    97.7592087835073,
   -159.591540865600,
    91.2977740839123
]
const A1 = [
   -0.30840169182720,
    0.18605311591713,
   -2.50300472586548,
    21.4197936296668,
   -65.2558853303492,
    83.3186804808856,
   -33.7469229297323
]
const A2 = [
   -0.09061483509767,
    0.45278428063920,
    0.59627007280101,
   -1.72418291311787,
   -4.13021125311661,
    13.7766318697211,
   -8.67284703679646
]
const B0 = [
    0.72409469413165,
    2.23827918609380,
   -4.00258494846342,
   -21.0035768148465,
    26.8556413626615,
    206.551338406619,
   -355.602356122080
]
const B1 = [
   -0.57554980753450,
    0.69950955214436,
    3.89256733895307,
   -17.2154716477725,
    192.672264465250,
   -161.826461648941,
   -165.207693460561
]
const B2 = [
    0.09768831158356,
   -0.25575749816100,
   -9.15585615297321,
    20.6420759743972,
   -38.8044300515629,
    93.6267740761694,
   -29.6669055851473
]

function _finite_vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains a nonfinite value"))
    return a
end

function _normalize_composition(x)
    y = _finite_vector(x, "composition")
    all(v -> v >= 0.0, y) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    s = sum(y)
    s > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    return y ./ s
end

_normalize_unchecked(x) = x ./ sum(x)

function _prepare(x, m, sigma_A, epsilon_K, kij)
    xv = _normalize_composition(x)
    mv = _finite_vector(m, "m")
    sv = _finite_vector(sigma_A, "sigma_A")
    ev = _finite_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))

    kv = Float64.(Matrix(kij))
    size(kv) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij contains a nonfinite value"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.([kv[i, i] for i in 1:n])) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return xv, mv, sv, ev, kv
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _mixture_data(T, rho, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho * NUMBER_DENSITY_FACTOR
    prefactor = (pi / 6.0) * rho_number

    zeta0 = prefactor * sum(x .* m)
    zeta1 = prefactor * sum(x .* m .* d)
    zeta2 = prefactor * sum(x .* m .* d.^2)
    zeta3 = prefactor * sum(x .* m .* d.^3)
    mbar = sum(x .* m)

    n = length(x)
    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        sigmaij[i, j] = sij
        epsilonij[i, j] = eij
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 += weight * (eij / T)
        order2 += weight * (eij / T)^2
    end

    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    avec = A0 .+ q1 .* A1 .+ q2 .* A2
    bvec = B0 .+ q1 .* B1 .+ q2 .* B2

    return (
        d=d, rho_number=rho_number, z0=zeta0, z1=zeta1,
        z2=zeta2, eta=zeta3, mbar=mbar, sigmaij=sigmaij,
        epsilonij=epsilonij, order1=order1, order2=order2,
        avec=avec, bvec=bvec
    )
end

function _integrals(eta, avec, bvec)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    power = 1.0

    for j in 0:6
        I1 += avec[j + 1] * power
        I2 += bvec[j + 1] * power
        d_eta_I1 += (j + 1) * avec[j + 1] * power
        d_eta_I2 += (j + 1) * bvec[j + 1] * power
        power *= eta
    end
    return I1, I2, d_eta_I1, d_eta_I2
end

function _c1_c2(eta, mbar)
    om = 1.0 - eta
    denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((om * (2.0 - eta))^2)

    c1 = 1.0 / denominator
    derivative =
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((om * (2.0 - eta))^3)
    c2 = -c1^2 * derivative
    return c1, c2
end

function _gij(i, j, data)
    eta = data.eta
    om = 1.0 - eta
    dij = data.d[i] * data.d[j] / (data.d[i] + data.d[j])
    return 1.0 / om +
           3.0 * dij * data.z2 / om^2 +
           2.0 * (dij * data.z2)^2 / om^3
end

function _rho_dgij(i, j, data)
    eta = data.eta
    om = 1.0 - eta
    z2 = data.z2
    dij = data.d[i] * data.d[j] / (data.d[i] + data.d[j])

    return eta / om^2 +
           dij * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
           dij^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * eta / om^4)
end

function _ares_dimensionless(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))
    data = _mixture_data(T, rho, x, m, sigma, epsilon, kij)
    eta = data.eta
    (eta > 0.0 && eta < 1.0) || return NaN
    om = 1.0 - eta

    z0 = data.z0
    z1 = data.z1
    z2 = data.z2

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = data.mbar * ahs
    for i in eachindex(x)
        ahc += x[i] * (1.0 - m[i]) * log(_gij(i, i, data))
    end

    I1, I2, _, _ = _integrals(eta, data.avec, data.bvec)
    c1, _ = _c1_c2(eta, data.mbar)
    adisp =
        -2.0 * pi * data.rho_number * I1 * data.order1 -
        pi * data.rho_number * data.mbar * c1 * I2 * data.order2

    return ahc + adisp
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    data = _mixture_data(T, rho, x, m, sigma, epsilon, kij)
    eta = data.eta
    (eta > 0.0 && eta < 1.0) || return NaN
    om = 1.0 - eta

    zhs =
        eta / om +
        3.0 * data.z1 * data.z2 / (data.z0 * om^2) +
        data.z2^3 * (3.0 - eta) / (data.z0 * om^3)

    zhc = data.mbar * zhs
    for i in eachindex(x)
        gij = _gij(i, i, data)
        zhc -= x[i] * (m[i] - 1.0) * _rho_dgij(i, i, data) / gij
    end

    I1, I2, d_eta_I1, d_eta_I2 =
        _integrals(eta, data.avec, data.bvec)
    c1, c2 = _c1_c2(eta, data.mbar)

    zdisp =
        -2.0 * pi * data.rho_number * d_eta_I1 * data.order1 -
        pi * data.rho_number * data.mbar *
        (c1 * d_eta_I2 + c2 * eta * I2) * data.order2

    return 1.0 + zhc + zdisp
end

function _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, Z
end

function _rho_scale(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    moment3 = sum(x .* m .* d.^3)
    return 6.0 / (pi * NUMBER_DENSITY_FACTOR * moment3)
end

function _bisect_eta(T, P, lo, hi, scale, x, m, sigma, epsilon, kij)
    flo = first(_pressure_core(T, lo * scale, x, m, sigma, epsilon, kij)) - P
    fhi = first(_pressure_core(T, hi * scale, x, m, sigma, epsilon, kij)) - P

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = first(_pressure_core(T, mid * scale, x, m, sigma, epsilon, kij)) - P
        if !isfinite(fm)
            hi = mid
            continue
        end
        if abs(fm) <= max(1.0e-8, 1.0e-12 * P)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        abs(hi - lo) <= 2.0e-13 * max(1.0, mid) && return 0.5 * (lo + hi)
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    scale = _rho_scale(T, x, m, sigma, epsilon)
    loggrid = collect(10.0 .^ range(-12.0, -3.0, length=121))
    lingrid = collect(range(0.001, ETA_LIMIT, length=2001))
    grid = vcat(loggrid, lingrid)

    roots_eta = Float64[]
    eta_prev = 0.0
    f_prev = -P

    for eta in grid
        rho = eta * scale
        f = first(_pressure_core(T, rho, x, m, sigma, epsilon, kij)) - P
        if isfinite(f)
            if f == 0.0 || signbit(f) != signbit(f_prev)
                eroot = f == 0.0 ? eta :
                    _bisect_eta(T, P, eta_prev, eta, scale, x, m,
                                sigma, epsilon, kij)
                if isempty(roots_eta) ||
                   abs(eroot - roots_eta[end]) > 1.0e-8
                    push!(roots_eta, eroot)
                end
            end
            eta_prev = eta
            f_prev = f
        end
    end

    return roots_eta .* scale
end

function _mechanically_stable(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-5
    rlo = rho * exp(-h)
    rhi = rho * exp(h)
    plo = first(_pressure_core(T, rlo, x, m, sigma, epsilon, kij))
    phi = first(_pressure_core(T, rhi, x, m, sigma, epsilon, kij))
    return isfinite(plo) && isfinite(phi) && phi > plo
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN

    stable_roots = [
        r for r in roots if
        _mechanically_stable(T, r, x, m, sigma, epsilon, kij)
    ]
    candidates = isempty(stable_roots) ? roots : stable_roots

    if phase == "vapor"
        return minimum(candidates)
    elseif phase == "liquid"
        return maximum(candidates)
    end

    best_rho = candidates[1]
    best_g = Inf
    for rho in candidates
        a = _ares_dimensionless(T, rho, x, m, sigma, epsilon, kij)
        Z = P / (rho * R * T)
        if isfinite(a) && Z > 0.0
            gres = a + Z - 1.0 - log(Z)
            if gres < best_g
                best_g = gres
                best_rho = rho
            end
        end
    end
    return best_rho
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4 * T, 1.0e-4)
    T - 2.0h > 0.0 || (h = 0.2 * T)
    fm2 = _ares_dimensionless(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_dimensionless(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_dimensionless(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_dimensionless(T + 2.0h, rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
end

function _composition_derivative(k, T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-6
    f(v) = _ares_dimensionless(
        T, rho, _normalize_unchecked(v), m, sigma, epsilon, kij
    )

    if x[k] > 2.1h
        vm2 = copy(x); vm2[k] -= 2.0h
        vm1 = copy(x); vm1[k] -= h
        vp1 = copy(x); vp1[k] += h
        vp2 = copy(x); vp2[k] += 2.0h
        return (f(vm2) - 8.0f(vm1) + 8.0f(vp1) - f(vp2)) / (12.0h)
    else
        v0 = copy(x)
        v1 = copy(x); v1[k] += h
        v2 = copy(x); v2[k] += 2.0h
        v3 = copy(x); v3[k] += 3.0h
        v4 = copy(x); v4[k] += 4.0h
        return (
            -25.0f(v0) + 48.0f(v1) - 36.0f(v2) +
            16.0f(v3) - 3.0f(v4)
        ) / (12.0h)
    end
end

function _lnphi(T, P, rho, x, m, sigma, epsilon, kij)
    a = _ares_dimensionless(T, rho, x, m, sigma, epsilon, kij)
    Z = P / (rho * R * T)
    Z > 0.0 || return fill(NaN, length(x))

    result = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        dx = _composition_derivative(
            k, T, rho, x, m, sigma, epsilon, kij
        )
        result[k] = a + Z - 1.0 + dx - log(Z)
    end
    return result
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    xv, mv, sv, ev, kv = _prepare(x, m, sigma_A, epsilon_K, kij)
    P, Z = _pressure_core(T, rho, xv, mv, sv, ev, kv)
    a = _ares_dimensionless(T, rho, xv, mv, sv, ev, kv)
    eta = rho / _rho_scale(T, xv, mv, sv, ev)

    ok = isfinite(P) && isfinite(Z) && isfinite(a) &&
         P > 0.0 && Z > 0.0 && eta < ETA_LIMIT

    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=R * T * a,
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        converged=ok
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    xv, mv, sv, ev, kv = _prepare(x, m, sigma_A, epsilon_K, kij)
    masses = _finite_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == length(xv) ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho = _select_density(T, P, xv, mv, sv, ev, kv, ph)
    if !isfinite(rho)
        return (
            rho_mol_m3=NaN,
            molar_density_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)),
            phi=fill(NaN, length(xv)),
            converged=false
        )
    end

    Z = P / (rho * R * T)
    a = _ares_dimensionless(T, rho, xv, mv, sv, ev, kv)
    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, kv)
    minus_T_dadt = -T * dadt

    Ares = R * T * a
    Hres = R * T * (minus_T_dadt + Z - 1.0)
    Sres = R * (minus_T_dadt - a)
    lnphi = _lnphi(T, P, rho, xv, mv, sv, ev, kv)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mean_mass_kg_mol = sum(xv .* masses) / 1000.0
    mass_density = rho * mean_mass_kg_mol

    ok = isfinite(Z) && Z > 0.0 &&
         all(isfinite, (Ares, Hres, Sres, mass_density)) &&
         all(isfinite, lnphi)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok
    )
end

function _phase_lnphi(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    isfinite(rho) || return NaN, fill(NaN, length(x))
    lnphi = _lnphi(T, P, rho, x, m, sigma, epsilon, kij)
    return rho, lnphi
end

function _logsumexp_weighted(x, values)
    terms = Float64[]
    for i in eachindex(x)
        x[i] > 0.0 && push!(terms, log(x[i]) + values[i])
    end
    isempty(terms) && return NaN
    vmax = maximum(terms)
    return vmax + log(sum(exp(v - vmax) for v in terms))
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, ystart)
    y = copy(ystart)
    y ./= sum(y)

    rho_l, lnphi_l = _phase_lnphi(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    isfinite(rho_l) && all(isfinite, lnphi_l) ||
        return NaN, y, NaN, NaN, false

    rho_v = NaN
    lnphi_v = fill(NaN, length(x))
    converged_y = false

    for _ in 1:80
        rho_v, lnphi_v = _phase_lnphi(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        isfinite(rho_v) && all(isfinite, lnphi_v) ||
            return NaN, y, rho_l, rho_v, false

        lnK = lnphi_l .- lnphi_v
        logS = _logsumexp_weighted(x, lnK)
        isfinite(logS) || return NaN, y, rho_l, rho_v, false

        logs = [
            x[i] > 0.0 ? log(x[i]) + lnK[i] - logS : -Inf
            for i in eachindex(x)
        ]
        ynew = exp.(logs)
        ynew ./= sum(ynew)

        err = maximum(abs.(ynew .- y))
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)

        if err < 2.0e-10
            converged_y = true
            break
        end
    end

    rho_v, lnphi_v = _phase_lnphi(
        T, P, y, m, sigma, epsilon, kij, "vapor"
    )
    lnK = lnphi_l .- lnphi_v
    logS = _logsumexp_weighted(x, lnK)
    distinct = isfinite(rho_v) && rho_l > 1.001 * rho_v

    return logS, y, rho_l, rho_v, converged_y && distinct
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    x, mv, sv, ev, kv =
        _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    masses = _finite_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))

    pressures = 10.0 .^ range(0.0, 10.0, length=81)
    previous_valid = false
    previous_P = NaN
    previous_f = NaN
    previous_y = copy(x)
    bracket = nothing

    for P in pressures
        f, y, _, _, valid =
            _bubble_residual(T, P, x, mv, sv, ev, kv, previous_y)
        if valid && isfinite(f)
            if previous_valid && signbit(f) != signbit(previous_f)
                bracket = (previous_P, P, previous_f, f, previous_y, y)
                break
            end
            previous_valid = true
            previous_P = P
            previous_f = f
            previous_y = y
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    Plo, Phi, flo, fhi, ylo, yhi = bracket
    best_y = copy(ylo)
    best_rhol = NaN
    best_rhov = NaN
    converged = false
    Pmid = sqrt(Plo * Phi)

    for _ in 1:80
        Pmid = sqrt(Plo * Phi)
        ystart = 0.5 .* (ylo .+ yhi)
        fmid, ymid, rhol, rhov, valid =
            _bubble_residual(T, Pmid, x, mv, sv, ev, kv, ystart)

        if !valid || !isfinite(fmid)
            Phi = Pmid
            yhi = ymid
            continue
        end

        best_y = ymid
        best_rhol = rhol
        best_rhov = rhov

        if abs(fmid) < 1.0e-9 ||
           abs(log(Phi / Plo)) < 1.0e-9
            converged = true
            break
        end

        if signbit(fmid) == signbit(flo)
            Plo = Pmid
            flo = fmid
            ylo = ymid
        else
            Phi = Pmid
            fhi = fmid
            yhi = ymid
        end
    end

    best_y ./= sum(best_y)
    return (
        P_Pa=Pmid,
        y_vapor=best_y,
        rho_liquid_mol_m3=best_rhol,
        rho_vapor_mol_m3=best_rhov,
        converged=converged &&
                  isfinite(best_rhol) && isfinite(best_rhov)
    )
end

end