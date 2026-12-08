module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO / 1.0e30
const ETA_MAX = 0.740480489693061

const A0 = [
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
]
const A1 = [
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323
]
const A2 = [
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646
]
const B0 = [
    0.72409469413165, 2.23827918609380, -4.00258494846342,
    -21.0035768148465, 26.8556413626615, 206.551338406619,
    -355.602356122079
]
const B1 = [
    -0.57554980753450, 0.69950955214436, 3.89256733995307,
    -17.2154716477725, 192.672264465249, -161.826461652470,
    -165.207693456561
]
const B2 = [
    0.09768831158356, -0.25575749816100, -9.15585615297321,
    20.6420759743972, -38.8044300515829, 93.6267740770146,
    -29.6669055851473
]

const BASE_ETA_GRID = let values = Float64[]
    append!(values, 10.0 .^ collect(range(-16.0, -3.0; length=260)))
    append!(values, collect(range(0.001, ETA_MAX * (1.0 - 1.0e-9); length=1000)))
    sort!(values)
    unique!(values)
    values
end

struct PreparedState
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sigmaij::Matrix{Float64}
    epsilonij::Matrix{Float64}
    mbar::Float64
    s0::Float64
    s1::Float64
    s2::Float64
    s3::Float64
    acoef::Vector{Float64}
    bcoef::Vector{Float64}
    order1::Float64
    order2::Float64
    eta_per_molar_density::Float64
end

function _float_vector(values, name)
    result = try
        Float64.(collect(values))
    catch
        throw(ArgumentError("$name must be a finite numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$name must contain only finite values"))
    result
end

function _validate_base(T_K, x, m, sigma_A, epsilon_K, kij)
    T = try
        Float64(T_K)
    catch
        throw(ArgumentError("T_K must be a finite positive number"))
    end
    isfinite(T) && T > 0 || throw(ArgumentError("T_K must be finite and positive"))

    xv = _float_vector(x, "x")
    mv = _float_vector(m, "m")
    sv = _float_vector(sigma_A, "sigma_A")
    ev = _float_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    n in (1, 2) || throw(ArgumentError("only one- and two-component states are supported"))
    length(mv) == n || throw(DimensionMismatch("m and x must have equal lengths"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have equal lengths"))
    all(>(0.0), mv) || throw(ArgumentError("all m values must be positive"))
    all(>(0.0), sv) || throw(ArgumentError("all sigma_A values must be positive"))
    all(>(0.0), ev) || throw(ArgumentError("all epsilon_K values must be positive"))
    all(>=(0.0), xv) || throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0 || throw(ArgumentError("composition must have a positive finite sum"))
    xv ./= sx

    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    K = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must contain finite numeric values"))
    end
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 || throw(ArgumentError("the diagonal of kij must be zero"))
        K[i, i] = 0.0
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * (K[i, j] + K[j, i])
            K[i, j] = value
            K[j, i] = value
        end
    end
    T, xv, mv, sv, ev, K
end

function _validate_molar_mass(values, n)
    mass = _float_vector(values, "molar_mass_g_mol")
    length(mass) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have equal lengths"))
    all(>(0.0), mass) || throw(ArgumentError("all molar masses must be positive"))
    mass
end

function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        u = epsilonij[i, j] / T
        order1 += common * u
        order2 += common * u^2
    end

    s0 = sum(x .* m)
    s1 = sum(x .* m .* d)
    s2 = sum(x .* m .* d.^2)
    s3 = sum(x .* m .* d.^3)
    mbar = s0

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    acoef = A0 .+ f1 .* A1 .+ f2 .* A2
    bcoef = B0 .+ f1 .* B1 .+ f2 .* B2
    eta_factor = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3

    PreparedState(
        T, x, m, sigma, epsilon, kij, d, sigmaij, epsilonij,
        mbar, s0, s1, s2, s3, acoef, bcoef, order1, order2,
        eta_factor
    )
end

function _thermo_prepared(ps::PreparedState, rho_mol_m3::Float64)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 || return nothing

    rho = rho_mol_m3 * NUMBER_DENSITY_FACTOR
    eta = rho_mol_m3 * ps.eta_per_molar_density
    0 < eta < ETA_MAX || return nothing

    z0 = (pi / 6.0) * rho * ps.s0
    z1 = (pi / 6.0) * rho * ps.s1
    z2 = (pi / 6.0) * rho * ps.s2
    z3 = eta
    om = 1.0 - eta

    ahs_seg = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log1p(-eta)
    ) / z0
    ahc = ps.mbar * ahs_seg

    n = length(ps.x)
    gdiag = Vector{Float64}(undef, n)
    for i in 1:n
        qd = 0.5 * ps.d[i]
        gdiag[i] = 1.0 / om +
                   3.0 * qd * z2 / om^2 +
                   2.0 * (qd * z2)^2 / om^3
        isfinite(gdiag[i]) && gdiag[i] > 0 || return nothing
        ahc += ps.x[i] * (1.0 - ps.m[i]) * log(gdiag[i])
    end

    I1 = 0.0
    I2 = 0.0
    deI1 = 0.0
    deI2 = 0.0
    for p in 0:6
        ep = eta^p
        I1 += ps.acoef[p + 1] * ep
        I2 += ps.bcoef[p + 1] * ep
        deI1 += ps.acoef[p + 1] * (p + 1.0) * ep
        deI2 += ps.bcoef[p + 1] * (p + 1.0) * ep
    end

    c1den = 1.0 +
        ps.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - ps.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    isfinite(c1den) && c1den != 0 || return nothing
    c1 = 1.0 / c1den
    c2 = -c1^2 * (
        ps.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - ps.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rho * I1 * ps.order1 -
            pi * rho * ps.mbar * c1 * I2 * ps.order2
    ares = ahc + adisp

    zhs = ps.mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    zhc = 0.0
    z2eta = z2 / eta
    for i in 1:n
        q = 0.5 * ps.d[i] * z2eta
        dg = 1.0 / om^2 +
             3.0 * q * (1.0 + eta) / om^3 +
             2.0 * q^2 * eta * (2.0 + eta) / om^4
        zhc += ps.x[i] * (1.0 - ps.m[i]) * eta * dg / gdiag[i]
    end

    zdisp = -2.0 * pi * rho * deI1 * ps.order1 -
            pi * rho * ps.order2 * ps.mbar *
            (c2 * I2 * eta + c1 * deI2)
    Z = 1.0 + zhs + zhc + zdisp
    P = rho_mol_m3 * R_GAS * ps.T * Z

    all(isfinite, (ares, Z, P)) || return nothing
    (ares=ares, Z=Z, P=P, eta=eta, ahc=ahc, adisp=adisp)
end

_thermo(T, rho, x, m, sigma, epsilon, kij) =
    _thermo_prepared(_prepare(T, x, m, sigma, epsilon, kij), Float64(rho))

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(T / 4.0, max(1.0e-8, 2.0e-4 * T))
    for _ in 1:10
        ts = (T - 2h, T - h, T + h, T + 2h)
        values = ntuple(i -> begin
            state = _thermo(ts[i], rho, x, m, sigma, epsilon, kij)
            state === nothing ? nothing : state.ares
        end, 4)
        if all(v -> v !== nothing && isfinite(v), values)
            result = (values[1] - 8values[2] + 8values[3] - values[4]) / (12h)
            return result, isfinite(result)
        end
        h *= 0.25
    end
    NaN, false
end

function _extensive_ares(delta, k, T, rho, x, m, sigma, epsilon, kij)
    amounts = copy(x)
    amounts[k] += delta
    any(<(0.0), amounts) && return nothing
    ntotal = sum(amounts)
    ntotal > 0 || return nothing
    state = _thermo(T, rho * ntotal, amounts ./ ntotal, m, sigma, epsilon, kij)
    state === nothing && return nothing
    value = ntotal * state.ares
    isfinite(value) ? value : nothing
end

function _chemical_lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    isfinite(Z) && Z > 0 || return fill(NaN, n), false
    mu = fill(NaN, n)

    for k in 1:n
        h = 2.0e-5
        success = false
        for _ in 1:12
            if x[k] > 2.1h
                ds = (-2h, -h, h, 2h)
                v = ntuple(i -> _extensive_ares(
                    ds[i], k, T, rho, x, m, sigma, epsilon, kij
                ), 4)
                if all(q -> q !== nothing && isfinite(q), v)
                    mu[k] = (v[1] - 8v[2] + 8v[3] - v[4]) / (12h)
                    success = isfinite(mu[k])
                end
            else
                v = ntuple(i -> _extensive_ares(
                    (i - 1) * h, k, T, rho, x, m, sigma, epsilon, kij
                ), 5)
                if all(q -> q !== nothing && isfinite(q), v)
                    mu[k] = (-25v[1] + 48v[2] - 36v[3] + 16v[4] - 3v[5]) / (12h)
                    success = isfinite(mu[k])
                end
            end
            success && break
            h *= 0.25
        end
        success || return fill(NaN, n), false
    end
    lnphi = mu .- log(Z)
    lnphi, all(isfinite, lnphi)
end

function _eta_grid(ps, target_pressure)
    grid = copy(BASE_ETA_GRID)
    ideal = target_pressure * ps.eta_per_molar_density / (R_GAS * ps.T)
    for factor in (0.1, 0.5, 1.0, 2.0, 10.0)
        value = factor * ideal
        0 < value < ETA_MAX && push!(grid, value)
    end
    sort!(grid)
    unique!(grid)
    grid
end

function _pressure_error(ps, eta, target)
    state = _thermo_prepared(ps, eta / ps.eta_per_molar_density)
    state === nothing ? NaN : state.P - target
end

function _bisect_eta(ps, target, lower, upper, flower, fupper)
    if lower > upper
        lower, upper = upper, lower
        flower, fupper = fupper, flower
    end
    tolerance = max(1.0e-9, 1.0e-11 * target)
    for _ in 1:120
        middle = 0.5 * (lower + upper)
        fm = _pressure_error(ps, middle, target)
        isfinite(fm) || return nothing
        if abs(fm) <= tolerance || upper - lower <= 2.0e-14 * max(1.0, middle)
            return middle
        elseif signbit(flower) == signbit(fm)
            lower, flower = middle, fm
        else
            upper, fupper = middle, fm
        end
    end
    0.5 * (lower + upper)
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    ps = _prepare(T, x, m, sigma, epsilon, kij)
    grid = _eta_grid(ps, target)
    roots = Float64[]
    ep = grid[1]
    fp = _pressure_error(ps, ep, target)

    for index in 2:length(grid)
        eta = grid[index]
        f = _pressure_error(ps, eta, target)
        if isfinite(fp) && isfinite(f) && (f == 0 || signbit(fp) != signbit(f))
            eroot = f == 0 ? eta : _bisect_eta(ps, target, ep, eta, fp, f)
            if eroot !== nothing
                rho = eroot / ps.eta_per_molar_density
                if isempty(roots) || abs(rho - roots[end]) > 1.0e-8 * max(1.0, abs(rho))
                    push!(roots, rho)
                end
            end
        end
        ep, fp = eta, f
    end
    roots
end

function _phase_root(T, target, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, target, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)
    throw(ArgumentError("internal phase must be :vapor or :liquid"))
end

function _failed_state(n)
    (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K = _validate_base(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = try
        Float64(rho_mol_m3)
    catch
        throw(ArgumentError("rho_mol_m3 must be a finite positive number"))
    end
    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    state = _thermo(T, rho, xv, mv, sv, ev, K)
    state === nothing && return (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false
    )
    (
        P_Pa=state.P,
        Z=state.Z,
        Ares_J_mol=R_GAS * T * state.ares,
        converged=true
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, K = _validate_base(T_K, x, m, sigma_A, epsilon_K, kij)
    mass = _validate_molar_mass(molar_mass_g_mol, length(xv))
    pressure = try
        Float64(P_Pa)
    catch
        throw(ArgumentError("P_Pa must be a finite positive number"))
    end
    isfinite(pressure) && pressure > 0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, pressure, xv, mv, sv, ev, K)
    isempty(roots) && return _failed_state(length(xv))

    candidates = Tuple{Float64, Any}[]
    for rho in roots
        state = _thermo(T, rho, xv, mv, sv, ev, K)
        state !== nothing && state.Z > 0 && push!(candidates, (rho, state))
    end
    isempty(candidates) && return _failed_state(length(xv))

    selected = if phase_name == "vapor"
        first(candidates)
    elseif phase_name == "liquid"
        last(candidates)
    else
        candidates[argmin([
            c[2].ares + c[2].Z - 1.0 - log(c[2].Z)
            for c in candidates
        ])]
    end

    rho, state = selected
    dadt, derivative_ok = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    lnphi, fugacity_ok = _chemical_lnphi(T, rho, xv, mv, sv, ev, K, state.Z)

    Hres = derivative_ok ?
        R_GAS * T * (-T * dadt + state.Z - 1.0) : NaN
    Sres = derivative_ok ?
        R_GAS * (-T * dadt - state.ares + log(state.Z)) : NaN
    phi = exp.(lnphi)

    mean_mass_kg_mol = sum(xv .* mass) / 1000.0
    mass_density = rho * mean_mass_kg_mol
    converged = derivative_ok && fugacity_ok &&
        all(isfinite, (rho, state.Z, state.ares, Hres, Sres, mass_density))

    (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=state.Z,
        Ares_J_mol=R_GAS * T * state.ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=phi,
        lnphi=lnphi,
        converged=converged
    )
end

function _phase_with_lnphi(T, pressure, x, m, sigma, epsilon, kij, phase)
    rho = _phase_root(T, pressure, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    state = _thermo(T, rho, x, m, sigma, epsilon, kij)
    state === nothing && return nothing
    state.Z > 0 || return nothing
    lnphi, ok = _chemical_lnphi(T, rho, x, m, sigma, epsilon, kij, state.Z)
    ok || return nothing
    (rho=rho, state=state, lnphi=lnphi)
end

function _vapor_composition_equation(y1, T, pressure, liquid, x, m, sigma, epsilon, kij)
    y = [y1, 1.0 - y1]
    vapor = _phase_with_lnphi(T, pressure, y, m, sigma, epsilon, kij, :vapor)
    vapor === nothing && return nothing
    target = log(x[1]) - log(x[2]) +
             liquid.lnphi[1] - liquid.lnphi[2] -
             vapor.lnphi[1] + vapor.lnphi[2]
    value = log(y1) - log1p(-y1) - target
    isfinite(value) || return nothing
    (value=value, vapor=vapor, y=y)
end

function _bubble_at_pressure(T, pressure, x, m, sigma, epsilon, kij)
    liquid = _phase_with_lnphi(T, pressure, x, m, sigma, epsilon, kij, :liquid)
    liquid === nothing && return nothing

    yl = 1.0e-14
    yu = 1.0 - 1.0e-14
    lower = _vapor_composition_equation(yl, T, pressure, liquid, x, m, sigma, epsilon, kij)
    upper = _vapor_composition_equation(yu, T, pressure, liquid, x, m, sigma, epsilon, kij)
    lower === nothing && return nothing
    upper === nothing && return nothing
    signbit(lower.value) != signbit(upper.value) || return nothing

    final = nothing
    for _ in 1:80
        ym = 0.5 * (yl + yu)
        middle = _vapor_composition_equation(ym, T, pressure, liquid, x, m, sigma, epsilon, kij)
        middle === nothing && return nothing
        final = middle
        if abs(middle.value) < 1.0e-11 || yu - yl < 1.0e-13
            break
        elseif signbit(lower.value) == signbit(middle.value)
            yl, lower = ym, middle
        else
            yu, upper = ym, middle
        end
    end
    final === nothing && return nothing

    vapor = final.vapor
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    lt1 = log(x[1]) + liquid.lnphi[1] - vapor.lnphi[1]
    lt2 = log(x[2]) + liquid.lnphi[2] - vapor.lnphi[2]
    maxterm = max(lt1, lt2)
    residual = maxterm + log(exp(lt1 - maxterm) + exp(lt2 - maxterm))
    r1 = log(x[1]) + liquid.lnphi[1] - log(final.y[1]) - vapor.lnphi[1]
    r2 = log(x[2]) + liquid.lnphi[2] - log(final.y[2]) - vapor.lnphi[2]

    (
        residual=residual,
        y=final.y,
        rho_liquid=liquid.rho,
        rho_vapor=vapor.rho,
        fugacity_residual=max(abs(r1), abs(r2))
    )
end

function _pure_at_pressure(T, pressure, m, sigma, epsilon)
    x = [1.0]
    K = zeros(1, 1)
    roots = _density_roots(T, pressure, x, m, sigma, epsilon, K)
    length(roots) >= 2 || return nothing
    rv, rl = first(roots), last(roots)
    rl > rv * (1.0 + 1.0e-6) || return nothing
    sv = _thermo(T, rv, x, m, sigma, epsilon, K)
    sl = _thermo(T, rl, x, m, sigma, epsilon, K)
    sv === nothing && return nothing
    sl === nothing && return nothing
    sv.Z > 0 && sl.Z > 0 || return nothing
    lv, okv = _chemical_lnphi(T, rv, x, m, sigma, epsilon, K, sv.Z)
    ll, okl = _chemical_lnphi(T, rl, x, m, sigma, epsilon, K, sl.Z)
    okv && okl || return nothing
    residual = ll[1] - lv[1]
    (
        residual=residual,
        rho_liquid=rl,
        rho_vapor=rv,
        fugacity_residual=abs(residual)
    )
end

function _pressure_grid(T, x, m, sigma)
    segment_volume = sum(x .* m .* sigma.^3)
    segment_count = sum(x .* m)
    mean_volume = segment_volume / segment_count
    scale = R_GAS * T / (AVOGADRO * 1.0e-30 * mean_volume)
    isfinite(scale) && scale > 0 || return Float64[]
    pmin = max(1.0e-4, scale * 1.0e-12)
    pmax = max(pmin * 1.0e8, scale * 1.0e3)
    exp.(range(log(pmin), log(pmax); length=190))
end

function _refine_pressure(evaluator, pl, pu, rl, ru)
    flower = rl.residual
    best = abs(rl.residual) < abs(ru.residual) ? (pl, rl) : (pu, ru)
    for _ in 1:90
        pm = sqrt(pl * pu)
        rm = evaluator(pm)
        rm === nothing && return nothing
        abs(rm.residual) < abs(best[2].residual) && (best = (pm, rm))
        abs(rm.residual) < 1.0e-10 && return pm, rm
        if signbit(flower) == signbit(rm.residual)
            pl, flower = pm, rm.residual
        else
            pu = pm
        end
        log(pu / pl) < 1.0e-11 && break
    end
    abs(best[2].residual) <= 1.0e-7 ? best : nothing
end

function _find_pressure_solution(evaluator, grid)
    previous_pressure = NaN
    previous_result = nothing
    best = nothing
    for pressure in grid
        result = evaluator(pressure)
        if result === nothing
            previous_result = nothing
            continue
        end
        if best === nothing || abs(result.residual) < abs(best[2].residual)
            best = (pressure, result)
        end
        abs(result.residual) < 1.0e-10 && return pressure, result
        if previous_result !== nothing &&
           signbit(previous_result.residual) != signbit(result.residual)
            refined = _refine_pressure(
                evaluator, previous_pressure, pressure, previous_result, result
            )
            refined !== nothing && return refined
        end
        previous_pressure, previous_result = pressure, result
    end
    best !== nothing && abs(best[2].residual) <= 1.0e-7 ? best : nothing
end

_failed_bubble(n) = (
    P_Pa=NaN,
    y_vapor=fill(NaN, n),
    rho_liquid_mol_m3=NaN,
    rho_vapor_mol_m3=NaN,
    converged=false
)

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, K =
        _validate_base(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    grid = _pressure_grid(T, x, mv, sv)
    isempty(grid) && return _failed_bubble(2)
    active = findall(>(1.0e-12), x)

    if length(active) == 1
        k = active[1]
        evaluator = pressure -> _pure_at_pressure(
            T, pressure, [mv[k]], [sv[k]], [ev[k]]
        )
        solution = _find_pressure_solution(evaluator, grid)
        solution === nothing && return _failed_bubble(2)
        pressure, result = solution
        return (
            P_Pa=pressure,
            y_vapor=copy(x),
            rho_liquid_mol_m3=result.rho_liquid,
            rho_vapor_mol_m3=result.rho_vapor,
            converged=abs(result.residual) <= 1.0e-7 &&
                      result.rho_liquid > result.rho_vapor
        )
    end

    evaluator = pressure -> _bubble_at_pressure(
        T, pressure, x, mv, sv, ev, K
    )
    solution = _find_pressure_solution(evaluator, grid)
    solution === nothing && return _failed_bubble(2)
    pressure, result = solution
    y = result.y ./ sum(result.y)
    converged =
        isfinite(pressure) && pressure > 0 &&
        all(isfinite, y) &&
        abs(sum(y) - 1.0) <= 1.0e-10 &&
        abs(result.residual) <= 1.0e-7 &&
        result.fugacity_residual <= 1.0e-6 &&
        result.rho_liquid > result.rho_vapor

    (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=result.rho_liquid,
        rho_vapor_mol_m3=result.rho_vapor,
        converged=converged
    )
end

end