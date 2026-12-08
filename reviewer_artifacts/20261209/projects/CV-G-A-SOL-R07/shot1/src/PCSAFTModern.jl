module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const MAX_ETA = 0.7404

const ACOEF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEF = [
     0.72409469413165    -0.57554980753450     0.09768831158356
     2.23827918609380     0.69950955214436    -0.25575749816100
    -4.00258494846342     3.89256733895307    -9.15585615297321
   -21.0035768148465    -17.2154716477721     20.6420759743972
    26.8556413626615    192.672264465249     -38.8044300520629
   206.551338406619    -161.826461648765      93.6267740770146
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _normalize_composition(x, n)
    length(x) == n ||
        throw(ArgumentError("composition length must equal the number of components"))
    xv = Float64.(x)
    all(isfinite, xv) ||
        throw(ArgumentError("composition must contain finite values"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition cannot contain negative values"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx
    return xv
end

function _validate_inputs(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    n = length(m)
    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(sigma) == n ||
        throw(ArgumentError("sigma_A length does not match m"))
    length(epsilon) == n ||
        throw(ArgumentError("epsilon_K length does not match m"))

    mv = Float64.(m)
    sv = Float64.(sigma)
    ev = Float64.(epsilon)
    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kv = Float64.(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    xv = _normalize_composition(x, n)
    return xv, mv, sv, ev, kv
end

function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    moments = ntuple(
        q -> sum(x[i] * m[i] * d[i]^(q - 1) for i in 1:n),
        4
    )
    mbar = moments[1]
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    ac = ACOEF[:, 1] .+ q1 .* ACOEF[:, 2] .+ q2 .* ACOEF[:, 3]
    bc = BCOEF[:, 1] .+ q1 .* BCOEF[:, 2] .+ q2 .* BCOEF[:, 3]

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        base = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += base * reduced_energy
        order2 += base * reduced_energy^2
    end

    eta_per_number_density = (pi / 6.0) * moments[4]
    return (
        ; T, x, m, sigma, epsilon, kij, d, dij, moments, mbar,
        ac, bc, order1, order2, eta_per_number_density
    )
end

function _integrals(ctx, eta)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    p = 1.0
    for j in 0:6
        I1 += ctx.ac[j + 1] * p
        I2 += ctx.bc[j + 1] * p
        d_eta_I1 += (j + 1) * ctx.ac[j + 1] * p
        d_eta_I2 += (j + 1) * ctx.bc[j + 1] * p
        p *= eta
    end
    return I1, I2, d_eta_I1, d_eta_I2
end

function _c1_c2(mbar, eta)
    om = 1.0 - eta
    q = om * (2.0 - eta)
    denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        q^2
    c1 = inv(denominator)
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / q^3
    )
    return c1, c2
end

function _ares_z(ctx, rho_mol_m3)
    rho_mol_m3 >= 0.0 ||
        throw(ArgumentError("molar density cannot be negative"))
    rho_num = rho_mol_m3 * NUMBER_DENSITY_FACTOR
    eta = ctx.eta_per_number_density * rho_num

    if rho_mol_m3 == 0.0
        return 0.0, 1.0, eta
    end
    eta < MAX_ETA || return NaN, NaN, eta

    zeta0 = (pi / 6.0) * rho_num * ctx.moments[1]
    zeta1 = (pi / 6.0) * rho_num * ctx.moments[2]
    zeta2 = (pi / 6.0) * rho_num * ctx.moments[3]
    zeta3 = eta
    om = 1.0 - eta

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (zeta3 * om^2) +
        (zeta2^3 / zeta3^2 - zeta0) * log(om)
    ) / zeta0

    n = length(ctx.x)
    gij = Matrix{Float64}(undef, n, n)
    dg_deta = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        q = ctx.dij[i, j] * zeta2
        gij[i, j] =
            1.0 / om +
            3.0 * q / om^2 +
            2.0 * q^2 / om^3
        dg_deta[i, j] =
            1.0 / om^2 +
            3.0 * ctx.dij[i, j] * zeta2 * (1.0 + eta) /
            (eta * om^3) +
            (ctx.dij[i, j] * zeta2 / om^2)^2 *
            (4.0 + 2.0 * eta) / eta
    end

    ahc = ctx.mbar * ahs
    for i in 1:n
        ahc -= ctx.x[i] * (ctx.m[i] - 1.0) * log(gij[i, i])
    end

    I1, I2, d_eta_I1, d_eta_I2 = _integrals(ctx, eta)
    c1, c2 = _c1_c2(ctx.mbar, eta)
    adisp =
        -2.0 * pi * rho_num * I1 * ctx.order1 -
        pi * rho_num * ctx.mbar * c1 * I2 * ctx.order2
    ares = ahc + adisp

    zhs = ctx.mbar * (
        eta / om +
        3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
        zeta2^3 * (3.0 - eta) / (zeta0 * om^3)
    )

    zhc = 0.0
    for i in 1:n
        zhc +=
            ctx.x[i] * (1.0 - ctx.m[i]) *
            eta * dg_deta[i, i] / gij[i, i]
    end

    zdisp =
        -2.0 * pi * rho_num * d_eta_I1 * ctx.order1 -
        pi * rho_num * ctx.order2 * ctx.mbar *
        (c2 * I2 * eta + c1 * d_eta_I2)

    Z = 1.0 + zhs + zhc + zdisp
    return ares, Z, eta
end

function _pressure_from_context(ctx, rho_mol_m3)
    ares, Z, eta = _ares_z(ctx, rho_mol_m3)
    P = Z * rho_mol_m3 * R * ctx.T
    return P, Z, ares, eta
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    isfinite(rho_mol_m3) && rho_mol_m3 >= 0.0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be finite and nonnegative"
        ))
    xv, mv, sv, ev, kv =
        _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    ctx = _context(Float64(T_K), xv, mv, sv, ev, kv)
    P, Z, ares, eta =
        _pressure_from_context(ctx, Float64(rho_mol_m3))
    ok =
        isfinite(P) && isfinite(Z) && isfinite(ares) &&
        eta < MAX_ETA
    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = R * T_K * ares,
        converged = ok
    )
end

function _density_roots(ctx, target_P)
    eta_values = vcat(
        10.0 .^ collect(range(-12.0, -3.0; length = 180)),
        collect(range(0.00101, MAX_ETA; length = 900))
    )

    function residual_eta(eta)
        rho =
            eta /
            (ctx.eta_per_number_density * NUMBER_DENSITY_FACTOR)
        P, _, _, _ = _pressure_from_context(ctx, rho)
        return P - target_P
    end

    roots = Float64[]
    ea = eta_values[1]
    fa = residual_eta(ea)

    for k in 2:length(eta_values)
        eb = eta_values[k]
        fb = residual_eta(eb)
        if isfinite(fa) && isfinite(fb) &&
           (fa == 0.0 || fb == 0.0 || signbit(fa) != signbit(fb))
            lo, hi = ea, eb
            flo, fhi = fa, fb
            if flo == 0.0
                root = lo
            elseif fhi == 0.0
                root = hi
            else
                for _ in 1:90
                    mid = 0.5 * (lo + hi)
                    fm = residual_eta(mid)
                    if !isfinite(fm)
                        hi = mid
                        continue
                    end
                    if signbit(fm) == signbit(flo)
                        lo, flo = mid, fm
                    else
                        hi, fhi = mid, fm
                    end
                    if hi - lo <= 2.0e-13 * max(1.0, mid)
                        break
                    end
                end
                root = 0.5 * (lo + hi)
            end
            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-8
                push!(roots, root)
            end
        end
        ea, fa = eb, fb
    end

    return roots
end

function _select_density(ctx, P, phase)
    roots = _density_roots(ctx, P)
    isempty(roots) && return NaN, false, 0

    densities =
        roots ./
        (ctx.eta_per_number_density * NUMBER_DENSITY_FACTOR)
    if phase == "vapor"
        index = 1
    elseif phase == "liquid"
        index = length(densities)
    else
        best = Inf
        index = 1
        for i in eachindex(densities)
            _, Z, ares, _ =
                _pressure_from_context(ctx, densities[i])
            if isfinite(Z) && Z > 0.0
                gres = ares + Z - 1.0 - log(Z)
                if gres < best
                    best = gres
                    index = i
                end
            end
        end
    end

    rho = densities[index]
    Pcalc, _, _, _ = _pressure_from_context(ctx, rho)
    ok =
        isfinite(rho) && rho > 0.0 &&
        abs(Pcalc - P) <= max(1.0e-7 * P, 1.0e-3)
    return rho, ok, length(densities)
end

function _ares_for_amounts(
    T, rho_base, amounts, m, sigma, epsilon, kij
)
    total = sum(amounts)
    total > 0.0 || return NaN
    all(v -> v >= 0.0, amounts) || return NaN
    x = amounts ./ total
    rho = rho_base * total
    ctx = _context(T, x, m, sigma, epsilon, kij)
    ares, _, _ = _ares_z(ctx, rho)
    return total * ares
end

function _lnphi(ctx, rho, Z)
    ncomp = length(ctx.x)
    result = Vector{Float64}(undef, ncomp)
    base_amounts = copy(ctx.x)
    F0 = _ares_for_amounts(
        ctx.T,
        rho,
        base_amounts,
        ctx.m,
        ctx.sigma,
        ctx.epsilon,
        ctx.kij
    )

    for k in 1:ncomp
        h = 1.0e-6 * (1.0 + abs(base_amounts[k]))
        if base_amounts[k] > 2.0h
            np = copy(base_amounts)
            nm = copy(base_amounts)
            np[k] += h
            nm[k] -= h
            Fp = _ares_for_amounts(
                ctx.T,
                rho,
                np,
                ctx.m,
                ctx.sigma,
                ctx.epsilon,
                ctx.kij
            )
            Fm = _ares_for_amounts(
                ctx.T,
                rho,
                nm,
                ctx.m,
                ctx.sigma,
                ctx.epsilon,
                ctx.kij
            )
            mu_res_RT = (Fp - Fm) / (2.0h)
        else
            np = copy(base_amounts)
            np[k] += h
            Fp = _ares_for_amounts(
                ctx.T,
                rho,
                np,
                ctx.m,
                ctx.sigma,
                ctx.epsilon,
                ctx.kij
            )
            mu_res_RT = (Fp - F0) / h
        end
        result[k] = mu_res_RT - log(Z)
    end
    return result
end

function _temperature_derivative(ctx, rho)
    h = max(1.0e-4 * ctx.T, 1.0e-4)
    Tp = ctx.T + h
    Tm = max(ctx.T - h, 0.5 * ctx.T)
    cp = _context(
        Tp, ctx.x, ctx.m, ctx.sigma, ctx.epsilon, ctx.kij
    )
    cm = _context(
        Tm, ctx.x, ctx.m, ctx.sigma, ctx.epsilon, ctx.kij
    )
    ap, _, _ = _ares_z(cp, rho)
    am, _, _ = _ares_z(cm, rho)
    return (ap - am) / (Tp - Tm)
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
    isfinite(P_Pa) && P_Pa > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    xv, mv, sv, ev, kv =
        _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    length(molar_mass_g_mol) == length(mv) ||
        throw(ArgumentError(
            "molar_mass_g_mol length does not match m"
        ))
    molecular_weights = Float64.(molar_mass_g_mol)
    all(v -> isfinite(v) && v > 0.0, molecular_weights) ||
        throw(ArgumentError(
            "all molar masses must be finite and positive"
        ))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    ctx = _context(Float64(T_K), xv, mv, sv, ev, kv)
    rho, density_ok, root_count =
        _select_density(ctx, Float64(P_Pa), phase_name)

    if !density_ok
        nanphi = fill(NaN, length(xv))
        return (
            rho_mol_m3 = rho,
            rho_mass_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            phi = nanphi,
            lnphi = nanphi,
            converged = false
        )
    end

    Pcalc, Z, ares, _ = _pressure_from_context(ctx, rho)
    if !(isfinite(Z) && Z > 0.0 && isfinite(ares))
        nanphi = fill(NaN, length(xv))
        return (
            rho_mol_m3 = rho,
            rho_mass_kg_m3 = NaN,
            Z = Z,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            phi = nanphi,
            lnphi = nanphi,
            converged = false
        )
    end

    da_dT = _temperature_derivative(ctx, rho)
    hres_RT = -T_K * da_dT + Z - 1.0

    # The contract's residual entropy observable follows the supplied
    # fixed-density Helmholtz convention:
    # Sres/R = -T*(d(ares/RT)/dT)_rho,x - ares/RT.
    sres_R = -T_K * da_dT - ares

    lnphi = _lnphi(ctx, rho, Z)
    phi = exp.(lnphi)
    mass_density =
        rho * sum(xv .* molecular_weights) / 1000.0

    ok =
        density_ok && root_count >= 1 &&
        abs(Pcalc - P_Pa) <= max(1.0e-7 * P_Pa, 1.0e-3) &&
        isfinite(da_dT) && all(isfinite, phi)

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = mass_density,
        Z = Z,
        Ares_J_mol = R * T_K * ares,
        Hres_J_mol = R * T_K * hres_RT,
        Sres_J_mol_K = R * sres_R,
        phi = phi,
        lnphi = lnphi,
        converged = ok
    )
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
    xv, mv, sv, ev, kv =
        _validate_inputs(
            T_K, x_liquid, m, sigma_A, epsilon_K, kij
        )
    length(xv) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))
    length(molar_mass_g_mol) == 2 ||
        throw(ArgumentError(
            "molar_mass_g_mol must contain two values"
        ))
    mw = Float64.(molar_mass_g_mol)
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError(
            "all molar masses must be finite and positive"
        ))

    P = 1.0e5
    y = copy(xv)
    if y[1] == 0.0
        y .= (0.0, 1.0)
    elseif y[2] == 0.0
        y .= (1.0, 0.0)
    end

    last_liquid_rho = NaN
    last_vapor_rho = NaN
    converged = false

    for _ in 1:100
        liquid = evaluate_state(
            T_K, P, xv, mv, sv, ev, mw, kv, "liquid"
        )
        vapor = evaluate_state(
            T_K, P, y, mv, sv, ev, mw, kv, "vapor"
        )
        if !(liquid.converged && vapor.converged)
            P = max(1.0e3, 0.5 * P)
            continue
        end

        last_liquid_rho = liquid.rho_mol_m3
        last_vapor_rho = vapor.rho_mol_m3
        distinct =
            last_liquid_rho >
            last_vapor_rho * (1.0 + 1.0e-5)

        K = liquid.phi ./ vapor.phi
        terms = xv .* K
        S = sum(terms)
        if !(isfinite(S) && S > 0.0 && all(isfinite, K))
            break
        end

        target_y = terms ./ S
        dy = maximum(abs.(target_y .- y))
        logS = log(S)
        fugacity_error = maximum(abs.(
            log.(max.(xv, 1.0e-300)) .+
            liquid.lnphi .-
            log.(max.(target_y, 1.0e-300)) .-
            vapor.lnphi
        ))

        if distinct &&
           abs(logS) < 2.0e-9 &&
           dy < 2.0e-9 &&
           fugacity_error < 2.0e-7
            y = target_y
            converged = true
            break
        end

        y .= 0.3 .* y .+ 0.7 .* target_y
        y ./= sum(y)
        P *= exp(clamp(0.7 * logS, -1.0, 1.0))
        P = clamp(P, 1.0e2, 1.0e9)
    end

    if converged
        liquid = evaluate_state(
            T_K, P, xv, mv, sv, ev, mw, kv, "liquid"
        )
        vapor = evaluate_state(
            T_K, P, y, mv, sv, ev, mw, kv, "vapor"
        )
        last_liquid_rho = liquid.rho_mol_m3
        last_vapor_rho = vapor.rho_mol_m3

        for _ in 1:12
            K = liquid.phi ./ vapor.phi
            S = sum(xv .* K)
            ynew = xv .* K ./ S
            if abs(log(S)) < 2.0e-11 &&
               maximum(abs.(ynew .- y)) < 2.0e-11
                y = ynew
                break
            end
            P *= S
            y = ynew
            liquid = evaluate_state(
                T_K, P, xv, mv, sv, ev, mw, kv, "liquid"
            )
            vapor = evaluate_state(
                T_K, P, y, mv, sv, ev, mw, kv, "vapor"
            )
            if !(liquid.converged && vapor.converged)
                converged = false
                break
            end
            last_liquid_rho = liquid.rho_mol_m3
            last_vapor_rho = vapor.rho_mol_m3
        end
    end

    y ./= sum(y)
    distinct =
        isfinite(last_liquid_rho) &&
        isfinite(last_vapor_rho) &&
        last_liquid_rho >
        last_vapor_rho * (1.0 + 1.0e-5)
    converged &= distinct && isfinite(P) && P > 0.0

    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = last_liquid_rho,
        rho_vapor_mol_m3 = last_vapor_rho,
        converged = converged
    )
end

end