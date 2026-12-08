module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const MAX_ETA = 0.74045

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

function _vector(name, value, n)
    v = Float64.(collect(value))
    length(v) == n ||
        throw(ArgumentError("$name must contain $n values"))
    all(isfinite, v) ||
        throw(ArgumentError("$name must contain only finite values"))
    return v
end

function _prepare(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xx = Float64.(collect(x))
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("PC-SAFT supports one or two components"))
    all(isfinite, xx) && all(v -> v >= 0, xx) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx

    mm = _vector("m", m, n)
    ss = _vector("sigma_A", sigma, n)
    ee = _vector("epsilon_K", epsilon, n)
    all(v -> v > 0, mm) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0, ss) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0, ee) ||
        throw(ArgumentError("all epsilon/k values must be positive"))

    K = Float64.(kij)
    ndims(K) == 2 && size(K) == (n, n) ||
        throw(ArgumentError("kij must be an $n by $n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij must contain only finite values"))
    maximum(abs.(K .- transpose(K))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(K[i, i]) for i in 1:n) <= 1e-10 ||
        throw(ArgumentError("the diagonal of kij must be zero"))
    for i in 1:n, j in 1:n
        1.0 - K[i, j] > 0 ||
            throw(ArgumentError("kij must give a positive unlike energy"))
    end

    mw = nothing
    if molar_mass !== nothing
        mw = _vector("molar_mass_g_mol", molar_mass, n)
        all(v -> v > 0, mw) ||
            throw(ArgumentError("all molar masses must be positive"))
    end

    return xx, mm, ss, ee, mw, K
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _chain_coefficients(mbar, table)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    return table[:, 1] .+ f1 .* table[:, 2] .+ f2 .* table[:, 3]
end

function _poly_and_derivative(c, eta)
    value = 0.0
    derivative_eta_times_value = 0.0
    power = 1.0

    for j in 0:6
        value += c[j + 1] * power
        derivative_eta_times_value += (j + 1) * c[j + 1] * power
        power *= eta
    end

    return value, derivative_eta_times_value
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho * N_A / 1.0e30

    zeta = zeros(Float64, 4)
    for p in 0:3
        total = 0.0
        for i in 1:ncomp
            total += x[i] * m[i] * d[i]^p
        end
        zeta[p + 1] = (pi / 6.0) * rho_number * total
    end

    z0, z1, z2, z3 = zeta
    eta = z3
    eta > 0 && eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction is outside (0, $MAX_ETA)"))

    om = 1.0 - z3
    logom = log1p(-z3)
    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * logom
    ) / z0

    gii = zeros(Float64, ncomp)
    rhodgii = zeros(Float64, ncomp)
    for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodgii[i] = z3 / om^2 +
                     q * (
                         3.0 * z2 / om^2 +
                         6.0 * z2 * z3 / om^3
                     ) +
                     q^2 * (
                         4.0 * z2^2 / om^3 +
                         6.0 * z2^2 * z3 / om^4
                     )
    end

    mbar = sum(x .* m)
    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    a = _chain_coefficients(mbar, ACOEF)
    b = _chain_coefficients(mbar, BCOEF)
    I1, d_eta_I1 = _poly_and_derivative(a, eta)
    I2, d_eta_I2 = _poly_and_derivative(b, eta)

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (
               20.0 * eta - 27.0 * eta^2 +
               12.0 * eta^3 - 2.0 * eta^4
           ) / ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 + 12.0 * eta^2 -
            48.0 * eta + 40.0
        ) / ((1.0 - eta) * (2.0 - eta))^3
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) *
                      (1.0 - kij[i, j]) / T
        prefactor = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += prefactor * epsilonij_T
        mix2 += prefactor * epsilonij_T^2
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * mbar * C1 * I2 * mix2
    alpha = ahc + adisp

    zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - z3) / (z0 * om^3)

    zhc = mbar * zhs
    for i in 1:ncomp
        zhc -= x[i] * (m[i] - 1.0) * rhodgii[i] / gii[i]
    end

    zdisp = -2.0 * pi * rho_number * d_eta_I1 * mix1 -
            pi * rho_number * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2
    Z = 1.0 + zhc + zdisp

    return (
        alpha=alpha,
        Z=Z,
        eta=eta,
        alpha_hc=ahc,
        alpha_disp=adisp,
        Z_hc=zhc,
        Z_disp=zdisp
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    volume_sum = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * volume_sum)
    return rho_number * 1.0e30 / N_A
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * c.Z
end

function _bisect_density(
    T, target, x, m, sigma, epsilon, kij,
    rho_a, rho_b, f_a
)
    a = rho_a
    b = rho_b
    fa = f_a

    for _ in 1:100
        mid = 0.5 * (a + b)
        fm = _pressure_value(T, mid, x, m, sigma, epsilon, kij) -
             target

        if abs(fm) <= max(1.0e-11 * target, 1.0e-5) ||
           abs(b - a) <= 2.0e-12 * max(mid, 1.0)
            return mid
        end

        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end

    return 0.5 * (a + b)
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    etas = Float64[]
    append!(etas, 10.0 .^ range(-12.0, log10(0.02), length=95))
    append!(etas, range(0.02, MAX_ETA - 5.0e-5, length=245))

    roots = Float64[]
    have_previous = false
    previous_rho = 0.0
    previous_f = 0.0

    for eta in etas
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = try
            _pressure_value(T, rho, x, m, sigma, epsilon, kij) -
            target
        catch
            NaN
        end
        isfinite(f) || continue

        if f == 0.0
            push!(roots, rho)
        elseif have_previous && signbit(f) != signbit(previous_f)
            root = _bisect_density(
                T, target, x, m, sigma, epsilon, kij,
                previous_rho, rho, previous_f
            )
            push!(roots, root)
        end

        previous_rho = rho
        previous_f = f
        have_previous = true
    end

    sort!(roots)
    unique_roots = Float64[]
    for rho in roots
        if isempty(unique_roots) ||
           abs(rho - unique_roots[end]) >
           1.0e-7 * max(rho, unique_roots[end], 1.0)
            push!(unique_roots, rho)
        end
    end

    return unique_roots
end

function _alpha_temperature_derivative(
    T, rho, x, m, sigma, epsilon, kij
)
    h = 1.0e-3 * T
    fmm = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).alpha
    fm = _core(T - h, rho, x, m, sigma, epsilon, kij).alpha
    fp = _core(T + h, rho, x, m, sigma, epsilon, kij).alpha
    fpp = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).alpha
    return (fmm - 8.0fm + 8.0fp - fpp) / (12.0h)
end

function _mu_residual(T, rho, x, m, sigma, epsilon, kij, k)
    h = 2.0e-5

    function total_residual(delta)
        amounts = copy(x)
        amounts[k] += delta
        ntotal = 1.0 + delta
        any(v -> v < 0, amounts) && return NaN
        composition = amounts ./ ntotal
        return ntotal * _core(
            T, rho * ntotal, composition, m, sigma, epsilon, kij
        ).alpha
    end

    if x[k] > 2.1h
        fmm = total_residual(-2.0h)
        fm = total_residual(-h)
        fp = total_residual(h)
        fpp = total_residual(2.0h)
        return (fmm - 8.0fm + 8.0fp - fpp) / (12.0h)
    else
        f0 = total_residual(0.0)
        f1 = total_residual(h)
        f2 = total_residual(2.0h)
        f3 = total_residual(3.0h)
        f4 = total_residual(4.0h)
        return (
            -25.0f0 + 48.0f1 - 36.0f2 +
            16.0f3 - 3.0f4
        ) / (12.0h)
    end
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    core = _core(T, rho, x, m, sigma, epsilon, kij)
    core.Z > 0 ||
        throw(DomainError(core.Z, "fugacity requires positive Z"))

    result = zeros(Float64, length(x))
    for k in eachindex(x)
        result[k] = _mu_residual(
            T, rho, x, m, sigma, epsilon, kij, k
        ) - log(core.Z)
    end

    return result
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    xx, mm, ss, ee, _, K =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be finite and positive"
        ))

    try
        c = _core(T_K, rho_mol_m3, xx, mm, ss, ee, K)
        pressure = rho_mol_m3 * R * T_K * c.Z
        good = isfinite(pressure) && pressure > 0 &&
               isfinite(c.alpha)

        return (
            P_Pa=pressure,
            Z=c.Z,
            Ares_J_mol=R * T_K * c.alpha,
            converged=good
        )
    catch
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end
end

function _select_root(
    T, pressure, roots, phase, x, m, sigma, epsilon, kij
)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if c.Z > 0
            gres = c.alpha + (c.Z - 1.0) - log(c.Z)
            if gres < best_g
                best_g = gres
                best = rho
            end
        end
    end

    return best
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    xx, mm, ss, ee, mw, K = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be stable, vapor, or liquid"
        ))

    roots = _density_roots(T_K, P_Pa, xx, mm, ss, ee, K)
    rho = _select_root(
        T_K, P_Pa, roots, phase_name, xx, mm, ss, ee, K
    )

    if rho === nothing
        return (
            rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xx)),
            phi=fill(NaN, length(xx)),
            converged=false
        )
    end

    try
        c = _core(T_K, rho, xx, mm, ss, ee, K)
        alpha_T = _alpha_temperature_derivative(
            T_K, rho, xx, mm, ss, ee, K
        )
        lnphi = _lnphi(T_K, rho, xx, mm, ss, ee, K)
        Ares = R * T_K * c.alpha
        Hres = R * T_K * (-T_K * alpha_T + c.Z - 1.0)
        Sres = R * (-T_K * alpha_T - c.alpha)
        mass_density = rho * sum(xx .* mw) / 1000.0
        residual = abs(rho * R * T_K * c.Z - P_Pa) / P_Pa
        good = all(isfinite, lnphi) &&
               isfinite(Hres) &&
               isfinite(Sres) &&
               residual < 1.0e-8

        return (
            rho_mol_m3=rho,
            rho_mass_kg_m3=mass_density,
            Z=c.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lnphi,
            phi=exp.(lnphi),
            pressure_residual=residual,
            converged=good
        )
    catch
        return (
            rho_mol_m3=rho,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xx)),
            phi=fill(NaN, length(xx)),
            converged=false
        )
    end
end

function _initial_vapor(x, m, epsilon, T)
    scores = .-(m .* epsilon) ./ T
    shift = maximum(scores)
    weights = x .* exp.(scores .- shift)
    total = sum(weights)
    total > 0 || return copy(x)
    return weights ./ total
end

function _bubble_at_pressure(
    T, pressure, x, m, sigma, epsilon, kij, y_initial
)
    liquid_roots = _density_roots(
        T, pressure, x, m, sigma, epsilon, kij
    )
    isempty(liquid_roots) &&
        return (
            ok=false,
            f=NaN,
            y=copy(y_initial),
            rho_l=NaN,
            rho_v=NaN
        )

    rho_l = last(liquid_roots)
    lnphi_l = try
        _lnphi(T, rho_l, x, m, sigma, epsilon, kij)
    catch
        return (
            ok=false,
            f=NaN,
            y=copy(y_initial),
            rho_l=NaN,
            rho_v=NaN
        )
    end

    y = max.(Float64.(y_initial), 0.0)
    sy = sum(y)
    y = sy > 0 ? y ./ sy : fill(0.5, 2)
    rho_v = NaN
    logS = NaN

    for _ in 1:180
        vapor_roots = _density_roots(
            T, pressure, y, m, sigma, epsilon, kij
        )
        isempty(vapor_roots) &&
            return (
                ok=false,
                f=NaN,
                y=y,
                rho_l=rho_l,
                rho_v=NaN
            )
        rho_v = first(vapor_roots)

        lnphi_v = try
            _lnphi(T, rho_v, y, m, sigma, epsilon, kij)
        catch
            return (
                ok=false,
                f=NaN,
                y=y,
                rho_l=rho_l,
                rho_v=rho_v
            )
        end

        lnK = clamp.(lnphi_l .- lnphi_v, -100.0, 100.0)
        terms = x .* exp.(lnK)
        S = sum(terms)
        isfinite(S) && S > 0 ||
            return (
                ok=false,
                f=NaN,
                y=y,
                rho_l=rho_l,
                rho_v=rho_v
            )

        y_target = terms ./ S
        delta = maximum(abs.(y_target .- y))
        y = 0.45 .* y .+ 0.55 .* y_target
        y ./= sum(y)
        logS = log(S)

        if delta < 2.0e-11
            vapor_roots = _density_roots(
                T, pressure, y, m, sigma, epsilon, kij
            )
            isempty(vapor_roots) &&
                return (
                    ok=false,
                    f=NaN,
                    y=y,
                    rho_l=rho_l,
                    rho_v=NaN
                )

            rho_v = first(vapor_roots)
            lnphi_v = _lnphi(
                T, rho_v, y, m, sigma, epsilon, kij
            )
            lnK = clamp.(lnphi_l .- lnphi_v, -100.0, 100.0)
            terms = x .* exp.(lnK)
            S = sum(terms)
            y = terms ./ S
            logS = log(S)
            distinct = rho_l > 1.001 * rho_v

            return (
                ok=distinct && all(isfinite, y),
                f=logS,
                y=y,
                rho_l=rho_l,
                rho_v=rho_v
            )
        end
    end

    return (
        ok=false,
        f=logS,
        y=y,
        rho_l=rho_l,
        rho_v=rho_v
    )
end

function _refine_validity_boundary(
    T, valid_point, invalid_pressure,
    x, m, sigma, epsilon, kij
)
    valid = valid_point
    invalid_P = invalid_pressure

    for _ in 1:42
        pressure = sqrt(valid.P * invalid_P)
        result = _bubble_at_pressure(
            T, pressure, x, m, sigma, epsilon, kij,
            valid.result.y
        )

        if result.ok
            point = (P=pressure, result=result)
            if valid.result.f > 0.0 && result.f <= 0.0
                return (bracket=(valid, point), last_valid=point)
            end
            valid = point
        else
            invalid_P = pressure
        end

        if abs(log(invalid_P / valid.P)) < 5.0e-11
            break
        end
    end

    return (bracket=nothing, last_valid=valid)
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    x, mm, ss, ee, _, K = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    yseed = _initial_vapor(x, mm, ee, T_K)
    previous = nothing
    fallback = nothing
    bracket = nothing
    boundary_refined = false

    pressures = exp.(range(log(100.0), log(2.0e8), length=54))
    for pressure in pressures
        result = _bubble_at_pressure(
            T_K, pressure, x, mm, ss, ee, K, yseed
        )

        if !result.ok
            if previous !== nothing &&
               previous.result.f > 0.0 &&
               !boundary_refined
                boundary_refined = true
                refined = _refine_validity_boundary(
                    T_K, previous, pressure,
                    x, mm, ss, ee, K
                )
                if refined.bracket !== nothing
                    bracket = refined.bracket
                    break
                end
                previous = refined.last_valid
                yseed = previous.result.y
            end
            continue
        end

        boundary_refined = false
        yseed = result.y

        if previous !== nothing
            if previous.result.f > 0.0 && result.f <= 0.0
                bracket = (previous, (P=pressure, result=result))
                break
            elseif signbit(previous.result.f) != signbit(result.f)
                fallback = (
                    previous,
                    (P=pressure, result=result)
                )
            end
        end

        previous = (P=pressure, result=result)
    end

    bracket === nothing && (bracket = fallback)
    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(yseed),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    lo, hi = bracket
    if lo.result.f < hi.result.f
        lo, hi = hi, lo
    end

    best = abs(lo.result.f) < abs(hi.result.f) ? lo : hi

    for _ in 1:65
        pressure = sqrt(lo.P * hi.P)
        yguess = 0.5 .* (lo.result.y .+ hi.result.y)
        yguess ./= sum(yguess)

        result = _bubble_at_pressure(
            T_K, pressure, x, mm, ss, ee, K, yguess
        )

        if !result.ok
            pressure = exp(
                0.6 * log(lo.P) + 0.4 * log(hi.P)
            )
            result = _bubble_at_pressure(
                T_K, pressure, x, mm, ss, ee, K, yguess
            )
            result.ok || break
        end

        point = (P=pressure, result=result)
        if abs(result.f) < abs(best.result.f)
            best = point
        end

        if result.f > 0.0
            lo = point
        else
            hi = point
        end

        if abs(result.f) < 2.0e-10 &&
           abs(log(hi.P / lo.P)) < 2.0e-9
            best = point
            break
        end
    end

    final_pressure = best.P
    final = _bubble_at_pressure(
        T_K, final_pressure, x, mm, ss, ee, K,
        best.result.y
    )
    if final.ok
        best = (P=final_pressure, result=final)
    end

    good = best.result.ok &&
           abs(best.result.f) < 2.0e-7 &&
           best.result.rho_l > best.result.rho_v &&
           isfinite(best.P)

    return (
        P_Pa=best.P,
        y_vapor=best.result.y ./ sum(best.result.y),
        rho_liquid_mol_m3=best.result.rho_l,
        rho_vapor_mol_m3=best.result.rho_v,
        fugacity_residual=abs(best.result.f),
        converged=good
    )
end

end