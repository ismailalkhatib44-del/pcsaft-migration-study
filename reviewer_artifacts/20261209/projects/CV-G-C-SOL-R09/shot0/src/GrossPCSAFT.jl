module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const N_A_ANGSTROM3 = N_A * 1.0e-30
const ETA_MAX = 0.7404

const A_COEFF = [
     0.91056314451539  -0.30840169182720  -0.09061483509767;
     0.63612814494991   0.18605311591713   0.45278428063920;
     2.68613478913903  -2.50300472586548   0.59627007280101;
   -26.5473624914884   21.4197936296668   -1.72418291311787;
    97.7592087835073  -65.2558853303492   -4.13021125311661;
  -159.591540865600    83.3186804808856   13.7766318697211;
    91.2977740839123  -33.7469229297323   -8.67284703679646
]

const B_COEFF = [
     0.72409469413165   -0.57554980753450    0.09768831158356;
     2.23827918609380    0.69950955214436   -0.25575749816100;
    -4.00258494846342    3.89256733895307   -9.15585615297321;
   -21.0035768148465   -17.2154716477721    20.6420759743972;
    26.8556413626615   192.672264465250    -38.8044300520629;
   206.551338406619   -161.826461648765     93.6267740767137;
  -355.602356121754   -165.207693455561    -29.6669055851473
]

function _normalized_composition(x, n::Int)
    length(x) == n || throw(DimensionMismatch("composition and parameter vectors must have equal length"))
    xv = Float64.(collect(x))
    all(isfinite, xv) || throw(ArgumentError("composition must contain finite values"))
    any(v -> v < 0.0, xv) && throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx
    return xv
end

function _validated_inputs(T, x, m, sigma, epsilon, kij; P=nothing, mass=nothing)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    if P !== nothing
        Pf = Float64(P)
        isfinite(Pf) && Pf > 0.0 || throw(ArgumentError("pressure must be finite and positive"))
    end

    n = length(m)
    n in (1, 2) || throw(ArgumentError("this implementation supports one or two components"))
    length(sigma) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(epsilon) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))

    xv = _normalized_composition(x, n)

    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    massv = nothing
    if mass !== nothing
        length(mass) == n || throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
        massv = Float64.(collect(mass))
        all(isfinite, massv) && all(v -> v > 0.0, massv) ||
            throw(ArgumentError("all molar masses must be finite and positive"))
    end

    return Tf, xv, mv, sv, ev, kv, massv
end

function _polynomial_coefficients(mbar)
    u1 = 1.0 - 1.0 / mbar
    u2 = u1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for i in 1:7
        a[i] = A_COEFF[i, 1] + u1 * A_COEFF[i, 2] + u2 * A_COEFF[i, 3]
        b[i] = B_COEFF[i, 1] + u1 * B_COEFF[i, 2] + u2 * B_COEFF[i, 3]
    end
    return a, b
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    n = length(x)
    rho_number = rho_mol * N_A_ANGSTROM3

    d = Vector{Float64}(undef, n)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    moments = zeros(Float64, 4)
    for i in 1:n
        xm = x[i] * m[i]
        moments[1] += xm
        moments[2] += xm * d[i]
        moments[3] += xm * d[i]^2
        moments[4] += xm * d[i]^3
    end

    mbar = moments[1]
    factor = (pi / 6.0) * rho_number
    eta = factor * moments[4]
    if !(isfinite(eta) && eta > 0.0 && eta < 1.0)
        return (a=NaN, Z=NaN, eta=eta)
    end

    r0 = moments[1] / moments[4]
    r1 = moments[2] / moments[4]
    r2 = moments[3] / moments[4]
    z2 = eta * r2
    one_minus_eta = 1.0 - eta

    ahs = 3.0 * eta * r1 * r2 / (r0 * one_minus_eta) +
          eta * r2^3 / (r0 * one_minus_eta^2) +
          (r2^3 / r0 - 1.0) * log(one_minus_eta)

    gij = Matrix{Float64}(undef, n, n)
    dg_deta = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        dij = d[i] * d[j] / (d[i] + d[j])
        dq = dij * r2
        gij[i, j] = 1.0 / one_minus_eta +
                    3.0 * dq * eta / one_minus_eta^2 +
                    2.0 * (dq * eta)^2 / one_minus_eta^3
        dg_deta[i, j] = 1.0 / one_minus_eta^2 +
                        3.0 * dq * (1.0 + eta) / one_minus_eta^3 +
                        2.0 * dq^2 * eta * (2.0 + eta) / one_minus_eta^4
    end

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    acoef, bcoef = _polynomial_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    eta_power = 1.0
    for q in 0:6
        I1 += acoef[q + 1] * eta_power
        I2 += bcoef[q + 1] * eta_power
        d_eta_I1 += (q + 1.0) * acoef[q + 1] * eta_power
        d_eta_I2 += (q + 1.0) * bcoef[q + 1] * eta_power
        eta_power *= eta
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigma_ij = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_energy = epsilon_ij / T
        order1 += weight * reduced_energy
        order2 += weight * reduced_energy^2
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((one_minus_eta * (2.0 - eta))^2)
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((one_minus_eta * (2.0 - eta))^3)
    )

    adisp = -2.0 * pi * rho_number * I1 * order1 -
            pi * rho_number * mbar * C1 * I2 * order2
    ares = ahc + adisp

    Zhs = mbar * (
        eta / one_minus_eta +
        3.0 * eta * r1 * r2 / (r0 * one_minus_eta^2) +
        eta^2 * r2^3 * (3.0 - eta) / (r0 * one_minus_eta^3)
    )

    Zhc = 0.0
    for i in 1:n
        Zhc += x[i] * (1.0 - m[i]) * eta *
               dg_deta[i, i] / gij[i, i]
    end

    Zdisp = -2.0 * pi * rho_number * d_eta_I1 * order1 -
            pi * rho_number * mbar * order2 *
            (C1 * d_eta_I2 + C2 * eta * I2)

    Z = 1.0 + Zhs + Zhc + Zdisp
    return (a=ares, Z=Z, eta=eta)
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    moment3 = 0.0
    for i in eachindex(x)
        d = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        moment3 += x[i] * m[i] * d^3
    end
    return eta / ((pi / 6.0) * moment3 * N_A_ANGSTROM3)
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return c.Z * rho * R * T
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = vcat(
        exp.(range(log(1.0e-12), log(0.02), length=120)),
        collect(range(0.0201, ETA_MAX, length=440))
    )

    roots_eta = Float64[]
    eta_prev = grid[1]
    f_prev = _pressure_at_eta(eta_prev, T, x, m, sigma, epsilon, kij) - P

    for k in 2:length(grid)
        eta_now = grid[k]
        f_now = _pressure_at_eta(eta_now, T, x, m, sigma, epsilon, kij) - P

        if isfinite(f_prev) && abs(f_prev) <= max(1.0e-7, 1.0e-11 * P)
            push!(roots_eta, eta_prev)
        end

        if isfinite(f_prev) && isfinite(f_now) && signbit(f_prev) != signbit(f_now)
            lo = eta_prev
            hi = eta_now
            flo = f_prev
            for iteration in 1:90
                mid = 0.5 * (lo + hi)
                fm = _pressure_at_eta(mid, T, x, m, sigma, epsilon, kij) - P
                if !isfinite(fm)
                    hi = mid
                    continue
                end
                if abs(fm) <= max(1.0e-7, 1.0e-11 * P)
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
            push!(roots_eta, 0.5 * (lo + hi))
        end

        eta_prev = eta_now
        f_prev = f_now
    end

    if isfinite(f_prev) && abs(f_prev) <= max(1.0e-7, 1.0e-11 * P)
        push!(roots_eta, eta_prev)
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        if isempty(unique_eta) || abs(eta - unique_eta[end]) >
                                1.0e-8 * max(1.0, abs(eta))
            push!(unique_eta, eta)
        end
    end

    return [_rho_from_eta(eta, T, x, m, sigma, epsilon) for eta in unique_eta]
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, 0

    if phase == "vapor"
        return first(roots), length(roots)
    elseif phase == "liquid"
        return last(roots), length(roots)
    end

    best_rho = roots[1]
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(c.a) && isfinite(c.Z) && c.Z > 0.0
            gres = c.a + c.Z - 1.0 - log(c.Z)
            if gres < best_g
                best_g = gres
                best_rho = rho
            end
        end
    end
    return best_rho, length(roots)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _core(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    result = Vector{Float64}(undef, n)
    h = 1.0e-6

    for k in 1:n
        nplus = copy(x)
        nplus[k] += h
        Nplus = 1.0 + h
        xplus = nplus ./ Nplus
        aplus = _core(T, rho * Nplus, xplus, m, sigma, epsilon, kij).a
        Fplus = Nplus * aplus

        if x[k] > 2.0h
            nminus = copy(x)
            nminus[k] -= h
            Nminus = 1.0 - h
            xminus = nminus ./ Nminus
            aminus = _core(T, rho * Nminus, xminus, m, sigma, epsilon, kij).a
            Fminus = Nminus * aminus
            mu_res = (Fplus - Fminus) / (2.0h)
        else
            mu_res = (Fplus - base.a) / h
        end
        result[k] = mu_res - log(base.Z)
    end
    return result
end

function _phase_data(T, P, x, m, sigma, epsilon, kij, phase)
    rho, nroots = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    if !isfinite(rho)
        return nothing
    end
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(c.a) && isfinite(c.Z) && c.Z > 0.0)
        return nothing
    end
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    all(isfinite, lp) || return nothing
    return (rho=rho, a=c.a, Z=c.Z, eta=c.eta, lnphi=lp, nroots=nroots)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    T, xv, mv, sv, ev, kv, _ =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, xv, mv, sv, ev, kv)
    P = c.Z * rho * R * T
    ok = isfinite(P) && isfinite(c.Z) && isfinite(c.a) &&
         c.eta > 0.0 && c.eta <= ETA_MAX

    return (
        P_Pa=P,
        Z=c.Z,
        Ares_J_mol=R * T * c.a,
        converged=ok
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, kv, masses =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                          P=P_Pa, mass=molar_mass_g_mol)
    P = Float64(P_Pa)
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    data = _phase_data(T, P, xv, mv, sv, ev, kv, phase_name)
    if data === nothing
        return (
            rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)),
            phi=fill(NaN, length(xv)),
            converged=false
        )
    end

    rho = data.rho
    dT = max(1.0e-4, 1.0e-4 * T)
    ap = _core(T + dT, rho, xv, mv, sv, ev, kv).a
    am = _core(T - dT, rho, xv, mv, sv, ev, kv).a
    da_dT = (ap - am) / (2.0 * dT)

    Ares = R * T * data.a
    Hres = R * T * (-T * da_dT + data.Z - 1.0)
    Sres = R * (-T * da_dT - data.a + log(data.Z))
    mean_mass_kg_mol = sum(xv .* masses) * 1.0e-3
    phi = [exp(clamp(v, -700.0, 700.0)) for v in data.lnphi]

    ok = all(isfinite, (rho, data.Z, Ares, Hres, Sres)) &&
         data.eta <= ETA_MAX

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * mean_mass_kg_mol,
        Z=data.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=data.lnphi,
        phi=phi,
        converged=ok
    )
end

function _bubble_residual(T, P, x, y0, m, sigma, epsilon, kij)
    liquid = _phase_data(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = copy(y0)
    y ./= sum(y)
    residual = NaN
    vapor = nothing

    for iteration in 1:80
        vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing

        delta = liquid.lnphi .- vapor.lnphi
        shift = maximum(delta)
        weights = x .* exp.(clamp.(delta .- shift, -700.0, 700.0))
        sw = sum(weights)
        isfinite(sw) && sw > 0.0 || return nothing

        ynew = weights ./ sw
        logS = shift + log(sw)
        residual = logS

        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
            vapor === nothing && return nothing
            delta = liquid.lnphi .- vapor.lnphi
            shift = maximum(delta)
            residual = shift + log(sum(x .* exp.(clamp.(delta .- shift, -700.0, 700.0))))
            if liquid.rho <= 1.02 * vapor.rho
                return nothing
            end
            return (
                residual=residual,
                y=y,
                rho_liquid=liquid.rho,
                rho_vapor=vapor.rho
            )
        end

        y .= 0.35 .* y .+ 0.65 .* ynew
        y ./= sum(y)
    end
    return nothing
end

function _bubble_failure(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, kv, _ =
        _validated_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                          mass=molar_mass_g_mol)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    if x[1] <= 0.0 || x[2] <= 0.0
        return _bubble_failure(x)
    end

    sigma_scale = sum(x .* sv)
    Pscale = R * T / (N_A_ANGSTROM3 * sigma_scale^3)
    Pmin = max(1.0e-6, Pscale * 1.0e-10)
    Pmax = min(1.0e12, max(1.0e8, 30.0 * Pscale))

    previous = nothing
    bracket = nothing
    best = nothing
    yguess = copy(x)

    for lp in range(log(Pmin), log(Pmax), length=58)
        P = exp(lp)
        current = _bubble_residual(T, P, x, yguess, mv, sv, ev, kv)
        if current === nothing
            previous = nothing
            yguess = copy(x)
            continue
        end

        yguess = current.y
        if best === nothing || abs(current.residual) < abs(best.result.residual)
            best = (P=P, result=current)
        end
        if abs(current.residual) < 1.0e-9
            return (
                P_Pa=P,
                y_vapor=current.y,
                rho_liquid_mol_m3=current.rho_liquid,
                rho_vapor_mol_m3=current.rho_vapor,
                converged=true
            )
        end
        if previous !== nothing &&
           signbit(previous.result.residual) != signbit(current.residual)
            bracket = (lo=previous, hi=(P=P, result=current))
            break
        end
        previous = (P=P, result=current)
    end

    if bracket === nothing
        if best !== nothing && abs(best.result.residual) < 1.0e-7
            return (
                P_Pa=best.P,
                y_vapor=best.result.y,
                rho_liquid_mol_m3=best.result.rho_liquid,
                rho_vapor_mol_m3=best.result.rho_vapor,
                converged=true
            )
        end
        return _bubble_failure(x)
    end

    lo = bracket.lo
    hi = bracket.hi
    final = abs(lo.result.residual) < abs(hi.result.residual) ? lo : hi

    for iteration in 1:70
        Pmid = sqrt(lo.P * hi.P)
        ymid = 0.5 .* (lo.result.y .+ hi.result.y)
        ymid ./= sum(ymid)
        midresult = _bubble_residual(T, Pmid, x, ymid, mv, sv, ev, kv)
        if midresult === nothing
            midresult = _bubble_residual(T, Pmid, x, x, mv, sv, ev, kv)
            midresult === nothing && return _bubble_failure(x)
        end

        mid = (P=Pmid, result=midresult)
        final = mid
        if abs(midresult.residual) < 1.0e-9 ||
           abs(log(hi.P / lo.P)) < 1.0e-10
            break
        end

        if signbit(midresult.residual) == signbit(lo.result.residual)
            lo = mid
        else
            hi = mid
        end
    end

    converged = abs(final.result.residual) < 2.0e-7 &&
                final.result.rho_liquid > 1.02 * final.result.rho_vapor
    return (
        P_Pa=final.P,
        y_vapor=final.result.y ./ sum(final.result.y),
        rho_liquid_mol_m3=final.result.rho_liquid,
        rho_vapor_mol_m3=final.result.rho_vapor,
        converged=converged
    )
end

end