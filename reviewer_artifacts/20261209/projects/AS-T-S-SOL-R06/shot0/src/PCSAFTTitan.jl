module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74048

# Gross and Sadowski (2001), Table 1. Rows correspond to the
# a0/a1/a2 and b0/b1/b2 chain-length contributions.
const A0 = [
     0.9105631445,
     0.6361281449,
     2.6861347891,
   -26.547362491,
    97.759208784,
  -159.59154087,
    91.297774084
]
const A1 = [
    -0.3084016918,
     0.1860531159,
    -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930
]
const A2 = [
    -0.0906148351,
     0.4527842806,
     0.5962700728,
    -1.7241829131,
    -4.1302112531,
    13.776631870,
    -8.6728470368
]
const B0 = [
     0.7240946941,
     2.2382791861,
    -4.0025849485,
   -21.003576815,
    26.855641363,
   206.55133841,
  -355.60235612
]
const B1 = [
    -0.5755498075,
     0.6995095521,
     3.8925673390,
   -17.215471648,
   192.67226447,
  -161.82646165,
  -165.20769346
]
const B2 = [
     0.0976883116,
    -0.2557574982,
    -9.1558561530,
    20.642075974,
   -38.804430052,
    93.626774077,
   -29.666905585
]

function _validate_basic(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(m) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sigma_A) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(epsilon_K) == n ||
        throw(DimensionMismatch("epsilon_K has the wrong length"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    kk = Matrix{Float64}(kij)

    all(isfinite, xx) || throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition has zero total"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ee) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))
    all(isfinite, kk) || throw(ArgumentError("kij contains a nonfinite value"))

    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            kk[i, j] = 0.5 * (kk[i, j] + kk[j, i])
            kk[j, i] = kk[i, j]
        end
    end

    return T, xx, mm, ss, ee, kk
end

function _validate_molar_mass(molar_mass_g_mol, n)
    length(molar_mass_g_mol) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    mw = Float64.(collect(molar_mass_g_mol))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mw
end

"""
Evaluate the non-associating PC-SAFT Helmholtz energy and pressure at a
specified molar density. `rho_mol_m3` is molecular molar density in mol/m^3.
"""
function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    ncomp = length(x)
    rhoN = rho_mol_m3 * N_A * 1.0e-30  # molecules / angstrom^3

    d = similar(sigma)
    for i in 1:ncomp
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    S0 = 0.0
    S1 = 0.0
    S2 = 0.0
    S3 = 0.0
    mbar = 0.0
    for i in 1:ncomp
        xm = x[i] * m[i]
        mbar += xm
        S0 += xm
        S1 += xm * d[i]
        S2 += xm * d[i]^2
        S3 += xm * d[i]^3
    end

    q = pi * rhoN / 6.0
    z0 = q * S0
    z1 = q * S1
    z2 = q * S2
    eta = q * S3
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is at or above closest packing"))

    om = 1.0 - eta

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    for i in 1:ncomp
        hdi = 0.5 * d[i]
        gii[i] = 1.0 / om +
                 hdi * 3.0 * z2 / om^2 +
                 hdi^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   hdi * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                   hdi^2 * (4.0 * z2^2 / om^3 +
                            6.0 * z2^2 * eta / om^4)
    end

    Zhc = mbar * Zhs
    for i in 1:ncomp
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    f1 = (8.0 * eta - 2.0 * eta^2) / om^4
    f2 = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) / (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    ai = zeros(7)
    bi = zeros(7)
    chain1 = (mbar - 1.0) / mbar
    chain2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    for k in 1:7
        ai[k] = A0[k] + chain1 * A1[k] + chain2 * A2[k]
        bi[k] = B0[k] + chain1 * B1[k] + chain2 * B2[k]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for k in 1:7
        p = k - 1
        ep = eta^p
        I1 += ai[k] * ep
        I2 += bi[k] * ep
        detaI1 += ai[k] * k * ep
        detaI2 += bi[k] * k * ep
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    M1 = 0.0
    M2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        M1 += weight * epsilonij / T
        M2 += weight * (epsilonij / T)^2
    end

    Zdisp = -2.0 * pi * rhoN * detaI1 * M1 -
            pi * rhoN * mbar *
            (C1 * detaI2 + C2 * eta * I2) * M2
    Z = 1.0 + Zhc + Zdisp

    # Algebraically rearranged BMCSL expression. This form avoids the
    # severe low-density cancellation of the literal A.6 expression.
    ahs = 3.0 * q * S1 * S2 / (S0 * om) +
          q * S2^3 / (S0 * S3 * om^2) +
          (S2^3 / S3^2 - S0) / S0 * log1p(-eta)

    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rhoN * I1 * M1 -
            pi * rhoN * mbar * C1 * I2 * M2
    ares = ahc + adisp

    P = rho_mol_m3 * R * T * Z
    return (; P_Pa=P, Z=Z, ares=ares, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    dsum = 0.0
    for i in eachindex(x)
        di = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        dsum += x[i] * m[i] * di^3
    end
    rhoN = 6.0 * eta / (pi * dsum)
    return rhoN * 1.0e30 / N_A
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    return _core(T, rho, x, m, sigma, epsilon, kij).P_Pa
end

function _roots_at_pressure(T, P, x, m, sigma, epsilon, kij)
    # A logarithmic grid resolves the ideal-gas root while retaining ample
    # resolution around liquid and spinodal roots.
    grid = exp.(range(log(1.0e-13), log(ETA_MAX * (1.0 - 1.0e-8)), length=600))
    roots = Float64[]

    ea = grid[1]
    fa = _pressure_at_eta(T, ea, x, m, sigma, epsilon, kij) - P

    for index in 2:length(grid)
        eb = grid[index]
        fb = _pressure_at_eta(T, eb, x, m, sigma, epsilon, kij) - P

        if fa == 0.0
            push!(roots, ea)
        elseif isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)
            lo = ea
            hi = eb
            flo = fa
            for iteration in 1:100
                mid = 0.5 * (lo + hi)
                fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - P
                if abs(fm) <= 1.0e-11 * max(P, 1.0) ||
                   hi - lo <= 2.0e-13 * max(mid, 1.0e-12)
                    lo = mid
                    hi = mid
                    break
                elseif signbit(flo) != signbit(fm)
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, 0.5 * (lo + hi))
        end

        ea = eb
        fa = fb
    end

    sort!(roots)
    unique_roots = Float64[]
    for value in roots
        if isempty(unique_roots) ||
           abs(value - unique_roots[end]) > 1.0e-8 * max(value, 1.0e-10)
            push!(unique_roots, value)
        end
    end
    return unique_roots
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots_at_pressure(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        best_g = Inf
        eta = first(roots)
        for candidate in roots
            rho = _rho_from_eta(T, candidate, x, m, sigma, epsilon)
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            c.Z > 0.0 || continue
            gres_RT = c.ares + c.Z - 1.0 - log(c.Z)
            if gres_RT < best_g
                best_g = gres_RT
                eta = candidate
            end
        end
    end

    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    return rho, _core(T, rho, x, m, sigma, epsilon, kij), length(roots)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    V = 1.0 / rho
    nvec = copy(x)
    F0 = _core(T, rho, x, m, sigma, epsilon, kij).ares
    result = zeros(ncomp)

    function total_reduced_ares(ntrial)
        nt = sum(ntrial)
        xt = ntrial ./ nt
        rhot = nt / V
        return nt * _core(T, rhot, xt, m, sigma, epsilon, kij).ares
    end

    for k in 1:ncomp
        h = 1.0e-6
        if nvec[k] > 2.0 * h
            np = copy(nvec)
            nm = copy(nvec)
            np[k] += h
            nm[k] -= h
            mu_res_RT = (total_reduced_ares(np) -
                         total_reduced_ares(nm)) / (2.0 * h)
        else
            np = copy(nvec)
            npp = copy(nvec)
            np[k] += h
            npp[k] += 2.0 * h
            mu_res_RT = (-3.0 * F0 +
                         4.0 * total_reduced_ares(np) -
                         total_reduced_ares(npp)) / (2.0 * h)
        end
        result[k] = mu_res_RT - log(Z)
    end
    return result
end

function _failed_state(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=nanvec,
        phi=copy(nanvec),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. SI units are used
except for `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk =
        _validate_basic(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    try
        c = _core(T, rho, xx, mm, ss, ee, kk)
        return (
            P_Pa=c.P_Pa,
            Z=c.Z,
            Ares_J_mol=R * T * c.ares,
            converged=isfinite(c.P_Pa) && isfinite(c.Z) && c.Z > 0.0
        )
    catch error
        if error isa DomainError
            return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
        end
        rethrow()
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Density is returned in mol/m^3; the additional
mass-density field is in kg/m^3.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk =
        _validate_basic(T_K, x, m, sigma_A, epsilon_K, kij)
    mw = _validate_molar_mass(molar_mass_g_mol, length(xx))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    selected = try
        _select_root(T, P, xx, mm, ss, ee, kk, ph)
    catch error
        if error isa DomainError
            nothing
        else
            rethrow()
        end
    end
    selected === nothing && return _failed_state(length(xx))

    rho, c, root_count = selected
    if !(isfinite(rho) && rho > 0.0 && isfinite(c.Z) && c.Z > 0.0)
        return _failed_state(length(xx))
    end

    dt = max(1.0e-4 * T, 1.0e-3)
    cm = _core(T - dt, rho, xx, mm, ss, ee, kk)
    cp = _core(T + dt, rho, xx, mm, ss, ee, kk)
    da_dT = (cp.ares - cm.ares) / (2.0 * dt)

    Ares = R * T * c.ares
    Hres = R * T * (-T * da_dT + c.Z - 1.0)
    # Residual entropy follows directly from Ares(T,V):
    # Sres/R = -ares - T*(d ares/dT)_rho,x.
    Sres = R * (-c.ares - T * da_dT)

    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk, c.Z)
    mass_density = rho * sum(xx .* mw) / 1000.0

    good = isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
           all(isfinite, lnphi)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=good,
        root_count=root_count
    )
end

function _normalize_logs(logvalues)
    shift = maximum(logvalues)
    weights = exp.(logvalues .- shift)
    return weights ./ sum(weights)
end

function _bubble_residual(T, P, x, m, sigma, epsilon, mw, kij, ystart)
    liquid = evaluate_state(T, P, x, m, sigma, epsilon, mw, kij, "liquid")
    liquid.converged || return nothing

    y = copy(ystart)
    vapor = nothing
    inner_converged = false

    for iteration in 1:50
        vapor = evaluate_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
        vapor.converged || return nothing

        logy_target = log.(x) .+ liquid.lnphi .- vapor.lnphi
        target = _normalize_logs(logy_target)
        ynew = 0.45 .* y .+ 0.55 .* target
        ynew ./= sum(ynew)

        if maximum(abs.(ynew .- y)) < 2.0e-10
            y = ynew
            inner_converged = true
            break
        end
        y = ynew
    end

    vapor = evaluate_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
    vapor.converged || return nothing

    # Above the mixture critical region the phase-labelled roots collapse to
    # the same state. Such a state is not a binary bubble point.
    distinct = liquid.rho_mol_m3 > 1.002 * vapor.rho_mol_m3
    distinct || return nothing

    logKx = log.(x) .+ liquid.lnphi .- vapor.lnphi
    shift = maximum(logKx)
    logS = shift + log(sum(exp.(logKx .- shift)))

    return (
        residual=logS,
        y=y,
        liquid=liquid,
        vapor=vapor,
        inner_converged=inner_converged
    )
end

function _failed_bubble(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities. The returned pressure is in Pa and densities are in mol/m^3.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, kk =
        _validate_basic(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble composition must contain both components"))
    mw = _validate_molar_mass(molar_mass_g_mol, 2)

    # A volatility-informed but parameter-general initial vapor estimate.
    logguess = log.(x) .- ee ./ T
    ycarry = _normalize_logs(logguess)

    pressures = exp.(range(log(0.1), log(2.0e8), length=72))
    previous = nothing
    bracket = nothing
    best = nothing
    best_abs = Inf

    for P in pressures
        result = _bubble_residual(T, P, x, mm, ss, ee, mw, kk, ycarry)
        result === nothing && continue
        ycarry = result.y

        ar = abs(result.residual)
        if ar < best_abs
            best_abs = ar
            best = (P=P, result=result)
        end

        if previous !== nothing &&
           signbit(previous.result.residual) != signbit(result.residual)
            bracket = (previous, (P=P, result=result))
            break
        end
        previous = (P=P, result=result)
    end

    if bracket === nothing
        if best !== nothing && best_abs < 2.0e-7 &&
           best.result.inner_converged
            r = best.result
            return (
                P_Pa=best.P,
                y_vapor=r.y ./ sum(r.y),
                rho_liquid_mol_m3=r.liquid.rho_mol_m3,
                rho_vapor_mol_m3=r.vapor.rho_mol_m3,
                converged=true
            )
        end
        return _failed_bubble(x)
    end

    left, right = bracket
    Pl = left.P
    Pr = right.P
    fl = left.result.residual
    yguess = left.result.y
    final = nothing
    Pfinal = sqrt(Pl * Pr)

    for iteration in 1:70
        Ptrial = sqrt(Pl * Pr)
        trial = _bubble_residual(T, Ptrial, x, mm, ss, ee, mw, kk, yguess)
        if trial === nothing
            Ptrial = 0.5 * (Pl + Pr)
            trial = _bubble_residual(T, Ptrial, x, mm, ss, ee, mw, kk, yguess)
        end
        trial === nothing && return _failed_bubble(x)

        yguess = trial.y
        final = trial
        Pfinal = Ptrial
        ft = trial.residual

        if abs(ft) < 2.0e-9 || abs(log(Pr / Pl)) < 2.0e-10
            break
        elseif signbit(fl) != signbit(ft)
            Pr = Ptrial
        else
            Pl = Ptrial
            fl = ft
        end
    end

    final === nothing && return _failed_bubble(x)
    converged = final.inner_converged &&
                abs(final.residual) < 2.0e-7 &&
                final.liquid.rho_mol_m3 >
                1.002 * final.vapor.rho_mol_m3

    return (
        P_Pa=Pfinal,
        y_vapor=final.y ./ sum(final.y),
        rho_liquid_mol_m3=final.liquid.rho_mol_m3,
        rho_vapor_mol_m3=final.vapor.rho_mol_m3,
        converged=converged
    )
end

end # module