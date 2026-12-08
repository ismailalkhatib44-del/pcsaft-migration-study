module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74045

const ACOEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEFF = [
     0.72409469413165   -0.57554980753450    0.09768831158356;
     2.23827918609380    0.69950955214436   -0.25575749816100;
    -4.00258494846342    3.89256733895307   -9.15585615297321;
   -21.0035768148465   -17.2154716477721    20.6420759743972;
    26.8556413626615   192.672264465250    -38.8044300520629;
   206.551338406619   -161.826461648105     93.6267740770146;
  -355.602356122079   -165.207693455561    -29.6669055851473
]

function _normalized_composition(x)
    xv = Float64.(collect(x))
    n = length(xv)
    n in (1, 2) || throw(ArgumentError("PC-SAFT supports one or two components"))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition cannot be negative"))
    s = sum(xv)
    s > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    return xv ./ s
end

function _validate(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xv = _normalized_composition(x)
    n = length(xv)
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))

    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon/k values must be positive"))

    km = Matrix{Float64}(kij)
    size(km) == (n, n) || throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, km) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(km .- transpose(km))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(km[i, i]) for i in 1:n) <= 1e-10 ||
        throw(ArgumentError("the diagonal of kij must be zero"))

    mw = nothing
    if molar_mass !== nothing
        mw = Float64.(collect(molar_mass))
        length(mw) == n ||
            throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
        all(v -> isfinite(v) && v > 0.0, mw) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return xv, mv, sv, ev, km, mw
end

function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    mbar = sum(x .* m)

    sums = ntuple(q -> (pi / 6.0) * sum(x .* m .* (d .^ (q - 1))), 4)
    z0t, z1t, z2t, z3t = sums

    sigmaij = Matrix{Float64}(undef, n, n)
    epsij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)
    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])

        w = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        order1 += w * epsij[i, j] / T
        order2 += w * (epsij[i, j] / T)^2
    end

    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    apar = ACOEFF[:, 1] .+ q1 .* ACOEFF[:, 2] .+ q2 .* ACOEFF[:, 3]
    bpar = BCOEFF[:, 1] .+ q1 .* BCOEFF[:, 2] .+ q2 .* BCOEFF[:, 3]

    return (; T, x, m, sigma, epsilon, kij, d, mbar,
            z0t, z1t, z2t, z3t, dij, order1, order2, apar, bpar)
end

function _poly_and_weighted(c, eta)
    value = 0.0
    weighted = 0.0
    derivative = 0.0

    for j in 0:6
        value += c[j + 1] * eta^j
        weighted += c[j + 1] * (j + 1) * eta^j
        if j > 0
            derivative += c[j + 1] * (j + 1) * j * eta^(j - 1)
        end
    end

    return value, weighted, derivative
end

function _at_eta(eta, p)
    0.0 < eta < ETA_MAX ||
        return (; valid=false, P=NaN, Z=NaN, ares=NaN, rho_mol=NaN)

    rho_num = eta / p.z3t
    rho_mol = rho_num * 1.0e30 / N_A
    z0 = p.z0t * rho_num
    z1 = p.z1t * rho_num
    z2 = p.z2t * rho_num
    z3 = eta
    om = 1.0 - eta

    gij = similar(p.dij)
    dg = similar(p.dij)

    for i in axes(gij, 1), j in axes(gij, 2)
        dij = p.dij[i, j]
        gij[i, j] = 1.0 / om +
                    3.0 * dij * z2 / om^2 +
                    2.0 * (dij * z2)^2 / om^3

        dg[i, j] = 1.0 / om^2 +
                   3.0 * dij * z2 * (1.0 + eta) / (eta * om^3) +
                   (dij * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ahc = p.mbar * ahs
    for i in eachindex(p.x)
        ahc += p.x[i] * (1.0 - p.m[i]) * log(gij[i, i])
    end

    I1, eI1, _ = _poly_and_weighted(p.apar, eta)
    I2, eI2, _ = _poly_and_weighted(p.bpar, eta)

    cden = 1.0 +
        p.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - p.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2

    C1 = 1.0 / cden
    C2 = -C1^2 * (
        p.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - p.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rho_num * I1 * p.order1 -
            pi * rho_num * p.mbar * C1 * I2 * p.order2
    ares = ahc + adisp

    zhs = p.mbar * (
        z3 / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - z3) / (z0 * om^3)
    )

    zchain = 0.0
    for i in eachindex(p.x)
        zchain += p.x[i] * (1.0 - p.m[i]) * eta *
                  dg[i, i] / gij[i, i]
    end

    zdisp = -2.0 * pi * rho_num * eI1 * p.order1 -
            pi * rho_num * p.order2 * p.mbar *
            (C2 * I2 * eta + C1 * eI2)

    Z = 1.0 + zhs + zchain + zdisp
    P = Z * rho_mol * R * p.T
    valid = isfinite(P) && isfinite(Z) && isfinite(ares)

    return (; valid, P, Z, ares, rho_mol)
end

function _ares_density(T, rho_mol, x, m, sigma, epsilon, kij)
    p = _prepare(T, x, m, sigma, epsilon, kij)
    eta = rho_mol * N_A * 1.0e-30 * p.z3t
    r = _at_eta(eta, p)
    r.valid || throw(DomainError(rho_mol, "state is outside the PC-SAFT domain"))
    return r.ares
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    xv, mv, sv, ev, km, _ =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij)

    p = _prepare(Float64(T_K), xv, mv, sv, ev, km)
    eta = Float64(rho_mol_m3) * N_A * 1.0e-30 * p.z3t

    eta < ETA_MAX ||
        throw(DomainError(rho_mol_m3, "density exceeds the closest-packing domain"))

    r = _at_eta(eta, p)

    return (
        P_Pa=r.P,
        Z=r.Z,
        Ares_J_mol=R * T_K * r.ares,
        converged=r.valid
    )
end

function _bisect_eta(p, target, lo, hi)
    flo = _at_eta(lo, p).P - target

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _at_eta(mid, p).P - target

        if !isfinite(fm)
            hi = mid
            continue
        end

        if abs(fm) <= max(1.0e-10 * target, 1.0e-5)
            return mid
        elseif signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    return 0.5 * (lo + hi)
end

function _density_roots(p, target)
    loggrid = exp.(range(log(1.0e-13), log(2.0e-3), length=55))
    lingrid = collect(range(2.0e-3, ETA_MAX - 1.0e-8, length=280))
    grid = unique(sort(vcat(loggrid, lingrid)))
    roots = Float64[]

    last_eta = grid[1]
    last_f = _at_eta(last_eta, p).P - target

    for eta in grid[2:end]
        f = _at_eta(eta, p).P - target

        if isfinite(last_f) && isfinite(f)
            if f == 0.0
                push!(roots, eta)
            elseif signbit(last_f) != signbit(f)
                push!(roots, _bisect_eta(p, target, last_eta, eta))
            end
        end

        last_eta = eta
        last_f = f
    end

    sort!(roots)
    clean = Float64[]

    for root in roots
        if isempty(clean) || abs(root - clean[end]) > 1.0e-7
            push!(clean, root)
        end
    end

    return clean
end

function _select_root(p, target, phase)
    roots = _density_roots(p, target)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = Inf
        selected = first(roots)

        for eta in roots
            r = _at_eta(eta, p)
            if r.Z > 0.0
                gres = r.ares + (r.Z - 1.0) - log(r.Z)
                if gres < best
                    best = gres
                    selected = eta
                end
            end
        end

        return selected
    end

    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    result = Vector{Float64}(undef, n)
    h = 2.0e-6

    function total_a(k, delta)
        amounts = copy(x)
        amounts[k] += delta
        nt = 1.0 + delta
        any(v -> v < 0.0, amounts) && return NaN
        xn = amounts ./ nt
        an = _ares_density(T, rho * nt, xn, m, sigma, epsilon, kij)
        return nt * an
    end

    a0 = _ares_density(T, rho, x, m, sigma, epsilon, kij)

    for k in 1:n
        if x[k] > 2.1h
            fm2 = total_a(k, -2.0h)
            fm1 = total_a(k, -h)
            fp1 = total_a(k, h)
            fp2 = total_a(k, 2.0h)
            mu = (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
        else
            fp1 = total_a(k, h)
            fp2 = total_a(k, 2.0h)
            mu = (-3.0a0 + 4.0fp1 - fp2) / (2.0h)
        end

        result[k] = mu - log(Z)
    end

    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-5 * T)
    fpp = _ares_density(T + 2.0h, rho, x, m, sigma, epsilon, kij)
    fp = _ares_density(T + h, rho, x, m, sigma, epsilon, kij)
    fm = _ares_density(T - h, rho, x, m, sigma, epsilon, kij)
    fmm = _ares_density(T - 2.0h, rho, x, m, sigma, epsilon, kij)

    return (-fpp + 8.0fp - 8.0fm + fmm) / (12.0h)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    isfinite(P_Pa) && P_Pa > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    xv, mv, sv, ev, km, mw =
        _validate(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij;
            molar_mass=molar_mass_g_mol
        )

    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    p = _prepare(Float64(T_K), xv, mv, sv, ev, km)
    eta = _select_root(p, Float64(P_Pa), ph)

    if eta === nothing
        nanvec = fill(NaN, length(xv))
        return (
            rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            phi=nanvec,
            lnphi=nanvec,
            converged=false
        )
    end

    r = _at_eta(eta, p)
    dadt = _temperature_derivative(
        T_K, r.rho_mol, xv, mv, sv, ev, km
    )

    hres = R * T_K * (-T_K * dadt + r.Z - 1.0)
    sres = R * (-T_K * dadt - r.ares + log(r.Z))
    lnphi = _lnphi(T_K, r.rho_mol, xv, mv, sv, ev, km, r.Z)
    phi = exp.(lnphi)
    rho_mass = r.rho_mol * sum(xv .* mw) / 1000.0
    residual = abs(r.P - P_Pa) / P_Pa

    ok = r.valid &&
         r.Z > 0.0 &&
         all(isfinite, phi) &&
         residual < 1.0e-7

    return (
        rho_mol_m3=r.rho_mol,
        rho_mass_kg_m3=rho_mass,
        Z=r.Z,
        Ares_J_mol=R * T_K * r.ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=phi,
        lnphi=lnphi,
        converged=ok
    )
end

function _phase_properties(T, P, x, m, sigma, epsilon, kij, phase)
    prep = _prepare(T, x, m, sigma, epsilon, kij)
    eta = _select_root(prep, P, phase)
    eta === nothing && return nothing

    r = _at_eta(eta, prep)
    r.valid && r.Z > 0.0 || return nothing

    lp = _lnphi(T, r.rho_mol, x, m, sigma, epsilon, kij, r.Z)
    all(isfinite, lp) || return nothing

    return (; rho=r.rho_mol, lnphi=lp, Z=r.Z)
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, yseed)
    liquid = _phase_properties(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    starts = Vector{Vector{Float64}}()
    yseed !== nothing && push!(starts, copy(yseed))
    push!(starts, copy(x))
    push!(starts, [0.95, 0.05])
    push!(starts, [0.05, 0.95])

    best = nothing
    bestchange = Inf

    for initial in starts
        y = max.(initial, 1.0e-12)
        y ./= sum(y)
        change = Inf

        for _ in 1:70
            vapor = _phase_properties(
                T, P, y, m, sigma, epsilon, kij, "vapor"
            )
            vapor === nothing && break

            logK = clamp.(liquid.lnphi .- vapor.lnphi, -40.0, 40.0)
            terms = x .* exp.(logK)
            S = sum(terms)
            isfinite(S) && S > 0.0 || break

            target = terms ./ S
            ynew = sqrt.(
                max.(y, 1.0e-16) .* max.(target, 1.0e-16)
            )
            ynew ./= sum(ynew)
            change = maximum(abs.(ynew .- y))
            y = ynew

            change < 2.0e-11 && break
        end

        vapor = _phase_properties(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        vapor === nothing && continue

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -40.0, 40.0)
        S = sum(x .* exp.(logK))

        if isfinite(S) &&
           S > 0.0 &&
           change < bestchange &&
           liquid.rho > vapor.rho * (1.0 + 1.0e-6)

            bestchange = change
            best = (
                residual=log(S),
                y=y,
                rhoL=liquid.rho,
                rhoV=vapor.rho,
                change=change
            )
        end
    end

    return best
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xv, mv, sv, ev, km, _ =
        _validate(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij;
            molar_mass=molar_mass_g_mol
        )

    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(v -> v > 0.0, xv) ||
        throw(ArgumentError("binary bubble compositions must be strictly positive"))

    pressures = exp.(range(log(1.0e3), log(5.0e8), length=72))
    previous = nothing
    bracket = nothing
    yseed = copy(xv)
    best = nothing
    bestabs = Inf

    for P in pressures
        value = _bubble_residual(
            T_K, P, xv, mv, sv, ev, km, yseed
        )
        value === nothing && continue

        yseed = value.y
        ar = abs(value.residual)

        if ar < bestabs
            bestabs = ar
            best = (P=P, value=value)
        end

        if previous !== nothing &&
           signbit(previous.value.residual) != signbit(value.residual)
            bracket = (previous.P, P, previous.value, value)
            break
        end

        previous = (P=P, value=value)
    end

    if bracket === nothing
        if best !== nothing && bestabs < 2.0e-7
            v = best.value
            return (
                P_Pa=best.P,
                y_vapor=v.y ./ sum(v.y),
                rho_liquid_mol_m3=v.rhoL,
                rho_vapor_mol_m3=v.rhoV,
                converged=v.rhoL > v.rhoV > 0.0
            )
        end

        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    lo, hi, vlo, vhi = bracket
    finalP = 0.5 * (lo + hi)
    finalv = nothing

    for _ in 1:70
        mid = sqrt(lo * hi)
        seed = abs(log(mid / lo)) < abs(log(hi / mid)) ? vlo.y : vhi.y

        vmid = _bubble_residual(
            T_K, mid, xv, mv, sv, ev, km, seed
        )

        if vmid === nothing
            mid = 0.5 * (lo + hi)
            vmid = _bubble_residual(
                T_K, mid, xv, mv, sv, ev, km, seed
            )
            vmid === nothing && break
        end

        finalP = mid
        finalv = vmid

        if abs(vmid.residual) < 2.0e-10 ||
           (hi - lo) / mid < 2.0e-10
            break
        elseif signbit(vmid.residual) == signbit(vlo.residual)
            lo = mid
            vlo = vmid
        else
            hi = mid
            vhi = vmid
        end
    end

    if finalv === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    y = finalv.y ./ sum(finalv.y)
    ok = abs(finalv.residual) < 2.0e-7 &&
         finalv.rhoL > finalv.rhoV > 0.0 &&
         all(v -> isfinite(v) && v > 0.0, y)

    return (
        P_Pa=finalP,
        y_vapor=y,
        rho_liquid_mol_m3=finalv.rhoL,
        rho_vapor_mol_m3=finalv.rhoV,
        converged=ok
    )
end

end