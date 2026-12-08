module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING = 0.7404

const A_COEFF = Float64[
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const B_COEFF = Float64[
     0.72409469413165    -0.57554980753450     0.09768831158356;
     2.23827918609380     0.69950955214436    -0.25575749816100;
    -4.00258494846342     3.89256733895307    -9.15585615297321;
   -21.0035768148465    -17.2154716477721     20.6420759743972;
    26.8556413626615    192.672264465249     -38.8044300520629;
   206.551338406619    -161.826461648765      93.6267740770146;
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _common_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("PC-SAFT supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(isfinite, mv) &&
        all(isfinite, sv) && all(isfinite, ev) ||
        throw(ArgumentError("all component inputs must be finite"))
    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("mole fractions cannot be negative"))
    any(v -> v <= 0.0, mv) &&
        throw(ArgumentError("segment numbers must be positive"))
    any(v -> v <= 0.0, sv) &&
        throw(ArgumentError("segment diameters must be positive"))
    any(v -> v <= 0.0, ev) &&
        throw(ArgumentError("epsilon/k values must be positive"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    ndims(kij) == 2 ||
        throw(DimensionMismatch("kij must be a matrix"))
    K = Float64.(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))

    for i in 1:n
        isfinite(K[i, i]) ||
            throw(ArgumentError("kij entries must be finite"))
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in 1:n
            isfinite(K[i, j]) ||
                throw(ArgumentError("kij entries must be finite"))
            abs(K[i, j] - K[j, i]) <=
                1.0e-10 * max(1.0, abs(K[i, j]), abs(K[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, K
end

function _molar_masses(values, n)
    w = Float64.(collect(values))
    length(w) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
    all(isfinite, w) && all(v -> v > 0.0, w) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return w
end

function _parameters(T, x, m, sigma, epsilon, kij)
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

    moments = zeros(4)
    for q in 0:3
        moments[q + 1] =
            sum(x[i] * m[i] * d[i]^q for i in 1:n)
    end
    mbar = moments[1]

    a = zeros(7)
    b = zeros(7)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    for q in 1:7
        a[q] = A_COEFF[q, 1] +
               f1 * A_COEFF[q, 2] +
               f2 * A_COEFF[q, 3]
        b[q] = B_COEFF[q, 1] +
               f1 * B_COEFF[q, 2] +
               f2 * B_COEFF[q, 3]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        common =
            x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += common * reduced_energy
        order2 += common * reduced_energy^2
    end

    return (
        d=d,
        dij=dij,
        moments=moments,
        mbar=mbar,
        a=a,
        b=b,
        order1=order1,
        order2=order2
    )
end

function _thermo(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho = Float64(rho_mol_m3)
    pars = _parameters(T, x, m, sigma, epsilon, kij)

    number_density = rho * N_A / ANGSTROM3_PER_M3
    zeta = (pi / 6.0) .* number_density .* pars.moments
    z0, z1, z2, eta = zeta
    q = 1.0 - eta

    if !(isfinite(eta) && eta > 0.0 &&
         eta < MAX_PACKING && q > 0.0)
        return (a=NaN, Z=NaN, eta=eta, valid=false)
    end

    n = length(x)
    gij = Matrix{Float64}(undef, n, n)
    dg_deta = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        u = pars.dij[i, j]
        gij[i, j] =
            1.0 / q +
            3.0 * u * z2 / q^2 +
            2.0 * (u * z2)^2 / q^3

        dg_deta[i, j] =
            1.0 / q^2 +
            3.0 * u * z2 * (1.0 + eta) / (eta * q^3) +
            (u * z2 / q^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    ahs = (
        3.0 * z1 * z2 / q +
        z2^3 / (eta * q^2) +
        (z2^3 / eta^2 - z0) * log(q)
    ) / z0

    ahc = pars.mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for power in 0:6
        ep = eta^power
        I1 += pars.a[power + 1] * ep
        I2 += pars.b[power + 1] * ep
        d_eta_I1 +=
            (power + 1.0) * pars.a[power + 1] * ep
        d_eta_I2 +=
            (power + 1.0) * pars.b[power + 1] * ep
    end

    cden =
        1.0 +
        pars.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - pars.mbar) *
        (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2

    C1 = 1.0 / cden

    C2 = -C1^2 * (
        pars.mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - pars.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 -
         48.0 * eta + 40.0) /
        (q * (2.0 - eta))^3
    )

    adisp =
        -2.0 * pi * number_density * I1 * pars.order1 -
        pi * number_density * pars.mbar * C1 * I2 * pars.order2

    ares = ahc + adisp

    Zhs = pars.mbar * (
        eta / q +
        3.0 * z1 * z2 / (z0 * q^2) +
        z2^3 * (3.0 - eta) / (z0 * q^3)
    )

    Zhc = 0.0
    for i in 1:n
        Zhc +=
            x[i] * (1.0 - m[i]) * eta *
            dg_deta[i, i] / gij[i, i]
    end

    Zdisp =
        -2.0 * pi * number_density *
        d_eta_I1 * pars.order1 -
        pi * number_density * pars.order2 * pars.mbar *
        (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + Zhs + Zhc + Zdisp
    valid = isfinite(ares) && isfinite(Z)

    return (a=ares, Z=Z, eta=eta, valid=valid)
end

_ares_only(T, rho, x, m, sigma, epsilon, kij) =
    _thermo(T, rho, x, m, sigma, epsilon, kij).a

function evaluate_pressure(T_K, rho_mol_m3, x, m,
                           sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _common_inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "molar density must be finite and positive"
        ))

    th = _thermo(T, rho, xv, mv, sv, ev, K)
    P = th.Z * rho * R * T
    ok = th.valid && isfinite(P)

    return (
        P_Pa=P,
        Z=th.Z,
        Ares_J_mol=R * T * th.a,
        converged=ok
    )
end

function _density_roots(T, P, x, m, sigma, epsilon, kij;
                        ngrid=240)
    pars = _parameters(T, x, m, sigma, epsilon, kij)
    z3factor = (pi / 6.0) * pars.moments[4]
    rho_max =
        0.735 / (z3factor * N_A / ANGSTROM3_PER_M3)
    ideal = P / (R * T)
    rho_min = max(1.0e-12, ideal * 1.0e-10)
    rho_min < rho_max || return Float64[]

    pressure_at(rho) = begin
        th = _thermo(T, rho, x, m, sigma, epsilon, kij)
        th.valid ? th.Z * rho * R * T : NaN
    end

    loglo = log(rho_min)
    loghi = log(rho_max)
    roots = Float64[]

    left = rho_min
    fleft = pressure_at(left) - P

    for step in 1:ngrid
        right =
            exp(loglo + (loghi - loglo) * step / ngrid)
        fright = pressure_at(right) - P

        bracketed =
            isfinite(fleft) && isfinite(fright) &&
            (fleft == 0.0 || fright == 0.0 ||
             signbit(fleft) != signbit(fright))

        if bracketed
            lo, hi = left, right
            flo, fhi = fleft, fright

            if flo == 0.0
                root = lo
            elseif fhi == 0.0
                root = hi
            else
                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    fm = pressure_at(mid) - P

                    if !isfinite(fm)
                        hi = mid
                        continue
                    end

                    if signbit(fm) == signbit(flo)
                        lo, flo = mid, fm
                    else
                        hi, fhi = mid, fm
                    end

                    if hi - lo <=
                       2.0e-12 * max(mid, 1.0)
                        break
                    end
                end
                root = 0.5 * (lo + hi)
            end

            if isempty(roots) ||
               abs(root - roots[end]) >
               1.0e-7 * max(root, roots[end], 1.0)
                push!(roots, root)
            end
        end

        left, fleft = right, fright
    end

    sort!(roots)
    return roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    result = zeros(n)
    h = 1.0e-6
    abase = _ares_only(
        T, rho, x, m, sigma, epsilon, kij
    )

    for k in 1:n
        np = 1.0 + h
        xp = copy(x)
        xp[k] += h
        xp ./= np

        fp = np * _ares_only(
            T, rho * np, xp, m, sigma, epsilon, kij
        )

        if x[k] > 2.0 * h
            nm = 1.0 - h
            xm = copy(x)
            xm[k] -= h
            xm ./= nm

            fm = nm * _ares_only(
                T, rho * nm, xm, m, sigma, epsilon, kij
            )
            mures = (fp - fm) / (2.0 * h)
        else
            mures = (fp - abase) / h
        end

        result[k] = mures - log(Z)
    end

    return result
end

function _failed_state(n, phase)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        phase=phase,
        converged=false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K =
        _common_inputs(
            T_K, x, m, sigma_A, epsilon_K, kij
        )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError(
            "pressure must be finite and positive"
        ))

    mw = _molar_masses(
        molar_mass_g_mol, length(xv)
    )

    requested = lowercase(String(phase))
    requested in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    roots =
        _density_roots(T, P, xv, mv, sv, ev, K)

    isempty(roots) &&
        return _failed_state(length(xv), requested)

    chosen = if requested == "vapor"
        roots[1]
    elseif requested == "liquid"
        roots[end]
    else
        scores = Float64[]
        for rho in roots
            th = _thermo(
                T, rho, xv, mv, sv, ev, K
            )
            if th.valid && th.Z > 0.0
                push!(
                    scores,
                    th.a + th.Z - 1.0 - log(th.Z)
                )
            else
                push!(scores, Inf)
            end
        end
        roots[argmin(scores)]
    end

    th = _thermo(
        T, chosen, xv, mv, sv, ev, K
    )

    if !(th.valid && th.Z > 0.0)
        return _failed_state(length(xv), requested)
    end

    dt = max(1.0e-3, 1.0e-4 * T)
    dt = min(dt, 0.25 * T)

    ap = _ares_only(
        T + dt, chosen, xv, mv, sv, ev, K
    )
    am = _ares_only(
        T - dt, chosen, xv, mv, sv, ev, K
    )
    dadt = (ap - am) / (2.0 * dt)

    hres =
        R * T * (-T * dadt + th.Z - 1.0)
    sres =
        R * (-T * dadt - th.a + log(th.Z))

    lnphi = _lnphi(
        T, chosen, xv, mv, sv, ev, K, th.Z
    )
    phi = [
        exp(clamp(v, -700.0, 700.0))
        for v in lnphi
    ]

    pcheck = th.Z * chosen * R * T
    mass_density =
        chosen * sum(xv .* mw) / 1000.0

    ok =
        all(isfinite, lnphi) &&
        isfinite(hres) &&
        isfinite(sres) &&
        abs(pcheck - P) <=
        max(1.0e-2, 2.0e-8 * P)

    return (
        rho_mol_m3=chosen,
        rho_mass_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=th.Z,
        Ares_J_mol=R * T * th.a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=phi,
        phase=requested,
        converged=ok
    )
end

function _logsum_weights(x, logK)
    terms = fill(-Inf, length(x))

    for i in eachindex(x)
        if x[i] > 0.0
            terms[i] = log(x[i]) + logK[i]
        end
    end

    scale = maximum(terms)
    isfinite(scale) ||
        return NaN, fill(NaN, length(x))

    raw = [
        isfinite(v) ? exp(v - scale) : 0.0
        for v in terms
    ]
    total = sum(raw)
    total > 0.0 ||
        return NaN, fill(NaN, length(x))

    return scale + log(total), raw ./ total
end

function _bubble_residual(T, P, x, m, sigma,
                          epsilon, mw, kij, y0)
    liquid = evaluate_state(
        T, P, x, m, sigma, epsilon, mw, kij, "liquid"
    )
    liquid.converged || return nothing

    y = copy(y0)
    y ./= sum(y)
    vapor = nothing
    lnS = NaN

    for _ in 1:80
        vapor = evaluate_state(
            T, P, y, m, sigma, epsilon,
            mw, kij, "vapor"
        )
        vapor.converged || return nothing

        logK = liquid.lnphi .- vapor.lnphi
        lnS, ynew = _logsum_weights(x, logK)

        isfinite(lnS) && all(isfinite, ynew) ||
            return nothing

        err = maximum(abs.(ynew .- y))
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)

        if err < 2.0e-9
            y .= ynew
            break
        end
    end

    vapor = evaluate_state(
        T, P, y, m, sigma, epsilon,
        mw, kij, "vapor"
    )
    vapor.converged || return nothing

    liquid.rho_mol_m3 >
        1.001 * vapor.rho_mol_m3 ||
        return nothing

    logK = liquid.lnphi .- vapor.lnphi
    lnS, yfinal = _logsum_weights(x, logK)
    isfinite(lnS) || return nothing

    return (
        residual=lnS,
        y=yfinal,
        liquid=liquid,
        vapor=vapor
    )
end

function _bubble_result(P, data, converged)
    return (
        P_Pa=P,
        y_vapor=data.y ./ sum(data.y),
        rho_liquid_mol_m3=
            data.liquid.rho_mol_m3,
        rho_vapor_mol_m3=
            data.vapor.rho_mol_m3,
        converged=converged
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A,
                      epsilon_K, molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K =
        _common_inputs(
            T_K, x_liquid, m, sigma_A, epsilon_K, kij
        )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires a binary system"
        ))

    mw = _molar_masses(molar_mass_g_mol, 2)

    logPmin = log(1.0e-2)
    logPmax = log(2.0e9)
    previous = nothing
    best = nothing
    bestP = NaN

    for step in 0:96
        lp =
            logPmin +
            (logPmax - logPmin) * step / 96
        P = exp(lp)

        data = _bubble_residual(
            T, P, x, mv, sv, ev, mw, K, x
        )
        data === nothing && continue

        if best === nothing ||
           abs(data.residual) < abs(best.residual)
            best, bestP = data, P
        end

        if abs(data.residual) < 1.0e-8
            return _bubble_result(P, data, true)
        end

        if previous !== nothing &&
           signbit(previous.data.residual) !=
           signbit(data.residual)

            lo_lp, lo_data =
                previous.lp, previous.data
            hi_lp, hi_data = lp, data

            for _ in 1:70
                mid_lp = 0.5 * (lo_lp + hi_lp)
                midP = exp(mid_lp)
                yseed =
                    0.5 .* (lo_data.y .+ hi_data.y)

                mid_data = _bubble_residual(
                    T, midP, x, mv, sv, ev,
                    mw, K, yseed
                )
                mid_data === nothing && break

                if best === nothing ||
                   abs(mid_data.residual) <
                   abs(best.residual)
                    best, bestP = mid_data, midP
                end

                if abs(mid_data.residual) < 2.0e-8 ||
                   hi_lp - lo_lp < 2.0e-10
                    return _bubble_result(
                        midP, mid_data, true
                    )
                end

                if signbit(mid_data.residual) ==
                   signbit(lo_data.residual)
                    lo_lp, lo_data = mid_lp, mid_data
                else
                    hi_lp, hi_data = mid_lp, mid_data
                end
            end

            if best !== nothing &&
               abs(best.residual) < 1.0e-6
                return _bubble_result(
                    bestP, best, true
                )
            end
        end

        previous = (lp=lp, data=data)
    end

    if best !== nothing
        return _bubble_result(bestP, best, false)
    end

    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

end