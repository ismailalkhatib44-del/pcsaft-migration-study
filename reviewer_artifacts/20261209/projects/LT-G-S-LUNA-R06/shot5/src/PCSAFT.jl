module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ETA_MAX = π / (3sqrt(2.0))

const A0 = (
    0.91056314451539, 0.63612814494991, 2.68613478913903,
   -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
)
const A1 = (
   -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
   -33.7469229297323
)
const A2 = (
   -0.09061483509767, 0.45278428063920, 0.59627007280101,
   -1.72418291311787, -4.13021125311661, 13.7766318697211,
   -8.67284703679646
)

const B0 = (
    0.72409469413165, 2.23827918609380, -4.00258494846342,
   -21.0035768148465, 26.8556413635565, 206.5513384010,
   -355.6023561201
)
const B1 = (
   -0.57554980753450, 0.69950955214436, 3.89256733901307,
   -17.215471648, 192.67226447, -161.82646165,
   -165.20769346
)
const B2 = (
    0.09768831158356, -0.25575749820000, -9.155856153021,
    20.642075974, -38.804430052, 93.626774077,
    -29.666905585
)

function _validated(T, x, m, sigma, epsilon, kij)
    T isa Real && isfinite(T) && T > 0 ||
        throw(ArgumentError("T_K must be positive and finite"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(xx)

    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(isfinite, xx) && all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xx ./= sx

    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("m must be positive and finite"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ee) && all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative and finite"))

    kk = Float64.(kij)
    size(kk) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))

    for i in 1:n, j in 1:n
        abs(kk[i, j] - kk[j, i]) < 1e-10 ||
            throw(ArgumentError("kij must be symmetric"))
    end
    for i in 1:n
        abs(kk[i, i]) < 1e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    return Float64(T), xx, mm, ss, ee, kk
end

function _diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    aa = [
        A0[i] +
        (1.0 - 1.0 / mbar) * A1[i] +
        (1.0 - 1.0 / mbar) * (1.0 - 2.0 / mbar) * A2[i]
        for i in 1:7
    ]
    bb = [
        B0[i] +
        (1.0 - 1.0 / mbar) * B1[i] +
        (1.0 - 1.0 / mbar) * (1.0 - 2.0 / mbar) * B2[i]
        for i in 1:7
    ]
    return aa, bb
end

function _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0.0 && eta < 1.0 ||
        throw(DomainError(eta, "packing fraction must lie between zero and one"))

    d = _diameters(T, sigma, epsilon)
    n = length(x)
    mbar = sum(x .* m)
    z3t = π / 6.0 * sum(x .* m .* d.^3)
    rhoN = eta / z3t

    z0 = rhoN * π / 6.0 * sum(x .* m)
    z1 = rhoN * π / 6.0 * sum(x .* m .* d)
    z2 = rhoN * π / 6.0 * sum(x .* m .* d.^2)
    z3 = eta
    q = 1.0 - eta

    dab = Matrix{Float64}(undef, n, n)
    gij = Matrix{Float64}(undef, n, n)
    dgijdeta = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])

        gij[i, j] =
            1.0 / q +
            3.0 * dab[i, j] * z2 / q^2 +
            2.0 * (dab[i, j] * z2)^2 / q^3

        dgijdeta[i, j] =
            1.0 / q^2 +
            3.0 * dab[i, j] * z2 * (1.0 + z3) / (z3 * q^3) +
            (dab[i, j] * z2 / q^2)^2 * (4.0 + 2.0 * z3) / z3
    end

    fhs = mbar * (
        3.0 * z1 * z2 / q +
        z2^3 / (z3 * q^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    fhc = sum(x[i] * (1.0 - m[i]) * log(gij[i, i]) for i in 1:n)

    aa, bb = _coefficients(mbar)
    I1 = sum(aa[j + 1] * eta^j for j in 0:6)
    I2 = sum(bb[j + 1] * eta^j for j in 0:6)

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2
    )

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        term = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 += term * eij / T
        order2 += term * (eij / T)^2
    end

    fdsp =
        -2.0 * π * rhoN * I1 * order1 -
        π * rhoN * c1 * mbar * I2 * order2

    fres = fhs + fhc + fdsp

    zhs = mbar * (
        z3 / q +
        3.0 * z1 * z2 / (z0 * q^2) +
        z2^3 / z0 * (3.0 - z3) / q^3
    )

    zhc = sum(
        x[i] * (1.0 - m[i]) * z3 / gij[i, i] * dgijdeta[i, i]
        for i in 1:n
    )

    edI1 = sum(aa[j + 1] * (j + 1) * eta^j for j in 0:6)
    edI2 = sum(bb[j + 1] * (j + 1) * eta^j for j in 0:6)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q * (2.0 - eta))^3
    )

    zdsp =
        -2.0 * π * rhoN * edI1 * order1 -
        π * rhoN * order2 * mbar *
        (c2 * I2 * eta + c1 * edI2)

    z = 1.0 + zhs + zhc + zdsp
    P = z * rhoN * KB * T * 1.0e30

    return (
        P=P,
        Z=z,
        fres=fres,
        rhoN=rhoN,
        eta=eta,
        d=d,
        gij=gij,
        mbar=mbar
    )
end

function _fixed_state(T, rhoN, x, m, sigma, epsilon, kij)
    rhoN > 0.0 && isfinite(rhoN) ||
        throw(ArgumentError("molecular density must be positive and finite"))
    d = _diameters(T, sigma, epsilon)
    eta = rhoN * π / 6.0 * sum(x .* m .* d.^3)
    eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical close-packing limit"))
    return _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
end

function _pressure_residual(T, eta, P, x, m, sigma, epsilon, kij)
    q = _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
    return q.P - P
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = vcat(
        10.0 .^ collect(range(-14.0, log10(0.01), length=140)),
        collect(range(0.01, ETA_MAX, length=600))
    )

    vals = Vector{Float64}(undef, length(grid))
    for i in eachindex(grid)
        vals[i] = _pressure_residual(T, grid[i], P, x, m, sigma, epsilon, kij)
    end

    roots = Float64[]

    for i in 1:(length(grid) - 1)
        lo = grid[i]
        hi = grid[i + 1]
        flo = vals[i]
        fhi = vals[i + 1]

        if isfinite(flo) && isfinite(fhi) && flo * fhi < 0.0
            for _ in 1:120
                mid = (lo + hi) / 2.0
                fm = _pressure_residual(T, mid, P, x, m, sigma, epsilon, kij)

                if abs(fm) <= max(1e-7, abs(P) * 1e-13)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                    fhi = fm
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, (lo + hi) / 2.0)
        end
    end

    sort!(roots)
    result = Float64[]
    for eta in roots
        if isempty(result) || abs(eta - result[end]) > 1e-7
            q = _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
            if isfinite(q.P) && isfinite(q.Z) && q.Z > 0.0
                push!(result, eta)
            end
        end
    end
    return result
end

function _select_eta(T, P, x, m, sigma, epsilon, kij, phase)
    p = phase isa Symbol ? String(phase) : String(phase)
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    p == "vapor" && return first(roots), true
    p == "liquid" && return last(roots), true

    best = first(roots)
    bestg = Inf
    for eta in roots
        q = _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
        g = q.fres + q.Z - 1.0 - log(q.Z)
        if g < bestg
            bestg = g
            best = eta
        end
    end
    return best, true
end

function _lnphi(T, rhoN, x, m, sigma, epsilon, kij, base)
    n = length(x)

    if n == 1
        return [base.fres + base.Z - 1.0 - log(base.Z)]
    end

    deriv = zeros(n)

    for k in 1:n
        h = min(2e-6, 0.25 * x[k])
        h > 0.0 || (h = 1e-8)

        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h

        fp = _fixed_state(T, rhoN, xp, m, sigma, epsilon, kij).fres
        fm = _fixed_state(T, rhoN, xm, m, sigma, epsilon, kij).fres
        deriv[k] = (fp - fm) / (2.0 * h)
    end

    sumderiv = sum(x .* deriv)
    return [
        base.fres + base.Z - 1.0 + deriv[k] - sumderiv - log(base.Z)
        for k in 1:n
    ]
end

function _state_result(T, rhoN, x, m, sigma, epsilon, kij, base)
    lnphi = _lnphi(T, rhoN, x, m, sigma, epsilon, kij, base)

    hT = 1e-5 * T
    fp = _fixed_state(T + hT, rhoN, x, m, sigma, epsilon, kij).fres
    fm = _fixed_state(T - hT, rhoN, x, m, sigma, epsilon, kij).fres
    dfdt = (fp - fm) / (2.0 * hT)

    rho = rhoN * 1.0e30 / NA
    Ares = base.fres * R * T
    Hres = (-T * dfdt + base.Z - 1.0) * R * T
    Sres = (-T * dfdt - base.fres) * R + R * log(base.Z)

    return (
        rho_mol_m3=rho,
        Z=base.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=exp.(lnphi),
        lnphi=lnphi,
        converged=true
    )
end

function _molar_masses(M, n)
    mm = Float64.(collect(M))
    length(mm) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    return mm
end

function _failed_state(n)
    return (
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

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase="stable"
)
    T, xx, mm, ss, ee, kk =
        _validated(T_K, x, m, sigma_A, epsilon_K, kij)

    P_Pa isa Real && isfinite(P_Pa) && P_Pa > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    M = _molar_masses(molar_mass_g_mol, length(xx))
    eta, ok = _select_eta(
        T, Float64(P_Pa), xx, mm, ss, ee, kk, phase
    )

    ok || return _failed_state(length(xx))

    base = _state_at_eta(T, eta, xx, mm, ss, ee, kk)
    result = _state_result(T, base.rhoN, xx, mm, ss, ee, kk, base)
    massrho = result.rho_mol_m3 * dot(xx, M) / 1000.0

    return merge(
        result,
        (rho_mass_kg_m3=massrho, mass_density_kg_m3=massrho)
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij; phase="stable"
)
    evaluate_state(
        T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xx, mm, ss, ee, kk =
        _validated(T_K, x, m, sigma_A, epsilon_K, kij)

    rho_mol_m3 isa Real && isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    rhoN = Float64(rho_mol_m3) * NA * 1e-30
    base = _fixed_state(T, rhoN, xx, mm, ss, ee, kk)

    return (
        P_Pa=base.P,
        Z=base.Z,
        Ares_J_mol=base.fres * R * T,
        converged=isfinite(base.P) && isfinite(base.Z) && base.Z > 0.0
    )
end

function _logsumexp(v)
    mx = maximum(v)
    mx + log(sum(exp.(v .- mx)))
end

function _bubble_at(P, T, x, m, sigma, epsilon, kij)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    length(roots) >= 2 || return nothing

    ev = first(roots)
    el = last(roots)
    el - ev > 1e-7 || return nothing

    ql = _state_at_eta(T, el, x, m, sigma, epsilon, kij)
    qv = _state_at_eta(T, ev, x, m, sigma, epsilon, kij)

    ll = _lnphi(T, ql.rhoN, x, m, sigma, epsilon, kij, ql)
    lv = _lnphi(T, qv.rhoN, x, m, sigma, epsilon, kij, qv)

    logy = log.(x) .+ ll .- lv
    residual = _logsumexp(logy)

    return (
        residual=residual,
        eta_l=el,
        eta_v=ev,
        ql=ql,
        qv=qv,
        logy=logy
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mm, ss, ee, kk =
        _validated(T_K, x_liquid, m, sigma_A, epsilon_K, kij)

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("bubble composition must be interior"))
    _molar_masses(molar_mass_g_mol, 2)

    pressures = 10.0 .^ collect(range(-1.0, 10.0, length=150))
    previous = nothing
    bracket = nothing

    for P in pressures
        current = _bubble_at(P, T, x, mm, ss, ee, kk)
        current === nothing && continue

        if previous !== nothing &&
           previous.data.residual * current.residual <= 0.0
            bracket = (previous, (P=P, data=current))
            break
        end

        previous = (P=P, data=current)
    end

    bracket === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    lo = bracket[1].P
    hi = bracket[2].P
    flo = bracket[1].data.residual
    best = bracket[1].data

    for _ in 1:100
        mid = sqrt(lo * hi)
        cur = _bubble_at(mid, T, x, mm, ss, ee, kk)
        cur === nothing && break
        best = cur

        if abs(cur.residual) < 1e-10
            lo = mid
            hi = mid
            break
        elseif flo * cur.residual <= 0.0
            hi = mid
        else
            lo = mid
            flo = cur.residual
        end
    end

    P = sqrt(lo * hi)
    final = _bubble_at(P, T, x, mm, ss, ee, kk)
    final === nothing && (final = best)

    y = exp.(final.logy .- _logsumexp(final.logy))
    rhoL = final.ql.rhoN * 1e30 / NA
    rhoV = final.qv.rhoN * 1e30 / NA

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        converged=isfinite(P) && abs(final.residual) < 1e-7
    )
end

end