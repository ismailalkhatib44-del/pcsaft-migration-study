module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI = π
const ETA_MAX = 0.7404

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
    0.72409469413165, 2.23827918609980, -4.00258494846342,
   -21.0035768148465, 26.8556413635568, -355.602356120104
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

function _vectors(T, x, m, sigma, epsilon, kij)
    T isa Real && isfinite(T) && T > 0 ||
        throw(ArgumentError("T_K must be positive"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(xx)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(isfinite, xx) && all(>=(0.0), xx) ||
        throw(ArgumentError("composition must be nonnegative and finite"))
    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    xx ./= sx

    all(isfinite, mm) && all(>(0.0), mm) ||
        throw(ArgumentError("m must be positive and finite"))
    all(isfinite, ss) && all(>(0.0), ss) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ee) && all(>=(0.0), ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative and finite"))

    kk = Float64.(kij)
    size(kk) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk .- kk')) < 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kk))) < 1e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))

    return T, xx, mm, ss, ee, kk
end

function _diameters(T, sigma, epsilon)
    sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
end

function _coefficients(mbar)
    aa = [A0[i] + (1 - 1 / mbar) * A1[i] +
          (1 - 1 / mbar) * (1 - 2 / mbar) * A2[i] for i in 1:7]
    bb = [B0[i] + (1 - 1 / mbar) * B1[i] +
          (1 - 1 / mbar) * (1 - 2 / mbar) * B2[i] for i in 1:7]
    return aa, bb
end

function _evaluate_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0 && eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical range"))

    d = _diameters(T, sigma, epsilon)
    n = length(x)
    sm = sum(x .* m)
    s3 = sum(x .* m .* d.^3)
    v3 = PI / 6 * s3
    rhoN = eta / v3

    z0 = rhoN * PI / 6 * sum(x .* m)
    z1 = rhoN * PI / 6 * sum(x .* m .* d)
    z2 = rhoN * PI / 6 * sum(x .* m .* d.^2)
    z3 = eta
    q = 1 - eta

    dab = Matrix{Float64}(undef, n, n)
    gij = Matrix{Float64}(undef, n, n)
    dg = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] = 1 / q + 3 * dab[i, j] * z2 / q^2 +
                    2 * (dab[i, j] * z2)^2 / q^3

        z2eta = z2 / eta
        dg[i, j] = 1 / q^2 +
                   3 * dab[i, j] * (z2eta / q^2 + 2 * z2 / q^3) +
                   4 * dab[i, j]^2 * z2 * z2eta / q^3 +
                   6 * dab[i, j]^2 * z2^2 / q^4
    end

    fhs = sm * (3 * z1 * z2 / q + z2^3 / (z3 * q^2) +
          (z2^3 / z3^2 - z0) * log1p(-eta)) / z0

    fhc = 0.0
    for i in 1:n
        fhc += x[i] * (1 - m[i]) * log(gij[i, i])
    end

    aa, bb = _coefficients(sm)
    powers = [eta^j for j in 0:6]
    I1 = sum(aa[j + 1] * powers[j + 1] for j in 0:6)
    I2 = sum(bb[j + 1] * powers[j + 1] for j in 0:6)

    c1 = 1 / (1 +
        sm * (8 * eta - 2 * eta^2) / q^4 +
        (1 - sm) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q * (2 - eta))^2)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        term = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 += term * eij / T
        order2 += term * (eij / T)^2
    end

    fdsp = -2 * PI * rhoN * I1 * order1 -
           PI * rhoN * c1 * sm * I2 * order2
    fres = fhs + fhc + fdsp

    zhs = sm * (eta / q + 3 * z1 * z2 / (z0 * q^2) +
                z2^3 / z0 * (3 - eta) / q^3)

    zhc = 0.0
    for i in 1:n
        zhc += x[i] * (1 - m[i]) * eta / gij[i, i] * dg[i, i]
    end

    edI1 = sum(aa[j + 1] * (j + 1) * eta^j for j in 0:6)
    edI2 = sum(bb[j + 1] * (j + 1) * eta^j for j in 0:6)

    c2 = -c1^2 * (
        sm * (-4 * eta^2 + 20 * eta + 8) / q^5 +
        (1 - sm) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (q * (2 - eta))^3)

    zdsp = -2 * PI * rhoN * edI1 * order1 -
           PI * rhoN * order2 * sm * (c2 * I2 * eta + c1 * edI2)

    z = 1 + zhs + zhc + zdsp
    P = z * rhoN * KB * T * 1e30

    return (
        P=P,
        Z=z,
        fres=fres,
        rhoN=rhoN,
        eta=eta,
        d=d,
        gij=gij,
        zeta=(z0, z1, z2, z3),
        mbar=sm
    )
end

function _fixed_eval(T, rhoN, x, m, sigma, epsilon, kij)
    rhoN > 0 || throw(ArgumentError("density must be positive"))
    d = _diameters(T, sigma, epsilon)
    eta = rhoN * PI / 6 * sum(x .* m .* d.^3)
    return _evaluate_eta(T, eta, x, m, sigma, epsilon, kij)
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = vcat(
        10 .^ range(-14, log10(0.01), length=110),
        collect(range(0.01, ETA_MAX, length=650))
    )

    vals = Vector{Float64}(undef, length(grid))
    for i in eachindex(grid)
        vals[i] = _evaluate_eta(T, grid[i], x, m, sigma, epsilon, kij).P - P
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        a, b = grid[i], grid[i + 1]
        fa, fb = vals[i], vals[i + 1]

        if isfinite(fa) && fa == 0
            push!(roots, a)
        elseif isfinite(fa) && isfinite(fb) && fa * fb < 0
            lo, hi = a, b
            flo = fa

            for _ in 1:90
                mid = (lo + hi) / 2
                fm = _evaluate_eta(T, mid, x, m, sigma, epsilon, kij).P - P

                if abs(fm) < max(1e-8, abs(P) * 1e-12)
                    lo = hi = mid
                    break
                elseif flo * fm <= 0
                    hi = mid
                else
                    lo, flo = mid, fm
                end
            end

            push!(roots, (lo + hi) / 2)
        end
    end

    sort!(roots)
    unique_roots = Float64[]

    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1e-7 || continue
        z = _evaluate_eta(T, r, x, m, sigma, epsilon, kij).Z
        z > 0 && push!(unique_roots, r)
    end

    return unique_roots
end

function _select_eta(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    ph = phase isa Symbol ? String(phase) : String(phase)

    if ph == "vapor"
        return first(roots), true
    elseif ph == "liquid"
        return last(roots), true
    elseif ph == "stable"
        best = first(roots)
        bestg = Inf

        for r in roots
            q = _evaluate_eta(T, r, x, m, sigma, epsilon, kij)
            g = q.fres + q.Z - 1 - log(q.Z)

            if g < bestg
                best, bestg = r, g
            end
        end

        return best, true
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
end

function _lnphi(T, rhoN, x, m, sigma, epsilon, kij, base)
    n = length(x)
    deriv = zeros(n)

    for k in 1:n
        h = 2e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)

        xp[k] += h
        xm[k] = max(xm[k] - h, 1e-12)

        fp = _fixed_eval(T, rhoN, xp, m, sigma, epsilon, kij).fres
        fm = _fixed_eval(T, rhoN, xm, m, sigma, epsilon, kij).fres
        deriv[k] = (fp - fm) / (xp[k] - xm[k])
    end

    mu = [
        base.fres + base.Z - 1 + deriv[k] - dot(x, deriv)
        for k in 1:n
    ]

    return mu .- log(base.Z)
end

function _state_result(T, rhoN, x, m, sigma, epsilon, kij, base)
    lnphi = _lnphi(T, rhoN, x, m, sigma, epsilon, kij, base)

    hT = max(1e-3, 1e-5 * T)
    fp = _fixed_eval(T + hT, rhoN, x, m, sigma, epsilon, kij).fres
    fm = _fixed_eval(T - hT, rhoN, x, m, sigma, epsilon, kij).fres
    dfdt = (fp - fm) / (2 * hT)

    A = base.fres * R * T
    H = (-T * dfdt + base.Z - 1) * R * T

    # Residual entropy at the specified molar volume and temperature.
    S = (-T * dfdt - base.fres) * R

    rho = rhoN * 1e30 / NA

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=NaN,
        Z=base.Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        phi=exp.(lnphi),
        lnphi=lnphi,
        converged=true
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase="stable"
)
    T, xx, mm, ss, ee, kk =
        _vectors(T_K, x, m, sigma_A, epsilon_K, kij)

    P_Pa isa Real && isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("P_Pa must be positive"))

    M = Float64.(collect(molar_mass_g_mol))
    length(M) == length(xx) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(>(0.0), M) ||
        throw(ArgumentError("molar masses must be positive"))

    eta, ok = _select_eta(
        T, Float64(P_Pa), xx, mm, ss, ee, kk, phase
    )

    if !ok
        return (
            rho_mol_m3=NaN,
            rho_mass_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            phi=fill(NaN, length(xx)),
            lnphi=fill(NaN, length(xx)),
            converged=false
        )
    end

    base = _evaluate_eta(T, eta, xx, mm, ss, ee, kk)
    result = _state_result(T, base.rhoN, xx, mm, ss, ee, kk, base)
    massrho = result.rho_mol_m3 * dot(xx, M) / 1000

    return merge(result, (rho_mass_kg_m3=massrho,))
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xx, mm, ss, ee, kk =
        _vectors(T_K, x, m, sigma_A, epsilon_K, kij)

    rho_mol_m3 isa Real && isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    rhoN = Float64(rho_mol_m3) * NA * 1e-30
    base = _fixed_eval(T, rhoN, xx, mm, ss, ee, kk)

    return (
        P_Pa=base.P,
        Z=base.Z,
        Ares_J_mol=base.fres * R * T,
        converged=isfinite(base.P) && base.Z > 0
    )
end

function _bubble_at(P, T, x, m, sigma, epsilon, kij)
    el, ok1 = _select_eta(T, P, x, m, sigma, epsilon, kij, "liquid")
    ev, ok2 = _select_eta(T, P, x, m, sigma, epsilon, kij, "vapor")
    ok1 && ok2 || return nothing

    ql = _evaluate_eta(T, el, x, m, sigma, epsilon, kij)
    qv = _evaluate_eta(T, ev, x, m, sigma, epsilon, kij)

    ll = _lnphi(T, ql.rhoN, x, m, sigma, epsilon, kij, ql)
    lv = _lnphi(T, qv.rhoN, x, m, sigma, epsilon, kij, qv)

    lk = log.(x) .+ ll .- lv
    r = log(sum(exp.(lk)))

    return (
        residual=r,
        eta_l=el,
        eta_v=ev,
        ql=ql,
        qv=qv,
        lk=lk
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mm, ss, ee, kk =
        _vectors(T_K, x_liquid, m, sigma_A, epsilon_K, kij)

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))
    all(x .> 0) ||
        throw(ArgumentError("bubble composition must be interior"))

    M = Float64.(collect(molar_mass_g_mol))
    length(M) == 2 ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(>(0.0), M) ||
        throw(ArgumentError("molar masses must be positive"))

    pressures = 10 .^ range(-2, 9, length=90)
    previous = nothing
    bracket = nothing

    for P in pressures
        current = _bubble_at(P, T, x, mm, ss, ee, kk)
        current === nothing && continue

        if previous !== nothing &&
           previous.residual * current.residual <= 0
            bracket = (previous, current)
            break
        end

        previous = (P=P, data=current)
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    lo = bracket[1].P
    hi = bracket[2].P
    flo = bracket[1].data.residual
    best = bracket[1].data

    for _ in 1:70
        mid = sqrt(lo * hi)
        cur = _bubble_at(mid, T, x, mm, ss, ee, kk)
        cur === nothing && break

        best = cur

        if abs(cur.residual) < 1e-9
            lo = hi = mid
            break
        elseif flo * cur.residual <= 0
            hi = mid
        else
            lo = mid
            flo = cur.residual
        end
    end

    P = sqrt(lo * hi)
    final = _bubble_at(P, T, x, mm, ss, ee, kk)
    final === nothing && (final = best)

    y = exp.(final.lk)
    y ./= sum(y)

    rhoL = final.ql.rhoN * 1e30 / NA
    rhoV = final.qv.rhoN * 1e30 / NA

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=rhoL,
        rho_vapor_mol_m3=rhoV,
        converged=isfinite(P) && abs(final.residual) < 1e-6
    )
end

end