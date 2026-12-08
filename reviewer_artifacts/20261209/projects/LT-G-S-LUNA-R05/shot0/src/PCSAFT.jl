module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const π6 = π / 6.0

const ACOEF = [
    0.91056314451539  -0.30840169182720  -0.09061483509767
    0.63612814494991   0.18605311591713   0.45278428063920
    2.68613478913903  -2.50300472586548   0.59627007280101
  -26.5473624914884   21.4197936296668   -1.72418291311787
   97.7592087835073  -65.2558853303492   -4.13021125311661
 -159.591540865600   83.3186804808856   13.7766318697211
   91.2977740839123  -33.7469229307323   -8.67284703679646
]

const BCOEF = [
     0.72409469413165  -0.57554980753450   0.09768831158356
     2.23827918613800   0.69950955214436  -0.25575749816200
    -4.00258494846342   3.89256733901607  -9.15585615297321
   -21.0035768148465  -17.2154716477721   20.6420759743724
    26.8556413635569  192.672264465249   -38.8044300520629
   206.551338406619  -161.826461651029    93.6267740778066
  -355.602356122080  -165.207693461676   -29.6669055851473
]

function _validate(T, x, m, sigma, eps, kij; P=nothing, masses=nothing)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive and finite"))
    P === nothing || (isfinite(P) && P > 0 || throw(ArgumentError("pressure must be positive and finite")))

    n = length(x)
    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(eps) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    masses === nothing || length(masses) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, x) && all(isfinite, m) && all(isfinite, sigma) &&
        all(isfinite, eps) || throw(ArgumentError("all numerical inputs must be finite"))
    masses === nothing || (all(isfinite, masses) || throw(ArgumentError("molar masses must be finite")))

    all(v -> v > 0, m) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, sigma) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, eps) || throw(ArgumentError("epsilon_K values must be positive"))
    masses === nothing || (all(v -> v > 0, masses) || throw(ArgumentError("molar masses must be positive")))

    sx = sum(x)
    sx > 0 && isfinite(sx) || throw(ArgumentError("composition must have a positive finite sum"))
    all(v -> v >= 0, x) || throw(ArgumentError("composition entries must be nonnegative"))
    abs(sx - 1.0) <= 1e-7 || throw(ArgumentError("composition must be sum-normalized"))

    for i in 1:n
        abs(kij[i, i]) <= 1e-10 || throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(kij[i, j] - kij[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return Float64.(x) ./ sx, Float64.(m), Float64.(sigma), Float64.(eps),
           Float64.(kij)
end

function _effective(T, sigma, eps, kij)
    n = length(sigma)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* eps ./ T))
    sij = zeros(n, n)
    uij = zeros(n, n)
    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        uij[i, j] = sqrt(eps[i] * eps[j]) * (1 - kij[i, j])
    end
    return d, sij, uij
end

function _moments(rhoA, x, m, d)
    z0 = π6 * rhoA * sum(x .* m)
    z1 = π6 * rhoA * sum(x .* m .* d)
    z2 = π6 * rhoA * sum(x .* m .* d.^2)
    z3 = π6 * rhoA * sum(x .* m .* d.^3)
    return z0, z1, z2, z3
end

function _gij(z2, z3, d)
    n = length(d)
    g = zeros(n, n)
    q = 1 - z3
    for i in 1:n, j in 1:n
        dij = d[i] * d[j] / (d[i] + d[j])
        g[i, j] = 1 / q + 3 * dij * z2 / q^2 +
                  2 * (dij * z2)^2 / q^3
    end
    return g
end

function _coefficients(mbar)
    a = zeros(7)
    b = zeros(7)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] + q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] + q2 * BCOEF[i, 3]
    end
    return a, b
end

function _c1(eta, mbar)
    q = 1 - eta
    den = 1 + mbar * (8eta - 2eta^2) / q^4 +
          (1 - mbar) * (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
          (q * (2 - eta))^2
    return 1 / den
end

function _ares(T, rhoA, x, m, sigma, eps, kij)
    d, sij, uij = _effective(T, sigma, eps, kij)
    z0, z1, z2, z3 = _moments(rhoA, x, m, d)
    z3 < 1 || return NaN
    z0 > 0 || return NaN

    q = 1 - z3
    mbar = sum(x .* m)
    g = _gij(z2, z3, d)

    fhs = mbar * (
        3z1*z2/q + z2^3/(z3*q^2) +
        (z2^3/z3^2 - z0) * log(q)
    ) / z0

    fhc = 0.0
    for i in eachindex(x)
        fhc += x[i] * (1 - m[i]) * log(g[i, i])
    end

    a, b = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    for j in 0:6
        I1 += a[j+1] * z3^j
        I2 += b[j+1] * z3^j
    end

    order1 = 0.0
    order2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        qij = sij[i, j]^3 * m[i] * m[j]
        order1 += x[i] * x[j] * qij * uij[i, j] / T
        order2 += x[i] * x[j] * qij * (uij[i, j] / T)^2
    end

    fdsp = -2π * rhoA * I1 * order1 -
           π * rhoA * _c1(z3, mbar) * mbar * I2 * order2
    return fhs + fhc + fdsp
end

function _zres(T, rhoA, x, m, sigma, eps, kij)
    h = 2e-4
    fm2 = _ares(T, rhoA * exp(-2h), x, m, sigma, eps, kij)
    fm1 = _ares(T, rhoA * exp(-h), x, m, sigma, eps, kij)
    fp1 = _ares(T, rhoA * exp(h), x, m, sigma, eps, kij)
    fp2 = _ares(T, rhoA * exp(2h), x, m, sigma, eps, kij)
    return (fm2 - 8fm1 + 8fp1 - fp2) / (12h)
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    d, _, _ = _effective(T, sigma, eps, kij)
    segment_volume = π6 * sum(x .* m .* d.^3)
    rhoA = eta / segment_volume
    rho = rhoA / (N_A * 1e-30)
    zr = _zres(T, rhoA, x, m, sigma, eps, kij)
    return R * T * rho * (1 + zr)
end

function _root_candidates(T, P, x, m, sigma, eps, kij)
    etas = Float64[]
    for i in 0:280
        push!(etas, 10.0^(-14 + 13i/280))
    end
    for i in 1:420
        push!(etas, 0.1 + (0.7403 - 0.1) * i / 420)
    end

    vals = [_pressure_eta(T, e, x, m, sigma, eps, kij) - P for e in etas]
    roots = Float64[]

    for i in 1:length(etas)-1
        a, b = etas[i], etas[i+1]
        fa, fb = vals[i], vals[i+1]
        isfinite(fa) && isfinite(fb) || continue

        if fa == 0
            push!(roots, a)
        elseif fa * fb < 0
            lo, hi = a, b
            flo, fhi = fa, fb
            for _ in 1:90
                mid = 0.5 * (lo + hi)
                fm = _pressure_eta(T, mid, x, m, sigma, eps, kij) - P
                if !isfinite(fm)
                    hi = mid
                    continue
                end
                if abs(fm) < max(1e-5, 1e-11 * P) || hi - lo < 1e-11 * max(1, mid)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0
                    hi = mid
                    fhi = fm
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, 0.5 * (lo + hi))
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) <= 1e-6 * max(r, 1e-8) && continue
        push!(unique_roots, r)
    end
    return unique_roots
end

function _composition_derivatives(T, rhoA, x, m, sigma, eps, kij, f)
    n = length(x)
    dfdx = zeros(n)
    for k in 1:n
        h = x[k] > 1e-7 ? 1e-5 : 1e-7
        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            dfdx[k] = (_ares(T, rhoA, xp, m, sigma, eps, kij) -
                        _ares(T, rhoA, xm, m, sigma, eps, kij)) / (2h)
        else
            xp = copy(x)
            xp[k] += h
            dfdx[k] = (_ares(T, rhoA, xp, m, sigma, eps, kij) - f) / h
        end
    end
    return dfdx
end

function _state_at_eta(T, eta, x, m, sigma, eps, kij; withphi=true)
    d, _, _ = _effective(T, sigma, eps, kij)
    rhoA = eta / (π6 * sum(x .* m .* d.^3))
    rho = rhoA / (N_A * 1e-30)
    f = _ares(T, rhoA, x, m, sigma, eps, kij)
    zr = _zres(T, rhoA, x, m, sigma, eps, kij)
    Z = 1 + zr

    hT = max(1e-3, 1e-4 * T)
    fm2 = _ares(T - 2hT, rhoA, x, m, sigma, eps, kij)
    fm1 = _ares(T - hT, rhoA, x, m, sigma, eps, kij)
    fp1 = _ares(T + hT, rhoA, x, m, sigma, eps, kij)
    fp2 = _ares(T + 2hT, rhoA, x, m, sigma, eps, kij)
    dfdt = (fm2 - 8fm1 + 8fp1 - fp2) / (12hT)

    Ares = R * T * f
    Hres = R * T * (-T * dfdt + zr)
    Sres = R * (-T * dfdt - f)

    lnphi = fill(NaN, length(x))
    if withphi && Z > 0
        dfdx = _composition_derivatives(T, rhoA, x, m, sigma, eps, kij, f)
        correction = sum(x .* dfdx)
        for k in eachindex(x)
            μres = f + zr + dfdx[k] - correction
            lnphi[k] = μres - log(Z)
        end
    end

    return (
        rho_mol_m3 = rho,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        eta = eta,
        converged = isfinite(rho) && isfinite(Z) && Z > 0
    )
end

function _select_root(roots, phase, T, P, x, m, sigma, eps, kij)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    bestg = Inf
    for eta in roots
        st = _state_at_eta(T, eta, x, m, sigma, eps, kij; withphi=false)
        if st.converged
            g = st.Ares_J_mol / (R*T) + st.Z - 1 - log(st.Z)
            if g < bestg
                bestg = g
                best = eta
            end
        end
    end
    return best
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    x, m, sigma, eps, kij = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij;
        P=P_Pa, masses=molar_mass_g_mol
    )
    ph = string(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _root_candidates(T_K, P_Pa, x, m, sigma, eps, kij)
    eta = _select_root(roots, ph, T_K, P_Pa, x, m, sigma, eps, kij)

    if !isfinite(eta)
        return (
            rho_mol_m3 = NaN, Z = NaN, Ares_J_mol = NaN,
            Hres_J_mol = NaN, Sres_J_mol_K = NaN,
            lnphi = fill(NaN, length(x)), phi = fill(NaN, length(x)),
            converged = false
        )
    end

    st = _state_at_eta(T_K, eta, x, m, sigma, eps, kij)
    massrho = st.rho_mol_m3 * sum(x .* molar_mass_g_mol) / 1000
    return merge(st, (mass_density_kg_m3 = massrho,))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    x, m, sigma, eps, kij = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    d, _, _ = _effective(T_K, sigma, eps, kij)
    rhoA = rho_mol_m3 * N_A * 1e-30
    eta = π6 * rhoA * sum(x .* m .* d.^3)
    eta < 0.7405 || throw(ArgumentError("density exceeds the physical packing limit"))

    P = _pressure_eta(T_K, eta, x, m, sigma, eps, kij)
    f = _ares(T_K, rhoA, x, m, sigma, eps, kij)
    zr = _zres(T_K, rhoA, x, m, sigma, eps, kij)
    return (
        P_Pa = P,
        Z = 1 + zr,
        Ares_J_mol = R * T_K * f,
        converged = isfinite(P) && isfinite(zr)
    )
end

function _bubble_value(T, P, x, m, sigma, eps, kij)
    roots = _root_candidates(T, P, x, m, sigma, eps, kij)
    length(roots) >= 2 || return nothing
    ηv, ηl = first(roots), last(roots)
    abs(ηl - ηv) > 1e-7 || return nothing

    vap = _state_at_eta(T, ηv, x, m, sigma, eps, kij)
    liq = _state_at_eta(T, ηl, x, m, sigma, eps, kij)
    all(isfinite, vap.lnphi) && all(isfinite, liq.lnphi) || return nothing

    K = exp.(liq.lnphi .- vap.lnphi)
    return sum(x .* K) - 1, ηl, ηv, K
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, m, sigma, eps, kij = _validate(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )
    length(x) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))
    all(x .> 0) || throw(ArgumentError("bubble-point liquid composition must be strictly positive"))

    pressures = [10.0^(-1 + 11i/100) for i in 0:100]
    bracket = nothing
    lastP = NaN
    lastF = NaN

    for P in pressures
        result = _bubble_value(T_K, P, x, m, sigma, eps, kij)
        result === nothing && continue
        f = result[1]
        if isfinite(lastF) && f * lastF <= 0
            bracket = (lastP, P)
            break
        end
        lastP, lastF = P, f
    end

    if bracket === nothing
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    lo, hi = bracket
    flo = _bubble_value(T_K, lo, x, m, sigma, eps, kij)[1]
    for _ in 1:70
        mid = sqrt(lo * hi)
        val = _bubble_value(T_K, mid, x, m, sigma, eps, kij)
        val === nothing && break
        fm = val[1]
        if abs(fm) < 1e-9
            lo = hi = mid
            break
        elseif flo * fm <= 0
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end

    P = sqrt(lo * hi)
    val = _bubble_value(T_K, P, x, m, sigma, eps, kij)
    val === nothing && return (
        P_Pa = NaN, y_vapor = fill(NaN, 2),
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        converged = false
    )

    _, ηl, ηv, K = val
    d, _, _ = _effective(T_K, sigma, eps, kij)
    ρlA = ηl / (π6 * sum(x .* m .* d.^3))
    ρvA = ηv / (π6 * sum(x .* m .* d.^3))
    y = x .* K
    y ./= sum(y)

    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = ρlA / (N_A * 1e-30),
        rho_vapor_mol_m3 = ρvA / (N_A * 1e-30),
        converged = true
    )
end

end