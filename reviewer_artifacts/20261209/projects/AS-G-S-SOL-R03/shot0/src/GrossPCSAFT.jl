module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

# Rows correspond to powers 0:6; columns are the 0, 1, and 2
# chain-length coefficients in Gross and Sadowski (2001), Table 1.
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
   206.551338406619    -161.826461648976      93.6267740770146
  -355.602356122079    -165.207693455561     -29.6669055851473
]

function _normalized_vector(v, name::AbstractString)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    any(a .< 0.0) && throw(ArgumentError("$name must be nonnegative"))
    s = sum(a)
    s > 0.0 || throw(ArgumentError("$name must have a positive sum"))
    return a ./ s
end

function _validate_inputs(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _normalized_vector(x, "composition")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))
    all(isfinite, mv) && all(mv .> 0.0) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(isfinite, sv) && all(sv .> 0.0) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(isfinite, ev) && all(ev .> 0.0) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(K))) <= 1.0e-12 ||
        throw(ArgumentError("the diagonal of kij must be zero"))

    return xv, mv, sv, ev, K
end

function _validate_molar_mass(mm, n)
    v = Float64.(collect(mm))
    length(v) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(isfinite, v) && all(v .> 0.0) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return v
end

@inline function _polyval7(c, eta)
    value = 0.0
    power = 1.0
    @inbounds for j in 1:7
        value += c[j] * power
        power *= eta
    end
    return value
end

@inline function _eta_poly_derivative(c, eta)
    # d(eta * sum(c[j+1] eta^j))/d eta
    value = 0.0
    power = 1.0
    @inbounds for j in 0:6
        value += (j + 1) * c[j + 1] * power
        power *= eta
    end
    return value
end

function _eos_terms(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 || throw(ArgumentError("molar density must be positive"))
    rho_num = rho_mol * N_A / ANGSTROM3_PER_M3
    n = length(x)

    d = similar(sigma)
    @inbounds for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    S0 = 0.0
    S1 = 0.0
    S2 = 0.0
    S3 = 0.0
    @inbounds for i in 1:n
        w = x[i] * m[i]
        S0 += w
        S1 += w * d[i]
        S2 += w * d[i]^2
        S3 += w * d[i]^3
    end

    c = pi * rho_num / 6.0
    z0 = c * S0
    z1 = c * S1
    z2 = c * S2
    eta = c * S3
    eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction is at or above close packing"))
    om = 1.0 - eta
    mbar = S0

    fac1 = 1.0 - 1.0 / mbar
    fac2 = fac1 * (1.0 - 2.0 / mbar)
    ac = Vector{Float64}(undef, 7)
    bc = Vector{Float64}(undef, 7)
    @inbounds for j in 1:7
        ac[j] = ACOEF[j, 1] + fac1 * ACOEF[j, 2] + fac2 * ACOEF[j, 3]
        bc[j] = BCOEF[j, 1] + fac1 * BCOEF[j, 2] + fac2 * BCOEF[j, 3]
    end
    I1 = _polyval7(ac, eta)
    I2 = _polyval7(bc, eta)

    order1 = 0.0
    order2 = 0.0
    @inbounds for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        redenergy = epsilonij / T
        order1 += common * redenergy
        order2 += common * redenergy^2
    end

    C1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    C1 = inv(C1den)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    # Algebraically equivalent to A.6, but arranged to avoid cancellation
    # at dilute conditions.
    ahs = 3.0 * c * S1 * S2 / (S0 * om) +
          c * S2^3 / (S3 * S0 * om^2) +
          (S2^3 / (S3^2 * S0) - 1.0) * log(om)

    ahc = mbar * ahs
    gdiag = Vector{Float64}(undef, n)
    dgdiag = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        q = 0.5 * d[i]
        g = inv(om) + 3.0 * q * z2 / om^2 +
            2.0 * (q * z2)^2 / om^3
        dg = inv(om^2) +
             3.0 * q * z2 * (1.0 + eta) / (eta * om^3) +
             (q * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
        gdiag[i] = g
        dgdiag[i] = dg
        ahc -= x[i] * (m[i] - 1.0) * log(g)
    end

    adisp = -2.0 * pi * rho_num * I1 * order1 -
            pi * rho_num * mbar * C1 * I2 * order2
    ares = ahc + adisp

    zhs = mbar * (
        eta / om +
        3.0 * c * S1 * S2 / (S0 * om^2) +
        c^2 * S2^3 * (3.0 - eta) / (S0 * om^3)
    )

    zhc = 0.0
    @inbounds for i in 1:n
        zhc += x[i] * (1.0 - m[i]) * eta * dgdiag[i] / gdiag[i]
    end

    d_eta_I1 = _eta_poly_derivative(ac, eta)
    d_eta_I2 = _eta_poly_derivative(bc, eta)
    zdsp = -2.0 * pi * rho_num * d_eta_I1 * order1 -
            pi * rho_num * order2 * mbar *
            (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + zhs + zhc + zdsp
    P = Z * rho_mol * R * T

    return (
        eta = eta,
        rho_num = rho_num,
        ares = ares,
        Z = Z,
        P = P
    )
end

@inline function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    S3 = 0.0
    @inbounds for i in eachindex(x)
        d = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        S3 += x[i] * m[i] * d^3
    end
    return eta * 6.0 / (pi * S3) * ANGSTROM3_PER_M3 / N_A
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    eta_grid = vcat(
        exp.(range(log(1.0e-10), log(0.02), length=190)),
        collect(range(0.0201, MAX_ETA, length=620))
    )

    roots = Float64[]
    eta_a = eta_grid[1]
    rho_a = _rho_from_eta(T, eta_a, x, m, sigma, epsilon)
    f_a = _eos_terms(T, rho_a, x, m, sigma, epsilon, kij).P - Ptarget

    for idx in 2:length(eta_grid)
        eta_b = eta_grid[idx]
        rho_b = _rho_from_eta(T, eta_b, x, m, sigma, epsilon)
        f_b = _eos_terms(T, rho_b, x, m, sigma, epsilon, kij).P - Ptarget

        if isfinite(f_a) && isfinite(f_b) &&
           (f_a == 0.0 || f_b == 0.0 || signbit(f_a) != signbit(f_b))
            lo = eta_a
            hi = eta_b
            flo = f_a
            if f_a == 0.0
                hi = lo
            elseif f_b != 0.0
                for unused in 1:90
                    mid = 0.5 * (lo + hi)
                    rho_mid = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                    fm = _eos_terms(T, rho_mid, x, m, sigma, epsilon, kij).P -
                         Ptarget
                    if abs(fm) <= max(1.0e-7, 1.0e-11 * Ptarget)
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
            end
            eta_root = 0.5 * (lo + hi)
            rho_root = _rho_from_eta(T, eta_root, x, m, sigma, epsilon)
            if isempty(roots) ||
               abs(rho_root - roots[end]) > 1.0e-7 * max(rho_root, roots[end])
                push!(roots, rho_root)
            end
        end

        eta_a = eta_b
        f_a = f_b
    end
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        rho = first(roots)
    elseif phase == "liquid"
        rho = last(roots)
    else
        best_g = Inf
        rho = first(roots)
        for candidate in roots
            q = _eos_terms(T, candidate, x, m, sigma, epsilon, kij)
            if q.Z > 0.0
                gres = q.ares + q.Z - 1.0 - log(q.Z)
                if gres < best_g
                    best_g = gres
                    rho = candidate
                end
            end
        end
    end

    q = _eos_terms(T, rho, x, m, sigma, epsilon, kij)
    ok = isfinite(rho) && isfinite(q.P) &&
         abs(q.P - P) <= max(1.0e-4, 2.0e-8 * P)
    return rho, ok
end

function _ares_only(T, rho, x, m, sigma, epsilon, kij)
    return _eos_terms(T, rho, x, m, sigma, epsilon, kij).ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _eos_terms(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0.0 || return fill(NaN, length(x))

    n = length(x)
    result = Vector{Float64}(undef, n)
    F0 = base.ares
    h = 1.0e-6

    @inbounds for k in 1:n
        if x[k] > 2.0h
            np = copy(x)
            nm = copy(x)
            np[k] += h
            nm[k] -= h
            ntp = 1.0 + h
            ntm = 1.0 - h
            xp = np ./ ntp
            xm = nm ./ ntm
            Fp = ntp * _ares_only(T, rho * ntp, xp, m, sigma, epsilon, kij)
            Fm = ntm * _ares_only(T, rho * ntm, xm, m, sigma, epsilon, kij)
            mures = (Fp - Fm) / (2.0h)
        else
            hf = 2.0e-7
            np = copy(x)
            np[k] += hf
            ntp = 1.0 + hf
            xp = np ./ ntp
            Fp = ntp * _ares_only(T, rho * ntp, xp, m, sigma, epsilon, kij)
            mures = (Fp - F0) / hf
        end
        result[k] = mures - log(base.Z)
    end
    return result
end

function _phasepoint(T, P, x, m, sigma, epsilon, kij, phase)
    rho, ok = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    if !ok
        return (rho = rho, lnphi = fill(NaN, length(x)), converged = false)
    end
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    return (rho = rho, lnphi = lp, converged = all(isfinite, lp))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density. External
units are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, K = _validate_inputs(
        Float64(T_K), x, m, sigma_A, epsilon_K, kij
    )
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    q = _eos_terms(Float64(T_K), rho, xv, mv, sv, ev, K)
    ok = isfinite(q.P) && isfinite(q.Z) && isfinite(q.ares)
    return (
        P_Pa = q.P,
        Z = q.Z,
        Ares_J_mol = R * Float64(T_K) * q.ares,
        converged = ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous pure-fluid or binary-mixture state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))
    xv, mv, sv, ev, K = _validate_inputs(T, x, m, sigma_A, epsilon_K, kij)
    _validate_molar_mass(molar_mass_g_mol, length(xv))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho, density_ok = _select_density(T, P, xv, mv, sv, ev, K, ph)
    if !density_ok
        return (
            rho_mol_m3 = rho,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = fill(NaN, length(xv)),
            phi = fill(NaN, length(xv)),
            converged = false
        )
    end

    q = _eos_terms(T, rho, xv, mv, sv, ev, K)
    dt = max(1.0e-3, 1.0e-4 * T)
    am = _ares_only(T - dt, rho, xv, mv, sv, ev, K)
    ap = _ares_only(T + dt, rho, xv, mv, sv, ev, K)
    da_dT = (ap - am) / (2.0 * dt)

    Ares = R * T * q.ares
    Hres = R * T * (-T * da_dT + q.Z - 1.0)
    Sres = R * (-T * da_dT - q.ares + log(q.Z))
    lp = _lnphi(T, rho, xv, mv, sv, ev, K)
    phi = exp.(lp)

    ok = density_ok && q.Z > 0.0 &&
         all(isfinite, (rho, q.Z, Ares, Hres, Sres)) &&
         all(isfinite, lp)

    return (
        rho_mol_m3 = rho,
        Z = q.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lp,
        phi = phi,
        converged = ok
    )
end

function _pure_saturation(T, idx, m, sigma, epsilon, kij)
    xv = [1.0]
    mv = [m[idx]]
    sv = [sigma[idx]]
    ev = [epsilon[idx]]
    K = zeros(1, 1)

    function sat_value(P)
        roots = _density_roots(T, P, xv, mv, sv, ev, K)
        length(roots) >= 2 || return nothing
        rv = first(roots)
        rl = last(roots)
        rl > 1.001 * rv || return nothing
        qv = _eos_terms(T, rv, xv, mv, sv, ev, K)
        ql = _eos_terms(T, rl, xv, mv, sv, ev, K)
        qv.Z > 0.0 && ql.Z > 0.0 || return nothing
        gv = qv.ares + qv.Z - 1.0 - log(qv.Z)
        gl = ql.ares + ql.Z - 1.0 - log(ql.Z)
        return gl - gv, rl, rv
    end

    pressures = exp.(range(log(10.0), log(2.0e8), length=100))
    previous = nothing
    previous_P = NaN

    for P in pressures
        current = sat_value(P)
        if current !== nothing
            if previous !== nothing &&
               signbit(previous[1]) != signbit(current[1])
                lo = previous_P
                hi = P
                flo = previous[1]
                for unused in 1:65
                    mid = sqrt(lo * hi)
                    sm = sat_value(mid)
                    if sm === nothing
                        lo = mid
                        continue
                    end
                    fm = sm[1]
                    if abs(fm) < 1.0e-10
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
                Ps = sqrt(lo * hi)
                final = sat_value(Ps)
                final === nothing && return nothing
                return (P = Ps, rho_l = final[2], rho_v = final[3])
            end
            previous = current
            previous_P = P
        end
    end
    return nothing
end

function _bubble_attempt(T, x, m, sigma, epsilon, kij, P0, y0)
    P = clamp(P0, 10.0, 2.0e9)
    y = copy(y0)
    y ./= sum(y)
    best_score = Inf
    best = nothing

    for unused in 1:140
        liquid = _phasepoint(T, P, x, m, sigma, epsilon, kij, "liquid")
        vapor = _phasepoint(T, P, y, m, sigma, epsilon, kij, "vapor")
        if !(liquid.converged && vapor.converged)
            P = clamp(P * 1.25, 10.0, 2.0e9)
            continue
        end

        logK = liquid.lnphi .- vapor.lnphi
        lt = log.(x) .+ logK
        shift = maximum(lt)
        logS = shift + log(sum(exp.(lt .- shift)))
        ytarget = exp.(lt .- logS)

        eqres = log.(x) .+ liquid.lnphi .- log.(y) .- vapor.lnphi
        score = max(abs(logS), maximum(abs.(eqres)))
        separated = abs(liquid.rho - vapor.rho) >
                    1.0e-4 * max(liquid.rho, vapor.rho)

        if score < best_score && separated
            best_score = score
            best = (
                P_Pa = P,
                y_vapor = copy(y),
                rho_liquid_mol_m3 = liquid.rho,
                rho_vapor_mol_m3 = vapor.rho,
                converged = false,
                score = score
            )
        end

        if score < 2.0e-8 && separated
            return (
                P_Pa = P,
                y_vapor = y ./ sum(y),
                rho_liquid_mol_m3 = liquid.rho,
                rho_vapor_mol_m3 = vapor.rho,
                converged = true,
                score = score
            )
        end

        P = clamp(P * exp(0.55 * clamp(logS, -2.5, 2.5)), 10.0, 2.0e9)
        logy = 0.45 .* log.(y) .+ 0.55 .* log.(ytarget)
        y = exp.(logy .- maximum(logy))
        y ./= sum(y)
    end

    if best === nothing
        return (
            P_Pa = P,
            y_vapor = y,
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false,
            score = Inf
        )
    end
    return best
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. The result reports `converged=false` when no separated
liquid and vapor solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    x, mv, sv, ev, K = _validate_inputs(
        T, x_liquid, m, sigma_A, epsilon_K, kij
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    # Pure endpoints are useful and have a well-defined saturation limit.
    if x[1] <= 1.0e-14 || x[2] <= 1.0e-14
        idx = x[1] > x[2] ? 1 : 2
        sat = _pure_saturation(T, idx, mv, sv, ev, K)
        if sat === nothing
            return (
                P_Pa = NaN,
                y_vapor = copy(x),
                rho_liquid_mol_m3 = NaN,
                rho_vapor_mol_m3 = NaN,
                converged = false
            )
        end
        return (
            P_Pa = sat.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = sat.rho_l,
            rho_vapor_mol_m3 = sat.rho_v,
            converged = true
        )
    end

    volatility = exp.(-ev ./ T)
    y0 = x .* volatility
    y0 ./= sum(y0)

    guesses = Float64[1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8]
    sat1 = _pure_saturation(T, 1, mv, sv, ev, K)
    sat2 = _pure_saturation(T, 2, mv, sv, ev, K)
    if sat1 !== nothing && sat2 !== nothing
        Pideal = x[1] * sat1.P + x[2] * sat2.P
        yideal = [x[1] * sat1.P, x[2] * sat2.P]
        yideal ./= sum(yideal)
        y0 = yideal
        pushfirst!(guesses, Pideal)
    end

    best = nothing
    best_score = Inf
    for P0 in guesses
        trial = _bubble_attempt(T, x, mv, sv, ev, K, P0, y0)
        if trial.converged
            return (
                P_Pa = trial.P_Pa,
                y_vapor = trial.y_vapor,
                rho_liquid_mol_m3 = trial.rho_liquid_mol_m3,
                rho_vapor_mol_m3 = trial.rho_vapor_mol_m3,
                converged = true
            )
        elseif trial.score < best_score
            best_score = trial.score
            best = trial
        end
    end

    if best === nothing
        return (
            P_Pa = NaN,
            y_vapor = copy(y0),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end
    return (
        P_Pa = best.P_Pa,
        y_vapor = best.y_vapor,
        rho_liquid_mol_m3 = best.rho_liquid_mol_m3,
        rho_vapor_mol_m3 = best.rho_vapor_mol_m3,
        converged = false
    )
end

end