module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const RGAS = 8.31446261815324
const NAV = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74048

# Rows correspond to powers zero through six. Columns are the
# zero-, first-, and second-chain-length coefficients.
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
    -21.00357681484648   -17.21547164777212    20.64207597439724
     26.85564136266150   192.67226446524950   -38.80443005206285
    206.55133840661880  -161.82646164876480    93.62677407701460
   -355.60235612207950  -165.20769345556070   -29.66690558514725
]

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("PC-SAFT submission supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(isfinite, mv) &&
        all(isfinite, sv) && all(isfinite, ev) ||
        throw(ArgumentError("component inputs must be finite"))
    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 && isfinite(sx) ||
        throw(ArgumentError("composition must have a positive finite sum"))
    xv ./= sx
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an ncomponent by ncomponent matrix"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    scale = max(1.0, maximum(abs.(K)))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 * scale ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(K))) <= 1.0e-12 * scale ||
        throw(ArgumentError("the diagonal of kij must be zero"))
    for i in 1:n
        K[i, i] = 0.0
    end

    return T, xv, mv, sv, ev, K
end

function _validate_molar_mass(molar_mass_g_mol, n)
    M = Float64.(collect(molar_mass_g_mol))
    length(M) == n ||
        throw(ArgumentError("molar_mass_g_mol must match the component count"))
    all(isfinite, M) && all(v -> v > 0.0, M) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    return M
end

function _model_parameters(T, x, m, sigma, epsilon, kij)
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

    mbar = dot(x, m)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for q in 1:7
        a[q] = ACOEF[q, 1] + f1 * ACOEF[q, 2] + f2 * ACOEF[q, 3]
        b[q] = BCOEF[q, 1] + f1 * BCOEF[q, 2] + f2 * BCOEF[q, 3]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        base = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        eT = epsilonij[i, j] / T
        order1 += base * eT
        order2 += base * eT^2
    end

    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        xm = x[i] * m[i]
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    return (; d, dij, mbar, a, b, order1, order2, s0, s1, s2, s3)
end

function _kernel(T, rho_mol, x, m, sigma, epsilon, kij)
    isfinite(rho_mol) && rho_mol > 0.0 || return nothing
    p = _model_parameters(T, x, m, sigma, epsilon, kij)
    number_density = rho_mol * NAV / ANGSTROM3_PER_M3
    c = (pi / 6.0) * number_density

    z0 = c * p.s0
    z1 = c * p.s1
    z2 = c * p.s2
    eta = c * p.s3
    isfinite(eta) && eta > 0.0 && eta < ETA_LIMIT || return nothing
    oms = 1.0 - eta

    n = length(x)
    gij = Matrix{Float64}(undef, n, n)
    dg_deta = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        dz = p.dij[i, j] * z2
        gij[i, j] =
            1.0 / oms + 3.0 * dz / oms^2 + 2.0 * dz^2 / oms^3
        dg_deta[i, j] =
            1.0 / oms^2 +
            3.0 * p.dij[i, j] * z2 * (1.0 + eta) /
                (eta * oms^3) +
            (p.dij[i, j] * z2 / oms^2)^2 *
                (4.0 + 2.0 * eta) / eta
    end

    ahs_segment =
        (3.0 * z1 * z2 / oms +
         z2^3 / (eta * oms^2) +
         (z2^3 / eta^2 - z0) * log1p(-eta)) / z0
    ahs = p.mbar * ahs_segment

    ahc = 0.0
    for i in 1:n
        ahc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    edI1 = 0.0
    edI2 = 0.0
    power = 1.0
    for q in 0:6
        I1 += p.a[q + 1] * power
        I2 += p.b[q + 1] * power
        edI1 += p.a[q + 1] * (q + 1) * power
        edI2 += p.b[q + 1] * (q + 1) * power
        power *= eta
    end

    C1den =
        1.0 +
        p.mbar * (8.0 * eta - 2.0 * eta^2) / oms^4 +
        (1.0 - p.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (oms * (2.0 - eta))^2
    C1 = 1.0 / C1den
    C2 =
        -C1^2 * (
            p.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / oms^5 +
            (1.0 - p.mbar) *
            (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
            (oms * (2.0 - eta))^3
        )

    adisp =
        -2.0 * pi * number_density * I1 * p.order1 -
        pi * number_density * p.mbar * C1 * I2 * p.order2
    ares = ahs + ahc + adisp

    Zhs =
        p.mbar * (
            eta / oms +
            3.0 * z1 * z2 / (z0 * oms^2) +
            z2^3 * (3.0 - eta) / (z0 * oms^3)
        )

    Zhc = 0.0
    for i in 1:n
        Zhc += x[i] * (1.0 - m[i]) *
               eta * dg_deta[i, i] / gij[i, i]
    end

    Zdisp =
        -2.0 * pi * number_density * edI1 * p.order1 -
        pi * number_density * p.order2 * p.mbar *
        (C2 * I2 * eta + C1 * edI2)

    Z = 1.0 + Zhs + Zhc + Zdisp
    all(isfinite, (ares, Z, eta)) || return nothing
    return (; ares, Z, eta)
end

function _rho_upper(T, x, m, sigma, epsilon, kij)
    p = _model_parameters(T, x, m, sigma, epsilon, kij)
    factor = (pi / 6.0) * NAV / ANGSTROM3_PER_M3 * p.s3
    return ETA_LIMIT * (1.0 - 1.0e-10) / factor
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    k = _kernel(T, rho, x, m, sigma, epsilon, kij)
    k === nothing && return NaN
    return rho * RGAS * T * k.Z
end

function _bisect_density(T, P, x, m, sigma, epsilon, kij,
                         lo, hi, flo, fhi)
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    end
    for _ in 1:120
        mid = sqrt(lo * hi)
        fm = _pressure_raw(T, mid, x, m, sigma, epsilon, kij) - P
        isfinite(fm) || return NaN
        if abs(fm) <= 1.0e-10 * max(P, 1.0) ||
           abs(hi - lo) <= 1.0e-11 * max(mid, 1.0)
            return mid
        end
        if (flo < 0.0 && fm > 0.0) || (flo > 0.0 && fm < 0.0)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return sqrt(lo * hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    rmax = _rho_upper(T, x, m, sigma, epsilon, kij)
    rmin = max(P / (RGAS * T) * 1.0e-10, 1.0e-14)
    isfinite(rmax) && rmax > rmin || return Float64[]

    roots = Float64[]
    qgrid = range(log(rmin), log(rmax), length=280)
    rprev = exp(first(qgrid))
    fprev = _pressure_raw(T, rprev, x, m, sigma, epsilon, kij) - P

    for q in Iterators.drop(qgrid, 1)
        rcur = exp(q)
        fcur = _pressure_raw(T, rcur, x, m, sigma, epsilon, kij) - P
        if isfinite(fprev) && isfinite(fcur)
            if fcur == 0.0
                push!(roots, rcur)
            elseif fprev == 0.0
                push!(roots, rprev)
            elseif (fprev < 0.0 && fcur > 0.0) ||
                   (fprev > 0.0 && fcur < 0.0)
                root = _bisect_density(
                    T, P, x, m, sigma, epsilon, kij,
                    rprev, rcur, fprev, fcur
                )
                isfinite(root) && push!(roots, root)
            end
        end
        rprev = rcur
        fprev = fcur
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-7 * max(r, 1.0)
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    isfinite(Z) && Z > 0.0 || return nothing
    ncomp = length(x)

    function extensive_residual(nvec)
        nt = sum(nvec)
        nt > 0.0 || return NaN
        xt = nvec ./ nt
        kt = _kernel(T, rho * nt, xt, m, sigma, epsilon, kij)
        kt === nothing && return NaN
        return nt * kt.ares
    end

    base_n = copy(x)
    f0 = extensive_residual(base_n)
    isfinite(f0) || return nothing
    mu = Vector{Float64}(undef, ncomp)
    h = 1.0e-5

    for k in 1:ncomp
        if base_n[k] > 2.1 * h
            nm2 = copy(base_n); nm2[k] -= 2.0 * h
            nm1 = copy(base_n); nm1[k] -= h
            np1 = copy(base_n); np1[k] += h
            np2 = copy(base_n); np2[k] += 2.0 * h
            fm2 = extensive_residual(nm2)
            fm1 = extensive_residual(nm1)
            fp1 = extensive_residual(np1)
            fp2 = extensive_residual(np2)
            all(isfinite, (fm2, fm1, fp1, fp2)) || return nothing
            mu[k] = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
        else
            f = Vector{Float64}(undef, 5)
            f[1] = f0
            for j in 1:4
                np = copy(base_n)
                np[k] += j * h
                f[j + 1] = extensive_residual(np)
            end
            all(isfinite, f) || return nothing
            mu[k] =
                (-25.0 * f[1] + 48.0 * f[2] - 36.0 * f[3] +
                 16.0 * f[4] - 3.0 * f[5]) / (12.0 * h)
        end
    end

    result = mu .- log(Z)
    all(isfinite, result) || return nothing
    return result
end

function _phase_core(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    selected = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        scores = Float64[]
        for rho in roots
            k = _kernel(T, rho, x, m, sigma, epsilon, kij)
            k === nothing && return nothing
            # Terms depending only on T and composition cancel between roots.
            push!(scores, log(rho) + k.ares + k.Z)
        end
        roots[argmin(scores)]
    end

    k = _kernel(T, selected, x, m, sigma, epsilon, kij)
    k === nothing && return nothing
    lnphi = _lnphi(T, selected, x, m, sigma, epsilon, kij, k.Z)
    lnphi === nothing && return nothing
    return (; rho=selected, Z=k.Z, ares=k.ares, lnphi)
end

function _temperature_log_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4
    vals = Vector{Float64}(undef, 4)
    multipliers = (exp(-2.0 * h), exp(-h), exp(h), exp(2.0 * h))
    for j in 1:4
        k = _kernel(T * multipliers[j], rho, x, m, sigma, epsilon, kij)
        k === nothing && return NaN
        vals[j] = k.ares
    end
    return (vals[1] - 8.0 * vals[2] + 8.0 * vals[3] - vals[4]) /
           (12.0 * h)
end

function _pressure_failure()
    return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
end

function _state_failure(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. External
units are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    try
        k = _kernel(T, rho, xv, mv, sv, ev, K)
        k === nothing && return _pressure_failure()
        Pcalc = rho * RGAS * T * k.Z
        all(isfinite, (Pcalc, k.Z, k.ares)) ||
            return _pressure_failure()
        return (
            P_Pa=Pcalc,
            Z=k.Z,
            Ares_J_mol=RGAS * T * k.ares,
            converged=true
        )
    catch
        return _pressure_failure()
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    M = _validate_molar_mass(molar_mass_g_mol, length(xv))
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    try
        state = _phase_core(T, P, xv, mv, sv, ev, K, phase_name)
        state === nothing && return _state_failure(length(xv))
        dadt_log =
            _temperature_log_derivative(T, state.rho, xv, mv, sv, ev, K)
        isfinite(dadt_log) && state.Z > 0.0 ||
            return _state_failure(length(xv))

        Ares = RGAS * T * state.ares
        Hres = RGAS * T * (-dadt_log + state.Z - 1.0)
        Sres = RGAS * (-dadt_log - state.ares + log(state.Z))
        phi = exp.(state.lnphi)
        rho_mass = state.rho * dot(xv, M) / 1000.0
        all(isfinite, (Ares, Hres, Sres, rho_mass)) &&
            all(isfinite, phi) || return _state_failure(length(xv))

        return (
            rho_mol_m3=state.rho,
            rho_mass_kg_m3=rho_mass,
            Z=state.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=state.lnphi,
            phi=phi,
            converged=true
        )
    catch
        return _state_failure(length(xv))
    end
end

function _logsum_weights(x, lnphiL, lnphiV)
    n = length(x)
    logw = fill(-Inf, n)
    for i in 1:n
        if x[i] > 0.0
            logw[i] = log(x[i]) + lnphiL[i] - lnphiV[i]
        end
    end
    mx = maximum(logw)
    isfinite(mx) || return nothing
    scaled = exp.(logw .- mx)
    ss = sum(scaled)
    isfinite(ss) && ss > 0.0 || return nothing
    logS = mx + log(ss)
    y = scaled ./ ss
    return logS, y
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    liquid = _phase_core(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = copy(x)
    vapor = nothing
    for _ in 1:80
        vapor = _phase_core(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        weights = _logsum_weights(x, liquid.lnphi, vapor.lnphi)
        weights === nothing && return nothing
        logS, ytarget = weights
        if maximum(abs.(ytarget .- y)) < 2.0e-10
            y = ytarget
            vapor = _phase_core(T, P, y, m, sigma, epsilon, kij, "vapor")
            vapor === nothing && return nothing
            weights = _logsum_weights(x, liquid.lnphi, vapor.lnphi)
            weights === nothing && return nothing
            logS, y = weights
            liquid.rho > 1.0001 * vapor.rho || return nothing
            return (
                residual=logS,
                y=y,
                rhoL=liquid.rho,
                rhoV=vapor.rho
            )
        end
        y .= 0.5 .* y .+ 0.5 .* ytarget
        y ./= sum(y)
    end
    return nothing
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _bubble_success(P, result)
    return (
        P_Pa=P,
        y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.rhoL,
        rho_vapor_mol_m3=result.rhoV,
        converged=true
    )
end

function _refine_bubble(T, x, m, sigma, epsilon, kij,
                        plo, phi, flo, fhi)
    best = nothing
    bestP = NaN
    for _ in 1:70
        pmid = sqrt(plo * phi)
        result = _bubble_residual(T, pmid, x, m, sigma, epsilon, kij)
        result === nothing && return _bubble_failure()
        fm = result.residual
        best = result
        bestP = pmid
        if abs(fm) < 2.0e-8 ||
           abs(log(phi / plo)) < 2.0e-9
            return _bubble_success(pmid, result)
        end
        if (flo < 0.0 && fm > 0.0) || (flo > 0.0 && fm < 0.0)
            phi = pmid
            fhi = fm
        else
            plo = pmid
            flo = fm
        end
    end
    best === nothing && return _bubble_failure()
    return abs(best.residual) < 1.0e-6 ?
           _bubble_success(bestP, best) : _bubble_failure()
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities. The returned vapor composition is normalized.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xv, mv, sv, ev, K =
        _validate_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    try
        rmax = _rho_upper(T, xv, mv, sv, ev, K)
        isfinite(rmax) && rmax > 0.0 || return _bubble_failure()
        pmin = 1.0e-8
        pmax = max(1.0e10, 100.0 * RGAS * T * rmax)
        isfinite(pmax) && pmax > pmin || return _bubble_failure()

        previousP = NaN
        previousF = NaN
        best = nothing
        bestP = NaN
        bestabs = Inf

        for q in range(log(pmin), log(pmax), length=360)
            P = exp(q)
            result = _bubble_residual(T, P, xv, mv, sv, ev, K)
            result === nothing && continue
            f = result.residual

            if abs(f) < bestabs
                bestabs = abs(f)
                best = result
                bestP = P
            end
            if abs(f) < 2.0e-8
                return _bubble_success(P, result)
            end
            if isfinite(previousF) &&
               ((previousF < 0.0 && f > 0.0) ||
                (previousF > 0.0 && f < 0.0))
                return _refine_bubble(
                    T, xv, mv, sv, ev, K,
                    previousP, P, previousF, f
                )
            end
            previousP = P
            previousF = f
        end

        if best !== nothing && bestabs < 1.0e-6
            return _bubble_success(bestP, best)
        end
        return _bubble_failure()
    catch
        return _bubble_failure()
    end
end

end