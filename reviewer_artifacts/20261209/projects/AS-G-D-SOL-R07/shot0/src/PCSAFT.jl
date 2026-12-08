module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ETA_MAX = 0.7403

const ACOEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEFF = [
     0.72409469413165   -0.57554980753450    0.09768831158356
     2.23827918609380    0.69950955214436   -0.25575749816100
    -4.00258494846342    3.89256733895307   -9.15585615297321
   -21.0035768148465   -17.2154716477721    20.6420759743972
    26.8556413388465   192.672264465249    -38.8044300510629
   206.551338406619   -161.826461648765     93.6267740770146
  -355.602356122079   -165.207693455561    -29.6669055851473
]

function _as_vector(v, name::AbstractString)
    out = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must be a real vector"))
    end
    isempty(out) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, out) || throw(ArgumentError("$name must contain finite values"))
    return out
end

function _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xv = _as_vector(x, "x")
    mv = _as_vector(m, "m")
    sv = _as_vector(sigma_A, "sigma_A")
    ev = _as_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))

    all(>(0.0), mv) || throw(ArgumentError("all segment numbers must be positive"))
    all(>(0.0), sv) || throw(ArgumentError("all segment diameters must be positive"))
    all(>(0.0), ev) || throw(ArgumentError("all energy parameters must be positive"))
    all(>=(0.0), xv) || throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 || throw(ArgumentError("composition has zero sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a real matrix"))
    end
    size(K) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(abs(K[i, i]) <= 1.0e-12 for i in 1:n) ||
        throw(ArgumentError("the diagonal of kij must be zero"))
    for i in 1:n
        K[i, i] = 0.0
    end

    return T, xv, mv, sv, ev, K
end

function _validate_molar_mass(molar_mass_g_mol, n::Int)
    M = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(M) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(>(0.0), M) || throw(ArgumentError("molar masses must be positive"))
    return M
end

function _diameters(T, sigma, epsilon)
    return sigma .* (one(T) .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficient_vectors(mbar)
    q1 = one(mbar) - inv(mbar)
    q2 = q1 * (one(mbar) - 2.0 / mbar)
    a = ACOEFF[:, 1] .+ q1 .* ACOEFF[:, 2] .+ q2 .* ACOEFF[:, 3]
    b = BCOEFF[:, 1] .+ q1 .* BCOEFF[:, 2] .+ q2 .* BCOEFF[:, 3]
    return a, b
end

function _cross_sums(x, m, sigma, epsilon, kij, T)
    n = length(x)
    first = zero(x[1] * T)
    second = zero(x[1] * T)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        first += w * eij / T
        second += w * (eij / T)^2
    end
    return first, second
end

function _ares_raw(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol_m3 * AVOGADRO * 1.0e-30

    b0 = sum(x .* m)
    b1 = sum(x .* m .* d)
    b2 = sum(x .* m .* d.^2)
    b3 = sum(x .* m .* d.^3)
    eta = (pi / 6.0) * rho_number * b3
    zms = one(eta) - eta
    mbar = b0

    uhs = 3.0 * b1 * b2 / (b0 * b3)
    qhs = b2^3 / (b0 * b3^2)
    ahs = uhs * eta / zms +
          qhs * eta / zms^2 +
          (qhs - one(qhs)) * log1p(-eta)

    chain_sum = zero(eta)
    ratio23 = b2 / b3
    for i in eachindex(x)
        lij = 0.5 * d[i] * ratio23
        gii = inv(zms) + 3.0 * lij * eta / zms^2 +
              2.0 * (lij * eta)^2 / zms^3
        chain_sum += x[i] * (m[i] - 1.0) * log(gii)
    end
    ahc = mbar * ahs - chain_sum

    avec, bvec = _coefficient_vectors(mbar)
    I1 = zero(eta)
    I2 = zero(eta)
    epow = one(eta)
    for k in 1:7
        I1 += avec[k] * epow
        I2 += bvec[k] * epow
        epow *= eta
    end

    c1den = one(eta) +
        mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
        (one(mbar) - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (zms * (2.0 - eta))^2
    C1 = inv(c1den)

    order1, order2 = _cross_sums(x, m, sigma, epsilon, kij, T)
    adisp = -2.0 * pi * rho_number * I1 * order1 -
            pi * rho_number * mbar * C1 * I2 * order2

    return ahc + adisp
end

function _pressure_raw(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol_m3 * AVOGADRO * 1.0e-30

    b0 = sum(x .* m)
    b1 = sum(x .* m .* d)
    b2 = sum(x .* m .* d.^2)
    b3 = sum(x .* m .* d.^3)
    eta = (pi / 6.0) * rho_number * b3
    zms = 1.0 - eta
    mbar = b0

    uhs = 3.0 * b1 * b2 / (b0 * b3)
    qhs = b2^3 / (b0 * b3^2)
    Zhs = mbar * (
        eta / zms +
        uhs * eta / zms^2 +
        qhs * eta^2 * (3.0 - eta) / zms^3
    )

    ratio23 = b2 / b3
    Zchain = 0.0
    for i in eachindex(x)
        lij = 0.5 * d[i] * ratio23
        gii = inv(zms) + 3.0 * lij * eta / zms^2 +
              2.0 * (lij * eta)^2 / zms^3
        dg = inv(zms)^2 +
             3.0 * lij * (inv(zms)^2 + 2.0 * eta / zms^3) +
             4.0 * lij^2 * eta / zms^3 +
             6.0 * lij^2 * eta^2 / zms^4
        Zchain += x[i] * (1.0 - m[i]) * eta * dg / gii
    end

    avec, bvec = _coefficient_vectors(mbar)
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    epow = 1.0
    for j in 0:6
        d_eta_I1 += avec[j + 1] * (j + 1) * epow
        d_eta_I2 += bvec[j + 1] * (j + 1) * epow
        I2 += bvec[j + 1] * eta^j
        epow *= eta
    end

    c1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (zms * (2.0 - eta))^2
    C1 = inv(c1den)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    )

    order1, order2 = _cross_sums(x, m, sigma, epsilon, kij, T)
    Zdisp = -2.0 * pi * rho_number * d_eta_I1 * order1 -
            pi * rho_number * mbar * order2 *
            (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + Zhs + Zchain + Zdisp
    P = rho_mol_m3 * R_GAS * T * Z
    ares = _ares_raw(T, rho_mol_m3, x, m, sigma, epsilon, kij)

    return (P_Pa=P, Z=Z, ares=ares, eta=eta)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    result = Vector{Float64}(undef, n)
    h = 1.0e-20
    for k in 1:n
        amounts = ComplexF64.(x)
        amounts[k] += complex(0.0, h)
        ntotal = sum(amounts)
        xc = amounts ./ ntotal
        rhoc = complex(rho) * ntotal
        total_ares = ntotal *
            _ares_raw(complex(T), rhoc, xc, m, sigma, epsilon, kij)
        mu_res_over_RT = imag(total_ares) / h
        result[k] = mu_res_over_RT - log(Z)
    end
    return result
end

function _caloric_properties(T, rho, x, m, sigma, epsilon, kij, Z, ares)
    hstep = 1.0e-20
    ac = _ares_raw(
        complex(T, hstep),
        complex(rho),
        ComplexF64.(x),
        m,
        sigma,
        epsilon,
        kij,
    )
    dadt = imag(ac) / hstep
    Hres = R_GAS * T * (-T * dadt + Z - 1.0)
    Sres = R_GAS * (-T * dadt - ares + log(Z))
    return Hres, Sres
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    eta_per_density =
        (pi / 6.0) * AVOGADRO * 1.0e-30 * sum(x .* m .* d.^3)

    loggrid = exp.(range(log(1.0e-12), log(0.05), length=140))
    densegrid = collect(range(0.0505, ETA_MAX, length=300))
    etagrid = vcat(loggrid, densegrid)

    roots = Float64[]
    previous_eta = etagrid[1]
    previous_rho = previous_eta / eta_per_density
    previous_f = _pressure_raw(
        T, previous_rho, x, m, sigma, epsilon, kij
    ).P_Pa - target_P

    for eta in etagrid[2:end]
        rho = eta / eta_per_density
        f = _pressure_raw(T, rho, x, m, sigma, epsilon, kij).P_Pa - target_P

        if isfinite(previous_f) && isfinite(f) &&
           (f == 0.0 || previous_f == 0.0 || signbit(f) != signbit(previous_f))
            lo = previous_rho
            hi = rho
            flo = previous_f
            fhi = f

            if previous_f == 0.0
                root = previous_rho
            elseif f == 0.0
                root = rho
            else
                root = 0.5 * (lo + hi)
                for _ in 1:100
                    root = 0.5 * (lo + hi)
                    fm = _pressure_raw(
                        T, root, x, m, sigma, epsilon, kij
                    ).P_Pa - target_P
                    if !isfinite(fm)
                        hi = root
                        continue
                    end
                    if abs(fm) <= 1.0e-10 * max(target_P, 1.0) ||
                       (hi - lo) <= 1.0e-12 * max(root, 1.0)
                        break
                    end
                    if signbit(fm) == signbit(flo)
                        lo = root
                        flo = fm
                    else
                        hi = root
                        fhi = fm
                    end
                end
            end

            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-7 * max(root, roots[end], 1.0)
                push!(roots, root)
            end
        end

        previous_eta = eta
        previous_rho = rho
        previous_f = f
    end

    sort!(roots)
    return roots
end

function _failed_state(n::Int)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density. External units
are kelvin, mol/m^3, pascal, and joule/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)
    T, xv, mv, sv, ev, K =
        _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    raw = _pressure_raw(T, rho, xv, mv, sv, ev, K)
    ok = raw.eta > 0.0 && raw.eta < ETA_MAX &&
         isfinite(raw.P_Pa) && isfinite(raw.Z) && isfinite(raw.ares)

    return (
        P_Pa=raw.P_Pa,
        Z=raw.Z,
        Ares_J_mol=R_GAS * T * raw.ares,
        converged=ok,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"vapor"`,
`"liquid"`, or `"stable"`. The stable choice minimizes the molar Gibbs
energy among the available density roots at the specified composition.
"""
function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase,
)
    T, xv, mv, sv, ev, K =
        _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    M = _validate_molar_mass(molar_mass_g_mol, length(xv))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    isempty(roots) && return _failed_state(length(xv))

    rho = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        gibbs = Float64[]
        for r in roots
            raw_r = _pressure_raw(T, r, xv, mv, sv, ev, K)
            if raw_r.Z > 0.0 && isfinite(raw_r.ares)
                push!(gibbs, raw_r.ares + raw_r.Z - 1.0 - log(raw_r.Z))
            else
                push!(gibbs, Inf)
            end
        end
        roots[argmin(gibbs)]
    end

    raw = _pressure_raw(T, rho, xv, mv, sv, ev, K)
    if !(raw.Z > 0.0 && raw.eta < ETA_MAX &&
         isfinite(raw.P_Pa) && isfinite(raw.ares))
        return _failed_state(length(xv))
    end

    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K, raw.Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    Hres, Sres =
        _caloric_properties(T, rho, xv, mv, sv, ev, K, raw.Z, raw.ares)
    rho_mass = rho * sum(xv .* M) / 1000.0

    ok = abs(raw.P_Pa - P) <= 1.0e-7 * max(P, 1.0) &&
         all(isfinite, lnphi) && isfinite(Hres) && isfinite(Sres)

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho_mass,
        Z=raw.Z,
        Ares_J_mol=R_GAS * T * raw.ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok,
    )
end

function _phase_at_pressure(T, P, x, m, sigma, epsilon, kij, mode::Symbol)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    rho = mode === :vapor ? first(roots) : last(roots)
    raw = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    raw.Z > 0.0 || return nothing
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, raw.Z)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, lnphi=lnphi, roots=length(roots))
end

function _bubble_residual(T, P, x, ystart, m, sigma, epsilon, kij)
    liquid = _phase_at_pressure(T, P, x, m, sigma, epsilon, kij, :liquid)
    liquid === nothing && return nothing
    liquid.roots >= 2 || return nothing

    y = max.(Float64.(ystart), 1.0e-14)
    y ./= sum(y)
    last_vapor = nothing
    residual = NaN

    for _ in 1:60
        vapor = _phase_at_pressure(T, P, y, m, sigma, epsilon, kij, :vapor)
        vapor === nothing && return nothing

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
        terms = x .* exp.(logK)
        total = sum(terms)
        isfinite(total) && total > 0.0 || return nothing
        ycalc = terms ./ total

        residual = log(total)
        change = maximum(abs.(ycalc .- y))
        y .= 0.5 .* y .+ 0.5 .* ycalc
        y ./= sum(y)
        last_vapor = vapor

        if change < 2.0e-11
            vapor = _phase_at_pressure(T, P, y, m, sigma, epsilon, kij, :vapor)
            vapor === nothing && return nothing
            logK = clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0)
            terms = x .* exp.(logK)
            total = sum(terms)
            y .= terms ./ total
            residual = log(total)
            last_vapor = vapor
            break
        end
    end

    last_vapor === nothing && return nothing
    return (
        f=residual,
        y=copy(y),
        rho_liquid=liquid.rho,
        rho_vapor=last_vapor.rho,
    )
end

function _failed_bubble(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities. The liquid composition is normalized and returned vapor
composition follows the same component order.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, x, mv, sv, ev, K =
        _validate_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    all(>(0.0), x) ||
        throw(ArgumentError("binary bubble compositions must be strictly positive"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    pchar = R_GAS * maximum(ev) /
            (AVOGADRO * 1.0e-30 * minimum(sv)^3)
    pmin = max(1.0e-2, pchar * 1.0e-10)
    pmax = max(pmin * 1.0e6, pchar * 1.0e3)
    pressures = exp.(range(log(pmin), log(pmax), length=80))

    previous = nothing
    bracket = nothing
    best = nothing
    yguess = copy(x)

    for P in pressures
        trial = _bubble_residual(T, P, x, yguess, mv, sv, ev, K)
        if trial === nothing || !isfinite(trial.f)
            previous = nothing
            continue
        end

        yguess = trial.y
        record = (P=P, f=trial.f, y=trial.y,
                  rho_liquid=trial.rho_liquid,
                  rho_vapor=trial.rho_vapor)

        if best === nothing || abs(record.f) < abs(best.f)
            best = record
        end

        if previous !== nothing &&
           (record.f == 0.0 || previous.f == 0.0 ||
            signbit(record.f) != signbit(previous.f))
            bracket = (previous, record)
            break
        end
        previous = record
    end

    if bracket === nothing
        if best !== nothing && abs(best.f) < 1.0e-7
            return (
                P_Pa=best.P,
                y_vapor=best.y ./ sum(best.y),
                rho_liquid_mol_m3=best.rho_liquid,
                rho_vapor_mol_m3=best.rho_vapor,
                converged=true,
            )
        end
        return _failed_bubble(x)
    end

    lo, hi = bracket
    solution = abs(lo.f) < abs(hi.f) ? lo : hi

    for _ in 1:80
        logP = 0.5 * (log(lo.P) + log(hi.P))
        Pmid = exp(logP)
        ymid = 0.5 .* (lo.y .+ hi.y)
        trial = _bubble_residual(T, Pmid, x, ymid, mv, sv, ev, K)
        trial === nothing && return _failed_bubble(x)

        mid = (
            P=Pmid,
            f=trial.f,
            y=trial.y,
            rho_liquid=trial.rho_liquid,
            rho_vapor=trial.rho_vapor,
        )
        if abs(mid.f) < abs(solution.f)
            solution = mid
        end
        if abs(mid.f) < 1.0e-9 ||
           abs(log(hi.P / lo.P)) < 1.0e-10
            solution = mid
            break
        end
        if signbit(mid.f) == signbit(lo.f)
            lo = mid
        else
            hi = mid
        end
    end

    converged = abs(solution.f) < 1.0e-7 &&
                isfinite(solution.P) &&
                solution.rho_liquid > solution.rho_vapor

    return (
        P_Pa=solution.P,
        y_vapor=solution.y ./ sum(solution.y),
        rho_liquid_mol_m3=solution.rho_liquid,
        rho_vapor_mol_m3=solution.rho_vapor,
        converged=converged,
    )
end

end