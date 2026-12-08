module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.7405

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const ACOEF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _normalize_composition(x)
    xv = Float64.(collect(x))
    isempty(xv) && throw(ArgumentError("composition must not be empty"))
    all(isfinite, xv) || throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./ sx
end

function _validate_parameters(x, m, sigma_A, epsilon_K, kij)
    n = length(x)
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    length(mv) == n || throw(DimensionMismatch("m must have one entry per component"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must have one entry per component"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must have one entry per component"))
    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    km = Float64.(Matrix(kij))
    size(km) == (n, n) || throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, km) || throw(ArgumentError("kij contains a non-finite value"))
    for i in 1:n
        abs(km[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(km[i, j] - km[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return mv, sv, ev, km
end

function _prepared(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    xv = _normalize_composition(x)
    mv, sv, ev, km = _validate_parameters(xv, m, sigma_A, epsilon_K, kij)
    return T, xv, mv, sv, ev, km
end

# Dimensionless residual Helmholtz energy Ares/(nRT). Number density is
# represented internally in molecules/angstrom^3.
function _ares(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol >= 0.0 || return NaN
    rho_num = rho_mol * N_A * 1e-30
    if rho_num == 0.0
        return 0.0
    end

    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    xi0 = (pi / 6.0) * rho_num * sum(x[i] * m[i] for i in 1:n)
    xi1 = (pi / 6.0) * rho_num * sum(x[i] * m[i] * d[i] for i in 1:n)
    xi2 = (pi / 6.0) * rho_num * sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    eta = (pi / 6.0) * rho_num * sum(x[i] * m[i] * d[i]^3 for i in 1:n)

    (eta > 0.0 && eta < ETA_LIMIT) || return NaN
    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (3.0 * xi1 * xi2 / om +
           xi2^3 / (eta * om^2) +
           (xi2^3 / eta^2 - xi0) * log1p(-eta)) / xi0

    achain = 0.0
    for i in 1:n
        gii = 1.0 / om +
              (d[i] / 2.0) * 3.0 * xi2 / om^2 +
              (d[i] / 2.0)^2 * 2.0 * xi2^2 / om^3
        gii > 0.0 || return NaN
        achain += x[i] * (m[i] - 1.0) * log(gii)
    end
    ahc = mbar * ahs - achain

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    I1 = 0.0
    I2 = 0.0
    etapow = 1.0
    for row in 1:7
        ai = ACOEF[row, 1] + f1 * ACOEF[row, 2] + f2 * ACOEF[row, 3]
        bi = BCOEF[row, 1] + f1 * BCOEF[row, 2] + f2 * BCOEF[row, 3]
        I1 += ai * etapow
        I2 += bi * etapow
        etapow *= eta
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_e = epsilonij / T
        mix1 += weight * reduced_e
        mix2 += weight * reduced_e^2
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((om * (2.0 - eta))^2)
    isfinite(cden) && cden != 0.0 || return NaN
    C1 = inv(cden)

    adisp = -2.0 * pi * rho_num * I1 * mix1 -
            pi * rho_num * mbar * C1 * I2 * mix2
    return ahc + adisp
end

function _packing_coefficient(T, x, m, sigma, epsilon)
    dsum = 0.0
    for i in eachindex(x)
        d = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        dsum += x[i] * m[i] * d^3
    end
    return (pi / 6.0) * N_A * 1e-30 * dsum
end

function _log_derivative(f, q; h=1e-4)
    fm2 = f(q * exp(-2.0h))
    fm1 = f(q * exp(-h))
    fp1 = f(q * exp(h))
    fp2 = f(q * exp(2.0h))
    if all(isfinite, (fm2, fm1, fp1, fp2))
        return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
    end
    h2 = h / 5.0
    fm = f(q * exp(-h2))
    fp = f(q * exp(h2))
    return (fp - fm) / (2.0h2)
end

function _thermo_at_density(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return (a=NaN, Z=NaN, dadt_logT=NaN, valid=false)
    a = _ares(T, rho, x, m, sigma, epsilon, kij)
    isfinite(a) || return (a=a, Z=NaN, dadt_logT=NaN, valid=false)

    drho = _log_derivative(
        r -> _ares(T, r, x, m, sigma, epsilon, kij), rho)
    Z = 1.0 + drho

    dT = _log_derivative(
        temp -> _ares(temp, rho, x, m, sigma, epsilon, kij), T)

    valid = isfinite(Z) && isfinite(dT) && Z > 0.0
    return (a=a, Z=Z, dadt_logT=dT, valid=valid)
end

function _pressure_at(T, rho, x, m, sigma, epsilon, kij)
    th = _thermo_at_density(T, rho, x, m, sigma, epsilon, kij)
    P = th.valid ? rho * R * T * th.Z : NaN
    return P, th
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, km = _prepared(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))
    eta = _packing_coefficient(T, xv, mv, sv, ev) * rho
    if !(eta < ETA_LIMIT)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    P, th = _pressure_at(T, rho, xv, mv, sv, ev, km)
    return (P_Pa=P,
            Z=th.Z,
            Ares_J_mol=R * T * th.a,
            converged=th.valid && isfinite(P))
end

function _bisect_density(T, targetP, lo, hi, x, m, sigma, epsilon, kij)
    flo = first(_pressure_at(T, lo, x, m, sigma, epsilon, kij)) - targetP
    fhi = first(_pressure_at(T, hi, x, m, sigma, epsilon, kij)) - targetP
    isfinite(flo) && isfinite(fhi) && flo * fhi <= 0.0 || return NaN
    for _ in 1:120
        mid = sqrt(lo * hi)
        fm = first(_pressure_at(T, mid, x, m, sigma, epsilon, kij)) - targetP
        isfinite(fm) || begin
            hi = mid
            continue
        end
        if abs(fm) <= max(1e-7 * targetP, 1e-3) ||
           abs(log(hi / lo)) < 2e-11
            return mid
        end
        if flo * fm <= 0.0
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
    ceta = _packing_coefficient(T, x, m, sigma, epsilon)
    rho_max = 0.7400 / ceta
    rho_ideal = P / (R * T)
    rho_min = max(1e-10, min(rho_ideal * 1e-7, 1e-4))
    rho_min >= rho_max && return Float64[]

    points = exp.(range(log(rho_min), log(rho_max), length=760))
    roots = Float64[]
    rprev = points[1]
    fprev = first(_pressure_at(T, rprev, x, m, sigma, epsilon, kij)) - P

    for idx in 2:length(points)
        rnow = points[idx]
        fnow = first(_pressure_at(T, rnow, x, m, sigma, epsilon, kij)) - P
        if isfinite(fprev) && isfinite(fnow)
            if fprev == 0.0
                push!(roots, rprev)
            elseif fprev * fnow < 0.0
                root = _bisect_density(T, P, rprev, rnow, x, m, sigma, epsilon, kij)
                isfinite(root) && push!(roots, root)
            end
        end
        rprev, fprev = rnow, fnow
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) || abs(log(r / unique_roots[end])) > 1e-6
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    th = _thermo_at_density(T, rho, x, m, sigma, epsilon, kij)
    th.valid || return fill(NaN, length(x))
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    abase = th.a

    for k in 1:ncomp
        nk = x[k]
        h = min(1e-5, max(1e-7, 0.2 * max(nk, 1e-6)))

        function extensive(delta)
            ntotal = 1.0 + delta
            amounts = copy(x)
            amounts[k] += delta
            any(v -> v < 0.0, amounts) && return NaN
            xp = amounts ./ ntotal
            rhop = rho * ntotal
            return ntotal * _ares(T, rhop, xp, m, sigma, epsilon, kij)
        end

        mup = extensive(h)
        if nk > h
            mum = extensive(-h)
            mures = (mup - mum) / (2.0h)
        else
            mu0 = abase
            mures = (-3.0 * mu0 + 4.0 * extensive(h) - extensive(2.0h)) / (2.0h)
        end
        result[k] = mures - log(th.Z)
    end
    return result
end

function _failure_state(n)
    return (rho_mol_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n),
            phi=fill(NaN, n),
            converged=false)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, km = _prepared(T_K, x, m, sigma_A, epsilon_K, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be finite and positive"))

    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == length(xv) ||
        throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
    all(isfinite, masses) && all(v -> v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P, xv, mv, sv, ev, km)
    isempty(roots) && return _failure_state(length(xv))

    rho = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    elseif length(roots) == 1
        roots[1]
    else
        scores = Float64[]
        for r in roots
            th = _thermo_at_density(T, r, xv, mv, sv, ev, km)
            score = th.valid ? th.a + th.Z - 1.0 - log(th.Z) : Inf
            push!(scores, score)
        end
        roots[argmin(scores)]
    end

    th = _thermo_at_density(T, rho, xv, mv, sv, ev, km)
    th.valid || return _failure_state(length(xv))
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, km)
    all(isfinite, lnphi) || return _failure_state(length(xv))

    Ares = R * T * th.a
    Hres = R * T * (-th.dadt_logT + th.Z - 1.0)
    # Residual entropy at the evaluated T and molar volume:
    # Sres/R = -T*(dares/dT)_rho,x - ares.
    Sres = R * (-th.dadt_logT - th.a)

    return (rho_mol_m3=rho,
            Z=th.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lnphi,
            phi=exp.(lnphi),
            converged=true)
end

function _phase_at_pressure(T, P, z, m, sigma, epsilon, kij, which)
    roots = _density_roots(T, P, z, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    rho = which === :liquid ? last(roots) : first(roots)
    lnph = _lnphi(T, rho, z, m, sigma, epsilon, kij)
    all(isfinite, lnph) || return nothing
    return rho, lnph, length(roots)
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, yinitial)
    y = _normalize_composition(yinitial)
    rhoL = NaN
    rhoV = NaN
    lnphiL = fill(NaN, length(x))
    lnphiV = fill(NaN, length(x))

    for _ in 1:80
        liq = _phase_at_pressure(T, P, x, m, sigma, epsilon, kij, :liquid)
        liq === nothing && return nothing
        rhoL, lnphiL, nrootsL = liq

        vap = _phase_at_pressure(T, P, y, m, sigma, epsilon, kij, :vapor)
        vap === nothing && return nothing
        rhoV, lnphiV, _ = vap

        nrootsL >= 2 || return nothing
        rhoL > 1.05 * rhoV || return nothing

        logK = clamp.(lnphiL .- lnphiV, -100.0, 100.0)
        terms = x .* exp.(logK)
        S = sum(terms)
        isfinite(S) && S > 0.0 || return nothing
        ynew = terms ./ S

        if maximum(abs.(ynew .- y)) < 2e-10
            return (residual=log(S), y=ynew, rhoL=rhoL, rhoV=rhoV)
        end
        y = _normalize_composition(0.5 .* y .+ 0.5 .* ynew)
    end
    return nothing
end

function _failure_bubble(n)
    return (P_Pa=NaN,
            y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, km =
        _prepared(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must contain two entries"))
    all(isfinite, masses) && all(v -> v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be finite and positive"))

    logpressures = range(log(10.0), log(1.0e9), length=180)
    previous = nothing
    bracket = nothing
    yseed = copy(x)

    for lp in logpressures
        P = exp(lp)
        trial = _bubble_residual(T, P, x, mv, sv, ev, km, yseed)
        trial === nothing && continue
        yseed = trial.y

        if abs(trial.residual) < 1e-8
            return (P_Pa=P,
                    y_vapor=trial.y,
                    rho_liquid_mol_m3=trial.rhoL,
                    rho_vapor_mol_m3=trial.rhoV,
                    converged=true)
        end

        if previous !== nothing &&
           signbit(previous[2].residual) != signbit(trial.residual)
            bracket = (previous[1], previous[2], P, trial)
            break
        end
        previous = (P, trial)
    end

    bracket === nothing && return _failure_bubble(2)
    Plo, rlo, Phi, rhi = bracket

    # Orient the bracket only by its residual signs; logarithmic bisection
    # remains valid regardless of which endpoint has the positive residual.
    best = abs(rlo.residual) < abs(rhi.residual) ? rlo : rhi
    Pbest = abs(rlo.residual) < abs(rhi.residual) ? Plo : Phi

    for _ in 1:100
        Pmid = sqrt(Plo * Phi)
        yguess = _normalize_composition(0.5 .* rlo.y .+ 0.5 .* rhi.y)
        rmid = _bubble_residual(T, Pmid, x, mv, sv, ev, km, yguess)
        if rmid === nothing
            Pmid = exp(0.55 * log(Plo) + 0.45 * log(Phi))
            rmid = _bubble_residual(T, Pmid, x, mv, sv, ev, km, yguess)
            rmid === nothing && return _failure_bubble(2)
        end

        if abs(rmid.residual) < abs(best.residual)
            best = rmid
            Pbest = Pmid
        end
        if abs(rmid.residual) < 2e-8 || abs(log(Phi / Plo)) < 2e-9
            return (P_Pa=Pmid,
                    y_vapor=rmid.y,
                    rho_liquid_mol_m3=rmid.rhoL,
                    rho_vapor_mol_m3=rmid.rhoV,
                    converged=true)
        end

        if signbit(rmid.residual) == signbit(rlo.residual)
            Plo, rlo = Pmid, rmid
        else
            Phi, rhi = Pmid, rmid
        end
    end

    return (P_Pa=Pbest,
            y_vapor=best.y,
            rho_liquid_mol_m3=best.rhoL,
            rho_vapor_mol_m3=best.rhoV,
            converged=abs(best.residual) < 1e-6)
end

end