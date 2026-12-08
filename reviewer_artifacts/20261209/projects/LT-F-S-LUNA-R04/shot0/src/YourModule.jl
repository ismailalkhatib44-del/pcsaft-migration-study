module YourModule

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_TO_M3 = 1.0e-30

const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

function _validated(T, x, m, sigma, epsilon, kij)
    Tf = Float64(T)
    xf = Float64.(collect(x))
    mf = Float64.(collect(m))
    sf = Float64.(collect(sigma))
    ef = Float64.(collect(epsilon))
    kf = Float64.(kij)

    n = length(xf)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mf) == n || throw(ArgumentError("m has the wrong dimension"))
    length(sf) == n || throw(ArgumentError("sigma_A has the wrong dimension"))
    length(ef) == n || throw(ArgumentError("epsilon_K has the wrong dimension"))
    size(kf) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    isfinite(Tf) && Tf > 0 || throw(ArgumentError("temperature must be positive"))
    all(isfinite, xf) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mf) && all(>(0.0), mf) || throw(ArgumentError("m must be positive"))
    all(isfinite, sf) && all(>(0.0), sf) || throw(ArgumentError("sigma_A must be positive"))
    all(isfinite, ef) && all(>(0.0), ef) || throw(ArgumentError("epsilon_K must be positive"))
    all(isfinite, kf) || throw(ArgumentError("kij must be finite"))
    all(>(0.0), xf) || throw(ArgumentError("composition entries must be positive"))

    sx = sum(xf)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must be normalized to sum to one"))

    for i in 1:n
        abs(kf[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in 1:n
            abs(kf[i, j] - kf[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return (T=Tf, x=xf, m=mf, sigma=sf, epsilon=ef, kij=kf)
end

function _coefficients(mbar)
    mbar > 0.0 || throw(ArgumentError("mean segment number must be positive"))
    u = (mbar - 1.0) / mbar
    v = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    aa = ntuple(i -> A0[i] + u * A1[i] + v * A2[i], 7)
    bb = ntuple(i -> B0[i] + u * B1[i] + v * B2[i], 7)
    return aa, bb
end

function _calc(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    mbar = sum(x .* m)

    c0 = pi / 6.0 * sum(x .* m)
    c1 = pi / 6.0 * sum(x .* m .* d)
    c2 = pi / 6.0 * sum(x .* m .* d .^ 2)
    c3 = pi / 6.0 * sum(x .* m .* d .^ 3)

    z0 = rho * c0
    z1 = rho * c1
    z2 = rho * c2
    z3 = rho * c3
    eta = z3

    eta > 0.0 && eta < 0.7405 ||
        throw(DomainError(eta, "packing fraction is outside the physical range"))

    om = 1.0 - eta
    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    zhs = (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )

    gh = zeros(Float64, n)
    rhodg = zeros(Float64, n)
    for i in 1:n
        q = d[i] / 2.0
        gh[i] = (
            1.0 / om +
            q * 3.0 * z2 / om^2 +
            q^2 * 2.0 * z2^2 / om^3
        )
        dgdrho = (
            c3 / om^2 +
            q * (3.0 * c2 / om^2 + 6.0 * z2 * c3 / om^3) +
            q^2 * (4.0 * z2 * c2 / om^3 + 6.0 * z2^2 * c3 / om^4)
        )
        rhodg[i] = rho * dgdrho
    end

    zhc = mbar * zhs - sum(x[i] * (m[i] - 1.0) * rhodg[i] / gh[i] for i in 1:n)
    ahc = mbar * ahs - sum(x[i] * (m[i] - 1.0) * log(gh[i]) for i in 1:n)

    c1pc = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    )

    c2pc = -c1pc^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    aa, bb = _coefficients(mbar)
    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0
    for j in 0:6
        p = eta^j
        i1 += aa[j + 1] * p
        i2 += bb[j + 1] * p
        di1 += aa[j + 1] * (j + 1) * p
        di2 += bb[j + 1] * (j + 1) * p
    end

    av = 0.0
    bv = 0.0
    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            av += x[i] * x[j] * m[i] * m[j] * (eij / T) * sij^3
            bv += x[i] * x[j] * m[i] * m[j] * (eij / T)^2 * sij^3
        end
    end

    adisp = -2.0 * pi * rho * i1 * av -
            pi * rho * mbar * c1pc * i2 * bv

    zdisp = -2.0 * pi * rho * di1 * av -
            pi * rho * mbar * (c1pc * di2 + c2pc * eta * i2) * bv

    return (
        ares=ahc + adisp,
        ahc=ahc,
        adisp=adisp,
        Z=1.0 + zhc + zdisp,
        zhc=zhc,
        zdisp=zdisp,
        eta=eta,
        d=d,
        gh=gh
    )
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    c3 = pi / 6.0 * sum(x .* m .* d .^ 3)
    rho = eta / c3
    q = _calc(T, rho, x, m, sigma, epsilon, kij)
    rhomol = rho / (NA * ANGSTROM3_TO_M3)
    return q.Z * rhomol * R * T
end

function _eta_grid()
    grid = Float64[]
    for i in 0:80
        push!(grid, 10.0^(-12.0 + 9.0 * i / 80.0))
    end
    for i in 1:900
        push!(grid, 1.0e-3 + (0.7404 - 1.0e-3) * i / 900.0)
    end
    return grid
end

function _bisect_eta(T, P, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_at_eta(T, lo, x, m, sigma, epsilon, kij) - P
    fhi = _pressure_at_eta(T, hi, x, m, sigma, epsilon, kij) - P

    for _ in 1:90
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - P
        if abs(fm) <= max(1.0e-5, 1.0e-11 * P)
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
    return 0.5 * (lo + hi)
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = _eta_grid()
    roots = Float64[]
    prev_eta = grid[1]
    prev_f = _pressure_at_eta(T, prev_eta, x, m, sigma, epsilon, kij) - P

    for eta in grid[2:end]
        f = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - P
        if isfinite(prev_f) && isfinite(f) &&
           (f == 0.0 || prev_f * f < 0.0)
            r = f == 0.0 ? eta :
                _bisect_eta(T, P, prev_eta, eta, x, m, sigma, epsilon, kij)
            if isempty(roots) || abs(r - roots[end]) > 1.0e-7
                push!(roots, r)
            end
        end
        prev_eta = eta
        prev_f = f
    end
    return roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    partial = zeros(Float64, n)

    for k in 1:n
        h = min(1.0e-6, 0.25 * x[k])
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        ap = _calc(T, rho, xp, m, sigma, epsilon, kij).ares
        am = _calc(T, rho, xm, m, sigma, epsilon, kij).ares
        partial[k] = (ap - am) / (2.0 * h)
    end

    common = dot(x, partial)
    mu = base.ares .+ (base.Z - 1.0) .+ partial .- common
    return mu .- log(base.Z)
end

function _state_from_eta(T, eta, x, m, sigma, epsilon, kij, masses)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    c3 = pi / 6.0 * sum(x .* m .* d .^ 3)
    rho = eta / c3
    base = _calc(T, rho, x, m, sigma, epsilon, kij)
    rhomol = rho / (NA * ANGSTROM3_TO_M3)

    hstep = max(1.0e-4, 1.0e-5 * T)
    ap = _calc(T + hstep, rho, x, m, sigma, epsilon, kij).ares
    am = _calc(T - hstep, rho, x, m, sigma, epsilon, kij).ares
    dadT = (ap - am) / (2.0 * hstep)

    ares_jmol = R * T * base.ares
    hres_jmol = R * T * (-T * dadT + base.Z - 1.0)
    sres_jmolk = R * (-T * dadT - base.ares + log(base.Z))
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, base)

    massmix = dot(x, masses)
    return (
        rho_mol_m3=rhomol,
        rho_mass_kg_m3=rhomol * massmix / 1000.0,
        Z=base.Z,
        Ares_J_mol=ares_jmol,
        Hres_J_mol=hres_jmol,
        Sres_J_mol_K=sres_jmolk,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=true,
        packing_fraction=base.eta
    )
end

function _failed_state(n)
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
        packing_fraction=NaN
    )
end

function _state_validated(v, masses, P, phase)
    P > 0.0 && isfinite(P) || throw(ArgumentError("pressure must be positive"))
    roots = _roots(v.T, P, v.x, v.m, v.sigma, v.epsilon, v.kij)
    isempty(roots) && return _failed_state(length(v.x))

    idx = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        gs = Float64[]
        for eta in roots
            q = _calc(v.T, eta / (pi / 6.0 * sum(
                v.x .* v.m .* (v.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* v.epsilon ./ v.T))) .^ 3
            )), v.x, v.m, v.sigma, v.epsilon, v.kij)
            push!(gs, q.ares + q.Z - 1.0 - log(q.Z))
        end
        argmin(gs)
    end

    eta = roots[idx]
    return _state_from_eta(v.T, eta, v.x, v.m, v.sigma, v.epsilon, v.kij, masses)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    v = _validated(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == length(v.x) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong dimension"))
    all(isfinite, masses) && all(>(0.0), masses) ||
        throw(ArgumentError("molar masses must be positive"))

    ps = phase isa Symbol ? String(phase) :
         phase isa AbstractString ? String(phase) :
         throw(ArgumentError("phase must be vapor, liquid, or stable"))
    ps in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be vapor, liquid, or stable"))

    return _state_validated(v, masses, Float64(P_Pa), ps)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    v = _validated(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    rho > 0.0 && isfinite(rho) ||
        throw(ArgumentError("molar density must be positive"))

    rho_a = rho * NA * ANGSTROM3_TO_M3
    q = _calc(v.T, rho_a, v.x, v.m, v.sigma, v.epsilon, v.kij)
    return (
        P_Pa=q.Z * rho * R * v.T,
        Z=q.Z,
        Ares_J_mol=R * v.T * q.ares,
        converged=true
    )
end

function _bubble_metric(v, masses, P)
    liquid = _state_validated(v, masses, P, "liquid")
    liquid.converged || return (logS=NaN, y=fill(NaN, 2), liquid=liquid, vapor=_failed_state(2))

    y = copy(v.x)
    vapor = _failed_state(2)

    for _ in 1:25
        vapor = _state_validated(
            (T=v.T, x=y, m=v.m, sigma=v.sigma, epsilon=v.epsilon, kij=v.kij),
            masses, P, "vapor"
        )
        vapor.converged || return (logS=NaN, y=y, liquid=liquid, vapor=vapor)

        lnK = liquid.lnphi .- vapor.lnphi
        logweights = log.(v.x) .+ clamp.(lnK, -60.0, 60.0)
        shift = maximum(logweights)
        yn = exp.(logweights .- shift)
        yn ./= sum(yn)

        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            break
        end
        y = 0.5 .* y .+ 0.5 .* yn
    end

    vapor = _state_validated(
        (T=v.T, x=y, m=v.m, sigma=v.sigma, epsilon=v.epsilon, kij=v.kij),
        masses, P, "vapor"
    )
    vapor.converged || return (logS=NaN, y=y, liquid=liquid, vapor=vapor)

    lnK = liquid.lnphi .- vapor.lnphi
    terms = log.(v.x) .+ clamp.(lnK, -60.0, 60.0)
    shift = maximum(terms)
    logS = shift + log(sum(exp.(terms .- shift)))

    return (logS=logS, y=y, liquid=liquid, vapor=vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    v = _validated(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(v.x) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))

    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == 2 ||
        throw(ArgumentError("molar_mass_g_mol must have length two"))
    all(isfinite, masses) && all(>(0.0), masses) ||
        throw(ArgumentError("molar masses must be positive"))

    logs = range(log(1.0), log(1.0e10), length=100)
    previous_logp = NaN
    previous_value = NaN
    bracket = nothing

    for lp in logs
        result = _bubble_metric(v, masses, exp(lp))
        value = result.logS
        if isfinite(value)
            if isfinite(previous_value) && previous_value * value <= 0.0
                bracket = (previous_logp, lp)
                break
            end
            previous_logp = lp
            previous_value = value
        end
    end

    bracket === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    lo, hi = bracket
    flo = _bubble_metric(v, masses, exp(lo)).logS
    final = _bubble_metric(v, masses, exp(hi))

    for _ in 1:70
        mid = 0.5 * (lo + hi)
        trial = _bubble_metric(v, masses, exp(mid))
        if !isfinite(trial.logS)
            lo = mid
            continue
        end
        final = trial
        if abs(trial.logS) < 1.0e-9
            lo = mid
            hi = mid
            break
        elseif flo * trial.logS <= 0.0
            hi = mid
        else
            lo = mid
            flo = trial.logS
        end
    end

    P = exp(0.5 * (lo + hi))
    final = _bubble_metric(v, masses, P)

    return (
        P_Pa=P,
        y_vapor=final.y ./ sum(final.y),
        rho_liquid_mol_m3=final.liquid.rho_mol_m3,
        rho_vapor_mol_m3=final.vapor.rho_mol_m3,
        converged=final.liquid.converged && final.vapor.converged &&
                  isfinite(final.logS) && abs(final.logS) < 1.0e-6
    )
end

end