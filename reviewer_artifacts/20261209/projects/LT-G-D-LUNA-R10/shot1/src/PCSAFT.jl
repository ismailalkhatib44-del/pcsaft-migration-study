module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const N_AV = 6.02214076e23
const K_BOL = R_GAS / N_AV
const PI6 = pi / 6.0
const A3_TO_M3 = 1.0e-30

const ABASE = [
     0.91056314451539  -0.30840169182720  -0.09061483509767
     0.63612814494991   0.18605311591713   0.45278428063920
     2.68613478913903  -2.50300472586548   0.59627007280101
   -26.54736249148840  21.41979362966680  -1.72418291311787
    97.75920878350730 -65.25588533034920  -4.13021125311661
  -159.59154086560000  83.31868048088560  13.77663186972110
    91.29777408391230 -33.74692292973230  -8.67284703679646
]

const BBASE = [
     0.72409469413165  -0.57554980753450   0.09768831158356
     2.23827918609380   0.69950955214436  -0.25575749816100
    -4.00258494846342   3.89256733895307  -9.15585615397210
   -21.00357681484650 -17.21547164777210  20.64207597439724
    26.85564136266150 192.67226446524950 -38.80443005206285
   206.55133840661880 -161.82646164876480 93.62677407701460
  -355.60235612207950 -165.20769345556070 -29.66690558514725
]

struct MixtureData
    n::Int
    T::Float64
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sigmaij::Matrix{Float64}
    uij::Matrix{Float64}
    dijab::Matrix{Float64}
    mbar::Float64
    z0t::Float64
    z1t::Float64
    z2t::Float64
    z3t::Float64
    acoef::Vector{Float64}
    bcoef::Vector{Float64}
    order1::Float64
    order2::Float64
end

function _vec(name, v)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must be finite"))
    return a
end

function _kij(v, n)
    v isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(v) == (n, n) || throw(ArgumentError("kij must be n by n"))
    k = Float64.(v)
    all(isfinite, k) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(k[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(k[i, j] - k[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return k
end

function _prepare(T, xval, mval, sigval, epsval, kijval)
    T isa Real && isfinite(Float64(T)) && Float64(T) > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    x = _vec("x", xval)
    m = _vec("m", mval)
    sigma = _vec("sigma_A", sigval)
    epsilon = _vec("epsilon_K", epsval)
    n = length(x)

    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(>=(0.0), x) || throw(ArgumentError("composition must be nonnegative"))
    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    x ./= sx

    all(>(0.0), m) || throw(ArgumentError("segment numbers must be positive"))
    all(>(0.0), sigma) || throw(ArgumentError("segment diameters must be positive"))
    all(>=(0.0), epsilon) || throw(ArgumentError("epsilon_K must be nonnegative"))

    kij = _kij(kijval, n)
    temp = Float64(T)

    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / temp))
        d[i] > 0.0 || throw(ArgumentError("effective diameter is nonpositive"))
    end

    sigmaij = zeros(n, n)
    uij = zeros(n, n)
    dijab = zeros(n, n)
    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        uij[i, j] = (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
        dijab[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    mbar = sum(x .* m)
    z0t = PI6 * sum(x .* m)
    z1t = PI6 * sum(x .* m .* d)
    z2t = PI6 * sum(x .* m .* d.^2)
    z3t = PI6 * sum(x .* m .* d.^3)

    acoef = zeros(7)
    bcoef = zeros(7)
    q1 = 1.0 - 1.0 / mbar
    q2 = 1.0 - 2.0 / mbar
    for r in 1:7
        acoef[r] = ABASE[r, 1] + q1 * ABASE[r, 2] + q1 * q2 * ABASE[r, 3]
        bcoef[r] = BBASE[r, 1] + q1 * BBASE[r, 2] + q1 * q2 * BBASE[r, 3]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        term = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        order1 += term * uij[i, j] / temp
        order2 += term * (uij[i, j] / temp)^2
    end

    return MixtureData(n, temp, x, m, sigma, epsilon, kij, d, sigmaij,
        uij, dijab, mbar, z0t, z1t, z2t, z3t, acoef, bcoef,
        order1, order2)
end

function _poly_terms(c, eta)
    value = 0.0
    first = 0.0
    second = 0.0
    for r in 1:7
        j = r - 1
        value += c[r] * eta^j
        first += c[r] * (j + 1) * eta^j
        j > 0 && (second += c[r] * (j + 1) * j * eta^(j - 1))
    end
    return value, first, second
end

function _c123(mbar, eta)
    zms = 1.0 - eta
    a = (8.0 * eta - 2.0 * eta^2) / zms^4
    b = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (zms * (2.0 - eta))^2

    c1 = 1.0 / (1.0 + mbar * a + (1.0 - mbar) * b)
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    )
    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / zms^6 +
        (1.0 - mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 - 480.0 * eta + 264.0) /
        (zms * (2.0 - eta))^4
    )
    return c1, c2, c3
end

function _eos(d::MixtureData, eta)
    0.0 < eta < 0.7405 ||
        throw(DomainError(eta, "packing fraction outside physical range"))

    rhoA = eta / d.z3t
    z0 = d.z0t * rhoA
    z1 = d.z1t * rhoA
    z2 = d.z2t * rhoA
    z3 = eta
    zms = 1.0 - eta

    gij = zeros(d.n, d.n)
    dg = zeros(d.n, d.n)
    dg2 = zeros(d.n, d.n)

    for i in 1:d.n, j in 1:d.n
        dab = d.dijab[i, j]
        gij[i, j] = 1.0 / zms + 3.0 * dab * z2 / zms^2 +
            2.0 * (dab * z2)^2 / zms^3
        dg[i, j] = 1.0 / zms^2 +
            3.0 * dab * z2 * (1.0 + z3) / (z3 * zms^3) +
            (dab * z2 / zms^2)^2 * (4.0 + 2.0 * z3) / z3
        dg2[i, j] = 2.0 / zms^3 +
            6.0 * dab * z2 * (2.0 + z3) / (z3 * zms^4) +
            (2.0 * dab * z2 / z3)^2 * (1.0 + 4.0 * z3 + z3^2) / zms^5
    end

    zhs = d.mbar * (
        z3 / zms + 3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 * (3.0 - z3) / (z0 * zms^3)
    )
    zhsd = d.mbar * (
        1.0 / zms^2 +
        3.0 * z1 * z2 * (1.0 + z3) / (z0 * z3 * zms^3) +
        6.0 * z2^3 / (z0 * z3 * zms^4)
    )

    zhc = 0.0
    zhcd = 0.0
    for i in 1:d.n
        f = d.x[i] * (1.0 - d.m[i])
        g = gij[i, i]
        gd = dg[i, i]
        zhc += f * eta * gd / g
        zhcd += f * (-eta * (gd / g)^2 + gd / g + eta * dg2[i, i] / g)
    end

    I1, dI1, d2I1 = _poly_terms(d.acoef, eta)
    I2, dI2, d2I2 = _poly_terms(d.bcoef, eta)
    c1, c2, c3 = _c123(d.mbar, eta)

    zdsp = -2.0 * pi * rhoA * dI1 * d.order1 -
        pi * rhoA * d.order2 * d.mbar * (c2 * I2 * eta + c1 * dI2)
    zdspd = zdsp / eta - 2.0 * pi * rhoA * d2I1 * d.order1 -
        pi * rhoA * d.order2 * d.mbar *
        (c3 * I2 * eta + 2.0 * c2 * dI2 + c1 * d2I2)

    Z = 1.0 + zhs + zhc + zdsp
    dZ = zhsd + zhcd + zdspd
    p = Z * rhoA * K_BOL * d.T / A3_TO_M3
    dp = (dZ * rhoA + Z * rhoA / eta) * K_BOL * d.T / A3_TO_M3

    fhs = d.mbar / z0 * (
        3.0 * z1 * z2 / zms + z2^3 / (z3 * zms^2) +
        (z2^3 / z3^2 - z0) * log(zms)
    )
    fhc = sum(d.x[i] * (1.0 - d.m[i]) * log(gij[i, i]) for i in 1:d.n)
    fdsp = -2.0 * pi * rhoA * I1 * d.order1 -
        pi * rhoA * c1 * d.mbar * I2 * d.order2

    return (
        eta=eta, rhoA=rhoA, z0=z0, z1=z1, z2=z2, z3=z3, zms=zms,
        gij=gij, c1=c1, c2=c2, c3=c3, I1=I1, I2=I2,
        Z=Z, zres=Z - 1.0, p_Pa=p, dpdeta=dp, fres=fhs + fhc + fdsp
    )
end

function _density_roots(d, target)
    target isa Real && isfinite(Float64(target)) && Float64(target) > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))
    p = Float64(target)

    grid = Float64[]
    for i in 0:420
        push!(grid, exp(log(1.0e-10) +
            (log(0.7404) - log(1.0e-10)) * i / 420.0))
    end
    for i in 0:420
        push!(grid, 1.0e-10 + (0.7404 - 1.0e-10) * i / 420.0)
    end
    sort!(unique!(grid))

    vals = [_eos(d, q).p_Pa - p for q in grid]
    roots = Float64[]

    for i in 1:length(grid)-1
        a, b = grid[i], grid[i + 1]
        fa, fb = vals[i], vals[i + 1]
        if abs(fa) <= max(1.0e-5, 1.0e-11 * p)
            push!(roots, a)
        elseif fa * fb < 0.0
            lo, hi, flo = a, b, fa
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = _eos(d, mid).p_Pa - p
                if abs(fm) <= max(1.0e-5, 1.0e-12 * p) ||
                    hi - lo <= 1.0e-13
                    lo = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                else
                    lo, flo = mid, fm
                end
            end
            push!(roots, lo)
        end
    end

    if abs(vals[end]) <= max(1.0e-5, 1.0e-11 * p)
        push!(roots, grid[end])
    end

    sort!(roots)
    out = Float64[]
    for r in roots
        isempty(out) || abs(r - out[end]) <= 1.0e-7 || push!(out, r)
        isempty(out) && push!(out, r)
    end
    return out
end

function _select_root(d, p, phase)
    roots = _density_roots(d, p)
    isempty(roots) && return nothing

    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    bg = Inf
    for r in roots
        e = _eos(d, r)
        if e.Z > 0.0
            g = e.fres + e.Z - 1.0 - log(e.Z)
            if g < bg
                bg = g
                best = r
            end
        end
    end
    return best
end

function _fres_at_density(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    d = _prepare(T, x, m, sigma, epsilon, kij)
    rhoA = Float64(rho_mol_m3) / (N_AV * A3_TO_M3)
    eta = rhoA * d.z3t
    return d, _eos(d, eta)
end

function _lnphi(d, e)
    if d.n == 1
        v = e.fres + e.Z - 1.0 - log(e.Z)
        return [v]
    end

    x1 = d.x[1]
    h = min(1.0e-5, 0.25 * x1, 0.25 * d.x[2])
    h > 0.0 || return fill(e.fres + e.Z - 1.0 - log(e.Z), d.n)

    xp = [x1 + h, 1.0 - x1 - h]
    xm = [x1 - h, 1.0 - x1 + h]
    _, ep = _fres_at_density(d.T, e.rhoA * N_AV * A3_TO_M3,
        xp, d.m, d.sigma, d.epsilon, d.kij)
    _, em = _fres_at_density(d.T, e.rhoA * N_AV * A3_TO_M3,
        xm, d.m, d.sigma, d.epsilon, d.kij)

    delta = (ep.fres - em.fres) / (2.0 * h)
    avg = e.fres + e.Z - 1.0
    return [avg + d.x[2] * delta - log(e.Z),
        avg - d.x[1] * delta - log(e.Z)]
end

function _caloric(d, e)
    rho = e.rhoA * N_AV * A3_TO_M3
    h = max(1.0e-3, 1.0e-5 * d.T)
    dp, ep = _fres_at_density(d.T + h, rho, d.x,
        d.m, d.sigma, d.epsilon, d.kij)
    dm, em = _fres_at_density(d.T - h, rho, d.x,
        d.m, d.sigma, d.epsilon, d.kij)
    dfdt = (ep.fres - em.fres) / (2.0 * h)

    sres = R_GAS * (-d.T * dfdt - e.fres + log(e.Z))
    hres = R_GAS * d.T * (-d.T * dfdt + e.zres)
    gres = hres - d.T * sres
    return hres, sres, gres
end

function _failure(n, phase, status)
    q = fill(NaN, n)
    return (
        rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Gres_J_mol=NaN, phi=q, lnphi=copy(q),
        converged=false, status=status, phase=phase
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase)

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    d = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    M = _vec("molar_mass_g_mol", molar_mass_g_mol)
    length(M) == d.n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(>(0.0), M) || throw(ArgumentError("molar masses must be positive"))

    P_Pa isa Real && isfinite(Float64(P_Pa)) && Float64(P_Pa) > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    eta = try
        _select_root(d, Float64(P_Pa), ph)
    catch
        nothing
    end
    eta === nothing && return _failure(d.n, ph, :density_nonconvergence)

    e = try
        _eos(d, eta)
    catch
        nothing
    end
    e === nothing && return _failure(d.n, ph, :property_nonconvergence)
    e.Z > 0.0 || return _failure(d.n, ph, :nonpositive_compressibility)

    lnphi = try
        _lnphi(d, e)
    catch
        nothing
    end
    lnphi === nothing && return _failure(d.n, ph, :fugacity_nonconvergence)

    hres, sres, gres = try
        _caloric(d, e)
    catch
        (NaN, NaN, NaN)
    end

    rho = e.rhoA * N_AV * A3_TO_M3
    massrho = rho * dot(d.x, M) / 1000.0
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    good = all(isfinite, (rho, massrho, e.Z, e.fres, hres, sres, gres)) &&
        all(isfinite, lnphi)

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=massrho,
        Z=e.Z,
        Ares_J_mol=R_GAS * d.T * e.fres,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Gres_J_mol=gres,
        phi=phi,
        lnphi=lnphi,
        converged=good,
        status=good ? :ok : :property_nonconvergence,
        phase=ph
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real && isfinite(Float64(rho_mol_m3)) &&
        Float64(rho_mol_m3) > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    d = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rhoA = Float64(rho_mol_m3) / (N_AV * A3_TO_M3)
    eta = rhoA * d.z3t

    if !(0.0 < eta < 0.7405)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
            rho_mol_m3=Float64(rho_mol_m3), converged=false,
            status=:invalid_packing_fraction)
    end

    e = try
        _eos(d, eta)
    catch
        nothing
    end
    e === nothing && return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
        rho_mol_m3=Float64(rho_mol_m3), converged=false,
        status=:property_nonconvergence)

    good = isfinite(e.p_Pa) && isfinite(e.Z)
    return (
        P_Pa=e.p_Pa,
        Z=e.Z,
        Ares_J_mol=R_GAS * d.T * e.fres,
        rho_mol_m3=Float64(rho_mol_m3),
        converged=good,
        status=good ? :ok : :property_nonconvergence
    )
end

function _logistic(q)
    q = clamp(Float64(q), -40.0, 40.0)
    q >= 0.0 ? 1.0 / (1.0 + exp(-q)) : exp(q) / (1.0 + exp(q))
end

function _bubble_eval(dliq, xliq, p, q)
    eta_l = try
        _select_root(dliq, p, "liquid")
    catch
        nothing
    end
    eta_l === nothing && return nothing

    y = [_logistic(q), 1.0 - _logistic(q)]
    dv = try
        _prepare(dliq.T, y, dliq.m, dliq.sigma, dliq.epsilon, dliq.kij)
    catch
        nothing
    end
    dv === nothing && return nothing

    eta_v = try
        _select_root(dv, p, "vapor")
    catch
        nothing
    end
    eta_v === nothing && return nothing

    el = _eos(dliq, eta_l)
    ev = _eos(dv, eta_v)
    el.Z > 0.0 && ev.Z > 0.0 || return nothing

    ll = _lnphi(dliq, el)
    lv = _lnphi(dv, ev)
    r = [log(xliq[i]) + ll[i] - log(y[i]) - lv[i] for i in 1:2]

    return (r=r, y=y, rho_l=el.rhoA * N_AV * A3_TO_M3,
        rho_v=ev.rhoA * N_AV * A3_TO_M3)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij)

    dliq = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    dliq.n == 2 || throw(ArgumentError("bubble_point requires two components"))

    M = _vec("molar_mass_g_mol", molar_mass_g_mol)
    length(M) == 2 || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(>(0.0), M) || throw(ArgumentError("molar masses must be positive"))

    xliq = dliq.x
    xliq[1] > 0.0 && xliq[2] > 0.0 ||
        throw(ArgumentError("bubble composition must contain both components"))

    best = nothing
    bestnorm = Inf
    q0 = log(xliq[1] / xliq[2])

    for i in 0:80
        lp = log(1.0e1) + i * (log(1.0e8) - log(1.0e1)) / 80.0
        ev = try
            _bubble_eval(dliq, xliq, exp(lp), q0)
        catch
            nothing
        end
        if ev !== nothing
            nr = hypot(ev.r[1], ev.r[2])
            if nr < bestnorm
                best = (logp=lp, q=q0, ev=ev)
                bestnorm = nr
            end
        end
    end

    best === nothing && return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, status=:bubble_nonconvergence
    )

    logp = best.logp
    q = best.q
    current = best.ev

    for _ in 1:70
        nr = hypot(current.r[1], current.r[2])
        nr < 1.0e-8 && break

        h = 1.0e-4
        ep = _bubble_eval(dliq, xliq, exp(logp + h), q)
        em = _bubble_eval(dliq, xliq, exp(logp - h), q)
        qp = _bubble_eval(dliq, xliq, exp(logp), q + h)
        qm = _bubble_eval(dliq, xliq, exp(logp), q - h)
        (ep === nothing || em === nothing || qp === nothing || qm === nothing) && break

        j11 = (ep.r[1] - em.r[1]) / (2.0 * h)
        j21 = (ep.r[2] - em.r[2]) / (2.0 * h)
        j12 = (qp.r[1] - qm.r[1]) / (2.0 * h)
        j22 = (qp.r[2] - qm.r[2]) / (2.0 * h)
        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || break

        dl = (-current.r[1] * j22 + j12 * current.r[2]) / det
        dq = (j21 * current.r[1] - j11 * current.r[2]) / det
        scale = max(1.0, abs(dl) / 2.0, abs(dq) / 2.0)
        dl /= scale
        dq /= scale

        accepted = false
        alpha = 1.0
        while alpha >= 1.0 / 128.0
            trial = _bubble_eval(dliq, xliq, exp(logp + alpha * dl), q + alpha * dq)
            if trial !== nothing && hypot(trial.r[1], trial.r[2]) < nr
                logp += alpha * dl
                q += alpha * dq
                current = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || break
    end

    final = _bubble_eval(dliq, xliq, exp(logp), q)
    final === nothing && return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, status=:bubble_nonconvergence
    )

    residual = hypot(final.r[1], final.r[2])
    ok = residual < 1.0e-7
    return (
        P_Pa=exp(logp),
        y_vapor=final.y,
        rho_liquid_mol_m3=final.rho_l,
        rho_vapor_mol_m3=final.rho_v,
        converged=ok,
        status=ok ? :ok : :bubble_nonconvergence
    )
end

end