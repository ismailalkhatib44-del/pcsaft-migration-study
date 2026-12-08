module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const A3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7405

const ACOEFF = [
    0.91056314451539  -0.30840169182720  -0.09061483509767
    0.63612814494991   0.18605311591713   0.45278428063920
    2.68613478913903  -2.50300472586548   0.59627007280101
  -26.5473624914884   21.4197936296668   -1.72418291311787
   97.7592087835073  -65.2558853303492   -4.13021125311661
 -159.591540865600   83.3186804808856   13.7766318697211
   91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BCOEFF = [
    0.72409469413165  -0.57554980753450   0.09768831158356
    2.23827918610000   0.69950955210000  -0.25575749820000
   -4.00258494850000   3.89256733900000  -9.15585615300000
  -21.0035768150000  -17.2154716480000   20.6420759740000
   26.8556413630000  192.6722644700000  -38.8044300520000
  206.551338410000  -161.826461650000   93.6267740770000
 -355.602356120000  -165.207693460000   -29.6669055850000
]

function _as_vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _prepare(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive"))

    xx = _as_vector(x, "x")
    mm = _as_vector(m, "m")
    ss = _as_vector(sigma, "sigma_A")
    ee = _as_vector(epsilon, "epsilon_K")

    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong dimension"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong dimension"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong dimension"))

    all(xx .>= 0) || throw(ArgumentError("composition cannot be negative"))
    all(mm .> 0) || throw(ArgumentError("m must be positive"))
    all(ss .> 0) || throw(ArgumentError("sigma_A must be positive"))
    all(ee .> 0) || throw(ArgumentError("epsilon_K must be positive"))

    sx = sum(xx)
    sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx

    kk = Float64.(kij)
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(kk[i, i]) < 1e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) < 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xx, mm, ss, ee, kk
end

function _parameters(T, m, sigma, epsilon, kij)
    n = length(m)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    sij = zeros(n, n)
    uij = zeros(n, n)

    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        uij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
    end

    return (m=copy(m), sigma=copy(sigma), epsilon=copy(epsilon),
            d=d, sij=sij, uij=uij, kij=copy(kij))
end

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    a = zeros(7)
    b = zeros(7)

    for i in 1:7
        a[i] = ACOEFF[i, 1] + q1 * ACOEFF[i, 2] + q2 * ACOEFF[i, 3]
        b[i] = BCOEFF[i, 1] + q1 * BCOEFF[i, 2] + q2 * BCOEFF[i, 3]
    end

    return a, b
end

function _c1(eta, mbar)
    s = 1 - eta
    q = 20eta - 27eta^2 + 12eta^3 - 2eta^4
    den = 1 + mbar * (8eta - 2eta^2) / s^4 +
          (1 - mbar) * q / (s * (2 - eta))^2
    return 1 / den
end

function _c2(eta, mbar, c1)
    s = 1 - eta
    return -c1^2 * (
        mbar * (-4eta^2 + 20eta + 8) / s^5 +
        (1 - mbar) * (2eta^3 + 12eta^2 - 48eta + 40) /
        (s * (2 - eta))^3
    )
end

function _raw(T, rho, x, p)
    isfinite(rho) && rho > 0 || throw(ArgumentError("density must be positive"))

    m = p.m
    d = p.d
    n = length(m)
    mbar = dot(x, m)
    mbar > 0 || throw(ArgumentError("mean segment number must be positive"))

    rhoA = rho * NA * A3_TO_M3
    z0 = π / 6 * rhoA * dot(x, m)
    z1 = π / 6 * rhoA * dot(x, m .* d)
    z2 = π / 6 * rhoA * dot(x, m .* d.^2)
    eta = π / 6 * rhoA * dot(x, m .* d.^3)

    0 < eta < ETA_MAX ||
        throw(ArgumentError("density is outside the physical packing range"))

    s = 1 - eta

    fhs = mbar * (
        3z1 * z2 / s +
        z2^3 / (eta * s^2) +
        (z2^3 / eta^2 - z0) * log(s)
    ) / z0

    gij = zeros(n, n)
    dg = zeros(n, n)

    for i in 1:n, j in 1:n
        q = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] = 1 / s + 3q * z2 / s^2 +
                    2(q * z2)^2 / s^3
        dg[i, j] = 1 / s^2 +
                   3q * z2 * (1 + eta) / (eta * s^3) +
                   (q * z2 / s^2)^2 * (4 + 2eta) / eta
    end

    fhc = 0.0
    for i in 1:n
        fhc += x[i] * (1 - m[i]) * log(gij[i, i])
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    eI1 = 0.0
    eI2 = 0.0

    for i in 0:6
        I1 += acoef[i + 1] * eta^i
        I2 += bcoef[i + 1] * eta^i
        eI1 += acoef[i + 1] * (i + 1) * eta^i
        eI2 += bcoef[i + 1] * (i + 1) * eta^i
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        term = x[i] * x[j] * m[i] * m[j] * p.sij[i, j]^3
        order1 += term * p.uij[i, j] / T
        order2 += term * (p.uij[i, j] / T)^2
    end

    c1 = _c1(eta, mbar)
    c2 = _c2(eta, mbar, c1)

    fdsp = -2π * rhoA * I1 * order1 -
           π * rhoA * mbar * c1 * I2 * order2
    ares = fhs + fhc + fdsp

    zhs = mbar * (
        eta / s +
        3z1 * z2 / (z0 * s^2) +
        z2^3 / z0 * (3 - eta) / s^3
    )

    zhc = 0.0
    for i in 1:n
        zhc += x[i] * (1 - m[i]) * eta * dg[i, i] / gij[i, i]
    end

    zdsp = -2π * rhoA * eI1 * order1 -
           π * rhoA * mbar * order2 * (c2 * I2 * eta + c1 * eI2)

    Z = 1 + zhs + zhc + zdsp

    return (a=ares, Z=Z, eta=eta, gij=gij)
end

function _pressure_from_eta(T, eta, x, p)
    z3t = π / 6 * dot(x, p.m .* p.d.^3)
    rhoA = eta / z3t
    rho = rhoA / (NA * A3_TO_M3)
    c = _raw(T, rho, x, p)
    return c.Z * rho * R * T, rho, c
end

function _roots(T, P, x, p)
    eta_hi = ETA_MAX * (1 - 1e-10)
    grid = vcat(10.0 .^ range(-12, -3, length=300),
                collect(range(1e-3, eta_hi, length=900)))
    roots = NamedTuple[]

    last_eta = NaN
    last_f = NaN

    for eta in grid
        q = try
            _pressure_from_eta(T, eta, x, p)
        catch
            nothing
        end
        q === nothing && continue

        pp, rho, c = q
        f = pp - P
        isfinite(f) && isfinite(c.Z) || continue

        if abs(f) / max(P, 1.0) < 1e-11
            c.Z > 0 && push!(roots, (eta=eta, rho=rho, c=c))
        elseif isfinite(last_f) && signbit(f) != signbit(last_f)
            lo = last_eta
            hi = eta
            flo = last_f
            root_eta = 0.5 * (lo + hi)

            for _ in 1:120
                mid = 0.5 * (lo + hi)
                pm, _, _ = _pressure_from_eta(T, mid, x, p)
                fm = pm - P
                root_eta = mid

                if abs(fm) / max(P, 1.0) < 1e-12 ||
                   hi - lo < 1e-13
                    break
                end

                if signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end

            pr, rr, cr = _pressure_from_eta(T, root_eta, x, p)
            if isfinite(pr) && cr.Z > 0 &&
               all(abs(root_eta - z.eta) > 1e-7 for z in roots)
                push!(roots, (eta=root_eta, rho=rr, c=cr))
            end
        end

        last_eta = eta
        last_f = f
    end

    return roots
end

function _state_at_root(T, x, p, selected)
    eta = selected.eta
    rho = selected.rho
    c = selected.c

    hstep = max(1e-3, 1e-4 * T)

    am2 = _raw(T - 2hstep, rho, x,
               _parameters(T - 2hstep, p.m, p.sigma, p.epsilon, p.kij)).a
    am1 = _raw(T - hstep, rho, x,
               _parameters(T - hstep, p.m, p.sigma, p.epsilon, p.kij)).a
    ap1 = _raw(T + hstep, rho, x,
               _parameters(T + hstep, p.m, p.sigma, p.epsilon, p.kij)).a
    ap2 = _raw(T + 2hstep, rho, x,
               _parameters(T + 2hstep, p.m, p.sigma, p.epsilon, p.kij)).a

    dadt = (am2 - 8am1 + 8ap1 - ap2) / (12hstep)

    n = length(x)
    dadx = zeros(n)

    for k in 1:n
        h = 1e-6
        xp = copy(x)
        xm = copy(x)
        xp[k] += h

        if x[k] > h
            xm[k] -= h
            dadx[k] = (_raw(T, rho, xp, p).a -
                       _raw(T, rho, xm, p).a) / (2h)
        else
            dadx[k] = (_raw(T, rho, xp, p).a - c.a) / h
        end
    end

    correction = dot(x, dadx)
    lnphi = c.a .+ c.Z .- 1 .+ dadx .- correction .- log(c.Z)

    hres = R * T * (-T * dadt + c.Z - 1)
    sres = R * (-T * dadt - c.a + log(c.Z))

    return (rho=rho, Z=c.Z, a=c.a, lnphi=lnphi,
            Ares=R * T * c.a, Hres=hres, Sres=sres, eta=eta)
end

function _select_state(T, P, x, p, phase)
    isfinite(P) && P > 0 || throw(ArgumentError("pressure must be positive"))

    key = lowercase(String(phase))
    key in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, x, p)
    isempty(roots) && return nothing

    selected = if key == "vapor"
        roots[argmin([q.eta for q in roots])]
    elseif key == "liquid"
        roots[argmax([q.eta for q in roots])]
    else
        roots[argmin([q.c.a + q.c.Z - 1 - log(q.c.Z) for q in roots])]
    end

    return _state_at_root(T, x, p, selected)
end

function _invalid_state(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    xx, mm, ss, ee, kk = _prepare(T, x, m, sigma_A, epsilon_K, kij)

    mw = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mw) == length(xx) ||
        throw(ArgumentError("molar mass has the wrong dimension"))
    all(mw .> 0) || throw(ArgumentError("molar mass must be positive"))

    result = _select_state(T, P, xx,
                           _parameters(T, mm, ss, ee, kk), phase)
    result === nothing && return _invalid_state(length(xx))

    phi = exp.(result.lnphi)
    mwmix = dot(xx, mw) / 1000

    return (
        rho_mol_m3=result.rho,
        rho_mass_kg_m3=result.rho * mwmix,
        Z=result.Z,
        Ares_J_mol=result.Ares,
        Hres_J_mol=result.Hres,
        Sres_J_mol_K=result.Sres,
        phi=phi,
        lnphi=result.lnphi,
        converged=all(isfinite, (result.rho, result.Z, result.Ares,
                                 result.Hres, result.Sres)) &&
                   all(isfinite, result.lnphi)
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    xx, mm, ss, ee, kk = _prepare(T, x, m, sigma_A, epsilon_K, kij)

    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("density must be positive"))

    c = _raw(T, rho, xx, _parameters(T, mm, ss, ee, kk))

    return (
        P_Pa=c.Z * rho * R * T,
        Z=c.Z,
        Ares_J_mol=R * T * c.a,
        converged=isfinite(c.Z) && isfinite(c.a)
    )
end

function _bubble_at(T, P, xl, p)
    liquid = _select_state(T, P, xl, p, "liquid")
    liquid === nothing && return nothing

    y = copy(xl)

    for _ in 1:160
        vapor = _select_state(T, P, y, p, "vapor")
        vapor === nothing && return nothing

        raw = xl .* exp.(clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0))
        total = sum(raw)
        total > 0 && isfinite(total) || return nothing

        yn = raw ./ total
        ynew = 0.5 .* y .+ 0.5 .* yn

        if maximum(abs.(ynew .- y)) < 1e-10
            vapor = _select_state(T, P, yn, p, "vapor")
            vapor === nothing && return nothing
            raw = xl .* exp.(clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0))
            total = sum(raw)
            return (f=total - 1, y=raw ./ total,
                    liquid=liquid, vapor=vapor)
        end

        y = ynew
    end

    vapor = _select_state(T, P, y, p, "vapor")
    vapor === nothing && return nothing
    raw = xl .* exp.(clamp.(liquid.lnphi .- vapor.lnphi, -60.0, 60.0))
    total = sum(raw)

    return (f=total - 1, y=raw ./ total,
            liquid=liquid, vapor=vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xl = x_liquid isa Number ?
         [Float64(x_liquid), 1 - Float64(x_liquid)] :
         Float64.(collect(x_liquid))

    length(xl) == 2 ||
        throw(ArgumentError("bubble point requires a binary liquid"))

    T = Float64(T_K)
    xx, mm, ss, ee, kk = _prepare(T, xl, m, sigma_A, epsilon_K, kij)

    mw = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mw) == 2 ||
        throw(ArgumentError("molar mass has the wrong dimension"))
    all(mw .> 0) || throw(ArgumentError("molar mass must be positive"))

    p = _parameters(T, mm, ss, ee, kk)
    pressures = 10.0 .^ range(-1, 10, length=180)

    previous_P = NaN
    previous_f = NaN
    bracket = nothing

    for P in pressures
        q = _bubble_at(T, P, xx, p)
        q === nothing && continue
        isfinite(q.f) || continue

        if isfinite(previous_f) && signbit(previous_f) != signbit(q.f)
            bracket = (previous_P, P, previous_f)
            break
        end

        previous_P = P
        previous_f = q.f
    end

    bracket === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    lo, hi, flo = bracket
    best = nothing

    for _ in 1:120
        mid = sqrt(lo * hi)
        q = _bubble_at(T, mid, xx, p)
        q === nothing && break

        best = (mid, q)
        abs(q.f) < 1e-10 && break

        if signbit(flo) == signbit(q.f)
            lo = mid
            flo = q.f
        else
            hi = mid
        end
    end

    best === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    P, q = best
    return (
        P_Pa=P,
        y_vapor=q.y,
        rho_liquid_mol_m3=q.liquid.rho,
        rho_vapor_mol_m3=q.vapor.rho,
        converged=abs(q.f) < 1e-7
    )
end

end