module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANG3_PER_M3 = 1.0e-30
const ETA_MAX = 0.74045

const A0 = [
    0.91056314451539, 0.63612814494991, 2.68613478913903,
   -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
]
const A1 = [
   -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
   -33.7469229297323
]
const A2 = [
   -0.09061483509767, 0.45278428063920, 0.59627007280101,
   -1.72418291311787, -4.13021125311661, 13.7766318697211,
   -8.67284703679646
]
const B0 = [
    0.72409469413165, 2.2382791861, -4.0025849485,
   -21.003576815, 26.855641363, 206.55133841,
   -355.60235612
]
const B1 = [
   -0.57554980753450, 0.6995095521, 3.8925673390,
   -17.215471648, 192.67226447, -161.82646165,
   -165.20769346
]
const B2 = [
    0.09768831158356, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077,
   -29.666905585
]

const ETA_GRID = vcat(
    [10.0^(-12.0 + 10.0*i/179.0) for i in 0:179],
    [0.01 + (ETA_MAX - 0.01)*i/420.0 for i in 1:420]
)

function _validate(T, p, x, m, sigma, epsilon, mass, kij; pressure=true)
    T = Float64(T)
    pressure && (p = Float64(p))
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    mw = Float64.(collect(mass))
    kk = Float64.(kij)

    n = length(xx)
    n == 1 || n == 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive"))
    if pressure
        isfinite(p) && p > 0 || throw(ArgumentError("pressure must be positive"))
    end
    all(isfinite, xx) && all(xx .>= 0) || throw(ArgumentError("composition must be nonnegative and finite"))
    sum(xx) > 0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sum(xx)
    all(isfinite, mm) && all(mm .> 0) || throw(ArgumentError("m must be positive"))
    all(isfinite, ss) && all(ss .> 0) || throw(ArgumentError("sigma_A must be positive"))
    all(isfinite, ee) && all(ee .> 0) || throw(ArgumentError("epsilon_K must be positive"))
    all(isfinite, mw) && all(mw .> 0) || throw(ArgumentError("molar masses must be positive"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) < 1e-10 || throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) < 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return T, p, xx, mm, ss, ee, mw, kk
end

function _diameters(T, sigma, epsilon)
    sigma .* (1 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    q = (mbar - 1.0) / mbar
    r = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    a = A0 .+ q .* A1 .+ r .* A2
    b = B0 .+ q .* B1 .+ r .* B2
    return a, b
end

function _thermo(T, rho, x, m, sigma, epsilon, kij)
    rho > 0 || return (valid=false, p=NaN, z=NaN, a=NaN)
    d = _diameters(T, sigma, epsilon)
    n = length(x)
    mbar = dot(x, m)
    q0 = pi/6.0 * mbar
    q1 = pi/6.0 * dot(x .* m, d)
    q2 = pi/6.0 * dot(x .* m, d.^2)
    q3 = pi/6.0 * dot(x .* m, d.^3)
    rhoa = rho * NA * ANG3_PER_M3
    eta = rhoa * q3
    if !(0 < eta < ETA_MAX) || !isfinite(eta)
        return (valid=false, p=NaN, z=NaN, a=NaN)
    end

    z0 = rhoa*q0
    z1 = rhoa*q1
    z2 = rhoa*q2
    z3 = eta
    oneeta = 1.0 - eta

    sigij = zeros(n, n)
    uij = zeros(n, n)
    dij = zeros(n, n)
    for i in 1:n, j in 1:n
        sigij[i, j] = 0.5*(sigma[i] + sigma[j])
        uij[i, j] = sqrt(epsilon[i]*epsilon[j])*(1.0 - kij[i, j])
        dij[i, j] = d[i]*d[j]/(d[i] + d[j])
    end

    g = zeros(n, n)
    dg = zeros(n, n)
    for i in 1:n, j in 1:n
        g[i, j] = 1.0/oneeta +
            3.0*dij[i, j]*z2/oneeta^2 +
            2.0*(dij[i, j]*z2)^2/oneeta^3
        dg[i, j] = 1.0/oneeta^2 +
            3.0*dij[i, j]*z2*(1.0 + eta)/(eta*oneeta^3) +
            (dij[i, j]*z2/oneeta^2)^2*(4.0 + 2.0*eta)/eta
    end

    zhs = mbar*(z3/oneeta +
        3.0*z1*z2/(z0*oneeta^2) +
        z2^3*(3.0 - z3)/(z0*oneeta^3))

    zhc = mbar*zhs
    for i in 1:n
        zhc += x[i]*(1.0 - m[i])*eta/g[i, i]*dg[i, i]
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    power = 1.0
    for j in 0:6
        I1 += acoef[j+1]*power
        I2 += bcoef[j+1]*power
        d_eta_I1 += acoef[j+1]*(j+1)*power
        d_eta_I2 += bcoef[j+1]*(j+1)*power
        power *= eta
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        term = x[i]*x[j]*m[i]*m[j]*sigij[i, j]^3
        order1 += term*uij[i, j]/T
        order2 += term*(uij[i, j]/T)^2
    end

    c1 = 1.0/(1.0 +
        mbar*(8.0*eta - 2.0*eta^2)/oneeta^4 +
        (1.0 - mbar)*(20.0*eta - 27.0*eta^2 + 12.0*eta^3 - 2.0*eta^4)/
        (oneeta*(2.0 - eta))^2)

    c2 = -c1^2*(
        mbar*(-4.0*eta^2 + 20.0*eta + 8.0)/oneeta^5 +
        (1.0 - mbar)*(2.0*eta^3 + 12.0*eta^2 - 48.0*eta + 40.0)/
        (oneeta*(2.0 - eta))^3)

    zdisp = -2.0*pi*rhoa*d_eta_I1*order1 -
        pi*rhoa*mbar*order2*(c2*I2*eta + c1*d_eta_I2)

    fhs = mbar*(3.0*z1*z2/oneeta +
        z2^3/(z3*oneeta^2) +
        (z2^3/z3^2 - z0)*log(oneeta))/z0
    fhc = 0.0
    for i in 1:n
        fhc += x[i]*(1.0 - m[i])*log(g[i, i])
    end
    fdsp = -2.0*pi*rhoa*I1*order1 -
        pi*rhoa*c1*mbar*I2*order2

    z = 1.0 + zhs + zhc + zdisp
    a = fhs + fhc + fdsp
    isfinite(z) && isfinite(a) && z > 0 ||
        return (valid=false, p=NaN, z=NaN, a=NaN)
    return (valid=true, p=z*rho*R*T, z=z, a=a)
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    q3 = pi/6.0 * dot(x .* m, d.^3)
    rho_factor = q3*NA*ANG3_PER_M3
    roots = Float64[]
    last_eta = 0.0
    last_f = NaN
    last_valid = false

    for eta in ETA_GRID
        rho = eta/rho_factor
        th = _thermo(T, rho, x, m, sigma, epsilon, kij)
        if th.valid
            f = th.p - P
            if last_valid && f*last_f < 0.0
                lo = last_eta
                hi = eta
                flo = last_f
                for _ in 1:70
                    mid = 0.5*(lo + hi)
                    tm = _thermo(T, mid/rho_factor, x, m, sigma, epsilon, kij)
                    if !tm.valid
                        hi = mid
                        continue
                    end
                    fm = tm.p - P
                    if abs(fm) < 1e-8*max(P, 1.0)
                        lo = mid
                        hi = mid
                        break
                    elseif flo*fm <= 0.0
                        hi = mid
                    else
                        lo = mid
                        flo = fm
                    end
                end
                push!(roots, 0.5*(lo + hi)/rho_factor)
            elseif f == 0.0
                push!(roots, rho)
            end
            last_eta = eta
            last_f = f
            last_valid = true
        else
            last_valid = false
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1e-6*max(r, 1.0) && push!(unique_roots, r)
        isempty(unique_roots) && push!(unique_roots, r)
    end
    return unique_roots
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return (ok=false, rho=NaN, thermo=nothing)
    ph = String(phase)
    idx = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    elseif ph == "stable"
        best = 1
        bestg = Inf
        for i in eachindex(roots)
            th = _thermo(T, roots[i], x, m, sigma, epsilon, kij)
            g = th.a + th.z - 1.0 - log(th.z)
            if g < bestg
                bestg = g
                best = i
            end
        end
        best
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
    rho = roots[idx]
    return (ok=true, rho=rho,
        thermo=_thermo(T, rho, x, m, sigma, epsilon, kij))
end

function _partial_a(T, rho, x, m, sigma, epsilon, kij, k)
    h = 1e-5
    x0 = x[k]
    if x0 > 2.0*h
        xp = copy(x); xm = copy(x); xpp = copy(x); xmm = copy(x)
        xp[k] = x0 + h
        xm[k] = x0 - h
        xpp[k] = x0 + 2.0*h
        xmm[k] = x0 - 2.0*h
        return (-_thermo(T, rho, xpp, m, sigma, epsilon, kij).a +
            8.0*_thermo(T, rho, xp, m, sigma, epsilon, kij).a -
            8.0*_thermo(T, rho, xm, m, sigma, epsilon, kij).a +
            _thermo(T, rho, xmm, m, sigma, epsilon, kij).a)/(12.0*h)
    else
        f0 = _thermo(T, rho, x, m, sigma, epsilon, kij).a
        vals = Float64[]
        for j in 1:4
            xt = copy(x)
            xt[k] = x0 + j*h
            push!(vals, _thermo(T, rho, xt, m, sigma, epsilon, kij).a)
        end
        return (-25.0*f0 + 48.0*vals[1] - 36.0*vals[2] +
            16.0*vals[3] - 3.0*vals[4])/(12.0*h)
    end
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, th)
    n = length(x)
    partial = [_partial_a(T, rho, x, m, sigma, epsilon, kij, k) for k in 1:n]
    common = -dot(x, partial)
    lnphi = similar(x)
    for k in 1:n
        mu = common + partial[k] + th.a + th.z - 1.0
        lnphi[k] = mu - log(th.z)
    end
    return lnphi
end

function _phase(T, P, x, m, sigma, epsilon, kij, phase)
    selected = _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    selected.ok || return (ok=false, rho=NaN, lnphi=Float64[], thermo=nothing)
    lp = _lnphi(T, selected.rho, x, m, sigma, epsilon, kij, selected.thermo)
    return (ok=true, rho=selected.rho, lnphi=lp, thermo=selected.thermo)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, P, xx, mm, ss, ee, mw, kk =
        _validate(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    ph = String(phase)
    selected = _phase(T, P, xx, mm, ss, ee, kk, ph)
    if !selected.ok
        return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, phi=fill(NaN, length(xx)),
            lnphi=fill(NaN, length(xx)), converged=false, phase=ph)
    end

    rho = selected.rho
    th = selected.thermo
    h = max(1e-5, T*1e-4)
    fmm = _thermo(T - 2h, rho, xx, mm, ss, ee, kk).a
    fm = _thermo(T - h, rho, xx, mm, ss, ee, kk).a
    fp = _thermo(T + h, rho, xx, mm, ss, ee, kk).a
    fpp = _thermo(T + 2h, rho, xx, mm, ss, ee, kk).a
    dadt = (-fpp + 8.0*fp - 8.0*fm + fmm)/(12.0*h)

    sres = R*(-T*dadt - th.a + log(th.z))
    hres = R*T*(-T*dadt + th.z - 1.0)
    lp = selected.lnphi
    phi = exp.(clamp.(lp, -700.0, 700.0))
    mwmix = dot(xx, mw)

    return (rho_mol_m3=rho, Z=th.z, Ares_J_mol=R*T*th.a,
        Hres_J_mol=hres, Sres_J_mol_K=sres, phi=phi, lnphi=lp,
        mass_density_kg_m3=rho*mwmix/1000.0,
        converged=true, phase=ph)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    rho > 0 || throw(ArgumentError("density must be positive"))
    T, _, xx, mm, ss, ee, _, kk =
        _validate(T, 1.0, x, m, sigma_A, epsilon_K,
                  fill(1.0, length(collect(x))), kij)
    th = _thermo(T, rho, xx, mm, ss, ee, kk)
    if !th.valid
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    return (P_Pa=th.p, Z=th.z, Ares_J_mol=R*T*th.a, converged=true)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    x1 = Float64(x_liquid)
    0.0 <= x1 <= 1.0 || throw(ArgumentError("x_liquid must lie between zero and one"))
    length(collect(m)) == 2 || throw(ArgumentError("bubble_point requires two components"))
    xx = [x1, 1.0 - x1]
    T, _, xx, mm, ss, ee, mw, kk =
        _validate(T, 1.0, xx, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    P = 1.0e5
    y = copy(xx)
    L = nothing
    V = nothing
    for trialP in (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8)
        L0 = _phase(T, trialP, xx, mm, ss, ee, kk, "liquid")
        V0 = _phase(T, trialP, y, mm, ss, ee, kk, "vapor")
        if L0.ok && V0.ok
            P = trialP
            L = L0
            V = V0
            break
        end
    end
    L === nothing && return (P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN, converged=false)

    for _ in 1:60
        L = _phase(T, P, xx, mm, ss, ee, kk, "liquid")
        V = _phase(T, P, y, mm, ss, ee, kk, "vapor")
        if !(L.ok && V.ok)
            P = min(1.0e9, max(1.0e2, P*2.0))
            continue
        end

        logK = L.lnphi .- V.lnphi
        K = exp.(clamp.(logK, -100.0, 100.0))
        s = dot(xx, K)
        ynew = xx .* K ./ s
        dp = log(max(s, 1e-12))
        Pnew = clamp(P*exp(clamp(dp, -1.5, 1.5)), 1.0e2, 1.0e9)
        ydiff = maximum(abs.(ynew .- y))
        if abs(dp) < 1e-8 && ydiff < 1e-8
            return (P_Pa=P, y_vapor=ynew,
                rho_liquid_mol_m3=L.rho, rho_vapor_mol_m3=V.rho,
                converged=true)
        end
        y = 0.5 .* y .+ 0.5 .* ynew
        P = sqrt(P*Pnew)
    end

    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=L.rho,
        rho_vapor_mol_m3=V.rho, converged=false)
end

end