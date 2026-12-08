module ScientificPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const A0 = (
     0.9105631445,   0.6361281449,   2.6861347891,
   -26.547362491,   97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,  -2.5030047259,
    21.419793629,  -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,   0.5962700728,
    -1.7241829131,  -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,  -4.0025849485,
   -21.003576815,   26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,   3.8925673390,
   -17.215471648,  192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,  -9.1558561530,
    20.642075974, -38.804430052,    93.626774077,
   -29.666905585
)

function _vector(v, name)
    w = Float64.(collect(v))
    isempty(w) && throw(ArgumentError("$name must not be empty"))
    any(z -> !isfinite(z), w) &&
        throw(ArgumentError("$name must contain finite values"))
    return w
end

function _validate(T, x0, m0, sigma0, epsilon0, kij0;
                   pressure=nothing, density=nothing, molar_mass=nothing)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    x = _vector(x0, "composition")
    m = _vector(m0, "m")
    sigma = _vector(sigma0, "sigma_A")
    epsilon = _vector(epsilon0, "epsilon_K")
    n = length(x)

    length(m) == n && length(sigma) == n && length(epsilon) == n ||
        throw(DimensionMismatch("all component vectors must have equal length"))
    all(z -> z > 0, m) || throw(ArgumentError("m values must be positive"))
    all(z -> z > 0, sigma) ||
        throw(ArgumentError("sigma_A values must be positive"))
    all(z -> z > 0, epsilon) ||
        throw(ArgumentError("epsilon_K values must be positive"))
    all(z -> z >= 0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    isfinite(sx) && sx > 0 ||
        throw(ArgumentError("composition must have a positive sum"))
    x ./= sx

    K = Matrix{Float64}(kij0)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-component square matrix"))
    any(z -> !isfinite(z), K) &&
        throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            K[i, j] < 1 && K[j, i] < 1 ||
                throw(ArgumentError("kij must give positive unlike energies"))
        end
    end

    if pressure !== nothing
        isfinite(pressure) && pressure > 0 ||
            throw(ArgumentError("pressure must be positive and finite"))
    end
    if density !== nothing
        isfinite(density) && density > 0 ||
            throw(ArgumentError("molar density must be positive and finite"))
    end

    M = nothing
    if molar_mass !== nothing
        M = _vector(molar_mass, "molar_mass_g_mol")
        length(M) == n ||
            throw(DimensionMismatch("molar-mass vector has the wrong length"))
        all(z -> z > 0, M) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return x, m, sigma, epsilon, K, M
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    a = ntuple(i -> A0[i] + f1*A1[i] + f2*A2[i], 7)
    b = ntuple(i -> B0[i] + f1*B1[i] + f2*B2[i], 7)
    return a, b
end

function _mixture_terms(T, rho_mol, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol * N_A * 1e-30

    zeta = ntuple(p -> begin
        power = p - 1
        (pi/6) * rho_number *
            sum(x[i] * m[i] * d[i]^power for i in eachindex(x))
    end, 4)

    mbar = sum(x .* m)
    M1 = 0.0
    M2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = (sigma[i] + sigma[j]) / 2
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) *
                      (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        M1 += weight * epsilonij_T
        M2 += weight * epsilonij_T^2
    end
    return d, zeta, mbar, M1, M2, rho_number
end

function _hard_sphere_energy(z)
    z0, z1, z2, z3 = z
    if z3 < 1e-9
        return 4*z3
    end
    om = 1 - z3
    return (3*z1*z2/om +
            z2^3/(z3*om^2) +
            (z2^3/z3^2 - z0)*log(om)) / z0
end

function _g_hs(di, dj, z2, z3)
    om = 1 - z3
    q = di*dj/(di + dj)
    return 1/om + q*3*z2/om^2 + q^2*2*z2^2/om^3
end

function _c1(eta, mbar)
    q1 = (8*eta - 2*eta^2)/(1 - eta)^4
    q2 = (20*eta - 27*eta^2 + 12*eta^3 - 2*eta^4) /
         ((1 - eta)*(2 - eta))^2
    return inv(1 + mbar*q1 + (1 - mbar)*q2)
end

function _ares(T, rho_mol, x, m, sigma, epsilon, kij)
    d, z, mbar, M1, M2, rho_number =
        _mixture_terms(T, rho_mol, x, m, sigma, epsilon, kij)
    z0, z1, z2, eta = z
    0 <= eta < 1 || return NaN

    ahs = _hard_sphere_energy(z)
    ahc = mbar * ahs
    for i in eachindex(x)
        gii = _g_hs(d[i], d[i], z2, eta)
        ahc -= x[i] * (m[i] - 1) * log(gii)
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = sum(acoef[j+1] * eta^j for j in 0:6)
    I2 = sum(bcoef[j+1] * eta^j for j in 0:6)
    adisp = -2*pi*rho_number*I1*M1 -
            pi*rho_number*mbar*_c1(eta, mbar)*I2*M2
    return ahc + adisp
end

function _zfactor(T, rho_mol, x, m, sigma, epsilon, kij)
    d, z, mbar, M1, M2, rho_number =
        _mixture_terms(T, rho_mol, x, m, sigma, epsilon, kij)
    z0, z1, z2, eta = z
    0 <= eta < 1 || return NaN
    om = 1 - eta

    Zhs = eta/om +
          3*z1*z2/(z0*om^2) +
          (3*z2^3 - eta*z2^3)/(z0*om^3)

    Zhc = mbar * Zhs
    for i in eachindex(x)
        q = d[i]/2
        gii = _g_hs(d[i], d[i], z2, eta)
        rho_dg = eta/om^2 +
                 q*(3*z2/om^2 + 6*z2*eta/om^3) +
                 q^2*(4*z2^2/om^3 + 6*z2^2*eta/om^4)
        Zhc -= x[i] * (m[i] - 1) * rho_dg/gii
    end

    acoef, bcoef = _coefficients(mbar)
    I2 = sum(bcoef[j+1] * eta^j for j in 0:6)
    detaI1 = sum(acoef[j+1] * (j+1) * eta^j for j in 0:6)
    detaI2 = sum(bcoef[j+1] * (j+1) * eta^j for j in 0:6)

    C1 = _c1(eta, mbar)
    dbracket = mbar*(-4*eta^2 + 20*eta + 8)/om^5 +
               (1-mbar)*(2*eta^3 + 12*eta^2 - 48*eta + 40) /
               ((1-eta)*(2-eta))^3
    C2 = -C1^2 * dbracket

    Zdisp = -2*pi*rho_number*detaI1*M1 -
            pi*rho_number*mbar*(C1*detaI2 + C2*eta*I2)*M2
    return 1 + Zhc + Zdisp
end

function _raw_pressure(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, Z
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                           epsilon_K, kij)
    xn, mn, sn, en, K, _ =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij;
                  density=rho_mol_m3)
    d = _diameters(T_K, sn, en)
    eta = (pi/6) * rho_mol_m3 * N_A * 1e-30 *
          sum(xn .* mn .* d.^3)
    if eta >= ETA_MAX
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    P, Z = _raw_pressure(T_K, rho_mol_m3, xn, mn, sn, en, K)
    a = _ares(T_K, rho_mol_m3, xn, mn, sn, en, K)
    ok = isfinite(P) && isfinite(Z) && isfinite(a)
    return (P_Pa=P, Z=Z, Ares_J_mol=R*T_K*a, converged=ok)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = (pi/6) * N_A * 1e-30 * sum(x .* m .* d.^3)
    return eta/denom
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij;
                        nscan=620)
    loglo = log(1e-12)
    loghi = log(ETA_MAX)
    roots = Float64[]
    preveta = exp(loglo)
    prevrho = _rho_from_eta(T, preveta, x, m, sigma, epsilon)
    prevf = first(_raw_pressure(T, prevrho, x, m, sigma, epsilon, kij)) -
            Ptarget

    for k in 1:nscan
        eta = exp(loglo + (loghi-loglo)*k/nscan)
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = first(_raw_pressure(T, rho, x, m, sigma, epsilon, kij)) -
            Ptarget

        if isfinite(f) && isfinite(prevf) &&
           (f == 0 || signbit(f) != signbit(prevf))
            lo, hi = preveta, eta
            flo = prevf
            for iteration in 1:100
                mid = (lo + hi)/2
                mrho = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                fm = first(_raw_pressure(
                    T, mrho, x, m, sigma, epsilon, kij)) - Ptarget
                if !isfinite(fm)
                    hi = mid
                    continue
                end
                if signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
                abs(hi-lo) <= 2e-13*max(mid, 1e-12) && break
            end
            eroot = (lo + hi)/2
            rroot = _rho_from_eta(T, eroot, x, m, sigma, epsilon)
            if isempty(roots) ||
               abs(rroot-roots[end]) > 1e-7*max(rroot, roots[end])
                push!(roots, rroot)
            end
        end
        preveta, prevf = eta, f
    end
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return minimum(roots), true
    elseif phase == "liquid"
        return maximum(roots), true
    elseif phase == "stable"
        best = roots[1]
        bestscore = Inf
        for rho in roots
            Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
            a = _ares(T, rho, x, m, sigma, epsilon, kij)
            score = log(rho) + a + Z
            if isfinite(score) && score < bestscore
                bestscore = score
                best = rho
            end
        end
        return best, isfinite(bestscore)
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    Z > 0 && isfinite(Z) ||
        return fill(NaN, length(x))

    n = copy(x)
    V = 1/rho
    result = similar(x)
    for k in eachindex(x)
        h = min(1e-6, 0.2*n[k])
        if h > 1e-12
            np = copy(n)
            nm = copy(n)
            np[k] += h
            nm[k] -= h
            Np = sum(np)
            Nm = sum(nm)
            fp = Np * _ares(T, Np/V, np/Np, m, sigma, epsilon, kij)
            fm = Nm * _ares(T, Nm/V, nm/Nm, m, sigma, epsilon, kij)
            mu = (fp-fm)/(2*h)
        else
            h = 1e-7
            np = copy(n)
            np[k] += h
            Np = sum(np)
            fp = Np * _ares(T, Np/V, np/Np, m, sigma, epsilon, kij)
            f0 = _ares(T, rho, x, m, sigma, epsilon, kij)
            mu = (fp-f0)/h
        end
        result[k] = mu - log(Z)
    end
    return result
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    rho, ok = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    if !ok
        return (rho=NaN, Z=NaN, a=NaN,
                lnphi=fill(NaN, length(x)), converged=false)
    end
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    a = _ares(T, rho, x, m, sigma, epsilon, kij)
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    ok = isfinite(Z) && Z > 0 && isfinite(a) &&
         all(isfinite, lp)
    return (rho=rho, Z=Z, a=a, lnphi=lp, converged=ok)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xn, mn, sn, en, K, _ =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij;
                  pressure=P_Pa, molar_mass=molar_mass_g_mol)
    ph = lowercase(String(phase))
    st = _phase_state(T_K, P_Pa, xn, mn, sn, en, K, ph)
    if !st.converged
        return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
                Hres_J_mol=NaN, Sres_J_mol_K=NaN,
                lnphi=fill(NaN, length(xn)),
                phi=fill(NaN, length(xn)), converged=false)
    end

    hT = max(1e-3, T_K*1e-4)
    Tp = T_K + hT
    Tm = T_K - hT
    if Tm <= 0
        Tm = T_K
        Tp = T_K + hT
        ap = _ares(Tp, st.rho, xn, mn, sn, en, K)
        am = st.a
        da_dT = (ap-am)/(Tp-Tm)
    else
        ap = _ares(Tp, st.rho, xn, mn, sn, en, K)
        am = _ares(Tm, st.rho, xn, mn, sn, en, K)
        da_dT = (ap-am)/(Tp-Tm)
    end

    Hres = R*T_K*(-T_K*da_dT + st.Z - 1)
    Sres = R*(-T_K*da_dT - st.a + log(st.Z))
    phi = exp.(st.lnphi)
    ok = isfinite(Hres) && isfinite(Sres) && all(isfinite, phi)

    return (rho_mol_m3=st.rho,
            Z=st.Z,
            Ares_J_mol=R*T_K*st.a,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=st.lnphi,
            phi=phi,
            converged=ok)
end

function _equilibrium_at_pressure(T, P, x, m, sigma, epsilon, kij;
                                  y_initial=x)
    sl = _phase_state(T, P, x, m, sigma, epsilon, kij, "liquid")
    sl.converged ||
        return (f=NaN, y=copy(x), liquid=sl, vapor=sl, converged=false)

    y = max.(Float64.(y_initial), 1e-14)
    y ./= sum(y)
    converged = false

    for iteration in 1:140
        sv = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
        sv.converged ||
            return (f=NaN, y=y, liquid=sl, vapor=sv, converged=false)

        q = similar(y)
        for i in eachindex(y)
            q[i] = x[i] * exp(clamp(sl.lnphi[i]-sv.lnphi[i], -700, 700))
        end
        S = sum(q)
        isfinite(S) && S > 0 ||
            return (f=NaN, y=y, liquid=sl, vapor=sv, converged=false)
        ynew = q/S

        if maximum(abs.(ynew-y)) < 2e-11
            y = ynew
            converged = true
            break
        end
        y .= 0.35 .* y .+ 0.65 .* ynew
        y ./= sum(y)
    end

    sv = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
    if !(converged && sv.converged && sl.rho > 1.01*sv.rho)
        return (f=NaN, y=y, liquid=sl, vapor=sv, converged=false)
    end

    q = [x[i] * exp(clamp(sl.lnphi[i]-sv.lnphi[i], -700, 700))
         for i in eachindex(x)]
    S = sum(q)
    yfinal = q/S
    return (f=log(S), y=yfinal, liquid=sl, vapor=sv,
            converged=isfinite(S) && S > 0)
end

function _bubble_failure()
    return (P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mn, sn, en, K, _ =
        _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  molar_mass=molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point supports binary systems only"))

    logPmin = log(100.0)
    logPmax = log(2.0e8)
    previous = nothing
    bracket = nothing
    closest = nothing
    yguess = copy(x)

    for k in 0:72
        lp = logPmin + (logPmax-logPmin)*k/72
        P = exp(lp)
        eq = _equilibrium_at_pressure(
            T_K, P, x, mn, sn, en, K; y_initial=yguess)
        if eq.converged && isfinite(eq.f)
            yguess = eq.y
            if closest === nothing || abs(eq.f) < abs(closest[3].f)
                closest = (lp, P, eq)
            end
            if abs(eq.f) < 1e-10
                bracket = (lp, lp, eq, eq)
                break
            end
            if previous !== nothing &&
               signbit(previous[3].f) != signbit(eq.f)
                bracket = (previous[1], lp, previous[3], eq)
                break
            end
            previous = (lp, P, eq)
        end
    end

    if bracket === nothing
        if closest !== nothing && abs(closest[3].f) < 1e-5
            eq = closest[3]
            return (P_Pa=closest[2],
                    y_vapor=eq.y/sum(eq.y),
                    rho_liquid_mol_m3=eq.liquid.rho,
                    rho_vapor_mol_m3=eq.vapor.rho,
                    converged=true)
        end
        return _bubble_failure()
    end

    lo, hi, elo, ehi = bracket
    if lo == hi
        finalP = exp(lo)
        finaleq = elo
    else
        flo = elo.f
        finaleq = abs(elo.f) < abs(ehi.f) ? elo : ehi
        finalP = abs(elo.f) < abs(ehi.f) ? exp(lo) : exp(hi)

        for iteration in 1:70
            mid = (lo+hi)/2
            Pmid = exp(mid)
            ystart = finaleq.y
            emid = _equilibrium_at_pressure(
                T_K, Pmid, x, mn, sn, en, K; y_initial=ystart)
            if !emid.converged
                mid = 0.75*lo + 0.25*hi
                Pmid = exp(mid)
                emid = _equilibrium_at_pressure(
                    T_K, Pmid, x, mn, sn, en, K; y_initial=ystart)
                emid.converged || break
            end

            finalP, finaleq = Pmid, emid
            if abs(emid.f) < 2e-10 ||
               abs(hi-lo) < 2e-11
                break
            end
            if signbit(emid.f) == signbit(flo)
                lo = mid
                flo = emid.f
            else
                hi = mid
            end
        end
    end

    ok = finaleq.converged && abs(finaleq.f) < 1e-6 &&
         finaleq.liquid.rho > finaleq.vapor.rho &&
         all(z -> isfinite(z) && z >= 0, finaleq.y)
    return (P_Pa=finalP,
            y_vapor=finaleq.y/sum(finaleq.y),
            rho_liquid_mol_m3=finaleq.liquid.rho,
            rho_vapor_mol_m3=finaleq.vapor.rho,
            converged=ok)
end

end