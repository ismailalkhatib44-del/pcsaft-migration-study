module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404
const ETA_SCAN_MAX = ETA_MAX * (1.0 - 1e-12)

const ACOEF = Float64[
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEF = Float64[
     0.72409469413165    -0.57554980753450     0.09768831158356;
     2.23827918609380     0.69950955214436    -0.25575749816100;
    -4.00258494846342     3.89256733895307    -9.15585615297321;
   -21.0035768148465    -17.2154716477721     20.6420759743972;
    26.8556413626615    192.672264465250     -38.8044300520629;
   206.551338406619    -161.826461648764      93.6267740766906;
  -355.602356122079    -165.207693455561     -29.6669055851473
]

function _inputs(x, m, sigma_A, epsilon_K, kij; molar_mass=nothing)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n in (1, 2) || throw(ArgumentError("PC-SAFT supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m must match x"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must match x"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must match x"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        if i < n
            for j in (i + 1):n
                isapprox(K[i, j], K[j, i]; atol=1e-12, rtol=1e-10) ||
                    throw(ArgumentError("kij must be symmetric"))
            end
        end
    end

    M = nothing
    if molar_mass !== nothing
        M = Float64.(collect(molar_mass))
        length(M) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must match x"))
        all(v -> isfinite(v) && v > 0.0, M) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return xv, mv, sv, ev, K, M
end

_diameters(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 ||
        throw(DomainError(rho_mol, "molar density must be positive"))

    d = _diameters(T, sigma, epsilon)
    rhoN = rho_mol * N_A * 1e-30
    fac = pi * rhoN / 6.0

    z0 = fac * sum(x .* m)
    z1 = fac * sum(x .* m .* d)
    z2 = fac * sum(x .* m .* d.^2)
    z3 = fac * sum(x .* m .* d.^3)
    eta = z3

    (eta > 0.0 && eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction is outside the PC-SAFT domain"))

    mbar = sum(x .* m)
    q = 1.0 - eta

    ahs = (
        3.0*z1*z2/q +
        z2^3/(z3*q^2) +
        (z2^3/z3^2 - z0)*log1p(-z3)
    ) / z0
    ahc = mbar * ahs

    n = length(x)
    gdiag = zeros(n)
    dgdiag = zeros(n)
    dz2deta = z2 / eta

    for i in 1:n
        D = d[i] / 2.0
        g = 1.0/q + 3.0*D*z2/q^2 + 2.0*(D*z2)^2/q^3
        dg = 1.0/q^2 +
             3.0*D*(dz2deta/q^2 + 2.0*z2/q^3) +
             4.0*D^2*z2*dz2deta/q^3 +
             6.0*D^2*z2^2/q^4
        gdiag[i] = g
        dgdiag[i] = dg
        ahc -= x[i] * (m[i] - 1.0) * log(g)
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            sigij = (sigma[i] + sigma[j]) / 2.0
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            common = x[i] * x[j] * m[i] * m[j] * sigij^3
            order1 += common * eij / T
            order2 += common * (eij / T)^2
        end
    end

    a = zeros(7)
    b = zeros(7)
    u = 1.0 - 1.0/mbar
    v = (1.0 - 1.0/mbar) * (1.0 - 2.0/mbar)

    for j in 1:7
        a[j] = ACOEF[j, 1] + u*ACOEF[j, 2] + v*ACOEF[j, 3]
        b[j] = BCOEF[j, 1] + u*BCOEF[j, 2] + v*BCOEF[j, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_etaI1 = 0.0
    d_etaI2 = 0.0
    epow = 1.0

    for j in 0:6
        I1 += a[j + 1] * epow
        I2 += b[j + 1] * epow
        d_etaI1 += (j + 1) * a[j + 1] * epow
        d_etaI2 += (j + 1) * b[j + 1] * epow
        epow *= eta
    end

    denC = 1.0 +
           mbar*(8.0*eta - 2.0*eta^2)/q^4 +
           (1.0 - mbar) *
           (20.0*eta - 27.0*eta^2 + 12.0*eta^3 - 2.0*eta^4) /
           (q*(2.0 - eta))^2
    C1 = 1.0 / denC

    C2 = -C1^2 * (
        mbar*(-4.0*eta^2 + 20.0*eta + 8.0)/q^5 +
        (1.0 - mbar) *
        (2.0*eta^3 + 12.0*eta^2 - 48.0*eta + 40.0) /
        (q*(2.0 - eta))^3
    )

    adisp = -2.0*pi*rhoN*I1*order1 -
             pi*rhoN*mbar*C1*I2*order2
    ares = ahc + adisp

    Zhs = mbar * (
        eta/q +
        3.0*z1*z2/(z0*q^2) +
        z2^3*(3.0 - eta)/(z0*q^3)
    )

    Zhc = 0.0
    for i in 1:n
        Zhc += x[i]*(1.0 - m[i])*eta*dgdiag[i]/gdiag[i]
    end

    Zdisp = -2.0*pi*rhoN*d_etaI1*order1 -
             pi*rhoN*mbar*(C1*d_etaI2 + C2*eta*I2)*order2
    Z = 1.0 + Zhs + Zhc + Zdisp

    return (a=ares, Z=Z, eta=eta)
end

_ares_only(T, rho, x, m, sigma, epsilon, kij) =
    _core(T, rho, x, m, sigma, epsilon, kij).a

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = (pi/6.0) * N_A * 1e-30 * sum(x .* m .* d.^3)
    return eta / denom
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * c.Z
end

function _bisect_eta(T, P, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_eta(T, lo, x, m, sigma, epsilon, kij) - P
    fhi = _pressure_eta(T, hi, x, m, sigma, epsilon, kij) - P

    isfinite(flo) && isfinite(fhi) && flo*fhi <= 0.0 || return nothing

    for _ in 1:100
        mid = (lo + hi) / 2.0
        fm = _pressure_eta(T, mid, x, m, sigma, epsilon, kij) - P
        isfinite(fm) || return nothing

        if abs(fm) <= 2e-11*max(P, 1.0) ||
           hi - lo <= 2e-13*max(mid, 1e-8)
            return mid
        end

        if flo*fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end

    return (lo + hi) / 2.0
end

function _vapor_eta(T, P, x, m, sigma, epsilon, kij)
    last_eta = 1e-14
    last_f = _pressure_eta(T, last_eta, x, m, sigma, epsilon, kij) - P

    for le in range(log(1e-14), log(ETA_SCAN_MAX), length=240)
        eta = exp(le)
        f = _pressure_eta(T, eta, x, m, sigma, epsilon, kij) - P

        if isfinite(f) && last_f*f <= 0.0
            return _bisect_eta(
                T, P, last_eta, eta, x, m, sigma, epsilon, kij
            )
        end

        last_eta = eta
        last_f = f
    end

    return nothing
end

function _liquid_eta(T, P, x, m, sigma, epsilon, kij)
    last_eta = ETA_SCAN_MAX
    last_f = _pressure_eta(
        T, last_eta, x, m, sigma, epsilon, kij
    ) - P
    isfinite(last_f) && last_f >= 0.0 || return nothing

    for k in 1:280
        eta = ETA_SCAN_MAX * (1.0 - k/281.0)
        eta = max(eta, 1e-14)
        f = _pressure_eta(T, eta, x, m, sigma, epsilon, kij) - P

        if isfinite(f) && last_f*f <= 0.0
            return _bisect_eta(
                T, P, eta, last_eta, x, m, sigma, epsilon, kij
            )
        end

        last_eta = eta
        last_f = f
    end

    f = _pressure_eta(T, 1e-14, x, m, sigma, epsilon, kij) - P
    if isfinite(f) && last_f*f <= 0.0
        return _bisect_eta(
            T, P, 1e-14, last_eta, x, m, sigma, epsilon, kij
        )
    end

    return nothing
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    ev = _vapor_eta(T, P, x, m, sigma, epsilon, kij)
    el = _liquid_eta(T, P, x, m, sigma, epsilon, kij)

    if phase == "vapor"
        eta = ev
    elseif phase == "liquid"
        eta = el
    else
        if ev === nothing
            return el === nothing ? nothing :
                _rho_from_eta(T, el, x, m, sigma, epsilon)
        end
        if el === nothing
            return _rho_from_eta(T, ev, x, m, sigma, epsilon)
        end

        rv = _rho_from_eta(T, ev, x, m, sigma, epsilon)
        rl = _rho_from_eta(T, el, x, m, sigma, epsilon)

        if abs(rl - rv) <= 1e-7*max(rl, rv)
            return rv
        end

        cv = _core(T, rv, x, m, sigma, epsilon, kij)
        cl = _core(T, rl, x, m, sigma, epsilon, kij)
        gv = cv.a + cv.Z - 1.0 - log(cv.Z)
        gl = cl.a + cl.Z - 1.0 - log(cl.Z)
        return gv <= gl ? rv : rl
    end

    eta === nothing && return nothing
    return _rho_from_eta(T, eta, x, m, sigma, epsilon)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, core)
    n = length(x)
    result = zeros(n)

    for k in 1:n
        h = 1e-5 * max(x[k], 0.1)

        function extensive(delta)
            nv = copy(x)
            nv[k] += delta
            nt = sum(nv)
            nt > 0.0 && nv[k] >= 0.0 || return NaN
            xx = nv ./ nt
            return nt * _ares_only(
                T, rho*nt, xx, m, sigma, epsilon, kij
            )
        end

        if x[k] > 2.1h
            deriv = (
                extensive(-2h) -
                8.0*extensive(-h) +
                8.0*extensive(h) -
                extensive(2h)
            ) / (12.0h)
        else
            f0 = extensive(0.0)
            deriv = (
                -25.0*f0 +
                48.0*extensive(h) -
                36.0*extensive(2h) +
                16.0*extensive(3h) -
                3.0*extensive(4h)
            ) / (12.0h)
        end

        result[k] = deriv - log(core.Z)
    end

    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-3, 1e-4*T)

    if T > 2.1h
        return (
            _ares_only(T - 2h, rho, x, m, sigma, epsilon, kij) -
            8.0*_ares_only(T - h, rho, x, m, sigma, epsilon, kij) +
            8.0*_ares_only(T + h, rho, x, m, sigma, epsilon, kij) -
            _ares_only(T + 2h, rho, x, m, sigma, epsilon, kij)
        ) / (12.0h)
    end

    f0 = _ares_only(T, rho, x, m, sigma, epsilon, kij)
    return (
        -25.0*f0 +
        48.0*_ares_only(T + h, rho, x, m, sigma, epsilon, kij) -
        36.0*_ares_only(T + 2h, rho, x, m, sigma, epsilon, kij) +
        16.0*_ares_only(T + 3h, rho, x, m, sigma, epsilon, kij) -
        3.0*_ares_only(T + 4h, rho, x, m, sigma, epsilon, kij)
    ) / (12.0h)
end

function _failed_state(n, reason)
    return (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
        reason=reason
    )
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    xv, mv, sv, ev, K, _ =
        _inputs(x, m, sigma_A, epsilon_K, kij)

    try
        c = _core(T, rho, xv, mv, sv, ev, K)
        P = rho*R*T*c.Z
        ok = isfinite(P) && isfinite(c.Z) && isfinite(c.a)

        return (
            P_Pa=P,
            Z=c.Z,
            Ares_J_mol=R*T*c.a,
            converged=ok,
            packing_fraction=c.eta
        )
    catch err
        if err isa DomainError
            return (
                P_Pa=NaN,
                Z=NaN,
                Ares_J_mol=NaN,
                converged=false,
                packing_fraction=NaN
            )
        end
        rethrow()
    end
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev, K, M = _inputs(
        x, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho = _select_density(T, P, xv, mv, sv, ev, K, ph)
    rho === nothing &&
        return _failed_state(length(xv), "density solve failed")

    try
        c = _core(T, rho, xv, mv, sv, ev, K)
        lp = _lnphi(T, rho, xv, mv, sv, ev, K, c)
        daT = _temperature_derivative(T, rho, xv, mv, sv, ev, K)

        Ares = R*T*c.a
        Hres = R*T*(-T*daT + c.Z - 1.0)
        Sres = -R*(c.a + T*daT)
        mass_density = rho * sum(xv .* M) / 1000.0

        ok = all(isfinite, lp) &&
             isfinite(Ares) &&
             isfinite(Hres) &&
             isfinite(Sres) &&
             isfinite(mass_density) &&
             c.Z > 0.0

        return (
            rho_mol_m3=rho,
            molar_density_mol_m3=rho,
            mass_density_kg_m3=mass_density,
            Z=c.Z,
            Ares_J_mol=Ares,
            Hres_J_mol=Hres,
            Sres_J_mol_K=Sres,
            lnphi=lp,
            phi=exp.(lp),
            converged=ok,
            packing_fraction=c.eta
        )
    catch err
        if err isa DomainError
            return _failed_state(
                length(xv), "state lies outside the EOS domain"
            )
        end
        rethrow()
    end
end

function _phase_at(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing

    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c.Z > 0.0 || return nothing

    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij, c)
    all(isfinite, lp) || return nothing

    return (rho=rho, lnphi=lp)
end

function _bubble_residual(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    ystart
)
    liq = _phase_at(T, P, x, m, sigma, epsilon, kij, "liquid")
    liq === nothing && return nothing

    y = copy(ystart)
    y ./= sum(y)
    converged = false
    vap = nothing

    for _ in 1:60
        vap = _phase_at(T, P, y, m, sigma, epsilon, kij, "vapor")
        vap === nothing && return nothing

        lograw = log.(x) .+ liq.lnphi .- vap.lnphi
        shift = maximum(lograw)
        ynew = exp.(lograw .- shift)
        ynew ./= sum(ynew)

        delta = maximum(abs.(ynew .- y))
        if delta < 2e-10
            y = ynew
            converged = true
            break
        end

        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
    end

    converged || return nothing

    vap = _phase_at(T, P, y, m, sigma, epsilon, kij, "vapor")
    vap === nothing && return nothing
    liq.rho > vap.rho*(1.0 + 1e-5) || return nothing

    lograw = log.(x) .+ liq.lnphi .- vap.lnphi
    shift = maximum(lograw)
    logq = shift + log(sum(exp.(lograw .- shift)))

    return (
        f=logq,
        y=y,
        rhol=liq.rho,
        rhov=vap.rho
    )
end

function _failed_bubble(x, reason)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        reason=reason
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))

    x, mv, sv, ev, K, _ = _inputs(
        x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble-point mole fractions must both be positive"
        ))

    previous = nothing
    bracket = nothing

    for lp in range(log(0.1), log(2.0e9), length=105)
        P = exp(lp)
        r = _bubble_residual(T, P, x, mv, sv, ev, K, x)
        r === nothing && continue

        if abs(r.f) < 1e-9
            return (
                P_Pa=P,
                y_vapor=r.y,
                rho_liquid_mol_m3=r.rhol,
                rho_vapor_mol_m3=r.rhov,
                converged=true
            )
        end

        if previous !== nothing && previous.r.f*r.f < 0.0
            bracket = (previous.P, P, previous.r, r)
            break
        end

        previous = (P=P, r=r)
    end

    bracket === nothing &&
        return _failed_bubble(
            x, "no two-phase bubble-point bracket was found"
        )

    Pl, Ph, rl, rh = bracket
    if abs(rl.f) < abs(rh.f)
        result = rl
        Presult = Pl
    else
        result = rh
        Presult = Ph
    end

    for _ in 1:80
        Pm = sqrt(Pl*Ph)
        yguess = abs(log(Pm/Pl)) < abs(log(Ph/Pm)) ? rl.y : rh.y
        rm = _bubble_residual(T, Pm, x, mv, sv, ev, K, yguess)

        if rm === nothing
            Pm = (Pl + Ph)/2.0
            rm = _bubble_residual(T, Pm, x, mv, sv, ev, K, yguess)
            rm === nothing &&
                return _failed_bubble(
                    x,
                    "bubble-point iteration left the two-phase domain"
                )
        end

        result = rm
        Presult = Pm

        if abs(rm.f) < 2e-9 ||
           abs(Ph - Pl) < 2e-9*max(Pm, 1.0)
            return (
                P_Pa=Pm,
                y_vapor=rm.y,
                rho_liquid_mol_m3=rm.rhol,
                rho_vapor_mol_m3=rm.rhov,
                converged=true
            )
        end

        if rl.f*rm.f <= 0.0
            Ph = Pm
            rh = rm
        else
            Pl = Pm
            rl = rm
        end
    end

    ok = abs(result.f) < 1e-7
    return (
        P_Pa=Presult,
        y_vapor=result.y,
        rho_liquid_mol_m3=result.rhol,
        rho_vapor_mol_m3=result.rhov,
        converged=ok
    )
end

end