module PCSAFTGross

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = 0.7404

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
     0.72409469413165   -0.57554980753450     0.09768831158356
     2.23827918609380    0.69950955214436    -0.25575749816100
    -4.00258494846342    3.89256733895307    -9.15585615297321
   -21.0035768148465   -17.2154716477721     20.6420759743972
    26.8556413626615   192.672264465250     -38.8044300520629
   206.551338406619   -161.826461648252      93.6267740770146
  -355.602356122079   -165.207693455560     -29.6669055851511
]

function _normalized_composition(x, n::Int)
    length(x) == n || throw(ArgumentError("composition length must equal the number of components"))
    xv = Float64.(collect(x))
    all(isfinite, xv) || throw(ArgumentError("composition must contain finite values"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition cannot contain negative values"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx
    return xv
end

function _validate_model(T, x, m, sigma, epsilon, kij; pressure=nothing,
                         molar_mass=nothing, require_binary=false)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    n = length(m)
    (n == 1 || n == 2) || throw(ArgumentError("this implementation supports one or two components"))
    require_binary && n != 2 &&
        throw(ArgumentError("bubble_point requires exactly two components"))
    length(sigma) == n || throw(ArgumentError("sigma_A has an invalid length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has an invalid length"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    xv = _normalized_composition(x, n)

    size(kij) == (n, n) || throw(ArgumentError("kij must be an n-by-n matrix"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in 1:n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            kv[i, j] < 1.0 ||
                throw(ArgumentError("each kij must be less than one"))
        end
    end

    if pressure !== nothing
        isfinite(pressure) && pressure > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end

    mmv = nothing
    if molar_mass !== nothing
        length(molar_mass) == n ||
            throw(ArgumentError("molar_mass_g_mol has an invalid length"))
        mmv = Float64.(collect(molar_mass))
        all(v -> isfinite(v) && v > 0.0, mmv) ||
            throw(ArgumentError("all molar masses must be finite and positive"))
    end

    return xv, mv, sv, ev, mmv, kv
end

function _coefficients(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    @inbounds for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] + q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] + q2 * BCOEF[i, 3]
    end
    return a, b
end

"""
Return the dimensionless residual Helmholtz energy and compressibility
factor for a specified molar density.
"""
function _terms(T, rho_mol, x, m, sigma, epsilon, kij)
    n = length(x)
    rhon = rho_mol * NUMBER_DENSITY_FACTOR
    d = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    moments = zeros(Float64, 4)
    @inbounds for i in 1:n
        xm = x[i] * m[i]
        moments[1] += xm
        moments[2] += xm * d[i]
        moments[3] += xm * d[i]^2
        moments[4] += xm * d[i]^3
    end
    mbar = moments[1]
    c = pi / 6.0
    z0 = c * rhon * moments[1]
    z1 = c * rhon * moments[2]
    z2 = c * rhon * moments[3]
    z3 = c * rhon * moments[4]
    eta = z3

    if eta <= 1.0e-11
        return (ares=0.0, Z=1.0, eta=eta)
    end
    if !(eta < 0.999999)
        return (ares=Inf, Z=Inf, eta=eta)
    end

    om = 1.0 - eta
    gij = Matrix{Float64}(undef, n, n)
    dg = Matrix{Float64}(undef, n, n)
    sigij = Matrix{Float64}(undef, n, n)
    epsij = Matrix{Float64}(undef, n, n)

    @inbounds for i in 1:n, j in 1:n
        dij = d[i] * d[j] / (d[i] + d[j])
        sigij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        gij[i, j] = 1.0 / om +
                    3.0 * dij * z2 / om^2 +
                    2.0 * (dij * z2)^2 / om^3
        dg[i, j] = 1.0 / om^2 +
                   3.0 * dij * z2 * (1.0 + eta) / (eta * om^3) +
                   (dij * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta
    end

    ahs = (3.0 * z1 * z2 / om +
           z2^3 / (eta * om^2) +
           (z2^3 / eta^2 - z0) * log(om)) / z0
    ahc = mbar * ahs
    @inbounds for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    a, b = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    eta_power = 1.0
    @inbounds for q in 0:6
        I1 += a[q + 1] * eta_power
        I2 += b[q + 1] * eta_power
        d_eta_I1 += (q + 1.0) * a[q + 1] * eta_power
        d_eta_I2 += (q + 1.0) * b[q + 1] * eta_power
        eta_power *= eta
    end

    order1 = 0.0
    order2 = 0.0
    @inbounds for i in 1:n, j in 1:n
        w = x[i] * x[j] * m[i] * m[j] * sigij[i, j]^3
        er = epsij[i, j] / T
        order1 += w * er
        order2 += w * er^2
    end

    h1 = (8.0 * eta - 2.0 * eta^2) / om^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (om * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + mbar * h1 + (1.0 - mbar) * h2)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rhon * I1 * order1 -
            pi * rhon * mbar * C1 * I2 * order2
    ares = ahc + adisp

    Zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 * (3.0 - eta) / (z0 * om^3)
    )
    Zhc = Zhs
    @inbounds for i in 1:n
        Zhc += x[i] * (1.0 - m[i]) * eta * dg[i, i] / gij[i, i]
    end

    Zdisp = -2.0 * pi * rhon * d_eta_I1 * order1 -
            pi * rhon * order2 * mbar *
            (C2 * I2 * eta + C1 * d_eta_I2)
    Z = 1.0 + Zhc + Zdisp

    return (ares=ares, Z=Z, eta=eta)
end

function _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    q = _terms(T, rho, x, m, sigma, epsilon, kij)
    P = q.Z * rho * R * T
    return P, q.Z, q.ares, q.eta
end

function _eta_factor(T, x, m, sigma, epsilon)
    s = 0.0
    @inbounds for i in eachindex(x)
        d = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        s += x[i] * m[i] * d^3
    end
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * s
end

function _bisect_density(T, Ptarget, x, m, sigma, epsilon, kij,
                         eta_a, eta_b, factor)
    a = min(eta_a, eta_b)
    b = max(eta_a, eta_b)
    fa = _pressure_core(T, a / factor, x, m, sigma, epsilon, kij)[1] - Ptarget
    fb = _pressure_core(T, b / factor, x, m, sigma, epsilon, kij)[1] - Ptarget
    isfinite(fa) && isfinite(fb) && fa * fb <= 0.0 || return NaN, false

    for _ in 1:100
        mid = 0.5 * (a + b)
        fm = _pressure_core(T, mid / factor, x, m, sigma, epsilon, kij)[1] - Ptarget
        isfinite(fm) || return NaN, false
        if abs(fm) <= max(1.0e-7 * Ptarget, 1.0e-4) ||
           abs(b - a) <= 2.0e-13 * max(mid, 1.0e-8)
            return mid / factor, true
        end
        if fa * fm <= 0.0
            b = mid
            fb = fm
        else
            a = mid
            fa = fm
        end
    end
    rho = 0.5 * (a + b) / factor
    residual = abs(_pressure_core(T, rho, x, m, sigma, epsilon, kij)[1] - Ptarget)
    return rho, residual <= max(1.0e-6 * Ptarget, 1.0e-2)
end

function _density_phase(T, P, x, m, sigma, epsilon, kij, phase::Symbol)
    factor = _eta_factor(T, x, m, sigma, epsilon)
    if phase === :vapor
        eprev = 1.0e-12
        fprev = _pressure_core(T, eprev / factor, x, m, sigma, epsilon, kij)[1] - P
        eta = eprev
        while eta < ETA_MAX
            eta = min(ETA_MAX, eta * 1.16 + 1.0e-12)
            f = _pressure_core(T, eta / factor, x, m, sigma, epsilon, kij)[1] - P
            if isfinite(f) && isfinite(fprev) && f * fprev <= 0.0
                return _bisect_density(T, P, x, m, sigma, epsilon, kij,
                                       eprev, eta, factor)
            end
            eprev = eta
            fprev = f
        end
    elseif phase === :liquid
        eprev = ETA_MAX
        fprev = _pressure_core(T, eprev / factor, x, m, sigma, epsilon, kij)[1] - P
        eta = eprev - 0.00125
        while eta >= 1.0e-10
            f = _pressure_core(T, eta / factor, x, m, sigma, epsilon, kij)[1] - P
            if isfinite(f) && isfinite(fprev) && f * fprev <= 0.0
                return _bisect_density(T, P, x, m, sigma, epsilon, kij,
                                       eta, eprev, factor)
            end
            eprev = eta
            fprev = f
            eta -= 0.00125
        end
    else
        throw(ArgumentError("unknown density phase selector"))
    end
    return NaN, false
end

function _stable_density(T, P, x, m, sigma, epsilon, kij)
    rv, okv = _density_phase(T, P, x, m, sigma, epsilon, kij, :vapor)
    rl, okl = _density_phase(T, P, x, m, sigma, epsilon, kij, :liquid)
    if okv && okl
        if abs(rl - rv) <= 1.0e-7 * max(rl, rv)
            return rv, true
        end
        qv = _terms(T, rv, x, m, sigma, epsilon, kij)
        ql = _terms(T, rl, x, m, sigma, epsilon, kij)
        gv = qv.ares + qv.Z - 1.0 - log(qv.Z)
        gl = ql.ares + ql.Z - 1.0 - log(ql.Z)
        return gl < gv ? (rl, true) : (rv, true)
    elseif okv
        return rv, true
    elseif okl
        return rl, true
    end
    return NaN, false
end

function _extensive_ares(delta, k, T, rho, x, m, sigma, epsilon, kij)
    nt = 1.0 + delta
    xp = copy(x)
    xp[k] += delta
    xp ./= nt
    return nt * _terms(T, rho * nt, xp, m, sigma, epsilon, kij).ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    q = _terms(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    result = Vector{Float64}(undef, n)
    h = 1.0e-5

    @inbounds for k in 1:n
        mu = if x[k] > 2.1h
            (_extensive_ares(-2h, k, T, rho, x, m, sigma, epsilon, kij) -
             8.0 * _extensive_ares(-h, k, T, rho, x, m, sigma, epsilon, kij) +
             8.0 * _extensive_ares(h, k, T, rho, x, m, sigma, epsilon, kij) -
             _extensive_ares(2h, k, T, rho, x, m, sigma, epsilon, kij)) / (12.0h)
        else
            f0 = q.ares
            f1 = _extensive_ares(h, k, T, rho, x, m, sigma, epsilon, kij)
            f2 = _extensive_ares(2h, k, T, rho, x, m, sigma, epsilon, kij)
            f3 = _extensive_ares(3h, k, T, rho, x, m, sigma, epsilon, kij)
            f4 = _extensive_ares(4h, k, T, rho, x, m, sigma, epsilon, kij)
            (-25.0f0 + 48.0f1 - 36.0f2 + 16.0f3 - 3.0f4) / (12.0h)
        end
        result[k] = mu - log(q.Z)
    end
    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4 * T, 1.0e-4)
    fmm = _terms(T - 2h, rho, x, m, sigma, epsilon, kij).ares
    fm = _terms(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp = _terms(T + h, rho, x, m, sigma, epsilon, kij).ares
    fpp = _terms(T + 2h, rho, x, m, sigma, epsilon, kij).ares
    return (fmm - 8.0fm + 8.0fp - fpp) / (12.0h)
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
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

Evaluate non-associating PC-SAFT at fixed molar density. External units are
K, mol/m³, Pa, and J/mol; segment diameters are supplied in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))
    xv, mv, sv, ev, _, kv =
        _validate_model(T_K, x, m, sigma_A, epsilon_K, kij)
    P, Z, ar, eta = _pressure_core(Float64(T_K), Float64(rho_mol_m3),
                                   xv, mv, sv, ev, kv)
    ok = isfinite(P) && isfinite(Z) && isfinite(ar) &&
         P > 0.0 && Z > 0.0 && eta < ETA_MAX
    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=ar * R * Float64(T_K),
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous state. `phase` is `"stable"`, `"vapor"`, or
`"liquid"`. Residual properties use the Gross-Sadowski pressure-based
entropy convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xv, mv, sv, ev, _, kv =
        _validate_model(T_K, x, m, sigma_A, epsilon_K, kij;
                        pressure=P_Pa, molar_mass=molar_mass_g_mol)
    selector = lowercase(String(phase))
    rho, ok = if selector == "stable"
        _stable_density(T_K, P_Pa, xv, mv, sv, ev, kv)
    elseif selector == "vapor"
        _density_phase(T_K, P_Pa, xv, mv, sv, ev, kv, :vapor)
    elseif selector == "liquid"
        _density_phase(T_K, P_Pa, xv, mv, sv, ev, kv, :liquid)
    else
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end
    ok || return _failed_state(length(xv))

    q = _terms(T_K, rho, xv, mv, sv, ev, kv)
    if !(isfinite(q.Z) && q.Z > 0.0 && q.eta < ETA_MAX)
        return _failed_state(length(xv))
    end
    dadt = _temperature_derivative(T_K, rho, xv, mv, sv, ev, kv)
    lnphi = _lnphi(T_K, rho, xv, mv, sv, ev, kv)
    phi = exp.(lnphi)
    hres = R * T_K * (-T_K * dadt + q.Z - 1.0)
    sres = R * (-T_K * dadt - q.ares + log(q.Z))
    pcheck = q.Z * rho * R * T_K
    converged = all(isfinite, lnphi) &&
                abs(pcheck - P_Pa) <= max(2.0e-6 * P_Pa, 0.1)

    return (
        rho_mol_m3=rho,
        Z=q.Z,
        Ares_J_mol=q.ares * R * T_K,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=phi,
        converged=converged
    )
end

function _phase_fugacity(T, P, x, m, sigma, epsilon, kij, phase::Symbol)
    rho, ok = _density_phase(T, P, x, m, sigma, epsilon, kij, phase)
    if !ok
        return (rho=NaN, lnphi=fill(NaN, length(x)), ok=false)
    end
    q = _terms(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(q.Z) && q.Z > 0.0)
        return (rho=NaN, lnphi=fill(NaN, length(x)), ok=false)
    end
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    return (rho=rho, lnphi=lp, ok=all(isfinite, lp))
end

function _bubble_residual(T, P, x, y0, m, sigma, epsilon, kij)
    liquid = _phase_fugacity(T, P, x, m, sigma, epsilon, kij, :liquid)
    liquid.ok ||
        return (residual=NaN, y=copy(y0), rhoL=NaN, rhoV=NaN,
                lnphiL=liquid.lnphi, lnphiV=fill(NaN, 2), ok=false)

    y = copy(y0)
    sy = sum(y)
    sy > 0.0 || (y .= 0.5)
    y ./= sum(y)
    vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, :vapor)

    for _ in 1:60
        vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, :vapor)
        vapor.ok ||
            return (residual=NaN, y=y, rhoL=liquid.rho, rhoV=NaN,
                    lnphiL=liquid.lnphi, lnphiV=vapor.lnphi, ok=false)
        lnK = liquid.lnphi .- vapor.lnphi
        shift = maximum(lnK)
        scaled = x .* exp.(lnK .- shift)
        ss = sum(scaled)
        ss > 0.0 && isfinite(ss) ||
            return (residual=NaN, y=y, rhoL=liquid.rho, rhoV=vapor.rho,
                    lnphiL=liquid.lnphi, lnphiV=vapor.lnphi, ok=false)
        logS = shift + log(ss)
        target = scaled ./ ss
        err = maximum(abs.(target .- y))
        y .= 0.35 .* y .+ 0.65 .* target
        y ./= sum(y)
        err < 2.0e-10 && break
    end

    vapor = _phase_fugacity(T, P, y, m, sigma, epsilon, kij, :vapor)
    vapor.ok ||
        return (residual=NaN, y=y, rhoL=liquid.rho, rhoV=NaN,
                lnphiL=liquid.lnphi, lnphiV=vapor.lnphi, ok=false)
    lnK = liquid.lnphi .- vapor.lnphi
    shift = maximum(lnK)
    logS = shift + log(sum(x .* exp.(lnK .- shift)))
    distinct = liquid.rho > 1.02 * vapor.rho
    return (
        residual=logS,
        y=y,
        rhoL=liquid.rho,
        rhoV=vapor.rho,
        lnphiL=liquid.lnphi,
        lnphiV=vapor.lnphi,
        ok=distinct && isfinite(logS)
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities in distinct liquid and vapor roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mv, sv, ev, _, kv =
        _validate_model(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                        molar_mass=molar_mass_g_mol, require_binary=true)

    yguess = copy(x)
    previous = nothing
    bracket = nothing

    for logP in range(log(10.0), log(1.0e9), length=82)
        P = exp(logP)
        result = _bubble_residual(T_K, P, x, yguess, mv, sv, ev, kv)
        if result.ok
            yguess = result.y
            if previous !== nothing && previous.result.residual * result.residual <= 0.0
                bracket = (previous.P, P, previous.result, result)
                break
            end
            previous = (P=P, result=result)
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    Pa, Pb, ra, rb = bracket
    best = abs(ra.residual) < abs(rb.residual) ? ra : rb
    Pbest = abs(ra.residual) < abs(rb.residual) ? Pa : Pb

    for _ in 1:70
        Pm = sqrt(Pa * Pb)
        ystart = 0.5 .* (ra.y .+ rb.y)
        rm = _bubble_residual(T_K, Pm, x, ystart, mv, sv, ev, kv)
        rm.ok || break
        if abs(rm.residual) < abs(best.residual)
            best = rm
            Pbest = Pm
        end
        if abs(rm.residual) < 2.0e-9 ||
           abs(log(Pb / Pa)) < 2.0e-10
            best = rm
            Pbest = Pm
            break
        end
        if ra.residual * rm.residual <= 0.0
            Pb = Pm
            rb = rm
        else
            Pa = Pm
            ra = rm
        end
    end

    final = _bubble_residual(T_K, Pbest, x, best.y, mv, sv, ev, kv)
    if final.ok
        best = final
    end

    fugerr = 0.0
    @inbounds for i in 1:2
        if x[i] > 0.0 && best.y[i] > 0.0
            r = log(x[i]) + best.lnphiL[i] -
                log(best.y[i]) - best.lnphiV[i]
            fugerr = max(fugerr, abs(r))
        end
    end
    converged = best.ok && abs(best.residual) < 2.0e-6 &&
                fugerr < 2.0e-5 &&
                isfinite(Pbest) && Pbest > 0.0 &&
                best.rhoL > best.rhoV > 0.0

    return (
        P_Pa=Pbest,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.rhoL,
        rho_vapor_mol_m3=best.rhoV,
        converged=converged
    )
end

end