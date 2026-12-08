module ModernPCSAFT

using LinearAlgebra: dot, diag

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const ACOEF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491   97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629  -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131  -4.1302112531   13.776631870   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447  -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077   -29.666905585
]

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n ||
        throw(DimensionMismatch("m and x must have equal lengths"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal lengths"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mv) || throw(ArgumentError("m must be finite"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K must be finite"))
    all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    all(z -> z > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z > 0.0, ev) ||
        throw(ArgumentError("epsilon/k values must be positive"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    return xv, mv, sv, ev
end

function _matrix(kij, n)
    kv = Matrix{Float64}(kij)
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(diag(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    return kv
end

function _validate_molar_mass(molar_mass_g_mol, n)
    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == n ||
        throw(DimensionMismatch(
            "molar_mass_g_mol and x must have equal lengths"
        ))
    all(z -> isfinite(z) && z > 0.0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mw
end

# Dimensionless residual molar Helmholtz energy Ares/(R*T).
# rho is molar density in mol/m^3 and sigma is in angstrom.
function _ares(T, rho, x, m, sigma, epsilon, kij)
    T > 0.0 || return NaN
    rho > 0.0 || return NaN

    n = length(x)
    d = similar(sigma)
    @inbounds for i in 1:n
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = dot(x, m)
    s0 = mbar
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0

    @inbounds for i in 1:n
        xm = x[i] * m[i]
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    rhon = rho * N_A * 1.0e-30
    c = pi * rhon / 6.0
    z0 = c * s0
    z1 = c * s1
    z2 = c * s2
    z3 = c * s3

    if !(0.0 < z3 < 1.0) || z0 <= 0.0
        return NaN
    end

    om = 1.0 - z3
    ahs = (
        3.0*z1*z2/om +
        z2^3/(z3*om^2) +
        (z2^3/z3^2 - z0)*log(om)
    ) / z0

    chain_sum = 0.0
    @inbounds for i in 1:n
        q = 0.5*d[i]
        gii = 1.0/om +
              3.0*q*z2/om^2 +
              2.0*q^2*z2^2/om^3
        gii > 0.0 || return NaN
        chain_sum += x[i] * (m[i] - 1.0) * log(gii)
    end
    ahc = mbar * ahs - chain_sum

    u = (mbar - 1.0) / mbar
    v = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    I1 = 0.0
    I2 = 0.0
    epow = 1.0

    @inbounds for j in 1:7
        ai = ACOEF[1,j] + u*ACOEF[2,j] + v*ACOEF[3,j]
        bi = BCOEF[1,j] + u*BCOEF[2,j] + v*BCOEF[3,j]
        I1 += ai * epow
        I2 += bi * epow
        epow *= z3
    end

    c1den = 1.0 +
        mbar*(8.0*z3 - 2.0*z3^2)/om^4 +
        (1.0-mbar) *
        (20.0*z3 - 27.0*z3^2 + 12.0*z3^3 - 2.0*z3^4) /
        (om^2*(2.0-z3)^2)
    C1 = 1.0 / c1den

    M1 = 0.0
    M2 = 0.0
    @inbounds for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i,j])
        weight = x[i]*x[j]*m[i]*m[j]*sij^3
        et = eij / T
        M1 += weight * et
        M2 += weight * et^2
    end

    adisp = -2.0*pi*rhon*I1*M1 -
            pi*rhon*mbar*C1*I2*M2
    return ahc + adisp
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    a = _ares(T, rho, x, m, sigma, epsilon, kij)
    if !isfinite(a)
        return (P=NaN, Z=NaN, a=NaN, eta=NaN)
    end

    d = sigma .* (
        1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T)
    )
    eta = (pi/6.0) * rho * N_A * 1.0e-30 *
          dot(x, m .* d.^3)

    if !(0.0 < eta < ETA_MAX)
        return (P=NaN, Z=NaN, a=a, eta=eta)
    end

    # Five-point logarithmic-density derivative:
    # Z = 1 + d(ares/RT)/d(ln rho).
    h = 2.0e-5
    am2 = _ares(T, rho*exp(-2h), x, m, sigma, epsilon, kij)
    am1 = _ares(T, rho*exp(-h), x, m, sigma, epsilon, kij)
    ap1 = _ares(T, rho*exp(h), x, m, sigma, epsilon, kij)
    ap2 = _ares(T, rho*exp(2h), x, m, sigma, epsilon, kij)

    if !all(isfinite, (am2, am1, ap1, ap2))
        return (P=NaN, Z=NaN, a=a, eta=eta)
    end

    daldnrho = (
        am2 - 8.0*am1 + 8.0*ap1 - ap2
    ) / (12.0*h)
    Z = 1.0 + daldnrho
    P = rho * R * T * Z
    return (P=P, Z=Z, a=a, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (
        1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T)
    )
    denom = dot(x, m .* d.^3)
    return (6.0*eta/(pi*denom)) * 1.0e30 / N_A
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    etas = vcat(
        10.0 .^ range(-12.0, -2.0, length=75),
        collect(range(0.0101, ETA_MAX, length=360))
    )
    roots = Float64[]

    last_eta = etas[1]
    last_rho = _rho_from_eta(
        T, last_eta, x, m, sigma, epsilon
    )
    last_f = _core(
        T, last_rho, x, m, sigma, epsilon, kij
    ).P - Ptarget

    for q in 2:length(etas)
        eta = etas[q]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        f = _core(T, rho, x, m, sigma, epsilon, kij).P -
            Ptarget

        if isfinite(last_f) && isfinite(f) &&
           (
               last_f == 0.0 ||
               f == 0.0 ||
               signbit(last_f) != signbit(f)
           )
            lo = last_eta
            hi = eta
            flo = last_f

            for iteration in 1:90
                mid = 0.5*(lo + hi)
                rmid = _rho_from_eta(
                    T, mid, x, m, sigma, epsilon
                )
                fm = _core(
                    T, rmid, x, m, sigma, epsilon, kij
                ).P - Ptarget

                if !isfinite(fm)
                    hi = mid
                    continue
                end

                if abs(fm) <= max(1.0e-8*Ptarget, 1.0e-5)
                    lo = mid
                    hi = mid
                    break
                elseif signbit(flo) != signbit(fm)
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end

            eroot = 0.5*(lo + hi)
            rroot = _rho_from_eta(
                T, eroot, x, m, sigma, epsilon
            )

            if isfinite(rroot) && rroot > 0.0 &&
               (
                   isempty(roots) ||
                   abs(rroot-roots[end]) >
                   1.0e-6*max(rroot, roots[end])
               )
                push!(roots, rroot)
            end
        end

        last_eta = eta
        last_f = f
    end

    sort!(roots)
    return roots
end

function _choose_root(
    T, roots, x, m, sigma, epsilon, kij, phase
)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = roots[1]
        cb = _core(T, best, x, m, sigma, epsilon, kij)
        gb = cb.a + cb.Z - 1.0 - log(cb.Z)

        for rho in roots[2:end]
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            if c.Z > 0.0
                g = c.a + c.Z - 1.0 - log(c.Z)
                if g < gb
                    best = rho
                    gb = g
                end
            end
        end
        return best
    else
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    end
end

# Residual chemical potentials obtained from d(n*ares)/dn_i
# at constant temperature and volume.
function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    mu = zeros(ncomp)
    V = 1.0/rho
    base = _ares(T, rho, x, m, sigma, epsilon, kij)

    @inbounds for k in 1:ncomp
        nk = x[k]
        if nk > 3.0e-6
            h = 1.0e-6
            np = copy(x)
            nm = copy(x)
            np[k] += h
            nm[k] -= h
            ntp = sum(np)
            ntm = sum(nm)
            xp = np ./ ntp
            xm = nm ./ ntm
            ap = _ares(
                T, ntp/V, xp, m, sigma, epsilon, kij
            )
            am = _ares(
                T, ntm/V, xm, m, sigma, epsilon, kij
            )
            mu[k] = (ntp*ap - ntm*am)/(2.0*h)
        else
            h = 2.0e-7
            np = copy(x)
            np[k] += h
            ntp = sum(np)
            xp = np ./ ntp
            ap = _ares(
                T, ntp/V, xp, m, sigma, epsilon, kij
            )
            mu[k] = (ntp*ap - base)/h
        end
    end

    return mu .- log(Z)
end

function _phase_data(
    T, P, x, m, sigma, epsilon, kij, phase
)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    rho = _choose_root(
        T, roots, x, m, sigma, epsilon, kij, phase
    )
    rho === nothing && return nothing

    c = _core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(c.P) && isfinite(c.Z) && c.Z > 0.0)
        return nothing
    end

    lp = _lnphi(
        T, rho, x, m, sigma, epsilon, kij, c.Z
    )
    all(isfinite, lp) || return nothing

    return (
        rho=rho,
        Z=c.Z,
        a=c.a,
        lnphi=lp,
        pressure_residual=(c.P-P)/P,
        roots=roots
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                      epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    xv, mv, sv, ev = _vectors(
        x, m, sigma_A, epsilon_K
    )
    kv = _matrix(kij, length(xv))
    c = _core(T, rho, xv, mv, sv, ev, kv)

    ok = isfinite(c.P) &&
         isfinite(c.Z) &&
         c.P > 0.0 &&
         c.Z > 0.0

    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R*T*c.a,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state.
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
    phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev = _vectors(
        x, m, sigma_A, epsilon_K
    )
    kv = _matrix(kij, length(xv))
    mw = _validate_molar_mass(
        molar_mass_g_mol, length(xv)
    )

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    data = _phase_data(
        T, P, xv, mv, sv, ev, kv, ph
    )

    if data === nothing
        nanv = fill(NaN, length(xv))
        return (
            rho_mol_m3=NaN,
            rho_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanv,
            phi=nanv,
            converged=false
        )
    end

    rho = data.rho
    a = data.a
    ht = 1.0e-4
    am2 = _ares(
        T*(1.0-2.0*ht), rho, xv, mv, sv, ev, kv
    )
    am1 = _ares(
        T*(1.0-ht), rho, xv, mv, sv, ev, kv
    )
    ap1 = _ares(
        T*(1.0+ht), rho, xv, mv, sv, ev, kv
    )
    ap2 = _ares(
        T*(1.0+2.0*ht), rho, xv, mv, sv, ev, kv
    )
    da_dT = (
        am2 - 8.0*am1 + 8.0*ap1 - ap2
    ) / (12.0*ht*T)

    Ares = R*T*a
    Sres = -R*(a + T*da_dT)
    Hres = R*T*(-T*da_dT + data.Z - 1.0)
    rho_mass = rho * dot(xv, mw) / 1000.0

    ok = all(isfinite, (
        rho, data.Z, Ares, Hres, Sres
    )) && abs(data.pressure_residual) < 2.0e-7

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho_mass,
        Z=data.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=data.lnphi,
        phi=exp.(data.lnphi),
        converged=ok
    )
end

function _initial_vapor(x, m, epsilon)
    volatility = 1.0 ./ (m .* epsilon)
    y = x .* volatility
    y ./= sum(y)
    return y
end

function _invalid_bubble(y; rhoL=NaN, rhoV=NaN)
    return (
        valid=false,
        f=NaN,
        y=copy(y),
        rhoL=rhoL,
        rhoV=rhoV
    )
end

function _bubble_residual(
    T, P, x, m, sigma, epsilon, kij, yseed
)
    liquid = _phase_data(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )
    liquid === nothing && return _invalid_bubble(yseed)

    y = max.(copy(yseed), 1.0e-14)
    y ./= sum(y)
    vapor = nothing
    converged_y = false

    # Successive substitution can slow near a mixture critical
    # region. More iterations and moderate damping preserve the
    # same fugacity equations while allowing that continuation.
    for iteration in 1:180
        vapor = _phase_data(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )
        vapor === nothing &&
            return _invalid_bubble(y; rhoL=liquid.rho)

        logK = clamp.(
            liquid.lnphi .- vapor.lnphi, -80.0, 80.0
        )
        yn = x .* exp.(logK)
        sy = sum(yn)

        isfinite(sy) && sy > 0.0 ||
            return _invalid_bubble(
                y; rhoL=liquid.rho, rhoV=vapor.rho
            )

        yn ./= sy
        err = maximum(abs.(yn .- y))

        # Stronger damping is used automatically if the fixed-point
        # update is large.
        weight = err > 0.05 ? 0.35 : 0.55
        y .= (1.0-weight) .* y .+ weight .* yn
        y ./= sum(y)

        if err < 5.0e-10
            converged_y = true
            break
        end
    end

    vapor = _phase_data(
        T, P, y, m, sigma, epsilon, kij, "vapor"
    )
    vapor === nothing &&
        return _invalid_bubble(y; rhoL=liquid.rho)

    logK = clamp.(
        liquid.lnphi .- vapor.lnphi, -80.0, 80.0
    )
    sumK = sum(x .* exp.(logK))
    f = log(sumK)

    distinct = liquid.rho > 1.05*vapor.rho &&
               maximum(abs.(y .- x)) > 1.0e-5
    valid = converged_y && distinct && isfinite(f)

    return (
        valid=valid,
        f=f,
        y=copy(y),
        rhoL=liquid.rho,
        rhoV=vapor.rho
    )
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _set_bracket(
    P1, f1, y1, P2, f2, y2
)
    if P1 <= P2
        return (
            plo=P1,
            flo=f1,
            ylo=copy(y1),
            phi=P2,
            fhi=f2,
            yhi=copy(y2)
        )
    else
        return (
            plo=P2,
            flo=f2,
            ylo=copy(y2),
            phi=P1,
            fhi=f1,
            yhi=copy(y1)
        )
    end
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing
equality of component fugacities.
"""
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

    x, mv, sv, ev = _vectors(
        x_liquid, m, sigma_A, epsilon_K
    )
    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    kv = _matrix(kij, 2)
    _validate_molar_mass(molar_mass_g_mol, 2)

    yseed = _initial_vapor(x, mv, ev)
    pressures = 10.0 .^ range(2.5, 8.25, length=64)

    have_previous = false
    previous = nothing
    best = nothing
    bracket = nothing

    for P in pressures
        r = _bubble_residual(
            T, P, x, mv, sv, ev, kv, yseed
        )

        if r.valid
            yseed = r.y
            current = (
                P=P,
                f=r.f,
                y=copy(r.y),
                rhoL=r.rhoL,
                rhoV=r.rhoV
            )

            if best === nothing ||
               abs(current.f) < abs(best.f)
                best = current
            end

            if have_previous &&
               (
                   current.f == 0.0 ||
                   signbit(previous.f) != signbit(current.f)
               )
                bracket = _set_bracket(
                    previous.P,
                    previous.f,
                    previous.y,
                    current.P,
                    current.f,
                    current.y
                )
                break
            end

            previous = current
            have_previous = true
        else
            yseed = _initial_vapor(x, mv, ev)
        end
    end

    # A coarse logarithmic scan can step over the narrow
    # metastable-vapor interval near a critical endpoint. Continue
    # locally from the best valid state in the thermodynamically
    # indicated pressure direction and reduce the step whenever a
    # phase root is temporarily unavailable.
    if bracket === nothing && best !== nothing
        current = best
        direction = current.f > 0.0 ? 1.0 : -1.0
        logstep = 0.025
        attempts = 0

        while attempts < 140 && logstep >= 2.5e-7
            attempts += 1
            Pnext = current.P * exp(direction*logstep)

            if !(isfinite(Pnext) && 1.0e2 < Pnext < 3.0e8)
                break
            end

            r = _bubble_residual(
                T,
                Pnext,
                x,
                mv,
                sv,
                ev,
                kv,
                current.y
            )

            if !r.valid
                logstep *= 0.5
                continue
            end

            candidate = (
                P=Pnext,
                f=r.f,
                y=copy(r.y),
                rhoL=r.rhoL,
                rhoV=r.rhoV
            )

            if abs(candidate.f) < abs(best.f)
                best = candidate
            end

            if candidate.f == 0.0 ||
               signbit(current.f) != signbit(candidate.f)
                bracket = _set_bracket(
                    current.P,
                    current.f,
                    current.y,
                    candidate.P,
                    candidate.f,
                    candidate.y
                )
                break
            end

            if abs(candidate.f) <= abs(current.f) ||
               sign(candidate.f) == sign(current.f)
                current = candidate
            else
                logstep *= 0.5
            end
        end
    end

    if bracket === nothing
        if best !== nothing && abs(best.f) < 2.0e-5
            y = max.(copy(best.y), 0.0)
            y ./= sum(y)
            return (
                P_Pa=best.P,
                y_vapor=y,
                rho_liquid_mol_m3=best.rhoL,
                rho_vapor_mol_m3=best.rhoV,
                converged=true
            )
        end
        return _bubble_failure()
    end

    plo = bracket.plo
    phi = bracket.phi
    flo = bracket.flo
    fhi = bracket.fhi
    ylo = bracket.ylo
    yhi = bracket.yhi
    result = nothing

    for iteration in 1:75
        pmid = sqrt(plo*phi)
        ymid = 0.5 .* (ylo .+ yhi)
        ymid ./= sum(ymid)

        r = _bubble_residual(
            T, pmid, x, mv, sv, ev, kv, ymid
        )

        if !r.valid
            # Bias slightly toward each established valid endpoint
            # before giving up on a near-spinodal midpoint.
            pmid = exp(
                0.55*log(plo) + 0.45*log(phi)
            )
            r = _bubble_residual(
                T, pmid, x, mv, sv, ev, kv, ylo
            )

            if !r.valid
                pmid = exp(
                    0.45*log(plo) + 0.55*log(phi)
                )
                r = _bubble_residual(
                    T, pmid, x, mv, sv, ev, kv, yhi
                )
            end
        end

        if !r.valid
            break
        end

        result = (
            P=pmid,
            f=r.f,
            y=copy(r.y),
            rhoL=r.rhoL,
            rhoV=r.rhoV
        )

        if abs(r.f) < 2.0e-9 ||
           abs(log(phi/plo)) < 2.0e-9
            break
        elseif signbit(flo) != signbit(r.f)
            phi = pmid
            fhi = r.f
            yhi = r.y
        else
            plo = pmid
            flo = r.f
            ylo = r.y
        end
    end

    result === nothing && return _bubble_failure()

    y = max.(copy(result.y), 0.0)
    y ./= sum(y)

    ok = isfinite(result.P) &&
         result.P > 0.0 &&
         all(isfinite, y) &&
         result.rhoL > result.rhoV &&
         result.rhoV > 0.0 &&
         abs(result.f) < 1.0e-6

    return (
        P_Pa=result.P,
        y_vapor=y,
        rho_liquid_mol_m3=result.rhoL,
        rho_vapor_mol_m3=result.rhoV,
        converged=ok
    )
end

end