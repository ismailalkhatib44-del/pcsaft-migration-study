module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7404

# Rows are polynomial powers 0:6. Columns are the a0i/a1i/a2i
# and b0i/b1i/b2i constants of Gross and Sadowski (2001).
const ACOEFF = [
      0.9105631445   -0.3084016918   -0.0906148351;
      0.6361281449    0.1860531159    0.4527842806;
      2.6861347891   -2.5030047259    0.5962700728;
    -26.547362491    21.419793629    -1.7241829131;
     97.759208784   -65.255885330    -4.1302112531;
   -159.59154087     83.318680481    13.776631870;
     91.297774084   -33.746922930    -8.6728470368
]

const BCOEFF = [
      0.7240946941   -0.5755498075    0.0976883116;
      2.2382791861    0.6995095521   -0.2557574982;
     -4.0025849485    3.8925673390   -9.1558561530;
    -21.003576815   -17.215471648    20.642075974;
     26.855641363   192.67226447    -38.804430052;
    206.55133841   -161.82646165     93.626774077;
   -355.60235612   -165.20769346    -29.666905585
]

const ETA_GRID = let values = Float64[]
    append!(values, exp.(range(log(1.0e-12), log(0.05), length=112)))
    append!(values, range(0.05, ETA_LIMIT, length=240))
    sort!(unique(values))
end

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    isfinite(T_K) && T_K > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m and x have different lengths"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x have different lengths"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x have different lengths"))

    all(isfinite, xv) || throw(ArgumentError("composition contains a nonfinite value"))
    all(isfinite, mv) || throw(ArgumentError("m contains a nonfinite value"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A contains a nonfinite value"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K contains a nonfinite value"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("segment energies must be positive"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij contains a nonfinite value"))

    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs(K[i, i]) for i in 1:n) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return xv, mv, sv, ev, K
end

function _validate_molar_mass(molar_mass_g_mol, n)
    mm = Float64.(collect(molar_mass_g_mol))
    length(mm) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x have different lengths"))
    all(isfinite, mm) ||
        throw(ArgumentError("molar masses contain a nonfinite value"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

function _diameters(T, sigma, epsilon)
    d = similar(sigma)
    @inbounds for i in eachindex(sigma)
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end
    return d
end

# Returns dimensionless residual Helmholtz energy a = Ares/(nRT),
# pressure, compressibility factor, and packing fraction.
function _kernel(T, rho_mol, x, m, sigma, epsilon, kij)
    if !(isfinite(T) && T > 0.0 &&
         isfinite(rho_mol) && rho_mol > 0.0)
        return nothing
    end

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol * AVOGADRO / ANGSTROM3_PER_M3

    moments = zeros(Float64, 4)
    @inbounds for p in 0:3
        total = 0.0
        for i in 1:n
            total += x[i] * m[i] * d[i]^p
        end
        moments[p + 1] = total
    end

    zeta = (pi / 6.0) .* rho_number .* moments
    z0, z1, z2, eta = zeta

    if !(isfinite(eta) && eta > 0.0 && eta < 0.999)
        return nothing
    end

    om = 1.0 - eta
    mbar = sum(x .* m)

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    gii = similar(x)
    rho_dgii = similar(x)

    @inbounds for i in 1:n
        halfd = 0.5 * d[i]
        gii[i] = 1.0 / om +
                 halfd * 3.0 * z2 / om^2 +
                 halfd^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] =
            eta / om^2 +
            halfd * (
                3.0 * z2 / om^2 +
                6.0 * z2 * eta / om^3
            ) +
            halfd^2 * (
                4.0 * z2^2 / om^3 +
                6.0 * z2^2 * eta / om^4
            )
    end

    Zhc = mbar * Zhs
    @inbounds for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)

    @inbounds for q in 1:7
        ai[q] = ACOEFF[q, 1] +
                chain1 * ACOEFF[q, 2] +
                chain2 * ACOEFF[q, 3]
        bi[q] = BCOEFF[q, 1] +
                chain1 * BCOEFF[q, 2] +
                chain2 * BCOEFF[q, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    @inbounds for j in 0:6
        etaj = eta^j
        I1 += ai[j + 1] * etaj
        I2 += bi[j + 1] * etaj
        d_eta_I1 += ai[j + 1] * (j + 1.0) * etaj
        d_eta_I2 += bi[j + 1] * (j + 1.0) * etaj
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) /
           (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 -
         48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0

    @inbounds for i in 1:n
        for j in 1:n
            sigmaij = 0.5 * (sigma[i] + sigma[j])
            epsilonij =
                sqrt(epsilon[i] * epsilon[j]) *
                (1.0 - kij[i, j])
            weight =
                x[i] * x[j] * m[i] * m[j] * sigmaij^3
            eT = epsilonij / T
            mix1 += weight * eT
            mix2 += weight * eT^2
        end
    end

    Zdisp =
        -2.0 * pi * rho_number * d_eta_I1 * mix1 -
        pi * rho_number * mbar *
        (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp
    P = Z * rho_mol * R_GAS * T

    # Rearranged form of equation A.6, avoiding cancellation among
    # powers of zeta at low density.
    q0 = z0 / eta
    q1 = z1 / eta
    q2 = z2 / eta

    ahs = (
        3.0 * eta * q1 * q2 / om +
        eta * q2^3 / om^2 +
        (q2^3 - q0) * log1p(-eta)
    ) / q0

    ahc = mbar * ahs
    @inbounds for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp =
        -2.0 * pi * rho_number * I1 * mix1 -
        pi * rho_number * mbar * C1 * I2 * mix2

    ares = ahc + adisp

    if !(isfinite(P) && isfinite(Z) && isfinite(ares))
        return nothing
    end

    return (P=P, Z=Z, a=ares, eta=eta)
end

function _rho_for_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = 0.0
    @inbounds for i in eachindex(x)
        denom += x[i] * m[i] * d[i]^3
    end

    return eta /
           ((pi / 6.0) * AVOGADRO * 1.0e-30 * denom)
end

function _bisect_eta(residual, eta_lo, eta_hi, Ptarget)
    lo = eta_lo
    hi = eta_hi
    flo = residual(lo)
    fhi = residual(hi)

    if !(isfinite(flo) && isfinite(fhi))
        return NaN
    end

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = residual(mid)

        isfinite(fm) || return NaN

        if abs(fm) <= max(1.0e-6, 1.0e-12 * Ptarget) ||
           abs(hi - lo) <=
           2.0e-14 * max(mid, 1.0e-12)
            return mid
        elseif signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    return 0.5 * (lo + hi)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    roots = Float64[]

    function residual(eta)
        rho = _rho_for_eta(T, eta, x, m, sigma, epsilon)
        value = _kernel(T, rho, x, m, sigma, epsilon, kij)
        value === nothing && return NaN
        return value.P - Ptarget
    end

    eta1 = ETA_GRID[1]
    f1 = residual(eta1)

    for index in 2:length(ETA_GRID)
        eta2 = ETA_GRID[index]
        f2 = residual(eta2)

        if isfinite(f1) &&
           abs(f1) <= max(1.0e-6, 1.0e-12 * Ptarget)
            push!(
                roots,
                _rho_for_eta(T, eta1, x, m, sigma, epsilon)
            )
        end

        if isfinite(f1) && isfinite(f2) &&
           signbit(f1) != signbit(f2)
            eta_root = _bisect_eta(
                residual, eta1, eta2, Ptarget
            )
            if isfinite(eta_root)
                push!(
                    roots,
                    _rho_for_eta(
                        T, eta_root, x, m, sigma, epsilon
                    )
                )
            end
        end

        eta1 = eta2
        f1 = f2
    end

    if isfinite(f1) &&
       abs(f1) <= max(1.0e-6, 1.0e-12 * Ptarget)
        push!(
            roots,
            _rho_for_eta(
                T, ETA_GRID[end], x, m, sigma, epsilon
            )
        )
    end

    sort!(roots)
    distinct = Float64[]

    for rho in roots
        if isempty(distinct) ||
           abs(rho - distinct[end]) >
           1.0e-7 * max(rho, distinct[end], 1.0)
            push!(distinct, rho)
        end
    end

    return distinct
end

# Differentiate n*a_res at fixed T and V. This directly implements
# the residual chemical-potential definition and remains defined at
# infinite dilution.
function _lnphi_at_density(T, rho, x, m, sigma, epsilon, kij)
    base = _kernel(T, rho, x, m, sigma, epsilon, kij)
    base === nothing && return nothing
    base.Z > 0.0 || return nothing

    ncomp = length(x)
    mu = zeros(Float64, ncomp)
    h = 1.0e-6

    @inbounds for k in 1:ncomp
        np = copy(x)
        np[k] += h
        ntp = 1.0 + h
        xp = np ./ ntp

        kp = _kernel(
            T, rho * ntp, xp, m, sigma, epsilon, kij
        )
        kp === nothing && return nothing
        Fp = ntp * kp.a

        if x[k] > 2.0 * h
            nm = copy(x)
            nm[k] -= h
            ntm = 1.0 - h
            xm = nm ./ ntm

            km = _kernel(
                T, rho * ntm, xm, m, sigma, epsilon, kij
            )
            km === nothing && return nothing
            Fm = ntm * km.a
            mu[k] = (Fp - Fm) / (2.0 * h)
        else
            mu[k] = (Fp - base.a) / h
        end
    end

    return mu .- log(base.Z)
end

function _properties_at_density(
    T, rho, x, m, sigma, epsilon, kij, molmass
)
    q = _kernel(T, rho, x, m, sigma, epsilon, kij)
    q === nothing && return nothing

    dt = max(1.0e-5, 1.0e-4 * T)
    qm = _kernel(
        T - dt, rho, x, m, sigma, epsilon, kij
    )
    qp = _kernel(
        T + dt, rho, x, m, sigma, epsilon, kij
    )
    (qm === nothing || qp === nothing) && return nothing

    da_dT = (qp.a - qm.a) / (2.0 * dt)
    lnphi = _lnphi_at_density(
        T, rho, x, m, sigma, epsilon, kij
    )
    lnphi === nothing && return nothing

    Ares = R_GAS * T * q.a
    Hres = R_GAS * T *
           (-T * da_dT + q.Z - 1.0)
    Sres = -R_GAS * (q.a + T * da_dT)

    mean_molar_mass_kg =
        sum(x .* molmass) / 1000.0
    mass_density = rho * mean_molar_mass_kg

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=q.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        eta=q.eta,
        converged=true
    )
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        eta=NaN,
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar
density. Inputs use K, mol/m³, and angstrom; outputs use SI units.
"""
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
    xv, mv, sv, ev, K = _validate_common(
        T, x, m, sigma_A, epsilon_K, kij
    )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(
            ArgumentError(
                "molar density must be finite and positive"
            )
        )

    q = _kernel(T, rho, xv, mv, sv, ev, K)
    if q === nothing
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            eta=NaN,
            converged=false
        )
    end

    return (
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=R_GAS * T * q.a,
        eta=q.eta,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the PC-SAFT density equation. `phase` must be `"stable"`,
`"vapor"`, or `"liquid"`.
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

    xv, mv, sv, ev, K = _validate_common(
        T, x, m, sigma_A, epsilon_K, kij
    )
    mm = _validate_molar_mass(
        molar_mass_g_mol, length(xv)
    )

    isfinite(P) && P > 0.0 ||
        throw(
            ArgumentError(
                "pressure must be finite and positive"
            )
        )

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(
            ArgumentError(
                "phase must be stable, vapor, or liquid"
            )
        )

    roots = _density_roots(
        T, P, xv, mv, sv, ev, K
    )
    isempty(roots) && return _failed_state(length(xv))

    rho = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        best_rho = first(roots)
        best_g = Inf

        for candidate in roots
            q = _kernel(
                T, candidate, xv, mv, sv, ev, K
            )

            if q !== nothing && q.Z > 0.0
                # At fixed T, P, and composition, minimizing this
                # residual Gibbs expression is equivalent to
                # minimizing the complete homogeneous Gibbs energy.
                gres_RT =
                    q.a + q.Z - 1.0 - log(q.Z)

                if gres_RT < best_g
                    best_g = gres_RT
                    best_rho = candidate
                end
            end
        end

        best_rho
    end

    result = _properties_at_density(
        T, rho, xv, mv, sv, ev, K, mm
    )

    return result === nothing ?
           _failed_state(length(xv)) : result
end

function _bubble_residual(
    T, P, x, m, sigma, epsilon, kij, yguess
)
    liquid_roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )

    # A bubble point requires a distinct dense liquid root.
    length(liquid_roots) >= 2 || return (ok=false,)

    rho_l = last(liquid_roots)
    rho_l > 1.01 * first(liquid_roots) ||
        return (ok=false,)

    lnphi_l = _lnphi_at_density(
        T, rho_l, x, m, sigma, epsilon, kij
    )
    lnphi_l === nothing && return (ok=false,)

    y = max.(Float64.(yguess), 0.0)
    sy = sum(y)
    y = sy > 0.0 ? y ./ sy : copy(x)

    lastF = NaN
    rho_v = NaN

    for _ in 1:60
        vapor_roots = _density_roots(
            T, P, y, m, sigma, epsilon, kij
        )
        isempty(vapor_roots) && return (ok=false,)

        rho_v = first(vapor_roots)
        rho_l > 1.01 * rho_v || return (ok=false,)

        lnphi_v = _lnphi_at_density(
            T, rho_v, y, m, sigma, epsilon, kij
        )
        lnphi_v === nothing && return (ok=false,)

        Kvalue = exp.(
            clamp.(lnphi_l .- lnphi_v, -100.0, 100.0)
        )
        unnormalized = x .* Kvalue
        S = sum(unnormalized)

        isfinite(S) && S > 0.0 ||
            return (ok=false,)

        ynew = unnormalized ./ S
        lastF = log(S)

        if maximum(abs.(ynew .- y)) < 2.0e-10
            return (
                ok=true,
                F=lastF,
                y=ynew,
                rho_l=rho_l,
                rho_v=rho_v
            )
        end

        y = 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
    end

    return (
        ok=isfinite(lastF),
        F=lastF,
        y=y,
        rho_l=rho_l,
        rho_v=rho_v
    )
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _finish_bubble(
    T, P, x, m, sigma, epsilon, kij, y
)
    result = _bubble_residual(
        T, P, x, m, sigma, epsilon, kij, y
    )
    result.ok || return _failed_bubble()

    distinct_phases =
        result.rho_l > 1.01 * result.rho_v

    return (
        P_Pa=P,
        y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.rho_l,
        rho_vapor_mol_m3=result.rho_v,
        converged=distinct_phases &&
                  abs(result.F) < 2.0e-7
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. A calculation that cannot locate distinct liquid and
vapor roots returns `converged = false`.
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
    x, mv, sv, ev, K = _validate_common(
        T, x_liquid, m, sigma_A, epsilon_K, kij
    )

    length(x) == 2 ||
        throw(
            ArgumentError(
                "bubble_point requires exactly two components"
            )
        )
    _validate_molar_mass(molar_mass_g_mol, 2)

    previous = nothing
    bracket = nothing
    best = nothing
    yguess = copy(x)

    # Invalid single-root states are skipped, avoiding the trivial
    # equality obtained by evaluating the same phase twice.
    for logP in range(log(1.0), log(1.0e9), length=128)
        P = exp(logP)
        result = _bubble_residual(
            T, P, x, mv, sv, ev, K, yguess
        )

        if result.ok
            current = (
                P=P,
                F=result.F,
                y=result.y,
                rho_l=result.rho_l,
                rho_v=result.rho_v
            )
            yguess = result.y

            if best === nothing ||
               abs(current.F) < abs(best.F)
                best = current
            end

            if abs(current.F) < 2.0e-9
                return _finish_bubble(
                    T, P, x, mv, sv, ev, K, current.y
                )
            end

            if previous !== nothing &&
               signbit(previous.F) != signbit(current.F)
                bracket = (previous, current)
                break
            end

            previous = current
        end
    end

    if bracket !== nothing
        lo, hi = bracket

        for _ in 1:90
            Pmid = exp(
                0.5 * (log(lo.P) + log(hi.P))
            )
            ymid = 0.5 .* (lo.y .+ hi.y)
            ymid ./= sum(ymid)

            result = _bubble_residual(
                T, Pmid, x, mv, sv, ev, K, ymid
            )

            if !result.ok
                result = _bubble_residual(
                    T, Pmid, x, mv, sv, ev, K, x
                )
                result.ok || break
            end

            mid = (
                P=Pmid,
                F=result.F,
                y=result.y,
                rho_l=result.rho_l,
                rho_v=result.rho_v
            )

            if best === nothing ||
               abs(mid.F) < abs(best.F)
                best = mid
            end

            if abs(mid.F) < 2.0e-10 ||
               abs(log(hi.P / lo.P)) < 2.0e-11
                return _finish_bubble(
                    T, mid.P, x, mv, sv, ev, K, mid.y
                )
            elseif signbit(lo.F) == signbit(mid.F)
                lo = mid
            else
                hi = mid
            end
        end
    end

    # Damped pressure substitution is retained as a fallback for a
    # narrow valid interval not fully bracketed by the scan.
    if best !== nothing
        P = best.P
        y = best.y

        for _ in 1:80
            result = _bubble_residual(
                T, P, x, mv, sv, ev, K, y
            )
            result.ok || break

            if abs(result.F) < 2.0e-9
                return _finish_bubble(
                    T, P, x, mv, sv, ev, K, result.y
                )
            end

            P = clamp(
                P * exp(
                    0.5 * clamp(result.F, -2.0, 2.0)
                ),
                1.0,
                1.0e9
            )
            y = result.y
        end
    end

    return _failed_bubble()
end

end