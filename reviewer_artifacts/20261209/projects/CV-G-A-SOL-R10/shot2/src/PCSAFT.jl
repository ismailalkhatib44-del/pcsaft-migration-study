module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7403

const A0 = (
     0.91056314451539,
     0.63612814494991,
     2.68613478913903,
   -26.5473624914884,
    97.7592087835073,
  -159.591540865600,
    91.2977740839123
)
const A1 = (
    -0.30840169182720,
     0.18605311591713,
    -2.50300472586548,
    21.4197936296668,
   -65.2558853303492,
    83.3186804808856,
   -33.7469229297323
)
const A2 = (
    -0.09061483509767,
     0.45278428063920,
     0.59627007280101,
    -1.72418291311787,
    -4.13021125311661,
    13.7766318697211,
    -8.67284703679646
)
const B0 = (
      0.72409469413165,
      2.23827918609380,
     -4.00258494846342,
    -21.0035768148465,
     26.8556413626615,
    206.551338406619,
   -355.602356122080
)
const B1 = (
     -0.57554980753450,
      0.69950955214436,
      3.89256733995307,
    -17.2154716477721,
    192.672264465250,
   -161.826461648765,
   -165.207693455561
)
const B2 = (
      0.09768831158356,
     -0.25575749816100,
     -9.15585615297321,
     20.6420759743972,
    -38.8044300520629,
     93.6267740767626,
    -29.6669055851473
)

_normalize(v) = begin
    w = Float64.(collect(v))
    s = sum(w)
    w ./ s
end

function _validate_inputs(T, x, m, sigma, epsilon, kij; pressure=nothing,
                          molar_mass=nothing, binary_only=false)
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive and finite"))
    pressure === nothing ||
        (isfinite(pressure) && pressure > 0) ||
        throw(ArgumentError("pressure must be positive and finite"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    (1 <= n <= 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    binary_only && n != 2 &&
        throw(ArgumentError("bubble_point requires exactly two components"))
    length(mv) == n ||
        throw(DimensionMismatch("m and x must have equal lengths"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal lengths"))

    all(isfinite, xv) ||
        throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("composition cannot be negative"))
    sum(xv) > 0 ||
        throw(ArgumentError("composition must have a positive sum"))
    binary_only && any(v -> v <= 0, xv) &&
        throw(ArgumentError("binary bubble compositions must be strictly positive"))
    xv ./= sum(xv)

    all(v -> isfinite(v) && v > 0, mv) ||
        throw(ArgumentError("segment numbers must be positive and finite"))
    all(v -> isfinite(v) && v > 0, sv) ||
        throw(ArgumentError("segment diameters must be positive and finite"))
    all(v -> isfinite(v) && v > 0, ev) ||
        throw(ArgumentError("energy parameters must be positive and finite"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-component square matrix"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    massv = nothing
    if molar_mass !== nothing
        massv = Float64.(collect(molar_mass))
        length(massv) == n ||
            throw(DimensionMismatch(
                "molar_mass_g_mol and x must have equal lengths"
            ))
        all(v -> isfinite(v) && v > 0, massv) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    return xv, mv, sv, ev, kv, massv
end

function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [
        sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        for i in 1:n
    ]

    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        xm = x[i] * m[i]
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    fac = pi / 6.0
    z0t = fac * s0
    z1t = fac * s1
    z2t = fac * s2
    z3t = fac * s3
    mbar = s0

    apar = ntuple(7) do k
        A0[k] +
        (1.0 - 1.0 / mbar) * A1[k] +
        (1.0 - 1.0 / mbar) * (1.0 - 2.0 / mbar) * A2[k]
    end
    bpar = ntuple(7) do k
        B0[k] +
        (1.0 - 1.0 / mbar) * B1[k] +
        (1.0 - 1.0 / mbar) * (1.0 - 2.0 / mbar) * B2[k]
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        order1 += common * epsilonij / T
        order2 += common * (epsilonij / T)^2
    end

    return (
        T=Float64(T),
        x=x,
        m=m,
        sigma=sigma,
        epsilon=epsilon,
        kij=kij,
        d=d,
        z0t=z0t,
        z1t=z1t,
        z2t=z2t,
        z3t=z3t,
        mbar=mbar,
        apar=apar,
        bpar=bpar,
        order1=order1,
        order2=order2
    )
end

function _core_eta(c, eta)
    (isfinite(eta) && eta > 0 && eta < ETA_MAX) ||
        return (ares=NaN, Z=NaN, rho_number=NaN)

    rho = eta / c.z3t
    z0 = c.z0t * rho
    z1 = c.z1t * rho
    z2 = c.z2t * rho
    z3 = eta
    one_minus = 1.0 - eta

    ahs = c.mbar / z0 * (
        3.0 * z1 * z2 / one_minus +
        z2^3 / (z3 * one_minus^2) +
        (z2^3 / z3^2 - z0) * log1p(-eta)
    )

    ahc = 0.0
    zhc = 0.0
    for i in eachindex(c.x)
        dij = 0.5 * c.d[i]
        g =
            1.0 / one_minus +
            3.0 * dij * z2 / one_minus^2 +
            2.0 * (dij * z2)^2 / one_minus^3

        dg =
            1.0 / one_minus^2 +
            3.0 * dij * z2 * (1.0 + eta) /
            (eta * one_minus^3) +
            (dij * z2 / one_minus^2)^2 *
            (4.0 + 2.0 * eta) / eta

        ahc += c.x[i] * (1.0 - c.m[i]) * log(g)
        zhc +=
            c.x[i] * (1.0 - c.m[i]) * eta * dg / g
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    power = 1.0
    for j in 0:6
        aj = c.apar[j + 1]
        bj = c.bpar[j + 1]
        I1 += aj * power
        I2 += bj * power
        d_eta_I1 += aj * (j + 1) * power
        d_eta_I2 += bj * (j + 1) * power
        power *= eta
    end

    C1den =
        1.0 +
        c.mbar * (8.0 * eta - 2.0 * eta^2) / one_minus^4 +
        (1.0 - c.mbar) *
        (
            20.0 * eta -
            27.0 * eta^2 +
            12.0 * eta^3 -
            2.0 * eta^4
        ) / ((one_minus * (2.0 - eta))^2)
    C1 = 1.0 / C1den

    C2 = -C1^2 * (
        c.mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) /
        one_minus^5 +
        (1.0 - c.mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / ((one_minus * (2.0 - eta))^3)
    )

    adisp =
        -2.0 * pi * rho * I1 * c.order1 -
        pi * rho * c.mbar * C1 * I2 * c.order2

    zhs = c.mbar * (
        eta / one_minus +
        3.0 * z1 * z2 / (z0 * one_minus^2) +
        z2^3 * (3.0 - eta) / (z0 * one_minus^3)
    )

    zdisp =
        -2.0 * pi * rho * d_eta_I1 * c.order1 -
        pi * rho * c.mbar * c.order2 *
        (C2 * I2 * eta + C1 * d_eta_I2)

    return (
        ares=ahs + ahc + adisp,
        Z=1.0 + zhs + zhc + zdisp,
        rho_number=rho
    )
end

function _eta_from_molar_density(c, rho_mol)
    rho_mol * N_A * 1e-30 * c.z3t
end

function _molar_density_from_eta(c, eta)
    (eta / c.z3t) * 1e30 / N_A
end

function _properties_at_density(c, rho_mol)
    eta = _eta_from_molar_density(c, rho_mol)
    q = _core_eta(c, eta)
    P = q.Z * rho_mol * R * c.T
    return (eta=eta, ares=q.ares, Z=q.Z, P=P)
end

function _pressure_residual_eta(c, eta, target)
    q = _core_eta(c, eta)
    rho_mol = _molar_density_from_eta(c, eta)
    q.Z * rho_mol * R * c.T - target
end

function _bisect_eta(c, target, lo, hi)
    flo = _pressure_residual_eta(c, lo, target)
    fhi = _pressure_residual_eta(c, hi, target)
    if !isfinite(flo) || !isfinite(fhi) ||
       signbit(flo) == signbit(fhi)
        return NaN
    end

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_residual_eta(c, mid, target)
        isfinite(fm) || return NaN

        if abs(fm) <= max(1e-8 * target, 1e-5) ||
           (hi - lo) <= 2e-13 * max(mid, 1e-12)
            return mid
        end

        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    return 0.5 * (lo + hi)
end

function _eta_grid()
    vcat(
        10.0 .^ range(-12.0, -2.0; length=121),
        collect(range(0.0101, ETA_MAX; length=321))
    )
end

function _density_roots(c, target)
    roots = Float64[]
    grid = _eta_grid()
    prev_eta = grid[1]
    prev_f = _pressure_residual_eta(c, prev_eta, target)

    for k in 2:length(grid)
        eta = grid[k]
        f = _pressure_residual_eta(c, eta, target)

        if isfinite(prev_f) && isfinite(f)
            if f == 0.0
                push!(roots, eta)
            elseif signbit(f) != signbit(prev_f)
                r = _bisect_eta(c, target, prev_eta, eta)
                isfinite(r) && push!(roots, r)
            end
        end

        prev_eta = eta
        prev_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for eta in roots
        if isempty(unique_roots) ||
           abs(eta - unique_roots[end]) >
           1e-8 * max(eta, 1e-8)
            push!(unique_roots, eta)
        end
    end

    return [
        _molar_density_from_eta(c, eta)
        for eta in unique_roots
    ]
end

function _phase_density(c, target, phase::Symbol)
    roots = _density_roots(c, target)
    isempty(roots) && return NaN

    if phase === :vapor
        return first(roots)
    elseif phase === :liquid
        return last(roots)
    end

    best = first(roots)
    best_g = Inf
    for rho in roots
        q = _properties_at_density(c, rho)
        if isfinite(q.Z) && q.Z > 0
            gres =
                R * c.T *
                (q.ares + q.Z - 1.0 - log(q.Z))
            if gres < best_g
                best_g = gres
                best = rho
            end
        end
    end

    return best
end

function _ares_at(T, rho_mol, x, m, sigma, epsilon, kij)
    c = _context(T, x, m, sigma, epsilon, kij)
    _properties_at_density(c, rho_mol).ares
end

function _temperature_derivative(c, rho_mol)
    h = max(1e-3, 1e-5 * c.T)
    2.0 * h < c.T || (h = 0.2 * c.T)

    fmm = _ares_at(
        c.T - 2h,
        rho_mol,
        c.x,
        c.m,
        c.sigma,
        c.epsilon,
        c.kij
    )
    fm = _ares_at(
        c.T - h,
        rho_mol,
        c.x,
        c.m,
        c.sigma,
        c.epsilon,
        c.kij
    )
    fp = _ares_at(
        c.T + h,
        rho_mol,
        c.x,
        c.m,
        c.sigma,
        c.epsilon,
        c.kij
    )
    fpp = _ares_at(
        c.T + 2h,
        rho_mol,
        c.x,
        c.m,
        c.sigma,
        c.epsilon,
        c.kij
    )

    (fmm - 8.0 * fm + 8.0 * fp - fpp) / (12.0 * h)
end

function _total_residual_helmholtz(c, rho0, component, delta)
    amounts = copy(c.x)
    amounts[component] += delta
    ntotal = sum(amounts)
    any(v -> v <= 0, amounts) && return NaN

    xp = amounts ./ ntotal
    rhop = rho0 * ntotal
    cp = _context(
        c.T,
        xp,
        c.m,
        c.sigma,
        c.epsilon,
        c.kij
    )

    ntotal * _properties_at_density(cp, rhop).ares
end

function _lnphi_density(c, rho_mol)
    q = _properties_at_density(c, rho_mol)
    (!isfinite(q.Z) || q.Z <= 0) &&
        return fill(NaN, length(c.x))

    result = zeros(length(c.x))
    for i in eachindex(c.x)
        h = min(1e-5, 0.2 * c.x[i])
        h = max(h, 1e-9)

        fm2 = _total_residual_helmholtz(
            c,
            rho_mol,
            i,
            -2h
        )
        fm1 = _total_residual_helmholtz(
            c,
            rho_mol,
            i,
            -h
        )
        fp1 = _total_residual_helmholtz(
            c,
            rho_mol,
            i,
            h
        )
        fp2 = _total_residual_helmholtz(
            c,
            rho_mol,
            i,
            2h
        )

        if all(isfinite, (fm2, fm1, fp1, fp2))
            mures =
                (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) /
                (12.0 * h)
        else
            f0 = _total_residual_helmholtz(
                c,
                rho_mol,
                i,
                0.0
            )
            fp = _total_residual_helmholtz(
                c,
                rho_mol,
                i,
                h
            )
            mures = (fp - f0) / h
        end

        result[i] = mures - log(q.Z)
    end

    return result
end

function _failed_state(n)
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

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Units are K,
mol/m³, angstrom, kelvin, and Pa.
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
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError(
            "molar density must be positive and finite"
        ))

    xv, mv, sv, ev, kv, _ =
        _validate_inputs(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    c = _context(
        Float64(T_K),
        xv,
        mv,
        sv,
        ev,
        kv
    )
    q = _properties_at_density(
        c,
        Float64(rho_mol_m3)
    )

    ok =
        isfinite(q.P) &&
        isfinite(q.Z) &&
        isfinite(q.ares) &&
        q.eta > 0 &&
        q.eta < ETA_MAX

    return (
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=q.ares * R * T_K,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.

`Sres_J_mol_K` follows the fixed-density residual entropy convention used by
the supplied public reference data:

    Sres/R = -T * (∂(Ares/RT)/∂T)_rho,x - Ares/(RT)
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
    xv, mv, sv, ev, kv, masses =
        _validate_inputs(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij;
            pressure=P_Pa,
            molar_mass=molar_mass_g_mol
        )

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be stable, vapor, or liquid"
        ))
    phase_symbol = Symbol(phase_name)

    c = _context(
        Float64(T_K),
        xv,
        mv,
        sv,
        ev,
        kv
    )
    rho = _phase_density(
        c,
        Float64(P_Pa),
        phase_symbol
    )
    isfinite(rho) ||
        return _failed_state(length(xv))

    q = _properties_at_density(c, rho)
    if !(isfinite(q.Z) && q.Z > 0 && isfinite(q.ares))
        return _failed_state(length(xv))
    end

    dadt = _temperature_derivative(c, rho)
    lnphi = _lnphi_density(c, rho)
    phi = exp.(lnphi)

    ares = q.ares * R * T_K
    hres =
        R * T_K *
        (-T_K * dadt + q.Z - 1.0)

    # The disclosed reference rows report residual entropy at fixed
    # molar density (v,T), corresponding to eq. A.48 before the
    # pressure-coordinate ln(Z) conversion.
    sres =
        R * (-T_K * dadt - q.ares)

    mean_molar_mass = sum(
        xv[i] * masses[i]
        for i in eachindex(xv)
    )
    mass_density =
        rho * mean_molar_mass / 1000.0
    pressure_error =
        abs(q.P - P_Pa) / P_Pa

    ok =
        all(isfinite, (
            rho,
            q.Z,
            ares,
            hres,
            sres,
            mass_density
        )) &&
        all(isfinite, phi) &&
        pressure_error <= 1e-7

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=q.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=phi,
        lnphi=lnphi,
        converged=ok
    )
end

function _logsumexp(v)
    vmax = maximum(v)
    vmax + log(sum(exp(z - vmax) for z in v))
end

function _initial_vapor_composition(c)
    scores = [
        log(c.x[i]) -
        2.0 * c.m[i] * c.epsilon[i] / c.T
        for i in eachindex(c.x)
    ]
    lse = _logsumexp(scores)
    exp.(scores .- lse)
end

function _bubble_eval(c_liquid, pressure, seed)
    rho_l = _phase_density(
        c_liquid,
        pressure,
        :liquid
    )
    isfinite(rho_l) ||
        return (
            valid=false,
            residual=NaN,
            y=seed,
            rho_l=NaN,
            rho_v=NaN
        )

    lnphi_l = _lnphi_density(c_liquid, rho_l)
    all(isfinite, lnphi_l) ||
        return (
            valid=false,
            residual=NaN,
            y=seed,
            rho_l=rho_l,
            rho_v=NaN
        )

    y = _normalize(seed)
    rho_v = NaN
    residual = NaN

    for _ in 1:100
        c_vapor = _context(
            c_liquid.T,
            y,
            c_liquid.m,
            c_liquid.sigma,
            c_liquid.epsilon,
            c_liquid.kij
        )
        rho_v = _phase_density(
            c_vapor,
            pressure,
            :vapor
        )

        if !isfinite(rho_v) ||
           rho_v >= 0.995 * rho_l
            return (
                valid=false,
                residual=NaN,
                y=y,
                rho_l=rho_l,
                rho_v=rho_v
            )
        end

        lnphi_v = _lnphi_density(c_vapor, rho_v)
        all(isfinite, lnphi_v) ||
            return (
                valid=false,
                residual=NaN,
                y=y,
                rho_l=rho_l,
                rho_v=rho_v
            )

        terms = [
            log(c_liquid.x[i]) +
            lnphi_l[i] -
            lnphi_v[i]
            for i in eachindex(y)
        ]
        residual = _logsumexp(terms)
        ynew = exp.(terms .- residual)
        difference = maximum(abs.(ynew .- y))
        y = _normalize(0.5 .* y .+ 0.5 .* ynew)

        if difference < 2e-11
            c_vapor = _context(
                c_liquid.T,
                y,
                c_liquid.m,
                c_liquid.sigma,
                c_liquid.epsilon,
                c_liquid.kij
            )
            rho_v = _phase_density(
                c_vapor,
                pressure,
                :vapor
            )
            isfinite(rho_v) &&
                rho_v < 0.995 * rho_l ||
                return (
                    valid=false,
                    residual=NaN,
                    y=y,
                    rho_l=rho_l,
                    rho_v=rho_v
                )

            lnphi_v = _lnphi_density(
                c_vapor,
                rho_v
            )
            terms = [
                log(c_liquid.x[i]) +
                lnphi_l[i] -
                lnphi_v[i]
                for i in eachindex(y)
            ]
            residual = _logsumexp(terms)
            y = exp.(terms .- residual)

            return (
                valid=
                    all(isfinite, y) &&
                    isfinite(residual),
                residual=residual,
                y=_normalize(y),
                rho_l=rho_l,
                rho_v=rho_v
            )
        end
    end

    return (
        valid=
            isfinite(residual) &&
            maximum(abs.(y .- seed)) >= 0,
        residual=residual,
        y=_normalize(y),
        rho_l=rho_l,
        rho_v=rho_v
    )
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point. The liquid composition is
normalized, and the returned vapor composition uses the same component order.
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
    xv, mv, sv, ev, kv, _ =
        _validate_inputs(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij;
            molar_mass=molar_mass_g_mol,
            binary_only=true
        )

    c_liquid = _context(
        Float64(T_K),
        xv,
        mv,
        sv,
        ev,
        kv
    )
    seed = _initial_vapor_composition(c_liquid)

    previous = nothing
    bracket = nothing
    log_pressures = range(
        log(100.0),
        log(1.0e9);
        length=113
    )

    for lp in log_pressures
        pressure = exp(lp)
        trial = _bubble_eval(
            c_liquid,
            pressure,
            seed
        )

        if trial.valid
            seed = trial.y

            if abs(trial.residual) < 1e-10
                bracket = (
                    lp,
                    lp,
                    trial,
                    trial
                )
                break
            end

            if previous !== nothing &&
               signbit(previous[3].residual) !=
               signbit(trial.residual)
                bracket = (
                    previous[1],
                    lp,
                    previous[3],
                    trial
                )
                break
            end

            previous = (
                lp,
                pressure,
                trial
            )
        end
    end

    bracket === nothing &&
        return _failed_bubble()

    lo, hi, rlo, rhi = bracket
    final =
        abs(rlo.residual) <= abs(rhi.residual) ?
        rlo :
        rhi
    final_logp =
        abs(rlo.residual) <= abs(rhi.residual) ?
        lo :
        hi

    if hi > lo
        for _ in 1:70
            mid = 0.5 * (lo + hi)
            midseed = _normalize(
                0.5 .* rlo.y .+
                0.5 .* rhi.y
            )
            rm = _bubble_eval(
                c_liquid,
                exp(mid),
                midseed
            )

            if !rm.valid
                rm = _bubble_eval(
                    c_liquid,
                    exp(mid),
                    rlo.y
                )
            end
            rm.valid || return _failed_bubble()

            if abs(rm.residual) < abs(final.residual)
                final = rm
                final_logp = mid
            end

            if abs(rm.residual) < 2e-10 ||
               hi - lo < 2e-11
                final = rm
                final_logp = mid
                break
            end

            if signbit(rm.residual) ==
               signbit(rlo.residual)
                lo = mid
                rlo = rm
            else
                hi = mid
                rhi = rm
            end
        end
    end

    pressure = exp(final_logp)
    final = _bubble_eval(
        c_liquid,
        pressure,
        final.y
    )

    ok =
        final.valid &&
        isfinite(pressure) &&
        pressure > 0 &&
        all(
            v -> isfinite(v) && v > 0,
            final.y
        ) &&
        abs(sum(final.y) - 1.0) < 1e-10 &&
        final.rho_l > final.rho_v > 0 &&
        abs(final.residual) < 2e-7

    return (
        P_Pa=pressure,
        y_vapor=_normalize(final.y),
        rho_liquid_mol_m3=final.rho_l,
        rho_vapor_mol_m3=final.rho_v,
        converged=ok
    )
end

end