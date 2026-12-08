module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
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
     0.72409469413165    -0.57554980753450     0.09768831158356
     2.23827918609380     0.69950955214436    -0.25575749816100
    -4.00258494846342     3.89256733895307    -9.15585615297321
   -21.0035768148465    -17.2154716477721     20.6420759743972
    26.8556413626615    192.672264465249     -38.8044300520629
   206.551338406619    -161.826461648764      93.6267740770146
  -355.602356122079    -165.207693455561     -29.6669055851472
]

function _normalize_composition(x, n::Int)
    length(x) == n ||
        throw(DimensionMismatch("composition length must equal the number of components"))
    y = Float64.(collect(x))
    all(isfinite, y) ||
        throw(ArgumentError("composition must contain finite values"))
    all(v -> v >= 0.0, y) ||
        throw(ArgumentError("composition cannot contain negative values"))
    s = sum(y)
    s > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    y ./= s
    return y
end

diag_values(A) = [A[i, i] for i in axes(A, 1)]

function _interaction_matrix(kij, n::Int)
    K = if kij isa Number
        n == 1 ||
            throw(DimensionMismatch("a scalar kij is accepted only for a pure fluid"))
        reshape([Float64(kij)], 1, 1)
    else
        size(kij) == (n, n) ||
            throw(DimensionMismatch("kij must be an n-by-n matrix"))
        Matrix{Float64}(kij)
    end

    all(isfinite, K) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs, diag_values(K)) <= 1.0e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))
    maximum(abs, K .- transpose(K)) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    return K
end

function _validate_parameters(T, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(sigma_A) == n ||
        throw(DimensionMismatch("sigma_A has the wrong length"))
    length(epsilon_K) == n ||
        throw(DimensionMismatch("epsilon_K has the wrong length"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))

    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))

    xv = _normalize_composition(x, n)
    K = _interaction_matrix(kij, n)
    return T, xv, mv, sv, ev, K
end

function _validate_molar_masses(molar_mass_g_mol, n::Int)
    length(molar_mass_g_mol) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    mw = Float64.(collect(molar_mass_g_mol))
    all(isfinite, mw) && all(v -> v > 0.0, mw) ||
        throw(ArgumentError("all molar masses must be finite and positive"))
    return mw
end

function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = similar(sigma)

    for i in 1:n
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    sigmaij = zeros(Float64, n, n)
    epsilonij = zeros(Float64, n, n)
    dij = zeros(Float64, n, n)

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            (1.0 - kij[i, j]) * sqrt(epsilon[i] * epsilon[j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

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

    a = zeros(Float64, 7)
    b = zeros(Float64, 7)
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)

    for j in 1:7
        a[j] =
            ACOEF[j, 1] +
            q1 * ACOEF[j, 2] +
            q2 * ACOEF[j, 3]
        b[j] =
            BCOEF[j, 1] +
            q1 * BCOEF[j, 2] +
            q2 * BCOEF[j, 3]
    end

    order1 = 0.0
    order2 = 0.0

    for i in 1:n, j in 1:n
        base =
            x[i] * x[j] * m[i] * m[j] *
            sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += base * reduced_energy
        order2 += base * reduced_energy^2
    end

    return (
        T=T,
        x=x,
        m=m,
        sigma=sigma,
        epsilon=epsilon,
        kij=kij,
        d=d,
        dij=dij,
        z0t=z0t,
        z1t=z1t,
        z2t=z2t,
        z3t=z3t,
        mbar=mbar,
        a=a,
        b=b,
        order1=order1,
        order2=order2
    )
end

function _at_eta(ctx, eta::Float64)
    eta > 0.0 || return (
        ares=0.0,
        Z=1.0,
        P_Pa=0.0,
        rho_mol_m3=0.0,
        eta=0.0
    )

    eta < 1.0 || return (
        ares=NaN,
        Z=NaN,
        P_Pa=NaN,
        rho_mol_m3=NaN,
        eta=eta
    )

    rho_A3 = eta / ctx.z3t
    rho_mol =
        rho_A3 * ANGSTROM3_PER_M3 / N_A

    z0 = ctx.z0t * rho_A3
    z1 = ctx.z1t * rho_A3
    z2 = ctx.z2t * rho_A3
    z3 = eta
    one_minus = 1.0 - eta

    g = zeros(Float64, length(ctx.x), length(ctx.x))
    dg = similar(g)

    for i in axes(g, 1), j in axes(g, 2)
        q = ctx.dij[i, j]

        g[i, j] =
            1.0 / one_minus +
            3.0 * q * z2 / one_minus^2 +
            2.0 * (q * z2)^2 / one_minus^3

        dg[i, j] =
            1.0 / one_minus^2 +
            3.0 * q * z2 * (1.0 + eta) /
                (eta * one_minus^3) +
            (q * z2 / one_minus^2)^2 *
                (4.0 + 2.0 * eta) / eta
    end

    ahs_segment =
        (
            3.0 * z1 * z2 / one_minus +
            z2^3 / (z3 * one_minus^2) +
            (z2^3 / z3^2 - z0) * log1p(-eta)
        ) / z0

    ahs = ctx.mbar * ahs_segment

    ahc = 0.0
    for i in eachindex(ctx.x)
        ahc +=
            ctx.x[i] *
            (1.0 - ctx.m[i]) *
            log(g[i, i])
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 0:6
        ep = eta^j
        I1 += ctx.a[j + 1] * ep
        I2 += ctx.b[j + 1] * ep
        d_eta_I1 +=
            ctx.a[j + 1] * (j + 1) * ep
        d_eta_I2 +=
            ctx.b[j + 1] * (j + 1) * ep
    end

    cden =
        1.0 +
        ctx.mbar *
        (8.0 * eta - 2.0 * eta^2) /
        one_minus^4 +
        (1.0 - ctx.mbar) *
        (
            20.0 * eta -
            27.0 * eta^2 +
            12.0 * eta^3 -
            2.0 * eta^4
        ) / ((one_minus * (2.0 - eta))^2)

    C1 = 1.0 / cden

    C2 = -C1^2 * (
        ctx.mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) /
        one_minus^5 +
        (1.0 - ctx.mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / ((one_minus * (2.0 - eta))^3)
    )

    adisp =
        -2.0 * pi * rho_A3 * I1 * ctx.order1 -
        pi * rho_A3 * C1 * ctx.mbar * I2 * ctx.order2

    ares = ahs + ahc + adisp

    zhs = ctx.mbar * (
        eta / one_minus +
        3.0 * z1 * z2 /
            (z0 * one_minus^2) +
        z2^3 * (3.0 - eta) /
            (z0 * one_minus^3)
    )

    zhc = 0.0
    for i in eachindex(ctx.x)
        zhc +=
            ctx.x[i] *
            (1.0 - ctx.m[i]) *
            eta * dg[i, i] / g[i, i]
    end

    zdisp =
        -2.0 * pi * rho_A3 *
        d_eta_I1 * ctx.order1 -
        pi * rho_A3 * ctx.order2 * ctx.mbar *
        (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + zhs + zhc + zdisp
    P = Z * rho_mol * R * ctx.T

    return (
        ares=ares,
        Z=Z,
        P_Pa=P,
        rho_mol_m3=rho_mol,
        eta=eta
    )
end

function _at_density(T, rho_mol, x, m, sigma, epsilon, kij)
    if rho_mol == 0.0
        return (
            ares=0.0,
            Z=1.0,
            P_Pa=0.0,
            rho_mol_m3=0.0,
            eta=0.0
        )
    end

    ctx = _prepare(T, x, m, sigma, epsilon, kij)
    rho_A3 =
        rho_mol * N_A / ANGSTROM3_PER_M3
    eta = ctx.z3t * rho_A3
    return _at_eta(ctx, eta)
end

function _pressure_residual(ctx, eta, target)
    return _at_eta(ctx, eta).P_Pa - target
end

function _bisect_density(ctx, target, lo, hi)
    flo = _pressure_residual(ctx, lo, target)
    fhi = _pressure_residual(ctx, hi, target)

    if !isfinite(flo) ||
       !isfinite(fhi) ||
       signbit(flo) == signbit(fhi)
        return NaN
    end

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_residual(ctx, mid, target)

        if !isfinite(fm)
            hi = mid
            continue
        end

        if abs(fm) <= max(1.0e-7, 1.0e-12 * target) ||
           hi - lo <= 2.0e-13 * max(mid, 1.0e-8)
            return mid
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    return 0.5 * (lo + hi)
end

function _density_roots(ctx, target)
    grid = Float64[]

    append!(
        grid,
        exp.(
            range(
                log(1.0e-12),
                log(0.02);
                length=100
            )
        )
    )

    append!(
        grid,
        range(0.001, ETA_MAX; length=520)
    )

    sort!(grid)
    unique!(grid)

    roots = Float64[]
    previous_eta = grid[1]
    previous_f =
        _pressure_residual(
            ctx,
            previous_eta,
            target
        )

    for eta in @view grid[2:end]
        f = _pressure_residual(ctx, eta, target)

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, eta)
            elseif signbit(previous_f) != signbit(f)
                root =
                    _bisect_density(
                        ctx,
                        target,
                        previous_eta,
                        eta
                    )
                isfinite(root) && push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    filtered = Float64[]

    for root in roots
        if isempty(filtered) ||
           abs(root - filtered[end]) >
           1.0e-7 * max(root, 1.0e-8)
            push!(filtered, root)
        end
    end

    return filtered
end

function _select_density(ctx, target, phase::String)
    roots = _density_roots(ctx, target)
    isempty(roots) && return NaN, false

    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        best = first(roots)
        best_g = Inf

        for candidate in roots
            q = _at_eta(ctx, candidate)

            if q.Z > 0.0 &&
               isfinite(q.ares) &&
               isfinite(q.Z)
                gres =
                    q.ares +
                    q.Z -
                    1.0 -
                    log(q.Z)

                if gres < best_g
                    best_g = gres
                    best = candidate
                end
            end
        end

        best
    end

    q = _at_eta(ctx, eta)

    ok =
        isfinite(q.rho_mol_m3) &&
        q.rho_mol_m3 > 0.0 &&
        isfinite(q.Z) &&
        q.Z > 0.0 &&
        abs(q.P_Pa - target) <=
        max(1.0e-3, 1.0e-8 * target)

    return eta, ok
end

function _ares_only(T, rho, x, m, sigma, epsilon, kij)
    return _at_density(
        T,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    ).ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    result = zeros(Float64, n)

    for k in 1:n
        if x[k] > 0.0
            h = min(1.0e-5, 0.1 * x[k])

            function extensive(delta)
                amounts = copy(x)
                amounts[k] += delta
                total = 1.0 + delta
                xp = amounts ./ total

                ap = _ares_only(
                    T,
                    rho * total,
                    xp,
                    m,
                    sigma,
                    epsilon,
                    kij
                )

                return total * ap
            end

            derivative =
                (
                    extensive(-2.0h) -
                    8.0 * extensive(-h) +
                    8.0 * extensive(h) -
                    extensive(2.0h)
                ) / (12.0h)

            result[k] = derivative - log(Z)
        else
            h = 1.0e-6

            function extensive_forward(delta)
                amounts = copy(x)
                amounts[k] += delta
                total = 1.0 + delta
                xp = amounts ./ total

                return total * _ares_only(
                    T,
                    rho * total,
                    xp,
                    m,
                    sigma,
                    epsilon,
                    kij
                )
            end

            f0 = extensive_forward(0.0)

            derivative =
                (
                    -25.0 * f0 +
                    48.0 * extensive_forward(h) -
                    36.0 * extensive_forward(2.0h) +
                    16.0 * extensive_forward(3.0h) -
                    3.0 * extensive_forward(4.0h)
                ) / (12.0h)

            result[k] = derivative - log(Z)
        end
    end

    return result
end

function _temperature_derivative(
    T,
    rho,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    h = max(1.0e-3, 2.0e-4 * T)
    h = min(h, 0.2 * T)

    fm2 = _ares_only(
        T - 2.0h,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    fm1 = _ares_only(
        T - h,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    fp1 = _ares_only(
        T + h,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    fp2 = _ares_only(
        T + 2.0h,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    return (
        fm2 -
        8.0 * fm1 +
        8.0 * fp1 -
        fp2
    ) / (12.0h)
end

function _state_at_density(
    T,
    rho,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    q = _at_density(
        T,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    if !(
        isfinite(q.ares) &&
        isfinite(q.Z) &&
        q.Z > 0.0
    )
        return nothing
    end

    dadT = _temperature_derivative(
        T,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    lnphi = _lnphi(
        T,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij,
        q.Z
    )

    phi = exp.(lnphi)

    Ares = R * T * q.ares
    Hres =
        R * T *
        (-T * dadT + q.Z - 1.0)
    Sres =
        R * (-T * dadT - q.ares)

    if !(
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        all(isfinite, lnphi) &&
        all(isfinite, phi)
    )
        return nothing
    end

    return (
        rho_mol_m3=rho,
        Z=q.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=true
    )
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

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T, xv, mv, sv, ev, K =
        _validate_parameters(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    rho = Float64(rho_mol_m3)

    isfinite(rho) && rho >= 0.0 ||
        throw(
            ArgumentError(
                "molar density must be finite and nonnegative"
            )
        )

    q = _at_density(
        T,
        rho,
        xv,
        mv,
        sv,
        ev,
        K
    )

    ok =
        q.eta < ETA_MAX &&
        isfinite(q.P_Pa) &&
        isfinite(q.Z) &&
        isfinite(q.ares)

    return (
        P_Pa=ok ? q.P_Pa : NaN,
        Z=ok ? q.Z : NaN,
        Ares_J_mol=
            ok ? R * T * q.ares : NaN,
        converged=ok
    )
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
    T, xv, mv, sv, ev, K =
        _validate_parameters(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    _validate_molar_masses(
        molar_mass_g_mol,
        length(mv)
    )

    P = Float64(P_Pa)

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
                "phase must be \"stable\", \"vapor\", or \"liquid\""
            )
        )

    ctx = _prepare(
        T,
        xv,
        mv,
        sv,
        ev,
        K
    )

    eta, ok = _select_density(ctx, P, ph)
    ok || return _failed_state(length(xv))

    rho = _at_eta(ctx, eta).rho_mol_m3

    state = _state_at_density(
        T,
        rho,
        xv,
        mv,
        sv,
        ev,
        K
    )

    state === nothing &&
        return _failed_state(length(xv))

    return state
end

function _phase_state(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    phase
)
    ctx = _prepare(
        T,
        x,
        m,
        sigma,
        epsilon,
        kij
    )

    eta, ok = _select_density(ctx, P, phase)
    ok || return nothing

    rho = _at_eta(ctx, eta).rho_mol_m3

    return _state_at_density(
        T,
        rho,
        x,
        m,
        sigma,
        epsilon,
        kij
    )
end

function _vapor_fugacity_difference(
    T,
    P,
    x,
    liquid,
    m,
    sigma,
    epsilon,
    kij,
    y1
)
    yc = clamp(Float64(y1), 1.0e-10, 1.0 - 1.0e-10)
    y = [yc, 1.0 - yc]

    vapor = _phase_state(
        T,
        P,
        y,
        m,
        sigma,
        epsilon,
        kij,
        "vapor"
    )

    vapor === nothing && return nothing

    f1 =
        log(x[1]) +
        liquid.lnphi[1] -
        log(y[1]) -
        vapor.lnphi[1]

    f2 =
        log(x[2]) +
        liquid.lnphi[2] -
        log(y[2]) -
        vapor.lnphi[2]

    all(isfinite, (f1, f2)) || return nothing

    return (
        difference=f1 - f2,
        residual=0.5 * (f1 + f2),
        y=y,
        vapor=vapor
    )
end

function _refine_vapor_composition(
    T,
    P,
    x,
    liquid,
    m,
    sigma,
    epsilon,
    kij,
    ystart
)
    current = _vapor_fugacity_difference(
        T,
        P,
        x,
        liquid,
        m,
        sigma,
        epsilon,
        kij,
        ystart
    )

    current === nothing && return nothing

    for _ in 1:35
        abs(current.difference) < 2.0e-11 &&
            return current

        y1 = current.y[1]
        h = clamp(
            1.0e-3 * y1 * (1.0 - y1),
            1.0e-7,
            2.0e-4
        )

        ym = max(1.0e-10, y1 - h)
        yp = min(1.0 - 1.0e-10, y1 + h)

        left = _vapor_fugacity_difference(
            T,
            P,
            x,
            liquid,
            m,
            sigma,
            epsilon,
            kij,
            ym
        )

        right = _vapor_fugacity_difference(
            T,
            P,
            x,
            liquid,
            m,
            sigma,
            epsilon,
            kij,
            yp
        )

        derivative = if left !== nothing &&
                        right !== nothing &&
                        yp > ym
            (
                right.difference -
                left.difference
            ) / (yp - ym)
        elseif right !== nothing && yp > y1
            (
                right.difference -
                current.difference
            ) / (yp - y1)
        elseif left !== nothing && y1 > ym
            (
                current.difference -
                left.difference
            ) / (y1 - ym)
        else
            NaN
        end

        if !isfinite(derivative) ||
           abs(derivative) < 1.0e-12
            break
        end

        step = clamp(
            -current.difference / derivative,
            -0.25,
            0.25
        )

        accepted = false
        scale = 1.0

        for _ in 1:16
            candidate_y =
                clamp(
                    y1 + scale * step,
                    1.0e-10,
                    1.0 - 1.0e-10
                )

            candidate =
                _vapor_fugacity_difference(
                    T,
                    P,
                    x,
                    liquid,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    candidate_y
                )

            if candidate !== nothing &&
               abs(candidate.difference) <
               abs(current.difference)
                current = candidate
                accepted = true
                break
            end

            scale *= 0.5
        end

        accepted || break
    end

    abs(current.difference) < 2.0e-8 ?
        current :
        nothing
end

function _bracket_vapor_composition(
    T,
    P,
    x,
    liquid,
    m,
    sigma,
    epsilon,
    kij,
    preferred_y
)
    points = Float64[]

    append!(
        points,
        range(
            1.0e-7,
            1.0 - 1.0e-7;
            length=101
        )
    )

    append!(
        points,
        [
            clamp(preferred_y, 1.0e-7, 1.0 - 1.0e-7),
            clamp(x[1], 1.0e-7, 1.0 - 1.0e-7)
        ]
    )

    sort!(points)
    unique!(points)

    candidates = Tuple{Float64,Float64,Any,Any}[]
    previous_y = NaN
    previous = nothing

    for y1 in points
        current = _vapor_fugacity_difference(
            T,
            P,
            x,
            liquid,
            m,
            sigma,
            epsilon,
            kij,
            y1
        )

        if current === nothing
            previous = nothing
            previous_y = NaN
            continue
        end

        if abs(current.difference) < 2.0e-9
            return current
        end

        if previous !== nothing &&
           signbit(previous.difference) !=
           signbit(current.difference)
            push!(
                candidates,
                (
                    previous_y,
                    y1,
                    previous,
                    current
                )
            )
        end

        previous_y = y1
        previous = current
    end

    isempty(candidates) && return nothing

    best_index = 1
    best_distance = Inf

    for i in eachindex(candidates)
        lo, hi, _, _ = candidates[i]
        midpoint = 0.5 * (lo + hi)
        distance = abs(midpoint - preferred_y)

        if distance < best_distance
            best_distance = distance
            best_index = i
        end
    end

    lo, hi, flo, fhi = candidates[best_index]
    best =
        abs(flo.difference) <
        abs(fhi.difference) ? flo : fhi

    for _ in 1:70
        mid = 0.5 * (lo + hi)

        fm = _vapor_fugacity_difference(
            T,
            P,
            x,
            liquid,
            m,
            sigma,
            epsilon,
            kij,
            mid
        )

        fm === nothing && return nothing

        if abs(fm.difference) <
           abs(best.difference)
            best = fm
        end

        if abs(fm.difference) < 2.0e-11
            return fm
        end

        if signbit(flo.difference) ==
           signbit(fm.difference)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    return abs(best.difference) < 2.0e-8 ?
        best :
        nothing
end

function _bubble_residual(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    yinitial
)
    liquid = _phase_state(
        T,
        P,
        x,
        m,
        sigma,
        epsilon,
        kij,
        "liquid"
    )

    liquid === nothing && return nothing

    y = copy(yinitial)
    y ./= sum(y)
    vapor = nothing

    for _ in 1:350
        vapor = _phase_state(
            T,
            P,
            y,
            m,
            sigma,
            epsilon,
            kij,
            "vapor"
        )

        vapor === nothing && break

        logterms =
            log.(x) .+
            liquid.lnphi .-
            vapor.lnphi

        shift = maximum(logterms)
        weights = exp.(logterms .- shift)
        ynew = weights ./ sum(weights)

        if maximum(abs.(ynew .- y)) < 2.0e-11
            y = ynew
            break
        end

        y .= 0.30 .* ynew .+ 0.70 .* y
        y ./= sum(y)
    end

    preferred_y = clamp(
        y[1],
        1.0e-10,
        1.0 - 1.0e-10
    )

    refined = _refine_vapor_composition(
        T,
        P,
        x,
        liquid,
        m,
        sigma,
        epsilon,
        kij,
        preferred_y
    )

    if refined === nothing
        refined = _bracket_vapor_composition(
            T,
            P,
            x,
            liquid,
            m,
            sigma,
            epsilon,
            kij,
            preferred_y
        )
    end

    refined === nothing && return nothing

    liquid.rho_mol_m3 >
    refined.vapor.rho_mol_m3 || return nothing

    return (
        residual=refined.residual,
        y=refined.y,
        liquid=liquid,
        vapor=refined.vapor
    )
end

function _refine_bubble_upper_boundary(
    T,
    x,
    m,
    sigma,
    epsilon,
    kij,
    loP,
    loR,
    hiP
)
    for _ in 1:100
        midP = sqrt(loP * hiP)

        midP > loP * (1.0 + 2.0e-13) ||
            break

        trial = _bubble_residual(
            T,
            midP,
            x,
            m,
            sigma,
            epsilon,
            kij,
            loR.y
        )

        if trial === nothing
            hiP = midP
        elseif trial.residual <= 0.0
            return loP, midP, loR, trial
        else
            loP = midP
            loR = trial
        end
    end

    return nothing
end

function _find_bubble_bracket(
    T,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    P0 = 1.0e5
    initial = copy(x)

    center = _bubble_residual(
        T,
        P0,
        x,
        m,
        sigma,
        epsilon,
        kij,
        initial
    )

    if center !== nothing
        if center.residual >= 0.0
            loP = P0
            loR = center
            P = P0

            for _ in 1:120
                P *= 1.25

                trial = _bubble_residual(
                    T,
                    P,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    loR.y
                )

                if trial === nothing
                    refined =
                        _refine_bubble_upper_boundary(
                            T,
                            x,
                            m,
                            sigma,
                            epsilon,
                            kij,
                            loP,
                            loR,
                            P
                        )

                    refined !== nothing &&
                        return refined
                    break
                end

                if trial.residual <= 0.0
                    return loP, P, loR, trial
                end

                loP = P
                loR = trial
            end
        else
            hiP = P0
            hiR = center
            P = P0

            for _ in 1:120
                P /= 1.25
                P < 1.0 && break

                trial = _bubble_residual(
                    T,
                    P,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    hiR.y
                )

                trial === nothing && continue

                if trial.residual >= 0.0
                    return P, hiP, trial, hiR
                end

                hiP = P
                hiR = trial
            end
        end
    end

    previousP = NaN
    previousR = nothing

    for P in exp.(
        range(
            log(10.0),
            log(2.0e8);
            length=360
        )
    )
        guess =
            previousR === nothing ?
            initial :
            previousR.y

        trial = _bubble_residual(
            T,
            P,
            x,
            m,
            sigma,
            epsilon,
            kij,
            guess
        )

        if trial === nothing
            if previousR !== nothing &&
               previousR.residual >= 0.0
                refined =
                    _refine_bubble_upper_boundary(
                        T,
                        x,
                        m,
                        sigma,
                        epsilon,
                        kij,
                        previousP,
                        previousR,
                        P
                    )

                refined !== nothing &&
                    return refined
            end

            continue
        end

        if previousR !== nothing &&
           previousR.residual >= 0.0 &&
           trial.residual <= 0.0
            return previousP, P, previousR, trial
        end

        previousP = P
        previousR = trial
    end

    return nothing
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
    T, x, mv, sv, ev, K =
        _validate_parameters(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    length(x) == 2 ||
        throw(
            ArgumentError(
                "bubble_point requires a binary system"
            )
        )

    all(v -> v > 0.0, x) ||
        throw(
            ArgumentError(
                "both liquid mole fractions must be positive"
            )
        )

    _validate_molar_masses(
        molar_mass_g_mol,
        2
    )

    bracket = _find_bubble_bracket(
        T,
        x,
        mv,
        sv,
        ev,
        K
    )

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    loP, hiP, loR, hiR = bracket

    if abs(loR.residual) < abs(hiR.residual)
        best = loR
        bestP = loP
    else
        best = hiR
        bestP = hiP
    end

    for _ in 1:100
        midP = sqrt(loP * hiP)
        yguess =
            0.5 .* (loR.y .+ hiR.y)

        trial = _bubble_residual(
            T,
            midP,
            x,
            mv,
            sv,
            ev,
            K,
            yguess
        )

        if trial === nothing
            hiP = midP
            continue
        end

        if abs(trial.residual) <
           abs(best.residual)
            best = trial
            bestP = midP
        end

        if trial.residual > 0.0
            loP = midP
            loR = trial
        else
            hiP = midP
            hiR = trial
        end

        if abs(trial.residual) < 2.0e-10 &&
           (hiP - loP) / midP < 2.0e-9
            best = trial
            bestP = midP
            break
        end
    end

    final = _bubble_residual(
        T,
        bestP,
        x,
        mv,
        sv,
        ev,
        K,
        best.y
    )

    final === nothing && (final = best)

    distinct =
        final.liquid.rho_mol_m3 >
        final.vapor.rho_mol_m3 *
        (1.0 + 1.0e-6)

    ok =
        distinct &&
        isfinite(bestP) &&
        bestP > 0.0 &&
        abs(final.residual) < 2.0e-7 &&
        all(
            v -> isfinite(v) && v > 0.0,
            final.y
        )

    return (
        P_Pa=ok ? bestP : NaN,
        y_vapor=
            ok ?
            final.y ./ sum(final.y) :
            fill(NaN, 2),
        rho_liquid_mol_m3=
            ok ?
            final.liquid.rho_mol_m3 :
            NaN,
        rho_vapor_mol_m3=
            ok ?
            final.vapor.rho_mol_m3 :
            NaN,
        converged=ok
    )
end

end