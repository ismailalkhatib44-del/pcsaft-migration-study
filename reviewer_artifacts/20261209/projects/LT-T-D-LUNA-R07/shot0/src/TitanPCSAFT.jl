module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_M3 = 1.0e-30
const ETA_MAX = 0.7400

const A0 = [
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
]
const A1 = [
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
]
const A2 = [
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
]
const B0 = [
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
]
const B1 = [
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
]
const B2 = [
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
]

function _vec(v, name)
    if v isa Number
        return [Float64(v)]
    end
    a = Float64.(collect(v))
    isempty(a) && error("$name must not be empty")
    return a
end

function _validate_common(x, m, sigma_A, epsilon_K, kij; molar_mass_g_mol=nothing)
    xx = _vec(x, "x")
    mm = _vec(m, "m")
    ss = _vec(sigma_A, "sigma_A")
    ee = _vec(epsilon_K, "epsilon_K")
    n = length(xx)

    n == 1 || n == 2 || error("only one- and two-component systems are supported")
    length(mm) == n || error("m and x must have the same length")
    length(ss) == n || error("sigma_A and x must have the same length")
    length(ee) == n || error("epsilon_K and x must have the same length")

    all(isfinite, xx) || error("x contains a non-finite value")
    all(isfinite, mm) || error("m contains a non-finite value")
    all(isfinite, ss) || error("sigma_A contains a non-finite value")
    all(isfinite, ee) || error("epsilon_K contains a non-finite value")

    all(xx .>= 0.0) || error("mole fractions must be nonnegative")
    abs(sum(xx) - 1.0) <= 1.0e-8 ||
        error("mole fractions must sum to one")
    all(mm .> 0.0) || error("segment numbers must be positive")
    all(ss .> 0.0) || error("segment diameters must be positive")
    all(ee .> 0.0) || error("segment energies must be positive")

    if kij isa Number
        n == 1 || error("kij must be an n-by-n matrix")
        K = reshape([Float64(kij)], 1, 1)
    else
        K = Float64.(kij)
        size(K) == (n, n) || error("kij must be an n-by-n matrix")
    end
    all(isfinite, K) || error("kij contains a non-finite value")
    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 || error("kij diagonal must be zero")
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                error("kij must be symmetric")
        end
    end

    mass = nothing
    if molar_mass_g_mol !== nothing
        mass = _vec(molar_mass_g_mol, "molar_mass_g_mol")
        length(mass) == n ||
            error("molar_mass_g_mol and x must have the same length")
        all(isfinite, mass) || error("molar masses contain a non-finite value")
        all(mass .> 0.0) || error("molar masses must be positive")
    end

    return (x=xx, m=mm, sigma=ss, epsilon=ee, kij=K, mass=mass)
end

function _phase_name(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        error("phase must be \"stable\", \"vapor\", or \"liquid\"")
    return p
end

function _model(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return nothing
    T > 0.0 || return nothing
    all(isfinite, x) || return nothing
    sum(x .* m) > 0.0 || return nothing

    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    cnum = rho / AVOGADRO * ANGSTROM3_M3

    moments = zeros(4)
    for q in 0:3
        moments[q + 1] = sum(x .* m .* d.^q)
    end

    zeta = (pi / 6.0) .* cnum .* moments
    eta = zeta[4]
    eta > 0.0 && eta < ETA_MAX || return nothing
    zeta[1] > 0.0 || return nothing

    z0, z1, z2, z3 = zeta
    om = 1.0 - z3

    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = zeros(n)
    rho_dgii = zeros(n)
    for i in 1:n
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                  q * 3.0 * z2 / om^2 +
                  q^2 * 2.0 * z2^2 / om^3
        rho_dgii[i] = z3 / om^2 +
                      q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                      q^2 * (4.0 * z2^2 / om^3 +
                             6.0 * z2^2 * z3 / om^4)
    end

    mbar = sum(x .* m)
    Zhc = mbar * Zhs
    for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) / gii[i] * rho_dgii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            ((1.0 - eta)^2 * (2.0 - eta)^2)
    C1 = 1.0 / c1den

    powers = eta .^ collect(0:6)
    ai = A0 .+ ((mbar - 1.0) / mbar) .* A1 .+
         ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* A2
    bi = B0 .+ ((mbar - 1.0) / mbar) .* B1 .+
         ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* B2

    I1 = sum(ai .* powers)
    I2 = sum(bi .* powers)
    dI1 = sum(ai .* (collect(0:6) .+ 1.0) .* powers)
    dI2 = sum(bi .* (collect(0:6) .+ 1.0) .* powers)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        wij = x[i] * x[j] * m[i] * m[j] * sij^3
        mix1 += wij * eij / T
        mix2 += wij * (eij / T)^2
    end

    Zdisp = -2.0 * pi * cnum * dI1 * mix1 -
            pi * cnum * mbar * (C1 * dI2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp
    isfinite(Z) || return nothing
    P = Z * rho * R * T

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * pi * cnum * I1 * mix1 -
            pi * cnum * mbar * C1 * I2 * mix2

    ared = ahc + adisp
    Ares = R * T * ared

    return (
        valid=true,
        P=P,
        rho=rho,
        eta=eta,
        Z=Z,
        ared=ared,
        Ares=Ares,
        d=d,
        gii=gii
    )
end

function _rho_from_eta(eta, x, m, sigma, epsilon, T)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    s3 = sum(x .* m .* d.^3)
    s3 > 0.0 || return NaN
    return (6.0 * eta / (pi * s3)) * AVOGADRO / ANGSTROM3_M3
end

function _pressure_eta(eta, T, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(eta, x, m, sigma, epsilon, T)
    isfinite(rho) || return NaN
    q = _model(T, rho, x, m, sigma, epsilon, kij)
    q === nothing && return NaN
    return q.P
end

function _bisect_eta(a, b, target, T, x, m, sigma, epsilon, kij)
    fa = _pressure_eta(a, T, x, m, sigma, epsilon, kij) - target
    fb = _pressure_eta(b, T, x, m, sigma, epsilon, kij) - target
    for _ in 1:100
        c = 0.5 * (a + b)
        fc = _pressure_eta(c, T, x, m, sigma, epsilon, kij) - target
        isfinite(fc) || return NaN
        abs(fc) / max(target, 1.0) < 1.0e-11 && return c
        if (fa <= 0.0 && fc >= 0.0) || (fa >= 0.0 && fc <= 0.0)
            b, fb = c, fc
        else
            a, fa = c, fc
        end
        abs(b - a) / max(c, 1.0e-12) < 1.0e-11 && return c
    end
    return 0.5 * (a + b)
end

function _density_root(T, P, x, m, sigma, epsilon, kij, phase)
    grid = collect(10.0 .^ range(-12.0, log10(0.05); length=120))
    append!(grid, collect(range(0.05, ETA_MAX; length=220))[2:end])

    roots = Float64[]
    ep = grid[1]
    fp = _pressure_eta(ep, T, x, m, sigma, epsilon, kij) - P

    for e in grid[2:end]
        f = _pressure_eta(e, T, x, m, sigma, epsilon, kij) - P
        if isfinite(fp) && isfinite(f)
            if abs(fp) / max(P, 1.0) < 1.0e-10
                push!(roots, ep)
            elseif (fp <= 0.0 && f >= 0.0) || (fp >= 0.0 && f <= 0.0)
                r = _bisect_eta(ep, e, P, T, x, m, sigma, epsilon, kij)
                isfinite(r) && push!(roots, r)
            end
        end
        ep, fp = e, f
    end

    if isfinite(fp) && abs(fp) / max(P, 1.0) < 1.0e-10
        push!(roots, ep)
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-7 * max(r, 1.0e-8)
            push!(unique_roots, r)
        end
    end

    candidates = Tuple{Float64,Any}[]
    for r in unique_roots
        rho = _rho_from_eta(r, x, m, sigma, epsilon, T)
        q = _model(T, rho, x, m, sigma, epsilon, kij)
        if q !== nothing && q.Z > 0.0
            push!(candidates, (r, q))
        end
    end
    isempty(candidates) && return nothing

    p = lowercase(String(phase))
    chosen = if p == "vapor"
        argmin(first.(candidates))
    elseif p == "liquid"
        argmax(first.(candidates))
    else
        gs = [
            q.Ares + R * T * (q.Z - 1.0 - log(q.Z))
            for (_, q) in candidates
        ]
        argmin(gs)
    end

    return candidates[chosen]
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, q)
    n = length(x)
    da = zeros(n)
    base = q.ared
    for k in 1:n
        h = 1.0e-6
        xp = copy(x)
        xp[k] += h
        qp = _model(T, rho, xp, m, sigma, epsilon, kij)
        if x[k] > h
            xm = copy(x)
            xm[k] -= h
            qm = _model(T, rho, xm, m, sigma, epsilon, kij)
            if qp === nothing || qm === nothing
                return nothing
            end
            da[k] = (qp.ared - qm.ared) / (2.0 * h)
        else
            qp === nothing && return nothing
            da[k] = (qp.ared - base) / h
        end
    end

    sumxda = sum(x .* da)
    mu = q.ared .+ (q.Z - 1.0) .+ da .- sumxda
    return mu .- log(q.Z)
end

function _state_failure(n)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

function _state_core(T, P, data, phase)
    n = length(data.x)
    root = _density_root(T, P, data.x, data.m, data.sigma,
                         data.epsilon, data.kij, phase)
    root === nothing && return _state_failure(n)

    eta, q = root
    rho = q.rho
    lp = _lnphi(T, rho, data.x, data.m, data.sigma, data.epsilon, data.kij, q)
    lp === nothing && return _state_failure(n)

    dt = 1.0e-4 * T
    qm = _model(T - dt, rho, data.x, data.m, data.sigma, data.epsilon, data.kij)
    qp = _model(T + dt, rho, data.x, data.m, data.sigma, data.epsilon, data.kij)
    if qm === nothing || qp === nothing
        return _state_failure(n)
    end

    dadt = (qp.ared - qm.ared) / (2.0 * dt)
    Hres = R * T * (-T * dadt + q.Z - 1.0)
    Ares = q.Ares

    # This is the fixed-density residual entropy convention represented
    # by the supplied reference values and Appendix A equations.
    Sres = (Hres - Ares) / T - R * (q.Z - 1.0)

    mass_density = if data.mass === nothing
        NaN
    else
        rho * sum(data.x .* (data.mass ./ 1000.0))
    end

    return (
        rho_mol_m3=rho,
        rho_kg_m3=mass_density,
        Z=q.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=exp.(lp),
        lnphi=lp,
        eta=eta,
        converged=true
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || error("temperature must be positive and finite")
    isfinite(P) && P > 0.0 || error("pressure must be positive and finite")

    data = _validate_common(x, m, sigma_A, epsilon_K, kij;
                            molar_mass_g_mol=molar_mass_g_mol)
    return _state_core(T, P, data, _phase_name(phase))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || error("temperature must be positive and finite")
    isfinite(rho) && rho > 0.0 ||
        error("molar density must be positive and finite")

    data = _validate_common(x, m, sigma_A, epsilon_K, kij)
    q = _model(T, rho, data.x, data.m, data.sigma, data.epsilon, data.kij)

    if q === nothing
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    return (
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=q.Ares,
        converged=true
    )
end

function _logistic(v)
    if v >= 0.0
        z = exp(-v)
        return 1.0 / (1.0 + z)
    else
        z = exp(v)
        return z / (1.0 + z)
    end
end

function _bubble_eval(u, v, T, xL, data)
    u > log(1.0e-3) && u < log(1.0e10) || return nothing
    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]

    liquid = _state_core(T, P, data, "liquid")
    vapor = _state_core(T, P, merge(data, (x=y,)), "vapor")
    liquid.converged && vapor.converged || return nothing

    F = [
        log(xL[1]) + liquid.lnphi[1] -
        log(y[1]) - vapor.lnphi[1],
        log(xL[2]) + liquid.lnphi[2] -
        log(y[2]) - vapor.lnphi[2]
    ]

    return (P=P, y=y, liquid=liquid, vapor=vapor, F=F)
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

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || error("temperature must be positive and finite")

    xL = if x_liquid isa Number
        q = Float64(x_liquid)
        [q, 1.0 - q]
    else
        Float64.(collect(x_liquid))
    end
    length(xL) == 2 || error("x_liquid must contain two components")
    all(isfinite, xL) || error("x_liquid contains a non-finite value")
    all(xL .> 0.0) || error("bubble-point liquid fractions must be positive")
    abs(sum(xL) - 1.0) <= 1.0e-8 ||
        error("x_liquid must sum to one")

    data = _validate_common(xL, m, sigma_A, epsilon_K, kij;
                            molar_mass_g_mol=molar_mass_g_mol)

    u = log(1.0e5)
    v = log(xL[1] / xL[2])

    current = _bubble_eval(u, v, T, xL, data)
    current === nothing && return _bubble_failure()

    for _ in 1:60
        f = current.F
        fnorm = sqrt(sum(abs2, f))
        if fnorm < 1.0e-8
            return (
                P_Pa=current.P,
                y_vapor=current.y,
                rho_liquid_mol_m3=current.liquid.rho_mol_m3,
                rho_vapor_mol_m3=current.vapor.rho_mol_m3,
                converged=true
            )
        end

        du = 1.0e-4
        dv = 1.0e-4
        pu = _bubble_eval(u + du, v, T, xL, data)
        mu = _bubble_eval(u - du, v, T, xL, data)
        pv = _bubble_eval(u, v + dv, T, xL, data)
        mv = _bubble_eval(u, v - dv, T, xL, data)

        pu === nothing && return _bubble_failure()
        mu === nothing && return _bubble_failure()
        pv === nothing && return _bubble_failure()
        mv === nothing && return _bubble_failure()

        j11 = (pu.F[1] - mu.F[1]) / (2.0 * du)
        j21 = (pu.F[2] - mu.F[2]) / (2.0 * du)
        j12 = (pv.F[1] - mv.F[1]) / (2.0 * dv)
        j22 = (pv.F[2] - mv.F[2]) / (2.0 * dv)

        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || return _bubble_failure()

        step_u = (-f[1] * j22 + j12 * f[2]) / det
        step_v = (j21 * f[1] - j11 * f[2]) / det

        scale = max(abs(step_u), abs(step_v))
        if scale > 2.0
            step_u *= 2.0 / scale
            step_v *= 2.0 / scale
        end

        accepted = false
        for ls in 0:12
            λ = 0.5^ls
            un = u + λ * step_u
            vn = v + λ * step_v
            trial = _bubble_eval(un, vn, T, xL, data)
            if trial !== nothing
                trial_norm = sqrt(sum(abs2, trial.F))
                if trial_norm < fnorm
                    u, v, current = un, vn, trial
                    accepted = true
                    break
                end
            end
        end

        accepted || return _bubble_failure()
    end

    return _bubble_failure()
end

end