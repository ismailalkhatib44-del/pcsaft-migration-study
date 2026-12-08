module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74048

const ACOEFF = [
      0.9105631445    -0.3084016918   -0.0906148351;
      0.6361281449     0.1860531159    0.4527842806;
      2.6861347891    -2.5030047259    0.5962700728;
    -26.547362491     21.419793629    -1.7241829131;
     97.759208784    -65.255885330    -4.1302112531;
   -159.59154087      83.318680481    13.776631870;
     91.297774084    -33.746922930    -8.6728470368
]

const BCOEFF = [
      0.7240946941    -0.5755498075     0.0976883116;
      2.2382791861     0.6995095521    -0.2557574982;
     -4.0025849485     3.8925673390    -9.1558561530;
    -21.003576815    -17.215471648     20.642075974;
     26.855641363    192.67226447     -38.804430052;
    206.55133841    -161.82646165      93.626774077;
   -355.60235612    -165.20769346     -29.666905585
]

const ETA_GRID = vcat(
    exp.(collect(range(log(1.0e-12), log(2.0e-2), length=100))),
    collect(range(2.0e-2, ETA_MAX, length=300))[2:end]
)

function _prepare_inputs(T, x, m, sigma_A, epsilon_K, kij; molar_mass=nothing)
    T0 = Float64(T)
    isfinite(T0) && T0 > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    n = length(xx)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xx) && all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx

    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive and finite"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive and finite"))
    all(isfinite, ee) && all(v -> v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K values must be positive and finite"))

    K = Float64.(kij)
    ndims(K) == 2 && size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-13, rtol=1.0e-13) ||
                throw(ArgumentError("kij must be symmetric"))
            1.0 - K[i, j] > 0.0 ||
                throw(ArgumentError("each unlike interaction factor 1-kij must be positive"))
        end
    end

    if molar_mass !== nothing
        mw = Float64.(collect(molar_mass))
        length(mw) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
        all(isfinite, mw) && all(v -> v > 0.0, mw) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    return T0, xx, mm, ss, ee, K
end

function _diameters(T, sigma, epsilon)
    return [sigma[i] * (one(T) - 0.12 * exp(-3.0 * epsilon[i] / T))
            for i in eachindex(sigma)]
end

function _eta_value(T, rho_mol_m3, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol_m3 * N_A / ANGSTROM3_PER_M3
    return (pi / 6.0) * rho_number *
           sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
end

function _quantities(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol_m3 * N_A / ANGSTROM3_PER_M3

    xi0 = (pi / 6.0) * rho_number * sum(x[i] * m[i] for i in 1:n)
    xi1 = (pi / 6.0) * rho_number * sum(x[i] * m[i] * d[i] for i in 1:n)
    xi2 = (pi / 6.0) * rho_number * sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    xi3 = (pi / 6.0) * rho_number * sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    eta = xi3
    mbar = sum(x[i] * m[i] for i in 1:n)

    ometa = one(eta) - eta
    ahs = (
        3.0 * xi1 * xi2 / ometa +
        xi2^3 / (xi3 * ometa^2) +
        (xi2^3 / xi3^2 - xi0) * log(ometa)
    ) / xi0

    gii = [
        begin
            h = d[i] / 2.0
            one(eta) / ometa +
            h * 3.0 * xi2 / ometa^2 +
            h^2 * 2.0 * xi2^2 / ometa^3
        end for i in 1:n
    ]

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    f1 = (mbar - one(mbar)) / mbar
    f2 = (mbar - one(mbar)) * (mbar - 2.0) / mbar^2
    avec = [ACOEFF[j, 1] + f1 * ACOEFF[j, 2] + f2 * ACOEFF[j, 3]
            for j in 1:7]
    bvec = [BCOEFF[j, 1] + f1 * BCOEFF[j, 2] + f2 * BCOEFF[j, 3]
            for j in 1:7]

    I1 = zero(eta + mbar)
    I2 = zero(eta + mbar)
    for j in 0:6
        I1 += avec[j + 1] * eta^j
        I2 += bvec[j + 1] * eta^j
    end

    cden = one(eta) +
           mbar * (8.0 * eta - 2.0 * eta^2) / ometa^4 +
           (one(mbar) - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((one(eta) - eta) * (2.0 - eta))^2
    C1 = one(cden) / cden

    mix1 = zero(mbar / T)
    mix2 = zero(mbar / T)
    for i in 1:n, j in 1:n
        sigma_ij = (sigma[i] + sigma[j]) / 2.0
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        reduced_epsilon = epsilon_ij / T
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        mix1 += weight * reduced_epsilon
        mix2 += weight * reduced_epsilon^2
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    return (
        d=d,
        rho_number=rho_number,
        xi=(xi0, xi1, xi2, xi3),
        eta=eta,
        mbar=mbar,
        ahs=ahs,
        gii=gii,
        ahc=ahc,
        avec=avec,
        bvec=bvec,
        I1=I1,
        I2=I2,
        C1=C1,
        mix1=mix1,
        mix2=mix2,
        adisp=adisp,
        ares=ares
    )
end

_ares_raw(T, rho, x, m, sigma, epsilon, kij) =
    _quantities(T, rho, x, m, sigma, epsilon, kij).ares

function _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    q = _quantities(T, rho, x, m, sigma, epsilon, kij)
    xi0, xi1, xi2, eta = q.xi
    ometa = 1.0 - eta

    Zhs = eta / ometa +
          3.0 * xi1 * xi2 / (xi0 * ometa^2) +
          xi2^3 * (3.0 - eta) / (xi0 * ometa^3)

    chain_sum = zero(Zhs)
    for i in eachindex(x)
        h = q.d[i] / 2.0
        rho_dg = eta / ometa^2 +
                 h * (3.0 * xi2 / ometa^2 +
                      6.0 * xi2 * eta / ometa^3) +
                 h^2 * (4.0 * xi2^2 / ometa^3 +
                        6.0 * xi2^2 * eta / ometa^4)
        chain_sum += x[i] * (m[i] - 1.0) * rho_dg / q.gii[i]
    end
    Zhc = q.mbar * Zhs - chain_sum

    detaI1 = sum(q.avec[j + 1] * (j + 1.0) * eta^j for j in 0:6)
    detaI2 = sum(q.bvec[j + 1] * (j + 1.0) * eta^j for j in 0:6)

    C2 = -q.C1^2 * (
        q.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / ometa^5 +
        (1.0 - q.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    Zdisp = -2.0 * pi * q.rho_number * detaI1 * q.mix1 -
            pi * q.rho_number * q.mbar *
            (q.C1 * detaI2 + C2 * eta * q.I2) * q.mix2

    Z = 1.0 + Zhc + Zdisp
    P = rho * R * T * Z
    return P, Z, q.ares, eta
end

function _pressure_failure()
    return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, K =
        _prepare_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    eta = _eta_value(T, rho, xx, mm, ss, ee)
    if !(isfinite(eta) && 0.0 < eta < ETA_MAX)
        return _pressure_failure()
    end

    P, Z, ares, _ = _pressure_core(T, rho, xx, mm, ss, ee, K)
    if !all(isfinite, (P, Z, ares))
        return _pressure_failure()
    end

    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=R * T * ares,
        converged=true
    )
end

function _bisect_root(f, a, b, fa, fb, target_pressure)
    left, right = a, b
    fleft, fright = fa, fb
    for _ in 1:120
        mid = (left + right) / 2.0
        fm = f(mid)
        if !isfinite(fm)
            return NaN
        end
        if abs(fm) <= max(1.0e-4, 1.0e-11 * target_pressure) ||
           abs(right - left) <= 2.0e-13 * max(mid, 1.0e-12)
            return mid
        end
        if signbit(fleft) != signbit(fm)
            right, fright = mid, fm
        else
            left, fleft = mid, fm
        end
    end
    return (left + right) / 2.0
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij; mode=:all)
    d = _diameters(T, sigma, epsilon)
    volume_sum = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    rho_scale = 6.0 * ANGSTROM3_PER_M3 / (pi * N_A * volume_sum)

    f = eta -> begin
        rho = eta * rho_scale
        P, _, _, _ = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
        P - Ptarget
    end

    roots_eta = Float64[]

    if mode == :vapor
        fa = f(ETA_GRID[1])
        for k in 1:(length(ETA_GRID) - 1)
            a, b = ETA_GRID[k], ETA_GRID[k + 1]
            fb = f(b)
            if isfinite(fa) && isfinite(fb)
                if fa == 0.0
                    push!(roots_eta, a)
                    break
                elseif signbit(fa) != signbit(fb)
                    root = _bisect_root(f, a, b, fa, fb, Ptarget)
                    isfinite(root) && push!(roots_eta, root)
                    break
                end
            end
            fa = fb
        end
    elseif mode == :liquid
        fb = f(ETA_GRID[end])
        for k in (length(ETA_GRID) - 1):-1:1
            a, b = ETA_GRID[k], ETA_GRID[k + 1]
            fa = f(a)
            if isfinite(fa) && isfinite(fb)
                if fb == 0.0
                    push!(roots_eta, b)
                    break
                elseif signbit(fa) != signbit(fb)
                    root = _bisect_root(f, a, b, fa, fb, Ptarget)
                    isfinite(root) && push!(roots_eta, root)
                    break
                end
            end
            fb = fa
        end
    else
        values = [f(eta) for eta in ETA_GRID]
        for k in 1:(length(ETA_GRID) - 1)
            a, b = ETA_GRID[k], ETA_GRID[k + 1]
            fa, fb = values[k], values[k + 1]
            if !(isfinite(fa) && isfinite(fb))
                continue
            end
            if fa == 0.0
                push!(roots_eta, a)
            elseif signbit(fa) != signbit(fb)
                root = _bisect_root(f, a, b, fa, fb, Ptarget)
                isfinite(root) && push!(roots_eta, root)
            end
        end
        values[end] == 0.0 && push!(roots_eta, ETA_GRID[end])
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) > 1.0e-8 * max(eta, 1.0e-10)
            push!(unique_eta, eta)
        end
    end
    return unique_eta .* rho_scale
end

function _state_failure(n)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        converged=false
    )
end

function _residual_gibbs_score(T, rho, x, m, sigma, epsilon, kij)
    _, Z, ares, _ = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    return Z > 0.0 ? ares + Z - 1.0 - log(Z) : Inf
end

function _evaluate_prepared(T, P, x, m, sigma, epsilon, kij, phase)
    n = length(x)
    mode = phase == "stable" ? :all :
           phase == "vapor" ? :vapor : :liquid
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij; mode=mode)
    isempty(roots) && return _state_failure(n)

    rho = if phase == "stable"
        scores = [_residual_gibbs_score(T, r, x, m, sigma, epsilon, kij)
                  for r in roots]
        roots[argmin(scores)]
    elseif phase == "vapor"
        first(roots)
    else
        last(roots)
    end

    _, Z, ares, _ = _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(Z) && Z > 0.0 && isfinite(ares))
        return _state_failure(n)
    end

    derivative_step = 1.0e-20
    dadt = imag(_ares_raw(
        complex(T, derivative_step), rho, x, m, sigma, epsilon, kij
    )) / derivative_step

    partials = zeros(Float64, n)
    for i in 1:n
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, derivative_step)
        partials[i] = imag(_ares_raw(
            T, rho, xc, m, sigma, epsilon, kij
        )) / derivative_step
    end

    weighted_partial = sum(x[i] * partials[i] for i in 1:n)
    lnphi = [
        ares + (Z - 1.0) + partials[i] - weighted_partial - log(Z)
        for i in 1:n
    ]

    Ares = R * T * ares
    Hres = R * T * (-T * dadt + Z - 1.0)

    # Fixed-(T,V) residual entropy. This is the convention used by the
    # supplied public reference rows. Add R*log(Z) to convert to the
    # pressure-coordinate residual entropy discussed in eq. A.48.
    Sres = -R * (ares + T * dadt)

    if !all(isfinite, (rho, Z, Ares, Hres, Sres)) || !all(isfinite, lnphi)
        return _state_failure(n)
    end

    return (
        rho_mol_m3=rho,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        converged=true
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
    T, xx, mm, ss, ee, K = _prepare_inputs(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    return _evaluate_prepared(T, P, xx, mm, ss, ee, K, phase_name)
end

function _logsumexp(values)
    vmax = maximum(values)
    isfinite(vmax) || return -Inf
    return vmax + log(sum(exp(v - vmax) for v in values))
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, y_initial)
    liquid = _evaluate_prepared(T, P, x, m, sigma, epsilon, kij, "liquid")
    if !liquid.converged
        return (ok=false, residual=NaN, y=copy(x), rhoL=NaN, rhoV=NaN)
    end

    y = max.(Float64.(y_initial), 0.0)
    sy = sum(y)
    y = sy > 0.0 ? y ./ sy : copy(x)
    last_vapor_density = NaN

    for _ in 1:60
        vapor = _evaluate_prepared(T, P, y, m, sigma, epsilon, kij, "vapor")
        if !vapor.converged
            return (ok=false, residual=NaN, y=y,
                    rhoL=liquid.rho_mol_m3, rhoV=NaN)
        end
        last_vapor_density = vapor.rho_mol_m3

        logweights = [
            x[i] > 0.0 ?
            log(x[i]) + liquid.lnphi[i] - vapor.lnphi[i] :
            -Inf
            for i in eachindex(x)
        ]
        logsum = _logsumexp(logweights)
        isfinite(logsum) ||
            return (ok=false, residual=NaN, y=y,
                    rhoL=liquid.rho_mol_m3, rhoV=last_vapor_density)

        target = exp.(logweights .- logsum)
        target ./= sum(target)
        error = maximum(abs.(target .- y))

        if error < 2.0e-10
            return (
                ok=true,
                residual=logsum,
                y=target,
                rhoL=liquid.rho_mol_m3,
                rhoV=last_vapor_density
            )
        end

        y .= 0.65 .* target .+ 0.35 .* y
        y ./= sum(y)
    end

    return (
        ok=false,
        residual=NaN,
        y=y,
        rhoL=liquid.rho_mol_m3,
        rhoV=last_vapor_density
    )
end

_distinct_phases(result) =
    result.ok && isfinite(result.rhoL) && isfinite(result.rhoV) &&
    result.rhoL > result.rhoV * (1.0 + 1.0e-4)

function _bubble_failure(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _bubble_success(P, result)
    return (
        P_Pa=P,
        y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.rhoL,
        rho_vapor_mol_m3=result.rhoV,
        converged=true
    )
end

function _refine_bubble(
    T, x, m, sigma, epsilon, kij,
    pa, ra, pb, rb
)
    for _ in 1:80
        pm = sqrt(pa * pb)
        yguess = (ra.y .+ rb.y) ./ 2.0
        yguess ./= sum(yguess)
        rm = _bubble_residual(T, pm, x, m, sigma, epsilon, kij, yguess)

        if !_distinct_phases(rm)
            rm = _bubble_residual(T, pm, x, m, sigma, epsilon, kij, ra.y)
        end
        _distinct_phases(rm) || return _bubble_failure(x)

        if abs(rm.residual) < 2.0e-9 ||
           abs(log(pb / pa)) < 2.0e-10
            return _bubble_success(pm, rm)
        end

        if signbit(ra.residual) != signbit(rm.residual)
            pb, rb = pm, rm
        else
            pa, ra = pm, rm
        end
    end

    if abs(ra.residual) <= abs(rb.residual)
        return _bubble_success(pa, ra)
    else
        return _bubble_success(pb, rb)
    end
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
    T, x, mm, ss, ee, K = _prepare_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass=molar_mass_g_mol
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    pressure_grid = 10.0 .^ collect(range(-2.0, 10.0, length=73))
    previous_P = NaN
    previous_result = nothing
    yguess = copy(x)

    for P in pressure_grid
        result = _bubble_residual(T, P, x, mm, ss, ee, K, yguess)
        if !_distinct_phases(result)
            continue
        end

        yguess = result.y
        if abs(result.residual) < 2.0e-8
            return _bubble_success(P, result)
        end

        if previous_result !== nothing &&
           signbit(previous_result.residual) != signbit(result.residual)
            return _refine_bubble(
                T, x, mm, ss, ee, K,
                previous_P, previous_result, P, result
            )
        end

        previous_P = P
        previous_result = result
    end

    return _bubble_failure(x)
end

end