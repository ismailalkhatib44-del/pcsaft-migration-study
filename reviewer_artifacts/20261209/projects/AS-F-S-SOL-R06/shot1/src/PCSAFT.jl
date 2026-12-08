module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_LIMIT = 0.74045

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

function _normalized(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    any(a .< 0.0) && throw(ArgumentError("$name must be nonnegative"))
    s = sum(a)
    s > 0.0 || throw(ArgumentError("$name must have a positive sum"))
    return a ./ s
end

function _prepare(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xv = _normalized(x, "composition")
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    length(mv) == n ||
        throw(DimensionMismatch("m and x must have equal lengths"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal lengths"))
    all(isfinite, mv) && all(mv .> 0.0) ||
        throw(ArgumentError("all segment numbers must be positive and finite"))
    all(isfinite, sv) && all(sv .> 0.0) ||
        throw(ArgumentError("all segment diameters must be positive and finite"))
    all(isfinite, ev) && all(ev .> 0.0) ||
        throw(ArgumentError("all epsilon/k values must be positive and finite"))

    K = Float64.(kij)
    ndims(K) == 2 || throw(DimensionMismatch("kij must be a matrix"))
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
    end

    return T, xv, mv, sv, ev, K
end

function _validate_molar_mass(molar_mass, n)
    M = Float64.(collect(molar_mass))
    length(M) == n ||
        throw(DimensionMismatch(
            "molar_mass_g_mol and x must have equal lengths"
        ))
    all(isfinite, M) && all(M .> 0.0) ||
        throw(ArgumentError(
            "all molar masses must be positive and finite"
        ))
    return M
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = A0 .+ f1 .* A1 .+ f2 .* A2
    b = B0 .+ f1 .* B1 .+ f2 .* B2
    return a, b
end

function _ares_z(T, rho_mol, x, m, sigma, epsilon, kij)
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return NaN, NaN, NaN
    end

    d = _diameters(T, sigma, epsilon)
    rho_num = rho_mol * N_A * 1.0e-30
    zeta = zeros(Float64, 4)
    for n in 0:3
        zeta[n + 1] = (pi / 6.0) * rho_num *
                      sum(x[i] * m[i] * d[i]^n for i in eachindex(x))
    end
    z0, z1, z2, z3 = zeta

    if !(isfinite(z3) && z3 > 0.0 && z3 < ETA_LIMIT)
        return NaN, NaN, z3
    end

    om = 1.0 - z3
    lnom = log1p(-z3)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * lnom
    ) / z0

    ncomp = length(x)
    gii = zeros(Float64, ncomp)
    rhodg = zeros(Float64, ncomp)

    for i in 1:ncomp
        q = 0.5 * d[i]
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                   q * (
                       3.0 * z2 / om^2 +
                       6.0 * z2 * z3 / om^3
                   ) +
                   q^2 * (
                       4.0 * z2^2 / om^3 +
                       6.0 * z2^2 * z3 / om^4
                   )
    end

    mbar = sum(x .* m)
    ahc = mbar * ahs -
          sum(
              x[i] * (m[i] - 1.0) * log(gii[i])
              for i in 1:ncomp
          )

    zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - z3) / (z0 * om^3)

    zhc = mbar * zhs -
          sum(
              x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
              for i in 1:ncomp
          )

    avec, bvec = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    D1 = 0.0
    D2 = 0.0

    for j in 0:6
        ep = z3^j
        I1 += avec[j + 1] * ep
        I2 += bvec[j + 1] * ep
        D1 += avec[j + 1] * (j + 1.0) * ep
        D2 += bvec[j + 1] * (j + 1.0) * ep
    end

    f = 1.0 +
        mbar * (8.0 * z3 - 2.0 * z3^2) / om^4 +
        (1.0 - mbar) *
        (
            20.0 * z3 -
            27.0 * z3^2 +
            12.0 * z3^3 -
            2.0 * z3^4
        ) / ((1.0 - z3) * (2.0 - z3))^2

    C1 = 1.0 / f
    C2 = -C1^2 * (
        mbar *
        (-4.0 * z3^2 + 20.0 * z3 + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * z3^3 +
            12.0 * z3^2 -
            48.0 * z3 +
            40.0
        ) / ((1.0 - z3) * (2.0 - z3))^3
    )

    mix1 = 0.0
    mix2 = 0.0

    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) *
                    (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        eT = epsilonij / T
        mix1 += w * eT
        mix2 += w * eT^2
    end

    adisp = -2.0 * pi * rho_num * I1 * mix1 -
            pi * rho_num * mbar * C1 * I2 * mix2

    zdisp = -2.0 * pi * rho_num * D1 * mix1 -
            pi * rho_num * mbar *
            (C1 * D2 + C2 * z3 * I2) * mix2

    return ahc + adisp, 1.0 + zhc + zdisp, z3
end

@inline function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    q = sum(x .* m .* d.^3)
    rho_num = 6.0 * eta / (pi * q)
    return rho_num * 1.0e30 / N_A
end

@inline function _pressure_at_eta(
    T, eta, x, m, sigma, epsilon, kij
)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    _, Z, _ = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z
end

function _bisect_eta(
    T, P, lo, hi, x, m, sigma, epsilon, kij
)
    flo = _pressure_at_eta(
        T, lo, x, m, sigma, epsilon, kij
    ) - P

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(
            T, mid, x, m, sigma, epsilon, kij
        ) - P

        if !isfinite(fm)
            hi = mid
            continue
        end

        if abs(fm) <= max(1.0e-7, 1.0e-11 * P) ||
           hi - lo <= 2.0e-13 * max(mid, 1.0e-8)
            return mid
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end

    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    etas = Float64[]
    append!(
        etas,
        10.0 .^ collect(range(-12.0, -3.0, length=120))
    )
    append!(
        etas,
        collect(range(
            0.001,
            ETA_LIMIT - 1.0e-6,
            length=520
        ))
    )

    roots_eta = Float64[]
    previous_eta = etas[1]
    previous_f = _pressure_at_eta(
        T, previous_eta, x, m, sigma, epsilon, kij
    ) - P

    for eta in Iterators.drop(etas, 1)
        f = _pressure_at_eta(
            T, eta, x, m, sigma, epsilon, kij
        ) - P

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots_eta, eta)
            elseif signbit(previous_f) != signbit(f)
                r = _bisect_eta(
                    T, P, previous_eta, eta,
                    x, m, sigma, epsilon, kij
                )
                if isempty(roots_eta) ||
                   abs(r - roots_eta[end]) >
                   1.0e-8 * max(r, 1.0e-6)
                    push!(roots_eta, r)
                end
            end
        end

        previous_eta = eta
        previous_f = f
    end

    return [
        _rho_from_eta(T, eta, x, m, sigma, epsilon)
        for eta in roots_eta
    ]
end

function _temperature_derivative(
    T, rho, x, m, sigma, epsilon, kij
)
    h = min(0.1 * T, max(1.0e-3, 1.0e-4 * T))
    f1 = _ares_z(
        T - 2.0 * h, rho, x, m, sigma, epsilon, kij
    )[1]
    f2 = _ares_z(
        T - h, rho, x, m, sigma, epsilon, kij
    )[1]
    f3 = _ares_z(
        T + h, rho, x, m, sigma, epsilon, kij
    )[1]
    f4 = _ares_z(
        T + 2.0 * h, rho, x, m, sigma, epsilon, kij
    )[1]

    return (
        f1 - 8.0 * f2 + 8.0 * f3 - f4
    ) / (12.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    a, Z, _ = _ares_z(
        T, rho, x, m, sigma, epsilon, kij
    )
    ncomp = length(x)

    if !(isfinite(a) && isfinite(Z) && Z > 0.0)
        return fill(NaN, ncomp)
    end

    if ncomp == 1
        return [a + Z - 1.0 - log(Z)]
    end

    V = 1.0 / rho
    n0 = copy(x)

    function total_residual(nvec)
        nt = sum(nvec)
        nt > 0.0 || return NaN
        xx = nvec ./ nt
        rr = nt / V
        ar = _ares_z(
            T, rr, xx, m, sigma, epsilon, kij
        )[1]
        return nt * ar
    end

    f0 = total_residual(n0)
    mu = zeros(Float64, ncomp)
    h = 2.0e-5

    for i in 1:ncomp
        if n0[i] > 2.1 * h
            nm2 = copy(n0)
            nm2[i] -= 2.0 * h
            nm1 = copy(n0)
            nm1[i] -= h
            np1 = copy(n0)
            np1[i] += h
            np2 = copy(n0)
            np2[i] += 2.0 * h

            mu[i] = (
                total_residual(nm2) -
                8.0 * total_residual(nm1) +
                8.0 * total_residual(np1) -
                total_residual(np2)
            ) / (12.0 * h)
        else
            n1 = copy(n0)
            n1[i] += h
            n2 = copy(n0)
            n2[i] += 2.0 * h
            n3 = copy(n0)
            n3[i] += 3.0 * h
            n4 = copy(n0)
            n4[i] += 4.0 * h

            mu[i] = (
                -25.0 * f0 +
                48.0 * total_residual(n1) -
                36.0 * total_residual(n2) +
                16.0 * total_residual(n3) -
                3.0 * total_residual(n4)
            ) / (12.0 * h)
        end
    end

    return mu .- log(Z)
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, K = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    rho = Float64(rho_mol_m3)

    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "molar density must be positive and finite"
        ))

    a, Z, eta = _ares_z(
        T, rho, xv, mv, sv, ev, K
    )
    ok = isfinite(a) &&
         isfinite(Z) &&
         isfinite(eta) &&
         eta < ETA_LIMIT

    return (
        P_Pa = ok ? rho * R * T * Z : NaN,
        Z = ok ? Z : NaN,
        Ares_J_mol = ok ? a * R * T : NaN,
        converged = ok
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
    T, xv, mv, sv, ev, K = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    M = _validate_molar_mass(
        molar_mass_g_mol, length(xv)
    )
    P = Float64(P_Pa)

    isfinite(P) && P > 0.0 ||
        throw(ArgumentError(
            "pressure must be positive and finite"
        ))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    roots = _density_roots(
        T, P, xv, mv, sv, ev, K
    )

    if isempty(roots)
        nanvec = fill(NaN, length(xv))
        return (
            rho_mol_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            phi = nanvec,
            lnphi = nanvec,
            converged = false
        )
    end

    rho = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        scores = Float64[]
        for r in roots
            ar, zr, _ = _ares_z(
                T, r, xv, mv, sv, ev, K
            )
            push!(
                scores,
                log(r) + ar + zr - 1.0
            )
        end
        roots[argmin(scores)]
    end

    a, Z, _ = _ares_z(
        T, rho, xv, mv, sv, ev, K
    )
    da_dT = _temperature_derivative(
        T, rho, xv, mv, sv, ev, K
    )
    lnphi = _lnphi(
        T, rho, xv, mv, sv, ev, K
    )
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    Ares = R * T * a
    Hres = R * T * (
        -T * da_dT + Z - 1.0
    )
    Sres = R * (
        -T * da_dT - a
    )
    mass_density = rho * sum(xv .* M) * 1.0e-3

    ok = isfinite(a) &&
         isfinite(Z) &&
         Z > 0.0 &&
         isfinite(da_dT) &&
         all(isfinite, lnphi)

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = mass_density,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        phi = phi,
        lnphi = lnphi,
        converged = ok
    )
end

function _phase_state(
    T, P, x, m, sigma, epsilon, kij, liquid
)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    isempty(roots) && return nothing

    rho = liquid ? last(roots) : first(roots)
    a, Z, _ = _ares_z(
        T, rho, x, m, sigma, epsilon, kij
    )

    if !(isfinite(a) && isfinite(Z) && Z > 0.0)
        return nothing
    end

    lp = _lnphi(
        T, rho, x, m, sigma, epsilon, kij
    )
    all(isfinite, lp) || return nothing

    return (rho=rho, lnphi=lp)
end

function _pure_fugacity_difference(
    T, P, m, sigma, epsilon
)
    x = [1.0]
    mm = [m]
    ss = [sigma]
    ee = [epsilon]
    K = reshape([0.0], 1, 1)

    roots = _density_roots(
        T, P, x, mm, ss, ee, K
    )
    length(roots) >= 2 || return NaN
    roots[end] > 1.01 * roots[1] || return NaN

    av, Zv, _ = _ares_z(
        T, roots[1], x, mm, ss, ee, K
    )
    al, Zl, _ = _ares_z(
        T, roots[end], x, mm, ss, ee, K
    )

    Zv > 0.0 && Zl > 0.0 || return NaN

    lnv = av + Zv - 1.0 - log(Zv)
    lnl = al + Zl - 1.0 - log(Zl)
    return lnl - lnv
end

function _pure_saturation(T, m, sigma, epsilon)
    lastP = NaN
    lastF = NaN

    for logP in range(
        log(1.0), log(1.0e9), length=58
    )
        P = exp(logP)
        f = _pure_fugacity_difference(
            T, P, m, sigma, epsilon
        )

        if isfinite(f)
            if isfinite(lastF) &&
               signbit(f) != signbit(lastF)
                lo = log(lastP)
                hi = log(P)
                flo = lastF

                for _ in 1:65
                    mid = 0.5 * (lo + hi)
                    pmid = exp(mid)
                    fm = _pure_fugacity_difference(
                        T, pmid, m, sigma, epsilon
                    )

                    if !isfinite(fm)
                        lo = mid
                        continue
                    end

                    if abs(fm) < 2.0e-10
                        return pmid
                    end

                    if signbit(flo) == signbit(fm)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                end

                return exp(0.5 * (lo + hi))
            end

            lastP = P
            lastF = f
        end
    end

    return NaN
end

function _bubble_at_pressure(
    T, P, x, y0, m, sigma, epsilon, kij
)
    liquid = _phase_state(
        T, P, x, m, sigma, epsilon, kij, true
    )
    liquid === nothing && return nothing

    y = copy(y0)
    y ./= sum(y)
    residual = NaN
    vapor = nothing

    for _ in 1:50
        vapor = _phase_state(
            T, P, y, m, sigma, epsilon, kij, false
        )
        vapor === nothing && return nothing

        lnK = clamp.(
            liquid.lnphi .- vapor.lnphi,
            -60.0,
            60.0
        )
        w = x .* exp.(lnK)
        S = sum(w)
        isfinite(S) && S > 0.0 || return nothing

        ynew = w ./ S
        residual = log(S)
        delta = maximum(abs.(ynew .- y))

        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)

        if delta < 2.0e-10
            y .= ynew
            vapor = _phase_state(
                T, P, y, m, sigma, epsilon, kij, false
            )
            vapor === nothing && return nothing

            lnK = clamp.(
                liquid.lnphi .- vapor.lnphi,
                -60.0,
                60.0
            )
            residual = log(
                sum(x .* exp.(lnK))
            )
            break
        end
    end

    vapor === nothing && return nothing
    liquid.rho > 1.001 * vapor.rho || return nothing

    return (
        residual=residual,
        y=y,
        rho_liquid=liquid.rho,
        rho_vapor=vapor.rho
    )
end

function _bubble_success(P, result)
    return (
        P_Pa = P,
        y_vapor = result.y ./ sum(result.y),
        rho_liquid_mol_m3 = result.rho_liquid,
        rho_vapor_mol_m3 = result.rho_vapor,
        converged = true
    )
end

function _bubble_failure(y)
    yn = copy(y)
    s = sum(yn)

    if !(isfinite(s) && s > 0.0)
        yn .= 1.0 / length(yn)
    else
        yn ./= s
    end

    return (
        P_Pa = NaN,
        y_vapor = yn,
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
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
    T, x, mv, sv, ev, K = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    _validate_molar_mass(molar_mass_g_mol, 2)

    pstar = zeros(Float64, 2)
    for i in 1:2
        ps = _pure_saturation(
            T, mv[i], sv[i], ev[i]
        )
        if isfinite(ps)
            pstar[i] = ps
        else
            scale = clamp(
                1.0 - T / (1.5 * ev[i]),
                -2.0,
                2.0
            )
            pstar[i] = 1.0e8 * exp(scale)
        end
    end

    P = clamp(sum(x .* pstar), 1.0, 1.0e10)
    y = x .* pstar
    y ./= sum(y)
    best_y = copy(y)

    for _ in 1:70
        result = _bubble_at_pressure(
            T, P, x, y, mv, sv, ev, K
        )

        if result === nothing
            P *= 0.65
            P = clamp(P, 1.0, 1.0e10)
            continue
        end

        best_y .= result.y

        if abs(result.residual) < 2.0e-8
            return _bubble_success(P, result)
        end

        y .= result.y
        step = clamp(
            0.75 * result.residual,
            -0.8,
            0.8
        )
        P = clamp(P * exp(step), 1.0, 1.0e10)
    end

    initial_y = x .* pstar
    initial_y ./= sum(initial_y)
    previous_P = NaN
    previous_r = NaN
    previous_result = nothing

    for logP in range(
        log(1.0), log(1.0e10), length=65
    )
        trialP = exp(logP)
        result = _bubble_at_pressure(
            T, trialP, x, initial_y,
            mv, sv, ev, K
        )
        result === nothing && continue

        r = result.residual

        if isfinite(previous_r) &&
           signbit(r) != signbit(previous_r)
            lo = log(previous_P)
            hi = log(trialP)
            flo = previous_r
            ymid = copy(result.y)
            final_result = result
            final_P = trialP

            for _ in 1:70
                mid = 0.5 * (lo + hi)
                pmid = exp(mid)
                midresult = _bubble_at_pressure(
                    T, pmid, x, ymid,
                    mv, sv, ev, K
                )

                if midresult === nothing
                    lo = mid
                    continue
                end

                ymid .= midresult.y
                fm = midresult.residual
                final_result = midresult
                final_P = pmid

                if abs(fm) < 2.0e-8
                    return _bubble_success(
                        pmid, midresult
                    )
                end

                if signbit(flo) == signbit(fm)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end

            if abs(final_result.residual) < 1.0e-6
                return _bubble_success(
                    final_P, final_result
                )
            end
        end

        previous_P = trialP
        previous_r = r
        previous_result = result
        initial_y .= result.y
    end

    if previous_result !== nothing
        best_y .= previous_result.y
    end

    return _bubble_failure(best_y)
end

end