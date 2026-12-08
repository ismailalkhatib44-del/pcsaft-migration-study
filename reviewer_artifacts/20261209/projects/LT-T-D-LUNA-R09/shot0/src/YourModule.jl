module YourModule

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.0221413e23
const ANGSTROM3_PER_M3 = 1.0e30

const ACOEF = [
     0.9105631445  -0.3084016918  -0.0906148351;
     0.6361281449   0.1860531159   0.4527842806;
     2.6861347891  -2.5030047259   0.5962700728;
   -26.547362491   21.419793629   -1.7241829131;
    97.759208784  -65.255885330   -4.1302112531;
  -159.59154087    83.318680481   13.776631870;
    91.297774084  -33.746922930   -8.6728470368
]

const BCOEF = [
     0.7240946941  -0.5755498075    0.0976883116;
     2.2382791861   0.6995095521   -0.2557574982;
    -4.0025849485   3.8925673390   -9.1558561530;
   -21.003576815  -17.215471648   20.642075974;
    26.855641363  192.67226447   -38.804430052;
   206.55133841  -161.82646165   93.626774077;
  -355.60235612  -165.20769346  -29.666905585
]

function _vector(value, label)
    if value isa Number
        return [Float64(value)]
    end
    result = Float64.(collect(value))
    isempty(result) && throw(ArgumentError("$label must not be empty"))
    return result
end

function _prepare(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    temperature = Float64(T)
    isfinite(temperature) && temperature > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)

    length(mm) == n || throw(ArgumentError("m must have the same length as x"))
    length(ss) == n || throw(ArgumentError("sigma_A must have the same length as x"))
    length(ee) == n || throw(ArgumentError("epsilon_K must have the same length as x"))

    all(isfinite, xx) || throw(ArgumentError("x must contain finite values"))
    all(v -> v >= 0.0, xx) || throw(ArgumentError("x must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 || throw(ArgumentError("x must have a positive sum"))
    xx ./= sx

    all(isfinite, mm) && all(>(0.0), mm) ||
        throw(ArgumentError("m must contain finite positive values"))
    all(isfinite, ss) && all(>(0.0), ss) ||
        throw(ArgumentError("sigma_A must contain finite positive values"))
    all(isfinite, ee) && all(>(0.0), ee) ||
        throw(ArgumentError("epsilon_K must contain finite positive values"))

    K = if kij isa Number
        reshape([Float64(kij)], 1, 1)
    elseif ndims(kij) == 2
        Matrix{Float64}(kij)
    else
        throw(ArgumentError("kij must be a square matrix"))
    end

    size(K) == (n, n) || throw(ArgumentError("kij must have dimensions length(x) × length(x)"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; rtol=1.0e-10, atol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            1.0 - K[i, j] > 0.0 ||
                throw(ArgumentError("kij produces a nonpositive unlike-segment energy"))
        end
    end

    mw = nothing
    if molar_mass !== nothing
        mw = _vector(molar_mass, "molar_mass_g_mol")
        length(mw) == n ||
            throw(ArgumentError("molar_mass_g_mol must have the same length as x"))
        all(isfinite, mw) && all(>(0.0), mw) ||
            throw(ArgumentError("molar_mass_g_mol must contain finite positive values"))
    end

    return (
        T=temperature,
        x=xx,
        m=mm,
        sigma=ss,
        epsilon=ee,
        kij=K,
        molar_mass=mw
    )
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _rho_from_eta(eta, x, m, sigma, epsilon, T)
    d = _diameters(T, sigma, epsilon)
    segment_volume = sum(x .* m .* d.^3)
    return (6.0 * eta / pi / segment_volume) * ANGSTROM3_PER_M3 / N_A
end

function _core(T, rho, x, m, sigma, epsilon, kij; with_mu=true)
    rho > 0.0 && isfinite(rho) ||
        throw(ArgumentError("molar density must be finite and positive"))

    d = _diameters(T, sigma, epsilon)
    n = length(x)
    rho_number = rho * N_A / ANGSTROM3_PER_M3
    mbar = sum(x .* m)

    moments = zeros(Float64, 4)
    for p in 0:3
        moments[p + 1] = sum(x .* m .* d.^p)
    end

    zeta = (pi / 6.0) .* rho_number .* moments
    eta = zeta[4]
    eta > 0.0 && eta < 1.0 ||
        throw(DomainError(eta, "packing fraction must lie between zero and one"))

    one_minus_eta = 1.0 - eta

    zhs =
        eta / one_minus_eta +
        3.0 * zeta[2] * zeta[3] / zeta[1] / one_minus_eta^2 +
        (3.0 * zeta[3]^3 - eta * zeta[3]^3) /
        zeta[1] / one_minus_eta^3

    gii = zeros(Float64, n)
    rho_dgii = zeros(Float64, n)

    for i in 1:n
        di2 = 0.5 * d[i]
        gii[i] =
            1.0 / one_minus_eta +
            di2 * 3.0 * zeta[3] / one_minus_eta^2 +
            di2^2 * 2.0 * zeta[3]^2 / one_minus_eta^3

        rho_dgii[i] =
            eta / one_minus_eta^2 +
            di2 * (
                3.0 * zeta[3] / one_minus_eta^2 +
                6.0 * zeta[3] * eta / one_minus_eta^3
            ) +
            di2^2 * (
                4.0 * zeta[3]^2 / one_minus_eta^3 +
                6.0 * zeta[3]^2 * eta / one_minus_eta^4
            )
    end

    zhc = mbar * zhs -
          sum(x .* (m .- 1.0) ./ gii .* rho_dgii)

    f1 = (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         one_minus_eta^2 / (2.0 - eta)^2

    c1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)

    for p in 0:6
        ai[p + 1] =
            ACOEF[p + 1, 1] +
            (mbar - 1.0) / mbar * ACOEF[p + 1, 2] +
            (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * ACOEF[p + 1, 3]

        bi[p + 1] =
            BCOEF[p + 1, 1] +
            (mbar - 1.0) / mbar * BCOEF[p + 1, 2] +
            (mbar - 1.0) / mbar * (mbar - 2.0) / mbar * BCOEF[p + 1, 3]
    end

    i1 = 0.0
    i2 = 0.0
    deta_i1 = 0.0
    deta_i2 = 0.0

    for p in 0:6
        ep = eta^p
        i1 += ai[p + 1] * ep
        i2 += bi[p + 1] * ep
        deta_i1 += ai[p + 1] * (p + 1.0) * ep
        deta_i2 += bi[p + 1] * (p + 1.0) * ep
    end

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        one_minus_eta^3 / (2.0 - eta)^3
    )

    m2_epsilon_sigma3 = 0.0
    m2_epsilon2_sigma3 = 0.0

    for i in 1:n
        for j in 1:n
            sigma_ij = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            epsilon_ij > 0.0 ||
                throw(ArgumentError("unlike-segment energy must be positive"))

            weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            m2_epsilon_sigma3 += weight * epsilon_ij / T
            m2_epsilon2_sigma3 += weight * (epsilon_ij / T)^2
        end
    end

    zdisp =
        -2.0 * pi * rho_number * deta_i1 * m2_epsilon_sigma3 -
        pi * rho_number * mbar *
        (c1 * deta_i2 + c2 * eta * i2) * m2_epsilon2_sigma3

    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * zeta[2] * zeta[3] / one_minus_eta +
        zeta[3]^3 / eta / one_minus_eta^2 +
        (zeta[3]^3 / eta^2 - zeta[1]) * log(one_minus_eta)
    ) / zeta[1]

    ahc = mbar * ahs -
          sum(x .* (m .- 1.0) .* log.(gii))

    adisp =
        -2.0 * pi * rho_number * i1 * m2_epsilon_sigma3 -
        pi * rho_number * mbar * c1 * i2 * m2_epsilon2_sigma3

    areduced = ahc + adisp
    lnphi = nothing

    if with_mu
        Z > 0.0 && isfinite(Z) ||
            throw(DomainError(Z, "compressibility factor must be positive"))

        zeta_x = zeros(Float64, 4, n)
        for k in 1:n
            for p in 0:3
                zeta_x[p + 1, k] =
                    pi / 6.0 * rho_number * m[k] * d[k]^p
            end
        end

        dghs_dx = zeros(Float64, n, n)
        for i in 1:n
            di2 = 0.5 * d[i]
            for k in 1:n
                dghs_dx[i, k] =
                    zeta_x[4, k] / one_minus_eta^2 +
                    di2 * (
                        3.0 * zeta_x[3, k] / one_minus_eta^2 +
                        6.0 * zeta[3] * zeta_x[4, k] / one_minus_eta^3
                    ) +
                    di2^2 * (
                        4.0 * zeta[3] * zeta_x[3, k] / one_minus_eta^3 +
                        6.0 * zeta[3]^2 * zeta_x[4, k] / one_minus_eta^4
                    )
            end
        end

        dahs_dx = zeros(Float64, n)
        for k in 1:n
            dahs_dx[k] =
                -zeta_x[1, k] / zeta[1] * ahs +
                1.0 / zeta[1] * (
                    3.0 * (
                        zeta_x[2, k] * zeta[3] +
                        zeta[2] * zeta_x[3, k]
                    ) / one_minus_eta +
                    3.0 * zeta[2] * zeta[3] * zeta_x[4, k] /
                    one_minus_eta^2 +
                    3.0 * zeta[3]^2 * zeta_x[3, k] /
                    eta / one_minus_eta^2 +
                    zeta[3]^3 * zeta_x[4, k] *
                    (3.0 * eta - 1.0) / eta^2 / one_minus_eta^3 +
                    (
                        (
                            3.0 * zeta[3]^2 * zeta_x[3, k] * eta -
                            2.0 * zeta[3]^3 * zeta_x[4, k]
                        ) / eta^3 -
                        zeta_x[1, k]
                    ) * log(one_minus_eta) +
                    (
                        zeta[1] - zeta[3]^3 / eta^2
                    ) * zeta_x[4, k] / one_minus_eta
                )
        end

        dahc_dx = zeros(Float64, n)
        for k in 1:n
            chain_sum = 0.0
            for i in 1:n
                chain_sum +=
                    x[i] * (m[i] - 1.0) / gii[i] * dghs_dx[i, k]
            end

            dahc_dx[k] =
                m[k] * ahs +
                mbar * dahs_dx[k] -
                chain_sum -
                (m[k] - 1.0) * log(gii[k])
        end

        m2_epsilon_sigma3_x = zeros(Float64, n)
        m2_epsilon2_sigma3_x = zeros(Float64, n)

        for k in 1:n
            for j in 1:n
                sigma_kj = 0.5 * (sigma[k] + sigma[j])
                epsilon_kj =
                    sqrt(epsilon[k] * epsilon[j]) * (1.0 - kij[k, j])
                weight = x[j] * m[j] * sigma_kj^3
                m2_epsilon_sigma3_x[k] +=
                    weight * epsilon_kj / T
                m2_epsilon2_sigma3_x[k] +=
                    weight * (epsilon_kj / T)^2
            end

            m2_epsilon_sigma3_x[k] *= 2.0 * m[k]
            m2_epsilon2_sigma3_x[k] *= 2.0 * m[k]
        end

        c1_x = zeros(Float64, n)
        for k in 1:n
            c1_x[k] =
                c2 * zeta_x[4, k] -
                c1^2 * (
                    m[k] * (8.0 * eta - 2.0 * eta^2) /
                    one_minus_eta^4 -
                    m[k] * (
                        20.0 * eta - 27.0 * eta^2 +
                        12.0 * eta^3 - 2.0 * eta^4
                    ) / one_minus_eta^2 / (2.0 - eta)^2
                )
        end

        ai_x = zeros(Float64, 7, n)
        bi_x = zeros(Float64, 7, n)

        for p in 0:6
            for k in 1:n
                ai_x[p + 1, k] =
                    m[k] / mbar^2 * ACOEF[p + 1, 2] +
                    m[k] / mbar^2 * (3.0 - 4.0 / mbar) *
                    ACOEF[p + 1, 3]

                bi_x[p + 1, k] =
                    m[k] / mbar^2 * BCOEF[p + 1, 2] +
                    m[k] / mbar^2 * (3.0 - 4.0 / mbar) *
                    BCOEF[p + 1, 3]
            end
        end

        i1_x = zeros(Float64, n)
        i2_x = zeros(Float64, n)

        for k in 1:n
            for p in 0:6
                if p > 0
                    i1_x[k] +=
                        ai[p + 1] * p * zeta_x[4, k] * eta^(p - 1)
                    i2_x[k] +=
                        bi[p + 1] * p * zeta_x[4, k] * eta^(p - 1)
                end
                i1_x[k] += ai_x[p + 1, k] * eta^p
                i2_x[k] += bi_x[p + 1, k] * eta^p
            end
        end

        dadisp_dx = zeros(Float64, n)
        for k in 1:n
            dadisp_dx[k] =
                -2.0 * pi * rho_number *
                (
                    i1_x[k] * m2_epsilon_sigma3 +
                    i1 * m2_epsilon_sigma3_x[k]
                ) -
                pi * rho_number * (
                    (
                        m[k] * c1 * i2 +
                        mbar * c1_x[k] * i2 +
                        mbar * c1 * i2_x[k]
                    ) * m2_epsilon2_sigma3 +
                    mbar * c1 * i2 * m2_epsilon2_sigma3_x[k]
                )
        end

        dares_dx = dahc_dx + dadisp_dx
        weighted_derivative = sum(x .* dares_dx)
        mu_res_over_RT =
            areduced .+ (Z - 1.0) .+ dares_dx .- weighted_derivative

        lnphi = mu_res_over_RT .- log(Z)
    end

    return (
        rho_mol_m3=rho,
        rho_number_A3=rho_number,
        eta=eta,
        Z=Z,
        pressure_Pa=rho * R * T * Z,
        a_reduced=areduced,
        Ares_J_mol=R * T * areduced,
        lnphi=lnphi
    )
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(eta, x, m, sigma, epsilon, T)
    return _core(T, rho, x, m, sigma, epsilon, kij; with_mu=false)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    P > 0.0 && isfinite(P) ||
        throw(ArgumentError("pressure must be finite and positive"))

    eta_max = 0.7404
    logarithmic_grid =
        10.0 .^ collect(range(-12.0, log10(eta_max), length=260))
    linear_grid = collect(range(1.0e-6, eta_max, length=520))
    grid = sort!(unique(vcat(logarithmic_grid, linear_grid)))

    roots = Float64[]
    previous_eta = grid[1]
    previous_value = NaN
    best_eta = previous_eta
    best_error = Inf

    for eta in grid
        value = try
            _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij).pressure_Pa - P
        catch
            NaN
        end

        if isfinite(value)
            error = abs(value) / max(abs(P), 1.0)
            if error < best_error
                best_error = error
                best_eta = eta
            end

            if isfinite(previous_value)
                if value == 0.0
                    push!(roots, eta)
                elseif previous_value == 0.0
                    push!(roots, previous_eta)
                elseif signbit(value) != signbit(previous_value)
                    lo = previous_eta
                    hi = eta
                    flo = previous_value
                    fhi = value

                    for _ in 1:100
                        mid = 0.5 * (lo + hi)
                        fmid = try
                            _pressure_at_eta(
                                mid, T, x, m, sigma, epsilon, kij
                            ).pressure_Pa - P
                        catch
                            NaN
                        end

                        isfinite(fmid) || break

                        if abs(fmid) / max(abs(P), 1.0) < 1.0e-11 ||
                           abs(hi - lo) < 1.0e-12
                            lo = mid
                            hi = mid
                            break
                        end

                        if signbit(fmid) == signbit(flo)
                            lo = mid
                            flo = fmid
                        else
                            hi = mid
                            fhi = fmid
                        end
                    end

                    push!(roots, 0.5 * (lo + hi))
                end
            end
        end

        previous_eta = eta
        previous_value = value
    end

    if isempty(roots) && best_error < 1.0e-7
        push!(roots, best_eta)
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
           1.0e-7 * max(root, unique_roots[end], 1.0e-12)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _root_state(eta, T, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(eta, x, m, sigma, epsilon, T)
    return _core(T, rho, x, m, sigma, epsilon, kij; with_mu=true)
end

function _failure(n)
    nanvec = fill(NaN, n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN,
        lnphi=nanvec,
        phi=copy(nanvec),
        converged=false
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
    pressure = Float64(P_Pa)
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    input = _prepare(
        T_K,
        x,
        m,
        sigma_A,
        epsilon_K,
        kij;
        molar_mass=molar_mass_g_mol
    )

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = try
        _density_roots(
            input.T,
            pressure,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.kij
        )
    catch
        return _failure(length(input.x))
    end

    isempty(roots) && return _failure(length(input.x))

    selected = nothing

    try
        if phase_name == "vapor"
            selected = _root_state(
                roots[1],
                input.T,
                input.x,
                input.m,
                input.sigma,
                input.epsilon,
                input.kij
            )
        elseif phase_name == "liquid"
            selected = _root_state(
                roots[end],
                input.T,
                input.x,
                input.m,
                input.sigma,
                input.epsilon,
                input.kij
            )
        else
            best_g = Inf
            for eta in roots
                candidate = _root_state(
                    eta,
                    input.T,
                    input.x,
                    input.m,
                    input.sigma,
                    input.epsilon,
                    input.kij
                )
                g_res_over_RT =
                    candidate.a_reduced +
                    candidate.Z - 1.0 -
                    log(candidate.Z)

                if g_res_over_RT < best_g
                    best_g = g_res_over_RT
                    selected = candidate
                end
            end
        end
    catch
        return _failure(length(input.x))
    end

    selected === nothing && return _failure(length(input.x))

    tstep = 1.0e-4
    t1 = input.T * (1.0 - tstep)
    t2 = input.T * (1.0 + tstep)

    derivative = try
        c1 = _core(
            t1,
            selected.rho_mol_m3,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.kij;
            with_mu=false
        )
        c2 = _core(
            t2,
            selected.rho_mol_m3,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.kij;
            with_mu=false
        )
        (c2.a_reduced - c1.a_reduced) / (t2 - t1)
    catch
        return _failure(length(input.x))
    end

    hres = R * input.T * (-input.T * derivative + selected.Z - 1.0)
    sres = -R * (selected.a_reduced + input.T * derivative)
    sres_pt = sres + R * log(selected.Z)

    mass_density =
        selected.rho_mol_m3 *
        sum(input.x .* input.molar_mass) / 1000.0

    return (
        rho_mol_m3=selected.rho_mol_m3,
        mass_density_kg_m3=mass_density,
        Z=selected.Z,
        Ares_J_mol=selected.Ares_J_mol,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Sres_PT_J_mol_K=sres_pt,
        lnphi=selected.lnphi,
        phi=exp.(selected.lnphi),
        converged=true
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
    input = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    result = _core(
        input.T,
        rho,
        input.x,
        input.m,
        input.sigma,
        input.epsilon,
        input.kij;
        with_mu=false
    )

    return (
        P_Pa=result.pressure_Pa,
        Z=result.Z,
        Ares_J_mol=result.Ares_J_mol,
        converged=true
    )
end

function _bubble_value(P, input)
    roots = try
        _density_roots(
            input.T,
            P,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.kij
        )
    catch
        return nothing
    end

    length(roots) >= 2 || return nothing

    liquid = try
        _root_state(
            roots[end],
            input.T,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.kij
        )
    catch
        return nothing
    end

    vapor = try
        _root_state(
            roots[1],
            input.T,
            input.x,
            input.m,
            input.sigma,
            input.epsilon,
            input.kij
        )
    catch
        return nothing
    end

    logs = log.(input.x) .+ liquid.lnphi .- vapor.lnphi
    maximum_log = maximum(logs)
    logsum = maximum_log + log(sum(exp.(logs .- maximum_log)))

    return (
        value=logsum,
        liquid=liquid,
        vapor=vapor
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
    input = _prepare(
        T_K,
        x_liquid,
        m,
        sigma_A,
        epsilon_K,
        kij;
        molar_mass=molar_mass_g_mol
    )

    length(input.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0 && v < 1.0, input.x) ||
        throw(ArgumentError("bubble-point liquid fractions must both be positive"))

    failure = (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    logarithmic_pressures =
        collect(range(log(1.0e-3), log(1.0e11), length=140))

    previous_log_pressure = NaN
    previous_value = NaN
    bracket = nothing
    exact = nothing

    for log_pressure in logarithmic_pressures
        current = _bubble_value(exp(log_pressure), input)

        if current !== nothing && isfinite(current.value)
            if abs(current.value) < 1.0e-10
                exact = (log_pressure=log_pressure, data=current)
                break
            end

            if isfinite(previous_value) &&
               signbit(current.value) != signbit(previous_value)
                bracket = (
                    lo=previous_log_pressure,
                    hi=log_pressure,
                    flo=previous_value,
                    fhi=current.value
                )
                break
            end

            previous_log_pressure = log_pressure
            previous_value = current.value
        else
            previous_log_pressure = NaN
            previous_value = NaN
        end
    end

    final_log_pressure = NaN
    final_data = nothing

    if exact !== nothing
        final_log_pressure = exact.log_pressure
        final_data = exact.data
    elseif bracket !== nothing
        lo = bracket.lo
        hi = bracket.hi
        flo = bracket.flo
        fhi = bracket.fhi

        for _ in 1:80
            mid = 0.5 * (lo + hi)
            data = _bubble_value(exp(mid), input)
            data === nothing && return failure

            if abs(data.value) < 1.0e-11
                lo = mid
                hi = mid
                final_data = data
                break
            end

            if signbit(data.value) == signbit(flo)
                lo = mid
                flo = data.value
            else
                hi = mid
                fhi = data.value
            end

            final_data = data
        end

        final_log_pressure = 0.5 * (lo + hi)
        final_data = _bubble_value(exp(final_log_pressure), input)
    end

    final_data === nothing && return failure

    pressure = exp(final_log_pressure)
    logs = log.(input.x) .+
           final_data.liquid.lnphi .-
           final_data.vapor.lnphi
    maximum_log = maximum(logs)
    y = exp.(logs .- maximum_log)
    y ./= sum(y)

    return (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=final_data.liquid.rho_mol_m3,
        rho_vapor_mol_m3=final_data.vapor.rho_mol_m3,
        converged=true
    )
end

end