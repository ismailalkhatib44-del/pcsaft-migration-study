module PCSAFTModel

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const PI = π

struct ComponentSet
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    molar_mass::Vector{Float64}
    kij::Matrix{Float64}
end

const A0 = [
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.547362491,
    97.759208784,
  -159.59154087,
    91.297774084
]

const A1 = [
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930
]

const A2 = [
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
   13.776631870,
   -8.6728470368
]

const B0 = [
    0.7240946941,
    2.2382791861,
   -4.0025849485,
  -21.003576815,
   26.855641363,
  206.55133841,
 -355.60235612
]

const B1 = [
   -0.5755498075,
    0.6995095521,
    3.8925673390,
  -17.215471648,
  192.67226447,
 -161.82646165,
 -165.20769346
]

const B2 = [
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
    20.642075974,
   -38.804430052,
    93.626774077,
   -29.666905585
]

function _vector(value, label)
    try
        result = Float64.(collect(value))
    catch
        throw(ArgumentError("$label must be a finite numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$label must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$label must contain only finite values"))
    return result
end

function _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    mw = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    n = length(mm)

    length(ss) == n || throw(ArgumentError("m, sigma_A, epsilon_K, and molar_mass_g_mol must have equal lengths"))
    length(ee) == n || throw(ArgumentError("m, sigma_A, epsilon_K, and molar_mass_g_mol must have equal lengths"))
    length(mw) == n || throw(ArgumentError("m, sigma_A, epsilon_K, and molar_mass_g_mol must have equal lengths"))
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))

    all(mm .> 0.0) || throw(ArgumentError("all segment numbers m must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("all segment diameters sigma_A must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("all epsilon_K values must be positive"))
    all(mw .> 0.0) || throw(ArgumentError("all molar masses must be positive"))

    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end

    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain only finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            scale = max(1.0, abs(K[i, j]), abs(K[j, i]))
            abs(K[i, j] - K[j, i]) <= 1.0e-10 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return ComponentSet(mm, ss, ee, mw, K)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(ArgumentError("x must have the same length as the component parameters"))
    all(xx .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    total > 0.0 || throw(ArgumentError("mole fractions must have a positive sum"))
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ total
end

function _phase_name(phase)
    name = lowercase(string(phase))
    name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return name
end

function _validate_temperature(T)
    t = Float64(T)
    isfinite(t) && t > 0.0 || throw(ArgumentError("temperature must be finite and positive"))
    return t
end

function _validate_pressure(P)
    p = Float64(P)
    isfinite(p) && p > 0.0 || throw(ArgumentError("pressure must be finite and positive"))
    return p
end

function _validate_density(rho)
    r = Float64(rho)
    isfinite(r) && r > 0.0 || throw(ArgumentError("molar density must be finite and positive"))
    return r
end

function _segment_data(T, x, c::ComponentSet)
    d = c.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* c.epsilon ./ T))
    moments = Vector{Float64}(undef, 4)

    for n in 0:3
        moments[n + 1] = sum(x .* c.m .* d .^ n)
    end

    mbar = sum(x .* c.m)
    return d, moments, mbar
end

function _chain_coefficients(mbar)
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    for i in 1:7
        ai[i] = A0[i] + f1 * A1[i] + f2 * A2[i]
        bi[i] = B0[i] + f1 * B1[i] + f2 * B2[i]
    end

    return ai, bi
end

function _thermo(T, rho_number_A3, x, c::ComponentSet)
    rho_number_A3 > 0.0 || throw(ArgumentError("internal number density must be positive"))

    d, moments, mbar = _segment_data(T, x, c)
    eta = PI / 6.0 * rho_number_A3 * moments[4]
    eta > 0.0 || throw(ArgumentError("packing fraction must be positive"))
    eta < 0.7405 ||
        throw(ArgumentError("packing fraction exceeds the physical hard-sphere limit"))

    xi = (PI / 6.0) .* rho_number_A3 .* moments
    xi0, xi1, xi2, xi3 = xi
    one_minus_eta = 1.0 - eta

    zhs = xi3 / one_minus_eta +
          3.0 * xi1 * xi2 / (xi0 * one_minus_eta^2) +
          (3.0 * xi2^3 - xi3 * xi2^3) / (xi0 * one_minus_eta^3)

    ahs = (
        3.0 * xi1 * xi2 / one_minus_eta +
        xi2^3 / (xi3 * one_minus_eta^2) +
        (xi2^3 / xi3^2 - xi0) * log(one_minus_eta)
    ) / xi0

    gii = Vector{Float64}(undef, length(x))
    rho_dgii = Vector{Float64}(undef, length(x))

    for i in eachindex(x)
        di = d[i] / 2.0
        gii[i] = 1.0 / one_minus_eta +
                  3.0 * di * xi2 / one_minus_eta^2 +
                  2.0 * di^2 * xi2^2 / one_minus_eta^3

        rho_dgii[i] = xi3 / one_minus_eta^2 +
                      di * (
                          3.0 * xi2 / one_minus_eta^2 +
                          6.0 * xi2 * xi3 / one_minus_eta^3
                      ) +
                      di^2 * (
                          4.0 * xi2^2 / one_minus_eta^3 +
                          6.0 * xi2^2 * xi3 / one_minus_eta^4
                      )
    end

    zhc = mbar * zhs -
          sum(x .* (c.m .- 1.0) .* rho_dgii ./ gii)

    ahc = mbar * ahs -
          sum(x .* (c.m .- 1.0) .* log.(gii))

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (one_minus_eta^2 * (2.0 - eta)^2)

    c1den != 0.0 || throw(ArgumentError("dispersion denominator is singular"))
    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus_eta^3 * (2.0 - eta)^3)
    )

    sigma_ij = Matrix{Float64}(undef, length(x), length(x))
    epsilon_ij = Matrix{Float64}(undef, length(x), length(x))
    q1 = 0.0
    q2 = 0.0

    for i in eachindex(x)
        for j in eachindex(x)
            sigma_ij[i, j] = 0.5 * (c.sigma[i] + c.sigma[j])
            epsilon_ij[i, j] =
                sqrt(c.epsilon[i] * c.epsilon[j]) * (1.0 - c.kij[i, j])

            epsilon_ij[i, j] > 0.0 ||
                throw(ArgumentError("kij produces a nonpositive unlike-segment energy"))

            weight = x[i] * x[j] * c.m[i] * c.m[j] * sigma_ij[i, j]^3
            reduced_energy = epsilon_ij[i, j] / T
            q1 += weight * reduced_energy
            q2 += weight * reduced_energy^2
        end
    end

    ai, bi = _chain_coefficients(mbar)
    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0

    for i in 0:6
        i1 += ai[i + 1] * eta^i
        i2 += bi[i + 1] * eta^i
        di1 += ai[i + 1] * (i + 1.0) * eta^i
        di2 += bi[i + 1] * (i + 1.0) * eta^i
    end

    adisp = -2.0 * PI * rho_number_A3 * i1 * q1 -
            PI * rho_number_A3 * mbar * c1 * i2 * q2

    zdisp = -2.0 * PI * rho_number_A3 * di1 * q1 -
            PI * rho_number_A3 * mbar * (c1 * di2 + c2 * eta * i2) * q2

    a = ahc + adisp
    z = 1.0 + zhc + zdisp

    isfinite(a) && isfinite(z) ||
        throw(ArgumentError("PC-SAFT evaluation produced a nonfinite result"))
    z > 0.0 || throw(ArgumentError("PC-SAFT evaluation produced nonpositive Z"))

    return (
        a = a,
        z = z,
        eta = eta,
        d = d,
        moments = moments,
        mbar = mbar,
        gii = gii,
        ahc = ahc,
        adisp = adisp,
        zhc = zhc,
        zdisp = zdisp,
        s3 = moments[4]
    )
end

function _thermo_from_molar_density(T, rho_mol_m3, x, c)
    rho_number_A3 = rho_mol_m3 / AVOGADRO * 1.0e-30
    return _thermo(T, rho_number_A3, x, c)
end

function _molar_density_from_eta(T, eta, x, c)
    _, moments, _ = _segment_data(T, x, c)
    rho_number_A3 = 6.0 * eta / (PI * moments[4])
    return rho_number_A3 * AVOGADRO * ANGSTROM3_PER_M3
end

function _pressure_at_eta(T, eta, x, c)
    rho_mol_m3 = _molar_density_from_eta(T, eta, x, c)
    th = _thermo_from_molar_density(T, rho_mol_m3, x, c)
    return R_GAS * T * rho_mol_m3 * th.z, rho_mol_m3, th
end

function _eta_grid()
    values = Float64[]
    for i in 0:70
        values = push!(values, 1.0e-10 * (1.0e8)^(i / 70.0))
    end
    for i in 1:180
        values = push!(values, 0.01 + (0.7395 - 0.01) * i / 180.0)
    end
    return values
end

function _density_roots(T, P, x, c)
    grid = _eta_grid()
    roots = Float64[]
    previous_eta = grid[1]
    previous_value = try
        _pressure_at_eta(T, previous_eta, x, c)[1] - P
    catch
        NaN
    end

    for eta in grid[2:end]
        current_value = try
            _pressure_at_eta(T, eta, x, c)[1] - P
        catch
            NaN
        end

        if isfinite(previous_value) && isfinite(current_value)
            if previous_value == 0.0
                push!(roots, previous_eta)
            elseif previous_value * current_value < 0.0
                lo = previous_eta
                hi = eta
                flo = previous_value

                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    fmid = try
                        _pressure_at_eta(T, mid, x, c)[1] - P
                    catch
                        NaN
                    end

                    if !isfinite(fmid)
                        break
                    end

                    if abs(fmid) <= max(1.0e-7, abs(P) * 1.0e-11)
                        lo = mid
                        hi = mid
                        break
                    elseif flo * fmid <= 0.0
                        hi = mid
                    else
                        lo = mid
                        flo = fmid
                    end
                end

                push!(roots, 0.5 * (lo + hi))
            end
        end

        previous_eta = eta
        previous_value = current_value
    end

    if isfinite(previous_value) && previous_value == 0.0
        push!(roots, previous_eta)
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) || abs(root - unique_roots[end]) > 1.0e-7
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _solve_density(T, P, x, c, phase)
    roots = _density_roots(T, P, x, c)
    isempty(roots) && return nothing

    selected = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        best_root = roots[1]
        best_g = Inf

        for root in roots
            try
                _, _, th = _pressure_at_eta(T, root, x, c)
                gres = th.a + th.z - 1.0 - log(th.z)
                if gres < best_g
                    best_g = gres
                    best_root = root
                end
            catch
            end
        end

        best_root
    end

    try
        pressure, rho_mol_m3, th = _pressure_at_eta(T, selected, x, c)
        residual = abs(pressure - P) / max(P, 1.0)
        residual <= 1.0e-7 ||
            return nothing

        return (
            eta = selected,
            rho_mol_m3 = rho_mol_m3,
            thermo = th,
            pressure = pressure
        )
    catch
        return nothing
    end
end

function _a_at(T, rho_number_A3, x, c)
    return _thermo(T, rho_number_A3, x, c).a
end

function _composition_derivatives(T, rho_number_A3, x, c)
    n = length(x)
    derivatives = zeros(Float64, n)

    if n == 1
        return derivatives
    end

    for k in 1:n
        h = 1.0e-5 * max(1.0, abs(x[k]))

        if x[k] >= 2.0 * h
            xm2 = copy(x)
            xm1 = copy(x)
            xp1 = copy(x)
            xp2 = copy(x)

            xm2[k] -= 2.0 * h
            xm1[k] -= h
            xp1[k] += h
            xp2[k] += 2.0 * h

            derivatives[k] = (
                _a_at(T, rho_number_A3, xm2, c) -
                8.0 * _a_at(T, rho_number_A3, xm1, c) +
                8.0 * _a_at(T, rho_number_A3, xp1, c) -
                _a_at(T, rho_number_A3, xp2, c)
            ) / (12.0 * h)
        else
            h = max(1.0e-8, max(x[k], 1.0e-8) / 8.0)
            x1 = copy(x)
            x2 = copy(x)
            x3 = copy(x)
            x4 = copy(x)

            x1[k] += h
            x2[k] += 2.0 * h
            x3[k] += 3.0 * h
            x4[k] += 4.0 * h

            f0 = _a_at(T, rho_number_A3, x, c)
            f1 = _a_at(T, rho_number_A3, x1, c)
            f2 = _a_at(T, rho_number_A3, x2, c)
            f3 = _a_at(T, rho_number_A3, x3, c)
            f4 = _a_at(T, rho_number_A3, x4, c)

            derivatives[k] = (
                -25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
                16.0 * f3 - 3.0 * f4
            ) / (12.0 * h)
        end
    end

    return derivatives
end

function _lnphi(T, rho_mol_m3, x, c, th=nothing)
    rho_number_A3 = rho_mol_m3 / AVOGADRO * 1.0e-30
    thermo = th === nothing ? _thermo(T, rho_number_A3, x, c) : th
    derivatives = _composition_derivatives(T, rho_number_A3, x, c)
    weighted_derivative = sum(x .* derivatives)

    mu_res = thermo.a .+ 0.0
    mu_res = fill(thermo.a + thermo.z - 1.0, length(x)) +
             derivatives .- weighted_derivative

    lnphi = mu_res .- log(thermo.z)
    return lnphi
end

function _temperature_derivative(T, rho_number_A3, x, c)
    h = 1.0e-4 * T
    am2 = _a_at(T - 2.0 * h, rho_number_A3, x, c)
    am1 = _a_at(T - h, rho_number_A3, x, c)
    ap1 = _a_at(T + h, rho_number_A3, x, c)
    ap2 = _a_at(T + 2.0 * h, rho_number_A3, x, c)

    return (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0 * h)
end

function _state_failure(n)
    nanvector = fill(NaN, n)
    return (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = nanvector,
        phi = nanvector,
        converged = false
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
    T = _validate_temperature(T_K)
    P = _validate_pressure(P_Pa)
    c = _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = _composition(x, length(c.m))
    ph = _phase_name(phase)

    solution = _solve_density(T, P, xx, c, ph)
    solution === nothing && return _state_failure(length(xx))

    rho = solution.rho_mol_m3
    th = solution.thermo
    rho_number_A3 = rho / AVOGADRO * 1.0e-30

    lnphi = try
        _lnphi(T, rho, xx, c, th)
    catch
        return _state_failure(length(xx))
    end

    da_dT = try
        _temperature_derivative(T, rho_number_A3, xx, c)
    catch
        return _state_failure(length(xx))
    end

    ares = R_GAS * T * th.a
    hres = R_GAS * T * (-T * da_dT + th.z - 1.0)
    sres = R_GAS * (-T * da_dT - th.a + log(th.z))
    mass_density = rho * sum(xx .* c.molar_mass) / 1000.0
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = mass_density,
        Z = th.z,
        Ares_J_mol = ares,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnphi,
        phi = phi,
        eta = th.eta,
        converged = true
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
    T = _validate_temperature(T_K)
    rho = _validate_density(rho_mol_m3)
    c = _component_set(m, sigma_A, epsilon_K, Float64.(collect(fill(1.0, length(collect(m)))),), kij)
    error("unreachable")
end

function evaluate_pressure(
    T_K::Real,
    rho_mol_m3::Real,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
    molar_mass_g_mol
)
    T = _validate_temperature(T_K)
    rho = _validate_density(rho_mol_m3)
    c = _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xx = _composition(x, length(c.m))
    th = _thermo_from_molar_density(T, rho, xx, c)

    return (
        P_Pa = R_GAS * T * rho * th.z,
        Z = th.z,
        Ares_J_mol = R_GAS * T * th.a,
        rho_mol_m3 = rho,
        eta = th.eta,
        converged = true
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
    n = length(collect(m))
    default_mass = fill(1.0, n)
    return evaluate_pressure(
        T_K,
        rho_mol_m3,
        x,
        m,
        sigma_A,
        epsilon_K,
        kij,
        default_mass
    )
end

function _phase_lnphi(T, P, x, c, phase)
    sol = _solve_density(T, P, x, c, phase)
    sol === nothing && return nothing

    try
        lnphi = _lnphi(T, sol.rho_mol_m3, x, c, sol.thermo)
        return (lnphi = lnphi, rho_mol_m3 = sol.rho_mol_m3)
    catch
        return nothing
    end
end

function _logistic(v)
    if v >= 0.0
        q = exp(-v)
        return 1.0 / (1.0 + q)
    else
        q = exp(v)
        return q / (1.0 + q)
    end
end

function _bubble_residual(T, P, x_liquid, y1, c)
    y1 > 0.0 && y1 < 1.0 || return nothing
    y = [y1, 1.0 - y1]

    liquid = _phase_lnphi(T, P, x_liquid, c, "liquid")
    vapor = _phase_lnphi(T, P, y, c, "vapor")
    liquid === nothing && return nothing
    vapor === nothing && return nothing

    residual = [
        log(x_liquid[1]) + liquid.lnphi[1] -
        log(y[1]) - vapor.lnphi[1],
        log(x_liquid[2]) + liquid.lnphi[2] -
        log(y[2]) - vapor.lnphi[2]
    ]

    return (
        residual = residual,
        rho_liquid_mol_m3 = liquid.rho_mol_m3,
        rho_vapor_mol_m3 = vapor.rho_mol_m3
    )
end

function _bubble_attempt(T, x_liquid, c, initial_pressure)
    logp = log(initial_pressure)
    logit_y = log(x_liquid[1] / x_liquid[2])
    logp = clamp(logp, log(1.0e-6), log(1.0e12))
    logit_y = clamp(logit_y, -30.0, 30.0)

    current = nothing

    for _ in 1:70
        P = exp(logp)
        y1 = _logistic(logit_y)
        current = _bubble_residual(T, P, x_liquid, y1, c)
        current === nothing && return nothing

        r = current.residual
        normr = max(abs(r[1]), abs(r[2]))
        normr < 1.0e-8 && return (
            P_Pa = P,
            y_vapor = [y1, 1.0 - y1],
            rho_liquid_mol_m3 = current.rho_liquid_mol_m3,
            rho_vapor_mol_m3 = current.rho_vapor_mol_m3,
            converged = true
        )

        hu = 1.0e-4
        hv = 1.0e-4

        rp = _bubble_residual(
            T,
            exp(logp + hu),
            x_liquid,
            y1,
            c
        )
        rm = _bubble_residual(
            T,
            exp(logp - hu),
            x_liquid,
            y1,
            c
        )
        vp = _bubble_residual(
            T,
            P,
            x_liquid,
            _logistic(logit_y + hv),
            c
        )
        vm = _bubble_residual(
            T,
            P,
            x_liquid,
            _logistic(logit_y - hv),
            c
        )

        rp === nothing && return nothing
        rm === nothing && return nothing
        vp === nothing && return nothing
        vm === nothing && return nothing

        j11 = (rp.residual[1] - rm.residual[1]) / (2.0 * hu)
        j21 = (rp.residual[2] - rm.residual[2]) / (2.0 * hu)
        j12 = (vp.residual[1] - vm.residual[1]) / (2.0 * hv)
        j22 = (vp.residual[2] - vm.residual[2]) / (2.0 * hv)

        determinant = j11 * j22 - j12 * j21
        abs(determinant) > 1.0e-14 || return nothing

        du = (-r[1] * j22 + j12 * r[2]) / determinant
        dv = (-j11 * r[2] + j21 * r[1]) / determinant

        accepted = false
        old_norm = normr

        for damping in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
            trial_logp = clamp(logp + damping * du, log(1.0e-6), log(1.0e12))
            trial_logit = clamp(logit_y + damping * dv, -30.0, 30.0)
            trial = _bubble_residual(
                T,
                exp(trial_logp),
                x_liquid,
                _logistic(trial_logit),
                c
            )

            if trial !== nothing &&
               max(abs(trial.residual[1]), abs(trial.residual[2])) < old_norm
                logp = trial_logp
                logit_y = trial_logit
                accepted = true
                break
            end
        end

        accepted || return nothing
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
    T = _validate_temperature(T_K)
    c = _component_set(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(c.m) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))

    x = _composition(x_liquid, 2)
    all(x .> 0.0) ||
        throw(ArgumentError("bubble_point requires an interior binary liquid composition"))

    guesses = (
        1.0e3,
        1.0e4,
        1.0e5,
        1.0e6,
        1.0e7,
        1.0e8
    )

    for guess in guesses
        result = _bubble_attempt(T, x, c, guess)
        result !== nothing && return result
    end

    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

end