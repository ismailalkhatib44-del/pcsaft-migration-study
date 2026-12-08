module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74048

# Rows correspond to polynomial powers 0:6. Columns are the
# zero-, first-, and second-chain-length coefficients.
const ACOEF = [
      0.9105631445    -0.3084016918    -0.0906148351
      0.6361281449     0.1860531159     0.4527842806
      2.6861347891    -2.5030047259     0.5962700728
    -26.547362491     21.419793629     -1.7241829131
     97.759208784    -65.255885330     -4.1302112531
   -159.59154087      83.318680481     13.776631870
     91.297774084    -33.746922930     -8.6728470368
]

const BCOEF = [
      0.7240946941    -0.5755498075     0.0976883116
      2.2382791861     0.6995095521    -0.2557574982
     -4.0025849485     3.8925673390    -9.1558561530
    -21.003576815    -17.215471648     20.642075974
     26.855641363    192.67226447     -38.804430052
    206.55133841    -161.82646165      93.626774077
   -355.60235612    -165.20769346     -29.666905585
]

_nan_state(n::Int) = (
    rho_mol_m3 = NaN,
    Z = NaN,
    Ares_J_mol = NaN,
    Hres_J_mol = NaN,
    Sres_J_mol_K = NaN,
    lnphi = fill(NaN, n),
    phi = fill(NaN, n),
    rho_mass_kg_m3 = NaN,
    converged = false,
)

_nan_pressure() = (
    P_Pa = NaN,
    Z = NaN,
    Ares_J_mol = NaN,
    converged = false,
)

_nan_bubble() = (
    P_Pa = NaN,
    y_vapor = [NaN, NaN],
    rho_liquid_mol_m3 = NaN,
    rho_vapor_mol_m3 = NaN,
    converged = false,
)

function _prepare_common(
    T_K,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij;
    molar_mass = nothing,
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    n = length(xx)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n ||
        throw(DimensionMismatch("m must have the same length as x"))
    length(ss) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ee) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as x"))

    all(isfinite, xx) ||
        throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    isapprox(sx, 1.0; atol = 1.0e-10, rtol = 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ee) && all(v -> v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    KK = Float64.(kij)
    all(isfinite, KK) ||
        throw(ArgumentError("kij contains a non-finite value"))

    for i in 1:n
        abs(KK[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            isapprox(KK[i, j], KK[j, i]; atol = 1.0e-12, rtol = 1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    masses = nothing
    if molar_mass !== nothing
        masses = Float64.(collect(molar_mass))
        length(masses) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have the same length as x"))
        all(isfinite, masses) && all(v -> v > 0.0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return T, xx, mm, ss, ee, KK, masses
end

function _diameters(T, sigma, epsilon_K)
    return sigma .* (1 .- 0.12 .* exp.((-3 .* epsilon_K) ./ T))
end

function _packing_fraction(T, rho_mol_m3, x, m, sigma, epsilon_K)
    d = _diameters(T, sigma, epsilon_K)
    rho_number_A3 = rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3
    return (pi / 6) * rho_number_A3 * sum(x .* m .* d .^ 3)
end

"""
Internal PC-SAFT evaluation at specified temperature and molar density.

The function deliberately supports complex-valued temperature, density, and
composition so that thermodynamic derivatives can be evaluated by the
complex-step method without subtractive cancellation.
"""
function _core(T, rho_mol_m3, x, m, sigma, epsilon_K, kij)
    ncomp = length(x)
    d = _diameters(T, sigma, epsilon_K)
    rho_number_A3 = rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3
    mbar = sum(x .* m)

    zeta = [
        (pi / 6) * rho_number_A3 * sum(x .* m .* d .^ power)
        for power in 0:3
    ]
    z0, z1, z2, z3 = zeta
    eta = z3
    om = 1 - z3

    Zhs =
        z3 / om +
        3 * z1 * z2 / (z0 * om^2) +
        (3 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = similar(d, promote_type(eltype(d), typeof(z3)))
    rho_dgii = similar(gii)
    for i in 1:ncomp
        q = d[i] / 2
        gii[i] =
            inv(om) +
            q * 3 * z2 / om^2 +
            q^2 * 2 * z2^2 / om^3

        rho_dgii[i] =
            z3 / om^2 +
            q * (3 * z2 / om^2 + 6 * z2 * z3 / om^3) +
            q^2 * (4 * z2^2 / om^3 + 6 * z2^2 * z3 / om^4)
    end

    Zhc = mbar * Zhs
    for i in 1:ncomp
        Zhc -= x[i] * (m[i] - 1) * rho_dgii[i] / gii[i]
    end

    C1 = inv(
        1 +
        mbar * (8 * eta - 2 * eta^2) / (1 - eta)^4 +
        (1 - mbar) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        ((1 - eta)^2 * (2 - eta)^2)
    )

    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    ai = [
        ACOEF[row, 1] + f1 * ACOEF[row, 2] + f2 * ACOEF[row, 3]
        for row in 1:7
    ]
    bi = [
        BCOEF[row, 1] + f1 * BCOEF[row, 2] + f2 * BCOEF[row, 3]
        for row in 1:7
    ]

    I1 = sum(ai[i + 1] * eta^i for i in 0:6)
    I2 = sum(bi[i + 1] * eta^i for i in 0:6)
    detaI1 = sum(ai[i + 1] * (i + 1) * eta^i for i in 0:6)
    detaI2 = sum(bi[i + 1] * (i + 1) * eta^i for i in 0:6)

    C2 = -C1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / (1 - eta)^5 +
        (1 - mbar) *
        (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        ((1 - eta)^3 * (2 - eta)^3)
    )

    worktype = promote_type(typeof(T), typeof(rho_mol_m3), eltype(x))
    m2epssigma3 = zero(worktype)
    m2eps2sigma3 = zero(worktype)

    for i in 1:ncomp, j in 1:ncomp
        sigma_ij = (sigma[i] + sigma[j]) / 2
        epsilon_ij_over_T =
            sqrt(epsilon_K[i] * epsilon_K[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        m2epssigma3 += weight * epsilon_ij_over_T
        m2eps2sigma3 += weight * epsilon_ij_over_T^2
    end

    Zdisp =
        -2 * pi * rho_number_A3 * detaI1 * m2epssigma3 -
        pi * rho_number_A3 * mbar *
        (C1 * detaI2 + C2 * eta * I2) * m2eps2sigma3

    Z = 1 + Zhc + Zdisp

    ahs = (
        3 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1) * log(gii[i])
    end

    adisp =
        -2 * pi * rho_number_A3 * I1 * m2epssigma3 -
        pi * rho_number_A3 * mbar * C1 * I2 * m2eps2sigma3

    ares = ahc + adisp
    P = Z * R_GAS * T * rho_mol_m3

    return (
        P = P,
        Z = Z,
        ares = ares,
        ahc = ahc,
        adisp = adisp,
        eta = eta,
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
    d = _diameters(T, sigma, epsilon_K)
    s3 = sum(x .* m .* d .^ 3)
    return 6 * eta * ANGSTROM3_PER_M3 / (pi * AVOGADRO * s3)
end

function _eta_roots(T, Ptarget, x, m, sigma, epsilon_K, kij)
    pressure_residual(eta) = begin
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
        value = _core(T, rho, x, m, sigma, epsilon_K, kij).P - Ptarget
        Float64(real(value))
    end

    grid = collect(exp.(range(log(1.0e-12), log(1.0e-3), length = 80)))
    append!(grid, collect(range(0.0011, ETA_MAX, length = 300)))

    roots = Float64[]
    eta_prev = grid[1]
    f_prev = pressure_residual(eta_prev)

    for index in 2:length(grid)
        eta_now = grid[index]
        f_now = pressure_residual(eta_now)

        if isfinite(f_prev) && f_prev == 0.0
            push!(roots, eta_prev)
        end

        if isfinite(f_prev) && isfinite(f_now) &&
           f_prev != 0.0 && f_now != 0.0 &&
           signbit(f_prev) != signbit(f_now)

            lo = eta_prev
            hi = eta_now
            flo = f_prev
            mid = (lo + hi) / 2

            for _ in 1:100
                mid = (lo + hi) / 2
                fm = pressure_residual(mid)

                if abs(fm) <= max(1.0e-7, 1.0e-10 * Ptarget) ||
                   abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-12)
                    break
                end

                if signbit(flo) != signbit(fm)
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, mid)
        elseif isfinite(f_now) && f_now == 0.0
            push!(roots, eta_now)
        end

        eta_prev = eta_now
        f_prev = f_now
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) > 1.0e-8 * max(1.0, abs(root))
            push!(distinct, root)
        end
    end
    return distinct
end

function _state_base(T, P, x, m, sigma, epsilon_K, kij, phase)
    roots = _eta_roots(T, P, x, m, sigma, epsilon_K, kij)
    isempty(roots) && return nothing

    states = [
        begin
            rho = _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
            core = _core(T, rho, x, m, sigma, epsilon_K, kij)
            (rho = rho, core = core)
        end
        for eta in roots
    ]

    valid = [
        state for state in states
        if isfinite(state.rho) &&
           isfinite(state.core.Z) &&
           isfinite(state.core.ares) &&
           state.core.Z > 0.0
    ]
    isempty(valid) && return nothing

    if phase == "vapor"
        return first(valid)
    elseif phase == "liquid"
        return last(valid)
    end

    best_index = 1
    best_gibbs = Inf
    for i in eachindex(valid)
        c = valid[i].core
        gres_over_RT = c.ares + c.Z - 1 - log(c.Z)
        if isfinite(gres_over_RT) && gres_over_RT < best_gibbs
            best_gibbs = gres_over_RT
            best_index = i
        end
    end
    return valid[best_index]
end

# μᵣ/(RT) = ∂[n aᵣ]/∂nᵢ at fixed T, V, and all other mole numbers.
function _lnphi(T, rho, x, m, sigma, epsilon_K, kij, Z)
    ncomp = length(x)
    volume = inv(rho)
    h = 1.0e-20
    mu_res_over_RT = Vector{Float64}(undef, ncomp)

    for k in 1:ncomp
        amounts = ComplexF64.(x)
        amounts[k] += complex(0.0, h)
        ntotal = sum(amounts)
        xc = amounts ./ ntotal
        rhoc = ntotal / volume
        c = _core(T, rhoc, xc, m, sigma, epsilon_K, kij)
        total_reduced_Ares = ntotal * c.ares
        mu_res_over_RT[k] = imag(total_reduced_Ares) / h
    end

    return mu_res_over_RT .- log(Z)
end

function _temperature_derivative_ares(T, rho, x, m, sigma, epsilon_K, kij)
    h = 1.0e-20 * max(1.0, abs(T))
    Tc = complex(T, h)
    c = _core(Tc, rho, x, m, sigma, epsilon_K, kij)
    return imag(c.ares) / h
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol. `sigma_A` is in angstrom.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)
    T, xx, mm, ss, ee, KK, _ =
        _prepare_common(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    eta = _packing_fraction(T, rho, xx, mm, ss, ee)
    if !isfinite(eta) || eta <= 0.0 || eta >= ETA_MAX
        return _nan_pressure()
    end

    c = _core(T, rho, xx, mm, ss, ee, KK)
    converged =
        isfinite(c.P) && isfinite(c.Z) && isfinite(c.ares)

    return (
        P_Pa = converged ? Float64(c.P) : NaN,
        Z = converged ? Float64(c.Z) : NaN,
        Ares_J_mol = converged ? R_GAS * T * Float64(c.ares) : NaN,
        converged = converged,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous one- or two-component state. `phase` is `"vapor"`,
`"liquid"`, or `"stable"`. The stable selector chooses the pressure root
with the smallest residual Gibbs energy.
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
    phase,
)
    T, xx, mm, ss, ee, KK, masses = _prepare_common(
        T_K,
        x,
        m,
        sigma_A,
        epsilon_K,
        kij;
        molar_mass = molar_mass_g_mol,
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    state = _state_base(T, P, xx, mm, ss, ee, KK, phase_name)
    state === nothing && return _nan_state(length(xx))

    rho = state.rho
    c = state.core
    lnphi = _lnphi(T, rho, xx, mm, ss, ee, KK, c.Z)
    dares_dT = _temperature_derivative_ares(T, rho, xx, mm, ss, ee, KK)

    Ares = R_GAS * T * c.ares
    Hres = R_GAS * T * (-T * dares_dT + c.Z - 1)

    # Residual entropy relative to an ideal gas at the same T and molar
    # density. This is the v,T convention used by the supplied reference
    # results. Converting to the P,T convention would add R*log(Z).
    Sres = R_GAS * (-T * dares_dT - c.ares)

    mean_molar_mass_kg_mol = sum(xx .* masses) / 1000
    rho_mass = rho * mean_molar_mass_kg_mol

    converged =
        isfinite(rho) &&
        isfinite(c.Z) &&
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres) &&
        all(isfinite, lnphi)

    if !converged
        return _nan_state(length(xx))
    end

    return (
        rho_mol_m3 = Float64(rho),
        Z = Float64(c.Z),
        Ares_J_mol = Float64(Ares),
        Hres_J_mol = Float64(Hres),
        Sres_J_mol_K = Float64(Sres),
        lnphi = lnphi,
        phi = exp.(lnphi),
        rho_mass_kg_m3 = Float64(rho_mass),
        converged = true,
    )
end

_logistic(v) = v >= 0 ? inv(1 + exp(-v)) : exp(v) / (1 + exp(v))
_logit(p) = log(p / (1 - p))

function _bubble_eval(q, v, T, x, m, sigma, epsilon_K, kij)
    P = exp(q)
    y1 = _logistic(v)
    if !(isfinite(P) && P > 0.0 && isfinite(y1) && 0.0 < y1 < 1.0)
        return nothing
    end
    y = [y1, 1 - y1]

    liquid = _state_base(T, P, x, m, sigma, epsilon_K, kij, "liquid")
    vapor = _state_base(T, P, y, m, sigma, epsilon_K, kij, "vapor")
    (liquid === nothing || vapor === nothing) && return nothing

    # This also rejects the trivial one-phase solution y=x.
    liquid.rho > vapor.rho * (1 + 1.0e-6) || return nothing

    lnphi_l = _lnphi(
        T, liquid.rho, x, m, sigma, epsilon_K, kij, liquid.core.Z
    )
    lnphi_v = _lnphi(
        T, vapor.rho, y, m, sigma, epsilon_K, kij, vapor.core.Z
    )

    F = [
        log(x[1]) + lnphi_l[1] - log(y[1]) - lnphi_v[1],
        log(x[2]) + lnphi_l[2] - log(y[2]) - lnphi_v[2],
    ]
    all(isfinite, F) || return nothing

    return (
        F = F,
        P = P,
        y = y,
        liquid = liquid,
        vapor = vapor,
    )
end

_residual_norm(value) = maximum(abs, value.F)

function _fd_column(
    q,
    v,
    coordinate,
    step,
    current,
    T,
    x,
    m,
    sigma,
    epsilon_K,
    kij,
)
    if coordinate == 1
        plus = _bubble_eval(q + step, v, T, x, m, sigma, epsilon_K, kij)
        minus = _bubble_eval(q - step, v, T, x, m, sigma, epsilon_K, kij)
    else
        plus = _bubble_eval(q, v + step, T, x, m, sigma, epsilon_K, kij)
        minus = _bubble_eval(q, v - step, T, x, m, sigma, epsilon_K, kij)
    end

    if plus !== nothing && minus !== nothing
        return (plus.F .- minus.F) ./ (2 * step)
    elseif plus !== nothing
        return (plus.F .- current.F) ./ step
    elseif minus !== nothing
        return (current.F .- minus.F) ./ step
    end
    return nothing
end

function _bubble_output(value, converged)
    value === nothing && return _nan_bubble()
    return (
        P_Pa = Float64(value.P),
        y_vapor = Float64.(value.y ./ sum(value.y)),
        rho_liquid_mol_m3 = Float64(value.liquid.rho),
        rho_vapor_mol_m3 = Float64(value.vapor.rho),
        converged = converged,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve the binary isothermal bubble-point equations
`xᵢ*phiᵢᴸ = yᵢ*phiᵢⱽ`. Pressure and vapor composition are transformed to
log-pressure and logit coordinates during the damped Newton iteration.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, x, mm, ss, ee, KK, _ = _prepare_common(
        T_K,
        x_liquid,
        m,
        sigma_A,
        epsilon_K,
        kij;
        molar_mass = molar_mass_g_mol,
    )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble-point mole fractions must be positive"))

    qlo = log(1.0e-6)
    qhi = log(1.0e12)
    vapor_guesses = unique([
        _logit(x[1]),
        -6.0,
        -3.0,
        -1.0,
        0.0,
        1.0,
        3.0,
        6.0,
    ])

    best = nothing
    best_norm = Inf
    best_q = NaN
    best_v = NaN

    # A broad deterministic search supplies a model-independent initial
    # estimate without using critical-property correlations or lookup data.
    for q in range(qlo, qhi, length = 76)
        for v in vapor_guesses
            value = _bubble_eval(q, v, T, x, mm, ss, ee, KK)
            if value !== nothing
                norm_value = _residual_norm(value)
                if norm_value < best_norm
                    best = value
                    best_norm = norm_value
                    best_q = q
                    best_v = v
                end
            end
        end
    end

    best === nothing && return _nan_bubble()

    q = best_q
    v = best_v
    current = best

    for _ in 1:60
        current_norm = _residual_norm(current)
        if current_norm <= 1.0e-9
            return _bubble_output(current, true)
        end

        col_q = _fd_column(
            q, v, 1, 1.0e-4, current, T, x, mm, ss, ee, KK
        )
        col_v = _fd_column(
            q, v, 2, 1.0e-4, current, T, x, mm, ss, ee, KK
        )
        (col_q === nothing || col_v === nothing) && break

        j11, j21 = col_q
        j12, j22 = col_v
        determinant = j11 * j22 - j12 * j21
        if !isfinite(determinant) ||
           abs(determinant) <= 1.0e-14 *
                               max(1.0, abs(j11 * j22), abs(j12 * j21))
            break
        end

        f1, f2 = current.F
        delta_q = (-f1 * j22 + j12 * f2) / determinant
        delta_v = (-j11 * f2 + j21 * f1) / determinant

        limiter = max(1.0, abs(delta_q) / 2.0, abs(delta_v) / 2.0)
        delta_q /= limiter
        delta_v /= limiter

        accepted = false
        damping = 1.0
        for _ in 1:16
            q_trial = clamp(q + damping * delta_q, qlo, qhi)
            v_trial = clamp(v + damping * delta_v, -30.0, 30.0)
            trial = _bubble_eval(
                q_trial, v_trial, T, x, mm, ss, ee, KK
            )
            if trial !== nothing
                trial_norm = _residual_norm(trial)
                if trial_norm < best_norm
                    best = trial
                    best_norm = trial_norm
                    best_q = q_trial
                    best_v = v_trial
                end
                if trial_norm < current_norm
                    q = q_trial
                    v = v_trial
                    current = trial
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end

        accepted || break
    end

    if best_norm <= 1.0e-7
        return _bubble_output(best, true)
    end
    return _bubble_output(best, false)
end

end # module PCSAFT