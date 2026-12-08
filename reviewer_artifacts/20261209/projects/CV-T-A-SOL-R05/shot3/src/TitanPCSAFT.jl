module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

# Gross and Sadowski (2001), Table 1. Rows are i = 0:6 and
# columns are the 0, 1, and 2 chain-length coefficients.
const A_COEFF = [
      0.9105631445    -0.3084016918    -0.0906148351;
      0.6361281449     0.1860531159     0.4527842806;
      2.6861347891    -2.5030047259     0.5962700728;
    -26.547362491     21.419793629     -1.7241829131;
     97.759208784    -65.255885330     -4.1302112531;
   -159.59154087      83.318680481     13.776631870;
     91.297774084    -33.746922930     -8.6728470368
]

const B_COEFF = [
      0.7240946941    -0.5755498075     0.0976883116;
      2.2382791861     0.6995095521    -0.2557574982;
     -4.0025849485     3.8925673390    -9.1558561530;
    -21.003576815    -17.215471648     20.642075974;
     26.855641363    192.67226447     -38.804430052;
    206.55133841    -161.82646165      93.626774077;
   -355.60235612    -165.20769346     -29.666905585
]

const ETA_GRID = let
    low = collect(exp.(range(log(1.0e-12), log(1.0e-4), length=80)))
    high = collect(range(1.01e-4, MAX_ETA, length=900))
    vcat(low, high)
end

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch(
            "x, m, sigma_A, and epsilon_K must have equal lengths"
        ))

    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("segment energies must be finite and positive"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end

    return T, xv, mv, sv, ev, kv
end

function _validate_molar_masses(molar_mass_g_mol, n)
    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == n ||
        throw(DimensionMismatch(
            "molar_mass_g_mol must have one value per component"
        ))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mw
end

# Dimensionless residual Helmholtz energy and compressibility factor
# at fixed molar density. Composition is intentionally not normalized
# here so unconstrained derivatives implement equation A.33.
function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    n = length(x)
    rho_num = rho_mol * N_A / ANGSTROM3_PER_M3

    d = similar(sigma)
    @inbounds for i in 1:n
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = 0.0
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    @inbounds for i in 1:n
        xm = x[i] * m[i]
        mbar += xm
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    mbar > 0.0 && s3 > 0.0 ||
        return (ares=NaN, Z=NaN, eta=NaN)

    pref = (pi / 6.0) * rho_num
    z0 = pref * s0
    z1 = pref * s1
    z2 = pref * s2
    z3 = pref * s3
    eta = z3

    if !(isfinite(eta) && eta > 0.0 && eta < 1.0)
        return (ares=NaN, Z=NaN, eta=eta)
    end

    om = 1.0 - z3
    logom = log1p(-z3)

    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - z3) / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    @inbounds for i in 1:n
        q = d[i] / 2.0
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

    Zhc = mbar * Zhs
    @inbounds for i in 1:n
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)

    @inbounds for q in 1:7
        ai[q] = A_COEFF[q, 1] +
                chain1 * A_COEFF[q, 2] +
                chain2 * A_COEFF[q, 3]
        bi[q] = B_COEFF[q, 1] +
                chain1 * B_COEFF[q, 2] +
                chain2 * B_COEFF[q, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    @inbounds for q in 0:6
        ep = eta^q
        I1 += ai[q + 1] * ep
        I2 += bi[q + 1] * ep
        d_eta_I1 += ai[q + 1] * (q + 1.0) * ep
        d_eta_I2 += bi[q + 1] * (q + 1.0) * ep
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
           (1.0 - mbar) *
           (
               20.0 * eta -
               27.0 * eta^2 +
               12.0 * eta^3 -
               2.0 * eta^4
           ) /
           ((1.0 - eta)^2 * (2.0 - eta)^2)

    C1 = inv(cden)

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) /
        (1.0 - eta)^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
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
        -2.0 * pi * rho_num * d_eta_I1 * mix1 -
        pi * rho_num * mbar *
        (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * logom
    ) / z0

    chain_sum = 0.0
    @inbounds for i in 1:n
        chain_sum += x[i] * (m[i] - 1.0) * log(gii[i])
    end

    ahc = mbar * ahs - chain_sum
    adisp =
        -2.0 * pi * rho_num * I1 * mix1 -
        pi * rho_num * mbar * C1 * I2 * mix2

    return (ares=ahc + adisp, Z=Z, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d3sum = 0.0
    @inbounds for i in eachindex(x)
        d = sigma[i] *
            (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        d3sum += x[i] * m[i] * d^3
    end
    rho_num = 6.0 * eta / (pi * d3sum)
    return rho_num * ANGSTROM3_PER_M3 / N_A
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho_mol = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    c = _core(T, rho_mol, x, m, sigma, epsilon, kij)
    return c.Z * rho_mol * R * T, rho_mol
end

function _bisect_eta(
    T, target_P, x, m, sigma, epsilon, kij, lo, hi
)
    lo, hi = minmax(lo, hi)
    flo = first(_pressure_at_eta(
        T, lo, x, m, sigma, epsilon, kij
    )) - target_P
    fhi = first(_pressure_at_eta(
        T, hi, x, m, sigma, epsilon, kij
    )) - target_P

    isfinite(flo) && isfinite(fhi) &&
    signbit(flo) != signbit(fhi) ||
        return NaN, false

    mid = 0.5 * (lo + hi)
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fmid = first(_pressure_at_eta(
            T, mid, x, m, sigma, epsilon, kij
        )) - target_P

        isfinite(fmid) || return NaN, false

        if abs(fmid) <= 1.0e-10 * max(target_P, 1.0) ||
           abs(hi - lo) <= 1.0e-13 * max(mid, 1.0e-8)
            return mid, true
        end

        if signbit(fmid) == signbit(flo)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end
    end

    return mid, true
end

function _phase_eta(T, P, x, m, sigma, epsilon, kij, phase)
    indices =
        phase == :liquid ?
        (length(ETA_GRID):-1:1) :
        (1:length(ETA_GRID))

    first_index = first(indices)
    previous_eta = ETA_GRID[first_index]
    previous_f = first(_pressure_at_eta(
        T, previous_eta, x, m, sigma, epsilon, kij
    )) - P

    first_point = true
    for index in indices
        if first_point
            first_point = false
            continue
        end

        eta = ETA_GRID[index]
        f = first(_pressure_at_eta(
            T, eta, x, m, sigma, epsilon, kij
        )) - P

        if isfinite(f) && isfinite(previous_f)
            if f == 0.0
                return eta, true
            elseif signbit(f) != signbit(previous_f)
                return _bisect_eta(
                    T, P, x, m, sigma, epsilon, kij,
                    previous_eta, eta
                )
            end
        end

        previous_eta = eta
        previous_f = f
    end

    return NaN, false
end

function _all_roots(T, P, x, m, sigma, epsilon, kij)
    roots = Float64[]
    previous_eta = ETA_GRID[1]
    previous_f = first(_pressure_at_eta(
        T, previous_eta, x, m, sigma, epsilon, kij
    )) - P

    @inbounds for q in 2:length(ETA_GRID)
        eta = ETA_GRID[q]
        f = first(_pressure_at_eta(
            T, eta, x, m, sigma, epsilon, kij
        )) - P

        if isfinite(f) && isfinite(previous_f)
            if f == 0.0
                push!(roots, eta)
            elseif signbit(f) != signbit(previous_f)
                root, ok = _bisect_eta(
                    T, P, x, m, sigma, epsilon, kij,
                    previous_eta, eta
                )
                ok && push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
           1.0e-8 * max(root, 1.0e-6)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _select_eta(T, P, x, m, sigma, epsilon, kij, phase)
    if phase == :vapor || phase == :liquid
        return _phase_eta(
            T, P, x, m, sigma, epsilon, kij, phase
        )
    end

    roots = _all_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if length(roots) == 1
        return roots[1], true
    end

    best_eta = roots[1]
    best_g = Inf

    for eta in roots
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        c = _core(T, rho, x, m, sigma, epsilon, kij)

        if isfinite(c.ares) && isfinite(c.Z) && c.Z > 0.0
            # Root-dependent part of g/(RT) at fixed T, P, and x.
            g = c.ares + c.Z - 1.0 - log(c.Z)
            if g < best_g
                best_g = g
                best_eta = eta
            end
        end
    end

    return best_eta, isfinite(best_g)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, core)
    n = length(x)

    if n == 1
        mu = core.ares + core.Z - 1.0
        return [mu - log(core.Z)]
    end

    derivatives = Vector{Float64}(undef, n)
    xp = copy(x)
    xm = copy(x)

    @inbounds for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp[k] = x[k] + h
        xm[k] = x[k] - h

        ap = _core(T, rho, xp, m, sigma, epsilon, kij).ares
        am = _core(T, rho, xm, m, sigma, epsilon, kij).ares

        derivatives[k] = (ap - am) / (2.0 * h)
        xp[k] = x[k]
        xm[k] = x[k]
    end

    weighted = sum(x .* derivatives)
    lnphi = Vector{Float64}(undef, n)

    @inbounds for k in 1:n
        mu =
            core.ares + core.Z - 1.0 +
            derivatives[k] - weighted
        lnphi[k] = mu - log(core.Z)
    end

    return lnphi
end

function _basic_state(T, P, x, m, sigma, epsilon, kij, phase)
    eta, ok = _select_eta(
        T, P, x, m, sigma, epsilon, kij, phase
    )
    ok || return nothing

    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    core = _core(T, rho, x, m, sigma, epsilon, kij)

    if !(isfinite(rho) && rho > 0.0 &&
         isfinite(core.Z) && core.Z > 0.0 &&
         isfinite(core.ares))
        return nothing
    end

    lnphi = _lnphi(
        T, rho, x, m, sigma, epsilon, kij, core
    )
    all(isfinite, lnphi) || return nothing

    return (rho=rho, core=core, lnphi=lnphi)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar
density. SI units are used except for `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    core = _core(T, rho, xv, mv, sv, ev, kv)
    good =
        isfinite(core.Z) && core.Z > 0.0 &&
        isfinite(core.ares)

    if !good
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    return (
        P_Pa=core.Z * rho * R * T,
        Z=core.Z,
        Ares_J_mol=R * T * core.ares,
        converged=true
    )
end

"""
    evaluate_state(
        T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase
    )

Solve a homogeneous non-associating PC-SAFT state. `phase` must be
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, kv = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    mw = _validate_molar_masses(
        molar_mass_g_mol, length(xv)
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))
    phase_symbol = Symbol(phase_name)

    state = _basic_state(
        T, P, xv, mv, sv, ev, kv, phase_symbol
    )

    if state === nothing
        nanvec = fill(NaN, length(xv))
        return (
            rho_mol_m3=NaN,
            molar_density_mol_m3=NaN,
            rho_kg_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanvec,
            phi=nanvec,
            converged=false
        )
    end

    rho = state.rho
    core = state.core

    # Five-point derivative of dimensionless ares at fixed density.
    dt = min(max(1.0e-3, 1.0e-4 * T), 0.2 * T)
    a_m2 = _core(
        T - 2.0 * dt, rho, xv, mv, sv, ev, kv
    ).ares
    a_m1 = _core(
        T - dt, rho, xv, mv, sv, ev, kv
    ).ares
    a_p1 = _core(
        T + dt, rho, xv, mv, sv, ev, kv
    ).ares
    a_p2 = _core(
        T + 2.0 * dt, rho, xv, mv, sv, ev, kv
    ).ares

    da_dT =
        (a_m2 - 8.0 * a_m1 + 8.0 * a_p1 - a_p2) /
        (12.0 * dt)

    Ares = R * T * core.ares
    Hres = R * T * (-T * da_dT + core.Z - 1.0)
    Sres = -R * (core.ares + T * da_dT)
    rho_mass = rho * sum(xv .* mw) / 1000.0
    phi = exp.(state.lnphi)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_kg_m3=rho_mass,
        mass_density_kg_m3=rho_mass,
        Z=core.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=state.lnphi,
        phi=phi,
        converged=true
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

_logistic(u) =
    u >= 0.0 ? inv(1.0 + exp(-u)) : exp(u) / (1.0 + exp(u))

_logit(y) = log(y) - log1p(-y)

function _vapor_ratio_residual(
    T, P, u, liquid, logit_x, m, sigma, epsilon, kij
)
    y1 = _logistic(clamp(u, -36.0, 36.0))
    y = [y1, 1.0 - y1]
    vapor = _basic_state(
        T, P, y, m, sigma, epsilon, kij, :vapor
    )
    vapor === nothing && return nothing

    delta_liquid = liquid.lnphi[1] - liquid.lnphi[2]
    delta_vapor = vapor.lnphi[1] - vapor.lnphi[2]
    q = u - logit_x - (delta_liquid - delta_vapor)

    isfinite(q) || return nothing
    return (q=q, y=y, vapor=vapor)
end

# At a specified pressure, solve the binary component-ratio
# equilibrium in logit space. This avoids the loss of convergence
# that successive K-value substitution can exhibit for asymmetric
# mixtures close to a vapor spinodal.
function _equilibrium_at_pressure(
    T, P, x, m, sigma, epsilon, kij, yseed
)
    liquid = _basic_state(
        T, P, x, m, sigma, epsilon, kij, :liquid
    )
    liquid === nothing && return nothing
    liquid.rho > 0.0 || return nothing

    x1 = x[1]
    0.0 < x1 < 1.0 || return nothing
    logit_x = _logit(x1)

    seed = clamp(yseed, 1.0e-14, 1.0 - 1.0e-14)
    u = clamp(_logit(seed), -32.0, 32.0)
    value = _vapor_ratio_residual(
        T, P, u, liquid, logit_x,
        m, sigma, epsilon, kij
    )

    # Safeguarded Newton iteration in the unconstrained logit
    # coordinate.
    if value !== nothing
        for _ in 1:35
            abs(value.q) <= 2.0e-11 && break

            h = 1.0e-4 * max(1.0, abs(u))
            plus = _vapor_ratio_residual(
                T, P, min(32.0, u + h), liquid, logit_x,
                m, sigma, epsilon, kij
            )
            minus = _vapor_ratio_residual(
                T, P, max(-32.0, u - h), liquid, logit_x,
                m, sigma, epsilon, kij
            )

            if plus === nothing || minus === nothing
                value = nothing
                break
            end

            derivative = (plus.q - minus.q) / (2.0 * h)
            if !(isfinite(derivative) && abs(derivative) > 1.0e-10)
                value = nothing
                break
            end

            step = clamp(value.q / derivative, -5.0, 5.0)
            accepted = false
            scale = 1.0

            for _ in 1:18
                trial_u = clamp(u - scale * step, -32.0, 32.0)
                trial = _vapor_ratio_residual(
                    T, P, trial_u, liquid, logit_x,
                    m, sigma, epsilon, kij
                )

                if trial !== nothing &&
                   abs(trial.q) < abs(value.q)
                    u = trial_u
                    value = trial
                    accepted = true
                    break
                end
                scale *= 0.5
            end

            if !accepted
                value = nothing
                break
            end
        end
    end

    # General fallback: locate all composition-ratio sign changes,
    # preferring the bracket nearest the continuation seed.
    if value === nothing || abs(value.q) > 2.0e-9
        seed_u = clamp(_logit(seed), -32.0, 32.0)
        brackets = Tuple{Float64,Float64,Float64,Float64}[]
        solved_values = Tuple{Float64,Any}[]

        previous_u = -32.0
        previous = _vapor_ratio_residual(
            T, P, previous_u, liquid, logit_x,
            m, sigma, epsilon, kij
        )

        for current_u in range(-32.0, 32.0, length=257)
            if current_u == -32.0
                continue
            end

            current = _vapor_ratio_residual(
                T, P, current_u, liquid, logit_x,
                m, sigma, epsilon, kij
            )

            if current !== nothing
                if abs(current.q) <= 2.0e-11
                    push!(solved_values, (current_u, current))
                elseif previous !== nothing &&
                       signbit(current.q) != signbit(previous.q)
                    push!(brackets, (
                        previous_u, current_u,
                        previous.q, current.q
                    ))
                end
            end

            previous_u = current_u
            previous = current
        end

        if !isempty(solved_values)
            selected = argmin(abs(item[1] - seed_u) for item in solved_values)
            u, value = solved_values[selected]
        elseif !isempty(brackets)
            selected = argmin(
                abs(0.5 * (item[1] + item[2]) - seed_u)
                for item in brackets
            )
            ulo, uhi, qlo, qhi = brackets[selected]

            for _ in 1:90
                u = 0.5 * (ulo + uhi)
                value = _vapor_ratio_residual(
                    T, P, u, liquid, logit_x,
                    m, sigma, epsilon, kij
                )
                value === nothing && return nothing

                if abs(value.q) <= 2.0e-11 ||
                   abs(uhi - ulo) <= 1.0e-12
                    break
                end

                if signbit(value.q) == signbit(qlo)
                    ulo = u
                    qlo = value.q
                else
                    uhi = u
                    qhi = value.q
                end
            end
        else
            return nothing
        end
    end

    value === nothing && return nothing
    abs(value.q) <= 2.0e-8 || return nothing

    y = value.y
    vapor = value.vapor
    liquid.rho > 1.000001 * vapor.rho ||
        return nothing

    # With the component-ratio equation satisfied, both component
    # fugacity residuals are equal. Either one is therefore the
    # scalar bubble-pressure residual.
    residual =
        log(x[1]) + liquid.lnphi[1] -
        log(y[1]) - vapor.lnphi[1]

    isfinite(residual) || return nothing

    return (
        residual=residual,
        y=y,
        rhoL=liquid.rho,
        rhoV=vapor.rho
    )
end

"""
    bubble_point(
        T_K, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

Calculate an isothermal binary bubble point. The inner binary
composition equilibrium is solved in logit space and the outer
pressure equation is bracketed in logarithmic pressure. If the
two-phase pressure interval is narrow, progressively finer pressure
grids are used.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, kv = _validate_common(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point supports exactly two components"
        ))
    _validate_molar_masses(molar_mass_g_mol, 2)
    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble-point mole fractions must be positive"
        ))

    bracket = nothing

    # A coarse pass is inexpensive for ordinary states. Progressively
    # finer passes resolve narrow metastable liquid/vapor overlap
    # intervals near mixture critical regions.
    for grid_count in (180, 720, 2400)
        pressures =
            exp.(range(log(10.0), log(2.0e8), length=grid_count))

        previous_P = NaN
        previous_r = NaN
        previous_y = clamp(x[1], 1.0e-12, 1.0 - 1.0e-12)
        previous_value = nothing

        for P in pressures
            value = _equilibrium_at_pressure(
                T, P, x, mv, sv, ev, kv, previous_y
            )

            if value !== nothing
                r = value.residual
                previous_y = value.y[1]

                if abs(r) < 2.0e-10
                    y = value.y ./ sum(value.y)
                    return (
                        P_Pa=P,
                        y_vapor=y,
                        rho_liquid_mol_m3=value.rhoL,
                        rho_vapor_mol_m3=value.rhoV,
                        converged=true
                    )
                end

                if isfinite(previous_r) &&
                   signbit(r) != signbit(previous_r)
                    bracket = (
                        previous_P, P,
                        previous_r, r,
                        previous_value, value
                    )
                    break
                end

                previous_P = P
                previous_r = r
                previous_value = value
            else
                previous_P = NaN
                previous_r = NaN
                previous_value = nothing
            end
        end

        bracket !== nothing && break
    end

    bracket === nothing && return _bubble_failure()

    p_lo, p_hi, r_lo, r_hi, value_lo, value_hi = bracket
    p_mid = sqrt(p_lo * p_hi)
    final_value = nothing

    for _ in 1:90
        p_mid = sqrt(p_lo * p_hi)
        weight =
            (log(p_mid) - log(p_lo)) /
            (log(p_hi) - log(p_lo))
        yseed =
            (1.0 - weight) * value_lo.y[1] +
            weight * value_hi.y[1]

        value = _equilibrium_at_pressure(
            T, p_mid, x, mv, sv, ev, kv, yseed
        )

        if value === nothing
            # Retry from each endpoint continuation before declaring
            # the pressure bracket unusable.
            value = _equilibrium_at_pressure(
                T, p_mid, x, mv, sv, ev, kv, value_lo.y[1]
            )
        end
        if value === nothing
            value = _equilibrium_at_pressure(
                T, p_mid, x, mv, sv, ev, kv, value_hi.y[1]
            )
        end
        value === nothing && return _bubble_failure()

        final_value = value
        r_mid = value.residual

        if abs(r_mid) < 2.0e-10 ||
           abs(p_hi - p_lo) <=
           1.0e-9 * max(p_mid, 1.0)
            break
        end

        if signbit(r_mid) == signbit(r_lo)
            p_lo = p_mid
            r_lo = r_mid
            value_lo = value
        else
            p_hi = p_mid
            r_hi = r_mid
            value_hi = value
        end
    end

    final_value === nothing &&
        return _bubble_failure()

    y = final_value.y ./ sum(final_value.y)
    good =
        isfinite(p_mid) && p_mid > 0.0 &&
        all(v -> isfinite(v) && v > 0.0, y) &&
        abs(sum(y) - 1.0) <= 1.0e-10 &&
        final_value.rhoL > final_value.rhoV > 0.0 &&
        abs(final_value.residual) <= 1.0e-7

    return (
        P_Pa=good ? p_mid : NaN,
        y_vapor=good ? y : [NaN, NaN],
        rho_liquid_mol_m3=
            good ? final_value.rhoL : NaN,
        rho_vapor_mol_m3=
            good ? final_value.rhoV : NaN,
        converged=good
    )
end

end