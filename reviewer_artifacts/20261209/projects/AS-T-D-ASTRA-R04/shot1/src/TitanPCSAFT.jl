module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20
const MIN_DENSITY_GAP = 1.0e-6

# Gross and Sadowski (2001), Table 1. Tuple indices correspond to i = 0:6.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
)

# This is a numerical search mesh, independent of component identities.
const ETA_GRID = sort!(unique(vcat(
    [0.0],
    collect(10.0 .^ range(-14.0, -1.0; length=96)),
    collect(range(0.0, ETA_MAX; length=401)),
)))

function _positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _nonnegative_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v >= 0.0 ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    return v
end

function _float_vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    v = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must contain real numbers convertible to Float64"))
    end
    all(isfinite, v) || throw(ArgumentError("$name must contain only finite values"))
    return v
end

function _parameters(x, m, sigma_A, epsilon_K, kij)
    xx = _float_vector(x, "x")
    mm = _float_vector(m, "m")
    ss = _float_vector(sigma_A, "sigma_A")
    ee = _float_vector(epsilon_K, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> 0.0 <= v <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must lie in [0, 1]"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be strictly positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be strictly positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions (number of components, number of components)"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers convertible to Float64"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must contain only finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(value, n)
    masses = _float_vector(value, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be strictly positive"))
    return masses
end

# No normalization, real-part extraction, or domain comparisons occur in this
# kernel. It therefore also supports complex-step derivatives at fixed density.
function _context(T, x, model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    s1 = sum(x[i] * model.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * model.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * model.m[i] * d[i]^3 for i in 1:n)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * ((mbar - 2.0) / mbar)
    ai = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    bi = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    S1 = zero(T + mbar)
    S2 = zero(T + mbar)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilonij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
                    (1.0 - model.kij[i, j])
        prefactor = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        eT = epsilonij / T
        S1 += prefactor * eT
        S2 += prefactor * eT^2
    end
    c = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3
    return (
        T=T, x=x, model=model, d=d, mbar=mbar, s1=s1, s2=s2, s3=s3,
        r12=s1 * s2 / (mbar * s3),
        r23=s2^3 / (mbar * s3^2),
        ai=ai, bi=bi, S1=S1, S2=S2, c=c,
        pressure_scale=R * T / c,
    )
end

function _real_context(T, x, model)
    ctx = _context(T, x, model)
    values = (ctx.mbar, ctx.s1, ctx.s2, ctx.s3, ctx.r12, ctx.r23,
              ctx.S1, ctx.S2, ctx.c, ctx.pressure_scale)
    all(isfinite, values) && all(isfinite, ctx.d) &&
        all(isfinite, ctx.ai) && all(isfinite, ctx.bi) &&
        ctx.c > 0.0 && ctx.pressure_scale > 0.0 ||
        throw(ArgumentError("parameters exceed the numerical range of the model"))
    return ctx
end

# Simultaneously evaluates I(eta) and d[eta I(eta)]/deta by Horner's rule.
function _integral(coefficients, eta)
    value = coefficients[7] + zero(eta)
    derivative = 7.0 * coefficients[7] + zero(eta)
    for j in 6:-1:1
        value = value * eta + coefficients[j]
        derivative = derivative * eta + j * coefficients[j]
    end
    return value, derivative
end

# Reduced residual Helmholtz energy and total compressibility factor.
function _az(ctx, eta)
    u = 1.0 - eta
    zeta2 = eta * ctx.s2 / ctx.s3

    # Algebraic form of A.6 without division by eta or density.
    ahs = 3.0 * ctx.r12 * eta / u +
          ctx.r23 * eta / u^2 +
          (ctx.r23 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * ctx.r12 * eta / u^2 +
          ctx.r23 * (3.0 * eta^2 - eta^3) / u^3

    chain_a = zero(eta + ctx.mbar)
    chain_z = zero(eta + ctx.mbar)
    for i in eachindex(ctx.x)
        halfd = ctx.d[i] / 2.0
        gm1 = eta / u + 3.0 * halfd * zeta2 / u^2 +
              2.0 * halfd^2 * zeta2^2 / u^3
        rho_dg = eta / u^2 +
                 halfd * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                 halfd^2 * (4.0 * zeta2^2 / u^3 +
                            6.0 * zeta2^2 * eta / u^4)
        weight = ctx.x[i] * (ctx.model.m[i] - 1.0)
        chain_a += weight * log1p(gm1)
        chain_z += weight * rho_dg / (1.0 + gm1)
    end
    ahc = ctx.mbar * ahs - chain_a
    zhc = ctx.mbar * zhs - chain_z

    C1 = inv(1.0 +
             ctx.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - ctx.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    C2 = -C1^2 * (
        ctx.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - ctx.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3)
    )
    I1, D1 = _integral(ctx.ai, eta)
    I2, D2 = _integral(ctx.bi, eta)
    number_density = 6.0 * eta / (pi * ctx.s3)
    adisp = -2.0 * pi * number_density * I1 * ctx.S1 -
            pi * number_density * ctx.mbar * C1 * I2 * ctx.S2
    zdisp = -2.0 * pi * number_density * D1 * ctx.S1 -
            pi * number_density * ctx.mbar * (C1 * D2 + C2 * eta * I2) * ctx.S2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, Z_hc=zhc, Z_disp=zdisp)
end

function _ares_at_density(T, rho_mol_m3, x, model)
    ctx = _context(T, x, model)
    return _az(ctx, rho_mol_m3 * ctx.c).a
end

_q(ctx, eta) = eta * _az(ctx, eta).Z
_pressure_eta(ctx, eta) = ctx.pressure_scale * _q(ctx, eta)

# Derivative of dimensionless pressure eta*Z, used to find spinodals.
function _dq(ctx, eta)
    values = _az(ctx, eta)
    zcomplex = _az(ctx, complex(eta, COMPLEX_STEP)).Z
    return values.Z + eta * imag(zcomplex) / COMPLEX_STEP
end

function _sorted_unique(values)
    sorted = sort!(collect(values))
    output = Float64[]
    for value in sorted
        if isempty(output) ||
           abs(value - output[end]) >
           128.0 * eps(Float64) * max(abs(value), abs(output[end]), 1.0e-12)
            push!(output, value)
        end
    end
    return output
end

function _bisect_scalar(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    for iteration in 1:90
        middle = left + 0.5 * (right - left)
        (middle == left || middle == right) && return middle
        fm = f(middle)
        fm == 0.0 && return middle
        if signbit(fm) == signbit(fl)
            left = middle
            fl = fm
        else
            right = middle
            fr = fm
        end
    end
    return left + 0.5 * (right - left)
end

function _golden_minimum(f, left, right)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = right - ratio * (right - left)
    d = left + ratio * (right - left)
    fc = f(c)
    fd = f(d)
    for iteration in 1:58
        if fc < fd
            right = d
            d = c
            fd = fc
            c = right - ratio * (right - left)
            fc = f(c)
        else
            left = c
            c = d
            fc = fd
            d = left + ratio * (right - left)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

# Pressure-independent subdivision into monotonic density intervals.
# Refining extrema of the pressure slope resolves narrow near-critical loops
# that could be missed by checking pressure signs on a fixed mesh alone.
function _topology(ctx)
    grid = copy(ETA_GRID)
    slopes = [_dq(ctx, eta) for eta in grid]
    all(isfinite, slopes) || return Float64[]
    extras = Float64[]
    for i in 2:(length(grid) - 1)
        margin = 1.0e-10 * max(1.0, abs(slopes[i - 1]), abs(slopes[i + 1]))
        if slopes[i] < min(slopes[i - 1], slopes[i + 1]) - margin
            push!(extras, _golden_minimum(e -> _dq(ctx, e), grid[i - 1], grid[i + 1]))
        elseif slopes[i] > max(slopes[i - 1], slopes[i + 1]) + margin
            push!(extras, _golden_minimum(e -> -_dq(ctx, e), grid[i - 1], grid[i + 1]))
        end
    end
    if !isempty(extras)
        grid = _sorted_unique(vcat(grid, extras))
        slopes = [_dq(ctx, eta) for eta in grid]
        all(isfinite, slopes) || return Float64[]
    end
    stationary = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0 && 0.0 < grid[i] < ETA_MAX
            push!(stationary, grid[i])
        end
        if signbit(slopes[i]) != signbit(slopes[i + 1])
            root = _bisect_scalar(e -> _dq(ctx, e), grid[i], grid[i + 1])
            0.0 < root < ETA_MAX && push!(stationary, root)
        end
    end
    return _sorted_unique(vcat([0.0], stationary, [ETA_MAX]))
end

function _refine_pressure(ctx, target, left, right)
    fl = _q(ctx, left) - target
    fr = _q(ctx, right) - target
    fl == 0.0 && return left
    fr == 0.0 && return right
    eta = if left == 0.0 && 0.0 < target < right
        target
    elseif left > 0.0 && right / left > 10.0
        sqrt(left * right)
    else
        left + 0.5 * (right - left)
    end
    best_eta = eta
    best_error = Inf
    for iteration in 1:110
        values = _az(ctx, eta)
        f = eta * values.Z - target
        abs(f) < best_error && (best_eta = eta; best_error = abs(f))
        tolerance = max(
            1.0e-11 * target,
            8.0 * eps(Float64) * abs(eta) *
            (1.0 + abs(values.Z_hc) + abs(values.Z_disp)),
        )
        abs(f) <= tolerance && return eta
        if signbit(f) == signbit(fl)
            left = eta
            fl = f
        else
            right = eta
            fr = f
        end
        slope = _dq(ctx, eta)
        candidate = eta - f / slope
        if !isfinite(candidate) || !(left < candidate < right)
            candidate = left + 0.5 * (right - left)
        end
        if candidate == eta || candidate == left || candidate == right
            candidate = left + 0.5 * (right - left)
            (candidate == eta || candidate == left || candidate == right) && break
        end
        eta = candidate
    end
    return best_eta
end

function _pressure_close(ctx, eta, P)
    calculated = _pressure_eta(ctx, eta)
    return isfinite(calculated) &&
           abs(calculated - P) <= 5.0e-8 * max(P, 1.0)
end

function _root_etas(ctx, P, topology=nothing)
    knots = topology === nothing ? _topology(ctx) : topology
    length(knots) >= 2 || return Float64[]
    target = P / ctx.pressure_scale
    isfinite(target) && target > 0.0 || return Float64[]
    candidates = Float64[]
    for i in 1:(length(knots) - 1)
        left, right = knots[i], knots[i + 1]
        fl = _q(ctx, left) - target
        fr = _q(ctx, right) - target
        isfinite(fl) && isfinite(fr) || continue
        if fl == 0.0
            push!(candidates, left)
        end
        if fr == 0.0
            push!(candidates, right)
        end
        if signbit(fl) != signbit(fr)
            push!(candidates, _refine_pressure(ctx, target, left, right))
        end
    end
    roots = Float64[]
    for eta in _sorted_unique(candidates)
        0.0 < eta <= ETA_MAX || continue
        values = _az(ctx, eta)
        slope = _dq(ctx, eta)
        if isfinite(values.a) && isfinite(values.Z) && values.Z > 0.0 &&
           isfinite(slope) && slope >= -1.0e-10 * max(1.0, abs(values.Z)) &&
           _pressure_close(ctx, eta, P)
            push!(roots, eta)
        end
    end
    return roots
end

function _gibbs_reduced(ctx, eta)
    values = _az(ctx, eta)
    return values.a + values.Z - 1.0 - log(values.Z)
end

# A.33: composition derivatives are unconstrained and at fixed number density.
# Differentiating A.4 itself includes -(m_k-1)*log(g_kk), absent in printed A.35.
function _chemical(ctx, eta)
    values = _az(ctx, eta)
    rho = eta / ctx.c
    gradient = zeros(length(ctx.x))
    for k in eachindex(ctx.x)
        xx = ComplexF64.(ctx.x)
        xx[k] += complex(0.0, COMPLEX_STEP)
        gradient[k] = imag(_ares_at_density(ctx.T, rho, xx, ctx.model)) / COMPLEX_STEP
    end
    weighted = sum(ctx.x .* gradient)
    mu = [values.a + values.Z - 1.0 + gradient[k] - weighted
          for k in eachindex(ctx.x)]
    lnphi = mu .- log(values.Z)
    return (a=values.a, Z=values.Z, rho=rho, lnphi=lnphi, mu=mu)
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN,
        lnphi=fill(NaN, n), mu_res_over_RT=fill(NaN, n),
        P_Pa=NaN, converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating homogeneous PC-SAFT equation at fixed molar
density. Inputs use SI except sigma_A (angstrom). Zero density is supported.
Returns P_Pa, total Z, Ares_J_mol, and converged.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    rho = _nonnegative_scalar(rho_mol_m3, "rho_mol_m3")
    xx, model = _parameters(x, m, sigma_A, epsilon_K, kij)
    ctx = _real_context(T, xx, model)
    eta = rho * ctx.c
    isfinite(eta) && 0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported physical domain"))
    values = _az(ctx, eta)
    P = rho * R * T * values.Z
    A = R * T * values.a
    if !all(isfinite, (P, values.Z, A))
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false, message="nonfinite equation-of-state result")
    end
    return (P_Pa=P, Z=values.Z, Ares_J_mol=A,
            converged=true, message="ok")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous state. phase is "vapor", "liquid", or "stable".
The stable option minimizes Gibbs energy over mechanically admissible
density roots at the supplied composition; it is not a composition flash.
Sres_J_mol_K uses the ideal gas at the same temperature and density.
Sres_PT_J_mol_K additionally reports the same-temperature-and-pressure
entropy departure, related by Gross and Sadowski Eq. A.47.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    xx, model = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    ctx = _real_context(T, xx, model)
    roots = _root_etas(ctx, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no admissible density root with pressure closure")
    eta = if phase_name == "vapor"
        roots[1]
    elseif phase_name == "liquid"
        roots[end]
    else
        energies = [_gibbs_reduced(ctx, root) for root in roots]
        roots[argmin(energies)]
    end
    chemical = _chemical(ctx, eta)
    hT = COMPLEX_STEP * T
    hT > 0.0 ||
        return _state_failure(length(xx), "temperature is below the derivative numerical range")
    da_dT = imag(_ares_at_density(
        complex(T, hT), chemical.rho, xx, model,
    )) / hT
    A = R * T * chemical.a
    H = R * T * (-T * da_dT + chemical.Z - 1.0)
    # The public entropy convention is Sres(T,rho) = -(partial Ares/partial T)_rho.
    # A.47 converts this to the entropy departure at the same T,P.
    S = R * (-chemical.a - T * da_dT)
    S_PT = S + R * log(chemical.Z)
    mass_density = chemical.rho * (sum(xx .* masses) * 1.0e-3)
    calculated_P = chemical.rho * R * T * chemical.Z
    if !all(isfinite, (chemical.rho, mass_density, chemical.Z, A, H, S, S_PT, calculated_P)) ||
       !all(isfinite, chemical.lnphi) || !all(isfinite, chemical.mu)
        return _state_failure(length(xx), "nonfinite thermodynamic property")
    end
    return (
        rho_mol_m3=chemical.rho, rho_mass_kg_m3=mass_density, Z=chemical.Z,
        Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
        Sres_PT_J_mol_K=S_PT,
        lnphi=chemical.lnphi, mu_res_over_RT=chemical.mu,
        P_Pa=calculated_P, converged=true, message="ok",
    )
end

function _saturation_at(ctx, topology, logP)
    P = exp(logP)
    isfinite(P) && P > 0.0 || return nothing
    roots = _root_etas(ctx, P, topology)
    length(roots) >= 2 || return nothing
    etaV, etaL = roots[1], roots[end]
    rhoV, rhoL = etaV / ctx.c, etaL / ctx.c
    rhoL > rhoV * (1.0 + MIN_DENSITY_GAP) || return nothing
    F = _gibbs_reduced(ctx, etaL) - _gibbs_reduced(ctx, etaV)
    isfinite(F) || return nothing
    return (P=P, logP=logP, F=F, rhoL=rhoL, rhoV=rhoV, etaL=etaL, etaV=etaV)
end

# Used for pure fluids and binary endpoints, never as a mixture saturation rule.
function _saturation(ctx, topology=_topology(ctx))
    length(topology) >= 4 || return nothing
    pmax = _pressure_eta(ctx, topology[2])
    pmin = max(0.0, _pressure_eta(ctx, topology[end - 1]))
    isfinite(pmax) && isfinite(pmin) && pmax > pmin && pmax > 0.0 ||
        return nothing
    width = pmax - pmin
    lower = pmin > 0.0 ? pmin + 1.0e-8 * width : pmax * 1.0e-12
    upper = pmax - 1.0e-8 * width
    0.0 < lower < upper || return nothing
    previous = nothing
    for logP in range(log(lower), log(upper); length=73)
        current = _saturation_at(ctx, topology, logP)
        if current === nothing
            previous = nothing
            continue
        end
        abs(current.F) <= 1.0e-10 && return current
        if previous !== nothing && signbit(previous.F) != signbit(current.F)
            left, right = previous.logP, current.logP
            fl = previous.F
            best = abs(previous.F) < abs(current.F) ? previous : current
            for iteration in 1:90
                middle = left + 0.5 * (right - left)
                trial = _saturation_at(ctx, topology, middle)
                trial === nothing && return nothing
                abs(trial.F) < abs(best.F) && (best = trial)
                abs(trial.F) <= 1.0e-10 && return trial
                if signbit(trial.F) == signbit(fl)
                    left = middle
                    fl = trial.F
                else
                    right = middle
                end
                right - left <= 1.0e-12 && break
            end
            return abs(best.F) <= 1.0e-8 ? best : nothing
        end
        previous = current
    end
    return nothing
end

# Computes both fractions directly, preserving trace fractions when 1-y rounds
# to zero. No clipping or subsequent alteration of derivative compositions.
function _binary_composition(u)
    if u >= 0.0
        t = exp(-u)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(u)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

_norminf(v) = max(abs(v[1]), abs(v[2]))

function _bubble_eval(ctxL, topologyL, logP, u;
                      vapor_ctx=nothing, vapor_topology=nothing)
    isfinite(logP) && isfinite(u) && abs(logP) < 700.0 && abs(u) < 700.0 ||
        return nothing
    P = exp(logP)
    rootsL = _root_etas(ctxL, P, topologyL)
    isempty(rootsL) && return nothing
    etaL = rootsL[end]
    if length(topologyL) > 2 && etaL <= topologyL[end - 1]
        return nothing
    end
    y = _binary_composition(u)
    all(v -> v > 0.0, y) || return nothing
    ctxV = vapor_ctx === nothing ? _context(ctxL.T, y, ctxL.model) : vapor_ctx
    topologyV = vapor_topology === nothing ? _topology(ctxV) : vapor_topology
    rootsV = _root_etas(ctxV, P, topologyV)
    isempty(rootsV) && return nothing
    etaV = rootsV[1]
    if length(topologyV) > 2 && etaV >= topologyV[2]
        return nothing
    end
    rhoL, rhoV = etaL / ctxL.c, etaV / ctxV.c
    rhoL > rhoV * (1.0 + MIN_DENSITY_GAP) || return nothing
    liquid = _chemical(ctxL, etaL)
    vapor = _chemical(ctxV, etaV)
    all(isfinite, liquid.lnphi) && all(isfinite, vapor.lnphi) || return nothing
    F = (
        log(ctxL.x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(ctxL.x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2],
    )
    all(isfinite, F) || return nothing
    return (
        logP=logP, u=u, P=P, y=y, F=F, rhoL=rhoL, rhoV=rhoV,
        vapor_ctx=ctxV, vapor_topology=topologyV,
    )
end

function _bubble_column(ctxL, topologyL, current, variable)
    for h in (2.0e-4, 5.0e-5, 1.0e-5)
        if variable == 1
            plus = _bubble_eval(ctxL, topologyL, current.logP + h, current.u;
                vapor_ctx=current.vapor_ctx, vapor_topology=current.vapor_topology)
            minus = _bubble_eval(ctxL, topologyL, current.logP - h, current.u;
                vapor_ctx=current.vapor_ctx, vapor_topology=current.vapor_topology)
        else
            plus = _bubble_eval(ctxL, topologyL, current.logP, current.u + h)
            minus = _bubble_eval(ctxL, topologyL, current.logP, current.u - h)
        end
        if plus !== nothing && minus !== nothing
            return ((plus.F[1] - minus.F[1]) / (2.0 * h),
                    (plus.F[2] - minus.F[2]) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.F[1] - current.F[1]) / h,
                    (plus.F[2] - current.F[2]) / h)
        elseif minus !== nothing
            return ((current.F[1] - minus.F[1]) / h,
                    (current.F[2] - minus.F[2]) / h)
        end
    end
    return nothing
end

function _bubble_solve(ctxL, topologyL, logP, u)
    current = _bubble_eval(ctxL, topologyL, logP, u)
    current === nothing && return nothing
    for iteration in 1:70
        error = _norminf(current.F)
        error <= 1.0e-8 && return (point=current, iterations=iteration - 1)
        colP = _bubble_column(ctxL, topologyL, current, 1)
        colY = _bubble_column(ctxL, topologyL, current, 2)
        (colP === nothing || colY === nothing) && return nothing
        j11, j21 = colP
        j12, j22 = colY
        all(isfinite, (j11, j12, j21, j22)) || return nothing
        f1, f2 = current.F
        determinant = j11 * j22 - j12 * j21
        directions = Tuple{Float64,Float64}[]
        threshold = 1.0e-12 * max(abs(j11 * j22) + abs(j12 * j21), 1.0e-20)
        if isfinite(determinant) && abs(determinant) > threshold
            push!(directions, (
                (-j22 * f1 + j12 * f2) / determinant,
                (j21 * f1 - j11 * f2) / determinant,
            ))
        end

        # Regularized least-squares directions provide a fallback near a
        # singular Newton Jacobian or when its full direction is not useful.
        aa = j11^2 + j21^2
        bb = j11 * j12 + j21 * j22
        cc = j12^2 + j22^2
        rhs1 = -(j11 * f1 + j21 * f2)
        rhs2 = -(j12 * f1 + j22 * f2)
        scale = max(aa, cc, 1.0e-12)
        for lambda in (1.0e-4, 1.0e-2, 1.0, 100.0)
            a = aa + lambda * scale
            c = cc + lambda * scale
            det = a * c - bb^2
            if isfinite(det) && det > 0.0
                push!(directions, ((rhs1 * c - bb * rhs2) / det,
                                   (a * rhs2 - bb * rhs1) / det))
            end
        end
        accepted = nothing
        for (deltaP, deltaY) in directions
            all(isfinite, (deltaP, deltaY)) || continue
            limiter = max(1.0, abs(deltaP) / 1.5, abs(deltaY) / 3.0)
            deltaP /= limiter
            deltaY /= limiter
            step = 1.0
            for backtrack in 1:18
                trial = _bubble_eval(ctxL, topologyL,
                    current.logP + step * deltaP, current.u + step * deltaY)
                if trial !== nothing &&
                   (_norminf(trial.F) < error * (1.0 - 1.0e-4 * step) ||
                    _norminf(trial.F) <= 1.0e-8)
                    accepted = trial
                    break
                end
                step *= 0.5
            end
            accepted !== nothing && break
        end
        accepted === nothing && return nothing
        current = accepted
    end
    return _norminf(current.F) <= 1.0e-8 ?
           (point=current, iterations=70) : nothing
end

function _add_seed!(seeds, P, u)
    isfinite(P) && P > 0.0 && isfinite(u) && abs(u) < 700.0 || return
    logP = log(P)
    abs(logP) < 700.0 || return
    for existing in seeds
        if abs(existing[1] - logP) < 1.0e-10 && abs(existing[2] - u) < 1.0e-10
            return
        end
    end
    push!(seeds, (logP, u))
    return
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, iterations=0, fugacity_residual=NaN, message=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary liquid-vapor equilibrium at prescribed liquid
composition. Returns pressure, normalized vapor composition, both molar
densities, and convergence status. Pure fluids and binary endpoints use
pure-fluid saturation. No result is marked converged without distinct
densities and fugacity closure.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    xx, model = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(xx)
    _masses(molar_mass_g_mol, n)
    ctxL = _real_context(T, xx, model)
    topologyL = _topology(ctxL)
    length(topologyL) >= 2 ||
        return _bubble_failure(n, "could not determine the density branches")

    if n == 1 || any(v -> v == 0.0, xx)
        saturation = _saturation(ctxL, topologyL)
        saturation === nothing &&
            return _bubble_failure(n, "no resolved pure-fluid liquid-vapor coexistence")
        return (
            P_Pa=saturation.P, y_vapor=copy(xx),
            rho_liquid_mol_m3=saturation.rhoL,
            rho_vapor_mol_m3=saturation.rhoV,
            converged=true, iterations=0,
            fugacity_residual=abs(saturation.F), message="ok",
        )
    end

    characteristic = zeros(2)
    for i in 1:2
        pure_model = (
            m=[model.m[i]], sigma=[model.sigma[i]],
            epsilon=[model.epsilon[i]], kij=zeros(1, 1),
        )
        pure_ctx = _real_context(T, [1.0], pure_model)
        pure_topology = _topology(pure_ctx)
        saturation = _saturation(pure_ctx, pure_topology)
        if saturation !== nothing
            characteristic[i] = saturation.P
        else
            estimate = 0.03 * pure_ctx.pressure_scale
            if length(pure_topology) > 2
                pmax = _pressure_eta(pure_ctx, pure_topology[2])
                isfinite(pmax) && pmax > 0.0 && (estimate = 0.6 * pmax)
            end
            characteristic[i] = max(estimate, 1.0e-12 * pure_ctx.pressure_scale)
        end
    end

    P0 = sum(xx .* characteristic)
    ux = log(xx[1]) - log(xx[2])
    u0 = ux + log(characteristic[1]) - log(characteristic[2])
    seeds = Tuple{Float64,Float64}[]
    for factor in (1.0, 0.5, 2.0, 0.1, 5.0)
        _add_seed!(seeds, P0 * factor, u0)
    end
    for u in (ux, ux + 2.5, ux - 2.5)
        _add_seed!(seeds, P0, u)
    end
    if length(topologyL) > 2
        pmax = _pressure_eta(ctxL, topologyL[2])
        if isfinite(pmax) && pmax > 0.0
            for factor in (0.1, 0.5, 0.9), u in (u0, ux + 2.5, ux - 2.5)
                _add_seed!(seeds, pmax * factor, u)
            end
        end
    end
    for u in (u0, ux + 2.5, ux - 2.5, ux + 6.0, ux - 6.0, 0.0)
        for factor in (1.0e-5, 1.0e-4, 1.0e-3, 0.01, 0.05, 0.2)
            _add_seed!(seeds, factor * ctxL.pressure_scale, u)
        end
    end

    for (logP, u) in seeds
        solution = _bubble_solve(ctxL, topologyL, logP, u)
        solution === nothing && continue
        point = solution.point
        y = point.y ./ sum(point.y)
        return (
            P_Pa=point.P, y_vapor=y,
            rho_liquid_mol_m3=point.rhoL,
            rho_vapor_mol_m3=point.rhoV,
            converged=true, iterations=solution.iterations,
            fugacity_residual=_norminf(point.F), message="ok",
        )
    end
    return _bubble_failure(n,
        "no distinct liquid-vapor solution satisfied the pressure and fugacity tolerances")
end

end