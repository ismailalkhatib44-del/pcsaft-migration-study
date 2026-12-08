module FrozenPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-9

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# A scalar second-order forward derivative. Derivatives, rather than
# truncated Taylor coefficients, are stored in d and dd.
struct D2
    v::Float64
    d::Float64
    dd::Float64
end

D2(v::Real) = D2(Float64(v), 0.0, 0.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:-(a::D2) = D2(-a.v, -a.d, -a.dd)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:*(a::D2, b::D2) =
    D2(a.v * b.v, a.d * b.v + a.v * b.d,
       a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)

function Base.inv(a::D2)
    v = inv(a.v)
    D2(v, -a.d * v^2, 2.0 * a.d^2 * v^3 - a.dd * v^2)
end

Base.:/(a::D2, b::D2) = a * inv(b)
Base.:+(a::D2, b::Real) = a + D2(b)
Base.:+(a::Real, b::D2) = D2(a) + b
Base.:-(a::D2, b::Real) = a - D2(b)
Base.:-(a::Real, b::D2) = D2(a) - b
Base.:*(a::D2, b::Real) = a * D2(b)
Base.:*(a::Real, b::D2) = D2(a) * b
Base.:/(a::D2, b::Real) = a / D2(b)
Base.:/(a::Real, b::D2) = D2(a) / b

function Base.:^(a::D2, n::Integer)
    n == 0 && return D2(1.0)
    n < 0 && return inv(a^(-n))
    result = D2(1.0)
    factor = a
    exponent = n
    while exponent > 0
        if isodd(exponent)
            result = result * factor
        end
        exponent = exponent ÷ 2
        if exponent > 0
            factor = factor * factor
        end
    end
    result
end

function Base.exp(a::D2)
    v = exp(a.v)
    D2(v, v * a.d, v * (a.dd + a.d^2))
end

function Base.log(a::D2)
    D2(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::D2)
    u = 1.0 + a.v
    D2(log1p(a.v), a.d / u, a.dd / u - (a.d / u)^2)
end

# Full precision constants from PERTPAR. The multipliers in B reproduce
# the coefficients of I2 itself, as in Table 1, rather than an integral
# of I2.
const A0 = (
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123)
const A1 = (
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323)
const A2 = (
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646)
const B0 = (
    0.72409469413165, 2.0 * 1.11913959304690,
    3.0 * -1.33419498282114, 4.0 * -5.25089420371162,
    5.0 * 5.37112827253230, 6.0 * 34.4252230677698,
    7.0 * -50.8003365888685)
const B1 = (
    -0.57554980753450, 2.0 * 0.34975477607218,
    3.0 * 1.29752244631769, 4.0 * -4.30386791194303,
    5.0 * 38.5344528930499, 6.0 * -26.9710769414608,
    7.0 * -23.6010990650801)
const B2 = (
    0.09768831158356, 2.0 * -0.12787874908050,
    3.0 * -3.05195205099107, 4.0 * 5.16051899359931,
    5.0 * -7.76088601041257, 6.0 * 15.6044623461691,
    7.0 * -4.23812936930675)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(value)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "temperature")
    composition = _vector(x, "x")
    segments = _vector(m, "m")
    diameters = _vector(sigma, "sigma_A")
    energies = _vector(epsilon, "epsilon_K")
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(segments) == n && length(diameters) == n &&
        length(energies) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v > 0.0, segments) ||
        throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, diameters) ||
        throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, energies) ||
        throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        interactions[i, i] = 0.0
        for j in 1:(i - 1)
            abs(interactions[i, j] - interactions[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (interactions[i, j] + interactions[j, i]) / 2.0
            interactions[i, j] = v
            interactions[j, i] = v
        end
    end
    temperature, composition, Model(segments, diameters, energies, interactions)
end

function _masses(masses, n)
    result = _vector(masses, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    all(v -> v > 0.0, result) ||
        throw(ArgumentError("molar masses must be positive"))
    result
end

# Temperature/composition context. This function deliberately does not
# normalize x: unconstrained composition derivatives are required by A.33.
function _context(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    c = ntuple(k -> (pi / 6.0) *
               sum(x[i] * model.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = ntuple(k -> A0[k] + f1 * A1[k] + f2 * A2[k], 7)
    b = ntuple(k -> B0[k] + f1 * B1[k] + f2 * B2[k], 7)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2.0
        epsilonij = sqrt(model.epsilon[i] * model.epsilon[j]) *
                    (1.0 - model.kij[i, j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        theta = epsilonij / T
        order1 = order1 + weight * theta
        order2 = order2 + weight * theta^2
    end
    (x=x, m=model.m, d=d, mbar=mbar, c=c,
     a=a, b=b, order1=order1, order2=order2)
end

function _polynomial(coefficients, eta)
    value = coefficients[7]
    for k in 6:-1:1
        value = value * eta + coefficients[k]
    end
    value
end

# Reduced residual Helmholtz energy, Ares/(N*k*T).
# rho is molecular number density in angstrom^-3.
# Density factors are cancelled algebraically in A.6, so rho=0 is regular.
function _helmholtz(rho, ctx)
    c0, c1, c2, c3 = ctx.c
    eta = rho * c3
    u = 1.0 - eta
    zeta2 = rho * c2
    ahs = 3.0 * rho * c1 * c2 / (c0 * u) +
          rho * c2^3 / (c0 * c3 * u^2) +
          (c2^3 / (c0 * c3^2) - 1.0) * log1p(-eta)
    chain = 0.0
    for i in eachindex(ctx.x)
        di = ctx.d[i]
        gminusone = eta / u + 1.5 * di * zeta2 / u^2 +
                    0.5 * (di * zeta2)^2 / u^3
        chain = chain - ctx.x[i] * (ctx.m[i] - 1.0) * log1p(gminusone)
    end
    i1 = _polynomial(ctx.a, eta)
    i2 = _polynomial(ctx.b, eta)
    # Reciprocal required by the supplied Fortran correction to A.11.
    cdisp = 1.0 / (
        1.0 + ctx.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - ctx.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2)
    dispersion = -2.0 * pi * rho * i1 * ctx.order1 -
                 pi * rho * ctx.mbar * cdisp * i2 * ctx.order2
    ctx.mbar * ahs + chain + dispersion
end

_scale(T, ctx) = R * T / (NUMBER_DENSITY_FACTOR * ctx.c[4])

# Pressure, dP/deta, reduced Helmholtz energy, and Z.
function _pd(T, ctx, eta::Float64)
    seed = D2(eta, 1.0, 0.0)
    a = _helmholtz(seed / ctx.c[4], ctx)
    z = 1.0 + eta * a.d
    scale = _scale(T, ctx)
    p = scale * eta * z
    dp = scale * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    (p, dp, a.v, z)
end

const ETA_GRID = sort!(unique!(vcat(
    [0.0],
    collect(10.0 .^ range(-13.0, log10(0.08); length=100)),
    collect(range(0.0001, ETA_MAX; length=900)))))

function _slope_zero(T, ctx, left, right)
    fl = _pd(T, ctx, left)[2]
    for iteration in 1:90
        middle = (left + right) / 2.0
        fm = _pd(T, ctx, middle)[2]
        if fm == 0.0 || right - left < 2.0e-14
            return middle
        end
        if signbit(fl) != signbit(fm)
            right = middle
        else
            left = middle
            fl = fm
        end
    end
    (left + right) / 2.0
end

# Resolve a potentially narrow negative-slope interval around a sampled
# local minimum. This improves branch detection near a critical point.
function _minimum_slope(T, ctx, left, right)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = right - ratio * (right - left)
    b = left + ratio * (right - left)
    fa = _pd(T, ctx, a)[2]
    fb = _pd(T, ctx, b)[2]
    for iteration in 1:55
        if fa < fb
            right = b
            b = a
            fb = fa
            a = right - ratio * (right - left)
            fa = _pd(T, ctx, a)[2]
        else
            left = a
            a = b
            fa = fb
            b = left + ratio * (right - left)
            fb = _pd(T, ctx, b)[2]
        end
    end
    fa < fb ? (a, fa) : (b, fb)
end

# Each tuple is (eta_low, eta_high, P_low, P_high) for a mechanically
# stable monotone branch. No density starting guess determines the phase.
function _branches(T, ctx)
    slopes = [_pd(T, ctx, e)[2] for e in ETA_GRID]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite EOS during density branch search"))
    cuts = Float64[0.0, ETA_MAX]
    for i in 1:(length(ETA_GRID) - 1)
        if slopes[i] == 0.0
            push!(cuts, ETA_GRID[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(cuts, _slope_zero(T, ctx, ETA_GRID[i], ETA_GRID[i + 1]))
        end
    end
    for i in 2:(length(ETA_GRID) - 1)
        if slopes[i] > 0.0 && slopes[i] < slopes[i - 1] &&
           slopes[i] < slopes[i + 1] &&
           slopes[i - 1] > 0.0 && slopes[i + 1] > 0.0
            location, value = _minimum_slope(
                T, ctx, ETA_GRID[i - 1], ETA_GRID[i + 1])
            if value < 0.0
                push!(cuts, _slope_zero(T, ctx, ETA_GRID[i - 1], location))
                push!(cuts, _slope_zero(T, ctx, location, ETA_GRID[i + 1]))
            end
        end
    end
    sort!(cuts)
    distinct = Float64[]
    for e in cuts
        if isempty(distinct) || e - distinct[end] > 5.0e-13
            push!(distinct, e)
        end
    end
    result = NTuple{4,Float64}[]
    for i in 1:(length(distinct) - 1)
        lo, hi = distinct[i], distinct[i + 1]
        if _pd(T, ctx, (lo + hi) / 2.0)[2] > 0.0
            plo = _pd(T, ctx, lo)[1]
            phi = _pd(T, ctx, hi)[1]
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(result, (lo, hi, plo, phi))
            end
        end
    end
    result
end

_pressure_tolerance(P) = max(2.0e-6, 2.0e-11 * P)

function _onbranch(T, P, ctx, branch)
    lo, hi, plo, phi = branch
    tolerance = _pressure_tolerance(P)
    if P < plo - tolerance || P > phi + tolerance
        return nothing
    end
    guess = P / _scale(T, ctx)
    eta = lo < guess < hi ? guess : (lo + hi) / 2.0
    best = eta
    besterror = Inf
    for iteration in 1:110
        pressure, slope, _, _ = _pd(T, ctx, eta)
        residual = pressure - P
        if abs(residual) < besterror
            best = eta
            besterror = abs(residual)
        end
        if abs(residual) <= tolerance && eta > 0.0
            return eta
        end
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = eta - residual / slope
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        if candidate == eta
            break
        end
        eta = candidate
    end
    besterror <= 5.0 * tolerance && best > 0.0 ? best : nothing
end

function _roots(T, P, ctx, branches)
    result = Float64[]
    for branch in branches
        eta = _onbranch(T, P, ctx, branch)
        if eta !== nothing
            push!(result, eta)
        end
    end
    result
end

function _composition_gradient(T, rho, x, model)
    n = length(x)
    result = zeros(n)
    for k in 1:n
        xd = [D2(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        result[k] = _helmholtz(rho, _context(T, xd, model)).d
    end
    result
end

function _fugacity(T, P, ctx, model, eta)
    rho = eta / (NUMBER_DENSITY_FACTOR * ctx.c[4])
    # Use the specified pressure at a converged root. This is particularly
    # useful for a liquid at very low positive pressure, where 1+Zres
    # suffers cancellation.
    z = P / (rho * R * T)
    rn = rho * NUMBER_DENSITY_FACTOR
    a = _helmholtz(rn, ctx)
    gradient = _composition_gradient(T, rn, ctx.x, model)
    weighted = sum(ctx.x[i] * gradient[i] for i in eachindex(ctx.x))
    common = a + z - 1.0 - log(z) - weighted
    lnphi = [common + gradient[i] for i in eachindex(ctx.x)]
    (rho=rho, Z=z, a=a, lnphi=lnphi)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating EOS at fixed molar density. Zero density is
supported as the ideal-gas limit. A negative calculated pressure can occur
inside the nonconvex EOS and is returned without modifying it.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    ctx = _context(T, composition, model)
    eta = rho * NUMBER_DENSITY_FACTOR * ctx.c[4]
    eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported fluid domain"))
    p, slope, a, z = _pd(T, ctx, eta)
    all(isfinite, (p, slope, a, z)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    (P_Pa=p, Z=z, Ares_J_mol=R * T * a,
     rho_mol_m3=rho, eta=eta,
     dP_drho_Pa_m3_mol=slope * NUMBER_DENSITY_FACTOR * ctx.c[4],
     mechanically_stable=slope > 0.0, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. "vapor" selects the lowest
density root, "liquid" the highest, and "stable" the root with minimum
Gibbs energy at the specified composition.

Sres_J_mol_K follows the supplied public table: the ideal reference has
the same T and density. Sres_TP_J_mol_K additionally supplies the residual
entropy relative to the ideal gas at the same T and P (paper A.48).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(composition))
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    requested = lowercase(string(phase))
    requested in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ctx = _context(T, composition, model)
    branches = _branches(T, ctx)
    roots = _roots(T, P, ctx, branches)
    isempty(roots) &&
        throw(ConvergenceError("no converged mechanically stable density root"))
    eta = roots[1]
    if requested == "liquid"
        eta = roots[end]
    elseif requested == "stable"
        energies = [
            _helmholtz(e / ctx.c[4], ctx) +
            P / ((e / (NUMBER_DENSITY_FACTOR * ctx.c[4])) * R * T) - 1.0 -
            log(P / ((e / (NUMBER_DENSITY_FACTOR * ctx.c[4])) * R * T))
            for e in roots]
        eta = roots[argmin(energies)]
    end
    fug = _fugacity(T, P, ctx, model, eta)
    rn = fug.rho * NUMBER_DENSITY_FACTOR
    derivative_T = _helmholtz(
        rn, _context(D2(T, 1.0, 0.0), composition, model)).d
    ares = R * T * fug.a
    hres = R * T * (-T * derivative_T + fug.Z - 1.0)
    sres_rho = R * (-T * derivative_T - fug.a)
    sres_tp = sres_rho + R * log(fug.Z)
    gres = R * T * (fug.a + fug.Z - 1.0 - log(fug.Z))
    ures = hres - R * T * (fug.Z - 1.0)
    all(isfinite, (fug.rho, fug.Z, ares, hres, sres_rho, sres_tp, gres)) &&
        all(isfinite, fug.lnphi) ||
        throw(ConvergenceError("nonfinite homogeneous-state property"))
    calculated_pressure = _pd(T, ctx, eta)[1]
    mean_mass = sum(composition .* masses)
    (T_K=T, P_Pa=P, P_calculated_Pa=calculated_pressure,
     rho_mol_m3=fug.rho, rho_kg_m3=fug.rho * mean_mass / 1000.0,
     Z=fug.Z, Ares_J_mol=ares, Hres_J_mol=hres,
     Sres_J_mol_K=sres_rho, Sres_TP_J_mol_K=sres_tp,
     Ures_J_mol=ures, Gres_J_mol=gres, lnphi=fug.lnphi,
     eta=eta, density_roots_mol_m3=
         roots ./ (NUMBER_DENSITY_FACTOR * ctx.c[4]),
     pressure_residual_Pa=calculated_pressure - P,
     phase=requested, converged=true)
end

function _logsumexp2(a, b)
    peak = max(a, b)
    peak + log(exp(a - peak) + exp(b - peak))
end

# Both fractions are computed explicitly to preserve a very dilute
# component even when the other fraction rounds to 1.
function _logistic_composition(w)
    if w >= 0.0
        e = exp(-w)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_failure(message, n)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

# At fixed pressure, solve the normalized vapor composition equation.
# Its scalar log-odds formulation also allows secant acceleration.
function _bubble_trial(T, logP, x, model, liquidctx, liquidbranches, seed)
    P = exp(logP)
    etaL = _onbranch(T, P, liquidctx, liquidbranches[end])
    etaL === nothing && return nothing
    liquid = _fugacity(T, P, liquidctx, model, etaL)
    n = length(x)
    if n == 1
        etaV = _onbranch(T, P, liquidctx, liquidbranches[1])
        etaV === nothing && return nothing
        vapor = _fugacity(T, P, liquidctx, model, etaV)
        liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
        return (logP=logP, L=liquid.lnphi[1] - vapor.lnphi[1],
                F=0.0, y=[1.0], rhoL=liquid.rho, rhoV=vapor.rho)
    end
    w = clamp(log(seed[1]) - log(seed[2]), -700.0, 700.0)
    previous_w = NaN
    previous_F = NaN
    for iteration in 1:75
        y = _logistic_composition(w)
        vaporctx = _context(T, y, model)
        vaporbranches = _branches(T, vaporctx)
        vaporroots = _roots(T, P, vaporctx, vaporbranches)
        isempty(vaporroots) && return nothing
        vapor = _fugacity(T, P, vaporctx, model, vaporroots[1])
        q1 = log(x[1]) + liquid.lnphi[1] - vapor.lnphi[1]
        q2 = log(x[2]) + liquid.lnphi[2] - vapor.lnphi[2]
        F = w - (q1 - q2)
        L = _logsumexp2(q1, q2)
        isfinite(F) && isfinite(L) || return nothing
        if abs(F) <= 2.0e-10
            liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
            return (logP=logP, L=L, F=F, y=y,
                    rhoL=liquid.rho, rhoV=vapor.rho)
        end
        step = -0.65 * F
        if isfinite(previous_F) && abs(w - previous_w) > 1.0e-12
            slope = (F - previous_F) / (w - previous_w)
            if isfinite(slope) && slope > 0.02
                step = -F / slope
            end
        end
        step = clamp(step, -3.0, 3.0)
        previous_w, previous_F = w, F
        w = clamp(w + step, -700.0, 700.0)
    end
    nothing
end

function _bubble_retry(T, logP, x, model, ctx, branches, seed)
    trial = _bubble_trial(T, logP, x, model, ctx, branches, seed)
    trial !== nothing && return trial
    length(x) == 1 && return nothing
    for alternative in (x, [0.99, 0.01], [0.01, 0.99])
        trial = _bubble_trial(T, logP, x, model, ctx, branches, alternative)
        trial !== nothing && return trial
    end
    nothing
end

function _bubble_result(trial)
    (P_Pa=exp(trial.logP), y_vapor=trial.y ./ sum(trial.y),
     rho_liquid_mol_m3=trial.rhoL, rho_vapor_mol_m3=trial.rhoV,
     fugacity_log_residual=max(abs(trial.L), abs(trial.F)),
     converged=true, message="distinct liquid and vapor roots; fugacities equal")
end

function _bubble_bracket(T, x, model, ctx, branches, left, right)
    lo, hi = left, right
    for iteration in 1:75
        abs(lo.L) <= 1.0e-9 && return _bubble_result(lo)
        abs(hi.L) <= 1.0e-9 && return _bubble_result(hi)
        middle = (lo.logP + hi.logP) / 2.0
        seed = (lo.y .+ hi.y) ./ 2.0
        trial = _bubble_retry(T, middle, x, model, ctx, branches, seed)
        trial === nothing &&
            return _bubble_failure("vapor-composition solve failed within bubble bracket",
                                   length(x))
        abs(trial.L) <= 1.0e-9 && return _bubble_result(trial)
        if signbit(trial.L) == signbit(lo.L)
            lo = trial
        else
            hi = trial
        end
    end
    _bubble_failure("bubble pressure did not converge", length(x))
end

function _find_bubble(T, x, model)
    ctx = _context(T, x, model)
    branches = _branches(T, ctx)
    isempty(branches) &&
        return _bubble_failure("no mechanically stable liquid branch", length(x))
    branch = branches[end]
    scale = _scale(T, ctx)
    minimum_pressure = max(0.0, branch[3])
    lower = minimum_pressure == 0.0 ? scale * 1.0e-15 :
        minimum_pressure + max(scale * 1.0e-12, minimum_pressure * 1.0e-10)
    upper = min(branch[4] * (1.0 - 1.0e-12), scale * 100.0)
    if !(isfinite(lower) && isfinite(upper) && 0.0 < lower < upper)
        return _bubble_failure("no positive pressure interval for bubble search", length(x))
    end
    previous = nothing
    seed = copy(x)
    for logP in range(log(lower), log(upper); length=110)
        trial = _bubble_retry(T, logP, x, model, ctx, branches, seed)
        if trial !== nothing
            abs(trial.L) <= 1.0e-9 && return _bubble_result(trial)
            if previous !== nothing && signbit(previous.L) != signbit(trial.L)
                return _bubble_bracket(T, x, model, ctx, branches, previous, trial)
            end
            previous = trial
            seed = trial.y
        elseif previous !== nothing
            # A coarse pressure step can pass the vapor spinodal.
            # Approach that boundary from the last distinct phase pair.
            high = logP
            lowtrial = previous
            for refinement in 1:32
                middle = (lowtrial.logP + high) / 2.0
                inner = _bubble_retry(
                    T, middle, x, model, ctx, branches, lowtrial.y)
                if inner === nothing
                    high = middle
                else
                    abs(inner.L) <= 1.0e-9 && return _bubble_result(inner)
                    if signbit(inner.L) != signbit(lowtrial.L)
                        return _bubble_bracket(
                            T, x, model, ctx, branches, lowtrial, inner)
                    end
                    lowtrial = inner
                end
            end
            return _bubble_failure(
                "distinct phase branch ended without a bubble-pressure bracket",
                length(x))
        end
    end
    _bubble_failure("no distinct liquid-vapor bubble point found", length(x))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal bubble point using equality of component fugacities.
Binary endpoint compositions are treated as pure-fluid saturation.
A failed or indistinguishable-phase calculation returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    try
        if length(x) == 2 && any(iszero, x)
            active = x[1] > 0.0 ? 1 : 2
            puremodel = Model([model.m[active]], [model.sigma[active]],
                              [model.epsilon[active]], zeros(1, 1))
            result = _find_bubble(T, [1.0], puremodel)
            if !result.converged
                return _bubble_failure(result.message, 2)
            end
            y = active == 1 ? [1.0, 0.0] : [0.0, 1.0]
            return (P_Pa=result.P_Pa, y_vapor=y,
                    rho_liquid_mol_m3=result.rho_liquid_mol_m3,
                    rho_vapor_mol_m3=result.rho_vapor_mol_m3,
                    fugacity_log_residual=result.fugacity_log_residual,
                    converged=true, message=result.message)
        end
        _find_bubble(T, x, model)
    catch error
        if error isa ConvergenceError || error isa DomainError ||
           error isa OverflowError
            return _bubble_failure(sprint(showerror, error), length(x))
        end
        rethrow()
    end
end

end