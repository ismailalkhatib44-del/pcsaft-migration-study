module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_PER_MOLAR = AVOGADRO * 1.0e-30
const CLOSE_PACKING = pi / (3.0 * sqrt(2.0))
const ETA_MAX = CLOSE_PACKING * (1.0 - 1.0e-9)

# Full precision coefficients from PERTPAR. The factors in B0/B1/B2
# convert the Fortran's stored coefficients to the I2 polynomial.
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

# Internal forward derivative scalar. It is used for exact chain-rule
# derivatives of the implemented equations, without external packages.
struct _D
    v::Float64
    d::Float64
end

_D(v::Real, d::Real) = _D(Float64(v), Float64(d))

Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d)
Base.:-(a::Real, b::_D) = _D(a - b.v, -b.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_D, b::Real) = _D(a.v * b, a.d * b)
Base.:*(a::Real, b::_D) = b * a
Base.:/(a::_D, b::_D) =
    _D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
Base.:/(a::Real, b::_D) = _D(a / b.v, -(a / b.v) * b.d / b.v)

function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0, 0.0)
    return _D(a.v^n, n * a.v^(n - 1) * a.d)
end

function Base.exp(a::_D)
    e = exp(a.v)
    return _D(e, e * a.d)
end

Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite values"))
    return result
end

function _positive_scalar(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    result = Float64(v)
    (isfinite(result) && result > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "T_K")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    xx = _vector(x, "x")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    (length(ss) == n && length(ee) == n && length(xx) == n) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("energy parameters must be positive"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ncomponents × ncomponents"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return temperature, xx, _Model(mm, ss, ee, kk)
end

function _masses(mw, n)
    values = _vector(mw, "molar_mass_g_mol")
    length(values) == n ||
        throw(ArgumentError("molar masses must follow the component order"))
    all(v -> v > 0.0, values) ||
        throw(ArgumentError("molar masses must be positive"))
    return values
end

# This kernel intentionally does not normalize x. Independent composition
# derivatives are required by Appendix A.33.
function _context(T, x, model)
    n = length(model.m)
    seed = 0.0 * T + 0.0 * x[1]
    diameter = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    c = fill(seed, 4)
    mbar = seed
    for i in 1:n
        xm = x[i] * model.m[i]
        mbar = mbar + xm
        for k in 0:3
            c[k + 1] = c[k + 1] + (pi / 6.0) * xm * diameter[i]^k
        end
    end
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 2.0) / mbar
    a = [A0[k] + f1 * A1[k] + f1 * f2 * A2[k] for k in 1:7]
    b = [B0[k] + f1 * B1[k] + f1 * f2 * B2[k] for k in 1:7]

    order1 = seed
    order2 = seed
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilonij = (1.0 - model.kij[i, j]) *
            sqrt(model.epsilon[i]) * sqrt(model.epsilon[j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        reduced_energy = epsilonij / T
        order1 = order1 + weight * reduced_energy
        order2 = order2 + weight * reduced_energy^2
    end
    q1 = c[2] * c[3] / (c[1] * c[4])
    q2 = c[3]^3 / (c[1] * c[4]^2)
    return (
        diameter=diameter, c=c, mbar=mbar, a=a, b=b,
        order1=order1, order2=order2, q1=q1, q2=q2
    )
end

function _poly(coefficients, eta)
    value = coefficients[7]
    for k in 6:-1:1
        value = value * eta + coefficients[k]
    end
    return value
end

# d(eta*I)/deta, using Horner evaluation and no negative powers at eta=0.
function _weighted_poly(coefficients, eta)
    value = 7.0 * coefficients[7]
    for k in 6:-1:1
        value = value * eta + k * coefficients[k]
    end
    return value
end

function _c1(eta, mbar)
    w = 1.0 - eta
    denominator = 1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / w^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (w * (2.0 - eta))^2
    # Corrected A.11: the complete expression is inverted.
    return 1.0 / denominator
end

function _c2(eta, mbar, c1)
    w = 1.0 - eta
    return -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / w^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (w * (2.0 - eta))^3
    )
end

# Reduced residual Helmholtz energy a = Ares/(nRT).
# Density is mol/m3; c contains density-independent angstrom moments.
function _ares(rho, context, x, model)
    number_density = rho * NUMBER_PER_MOLAR
    eta = number_density * context.c[4]
    zeta2 = number_density * context.c[3]
    w = 1.0 - eta

    # Algebraically identical to A.6, but finite at zero density.
    ahs = 3.0 * context.q1 * eta / w +
        context.q2 * eta / w^2 +
        (context.q2 - 1.0) * log1p(-eta)
    ahc = context.mbar * ahs
    for i in eachindex(x)
        half_d = 0.5 * context.diameter[i]
        gminus1 = eta / w + 3.0 * half_d * zeta2 / w^2 +
            2.0 * (half_d * zeta2)^2 / w^3
        ahc = ahc + x[i] * (1.0 - model.m[i]) * log1p(gminus1)
    end

    i1 = _poly(context.a, eta)
    i2 = _poly(context.b, eta)
    c1 = _c1(eta, context.mbar)
    adisp = -2.0 * pi * number_density * i1 * context.order1 -
        pi * number_density * context.mbar * c1 * i2 * context.order2
    return ahc + adisp
end

# A.24--A.31, evaluated without divisions by eta.
function _z_eta(eta, context, x, model)
    w = 1.0 - eta
    number_density = eta / context.c[4]
    zeta2 = number_density * context.c[3]
    zhs = eta / w + 3.0 * context.q1 * eta / w^2 +
        context.q2 * eta^2 * (3.0 - eta) / w^3
    zhc = context.mbar * zhs

    for i in eachindex(x)
        half_d = 0.5 * context.diameter[i]
        g = 1.0 / w + 3.0 * half_d * zeta2 / w^2 +
            2.0 * (half_d * zeta2)^2 / w^3
        rho_dg = eta / w^2 +
            half_d * (3.0 * zeta2 / w^2 + 6.0 * zeta2 * eta / w^3) +
            half_d^2 *
            (4.0 * zeta2^2 / w^3 + 6.0 * zeta2^2 * eta / w^4)
        zhc = zhc + x[i] * (1.0 - model.m[i]) * rho_dg / g
    end

    i2 = _poly(context.b, eta)
    j1 = _weighted_poly(context.a, eta)
    j2 = _weighted_poly(context.b, eta)
    c1 = _c1(eta, context.mbar)
    c2 = _c2(eta, context.mbar, c1)
    zdisp = -2.0 * pi * number_density * context.order1 * j1 -
        pi * number_density * context.mbar * context.order2 *
        (c1 * j2 + c2 * eta * i2)
    return 1.0 + zhc + zdisp
end

function _pressure_eta(eta, context, T, x, model)
    rho = eta / (NUMBER_PER_MOLAR * context.c[4])
    return R * T * rho * _z_eta(eta, context, x, model)
end

function _pressure_slope(eta, context, T, x, model)
    result = _pressure_eta(_D(eta, 1.0), context, T, x, model)
    return result.v, result.d
end

function _mu(T, rho, x, model, context)
    eta = rho * NUMBER_PER_MOLAR * context.c[4]
    a = _ares(rho, context, x, model)
    z = _z_eta(eta, context, x, model)
    ax = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xd = [_D(x[j], j == k ? 1.0 : 0.0) for j in eachindex(x)]
        cd = _context(T, xd, model)
        ax[k] = _ares(rho, cd, xd, model).d
    end
    weighted = sum(x .* ax)
    mu = [a + z - 1.0 + ax[k] - weighted for k in eachindex(x)]
    return (a=a, Z=z, mu=mu)
end

function _stationary(lo, hi, dlo, context, T, x, model)
    for iteration in 1:70
        mid = 0.5 * (lo + hi)
        _, derivative = _pressure_slope(mid, context, T, x, model)
        if derivative == 0.0 || hi - lo < 2.0e-14
            return mid
        end
        if (derivative > 0.0) == (dlo > 0.0)
            lo = mid
            dlo = derivative
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Partition the isotherm at its spinodals. Roots on increasing intervals
# are mechanically stable; all such intervals are retained.
function _curve(T, x, model)
    context = _context(T, x, model)
    grid = sort!(unique(vcat(
        [0.0],
        [10.0^(-12.0 + 10.0 * k / 80.0) for k in 0:80],
        [ETA_MAX * k / 640.0 for k in 1:640]
    )))
    extrema = Float64[]
    previous_eta = grid[1]
    _, previous_slope = _pressure_slope(previous_eta, context, T, x, model)
    isfinite(previous_slope) || error("nonfinite isotherm derivative")
    for eta in grid[2:end]
        _, slope = _pressure_slope(eta, context, T, x, model)
        isfinite(slope) || error("nonfinite isotherm derivative")
        if (previous_slope > 0.0 && slope < 0.0) ||
                (previous_slope < 0.0 && slope > 0.0)
            push!(extrema, _stationary(
                previous_eta, eta, previous_slope, context, T, x, model))
        elseif slope == 0.0
            push!(extrema, eta)
        end
        previous_eta = eta
        previous_slope = slope
    end
    bounds = sort!(unique(vcat([0.0], extrema, [ETA_MAX])))
    intervals = NamedTuple{(:lo, :hi, :plo, :phi),
        Tuple{Float64, Float64, Float64, Float64}}[]
    for k in 1:(length(bounds) - 1)
        lo, hi = bounds[k], bounds[k + 1]
        hi - lo > 1.0e-14 || continue
        _, slope = _pressure_slope(0.5 * (lo + hi), context, T, x, model)
        if slope > 0.0
            plo = _pressure_eta(lo, context, T, x, model)
            phi = _pressure_eta(hi, context, T, x, model)
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(intervals, (lo=lo, hi=hi, plo=plo, phi=phi))
            end
        end
    end
    return (context=context, intervals=intervals)
end

function _root(P, interval, context, T, x, model)
    lo, hi = interval.lo, interval.hi
    tolerance = max(1.0e-7, 2.0e-12 * P)
    abs(interval.plo - P) <= tolerance && return lo
    abs(interval.phi - P) <= tolerance && return hi
    eta = 0.5 * (lo + hi)
    for iteration in 1:100
        pressure, slope = _pressure_slope(eta, context, T, x, model)
        (isfinite(pressure) && isfinite(slope)) || return NaN
        residual = pressure - P
        abs(residual) <= tolerance && return eta
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        trial = eta - residual / slope
        if !isfinite(trial) || trial <= lo || trial >= hi
            trial = 0.5 * (lo + hi)
        end
        eta = trial
    end
    pressure = _pressure_eta(eta, context, T, x, model)
    return abs(pressure - P) <= tolerance ? eta : NaN
end

function _roots(P, curve, T, x, model)
    roots = Float64[]
    for interval in curve.intervals
        if interval.plo <= P <= interval.phi
            eta = _root(P, interval, curve.context, T, x, model)
            if isfinite(eta) && eta > 0.0
                if isempty(roots) || abs(eta - roots[end]) > 1.0e-12
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _gdim(eta, context, T, x, model)
    rho = eta / (NUMBER_PER_MOLAR * context.c[4])
    z = _z_eta(eta, context, x, model)
    return _ares(rho, context, x, model) + z - 1.0 - log(z)
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        phi=fill(NaN, n), lnphi=fill(NaN, n),
        converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density.
Zero density is allowed and returns the ideal-gas limit. Fixed-density
evaluation also permits negative pressures and unstable isotherm points.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    context = _context(T, xx, model)
    eta = rho * NUMBER_PER_MOLAR * context.c[4]
    eta < CLOSE_PACKING ||
        throw(DomainError(rho, "density exceeds the segment close-packing limit"))
    z = _z_eta(eta, context, xx, model)
    a = _ares(rho, context, xx, model)
    pressure, slope_eta = _pressure_slope(eta, context, T, xx, model)
    slope_rho = slope_eta * NUMBER_PER_MOLAR * context.c[4]
    ok = all(isfinite, (pressure, z, a, slope_rho))
    return (
        P_Pa=pressure, Z=z, Ares_J_mol=R * T * a,
        eta=eta, dP_drho=slope_rho,
        mechanically_stable=ok && slope_rho > 0.0,
        converged=ok,
        message=ok ? "fixed-density evaluation" : "nonfinite EOS result"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. Phase is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density.
Stable selects the lowest Gibbs energy among homogeneous density roots.

Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference
used in the supplied public table. Sres_PT_J_mol_K uses the
same-temperature, same-pressure reference of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "P_Pa")
    mw = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    try
        curve = _curve(T, xx, model)
        roots = _roots(P, curve, T, xx, model)
        isempty(roots) && return _failed_state(
            length(xx), "no mechanically stable density root in the physical domain")
        context = curve.context
        eta = if branch == "vapor"
            first(roots)
        elseif branch == "liquid"
            last(roots)
        else
            energies = [_gdim(e, context, T, xx, model) for e in roots]
            roots[argmin(energies)]
        end

        rho = eta / (NUMBER_PER_MOLAR * context.c[4])
        thermodynamics = _mu(T, rho, xx, model, context)
        a, z = thermodynamics.a, thermodynamics.Z
        z > 0.0 || return _failed_state(length(xx), "nonpositive compressibility")
        td = _context(_D(T, 1.0), xx, model)
        aT = _ares(rho, td, xx, model).d
        lnphi = thermodynamics.mu .- log(z)
        phi = exp.(lnphi)
        h = R * T * (-T * aT + z - 1.0)
        s_density = R * (-T * aT - a)
        s_pressure = s_density + R * log(z)
        g = R * T * (a + z - 1.0 - log(z))
        calculated_pressure = rho * R * T * z
        pressure_residual = abs(calculated_pressure - P) / P
        ok = pressure_residual <= 1.0e-9 &&
            all(isfinite, (rho, z, a, aT, h, s_density, s_pressure, g)) &&
            all(isfinite, lnphi) && all(isfinite, phi)
        ok || return _failed_state(length(xx), "state verification failed")
        return (
            rho_mol_m3=rho,
            mass_density_kg_m3=rho * sum(xx .* mw) * 1.0e-3,
            Z=z, Ares_J_mol=R * T * a, Hres_J_mol=h,
            Sres_J_mol_K=s_density, Sres_PT_J_mol_K=s_pressure,
            Gres_J_mol=g, phi=phi, lnphi=lnphi, eta=eta,
            pressure_residual=pressure_residual,
            density_roots_mol_m3=roots ./ (NUMBER_PER_MOLAR * context.c[4]),
            converged=true, message="homogeneous density root converged"
        )
    catch err
        return _failed_state(length(xx),
            "numerical state failure: " * sprint(showerror, err))
    end
end

function _failed_bubble(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _logistic_pair(u)
    if u >= 0.0
        e = exp(-u)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(u)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Solve directly in logarithmic densities and vapor log-odds.
# Chemical-potential residuals avoid log(Z), so negative-pressure
# intermediate iterates can be used without undefined fugacities.
function _bubble_residual(u, T, x, model, liquid_context, scale)
    all(isfinite, u) || return nothing
    (-700.0 < u[1] < 700.0 && -700.0 < u[2] < 700.0 &&
        abs(u[3]) < 100.0) || return nothing
    rho_l, rho_v = exp(u[1]), exp(u[2])
    rho_l > rho_v * (1.0 + 1.0e-6) || return nothing
    y = _logistic_pair(u[3])
    vapor_context = _context(T, y, model)
    eta_l = rho_l * NUMBER_PER_MOLAR * liquid_context.c[4]
    eta_v = rho_v * NUMBER_PER_MOLAR * vapor_context.c[4]
    (0.0 < eta_l < ETA_MAX && 0.0 < eta_v < ETA_MAX) || return nothing

    tl = _mu(T, rho_l, x, model, liquid_context)
    tv = _mu(T, rho_v, y, model, vapor_context)
    pl = R * T * rho_l * tl.Z
    pv = R * T * rho_v * tv.Z
    log_density_ratio = u[1] - u[2]
    residual = [
        (pl - pv) / scale,
        log(x[1]) - log(y[1]) + log_density_ratio + tl.mu[1] - tv.mu[1],
        log(x[2]) - log(y[2]) + log_density_ratio + tl.mu[2] - tv.mu[2]
    ]
    all(isfinite, residual) || return nothing
    return (
        residual=residual, pl=pl, pv=pv, rho_l=rho_l, rho_v=rho_v,
        y=y, eta_l=eta_l, eta_v=eta_v, vapor_context=vapor_context
    )
end

function _bubble_result(state, T, x, model, liquid_context, iterations)
    state.pl > 0.0 && state.pv > 0.0 || return nothing
    abs(state.pl - state.pv) <=
        max(1.0e-5, 2.0e-8 * max(state.pl, state.pv)) || return nothing
    maximum(abs.(state.residual[2:3])) < 2.0e-8 || return nothing
    state.rho_l > state.rho_v * (1.0 + 1.0e-5) || return nothing
    _, slope_l = _pressure_slope(
        state.eta_l, liquid_context, T, x, model)
    _, slope_v = _pressure_slope(
        state.eta_v, state.vapor_context, T, state.y, model)
    slope_l > 0.0 && slope_v > 0.0 || return nothing
    pressure = 0.5 * (state.pl + state.pv)
    return (
        P_Pa=pressure, y_vapor=state.y ./ sum(state.y),
        rho_liquid_mol_m3=state.rho_l, rho_vapor_mol_m3=state.rho_v,
        pressure_residual_liquid=abs(state.pl - pressure) / pressure,
        pressure_residual_vapor=abs(state.pv - pressure) / pressure,
        log_fugacity_residual=copy(state.residual[2:3]),
        iterations=iterations, converged=true,
        message="distinct mechanically stable phases in fugacity equilibrium"
    )
end

function _bubble_newton(initial, T, x, model, liquid_context, scale)
    u = copy(initial)
    for iteration in 1:90
        state = _bubble_residual(u, T, x, model, liquid_context, scale)
        state === nothing && return nothing
        residual = state.residual
        if maximum(abs.(residual)) < 1.0e-9
            return _bubble_result(state, T, x, model, liquid_context, iteration)
        end
        jacobian = Matrix{Float64}(undef, 3, 3)
        h = 1.0e-5
        for k in 1:3
            up, down = copy(u), copy(u)
            up[k] += h
            down[k] -= h
            rp = _bubble_residual(up, T, x, model, liquid_context, scale)
            rm = _bubble_residual(down, T, x, model, liquid_context, scale)
            if rp !== nothing && rm !== nothing
                jacobian[:, k] = (rp.residual .- rm.residual) ./ (2.0 * h)
            elseif rp !== nothing
                jacobian[:, k] = (rp.residual .- residual) ./ h
            elseif rm !== nothing
                jacobian[:, k] = (residual .- rm.residual) ./ h
            else
                return nothing
            end
        end
        all(isfinite, jacobian) || return nothing
        merit = sum(abs2, residual)
        accepted = false

        # Newton first; regularized least-squares steps provide a fallback
        # when the Jacobian is poorly conditioned near a phase boundary.
        for damping in (0.0, 1.0e-4, 1.0e-2, 1.0)
            step = try
                if damping == 0.0
                    -(jacobian \ residual)
                else
                    -((jacobian' * jacobian + damping * I) \
                        (jacobian' * residual))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            largest = maximum(abs.(step))
            largest > 2.0 && (step .*= 2.0 / largest)
            fraction = 1.0
            for reduction in 1:24
                trial_u = u .+ fraction .* step
                trial = _bubble_residual(
                    trial_u, T, x, model, liquid_context, scale)
                if trial !== nothing &&
                        sum(abs2, trial.residual) <
                        merit * (1.0 - 1.0e-4 * fraction)
                    u = trial_u
                    accepted = true
                    break
                end
                fraction *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _pure_bubble(T, x, model, curve)
    length(curve.intervals) >= 2 || return nothing
    vapor_branch = first(curve.intervals)
    liquid_branch = last(curve.intervals)
    lower = max(0.0, vapor_branch.plo, liquid_branch.plo)
    upper = min(vapor_branch.phi, liquid_branch.phi)
    upper > lower && upper > 0.0 || return nothing
    margin = (upper - lower) * 1.0e-9
    plo = lower > 0.0 ? lower + margin : max(1.0e-12, upper * 1.0e-12)
    phi = upper - margin
    0.0 < plo < phi || return nothing
    context = curve.context

    function difference(logpressure)
        p = exp(logpressure)
        ev = _root(p, vapor_branch, context, T, x, model)
        el = _root(p, liquid_branch, context, T, x, model)
        if !isfinite(ev) || !isfinite(el) || ev <= 0.0 || el <= ev
            return NaN, el, ev
        end
        return _gdim(el, context, T, x, model) -
            _gdim(ev, context, T, x, model), el, ev
    end

    previous_q = log(plo)
    previous_f, _, _ = difference(previous_q)
    bracket = nothing
    for k in 1:120
        q = log(plo) + k / 120.0 * (log(phi) - log(plo))
        f, _, _ = difference(q)
        if isfinite(f) && isfinite(previous_f) &&
                ((previous_f >= 0.0 && f <= 0.0) ||
                 (previous_f <= 0.0 && f >= 0.0))
            bracket = (previous_q, q, previous_f)
            break
        end
        previous_q, previous_f = q, f
    end
    bracket === nothing && return nothing
    qlo, qhi, flo = bracket
    for iteration in 1:100
        q = 0.5 * (qlo + qhi)
        f, el, ev = difference(q)
        isfinite(f) || return nothing
        if abs(f) < 1.0e-10
            rl = el / (NUMBER_PER_MOLAR * context.c[4])
            rv = ev / (NUMBER_PER_MOLAR * context.c[4])
            rl > rv * (1.0 + 1.0e-5) || return nothing
            p = exp(q)
            pl = _pressure_eta(el, context, T, x, model)
            pv = _pressure_eta(ev, context, T, x, model)
            return (
                P_Pa=p, y_vapor=copy(x),
                rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
                pressure_residual_liquid=abs(pl - p) / p,
                pressure_residual_vapor=abs(pv - p) / p,
                log_fugacity_residual=fill(f, length(x)),
                iterations=iteration, converged=true,
                message="pure-component saturation converged"
            )
        end
        if (f >= 0.0) == (flo >= 0.0)
            qlo, flo = q, f
        else
            qhi = q
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point from explicit parameters.
Endpoint compositions are treated as pure-component saturation.
A failed search returns converged=false and an explanatory message.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    try
        liquid_curve = _curve(T, x, model)
        isempty(liquid_curve.intervals) &&
            return _failed_bubble(length(x), "no stable liquid density interval")
        if length(x) == 1 || any(v -> v == 0.0, x)
            result = _pure_bubble(T, x, model, liquid_curve)
            return result === nothing ?
                _failed_bubble(length(x), "no distinct pure-fluid saturation found") :
                result
        end

        context = liquid_curve.context
        branch = last(liquid_curve.intervals)
        anchor_pressure = max(100.0,
            branch.plo + max(1.0, abs(branch.plo) * 1.0e-4))
        anchors = Float64[]
        if branch.plo < anchor_pressure < branch.phi
            eta = _root(anchor_pressure, branch, context, T, x, model)
            isfinite(eta) && eta > 0.0 && push!(anchors, eta)
        end
        append!(anchors, [0.45, 0.35, 0.25, 0.55, 0.15, 0.60])

        # Liquid chemical potentials generate ideal-vapor fugacity seeds.
        # Multiple densities/pressure factors allow supercritical light
        # components and mixtures without a zero-pressure liquid root.
        for anchor in unique(anchors)
            rho_anchor = anchor / (NUMBER_PER_MOLAR * context.c[4])
            tl = _mu(T, rho_anchor, x, model, context)
            logf = log.(x) .+ log(rho_anchor * R * T) .+ tl.mu
            all(isfinite, logf) || continue
            maximum_logf = maximum(logf)
            logguess = maximum_logf +
                log(sum(exp.(logf .- maximum_logf)))
            -650.0 < logguess < 650.0 || continue
            pressure_guess = exp(logguess)
            odds = logf[1] - logf[2]
            abs(odds) < 99.0 || continue
            yguess = _logistic_pair(odds)
            vapor_curve = _curve(T, yguess, model)

            for factor in (1.0, 0.5, 2.0, 0.2, 5.0)
                pseed = pressure_guess * factor
                isfinite(pseed) && pseed > 0.0 || continue
                liquid_roots = _roots(pseed, liquid_curve, T, x, model)
                rho_l = isempty(liquid_roots) ? rho_anchor :
                    last(liquid_roots) / (NUMBER_PER_MOLAR * context.c[4])
                vapor_roots = _roots(pseed, vapor_curve, T, yguess, model)
                rho_v = isempty(vapor_roots) ? NaN :
                    first(vapor_roots) /
                    (NUMBER_PER_MOLAR * vapor_curve.context.c[4])
                if !isfinite(rho_v) || rho_v >= 0.95 * rho_l
                    rho_v = min(
                        pseed / (R * T), 0.35 * rho_l,
                        0.12 / (NUMBER_PER_MOLAR * vapor_curve.context.c[4]))
                end
                rho_l > rho_v > 0.0 || continue
                initial = [log(rho_l), log(rho_v), odds]
                result = _bubble_newton(
                    initial, T, x, model, context, max(pseed, 1.0))
                result !== nothing && return result
            end
        end
        return _failed_bubble(2,
            "bounded bubble search found no distinct stable phase equilibrium")
    catch err
        return _failed_bubble(length(x),
            "numerical bubble failure: " * sprint(showerror, err))
    end
end

end