module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1.0e-9

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A scalar forward derivative. It is used for temperature, unconstrained
# composition, and pressure derivatives, without numerical differencing.
struct Dual <: Number
    v::Float64
    d::Float64
end
Dual(v::Real, d::Real) = Dual(Float64(v), Float64(d))
Base.zero(::Type{Dual}) = Dual(0.0, 0.0)
Base.zero(::Dual) = zero(Dual)
Base.one(::Type{Dual}) = Dual(1.0, 0.0)
Base.one(::Dual) = one(Dual)
Base.:+(a::Dual, b::Dual) = Dual(a.v + b.v, a.d + b.d)
Base.:+(a::Dual, b::Real) = Dual(a.v + b, a.d)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual) = Dual(-a.v, -a.d)
Base.:-(a::Dual, b::Dual) = Dual(a.v - b.v, a.d - b.d)
Base.:-(a::Dual, b::Real) = Dual(a.v - b, a.d)
Base.:-(a::Real, b::Dual) = Dual(a - b.v, -b.d)
Base.:*(a::Dual, b::Dual) = Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::Dual, b::Real) = Dual(a.v * b, a.d * b)
Base.:*(a::Real, b::Dual) = b * a
Base.:/(a::Dual, b::Dual) = Dual(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::Dual, b::Real) = Dual(a.v / b, a.d / b)
Base.:/(a::Real, b::Dual) = Dual(a / b.v, -a * b.d / b.v^2)
Base.inv(a::Dual) = 1.0 / a
function Base.:^(a::Dual, n::Integer)
    n == 0 && return one(a)
    return Dual(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.literal_pow(::typeof(^), a::Dual, ::Val{n}) where {n} = a^n
Base.exp(a::Dual) = Dual(exp(a.v), exp(a.v) * a.d)
Base.log(a::Dual) = Dual(log(a.v), a.d / a.v)
Base.log1p(a::Dual) = Dual(log1p(a.v), a.d / (1 + a.v))
_value(a::Dual) = a.v
_value(a::Real) = a

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) || throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(value))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "T_K")
    composition = _vector(x, "x")
    n = length(composition)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0, composition) || throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(composition)
    sx > 0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$name has an inconsistent length"))
        all(t -> t > 0, v) || throw(ArgumentError("$name must be positive"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(collect(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return temperature, composition, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    result = _vector(mass, "molar_mass_g_mol")
    length(result) == n || throw(ArgumentError("molar masses have an inconsistent length"))
    all(v -> v > 0, result) || throw(ArgumentError("molar masses must be positive"))
    return result
end

# Prepare quantities independent of density. This function also accepts a
# differentiated T or differentiated, independently varied mole fractions.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    s0 = zero(T + x[1])
    s1 = zero(s0)
    s2 = zero(s0)
    s3 = zero(s0)
    for i in 1:n
        w = x[i] * p.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    aa = ntuple(i -> A[i][1] + f1 * A[i][2] + f2 * A[i][3], 7)
    bb = ntuple(i -> B[i][1] + f1 * B[i][2] + f2 * B[i][3], 7)
    S1 = zero(s0)
    S2 = zero(s0)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        S1 += w * eij
        S2 += w * eij^2
    end
    chain = [x[i] * (p.m[i] - 1) for i in 1:n]
    scale = (pi / 6) * NA * ANGSTROM3 * s3
    return (; T, x, d, s0, s1, s2, s3, aa, bb, S1, S2, chain, scale)
end

# Reduced residual Helmholtz energy and total compressibility factor.
# Moment ratios eliminate removable singularities at zero density.
function _core(c, eta)
    u = 1 - eta
    r1 = c.s1 * c.s2 / (c.s0 * c.s3)
    r2 = c.s2^3 / (c.s0 * c.s3^2)
    ahs = 3 * r1 * eta / u + r2 * eta / u^2 + (r2 - 1) * log1p(-eta)
    zhs = eta / u + 3 * r1 * eta / u^2 + r2 * eta^2 * (3 - eta) / u^3
    ahc = c.s0 * ahs
    zhc = c.s0 * zhs
    zeta2 = eta * c.s2 / c.s3
    for i in eachindex(c.d)
        h = c.d[i] / 2
        gm1 = eta / u + 3 * h * zeta2 / u^2 + 2 * h^2 * zeta2^2 / u^3
        rhodg = eta / u^2 +
            h * (3 * zeta2 / u^2 + 6 * zeta2 * eta / u^3) +
            h^2 * (4 * zeta2^2 / u^3 + 6 * zeta2^2 * eta / u^4)
        ahc -= c.chain[i] * log1p(gm1)
        zhc -= c.chain[i] * rhodg / (1 + gm1)
    end

    I1 = zero(eta + c.s0)
    I2 = zero(I1)
    J1 = zero(I1)
    J2 = zero(I1)
    for i in 7:-1:1
        I1 = I1 * eta + c.aa[i]
        I2 = I2 * eta + c.bb[i]
        J1 = J1 * eta + i * c.aa[i]
        J2 = J2 * eta + i * c.bb[i]
    end
    C1 = 1 / (1 + c.s0 * (8 * eta - 2 * eta^2) / u^4 +
        (1 - c.s0) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (u^2 * (2 - eta)^2))
    C2 = -C1^2 * (
        c.s0 * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.s0) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3))
    number_density = eta / ((pi / 6) * c.s3)
    adisp = -2 * pi * number_density * I1 * c.S1 -
        pi * number_density * c.s0 * C1 * I2 * c.S2
    zdisp = -2 * pi * number_density * J1 * c.S1 -
        pi * number_density * c.s0 * (C1 * J2 + C2 * eta * I2) * c.S2
    return (a = ahc + adisp, Z = 1 + zhc + zdisp)
end

_pressure(c, eta) = R * c.T * (eta / c.scale) * _core(c, eta).Z
_slope(c, eta) = _pressure(c, Dual(eta, 1.0)).d

const ETA_GRID = Tuple(sort!(unique!(vcat(
    [0.0],
    exp.(range(log(1.0e-12), log(0.005); length = 100)),
    collect(range(0.005, ETA_MAX; length = 801)),
))))

function _bisect_slope(c, lo, hi)
    flo = _slope(c, lo)
    for iteration in 1:75
        mid = (lo + hi) / 2
        fm = _slope(c, mid)
        if fm == 0 || hi - lo < 4.0e-15
            return mid
        end
        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Refine a sampled local minimum of dP/deta. This can reveal a narrow
# spinodal pair close to a critical point that a uniform sign scan misses.
function _minimum_slope(c, lo, hi)
    q = (sqrt(5.0) - 1) / 2
    a = hi - q * (hi - lo)
    b = lo + q * (hi - lo)
    fa = _slope(c, a)
    fb = _slope(c, b)
    for iteration in 1:48
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - q * (hi - lo)
            fa = _slope(c, a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + q * (hi - lo)
            fb = _slope(c, b)
        end
    end
    return fa < fb ? (a, fa) : (b, fb)
end

function _isotherm(c)
    slopes = [_slope(c, eta) for eta in ETA_GRID]
    all(isfinite, slopes) || error("Nonfinite pressure derivative on the density search interval")
    stationary = Float64[]
    for i in 1:(length(ETA_GRID) - 1)
        if slopes[i] == 0
            push!(stationary, ETA_GRID[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(stationary, _bisect_slope(c, ETA_GRID[i], ETA_GRID[i + 1]))
        end
    end
    for i in 2:(length(ETA_GRID) - 1)
        if 0 < slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            em, fm = _minimum_slope(c, ETA_GRID[i - 1], ETA_GRID[i + 1])
            if fm < 0
                push!(stationary, _bisect_slope(c, ETA_GRID[i - 1], em))
                push!(stationary, _bisect_slope(c, em, ETA_GRID[i + 1]))
            end
        end
    end
    sort!(stationary)
    bounds = Float64[0.0]
    for eta in stationary
        if eta > bounds[end] + 1.0e-12 && eta < ETA_MAX - 1.0e-12
            push!(bounds, eta)
        end
    end
    push!(bounds, ETA_MAX)
    windows = NamedTuple{(:lo, :hi, :pmin, :pmax), NTuple{4, Float64}}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        if _slope(c, (lo + hi) / 2) > 0
            plo = _pressure(c, lo)
            phi = _pressure(c, hi)
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(windows, (lo = lo, hi = hi, pmin = plo, pmax = phi))
            end
        end
    end
    return windows
end

function _solve_eta(c, P, lo, hi)
    plo, phi = _pressure(c, lo), _pressure(c, hi)
    plo <= P <= phi || return nothing
    fraction = clamp((P - plo) / (phi - plo), 0.001, 0.999)
    eta = lo + fraction * (hi - lo)
    tolerance = max(1.0e-7, 2.0e-11 * P)
    for iteration in 1:110
        pd = _pressure(c, Dual(eta, 1.0))
        residual = pd.v - P
        abs(residual) <= tolerance && return eta
        if residual > 0
            hi = eta
        else
            lo = eta
        end
        trial = eta - residual / pd.d
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo + hi) / 2
        end
        if trial == eta
            break
        end
        eta = trial
    end
    candidates = (lo, eta, hi)
    errors = map(e -> abs(_pressure(c, e) - P), candidates)
    best = candidates[argmin(errors)]
    return minimum(errors) <= max(1.0e-5, 2.0e-9 * P) ? best : nothing
end

function _density_roots(c, P, windows)
    roots = Float64[]
    for w in windows
        if w.pmin <= P <= w.pmax
            eta = _solve_eta(c, P, w.lo, w.hi)
            if eta !== nothing && eta > 0 && _slope(c, eta) > 0 &&
                    _core(c, eta).Z > 0
                if isempty(roots) || abs(eta - roots[end]) > 1.0e-11
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _fugacity(c, eta, p)
    q = _core(c, eta)
    rho = eta / c.scale
    n = length(c.x)
    gradient = Vector{Float64}(undef, n)
    for k in 1:n
        xd = [Dual(c.x[i], i == k ? 1.0 : 0.0) for i in 1:n]
        cd = _prepare(c.T, xd, p)
        gradient[k] = _core(cd, rho * cd.scale).a.d
    end
    weighted = sum(c.x[i] * gradient[i] for i in 1:n)
    mu = [q.a + q.Z - 1 + gradient[i] - weighted for i in 1:n]
    lnphi = [v - log(q.Z) for v in mu]
    return (; eta, rho, a = q.a, Z = q.Z, mu, lnphi)
end

function _phase_at(c, P, windows, phase, p)
    roots = _density_roots(c, P, windows)
    isempty(roots) && return nothing
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        gibbs = map(roots) do eta
            q = _core(c, eta)
            q.a + q.Z - 1 - log(q.Z)
        end
        argmin(gibbs)
    end
    s = _fugacity(c, roots[index], p)
    return merge(s, (
        pressure_residual = abs(_pressure(c, s.eta) - P) / P,
        roots_found = length(roots),
    ))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state at an explicit molar density.
Zero density returns the ideal-gas limit. Negative pressures on unstable
parts of an isotherm are returned as equation-of-state values.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _prepare(T, composition, p)
    eta = rho * c.scale
    0 <= eta < ETA_MAX || throw(DomainError(eta, "packing fraction is outside the physical search domain"))
    q = _core(c, eta)
    P = rho * R * T * q.Z
    all(isfinite, (P, q.Z, q.a)) || error("Nonfinite equation-of-state result")
    return (
        P_Pa = P,
        Z = q.Z,
        Ares_J_mol = R * T * q.a,
        eta = eta,
        converged = true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve the homogeneous density for phase "stable", "vapor", or "liquid".
The stable choice minimizes homogeneous molar Gibbs energy among
mechanically stable roots.

Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference,
matching the supplied public entropy table. Sres_TP_J_mol_K uses the
same-temperature, same-pressure ideal-gas reference of equation A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase)
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    T, composition, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(composition))
    c = _prepare(T, composition, p)
    windows = _isotherm(c)
    s = _phase_at(c, P, windows, phase, p)
    s === nothing && error("No converged mechanically stable density root in 0 < eta < $ETA_MAX")

    cd = _prepare(Dual(T, 1.0), composition, p)
    aT = _core(cd, s.rho * cd.scale).a.d
    Ares = R * T * s.a
    Hres = R * T * (-T * aT + s.Z - 1)
    Sres = -R * (s.a + T * aT)
    all(isfinite, (Ares, Hres, Sres)) && all(isfinite, s.lnphi) ||
        error("Nonfinite residual property")
    return (
        rho_mol_m3 = s.rho,
        rho_mass_kg_m3 = s.rho * sum(composition .* masses) / 1000,
        Z = s.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        Sres_TP_J_mol_K = Sres + R * log(s.Z),
        Gres_J_mol = R * T * (s.a + s.Z - 1 - log(s.Z)),
        lnphi = s.lnphi,
        mu_res_over_RT = s.mu,
        eta = s.eta,
        pressure_residual = s.pressure_residual,
        roots_found = s.roots_found,
        converged = true,
    )
end

_logsum(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

function _vapor_composition(t)
    if t >= 0
        e = exp(-t)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(t)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

function _bubble_evaluate(T, x, p, lc, lw, logP, t)
    isfinite(logP) && isfinite(t) && abs(logP) < 700 && abs(t) < 700 ||
        return nothing
    P = exp(logP)
    y = _vapor_composition(t)
    liquid = _phase_at(lc, P, lw, "liquid", p)
    liquid === nothing && return nothing
    vc = _prepare(T, y, p)
    vapor = _phase_at(vc, P, _isotherm(vc), "vapor", p)
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * (1 + 1.0e-5) || return nothing
    F = [
        log(x[i]) + liquid.lnphi[i] - log(y[i]) - vapor.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, F) || return nothing
    return (; P, y, liquid, vapor, F, norm = maximum(abs.(F)))
end

function _bubble_result(s, iterations)
    return (
        P_Pa = s.P,
        y_vapor = s.y ./ sum(s.y),
        rho_liquid_mol_m3 = s.liquid.rho,
        rho_vapor_mol_m3 = s.vapor.rho,
        pressure_residual_liquid = s.liquid.pressure_residual,
        pressure_residual_vapor = s.vapor.pressure_residual,
        fugacity_log_residual = s.F,
        iterations = iterations,
        converged = true,
    )
end

function _bubble_failure(message)
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        message = message,
    )
end

# Newton in log pressure and log(y1/y2), with bounded steps and a residual
# line search. Density roots are solved independently at every trial.
function _bubble_newton(T, x, p, lc, lw, initial_logP, initial_t)
    logP, t = initial_logP, initial_t
    current = _bubble_evaluate(T, x, p, lc, lw, logP, t)
    current === nothing && return nothing
    for iteration in 1:55
        current.norm < 2.0e-8 && return _bubble_result(current, iteration)
        h = 1.0e-4
        J = zeros(2, 2)
        valid = true
        for j in 1:2
            dp = j == 1 ? h : 0.0
            dt = j == 2 ? h : 0.0
            plus = _bubble_evaluate(T, x, p, lc, lw, logP + dp, t + dt)
            minus = _bubble_evaluate(T, x, p, lc, lw, logP - dp, t - dt)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.F .- minus.F) ./ (2 * h)
            elseif plus !== nothing
                J[:, j] = (plus.F .- current.F) ./ h
            elseif minus !== nothing
                J[:, j] = (current.F .- minus.F) ./ h
            else
                valid = false
                break
            end
        end
        f1, f2 = current.F
        det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        steps = Tuple{Float64, Float64}[]
        if valid && isfinite(det) && abs(det) > 1.0e-12
            dp = (-J[2, 2] * f1 + J[1, 2] * f2) / det
            dt = (J[2, 1] * f1 - J[1, 1] * f2) / det
            if isfinite(dp) && isfinite(dt)
                limiter = max(1.0, abs(dp) / 1.2, abs(dt) / 2.5)
                push!(steps, (dp / limiter, dt / limiter))
            end
        end

        # Successive-substitution direction is a useful fallback when the
        # Newton Jacobian is nearly singular or a branch ends.
        q1 = log(x[1]) + current.liquid.lnphi[1] - current.vapor.lnphi[1]
        q2 = log(x[2]) + current.liquid.lnphi[2] - current.vapor.lnphi[2]
        dp = _logsum(q1, q2)
        dt = q1 - q2 - t
        limiter = max(1.0, abs(dp), abs(dt) / 2.0)
        push!(steps, (dp / limiter, dt / limiter))

        accepted = false
        for (dp, dt) in steps
            alpha = 1.0
            for backtrack in 1:18
                trial = _bubble_evaluate(T, x, p, lc, lw,
                    logP + alpha * dp, t + alpha * dt)
                if trial !== nothing &&
                        (trial.norm < current.norm * (1 - 1.0e-4 * alpha) ||
                         trial.norm < 2.0e-8)
                    logP += alpha * dp
                    t += alpha * dt
                    current = trial
                    accepted = true
                    break
                end
                alpha /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

# Binary endpoints reduce to a pure saturation calculation. The absent
# component remains present in the parameter list at zero mole fraction.
function _endpoint_bubble(T, x, p, lc, lw)
    length(lw) >= 2 || return _bubble_failure("No distinct liquid and vapor branches")
    vwindow, lwindow = first(lw), last(lw)
    lower = max(0.0, vwindow.pmin, lwindow.pmin)
    upper = min(vwindow.pmax, lwindow.pmax)
    upper > lower && upper > 0 ||
        return _bubble_failure("Liquid and vapor pressure intervals do not overlap")
    span = upper - lower
    lo = max(lower + span * 1.0e-10, upper * 1.0e-12)
    hi = upper - span * 1.0e-10
    lo < hi || return _bubble_failure("No finite coexistence pressure interval")
    k = x[1] > 0 ? 1 : 2

    function at(P)
        liquid = _phase_at(lc, P, lw, "liquid", p)
        vapor = _phase_at(lc, P, lw, "vapor", p)
        (liquid === nothing || vapor === nothing) && return nothing
        liquid.rho > vapor.rho * (1 + 1.0e-5) || return nothing
        f = liquid.lnphi[k] - vapor.lnphi[k]
        return (; P, y = copy(x), liquid, vapor, F = [f], norm = abs(f))
    end

    a, b = at(lo), at(hi)
    (a === nothing || b === nothing) &&
        return _bubble_failure("Could not resolve endpoint phase roots")
    a.norm < 2.0e-8 && return _bubble_result(a, 0)
    b.norm < 2.0e-8 && return _bubble_result(b, 0)
    signbit(a.F[1]) != signbit(b.F[1]) ||
        return _bubble_failure("No bracketed saturation pressure")
    for iteration in 1:100
        mid = exp((log(lo) + log(hi)) / 2)
        s = at(mid)
        s === nothing && return _bubble_failure("Endpoint density solve failed")
        s.norm < 2.0e-8 && return _bubble_result(s, iteration)
        if signbit(s.F[1]) == signbit(a.F[1])
            lo = mid
            a = s
        else
            hi = mid
        end
    end
    return _bubble_failure("Endpoint saturation iteration limit")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find binary vapor-liquid coexistence at fixed temperature and liquid
composition. Returns converged=false if distinct phase densities and equal
component fugacities cannot be resolved. No component-name database or
critical-property correlation is required.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    lc = _prepare(T, x, p)
    lw = _isotherm(lc)
    isempty(lw) && return _bubble_failure("No mechanically stable liquid branch")
    any(iszero, x) && return _endpoint_bubble(T, x, p, lc, lw)

    # Natural pressure scale from the packing-fraction conversion, not
    # species identity. Initial vapor activities come from liquid fugacities.
    pscale = R * T / lc.scale
    dense = last(lw)
    seedP = max(pscale * 1.0e-5, max(0.0, dense.pmin) * 1.02)
    seedP = max(seedP, 1.0e-3)
    seeds = Float64[seedP]
    for f in (1.0e-4, 1.0e-3, 0.01, 0.03, 0.1, 0.3, 1.0)
        P = pscale * f
        if dense.pmin < P < dense.pmax
            push!(seeds, P)
        end
    end
    for P0 in seeds
        liquid = _phase_at(lc, P0, lw, "liquid", p)
        liquid === nothing && continue
        q1 = log(x[1]) + liquid.lnphi[1]
        q2 = log(x[2]) + liquid.lnphi[2]
        estimate = log(P0) + _logsum(q1, q2)
        t = clamp(q1 - q2, -690.0, 690.0)
        for factor in (1.0, 0.65, 1.4)
            result = _bubble_newton(T, x, p, lc, lw, estimate + log(factor), t)
            result !== nothing && return result
        end
        result = _bubble_newton(T, x, p, lc, lw, log(P0), t)
        result !== nothing && return result
    end
    return _bubble_failure("Bubble solve did not find distinct phases with equal fugacities")
end

end