module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const _NA_A3 = AVOGADRO * 1.0e-30
const _PI = Float64(pi)
const _ETA_MAX = _PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

# Each row contains the chain-length coefficients for one power of eta.
# Gross and Sadowski (2001), Table 1; powers run from zero through six.
const _A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const _B = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A private, scalar forward-mode number. Only operations needed by the EOS
# are implemented. Public arguments and results are ordinary Float64 values.
struct _D <: Number
    v::Float64
    d::Float64
end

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

Base.exp(a::_D) = _D(exp(a.v), exp(a.v) * a.d)
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))
Base.zero(::_D) = _D(0.0, 0.0)
Base.zero(::Type{_D}) = _D(0.0, 0.0)
Base.one(::_D) = _D(1.0, 0.0)
Base.one(::Type{_D}) = _D(1.0, 0.0)

function _scalar(v, label; zero_allowed=false)
    v isa Real || throw(ArgumentError("$label must be a real scalar"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$label must be finite"))
    valid = zero_allowed ? z >= 0.0 : z > 0.0
    valid || throw(ArgumentError(
        zero_allowed ? "$label must be nonnegative" : "$label must be positive"))
    return z
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    z = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numeric values"))
    end
    all(isfinite, z) || throw(ArgumentError("$label must contain finite values"))
    return z
end

function _model(T, x, m, sigma, epsilon, kij; masses=nothing)
    temperature = _scalar(T, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one or two components are supported"))

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$label and x have different lengths"))
        all(t -> t > 0.0, v) || throw(ArgumentError("$label must be positive"))
    end

    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Correct roundoff only. Internal differentiation never calls _model.
    xx = xx ./ sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; rtol=1.0e-12, atol=1.0e-14) ||
                throw(ArgumentError("kij must be symmetric"))
            t = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = t
            kk[j, i] = t
        end
    end

    mass = nothing
    if masses !== nothing
        mass = _vector(masses, "molar_mass_g_mol")
        length(mass) == n ||
            throw(ArgumentError("molar_mass_g_mol and x have different lengths"))
        all(t -> t > 0.0, mass) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return (T=temperature, x=xx, m=mm, sigma=ss, epsilon=ee,
            kij=kk, masses=mass)
end

# Temperature/composition preparation. T or elements of x may be _D.
# Lengths are in angstrom inside this kernel; epsilon stores epsilon/k_B.
function _context(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        xm = x[i] * p.m[i]
        q0 += xm
        q1 += xm * d[i]
        q2 += xm * d[i]^2
        q3 += xm * d[i]^3
    end

    f = (q0 - 1.0) / q0
    g = f * (q0 - 2.0) / q0
    aa = [row[1] + f * row[2] + g * row[3] for row in _A]
    bb = [row[1] + f * row[2] + g * row[3] for row in _B]

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1.0 - p.kij[i, j])
        strength = eij / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * strength
        s2 += weight * strength^2
    end

    rhoscale = 6.0 / (_PI * _NA_A3 * q3)
    return (T=T, x=x, m=p.m, sigma=p.sigma, epsilon=p.epsilon,
            kij=p.kij, d=d, q0=q0, q1=q1, q2=q2, q3=q3,
            A=q1 * q2 / (q0 * q3),
            B=(q2 / q3)^2 * q2 / q0,
            r=q2 / q3, a=aa, b=bb, s1=s1, s2=s2,
            rhoscale=rhoscale, pscale=R * T * rhoscale)
end

# Return I(eta) and d[eta I(eta)]/deta using Horner evaluation.
function _polynomial(c, eta)
    v = c[7]
    w = 7.0 * c[7]
    for j in 6:-1:1
        v = v * eta + c[j]
        w = w * eta + j * c[j]
    end
    return v, w
end

# Dimensionless residual Helmholtz energy and total compressibility factor.
# The rewritten hard-sphere expression is regular at zero density.
function _core(c, eta)
    u = 1.0 - eta
    ahs = 3.0 * c.A * eta / u +
          c.B * eta / u^2 +
          (c.B - 1.0) * log1p(-eta)
    zhs = eta / u +
          3.0 * c.A * eta / u^2 +
          c.B * eta^2 * (3.0 - eta) / u^3

    ahc = c.q0 * ahs
    zhc = c.q0 * zhs
    for i in eachindex(c.x)
        h = 0.5 * c.d[i]
        gm1 = eta / u +
              h * 3.0 * eta * c.r / u^2 +
              h^2 * 2.0 * eta^2 * c.r^2 / u^3
        rhodg = eta / u^2 +
                h * (3.0 * eta * c.r / u^2 +
                     6.0 * eta^2 * c.r / u^3) +
                h^2 * (4.0 * eta^2 * c.r^2 / u^3 +
                       6.0 * eta^3 * c.r^2 / u^4)
        chain = c.x[i] * (c.m[i] - 1.0)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rhodg / (1.0 + gm1)
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + c.q0 * f + (1.0 - c.q0) * g)
    C2 = -C1^2 * (
        c.q0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c.q0) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3))

    I1, J1 = _polynomial(c.a, eta)
    I2, J2 = _polynomial(c.b, eta)
    number_A3 = 6.0 * eta / (_PI * c.q3)

    adisp = -2.0 * _PI * number_A3 * I1 * c.s1 -
            _PI * number_A3 * c.q0 * C1 * I2 * c.s2
    zdisp = -2.0 * _PI * number_A3 * J1 * c.s1 -
            _PI * number_A3 * c.q0 * (C1 * J2 + C2 * eta * I2) * c.s2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp)
end

_pressure_eta(c, eta) = c.pscale * eta * _core(c, eta).Z

function _pressure_slope(c, eta)
    z = _core(c, _D(eta, 1.0)).Z
    return c.pscale * (z.v + eta * z.d)
end

# Safeguarded secant/bisection. A final residual check belongs to its caller.
function _bracket_root(f, a, b, fa, fb; ftol=1.0e-12, maxiter=140)
    all(isfinite, (a, b, fa, fb)) || return NaN
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) == signbit(fb) && return NaN

    best = abs(fa) < abs(fb) ? a : b
    bestf = min(abs(fa), abs(fb))
    for iteration in 1:maxiter
        span = b - a
        span <= 8.0 * eps(Float64) * max(abs(a), abs(b), 1.0e-300) &&
            return best
        t = a - fa * span / (fb - fa)
        if !isfinite(t) || t <= a + 0.1 * span || t >= b - 0.1 * span
            t = a + 0.5 * span
        end
        (t == a || t == b) && return best
        ft = f(t)
        isfinite(ft) || return NaN
        if abs(ft) < bestf
            best = t
            bestf = abs(ft)
        end
        abs(ft) <= ftol && return t
        if signbit(ft) == signbit(fa)
            a, fa = t, ft
        else
            b, fb = t, ft
        end
    end
    return best
end

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    l = b - ratio * (b - a)
    r = a + ratio * (b - a)
    fl = f(l)
    fr = f(r)
    for iteration in 1:55
        if fl < fr
            b, r, fr = r, l, fl
            l = b - ratio * (b - a)
            fl = f(l)
        else
            a, l, fl = l, r, fr
            r = a + ratio * (b - a)
            fr = f(r)
        end
    end
    return fl < fr ? (l, fl) : (r, fr)
end

function _distinct_sorted(values; rtol=1.0e-11)
    sort!(values)
    result = Float64[]
    for v in values
        isfinite(v) || continue
        if isempty(result) ||
           abs(v - result[end]) > rtol * max(abs(v), abs(result[end]), 1.0e-300)
            push!(result, v)
        end
    end
    return result
end

# Locate stationary pressures before solving P(eta)=P_target. Refining local
# minima of the pressure slope helps resolve closely spaced spinodals.
function _curve(c)
    (isfinite(c.pscale) && c.pscale > 0.0 &&
     isfinite(c.rhoscale) && c.rhoscale > 0.0) ||
        throw(DomainError(c.pscale, "EOS density/pressure scale is not representable"))

    grid = vcat([0.0],
                10.0 .^ collect(range(-14.0, log10(0.03); length=48)),
                collect(range(0.03, _ETA_MAX; length=241)))
    grid = sort!(unique(grid))
    slopes = [_pressure_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        throw(DomainError(c.T, "nonfinite EOS derivative on the density search interval"))

    stationary = Float64[]
    slope(e) = _pressure_slope(c, e)
    tolerance = 1.0e-12 * c.pscale

    for i in 1:(length(grid) - 1)
        fa, fb = slopes[i], slopes[i + 1]
        fa == 0.0 && push!(stationary, grid[i])
        if signbit(fa) != signbit(fb)
            root = _bracket_root(slope, grid[i], grid[i + 1], fa, fb;
                                 ftol=tolerance)
            isfinite(root) && push!(stationary, root)
        end
    end

    for i in 2:(length(grid) - 1)
        if slopes[i] > 0.0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            e, s = _golden_minimum(slope, grid[i - 1], grid[i + 1])
            if isfinite(s) && s < 0.0
                for (a, b, fa, fb) in (
                    (grid[i - 1], e, slopes[i - 1], s),
                    (e, grid[i + 1], s, slopes[i + 1]))
                    if signbit(fa) != signbit(fb)
                        root = _bracket_root(slope, a, b, fa, fb; ftol=tolerance)
                        isfinite(root) && push!(stationary, root)
                    end
                end
            end
        end
    end

    cuts = _distinct_sorted(vcat([0.0], stationary, [_ETA_MAX]))
    return (context=c, cuts=cuts)
end

_pressure_tolerance(P) = max(5.0e-6, 5.0e-9 * P)

function _roots(curve, P)
    c = curve.context
    ideal_eta = P / c.pscale
    nodes = copy(curve.cuts)
    for e in (ideal_eta, 2.0 * ideal_eta)
        if isfinite(e) && 0.0 < e < _ETA_MAX
            push!(nodes, e)
        end
    end
    nodes = sort!(unique(nodes))
    vals = [_pressure_eta(c, e) - P for e in nodes]
    candidates = Float64[]
    ftol = max(1.0e-280, 1.0e-10 * P)
    residual(e) = _pressure_eta(c, e) - P

    for i in 1:(length(nodes) - 1)
        a, b = nodes[i], nodes[i + 1]
        fa, fb = vals[i], vals[i + 1]
        (isfinite(fa) && isfinite(fb)) || continue
        abs(fa) <= ftol && a > 0.0 && push!(candidates, a)
        abs(fb) <= ftol && b > 0.0 && push!(candidates, b)
        if signbit(fa) != signbit(fb)
            e = _bracket_root(residual, a, b, fa, fb; ftol=ftol)
            isfinite(e) && push!(candidates, e)
        end
    end

    roots = NamedTuple[]
    for e in _distinct_sorted(candidates; rtol=1.0e-9)
        0.0 < e <= _ETA_MAX || continue
        base = _core(c, e)
        calculated = c.pscale * e * base.Z
        slope = _pressure_slope(c, e)
        if all(isfinite, (base.a, base.Z, calculated, slope)) &&
           base.Z > 0.0 && slope > 0.0 &&
           abs(calculated - P) <= _pressure_tolerance(P)
            push!(roots, (eta=e, rho=e * c.rhoscale, a=base.a, Z=base.Z,
                          P=calculated, dPdrho=slope / c.rhoscale))
        end
    end
    sort!(roots; by=r -> r.rho)
    return roots
end

_gres(root) = root.a + (root.Z - 1.0) - log(root.Z)

function _select_root(roots, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    score = _gres(best)
    for root in roots
        candidate = _gres(root)
        if candidate < score
            best = root
            score = candidate
        end
    end
    return best
end

# Composition derivatives are unconstrained and at fixed number density.
# Differentiating the full chain term includes the direct derivative of x_i.
function _chemical(c, root)
    n = length(c.x)
    gradient = zeros(n)
    for j in 1:n
        xd = [_D(c.x[i], i == j ? 1.0 : 0.0) for i in 1:n]
        cd = _context(c.T, xd, c)
        result = _core(cd, root.rho / cd.rhoscale)
        gradient[j] = result.a.d
    end
    common = sum(c.x .* gradient)
    mu = [root.a + (root.Z - 1.0) + gradient[i] - common for i in 1:n]
    return (mu=mu, lnphi=mu .- log(root.Z))
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
            mu_res_over_RT=fill(NaN, n), eta=NaN,
            pressure_residual_Pa=NaN, root_count=0,
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Return pressure in Pa, total Z, residual Helmholtz energy in J/mol, and
`converged`. Zero density returns the exact ideal-gas limit. Negative
calculated pressures are retained; no phase selection is performed here.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _model(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; zero_allowed=true)
    if rho == 0.0
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0,
                converged=true, message="zero-density limit")
    end
    c = _context(p.T, p.x, p)
    eta = rho / c.rhoscale
    isfinite(eta) && 0.0 < eta <= _ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the supported fluid interval"))
    base = _core(c, eta)
    pressure = rho * R * p.T * base.Z
    energy = R * p.T * base.a
    ok = all(isfinite, (pressure, base.Z, energy))
    return (P_Pa=pressure, Z=base.Z, Ares_J_mol=energy,
            converged=ok, message=ok ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

`phase` is "stable", "vapor", or "liquid". Stable selects the lowest Gibbs
energy among mechanically stable homogeneous density roots at fixed x.

`Sres_J_mol_K` uses an ideal gas at the same temperature and density, matching
the supplied public reference table. `Sres_PT_J_mol_K` uses an ideal gas at
the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _model(T_K, x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    pressure = _scalar(P_Pa, "P_Pa")
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    choice = lowercase(strip(phase))
    choice in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _context(p.T, p.x, p)
    curve = _curve(c)
    roots = _roots(curve, pressure)
    isempty(roots) &&
        return _state_failure(length(p.x), "no admissible pressure root was resolved")
    root = _select_root(roots, choice)
    chemical = _chemical(c, root)

    # The derivative is of reduced Helmholtz energy at fixed molar density.
    ct = _context(_D(p.T, 1.0), p.x, p)
    thermal = _core(ct, root.rho / ct.rhoscale)
    aT = thermal.a.d
    ares = R * p.T * root.a
    hres = R * p.T * (-p.T * aT + root.Z - 1.0)
    sres = R * (-root.a - p.T * aT)
    sres_pt = sres + R * log(root.Z)
    mass_density = root.rho * sum(p.x .* p.masses) * 1.0e-3

    if !all(isfinite, (ares, hres, sres, sres_pt, mass_density)) ||
       !all(isfinite, chemical.lnphi) || !all(isfinite, chemical.mu)
        return _state_failure(length(p.x), "nonfinite residual-property derivative")
    end

    return (rho_mol_m3=root.rho, rho_mass_kg_m3=mass_density, Z=root.Z,
            Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=sres,
            Sres_PT_J_mol_K=sres_pt, lnphi=chemical.lnphi,
            mu_res_over_RT=chemical.mu, eta=root.eta,
            pressure_residual_Pa=root.P - pressure, root_count=length(roots),
            converged=true, message="converged")
end

function _pure_trial(curve, logP)
    P = exp(logP)
    isfinite(P) && P > 0.0 || return nothing
    roots = _roots(curve, P)
    length(roots) >= 2 || return nothing
    liquid, vapor = last(roots), first(roots)
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing
    difference = _gres(liquid) - _gres(vapor)
    isfinite(difference) || return nothing
    return (P=P, liquid=liquid, vapor=vapor, difference=difference)
end

# An EOS-only saturation calculation, also used to initialize binary solves.
function _pure_saturation(T, m, sigma, epsilon)
    p = (T=T, x=[1.0], m=[m], sigma=[sigma], epsilon=[epsilon],
         kij=zeros(1, 1))
    curve = _curve(_context(T, p.x, p))
    c = curve.context

    intervals = Tuple{Float64, Float64}[]
    for i in 1:(length(curve.cuts) - 1)
        a, b = curve.cuts[i], curve.cuts[i + 1]
        if _pressure_slope(c, 0.5 * (a + b)) > 0.0
            pa, pb = _pressure_eta(c, a), _pressure_eta(c, b)
            push!(intervals, (min(pa, pb), max(pa, pb)))
        end
    end
    length(intervals) >= 2 || return nothing
    low = max(0.0, first(intervals)[1], last(intervals)[1])
    high = min(first(intervals)[2], last(intervals)[2])
    isfinite(high) && high > low || return nothing
    width = high - low
    plo = low > 0.0 ? low + 1.0e-8 * width : max(1.0e-280, high * 1.0e-13)
    phi = high - 1.0e-8 * width
    0.0 < plo < phi || return nothing

    previous = nothing
    previous_u = 0.0
    for u in range(log(plo), log(phi); length=72)
        current = _pure_trial(curve, u)
        current === nothing && continue
        abs(current.difference) < 2.0e-9 && return current
        if previous !== nothing &&
           signbit(previous.difference) != signbit(current.difference)
            f(t) = begin
                trial = _pure_trial(curve, t)
                trial === nothing ? NaN : trial.difference
            end
            solution = _bracket_root(f, previous_u, u,
                                    previous.difference, current.difference;
                                    ftol=2.0e-10)
            if isfinite(solution)
                answer = _pure_trial(curve, solution)
                if answer !== nothing && abs(answer.difference) <= 5.0e-8
                    return answer
                end
            end
        end
        previous = current
        previous_u = u
    end
    return nothing
end

function _logistic_pair(w)
    if w >= 0.0
        q = exp(-w)
        return [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(w)
        return [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

function _bubble_trial(p, liquid_curve, logP, logit_y)
    isfinite(logP) && isfinite(logit_y) || return nothing
    P = exp(logP)
    isfinite(P) && P > 0.0 || return nothing
    y = _logistic_pair(logit_y)
    all(t -> isfinite(t) && t > 0.0, y) || return nothing

    lr = _roots(liquid_curve, P)
    isempty(lr) && return nothing
    liquid = last(lr)
    vapor_context = _context(p.T, y, p)
    vr = _roots(_curve(vapor_context), P)
    isempty(vr) && return nothing
    vapor = first(vr)

    # Exclude the trivial identical-phase solution during iteration as well
    # as at final acceptance. Critical coalescence is reported as failure.
    liquid.rho > vapor.rho * (1.0 + 1.0e-6) || return nothing

    lchem = _chemical(liquid_curve.context, liquid)
    vchem = _chemical(vapor_context, vapor)
    residual = [log(p.x[i]) + lchem.lnphi[i] -
                log(y[i]) - vchem.lnphi[i] for i in 1:2]
    all(isfinite, residual) || return nothing
    return (P=P, y=y, liquid=liquid, vapor=vapor, residual=residual)
end

_resnorm(trial) = maximum(abs, trial.residual)

function _bubble_newton(p, liquid_curve, u, w, trial)
    trial === nothing && return nothing
    for iteration in 1:40
        normr = _resnorm(trial)
        normr <= 2.0e-8 && return trial
        J = zeros(2, 2)
        h = 1.0e-4

        for j in 1:2
            plus = _bubble_trial(p, liquid_curve,
                                 j == 1 ? u + h : u,
                                 j == 2 ? w + h : w)
            minus = _bubble_trial(p, liquid_curve,
                                  j == 1 ? u - h : u,
                                  j == 2 ? w - h : w)
            if plus !== nothing && minus !== nothing
                for i in 1:2
                    J[i, j] = (plus.residual[i] - minus.residual[i]) / (2.0 * h)
                end
            elseif plus !== nothing
                for i in 1:2
                    J[i, j] = (plus.residual[i] - trial.residual[i]) / h
                end
            elseif minus !== nothing
                for i in 1:2
                    J[i, j] = (trial.residual[i] - minus.residual[i]) / h
                end
            else
                return nothing
            end
        end

        determinant = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        scale = max(abs(J[1, 1] * J[2, 2]) + abs(J[1, 2] * J[2, 1]), 1.0e-30)
        isfinite(determinant) && abs(determinant) > 1.0e-12 * scale ||
            return nothing

        r1, r2 = trial.residual
        du = (-r1 * J[2, 2] + r2 * J[1, 2]) / determinant
        dw = (-J[1, 1] * r2 + J[2, 1] * r1) / determinant
        all(isfinite, (du, dw)) || return nothing
        limiter = max(1.0, abs(du) / 1.5, abs(dw) / 3.0)
        du /= limiter
        dw /= limiter

        accepted = false
        damping = 1.0
        for backtrack in 1:14
            next_u = u + damping * du
            next_w = w + damping * dw
            candidate = _bubble_trial(p, liquid_curve, next_u, next_w)
            if candidate !== nothing &&
               _resnorm(candidate) < normr * (1.0 - 1.0e-4 * damping)
                u, w, trial = next_u, next_w, candidate
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return _resnorm(trial) <= 5.0e-8 ? trial : nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            ln_fugacity_residual=NaN, pressure_residual_Pa=NaN,
            converged=false, message=message)
end

function _bubble_success(P, y, liquid, vapor, residual)
    return (P_Pa=P, y_vapor=y ./ sum(y),
            rho_liquid_mol_m3=liquid.rho, rho_vapor_mol_m3=vapor.rho,
            ln_fugacity_residual=residual,
            pressure_residual_Pa=max(abs(liquid.P - P), abs(vapor.P - P)),
            converged=true, message="converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find binary vapor-liquid coexistence at a specified liquid composition.
Returns pressure, normalized vapor composition, both molar densities, and
`converged`. Composition endpoints are evaluated by pure-fluid saturation.
No external vapor-pressure or critical-property correlations are required.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _model(T_K, x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))

    if any(t -> t == 0.0, p.x)
        i = argmax(p.x)
        sat = _pure_saturation(p.T, p.m[i], p.sigma[i], p.epsilon[i])
        sat === nothing &&
            return _bubble_failure("pure-component endpoint coexistence was not resolved")
        return _bubble_success(sat.P, copy(p.x), sat.liquid, sat.vapor,
                               abs(sat.difference))
    end

    liquid_curve = _curve(_context(p.T, p.x, p))
    saturation = [_pure_saturation(p.T, p.m[i], p.sigma[i], p.epsilon[i])
                  for i in 1:2]

    # These estimates seed the nonlinear solve only. All accepted pressures
    # and compositions must satisfy the actual PC-SAFT coexistence equations.
    pstar = zeros(2)
    for i in 1:2
        if saturation[i] === nothing
            dimensional = R * p.T / (_NA_A3 * p.sigma[i]^3)
            exponent = clamp(5.0 - 5.0 * p.m[i] * p.epsilon[i] / p.T, -80.0, 40.0)
            pstar[i] = dimensional * exp(exponent)
        else
            pstar[i] = saturation[i].P
        end
    end

    guess = sum(p.x .* pstar)
    wx = log(p.x[1]) - log(p.x[2])
    wy = wx + log(pstar[1]) - log(pstar[2])
    pressures = [guess * f for f in (1.0, 0.3, 3.0, 0.1, 10.0)]
    append!(pressures, [liquid_curve.context.pscale * f
                       for f in (1.0e-7, 1.0e-5, 1.0e-4, 1.0e-3, 0.01, 0.05, 0.2)])
    for e in liquid_curve.cuts[2:(end - 1)]
        q = _pressure_eta(liquid_curve.context, e)
        if isfinite(q) && q > 0.0
            append!(pressures, [0.3 * q, 0.8 * q, 1.2 * q])
        end
    end
    pressures = unique(filter(q -> isfinite(q) && q > 0.0, pressures))
    compositions = unique(filter(isfinite, [wy, wx + 3.0, wx - 3.0,
                                           wx + 7.0, wx - 7.0, wx]))
    candidates = NamedTuple[]

    # Try the EOS-based volatility estimate first.
    if isfinite(guess) && guess > 0.0 && isfinite(wy)
        initial = _bubble_trial(p, liquid_curve, log(guess), wy)
        if initial !== nothing
            answer = _bubble_newton(p, liquid_curve, log(guess), wy, initial)
            if answer !== nothing
                return _bubble_success(answer.P, answer.y, answer.liquid,
                                       answer.vapor, _resnorm(answer))
            end
        end
    end

    # Broader deterministic initialization for supercritical constituents
    # and strongly nonideal mixtures.
    for P in pressures, w in compositions
        u = log(P)
        trial = _bubble_trial(p, liquid_curve, u, w)
        if trial !== nothing
            normr = _resnorm(trial)
            if normr <= 2.0e-8
                return _bubble_success(trial.P, trial.y, trial.liquid,
                                       trial.vapor, normr)
            end
            push!(candidates, (u=u, w=w, norm=normr, trial=trial))
        end
    end

    sort!(candidates; by=c -> c.norm)
    attempted = Tuple{Float64, Float64}[]
    for candidate in candidates
        if any(t -> abs(t[1] - candidate.u) < 0.15 &&
                    abs(t[2] - candidate.w) < 0.3, attempted)
            continue
        end
        push!(attempted, (candidate.u, candidate.w))
        answer = _bubble_newton(p, liquid_curve, candidate.u,
                                candidate.w, candidate.trial)
        if answer !== nothing
            return _bubble_success(answer.P, answer.y, answer.liquid,
                                   answer.vapor, _resnorm(answer))
        end
        length(attempted) >= 12 && break
    end

    return _bubble_failure(
        "distinct vapor-liquid coexistence was not resolved; it may be absent or the numerical search may have failed")
end

end