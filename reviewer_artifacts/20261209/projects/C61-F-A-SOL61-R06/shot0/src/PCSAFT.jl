module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-8

# Rows correspond to powers eta^0 through eta^6, Gross and Sadowski (2001).
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

# Scalar forward differentiation. Internal derivatives never normalize x.
struct Dual
    v::Float64
    d::Float64
end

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

function Base.:/(a::Dual, b::Dual)
    q = a.v / b.v
    return Dual(q, (a.d - q * b.d) / b.v)
end

Base.:/(a::Dual, b::Real) = Dual(a.v / b, a.d / b)

function Base.:/(a::Real, b::Dual)
    q = a / b.v
    return Dual(q, -q * b.d / b.v)
end

function Base.:^(a::Dual, n::Integer)
    n == 0 && return Dual(1.0, 0.0)
    return Dual(a.v^n, n * a.v^(n - 1) * a.d)
end

function Base.exp(a::Dual)
    e = exp(a.v)
    return Dual(e, e * a.d)
end

Base.log(a::Dual) = Dual(log(a.v), a.d / a.v)
Base.log1p(a::Dual) = Dual(log1p(a.v), a.d / (1.0 + a.v))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    q = Float64(v)
    (isfinite(q) && q > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return q
end

function _positive_vector(v, n, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(ArgumentError("$label has an invalid length"))
    return [_positive(t, label) for t in v]
end

function _parameters(m, sigma, epsilon, kij)
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    mm = _positive_vector(m, n, "m")
    ss = _positive_vector(sigma, n, "sigma_A")
    ee = _positive_vector(epsilon, n, "epsilon_K")
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has an invalid shape"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kk = Matrix{Float64}(kij)
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = (kk + transpose(kk)) / 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    return Parameters(mm, ss, ee, kk)
end

function _composition(x, n)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    length(x) == n || throw(ArgumentError("x has an invalid length"))
    all(t -> t isa Real && isfinite(t) && t >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    xx = Float64.(collect(x))
    sx = sum(xx)
    (isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return xx / sx
end

# Moments are computed before multiplication by number density. This makes
# the hard-sphere Helmholtz expression regular, including at zero density.
function _context(T, x, p::Parameters)
    n = length(p.m)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        s0 = s0 + w
        s1 = s1 + w * d[i]
        s2 = s2 + w * d[i]^2
        s3 = s3 + w * d[i]^3
    end
    mb = s0
    f = (mb - 1.0) / mb
    h = f * (mb - 2.0) / mb
    aa = [A0[i] + f * A1[i] + h * A2[i] for i in 1:7]
    bb = [B0[i] + f * B1[i] + h * B2[i] for i in 1:7]
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 = e1 + w * eij
        e2 = e2 + w * eij^2
    end
    return (x=x, m=p.m, d=d, mb=mb, s3=s3,
            r=s1 * s2 / (s0 * s3),
            q=s2^3 / (s0 * s3^2),
            zeta2_per_eta=s2 / s3,
            B=(pi / 6.0) * NUMBER_DENSITY_FACTOR * s3,
            aa=aa, bb=bb, e1=e1, e2=e2)
end

# Returns a = Ares/(RT) and total Z. Pressure uses Appendix A.25-A.31.
function _eos_eta(eta, c)
    o = 1.0 - eta
    z2 = eta * c.zeta2_per_eta
    ahs = 3.0 * c.r * eta / o + c.q * eta / o^2 +
          (c.q - 1.0) * log1p(-eta)
    zhs = eta / o + 3.0 * c.r * eta / o^2 +
          c.q * eta^2 * (3.0 - eta) / o^3
    achain = 0.0
    zchain = 0.0
    for i in eachindex(c.m)
        alpha = c.d[i] / 2.0
        g = 1.0 / o + 3.0 * alpha * z2 / o^2 +
            2.0 * alpha^2 * z2^2 / o^3
        rhodg = eta / o^2 +
                alpha * (3.0 * z2 / o^2 + 6.0 * z2 * eta / o^3) +
                alpha^2 * (4.0 * z2^2 / o^3 +
                           6.0 * z2^2 * eta / o^4)
        w = c.x[i] * (c.m[i] - 1.0)
        achain = achain + w * log(g)
        zchain = zchain + w * rhodg / g
    end
    ahc = c.mb * ahs - achain
    zhc = c.mb * zhs - zchain

    i1 = 0.0
    i2 = 0.0
    j1 = 0.0
    j2 = 0.0
    for i in 7:-1:1
        i1 = i1 * eta + c.aa[i]
        i2 = i2 * eta + c.bb[i]
        j1 = j1 * eta + i * c.aa[i]
        j2 = j2 * eta + i * c.bb[i]
    end
    f = (8.0 * eta - 2.0 * eta^2) / o^4
    h = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (o * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + c.mb * f + (1.0 - c.mb) * h)
    fp = (-4.0 * eta^2 + 20.0 * eta + 8.0) / o^5
    hp = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (o * (2.0 - eta))^3
    c2 = -c1^2 * (c.mb * fp + (1.0 - c.mb) * hp)

    number_density = (6.0 / pi) * eta / c.s3
    adisp = -2.0 * pi * number_density * i1 * c.e1 -
             pi * number_density * c.mb * c1 * i2 * c.e2
    zdisp = -2.0 * pi * number_density * j1 * c.e1 -
             pi * number_density * c.mb *
             (c1 * j2 + c2 * eta * i2) * c.e2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp)
end

function _eos(T, rho, x, p)
    c = _context(T, x, p)
    return _eos_eta(rho * c.B, c)
end

function _p_slope(eta::Float64, c, T::Float64)
    u = Dual(eta, 1.0)
    z = _eos_eta(u, c).Z
    return (R * T / c.B) * u * z
end

_pressure_eta(eta, c, T) = R * T * (eta / c.B) * _eos_eta(eta, c).Z

function _bracket_zero(f, lo, hi; ftol=0.0)
    fl = f(lo)
    fh = f(hi)
    (!isfinite(fl) || !isfinite(fh)) && return NaN
    abs(fl) <= ftol && return lo
    abs(fh) <= ftol && return hi
    ((fl < 0.0) == (fh < 0.0)) && return NaN
    for _ in 1:120
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        !isfinite(fm) && return NaN
        abs(fm) <= ftol && return mid
        if (fm < 0.0) == (fl < 0.0)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    return lo + (hi - lo) / 2.0
end

function _minimum_slope(c, T, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa = _p_slope(a, c, T).d
    fb = _p_slope(b, c, T).d
    for _ in 1:50
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - ratio * (hi - lo)
            fa = _p_slope(a, c, T).d
        else
            lo = a
            a = b
            fa = fb
            b = lo + ratio * (hi - lo)
            fb = _p_slope(b, c, T).d
        end
    end
    return fa < fb ? (a, fa) : (b, fb)
end

# Monotonic pressure intervals permit enumeration of metastable roots.
# A refinement around slope minima resolves narrow near-critical loops.
function _spinodals(c, T)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-12), log(0.012); length=96)))
    append!(grid, collect(range(0.012, ETA_MAX; length=601)))
    sort!(grid)
    unique!(grid)
    slopes = [_p_slope(e, c, T).d for e in grid]
    roots = Float64[]
    slope(e) = _p_slope(e, c, T).d
    for i in 1:(length(grid) - 1)
        a, b = slopes[i], slopes[i + 1]
        if isfinite(a) && isfinite(b)
            if a == 0.0
                push!(roots, grid[i])
            elseif (a < 0.0) != (b < 0.0)
                r = _bracket_zero(slope, grid[i], grid[i + 1])
                isfinite(r) && push!(roots, r)
            end
        end
    end
    for i in 2:(length(grid) - 1)
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        if isfinite(a) && isfinite(b) && isfinite(d) &&
           a > 0.0 && b > 0.0 && d > 0.0 && b < a && b < d
            em, sm = _minimum_slope(c, T, grid[i - 1], grid[i + 1])
            if isfinite(sm) && sm < 0.0
                r1 = _bracket_zero(slope, grid[i - 1], em)
                r2 = _bracket_zero(slope, em, grid[i + 1])
                isfinite(r1) && push!(roots, r1)
                isfinite(r2) && push!(roots, r2)
            end
        end
    end
    sort!(roots)
    out = Float64[]
    for e in roots
        if 0.0 < e < ETA_MAX &&
           (isempty(out) || abs(e - out[end]) > 1.0e-10)
            push!(out, e)
        end
    end
    return out
end

function _density_roots(T, c, P; cuts=nothing)
    boundaries = cuts === nothing ?
        vcat(0.0, _spinodals(c, T), ETA_MAX) : cuts
    residual(e) = _pressure_eta(e, c, T) - P
    vals = [residual(e) for e in boundaries]
    candidates = Float64[]
    for i in eachindex(boundaries)
        if isfinite(vals[i]) && abs(vals[i]) <= 1.0e-11 * P
            push!(candidates, boundaries[i])
        end
    end
    for i in 1:(length(boundaries) - 1)
        a, b = vals[i], vals[i + 1]
        if isfinite(a) && isfinite(b) &&
           ((a < 0.0) != (b < 0.0))
            e = _bracket_zero(residual, boundaries[i], boundaries[i + 1];
                              ftol=1.0e-11 * P)
            isfinite(e) && push!(candidates, e)
        end
    end
    sort!(candidates)
    roots = Float64[]
    slope_scale = R * T / c.B
    for e in candidates
        ps = _p_slope(e, c, T)
        if 0.0 < e < ETA_MAX && isfinite(ps.v) && isfinite(ps.d) &&
           abs(ps.v - P) <= max(2.0e-8 * P, 1.0e-7) &&
           ps.d >= -1.0e-9 * slope_scale
            if isempty(roots) || abs(e - roots[end]) >
                                  max(1.0e-13, 1.0e-8 * e)
                push!(roots, e)
            end
        end
    end
    return roots
end

# Target-pressure Z avoids loss of precision at very small saturation P.
function _gibbs_eta(eta, c, T, P)
    a = _eos_eta(eta, c).a
    z = P * c.B / (R * T * eta)
    return a + z - 1.0 - log(z)
end

# Residual chemical potentials from unconstrained composition derivatives.
# Differentiation includes the explicit x_i coefficient of the chain term.
function _point(T, rho, x, p)
    c = _context(T, x, p)
    eos = _eos_eta(rho * c.B, c)
    ax = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xd = [Dual(x[j], j == k ? 1.0 : 0.0) for j in eachindex(x)]
        ax[k] = _eos(T, rho, xd, p).a.d
    end
    correction = dot(x, ax)
    mu = [eos.a + eos.Z - 1.0 + ax[k] - correction
          for k in eachindex(x)]
    return (a=eos.a, Z=eos.Z, mu=mu, c=c)
end

function _state_failure(n, reason)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Inputs and outputs
are SI except sigma_A. Zero density returns the exact ideal-gas limit.
A negative calculated pressure is a mathematical homogeneous EOS result;
this function does not perform a phase-stability selection.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _context(T, xx, p)
    eta = rho * c.B
    eta < ETA_MAX ||
        throw(DomainError(eta, "density exceeds the segment packing limit"))
    eos = _eos_eta(eta, c)
    P = rho * R * T * eos.Z
    ok = isfinite(P) && isfinite(eos.Z) && isfinite(eos.a)
    return (P_Pa=P, Z=eos.Z, Ares_J_mol=R * T * eos.a,
            eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Select a mechanically stable homogeneous density root. "vapor" selects the
lowest root, "liquid" the highest, and "stable" the minimum molar Gibbs
energy root at the specified composition. This is not a mixture flash.

Sres_J_mol_K is relative to an ideal gas at the same T and density, matching
the supplied public caloric table. Sres_TP_J_mol_K uses the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xx = _composition(x, n)
    mw = _positive_vector(molar_mass_g_mol, n, "molar_mass_g_mol")
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _context(T, xx, p)
    roots = _density_roots(T, c, P)
    isempty(roots) &&
        return _state_failure(n, "No admissible mechanically stable pressure root")
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gs = [_gibbs_eta(e, c, T, P) for e in roots]
        roots[argmin(gs)]
    end
    rho = eta / c.B
    pt = _point(T, rho, xx, p)
    z = pt.Z
    (isfinite(z) && z > 0.0) ||
        return _state_failure(n, "Nonpositive or nonfinite compressibility")
    at = _eos(Dual(T, 1.0), rho, xx, p).a.d
    A = R * T * pt.a
    U = -R * T^2 * at
    H = U + R * T * (z - 1.0)
    S = -R * (pt.a + T * at)
    STP = S + R * log(z)
    G = R * T * (pt.a + z - 1.0 - log(z))
    lnphi = pt.mu .- log(z)
    error = abs(rho * R * T * z - P) / P
    ok = all(isfinite, lnphi) && all(isfinite, (A, U, H, S, STP, G)) &&
         error <= 2.0e-8 + 1.0e-7 / P
    return (rho_mol_m3=rho, rho_kg_m3=rho * dot(xx, mw) / 1000.0,
            Z=z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Ures_J_mol=U, Gres_J_mol=G,
            lnphi=lnphi, eta=eta, pressure_residual=error,
            converged=ok, reason=ok ? "" : "Nonfinite property or pressure residual")
end

function _logistic(t)
    if t >= 0.0
        return 1.0 / (1.0 + exp(-t))
    else
        e = exp(t)
        return e / (1.0 + e)
    end
end

_logit(x) = log(x) - log1p(-x)

# Unknowns are log(eta_liquid), log(eta_vapor), and logit(y1).
# Chemical potentials include the ideal log(rho*x) contribution, allowing
# Newton iterates to pass through negative-pressure regions without log(P).
function _bubble_residual(u, T, x, p)
    all(isfinite, u) || return nothing
    for i in 1:2
        (-41.0 < u[i] < log(ETA_MAX)) || return nothing
    end
    abs(u[3]) < 36.0 || return nothing
    el = exp(u[1])
    ev = exp(u[2])
    y1 = _logistic(u[3])
    0.0 < y1 < 1.0 || return nothing
    y = [y1, 1.0 - y1]
    cl = _context(T, x, p)
    cv = _context(T, y, p)
    rl = el / cl.B
    rv = ev / cv.B
    pl = _point(T, rl, x, p)
    pv = _point(T, rv, y, p)
    PL = rl * R * T * pl.Z
    PV = rv * R * T * pv.Z
    lr = log(rl) - log(rv)
    f = [(PL - PV) / (R * T * (rl + rv)),
         lr + log(x[1]) - log(y[1]) + pl.mu[1] - pv.mu[1],
         lr + log(x[2]) - log(y[2]) + pl.mu[2] - pv.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, rhoL=rl, rhoV=rv, etaL=el, etaV=ev,
            y=y, PL=PL, PV=PV, cL=cl, cV=cv)
end

function _try_bubble(T, x, p, initial)
    u = copy(initial)
    current = _bubble_residual(u, T, x, p)
    current === nothing && return nothing
    for iteration in 1:100
        f = current.f
        if maximum(abs.(f)) < 1.0e-9
            P = (current.PL + current.PV) / 2.0
            pe = abs(current.PL - current.PV) / max(abs(P), 1.0)
            sl = _p_slope(current.etaL, current.cL, T).d
            sv = _p_slope(current.etaV, current.cV, T).d
            if P > 0.0 && pe < 2.0e-8 &&
               current.rhoL > current.rhoV * 1.0001 && sl > 0.0 && sv > 0.0
                return (P=P, rhoL=current.rhoL, rhoV=current.rhoV,
                        y=current.y, etaL=current.etaL, etaV=current.etaV,
                        residual=maximum(abs.(f)), iterations=iteration)
            end
            return nothing
        end

        jac = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            h = 2.0e-5 * (1.0 + abs(u[j]))
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_residual(up, T, x, p)
            minus = _bubble_residual(um, T, x, p)
            (plus === nothing || minus === nothing) && return nothing
            jac[:, j] = (plus.f - minus.f) / (2.0 * h)
        end
        step = try
            -(jac \ f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        if largest > 2.5
            step *= 2.5 / largest
        end
        merit = sum(abs2, f)
        alpha = 1.0
        accepted = false
        for _ in 1:28
            unew = u + alpha * step
            trial = _bubble_residual(unew, T, x, p)
            if trial !== nothing &&
               trial.rhoL > 1.000001 * trial.rhoV &&
               sum(abs2, trial.f) < merit * (1.0 - 1.0e-4 * alpha)
                u = unew
                current = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _validate_bubble(T, x, p, result)
    result === nothing && return nothing
    cl = _context(T, x, p)
    cv = _context(T, result.y, p)
    lr = _density_roots(T, cl, result.P)
    vr = _density_roots(T, cv, result.P)
    (isempty(lr) || isempty(vr)) && return nothing
    rl = last(lr) / cl.B
    rv = first(vr) / cv.B
    if abs(rl - result.rhoL) <= 2.0e-5 * result.rhoL &&
       abs(rv - result.rhoV) <= 2.0e-5 * result.rhoV
        return result
    end
    return nothing
end

function _solve_bubble_at(T, x, p; seed=nothing)
    if seed !== nothing
        cl = _context(T, x, p)
        cv = _context(T, seed.y, p)
        initial = [log(seed.rhoL * cl.B), log(seed.rhoV * cv.B),
                   _logit(seed.y[1])]
        result = _validate_bubble(T, x, p, _try_bubble(T, x, p, initial))
        result !== nothing && return result
    end

    # Parameter-dependent volatility ordering is only an initialization aid.
    # All accepted answers satisfy pressure and chemical-potential equations.
    orientation = p.m[1] * p.epsilon[1] <= p.m[2] * p.epsilon[2] ? 1.0 : -1.0
    base = _logit(x[1])
    for el in (0.40, 0.30, 0.50)
        for factor in (10.0, 30.0, 3.0, 100.0, 0.3)
            theta = clamp(base + orientation * log(factor), -32.0, 32.0)
            for ev in (0.005, 0.03, 0.08, 0.15)
                initial = [log(el), log(ev), theta]
                result = _validate_bubble(T, x, p,
                                         _try_bubble(T, x, p, initial))
                result !== nothing && return result
            end
        end
    end
    return nothing
end

function _pure_gap(T, c, P, cuts)
    roots = _density_roots(T, c, P; cuts=cuts)
    length(roots) >= 2 || return nothing
    el = last(roots)
    ev = first(roots)
    el > ev * 1.0001 || return nothing
    gap = _gibbs_eta(el, c, T, P) - _gibbs_eta(ev, c, T, P)
    isfinite(gap) || return nothing
    return (gap=gap, etaL=el, etaV=ev)
end

function _pure_saturation(T, p)
    c = _context(T, [1.0], p)
    spins = _spinodals(c, T)
    length(spins) >= 2 || return nothing
    cuts = vcat(0.0, spins, ETA_MAX)
    for i in 1:(length(spins) - 1)
        pa = _pressure_eta(spins[i], c, T)
        pb = _pressure_eta(spins[i + 1], c, T)
        (isfinite(pa) && isfinite(pb) && pa > 0.0 && pa > pb) || continue
        span = pa - pb
        low = max(1.0e-16 * pa, pb + 1.0e-9 * span)
        high = pa - 1.0e-9 * span
        (0.0 < low < high) || continue

        left = NaN
        right = NaN
        previous_P = NaN
        previous = nothing
        for P in exp.(range(log(low), log(high); length=100))
            gap = _pure_gap(T, c, P, cuts)
            gap === nothing && continue
            if previous !== nothing &&
               ((gap.gap < 0.0) != (previous.gap < 0.0))
                left = previous_P
                right = P
                break
            end
            previous_P = P
            previous = gap
        end
        (isfinite(left) && isfinite(right)) || continue
        gl = _pure_gap(T, c, left, cuts)
        gl === nothing && continue
        best = nothing
        bestP = NaN
        for _ in 1:100
            mid = exp((log(left) + log(right)) / 2.0)
            gm = _pure_gap(T, c, mid, cuts)
            gm === nothing && break
            best = gm
            bestP = mid
            if abs(gm.gap) < 1.0e-10
                break
            end
            if (gm.gap < 0.0) == (gl.gap < 0.0)
                left = mid
                gl = gm
            else
                right = mid
            end
        end
        if best !== nothing && abs(best.gap) < 1.0e-8
            return (P=bestP, rhoL=best.etaL / c.B, rhoV=best.etaV / c.B,
                    residual=abs(best.gap))
        end
    end
    return nothing
end

function _bubble_failure(x)
    return (P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false,
            reason="No distinct admissible vapor-liquid equilibrium was found")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve pressure equality and component chemical-potential equality at fixed
T and liquid composition. Binary endpoints and one-component inputs use
a pure-fluid saturation solve. Failure, including absence of VLE, returns
converged=false. A homogeneous, equal-density solution is never accepted.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    x = _composition(x_liquid, n)
    _positive_vector(molar_mass_g_mol, n, "molar_mass_g_mol")

    active = findall(t -> t > 0.0, x)
    if length(active) == 1
        i = active[1]
        pp = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        result = _pure_saturation(T, pp)
        result === nothing && return _bubble_failure(x)
        return (P_Pa=result.P, y_vapor=copy(x),
                rho_liquid_mol_m3=result.rhoL, rho_vapor_mol_m3=result.rhoV,
                equilibrium_residual=result.residual,
                converged=true, reason="")
    end

    result = _solve_bubble_at(T, x, p)
    if result === nothing
        # Continuation from a liquid rich in the less volatile component
        # provides a second route for difficult near-critical compositions.
        light_is_first = p.m[1] * p.epsilon[1] <= p.m[2] * p.epsilon[2]
        start = light_is_first ? 0.03 : 0.97
        seed = _solve_bubble_at(T, [start, 1.0 - start], p)
        if seed !== nothing
            steps = max(1, ceil(Int, abs(x[1] - start) / 0.04))
            for j in 1:steps
                fraction = start + (x[1] - start) * j / steps
                trial_x = [fraction, 1.0 - fraction]
                seed = _solve_bubble_at(T, trial_x, p; seed=seed)
                seed === nothing && break
            end
            result = seed
        end
    end
    result === nothing && return _bubble_failure(x)
    return (P_Pa=result.P, y_vapor=result.y / sum(result.y),
            rho_liquid_mol_m3=result.rhoL, rho_vapor_mol_m3=result.rhoV,
            equilibrium_residual=result.residual, iterations=result.iterations,
            converged=true, reason="")
end

end