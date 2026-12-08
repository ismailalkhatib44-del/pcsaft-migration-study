module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3_INVERSE = 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Index 1 corresponds to power zero.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

# A scalar first-order dual number. This differentiates the actual Helmholtz
# expression, including every explicit composition and diameter dependence.
struct D <: Number
    v::Float64
    d::Float64
end

D(v::Real) = D(Float64(v), 0.0)
Base.zero(::Type{D}) = D(0.0, 0.0)
Base.zero(::D) = zero(D)
Base.one(::Type{D}) = D(1.0, 0.0)
Base.one(::D) = one(D)
Base.:+(a::D, b::D) = D(a.v + b.v, a.d + b.d)
Base.:+(a::D, b::Real) = D(a.v + Float64(b), a.d)
Base.:+(a::Real, b::D) = b + a
Base.:-(a::D) = D(-a.v, -a.d)
Base.:-(a::D, b::D) = D(a.v - b.v, a.d - b.d)
Base.:-(a::D, b::Real) = D(a.v - Float64(b), a.d)
Base.:-(a::Real, b::D) = D(Float64(a) - b.v, -b.d)
Base.:*(a::D, b::D) = D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::D, b::Real) = D(a.v * Float64(b), a.d * Float64(b))
Base.:*(a::Real, b::D) = b * a
Base.:/(a::D, b::D) = D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::D, b::Real) = D(a.v / Float64(b), a.d / Float64(b))
Base.:/(a::Real, b::D) = D(Float64(a) / b.v, -Float64(a) * b.d / b.v^2)
function Base.:^(a::D, n::Integer)
    n == 0 && return one(D)
    return D(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::D) = D(exp(a.v), exp(a.v) * a.d)
Base.log(a::D) = D(log(a.v), a.d / a.v)
Base.log1p(a::D) = D(log1p(a.v), a.d / (1.0 + a.v))
Base.isfinite(a::D) = isfinite(a.v) && isfinite(a.d)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(a -> a isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite values"))
    return w
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    (isfinite(z) && z > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    1 <= n <= 2 || throw(ArgumentError("one or two components are supported"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component parameter lengths must agree"))
    all(>(0.0), mm) || throw(ArgumentError("m must be positive"))
    all(>(0.0), ss) || throw(ArgumentError("sigma_A must be positive"))
    all(>(0.0), ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n,$n)"))
    all(a -> a isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:i-1
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            t = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = t
            kk[j, i] = t
        end
    end
    return Model(mm, ss, ee, kk)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(ArgumentError("composition length must equal $n"))
    all(>=(0.0), xx) || throw(ArgumentError("mole fractions cannot be negative"))
    s = sum(xx)
    (s > 0.0 && abs(s - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ s
end

function _masses(masses, n)
    mm = _vector(masses, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar mass length must equal $n"))
    all(>(0.0), mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

# Composition is intentionally NOT normalized inside this function.
# Independent composition derivatives in A.33 require this extension.
function _context(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]
    moment = [sum(x[i] * model.m[i] * d[i]^k for i in 1:n) for k in 0:3]
    s0, s1, s2, s3 = moment
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    q = s1 * s2 / (s0 * s3)
    r = s2^3 / (s0 * s3^2)
    c = (pi / 6.0) * N_A * ANGSTROM3_PER_M3_INVERSE * s3
    t1 = (mbar - 1.0) / mbar
    t2 = t1 * (mbar - 2.0) / mbar
    aa = [A0[i] + t1 * A1[i] + t2 * A2[i] for i in 1:7]
    bb = [B0[i] + t1 * B1[i] + t2 * B2[i] for i in 1:7]
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (model.sigma[i] + model.sigma[j])
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        e1 += w * eij
        e2 += w * eij^2
    end
    g1 = [1.5 * d[i] * s2 / s3 for i in 1:n]
    g2 = [0.5 * d[i]^2 * (s2 / s3)^2 for i in 1:n]
    chain = [x[i] * (model.m[i] - 1.0) for i in 1:n]
    return (c=c, mbar=mbar, q=q, r=r, aa=aa, bb=bb,
            f1=-12.0 * e1 / s3, f2=-6.0 * mbar * e2 / s3,
            g1=g1, g2=g2, chain=chain)
end

# Simultaneously evaluate I and d(eta*I)/deta by Horner's rule.
function _polynomial(a, eta)
    p = a[7]
    dp = 7.0 * a[7]
    for k in 6:-1:1
        p = p * eta + a[k]
        dp = dp * eta + k * a[k]
    end
    return p, dp
end

function _ateta(eta, c)
    w = 1.0 / (1.0 - eta)

    # Algebraically equivalent to A.6, without division by density.
    # This expression has its correct analytic limit at eta = 0.
    ahs = 3.0 * c.q * eta * w + c.r * eta * w^2 +
          (c.r - 1.0) * log1p(-eta)
    zhs = eta * w + 3.0 * c.q * eta * w^2 +
          c.r * eta^2 * (3.0 - eta) * w^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.chain)
        t = c.g1[i] * eta * w^2
        u = c.g2[i] * eta^2 * w^3
        gm1 = eta * w + t + u
        rhog = eta * w^2 + t * (1.0 + 2.0 * eta * w) +
               u * (2.0 + 3.0 * eta * w)
        ahc -= c.chain[i] * log1p(gm1)
        zhc -= c.chain[i] * rhog / (1.0 + gm1)
    end

    ca = (8.0 * eta - 2.0 * eta^2) * w^4
    cb = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + c.mbar * ca + (1.0 - c.mbar) * cb)
    cap = (-4.0 * eta^2 + 20.0 * eta + 8.0) * w^5
    cbp = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          ((1.0 - eta) * (2.0 - eta))^3
    c2 = -c1^2 * (c.mbar * cap + (1.0 - c.mbar) * cbp)
    i1, j1 = _polynomial(c.aa, eta)
    i2, j2 = _polynomial(c.bb, eta)
    adisp = eta * (c.f1 * i1 + c.f2 * c1 * i2)
    zdisp = eta * (c.f1 * j1 + c.f2 * (c1 * j2 + c2 * eta * i2))
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, ahc=ahc, adisp=adisp)
end

function _check_eta(eta)
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction must lie in [0, pi/(3*sqrt(2)))"))
end

function _slope(eta, c)
    z = _ateta(D(eta, 1.0), c).Z
    return z.v + eta * z.d
end

function _bisect(f, lo, hi; rtol=3.0e-14, maxiter=220)
    a, b = Float64(lo), Float64(hi)
    fa, fb = f(a), f(b)
    (isfinite(fa) && isfinite(fb)) || error("nonfinite root bracket")
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) || error("root is not bracketed")
    for iteration in 1:maxiter
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && return mid
        fm = f(mid)
        isfinite(fm) || error("nonfinite value during root refinement")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        abs(b - a) <= rtol * max(abs(a), abs(b), 1.0e-300) &&
            return a + 0.5 * (b - a)
    end
    return a + 0.5 * (b - a)
end

function _minimum(f, lo, hi)
    g = (sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    u, v = b - g * (b - a), a + g * (b - a)
    fu, fv = f(u), f(v)
    for k in 1:65
        if fu < fv
            b, v, fv = v, u, fu
            u = b - g * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + g * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

# Partition the physical density interval into mechanically stable branches.
# Refining sampled extrema of dP/drho also catches narrow critical-region loops.
function _branches(c)
    grid = sort!(unique!(vcat(
        collect(range(0.0, ETA_LIMIT; length=601)),
        exp.(collect(range(log(1.0e-12), log(1.0e-3); length=49))))))
    slopes = [_slope(e, c) for e in grid]
    all(isfinite, slopes) || error("nonfinite pressure derivative")
    extrema = Float64[]
    for i in 1:length(grid)-1
        slopes[i] == 0.0 && push!(extrema, grid[i])
        if signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(extrema, _bisect(e -> _slope(e, c), grid[i], grid[i + 1]))
        end
    end
    for i in 2:length(grid)-1
        if slopes[i - 1] > 0.0 && slopes[i] > 0.0 && slopes[i + 1] > 0.0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            e, s = _minimum(t -> _slope(t, c), grid[i - 1], grid[i + 1])
            if s < 0.0
                push!(extrema, _bisect(t -> _slope(t, c), grid[i - 1], e))
                push!(extrema, _bisect(t -> _slope(t, c), e, grid[i + 1]))
            end
        elseif slopes[i - 1] < 0.0 && slopes[i] < 0.0 && slopes[i + 1] < 0.0 &&
               slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            e, ns = _minimum(t -> -_slope(t, c), grid[i - 1], grid[i + 1])
            if ns < 0.0
                push!(extrema, _bisect(t -> _slope(t, c), grid[i - 1], e))
                push!(extrema, _bisect(t -> _slope(t, c), e, grid[i + 1]))
            end
        end
    end
    sort!(extrema)
    bounds = [0.0]
    for e in extrema
        if e > bounds[end] + 1.0e-11 * max(e, 1.0e-4) && e < ETA_LIMIT
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_LIMIT)
    branches = Tuple{Float64,Float64}[]
    for i in 1:length(bounds)-1
        a, b = bounds[i], bounds[i + 1]
        _slope(0.5 * (a + b), c) > 0.0 && push!(branches, (a, b))
    end
    return branches
end

function _roots(c, T, P, branches)
    target = P * c.c / (R * T)
    f(e) = e * _ateta(e, c).Z - target
    roots = Float64[]
    for (lo, hi) in branches
        fl, fh = f(lo), f(hi)
        if fl <= 0.0 && fh >= 0.0
            e = _bisect(f, lo, hi)
            if isempty(roots) || abs(e - roots[end]) > 1.0e-10 * max(e, 1.0e-12)
                push!(roots, e)
            end
        end
    end
    return roots
end

function _gibbs(eta, c)
    z = _ateta(eta, c)
    return z.a + z.Z - 1.0 - log(z.Z)
end

# Residual chemical potential divided by RT (equivalently by kT per molecule).
function _chemical(T, rho, x, model, c=_context(T, x, model))
    z = _ateta(rho * c.c, c)
    n = length(x)
    if n == 1
        return (a=z.a, Z=z.Z, mu=[z.a + z.Z - 1.0])
    end
    grad = zeros(n)
    for k in 1:n
        xd = [D(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        cd = _context(T, xd, model)
        grad[k] = _ateta(rho * cd.c, cd).a.d
    end
    correction = sum(x .* grad)
    mu = [z.a + z.Z - 1.0 + grad[k] - correction for k in 1:n]
    return (a=z.a, Z=z.Z, mu=mu)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at fixed molar density. Density zero is allowed.
A finite negative calculated pressure is returned for such a prescribed state;
this does not assert mechanical stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    c = _context(T, xx, model)
    eta = rho * c.c
    _check_eta(eta)
    z = _ateta(eta, c)
    P = rho * R * T * z.Z
    A = R * T * z.a
    success = all(isfinite, (P, z.Z, A))
    return (P_Pa=P, Z=z.Z, Ares_J_mol=A, eta=eta,
            converged=success,
            message=success ? "evaluated" : "nonfinite thermodynamic result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density stable mechanical root for "vapor", the highest for
"liquid", or the minimum homogeneous Gibbs-energy root for "stable".

Sres_J_mol_K uses the fixed-(T,rho) ideal-gas reference of the supplied public
table. Sres_TP_J_mol_K additionally provides the fixed-(T,P) residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    mode = lowercase(String(phase))
    mode in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, model)
    roots = _roots(c, T, P, _branches(c))
    isempty(roots) && return _state_failure(n, "no mechanically stable density root")
    index = if mode == "vapor"
        1
    elseif mode == "liquid"
        length(roots)
    else
        argmin([_gibbs(e, c) for e in roots])
    end
    eta = roots[index]
    rho = eta / c.c
    z = _chemical(T, rho, xx, model, c)
    pcalc = rho * R * T * z.Z
    if !(z.Z > 0.0 && isfinite(pcalc)) ||
       abs(pcalc - P) > max(2.0e-7 * P, 1.0e-5)
        return _state_failure(n, "density root failed pressure closure")
    end
    ct = _context(D(T, 1.0), xx, model)
    aT = _ateta(rho * ct.c, ct).a.d
    A = R * T * z.a
    H = R * T * (-T * aT + z.Z - 1.0)
    Srho = -R * (z.a + T * aT)
    STP = Srho + R * log(z.Z)
    G = R * T * (z.a + z.Z - 1.0 - log(z.Z))
    lnphi = z.mu .- log(z.Z)
    if !all(isfinite, (rho, z.Z, A, H, Srho, STP, G)) || !all(isfinite, lnphi)
        return _state_failure(n, "nonfinite thermodynamic result")
    end
    return (rho_mol_m3=rho, rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
            Z=z.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Srho,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G, lnphi=lnphi,
            eta=eta, dP_drho=R * T * _slope(eta, c),
            density_roots_mol_m3=roots ./ c.c, phase=mode,
            converged=true, message="converged")
end

# Pure saturation, also used to initialize binary calculations.
function _saturation(T, x, model)
    c = _context(T, x, model)
    branches = _branches(c)
    length(branches) >= 2 || return nothing
    firstbranch, lastbranch = branches[1], branches[end]
    pressure(e) = (R * T / c.c) * e * _ateta(e, c).Z
    upper = min(pressure(firstbranch[2]), pressure(lastbranch[2]))
    lower = max(0.0, pressure(firstbranch[1]), pressure(lastbranch[1]))
    (isfinite(upper) && upper > lower && upper > 0.0) || return nothing
    hi = upper * (1.0 - 1.0e-9)
    lo = lower > 0.0 ? lower * (1.0 + 1.0e-9) : hi * 1.0e-12
    lo < hi || return nothing
    function delta(P)
        rr = _roots(c, T, P, branches)
        length(rr) >= 2 || return NaN
        return _gibbs(rr[end], c) - _gibbs(rr[1], c)
    end
    fl, fh = delta(lo), delta(hi)
    if lower == 0.0
        for j in 1:4
            (isfinite(fl) && fl > 0.0) && break
            lo *= 1.0e-6
            fl = delta(lo)
        end
    end
    (isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh)) ||
        return nothing
    lp = _bisect(l -> delta(exp(l)), log(lo), log(hi); rtol=1.0e-13)
    P = exp(lp)
    rr = _roots(c, T, P, branches)
    length(rr) >= 2 || return nothing
    ev, el = rr[1], rr[end]
    el > ev * (1.0 + 1.0e-5) || return nothing
    abs(delta(P)) < 1.0e-7 || return nothing
    pl, pv = pressure(el), pressure(ev)
    abs(pl - pv) <= max(1.0e-6 * P, 1.0e-5) || return nothing
    return (P=P, rhoL=el / c.c, rhoV=ev / c.c, etaL=el, etaV=ev)
end

function _logistic(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    end
    t = exp(w)
    return [t / (1.0 + t), 1.0 / (1.0 + t)]
end

# Unknowns: log(eta_liquid), log(eta_vapor), log(y1/y2).
# Chemical equilibrium is evaluated as log(rho*x) + mu_res, so intermediate
# iterates do not require taking the logarithm of a negative pressure.
function _bubble_data(u, T, x, model, cl)
    all(isfinite, u) || return nothing
    (-690.0 < u[1] < log(ETA_LIMIT) &&
     -690.0 < u[2] < log(ETA_LIMIT) &&
     abs(u[3]) < 650.0) || return nothing
    el, ev = exp(u[1]), exp(u[2])
    el > ev * (1.0 + 1.0e-8) || return nothing
    y = _logistic(u[3])
    cv = _context(T, y, model)
    rl, rv = el / cl.c, ev / cv.c
    rl > rv * (1.0 + 1.0e-8) || return nothing
    l = _chemical(T, rl, x, model, cl)
    v = _chemical(T, rv, y, model, cv)
    f = [l.Z - (rv / rl) * v.Z,
         log(rl / rv) + log(x[1]) - log(y[1]) + l.mu[1] - v.mu[1],
         log(rl / rv) + log(x[2]) - log(y[2]) + l.mu[2] - v.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, etaL=el, etaV=ev, rhoL=rl, rhoV=rv, y=y,
            l=l, v=v, cv=cv, PL=rl * R * T * l.Z, PV=rv * R * T * v.Z)
end

function _bubble_accept(d, T, cl)
    (d.PL > 0.0 && d.PV > 0.0 &&
     d.rhoL > d.rhoV * (1.0 + 1.0e-5) &&
     d.etaL > d.etaV * (1.0 + 1.0e-5)) || return false
    (_slope(d.etaL, cl) > 0.0 && _slope(d.etaV, d.cv) > 0.0) || return false
    max(abs(d.f[2]), abs(d.f[3])) < 1.0e-7 || return false
    return abs(d.PL - d.PV) <= max(2.0e-7 * d.PV, 1.0e-5)
end

function _bubble_newton(seed, T, x, model, cl)
    u = copy(seed)
    d = _bubble_data(u, T, x, model, cl)
    d === nothing && return nothing
    for iteration in 1:90
        scale = max(d.rhoV / d.rhoL, 1.0e-8)
        f = copy(d.f)
        f[1] /= scale
        if maximum(abs, f) < 3.0e-9 && _bubble_accept(d, T, cl)
            return d
        end
        J = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            dp = _bubble_data(up, T, x, model, cl)
            dm = _bubble_data(um, T, x, model, cl)
            if dp !== nothing && dm !== nothing
                J[:, j] = (dp.f - dm.f) / (2.0 * h)
            elseif dp !== nothing
                J[:, j] = (dp.f - d.f) / h
            elseif dm !== nothing
                J[:, j] = (d.f - dm.f) / h
            else
                return nothing
            end
        end
        J[1, :] ./= scale
        all(isfinite, J) || return nothing
        merit = sum(abs2, f)
        accepted = false
        for attempt in 0:4
            step = try
                if attempt == 0
                    -(J \ f)
                else
                    a = transpose(J) * J
                    regularizer = Diagonal(max.(diag(a), 1.0e-8))
                    lambda = 10.0^(attempt - 7)
                    -((a + lambda * regularizer) \ (transpose(J) * f))
                end
            catch
                fill(NaN, 3)
            end
            all(isfinite, step) || continue
            reduction = max(1.0, abs(step[1]), abs(step[2]), abs(step[3]) / 3.0)
            step ./= reduction
            alpha = 1.0
            for ls in 1:22
                unew = u + alpha * step
                dn = _bubble_data(unew, T, x, model, cl)
                if dn !== nothing
                    fn = copy(dn.f)
                    fn[1] /= scale
                    if sum(abs2, fn) < merit * (1.0 - 1.0e-4 * alpha)
                        u, d = unew, dn
                        accepted = true
                        break
                    end
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return _bubble_accept(d, T, cl) ? d : nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_result(d)
    P = 0.5 * (d.PL + d.PV)
    return (P_Pa=P, y_vapor=d.y ./ sum(d.y),
            rho_liquid_mol_m3=d.rhoL, rho_vapor_mol_m3=d.rhoV,
            lnphi_liquid=d.l.mu .- log(d.l.Z),
            lnphi_vapor=d.v.mu .- log(d.v.Z),
            converged=true, message="converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence at prescribed liquid
composition. Pure endpoints are supported. Returns converged=false if a
distinct mechanically stable coexistence solution is not found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    cl = _context(T, x, model)

    if x[1] == 0.0 || x[2] == 0.0
        sat = _saturation(T, x, model)
        sat === nothing && return _bubble_failure("no pure-endpoint coexistence found")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="pure-endpoint saturation converged")
    end

    seeds = Vector{Float64}[]
    sat1 = _saturation(T, [1.0, 0.0], model)
    sat2 = _saturation(T, [0.0, 1.0], model)
    if sat1 !== nothing && sat2 !== nothing
        P0 = x[1] * sat1.P + x[2] * sat2.P
        y0 = [x[1] * sat1.P / P0, x[2] * sat2.P / P0]
        cv = _context(T, y0, model)
        rl = 1.0 / (x[1] / sat1.rhoL + x[2] / sat2.rhoL)
        el = min(rl * cl.c, 0.95 * ETA_LIMIT)
        ev = min(P0 / (R * T) * cv.c, 0.8 * el, 0.7 * rl * cv.c)
        push!(seeds, [log(el), log(max(ev, 1.0e-25)), log(y0[1] / y0[2])])
    end

    # Dense-phase chemical potentials supply parameterized Henry/Raoult-like
    # initial estimates without critical-property tables or compound identities.
    for el in (0.42, 0.30, 0.53, 0.20, 0.62)
        rl = el / cl.c
        l = _chemical(T, rl, x, model, cl)
        t = log.(x) + l.mu
        w = clamp(t[1] - t[2], -600.0, 600.0)
        y = _logistic(w)
        cv = _context(T, y, model)
        top = max(t[1], t[2])
        logsum = top + log(exp(t[1] - top) + exp(t[2] - top))
        upper = min(0.8 * el, 0.7 * rl * cv.c)
        lev = clamp(log(rl) + logsum + log(cv.c), -60.0, log(upper))
        push!(seeds, [log(el), lev, w])
    end

    for el in (0.40, 0.27, 0.55)
        rl = el / cl.c
        l = _chemical(T, rl, x, model, cl)
        for y1 in (x[1], 0.01, 0.10, 0.50, 0.90, 0.99, 1.0e-6, 1.0 - 1.0e-6)
            y = [y1, 1.0 - y1]
            cv = _context(T, y, model)
            upper = min(0.8 * el, 0.7 * rl * cv.c)
            logrv = log(rl) + 0.5 * sum(log.(x) + l.mu - log.(y))
            ev = exp(clamp(logrv + log(cv.c), -55.0, log(upper)))
            w = log(y[1] / y[2])
            push!(seeds, [log(el), log(ev), w])
            push!(seeds, [log(el), log(min(0.025, upper)), w])
        end
    end
    for el in (0.16, 0.22, 0.30)
        for shift in (-0.5, 0.5)
            w = log(x[1] / x[2]) + shift
            cv = _context(T, _logistic(w), model)
            ev = min(0.65 * el, 0.65 * el * cv.c / cl.c)
            push!(seeds, [log(el), log(ev), w])
        end
    end

    for seed in seeds
        d = _bubble_newton(seed, T, x, model, cl)
        d === nothing && continue
        P = 0.5 * (d.PL + d.PV)
        # Verify that the converged phases are the requested outer stable roots.
        lr = _roots(cl, T, P, _branches(cl))
        vr = _roots(d.cv, T, P, _branches(d.cv))
        (isempty(lr) || isempty(vr)) && continue
        if abs(lr[end] - d.etaL) <= 2.0e-5 * d.etaL &&
           abs(vr[1] - d.etaV) <= 2.0e-5 * d.etaV
            return _bubble_result(d)
        end
    end
    return _bubble_failure(
        "no distinct mechanically stable vapor-liquid solution found by multistart iteration")
end

end