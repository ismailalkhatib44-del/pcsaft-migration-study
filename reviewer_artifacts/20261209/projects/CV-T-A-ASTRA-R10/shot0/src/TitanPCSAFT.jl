module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1.0e-10

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6;
# each tuple contains the coefficients for segment-number orders 0:2.
const AC = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const BC = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A small, private forward-mode differentiation type. Derivatives of the
# Helmholtz expression are evaluated by the chain rule, without a dependency
# or differencing step. The bubble solver alone differences its residual
# Jacobian; the residual chemical potentials themselves use these derivatives.
struct _D <: Number
    v::Float64
    d::Float64
end

Base.zero(::Type{_D}) = _D(0.0, 0.0)
Base.zero(::_D) = zero(_D)
Base.one(::Type{_D}) = _D(1.0, 0.0)
Base.one(::_D) = one(_D)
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

function Base.:/(a::_D, b::_D)
    v = a.v / b.v
    return _D(v, (a.d - v * b.d) / b.v)
end
Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
Base.:/(a::Real, b::_D) = _D(a / b.v, -a * b.d / b.v^2)
Base.inv(a::_D) = 1 / a

function Base.:^(a::_D, n::Integer)
    n == 0 && return one(_D)
    n == 1 && return a
    return _D(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::_D) = _D(exp(a.v), exp(a.v) * a.d)
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1 + a.v))

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    epsilon_pair::Matrix{Float64}
    sigma3_pair::Matrix{Float64}
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = [Float64(t) for t in v]
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component vectors must have equal lengths"))
    all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0, mm) && all(t -> t > 0, ss) &&
        all(t -> t > 0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = [Float64(kij[i, j]) for i in 1:n, j in 1:n]
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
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
    ep = [sqrt(ee[i]) * sqrt(ee[j]) * (1 - kk[i, j])
          for i in 1:n, j in 1:n]
    sp = [((ss[i] + ss[j]) / 2)^3 for i in 1:n, j in 1:n]
    all(isfinite, ep) && all(isfinite, sp) ||
        throw(ArgumentError("parameters exceed the numerical range"))
    return xx, _Parameters(mm, ss, ee, ep, sp)
end

function _masses(v, n)
    a = _vector(v, "molar_mass_g_mol")
    length(a) == n ||
        throw(DimensionMismatch("molar-mass and composition lengths differ"))
    all(t -> t > 0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    return a
end

# Context construction also works with a differentiated temperature or an
# unconstrained differentiated mole fraction. Never normalize x here:
# the independent composition derivatives in Eq. A.33 require that extension.
function _context(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    q0 = sum(x[i] * p.m[i] for i in 1:n)
    q1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    q2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    q3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    h1 = (q0 - 1) / q0
    h2 = h1 * (q0 - 2) / q0
    aa = [AC[i][1] + h1 * AC[i][2] + h2 * AC[i][3] for i in 1:7]
    bb = [BC[i][1] + h1 * BC[i][2] + h2 * BC[i][3] for i in 1:7]
    s1 = sum(x[i] * x[j] * p.m[i] * p.m[j] *
             (p.epsilon_pair[i, j] / T) * p.sigma3_pair[i, j]
             for i in 1:n, j in 1:n)
    s2 = sum(x[i] * x[j] * p.m[i] * p.m[j] *
             (p.epsilon_pair[i, j] / T)^2 * p.sigma3_pair[i, j]
             for i in 1:n, j in 1:n)
    weights = [x[i] * (p.m[i] - 1) for i in 1:n]
    return (
        mbar=q0, d=d, q3=q3, q2q3=q2 / q3,
        r1=q1 * q2 / (q0 * q3),
        r2=q2^3 / (q0 * q3^2),
        weights=weights, aa=aa, bb=bb, s1=s1, s2=s2,
        scale=(pi / 6 * N_A * ANGSTROM3) * q3,
    )
end

# A.4-A.19 and A.25-A.31, using density-independent moment ratios.
# This rearrangement removes the removable singularities at zero density.
# a = Ares/(nRT); Z includes the ideal-gas contribution.
function _point(c, eta)
    u = 1 - eta
    z2 = eta * c.q2q3
    ahs = 3 * c.r1 * eta / u +
          c.r2 * eta / u^2 + (c.r2 - 1) * log1p(-eta)
    zhs = eta / u + 3 * c.r1 * eta / u^2 +
          c.r2 * eta^2 * (3 - eta) / u^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.d)
        d = c.d[i]
        gm1 = eta / u + 1.5 * d * z2 / u^2 +
              0.5 * d^2 * z2^2 / u^3
        dg = eta / u^2 +
             (d / 2) * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
             (d^2 / 4) * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        ahc -= c.weights[i] * log1p(gm1)
        zhc -= c.weights[i] * dg / (1 + gm1)
    end
    i1 = c.aa[7]
    i2 = c.bb[7]
    j1 = 7 * c.aa[7]
    j2 = 7 * c.bb[7]
    for k in 6:-1:1
        i1 = i1 * eta + c.aa[k]
        i2 = i2 * eta + c.bb[k]
        j1 = j1 * eta + k * c.aa[k]
        j2 = j2 * eta + k * c.bb[k]
    end
    c1 = 1 / (1 + c.mbar * (8 * eta - 2 * eta^2) / u^4 +
              (1 - c.mbar) *
              (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (u^2 * (2 - eta)^2))
    c2 = -c1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3)
    )
    number_density_A3 = 6 * eta / (pi * c.q3)
    adisp = -2 * pi * number_density_A3 * i1 * c.s1 -
            pi * number_density_A3 * c.mbar * c1 * i2 * c.s2
    zdisp = -2 * pi * number_density_A3 * j1 * c.s1 -
            pi * number_density_A3 * c.mbar *
            (c1 * j2 + c2 * eta * i2) * c.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

function _raw(T, rho, x, p)
    c = _context(T, x, p)
    return _point(c, rho * c.scale)
end

function _mu(T, rho, x, p, c, eta)
    v = _point(c, eta)
    n = length(x)
    n == 1 && return [v.a + v.Z - 1]
    ax = zeros(n)
    for k in 1:n
        xd = [_D(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        ax[k] = _raw(T, rho, xd, p).a.d
    end
    avg = sum(x .* ax)
    return [v.a + v.Z - 1 + ax[k] - avg for k in 1:n]
end

_pressure_eta(c, T, eta) = (eta / c.scale) * R * T * _point(c, eta).Z

function _slope(c, eta)
    z = _point(c, _D(eta, 1.0)).Z
    # dP/drho divided by RT.
    return z.v + eta * z.d
end

function _bisect_zero(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) ||
        error("nonfinite value at a root bracket")
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) ||
        error("root is not bracketed")
    best = abs(fl) < abs(fh) ? lo : hi
    bestf = min(abs(fl), abs(fh))
    for iteration in 1:100
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && return best
        fm = f(mid)
        isfinite(fm) || error("nonfinite value during root search")
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        fm == 0 && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    return best
end

# Locate mechanical spinodals first, then bracket pressure roots on the
# mechanically stable intervals. No unbounded Newton steps in density.
function _spinodals(c)
    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(0.01); length=48)),
        collect(range(0.0, ETA_MAX; length=641)),
    )
    sort!(grid)
    unique!(grid)
    roots = Float64[]
    lo = grid[1]
    fl = _slope(c, lo)
    for hi in grid[2:end]
        fh = _slope(c, hi)
        isfinite(fl) && isfinite(fh) ||
            error("nonfinite pressure derivative in the packing domain")
        if fl == 0
            if lo > 0 && (isempty(roots) || abs(lo - roots[end]) > 1.0e-10)
                push!(roots, lo)
            end
        elseif fh == 0 || signbit(fl) != signbit(fh)
            r = fh == 0 ? hi : _bisect_zero(e -> _slope(c, e), lo, hi)
            if isempty(roots) || abs(r - roots[end]) > 1.0e-10
                push!(roots, r)
            end
        end
        lo, fl = hi, fh
    end
    return roots
end

function _density_roots(c, T, P)
    bounds = vcat([0.0], _spinodals(c), [ETA_MAX])
    roots = Float64[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        _slope(c, (lo + hi) / 2) > 0 || continue
        fl = _pressure_eta(c, T, lo) - P
        fh = _pressure_eta(c, T, hi) - P
        isfinite(fl) && isfinite(fh) ||
            error("nonfinite pressure in the packing domain")
        if fl == 0 || fh == 0 || signbit(fl) != signbit(fh)
            eta = fl == 0 ? lo :
                  fh == 0 ? hi :
                  _bisect_zero(e -> _pressure_eta(c, T, e) - P, lo, hi)
            if eta > 0 && _slope(c, eta) > 0
                if isempty(roots) || abs(eta - roots[end]) >
                   1.0e-10 * max(eta, roots[end])
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), phi=fill(NaN, n),
        converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density zero is
accepted as the ideal-gas limit; negative density is rejected. Z is the total
compressibility factor and Ares is molar residual Helmholtz energy.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    eta = rho * c.scale
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical domain"))
    v = _point(c, eta)
    pressure = rho * R * T * v.Z
    ok = all(isfinite, (pressure, v.Z, v.a))
    return (
        P_Pa=pressure, Z=v.Z, Ares_J_mol=R * T * v.a,
        eta=eta, converged=ok,
        message=ok ? "evaluated" : "nonfinite equation-of-state result",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". Select the lowest-density,
highest-density, or minimum-Gibbs-energy mechanically stable homogeneous
root, respectively. The last choice does not perform a mixture flash.

Sres_J_mol_K uses the ideal gas at the same T and density, matching the
disclosed public table. Sres_PT_J_mol_K instead uses the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    c = _context(T, xx, p)
    roots = _density_roots(c, T, P)
    isempty(roots) &&
        return _failed_state(length(xx), "no mechanically stable density root found")
    eta = roots[1]
    if ph == "liquid"
        eta = roots[end]
    elseif ph == "stable"
        gbest = Inf
        for e in roots
            v = _point(c, e)
            v.Z > 0 || continue
            g = v.a + v.Z - 1 - log(v.Z)
            if g < gbest
                gbest, eta = g, e
            end
        end
    end
    rho = eta / c.scale
    v = _point(c, eta)
    v.Z > 0 ||
        return _failed_state(length(xx), "selected root has nonpositive Z")
    mu = _mu(T, rho, xx, p, c, eta)
    lnphi = mu .- log(v.Z)
    at = _raw(_D(T, 1.0), rho, xx, p).a.d
    A = R * T * v.a
    H = R * T * (-T * at + v.Z - 1)
    S = -R * (v.a + T * at)
    Spt = S + R * log(v.Z)
    G = R * T * (v.a + v.Z - 1 - log(v.Z))
    pcalc = rho * R * T * v.Z
    residual = abs(pcalc - P) / max(P, 1.0)
    ok = all(isfinite, (rho, v.Z, A, H, S, Spt, G)) &&
         all(isfinite, lnphi) && residual <= 5.0e-8
    return (
        T_K=T, P_Pa=pcalc,
        rho_mol_m3=rho, rho_kg_m3=rho * sum(xx .* masses) / 1000,
        Z=v.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
        Sres_PT_J_mol_K=Spt, Gres_J_mol=G,
        lnphi=lnphi, phi=exp.(lnphi), mu_res_over_RT=mu,
        eta=eta, root_count=length(roots), phase=ph,
        pressure_residual=residual, converged=ok,
        message=ok ? "converged" : "root verification failed",
    )
end

# A stable logistic representation retains the trace component even when
# subtraction from unity would round it to zero.
function _binary_y(w)
    if w >= 0
        t = exp(-w)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(w)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

# Bubble residuals in log densities and, for two active species, log(y1/y2).
# f_i/(RT) = x_i*rho*exp(mu_i^res/RT), so evaluation remains meaningful
# during iterations with negative trial pressure.
function _bubble_residual(u, T, x, p, cl, active)
    all(isfinite, u) || return nothing
    abs(u[1]) < 700 && abs(u[2]) < 700 || return nothing
    u[1] - u[2] > log(1.0001) || return nothing
    if length(active) == 2
        abs(u[3]) <= 700 || return nothing
        y = _binary_y(u[3])
    else
        y = copy(x)
    end
    rl, rv = exp(u[1]), exp(u[2])
    cv = _context(T, y, p)
    el, ev = rl * cl.scale, rv * cv.scale
    0 < el < ETA_MAX && 0 < ev < ETA_MAX || return nothing
    vl, vv = _point(cl, el), _point(cv, ev)
    ml = _mu(T, rl, x, p, cl, el)
    mv = _mu(T, rv, y, p, cv, ev)
    f = zeros(length(active) + 1)
    f[1] = vl.Z - (rv / rl) * vv.Z
    for (j, i) in enumerate(active)
        f[j + 1] = log(x[i]) + u[1] + ml[i] -
                   log(y[i]) - u[2] - mv[i]
    end
    all(isfinite, f) || return nothing
    return (
        f=f, y=y, rl=rl, rv=rv, el=el, ev=ev, cv=cv,
        pl=rl * R * T * vl.Z, pv=rv * R * T * vv.Z,
    )
end

function _verify_bubble(b, T, x, p, cl, iterations)
    b.pl > 0 && b.pv > 0 || return nothing
    pressure = (b.pl + b.pv) / 2
    pres = abs(b.pl - b.pv) / pressure
    pres <= 2.0e-7 || return nothing
    maximum(abs.(b.f[2:end])) <= 2.0e-8 || return nothing
    _slope(cl, b.el) > 0 && _slope(b.cv, b.ev) > 0 || return nothing
    # Reject intermediate-density roots and the trivial identical-phase root.
    b.rl > 1.0001 * b.rv || return nothing
    lr = _density_roots(cl, T, pressure)
    vr = _density_roots(b.cv, T, pressure)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(lr[end] - b.el) <= 1.0e-5 * b.el || return nothing
    abs(vr[1] - b.ev) <= 1.0e-5 * b.ev || return nothing
    return (
        P_Pa=pressure, y_vapor=b.y,
        rho_liquid_mol_m3=b.rl, rho_vapor_mol_m3=b.rv,
        pressure_residual=pres,
        log_fugacity_residual=copy(b.f[2:end]),
        iterations=iterations, converged=true, message="converged",
    )
end

function _solve_coexistence(u0, T, x, p, cl, active)
    u = copy(u0)
    b = _bubble_residual(u, T, x, p, cl, active)
    b === nothing && return nothing
    nv = length(u)
    for iteration in 1:100
        f = b.f
        if maximum(abs.(f)) < 2.0e-10
            return _verify_bubble(b, T, x, p, cl, iteration)
        end
        jac = zeros(nv, nv)
        h = 1.0e-5
        for j in 1:nv
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            bp = _bubble_residual(up, T, x, p, cl, active)
            bm = _bubble_residual(um, T, x, p, cl, active)
            if bp !== nothing && bm !== nothing
                jac[:, j] = (bp.f - bm.f) / (2 * h)
            elseif bp !== nothing
                jac[:, j] = (bp.f - f) / h
            elseif bm !== nothing
                jac[:, j] = (f - bm.f) / h
            else
                return nothing
            end
        end
        merit = sum(abs2, f)
        accepted = false
        # Newton first, then regularized least-squares directions if necessary.
        for regularization in (0.0, 1.0e-8, 1.0e-5, 1.0e-2, 1.0, 100.0)
            step = try
                if regularization == 0
                    -(jac \ f)
                else
                    -((transpose(jac) * jac + regularization * I) \
                      (transpose(jac) * f))
                end
            catch err
                if err isa SingularException || err isa PosDefException ||
                   err isa LAPACKException
                    fill(NaN, nv)
                else
                    rethrow()
                end
            end
            all(isfinite, step) || continue
            limiter = max(1.0, abs(step[1]), abs(step[2]))
            nv == 3 && (limiter = max(limiter, abs(step[3]) / 2))
            step ./= limiter
            fraction = 1.0
            for backtrack in 1:24
                trial = u .+ fraction .* step
                bt = _bubble_residual(trial, T, x, p, cl, active)
                if bt !== nothing &&
                   sum(abs2, bt.f) < merit * (1 - 1.0e-4 * fraction)
                    u, b = trial, bt
                    accepted = true
                    break
                end
                fraction /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point by equality of pressure and component
fugacities. Pure-composition endpoints are supported. The returned phases
must be distinct, mechanically stable, and the outer density roots.

No coexistence found, including unresolved near-critical states, is reported
with converged=false. No critical-property or compound-name database is used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    active = findall(t -> t > 0, x)
    cl = _context(T, x, p)
    spin = _spinodals(cl)
    initial_eta = 0.42
    if !isempty(spin)
        lo = spin[end]
        plow = _pressure_eta(cl, T, lo)
        phigh = _pressure_eta(cl, T, ETA_MAX)
        if plow < 0 && phigh > 0
            initial_eta = _bisect_zero(e -> _pressure_eta(cl, T, e), lo, ETA_MAX)
        else
            initial_eta = lo + 0.06 * (ETA_MAX - lo)
        end
    end
    seeds = unique([
        clamp(initial_eta, 1.0e-5, ETA_MAX - 0.005),
        clamp(initial_eta + 0.035, 1.0e-5, ETA_MAX - 0.005),
        0.40, 0.48, 0.30, 0.55,
    ])
    for eta in seeds
        rl = eta / cl.scale
        ml = _mu(T, rl, x, p, cl, eta)
        logw = [log(x[i]) + ml[i] for i in active]
        all(isfinite, logw) || continue
        largest = maximum(logw)
        logtotal = largest + log(sum(exp.(logw .- largest)))
        logrl = log(rl)
        for factor in (1.0, 0.3, 2.0)
            logrv = clamp(logrl + logtotal + log(factor),
                          logrl - 25, logrl + log(0.4))
            if length(active) == 2
                u = [logrl, logrv, clamp(logw[1] - logw[2], -690.0, 690.0)]
            else
                u = [logrl, logrv]
            end
            answer = _solve_coexistence(u, T, x, p, cl, active)
            answer !== nothing && return answer
        end
    end
    return _failed_bubble(
        "no verified distinct liquid-vapor coexistence found; " *
        "the state may be supercritical or the numerical search may have failed"
    )
end

end