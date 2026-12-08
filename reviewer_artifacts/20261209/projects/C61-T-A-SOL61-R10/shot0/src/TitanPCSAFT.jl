module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1e-30
const ETA_MAX = pi / (3 * sqrt(2.0))
const CS = 1e-24

# Gross and Sadowski (2001), Table 1. Each row is (c0i,c1i,c2i);
# the tuple index is the polynomial power plus one.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    energy1::Matrix{Float64}
    energy2::Matrix{Float64}
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numbers"))
    end
    all(isfinite, a) || throw(ArgumentError("$label must be finite"))
    return a
end

function _positive(value, label)
    a = try
        Float64(value)
    catch
        throw(ArgumentError("$label must be a real scalar"))
    end
    (isfinite(a) && a > 0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return a
end

function _composition(v, n)
    x = _vector(v, "composition")
    length(x) == n || throw(ArgumentError("composition has the wrong length"))
    all(t -> t >= 0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(x)
    isapprox(s, 1.0; atol=1e-10, rtol=1e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return x ./ s
end

function _prepare(x, m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    1 <= n <= 2 || throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("parameter vectors must have equal lengths"))
    all(t -> t > 0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t >= 0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    xx = _composition(x, n)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    e1 = zeros(n, n)
    e2 = zeros(n, n)
    for i in 1:n, j in 1:n
        diameter = (ss[i] + ss[j]) / 2
        energy = sqrt(ee[i]) * sqrt(ee[j]) * (1 - kk[i, j])
        factor = mm[i] * mm[j] * diameter^3
        e1[i, j] = factor * energy
        e2[i, j] = factor * energy^2
    end
    all(isfinite, e1) && all(isfinite, e2) ||
        throw(ArgumentError("parameters overflow Float64 mixing rules"))
    return xx, Parameters(mm, ss, ee, e1, e2)
end

function _masses(v, n)
    a = _vector(v, "molar_mass_g_mol")
    length(a) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(t -> t > 0, a) || throw(ArgumentError("molar masses must be positive"))
    return a
end

function _poly(c, eta)
    v = c[7]
    for j in 6:-1:1
        v = v * eta + c[j]
    end
    return v
end

# d(eta I)/d eta, evaluated without negative powers at eta = 0.
function _weightedpoly(c, eta)
    v = 7 * c[7]
    for j in 6:-1:1
        v = v * eta + j * c[j]
    end
    return v
end

# The kernel is analytic in T, rho and independently varied x_i.
# This permits complex-step differentiation without external packages.
# rho is mol/m^3; number density and all microscopic lengths use angstrom.
function _core(T, rho, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    c0 = sum(x[i] * p.m[i] for i in 1:n)
    c1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    c2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    c3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    number_density = rho * NUMBER_DENSITY_FACTOR
    zeta2 = (pi / 6) * number_density * c2
    eta = (pi / 6) * number_density * c3
    q = 1 - eta

    # Algebraic rewriting of A.6 and A.26 avoids division by density,
    # and preserves the exact zero-density limit.
    q1 = c1 * c2 / (c0 * c3)
    q2 = c2^3 / (c0 * c3^2)
    ahs = 3 * q1 * eta / q + q2 * eta / q^2 +
          (q2 - 1) * log1p(-eta)
    zhs = eta / q + 3 * q1 * eta / q^2 +
          q2 * eta^2 * (3 - eta) / q^3
    ahc = c0 * ahs
    zhc = c0 * zhs
    for i in 1:n
        h = d[i] / 2
        gm1 = eta / q + 3 * h * zeta2 / q^2 +
              2 * h^2 * zeta2^2 / q^3
        g = 1 + gm1
        rho_dg = eta / q^2 +
                 h * (3 * zeta2 / q^2 + 6 * zeta2 * eta / q^3) +
                 h^2 * (4 * zeta2^2 / q^3 +
                        6 * zeta2^2 * eta / q^4)
        chain = x[i] * (p.m[i] - 1)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rho_dg / g
    end

    f = (c0 - 1) / c0
    f2 = f * (c0 - 2) / c0
    ai = ntuple(j -> AC[j][1] + f * AC[j][2] + f2 * AC[j][3], 7)
    bi = ntuple(j -> BC[j][1] + f * BC[j][2] + f2 * BC[j][3], 7)
    i1 = _poly(ai, eta)
    i2 = _poly(bi, eta)
    di1 = _weightedpoly(ai, eta)
    di2 = _weightedpoly(bi, eta)
    c_one = inv(1 + c0 * (8 * eta - 2 * eta^2) / q^4 +
                (1 - c0) *
                (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
                (q^2 * (2 - eta)^2))
    c_two = -c_one^2 *
            (c0 * (-4 * eta^2 + 20 * eta + 8) / q^5 +
             (1 - c0) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
             (q^3 * (2 - eta)^3))

    s1 = zero(T + rho + x[1])
    s2 = zero(s1)
    for i in 1:n, j in 1:n
        s1 += x[i] * x[j] * p.energy1[i, j] / T
        s2 += x[i] * x[j] * p.energy2[i, j] / T^2
    end
    adisp = -2 * pi * number_density * i1 * s1 -
             pi * number_density * c0 * c_one * i2 * s2
    zdisp = -2 * pi * number_density * di1 * s1 -
             pi * number_density * c0 *
             (c_one * di2 + c_two * eta * i2) * s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta,
            ahc=ahc, adisp=adisp)
end

function _packing_volume(T, x, p)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in eachindex(x)]
    return (pi / 6) * NUMBER_DENSITY_FACTOR *
           sum(x[i] * p.m[i] * d[i]^3 for i in eachindex(x))
end

function _pressure(T, rho, x, p)
    return rho * R * T * _core(T, rho, x, p).Z
end

function _dpdrho(T, rho, x, p)
    h = CS * max(rho, 1.0)
    return imag(_pressure(T, complex(rho, h), x, p)) / h
end

function _chemical(T, rho, x, p)
    c = _core(T, rho, x, p)
    ax = zeros(length(x))
    cx = ComplexF64.(x)
    for k in eachindex(x)
        cx[k] = complex(x[k], CS)
        ax[k] = imag(_core(T, rho, cx, p).a) / CS
        cx[k] = complex(x[k], 0.0)
    end
    mu = c.a + c.Z - 1 .+ ax .- dot(x, ax)
    return c, mu
end

function _bisect(f, left, right; maxiter=240)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) || return NaN
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) || return NaN
    for _ in 1:maxiter
        mid = a + (b - a) / 2
        if mid == a || mid == b
            return abs(fa) < abs(fb) ? a : b
        end
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return abs(fa) < abs(fb) ? a : b
end

function _goldenmin(f, a, b)
    golden = (sqrt(5.0) - 1) / 2
    u = b - golden * (b - a)
    v = a + golden * (b - a)
    fu, fv = f(u), f(v)
    for _ in 1:55
        if fu < fv
            b, v, fv = v, u, fu
            u = b - golden * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + golden * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? u : v
end

_pressure_eta(ctx, e) = _pressure(ctx.T, e / ctx.volume, ctx.x, ctx.model)
_slope_eta(ctx, e) = imag(_pressure_eta(ctx, complex(e, CS))) / CS

# Locate extrema first, then solve on increasing-pressure intervals.
# Refining local minima of the slope also detects narrow subcritical loops
# whose two spinodals fall between adjacent coarse grid samples.
function _profile(T, x, p)
    volume = _packing_volume(T, x, p)
    ctx = (T=T, x=x, model=p, volume=volume)
    grid = sort!(unique!(vcat(
        collect(range(0.0, ETA_MAX; length=1025)),
        exp.(collect(range(log(1e-14), log(0.02); length=97))),
    )))
    slopes = [_slope_eta(ctx, e) for e in grid]
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _goldenmin(e -> _slope_eta(ctx, e),
                                   grid[i - 1], grid[i + 1]))
        end
    end
    if !isempty(extra)
        grid = sort!(unique!(vcat(grid, extra)))
        slopes = [_slope_eta(ctx, e) for e in grid]
    end
    cuts = [0.0, ETA_MAX]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        da, db = slopes[i], slopes[i + 1]
        isfinite(da) && isfinite(db) || continue
        da == 0 && push!(cuts, a)
        if signbit(da) != signbit(db)
            s = _bisect(e -> _slope_eta(ctx, e), a, b)
            isfinite(s) && push!(cuts, s)
        end
    end
    sort!(unique!(cuts))
    intervals = NamedTuple[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        hi > lo || continue
        if _slope_eta(ctx, (lo + hi) / 2) > 0
            pl, ph = _pressure_eta(ctx, lo), _pressure_eta(ctx, hi)
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(intervals, (left=lo, right=hi, p_left=pl, p_right=ph))
            end
        end
    end
    return merge(ctx, (intervals=intervals,))
end

function _root_in_interval(ctx, interval, P)
    interval.p_left <= P <= interval.p_right || return NaN
    a, b = interval.left, interval.right
    if a == 0
        # Start near the ideal density so very small pressures do not
        # require bisection from a macroscopic upper packing fraction.
        limit = b
        b = min(limit, max(2 * P * ctx.volume / (R * ctx.T), floatmin(Float64)))
        while b < limit && _pressure_eta(ctx, b) < P
            b = min(limit, 2 * b)
        end
    end
    e = _bisect(t -> _pressure_eta(ctx, t) - P, a, b)
    return e / ctx.volume
end

function _density_roots(ctx, P)
    roots = Float64[]
    for interval in ctx.intervals
        rho = _root_in_interval(ctx, interval, P)
        if isfinite(rho) && rho > 0 &&
           _dpdrho(ctx.T, rho, ctx.x, ctx.model) > 0
            if isempty(roots) || abs(rho - roots[end]) > 1e-10 * rho
                push!(roots, rho)
            end
        end
    end
    return sort!(roots)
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

Evaluate the non-associating PC-SAFT pressure at a specified molar density.
Ares is the molar residual Helmholtz energy at the same T and density.
Negative calculated pressure is permitted for a prescribed density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    xx, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    eta = rho * _packing_volume(T, xx, p)
    0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    c = _core(T, rho, xx, p)
    P = rho * R * T * c.Z
    ok = isfinite(P) && isfinite(c.Z) && isfinite(c.a)
    return (P_Pa=P, Z=c.Z, Ares_J_mol=R * T * c.a,
            eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "stable", "vapor" or "liquid". Vapor and liquid select the
lowest and highest mechanically stable density roots, respectively.
Stable selects the root with the smallest residual Gibbs energy.

Sres_J_mol_K is the fixed-density residual entropy, matching the supplied
public table. Sres_PT_J_mol_K additionally includes R*log(Z), as in A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    ctx = _profile(T, xx, p)
    roots = _density_roots(ctx, P)
    isempty(roots) && return _failed_state(length(xx),
        "No positive mechanically stable pressure root below close packing.")
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        gibbs = [begin
            c = _core(T, density, xx, p)
            c.a + c.Z - 1 - log(c.Z)
        end for density in roots]
        argmin(gibbs)
    end
    rho = roots[index]
    c, mu = _chemical(T, rho, xx, p)
    c.Z > 0 || return _failed_state(length(xx), "Nonpositive Z at pressure root.")
    h = CS * T
    aT = imag(_core(complex(T, h), rho, xx, p).a) / h
    logz = log(c.Z)
    lnphi = mu .- logz
    A = R * T * c.a
    H = R * T * (-T * aT + c.Z - 1)
    Srho = R * (-c.a - T * aT)
    Spt = Srho + R * logz
    G = R * T * (c.a + c.Z - 1 - logz)
    calculated_P = rho * R * T * c.Z
    residual = abs(calculated_P - P) / P
    ok = all(isfinite, (rho, c.Z, A, H, Srho, Spt, G)) &&
         all(isfinite, lnphi) &&
         abs(calculated_P - P) <= max(1e-5, 2e-8 * P)
    return (
        rho_mol_m3=rho, rho_kg_m3=rho * dot(xx, masses) / 1000,
        Z=c.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=Srho, Sres_PT_J_mol_K=Spt, Gres_J_mol=G,
        lnphi=lnphi, phi=exp.(lnphi), mures_RT=mu,
        eta=c.eta, P_Pa=calculated_P, x=copy(xx),
        pressure_residual_relative=residual, density_root_count=length(roots),
        converged=ok,
        message=ok ? "Converged." : "Pressure closure or finite-value check failed.",
    )
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _logsumexp(v)
    a = maximum(v)
    return a + log(sum(exp(t - a) for t in v))
end

function _logistic_pair(w)
    if w >= 0
        e = exp(-w)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(w)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

_logit(y) = log(y[1]) - log(y[2])

# Bubble equations use residual chemical potentials rather than log(phi).
# mu_res + log(rho*x) is defined even if an intermediate liquid pressure
# is negative. At positive equal pressure it is exactly fugacity equality.
function _bubble_residual(T, x, p, u)
    all(isfinite, u) || return nothing
    abs(u[1]) < 700 && abs(u[2]) < 700 && abs(u[3]) < 700 || return nothing
    rl, rv = exp(u[1]), exp(u[2])
    rl > rv * (1 + 1e-6) || return nothing
    y = _logistic_pair(u[3])
    all(t -> t > 0 && isfinite(t), y) || return nothing
    el = rl * _packing_volume(T, x, p)
    ev = rv * _packing_volume(T, y, p)
    0 < el < ETA_MAX && 0 < ev < ETA_MAX || return nothing
    _dpdrho(T, rl, x, p) > 0 && _dpdrho(T, rv, y, p) > 0 || return nothing
    cl, ml = _chemical(T, rl, x, p)
    cv, mv = _chemical(T, rv, y, p)
    F = [
        log(x[1]) + u[1] + ml[1] - log(y[1]) - u[2] - mv[1],
        log(x[2]) + u[1] + ml[2] - log(y[2]) - u[2] - mv[2],
        (rl / rv) * cl.Z - cv.Z,
    ]
    all(isfinite, F) || return nothing
    pl = rl * R * T * cl.Z
    pv = rv * R * T * cv.Z
    return (F=F, rl=rl, rv=rv, y=y, pl=pl, pv=pv)
end

function _bubble_newton(T, x, p, rl, rv, y; maxiter=90)
    rl > 0 && rv > 0 && all(t -> t > 0, y) || return nothing
    u = [log(rl), log(rv), _logit(y)]
    current = _bubble_residual(T, x, p, u)
    current === nothing && return nothing
    for iteration in 1:maxiter
        F = current.F
        if maximum(abs.(F)) < 2e-9 &&
           current.pl > 0 && current.pv > 0 &&
           abs(current.pl - current.pv) <=
               max(1e-4, 2e-8 * max(current.pl, current.pv))
            return merge(current, (iterations=iteration,))
        end
        J = zeros(3, 3)
        h = 1e-5
        for k in 1:3
            up, um = copy(u), copy(u)
            up[k] += h
            um[k] -= h
            fp = _bubble_residual(T, x, p, up)
            fm = _bubble_residual(T, x, p, um)
            if fp !== nothing && fm !== nothing
                J[:, k] = (fp.F .- fm.F) ./ (2 * h)
            elseif fp !== nothing
                J[:, k] = (fp.F .- F) ./ h
            elseif fm !== nothing
                J[:, k] = (F .- fm.F) ./ h
            else
                return nothing
            end
        end
        step = try
            -(J \ F)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        limiter = max(abs(step[1]) / 0.7, abs(step[2]) / 0.9,
                      abs(step[3]) / 2.5, 1.0)
        step ./= limiter
        merit = sum(abs2, F)
        accepted = false
        alpha = 1.0
        for _ in 1:35
            trial_u = u .+ alpha .* step
            trial = _bubble_residual(T, x, p, trial_u)
            if trial !== nothing &&
               sum(abs2, trial.F) < merit * (1 - 1e-4 * alpha)
                u = trial_u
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

function _seed_from_liquid(T, x, p, rl)
    c, mu = _chemical(T, rl, x, p)
    all(isfinite, mu) || return nothing
    logs = [log(x[i]) + mu[i] + log(rl * R * T) for i in 1:2]
    lp = _logsumexp(logs)
    isfinite(lp) || return nothing
    y = exp.(logs .- lp)
    y ./= sum(y)
    all(t -> t > 0, y) || return nothing
    pg = exp(clamp(lp, log(1e-8), log(1e12)))
    vctx = _profile(T, y, p)
    vr = _density_roots(vctx, pg)
    rv = isempty(vr) ? pg / (R * T) : first(vr)
    if rv >= 0.85 * rl ||
       rv * vctx.volume >= ETA_MAX ||
       _dpdrho(T, rv, y, p) <= 0
        rv = min(pg / (R * T), 0.05 * rl, 0.02 / vctx.volume)
    end
    result = _bubble_newton(T, x, p, rl, rv, y)
    result !== nothing && return result
    # A second dilute seed is useful when the initial ideal-pressure
    # estimate lies beyond a vapor spinodal.
    rv2 = min(rv / 3, 0.01 / vctx.volume)
    return _bubble_newton(T, x, p, rl, rv2, y)
end

function _direct_bubble(T, x, p)
    ctx = _profile(T, x, p)
    isempty(ctx.intervals) && return nothing
    interval = last(ctx.intervals)
    scale = R * T / ctx.volume
    base = max(1000.0, interval.p_left + 0.01 * scale)
    for factor in (1.0, 0.25, 3.0)
        Pseed = max(base * factor, interval.p_left + 1e-5 * scale, 1e-6)
        Pseed = min(Pseed, interval.p_right - 1e-6 * scale)
        Pseed > 0 || continue
        rl = _root_in_interval(ctx, interval, Pseed)
        isfinite(rl) || continue
        result = _seed_from_liquid(T, x, p, rl)
        result !== nothing && return result
    end
    for eta in (0.4, 0.3, 0.5, 0.2)
        rl = eta / ctx.volume
        _dpdrho(T, rl, x, p) > 0 || continue
        result = _seed_from_liquid(T, x, p, rl)
        result !== nothing && return result
    end
    return nothing
end

# Pure saturation is also used to start binary composition continuation.
function _pure_saturation(T, p)
    x = [1.0]
    ctx = _profile(T, x, p)
    length(ctx.intervals) >= 2 || return nothing
    vapor = first(ctx.intervals)
    liquid = last(ctx.intervals)
    upper = min(vapor.p_right, liquid.p_right)
    lower = max(vapor.p_left, liquid.p_left, 0.0)
    isfinite(upper) && upper > lower && upper > 0 || return nothing
    margin = 1e-9 * max(upper, 1.0)
    lo = lower > 0 ? lower + margin : max(upper * 1e-12, 1e-200)
    hi = upper - margin
    0 < lo < hi || return nothing

    function delta(logP)
        P = exp(logP)
        rl = _root_in_interval(ctx, liquid, P)
        rv = _root_in_interval(ctx, vapor, P)
        isfinite(rl) && isfinite(rv) && rl > rv || return NaN
        cl = _core(T, rl, x, p)
        cv = _core(T, rv, x, p)
        cl.Z > 0 && cv.Z > 0 || return NaN
        return cl.a + cl.Z - 1 - log(cl.Z) -
               (cv.a + cv.Z - 1 - log(cv.Z))
    end
    fl, fh = delta(log(lo)), delta(log(hi))
    for _ in 1:20
        if isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh)
            break
        end
        lower == 0 || return nothing
        lo /= 10
        fl = delta(log(lo))
    end
    isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh) || return nothing
    logP = _bisect(delta, log(lo), log(hi))
    isfinite(logP) || return nothing
    P = exp(logP)
    rl = _root_in_interval(ctx, liquid, P)
    rv = _root_in_interval(ctx, vapor, P)
    abs(delta(logP)) < 2e-8 || return nothing
    return (P=P, rl=rl, rv=rv)
end

function _pure_parameters(p, i)
    return Parameters(
        [p.m[i]], [p.sigma[i]], [p.epsilon[i]],
        reshape([p.energy1[i, i]], 1, 1),
        reshape([p.energy2[i, i]], 1, 1),
    )
end

function _continuation_bubble(T, target, p)
    sats = [_pure_saturation(T, _pure_parameters(p, i)) for i in 1:2]
    available = [i for i in 1:2 if sats[i] !== nothing]
    isempty(available) && return nothing
    heavy = available[argmin([sats[i].P for i in available])]
    light = 3 - heavy
    finish = target[light]
    finish > 0 || return nothing
    sat = sats[heavy]
    t = min(0.002, finish)
    x = zeros(2)
    x[light] = t
    x[heavy] = 1 - t

    yp = zeros(2)
    yp[heavy] = 1.0
    _, ml = _chemical(T, sat.rl, x, p)
    _, mv = _chemical(T, sat.rv, yp, p)
    logs = [log(x[i]) + ml[i] - mv[i] for i in 1:2]
    normlog = _logsumexp(logs)
    y = exp.(logs .- normlog)
    y ./= sum(y)
    result = _bubble_newton(T, x, p, sat.rl, sat.rv, y)
    result === nothing && (result = _direct_bubble(T, x, p))
    result === nothing && return nothing
    increment = 0.025
    attempts = 0
    while t < finish
        attempts += 1
        attempts <= 250 || return nothing
        next_t = min(finish, t + increment)
        xn = zeros(2)
        xn[light] = next_t
        xn[heavy] = 1 - next_t
        yn = result.y .* (xn ./ x)
        yn ./= sum(yn)
        next_result = _bubble_newton(T, xn, p, result.rl, result.rv, yn)
        if next_result === nothing
            increment /= 2
            increment >= 1e-5 || return nothing
            continue
        end
        result = next_result
        x = xn
        t = next_t
        increment = min(0.04, increment * 1.35)
    end
    return result
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid equilibrium at a specified liquid
composition. Returns both molar densities and a normalized vapor composition.
Unsuccessful or single-phase calculations return `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if any(iszero, x)
        i = x[1] == 0 ? 2 : 1
        sat = _pure_saturation(T, _pure_parameters(p, i))
        sat === nothing && return _failed_bubble(
            "No distinct pure-fluid saturation phases were found.")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rl, rho_vapor_mol_m3=sat.rv,
            pressure_residual_liquid=abs(_pressure(T, sat.rl, x, p) / sat.P - 1),
            pressure_residual_vapor=abs(_pressure(T, sat.rv, x, p) / sat.P - 1),
            converged=true, message="Converged pure-component endpoint.",
        )
    end

    result = _direct_bubble(T, x, p)
    result === nothing && (result = _continuation_bubble(T, x, p))
    result === nothing && return _failed_bubble(
        "No distinct mechanically stable bubble solution converged.")

    # Re-evaluate the final equations at the requested composition.
    u = [log(result.rl), log(result.rv), _logit(result.y)]
    final = _bubble_residual(T, x, p, u)
    final === nothing && return _failed_bubble("Final phase validation failed.")
    P = (final.pl + final.pv) / 2
    cl, ml = _chemical(T, final.rl, x, p)
    cv, mv = _chemical(T, final.rv, final.y, p)
    P > 0 && cl.Z > 0 && cv.Z > 0 ||
        return _failed_bubble("Final equilibrium pressure is nonpositive.")
    fl = log.(x) .+ ml .- log(cl.Z)
    fv = log.(final.y) .+ mv .- log(cv.Z)
    fugacity_residual = maximum(abs.(fl .- fv))
    plerr = abs(final.pl - P) / P
    pverr = abs(final.pv - P) / P
    ok = final.rl > final.rv * (1 + 1e-6) &&
         fugacity_residual < 1e-7 &&
         max(plerr, pverr) < 1e-7 &&
         all(isfinite, (P, final.rl, final.rv))
    ok || return _failed_bubble("Final pressure or fugacity closure failed.")
    return (
        P_Pa=P, y_vapor=final.y ./ sum(final.y),
        rho_liquid_mol_m3=final.rl, rho_vapor_mol_m3=final.rv,
        pressure_residual_liquid=plerr, pressure_residual_vapor=pverr,
        log_fugacity_residual=fugacity_residual,
        converged=true, message="Converged.",
    )
end

end