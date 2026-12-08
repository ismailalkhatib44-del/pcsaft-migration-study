# Binary coexistence at a specified liquid composition. Work in log pressure
# and vapor log mole-fraction ratio to preserve positivity and normalization.

@inline function _fractions(w)
    if w >= 0.0
        t = exp(-w)
        return (1.0 / (1.0 + t), t / (1.0 + t))
    else
        t = exp(w)
        return (t / (1.0 + t), 1.0 / (1.0 + t))
    end
end

@inline function _logsumexp(a, b)
    m = max(a, b)
    return m + log1p(exp(min(a, b) - m))
end

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false)
end

function _bubble_result(T, p, y, rl, rv)
    return (P_Pa=p * R * T, y_vapor=[y[1], y[2]],
            rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv, converged=true)
end

# At a pure endpoint the two chemical potentials reduce to a single
# vapor-liquid Gibbs energy difference, monotone in log pressure.
function _pure_difference(s, vapor, liquid, p)
    ev = _branch_root(s, vapor, p)
    el = _branch_root(s, liquid, p)
    if ev === nothing || el === nothing || !(0.0 < ev < el)
        return nothing
    end
    rv = ev / s.b
    rl = el / s.b
    value = log(rv / rl) + _helmholtz(s, ev) - _helmholtz(s, el) +
            p / rv - p / rl
    return (value=value, rl=rl, rv=rv)
end

function _pure_bubble(T, x, s, branches)
    length(branches) >= 2 || return _bubble_failure()
    vapor = first(branches)
    liquid = last(branches)
    low = max(0.0, liquid.pmin, vapor.pmin)
    high = min(vapor.pmax, liquid.pmax)
    high > low || return _bubble_failure()
    uhi = log(high)
    if low > 0.0
        ulo = log(low)
    else
        el = _branch_root(s, liquid, 0.0)
        el === nothing && return _bubble_failure()
        estimate = log(el / s.b) + _helmholtz(s, el) - 1.0
        ulo = max(-680.0, min(uhi - 4.0, estimate - 5.0))
    end
    flo = _pure_difference(s, vapor, liquid, exp(ulo))
    fhi = _pure_difference(s, vapor, liquid, high)
    if flo === nothing && low > 0.0
        ulo += 1.0e-12
        flo = _pure_difference(s, vapor, liquid, exp(ulo))
    end
    if flo === nothing || fhi === nothing ||
       flo.value > 1.0e-10 || fhi.value < -1.0e-10
        return _bubble_failure()
    end
    for iteration in 1:100
        u = 0.5 * (ulo + uhi)
        p = exp(u)
        point = _pure_difference(s, vapor, liquid, p)
        point === nothing && return _bubble_failure()
        if abs(point.value) < 5.0e-12
            return _bubble_result(T, p, x, point.rl, point.rv)
        end
        if point.value < 0.0
            ulo = u
        else
            uhi = u
        end
    end
    return _bubble_failure()
end

# Difference of the chemical potentials at equal pressure. F is the
# vapor-composition-weighted mean difference and H is the component
# difference. F = H = 0 is equivalent to both fugacity equalities.
function _trial(ctx, u, w)
    (-680.0 < u < 680.0 && -680.0 < w < 680.0) || return nothing
    p = exp(u)
    y = _fractions(w)
    l = _phase_point(ctx.sl, ctx.sxl, ctx.liquid, p)
    l === nothing && return nothing
    sv = _mixture(ctx.f, ctx.T, y)
    vb = _branches(sv)
    isempty(vb) && return nothing
    sxv = _composition_mixture(ctx.f, ctx.T, y)
    v = _phase_point(sv, sxv, first(vb), p)
    v === nothing && return nothing

    gap = log(l.rho / v.rho)
    gap > 1.0e-7 || return nothing
    delta = y[1] - ctx.x[1]
    H = w - ctx.wx + v.ax - l.ax
    ideal = y[1] * (log(y[1]) - ctx.logx1) +
            y[2] * (log(y[2]) - ctx.logx2)
    F = -gap + ideal + v.a - l.a + v.z - l.z - delta * l.ax
    isfinite(F) && isfinite(H) || return nothing
    # Suppress the continuum of trivial equal-density, equal-composition roots.
    distance = hypot(gap, delta)
    scale = min(1.0, distance / 0.2)
    merit = hypot(F, H) / (scale * sqrt(scale))
    return (u=u, w=w, p=p, y=y, l=l, v=v, sv=sv, vb=vb,
            F=F, H=H, merit=merit, distance=distance)
end

# Second composition derivative at constant density. The inner derivative
# is complex-step and the outer centered difference is used only for the
# Newton Jacobian and local stability test.
function _axx(f, T, x, rho, s)
    h = 1.0e-5 * min(1.0, s.mbar / maximum(f.m))
    h = min(h, 1.0e-5 * s.b /
            ((pi / 6.0) * NUMBER_FACTOR * maximum(f.m) * maximum(f.sigma)^3))
    h = max(h, 1.0e-10)
    xp = (x[1] + h, x[2] - h)
    xm = (x[1] - h, x[2] + h)
    sp = _composition_mixture(f, T, xp)
    sm = _composition_mixture(f, T, xm)
    ap = imag(_helmholtz(sp, rho * sp.b)) / CS_STEP
    am = imag(_helmholtz(sm, rho * sm.b)) / CS_STEP
    return (ap - am) / (2.0 * h)
end

function _curvature(f, T, x, state, s)
    axx = _axx(f, T, x, state.rho, s)
    return 1.0 + x[1] * x[2] * (axx - state.zx^2 / state.slope)
end

# Check that the candidate is preferred to other homogeneous roots of
# the same composition at this pressure.
function _preferred(s, branches, p, state)
    g = state.a + state.z - 1.0 - log(state.z)
    for branch in branches
        eta = _branch_root(s, branch, p)
        if eta !== nothing && eta > 0.0
            z = p * s.b / eta
            other = _helmholtz(s, eta) + z - 1.0 - log(z)
            if other < g - 2.0e-7
                return false
            end
        end
    end
    return true
end

function _acceptable(ctx, t)
    t.distance > 1.0e-5 || return false
    t.l.rho > t.v.rho * (1.0 + 1.0e-6) || return false
    abs(t.F) <= 2.0e-10 * min(1.0, (t.distance / 0.1)^2) + 2.0e-14 ||
        return false
    abs(t.H) <= 2.0e-10 || return false
    _curvature(ctx.f, ctx.T, ctx.x, t.l, ctx.sl) >= -1.0e-7 || return false
    _curvature(ctx.f, ctx.T, t.y, t.v, t.sv) >= -1.0e-7 || return false
    _preferred(ctx.sl, ctx.lb, t.p, t.l) || return false
    _preferred(t.sv, t.vb, t.p, t.v) || return false
    return true
end

function _line_search(ctx, t, du, dw)
    isfinite(du) && isfinite(dw) || return nothing
    factor = max(1.0, abs(du) / 2.5, abs(dw) / 5.0)
    du /= factor
    dw /= factor
    alpha = 1.0
    for iteration in 1:15
        u = t.u + alpha * du
        w = t.w + alpha * dw
        candidate = _trial(ctx, u, w)
        if candidate !== nothing &&
           candidate.merit < t.merit * (1.0 - 1.0e-4 * alpha)
            return candidate
        end
        alpha *= 0.5
    end
    return nothing
end

function _refine_bubble(ctx, initial)
    t = initial
    for iteration in 1:55
        if abs(t.F) < 3.0e-10 && abs(t.H) < 3.0e-10
            if _acceptable(ctx, t)
                return _bubble_result(ctx.T, t.p, t.y, t.l.rho, t.v.rho)
            end
            if max(abs(t.F), abs(t.H)) < 2.0e-14
                return nothing
            end
        end

        # d(a_x)/d(log p) = Z * Z_x / (d(p)/d(rho)).
        # Gibbs-Duhem gives F_w = y1*y2*H at fixed pressure.
        q = t.y[1] * t.y[2]
        dl = t.l.z * t.l.zx / t.l.slope
        dv = t.v.z * t.v.zx / t.v.slope
        fu = t.v.z - t.l.z - (t.y[1] - ctx.x[1]) * dl
        fw = q * t.H
        hu = dv - dl
        hw = _curvature(ctx.f, ctx.T, t.y, t.v, t.sv)
        det = fu * hw - fw * hu

        candidate = nothing
        if isfinite(det) && abs(det) > 1.0e-14
            du = (fw * t.H - hw * t.F) / det
            dw = (hu * t.F - fu * t.H) / det
            candidate = _line_search(ctx, t, du, dw)
        end
        if candidate === nothing
            # Successive substitution in logarithmic fugacity ratios.
            r1 = t.F + t.y[2] * t.H
            r2 = t.F - t.y[1] * t.H
            du = _logsumexp(log(t.y[1]) - r1, log(t.y[2]) - r2)
            candidate = _line_search(ctx, t, du, -t.H)
        end
        candidate === nothing && return nothing
        t = candidate
    end
    return nothing
end

# Extrapolate the liquid fugacities to an ideal vapor, providing both
# pressure and composition estimates without compound-specific correlations.
function _ideal_seed(ctx, p)
    l = _phase_point(ctx.sl, ctx.sxl, ctx.liquid, p)
    l === nothing && return nothing
    common = log(l.rho) + l.a + l.z - 1.0
    a = ctx.logx1 + common + ctx.x[2] * l.ax
    b = ctx.logx2 + common - ctx.x[1] * l.ax
    return (_logsumexp(a, b), a - b)
end

function _try_seed(ctx, u, w)
    isfinite(u) && isfinite(w) || return nothing
    xw = clamp(w, -650.0, 650.0)
    t = _trial(ctx, u, xw)
    t === nothing && return nothing
    return _refine_bubble(ctx, t)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence with specified liquid mole
fractions. An unsuccessful search returns converged=false and NaN values.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    f, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar mass")
    sl = _mixture(f, T, x)
    lb = _branches(sl)
    isempty(lb) && return _bubble_failure()
    if x[1] == 0.0 || x[2] == 0.0
        return _pure_bubble(T, x, sl, lb)
    end

    liquid = last(lb)
    liquid.pmax > 0.0 || return _bubble_failure()
    sxl = _composition_mixture(f, T, x)
    logx1 = log(x[1])
    logx2 = log(x[2])
    wx = logx1 - logx2
    ctx = (T=T, f=f, x=x, sl=sl, sxl=sxl, lb=lb, liquid=liquid,
           wx=wx, logx1=logx1, logx2=logx2)

    pmin = max(0.0, liquid.pmin)
    pmax = liquid.pmax
    pscale = inv(sl.b)
    pmin < pmax || return _bubble_failure()

    # A low-pressure liquid provides a particularly accurate first seed
    # for subcritical mixtures. Single-branch mixtures need denser probes.
    probes = Float64[]
    if liquid.lo > 0.0
        push!(probes, pmin + 1.0e-9 * pscale)
    end
    for eta in (0.28, 0.35, 0.22, 0.16, 0.40, 0.10, 0.06)
        if liquid.lo < eta < liquid.hi
            p = _reduced_pressure(sl, eta)
            if pmin < p < pmax
                push!(probes, p)
            end
        end
    end

    for p in probes
        pmin < p < pmax || continue
        seed = _ideal_seed(ctx, p)
        seed === nothing && continue
        useed, wseed = seed
        for offset in (0.0, -0.7, -2.0)
            u = useed + offset
            if -680.0 < u < 680.0 && pmin < exp(u) < pmax
                answer = _try_seed(ctx, u, wseed)
                answer !== nothing && return answer
            end
        end
        answer = _try_seed(ctx, log(p), wseed)
        answer !== nothing && return answer
    end

    # Additional pressure and composition starts cover high-volatility
    # contrasts and mixtures with a supercritical pure component.
    for reduced in (0.015, 0.035, 0.006, 0.055, 0.085, 0.002,
                    0.12, 0.20, 0.0003, 0.35, 0.00001, 0.6, 1.0)
        p = pmin + reduced * pscale
        pmin < p < pmax || continue
        seed = _ideal_seed(ctx, p)
        seed === nothing && continue
        wseed = seed[2]
        direction = wseed >= wx ? 1.0 : -1.0
        for w in (wseed, wx + direction * 1.5, wx + direction * 4.0,
                  wx + direction * 0.35, wx - direction * 2.0)
            answer = _try_seed(ctx, log(p), w)
            answer !== nothing && return answer
        end
    end
    return _bubble_failure()
end