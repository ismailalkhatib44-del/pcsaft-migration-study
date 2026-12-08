# Binary vapor-liquid equilibrium. Internal pressure p is P/(RT).
# Temperature and the liquid mole fractions are fixed throughout.

@inline function _logistic_pair(s)
    if s >= 0.0
        t = exp(-s)
        return (1.0 / (1.0 + t), t / (1.0 + t))
    else
        t = exp(s)
        return (t / (1.0 + t), 1.0 / (1.0 + t))
    end
end

@inline function _logadd(a, b)
    larger = max(a, b)
    return larger + log1p(exp(min(a, b) - larger))
end

function _bubble_result(T, p, y, rl, rv)
    P = R * T * p
    isfinite(P) && P > 0.0 && isfinite(rl) && isfinite(rv) &&
        rl > rv > 0.0 || error("Invalid phase equilibrium result")
    vapor = collect(y)
    vapor ./= sum(vapor)
    return (P_Pa=P, y_vapor=vapor, rho_liquid_mol_m3=rl,
            rho_vapor_mol_m3=rv, converged=true)
end

# At a pure endpoint, use the scalar saturation equation and the
# mechanically stable external branches of that component's isotherm.
function _endpoint_bubble(T, x, q, intervals)
    length(intervals) >= 2 ||
        error("No distinct vapor and liquid branches at this endpoint")
    bv = first(intervals)
    bl = last(intervals)
    low = max(0.0, bl.pmin, bv.pmin)
    high = min(bl.pmax, bv.pmax)
    high > low || error("No overlapping saturation pressure interval")

    function difference(lp)
        p = exp(lp)
        rv = _density(q, bv, p)
        rl = _density(q, bl, p)
        av = _helmholtz(q, rv * q.fac)
        al = _helmholtz(q, rl * q.fac)
        f = log(rv) - log(rl) + av - al + p / rv - p / rl
        return f, rl, rv
    end

    upper = high - 1.0e-10 * (high - low)
    hi = log(upper)
    if low > 0.0
        lo = log(low + 1.0e-10 * (high - low))
    else
        rl0 = _density(q, bl, 0.0)
        estimate = log(rl0) + _helmholtz(q, rl0 * q.fac) - 1.0
        lo = max(log(floatmin(Float64)) + 2.0, min(hi - 4.0, estimate - 5.0))
    end

    fhi, _, _ = difference(hi)
    flo, _, _ = difference(lo)
    if iszero(low)
        for _ in 1:20
            flo <= 0.0 && break
            lo = max(log(floatmin(Float64)) + 1.0, lo - 10.0)
            flo, _, _ = difference(lo)
        end
    end
    flo <= 0.0 <= fhi ||
        error("No fugacity crossing found for pure-component saturation")

    for _ in 1:110
        mid = (lo + hi) / 2.0
        f, rl, rv = difference(mid)
        if abs(f) < 2.0e-12
            return _bubble_result(T, exp(mid), x, rl, rv)
        end
        if f > 0.0
            hi = mid
        else
            lo = mid
        end
    end
    mid = (lo + hi) / 2.0
    f, rl, rv = difference(mid)
    abs(f) <= 1.0e-9 || error("Pure saturation calculation did not converge")
    return _bubble_result(T, exp(mid), x, rl, rv)
end

function _phase_data(T, p, x, c, q, branch)
    rho = _density(q, branch, p)
    e = rho * q.fac
    a = _helmholtz(q, e)
    z = p / rho
    ax, zx = _composition_derivatives(T, x, c, rho)
    mu = _chemical_potentials(x, a, z - 1.0, ax)
    slope = _slope(q, e)
    return (rho=rho, z=z, ax=ax, zx=zx, mu=mu, slope=slope)
end

function _vapor_data(T, s, c)
    y = _logistic_pair(s)
    q = _mixture(T, y, c)
    branch = first(_branches(q))
    return (y=y, q=q, branch=branch)
end

# Residuals are logarithms of vapor fugacity divided by liquid fugacity.
# Using log(rho)+mu_res avoids cancellation of pressure logarithms.
function _bubble_trial(T, x, c, ql, bl, lp, vapor)
    p = exp(lp)
    bv = vapor.branch
    if !isfinite(p) || p <= 0.0 || !_contains(bl, p) || !_contains(bv, p)
        return nothing
    end
    y = vapor.y
    l = _phase_data(T, p, x, c, ql, bl)
    v = _phase_data(T, p, y, c, vapor.q, bv)
    if l.slope <= 0.0 || v.slope <= 0.0 || !(l.rho > v.rho > 0.0)
        return nothing
    end
    gap = 1.0 - v.rho / l.rho
    gap > 1.0e-7 || return nothing

    common = log(v.rho) - log(l.rho)
    f1 = common + log(y[1]) - log(x[1]) + v.mu[1] - l.mu[1]
    f2 = common + log(y[2]) - log(x[2]) + v.mu[2] - l.mu[2]
    normf = max(abs(f1), abs(f2))
    isfinite(normf) || return nothing

    # Deflate the equal-density, equal-composition solution.
    merit = normf / min(1.0, 5.0 * gap)
    return (p=p, l=l, v=v, f1=f1, f2=f2, gap=gap, merit=merit)
end

# The vapor-composition weighted sum of the two Jacobian rows has
# zero logit derivative by Gibbs-Duhem. The remaining row is their
# difference. This gives a triangular Newton system in log P and logit y.
function _bubble_step(T, x, c, vapor, trial)
    y = vapor.y
    l, v = trial.l, trial.v
    fm = y[1] * trial.f1 + y[2] * trial.f2
    fd = trial.f1 - trial.f2
    dl = l.z * l.zx / l.slope
    dv = v.z * v.zx / v.slope
    pressure_deriv = v.z - l.z - (y[1] - x[1]) * dl
    factor = _composition_factor(T, y, c, vapor.q, v.rho, v.zx, v.slope)

    if !isfinite(pressure_deriv) || !isfinite(factor) ||
       abs(pressure_deriv) < 1.0e-12 || abs(factor) < 1.0e-12
        return -fm, -fd
    end

    dlp = -fm / pressure_deriv
    ds = (-fd - (dv - dl) * dlp) / factor
    if !isfinite(dlp) || !isfinite(ds)
        return -fm, -fd
    end
    return dlp, ds
end

function _try_bubble(T, x, c, ql, bl, lp0, s0)
    s = clamp(s0, -700.0, 700.0)
    vapor = _vapor_data(T, s, c)
    low = max(0.0, bl.pmin, vapor.branch.pmin)
    high = min(bl.pmax, vapor.branch.pmax)
    high > low || return nothing

    margin = min(0.02 * (high - low), 1.0e-4 / ql.fac)
    lower = low > 0.0 ? low + margin : floatmin(Float64)
    upper = high - 0.04 * (high - low)
    upper > lower || return nothing
    lp = clamp(lp0, log(lower), log(upper))
    trial = _bubble_trial(T, x, c, ql, bl, lp, vapor)

    # A supercritical vapor composition can have just one continuous
    # branch. Move the initial pressure down if it starts too dense.
    if trial === nothing
        for _ in 1:10
            pnew = low + 0.55 * (exp(lp) - low)
            pnew > low || return nothing
            lp = log(pnew)
            trial = _bubble_trial(T, x, c, ql, bl, lp, vapor)
            trial === nothing || break
        end
    end
    trial === nothing && return nothing

    for _ in 1:65
        if trial.merit <= 2.0e-10
            l, v = trial.l, trial.v
            fl = _composition_factor(T, x, c, ql, l.rho, l.zx, l.slope)
            fv = _composition_factor(T, vapor.y, c, vapor.q,
                                     v.rho, v.zx, v.slope)
            if isfinite(fl) && isfinite(fv) && fl > -1.0e-7 && fv > -1.0e-7
                return _bubble_result(T, trial.p, vapor.y, l.rho, v.rho)
            end
            return nothing
        end

        dlp, ds = _bubble_step(T, x, c, vapor, trial)
        accepted = false
        for method in 1:2
            if method == 2
                dlp = -(vapor.y[1] * trial.f1 + vapor.y[2] * trial.f2)
                ds = trial.f2 - trial.f1
            end
            scale = min(1.0, 2.0 / max(abs(dlp), 1.0e-30),
                        4.0 / max(abs(ds), 1.0e-30))
            for _ in 1:18
                newlp = lp + scale * dlp
                news = clamp(s + scale * ds, -700.0, 700.0)
                if isfinite(newlp) && isfinite(news) &&
                   -707.0 < newlp < 707.0 && _contains(bl, exp(newlp))
                    newvapor = news == s ? vapor : _vapor_data(T, news, c)
                    candidate = _bubble_trial(T, x, c, ql, bl, newlp, newvapor)
                    if candidate !== nothing &&
                       candidate.merit < trial.merit * (1.0 - 1.0e-5 * scale)
                        lp = newlp
                        s = news
                        vapor = newvapor
                        trial = candidate
                        accepted = true
                        break
                    end
                end
                scale *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

# The dilute-vapor approximation supplies an EOS-based starting point.
# It requires neither critical-property data nor a fitted vapor-pressure
# correlation. Several liquid reference densities cover less ideal systems.
function _bubble_seeds(T, x, c, ql, bl)
    seeds = Tuple{Float64,Float64}[]
    lx1, lx2 = log(x[1]), log(x[2])
    logitx = lx1 - lx2
    pmin = max(0.0, bl.pmin)
    pmax = bl.pmax
    pmax > pmin || return seeds

    references = Float64[]
    if bl.lo > 0.0
        push!(references, pmin + min(1.0e-6 / ql.fac, 0.05 * (pmax - pmin)))
    end
    for e in (0.24, 0.32, 0.16, 0.40)
        if bl.lo < e < bl.hi
            pref = _p_over_rt(ql, e)
            if pmin < pref < pmax
                push!(references, pref)
            end
        end
    end
    if isempty(references)
        push!(references, pmin + 0.1 * (pmax - pmin))
    end

    for pref in references
        l = _phase_data(T, pref, x, c, ql, bl)
        logf1 = lx1 + log(l.rho) + l.mu[1]
        logf2 = lx2 + log(l.rho) + l.mu[2]
        lp = _logadd(logf1, logf2)
        s = logf1 - logf2
        if isfinite(lp) && isfinite(s)
            push!(seeds, (lp, s))
            push!(seeds, (log(pref), s))
        end
    end

    # Additional starting points allow either component to be more volatile.
    for shift in (2.0, -2.0, 5.0, -5.0, 0.0, 9.0, -9.0)
        for scale in (0.015, 0.06, 0.14)
            p = pmin + min(scale / ql.fac, 0.5 * (pmax - pmin))
            push!(seeds, (log(p), logitx + shift))
        end
    end
    return seeds
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Calculate isothermal binary vapor-liquid equilibrium at a specified
liquid composition. Return pressure in Pa, vapor mole fractions and both
phase molar densities in mol/m³. Pure composition endpoints are supported.
A failed equilibrium search raises an error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, c = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, "molar_mass_g_mol", 2)

    ql = _mixture(T, x, c)
    intervals = _branches(ql)
    if iszero(x[1]) || iszero(x[2])
        return _endpoint_bubble(T, x, ql, intervals)
    end

    bl = last(intervals)
    for (lp, s) in _bubble_seeds(T, x, c, ql, bl)
        answer = _try_bubble(T, x, c, ql, bl, lp, s)
        answer === nothing || return answer
    end
    error("No converged, distinct, locally stable vapor-liquid equilibrium was found")
end