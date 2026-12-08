# Binary bubble equilibrium is solved in log pressure and vapor log odds.
# All fugacity residuals are logarithmic. Only distinct, mechanically
# stable liquid and vapor roots qualify as a two-phase result.

function _bubble_failure()
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

function _bubble_result(P, y, liquid, vapor)
    return (P_Pa=P, y_vapor=[y[1], y[2]],
            rho_liquid_mol_m3=liquid.rho,
            rho_vapor_mol_m3=vapor.rho, converged=true)
end

@inline function _logistic_pair(t)
    if t >= 0.0
        z = exp(-t)
        return (1.0 / (1.0 + z), z / (1.0 + z))
    else
        z = exp(t)
        return (z / (1.0 + z), 1.0 / (1.0 + z))
    end
end

@inline function _logsum(a, b)
    c = max(a, b)
    return c + log1p(exp(-abs(a - b)))
end

function _phase_point(f, T, x, k, band, P)
    p = P * k.b / (R * T)
    if !(isfinite(p) && p > 0.0)
        return nothing
    end
    eta = _density_root(k, band, p)
    isfinite(eta) || return nothing
    pt = _point(f, T, x, k, eta, P)
    if !(all(isfinite, (pt.rho, pt.Z, pt.g, pt.ax, pt.zx,
                        pt.slope, pt.ln1, pt.ln2)) && pt.slope > 0.0)
        return nothing
    end
    return pt
end

# Pure endpoints of a binary composition have a scalar saturation condition.
function _endpoint_bubble(f, T, x, k, bands)
    length(bands) >= 2 || return _bubble_failure()
    vapor_band = first(bands)
    liquid_band = last(bands)
    factor = R * T / k.b
    pmin = max(0.0, _reduced_pressure(k, liquid_band[1])) * factor
    pmax = min(_reduced_pressure(k, vapor_band[2]),
               _reduced_pressure(k, liquid_band[2])) * factor
    (isfinite(pmax) && pmax > pmin && pmax > 0.0) ||
        return _bubble_failure()

    upper = log(pmax) - 1.0e-11
    lower = pmin > 0.0 ? log(pmin) + 1.0e-11 : max(-650.0, upper - 120.0)
    lower < upper || return _bubble_failure()

    function at_pressure(lp)
        P = exp(lp)
        l = _phase_point(f, T, x, k, liquid_band, P)
        v = _phase_point(f, T, x, k, vapor_band, P)
        if l === nothing || v === nothing || l.rho <= v.rho
            return nothing
        end
        return (res=l.g - v.g, liquid=l, vapor=v)
    end

    left = at_pressure(lower)
    right = at_pressure(upper)
    if left === nothing || right === nothing ||
       left.res < 0.0 || right.res > 0.0
        return _bubble_failure()
    end

    for _ in 1:100
        mid = 0.5 * (lower + upper)
        pt = at_pressure(mid)
        pt === nothing && return _bubble_failure()
        if abs(pt.res) < 2.0e-11
            return _bubble_result(exp(mid), x, pt.liquid, pt.vapor)
        end
        if pt.res > 0.0
            lower = mid
        else
            upper = mid
        end
    end
    return _bubble_failure()
end

function _trial(ctx, lp, t)
    if !(isfinite(lp) && isfinite(t) && -650.0 < lp < 650.0 &&
         -700.0 < t < 700.0)
        return nothing
    end
    P = exp(lp)
    l = _phase_point(ctx.f, ctx.T, ctx.x, ctx.k, ctx.band, P)
    l === nothing && return nothing

    y = _logistic_pair(t)
    ky = _kernel(ctx.f, ctx.T, y)
    vb = _bands(ky)
    isempty(vb) && return nothing
    v = _phase_point(ctx.f, ctx.T, y, ky, first(vb), P)
    v === nothing && return nothing

    density_gap = log(l.rho / v.rho)
    density_gap > 1.0e-7 || return nothing

    r1 = ctx.logx1 - log(y[1]) + l.ln1 - v.ln1
    r2 = ctx.logx2 - log(y[2]) + l.ln2 - v.ln2
    err = max(abs(r1), abs(r2))
    isfinite(err) || return nothing

    # Suppress the identity solution x=y, rho_l=rho_v on single-root
    # isotherms. A true azeotrope with distinct densities remains valid.
    separation = min(1.0, max(density_gap, abs(t - ctx.tx)))
    merit = err / separation^2
    return (P=P, l=l, v=v, y=y, r1=r1, r2=r2,
            err=err, merit=merit, gap=density_gap)
end

# d[log(y1/y2) + (da/dy1)_(T,rho)]/dt at fixed T,P.
# The density relaxation follows from the implicit pressure equation.
function _vapor_curvature(ctx, trial, t)
    h = 2.0e-5
    yp = _logistic_pair(t + h)
    ym = _logistic_pair(t - h)
    v = trial.v
    ap = _composition_derivative(ctx.f, ctx.T, yp, v.rho)
    am = _composition_derivative(ctx.f, ctx.T, ym, v.rho)
    return 1.0 + (ap - am) / (2.0 * h) -
           trial.y[1] * trial.y[2] * v.zx^2 / v.slope
end

function _correct_bubble(ctx, lp, t)
    current = _trial(ctx, lp, t)
    current === nothing && return nothing

    for _ in 1:55
        l, v, y = current.l, current.v, current.y
        curvature = _vapor_curvature(ctx, current, t)
        if current.err <= 2.0e-9 && current.merit <= 2.0e-8 &&
           current.gap > 1.0e-5 && curvature > 0.0
            return _bubble_result(current.P, y, l, v)
        end

        # Gibbs-Duhem gives sum(y_i * dr_i/dt)=0.
        # The weighted log-pressure derivative is Z_l - Z_v.
        weighted = y[1] * current.r1 + y[2] * current.r2
        dz = v.Z - l.Z
        if !(isfinite(dz) && dz > 0.0)
            return nothing
        end
        dp = weighted / dz
        cross = l.Z * l.zx / l.slope - v.Z * v.zx / v.slope
        diff = current.r1 - current.r2
        if isfinite(curvature) && abs(curvature) > 1.0e-7
            dt = (diff + cross * dp) / curvature
        else
            dt = diff
        end
        if !(isfinite(dp) && isfinite(dt))
            return nothing
        end

        scale = max(1.0, abs(dp) / 3.0, abs(dt) / 6.0)
        dp /= scale
        dt /= scale

        accepted = false
        alpha = 1.0
        for _ in 1:20
            lpnew = lp + alpha * dp
            tnew = t + alpha * dt
            candidate = _trial(ctx, lpnew, tnew)
            if candidate !== nothing &&
               candidate.merit < current.merit * (1.0 - 1.0e-5 * alpha)
                lp = lpnew
                t = tnew
                current = candidate
                accepted = true
                break
            end
            alpha *= 0.5
        end

        if !accepted
            # A damped substitution step can recover when the Newton
            # direction approaches a spinodal or a composition extremum.
            alpha = 0.5
            for _ in 1:14
                tnew = t + alpha * clamp(diff, -5.0, 5.0)
                lpnew = lp + alpha * clamp(weighted, -2.0, 2.0)
                candidate = _trial(ctx, lpnew, tnew)
                if candidate !== nothing && candidate.merit < current.merit
                    lp = lpnew
                    t = tnew
                    current = candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
        end
        accepted || return nothing
    end
    return nothing
end

# Generate independent starts from the liquid fugacities and from samples
# of the physically accessible pressure interval. This does not require
# critical constants, vapor-pressure correlations, or compound names.
function _solve_bubble_band(ctx)
    k, T = ctx.k, ctx.T
    lo, hi = ctx.band
    pmin = max(0.0, _reduced_pressure(k, lo))
    pmax = _reduced_pressure(k, hi)
    if !(isfinite(pmax) && pmax > pmin)
        return nothing
    end
    factor = R * T / k.b
    span = pmax - pmin
    offset = min(0.02 * span, max(1.0e-8, 0.01 * pmin))
    pref = pmin + offset

    # A low-pressure liquid root supplies an ideal-vapor estimate of P,y.
    if lo > 0.0 && pref > 0.0
        P0 = pref * factor
        l = _phase_point(ctx.f, T, ctx.x, k, ctx.band, P0)
        if l !== nothing
            logf1 = log(P0) + ctx.logx1 + l.ln1
            logf2 = log(P0) + ctx.logx2 + l.ln2
            tg = clamp(logf1 - logf2, -690.0, 690.0)
            estimate = _logsum(logf1, logf2)
            lowlog = pmin > 0.0 ? log(pmin * factor) + 1.0e-9 : -640.0
            highlog = log(pmax * factor) - 1.0e-9
            if isfinite(estimate) && lowlog < highlog
                for shift in (-0.15, -0.9, 0.1)
                    lp = clamp(estimate + shift, lowlog, highlog)
                    ans = _correct_bubble(ctx, lp, tg)
                    ans !== nothing && return ans
                end
            end
            ans = _correct_bubble(ctx, log(P0), tg)
            ans !== nothing && return ans
        end
    end

    # Additional starts cover mixtures with a supercritical light
    # component, including a single pressure branch at liquid composition.
    pressures = Float64[]
    if pref > 0.0
        push!(pressures, pref)
    end
    for i in 1:32
        eta = lo + (hi - lo) * i / 33.0
        p = _reduced_pressure(k, eta)
        if pmin < p < pmax
            push!(pressures, p)
        end
    end
    for j in -10:3
        p = pmin + 10.0^(j / 2.0)
        if pmin < p < pmax
            push!(pressures, p)
        end
    end
    sort!(pressures)

    seeds = Tuple{Float64,Float64,Float64}[]
    for p in pressures
        P = p * factor
        lp = log(P)
        l = _phase_point(ctx.f, T, ctx.x, k, ctx.band, P)
        l === nothing && continue
        for initial in (ctx.tx + l.ax, ctx.tx + 3.5, ctx.tx - 3.5,
                        ctx.tx + 0.5, ctx.tx - 0.5)
            t = clamp(initial, -690.0, 690.0)
            bestmerit = Inf
            bestt = t
            for _ in 1:7
                pt = _trial(ctx, lp, t)
                pt === nothing && break
                if pt.merit < bestmerit
                    bestmerit = pt.merit
                    bestt = t
                end
                delta = pt.r1 - pt.r2
                abs(delta) < 1.0e-6 && break
                t = clamp(t + clamp(delta, -5.0, 5.0), -690.0, 690.0)
            end
            if isfinite(bestmerit)
                push!(seeds, (bestmerit, lp, bestt))
            end
        end
    end

    sort!(seeds, by=first)
    tried = Tuple{Float64,Float64}[]
    for (_, lp, t) in seeds
        if any(z -> abs(z[1] - lp) < 0.025 && abs(z[2] - t) < 0.05, tried)
            continue
        end
        push!(tried, (lp, t))
        ans = _correct_bubble(ctx, lp, t)
        ans !== nothing && return ans
        length(tried) >= 30 && break
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point by equality of component
fugacities. Return `converged=false` with NaN properties when a distinct
liquid-vapor solution cannot be established.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    f, x = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    f.n == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _positive_pair(molar_mass_g_mol, f.n, "molar_mass_g_mol")

    k = _kernel(f, T, x)
    bands = _bands(k)
    isempty(bands) && return _bubble_failure()
    if x[1] == 0.0 || x[2] == 0.0
        return _endpoint_bubble(f, T, x, k, bands)
    end

    logx1, logx2 = log(x[1]), log(x[2])
    # Prefer the highest-density liquid branch. If additional loops
    # occur, examine other dense branches before declaring failure.
    first_index = length(bands) > 1 ? 2 : 1
    for i in length(bands):-1:first_index
        ctx = (f=f, T=T, x=x, k=k, band=bands[i],
               tx=logx1 - logx2, logx1=logx1, logx2=logx2)
        answer = _solve_bubble_band(ctx)
        answer !== nothing && return answer
    end
    return _bubble_failure()
end