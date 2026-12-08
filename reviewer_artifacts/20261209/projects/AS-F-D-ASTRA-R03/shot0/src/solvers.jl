# Bracketing, spinodal searches, and equilibrium solvers use only Base Julia.

function _bisect_sign(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    all(isfinite, (fl, fh)) || return NaN
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) || return NaN
    for _ in 1:120
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0 && return mid
        if abs(hi - lo) <= 1e-13 * max(abs(lo), abs(hi), 1e-4)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
            fh = fm
        end
    end
    return lo + (hi - lo) / 2
end

function _golden_minimum(f, lo, hi)
    r = (sqrt(5.0) - 1) / 2
    a = hi - r * (hi - lo)
    b = lo + r * (hi - lo)
    fa = f(a)
    fb = f(b)
    for _ in 1:48
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - r * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + r * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

function _unique_points(v)
    sort!(v)
    out = Float64[]
    for e in v
        isfinite(e) || continue
        if isempty(out) ||
           abs(e - out[end]) > 1e-12 * max(abs(e), abs(out[end]), 1e-5)
            push!(out, e)
        end
    end
    return out
end

# A branch is (eta_low, eta_high, q_low, q_high), with q=eta*Z.
# q is monotonic increasing on each retained branch.
function _branches(ctx)
    grid = vcat(
        [0.0],
        exp.(range(log(1e-12), log(0.015); length=65)),
        collect(range(0.015, ETA_MAX; length=321))[2:end],
    )
    slopes = [_dq(ctx, e) for e in grid]
    result = NTuple{4,Float64}[]
    all(isfinite, slopes) || return result
    spins = Float64[]

    for j in 1:(length(grid) - 1)
        if slopes[j] == 0
            push!(spins, grid[j])
        elseif slopes[j + 1] != 0 &&
               signbit(slopes[j]) != signbit(slopes[j + 1])
            e = _bisect_sign(t -> _dq(ctx, t), grid[j], grid[j + 1])
            isfinite(e) && push!(spins, e)
        end
    end

    # Refine extrema of the slope. This detects narrow spinodal pairs that
    # can lie entirely between two positive-slope grid samples.
    for j in 2:(length(grid) - 1)
        if slopes[j] > 0 &&
           slopes[j] <= slopes[j - 1] && slopes[j] <= slopes[j + 1]
            e = _golden_minimum(t -> _dq(ctx, t), grid[j - 1], grid[j + 1])
            if _dq(ctx, e) < 0
                a = _bisect_sign(t -> _dq(ctx, t), grid[j - 1], e)
                b = _bisect_sign(t -> _dq(ctx, t), e, grid[j + 1])
                isfinite(a) && push!(spins, a)
                isfinite(b) && push!(spins, b)
            end
        elseif slopes[j] < 0 &&
               slopes[j] >= slopes[j - 1] && slopes[j] >= slopes[j + 1]
            e = _golden_minimum(t -> -_dq(ctx, t), grid[j - 1], grid[j + 1])
            if _dq(ctx, e) > 0
                a = _bisect_sign(t -> _dq(ctx, t), grid[j - 1], e)
                b = _bisect_sign(t -> _dq(ctx, t), e, grid[j + 1])
                isfinite(a) && push!(spins, a)
                isfinite(b) && push!(spins, b)
            end
        end
    end

    bounds = _unique_points(vcat([0.0], spins, [ETA_MAX]))
    for j in 1:(length(bounds) - 1)
        lo = bounds[j]
        hi = bounds[j + 1]
        mid = lo + (hi - lo) / 2
        if _dq(ctx, mid) >= 0
            ql = _q(ctx, lo)
            qh = _q(ctx, hi)
            if isfinite(ql) && isfinite(qh) && qh > ql
                push!(result, (lo, hi, ql, qh))
            end
        end
    end
    return result
end

function _refine_eta(ctx, target, lo, hi)
    target > 0 && isfinite(target) || return (NaN, false)
    fl = _q(ctx, lo) - target
    fh = _q(ctx, hi) - target
    all(isfinite, (fl, fh)) || return (NaN, false)

    tight = max(5e-13 * target, lo > 0 ? 2e-8 / ctx.scale : 0.0)
    if fl == 0 || (lo > 0 && abs(fl) <= tight)
        return lo, true
    end
    abs(fh) <= tight && return (hi, true)
    fl <= 0 && fh >= 0 || return (NaN, false)

    e = lo == 0 && lo < target < hi ? target : lo + (hi - lo) / 2
    best = e
    besterr = Inf
    for _ in 1:120
        f = _q(ctx, e) - target
        isfinite(f) || return (NaN, false)
        if abs(f) < besterr
            best = e
            besterr = abs(f)
        end
        abs(f) <= tight && return (e, true)
        if f < 0
            lo = e
        else
            hi = e
        end

        d = _dq(ctx, e)
        next = d > 0 && isfinite(d) ? e - f / d : NaN
        if !isfinite(next) || !(lo < next < hi)
            next = lo + (hi - lo) / 2
        end
        if next == e || next == lo || next == hi
            break
        end
        e = next
    end

    # A small absolute pressure allowance accounts for cancellation on
    # dense, very-low-pressure roots. Dilute roots retain relative accuracy.
    loose = max(1e-9 * target, best > 1e-5 ? 2e-5 / ctx.scale : 0.0)
    return best, besterr <= loose
end

function _branch_eta(ctx, branch, p)
    target = p / ctx.scale
    target > 0 && isfinite(target) || return nothing
    lo, hi, ql, qh = branch
    allowance = max(1e-12 * target, 2e-8 / ctx.scale)
    target >= ql - allowance && target <= qh + allowance || return nothing
    eta, ok = _refine_eta(ctx, target, lo, hi)
    ok || return nothing
    v = _core(ctx, eta)
    isfinite(v.Z) && isfinite(v.a) && v.Z > 0 && eta > 0 ||
        return nothing
    _dq(ctx, eta) >= -1e-8 || return nothing
    return eta
end

function _density_roots(ctx, p, branches)
    roots = Float64[]
    for b in branches
        eta = _branch_eta(ctx, b, p)
        eta === nothing || push!(roots, eta)
    end
    return _unique_points(roots)
end

function _submodel(model, i)
    return Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1),
    )
end

function _sat_trial(ctx, bv, bl, q)
    p = q * ctx.scale
    isfinite(p) && p > 0 || return nothing
    ev = _branch_eta(ctx, bv, p)
    el = _branch_eta(ctx, bl, p)
    (ev === nothing || el === nothing) && return nothing
    el > ev * (1 + 1e-7) || return nothing
    delta = _gibbs(ctx, el) - _gibbs(ctx, ev)
    isfinite(delta) || return nothing
    return (P=p, etaL=el, etaV=ev, delta=delta, ctx=ctx)
end

function _saturation(T, model)
    ctx = _context(T, [1.0], model)
    _valid_context(ctx) || return nothing
    branches = _branches(ctx)
    length(branches) >= 2 || return nothing
    bv = first(branches)
    bl = last(branches)
    lower = max(0.0, bv[3], bl[3])
    upper = min(bv[4], bl[4])
    upper > lower && upper > 0 || return nothing

    span = upper - lower
    qlo = lower > 0 ? lower + span * 1e-10 : max(upper * 1e-16, 1e-280)
    qhi = upper - span * 1e-10
    0 < qlo < qhi || return nothing
    grid = sort!(unique(vcat(
        exp.(range(log(qlo), log(qhi); length=72)),
        collect(range(qlo, qhi; length=40)),
    )))

    previous = nothing
    previous_q = NaN
    for q in grid
        trial = _sat_trial(ctx, bv, bl, q)
        trial === nothing && continue
        abs(trial.delta) < 1e-9 && return trial
        if previous !== nothing &&
           signbit(trial.delta) != signbit(previous.delta)
            f = function (lq)
                t = _sat_trial(ctx, bv, bl, exp(lq))
                return t === nothing ? NaN : t.delta
            end
            lq = _bisect_sign(f, log(previous_q), log(q))
            if isfinite(lq)
                solution = _sat_trial(ctx, bv, bl, exp(lq))
                if solution !== nothing && abs(solution.delta) < 2e-7
                    return solution
                end
            end
        end
        previous = trial
        previous_q = q
    end
    return nothing
end

function _pressure_matches(ctx, eta, p)
    calculated = ctx.scale * _q(ctx, eta)
    return isfinite(calculated) &&
           abs(calculated - p) <= max(1e-4, 1e-7 * p)
end

function _pure_bubble_output(sat, x)
    _pressure_matches(sat.ctx, sat.etaL, sat.P) || return nothing
    _pressure_matches(sat.ctx, sat.etaV, sat.P) || return nothing
    return (
        P_Pa=sat.P,
        y_vapor=copy(x),
        rho_liquid_mol_m3=_molar_density(sat.ctx, sat.etaL),
        rho_vapor_mol_m3=_molar_density(sat.ctx, sat.etaV),
        converged=true,
        fugacity_residual=abs(sat.delta),
        message="converged",
    )
end

function _logistic_composition(w)
    # Compute both fractions separately, preserving a trace component even
    # when subtraction from one would round it to zero.
    if w >= 0
        e = exp(-w)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(w)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

function _vapor_bundle(T, model, w, cache)
    if haskey(cache, w)
        return cache[w]
    end
    y = _logistic_composition(w)
    ctx = _context(T, y, model)
    branches = _valid_context(ctx) ? _branches(ctx) : NTuple{4,Float64}[]
    bundle = (ctx=ctx, branches=branches, y=y)
    cache[w] = bundle
    return bundle
end

function _bubble_trial(ctxL, branchesL, lp, w, cache)
    isfinite(lp) && isfinite(w) && abs(lp) < 690 && abs(w) < 690 ||
        return nothing
    p = exp(lp)
    isfinite(p) && p > 0 || return nothing
    isempty(branchesL) && return nothing
    bundle = _vapor_bundle(ctxL.T, ctxL.model, w, cache)
    isempty(bundle.branches) && return nothing

    # Stay on the dense liquid branch and dilute vapor branch. Do not
    # silently substitute a different branch if one is unavailable.
    el = _branch_eta(ctxL, last(branchesL), p)
    ev = _branch_eta(bundle.ctx, first(bundle.branches), p)
    (el === nothing || ev === nothing) && return nothing
    rl = _molar_density(ctxL, el)
    rv = _molar_density(bundle.ctx, ev)
    rl > rv * (1 + 1e-7) || return nothing

    lfL = _fugacity(ctxL, el)
    lfV = _fugacity(bundle.ctx, ev)
    all(isfinite, lfL) && all(isfinite, lfV) || return nothing
    y = bundle.y
    f = (
        log(ctxL.x[1]) - log(y[1]) + lfL[1] - lfV[1],
        log(ctxL.x[2]) - log(y[2]) + lfL[2] - lfV[2],
    )
    all(isfinite, f) || return nothing
    return (
        P=p, y=y, F=f, etaL=el, etaV=ev,
        rhoL=rl, rhoV=rv, ctxV=bundle.ctx, lfL=lfL, lfV=lfV,
    )
end

_fnorm(f) = max(abs(f[1]), abs(f[2]))

function _jacobian_column(ctxL, branchesL, lp, w, cache, current, k)
    h = 1e-4
    for _ in 1:4
        plus = if k == 1
            _bubble_trial(ctxL, branchesL, lp + h, w, cache)
        else
            _bubble_trial(ctxL, branchesL, lp, w + h, cache)
        end
        minus = if k == 1
            _bubble_trial(ctxL, branchesL, lp - h, w, cache)
        else
            _bubble_trial(ctxL, branchesL, lp, w - h, cache)
        end
        if plus !== nothing && minus !== nothing
            return (
                (plus.F[1] - minus.F[1]) / (2 * h),
                (plus.F[2] - minus.F[2]) / (2 * h),
            )
        elseif plus !== nothing
            return (
                (plus.F[1] - current.F[1]) / h,
                (plus.F[2] - current.F[2]) / h,
            )
        elseif minus !== nothing
            return (
                (current.F[1] - minus.F[1]) / h,
                (current.F[2] - minus.F[2]) / h,
            )
        end
        h *= 0.1
    end
    return nothing
end

function _logadd(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _line_search(ctxL, branchesL, lp, w, dp, dw, cache, oldnorm)
    alpha = 1.0
    for _ in 1:12
        np = lp + alpha * dp
        nw = w + alpha * dw
        trial = _bubble_trial(ctxL, branchesL, np, nw, cache)
        if trial !== nothing
            norm = _fnorm(trial.F)
            if norm < oldnorm * (1 - 1e-4 * alpha) || norm < 2e-8
                return (lp=np, w=nw, trial=trial)
            end
        end
        alpha *= 0.5
    end
    return nothing
end

function _iterate_bubble(ctxL, branchesL, lp, w, cache)
    trial = _bubble_trial(ctxL, branchesL, lp, w, cache)
    trial === nothing && return nothing

    for _ in 1:60
        norm = _fnorm(trial.F)
        norm < 2e-8 && return trial
        jp = _jacobian_column(ctxL, branchesL, lp, w, cache, trial, 1)
        jw = _jacobian_column(ctxL, branchesL, lp, w, cache, trial, 2)
        accepted = nothing

        if jp !== nothing && jw !== nothing
            det = jp[1] * jw[2] - jw[1] * jp[2]
            if isfinite(det) && abs(det) > 1e-14
                dp = (-trial.F[1] * jw[2] + jw[1] * trial.F[2]) / det
                dw = (jp[2] * trial.F[1] - jp[1] * trial.F[2]) / det
                if isfinite(dp) && isfinite(dw)
                    scale = max(1.0, abs(dp) / 1.5, abs(dw) / 3.0)
                    accepted = _line_search(
                        ctxL, branchesL, lp, w, dp / scale, dw / scale,
                        cache, norm,
                    )
                end
            end
        end

        # A damped fugacity-substitution step provides a fallback when the
        # Newton Jacobian is poorly conditioned or a step crosses a spinodal.
        if accepted === nothing
            l1 = log(ctxL.x[1]) + trial.lfL[1] - trial.lfV[1]
            l2 = log(ctxL.x[2]) + trial.lfL[2] - trial.lfV[2]
            dp = clamp(_logadd(l1, l2), -1.0, 1.0)
            dw = clamp(l1 - l2 - w, -2.0, 2.0)
            accepted = _line_search(
                ctxL, branchesL, lp, w, dp, dw, cache, norm,
            )
        end

        accepted === nothing && return nothing
        lp = accepted.lp
        w = accepted.w
        trial = accepted.trial
    end
    return _fnorm(trial.F) < 2e-8 ? trial : nothing
end

function _bubble_output(ctxL, trial)
    _fnorm(trial.F) <= 1e-7 || return nothing
    _pressure_matches(ctxL, trial.etaL, trial.P) || return nothing
    _pressure_matches(trial.ctxV, trial.etaV, trial.P) || return nothing
    trial.rhoL > trial.rhoV * (1 + 1e-7) || return nothing
    y = trial.y ./ sum(trial.y)
    return (
        P_Pa=trial.P,
        y_vapor=y,
        rho_liquid_mol_m3=trial.rhoL,
        rho_vapor_mol_m3=trial.rhoV,
        converged=true,
        fugacity_residual=_fnorm(trial.F),
        message="converged",
    )
end

function _solve_bubble(T, x, model)
    n = length(x)
    if n == 1 || any(v -> v == 0, x)
        i = argmax(x)
        sat = _saturation(T, _submodel(model, i))
        sat === nothing && return nothing
        return _pure_bubble_output(sat, x)
    end

    ctxL = _context(T, x, model)
    branchesL = _branches(ctxL)
    isempty(branchesL) && return nothing
    cache = Dict{Float64,Any}()

    # Pure EOS saturation pressures initialize ordinary mixtures. When a
    # pure component has no saturation at T, an EOS pressure scale supplies
    # a starting estimate only; it never replaces an equilibrium equation.
    logpe = zeros(2)
    for i in 1:2
        pure = _submodel(model, i)
        sat = _saturation(T, pure)
        if sat === nothing
            cp = _context(T, [1.0], pure)
            _valid_context(cp) || return nothing
            logpe[i] = log(cp.scale) + log(0.02)
        else
            logpe[i] = log(sat.P)
        end
    end

    lx1 = log(x[1])
    lx2 = log(x[2])
    lpseed = _logadd(lx1 + logpe[1], lx2 + logpe[2])
    w0 = lx1 - lx2
    wr = w0 + logpe[1] - logpe[2]
    we = w0 - 3 * (model.m[1] * model.epsilon[1] -
                   model.m[2] * model.epsilon[2]) / T
    ws = sort!(unique([
        clamp(t, -680.0, 680.0)
        for t in (w0, wr, we, w0 - 3, w0 + 3,
                  -9.0, -5.0, -2.0, 0.0, 2.0, 5.0, 9.0)
        if isfinite(t)
    ]))

    candidates = NamedTuple{(:lp, :w, :score),Tuple{Float64,Float64,Float64}}[]
    for w in ws
        bundle = _vapor_bundle(T, model, w, cache)
        isempty(bundle.branches) && continue
        bl = last(branchesL)
        bv = first(bundle.branches)
        lower = max(0.0, bl[3] * ctxL.scale, bv[3] * bundle.ctx.scale)
        upper = min(bl[4] * ctxL.scale, bv[4] * bundle.ctx.scale)
        isfinite(upper) && upper > lower && upper > 0 || continue

        lps = Float64[]
        for offset in (-log(4.0), -log(2.0), 0.0, log(2.0), log(4.0))
            push!(lps, lpseed + offset)
        end
        append!(lps, log(ctxL.scale) .+ collect(range(-25.0, -1.2; length=17)))
        for f in (0.02, 0.08, 0.2, 0.45, 0.7, 0.9)
            p = lower + f * (upper - lower)
            p > 0 && push!(lps, log(p))
        end
        if lower == 0
            for offset in (-18.0, -12.0, -8.0, -4.0)
                push!(lps, log(upper) + offset)
            end
        else
            append!(lps, collect(range(
                log(lower) + 1e-7, log(upper) - 1e-7; length=9,
            )))
        end

        for lp in sort!(unique(lps))
            abs(lp) < 690 || continue
            p = exp(lp)
            lower < p < upper || continue
            trial = _bubble_trial(ctxL, branchesL, lp, w, cache)
            trial === nothing && continue
            score = _fnorm(trial.F)
            if score < 2e-8
                out = _bubble_output(ctxL, trial)
                out === nothing || return out
            end
            push!(candidates, (lp=lp, w=w, score=score))
        end
    end
    isempty(candidates) && return nothing
    sort!(candidates; by=c -> c.score)

    starts = eltype(candidates)[]
    for c in candidates
        distinct = all(
            s -> abs(c.lp - s.lp) > 0.35 || abs(c.w - s.w) > 0.8,
            starts,
        )
        if distinct
            push!(starts, c)
            length(starts) >= 32 && break
        end
    end

    for start in starts
        trial = _iterate_bubble(
            ctxL, branchesL, start.lp, start.w, cache,
        )
        if trial !== nothing
            out = _bubble_output(ctxL, trial)
            out === nothing || return out
        end
    end
    return nothing
end