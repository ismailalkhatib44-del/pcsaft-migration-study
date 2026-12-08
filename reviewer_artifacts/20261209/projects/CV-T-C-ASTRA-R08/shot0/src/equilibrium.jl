# All iterative calculations have finite iteration limits. There is no
# mutable global state, component database, or continuation state.

function _bisect(f, left, right; maxiter=180)
    a = Float64(left)
    b = Float64(right)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ConvergenceError("nonfinite bracketing function"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ConvergenceError("root is not bracketed"))
    for iteration in 1:maxiter
        mid = a + (b - a) / 2.0
        (mid == a || mid == b) && return mid
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite function during bisection"))
        fm == 0.0 && return mid
        if signbit(fa) == signbit(fm)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
        if b - a <= 8.0 * eps(Float64) * max(abs(mid), 1.0e-300)
            return a + (b - a) / 2.0
        end
    end
    throw(ConvergenceError("bisection iteration limit reached"))
end

function _density_partition(c)
    # Locating spinodals first prevents a narrow three-root pressure window
    # from being missed merely because no pressure-grid point lies in it.
    grid = vcat(
        [0.0],
        collect(10.0 .^ range(-14.0, log10(0.05), length=160)),
        collect(range(0.05, ETA_LIMIT, length=600)),
    )
    sort!(grid)
    unique!(grid)
    breaks = Float64[0.0]
    previous_eta = grid[1]
    previous_slope = _slope(c, previous_eta)
    isfinite(previous_slope) ||
        throw(ConvergenceError("nonfinite pressure derivative"))
    for eta in grid[2:end]
        slope = _slope(c, eta)
        isfinite(slope) ||
            throw(ConvergenceError("nonfinite pressure derivative"))
        if previous_slope == 0.0 && previous_eta > 0.0
            push!(breaks, previous_eta)
        elseif slope == 0.0
            push!(breaks, eta)
        elseif signbit(previous_slope) != signbit(slope)
            root = _bisect(e -> _slope(c, e), previous_eta, eta)
            push!(breaks, root)
        end
        previous_eta = eta
        previous_slope = slope
    end
    push!(breaks, ETA_LIMIT)
    sort!(breaks)
    unique!(breaks)
    return breaks
end

function _roots_at_pressure(c, P, breaks)
    roots = Float64[]
    for j in 1:(length(breaks) - 1)
        lo = breaks[j]
        hi = breaks[j + 1]
        hi > lo || continue
        _slope(c, (lo + hi) / 2.0) > 0.0 || continue
        flo = _core(c, lo).P - P
        fhi = _core(c, hi).P - P
        isfinite(flo) && isfinite(fhi) || continue
        if flo <= 0.0 && fhi >= 0.0
            eta = _bisect(e -> _core(c, e).P - P, lo, hi)
            eta > 0.0 && _slope(c, eta) > 0.0 || continue
            if isempty(roots) ||
               abs(eta - roots[end]) > 1.0e-10 * max(eta, roots[end])
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _single_component(p, i)
    _, pure = _parameters([1.0], [p.m[i]], [p.sigma[i]],
                          [p.epsilon[i]], zeros(1, 1))
    return pure
end

function _pure_saturation(T, p)
    x = [1.0]
    c = _prepare(T, x, p)
    breaks = _density_partition(c)
    length(breaks) >= 4 || return nothing
    turning_pressures = [_core(c, e).P for e in breaks[2:end-1]]
    upper = maximum(turning_pressures)
    lower = max(0.0, minimum(turning_pressures))
    isfinite(upper) && upper > lower && upper > 0.0 || return nothing
    hi = upper - max(upper * 1.0e-9, (upper - lower) * 1.0e-10)
    lo = lower > 0.0 ?
         lower + (upper - lower) * 1.0e-9 :
         upper * 1.0e-30
    hi > lo > 0.0 || return nothing

    function gap(logP)
        P = exp(logP)
        roots = _roots_at_pressure(c, P, breaks)
        length(roots) >= 2 || return NaN
        ev = roots[1]
        el = roots[end]
        el > ev * 1.001 || return NaN
        qv = _core(c, ev)
        ql = _core(c, el)
        # Equal pressure permits this cancellation of ln(P/RT).
        # Unlike log(Z_calc), this remains well-defined when tiny liquid
        # pressures suffer cancellation between repulsion and attraction.
        return ql.alpha + ql.Zres - qv.alpha - qv.Zres + log(el / ev)
    end

    previous_logP = NaN
    previous_gap = NaN
    bracket = nothing
    for lp in range(log(lo), log(hi), length=150)
        g = gap(lp)
        if !isfinite(g)
            previous_logP = NaN
            previous_gap = NaN
            continue
        end
        if g == 0.0
            bracket = (lp, lp)
            break
        elseif isfinite(previous_gap) && signbit(g) != signbit(previous_gap)
            bracket = (previous_logP, lp)
            break
        end
        previous_logP = lp
        previous_gap = g
    end
    bracket === nothing && return nothing
    lp = bracket[1] == bracket[2] ? bracket[1] :
         _bisect(gap, bracket[1], bracket[2])
    P = exp(lp)
    roots = _roots_at_pressure(c, P, breaks)
    length(roots) >= 2 || return nothing
    ev, el = roots[1], roots[end]
    ql, qv = _core(c, el), _core(c, ev)
    pressure_error = max(abs(ql.P - P), abs(qv.P - P)) / P
    pressure_error <= 2.0e-7 || return nothing
    abs(gap(lp)) <= 2.0e-8 || return nothing
    return (P=P, rhol=el * c.density_scale, rhov=ev * c.density_scale,
            pressure_error=pressure_error)
end

function _logistic_pair(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _logsumexp2(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _bubble_residual(u, T, x, p, cL, logx)
    all(isfinite, u) || return nothing
    abs(u[3]) <= 650.0 || return nothing
    u[1] < log(ETA_LIMIT) && u[2] < log(ETA_LIMIT) || return nothing
    u[1] > -650.0 && u[2] > -650.0 || return nothing
    etaL = exp(u[1])
    etaV = exp(u[2])
    y = _logistic_pair(u[3])
    cV = _prepare(T, y, p)
    rhoL = etaL * cL.density_scale
    rhoV = etaV * cV.density_scale
    isfinite(rhoL) && isfinite(rhoV) && rhoL > rhoV * (1.0 + 1.0e-8) ||
        return nothing
    liquid = _chemical(T, rhoL, x, p, cL)
    vapor = _chemical(T, rhoV, y, p, cV)
    PL = liquid.base.P
    PV = vapor.base.P
    logratio = log(rhoL / rhoV)
    f = [
        (PL - PV) / (R * T * sqrt(rhoL) * sqrt(rhoV)),
        logx[1] - log(y[1]) + logratio + liquid.mu[1] - vapor.mu[1],
        logx[2] - log(y[2]) + logratio + liquid.mu[2] - vapor.mu[2],
    ]
    all(isfinite, f) && isfinite(PL) && isfinite(PV) || return nothing
    return (f=f, PL=PL, PV=PV, rhoL=rhoL, rhoV=rhoV, y=y,
            etaL=etaL, etaV=etaV, cV=cV)
end

function _bubble_newton(initial, T, x, p, cL)
    u = copy(initial)
    logx = log.(x)
    for iteration in 1:110
        q = _bubble_residual(u, T, x, p, cL, logx)
        q === nothing && return nothing
        error = maximum(abs.(q.f))
        if error < 3.0e-10
            positive_pressure = q.PL > 0.0 && q.PV > 0.0
            separate = q.rhoL > q.rhoV * 1.001
            pressure_error = positive_pressure ?
                abs(q.PL - q.PV) / max(q.PL, q.PV) : Inf
            if positive_pressure && separate && pressure_error < 5.0e-8 &&
               _slope(cL, q.etaL) > 0.0 && _slope(q.cV, q.etaV) > 0.0
                return (solution=q, iterations=iteration)
            end
            # The identical-phase solution always exists algebraically.
            # It must never be reported as a bubble point.
            separate || return nothing
        end

        J = zeros(3, 3)
        for j in 1:3
            h = 2.0e-5 * max(1.0, abs(u[j]))
            plus = nothing
            minus = nothing
            for shrink in 1:8
                up = copy(u)
                um = copy(u)
                up[j] += h
                um[j] -= h
                plus = _bubble_residual(up, T, x, p, cL, logx)
                minus = _bubble_residual(um, T, x, p, cL, logx)
                (plus !== nothing || minus !== nothing) && break
                h /= 2.0
            end
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.f - minus.f) / (2.0 * h)
            elseif plus !== nothing
                J[:, j] = (plus.f - q.f) / h
            elseif minus !== nothing
                J[:, j] = (q.f - minus.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            J \ (-q.f)
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        all(isfinite, step) || return nothing

        # Bound changes in logarithmic density and vapor log odds.
        limiter = max(1.0, abs(step[1]) / 0.7,
                      abs(step[2]) / 2.0, abs(step[3]) / 3.0)
        step ./= limiter
        accepted = false
        damping = 1.0
        for backtrack in 1:26
            trial = u + damping * step
            candidate = _bubble_residual(trial, T, x, p, cL, logx)
            if candidate !== nothing &&
               maximum(abs.(candidate.f)) < (1.0 - 1.0e-4 * damping) * error
                u = trial
                accepted = true
                break
            end
            damping /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(x, message)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal bubble point by simultaneous equality of
pressure and both chemical potentials. Endpoints use pure saturation.
No critical-property correlation or component-name lookup is used.

Failure returns converged=false and NaN pressure/densities. Invalid
inputs raise ArgumentError or DimensionMismatch.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        saturation = _pure_saturation(T, _single_component(p, i))
        saturation === nothing &&
            return _bubble_failure(x, "no resolved pure-component saturation point")
        return (
            P_Pa=saturation.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=saturation.rhol,
            rho_vapor_mol_m3=saturation.rhov,
            pressure_relative_residual=saturation.pressure_error,
            converged=true,
            message="pure-component endpoint",
        )
    end

    cL = _prepare(T, x, p)
    breaks = _density_partition(cL)
    pscale = R * T * cL.density_scale
    seed_etas = Float64[]
    reference_pressure = 1.0e-7 * pscale
    if length(breaks) > 2
        last_turn_pressure = _core(cL, breaks[end - 1]).P
        reference_pressure = max(reference_pressure,
                                 last_turn_pressure + 1.0e-5 * pscale)
    else
        reference_pressure = 0.02 * pscale
    end
    reference_roots = _roots_at_pressure(cL, reference_pressure, breaks)
    isempty(reference_roots) || push!(seed_etas, reference_roots[end])
    append!(seed_etas, [0.45, 0.35, 0.25, 0.15, 0.55])
    unique!(seed_etas)
    logx = log.(x)
    xlogit = logx[1] - logx[2]

    # The ideal-vapor estimate follows directly from the liquid chemical
    # potentials: rho_v*y_i approximately equals rho_l*x_i*exp(mu_i^res/RT).
    # Alternative starting points handle strong nonideality and avoid
    # relying on a single unguarded Newton trajectory.
    for etaL in seed_etas
        0.0 < etaL < ETA_LIMIT || continue
        rhoL = etaL * cL.density_scale
        chem = _chemical(T, rhoL, x, p, cL)
        all(isfinite, chem.mu) || continue
        q1 = logx[1] + chem.mu[1]
        q2 = logx[2] + chem.mu[2]
        estimated_w = clamp(q1 - q2, -600.0, 600.0)
        logrhov = log(rhoL) + _logsumexp2(q1, q2)
        logrhov = clamp(logrhov, -650.0, log(0.2 * rhoL))
        base_rhov = exp(logrhov)
        vapor_guesses = [
            estimated_w,
            clamp(xlogit + 3.0, -600.0, 600.0),
            clamp(xlogit - 3.0, -600.0, 600.0),
        ]
        unique!(vapor_guesses)
        for w in vapor_guesses
            y = _logistic_pair(w)
            cV = _prepare(T, y, p)
            for multiplier in (1.0, 0.25, 4.0)
                rhoV = min(base_rhov * multiplier, 0.65 * rhoL)
                etaV = rhoV / cV.density_scale
                0.0 < etaV < ETA_LIMIT || continue
                initial = [log(etaL), log(etaV), w]
                result = _bubble_newton(initial, T, x, p, cL)
                result === nothing && continue
                q = result.solution
                P = (q.PL + q.PV) / 2.0
                # Convert the chemical-potential residual into a
                # same-pressure fugacity residual for reporting.
                fugacity_error = maximum(abs.(q.f[2:3] .+ log(q.PV / q.PL)))
                fugacity_error <= 1.0e-7 || continue
                return (
                    P_Pa=P,
                    y_vapor=q.y ./ sum(q.y),
                    rho_liquid_mol_m3=q.rhoL,
                    rho_vapor_mol_m3=q.rhoV,
                    pressure_relative_residual=abs(q.PL - q.PV) / P,
                    log_fugacity_residual=fugacity_error,
                    iterations=result.iterations,
                    converged=true,
                    message="distinct mechanically stable liquid and vapor phases",
                )
            end
        end
    end
    return _bubble_failure(
        x,
        "no distinct liquid-vapor equilibrium converged; the temperature may " *
        "be outside the bubble envelope or the state may be too close to critical",
    )
end