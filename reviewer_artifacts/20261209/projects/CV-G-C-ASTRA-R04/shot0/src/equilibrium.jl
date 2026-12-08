# Root enumeration is performed in packing fraction. Logarithmic nodes
# resolve the dilute region; linear nodes and spinodal refinement resolve
# liquid roots and pressure roots on either side of an extremum.

function _spinodal(left, right, T, x, model, q)
    lo, hi = left.eta, right.eta
    flo = left.dp
    middle = left
    for iteration in 1:65
        e = (lo + hi) / 2.0
        middle = _point(e, T, x, model, q)
        abs(hi - lo) < 2.0e-14 && return middle
        middle.dp == 0.0 && return middle
        if (middle.dp > 0.0) == (flo > 0.0)
            lo = e
            flo = middle.dp
        else
            hi = e
        end
    end
    middle
end

function _curve(T, x, model, q)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.03); length=90))),
        collect(range(0.001, ETA_MAX; length=501))
    )))
    points = [_point(e, T, x, model, q) for e in grid]
    turns = NamedTuple[]
    extras = NamedTuple[]
    for i in 1:(length(points) - 1)
        a, b = points[i], points[i + 1]
        if _finitepoint(a) && _finitepoint(b) &&
           a.dp != 0.0 && b.dp != 0.0 &&
           ((a.dp > 0.0) != (b.dp > 0.0))
            turn = _spinodal(a, b, T, x, model, q)
            push!(extras, turn)
            push!(turns, (point=turn, kind=a.dp > 0.0 ? :maximum : :minimum))
        end
    end
    append!(points, extras)
    sort!(points; by=p -> p.eta)
    (points=points, turns=turns)
end

function _refine_pressure(left, right, target, T, x, model, q)
    lo, hi = left.eta, right.eta
    flo = left.P - target
    best = abs(flo) < abs(right.P - target) ? left : right
    trial = (lo + hi) / 2.0
    tolerance = max(1.0e-7, 2.0e-11 * target)
    for iteration in 1:110
        p = _point(trial, T, x, model, q)
        _finitepoint(p) || return best
        f = p.P - target
        abs(f) < abs(best.P - target) && (best = p)
        abs(f) <= tolerance && return p
        if (f > 0.0) == (flo > 0.0)
            lo = trial
            flo = f
        else
            hi = trial
        end
        midpoint = (lo + hi) / 2.0
        (midpoint == lo || midpoint == hi) && return best
        newton = p.dp == 0.0 ? NaN : trial - f / p.dp
        margin = 0.03 * (hi - lo)
        trial = isfinite(newton) && lo + margin < newton < hi - margin ?
                newton : midpoint
    end
    best
end

function _roots(T, target, x, model, q; curve=nothing)
    c = curve === nothing ? _curve(T, x, model, q) : curve
    candidates = NamedTuple[]
    tolerance = max(1.0e-5, 1.0e-8 * target)
    for i in 1:(length(c.points) - 1)
        a, b = c.points[i], c.points[i + 1]
        _finitepoint(a) && _finitepoint(b) || continue
        fa, fb = a.P - target, b.P - target
        if fa == 0.0
            push!(candidates, a)
        elseif fb == 0.0
            push!(candidates, b)
        elseif (fa > 0.0) != (fb > 0.0)
            push!(candidates, _refine_pressure(a, b, target, T, x, model, q))
        end
    end
    sort!(candidates; by=p -> p.eta)
    roots = NamedTuple[]
    for p in candidates
        if p.eta > 0.0 && p.dp > 0.0 && p.Z > 0.0 &&
           abs(p.P - target) <= tolerance
            if isempty(roots) ||
               abs(p.eta - roots[end].eta) >
               1.0e-9 * max(p.eta, roots[end].eta, 1.0e-6)
                push!(roots, p)
            end
        end
    end
    roots
end

function _bubble_failure(message)
    (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, status=message)
end

# A pure-fluid saturation helper for binary endpoint compositions.
function _saturation(T, model)
    x = [1.0]
    q = _prepare(T, x, model)
    c = _curve(T, x, model, q)
    maxima = [t.point for t in c.turns if t.kind == :maximum]
    minima = [t.point for t in c.turns if t.kind == :minimum]
    isempty(maxima) && return nothing
    isempty(minima) && return nothing
    upper = first(maxima).P
    lower = max(0.0, last(minima).P)
    upper > lower && upper > 0.0 || return nothing
    span = upper - lower
    plo = lower > 0.0 ? lower + span * 1.0e-8 :
          max(1.0e-7, upper * 1.0e-12)
    phi = upper - span * 1.0e-8
    phi > plo || return nothing

    function difference(P)
        rr = _roots(T, P, x, model, q; curve=c)
        length(rr) >= 2 || return nothing
        vapor, liquid = first(rr), last(rr)
        liquid.rho > vapor.rho * 1.00001 || return nothing
        gv = vapor.a + vapor.Z - 1.0 - log(vapor.Z)
        gl = liquid.a + liquid.Z - 1.0 - log(liquid.Z)
        (f=gl - gv, liquid=liquid, vapor=vapor)
    end

    previous = nothing
    previous_logp = NaN
    bracket = nothing
    for lp in range(log(plo), log(phi); length=101)
        result = difference(exp(lp))
        result === nothing && continue
        if previous !== nothing &&
           ((result.f > 0.0) != (previous.f > 0.0) || result.f == 0.0)
            bracket = (previous_logp, lp, previous.f)
            break
        end
        previous = result
        previous_logp = lp
    end
    bracket === nothing && return nothing
    lo, hi, flo = bracket
    for iteration in 1:85
        lp = (lo + hi) / 2.0
        P = exp(lp)
        result = difference(P)
        result === nothing && return nothing
        if abs(result.f) < 1.0e-9
            return (P=P, liquid=result.liquid, vapor=result.vapor)
        end
        if (result.f > 0.0) == (flo > 0.0)
            lo = lp
            flo = result.f
        else
            hi = lp
        end
    end
    nothing
end

_log1pexp(v) = v > 0.0 ? v + log1p(exp(-v)) : log1p(exp(v))

function _vapor_composition(u)
    logy = [-_log1pexp(-u), -_log1pexp(u)]
    y = exp.(logy)
    (y=y, logy=logy)
end

# Unknowns are log(eta_liquid), log(eta_vapor), log(y1/y2).
# Equality of total chemical potentials is used directly; unlike a
# log(phi) residual this remains defined during negative-pressure trials.
function _bubble_evaluation(v, T, x, model, ql)
    all(isfinite, v) || return nothing
    -700.0 < v[1] < log(ETA_MAX) || return nothing
    -700.0 < v[2] < log(ETA_MAX) || return nothing
    abs(v[3]) < 650.0 || return nothing
    el, ev = exp(v[1]), exp(v[2])
    yc = _vapor_composition(v[3])
    y = yc.y
    qv = _prepare(T, y, model)
    liquid = _point(el, T, x, model, ql)
    vapor = _point(ev, T, y, model, qv)
    _finitepoint(liquid) && _finitepoint(vapor) || return nothing
    liquid.rho > 0.0 && vapor.rho > 0.0 || return nothing
    mul = _chemical_potential(liquid, T, x, model)
    muv = _chemical_potential(vapor, T, y, model)
    logratio = log(liquid.rho) - log(vapor.rho)
    residual = [
        (liquid.P - vapor.P) / (R * T * (liquid.rho + vapor.rho)),
        logratio + log(x[1]) - yc.logy[1] + mul[1] - muv[1],
        logratio + log(x[2]) - yc.logy[2] + mul[2] - muv[2]
    ]
    all(isfinite, residual) || return nothing
    (residual=residual, liquid=liquid, vapor=vapor, y=y)
end

function _try_bubble_evaluation(v, T, x, model, ql)
    try
        _bubble_evaluation(v, T, x, model, ql)
    catch err
        if err isa DomainError || err isa OverflowError || err isa DivideError
            return nothing
        end
        rethrow()
    end
end

function _bubble_acceptable(r)
    r === nothing && return false
    l, v = r.liquid, r.vapor
    l.P > 0.0 && v.P > 0.0 && l.dp > 0.0 && v.dp > 0.0 || return false
    # Exclude the homogeneous solution manifold and numerically unresolved
    # critical coalescence. A failed near-critical calculation is explicit.
    l.rho > 1.001 * v.rho || return false
    abs(l.P - v.P) <= max(1.0e-4, 1.0e-8 * max(l.P, v.P)) || return false
    maximum(abs, r.residual[2:3]) < 1.0e-8
end

function _solve_bubble_seed(seed, T, x, model, ql)
    v = copy(seed)
    current = _try_bubble_evaluation(v, T, x, model, ql)
    current === nothing && return nothing
    for iteration in 1:100
        if _bubble_acceptable(current)
            return current
        end
        current.liquid.rho > 1.000001 * current.vapor.rho || return nothing
        residual = current.residual
        merit = dot(residual, residual)
        J = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5 * max(1.0, abs(v[j]) / 10.0)
            vp, vm = copy(v), copy(v)
            vp[j] += h
            vm[j] -= h
            rp = _try_bubble_evaluation(vp, T, x, model, ql)
            rm = _try_bubble_evaluation(vm, T, x, model, ql)
            if rp !== nothing && rm !== nothing
                J[:, j] = (rp.residual - rm.residual) / (2.0 * h)
            elseif rp !== nothing
                J[:, j] = (rp.residual - residual) / h
            elseif rm !== nothing
                J[:, j] = (residual - rm.residual) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ residual)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]) / 0.4,
                      abs(step[2]) / 2.0, abs(step[3]) / 4.0)
        step ./= limiter
        accepted = false
        alpha = 1.0
        for backtrack in 1:22
            trial = v + alpha * step
            candidate = _try_bubble_evaluation(trial, T, x, model, ql)
            if candidate !== nothing &&
               candidate.liquid.rho > 1.000001 * candidate.vapor.rho
                trial_merit = dot(candidate.residual, candidate.residual)
                if trial_merit < merit * (1.0 - 1.0e-4 * alpha)
                    v = trial
                    current = candidate
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    _bubble_acceptable(current) ? current : nothing
end

# Check that a candidate uses the outer mechanically stable roots.
function _verify_bubble(result, T, x, model, ql, liquid_curve)
    _bubble_acceptable(result) || return false
    P = (result.liquid.P + result.vapor.P) / 2.0
    lr = _roots(T, P, x, model, ql; curve=liquid_curve)
    qv = _prepare(T, result.y, model)
    vr = _roots(T, P, result.y, model, qv)
    isempty(lr) && return false
    isempty(vr) && return false
    abs(last(lr).rho / result.liquid.rho - 1.0) < 2.0e-5 &&
        abs(first(vr).rho / result.vapor.rho - 1.0) < 2.0e-5
end

function _bubble_result(result)
    (P_Pa=(result.liquid.P + result.vapor.P) / 2.0,
     y_vapor=result.y ./ sum(result.y),
     rho_liquid_mol_m3=result.liquid.rho,
     rho_vapor_mol_m3=result.vapor.rho,
     converged=true, status="converged",
     pressure_mismatch_Pa=result.liquid.P - result.vapor.P,
     chemical_potential_residual=copy(result.residual[2:3]))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point from equality of pressure and
both component chemical potentials. Binary endpoint compositions are
handled as pure-fluid saturation. Failure returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        pure = _model([model.m[i]], [model.sigma[i]],
                      [model.epsilon[i]], zeros(1, 1))
        sat = _saturation(T, pure)
        sat === nothing &&
            return _bubble_failure("pure endpoint saturation was not resolved")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho,
                converged=true, status="converged pure endpoint")
    end

    ql = _prepare(T, x, model)
    liquid_curve = _curve(T, x, model, ql)
    scale = R * T / (NUMBER_DENSITY_FACTOR * ql.c3)
    liquid_seeds = Float64[]

    # Find dense states at several pressure scales without using
    # component identities, critical-property tables, or fitted guesses.
    for factor in (1.0e-8, 1.0e-5, 0.001, 0.01, 0.05, 0.2)
        rr = _roots(T, scale * factor, x, model, ql; curve=liquid_curve)
        if !isempty(rr) && last(rr).eta > 0.065
            push!(liquid_seeds, last(rr).eta)
        end
    end
    for eta in (0.20, 0.30, 0.40, 0.50)
        p = _point(eta, T, x, model, ql)
        if _finitepoint(p) && p.dp > 0.0
            push!(liquid_seeds, eta)
        end
    end
    unique_seeds = Float64[]
    for e in liquid_seeds
        if all(old -> abs(e - old) > 2.0e-4, unique_seeds)
            push!(unique_seeds, e)
        end
    end
    isempty(unique_seeds) &&
        return _bubble_failure("no liquid starting branch was found")

    # The ideal-vapor chemical-potential estimate often supplies a good
    # first composition, including when one component is supercritical.
    for el in unique_seeds
        l = _point(el, T, x, model, ql)
        mul = _chemical_potential(l, T, x, model)
        logs = log.(x) + mul
        all(isfinite, logs) || continue
        shift = maximum(logs)
        logtotal = shift + log(sum(exp.(logs .- shift)))
        u = clamp(logs[1] - logs[2], -600.0, 600.0)
        yc = _vapor_composition(u)
        qv = _prepare(T, yc.y, model)
        ratio = exp(clamp(logtotal, log(1.0e-12), log(0.6)))
        for factor in (1.0, 0.25, 2.0)
            vapor_rho = l.rho * clamp(ratio * factor, 1.0e-12, 0.6)
            ev = vapor_rho * NUMBER_DENSITY_FACTOR * qv.c3
            ev = min(ev, 0.8 * ETA_MAX)
            seed = [log(el), log(ev), u]
            candidate = _solve_bubble_seed(seed, T, x, model, ql)
            if candidate !== nothing &&
               _verify_bubble(candidate, T, x, model, ql, liquid_curve)
                return _bubble_result(candidate)
            end
        end
    end

    # Additional composition starts address difficult asymmetric systems.
    indices = unique(round.(Int, range(1, length(unique_seeds);
                                       length=min(3, length(unique_seeds)))))
    for index in indices
        el = unique_seeds[index]
        l = _point(el, T, x, model, ql)
        for y1 in (0.01, 0.1, 0.5, 0.9, 0.99)
            y = [y1, 1.0 - y1]
            qv = _prepare(T, y, model)
            ev = min(0.02 * l.rho * NUMBER_DENSITY_FACTOR * qv.c3,
                     0.5 * ETA_MAX)
            seed = [log(el), log(ev), log(y1 / (1.0 - y1))]
            candidate = _solve_bubble_seed(seed, T, x, model, ql)
            if candidate !== nothing &&
               _verify_bubble(candidate, T, x, model, ql, liquid_curve)
                return _bubble_result(candidate)
            end
        end
    end
    _bubble_failure("no distinct vapor-liquid equilibrium converged; the state may be single phase or near critical")
end