struct DensityBranch
    lo::Float64
    hi::Float64
    p_lo::Float64
    p_hi::Float64
end

function _slope_zero(c, a, b)
    fa = _point(c, a).dp
    fb = _point(c, b).dp
    fa == 0.0 && return a
    fb == 0.0 && return b
    for iteration in 1:85
        mid = 0.5 * (a + b)
        (mid == a || mid == b) && break
        fm = _point(c, mid).dp
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
    end
    0.5 * (a + b)
end

# Minimize weight*dP/deta locally. This catches a narrow negative-slope
# pocket even when both sampled endpoints have positive slope.
function _slope_extremum(c, a, b, weight)
    r = (sqrt(5.0) - 1.0) / 2.0
    u = b - r * (b - a)
    v = a + r * (b - a)
    fu = weight * _point(c, u).dp
    fv = weight * _point(c, v).dp
    for iteration in 1:65
        if fu < fv
            b = v
            v = u
            fv = fu
            u = b - r * (b - a)
            fu = weight * _point(c, u).dp
        else
            a = u
            u = v
            fu = fv
            v = a + r * (b - a)
            fv = weight * _point(c, v).dp
        end
    end
    e = fu < fv ? u : v
    (eta=e, slope=_point(c, e).dp)
end

function _sorted_unique_eta(values)
    sort!(values)
    result = Float64[]
    for e in values
        if isempty(result) ||
           abs(e - result[end]) >
           64.0 * eps(Float64) * max(abs(e), abs(result[end]), 1.0e-12)
            push!(result, e)
        end
    end
    result
end

function _branches(c)
    grid = Float64[0.0]
    append!(grid, [10.0^z for z in range(-13.0, -2.0; length=49)])
    append!(grid, collect(range(0.0, ETA_LIMIT; length=321)))
    sort!(grid)
    unique!(grid)
    pts = [_point(c, e) for e in grid]
    stationary = Float64[]

    for i in 1:(length(grid) - 1)
        da = pts[i].dp
        db = pts[i + 1].dp
        da == 0.0 && push!(stationary, grid[i])
        if da != 0.0 && db != 0.0 && signbit(da) != signbit(db)
            push!(stationary, _slope_zero(c, grid[i], grid[i + 1]))
        end
    end

    for i in 2:(length(grid) - 1)
        dl, dm, dr = pts[i - 1].dp, pts[i].dp, pts[i + 1].dp
        weight = if dm > 0.0 && dm < dl && dm < dr
            1.0
        elseif dm < 0.0 && dm > dl && dm > dr
            -1.0
        else
            0.0
        end
        weight == 0.0 && continue
        ex = _slope_extremum(c, grid[i - 1], grid[i + 1], weight)
        if signbit(ex.slope) != signbit(dm)
            push!(stationary, _slope_zero(c, grid[i - 1], ex.eta))
            push!(stationary, _slope_zero(c, ex.eta, grid[i + 1]))
        end
    end

    stationary = [e for e in stationary if 0.0 < e < ETA_LIMIT]
    edges = _sorted_unique_eta(vcat([0.0], stationary, [ETA_LIMIT]))
    branches = DensityBranch[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        _point(c, 0.5 * (lo + hi)).dp > 0.0 || continue
        pl = _point(c, lo).P
        ph = _point(c, hi).P
        ph >= pl || continue
        push!(branches, DensityBranch(lo, hi, pl, ph))
    end
    branches
end

function _pressure_tolerance(c, P, pt)
    max(2.0e-10 * P,
        64.0 * eps(Float64) * GAS_CONSTANT * c.T * pt.rho)
end

function _admissible(c, pt)
    slope_roundoff = 1.0e-10 * GAS_CONSTANT * c.T / c.scale
    pt.rho > 0.0 && pt.P > 0.0 && pt.Z > 0.0 &&
        pt.dp >= -slope_roundoff
end

function _solve_branch(c, P::Float64, branch::DensityBranch)
    lowpoint = _point(c, branch.lo)
    highpoint = _point(c, branch.hi)
    lt = _pressure_tolerance(c, P, lowpoint)
    ht = _pressure_tolerance(c, P, highpoint)
    (P < branch.p_lo - lt || P > branch.p_hi + ht) && return nothing

    if abs(lowpoint.P - P) <= lt && _admissible(c, lowpoint)
        return lowpoint
    end
    if abs(highpoint.P - P) <= ht && _admissible(c, highpoint)
        return highpoint
    end

    lo, hi = branch.lo, branch.hi
    eta = clamp(P * c.scale / (GAS_CONSTANT * c.T), lo, hi)
    if !(lo < eta < hi)
        eta = 0.5 * (lo + hi)
    end

    for iteration in 1:100
        pt = _point(c, eta)
        f = pt.P - P
        if abs(f) <= _pressure_tolerance(c, P, pt)
            return _admissible(c, pt) ? pt : nothing
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        trial = eta - f / pt.dp
        if !isfinite(trial) || !(lo < trial < hi) || trial == eta
            trial = 0.5 * (lo + hi)
        end
        trial == eta && return nothing
        eta = trial
    end
    nothing
end

function _density_roots(c, branches, P::Float64)
    roots = NamedTuple[]
    for branch in branches
        pt = _solve_branch(c, P, branch)
        pt === nothing || push!(roots, pt)
    end
    sort!(roots; by=p -> p.eta)
    unique_roots = NamedTuple[]
    for pt in roots
        if isempty(unique_roots) ||
           abs(pt.eta - unique_roots[end].eta) >
           64.0 * eps(Float64) *
           max(abs(pt.eta), abs(unique_roots[end].eta), 1.0e-12)
            push!(unique_roots, pt)
        end
    end
    unique_roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density is in
mol/m^3; sigma_A is in angstrom. Zero density returns the ideal limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _nonnegative(rho_mol_m3, "rho_mol_m3")
    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    c = _context(model, T, xv)
    eta = rho * c.scale
    (isfinite(eta) && 0.0 <= eta <= ETA_LIMIT) ||
        throw(DomainError(rho, "density exceeds the admissible packing range"))
    pt = _point(c, eta)
    A = GAS_CONSTANT * T * pt.a
    dp = pt.dp * c.scale
    ok = isfinite(A) && isfinite(dp)
    (P_Pa=pt.P, Z=pt.Z, Ares_J_mol=A, converged=ok,
     eta=eta, dP_drho_mol_m3=dp, mechanically_stable=pt.dp >= 0.0,
     message=ok ? "evaluated" : "nonfinite derived property")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous PC-SAFT state. phase is "vapor", "liquid", or
"stable". "stable" minimizes Gibbs energy over mechanically stable
density roots at the supplied composition; it is not a mixture flash.
Sres_J_mol_K uses the ideal reference at the same T and density.
Sres_TP_J_mol_K uses the ideal reference at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    xv = _composition(x, length(model.m))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _context(model, T, xv)
    roots = _density_roots(c, _branches(c), P)
    isempty(roots) &&
        return _failed_state(length(xv), P, "no converged admissible density root")
    pt = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        g = [p.a + p.Z - 1.0 - log(p.Z) for p in roots]
        roots[argmin(g)]
    end
    _thermodynamic_state(model, T, P, xv, pt)
end

_gibbs_reduced(pt) = pt.a + pt.Z - 1.0 - log(pt.Z)

function _sat_trial(c, branches, P)
    vapor = _solve_branch(c, P, branches[1])
    liquid = _solve_branch(c, P, branches[end])
    (vapor === nothing || liquid === nothing) && return nothing
    difference = _gibbs_reduced(liquid) - _gibbs_reduced(vapor)
    isfinite(difference) || return nothing
    (P=P, liquid=liquid, vapor=vapor, difference=difference)
end

_distinct_phases(liquid, vapor) =
    log(liquid.rho) - log(vapor.rho) > 1.0e-6

# For a pure fluid this is saturation. For a mixture, the same-composition
# Gibbs crossing is used only to initialize the binary bubble solver.
function _saturation(c, branches)
    length(branches) >= 2 || return nothing
    plo = max(0.0, branches[1].p_lo, branches[end].p_lo)
    phi = min(branches[1].p_hi, branches[end].p_hi)
    phi > plo || return nothing
    span = phi - plo
    high = phi - 1.0e-7 * span
    low = plo > 0.0 ? plo + 1.0e-7 * span :
          max(phi * 1.0e-12, nextfloat(0.0))
    0.0 < low < high || return nothing

    samples = exp.(collect(range(log(low), log(high); length=45)))
    previous = nothing
    bracket = nothing
    for P in samples
        trial = _sat_trial(c, branches, P)
        trial === nothing && continue
        if abs(trial.difference) < 2.0e-9 &&
           _distinct_phases(trial.liquid, trial.vapor)
            return trial
        end
        if previous !== nothing &&
           signbit(previous.difference) != signbit(trial.difference)
            bracket = (previous, trial)
            break
        end
        previous = trial
    end
    bracket === nothing && return nothing
    left, right = bracket

    for iteration in 1:100
        P = exp(0.5 * (log(left.P) + log(right.P)))
        trial = _sat_trial(c, branches, P)
        trial === nothing && return nothing
        if abs(trial.difference) < 2.0e-9 &&
           _distinct_phases(trial.liquid, trial.vapor)
            return trial
        end
        if signbit(trial.difference) == signbit(left.difference)
            left = trial
        else
            right = trial
        end
        left.P == right.P && break
    end
    nothing
end

function _single_model(model::Model, i)
    _model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
           zeros(1, 1); mass=[model.mass[i]])
end

function _logistic_composition(v)
    if v >= 0.0
        w = exp(-v)
        return [1.0 / (1.0 + w), w / (1.0 + w)]
    else
        w = exp(v)
        return [w / (1.0 + w), 1.0 / (1.0 + w)]
    end
end

function _bubble_trial(model, T, x, cL, branchesL, u, v; vapor_cache=nothing)
    (isfinite(u) && isfinite(v)) || return nothing
    P = exp(u)
    (isfinite(P) && P > 0.0) || return nothing
    y = _logistic_composition(v)
    all(t -> isfinite(t) && t > 0.0, y) || return nothing

    liquid = _solve_branch(cL, P, branchesL[end])
    liquid === nothing && return nothing

    if vapor_cache === nothing
        cV = _context(model, T, y)
        branchesV = _branches(cV)
    else
        cV = vapor_cache.context
        branchesV = vapor_cache.branches
    end
    isempty(branchesV) && return nothing
    # Follow the branch connected to the ideal-gas limit for the vapor.
    vapor = _solve_branch(cV, P, branchesV[1])
    vapor === nothing && return nothing

    lL = _lnphi(model, T, x, liquid)
    lV = _lnphi(model, T, y, vapor)
    (all(isfinite, lL) && all(isfinite, lV)) || return nothing
    residual = [log(x[i]) + lL[i] - log(y[i]) - lV[i] for i in 1:2]
    all(isfinite, residual) || return nothing
    (P=P, y=y, liquid=liquid, vapor=vapor, lL=lL, lV=lV,
     residual=residual, contextV=cV, branchesV=branchesV)
end

_residual_norm(trial) = maximum(abs, trial.residual)

function _bubble_newton(model, T, x, cL, branchesL, u0, v0; initial=nothing)
    u, v = u0, v0
    trial = initial === nothing ?
            _bubble_trial(model, T, x, cL, branchesL, u, v) : initial
    trial === nothing && return nothing

    for iteration in 1:65
        nr = _residual_norm(trial)
        if nr < 3.0e-8
            return _distinct_phases(trial.liquid, trial.vapor) ? trial : nothing
        end

        h = 1.0e-4
        J = zeros(2, 2)
        jacobian_ok = true
        cache = (context=trial.contextV, branches=trial.branchesV)
        for column in 1:2
            if column == 1
                plus = _bubble_trial(model, T, x, cL, branchesL, u + h, v;
                                     vapor_cache=cache)
                minus = _bubble_trial(model, T, x, cL, branchesL, u - h, v;
                                      vapor_cache=cache)
            else
                plus = _bubble_trial(model, T, x, cL, branchesL, u, v + h)
                minus = _bubble_trial(model, T, x, cL, branchesL, u, v - h)
            end
            if plus !== nothing && minus !== nothing
                J[:, column] = (plus.residual .- minus.residual) ./ (2.0 * h)
            elseif plus !== nothing
                J[:, column] = (plus.residual .- trial.residual) ./ h
            elseif minus !== nothing
                J[:, column] = (trial.residual .- minus.residual) ./ h
            else
                jacobian_ok = false
                break
            end
        end

        steps = Tuple{Float64,Float64}[]
        if jacobian_ok && all(isfinite, J)
            determinant = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
            jscale = maximum(abs, J)
            if abs(determinant) > 1.0e-12 * max(1.0, jscale^2)
                r1, r2 = trial.residual
                du = (J[2, 2] * r1 - J[1, 2] * r2) / determinant
                dv = (-J[2, 1] * r1 + J[1, 1] * r2) / determinant
                push!(steps, (du, dv))
            end
        end

        # A successive-substitution direction supplies a fallback when the
        # Newton Jacobian is poorly conditioned.
        rmax = maximum(trial.residual)
        logS = rmax + log(sum(trial.y .* exp.(trial.residual .- rmax)))
        vtarget = log(x[1]) - log(x[2]) +
                  trial.lL[1] - trial.lV[1] -
                  trial.lL[2] + trial.lV[2]
        push!(steps, (-logS, v - vtarget))

        accepted = false
        for (du_raw, dv_raw) in steps
            (isfinite(du_raw) && isfinite(dv_raw)) || continue
            scale = max(1.0, abs(du_raw) / 1.5, abs(dv_raw) / 2.5)
            du, dv = du_raw / scale, dv_raw / scale
            for backtrack in 0:15
                alpha = 0.5^backtrack
                unew, vnew = u - alpha * du, v - alpha * dv
                candidate = _bubble_trial(model, T, x, cL, branchesL,
                                          unew, vnew)
                if candidate !== nothing &&
                   _residual_norm(candidate) < nr * (1.0 - 1.0e-4 * alpha)
                    u, v, trial = unew, vnew, candidate
                    accepted = true
                    break
                end
            end
            accepted && break
        end
        accepted || return nothing
    end
    nothing
end

function _add_start!(starts, u, v)
    (isfinite(u) && isfinite(v)) || return
    if !any(s -> abs(s[1] - u) < 1.0e-8 &&
                 abs(s[2] - v) < 1.0e-8, starts)
        push!(starts, (Float64(u), Float64(v)))
    end
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point. Pure-fluid input and binary pure
endpoints are also supported. Pressure and composition are solved from
component fugacity equality. Failure returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    x = _composition(x_liquid, length(model.m))
    n = length(x)
    active = findall(t -> t > 0.0, x)

    if length(active) == 1
        submodel = _single_model(model, active[1])
        c = _context(submodel, T, [1.0])
        sat = _saturation(c, _branches(c))
        sat === nothing &&
            return _failed_bubble(n, "no resolved pure-fluid saturation state")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho, converged=true,
                fugacity_error=abs(sat.difference), message="converged")
    end

    cL = _context(model, T, x)
    branchesL = _branches(cL)
    isempty(branchesL) &&
        return _failed_bubble(n, "no admissible liquid density branch")

    pure_sat = Any[nothing, nothing]
    pure_context = Any[nothing, nothing]
    for i in 1:2
        submodel = _single_model(model, i)
        ci = _context(submodel, T, [1.0])
        pure_context[i] = ci
        pure_sat[i] = _saturation(ci, _branches(ci))
    end

    starts = Tuple{Float64,Float64}[]
    logp = zeros(2)
    for i in 1:2
        logp[i] = pure_sat[i] === nothing ?
                  log(GAS_CONSTANT * T / pure_context[i].scale) + log(0.03) :
                  log(pure_sat[i].P)
    end
    lp1 = log(x[1]) + logp[1]
    lp2 = log(x[2]) + logp[2]
    lpmax = max(lp1, lp2)
    uguess = lpmax + log(exp(lp1 - lpmax) + exp(lp2 - lpmax))
    vguess = lp1 - lp2
    _add_start!(starts, uguess, vguess)

    v0 = log(x[1]) - log(x[2])
    direction = model.m[1] * model.epsilon[1] <=
                model.m[2] * model.epsilon[2] ? 1.0 : -1.0
    venriched = v0 + 2.0 * direction

    pseudo = _saturation(cL, branchesL)
    if pseudo !== nothing
        _add_start!(starts, log(pseudo.P), vguess)
        _add_start!(starts, log(pseudo.P), v0)
        _add_start!(starts, log(pseudo.P), venriched)
    end
    _add_start!(starts, uguess, venriched)
    _add_start!(starts, uguess, v0)

    voptions = [vguess, venriched, v0, log(0.1 / 0.9), 0.0, log(0.9 / 0.1)]
    for i in 1:2
        if pure_sat[i] !== nothing
            for v in (vguess, venriched)
                _add_start!(starts, log(pure_sat[i].P), v)
            end
        end
    end

    logscale = log(GAS_CONSTANT * T / cL.scale)
    for power in (-2.0, -1.5, -1.0, -3.0, -4.0, -6.0, -8.0, -10.0, -0.5)
        u = logscale + power * log(10.0)
        for v in voptions
            _add_start!(starts, u, v)
        end
    end
    if branchesL[end].p_lo > 0.0
        for factor in (1.01, 1.1, 1.5)
            for v in (vguess, venriched, v0)
                _add_start!(starts, log(branchesL[end].p_lo) + log(factor), v)
            end
        end
    end

    for (u, v) in starts
        initial = _bubble_trial(model, T, x, cL, branchesL, u, v)
        initial === nothing && continue
        # An identical homogeneous state is a trivial algebraic solution,
        # not a bubble point.
        if abs(log(initial.liquid.rho) - log(initial.vapor.rho)) < 1.0e-9 &&
           maximum(abs.(initial.y .- x)) < 1.0e-8
            continue
        end
        result = _bubble_newton(model, T, x, cL, branchesL, u, v;
                                initial=initial)
        if result !== nothing
            return (P_Pa=result.P, y_vapor=copy(result.y),
                    rho_liquid_mol_m3=result.liquid.rho,
                    rho_vapor_mol_m3=result.vapor.rho,
                    converged=true, fugacity_error=_residual_norm(result),
                    message="converged")
        end
    end

    _failed_bubble(n, "bubble iteration failed or no distinct vapor-liquid state was resolved")
end