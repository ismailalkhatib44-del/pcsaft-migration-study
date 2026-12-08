# Included inside GrossPCSAFT.

function _bisect_zero(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0 && return left
    fr == 0 && return right
    signbit(fl) != signbit(fr) ||
        error("root is not bracketed")
    for _ in 1:110
        mid = (left + right) / 2
        (mid == left || mid == right) && return mid
        fm = f(mid)
        isfinite(fm) || error("nonfinite root residual")
        fm == 0 && return mid
        if signbit(fl) == signbit(fm)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return (left + right) / 2
end

# Locate increasing-pressure intervals using spinodal boundaries.
# Combining a logarithmic dilute grid and a dense linear grid avoids
# relying on a single liquid/vapor Newton starting guess.
function _branches(c)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(1.0e-3); length=75)),
        collect(range(1.0e-3, ETA_MAX; length=650)),
    )))
    spins = Float64[]
    last_eta = grid[1]
    last_slope = _pressure_slope(c, last_eta)
    isfinite(last_slope) || error("nonfinite pressure derivative")
    for eta in grid[2:end]
        slope = _pressure_slope(c, eta)
        isfinite(slope) || error("nonfinite pressure derivative")
        if slope == 0
            push!(spins, eta)
        elseif last_slope != 0 && signbit(slope) != signbit(last_slope)
            push!(spins, _bisect_zero(t -> _pressure_slope(c, t),
                                     last_eta, eta))
        end
        last_eta = eta
        last_slope = slope
    end
    bounds = sort!(unique(vcat([0.0], spins, [ETA_MAX])))
    branches = NamedTuple[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        if hi > lo && _pressure_slope(c, (lo + hi) / 2) > 0
            pl = _pressure_eta(c, lo)
            ph = _pressure_eta(c, hi)
            all(isfinite, (pl, ph)) || error("nonfinite branch pressure")
            ph > pl && push!(branches,
                             (lo=lo, hi=hi, p_lo=pl, p_hi=ph))
        end
    end
    return branches
end

function _root_tolerance(c, pressure, eta)
    # The second term accounts for cancellation in dense-liquid pressure.
    return 1.0e-11 * pressure +
           256 * eps(Float64) * c.punit * max(eta, 1.0e-300)
end

function _root_on_branch(c, pressure, branch)
    branch.p_lo <= pressure <= branch.p_hi ||
        error("requested pressure is outside the density branch")
    lo, hi = branch.lo, branch.hi
    eta = pressure / c.punit
    if !(lo < eta < hi)
        eta = (lo + hi) / 2
    end
    best_eta = eta
    best_error = Inf
    for _ in 1:130
        value = _pressure_eta(c, eta) - pressure
        isfinite(value) || error("nonfinite density residual")
        if abs(value) < best_error
            best_error = abs(value)
            best_eta = eta
        end
        if abs(value) <= _root_tolerance(c, pressure, eta)
            return eta
        end
        if value > 0
            hi = eta
        else
            lo = eta
        end
        slope = _pressure_slope(c, eta)
        candidate = slope > 0 ? eta - value / slope : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2
        end
        if candidate == eta || candidate == lo || candidate == hi
            break
        end
        eta = candidate
    end
    if best_error <= 10 * _root_tolerance(c, pressure, best_eta)
        return best_eta
    end
    error("density solve failed to meet its pressure tolerance")
end

function _density_roots(c, pressure)
    roots = Float64[]
    for branch in _branches(c)
        if branch.p_lo <= pressure <= branch.p_hi
            eta = _root_on_branch(c, pressure, branch)
            if _pressure_slope(c, eta) > 0
                if isempty(roots) || abs(eta - roots[end]) > 1.0e-12
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _gibbs_at_pressure(c, eta, pressure)
    a, z = _helmholtz_z(c, eta)
    # Using the target pressure in log(Z) is better conditioned for a
    # dense root whose pressure is a small difference of large terms.
    target_z = pressure / (c.punit * eta)
    return a + z - 1 - log(target_z)
end

function _bubble_failure(x, message)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Pure-fluid saturation, also used for binary composition endpoints.
function _pure_saturation(T, p)
    x = [1.0]
    c = _prepare(T, x, p)
    branches = _branches(c)
    length(branches) >= 2 || return nothing
    vapor = first(branches)
    liquid = last(branches)
    low = max(c.punit * 1.0e-25,
              liquid.p_lo > 0 ? liquid.p_lo * (1 + 1.0e-9) : 0.0)
    high = vapor.p_hi * (1 - 1.0e-9)
    0 < low < high || return nothing

    function coexistence(logp)
        pressure = exp(logp)
        ev = _root_on_branch(c, pressure, vapor)
        el = _root_on_branch(c, pressure, liquid)
        residual = _gibbs_at_pressure(c, el, pressure) -
                   _gibbs_at_pressure(c, ev, pressure)
        return residual, el, ev
    end

    ll, lh = log(low), log(high)
    fl, _, _ = coexistence(ll)
    fh, _, _ = coexistence(lh)
    isfinite(fl) && isfinite(fh) || return nothing
    signbit(fl) != signbit(fh) || return nothing
    for iteration in 1:110
        lm = (ll + lh) / 2
        fm, el, ev = coexistence(lm)
        if abs(fm) < 2.0e-10
            rl, rv = _density(c, el), _density(c, ev)
            rl > rv * (1 + 1.0e-5) || return nothing
            return (P_Pa=exp(lm), y_vapor=[1.0],
                    rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
                    fugacity_log_residual=abs(fm),
                    iterations=iteration, converged=true)
        end
        if signbit(fl) == signbit(fm)
            ll = lm
            fl = fm
        else
            lh = lm
        end
    end
    return nothing
end

function _binary_composition(logratio)
    if logratio >= 0
        v = exp(-logratio)
        return [1 / (1 + v), v / (1 + v)]
    else
        v = exp(logratio)
        return [v / (1 + v), 1 / (1 + v)]
    end
end

# Unknowns are log(rho_liquid), log(rho_vapor), and log(y1/y2).
# Chemical potentials are used without log(Z), so negative-pressure
# intermediate iterates do not introduce logarithmic domain errors.
function _equilibrium_point(T, x, p, q, pressure_scale)
    all(isfinite, q) || return nothing
    abs(q[1]) < 650 && abs(q[2]) < 650 && abs(q[3]) < 650 ||
        return nothing
    rl, rv = exp(q[1]), exp(q[2])
    rl > rv * (1 + 1.0e-5) || return nothing
    y = _binary_composition(q[3])
    all(v -> v > 0, y) || return nothing

    cl = _prepare(T, x, p)
    cv = _prepare(T, y, p)
    el = rl * NUMBER_FACTOR * cl.q[4]
    ev = rv * NUMBER_FACTOR * cv.q[4]
    0 < el < ETA_MAX && 0 < ev < ETA_MAX || return nothing

    liquid = _chemical(T, rl, x, p)
    vapor = _chemical(T, rv, y, p)
    pl = rl * R * T * liquid.z
    pv = rv * R * T * vapor.z
    chem = [log(x[i]) + log(rl) + liquid.mu[i] -
            log(y[i]) - log(rv) - vapor.mu[i] for i in 1:2]
    f = [(pl - pv) / pressure_scale, chem[1], chem[2]]
    all(isfinite, f) && all(isfinite, (pl, pv)) || return nothing
    return (f=f, pl=pl, pv=pv, rl=rl, rv=rv, y=y,
            cl=cl, cv=cv, el=el, ev=ev)
end

function _bubble_newton(T, x, p, rho_l, rho_v, y)
    q = [log(rho_l), log(rho_v), log(y[1]) - log(y[2])]
    scale = R * T * rho_l
    for iteration in 1:100
        point = _equilibrium_point(T, x, p, q, scale)
        point === nothing && return nothing
        merit = maximum(abs, point.f)
        pressure = (point.pl + point.pv) / 2
        if merit < 2.0e-10 && pressure > 0
            pres = abs(point.pl - point.pv) / pressure
            if pres < 2.0e-8 &&
               _pressure_slope(point.cl, point.el) > 0 &&
               _pressure_slope(point.cv, point.ev) > 0
                yy = point.y / sum(point.y)
                return (
                    P_Pa=pressure, y_vapor=yy,
                    rho_liquid_mol_m3=point.rl,
                    rho_vapor_mol_m3=point.rv,
                    pressure_residual=pres,
                    fugacity_log_residual=maximum(abs, point.f[2:3]),
                    iterations=iteration, converged=true,
                )
            end
        end

        jacobian = zeros(3, 3)
        for j in 1:3
            h = 2.0e-5
            qp, qm = copy(q), copy(q)
            qp[j] += h
            qm[j] -= h
            plus = _equilibrium_point(T, x, p, qp, scale)
            minus = _equilibrium_point(T, x, p, qm, scale)
            if plus !== nothing && minus !== nothing
                jacobian[:, j] = (plus.f - minus.f) / (2 * h)
            elseif plus !== nothing
                jacobian[:, j] = (plus.f - point.f) / h
            elseif minus !== nothing
                jacobian[:, j] = (point.f - minus.f) / h
            else
                return nothing
            end
        end
        all(isfinite, jacobian) || return nothing

        accepted = false
        # Try Newton first, then regularized least-squares directions.
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            direction = try
                if damping == 0
                    -(jacobian \ point.f)
                else
                    -((jacobian' * jacobian + damping * I) \
                      (jacobian' * point.f))
                end
            catch
                nothing
            end
            direction === nothing && continue
            all(isfinite, direction) || continue
            limiter = max(1.0, abs(direction[1]) / 0.7,
                          abs(direction[2]) / 0.9,
                          abs(direction[3]) / 2.5)
            direction /= limiter
            step = 1.0
            for _ in 1:22
                trial_q = q + step * direction
                trial = _equilibrium_point(T, x, p, trial_q, scale)
                if trial !== nothing &&
                   maximum(abs, trial.f) < merit * (1 - 1.0e-4 * step)
                    q = trial_q
                    accepted = true
                    break
                end
                step /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence from equal pressures
and equal component chemical potentials. Explicit parameters determine
all initialization and equations. Composition endpoints use a pure-fluid
saturation solve. Failure returns converged=false and NaN densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))

    active = findall(v -> v > 0, x)
    if length(active) == 1
        i = active[1]
        pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]],
                          zeros(1, 1))
        result = _pure_saturation(T, pure)
        result === nothing &&
            return _bubble_failure(x, "no distinct pure-fluid coexistence found")
        return merge(result, (y_vapor=copy(x),))
    end

    c = _prepare(T, x, p)
    branches = _branches(c)
    isempty(branches) &&
        return _bubble_failure(x, "no mechanically stable liquid branch")

    liquid_branch = last(branches)
    base_eta = 0.42
    if length(branches) >= 2
        seed_pressure = max(liquid_branch.p_lo + 0.02 * c.punit,
                            1.0e-6 * c.punit)
        if liquid_branch.p_lo < seed_pressure < liquid_branch.p_hi
            base_eta = _root_on_branch(c, seed_pressure, liquid_branch)
        end
    end

    liquid_seeds = unique([
        base_eta,
        clamp(base_eta + 0.04, 0.12, 0.66),
        clamp(base_eta - 0.04, 0.12, 0.66),
        0.45, 0.35, 0.55, 0.25,
    ])

    for eta in liquid_seeds
        rho_l = _density(c, eta)
        liquid = _chemical(T, rho_l, x, p)
        # x_i * RT * rho_l * exp(mu_i^res) is the liquid fugacity.
        logf = [log(x[i]) + log(R * T * rho_l) + liquid.mu[i]
                for i in 1:2]
        all(isfinite, logf) || continue
        largest = maximum(logf)
        logtotal = largest + log(sum(exp.(logf .- largest)))
        -650 < logtotal < 650 || continue
        y = exp.(logf .- logtotal)
        all(v -> v > 0, y) || continue
        y /= sum(y)
        estimated_pressure = exp(logtotal)

        vapor_context = _prepare(T, y, p)
        vapor_branches = _branches(vapor_context)
        isempty(vapor_branches) && continue
        vapor_branch = first(vapor_branches)
        vapor_branch.p_hi > 0 || continue

        for factor in (1.0, 0.4, 1.8)
            pv = max(min(factor * estimated_pressure,
                         0.98 * vapor_branch.p_hi),
                     vapor_context.punit * 1.0e-20)
            vapor_branch.p_lo <= pv <= vapor_branch.p_hi || continue
            vapor_eta = _root_on_branch(vapor_context, pv, vapor_branch)
            rho_v = _density(vapor_context, vapor_eta)
            if rho_v >= 0.8 * rho_l
                rho_v = min(0.15 * rho_l, pv / (R * T))
            end
            rho_v > 0 || continue
            result = _bubble_newton(T, x, p, rho_l, rho_v, y)
            result !== nothing && return result
        end
    end

    return _bubble_failure(
        x,
        "coexistence solver did not find distinct mechanically stable phases",
    )
end