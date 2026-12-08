# Bubble points are obtained from equality of the two chemical potentials.
# Independent variables are log vapor molar density and vapor log odds.
# The liquid density is eliminated by inversion of its pressure branch.

@inline function _fractions(u)
    if u >= 0.0
        t = exp(-u)
        return (1.0/(1.0+t), t/(1.0+t))
    else
        t = exp(u)
        return (t/(1.0+t), 1.0/(1.0+t))
    end
end

@inline function _diffusion_stable(p, x)
    # Curvature of the total molar Gibbs energy at fixed T and P,
    # multiplied by x1*x2. The ideal contribution is one.
    return p.D > 0.0 &&
        1.0+x[1]*x[2]*(p.axx-p.E*p.E/p.D) > 0.0
end

function _bubble_trial(f, T, x, lm, branch, lv, u, endpoint)
    isfinite(lv) && isfinite(u) && -700.0 < lv < 700.0 ||
        return nothing
    if !endpoint && abs(u) > 700.0
        return nothing
    end

    y = endpoint ? x : _fractions(u)
    rv = exp(lv)
    vm = _mixture(f, T, y)
    ev = PACK*rv*vm.M3
    0.0 < ev < ETA_MAX || return nothing

    V = _point(f, T, y, rv)
    V.Z > 0.0 && V.D > 0.0 && isfinite(V.Z) || return nothing

    # P/(RT) is common to the liquid and vapor.
    pr = rv*V.Z
    target = pr*PACK*lm.M3
    el = _solve_branch(lm, branch, target)
    isfinite(el) || return nothing
    rl = el/(PACK*lm.M3)
    rl > rv*(1.0+1.0e-8) || return nothing

    L = _point(f, T, x, rl)
    L.D > 0.0 && isfinite(L.D) || return nothing

    # r is the y-weighted mean of the log fugacity residuals.
    # d is their difference. This form remains well scaled at low P.
    base = log(rl)-lv + L.a-V.a + L.Z-V.Z
    if endpoint
        r = base
        d = 0.0
    else
        r = base + (y[1]-x[1])*L.ax +
            y[1]*(log(x[1])-log(y[1])) +
            y[2]*(log(x[2])-log(y[2]))
        d = log(x[1])-log(x[2])-u + L.ax-V.ax
    end
    all(isfinite, (r,d)) || return nothing
    err = max(abs(r+y[2]*d), abs(r-y[1]*d))

    # Jacobian of the two chemical-potential residuals, transformed
    # with the current y weights held fixed during each Newton step.
    q = rv/rl
    t = y[1]*y[2]
    slope = L.E/L.D
    b = 1.0+(y[1]-x[1])*slope
    j11 = (q*b-1.0)*V.D
    j12 = q*b*V.E*t
    j21 = endpoint ? 0.0 : q*slope*V.D-V.E
    j22 = endpoint ? -1.0 : q*slope*V.E*t-1.0-t*V.axx

    gap = log(rl)-lv
    # Deflate the coincident-phase solution in the line search.
    merit = err/min(1.0, gap)

    return (
        r=r, d=d, err=err, merit=merit,
        j11=j11, j12=j12, j21=j21, j22=j22,
        rl=rl, rv=rv, y=y, L=L, V=V,
        P=pr*R*T, gap=gap
    )
end

function _verify_bubble(f, T, x, lm, trial)
    trial.err <= 2.0e-9 || return false
    trial.gap > 1.0e-5 || return false
    trial.P > 0.0 && isfinite(trial.P) || return false
    _diffusion_stable(trial.L, x) || return false
    _diffusion_stable(trial.V, trial.y) || return false

    # Reject roots from an interior isotherm branch.
    vm = _mixture(f, T, trial.y)
    vtarget = trial.P*(PACK*vm.M3)/(R*T)
    vroots = _roots(vm, _branches(vm), vtarget)
    isempty(vroots) && return false
    abs(first(vroots)-trial.V.eta) <=
        2.0e-7*max(trial.V.eta, 1.0e-12) || return false

    ltarget = trial.P*(PACK*lm.M3)/(R*T)
    lroots = _roots(lm, _branches(lm), ltarget)
    isempty(lroots) && return false
    abs(last(lroots)-trial.L.eta) <=
        2.0e-7*max(trial.L.eta, 1.0e-12) || return false

    return true
end

function _bubble_newton(f, T, x, lm, branch, lv, u, endpoint)
    current = _bubble_trial(f, T, x, lm, branch, lv, u, endpoint)
    current === nothing && return nothing

    for iteration in 1:70
        if current.err < 5.0e-11 && current.merit < 2.0e-8
            return _verify_bubble(f, T, x, lm, current) ? current : nothing
        end

        a, b = current.j11, current.j12
        c, d = current.j21, current.j22
        det = a*d-b*c
        isfinite(det) && abs(det) > 1.0e-15 || return nothing
        dv = (b*current.d-d*current.r)/det
        du = (c*current.r-a*current.d)/det
        isfinite(dv) && isfinite(du) || return nothing

        scale = max(1.0, abs(dv)/1.8, abs(du)/4.0)
        dv /= scale
        du /= scale
        accepted = false
        lambda = 1.0

        for backtrack in 1:25
            newlv = lv+lambda*dv
            newu = endpoint ? 0.0 : u+lambda*du
            candidate = _bubble_trial(
                f, T, x, lm, branch, newlv, newu, endpoint)
            if candidate !== nothing &&
               (candidate.merit < current.merit*(1.0-1.0e-4*lambda) ||
                candidate.err < 1.0e-12)
                lv, u = newlv, newu
                current = candidate
                accepted = true
                break
            end
            lambda *= 0.5
        end

        if !accepted
            return _verify_bubble(f, T, x, lm, current) ? current : nothing
        end
    end
    return _verify_bubble(f, T, x, lm, current) ? current : nothing
end

function _bubble_result(solution)
    return (
        P_Pa=solution.P,
        y_vapor=[solution.y[1], solution.y[2]],
        rho_liquid_mol_m3=solution.rl,
        rho_vapor_mol_m3=solution.rv,
        log_fugacity_residual=solution.err,
        converged=true
    )
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        log_fugacity_residual=Inf,
        converged=false
    )
end

# Construct pressure seeds from the liquid isotherm itself. No critical
# constants, vapor-pressure correlations or component identities are needed.
function _bubble_seeds(lm, branch)
    lower = max(0.0, branch.plo)
    upper = branch.phi
    seeds = Float64[]
    for offset in (1.0e-6, 0.002, 0.012, 0.035, 0.075,
                   0.15, 0.30, 0.60, 1.2)
        p = lower+offset
        if p < upper
            push!(seeds, p)
        end
    end
    for eta in (0.36, 0.30, 0.25, 0.21, 0.175, 0.14, 0.11, 0.08)
        if branch.lo < eta < branch.hi
            p = _scaled_pressure(lm, eta)
            if lower < p < upper && isfinite(p)
                push!(seeds, p)
            end
        end
    end
    if isempty(seeds) && upper > lower
        push!(seeds, 0.5*(lower+upper))
    end
    return seeds
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary vapor-liquid bubble point at fixed liquid
composition. Both pure endpoints of a binary parameter set are supported.
A failed search returns converged=false and NaN phase properties.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, f = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    f.n == 2 || throw(ArgumentError("bubble_point requires two components"))
    _pair(molar_mass_g_mol, f.n, "molar_mass_g_mol")

    lm = _mixture(f, T, x)
    branches = _branches(lm)
    isempty(branches) && return _bubble_failure()
    branch = last(branches)
    branch.phi > 0.0 || return _bubble_failure()
    endpoint = x[1] == 0.0 || x[2] == 0.0
    ux = endpoint ? 0.0 : log(x[1])-log(x[2])

    # A pure endpoint must have distinct mechanically stable branches.
    endpoint && length(branches) < 2 && return _bubble_failure()

    for target in _bubble_seeds(lm, branch)
        el = _solve_branch(lm, branch, target)
        isfinite(el) || continue
        rl = el/(PACK*lm.M3)
        L = _point(f, T, x, rl)

        # The zero-density vapor approximation gives
        # log(y1/y2) = log(x1/x2) + a_x(liquid).
        delta = clamp(L.ax, -100.0, 100.0)
        direction = delta >= 0.0 ? 1.0 : -1.0
        guesses = endpoint ? (0.0,) :
            (ux+delta, ux+0.5*delta, ux+1.5*delta,
             ux+2.0*direction, ux+0.4*direction,
             ux+5.0*direction, ux-1.0*direction)

        for u in guesses
            y = endpoint ? x : _fractions(u)
            vm = _mixture(f, T, y)
            vbranches = _branches(vm)
            isempty(vbranches) && continue
            vb = first(vbranches)
            vt = target*vm.M3/lm.M3

            # If the first trial pressure exceeds the vapor spinodal,
            # begin just below it provided the liquid still exists.
            if vt >= vb.phi
                vt = 0.95*vb.phi
            end
            vt > max(0.0, vb.plo) || continue
            ev = _solve_branch(vm, vb, vt)
            isfinite(ev) || continue
            rv = ev/(PACK*vm.M3)
            rv > 0.0 || continue

            solution = _bubble_newton(
                f, T, x, lm, branch, log(rv), u, endpoint)
            solution === nothing || return _bubble_result(solution)
        end
    end
    return _bubble_failure()
end