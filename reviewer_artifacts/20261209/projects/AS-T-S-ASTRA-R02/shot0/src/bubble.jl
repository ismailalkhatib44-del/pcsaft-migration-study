const BUBBLE_TOL = 2.0e-8

function _bubble_failure(message="No distinct liquid-vapor equilibrium converged; the state may be single phase or near critical.")
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

_softplus(z) = max(z, 0.0) + log1p(exp(-abs(z)))

function _vapor_composition(v)
    logy1 = -_softplus(-v)
    logy2 = -_softplus(v)
    return [exp(logy1), exp(logy2)], (logy1, logy2)
end

function _logsumexp2(a, b)
    z = max(a, b)
    return z + log(exp(a-z)+exp(b-z))
end

# u = log(P); v = log(y1/y2). Positivity and composition normalization
# are imposed by coordinates rather than by clipping mole fractions.
function _bubble_evaluate(T, x, p, liquid_context, liquid_turns, u, v)
    isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 700.0 ||
        return nothing
    P = exp(u)
    y, logy = _vapor_composition(v)
    liquid_roots = _density_roots(liquid_context, P, liquid_turns)
    isempty(liquid_roots) && return nothing
    rhoL = last(liquid_roots)
    vapor_context = _prepare(T, y, p)
    vapor_turns = _spinodals(vapor_context)
    vapor_roots = _density_roots(vapor_context, P, vapor_turns)
    isempty(vapor_roots) && return nothing
    rhoV = first(vapor_roots)

    # The identical-phase solution satisfies the equations at every P.
    # It is excluded explicitly, including during line searches.
    rhoL/rhoV > 1.0001 || return nothing
    qL = _root_values(liquid_context, P, rhoL)
    qV = _root_values(vapor_context, P, rhoV)
    lpL = _lnphi(T, rhoL, x, p, qL)
    lpV = _lnphi(T, rhoV, y, p, qV)
    F = (log(x[1])+lpL[1]-logy[1]-lpV[1],
         log(x[2])+lpL[2]-logy[2]-lpV[2])
    all(isfinite, F) || return nothing
    return (P=P, y=y, logy=logy, rhoL=rhoL, rhoV=rhoV, F=F,
            norm=max(abs(F[1]), abs(F[2])))
end

function _try_bubble(T, x, p, lc, lt, u, v)
    try
        return _bubble_evaluate(T, x, p, lc, lt, u, v)
    catch err
        if err isa ConvergenceError || err isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _bubble_result(e)
    return (P_Pa=e.P, y_vapor=e.y/sum(e.y),
            rho_liquid_mol_m3=e.rhoL, rho_vapor_mol_m3=e.rhoV,
            fugacity_log_residual=e.norm, converged=true,
            message="Distinct mechanically stable liquid and vapor roots satisfy component fugacity equality.")
end

function _newton_bubble(T, x, p, lc, lt, u0, v0)
    u, v = u0, v0
    e = _try_bubble(T, x, p, lc, lt, u, v)
    e === nothing && return nothing
    h = 1.0e-4

    for iteration in 1:45
        e.norm <= BUBBLE_TOL && return e
        eu = _try_bubble(T, x, p, lc, lt, u+h, v)
        if eu === nothing
            eu = _try_bubble(T, x, p, lc, lt, u-h, v)
            eu === nothing && return nothing
            j11 = (e.F[1]-eu.F[1])/h
            j21 = (e.F[2]-eu.F[2])/h
        else
            j11 = (eu.F[1]-e.F[1])/h
            j21 = (eu.F[2]-e.F[2])/h
        end
        ev = _try_bubble(T, x, p, lc, lt, u, v+h)
        if ev === nothing
            ev = _try_bubble(T, x, p, lc, lt, u, v-h)
            ev === nothing && return nothing
            j12 = (e.F[1]-ev.F[1])/h
            j22 = (e.F[2]-ev.F[2])/h
        else
            j12 = (ev.F[1]-e.F[1])/h
            j22 = (ev.F[2]-e.F[2])/h
        end
        det = j11*j22-j12*j21
        isfinite(det) && abs(det) > 1.0e-13 || return nothing
        du = (-e.F[1]*j22+j12*e.F[2])/det
        dv = (-j11*e.F[2]+j21*e.F[1])/det
        all(isfinite, (du, dv)) || return nothing
        scale = max(1.0, abs(du)/1.5, abs(dv)/4.0)
        du /= scale
        dv /= scale

        accepted = false
        step = 1.0
        for attempt in 1:15
            unew, vnew = u+step*du, v+step*dv
            enew = _try_bubble(T, x, p, lc, lt, unew, vnew)
            if enew !== nothing &&
               (enew.norm < e.norm*(1.0-1.0e-4*step) ||
                enew.norm <= BUBBLE_TOL)
                u, v, e = unew, vnew, enew
                accepted = true
                break
            end
            step /= 2.0
        end
        accepted || return nothing
    end
    return e.norm <= BUBBLE_TOL ? e : nothing
end

# At fixed pressure, solve vapor composition by successive substitution.
# The remaining scalar equation is sum(x_i*phiL_i/phiV_i) = 1.
function _iterate_vapor(T, x, p, lc, lt, u, vstart)
    v = vstart
    for iteration in 1:45
        e = _try_bubble(T, x, p, lc, lt, u, v)
        e === nothing && return nothing
        difference = e.F[1]-e.F[2]
        if abs(difference) <= 1.0e-9
            f = _logsumexp2(e.logy[1]+e.F[1], e.logy[2]+e.F[2])
            return (u=u, v=v, f=f, e=e)
        end
        v += clamp(0.8*difference, -6.0, 6.0)
    end
    return nothing
end

function _bracket_bubble(T, x, p, lc, lt, left, right)
    lo, hi = left, right
    for iteration in 1:75
        u = (lo.u+hi.u)/2.0
        v = (lo.v+hi.v)/2.0
        mid = _iterate_vapor(T, x, p, lc, lt, u, v)
        mid === nothing && return nothing
        mid.e.norm <= BUBBLE_TOL && return mid.e
        if signbit(mid.f) == signbit(lo.f)
            lo = mid
        else
            hi = mid
        end
    end
    return nothing
end

function _single_component(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1,1))
end

function _bubble_point(T, x, p)
    lc = _prepare(T, x, p)
    lt = _spinodals(lc)
    mixture_estimate = _equal_g_pressure(lc, lt)

    if x[1] == 0.0 || x[2] == 0.0
        mixture_estimate === nothing &&
            return _bubble_failure("No pure-component saturation state was established at this temperature.")
        s = mixture_estimate
        return (P_Pa=s.P, y_vapor=copy(x),
                rho_liquid_mol_m3=s.rhoL,
                rho_vapor_mol_m3=s.rhoV,
                fugacity_log_residual=abs(s.gap),
                converged=true, message="Pure-composition saturation endpoint.")
    end

    vx = log(x[1])-log(x[2])
    seeds = Tuple{Float64,Float64}[]
    if mixture_estimate !== nothing
        push!(seeds, (log(mixture_estimate.P), vx))
        solution = _newton_bubble(T, x, p, lc, lt, seeds[1]...)
        solution !== nothing && return _bubble_result(solution)
    end

    # These estimates are computed from the EOS, not from a component-name
    # database. A pressure scale is used if a pure component is supercritical.
    estimates = Vector{Float64}(undef, 2)
    for i in 1:2
        pure = _single_component(p, i)
        pc = _prepare(T, [1.0], pure)
        pt = _spinodals(pc)
        psat = _equal_g_pressure(pc, pt)
        estimates[i] = psat === nothing ? R*T/(20.0*pc.vol) : psat.P
    end
    P0 = sum(x .* estimates)
    isfinite(P0) && P0 > 0.0 ||
        return _bubble_failure("Could not construct a finite initial pressure.")
    vr = log(x[1])+log(estimates[1])-log(x[2])-log(estimates[2])
    push!(seeds, (log(P0), vr))
    push!(seeds, (log(P0), vx))
    if mixture_estimate !== nothing
        push!(seeds, (log(mixture_estimate.P), vr))
    end
    for factor in (0.35, 2.0, 0.1, 5.0)
        push!(seeds, (log(P0)+log(factor), vr))
    end
    base_u = mixture_estimate === nothing ? log(P0) : log(mixture_estimate.P)
    for shift in (-2.0, 2.0, -5.0, 5.0)
        push!(seeds, (base_u, vx+shift))
    end
    for (u, v) in seeds
        solution = _newton_bubble(T, x, p, lc, lt, u, v)
        solution !== nothing && return _bubble_result(solution)
    end

    # Independent fallback: scan and bracket the scalar bubble residual.
    previous = nothing
    vstart = vr
    ulo = clamp(log(P0)-11.5, -650.0, 650.0)
    uhi = clamp(log(P0)+6.9, -650.0, 650.0)
    for u in range(ulo, uhi, length=49)
        current = _iterate_vapor(T, x, p, lc, lt, u, vstart)
        if current === nothing
            previous = nothing
            vstart = vr
            continue
        end
        current.e.norm <= BUBBLE_TOL && return _bubble_result(current.e)
        if previous !== nothing &&
           signbit(previous.f) != signbit(current.f)
            solution = _bracket_bubble(T, x, p, lc, lt, previous, current)
            solution !== nothing && return _bubble_result(solution)
        end
        previous = current
        vstart = current.v
    end
    return _bubble_failure()
end