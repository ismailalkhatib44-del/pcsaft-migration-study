_logsum2(a, b) = max(a, b) + log(exp(a - max(a, b)) + exp(b - max(a, b)))

function _binary_from_logit(t)
    if t >= 0
        z = exp(-t)
        return [1 / (1 + z), z / (1 + z)]
    else
        z = exp(t)
        return [z / (1 + z), 1 / (1 + z)]
    end
end

# Unknowns are log(rho_L), log(rho_V), and log(y1/y2).
# Chemical potentials are evaluated relative to ideal gas at the same
# density. Hence equality uses log(rho*x) + mu_res/(RT).
# Intermediate tensile states are allowed, avoiding a log(P) singularity.
function _bubble_residual(q, cl, p)
    all(isfinite, q) || return nothing
    abs(q[1]) < 600 && abs(q[2]) < 600 && abs(q[3]) < 650 ||
        return nothing
    q[1] - q[2] > log1p(1.0e-6) || return nothing
    rl, rv = exp(q[1]), exp(q[2])
    y = _binary_from_logit(q[3])
    cv = _context(cl.T, y, p)
    el, ev = rl * cl.factor, rv * cv.factor
    0 < el < 0.9999 && 0 < ev < 0.9999 || return nothing
    l = _chemical(cl, rl, p)
    v = _chemical(cv, rv, p)
    ratio = rl / rv
    f = [ratio * l.Z - v.Z,
         q[1] - q[2] + log(cl.x[1]) - log(y[1]) + l.mu[1] - v.mu[1],
         q[1] - q[2] + log(cl.x[2]) - log(y[2]) + l.mu[2] - v.mu[2]]
    all(isfinite, f) || return nothing
    return f
end

function _bubble_newton(cl, p, initial; maxiter=100)
    q = copy(initial)
    f = _bubble_residual(q, cl, p)
    f === nothing && return nothing
    for iteration in 1:maxiter
        maximum(abs.(f)) < 2.0e-9 &&
            return (q=q, iterations=iteration)
        J = zeros(3, 3)
        h = 1.0e-5
        for j in 1:3
            qp, qm = copy(q), copy(q)
            qp[j] += h
            qm[j] -= h
            fp = _bubble_residual(qp, cl, p)
            fm = _bubble_residual(qm, cl, p)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp - fm) / (2 * h)
            elseif fp !== nothing
                J[:, j] = (fp - f) / h
            elseif fm !== nothing
                J[:, j] = (f - fm) / h
            else
                return nothing
            end
        end
        step = try
            -(J \ f)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]), abs(step[2]) / 2,
                    abs(step[3]) / 4)
        step /= scale
        merit = dot(f, f)
        accepted = false
        lambda = 1.0
        for trial in 1:26
            nextq = q + lambda * step
            nextf = _bubble_residual(nextq, cl, p)
            if nextf !== nothing &&
               (dot(nextf, nextf) < merit * (1 - 1.0e-4 * lambda) ||
                maximum(abs.(nextf)) < 2.0e-9)
                q, f = nextq, nextf
                accepted = true
                break
            end
            lambda *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_candidate(cl, p, solution)
    q = solution.q
    rl, rv = exp(q[1]), exp(q[2])
    y = _binary_from_logit(q[3])
    cv = _context(cl.T, y, p)
    l = _chemical(cl, rl, p)
    v = _chemical(cv, rv, p)
    pl, pv = rl * R * cl.T * l.Z, rv * R * cl.T * v.Z
    pl > 0 && pv > 0 || return nothing
    abs(pl - pv) <= 1.0e-7 * max(pl, pv) || return nothing
    _dq(cl, rl * cl.factor) > 0 &&
        _dq(cv, rv * cv.factor) > 0 || return nothing
    P = (pl + pv) / 2

    # Independently invert pressure and verify the requested phase branches.
    lr = _density_roots(cl, P * cl.factor / (R * cl.T))
    vr = _density_roots(cv, P * cv.factor / (R * cl.T))
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(log(lr[end].rho / rl)) < 2.0e-5 || return nothing
    abs(log(vr[1].rho / rv)) < 2.0e-5 || return nothing
    rl, rv = lr[end].rho, vr[1].rho
    rl > rv * (1 + 1.0e-6) || return nothing
    l = _chemical(cl, rl, p)
    v = _chemical(cv, rv, p)
    lnphil = l.mu .- log(l.Z)
    lnphiv = v.mu .- log(v.Z)
    residual = log.(cl.x) + lnphil - log.(y) - lnphiv
    maximum(abs.(residual)) < 2.0e-7 || return nothing
    return (P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rl, rho_vapor_mol_m3=rv,
            lnphi_liquid=lnphil, lnphi_vapor=lnphiv,
            fugacity_log_residual=maximum(abs.(residual)),
            iterations=solution.iterations, converged=true)
end

function _ideal_vapor_seed(cl, p, eta)
    rl = eta / cl.factor
    l = _chemical(cl, rl, p)
    logs = log.(cl.x) + l.mu
    all(isfinite, logs) || return nothing
    total = _logsum2(logs[1], logs[2])
    logrv = min(log(rl) + total, log(rl) + log(0.2))
    logrv = max(logrv, log(rl) - 35)
    return [log(rl), logrv, logs[1] - logs[2]]
end

"""
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Isothermal binary bubble point. Return pressure (Pa), normalized vapor
composition, liquid/vapor molar densities, and convergence status.
Pure endpoints use a pure-fluid saturation calculation.

The solver requires separated, mechanically stable vapor and liquid roots
and verifies both component fugacities. Failure, including absence of a
resolved two-phase solution, raises an ErrorException.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameters"))
    x = _composition(x_liquid, 2)
    masses = _positive_vector(molar_mass_g_mol, "molar masses")
    length(masses) == 2 ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    cl = _context(T, x, p)
    knots = _phase_knots(cl)
    sat = _saturation_seed(cl, knots)

    if any(t -> t == 0, x)
        sat === nothing &&
            throw(ErrorException("no separated pure-endpoint saturation found"))
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho,
                fugacity_log_residual=abs(_gibbs(sat.liquid) - _gibbs(sat.vapor)),
                iterations=0, converged=true)
    end

    seeds = Vector{Float64}[]
    logitx = log(x[1]) - log(x[2])
    if sat !== nothing
        rl, rv = sat.liquid.rho, sat.vapor.rho
        l = _chemical(cl, rl, p)
        v = _chemical(cl, rv, p)
        logs = log.(x) + l.mu - v.mu
        push!(seeds, [log(rl), log(rv), logs[1] - logs[2]])
        push!(seeds, [log(rl), log(rv), logitx])
        s = _ideal_vapor_seed(cl, p, sat.liquid.eta)
        s !== nothing && push!(seeds, s)
    end

    lowroots = _density_roots(cl, 1.0e-8, knots)
    if length(lowroots) >= 2
        s = _ideal_vapor_seed(cl, p, lowroots[end].eta)
        s !== nothing && push!(seeds, s)
    end

    # Parameterized fallback estimates; no compound identities or stored
    # equilibrium data enter either the model or its initialization.
    for eta in (0.40, 0.30, 0.50, 0.20, 0.60)
        s = _ideal_vapor_seed(cl, p, eta)
        s === nothing && continue
        push!(seeds, s)
        push!(seeds, [s[1], s[2] - 1.5, s[3]])
        push!(seeds, [s[1], s[1] + log(0.03), logitx])
    end

    for initial in seeds
        solution = _bubble_newton(cl, p, initial)
        solution === nothing && continue
        candidate = _bubble_candidate(cl, p, solution)
        candidate === nothing && continue
        return merge(candidate,
            (rho_liquid_mass_kg_m3=candidate.rho_liquid_mol_m3 *
                 dot(x, masses) * 1.0e-3,
             rho_vapor_mass_kg_m3=candidate.rho_vapor_mol_m3 *
                 dot(candidate.y_vapor, masses) * 1.0e-3))
    end
    throw(ErrorException(
        "no separated, mechanically stable binary bubble point converged; " *
        "the temperature/composition may have no bubble point or the numerical search may have failed"))
end