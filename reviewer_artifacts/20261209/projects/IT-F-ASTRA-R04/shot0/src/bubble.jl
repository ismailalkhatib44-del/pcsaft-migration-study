function bubble_failure(message)
    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

function component_model(model, k)
    Model([model.m[k]], [model.sigma[k]], [model.epsilon[k]], zeros(1, 1))
end

# Pure-fluid saturation is useful both for endpoint bubbles and for
# constructing parameter-based mixture starting guesses.
function pure_saturation(T, model)
    c = prepare(T, [1.0], model)
    sp = spinodals(c, T)
    length(sp) >= 2 || return nothing
    pmax = eta_info(c, T, sp[1]).P
    pmin = eta_info(c, T, sp[end]).P
    pmax > 0 || return nothing
    plo = max(pmax * 1e-12, 1e-10, pmin + 1e-9 * max(abs(pmin), pmax))
    phi = pmax * (1 - 1e-9)
    plo < phi || return nothing
    function difference(lp)
        P = exp(lp)
        rr = density_roots(c, T, P, sp)
        length(rr) >= 2 || return NaN
        gibbs_at_pressure(rr[end], T, P) - gibbs_at_pressure(rr[1], T, P)
    end
    lg = collect(range(log(plo), log(phi); length=65))
    prev = lg[1]
    fp = difference(prev)
    bracket = nothing
    for j in 2:length(lg)
        fj = difference(lg[j])
        if isfinite(fp) && isfinite(fj) &&
           (fp == 0 || fj == 0 || signbit(fp) != signbit(fj))
            bracket = (prev, lg[j])
            break
        end
        prev = lg[j]
        fp = fj
    end
    bracket === nothing && return nothing
    lp = bisect_scalar(difference, bracket[1], bracket[2])
    P = exp(lp)
    rr = density_roots(c, T, P, sp)
    length(rr) >= 2 || return nothing
    rr[end].rho > rr[1].rho * 1.0001 || return nothing
    abs(difference(lp)) < 1e-7 || return nothing
    (P=P, liquid=rr[end], vapor=rr[1])
end

function logistic(t)
    if t >= 0
        1 / (1 + exp(-t))
    else
        e = exp(t)
        e / (1 + e)
    end
end
logit(y) = log(y) - log1p(-y)

# Three unknowns: log molar liquid density, log molar vapor density,
# and the vapor-composition logit. Chemical potentials are evaluated
# directly at density, so Newton trials may cross P=0 without log(P).
function bubble_residual(T, x, model, cl, u)
    all(isfinite, u) || return nothing
    abs(u[1]) < 700 && abs(u[2]) < 700 && abs(u[3]) < 700 || return nothing
    rl, rv = exp(u[1]), exp(u[2])
    rl > rv * 1.000001 || return nothing
    y1 = logistic(u[3])
    0 < y1 < 1 || return nothing
    y = [y1, 1 - y1]
    cv = prepare(T, y, model)
    el = rl * NUMBER_DENSITY_FACTOR * cl.q[4]
    ev = rv * NUMBER_DENSITY_FACTOR * cv.q[4]
    0 < el < ETA_MAX && 0 < ev < ETA_MAX || return nothing
    sl = density_info(cl, T, rl)
    sv = density_info(cv, T, rv)
    all(isfinite, (sl.a, sl.Z, sl.D, sl.P, sv.a, sv.Z, sv.D, sv.P)) ||
        return nothing
    ml = chemical_potential(T, x, model, sl)
    mv = chemical_potential(T, y, model, sv)
    F = [
        sl.Z - (rv / rl) * sv.Z,
        u[1] - u[2] + log(x[1]) - log(y[1]) + ml[1] - mv[1],
        u[1] - u[2] + log(x[2]) - log(y[2]) + ml[2] - mv[2],
    ]
    all(isfinite, F) || return nothing
    (F=F, liquid=sl, vapor=sv, y=y)
end

function bubble_converged(s)
    pl, pv = s.liquid.P, s.vapor.P
    pl > 0 && pv > 0 &&
    s.liquid.D > 0 && s.vapor.D > 0 &&
    s.liquid.rho > s.vapor.rho * 1.0001 &&
    maximum(abs.(s.F)) < 2e-9 &&
    abs(pl - pv) <= max(1e-6, 2e-8 * max(pl, pv))
end

function bubble_newton(T, x, model, cl, start)
    u = copy(start)
    s = bubble_residual(T, x, model, cl, u)
    s === nothing && return nothing
    for iteration in 1:90
        if bubble_converged(s)
            return (solution=s, iterations=iteration)
        end
        J = zeros(3, 3)
        for k in 1:3
            h = 1e-5
            up, um = copy(u), copy(u)
            up[k] += h
            um[k] -= h
            sp = bubble_residual(T, x, model, cl, up)
            sm = bubble_residual(T, x, model, cl, um)
            if sp !== nothing && sm !== nothing
                J[:, k] = (sp.F - sm.F) / (2 * h)
            elseif sp !== nothing
                J[:, k] = (sp.F - s.F) / h
            elseif sm !== nothing
                J[:, k] = (s.F - sm.F) / h
            else
                return nothing
            end
        end
        step = try
            -(J \ s.F)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        bound = maximum(abs.(step))
        bound > 2 && (step .*= 2 / bound)
        oldnorm = maximum(abs.(s.F))
        accepted = false
        alpha = 1.0
        for _ in 1:24
            unew = u + alpha * step
            sn = bubble_residual(T, x, model, cl, unew)
            if sn !== nothing &&
               (bubble_converged(sn) ||
                maximum(abs.(sn.F)) < oldnorm * (1 - 1e-4 * alpha))
                u = unew
                s = sn
                accepted = true
                break
            end
            alpha /= 2
        end
        accepted || return nothing
    end
    nothing
end

# Confirm that a converged pair uses the outer mechanical branches.
# This also screens out spurious dense/dense or internal EOS roots.
function validate_bubble(T, x, model, cl, spl, result)
    s = result.solution
    P = (s.liquid.P + s.vapor.P) / 2
    lr = density_roots(cl, T, P, spl)
    cv = prepare(T, s.y, model)
    vr = density_roots(cv, T, P)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(lr[end].rho / s.liquid.rho - 1) < 2e-5 || return nothing
    abs(vr[1].rho / s.vapor.rho - 1) < 2e-5 || return nothing
    (P_Pa=P, y_vapor=copy(s.y),
     rho_liquid_mol_m3=s.liquid.rho,
     rho_vapor_mol_m3=s.vapor.rho,
     converged=true, iterations=result.iterations,
     pressure_residual_Pa=s.liquid.P - s.vapor.P,
     chemical_potential_residual=maximum(abs.(s.F[2:3])),
     message="distinct liquid and vapor phases converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble calculation. Solves equality of both chemical
potentials and pressure, with positive densities and normalized vapor
composition. Pure endpoints are supported. Failure to find distinct
coexisting phases returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "T_K")
    x, model = inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses(molar_mass_g_mol, 2)
    sats = [pure_saturation(T, component_model(model, i)) for i in 1:2]
    if x[1] == 0 || x[2] == 0
        k = x[1] == 0 ? 2 : 1
        sat = sats[k]
        sat === nothing &&
            return bubble_failure("no distinct pure-fluid saturation found")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho,
                converged=true, message="pure endpoint saturation converged")
    end

    cl = prepare(T, x, model)
    spl = spinodals(cl, T)
    starts = Vector{Vector{Float64}}()

    # Low-pressure liquid fugacities give a useful ideal-vapor estimate
    # without component names, external correlations, or fitted case rules.
    zr = density_roots(cl, T, 0.0, spl)
    if !isempty(zr) && zr[end].eta > 0.08
        sl = zr[end]
        mu = chemical_potential(T, x, model, sl)
        logs = log.(x) + mu
        top = maximum(logs)
        logsum = top + log(sum(exp.(logs .- top)))
        y1 = exp(logs[1] - logsum)
        if 0 < y1 < 1 && isfinite(logsum)
            push!(starts, [log(sl.rho), log(sl.rho) + logsum, logit(y1)])
        end
    end

    pchar = [
        sats[i] === nothing ?
        0.05 * R * T /
        (NUMBER_DENSITY_FACTOR * model.m[i] * model.sigma[i]^3) :
        sats[i].P for i in 1:2
    ]
    p0 = sum(x .* pchar)
    y0 = clamp(x[1] * pchar[1] / p0, 1e-10, 1 - 1e-10)
    r0 = density_roots(cl, T, p0, spl)
    eta0 = !isempty(r0) && r0[end].eta > 0.08 ? r0[end].eta : 0.45

    # Prioritize physically motivated starts, then vary pressure,
    # composition and liquid packing fraction deterministically.
    for factor in (1.0, 0.3, 3.0, 0.05)
        rl = eta0 / (cl.q[4] * NUMBER_DENSITY_FACTOR)
        rv = min(factor * p0 / (R * T), 0.6 * rl)
        push!(starts, [log(rl), log(rv), logit(y0)])
    end
    for yl in (y0, 0.05, 0.95, clamp(x[1], 1e-8, 1 - 1e-8))
        for el in (0.30, 0.42, 0.54)
            rl = el / (cl.q[4] * NUMBER_DENSITY_FACTOR)
            rv = min(p0 / (R * T), 0.4 * rl)
            push!(starts, [log(rl), log(rv), logit(yl)])
        end
    end

    for start in starts
        result = bubble_newton(T, x, model, cl, start)
        result === nothing && continue
        checked = validate_bubble(T, x, model, cl, spl, result)
        checked === nothing || return checked
    end
    bubble_failure("no distinct vapor-liquid solution converged in the fluid domain")
end