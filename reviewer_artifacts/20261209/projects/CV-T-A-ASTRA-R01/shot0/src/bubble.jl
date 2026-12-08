_logsumexp(v) = maximum(v) + log(sum(exp.(v .- maximum(v))))

function _binary_composition(logit)
    if logit >= 0
        q = exp(-logit)
        return [1/(1+q), q/(1+q)]
    else
        q = exp(logit)
        return [q/(1+q), 1/(1+q)]
    end
end

function _recoverable(e)
    return e isa ConvergenceError || e isa DomainError || e isa OverflowError
end

function _bubble_record(P, y, liquid, vapor, x)
    liquid.rho > vapor.rho*(1+1e-4) || return nothing
    active = findall(t -> t > 0, x)
    all(t -> t > 0, y[active]) || return nothing
    residual = log.(x[active]) .+ liquid.lnphi[active] .-
               log.(y[active]) .- vapor.lnphi[active]
    all(isfinite, residual) || return nothing
    return (P=P, y=y, liquid=liquid, vapor=vapor, r=residual)
end

function _bubble_evaluation(logP, logit, cL, intervals)
    (isfinite(logP) && isfinite(logit) && abs(logP) < 700 &&
     abs(logit) < 700) || return nothing
    P = exp(logP)
    y = _binary_composition(logit)
    try
        liquid = _phase_info(cL, P, "liquid", intervals)
        cV = _context(cL.T, y, cL.p)
        vapor = _phase_info(cV, P, "vapor")
        return _bubble_record(P, y, liquid, vapor, cL.x)
    catch e
        _recoverable(e) || rethrow()
        return nothing
    end
end

function _newton_bubble(logP, logit, cL, intervals)
    evaluate = (u, v) -> _bubble_evaluation(u, v, cL, intervals)
    current = evaluate(logP, logit)
    isnothing(current) && return nothing
    h = 1e-4
    for iteration in 1:50
        r = current.r
        normr = maximum(abs.(r))
        normr < 2e-9 && return current
        columns = Vector{Vector{Float64}}()
        for variable in 1:2
            plus = variable == 1 ? evaluate(logP+h, logit) :
                                   evaluate(logP, logit+h)
            minus = variable == 1 ? evaluate(logP-h, logit) :
                                    evaluate(logP, logit-h)
            if !isnothing(plus) && !isnothing(minus)
                push!(columns, (plus.r .- minus.r)./(2*h))
            elseif !isnothing(plus)
                push!(columns, (plus.r .- r)./h)
            elseif !isnothing(minus)
                push!(columns, (r .- minus.r)./h)
            else
                return nothing
            end
        end
        j11, j21 = columns[1]
        j12, j22 = columns[2]
        determinant = j11*j22-j12*j21
        (isfinite(determinant) && abs(determinant) > 1e-13) || return nothing
        du = (-r[1]*j22+j12*r[2])/determinant
        dv = (j21*r[1]-j11*r[2])/determinant
        limiter = max(1.0, abs(du)/1.5, abs(dv)/3.0)
        du /= limiter
        dv /= limiter
        accepted = false
        damping = 1.0
        for backtrack in 1:18
            trial = evaluate(logP+damping*du, logit+damping*dv)
            if !isnothing(trial) &&
               maximum(abs.(trial.r)) < normr*(1-1e-4*damping)
                logP += damping*du
                logit += damping*dv
                current = trial
                accepted = true
                break
            end
            damping /= 2
        end
        accepted || return nothing
    end
    return nothing
end

# At fixed P solve the vapor-composition equations by damped substitution.
# The remaining scalar residual is log(sum(x_i*phiL_i/phiV_i)).
function _bubble_at_pressure(P, cL, intervals)
    try
        liquid = _phase_info(cL, P, "liquid", intervals)
        logx = [xi > 0 ? log(xi) : -Inf for xi in cL.x]
        weights = logx .+ liquid.lnphi
        y = exp.(weights .- _logsumexp(weights))
        for iteration in 1:120
            cV = _context(cL.T, y, cL.p)
            vapor = _phase_info(cV, P, "vapor")
            liquid.rho > vapor.rho*(1+1e-4) || return nothing
            logweights = logx .+ liquid.lnphi .- vapor.lnphi
            logsum = _logsumexp(logweights)
            target = exp.(logweights .- logsum)
            if maximum(abs.(target .- y)) < 2e-12
                record = _bubble_record(P, y, liquid, vapor, cL.x)
                isnothing(record) && return nothing
                return (F=logsum, record=record)
            end
            y = 0.5 .* y .+ 0.5 .* target
            y ./= sum(y)
        end
    catch e
        _recoverable(e) || rethrow()
    end
    return nothing
end

function _bracket_bubble(cL, intervals, logPestimate)
    scale = R*cL.T/cL.volume_factor
    lower_pressure = _peta(last(intervals)[1], cL)
    lower_log = log(scale)-24
    lower_pressure > 0 &&
        (lower_log = max(lower_log, log(lower_pressure*(1+1e-7))))
    upper_log = log(scale)+3
    lower_log < upper_log || return nothing
    trials = collect(range(lower_log, upper_log, length=125))
    lower_log < logPestimate < upper_log && push!(trials, logPestimate)
    sort!(trials)
    previous = nothing
    previous_log = lower_log
    for u in trials
        value = _bubble_at_pressure(exp(u), cL, intervals)
        if isnothing(value)
            previous = nothing
            continue
        end
        abs(value.F) < 2e-9 && return value.record
        if !isnothing(previous) && signbit(previous.F) != signbit(value.F)
            a, b = previous_log, u
            fa = previous.F
            for iteration in 1:70
                mid = (a+b)/2
                middle = _bubble_at_pressure(exp(mid), cL, intervals)
                isnothing(middle) && break
                abs(middle.F) < 2e-9 && return middle.record
                if signbit(middle.F) == signbit(fa)
                    a, fa = mid, middle.F
                else
                    b = mid
                end
            end
        end
        previous = value
        previous_log = u
    end
    return nothing
end

function _bubble_output(solution, n)
    if isnothing(solution)
        return (P_Pa=NaN, y_vapor=fill(NaN, n),
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false,
                message="No distinct liquid-vapor equilibrium was found in the model domain")
    end
    P = solution.P
    liquid, vapor = solution.liquid, solution.vapor
    residual = maximum(abs.(solution.r))
    pressure_error = max(abs(liquid.pressure-P), abs(vapor.pressure-P))/P
    ok = residual < 1e-7 &&
         pressure_error < 2e-7 &&
         liquid.rho > vapor.rho*(1+1e-4) &&
         vapor.rho > 0 &&
         abs(sum(solution.y)-1) < 1e-10
    return (P_Pa=P, y_vapor=copy(solution.y),
            rho_liquid_mol_m3=liquid.rho, rho_vapor_mol_m3=vapor.rho,
            lnphi_liquid=copy(liquid.lnphi), lnphi_vapor=copy(vapor.lnphi),
            fugacity_log_residual=residual, pressure_residual=pressure_error,
            converged=ok,
            message=ok ? "Liquid-vapor equilibrium converged" :
                         "Candidate failed final equilibrium verification")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Isothermal bubble pressure and vapor composition for explicit non-associating
parameters. Uses logarithmic pressure, a binary composition logit, damped Newton
iteration, and a scalar bracketing fallback. Pure-fluid and binary endpoints
are also supported. Returns converged=false if no distinct phases are found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    n = length(x)
    cL = _context(T, x, p)
    try
        intervals = _stable_intervals(cL)
        scale = R*T/cL.volume_factor
        minimum_liquid_pressure = _peta(last(intervals)[1], cL)
        initial_pressure = max(scale*1e-6, minimum_liquid_pressure+scale*1e-5)
        logPestimate = log(scale)-4
        initial_y = copy(x)

        try
            liquid = _phase_info(cL, initial_pressure, "liquid", intervals)
            logweights = [x[i] > 0 ?
                log(x[i])+liquid.lnphi[i]+log(initial_pressure) : -Inf
                for i in 1:n]
            logtotal = _logsumexp(logweights)
            if isfinite(logtotal)
                logPestimate = clamp(logtotal, log(scale)-30, log(scale)+5)
                initial_y = exp.(logweights .- logtotal)
            end
        catch e
            _recoverable(e) || rethrow()
        end

        if n == 2 && all(t -> t > 0, x) &&
           all(t -> t > 0, initial_y)
            initial_logit = log(initial_y[1])-log(initial_y[2])
            for multiplier in (1.0, 0.5, 0.25, 2.0, 0.125, 4.0)
                solution = _newton_bubble(logPestimate+log(multiplier),
                                          initial_logit, cL, intervals)
                if !isnothing(solution)
                    output = _bubble_output(solution, n)
                    output.converged && return output
                end
            end
        end
        solution = _bracket_bubble(cL, intervals, logPestimate)
        return _bubble_output(solution, n)
    catch e
        _recoverable(e) || rethrow()
        return (P_Pa=NaN, y_vapor=fill(NaN, n),
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false, message=sprint(showerror, e))
    end
end