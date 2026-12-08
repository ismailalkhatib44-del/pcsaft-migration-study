function bisect_density(T, P, x, mod, lo, hi)
    flo = pressure_value(T, lo, x, mod)-P
    fhi = pressure_value(T, hi, x, mod)-P
    flo <= 0 <= fhi || throw(ConvergenceError("density root is not bracketed"))
    tol = max(1e-10, 1e-11*P)
    for iteration in 1:120
        mid = lo + (hi-lo)/2
        f = pressure_value(T, mid, x, mod)-P
        if abs(f) <= tol
            return mid
        end
        if f >= 0
            hi = mid
        else
            lo = mid
        end
        if hi-lo <= 2e-14*max(mid, 1e-200)
            abs(f) <= max(1e-7*P, 1e-8) ||
                throw(ConvergenceError("density bracket collapsed without pressure convergence"))
            return mid
        end
    end
    throw(ConvergenceError("density bisection iteration limit"))
end

function density_roots(T::Float64, P::Float64, x, mod::Model)
    fac = density_factor(T, x, mod)
    ideal_eta = fac*P/(R*T)
    emin = max(1e-250, min(1e-12, ideal_eta*1e-4))
    emax = PACKING_LIMIT*(1-1e-8)
    grid = vcat(exp.(range(log(emin), log(0.04); length=160)),
                collect(range(0.04, emax; length=601))[2:end])
    roots = Float64[]
    previous_c = grid[1]/fac
    previous_f = pressure_value(T, previous_c, x, mod)-P
    for eta in grid[2:end]
        c = eta/fac
        f = pressure_value(T, c, x, mod)-P
        # Positive-slope crossings represent mechanically stable or metastable
        # branches. The negative-slope branch is deliberately excluded.
        if isfinite(previous_f) && isfinite(f) && previous_f <= 0 && f >= 0
            r = bisect_density(T, P, x, mod, previous_c, c)
            if isempty(roots) || abs(r-roots[end]) > 1e-8*max(r, roots[end])
                push!(roots, r)
            end
        end
        previous_c, previous_f = c, f
    end
    return roots
end

function solve_state(T::Float64, P::Float64, x, mod::Model, phase::String)
    roots = density_roots(T, P, x, mod)
    isempty(roots) &&
        throw(ConvergenceError("no positive-slope density root below closest packing"))
    index = phase == "liquid" ? length(roots) : 1
    if phase == "stable" && length(roots) > 1
        gs = [density_thermodynamics(T, c, x, mod).Gres_J_mol for c in roots]
        index = argmin(gs)
    end
    r = density_thermodynamics(T, roots[index], x, mod)
    abs(r.P_Pa-P) <= max(1e-7*P, 1e-8) ||
        throw(ConvergenceError("pressure residual exceeds tolerance"))
    return merge(r, (; phase, roots_mol_m3=roots, root_count=length(roots),
                     pressure_residual_Pa=r.P_Pa-P))
end

function solve_temperature(P::Float64, rho::Float64, x, mod::Model)
    mass = sum(x .* mod.mass_g)/1000
    c = rho/mass
    ts = sort!(unique!(vcat(exp.(range(log(0.1), log(1e5); length=301)), [273.0])))
    brackets = Tuple{Float64,Float64}[]
    previous_T, previous_f = NaN, NaN
    for T in ts
        f = try
            pressure_value(T, c, x, mod)-P
        catch e
            e isa DomainError || rethrow()
            NaN
        end
        if isfinite(f) && isfinite(previous_f) &&
            (f == 0 || previous_f == 0 || signbit(f) != signbit(previous_f))
            push!(brackets, (previous_T, T))
        end
        previous_T, previous_f = T, f
    end
    isempty(brackets) &&
        throw(ConvergenceError("no temperature root in the numerical search interval 0.1 to 100000 K"))
    # The source starts at 273 K. Retain that branch preference explicitly.
    distances = [abs(log(sqrt(a*b)/273)) for (a,b) in brackets]
    lo, hi = brackets[argmin(distances)]
    flo = pressure_value(lo, c, x, mod)-P
    T = sqrt(lo*hi)
    converged = false
    for iteration in 1:140
        T = sqrt(lo*hi)
        f = pressure_value(T, c, x, mod)-P
        if abs(f) <= max(1e-8, 1e-10*P)
            converged = true
            break
        end
        if signbit(f) == signbit(flo)
            lo, flo = T, f
        else
            hi = T
        end
    end
    converged || throw(ConvergenceError("temperature bisection iteration limit"))
    return merge(density_thermodynamics(T, c, x, mod),
                 (; temperature_root_count=length(brackets)))
end

logistic(w) = w >= 0 ? 1/(1+exp(-w)) : exp(w)/(1+exp(w))
logit(y) = log(y)-log1p(-y)

function residual_bubble(T, x, mod, u, w)
    P = exp(u)
    y1 = clamp(logistic(w), 1e-14, 1-1e-14)
    y = [y1, 1-y1]
    L = solve_state(T, P, x, mod, "liquid")
    V = solve_state(T, P, y, mod, "vapor")
    F = log.(x) + L.lnphi - log.(y) - V.lnphi
    return F, L, V, y
end

function try_bubble_residual(T, x, mod, u, w)
    -25 < u < 28 || return nothing
    abs(w) < 35 || return nothing
    try
        return residual_bubble(T, x, mod, u, w)
    catch e
        (e isa ConvergenceError || e isa DomainError) || rethrow()
        return nothing
    end
end

function newton_bubble(T, x, mod, P0, y0)
    u = log(P0)
    w = logit(clamp(y0, 1e-10, 1-1e-10))
    current = try_bubble_residual(T, x, mod, u, w)
    current === nothing && return nothing
    for iteration in 1:90
        F, L, V, y = current
        normF = maximum(abs.(F))
        separated = L.rho_mol_m3 > V.rho_mol_m3*(1+1e-5)
        if normF < 2e-9 && separated
            return (; converged=true, P_Pa=exp(u), y_vapor=y,
                     rho_liquid_mol_m3=L.rho_mol_m3,
                     rho_vapor_mol_m3=V.rho_mol_m3,
                     lnphi_liquid=L.lnphi, lnphi_vapor=V.lnphi,
                     fugacity_log_residual=F, iterations=iteration)
        end
        h = 1e-4
        um = try_bubble_residual(T, x, mod, u-h, w)
        up = try_bubble_residual(T, x, mod, u+h, w)
        wm = try_bubble_residual(T, x, mod, u, w-h)
        wp = try_bubble_residual(T, x, mod, u, w+h)
        any(z -> z === nothing, (um, up, wm, wp)) && return nothing
        j11 = (up[1][1]-um[1][1])/(2*h)
        j21 = (up[1][2]-um[1][2])/(2*h)
        j12 = (wp[1][1]-wm[1][1])/(2*h)
        j22 = (wp[1][2]-wm[1][2])/(2*h)
        det = j11*j22-j12*j21
        isfinite(det) && abs(det) > 1e-16 || return nothing
        du = (-F[1]*j22+j12*F[2])/det
        dw = (-j11*F[2]+j21*F[1])/det
        scale = max(1.0, abs(du)/3, abs(dw)/3)
        du, dw = du/scale, dw/scale
        accepted = false
        step = 1.0
        for line_iteration in 1:22
            trial = try_bubble_residual(T, x, mod, u+step*du, w+step*dw)
            if trial !== nothing
                trialnorm = maximum(abs.(trial[1]))
                gap = trial[2].rho_mol_m3 > trial[3].rho_mol_m3*(1+1e-5)
                if gap && trialnorm < normF
                    u, w = u+step*du, w+step*dw
                    current = trial
                    accepted = true
                    break
                end
            end
            step /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function single_component_model(mod::Model, i)
    return make_model([mod.m[i]], [mod.sigma[i]], [mod.epsilon[i]],
                      [mod.mass_g[i]], zeros(1, 1))
end

function pure_saturation(T::Float64, mod::Model)
    x = [1.0]
    fac = density_factor(T, x, mod)
    grid = collect(range(1e-5, PACKING_LIMIT*(1-1e-7); length=601))
    ps = [pressure_value(T, e/fac, x, mod) for e in grid]
    maxima = [i for i in 2:length(grid)-1
              if ps[i] > ps[i-1] && ps[i] >= ps[i+1] && ps[i] > 0]
    isempty(maxima) && return nothing
    imax = first(maxima)
    minima = [i for i in imax+1:length(grid)-1
              if ps[i] < ps[i-1] && ps[i] <= ps[i+1]]
    isempty(minima) && return nothing
    pmax = ps[imax]
    pmin = ps[first(minima)]
    low = max(pmax*1e-9, pmin > 0 ? pmin*(1+1e-5) : pmax*1e-9)
    high = pmax*(1-1e-5)
    low < high || return nothing
    function f(P)
        roots = density_roots(T, P, x, mod)
        length(roots) >= 2 || return nothing
        V = density_thermodynamics(T, first(roots), x, mod)
        L = density_thermodynamics(T, last(roots), x, mod)
        return L.lnphi[1]-V.lnphi[1], L, V
    end
    previous = nothing
    previous_P = NaN
    for P in exp.(range(log(low), log(high); length=65))
        r = f(P)
        r === nothing && continue
        if previous !== nothing && signbit(r[1]) != signbit(previous[1])
            lo, hi = previous_P, P
            flo = previous[1]
            for iteration in 1:100
                mid = sqrt(lo*hi)
                rr = f(mid)
                rr === nothing && return nothing
                if abs(rr[1]) < 1e-10
                    return (; P_Pa=mid, L=rr[2], V=rr[3])
                end
                if signbit(rr[1]) == signbit(flo)
                    lo, flo = mid, rr[1]
                else
                    hi = mid
                end
            end
            return nothing
        elseif abs(r[1]) < 1e-10
            return (; P_Pa=P, L=r[2], V=r[3])
        end
        previous, previous_P = r, P
    end
    return nothing
end

function bubble_failure(message)
    return (; converged=false, P_Pa=NaN, y_vapor=[NaN, NaN],
             rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
             message, iterations=0)
end

function bubble_solve(T::Float64, x, mod::Model; guess=nothing)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        r = pure_saturation(T, single_component_model(mod, i))
        r === nothing && return bubble_failure("no pure-component saturation found")
        return (; converged=true, P_Pa=r.P_Pa, y_vapor=copy(x),
                 rho_liquid_mol_m3=r.L.rho_mol_m3,
                 rho_vapor_mol_m3=r.V.rho_mol_m3,
                 iterations=0, fugacity_log_residual=[0.0, 0.0])
    end
    if guess !== nothing
        r = newton_bubble(T, x, mod, guess[1], guess[2])
        r !== nothing && return r
    end
    saturations = [pure_saturation(T, single_component_model(mod, i)) for i in 1:2]
    starts = Tuple{Float64,Float64}[]
    if all(s -> s !== nothing, saturations)
        p = x[1]*saturations[1].P_Pa+x[2]*saturations[2].P_Pa
        push!(starts, (p, x[1]*saturations[1].P_Pa/p))
    end
    # These are numerical starting points only, not vapor-pressure correlations.
    fac = density_factor(T, x, mod)
    pscale = R*T*0.04/fac
    lighter = mod.epsilon[1] < mod.epsilon[2] ? 0.99999 : 0.00001
    append!(starts, [(100.0, lighter),
                     (pscale*0.02, lighter),
                     (pscale*0.1, clamp(x[1], 0.01, 0.99)),
                     (pscale*0.3, 0.5),
                     (pscale*0.05, 0.9),
                     (pscale*0.05, 0.1)])
    for (p, y) in starts
        r = newton_bubble(T, x, mod, p, y)
        r !== nothing && return r
    end
    return bubble_failure("binary coexistence solver did not converge to distinct phases")
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "T_K")
    mod = make_model(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(mod.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = composition(x_liquid, 2)
    return bubble_solve(T, x, mod)
end