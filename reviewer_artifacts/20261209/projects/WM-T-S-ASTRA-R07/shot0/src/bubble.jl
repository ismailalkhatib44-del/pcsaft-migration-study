logistic(t) = t >= 0 ? 1 / (1 + exp(-t)) : exp(t) / (1 + exp(t))
logit(t) = log(t) - log1p(-t)

function bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, iterations=0, fugacity_residual=NaN, message=message)
end

# At a pure endpoint, find coexistence of distinct roots of the same isotherm.
function pure_saturation(T, p)
    iso = isotherm(T, p)
    maxima = Float64[]
    minima = Float64[]
    for i in 2:length(iso.cuts)-1
        e = iso.cuts[i]
        before = iso.slope((iso.cuts[i - 1] + e) / 2)
        after = iso.slope((iso.cuts[i + 1] + e) / 2)
        if before > 0 && after < 0
            push!(maxima, iso.pressure(e))
        elseif before < 0 && after > 0
            push!(minima, iso.pressure(e))
        end
    end
    isempty(maxima) && return nothing
    upper = maximum(maxima)
    upper > 0 || return nothing
    lower = isempty(minima) ? 0.0 : max(0.0, minimum(minima))
    lower < upper || return nothing
    function difference(lp)
        P = exp(lp)
        rr = density_roots(iso, P)
        length(rr) >= 2 || return NaN
        ev, el = raw_eos(T, first(rr), p), raw_eos(T, last(rr), p)
        return el.a + el.Z - log(el.Z) - ev.a - ev.Z + log(ev.Z)
    end
    plo = max(upper * 1e-12, lower + (upper - lower) * 1e-9)
    phi = upper - (upper - lower) * 1e-9
    plo < phi || return nothing
    grid = range(log(plo), log(phi), length=160)
    prev, fp = first(grid), difference(first(grid))
    for lp in Iterators.drop(grid, 1)
        f = difference(lp)
        if isfinite(fp) && isfinite(f) && (f == 0 || signbit(fp) != signbit(f))
            root = f == 0 ? lp : bisect_zero(difference, prev, lp)
            if isfinite(root)
                P = exp(root)
                rr = density_roots(iso, P)
                if length(rr) >= 2 && last(rr) > first(rr) * (1 + 1e-5)
                    return (P=P, rhol=last(rr), rhov=first(rr), residual=abs(difference(root)))
                end
            end
        end
        prev, fp = lp, f
    end
    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij;
                      initial_P_Pa=nothing, initial_y=nothing)
    T = positive(T_K, "T_K")
    p = model(x_liquid, m, sigma_A, epsilon_K, kij)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses(molar_mass_g_mol, 2)
    if any(==(0.0), p.x)
        k = findfirst(>(0.0), p.x)
        pure = model([1.0], [p.m[k]], [p.sigma[k]], [p.epsilon[k]], zeros(1, 1))
        sat = pure_saturation(T, pure)
        isnothing(sat) && return bubble_failure("no pure-component coexistence found")
        return (P_Pa=sat.P, y_vapor=copy(p.x), rho_liquid_mol_m3=sat.rhol,
                rho_vapor_mol_m3=sat.rhov, converged=true, iterations=0,
                fugacity_residual=sat.residual, message="pure endpoint coexistence")
    end
    liquid_iso = isotherm(T, p)
    function residual(u)
        lp, ly = u
        isfinite(lp) && isfinite(ly) && -30 < lp < 30 && abs(ly) < 35 || return nothing
        P, y1 = exp(lp), logistic(ly)
        y = [y1, 1 - y1]
        rL = density_roots(liquid_iso, P)
        isempty(rL) && return nothing
        pv = merge(p, (x=y,))
        rV = density_roots(isotherm(T, pv), P)
        isempty(rV) && return nothing
        rl, rv = last(rL), first(rV)
        rl > rv * (1 + 1e-5) || return nothing
        cl, cv = chemical(T, rl, p), chemical(T, rv, pv)
        F = log.(p.x) .+ cl.lnphi .- log.(y) .- cv.lnphi
        all(isfinite, F) || return nothing
        return (F=F, P=P, y=y, rhol=rl, rhov=rv)
    end

    guesses = Vector{Float64}[]
    if !isnothing(initial_P_Pa)
        pp = positive(initial_P_Pa, "initial_P_Pa")
        yy = isnothing(initial_y) ? copy(p.x) : composition(initial_y)
        length(yy) == 2 && all(t -> 0 < t < 1, yy) ||
            throw(ArgumentError("initial_y must be an interior binary composition"))
        push!(guesses, [log(pp), logit(yy[1])])
    end
    # EOS-based low-pressure liquid fugacities supply initial pressure and y.
    # No vapor-pressure correlation or ideal-solution model is substituted.
    for P0 in (100.0, 1e3, 1e4, 1e5, 1e6, 1e7)
        rr = density_roots(liquid_iso, P0)
        isempty(rr) && continue
        rl = last(rr)
        rl * liquid_iso.fac > 0.05 || continue
        c = chemical(T, rl, p)
        lf = log.(p.x) .+ c.lnphi .+ log(P0)
        all(isfinite, lf) || continue
        peak = maximum(lf)
        lp = peak + log(sum(exp.(lf .- peak)))
        yy = clamp(exp(lf[1] - lp), 1e-12, 1 - 1e-12)
        for weight in (1.0, 0.5, 0.0)
            push!(guesses, [(1 - weight) * log(P0) + weight * lp, logit(yy)])
        end
    end
    push!(guesses, [log(100.0), logit(0.99999)])
    push!(guesses, [log(1e5), logit(0.5)])

    total_iterations = 0
    for u0 in guesses
        u = copy(u0)
        for _ in 1:65
            total_iterations += 1
            current = residual(u)
            isnothing(current) && break
            merit = maximum(abs.(current.F))
            if merit < 2e-8
                return (P_Pa=current.P, y_vapor=current.y,
                        rho_liquid_mol_m3=current.rhol, rho_vapor_mol_m3=current.rhov,
                        converged=true, iterations=total_iterations,
                        fugacity_residual=merit, message="distinct-phase fugacity equality")
            end
            J = zeros(2, 2)
            valid = true
            step = 2e-4
            for j in 1:2
                up, um = copy(u), copy(u)
                up[j] += step
                um[j] -= step
                rp, rm = residual(up), residual(um)
                if !isnothing(rp) && !isnothing(rm)
                    J[:, j] = (rp.F .- rm.F) ./ (2step)
                elseif !isnothing(rp)
                    J[:, j] = (rp.F .- current.F) ./ step
                elseif !isnothing(rm)
                    J[:, j] = (current.F .- rm.F) ./ step
                else
                    valid = false
                    break
                end
            end
            valid || break
            det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
            abs(det) > 1e-14 && isfinite(det) || break
            f1, f2 = current.F
            delta = [(-f1 * J[2, 2] + f2 * J[1, 2]) / det,
                     (-J[1, 1] * f2 + J[2, 1] * f1) / det]
            all(isfinite, delta) || break
            scale = max(1.0, abs(delta[1]) / 2, abs(delta[2]) / 4)
            delta ./= scale
            accepted = false
            for j in 0:18
                trial = u .+ (0.5^j) .* delta
                rt = residual(trial)
                if !isnothing(rt) && maximum(abs.(rt.F)) < merit
                    u = trial
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    return merge(bubble_failure("bounded multistart coexistence solve did not converge"),
                 (iterations=total_iterations,))
end