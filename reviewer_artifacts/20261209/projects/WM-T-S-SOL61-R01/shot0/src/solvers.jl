# Phase-specific root selection is confined to homogeneous density roots.
# "stable" minimizes molar Gibbs energy among mechanically stable roots.
function density_roots(T, P, p; nav=NA, kb=KB)
    s3 = sum(p.x .* p.m .* diameters(T, p).^3)
    nscale = 6 / (pi * s3)
    idealeta = P / (kb * T * 1e30 * nscale)
    lo = max(1e-100, min(1e-12, idealeta * 1e-4))
    grid = unique(sort(vcat(
        exp.(range(log(lo), log(0.04); length=150)),
        collect(range(0.04, ETA_MAX * (1 - 1e-9); length=650)))))
    function pressure_eta(e)
        n = e * nscale
        z = kernel(T, n, p).Z
        z * kb * T * n * 1e30
    end
    function slope_eta(e)
        n = seed(e * nscale, 1, 1)
        z = kernel(T, n, p).Z
        kb * T * 1e30 * nscale * (z.v + n.v * z.g[1])
    end
    # Insert spinodal locations: roots near a critical point can otherwise
    # fit between two sampling points without changing endpoint signs.
    extrema = Float64[]
    olde = grid[1]
    oldd = slope_eta(olde)
    for e in grid[2:end]
        dd = slope_eta(e)
        if isfinite(dd) && isfinite(oldd) && signbit(dd) != signbit(oldd)
            a, b, fa = olde, e, oldd
            for it in 1:55
                c = (a + b) / 2
                fc = slope_eta(c)
                if signbit(fc) == signbit(fa)
                    a, fa = c, fc
                else
                    b = c
                end
            end
            push!(extrema, (a + b) / 2)
        end
        olde, oldd = e, dd
    end
    append!(grid, extrema)
    sort!(grid)
    roots = Float64[]
    iterations = 0
    olde = grid[1]
    oldf = pressure_eta(olde) - P
    tolP = 1e-11 * max(P, 1.0)
    for e in grid[2:end]
        f = pressure_eta(e) - P
        if isfinite(f) && isfinite(oldf)
            if abs(oldf) <= tolP
                push!(roots, olde)
            elseif signbit(f) != signbit(oldf)
                a, b, fa = olde, e, oldf
                c = (a + b) / 2
                for it in 1:100
                    iterations += 1
                    fc = pressure_eta(c) - P
                    abs(fc) <= tolP && break
                    if signbit(fc) == signbit(fa)
                        a, fa = c, fc
                    else
                        b = c
                    end
                    d = slope_eta(c)
                    trial = c - fc / d
                    c = isfinite(trial) && a < trial < b ? trial : (a + b) / 2
                    abs(b - a) <= 1e-13 * max(c, 1e-30) && break
                end
                abs(pressure_eta(c) - P) <= 1e-8 * max(P, 1.0) &&
                    push!(roots, c)
            end
        end
        olde, oldf = e, f
    end
    abs(oldf) <= tolP && push!(roots, olde)
    sort!(roots)
    good = Float64[]
    for e in roots
        if slope_eta(e) > 0 &&
           (isempty(good) || abs(e - good[end]) > 1e-7 * max(e, 1e-30))
            push!(good, e)
        end
    end
    (rho=[e * nscale / (nav * 1e-30) for e in good],
     iterations=iterations)
end

function homogeneous(T, P, p, phase; nav=NA, kb=KB, gasR=R)
    roots = density_roots(T, P, p; nav=nav, kb=kb)
    isempty(roots.rho) &&
        return failed_state(T, P, length(p.x), "no mechanically stable density root")
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots.rho)
    else
        gs = [begin
            n = rr * nav * 1e-30
            s = kernel(T, n, p)
            s.a + s.Z - 1 - log(s.Z)
        end for rr in roots.rho]
        argmin(gs)
    end
    result = properties_at_density(T, roots.rho[index], p;
                                   nav=nav, kb=kb, gasR=gasR)
    merge(result, (roots_mol_m3=roots.rho, iterations=roots.iterations,
                   mechanically_stable=result.dP_drho_mol > 0,
                   status=result.converged ? "converged" : "nonfinite state"))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive(T_K, "T_K")
    P = positive(P_Pa, "P_Pa")
    ph = phasecheck(phase)
    p = parameters(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    homogeneous(T, P, p, ph)
end

# Fast branch values for repeated VLE residuals; temperature derivatives are
# unnecessary here. Composition derivatives still use exact forward AD.
function branch_fugacity(T, P, p, phase)
    rr = density_roots(T, P, p)
    isempty(rr.rho) && return nothing
    rho = phase == "liquid" ? rr.rho[end] : rr.rho[1]
    n = rho * NA * 1e-30
    L = length(p.x)
    xx = [seed(p.x[i], i, L) for i in 1:L]
    s = kernel(T, n, xx, p.m, p.sigma, p.epsilon, p.kij)
    s.Z.v > 0 || return nothing
    mu = s.a.v + s.Z.v - 1 .+ s.a.g .- sum(p.x .* s.a.g)
    lp = mu .- log(s.Z.v)
    all(isfinite, lp) || return nothing
    (rho=rho, lnphi=lp)
end

logistic(t) = t >= 0 ? 1 / (1 + exp(-t)) : exp(t) / (1 + exp(t))
logit(y) = log(y / (1 - y))

function bubble_failure(reason; iterations=0)
    (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, status=reason,
     iterations=iterations, residual=Inf)
end

function pure_saturation(T, p, active)
    pp = parameters([1.0], [p.m[active]], [p.sigma[active]],
                    [p.epsilon[active]], [p.mass[active]], zeros(1, 1))
    last = nothing
    for lp in range(log(1e-5), log(1e9); length=120)
        P = exp(lp)
        l = branch_fugacity(T, P, pp, "liquid")
        v = branch_fugacity(T, P, pp, "vapor")
        if l === nothing || v === nothing || l.rho / v.rho < 1.001
            last = nothing
            continue
        end
        f = l.lnphi[1] - v.lnphi[1]
        if last !== nothing && signbit(f) != signbit(last.f)
            a, b, fa = last.lp, lp, last.f
            for it in 1:80
                c = (a + b) / 2
                lc = branch_fugacity(T, exp(c), pp, "liquid")
                vc = branch_fugacity(T, exp(c), pp, "vapor")
                (lc === nothing || vc === nothing) && return nothing
                fc = lc.lnphi[1] - vc.lnphi[1]
                if abs(fc) < 1e-9
                    return (P=exp(c), l=lc.rho, v=vc.rho, it=it, residual=abs(fc))
                end
                if signbit(fc) == signbit(fa)
                    a, fa = c, fc
                else
                    b = c
                end
            end
            return nothing
        end
        last = (lp=lp, f=f)
    end
    nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive(T_K, "T_K")
    length(x_liquid) == 2 || throw(ArgumentError("bubble_point requires two components"))
    p = parameters(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    if minimum(p.x) == 0
        active = argmax(p.x)
        r = pure_saturation(T, p, active)
        r === nothing && return bubble_failure("no distinct pure saturation phases")
        return (P_Pa=r.P, y_vapor=copy(p.x), rho_liquid_mol_m3=r.l,
                rho_vapor_mol_m3=r.v, converged=true, status="converged",
                iterations=r.it, residual=r.residual)
    end
    function residual(u)
        -15 < u[1] < 25 || return nothing
        abs(u[2]) < 28 || return nothing
        P = exp(u[1])
        y1 = logistic(u[2])
        y = [y1, 1 - y1]
        vp = merge(p, (x=y,))
        l = branch_fugacity(T, P, p, "liquid")
        v = branch_fugacity(T, P, vp, "vapor")
        (l === nothing || v === nothing) && return nothing
        f = log.(p.x) + l.lnphi - log.(y) - v.lnphi
        all(isfinite, f) || return nothing
        (f=f, l=l.rho, v=v.rho, P=P, y=y)
    end
    # Estimate a liquid's escaping fugacity at low pressure. This is only
    # an initialization; no vapor-pressure correlation replaces PC-SAFT.
    guesses = Tuple{Float64, Float64}[]
    for P0 in (1.0, 100.0, 1e4, 1e5, 1e6, 1e7)
        l = branch_fugacity(T, P0, p, "liquid")
        v = branch_fugacity(T, P0, p, "vapor")
        if l !== nothing && v !== nothing && l.rho / v.rho > 1.001
            w = p.x .* exp.(clamp.(l.lnphi, -600, 600))
            ss = sum(w)
            if isfinite(ss) && ss > 0
                estP = clamp(P0 * ss, 1e-5, 1e9)
                esty = clamp(w[1] / ss, 1e-10, 1 - 1e-10)
                for factor in (1.0, 0.5, 0.2, 2.0)
                    push!(guesses, (log(estP * factor), logit(esty)))
                end
            end
        end
    end
    for P0 in (1e3, 1e5, 1e6, 1e7), y in (0.99, 0.9, 0.5, 0.1, 0.01)
        push!(guesses, (log(P0), logit(y)))
    end
    total = 0
    for guess in guesses
        u = collect(guess)
        for it in 1:60
            total += 1
            r = residual(u)
            r === nothing && break
            err = maximum(abs.(r.f))
            if err < 1e-8
                if r.l / r.v > 1.001
                    return (P_Pa=r.P, y_vapor=r.y,
                            rho_liquid_mol_m3=r.l, rho_vapor_mol_m3=r.v,
                            converged=true, status="converged",
                            iterations=total, residual=err)
                end
                break
            end
            J = zeros(2, 2)
            valid = true
            for j in 1:2
                h = 1e-4
                up, um = copy(u), copy(u)
                up[j] += h
                um[j] -= h
                rp, rm = residual(up), residual(um)
                if rp !== nothing && rm !== nothing
                    J[:, j] = (rp.f - rm.f) / (2h)
                elseif rp !== nothing
                    J[:, j] = (rp.f - r.f) / h
                elseif rm !== nothing
                    J[:, j] = (r.f - rm.f) / h
                else
                    valid = false
                end
            end
            valid || break
            det = J[1, 1] * J[2, 2] - J[2, 1] * J[1, 2]
            abs(det) > 1e-14 && isfinite(det) || break
            step = [(-r.f[1] * J[2, 2] + r.f[2] * J[1, 2]) / det,
                    (-J[1, 1] * r.f[2] + J[2, 1] * r.f[1]) / det]
            step ./= max(1.0, maximum(abs.(step)) / 2)
            accepted = false
            for shrink in 0:18
                trial = u + step * 0.5^shrink
                rt = residual(trial)
                if rt !== nothing && maximum(abs.(rt.f)) < err
                    u = trial
                    accepted = true
                    break
                end
            end
            accepted || break
        end
    end
    bubble_failure("distinct binary VLE did not converge; may be outside two-phase domain";
                   iterations=total)
end