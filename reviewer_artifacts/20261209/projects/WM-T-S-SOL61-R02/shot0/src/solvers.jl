opposite(a, b) = isfinite(a) && isfinite(b) && signbit(a) != signbit(b)

function bisect(f, left, right; ftol=1e-11, xtol=2e-13, maxiter=180)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    abs(fa) <= ftol && return (root=a, converged=true, iterations=0)
    abs(fb) <= ftol && return (root=b, converged=true, iterations=0)
    opposite(fa, fb) || return (root=NaN, converged=false, iterations=0)
    mid = (a + b) / 2
    for iteration in 1:maxiter
        mid = (a + b) / 2
        fm = f(mid)
        isfinite(fm) || return (root=mid, converged=false, iterations=iteration)
        if abs(fm) <= ftol
            return (root=mid, converged=true, iterations=iteration)
        end
        if b - a <= xtol * max(abs(a), abs(b), 1e-15) || mid == a || mid == b
            return (root=mid, converged=abs(fm) <= max(ftol, 1e-8),
                    iterations=iteration)
        end
        if opposite(fa, fm)
            b, fb = mid, fm
        else
            a, fa = mid, fm
        end
    end
    return (root=mid, converged=false, iterations=maxiter)
end

function eta_grid(lo=1e-14)
    lo = min(max(lo, 1e-280), 1e-5)
    return unique(sort(vcat(exp.(range(log(lo), log(0.08), length=150)),
                            collect(range(0.08, ETA_MAX, length=420)))))
end

function pressure_eta(T, eta, x, p, kij)
    rho = density_scale(T, x, p) * eta
    z = kernel(T, rho, x, p, kij)
    return R * T * rho * z.Z
end

function pressure_eta_slope(T, eta, x, p, kij)
    h = 1e-20
    return imag(pressure_eta(T, complex(eta, h), x, p, kij)) / h
end

function spinodals(T, x, p, kij; grid=eta_grid())
    ds = [pressure_eta_slope(T, e, x, p, kij) for e in grid]
    extrema = Float64[]
    for i in 1:length(grid)-1
        if opposite(ds[i], ds[i+1])
            scale = max(abs(ds[i]), abs(ds[i+1]), 1.0)
            f(e) = pressure_eta_slope(T, e, x, p, kij) / scale
            r = bisect(f, grid[i], grid[i+1])
            isfinite(r.root) && push!(extrema, r.root)
        end
    end
    return unique(sort(extrema))
end

function density_roots(T, P, x, p, kij)
    scale = density_scale(T, x, p)
    eta_ideal = P / (R * T * scale)
    grid = eta_grid(min(1e-14, eta_ideal * 1e-6))
    extrema = spinodals(T, x, p, kij; grid=grid)
    nodes = unique(sort(vcat(grid, extrema)))
    f(e) = pressure_eta(T, e, x, p, kij) / P - 1
    fs = [f(e) for e in nodes]
    roots = NamedTuple[]
    for i in 1:length(nodes)-1
        if abs(fs[i]) <= 1e-11 || opposite(fs[i], fs[i+1])
            r = abs(fs[i]) <= 1e-11 ?
                (root=nodes[i], converged=true, iterations=0) :
                bisect(f, nodes[i], nodes[i+1])
            e = r.root
            if isfinite(e)
                slope = pressure_eta_slope(T, e, x, p, kij)
                if slope > 0 && abs(f(e)) <= 1e-8 &&
                   (isempty(roots) || abs(e - roots[end].eta) > 1e-8 * max(e, 1e-12))
                    push!(roots, (rho=e * scale, eta=e, slope=slope,
                                  iterations=r.iterations))
                end
            end
        end
    end
    if abs(fs[end]) <= 1e-11
        e = nodes[end]
        slope = pressure_eta_slope(T, e, x, p, kij)
        slope > 0 && push!(roots, (rho=e * scale, eta=e, slope=slope, iterations=0))
    end
    return roots
end

function state_at(T, P, x, p, kfun, phase)
    k = kfun(T)
    roots = density_roots(T, P, x, p, k)
    isempty(roots) && return failed_state(length(x))
    chosen = if phase == "liquid"
        last(roots)
    elseif phase == "vapor"
        first(roots)
    else
        energies = [begin
            z = kernel(T, r.rho, x, p, k)
            z.a + z.Z - 1 - log(z.Z)
        end for r in roots]
        roots[argmin(energies)]
    end
    s = thermo(T, chosen.rho, x, p, kfun)
    return merge(s, (iterations=chosen.iterations,
                     root_count=length(roots), phase=phase,
                     pressure_relative_error=(s.P_Pa / P - 1)))
end

function pure_saturation(T, p)
    x = [1.0]
    k = zeros(1, 1)
    ex = spinodals(T, x, p, k)
    length(ex) >= 2 || return nothing
    pressures = [pressure_eta(T, e, x, p, k) for e in ex]
    pmax = maximum(pressures)
    pmax > 0 || return nothing
    pmin = max(0.0, minimum(pressures))
    low = max(pmax * 1e-12, pmin * (1 + 1e-7), 1e-10)
    high = pmax * (1 - 1e-7)
    low < high || return nothing
    function difference(logP)
        P = exp(logP)
        roots = density_roots(T, P, x, p, k)
        length(roots) >= 2 || return NaN
        l, v = last(roots), first(roots)
        l.rho / v.rho > 1.001 || return NaN
        zl = kernel(T, l.rho, x, p, k)
        zv = kernel(T, v.rho, x, p, k)
        return (zl.a + zl.Z - 1 - log(zl.Z)) -
               (zv.a + zv.Z - 1 - log(zv.Z))
    end
    logs = collect(range(log(low), log(high), length=45))
    oldP = logs[1]
    oldf = difference(oldP)
    for lp in logs[2:end]
        f = difference(lp)
        if opposite(oldf, f) || (isfinite(f) && abs(f) < 1e-9)
            r = abs(f) < 1e-9 ? (root=lp, converged=true, iterations=0) :
                bisect(difference, oldP, lp; ftol=1e-10)
            r.converged || return nothing
            P = exp(r.root)
            roots = density_roots(T, P, x, p, k)
            length(roots) >= 2 || return nothing
            return (P=P, liquid=last(roots).rho, vapor=first(roots).rho)
        end
        oldP, oldf = lp, f
    end
    return nothing
end

subset(p, i) = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], [p.mass[i]])
logit(y) = log(y / (1 - y))
logistic(v) = v >= 0 ? 1 / (1 + exp(-v)) : exp(v) / (1 + exp(v))

function bubble_failure(reason, iterations=0)
    return (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false, reason=reason,
            iterations=iterations, residual=[NaN, NaN])
end

function bubble_residual(T, x, p, kij, logP, v)
    abs(logP) < 700 && abs(v) < 32 || return nothing
    P = exp(logP)
    y1 = logistic(v)
    y = [y1, 1 - y1]
    lr = density_roots(T, P, x, p, kij)
    vr = density_roots(T, P, y, p, kij)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    rl, rv = last(lr).rho, first(vr).rho
    rl / rv > 1.01 || return nothing
    zl = kernel(T, rl, x, p, kij)
    zv = kernel(T, rv, y, p, kij)
    zl.Z > 0 && zv.Z > 0 || return nothing
    ll = chemical(T, rl, x, p, kij, zl) .- log(zl.Z)
    lv = chemical(T, rv, y, p, kij, zv) .- log(zv.Z)
    f = log.(x) .+ ll .- log.(y) .- lv
    all(isfinite, f) || return nothing
    return (f=f, P=P, y=y, rl=rl, rv=rv)
end

function bubble_newton(T, x, p, k, P0, y0)
    u, v = log(P0), logit(clamp(y0, 1e-9, 1 - 1e-9))
    current = bubble_residual(T, x, p, k, u, v)
    current === nothing && return nothing
    for iteration in 1:80
        err = maximum(abs.(current.f))
        if err < 2e-8
            return (P_Pa=current.P, y_vapor=current.y,
                    rho_liquid_mol_m3=current.rl, rho_vapor_mol_m3=current.rv,
                    converged=true, reason="", iterations=iteration,
                    residual=current.f)
        end
        h = 1e-4
        um = bubble_residual(T, x, p, k, u-h, v)
        up = bubble_residual(T, x, p, k, u+h, v)
        vm = bubble_residual(T, x, p, k, u, v-h)
        vp = bubble_residual(T, x, p, k, u, v+h)
        function column(minus, plus)
            if minus !== nothing && plus !== nothing
                return (plus.f - minus.f) / (2h)
            elseif plus !== nothing
                return (plus.f - current.f) / h
            elseif minus !== nothing
                return (current.f - minus.f) / h
            end
            return nothing
        end
        c1, c2 = column(um, up), column(vm, vp)
        (c1 === nothing || c2 === nothing) && return nothing
        det = c1[1]*c2[2] - c1[2]*c2[1]
        abs(det) > 1e-14 || return nothing
        du = (-current.f[1]*c2[2] + current.f[2]*c2[1]) / det
        dv = (-c1[1]*current.f[2] + c1[2]*current.f[1]) / det
        magnitude = max(abs(du), abs(dv)/2, 1.0)
        du /= magnitude
        dv /= magnitude
        accepted = false
        for step in 0:15
            lambda = 2.0^(-step)
            trial = bubble_residual(T, x, p, k, u+lambda*du, v+lambda*dv)
            if trial !== nothing && maximum(abs.(trial.f)) < err
                u += lambda * du
                v += lambda * dv
                current = trial
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    return nothing
end

function bubble_solve(T, x, p, kfun; seed=nothing)
    k = kfun(T)
    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        sat = pure_saturation(T, subset(p, i))
        sat === nothing && return bubble_failure("no pure-component coexistence at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.liquid, rho_vapor_mol_m3=sat.vapor,
                converged=true, reason="", iterations=0, residual=zeros(2))
    end
    seeds = Tuple{Float64,Float64}[]
    if seed !== nothing
        push!(seeds, (positive(seed[1], "bubble pressure seed"),
                      clamp(Float64(seed[2]), 1e-9, 1 - 1e-9)))
    end
    sats = [pure_saturation(T, subset(p, i)) for i in 1:2]
    guesses = [sats[i] === nothing ?
               0.02R*T/(NA*ANGSTROM3*p.m[i]*p.sigma[i]^3) : sats[i].P for i in 1:2]
    estimate = sum(x .* guesses)
    yg = clamp(x[1]*guesses[1]/estimate, 1e-7, 1 - 1e-7)
    for factor in (1.0, 0.5, 2.0, 0.2, 5.0)
        push!(seeds, (estimate*factor, yg))
    end
    for yi in (0.99999, 0.01, 0.5)
        push!(seeds, (estimate, yi))
    end
    push!(seeds, (100.0, 0.99999)) # Original demonstration's initial values.
    for (P0, y0) in seeds
        result = bubble_newton(T, x, p, k, P0, y0)
        result === nothing || return result
    end
    return bubble_failure("bubble solver exhausted bounded iterations and starting guesses")
end