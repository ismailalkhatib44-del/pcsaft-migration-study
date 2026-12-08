function _linear2(a,b,c,d,r,s)
    det = a*d-b*c
    if !isfinite(det) || abs(det) <= 8*eps(Float64)*max(abs(a*d),abs(b*c))
        return nothing
    end
    return ((r*d-b*s)/det,(a*s-c*r)/det)
end

function resol_sys2x2(q::NamedTuple)
    _require(q.A isa AbstractMatrix && size(q.A)==(2,2), "A must be 2 by 2")
    a = Matrix{Float64}(q.A)
    b = _vector(q.B,"B")
    _require(length(b)==2 && all(isfinite,a), "invalid linear system")
    x = _linear2(a[1,1],a[1,2],a[2,1],a[2,2],b[1],b[2])
    x === nothing && return (converged=false,X=fill(NaN,2),message="singular system")
    return (converged=true,X=collect(x))
end

# Independent unknowns are logarithms of vapor partial molar densities.
# P is evaluated in the vapor and inverted on the dense liquid branch.
# log(f_i^L/f_i^V) = log(rho_L*x_i/rho_V/y_i) + mu_i^L - mu_i^V.
# This removes the low-pressure singularity in phi_L and preserves both
# original equilibrium equations without introducing vapor pressure fits.
function _bubbletrial(wl,liquid_interval,active,u)
    n = length(wl.x)
    partial = zeros(n)
    for i in eachindex(active)
        if !isfinite(u[i]) || abs(u[i]) > 700
            return nothing
        end
        partial[active[i]] = exp(u[i])
    end
    rv = sum(partial)
    isfinite(rv) && rv > 0 || return nothing
    y = partial ./ rv
    wv = _prepare(wl.p,y,wl.T)
    ev = rv*wv.c
    0 < ev < ETA_MAX || return nothing
    zv = _z(wv,ev)
    isfinite(zv) && zv > 0 && _slope(wv,ev) > 0 || return nothing
    P = rv*wl.p.rp*wl.T*zv
    el = _root(wl,liquid_interval,P*wl.c/(wl.p.rp*wl.T))
    el === nothing && return nothing
    rl = el/wl.c
    rl > rv*(1+1e-6) || return nothing
    _slope(wl,el) > 0 || return nothing
    zl = P/(rl*wl.p.rp*wl.T)
    mul,_ = _mu(wl,rl,zl)
    muv,_ = _mu(wv,rv,zv)
    f = [log(rl)+log(wl.x[k])+mul[k]-u[i]-muv[k]
         for (i,k) in enumerate(active)]
    all(isfinite,f) || return nothing
    return (f=f,P=P,y=y,rl=rl,rv=rv,el=el,ev=ev,wv=wv,
            lnphiL=mul .- log(zl),lnphiV=muv .- log(zv))
end

function _bubblefinish(wl,t,iterations,active)
    # Reject a mathematically trivial same-phase solution.
    t.rl > t.rv*(1+1e-4) || return nothing
    vr = _roots(t.wv,t.P)
    abs(vr[1]-t.ev) <= 1e-7*max(t.ev,1e-7) || return nothing
    abs(_pressure(wl,t.el)-t.P) <= max(5e-5,2e-8*t.P) || return nothing
    maxres = maximum(abs,t.f)
    maxres < 2e-8 || return nothing
    return (converged=true,P_Pa=t.P,y_vapor=t.y,
            rho_liquid_mol_m3=t.rl,rho_vapor_mol_m3=t.rv,
            rho_liquid_kg_m3=t.rl*_meanmass(wl.p,wl.x),
            rho_vapor_kg_m3=t.rv*_meanmass(wl.p,t.y),
            x_liquid=copy(wl.x),lnphi_liquid=t.lnphiL,
            lnphi_vapor=t.lnphiV,iterations=iterations,
            log_fugacity_residual=maxres)
end

function _newtonbubble(wl,interval,active,seed)
    u = copy(seed)
    t = _bubbletrial(wl,interval,active,u)
    t === nothing && return nothing
    n = length(active)
    jac = zeros(n,n)
    for it in 1:80
        err = maximum(abs,t.f)
        if err < 2e-10
            return _bubblefinish(wl,t,it,active)
        end
        for j in 1:n
            step = 2e-5
            valid = false
            for attempt in 1:7
                up,um = copy(u),copy(u)
                up[j] += step
                um[j] -= step
                tp = _bubbletrial(wl,interval,active,up)
                tm = _bubbletrial(wl,interval,active,um)
                if tp !== nothing && tm !== nothing
                    jac[:,j] .= (tp.f .- tm.f) ./ (2*step)
                    valid = true
                elseif tp !== nothing
                    jac[:,j] .= (tp.f .- t.f) ./ step
                    valid = true
                elseif tm !== nothing
                    jac[:,j] .= (t.f .- tm.f) ./ step
                    valid = true
                end
                valid && break
                step *= 0.1
            end
            valid || return nothing
        end
        if n == 1
            abs(jac[1,1]) > 1e-13 || return nothing
            du = [-t.f[1]/jac[1,1]]
        else
            sol = _linear2(jac[1,1],jac[1,2],jac[2,1],jac[2,2],-t.f[1],-t.f[2])
            sol === nothing && return nothing
            du = collect(sol)
        end
        all(isfinite,du) || return nothing
        stepnorm = maximum(abs,du)
        if stepnorm > 3
            du .*= 3/stepnorm
        end
        accepted = false
        for ls in 0:24
            trialu = u .+ (0.5^ls).*du
            trial = _bubbletrial(wl,interval,active,trialu)
            if trial !== nothing && maximum(abs,trial.f) < err
                u,t = trialu,trial
                accepted = true
                break
            end
        end
        if !accepted
            return err < 2e-8 ? _bubblefinish(wl,t,it,active) : nothing
        end
    end
    return nothing
end

function _bubble(p,x,T; warm=nothing)
    _require(length(x)==2,"bubble calculation requires exactly two species")
    wl = _prepare(p,x,T)
    ranges = _branches(wl)
    isempty(ranges) && _fail("no liquid branch")
    interval = ranges[end]
    active = findall(t -> t > 0,x)
    if warm !== nothing
        y0,r0 = warm
        if r0 > 0 && all(i -> y0[i] > 0,active)
            seed = [log(r0*y0[i]) for i in active]
            ans = _newtonbubble(wl,interval,active,seed)
            ans !== nothing && return ans
        end
    end
    if length(active)==1 && length(ranges)<2
        _fail("pure endpoint has no distinct vapor and liquid branches")
    end
    # A zero-pressure dense liquid gives an EOS-based first estimate of
    # each vapor partial density. Positive liquid minima require finite P.
    pmin = max(0.0,_pr(wl,interval[1]))
    seeds = Vector{Vector{Float64}}()
    if interval[1] > 0 && pmin == 0
        e0 = _root(wl,interval,0.0)
        if e0 !== nothing && e0 > 0
            r0 = e0/wl.c
            mu0,_ = _mu(wl,r0,0.0)
            base = [log(r0)+log(x[i])+mu0[i] for i in active]
            push!(seeds,base)
            for factor in (0.6,1.5,0.25,2.5)
                push!(seeds,base .+ log(factor))
            end
        end
    end
    for seed in seeds
        ans = _newtonbubble(wl,interval,active,seed)
        ans !== nothing && return ans
    end
    # Additional starts span the region with coexisting roots, including
    # mixtures with a positive pressure at the dense spinodal.
    if length(ranges) >= 2
        pmax = _pr(wl,ranges[1][2])
        if pmax > pmin
            for f in (0.3,0.65,0.06,0.9,0.01,0.98)
                target = pmin+f*(pmax-pmin)
                ev = _root(wl,ranges[1],target)
                el = _root(wl,interval,target)
                (ev === nothing || el === nothing) && continue
                rv,rl = ev/wl.c,el/wl.c
                ml,_ = _mu(wl,rl,target/el)
                mv,_ = _mu(wl,rv,target/ev)
                raw = [log(x[i])+ml[i]-mv[i] for i in active]
                weights = exp.(raw .- maximum(raw))
                weights ./= sum(weights)
                for ystart in (weights,x[active])
                    seed = log.(rv .* ystart)
                    ans = _newtonbubble(wl,interval,active,seed)
                    ans !== nothing && return ans
                end
            end
        end
    end
    # For a monotone liquid isotherm, phase separation can still arise
    # from composition differences. Start at several dense liquid states.
    for el in (0.32,0.25,0.18,0.12,0.40,0.08)
        interval[1] < el < interval[2] || continue
        zl = _z(wl,el)
        zl > 0 || continue
        rl = el/wl.c
        mul,_ = _mu(wl,rl,zl)
        raw = [log(x[i])+mul[i] for i in active]
        weights = exp.(raw .- maximum(raw))
        weights ./= sum(weights)
        yy = zeros(2)
        yy[active] .= weights
        wv = _prepare(p,yy,T)
        vranges = _branches(wv)
        isempty(vranges) && continue
        ev = _root(wv,vranges[1],el*zl*wv.c/wl.c)
        ev === nothing && continue
        rv = ev/wv.c
        rv < rl || continue
        ans = _newtonbubble(wl,interval,active,log.(rv .* weights))
        ans !== nothing && return ans
    end
    _fail("no distinct vapor-liquid bubble solution converged")
end

"""
    bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)

Solve both fixed-temperature fugacity equalities for a binary liquid.
Pure endpoints are solved as one-component saturation problems.
"""
function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    p = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    _require(length(p.m)==2,"bubble_point requires two component parameter sets")
    x = _composition(x_liquid,2)
    return _guard() do
        _bubble(p,x,T)
    end
end