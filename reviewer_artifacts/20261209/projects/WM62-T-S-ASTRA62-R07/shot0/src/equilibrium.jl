# Binary isothermal coexistence. Unknowns are log liquid packing fraction,
# log vapor molar density and the logarithm of the ratio of K factors.
# Chemical-potential equations use molecular densities, which remain
# well-defined when a Newton trial crosses a zero of liquid pressure.
function _vapor_composition(x,w)
    if x[1] == 0
        return [0.0,1.0],0.0
    elseif x[2] == 0
        return [1.0,0.0],w
    end
    a = log(x[1])+w
    b = log(x[2])
    m = max(a,b)
    logD = m+log(exp(a-m)+exp(b-m))
    y = [exp(a-logD),exp(b-logD)]
    y ./= sum(y)
    return y,logD
end

function _bubble_residual(u,cl,p)
    el = exp(u[1])
    rv = exp(u[2])
    w = u[3]
    isfinite(el) && isfinite(rv) && isfinite(w) &&
        0 < el < ETA_MAX && rv > 0 || return nothing
    rl = el/cl.volume
    rv < rl*(1-1e-8) || return nothing
    y,logD = _vapor_composition(cl.x,w)
    cv = _prepare(cl.T,y,p)
    ev = rv*cv.volume
    0 < ev < ETA_MAX || return nothing
    zl = _z(cl,el)
    zv = _z(cv,ev)
    zv > 0 || return nothing
    ml = _mu(cl,rl,p)
    mv = _mu(cv,rv,p)
    l = log(rl)-u[2]+logD
    f = [zl-rv/rl*zv,
         l-w+ml[1]-mv[1],
         l+ml[2]-mv[2]]
    all(isfinite,f) || return nothing
    return (f=f,rl=rl,rv=rv,cl=cl,cv=cv,y=y,zl=zl,zv=zv,w=w)
end

function _bubble_accept(s,iterations)
    s === nothing && return nothing
    s.rl > s.rv*(1+1e-4) || return nothing
    s.zl > 0 && s.zv > 0 || return nothing
    _slope(s.cl,s.rl*s.cl.volume) > 0 || return nothing
    _slope(s.cv,s.rv*s.cv.volume) > 0 || return nothing
    pl = s.rl*s.cl.units.pressure*s.cl.T*s.zl
    pv = s.rv*s.cv.units.pressure*s.cv.T*s.zv
    isfinite(pl) && isfinite(pv) && pv > 0 || return nothing
    abs(pl-pv) <= max(2e-8*pv,2e-5) || return nothing
    max(abs(s.f[2]),abs(s.f[3])) <= 2e-8 || return nothing
    return (converged=true,P_Pa=pv,y_vapor=s.y,
            rho_liquid_mol_m3=s.rl,rho_vapor_mol_m3=s.rv,
            pressure_mismatch_Pa=pl-pv,
            log_equilibrium_residual=maximum(abs,s.f[2:3]),
            iterations=iterations,log_K_ratio=s.w)
end

function _bubble_newton(cl,p,u0)
    u = copy(u0)
    s = _bubble_residual(u,cl,p)
    s === nothing && return nothing
    for it in 1:100
        merit = maximum(abs,s.f)
        if merit < 1e-9
            answer = _bubble_accept(s,it)
            answer === nothing || return answer
        end
        J = zeros(3,3)
        for j in 1:3
            h = 3e-6
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            sp = _bubble_residual(up,cl,p)
            sm = _bubble_residual(um,cl,p)
            if sp !== nothing && sm !== nothing
                J[:,j] .= (sp.f .- sm.f)./(2*h)
            elseif sp !== nothing
                J[:,j] .= (sp.f .- s.f)./h
            elseif sm !== nothing
                J[:,j] .= (s.f .- sm.f)./h
            else
                return nothing
            end
        end
        all(isfinite,J) || return nothing
        step = try
            -(J \ s.f)
        catch err
            err isa SingularException || rethrow()
            return nothing
        end
        all(isfinite,step) || return nothing
        scale = max(1.0,abs(step[1])/0.45,abs(step[2])/3,abs(step[3])/4)
        step ./= scale
        accepted = false
        t = 1.0
        for j in 1:24
            trial = u .+ t .* step
            st = _bubble_residual(trial,cl,p)
            if st !== nothing && maximum(abs,st.f) < merit
                u,s = trial,st
                accepted = true
                break
            end
            t *= 0.5
        end
        if !accepted
            return _bubble_accept(s,it)
        end
    end
    return _bubble_accept(s,100)
end

function _bubble(T,x,p; seed=nothing)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    cl = _prepare(T,x,p)
    if seed !== nothing
        u = [log(seed.rho_liquid_mol_m3*cl.volume),
             log(seed.rho_vapor_mol_m3),seed.log_K_ratio]
        ans = _bubble_newton(cl,p,u)
        ans === nothing || return ans
    end
    cuts = _cuts(cl)
    scale = cl.units.pressure*T/cl.volume
    roots = _roots(cl,scale*1e-6; cuts=cuts)
    guesses = Float64[]
    if !isempty(roots) && last(roots)*cl.volume > 0.04
        push!(guesses,last(roots)*cl.volume)
    end
    if length(cuts) >= 4
        emin = cuts[end-1]
        push!(guesses,min(0.68,emin+0.045))
        push!(guesses,min(0.68,emin+0.012))
    end
    append!(guesses,[0.36,0.27,0.45,0.20,0.53,0.14])
    for el in guesses
        rl = el/cl.volume
        ml = _mu(cl,rl,p)
        all(isfinite,ml) || continue
        # At small vapor density, rho_v*y_i approaches rho_l*x_i*exp(mu_i).
        w = clamp(ml[1]-ml[2],-100.0,100.0)
        _,logD = _vapor_composition(x,w)
        lr = clamp(ml[2]+logD,-150.0,log(0.35))
        for (ratio,ww) in ((exp(lr),w),(0.09,w),(0.25,0.5*w),(0.5,0.25*w))
            start = [log(el),log(rl*ratio),ww]
            ans = _bubble_newton(cl,p,start)
            ans === nothing || return ans
        end
    end
    throw(SolveError("no distinct, mechanically stable liquid-vapor solution converged"))
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    p = _parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    length(p.m) == 2 || throw(ArgumentError("two components required"))
    x = _composition(x_liquid,2)
    return _guard(() -> _bubble(T,x,p))
end

function resol_sys2x2(q::NamedTuple)
    A = Matrix{Float64}(q.A)
    B = _vector(q.B,"B")
    size(A) == (2,2) && length(B) == 2 && all(isfinite,A) ||
        throw(ArgumentError("a finite 2 by 2 system is required"))
    d = A[1,1]*A[2,2]-A[2,1]*A[1,2]
    d != 0 && isfinite(d) || return (converged=false,X=fill(NaN,2),message="singular system")
    X = [(B[1]*A[2,2]-B[2]*A[1,2])/d,
         (A[1,1]*B[2]-A[2,1]*B[1])/d]
    return (converged=all(isfinite,X),X=X)
end