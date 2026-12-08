function resol_sys2x2(q::NamedTuple)
    A = q.A
    A isa AbstractMatrix && size(A) == (2,2) ||
        throw(ArgumentError("A must be 2 by 2"))
    B = _vec(q.B,"B")
    length(B) == 2 || throw(ArgumentError("B must have two entries"))
    a,b,c,d = Float64(A[1,1]),Float64(A[1,2]),Float64(A[2,1]),Float64(A[2,2])
    det = a*d-b*c
    isfinite(det) && det != 0 || throw(ArgumentError("singular or invalid 2 by 2 system"))
    X = [(B[1]*d-B[2]*b)/det,(a*B[2]-c*B[1])/det]
    all(isfinite,X) || throw(ErrorException("nonfinite linear solution"))
    return (converged=true,X=X)
end

function _logistic(s)
    if s >= 0
        v = exp(-s)
        return [1/(1+v),v/(1+v)]
    else
        v = exp(s)
        return [v/(1+v),1/(1+v)]
    end
end

function _bubble_failure(reason)
    return (converged=false,P_Pa=NaN,y_vapor=[NaN,NaN],
            rho_liquid_mol_m3=NaN,rho_vapor_mol_m3=NaN,
            iterations=0,residual=Inf,message=reason)
end

# The unknowns are log vapor molar density and vapor log mole ratio.
# At each trial the EOS fixes P from that vapor. Inverting the dense
# liquid branch at this P enforces mechanical equilibrium. Equality of
# log(x_i rho_L)+mu_i^res/kT and log(y_i rho_V)+mu_i^res/kT then
# enforces fugacity equilibrium without dividing by very small Z_L.
function _btrial(T,x,p,cl,liquid,u,v,active)
    isfinite(u) && isfinite(v) && -700 < u < 700 && abs(v)<700 || return nothing
    nV = exp(u)
    y = length(active) == 1 ? copy(x) : _logistic(v)
    cv = _model(T,y,p)
    hv = nV*cv.fac
    0 < hv < MAXETA || return nothing
    _slope(cv,hv) > 0 || return nothing
    P = _pressure(cv,hv)
    isfinite(P) && P > 0 || return nothing
    hl = _root(cl,P,liquid)
    hl === nothing && return nothing
    nL = hl/cl.fac
    nL > nV*(1+1e-6) || return nothing
    _slope(cl,hl)>0 || return nothing
    zl,zv = _z(cl,hl),_z(cv,hv)
    zl>0 && zv>0 || return nothing
    al,av = _a(cl,hl),_a(cv,hv)
    ml = _mu(T,nL,x,p,cl,hl,zl,al)
    mv = _mu(T,nV,y,p,cv,hv,zv,av)
    F = [log(y[i])+u+mv[i]-log(x[i])-log(nL)-ml[i] for i in active]
    all(isfinite,F) || return nothing
    return (F=F,err=maximum(abs,F),P=P,y=y,nL=nL,nV=nV,
            hl=hl,hv=hv,cv=cv,ml=ml,mv=mv,zl=zl,zv=zv)
end

function _bderivative(trial,u,v,which,center)
    h = 1e-5
    for j in 1:8
        du,dv = which == 1 ? (h,0.0) : (0.0,h)
        a = trial(u-du,v-dv)
        b = trial(u+du,v+dv)
        if a !== nothing && b !== nothing
            return (b.F .- a.F) ./ (2*h)
        elseif b !== nothing
            return (b.F .- center.F) ./ h
        elseif a !== nothing
            return (center.F .- a.F) ./ h
        end
        h *= 0.2
    end
    return nothing
end

function _bsolve(T,x,p,cl,liquid,u,v,active)
    trial = (a,b) -> _btrial(T,x,p,cl,liquid,a,b,active)
    s = trial(u,v)
    s === nothing && return nothing
    for iteration in 1:80
        if s.err < 2e-10
            # Reject the trivial homogeneous root and any high-density
            # vapor branch reached by an iteration across a spinodal.
            s.nL > s.nV*(1+1e-5) || return nothing
            vapors = _branches(s.cv)
            isempty(vapors) && return nothing
            s.hv <= first(vapors)[2]+1e-10 || return nothing
            abs(_pressure(cl,s.hl)-s.P) <= 2e-7*s.P || return nothing
            return (converged=true,P_Pa=s.P,y_vapor=s.y,
                    rho_liquid_mol_m3=s.nL,rho_vapor_mol_m3=s.nV,
                    iterations=iteration,residual=s.err,message="",
                    lnphi_liquid=s.ml .- log(s.zl),
                    lnphi_vapor=s.mv .- log(s.zv))
        end
        a = _bderivative(trial,u,v,1,s)
        a === nothing && return nothing
        if length(active)==1
            abs(a[1]) > 1e-14 || return nothing
            du,dv = -s.F[1]/a[1],0.0
        else
            b = _bderivative(trial,u,v,2,s)
            b === nothing && return nothing
            det = a[1]*b[2]-a[2]*b[1]
            isfinite(det) && abs(det)>1e-15 || return nothing
            du = (-s.F[1]*b[2]+s.F[2]*b[1])/det
            dv = (-a[1]*s.F[2]+a[2]*s.F[1])/det
        end
        all(isfinite,(du,dv)) || return nothing
        factor = min(1.0,2.5/max(abs(du),1e-30),5.0/max(abs(dv),1e-30))
        accepted = false
        for line in 1:32
            un,vn = u+factor*du,v+factor*dv
            next = trial(un,vn)
            if next !== nothing && next.err < s.err
                u,v,s = un,vn,next
                accepted = true
                break
            end
            factor *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble(T,x,p; seed=nothing)
    length(x)==2 || throw(ArgumentError("bubble point requires two components"))
    active = findall(t -> t>0,x)
    cl = _model(T,x,p)
    intervals = _branches(cl)
    isempty(intervals) && return _bubble_failure("no stable liquid branch")
    liquid = last(intervals)
    l,r = liquid
    if seed !== nothing
        vv = length(active)==1 ? 0.0 : log(seed.y_vapor[1]/seed.y_vapor[2])
        s = _bsolve(T,x,p,cl,liquid,log(seed.rho_vapor_mol_m3),vv,active)
        s !== nothing && return s
    end

    # Estimate vapor fugacity from a low-pressure dense liquid without
    # empirical vapor-pressure or critical-property correlations.
    pmin = max(0.0,_pressure(cl,l))
    h0 = l>0 && pmin==0 ? _root(cl,0.0,liquid) : nothing
    guesses = Float64[]
    if h0 !== nothing && h0 > 0
        push!(guesses,h0)
    elseif l>0
        push!(guesses,l+min(0.006,(r-l)/5))
    else
        append!(guesses,[0.25,0.34,0.17])
    end
    if l>0
        push!(guesses,l+0.08*(r-l))
        push!(guesses,l+0.25*(r-l))
    end
    for hl in guesses
        l <= hl < r || continue
        nL = hl/cl.fac
        mu = _mu(T,nL,x,p,cl,hl,_z(cl,hl),_a(cl,hl))
        logs = [log(x[i])+log(nL)+mu[i] for i in active]
        all(isfinite,logs) || continue
        hi = maximum(logs)
        u0 = hi+log(sum(exp(t-hi) for t in logs))
        v0 = length(active)==1 ? 0.0 : logs[1]-logs[2]
        y0 = length(active)==1 ? copy(x) : _logistic(v0)
        cv = _model(T,y0,p)
        vapors = _branches(cv)
        isempty(vapors) && continue
        vapor = first(vapors)
        cap = min(vapor[2]/cv.fac,nL*(1-1e-5))
        cap > 0 || continue
        nmax = cap*(1-1e-7)
        nmin = 0.0
        if pmin>0
            hmin = _root(cv,pmin,vapor)
            hmin === nothing && continue
            nmin = hmin/cv.fac
        end
        nmax > nmin || continue
        floorN = nmin + 1e-7*(nmax-nmin)
        estimate = clamp(exp(clamp(u0,-690.0,690.0)),floorN,nmax)
        # First try the fugacity estimate itself. Other starts cover
        # cases with a positive liquid spinodal pressure.
        starts = (estimate,
                  nmin+0.35*(nmax-nmin),
                  nmin+0.75*(nmax-nmin),
                  max(floorN,min(nmax,0.5*estimate)),
                  max(floorN,min(nmax,1.6*estimate)))
        for nv in starts
            s = _bsolve(T,x,p,cl,liquid,log(nv),v0,active)
            s !== nothing && return s
        end
        if length(active)==2
            vx = log(x[1]/x[2])
            for vs in ((v0+vx)/2,vx,v0-1.0,v0+1.0)
                s = _bsolve(T,x,p,cl,liquid,log(estimate),vs,active)
                s !== nothing && return s
            end
        end
    end
    return _bubble_failure("no distinct converged liquid-vapor solution")
end

function bubble_point(T_K,x_liquid,m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    T = _positive(T_K,"T_K")
    p = _explicit(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    length(p.m)==2 || throw(ArgumentError("two components required"))
    x = _composition(x_liquid,2)
    return _bubble(T,x,p)
end

function binary_N2CH4_demo(q::NamedTuple)
    names = get(q,:species,["N2","CH4"])
    length(names)==2 && Set(strip.(names))==Set(["N2","CH4"]) ||
        throw(ArgumentError("the Titan diagram requires N2 and CH4"))
    T = _positive(get(q,:T_K,110.0),"T_K")
    x = _composition(get(q,:x,[0.0001,0.9999]),2)
    p = _nativeparams(merge(q,(species=names,)))
    s = _bubble(T,x,p)
    ix = findfirst(t -> strip(t)=="N2",names)
    return merge(s,(P=s.P_Pa,P_bar=s.P_Pa/BAR,x=x,y=s.y_vapor,
                    xN2=x[ix],yN2=s.y_vapor[ix]))
end

function binary_diagram(q::NamedTuple)
    T = _positive(get(q,:T_K,110.0),"T_K")
    names = ["N2","CH4"]
    p = _nativeparams(merge(q,(species=names,)))
    if hasproperty(q,:x_grid)
        grid = _vec(q.x_grid,"x_grid")
    else
        count = get(q,:N_N2,3000)
        count isa Integer && count >= 2 || throw(ArgumentError("N_N2 must be at least two"))
        low = Float64(get(q,:x_N2_1,0.0001))
        high = Float64(get(q,:x_N2_2,0.999))
        low < high || throw(ArgumentError("increasing grid required"))
        grid = collect(range(low,stop=high,length=count))[1:end-1]
    end
    !isempty(grid) && all(t -> 0<=t<=1,grid) ||
        throw(ArgumentError("invalid nitrogen mole fraction grid"))
    X,Y,P = Float64[],Float64[],Float64[]
    seed = nothing
    for (i,xi) in enumerate(grid)
        sol = _bubble(T,[xi,1-xi],p;seed=seed)
        if !sol.converged
            return (converged=false,x=X,y=Y,P=P,P_bar=P ./ BAR,
                    T_K=T,failed_index=i,message=sol.message)
        end
        push!(X,xi)
        push!(Y,sol.y_vapor[1])
        push!(P,sol.P_Pa)
        seed = sol
    end
    return (converged=true,x=X,y=Y,P=P,P_bar=P ./ BAR,
            T_K=T,failed_index=0,message="")
end

function write_binary_diagram(q::NamedTuple)
    results = binary_diagram(q)
    results.converged || return results
    dir = get(q,:output_dir,".")
    isdir(dir) || throw(ArgumentError("output_dir must exist"))
    L = joinpath(dir,"binary_diag_N2CH4_L.dat")
    V = joinpath(dir,"binary_diag_N2CH4_V.dat")
    for (file,values,label) in ((L,results.x,"xN2 (liq)"),(V,results.y,"yN2 (vap)"))
        open(file,"w") do io
            println(io,"# PC-SAFT-Titan -- Daniel Cordier")
            println(io,"# Temperature: ",results.T_K," K")
            println(io,"# Species 1: N2")
            println(io,"# Species 2: CH4")
            println(io,"# ",label,"   P (bar)")
            for i in eachindex(values)
                println(io,values[i]," ",results.P_bar[i])
            end
        end
    end
    return merge(results,(file_out_L=L,file_out_V=V))
end