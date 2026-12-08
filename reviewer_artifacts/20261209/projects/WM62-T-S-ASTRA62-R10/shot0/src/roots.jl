# Find mechanically stable intervals of the isotherm. Work in eta so
# bracketing has no dependence on the magnitude of the molar density.
@inline function _slope(c,t)
    h = 1.0e-6
    return ((t+h)*_Z(c,t+h)-(t-h)*_Z(c,t-h))/(2*h)
end

function _turn(c,left,right,positive_left)
    for i in 1:45
        mid = (left+right)/2
        if (_slope(c,mid)>0) == positive_left
            left = mid
        else
            right = mid
        end
    end
    return (left+right)/2
end

function _intervals(c)
    intervals = Tuple{Float64,Float64}[]
    start = 0.0
    left = 0.0
    positive = true
    # Additional points close to zero help with very long chains.
    grid = (1.0e-9,1.0e-8,1.0e-7,1.0e-6,1.0e-5,1.0e-4,5.0e-4,1.0e-3)
    for right in grid
        d = _slope(c,right)
        isfinite(d) || throw(DomainError(right,"nonfinite pressure slope"))
        now = d>0
        if now != positive
            edge = _turn(c,left,right,positive)
            if positive
                push!(intervals,(start,edge))
            else
                start = edge
            end
        end
        left = right
        positive = now
    end
    # Resolve a shallow minimum in the derivative near a critical point.
    previous = left
    dprevious = _slope(c,left)
    dleft = dprevious
    for j in 1:300
        right = ETA_MAX*j/300
        dright = _slope(c,right)
        isfinite(dright) || throw(DomainError(right,"nonfinite pressure slope"))
        now = dright>0
        if positive && now && dleft>0 && dleft<0.04 &&
           dleft<dprevious && dleft<dright && previous<left
            a,b = previous,right
            for k in 1:20
                u = (2*a+b)/3
                v = (a+2*b)/3
                if _slope(c,u)<_slope(c,v)
                    b = v
                else
                    a = u
                end
            end
            t = (a+b)/2
            if _slope(c,t)<0
                lo = _turn(c,previous,t,true)
                hi = _turn(c,t,right,false)
                push!(intervals,(start,lo))
                start = hi
            end
        elseif now != positive
            edge = _turn(c,left,right,positive)
            if positive
                push!(intervals,(start,edge))
            else
                start = edge
            end
        end
        previous = left
        dprevious = dleft
        left = right
        dleft = dright
        positive = now
    end
    positive && push!(intervals,(start,ETA_MAX))
    return intervals
end

# Safeguarded Newton iteration on a positive-slope interval.
# NaN denotes an interval without a pressure crossing.
function _eta_for(c,P,interval)
    lo,hi = interval
    target = P*c.vol/(c.units.Rp*c.T)
    flo = lo*_Z(c,lo)-target
    fhi = hi*_Z(c,hi)-target
    if !(isfinite(flo) && isfinite(fhi)) || flo>0 || fhi<0
        return NaN
    end
    flo == 0 && return lo
    fhi == 0 && return hi
    t = lo == 0 && 0 < target < hi ? target : (lo+hi)/2
    best = t
    besterr = Inf
    for iter in 1:90
        f = t*_Z(c,t)-target
        isfinite(f) || return NaN
        if abs(f)<besterr
            besterr = abs(f)
            best = t
        end
        if abs(f) <= 2.0e-13*abs(target)
            return t
        end
        if f>0
            hi = t
        else
            lo = t
        end
        if hi-lo <= 4*eps(max(abs(hi),abs(lo)))
            break
        end
        slope = _slope(c,t)
        trial = t-f/slope
        if !isfinite(trial) || slope<=0 || trial<=lo || trial>=hi || trial==t
            trial = (lo+hi)/2
        end
        t = trial
    end
    return besterr <= max(2.0e-8*abs(target),3.0e-14*abs(best)) ? best : NaN
end

function _roots(c,P,intervals=_intervals(c))
    roots = Float64[]
    for interval in intervals
        t = _eta_for(c,P,interval)
        if isfinite(t) && t>0 && _slope(c,t)>0
            if isempty(roots) || abs(t-last(roots)) > 1.0e-11*max(t,last(roots))
                push!(roots,t)
            end
        end
    end
    return roots
end

function _select(c,P,phase)
    roots = _roots(c,P)
    isempty(roots) && throw(DomainError(P,"no positive-slope density root in the packing domain"))
    if phase == :liquid
        t = last(roots)
    elseif phase == :vapor
        t = first(roots)
    else
        gmin = Inf
        t = first(roots)
        for trial in roots
            r = trial/c.vol
            Z = P/(r*c.units.Rp*c.T)
            g = _alpha(c,r)+Z-1-log(Z)
            if g<gmin
                t = trial
                gmin = g
            end
        end
    end
    r = t/c.vol
    residual = _pressure(c,r)-P
    abs(residual) <= max(5.0e-8*P,1.0e-5) ||
        throw(ErrorException("pressure inversion failed the residual check"))
    Z = P/(r*c.units.Rp*c.T)
    return (rho=r,Z=Z,eta=t,nroots=length(roots),residual=residual)
end

function evaluate_state(T_K,P_Pa,x,m,sigma_A,epsilon_K,molar_mass_g_mol,kij,phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    p = _parameters(x,m,sigma_A,epsilon_K,kij,molar_mass_g_mol)
    ph = _phase(phase)
    c = _prepare(T,p.x,p)
    sol = _select(c,P,ph)
    r,Z = sol.rho,sol.Z
    mu,a = _chemical(c,p,r,Z)
    lp = mu .- log(Z)
    cal = _caloric(c,p,r,Z)
    all(isfinite,mu) && all(isfinite,lp) &&
        all(isfinite,(r,Z,cal.Ares_J_mol,cal.Hres_J_mol,cal.Sres_J_mol_K)) ||
        throw(ErrorException("nonfinite state properties"))
    return merge((converged=true,T_K=T,P_Pa=P,rho_mol_m3=r,
                  rho_kg_m3=r*sum(p.x .* p.mass),Z=Z,eta=sol.eta,
                  lnphi=lp,muskT_k=mu,root_count=sol.nroots,
                  pressure_residual_Pa=sol.residual),cal)
end