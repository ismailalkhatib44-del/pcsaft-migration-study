# Dimensionless pressure in packing-fraction coordinates.
@inline _pz(c,e) = e * last(_az(c,e))

@inline function _slope(c,e)
    h = 1e-20
    imag(_pz(c,complex(e,h))) / h
end

function _bisect(f, l, u, fl, fu; maxiter=100)
    fl == 0 && return l
    fu == 0 && return u
    signbit(fl) != signbit(fu) || throw(ArgumentError("root is not bracketed"))
    for iteration in 1:maxiter
        mid = l + (u-l)/2
        (mid == l || mid == u) && return abs(fl) < abs(fu) ? l : u
        fm = f(mid)
        isfinite(fm) || throw(DomainError(mid,"nonfinite root residual"))
        fm == 0 && return mid
        if signbit(fm) == signbit(fl)
            l, fl = mid, fm
        else
            u, fu = mid, fm
        end
        if u-l <= 8*eps(Float64)*max(abs(l),abs(u),1e-14)
            break
        end
    end
    abs(fl) < abs(fu) ? l : u
end

# Resolve an unusually narrow pair of spinodals near a critical point.
function _minimum_slope(c,lo,hi)
    for j in 1:38
        a = (2*lo+hi)/3
        b = (lo+2*hi)/3
        if _slope(c,a) < _slope(c,b)
            hi = b
        else
            lo = a
        end
    end
    (lo+hi)/2
end

# Partition the EOS by stationary pressure. Only increasing branches can
# supply a mechanically stable homogeneous phase.
function _branches(c)
    n = 128
    grid = collect(range(0.0,stop=MAXETA,length=n+1))
    slopes = [_slope(c,e) for e in grid]
    all(isfinite,slopes) || throw(DomainError(c.m,"nonfinite pressure slope"))
    turns = Float64[]
    for i in 1:n
        a, b = grid[i], grid[i+1]
        fa, fb = slopes[i], slopes[i+1]
        if fa == 0
            push!(turns,a)
        elseif signbit(fa) != signbit(fb)
            push!(turns,_bisect(t -> _slope(c,t),a,b,fa,fb))
        end
    end
    for i in 2:n
        if 0 < slopes[i] < 0.05 && slopes[i] <= slopes[i-1] &&
           slopes[i] <= slopes[i+1] && slopes[i-1] > 0 && slopes[i+1] > 0
            a,b = grid[i-1],grid[i+1]
            t = _minimum_slope(c,a,b)
            s = _slope(c,t)
            if s < 0
                push!(turns,_bisect(e -> _slope(c,e),a,t,slopes[i-1],s))
                push!(turns,_bisect(e -> _slope(c,e),t,b,s,slopes[i+1]))
            end
        end
    end
    sort!(turns)
    cuts = Float64[0.0]
    for t in turns
        if t > cuts[end] + 1e-13 && t < MAXETA
            push!(cuts,t)
        end
    end
    push!(cuts,MAXETA)
    branches = Tuple{Float64,Float64}[]
    for i in 1:length(cuts)-1
        a,b = cuts[i],cuts[i+1]
        _slope(c,(a+b)/2) > 0 && push!(branches,(a,b))
    end
    branches
end

# Safeguarded Newton within a monotone pressure interval.
function _eta_root(c, target, interval)
    l,u = interval
    fl = _pz(c,l)-target
    fu = _pz(c,u)-target
    fl <= 0 <= fu || return nothing
    fl == 0 && return l
    fu == 0 && return u
    e = l == 0 ? min(target,0.8*u) : (l+u)/2
    if !(l < e < u)
        e = (l+u)/2
    end
    best = e
    err = Inf
    for iteration in 1:100
        f = _pz(c,e)-target
        isfinite(f) || return nothing
        if abs(f) < err
            best,err = e,abs(f)
        end
        if abs(f) <= 2e-13 * target
            return e
        end
        if f > 0
            u = e
        else
            l = e
        end
        s = _slope(c,e)
        trial = e - f/s
        if !isfinite(trial) || !(l < trial < u) || s <= 0
            trial = (l+u)/2
        end
        if trial == e || trial == l || trial == u
            break
        end
        e = trial
    end
    err <= max(2e-9*target, 5e-14*max(best,1e-12)) ? best : nothing
end

function _root_at(T,P,c,phase,units; branches=nothing, strict=false)
    br = branches === nothing ? _branches(c) : branches
    isempty(br) && return nothing
    target = P*c.vol/(units.rp*T)
    if strict && phase != :stable
        interval = phase == :vapor ? first(br) : last(br)
        return _eta_root(c,target,interval)
    end
    roots = Float64[]
    for interval in br
        e = _eta_root(c,target,interval)
        if e !== nothing && e > 0 && _slope(c,e) > 0
            push!(roots,e)
        end
    end
    isempty(roots) && return nothing
    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)
    # Gres/(RT) at common T,P and composition, A.50.
    potential = map(roots) do e
        ar,zraw = _az(c,e)
        z = target/e
        ar + z - 1 - log(z)
    end
    roots[argmin(potential)]
end

function _state(T,P,x,p,phase,units=SI)
    c = _prepare(T,x,p,units)
    e = _root_at(T,P,c,phase,units)
    e === nothing && return (converged=false, reason="no mechanically stable density root")
    rho = e/c.vol
    v = _properties(T,rho,x,p,units; target=P)
    residual = v.P_Pa-P
    if abs(residual) > max(1e-7*P,1e-5)
        return (converged=false, reason="pressure closure failed", pressure_error_Pa=residual)
    end
    merge(v,(P_Pa=P,pressure_error_Pa=residual,phase=string(phase)))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    ph = _phase(phase)
    p = _parameters(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = _composition(x,length(p.m))
    _state(T,P,xx,p,ph)
end

# Invert at fixed mass or molar density. The slope of k_ij is included
# at each trial temperature, including the final evaluation.
function _temperature(P,rho,x,p,units)
    function residual(t)
        c = _prepare(t,x,p,units)
        e = rho*c.vol
        0 < e <= MAXETA || return NaN
        rho*units.rp*t*last(_az(c,e))-P
    end
    t0 = 273.0
    f0 = residual(t0)
    if isfinite(f0) && abs(f0) <= 1e-11*P
        return t0
    end
    lo = hi = t0
    flo = fhi = f0
    for k in 1:260
        a = lo/1.10
        b = hi*1.10
        fa = residual(a)
        fb = residual(b)
        if isfinite(fa) && isfinite(flo) && fa <= 0 <= flo
            return _bisect(residual,a,lo,fa,flo)
        end
        if isfinite(fb) && isfinite(fhi) && fhi <= 0 <= fb
            return _bisect(residual,hi,b,fhi,fb)
        end
        # A packing boundary can enter an otherwise usable bracket.
        if !isfinite(fa) && isfinite(flo) && flo > 0
            left,right = a,lo
            for j in 1:55
                middle = (left+right)/2
                fm = residual(middle)
                if !isfinite(fm)
                    left = middle
                elseif fm <= 0
                    return _bisect(residual,middle,lo,fm,flo)
                else
                    right = middle
                end
            end
        end
        lo,hi,flo,fhi = a,b,fa,fb
    end
    nothing
end