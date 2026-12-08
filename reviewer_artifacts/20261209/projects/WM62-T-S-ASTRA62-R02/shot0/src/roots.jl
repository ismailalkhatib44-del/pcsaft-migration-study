# Reduced pressure is eta*Z. Its derivative has the same sign as
# the dimensional isothermal pressure derivative.
@inline _peta(c, eta) = eta*_parts(c,eta).Z

@inline function _slope(c, eta)
    t = complex(eta, CS_STEP)
    return imag(_peta(c,t))/CS_STEP
end

function _bisect_zero(f, lo, hi; iterations=75)
    fl, fh = f(lo), f(hi)
    all(isfinite, (fl,fh)) || _fail("nonfinite root bracket")
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) || _fail("root is not bracketed")
    for it in 1:iterations
        mid = (lo+hi)/2
        (mid == lo || mid == hi) && break
        fm = f(mid)
        isfinite(fm) || _fail("nonfinite root residual")
        fm == 0 && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    return abs(fl) < abs(fh) ? lo : hi
end

function _minimum_slope(c, lo, hi)
    for k in 1:42
        a = (2*lo + hi)/3
        b = (lo + 2*hi)/3
        if _slope(c,a) < _slope(c,b)
            hi = b
        else
            lo = a
        end
    end
    return (lo+hi)/2
end

# Partition at mechanical spinodals. Inspect local slope minima as well
# as sign changes so that narrow near-critical loops can be resolved.
function _branches(c)
    count = 192
    grid = [ETA_MAX*(i/count)^1.35 for i in 0:count]
    values = [_slope(c,t) for t in grid]
    all(isfinite, values) || _fail("nonfinite pressure slope")
    extra = Float64[]
    for i in 2:count
        if values[i] <= values[i-1] && values[i] < values[i+1] &&
           values[i] >= 0 && values[i] < 0.15
            t = _minimum_slope(c,grid[i-1],grid[i+1])
            _slope(c,t) < 0 && push!(extra,t)
        end
    end
    if !isempty(extra)
        append!(grid,extra)
        sort!(grid)
        values = [_slope(c,t) for t in grid]
    end
    cuts = Float64[0.0]
    for i in 1:length(grid)-1
        a, b = grid[i], grid[i+1]
        fa, fb = values[i], values[i+1]
        if fa == 0
            push!(cuts,a)
        elseif signbit(fa) != signbit(fb)
            push!(cuts,_bisect_zero(t -> _slope(c,t),a,b))
        end
    end
    push!(cuts,ETA_MAX)
    sort!(unique!(cuts))
    branches = Tuple{Float64,Float64}[]
    for i in 1:length(cuts)-1
        a,b = cuts[i],cuts[i+1]
        if b > a && _slope(c,(a+b)/2) > 0
            push!(branches,(a,b))
        end
    end
    isempty(branches) && _fail("no mechanically stable density interval")
    return branches
end

# Safeguarded Newton inversion within one increasing pressure interval.
function _invert_branch(c, target, lo, hi)
    pl = _peta(c,lo)
    ph = _peta(c,hi)
    if target < pl || target > ph
        return nothing
    end
    target == pl && return lo
    target == ph && return hi
    t = lo == 0.0 ? min(target, 0.9*hi) : (lo+hi)/2
    best = t
    err = Inf
    for it in 1:95
        f = _peta(c,t)-target
        isfinite(f) || _fail("nonfinite density residual")
        if abs(f) < err
            best, err = t, abs(f)
        end
        if abs(f) <= 2e-13*target
            return t
        end
        if f < 0
            lo = t
        else
            hi = t
        end
        if nextfloat(lo) >= hi
            break
        end
        d = _slope(c,t)
        candidate = d > 0 ? t-f/d : NaN
        if !isfinite(candidate) || !(lo < candidate < hi) || candidate == t
            candidate = (lo+hi)/2
        end
        t = candidate
    end
    for t0 in (lo,hi)
        r = abs(_peta(c,t0)-target)
        if r < err
            best,err = t0,r
        end
    end
    err <= max(3e-10*target, 4e-14*max(best,1e-12)) ||
        _fail("density inversion did not reach a representable pressure root")
    return best
end

function _density(model, T, P, x, phase)
    c = _prepare(model,T,x)
    target = P*c.volume/(model.rp*T)
    isfinite(target) && target > 0 || _fail("invalid reduced pressure")
    roots = Float64[]
    for (lo,hi) in _branches(c)
        t = _invert_branch(c,target,lo,hi)
        if t !== nothing && t > 0 && _parts(c,t).Z > 0
            push!(roots,t)
        end
    end
    isempty(roots) && _fail("no positive stable pressure root in the packing domain")
    if phase == "liquid"
        eta = last(roots)
    elseif phase == "vapor"
        eta = first(roots)
    else
        scores = map(roots) do t
            z = _parts(c,t)
            z.a + z.Z - 1 - log(z.Z)
        end
        eta = roots[argmin(scores)]
    end
    return (rho=eta/c.volume, eta=eta, root_count=length(roots),
            slope=_slope(c,eta))
end

function _state(model, T, P, x, phase; caloric=true)
    root = _density(model,T,P,x,phase)
    w = _thermo(model,T,x,root.rho; caloric=caloric)
    w.Z > 0 || _fail("a positive compressibility factor is required for fugacity")
    all(isfinite,w.lnphi) || _fail("nonfinite fugacity coefficients")
    residual = w.P_Pa - P
    abs(residual) <= max(2e-8*P, 2e-5) ||
        _fail("pressure root failed the final residual check")
    return merge(w, (P_Pa=P, pressure_residual_Pa=residual,
                     root_count=root.root_count, phase=phase,
                     dP_drho_molar=model.rp*T*root.slope))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    model = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    xx = _composition(x,length(model.m))
    ph = _phase(phase)
    return _attempt() do
        _state(model,T,P,xx,ph)
    end
end