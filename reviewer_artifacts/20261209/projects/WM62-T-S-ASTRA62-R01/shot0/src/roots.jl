# Identify mechanically increasing portions of an isotherm. A local
# minimum search improves resolution of close spinodal pairs.
function _spinodal(p, lo, hi)
    fl = _slope(p, lo)
    for k in 1:70
        mid = (lo + hi)/2
        (mid == lo || mid == hi) && break
        fm = _slope(p, mid)
        if (fm > 0) == (fl > 0)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    return (lo + hi)/2
end

function _slope_minimum(p, lo, hi)
    for k in 1:40
        a = (2*lo + hi)/3
        b = (lo + 2*hi)/3
        if _slope(p,a) < _slope(p,b)
            hi = b
        else
            lo = a
        end
    end
    return (lo + hi)/2
end

function _segments(p)
    # Fine near the dilute limit, with additional logarithmic points
    # for unusually large segment numbers or low temperatures.
    grid = Float64[0.0]
    for j in -15:-4
        push!(grid, 10.0^j)
    end
    for j in 1:220
        push!(grid, ETA_MAX * (j/220)^1.35)
    end
    sort!(grid)
    unique!(grid)
    slopes = [_slope(p,e) for e in grid]
    all(isfinite, slopes) || throw(DomainError(p.T, "nonfinite pressure slope"))
    extra = Float64[]
    for j in 2:(length(grid)-1)
        if 0 < slopes[j] < 0.1 && slopes[j] <= slopes[j-1] &&
           slopes[j] <= slopes[j+1]
            e = _slope_minimum(p, grid[j-1], grid[j+1])
            _slope(p,e) < 0 && push!(extra,e)
        end
    end
    if !isempty(extra)
        append!(grid,extra)
        sort!(grid)
        unique!(grid)
        slopes = [_slope(p,e) for e in grid]
    end
    bounds = Float64[0.0]
    for j in 1:(length(grid)-1)
        if (slopes[j] > 0) != (slopes[j+1] > 0)
            e = _spinodal(p,grid[j],grid[j+1])
            e > bounds[end] && push!(bounds,e)
        end
    end
    bounds[end] < ETA_MAX && push!(bounds, ETA_MAX)
    branches = Tuple{Float64,Float64}[]
    for j in 1:(length(bounds)-1)
        a, b = bounds[j], bounds[j+1]
        if _slope(p,(a+b)/2) > 0
            push!(branches,(a,b))
        end
    end
    return branches
end

function _invert_branch(p, pressure, interval)
    lo, hi = interval
    target = pressure * p.v / (p.rp * p.T)
    f0 = _redpressure(p,lo) - target
    f1 = _redpressure(p,hi) - target
    if !(isfinite(f0) && isfinite(f1)) || f0 > 0 || f1 < 0
        return NaN
    end
    f0 == 0 && return lo
    f1 == 0 && return hi
    if lo == 0.0 && 0 < 2*target < hi
        trial = 2*target
        if _redpressure(p,trial) >= target
            hi = trial
        end
    end
    # Safeguarded Newton iterations in eta.
    e = lo == 0.0 && lo < target < hi ? target : (lo+hi)/2
    best = e
    err = Inf
    for k in 1:110
        f = _redpressure(p,e) - target
        if abs(f) < err
            best = e
            err = abs(f)
        end
        abs(f) <= 2.0e-13 * abs(target) && return e
        if f > 0
            hi = e
        else
            lo = e
        end
        mid = (lo + hi)/2
        (mid == lo || mid == hi) && break
        s = _slope(p,e)
        proposal = e - f/s
        if !isfinite(proposal) || proposal <= lo || proposal >= hi ||
           abs(proposal-e) > 0.8*(hi-lo)
            proposal = mid
        end
        e = proposal
    end
    for t in (lo,hi)
        er = abs(_redpressure(p,t) - target)
        if er < err
            best = t
            err = er
        end
    end
    return best
end

function _density(p, pressure, phase)
    branches = _segments(p)
    roots = Float64[]
    for branch in branches
        e = _invert_branch(p, pressure, branch)
        if isfinite(e) && e > 0 && _slope(p,e) > 0
            r = e/p.v
            err = abs(_pressure_eta(p,e) - pressure)
            if err <= max(1.0e-7, 2.0e-8*pressure)
                push!(roots,r)
            end
        end
    end
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    # At fixed T,P,x compare residual Gibbs energies of homogeneous roots.
    best = NaN
    gmin = Inf
    for r in roots
        e = r*p.v
        z = _z(p,e)
        z > 0 || continue
        g = _helm(p,e) + z - 1 - log(z)
        if g < gmin
            best = r
            gmin = g
        end
    end
    return best
end

function _failed_state(n, reason)
    return (converged=false, reason=reason, rho_mol_m3=NaN, rho_kg_m3=NaN,
            T_K=NaN, P_Pa=NaN, Z=NaN, eta=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
            Gres_J_mol=NaN, lnphi=fill(NaN,n), muskT_k=fill(NaN,n),
            hres_RT=NaN, ares_reduced=NaN, dares_dT=NaN)
end

function _state(c, T, P, x, phase)
    p = _prepare(c,T,x)
    rho = _density(p,P,phase)
    isfinite(rho) || return _failed_state(length(x),"no increasing pressure root in the packing domain")
    return _properties(c,T,x,rho)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    T = _positive(T_K,"T_K")
    P = _positive(P_Pa,"P_Pa")
    ph = _phase(phase)
    c = _model(m,sigma_A,epsilon_K,molar_mass_g_mol,kij)
    z = _composition(x,length(c.m))
    return _state(c,T,P,z,ph)
end

# Pressure-temperature inversion at fixed density. Recalculate k(T) on
# every evaluation, and bracket the positive-temperature root near 273 K.
function _temperature(c, x, P, rho)
    function residual(T)
        p = _prepare(c,T,x)
        e = rho*p.v
        if !(0 < e <= ETA_MAX)
            return NaN
        end
        return _pressure_eta(p,e) - P
    end
    t0 = 273.0
    f0 = residual(t0)
    for k in 1:60
        isfinite(f0) && break
        t0 *= 1.5
        f0 = residual(t0)
    end
    isfinite(f0) || return NaN
    abs(f0) <= 1.0e-11*P && return t0
    lo = hi = t0
    fl = fh = f0
    found = false
    for j in 1:120
        if fl > 0
            trial = lo/1.35
            f = residual(trial)
            if !isfinite(f)
                # Locate the lowest temperature consistent with close packing.
                left, right = trial, lo
                for k in 1:60
                    mid = (left+right)/2
                    if isfinite(residual(mid))
                        right = mid
                    else
                        left = mid
                    end
                end
                trial = right
                f = residual(trial)
                if !isfinite(f) || f > 0
                    break
                end
            end
            hi, fh = lo, fl
            lo, fl = trial, f
        else
            trial = hi*1.35
            f = residual(trial)
            isfinite(f) || break
            lo, fl = hi, fh
            hi, fh = trial, f
        end
        if fl <= 0 <= fh
            found = true
            break
        end
    end
    found || return NaN
    best = abs(fl) < abs(fh) ? lo : hi
    er = min(abs(fl),abs(fh))
    for j in 1:100
        mid = (lo+hi)/2
        (mid == lo || mid == hi) && break
        f = residual(mid)
        isfinite(f) || return NaN
        if abs(f) < er
            best, er = mid, abs(f)
        end
        abs(f) <= 1.0e-11*P && return mid
        if f > 0
            hi = mid
        else
            lo = mid
        end
    end
    return er <= max(1.0e-6,1.0e-8*P) ? best : NaN
end