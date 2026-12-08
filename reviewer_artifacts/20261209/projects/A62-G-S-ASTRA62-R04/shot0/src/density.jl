# Internally pressure is divided by RT, giving units of mol/m^3.
# The slope B is (dP/drho)_T,x / (RT).
struct Branch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

@inline function _mechanical(c, e::Float64)
    a = _energy(c, _radial(e))
    z = 1.0+a.r
    return (p=(e/c.vol)*z, B=_slope(a), Z=z, a=a.v)
end

@inline _B(c,e) = _mechanical(c,e).B

function _spinodal(c, lo, hi)
    flo = _B(c,lo)
    fhi = _B(c,hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    for _ in 1:75
        mid = (lo+hi)*0.5
        (mid == lo || mid == hi) && return mid
        fm = _B(c,mid)
        fm == 0.0 && return mid
        if (fm > 0.0) == (flo > 0.0)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo+hi)*0.5
end

# Refine an extremum of the pressure slope. A shallow negative minimum
# can lie between adjacent grid points near the critical temperature.
function _extremum(c, lo, hi, signfactor)
    for _ in 1:38
        u = lo + (hi-lo)/3.0
        v = hi - (hi-lo)/3.0
        if signfactor*_B(c,u) < signfactor*_B(c,v)
            hi = v
        else
            lo = u
        end
    end
    return 0.5*(lo+hi)
end

function _branches(c)
    grid = Float64[0.0]
    for i in -13:-3
        push!(grid, 10.0^i)
    end
    for i in 1:256
        push!(grid, ETA_MAX*(i/256.0))
    end

    slopes = [_B(c,e) for e in grid]
    all(isfinite, slopes) ||
        throw(DomainError(c.vol, "nonfinite pressure derivative"))

    extra = Float64[]
    for i in 2:(length(grid)-1)
        l, h, r = slopes[i-1], slopes[i], slopes[i+1]
        if h > 0.0 && h <= l && h < r
            e = _extremum(c,grid[i-1],grid[i+1],1.0)
            _B(c,e) < 0.0 && push!(extra,e)
        elseif h < 0.0 && h >= l && h > r
            e = _extremum(c,grid[i-1],grid[i+1],-1.0)
            _B(c,e) > 0.0 && push!(extra,e)
        end
    end

    if !isempty(extra)
        append!(grid,extra)
        sort!(grid)
        unique!(grid)
        slopes = [_B(c,e) for e in grid]
    end

    intervals = Branch[]
    start = 0.0
    increasing = true

    for i in 2:length(grid)
        current = slopes[i] >= 0.0
        if current != increasing
            turn = _spinodal(c,grid[i-1],grid[i])
            if increasing
                if turn > start
                    push!(intervals,Branch(start,turn,
                        _mechanical(c,start).p,_mechanical(c,turn).p))
                end
            else
                start = turn
            end
            increasing = current
        end
    end

    if increasing && ETA_MAX > start
        push!(intervals, Branch(start,ETA_MAX,
            _mechanical(c,start).p,_mechanical(c,ETA_MAX).p))
    end
    return intervals
end

# Invert one mechanically increasing interval using safeguarded Newton
# steps. A sign bracket is maintained even for nearly flat isotherms.
function _root(c, b::Branch, target::Float64)
    (isfinite(target) && target > 0.0) || return nothing
    (b.pmin <= target <= b.pmax) || return nothing

    lo, hi = b.lo, b.hi
    if target == b.pmin
        return lo
    elseif target == b.pmax
        return hi
    end

    e = target*c.vol
    if !(lo < e < hi)
        e = 0.5*(lo+hi)
    end
    best = e
    besterr = Inf

    for _ in 1:110
        a = _mechanical(c,e)
        err = a.p-target
        isfinite(err) || return nothing
        if abs(err) < besterr
            best = e
            besterr = abs(err)
        end
        if abs(err) <= 4.0e-14*target
            return e
        end

        if err > 0.0
            hi = e
        else
            lo = e
        end

        mid = 0.5*(lo+hi)
        (mid == lo || mid == hi) && break
        trial = a.B > 0.0 ? e-err*c.vol/a.B : mid
        if !(lo < trial < hi) || trial == e
            trial = mid
        end
        e = trial
    end

    # Cancellation in Z limits attainable absolute accuracy for a liquid
    # at very low pressure. Check against both pressure and density scales.
    tolerance = 2.0e-10*target + 3.0e-13*(best/c.vol)
    return besterr <= tolerance ? best : nothing
end

function _select_root(c, target, phase)
    roots = Float64[]
    for branch in _branches(c)
        e = _root(c,branch,target)
        if e !== nothing && e > 0.0
            a = _mechanical(c,e)
            if a.B >= -1.0e-10 && isfinite(a.a)
                push!(roots,e)
            end
        end
    end
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    # At fixed T, P and x, the ideal Gibbs term is common to all roots.
    chosen = first(roots)
    bestg = Inf
    for e in roots
        a = _mechanical(c,e)
        z = target*c.vol/e
        g = a.a + (z-1.0) - log(z)
        if g < bestg
            bestg = g
            chosen = e
        end
    end
    return chosen
end