# Pressure coordinates in this file use p = P/(RT), with units mol/m^3.
struct DensityBranch
    lo::Float64
    hi::Float64
    pmin::Float64
    pmax::Float64
end

function _turning_point(s, left, right)
    fl = _slope(s, left)
    fl == 0.0 && return left
    for iteration in 1:70
        mid = 0.5 * (left + right)
        (mid == left || mid == right) && break
        fm = _slope(s, mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return 0.5 * (left + right)
end

# Refine a sampled local minimum of the slope. This also detects narrow
# subcritical loops whose two spinodals fall between adjacent grid points.
function _slope_minimum(s, left, right)
    for iteration in 1:48
        t = (right - left) / 3.0
        a = left + t
        b = right - t
        if _slope(s, a) < _slope(s, b)
            right = b
        else
            left = a
        end
    end
    return 0.5 * (left + right)
end

function _branches(s)
    isfinite(s.b) && s.b > 0.0 ||
        throw(DomainError(s.b, "invalid molecular volume scale"))
    cuts = Float64[0.0]
    ngrid = 160
    e0 = 0.0
    h0 = 1.0
    e1 = 0.0
    h1 = 1.0
    for i in 1:ngrid
        e2 = ETA_MAX * (i / ngrid)^2
        h2 = _slope(s, e2)
        isfinite(h2) || error("nonfinite pressure slope")
        if h2 == 0.0
            push!(cuts, e2)
        elseif h1 != 0.0 && signbit(h1) != signbit(h2)
            push!(cuts, _turning_point(s, e1, e2))
        end
        if i >= 2 && 0.0 < h1 < 0.08 && h1 <= h0 && h1 < h2 &&
           h0 > 0.0 && h2 > 0.0
            emin = _slope_minimum(s, e0, e2)
            if _slope(s, emin) < 0.0
                push!(cuts, _turning_point(s, e0, emin))
                push!(cuts, _turning_point(s, emin, e2))
            end
        end
        e0, h0 = e1, h1
        e1, h1 = e2, h2
    end
    push!(cuts, ETA_MAX)
    sort!(cuts)
    branches = DensityBranch[]
    for i in 1:(length(cuts) - 1)
        lo = cuts[i]
        hi = cuts[i + 1]
        hi > lo || continue
        if _slope(s, 0.5 * (lo + hi)) > 0.0
            pl = _reduced_pressure(s, lo)
            ph = _reduced_pressure(s, hi)
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(branches, DensityBranch(lo, hi, pl, ph))
            end
        end
    end
    return branches
end

# Solve on a monotone branch. Bisection is performed on eta*Z so that
# the objective is dimensionless and well scaled at ordinary densities.
function _branch_root(s, branch::DensityBranch, p)
    if !(branch.pmin <= p <= branch.pmax)
        return nothing
    end
    lo = branch.lo
    hi = branch.hi
    target = p * s.b
    if p == branch.pmin
        return lo
    elseif p == branch.pmax
        return hi
    end
    if lo == 0.0 && target > 0.0
        test = min(hi, 2.0 * target)
        if test * (1.0 + _zres(s, test)) >= target
            hi = test
        end
    end
    best = hi
    err = Inf
    for iteration in 1:100
        mid = 0.5 * (lo + hi)
        fm = mid * (1.0 + _zres(s, mid)) - target
        isfinite(fm) || return nothing
        if abs(fm) < err
            best = mid
            err = abs(fm)
        end
        if fm == 0.0 || mid == lo || mid == hi
            break
        elseif fm > 0.0
            hi = mid
        else
            lo = mid
        end
    end
    # A dense liquid at very low pressure can have substantial cancellation
    # between the repulsive and attractive contributions to Z.
    tolerance = 2.0e-11 * abs(target) + 5.0e-13 * max(best, 1.0e-12)
    return err <= tolerance ? best : nothing
end

function _roots(s, p)
    roots = Float64[]
    for br in _branches(s)
        e = _branch_root(s, br, p)
        if e !== nothing && e > 0.0
            if isempty(roots) || abs(roots[end] - e) > 1.0e-12 * e
                push!(roots, e)
            end
        end
    end
    return roots
end

# The two extreme branches are used explicitly during coexistence searches.
# This prevents a liquid iteration from silently jumping to a vapor root.
function _phase_point(s, sx, branch, p)
    eta = _branch_root(s, branch, p)
    (eta === nothing || eta <= 0.0) && return nothing
    rho = eta / s.b
    z = p / rho
    slope = _slope(s, eta)
    (z > 0.0 && slope > 1.0e-11) || return nothing
    a = _helmholtz(s, eta)
    ex = rho * sx.b
    ax = imag(_helmholtz(sx, ex)) / CS_STEP
    zx = imag(_zres(sx, ex)) / CS_STEP
    all(isfinite, (rho, z, a, ax, zx, slope)) || return nothing
    return (rho=rho, eta=eta, z=z, a=a, ax=ax, zx=zx, slope=slope)
end