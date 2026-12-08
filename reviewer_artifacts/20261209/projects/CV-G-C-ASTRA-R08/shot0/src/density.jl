_signchange(a, b) = (a < 0 && b > 0) || (a > 0 && b < 0)

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    _signchange(flo, fhi) ||
        throw(ArgumentError("internal root bracket does not straddle zero"))
    for iteration in 1:110
        mid = lo + (hi - lo) / 2
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite value during root refinement"))
        if fm == 0 || hi - lo <= 2e-13 * max(abs(mid), 1e-10)
            return mid
        end
        if _signchange(flo, fm)
            hi = mid
        else
            lo = mid
            flo = fm
        end
    end
    return lo + (hi - lo) / 2
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1) / 2
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:50
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? (a, fa) : (b, fb)
end

function _distinct_sorted(v; tolerance = 5e-12)
    sort!(v)
    result = Float64[]
    for z in v
        if isempty(result) || abs(z - last(result)) > tolerance
            push!(result, z)
        end
    end
    return result
end

# Partition the isotherm at stationary pressures, so pressure inversion
# takes place only on increasing branches. The logarithmic portion resolves
# small packing fractions; extremum refinement helps near criticality.
function _branches(c)
    grid = sort!(unique(vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, log10(0.02); length = 85)),
        collect(range(0.02, ETA_MAX; length = 401)),
    )))
    slope(e) = _point(c, e).dpdeta
    values = [slope(e) for e in grid]
    all(isfinite, values) ||
        throw(ErrorException("nonfinite EOS derivatives during density search"))

    spinodals = Float64[]
    for i in 1:(length(grid) - 1)
        values[i] == 0 && push!(spinodals, grid[i])
        if _signchange(values[i], values[i + 1])
            push!(spinodals, _bisect(slope, grid[i], grid[i + 1]))
        end
    end

    # A narrow pair of spinodals can fall between positive grid samples.
    for i in 2:(length(grid) - 1)
        left, center, right = values[i - 1], values[i], values[i + 1]
        if center > 0 && center < left && center < right
            e, v = _golden_minimum(slope, grid[i - 1], grid[i + 1])
            if v < 0
                push!(spinodals, _bisect(slope, grid[i - 1], e))
                push!(spinodals, _bisect(slope, e, grid[i + 1]))
            end
        elseif center < 0 && center > left && center > right
            e, v = _golden_minimum(z -> -slope(z), grid[i - 1], grid[i + 1])
            if v < 0
                push!(spinodals, _bisect(slope, grid[i - 1], e))
                push!(spinodals, _bisect(slope, e, grid[i + 1]))
            end
        end
    end

    filter!(e -> 0 < e < ETA_MAX, spinodals)
    edges = vcat(0.0, _distinct_sorted(spinodals), ETA_MAX)
    branches = Tuple{Float64,Float64}[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        if slope((lo + hi) / 2) > 0
            push!(branches, (lo, hi))
        end
    end
    return branches
end

function _invert_branch(c, P, lo, hi)
    prefactor = R * c.T / c.k3
    eta = lo == 0 ? clamp(P / prefactor, nextfloat(lo), prevfloat(hi)) :
                   (lo + hi) / 2
    for iteration in 1:110
        q = _point(c, eta)
        residual = q.P - P
        roundoff = 64 * eps(Float64) * prefactor *
                   max(eta, 1e-300) * (1 + abs(q.Z))
        tolerance = max(2e-12 * P, roundoff, 1e-290)
        abs(residual) <= tolerance && return eta

        if residual > 0
            hi = eta
        else
            lo = eta
        end
        hi - lo <= 8 * eps(Float64) * max(abs(eta), 1e-300) &&
            return lo + (hi - lo) / 2

        candidate = q.dpdeta > 0 ? eta - residual / q.dpdeta : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + (hi - lo) / 2
        end
        candidate == eta && return eta
        eta = candidate
    end
    return eta
end

function _pressure_roots(c, branches, P)
    roots = Float64[]
    prefactor = R * c.T / c.k3
    for (lo, hi) in branches
        plo, phi = _point(c, lo).P, _point(c, hi).P
        if plo <= P <= phi
            eta = _invert_branch(c, P, lo, hi)
            q = _point(c, eta)
            tolerance = max(
                2e-9 * P,
                256 * eps(Float64) * prefactor * eta * (1 + abs(q.Z)),
                1e-280,
            )
            if eta > 0 && abs(q.P - P) <= tolerance &&
               q.dpdeta >= -1e-10 * prefactor
                push!(roots, eta)
            end
        end
    end
    return _distinct_sorted(roots)
end

function _g_pressure(c, eta, P)
    q = _point(c, eta)
    Z = P / (R * c.T * q.rho)
    return q.a + Z - 1 - log(Z)
end