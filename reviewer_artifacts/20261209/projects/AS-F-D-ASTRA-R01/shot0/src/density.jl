struct DensityContext
    T::Float64
    x::Vector{Float64}
    parameters::Parameters
    c3::Float64
    pscale::Float64
end

function _density_context(T, x, p)
    c3 = _moments(T, x, p).c3
    scale = R * T / (NUMBER_DENSITY_FACTOR * c3)
    if !isfinite(c3) || c3 <= 0.0 || !isfinite(scale) || scale <= 0.0
        throw(DomainError(c3, "temperature or parameters exceed numerical range"))
    end
    return DensityContext(T, x, p, c3, scale)
end

function _pressure_eta(ctx, eta)
    q = _helmholtz(ctx.T, eta / ctx.c3, ctx.x, ctx.parameters)
    return ctx.pscale * eta * q.Z
end

function _pressure_slope(ctx, eta)
    return imag(_pressure_eta(ctx, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

function _bisect_zero(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ArgumentError("internal root bracket does not change sign"))
    for iteration in 1:100
        mid = left + 0.5 * (right - left)
        fm = f(mid)
        if fm == 0.0 || right - left <= 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return left + 0.5 * (right - left)
end

function _golden_minimum(f, left, right)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = right - ratio * (right - left)
    b = left + ratio * (right - left)
    fa = f(a)
    fb = f(b)
    for iteration in 1:56
        if fa < fb
            right = b
            b = a
            fb = fa
            a = right - ratio * (right - left)
            fa = f(a)
        else
            left = a
            a = b
            fa = fb
            b = left + ratio * (right - left)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Each branch is (eta_left, eta_right, pressure_left, pressure_right).
# Spinodals partition the isotherm into intervals with monotone pressure.
function _stable_branches(ctx)
    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-14), log(0.03); length=96)),
        collect(range(0.0, ETA_LIMIT; length=481))
    )
    sort!(grid)
    unique!(grid)
    slopes = [_pressure_slope(ctx, e) for e in grid]
    all(isfinite, slopes) ||
        throw(DomainError(ctx.T, "nonfinite isotherm derivative"))

    # A narrow negative-slope interval close to a critical point can fall
    # between grid points. Refine sampled positive local minima as well.
    extras = Float64[]
    for i in 2:(length(grid) - 1)
        if slopes[i] > 0.0 &&
           slopes[i] < slopes[i - 1] &&
           slopes[i] < slopes[i + 1]
            e = _golden_minimum(z -> _pressure_slope(ctx, z),
                                grid[i - 1], grid[i + 1])
            if _pressure_slope(ctx, e) < 0.0
                push!(extras, e)
            end
        end
    end
    if !isempty(extras)
        append!(grid, extras)
        sort!(grid)
        unique!(grid)
        slopes = [_pressure_slope(ctx, e) for e in grid]
    end

    cuts = [0.0, ETA_LIMIT]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0
            push!(cuts, grid[i])
        end
        if slopes[i] != 0.0 && slopes[i + 1] != 0.0 &&
           signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(cuts, _bisect_zero(e -> _pressure_slope(ctx, e),
                                     grid[i], grid[i + 1]))
        end
    end
    sort!(cuts)
    distinct = Float64[]
    for e in cuts
        if isempty(distinct) || e - last(distinct) > 5.0e-14
            push!(distinct, e)
        end
    end

    branches = NTuple{4,Float64}[]
    for i in 1:(length(distinct) - 1)
        left = distinct[i]
        right = distinct[i + 1]
        if _pressure_slope(ctx, 0.5 * (left + right)) > 0.0
            pl = _pressure_eta(ctx, left)
            pr = _pressure_eta(ctx, right)
            if isfinite(pl) && isfinite(pr) && pr > pl
                push!(branches, (left, right, pl, pr))
            end
        end
    end
    return branches
end

function _invert_branch(ctx, P, branch)
    left, right, pl, pr = branch
    (P >= pl && P <= pr) || return nothing
    ideal = P / ctx.pscale
    eta = left < ideal < right ? ideal : left + 0.5 * (right - left)

    for iteration in 1:160
        value = _pressure_eta(ctx, eta)
        isfinite(value) || return nothing
        residual = value - P
        tolerance = 2.0e-10 * P +
                    16.0 * eps(Float64) * abs(ctx.pscale * eta) +
                    floatmin(Float64)
        if abs(residual) <= tolerance
            return eta
        end

        if residual < 0.0
            left = eta
        else
            right = eta
        end
        slope = _pressure_slope(ctx, eta)
        trial = eta - residual / slope
        if !isfinite(trial) || !(left < trial < right) || slope <= 0.0
            trial = left + 0.5 * (right - left)
        end
        if trial == eta || trial == left || trial == right
            return nothing
        end
        eta = trial
    end
    return nothing
end

function _density_roots(ctx, P, branches)
    roots = Float64[]
    for branch in branches
        eta = _invert_branch(ctx, P, branch)
        eta === nothing && continue
        eta > 0.0 && eta < ETA_LIMIT || continue
        _pressure_slope(ctx, eta) > 0.0 || continue
        q = _helmholtz(ctx.T, eta / ctx.c3, ctx.x, ctx.parameters)
        if !all(isfinite, (q.a, q.Z)) || q.Z <= 0.0
            continue
        end
        if isempty(roots) ||
           all(e -> abs(log(eta / e)) > 1.0e-8, roots)
            push!(roots, eta)
        end
    end
    sort!(roots)
    return roots
end