# Density roots are bracketed on mechanically monotone intervals separated by
# spinodals. The finite search covers the physical packing domain; failure to
# find or refine a root is never reported as a successful thermodynamic state.

function bisect_slope(iso, left, right, sl)
    for iteration in 1:80
        mid = (left + right) / 2.0
        sm = pressure_slope(iso, mid)
        isfinite(sm) || return mid
        if sm == 0.0 || right - left <= 2.0e-14
            return mid
        end
        if signbit(sm) == signbit(sl)
            left = mid
            sl = sm
        else
            right = mid
        end
    end
    return (left + right) / 2.0
end

function turning_points(iso)
    # Logarithmic coverage resolves dilute extrema of long-chain systems;
    # the uniform part resolves ordinary vapor/liquid spinodals.
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-14), log(0.02), length = 160)))
    append!(grid, collect(range(0.001, ETA_MAX, length = 1200)))
    sort!(grid)
    unique!(grid)

    turns = Float64[]
    previous_eta = grid[1]
    previous_slope = pressure_slope(iso, previous_eta)
    for eta in grid[2:end]
        slope = pressure_slope(iso, eta)
        if isfinite(slope) && isfinite(previous_slope)
            if slope == 0.0
                push!(turns, eta)
            elseif previous_slope != 0.0 &&
                   signbit(slope) != signbit(previous_slope)
                root = bisect_slope(iso, previous_eta, eta, previous_slope)
                if isempty(turns) || abs(root - turns[end]) > 1.0e-10
                    push!(turns, root)
                end
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    return turns
end

reduced_pressure(iso, eta) = eta * at_eta(iso, eta).Z

function refine_density_root(iso, target, left, right)
    fl = reduced_pressure(iso, left) - target
    fr = reduced_pressure(iso, right) - target
    fl <= 0.0 && fr >= 0.0 || return nothing
    fl == 0.0 && return left
    fr == 0.0 && return right

    eta = left + (right - left) * (-fl) / (fr - fl)
    if !(left < eta < right)
        eta = (left + right) / 2.0
    end
    best = eta
    besterror = Inf
    tolerance = max(2.0e-12 * target, 2.0e-15)
    for iteration in 1:120
        f = reduced_pressure(iso, eta) - target
        isfinite(f) || return nothing
        if abs(f) < besterror
            best = eta
            besterror = abs(f)
        end
        abs(f) <= tolerance && return eta
        if f < 0.0
            left = eta
        else
            right = eta
        end
        if right - left <= 8.0 * eps(max(abs(eta), 1.0e-8))
            return best
        end
        slope = pressure_slope(iso, eta)
        candidate = eta - f / slope
        width = right - left
        if !isfinite(candidate) ||
           candidate <= left + 0.02 * width ||
           candidate >= right - 0.02 * width
            candidate = (left + right) / 2.0
        end
        eta = candidate
    end
    return besterror <= 10.0 * tolerance ? best : nothing
end

function density_roots(iso, P; turns = nothing)
    tp = turns === nothing ? turning_points(iso) : turns
    boundaries = vcat(0.0, tp, ETA_MAX)
    target = P * iso.c / (R * iso.T)
    isfinite(target) && target > 0.0 ||
        throw(ConvergenceError("pressure or packing scale is outside numerical range"))
    roots = Float64[]
    for i in 1:(length(boundaries) - 1)
        left, right = boundaries[i], boundaries[i + 1]
        pressure_slope(iso, (left + right) / 2.0) > 0.0 || continue
        fl = reduced_pressure(iso, left) - target
        fr = reduced_pressure(iso, right) - target
        isfinite(fl) && isfinite(fr) || continue
        fl <= 0.0 && fr >= 0.0 || continue
        eta = refine_density_root(iso, target, left, right)
        eta === nothing && continue
        eta > 0.0 && pressure_slope(iso, eta) > 0.0 || continue
        result = at_eta(iso, eta)
        result.Z > 0.0 && isfinite(result.P) || continue
        abs(result.P - P) <= max(1.0e-5, 1.0e-8 * P) || continue
        rho = eta / iso.c
        if isempty(roots) || abs(rho - roots[end]) > 1.0e-8 * max(rho, 1.0)
            push!(roots, rho)
        end
    end
    sort!(roots)
    return roots
end