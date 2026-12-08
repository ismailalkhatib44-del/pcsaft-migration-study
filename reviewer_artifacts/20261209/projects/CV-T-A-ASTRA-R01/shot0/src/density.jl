function _bisect(f, left, right; ftol=0.0)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    all(isfinite, (fa, fb)) ||
        throw(ConvergenceError("Nonfinite value while bracketing a root"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ConvergenceError("Root is not bracketed"))
    for iteration in 1:150
        mid = a + (b-a)/2
        (mid == a || mid == b) && return abs(fa) < abs(fb) ? a : b
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("Nonfinite root residual"))
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        if b-a <= 8*eps(Float64)*max(abs(a), abs(b), 1e-14)
            return abs(fa) < abs(fb) ? a : b
        end
    end
    throw(ConvergenceError("Bisection iteration limit reached"))
end

function _peta(eta, c)
    rho = eta/c.volume_factor
    return rho*R*c.T*_core(rho, c).Z
end

# dP/drho divided by RT. The explicit Z formula is differentiated with
# complex arithmetic; there is no subtraction of nearby real pressures.
function _slope(eta, c)
    shifted = complex(eta, COMPLEX_STEP)/c.volume_factor
    z = _core(shifted, c).Z
    return real(z) + eta*imag(z)/COMPLEX_STEP
end

function _minimum_location(f, left, right)
    ratio = (sqrt(5.0)-1)/2
    a, b = left, right
    u = b-ratio*(b-a)
    v = a+ratio*(b-a)
    fu, fv = f(u), f(v)
    for iteration in 1:55
        if fu < fv
            b, v, fv = v, u, fu
            u = b-ratio*(b-a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a+ratio*(b-a)
            fv = f(v)
        end
    end
    return fu < fv ? u : v
end

function _deduplicate!(values; tolerance=1e-12)
    sort!(values)
    isempty(values) && return values
    output = Float64[values[1]]
    for value in values[2:end]
        abs(value-output[end]) > tolerance && push!(output, value)
    end
    empty!(values)
    append!(values, output)
    return values
end

function _stable_intervals(c)
    grid = vcat([0.0],
                exp.(range(log(1e-12), log(1e-3), length=35)),
                collect(range(1e-3, ETA_MAX, length=321)))
    sort!(grid)
    unique!(grid)
    f = eta -> _slope(eta, c)
    slopes = f.(grid)
    all(isfinite, slopes) ||
        throw(ConvergenceError("Nonfinite mechanical-stability scan"))
    stationary = Float64[]

    for i in 1:(length(grid)-1)
        if slopes[i] == 0
            push!(stationary, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i+1])
            push!(stationary, _bisect(f, grid[i], grid[i+1]))
        end
    end

    # Refine local extrema of the slope. This resolves narrow spinodal pairs
    # near critical conditions even when both coarse-grid endpoints are stable.
    for i in 2:(length(grid)-1)
        if slopes[i] > 0 &&
           slopes[i] < slopes[i-1] && slopes[i] < slopes[i+1]
            location = _minimum_location(f, grid[i-1], grid[i+1])
            if f(location) < 0
                push!(stationary, _bisect(f, grid[i-1], location))
                push!(stationary, _bisect(f, location, grid[i+1]))
            end
        elseif slopes[i] < 0 &&
               slopes[i] > slopes[i-1] && slopes[i] > slopes[i+1]
            location = _minimum_location(t -> -f(t), grid[i-1], grid[i+1])
            if f(location) > 0
                push!(stationary, _bisect(f, grid[i-1], location))
                push!(stationary, _bisect(f, location, grid[i+1]))
            end
        end
    end
    filter!(eta -> 0 < eta < ETA_MAX, stationary)
    _deduplicate!(stationary)
    boundaries = vcat([0.0], stationary, [ETA_MAX])
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(boundaries)-1)
        lo, hi = boundaries[i], boundaries[i+1]
        f((lo+hi)/2) > 0 && push!(intervals, (lo, hi))
    end
    isempty(intervals) &&
        throw(ConvergenceError("No mechanically stable density intervals"))
    return intervals
end

function _density_roots(c, P, intervals=nothing)
    branches = isnothing(intervals) ? _stable_intervals(c) : intervals
    roots = Float64[]
    residual = eta -> _peta(eta, c)-P
    for (lo, hi) in branches
        flo, fhi = residual(lo), residual(hi)
        if flo <= 0 && fhi >= 0
            eta = _bisect(residual, lo, hi; ftol=2e-12*P)
            rho = eta/c.volume_factor
            if rho > 0 && isfinite(rho)
                check = residual(eta)
                abs(check) <= 1e-7*max(P, 1.0) + 1e-5 ||
                    throw(ConvergenceError("Density root failed pressure verification"))
                push!(roots, rho)
            end
        end
    end
    sort!(roots)
    unique!(roots)
    isempty(roots) &&
        throw(ConvergenceError("No stable density root below packing fraction $ETA_MAX"))
    return roots
end

function _phase_info(c, P, phase, intervals=nothing)
    roots = _density_roots(c, P, intervals)
    rho = phase == "liquid" ? last(roots) : first(roots)
    values = _core(rho, c)
    coefficients = _lnphi(rho, c, values)
    return (rho=rho, lnphi=coefficients, Z=values.Z, a=values.a,
            eta=values.eta, pressure=rho*R*c.T*values.Z)
end