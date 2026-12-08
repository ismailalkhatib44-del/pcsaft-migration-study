function _bisect_zero(f, left::Float64, right::Float64)
    fl = f(left)
    fr = f(right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) || return nothing
    for _ in 1:90
        middle = 0.5 * left + 0.5 * right
        middle == left || middle == right || begin
            fm = f(middle)
            fm == 0.0 && return middle
            if signbit(fm) == signbit(fl)
                left = middle
                fl = fm
            else
                right = middle
                fr = fm
            end
            continue
        end
        break
    end
    return 0.5 * left + 0.5 * right
end

function _golden_minimum(f, left::Float64, right::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = right - ratio * (right - left)
    d = left + ratio * (right - left)
    fc = f(c)
    fd = f(d)
    for _ in 1:60
        if fc < fd
            right = d
            d = c
            fd = fc
            c = right - ratio * (right - left)
            fc = f(c)
        else
            left = c
            c = d
            fc = fd
            d = left + ratio * (right - left)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

function _deduplicate(values::Vector{Float64}; tolerance=2e-12)
    sort!(values)
    result = Float64[]
    for value in values
        if isempty(result) ||
           abs(value - result[end]) > tolerance * max(1.0, abs(value))
            push!(result, value)
        end
    end
    return result
end

_stiffness(ctx, eta::Float64) =
    _at_eta(ctx, eta).dpdrho / (R_GAS * ctx.T)

function _spinodals(ctx)
    grid = vcat(
        [0.0],
        collect(exp.(range(log(1e-12), log(0.04); length=80))),
        collect(range(0.04, ETA_HI; length=321)),
    )
    sort!(grid)
    unique!(grid)
    f = eta -> _stiffness(ctx, eta)
    values = [f(eta) for eta in grid]
    roots = Float64[]

    for i in 1:(length(grid) - 1)
        values[i] == 0.0 && push!(roots, grid[i])
        if signbit(values[i]) != signbit(values[i + 1])
            root = _bisect_zero(f, grid[i], grid[i + 1])
            root === nothing || push!(roots, root)
        end
    end

    # Resolve narrow unstable intervals near criticality that might lie
    # entirely between grid points. Also check narrow stable pockets.
    for i in 2:(length(grid) - 1)
        if values[i - 1] > 0.0 && values[i] > 0.0 &&
           values[i + 1] > 0.0 &&
           values[i] < values[i - 1] && values[i] < values[i + 1]
            minimum_eta = _golden_minimum(f, grid[i - 1], grid[i + 1])
            if f(minimum_eta) < 0.0
                a = _bisect_zero(f, grid[i - 1], minimum_eta)
                b = _bisect_zero(f, minimum_eta, grid[i + 1])
                a === nothing || push!(roots, a)
                b === nothing || push!(roots, b)
            end
        elseif values[i - 1] < 0.0 && values[i] < 0.0 &&
               values[i + 1] < 0.0 &&
               values[i] > values[i - 1] && values[i] > values[i + 1]
            maximum_eta =
                _golden_minimum(eta -> -f(eta), grid[i - 1], grid[i + 1])
            if f(maximum_eta) > 0.0
                a = _bisect_zero(f, grid[i - 1], maximum_eta)
                b = _bisect_zero(f, maximum_eta, grid[i + 1])
                a === nothing || push!(roots, a)
                b === nothing || push!(roots, b)
            end
        end
    end
    return _deduplicate(roots)
end

function _pressure_tolerance(ctx, state, target)
    scale = abs(R_GAS * ctx.T * (state.eta * _density_scale(ctx)))
    return max(1e-9 * target,
               128.0 * eps(Float64) * scale * max(1.0, abs(state.Z)))
end

function _refine_pressure(ctx, target::Float64,
                          left::Float64, right::Float64)
    sl = _at_eta(ctx, left)
    sr = _at_eta(ctx, right)
    fl = sl.P - target
    fr = sr.P - target
    abs(fl) <= _pressure_tolerance(ctx, sl, target) && return left
    abs(fr) <= _pressure_tolerance(ctx, sr, target) && return right
    signbit(fl) != signbit(fr) || return nothing

    scale = _density_scale(ctx)
    ideal_eta = target / (R_GAS * ctx.T * scale)
    eta = left == 0.0 && left < ideal_eta < right ?
          ideal_eta : 0.5 * left + 0.5 * right

    for _ in 1:140
        state = _at_eta(ctx, eta)
        residual = state.P - target
        abs(residual) <= _pressure_tolerance(ctx, state, target) &&
            return eta
        if signbit(residual) == signbit(fl)
            left = eta
            fl = residual
        else
            right = eta
            fr = residual
        end
        derivative = state.dpdrho * scale
        proposed = eta - residual / derivative
        if !isfinite(proposed) || !(left < proposed < right) ||
           abs(proposed - eta) > 0.8 * (right - left)
            proposed = 0.5 * left + 0.5 * right
        end
        proposed == eta && return nothing
        eta = proposed
    end
    return nothing
end

function _pressure_roots(ctx, target::Float64; spinodals=nothing)
    spin = spinodals === nothing ? _spinodals(ctx) : spinodals
    boundaries = _deduplicate(vcat([0.0], spin, [ETA_HI]))
    eta_roots = Float64[]
    for i in 1:(length(boundaries) - 1)
        left = boundaries[i]
        right = boundaries[i + 1]
        sl = _at_eta(ctx, left)
        sr = _at_eta(ctx, right)
        fl = sl.P - target
        fr = sr.P - target
        if abs(fl) <= _pressure_tolerance(ctx, sl, target)
            push!(eta_roots, left)
        end
        if abs(fr) <= _pressure_tolerance(ctx, sr, target)
            push!(eta_roots, right)
        end
        if signbit(fl) != signbit(fr)
            root = _refine_pressure(ctx, target, left, right)
            root === nothing || push!(eta_roots, root)
        end
    end

    densities = Float64[]
    scale = _density_scale(ctx)
    for eta in _deduplicate(eta_roots)
        eta > 0.0 || continue
        state = _at_eta(ctx, eta)
        if state.dpdrho > 0.0 && state.Z > 0.0 &&
           abs(state.P - target) <= _pressure_tolerance(ctx, state, target)
            push!(densities, eta * scale)
        end
    end
    return densities
end

function _branch(ctx, pressure::Float64, masses, phase::Symbol;
                 spinodals=nothing)
    densities = _pressure_roots(ctx, pressure; spinodals=spinodals)
    isempty(densities) && return nothing
    rho = phase == :liquid ? last(densities) : first(densities)
    return _properties(ctx, rho, masses)
end