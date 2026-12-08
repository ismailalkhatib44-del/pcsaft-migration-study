function _peta(T, eta, x, p, c)
    rho = eta / c
    s = _core(T, D1(rho, 1.0 / c), x, p)
    factor = R * T / c
    return factor * eta * s.Z.v,
           factor * (s.Z.v + eta * s.Z.d)
end

function _bisect(f, lower, upper)
    a, b = lower, upper
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite scalar root bracket"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("scalar root is not bracketed"))
    for iteration in 1:160
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && return mid
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite scalar root residual"))
        if fm == 0.0 || b - a <= 5.0e-14 * max(abs(mid), 1.0e-30)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return a + 0.5 * (b - a)
end

# Locate monotonic mechanically stable density intervals by scanning dP/deta,
# then refining every detected spinodal. Both logarithmic and linear grids
# are needed to cover dilute gases and dense liquids.
function _isotherm(T, x, p)
    c = _eta_factor(T, x, p)
    grid = vcat(
        0.0,
        exp.(range(log(1.0e-12), log(0.02), length=85)),
        collect(range(0.02, ETA_SEARCH_MAX, length=650))[2:end]
    )
    spinodals = Float64[]
    previous_eta = grid[1]
    previous_d = _peta(T, previous_eta, x, p, c)[2]
    for eta in grid[2:end]
        derivative = _peta(T, eta, x, p, c)[2]
        isfinite(derivative) && isfinite(previous_d) ||
            throw(ErrorException("nonfinite pressure derivative during density search"))
        if derivative == 0.0
            push!(spinodals, eta)
        elseif previous_d != 0.0 && signbit(derivative) != signbit(previous_d)
            root = _bisect(t -> _peta(T, t, x, p, c)[2],
                           previous_eta, eta)
            push!(spinodals, root)
        end
        previous_eta, previous_d = eta, derivative
    end
    sort!(spinodals)
    distinct = Float64[]
    for eta in spinodals
        if isempty(distinct) || abs(eta - distinct[end]) > 1.0e-11
            push!(distinct, eta)
        end
    end
    bounds = vcat(0.0, distinct, ETA_SEARCH_MAX)
    branches = NTuple{4,Float64}[]
    for j in 1:(length(bounds) - 1)
        a, b = bounds[j], bounds[j + 1]
        b > a || continue
        _, slope = _peta(T, 0.5 * (a + b), x, p, c)
        if slope > 0.0
            pa = _peta(T, a, x, p, c)[1]
            pb = _peta(T, b, x, p, c)[1]
            if isfinite(pa) && isfinite(pb) && pb > pa
                push!(branches, (a, b, pa, pb))
            end
        end
    end
    return (c=c, branches=branches, spinodals=distinct)
end

# Safeguarded Newton iteration on a known increasing pressure interval.
function _branch_root(T, P, x, p, c, branch)
    lo, hi, plo, phi = branch
    plo <= P <= phi || throw(ArgumentError("pressure is outside density bracket"))
    P == plo && return lo
    P == phi && return hi
    eta = clamp(P * c / (R * T), lo, hi)
    if !(lo < eta < hi)
        eta = lo + 0.5 * (hi - lo)
    end
    best_eta = eta
    best_error = Inf
    for iteration in 1:120
        calculated, slope = _peta(T, eta, x, p, c)
        residual = calculated - P
        if abs(residual) < best_error
            best_eta, best_error = eta, abs(residual)
        end
        if abs(residual) <= max(2.0e-9, 2.0e-12 * abs(P))
            return eta
        end
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        next_eta = eta - residual / slope
        if !isfinite(next_eta) || !(lo < next_eta < hi)
            next_eta = lo + 0.5 * (hi - lo)
        end
        if next_eta == eta || next_eta == lo || next_eta == hi
            return best_eta
        end
        eta = next_eta
    end
    return best_eta
end

function _roots_on_isotherm(T, P, x, p, iso)
    roots = Float64[]
    for branch in iso.branches
        if branch[3] <= P <= branch[4]
            eta = _branch_root(T, P, x, p, iso.c, branch)
            calculated, slope = _peta(T, eta, x, p, iso.c)
            if eta > 0.0 && slope > 0.0 &&
               abs(calculated - P) <= max(2.0e-6, 2.0e-8 * P)
                rho = eta / iso.c
                if isempty(roots) || abs(log(rho / roots[end])) > 1.0e-9
                    push!(roots, rho)
                end
            end
        end
    end
    sort!(roots)
    return roots
end

function _density_roots(T, P, x, p)
    return _roots_on_isotherm(T, P, x, p, _isotherm(T, x, p))
end

# Pure saturation used at bubble-point composition endpoints. It solves
# equality of total chemical potentials on the outer stable branches.
function _saturation(T, p)
    x = [1.0]
    iso = _isotherm(T, x, p)
    length(iso.branches) >= 2 || return nothing
    vapor = first(iso.branches)
    liquid = last(iso.branches)
    low = max(0.0, vapor[3], liquid[3])
    high = min(vapor[4], liquid[4])
    high > low && high > 0.0 || return nothing

    function at_pressure(P)
        ev = _branch_root(T, P, x, p, iso.c, vapor)
        el = _branch_root(T, P, x, p, iso.c, liquid)
        rv, rl = ev / iso.c, el / iso.c
        rv > 0.0 && rl > rv || return nothing
        sv = _core(T, rv, x, p)
        sl = _core(T, rl, x, p)
        f = log(rl) - log(rv) + sl.a + sl.Z - sv.a - sv.Z
        return (f=f, rl=rl, rv=rv)
    end

    pl = low > 0.0 ? low + 1.0e-10 * (high - low) : high * 1.0e-12
    pu = high - 1.0e-10 * (high - low)
    0.0 < pl < pu || return nothing
    left = at_pressure(pl)
    right = at_pressure(pu)
    (left === nothing || right === nothing) && return nothing

    if low == 0.0
        for iteration in 1:12
            left.f >= 0.0 && break
            pl *= 1.0e-6
            pl > 0.0 || return nothing
            left = at_pressure(pl)
            left === nothing && return nothing
        end
    end
    left.f >= 0.0 && right.f <= 0.0 || return nothing
    a, b = log(pl), log(pu)
    for iteration in 1:120
        q = 0.5 * (a + b)
        pressure = exp(q)
        state = at_pressure(pressure)
        state === nothing && return nothing
        if abs(state.f) < 2.0e-10
            state.rl > state.rv * 1.001 || return nothing
            sl = _core(T, state.rl, x, p)
            sv = _core(T, state.rv, x, p)
            error = max(abs(state.rl * R * T * sl.Z - pressure),
                        abs(state.rv * R * T * sv.Z - pressure))
            error <= max(2.0e-5, 2.0e-7 * pressure) || return nothing
            return (P=pressure, rl=state.rl, rv=state.rv)
        end
        if state.f > 0.0
            a = q
        else
            b = q
        end
    end
    return nothing
end