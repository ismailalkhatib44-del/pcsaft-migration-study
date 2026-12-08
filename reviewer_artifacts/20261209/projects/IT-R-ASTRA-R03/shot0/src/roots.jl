# All roots are bracketed. No unconstrained Newton iteration is used for
# homogeneous density inversion.

function _bisect(f, lo, hi; maxiter=110)
    a, b = Float64(lo), Float64(hi)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite bracket endpoint"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    best = abs(fa) < abs(fb) ? a : b
    fbest = min(abs(fa), abs(fb))
    for iteration in 1:maxiter
        mid = a + (b - a) / 2
        (mid == a || mid == b) && break
        fm = f(mid)
        isfinite(fm) ||
            throw(ErrorException("nonfinite value inside root bracket"))
        if abs(fm) < fbest
            best, fbest = mid, abs(fm)
        end
        fm == 0 && return mid
        if signbit(fa) == signbit(fm)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        b - a <= 4 * eps(Float64) * max(abs(a), abs(b), 1.0e-300) &&
            break
    end
    return best
end

function _golden_minimum(f, lo, hi)
    a, b = lo, hi
    g = (sqrt(5.0) - 1) / 2
    u = b - g * (b - a)
    v = a + g * (b - a)
    fu, fv = f(u), f(v)
    for iteration in 1:64
        if fu < fv
            b, v, fv = v, u, fu
            u = b - g * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + g * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? u : v
end

# Locate spinodals to divide the EOS into monotone intervals. Logarithmic
# sampling resolves dilute roots. Linear sampling resolves dense branches.
# Refinement of sampled derivative minima helps detect narrow critical loops.
function _phase_knots(c)
    grid = vcat([0.0],
        exp.(range(log(1.0e-12), log(0.02); length=100)),
        collect(range(0.02, 0.98; length=500)),
        [0.99, 0.995, 0.999, 0.9999, 0.99999, 1 - 1.0e-8])
    sort!(grid)
    unique!(grid)
    values = [_dq(c, e) for e in grid]
    spins = Float64[]
    df = e -> _dq(c, e)
    for i in 1:(length(grid) - 1)
        a, b = values[i], values[i + 1]
        if isfinite(a) && isfinite(b)
            a == 0 && push!(spins, grid[i])
            if signbit(a) != signbit(b)
                push!(spins, _bisect(df, grid[i], grid[i + 1]))
            end
        end
    end
    for i in 2:(length(grid) - 1)
        a, b, d = values[i - 1], values[i], values[i + 1]
        if all(isfinite, (a, b, d)) &&
           a > 0 && b > 0 && d > 0 && b < a && b < d
            e = _golden_minimum(df, grid[i - 1], grid[i + 1])
            if df(e) < 0
                push!(spins, _bisect(df, grid[i - 1], e))
                push!(spins, _bisect(df, e, grid[i + 1]))
            end
        end
    end
    sort!(spins)
    clean = Float64[0.0]
    for e in spins
        if e > 0 && e - clean[end] > 1.0e-12 * max(e, 1.0e-10)
            push!(clean, e)
        end
    end
    push!(clean, grid[end])
    return clean
end

function _density_roots(c, target, knots=_phase_knots(c))
    target > 0 && isfinite(target) ||
        throw(ArgumentError("reduced target pressure must be positive"))
    f = e -> _reduced_pressure(c, e) - target
    roots = NamedTuple[]
    for i in 1:(length(knots) - 1)
        a, b = knots[i], knots[i + 1]
        fa, fb = f(a), f(b)
        if !(isfinite(fa) && isfinite(fb))
            continue
        end
        eta = if fa == 0
            a
        elseif fb == 0
            b
        elseif signbit(fa) != signbit(fb)
            _bisect(f, a, b)
        else
            continue
        end
        eta > 0 && _dq(c, eta) > 0 || continue
        v = _ateta(c, eta)
        isfinite(v.a) && isfinite(v.Z) && v.Z > 0 || continue
        abs(f(eta)) <= max(2.0e-13, 2.0e-9 * target) || continue
        if all(r -> abs(r.eta - eta) >
                    1.0e-10 * max(eta, r.eta, 1.0e-12), roots)
            push!(roots, (eta=eta, rho=eta / c.factor, a=v.a, Z=v.Z))
        end
    end
    sort!(roots; by=r -> r.rho)
    return roots
end

# Fixed-composition coexistence supplies exact pure-fluid saturation and
# useful, composition-independent initial estimates for the binary solver.
# For a mixture this is only an initialization, not the reported equilibrium.
function _saturation_seed(c, knots=_phase_knots(c))
    length(knots) >= 4 || return nothing
    for i in 2:(length(knots) - 2)
        emax, emin = knots[i], knots[i + 1]
        _dq(c, (emax + emin) / 2) < 0 || continue
        qmax = _reduced_pressure(c, emax)
        qmin = _reduced_pressure(c, emin)
        lower = max(0.0, qmin)
        isfinite(qmax) && isfinite(lower) && qmax > lower || continue
        width = qmax - lower
        lo = max(lower + 1.0e-9 * width, qmax * 1.0e-13)
        hi = qmax - 1.0e-9 * width
        lo < hi || continue

        function difference(q)
            roots = _density_roots(c, q, knots)
            length(roots) >= 2 || return NaN
            return _gibbs(roots[end]) - _gibbs(roots[1])
        end
        flo, fhi = difference(lo), difference(hi)
        isfinite(flo) && isfinite(fhi) || continue
        signbit(flo) != signbit(fhi) || continue
        q = _bisect(difference, lo, hi; maxiter=90)
        roots = _density_roots(c, q, knots)
        length(roots) >= 2 || continue
        abs(_gibbs(roots[end]) - _gibbs(roots[1])) < 1.0e-7 ||
            continue
        return (P=q * R * c.T / c.factor, liquid=roots[end],
                vapor=roots[1])
    end
    return nothing
end