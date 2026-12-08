# Pressure is RT/eta_per_rho times the dimensionless function eta*Z.
_dimensionless_pressure(iso, eta) = eta * _at_eta(iso, eta).Z
_pressure(iso, eta) = R * iso.T / iso.eta_per_rho *
                      _dimensionless_pressure(iso, eta)

# d(eta*Z)/deta. Complex-step differentiation avoids finite-difference
# cancellation and is applied only to the analytic homogeneous kernel.
function _pressure_slope(iso, eta)
    h = DERIVATIVE_STEP
    q = _at_eta(iso, eta)
    dz = imag(_at_eta(iso, eta + im * h).Z) / h
    return q.Z + eta * dz
end

function _bisect_spinodal(iso, a, b, fa, fb)
    best = (a + b) / 2
    for iteration in 1:90
        c = (a + b) / 2
        fc = _pressure_slope(iso, c)
        isfinite(fc) ||
            throw(DomainError(c, "Nonfinite pressure derivative in root search."))
        best = c
        if abs(fc) < 1.0e-13 || b - a < 2.0e-15
            break
        end
        if signbit(fa) == signbit(fc)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
    end
    return best
end

# Locate spinodals, then retain all increasing branches. Reuse these
# intervals whenever pressure changes on the same isotherm.
function _stable_intervals(iso)
    upper = ETA_MAX * (1 - 1.0e-10)
    grid = sort!(unique(vcat(
        collect(range(0.0, upper; length=1001)),
        exp.(range(log(1.0e-12), log(0.02); length=100)))))
    turning = Float64[]
    a = grid[1]
    fa = _pressure_slope(iso, a)
    for j in 2:length(grid)
        b = grid[j]
        fb = _pressure_slope(iso, b)
        isfinite(fa) && isfinite(fb) ||
            throw(DomainError(b, "EOS has a nonfinite pressure derivative."))
        if fa == 0 && a > 0
            push!(turning, a)
        elseif fb == 0
            push!(turning, b)
        elseif signbit(fa) != signbit(fb)
            push!(turning, _bisect_spinodal(iso, a, b, fa, fb))
        end
        a, fa = b, fb
    end
    sort!(turning)
    distinct = Float64[]
    for eta in turning
        if isempty(distinct) || eta - distinct[end] > 1.0e-12
            push!(distinct, eta)
        end
    end
    bounds = vcat(0.0, distinct, upper)
    intervals = Tuple{Float64,Float64}[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        if _pressure_slope(iso, (lo + hi) / 2) > 0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

function _solve_eta(iso, target, lo, hi)
    flo = _dimensionless_pressure(iso, lo) - target
    fhi = _dimensionless_pressure(iso, hi) - target
    flo <= 0 <= fhi ||
        throw(ArgumentError("Density root is not bracketed on an increasing branch."))
    flo == 0 && return lo
    fhi == 0 && return hi
    eta = lo + (hi - lo) * (-flo) / (fhi - flo)
    lo < eta < hi || (eta = (lo + hi) / 2)
    best = eta
    best_error = Inf

    for iteration in 1:140
        f = _dimensionless_pressure(iso, eta) - target
        if abs(f) < best_error
            best, best_error = eta, abs(f)
        end
        abs(f) <= 2.0e-13 * max(abs(target), 1.0e-12) && return eta
        if f > 0
            hi = eta
        else
            lo = eta
        end
        nextfloat(lo) >= hi && break
        slope = _pressure_slope(iso, eta)
        trial = eta - f / slope
        if !isfinite(trial) || !(lo < trial < hi) || slope <= 0
            trial = (lo + hi) / 2
        end
        trial == eta && break
        eta = trial
    end
    return best
end

function _density_roots(iso, P, intervals=_stable_intervals(iso))
    target = P * iso.eta_per_rho / (R * iso.T)
    roots = Float64[]
    for (lo, hi) in intervals
        qlo = _dimensionless_pressure(iso, lo)
        qhi = _dimensionless_pressure(iso, hi)
        if isfinite(qlo) && isfinite(qhi) && qlo <= target <= qhi
            eta = _solve_eta(iso, target, lo, hi)
            q = _at_eta(iso, eta)
            if eta > 0 && q.Z > 0 && _pressure_slope(iso, eta) > 0
                if isempty(roots) || abs(eta - roots[end]) >
                                      1.0e-10 * max(eta, 1.0e-12)
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end