# Roots are isolated using pressure extrema. A logarithmic dilute grid and a
# dense packing-fraction grid are supplemented by minimization/maximization of
# sampled slope extrema. This resolves narrow spinodal pairs near criticality.

function _shape_slope(p, eta)
    c = _core(p, Dual(eta, 1.0))
    q = c.Z.v + eta * c.Z.d
    isfinite(q) || throw(ConvergenceError("nonfinite pressure derivative"))
    return q
end

function _pressure_point(p, eta)
    c = _core(p, Dual(eta, 1.0))
    factor = R * p.T / p.scale
    P = factor * eta * c.Z.v
    dp = factor * (c.Z.v + eta * c.Z.d)
    all(isfinite, (P, dp, c.Z.v)) ||
        throw(ConvergenceError("nonfinite pressure during density inversion"))
    return (P=P, dP=dp, Z=c.Z.v)
end

function _bisect_scalar(f, lo, hi, flo, fhi; maxiter=100)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("scalar root is not bracketed"))
    best = abs(flo) < abs(fhi) ? lo : hi
    bestf = min(abs(flo), abs(fhi))
    for iteration in 1:maxiter
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return best
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite scalar residual"))
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
        if hi - lo <= 2.0e-13 * max(abs(lo), abs(hi), 1.0e-12)
            return best
        end
    end
    return best
end

function _golden_minimum(f, lo, hi)
    r = (sqrt(5.0) - 1.0) / 2.0
    c = hi - r * (hi - lo)
    d = lo + r * (hi - lo)
    fc = f(c)
    fd = f(d)
    for iteration in 1:65
        if hi - lo <= 2.0e-13 * max(abs(lo), abs(hi), 1.0e-8)
            break
        end
        if fc <= fd
            hi = d
            d, fd = c, fc
            c = hi - r * (hi - lo)
            fc = f(c)
        else
            lo = c
            c, fc = d, fd
            d = lo + r * (hi - lo)
            fd = f(d)
        end
    end
    return fc <= fd ? c : d
end

function _deduplicate_sorted(v)
    sort!(v)
    out = Float64[]
    for t in v
        if isempty(out) ||
           abs(t - out[end]) > 64.0 * eps(Float64) *
                                  max(abs(t), abs(out[end]), 1.0e-12)
            push!(out, t)
        end
    end
    return out
end

function _scan_branches(p)
    grid = vcat([0.0],
                10.0 .^ collect(range(-14.0, -2.0; length=65)),
                collect(range(0.01, ETA_UPPER; length=321)))
    grid = _deduplicate_sorted(grid)
    slopes = [_shape_slope(p, t) for t in grid]
    extra = Float64[]

    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _golden_minimum(t -> _shape_slope(p, t),
                                        grid[i - 1], grid[i + 1]))
        elseif slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            push!(extra, _golden_minimum(t -> -_shape_slope(p, t),
                                        grid[i - 1], grid[i + 1]))
        end
    end

    if !isempty(extra)
        grid = _deduplicate_sorted(vcat(grid, extra))
        slopes = [_shape_slope(p, t) for t in grid]
    end

    turning = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        fa == 0.0 && push!(turning, a)
        if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            push!(turning, _bisect_scalar(t -> _shape_slope(p, t),
                                         a, b, fa, fb))
        end
    end
    slopes[end] == 0.0 && push!(turning, grid[end])
    bounds = _deduplicate_sorted(vcat([0.0], turning, [ETA_UPPER]))

    branches = NamedTuple[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        mid = lo + 0.5 * (hi - lo)
        if _shape_slope(p, mid) > 0.0
            plo = _pressure_point(p, lo).P
            phi = _pressure_point(p, hi).P
            if phi >= plo
                push!(branches, (lo=lo, hi=hi, plo=plo, phi=phi))
            end
        end
    end
    isempty(branches) &&
        throw(ConvergenceError("no mechanically stable density interval found"))
    return branches
end

function _pressure_root(p, branch, P)
    lo, hi = branch.lo, branch.hi
    flo, fhi = branch.plo - P, branch.phi - P
    tol = 2.0e-10 * P
    abs(flo) <= tol && lo > 0.0 && return lo
    abs(fhi) <= tol && return hi
    signbit(flo) != signbit(fhi) || return nothing

    ideal = P * p.scale / (R * p.T)
    eta = lo < ideal < hi ? ideal : lo + 0.5 * (hi - lo)
    best = eta
    besterr = Inf

    for iteration in 1:110
        pt = _pressure_point(p, eta)
        f = pt.P - P
        if abs(f) < besterr
            best, besterr = eta, abs(f)
        end
        abs(f) <= tol && return eta

        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi, fhi = eta, f
        end

        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        candidate = pt.dP != 0.0 ? eta - f / pt.dP : mid
        if !isfinite(candidate) || !(lo < candidate < hi) || candidate == eta
            candidate = mid
        end
        eta = candidate
    end

    return besterr <= 3.0e-8 * P ? best : nothing
end

function _root_record(p, eta, P)
    eta > 0.0 || return nothing
    c = _core(p, eta)
    rho = eta / p.scale
    calcP = R * p.T * rho * c.Z
    all(isfinite, (rho, c.Z, c.a, calcP)) || return nothing
    c.Z > 0.0 || return nothing
    abs(calcP - P) <= 3.0e-8 * P || return nothing
    slope = _shape_slope(p, eta)
    slope >= -1.0e-9 || return nothing
    return (eta=eta, rho=rho, Z=c.Z, a=c.a, P=calcP, slope=slope)
end

function _density_roots(p, branches, P)
    roots = NamedTuple[]
    for branch in branches
        allowance = 3.0e-10 * P
        if P < branch.plo - allowance || P > branch.phi + allowance
            continue
        end
        eta = _pressure_root(p, branch, P)
        eta === nothing && continue
        rec = _root_record(p, eta, P)
        rec === nothing || push!(roots, rec)
    end
    sort!(roots; by=t -> t.rho)
    distinct = NamedTuple[]
    for root in roots
        if isempty(distinct) ||
           abs(root.rho - distinct[end].rho) >
           1.0e-10 * max(root.rho, distinct[end].rho)
            push!(distinct, root)
        end
    end
    return distinct
end

_gibbs_reduced(root) = root.a + root.Z - 1.0 - log(root.Z)

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Compute a homogeneous state. `phase` is "vapor", "liquid", or "stable".
"stable" minimizes Gibbs energy over mechanically stable homogeneous roots
at the supplied composition; it is not a two-phase flash.

The required Sres_J_mol_K field uses the same-temperature, same-density
ideal-gas reference, matching the supplied public table. The additional
Sres_TP_J_mol_K field uses the same-temperature, same-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, par = _input_model(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_pressure(P_Pa)
    masses = _mass_vector(molar_mass_g_mol, length(xx))
    name = _phase_name(phase)
    p = _check_prepared(_prepare(T, xx, par))
    branches = _scan_branches(p)
    roots = _density_roots(p, branches, P)
    isempty(roots) &&
        throw(ConvergenceError("no converged stable pressure root below close packing"))

    index = if name == "vapor"
        1
    elseif name == "liquid"
        length(roots)
    else
        argmin([_gibbs_reduced(root) for root in roots])
    end

    return _state_properties(T, P, xx, par, masses, roots[index],
                             name, length(roots))
end