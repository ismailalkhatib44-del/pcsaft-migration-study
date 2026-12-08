# Work with reduced pressure eta*Z, whose derivative is K.
@inline _reduced_p(s, e) = e * _z(s, e)
@inline _slope(s, e) = last(_zk(s, e))

function _spinodal(s, lo, hi)
    positive = _slope(s, lo) > 0.0
    for _ in 1:65
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && break
        if (_slope(s, mid) > 0.0) == positive
            lo = mid
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Refine a sampled minimum so that a narrow pair of spinodals near a
# critical point can still be found when both fall between grid points.
function _minimum_slope(s, lo, hi)
    for _ in 1:42
        a = lo + (hi - lo) / 3.0
        b = hi - (hi - lo) / 3.0
        if _slope(s, a) < _slope(s, b)
            hi = b
        else
            lo = a
        end
    end
    return 0.5 * (lo + hi)
end

function _branches(s)
    n = 256
    grid = [ETA_MAX * (i / n)^2 for i in 0:n]
    slopes = [_slope(s, e) for e in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite pressure derivative in density search"))
    extra = Float64[]
    for i in 2:n
        if 0.0 <= slopes[i] < 0.1 &&
           slopes[i] <= slopes[i-1] && slopes[i] <= slopes[i+1]
            em = _minimum_slope(s, grid[i-1], grid[i+1])
            if _slope(s, em) < 0.0
                push!(extra, em)
            end
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        slopes = [_slope(s, e) for e in grid]
    end
    edges = Float64[0.0]
    for i in 1:(length(grid)-1)
        if (slopes[i] > 0.0) != (slopes[i+1] > 0.0)
            e = _spinodal(s, grid[i], grid[i+1])
            if e > edges[end] + 1.0e-14
                push!(edges, e)
            end
        end
    end
    push!(edges, ETA_MAX)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(edges)-1)
        lo, hi = edges[i], edges[i+1]
        if hi > lo && _slope(s, 0.5 * (lo + hi)) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

# Invert a monotone increasing branch of the isotherm. Retain the better
# endpoint after bisection reaches adjacent floating-point numbers.
function _invert(s, target, lo, hi)
    pl = _reduced_p(s, lo)
    ph = _reduced_p(s, hi)
    pl <= target <= ph || return nothing
    target == pl && return lo
    target == ph && return hi
    if lo == 0.0 && target > 0.0 && 2.0 * target < hi
        trial = 2.0 * target
        pt = _reduced_p(s, trial)
        if pt >= target
            hi = trial
            ph = pt
        end
    end
    for _ in 1:100
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        pm = _reduced_p(s, mid)
        if pm < target
            lo = mid
            pl = pm
        elseif pm > target
            hi = mid
            ph = pm
        else
            return mid
        end
    end
    return abs(pl - target) <= abs(ph - target) ? lo : hi
end

function _roots(s, target, intervals)
    roots = Float64[]
    for (lo, hi) in intervals
        e = _invert(s, target, lo, hi)
        e === nothing && continue
        e > 0.0 || continue
        residual = abs(_reduced_p(s, e) - target)
        tolerance = 2.0e-10 * target +
                    5.0e-13 * e * max(1.0, s.mb)
        residual <= tolerance || continue
        if isempty(roots) || abs(e - roots[end]) > 1.0e-12 * e
            push!(roots, e)
        end
    end
    return roots
end

function _select_root(s, target, phase)
    roots = _roots(s, target, _branches(s))
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root was found"))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    min_g = Inf
    for e in roots
        z = target / e
        g = _alpha(s, e) + z - 1.0 - log(z)
        if g < min_g
            min_g = g
            best = e
        end
    end
    isfinite(min_g) || throw(ErrorException("nonfinite residual Gibbs energy"))
    return best
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous PC-SAFT isotherm for the specified pressure.
The phase can be "vapor", "liquid", or "stable". The last choice minimizes
molar Gibbs energy over mechanically stable roots at fixed composition.

Sres_J_mol_K is relative to the ideal gas at the same T and molar density.
Sres_TP_J_mol_K is relative to the ideal gas at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, f = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _positive_vector(molar_mass_g_mol, length(xx), "molar mass")
    phase isa AbstractString && phase in ("vapor", "liquid", "stable") ||
        throw(ArgumentError("phase must be vapor, liquid, or stable"))
    s = _checkmix(_mix(f, T, xx))
    target = P * s.scale / (R * T)
    isfinite(target) && target > 0.0 ||
        throw(DomainError(target, "pressure outside representable range"))
    e = _select_root(s, target, phase)
    rho = e / s.scale
    z = target / e
    a = _alpha(s, e)
    at = _alpha_T(f, T, xx, rho)
    A = R * T * a
    U = -R * T^2 * at
    H = U + R * T * (z - 1.0)
    S = -R * (a + T * at)
    STP = S + R * log(z)
    lnphi = _lnphi(f, T, xx, rho, a, z)
    mean_mass = sum(xx[i] * mass[i] for i in eachindex(xx))
    rho_mass = rho * mean_mass * 1.0e-3
    ok = all(isfinite, (rho, z, A, U, H, S, STP, rho_mass)) &&
         all(isfinite, lnphi) && rho > 0.0 && z > 0.0
    return (rho_mol_m3=rho, rho_kg_m3=rho_mass, Z=z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Ures_J_mol=U,
            lnphi=lnphi, converged=ok)
end