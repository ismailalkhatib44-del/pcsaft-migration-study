struct Topology
    bounds::Vector{Float64}
    ok::Bool
    message::String
end

function _golden_minimum(f, left::Float64, right::Float64)
    g = (sqrt(5.0) - 1.0) / 2.0
    a, b = left, right
    c = b - g * (b - a)
    d = a + g * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:72
        b - a <= 2.0e-14 && break
        if fc <= fd
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
        end
    end
    fc <= fd ? c : d
end

function _slope_value(p, eta)
    k = _safe_kernel(p, eta)
    k === nothing ? NaN : k.stability
end

function _slope_root(p, left, right, fl, fr)
    a, b = left, right
    fa = fl
    for _ in 1:80
        mid = 0.5 * a + 0.5 * b
        fm = _slope_value(p, mid)
        isfinite(fm) || return nothing
        fm == 0.0 && return mid
        b - a <= 2.0e-14 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b = mid
        end
    end
    0.5 * a + 0.5 * b
end

# Detect extrema of pressure before bracketing P(rho)-Ptarget. Minimization of
# locally small pressure slopes captures narrow spinodal pairs near criticality.
function _topology(p::Prepared{Float64})
    _prepared_ok(p) || return Topology(Float64[], false, "Invalid prepared EOS")
    grid = collect(range(0.0, ETA_MAX; length = 385))
    append!(grid, exp.(collect(range(log(1.0e-16), log(0.025); length = 80))))
    sort!(grid)
    unique!(grid)
    slopes = [_slope_value(p, e) for e in grid]
    all(isfinite, slopes) ||
        return Topology(Float64[], false, "Nonfinite EOS in density search")

    extra = Float64[]
    for i in 2:(length(grid) - 1)
        ismin = slopes[i] < slopes[i - 1] && slopes[i] <= slopes[i + 1]
        ismax = slopes[i] > slopes[i - 1] && slopes[i] >= slopes[i + 1]
        if ismin || ismax
            direction = ismin ? 1.0 : -1.0
            f = e -> direction * _slope_value(p, e)
            e = _golden_minimum(f, grid[i - 1], grid[i + 1])
            isfinite(_slope_value(p, e)) ||
                return Topology(Float64[], false, "Nonfinite pressure-slope extremum")
            push!(extra, e)
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    slopes = [_slope_value(p, e) for e in grid]
    all(isfinite, slopes) ||
        return Topology(Float64[], false, "Nonfinite pressure slope")

    stationary = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0.0 && a > 0.0
            push!(stationary, a)
        end
        if signbit(fa) != signbit(fb) && fa != 0.0 && fb != 0.0
            root = _slope_root(p, a, b, fa, fb)
            root === nothing &&
                return Topology(Float64[], false, "Stationary-point refinement failed")
            push!(stationary, root)
        end
    end
    sort!(stationary)
    bounds = [0.0]
    for e in stationary
        if 0.0 < e < ETA_MAX && e - bounds[end] > 2.0e-12
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)
    Topology(bounds, true, "")
end

function _pressure_root(p, P, left, right, kl, kr)
    tol = 2.0e-10 * P
    fl, fr = kl.P - P, kr.P - P
    abs(fl) <= tol && return kl
    abs(fr) <= tol && return kr
    signbit(fl) != signbit(fr) || return nothing
    a, b = left, right
    fa = fl
    ideal = P * _volume_factor(p) / (R * p.T)
    e = a < ideal < b ? ideal : 0.5 * a + 0.5 * b
    for _ in 1:140
        k = _safe_kernel(p, e)
        k === nothing && return nothing
        f = k.P - P
        abs(f) <= tol && return k
        if signbit(f) == signbit(fa)
            a, fa = e, f
        else
            b = e
        end
        candidate = e - f / k.slope
        if !(isfinite(candidate) && a < candidate < b &&
             abs(candidate - e) <= 0.9 * (b - a))
            candidate = 0.5 * a + 0.5 * b
        end
        if candidate == e || candidate == a || candidate == b
            midpoint = 0.5 * a + 0.5 * b
            midpoint == e && return nothing
            candidate = midpoint
        end
        e = candidate
    end
    nothing
end

function _density_roots(p::Prepared{Float64}, P::Float64, top::Topology)
    top.ok || return (roots = NamedTuple[], complete = false, message = top.message)
    roots = NamedTuple[]
    tol = 2.0e-10 * P
    complete = true
    for i in 1:(length(top.bounds) - 1)
        a, b = top.bounds[i], top.bounds[i + 1]
        ka, kb = _safe_kernel(p, a), _safe_kernel(p, b)
        if ka === nothing || kb === nothing
            complete = false
            continue
        end
        fa, fb = ka.P - P, kb.P - P
        abs(fa) <= tol && ka.rho > 0.0 && push!(roots, ka)
        abs(fb) <= tol && kb.rho > 0.0 && push!(roots, kb)
        if signbit(fa) != signbit(fb) && abs(fa) > tol && abs(fb) > tol
            k = _pressure_root(p, P, a, b, ka, kb)
            if k === nothing
                complete = false
            else
                push!(roots, k)
            end
        end
    end
    sort!(roots; by = k -> k.eta)
    distinct = NamedTuple[]
    for k in roots
        if isempty(distinct) ||
           abs(k.eta - distinct[end].eta) >
           5.0e-11 * max(k.eta, distinct[end].eta, 1.0e-12)
            push!(distinct, k)
        end
    end
    (
        roots = distinct, complete = complete,
        message = complete ? "" : "Pressure-root refinement did not converge",
    )
end

function _admissible_roots(search)
    search.complete || return NamedTuple[]
    [k for k in search.roots
     if k.rho > 0.0 && k.Z > 0.0 && k.stability >= -1.0e-10]
end

function _phase_root(p, P, phase, top)
    roots = _admissible_roots(_density_roots(p, P, top))
    isempty(roots) && return nothing
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    scores = [k.Ared + k.Z - 1.0 - log(k.Z) for k in roots]
    roots[argmin(scores)]
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "stable", "vapor", or "liquid".
"stable" minimizes Gibbs energy among mechanically admissible density roots
at the specified composition, not over possible phase splits.

`Sres_J_mol_K` uses the density-reference convention of the public fixtures.
`Sres_P_J_mol_K` is residual entropy relative to an ideal gas at the same T,P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model, xv = _validated(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xv))
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _prepare(model, T, xv)
    _prepared_ok(p) ||
        return _state_failure(length(xv), "Nonfinite prepared EOS parameters")
    top = _topology(p)
    top.ok || return _state_failure(length(xv), top.message)
    root = _phase_root(p, P, ph, top)
    root === nothing &&
        return _state_failure(length(xv), "No converged admissible density root")
    result = _properties(model, T, xv, root.rho, mass)
    result === nothing &&
        return _state_failure(length(xv), "Nonfinite thermodynamic properties")
    abs(result.P_Pa - P) <= 1.0e-8 * P ||
        return _state_failure(length(xv), "Final density did not reproduce pressure")
    result
end