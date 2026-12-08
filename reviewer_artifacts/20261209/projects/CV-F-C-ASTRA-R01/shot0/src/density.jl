function _bisect(f, left, right; rtol=2.0e-14, maxiter=160)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        error("Nonfinite value while bracketing a scalar root")
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        error("Scalar root is not bracketed")
    for _ in 1:maxiter
        mid = a + (b - a) / 2.0
        fm = f(mid)
        isfinite(fm) || error("Nonfinite value during scalar root solve")
        if fm == 0.0 || mid == a || mid == b ||
           abs(b - a) <= rtol * max(abs(a), abs(b), 1.0e-10)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    error("Scalar root solver did not converge")
end

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    l = b - ratio * (b - a)
    r = a + ratio * (b - a)
    fl, fr = f(l), f(r)
    for _ in 1:56
        if fl <= fr
            b, r, fr = r, l, fl
            l = b - ratio * (b - a)
            fl = f(l)
        else
            a, l, fl = l, r, fr
            r = a + ratio * (b - a)
            fr = f(r)
        end
    end
    return fl <= fr ? l : r
end

function _distinct(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) ||
           abs(v - result[end]) >
           1.0e-9 * max(abs(v), abs(result[end]), 1.0e-10)
            push!(result, v)
        end
    end
    return result
end

# Locate spinodals first, then solve pressure on monotone intervals.
# Refining sampled extrema of dP/drho resolves narrow near-critical loops.
function _spinodals(c)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.1), length=100))),
        collect(range(0.00025, ETA_MAX, length=420))
    )))
    values = [_slope(e, c) for e in grid]
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if values[i] < values[i - 1] && values[i] < values[i + 1]
            push!(extra, _golden_minimum(e -> _slope(e, c),
                                        grid[i - 1], grid[i + 1]))
        elseif values[i] > values[i - 1] && values[i] > values[i + 1]
            push!(extra, _golden_minimum(e -> -_slope(e, c),
                                        grid[i - 1], grid[i + 1]))
        end
    end
    if !isempty(extra)
        grid = sort!(unique(vcat(grid, extra)))
        values = [_slope(e, c) for e in grid]
    end
    roots = Float64[]
    for i in 1:(length(grid) - 1)
        fl, fr = values[i], values[i + 1]
        isfinite(fl) && isfinite(fr) || continue
        fl == 0.0 && push!(roots, grid[i])
        if signbit(fl) != signbit(fr)
            push!(roots, _bisect(e -> _slope(e, c), grid[i], grid[i + 1]))
        end
    end
    return _distinct(roots)
end

function _rootetas(T, P, c; spin=nothing)
    sp = spin === nothing ? _spinodals(c) : spin
    cuts = vcat(0.0, sp, ETA_MAX)
    roots = Float64[]
    f(e) = _pressure_eta(T, e, c) - P
    for j in 1:(length(cuts) - 1)
        lo, hi = cuts[j], cuts[j + 1]
        hi > lo || continue
        _slope((lo + hi) / 2.0, c) > 0.0 || continue
        flo, fhi = f(lo), f(hi)
        isfinite(flo) && isfinite(fhi) || continue
        root = if flo == 0.0
            lo
        elseif fhi == 0.0
            hi
        elseif signbit(flo) != signbit(fhi)
            _bisect(f, lo, hi)
        else
            continue
        end
        root > 0.0 && _slope(root, c) >= -1.0e-8 &&
            push!(roots, root)
    end
    return _distinct(roots)
end

function _state_failure(n, phase, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false,
        phase=phase, message=message
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous density and residual properties. `phase` is "vapor",
"liquid", or "stable". Stable selects the lowest Gibbs-energy mechanically
stable density root at the supplied composition, not a mixture flash.

Sres_J_mol_K uses the same-T,same-density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K supplies the same-T,same-pressure alternative.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, p.n)
    masses = _masses(molar_mass_g_mol, p.n)
    c = _context(T, xx, p)
    roots = _rootetas(T, P, c)
    isempty(roots) &&
        return _state_failure(p.n, phase, "No mechanically stable density root found")
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        argmin([_gibbs_eta(e, c) for e in roots])
    end
    eta = roots[index]
    state = _chemical(T, eta, xx, p, c)
    rho, a, z = state.rho, state.a, state.Z
    if !(isfinite(z) && z > 0.0)
        return _state_failure(p.n, phase, "The selected root has invalid Z")
    end
    at, _ = _az(rho, _context(D1(T, 1.0), xx, p))
    aT = at.d
    A = R * T * a
    U = -R * T^2 * aT
    H = U + R * T * (z - 1.0)
    S = R * (-T * aT - a)
    STP = S + R * log(z)
    G = R * T * (a + z - 1.0 - log(z))
    lnphi = state.mu .- log(z)
    calculated_pressure = R * T * rho * z
    residual = calculated_pressure - P
    ok = all(isfinite, (rho, a, z, A, U, H, S, STP, G)) &&
         all(isfinite, lnphi) &&
         abs(residual) <= max(1.0e-6, 1.0e-8 * P)
    return (
        rho_mol_m3=rho, rho_kg_m3=rho * dot(xx, masses) / 1000.0,
        Z=z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
        Sres_TP_J_mol_K=STP, Ures_J_mol=U, Gres_J_mol=G,
        lnphi=lnphi, converged=ok, phase=phase,
        packing_fraction=eta, density_root_count=length(roots),
        pressure_residual_Pa=residual,
        message=ok ? "Converged" : "Property or pressure validation failed"
    )
end