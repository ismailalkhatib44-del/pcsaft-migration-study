# Density inversion in the packing-fraction coordinate.
# Increasing portions of the isotherm are separated at spinodals.

function _turning_point(c, left, right, positive_left)
    for iteration in 1:75
        middle = (left + right) / 2.0
        (middle == left || middle == right) && break
        s = _slope(c, middle)
        if (s > 0.0) == positive_left
            left = middle
        else
            right = middle
        end
    end
    return (left + right) / 2.0
end

# Search an unresolved shallow extremum of dP/deta. This can recover
# two closely spaced spinodals near a critical point.
function _slope_extremum(c, left, right, direction)
    for iteration in 1:42
        u = (2.0 * left + right) / 3.0
        v = (left + 2.0 * right) / 3.0
        if direction * _slope(c, u) < direction * _slope(c, v)
            right = v
        else
            left = u
        end
    end
    return (left + right) / 2.0
end

function _branches(c)
    turns = Float64[]
    ngrid = 224
    unit = ETA_MAX / ngrid^2
    e0 = 0.0
    e1 = 0.0
    s0 = 1.0
    s1 = 1.0
    for j in -32:ngrid
        e2 = j <= 0 ? unit * 2.0^(j - 1) : unit * j^2
        if j == ngrid
            e2 = ETA_MAX
        end
        s2 = _slope(c, e2)
        isfinite(s2) || throw(ErrorException("nonfinite isotherm derivative"))
        if (s1 > 0.0) != (s2 > 0.0)
            push!(turns, _turning_point(c, e1, e2, s1 > 0.0))
        elseif e0 < e1 && (s0 > 0.0) == (s1 > 0.0) &&
               abs(s1) < 0.05 && abs(s1) < abs(s0) && abs(s1) <= abs(s2)
            direction = s1 > 0.0 ? 1.0 : -1.0
            em = _slope_extremum(c, e0, e2, direction)
            sm = _slope(c, em)
            if direction * sm < 0.0
                push!(turns, _turning_point(c, e0, em, s0 > 0.0))
                push!(turns, _turning_point(c, em, e2, sm > 0.0))
            end
        end
        e0, e1 = e1, e2
        s0, s1 = s1, s2
    end

    intervals = Tuple{Float64,Float64}[]
    left = 0.0
    increasing = true
    for e in turns
        if increasing && e > left
            push!(intervals, (left, e))
        end
        increasing = !increasing
        left = e
    end
    if increasing && ETA_MAX > left
        push!(intervals, (left, ETA_MAX))
    end
    return intervals
end

# Invert eta*Z on an increasing interval. Target is P*scale/(RT).
# The ideal-gas estimate supplies an optional tighter dilute bracket.
function _eta_root(c, target, interval)
    lo, hi = interval
    flo = _reduced_pressure(c, lo) - target
    fhi = _reduced_pressure(c, hi) - target
    (isfinite(flo) && isfinite(fhi)) || return nothing
    (flo > 0.0 || fhi < 0.0) && return nothing
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    if lo == 0.0 && target > 0.0 && 2.0 * target < hi
        trial = 2.0 * target
        ft = _reduced_pressure(c, trial) - target
        if ft >= 0.0
            hi, fhi = trial, ft
        else
            lo, flo = trial, ft
        end
    end

    for iteration in 1:100
        mid = (lo + hi) / 2.0
        (mid == lo || mid == hi) && break
        fm = _reduced_pressure(c, mid) - target
        isfinite(fm) || return nothing
        fm == 0.0 && return mid
        if fm > 0.0
            hi, fhi = mid, fm
        else
            lo, flo = mid, fm
        end
    end
    return abs(flo) < abs(fhi) ? lo : hi
end

function _density_root(c, target, phase)
    best = NaN
    best_g = Inf
    for interval in _branches(c)
        e = _eta_root(c, target, interval)
        e === nothing && continue
        e > 0.0 || continue
        if phase == "vapor"
            return e
        elseif phase == "liquid"
            best = e
        else
            # A.50 with terms independent of the root removed.
            g = _alpha(c, e) + target / e + log(e)
            if g < best_g
                best_g = g
                best = e
            end
        end
    end
    return best
end

function _failed_state(n)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, lnphi=fill(NaN, n), converged=false)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Calculate a pure or binary homogeneous state. Phase is "vapor",
"liquid", or "stable". Entropy in Sres_J_mol_K uses the fixed-density
ideal-gas reference. Sres_TP_J_mol_K uses the fixed-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xn, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    n = length(xn)
    masses = _positive_vector(molar_mass_g_mol, n, "molar_mass_g_mol")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _checked_curve(T, xn, p)
    target = P * c.scale / (R * T)
    isfinite(target) && target > 0.0 || return _failed_state(n)
    e = _density_root(c, target, phase)
    isfinite(e) && e > 0.0 || return _failed_state(n)

    h = _chemical(T, xn, p, c, e)
    z = target / e
    z > 0.0 && isfinite(z) || return _failed_state(n)
    # Allow for subtractive cancellation in Z at very low liquid pressures.
    abs((1.0 + h.zr) - z) <= 2.0e-9 * max(1.0, abs(z), abs(h.zr)) ||
        return _failed_state(n)

    u = _internal_energy_RT(T, h.rho, xn, p)
    lnz = log(z)
    lnphi = [h.mu[i] - lnz for i in 1:n]
    A = R * T * h.a
    H = R * T * (u + h.zr)
    Sv = R * (u - h.a)
    Sp = Sv + R * lnz
    mass = sum(xn[i] * masses[i] for i in 1:n)
    rhomass = h.rho * mass * 1.0e-3
    ok = all(isfinite, (h.rho, rhomass, z, A, H, Sv, Sp)) &&
         all(isfinite, lnphi)
    ok || return _failed_state(n)
    return (rho_mol_m3=h.rho, rho_kg_m3=rhomass, Z=z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp, lnphi=lnphi, converged=true)
end