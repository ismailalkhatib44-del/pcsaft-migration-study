# Bisection with a finite iteration bound. The closest endpoint is
# retained when the interval reaches floating-point resolution.
function _bisect(f, left, right)
    a, b = left, right
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite root bracket"))
    iszero(fa) && return a
    iszero(fb) && return b
    signbit(fa) != signbit(fb) ||
        throw(ErrorException("root is not bracketed"))

    for iteration in 1:160
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && break
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        iszero(fm) && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        if b - a <= 2.0 * eps(max(abs(a), abs(b)))
            break
        end
    end
    return abs(fa) <= abs(fb) ? a : b
end

# Refinement for a small positive sampled minimum of dP/drho.
# A narrowly separated pair of spinodals can fall within one grid cell.
function _slope_minimum(q, a, b)
    for iteration in 1:50
        c = a + (b - a) / 3.0
        d = b - (b - a) / 3.0
        if _slope(q, c) <= _slope(q, d)
            b = d
        else
            a = c
        end
    end
    return 0.5 * (a + b)
end

# Locate mechanically increasing intervals independently of target
# pressure. A quadratic grid gives additional resolution in the vapor.
function _branches(q)
    ngrid = 384
    grid = [ETA_MAX * (i / ngrid)^2 for i in 0:ngrid]
    slopes = [_slope(q, e) for e in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite isothermal pressure derivative"))

    cuts = Float64[0.0]
    for i in 1:ngrid
        a, b = grid[i], grid[i + 1]
        da, db = slopes[i], slopes[i + 1]
        if iszero(da) && a > 0.0
            push!(cuts, a)
        elseif !iszero(db) && signbit(da) != signbit(db)
            push!(cuts, _bisect(e -> _slope(q, e), a, b))
        end
    end

    for i in 2:ngrid
        if 0.0 < slopes[i] < 0.05 &&
           slopes[i] <= slopes[i - 1] &&
           slopes[i] <= slopes[i + 1] &&
           slopes[i - 1] > 0.0 && slopes[i + 1] > 0.0
            a, b = grid[i - 1], grid[i + 1]
            e = _slope_minimum(q, a, b)
            if _slope(q, e) < 0.0
                push!(cuts, _bisect(z -> _slope(q, z), a, e))
                push!(cuts, _bisect(z -> _slope(q, z), e, b))
            end
        end
    end

    push!(cuts, ETA_MAX)
    sort!(cuts)
    unique!(cuts)

    intervals = Tuple{Float64, Float64}[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        if hi > lo && _slope(q, 0.5 * (lo + hi)) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    isempty(intervals) &&
        throw(ErrorException("no mechanically stable density interval"))
    return intervals
end

# Return nothing when the target does not belong to this branch.
# The dimensionless pressure target is P*scale/(RT).
function _invert_branch(q, branch, target)
    lo, hi = branch
    plo = _reduced_pressure(q, lo)
    phi = _reduced_pressure(q, hi)
    if !(isfinite(plo) && isfinite(phi) && plo <= target <= phi)
        return nothing
    end
    target == plo && return lo
    target == phi && return hi

    # A dilute gas has eta close to the reduced pressure. Shortening
    # the bracket also supports extremely small positive pressures.
    if lo == 0.0 && target > 0.0 && 2.0 * target < hi
        trial = 2.0 * target
        if _reduced_pressure(q, trial) >= target
            hi = trial
        end
    end
    e = _bisect(z -> _reduced_pressure(q, z) - target, lo, hi)
    err = abs(_reduced_pressure(q, e) - target)
    tolerance = 1.0e-11 * abs(target) +
                5.0e-13 * max(1.0, q.m0) * e
    if !isfinite(err) || err > tolerance
        return nothing
    end
    return e
end

function _density_root(q, T, P, phase)
    target = (P / (R * T)) * q.scale
    isfinite(target) && target > 0.0 ||
        throw(DomainError(P, "pressure is outside numerical range"))

    roots = Float64[]
    for branch in _branches(q)
        e = _invert_branch(q, branch, target)
        if e !== nothing && e > 0.0 && _slope(q, e) >= -1.0e-10
            push!(roots, e)
        end
    end
    isempty(roots) &&
        throw(ErrorException("no admissible density root at the specified T and P"))

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # At fixed T, P and composition, the homogeneous root with the
    # smallest residual Gibbs energy is thermodynamically preferred.
    chosen = first(roots)
    best = Inf
    for eta in roots
        Z = target / eta
        gres = _helmholtz(q, eta) + Z - 1.0 - log(Z)
        if isfinite(gres) && gres < best
            chosen, best = eta, gres
        end
    end
    isfinite(best) || throw(ErrorException("Gibbs energy evaluation failed"))
    return chosen
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at fixed molar density.
The returned pressure is in Pa and residual Helmholtz energy is in J/mol.
This direct EOS evaluation also permits mechanically unstable densities.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, fractions, fluid = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    q = _real_isotherm(fluid, T, fractions)
    eta = rho * q.scale
    0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "density is outside the packing-fraction range"))

    Z = _zfactor(q, eta)
    P = rho * R * T * Z
    A = R * T * _helmholtz(q, eta)
    all(isfinite, (P, Z, A)) ||
        throw(ErrorException("nonfinite fixed-density EOS result"))

    return (P_Pa = P, Z = Z, Ares_J_mol = A, converged = true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve a homogeneous state at fixed temperature, pressure and composition.
`phase` selects the lowest-density root ("vapor"), highest-density root
("liquid"), or minimum-Gibbs-energy homogeneous root ("stable").

`Sres_J_mol_K` uses the fixed-temperature, fixed-density ideal reference.
`Sres_TP_J_mol_K` provides the corresponding fixed-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    if !(phase isa AbstractString &&
         phase in ("stable", "vapor", "liquid"))
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end

    T, fractions, fluid = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    mass = _positive_vector(molar_mass_g_mol, length(fractions),
                            "molar_mass_g_mol")
    q = _real_isotherm(fluid, T, fractions)
    eta = _density_root(q, T, P, phase)
    rho = eta / q.scale

    # The pressure-defined Z avoids cancellation at low-pressure
    # liquid roots, where the residual contribution approaches -1.
    Z = P / (rho * R * T)
    a = _helmholtz(q, eta)
    tda = _temperature_derivative(fluid, T, fractions, rho)
    A = R * T * a
    H = R * T * ((Z - 1.0) - tda)
    S = -R * (a + tda)
    S_TP = S + R * log(Z)

    mu = _chemical_potentials(fluid, T, fractions, q, eta, Z)
    lnphi = mu .- log(Z)
    mean_mass = sum(fractions[i] * mass[i] for i in eachindex(mass))
    rho_mass = rho * mean_mass * 1.0e-3

    if !(rho > 0.0 && Z > 0.0 &&
         all(isfinite, (rho, rho_mass, Z, A, H, S, S_TP)) &&
         all(isfinite, lnphi))
        throw(ErrorException("nonfinite homogeneous-state result"))
    end

    return (rho_mol_m3 = rho,
            rho_mass_kg_m3 = rho_mass,
            Z = Z,
            Ares_J_mol = A,
            Hres_J_mol = H,
            Sres_J_mol_K = S,
            Sres_TP_J_mol_K = S_TP,
            lnphi = lnphi,
            converged = true)
end