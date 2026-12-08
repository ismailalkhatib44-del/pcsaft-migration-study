# Density searches cover the dilute region logarithmically and the rest
# of the physical packing interval linearly. Located extrema are inserted
# into the pressure brackets to resolve closely spaced subcritical roots.
const ETA_GRID = Tuple(vcat(
    [0.0],
    collect(exp.(range(log(1.0e-13), log(0.02); length=100))),
    collect(range(0.02, ETA_MAX; length=701))[2:end]
))

function _bisect(f, left, right; maxiter=160)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ConvergenceError("nonfinite values in a root bracket"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ConvergenceError("root is not bracketed"))
    for _ in 1:maxiter
        mid = a + (b - a) / 2.0
        if mid == a || mid == b
            return abs(fa) <= abs(fb) ? a : b
        end
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during root refinement"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return abs(fa) <= abs(fb) ? a : b
end

function _q(c, eta)
    _, z = _at_eta(c, eta)
    return eta * z
end

function _dq(c, eta)
    e = complex(eta, COMPLEX_STEP)
    _, z = _at_eta(c, e)
    return imag(e * z) / COMPLEX_STEP
end

function _spinodals(c)
    result = Float64[]
    a = ETA_GRID[1]
    fa = _dq(c, a)
    for j in 2:length(ETA_GRID)
        b = ETA_GRID[j]
        fb = _dq(c, b)
        if isfinite(fa) && isfinite(fb)
            if fa == 0.0 && a > 0.0
                push!(result, a)
            elseif fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
                push!(result, _bisect(e -> _dq(c, e), a, b))
            elseif fb == 0.0
                push!(result, b)
            end
        end
        a, fa = b, fb
    end
    sort!(result)
    unique!(result)
    return result
end

function _density_roots(c, pressure)
    target = pressure * c.b / (R * c.T)
    isfinite(target) && target > 0.0 ||
        throw(ConvergenceError("pressure is outside the solvable numerical range"))
    knots = collect(ETA_GRID)
    append!(knots, _spinodals(c))
    sort!(knots)
    unique!(knots)
    candidates = Float64[]
    a = knots[1]
    fa = _q(c, a) - target
    for j in 2:length(knots)
        b = knots[j]
        fb = _q(c, b) - target
        if isfinite(fa) && isfinite(fb)
            fa == 0.0 && a > 0.0 && push!(candidates, a)
            if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
                push!(candidates, _bisect(e -> _q(c, e) - target, a, b))
            elseif fb == 0.0
                push!(candidates, b)
            end
        end
        a, fa = b, fb
    end
    sort!(candidates)
    roots = Float64[]
    for eta in candidates
        ar, z = _at_eta(c, eta)
        slope = _dq(c, eta)
        residual = abs(eta * z - target)
        tolerance = 2.0e-9 * target +
                    256.0 * eps(Float64) * max(eta, target)
        if isfinite(ar) && isfinite(z) && z > 0.0 &&
           isfinite(slope) && slope > 0.0 && residual <= tolerance
            if isempty(roots) ||
               abs(eta - roots[end]) > 1.0e-9 * max(eta, roots[end], 1.0e-15)
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _select_root(c, pressure, phase)
    roots = _density_roots(c, pressure)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))
    phase == "vapor" && return roots[1], length(roots)
    phase == "liquid" && return roots[end], length(roots)
    best = roots[1]
    bestg = Inf
    for eta in roots
        a, z = _at_eta(c, eta)
        g = a + z - 1.0 - log(z)
        if g < bestg
            best, bestg = eta, g
        end
    end
    return best, length(roots)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous PC-SAFT state. phase is "stable", "vapor", or "liquid".
The outer mechanically stable density roots define vapor and liquid;
"stable" minimizes homogeneous Gibbs energy among the density roots.

Sres_J_mol_K is the residual entropy relative to the ideal gas at the same
T and molar density, matching the supplied public reference table.
Sres_PT_J_mol_K instead uses the ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive_scalar(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(composition))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = _check_context(_prepare(T, composition, p))
    eta, root_count = _select_root(c, pressure, phase)
    rho = eta / c.b
    a, z, mu = _chemical(T, rho, composition, p)
    dadt = _temperature_derivative(T, rho, composition, p)
    lnphi = mu .- log(z)
    ares = R * T * a
    hres = R * T * (-T * dadt + z - 1.0)
    sres = -R * (a + T * dadt)
    srespt = sres + R * log(z)
    gres = R * T * (a + z - 1.0 - log(z))
    all(isfinite, (rho, ares, hres, sres, srespt, gres)) &&
    all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite homogeneous-state result"))
    return (rho_mol_m3=rho,
            rho_kg_m3=rho * sum(composition .* masses) / 1000.0,
            Z=z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_PT_J_mol_K=srespt,
            Gres_J_mol=gres, lnphi=lnphi, mu_res_over_RT=mu,
            P_Pa=pressure, P_calculated_Pa=rho * R * T * z,
            eta=eta, density_root_count=root_count,
            mechanically_stable=true, converged=true)
end

# Pure saturation, also used at the two endpoints of a binary bubble curve.
function _saturation(c)
    extrema = _spinodals(c)
    length(extrema) >= 2 ||
        throw(ConvergenceError("no subcritical pure-fluid coexistence interval found"))
    scale = R * c.T / c.b
    function difference(logpressure)
        pressure = exp(logpressure)
        roots = _density_roots(c, pressure)
        length(roots) >= 2 || return NaN
        av, zv = _at_eta(c, roots[1])
        al, zl = _at_eta(c, roots[end])
        return al + zl - 1.0 - log(zl) -
               (av + zv - 1.0 - log(zv))
    end
    for j in 1:(length(extrema) - 1)
        e1, e2 = extrema[j], extrema[j + 1]
        _dq(c, (e1 + e2) / 2.0) < 0.0 || continue
        pmax = scale * _q(c, e1)
        pmin = scale * _q(c, e2)
        pmax > max(0.0, pmin) || continue
        width = pmax - max(0.0, pmin)
        hi = pmax - 1.0e-8 * width
        lo = pmin > 0.0 ?
             pmin + 1.0e-8 * width : pmax * 1.0e-12
        hi > lo > 0.0 || continue
        flo, fhi = difference(log(lo)), difference(log(hi))
        if pmin <= 0.0
            for _ in 1:12
                isfinite(flo) && isfinite(fhi) &&
                    signbit(flo) != signbit(fhi) && break
                lo *= 1.0e-3
                flo = difference(log(lo))
            end
        end
        if isfinite(flo) && isfinite(fhi) &&
           (flo == 0.0 || fhi == 0.0 || signbit(flo) != signbit(fhi))
            lp = _bisect(difference, log(lo), log(hi); maxiter=120)
            pressure = exp(lp)
            roots = _density_roots(c, pressure)
            length(roots) >= 2 || continue
            abs(difference(lp)) <= 1.0e-7 || continue
            return pressure, roots[end] / c.b, roots[1] / c.b
        end
    end
    throw(ConvergenceError("could not bracket a nontrivial pure-fluid saturation state"))
end

# Both fractions are formed explicitly, preserving a tiny minority fraction.
function _binary_composition(w)
    if w >= 0.0
        r = exp(-min(w, 700.0))
        return [1.0 / (1.0 + r), r / (1.0 + r)]
    else
        r = exp(max(w, -700.0))
        return [r / (1.0 + r), 1.0 / (1.0 + r)]
    end
end

_logit(x) = log(x[1]) - log(x[2])

function _logsumexp2(v)
    a = max(v[1], v[2])
    return a + log(exp(v[1] - a) + exp(v[2] - a))
end

# Unknowns are log(rho_L), log(rho_V), and log(y1/y2).
# Chemical potentials, rather than log fugacities, allow trial iterates
# with negative pressure without evaluating log(Z).
function _bubble_residual(T, x, p, cL, q)
    all(isfinite, q) || return nothing
    abs(q[1]) < 700.0 && abs(q[2]) < 700.0 && abs(q[3]) <= 700.0 ||
        return nothing
    rhoL, rhoV = exp(q[1]), exp(q[2])
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    y = _binary_composition(q[3])
    cV = _prepare(T, y, p)
    etaL, etaV = rhoL * cL.b, rhoV * cV.b
    0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing
    _, zL, muL = _chemical(T, rhoL, x, p)
    _, zV, muV = _chemical(T, rhoV, y, p)
    f = [rhoL / rhoV * zL - zV,
         q[1] - q[2] + log(x[1]) - log(y[1]) + muL[1] - muV[1],
         q[1] - q[2] + log(x[2]) - log(y[2]) + muL[2] - muV[2]]
    all(isfinite, f) || return nothing
    return (f=f, rhoL=rhoL, rhoV=rhoV, y=y, zL=zL, zV=zV)
end

function _finish_bubble(T, x, p, cL, current, iterations)
    current.rhoL / current.rhoV > 1.001 || return nothing
    pL = current.rhoL * R * T * current.zL
    pV = current.rhoV * R * T * current.zV
    pressure = (pL + pV) / 2.0
    isfinite(pressure) && pressure > 0.0 || return nothing
    abs(pL - pV) <= 1.0e-7 * pressure || return nothing
    cV = _prepare(T, current.y, p)
    etaL = current.rhoL * cL.b
    etaV = current.rhoV * cV.b
    _dq(cL, etaL) > 0.0 && _dq(cV, etaV) > 0.0 || return nothing
    rootsL = _density_roots(cL, pressure)
    rootsV = _density_roots(cV, pressure)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    abs(rootsL[end] - etaL) <= 2.0e-6 * etaL || return nothing
    abs(rootsV[1] - etaV) <= 2.0e-6 * etaV || return nothing
    return (P_Pa=pressure, y_vapor=copy(current.y),
            rho_liquid_mol_m3=current.rhoL,
            rho_vapor_mol_m3=current.rhoV,
            chemical_potential_residual=max(abs(current.f[2]), abs(current.f[3])),
            iterations=iterations, converged=true)
end

function _newton_bubble(T, x, p, cL, start)
    q = copy(start)
    for iteration in 1:90
        current = _bubble_residual(T, x, p, cL, q)
        current === nothing && return nothing
        error = maximum(abs, current.f)
        if error < 2.0e-10
            return _finish_bubble(T, x, p, cL, current, iteration)
        end
        jacobian = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            qp, qm = copy(q), copy(q)
            qp[j] += h
            qm[j] -= h
            plus = _bubble_residual(T, x, p, cL, qp)
            minus = _bubble_residual(T, x, p, cL, qm)
            if plus !== nothing && minus !== nothing
                jacobian[:, j] = (plus.f - minus.f) / (2.0 * h)
            elseif plus !== nothing
                jacobian[:, j] = (plus.f - current.f) / h
            elseif minus !== nothing
                jacobian[:, j] = (current.f - minus.f) / h
            else
                return nothing
            end
        end
        step = try
            -(jacobian \ current.f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]), abs(step[2]), abs(step[3]) / 3.0)
        step ./= limiter
        accepted = false
        alpha = 1.0
        for _ in 1:24
            trialq = q + alpha * step
            trial = _bubble_residual(T, x, p, cL, trialq)
            if trial !== nothing &&
               maximum(abs, trial.f) < error * (1.0 - 1.0e-4 * alpha)
                q = trialq
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary vapor-liquid coexistence at fixed T and liquid composition.
Returns P, vapor composition, both molar densities, and converged=true.
Pure endpoints are supported. A ConvergenceError reports absent, unresolved,
or unsuccessful coexistence calculations; a trivial single-phase solution
is never returned as a bubble point.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)
    cL = _check_context(_prepare(T, x, p))
    if x[1] == 0.0 || x[2] == 0.0
        pressure, rhoL, rhoV = _saturation(cL)
        return (P_Pa=pressure, y_vapor=copy(x),
                rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
                converged=true)
    end

    scale = R * T / cL.b
    references = scale .* [1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3,
                            0.01, 0.03, 0.07, 0.15, 0.3]
    for eta in _spinodals(cL)
        pressure = scale * _q(cL, eta)
        if pressure > 0.0
            push!(references, pressure * 1.02)
            push!(references, pressure * 0.98)
        end
    end
    sort!(references)
    unique!(references)

    # Low-pressure liquid fugacities provide a parameterized initial
    # estimate of both pressure and vapor composition.
    for reference in references
        roots = _density_roots(cL, reference)
        isempty(roots) && continue
        rho = roots[end] / cL.b
        _, z, mu = _chemical(T, rho, x, p)
        z > 0.0 && all(isfinite, mu) || continue
        weights = log.(x) + mu .- log(z)
        y = _binary_composition(weights[1] - weights[2])
        logguess = log(reference) + clamp(_logsumexp2(weights), -40.0, 40.0)
        isfinite(logguess) && abs(logguess) < 650.0 || continue
        guess = exp(logguess)
        cV = _prepare(T, y, p)
        for factor in (1.0, 0.5, 2.0)
            pressure = guess * factor
            rootsL = _density_roots(cL, pressure)
            rootsV = _density_roots(cV, pressure)
            isempty(rootsL) && continue
            isempty(rootsV) && continue
            rhoL, rhoV = rootsL[end] / cL.b, rootsV[1] / cV.b
            rhoL > 1.001 * rhoV || continue
            start = [log(rhoL), log(rhoV), _logit(y)]
            result = _newton_bubble(T, x, p, cL, start)
            result !== nothing && return result
        end
    end

    # Independent density/composition starts also cover cases where a
    # useful low-pressure liquid root is unavailable.
    volatility_direction = p.m[1] * p.epsilon[1] <= p.m[2] * p.epsilon[2] ?
                           1.0 : -1.0
    for shift in (4.0, 2.0, -2.0, -4.0, 0.0)
        w = clamp(_logit(x) + volatility_direction * shift, -690.0, 690.0)
        for etaL in (0.4, 0.25, 0.55)
            rhoL = etaL / cL.b
            for ratio in (50.0, 5.0, 500.0)
                rhoV = rhoL / ratio
                result = _newton_bubble(T, x, p, cL,
                                       [log(rhoL), log(rhoV), w])
                result !== nothing && return result
            end
        end
    end
    throw(ConvergenceError(
        "no nontrivial binary bubble point converged; coexistence may be absent " *
        "or too close to critical coalescence"))
end