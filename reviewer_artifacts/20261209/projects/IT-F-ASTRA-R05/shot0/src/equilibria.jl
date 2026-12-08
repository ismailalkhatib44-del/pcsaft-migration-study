# Density inversion is bracketed between numerically located spinodals.
# All solvers have finite iteration limits and explicit failure reporting.

function _peta(T, eta, x, p, B)
    rho = eta / B
    return rho * R * T * _core(T, rho, x, p).Z
end

function _dpeta(T, eta, x, p, B)
    h = 1.0e-20
    return imag(_peta(T, eta + im * h, x, p, B)) / h
end

function _bracket_zero(f, lo, hi; ftol=0.0)
    flo, fhi = f(lo), f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi) ||
        throw(ErrorException("root is not bracketed"))
    best = abs(flo) < abs(fhi) ? lo : hi
    bestf = min(abs(flo), abs(fhi))
    for iteration in 1:100
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && return best
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite bracket evaluation"))
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return best
end

function _topology(T, x, p)
    B = _packing_factor(T, x, p)
    isfinite(B) && B > 0 ||
        throw(ErrorException("invalid packing factor"))
    grid = vcat([0.0],
                exp.(range(log(1.0e-12), log(0.02); length=100)),
                collect(range(0.02, ETA_MAX; length=1001)))
    unique!(sort!(grid))
    spin = Float64[]
    f = e -> _dpeta(T, e, x, p, B)
    left = grid[1]
    fl = f(left)
    isfinite(fl) || throw(ErrorException("nonfinite isotherm derivative"))
    for right in grid[2:end]
        fr = f(right)
        isfinite(fr) || throw(ErrorException("nonfinite isotherm derivative"))
        if fl == 0 && 0 < left < ETA_MAX
            push!(spin, left)
        elseif fr != 0 && signbit(fl) != signbit(fr)
            push!(spin, _bracket_zero(f, left, right))
        end
        left, fl = right, fr
    end
    unique!(sort!(spin))
    knots = vcat([0.0], spin, [ETA_MAX])
    pressures = [_peta(T, e, x, p, B) for e in knots]
    all(isfinite, pressures) ||
        throw(ErrorException("nonfinite isotherm pressure"))
    return (B=B, knots=knots, pressures=pressures)
end

function _pressure_root(T, P, x, p, B, lo, hi)
    f = e -> _peta(T, e, x, p, B) - P
    flo, fhi = f(lo), f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ErrorException("density root is not bracketed"))
    ideal = P * B / (R * T)
    e = lo < ideal < hi ? ideal : (lo + hi) / 2
    best, bestf = e, Inf
    for iteration in 1:110
        fe = f(e)
        isfinite(fe) || throw(ErrorException("nonfinite density iteration"))
        if abs(fe) < bestf
            best, bestf = e, abs(fe)
        end
        abs(fe) <= 2.0e-12 * P && return e
        if signbit(fe) == signbit(flo)
            lo, flo = e, fe
        else
            hi, fhi = e, fe
        end
        derivative = _dpeta(T, e, x, p, B)
        trial = e - fe / derivative
        if !isfinite(trial) || !(lo < trial < hi)
            trial = lo + (hi - lo) / 2
        end
        (trial == e || trial == lo || trial == hi) && return best
        e = trial
    end
    return best
end

function _density_roots(T, P, x, p, topo)
    etas = Float64[]
    for i in 1:(length(topo.knots) - 1)
        lo, hi = topo.knots[i], topo.knots[i + 1]
        flo = topo.pressures[i] - P
        fhi = topo.pressures[i + 1] - P
        if flo == 0
            e = lo
        elseif fhi == 0
            e = hi
        elseif signbit(flo) != signbit(fhi)
            e = _pressure_root(T, P, x, p, topo.B, lo, hi)
        else
            continue
        end
        if 0 < e < ETA_MAX && _dpeta(T, e, x, p, topo.B) > 0
            if isempty(etas) || abs(e - etas[end]) >
                               1.0e-9 * max(e, etas[end], 1.0e-12)
                push!(etas, e)
            end
        end
    end
    sort!(etas)
    return etas ./ topo.B
end

function _gibbs(T, P, rho, x, p)
    c = _core(T, rho, x, p)
    # Target-pressure Z avoids taking log of pressure cancellation noise
    # for a dense root at very small imposed pressure.
    return c.a + c.Z - 1 - log(P / (rho * R * T))
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, status=message)
end

# Endpoint bubble points reduce to a pure-fluid saturation calculation.
function _pure_saturation(T, p)
    x = [1.0]
    topo = _topology(T, x, p)
    length(topo.knots) >= 4 || return nothing
    pmax = topo.pressures[2]
    pmin = max(0.0, topo.pressures[end - 1])
    pmax > pmin && pmax > 0 || return nothing
    span = pmax - pmin
    low = pmin > 0 ? pmin + 1.0e-9 * span : max(pmax * 1.0e-13, 1.0e-15)
    high = pmax - 1.0e-9 * span
    low < high || return nothing

    function gap(logp)
        pressure = exp(logp)
        rr = _density_roots(T, pressure, x, p, topo)
        length(rr) >= 2 || return NaN
        return _gibbs(T, pressure, rr[end], x, p) -
               _gibbs(T, pressure, rr[1], x, p)
    end

    # Scan logarithmic pressure to accommodate very low saturation pressures.
    logs = range(log(low), log(high); length=90)
    previous = nothing
    bracket = nothing
    for lp in logs
        value = gap(lp)
        isfinite(value) || continue
        if value == 0
            bracket = (lp, lp)
            break
        end
        if previous !== nothing && signbit(previous[2]) != signbit(value)
            bracket = (previous[1], lp)
            break
        end
        previous = (lp, value)
    end
    bracket === nothing && return nothing
    lp = bracket[1] == bracket[2] ? bracket[1] :
         _bracket_zero(gap, bracket[1], bracket[2]; ftol=2.0e-11)
    P = exp(lp)
    rr = _density_roots(T, P, x, p, topo)
    length(rr) >= 2 || return nothing
    rhoV, rhoL = rr[1], rr[end]
    rhoL > rhoV * (1 + 1.0e-5) || return nothing
    abs(gap(lp)) < 1.0e-7 || return nothing
    pl = rhoL * R * T * _core(T, rhoL, x, p).Z
    pv = rhoV * R * T * _core(T, rhoV, x, p).Z
    max(abs(pl - P), abs(pv - P)) <= max(1.0e-5, 2.0e-7 * P) ||
        return nothing
    return (P=P, rhoL=rhoL, rhoV=rhoV)
end

# Both fractions are computed explicitly, preserving a tiny second fraction
# even when the first rounds to one.
function _logistic_composition(w)
    if w >= 0
        t = exp(-w)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(w)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

function _bubble_equations(u, T, x, p, BL)
    all(isfinite, u) || return nothing
    abs(u[3]) < 650 || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    isfinite(rhoL) && isfinite(rhoV) && rhoL > 0 && rhoV > 0 ||
        return nothing
    y = _logistic_composition(u[3])
    BV = _packing_factor(T, y, p)
    etaL, etaV = rhoL * BL, rhoV * BV
    # Exclude the identical-phase solution without crossing close packing.
    0 < etaV < etaL - 1.0e-7 && etaL < ETA_MAX || return nothing
    muL, cL = _chemical(T, rhoL, x, p)
    muV, cV = _chemical(T, rhoV, y, p)
    all(isfinite, muL) && all(isfinite, muV) ||
        return nothing
    F = [
        u[1] - u[2] + log(x[1]) - log(y[1]) + muL[1] - muV[1],
        u[1] - u[2] + log(x[2]) - log(y[2]) + muL[2] - muV[2],
        (rhoL * cL.Z - rhoV * cV.Z) / (sqrt(rhoL) * sqrt(rhoV)),
    ]
    all(isfinite, F) || return nothing
    return (F=F, rhoL=rhoL, rhoV=rhoV, y=y, etaL=etaL, etaV=etaV,
            muL=muL, muV=muV, cL=cL, cV=cV)
end

function _bubble_newton(seed, T, x, p, BL)
    u = copy(seed)
    current = _bubble_equations(u, T, x, p, BL)
    current === nothing && return nothing
    for iteration in 1:100
        F = current.F
        maximum(abs.(F)) < 2.0e-10 && return current
        J = zeros(3, 3)
        h = 1.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            cp = _bubble_equations(up, T, x, p, BL)
            cm = _bubble_equations(um, T, x, p, BL)
            if cp !== nothing && cm !== nothing
                J[:, j] = (cp.F - cm.F) / (2 * h)
            elseif cp !== nothing
                J[:, j] = (cp.F - F) / h
            elseif cm !== nothing
                J[:, j] = (F - cm.F) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ F)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]) / 0.35,
                      abs(step[2]) / 1.5, abs(step[3]) / 2.0)
        step ./= limiter
        objective = sum(abs2, F)
        accepted = false
        scale = 1.0
        for backtrack in 1:22
            trialu = u + scale * step
            trial = _bubble_equations(trialu, T, x, p, BL)
            if trial !== nothing &&
               sum(abs2, trial.F) < objective * (1 - 1.0e-4 * scale)
                u, current = trialu, trial
                accepted = true
                break
            end
            scale *= 0.5
        end
        if !accepted
            return maximum(abs.(F)) < 1.0e-8 ? current : nothing
        end
    end
    return maximum(abs.(current.F)) < 1.0e-8 ? current : nothing
end

function _validated_bubble(c, T, x, p)
    c === nothing && return nothing
    PL = c.rhoL * R * T * c.cL.Z
    PV = c.rhoV * R * T * c.cV.Z
    isfinite(PL) && isfinite(PV) && PL > 0 && PV > 0 ||
        return nothing
    P = (PL + PV) / 2
    abs(PL - PV) <= 2.0e-7 * P || return nothing
    maximum(abs.(c.F[1:2])) <= 1.0e-7 || return nothing
    c.etaL - c.etaV > 1.0e-5 || return nothing

    tL, tV = _topology(T, x, p), _topology(T, c.y, p)
    rL = _density_roots(T, P, x, p, tL)
    rV = _density_roots(T, P, c.y, p, tV)
    isempty(rL) && return nothing
    isempty(rV) && return nothing
    abs(rL[end] / c.rhoL - 1) <= 2.0e-5 || return nothing
    abs(rV[1] / c.rhoV - 1) <= 2.0e-5 || return nothing
    _dpeta(T, c.etaL, x, p, tL.B) > 0 || return nothing
    _dpeta(T, c.etaV, c.y, p, tV.B) > 0 || return nothing

    lnL = c.muL .- log(P / (c.rhoL * R * T))
    lnV = c.muV .- log(P / (c.rhoV * R * T))
    residual = maximum(abs.(log.(x) + lnL - log.(c.y) - lnV))
    residual <= 2.0e-7 || return nothing
    return (P_Pa=P, y_vapor=c.y ./ sum(c.y),
            rho_liquid_mol_m3=c.rhoL, rho_vapor_mol_m3=c.rhoV,
            lnphi_liquid=lnL, lnphi_vapor=lnV,
            equilibrium_residual=residual, converged=true, status="ok")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point from equality of pressure and both
component chemical potentials. Explicit parameters and constant kij are used.
Pure-composition endpoints are supported. A nontrivial, mechanically stable
liquid/vapor pair is required; unsuccessful searches return converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _vector(molar_mass_g_mol, "molar_mass_g_mol"; n=2, positive=true)

    if any(iszero, x)
        k = x[1] == 0 ? 2 : 1
        pure = Parameters([p.m[k]], [p.sigma[k]], [p.epsilon[k]], zeros(1, 1))
        sat = _pure_saturation(T, pure)
        sat === nothing &&
            return _bubble_failure("no pure-fluid saturation pair found at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, status="ok")
    end

    BL = _packing_factor(T, x, p)
    topo = _topology(T, x, p)
    eta_seeds = [0.45, 0.35, 0.55, 0.25, 0.60]
    low_roots = _density_roots(T, 1.0, x, p, topo)
    if !isempty(low_roots)
        el = low_roots[end] * BL
        el > 0.05 && pushfirst!(eta_seeds, el)
    end
    seeds = Vector{Float64}[]

    # Approximate vapor partial densities from each trial liquid's residual
    # chemical potentials. This does not require critical-property tables.
    for el in eta_seeds
        rhoL = el / BL
        muL, cl = _chemical(T, rhoL, x, p)
        all(isfinite, muL) || continue
        lw = log.(x) + muL
        top = maximum(lw)
        logsum = top + log(sum(exp.(lw .- top)))
        w = clamp(lw[1] - lw[2], -60.0, 60.0)
        y = _logistic_composition(w)
        BV = _packing_factor(T, y, p)
        logrv = clamp(log(rhoL) + logsum,
                      log(rhoL) - 25.0,
                      log(min(0.20 / BV, 0.6 * rhoL)))
        for shift in (0.0, -log(3.0), log(3.0))
            push!(seeds, [log(rhoL), logrv + shift, w])
        end
    end

    # Additional starts cover mixtures with a supercritical light component,
    # and cases where a zero-pressure liquid does not exist.
    wx = log(x[1]) - log(x[2])
    energetic = wx + 2 * (p.m[2] * p.epsilon[2] -
                          p.m[1] * p.epsilon[1]) / T
    wseeds = unique([clamp(energetic, -30.0, 30.0),
                     clamp(wx + 4, -30.0, 30.0),
                     clamp(wx - 4, -30.0, 30.0), 0.0, 3.0, -3.0])
    for el in (0.42, 0.28), w in wseeds
        y = _logistic_composition(w)
        BV = _packing_factor(T, y, p)
        for ev in (0.002, 0.025, 0.10)
            push!(seeds, [log(el / BL), log(ev / BV), w])
        end
    end

    for seed in seeds
        candidate = _bubble_newton(seed, T, x, p, BL)
        result = _validated_bubble(candidate, T, x, p)
        result === nothing || return result
    end
    return _bubble_failure("no verified nontrivial liquid/vapor bubble point found")
end