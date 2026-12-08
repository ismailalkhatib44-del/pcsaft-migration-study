# Density search first locates pressure extrema, then solves each monotone
# interval. Local extrema of the pressure slope receive an additional search
# to resolve narrow van der Waals loops near critical conditions.

function extremum_node(T, x, model, scale, lo, hi, sense)
    g = (sqrt(5.0) - 1.0) / 2.0
    c = hi - g * (hi - lo)
    d = lo + g * (hi - lo)
    pc = try_density_point(T, c / scale, x, model)
    pd = try_density_point(T, d / scale, x, model)
    for _ in 1:64
        fc = pc === nothing ? Inf : sense * pc.slope
        fd = pd === nothing ? Inf : sense * pd.slope
        if fc <= fd
            hi = d
            d, pd = c, pc
            c = hi - g * (hi - lo)
            pc = try_density_point(T, c / scale, x, model)
        else
            lo = c
            c, pc = d, pd
            d = lo + g * (hi - lo)
            pd = try_density_point(T, d / scale, x, model)
        end
    end
    fc = pc === nothing ? Inf : sense * pc.slope
    fd = pd === nothing ? Inf : sense * pd.slope
    return fc <= fd ? (c, pc) : (d, pd)
end

function stationary_eta(T, x, model, scale, lo, hi, sl)
    for _ in 1:80
        mid = 0.5 * lo + 0.5 * hi
        q = try_density_point(T, mid / scale, x, model)
        q === nothing && return nothing
        q.slope == 0.0 && return mid
        if signbit(q.slope) == signbit(sl)
            lo = mid
            sl = q.slope
        else
            hi = mid
        end
        hi - lo <= 2.0e-14 && break
    end
    return 0.5 * lo + 0.5 * hi
end

function scan_density(T, x, model; pressure_hint=0.0)
    scale = eta_scale(T, x, model)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-14), log(0.02); length=97)))
    append!(grid, collect(range(0.02, ETA_LIMIT; length=513))[2:end])
    hint = scale * (pressure_hint / (R * T))
    if isfinite(hint) && 0.0 < hint < ETA_LIMIT
        push!(grid, hint)
    end
    sort!(unique!(grid))
    nodes = Tuple{Float64,Any}[]
    for e in grid
        push!(nodes, (e, try_density_point(T, e / scale, x, model)))
    end
    extra = Tuple{Float64,Any}[]
    for i in 2:(length(nodes) - 1)
        left, mid, right = nodes[i - 1][2], nodes[i][2], nodes[i + 1][2]
        if left === nothing || mid === nothing || right === nothing
            continue
        end
        sense = 0.0
        if mid.slope < left.slope && mid.slope < right.slope
            sense = 1.0
        elseif mid.slope > left.slope && mid.slope > right.slope
            sense = -1.0
        end
        if sense != 0.0
            push!(extra, extremum_node(T, x, model, scale,
                                      nodes[i - 1][1], nodes[i + 1][1], sense))
        end
    end
    append!(nodes, extra)
    sort!(nodes; by=first)
    cuts = Float64[0.0, ETA_LIMIT]
    for i in 1:(length(nodes) - 1)
        ea, pa = nodes[i]
        eb, pb = nodes[i + 1]
        (pa === nothing || pb === nothing) && continue
        pa.slope == 0.0 && push!(cuts, ea)
        pb.slope == 0.0 && push!(cuts, eb)
        if signbit(pa.slope) != signbit(pb.slope)
            e = stationary_eta(T, x, model, scale, ea, eb, pa.slope)
            e !== nothing && push!(cuts, e)
        end
    end
    sort!(cuts)
    cleaned = Float64[]
    for e in cuts
        if isempty(cleaned) || e - cleaned[end] > 2.0e-12
            push!(cleaned, e)
        end
    end
    cleaned[end] = ETA_LIMIT
    return scale, cleaned
end

function pressure_close(q, P, T)
    rounding = 64.0 * eps(Float64) * R * T * q.rho * (1.0 + abs(q.Z))
    return abs(q.P - P) <= max(2.0e-11 * P, rounding)
end

function refine_pressure(T, P, x, model, scale, lo, hi)
    a = try_density_point(T, lo / scale, x, model)
    b = try_density_point(T, hi / scale, x, model)
    (a === nothing || b === nothing) && return nothing
    pressure_close(a, P, T) && return a
    pressure_close(b, P, T) && return b
    flo, fhi = a.P - P, b.P - P
    signbit(flo) != signbit(fhi) || return nothing
    e = scale * (P / (R * T))
    if !isfinite(e) || !(lo < e < hi)
        e = 0.5 * lo + 0.5 * hi
    end
    q = a
    for _ in 1:110
        q = try_density_point(T, e / scale, x, model)
        q === nothing && return nothing
        pressure_close(q, P, T) && return q
        f = q.P - P
        if signbit(f) == signbit(flo)
            lo, flo = e, f
        else
            hi, fhi = e, f
        end
        derivative = q.dpdrho / scale
        next = derivative == 0.0 ? NaN : e - f / derivative
        if !isfinite(next) || !(lo < next < hi)
            next = 0.5 * lo + 0.5 * hi
        end
        next == e && break
        e = next
    end
    candidates = Any[q,
        try_density_point(T, lo / scale, x, model),
        try_density_point(T, hi / scale, x, model)]
    best = nothing
    for p in candidates
        p === nothing && continue
        if best === nothing || abs(p.P - P) < abs(best.P - P)
            best = p
        end
    end
    return best !== nothing && pressure_close(best, P, T) ? best : nothing
end

function density_roots(T, P, x, model)
    scale, cuts = scan_density(T, x, model; pressure_hint=P)
    roots = NamedTuple[]
    for j in 1:(length(cuts) - 1)
        q = refine_pressure(T, P, x, model, scale, cuts[j], cuts[j + 1])
        if q !== nothing && q.rho > 0.0 && q.slope > 0.0
            push!(roots, q)
        end
    end
    sort!(roots; by=q -> q.rho)
    cleaned = NamedTuple[]
    for q in roots
        if isempty(cleaned) ||
           abs(q.rho - cleaned[end].rho) >
           1.0e-8 * max(q.rho, cleaned[end].rho)
            push!(cleaned, q)
        elseif abs(q.P - P) < abs(cleaned[end].P - P)
            cleaned[end] = q
        end
    end
    return cleaned
end

# Pure saturation is a scalar Gibbs-equality solve bounded by spinodals.
function pure_pair(T, P, model, scale, emax, emin, upper)
    x = [1.0]
    v = refine_pressure(T, P, x, model, scale, 0.0, emax)
    l = refine_pressure(T, P, x, model, scale, emin, upper)
    (v === nothing || l === nothing) && return nothing
    v.slope > 0.0 && l.slope > 0.0 && l.rho > v.rho ||
        return nothing
    zv = P / (R * T * v.rho)
    zl = P / (R * T * l.rho)
    gv = v.a + zv - 1.0 - log(zv)
    gl = l.a + zl - 1.0 - log(zl)
    all(isfinite, (zv, zl, gv, gl)) || return nothing
    return (P=P, l=l, v=v, zl=zl, zv=zv, diff=gl - gv)
end

function pure_saturation(T, model)
    x = [1.0]
    scale, cuts = scan_density(T, x, model)
    length(cuts) >= 4 || return nothing
    emax, emin, upper = cuts[2], cuts[3], cuts[4]
    qm = try_density_point(T, emax / scale, x, model)
    qn = try_density_point(T, emin / scale, x, model)
    (qm === nothing || qn === nothing) && return nothing
    pmax, pmin = qm.P, qn.P
    pmax > 0.0 && pmax > pmin || return nothing
    margin = 1.0e-8 * (pmax - pmin)
    hi = pmax - margin
    lo = pmin > 0.0 ? pmin + margin : pmax * 1.0e-14
    0.0 < lo < hi || return nothing
    low = pure_pair(T, lo, model, scale, emax, emin, upper)
    high = pure_pair(T, hi, model, scale, emax, emin, upper)
    (low === nothing || high === nothing) && return nothing

    if pmin <= 0.0
        for _ in 1:12
            low.diff > 0.0 && break
            lo *= 1.0e-12
            lo > 0.0 || return nothing
            low = pure_pair(T, lo, model, scale, emax, emin, upper)
            low === nothing && return nothing
        end
    end
    low.diff > 0.0 && high.diff < 0.0 || return nothing
    ulo, uhi = log(lo), log(hi)
    u = 0.5 * ulo + 0.5 * uhi
    pair = low
    for _ in 1:90
        pair = pure_pair(T, exp(u), model, scale, emax, emin, upper)
        pair === nothing && return nothing
        if abs(pair.diff) < 5.0e-10
            if pair.l.rho > pair.v.rho * (1.0 + 1.0e-3)
                return pair
            end
            return nothing
        end
        if pair.diff > 0.0
            ulo = u
        else
            uhi = u
        end
        derivative = pair.zl - pair.zv
        unew = derivative == 0.0 ? NaN : u - pair.diff / derivative
        if !isfinite(unew) || !(ulo < unew < uhi)
            unew = 0.5 * ulo + 0.5 * uhi
        end
        unew == u && break
        u = unew
    end
    return nothing
end

bubble_failure(n, message) =
    (P_Pa=NaN, y_vapor=fill(NaN, n), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, message=message)

function log1pexp(v)
    return v > 0.0 ? v + log1p(exp(-v)) : log1p(exp(v))
end

function vapor_pair(v)
    logs = [-log1pexp(-v), -log1pexp(v)]
    y = exp.(logs)
    all(q -> isfinite(q) && q > 0.0, y) || return nothing
    # Both entries are computed independently, retaining a very small trace
    # fraction even when the major fraction rounds to exactly one.
    y ./= sum(y)
    return y, logs
end

# Unknowns are log(rho_liquid), log(rho_vapor), and log(y1/y2).
# Equality of ideal plus residual chemical potentials avoids log(Z) at
# intermediate Newton iterates that have negative pressure.
function bubble_trial(T, x, model, z)
    all(isfinite, z) || return nothing
    vp = vapor_pair(z[3])
    vp === nothing && return nothing
    y, logy = vp
    rl, rv = exp(z[1]), exp(z[2])
    isfinite(rl) && isfinite(rv) && rl > 0.0 && rv > 0.0 ||
        return nothing
    el = eta_scale(T, x, model) * rl
    ev = eta_scale(T, y, model) * rv
    0.0 < ev < el < ETA_MAX && el - ev > 1.0e-7 ||
        return nothing
    l = phase_point(T, rl, x, model)
    v = phase_point(T, rv, y, model)
    den = rl + rv
    f = zeros(3)
    f[1] = (rl * l.Z - rv * v.Z) / den
    for i in 1:2
        f[i + 1] = log(x[i]) + z[1] + l.mu[i] -
                   logy[i] - z[2] - v.mu[i]
    end
    dy = y[1] * y[2]
    J = zeros(3, 3)
    J[1, 1] = (rl * l.slope - f[1] * rl) / den
    J[1, 2] = (-rv * v.slope - f[1] * rv) / den
    J[1, 3] = -(v.px_RT[1] - v.px_RT[2]) * dy / den
    for i in 1:2
        J[i + 1, 1] = 1.0 + l.muu[i]
        J[i + 1, 2] = -1.0 - v.muu[i]
    end
    J[2, 3] = -y[2] - (v.mux[1, 1] - v.mux[1, 2]) * dy
    J[3, 3] = y[1] - (v.mux[2, 1] - v.mux[2, 2]) * dy
    all(isfinite, f) && all(isfinite, J) || return nothing
    return (f=f, J=J, l=l, v=v, y=y, z=copy(z))
end

function try_bubble_trial(T, x, model, z)
    try
        return bubble_trial(T, x, model, z)
    catch err
        if err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function bubble_resolved(q, T, x)
    q.l.P > 0.0 && q.v.P > 0.0 &&
        q.l.slope > 0.0 && q.v.slope > 0.0 || return false
    separation = max(abs(q.z[1] - q.z[2]), maximum(abs.(x .- q.y)))
    separation > 1.0e-3 || return false
    maximum(abs.(q.f[2:3])) < 5.0e-10 || return false
    rounding = 128.0 * eps(Float64) * R * T * max(q.l.rho, q.v.rho)
    ptol = max(2.0e-9 * max(q.l.P, q.v.P), rounding)
    return abs(q.l.P - q.v.P) <= ptol
end

function newton_bubble(T, x, model, start)
    z = copy(start)
    q = try_bubble_trial(T, x, model, z)
    q === nothing && return nothing
    for _ in 1:85
        bubble_resolved(q, T, x) && return q
        merit = sum(abs2, q.f)
        accepted = false
        for regularization in (0.0, 1.0e-8, 1.0e-5, 1.0e-2)
            step = try
                if regularization == 0.0
                    -(q.J \ q.f)
                else
                    -((transpose(q.J) * q.J + regularization * I) \
                      (transpose(q.J) * q.f))
                end
            catch err
                if err isa SingularException || err isa PosDefException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            cap = max(1.0, abs(step[1]), abs(step[2]), abs(step[3]) / 2.0)
            step ./= cap
            alpha = 1.0
            for _ in 1:24
                zz = z + alpha * step
                qq = try_bubble_trial(T, x, model, zz)
                if qq !== nothing &&
                   sum(abs2, qq.f) < merit * (1.0 - 1.0e-4 * alpha)
                    z, q = zz, qq
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return bubble_resolved(q, T, x) ? q : nothing
end

function branch_matches(T, P, x, y, model, rl, rv)
    lr = density_roots(T, P, x, model)
    vr = density_roots(T, P, y, model)
    isempty(lr) || isempty(vr) ? false :
        abs(log(lr[end].rho) - log(rl)) < 2.0e-6 &&
        abs(log(vr[1].rho) - log(rv)) < 2.0e-6
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point. Pure inputs and binary compositions with a
zero entry are handled by a pure saturation solve. Returns converged=false
when no verified, distinct vapor/liquid solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model, masses =
        validate_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                        masses=molar_mass_g_mol)
    n = length(x)
    active = findall(q -> q > 0.0, x)
    if length(active) == 1
        i = active[1]
        pure = pure_saturation(T, single_model(model, i))
        pure === nothing &&
            return bubble_failure(n, "No distinct pure saturation solution found")
        if !branch_matches(T, pure.P, x, x, model,
                           pure.l.rho, pure.v.rho)
            return bubble_failure(n, "Pure saturation branch verification failed")
        end
        return (P_Pa=pure.P, y_vapor=copy(x),
                rho_liquid_mol_m3=pure.l.rho,
                rho_vapor_mol_m3=pure.v.rho, converged=true,
                equilibrium_residual=abs(pure.diff))
    end

    starts = Vector{Float64}[]
    # Pure saturation values are computed from the EOS, not from a database.
    # They provide an initial guess only; mixture equilibrium is still solved.
    sat1 = pure_saturation(T, single_model(model, 1))
    sat2 = pure_saturation(T, single_model(model, 2))
    if sat1 !== nothing && sat2 !== nothing
        P0 = x[1] * sat1.P + x[2] * sat2.P
        v0 = log(x[1]) + log(sat1.P) - log(x[2]) - log(sat2.P)
        vp = vapor_pair(v0)
        if vp !== nothing && isfinite(P0) && P0 > 0.0
            y0 = vp[1]
            lr = density_roots(T, P0, x, model)
            vr = density_roots(T, P0, y0, model)
            if !isempty(lr) && !isempty(vr)
                push!(starts, [log(lr[end].rho), log(vr[1].rho), v0])
            end
        end
    end

    liquid_scale = eta_scale(T, x, model)
    base_v = log(x[1]) - log(x[2])
    generic = Tuple{Float64,Vector{Float64}}[]
    for offset in (0.0, -4.0, 4.0, -8.0, 8.0)
        v0 = base_v + offset
        vp = vapor_pair(v0)
        vp === nothing && continue
        y0 = vp[1]
        vapor_scale = eta_scale(T, y0, model)
        for el in (0.38, 0.48, 0.28, 0.58, 0.18, 0.66),
            ev in (0.01, 0.001, 0.05, 0.00001, 0.12)
            z = [log(el / liquid_scale), log(ev / vapor_scale), v0]
            q = try_bubble_trial(T, x, model, z)
            q === nothing && continue
            push!(generic, (sum(abs2, q.f), z))
        end
    end
    sort!(generic; by=first)
    append!(starts, [q[2] for q in generic])

    seen = Vector{Float64}[]
    for start in starts
        q = newton_bubble(T, x, model, start)
        q === nothing && continue
        P = 0.5 * q.l.P + 0.5 * q.v.P
        fingerprint = [log(P), q.z[3], q.z[1], q.z[2]]
        any(s -> maximum(abs.(s .- fingerprint)) < 1.0e-5, seen) && continue
        push!(seen, fingerprint)
        if branch_matches(T, P, x, q.y, model, q.l.rho, q.v.rho)
            y = q.y ./ sum(q.y)
            return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=q.l.rho,
                    rho_vapor_mol_m3=q.v.rho, converged=true,
                    rho_liquid_kg_m3=q.l.rho * dot(x, masses) / 1000.0,
                    rho_vapor_kg_m3=q.v.rho * dot(y, masses) / 1000.0,
                    equilibrium_residual=maximum(abs.(q.f)))
        end
    end
    return bubble_failure(n, "No verified binary bubble solution found")
end