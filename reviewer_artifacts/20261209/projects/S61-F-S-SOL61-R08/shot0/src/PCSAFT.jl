module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1e-10)

# Gross and Sadowski (2001), Table 1. Index 1 corresponds to power zero.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

# Independent forward differentiation directions, with their diagonal
# second derivatives. Cross derivatives are unnecessary for this API.
struct Jet{N} <: Real
    v::Float64
    d::NTuple{N,Float64}
    dd::NTuple{N,Float64}
end

function _constant(v, ::Val{N}) where {N}
    z = ntuple(i -> 0.0, N)
    return Jet{N}(Float64(v), z, z)
end

function _seed(v, ::Val{N}, k) where {N}
    return Jet{N}(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, N),
                  ntuple(i -> 0.0, N))
end

function _unary(a::Jet{N}, v, f1, f2) where {N}
    return Jet{N}(Float64(v),
                  ntuple(i -> f1 * a.d[i], N),
                  ntuple(i -> f1 * a.dd[i] + f2 * a.d[i]^2, N))
end

Base.zero(a::Jet{N}) where {N} = _constant(0.0, Val(N))
Base.one(a::Jet{N}) where {N} = _constant(1.0, Val(N))

function Base.:+(a::Jet{N}, b::Jet{N}) where {N}
    return Jet{N}(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], N),
                  ntuple(i -> a.dd[i] + b.dd[i], N))
end
Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v + Float64(b), a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a

function Base.:-(a::Jet{N}) where {N}
    return Jet{N}(-a.v, ntuple(i -> -a.d[i], N),
                  ntuple(i -> -a.dd[i], N))
end
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = (-b) + a

function Base.:*(a::Jet{N}, b::Jet{N}) where {N}
    return Jet{N}(a.v * b.v,
        ntuple(i -> a.d[i] * b.v + a.v * b.d[i], N),
        ntuple(i -> a.dd[i] * b.v + 2.0 * a.d[i] * b.d[i] +
                    a.v * b.dd[i], N))
end
function Base.:*(a::Jet{N}, b::Real) where {N}
    c = Float64(b)
    return Jet{N}(a.v * c, ntuple(i -> a.d[i] * c, N),
                  ntuple(i -> a.dd[i] * c, N))
end
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    u = 1.0 / a.v
    return _unary(a, u, -u^2, 2.0 * u^3)
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * (1.0 / Float64(b))
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    return _unary(a, a.v^n, n * a.v^(n - 1),
                  n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::Jet)
    u = exp(a.v)
    return _unary(a, u, u, u)
end
Base.log(a::Jet) = _unary(a, log(a.v), 1.0 / a.v, -1.0 / a.v^2)
function Base.log1p(a::Jet)
    u = 1.0 / (1.0 + a.v)
    return _unary(a, log1p(a.v), u, -u^2)
end
function Base.sqrt(a::Jet)
    u = sqrt(a.v)
    return _unary(a, u, 0.5 / u, -0.25 / (a.v * u))
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    t = Float64(v)
    isfinite(t) && t > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return t
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = [Float64(t) for t in v]
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _validate(T, x, m, sigma, epsilon, kij; mass=nothing)
    t = _positive(T, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (a, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(a) == n || throw(ArgumentError("$name has incorrect length"))
        all(v -> v > 0.0, a) ||
            throw(ArgumentError("$name must contain positive values"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = (kk + transpose(kk)) / 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    ww = nothing
    if mass !== nothing
        ww = _vector(mass, "molar_mass_g_mol")
        length(ww) == n ||
            throw(ArgumentError("molar_mass_g_mol has incorrect length"))
        all(v -> v > 0.0, ww) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return (T=t, x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk, mass=ww)
end

function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    s3 = [(0.5 * (sigma[i] + sigma[j]))^3 for i in 1:n, j in 1:n]
    ep = [sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
          for i in 1:n, j in 1:n]
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    c = (pi / 6.0) * NUMBER_DENSITY_FACTOR *
        sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    isfinite(c) && c > 0.0 ||
        throw(DomainError(c, "parameters exceed the numeric packing-density range"))
    return (T=T, x=copy(x), m=m, sigma=sigma, epsilon=epsilon,
            kij=kij, pair_s3=s3, pair_e=ep, c=c)
end

_context(p) = _context(p.T, p.x, p.m, p.sigma, p.epsilon, p.kij)

# Dimensionless residual molar Helmholtz energy Ares/(R*T).
# rho is mol/m^3; rn is molecular number density in angstrom^-3.
function _ares(T, rho, x, ctx)
    n = length(x)
    rn = rho * NUMBER_DENSITY_FACTOR
    d = [ctx.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * ctx.epsilon[i] / T)) for i in 1:n]
    q = [sum(x[i] * ctx.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mbar = q[1]
    eta = (pi / 6.0) * rn * q[4]
    zeta2 = (pi / 6.0) * rn * q[3]
    u = 1.0 - eta

    # A.6 expressed with density-independent moment ratios. This is
    # algebraically equivalent, but well conditioned at rho = 0.
    r1 = q[2] * q[3] / (q[1] * q[4])
    r2 = q[3]^3 / (q[1] * q[4]^2)
    ahs = 3.0 * r1 * eta / u + r2 * eta / u^2 +
          (r2 - 1.0) * log1p(-eta)
    ahc = mbar * ahs
    for i in 1:n
        h = 0.5 * d[i]
        gm1 = eta / u + h * 3.0 * zeta2 / u^2 +
              h^2 * 2.0 * zeta2^2 / u^3
        ahc -= x[i] * (ctx.m[i] - 1.0) * log1p(gm1)
    end

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    i1 = zero(eta + mbar)
    i2 = zero(eta + mbar)
    for j in 7:-1:1
        a = A0[j] + f1 * A1[j] + f2 * A2[j]
        b = B0[j] + f1 * B1[j] + f2 * B2[j]
        i1 = i1 * eta + a
        i2 = i2 * eta + b
    end
    c1 = 1.0 / (1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u * (2.0 - eta))^2)
    e1 = zero(T + rho + x[1])
    e2 = zero(T + rho + x[1])
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * ctx.m[i] * ctx.m[j] * ctx.pair_s3[i, j]
        e = ctx.pair_e[i, j] / T
        e1 += w * e
        e2 += w * e^2
    end
    adisp = -2.0 * pi * rn * i1 * e1 -
             pi * rn * mbar * c1 * i2 * e2
    return ahc + adisp
end

function _pinfo(ctx, rho)
    a = _ares(ctx.T, _seed(rho, Val(1), 1), ctx.x, ctx)
    z = 1.0 + rho * a.d[1]
    p = rho * R * ctx.T * z
    dp = R * ctx.T * (1.0 + 2.0 * rho * a.d[1] + rho^2 * a.dd[1])
    return (P=p, Z=z, dp=dp, a=a.v)
end

function _eta_info(ctx, eta)
    p = _pinfo(ctx, eta / ctx.c)
    return (P=p.P, slope=p.dp / ctx.c)
end

function _thermo(ctx, rho)
    n = length(ctx.x)
    v = Val(n + 2)
    t = _seed(ctx.T, v, 1)
    r = _seed(rho, v, 2)
    xx = [_seed(ctx.x[i], v, i + 2) for i in 1:n]
    a = _ares(t, r, xx, ctx)
    z = 1.0 + rho * a.d[2]
    if !(isfinite(a.v) && isfinite(z) && z > 0.0 && all(isfinite, a.d))
        return nothing
    end
    weighted = sum(ctx.x[i] * a.d[i + 2] for i in 1:n)
    lp = [a.v + z - 1.0 + a.d[i + 2] - weighted - log(z) for i in 1:n]
    all(isfinite, lp) || return nothing
    return (a=a.v, aT=a.d[1], Z=z, lnphi=lp)
end

function _bisect_slope(ctx, lo, hi)
    sl = _eta_info(ctx, lo).slope
    for iter in 1:65
        mid = 0.5 * (lo + hi)
        sm = _eta_info(ctx, mid).slope
        isfinite(sm) || return nothing
        if sm == 0.0 || hi - lo < 1e-13
            return mid
        end
        if (sl < 0.0) == (sm < 0.0)
            lo = mid
            sl = sm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Find pressure extrema, then construct monotonic pressure intervals.
function _landscape(ctx)
    grid = sort!(unique(vcat(
        collect(range(0.0, stop=ETA_MAX, length=513)),
        exp.(collect(range(log(1e-12), stop=log(0.06), length=81))))))
    extrema = Float64[]
    oldeta = grid[1]
    old = _eta_info(ctx, oldeta)
    isfinite(old.P) && isfinite(old.slope) || return nothing
    for eta in grid[2:end]
        cur = _eta_info(ctx, eta)
        isfinite(cur.P) && isfinite(cur.slope) || return nothing
        if old.slope == 0.0 && oldeta > 0.0
            push!(extrema, oldeta)
        elseif (old.slope < 0.0) != (cur.slope < 0.0)
            root = _bisect_slope(ctx, oldeta, eta)
            root === nothing && return nothing
            push!(extrema, root)
        end
        oldeta = eta
        old = cur
    end
    sort!(extrema)
    clean = Float64[]
    for e in extrema
        if 0.0 < e < ETA_MAX &&
           (isempty(clean) || abs(e - clean[end]) > 1e-11)
            push!(clean, e)
        end
    end
    nodes = vcat(0.0, clean, ETA_MAX)
    pressures = [_eta_info(ctx, e).P for e in nodes]
    rising = [_eta_info(ctx, 0.5 * (nodes[i] + nodes[i + 1])).slope > 0.0
              for i in 1:(length(nodes) - 1)]
    return (nodes=nodes, pressures=pressures, rising=rising)
end

function _root_interval(ctx, target, lo, hi, plo, phi)
    tol = 1e-10 * target
    flo = plo - target
    fhi = phi - target
    abs(flo) <= tol && return lo
    abs(fhi) <= tol && return hi
    flo <= 0.0 && fhi >= 0.0 || return nothing
    guess = target * ctx.c / (R * ctx.T)
    eta = lo < guess < hi ? guess : 0.5 * (lo + hi)
    for iter in 1:120
        cur = _eta_info(ctx, eta)
        isfinite(cur.P) && isfinite(cur.slope) || return nothing
        f = cur.P - target
        abs(f) <= tol && return eta
        if f < 0.0
            lo = eta
        else
            hi = eta
        end
        trial = cur.slope > 0.0 ? eta - f / cur.slope : NaN
        width = hi - lo
        if isfinite(trial) && lo + 0.05 * width < trial < hi - 0.05 * width
            eta = trial
        else
            eta = 0.5 * (lo + hi)
        end
        if eta == lo || eta == hi
            break
        end
    end
    candidates = (lo, hi, eta)
    best = candidates[1]
    err = Inf
    for e in candidates
        pe = _eta_info(ctx, e).P
        if isfinite(pe) && abs(pe - target) < err
            best = e
            err = abs(pe - target)
        end
    end
    return err <= 1e-8 * target ? best : nothing
end

function _roots(ctx, target, land)
    land === nothing && return Float64[]
    roots = Float64[]
    for i in eachindex(land.rising)
        land.rising[i] || continue
        lo, hi = land.nodes[i], land.nodes[i + 1]
        plo, phi = land.pressures[i], land.pressures[i + 1]
        tol = 1e-10 * target
        if target >= plo - tol && target <= phi + tol
            e = _root_interval(ctx, target, lo, hi, plo, phi)
            if e !== nothing && e > 0.0
                info = _eta_info(ctx, e)
                if info.slope >= -1e-10 * R * ctx.T / ctx.c &&
                   abs(info.P - target) <= 1e-8 * target
                    push!(roots, e)
                end
            end
        end
    end
    sort!(roots)
    clean = Float64[]
    for e in roots
        if isempty(clean) ||
           abs(e - clean[end]) > 1e-9 * max(e, clean[end], 1e-12)
            push!(clean, e)
        end
    end
    return clean
end

# Continue a mechanically stable branch when the preceding density is known.
function _hint_root(ctx, target, hint)
    hint === nothing && return nothing
    eta = clamp(Float64(hint), 1e-15, ETA_MAX - 1e-12)
    for iter in 1:45
        cur = _eta_info(ctx, eta)
        isfinite(cur.P) && isfinite(cur.slope) && cur.slope > 0.0 ||
            return nothing
        f = cur.P - target
        abs(f) <= 1e-10 * target && return eta
        step = clamp(-f / cur.slope, -0.04, 0.04)
        accepted = false
        for ls in 1:18
            trial = eta + step
            if 0.0 < trial < ETA_MAX
                nxt = _eta_info(ctx, trial)
                if isfinite(nxt.P) && isfinite(nxt.slope) &&
                   nxt.slope > 0.0 && abs(nxt.P - target) < abs(f)
                    eta = trial
                    accepted = true
                    break
                end
            end
            step *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
            Gres_J_mol=NaN, lnphi=fill(NaN, n), converged=false,
            message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at an imposed molar density. All units
are SI except sigma_A (angstrom). The zero-density limit is supported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    ctx = _context(p)
    eta = rho * ctx.c
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical model domain"))
    q = _pinfo(ctx, rho)
    ok = isfinite(q.P) && isfinite(q.Z) && isfinite(q.a) && isfinite(q.dp)
    return (P_Pa=q.P, Z=q.Z, Ares_J_mol=R * p.T * q.a,
            dP_drho_Pa_m3_mol=q.dp, eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/
highest mechanically stable density root. Stable minimizes molar Gibbs
energy among these roots at the specified composition.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal-gas reference
of the supplied public data. Sres_PT_J_mol_K uses the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _validate(T_K, x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    pressure = _positive(P_Pa, "P_Pa")
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ctx = _context(p)
    roots = _roots(ctx, pressure, _landscape(ctx))
    isempty(roots) &&
        return _failed_state(length(p.x), "No mechanically stable density root found")
    eta = ph == "vapor" ? roots[1] : roots[end]
    if ph == "stable"
        bestg = Inf
        found = false
        for e in roots
            t = _thermo(ctx, e / ctx.c)
            t === nothing && continue
            g = t.a + t.Z - 1.0 - log(t.Z)
            if g < bestg
                bestg = g
                eta = e
                found = true
            end
        end
        found || return _failed_state(length(p.x), "Nonfinite thermodynamic derivatives")
    end
    rho = eta / ctx.c
    t = _thermo(ctx, rho)
    t === nothing &&
        return _failed_state(length(p.x), "Nonfinite thermodynamic derivatives")
    a = R * p.T * t.a
    h = R * p.T * (-p.T * t.aT + t.Z - 1.0)
    sv = -R * (t.a + p.T * t.aT)
    sp = sv + R * log(t.Z)
    g = R * p.T * (t.a + t.Z - 1.0 - log(t.Z))
    return (rho_mol_m3=rho,
            rho_kg_m3=rho * sum(p.x .* p.mass) / 1000.0,
            Z=t.Z, Ares_J_mol=a, Hres_J_mol=h, Sres_J_mol_K=sv,
            Sres_PT_J_mol_K=sp, Gres_J_mol=g, lnphi=t.lnphi,
            eta=eta, density_roots_mol_m3=roots ./ ctx.c,
            converged=true, message="Converged")
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _pure_trial(ctx, land, pressure)
    roots = _roots(ctx, pressure, land)
    length(roots) >= 2 || return nothing
    v, l = roots[1], roots[end]
    l - v > 1e-7 || return nothing
    tv = _thermo(ctx, v / ctx.c)
    tl = _thermo(ctx, l / ctx.c)
    (tv === nothing || tl === nothing) && return nothing
    return (f=tl.lnphi[1] - tv.lnphi[1], etaL=l, etaV=v,
            lnphiL=tl.lnphi, lnphiV=tv.lnphi)
end

# Pure-fluid coexistence provides endpoint results and parameterized seeds.
function _pure_saturation(ctx)
    land = _landscape(ctx)
    land === nothing && return nothing
    length(land.nodes) >= 4 || return nothing
    ps = land.pressures[2:(end - 1)]
    pmax = maximum(ps)
    isfinite(pmax) && pmax > 0.0 || return nothing
    pmin = minimum(ps)
    low = pmin > 0.0 ? pmin * (1.0 + 1e-9) :
          max(pmax * 1e-90, floatmin(Float64) * 1e6)
    high = pmax * (1.0 - 1e-9)
    0.0 < low < high || return nothing
    pressures = sort!(unique(vcat(
        exp.(collect(range(log(low), stop=log(high), length=181))),
        collect(range(low, stop=high, length=61)))))
    old = nothing
    oldp = NaN
    for pressure in pressures
        cur = _pure_trial(ctx, land, pressure)
        if cur === nothing
            old = nothing
            continue
        end
        if abs(cur.f) < 1e-9
            return (P=pressure, etaL=cur.etaL, etaV=cur.etaV,
                    rhoL=cur.etaL / ctx.c, rhoV=cur.etaV / ctx.c)
        end
        if old !== nothing && (old.f < 0.0) != (cur.f < 0.0)
            lo, hi = log(oldp), log(pressure)
            flo = old.f
            for iter in 1:90
                mid = 0.5 * (lo + hi)
                pp = exp(mid)
                trial = _pure_trial(ctx, land, pp)
                trial === nothing && return nothing
                if abs(trial.f) < 1e-9
                    return (P=pp, etaL=trial.etaL, etaV=trial.etaV,
                            rhoL=trial.etaL / ctx.c, rhoV=trial.etaV / ctx.c)
                end
                if (flo < 0.0) == (trial.f < 0.0)
                    lo = mid
                    flo = trial.f
                else
                    hi = mid
                end
            end
            pp = exp(0.5 * (lo + hi))
            trial = _pure_trial(ctx, land, pp)
            if trial !== nothing && abs(trial.f) < 1e-7
                return (P=pp, etaL=trial.etaL, etaV=trial.etaV,
                        rhoL=trial.etaL / ctx.c, rhoV=trial.etaV / ctx.c)
            end
            return nothing
        end
        old = cur
        oldp = pressure
    end
    return nothing
end

function _logistic(w)
    if w >= 0.0
        q = exp(-w)
        return [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(w)
        return [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

function _logsum2(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _bubble_eval(ctxL, landL, u, w, hintV; force_vapor=false)
    isfinite(u) && isfinite(w) && -700.0 < u < 700.0 || return nothing
    pressure = exp(u)
    rootsL = _roots(ctxL, pressure, landL)
    isempty(rootsL) && return nothing
    etaL = rootsL[end]
    y = _logistic(clamp(w, -650.0, 650.0))
    ctxV = _context(ctxL.T, y, ctxL.m, ctxL.sigma, ctxL.epsilon, ctxL.kij)
    etaV = force_vapor ? nothing : _hint_root(ctxV, pressure, hintV)
    if etaV === nothing
        rootsV = _roots(ctxV, pressure, _landscape(ctxV))
        isempty(rootsV) && return nothing
        etaV = rootsV[1]
    end
    rhoL, rhoV = etaL / ctxL.c, etaV / ctxV.c
    tl = _thermo(ctxL, rhoL)
    tv = _thermo(ctxV, rhoV)
    (tl === nothing || tv === nothing) && return nothing
    residual = [log(ctxL.x[i]) + tl.lnphi[i] - log(y[i]) - tv.lnphi[i]
                for i in 1:2]
    all(isfinite, residual) || return nothing
    return (P=pressure, y=y, etaL=etaL, etaV=etaV, rhoL=rhoL, rhoV=rhoV,
            lpL=tl.lnphi, lpV=tv.lnphi, residual=residual)
end

function _separated(e, ctxL)
    e.etaL - e.etaV > 1e-7 || return false
    samecomposition = maximum(abs.(e.y .- ctxL.x)) < 1e-6
    samedensity = abs(e.rhoL - e.rhoV) <
                  1e-3 * max(e.rhoL, e.rhoV)
    return !(samecomposition && samedensity)
end

function _finish_bubble(ctxL, landL, u, w, iteration)
    # Re-enumerate the vapor roots: continuation must not silently choose
    # another dense root during the iterative solve.
    e = _bubble_eval(ctxL, landL, u, w, nothing; force_vapor=true)
    e === nothing && return nothing
    _separated(e, ctxL) || return nothing
    err = maximum(abs.(e.residual))
    err < 1e-7 || return nothing
    return (P_Pa=e.P, y_vapor=e.y,
            rho_liquid_mol_m3=e.rhoL, rho_vapor_mol_m3=e.rhoV,
            lnphi_liquid=e.lpL, lnphi_vapor=e.lpV,
            fugacity_log_residual=err, iterations=iteration,
            converged=true, message="Converged")
end

function _attempt_bubble(ctxL, landL, pressure)
    roots = _roots(ctxL, pressure, landL)
    isempty(roots) && return nothing
    tl = _thermo(ctxL, roots[end] / ctxL.c)
    tl === nothing && return nothing
    logx = log.(ctxL.x)
    u = log(pressure)
    w = clamp(logx[1] + tl.lnphi[1] - logx[2] - tl.lnphi[2], -650.0, 650.0)
    hint = nothing
    best = nothing
    besterr = Inf
    bestu, bestw = u, w

    # Damped successive substitution in pressure and vapor composition.
    for iteration in 1:24
        e = _bubble_eval(ctxL, landL, u, w, hint)
        e === nothing && break
        _separated(e, ctxL) || break
        err = maximum(abs.(e.residual))
        if err < besterr
            best = e
            besterr = err
            bestu, bestw = u, w
        end
        if err < 5e-9
            done = _finish_bubble(ctxL, landL, u, w, iteration)
            done !== nothing && return done
        end
        t1 = logx[1] + e.lpL[1] - e.lpV[1]
        t2 = logx[2] + e.lpL[2] - e.lpV[2]
        u += clamp(0.65 * _logsum2(t1, t2), -1.5, 1.5)
        w += clamp(0.65 * (t1 - t2 - w), -2.0, 2.0)
        w = clamp(w, -650.0, 650.0)
        hint = e.etaV
    end
    best === nothing && return nothing
    u, w = bestu, bestw
    e = best

    # Refine the two component fugacity equations with a safeguarded Newton
    # solve. The small Jacobian concerns the equilibrium solver only; EOS
    # density, composition and temperature derivatives are forward AD.
    for iteration in 1:50
        err = maximum(abs.(e.residual))
        if err < 5e-9
            done = _finish_bubble(ctxL, landL, u, w, iteration + 24)
            done !== nothing && return done
        end
        h = 1e-4
        eu = _bubble_eval(ctxL, landL, u + h, w, e.etaV)
        ew = _bubble_eval(ctxL, landL, u, w + h, e.etaV)
        (eu === nothing || ew === nothing) && break
        j11 = (eu.residual[1] - e.residual[1]) / h
        j21 = (eu.residual[2] - e.residual[2]) / h
        j12 = (ew.residual[1] - e.residual[1]) / h
        j22 = (ew.residual[2] - e.residual[2]) / h
        det = j11 * j22 - j12 * j21
        isfinite(det) && abs(det) > 1e-12 || break
        r1, r2 = e.residual
        du = (-r1 * j22 + j12 * r2) / det
        dw = (j21 * r1 - j11 * r2) / det
        isfinite(du) && isfinite(dw) || break
        scale = max(1.0, abs(du) / 2.0, abs(dw) / 3.0)
        du /= scale
        dw /= scale
        accepted = false
        alpha = 1.0
        for ls in 1:18
            unew = u + alpha * du
            wnew = clamp(w + alpha * dw, -650.0, 650.0)
            enew = _bubble_eval(ctxL, landL, unew, wnew, e.etaV)
            if enew !== nothing && _separated(enew, ctxL) &&
               maximum(abs.(enew.residual)) < err
                u, w, e = unew, wnew, enew
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || break
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble point. Solves equality of both
component fugacities, with normalized vapor composition. Pure-composition
endpoints are handled by a pure-fluid saturation calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  mass=molar_mass_g_mol)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    if p.x[1] == 0.0 || p.x[2] == 0.0
        i = p.x[1] == 0.0 ? 2 : 1
        ctx = _context(p.T, [1.0], [p.m[i]], [p.sigma[i]],
                       [p.epsilon[i]], zeros(1, 1))
        sat = _pure_saturation(ctx)
        sat === nothing &&
            return _failed_bubble("No distinct pure-fluid coexistence found")
        return (P_Pa=sat.P, y_vapor=copy(p.x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="Converged pure-composition endpoint")
    end

    ctxL = _context(p)
    landL = _landscape(ctxL)
    landL === nothing &&
        return _failed_bubble("Nonfinite liquid pressure landscape")
    pscale = R * p.T / ctxL.c
    seeds = Float64[]
    pure = Vector{Any}(undef, 2)
    for i in 1:2
        ctx = _context(p.T, [1.0], [p.m[i]], [p.sigma[i]],
                       [p.epsilon[i]], zeros(1, 1))
        pure[i] = _pure_saturation(ctx)
    end
    if all(s -> s !== nothing, pure)
        push!(seeds, sum(p.x[i] * pure[i].P for i in 1:2))
    end
    for i in 1:2
        if pure[i] !== nothing
            push!(seeds, pure[i].P)
            push!(seeds, max(p.x[i], 0.01) * pure[i].P)
        end
    end
    for pp in landL.pressures[2:(end - 1)]
        if isfinite(pp) && pp > 0.0
            push!(seeds, 0.5 * pp)
            push!(seeds, 0.95 * pp)
        end
    end
    for f in (0.001, 0.01, 0.05, 0.2, 1.0, 1e-5, 1e-7, 2.0)
        push!(seeds, pscale * f)
    end
    used = Float64[]
    for pressure in seeds
        isfinite(pressure) && pressure > 0.0 || continue
        any(q -> abs(log(q / pressure)) < 1e-6, used) && continue
        push!(used, pressure)
        result = _attempt_bubble(ctxL, landL, pressure)
        result !== nothing && return result
    end
    return _failed_bubble(
        "No distinct vapor-liquid bubble point converged in the physical density domain")
end

end