module FrozenPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = 0.74048

# Gross and Sadowski (2001), Table 1. Index j corresponds to power j-1.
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

# A scalar forward derivative. All thermodynamic derivatives are evaluated
# through the Helmholtz expression; no external differentiation package is used.
struct D <: Number
    v::Float64
    d::Float64
end

Base.zero(::D) = D(0.0, 0.0)
Base.zero(::Type{D}) = D(0.0, 0.0)
Base.one(::D) = D(1.0, 0.0)
Base.one(::Type{D}) = D(1.0, 0.0)
Base.:+(a::D, b::D) = D(a.v + b.v, a.d + b.d)
Base.:+(a::D, b::Real) = D(a.v + b, a.d)
Base.:+(a::Real, b::D) = b + a
Base.:-(a::D) = D(-a.v, -a.d)
Base.:-(a::D, b::D) = D(a.v - b.v, a.d - b.d)
Base.:-(a::D, b::Real) = D(a.v - b, a.d)
Base.:-(a::Real, b::D) = D(a - b.v, -b.d)
Base.:*(a::D, b::D) = D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::D, b::Real) = D(a.v * b, a.d * b)
Base.:*(a::Real, b::D) = b * a
Base.:/(a::D, b::D) = D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::D, b::Real) = D(a.v / b, a.d / b)
Base.:/(a::Real, b::D) = D(a / b.v, -(a / b.v) * b.d / b.v)
Base.inv(a::D) = 1.0 / a
Base.:^(a::D, n::Integer) = n == 0 ? one(a) :
    D(a.v^n, n * a.v^(n - 1) * a.d)
Base.exp(a::D) = D(exp(a.v), exp(a.v) * a.d)
Base.log(a::D) = D(log(a.v), a.d / a.v)
Base.log1p(a::D) = D(log1p(a.v), a.d / (1.0 + a.v))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    sigma3ij::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$label must contain finite values"))
    return a
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    a = Float64(v)
    isfinite(a) && a > 0 || throw(ArgumentError("$label must be finite and positive"))
    return a
end

function _parameters(m, sigma, epsilon, kij, mass=nothing)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter lengths must agree"))
    all(>(0.0), mm) && all(>(0.0), ss) && all(>(0.0), ee) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    ww = mass === nothing ? ones(n) : _vector(mass, "molar_mass_g_mol")
    length(ww) == n && all(>(0.0), ww) ||
        throw(ArgumentError("molar masses must be positive and match the components"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            z = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = z
            kk[j, i] = z
        end
    end
    s3 = [((ss[i] + ss[j]) / 2)^3 for i in 1:n, j in 1:n]
    eij = [sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
           for i in 1:n, j in 1:n]
    all(isfinite, s3) && all(isfinite, eij) ||
        throw(ArgumentError("mixed parameters overflow Float64"))
    return Parameters(mm, ss, ee, ww, s3, eij)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n || throw(ArgumentError("composition length must match components"))
    all(>=(0.0), xx) || throw(ArgumentError("mole fractions cannot be negative"))
    s = sum(xx)
    isfinite(s) && s > 0 && abs(s - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    return xx / s
end

# eta = factor * rho_mol_m3.
function _volume_factor(T, x, p)
    s = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        s += x[i] * p.m[i] * d^3
    end
    v = (pi / 6) * NUMBER_DENSITY_FACTOR * s
    isfinite(v) && v > 0 ||
        throw(ArgumentError("parameters give an invalid packing-fraction scale"))
    return v
end

# Reduced residual Helmholtz energy and total compressibility.
# The moment-ratio form of A.6 avoids divisions by density at the ideal limit.
# This function also accepts a single forward-derivative seed in T, rho or x.
function _eos(T, rho, x, p)
    n = length(x)
    seed = T + rho + x[1]
    mb = zero(seed)
    q0 = zero(seed)
    q1 = zero(seed)
    q2 = zero(seed)
    q3 = zero(seed)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    for i in 1:n
        xm = x[i] * p.m[i]
        mb += xm
        q0 += xm
        q1 += xm * d[i]
        q2 += xm * d[i]^2
        q3 += xm * d[i]^3
    end
    rn = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6) * rn * q3
    zeta2 = (pi / 6) * rn * q2
    om = 1.0 - eta
    aa = q1 * q2 / (q0 * q3)
    bb = q2^3 / (q0 * q3^2)
    ahs = 3.0 * aa * eta / om + bb * eta / om^2 +
          (bb - 1.0) * log1p(-eta)
    zhs = eta / om + 3.0 * aa * eta / om^2 +
          bb * eta^2 * (3.0 - eta) / om^3
    ahc = mb * ahs
    zhc = mb * zhs
    for i in 1:n
        h = d[i] / 2.0
        gm1 = eta / om + 3.0 * h * zeta2 / om^2 +
              2.0 * h^2 * zeta2^2 / om^3
        rhog = eta / om^2 +
               h * (3.0 * zeta2 / om^2 + 6.0 * zeta2 * eta / om^3) +
               h^2 * (4.0 * zeta2^2 / om^3 +
                       6.0 * zeta2^2 * eta / om^4)
        w = x[i] * (p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rhog / (1.0 + gm1)
    end
    u = (mb - 1.0) / mb
    v = (mb - 2.0) / mb
    i1 = zero(seed)
    i2 = zero(seed)
    di1 = zero(seed)
    di2 = zero(seed)
    for j in 7:-1:1
        a = A0[j] + u * A1[j] + u * v * A2[j]
        b = B0[j] + u * B1[j] + u * v * B2[j]
        i1 = i1 * eta + a
        i2 = i2 * eta + b
        di1 = di1 * eta + j * a
        di2 = di2 * eta + j * b
    end
    c1 = inv(1.0 + mb * (8.0 * eta - 2.0 * eta^2) / om^4 +
             (1.0 - mb) * (20.0 * eta - 27.0 * eta^2 +
              12.0 * eta^3 - 2.0 * eta^4) / (om * (2.0 - eta))^2)
    c2 = -c1^2 * (mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
         (1.0 - mb) * (2.0 * eta^3 + 12.0 * eta^2 -
          48.0 * eta + 40.0) / (om * (2.0 - eta))^3)
    s1 = zero(seed)
    s2 = zero(seed)
    for i in 1:n, j in 1:n
        e = p.epsilonij[i, j] / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * p.sigma3ij[i, j]
        s1 += w * e
        s2 += w * e^2
    end
    adisp = -pi * rn * (2.0 * i1 * s1 + mb * c1 * i2 * s2)
    zdisp = -pi * rn * (2.0 * di1 * s1 +
             mb * (c1 * di2 + c2 * eta * i2) * s2)
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _mechanical(T, rho, x, p)
    e = _eos(T, D(rho, 1.0), x, p)
    return (rho=rho, P=R * T * rho * e.Z.v,
            slope=R * T * (e.Z.v + rho * e.Z.d),
            a=e.a.v, Z=e.Z.v)
end

# Composition derivatives are deliberately unconstrained. The final subtraction
# in A.33 imposes the mole-number thermodynamic derivative.
function _chemical(T, rho, x, p)
    e = _eos(T, rho, x, p)
    n = length(x)
    ax = zeros(n)
    for k in 1:n
        xd = [D(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        ax[k] = _eos(T, rho, xd, p).a.d
    end
    correction = sum(x .* ax)
    mu = [e.a + e.Z - 1.0 + ax[k] - correction for k in 1:n]
    return (a=e.a, Z=e.Z, mu=mu)
end

function _bisect_sign(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(ArgumentError("internal root bracket does not change sign"))
    for unused in 1:75
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm == 0.0 || hi - lo <= 2e-13
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

function _golden_minimum(f, lo, hi)
    g = (sqrt(5.0) - 1.0) / 2.0
    c = hi - g * (hi - lo)
    d = lo + g * (hi - lo)
    fc, fd = f(c), f(d)
    for unused in 1:55
        hi - lo < 2e-13 && break
        if fc < fd
            hi, d, fd = d, c, fc
            c = hi - g * (hi - lo)
            fc = f(c)
        else
            lo, c, fc = c, d, fd
            d = lo + g * (hi - lo)
            fd = f(d)
        end
    end
    return fc < fd ? c : d
end

# Partition the isotherm at spinodals. Refinement of same-sign local slope
# minima also detects narrow subcritical loops near a critical temperature.
function _isotherm(T, x, p)
    factor = _volume_factor(T, x, p)
    grid = vcat([0.0],
                exp.(range(log(1e-12), log(0.025); length=75)),
                collect(range(0.026, ETA_MAX; length=600)))
    slope(eta) = _mechanical(T, eta / factor, x, p).slope
    slopes = [slope(eta) for eta in grid]
    all(isfinite, slopes) || error("nonfinite PC-SAFT isotherm")
    spins = Float64[]
    for j in 1:(length(grid) - 1)
        if slopes[j] == 0.0 && grid[j] > 0
            push!(spins, grid[j])
        elseif signbit(slopes[j]) != signbit(slopes[j + 1])
            push!(spins, _bisect_sign(slope, grid[j], grid[j + 1]))
        end
    end
    for j in 2:(length(grid) - 1)
        a, b, c = slopes[j - 1], slopes[j], slopes[j + 1]
        if a > 0 && b > 0 && c > 0 && b < a && b < c
            z = _golden_minimum(slope, grid[j - 1], grid[j + 1])
            if slope(z) < 0
                push!(spins, _bisect_sign(slope, grid[j - 1], z))
                push!(spins, _bisect_sign(slope, z, grid[j + 1]))
            end
        elseif a < 0 && b < 0 && c < 0 && b > a && b > c
            z = _golden_minimum(t -> -slope(t), grid[j - 1], grid[j + 1])
            if slope(z) > 0
                push!(spins, _bisect_sign(slope, grid[j - 1], z))
                push!(spins, _bisect_sign(slope, z, grid[j + 1]))
            end
        end
    end
    sort!(spins)
    edges = [0.0]
    for z in spins
        if z > edges[end] + 1e-11 && z < ETA_MAX - 1e-11
            push!(edges, z)
        end
    end
    push!(edges, ETA_MAX)
    pressures = [_mechanical(T, z / factor, x, p).P for z in edges]
    return (factor=factor, edges=edges, pressures=pressures)
end

function _density_interval(T, P, x, p, factor, lower, upper)
    lo, hi = lower, upper
    eta = P / (R * T) * factor
    if !(lo < eta < hi)
        eta = (lo + hi) / 2
    end
    best = nothing
    besterror = Inf
    for unused in 1:110
        q = _mechanical(T, eta / factor, x, p)
        f = q.P - P
        if isfinite(f) && abs(f) < besterror
            best, besterror = q, abs(f)
        end
        if abs(f) <= 1e-8 + 5e-12 * P
            break
        end
        if f > 0
            hi = eta
        else
            lo = eta
        end
        proposal = eta - f * factor / q.slope
        if !isfinite(proposal) || !(lo < proposal < hi)
            proposal = (lo + hi) / 2
        end
        proposal == eta && break
        eta = proposal
    end
    if best !== nothing && best.slope > 0 && best.Z > 0 &&
       besterror <= max(1e-5, 2e-9 * P)
        return best
    end
    return nothing
end

function _density_roots(T, P, x, p, iso)
    roots = NamedTuple[]
    for j in 1:(length(iso.edges) - 1)
        pl, ph = iso.pressures[j], iso.pressures[j + 1]
        if ph > pl && pl <= P <= ph
            q = _density_interval(T, P, x, p, iso.factor,
                                  iso.edges[j], iso.edges[j + 1])
            if q !== nothing
                if isempty(roots) || abs(log(q.rho / roots[end].rho)) > 1e-9
                    push!(roots, q)
                end
            end
        end
    end
    return roots
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_TP_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, status=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at a specified molar density. Zero density is
accepted and returns the ideal-gas limit. Negative pressures are possible on
valid, metastable or unstable portions of an isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    rho * _volume_factor(T, xx, p) <= ETA_MAX ||
        throw(DomainError(rho, "packing fraction exceeds 0.74048"))
    e = _eos(T, rho, xx, p)
    pressure = R * T * rho * e.Z
    ok = isfinite(pressure) && isfinite(e.Z) && isfinite(e.a)
    return (P_Pa=pressure, Z=e.Z, Ares_J_mol=R * T * e.a,
            converged=ok, status=ok ? "ok" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable"; the latter minimizes Gibbs energy among density roots
at the supplied composition.

Sres_J_mol_K uses the fixed-(T,density) ideal reference of the supplied public
table. Sres_TP_J_mol_K additionally includes R*log(Z), as in paper Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    xx = _composition(x, length(p.m))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    which = lowercase(String(phase))
    which in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    iso = _isotherm(T, xx, p)
    roots = _density_roots(T, P, xx, p, iso)
    isempty(roots) && return _state_failure(length(xx),
        "no mechanically stable density root in the packing-fraction domain")
    index = if which == "vapor"
        1
    elseif which == "liquid"
        length(roots)
    else
        argmin([q.a + q.Z - 1.0 - log(q.Z) for q in roots])
    end
    q = roots[index]
    c = _chemical(T, q.rho, xx, p)
    aT = _eos(D(T, 1.0), q.rho, xx, p).a.d
    A = R * T * c.a
    H = R * T * (-T * aT + c.Z - 1.0)
    Sv = R * (-c.a - T * aT)
    Sp = Sv + R * log(c.Z)
    G = R * T * (c.a + c.Z - 1.0 - log(c.Z))
    lp = c.mu .- log(c.Z)
    if !all(isfinite, (A, H, Sv, Sp, G)) || !all(isfinite, lp)
        return _state_failure(length(xx), "nonfinite thermodynamic derivatives")
    end
    return (rho_mol_m3=q.rho,
            rho_mass_kg_m3=q.rho * sum(xx .* p.mass) / 1000.0,
            Z=c.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp, Gres_TP_J_mol=G,
            lnphi=lp, converged=true, status="ok", phase=which,
            density_root_count=length(roots), dP_drho=q.slope,
            pressure_residual_Pa=q.P - P)
end

# Equal-composition coexistence is exact for pure fluids. For mixtures it is
# only an initialization device for the full binary equilibrium equations.
function _coexist_sample(T, P, x, p, iso)
    roots = _density_roots(T, P, x, p, iso)
    length(roots) >= 2 || return nothing
    v, l = roots[1], roots[end]
    l.rho > v.rho * (1.0 + 1e-6) || return nothing
    gv = v.a + v.Z - 1.0 - log(v.Z)
    gl = l.a + l.Z - 1.0 - log(l.Z)
    return (f=gl - gv, P=P, rhol=l.rho, rhov=v.rho)
end

function _same_composition_coexistence(T, x, p, iso)
    length(iso.edges) >= 4 || return nothing
    low = max(0.0, iso.pressures[end - 1])
    high = iso.pressures[2]
    isfinite(high) && high > low && high > 0 || return nothing
    pad = 1e-9 * (high - low)
    plo = max(high * 1e-14, low + pad)
    phi = high - pad
    plo < phi || return nothing
    loglo, loghi = log(plo), log(phi)
    previous = nothing
    previouslog = loglo
    left = nothing
    right = nothing
    # A logarithmic scan remains useful for very low saturation pressures.
    for z in range(loglo, loghi; length=85)
        sample = _coexist_sample(T, exp(z), x, p, iso)
        sample === nothing && continue
        abs(sample.f) < 1e-11 && return sample
        if previous !== nothing && signbit(sample.f) != signbit(previous.f)
            left, right = previous, sample
            loglo, loghi = previouslog, z
            break
        end
        previous, previouslog = sample, z
    end
    left === nothing && return nothing
    best = abs(left.f) < abs(right.f) ? left : right
    for unused in 1:75
        z = (loglo + loghi) / 2
        sample = _coexist_sample(T, exp(z), x, p, iso)
        sample === nothing && return nothing
        abs(sample.f) < abs(best.f) && (best = sample)
        abs(sample.f) < 2e-11 && return sample
        if signbit(sample.f) == signbit(left.f)
            loglo, left = z, sample
        else
            loghi, right = z, sample
        end
        loghi - loglo < 2e-12 && break
    end
    return abs(best.f) < 2e-8 ? best : nothing
end

_softplus(x) = max(x, 0.0) + log1p(exp(-abs(x)))

function _vapor_composition(w)
    l1 = -_softplus(-w)
    l2 = -_softplus(w)
    return [exp(l1), exp(l2)], [l1, l2]
end

# Unknowns are log(rho_liquid), log(rho_vapor), log(y1/y2).
# Equality of ln(x_i*rho) + mu_i^res avoids log(Z) at intermediate negative
# pressures. The pressure residual is scaled by R*T*rho_vapor.
function _bubble_residual(z, T, x, logx, p, liquidfactor)
    all(isfinite, z) || return nothing
    abs(z[3]) < 700 || return nothing
    z[1] > z[2] + 1e-6 || return nothing
    z[1] < 700 && z[2] > -700 || return nothing
    rhol, rhov = exp(z[1]), exp(z[2])
    isfinite(rhol) && isfinite(rhov) && rhov > 0 || return nothing
    rhol * liquidfactor < ETA_MAX || return nothing
    y, logy = _vapor_composition(z[3])
    rhov * _volume_factor(T, y, p) < ETA_MAX || return nothing
    l = _chemical(T, rhol, x, p)
    v = _chemical(T, rhov, y, p)
    ratio = rhol / rhov
    f = [ratio * l.Z - v.Z,
         logx[1] - logy[1] + z[1] - z[2] + l.mu[1] - v.mu[1],
         logx[2] - logy[2] + z[1] - z[2] + l.mu[2] - v.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, y=y, rhol=rhol, rhov=rhov,
            Pl=R * T * rhol * l.Z, Pv=R * T * rhov * v.Z)
end

function _bubble_newton(T, x, p, initial, liquidfactor)
    z = copy(initial)
    logx = log.(x)
    for iteration in 1:110
        q = _bubble_residual(z, T, x, logx, p, liquidfactor)
        q === nothing && return nothing
        fn = norm(q.f, Inf)
        if fn < 2e-9
            return merge(q, (iterations=iteration, residual=fn))
        end
        jac = zeros(3, 3)
        for j in 1:3
            h = 2e-5
            plus, minus = copy(z), copy(z)
            plus[j] += h
            minus[j] -= h
            qp = _bubble_residual(plus, T, x, logx, p, liquidfactor)
            qm = _bubble_residual(minus, T, x, logx, p, liquidfactor)
            if qp !== nothing && qm !== nothing
                jac[:, j] = (qp.f - qm.f) / (2h)
            elseif qp !== nothing
                jac[:, j] = (qp.f - q.f) / h
            elseif qm !== nothing
                jac[:, j] = (q.f - qm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        # Row scaling does not change the Newton step, and improves the
        # regularized fallback when the pressure residual is initially large.
        scales = max.(1.0, abs.(q.f))
        js = jac ./ reshape(scales, 3, 1)
        fs = q.f ./ scales
        accepted = false
        for damping in (0.0, 1e-6, 1e-3, 0.1, 10.0)
            step = try
                if damping == 0.0
                    js \ (-fs)
                else
                    normal = transpose(js) * js
                    lam = damping * max(1.0, maximum(abs, diag(normal)))
                    (normal + lam * I) \ (-transpose(js) * fs)
                end
            catch err
                if err isa SingularException || err isa PosDefException
                    fill(NaN, 3)
                else
                    rethrow()
                end
            end
            all(isfinite, step) || continue
            largest = maximum(abs, step)
            largest > 1.8 && (step *= 1.8 / largest)
            alpha = 1.0
            for unused in 1:22
                trial = z + alpha * step
                qt = _bubble_residual(trial, T, x, logx, p, liquidfactor)
                if qt !== nothing && norm(qt.f, Inf) < fn * (1.0 - 1e-4 * alpha)
                    z = trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(q, T, x, p, liquidiso)
    q === nothing && return false
    q.Pl > 0 && q.Pv > 0 || return false
    q.rhol > q.rhov * (1.0 + 1e-4) || return false
    abs(q.Pl - q.Pv) <= max(1e-4, 2e-7 * max(q.Pl, q.Pv)) || return false
    l = _mechanical(T, q.rhol, x, p)
    v = _mechanical(T, q.rhov, q.y, p)
    l.slope > 0 && v.slope > 0 || return false
    P = (q.Pl + q.Pv) / 2
    lr = _density_roots(T, P, x, p, liquidiso)
    isempty(lr) && return false
    abs(log(lr[end].rho / q.rhol)) < 3e-5 || return false
    vaporiso = _isotherm(T, q.y, p)
    vr = _density_roots(T, P, q.y, p, vaporiso)
    isempty(vr) && return false
    return abs(log(vr[1].rho / q.rhov)) < 3e-5
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, status=message)
end

# A corresponding-states estimate used only to start the nonlinear solver.
# Every reported answer is subsequently checked using the full PC-SAFT EOS.
function _pressure_seed(T, i, p)
    tc = p.epsilon[i] * (1.28 + 0.78 * log(max(p.m[i], 0.25)))
    pc = 0.08 * R * tc /
         (NUMBER_DENSITY_FACTOR * p.m[i] * p.sigma[i]^3)
    exponent = 5.0 * (1.0 + 0.05 * (p.m[i] - 1.0)) * (1.0 - tc / T)
    return pc * exp(clamp(exponent, -40.0, 40.0))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium with specified liquid
composition. Endpoint compositions use pure-fluid saturation. Failure to find
and verify distinct phase roots returns converged=false, including above the
coexistence region and sufficiently close to a critical endpoint.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    liquidiso = _isotherm(T, x, p)
    same = _same_composition_coexistence(T, x, p, liquidiso)
    if any(==(0.0), x)
        same === nothing && return _bubble_failure(
            "no pure-component coexistence found at this temperature")
        return (P_Pa=same.P, y_vapor=copy(x),
                rho_liquid_mol_m3=same.rhol, rho_vapor_mol_m3=same.rhov,
                converged=true, status="pure-component limit",
                equilibrium_residual=abs(same.f))
    end
    ps = zeros(2)
    for i in 1:2
        purex = zeros(2)
        purex[i] = 1.0
        pureiso = _isotherm(T, purex, p)
        sat = _same_composition_coexistence(T, purex, p, pureiso)
        ps[i] = sat === nothing ? _pressure_seed(T, i, p) : sat.P
    end
    all(isfinite, ps) && all(>(0.0), ps) ||
        return _bubble_failure("could not construct finite equilibrium initial values")
    p0 = sum(x .* ps)
    w0 = log(x[1]) - log(x[2]) + log(ps[1]) - log(ps[2])
    plans = Tuple{Float64,Float64,Float64}[]
    for scale in (1.0, 0.2, 5.0, 0.03, 30.0)
        push!(plans, (p0 * scale, w0, 0.0))
    end
    for offset in (-2.0, 2.0, -4.0, 4.0)
        push!(plans, (p0, w0 + offset, 0.0))
    end
    if same !== nothing
        for offset in (0.0, -2.0, 2.0)
            push!(plans, (same.P, w0 + offset, 0.0))
        end
    end
    for eta in (0.25, 0.40, 0.55), scale in (0.3, 3.0)
        push!(plans, (p0 * scale, w0, eta))
    end
    for (Pseed, wseed, etaseed) in plans
        isfinite(Pseed) && Pseed > 0 || continue
        wseed = clamp(wseed, -650.0, 650.0)
        yseed, unused = _vapor_composition(wseed)
        roots = _density_roots(T, Pseed, x, p, liquidiso)
        rhol = if etaseed > 0
            etaseed / liquidiso.factor
        elseif !isempty(roots) && roots[end].rho * liquidiso.factor > 0.08
            roots[end].rho
        else
            0.40 / liquidiso.factor
        end
        rhov = min(Pseed / (R * T), 0.06 / _volume_factor(T, yseed, p))
        rhov >= 0.85 * rhol && (rhov = 0.1 * rhol)
        rhov > 0 || continue
        q = _bubble_newton(T, x, p, [log(rhol), log(rhov), wseed],
                           liquidiso.factor)
        if _verify_bubble(q, T, x, p, liquidiso)
            return (P_Pa=(q.Pl + q.Pv) / 2,
                    y_vapor=q.y / sum(q.y),
                    rho_liquid_mol_m3=q.rhol, rho_vapor_mol_m3=q.rhov,
                    converged=true, status="ok", iterations=q.iterations,
                    equilibrium_residual=q.residual)
        end
    end
    return _bubble_failure(
        "no distinct mechanically stable vapor-liquid solution verified; " *
        "temperature may be outside coexistence or nonlinear iteration may have failed")
end

end