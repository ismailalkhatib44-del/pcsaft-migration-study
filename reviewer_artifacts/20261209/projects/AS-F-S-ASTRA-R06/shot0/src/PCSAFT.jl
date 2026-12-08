module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1. Index j represents polynomial power j-1.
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

# Small forward-mode differential scalar. Only operations used by the
# Helmholtz expression are defined. No external differentiation package.
struct Differential{N}
    value::Float64
    gradient::NTuple{N,Float64}
end

function _seed(value::Real, ::Val{N}, index::Integer) where {N}
    Differential{N}(Float64(value), ntuple(j -> j == index ? 1.0 : 0.0, N))
end

Base.:+(a::Differential{N}, b::Differential{N}) where {N} =
    Differential{N}(a.value + b.value, ntuple(i -> a.gradient[i] + b.gradient[i], N))
Base.:+(a::Differential{N}, b::Real) where {N} =
    Differential{N}(a.value + b, a.gradient)
Base.:+(a::Real, b::Differential) = b + a
Base.:-(a::Differential{N}) where {N} =
    Differential{N}(-a.value, ntuple(i -> -a.gradient[i], N))
Base.:-(a::Differential, b::Differential) = a + (-b)
Base.:-(a::Differential, b::Real) = a + (-b)
Base.:-(a::Real, b::Differential) = a + (-b)

Base.:*(a::Differential{N}, b::Differential{N}) where {N} =
    Differential{N}(a.value * b.value,
        ntuple(i -> a.gradient[i] * b.value + a.value * b.gradient[i], N))
Base.:*(a::Differential{N}, b::Real) where {N} =
    Differential{N}(a.value * b, ntuple(i -> a.gradient[i] * b, N))
Base.:*(a::Real, b::Differential) = b * a

function Base.inv(a::Differential{N}) where {N}
    v = inv(a.value)
    Differential{N}(v, ntuple(i -> -a.gradient[i] * v * v, N))
end
Base.:/(a::Differential, b::Differential) = a * inv(b)
Base.:/(a::Differential, b::Real) = a * inv(b)
Base.:/(a::Real, b::Differential) = a * inv(b)

function Base.:^(a::Differential{N}, n::Integer) where {N}
    if n == 0
        return Differential{N}(1.0, ntuple(i -> 0.0, N))
    end
    v = a.value^n
    f = n * a.value^(n - 1)
    Differential{N}(v, ntuple(i -> f * a.gradient[i], N))
end

function Base.exp(a::Differential{N}) where {N}
    v = exp(a.value)
    Differential{N}(v, ntuple(i -> v * a.gradient[i], N))
end
Base.log(a::Differential{N}) where {N} =
    Differential{N}(log(a.value), ntuple(i -> a.gradient[i] / a.value, N))
Base.log1p(a::Differential{N}) where {N} =
    Differential{N}(log1p(a.value), ntuple(i -> a.gradient[i] / (1.0 + a.value), N))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    out = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
    all(isfinite, out) || throw(ArgumentError("$name must be finite"))
    return out
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temp = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all parameter vectors must match composition length"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = (kk + transpose(kk)) / 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    return temp, xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar mass dimensions do not match"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)) for i in 1:n]
    M0 = 0.0
    M1 = 0.0
    M2 = 0.0
    M3 = 0.0
    for i in 1:n
        xm = x[i] * p.m[i]
        M0 += xm
        M1 += xm * d[i]
        M2 += xm * d[i]^2
        M3 += xm * d[i]^3
    end
    f1 = (M0 - 1.0) / M0
    f2 = f1 * (M0 - 2.0) / M0
    aa = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bb = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)
    S1 = 0.0
    S2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        S1 += w * eij
        S2 += w * eij^2
    end
    return (mbar=M0, M3=M3, d=d,
            chain=[x[i] * (p.m[i] - 1.0) for i in 1:n],
            c=M1 * M2 / (M0 * M3),
            q=M2^3 / (M0 * M3^2),
            r2=M2 / M3, a=aa, b=bb, S1=S1, S2=S2,
            scale=(pi / 6.0) * NUMBER_DENSITY_FACTOR * M3)
end

function _poly(c, eta)
    v = c[7]
    for j in 6:-1:1
        v = v * eta + c[j]
    end
    return v
end

# d(eta I)/deta, evaluated without division by eta.
function _weighted_poly(c, eta)
    v = 7.0 * c[7]
    for j in 6:-1:1
        v = v * eta + j * c[j]
    end
    return v
end

function _C1(eta, mbar)
    u = 1.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    return inv(1.0 + mbar * f + (1.0 - mbar) * g)
end

function _C2(eta, mbar, c1)
    u = 1.0 - eta
    f = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    g = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u * (2.0 - eta))^3
    return -c1^2 * (mbar * f + (1.0 - mbar) * g)
end

# Reduced residual Helmholtz energy. Rewriting A.6 in moment ratios removes
# apparent 0/0 singularities at zero density.
function _a_eta(eta, c)
    u = 1.0 - eta
    ahs = 3.0 * c.c * eta / u + c.q * eta / u^2 +
          (c.q - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    z2 = eta * c.r2
    for i in eachindex(c.d)
        h = c.d[i] / 2.0
        gm1 = eta / u + h * 3.0 * z2 / u^2 + h^2 * 2.0 * z2^2 / u^3
        ahc -= c.chain[i] * log1p(gm1)
    end
    number_density = 6.0 * eta / (pi * c.M3)
    I1 = _poly(c.a, eta)
    I2 = _poly(c.b, eta)
    c1 = _C1(eta, c.mbar)
    adisp = -2.0 * pi * number_density * I1 * c.S1 -
             pi * number_density * c.mbar * c1 * I2 * c.S2
    return ahc + adisp
end

# Analytic density derivative of Helmholtz energy (A.24-A.31).
function _Z_eta(eta, c)
    u = 1.0 - eta
    z2 = eta * c.r2
    zhs = eta / u + 3.0 * c.c * eta / u^2 +
          c.q * eta^2 * (3.0 - eta) / u^3
    zhc = c.mbar * zhs
    for i in eachindex(c.d)
        h = c.d[i] / 2.0
        g = 1.0 / u + h * 3.0 * z2 / u^2 + h^2 * 2.0 * z2^2 / u^3
        rg = eta / u^2 +
             h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
             h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        zhc -= c.chain[i] * rg / g
    end
    nr = 6.0 * eta / (pi * c.M3)
    c1 = _C1(eta, c.mbar)
    c2 = _C2(eta, c.mbar, c1)
    zdisp = -2.0 * pi * nr * _weighted_poly(c.a, eta) * c.S1 -
            pi * nr * c.mbar *
            (c1 * _weighted_poly(c.b, eta) + c2 * eta * _poly(c.b, eta)) * c.S2
    return 1.0 + zhc + zdisp
end

_q(eta, c) = eta * _Z_eta(eta, c)

function _q_slope(eta::Real, c)
    e = _seed(eta, Val(1), 1)
    q = _q(e, c)
    return q.value, q.gradient[1]
end

# Derivatives are at fixed molar density and independent mole fractions.
# The composition constraint is applied only in the chemical-potential identity.
function _thermo(T, rho, x, p)
    n = length(x)
    dim = Val(n + 2)
    td = _seed(T, dim, 1)
    rd = _seed(rho, dim, 2)
    xd = [_seed(x[i], dim, i + 2) for i in 1:n]
    ctx = _context(td, xd, p)
    a = _a_eta(rd * ctx.scale, ctx)
    Z = 1.0 + rho * a.gradient[2]
    sx = sum(x[i] * a.gradient[i + 2] for i in 1:n)
    mur = [a.value + (Z - 1.0) + a.gradient[i + 2] - sx for i in 1:n]
    return (a=a.value, Z=Z, aT=a.gradient[1], mur=mur)
end

const ETA_GRID = sort!(unique!(vcat(
    [0.0],
    exp.(collect(range(log(1.0e-12), log(0.03); length=100))),
    collect(range(0.03, ETA_MAX; length=521))
)))

function _bisect_slope(c, lo, hi)
    flo = _q_slope(lo, c)[2]
    for iteration in 1:75
        mid = (lo + hi) / 2.0
        fm = _q_slope(mid, c)[2]
        if fm == 0.0 || hi - lo < 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _minimum_slope(c, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa = _q_slope(a, c)[2]
    fb = _q_slope(b, c)[2]
    for iteration in 1:48
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - ratio * (hi - lo)
            fa = _q_slope(a, c)[2]
        else
            lo = a
            a = b
            fa = fb
            b = lo + ratio * (hi - lo)
            fb = _q_slope(b, c)[2]
        end
    end
    return fa < fb ? a : b
end

function _deduplicate_sorted(v; tolerance=2.0e-12)
    isempty(v) && return v
    sort!(v)
    result = [v[1]]
    for j in 2:length(v)
        if abs(v[j] - result[end]) > tolerance
            push!(result, v[j])
        end
    end
    return result
end

# Locate spinodals first, then solve pressure only on mechanically stable
# intervals. Local-minimum refinement helps resolve narrow critical loops.
function _spinodals(c)
    grid = copy(ETA_GRID)
    slopes = [_q_slope(e, c)[2] for e in grid]
    extra = Float64[]
    for j in 2:(length(grid) - 1)
        if isfinite(slopes[j]) && slopes[j] > 0.0 &&
           slopes[j] < slopes[j - 1] && slopes[j] <= slopes[j + 1]
            e = _minimum_slope(c, grid[j - 1], grid[j + 1])
            if _q_slope(e, c)[2] < 0.0
                push!(extra, e)
            end
        end
    end
    if !isempty(extra)
        grid = sort!(unique!(vcat(grid, extra)))
        slopes = [_q_slope(e, c)[2] for e in grid]
    end
    roots = Float64[]
    for j in 1:(length(grid) - 1)
        s1, s2 = slopes[j], slopes[j + 1]
        if !isfinite(s1) || !isfinite(s2)
            continue
        end
        if s1 == 0.0
            push!(roots, grid[j])
        elseif signbit(s1) != signbit(s2)
            push!(roots, _bisect_slope(c, grid[j], grid[j + 1]))
        end
    end
    return _deduplicate_sorted(roots)
end

function _pressure_root(c, target, lo, hi)
    e = lo == 0.0 && 0.0 < target < hi ? target : (lo + hi) / 2.0
    for iteration in 1:120
        q, slope = _q_slope(e, c)
        f = q - target
        if abs(f) <= 2.0e-12 * max(abs(target), 1.0e-280)
            return e
        end
        if f > 0.0
            hi = e
        else
            lo = e
        end
        if hi - lo <= 8.0 * eps(Float64) * max(abs(e), 1.0e-280)
            return (lo + hi) / 2.0
        end
        candidate = e - f / slope
        e = isfinite(candidate) && lo < candidate < hi ?
            candidate : (lo + hi) / 2.0
    end
    return e
end

function _density_roots(c, target, spins=_spinodals(c))
    bounds = vcat([0.0], spins, [ETA_MAX])
    result = Float64[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        _q_slope((lo + hi) / 2.0, c)[2] > 0.0 || continue
        qlo, qhi = _q(lo, c), _q(hi, c)
        if isfinite(qlo) && isfinite(qhi) && qlo <= target <= qhi
            root = _pressure_root(c, target, lo, hi)
            if 0.0 < root < ETA_MAX && _q_slope(root, c)[2] > 0.0
                push!(result, root)
            end
        end
    end
    return _deduplicate_sorted(result)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a supplied molar density. Density may be zero.
Negative calculated pressures are returned as mathematical EOS values.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _context(T, xx, p)
    eta = rho * c.scale
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below pi/(3 sqrt(2))"))
    Z = _Z_eta(eta, c)
    a = _a_eta(eta, c)
    pressure = rho * R * T * Z
    good = isfinite(pressure) && isfinite(Z) && isfinite(a)
    return (P_Pa=pressure, Z=Z, Ares_J_mol=R * T * a,
            converged=good, eta=eta,
            message=good ? "evaluated" : "nonfinite EOS value")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous EOS. `phase` is "stable", "vapor", or "liquid".
Sres_J_mol_K uses the same-T,same-density ideal-gas reference used by the
supplied public table. Sres_TP_J_mol_K includes the R*log(Z) correction.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xx))
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    which = lowercase(String(phase))
    which in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    target = pressure * c.scale / (R * T)
    isfinite(target) && target > 0.0 ||
        return _state_failure(length(xx), "state exceeds floating-point range")
    roots = _density_roots(c, target)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root found")
    index = 1
    if which == "liquid"
        index = length(roots)
    elseif which == "stable"
        gibbs = [_a_eta(e, c) + target / e - 1.0 - log(target / e) for e in roots]
        index = argmin(gibbs)
    end
    eta = roots[index]
    rho = eta / c.scale
    t = _thermo(T, rho, xx, p)
    if !isfinite(t.a) || !isfinite(t.Z) || t.Z <= 0.0 ||
       !isfinite(t.aT) || !all(isfinite, t.mur)
        return _state_failure(length(xx), "nonfinite or nonpositive-Z state")
    end
    mismatch = abs(rho * R * T * t.Z - pressure) / pressure
    if mismatch > 2.0e-7
        return _state_failure(length(xx), "density root failed pressure verification")
    end
    lp = [mu - log(t.Z) for mu in t.mur]
    A = R * T * t.a
    H = R * T * (-T * t.aT + t.Z - 1.0)
    S = R * (-t.a - T * t.aT)
    STP = S + R * log(t.Z)
    G = R * T * (t.a + t.Z - 1.0 - log(t.Z))
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(xx .* mass) / 1000.0,
            Z=t.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G,
            lnphi=lp, converged=true, eta=eta, root_count=length(roots),
            pressure_relative_residual=mismatch, message="converged")
end

function _single(p, i)
    Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# Pure saturation is also used to obtain physically informed binary seeds.
# Work in log pressure and compare chemical potentials without log(Z);
# this remains usable when a trial liquid pressure is very small.
function _saturation(T, p)
    c = _context(T, [1.0], p)
    spins = _spinodals(c)
    length(spins) >= 2 || return nothing
    qhi = _q(spins[1], c) * (1.0 - 2.0e-9)
    qbottom = _q(spins[end], c)
    isfinite(qhi) && qhi > 0.0 || return nothing
    qlo = qbottom > 0.0 ? qbottom * (1.0 + 2.0e-9) : qhi * exp(-600.0)
    0.0 < qlo < qhi || return nothing

    function residual(logq)
        target = exp(logq)
        roots = _density_roots(c, target, spins)
        length(roots) >= 2 || return nothing
        ev, el = roots[1], roots[end]
        el > ev * 1.0001 || return nothing
        av, al = _a_eta(ev, c), _a_eta(el, c)
        zv, zl = _Z_eta(ev, c), _Z_eta(el, c)
        f = al - av + zl - zv + log(el) - log(ev)
        return (f=f, el=el, ev=ev, q=target)
    end

    lo, hi = log(qlo), log(qhi)
    left, right = residual(lo), residual(hi)
    (left === nothing || right === nothing) && return nothing
    isfinite(left.f) && isfinite(right.f) || return nothing
    signbit(left.f) != signbit(right.f) || return nothing
    current = left
    for iteration in 1:100
        mid = (lo + hi) / 2.0
        current = residual(mid)
        current === nothing && return nothing
        if abs(current.f) < 2.0e-10
            break
        end
        if signbit(current.f) == signbit(left.f)
            lo = mid
            left = current
        else
            hi = mid
        end
    end
    abs(current.f) < 1.0e-7 || return nothing
    qerr = max(abs(_q(current.el, c) - current.q),
               abs(_q(current.ev, c) - current.q))
    qerr <= 2.0e-7 * max(current.q, eps(Float64)) || return nothing
    pressure = current.q * R * T / c.scale
    isfinite(pressure) && pressure > 0.0 || return nothing
    return (P=pressure, rhoL=current.el / c.scale, rhoV=current.ev / c.scale,
            etaL=current.el, etaV=current.ev, residual=abs(current.f))
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Numerically stable binary logistic transform; retains small second fractions.
function _binary(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_values(u, T, x, p, cL)
    etaL, etaV = exp(u[1]), exp(u[2])
    y = _binary(u[3])
    cV = _context(T, y, p)
    rhoL, rhoV = etaL / cL.scale, etaV / cV.scale
    L = _thermo(T, rhoL, x, p)
    V = _thermo(T, rhoV, y, p)
    scale = max(rhoV, 1.0e-6 * rhoL)
    rP = (rhoL * L.Z - rhoV * V.Z) / scale
    lr = log(rhoL) - log(rhoV)
    r1 = log(x[1]) - log(y[1]) + lr + L.mur[1] - V.mur[1]
    r2 = log(x[2]) - log(y[2]) + lr + L.mur[2] - V.mur[2]
    return (res=[rP, r1, r2], y=y, cV=cV, rhoL=rhoL, rhoV=rhoV,
            etaL=etaL, etaV=etaV,
            PL=rhoL * R * T * L.Z, PV=rhoV * R * T * V.Z)
end

function _bubble_admissible(u, T, x, p, cL)
    all(isfinite, u) || return false
    upper = log(ETA_MAX * (1.0 - 1.0e-8))
    -650.0 < u[1] < upper && -650.0 < u[2] < upper &&
        abs(u[3]) < 690.0 || return false
    y = _binary(u[3])
    cv = _context(T, y, p)
    rhoL, rhoV = exp(u[1]) / cL.scale, exp(u[2]) / cv.scale
    # Explicitly excludes the ubiquitous identical-phase solution.
    return rhoL > 1.0001 * rhoV
end

function _bubble_newton(seed, T, x, p, cL)
    u = copy(seed)
    _bubble_admissible(u, T, x, p, cL) || return nothing
    for iteration in 1:90
        current = _bubble_values(u, T, x, p, cL)
        r = current.res
        all(isfinite, r) || return nothing
        nr = norm(r, Inf)
        nr < 3.0e-9 && return current
        J = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            h = 4.0e-6 * max(1.0, abs(u[j]))
            plus, minus = copy(u), copy(u)
            plus[j] += h
            minus[j] -= h
            rp = _bubble_values(plus, T, x, p, cL).res
            rm = _bubble_values(minus, T, x, p, cL).res
            for i in 1:3
                J[i, j] = (rp[i] - rm[i]) / (2.0 * h)
            end
        end
        all(isfinite, J) || return nothing
        step = try
            J \ (-r)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        factor = max(1.0, abs(step[1]) / 1.2, abs(step[2]) / 1.8,
                     abs(step[3]) / 4.0)
        step ./= factor
        accepted = false
        alpha = 1.0
        for trial in 1:24
            proposed = u + alpha * step
            if _bubble_admissible(proposed, T, x, p, cL)
                rr = _bubble_values(proposed, T, x, p, cL).res
                if all(isfinite, rr) && norm(rr, Inf) < nr * (1.0 - 1.0e-4 * alpha)
                    u = proposed
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Re-solve the final pressure on the requested extreme branches and verify
# fugacity equality after doing so.
function _accept_bubble(v, T, x, p, cL, spinsL)
    v === nothing && return nothing
    isfinite(v.PL) && isfinite(v.PV) && v.PL > 0.0 && v.PV > 0.0 ||
        return nothing
    pressure = (v.PL + v.PV) / 2.0
    abs(v.PL - v.PV) / pressure < 2.0e-7 || return nothing
    _q_slope(v.etaL, cL)[2] > 0.0 || return nothing
    _q_slope(v.etaV, v.cV)[2] > 0.0 || return nothing
    rootsL = _density_roots(cL, pressure * cL.scale / (R * T), spinsL)
    rootsV = _density_roots(v.cV, pressure * v.cV.scale / (R * T))
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    rhoL = rootsL[end] / cL.scale
    rhoV = rootsV[1] / v.cV.scale
    abs(log(rhoL / v.rhoL)) < 2.0e-5 || return nothing
    abs(log(rhoV / v.rhoV)) < 2.0e-5 || return nothing
    rhoL > 1.0001 * rhoV || return nothing
    L = _thermo(T, rhoL, x, p)
    V = _thermo(T, rhoV, v.y, p)
    L.Z > 0.0 && V.Z > 0.0 || return nothing
    residual = maximum(abs(log(x[i]) - log(v.y[i]) +
                       log(rhoL) - log(rhoV) + L.mur[i] - V.mur[i]) for i in 1:2)
    residual < 1.0e-7 || return nothing
    pcheck = max(abs(rhoL * R * T * L.Z - pressure),
                 abs(rhoV * R * T * V.Z - pressure)) / pressure
    pcheck < 2.0e-7 || return nothing
    return (P_Pa=pressure, y_vapor=v.y ./ sum(v.y),
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            converged=true, fugacity_log_residual=residual,
            pressure_relative_residual=pcheck, message="converged")
end

function _volatility_estimates(T, p)
    estimates = Float64[]
    for i in 1:2
        pure = _single(p, i)
        sat = _saturation(T, pure)
        if sat !== nothing
            push!(estimates, log(sat.P))
            continue
        end
        # Extrapolation is an initial guess only, never a returned property.
        t = T
        found = false
        for attempt in 1:7
            t *= 0.8
            low = _saturation(t, pure)
            low === nothing && continue
            lower = _saturation(0.95 * t, pure)
            if lower !== nothing
                slope = (log(low.P) - log(lower.P)) / (1.0 / (0.95 * t) - 1.0 / t)
                lp = log(low.P) + slope * (1.0 / t - 1.0 / T)
                push!(estimates, clamp(lp, -600.0, 35.0))
            else
                push!(estimates, log(low.P) + 5.0 * (T / t - 1.0))
            end
            found = true
            break
        end
        if !found
            c = _context(T, [1.0], pure)
            push!(estimates, log(0.03 * R * T / c.scale))
        end
    end
    return estimates
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary liquid-vapor equilibrium with specified liquid composition.
Solves equal pressure and both component fugacities. Pure composition endpoints
are handled by a pure saturation calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    if x[1] == 0.0 || x[2] == 0.0
        index = x[1] == 0.0 ? 2 : 1
        sat = _saturation(T, _single(p, index))
        sat === nothing &&
            return _bubble_failure("no distinct pure-component coexistence found")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, fugacity_log_residual=sat.residual,
                message="pure-composition saturation endpoint")
    end
    cL = _context(T, x, p)
    spinsL = _spinodals(cL)
    estimates = _volatility_estimates(T, p)
    lw = [log(x[i]) + estimates[i] for i in 1:2]
    largest = maximum(lw)
    weights = exp.(lw .- largest)
    y0 = weights ./ sum(weights)
    if !all(v -> isfinite(v) && v > 0.0, y0)
        y0 = copy(x)
    end
    lpguess = largest + log(sum(weights))
    Pguess = exp(clamp(lpguess, -600.0, 35.0))
    cv0 = _context(T, y0, p)
    spinsV0 = _spinodals(cv0)
    w0 = log(y0[1]) - log(y0[2])

    for factor in (1.0, 0.4, 2.5)
        pressure = Pguess * factor
        rL = _density_roots(cL, pressure * cL.scale / (R * T), spinsL)
        rV = _density_roots(cv0, pressure * cv0.scale / (R * T), spinsV0)
        if !isempty(rL) && !isempty(rV)
            seed = [log(rL[end]), log(rV[1]), w0]
            candidate = _bubble_newton(seed, T, x, p, cL)
            accepted = _accept_bubble(candidate, T, x, p, cL, spinsL)
            accepted !== nothing && return accepted
        end
    end

    # Additional density/composition seeds cover supercritical constituents
    # and poor pure-pressure estimates without identifying compounds by name.
    vapor_seeds = (y0, [0.95, 0.05], [0.05, 0.95], copy(x))
    for yseed in vapor_seeds
        w = log(yseed[1]) - log(yseed[2])
        for etaL in (0.4, 0.28, 0.54), etaV in (0.01, 0.065, 0.001)
            seed = [log(etaL), log(etaV), w]
            candidate = _bubble_newton(seed, T, x, p, cL)
            accepted = _accept_bubble(candidate, T, x, p, cL, spinsL)
            accepted !== nothing && return accepted
        end
    end
    return _bubble_failure("no distinct, mechanically stable bubble point converged")
end

end