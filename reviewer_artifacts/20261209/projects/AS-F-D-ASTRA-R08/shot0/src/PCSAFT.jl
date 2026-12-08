module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_CLOSE = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_CLOSE * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Polynomial indices run from 0 to 6.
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

# A small first-order forward differential, implemented entirely in Julia.
# The gradient length is fixed by its type.
struct _Jet{N} <: Number
    v::Float64
    g::NTuple{N,Float64}
end

_seed(v, ::Val{N}, k) where {N} =
    _Jet{N}(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, N))

Base.zero(a::_Jet{N}) where {N} =
    _Jet{N}(0.0, ntuple(i -> 0.0, N))
Base.one(a::_Jet{N}) where {N} =
    _Jet{N}(1.0, ntuple(i -> 0.0, N))

Base.:+(a::_Jet{N}, b::_Jet{N}) where {N} =
    _Jet{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N))
Base.:+(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v + Float64(b), a.g)
Base.:+(a::Real, b::_Jet) = b + a

Base.:-(a::_Jet{N}) where {N} =
    _Jet{N}(-a.v, ntuple(i -> -a.g[i], N))
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

Base.:*(a::_Jet{N}, b::_Jet{N}) where {N} =
    _Jet{N}(a.v * b.v,
            ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N))
Base.:*(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v * Float64(b), ntuple(i -> a.g[i] * Float64(b), N))
Base.:*(a::Real, b::_Jet) = b * a

function Base.:/(a::_Jet{N}, b::_Jet{N}) where {N}
    v = a.v / b.v
    return _Jet{N}(v, ntuple(i -> (a.g[i] - v * b.g[i]) / b.v, N))
end
Base.:/(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v / Float64(b), ntuple(i -> a.g[i] / Float64(b), N))
Base.inv(a::_Jet{N}) where {N} =
    _Jet{N}(1.0 / a.v, ntuple(i -> -(a.g[i] / a.v) / a.v, N))
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    v = a.v^n
    factor = n == 1 ? 1.0 : n * a.v^(n - 1)
    return _Jet{N}(v, ntuple(i -> factor * a.g[i], N))
end

function Base.exp(a::_Jet{N}) where {N}
    v = exp(a.v)
    return _Jet{N}(v, ntuple(i -> v * a.g[i], N))
end
Base.log(a::_Jet{N}) where {N} =
    _Jet{N}(log(a.v), ntuple(i -> a.g[i] / a.v, N))
Base.log1p(a::_Jet{N}) where {N} =
    _Jet{N}(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), N))

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    eij::Matrix{Float64}
    sigma3::Matrix{Float64}
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    a = Float64[t for t in v]
    all(isfinite, a) || throw(ArgumentError("$label must contain finite values"))
    return a
end

function _positive_scalar(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    t = Float64(v)
    isfinite(t) && t > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return t
end

function _prepare(x, m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    xx = _vector(x, "x")
    length(ss) == n && length(ee) == n && length(xx) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(t -> t > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("composition must be nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    xx ./= total

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    eij = zeros(n, n)
    sigma3 = zeros(n, n)
    for i in 1:n, j in 1:n
        eij[i, j] = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
        sigma3[i, j] = (0.5 * ss[i] + 0.5 * ss[j])^3
    end
    return xx, _Model(mm, ss, ee, eij, sigma3)
end

function _masses(mass, n)
    a = _vector(mass, "molar_mass_g_mol")
    length(a) == n || throw(ArgumentError("molar mass has incorrect length"))
    all(t -> t > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    return a
end

function _packing_factor(T, x, model)
    s3 = 0.0
    for i in eachindex(x)
        d = model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        s3 += x[i] * model.m[i] * d^3
    end
    b = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s3
    isfinite(b) && b > 0.0 ||
        throw(DomainError(b, "invalid packing-fraction conversion"))
    return b
end

# Returns reduced Helmholtz energy and the full compressibility factor.
# T, molar density, and x may be real numbers or forward differentials.
function _core(T, rho, x, model)
    n = length(x)
    rhon = rho * NUMBER_DENSITY_FACTOR
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    z = zero(T + rho + x[1])
    s0 = z
    s1 = z
    s2 = z
    s3 = z
    for i in 1:n
        w = x[i] * model.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    mbar = s0
    eta = (pi / 6.0) * rhon * s3
    u = 1.0 - eta

    # Algebraically equivalent to A.6, without divisions by density.
    q1 = s1 * s2 / (s0 * s3)
    q2 = s2^3 / (s0 * s3^2)
    ahs = 3.0 * q1 * eta / u + q2 * eta / u^2 +
          (q2 - 1.0) * log1p(-eta)
    zhs = 3.0 * q1 * eta / u^2 +
          q2 * eta * (1.0 + eta) / u^3 -
          (q2 - 1.0) * eta / u
    ahc = mbar * ahs
    zhc = mbar * zhs

    # A.4, A.7, A.25 and A.27, restricted to the needed i-i contacts.
    for i in 1:n
        w = 0.5 * d[i] * s2 / s3
        gm1 = eta / u + 3.0 * w * eta / u^2 +
              2.0 * w^2 * eta^2 / u^3
        rho_dg = eta / u^2 +
                 3.0 * w * eta * (1.0 + eta) / u^3 +
                 2.0 * w^2 * eta^2 * (2.0 + eta) / u^4
        chain = x[i] * (model.m[i] - 1.0)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rho_dg / (1.0 + gm1)
    end

    alpha = (mbar - 1.0) / mbar
    beta = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    i1 = z
    i2 = z
    di1 = z
    di2 = z
    # Simultaneous Horner evaluation of each polynomial and its eta derivative.
    for j in 7:-1:1
        di1 = di1 * eta + i1
        di2 = di2 * eta + i2
        i1 = i1 * eta + A0[j] + alpha * A1[j] + beta * A2[j]
        i2 = i2 * eta + B0[j] + alpha * B1[j] + beta * B2[j]
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2)
    c1 = inv(1.0 + mbar * f + (1.0 - mbar) * g)
    fp = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    gp = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (u^3 * (2.0 - eta)^3)
    c2 = -c1^2 * (mbar * fp + (1.0 - mbar) * gp)

    mix1 = z
    mix2 = z
    for i in 1:n, j in 1:n
        e = model.eij[i, j] / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        mix1 += w * e
        mix2 += w * e^2
    end
    adisp = -2.0 * pi * rhon * i1 * mix1 -
            pi * rhon * mbar * c1 * i2 * mix2
    zdisp = -2.0 * pi * rhon * (i1 + eta * di1) * mix1 -
            pi * rhon * mbar *
            (c1 * (i2 + eta * di2) + c2 * eta * i2) * mix2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

# Raw chemical potentials are defined even at intermediate negative pressures.
# They are used by the coexistence solver without taking log(Z).
function _raw(T, rho, x, model)
    n = length(x)
    v = Val(n + 2)
    tj = _seed(T, v, 1)
    rj = _seed(rho, v, 2)
    xj = [_seed(x[i], v, i + 2) for i in 1:n]
    c = _core(tj, rj, xj, model)
    a = c.a.v
    zz = c.Z.v
    ax = [c.a.g[i + 2] for i in 1:n]
    average = sum(x[i] * ax[i] for i in 1:n)
    mu = [a + zz - 1.0 + ax[i] - average for i in 1:n]
    q = zz + rho * c.Z.g[2]
    pressure = rho * R * T * zz
    vals = (a, zz, c.eta.v, c.a.g[1], q, pressure)
    all(isfinite, vals) && all(isfinite, mu) ||
        throw(DomainError(rho, "nonfinite thermodynamic calculation"))
    return (a=a, Z=zz, eta=c.eta.v, aT=c.a.g[1],
            Q=q, P=pressure, mu=mu)
end

function _pressure_q(T, rho, x, model)
    c = _core(T, _seed(rho, Val(1), 1), x, model)
    pressure = rho * R * T * c.Z.v
    q = c.Z.v + rho * c.Z.g[1]
    all(isfinite, (pressure, q, c.Z.v, c.a.v)) ||
        throw(DomainError(rho, "nonfinite pressure calculation"))
    return (P=pressure, Q=q, Z=c.Z.v, a=c.a.v)
end

_numerical_error(e) = e isa DomainError || e isa OverflowError ||
                      e isa DivideError || e isa SingularException

function _sorted_distinct(values; atol=1.0e-12)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) || abs(v - result[end]) > atol
            push!(result, v)
        end
    end
    return result
end

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("internal root bracket does not change sign"))
    for iteration in 1:100
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        if fm == 0.0 || hi - lo <= 4.0e-15
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return lo + 0.5 * (hi - lo)
end

function _golden_minimum(f, lo, hi)
    r = (sqrt(5.0) - 1.0) / 2.0
    a = hi - r * (hi - lo)
    b = lo + r * (hi - lo)
    fa = f(a)
    fb = f(b)
    for iteration in 1:48
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - r * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + r * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Find pressure extrema. Local refinement of extrema of dP/drho also
# resolves many narrow spinodal intervals close to a critical point.
function _geometry(T, x, model)
    b = _packing_factor(T, x, model)
    grid = [0.0]
    append!(grid, exp.(collect(range(log(1.0e-13), log(0.05), length=90))))
    append!(grid, collect(range(0.0005, ETA_LIMIT, length=420)))
    sort!(grid)
    unique!(grid)
    qfun = eta -> _pressure_q(T, eta / b, x, model).Q
    qs = [qfun(eta) for eta in grid]
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if qs[i] < qs[i - 1] && qs[i] < qs[i + 1] && qs[i] < 0.5
            push!(extra, _golden_minimum(qfun, grid[i - 1], grid[i + 1]))
        elseif qs[i] > qs[i - 1] && qs[i] > qs[i + 1] && qs[i] > -0.5
            push!(extra, _golden_minimum(e -> -qfun(e),
                                         grid[i - 1], grid[i + 1]))
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    qs = [qfun(eta) for eta in grid]
    spinodals = Float64[]
    for i in 1:(length(grid) - 1)
        if qs[i] == 0.0 && grid[i] > 0.0
            push!(spinodals, grid[i])
        elseif qs[i] != 0.0 && qs[i + 1] != 0.0 &&
               signbit(qs[i]) != signbit(qs[i + 1])
            push!(spinodals, _bisect_zero(qfun, grid[i], grid[i + 1]))
        end
    end
    knots = _sorted_distinct(vcat([0.0], spinodals, [ETA_LIMIT]))
    pressures = [_pressure_q(T, eta / b, x, model).P for eta in knots]
    return (b=b, knots=knots, pressures=pressures)
end

# The absolute term accounts for cancellation of large terms in a dense,
# very-low-pressure state. At dilute density this becomes a relative test.
_pressure_tolerance(P, rho, T) =
    max(2.0e-10 * P, 128.0 * eps(Float64) * rho * R * T)

function _pressure_root(T, P, x, model, geometry, lo, hi)
    b = geometry.b
    flo = _pressure_q(T, lo / b, x, model).P - P
    fhi = _pressure_q(T, hi / b, x, model).P - P
    abs(flo) <= _pressure_tolerance(P, lo / b, T) && return lo
    abs(fhi) <= _pressure_tolerance(P, hi / b, T) && return hi
    eta = b * P / (R * T)
    if !(lo < eta < hi)
        eta = lo + 0.5 * (hi - lo)
    end
    for iteration in 1:140
        value = _pressure_q(T, eta / b, x, model)
        f = value.P - P
        abs(f) <= _pressure_tolerance(P, eta / b, T) && return eta
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        derivative = R * T * value.Q / b
        candidate = eta - f / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        if candidate == eta || candidate == lo || candidate == hi
            return eta
        end
        eta = candidate
    end
    return eta
end

function _density_roots(T, P, x, model, geometry=nothing)
    geo = geometry === nothing ? _geometry(T, x, model) : geometry
    candidates = Float64[]
    for i in eachindex(geo.knots)
        eta = geo.knots[i]
        if eta > 0.0 &&
           abs(geo.pressures[i] - P) <=
           _pressure_tolerance(P, eta / geo.b, T)
            push!(candidates, eta)
        end
    end
    for i in 1:(length(geo.knots) - 1)
        fa = geo.pressures[i] - P
        fb = geo.pressures[i + 1] - P
        if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            eta = _pressure_root(T, P, x, model, geo,
                                 geo.knots[i], geo.knots[i + 1])
            push!(candidates, eta)
        end
    end
    # Relative deduplication preserves very dilute roots.
    sort!(candidates)
    roots = NamedTuple[]
    for eta in candidates
        0.0 < eta <= ETA_LIMIT || continue
        rho = eta / geo.b
        value = _pressure_q(T, rho, x, model)
        tolerance = max(2.0e-8 * P, 512.0 * eps(Float64) * rho * R * T)
        value.Q >= -1.0e-8 && value.Z > 0.0 &&
            abs(value.P - P) <= tolerance || continue
        if !isempty(roots) && abs(rho - roots[end].rho) <=
                              1.0e-8 * max(rho, roots[end].rho)
            continue
        end
        gibbs = value.a + value.Z - 1.0 - log(value.Z)
        push!(roots, (rho=rho, eta=eta, Z=value.Z, a=value.a,
                      P=value.P, Q=value.Q, g=gibbs))
    end
    return roots
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Calculate the homogeneous EOS at a specified molar density. Density zero
is supported by its analytic limit. A finite negative pressure is a valid
fixed-density EOS result, not a converged positive-pressure state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    xx, model = _prepare(x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    b = _packing_factor(T, xx, model)
    rho * b < ETA_CLOSE ||
        throw(DomainError(rho, "packing fraction exceeds the physical domain"))
    try
        c = _core(T, rho, xx, model)
        pressure = rho * R * T * c.Z
        energy = R * T * c.a
        if all(isfinite, (pressure, c.Z, energy))
            return (P_Pa=pressure, Z=c.Z, Ares_J_mol=energy,
                    converged=true, message="ok")
        end
    catch err
        _numerical_error(err) || rethrow()
    end
    return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
            converged=false, message="Nonfinite fixed-density calculation.")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. Phase is "stable", "vapor", or "liquid".
Sres_J_mol_K uses the matching-T-and-density ideal-gas reference.
Sres_TP_J_mol_K uses the matching-T-and-pressure ideal-gas reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    xx, model = _prepare(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    which = lowercase(string(phase))
    which in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    try
        roots = _density_roots(T, P, xx, model)
        isempty(roots) &&
            return _state_failure(length(xx), "No admissible density root.")
        chosen = if which == "vapor"
            first(roots)
        elseif which == "liquid"
            last(roots)
        else
            roots[argmin([r.g for r in roots])]
        end
        rho = chosen.rho
        c = _raw(T, rho, xx, model)
        c.Z > 0.0 ||
            return _state_failure(length(xx), "Nonpositive compressibility.")
        lz = log(c.Z)
        ar = R * T * c.a
        hr = R * T * (-T * c.aT + c.Z - 1.0)
        sr = R * (-T * c.aT - c.a)
        sr_tp = sr + R * lz
        gr = R * T * (c.a + c.Z - 1.0 - lz)
        lnphi = c.mu .- lz
        mass_density = rho * sum(xx .* masses) / 1000.0
        all(isfinite, (ar, hr, sr, sr_tp, gr, mass_density)) &&
            all(isfinite, lnphi) ||
            return _state_failure(length(xx), "Nonfinite state properties.")
        return (rho_mol_m3=rho, rho_mass_kg_m3=mass_density, Z=c.Z,
                Ares_J_mol=ar, Hres_J_mol=hr, Sres_J_mol_K=sr,
                Sres_TP_J_mol_K=sr_tp, Gres_J_mol=gr,
                lnphi=lnphi, converged=true, message="ok")
    catch err
        _numerical_error(err) || rethrow()
        return _state_failure(length(xx), "Numerical failure during state solution.")
    end
end

function _logistic_pair(t)
    if t >= 0.0
        e = exp(-t)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(t)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Residuals use log(f_i/(R*T)) = log(x_i*rho) + mu_i^res/(R*T).
# This form is defined at negative intermediate pressures as well.
function _coexistence_values(T, x, model, u)
    n = length(x)
    all(isfinite, u) || return nothing
    abs(u[1]) < 700.0 && abs(u[2]) < 700.0 || return nothing
    n == 1 || abs(u[3]) < 700.0 || return nothing
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    y = n == 1 ? [1.0] : _logistic_pair(u[3])
    try
        etaL = rhoL * _packing_factor(T, x, model)
        etaV = rhoV * _packing_factor(T, y, model)
        0.0 < etaL < ETA_LIMIT && 0.0 < etaV < ETA_LIMIT || return nothing
        liquid = _raw(T, rhoL, x, model)
        vapor = _raw(T, rhoV, y, model)
        r = zeros(n + 1)
        r[1] = (rhoL * liquid.Z - rhoV * vapor.Z) / (rhoL + rhoV)
        for i in 1:n
            r[i + 1] = u[1] - u[2] + log(x[i]) - log(y[i]) +
                       liquid.mu[i] - vapor.mu[i]
        end
        all(isfinite, r) || return nothing
        return (r=r, rhoL=rhoL, rhoV=rhoV, y=y,
                liquid=liquid, vapor=vapor)
    catch err
        _numerical_error(err) || rethrow()
        return nothing
    end
end

function _equilibrium_ok(T, v)
    v === nothing && return false
    v.liquid.P > 0.0 && v.vapor.P > 0.0 || return false
    v.liquid.Q > 0.0 && v.vapor.Q > 0.0 || return false
    log(v.rhoL / v.rhoV) > 1.0e-4 || return false
    maximum(abs.(v.r[2:end])) < 2.0e-8 || return false
    p = 0.5 * (v.liquid.P + v.vapor.P)
    tolerance = max(2.0e-7 * p,
                    4096.0 * eps(Float64) * R * T * (v.rhoL + v.rhoV))
    return abs(v.liquid.P - v.vapor.P) <= tolerance
end

function _limit_step(step)
    all(isfinite, step) || return nothing
    scale = max(1.0, abs(step[1]), abs(step[2]) / 2.0)
    if length(step) == 3
        scale = max(scale, abs(step[3]) / 3.0)
    end
    return step ./ scale
end

function _line_search(T, x, model, u, current, step)
    step = _limit_step(step)
    step === nothing && return nothing
    old_score = sum(abs2, current.r)
    alpha = 1.0
    for iteration in 1:26
        trial_u = u .+ alpha .* step
        # Keep a definite density ordering, without imposing a liquid composition.
        if trial_u[1] > trial_u[2] + 1.0e-7
            trial = _coexistence_values(T, x, model, trial_u)
            if trial !== nothing
                score = sum(abs2, trial.r)
                if score < old_score * (1.0 - 1.0e-4 * alpha) ||
                   score < 1.0e-27
                    return (u=trial_u, value=trial)
                end
            end
        end
        alpha *= 0.5
    end
    return nothing
end

function _coexistence_newton(T, x, model, initial)
    u = copy(initial)
    value = _coexistence_values(T, x, model, u)
    value === nothing && return nothing
    nv = length(u)
    for iteration in 1:100
        _equilibrium_ok(T, value) && return value
        # A converged homogeneous or mechanically unstable solution is rejected.
        if maximum(abs.(value.r)) < 1.0e-12 &&
           (u[1] - u[2] <= 1.0e-4 ||
            value.liquid.Q <= 0.0 || value.vapor.Q <= 0.0 ||
            value.liquid.P <= 0.0 || value.vapor.P <= 0.0)
            return nothing
        end
        jac = zeros(nv, nv)
        h = 1.0e-5
        for j in 1:nv
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            vp = _coexistence_values(T, x, model, up)
            vm = _coexistence_values(T, x, model, um)
            if vp !== nothing && vm !== nothing
                jac[:, j] = (vp.r .- vm.r) ./ (2.0 * h)
            elseif vp !== nothing
                jac[:, j] = (vp.r .- value.r) ./ h
            elseif vm !== nothing
                jac[:, j] = (value.r .- vm.r) ./ h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        accepted = nothing
        try
            step = jac \ (-value.r)
            accepted = _line_search(T, x, model, u, value, step)
        catch err
            _numerical_error(err) || rethrow()
        end
        if accepted === nothing
            jt = transpose(jac)
            normal = jt * jac
            gradient = jt * value.r
            scale = max(1.0, maximum(abs.(diag(normal))))
            for factor in (1.0e-8, 1.0e-5, 1.0e-2, 1.0, 100.0)
                try
                    step = -(normal + (factor * scale) * I) \ gradient
                    accepted = _line_search(T, x, model, u, value, step)
                catch err
                    _numerical_error(err) || rethrow()
                end
                accepted === nothing || break
            end
        end
        accepted === nothing && return nothing
        u = accepted.u
        value = accepted.value
    end
    return _equilibrium_ok(T, value) ? value : nothing
end

function _confirm_bubble(T, x, model, value)
    _equilibrium_ok(T, value) || return nothing
    P = 0.5 * (value.liquid.P + value.vapor.P)
    rootsL = _density_roots(T, P, x, model)
    rootsV = _density_roots(T, P, value.y, model)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    liquid = last(rootsL)
    vapor = first(rootsV)
    abs(log(liquid.rho / value.rhoL)) < 2.0e-5 || return nothing
    abs(log(vapor.rho / value.rhoV)) < 2.0e-5 || return nothing
    log(liquid.rho / vapor.rho) > 1.0e-4 || return nothing
    l = _raw(T, liquid.rho, x, model)
    v = _raw(T, vapor.rho, value.y, model)
    residual = [log(x[i]) + log(liquid.rho) + l.mu[i] -
                log(value.y[i]) - log(vapor.rho) - v.mu[i]
                for i in eachindex(x)]
    maximum(abs.(residual)) < 3.0e-7 || return nothing
    return (P=P, y=copy(value.y), rhoL=liquid.rho, rhoV=vapor.rho)
end

function _coexistence_seed(rhoL, rhoV, y)
    if length(y) == 1
        return [log(rhoL), log(rhoV)]
    end
    return [log(rhoL), log(rhoV), log(y[1]) - log(y[2])]
end

# General, parameter-based initial estimates. No fluid names or reference rows
# enter the implementation.
function _direct_bubble(T, x, model)
    n = length(x)
    bx = _packing_factor(T, x, model)
    seeds = Vector{Float64}[]
    for etaL in (0.45, 0.35, 0.55, 0.25, 0.15, 0.62)
        rhoL = etaL / bx
        raw = _raw(T, rhoL, x, model)
        logw = [log(x[i]) + raw.mu[i] for i in 1:n]
        top = maximum(logw)
        weights = [max(exp(w - top), 1.0e-200) for w in logw]
        y = weights ./ sum(weights)
        lsum = top + log(sum(exp(w - top) for w in logw))
        by = _packing_factor(T, y, model)
        upper = min(0.15 / by, 0.8 * rhoL)
        lower = min(1.0e-12 / by, upper * 0.01)
        rhoV = exp(clamp(log(rhoL) + lsum, log(lower), log(upper)))
        push!(seeds, _coexistence_seed(rhoL, rhoV, y))
        for etaV in (0.001, 0.015, 0.08)
            rv = min(etaV / by, 0.7 * rhoL)
            push!(seeds, _coexistence_seed(rhoL, rv, y))
        end
    end
    compositions = n == 1 ? [[1.0]] :
                   [copy(x), [0.99, 0.01], [0.01, 0.99]]
    for etaL in (0.4, 0.25, 0.55), y in compositions
        rhoL = etaL / bx
        by = _packing_factor(T, y, model)
        for etaV in (0.003, 0.04, 0.12)
            rhoV = min(etaV / by, 0.7 * rhoL)
            push!(seeds, _coexistence_seed(rhoL, rhoV, y))
        end
    end
    for seed in seeds
        value = _coexistence_newton(T, x, model, seed)
        value === nothing && continue
        confirmed = _confirm_bubble(T, x, model, value)
        confirmed === nothing || return confirmed
    end
    return nothing
end

function _saturation_at(T, P, model, geometry)
    roots = _density_roots(T, P, [1.0], model, geometry)
    length(roots) >= 2 || return nothing
    vapor = first(roots)
    liquid = last(roots)
    log(liquid.rho / vapor.rho) > 1.0e-4 || return nothing
    return (F=liquid.g - vapor.g, rhoL=liquid.rho, rhoV=vapor.rho)
end

# Pure-fluid saturation is bracketed in pressure between the outer branches.
function _pure_saturation(T, model)
    geometry = _geometry(T, [1.0], model)
    if length(geometry.knots) >= 4
        plo = max(0.0, geometry.pressures[end - 1])
        phi = min(geometry.pressures[2], geometry.pressures[end])
        if isfinite(phi) && phi > plo && phi > 0.0
            width = phi - plo
            lower = plo > 0.0 ? plo + 1.0e-9 * width : phi * 1.0e-30
            upper = phi - 1.0e-9 * width
            if 0.0 < lower < upper
                samples = exp.(collect(range(log(lower), log(upper), length=110)))
                append!(samples, collect(range(plo + 0.001 * width,
                                                phi - 0.001 * width, length=36)))
                sort!(samples)
                unique!(samples)
                previous = nothing
                previousP = 0.0
                for P in samples
                    current = _saturation_at(T, P, model, geometry)
                    current === nothing && continue
                    if abs(current.F) < 5.0e-9
                        return (P=P, y=[1.0], rhoL=current.rhoL,
                                rhoV=current.rhoV)
                    end
                    if previous !== nothing &&
                       signbit(previous.F) != signbit(current.F)
                        lo = log(previousP)
                        hi = log(P)
                        flo = previous.F
                        for iteration in 1:90
                            mid = 0.5 * (lo + hi)
                            pmid = exp(mid)
                            value = _saturation_at(T, pmid, model, geometry)
                            value === nothing && break
                            if abs(value.F) < 5.0e-9
                                return (P=pmid, y=[1.0],
                                        rhoL=value.rhoL, rhoV=value.rhoV)
                            end
                            if signbit(value.F) == signbit(flo)
                                lo = mid
                                flo = value.F
                            else
                                hi = mid
                            end
                        end
                    end
                    previous = current
                    previousP = P
                end
            end
        end
    end
    return _direct_bubble(T, [1.0], model)
end

function _one_component(model, i)
    return _Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
                  reshape([model.eij[i, i]], 1, 1),
                  reshape([model.sigma3[i, i]], 1, 1))
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point. Exact composition endpoints,
and one-component inputs, reduce to pure-fluid saturation. Failure to
establish a distinct equilibrium returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    x, model = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    n = length(x)
    try
        active = findall(t -> t > 0.0, x)
        result = if length(active) == 1
            _pure_saturation(T, _one_component(model, active[1]))
        else
            _direct_bubble(T, x, model)
        end
        result === nothing &&
            return _bubble_failure(n, "No distinct vapor-liquid equilibrium converged.")
        y = length(active) == 1 ? copy(x) : copy(result.y)
        y ./= sum(y)
        return (P_Pa=result.P, y_vapor=y,
                rho_liquid_mol_m3=result.rhoL,
                rho_vapor_mol_m3=result.rhoV,
                converged=true, message="ok")
    catch err
        _numerical_error(err) || rethrow()
        return _bubble_failure(n, "Numerical failure during bubble-point solution.")
    end
end

end