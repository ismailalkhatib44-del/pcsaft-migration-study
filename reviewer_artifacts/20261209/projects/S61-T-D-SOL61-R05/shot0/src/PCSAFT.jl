module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, k_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const k_B = R / N_A
const _NUMBER_FACTOR = N_A * 1.0e-30
const _ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Entries have degree 0 through 6.
const _A0 = (0.9105631445, 0.6361281449, 2.6861347891,
             -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const _A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
             21.419793629, -65.255885330, 83.318680481, -33.746922930)
const _A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
             -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const _B0 = (0.7240946941, 2.2382791861, -4.0025849485,
             -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const _B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
             -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const _B2 = (0.0976883116, -0.2557574982, -9.1558561530,
             20.642075974, -38.804430052, 93.626774077, -29.666905585)

# A first-order directional differential. No external AD dependency is used.
struct _D <: Number
    v::Float64
    d::Float64
end
_D(v::Real, d::Real) = _D(Float64(v), Float64(d))

Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:+(a::_D) = a
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d)
Base.:-(a::Real, b::_D) = _D(a - b.v, -b.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_D, b::Real) = _D(a.v * b, a.d * b)
Base.:*(a::Real, b::_D) = b * a
function Base.:/(a::_D, b::_D)
    v = a.v / b.v
    return _D(v, (a.d - v * b.d) / b.v)
end
Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
function Base.:/(a::Real, b::_D)
    v = a / b.v
    return _D(v, -v * (b.d / b.v))
end
function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0, 0.0)
    return _D(a.v^n, n * a.v^(n - 1) * a.d)
end
function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, v * a.d)
end
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))
function Base.sqrt(a::_D)
    v = sqrt(a.v)
    return _D(v, a.d / (2.0 * v))
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return w
end

function _real_vector(v, label, n)
    v isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return w
end

function _model(x, m, sigma, epsilon, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are supported"))
    xx = _real_vector(x, "x", n)
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _real_vector(m, "m", n)
    ss = _real_vector(sigma, "sigma_A", n)
    ee = _real_vector(epsilon, "epsilon_K", n)
    all(t -> t > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, _Model(mm, ss, ee, kk)
end

function _masses(v, n)
    w = _real_vector(v, "molar_mass_g_mol", n)
    all(t -> t > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    return w
end

function _phase(v)
    v isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    s = lowercase(strip(v))
    s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return s
end

# Preparation also accepts directional differentials in T or x.
function _prepare(T, x, model::_Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    M0 = 0.0
    M1 = 0.0
    M2 = 0.0
    M3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        M0 = M0 + w
        M1 = M1 + w * d[i]
        M2 = M2 + w * d[i]^2
        M3 = M3 + w * d[i]^3
    end
    f1 = (M0 - 1.0) / M0
    f2 = f1 * (M0 - 2.0) / M0
    ac = [_A0[i] + f1 * _A1[i] + f2 * _A2[i] for i in 1:7]
    bc = [_B0[i] + f1 * _B1[i] + f2 * _B2[i] for i in 1:7]
    B1 = 0.0
    B2 = 0.0
    for i in 1:n, j in 1:n
        sig = (model.sigma[i] + model.sigma[j]) / 2.0
        epsij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
                (1.0 - model.kij[i, j])
        w = x[i] * x[j] * model.m[i] * model.m[j] * sig^3
        eT = epsij / T
        B1 = B1 + w * eT
        B2 = B2 + w * eT^2
    end
    nrho_per_eta = 6.0 / (pi * M3)
    return (
        T=T, mbar=M0, M0=M0, M1=M1, M2=M2, M3=M3, d=d,
        chain=[x[i] * (model.m[i] - 1.0) for i in 1:n],
        r12=M1 * M2 / (M0 * M3),
        r23=M2^3 / (M0 * M3^2),
        nrho_per_eta=nrho_per_eta,
        rho_per_eta=nrho_per_eta / _NUMBER_FACTOR,
        ac=ac, bc=bc, B1=B1, B2=B2)
end

function _context_ok(c)
    vals = (c.T, c.mbar, c.M0, c.M1, c.M2, c.M3,
            c.r12, c.r23, c.nrho_per_eta, c.rho_per_eta, c.B1, c.B2)
    return all(isfinite, vals) && c.rho_per_eta > 0.0 &&
           all(isfinite, c.ac) && all(isfinite, c.bc) &&
           all(isfinite, c.d) && all(isfinite, c.chain)
end

@inline function _poly(c, eta)
    v = c[7]
    for i in 6:-1:1
        v = v * eta + c[i]
    end
    return v
end

@inline function _eta_integral_derivative(c, eta)
    v = 7.0 * c[7]
    for i in 6:-1:1
        v = v * eta + i * c[i]
    end
    return v
end

# Appendix A kernel. Molecular density is in inverse cubic angstrom.
# The moment-ratio form of a_hs is algebraically equivalent to A.6,
# and remains well-defined at exactly zero density.
function _at_eta(c, eta)
    q = 1.0 - eta
    zeta2 = eta * c.M2 / c.M3
    ahs = 3.0 * eta * c.r12 / q +
          eta * c.r23 / q^2 +
          (c.r23 - 1.0) * log1p(-eta)
    Zhs = eta / q +
          3.0 * eta * c.r12 / q^2 +
          eta^2 * (3.0 - eta) * c.r23 / q^3
    ahc = c.mbar * ahs
    Zhc = c.mbar * Zhs
    for i in eachindex(c.d)
        r = c.d[i] / 2.0
        gm1 = eta / q + 3.0 * r * zeta2 / q^2 +
              2.0 * r^2 * zeta2^2 / q^3
        g = 1.0 + gm1
        rho_dg = eta / q^2 +
                 r * (3.0 * zeta2 / q^2 +
                      6.0 * zeta2 * eta / q^3) +
                 r^2 * (4.0 * zeta2^2 / q^3 +
                        6.0 * zeta2^2 * eta / q^4)
        ahc = ahc - c.chain[i] * log1p(gm1)
        Zhc = Zhc - c.chain[i] * rho_dg / g
    end

    C1 = 1.0 / (1.0 +
         c.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
         (1.0 - c.mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (q^2 * (2.0 - eta)^2))
    C2 = -C1^2 * (
         c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
         (1.0 - c.mbar) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (q^3 * (2.0 - eta)^3))
    I1 = _poly(c.ac, eta)
    I2 = _poly(c.bc, eta)
    DI1 = _eta_integral_derivative(c.ac, eta)
    DI2 = _eta_integral_derivative(c.bc, eta)
    nrho = eta * c.nrho_per_eta
    adisp = -2.0 * pi * nrho * I1 * c.B1 -
            pi * nrho * c.mbar * C1 * I2 * c.B2
    Zdisp = -2.0 * pi * nrho * DI1 * c.B1 -
            pi * nrho * c.mbar * (C1 * DI2 + C2 * eta * I2) * c.B2
    Z = 1.0 + Zhc + Zdisp
    P = Z * R * c.T * eta * c.rho_per_eta
    return (P=P, Z=Z, a=ahc + adisp)
end

function _at_density(T, rho, x, model)
    c = _prepare(T, x, model)
    return _at_eta(c, rho / c.rho_per_eta)
end

_pressure(c, eta) = _at_eta(c, eta).P
_slope(c, eta) = _at_eta(c, _D(eta, 1.0)).P.d

function _golden_min(f, a, b)
    g = (sqrt(5.0) - 1.0) / 2.0
    u = b - g * (b - a)
    v = a + g * (b - a)
    fu = f(u)
    fv = f(v)
    for iteration in 1:48
        if fu <= fv
            b = v
            v = u
            fv = fu
            u = b - g * (b - a)
            fu = f(u)
        else
            a = u
            u = v
            fu = fv
            v = a + g * (b - a)
            fv = f(v)
        end
    end
    return fu <= fv ? (u, fu) : (v, fv)
end

function _bisect(f, a, b; ftol=1.0e-12, xtol=2.0e-14)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) || return NaN
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) != signbit(fb) || return NaN
    for iteration in 1:100
        z = a + (b - a) / 2.0
        fz = f(z)
        isfinite(fz) || return NaN
        if abs(fz) <= ftol || abs(b - a) <= xtol * max(1.0, abs(z))
            return z
        end
        if signbit(fz) == signbit(fa)
            a = z
            fa = fz
        else
            b = z
            fb = fz
        end
    end
    return a + (b - a) / 2.0
end

function _distinct(values; tol=2.0e-11)
    sort!(values)
    out = Float64[]
    for v in values
        if isfinite(v) && (isempty(out) || abs(v - out[end]) > tol)
            push!(out, v)
        end
    end
    return out
end

# Locate extrema first so pressure bracketing does not depend on a
# pressure root happening to straddle adjacent density-grid samples.
function _stationary_points(c)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-12), log(0.08); length=96))),
                collect(range(0.0001, _ETA_MAX; length=241)))
    sort!(grid)
    unique!(grid)
    scale = R * c.T * c.rho_per_eta
    f = e -> _slope(c, e) / scale
    slopes = [f(e) for e in grid]
    all(isfinite, slopes) || return Float64[]

    extra = Float64[]
    for i in 2:(length(grid) - 1)
        grid[i] > 1.0e-6 || continue
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        # Refining local derivative minima detects narrow near-critical
        # negative-slope intervals that a simple sign-change grid misses.
        if a >= 0.0 && b >= 0.0 && d >= 0.0 &&
           b <= a && b <= d && (b < a || b < d)
            e, v = _golden_min(f, grid[i - 1], grid[i + 1])
            v < 0.0 && push!(extra, e)
        elseif a <= 0.0 && b <= 0.0 && d <= 0.0 &&
               b >= a && b >= d && (b > a || b > d)
            e, v = _golden_min(e -> -f(e), grid[i - 1], grid[i + 1])
            v < 0.0 && push!(extra, e)
        end
    end
    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        unique!(grid)
        slopes = [f(e) for e in grid]
    end

    roots = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0.0 && a > 0.0
            push!(roots, a)
        end
        if isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)
            z = _bisect(f, a, b; ftol=1.0e-13)
            isfinite(z) && 0.0 < z < _ETA_MAX && push!(roots, z)
        end
    end
    return _distinct(roots)
end

function _pressure_root(c, target, a, b)
    fa = _pressure(c, a) - target
    fb = _pressure(c, b) - target
    isfinite(fa) && isfinite(fb) || return NaN
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) || return NaN
    ideal = target / (R * c.T * c.rho_per_eta)
    e = a == 0.0 && 0.0 < ideal < b ? ideal : a + (b - a) / 2.0
    best = e
    best_error = Inf
    for iteration in 1:100
        p = _pressure(c, e)
        isfinite(p) || return NaN
        f = p - target
        err = abs(f) / target
        if err < best_error
            best = e
            best_error = err
        end
        err <= 2.0e-10 && return e
        if signbit(f) == signbit(fa)
            a = e
            fa = f
        else
            b = e
            fb = f
        end
        dp = _slope(c, e)
        candidate = isfinite(dp) && dp != 0.0 ? e - f / dp : NaN
        next = isfinite(candidate) && a < candidate < b ?
               candidate : a + (b - a) / 2.0
        if next == e || next == a || next == b
            break
        end
        e = next
    end
    return best_error <= 1.0e-8 ? best : NaN
end

function _density_roots(c, P, spins=_stationary_points(c))
    edges = vcat([0.0], spins, [_ETA_MAX])
    roots = Float64[]
    slope_scale = R * c.T * c.rho_per_eta
    for i in 1:(length(edges) - 1)
        a, b = edges[i], edges[i + 1]
        pa = _pressure(c, a)
        pb = _pressure(c, b)
        isfinite(pa) && isfinite(pb) || continue
        fa, fb = pa - P, pb - P
        candidate = NaN
        if abs(fa) <= 2.0e-10 * P
            candidate = a
        elseif abs(fb) <= 2.0e-10 * P
            candidate = b
        elseif signbit(fa) != signbit(fb)
            candidate = _pressure_root(c, P, a, b)
        end
        if isfinite(candidate) && candidate > 0.0
            t = _at_eta(c, candidate)
            dp = _slope(c, candidate)
            mechanical = dp >= 0.0 ||
                         abs(dp) <= 128.0 * eps(Float64) * slope_scale
            if mechanical && isfinite(t.Z) && t.Z > 0.0 &&
               isfinite(t.a) && abs(t.P / P - 1.0) <= 1.0e-8
                push!(roots, candidate)
            end
        end
    end
    return _distinct(roots)
end

_gibbs(t) = t.a + t.Z - 1.0 - log(t.Z)

# The x derivatives are unconstrained and at fixed molecular (hence
# fixed molar) density, as required in A.33. Normalization is performed
# only at the public input boundary.
function _lnphi_at(T, rho, x, model, base)
    n = length(x)
    dax = zeros(n)
    for k in 1:n
        xd = [_D(x[i], i == k ? 1.0 : 0.0) for i in 1:n]
        dax[k] = _at_density(T, rho, xd, model).a.d
    end
    projection = sum(x[i] * dax[i] for i in 1:n)
    common = base.a + base.Z - 1.0 - log(base.Z) - projection
    return [common + dax[i] for i in 1:n]
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, eta=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_VT_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
        lnphi=fill(NaN, n), converged=false, message=message)
end

function _state_at(c, eta, x, model, masses)
    rho = eta * c.rho_per_eta
    t = _at_eta(c, eta)
    if !(isfinite(t.Z) && t.Z > 0.0 && isfinite(t.a))
        return _state_failure(length(x), "nonfinite or nonpositive state compressibility")
    end
    lnphi = _lnphi_at(c.T, rho, x, model, t)
    aT = _at_density(_D(c.T, 1.0), rho, x, model).a.d
    A = R * c.T * t.a
    H = R * c.T * (-c.T * aT + t.Z - 1.0)
    SVT = -R * (t.a + c.T * aT)
    SPT = SVT + R * log(t.Z)
    mass = sum(x[i] * masses[i] for i in eachindex(x)) * 1.0e-3
    if !(all(isfinite, lnphi) &&
         all(isfinite, (rho, A, H, SVT, SPT, mass)))
        return _state_failure(length(x), "nonfinite thermodynamic derivative")
    end
    return (
        rho_mol_m3=rho, rho_kg_m3=rho * mass, Z=t.Z, eta=eta,
        Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=SVT,
        Sres_VT_J_mol_K=SVT, Sres_PT_J_mol_K=SPT,
        lnphi=lnphi, converged=true, message="converged")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Density may be zero.
Returns P_Pa, Z, Ares_J_mol, converged, and a diagnostic message.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, model = _model(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, model)
    if !_context_ok(c)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                converged=false, message="parameters overflow the numerical kernel")
    end
    eta = rho / c.rho_per_eta
    eta < _ETA_MAX ||
        throw(DomainError(eta, "density exceeds the physical packing-fraction limit"))
    t = _at_eta(c, eta)
    ok = all(isfinite, (t.P, t.Z, t.a))
    return (
        P_Pa=ok ? t.P : NaN, Z=ok ? t.Z : NaN,
        Ares_J_mol=ok ? R * T * t.a : NaN,
        converged=ok, message=ok ? "converged" : "nonfinite pressure calculation")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "stable", "vapor", or "liquid". Stable compares homogeneous
roots at the specified composition. Sres_J_mol_K uses the fixed-volume
residual convention of the supplied public table; Sres_PT_J_mol_K uses
the pressure-reference convention in Gross and Sadowski A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    selector = _phase(phase)
    xx, model = _model(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    c = _prepare(T, xx, model)
    _context_ok(c) ||
        return _state_failure(length(xx), "parameters overflow the numerical kernel")
    roots = _density_roots(c, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no admissible density root converged")
    eta = if selector == "vapor"
        first(roots)
    elseif selector == "liquid"
        last(roots)
    else
        gs = [_gibbs(_at_eta(c, e)) for e in roots]
        roots[argmin(gs)]
    end
    return _state_at(c, eta, xx, model, masses)
end

# For a pure composition this is saturation. For a mixed composition
# this congruent-composition Gibbs crossing is only a bubble initializer.
function _coexistence_seed(c, spins)
    length(spins) >= 2 || return nothing
    for i in 1:(length(spins) - 1)
        e1, e2 = spins[i], spins[i + 1]
        _slope(c, (e1 + e2) / 2.0) < 0.0 || continue
        pmax = _pressure(c, e1)
        pmin = _pressure(c, e2)
        isfinite(pmax) && isfinite(pmin) && pmax > max(pmin, 0.0) || continue
        width = pmax - max(pmin, 0.0)
        plo = pmin > 0.0 ? pmin + 1.0e-7 * width :
              max(pmax * 1.0e-10, floatmin(Float64))
        phi = pmax - 1.0e-7 * width
        0.0 < plo < phi || continue
        function difference(q)
            p = exp(q)
            roots = _density_roots(c, p, spins)
            length(roots) >= 2 || return NaN
            last(roots) > first(roots) * (1.0 + 1.0e-7) || return NaN
            return _gibbs(_at_eta(c, last(roots))) -
                   _gibbs(_at_eta(c, first(roots)))
        end
        qs = collect(range(log(plo), log(phi); length=40))
        previous_q = NaN
        previous_f = NaN
        for q in qs
            f = difference(q)
            if isfinite(f)
                candidate = NaN
                if abs(f) <= 1.0e-10
                    candidate = q
                elseif isfinite(previous_f) && signbit(f) != signbit(previous_f)
                    candidate = _bisect(difference, previous_q, q;
                                        ftol=1.0e-10, xtol=1.0e-12)
                end
                if isfinite(candidate)
                    p = exp(candidate)
                    rr = _density_roots(c, p, spins)
                    if length(rr) >= 2 && abs(difference(candidate)) <= 1.0e-8
                        return (P=p, etaL=last(rr), etaV=first(rr))
                    end
                end
                previous_q = q
                previous_f = f
            else
                previous_q = NaN
                previous_f = NaN
            end
        end
    end
    return nothing
end

function _fractions(s)
    z = exp(-abs(s))
    if s >= 0.0
        return [1.0 / (1.0 + z), z / (1.0 + z)]
    else
        return [z / (1.0 + z), 1.0 / (1.0 + z)]
    end
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message, fugacity_log_residual=[NaN, NaN])
end

function _bubble_eval(T, x, model, cL, spinsL, q, s, cache)
    isfinite(q) && isfinite(s) && abs(q) < 690.0 && abs(s) < 690.0 ||
        return nothing
    P = exp(q)
    y = _fractions(s)
    if !haskey(cache, s)
        length(cache) > 128 && empty!(cache)
        cV = _prepare(T, y, model)
        _context_ok(cV) || return nothing
        cache[s] = (cV, _stationary_points(cV))
    end
    cV, spinsV = cache[s]
    rrL = _density_roots(cL, P, spinsL)
    rrV = _density_roots(cV, P, spinsV)
    isempty(rrL) || isempty(rrV) ? (return nothing) : nothing
    etaL = last(rrL)
    etaV = first(rrV)
    rhoL = etaL * cL.rho_per_eta
    rhoV = etaV * cV.rho_per_eta
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    tL = _at_eta(cL, etaL)
    tV = _at_eta(cV, etaV)
    lpL = _lnphi_at(T, rhoL, x, model, tL)
    lpV = _lnphi_at(T, rhoV, y, model, tV)
    all(isfinite, lpL) && all(isfinite, lpV) || return nothing
    f = [log(x[i]) + lpL[i] - log(y[i]) - lpV[i] for i in 1:2]
    all(isfinite, f) || return nothing
    return (P=P, y=y, rhoL=rhoL, rhoV=rhoV, f=f)
end

function _residual_derivative(plus, minus, base, h)
    if plus !== nothing && minus !== nothing
        return [(plus.f[i] - minus.f[i]) / (2.0 * h) for i in 1:2]
    elseif plus !== nothing
        return [(plus.f[i] - base.f[i]) / h for i in 1:2]
    elseif minus !== nothing
        return [(base.f[i] - minus.f[i]) / h for i in 1:2]
    end
    return nothing
end

function _bubble_attempt(T, x, model, cL, spinsL, q, s, cache)
    h = 1.0e-4
    for iteration in 1:45
        base = _bubble_eval(T, x, model, cL, spinsL, q, s, cache)
        base === nothing && return nothing
        normf = maximum(abs, base.f)
        normf <= 1.0e-8 && return base
        pq = _bubble_eval(T, x, model, cL, spinsL, q + h, s, cache)
        mq = _bubble_eval(T, x, model, cL, spinsL, q - h, s, cache)
        ps = _bubble_eval(T, x, model, cL, spinsL, q, s + h, cache)
        ms = _bubble_eval(T, x, model, cL, spinsL, q, s - h, cache)
        jq = _residual_derivative(pq, mq, base, h)
        js = _residual_derivative(ps, ms, base, h)
        jq === nothing || js === nothing ? (return nothing) : nothing
        all(isfinite, jq) && all(isfinite, js) || return nothing
        j11, j21 = jq
        j12, j22 = js
        f1, f2 = base.f
        det = j11 * j22 - j12 * j21
        directions = Tuple{Float64, Float64}[]
        if abs(det) > 1.0e-12 * max(1.0, abs(j11 * j22), abs(j12 * j21))
            push!(directions, ((-f1 * j22 + f2 * j12) / det,
                               (j21 * f1 - j11 * f2) / det))
        end
        # Damped least-squares directions are fallbacks for a singular
        # Jacobian or a Newton step that crosses a phase boundary.
        trace = j11^2 + j12^2 + j21^2 + j22^2
        for factor in (1.0e-4, 1.0e-2)
            lambda = factor * max(1.0, trace)
            a = j11^2 + j21^2 + lambda
            b = j11 * j12 + j21 * j22
            d = j12^2 + j22^2 + lambda
            r1 = -(j11 * f1 + j21 * f2)
            r2 = -(j12 * f1 + j22 * f2)
            determinant = a * d - b^2
            if determinant > 0.0
                push!(directions, ((r1 * d - r2 * b) / determinant,
                                   (a * r2 - b * r1) / determinant))
            end
        end
        accepted = false
        for direction in directions
            dq, ds = direction
            isfinite(dq) && isfinite(ds) || continue
            scale = max(1.0, abs(dq) / 2.0, abs(ds) / 4.0)
            dq /= scale
            ds /= scale
            alpha = 1.0
            for line_iteration in 1:12
                nextq, nexts = q + alpha * dq, s + alpha * ds
                trial = _bubble_eval(T, x, model, cL, spinsL, nextq, nexts, cache)
                if trial !== nothing &&
                   maximum(abs, trial.f) < normf * (1.0 - 1.0e-4 * alpha)
                    q, s = nextq, nexts
                    accepted = true
                    break
                end
                alpha /= 2.0
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble equilibrium. Pure endpoints are handled as
saturation calculations. Numerical failure is returned with converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, model = _model(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    cL = _prepare(T, x, model)
    _context_ok(cL) ||
        return _bubble_failure("parameters overflow the numerical kernel")
    spinsL = _stationary_points(cL)
    congruent = _coexistence_seed(cL, spinsL)

    if x[1] == 0.0 || x[2] == 0.0
        congruent === nothing &&
            return _bubble_failure("no pure-component saturation point converged")
        return (
            P_Pa=congruent.P, y_vapor=copy(x),
            rho_liquid_mol_m3=congruent.etaL * cL.rho_per_eta,
            rho_vapor_mol_m3=congruent.etaV * cL.rho_per_eta,
            converged=true, message="pure-component saturation converged",
            fugacity_log_residual=[0.0, 0.0])
    end

    pureP = fill(NaN, 2)
    for i in 1:2
        xp = i == 1 ? [1.0, 0.0] : [0.0, 1.0]
        cp = _prepare(T, xp, model)
        if _context_ok(cp)
            seed = _coexistence_seed(cp, _stationary_points(cp))
            seed !== nothing && (pureP[i] = seed.P)
        end
    end

    starts = Tuple{Float64, Float64}[]
    s0 = log(x[1]) - log(x[2]) +
         2.0 * (model.epsilon[2] * model.m[2] -
                model.epsilon[1] * model.m[1]) / T
    if all(isfinite, pureP)
        p0 = sum(x[i] * pureP[i] for i in 1:2)
        s0 = log(x[1]) + log(pureP[1]) - log(x[2]) - log(pureP[2])
        push!(starts, (log(p0), s0))
    end
    if congruent !== nothing
        for shift in (0.0, 3.0, -3.0, 8.0, -8.0)
            push!(starts, (log(congruent.P), s0 + shift))
        end
    end
    pscale = R * T * cL.rho_per_eta
    for exponent in range(-6.0, -0.3; length=12)
        p = pscale * 10.0^exponent
        if isfinite(p) && p > 0.0
            for shift in (0.0, 4.0, -4.0)
                push!(starts, (log(p), s0 + shift))
            end
        end
    end

    cache = Dict{Float64, Any}()
    for (q, s) in starts
        result = _bubble_attempt(T, x, model, cL, spinsL, q, s, cache)
        if result !== nothing && maximum(abs, result.f) <= 1.0e-8 &&
           result.rhoL > result.rhoV * (1.0 + 1.0e-7)
            y = result.y ./ sum(result.y)
            return (
                P_Pa=result.P, y_vapor=y,
                rho_liquid_mol_m3=result.rhoL,
                rho_vapor_mol_m3=result.rhoV,
                converged=true, message="bubble equilibrium converged",
                fugacity_log_residual=copy(result.f))
        end
    end
    return _bubble_failure("no distinct liquid-vapor bubble equilibrium converged")
end

end