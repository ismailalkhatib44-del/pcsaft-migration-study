module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10

# Gross and Sadowski (2001), Table 1; indices correspond to powers 0:6.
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

# Internal first-order forward differentiation. No numerical differencing
# is used for thermodynamic derivatives.
struct _D <: Real
    v::Float64
    d::Float64
end

Base.zero(::Type{_D}) = _D(0.0, 0.0)
Base.zero(::_D) = zero(_D)
Base.one(::Type{_D}) = _D(1.0, 0.0)
Base.one(::_D) = one(_D)

Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d)
Base.:-(a::Real, b::_D) = _D(a - b.v, -b.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_D, b::Real) = _D(a.v * b, a.d * b)
Base.:*(a::Real, b::_D) = b * a
Base.:/(a::_D, b::_D) = begin
    v = a.v / b.v
    _D(v, (a.d - v * b.d) / b.v)
end
Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
Base.:/(a::Real, b::_D) = begin
    v = a / b.v
    _D(v, -v * b.d / b.v)
end
Base.:^(a::_D, n::Integer) = begin
    n == 0 && return one(_D)
    n == 1 && return a
    _D(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::_D) = begin
    v = exp(a.v)
    _D(v, v * a.d)
end
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    out = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numeric values"))
    end
    all(isfinite, out) ||
        throw(ArgumentError("$label must contain finite values"))
    return out
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    f = Float64(v)
    (isfinite(f) && f > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return f
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("all component vectors must have equal length"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$label values must be positive"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, _Parameters(mm, ss, ee, kk)
end

function _masses(v, n)
    masses = _vector(v, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(t -> t > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

# eta = b * molar_density. This context is also differentiated with
# unconstrained mole fractions when computing chemical potentials.
function _context(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    c0 = zero(T + x[1])
    c1 = zero(c0)
    c2 = zero(c0)
    c3 = zero(c0)
    for i in 1:n
        xm = x[i] * p.m[i]
        c0 = c0 + xm
        c1 = c1 + xm * d[i]
        c2 = c2 + xm * d[i]^2
        c3 = c3 + xm * d[i]^3
    end
    f1 = (c0 - 1.0) / c0
    f2 = f1 * (c0 - 2.0) / c0
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    e1 = zero(c0)
    e2 = zero(c0)
    for i in 1:n, j in 1:n
        sij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 = e1 + weight * eij
        e2 = e2 + weight * eij^2
    end
    return (
        T = T,
        b = NUMBER_DENSITY_FACTOR * (pi / 6.0) * c3,
        c3 = c3,
        mbar = c0,
        L = c1 * c2 / (c0 * c3),
        Q = c2^3 / (c0 * c3^2),
        t = [0.5 * d[i] * c2 / c3 for i in 1:n],
        w = [x[i] * (p.m[i] - 1.0) for i in 1:n],
        ac = ac,
        bc = bc,
        E1 = e1,
        E2 = e2
    )
end

function _check_context(c)
    values = (c.T, c.b, c.c3, c.mbar, c.L, c.Q, c.E1, c.E2)
    (all(isfinite, values) && c.b > 0.0 &&
     all(isfinite, c.ac) && all(isfinite, c.bc) &&
     all(isfinite, c.t)) ||
        throw(DomainError(values, "parameters exceed the numerical range"))
    return c
end

# Simultaneous Horner evaluation of a polynomial and its derivative.
function _poly(coeff, eta)
    v = coeff[7]
    dv = zero(v + eta)
    for i in 6:-1:1
        dv = dv * eta + v
        v = v * eta + coeff[i]
    end
    return v, dv
end

# Reduced residual Helmholtz energy and total compressibility factor.
# Moment ratios remove the apparent zero-density singularities in A.6.
function _at_eta(c, eta)
    q = 1.0 - eta
    ahs = 3.0 * c.L * eta / q +
          c.Q * eta / q^2 +
          (c.Q - 1.0) * log1p(-eta)
    zhs = eta / q + 3.0 * c.L * eta / q^2 +
          c.Q * eta^2 * (3.0 - eta) / q^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.t)
        t = c.t[i]
        u = 3.0 * t * eta / q + 2.0 * t^2 * eta^2 / q^2
        logg = -log1p(-eta) + log1p(u)
        eta_logg_derivative = eta / q +
            (3.0 * t * eta / q^2 + 4.0 * t^2 * eta^2 / q^3) /
            (1.0 + u)
        ahc = ahc - c.w[i] * logg
        zhc = zhc - c.w[i] * eta_logg_derivative
    end

    F = (8.0 * eta - 2.0 * eta^2) / q^4
    G = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (q * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + c.mbar * F + (1.0 - c.mbar) * G)
    Fp = (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5
    Gp = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (q * (2.0 - eta))^3
    C2 = -C1^2 * (c.mbar * Fp + (1.0 - c.mbar) * Gp)

    I1, I1p = _poly(c.ac, eta)
    I2, I2p = _poly(c.bc, eta)
    number_density_A3 = 6.0 * eta / (pi * c.c3)
    adisp = -2.0 * pi * number_density_A3 * I1 * c.E1 -
             pi * number_density_A3 * c.mbar * C1 * I2 * c.E2
    zdisp = -2.0 * pi * number_density_A3 *
             (I1 + eta * I1p) * c.E1 -
             pi * number_density_A3 * c.mbar *
             (C1 * (I2 + eta * I2p) + C2 * eta * I2) * c.E2
    return (a = ahc + adisp, Z = 1.0 + zhc + zdisp)
end

function _ares(T, rho, x, p)
    c = _context(T, x, p)
    return _at_eta(c, rho * c.b).a
end

# Derivative of the dimensionless pressure eta*Z with respect to eta.
function _dp(c, eta)
    z = _at_eta(c, _D(eta, 1.0)).Z
    return z.v + eta * z.d
end

_pnorm(c, eta) = eta * _at_eta(c, eta).Z

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("internal root bracket has no sign change"))
    for _ in 1:85
        mid = 0.5 * (lo + hi)
        fm = f(mid)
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
    return 0.5 * (lo + hi)
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for _ in 1:65
        hi - lo <= 1.0e-12 && break
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Locate mechanically stable density intervals. Refinement of sampled
# slope extrema also catches narrow spinodal pairs near a critical point.
function _intervals(c)
    grid = vcat([0.0],
                [10.0^v for v in range(-14.0, -2.0; length = 65)],
                collect(range(0.01, ETA_MAX; length = 385)))
    sort!(grid)
    unique!(grid)
    h = eta -> _dp(c, eta)
    slopes = [h(eta) for eta in grid]
    all(isfinite, slopes) || return Tuple{Float64,Float64}[]
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0
            push!(turns, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(turns, _bisect(h, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        left, center, right = slopes[i - 1], slopes[i], slopes[i + 1]
        if min(left, center, right) > 0.0 &&
           center < left && center < right
            v = _golden_minimum(h, grid[i - 1], grid[i + 1])
            if h(v) < 0.0
                push!(turns, _bisect(h, grid[i - 1], v))
                push!(turns, _bisect(h, v, grid[i + 1]))
            end
        elseif max(left, center, right) < 0.0 &&
               center > left && center > right
            v = _golden_minimum(eta -> -h(eta),
                                grid[i - 1], grid[i + 1])
            if h(v) > 0.0
                push!(turns, _bisect(h, grid[i - 1], v))
                push!(turns, _bisect(h, v, grid[i + 1]))
            end
        end
    end
    sort!(turns)
    boundaries = [0.0]
    for v in turns
        if v > boundaries[end] + 1.0e-11 && v < ETA_MAX - 1.0e-11
            push!(boundaries, v)
        end
    end
    push!(boundaries, ETA_MAX)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(boundaries) - 1)
        lo, hi = boundaries[i], boundaries[i + 1]
        if h(0.5 * (lo + hi)) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

function _root_eta(c, target, lo, hi)
    eta = lo < target < hi ? target : 0.5 * (lo + hi)
    best, besterr = eta, Inf
    for _ in 1:100
        st = _at_eta(c, _D(eta, 1.0))
        f = eta * st.Z.v - target
        df = st.Z.v + eta * st.Z.d
        if abs(f) < besterr
            best, besterr = eta, abs(f)
        end
        scale = max(abs(target), abs(eta), 1.0e-300)
        abs(f) <= 2.0e-13 * scale && return eta
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        hi - lo <= 8.0 * eps(Float64) * scale && break
        trial = eta - f / df
        eta = isfinite(trial) && lo < trial < hi ?
              trial : 0.5 * (lo + hi)
    end
    scale = max(abs(target), abs(best), 1.0e-300)
    return besterr <= 2.0e-10 * scale ? best : NaN
end

function _rootset(c, P, intervals)
    target = P * c.b / (R * c.T)
    roots = Float64[]
    for (lo, hi) in intervals
        pl, ph = _pnorm(c, lo), _pnorm(c, hi)
        if isfinite(pl) && isfinite(ph) && pl <= target <= ph
            eta = _root_eta(c, target, lo, hi)
            if isfinite(eta) && eta > 0.0 && _dp(c, eta) > 0.0
                push!(roots, eta)
            end
        end
    end
    sort!(roots)
    return roots
end

# Using the specified pressure in Z avoids taking log of a pressure
# reconstructed by cancellation at a very dilute saturation pressure.
function _lnphi(c, p, x, eta, P)
    rho = eta / c.b
    a = _at_eta(c, eta).a
    Z = P / (rho * R * c.T)
    common = a + Z - 1.0 - log(Z)
    length(x) == 1 && return [common]
    gradient = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xd = [_D(x[j], j == k ? 1.0 : 0.0) for j in eachindex(x)]
        gradient[k] = _ares(c.T, rho, xd, p).d
    end
    projected = sum(x .* gradient)
    return [common + gradient[k] - projected for k in eachindex(x)]
end

function _state_failure(n, message)
    return (
        rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, Z = NaN,
        Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN, Gres_J_mol = NaN,
        lnphi = fill(NaN, n), converged = false, message = message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at fixed molar density. Density may be zero.
An evaluation inside a mechanically unstable interval is still a valid
fixed-density EOS evaluation; no phase selection is performed.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _check_context(_context(T, xx, p))
    eta = c.b * rho
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "density exceeds the fluid packing domain"))
    st = _at_eta(c, eta)
    P = rho * R * T * st.Z
    A = R * T * st.a
    ok = all(isfinite, (P, st.Z, A))
    return (
        P_Pa = P, Z = st.Z, Ares_J_mol = A,
        converged = ok,
        message = ok ? "" : "nonfinite EOS evaluation"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. "vapor" selects the lowest
density, "liquid" the highest, and "stable" the smallest residual Gibbs
energy among homogeneous roots at this composition.

Sres_J_mol_K is the entropy departure at the same T and molar density,
matching the supplied public table. Sres_TP_J_mol_K additionally supplies
the departure at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _check_context(_context(T, xx, p))
    roots = _rootset(c, P, _intervals(c))
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root")
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = [begin
            rho = v / c.b
            z = P / (rho * R * T)
            _at_eta(c, v).a + z - 1.0 - log(z)
        end for v in roots]
        roots[argmin(gibbs)]
    end
    rho = eta / c.b
    st = _at_eta(c, eta)
    Z = P / (rho * R * T)
    aT = _ares(_D(T, 1.0), rho, xx, p).d
    A = R * T * st.a
    H = R * T * (-T * aT + Z - 1.0)
    S = R * (-st.a - T * aT)
    STP = S + R * log(Z)
    G = R * T * (st.a + Z - 1.0 - log(Z))
    lp = _lnphi(c, p, xx, eta, P)
    ok = all(isfinite, (rho, Z, A, H, S, STP, G)) && all(isfinite, lp)
    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * sum(xx .* masses) * 1.0e-3,
        Z = Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        Sres_TP_J_mol_K = STP,
        Gres_J_mol = G,
        lnphi = lp,
        pressure_residual_Pa = rho * R * T * st.Z - P,
        converged = ok,
        message = ok ? "" : "nonfinite thermodynamic property"
    )
end

function _bubble_failure(message)
    return (
        P_Pa = NaN, y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        converged = false, message = message
    )
end

# Pure-fluid endpoint saturation from equality of residual chemical
# potentials, bracketed within overlapping liquid/vapor pressure ranges.
function _pure_saturation(T, p)
    x = [1.0]
    c = _check_context(_context(T, x, p))
    intervals = _intervals(c)
    length(intervals) >= 2 || return nothing
    vl, vh = first(intervals)
    ll, lh = last(intervals)
    ll > vh || return nothing
    lower = max(0.0, _pnorm(c, ll), _pnorm(c, vl))
    upper = min(_pnorm(c, vh), _pnorm(c, lh))
    (isfinite(upper) && upper > lower && upper > 0.0) || return nothing
    scale = R * T / c.b
    high = upper - 1.0e-8 * (upper - lower)
    low = lower > 0.0 ? lower + 1.0e-8 * (upper - lower) :
          high * 1.0e-8
    loghi, loglo = log(scale * high), log(scale * low)

    function trial(logP)
        P = exp(logP)
        roots = _rootset(c, P, intervals)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        rl, rv = el / c.b, ev / c.b
        rl > rv * (1.0 + 1.0e-7) || return nothing
        fl = _lnphi(c, p, x, el, P)[1]
        fv = _lnphi(c, p, x, ev, P)[1]
        isfinite(fl - fv) || return nothing
        return (F = fl - fv, P = P, rl = rl, rv = rv)
    end

    a, b = trial(loglo), trial(loghi)
    (a === nothing || b === nothing) && return nothing
    if lower == 0.0
        for _ in 1:120
            signbit(a.F) != signbit(b.F) && break
            loglo -= log(100.0)
            loglo > -700.0 || return nothing
            a = trial(loglo)
            a === nothing && return nothing
        end
    end
    abs(a.F) < 1.0e-9 && return a
    abs(b.F) < 1.0e-9 && return b
    signbit(a.F) != signbit(b.F) || return nothing
    for _ in 1:100
        mid = 0.5 * (loglo + loghi)
        v = trial(mid)
        v === nothing && return nothing
        abs(v.F) < 1.0e-9 && return v
        if signbit(v.F) == signbit(a.F)
            loglo, a = mid, v
        else
            loghi, b = mid, v
        end
        if loghi - loglo < 1.0e-11
            return abs(v.F) < 3.0e-8 ? v : nothing
        end
    end
    return nothing
end

function _vapor_composition(t)
    if t >= 0.0
        e = exp(-t)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(t)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_trial(logP, t, T, x, p, lc, li)
    (-700.0 < logP < 700.0 && -700.0 < t < 700.0) || return nothing
    P = exp(logP)
    y = _vapor_composition(t)
    lr = _rootset(lc, P, li)
    isempty(lr) && return nothing
    vc = _context(T, y, p)
    vr = _rootset(vc, P, _intervals(vc))
    isempty(vr) && return nothing
    el, ev = last(lr), first(vr)
    rl, rv = el / lc.b, ev / vc.b
    # Exclude the ever-present trivial solution y=x on the same root.
    rl > rv * (1.0 + 1.0e-7) || return nothing
    fl = _lnphi(lc, p, x, el, P)
    fv = _lnphi(vc, p, y, ev, P)
    F = (log(x[1]) + fl[1] - log(y[1]) - fv[1],
         log(x[2]) + fl[2] - log(y[2]) - fv[2])
    all(isfinite, F) || return nothing
    return (F = F, P = P, y = y, rl = rl, rv = rv)
end

_resnorm(v) = max(abs(v.F[1]), abs(v.F[2]))

# The two equilibrium equations are solved in log pressure and vapor
# log odds. Numerical differences here are solver Jacobians only.
function _bubble_newton(lp, t, T, x, p, lc, li, lpmax)
    lp < lpmax || return nothing
    current = _bubble_trial(lp, t, T, x, p, lc, li)
    current === nothing && return nothing
    h = 1.0e-4
    for _ in 1:65
        norm = _resnorm(current)
        norm < 1.0e-9 && return current
        J = zeros(2, 2)
        for axis in 1:2
            plus = axis == 1 ?
                _bubble_trial(lp + h, t, T, x, p, lc, li) :
                _bubble_trial(lp, t + h, T, x, p, lc, li)
            minus = axis == 1 ?
                _bubble_trial(lp - h, t, T, x, p, lc, li) :
                _bubble_trial(lp, t - h, T, x, p, lc, li)
            if plus !== nothing && minus !== nothing
                for i in 1:2
                    J[i, axis] = (plus.F[i] - minus.F[i]) / (2.0 * h)
                end
            elseif plus !== nothing
                for i in 1:2
                    J[i, axis] = (plus.F[i] - current.F[i]) / h
                end
            elseif minus !== nothing
                for i in 1:2
                    J[i, axis] = (current.F[i] - minus.F[i]) / h
                end
            else
                return nothing
            end
        end
        det = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        (isfinite(det) && abs(det) > 1.0e-12) || return nothing
        f1, f2 = current.F
        dp = (J[1, 2] * f2 - J[2, 2] * f1) / det
        dt = (J[2, 1] * f1 - J[1, 1] * f2) / det
        all(isfinite, (dp, dt)) || return nothing
        limit = max(1.0, abs(dp) / 2.0, abs(dt) / 6.0)
        dp /= limit
        dt /= limit
        accepted = false
        step = 1.0
        for _ in 1:14
            newlp, newt = lp + step * dp, t + step * dt
            if newlp < lpmax
                trial = _bubble_trial(newlp, newt, T, x, p, lc, li)
                if trial !== nothing &&
                   _resnorm(trial) < norm * (1.0 - 1.0e-4 * step)
                    lp, t, current = newlp, newt, trial
                    accepted = true
                    break
                end
            end
            step *= 0.5
        end
        if !accepted
            return norm < 3.0e-8 ? current : nothing
        end
    end
    return _resnorm(current) < 3.0e-8 ? current : nothing
end

function _add_seed!(seeds, lp, t, lpmax)
    (isfinite(lp) && isfinite(t) && -700.0 < lp < lpmax) || return
    t = clamp(t, -650.0, 650.0)
    for (a, b) in seeds
        abs(a - lp) < 0.05 && abs(b - t) < 0.1 && return
    end
    push!(seeds, (lp, t))
    return
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a distinct liquid/vapor equilibrium for a binary liquid composition.
Pure-composition endpoints are handled by a pure-fluid saturation solve.
Failure, including absence of a subcritical bubble point, returns
converged=false. This is a VLE calculation, not a liquid-liquid flash.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        pp = _Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]],
                         zeros(1, 1))
        v = _pure_saturation(T, pp)
        v === nothing &&
            return _bubble_failure("no distinct pure-fluid saturation found")
        return (
            P_Pa = v.P, y_vapor = copy(x),
            rho_liquid_mol_m3 = v.rl, rho_vapor_mol_m3 = v.rv,
            fugacity_log_residual = abs(v.F),
            converged = true, message = ""
        )
    end

    lc = _check_context(_context(T, x, p))
    li = _intervals(lc)
    isempty(li) &&
        return _bubble_failure("no mechanically stable liquid density interval")
    pscale = R * T / lc.b
    pmax = pscale * _pnorm(lc, last(li)[2])
    (isfinite(pmax) && pmax > 0.0) ||
        return _bubble_failure("no positive-pressure liquid domain")
    lpmax = min(699.0, log(pmax))
    tbase = log(x[1]) - log(x[2])
    seeds = Tuple{Float64,Float64}[]

    # Low-pressure liquid fugacities give an EOS-based ideal-vapor estimate.
    # Additional pressures and compositions supply independent starts.
    pressure_guesses = [pscale * v for v in
                        (1.0e-7, 1.0e-5, 1.0e-3, 1.0e-2, 0.1, 0.3, 1.0)]
    pminimum = pscale * _pnorm(lc, last(li)[1])
    if pminimum > 0.0
        pushfirst!(pressure_guesses, pminimum * 1.05)
    end
    for eta in (0.25, 0.35, 0.45, 0.55, 0.65)
        v = pscale * _pnorm(lc, eta)
        v > 0.0 && push!(pressure_guesses, v)
    end
    for P in pressure_guesses
        (isfinite(P) && 0.0 < P < pmax) || continue
        lr = _rootset(lc, P, li)
        isempty(lr) && continue
        lp = log(P)
        fl = _lnphi(lc, p, x, last(lr), P)
        a1, a2 = log(x[1]) + fl[1], log(x[2]) + fl[2]
        maxa = max(a1, a2)
        logsum = maxa + log(exp(a1 - maxa) + exp(a2 - maxa))
        _add_seed!(seeds, lp + logsum, a1 - a2, lpmax)
        _add_seed!(seeds, lp, a1 - a2, lpmax)
        _add_seed!(seeds, lp, tbase, lpmax)
        _add_seed!(seeds, lp, tbase + 4.0, lpmax)
        _add_seed!(seeds, lp, tbase - 4.0, lpmax)
    end
    for (lp, t) in seeds
        v = _bubble_newton(lp, t, T, x, p, lc, li, lpmax)
        if v !== nothing
            y = v.y ./ sum(v.y)
            return (
                P_Pa = v.P, y_vapor = y,
                rho_liquid_mol_m3 = v.rl,
                rho_vapor_mol_m3 = v.rv,
                fugacity_log_residual = _resnorm(v),
                converged = true, message = ""
            )
        end
    end
    return _bubble_failure(
        "no distinct liquid/vapor equilibrium converged from the EOS-based starts")
end

end