module FrozenPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_MAX * (1.0 - 1e-10)
const NUMBER_DENSITY_FACTOR = N_A * 1e-30

# Gross and Sadowski (2001), Table 1. Indices correspond to powers 0:6.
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

# Small, internal first-order forward differentiation implementation.
# Derivative vectors have a common dimension within an evaluation.
struct _D
    v::Float64
    d::Vector{Float64}
end

function _seed(v, dimension, index)
    d = zeros(Float64, dimension)
    d[index] = 1.0
    return _D(Float64(v), d)
end

Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d .+ b.d)
Base.:+(a::_D, b::Real) = _D(a.v + Float64(b), a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, .-a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d .- b.d)
Base.:-(a::_D, b::Real) = _D(a.v - Float64(b), a.d)
Base.:-(a::Real, b::_D) = _D(Float64(a) - b.v, .-b.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, b.v .* a.d .+ a.v .* b.d)
Base.:*(a::_D, b::Real) = _D(a.v * Float64(b), Float64(b) .* a.d)
Base.:*(a::Real, b::_D) = b * a

function Base.:/(a::_D, b::_D)
    v = a.v / b.v
    return _D(v, (a.d .- v .* b.d) ./ b.v)
end

Base.:/(a::_D, b::Real) = _D(a.v / Float64(b), a.d ./ Float64(b))

function Base.:/(a::Real, b::_D)
    v = Float64(a) / b.v
    return _D(v, (-v / b.v) .* b.d)
end

function Base.:^(a::_D, n::Integer)
    if n == 0
        return _D(1.0, zeros(Float64, length(a.d)))
    end
    return _D(a.v^n, (n * a.v^(n - 1)) .* a.d)
end

function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, v .* a.d)
end

Base.log(a::_D) = _D(log(a.v), a.d ./ a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d ./ (1.0 + a.v))

function _scalar(v, label; allow_zero=false)
    a = try
        Float64(v)
    catch
        throw(ArgumentError("$label must be a real scalar"))
    end
    if !isfinite(a) || (allow_zero ? a < 0.0 : a <= 0.0)
        rule = allow_zero ? "finite and nonnegative" : "finite and positive"
        throw(ArgumentError("$label must be $rule"))
    end
    return a
end

function _vector(v, label)
    if !(v isa AbstractVector || v isa Tuple)
        throw(ArgumentError("$label must be a vector or tuple"))
    end
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numbers"))
    end
    all(isfinite, a) || throw(ArgumentError("$label must contain finite numbers"))
    return a
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij; mass=nothing)
    T = _scalar(T_K, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one or two components are supported"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1e-8) ||
        throw(ArgumentError("composition must sum to one within 1e-8"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("parameter vectors must match composition length"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0.0, ee) ||
        throw(ArgumentError("epsilon_K entries must be nonnegative"))

    (kij isa AbstractMatrix && size(kij) == (n, n)) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    K = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            tol = 1e-12 * max(1.0, abs(K[i, j]), abs(K[j, i]))
            abs(K[i, j] - K[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * K[i, j] + 0.5 * K[j, i]
            K[i, j] = v
            K[j, i] = v
        end
    end

    M = mass === nothing ? Float64[] : _vector(mass, "molar_mass_g_mol")
    if mass !== nothing
        length(M) == n ||
            throw(ArgumentError("molar masses must match composition length"))
        all(t -> t > 0.0, M) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return (T=T, x=xx, m=mm, s=ss, e=ee, K=K, M=M)
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return a, b
end

function _poly(coeff, eta)
    v = coeff[7]
    for i in 6:-1:1
        v = v * eta + coeff[i]
    end
    return v
end

# d(eta * polynomial)/d eta.
function _weighted_poly(coeff, eta)
    v = 7.0 * coeff[7]
    for i in 6:-1:1
        v = v * eta + i * coeff[i]
    end
    return v
end

function _C1(eta, mbar)
    u = 1.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    return 1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)
end

# The negative sign follows directly by differentiating C1 = 1 / denominator.
function _C2(eta, mbar, C1)
    u = 1.0 - eta
    fp = (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5
    gp = (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
         (u * (2.0 - eta))^3
    return -C1^2 * (mbar * fp + (1.0 - mbar) * gp)
end

function _contact(eta, zeta2, length_scale)
    u = 1.0 - eta
    return 1.0 / u + 3.0 * length_scale * zeta2 / u^2 +
           2.0 * length_scale^2 * zeta2^2 / u^3
end

function _contact_rho_derivative(eta, zeta2, length_scale)
    u = 1.0 - eta
    return eta / u^2 +
           length_scale * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
           length_scale^2 * (4.0 * zeta2^2 / u^3 +
                            6.0 * zeta2^2 * eta / u^4)
end

# Reduced residual Helmholtz energy Ares / (N k T) = Ares_molar / (R T).
# No composition normalization occurs here: unconstrained x derivatives are needed.
# Moment ratios remove every division by density, including at rho = 0.
function _helmholtz(T, rho_mol, x, m, sigma, epsilon, K)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T)) for i in 1:n]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        w = x[i] * m[i]
        q0 = q0 + w
        q1 = q1 + w * d[i]
        q2 = q2 + w * d[i]^2
        q3 = q3 + w * d[i]^3
    end
    rho_number = rho_mol * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * rho_number * q3
    zeta2 = (pi / 6.0) * rho_number * q2
    u = 1.0 - eta
    ratioA = q1 * q2 / (q0 * q3)
    ratioB = q2^3 / (q0 * q3^2)
    ahs = 3.0 * ratioA * eta / u +
          ratioB * eta / u^2 + (ratioB - 1.0) * log1p(-eta)
    ahc = q0 * ahs
    for i in 1:n
        gii = _contact(eta, zeta2, 0.5 * d[i])
        ahc = ahc - x[i] * (m[i] - 1.0) * log(gii)
    end

    S1 = 0.0
    S2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * sigma[i] + 0.5 * sigma[j]
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - K[i, j])
        et = eij / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        S1 = S1 + w * et
        S2 = S2 + w * et^2
    end
    a, b = _coefficients(q0)
    I1 = _poly(a, eta)
    I2 = _poly(b, eta)
    C1 = _C1(eta, q0)
    adisp = -2.0 * pi * rho_number * I1 * S1 -
             pi * rho_number * q0 * C1 * I2 * S2
    return ahc + adisp
end

# Frozen-temperature context for pressure curves. All densities remain parameterized.
function _context(T, x, m, sigma, epsilon, K)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T)) for i in 1:n]
    q = ntuple(j -> begin
        v = 0.0
        for i in 1:n
            v += x[i] * m[i] * d[i]^(j - 1)
        end
        v
    end, 4)
    mbar = q[1]
    a, b = _coefficients(mbar)
    S1 = 0.0
    S2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * sigma[i] + 0.5 * sigma[j]
        et = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - K[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        S1 += w * et
        S2 += w * et^2
    end
    ratioA = q[2] * q[3] / (q[1] * q[4])
    ratioB = q[3]^3 / (q[1] * q[4]^2)
    scale = 6.0 / (pi * NUMBER_DENSITY_FACTOR * q[4])
    if !(all(isfinite, q) && all(isfinite, a) && all(isfinite, b) &&
         isfinite(S1) && isfinite(S2) && isfinite(ratioA) &&
         isfinite(ratioB) && isfinite(scale) && scale > 0.0)
        throw(DomainError(T, "parameters exceed the representable numerical range"))
    end
    return (T=T, x=x, m=m, s=sigma, e=epsilon, K=K, d=d, q=q,
            mb=mbar, a=a, b=b, S1=S1, S2=S2,
            ratioA=ratioA, ratioB=ratioB, scale=scale)
end

# Analytic pressure expression, A.25--A.31; generic in eta for differentiation.
function _Z(c, eta)
    u = 1.0 - eta
    zeta2 = eta * c.q[3] / c.q[4]
    Zhs = eta / u + 3.0 * c.ratioA * eta / u^2 +
          c.ratioB * eta^2 * (3.0 - eta) / u^3
    Zhc = c.mb * Zhs
    for i in eachindex(c.x)
        ell = 0.5 * c.d[i]
        gii = _contact(eta, zeta2, ell)
        rgii = _contact_rho_derivative(eta, zeta2, ell)
        Zhc = Zhc - c.x[i] * (c.m[i] - 1.0) * rgii / gii
    end
    rho_number = (6.0 / (pi * c.q[4])) * eta
    I2 = _poly(c.b, eta)
    D1 = _weighted_poly(c.a, eta)
    D2 = _weighted_poly(c.b, eta)
    C1 = _C1(eta, c.mb)
    C2 = _C2(eta, c.mb, C1)
    Zdisp = -2.0 * pi * rho_number * D1 * c.S1 -
             pi * rho_number * c.mb * (C1 * D2 + C2 * eta * I2) * c.S2
    return 1.0 + Zhc + Zdisp
end

_pressure(c, eta) = c.scale * eta * R * c.T * _Z(c, eta)

function _pdp(c, eta)
    v = _pressure(c, _D(Float64(eta), [1.0]))
    return v.v, v.d[1]
end

function _gradient(c, rho)
    n = length(c.x)
    dimension = n + 2
    td = _seed(c.T, dimension, 1)
    rd = _seed(rho, dimension, 2)
    xd = [_seed(c.x[i], dimension, i + 2) for i in 1:n]
    v = _helmholtz(td, rd, xd, c.m, c.s, c.e, c.K)
    return v.v, v.d[1], v.d[2], v.d[3:end]
end

function _chemical(c, eta)
    n = length(c.x)
    rho = c.scale * eta
    xd = [_seed(c.x[i], n, i) for i in 1:n]
    v = _helmholtz(c.T, rho, xd, c.m, c.s, c.e, c.K)
    Z = _Z(c, eta)
    weighted = dot(c.x, v.d)
    mu = [v.v + Z - 1.0 + v.d[i] - weighted for i in 1:n]
    return (a=v.v, Z=Z, mu=mu, rho=rho)
end

function _bisect(f, lo, hi; rtol=1e-12, atol=1e-14)
    fl = f(lo)
    fh = f(hi)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    (isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh)) ||
        throw(DomainError((lo, hi), "root is not bracketed"))
    for iteration in 1:120
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        isfinite(fm) || throw(DomainError(mid, "nonfinite root residual"))
        if fm == 0.0 || hi - lo <= atol + rtol * max(abs(lo), abs(hi))
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    return lo + 0.5 * (hi - lo)
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa = f(a)
    fb = f(b)
    for iteration in 1:60
        if fa <= fb
            hi = b
            b = a
            fb = fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return lo + 0.5 * (hi - lo)
end

function _distinct(values; rtol=1e-10)
    v = sort(Float64.(values))
    out = Float64[]
    for t in v
        if isempty(out) ||
           abs(t - out[end]) > rtol * max(abs(t), abs(out[end]), 1e-14)
            push!(out, t)
        end
    end
    return out
end

struct _Curve{C}
    c::C
    knots::Vector{Float64}
    p::Vector{Float64}
end

function _curve(c)
    grid = sort(unique(vcat(
        [0.0],
        exp.(collect(range(log(1e-14), log(0.12), length=180))),
        collect(range(0.001, ETA_SEARCH_MAX, length=440))
    )))
    slopes = [_pdp(c, t)[2] for t in grid]
    all(isfinite, slopes) ||
        throw(DomainError(c.T, "nonfinite pressure slope"))
    extra = Float64[]
    # Refine extrema of the slope to catch a narrow pair of spinodals.
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            t = _golden_minimum(z -> _pdp(c, z)[2], grid[i - 1], grid[i + 1])
            push!(extra, t)
        elseif slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            t = _golden_minimum(z -> -_pdp(c, z)[2], grid[i - 1], grid[i + 1])
            push!(extra, t)
        end
    end
    grid = sort(unique(vcat(grid, extra)))
    slopes = [_pdp(c, t)[2] for t in grid]
    knots = [0.0, ETA_SEARCH_MAX]
    for i in 1:(length(grid) - 1)
        dl = slopes[i]
        dh = slopes[i + 1]
        if dl == 0.0
            push!(knots, grid[i])
        elseif dh == 0.0
            push!(knots, grid[i + 1])
        elseif signbit(dl) != signbit(dh)
            t = _bisect(z -> _pdp(c, z)[2], grid[i], grid[i + 1])
            push!(knots, t)
        end
    end
    # A critical double zero need not change sign.
    scale = c.scale * R * c.T
    for t in extra
        abs(_pdp(c, t)[2]) <= 1e-9 * scale && push!(knots, t)
    end
    knots = _distinct(knots)
    pp = [_pressure(c, t) for t in knots]
    all(isfinite, pp) ||
        throw(DomainError(c.T, "nonfinite pressure curve"))
    return _Curve(c, knots, pp)
end

function _pressure_root(c, P, lo, hi)
    fl = _pressure(c, lo) - P
    fh = _pressure(c, hi) - P
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(DomainError(P, "pressure root is not bracketed"))
    ideal_eta = P / (c.scale * R * c.T)
    t = lo < ideal_eta < hi ? ideal_eta : lo + 0.5 * (hi - lo)
    for iteration in 1:120
        p, dp = _pdp(c, t)
        f = p - P
        isfinite(f) || throw(DomainError(t, "nonfinite pressure"))
        abs(f) <= 2e-11 * P && return t
        if signbit(f) == signbit(fl)
            lo = t
            fl = f
        else
            hi = t
        end
        if hi - lo <= 2e-13 * max(abs(lo), abs(hi), 1e-15)
            return lo + 0.5 * (hi - lo)
        end
        candidate = isfinite(dp) && dp != 0.0 ? t - f / dp : NaN
        margin = 0.02 * (hi - lo)
        t = isfinite(candidate) && lo + margin < candidate < hi - margin ?
            candidate : lo + 0.5 * (hi - lo)
    end
    return lo + 0.5 * (hi - lo)
end

function _roots(curve, P)
    c = curve.c
    roots = Float64[]
    for i in eachindex(curve.knots)
        if abs(curve.p[i] - P) <= 2e-11 * P && curve.knots[i] > 0.0
            push!(roots, curve.knots[i])
        end
    end
    for i in 1:(length(curve.knots) - 1)
        fl = curve.p[i] - P
        fh = curve.p[i + 1] - P
        if fl != 0.0 && fh != 0.0 && signbit(fl) != signbit(fh)
            push!(roots, _pressure_root(c, P, curve.knots[i], curve.knots[i + 1]))
        end
    end
    options = NamedTuple[]
    for eta in _distinct(roots)
        p, dp = _pdp(c, eta)
        Z = _Z(c, eta)
        slope_tolerance = 1e-12 * c.scale * R * c.T
        if eta > 0.0 && Z > 0.0 && isfinite(Z) && isfinite(dp) &&
           dp >= -slope_tolerance && abs(p - P) <= 5e-9 * P
            rho = c.scale * eta
            a = _helmholtz(c.T, rho, c.x, c.m, c.s, c.e, c.K)
            g = a + Z - 1.0 - log(Z)
            if isfinite(a) && isfinite(g)
                push!(options, (eta=eta, rho=rho, Z=Z, a=a, g=g, slope=dp))
            end
        end
    end
    sort!(options; by=t -> t.eta)
    return options
end

function _state_failure(x, message)
    n = length(x)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), P_Pa=NaN, eta=NaN,
            pressure_residual_Pa=NaN, mechanically_stable=false,
            converged=false, message=message)
end

function _state_output(c, eta, M, requested_P)
    rho = c.scale * eta
    a, aT, arho, ax = _gradient(c, rho)
    Z = 1.0 + rho * arho
    if !(isfinite(a) && isfinite(aT) && isfinite(Z) && Z > 0.0 &&
         all(isfinite, ax))
        return _state_failure(c.x, "nonfinite thermodynamic properties")
    end
    P = rho * R * c.T * Z
    RT = R * c.T
    A = RT * a
    H = RT * (Z - 1.0 - c.T * aT)
    S = -R * (a + c.T * aT)
    STP = S + R * log(Z)
    G = RT * (a + Z - 1.0 - log(Z))
    weighted = dot(c.x, ax)
    lnphi = [a + Z - 1.0 + ax[i] - weighted - log(Z) for i in eachindex(c.x)]
    dp = _pdp(c, eta)[2]
    stable = dp >= -1e-12 * c.scale * RT
    valid = stable && all(isfinite, (P, A, H, S, STP, G)) &&
            all(isfinite, lnphi) && abs(P - requested_P) <= 2e-8 * requested_P
    if !valid
        return _state_failure(c.x, "state failed the final pressure or property check")
    end
    return (rho_mol_m3=rho, rho_mass_kg_m3=rho * dot(c.x, M) / 1000.0,
            Z=Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G, lnphi=lnphi,
            P_Pa=P, eta=eta, pressure_residual_Pa=P - requested_P,
            mechanically_stable=stable, converged=true, message="ok")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol,
                   kij, phase="stable")

Non-associating PC-SAFT homogeneous state for one or two components.
External units are SI, except sigma_A in angstrom and molar masses in g/mol.
Sres_J_mol_K uses the ideal-gas reference at the same temperature and density.
Sres_TP_J_mol_K uses the ideal-gas reference at the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    P = _scalar(P_Pa, "P_Pa")
    phase_name = (phase isa AbstractString || phase isa Symbol) ? String(phase) : ""
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    try
        c = _context(p.T, p.x, p.m, p.s, p.e, p.K)
        options = _roots(_curve(c), P)
        isempty(options) &&
            return _state_failure(p.x, "no mechanically stable pressure root was found")
        index = if phase_name == "vapor"
            1
        elseif phase_name == "liquid"
            length(options)
        else
            argmin([t.g for t in options])
        end
        return _state_output(c, options[index].eta, p.M, P)
    catch err
        if err isa DomainError || err isa OverflowError
            return _state_failure(p.x, "numerical failure: " * sprint(showerror, err))
        end
        rethrow()
    end
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at fixed molar density.
Zero density is allowed. Negative pressures or negative slopes can be valid
fixed-density EOS evaluations and do not imply a stable homogeneous state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; allow_zero=true)
    p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    try
        c = _context(p.T, p.x, p.m, p.s, p.e, p.K)
        eta = rho / c.scale
        eta <= ETA_MAX ||
            throw(ArgumentError("density exceeds the segment close-packing bound"))
        Z = _Z(c, eta)
        a = _helmholtz(c.T, rho, c.x, c.m, c.s, c.e, c.K)
        P = rho * R * c.T * Z
        A = R * c.T * a
        dp = _pdp(c, eta)[2] / c.scale
        valid = all(isfinite, (P, Z, A, dp))
        return (P_Pa=valid ? P : NaN, Z=valid ? Z : NaN,
                Ares_J_mol=valid ? A : NaN, eta=eta,
                dP_drho=valid ? dp : NaN,
                mechanically_stable=valid && dp >= 0.0,
                converged=valid, message=valid ? "ok" : "nonfinite EOS evaluation")
    catch err
        if err isa DomainError || err isa OverflowError
            return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, eta=NaN,
                    dP_drho=NaN, mechanically_stable=false,
                    converged=false, message="numerical failure: " * sprint(showerror, err))
        end
        rethrow()
    end
end

function _saturation_failure(message)
    return (P=NaN, rhoL=NaN, rhoV=NaN, etaL=NaN, etaV=NaN,
            converged=false, message=message)
end

function _stable_intervals(curve)
    branches = NamedTuple[]
    for i in 1:(length(curve.knots) - 1)
        lo = curve.knots[i]
        hi = curve.knots[i + 1]
        if _pdp(curve.c, lo + 0.5 * (hi - lo))[2] > 0.0 &&
           curve.p[i + 1] > curve.p[i]
            push!(branches, (lo=lo, hi=hi, pmin=curve.p[i], pmax=curve.p[i + 1]))
        end
    end
    return branches
end

function _coexistence_difference(c, P, vapor_branch, liquid_branch)
    ev = _pressure_root(c, P, vapor_branch.lo, vapor_branch.hi)
    el = _pressure_root(c, P, liquid_branch.lo, liquid_branch.hi)
    rv = c.scale * ev
    rl = c.scale * el
    # Use target-pressure Z here, avoiding log of cancellation noise at P ~ 0.
    zv = P / (rv * R * c.T)
    zl = P / (rl * R * c.T)
    av = _helmholtz(c.T, rv, c.x, c.m, c.s, c.e, c.K)
    al = _helmholtz(c.T, rl, c.x, c.m, c.s, c.e, c.K)
    return (al + zl - 1.0 - log(zl)) - (av + zv - 1.0 - log(zv))
end

function _saturation(c)
    curve = _curve(c)
    branches = _stable_intervals(curve)
    length(branches) >= 2 ||
        return _saturation_failure("no distinct vapor and liquid branches")
    candidates = NamedTuple[]
    for iv in 1:(length(branches) - 1), il in (iv + 1):length(branches)
        vb = branches[iv]
        lb = branches[il]
        lower = max(0.0, vb.pmin, lb.pmin)
        upper = min(vb.pmax, lb.pmax)
        (upper > lower && upper > 0.0) || continue
        hi = upper - 1e-9 * (upper - lower)
        lo = if lower > 0.0
            lower + 1e-9 * (upper - lower)
        else
            exp(max(log(upper) - 650.0, log(floatmin(Float64))))
        end
        (0.0 < lo < hi) || continue
        pressure_grid = sort(unique(vcat(
            exp.(collect(range(log(lo), log(hi), length=160))),
            collect(range(lo, hi, length=28))
        )))
        previous_P = pressure_grid[1]
        previous_f = _coexistence_difference(c, previous_P, vb, lb)
        for P in pressure_grid[2:end]
            f = _coexistence_difference(c, P, vb, lb)
            if isfinite(previous_f) && isfinite(f) &&
               (f == 0.0 || previous_f == 0.0 ||
                signbit(previous_f) != signbit(f))
                root_P = if f == 0.0
                    P
                elseif previous_f == 0.0
                    previous_P
                else
                    lp = _bisect(z -> _coexistence_difference(c, exp(z), vb, lb),
                                 log(previous_P), log(P))
                    exp(lp)
                end
                options = _roots(curve, root_P)
                if length(options) >= 2
                    v = options[1]
                    l = options[end]
                    gmin = minimum(t.g for t in options)
                    if l.eta > v.eta * (1.0 + 1e-6) &&
                       abs(l.g - v.g) <= 2e-7 &&
                       min(l.g, v.g) <= gmin + 2e-7 &&
                       max(l.g, v.g) <= gmin + 2e-7
                        push!(candidates, (P=root_P, rhoL=l.rho, rhoV=v.rho,
                                           etaL=l.eta, etaV=v.eta,
                                           converged=true, message="ok"))
                    end
                end
            end
            previous_P = P
            previous_f = f
        end
    end
    isempty(candidates) &&
        return _saturation_failure("no verified pure-fluid coexistence root")
    return candidates[argmin([t.P for t in candidates])]
end

function _logistic_pair(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(w)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_failure(x, message)
    n = length(x)
    return (P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false,
            lnphi_liquid=fill(NaN, n), lnphi_vapor=fill(NaN, n),
            equilibrium_residual=NaN, pressure_residual_Pa=NaN,
            iterations=0, message=message)
end

function _endpoint_bubble(p, component)
    pure_c = _context(p.T, [1.0], [p.m[component]], [p.s[component]],
                      [p.e[component]], zeros(1, 1))
    sat = _saturation(pure_c)
    sat.converged || return _bubble_failure(p.x, sat.message)
    c = _context(p.T, p.x, p.m, p.s, p.e, p.K)
    etaL = sat.rhoL / c.scale
    etaV = sat.rhoV / c.scale
    l = _chemical(c, etaL)
    v = _chemical(c, etaV)
    if !(l.Z > 0.0 && v.Z > 0.0)
        return _bubble_failure(p.x, "nonpositive endpoint compressibility")
    end
    lp = l.mu .- log(l.Z)
    vp = v.mu .- log(v.Z)
    residual = abs(lp[component] - vp[component])
    PL = l.rho * R * p.T * l.Z
    PV = v.rho * R * p.T * v.Z
    if residual > 2e-7 || abs(PL - PV) > 2e-7 * sat.P
        return _bubble_failure(p.x, "endpoint failed coexistence verification")
    end
    return (P_Pa=sat.P, y_vapor=copy(p.x),
            rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
            converged=true, lnphi_liquid=lp, lnphi_vapor=vp,
            equilibrium_residual=residual, pressure_residual_Pa=PL - PV,
            iterations=0, message="ok")
end

# Unknowns: log eta_liquid, log eta_vapor, log(y1 / y2).
# The chemical-potential equations use ln(rho*x) + mu_res / RT.
# They are equivalent to equality of component fugacities.
function _bubble_residual(cL, z)
    all(isfinite, z) || return nothing
    (-700.0 < z[1] < log(ETA_SEARCH_MAX) &&
     -700.0 < z[2] < log(ETA_SEARCH_MAX) &&
     abs(z[3]) < 690.0) || return nothing
    etaL = exp(z[1])
    etaV = exp(z[2])
    etaL > etaV * (1.0 + 1e-6) || return nothing
    y = _logistic_pair(z[3])
    cV = _context(cL.T, y, cL.m, cL.s, cL.e, cL.K)
    l = _chemical(cL, etaL)
    v = _chemical(cV, etaV)
    log_density_ratio = log(l.rho) - log(v.rho)
    f = [log_density_ratio + log(cL.x[i]) - log(y[i]) +
         l.mu[i] - v.mu[i] for i in 1:2]
    push!(f, l.Z - (v.rho / l.rho) * v.Z)
    all(isfinite, f) || return nothing
    return (f=f, etaL=etaL, etaV=etaV, y=y, l=l, v=v, cV=cV,
            z=copy(z))
end

function _bubble_newton(cL, initial; maxiter=140)
    z = Float64.(initial)
    current = _bubble_residual(cL, z)
    current === nothing && return nothing
    for iteration in 1:maxiter
        f = current.f
        if maximum(abs.(f)) <= 1e-10
            return merge(current, (iterations=iteration,))
        end
        J = zeros(Float64, 3, 3)
        for j in 1:3
            h = min(1e-3, 1e-5 * max(1.0, abs(z[j])))
            zp = copy(z)
            zm = copy(z)
            zp[j] += h
            zm[j] -= h
            rp = _bubble_residual(cL, zp)
            rm = _bubble_residual(cL, zm)
            if rp !== nothing && rm !== nothing
                J[:, j] .= (rp.f .- rm.f) ./ (2.0 * h)
            elseif rp !== nothing
                J[:, j] .= (rp.f .- f) ./ h
            elseif rm !== nothing
                J[:, j] .= (f .- rm.f) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        oldnorm = norm(f)
        accepted = false
        for attempt in 0:7
            step = try
                if attempt == 0
                    -(J \ f)
                else
                    lambda = 1e-7 * 10.0^(attempt - 1) *
                             max(opnorm(J, Inf)^2, 1.0)
                    -((J' * J + lambda * I) \ (J' * f))
                end
            catch err
                if err isa SingularException || err isa LAPACKException
                    fill(NaN, 3)
                else
                    rethrow()
                end
            end
            all(isfinite, step) || continue
            stepnorm = maximum(abs.(step))
            if stepnorm > 2.0
                step .*= 2.0 / stepnorm
            end
            alpha = 1.0
            for backtrack in 1:24
                trial_z = z .+ alpha .* step
                trial = _bubble_residual(cL, trial_z)
                if trial !== nothing &&
                   norm(trial.f) < (1.0 - 1e-4 * alpha) * oldnorm
                    z = trial_z
                    current = trial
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

function _accept_bubble(cL, curveL, candidate)
    candidate === nothing && return nothing
    l = candidate.l
    v = candidate.v
    (l.Z > 0.0 && v.Z > 0.0) || return nothing
    PL = l.rho * R * cL.T * l.Z
    PV = v.rho * R * cL.T * v.Z
    P = 0.5 * PL + 0.5 * PV
    (isfinite(P) && P > 0.0 && abs(PL - PV) <= 2e-8 * P) ||
        return nothing
    optionsL = _roots(curveL, P)
    optionsV = _roots(_curve(candidate.cV), P)
    (isempty(optionsL) || isempty(optionsV)) && return nothing
    liquid = optionsL[end]
    vapor = optionsV[1]
    abs(log(liquid.eta / candidate.etaL)) <= 2e-7 || return nothing
    abs(log(vapor.eta / candidate.etaV)) <= 2e-7 || return nothing
    liquid.eta > vapor.eta * (1.0 + 1e-6) || return nothing

    lc = _chemical(cL, liquid.eta)
    vc = _chemical(candidate.cV, vapor.eta)
    (lc.Z > 0.0 && vc.Z > 0.0) || return nothing
    lnphiL = lc.mu .- log(lc.Z)
    lnphiV = vc.mu .- log(vc.Z)
    residual = maximum(abs.(log.(cL.x) .+ lnphiL .-
                            log.(candidate.y) .- lnphiV))
    residual <= 2e-7 || return nothing
    pressure_difference = lc.rho * R * cL.T * lc.Z -
                          vc.rho * R * cL.T * vc.Z
    abs(pressure_difference) <= 2e-8 * P || return nothing
    return (P_Pa=P, y_vapor=candidate.y ./ sum(candidate.y),
            rho_liquid_mol_m3=lc.rho, rho_vapor_mol_m3=vc.rho,
            converged=true, lnphi_liquid=lnphiL, lnphi_vapor=lnphiV,
            equilibrium_residual=residual,
            pressure_residual_Pa=pressure_difference,
            iterations=candidate.iterations, message="ok")
end

function _seed_from_pressure(cL, curveL, w, P)
    y = _logistic_pair(w)
    cV = _context(cL.T, y, cL.m, cL.s, cL.e, cL.K)
    options = _roots(curveL, P)
    etaL = isempty(options) ? 0.42 : options[end].eta
    etaL < 0.10 && (etaL = 0.42)
    etaL = clamp(etaL, 0.12, ETA_SEARCH_MAX * 0.99)
    etaV = clamp(P / (cV.scale * R * cV.T), 1e-14, 0.15)
    etaV = min(etaV, 0.6 * etaL)
    return [log(etaL), log(etaV), clamp(w, -680.0, 680.0)]
end

function _mixture_bubble(p)
    cL = _context(p.T, p.x, p.m, p.s, p.e, p.K)
    curveL = _curve(cL)
    pure_contexts = [_context(p.T, [1.0], [p.m[i]], [p.s[i]],
                             [p.e[i]], zeros(1, 1)) for i in 1:2]
    sats = [_saturation(c) for c in pure_contexts]
    logP = Float64[]
    for i in 1:2
        estimate = if sats[i].converged
            log(sats[i].P)
        else
            log(pure_contexts[i].scale * R * p.T) + log(0.05) -
            3.0 * p.m[i] * p.e[i] / p.T
        end
        push!(logP, clamp(estimate, -200.0, 50.0))
    end
    logweights = log.(p.x) .+ logP
    w0 = logweights[1] - logweights[2]
    wm = log(p.x[1]) - log(p.x[2])
    peak = maximum(logweights)
    P0 = exp(peak) * sum(exp.(logweights .- peak))
    wseeds = unique(clamp.([w0, wm, w0 - 3.0, w0 + 3.0,
                           wm - 4.0, wm + 4.0, -6.0, 0.0, 6.0],
                          -680.0, 680.0))
    pressures = [P0, 0.2 * P0, 3.0 * P0]
    for w in wseeds
        for P in pressures
            initial = _seed_from_pressure(cL, curveL, w, P)
            candidate = _bubble_newton(cL, initial)
            answer = _accept_bubble(cL, curveL, candidate)
            answer !== nothing && return answer
        end
        for (etaL, etaV) in ((0.25, 0.01), (0.42, 0.025),
                             (0.58, 0.08), (0.68, 0.002))
            candidate = _bubble_newton(cL, [log(etaL), log(etaV), w])
            answer = _accept_bubble(cL, curveL, candidate)
            answer !== nothing && return answer
        end
    end

    # Continuation from either available pure-fluid endpoint.
    for anchor in 1:2
        sats[anchor].converged || continue
        anchor_x1 = anchor == 1 ? 1.0 : 0.0
        previous_rhoL = sats[anchor].rhoL
        previous_rhoV = sats[anchor].rhoV
        previous_x = nothing
        previous_w = 0.0
        last_candidate = nothing
        successful = true
        for fraction in (0.002, 0.01, 0.04, 0.10, 0.25, 0.50, 0.75, 1.0)
            xn1 = anchor_x1 + fraction * (p.x[1] - anchor_x1)
            xn = [xn1, 1.0 - xn1]
            cn = _context(p.T, xn, p.m, p.s, p.e, p.K)
            w = if previous_x === nothing
                log(xn[1]) + logP[1] - log(xn[2]) - logP[2]
            else
                previous_w + log(xn[1] / previous_x[1]) -
                log(xn[2] / previous_x[2])
            end
            w = clamp(w, -680.0, 680.0)
            yn = _logistic_pair(w)
            cvn = _context(p.T, yn, p.m, p.s, p.e, p.K)
            etaL = clamp(previous_rhoL / cn.scale, 1e-6, ETA_SEARCH_MAX * 0.99)
            etaV = clamp(previous_rhoV / cvn.scale, 1e-14, 0.3)
            etaV = min(etaV, 0.6 * etaL)
            candidate = _bubble_newton(cn, [log(etaL), log(etaV), w])
            if candidate === nothing
                successful = false
                break
            end
            previous_rhoL = candidate.l.rho
            previous_rhoV = candidate.v.rho
            previous_x = xn
            previous_w = candidate.z[3]
            last_candidate = candidate
        end
        if successful
            answer = _accept_bubble(cL, curveL, last_candidate)
            answer !== nothing && return answer
        end
    end
    return _bubble_failure(p.x, "no verified nontrivial vapor-liquid equilibrium was found")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Isothermal binary bubble calculation. Pure compositions and a one-component
input use a pure-fluid saturation calculation. Convergence requires equal
component fugacities, equal pressures, separate phases, and stable pressure roots.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                 mass=molar_mass_g_mol)
    try
        if length(p.x) == 1
            return _endpoint_bubble(p, 1)
        elseif p.x[1] == 0.0
            return _endpoint_bubble(p, 2)
        elseif p.x[2] == 0.0
            return _endpoint_bubble(p, 1)
        end
        return _mixture_bubble(p)
    catch err
        if err isa DomainError || err isa OverflowError ||
           err isa SingularException || err isa LAPACKException
            return _bubble_failure(p.x, "numerical failure: " * sprint(showerror, err))
        end
        rethrow()
    end
end

end