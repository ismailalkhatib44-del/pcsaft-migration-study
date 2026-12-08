module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Array index j corresponds to i=j-1.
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

# A scalar forward derivative. No external differentiation package is used.
struct _D
    v::Float64
    d::Float64
end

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

function Base.:/(a::_D, b::_D)
    v = a.v / b.v
    return _D(v, (a.d - v * b.d) / b.v)
end

Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
function Base.:/(a::Real, b::_D)
    v = a / b.v
    return _D(v, -v * b.d / b.v)
end

function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0, 0.0)
    n == 1 && return a
    return _D(a.v^n, n * a.v^(n - 1) * a.d)
end

function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, v * a.d)
end

Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    w1::Matrix{Float64}
    w2::Matrix{Float64}
end

function _asvector(a, label)
    (a isa AbstractVector || a isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    v = try
        Float64.(collect(a))
    catch
        throw(ArgumentError("$label must contain real numbers"))
    end
    all(isfinite, v) || throw(ArgumentError("$label must contain finite values"))
    return v
end

function _positive(a, label)
    v = try
        Float64(a)
    catch
        throw(ArgumentError("$label must be a real scalar"))
    end
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _make_model(m, sigma, epsilon, kij)
    n = length(m)
    w1 = zeros(n, n)
    w2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        w = m[i] * m[j] * sij^3
        w1[i, j] = w * eij
        w2[i, j] = w * eij^2
    end
    (all(isfinite, w1) && all(isfinite, w2)) ||
        throw(ArgumentError("component parameters exceed the numerical range"))
    return _Model(m, sigma, epsilon, kij, w1, w2)
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _asvector(x, "x")
    mm = _asvector(m, "m")
    ss = _asvector(sigma, "sigma_A")
    ee = _asvector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> 0.0 <= v <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, _make_model(mm, ss, ee, kk)
end

function _masses(masses, n)
    v = _asvector(masses, "molar_mass_g_mol")
    length(v) == n || throw(ArgumentError("molar mass vector has incorrect length"))
    all(t -> t > 0.0, v) ||
        throw(ArgumentError("molar masses must be positive"))
    return v
end

function _phase(phase)
    p = lowercase(strip(string(phase)))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

# Preparation is also used with derivative-valued T or x.
# Internal composition differentiation deliberately does not normalize x.
function _prepare(T, x, model::_Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    seed = 0.0 * T + 0.0 * x[1]
    q0 = seed
    q1 = seed
    q2 = seed
    q3 = seed
    for i in 1:n
        xm = x[i] * model.m[i]
        q0 = q0 + xm
        q1 = q1 + xm * d[i]
        q2 = q2 + xm * d[i]^2
        q3 = q3 + xm * d[i]^3
    end
    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    aa = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    bb = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    s1 = seed
    s2 = seed
    for i in 1:n, j in 1:n
        s1 = s1 + x[i] * x[j] * model.w1[i, j]
        s2 = s2 + x[i] * x[j] * model.w2[i, j]
    end
    s1 = s1 / T
    s2 = s2 / T^2
    chain = [x[i] * (model.m[i] - 1.0) for i in 1:n]
    return (d=d, q0=q0, q1=q1, q2=q2, q3=q3,
            aa=aa, bb=bb, s1=s1, s2=s2, chain=chain)
end

# Return I(eta) and d[eta I(eta)]/deta using Horner evaluation.
function _poly(eta, c)
    v = c[7]
    jv = 7.0 * c[7]
    for j in 6:-1:1
        v = c[j] + eta * v
        jv = j * c[j] + eta * jv
    end
    return v, jv
end

# rho is mol/m3. The residual energy a is Ares/(RT).
function _at_density(rho, p)
    rn = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * rn * p.q3
    s = 1.0 - eta
    z2 = eta * p.q2 / p.q3

    # Algebraically equivalent to A.6 and A.26, without density ratios
    # that become 0/0 at the ideal-gas limit.
    aq = p.q1 * p.q2 / (p.q0 * p.q3)
    bq = p.q2^3 / (p.q0 * p.q3^2)
    ahs = 3.0 * aq * eta / s +
          bq * eta / s^2 + (bq - 1.0) * log1p(-eta)
    zhs = eta / s + 3.0 * aq * eta / s^2 +
          bq * eta^2 * (3.0 - eta) / s^3
    ahc = p.q0 * ahs
    zhc = p.q0 * zhs
    for i in eachindex(p.d)
        h = 0.5 * p.d[i]
        gm1 = eta / s + h * 3.0 * z2 / s^2 +
              h^2 * 2.0 * z2^2 / s^3
        g = 1.0 + gm1
        rhodg = eta / s^2 +
                h * (3.0 * z2 / s^2 + 6.0 * z2 * eta / s^3) +
                h^2 * (4.0 * z2^2 / s^3 + 6.0 * z2^2 * eta / s^4)
        ahc = ahc - p.chain[i] * log1p(gm1)
        zhc = zhc - p.chain[i] * rhodg / g
    end

    c1 = 1.0 / (1.0 + p.q0 * (8.0 * eta - 2.0 * eta^2) / s^4 +
         (1.0 - p.q0) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (s^2 * (2.0 - eta)^2))
    c2 = -c1^2 *
         (p.q0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
          (1.0 - p.q0) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (s^3 * (2.0 - eta)^3))

    i1, j1 = _poly(eta, p.aa)
    i2, j2 = _poly(eta, p.bb)
    adisp = -2.0 * pi * rn * i1 * p.s1 -
            pi * rn * p.q0 * c1 * i2 * p.s2
    zdisp = -2.0 * pi * rn * j1 * p.s1 -
            pi * rn * p.q0 * (c1 * j2 + c2 * eta * i2) * p.s2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

struct _Curve{Q}
    T::Float64
    prep::Q
    scale::Float64
    bounds::Vector{Float64}
    pressures::Vector{Float64}
end

function _pressure_eta(T, prep, scale, eta)
    rho = eta * scale
    z = _at_density(rho, prep).Z
    return R * T * rho * z
end

function _pressure_slope(T, prep, scale, eta)
    rho = eta * scale
    z = _at_density(_D(rho, scale), prep).Z
    p = R * T * rho * z.v
    dp = R * T * (scale * z.v + rho * z.d)
    return p, dp
end

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    (isfinite(fa) && isfinite(fb)) || return NaN
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) == signbit(fb) && return NaN
    for unused in 1:80
        mid = a + 0.5 * (b - a)
        fm = f(mid)
        isfinite(fm) || return NaN
        if fm == 0.0 || b - a <= 8.0 * eps(Float64) * max(abs(mid), 1.0e-8)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return a + 0.5 * (b - a)
end

# Find a local extremum of a sampled slope. This recovers narrow
# spinodal pairs that can otherwise be missed close to a critical point.
function _extremum(f, a, b, sense)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc = sense * f(c)
    fd = sense * f(d)
    for unused in 1:60
        if !(isfinite(fc) && isfinite(fd))
            return NaN, NaN
        end
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b - ratio * (b - a)
            fc = sense * f(c)
        else
            a = c
            c = d
            fc = fd
            d = a + ratio * (b - a)
            fd = sense * f(d)
        end
    end
    t = 0.5 * (a + b)
    return t, f(t)
end

function _build_curve(T, prep)
    scale = 6.0 / (pi * NUMBER_DENSITY_FACTOR * prep.q3)
    (isfinite(scale) && scale > 0.0) ||
        error("Cannot construct a finite density scale from these parameters")
    grid = Float64[0.0]
    append!(grid, 10.0 .^ collect(range(-14.0, log10(0.05), length=100)))
    append!(grid, collect(range(0.0001, ETA_MAX, length=600)))
    sort!(grid)
    unique!(grid)
    slope = e -> _pressure_slope(T, prep, scale, e)[2]
    ys = [slope(e) for e in grid]
    spin = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = ys[i], ys[i + 1]
        if isfinite(fa) && isfinite(fb)
            fa == 0.0 && a > 0.0 && push!(spin, a)
            if signbit(fa) != signbit(fb)
                z = _bisect_zero(slope, a, b)
                isfinite(z) && push!(spin, z)
            end
        end
    end
    for i in 2:(length(grid) - 1)
        fl, fm, fr = ys[i - 1], ys[i], ys[i + 1]
        all(isfinite, (fl, fm, fr)) || continue
        sense = 0.0
        if fm >= 0.0 && fm < fl && fm < fr
            sense = 1.0
        elseif fm <= 0.0 && fm > fl && fm > fr
            sense = -1.0
        end
        sense == 0.0 && continue
        t, ft = _extremum(slope, grid[i - 1], grid[i + 1], sense)
        if isfinite(ft) && sense * ft < 0.0
            for (a, b) in ((grid[i - 1], t), (t, grid[i + 1]))
                z = _bisect_zero(slope, a, b)
                isfinite(z) && push!(spin, z)
            end
        end
    end
    sort!(spin)
    clean = Float64[]
    for e in spin
        if 0.0 < e < ETA_MAX &&
           (isempty(clean) || abs(e - clean[end]) > 1.0e-11)
            push!(clean, e)
        end
    end
    bounds = vcat(0.0, clean, ETA_MAX)
    pressures = [_pressure_eta(T, prep, scale, e) for e in bounds]
    return _Curve(T, prep, scale, bounds, pressures)
end

function _refine_pressure(curve, target, a, b, fa, fb)
    tol = max(1.0e-7, 3.0e-12 * target)
    abs(fa) <= tol && return a
    abs(fb) <= tol && return b
    if a == 0.0
        e = clamp(target / (R * curve.T * curve.scale),
                  nextfloat(a), prevfloat(b))
    else
        e = a + 0.5 * (b - a)
    end
    best = e
    besterr = Inf
    for unused in 1:110
        p, dp = _pressure_slope(curve.T, curve.prep, curve.scale, e)
        f = p - target
        isfinite(f) || return NaN
        if abs(f) < besterr
            best, besterr = e, abs(f)
        end
        abs(f) <= tol && return e
        if signbit(f) == signbit(fa)
            a, fa = e, f
        else
            b, fb = e, f
        end
        if nextfloat(a) >= b
            return best
        end
        candidate = e - f / dp
        if !isfinite(candidate) || !(a < candidate < b)
            candidate = a + 0.5 * (b - a)
        end
        if candidate == e
            candidate = a + 0.5 * (b - a)
            candidate == e && return best
        end
        e = candidate
    end
    return best
end

function _roots(curve, target)
    roots = NamedTuple[]
    for i in 1:(length(curve.bounds) - 1)
        a, b = curve.bounds[i], curve.bounds[i + 1]
        fa = curve.pressures[i] - target
        fb = curve.pressures[i + 1] - target
        (isfinite(fa) && isfinite(fb)) || continue
        tolerance = max(1.0e-7, 3.0e-12 * target)
        if signbit(fa) == signbit(fb) &&
           abs(fa) > tolerance && abs(fb) > tolerance
            continue
        end
        e = _refine_pressure(curve, target, a, b, fa, fb)
        (isfinite(e) && 0.0 < e < ETA_MAX) || continue
        rho = e * curve.scale
        s = _at_density(rho, curve.prep)
        pc, slope = _pressure_slope(curve.T, curve.prep, curve.scale, e)
        all(isfinite, (rho, s.a, s.Z, pc, slope)) || continue
        s.Z > 0.0 || continue
        slope >= -1.0e-10 * R * curve.T * curve.scale || continue
        abs(pc - target) <= max(1.0e-7, 2.0e-9 * target) || continue
        abs(pc / target - 1.0) <= 1.0e-6 || continue
        push!(roots, (rho=rho, eta=e, a=s.a, Z=s.Z,
                      pressure=pc, slope=slope))
    end
    sort!(roots, by=r -> r.rho)
    clean = NamedTuple[]
    for r in roots
        if isempty(clean) ||
           abs(r.rho - clean[end].rho) > 1.0e-8 * max(r.rho, clean[end].rho)
            push!(clean, r)
        end
    end
    return clean
end

function _choose_root(roots, phase)
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    scores = [r.a + r.Z - 1.0 - log(r.Z) for r in roots]
    return roots[argmin(scores)]
end

function _lnphi(T, rho, x, model, a, Z)
    n = length(x)
    if n == 1
        return [a + Z - 1.0 - log(Z)]
    end
    ax = zeros(n)
    for k in 1:n
        xd = [_D(x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        ax[k] = _at_density(rho, _prepare(T, xd, model)).a.d
    end
    mean_ax = sum(x .* ax)
    return [a + Z - 1.0 + ax[k] - mean_ax - log(Z) for k in 1:n]
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at a specified molar density.
Returns P_Pa, total Z, Ares_J_mol, and converged. Zero density is supported.
A mathematically evaluated unstable state can have negative pressure.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    rho = try
        Float64(rho_mol_m3)
    catch
        throw(ArgumentError("molar density must be a real scalar"))
    end
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    prep = _prepare(T, xx, model)
    eta = (pi / 6.0) * rho * NUMBER_DENSITY_FACTOR * prep.q3
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the permitted fluid domain"))
    s = _at_density(rho, prep)
    P = R * T * rho * s.Z
    A = R * T * s.a
    ok = all(isfinite, (P, s.Z, A))
    return (P_Pa=P, Z=s.Z, Ares_J_mol=A, converged=ok,
            packing_fraction=eta,
            message=ok ? "Evaluated" : "Non-finite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Compute a homogeneous state. phase is "stable", "vapor", or "liquid".
Stable chooses minimum Gibbs energy among mechanically admissible
homogeneous roots at the specified composition.

Sres_J_mol_K uses the equal-temperature, equal-density ideal-gas reference
represented by the supplied public table. Sres_PT_J_mol_K adds R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    ph = _phase(phase)
    prep = _prepare(T, xx, model)
    curve = _build_curve(T, prep)
    roots = _roots(curve, P)
    isempty(roots) &&
        return _state_failure(length(xx), "No admissible pressure root was resolved")
    root = _choose_root(roots, ph)
    aT = _at_density(root.rho, _prepare(_D(T, 1.0), xx, model)).a.d
    lnphi = _lnphi(T, root.rho, xx, model, root.a, root.Z)
    A = R * T * root.a
    H = R * T * (-T * aT + root.Z - 1.0)
    S = R * (-root.a - T * aT)
    SPT = S + R * log(root.Z)
    rhomass = root.rho * sum(xx .* masses) / 1000.0
    if !(all(isfinite, (A, H, S, SPT, rhomass)) && all(isfinite, lnphi))
        return _state_failure(length(xx), "Non-finite derived thermodynamic properties")
    end
    return (rho_mol_m3=root.rho, rho_mass_kg_m3=rhomass,
            Z=root.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_PT_J_mol_K=SPT,
            lnphi=lnphi, mu_res_over_RT=lnphi .+ log(root.Z),
            packing_fraction=root.eta, P_calculated_Pa=root.pressure,
            root_count=length(roots), phase=ph,
            converged=true, message="Converged homogeneous pressure root")
end

function _pure_model(model, i)
    return _make_model([model.m[i]], [model.sigma[i]],
                       [model.epsilon[i]], zeros(1, 1))
end

function _saturation_pair(curve, P)
    roots = _roots(curve, P)
    length(roots) >= 2 || return nothing
    v, l = roots[1], roots[end]
    l.rho > v.rho * (1.0 + 1.0e-6) || return nothing
    fl = l.a + l.Z - 1.0 - log(l.Z)
    fv = v.a + v.Z - 1.0 - log(v.Z)
    f = fl - fv
    isfinite(f) || return nothing
    return (P=P, l=l, v=v, f=f)
end

# Pure saturation is obtained entirely from the EOS, without a vapor
# pressure correlation or critical-property lookup.
function _saturation(T, model)
    curve = _build_curve(T, _prepare(T, [1.0], model))
    length(curve.bounds) >= 4 || return nothing
    lower = max(0.0, curve.pressures[end - 1])
    upper = min(curve.pressures[2], curve.pressures[end])
    (isfinite(lower) && isfinite(upper) && upper > lower && upper > 0.0) ||
        return nothing
    width = upper - lower
    lo = lower > 0.0 ? lower + 1.0e-9 * width : upper * 1.0e-10
    hi = upper - 1.0e-9 * width
    (0.0 < lo < hi) || return nothing
    samples = exp.(collect(range(log(lo), log(hi), length=65)))
    append!(samples, collect(range(lo, hi, length=33)))
    sort!(samples)
    unique!(samples)
    previous = nothing
    bracket = nothing
    for P in samples
        e = _saturation_pair(curve, P)
        e === nothing && continue
        abs(e.f) < 2.0e-10 && return e
        if previous !== nothing && signbit(e.f) != signbit(previous.f)
            bracket = (previous, e)
            break
        end
        previous = e
    end
    bracket === nothing && return nothing
    left, right = bracket
    best = abs(left.f) < abs(right.f) ? left : right
    for unused in 1:90
        u = 0.5 * (log(left.P) + log(right.P))
        e = _saturation_pair(curve, exp(u))
        e === nothing && return nothing
        abs(e.f) < abs(best.f) && (best = e)
        abs(e.f) < 2.0e-10 && return e
        if signbit(e.f) == signbit(left.f)
            left = e
        else
            right = e
        end
        if log(right.P / left.P) < 1.0e-12
            break
        end
    end
    return abs(best.f) < 2.0e-8 ? best : nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Compute both fractions separately to retain a small trace fraction.
function _binary_composition(v)
    if v >= 0.0
        t = exp(-v)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _logsum(a, b)
    z = max(a, b)
    return z + log(exp(a - z) + exp(b - z))
end

function _bubble_eval(T, x, model, liquid_curve, u, v; vapor_curve=nothing)
    (isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 650.0) ||
        return nothing
    P = exp(u)
    y = _binary_composition(v)
    lr = _roots(liquid_curve, P)
    isempty(lr) && return nothing
    l = lr[end]
    vc = vapor_curve === nothing ?
         _build_curve(T, _prepare(T, y, model)) : vapor_curve
    vr = _roots(vc, P)
    isempty(vr) && return nothing
    gas = vr[1]
    l.rho > gas.rho * (1.0 + 1.0e-6) || return nothing
    ll = _lnphi(T, l.rho, x, model, l.a, l.Z)
    lv = _lnphi(T, gas.rho, y, model, gas.a, gas.Z)
    (all(isfinite, ll) && all(isfinite, lv)) || return nothing
    f = [log(x[i]) + ll[i] - log(y[i]) - lv[i] for i in 1:2]
    all(isfinite, f) || return nothing
    return (P=P, y=y, l=l, v=gas, F=f, vapor_curve=vc)
end

_normf(e) = max(abs(e.F[1]), abs(e.F[2]))

function _difference_column(center, plus, minus, h)
    if plus !== nothing && minus !== nothing
        return ((plus.F[1] - minus.F[1]) / (2.0 * h),
                (plus.F[2] - minus.F[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.F[1] - center.F[1]) / h,
                (plus.F[2] - center.F[2]) / h)
    elseif minus !== nothing
        return ((center.F[1] - minus.F[1]) / h,
                (center.F[2] - minus.F[2]) / h)
    end
    return nothing
end

function _bubble_newton(T, x, model, liquid_curve, u, v)
    e = _bubble_eval(T, x, model, liquid_curve, u, v)
    e === nothing && return nothing
    for unused in 1:45
        oldnorm = _normf(e)
        oldnorm <= 1.0e-8 && return e
        h = 1.0e-4
        pu = _bubble_eval(T, x, model, liquid_curve, u + h, v;
                          vapor_curve=e.vapor_curve)
        mu = _bubble_eval(T, x, model, liquid_curve, u - h, v;
                          vapor_curve=e.vapor_curve)
        pv = _bubble_eval(T, x, model, liquid_curve, u, v + h)
        mv = _bubble_eval(T, x, model, liquid_curve, u, v - h)
        cu = _difference_column(e, pu, mu, h)
        cv = _difference_column(e, pv, mv, h)
        accepted = false
        if cu !== nothing && cv !== nothing
            a, c = cu
            b, d = cv
            det = a * d - b * c
            if isfinite(det) &&
               abs(det) > 1.0e-12 * max(abs(a * d) + abs(b * c), 1.0e-20)
                du = (-d * e.F[1] + b * e.F[2]) / det
                dv = (c * e.F[1] - a * e.F[2]) / det
                limiter = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
                du /= limiter
                dv /= limiter
                for k in 0:13
                    step = 0.5^k
                    un = u + step * du
                    vn = v + step * dv
                    trial = _bubble_eval(T, x, model, liquid_curve, un, vn)
                    if trial !== nothing &&
                       _normf(trial) < oldnorm * (1.0 - 1.0e-4 * step)
                        u, v, e = un, vn, trial
                        accepted = true
                        break
                    end
                end
            end
        end
        if !accepted
            # Damped fugacity substitution provides an independent
            # direction when the Newton matrix is poorly conditioned.
            lw1 = log(e.y[1]) + e.F[1]
            lw2 = log(e.y[2]) + e.F[2]
            du = clamp(_logsum(lw1, lw2), -2.0, 2.0)
            dv = clamp(lw1 - lw2 - v, -4.0, 4.0)
            for k in 1:12
                step = 0.5^k
                un, vn = u + step * du, v + step * dv
                trial = _bubble_eval(T, x, model, liquid_curve, un, vn)
                if trial !== nothing && _normf(trial) < oldnorm
                    u, v, e = un, vn, trial
                    accepted = true
                    break
                end
            end
        end
        accepted || return nothing
    end
    return _normf(e) <= 1.0e-8 ? e : nothing
end

function _add_seed!(seeds, u, v)
    (isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 650.0) ||
        return
    for (a, b) in seeds
        abs(a - u) < 1.0e-5 && abs(b - v) < 1.0e-5 && return
    end
    push!(seeds, (u, v))
    return
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble calculation using explicit component parameters.
Solves equality of both component fugacities on distinct liquid and vapor
density branches. Exact zero/one composition endpoints use pure saturation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, model = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] == 0.0 ? 2 : 1
        sat = _saturation(T, _pure_model(model, active))
        sat === nothing &&
            return _bubble_failure("No distinct pure-fluid saturation states were resolved")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.l.rho,
                rho_vapor_mol_m3=sat.v.rho,
                converged=true, message="Converged pure-component endpoint")
    end

    prep = _prepare(T, x, model)
    liquid_curve = _build_curve(T, prep)
    pscale = R * T * liquid_curve.scale
    seeds = Tuple{Float64,Float64}[]

    sat1 = _saturation(T, _pure_model(model, 1))
    sat2 = _saturation(T, _pure_model(model, 2))
    if sat1 !== nothing && sat2 !== nothing
        a = log(x[1]) + log(sat1.P)
        b = log(x[2]) + log(sat2.P)
        _add_seed!(seeds, _logsum(a, b), a - b)
    end

    # Liquid fugacities estimate a pressure and vapor composition without
    # requiring either pure component to possess a saturation pressure.
    for factor in (1.0e-7, 1.0e-5, 1.0e-3, 0.01, 0.05)
        P = pscale * factor
        roots = _roots(liquid_curve, P)
        isempty(roots) && continue
        l = roots[end]
        l.eta > 0.04 || continue
        ll = _lnphi(T, l.rho, x, model, l.a, l.Z)
        all(isfinite, ll) || continue
        a = log(x[1]) + ll[1] + log(P)
        b = log(x[2]) + ll[2] + log(P)
        _add_seed!(seeds, _logsum(a, b), a - b)
    end

    vx = log(x[1]) - log(x[2])
    for factor in (0.0001, 0.001, 0.01, 0.03, 0.08, 0.2)
        for offset in (0.0, 3.0, -3.0)
            _add_seed!(seeds, log(pscale * factor), vx + offset)
        end
    end

    for (u, v) in seeds
        result = _bubble_newton(T, x, model, liquid_curve, u, v)
        result === nothing && continue
        y = result.y / sum(result.y)
        if _normf(result) <= 1.0e-8 &&
           result.l.rho > result.v.rho * (1.0 + 1.0e-6)
            return (P_Pa=result.P, y_vapor=y,
                    rho_liquid_mol_m3=result.l.rho,
                    rho_vapor_mol_m3=result.v.rho,
                    fugacity_log_residual=copy(result.F),
                    converged=true,
                    message="Converged distinct liquid and vapor fugacities")
        end
    end
    return _bubble_failure("No distinct binary bubble equilibrium converged")
end

end