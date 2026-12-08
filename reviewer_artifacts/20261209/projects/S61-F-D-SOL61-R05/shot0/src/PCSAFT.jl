module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, K_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const MAX_PACKING = pi / (3.0 * sqrt(2.0))
const SEARCH_PACKING = MAX_PACKING * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Each tuple is (c0, c1, c2).
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A scalar directional jet: value, first derivative, second derivative.
# The second derivative is an ordinary derivative, not a Taylor coefficient.
struct _Jet
    v::Float64
    d::Float64
    h::Float64
end

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.h + b.h)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.d, a.h)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.h)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = _Jet(a.v - b, a.d, a.h)
Base.:-(a::Real, b::_Jet) = _Jet(a - b.v, -b.d, -b.h)
Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.h * b.v + 2.0 * a.d * b.d + a.v * b.h,
)
Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, a.d * b, a.h * b)
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    iv = 1.0 / a.v
    return _Jet(iv, -a.d * iv^2, 2.0 * a.d^2 * iv^3 - a.h * iv^2)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = _Jet(a.v / b, a.d / b, a.h / b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0, 0.0, 0.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return _Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.h +
        n * (n - 1) * a.v^(n - 2) * a.d^2,
    )
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _Jet(v, v * a.d, v * (a.h + a.d^2))
end

Base.log(a::_Jet) = _Jet(
    log(a.v), a.d / a.v, a.h / a.v - (a.d / a.v)^2,
)
Base.log1p(a::_Jet) = _Jet(
    log1p(a.v),
    a.d / (1.0 + a.v),
    a.h / (1.0 + a.v) - (a.d / (1.0 + a.v))^2,
)

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _scalar(v, name; positive=true)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$name must be finite"))
    if positive
        z > 0.0 || throw(ArgumentError("$name must be positive"))
    else
        z >= 0.0 || throw(ArgumentError("$name must be nonnegative"))
    end
    return z
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one or two components are supported"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("composition cannot contain negative fractions"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter vectors must match x"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    all(z -> z isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    p1 = zeros(n, n)
    p2 = zeros(n, n)
    for i in 1:n, j in 1:n
        k = i == j ? 0.0 : 0.5 * (kk[i, j] + kk[j, i])
        sigma = 0.5 * (ss[i] + ss[j])
        epsilon = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - k)
        common = mm[i] * mm[j] * sigma^3
        p1[i, j] = common * epsilon
        p2[i, j] = common * epsilon^2
    end
    return T, xx, _Model(mm, ss, ee, p1, p2)
end

function _masses(molar_mass_g_mol, n)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar masses must match the component count"))
    all(z -> z > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

# This routine intentionally does not normalize x. Composition derivatives
# are unconstrained derivatives, as required by Appendix A.33.
function _prepare(T, x, model::_Model)
    n = length(x)
    d = [
        model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    mb = 0.0
    D1 = 0.0
    D2 = 0.0
    D3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        mb += w
        D1 += w * d[i]
        D2 += w * d[i]^2
        D3 += w * d[i]^3
    end
    t1 = (mb - 1.0) / mb
    t2 = (mb - 2.0) / mb
    ac = ntuple(i -> A_COEFFICIENTS[i][1] +
        t1 * A_COEFFICIENTS[i][2] +
        t1 * t2 * A_COEFFICIENTS[i][3], 7)
    bc = ntuple(i -> B_COEFFICIENTS[i][1] +
        t1 * B_COEFFICIENTS[i][2] +
        t1 * t2 * B_COEFFICIENTS[i][3], 7)
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        xx = x[i] * x[j]
        s1 += xx * model.pair1[i, j]
        s2 += xx * model.pair2[i, j]
    end
    return (
        mb=mb, D3=D3, d=d,
        alpha=D1 * D2 / (mb * D3),
        beta=D2^3 / (mb * D3^2),
        c2=D2 / D3,
        chain=[x[i] * (model.m[i] - 1.0) for i in 1:n],
        ac=ac, bc=bc, s1=s1 / T, s2=s2 / T^2,
        number_factor=6.0 / (pi * D3),
    )
end

function _poly(coefficients, eta)
    value = coefficients[7]
    for i in 6:-1:1
        value = value * eta + coefficients[i]
    end
    return value
end

# Equivalent to A.4-A.19. The moment-ratio form of A.6 avoids division
# by small density moments, and log1p preserves the dilute limit.
function _energy(eta, q)
    om = 1.0 - eta
    ahs = 3.0 * q.alpha * eta / om +
        q.beta * eta / om^2 + (q.beta - 1.0) * log1p(-eta)
    ahc = q.mb * ahs
    zeta2 = eta * q.c2
    for i in eachindex(q.d)
        gminus1 = eta / om +
            1.5 * q.d[i] * zeta2 / om^2 +
            0.5 * q.d[i]^2 * zeta2^2 / om^3
        ahc -= q.chain[i] * log1p(gminus1)
    end
    u = (8.0 * eta - 2.0 * eta^2) / om^4
    v = (20.0 * eta - 27.0 * eta^2 +
        12.0 * eta^3 - 2.0 * eta^4) / (om^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + q.mb * u + (1.0 - q.mb) * v)
    i1 = _poly(q.ac, eta)
    i2 = _poly(q.bc, eta)
    number_density = eta * q.number_factor
    adisp = -pi * number_density *
        (2.0 * i1 * q.s1 + q.mb * c1 * i2 * q.s2)
    return ahc + adisp
end

function _residual(T, rho, x, model)
    q = _prepare(T, x, model)
    eta = (pi / 6.0) * NUMBER_DENSITY_FACTOR * rho * q.D3
    return _energy(eta, q)
end

function _isotherm(T, x, model)
    q = _prepare(T, x, model)
    scale = 6.0 / (pi * NUMBER_DENSITY_FACTOR * q.D3)
    isfinite(scale) && scale > 0.0 ||
        throw(DomainError(scale, "density scale cannot be represented"))
    return (T=T, q=q, scale=scale)
end

# The seed eta has derivative eta and zero second derivative. Thus the
# jet derivatives are eta*a_eta and eta^2*a_etaeta.
function _sample(iso, eta::Float64)
    aj = _energy(_Jet(eta, eta, 0.0), iso.q)
    z = 1.0 + aj.d
    mechanical = 1.0 + 2.0 * aj.d + aj.h
    rho = iso.scale * eta
    return (
        eta=eta, rho=rho, P=rho * R * iso.T * z,
        Z=z, a=aj.v, mechanical=mechanical,
    )
end

_finite(s) = all(isfinite, (s.eta, s.rho, s.P, s.Z, s.a, s.mechanical))
_g(s) = s.a + (s.Z - 1.0) - log(s.Z)

function _unique_sorted(values)
    a = sort!(Float64.(collect(values)))
    result = Float64[]
    for v in a
        if isempty(result) ||
            abs(v - result[end]) > 1.0e-13 +
                1.0e-9 * max(abs(v), abs(result[end]))
            push!(result, v)
        end
    end
    return result
end

function _bisect_zero(f, a, b, fa, fb)
    fa == 0.0 && return a
    fb == 0.0 && return b
    for iteration in 1:80
        c = 0.5 * (a + b)
        (c == a || c == b) && break
        fc = f(c)
        isfinite(fc) || break
        fc == 0.0 && return c
        if signbit(fc) == signbit(fa)
            a = c
            fa = fc
        else
            b = c
            fb = fc
        end
    end
    return abs(fa) < abs(fb) ? a : b
end

function _golden_min(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc = f(c)
    fd = f(d)
    for iteration in 1:48
        if fc < fd
            b = d
            d = c
            fd = fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a = c
            c = d
            fc = fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

# Split an isotherm at stationary pressures. Refining sampled local
# minima of dP/drho helps detect close spinodals near a critical point.
function _profile(iso)
    logarithmic = [10.0^v for v in range(-12.0, log10(0.02); length=100)]
    linear = collect(range(0.02, SEARCH_PACKING; length=481))
    grid = vcat([0.0], logarithmic, linear[2:end])
    slopes = [_sample(iso, eta).mechanical for eta in grid]
    all(isfinite, slopes) || return NamedTuple[]
    f = eta -> _sample(iso, Float64(eta)).mechanical
    stationary = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        fa == 0.0 && push!(stationary, a)
        if signbit(fa) != signbit(fb)
            push!(stationary, _bisect_zero(f, a, b, fa, fb))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i] <= slopes[i - 1] && slopes[i] <= slopes[i + 1] &&
            (slopes[i] < slopes[i - 1] || slopes[i] < slopes[i + 1])
            eta, fm = _golden_min(f, grid[i - 1], grid[i + 1])
            if isfinite(fm) && fm < 0.0
                if slopes[i - 1] > 0.0
                    push!(stationary, _bisect_zero(
                        f, grid[i - 1], eta, slopes[i - 1], fm))
                end
                if slopes[i + 1] > 0.0
                    push!(stationary, _bisect_zero(
                        f, eta, grid[i + 1], fm, slopes[i + 1]))
                end
            end
        end
    end
    stationary = [
        eta for eta in _unique_sorted(stationary)
        if 0.0 < eta < SEARCH_PACKING
    ]
    boundaries = vcat([0.0], stationary, [SEARCH_PACKING])
    segments = NamedTuple[]
    for i in 1:(length(boundaries) - 1)
        a, b = boundaries[i], boundaries[i + 1]
        mid = _sample(iso, 0.5 * (a + b))
        sa, sb = _sample(iso, a), _sample(iso, b)
        if _finite(mid) && _finite(sa) && _finite(sb) &&
            mid.mechanical > 0.0 && sb.P > sa.P
            push!(segments, (lo=a, hi=b, Plo=sa.P, Phi=sb.P))
        end
    end
    return segments
end

function _root_interval(iso, P, segment)
    segment.Plo <= P <= segment.Phi || return nothing
    a, b = segment.lo, segment.hi
    eta = P / (iso.scale * R * iso.T)
    if !(a < eta < b)
        eta = 0.5 * (a + b)
    end
    tolerance = 2.0e-10 * P
    for iteration in 1:110
        s = _sample(iso, eta)
        _finite(s) || return nothing
        error = s.P - P
        if abs(error) <= tolerance && s.mechanical > 1.0e-12 && s.Z > 0.0
            return s
        end
        if error < 0.0
            a = eta
        else
            b = eta
        end
        slope = iso.scale * R * iso.T * s.mechanical
        candidate = eta - error / slope
        if !isfinite(candidate) || !(a < candidate < b)
            candidate = 0.5 * (a + b)
        end
        candidate == eta && break
        eta = candidate
    end
    best = nothing
    for candidate in (a, eta, b)
        s = _sample(iso, candidate)
        if _finite(s) && s.mechanical > 1.0e-12 && s.Z > 0.0 &&
            abs(s.P - P) <= 2.0e-9 * P
            if best === nothing || abs(s.P - P) < abs(best.P - P)
                best = s
            end
        end
    end
    return best
end

function _roots(iso, P, profile)
    roots = NamedTuple[]
    for segment in profile
        root = _root_interval(iso, P, segment)
        root === nothing || push!(roots, root)
    end
    sort!(roots; by=s -> s.rho)
    return roots
end

# For coexistence, do not replace a missing vapor/liquid branch by a
# root on another branch. The vapor branch must connect to zero density.
function _coexistence_root(iso, P, profile, liquid)
    isempty(profile) && return nothing
    if liquid
        return _root_interval(iso, P, profile[end])
    else
        profile[1].lo == 0.0 || return nothing
        return _root_interval(iso, P, profile[1])
    end
end

function _lnphi(T, rho, x, model, a, Z)
    n = length(x)
    if n == 1
        return [a + Z - 1.0 - log(Z)]
    end
    gradients = zeros(n)
    for k in 1:n
        xx = [
            _Jet(x[i], i == k ? 1.0 : 0.0, 0.0)
            for i in 1:n
        ]
        gradients[k] = _residual(T, rho, xx, model).d
    end
    correction = sum(x[i] * gradients[i] for i in 1:n)
    common = a + Z - 1.0 - log(Z) - correction
    return [common + gradients[i] for i in 1:n]
end

function _failed_state(n, status)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
        converged=false, status=status,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at a prescribed molar density.
Zero density returns the ideal-gas limit. Negative calculated pressure or
negative mechanical slope can occur inside the homogeneous unstable region;
they do not prevent evaluation of the equation of state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; positive=false)
    iso = _isotherm(T, xx, model)
    eta = rho / iso.scale
    0.0 <= eta < MAX_PACKING ||
        throw(DomainError(eta, "packing fraction is outside the physical domain"))
    s = _sample(iso, eta)
    if !_finite(s)
        return (
            P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
            status="Nonfinite equation-of-state result",
        )
    end
    return (
        P_Pa=s.P, Z=s.Z, Ares_J_mol=R * T * s.a,
        converged=true, status="ok", packing_fraction=eta,
        mechanically_stable=s.mechanical > 0.0,
        dP_drho=R * T * s.mechanical,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "stable", "vapor", or "liquid".
The required entropy field is the fixed-density residual entropy used in
the supplied public table. `Sres_PT_J_mol_K` uses the ideal gas at the same
temperature and pressure, as in Gross and Sadowski A.48.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _scalar(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    selected_phase = lowercase(String(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    iso = _isotherm(T, xx, model)
    profile = _profile(iso)
    roots = _roots(iso, P, profile)
    isempty(roots) && return _failed_state(length(xx),
        "No mechanically stable pressure root within the packing limit")
    index = if selected_phase == "vapor"
        1
    elseif selected_phase == "liquid"
        length(roots)
    else
        argmin([_g(s) for s in roots])
    end
    s = roots[index]
    aT = _residual(_Jet(T, 1.0, 0.0), s.rho, xx, model).d
    lnphi = _lnphi(T, s.rho, xx, model, s.a, s.Z)
    h = R * T * (-T * aT + s.Z - 1.0)
    entropy = -R * (s.a + T * aT)
    entropy_PT = entropy + R * log(s.Z)
    if !all(isfinite, (aT, h, entropy, entropy_PT)) || !all(isfinite, lnphi)
        return _failed_state(length(xx), "Nonfinite thermodynamic derivatives")
    end
    mean_mass = sum(xx[i] * masses[i] for i in eachindex(xx))
    return (
        rho_mol_m3=s.rho, rho_mass_kg_m3=s.rho * mean_mass * 1.0e-3,
        Z=s.Z, Ares_J_mol=R * T * s.a, Hres_J_mol=h,
        Sres_J_mol_K=entropy, Sres_PT_J_mol_K=entropy_PT,
        lnphi=lnphi, converged=true, status="ok",
        packing_fraction=s.eta, phase=selected_phase,
        pressure_residual_Pa=s.P - P,
        mechanically_stable=true,
    )
end

function _homogeneous_minimum(iso, P, profile, selected)
    roots = _roots(iso, P, profile)
    isempty(roots) && return false
    g = _g(selected)
    return all(g <= _g(other) + 5.0e-8 for other in roots)
end

function _saturation_trial(iso, profile, P)
    liquid = _coexistence_root(iso, P, profile, true)
    vapor = _coexistence_root(iso, P, profile, false)
    (liquid === nothing || vapor === nothing) && return nothing
    liquid.eta - vapor.eta > 1.0e-6 || return nothing
    f = _g(liquid) - _g(vapor)
    isfinite(f) || return nothing
    return (P=P, liquid=liquid, vapor=vapor, f=f)
end

# Used for pure endpoints and for initialization, not as a lookup table.
function _saturation(iso, profile)
    length(profile) >= 2 || return nothing
    profile[1].lo == 0.0 || return nothing
    lo = max(0.0, profile[1].Plo, profile[end].Plo)
    hi = min(profile[1].Phi, profile[end].Phi)
    isfinite(hi) && hi > lo && hi > 0.0 || return nothing
    width = hi - lo
    upper = hi - 1.0e-8 * width
    lower = lo > 0.0 ? lo + 1.0e-8 * width : upper * 1.0e-12
    0.0 < lower < upper || return nothing

    previous = nothing
    bracket = nothing
    for u in range(log(lower), log(upper); length=90)
        trial = _saturation_trial(iso, profile, exp(u))
        trial === nothing && continue
        if abs(trial.f) <= 1.0e-9
            return trial
        end
        if previous !== nothing && signbit(previous.f) != signbit(trial.f)
            bracket = (previous, trial)
            break
        end
        previous = trial
    end
    bracket === nothing && return nothing
    left, right = bracket
    a, b = log(left.P), log(right.P)
    best = abs(left.f) < abs(right.f) ? left : right
    for iteration in 1:85
        u = 0.5 * (a + b)
        (u == a || u == b) && break
        trial = _saturation_trial(iso, profile, exp(u))
        trial === nothing && return nothing
        abs(trial.f) < abs(best.f) && (best = trial)
        abs(trial.f) <= 1.0e-9 && return trial
        if signbit(trial.f) == signbit(left.f)
            a = u
            left = trial
        else
            b = u
            right = trial
        end
    end
    return abs(best.f) <= 1.0e-8 ? best : nothing
end

function _logistic_composition(v)
    if v >= 0.0
        t = exp(-v)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_trial(u, v, T, x, model, liquid_iso, liquid_profile, cache)
    isfinite(u) && isfinite(v) && abs(u) <= 700.0 && abs(v) <= 700.0 ||
        return nothing
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    liquid = _coexistence_root(liquid_iso, P, liquid_profile, true)
    liquid === nothing && return nothing
    vapor_data = get!(cache, v) do
        y = _logistic_composition(v)
        iso = _isotherm(T, y, model)
        (y=y, iso=iso, profile=_profile(iso))
    end
    vapor = _coexistence_root(
        vapor_data.iso, P, vapor_data.profile, false)
    vapor === nothing && return nothing
    gap = liquid.eta - vapor.eta
    gap > 1.0e-9 || return nothing
    lp = _lnphi(T, liquid.rho, x, model, liquid.a, liquid.Z)
    vp = _lnphi(T, vapor.rho, vapor_data.y, model, vapor.a, vapor.Z)
    all(isfinite, lp) && all(isfinite, vp) || return nothing
    f = (
        log(x[1]) + lp[1] - log(vapor_data.y[1]) - vp[1],
        log(x[2]) + lp[2] - log(vapor_data.y[2]) - vp[2],
    )
    all(isfinite, f) || return nothing
    # Scaling by phase separation discourages collapse onto y=x.
    score = hypot(f[1], f[2]) / max(gap, 1.0e-3)
    return (
        P=P, y=vapor_data.y, liquid=liquid, vapor=vapor,
        lp=lp, vp=vp, f=f, gap=gap, score=score,
        vapor_iso=vapor_data.iso, vapor_profile=vapor_data.profile,
    )
end

function _bubble_column(
    u, v, column, center, T, x, model, liquid_iso, liquid_profile, cache,
)
    step = 1.0e-4
    du = column == 1 ? step : 0.0
    dv = column == 2 ? step : 0.0
    plus = _bubble_trial(
        u + du, v + dv, T, x, model, liquid_iso, liquid_profile, cache)
    minus = _bubble_trial(
        u - du, v - dv, T, x, model, liquid_iso, liquid_profile, cache)
    if plus !== nothing && minus !== nothing
        return (
            (plus.f[1] - minus.f[1]) / (2.0 * step),
            (plus.f[2] - minus.f[2]) / (2.0 * step),
        )
    elseif plus !== nothing
        return (
            (plus.f[1] - center.f[1]) / step,
            (plus.f[2] - center.f[2]) / step,
        )
    elseif minus !== nothing
        return (
            (center.f[1] - minus.f[1]) / step,
            (center.f[2] - minus.f[2]) / step,
        )
    else
        return nothing
    end
end

function _bubble_newton(
    u, v, T, x, model, liquid_iso, liquid_profile, cache,
)
    trial = _bubble_trial(
        u, v, T, x, model, liquid_iso, liquid_profile, cache)
    trial === nothing && return nothing
    for iteration in 1:60
        if max(abs(trial.f[1]), abs(trial.f[2])) <= 1.0e-9
            trial.gap > 1.0e-6 || return nothing
            if _homogeneous_minimum(
                liquid_iso, trial.P, liquid_profile, trial.liquid) &&
                _homogeneous_minimum(
                    trial.vapor_iso, trial.P,
                    trial.vapor_profile, trial.vapor)
                return trial
            end
            return nothing
        end
        c1 = _bubble_column(
            u, v, 1, trial, T, x, model, liquid_iso, liquid_profile, cache)
        c2 = _bubble_column(
            u, v, 2, trial, T, x, model, liquid_iso, liquid_profile, cache)
        (c1 === nothing || c2 === nothing) && return nothing
        a, c = c1
        b, d = c2
        determinant = a * d - b * c
        scale = max(abs(a), abs(b), abs(c), abs(d))
        isfinite(determinant) && scale > 0.0 &&
            abs(determinant) > 1.0e-12 * scale^2 || return nothing
        du = (-d * trial.f[1] + b * trial.f[2]) / determinant
        dv = (c * trial.f[1] - a * trial.f[2]) / determinant
        isfinite(du) && isfinite(dv) || return nothing
        step_scale = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
        du /= step_scale
        dv /= step_scale
        accepted = false
        alpha = 1.0
        for backtrack in 1:18
            candidate = _bubble_trial(
                u + alpha * du, v + alpha * dv, T, x, model,
                liquid_iso, liquid_profile, cache)
            if candidate !== nothing &&
                candidate.score < trial.score * (1.0 - 1.0e-4 * alpha)
                u += alpha * du
                v += alpha * dv
                trial = candidate
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(status)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, status=status,
    )
end

function _bubble_result(trial, x, masses)
    liquid_mass = sum(x[i] * masses[i] for i in 1:2)
    vapor_mass = sum(trial.y[i] * masses[i] for i in 1:2)
    return (
        P_Pa=trial.P, y_vapor=copy(trial.y),
        rho_liquid_mol_m3=trial.liquid.rho,
        rho_vapor_mol_m3=trial.vapor.rho,
        rho_liquid_mass_kg_m3=trial.liquid.rho * liquid_mass * 1.0e-3,
        rho_vapor_mass_kg_m3=trial.vapor.rho * vapor_mass * 1.0e-3,
        lnphi_liquid=copy(trial.lp), lnphi_vapor=copy(trial.vp),
        fugacity_residual=max(abs(trial.f[1]), abs(trial.f[2])),
        converged=true, status="ok",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary vapor-liquid bubble point. Endpoint
compositions are handled as pure saturation calculations. A failed search,
missing coexistence, or unresolved critical limit returns converged=false.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses = _masses(molar_mass_g_mol, 2)
    liquid_iso = _isotherm(T, x, model)
    liquid_profile = _profile(liquid_iso)
    isempty(liquid_profile) &&
        return _failed_bubble("No usable liquid isotherm")

    if x[1] == 0.0 || x[2] == 0.0
        sat = _saturation(liquid_iso, liquid_profile)
        sat === nothing &&
            return _failed_bubble("No distinct pure-fluid saturation found")
        if !_homogeneous_minimum(
            liquid_iso, sat.P, liquid_profile, sat.liquid) ||
            !_homogeneous_minimum(
                liquid_iso, sat.P, liquid_profile, sat.vapor)
            return _failed_bubble("Pure coexistence is metastable")
        end
        lp = _lnphi(T, sat.liquid.rho, x, model, sat.liquid.a, sat.liquid.Z)
        vp = _lnphi(T, sat.vapor.rho, x, model, sat.vapor.a, sat.vapor.Z)
        active = x[1] == 0.0 ? 2 : 1
        f = lp[active] - vp[active]
        trial = (
            P=sat.P, y=x, liquid=sat.liquid, vapor=sat.vapor,
            lp=lp, vp=vp, f=(f, 0.0),
        )
        return _bubble_result(trial, x, masses)
    end

    pure_saturations = Any[nothing, nothing]
    for i in 1:2
        pure_x = i == 1 ? [1.0, 0.0] : [0.0, 1.0]
        iso = _isotherm(T, pure_x, model)
        pure_saturations[i] = _saturation(iso, _profile(iso))
    end
    characteristic = liquid_iso.scale * R * T * 0.02
    isfinite(characteristic) && characteristic > 0.0 ||
        return _failed_bubble("Pressure scale cannot be represented")

    pressures = Float64[]
    for factor in (1.0e-4, 1.0e-2, 0.1, 1.0, 5.0, 20.0)
        push!(pressures, characteristic * factor)
    end
    logit_x = log(x[1]) - log(x[2])
    generic_v = logit_x + 2.0 *
        (model.m[2] * model.epsilon[2] -
         model.m[1] * model.epsilon[1]) / T
    logits = Float64[
        generic_v, logit_x, logit_x - 3.0, logit_x + 3.0,
        logit_x - 8.0, logit_x + 8.0,
        -8.0, -4.0, -2.0, 0.0, 2.0, 4.0, 8.0,
    ]
    if pure_saturations[1] !== nothing && pure_saturations[2] !== nothing
        p1, p2 = pure_saturations[1].P, pure_saturations[2].P
        p0 = x[1] * p1 + x[2] * p2
        v0 = logit_x + log(p1) - log(p2)
        append!(logits, [v0, v0 - 1.0, v0 + 1.0])
        for factor in (0.3, 0.7, 1.0, 1.5, 3.0)
            push!(pressures, p0 * factor)
        end
    end
    for i in 1:2
        sat = pure_saturations[i]
        if sat !== nothing
            for factor in (0.2, 1.0, 5.0)
                push!(pressures, sat.P * factor)
                push!(pressures, x[i] * sat.P * factor)
            end
        end
    end
    pressures = _unique_sorted([
        p for p in pressures
        if isfinite(p) && p > 0.0 &&
            liquid_profile[end].Plo < p < liquid_profile[end].Phi
    ])
    logits = _unique_sorted([clamp(v, -700.0, 700.0) for v in logits])
    isempty(pressures) &&
        return _failed_bubble("No admissible starting pressure for liquid branch")

    cache = Dict{Float64, Any}()
    starts = NamedTuple[]
    for v in logits, P in pressures
        u = log(P)
        trial = _bubble_trial(
            u, v, T, x, model, liquid_iso, liquid_profile, cache)
        if trial !== nothing && trial.gap > 1.0e-5
            push!(starts, (u=u, v=v, trial=trial))
        end
    end
    isempty(starts) &&
        return _failed_bubble("No distinct vapor/liquid starting states found")
    sort!(starts; by=s -> s.trial.score)
    for i in 1:min(length(starts), 24)
        start = starts[i]
        trial = _bubble_newton(
            start.u, start.v, T, x, model, liquid_iso, liquid_profile, cache)
        trial === nothing || return _bubble_result(trial, x, masses)
    end
    return _failed_bubble(
        "Bubble search did not converge to distinct stable phases")
end

end