module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError

# Non-associating PC-SAFT, based on Gross and Sadowski (2001).
# The supplied PC-SAFT-Titan implementation by Daniel Cordier informed
# the equation review, including corrections to printed derivative equations.
# No compound database, external package, or external executable is required.

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const PACKING_LIMIT = Float64(pi) / (3.0 * sqrt(2.0))
const SEARCH_PACKING_MAX = PACKING_LIMIT - 1.0e-10

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# First derivatives with a small, fixed number of independent variables.
# State evaluations use directions T, molar density, and each unconstrained x_i.
struct _D{N} <: Number
    v::Float64
    g::NTuple{N,Float64}
end

function _seed(v::Real, j::Integer, ::Val{N}) where {N}
    return _D{N}(Float64(v), ntuple(i -> i == j ? 1.0 : 0.0, N))
end

Base.zero(a::_D{N}) where {N} =
    _D{N}(0.0, ntuple(_ -> 0.0, N))
Base.zero(::Type{_D{N}}) where {N} =
    _D{N}(0.0, ntuple(_ -> 0.0, N))

Base.:+(a::_D{N}, b::_D{N}) where {N} =
    _D{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N))
Base.:+(a::_D{N}, b::Real) where {N} =
    _D{N}(a.v + Float64(b), a.g)
Base.:+(a::Real, b::_D) = b + a

Base.:-(a::_D{N}) where {N} =
    _D{N}(-a.v, ntuple(i -> -a.g[i], N))
Base.:-(a::_D{N}, b::_D{N}) where {N} =
    _D{N}(a.v - b.v, ntuple(i -> a.g[i] - b.g[i], N))
Base.:-(a::_D{N}, b::Real) where {N} =
    _D{N}(a.v - Float64(b), a.g)
Base.:-(a::Real, b::_D{N}) where {N} =
    _D{N}(Float64(a) - b.v, ntuple(i -> -b.g[i], N))

Base.:*(a::_D{N}, b::_D{N}) where {N} =
    _D{N}(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N))
Base.:*(a::_D{N}, b::Real) where {N} =
    _D{N}(a.v * Float64(b), ntuple(i -> a.g[i] * Float64(b), N))
Base.:*(a::Real, b::_D) = b * a

function Base.:/(a::_D{N}, b::_D{N}) where {N}
    v = a.v / b.v
    return _D{N}(v, ntuple(i -> (a.g[i] - v * b.g[i]) / b.v, N))
end

Base.:/(a::_D{N}, b::Real) where {N} =
    _D{N}(a.v / Float64(b), ntuple(i -> a.g[i] / Float64(b), N))

function Base.:/(a::Real, b::_D{N}) where {N}
    v = Float64(a) / b.v
    return _D{N}(v, ntuple(i -> -v * b.g[i] / b.v, N))
end

Base.inv(a::_D) = 1.0 / a

function Base.:^(a::_D{N}, n::Integer) where {N}
    n == 0 && return _D{N}(1.0, ntuple(_ -> 0.0, N))
    n == 1 && return a
    v = a.v^n
    c = n * a.v^(n - 1)
    return _D{N}(v, ntuple(i -> c * a.g[i], N))
end

function Base.exp(a::_D{N}) where {N}
    v = exp(a.v)
    return _D{N}(v, ntuple(i -> v * a.g[i], N))
end

Base.log(a::_D{N}) where {N} =
    _D{N}(log(a.v), ntuple(i -> a.g[i] / a.v, N))
Base.log1p(a::_D{N}) where {N} =
    _D{N}(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), N))

# Table 1 of Gross and Sadowski (2001), coefficient order i = 0,...,6.
const _A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const _A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const _A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const _B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const _B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const _B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(value, name; allow_zero=false)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$name must be finite"))
    if allow_zero
        v >= 0.0 || throw(ArgumentError("$name must be nonnegative"))
    else
        v > 0.0 || throw(ArgumentError("$name must be positive"))
    end
    return v
end

function _vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _model(m, sigma_A, epsilon_K, kij)
    mv = _vector(m, "m")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all segment energies must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            tolerance = 1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i]))
            abs(kv[i, j] - kv[j, i]) <= tolerance ||
                throw(ArgumentError("kij must be symmetric"))
            mean_k = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = mean_k
            kv[j, i] = mean_k
        end
    end
    return _Model(mv, sv, ev, kv)
end

function _composition(x, n)
    xv = _vector(x, "composition")
    length(xv) == n ||
        throw(ArgumentError("composition and component parameters have different lengths"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-10"))
    return xv ./ sx
end

function _masses(masses, n)
    mm = _vector(masses, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar masses and component parameters have different lengths"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = lowercase(strip(String(phase)))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

# Quantities independent of density at fixed T and x.
# This function also accepts derivative numbers. It must not normalize x:
# fugacity requires independent mole-fraction derivatives at fixed number density.
function _prepare(T, x, model::_Model)
    ncomp = length(model.m)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:ncomp
    ]

    s0 = zero(T + x[1])
    s1 = zero(s0)
    s2 = zero(s0)
    s3 = zero(s0)
    for i in 1:ncomp
        w = x[i] * model.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end

    u = (s0 - 1.0) / s0
    v = (s0 - 2.0) / s0
    aa = [_A0[i] + u * _A1[i] + u * v * _A2[i] for i in 1:7]
    bb = [_B0[i] + u * _B1[i] + u * v * _B2[i] for i in 1:7]

    mix1 = zero(s0)
    mix2 = zero(s0)
    for i in 1:ncomp, j in 1:ncomp
        sij = 0.5 * (model.sigma[i] + model.sigma[j])
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j])
        eT = eij / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        mix1 += w * eT
        mix2 += w * eT^2
    end

    return (
        mbar=s0,
        s3=s3,
        h1=3.0 * s1 * s2 / (s0 * s3),
        h2=s2^3 / (s0 * s3^2),
        gcoef=[0.5 * d[i] * s2 / s3 for i in 1:ncomp],
        chain=[x[i] * (model.m[i] - 1.0) for i in 1:ncomp],
        aa=aa,
        bb=bb,
        mix1=mix1,
        mix2=mix2,
        factor=(Float64(pi) / 6.0) * NUMBER_DENSITY_FACTOR * s3
    )
end

# Return I(eta) and d[eta I(eta)]/d eta using Horner evaluation.
function _integral(c, eta)
    a = c[end]
    b = length(c) * c[end]
    for j in (length(c) - 1):-1:1
        a = a * eta + c[j]
        b = b * eta + j * c[j]
    end
    return a, b
end

# Shared residual Helmholtz and compressibility core.
# Moment ratios eliminate the apparent zero-density divisions in Eq. A.6.
function _eos_eta(eta, p)
    om = 1.0 - eta
    om2 = om^2
    om3 = om^3
    om4 = om^4

    ahs = p.h1 * eta / om + p.h2 * eta / om2 +
          (p.h2 - 1.0) * log1p(-eta)
    zhs = eta / om + p.h1 * eta / om2 +
          p.h2 * eta^2 * (3.0 - eta) / om3

    ahc = p.mbar * ahs
    zhc = p.mbar * zhs
    for i in eachindex(p.chain)
        t = p.gcoef[i] * eta
        g = 1.0 / om + 3.0 * t / om2 + 2.0 * t^2 / om3
        rho_dg = eta / om2 +
                 3.0 * t / om2 + 6.0 * t * eta / om3 +
                 4.0 * t^2 / om3 + 6.0 * t^2 * eta / om4
        ahc -= p.chain[i] * log(g)
        zhc -= p.chain[i] * rho_dg / g
    end

    f = (8.0 * eta - 2.0 * eta^2) / om4
    h = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om2 * (2.0 - eta)^2)

    # The second expression in printed Eq. A.11 needs the reciprocal.
    c1 = 1.0 / (1.0 + p.mbar * f + (1.0 - p.mbar) * h)

    # C2 = dC1/deta, including the leading minus sign.
    c2 = -c1^2 * (
        p.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - p.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om3 * (2.0 - eta)^3)
    )

    i1, j1 = _integral(p.aa, eta)
    i2, j2 = _integral(p.bb, eta)
    number_density = (6.0 / Float64(pi)) * eta / p.s3

    adisp = -2.0 * pi * number_density * i1 * p.mix1 -
            pi * number_density * p.mbar * c1 * i2 * p.mix2
    zdisp = -2.0 * pi * number_density * j1 * p.mix1 -
            pi * number_density * p.mbar *
            (c1 * j2 + c2 * eta * i2) * p.mix2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, zhc=zhc, zdisp=zdisp)
end

function _check_eta(eta)
    isfinite(eta) && 0.0 <= eta < PACKING_LIMIT ||
        throw(DomainError(eta, "packing fraction must lie in [0, pi/(3sqrt(2)))"))
    return eta
end

function _finite_eos(e)
    isfinite(e.a) && isfinite(e.Z) ||
        throw(ConvergenceError("EOS evaluation produced a nonfinite value"))
    return e
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Inputs use K, mol/m3,
angstrom, and epsilon/k in K. A zero density returns the ideal-gas limit.
A negative calculated pressure is a formal EOS value, not a stable phase claim.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; allow_zero=true)
    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    p = _prepare(T, xv, model)
    eta = _check_eta(rho * p.factor)
    e = _finite_eos(_eos_eta(eta, p))
    pressure = rho * R * T * e.Z
    ares = R * T * e.a
    isfinite(pressure) && isfinite(ares) ||
        throw(ConvergenceError("pressure or Helmholtz energy overflowed"))
    return (P_Pa=pressure, Z=e.Z, Ares_J_mol=ares, converged=true)
end

# q = eta*Z is proportional to pressure at fixed T,x.
function _q(eta::Float64, p)
    e = _finite_eos(_eos_eta(eta, p))
    q = eta * e.Z
    isfinite(q) || throw(ConvergenceError("nonfinite pressure during root search"))
    return q
end

function _slope(eta::Float64, p)
    ed = _eos_eta(_D{1}(eta, (1.0,)), p)
    slope = ed.Z.v + eta * ed.Z.g[1]
    isfinite(slope) ||
        throw(ConvergenceError("nonfinite pressure derivative during root search"))
    return slope
end

struct _Branch
    lo::Float64
    hi::Float64
    qlo::Float64
    qhi::Float64
end

function _golden_minimum(f, a::Float64, b::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc = f(c)
    fd = f(d)
    for _ in 1:48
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
    return fc <= fd ? (c, fc) : (d, fd)
end

function _slope_zero(p, a::Float64, b::Float64, fa::Float64, fb::Float64)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ConvergenceError("invalid spinodal bracket"))
    for _ in 1:90
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && return mid
        fm = _slope(mid, p)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
        b - a <= 2.0e-14 && return a + 0.5 * (b - a)
    end
    return a + 0.5 * (b - a)
end

# Locate positive-compressibility intervals. Refine sampled slope minima
# to detect a narrow negative-slope pocket near a critical point.
function _branches(p)
    isfinite(p.factor) && p.factor > 0.0 ||
        throw(ConvergenceError("invalid density conversion factor"))

    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(0.03); length=64)),
        collect(range(0.03, SEARCH_PACKING_MAX; length=257))
    )
    sort!(grid)
    unique!(grid)
    slopes = [_slope(t, p) for t in grid]
    extra = Float64[]

    for i in 2:(length(grid) - 1)
        if slopes[i] <= slopes[i - 1] && slopes[i] <= slopes[i + 1] &&
           (slopes[i] < slopes[i - 1] || slopes[i] < slopes[i + 1])
            minimum_eta, minimum_slope =
                _golden_minimum(t -> _slope(t, p), grid[i - 1], grid[i + 1])
            minimum_slope < 0.0 && push!(extra, minimum_eta)
        end
    end

    if !isempty(extra)
        append!(grid, extra)
        sort!(grid)
        unique!(grid)
        slopes = [_slope(t, p) for t in grid]
    end

    boundaries = [0.0, SEARCH_PACKING_MAX]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        fa == 0.0 && push!(boundaries, a)
        fb == 0.0 && push!(boundaries, b)
        if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            push!(boundaries, _slope_zero(p, a, b, fa, fb))
        end
    end

    sort!(boundaries)
    unique!(boundaries)
    result = _Branch[]
    for i in 1:(length(boundaries) - 1)
        a, b = boundaries[i], boundaries[i + 1]
        b > a || continue
        if _slope(a + 0.5 * (b - a), p) > 0.0
            qa = _q(a, p)
            qb = _q(b, p)
            qb > qa && push!(result, _Branch(a, b, qa, qb))
        end
    end
    isempty(result) &&
        throw(ConvergenceError("no mechanically stable density interval was found"))
    return result
end

function _root_on_branch(target::Float64, p, branch::_Branch)
    branch.qlo <= target <= branch.qhi ||
        throw(ConvergenceError("target pressure is outside the density bracket"))
    target == branch.qlo && return branch.lo
    target == branch.qhi && return branch.hi

    lo, hi = branch.lo, branch.hi
    eta = clamp(target, lo, hi)
    if eta <= lo || eta >= hi
        eta = lo + 0.5 * (hi - lo)
    end

    best_eta = eta
    best_error = Inf
    best_tolerance = 0.0

    for iteration in 1:160
        e = _finite_eos(_eos_eta(eta, p))
        f = eta * e.Z - target
        tolerance = 2.0e-12 * abs(target) +
                    32.0 * eps(Float64) * eta *
                    (1.0 + abs(e.zhc) + abs(e.zdisp))
        if abs(f) < best_error
            best_error = abs(f)
            best_eta = eta
            best_tolerance = tolerance
        end
        abs(f) <= tolerance && return eta

        if f > 0.0
            hi = eta
        else
            lo = eta
        end

        slope = _slope(eta, p)
        candidate = slope > 0.0 ? eta - f / slope : NaN
        if !isfinite(candidate) || candidate <= lo || candidate >= hi ||
           iteration % 8 == 0
            candidate = lo + 0.5 * (hi - lo)
        end

        if candidate == eta || candidate == lo || candidate == hi
            candidate = lo + 0.5 * (hi - lo)
            if candidate == lo || candidate == hi
                best_error <= 16.0 * best_tolerance && return best_eta
                break
            end
        end
        eta = candidate
    end
    best_error <= 16.0 * best_tolerance && return best_eta
    throw(ConvergenceError("density root did not meet its pressure residual tolerance"))
end

function _density_roots(T::Float64, P::Float64, p, branches)
    target = (P / (R * T)) * p.factor
    isfinite(target) && target > 0.0 ||
        throw(ConvergenceError("target reduced pressure is outside floating-point range"))
    roots = Float64[]
    for branch in branches
        if branch.qlo <= target <= branch.qhi
            eta = _root_on_branch(target, p, branch)
            if eta > 0.0 && (
                isempty(roots) ||
                abs(eta - roots[end]) >
                1.0e-11 * max(abs(eta), abs(roots[end]), 1.0e-8)
            )
                push!(roots, eta)
            end
        end
    end
    isempty(roots) &&
        throw(ConvergenceError("no admissible density root at the specified T and P"))
    return roots
end

# Thermodynamics at an already determined positive density.
# Z from the prescribed pressure avoids cancellation in log(Z) for liquids
# at low pressure. EOS pressure closure is also retained as a diagnostic.
function _properties(T::Float64, rho::Float64, x, model::_Model, P::Float64)
    n = length(x)
    directions = Val(n + 2)
    td = _seed(T, 1, directions)
    rd = _seed(rho, 2, directions)
    xd = [_seed(x[i], i + 2, directions) for i in 1:n]
    pd = _prepare(td, xd, model)
    e = _eos_eta(rd * pd.factor, pd)

    a = e.a.v
    all(isfinite, e.a.g) && isfinite(a) && isfinite(e.Z.v) ||
        throw(ConvergenceError("nonfinite Helmholtz energy or derivative"))

    Z = P / (rho * R * T)
    isfinite(Z) && Z > 0.0 ||
        throw(ConvergenceError("nonpositive compressibility at the selected state"))

    weighted_gradient = 0.0
    for i in 1:n
        weighted_gradient += x[i] * e.a.g[i + 2]
    end
    mu = [
        a + (Z - 1.0) + e.a.g[i + 2] - weighted_gradient
        for i in 1:n
    ]
    lnphi = mu .- log(Z)

    h_RT = -T * e.a.g[1] + (Z - 1.0)
    s_R = -a - T * e.a.g[1]
    s_PT_R = s_R + log(Z)
    eos_pressure = rho * R * T * e.Z.v

    all(isfinite, lnphi) && isfinite(h_RT) && isfinite(s_R) &&
        isfinite(s_PT_R) && isfinite(eos_pressure) ||
        throw(ConvergenceError("nonfinite derived thermodynamic property"))

    return (
        a=a,
        Z=Z,
        Z_eos=e.Z.v,
        lnphi=lnphi,
        mu_res_RT=mu,
        h_RT=h_RT,
        s_R=s_R,
        s_PT_R=s_PT_R,
        eos_pressure=eos_pressure,
        density_derivative=e.a.g[2]
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return density, Z, residual Helmholtz energy, residual enthalpy, residual
entropy, and log fugacity coefficients. phase is "stable", "vapor", or "liquid".

Sres_J_mol_K uses the same-T,same-density ideal-gas reference of the supplied
public table. Sres_PT_J_mol_K uses the same-T,same-pressure reference.
"stable" compares homogeneous roots at the specified composition; it is not
a mixture flash calculation.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _scalar(T_K, "T_K")
    P = _scalar(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    mm = _masses(molar_mass_g_mol, length(model.m))
    requested_phase = _phase(phase)

    p = _prepare(T, xv, model)
    branches = _branches(p)
    roots = _density_roots(T, P, p, branches)

    index = 1
    if requested_phase == "liquid"
        index = length(roots)
    elseif requested_phase == "stable"
        gibbs = Float64[]
        for eta in roots
            e = _finite_eos(_eos_eta(eta, p))
            rho = eta / p.factor
            Z = P / (rho * R * T)
            push!(gibbs, e.a + Z - 1.0 - log(Z))
        end
        index = argmin(gibbs)
    end

    eta = roots[index]
    rho = eta / p.factor
    props = _properties(T, rho, xv, model, P)
    mean_mass = sum(xv .* mm) * 1.0e-3
    ares = R * T * props.a
    hres = R * T * props.h_RT
    sres = R * props.s_R
    sres_PT = R * props.s_PT_R
    mass_density = rho * mean_mass

    all(isfinite, (rho, mass_density, ares, hres, sres, sres_PT)) ||
        throw(ConvergenceError("a returned state property overflowed"))

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        Z=props.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Sres_PT_J_mol_K=sres_PT,
        lnphi=props.lnphi,
        converged=true,
        eta=eta,
        phase=requested_phase,
        root_count=length(roots),
        pressure_residual_Pa=props.eos_pressure - P
    )
end

function _pure_model(model::_Model, i::Integer)
    return _Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1)
    )
end

# Pure saturation uses equal residual Gibbs energies on the outer density
# branches, bracketed over the pressure interval in which both roots exist.
function _saturation_difference(logq::Float64, p, vapor::_Branch, liquid::_Branch)
    q = exp(logq)
    ev = _root_on_branch(q, p, vapor)
    el = _root_on_branch(q, p, liquid)
    el > ev * (1.0 + 1.0e-7) ||
        throw(ConvergenceError("coexisting densities have merged"))
    av = _finite_eos(_eos_eta(ev, p)).a
    al = _finite_eos(_eos_eta(el, p)).a
    zv = q / ev
    zl = q / el
    difference = al - av + zl - zv + log(el / ev)
    isfinite(difference) ||
        throw(ConvergenceError("nonfinite pure-fluid fugacity residual"))
    return difference, ev, el
end

function _saturation(T::Float64, model::_Model)
    length(model.m) == 1 ||
        throw(ArgumentError("internal saturation calculation requires one component"))
    p = _prepare(T, [1.0], model)
    branches = _branches(p)
    length(branches) >= 2 ||
        throw(ConvergenceError("no distinct liquid and vapor branches at this temperature"))
    vapor, liquid = first(branches), last(branches)

    qlo = max(0.0, vapor.qlo, liquid.qlo)
    qhi = min(vapor.qhi, liquid.qhi)
    qhi > qlo && qhi > 0.0 ||
        throw(ConvergenceError("liquid and vapor branches have no common positive pressure"))

    width = qhi - qlo
    upper = qhi - max(1.0e-9 * width, 4.0 * eps(Float64) * abs(qhi))
    upper > qlo ||
        throw(ConvergenceError("coexistence pressure interval is numerically unresolved"))
    ub = log(upper)
    fb, _, _ = _saturation_difference(ub, p, vapor, liquid)

    ua = qlo > 0.0 ? log(qlo + 1.0e-9 * width) : ub - 32.0
    fa, _, _ = _saturation_difference(ua, p, vapor, liquid)

    if qlo == 0.0
        for _ in 1:18
            (fa == 0.0 || fb == 0.0 || signbit(fa) != signbit(fb)) && break
            ua -= 32.0
            ua > -680.0 ||
                throw(ConvergenceError("saturation pressure is below the supported numeric range"))
            fa, _, _ = _saturation_difference(ua, p, vapor, liquid)
        end
    end

    (fa == 0.0 || fb == 0.0 || signbit(fa) != signbit(fb)) ||
        throw(ConvergenceError("pure-fluid saturation fugacity could not be bracketed"))

    u = 0.5 * (ua + ub)
    residual = Inf
    ev = 0.0
    el = 0.0
    iterations = 0
    for iteration in 1:110
        iterations = iteration
        if fa == 0.0
            u = ua
        elseif fb == 0.0
            u = ub
        else
            u = ua + 0.5 * (ub - ua)
        end
        residual, ev, el = _saturation_difference(u, p, vapor, liquid)
        if abs(residual) <= 3.0e-11 || ub - ua <= 2.0e-12
            break
        end
        if signbit(residual) == signbit(fa)
            ua = u
            fa = residual
        else
            ub = u
            fb = residual
        end
        iteration == 110 &&
            throw(ConvergenceError("pure-fluid saturation iteration did not converge"))
    end

    pressure = exp(u) * R * T / p.factor
    isfinite(pressure) && pressure > 0.0 ||
        throw(ConvergenceError("invalid saturation pressure"))
    rho_v = ev / p.factor
    rho_l = el / p.factor

    error_v = rho_v * R * T * _eos_eta(ev, p).Z - pressure
    error_l = rho_l * R * T * _eos_eta(el, p).Z - pressure
    max(abs(error_v), abs(error_l)) <= 1.0e-5 + 2.0e-8 * pressure ||
        throw(ConvergenceError("saturation pressure closure is insufficient"))

    return (
        P_Pa=pressure,
        rho_liquid_mol_m3=rho_l,
        rho_vapor_mol_m3=rho_v,
        fugacity_residual=abs(residual),
        iterations=iterations
    )
end

function _logsum2(a::Float64, b::Float64)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

# Compute both fractions explicitly, retaining a small second component even
# when the larger component rounds to one.
function _logistic_pair(v::Float64)
    if v >= 0.0
        t = exp(-v)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

_norm2(r) = max(abs(r[1]), abs(r[2]))

function _bubble_evaluation(T, P, y, x, model, liquid_p, liquid_branches)
    liquid_roots = _density_roots(T, P, liquid_p, liquid_branches)
    vapor_p = _prepare(T, y, model)
    vapor_branches = _branches(vapor_p)
    vapor_roots = _density_roots(T, P, vapor_p, vapor_branches)

    rho_l = last(liquid_roots) / liquid_p.factor
    rho_v = first(vapor_roots) / vapor_p.factor
    rho_l > rho_v * (1.0 + 1.0e-7) ||
        throw(ConvergenceError("trial point does not have distinct liquid and vapor densities"))

    lp = _properties(T, rho_l, x, model, P)
    vp = _properties(T, rho_v, y, model, P)
    residual = [
        log(x[i]) + lp.lnphi[i] - log(y[i]) - vp.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, residual) ||
        throw(ConvergenceError("nonfinite bubble-point fugacity residual"))

    return (
        r=residual,
        P=P,
        y=y,
        rho_l=rho_l,
        rho_v=rho_v,
        lnphi_l=lp.lnphi,
        lnphi_v=vp.lnphi,
        error_l=lp.eos_pressure - P,
        error_v=vp.eos_pressure - P
    )
end

function _try_bubble(u, v, T, x, model, liquid_p, liquid_branches)
    isfinite(u) && isfinite(v) && abs(u) < 650.0 && abs(v) < 650.0 ||
        return nothing
    y = _logistic_pair(v)
    try
        return _bubble_evaluation(
            T, exp(u), y, x, model, liquid_p, liquid_branches
        )
    catch err
        if err isa ConvergenceError || err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_column(evaluate, u, v, current, column)
    step = 2.0e-4
    du = column == 1 ? step : 0.0
    dv = column == 2 ? step : 0.0
    plus = evaluate(u + du, v + dv)
    minus = evaluate(u - du, v - dv)
    if plus !== nothing && minus !== nothing
        return (
            (plus.r[1] - minus.r[1]) / (2.0 * step),
            (plus.r[2] - minus.r[2]) / (2.0 * step)
        )
    elseif plus !== nothing
        return (
            (plus.r[1] - current.r[1]) / step,
            (plus.r[2] - current.r[2]) / step
        )
    elseif minus !== nothing
        return (
            (current.r[1] - minus.r[1]) / step,
            (current.r[2] - minus.r[2]) / step
        )
    end
    return nothing
end

function _newton_bubble(T, x, model, liquid_p, liquid_branches, initial_u, initial_v)
    evaluate = (u, v) ->
        _try_bubble(u, v, T, x, model, liquid_p, liquid_branches)
    u, v = initial_u, initial_v
    current = evaluate(u, v)
    current === nothing && return nothing

    for iteration in 1:60
        residual_norm = _norm2(current.r)
        if residual_norm <= 2.0e-9
            pressure_error = max(abs(current.error_l), abs(current.error_v))
            pressure_error <= 1.0e-5 + 2.0e-8 * current.P ||
                return nothing
            return merge(current, (iterations=iteration,))
        end

        col1 = _bubble_column(evaluate, u, v, current, 1)
        col2 = _bubble_column(evaluate, u, v, current, 2)
        (col1 === nothing || col2 === nothing) && return nothing

        j11, j21 = col1
        j12, j22 = col2
        r1, r2 = current.r
        determinant = j11 * j22 - j12 * j21
        determinant_scale = abs(j11 * j22) + abs(j12 * j21) + 1.0e-30

        if abs(determinant) > 1.0e-12 * determinant_scale
            du = (-j22 * r1 + j12 * r2) / determinant
            dv = (j21 * r1 - j11 * r2) / determinant
        else
            magnitude = j11^2 + j12^2 + j21^2 + j22^2
            magnitude > 1.0e-25 || return nothing
            du = -(j11 * r1 + j21 * r2) / magnitude
            dv = -(j12 * r1 + j22 * r2) / magnitude
        end
        isfinite(du) && isfinite(dv) || return nothing

        scale = min(
            1.0,
            2.0 / max(abs(du), 1.0e-300),
            4.0 / max(abs(dv), 1.0e-300)
        )
        du *= scale
        dv *= scale
        accepted = false

        for line_iteration in 0:18
            fraction = 2.0^(-line_iteration)
            trial_u = u + fraction * du
            trial_v = v + fraction * dv
            trial = evaluate(trial_u, trial_v)
            if trial !== nothing &&
               _norm2(trial.r) < residual_norm * (1.0 - 1.0e-4 * fraction)
                u, v = trial_u, trial_v
                current = trial
                accepted = true
                break
            end
        end

        # A damped fugacity-ratio update is a fallback when Newton's direction
        # approaches a phase boundary.
        if !accepted
            logw1 = log(x[1]) + current.lnphi_l[1] - current.lnphi_v[1]
            logw2 = log(x[2]) + current.lnphi_l[2] - current.lnphi_v[2]
            du = clamp(_logsum2(logw1, logw2), -1.5, 1.5)
            dv = clamp(logw1 - logw2 - v, -3.0, 3.0)
            for line_iteration in 0:16
                fraction = 2.0^(-line_iteration)
                trial_u = u + fraction * du
                trial_v = v + fraction * dv
                trial = evaluate(trial_u, trial_v)
                if trial !== nothing && _norm2(trial.r) < residual_norm
                    u, v = trial_u, trial_v
                    current = trial
                    accepted = true
                    break
                end
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_seeds(T, x, model, liquid_p, liquid_branches)
    # Pure saturation pressures, when available, provide initial estimates.
    # For a supercritical pure component, a pressure from the EOS density scale
    # supplies only an initial guess; convergence never depends on that estimate.
    pure_pressures = zeros(2)
    for i in 1:2
        pure = _pure_model(model, i)
        pp = _prepare(T, [1.0], pure)
        pure_pressures[i] = 0.03 * R * T / pp.factor
        try
            pure_pressures[i] = _saturation(T, pure).P_Pa
        catch err
            if !(err isa ConvergenceError || err isa DomainError || err isa OverflowError)
                rethrow()
            end
        end
        isfinite(pure_pressures[i]) && pure_pressures[i] > 0.0 ||
            throw(ConvergenceError("could not construct a finite initial pressure"))
    end

    w1 = log(x[1]) + log(pure_pressures[1])
    w2 = log(x[2]) + log(pure_pressures[2])
    u0 = _logsum2(w1, w2)
    v0 = w1 - w2
    seeds = Tuple{Float64,Float64}[
        (u0, v0),
        (u0 + log(0.3), v0),
        (u0 + log(3.0), v0)
    ]

    # Low-pressure liquid fugacities provide mixture-specific volatility guesses,
    # including cases with a supercritical light component.
    pressure_scale = R * T / liquid_p.factor
    minimum_liquid_pressure =
        max(0.0, last(liquid_branches).qlo) * pressure_scale
    reference_pressures = [
        max(pressure_scale * 1.0e-6,
            minimum_liquid_pressure + pressure_scale * 1.0e-5),
        max(pressure_scale * 1.0e-3,
            minimum_liquid_pressure + pressure_scale * 1.0e-4),
        max(exp(u0),
            minimum_liquid_pressure + pressure_scale * 1.0e-4)
    ]

    for pref in reference_pressures
        try
            roots = _density_roots(T, pref, liquid_p, liquid_branches)
            rho = last(roots) / liquid_p.factor
            props = _properties(T, rho, x, model, pref)
            a = log(x[1]) + props.lnphi[1] + log(pref)
            b = log(x[2]) + props.lnphi[2] + log(pref)
            uu = _logsum2(a, b)
            vv = a - b
            if isfinite(uu) && isfinite(vv)
                push!(seeds, (uu, vv))
                push!(seeds, (uu + log(0.5), vv))
                push!(seeds, (uu + log(2.0), vv))
            end
        catch err
            if !(err isa ConvergenceError || err isa DomainError || err isa OverflowError)
                rethrow()
            end
        end
    end

    push!(seeds, (u0, v0 - 2.0))
    push!(seeds, (u0, v0 + 2.0))
    for y1 in (0.05, 0.5, 0.95)
        push!(seeds, (u0, log(y1) - log1p(-y1)))
    end
    return unique(seeds)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary liquid-vapor equilibrium at the specified liquid
composition. Return pressure, normalized vapor composition, and phase densities.
Pure endpoints are handled by a pure-component saturation calculation.
Failure to find distinct coexisting phases raises ConvergenceError.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _scalar(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two component entries"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] == 0.0 ? 2 : 1
        sat = _saturation(T, _pure_model(model, active))
        return (
            P_Pa=sat.P_Pa,
            y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
            rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
            converged=true,
            fugacity_residual=sat.fugacity_residual,
            iterations=sat.iterations
        )
    end

    liquid_p = _prepare(T, x, model)
    liquid_branches = _branches(liquid_p)
    seeds = _bubble_seeds(T, x, model, liquid_p, liquid_branches)

    for (u, v) in seeds
        result = _newton_bubble(
            T, x, model, liquid_p, liquid_branches, u, v
        )
        if result !== nothing
            y = result.y ./ sum(result.y)
            return (
                P_Pa=result.P,
                y_vapor=y,
                rho_liquid_mol_m3=result.rho_l,
                rho_vapor_mol_m3=result.rho_v,
                converged=true,
                fugacity_residual=_norm2(result.r),
                iterations=result.iterations
            )
        end
    end

    throw(ConvergenceError(
        "no distinct binary bubble point converged at this temperature and " *
        "liquid composition; coexistence may be absent or numerically unresolved"
    ))
end

end