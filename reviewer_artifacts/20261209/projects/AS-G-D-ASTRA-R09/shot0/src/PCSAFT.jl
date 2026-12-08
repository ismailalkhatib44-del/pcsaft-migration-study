module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Each row corresponds to a power of eta, starting at zero.
# Full-precision coefficients from the supplied Gross Fortran.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)
const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2.0, 0.34975477607218 * 2.0, -0.12787874908050 * 2.0),
    (-1.33419498282114 * 3.0, 1.29752244631769 * 3.0, -3.05195205099107 * 3.0),
    (-5.25089420371162 * 4.0, -4.30386791194303 * 4.0, 5.16051899359931 * 4.0),
    (5.37112827253230 * 5.0, 38.5344528930499 * 5.0, -7.76088601041257 * 5.0),
    (34.4252230677698 * 6.0, -26.9710769414608 * 6.0, 15.6044623461691 * 6.0),
    (-50.8003365888685 * 7.0, -23.6010990650801 * 7.0, -4.23812936930675 * 7.0)
)

# A directional second-order jet. dd is the actual second derivative,
# not a Taylor coefficient. No external differentiation package is used.
struct _J
    v::Float64
    d::Float64
    dd::Float64
end

_J(x::Real) = _J(Float64(x), 0.0, 0.0)

Base.:+(a::_J, b::_J) = _J(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_J, b::Real) = a + _J(b)
Base.:+(a::Real, b::_J) = _J(a) + b
Base.:-(a::_J) = _J(-a.v, -a.d, -a.dd)
Base.:-(a::_J, b::_J) = a + (-b)
Base.:-(a::_J, b::Real) = a - _J(b)
Base.:-(a::Real, b::_J) = _J(a) - b
Base.:*(a::_J, b::_J) = _J(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::_J, b::Real) = a * _J(b)
Base.:*(a::Real, b::_J) = _J(a) * b

function Base.inv(a::_J)
    z = inv(a.v)
    return _J(z, -a.d * z^2, 2.0 * a.d^2 * z^3 - a.dd * z^2)
end

Base.:/(a::_J, b::_J) = a * inv(b)
Base.:/(a::_J, b::Real) = a * inv(_J(b))
Base.:/(a::Real, b::_J) = _J(a) * inv(b)

function Base.:^(a::_J, n::Integer)
    n == 0 && return _J(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return _J(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2
    )
end

function Base.exp(a::_J)
    z = exp(a.v)
    return _J(z, z * a.d, z * (a.dd + a.d^2))
end

function Base.log(a::_J)
    return _J(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::_J)
    s = 1.0 + a.v
    return _J(log1p(a.v), a.d / s, a.dd / s - (a.d / s)^2)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    b1::Matrix{Float64}
    b2::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    (isfinite(z) && z > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _inputs(x, m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    xx = _vector(x, "x")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(ss) == n && length(ee) == n && length(xx) == n) ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(z -> z >= 0.0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be n by n"))
    all(z -> z isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            tol = 1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            z = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = z
            kk[j, i] = z
        end
    end

    b1 = zeros(n, n)
    b2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * (ss[i] + ss[j])
        eij = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
        w = mm[i] * mm[j] * sij^3
        b1[i, j] = w * eij
        b2[i, j] = w * eij^2
    end
    (all(isfinite, b1) && all(isfinite, b2)) ||
        throw(ArgumentError("parameter products exceed floating-point range"))
    return xx, _Model(mm, ss, ee, b1, b2)
end

function _masses(masses, n)
    a = _vector(masses, "molar_mass_g_mol")
    length(a) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(z -> z > 0.0, a) || throw(ArgumentError("molar masses must be positive"))
    return a
end

function _submodel(p::_Model, i)
    return _Model(
        [p.m[i]], [p.sigma[i]], [p.epsilon[i]],
        reshape([p.b1[i, i]], 1, 1),
        reshape([p.b2[i, i]], 1, 1)
    )
end

function _c3(T, x, p::_Model)
    z = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        z += x[i] * p.m[i] * d^3
    end
    return (pi / 6.0) * z
end

# Reduced residual Helmholtz energy a = Ares/(N*k*T).
# r is molecular number density in inverse cubic angstroms.
# x is intentionally NOT normalized here: composition differentiation
# holds the other mole fractions fixed, as in Appendix A.
function _helmholtz(T, r, x, p::_Model)
    n = length(x)
    d = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:n
    ]
    mbar = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        mbar += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end
    c0 = (pi / 6.0) * mbar
    c1 *= pi / 6.0
    c2 *= pi / 6.0
    c3 *= pi / 6.0
    eta = r * c3
    s = 1.0 - eta

    # Algebraic form of A.6 without division by density.
    # This has a regular value and derivatives at r = 0.
    u = c1 * c2 / (c0 * c3)
    v = c2^3 / (c0 * c3^2)
    ahs = 3.0 * u * eta / s + v * eta / s^2 +
          (v - 1.0) * log1p(-eta)
    ahc = mbar * ahs
    for i in 1:n
        q = 0.5 * d[i] * r * c2
        gm1 = eta / s + 3.0 * q / s^2 + 2.0 * q^2 / s^3
        ahc -= x[i] * (p.m[i] - 1.0) * log1p(gm1)
    end

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    I1 = 0.0
    I2 = 0.0
    for j in 7:-1:1
        a = AP[j][1] + f1 * AP[j][2] + f2 * AP[j][3]
        b = BP[j][1] + f1 * BP[j][2] + f2 * BP[j][3]
        I1 = I1 * eta + a
        I2 = I2 * eta + b
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j]
        order1 += w * p.b1[i, j]
        order2 += w * p.b2[i, j]
    end
    order1 /= T
    order2 /= T^2

    # A.11 with the missing reciprocal restored.
    C1 = inv(
        1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (s * (2.0 - eta))^2
    )
    adisp = -2.0 * pi * r * I1 * order1 -
            pi * r * mbar * C1 * I2 * order2
    return ahc + adisp
end

struct _Point
    eta::Float64
    rho::Float64
    P::Float64
    Z::Float64
    a::Float64
    dp::Float64
    D::Float64
end

function _point(T, eta, x, p::_Model, c3)
    a = _helmholtz(T, _J(eta / c3, 1.0 / c3, 0.0), x, p)
    Z = 1.0 + eta * a.d
    D = 1.0 + 2.0 * eta * a.d + eta^2 * a.dd
    scale = R * T / (c3 * NUMBER_FACTOR)
    return _Point(
        eta, eta / (c3 * NUMBER_FACTOR),
        scale * eta * Z, Z, a.v, scale * D, D
    )
end

_finitepoint(q::_Point) =
    all(isfinite, (q.eta, q.rho, q.P, q.Z, q.a, q.dp, q.D))

struct _Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

struct _Curve
    T::Float64
    x::Vector{Float64}
    model::_Model
    c3::Float64
    branches::Vector{_Branch}
end

_point(c::_Curve, eta) = _point(c.T, eta, c.x, c.model, c.c3)

function _bisect_zero(f, lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) == signbit(fhi) && return NaN
    for iteration in 1:90
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        isfinite(fm) || return NaN
        if fm == 0.0 || hi - lo <= 2.0e-13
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
    g = (sqrt(5.0) - 1.0) / 2.0
    a = hi - g * (hi - lo)
    b = lo + g * (hi - lo)
    fa = f(a)
    fb = f(b)
    for iteration in 1:48
        hi - lo <= 1.0e-12 && break
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - g * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + g * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? (a, fa) : (b, fb)
end

# Locate extrema before pressure inversion, so vapor and liquid roots
# cannot be selected merely by an unconstrained Newton starting value.
function _curve(T, x, p::_Model)
    c3 = _c3(T, x, p)
    (isfinite(c3) && c3 > 0.0) || return nothing
    grid = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.02), length=72))),
        collect(range(0.02, ETA_MAX, length=241))[2:end]
    )
    points = [_point(T, e, x, p, c3) for e in grid]
    all(_finitepoint, points) || return nothing
    ds = [q.D for q in points]
    f = e -> _point(T, e, x, p, c3).D
    cuts = [0.0, ETA_MAX]

    for i in 1:(length(grid) - 1)
        ds[i] == 0.0 && push!(cuts, grid[i])
        if signbit(ds[i]) != signbit(ds[i + 1])
            z = _bisect_zero(f, grid[i], grid[i + 1], ds[i], ds[i + 1])
            isfinite(z) && push!(cuts, z)
        end
    end

    # Resolve shallow, narrow negative derivative wells near criticality.
    for i in 2:(length(grid) - 1)
        if ds[i] >= 0.0 && ds[i] < ds[i - 1] && ds[i] < ds[i + 1] &&
           (ds[i] < 0.05 || ds[i] < 0.1 * max(ds[i - 1], ds[i + 1]))
            em, dm = _golden_minimum(f, grid[i - 1], grid[i + 1])
            if isfinite(dm) && dm < 0.0
                if ds[i - 1] > 0.0
                    z = _bisect_zero(f, grid[i - 1], em, ds[i - 1], dm)
                    isfinite(z) && push!(cuts, z)
                end
                if ds[i + 1] > 0.0
                    z = _bisect_zero(f, em, grid[i + 1], dm, ds[i + 1])
                    isfinite(z) && push!(cuts, z)
                end
            end
        end
    end

    sort!(cuts)
    unique_cuts = Float64[]
    for e in cuts
        if isempty(unique_cuts) || e - unique_cuts[end] > 1.0e-11
            push!(unique_cuts, e)
        end
    end
    branches = _Branch[]
    for i in 1:(length(unique_cuts) - 1)
        lo = unique_cuts[i]
        hi = unique_cuts[i + 1]
        qm = _point(T, 0.5 * (lo + hi), x, p, c3)
        if qm.D > 0.0
            qa = _point(T, lo, x, p, c3)
            qb = _point(T, hi, x, p, c3)
            if qb.P >= qa.P
                push!(branches, _Branch(lo, hi, qa.P, qb.P))
            end
        end
    end
    return _Curve(T, copy(x), p, c3, branches)
end

function _pressure_tolerance(c::_Curve, P, eta)
    scale = R * c.T / (c.c3 * NUMBER_FACTOR)
    return max(1.0e-7, 2.0e-10 * P, 64.0 * eps(Float64) * abs(scale * eta))
end

function _density_root(c::_Curve, P, branch::_Branch)
    lo = branch.lo
    hi = branch.hi
    qa = _point(c, lo)
    qb = _point(c, hi)
    if lo > 0.0 && abs(qa.P - P) <= _pressure_tolerance(c, P, lo)
        return qa
    end
    if abs(qb.P - P) <= _pressure_tolerance(c, P, hi)
        return qb
    end
    (qa.P <= P <= qb.P) || return nothing
    e = lo + (hi - lo) * (P - qa.P) / (qb.P - qa.P)
    e = clamp(e, nextfloat(lo), prevfloat(hi))
    for iteration in 1:130
        q = _point(c, e)
        _finitepoint(q) || return nothing
        if e > 0.0 && abs(q.P - P) <= _pressure_tolerance(c, P, e)
            return q
        end
        if q.P < P
            lo = e
        else
            hi = e
        end
        enew = e - (q.P - P) / q.dp
        if !isfinite(enew) || !(lo < enew < hi) || iteration % 6 == 0
            enew = 0.5 * (lo + hi)
        end
        enew == e && return nothing
        e = enew
    end
    return nothing
end

function _roots(c::_Curve, P)
    result = _Point[]
    for b in c.branches
        tol = _pressure_tolerance(c, P, b.hi)
        if P >= b.plo - tol && P <= b.phi + tol
            q = _density_root(c, P, b)
            if q !== nothing && q.rho > 0.0 && q.Z > 0.0 && q.D >= -1.0e-8
                if isempty(result) ||
                   abs(q.eta - result[end].eta) >
                   1.0e-9 * max(q.eta, result[end].eta, 1.0e-4)
                    push!(result, q)
                end
            end
        end
    end
    sort!(result, by=q -> q.eta)
    return result
end

_gibbs(q::_Point) = q.a + q.Z - 1.0 - log(q.Z)

function _lnphi(T, x, p::_Model, q::_Point)
    q.Z > 0.0 || return fill(NaN, length(x))
    n = length(x)
    deriv = zeros(n)
    r = q.rho * NUMBER_FACTOR
    for k in 1:n
        xx = [_J(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        deriv[k] = _helmholtz(T, r, xx, p).d
    end
    projection = sum(x .* deriv)
    common = q.a + q.Z - 1.0 - log(q.Z) - projection
    return [common + deriv[k] for k in 1:n]
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_P_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), eta=NaN, P_calculated_Pa=NaN,
        converged=false, message=message
    )
end

function _state_properties(T, x, p::_Model, masses, q::_Point)
    lp = _lnphi(T, x, p, q)
    at = _helmholtz(_J(T, 1.0, 0.0), q.rho * NUMBER_FACTOR, x, p).d
    A = R * T * q.a
    H = R * T * (-T * at + q.Z - 1.0)
    Srho = R * (-T * at - q.a)
    SP = Srho + R * log(q.Z)
    G = R * T * _gibbs(q)
    massrho = q.rho * sum(x .* masses) * 1.0e-3
    if !all(isfinite, (A, H, Srho, SP, G, massrho)) || !all(isfinite, lp)
        return _state_failure(length(x), "Property evaluation exceeded numerical range")
    end
    return (
        rho_mol_m3=q.rho, rho_mass_kg_m3=massrho, Z=q.Z,
        Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Srho,
        Sres_P_J_mol_K=SP, Gres_J_mol=G,
        lnphi=lp, eta=q.eta, P_calculated_Pa=q.P,
        converged=true, message=""
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified nonnegative molar density.
Returns pressure in Pa, total Z, and residual Helmholtz energy in J/mol.
Zero density is accepted and returns the ideal-gas limiting values.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c3 = _c3(T, xx, p)
    if !(isfinite(c3) && c3 > 0.0)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                message="Density scale exceeded numerical range")
    end
    eta = rho * NUMBER_FACTOR * c3
    eta <= ETA_MAX ||
        throw(DomainError(eta, "density exceeds the supported packing-fraction limit"))
    q = _point(T, eta, xx, p, c3)
    A = R * T * q.a
    if !_finitepoint(q) || !isfinite(A)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                message="Pressure evaluation exceeded numerical range")
    end
    return (
        P_Pa=q.P, Z=q.Z, Ares_J_mol=A,
        converged=true, message=""
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous state. phase is "vapor", "liquid", or "stable".
The stable selector minimizes Gibbs energy among mechanically stable
homogeneous roots at the specified composition; it does not perform a flash.

Sres_J_mol_K is the density-reference entropy used in the supplied public
table. Sres_P_J_mol_K is the pressure-reference entropy of Appendix A.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    c = _curve(T, xx, p)
    c === nothing &&
        return _state_failure(length(xx), "Unable to construct a finite isotherm")
    rr = _roots(c, P)
    isempty(rr) &&
        return _state_failure(length(xx), "No converged mechanically stable density root")
    q = if ph == "vapor"
        rr[1]
    elseif ph == "liquid"
        rr[end]
    else
        rr[argmin([_gibbs(z) for z in rr])]
    end
    return _state_properties(T, xx, p, masses, q)
end

function _saturation_eval(c::_Curve, P)
    rr = _roots(c, P)
    length(rr) >= 2 || return nothing
    v = rr[1]
    l = rr[end]
    l.eta - v.eta > 1.0e-7 || return nothing
    f = _gibbs(l) - _gibbs(v)
    isfinite(f) || return nothing
    return (f=f, P=P, liquid=l, vapor=v)
end

# Pure-component saturation is calculated from the same EOS, without
# critical-property correlations, component names, or lookup tables.
function _pure_saturation(T, p::_Model)
    c = _curve(T, [1.0], p)
    (c !== nothing && length(c.branches) >= 2) || return nothing
    vb = c.branches[1]
    lb = c.branches[end]
    lo = max(0.0, vb.plo, lb.plo)
    hi = min(vb.phi, lb.phi)
    (isfinite(hi) && hi > lo && hi > 0.0) || return nothing
    width = hi - lo
    low = lo > 0.0 ? lo + 1.0e-8 * width : max(hi * 1.0e-14, 1.0e-8)
    high = hi - 1.0e-8 * width
    low < high || return nothing

    pressures = sort!(unique(vcat(
        exp.(collect(range(log(low), log(high), length=81))),
        collect(range(low, high, length=41))
    )))
    previous = nothing
    for P in pressures
        cur = _saturation_eval(c, P)
        cur === nothing && continue
        abs(cur.f) <= 1.0e-10 && return cur
        if previous !== nothing && signbit(previous.f) != signbit(cur.f)
            ua = log(previous.P)
            ub = log(cur.P)
            fa = previous.f
            for iteration in 1:85
                um = 0.5 * (ua + ub)
                mid = _saturation_eval(c, exp(um))
                mid === nothing && return nothing
                if abs(mid.f) <= 1.0e-10
                    return mid
                end
                if signbit(mid.f) == signbit(fa)
                    ua = um
                    fa = mid.f
                else
                    ub = um
                end
                if ub - ua <= 1.0e-12
                    return abs(mid.f) <= 1.0e-8 ? mid : nothing
                end
            end
            return nothing
        end
        previous = cur
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _log_composition(v)
    if v >= 0.0
        a = log1p(exp(-v))
        return (-a, -v - a)
    else
        a = log1p(exp(v))
        return (v - a, -a)
    end
end

function _bubble_eval(ctx, u, v; vapor_curve=nothing)
    (isfinite(u) && isfinite(v) && -740.0 < u < 700.0) || return nothing
    P = exp(u)
    logy = _log_composition(v)
    y = [exp(logy[1]), exp(logy[2])]
    (all(isfinite, y) && all(z -> z > 0.0, y)) || return nothing
    lr = _roots(ctx.liquid_curve, P)
    isempty(lr) && return nothing
    vc = vapor_curve === nothing ? _curve(ctx.T, y, ctx.model) : vapor_curve
    vc === nothing && return nothing
    vr = _roots(vc, P)
    isempty(vr) && return nothing
    l = lr[end]
    vap = vr[1]

    # Exclude the homogeneous solution, including the identical-root
    # solution that otherwise satisfies fugacity equality for y = x.
    l.eta - vap.eta > 1.0e-7 || return nothing
    lp = _lnphi(ctx.T, ctx.x, ctx.model, l)
    vp = _lnphi(ctx.T, y, ctx.model, vap)
    (all(isfinite, lp) && all(isfinite, vp)) || return nothing
    f = (
        log(ctx.x[1]) + lp[1] - logy[1] - vp[1],
        log(ctx.x[2]) + lp[2] - logy[2] - vp[2]
    )
    all(isfinite, f) || return nothing
    return (P=P, y=y, logy=logy, f=f, liquid=l, vapor=vap)
end

_normf(e) = max(abs(e.f[1]), abs(e.f[2]))

function _bubble_tolerance(e)
    separation = e.liquid.eta - e.vapor.eta
    return min(2.0e-9, 1.0e-7 * separation)
end

function _bubble_column(ctx, u, v, e, which)
    h = 2.0e-4
    plus = which == 1 ? _bubble_eval(ctx, u + h, v) : _bubble_eval(ctx, u, v + h)
    minus = which == 1 ? _bubble_eval(ctx, u - h, v) : _bubble_eval(ctx, u, v - h)
    if plus !== nothing && minus !== nothing
        return (
            (plus.f[1] - minus.f[1]) / (2.0 * h),
            (plus.f[2] - minus.f[2]) / (2.0 * h)
        )
    elseif plus !== nothing
        return ((plus.f[1] - e.f[1]) / h, (plus.f[2] - e.f[2]) / h)
    elseif minus !== nothing
        return ((e.f[1] - minus.f[1]) / h, (e.f[2] - minus.f[2]) / h)
    end
    return nothing
end

function _limited_step(du, dv)
    s = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
    return du / s, dv / s
end

function _bubble_linesearch(ctx, u, v, e, du, dv)
    (isfinite(du) && isfinite(dv)) || return nothing
    du, dv = _limited_step(du, dv)
    old = _normf(e)
    step = 1.0
    for iteration in 1:17
        un = u + step * du
        vn = v + step * dv
        en = _bubble_eval(ctx, un, vn)
        if en !== nothing &&
           (_normf(en) < (1.0 - 1.0e-4 * step) * old ||
            _normf(en) <= _bubble_tolerance(en))
            return (u=un, v=vn, evaluation=en)
        end
        step *= 0.5
    end
    return nothing
end

function _bubble_trial(ctx, u, v)
    e = _bubble_eval(ctx, u, v)
    e === nothing && return nothing
    for iteration in 1:65
        _normf(e) <= _bubble_tolerance(e) && return e
        cu = _bubble_column(ctx, u, v, e, 1)
        cv = _bubble_column(ctx, u, v, e, 2)
        accepted = nothing
        if cu !== nothing && cv !== nothing
            a, c = cu
            b, d = cv
            determinant = a * d - b * c
            f1, f2 = e.f
            if abs(determinant) > 1.0e-12 * max(1.0, abs(a * d), abs(b * c))
                du = (-d * f1 + b * f2) / determinant
                dv = (c * f1 - a * f2) / determinant
            else
                # Small regularized least-squares step for a nearly
                # singular two-variable Newton system.
                aa = a^2 + c^2 + 1.0e-6
                bb = a * b + c * d
                dd = b^2 + d^2 + 1.0e-6
                r1 = -a * f1 - c * f2
                r2 = -b * f1 - d * f2
                det2 = aa * dd - bb^2
                du = (dd * r1 - bb * r2) / det2
                dv = (aa * r2 - bb * r1) / det2
            end
            accepted = _bubble_linesearch(ctx, u, v, e, du, dv)
        end
        if accepted === nothing
            # Fugacity-ratio substitution provides an independent
            # fallback direction, still subject to line search.
            w1 = e.logy[1] + e.f[1]
            w2 = e.logy[2] + e.f[2]
            wmax = max(w1, w2)
            du = wmax + log(exp(w1 - wmax) + exp(w2 - wmax))
            dv = e.f[1] - e.f[2]
            accepted = _bubble_linesearch(ctx, u, v, e, du, dv)
        end
        accepted === nothing && return nothing
        u = accepted.u
        v = accepted.v
        e = accepted.evaluation
    end
    return _normf(e) <= _bubble_tolerance(e) ? e : nothing
end

function _bubble_result(e)
    y = e.y ./ sum(e.y)
    return (
        P_Pa=e.P, y_vapor=y,
        rho_liquid_mol_m3=e.liquid.rho,
        rho_vapor_mol_m3=e.vapor.rho,
        converged=true, message=""
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary vapor-liquid bubble point.
Pure-composition endpoints are handled by pure-component saturation.
Failure to establish distinct coexisting phases returns converged=false.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(T, _submodel(p, i))
        sat === nothing &&
            return _bubble_failure("No converged pure-component saturation at this temperature")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.liquid.rho,
            rho_vapor_mol_m3=sat.vapor.rho,
            converged=true, message=""
        )
    end

    lc = _curve(T, x, p)
    (lc !== nothing && !isempty(lc.branches)) ||
        return _bubble_failure("Unable to construct a liquid isotherm")
    ctx = (T=T, x=x, model=p, liquid_curve=lc)
    pscale = R * T / (lc.c3 * NUMBER_FACTOR)
    (isfinite(pscale) && pscale > 0.0) ||
        return _bubble_failure("Pressure scale exceeded numerical range")

    pure = [_pure_saturation(T, _submodel(p, i)) for i in 1:2]
    estimates = zeros(2)
    for i in 1:2
        if pure[i] !== nothing
            estimates[i] = pure[i].P
        else
            sub = _submodel(p, i)
            sc = R * T / (_c3(T, [1.0], sub) * NUMBER_FACTOR)
            # Initial guess only; the final calculation always uses
            # the full EOS and fugacity equality.
            estimates[i] = sc * 0.05 *
                exp(clamp(2.0 * (T / p.epsilon[i] - 1.0), -12.0, 12.0))
        end
    end
    pguess = sum(x .* estimates)
    if !(isfinite(pguess) && pguess > 0.0)
        pguess = 0.01 * pscale
    end
    logitx = log(x[1]) - log(x[2])
    volatility = log(estimates[1]) - log(estimates[2])
    if !isfinite(volatility)
        volatility = 2.0 * (p.m[2] * p.epsilon[2] - p.m[1] * p.epsilon[1]) / T
    end
    volatility = clamp(volatility, -40.0, 40.0)
    vguess = logitx + volatility

    initial = _bubble_trial(ctx, log(pguess), vguess)
    initial !== nothing && return _bubble_result(initial)

    vstarts = unique([
        vguess, vguess - 3.0, vguess + 3.0,
        logitx, logitx - 8.0, logitx + 8.0,
        -12.0, -6.0, -3.0, 0.0, 3.0, 6.0, 12.0
    ])
    pressures = Float64[]
    for f in (1.0e-7, 1.0e-6, 1.0e-5, 1.0e-4, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3)
        push!(pressures, pscale * f)
    end
    for f in (0.01, 0.1, 0.3, 1.0, 3.0, 10.0, 100.0)
        push!(pressures, pguess * f)
    end
    lb = lc.branches[end]
    lower = max(0.0, lb.plo)
    if lb.phi > lower
        for f in (1.0e-5, 1.0e-3, 0.01, 0.1)
            push!(pressures, lower + f * (lb.phi - lower))
        end
    end
    filter!(z -> isfinite(z) && z > 0.0, pressures)
    sort!(unique!(pressures))

    candidates = Tuple{Float64, Float64, Float64}[]
    for v in vstarts
        logs = _log_composition(v)
        y = [exp(logs[1]), exp(logs[2])]
        all(z -> z > 0.0, y) || continue
        vc = _curve(T, y, p)
        vc === nothing && continue
        for P in pressures
            e = _bubble_eval(ctx, log(P), v; vapor_curve=vc)
            e === nothing && continue
            push!(candidates, (_normf(e), log(P), v))
        end
    end
    sort!(candidates, by=z -> z[1])
    chosen = Tuple{Float64, Float64, Float64}[]
    for candidate in candidates
        if all(
            abs(candidate[2] - old[2]) + abs(candidate[3] - old[3]) > 0.4
            for old in chosen
        )
            push!(chosen, candidate)
            length(chosen) >= 18 && break
        end
    end
    for candidate in chosen
        e = _bubble_trial(ctx, candidate[2], candidate[3])
        e !== nothing && return _bubble_result(e)
    end
    return _bubble_failure("No distinct vapor-liquid bubble point converged from the searched starts")
end

end