module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1. Entries correspond to powers 0:6.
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

# A scalar value with its first and second directional derivatives.
# The second derivative is the actual derivative, not a Taylor coefficient.
struct _Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

_Jet(v::Real) = _Jet(Float64(v), 0.0, 0.0)
_value(x::Real) = Float64(x)
_value(x::_Jet) = x.v

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_Jet, b::Real) = a + _Jet(b)
Base.:+(a::Real, b::_Jet) = _Jet(a) + b
Base.:+(a::_Jet) = a
Base.:-(a::_Jet) = _Jet(-a.v, -a.d, -a.dd)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a - _Jet(b)
Base.:-(a::Real, b::_Jet) = _Jet(a) - b

function Base.:*(a::_Jet, b::_Jet)
    return _Jet(a.v * b.v,
                a.d * b.v + a.v * b.d,
                a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
end
Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    iv = 1.0 / a.v
    first = -a.d * iv * iv
    second = 2.0 * a.d * a.d * iv * iv * iv - a.dd * iv * iv
    return _Jet(iv, first, second)
end
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * (1.0 / b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a ^ (-n))
    v = a.v ^ n
    first = n * a.v ^ (n - 1) * a.d
    second = n * a.v ^ (n - 1) * a.dd +
             n * (n - 1) * a.v ^ (n - 2) * a.d * a.d
    return _Jet(v, first, second)
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _Jet(v, v * a.d, v * (a.dd + a.d * a.d))
end

function Base.log(a::_Jet)
    q = a.d / a.v
    return _Jet(log(a.v), q, a.dd / a.v - q * q)
end

function Base.log1p(a::_Jet)
    u = 1.0 + a.v
    q = a.d / u
    return _Jet(log1p(a.v), q, a.dd / u - q * q)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigma3::Matrix{Float64}
    eij::Matrix{Float64}
end

function _scalar(v, name; positive=true)
    f = try
        Float64(v)
    catch
        throw(ArgumentError("$name must be a real scalar"))
    end
    isfinite(f) || throw(ArgumentError("$name must be finite"))
    if positive
        f > 0.0 || throw(ArgumentError("$name must be positive"))
    else
        f >= 0.0 || throw(ArgumentError("$name must be nonnegative"))
    end
    return f
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one or two components are supported"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component vectors must have matching lengths"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    s3 = zeros(n, n)
    eij = zeros(n, n)
    for i in 1:n, j in 1:n
        s3[i, j] = (0.5 * ss[i] + 0.5 * ss[j]) ^ 3
        k = 0.5 * (kk[i, j] + kk[j, i])
        eij[i, j] = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - k)
    end
    (all(isfinite, s3) && all(isfinite, eij)) ||
        throw(ArgumentError("component parameters exceed the numerical range"))
    return xx, _Model(mm, ss, ee, s3, eij)
end

function _masses(molar_mass_g_mol, n)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

function _phase(phase)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = Symbol(lowercase(String(phase)))
    p in (:stable, :vapor, :liquid) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

# This routine intentionally does not normalize x. Composition differentiation
# must hold the other mole fractions and the total molecular density fixed.
function _prepare(T, x, model::_Model)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    M0 = 0.0
    M1 = 0.0
    M2 = 0.0
    M3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        M0 += w
        M1 += w * d[i]
        M2 += w * d[i] ^ 2
        M3 += w * d[i] ^ 3
    end

    q1 = (M0 - 1.0) / M0
    q2 = q1 * (M0 - 2.0) / M0
    aa = [A0[j] + q1 * A1[j] + q2 * A2[j] for j in 1:7]
    bb = [B0[j] + q1 * B1[j] + q2 * B2[j] for j in 1:7]

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.eij[i, j] / T
        s1 += w * e
        s2 += w * e * e
    end

    return (d=d, mbar=M0, M2=M2, M3=M3,
            pack=(pi / 6.0) * NUMBER_DENSITY_FACTOR * M3,
            hsA=3.0 * (M1 / M0) * (M2 / M3),
            hsB=(M2 / M0) * (M2 / M3) ^ 2,
            weights=[x[i] * (model.m[i] - 1.0) for i in 1:n],
            aa=aa, bb=bb, s1=s1, s2=s2)
end

function _poly(coeff, eta)
    result = coeff[end]
    for j in (length(coeff) - 1):-1:1
        result = result * eta + coeff[j]
    end
    return result
end

# Dimensionless residual Helmholtz energy per molecule, equal to Ares/(RT)
# on a molar basis. rho is in mol/m^3.
function _alpha(rho, c)
    eta = rho * c.pack
    u = 1.0 - eta
    number_density = rho * NUMBER_DENSITY_FACTOR
    zeta2 = (pi / 6.0) * number_density * c.M2

    # Algebraically equivalent to A.6, but nonsingular at zero density.
    ahs = c.hsA * eta / u +
          c.hsB * eta / (u ^ 2) +
          (c.hsB - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    for i in eachindex(c.d)
        r = 0.5 * c.d[i]
        gminus1 = eta / u + 3.0 * r * zeta2 / (u ^ 2) +
                  2.0 * r * r * zeta2 * zeta2 / (u ^ 3)
        ahc -= c.weights[i] * log1p(gminus1)
    end

    I1 = _poly(c.aa, eta)
    I2 = _poly(c.bb, eta)
    f = (8.0 * eta - 2.0 * eta ^ 2) / (u ^ 4)
    g = (20.0 * eta - 27.0 * eta ^ 2 + 12.0 * eta ^ 3 -
         2.0 * eta ^ 4) / ((u * (2.0 - eta)) ^ 2)
    C1 = 1.0 / (1.0 + c.mbar * f + (1.0 - c.mbar) * g)
    adisp = -2.0 * pi * number_density * I1 * c.s1 -
            pi * number_density * c.mbar * C1 * I2 * c.s2
    return ahc + adisp
end

function _density_eval(T, rho, c)
    a = _alpha(_Jet(rho, 1.0, 0.0), c)
    Z = 1.0 + rho * a.d
    P = R * T * rho * Z
    dp = R * T * (1.0 + 2.0 * rho * a.d + rho * rho * a.dd)
    return (rho=rho, eta=rho * _value(c.pack), P=P, Z=Z, a=a.v, dp=dp)
end

_finite(e) = all(isfinite, (e.rho, e.eta, e.P, e.Z, e.a, e.dp))

function _packing_check(rho, c)
    pack = _value(c.pack)
    (isfinite(pack) && pack > 0.0) ||
        throw(ArgumentError("parameters produce an invalid packing scale"))
    eta = rho * pack
    (isfinite(eta) && 0.0 <= eta <= ETA_MAX) ||
        throw(ArgumentError("density exceeds the physical packing-fraction domain"))
    return eta
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Inputs use K,
mol/m^3, angstrom, and epsilon/k in K. Returns pressure in Pa, total Z,
residual molar Helmholtz energy in J/mol, and a convergence flag.
Zero density is accepted and has the ideal-gas limiting values.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; positive=false)
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, model)
    _packing_check(rho, c)
    e = _density_eval(T, rho, c)
    ok = _finite(e) && isfinite(R * T * e.a)
    return (P_Pa=e.P, Z=e.Z, Ares_J_mol=R * T * e.a,
            converged=ok,
            message=ok ? "ok" : "nonfinite EOS evaluation")
end

# Locate a minimum of dP/drho in a small sampled interval. This supplements
# sign-change searches and detects narrow subcritical loops near criticality.
function _minimum_slope(T, c, lo, hi)
    gr = 0.6180339887498949
    a = lo
    b = hi
    u = b - gr * (b - a)
    v = a + gr * (b - a)
    fu = _density_eval(T, u / c.pack, c).dp
    fv = _density_eval(T, v / c.pack, c).dp
    for _ in 1:48
        if fu < fv
            b = v
            v = u
            fv = fu
            u = b - gr * (b - a)
            fu = _density_eval(T, u / c.pack, c).dp
        else
            a = u
            u = v
            fu = fv
            v = a + gr * (b - a)
            fv = _density_eval(T, v / c.pack, c).dp
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

function _slope_zero(T, c, lo, hi)
    flo = _density_eval(T, lo / c.pack, c).dp
    for _ in 1:75
        mid = 0.5 * (lo + hi)
        fm = _density_eval(T, mid / c.pack, c).dp
        (fm == 0.0 || mid == lo || mid == hi) && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Construct mechanically stable monotonic intervals of an isotherm.
function _curve(T, x, model)
    c = _prepare(T, x, model)
    (isfinite(c.pack) && c.pack > 0.0) || return nothing
    grid = vcat(0.0,
                collect(10.0 .^ range(-14.0, log10(0.03); length=90)),
                collect(range(0.0, ETA_MAX; length=501)))
    sort!(grid)
    unique!(grid)
    samples = Tuple{Float64,Float64}[]
    for eta in grid
        e = _density_eval(T, eta / c.pack, c)
        _finite(e) || return nothing
        push!(samples, (eta, e.dp))
    end

    extra = Tuple{Float64,Float64}[]
    for i in 2:(length(samples) - 1)
        if samples[i][2] < samples[i - 1][2] &&
           samples[i][2] < samples[i + 1][2]
            q = _minimum_slope(T, c, samples[i - 1][1], samples[i + 1][1])
            all(isfinite, q) && push!(extra, q)
        end
    end
    append!(samples, extra)
    sort!(samples; by=first)

    spins = Float64[]
    for i in 1:(length(samples) - 1)
        lo, flo = samples[i]
        hi, fhi = samples[i + 1]
        flo == 0.0 && push!(spins, lo)
        if hi > lo && signbit(flo) != signbit(fhi)
            push!(spins, _slope_zero(T, c, lo, hi))
        end
    end
    sort!(spins)
    clean = Float64[]
    for eta in spins
        if 0.0 < eta < ETA_MAX &&
           (isempty(clean) || eta - clean[end] > 2.0e-12)
            push!(clean, eta)
        end
    end

    knots = vcat(0.0, clean, ETA_MAX)
    intervals = NamedTuple[]
    for i in 1:(length(knots) - 1)
        lo = knots[i]
        hi = knots[i + 1]
        em = _density_eval(T, 0.5 * (lo + hi) / c.pack, c)
        if em.dp > 0.0
            el = _density_eval(T, lo / c.pack, c)
            eh = _density_eval(T, hi / c.pack, c)
            if _finite(el) && _finite(eh) && eh.P >= el.P
                push!(intervals, (lo=lo, hi=hi, plo=el.P, phi=eh.P))
            end
        end
    end
    isempty(intervals) && return nothing
    return (T=T, ctx=c, intervals=intervals)
end

function _pressure_tol(e, P, T)
    roundoff = 128.0 * eps(Float64) * R * T * e.rho * (1.0 + abs(e.Z))
    return max(5.0e-11 * P, roundoff)
end

function _root_in_interval(curve, P, interval)
    T = curve.T
    c = curve.ctx
    lo = interval.lo
    hi = interval.hi
    el = _density_eval(T, lo / c.pack, c)
    eh = _density_eval(T, hi / c.pack, c)
    fl = el.P - P
    fh = eh.P - P

    if el.rho > 0.0 && el.Z > 0.0 && abs(fl) <= _pressure_tol(el, P, T)
        return el
    end
    if eh.rho > 0.0 && eh.Z > 0.0 && abs(fh) <= _pressure_tol(eh, P, T)
        return eh
    end
    (fl <= 0.0 && fh >= 0.0) || return nothing

    ideal_eta = (P / (R * T)) * c.pack
    eta = lo < ideal_eta < hi ? ideal_eta : 0.5 * (lo + hi)
    best = nothing
    besterr = Inf
    for _ in 1:110
        e = _density_eval(T, eta / c.pack, c)
        _finite(e) || return nothing
        f = e.P - P
        if abs(f) < besterr
            best = e
            besterr = abs(f)
        end
        if e.rho > 0.0 && e.Z > 0.0 && abs(f) <= _pressure_tol(e, P, T)
            return e
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        next_eta = e.dp > 0.0 ? eta - f * c.pack / e.dp : NaN
        if !isfinite(next_eta) || !(lo < next_eta < hi) || next_eta == eta
            next_eta = 0.5 * (lo + hi)
        end
        if next_eta == lo || next_eta == hi
            break
        end
        eta = next_eta
    end
    if best !== nothing && best.rho > 0.0 && best.Z > 0.0 &&
       besterr <= _pressure_tol(best, P, T)
        return best
    end
    return nothing
end

function _roots(curve, P)
    result = NamedTuple[]
    curve === nothing && return result
    for interval in curve.intervals
        e = _root_in_interval(curve, P, interval)
        if e !== nothing && e.Z > 0.0 &&
           e.dp >= -1.0e-8 * R * curve.T
            push!(result, e)
        end
    end
    sort!(result; by=e -> e.rho)
    distinct = NamedTuple[]
    for e in result
        if isempty(distinct) ||
           abs(e.rho - distinct[end].rho) >
           1.0e-9 * max(e.rho, distinct[end].rho)
            push!(distinct, e)
        end
    end
    return distinct
end

_gibbs(e) = e.a + (e.Z - 1.0) - log(e.Z)

function _select_root(curve, P, phase)
    roots = _roots(curve, P)
    isempty(roots) && return nothing
    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)
    values = [_gibbs(e) for e in roots]
    return roots[argmin(values)]
end

function _fugacity(T, x, model, e)
    n = length(x)
    ax = zeros(n)
    for k in 1:n
        xj = [_Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        a = _alpha(e.rho, _prepare(T, xj, model))
        ax[k] = a.d
    end
    weighted = sum(x[i] * ax[i] for i in 1:n)
    common = e.a + e.Z - 1.0 - weighted - log(e.Z)
    return [common + ax[i] for i in 1:n]
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, lnphi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous state. phase is "stable", "vapor", or "liquid".
The stable option minimizes Gibbs energy among mechanically admissible
homogeneous roots at the supplied composition.

Sres_J_mol_K uses the fixed-temperature-and-density residual convention of
the supplied public table. Sres_TP_J_mol_K is the fixed-T,P residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "T_K")
    P = _scalar(P_Pa, "P_Pa")
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    which = _phase(phase)

    curve = _curve(T, xx, model)
    curve === nothing &&
        return _state_failure(length(xx), "could not construct a finite isotherm")
    e = _select_root(curve, P, which)
    e === nothing &&
        return _state_failure(length(xx), "no admissible pressure root was found")

    at = _alpha(e.rho, _prepare(_Jet(T, 1.0, 0.0), xx, model)).d
    lnphi = _fugacity(T, xx, model, e)
    A = R * T * e.a
    H = R * T * (-T * at + e.Z - 1.0)
    Sv = -R * (e.a + T * at)
    Sp = Sv + R * log(e.Z)
    massrho = e.rho * sum(xx[i] * masses[i] for i in eachindex(xx)) / 1000.0
    ok = all(isfinite, (A, H, Sv, Sp, massrho)) && all(isfinite, lnphi)
    ok || return _state_failure(length(xx), "nonfinite thermodynamic derivative")
    return (rho_mol_m3=e.rho, rho_mass_kg_m3=massrho, P_Pa=e.P, Z=e.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp, lnphi=lnphi,
            converged=true, message="ok")
end

# Pure-fluid coexistence, also applicable to a binary endpoint composition.
function _sat_value(curve, logP)
    P = exp(logP)
    roots = _roots(curve, P)
    length(roots) >= 2 || return nothing
    v = first(roots)
    l = last(roots)
    l.rho > v.rho * (1.0 + 1.0e-7) || return nothing
    (l.dp > 0.0 && v.dp > 0.0) || return nothing
    f = _gibbs(l) - _gibbs(v)
    isfinite(f) || return nothing
    return (P=P, l=l, v=v, f=f)
end

function _sat_bisect(curve, lo, hi, flo)
    best = nothing
    for _ in 1:90
        mid = 0.5 * (lo + hi)
        e = _sat_value(curve, mid)
        e === nothing && return nothing
        if best === nothing || abs(e.f) < abs(best.f)
            best = e
        end
        abs(e.f) <= 2.0e-11 && return e
        if mid == lo || mid == hi
            break
        end
        if signbit(e.f) == signbit(flo)
            lo = mid
            flo = e.f
        else
            hi = mid
        end
    end
    return best !== nothing && abs(best.f) < 2.0e-8 ? best : nothing
end

function _saturation(curve)
    curve === nothing && return nothing
    length(curve.intervals) >= 2 || return nothing
    vapor_interval = first(curve.intervals)
    liquid_interval = last(curve.intervals)
    top = min(vapor_interval.phi, liquid_interval.phi)
    bottom = max(0.0, liquid_interval.plo, vapor_interval.plo)
    (isfinite(top) && top > bottom && top > 0.0) || return nothing

    width = top - bottom
    high = top - 1.0e-8 * width
    low = bottom > 0.0 ? bottom + 1.0e-8 * width : top * 1.0e-12
    (0.0 < low < high) || return nothing
    logs = range(log(low), log(high); length=85)
    previous = nothing
    previous_log = 0.0
    for lp in logs
        e = _sat_value(curve, lp)
        e === nothing && continue
        abs(e.f) < 2.0e-11 && return e
        if previous !== nothing && signbit(previous.f) != signbit(e.f)
            answer = _sat_bisect(curve, previous_log, lp, previous.f)
            answer !== nothing && return answer
        end
        previous = e
        previous_log = lp
    end
    return nothing
end

function _fractions(q)
    if q >= 0.0
        z = exp(-q)
        y2 = z / (1.0 + z)
        return [1.0 - y2, y2]
    else
        z = exp(q)
        y1 = z / (1.0 + z)
        return [y1, 1.0 - y1]
    end
end

function _bubble_eval(T, x, model, liquid_curve, logP, q)
    (isfinite(logP) && isfinite(q) && abs(logP) < 650.0 && abs(q) <= 600.0) ||
        return nothing
    P = exp(logP)
    y = _fractions(q)
    all(v -> v > 0.0, y) || return nothing
    l = _select_root(liquid_curve, P, :liquid)
    l === nothing && return nothing
    vapor_curve = _curve(T, y, model)
    vapor_curve === nothing && return nothing
    v = _select_root(vapor_curve, P, :vapor)
    v === nothing && return nothing
    phil = _fugacity(T, x, model, l)
    phiv = _fugacity(T, y, model, v)
    (all(isfinite, phil) && all(isfinite, phiv)) || return nothing
    F = (log(x[1]) + phil[1] - log(y[1]) - phiv[1],
         log(x[2]) + phil[2] - log(y[2]) - phiv[2])
    all(isfinite, F) || return nothing
    return (P=P, y=y, l=l, v=v, F=F)
end

_bnorm(e) = max(abs(e.F[1]), abs(e.F[2]))

function _collapsed(e, x)
    separation = abs(log(e.l.rho) - log(e.v.rho)) +
                 max(abs(x[1] - e.y[1]), abs(x[2] - e.y[2]))
    return separation < 1.0e-6
end

function _bubble_valid(e, x)
    _bnorm(e) <= 2.0e-8 || return false
    _collapsed(e, x) && return false
    (e.l.dp > 0.0 && e.v.dp > 0.0) || return false
    # Packing fraction, rather than molar density, identifies the dense phase
    # when component chain lengths are very different.
    e.l.eta > e.v.eta * (1.0 + 1.0e-8) || return false
    return isfinite(e.P) && e.P > 0.0 &&
           abs(sum(e.y) - 1.0) < 1.0e-12
end

function _bubble_column(T, x, model, curve, u, q, e, column)
    h = 1.0e-4
    ep = column == 1 ?
         _bubble_eval(T, x, model, curve, u + h, q) :
         _bubble_eval(T, x, model, curve, u, q + h)
    em = column == 1 ?
         _bubble_eval(T, x, model, curve, u - h, q) :
         _bubble_eval(T, x, model, curve, u, q - h)
    if ep !== nothing && em !== nothing
        return ((ep.F[1] - em.F[1]) / (2.0 * h),
                (ep.F[2] - em.F[2]) / (2.0 * h))
    elseif ep !== nothing
        return ((ep.F[1] - e.F[1]) / h, (ep.F[2] - e.F[2]) / h)
    elseif em !== nothing
        return ((e.F[1] - em.F[1]) / h, (e.F[2] - em.F[2]) / h)
    end
    return nothing
end

function _bubble_step(T, x, model, curve, u, q, e, du, dq)
    du = clamp(du, -1.5, 1.5)
    dq = clamp(dq, -3.0, 3.0)
    oldnorm = _bnorm(e)
    for j in 0:12
        scale = 0.5 ^ j
        un = clamp(u + scale * du, -640.0, 640.0)
        qn = clamp(q + scale * dq, -599.0, 599.0)
        en = _bubble_eval(T, x, model, curve, un, qn)
        en === nothing && continue
        if !_collapsed(e, x) && _collapsed(en, x)
            continue
        end
        if _bnorm(en) < oldnorm * (1.0 - 1.0e-4 * scale) ||
           _bnorm(en) < 1.0e-9
            return (u=un, q=qn, e=en)
        end
    end
    return nothing
end

function _logsum(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _bubble_newton(T, x, model, curve, u, q)
    e = _bubble_eval(T, x, model, curve, u, q)
    e === nothing && return nothing
    for _ in 1:45
        if _bnorm(e) < 1.0e-9
            return _bubble_valid(e, x) ? e : nothing
        end
        col1 = _bubble_column(T, x, model, curve, u, q, e, 1)
        col2 = _bubble_column(T, x, model, curve, u, q, e, 2)
        step = nothing
        if col1 !== nothing && col2 !== nothing
            j11, j21 = col1
            j12, j22 = col2
            determinant = j11 * j22 - j12 * j21
            scale = max(abs(j11), abs(j12), abs(j21), abs(j22), 1.0)
            if isfinite(determinant) && abs(determinant) > 1.0e-13 * scale ^ 2
                du = (-e.F[1] * j22 + j12 * e.F[2]) / determinant
                dq = (j21 * e.F[1] - j11 * e.F[2]) / determinant
                if isfinite(du) && isfinite(dq)
                    step = _bubble_step(T, x, model, curve, u, q, e, du, dq)
                end
            end
        end
        if step === nothing
            # Fugacity-based successive substitution supplies a fallback
            # direction when the Newton Jacobian is poorly conditioned.
            du = _logsum(log(e.y[1]) + e.F[1], log(e.y[2]) + e.F[2])
            dq = e.F[1] - e.F[2]
            step = _bubble_step(T, x, model, curve, u, q, e, du, dq)
        end
        step === nothing && return _bubble_valid(e, x) ? e : nothing
        u = step.u
        q = step.q
        e = step.e
    end
    return _bubble_valid(e, x) ? e : nothing
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_success(P, y, l, v)
    yy = copy(y)
    yy ./= sum(yy)
    return (P_Pa=P, y_vapor=yy,
            rho_liquid_mol_m3=l.rho, rho_vapor_mol_m3=v.rho,
            converged=true, message="ok")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from component fugacity equality.
Pure compositions, and one-component inputs, use a pure saturation solve.
A failed or degenerate coexistence solve returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "T_K")
    x, model = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    n = length(x)
    curve = _curve(T, x, model)
    curve === nothing &&
        return _bubble_failure(n, "could not construct the liquid isotherm")

    if n == 1 || any(v -> v == 0.0, x)
        sat = _saturation(curve)
        sat === nothing &&
            return _bubble_failure(n, "no distinct pure-fluid coexistence was found")
        return _bubble_success(sat.P, x, sat.l, sat.v)
    end

    volatility = zeros(2)
    for i in 1:2
        pure = zeros(2)
        pure[i] = 1.0
        sat = _saturation(_curve(T, pure, model))
        if sat !== nothing
            volatility[i] = sat.P
        else
            # A dimensional initialization scale only; it is never used as
            # an EOS value or as a replacement for a converged bubble point.
            volatility[i] = 0.1 * R * T /
                            (NUMBER_DENSITY_FACTOR * model.m[i] *
                             model.sigma[i] ^ 3)
        end
    end
    all(v -> isfinite(v) && v > 0.0, volatility) ||
        return _bubble_failure(n, "could not construct finite starting estimates")

    w1 = log(x[1]) + log(volatility[1])
    w2 = log(x[2]) + log(volatility[2])
    u0 = _logsum(w1, w2)
    P0 = exp(u0)
    q0 = clamp(w1 - w2, -590.0, 590.0)
    isfinite(P0) ||
        return _bubble_failure(n, "starting pressure exceeds the numerical range")

    last_interval = last(curve.intervals)
    pmax = last_interval.phi * (1.0 - 1.0e-9)
    pmin = max(P0 * 1.0e-10, floatmin(Float64))
    if last_interval.plo > 0.0
        pmin = max(pmin, last_interval.plo * (1.0 + 1.0e-7))
    end
    (isfinite(pmax) && pmax > pmin) ||
        return _bubble_failure(n, "no positive liquid pressure interval was found")

    starts = Tuple{Float64,Float64}[]
    for (factor, offset) in ((1.0, 0.0), (0.5, 0.0), (2.0, 0.0),
                             (1.0, 2.0), (1.0, -2.0),
                             (0.1, 0.0), (5.0, 0.0),
                             (0.03, 3.0), (0.03, -3.0),
                             (10.0, 3.0), (10.0, -3.0),
                             (0.001, 0.0), (30.0, 0.0))
        pp = clamp(P0 * factor, pmin, pmax)
        push!(starts, (log(pp), clamp(q0 + offset, -590.0, 590.0)))
    end
    qfeed = log(x[1]) - log(x[2])
    for factor in (0.1, 1.0, 5.0)
        pp = clamp(P0 * factor, pmin, pmax)
        for q in (qfeed - 3.0, qfeed + 3.0, 0.0)
            push!(starts, (log(pp), clamp(q, -590.0, 590.0)))
        end
    end

    for (u, q) in starts
        answer = _bubble_newton(T, x, model, curve, u, q)
        if answer !== nothing && _bubble_valid(answer, x)
            return _bubble_success(answer.P, answer.y, answer.l, answer.v)
        end
    end
    return _bubble_failure(n,
        "no distinct bubble point satisfied pressure and fugacity closure")
end

end