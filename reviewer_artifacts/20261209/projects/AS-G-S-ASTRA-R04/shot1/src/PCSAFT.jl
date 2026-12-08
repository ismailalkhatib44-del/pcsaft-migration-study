module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const PI = Float64(pi)
const ETA_LIMIT = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

# Rows are powers 0:6; columns are the three chain-length coefficients.
# Retain the precision in Gross's supplied Fortran implementation.
const ACOEF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BCOEF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675),
)

# A univariate second-order forward differentiation number.
# d and dd are derivatives, not Taylor coefficients. The same Helmholtz
# expression supplies density, temperature and independent composition
# derivatives without numerical differentiation of thermodynamic properties.
struct D2
    v::Float64
    d::Float64
    dd::Float64
end

D2(v::Real) = D2(Float64(v), 0.0, 0.0)
Base.zero(::D2) = D2(0.0)
Base.zero(::Type{D2}) = D2(0.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::D2, b::Real) = D2(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::D2) = b + a

Base.:-(a::D2) = D2(-a.v, -a.d, -a.dd)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:-(a::D2, b::Real) = a + (-b)
Base.:-(a::Real, b::D2) = a + (-b)

Base.:*(a::D2, b::D2) = D2(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd,
)
Base.:*(a::D2, b::Real) = D2(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::D2) = b * a

function Base.inv(a::D2)
    v = inv(a.v)
    return D2(v, -a.d * v^2, 2.0 * a.d^2 * v^3 - a.dd * v^2)
end

Base.:/(a::D2, b::D2) = a * inv(b)
Base.:/(a::D2, b::Real) = a * inv(b)
Base.:/(a::Real, b::D2) = a * inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return D2(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return D2(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2,
    )
end

function Base.exp(a::D2)
    v = exp(a.v)
    return D2(v, v * a.d, v * (a.dd + a.d^2))
end

function Base.log(a::D2)
    q = a.d / a.v
    return D2(log(a.v), q, a.dd / a.v - q^2)
end

function Base.log1p(a::D2)
    den = 1.0 + a.v
    q = a.d / den
    return D2(log1p(a.v), q, a.dd / den - q^2)
end

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector || value isa Tuple ||
        throw(ArgumentError("$name must be a vector or tuple"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (name, v) in (("m", mm), ("sigma_A", ss), ("epsilon_K", ee))
        length(v) == n || throw(ArgumentError("$name has the wrong length"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            q = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = q
            kk[j, i] = q
        end
    end
    return (x=xx, m=mm, s=ss, e=ee, k=kk)
end

function _masses(mass, n)
    mass = _vector(mass, "molar_mass_g_mol")
    length(mass) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(t -> t > 0.0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    return mass
end

# Density-independent quantities. Internal diameters are in angstrom.
# x is deliberately NOT normalized here: Appendix A requires independent
# mole-fraction derivatives at constant total number density.
function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    s0 = zero(T + x[1])
    s1 = zero(s0)
    s2 = zero(s0)
    s3 = zero(s0)
    for i in 1:n
        w = x[i] * m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    f1 = 1.0 - 1.0 / s0
    f2 = f1 * (1.0 - 2.0 / s0)
    a = ntuple(i -> ACOEF[i][1] + f1 * ACOEF[i][2] +
                    f2 * ACOEF[i][3], 7)
    b = ntuple(i -> BCOEF[i][1] + f1 * BCOEF[i][2] +
                    f2 * BCOEF[i][3], 7)
    order1 = zero(s0)
    order2 = zero(s0)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = (1.0 - kij[i, j]) * sqrt(epsilon[i]) * sqrt(epsilon[j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        order1 += w * (eij / T)
        order2 += w * (eij / T)^2
    end
    return (
        mbar=s0, c3=(PI / 6.0) * s3,
        q12=s1 * s2 / (s0 * s3),
        q23=s2^3 / (s0 * s3^2),
        z2coef=s2 / s3,
        d=d, chain=[x[i] * (m[i] - 1.0) for i in 1:n],
        a=a, b=b, order1=order1, order2=order2,
    )
end

# Reduced residual Helmholtz energy Ares/(N*k*T).
# Moment ratios remove apparent 0/0 singularities at zero density.
function _alpha(c, eta)
    u = 1.0 - eta
    ahs = 3.0 * c.q12 * eta / u +
          c.q23 * eta / u^2 +
          (c.q23 - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    z2 = eta * c.z2coef
    for i in eachindex(c.d)
        q = 0.5 * c.d[i]
        gminus1 = eta / u + 3.0 * q * z2 / u^2 +
                  2.0 * (q * z2)^2 / u^3
        ahc -= c.chain[i] * log1p(gminus1)
    end
    i1 = c.a[7]
    i2 = c.b[7]
    for j in 6:-1:1
        i1 = i1 * eta + c.a[j]
        i2 = i2 * eta + c.b[j]
    end

    # Corrected equation A.11: the entire bracket is inverted.
    c1 = 1.0 / (
        1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    number_density = eta / c.c3
    adisp = -2.0 * PI * number_density * i1 * c.order1 -
            PI * number_density * c.mbar * c1 * i2 * c.order2
    return ahc + adisp
end

function _eos(c, T, eta::Float64)
    a = _alpha(c, D2(eta, 1.0, 0.0))
    Z = 1.0 + eta * a.d
    scale = R * T / (NUMBER_DENSITY_FACTOR * c.c3)
    rho = eta / (NUMBER_DENSITY_FACTOR * c.c3)
    P = scale * eta * Z
    dP = scale * (Z + eta * (a.d + eta * a.dd))
    return (a=a.v, Z=Z, P=P, dP=dP, eta=eta, rho=rho)
end

function _bisect_sign(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ErrorException("internal root bracket is invalid"))
    for iteration in 1:100
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        if fm == 0.0 || mid == lo || mid == hi ||
           hi - lo <= 8.0 * eps(Float64) * max(abs(mid), 1.0e-8)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return lo + 0.5 * (hi - lo)
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:64
        if fa < fb
            hi = b
            b, fb = a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo = a
            a, fa = b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

# Find mechanically stable intervals by locating pressure extrema.
# Logarithmic points resolve the vapor region. Refinement around sampled
# derivative extrema can also resolve narrow near-critical spinodal pairs.
function _isotherm(T, c)
    scale = R * T / (NUMBER_DENSITY_FACTOR * c.c3)
    isfinite(scale) && scale > 0.0 ||
        throw(ErrorException("parameters exceed the numerical range"))
    grid = collect(range(0.0, ETA_LIMIT; length=257))
    append!(grid, exp.(range(log(1.0e-14), log(0.02); length=80)))
    sort!(grid)
    unique!(grid)
    slope(t) = _eos(c, T, t).dP / scale
    slopes = [slope(t) for t in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite pressure derivative on the isotherm"))
    spinodals = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0
            push!(spinodals, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(spinodals, _bisect_sign(slope, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        if a > 0.0 && b > 0.0 && d > 0.0 && b < a && b < d
            t = _golden_minimum(slope, grid[i - 1], grid[i + 1])
            if slope(t) < 0.0
                push!(spinodals, _bisect_sign(slope, grid[i - 1], t))
                push!(spinodals, _bisect_sign(slope, t, grid[i + 1]))
            end
        elseif a < 0.0 && b < 0.0 && d < 0.0 && b > a && b > d
            t = _golden_minimum(z -> -slope(z), grid[i - 1], grid[i + 1])
            if slope(t) > 0.0
                push!(spinodals, _bisect_sign(slope, grid[i - 1], t))
                push!(spinodals, _bisect_sign(slope, t, grid[i + 1]))
            end
        end
    end
    sort!(spinodals)
    edges = [0.0]
    for t in spinodals
        if 0.0 < t < ETA_LIMIT &&
           t - edges[end] > 1.0e-11 * max(t, 1.0e-6)
            push!(edges, t)
        end
    end
    push!(edges, ETA_LIMIT)
    intervals = NTuple{4, Float64}[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        if slope(0.5 * (lo + hi)) > 0.0
            plo = _eos(c, T, lo).P
            phi = _eos(c, T, hi).P
            isfinite(plo) && isfinite(phi) && phi > plo &&
                push!(intervals, (lo, hi, plo, phi))
        end
    end
    return (T=T, c=c, scale=scale, intervals=intervals)
end

function _root_interval(iso, interval, P)
    lo, hi, plo, phi = interval
    tolerance = max(1.0e-12, 2.0e-11 * P)
    (P >= plo - tolerance && P <= phi + tolerance) || return nothing
    fraction = clamp((P - plo) / (phi - plo), 0.0, 1.0)
    eta = lo + fraction * (hi - lo)
    best = _eos(iso.c, iso.T, eta)
    best_error = abs(best.P - P)
    for iteration in 1:110
        point = _eos(iso.c, iso.T, eta)
        residual = point.P - P
        isfinite(residual) || return nothing
        if abs(residual) < best_error
            best, best_error = point, abs(residual)
        end
        if abs(residual) <= tolerance
            best = point
            best_error = abs(residual)
            break
        end
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        next_eta = point.dP > 0.0 ? eta - residual / point.dP : NaN
        if !isfinite(next_eta) || !(lo < next_eta < hi)
            next_eta = lo + 0.5 * (hi - lo)
        end
        if next_eta == eta || next_eta == lo || next_eta == hi
            break
        end
        eta = next_eta
    end
    # An absolute pressure floor accommodates cancellation in a dense
    # liquid at low pressure, while retaining a tight relative criterion.
    if best_error <= max(2.0e-6, 2.0e-9 * P) &&
       best.Z > 0.0 && best.dP > 0.0
        return best
    end
    return nothing
end

function _density_roots(iso, P)
    roots = NamedTuple[]
    for interval in iso.intervals
        root = _root_interval(iso, interval, P)
        root === nothing || push!(roots, root)
    end
    return roots
end

_gibbs_reduced(point) = point.a + point.Z - 1.0 - log(point.Z)

# Chemical potentials relative to the ideal gas at the same T and density.
# This function also works where pressure is negative, which is useful
# during a safeguarded equilibrium iteration.
function _bulk(T, rho, x, m, sigma, epsilon, kij, c)
    eta = NUMBER_DENSITY_FACTOR * rho * c.c3
    point = _eos(c, T, eta)
    ax = zeros(length(x))
    for k in eachindex(x)
        xd = [D2(x[i], i == k ? 1.0 : 0.0, 0.0) for i in eachindex(x)]
        cd = _context(T, xd, m, sigma, epsilon, kij)
        a = _alpha(cd, NUMBER_DENSITY_FACTOR * rho * cd.c3)
        ax[k] = a.d
    end
    common = point.a + point.Z - 1.0 - dot(x, ax)
    mu = ax .+ common
    return merge(point, (mu=mu,))
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        Gres_J_mol=NaN, lnphi=fill(NaN, n), converged=false,
        message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous non-associating PC-SAFT at fixed molar density.
Temperature is K, density is mol/m³, and pressure is Pa. Zero density
returns the ideal-gas limit. Negative calculated pressures are permitted.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    data = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, data.x, data.m, data.s, data.e, data.k)
    eta = NUMBER_DENSITY_FACTOR * rho * c.c3
    isfinite(eta) && 0.0 <= eta < ETA_LIMIT ||
        throw(ArgumentError("density is outside the fluid packing-fraction domain"))
    point = _eos(c, T, eta)
    good = all(isfinite, (point.P, point.Z, point.a, point.dP))
    return (
        P_Pa=point.P, Z=point.Z, Ares_J_mol=R * T * point.a,
        converged=good, packing_fraction=eta,
        mechanically_stable=point.dP > 0.0,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density stable pressure root for "vapor", the
highest-density root for "liquid", or the minimum homogeneous Gibbs-energy
root for "stable". A single available root serves both phase labels.

Ares and Sres_J_mol_K use the ideal-gas reference at the same T and density,
matching the supplied public entropy convention. Hres, Gres and the
additional Sres_TP_J_mol_K use the reference at the same T and pressure.
The entropy conversion is Sres_TP_J_mol_K = Sres_J_mol_K + R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    data = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(data.x))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _context(T, data.x, data.m, data.s, data.e, data.k)
    iso = _isotherm(T, c)
    roots = _density_roots(iso, P)
    isempty(roots) &&
        return _state_failure(length(data.x), "no converged stable pressure root")
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        argmin([_gibbs_reduced(q) for q in roots])
    end
    root = roots[index]
    bulk = _bulk(T, root.rho, data.x, data.m, data.s, data.e, data.k, c)
    ct = _context(D2(T, 1.0, 0.0), data.x, data.m, data.s, data.e, data.k)
    at = _alpha(ct, NUMBER_DENSITY_FACTOR * root.rho * ct.c3).d
    lnphi = bulk.mu .- log(bulk.Z)
    ar = R * T * bulk.a
    hr = R * T * (-T * at + bulk.Z - 1.0)
    # Equation A.47 distinguishes the two ideal-gas entropy references.
    # The public Sres column uses the same-T,density reference.
    sr = R * (-T * at - bulk.a)
    sr_tp = sr + R * log(bulk.Z)
    gr = R * T * _gibbs_reduced(bulk)
    good = all(isfinite, (root.rho, bulk.Z, ar, hr, sr, sr_tp, gr)) &&
           all(isfinite, lnphi)
    return (
        rho_mol_m3=root.rho,
        rho_mass_kg_m3=root.rho * dot(data.x, mass) * 1.0e-3,
        Z=bulk.Z, Ares_J_mol=ar, Hres_J_mol=hr,
        Sres_J_mol_K=sr, Sres_TP_J_mol_K=sr_tp,
        Gres_J_mol=gr, lnphi=lnphi,
        converged=good, P_calculated_Pa=bulk.P,
        pressure_residual_Pa=bulk.P - P,
        packing_fraction=root.eta, roots_found=length(roots), phase=ph,
    )
end

# Pure saturation is used both for binary endpoint limits and for
# parameterized initial estimates. No component-name lookup is involved.
function _pure_saturation(T, m, sigma, epsilon)
    c = _context(T, [1.0], [m], [sigma], [epsilon], zeros(1, 1))
    iso = _isotherm(T, c)
    length(iso.intervals) >= 2 || return nothing
    vi, li = first(iso.intervals), last(iso.intervals)
    plo = max(0.0, vi[3], li[3])
    phi = min(vi[4], li[4])
    phi > plo && phi > 0.0 || return nothing
    lower = plo > 0.0 ? plo + 1.0e-9 * (phi - plo) : phi * 1.0e-24
    upper = phi - 1.0e-9 * (phi - plo)
    0.0 < lower < upper || return nothing

    function at_pressure(P)
        v = _root_interval(iso, vi, P)
        l = _root_interval(iso, li, P)
        (v === nothing || l === nothing) && return nothing
        return (f=_gibbs_reduced(l) - _gibbs_reduced(v), l=l, v=v)
    end
    low = at_pressure(lower)
    high = at_pressure(upper)
    (low === nothing || high === nothing) && return nothing
    signbit(low.f) != signbit(high.f) || return nothing
    a, b = log(lower), log(upper)
    result = nothing
    P = sqrt(lower * upper)
    for iteration in 1:100
        mid = 0.5 * (a + b)
        P = exp(mid)
        result = at_pressure(P)
        result === nothing && return nothing
        if abs(result.f) < 2.0e-11 || b - a < 2.0e-12
            break
        end
        if signbit(result.f) == signbit(low.f)
            a = mid
            low = result
        else
            b = mid
        end
    end
    result === nothing && return nothing
    abs(result.f) <= 1.0e-8 || return nothing
    result.l.rho > result.v.rho * 1.0001 || return nothing
    return (
        P_Pa=P, rho_liquid_mol_m3=result.l.rho,
        rho_vapor_mol_m3=result.v.rho,
    )
end

function _pressure_seed(T, m, sigma, epsilon)
    # A dimensionally consistent heuristic used ONLY to start iterations
    # when pure saturation is unavailable, e.g. a supercritical solute.
    tc = epsilon * max(0.3, 1.3 + 0.7 * log(m))
    pc = 0.08 * R * tc / (NUMBER_DENSITY_FACTOR * m * sigma^3)
    logp = log(pc) + 5.0 * (1.0 - tc / T)
    return exp(clamp(logp, log(1.0e-12), log(1.0e12)))
end

function _binary_fractions(u)
    q = exp(-abs(u))
    if u >= 0.0
        return [1.0 / (1.0 + q), q / (1.0 + q)]
    end
    return [q / (1.0 + q), 1.0 / (1.0 + q)]
end

# Unknowns are log molar liquid density, log molar vapor density, and
# log(y1/y2). Residuals express equal pressure and equal chemical potentials.
function _bubble_residual(T, data, cl, u, pscale)
    all(isfinite, u) || return nothing
    rhol, rhov = exp(u[1]), exp(u[2])
    isfinite(rhol) && isfinite(rhov) && rhov > 0.0 ||
        return nothing
    rhol > rhov * (1.0 + 1.0e-7) || return nothing
    y = _binary_fractions(u[3])
    all(t -> t > 0.0 && isfinite(t), y) || return nothing
    cv = _context(T, y, data.m, data.s, data.e, data.k)
    etal = NUMBER_DENSITY_FACTOR * rhol * cl.c3
    etav = NUMBER_DENSITY_FACTOR * rhov * cv.c3
    0.0 < etal < ETA_LIMIT && 0.0 < etav < ETA_LIMIT ||
        return nothing
    l = _bulk(T, rhol, data.x, data.m, data.s, data.e, data.k, cl)
    v = _bulk(T, rhov, y, data.m, data.s, data.e, data.k, cv)
    r = [
        (l.P - v.P) / pscale,
        log(data.x[1]) + u[1] + l.mu[1] -
            log(y[1]) - u[2] - v.mu[1],
        log(data.x[2]) + u[1] + l.mu[2] -
            log(y[2]) - u[2] - v.mu[2],
    ]
    all(isfinite, r) || return nothing
    return (r=r, l=l, v=v, y=y)
end

function _backtrack(f, u, current, delta)
    all(isfinite, delta) || return nothing
    limit = maximum(abs, delta)
    step = limit > 2.0 ? delta .* (2.0 / limit) : delta
    old_merit = dot(current.r, current.r)
    fraction = 1.0
    for iteration in 1:24
        next_u = u .+ fraction .* step
        next = f(next_u)
        if next !== nothing &&
           dot(next.r, next.r) < old_merit * (1.0 - 1.0e-4 * fraction)
            return (u=next_u, point=next)
        end
        fraction *= 0.5
    end
    return nothing
end

function _newton_bubble(T, data, cl, initial, pscale)
    f(u) = _bubble_residual(T, data, cl, u, pscale)
    u = copy(initial)
    current = f(u)
    current === nothing && return nothing
    for iteration in 1:100
        if maximum(abs, current.r) < 3.0e-10
            return (point=current, iterations=iteration)
        end
        J = zeros(3, 3)
        h = 1.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            plus, minus = f(up), f(um)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.r .- minus.r) ./ (2.0 * h)
            elseif plus !== nothing
                J[:, j] = (plus.r .- current.r) ./ h
            elseif minus !== nothing
                J[:, j] = (current.r .- minus.r) ./ h
            else
                return nothing
            end
        end
        delta = try
            -(J \ current.r)
        catch err
            err isa InterruptException && rethrow()
            fill(NaN, 3)
        end
        trial = _backtrack(f, u, current, delta)
        if trial === nothing
            normal = transpose(J) * J
            gradient = transpose(J) * current.r
            for damping in (1.0e-8, 1.0e-6, 1.0e-4, 0.01, 1.0, 100.0)
                delta = -((normal + damping * I) \ gradient)
                trial = _backtrack(f, u, current, delta)
                trial === nothing || break
            end
        end
        trial === nothing && return nothing
        u, current = trial.u, trial.point
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

function _accept_bubble(T, data, isol, candidate)
    candidate === nothing && return nothing
    s = candidate.point
    s.l.P > 0.0 && s.v.P > 0.0 &&
        s.l.dP > 0.0 && s.v.dP > 0.0 || return nothing
    s.l.rho > s.v.rho * 1.0001 || return nothing
    P = 0.5 * (s.l.P + s.v.P)
    abs(s.l.P - s.v.P) <= max(1.0e-3, 1.0e-8 * P) || return nothing
    maximum(abs, s.r) <= 1.0e-8 || return nothing

    # Reject converged interior/metastable density branches and verify
    # pressure independently using the scalar, bracketed density solver.
    lr = _density_roots(isol, P)
    cv = _context(T, s.y, data.m, data.s, data.e, data.k)
    vr = _density_roots(_isotherm(T, cv), P)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(log(last(lr).rho / s.l.rho)) < 2.0e-5 || return nothing
    abs(log(first(vr).rho / s.v.rho)) < 2.0e-5 || return nothing
    return (
        P_Pa=P, y_vapor=s.y ./ sum(s.y),
        rho_liquid_mol_m3=s.l.rho, rho_vapor_mol_m3=s.v.rho,
        converged=true, residual_norm=maximum(abs, s.r),
        iterations=candidate.iterations,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal vapor-liquid bubble point. Endpoint compositions
use pure saturation. Positive compositions use a safeguarded, multistart
pressure/chemical-potential solve. Return converged=false if no distinct,
mechanically stable vapor-liquid pair is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    data = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(data.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if any(iszero, data.x)
        active = data.x[1] > 0.0 ? 1 : 2
        sat = _pure_saturation(T, data.m[active], data.s[active], data.e[active])
        sat === nothing &&
            return _bubble_failure("no distinct pure-fluid saturation pair found")
        return merge(sat, (y_vapor=copy(data.x), converged=true))
    end

    cl = _context(T, data.x, data.m, data.s, data.e, data.k)
    isol = _isotherm(T, cl)
    isempty(isol.intervals) &&
        return _bubble_failure("no mechanically stable liquid interval found")

    pure = [_pure_saturation(T, data.m[i], data.s[i], data.e[i]) for i in 1:2]
    pcomp = [
        pure[i] === nothing ?
        _pressure_seed(T, data.m[i], data.s[i], data.e[i]) :
        pure[i].P_Pa for i in 1:2
    ]
    pest = dot(data.x, pcomp)
    isfinite(pest) && pest > 0.0 ||
        return _bubble_failure("could not construct a finite pressure estimate")
    yideal = data.x .* pcomp
    yideal ./= sum(yideal)
    seeds = [yideal, [0.95, 0.05], [0.05, 0.95], [0.5, 0.5]]

    for factor in (1.0, 0.3, 3.0, 0.1, 10.0, 0.03, 30.0)
        P = factor * pest
        lower_pressure = last(isol.intervals)[3]
        if lower_pressure > 0.0
            P = max(P, lower_pressure * 1.02 + 1.0)
        end
        lroots = _density_roots(isol, P)
        isempty(lroots) && continue
        liquid = last(lroots)
        for y in seeds
            all(t -> t > 0.0, y) || continue
            cv = _context(T, y, data.m, data.s, data.e, data.k)
            vroots = _density_roots(_isotherm(T, cv), P)
            isempty(vroots) && continue
            vapor = first(vroots)
            liquid.rho > vapor.rho * 1.0001 || continue
            initial = [log(liquid.rho), log(vapor.rho), log(y[1] / y[2])]
            candidate = _newton_bubble(T, data, cl, initial, max(P, 1.0))
            answer = _accept_bubble(T, data, isol, candidate)
            answer === nothing || return answer
        end
    end
    return _bubble_failure(
        "no distinct vapor-liquid bubble point converged; " *
        "the state may be single-phase, near-critical, or outside solver coverage"
    )
end

end