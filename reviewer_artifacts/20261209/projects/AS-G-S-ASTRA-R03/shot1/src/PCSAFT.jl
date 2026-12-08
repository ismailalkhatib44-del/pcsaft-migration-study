module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)

# Full-precision coefficients from PERTPAR in the supplied Gross source.
# The multiplier on each B row is applied once, as in that source.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

# A small forward differentiation scalar. Its derivatives are exact
# derivatives of the implemented floating-point expressions, without
# temperature or composition finite-difference step sizes.
struct D1 <: Number
    v::Float64
    d::Float64
end

Base.zero(::Type{D1}) = D1(0.0, 0.0)
Base.zero(::D1) = zero(D1)
Base.one(::Type{D1}) = D1(1.0, 0.0)
Base.one(::D1) = one(D1)

Base.:+(a::D1, b::D1) = D1(a.v + b.v, a.d + b.d)
Base.:+(a::D1, b::Real) = D1(a.v + b, a.d)
Base.:+(a::Real, b::D1) = b + a
Base.:-(a::D1) = D1(-a.v, -a.d)
Base.:-(a::D1, b::D1) = D1(a.v - b.v, a.d - b.d)
Base.:-(a::D1, b::Real) = D1(a.v - b, a.d)
Base.:-(a::Real, b::D1) = D1(a - b.v, -b.d)
Base.:*(a::D1, b::D1) = D1(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::D1, b::Real) = D1(a.v * b, a.d * b)
Base.:*(a::Real, b::D1) = b * a
Base.:/(a::D1, b::D1) = D1(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::D1, b::Real) = D1(a.v / b, a.d / b)
Base.:/(a::Real, b::D1) = D1(a / b.v, -(a / b.v) * b.d / b.v)
Base.inv(a::D1) = 1 / a

function Base.:^(a::D1, n::Integer)
    n == 0 && return one(a)
    return D1(a.v^n, n * a.v^(n - 1) * a.d)
end

function Base.exp(a::D1)
    v = exp(a.v)
    return D1(v, v * a.d)
end

Base.log(a::D1) = D1(log(a.v), a.d / a.v)
Base.log1p(a::D1) = D1(log1p(a.v), a.d / (1 + a.v))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(v, label; allowzero=false)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) || throw(ArgumentError("$label must be finite"))
    if allowzero
        w >= 0 || throw(ArgumentError("$label must be nonnegative"))
    else
        w > 0 || throw(ArgumentError("$label must be positive"))
    end
    return w
end

function _vector(v, n, label; allowzero=false)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(DimensionMismatch("$label must have length $n"))
    return [_scalar(w, label; allowzero=allowzero) for w in v]
end

function _inputs(x, m, sigma, epsilon, kij; molar_mass=nothing)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    xx = _vector(x, n, "x"; allowzero=true)
    sx = sum(xx)
    isfinite(sx) && sx > 0 || throw(ArgumentError("composition has zero or invalid sum"))
    abs(sx - 1) <= 1.0e-8 ||
        throw(ArgumentError("x must sum to one (within 1e-8)"))
    xx ./= sx

    mm = _vector(m, n, "m")
    ss = _vector(sigma, n, "sigma_A")
    ee = _vector(epsilon, n, "epsilon_K"; allowzero=true)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    mass = molar_mass === nothing ? nothing :
        _vector(molar_mass, n, "molar_mass_g_mol")
    return xx, Parameters(mm, ss, ee, kk), mass
end

# Density-independent quantities. T or x may contain D1 scalars.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    q0 = zero(T + x[1])
    q1 = zero(q0)
    q2 = zero(q0)
    q3 = zero(q0)
    for i in 1:n
        xm = x[i] * p.m[i]
        q0 += xm
        q1 += xm * d[i]
        q2 += xm * d[i]^2
        q3 += xm * d[i]^3
    end
    f1 = (q0 - 1) / q0
    f2 = f1 * (q0 - 2) / q0
    aa = ntuple(i -> AP[i][1] + f1 * AP[i][2] + f2 * AP[i][3], 7)
    bb = ntuple(i -> BP[i][1] + f1 * BP[i][2] + f2 * BP[i][3], 7)

    s1 = zero(q0)
    s2 = zero(q0)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1 - p.kij[i, j])
        common = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += common * (eij / T)
        s2 += common * (eij / T)^2
    end
    return (
        T=T, x=x, p=p, d=d, mb=q0, q2=q2, q3=q3,
        vseg=(pi / 6) * q3,
        alpha=q1 * q2 / (q0 * q3),
        beta=q2^3 / (q0 * q3^2),
        aa=aa, bb=bb, s1=s1, s2=s2,
    )
end

# A.4--A.31. Moment ratios remove all divisions by density, including
# at the ideal-gas limit. a is Ares/(n R T); Z includes the ideal term.
function _eos_eta(eta, c)
    u = 1 - eta
    rho_number = eta / c.vseg
    zeta2 = eta * c.q2 / c.q3

    ahs = 3 * c.alpha * eta / u +
          c.beta * eta / u^2 +
          (c.beta - 1) * log1p(-eta)
    zhs = eta / u + 3 * c.alpha * eta / u^2 +
          c.beta * eta^2 * (3 - eta) / u^3

    achain = zero(eta + c.mb)
    zchain = zero(achain)
    for i in eachindex(c.x)
        w = (c.d[i] / 2) * zeta2
        gm1 = eta / u + 3 * w / u^2 + 2 * w^2 / u^3
        g = 1 + gm1
        rho_g_rho = eta / u^2 +
                    3 * w * (1 + eta) / u^3 +
                    2 * w^2 * (2 + eta) / u^4
        chain_weight = c.x[i] * (1 - c.p.m[i])
        achain += chain_weight * log1p(gm1)
        zchain += chain_weight * rho_g_rho / g
    end

    i1 = zero(achain)
    i2 = zero(achain)
    di1 = zero(achain)
    di2 = zero(achain)
    for j in 7:-1:1
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
        di1 = di1 * eta + j * c.aa[j]
        di2 = di2 * eta + j * c.bb[j]
    end

    # Corrected A.11: the entire bracket is inverted.
    c1 = 1 / (1 + c.mb * (8 * eta - 2 * eta^2) / u^4 +
              (1 - c.mb) * (20 * eta - 27 * eta^2 +
               12 * eta^3 - 2 * eta^4) / (u * (2 - eta))^2)
    c2 = -c1^2 * (
        c.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u * (2 - eta))^3
    )

    adisp = -2 * pi * rho_number * i1 * c.s1 -
             pi * rho_number * c.mb * c1 * i2 * c.s2
    zdisp = -2 * pi * rho_number * di1 * c.s1 -
             pi * rho_number * c.mb * (c1 * di2 + c2 * eta * i2) * c.s2

    return (
        a=c.mb * ahs + achain + adisp,
        Z=1 + c.mb * zhs + zchain + zdisp,
    )
end

_eos_rho(rho, c) = _eos_eta(rho * NUMBER_DENSITY_FACTOR * c.vseg, c)
_rho(eta, c) = eta / (NUMBER_DENSITY_FACTOR * c.vseg)
_pressure_eta(eta, c) = R * c.T * _rho(eta, c) * _eos_eta(eta, c).Z

function _pressure_slope(eta, c)
    e = _eos_eta(D1(eta, 1.0), c)
    return R * c.T / (NUMBER_DENSITY_FACTOR * c.vseg) *
           (e.Z.v + eta * e.Z.d)
end

# Residual chemical potentials divided by RT, at fixed T and density.
# For a binary, the simplex derivative a_x1-a_x2 provides exactly the
# projected derivatives in A.33, including the direct chain derivative.
function _chemical(rho, c)
    e = _eos_rho(rho, c)
    base = e.a + e.Z - 1
    if length(c.x) == 1
        return [base], e
    end
    xd = [D1(c.x[1], 1.0), D1(c.x[2], -1.0)]
    cd = _prepare(c.T, xd, c.p)
    ax = _eos_rho(rho, cd).a.d
    mu = [base + c.x[2] * ax, base - c.x[1] * ax]
    return mu, e
end

function _bisect_zero(f, a, b, fa, fb)
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("internal root bracket does not change sign"))
    for iteration in 1:90
        mid = (a + b) / 2
        fm = f(mid)
        if fm == 0 || mid == a || mid == b
            return mid
        end
        if signbit(fa) != signbit(fm)
            b, fb = mid, fm
        else
            a, fa = mid, fm
        end
    end
    return (a + b) / 2
end

function _golden_minimum(f, a, b)
    g = (sqrt(5.0) - 1) / 2
    u = b - g * (b - a)
    v = a + g * (b - a)
    fu, fv = f(u), f(v)
    for iteration in 1:55
        if fu < fv
            b, v, fv = v, u, fu
            u = b - g * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + g * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? u : v
end

# Locate spinodals before pressure roots. Adding refined local extrema
# of dP/deta also resolves narrow loops near a critical point.
function _make_curve(c)
    points = [0.0]
    append!(points, exp.(range(log(1.0e-14), log(0.002); length=96)))
    append!(points, range(0.002, ETA_MAX; length=513))
    sort!(points)
    unique!(points)
    slopes = [_pressure_slope(v, c) for v in points]
    all(isfinite, slopes) || error("nonfinite EOS derivative while locating density branches")

    extra = Float64[]
    for i in 2:(length(points) - 1)
        if slopes[i] > 0 && slopes[i] < slopes[i - 1] &&
                slopes[i] < slopes[i + 1]
            z = _golden_minimum(v -> _pressure_slope(v, c), points[i - 1], points[i + 1])
            _pressure_slope(z, c) < 0 && push!(extra, z)
        elseif slopes[i] < 0 && slopes[i] > slopes[i - 1] &&
                slopes[i] > slopes[i + 1]
            z = _golden_minimum(v -> -_pressure_slope(v, c), points[i - 1], points[i + 1])
            _pressure_slope(z, c) > 0 && push!(extra, z)
        end
    end
    if !isempty(extra)
        append!(points, extra)
        sort!(points)
        unique!(points)
        slopes = [_pressure_slope(v, c) for v in points]
    end

    turns = Float64[]
    for i in 1:(length(points) - 1)
        a, b = points[i], points[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0
            push!(turns, a)
        elseif signbit(fa) != signbit(fb)
            push!(turns, _bisect_zero(v -> _pressure_slope(v, c), a, b, fa, fb))
        end
    end
    edges = sort(vcat(0.0, turns, ETA_MAX))
    distinct = Float64[]
    for v in edges
        if isempty(distinct) || v - distinct[end] > 32 * eps(Float64)
            push!(distinct, v)
        end
    end
    pressures = [_pressure_eta(v, c) for v in distinct]
    all(isfinite, pressures) || error("nonfinite EOS pressure while locating density branches")
    return (context=c, edges=distinct, pressures=pressures)
end

function _solve_pressure(P, c, lo, hi)
    flo = _pressure_eta(lo, c) - P
    fhi = _pressure_eta(hi, c) - P
    tol = 1.0e-7 + 2.0e-11 * P
    abs(flo) <= tol && return lo
    abs(fhi) <= tol && return hi
    signbit(flo) != signbit(fhi) || return nothing

    ideal_eta = P * NUMBER_DENSITY_FACTOR * c.vseg / (R * c.T)
    z = lo < ideal_eta < hi ? ideal_eta : (lo + hi) / 2
    for iteration in 1:120
        fz = _pressure_eta(z, c) - P
        abs(fz) <= tol && return z
        if signbit(flo) != signbit(fz)
            hi, fhi = z, fz
        else
            lo, flo = z, fz
        end
        slope = _pressure_slope(z, c)
        candidate = z - fz / slope
        if !isfinite(candidate) || !(lo < candidate < hi) || candidate == z
            candidate = (lo + hi) / 2
        end
        if candidate == lo || candidate == hi
            break
        end
        z = candidate
    end
    options = [lo, z, hi]
    residuals = [abs(_pressure_eta(v, c) - P) for v in options]
    j = argmin(residuals)
    return residuals[j] <= tol ? options[j] : nothing
end

function _density_roots(P, curve)
    c = curve.context
    roots = Float64[]
    tol = 1.0e-7 + 2.0e-11 * P
    for i in 1:(length(curve.edges) - 1)
        lo, hi = curve.edges[i], curve.edges[i + 1]
        _pressure_slope((lo + hi) / 2, c) > 0 || continue
        pl, ph = curve.pressures[i], curve.pressures[i + 1]
        P >= min(pl, ph) - tol && P <= max(pl, ph) + tol || continue
        root = _solve_pressure(P, c, lo, hi)
        root === nothing && continue
        root > 0 || continue
        _pressure_slope(root, c) > 0 || continue
        if isempty(roots) || abs(root - roots[end]) > 32 * eps(Float64)
            push!(roots, root)
        end
    end
    sort!(roots)
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Z includes the
ideal contribution; Ares is relative to an ideal gas at the same T and density.
Zero density is supported. Negative calculated pressure is allowed for an
imposed density in an unstable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K")
    rho = _scalar(rho_mol_m3, "rho_mol_m3"; allowzero=true)
    xx, p, _ = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, p)
    eta = rho * NUMBER_DENSITY_FACTOR * c.vseg
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid calculation domain"))
    e = _eos_eta(eta, c)
    pressure = rho * R * T * e.Z
    ares = R * T * e.a
    all(isfinite, (pressure, e.Z, ares)) || error("nonfinite fixed-density EOS result")
    return (P_Pa=pressure, Z=e.Z, Ares_J_mol=ares,
            packing_fraction=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Choose the lowest-density mechanically stable root for "vapor", the highest
for "liquid", or the minimum-Gibbs root at fixed composition for "stable".
Sres_J_mol_K uses an ideal-gas reference at the same T and density, matching
the supplied public entropy convention. Sres_TP_J_mol_K is the same-T,P
entropy departure in A.47--A.48. Hres and Gres use the same-T,P reference.
This homogeneous-state operation does not perform a mixture flash.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "T_K")
    P = _scalar(P_Pa, "P_Pa")
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, p, mass = _inputs(x, m, sigma_A, epsilon_K, kij;
                          molar_mass=molar_mass_g_mol)
    c = _prepare(T, xx, p)
    curve = _make_curve(c)
    roots = _density_roots(P, curve)
    isempty(roots) &&
        error("no converged mechanically stable density root within the packing-fraction domain")

    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        gibbs = map(roots) do eta
            e = _eos_eta(eta, c)
            e.Z > 0 ? e.a + e.Z - 1 - log(e.Z) : Inf
        end
        argmin(gibbs)
    end
    eta = roots[index]
    rho = _rho(eta, c)
    mu, e = _chemical(rho, c)
    e.Z > 0 || error("selected state has nonpositive compressibility factor")

    # The temperature derivative is explicitly taken at fixed molar density.
    ct = _prepare(D1(T, 1.0), xx, p)
    aT = _eos_rho(rho, ct).a.d
    lnphi = mu .- log(e.Z)
    ares = R * T * e.a
    hres = R * T * (-T * aT + e.Z - 1)
    # A.47 distinguishes the two entropy reference states:
    # Sres(T,P) = Sres(T,rho) + R log(Z).
    # The required public field reports the same-T,rho quantity.
    sres = R * (-T * aT - e.a)
    sres_tp = sres + R * log(e.Z)
    gres = R * T * (e.a + e.Z - 1 - log(e.Z))
    calculated_pressure = rho * R * T * e.Z
    all(isfinite, (rho, e.Z, ares, hres, sres, sres_tp, gres)) &&
        all(isfinite, lnphi) || error("nonfinite homogeneous-state result")
    pressure_error = abs(calculated_pressure - P)
    pressure_error <= 1.0e-6 + 1.0e-8 * P ||
        error("density iteration did not satisfy the requested pressure")

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* mass) / 1000,
        Z=e.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Sres_TP_J_mol_K=sres_tp,
        Gres_J_mol=gres,
        lnphi=lnphi,
        converged=true,
        P_Pa=calculated_pressure,
        packing_fraction=eta,
        phase=String(phase),
        roots_found=length(roots),
        pressure_relative_error=pressure_error / P,
    )
end

# Complementary logistic weights avoid subtracting a nearly unit number.
function _binary_weights(v)
    if v >= 0
        w = exp(-v)
        return [1 / (1 + w), w / (1 + w)]
    else
        w = exp(v)
        return [w / (1 + w), 1 / (1 + w)]
    end
end

# Coexistence residuals in log packing fractions and, for binaries, log(y1/y2).
# Chemical potentials include the ideal-density and ideal-mixing differences.
# Pressure residuals are scaled, not logged, permitting negative-pressure
# intermediate iterates while keeping the Helmholtz calculation well defined.
function _coexistence(cL, x, p, u, pressure_scale)
    all(isfinite, u) || return nothing
    -700 < u[1] < log(ETA_MAX) || return nothing
    -700 < u[2] < log(ETA_MAX) || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    if length(x) == 1
        y = [1.0]
        cV = cL
    else
        abs(u[3]) < 600 || return nothing
        y = _binary_weights(u[3])
        cV = _prepare(cL.T, y, p)
    end
    rhoL, rhoV = _rho(etaL, cL), _rho(etaV, cV)
    rhoL > rhoV * (1 + 1.0e-5) || return nothing
    muL, eL = _chemical(rhoL, cL)
    muV, eV = _chemical(rhoV, cV)
    pl = R * cL.T * rhoL * eL.Z
    pv = R * cL.T * rhoV * eV.Z
    f = [(pl - pv) / pressure_scale]
    log_density_ratio = log(rhoL / rhoV)
    for i in eachindex(x)
        push!(f, log(x[i]) - log(y[i]) + log_density_ratio + muL[i] - muV[i])
    end
    all(isfinite, f) || return nothing
    return (f=f, PL=pl, PV=pv, etaL=etaL, etaV=etaV,
            rhoL=rhoL, rhoV=rhoV, y=y, cV=cV)
end

function _coexistence_ok(v, cL)
    v === nothing && return false
    v.PL > 0 && v.PV > 0 || return false
    v.rhoL > v.rhoV * (1 + 1.0e-4) || return false
    maximum(abs.(v.f[2:end])) <= 2.0e-8 || return false
    abs(v.PL - v.PV) <= 1.0e-5 + 1.0e-7 * max(v.PL, v.PV) || return false
    _pressure_slope(v.etaL, cL) > 0 || return false
    _pressure_slope(v.etaV, v.cV) > 0 || return false
    return true
end

function _newton_coexistence(cL, x, p, initial, pressure_scale)
    u = copy(initial)
    v = _coexistence(cL, x, p, u, pressure_scale)
    v === nothing && return nothing
    n = length(u)
    for iteration in 1:90
        if maximum(abs.(v.f)) < 2.0e-9 && _coexistence_ok(v, cL)
            return v
        end

        jac = zeros(n, n)
        for j in 1:n
            h = 2.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            vp = _coexistence(cL, x, p, up, pressure_scale)
            vm = _coexistence(cL, x, p, um, pressure_scale)
            if vp !== nothing && vm !== nothing
                jac[:, j] = (vp.f - vm.f) / (2 * h)
            elseif vp !== nothing
                jac[:, j] = (vp.f - v.f) / h
            elseif vm !== nothing
                jac[:, j] = (v.f - vm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        scales = [max(norm(jac[:, j]), 1.0e-12) for j in 1:n]
        js = jac ./ reshape(scales, 1, n)
        merit = sum(abs2, v.f)
        accepted = false

        # Newton first, then regularized least squares if its direction
        # cannot reduce the residual. Column scaling controls conditioning.
        for damping in (0.0, 1.0e-5, 1.0e-3, 0.1, 1.0, 10.0)
            w = try
                damping == 0 ? -(js \ v.f) :
                    -((transpose(js) * js + damping * I) \ (transpose(js) * v.f))
            catch err
                if err isa SingularException || err isa LAPACKException
                    continue
                end
                rethrow()
            end
            step = w ./ scales
            all(isfinite, step) || continue
            largest = maximum(abs.(step))
            largest > 3 && (step .*= 3 / largest)
            factor = 1.0
            for backtrack in 1:24
                candidate_u = u + factor * step
                candidate = _coexistence(cL, x, p, candidate_u, pressure_scale)
                if candidate !== nothing &&
                        sum(abs2, candidate.f) < merit * (1 - 1.0e-4 * factor)
                    u, v = candidate_u, candidate
                    accepted = true
                    break
                end
                factor /= 2
            end
            accepted && break
        end
        if !accepted
            return _coexistence_ok(v, cL) ? v : nothing
        end
    end
    return _coexistence_ok(v, cL) ? v : nothing
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end

# Initialization only: rough corresponding-state scales are used to order
# seeds. Every accepted result is solved from the PC-SAFT equations.
function _bubble_seeds(T, x, p, cL, curveL)
    n = length(x)
    p_estimates = Float64[]
    for i in 1:n
        d = p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
        scale = R * T / (NUMBER_DENSITY_FACTOR * (pi / 6) * p.m[i] * d^3)
        tc_estimate = p.epsilon[i] * (0.8 + 0.5 * p.m[i])
        push!(p_estimates, 0.03 * scale * exp(clamp(5 * (1 - tc_estimate / T), -30.0, 10.0)))
    end
    guess = sum(x .* p_estimates)
    pscale = R * T / (NUMBER_DENSITY_FACTOR * cL.vseg)
    pressures = [pscale * exp(v) for v in range(-24.0, 2.0; length=19)]
    append!(pressures, [guess / 3, guess, 3 * guess])
    for pp in curveL.pressures
        if pp > 0 && isfinite(pp)
            append!(pressures, pp .* [0.05, 0.3, 0.75, 1.25])
        end
    end
    filter!(v -> isfinite(v) && v > 0, pressures)
    unique!(pressures)
    sort!(pressures; by=v -> abs(log(v / guess)))

    if n == 1
        ys = [[1.0]]
    else
        weighted = x .* p_estimates
        yguess = weighted ./ sum(weighted)
        candidates = [yguess[1], x[1], 0.99, 0.01, 0.9, 0.1, 0.5, 0.9999, 0.0001]
        ys = Vector{Float64}[]
        for yy in candidates
            z = clamp(yy, 1.0e-12, 1 - 1.0e-12)
            if !any(y -> abs(y[1] - z) < 1.0e-12, ys)
                push!(ys, [z, 1 - z])
            end
        end
    end
    return pressures, ys
end

function _bubble_core(T, x, p)
    n = length(x)
    cL = _prepare(T, x, p)
    curveL = _make_curve(cL)
    pressures, ys = _bubble_seeds(T, x, p, cL, curveL)
    liquid_roots = [_density_roots(pp, curveL) for pp in pressures]

    for y in ys
        cV = n == 1 ? cL : _prepare(T, y, p)
        curveV = n == 1 ? curveL : _make_curve(cV)
        for k in eachindex(pressures)
            isempty(liquid_roots[k]) && continue
            pp = pressures[k]
            vr = _density_roots(pp, curveV)
            isempty(vr) && continue
            etaL, etaV = liquid_roots[k][end], vr[1]
            _rho(etaL, cL) > _rho(etaV, cV) * (1 + 1.0e-4) || continue
            initial = [log(etaL), log(etaV)]
            n == 2 && push!(initial, log(y[1] / y[2]))
            result = _newton_coexistence(cL, x, p, initial, max(pp, 1000.0))
            result === nothing && continue
            _coexistence_ok(result, cL) || continue
            pressure = (result.PL + result.PV) / 2

            # Reject solutions on intervening density branches or the
            # homogeneous solution of the coexistence equations.
            lr = _density_roots(pressure, curveL)
            final_vapor_curve = n == 1 ? curveL : _make_curve(result.cV)
            vrfinal = _density_roots(pressure, final_vapor_curve)
            isempty(lr) && continue
            isempty(vrfinal) && continue
            abs(result.etaL - lr[end]) <= 2.0e-6 * max(result.etaL, 1.0e-6) || continue
            abs(result.etaV - vrfinal[1]) <= 2.0e-6 * max(result.etaV, 1.0e-6) || continue

            return (
                P_Pa=pressure,
                y_vapor=result.y ./ sum(result.y),
                rho_liquid_mol_m3=result.rhoL,
                rho_vapor_mol_m3=result.rhoV,
                converged=true,
                pressure_mismatch_Pa=abs(result.PL - result.PV),
                chemical_potential_residual=maximum(abs.(result.f[2:end])),
                message="distinct liquid and vapor roots satisfy pressure and chemical-potential equality",
            )
        end
    end
    return _bubble_failure(n,
        "no distinct, mechanically stable vapor-liquid solution converged; a bubble point may not exist at this temperature")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve the isothermal binary bubble equations. Also accepts a single component
for saturation calculations. Binary composition endpoints reduce to the
corresponding pure-fluid problem. Numerical failure returns converged=false
and NaN outputs. Invalid inputs throw clear exceptions.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "T_K")
    x, p, _ = _inputs(x_liquid, m, sigma_A, epsilon_K, kij;
                      molar_mass=molar_mass_g_mol)
    if length(x) == 2 && (x[1] == 0 || x[2] == 0)
        j = x[1] == 0 ? 2 : 1
        pure = Parameters([p.m[j]], [p.sigma[j]], [p.epsilon[j]], zeros(1, 1))
        result = _bubble_core(T, [1.0], pure)
        y = result.converged ? copy(x) : fill(NaN, 2)
        return merge(result, (y_vapor=y,))
    end
    return _bubble_core(T, x, p)
end

end