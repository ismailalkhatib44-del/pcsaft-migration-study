module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

# Rows correspond to powers eta^0 through eta^6. Columns correspond
# to the three chain-length coefficients. Preserve the supplied
# Fortran precision, including its factors in the B coefficients.
const ACOEF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BCOEF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2.0, 0.34975477607218 * 2.0,
     -0.12787874908050 * 2.0),
    (-1.33419498282114 * 3.0, 1.29752244631769 * 3.0,
     -3.05195205099107 * 3.0),
    (-5.25089420371162 * 4.0, -4.30386791194303 * 4.0,
     5.16051899359931 * 4.0),
    (5.37112827253230 * 5.0, 38.5344528930499 * 5.0,
     -7.76088601041257 * 5.0),
    (34.4252230677698 * 6.0, -26.9710769414608 * 6.0,
     15.6044623461691 * 6.0),
    (-50.8003365888685 * 7.0, -23.6010990650801 * 7.0,
     -4.23812936930675 * 7.0)
)

# Directional differentiation through second order.
# The dd field is the second derivative, not a Taylor coefficient.
struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = a + (-b)

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

Base.inv(a::Jet) = Jet(
    1.0 / a.v,
    -a.d / a.v^2,
    2.0 * a.d^2 / a.v^3 - a.dd / a.v^2
)
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d / b, a.dd / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, 0.0, 0.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * (n - 1) * a.v^(n - 2) * a.d^2 +
        n * a.v^(n - 1) * a.dd
    )
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v * a.d, v * (a.dd + a.d^2))
end

Base.log(a::Jet) = Jet(
    log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2
)

Base.log1p(a::Jet) = Jet(
    log1p(a.v),
    a.d / (1.0 + a.v),
    a.dd / (1.0 + a.v) - (a.d / (1.0 + a.v))^2
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(value))
    all(isfinite, v) ||
        throw(ArgumentError("$name must contain only finite values"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n ||
            throw(ArgumentError("$name must have the same length as composition"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        iszero(kk[i, i]) ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            meanij = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = meanij
            kk[j, i] = meanij
        end
    end
    return xx, Model(mm, ss, ee, kk)
end

function _masses(mass, n)
    massv = _vector(mass, "molar_mass_g_mol")
    length(massv) == n ||
        throw(ArgumentError("molar mass must have one entry per component"))
    all(t -> t > 0.0, massv) ||
        throw(ArgumentError("molar masses must be positive"))
    return massv
end

# Composition is deliberately not normalized here. Independent x_i
# derivatives, at fixed molecular density, require that extension.
function _prepare(model::Model, T, x)
    n = length(model.m)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    c = ntuple(
        k -> (PI / 6.0) *
             sum(x[i] * model.m[i] * d[i]^(k - 1) for i in 1:n),
        4
    )
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    aa = [r[1] + f1 * r[2] + f2 * r[3] for r in ACOEF]
    bb = [r[1] + f1 * r[2] + f2 * r[3] for r in BCOEF]
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * model.sigma[i] + 0.5 * model.sigma[j]
        eij = (1.0 - model.kij[i, j]) *
              sqrt(model.epsilon[i]) * sqrt(model.epsilon[j])
        factor = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        order1 = order1 + factor * (eij / T)
        order2 = order2 + factor * (eij / T)^2
    end
    return (
        model=model, T=T, x=x, d=d,
        c0=c[1], c1=c[2], c2=c[3], c3=c[4],
        mbar=mbar, aa=aa, bb=bb, order1=order1, order2=order2
    )
end

function _poly(coefficients, z)
    value = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        value = value * z + coefficients[i]
    end
    return value
end

# Reduced residual Helmholtz energy Ares/(nRT).
# The hard-sphere expression is algebraically regular at eta = 0.
function _aeta(p, eta)
    u = 1.0 - eta
    r1 = (p.c1 / p.c0) * (p.c2 / p.c3)
    r2 = (p.c2 / p.c0) * (p.c2 / p.c3)^2
    ahs = 3.0 * r1 * eta / u +
          r2 * eta / u^2 +
          (r2 - 1.0) * log1p(-eta)

    z2 = eta * (p.c2 / p.c3)
    achain = 0.0
    for i in eachindex(p.model.m)
        contact = 0.5 * p.d[i]
        gm1 = eta / u +
              3.0 * contact * z2 / u^2 +
              2.0 * (contact * z2)^2 / u^3
        achain = achain -
                 p.x[i] * (p.model.m[i] - 1.0) * log1p(gm1)
    end

    I1 = _poly(p.aa, eta)
    I2 = _poly(p.bb, eta)
    C1 = inv(
        1.0 +
        p.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - p.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    number_density_A3 = eta / p.c3
    adisp = -2.0 * PI * number_density_A3 * I1 * p.order1 -
            PI * number_density_A3 * p.mbar * C1 * I2 * p.order2
    return p.mbar * ahs + achain + adisp
end

function _ares(model, T, number_density_A3, x)
    p = _prepare(model, T, x)
    return _aeta(p, number_density_A3 * p.c3)
end

function _peta(p, eta::Float64)
    a = _aeta(p, Jet(eta, 1.0, 0.0))
    Z = 1.0 + eta * a.d
    scale = R * p.T / (p.c3 * AVOGADRO * ANGSTROM3)
    rho = eta / (p.c3 * AVOGADRO * ANGSTROM3)
    pressure = scale * eta * Z
    slope = scale * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    return (eta=eta, rho=rho, P=pressure, Z=Z, a=a.v, dp=slope)
end

function _bisect(f, a, b, fa, fb)
    fa == 0.0 && return a
    fb == 0.0 && return b
    all(isfinite, (fa, fb)) || return NaN
    signbit(fa) != signbit(fb) || return NaN
    for iteration in 1:90
        c = 0.5 * (a + b)
        (c == a || c == b) && return c
        fc = f(c)
        isfinite(fc) || return NaN
        fc == 0.0 && return c
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
        b - a <= 8.0 * eps(max(abs(a), abs(b), 1.0e-8)) &&
            return 0.5 * (a + b)
    end
    return 0.5 * (a + b)
end

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:48
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return 0.5 * (a + b)
end

function _add_crossing!(points, f, a, b, fa, fb)
    all(isfinite, (fa, fb)) || return
    if fa == 0.0
        push!(points, a)
    elseif fb == 0.0
        push!(points, b)
    elseif signbit(fa) != signbit(fb)
        root = _bisect(f, a, b, fa, fb)
        isfinite(root) && push!(points, root)
    end
    return
end

function _distinct_sorted(values; atol=1.0e-11)
    sort!(values)
    out = Float64[]
    for v in values
        isfinite(v) || continue
        if isempty(out) || abs(v - out[end]) > atol
            push!(out, v)
        end
    end
    return out
end

# Partition the isotherm at its stationary points. Besides sign
# changes, refine sampled extrema of dP/deta to resolve narrow
# near-critical negative-slope intervals.
function _curve_cuts(p)
    grid = [
        0.0;
        exp.(range(log(1.0e-12), log(0.03), length=48));
        collect(range(0.001, ETA_MAX, length=224))
    ]
    sort!(grid)
    unique!(grid)
    derivative = eta -> _peta(p, eta).dp
    slopes = [derivative(eta) for eta in grid]
    points = Float64[]
    for i in 1:(length(grid) - 1)
        _add_crossing!(
            points, derivative, grid[i], grid[i + 1],
            slopes[i], slopes[i + 1]
        )
    end

    for i in 2:(length(grid) - 1)
        all(isfinite, (slopes[i - 1], slopes[i], slopes[i + 1])) ||
            continue
        isminimum = slopes[i] < slopes[i - 1] &&
                    slopes[i] <= slopes[i + 1]
        ismaximum = slopes[i] > slopes[i - 1] &&
                    slopes[i] >= slopes[i + 1]
        if isminimum || ismaximum
            direction = isminimum ? 1.0 : -1.0
            star = _golden_minimum(
                eta -> direction * derivative(eta),
                grid[i - 1], grid[i + 1]
            )
            fs = derivative(star)
            _add_crossing!(
                points, derivative, grid[i - 1], star,
                slopes[i - 1], fs
            )
            _add_crossing!(
                points, derivative, star, grid[i + 1],
                fs, slopes[i + 1]
            )
        end
    end
    points = [v for v in points if 0.0 < v < ETA_MAX]
    points = _distinct_sorted(points)
    return [0.0; points; ETA_MAX]
end

function _refine_pressure_root(p, target, lo, hi)
    qlo, qhi = _peta(p, lo), _peta(p, hi)
    flo, fhi = qlo.P - target, qhi.P - target
    all(isfinite, (flo, fhi)) || return nothing
    flo <= 0.0 && fhi >= 0.0 || return nothing

    scale = R * p.T / (p.c3 * AVOGADRO * ANGSTROM3)
    eta = clamp(target / scale, lo, hi)
    if !(lo < eta < hi)
        eta = 0.5 * (lo + hi)
    end
    tolerance = max(1.0e-7, 2.0e-11 * target)
    best = nothing
    besterror = Inf

    for iteration in 1:110
        q = _peta(p, eta)
        all(isfinite, (q.P, q.Z, q.a, q.dp)) || return nothing
        f = q.P - target
        if abs(f) < besterror
            best = q
            besterror = abs(f)
        end
        if abs(f) <= tolerance && q.dp > 0.0 && q.Z > 0.0
            return q
        end

        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        midpoint = 0.5 * (lo + hi)
        (midpoint == lo || midpoint == hi) && break
        candidate = q.dp > 0.0 ? eta - f / q.dp : midpoint
        margin = 0.02 * (hi - lo)
        if !isfinite(candidate) ||
           !(lo + margin < candidate < hi - margin)
            candidate = midpoint
        end
        eta = candidate
    end

    if best !== nothing && besterror <= 20.0 * tolerance &&
       best.dp > 0.0 && best.Z > 0.0
        return best
    end
    return nothing
end

function _roots(p, target, cuts)
    roots = NamedTuple[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        hi > lo || continue
        mid = _peta(p, 0.5 * (lo + hi))
        isfinite(mid.dp) && mid.dp > 0.0 || continue
        q = _refine_pressure_root(p, target, lo, hi)
        q === nothing && continue
        if isempty(roots) ||
           abs(q.eta - roots[end].eta) >
           max(1.0e-13, 1.0e-9 * abs(q.eta))
            push!(roots, q)
        end
    end
    sort!(roots, by=q -> q.eta)
    return roots
end

_gibbs_reduced(q) = q.a + q.Z - 1.0 - log(q.Z)

function _lnphi(p, q)
    n = length(p.x)
    rho_A3 = q.eta / p.c3
    gradient = zeros(n)
    for k in 1:n
        xjet = [
            Jet(p.x[i], i == k ? 1.0 : 0.0, 0.0)
            for i in 1:n
        ]
        gradient[k] = _ares(p.model, p.T, rho_A3, xjet).d
    end
    weighted = sum(p.x[i] * gradient[i] for i in 1:n)
    common = q.a + q.Z - 1.0 - log(q.Z) - weighted
    return [common + gradient[i] for i in 1:n]
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), P_Pa=NaN, eta=NaN,
        converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous EOS at specified molar density. Inputs are SI,
except sigma_A (angstrom). Ares_J_mol is the residual Helmholtz energy
at the specified temperature and density. Zero density is supported.
Negative calculated pressures are permitted for fixed-density states.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("density must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    p = _prepare(model, T, xx)
    eta = rho * AVOGADRO * ANGSTROM3 * p.c3
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the supported packing-fraction domain"))
    q = _peta(p, eta)
    energy = R * T * q.a
    ok = all(isfinite, (q.P, q.Z, energy))
    return (
        P_Pa=q.P, Z=q.Z, Ares_J_mol=energy,
        converged=ok, eta=eta,
        message=ok ? "ok" : "nonfinite EOS result"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous EOS for phase = "stable", "vapor", or "liquid".
Vapor/liquid select the lowest/highest mechanically stable density.
Stable selects the lowest Gibbs energy among homogeneous roots.

Sres_J_mol_K is the fixed-density residual entropy, matching the supplied
public reference table. Sres_TP_J_mol_K uses the ideal gas at the same
temperature and pressure instead. Fugacity coefficients are returned
as lnphi to avoid exponential overflow.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    p = _prepare(model, T, xx)
    cuts = _curve_cuts(p)
    roots = _roots(p, P, cuts)
    isempty(roots) &&
        return _failed_state(length(xx), "no converged mechanically stable density root")
    if ph == "vapor"
        q = roots[1]
    elseif ph == "liquid"
        q = roots[end]
    else
        q = roots[argmin([_gibbs_reduced(v) for v in roots])]
    end

    rho_A3 = q.eta / p.c3
    aT = _ares(model, Jet(T, 1.0, 0.0), rho_A3, xx).d
    lnphi = _lnphi(p, q)
    A = R * T * q.a
    H = R * T * (-T * aT + q.Z - 1.0)
    S = R * (-T * aT - q.a)
    STP = S + R * log(q.Z)
    G = R * T * _gibbs_reduced(q)
    massdensity = q.rho * sum(xx .* masses) / 1000.0
    ok = all(isfinite, (q.rho, q.Z, A, H, S, STP, G, massdensity)) &&
         all(isfinite, lnphi)
    return (
        rho_mol_m3=q.rho, rho_mass_kg_m3=massdensity,
        Z=q.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
        Sres_TP_J_mol_K=STP, Gres_J_mol=G, lnphi=lnphi,
        P_Pa=q.P, eta=q.eta, converged=ok,
        message=ok ? "ok" : "nonfinite thermodynamic property"
    )
end

function _sat_point(p, cuts, logpressure)
    P = exp(logpressure)
    isfinite(P) && P > 0.0 || return nothing
    roots = _roots(p, P, cuts)
    length(roots) >= 2 || return nothing
    liquid, vapor = roots[end], roots[1]
    log(liquid.eta / vapor.eta) > 1.0e-7 || return nothing
    residual = _gibbs_reduced(liquid) - _gibbs_reduced(vapor)
    isfinite(residual) || return nothing
    return (
        P=P, lp=logpressure, lr=liquid, vr=vapor, f=residual
    )
end

# Pure-fluid saturation is also used to initialize binary calculations.
function _saturation(p, cuts)
    length(cuts) >= 4 || return nothing
    stationary_pressures = [
        _peta(p, eta).P for eta in cuts[2:(end - 1)]
    ]
    all(isfinite, stationary_pressures) || return nothing
    upper = maximum(stationary_pressures)
    lower = max(0.0, minimum(stationary_pressures))
    upper > lower && upper > 0.0 || return nothing
    high = upper * (1.0 - 1.0e-9)
    low = lower > 0.0 ?
          lower + (upper - lower) * 1.0e-9 :
          upper * exp(-80.0)
    high > low && low > 0.0 || return nothing

    previous = nothing
    for lp in range(log(low), log(high), length=80)
        point = _sat_point(p, cuts, Float64(lp))
        if point === nothing
            previous = nothing
            continue
        end
        abs(point.f) < 2.0e-9 && return point
        if previous !== nothing && signbit(previous.f) != signbit(point.f)
            a, b = previous.lp, point.lp
            fa = previous.f
            best = point
            for iteration in 1:85
                c = 0.5 * (a + b)
                trial = _sat_point(p, cuts, c)
                trial === nothing && return nothing
                best = trial
                abs(trial.f) < 2.0e-9 && return trial
                if signbit(trial.f) == signbit(fa)
                    a, fa = c, trial.f
                else
                    b = c
                end
                b - a < 2.0e-12 && break
            end
            abs(best.f) < 2.0e-7 && return best
            return nothing
        end
        previous = point
    end
    return nothing
end

function _pure_model(model, i)
    return Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]],
        zeros(1, 1)
    )
end

# Return both fractions independently to retain trace components when
# subtraction from one would lose them.
function _vapor_fractions(q)
    if q >= 0.0
        u = exp(-q)
        den = 1.0 + u
        y = [1.0 / den, u / den]
        logy = [-log1p(u), -q - log1p(u)]
    else
        u = exp(q)
        den = 1.0 + u
        y = [u / den, 1.0 / den]
        logy = [q - log1p(u), -log1p(u)]
    end
    return y, logy
end

function _bubble_eval(liquidprep, liquidcuts, lp, q)
    all(isfinite, (lp, q)) || return nothing
    -650.0 < lp < 650.0 || return nothing
    abs(q) < 740.0 || return nothing
    P = exp(lp)
    liquidroots = _roots(liquidprep, P, liquidcuts)
    isempty(liquidroots) && return nothing
    liquid = liquidroots[end]
    y, logy = _vapor_fractions(q)
    vaporprep = _prepare(liquidprep.model, liquidprep.T, y)
    vaporcuts = _curve_cuts(vaporprep)
    vaporroots = _roots(vaporprep, P, vaporcuts)
    isempty(vaporroots) && return nothing
    vapor = vaporroots[1]
    lnphil = _lnphi(liquidprep, liquid)
    lnphiv = _lnphi(vaporprep, vapor)
    residual = (
        log(liquidprep.x[1]) + lnphil[1] - logy[1] - lnphiv[1],
        log(liquidprep.x[2]) + lnphil[2] - logy[2] - lnphiv[2]
    )
    all(isfinite, residual) || return nothing
    return (
        P=P, lp=lp, q=q, y=y, lr=liquid, vr=vapor,
        residual=residual
    )
end

_resnorm(e) = max(abs(e.residual[1]), abs(e.residual[2]))

# Packing fraction, rather than cross-phase molar density, is used:
# a polymer-rich liquid can have a lower molecular number density
# than its solvent-rich vapor.
_separated(e) = log(e.lr.eta / e.vr.eta) > 1.0e-7

function _jacobian_column(f, lp, q, e, column)
    h = 1.0e-4
    if column == 1
        plus = f(lp + h, q)
        minus = f(lp - h, q)
    else
        plus = f(lp, q + h)
        minus = f(lp, q - h)
    end
    if plus !== nothing && minus !== nothing
        return (
            (plus.residual[1] - minus.residual[1]) / (2.0 * h),
            (plus.residual[2] - minus.residual[2]) / (2.0 * h)
        )
    elseif plus !== nothing
        return (
            (plus.residual[1] - e.residual[1]) / h,
            (plus.residual[2] - e.residual[2]) / h
        )
    elseif minus !== nothing
        return (
            (e.residual[1] - minus.residual[1]) / h,
            (e.residual[2] - minus.residual[2]) / h
        )
    end
    return nothing
end

function _bubble_newton(f, initial)
    e = initial
    for iteration in 1:50
        norm0 = _resnorm(e)
        if norm0 < 1.0e-8 && _separated(e)
            return e
        end
        col1 = _jacobian_column(f, e.lp, e.q, e, 1)
        col2 = _jacobian_column(f, e.lp, e.q, e, 2)
        (col1 === nothing || col2 === nothing) && return nothing
        a, c = col1
        b, d = col2
        determinant = a * d - b * c
        scale = max(abs(a), abs(b), abs(c), abs(d), 1.0e-12)
        isfinite(determinant) &&
            abs(determinant) > 1.0e-12 * scale^2 || return nothing
        r1, r2 = e.residual
        stepP = (-d * r1 + b * r2) / determinant
        stepq = (c * r1 - a * r2) / determinant
        all(isfinite, (stepP, stepq)) || return nothing
        limiter = max(1.0, abs(stepP) / 2.0, abs(stepq) / 3.0)
        stepP /= limiter
        stepq /= limiter

        accepted = false
        damping = 1.0
        for attempt in 1:14
            trial = f(e.lp + damping * stepP, e.q + damping * stepq)
            if trial !== nothing && _separated(trial) &&
               _resnorm(trial) < norm0 * (1.0 - 1.0e-4 * damping)
                e = trial
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return _resnorm(e) < 1.0e-8 && _separated(e) ? e : nothing
end

function _failed_bubble(message; residual=Inf)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, fugacity_log_residual=residual,
        message=message
    )
end

function _bubble_result(e)
    y = e.y ./ sum(e.y)
    return (
        P_Pa=e.P, y_vapor=y,
        rho_liquid_mol_m3=e.lr.rho,
        rho_vapor_mol_m3=e.vr.rho,
        eta_liquid=e.lr.eta, eta_vapor=e.vr.eta,
        converged=true, fugacity_log_residual=_resnorm(e),
        message="ok"
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. Pure liquid-composition endpoints use pure saturation.
A successful result requires distinct liquid/vapor packing fractions.
No coexistence solution or numerical failure returns converged=false.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _positive(T_K, "temperature")
    xx, model = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires two component entries"))
    _masses(molar_mass_g_mol, 2)

    if xx[1] == 0.0 || xx[2] == 0.0
        i = xx[1] == 0.0 ? 2 : 1
        pureprep = _prepare(_pure_model(model, i), T, [1.0])
        sat = _saturation(pureprep, _curve_cuts(pureprep))
        sat === nothing &&
            return _failed_bubble("no converged pure-endpoint saturation state")
        return (
            P_Pa=sat.P, y_vapor=copy(xx),
            rho_liquid_mol_m3=sat.lr.rho,
            rho_vapor_mol_m3=sat.vr.rho,
            eta_liquid=sat.lr.eta, eta_vapor=sat.vr.eta,
            converged=true, fugacity_log_residual=abs(sat.f),
            message="ok"
        )
    end

    liquidprep = _prepare(model, T, xx)
    liquidcuts = _curve_cuts(liquidprep)
    pscale = R * T / (liquidprep.c3 * AVOGADRO * ANGSTROM3)
    isfinite(pscale) && pscale > 0.0 ||
        return _failed_bubble("invalid characteristic pressure")

    logpressures = [
        log(pscale) + shift for shift in
        (-65.0, -45.0, -30.0, -20.0, -14.0, -10.0, -7.0,
         -5.0, -3.0, -1.5, -0.5, 1.0)
    ]
    qx = log(xx[1]) - log(xx[2])
    qseeds = [qx - 7.0, qx - 3.0, qx, qx + 3.0, qx + 7.0, 0.0]

    # Pure saturation provides useful initial estimates when available;
    # it is not required for either component to be subcritical.
    psat = fill(NaN, 2)
    for i in 1:2
        pureprep = _prepare(_pure_model(model, i), T, [1.0])
        sat = _saturation(pureprep, _curve_cuts(pureprep))
        if sat !== nothing
            psat[i] = sat.P
            append!(logpressures, [
                log(sat.P) - 1.0, log(sat.P), log(sat.P) + 1.0
            ])
        end
    end
    if all(isfinite, psat)
        estimate = sum(xx .* psat)
        append!(logpressures, [
            log(estimate) - 0.7, log(estimate), log(estimate) + 0.7
        ])
        push!(qseeds, qx + log(psat[1]) - log(psat[2]))
    end

    for eta in liquidcuts[2:(end - 1)]
        pressure = _peta(liquidprep, eta).P
        if isfinite(pressure) && pressure > 0.0
            append!(logpressures, [
                log(pressure) - 1.0, log(pressure) - 0.1,
                log(pressure) + 0.1, log(pressure) + 1.0
            ])
        end
    end

    logpressures = _distinct_sorted(
        [v for v in logpressures if -640.0 < v < 640.0];
        atol=1.0e-5
    )
    qseeds = _distinct_sorted(
        [clamp(v, -700.0, 700.0) for v in qseeds];
        atol=1.0e-8
    )

    f = (lp, q) -> _bubble_eval(liquidprep, liquidcuts, lp, q)
    candidates = NamedTuple[]
    for lp in logpressures, q in qseeds
        trial = f(lp, q)
        trial === nothing && continue
        _separated(trial) || continue
        if _resnorm(trial) < 1.0e-8
            return _bubble_result(trial)
        end
        push!(candidates, trial)
    end
    isempty(candidates) &&
        return _failed_bubble("no distinct-phase initial state found")
    sort!(candidates, by=_resnorm)
    bestnorm = _resnorm(candidates[1])

    # Try independently selected initial states. Avoid repeatedly
    # starting from nearly identical pressure/composition coordinates.
    selected = NamedTuple[]
    for candidate in candidates
        duplicate = any(
            e -> abs(e.lp - candidate.lp) < 0.15 &&
                 abs(e.q - candidate.q) < 0.4,
            selected
        )
        duplicate && continue
        push!(selected, candidate)
        length(selected) >= 36 && break
    end

    for initial in selected
        solution = _bubble_newton(f, initial)
        solution === nothing && continue
        # Re-evaluate the final coordinates before reporting success.
        checked = f(solution.lp, solution.q)
        if checked !== nothing && _separated(checked) &&
           _resnorm(checked) < 2.0e-8
            return _bubble_result(checked)
        end
    end
    return _failed_bubble(
        "bubble iteration did not establish nontrivial fugacity equality";
        residual=bestnorm
    )
end

end