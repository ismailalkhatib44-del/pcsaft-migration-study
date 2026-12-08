module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-9

# Full precision coefficients from the supplied Gross Fortran PERTPAR.
# Rows correspond to polynomial powers 0:6.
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
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675)
)

# A univariate second-order forward jet. The third field is the actual
# second derivative, rather than the quadratic Taylor coefficient.
# Directional evaluations of the same Helmholtz expression supply density,
# temperature, and unconstrained composition derivatives.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    q = inv(a.v)
    return Jet(q, -a.d * q^2, 2.0 * a.d^2 * q^3 - a.dd * q^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    return Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2
    )
end

function Base.exp(a::Jet)
    q = exp(a.v)
    return Jet(q, q * a.d, q * (a.dd + a.d^2))
end

Base.log(a::Jet) = Jet(
    log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2
)

function Base.log1p(a::Jet)
    q = 1.0 + a.v
    return Jet(log1p(a.v), a.d / q, a.dd / q - (a.d / q)^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    q = Float64(v)
    (isfinite(q) && q > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return q
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("parameter vectors must have equal lengths"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("energy parameters must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; rtol=1.0e-12, atol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            q = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = q
            kk[j, i] = q
        end
    end
    sig3 = [(0.5 * (ss[i] + ss[j]))^3 for i in 1:n, j in 1:n]
    epsij = [(1.0 - kk[i, j]) * sqrt(ee[i]) * sqrt(ee[j])
             for i in 1:n, j in 1:n]
    all(isfinite, sig3) && all(isfinite, epsij) ||
        throw(ArgumentError("parameter magnitudes overflow the combining rules"))
    return Model(mm, ss, ee, kk, sig3, epsij)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n ||
        throw(ArgumentError("composition and parameter dimensions differ"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ sx
end

function _masses(mass, n)
    q = _vector(mass, "molar_mass_g_mol")
    length(q) == n ||
        throw(ArgumentError("molar mass and parameter dimensions differ"))
    all(v -> v > 0.0, q) ||
        throw(ArgumentError("molar masses must be positive"))
    return q
end

# No composition normalization occurs here: A.33 requires independent
# partial derivatives with respect to the mole-fraction coordinates.
function _thermal(T, x, model::Model)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    moments = ntuple(
        k -> (pi / 6.0) *
             sum(x[i] * model.m[i] * d[i]^(k - 1) for i in 1:n), 4
    )
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = ntuple(k -> AP[k][1] + f1 * AP[k][2] + f2 * AP[k][3], 7)
    b = ntuple(k -> BP[k][1] + f1 * BP[k][2] + f2 * BP[k][3], 7)
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        energy = model.epsilonij[i, j] / T
        s1 += weight * energy
        s2 += weight * energy^2
    end
    return (d=d, c=moments, mbar=mbar, a=a, b=b, s1=s1, s2=s2,
            x=x, model=model)
end

function _polynomial(coeff, eta)
    q = coeff[7]
    for k in 6:-1:1
        q = q * eta + coeff[k]
    end
    return q
end

# Dimensionless residual molar Helmholtz energy.
# Moment ratios remove the removable zero-density singularities in A.6.
function _helmholtz(eta, cache)
    c0, c1, c2, c3 = cache.c
    q = 1.0 - eta
    r12 = c1 * c2 / (c0 * c3)
    r222 = c2^3 / (c0 * c3^2)
    ahs = 3.0 * r12 * eta / q +
          r222 * eta / q^2 +
          (r222 - 1.0) * log1p(-eta)
    ahc = cache.mbar * ahs
    rho_number = eta / c3
    z2 = rho_number * c2
    for i in eachindex(cache.x)
        h = cache.d[i] / 2.0
        gminus1 = eta / q + 3.0 * h * z2 / q^2 +
                  2.0 * (h * z2)^2 / q^3
        ahc -= cache.x[i] * (cache.model.m[i] - 1.0) * log1p(gminus1)
    end
    integral1 = _polynomial(cache.a, eta)
    integral2 = _polynomial(cache.b, eta)
    # A.11 includes the inverse, as corrected in the supplied source.
    C1 = 1.0 / (
        1.0 + cache.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - cache.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2
    )
    adisp = -2.0 * pi * rho_number * integral1 * cache.s1 -
            pi * rho_number * cache.mbar * C1 * integral2 * cache.s2
    return ahc + adisp
end

function _pressure_eta(T::Float64, eta::Float64, cache)
    a = _helmholtz(Jet(eta, 1.0, 0.0), cache)
    Z = 1.0 + eta * a.d
    rho = eta / (NUMBER_FACTOR * cache.c[4])
    scale = R * T / (NUMBER_FACTOR * cache.c[4])
    P = rho * R * T * Z
    derivative = scale * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    return (P=P, Z=Z, a=a.v, rho=rho, dp=derivative)
end

function _composition_gradient(T, rho_number, x, model)
    n = length(x)
    grad = Vector{Float64}(undef, n)
    for k in 1:n
        xx = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        cache = _thermal(T, xx, model)
        grad[k] = _helmholtz(rho_number * cache.c[4], cache).d
    end
    return grad
end

function _chemical_eta(T, eta, cache)
    state = _pressure_eta(T, eta, cache)
    grad = _composition_gradient(
        T, eta / cache.c[4], cache.x, cache.model
    )
    weighted = sum(cache.x[i] * grad[i] for i in eachindex(grad))
    mu = [state.a + state.Z - 1.0 + grad[i] - weighted
          for i in eachindex(grad)]
    return (P=state.P, Z=state.Z, a=state.a, rho=state.rho,
            dp=state.dp, mu=mu)
end

function _properties(T, eta, cache, masses)
    q = _chemical_eta(T, eta, cache)
    q.Z > 0.0 ||
        throw(ConvergenceError("selected state has nonpositive compressibility"))
    rho_number = eta / cache.c[4]
    ct = _thermal(Jet(T, 1.0, 0.0), cache.x, cache.model)
    at = _helmholtz(rho_number * ct.c[4], ct).d
    logZ = log(q.Z)
    lnphi = q.mu .- logZ
    ares = R * T * q.a
    hres = R * T * (-T * at + q.Z - 1.0)
    # The supplied public reference reports entropy relative to the ideal
    # gas at the same T and density. Also expose the T,P convention, A.48.
    sres_tv = R * (-T * at - q.a)
    sres_tp = sres_tv + R * logZ
    gres = R * T * (q.a + q.Z - 1.0 - logZ)
    finite = all(isfinite, (q.rho, q.Z, ares, hres, sres_tv, sres_tp, gres)) &&
             all(isfinite, lnphi)
    finite || throw(ConvergenceError("nonfinite thermodynamic result"))
    mass_density = q.rho * sum(cache.x .* masses) / 1000.0
    return (
        rho_mol_m3=q.rho,
        rho_kg_m3=mass_density,
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres_tv,
        Sres_TP_J_mol_K=sres_tp,
        Gres_J_mol=gres,
        lnphi=lnphi,
        eta=eta,
        mechanically_stable=q.dp > 0.0,
        converged=true
    )
end

function _bisect_zero(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ConvergenceError("unbracketed scalar root"))
    for _ in 1:90
        mid = (left + right) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite scalar residual"))
        if fm == 0.0 || right - left <= 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return (left + right) / 2.0
end

# Locate spinodals first, so that a subsequent pressure solve is bracketed
# on a mechanically stable monotone interval. The logarithmic portion
# resolves dilute-gas extrema; the linear portion covers liquid densities.
function _branches(T, cache)
    grid = vcat(
        [0.0],
        collect(10.0 .^ range(-14.0, log10(0.02); length=180)),
        collect(range(0.02, ETA_MAX; length=1200))
    )
    sort!(grid)
    unique!(grid)
    turning = Float64[]
    prev = grid[1]
    dp_prev = _pressure_eta(T, prev, cache).dp
    for eta in grid[2:end]
        dp = _pressure_eta(T, eta, cache).dp
        isfinite(dp) ||
            throw(ConvergenceError("nonfinite pressure derivative during root search"))
        if dp == 0.0
            push!(turning, eta)
        elseif dp_prev != 0.0 && signbit(dp) != signbit(dp_prev)
            root = _bisect_zero(
                e -> _pressure_eta(T, e, cache).dp, prev, eta
            )
            if isempty(turning) || abs(root - turning[end]) > 1.0e-12
                push!(turning, root)
            end
        end
        prev = eta
        dp_prev = dp
    end
    bounds = sort!(unique!(vcat([0.0], turning, [ETA_MAX])))
    branches = Tuple{Float64, Float64}[]
    for k in 1:(length(bounds) - 1)
        lo, hi = bounds[k], bounds[k + 1]
        if hi > lo && _pressure_eta(T, (lo + hi) / 2.0, cache).dp > 0.0
            push!(branches, (lo, hi))
        end
    end
    return branches
end

function _root_on_branch(T, P, cache, branch)
    lo, hi = branch
    flo = _pressure_eta(T, lo, cache).P - P
    fhi = _pressure_eta(T, hi, cache).P - P
    tol = 1.0e-10 * P + 1.0e-7
    (flo > tol || fhi < -tol) && return nothing
    if lo > 0.0 && abs(flo) <= tol
        return lo
    end
    abs(fhi) <= tol && return hi
    scale = R * T / (NUMBER_FACTOR * cache.c[4])
    eta = clamp(P / scale, lo, hi)
    if !(lo < eta < hi)
        eta = (lo + hi) / 2.0
    end
    best = eta
    besterr = Inf
    for _ in 1:150
        q = _pressure_eta(T, eta, cache)
        f = q.P - P
        if abs(f) < besterr
            best, besterr = eta, abs(f)
        end
        if abs(f) <= tol
            return eta
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = eta - f / q.dp
        if !(isfinite(candidate) && lo < candidate < hi &&
             abs(candidate - eta) < 0.8 * (hi - lo))
            candidate = (lo + hi) / 2.0
        end
        if candidate == eta || candidate == lo || candidate == hi
            break
        end
        eta = candidate
    end
    return besterr <= max(2.0e-6, 2.0e-9 * P) ? best : nothing
end

function _roots(T, P, cache, branches=_branches(T, cache))
    roots = Float64[]
    for branch in branches
        eta = _root_on_branch(T, P, cache, branch)
        if eta !== nothing && eta > 0.0
            q = _pressure_eta(T, eta, cache)
            if q.dp > 0.0 && q.Z > 0.0 &&
               abs(q.P - P) <= max(3.0e-6, 3.0e-9 * P)
                if isempty(roots) || abs(eta - roots[end]) > 1.0e-11
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _gibbs_reduced(T, eta, cache)
    q = _pressure_eta(T, eta, cache)
    q.Z > 0.0 || return Inf
    return q.a + q.Z - 1.0 - log(q.Z)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. Zero density
returns the ideal-gas limit. Negative EOS pressures are permitted for
specified-density states; `mechanically_stable` reports the local slope.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    cache = _thermal(T, xx, model)
    eta = rho * NUMBER_FACTOR * cache.c[4]
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction is outside the physical search domain"))
    q = _pressure_eta(T, eta, cache)
    all(isfinite, (q.P, q.Z, q.a, q.dp)) ||
        throw(ConvergenceError("nonfinite fixed-density result"))
    return (
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=R * T * q.a,
        eta=eta,
        mechanically_stable=q.dp > 0.0,
        converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the root with minimum molar Gibbs energy at the supplied
composition. This is not a global mixture phase-stability calculation.

`Sres_J_mol_K` follows the supplied public table's same-temperature,
same-density ideal-gas reference. `Sres_TP_J_mol_K` is the same-pressure
ideal-gas reference of paper equation A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    masses = _masses(molar_mass_g_mol, length(model.m))
    cache = _thermal(T, xx, model)
    roots = _roots(T, P, cache)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        roots[argmin([_gibbs_reduced(T, e, cache) for e in roots])]
    end
    return _properties(T, eta, cache, masses)
end

function _pure_model(model, i)
    return _model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
                  zeros(1, 1))
end

# Pure saturation is a scalar equality-of-Gibbs-energy calculation between
# the outer mechanically stable branches. It also supplies binary seeds.
function _pure_saturation(T, model)
    cache = _thermal(T, [1.0], model)
    branches = _branches(T, cache)
    length(branches) >= 2 || return nothing
    vapor = first(branches)
    liquid = last(branches)
    lower = max(_pressure_eta(T, vapor[1], cache).P,
                _pressure_eta(T, liquid[1], cache).P, 0.0)
    upper = min(_pressure_eta(T, vapor[2], cache).P,
                _pressure_eta(T, liquid[2], cache).P)
    upper > lower && upper > 0.0 || return nothing
    width = upper - lower
    lower = lower > 0.0 ?
        lower + 1.0e-9 * width : max(1.0e-7, 1.0e-14 * upper)
    upper -= 1.0e-9 * width
    upper > lower || return nothing

    function residual(logp)
        p = exp(logp)
        ev = _root_on_branch(T, p, cache, vapor)
        el = _root_on_branch(T, p, cache, liquid)
        (ev === nothing || el === nothing || ev <= 0.0) && return nothing
        qv = _pressure_eta(T, ev, cache)
        ql = _pressure_eta(T, el, cache)
        (qv.Z > 0.0 && ql.Z > 0.0) || return nothing
        f = _gibbs_reduced(T, el, cache) - _gibbs_reduced(T, ev, cache)
        isfinite(f) || return nothing
        return (f=f, P=p, el=el, ev=ev,
                rhol=ql.rho, rhov=qv.rho)
    end

    previous = nothing
    bracket = nothing
    for lp in range(log(lower), log(upper); length=90)
        q = residual(lp)
        q === nothing && continue
        if abs(q.f) <= 1.0e-10
            return q
        end
        if previous !== nothing && signbit(previous[2].f) != signbit(q.f)
            bracket = (previous[1], lp, previous[2].f)
            break
        end
        previous = (lp, q)
    end
    bracket === nothing && return nothing
    lo, hi, flo = bracket
    best = nothing
    for _ in 1:90
        mid = (lo + hi) / 2.0
        q = residual(mid)
        q === nothing && return nothing
        best = q
        if abs(q.f) <= 1.0e-10
            return q
        end
        if signbit(q.f) == signbit(flo)
            lo, flo = mid, q.f
        else
            hi = mid
        end
        hi - lo <= 1.0e-12 && break
    end
    return best !== nothing && abs(best.f) < 2.0e-7 ? best : nothing
end

# Evaluate both fractions explicitly to retain trace amounts when the
# first fraction rounds to one in Float64.
function _binary_fractions(u)
    if u >= 0.0
        e = exp(-u)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(u)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

_logit(y) = log(y) - log1p(-y)

function _bubble_residual(T, x, model, cl, u)
    all(isfinite, u) || return nothing
    (-46.0 < u[1] < log(ETA_MAX) &&
     -46.0 < u[2] < log(ETA_MAX) &&
     abs(u[3]) < 700.0) || return nothing
    el, ev = exp(u[1]), exp(u[2])
    y = _binary_fractions(u[3])
    cv = _thermal(T, y, model)
    rhol = el / (NUMBER_FACTOR * cl.c[4])
    rhov = ev / (NUMBER_FACTOR * cv.c[4])
    rhol > rhov * 1.00001 || return nothing
    l = _chemical_eta(T, el, cl)
    v = _chemical_eta(T, ev, cv)
    ratio = rhov / rhol
    logr = log(rhol / rhov)
    f = [
        logr + log(x[1]) - log(y[1]) + l.mu[1] - v.mu[1],
        logr + log(x[2]) - log(y[2]) + l.mu[2] - v.mu[2],
        (l.Z - ratio * v.Z) / (1.0 + ratio)
    ]
    all(isfinite, f) || return nothing
    return (f=f, l=l, v=v, y=y, el=el, ev=ev)
end

function _accept_bubble(T, x, model, cl, q)
    P = (q.l.P + q.v.P) / 2.0
    (isfinite(P) && P > 0.0 &&
     q.l.dp > 0.0 && q.v.dp > 0.0 &&
     q.l.rho > 1.001 * q.v.rho) || return nothing
    abs(q.l.P - q.v.P) <= max(1.0e-3, 2.0e-7 * P) || return nothing
    cv = _thermal(T, q.y, model)
    rl = _roots(T, P, cl)
    rv = _roots(T, P, cv)
    (isempty(rl) || isempty(rv)) && return nothing
    el, ev = last(rl), first(rv)
    abs(el - q.el) <= 2.0e-5 * max(el, 1.0e-12) || return nothing
    abs(ev - q.ev) <= 2.0e-5 * max(ev, 1.0e-12) || return nothing
    l = _chemical_eta(T, el, cl)
    v = _chemical_eta(T, ev, cv)
    (l.Z > 0.0 && v.Z > 0.0 && l.rho > 1.001 * v.rho) || return nothing
    mismatch = [
        log(x[i]) + l.mu[i] - log(l.Z) -
        log(q.y[i]) - v.mu[i] + log(v.Z) for i in 1:2
    ]
    maximum(abs.(mismatch)) <= 2.0e-7 || return nothing
    return (
        P_Pa=P,
        y_vapor=q.y ./ sum(q.y),
        rho_liquid_mol_m3=l.rho,
        rho_vapor_mol_m3=v.rho,
        fugacity_log_residual=maximum(abs.(mismatch)),
        pressure_residual_Pa=abs(l.P - v.P),
        converged=true
    )
end

# Damped Newton with bounded log-density steps, backtracking, and
# Levenberg regularization for nearly singular Jacobians.
function _bubble_newton(T, x, model, cl, initial)
    u = copy(initial)
    for _ in 1:100
        q = _bubble_residual(T, x, model, cl, u)
        q === nothing && return nothing
        if maximum(abs.(q.f)) < 3.0e-10
            return _accept_bubble(T, x, model, cl, q)
        end
        J = Matrix{Float64}(undef, 3, 3)
        h = 2.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            qp = _bubble_residual(T, x, model, cl, up)
            qm = _bubble_residual(T, x, model, cl, um)
            if qp !== nothing && qm !== nothing
                J[:, j] = (qp.f - qm.f) / (2.0 * h)
            elseif qp !== nothing
                J[:, j] = (qp.f - q.f) / h
            elseif qm !== nothing
                J[:, j] = (q.f - qm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        merit = sum(abs2, q.f)
        accepted = false
        for regularization in (0.0, 1.0e-7, 1.0e-4, 1.0e-2, 1.0)
            step = try
                if regularization == 0.0
                    -(J \ q.f)
                else
                    -((transpose(J) * J + regularization * I) \
                      (transpose(J) * q.f))
                end
            catch err
                if err isa SingularException || err isa PosDefException ||
                   err isa LAPACKException
                    fill(NaN, 3)
                else
                    rethrow()
                end
            end
            all(isfinite, step) || continue
            stepmax = maximum(abs.(step))
            if stepmax > 2.5
                step *= 2.5 / stepmax
            end
            alpha = 1.0
            for _ in 1:22
                candidate = u + alpha * step
                qc = _bubble_residual(T, x, model, cl, candidate)
                if qc !== nothing &&
                   (sum(abs2, qc.f) < merit * (1.0 - 1.0e-4 * alpha) ||
                    maximum(abs.(qc.f)) < 3.0e-10)
                    u = candidate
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

function _bubble_failure(x, message)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary vapor-liquid bubble point from equality of
pressure and both component fugacities. Pure-component inputs and binary
endpoints are also supported. A numerical failure returns converged=false.

Successful binary results have distinct liquid and vapor densities,
positive isothermal pressure slopes, and verified outer density branches.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)
    active = findall(v -> v > 0.0, x)
    if length(active) == 1
        sat = _pure_saturation(T, _pure_model(model, only(active)))
        sat === nothing &&
            return _bubble_failure(x, "no resolved pure-fluid coexistence at this temperature")
        return (
            P_Pa=sat.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhol,
            rho_vapor_mol_m3=sat.rhov,
            fugacity_log_residual=abs(sat.f),
            converged=true
        )
    end

    cl = _thermal(T, x, model)
    liquid_branches = _branches(T, cl)
    estimates = Vector{Float64}(undef, 2)
    for i in 1:2
        pure = _pure_model(model, i)
        sat = _pure_saturation(T, pure)
        if sat === nothing
            cp = _thermal(T, [1.0], pure)
            estimates[i] = 0.03 * R * T / (NUMBER_FACTOR * cp.c[4])
        else
            estimates[i] = sat.P
        end
    end
    P0 = sum(x .* estimates)
    y0 = clamp(x[1] * estimates[1] / P0, 1.0e-12, 1.0 - 1.0e-12)
    u0 = _logit(y0)
    liquid_roots = _roots(T, P0, cl, liquid_branches)
    el0 = isempty(liquid_roots) ? 0.4 : last(liquid_roots)
    el0 < 0.1 && (el0 = 0.4)
    el0 = clamp(el0, 0.08, 0.65)

    # Each seed is parameter-derived. No compound names, reference-case
    # identifiers, or tabulated answer values are used.
    seeds = Vector{Vector{Float64}}()
    function addseed(el, uy, factor)
        y = _binary_fractions(uy)
        cv = _thermal(T, y, model)
        ev = P0 / (R * T) * NUMBER_FACTOR * cv.c[4] * factor
        ev = min(ev, 0.15, 0.25 * el * cv.c[4] / cl.c[4])
        ev = max(ev, 1.0e-16)
        push!(seeds, [log(el), log(ev), uy])
    end
    addseed(el0, u0, 1.0)
    addseed(el0, u0, 0.1)
    addseed(el0, u0, 3.0)
    for uy in (u0, u0 + 2.0, u0 - 2.0, _logit(0.05),
               _logit(0.95), 0.0)
        for el in (0.32, 0.48), factor in (1.0, 0.1, 3.0)
            addseed(el, uy, factor)
        end
    end
    for initial in seeds
        result = _bubble_newton(T, x, model, cl, initial)
        result !== nothing && return result
    end
    return _bubble_failure(
        x,
        "no verified distinct vapor-liquid bubble point converged; " *
        "the temperature may be outside the coexistence region"
    )
end

end