module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const PI = Float64(pi)
const NUMBER_TO_MOLAR = 1.0e30 / NA
const ETA_MAX = PI / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-9)

# Rows correspond to powers eta^0 through eta^6.
# The second-order constants retain the multipliers in Gross's source.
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

# Four first derivatives: molecular density, temperature, x1, x2.
# h is only the second derivative with respect to molecular density.
# Composition derivatives are independent, unconstrained derivatives.
struct DJet <: Number
    v::Float64
    g::NTuple{4,Float64}
    h::Float64
end

DJet(v::Real) = DJet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)

function _seed(v::Real, index::Int)
    return DJet(Float64(v), ntuple(i -> i == index ? 1.0 : 0.0, 4), 0.0)
end

Base.zero(::Type{DJet}) = DJet(0.0)
Base.zero(::DJet) = DJet(0.0)
Base.one(::Type{DJet}) = DJet(1.0)
Base.one(::DJet) = DJet(1.0)

function Base.:+(a::DJet, b::DJet)
    return DJet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4), a.h + b.h)
end
Base.:+(a::DJet, b::Real) = a + DJet(b)
Base.:+(a::Real, b::DJet) = DJet(a) + b

Base.:-(a::DJet) = DJet(-a.v, ntuple(i -> -a.g[i], 4), -a.h)
Base.:-(a::DJet, b::DJet) = a + (-b)
Base.:-(a::DJet, b::Real) = a - DJet(b)
Base.:-(a::Real, b::DJet) = DJet(a) - b

function Base.:*(a::DJet, b::DJet)
    return DJet(
        a.v * b.v,
        ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4),
        a.h * b.v + 2.0 * a.g[1] * b.g[1] + a.v * b.h,
    )
end

function Base.:*(a::DJet, b::Real)
    c = Float64(b)
    return DJet(a.v * c, ntuple(i -> a.g[i] * c, 4), a.h * c)
end
Base.:*(a::Real, b::DJet) = b * a

function _chain(a::DJet, value::Float64, first::Float64, second::Float64)
    return DJet(
        value,
        ntuple(i -> first * a.g[i], 4),
        first * a.h + second * a.g[1]^2,
    )
end

function Base.inv(a::DJet)
    v = inv(a.v)
    return _chain(a, v, -v^2, 2.0 * v^3)
end

Base.:/(a::DJet, b::DJet) = a * inv(b)
Base.:/(a::DJet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::DJet) = a * inv(b)

function Base.:^(a::DJet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return _chain(
        a,
        a.v^n,
        Float64(n) * a.v^(n - 1),
        Float64(n * (n - 1)) * a.v^(n - 2),
    )
end

function Base.log(a::DJet)
    v = inv(a.v)
    return _chain(a, log(a.v), v, -v^2)
end

function Base.log1p(a::DJet)
    v = inv(1.0 + a.v)
    return _chain(a, log1p(a.v), v, -v^2)
end

function Base.exp(a::DJet)
    v = exp(a.v)
    return _chain(a, v, v, v)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _scalar(value, name; positive=false, nonnegative=false)
    value isa Real || throw(ArgumentError("$name must be a real scalar"))
    q = Float64(value)
    isfinite(q) || throw(ArgumentError("$name must be finite"))
    positive && q <= 0.0 &&
        throw(ArgumentError("$name must be positive"))
    nonnegative && q < 0.0 &&
        throw(ArgumentError("$name must be nonnegative"))
    return q
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64[]
    for item in value
        push!(result, _scalar(item, name))
    end
    return result
end

function _inputs(x, m, sigma, epsilon, kij; masses=nothing)
    mv = _vector(m, "m")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    xv = _vector(x, "x")
    length(sv) == n && length(ev) == n && length(xv) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all m values must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))
    all(v -> 0.0 <= v <= 1.0, xv) ||
        throw(ArgumentError("mole fractions must lie between zero and one"))
    total = sum(xv)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= total

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have one row and column per component"))
    kv = zeros(Float64, n, n)
    for i in 1:n, j in 1:n
        kv[i, j] = _scalar(kij[i, j], "kij")
    end
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            tolerance = 1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i]))
            abs(kv[i, j] - kv[j, i]) <= tolerance ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = average
            kv[j, i] = average
        end
    end

    mass = nothing
    if masses !== nothing
        mass = _vector(masses, "molar_mass_g_mol")
        length(mass) == n ||
            throw(ArgumentError("molar masses must match the component count"))
        all(v -> v > 0.0, mass) ||
            throw(ArgumentError("all molar masses must be positive"))
    end
    return Model(mv, sv, ev, kv), xv, mass
end

# This preparation routine works with either ordinary scalars or DJets.
# No normalization is performed here: derivatives in x must be independent.
function _prepare(T, x, model::Model)
    n = length(model.m)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]

    mbar = zero(x[1] * model.m[1])
    for i in 1:n
        mbar += x[i] * model.m[i]
    end

    c = ntuple(4) do k
        accumulator = zero(mbar)
        for i in 1:n
            accumulator += x[i] * model.m[i] * d[i]^(k - 1)
        end
        (PI / 6.0) * accumulator
    end

    factor1 = (mbar - 1.0) / mbar
    factor2 = factor1 * (mbar - 2.0) / mbar
    apar = [
        AP[k][1] + factor1 * AP[k][2] + factor2 * AP[k][3]
        for k in 1:7
    ]
    bpar = [
        BP[k][1] + factor1 * BP[k][2] + factor2 * BP[k][3]
        for k in 1:7
    ]

    order1 = zero(mbar / T)
    order2 = zero(mbar / T)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * model.sigma[i] + 0.5 * model.sigma[j]
        epsilonij = (1.0 - model.kij[i, j]) *
                    sqrt(model.epsilon[i]) * sqrt(model.epsilon[j])
        theta = epsilonij / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        order1 += weight * theta
        order2 += weight * theta^2
    end

    return (
        T=T, x=x, m=model.m, d=d, mbar=mbar, c=c,
        a=apar, b=bpar, order1=order1, order2=order2,
    )
end

function _prepared_ok(p)
    return isfinite(p.T) && p.T > 0.0 &&
           isfinite(p.mbar) && p.mbar > 0.0 &&
           all(v -> isfinite(v) && v > 0.0, p.c) &&
           all(isfinite, p.d) && all(isfinite, p.a) &&
           all(isfinite, p.b) &&
           isfinite(p.order1) && isfinite(p.order2)
end

# Reduced residual Helmholtz energy Ares/(N k T).
# Factoring zeta_n = rho*c_n removes zero-density divisions.
function _energy(rho, p)
    c0, c1, c2, c3 = p.c
    eta = rho * c3
    w = 1.0 - eta

    hs = (3.0 * c1 * c2 / c0) * rho / w +
         (c2^3 / (c0 * c3)) * rho / w^2 +
         (c2^3 / (c0 * c3^2) - 1.0) * log1p(-eta)

    hardchain = p.mbar * hs
    zeta2 = rho * c2
    for i in eachindex(p.m)
        contact = 0.5 * p.d[i] * zeta2 / w
        logg = -log1p(-eta) + log1p(3.0 * contact + 2.0 * contact^2)
        hardchain += p.x[i] * (1.0 - p.m[i]) * logg
    end

    I1 = p.a[7]
    I2 = p.b[7]
    for k in 6:-1:1
        I1 = I1 * eta + p.a[k]
        I2 = I2 * eta + p.b[k]
    end

    # Corrected equation A.11: the entire expression is inverted.
    C1 = inv(
        1.0 +
        p.mbar * (8.0 * eta - 2.0 * eta^2) / w^4 +
        (1.0 - p.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (w * (2.0 - eta))^2
    )

    dispersion = -2.0 * PI * rho * I1 * p.order1 -
                 PI * rho * p.mbar * C1 * I2 * p.order2
    return hardchain + dispersion
end

function _at_eta(p, eta::Float64)
    rho = eta / p.c[4]
    a = _energy(_seed(rho, 1), p)
    zres = rho * a.g[1]
    Z = 1.0 + zres
    stiffness = 1.0 + 2.0 * rho * a.g[1] + rho^2 * a.h
    molar = rho * NUMBER_TO_MOLAR
    pressure = R * p.T * molar * Z
    derivative = R * p.T * NUMBER_TO_MOLAR / p.c[4] * stiffness
    gres = Z > 0.0 ? a.v + zres - log1p(zres) : NaN
    return (
        eta=eta, rho_A3=rho, rho_mol_m3=molar,
        P_Pa=pressure, Z=Z, a=a.v,
        Ares_J_mol=R * p.T * a.v,
        stiffness=stiffness, dP_deta=derivative, gres=gres,
    )
end

function _finite_pressure(q)
    return all(isfinite, (
        q.eta, q.rho_A3, q.rho_mol_m3, q.P_Pa, q.Z,
        q.a, q.stiffness, q.dP_deta,
    ))
end

function _properties(T::Float64, rho::Float64, x, model::Model)
    p = _prepare(_seed(T, 2), [_seed(x[i], i + 2) for i in eachindex(x)], model)
    eta = rho * p.c[4].v
    0.0 < eta < ETA_MAX || return nothing
    a = _energy(_seed(rho, 1), p)
    isfinite(a.v) && all(isfinite, a.g) && isfinite(a.h) || return nothing

    zres = rho * a.g[1]
    Z = 1.0 + zres
    Z > 0.0 && isfinite(Z) || return nothing
    logZ = log1p(zres)

    weighted = 0.0
    for i in eachindex(x)
        weighted += x[i] * a.g[i + 2]
    end
    lnphi = [
        a.v + zres + a.g[i + 2] - weighted - logZ
        for i in eachindex(x)
    ]
    all(isfinite, lnphi) || return nothing

    molar = rho * NUMBER_TO_MOLAR
    pressure = R * T * molar * Z
    Ares = R * T * a.v
    Hres = R * T * (-T * a.g[2] + zres)
    # The supplied public entropy values use the same T and density
    # ideal-gas reference: Sres(T,v) = -d[Ares(T,v)]/dT.
    # Equation A.47 converts it to the same T and pressure reference.
    Sres = R * (-T * a.g[2] - a.v)
    Sres_PT = Sres + R * logZ
    Gres = R * T * (a.v + zres - logZ)
    stiffness = 1.0 + 2.0 * rho * a.g[1] + rho^2 * a.h
    all(isfinite, (molar, pressure, Ares, Hres, Sres, Sres_PT, Gres, stiffness)) ||
        return nothing

    return (
        rho_mol_m3=molar, Z=Z, Ares_J_mol=Ares,
        Hres_J_mol=Hres, Sres_J_mol_K=Sres,
        Sres_PT_J_mol_K=Sres_PT, Gres_J_mol=Gres,
        lnphi=lnphi, phi=exp.(lnphi), eta=eta,
        P_Pa=pressure, stiffness=stiffness,
    )
end

# Locate a local minimum or maximum of the mechanical derivative.
# This supplements the sampling grid near critical isotherms.
function _polish_extremum(p, lower, upper, sense)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = lower
    b = upper
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc = sense * _at_eta(p, c).stiffness
    fd = sense * _at_eta(p, d).stiffness
    for iteration in 1:44
        if fc <= fd
            b = d
            d = c
            fd = fc
            c = b - ratio * (b - a)
            fc = sense * _at_eta(p, c).stiffness
        else
            a = c
            c = d
            fc = fd
            d = a + ratio * (b - a)
            fd = sense * _at_eta(p, d).stiffness
        end
    end
    return 0.5 * (a + b)
end

function _spinodal(p, lower, upper)
    a = lower
    b = upper
    fa = _at_eta(p, a).stiffness
    for iteration in 1:85
        c = 0.5 * (a + b)
        fc = _at_eta(p, c).stiffness
        fc == 0.0 && return c
        if signbit(fc) == signbit(fa)
            a = c
            fa = fc
        else
            b = c
        end
        b - a <= 1.0e-13 * max(abs(c), 1.0e-4) && break
    end
    return 0.5 * (a + b)
end

# Boundaries of monotonic pressure intervals.
function _isotherm(p)
    _prepared_ok(p) || return nothing
    grid = vcat(
        [0.0],
        10.0 .^ collect(range(-16.0, -2.0; length=65)),
        collect(range(0.01, ETA_LIMIT; length=321)),
    )
    sort!(grid)
    unique!(grid)
    values = Float64[]
    for eta in grid
        q = _at_eta(p, eta)
        _finite_pressure(q) || return nothing
        push!(values, q.stiffness)
    end

    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if values[i] <= values[i - 1] && values[i] <= values[i + 1] &&
           (values[i] < values[i - 1] || values[i] < values[i + 1])
            push!(extra, _polish_extremum(p, grid[i - 1], grid[i + 1], 1.0))
        elseif values[i] >= values[i - 1] && values[i] >= values[i + 1] &&
               (values[i] > values[i - 1] || values[i] > values[i + 1])
            push!(extra, _polish_extremum(p, grid[i - 1], grid[i + 1], -1.0))
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    values = [_at_eta(p, eta).stiffness for eta in grid]
    all(isfinite, values) || return nothing

    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        a = grid[i]
        b = grid[i + 1]
        fa = values[i]
        fb = values[i + 1]
        fa == 0.0 && a > 0.0 && push!(extrema, a)
        if fa != 0.0 && fb != 0.0 && signbit(fa) != signbit(fb)
            push!(extrema, _spinodal(p, a, b))
        end
    end

    sort!(extrema)
    distinct = Float64[]
    for eta in extrema
        if 0.0 < eta < ETA_LIMIT &&
           (isempty(distinct) ||
            abs(eta - distinct[end]) > 1.0e-11 * max(eta, 1.0e-8))
            push!(distinct, eta)
        end
    end
    return vcat([0.0], distinct, [ETA_LIMIT])
end

_pressure_close(calculated, target, tolerance=2.0e-10) =
    isfinite(calculated) && abs(calculated - target) <= tolerance * target

function _refine_pressure(p, target, lower, upper)
    a = lower
    b = upper
    ideal = target * p.c[4] / (R * p.T * NUMBER_TO_MOLAR)
    eta = a < ideal < b ? ideal : 0.5 * (a + b)

    for iteration in 1:130
        q = _at_eta(p, eta)
        _finite_pressure(q) || return nothing
        _pressure_close(q.P_Pa, target) && return q

        if q.P_Pa > target
            b = eta
        else
            a = eta
        end

        proposal = eta - (q.P_Pa - target) / q.dP_deta
        width = b - a
        if !isfinite(proposal) || proposal <= a || proposal >= b ||
           proposal == eta ||
           proposal < a + 0.02 * width || proposal > b - 0.02 * width
            proposal = 0.5 * (a + b)
        end
        proposal == eta && break
        eta = proposal
    end
    q = _at_eta(p, eta)
    return _finite_pressure(q) && _pressure_close(q.P_Pa, target, 1.0e-9) ?
           q : nothing
end

function _roots(p, target, boundaries)
    result = NamedTuple[]
    for i in 1:(length(boundaries) - 1)
        a = boundaries[i]
        b = boundaries[i + 1]
        middle = _at_eta(p, 0.5 * (a + b))
        middle.stiffness > 0.0 || continue
        qa = _at_eta(p, a)
        qb = _at_eta(p, b)
        _finite_pressure(qa) && _finite_pressure(qb) || continue
        qa.P_Pa <= target <= qb.P_Pa || continue

        q = _refine_pressure(p, target, a, b)
        q === nothing && continue
        q.eta > 0.0 && q.Z > 0.0 && q.stiffness > 0.0 &&
            isfinite(q.gres) || continue
        push!(result, q)
    end
    sort!(result; by=q -> q.eta)

    distinct = NamedTuple[]
    for q in result
        if isempty(distinct) ||
           abs(q.eta - distinct[end].eta) >
           64.0 * eps(Float64) * max(q.eta, distinct[end].eta, 1.0e-30)
            push!(distinct, q)
        end
    end
    return distinct
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        phi=fill(NaN, n), lnphi=fill(NaN, n),
        P_Pa=NaN, eta=NaN, stiffness=NaN,
        converged=false, message=message,
    )
end

function _pressure_failure(message)
    return (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
        dP_drho_Pa_m3_mol=NaN, mechanically_stable=false,
        converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density.
Zero density is allowed and returns the ideal dilute limit.
A successful evaluation does not imply mechanical or phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "T_K"; positive=true)
    molar = _scalar(rho_mol_m3, "rho_mol_m3"; nonnegative=true)
    model, composition, mass = _inputs(x, m, sigma_A, epsilon_K, kij)
    p = _prepare(T, composition, model)
    _prepared_ok(p) ||
        return _pressure_failure("parameter arithmetic is not finite")

    rho = molar * NA * 1.0e-30
    eta = rho * p.c[4]
    isfinite(eta) ||
        return _pressure_failure("density arithmetic is not finite")
    eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the physical packing-fraction limit"))

    q = _at_eta(p, eta)
    _finite_pressure(q) ||
        return _pressure_failure("equation-of-state evaluation is not finite")
    return (
        P_Pa=q.P_Pa, Z=q.Z, Ares_J_mol=q.Ares_J_mol,
        dP_drho_Pa_m3_mol=R * T * q.stiffness,
        mechanically_stable=q.stiffness > 0.0,
        converged=true, message="",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density at the specified T and P.
`phase` is "vapor", "liquid", or "stable". The outer available roots are
used for vapor/liquid; stable minimizes homogeneous residual Gibbs energy.
Sres_J_mol_K uses the same T and density ideal-gas reference, matching
the supplied public table. Sres_PT_J_mol_K uses the same T and pressure
reference and equals Sres_J_mol_K + R*log(Z).
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _scalar(T_K, "T_K"; positive=true)
    target = _scalar(P_Pa, "P_Pa"; positive=true)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    model, composition, mass = _inputs(
        x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol
    )
    n = length(composition)
    p = _prepare(T, composition, model)
    boundaries = _isotherm(p)
    boundaries === nothing &&
        return _state_failure(n, "could not construct a finite isotherm")
    roots = _roots(p, target, boundaries)
    isempty(roots) &&
        return _state_failure(n, "no converged mechanically stable density root")

    chosen = if selection == "vapor"
        first(roots)
    elseif selection == "liquid"
        last(roots)
    else
        roots[argmin([q.gres for q in roots])]
    end

    properties = _properties(T, chosen.rho_A3, composition, model)
    properties === nothing &&
        return _state_failure(n, "property evaluation is not finite")
    _pressure_close(properties.P_Pa, target, 2.0e-9) &&
        properties.stiffness > 0.0 ||
        return _state_failure(n, "final density or stability check failed")

    meanmass = sum(composition[i] * mass[i] for i in eachindex(composition))
    return merge(properties, (
        rho_mass_kg_m3=properties.rho_mol_m3 * meanmass / 1000.0,
        phase=selection, converged=true, message="",
    ))
end

function _pure_model(model::Model, i::Int)
    return Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1)
    )
end

function _saturation_difference(p, boundaries, pressure)
    roots = _roots(p, pressure, boundaries)
    length(roots) >= 2 || return nothing
    vapor = first(roots)
    liquid = last(roots)
    liquid.eta > vapor.eta * (1.0 + 1.0e-7) || return nothing
    return (
        difference=liquid.gres - vapor.gres,
        liquid=liquid, vapor=vapor,
    )
end

function _saturation_result(pressure, data)
    return (
        P_Pa=pressure,
        rho_liquid_mol_m3=data.liquid.rho_mol_m3,
        rho_vapor_mol_m3=data.vapor.rho_mol_m3,
        eta_liquid=data.liquid.eta,
        eta_vapor=data.vapor.eta,
        converged=true,
    )
end

# Pure-fluid saturation: equal Gibbs energies of the outer stable roots.
function _pure_saturation(T::Float64, model::Model)
    p = _prepare(T, [1.0], model)
    boundaries = _isotherm(p)
    boundaries === nothing && return nothing
    length(boundaries) >= 4 || return nothing

    qv0 = _at_eta(p, boundaries[1])
    qv1 = _at_eta(p, boundaries[2])
    ql0 = _at_eta(p, boundaries[end - 1])
    ql1 = _at_eta(p, boundaries[end])
    _at_eta(p, 0.5 * (boundaries[end - 1] + boundaries[end])).stiffness > 0.0 ||
        return nothing

    lower = max(0.0, qv0.P_Pa, ql0.P_Pa)
    upper = min(qv1.P_Pa, ql1.P_Pa)
    isfinite(lower) && isfinite(upper) && upper > lower && upper > 0.0 ||
        return nothing

    span = upper - lower
    high = upper - 1.0e-8 * span
    low = lower > 0.0 ?
          lower + 1.0e-8 * span :
          max(upper * 1.0e-16, 1.0e-200)
    high > low > 0.0 || return nothing

    previous = nothing
    for logpressure in range(log(low), log(high); length=96)
        pressure = exp(logpressure)
        data = _saturation_difference(p, boundaries, pressure)
        data === nothing && continue
        abs(data.difference) <= 2.0e-10 &&
            return _saturation_result(pressure, data)

        if previous !== nothing &&
           signbit(previous.data.difference) != signbit(data.difference)
            a = previous.logpressure
            b = logpressure
            fa = previous.data.difference
            for iteration in 1:90
                c = 0.5 * (a + b)
                pc = exp(c)
                dc = _saturation_difference(p, boundaries, pc)
                dc === nothing && return nothing
                if abs(dc.difference) <= 2.0e-10
                    return _saturation_result(pc, dc)
                end
                if signbit(dc.difference) == signbit(fa)
                    a = c
                    fa = dc.difference
                else
                    b = c
                end
                if b - a <= 2.0e-11
                    abs(dc.difference) <= 2.0e-8 ||
                        return nothing
                    return _saturation_result(pc, dc)
                end
            end
            return nothing
        end
        previous = (logpressure=logpressure, data=data)
    end
    return nothing
end

function _fractions(logratio::Float64)
    if logratio >= 0.0
        e = exp(-logratio)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(logratio)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_residual(u, T, x, model, p_liquid)
    all(isfinite, u) || return nothing
    abs(u[3]) < 690.0 || return nothing
    eta_liquid = exp(u[1])
    eta_vapor = exp(u[2])
    0.0 < eta_vapor < eta_liquid < ETA_LIMIT || return nothing
    eta_liquid > eta_vapor * (1.0 + 1.0e-7) || return nothing

    y = _fractions(u[3])
    all(v -> v > 0.0 && isfinite(v), y) || return nothing
    p_vapor = _prepare(T, y, model)
    _prepared_ok(p_vapor) || return nothing

    liquid = _properties(T, eta_liquid / p_liquid.c[4], x, model)
    vapor = _properties(T, eta_vapor / p_vapor.c[4], y, model)
    liquid === nothing && return nothing
    vapor === nothing && return nothing
    liquid.P_Pa > 0.0 && vapor.P_Pa > 0.0 &&
        liquid.stiffness > 0.0 && vapor.stiffness > 0.0 || return nothing

    residual = [
        log(liquid.P_Pa) - log(vapor.P_Pa),
        log(x[1]) - log(y[1]) + liquid.lnphi[1] - vapor.lnphi[1],
        log(x[2]) - log(y[2]) + liquid.lnphi[2] - vapor.lnphi[2],
    ]
    all(isfinite, residual) || return nothing
    return (r=residual, liquid=liquid, vapor=vapor, y=y)
end

_maxabs(v) = maximum(abs, v)

function _bubble_newton(initial, T, x, model, p_liquid)
    u = copy(initial)
    data = _bubble_residual(u, T, x, model, p_liquid)
    data === nothing && return nothing

    for iteration in 1:75
        oldnorm = _maxabs(data.r)
        oldnorm <= 5.0e-9 && return data
        jacobian = zeros(3, 3)

        for column in 1:3
            step = 2.0e-5
            plus = copy(u)
            minus = copy(u)
            plus[column] += step
            minus[column] -= step
            dp = _bubble_residual(plus, T, x, model, p_liquid)
            dm = _bubble_residual(minus, T, x, model, p_liquid)
            if dp !== nothing && dm !== nothing
                jacobian[:, column] = (dp.r - dm.r) / (2.0 * step)
            elseif dp !== nothing
                jacobian[:, column] = (dp.r - data.r) / step
            elseif dm !== nothing
                jacobian[:, column] = (data.r - dm.r) / step
            else
                return nothing
            end
        end
        all(isfinite, jacobian) || return nothing

        delta = try
            jacobian \ (-data.r)
        catch
            return nothing
        end
        all(isfinite, delta) || return nothing
        magnitude = _maxabs(delta)
        magnitude > 2.0 && (delta *= 2.0 / magnitude)

        accepted = false
        alpha = 1.0
        for trial in 1:20
            candidate_u = u + alpha * delta
            candidate = _bubble_residual(candidate_u, T, x, model, p_liquid)
            if candidate !== nothing &&
               _maxabs(candidate.r) < oldnorm * (1.0 - 1.0e-4 * alpha)
                u = candidate_u
                data = candidate
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

function _finish_bubble(data, T, x, model, p_liquid, liquid_boundaries)
    pressure = exp(0.5 * (log(data.liquid.P_Pa) + log(data.vapor.P_Pa)))
    y = data.y / sum(data.y)
    p_vapor = _prepare(T, y, model)
    vapor_boundaries = _isotherm(p_vapor)
    vapor_boundaries === nothing && return nothing

    lr = _roots(p_liquid, pressure, liquid_boundaries)
    vr = _roots(p_vapor, pressure, vapor_boundaries)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    liquid_root = last(lr)
    vapor_root = first(vr)

    # When a vapor spinodal exists, a bubble vapor must be on its
    # low-density branch, rather than a compressed liquid branch.
    if length(vapor_boundaries) >= 4 &&
       vapor_root.eta > vapor_boundaries[2] * (1.0 + 1.0e-7)
        return nothing
    end

    abs(log(liquid_root.eta / data.liquid.eta)) <= 1.0e-3 ||
        return nothing
    abs(log(vapor_root.eta / data.vapor.eta)) <= 1.0e-3 ||
        return nothing
    liquid_root.eta > vapor_root.eta * (1.0 + 1.0e-6) ||
        return nothing

    liquid = _properties(T, liquid_root.rho_A3, x, model)
    vapor = _properties(T, vapor_root.rho_A3, y, model)
    liquid === nothing && return nothing
    vapor === nothing && return nothing

    residual = [
        log(x[i]) - log(y[i]) + liquid.lnphi[i] - vapor.lnphi[i]
        for i in 1:2
    ]
    error = _maxabs(residual)
    error <= 1.0e-7 || return nothing
    _pressure_close(liquid.P_Pa, pressure, 2.0e-9) &&
        _pressure_close(vapor.P_Pa, pressure, 2.0e-9) || return nothing

    return (
        P_Pa=pressure, y_vapor=y,
        rho_liquid_mol_m3=liquid.rho_mol_m3,
        rho_vapor_mol_m3=vapor.rho_mol_m3,
        eta_liquid=liquid.eta, eta_vapor=vapor.eta,
        fugacity_residual=error, converged=true, message="",
    )
end

function _add_pressure!(values, pressure)
    isfinite(pressure) && pressure > 0.0 || return
    for existing in values
        abs(log(existing) - log(pressure)) < 1.0e-8 && return
    end
    push!(values, pressure)
end

function _add_fraction!(values, fraction)
    isfinite(fraction) || return
    y = clamp(fraction, 1.0e-14, 1.0 - 1.0e-14)
    logratio = log(y) - log1p(-y)
    for existing in values
        abs((log(existing) - log1p(-existing)) - logratio) < 1.0e-6 &&
            return
    end
    push!(values, y)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble equilibrium. Pure-composition endpoints
use pure-fluid saturation. Numerical failures return converged=false.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _scalar(T_K, "T_K"; positive=true)
    model, x, mass = _inputs(
        x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        saturation = _pure_saturation(T, _pure_model(model, i))
        saturation === nothing &&
            return _bubble_failure("no converged pure-fluid saturation at this temperature")
        return (
            P_Pa=saturation.P_Pa, y_vapor=copy(x),
            rho_liquid_mol_m3=saturation.rho_liquid_mol_m3,
            rho_vapor_mol_m3=saturation.rho_vapor_mol_m3,
            eta_liquid=saturation.eta_liquid,
            eta_vapor=saturation.eta_vapor,
            converged=true, message="",
        )
    end

    p_liquid = _prepare(T, x, model)
    liquid_boundaries = _isotherm(p_liquid)
    liquid_boundaries === nothing &&
        return _bubble_failure("could not construct a finite liquid isotherm")

    saturations = [
        _pure_saturation(T, _pure_model(model, i))
        for i in 1:2
    ]
    pressures = Float64[]
    fractions = Float64[]

    if all(s -> s !== nothing, saturations)
        estimate = x[1] * saturations[1].P_Pa +
                   x[2] * saturations[2].P_Pa
        _add_pressure!(pressures, estimate)
        _add_fraction!(fractions, x[1] * saturations[1].P_Pa / estimate)
    end

    for i in 1:2
        if saturations[i] !== nothing
            _add_pressure!(pressures, x[i] * saturations[i].P_Pa)
            _add_pressure!(pressures, saturations[i].P_Pa)
        end
    end

    # Parameter-based seeds only; no compound identifiers or reference lookup.
    thermal_scale = R * T * NUMBER_TO_MOLAR / p_liquid.c[4]
    for factor in (1.0e-6, 1.0e-4, 1.0e-3, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
        _add_pressure!(pressures, factor * thermal_scale)
    end
    for eta in (0.2, 0.35, 0.5, 0.6, 0.7)
        q = _at_eta(p_liquid, eta)
        if _finite_pressure(q) && q.stiffness > 0.0
            _add_pressure!(pressures, q.P_Pa)
        end
    end

    approximate_logratio = log(x[1]) - log(x[2]) +
        5.0 * (model.m[2] * model.epsilon[2] -
               model.m[1] * model.epsilon[1]) / T
    _add_fraction!(fractions, _fractions(approximate_logratio)[1])
    _add_fraction!(fractions, x[1])
    for y in (0.01, 0.1, 0.5, 0.9, 0.99, 1.0e-5,
              1.0 - 1.0e-5, 1.0e-9, 1.0 - 1.0e-9)
        _add_fraction!(fractions, y)
    end

    vapor_guesses = NamedTuple[]
    for fraction in fractions
        y = [fraction, 1.0 - fraction]
        p = _prepare(T, y, model)
        boundaries = _isotherm(p)
        boundaries === nothing && continue
        push!(vapor_guesses, (y=y, p=p, boundaries=boundaries))
    end

    for pressure in pressures
        liquid_roots = _roots(p_liquid, pressure, liquid_boundaries)
        isempty(liquid_roots) && continue
        liquid_root = last(liquid_roots)

        for guess in vapor_guesses
            vapor_roots = _roots(guess.p, pressure, guess.boundaries)
            isempty(vapor_roots) && continue
            vapor_root = first(vapor_roots)
            if length(guess.boundaries) >= 4 &&
               vapor_root.eta > guess.boundaries[2] * (1.0 + 1.0e-7)
                continue
            end
            liquid_root.eta > vapor_root.eta * (1.0 + 1.0e-6) || continue

            initial = [
                log(liquid_root.eta),
                log(vapor_root.eta),
                log(guess.y[1]) - log(guess.y[2]),
            ]
            data = _bubble_newton(initial, T, x, model, p_liquid)
            data === nothing && continue
            result = _finish_bubble(
                data, T, x, model, p_liquid, liquid_boundaries
            )
            result !== nothing && return result
        end
    end

    return _bubble_failure("no nontrivial bubble equilibrium passed the convergence checks")
end

end