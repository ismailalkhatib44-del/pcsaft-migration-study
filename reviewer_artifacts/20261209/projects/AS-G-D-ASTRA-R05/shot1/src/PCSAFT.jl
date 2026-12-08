module PCSAFT

using LinearAlgebra

export evaluate_pressure, evaluate_state, bubble_point
export R, AVOGADRO, BOLTZMANN

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross's source retains more digits than the printed Table 1.
# The multipliers in the B coefficients are part of their definitions.
const A0 = (
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
)
const A1 = (
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323
)
const A2 = (
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646
)
const B0 = (
    0.72409469413165,
    1.11913959304690 * 2.0,
    -1.33419498282114 * 3.0,
    -5.25089420371162 * 4.0,
    5.37112827253230 * 5.0,
    34.4252230677698 * 6.0,
    -50.8003365888685 * 7.0
)
const B1 = (
    -0.57554980753450,
    0.34975477607218 * 2.0,
    1.29752244631769 * 3.0,
    -4.30386791194303 * 4.0,
    38.5344528930499 * 5.0,
    -26.9710769414608 * 6.0,
    -23.6010990650801 * 7.0
)
const B2 = (
    0.09768831158356,
    -0.12787874908050 * 2.0,
    -3.05195205099107 * 3.0,
    5.16051899359931 * 4.0,
    -7.76088601041257 * 5.0,
    15.6044623461691 * 6.0,
    -4.23812936930675 * 7.0
)

struct CalculationError <: Exception
    message::String
end

Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

_numerical_error(e) =
    e isa CalculationError || e isa DomainError ||
    e isa OverflowError || e isa SingularException

# A small second-order forward differentiation type. Derivatives are ordinary
# derivatives, not Taylor coefficients. There are at most four independent
# variables: T, molar density, x1, and x2.
struct Jet <: Number
    v::Float64
    g::Vector{Float64}
    h::Matrix{Float64}
end

function _constant(v::Real, n::Int)
    Jet(Float64(v), zeros(n), zeros(n, n))
end

function _seed(v::Real, n::Int, k::Int)
    g = zeros(n)
    g[k] = 1.0
    Jet(Float64(v), g, zeros(n, n))
end

Base.zero(a::Jet) = _constant(0.0, length(a.g))
Base.one(a::Jet) = _constant(1.0, length(a.g))

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.g + b.g, a.h + b.h)
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.g, a.h)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.g, -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet, b::Jet)
    Jet(
        a.v * b.v,
        b.v * a.g + a.v * b.g,
        b.v * a.h + a.v * b.h +
        a.g * transpose(b.g) + b.g * transpose(a.g)
    )
end

Base.:*(a::Jet, b::Real) =
    Jet(a.v * Float64(b), a.g * Float64(b), a.h * Float64(b))
Base.:*(a::Real, b::Jet) = b * a

function _unary(a::Jet, v::Real, first::Real, second::Real)
    Jet(
        Float64(v),
        Float64(first) * a.g,
        Float64(first) * a.h +
        Float64(second) * (a.g * transpose(a.g))
    )
end

function Base.inv(a::Jet)
    u = inv(a.v)
    _unary(a, u, -u^2, 2.0 * u^3)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) =
    Jet(a.v / Float64(b), a.g / Float64(b), a.h / Float64(b))

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n == 2 && return a * a
    n < 0 && return inv(a)^(-n)
    _unary(a, a.v^n, n * a.v^(n - 1),
           n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::Jet)
    e = exp(a.v)
    _unary(a, e, e, e)
end

Base.log(a::Jet) = _unary(a, log(a.v), inv(a.v), -inv(a.v)^2)

function Base.log1p(a::Jet)
    u = inv(1.0 + a.v)
    _unary(a, log1p(a.v), u, -u^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

function _real(v, label::String)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$label must be finite"))
    z
end

function _positive(v, label::String)
    z = _real(v, label)
    z > 0.0 || throw(ArgumentError("$label must be positive"))
    z
end

function _vector(v, label::String)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numeric values"))
    end
    all(isfinite, a) || throw(ArgumentError("$label must contain finite values"))
    a
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter dimensions must agree"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("all epsilon_K values must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
    end
    for i in 1:n, j in (i + 1):n
        tol = 1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i]))
        abs(kk[i, j] - kk[j, i]) <= tol ||
            throw(ArgumentError("kij must be symmetric"))
        v = kk[i, j] / 2.0 + kk[j, i] / 2.0
        kk[i, j] = v
        kk[j, i] = v
    end
    s3 = zeros(n, n)
    eij = zeros(n, n)
    for i in 1:n, j in 1:n
        s3[i, j] = (ss[i] / 2.0 + ss[j] / 2.0)^3
        eij[i, j] = (1.0 - kk[i, j]) * sqrt(ee[i]) * sqrt(ee[j])
    end
    Model(mm, ss, ee, kk, s3, eij)
end

function _composition(x, n::Int)
    xx = _vector(x, "composition")
    length(xx) == n ||
        throw(ArgumentError("composition length must equal component count"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx / total
end

function _masses(masses, n::Int)
    mm = _vector(masses, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar mass length must equal component count"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    mm
end

function _single(model::Model, i::Int)
    _model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
end

# This preparation also accepts independent Jet composition coordinates.
# It deliberately does not normalize them during differentiation.
function _prepare(T, x, model::Model)
    n = length(model.m)
    d = [
        model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        q0 = q0 + w
        q1 = q1 + w * d[i]
        q2 = q2 + w * d[i]^2
        q3 = q3 + w * d[i]^3
    end
    mean = q0
    q = (q0 * (pi / 6.0), q1 * (pi / 6.0),
         q2 * (pi / 6.0), q3 * (pi / 6.0))
    f1 = 1.0 - 1.0 / mean
    f2 = f1 * (1.0 - 2.0 / mean)
    aa = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    bb = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        u = model.epsilonij[i, j] / T
        order1 = order1 + w * u
        order2 = order2 + w * u^2
    end
    (d=d, q=q, mean=mean, a=aa, b=bb, order1=order1,
     order2=order2, x=x, m=model.m)
end

function _poly(c, eta)
    v = c[7]
    for i in 6:-1:1
        v = v * eta + c[i]
    end
    v
end

# Reduced residual Helmholtz energy Ares/(N k T).
# The BMCSL hard-sphere expression has been rearranged so that it has no
# divisions by density and can be differentiated at eta = 0.
function _energy_eta(eta, p)
    u = 1.0 - eta
    q0, q1, q2, q3 = p.q
    c = q1 * q2 / (q0 * q3)
    b = q2^3 / (q0 * q3^2)
    ahs = 3.0 * c * eta / u + b * eta / u^2 +
          (b - 1.0) * log1p(-eta)
    zeta2 = eta * q2 / q3
    chain = 0.0
    for i in eachindex(p.m)
        h = p.d[i] / 2.0
        gminus1 = eta / u + 3.0 * h * zeta2 / u^2 +
                  2.0 * (h * zeta2)^2 / u^3
        chain = chain - p.x[i] * (p.m[i] - 1.0) * log1p(gminus1)
    end
    ahc = p.mean * ahs + chain
    I1 = _poly(p.a, eta)
    I2 = _poly(p.b, eta)
    c1 = inv(
        1.0 + p.mean * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - p.mean) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    rho_number = eta / q3
    adisp = -2.0 * pi * rho_number * I1 * p.order1 -
            pi * rho_number * p.mean * c1 * I2 * p.order2
    ahc + adisp
end

function _helmholtz(T, rho, x, model::Model)
    p = _prepare(T, x, model)
    eta = rho * NUMBER_DENSITY_FACTOR * p.q[4]
    _energy_eta(eta, p)
end

function _base_context(T::Float64, x::Vector{Float64}, model::Model)
    prep = _prepare(T, x, model)
    kappa = NUMBER_DENSITY_FACTOR * prep.q[4]
    isfinite(kappa) && kappa > 0.0 ||
        throw(CalculationError("invalid or unrepresentable packing coefficient"))
    (T=T, x=x, model=model, prep=prep, kappa=kappa)
end

function _mechanical(eta::Float64, ctx)
    0.0 <= eta <= ETA_MAX ||
        throw(CalculationError("packing fraction is outside the fluid domain"))
    a = _energy_eta(_seed(eta, 1, 1), ctx.prep)
    Z = 1.0 + eta * a.g[1]
    rho = eta / ctx.kappa
    P = R * ctx.T * rho * Z
    dp = (R * ctx.T / ctx.kappa) *
         (1.0 + 2.0 * eta * a.g[1] + eta^2 * a.h[1, 1])
    all(isfinite, (a.v, Z, P, dp, rho)) ||
        throw(CalculationError("nonfinite equation-of-state evaluation"))
    (eta=eta, rho=rho, P=P, Z=Z, dp=dp, a=a.v)
end

function _derivative_zero(ctx, lo, hi)
    flo = _mechanical(lo, ctx).dp
    fhi = _mechanical(hi, ctx).dp
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(CalculationError("invalid spinodal bracket"))
    for unused in 1:80
        mid = lo + (hi - lo) / 2.0
        mid == lo || mid == hi ? (return mid) : nothing
        fm = _mechanical(mid, ctx).dp
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    lo + (hi - lo) / 2.0
end

# Golden-section minimization of sign * dP/deta. This supplements the grid
# when a narrow pair of spinodals lies between otherwise positive samples.
function _derivative_extremum(ctx, left, right, sign)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = right - ratio * (right - left)
    d = left + ratio * (right - left)
    fc = sign * _mechanical(c, ctx).dp
    fd = sign * _mechanical(d, ctx).dp
    for unused in 1:48
        if fc < fd
            right = d
            d = c
            fd = fc
            c = right - ratio * (right - left)
            fc = sign * _mechanical(c, ctx).dp
        else
            left = c
            c = d
            fc = fd
            d = left + ratio * (right - left)
            fd = sign * _mechanical(d, ctx).dp
        end
    end
    t = fc < fd ? c : d
    (t, _mechanical(t, ctx).dp)
end

function _stable_intervals(ctx)
    grid = vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, -2.0; length=65)),
        collect(range(0.01, ETA_MAX; length=241))
    )
    sort!(grid)
    unique!(grid)
    deriv = [_mechanical(t, ctx).dp for t in grid]
    turns = Float64[]
    for j in 1:(length(grid) - 1)
        deriv[j] == 0.0 && push!(turns, grid[j])
        if signbit(deriv[j]) != signbit(deriv[j + 1])
            push!(turns, _derivative_zero(ctx, grid[j], grid[j + 1]))
        end
    end
    for j in 2:(length(grid) - 1)
        dl, dm, dr = deriv[j - 1], deriv[j], deriv[j + 1]
        if dl > 0.0 && dm > 0.0 && dr > 0.0 &&
           dm <= dl && dm <= dr
            t, val = _derivative_extremum(ctx, grid[j - 1], grid[j + 1], 1.0)
            if val < 0.0
                push!(turns, _derivative_zero(ctx, grid[j - 1], t))
                push!(turns, _derivative_zero(ctx, t, grid[j + 1]))
            end
        elseif dl < 0.0 && dm < 0.0 && dr < 0.0 &&
               dm >= dl && dm >= dr
            t, val = _derivative_extremum(ctx, grid[j - 1], grid[j + 1], -1.0)
            if val > 0.0
                push!(turns, _derivative_zero(ctx, grid[j - 1], t))
                push!(turns, _derivative_zero(ctx, t, grid[j + 1]))
            end
        end
    end
    sort!(turns)
    edges = Float64[0.0]
    for t in turns
        if 0.0 < t < ETA_MAX &&
           t - edges[end] > 1.0e-10 * max(abs(t), 1.0e-5)
            push!(edges, t)
        end
    end
    push!(edges, ETA_MAX)
    intervals = Tuple{Float64, Float64}[]
    for j in 1:(length(edges) - 1)
        a, b = edges[j], edges[j + 1]
        b > a || continue
        mid = a + (b - a) / 2.0
        if _mechanical(mid, ctx).dp > 0.0
            push!(intervals, (a, b))
        end
    end
    isempty(intervals) &&
        throw(CalculationError("no mechanically stable density interval found"))
    intervals
end

function _isotherm(T, x, model)
    ctx = _base_context(T, x, model)
    merge(ctx, (intervals=_stable_intervals(ctx),))
end

function _root_interval(ctx, P, lower, upper)
    ml = _mechanical(lower, ctx)
    mu = _mechanical(upper, ctx)
    if P < ml.P || P > mu.P
        return nothing
    end
    lo = lower
    hi = upper
    ideal = P * ctx.kappa / (R * ctx.T)
    eta = lo < ideal < hi ? ideal : lo + (hi - lo) / 2.0
    best = nothing
    besterr = Inf
    for unused in 1:110
        v = _mechanical(eta, ctx)
        f = v.P - P
        err = abs(f) / P
        if err < besterr
            best = v
            besterr = err
        end
        if err <= 5.0e-10 && v.rho > 0.0 && v.Z > 0.0 && v.dp > 0.0
            return v
        end
        if f < 0.0
            lo = eta
        else
            hi = eta
        end
        trial = v.dp > 0.0 ? eta - f / v.dp : NaN
        if !isfinite(trial) || !(lo < trial < hi) ||
           abs(trial - eta) > 0.8 * (hi - lo)
            trial = lo + (hi - lo) / 2.0
        end
        if trial == eta || trial == lo || trial == hi
            break
        end
        eta = trial
    end
    if best !== nothing && besterr <= 2.0e-8 &&
       best.rho > 0.0 && best.Z > 0.0 && best.dp > 0.0
        return best
    end
    nothing
end

function _roots(ctx, P)
    result = NamedTuple[]
    for (a, b) in ctx.intervals
        v = _root_interval(ctx, P, a, b)
        v === nothing && continue
        if isempty(result) || abs(v.eta - result[end].eta) >
           1.0e-9 * max(v.eta, 1.0e-12)
            push!(result, v)
        end
    end
    sort!(result; by=v -> v.rho)
    result
end

_reduced_g(v) = v.a + v.Z - 1.0 - log(v.Z)

function _choose_root(roots, phase)
    isempty(roots) && throw(CalculationError("no converged stable pressure root"))
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    values = [_reduced_g(v) for v in roots]
    roots[argmin(values)]
end

# Properties and equilibrium Jacobian ingredients at an explicit density.
function _state_at(T::Float64, rho::Float64, x::Vector{Float64}, model::Model)
    rho > 0.0 && isfinite(rho) ||
        throw(CalculationError("state density must be finite and positive"))
    base = _base_context(T, x, model)
    eta = base.kappa * rho
    0.0 < eta <= ETA_MAX ||
        throw(CalculationError("state packing fraction is outside the fluid domain"))
    n = length(x)
    nv = n + 2
    tt = _seed(T, nv, 1)
    rr = _seed(rho, nv, 2)
    xx = [_seed(x[i], nv, i + 2) for i in 1:n]
    a = _helmholtz(tt, rr, xx, model)
    isfinite(a.v) && all(isfinite, a.g) && all(isfinite, a.h) ||
        throw(CalculationError("nonfinite Helmholtz derivatives"))
    ar = a.g[2]
    arr = a.h[2, 2]
    Z = 1.0 + rho * ar
    P = rho * R * T * Z
    Z > 0.0 && isfinite(P) ||
        throw(CalculationError("state has nonpositive or nonfinite pressure"))
    zrho = ar + rho * arr
    dpdr = R * T * (Z + rho * zrho)
    axsum = sum(x[i] * a.g[i + 2] for i in 1:n)
    axrsum = sum(x[i] * a.h[i + 2, 2] for i in 1:n)
    mu = [
        a.v + rho * ar + a.g[i + 2] - axsum
        for i in 1:n
    ]
    mur = [
        2.0 * ar + rho * arr + a.h[i + 2, 2] - axrsum
        for i in 1:n
    ]
    muy = zeros(n)
    logP_y = 0.0
    if n == 2
        ardiff = a.h[2, 3] - a.h[2, 4]
        sumdiff = sum(
            x[j] * (a.h[j + 2, 3] - a.h[j + 2, 4])
            for j in 1:n
        )
        for i in 1:n
            muy[i] = rho * ardiff +
                     a.h[i + 2, 3] - a.h[i + 2, 4] - sumdiff
        end
        logP_y = rho * ardiff / Z
    end
    lnZ = log(Z)
    lnphi = mu .- lnZ
    A = R * T * a.v
    H = R * T * (-T * a.g[1] + Z - 1.0)
    # The supplied public entropy field uses the ideal gas at the same
    # T and density. Appendix A.47 converts it to the same-T,P residual.
    S = R * (-T * a.g[1] - a.v)
    S_TP = S + R * lnZ
    G = R * T * (a.v + Z - 1.0 - lnZ)
    all(isfinite, (A, H, S, S_TP, G, dpdr)) && all(isfinite, lnphi) ||
        throw(CalculationError("nonfinite thermodynamic properties"))
    (
        rho=rho, eta=eta, P=P, Z=Z, a=a.v,
        A=A, H=H, S=S, S_TP=S_TP, G=G, lnphi=lnphi,
        mu=mu, mur=mur, muy=muy, dpdr=dpdr,
        logP_r=1.0 + rho * zrho / Z, logP_y=logP_y
    )
end

function _failed_pressure(message)
    (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false, message=message)
end

function _failed_state(n, message)
    (
        rho_mol_m3=NaN, rho_kg_m3=NaN, P_Pa=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN, lnphi=fill(NaN, n),
        converged=false, message=message
    )
end

function _failed_bubble(n, message)
    (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Returns pressure
in Pa, total Z, residual molar Helmholtz energy in J/mol, and `converged`.
Zero density returns the ideal-gas limit. Unstable isotherm portions are
permitted in this fixed-density interface.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _real(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    try
        ctx = _base_context(T, xx, model)
        eta = rho * ctx.kappa
        if eta == 0.0
            return (
                P_Pa=rho * R * T, Z=1.0, Ares_J_mol=0.0,
                converged=true, message="ideal-gas limit"
            )
        end
        v = _mechanical(eta, ctx)
        (
            P_Pa=v.P, Z=v.Z, Ares_J_mol=R * T * v.a,
            converged=true, message="fixed-density evaluation"
        )
    catch e
        _numerical_error(e) || rethrow()
        _failed_pressure(sprint(showerror, e))
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous state. `phase` is "stable", "vapor", or "liquid".
The vapor/liquid choices select the lowest/highest mechanically stable
density root. "stable" minimizes Gibbs energy among those homogeneous
roots at the specified composition; it is not a mixture flash.

`Sres_J_mol_K` is relative to the ideal gas at the same T and density,
matching the supplied public reference. `Sres_TP_J_mol_K` is relative to
the ideal gas at the same T and P, and equals Sres_J_mol_K + R*log(Z).
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    try
        ctx = _isotherm(T, xx, model)
        roots = _roots(ctx, P)
        root = _choose_root(roots, ph)
        s = _state_at(T, root.rho, xx, model)
        s.dpdr > 0.0 ||
            throw(CalculationError("selected root is not mechanically stable"))
        abs(s.P - P) / P <= 5.0e-8 ||
            throw(CalculationError("final pressure residual is too large"))
        (
            rho_mol_m3=s.rho,
            rho_kg_m3=s.rho * sum(xx .* masses) * 1.0e-3,
            P_Pa=s.P, Z=s.Z,
            Ares_J_mol=s.A, Hres_J_mol=s.H, Sres_J_mol_K=s.S,
            Sres_TP_J_mol_K=s.S_TP,
            Gres_J_mol=s.G, lnphi=s.lnphi,
            converged=true,
            message="converged homogeneous root",
            pressure_relative_residual=(s.P - P) / P,
            mechanically_stable_roots=length(roots)
        )
    catch e
        _numerical_error(e) || rethrow()
        _failed_state(n, sprint(showerror, e))
    end
end

function _sat_at_pressure(ctx, P)
    va, vb = ctx.intervals[1]
    la, lb = ctx.intervals[end]
    vapor = _root_interval(ctx, P, va, vb)
    liquid = _root_interval(ctx, P, la, lb)
    vapor === nothing && return nothing
    liquid === nothing && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
    d = _reduced_g(liquid) - _reduced_g(vapor)
    isfinite(d) || return nothing
    (P=P, vapor=vapor, liquid=liquid, residual=d)
end

function _saturation(T::Float64, model::Model)
    length(model.m) == 1 ||
        throw(CalculationError("internal saturation calculation requires a pure fluid"))
    ctx = _isotherm(T, [1.0], model)
    length(ctx.intervals) >= 2 ||
        throw(CalculationError("no separate vapor and liquid branches at this temperature"))
    va, vb = ctx.intervals[1]
    la, lb = ctx.intervals[end]
    low = max(0.0, _mechanical(va, ctx).P, _mechanical(la, ctx).P)
    high = min(_mechanical(vb, ctx).P, _mechanical(lb, ctx).P)
    isfinite(high) && high > low && high > 0.0 ||
        throw(CalculationError("vapor and liquid pressure ranges do not overlap"))
    span = high - low
    lower = low > 0.0 ? low + 1.0e-9 * span : max(high * 1.0e-14, 1.0e-12)
    upper = high - 1.0e-9 * span
    0.0 < lower < upper ||
        throw(CalculationError("unresolved saturation pressure interval"))
    samples = vcat(
        exp.(collect(range(log(lower), log(upper); length=100))),
        collect(range(max(lower, low + 1.0e-6 * span),
                      high - 1.0e-6 * span; length=35))
    )
    sort!(samples)
    unique!(samples)
    previous = nothing
    bracket = nothing
    for P in samples
        v = _sat_at_pressure(ctx, P)
        v === nothing && continue
        abs(v.residual) <= 5.0e-10 && return v
        if previous !== nothing &&
           signbit(v.residual) != signbit(previous.residual)
            bracket = (previous, v)
            break
        end
        previous = v
    end
    bracket === nothing &&
        throw(CalculationError("could not bracket pure-fluid fugacity equality"))
    left, right = bracket
    for unused in 1:90
        P = exp((log(left.P) + log(right.P)) / 2.0)
        v = _sat_at_pressure(ctx, P)
        v === nothing &&
            throw(CalculationError("density refinement failed during saturation"))
        abs(v.residual) <= 5.0e-10 && return v
        if signbit(v.residual) == signbit(left.residual)
            left = v
        else
            right = v
        end
    end
    best = abs(left.residual) < abs(right.residual) ? left : right
    abs(best.residual) <= 2.0e-8 ||
        throw(CalculationError("pure-fluid saturation did not converge"))
    best
end

# Stable evaluation of a binary composition from its log odds.
function _fractions(w::Float64)
    if w >= 0.0
        e = exp(-w)
        den = 1.0 + e
        return [1.0 / den, e / den]
    else
        e = exp(w)
        den = 1.0 + e
        return [e / den, 1.0 / den]
    end
end

function _bubble_eval(T, x, model, u)
    all(isfinite, u) ||
        throw(CalculationError("nonfinite bubble iterate"))
    abs(u[1]) < 700.0 && abs(u[2]) < 700.0 && abs(u[3]) < 700.0 ||
        throw(CalculationError("bubble iterate exceeds representable range"))
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    rhoL > rhoV * (1.0 + 1.0e-5) ||
        throw(CalculationError("bubble iterate has coalesced or reversed phases"))
    y = _fractions(u[3])
    sL = _state_at(T, rhoL, x, model)
    sV = _state_at(T, rhoV, y, model)
    sL.dpdr > 0.0 && sV.dpdr > 0.0 ||
        throw(CalculationError("bubble iterate lies on an unstable branch"))
    r = zeros(3)
    r[1] = log(sL.P) - log(sV.P)
    for i in 1:2
        r[i + 1] = log(x[i]) + u[1] + sL.mu[i] -
                   log(y[i]) - u[2] - sV.mu[i]
    end
    J = zeros(3, 3)
    dydw = y[1] * y[2]
    J[1, 1] = sL.logP_r
    J[1, 2] = -sV.logP_r
    J[1, 3] = -sV.logP_y * dydw
    for i in 1:2
        logy_w = i == 1 ? y[2] : -y[1]
        J[i + 1, 1] = 1.0 + rhoL * sL.mur[i]
        J[i + 1, 2] = -(1.0 + rhoV * sV.mur[i])
        J[i + 1, 3] = -(logy_w + sV.muy[i] * dydw)
    end
    all(isfinite, r) && all(isfinite, J) ||
        throw(CalculationError("nonfinite bubble residual or Jacobian"))
    (r=r, J=J, liquid=sL, vapor=sV, y=y)
end

function _try_bubble_eval(T, x, model, u)
    try
        _bubble_eval(T, x, model, u)
    catch e
        _numerical_error(e) || rethrow()
        nothing
    end
end

function _newton_bubble(T, x, model, initial)
    u = copy(initial)
    ev = _try_bubble_eval(T, x, model, u)
    ev === nothing && return nothing
    for unused in 1:75
        if maximum(abs.(ev.r)) <= 1.0e-9
            if ev.liquid.rho > ev.vapor.rho * (1.0 + 1.0e-4)
                return ev
            end
            return nothing
        end
        merit = sum(abs2, ev.r)
        accepted = false
        for lambda in (0.0, 1.0e-8, 1.0e-5, 1.0e-2, 1.0)
            direction = try
                if lambda == 0.0
                    -(ev.J \ ev.r)
                else
                    normal = transpose(ev.J) * ev.J
                    for k in 1:3
                        normal[k, k] += lambda * max(normal[k, k], 1.0)
                    end
                    -(normal \ (transpose(ev.J) * ev.r))
                end
            catch e
                e isa SingularException || rethrow()
                fill(NaN, 3)
            end
            all(isfinite, direction) || continue
            size_step = maximum(abs.(direction))
            size_step > 0.0 || continue
            alpha = min(1.0, 3.0 / size_step)
            for unused_backtrack in 1:20
                trial = u + alpha * direction
                et = _try_bubble_eval(T, x, model, trial)
                if et !== nothing &&
                   sum(abs2, et.r) < merit * (1.0 - 1.0e-4 * alpha)
                    u = trial
                    ev = et
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    nothing
end

function _bubble_initials(T, x, model)
    ctxL = _isotherm(T, x, model)
    scale = R * T / ctxL.kappa
    pressures = scale .* [
        1.0e-6, 1.0e-5, 1.0e-4, 1.0e-3, 5.0e-3,
        0.02, 0.06, 0.15, 0.4, 1.0
    ]
    for (a, b) in ctxL.intervals
        for eta in (a, b)
            P = _mechanical(eta, ctxL).P
            if isfinite(P) && 0.0 < P < 10.0 * scale
                append!(pressures, P .* [0.25, 0.65, 0.95, 1.05])
            end
        end
    end
    ys = Float64[
        x[1], 0.001, 0.01, 0.05, 0.2, 0.5, 0.8, 0.95, 0.99, 0.999
    ]
    wx = log(x[1]) - log(x[2])
    for shift in (-5.0, -2.0, 2.0, 5.0)
        push!(ys, _fractions(clamp(wx + shift, -690.0, 690.0))[1])
    end
    psat = fill(NaN, 2)
    for i in 1:2
        try
            psat[i] = _saturation(T, _single(model, i)).P
            push!(pressures, psat[i])
            push!(pressures, x[i] * psat[i])
        catch e
            _numerical_error(e) || rethrow()
        end
    end
    if all(isfinite, psat)
        P = sum(x .* psat)
        push!(pressures, P)
        push!(ys, x[1] * psat[1] / P)
    end
    filter!(v -> isfinite(v) && v > 0.0, pressures)
    sort!(pressures)
    unique!(pressures)
    filter!(v -> isfinite(v) && 0.0 < v < 1.0, ys)
    sort!(ys)
    unique!(ys)
    liquid_roots = NamedTuple[]
    for P in pressures
        rr = _roots(ctxL, P)
        isempty(rr) && continue
        push!(liquid_roots, (P=P, root=rr[end]))
    end
    candidates = NamedTuple[]
    for y1 in ys
        y = [y1, 1.0 - y1]
        ctxV = _isotherm(T, y, model)
        for lr in liquid_roots
            rootsV = _roots(ctxV, lr.P)
            isempty(rootsV) && continue
            rv = rootsV[1]
            rl = lr.root
            rl.rho > rv.rho * 1.05 || continue
            u = [log(rl.rho), log(rv.rho), log(y[1]) - log(y[2])]
            ev = _try_bubble_eval(T, x, model, u)
            ev === nothing && continue
            gap = log(rl.rho / rv.rho)
            score = norm(ev.r) + 0.02 / max(gap, 0.02)
            push!(candidates, (u=u, score=score))
        end
    end
    sort!(candidates; by=c -> c.score)
    candidates
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble calculation with prescribed liquid composition.
Returns common pressure, normalized vapor composition, both molar densities,
and `converged`. A one-component call and binary pure endpoints are also
supported through a pure-fluid saturation calculation.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)
    try
        if n == 1 || count(v -> v > 0.0, x) == 1
            active = argmax(x)
            sat = _saturation(T, _single(model, active))
            y = zeros(n)
            y[active] = 1.0
            return (
                P_Pa=sat.P, y_vapor=y,
                rho_liquid_mol_m3=sat.liquid.rho,
                rho_vapor_mol_m3=sat.vapor.rho,
                converged=true, message="pure-fluid saturation",
                equilibrium_residual=abs(sat.residual)
            )
        end
        candidates = _bubble_initials(T, x, model)
        isempty(candidates) &&
            throw(CalculationError("no separated vapor-liquid initial states found"))
        # Start with the best residuals, then sample the rest to retain
        # pressure/composition diversity within a bounded calculation.
        order = collect(1:min(32, length(candidates)))
        if length(candidates) > 32
            extra = round.(Int, collect(range(33, length(candidates); length=24)))
            append!(order, extra)
            unique!(order)
        end
        for index in order
            ev = _newton_bubble(T, x, model, candidates[index].u)
            ev === nothing && continue
            P = (ev.liquid.P + ev.vapor.P) / 2.0
            P > 0.0 || continue
            pressure_error = abs(ev.liquid.P - ev.vapor.P) / P
            fugacity_error = maximum(abs.(
                log.(x) + ev.liquid.lnphi -
                log.(ev.y) - ev.vapor.lnphi
            ))
            if pressure_error <= 2.0e-8 && fugacity_error <= 2.0e-8
                return (
                    P_Pa=P, y_vapor=ev.y / sum(ev.y),
                    rho_liquid_mol_m3=ev.liquid.rho,
                    rho_vapor_mol_m3=ev.vapor.rho,
                    converged=true, message="binary fugacity equality",
                    equilibrium_residual=max(pressure_error, fugacity_error)
                )
            end
        end
        throw(CalculationError(
            "bubble calculation did not resolve distinct stable coexisting phases"
        ))
    catch e
        _numerical_error(e) || rethrow()
        _failed_bubble(n, sprint(showerror, e))
    end
end

end