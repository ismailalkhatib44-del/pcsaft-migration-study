module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const NUMBER_DENSITY_FACTOR = AVOGADRO * ANGSTROM3

# Gross and Sadowski (2001), Table 1. Indices represent powers 0 through 6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

# Local forward differentiation: all first partials, and the second partial
# along the first coordinate. No external differentiation package is needed.
struct Jet{N}
    v::Float64
    g::NTuple{N,Float64}
    h::Float64
end

function seed(v::Real, coordinate::Integer, ::Val{N}) where {N}
    Jet{N}(Float64(v), ntuple(i -> i == coordinate ? 1.0 : 0.0, Val(N)), 0.0)
end

Base.zero(a::Jet{N}) where {N} =
    Jet{N}(0.0, ntuple(i -> 0.0, Val(N)), 0.0)
Base.one(a::Jet{N}) where {N} =
    Jet{N}(1.0, ntuple(i -> 0.0, Val(N)), 0.0)

Base.:+(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], Val(N)), a.h + b.h)
Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v + b, a.g, a.h)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet{N}) where {N} =
    Jet{N}(-a.v, ntuple(i -> -a.g[i], Val(N)), -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.v * b.v,
           ntuple(i -> a.g[i] * b.v + a.v * b.g[i], Val(N)),
           a.h * b.v + 2.0 * a.g[1] * b.g[1] + a.v * b.h)
end
Base.:*(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v * b, ntuple(i -> a.g[i] * b, Val(N)), a.h * b)
Base.:*(a::Real, b::Jet) = b * a

function unary(a::Jet{N}, value, first, second) where {N}
    Jet{N}(value, ntuple(i -> first * a.g[i], Val(N)),
           first * a.h + second * a.g[1]^2)
end

function Base.inv(a::Jet)
    w = inv(a.v)
    unary(a, w, -w^2, 2.0 * w^3)
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    unary(a, a.v^n, n * a.v^(n - 1),
          n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::Jet)
    w = exp(a.v)
    unary(a, w, w, w)
end
Base.log(a::Jet) = unary(a, log(a.v), inv(a.v), -inv(a.v)^2)
Base.log1p(a::Jet) =
    unary(a, log1p(a.v), inv(1.0 + a.v), -inv(1.0 + a.v)^2)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    v
end

function vector_input(values, n, label; strictly_positive=false)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    length(values) == n ||
        throw(ArgumentError("$label must contain $n entries"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label entries must be real"))
    result = Float64.(values)
    all(isfinite, result) ||
        throw(ArgumentError("$label entries must be finite"))
    if strictly_positive
        all(v -> v > 0.0, result) ||
            throw(ArgumentError("$label entries must be positive"))
    end
    result
end

function inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    xx = vector_input(x, n, "x")
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    mm = vector_input(m, n, "m"; strictly_positive=true)
    ss = vector_input(sigma_A, n, "sigma_A"; strictly_positive=true)
    ee = vector_input(epsilon_K, n, "epsilon_K"; strictly_positive=true)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be a $n by $n matrix"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij entries must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    T, xx, Model(mm, ss, ee, kk)
end

# This preparation also works with differentiated T and independent x_i.
# c converts molar density into the packing fraction eta.
function context(T, x, p::Model)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    S0 = zero(T + x[1])
    S1 = zero(S0)
    S2 = zero(S0)
    S3 = zero(S0)
    for i in 1:n
        weight = x[i] * p.m[i]
        S0 = S0 + weight
        S1 = S1 + weight * d[i]
        S2 = S2 + weight * d[i]^2
        S3 = S3 + weight * d[i]^3
    end
    w1 = zero(S0)
    w2 = zero(S0)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        base = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        w1 = w1 + base * (eij / T)
        w2 = w2 + base * (eij / T)^2
    end
    f1 = (S0 - 1.0) / S0
    f2 = f1 * (S0 - 2.0) / S0
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    (c=(pi / 6.0) * NUMBER_DENSITY_FACTOR * S3,
     mbar=S0,
     q1=3.0 * S1 * S2 / (S0 * S3),
     q2=S2^3 / (S0 * S3^2),
     contact=[d[i] * S2 / (2.0 * S3) for i in 1:n],
     chains=[x[i] * (p.m[i] - 1.0) for i in 1:n],
     disp1=12.0 * w1 / S3,
     disp2=6.0 * S0 * w2 / S3,
     a=aa, b=bb)
end

# a = Ares/(RT). Moment ratios avoid divisions by vanishing density.
# The contact function uses the squared denominator in its second term.
function ares_eta(eta, ctx)
    u = 1.0 - eta
    ahs = ctx.q1 * eta / u + ctx.q2 * eta / u^2 +
          (ctx.q2 - 1.0) * log1p(-eta)
    ahc = ctx.mbar * ahs
    for i in eachindex(ctx.chains)
        t = eta * ctx.contact[i]
        gminusone = eta / u + 3.0 * t / u^2 + 2.0 * t^2 / u^3
        ahc = ahc - ctx.chains[i] * log1p(gminusone)
    end
    C1 = inv(1.0 + ctx.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - ctx.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    I1 = ctx.a[7]
    I2 = ctx.b[7]
    for i in 6:-1:1
        I1 = I1 * eta + ctx.a[i]
        I2 = I2 * eta + ctx.b[i]
    end
    ahc - eta * (ctx.disp1 * I1 + ctx.disp2 * C1 * I2)
end

# Pressure and its derivative with respect to eta at fixed T and composition.
function pressure_eta(eta::Float64, ctx, T::Float64)
    aj = ares_eta(Jet{1}(eta, (1.0,), 0.0), ctx)
    Z = 1.0 + eta * aj.g[1]
    scale = R * T / ctx.c
    P = scale * eta * Z
    derivative = scale * (1.0 + 2.0 * eta * aj.g[1] + eta^2 * aj.h)
    all(isfinite, (P, Z, derivative)) ||
        error("Nonfinite EOS evaluation; parameters or density exceed the numerical range")
    P, Z, derivative
end

const ETA_MAX = 1.0 - 1.0e-6
const ETA_GRID = sort(unique(vcat(
    [0.0],
    exp.(range(log(1.0e-13), log(0.08), length=90)),
    collect(range(0.0005, ETA_MAX, length=400))
)))

function bisect(f, left, right; xtol=1.0e-13, ftol=0.0, maxiter=110)
    fl = f(left)
    fr = f(right)
    isfinite(fl) && isfinite(fr) || error("Nonfinite root bracket")
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) || error("Root is not bracketed")
    for iteration in 1:maxiter
        middle = (left + right) / 2.0
        fm = f(middle)
        isfinite(fm) || error("Nonfinite root residual")
        if abs(fm) <= ftol ||
           right - left <= xtol * max(1.0, abs(middle))
            return middle
        end
        if signbit(fm) == signbit(fl)
            left = middle
            fl = fm
        else
            right = middle
        end
    end
    (left + right) / 2.0
end

function extremum(f, left, right, minimize)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    sign = minimize ? 1.0 : -1.0
    c = right - ratio * (right - left)
    d = left + ratio * (right - left)
    fc = sign * f(c)
    fd = sign * f(d)
    for iteration in 1:65
        if fc < fd
            right = d
            d = c
            fd = fc
            c = right - ratio * (right - left)
            fc = sign * f(c)
        else
            left = c
            c = d
            fc = fd
            d = left + ratio * (right - left)
            fd = sign * f(d)
        end
    end
    (left + right) / 2.0
end

function deduplicate(values; tolerance=1.0e-11)
    sort!(values)
    result = Float64[]
    for value in values
        if isempty(result) || abs(value - result[end]) > tolerance
            push!(result, value)
        end
    end
    result
end

# Partition the isotherm into monotone intervals. Refinement of local slope
# extrema detects narrow negative-slope intervals close to a critical point.
function spinodals(ctx, T)
    f = eta -> pressure_eta(eta, ctx, T)[3]
    slopes = [f(eta) for eta in ETA_GRID]
    roots = Float64[]
    for i in 1:(length(ETA_GRID) - 1)
        if slopes[i] == 0.0
            push!(roots, ETA_GRID[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(roots, bisect(f, ETA_GRID[i], ETA_GRID[i + 1]))
        end
    end
    for i in 2:(length(ETA_GRID) - 1)
        dl, dc, dr = slopes[i - 1], slopes[i], slopes[i + 1]
        hidden_minimum = dc > 0.0 && dc < dl && dc < dr
        hidden_maximum = dc < 0.0 && dc > dl && dc > dr
        if hidden_minimum || hidden_maximum
            left, right = ETA_GRID[i - 1], ETA_GRID[i + 1]
            e = extremum(f, left, right, hidden_minimum)
            de = f(e)
            if signbit(de) != signbit(dl)
                push!(roots, bisect(f, left, e))
            end
            if signbit(de) != signbit(dr)
                push!(roots, bisect(f, e, right))
            end
        end
    end
    deduplicate(roots)
end

function solve_density(T, P, ctx, left, right)
    ideal_eta = P * ctx.c / (R * T)
    eta = left < ideal_eta < right ? ideal_eta : (left + right) / 2.0
    best_eta = eta
    best_error = Inf
    tolerance = max(1.0e-6, 5.0e-11 * P)
    for iteration in 1:110
        pe, ze, slope = pressure_eta(eta, ctx, T)
        residual = pe - P
        if abs(residual) < best_error
            best_eta, best_error = eta, abs(residual)
        end
        abs(residual) <= tolerance && return eta
        if residual > 0.0
            right = eta
        else
            left = eta
        end
        proposal = slope > 0.0 ? eta - residual / slope : NaN
        if !isfinite(proposal) || !(left < proposal < right)
            proposal = (left + right) / 2.0
        end
        proposal == eta && break
        eta = proposal
    end
    best_eta
end

function density_roots(T, P, ctx, points=spinodals(ctx, T))
    isfinite(ctx.c) && ctx.c > 0.0 ||
        error("Invalid packing-fraction conversion")
    bounds = vcat([0.0], points, [ETA_MAX])
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        left, right = bounds[i], bounds[i + 1]
        right > left || continue
        pressure_eta((left + right) / 2.0, ctx, T)[3] > 0.0 || continue
        pl = pressure_eta(left, ctx, T)[1]
        pr = pressure_eta(right, ctx, T)[1]
        if pl <= P <= pr
            eta = solve_density(T, P, ctx, left, right)
            pe, ze, slope = pressure_eta(eta, ctx, T)
            if eta > 0.0 && slope > 0.0 &&
               abs(pe - P) <= max(1.0e-4, 2.0e-8 * P)
                push!(roots, eta)
            end
        end
    end
    result = deduplicate(roots)
    isempty(result) &&
        error("No mechanically stable density root converged in 0 < eta < $ETA_MAX")
    result
end

function reduced_gibbs(eta, ctx, T, P)
    Z = P * ctx.c / (R * T * eta)
    ares_eta(eta, ctx) + Z - 1.0 - log(Z)
end

# Thermodynamic derivatives use molar density, temperature, and independent
# composition coordinates. The composition projection enforces extensivity.
function properties(T, rho, x, p, P)
    n = length(x)
    dimensions = Val(n + 2)
    rj = seed(rho, 1, dimensions)
    tj = seed(T, 2, dimensions)
    xj = [seed(x[i], i + 2, dimensions) for i in 1:n]
    ctx = context(tj, xj, p)
    eta = rj * ctx.c
    a = ares_eta(eta, ctx)
    # Use the target pressure to avoid loss of digits in dense, low-P Z.
    # The density solver separately verifies the EOS pressure residual.
    Z = P / (rho * R * T)
    Z > 0.0 && isfinite(Z) || error("A positive finite Z is required")
    projection = sum(x[i] * a.g[i + 2] for i in 1:n)
    lnphi = [a.v + Z - 1.0 + a.g[i + 2] - projection - log(Z)
             for i in 1:n]
    A = R * T * a.v
    U = -R * T^2 * a.g[2]
    H = U + R * T * (Z - 1.0)
    S = -R * (a.v + T * a.g[2])
    all(isfinite, (A, U, H, S)) && all(isfinite, lnphi) ||
        error("Nonfinite thermodynamic properties")
    (rho_mol_m3=rho, Z=Z, Ares_J_mol=A, Hres_J_mol=H,
     Sres_J_mol_K=S, Ures_J_mol=U, lnphi=lnphi, eta=eta.v)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Units are SI except
sigma_A, which is in angstrom. Zero density returns the vacuum limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    ctx = context(T, xx, p)
    eta = rho * ctx.c
    isfinite(eta) && 0.0 <= eta < 1.0 ||
        throw(ArgumentError("density must give 0 <= packing fraction < 1"))
    P, Z, slope = pressure_eta(eta, ctx, T)
    A = R * T * ares_eta(eta, ctx)
    isfinite(A) || error("Nonfinite residual Helmholtz energy")
    (P_Pa=P, Z=Z, Ares_J_mol=A, converged=true, eta=eta,
     dP_drho_Pa_m3_mol=slope * ctx.c, mechanically_stable=slope >= 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "stable", "vapor", or "liquid". Vapor/liquid select the smallest/largest
mechanically stable density root; stable minimizes homogeneous molar Gibbs
energy over those roots. This function does not perform a mixture flash.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = positive(P_Pa, "P_Pa")
    masses = vector_input(molar_mass_g_mol, length(xx), "molar_mass_g_mol";
                          strictly_positive=true)
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = String(phase)
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ctx = context(T, xx, p)
    roots = density_roots(T, P, ctx)
    if selection == "vapor"
        eta = first(roots)
    elseif selection == "liquid"
        eta = last(roots)
    else
        energies = [reduced_gibbs(e, ctx, T, P) for e in roots]
        eta = roots[argmin(energies)]
    end
    rho = eta / ctx.c
    result = properties(T, rho, xx, p, P)
    merge(result, (converged=true,
                   rho_kg_m3=rho * sum(xx .* masses) * 1.0e-3,
                   P_Pa=P, T_K=T, phase=selection,
                   density_root_count=length(roots)))
end

function single_component(p::Model, i)
    Model([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# A pure-fluid saturation calculation provides a useful mixture initializer
# and handles exact binary composition endpoints.
function saturation(T, p::Model)
    ctx = context(T, [1.0], p)
    points = spinodals(ctx, T)
    length(points) >= 2 || return nothing
    pmax = pressure_eta(points[1], ctx, T)[1]
    pmin = pressure_eta(points[2], ctx, T)[1]
    pmax > 0.0 && pmin < pmax || return nothing
    lower = pmin > 0.0 ?
            pmin + 1.0e-8 * (pmax - pmin) : pmax * 1.0e-14
    upper = pmax - 1.0e-8 * (pmax - max(pmin, 0.0))
    0.0 < lower < upper || return nothing
    function residual(logP)
        P = exp(logP)
        roots = density_roots(T, P, ctx, points)
        length(roots) >= 2 || error("Distinct saturation roots are absent")
        reduced_gibbs(last(roots), ctx, T, P) -
        reduced_gibbs(first(roots), ctx, T, P)
    end
    llo, lhi = log(lower), log(upper)
    flo, fhi = residual(llo), residual(lhi)
    signbit(flo) != signbit(fhi) || return nothing
    logP = bisect(residual, llo, lhi; ftol=2.0e-10)
    P = exp(logP)
    roots = density_roots(T, P, ctx, points)
    rhoL, rhoV = last(roots) / ctx.c, first(roots) / ctx.c
    difference = abs(residual(logP))
    difference < 1.0e-7 && rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
    (P_Pa=P, rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
     residual=difference)
end

function safe_saturation(T, p)
    try
        saturation(T, p)
    catch err
        if err isa ErrorException || err isa DomainError || err isa OverflowError
            nothing
        else
            rethrow()
        end
    end
end

function vapor_composition(q)
    if q >= 0.0
        e = exp(-q)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(q)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function bubble_residual(T, x, p, liquid_ctx, liquid_points, logP, q)
    P = exp(logP)
    isfinite(P) && P > 0.0 || return nothing
    y = vapor_composition(q)
    all(v -> v > 0.0, y) || return nothing
    liquid_roots = density_roots(T, P, liquid_ctx, liquid_points)
    vapor_ctx = context(T, y, p)
    vapor_roots = density_roots(T, P, vapor_ctx)
    rhoL = last(liquid_roots) / liquid_ctx.c
    rhoV = first(vapor_roots) / vapor_ctx.c
    # Exclude the trivial homogeneous solution above a phase boundary.
    rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
    l = properties(T, rhoL, x, p, P)
    v = properties(T, rhoV, y, p, P)
    residual = (log(x[1]) + l.lnphi[1] - log(y[1]) - v.lnphi[1],
                log(x[2]) + l.lnphi[2] - log(y[2]) - v.lnphi[2])
    all(isfinite, residual) || return nothing
    (r=residual, P=P, y=y, rhoL=rhoL, rhoV=rhoV)
end

function safe_bubble_residual(args...)
    try
        bubble_residual(args...)
    catch err
        if err isa ErrorException || err isa DomainError || err isa OverflowError
            nothing
        else
            rethrow()
        end
    end
end

function difference(current, plus, minus, h)
    if plus !== nothing && minus !== nothing
        ((plus.r[1] - minus.r[1]) / (2.0 * h),
         (plus.r[2] - minus.r[2]) / (2.0 * h))
    elseif plus !== nothing
        ((plus.r[1] - current.r[1]) / h,
         (plus.r[2] - current.r[2]) / h)
    elseif minus !== nothing
        ((current.r[1] - minus.r[1]) / h,
         (current.r[2] - minus.r[2]) / h)
    else
        nothing
    end
end

function bubble_trial(T, x, p, liquid_ctx, liquid_points, initial_P, initial_q)
    u = log(initial_P)
    q = clamp(initial_q, -700.0, 700.0)
    evaluate = (uu, qq) ->
        safe_bubble_residual(T, x, p, liquid_ctx, liquid_points, uu, qq)
    current = evaluate(u, q)
    current === nothing && return nothing
    for iteration in 1:65
        r1, r2 = current.r
        if max(abs(r1), abs(r2)) <= 1.0e-8
            return (P_Pa=current.P, y_vapor=current.y,
                    rho_liquid_mol_m3=current.rhoL,
                    rho_vapor_mol_m3=current.rhoV,
                    converged=true, iterations=iteration,
                    log_fugacity_residual=max(abs(r1), abs(r2)))
        end
        h = 1.0e-4
        col1 = difference(current, evaluate(u + h, q), evaluate(u - h, q), h)
        col2 = difference(current, evaluate(u, q + h), evaluate(u, q - h), h)
        (col1 === nothing || col2 === nothing) && return nothing
        j11, j21 = col1
        j12, j22 = col2
        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-13 * max(1.0, abs(j11 * j22) + abs(j12 * j21)) ||
            return nothing
        du = (-r1 * j22 + j12 * r2) / det
        dq = (j21 * r1 - j11 * r2) / det
        all(isfinite, (du, dq)) || return nothing
        scale = max(1.0, abs(du) / 2.0, abs(dq) / 4.0)
        du /= scale
        dq /= scale
        merit = r1^2 + r2^2
        accepted = false
        step = 1.0
        for backtrack in 1:20
            next_u = clamp(u + step * du, -650.0, 650.0)
            next_q = clamp(q + step * dq, -700.0, 700.0)
            candidate = evaluate(next_u, next_q)
            if candidate !== nothing &&
               candidate.r[1]^2 + candidate.r[2]^2 < merit
                u, q, current = next_u, next_q, candidate
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid fugacity equality. Only distinct liquid
and vapor densities are accepted. Failure returns converged=false and NaN
pressure/densities; exact composition endpoints use pure-fluid saturation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    vector_input(molar_mass_g_mol, 2, "molar_mass_g_mol"; strictly_positive=true)
    failed = (P_Pa=NaN, y_vapor=copy(x),
              rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
              converged=false,
              reason="No distinct vapor-liquid bubble point converged at this temperature and composition")
    pure = [safe_saturation(T, single_component(p, i)) for i in 1:2]
    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        sat = pure[i]
        sat === nothing && return failed
        return (P_Pa=sat.P_Pa, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
                converged=true, iterations=0,
                log_fugacity_residual=sat.residual)
    end
    liquid_ctx = context(T, x, p)
    liquid_points = spinodals(liquid_ctx, T)
    pressure_scale = R * T / liquid_ctx.c
    ps = Float64[]
    for i in 1:2
        if pure[i] !== nothing
            push!(ps, pure[i].P_Pa)
        else
            ci = context(T, [1.0], single_component(p, i)).c
            # A dimensional pressure scale and a cohesion-based initializer.
            # This is only a starting guess, never a saturation correlation.
            guess = (R * T / ci) *
                    exp(clamp(-4.0 * p.m[i] * p.epsilon[i] / T, -600.0, 0.0))
            push!(ps, guess)
        end
    end
    P0 = sum(x .* ps)
    q0 = log(x[1]) + log(ps[1]) - log(x[2]) - log(ps[2])
    minimum_liquid_pressure = 0.0
    if length(liquid_points) >= 2
        minimum_liquid_pressure =
            max(0.0, pressure_eta(last(liquid_points), liquid_ctx, T)[1])
    end
    floor_P = max(pressure_scale * 1.0e-12,
                  minimum_liquid_pressure * (1.0 + 1.0e-6))
    P0 = max(P0, floor_P)
    starts = Tuple{Float64,Float64}[(P0, q0)]
    for factor in (0.3, 3.0, 0.1, 10.0)
        push!(starts, (max(P0 * factor, floor_P), q0))
    end
    for y1 in (0.02, 0.1, 0.5, 0.9, 0.98)
        push!(starts, (P0, log(y1) - log1p(-y1)))
    end
    push!(starts, (P0, log(x[1]) - log(x[2])))
    for factor in (0.0001, 0.001, 0.01, 0.1)
        push!(starts, (max(pressure_scale * factor, floor_P), q0))
    end
    for (Pguess, qguess) in starts
        result = bubble_trial(T, x, p, liquid_ctx, liquid_points, Pguess, qguess)
        result !== nothing && return result
    end
    failed
end

end