module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30

# Rows correspond to the three chain-length contributions; columns to eta^0:eta^6.
const A = (
    (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
     97.759208784, -159.59154087, 91.297774084),
    (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
     -65.255885330, 83.318680481, -33.746922930),
    (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
     -4.1302112531, 13.776631870, -8.6728470368))
const B = (
    (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
     26.855641363, 206.55133841, -355.60235612),
    (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
     192.67226447, -161.82646165, -165.20769346),
    (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
     -38.804430052, 93.626774077, -29.666905585))

# First-order forward differentiation, with coordinates (number density, T, x1, x2).
# This private type deliberately has no dependency on an external AD package.
struct Jet
    v::Float64
    d::NTuple{4,Float64}
end

jet(v::Real, j::Integer) = Jet(Float64(v), ntuple(i -> i == j ? 1.0 : 0.0, 4))
constant(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::Jet, b::Real) = a + constant(b)
Base.:+(a::Real, b::Jet) = constant(a) + b
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - constant(b)
Base.:-(a::Real, b::Jet) = constant(a) - b
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::Jet, b::Real) =
    Jet(a.v * b, ntuple(i -> a.d[i] * b, 4))
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) = begin
    v = a.v / b.v
    Jet(v, ntuple(i -> (a.d[i] - v * b.d[i]) / b.v, 4))
end
Base.:/(a::Jet, b::Real) =
    Jet(a.v / b, ntuple(i -> a.d[i] / b, 4))
Base.:/(a::Real, b::Jet) = constant(a) / b
Base.:^(a::Jet, p::Integer) = begin
    p == 0 && return constant(1.0)
    v = a.v^p
    f = p * a.v^(p - 1)
    Jet(v, ntuple(i -> f * a.d[i], 4))
end
Base.exp(a::Jet) = begin
    v = exp(a.v)
    Jet(v, ntuple(i -> v * a.d[i], 4))
end
Base.log(a::Jet) = Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::Jet) = Jet(log1p(a.v), ntuple(i -> a.d[i] / (1 + a.v), 4))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    q = Float64(v)
    isfinite(q) && q > 0 || throw(ArgumentError("$name must be finite and positive"))
    q
end

function vector_input(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    q = Float64.(collect(v))
    all(isfinite, q) || throw(ArgumentError("$name must contain finite values"))
    q
end

function inputs(x, m, sigma, epsilon, kij)
    xx = vector_input(x, "x")
    mm = vector_input(m, "m")
    ss = vector_input(sigma, "sigma_A")
    ee = vector_input(epsilon, "epsilon_K")
    nc = length(xx)
    nc in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(mm) == length(ss) == length(ee) == nc ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v > 0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    isfinite(total) && abs(total - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (nc, nc) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:nc
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):nc
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = kk[j, i] = v
        end
    end
    xx, Model(mm, ss, ee, kk)
end

function masses(v, nc)
    q = vector_input(v, "molar_mass_g_mol")
    length(q) == nc || throw(ArgumentError("molar masses have incorrect dimensions"))
    all(t -> t > 0, q) || throw(ArgumentError("molar masses must be positive"))
    q
end

"""
Dimensionless residual Helmholtz energy and total compressibility factor.
Internal number density n is molecules/angstrom^3. Composition derivatives
are taken without renormalizing x; their projection gives chemical potentials.
The density-factored hard-sphere formula remains regular as n approaches zero.
"""
function kernel(T, n, x, model::Model)
    nc = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:nc]
    M0 = 0.0
    M1 = 0.0
    M2 = 0.0
    M3 = 0.0
    for i in 1:nc
        w = x[i] * model.m[i]
        M0 += w
        M1 += w * d[i]
        M2 += w * d[i]^2
        M3 += w * d[i]^3
    end
    c = (pi / 6) * n
    eta = c * M3
    u = 1 - eta
    z2 = c * M2
    ahs = 3 * c * M1 * M2 / (M0 * u) +
          c * M2^3 / (M0 * M3 * u^2) +
          (M2^3 / (M0 * M3^2) - 1) * log1p(-eta)
    Zhs = eta / u + 3 * c * M1 * M2 / (M0 * u^2) +
          (3 - eta) * c^2 * M2^3 / (M0 * u^3)
    ahc = M0 * ahs
    Zhc = M0 * Zhs
    for i in 1:nc
        h = d[i] / 2
        g = 1 / u + 3 * h * z2 / u^2 + 2 * h^2 * z2^2 / u^3
        ndg = eta / u^2 +
              h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
              h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        ahc -= x[i] * (model.m[i] - 1) * log(g)
        Zhc -= x[i] * (model.m[i] - 1) * ndg / g
    end

    f1 = (M0 - 1) / M0
    f2 = f1 * (M0 - 2) / M0
    I1 = 0.0
    I2 = 0.0
    J1 = 0.0
    J2 = 0.0
    for k in 7:-1:1
        ai = A[1][k] + f1 * A[2][k] + f2 * A[3][k]
        bi = B[1][k] + f1 * B[2][k] + f2 * B[3][k]
        I1 = I1 * eta + ai
        I2 = I2 * eta + bi
        J1 = J1 * eta + k * ai
        J2 = J2 * eta + k * bi
    end
    C1 = 1 / (1 + M0 * (8 * eta - 2 * eta^2) / u^4 +
              (1 - M0) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (u^2 * (2 - eta)^2))
    C2 = -C1^2 * (
        M0 * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - M0) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u^3 * (2 - eta)^3))
    S1 = 0.0
    S2 = 0.0
    for i in 1:nc, j in 1:nc
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
              (1 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        S1 += w * eij
        S2 += w * eij^2
    end
    adisp = -2 * pi * n * I1 * S1 - pi * n * M0 * C1 * I2 * S2
    Zdisp = -2 * pi * n * J1 * S1 -
            pi * n * M0 * (C1 * J2 + C2 * eta * I2) * S2
    (a = ahc + adisp, Z = 1 + Zhc + Zdisp, eta = eta)
end

function packing_factor(T, x, model)
    s = 0.0
    for i in eachindex(x)
        d = model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
        s += x[i] * model.m[i] * d^3
    end
    pi / 6 * s
end

function pressure_eta(T, eta, x, model, fac)
    n = eta / fac
    q = kernel(T, n, x, model)
    R * T * n / NUMBER_DENSITY_FACTOR * q.Z
end

function pressure_slope(T, eta, x, model, fac)
    n = Jet(eta / fac, (1 / fac, 0.0, 0.0, 0.0))
    q = kernel(T, n, x, model)
    p = R * T / NUMBER_DENSITY_FACTOR * n * q.Z
    isfinite(p.v) && isfinite(p.d[1]) ||
        error("PC-SAFT pressure or derivative is nonfinite at the requested temperature")
    p.v, p.d[1]
end

function bisect(f, left, right; rtol = 2e-13, maxiter = 180)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) || error("Nonfinite root bracket")
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) || error("Root is not bracketed")
    for iteration in 1:maxiter
        mid = a + (b - a) / 2
        (mid == a || mid == b) && return mid
        fm = f(mid)
        isfinite(fm) || error("Nonfinite root residual")
        fm == 0 && return mid
        b - a <= rtol * max(abs(mid), 1e-300) && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    error("Bracketed root calculation did not converge")
end

# Locate a possible unresolved narrow extremum between adjacent grid intervals.
function golden_minimum(f, a, b)
    t = (sqrt(5.0) - 1) / 2
    c = b - t * (b - a)
    d = a + t * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:60
        if fc < fd
            b, d, fd = d, c, fc
            c = b - t * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + t * (b - a)
            fd = f(d)
        end
    end
    (a + b) / 2
end

function topology(T, x, model)
    fac = packing_factor(T, x, model)
    slope(e) = pressure_slope(T, e, x, model, fac)[2]
    grid = vcat([0.0],
                exp.(range(log(1e-12), log(0.02); length = 80)),
                collect(range(0.022, 0.98; length = 420)))
    ds = [slope(e) for e in grid]
    spins = Float64[]
    for i in 1:(length(grid) - 1)
        ds[i] == 0 && push!(spins, grid[i])
        if signbit(ds[i]) != signbit(ds[i + 1])
            push!(spins, bisect(slope, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if ds[i - 1] > 0 && ds[i] > 0 && ds[i + 1] > 0 &&
           ds[i] < ds[i - 1] && ds[i] < ds[i + 1]
            e = golden_minimum(slope, grid[i - 1], grid[i + 1])
            if slope(e) < 0
                push!(spins, bisect(slope, grid[i - 1], e))
                push!(spins, bisect(slope, e, grid[i + 1]))
            end
        elseif ds[i - 1] < 0 && ds[i] < 0 && ds[i + 1] < 0 &&
               ds[i] > ds[i - 1] && ds[i] > ds[i + 1]
            e = golden_minimum(t -> -slope(t), grid[i - 1], grid[i + 1])
            if slope(e) > 0
                push!(spins, bisect(slope, grid[i - 1], e))
                push!(spins, bisect(slope, e, grid[i + 1]))
            end
        end
    end
    sort!(spins)
    distinct = Float64[]
    for e in spins
        0 < e < 0.98 || continue
        if isempty(distinct) || abs(e - distinct[end]) > 1e-10
            push!(distinct, e)
        end
    end
    bounds = vcat([0.0], distinct, [0.98])
    pressures = [pressure_eta(T, e, x, model, fac) for e in bounds]
    (fac = fac, spins = distinct, bounds = bounds, pressures = pressures)
end

function rootset(T, P, x, model, top = nothing)
    tp = top === nothing ? topology(T, x, model) : top
    f(e) = pressure_eta(T, e, x, model, tp.fac) - P
    roots = Float64[]
    scale = R * T / (NUMBER_DENSITY_FACTOR * tp.fac)
    for i in 1:(length(tp.bounds) - 1)
        a, b = tp.bounds[i], tp.bounds[i + 1]
        fa, fb = tp.pressures[i] - P, tp.pressures[i + 1] - P
        e = if fa == 0
            a
        elseif fb == 0
            b
        elseif signbit(fa) != signbit(fb)
            bisect(f, a, b)
        else
            continue
        end
        e > 0 || continue
        p, dp = pressure_slope(T, e, x, model, tp.fac)
        dp >= -1e-10 * scale || continue
        rho = e / tp.fac / NUMBER_DENSITY_FACTOR
        q = kernel(T, rho * NUMBER_DENSITY_FACTOR, x, model)
        q.Z > 0 || continue
        abs(p - P) <= 2e-8 * max(P, R * T * rho) || continue
        if isempty(roots) || abs(rho - roots[end]) > 1e-9 * rho
            push!(roots, rho)
        end
    end
    isempty(roots) &&
        error("No mechanically stable density root was resolved below packing fraction 0.98")
    sort!(roots)
    roots
end

function state_at(T, rho, x, model)
    nj = jet(rho * NUMBER_DENSITY_FACTOR, 1)
    tj = jet(T, 2)
    xj = [jet(x[i], i + 2) for i in eachindex(x)]
    q = kernel(tj, nj, xj, model)
    a, Z = q.a.v, q.Z.v
    Z > 0 && isfinite(Z) && isfinite(a) ||
        error("Fugacity requires a finite state with positive compressibility")
    ax = [q.a.d[i + 2] for i in eachindex(x)]
    projection = sum(x[i] * ax[i] for i in eachindex(x))
    mu = [a + Z - 1 + ax[i] - projection for i in eachindex(x)]
    lnphi = mu .- log(Z)
    at = q.a.d[2]
    H = R * T * (-T * at + Z - 1)
    S = -R * (a + T * at)
    all(isfinite, lnphi) && isfinite(H) && isfinite(S) ||
        error("PC-SAFT thermodynamic derivatives are nonfinite")
    (rho_mol_m3 = rho, P_Pa = R * T * rho * Z, T_K = T,
     Z = Z, Ares_J_mol = R * T * a, Hres_J_mol = H,
     Sres_J_mol_K = S, lnphi = lnphi, mu_res_over_RT = mu,
     eta = q.eta.v, converged = true)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Negative model pressure
is returned if the supplied homogeneous density lies in such a region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "T_K")
    rho = positive_scalar(rho_mol_m3, "rho_mol_m3")
    xx, model = inputs(x, m, sigma_A, epsilon_K, kij)
    eta = rho * NUMBER_DENSITY_FACTOR * packing_factor(T, xx, model)
    0 < eta < 1 || throw(ArgumentError("density must give a packing fraction below one"))
    q = kernel(T, rho * NUMBER_DENSITY_FACTOR, xx, model)
    P = R * T * rho * q.Z
    av = R * T * q.a
    isfinite(P) && isfinite(q.Z) && isfinite(av) ||
        error("Fixed-density PC-SAFT calculation is nonfinite")
    (P_Pa = P, Z = q.Z, Ares_J_mol = av, eta = eta, converged = true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Vapor/liquid select the smallest/largest
mechanically stable density root. Stable minimizes homogeneous molar Gibbs
energy among those roots. It does not perform a composition-changing flash.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "T_K")
    P = positive_scalar(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, model = inputs(x, m, sigma_A, epsilon_K, kij)
    mass = masses(molar_mass_g_mol, length(xx))
    roots = rootset(T, P, xx, model)
    rho = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        g = [begin
                 q = kernel(T, r * NUMBER_DENSITY_FACTOR, xx, model)
                 q.a + q.Z - 1 - log(q.Z)
             end for r in roots]
        roots[argmin(g)]
    end
    q = state_at(T, rho, xx, model)
    merge(q, (rho_mass_kg_m3 = rho * sum(xx .* mass) / 1000,
              phase = phase, density_roots_mol_m3 = roots))
end

function reduced_g(T, rho, x, model)
    q = kernel(T, rho * NUMBER_DENSITY_FACTOR, x, model)
    q.a + q.Z - 1 - log(q.Z)
end

function saturation(T, x, model, top = nothing)
    tp = top === nothing ? topology(T, x, model) : top
    length(tp.spins) >= 2 ||
        error("No separate liquid and vapor branches exist at this temperature")
    pmax = pressure_eta(T, first(tp.spins), x, model, tp.fac)
    pmin = pressure_eta(T, last(tp.spins), x, model, tp.fac)
    pmax > max(0.0, pmin) ||
        error("Liquid and vapor pressure ranges do not overlap")
    span = pmax - max(0.0, pmin)
    lo = pmin > 0 ? pmin + 1e-9 * span : max(pmax * 1e-24, 1e-200)
    hi = pmax - 1e-9 * span
    function residual(u)
        rr = rootset(T, exp(u), x, model, tp)
        length(rr) >= 2 || error("Saturation trial has no distinct phase roots")
        reduced_g(T, last(rr), x, model) - reduced_g(T, first(rr), x, model)
    end
    us = collect(range(log(lo), log(hi); length = 100))
    previous = nothing
    bracket = nothing
    for u in us
        r = try
            residual(u)
        catch err
            err isa ErrorException || rethrow()
            continue
        end
        if r == 0
            bracket = (u, u)
            break
        elseif previous !== nothing && signbit(r) != signbit(previous[2])
            bracket = (previous[1], u)
            break
        end
        previous = (u, r)
    end
    bracket === nothing && error("Saturation fugacity equality was not bracketed")
    u = bracket[1] == bracket[2] ? bracket[1] :
        bisect(residual, bracket[1], bracket[2])
    P = exp(u)
    rr = rootset(T, P, x, model, tp)
    last(rr) > first(rr) * (1 + 1e-7) ||
        error("Saturation calculation reached indistinguishable phase densities")
    abs(residual(u)) < 1e-7 || error("Saturation fugacity residual is too large")
    (P_Pa = P, rho_liquid_mol_m3 = last(rr),
     rho_vapor_mol_m3 = first(rr))
end

logsum2(a, b) = max(a, b) + log1p(exp(min(a, b) - max(a, b)))

function vapor_composition(s)
    if s >= 0
        t = log1p(exp(-s))
        ly = (-t, -s - t)
    else
        t = log1p(exp(s))
        ly = (s - t, -t)
    end
    y = [exp(ly[1]), exp(ly[2])]
    y ./= sum(y)
    y, ly
end

function bubble_trial(T, x, model, u, s, top)
    isfinite(u) && isfinite(s) || error("Nonfinite bubble iterate")
    P = exp(u)
    isfinite(P) && P > 0 || error("Invalid bubble trial pressure")
    y, ly = vapor_composition(s)
    rl = last(rootset(T, P, x, model, top))
    rv = first(rootset(T, P, y, model))
    rl > rv * (1 + 1e-7) || error("Bubble trial has indistinguishable phase densities")
    l = state_at(T, rl, x, model)
    v = state_at(T, rv, y, model)
    r1 = log(x[1]) + l.lnphi[1] - ly[1] - v.lnphi[1]
    r2 = log(x[2]) + l.lnphi[2] - ly[2] - v.lnphi[2]
    (r1 = r1, r2 = r2, l = l, v = v, y = y, P = P)
end

function try_bubble(args...)
    try
        bubble_trial(args...)
    catch err
        (err isa ErrorException || err isa DomainError || err isa OverflowError) ||
            rethrow()
        nothing
    end
end

residual_norm(q) = max(abs(q.r1), abs(q.r2))

function jacobian_column(q, plus, minus, h)
    if plus !== nothing && minus !== nothing
        ((plus.r1 - minus.r1) / (2 * h), (plus.r2 - minus.r2) / (2 * h))
    elseif plus !== nothing
        ((plus.r1 - q.r1) / h, (plus.r2 - q.r2) / h)
    elseif minus !== nothing
        ((q.r1 - minus.r1) / h, (q.r2 - minus.r2) / h)
    else
        nothing
    end
end

function bubble_newton(T, x, model, u, s, top)
    for iteration in 1:45
        q = try_bubble(T, x, model, u, s, top)
        q === nothing && return nothing
        err = residual_norm(q)
        err < 3e-9 && return q
        h = 2e-4
        c1 = jacobian_column(q,
            try_bubble(T, x, model, u + h, s, top),
            try_bubble(T, x, model, u - h, s, top), h)
        c2 = jacobian_column(q,
            try_bubble(T, x, model, u, s + h, top),
            try_bubble(T, x, model, u, s - h, top), h)
        directions = Tuple{Float64,Float64}[]
        if c1 !== nothing && c2 !== nothing
            det = c1[1] * c2[2] - c1[2] * c2[1]
            if isfinite(det) && abs(det) > 1e-12
                du = (-q.r1 * c2[2] + q.r2 * c2[1]) / det
                ds = (-c1[1] * q.r2 + c1[2] * q.r1) / det
                isfinite(du) && isfinite(ds) && push!(directions, (du, ds))
            end
        end
        a1 = log(x[1]) + q.l.lnphi[1] - q.v.lnphi[1]
        a2 = log(x[2]) + q.l.lnphi[2] - q.v.lnphi[2]
        push!(directions, (logsum2(a1, a2), a1 - a2 - s))
        accepted = false
        for (du0, ds0) in directions
            scale = max(1.0, abs(du0) / 1.5, abs(ds0) / 3.0)
            du, ds = du0 / scale, ds0 / scale
            alpha = 1.0
            for backtrack in 1:18
                un, sn = u + alpha * du, s + alpha * ds
                trial = try_bubble(T, x, model, un, sn, top)
                if trial !== nothing &&
                   residual_norm(trial) < err * (1 - 1e-4 * alpha)
                    u, s = un, sn
                    accepted = true
                    break
                end
                alpha /= 2
            end
            accepted && break
        end
        accepted || return nothing
    end
    nothing
end

function add_seed!(seeds, T, P, rho, x, model)
    isfinite(P) && P > 0 || return
    q = state_at(T, rho, x, model)
    a1 = log(x[1]) + log(P) + q.lnphi[1]
    a2 = log(x[2]) + log(P) + q.lnphi[2]
    u, s = logsum2(a1, a2), a1 - a2
    if isfinite(u) && isfinite(s)
        for factor in (1.0, 0.5, 0.2, 0.05)
            push!(seeds, (u + log(factor), s))
        end
    end
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve binary isothermal bubble equilibrium using equal component fugacities.
Endpoint compositions reduce to pure-fluid saturation. A clear error is raised
when no distinct two-phase solution is resolved.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "T_K")
    x, model = inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses(molar_mass_g_mol, 2)
    top = topology(T, x, model)
    if x[1] == 0 || x[2] == 0
        sat = saturation(T, x, model, top)
        return merge(sat, (y_vapor = copy(x), converged = true,
                           fugacity_log_residual = 0.0))
    end

    seeds = Tuple{Float64,Float64}[]
    pscale = R * T / (NUMBER_DENSITY_FACTOR * top.fac)
    pmin = isempty(top.spins) ? 0.0 :
        pressure_eta(T, last(top.spins), x, model, top.fac)
    pstart = max(pscale * 1e-8, pmin > 0 ? pmin * (1 + 1e-5) : 0.0)
    try
        rho = last(rootset(T, pstart, x, model, top))
        add_seed!(seeds, T, pstart, rho, x, model)
    catch err
        (err isa ErrorException || err isa DomainError) || rethrow()
    end

    # Raoult-like initialization uses calculated pure saturations, never a table.
    ps = Float64[]
    for i in 1:2
        pure = Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
        p = try
            saturation(T, [1.0], pure).P_Pa
        catch err
            (err isa ErrorException || err isa DomainError) || rethrow()
            NaN
        end
        push!(ps, p)
    end
    if all(isfinite, ps)
        p = x[1] * ps[1] + x[2] * ps[2]
        s = log(x[1] * ps[1]) - log(x[2] * ps[2])
        pushfirst!(seeds, (log(p), s))
    end

    # Dense reference states also seed mixtures whose fixed-composition
    # isotherm has only one mechanically stable branch.
    for eta in (0.30, 0.40, 0.50)
        P = pressure_eta(T, eta, x, model, top.fac)
        rho = eta / top.fac / NUMBER_DENSITY_FACTOR
        try
            add_seed!(seeds, T, P, rho, x, model)
        catch err
            (err isa ErrorException || err isa DomainError) || rethrow()
        end
    end
    for (u, s) in seeds
        q = bubble_newton(T, x, model, u, s, top)
        if q !== nothing
            return (P_Pa = q.P, y_vapor = q.y,
                    rho_liquid_mol_m3 = q.l.rho_mol_m3,
                    rho_vapor_mol_m3 = q.v.rho_mol_m3,
                    converged = true, fugacity_log_residual = residual_norm(q))
        end
    end
    error("No distinct binary bubble point converged at T=$T K; " *
          "the mixture may be outside its two-phase region")
end

end # module TitanPCSAFT