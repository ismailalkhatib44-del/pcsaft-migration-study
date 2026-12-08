module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1, in ascending powers of eta.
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

# A small second-order forward differentiation algebra. All thermodynamic
# derivatives are taken from one Helmholtz expression, without differencing.
struct Jet{N}
    v::Float64
    g::NTuple{N,Float64}
    h::NTuple{N,NTuple{N,Float64}}
end

function variable(v::Real, ::Val{N}, index::Int=0) where {N}
    Jet{N}(Float64(v),
           ntuple(i -> i == index ? 1.0 : 0.0, N),
           ntuple(i -> ntuple(j -> 0.0, N), N))
end

Base.zero(a::Jet{N}) where {N} = variable(0.0, Val(N))

function Base.:+(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.v + b.v,
           ntuple(i -> a.g[i] + b.g[i], N),
           ntuple(i -> ntuple(j -> a.h[i][j] + b.h[i][j], N), N))
end

Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v + Float64(b), a.g, a.h)
Base.:+(a::Real, b::Jet) = b + a

function Base.:*(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.v * b.v,
           ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N),
           ntuple(i -> ntuple(j ->
               a.h[i][j] * b.v + a.g[i] * b.g[j] +
               a.g[j] * b.g[i] + a.v * b.h[i][j], N), N))
end

function Base.:*(a::Jet{N}, b::Real) where {N}
    c = Float64(b)
    Jet{N}(a.v * c,
           ntuple(i -> a.g[i] * c, N),
           ntuple(i -> ntuple(j -> a.h[i][j] * c, N), N))
end

Base.:*(a::Real, b::Jet) = b * a
Base.:-(a::Jet) = a * (-1.0)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function unary(a::Jet{N}, v, first, second) where {N}
    Jet{N}(Float64(v),
           ntuple(i -> first * a.g[i], N),
           ntuple(i -> ntuple(j ->
               first * a.h[i][j] + second * a.g[i] * a.g[j], N), N))
end

Base.inv(a::Jet) = unary(a, inv(a.v), -inv(a.v^2), 2.0 / a.v^3)
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return zero(a) + 1.0
    n == 1 && return a
    unary(a, a.v^n, n * a.v^(n - 1),
          n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    unary(a, v, v, v)
end

Base.log(a::Jet) = unary(a, log(a.v), inv(a.v), -inv(a.v^2))
Base.log1p(a::Jet) =
    unary(a, log1p(a.v), inv(1.0 + a.v), -inv((1.0 + a.v)^2))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    q = Float64(v)
    isfinite(q) && q > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    q
end

function parameter_vector(v, n, name; allow_zero=false)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$name must have length $n"))
    q = Float64.(v)
    good = allow_zero ?
        all(t -> isfinite(t) && t >= 0.0, q) :
        all(t -> isfinite(t) && t > 0.0, q)
    good || throw(ArgumentError(
        "$name must contain finite $(allow_zero ? "nonnegative" : "positive") values"))
    q
end

function prepare(T, x, m, sigma, epsilon, kij)
    temperature = positive_scalar(T, "temperature")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    composition = Float64.(x)
    all(t -> isfinite(t) && t >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(composition)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    composition ./= total

    segments = parameter_vector(m, n, "m")
    diameters = parameter_vector(sigma, n, "sigma_A")
    energies = parameter_vector(epsilon, n, "epsilon_K"; allow_zero=true)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be $n by $n"))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            abs(interactions[i, j] - interactions[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (interactions[i, j] + interactions[j, i]) / 2.0
            interactions[i, j] = v
            interactions[j, i] = v
        end
    end
    temperature, composition,
        Parameters(segments, diameters, energies, interactions)
end

# Context quantities may be ordinary numbers or Jets.
function context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k ->
        sum(x[i] * p.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    m0, m1, m2, m3 = moments
    f1 = (m0 - 1.0) / m0
    f2 = f1 * (m0 - 2.0) / m0
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    s1 = zero(T + m0)
    s2 = zero(T + m0)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end
    (
        scale=(pi / 6.0) * NUMBER_DENSITY_FACTOR * m3,
        mbar=m0,
        hs1=m1 * m2 / (m0 * m3),
        hs2=m2^3 / (m0 * m3^2),
        z2ratio=m2 / m3,
        m3=m3,
        d=d,
        chain=[x[i] * (p.m[i] - 1.0) for i in 1:n],
        ac=ac,
        bc=bc,
        s1=s1,
        s2=s2,
    )
end

function polynomial(coefficients, eta)
    v = coefficients[7]
    for i in 6:-1:1
        v = v * eta + coefficients[i]
    end
    v
end

# A.4, A.6, A.7, A.10-A.19. The moment-ratio form of A.6 has
# no division by density and retains the exact zero-density limit.
function helmholtz_eta(eta, c)
    u = 1.0 - eta
    ahs = 3.0 * c.hs1 * eta / u +
          c.hs2 * eta / u^2 +
          (c.hs2 - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    z2 = eta * c.z2ratio
    for i in eachindex(c.d)
        d = c.d[i]
        gminusone = eta / u + 1.5 * d * z2 / u^2 +
                    0.5 * d^2 * z2^2 / u^3
        ahc -= c.chain[i] * log1p(gminusone)
    end

    i1 = polynomial(c.ac, eta)
    i2 = polynomial(c.bc, eta)
    c1 = inv(1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u * (2.0 - eta))^2)
    number_density = 6.0 * eta / (pi * c.m3)
    adisp = -2.0 * pi * number_density * i1 * c.s1 -
             pi * number_density * c.mbar * c1 * i2 * c.s2
    ahc + adisp
end

function helmholtz(T, rho, x, p)
    c = context(T, x, p)
    helmholtz_eta(rho * c.scale, c)
end

function check_context(c)
    isfinite(c.scale) && c.scale > 0.0 ||
        throw(ArgumentError("parameters exceed the supported floating-point range"))
    nothing
end

function check_eta(eta)
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must satisfy 0 <= eta < pi/(3*sqrt(2))"))
    nothing
end

function pressure_eta(T, eta, c)
    a = helmholtz_eta(variable(eta, Val(1), 1), c)
    z = 1.0 + eta * a.g[1]
    slope = 1.0 + 2.0 * eta * a.g[1] + eta^2 * a.h[1][1]
    rho = eta / c.scale
    (P=rho * R * T * z, Z=z, a=a.v, slope=slope, rho=rho, eta=eta)
end

function derivatives(T, rho, x, p, ::Val{N}) where {N}
    tj = variable(T, Val(N), 1)
    rj = variable(rho, Val(N), 2)
    xj = [variable(x[i], Val(N), i + 2) for i in eachindex(x)]
    helmholtz(tj, rj, xj, p)
end

function thermo(T, rho, x, p)
    a = derivatives(T, rho, x, p, Val(length(x) + 2))
    zr = rho * a.g[2]
    z = 1.0 + zr
    weighted = sum(x[i] * a.g[i + 2] for i in eachindex(x))
    mu = [a.v + zr + a.g[i + 2] - weighted for i in eachindex(x)]
    slope = 1.0 + 2.0 * rho * a.g[2] + rho^2 * a.h[2][2]
    (P=R * T * rho * z, Z=z, a=a.v, jet=a, mu=mu,
     slope=slope, rho=rho)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Negative calculated
pressures and mechanically unstable states are permitted in this interface.
The exact zero-density limit is supported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, p = prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = context(T, composition, p)
    check_context(c)
    eta = rho * c.scale
    check_eta(eta)
    q = pressure_eta(T, eta, c)
    good = all(isfinite, (q.P, q.Z, q.a, q.slope))
    (
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=R * T * q.a,
        converged=good,
        eta=eta,
        dP_drho_J_mol=R * T * q.slope,
        mechanically_stable=q.slope > 0.0,
    )
end

function bisect(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) ||
        throw(ErrorException("nonfinite root bracket"))
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(ErrorException("root is not bracketed"))
    for iteration in 1:100
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    lo + (hi - lo) / 2.0
end

function golden_minimum(f, lo, hi)
    fraction = (sqrt(5.0) - 1.0) / 2.0
    a = hi - fraction * (hi - lo)
    b = lo + fraction * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:55
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - fraction * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + fraction * (hi - lo)
            fb = f(b)
        end
    end
    fa < fb ? (a, fa) : (b, fb)
end

# Partition an isotherm at its mechanical spinodals. Logarithmic sampling
# resolves the dilute region; minimization of shallow slope minima helps
# resolve closely spaced spinodals near a critical point.
function density_curve(T, x, p)
    c = context(T, x, p)
    check_context(c)
    upper = ETA_MAX * (1.0 - 1.0e-10)
    grid = vcat([0.0],
                exp.(range(log(1.0e-12), log(0.02), length=96)),
                collect(range(0.02, upper, length=481))[2:end])
    slope(e) = pressure_eta(T, e, c).slope
    values = [slope(e) for e in grid]
    all(isfinite, values) ||
        throw(ErrorException("nonfinite isotherm; parameters or temperature exceed numerical range"))
    stationary = Float64[]
    for i in 1:(length(grid) - 1)
        if values[i] == 0.0
            push!(stationary, grid[i])
        elseif signbit(values[i]) != signbit(values[i + 1])
            push!(stationary, bisect(slope, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if 0.0 < values[i] < 0.25 &&
           values[i] <= values[i - 1] && values[i] <= values[i + 1]
            e, s = golden_minimum(slope, grid[i - 1], grid[i + 1])
            if s < 0.0
                push!(stationary, bisect(slope, grid[i - 1], e))
                push!(stationary, bisect(slope, e, grid[i + 1]))
            end
        end
    end
    sort!(stationary)
    bounds = Float64[0.0]
    for e in stationary
        if 0.0 < e < upper && e - bounds[end] > 1.0e-13
            push!(bounds, e)
        end
    end
    push!(bounds, upper)
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        if slope((lo + hi) / 2.0) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    (c=c, intervals=intervals)
end

function solve_eta(T, P, c, lo, hi)
    pl = pressure_eta(T, lo, c).P
    ph = pressure_eta(T, hi, c).P
    tolerance = max(1.0e-8, 2.0e-11 * P)
    (P < pl - tolerance || P > ph + tolerance) && return nothing

    ideal = P * c.scale / (R * T)
    eta = lo < ideal < hi ? ideal : (lo + hi) / 2.0
    for iteration in 1:110
        q = pressure_eta(T, eta, c)
        residual = q.P - P
        if isfinite(residual) && abs(residual) <= tolerance && eta > 0.0
            return eta
        end
        isfinite(residual) || return nothing
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        trial = eta - residual * c.scale / (R * T * q.slope)
        if !(isfinite(trial) && lo < trial < hi)
            trial = lo + (hi - lo) / 2.0
        end
        if trial == eta
            return abs(residual) <= max(1.0e-7, 1.0e-9 * P) ? eta : nothing
        end
        eta = trial
    end
    nothing
end

function density_roots(T, P, curve)
    roots = Float64[]
    for (lo, hi) in curve.intervals
        eta = solve_eta(T, P, curve.c, lo, hi)
        if eta !== nothing
            q = pressure_eta(T, eta, curve.c)
            if q.slope > 0.0 && q.Z > 0.0 &&
               (isempty(roots) || abs(eta - roots[end]) > 1.0e-11)
                push!(roots, eta)
            end
        end
    end
    roots
end

function gibbs_reduced(q)
    q.a + q.Z - 1.0 - log(q.Z)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous density. `phase` is "vapor", "liquid", or "stable".
Stable selects the lowest Gibbs energy among mechanically stable density
roots at the specified composition; it does not perform a mixture flash.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal-gas reference
of the supplied public table. Sres_TP_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, p = prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = positive_scalar(P_Pa, "pressure")
    masses = parameter_vector(molar_mass_g_mol, length(composition), "molar_mass_g_mol")
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    curve = density_curve(T, composition, p)
    roots = density_roots(T, P, curve)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root found below the packing limit"))
    index = if branch == "vapor"
        1
    elseif branch == "liquid"
        length(roots)
    else
        argmin([gibbs_reduced(pressure_eta(T, eta, curve.c)) for eta in roots])
    end
    rho = roots[index] / curve.c.scale
    q = thermo(T, rho, composition, p)
    lnphi = q.mu .- log(q.Z)
    ares = R * T * q.a
    hres = R * T * (q.Z - 1.0 - T * q.jet.g[1])
    sres = R * (-q.a - T * q.jet.g[1])
    sres_tp = sres + R * log(q.Z)
    gres = R * T * gibbs_reduced(q)
    good = all(isfinite, (q.P, q.Z, ares, hres, sres, gres)) &&
           all(isfinite, lnphi) && q.slope > 0.0 &&
           abs(q.P - P) <= max(1.0e-6, 1.0e-8 * P)
    (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(composition .* masses) / 1000.0,
        P_Pa=q.P,
        Z=q.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Sres_TP_J_mol_K=sres_tp,
        Gres_J_mol=gres,
        lnphi=lnphi,
        converged=good,
        eta=roots[index],
        phase=branch,
        mechanically_stable=q.slope > 0.0,
        dP_drho_J_mol=R * T * q.slope,
        density_roots_mol_m3=roots ./ curve.c.scale,
    )
end

# Pure-component coexistence, also used to initialize binary calculations.
function saturation_pair(T, P, curve)
    length(curve.intervals) >= 2 || return nothing
    vlo, vhi = first(curve.intervals)
    llo, lhi = last(curve.intervals)
    ev = solve_eta(T, P, curve.c, vlo, vhi)
    el = solve_eta(T, P, curve.c, llo, lhi)
    (ev === nothing || el === nothing) && return nothing
    el - ev > 1.0e-8 || return nothing
    v = pressure_eta(T, ev, curve.c)
    l = pressure_eta(T, el, curve.c)
    (v.Z > 0.0 && l.Z > 0.0 && v.slope > 0.0 && l.slope > 0.0) ||
        return nothing
    residual = gibbs_reduced(l) - gibbs_reduced(v)
    isfinite(residual) || return nothing
    (P=P, liquid=l, vapor=v, residual=residual)
end

function saturation(T, curve)
    length(curve.intervals) >= 2 || return nothing
    vlo, vhi = first(curve.intervals)
    llo, lhi = last(curve.intervals)
    lower = max(0.0, pressure_eta(T, llo, curve.c).P)
    upper = min(pressure_eta(T, vhi, curve.c).P,
                pressure_eta(T, lhi, curve.c).P)
    isfinite(upper) && upper > lower && upper > 0.0 || return nothing
    low = max(upper * 1.0e-12, lower + (upper - lower) * 1.0e-10)
    high = upper - (upper - lower) * 1.0e-10
    low < high || return nothing

    previous = nothing
    previous_logp = 0.0
    for logp in range(log(low), log(high), length=65)
        q = saturation_pair(T, exp(logp), curve)
        q === nothing && continue
        if abs(q.residual) < 2.0e-10
            return q
        end
        if previous !== nothing && signbit(previous.residual) != signbit(q.residual)
            lo, hi = previous_logp, logp
            flo = previous.residual
            for iteration in 1:90
                mid = (lo + hi) / 2.0
                result = saturation_pair(T, exp(mid), curve)
                result === nothing && return nothing
                if abs(result.residual) < 2.0e-10
                    return result
                end
                if signbit(result.residual) == signbit(flo)
                    lo, flo = mid, result.residual
                else
                    hi = mid
                end
                if hi - lo < 2.0e-12
                    return abs(result.residual) < 1.0e-7 ? result : nothing
                end
            end
            return nothing
        end
        previous, previous_logp = q, logp
    end
    nothing
end

function logistic_pair(w)
    t = exp(-abs(w))
    if w >= 0.0
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    end
    [t / (1.0 + t), 1.0 / (1.0 + t)]
end

function mu_logrho_derivative(q, x)
    a = q.jet
    mixed = sum(x[i] * a.h[2][i + 2] for i in eachindex(x))
    [1.0 + q.rho * (2.0 * a.g[2] + q.rho * a.h[2][2] +
                    a.h[2][i + 2] - mixed) for i in eachindex(x)]
end

# Unknowns: log(rho_L), log(rho_V), log(y1/y2).
# Residuals: log(P_L/P_V), and the two total chemical-potential
# differences divided by RT. The ideal temperature terms cancel.
function bubble_values(T, x, p, u)
    all(isfinite, u) || return nothing
    (-650.0 < u[1] < 650.0 && -650.0 < u[2] < 650.0 &&
     -650.0 < u[3] < 650.0) || return nothing
    rho_l, rho_v = exp(u[1]), exp(u[2])
    y = logistic_pair(u[3])
    cl, cv = context(T, x, p), context(T, y, p)
    eta_l, eta_v = rho_l * cl.scale, rho_v * cv.scale
    (0.0 < eta_v < eta_l < ETA_MAX * (1.0 - 1.0e-10)) || return nothing
    l = thermo(T, rho_l, x, p)
    v = thermo(T, rho_v, y, p)
    (l.P > 0.0 && v.P > 0.0 && l.Z > 0.0 && v.Z > 0.0 &&
     l.slope > 0.0 && v.slope > 0.0) || return nothing
    all(isfinite, (l.P, v.P, l.slope, v.slope)) || return nothing

    f = [
        log(l.P) - log(v.P),
        u[1] - u[2] + log(x[1]) - log(y[1]) + l.mu[1] - v.mu[1],
        u[1] - u[2] + log(x[2]) - log(y[2]) + l.mu[2] - v.mu[2],
    ]
    all(isfinite, f) || return nothing

    J = zeros(3, 3)
    J[1, 1] = l.slope / l.Z
    J[1, 2] = -v.slope / v.Z
    a = v.jet
    art = a.h[2][3] - a.h[2][4]
    yproduct = y[1] * y[2]
    J[1, 3] = -rho_v * art * yproduct / v.Z
    dl, dv = mu_logrho_derivative(l, x), mu_logrho_derivative(v, y)
    weighted = sum(y[i] * (a.h[i + 2][3] - a.h[i + 2][4]) for i in 1:2)
    for i in 1:2
        J[i + 1, 1] = dl[i]
        J[i + 1, 2] = -dv[i]
        dmu = rho_v * art + a.h[i + 2][3] - a.h[i + 2][4] - weighted
        ideal_derivative = i == 1 ? y[2] : -y[1]
        J[i + 1, 3] = -dmu * yproduct - ideal_derivative
    end
    all(isfinite, J) || return nothing
    (f=f, J=J, liquid=l, vapor=v, y=y, eta_l=eta_l, eta_v=eta_v)
end

function bubble_newton(T, x, p, rho_l, rho_v, y)
    u = [log(rho_l), log(rho_v), log(y[1]) - log(y[2])]
    q = bubble_values(T, x, p, u)
    q === nothing && return nothing
    for iteration in 1:85
        residual = maximum(abs.(q.f))
        if residual < 2.0e-8
            separation = abs(u[1] - u[2]) + maximum(abs.(x .- q.y))
            if separation > 1.0e-6 && q.eta_l - q.eta_v > 1.0e-8
                return (
                    P_Pa=(q.liquid.P + q.vapor.P) / 2.0,
                    y_vapor=q.y ./ sum(q.y),
                    rho_liquid_mol_m3=q.liquid.rho,
                    rho_vapor_mol_m3=q.vapor.rho,
                    converged=true,
                    iterations=iteration,
                    equilibrium_residual=residual,
                )
            end
            return nothing
        end
        step = try
            -(q.J \ q.f)
        catch error
            if error isa LinearAlgebra.SingularException ||
               error isa LinearAlgebra.LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]), abs(step[2]) / 2.0, abs(step[3]) / 3.0)
        step ./= limiter
        accepted = false
        alpha = 1.0
        for backtrack in 1:24
            candidate_u = u .+ alpha .* step
            candidate = bubble_values(T, x, p, candidate_u)
            if candidate !== nothing
                candidate_residual = maximum(abs.(candidate.f))
                if candidate_residual < residual * (1.0 - 1.0e-4 * alpha) ||
                   candidate_residual < 2.0e-8
                    u, q = candidate_u, candidate
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function bubble_failure(message)
    (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        reason=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal vapor-liquid bubble point. A damped Newton
calculation enforces both chemical-potential equalities and pressure
equality, using analytic first and second Helmholtz derivatives.
Pure endpoints are treated by a separate saturation calculation.

Failure, including absence of a distinct vapor-liquid solution, returns
converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    parameter_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")
    liquid_curve = density_curve(T, x, p)

    if any(t -> t == 0.0, x)
        s = saturation(T, liquid_curve)
        s === nothing && return bubble_failure(
            "no distinct pure-component saturation solution found at this temperature")
        good = abs(s.liquid.P - s.vapor.P) <= max(1.0e-6, 2.0e-7 * s.P)
        return (
            P_Pa=s.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=s.liquid.rho,
            rho_vapor_mol_m3=s.vapor.rho,
            converged=good,
            iterations=0,
            equilibrium_residual=abs(s.residual),
        )
    end

    # Pure saturation pressures are initial estimates only. For a
    # supercritical component, use an EOS pressure scale instead.
    estimates = zeros(2)
    for i in 1:2
        unit = zeros(2)
        unit[i] = 1.0
        curve = density_curve(T, unit, p)
        s = saturation(T, curve)
        if s === nothing
            estimates[i] = max(
                abs(pressure_eta(T, 0.1, curve.c).P),
                0.1 * R * T / curve.c.scale)
        else
            estimates[i] = s.P
        end
    end
    base_pressure = sum(x .* estimates)
    isfinite(base_pressure) && base_pressure > 0.0 ||
        return bubble_failure("could not construct finite initial pressure estimates")
    initial_y = x .* estimates
    initial_y ./= sum(initial_y)

    seeds = Vector{Vector{Float64}}()
    push!(seeds, initial_y)
    push!(seeds, copy(x))
    for first_fraction in (0.999999, 0.99, 0.9, 0.5, 0.1, 0.01, 0.000001)
        push!(seeds, [first_fraction, 1.0 - first_fraction])
    end
    vapor_curves = [density_curve(T, y, p) for y in seeds]

    pressures = Float64[]
    for factor in (1.0, 0.5, 2.0, 0.2, 5.0, 0.05, 10.0, 0.01, 30.0)
        push!(pressures, base_pressure * factor)
    end
    append!(pressures, estimates)
    for (lo, hi) in liquid_curve.intervals
        lowp = pressure_eta(T, lo, liquid_curve.c).P
        if lowp > 0.0
            push!(pressures, lowp * 1.001)
            push!(pressures, lowp * 1.1)
        end
    end
    minimum_pressure = max(minimum(estimates) * 0.001, 1.0e-5)
    maximum_pressure = max(maximum(estimates) * 30.0, minimum_pressure * 100.0)
    append!(pressures, exp.(range(log(minimum_pressure),
                                 log(maximum_pressure), length=15)))

    for P in pressures
        isfinite(P) && P > 0.0 || continue
        liquid_roots = density_roots(T, P, liquid_curve)
        isempty(liquid_roots) && continue
        rho_l = last(liquid_roots) / liquid_curve.c.scale
        for j in eachindex(seeds)
            vapor_roots = density_roots(T, P, vapor_curves[j])
            isempty(vapor_roots) && continue
            rho_v = first(vapor_roots) / vapor_curves[j].c.scale
            result = bubble_newton(T, x, p, rho_l, rho_v, seeds[j])
            result !== nothing && return result
        end
    end
    bubble_failure("no distinct mechanically stable vapor-liquid bubble solution converged")
end

end