module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const MOL_TO_NUMBER_A3 = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_UPPER = ETA_MAX * (1.0 - 1.0e-9)

# Gross and Sadowski (2001), Table 1. Indices correspond to powers 0:6.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

# First derivatives in four independent coordinates and the second
# derivative in coordinate 2. The latter is density, or packing fraction
# when evaluating a fixed-composition pressure curve.
struct Jet
    v::Float64
    g::NTuple{4,Float64}
    h::Float64
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)

function seed(v::Real, k::Int)
    Jet(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, 4), 0.0)
end

function unary(a::Jet, v::Float64, fp::Float64, fpp::Float64)
    Jet(v, ntuple(i -> fp * a.g[i], 4),
        fp * a.h + fpp * a.g[2]^2)
end

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4), a.h + b.h)
Base.:-(a::Jet, b::Jet) =
    Jet(a.v - b.v, ntuple(i -> a.g[i] - b.g[i], 4), a.h - b.h)
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.g[i], 4), -a.h)

function Base.:*(a::Jet, b::Jet)
    Jet(a.v * b.v,
        ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4),
        a.h * b.v + 2.0 * a.g[2] * b.g[2] + a.v * b.h)
end

Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b

Base.:*(a::Jet, b::Real) =
    Jet(a.v * b, ntuple(i -> a.g[i] * b, 4), a.h * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    iv = inv(a.v)
    unary(a, iv, -iv^2, 2.0 * iv^3)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = Jet(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    unary(a, a.v^n, n * a.v^(n - 1),
          n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    unary(a, v, v, v)
end

Base.log(a::Jet) = unary(a, log(a.v), inv(a.v), -inv(a.v)^2)

function Base.log1p(a::Jet)
    d = inv(1.0 + a.v)
    unary(a, log1p(a.v), d, -d^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function positive_scalar(value, name)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(DomainError(value, "$name must be finite and positive"))
    v
end

function real_vector(value, name)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    result
end

function inputs(T, x, m, sigma, epsilon, mass, kij)
    temperature = positive_scalar(T, "temperature")
    mv = real_vector(m, "m")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("only one or two components are supported"))
    xv = real_vector(x, "x")
    sv = real_vector(sigma, "sigma_A")
    ev = real_vector(epsilon, "epsilon_K")
    wv = mass === nothing ? ones(n) : real_vector(mass, "molar_mass_g_mol")
    all(length(v) == n for v in (xv, sv, ev, wv)) ||
        throw(ArgumentError("all component vectors must have the same length"))
    for (name, v) in (("m", mv), ("sigma_A", sv),
                      ("epsilon_K", ev), ("molar_mass_g_mol", wv))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end
    all(t -> t >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xv)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xv ./= total
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have one row and column per component"))
    kv = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain only finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = value
            kv[j, i] = value
        end
    end
    s3 = zeros(n, n)
    energy = zeros(n, n)
    for i in 1:n, j in 1:n
        s3[i, j] = (0.5 * sv[i] + 0.5 * sv[j])^3
        energy[i, j] = sqrt(ev[i]) * sqrt(ev[j]) * (1.0 - kv[i, j])
    end
    all(isfinite, s3) && all(isfinite, energy) ||
        throw(ArgumentError("parameter magnitudes exceed numerical range"))
    temperature, xv, Model(mv, sv, ev, wv, kv, s3, energy)
end

function subset(p::Model, i::Int)
    Model([p.m[i]], [p.sigma[i]], [p.epsilon[i]], [p.mass[i]],
          zeros(1, 1), reshape([p.sigma3[i, i]], 1, 1),
          reshape([p.energy[i, i]], 1, 1))
end

# This routine deliberately does not normalize composition: its derivatives
# are the independent-composition derivatives required by Appendix A.33.
function prepare(T, x, p::Model)
    n = length(p.m)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    w = x[1] * p.m[1]
    m0 = w
    m1 = w * d[1]
    m2 = w * d[1]^2
    m3 = w * d[1]^3
    for i in 2:n
        w = x[i] * p.m[i]
        m0 += w
        m1 += w * d[i]
        m2 += w * d[i]^2
        m3 += w * d[i]^3
    end
    u = 1.0 - inv(m0)
    v = u * (1.0 - 2.0 / m0)
    a = [A0[i] + u * A1[i] + v * A2[i] for i in 1:7]
    b = [B0[i] + u * B1[i] + v * B2[i] for i in 1:7]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * p.m[i] * p.m[j] * p.sigma3[i, j]
        e = p.energy[i, j] / T
        s1 += weight * e
        s2 += weight * e^2
    end
    (mbar=m0, m3=m3, c12=m1 * m2 / (m0 * m3),
     c23=m2^3 / (m0 * m3^2), z2eta=m2 / m3,
     d=d, x=x, m=p.m, a=a, b=b, s1=s1, s2=s2)
end

function polynomial(c, eta)
    value = c[end]
    for i in (length(c) - 1):-1:1
        value = value * eta + c[i]
    end
    value
end

# Reduced residual Helmholtz energy, Ares/(N k T).
# The rearranged hard-sphere expression has no divisions by eta and
# remains differentiable at zero density.
function ares_eta(eta, c)
    q = 1.0 - eta
    ahs = 3.0 * c.c12 * eta / q +
          c.c23 * eta / q^2 +
          (c.c23 - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    z2 = c.z2eta * eta
    for i in eachindex(c.m)
        gm1 = eta / q +
              1.5 * c.d[i] * z2 / q^2 +
              0.5 * c.d[i]^2 * z2^2 / q^3
        ahc -= c.x[i] * (c.m[i] - 1.0) * log1p(gm1)
    end
    i1 = polynomial(c.a, eta)
    i2 = polynomial(c.b, eta)
    c1 = inv(1.0 +
             c.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (q * (2.0 - eta))^2)
    adisp = -12.0 * eta / c.m3 * i1 * c.s1 -
             6.0 * eta / c.m3 * c.mbar * c1 * i2 * c.s2
    ahc + adisp
end

density_scale(c) = 6.0 / (pi * MOL_TO_NUMBER_A3 * c.m3)

function full_thermo(T::Float64, rho::Float64, x, p::Model)
    tj = seed(T, 1)
    rj = seed(rho, 2)
    xj = [seed(x[i], i + 2) for i in eachindex(x)]
    c = prepare(tj, xj, p)
    eta = (pi / 6.0 * MOL_TO_NUMBER_A3) * rj * c.m3
    a = ares_eta(eta, c)
    z = 1.0 + rho * a.g[2]
    projection = sum(x[i] * a.g[i + 2] for i in eachindex(x))
    mu = [a.v + (z - 1.0) + a.g[i + 2] - projection
          for i in eachindex(x)]
    slope = 1.0 + 2.0 * rho * a.g[2] + rho^2 * a.h
    (a=a.v, z=z, aT=a.g[1], arho=a.g[2], slope=slope,
     eta=eta.v, mu=mu)
end

function finite_thermo(t)
    all(isfinite, (t.a, t.z, t.aT, t.arho, t.slope, t.eta)) &&
        all(isfinite, t.mu)
end

function curve(eta::Float64, T::Float64, c)
    a = ares_eta(seed(eta, 2), c)
    z = 1.0 + eta * a.g[2]
    slope = 1.0 + 2.0 * eta * a.g[2] + eta^2 * a.h
    pressure = R * T * density_scale(c) * eta * z
    (P=pressure, z=z, a=a.v, slope=slope)
end

const SCAN_GRID = sort!(unique!(vcat(
    [0.0],
    collect(exp.(range(log(1.0e-14), log(0.01); length=100))),
    collect(range(0.001, ETA_UPPER; length=850))
)))

function slope_root(T, c, lo, hi)
    flo = curve(lo, T, c).slope
    for iteration in 1:75
        mid = 0.5 * (lo + hi)
        fm = curve(mid, T, c).slope
        !isfinite(fm) && return mid
        if fm == 0.0 || hi - lo <= 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    0.5 * (lo + hi)
end

function minimum_slope(T, c, lo, hi)
    golden = (sqrt(5.0) - 1.0) / 2.0
    a = hi - golden * (hi - lo)
    b = lo + golden * (hi - lo)
    fa = curve(a, T, c).slope
    fb = curve(b, T, c).slope
    for iteration in 1:55
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - golden * (hi - lo)
            fa = curve(a, T, c).slope
        else
            lo = a
            a = b
            fa = fb
            b = lo + golden * (hi - lo)
            fb = curve(b, T, c).slope
        end
    end
    fa < fb ? (a, fa) : (b, fb)
end

function distinct_sorted(values; tolerance=1.0e-11)
    sort!(values)
    result = Float64[]
    for value in values
        if isempty(result) || abs(value - result[end]) > tolerance
            push!(result, value)
        end
    end
    result
end

function spinodals(T, c)
    slopes = [curve(eta, T, c).slope for eta in SCAN_GRID]
    result = Float64[]
    for i in 1:(length(SCAN_GRID) - 1)
        a, b = slopes[i], slopes[i + 1]
        if isfinite(a) && isfinite(b)
            a == 0.0 && push!(result, SCAN_GRID[i])
            if signbit(a) != signbit(b)
                push!(result, slope_root(T, c, SCAN_GRID[i], SCAN_GRID[i + 1]))
            end
        end
    end
    # Resolve narrow near-critical negative-slope intervals that can lie
    # entirely between adjacent ordinary grid points.
    for i in 2:(length(SCAN_GRID) - 1)
        s = slopes[i]
        if isfinite(s) && 0.0 < s < 0.1 &&
           s < slopes[i - 1] && s < slopes[i + 1]
            eta, sm = minimum_slope(T, c, SCAN_GRID[i - 1], SCAN_GRID[i + 1])
            if isfinite(sm) && sm < 0.0
                push!(result, slope_root(T, c, SCAN_GRID[i - 1], eta))
                push!(result, slope_root(T, c, eta, SCAN_GRID[i + 1]))
            end
        end
    end
    distinct_sorted(result)
end

pressure_tolerance(P) = max(1.0e-8, 1.0e-10 * abs(P))

function pressure_root(T, target, c, lo, hi)
    flo = curve(lo, T, c).P - target
    fhi = curve(hi, T, c).P - target
    tol = pressure_tolerance(target)
    all(isfinite, (flo, fhi)) || return (NaN, false)
    lo > 0.0 && abs(flo) <= tol && return (lo, true)
    abs(fhi) <= tol && return (hi, true)
    signbit(flo) == signbit(fhi) && return (NaN, false)
    eta = clamp(target / (R * T * density_scale(c)), lo, hi)
    !(lo < eta < hi) && (eta = 0.5 * (lo + hi))
    for iteration in 1:110
        current = curve(eta, T, c)
        f = current.P - target
        isfinite(f) || return (NaN, false)
        if abs(f) <= tol && eta > 0.0
            return (eta, true)
        end
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        derivative = R * T * density_scale(c) * current.slope
        trial = eta - f / derivative
        if !isfinite(trial) || !(lo < trial < hi)
            trial = 0.5 * (lo + hi)
        end
        if trial == eta
            break
        end
        eta = trial
    end
    residual = curve(eta, T, c).P - target
    eta, isfinite(residual) && abs(residual) <= 10.0 * tol && eta > 0.0
end

function density_roots(T, P, x, p)
    c = prepare(T, x, p)
    scale = density_scale(c)
    if !(isfinite(scale) && scale > 0.0)
        return Float64[], c
    end
    boundaries = vcat([0.0], spinodals(T, c), [ETA_UPPER])
    roots = Float64[]
    for i in 1:(length(boundaries) - 1)
        eta, ok = pressure_root(T, P, c, boundaries[i], boundaries[i + 1])
        if ok
            value = curve(eta, T, c)
            if value.z > 0.0 && value.slope > 1.0e-10 &&
               isfinite(value.P)
                push!(roots, eta)
            end
        end
    end
    distinct_sorted(roots; tolerance=1.0e-12), c
end

function pressure_failure(message)
    (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
     converged=false, message=message)
end

function state_failure(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at a specified molar density. Density may
be zero. A finite negative calculated pressure is returned as an EOS
value; `converged` does not imply mechanical or phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, p = inputs(T_K, x, m, sigma_A, epsilon_K, nothing, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho_mol_m3, "molar density must be finite and nonnegative"))
    c = prepare(T, xv, p)
    eta = rho / density_scale(c)
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(rho, "density lies outside the physical packing interval"))
    t = full_thermo(T, rho, xv, p)
    P = R * T * rho * t.z
    A = R * T * t.a
    finite_thermo(t) && isfinite(P) && isfinite(A) ||
        return pressure_failure("nonfinite EOS evaluation")
    (P_Pa=P, Z=t.z, Ares_J_mol=A, converged=true,
     mechanically_stable=t.slope > 0.0, message="ok")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root. `phase` is
"stable", "vapor", or "liquid". Stable selects minimum homogeneous
Gibbs energy; it does not perform a mixture flash.

Sres_J_mol_K uses the fixed-density ideal-gas reference represented
in the supplied public table. Sres_PT_J_mol_K uses an ideal gas at
the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, p = inputs(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    P = positive_scalar(P_Pa, "pressure")
    selector = string(phase)
    selector in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots, c = density_roots(T, P, xv, p)
    isempty(roots) &&
        return state_failure(length(xv), "no mechanically stable pressure root found")
    chosen = if selector == "vapor"
        first(roots)
    elseif selector == "liquid"
        last(roots)
    else
        gibbs = [begin
            t = curve(eta, T, c)
            t.a + (t.z - 1.0) - log(t.z)
        end for eta in roots]
        roots[argmin(gibbs)]
    end
    rho = density_scale(c) * chosen
    t = full_thermo(T, rho, xv, p)
    calculated_pressure = R * T * rho * t.z
    if !finite_thermo(t) || t.z <= 0.0 || t.slope <= 0.0 ||
       !isfinite(calculated_pressure) ||
       abs(calculated_pressure - P) > max(5.0e-6, 1.0e-8 * P)
        return state_failure(length(xv), "density root failed final pressure verification")
    end
    lnphi = t.mu .- log(t.z)
    A = R * T * t.a
    H = R * T * (-T * t.aT + (t.z - 1.0))
    S = R * (-T * t.aT - t.a)
    SPT = S + R * log(t.z)
    G = R * T * (t.a + (t.z - 1.0) - log(t.z))
    if !all(isfinite, (A, H, S, SPT, G)) || !all(isfinite, lnphi)
        return state_failure(length(xv), "nonfinite residual property")
    end
    mass_density = rho * sum(xv .* p.mass) * 1.0e-3
    (rho_mol_m3=rho, rho_mass_kg_m3=mass_density, P_Pa=calculated_pressure,
     Z=t.z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
     Sres_PT_J_mol_K=SPT, Gres_J_mol=G, lnphi=lnphi,
     converged=true, mechanically_stable=true,
     density_root_count=length(roots), message="ok")
end

softplus(q) = max(q, 0.0) + log1p(exp(-abs(q)))

function coexistence_eval(T, x, p, u, liquid_cache)
    n = length(x)
    length(u) == (n == 1 ? 2 : 3) || return nothing
    all(isfinite, u) || return nothing
    (-700.0 < u[1] < log(ETA_UPPER) &&
     -700.0 < u[2] < log(ETA_UPPER)) || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    if n == 1
        y = [1.0]
        logy = [0.0]
    else
        abs(u[3]) < 740.0 || return nothing
        logy = [-softplus(-u[3]), -softplus(u[3])]
        y = exp.(logy)
    end
    vapor_cache = prepare(T, y, p)
    rhoL = density_scale(liquid_cache) * etaL
    rhoV = density_scale(vapor_cache) * etaV
    all(isfinite, (rhoL, rhoV)) && rhoV > 0.0 &&
        rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    liquid = full_thermo(T, rhoL, x, p)
    vapor = full_thermo(T, rhoV, y, p)
    finite_thermo(liquid) && finite_thermo(vapor) || return nothing
    gap = log(rhoL) - log(rhoV)
    separation = min(1.0, gap)
    r = zeros(n + 1)
    r[1] = (rhoL * liquid.z - rhoV * vapor.z) /
           (sqrt(rhoL) * sqrt(rhoV) * separation)
    for i in 1:n
        r[i + 1] = (log(x[i]) - logy[i] + gap +
                    liquid.mu[i] - vapor.mu[i]) / separation
    end
    all(isfinite, r) || return nothing
    (r=r, rhoL=rhoL, rhoV=rhoV, etaL=etaL, etaV=etaV,
     PL=R * T * rhoL * liquid.z, PV=R * T * rhoV * vapor.z,
     y=y, liquid=liquid, vapor=vapor, gap=gap)
end

function acceptable_coexistence(e)
    e === nothing && return false
    all(isfinite, (e.PL, e.PV)) || return false
    e.PL > 0.0 && e.PV > 0.0 || return false
    e.gap > 1.0e-4 || return false
    e.liquid.slope > 1.0e-8 && e.vapor.slope > 1.0e-8 || return false
    maximum(abs.(e.r)) <= 2.0e-9 || return false
    abs(e.PL - e.PV) <= max(1.0e-5, 2.0e-8 * max(e.PL, e.PV))
end

function verify_branches(T, x, p, e)
    acceptable_coexistence(e) || return false
    P = 0.5 * (e.PL + e.PV)
    liquid_roots, lc = density_roots(T, P, x, p)
    vapor_roots, vc = density_roots(T, P, e.y, p)
    isempty(liquid_roots) && return false
    isempty(vapor_roots) && return false
    rl = density_scale(lc) * last(liquid_roots)
    rv = density_scale(vc) * first(vapor_roots)
    abs(rl - e.rhoL) <= 3.0e-5 * e.rhoL &&
        abs(rv - e.rhoV) <= 3.0e-5 * e.rhoV
end

function newton_coexistence(T, x, p, initial, liquid_cache)
    u = copy(initial)
    e = coexistence_eval(T, x, p, u, liquid_cache)
    e === nothing && return nothing
    for iteration in 1:85
        acceptable_coexistence(e) && return e
        r = e.r
        oldnorm = norm(r)
        isfinite(oldnorm) || return nothing
        n = length(u)
        J = zeros(n, n)
        for j in 1:n
            h = min(1.0e-3, 1.0e-5 * max(1.0, abs(u[j])))
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            ep = coexistence_eval(T, x, p, up, liquid_cache)
            em = coexistence_eval(T, x, p, um, liquid_cache)
            if ep !== nothing && em !== nothing
                J[:, j] = (ep.r - em.r) / (2.0 * h)
            elseif ep !== nothing
                J[:, j] = (ep.r - r) / h
            elseif em !== nothing
                J[:, j] = (r - em.r) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        advanced = false
        for regularization in (0.0, 1.0e-8, 1.0e-5, 1.0e-2, 1.0)
            direction = try
                if regularization == 0.0
                    -(J \ r)
                else
                    -((transpose(J) * J + regularization * I) \
                      (transpose(J) * r))
                end
            catch
                fill(NaN, n)
            end
            all(isfinite, direction) || continue
            largest = maximum(abs.(direction))
            largest > 2.5 && (direction .*= 2.5 / largest)
            for backtrack in 0:16
                alpha = 0.5^backtrack
                candidate = u + alpha * direction
                trial = coexistence_eval(T, x, p, candidate, liquid_cache)
                trial === nothing && continue
                if norm(trial.r) < oldnorm * (1.0 - 1.0e-4 * alpha)
                    u = candidate
                    e = trial
                    advanced = true
                    break
                end
            end
            advanced && break
        end
        advanced || return nothing
    end
    acceptable_coexistence(e) ? e : nothing
end

# Pure saturation uses the two outer monotonic density branches and a
# scalar chemical-potential equality in log pressure.
function saturation_value(T, P, c, stationary)
    ev, vok = pressure_root(T, P, c, 0.0, first(stationary))
    el, lok = pressure_root(T, P, c, last(stationary), ETA_UPPER)
    vok && lok && el > ev && ev > 0.0 || return nothing
    v = curve(ev, T, c)
    l = curve(el, T, c)
    l.slope > 0.0 && v.slope > 0.0 || return nothing
    f = l.a + l.z - v.a - v.z + log(el / ev)
    isfinite(f) || return nothing
    (f=f, etaL=el, etaV=ev)
end

function pure_coexistence(T, p)
    x = [1.0]
    c = prepare(T, x, p)
    stationary = spinodals(T, c)
    length(stationary) >= 2 || return nothing
    pmax = curve(first(stationary), T, c).P
    pmin = curve(last(stationary), T, c).P
    isfinite(pmax) && isfinite(pmin) && pmax > 0.0 || return nothing
    padding = 1.0e-10 * max(abs(pmin), abs(pmax), 1.0)
    lower = max(pmin + padding, pmax * 1.0e-14)
    upper = pmax - padding
    0.0 < lower < upper || return nothing
    previous = nothing
    previous_logp = NaN
    for lp in range(log(lower), log(upper); length=100)
        current = saturation_value(T, exp(lp), c, stationary)
        current === nothing && continue
        if abs(current.f) <= 1.0e-11
            u = [log(current.etaL), log(current.etaV)]
            e = coexistence_eval(T, x, p, u, c)
            acceptable_coexistence(e) && return e
        end
        if previous !== nothing && signbit(previous.f) != signbit(current.f)
            a, b = previous_logp, lp
            fa = previous.f
            best = current
            for iteration in 1:85
                mid = 0.5 * (a + b)
                value = saturation_value(T, exp(mid), c, stationary)
                value === nothing && return nothing
                best = value
                if abs(value.f) <= 1.0e-11 || b - a <= 1.0e-13
                    break
                end
                if signbit(value.f) == signbit(fa)
                    a = mid
                    fa = value.f
                else
                    b = mid
                end
            end
            u = [log(best.etaL), log(best.etaV)]
            e = coexistence_eval(T, x, p, u, c)
            if acceptable_coexistence(e)
                return e
            end
            polished = newton_coexistence(T, x, p, u, c)
            polished !== nothing && return polished
        end
        previous = current
        previous_logp = lp
    end
    nothing
end

function find_coexistence(T, x, p)
    if length(x) == 1
        e = pure_coexistence(T, p)
        return e !== nothing && verify_branches(T, x, p, e) ? e : nothing
    end
    c = prepare(T, x, p)
    stationary = spinodals(T, c)
    liquid_seeds = [0.42, 0.28, 0.56]
    if length(stationary) >= 2
        guess_pressure = R * T * density_scale(c) * 0.005
        eta, ok = pressure_root(T, guess_pressure, c, last(stationary), ETA_UPPER)
        if ok && 0.0 < eta < ETA_UPPER
            liquid_seeds[1] = eta
        end
    end
    logodds = log(x[1]) - log(x[2])
    volatility = (p.m[2] * p.epsilon[2] - p.m[1] * p.epsilon[1]) / T
    logits = [
        clamp(logodds + 4.0 * volatility, -735.0, 735.0),
        clamp(logodds + 2.0 * volatility, -735.0, 735.0),
        clamp(logodds + 8.0 * volatility, -735.0, 735.0),
        clamp(logodds + 3.0, -735.0, 735.0),
        clamp(logodds - 3.0, -735.0, 735.0)
    ]
    vapor_seeds = (0.003, 0.02, 0.0001, 0.08, 1.0e-7)
    for etaL in liquid_seeds, q in unique(logits), etaV in vapor_seeds
        initial = [log(etaL), log(etaV), q]
        e = newton_coexistence(T, x, p, initial, c)
        if e !== nothing && verify_branches(T, x, p, e)
            return e
        end
    end
    nothing
end

function bubble_failure(n, message)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find isothermal vapor-liquid coexistence for a specified liquid
composition. Binary endpoints and one-component calls use pure
saturation. A critical or unresolved solution returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = inputs(T_K, x_liquid, m, sigma_A, epsilon_K,
                     molar_mass_g_mol, kij)
    n = length(x)
    if n == 2 && any(t -> t == 0.0, x)
        i = argmax(x)
        pure = subset(p, i)
        e = find_coexistence(T, [1.0], pure)
        e === nothing &&
            return bubble_failure(n, "no resolved pure-endpoint coexistence found")
        y = copy(x)
    else
        e = find_coexistence(T, x, p)
        e === nothing &&
            return bubble_failure(n, "no verified, distinct vapor-liquid solution found")
        y = e.y ./ sum(e.y)
    end
    (P_Pa=0.5 * (e.PL + e.PV), y_vapor=y,
     rho_liquid_mol_m3=e.rhoL, rho_vapor_mol_m3=e.rhoV,
     converged=true, equilibrium_residual=maximum(abs.(e.r)),
     message="ok")
end

end