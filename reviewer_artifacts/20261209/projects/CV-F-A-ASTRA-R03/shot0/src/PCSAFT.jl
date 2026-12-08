module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_MAX = ETA_LIMIT * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Index k corresponds to power k-1.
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

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# Small forward-mode differentiator. Directions are log(rho), log(T),
# x_1 and x_2. Composition directions are independent, not normalized.
struct Jet <: Real
    v::Float64
    d::NTuple{4,Float64}
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))
seed(v::Real, k::Int, scale::Real) =
    Jet(Float64(v), ntuple(j -> j == k ? Float64(scale) : 0.0, 4))

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, ntuple(j -> a.d[j] + b.d[j], 4))
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, ntuple(j -> -a.d[j], 4))
Base.:-(a::Jet, b::Jet) = Jet(a.v - b.v, ntuple(j -> a.d[j] - b.d[j], 4))
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = Jet(a) - b
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(j -> a.d[j] * b.v + a.v * b.d[j], 4))
Base.:*(a::Jet, b::Real) =
    Jet(a.v * Float64(b), ntuple(j -> a.d[j] * Float64(b), 4))
Base.:*(a::Real, b::Jet) = b * a
Base.inv(a::Jet) =
    Jet(inv(a.v), ntuple(j -> -a.d[j] / (a.v * a.v), 4))
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = Jet(a) * inv(b)
function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    v = a.v^n
    f = n * a.v^(n - 1)
    return Jet(v, ntuple(j -> f * a.d[j], 4))
end
function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, ntuple(j -> v * a.d[j], 4))
end
Base.log(a::Jet) = Jet(log(a.v), ntuple(j -> a.d[j] / a.v, 4))
Base.log1p(a::Jet) = Jet(log1p(a.v), ntuple(j -> a.d[j] / (1.0 + a.v), 4))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(v, name)
    q = Float64(v)
    isfinite(q) && q > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return q
end

function parameters(m, sigma, epsilon, kij)
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("m, sigma_A and epsilon_K must have equal lengths"))
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(q -> isfinite(q) && q > 0.0, v) ||
            throw(ArgumentError("$name entries must be finite and positive"))
    end
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            a = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = a
            kk[j, i] = a
        end
    end
    return Parameters(mm, ss, ee, kk)
end

function composition(x, n)
    xx = Float64.(collect(x))
    length(xx) == n || throw(DimensionMismatch("composition length must equal n"))
    all(q -> isfinite(q) && q >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    s = sum(xx)
    s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return xx ./ s
end

function masses(mw, n)
    v = Float64.(collect(mw))
    length(v) == n || throw(DimensionMismatch("molar mass length must equal n"))
    all(q -> isfinite(q) && q > 0.0, v) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return v
end

# Isothermal quantities independent of density.
struct Isotherm
    T::Float64
    x::Vector{Float64}
    p::Parameters
    d::Vector{Float64}
    mbar::Float64
    ratio1::Float64
    ratio2::Float64
    s2_over_s3::Float64
    packing::Float64
    S1::Float64
    S2::Float64
    a::NTuple{7,Float64}
    b::NTuple{7,Float64}
end

function isotherm(T::Float64, x::Vector{Float64}, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)) for i in 1:n]
    s = [sum(x[i] * p.m[i] * d[i]^k for i in 1:n) for k in 0:3]
    mb = s[1]
    u = (mb - 1.0) / mb
    v = u * (mb - 2.0) / mb
    ac = ntuple(k -> A0[k] + u * A1[k] + v * A2[k], 7)
    bc = ntuple(k -> B0[k] + u * B1[k] + v * B2[k], 7)
    S1 = 0.0
    S2 = 0.0
    for i in 1:n, j in 1:n
        sig = 0.5 * (p.sigma[i] + p.sigma[j])
        e = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        S1 += w * e
        S2 += w * e^2
    end
    packing = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s[4]
    all(isfinite, (mb, packing, S1, S2)) && packing > 0.0 ||
        throw(ArgumentError("parameters exceed the finite numerical domain"))
    return Isotherm(T, copy(x), p, d, mb,
                    3.0 * s[2] * s[3] / (s[1] * s[4]),
                    s[3]^3 / (s[1] * s[4]^2),
                    s[3] / s[4], packing, S1, S2, ac, bc)
end

pressure_scale(c::Isotherm) = R * c.T / c.packing

# Analytic Helmholtz energy and pressure, A.4-A.31.
# Moment ratios remove divisions by number density, including at rho=0.
function az(c::Isotherm, eta::Float64)
    u = 1.0 - eta
    z2 = eta * c.s2_over_s3
    ahs = c.ratio1 * eta / u +
          c.ratio2 * eta / u^2 +
          (c.ratio2 - 1.0) * log1p(-eta)
    zhs = eta / u + c.ratio1 * eta / u^2 +
          c.ratio2 * eta^2 * (3.0 - eta) / u^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        t = 0.5 * c.d[i]
        gm1 = eta / u + t * 3.0 * z2 / u^2 + t^2 * 2.0 * z2^2 / u^3
        rdg = eta / u^2 +
              t * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
              t^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        w = c.x[i] * (c.p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rdg / (1.0 + gm1)
    end
    I1 = 0.0
    I2 = 0.0
    J1 = 0.0
    J2 = 0.0
    for k in 7:-1:1
        I1 = I1 * eta + c.a[k]
        I2 = I2 * eta + c.b[k]
        J1 = J1 * eta + k * c.a[k]
        J2 = J2 * eta + k * c.b[k]
    end
    h1 = (8.0 * eta - 2.0 * eta^2) / u^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u * (2.0 - eta))^2
    C1 = inv(1.0 + c.mbar * h1 + (1.0 - c.mbar) * h2)
    C2 = -C1^2 * (
        c.mbar * (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5 +
        (1.0 - c.mbar) * (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
        (u * (2.0 - eta))^3)
    rn = eta / c.packing * NUMBER_DENSITY_FACTOR
    ad = -2.0 * pi * rn * I1 * c.S1 -
         pi * rn * c.mbar * C1 * I2 * c.S2
    zd = -2.0 * pi * rn * J1 * c.S1 -
         pi * rn * c.mbar * (C1 * J2 + C2 * eta * I2) * c.S2
    return (a = ahc + ad, Z = 1.0 + zhc + zd)
end

# Generic energy expression differentiated for caloric and chemical properties.
# The unconstrained x derivatives include the explicit chain-weight derivative.
function energy(T, rho, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)) for i in 1:n]
    s = [sum(x[i] * p.m[i] * d[i]^k for i in 1:n) for k in 0:3]
    mb = s[1]
    rn = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * rn * s[4]
    z2 = (pi / 6.0) * rn * s[3]
    u = 1.0 - eta
    r1 = 3.0 * s[2] * s[3] / (s[1] * s[4])
    r2 = s[3]^3 / (s[1] * s[4]^2)
    ahs = r1 * eta / u + r2 * eta / u^2 + (r2 - 1.0) * log1p(-eta)
    ahc = mb * ahs
    for i in 1:n
        t = d[i] / 2.0
        gm1 = eta / u + t * 3.0 * z2 / u^2 + t^2 * 2.0 * z2^2 / u^3
        ahc -= x[i] * (p.m[i] - 1.0) * log1p(gm1)
    end
    h1 = (8.0 * eta - 2.0 * eta^2) / u^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u * (2.0 - eta))^2
    C1 = inv(1.0 + mb * h1 + (1.0 - mb) * h2)
    v1 = (mb - 1.0) / mb
    v2 = v1 * (mb - 2.0) / mb
    I1 = zero(T + rho + x[1])
    I2 = zero(I1)
    for k in 7:-1:1
        I1 = I1 * eta + A0[k] + v1 * A1[k] + v2 * A2[k]
        I2 = I2 * eta + B0[k] + v1 * B1[k] + v2 * B2[k]
    end
    S1 = zero(I1)
    S2 = zero(I1)
    for i in 1:n, j in 1:n
        sig = 0.5 * (p.sigma[i] + p.sigma[j])
        e = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        S1 += w * e
        S2 += w * e^2
    end
    return ahc - 2.0 * pi * rn * I1 * S1 -
           pi * rn * mb * C1 * I2 * S2
end

reduced_pressure(c::Isotherm, eta::Float64) = eta * az(c, eta).Z

function pressure_slope(c::Isotherm, eta::Float64)
    h = min(1.0e-6, max(1.0e-9, abs(eta) * 1.0e-4))
    if eta <= h
        return (reduced_pressure(c, eta + h) - reduced_pressure(c, eta)) / h
    elseif eta + h >= ETA_MAX
        return (reduced_pressure(c, eta) - reduced_pressure(c, eta - h)) / h
    end
    return (reduced_pressure(c, eta + h) - reduced_pressure(c, eta - h)) / (2.0 * h)
end

function bisect(f, lo::Float64, hi::Float64, flo::Float64, fhi::Float64)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root interval does not bracket a sign change"))
    for iteration in 1:100
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite value during root refinement"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return lo + 0.5 * (hi - lo)
end

const ETA_GRID = vcat(
    [0.0],
    collect(10.0 .^ range(-14.0, log10(0.025); length = 90)),
    collect(range(0.026, ETA_MAX; length = 550))
)

# Add refined turning points so pressure roots close to spinodals are retained.
function pressure_curve(c::Isotherm)
    rows = [(eta, reduced_pressure(c, eta)) for eta in ETA_GRID]
    all(row -> isfinite(row[2]), rows) ||
        throw(ConvergenceError("nonfinite isotherm in the allowed packing interval"))
    extras = Tuple{Float64,Float64}[]
    for i in 2:(length(rows) - 1)
        dl = rows[i][2] - rows[i - 1][2]
        dr = rows[i + 1][2] - rows[i][2]
        if dl * dr < 0.0
            lo = rows[i - 1][1]
            hi = rows[i + 1][1]
            sl = pressure_slope(c, lo)
            sh = pressure_slope(c, hi)
            if isfinite(sl) && isfinite(sh) && signbit(sl) != signbit(sh)
                e = bisect(t -> pressure_slope(c, t), lo, hi, sl, sh)
                push!(extras, (e, reduced_pressure(c, e)))
            end
        end
    end
    append!(rows, extras)
    sort!(rows; by = first)
    return rows
end

function add_root!(roots::Vector{Float64}, e::Float64, c::Isotherm)
    e > 0.0 && pressure_slope(c, e) > 0.0 || return roots
    if isempty(roots) || abs(e - roots[end]) > 1.0e-9 * max(e, 1.0e-12)
        push!(roots, e)
    end
    return roots
end

function density_roots(c::Isotherm, P::Float64, curve = nothing)
    rows = curve === nothing ? pressure_curve(c) : curve
    target = P / pressure_scale(c)
    roots = Float64[]
    for i in 1:(length(rows) - 1)
        lo, plo = rows[i]
        hi, phi = rows[i + 1]
        fl = plo - target
        fh = phi - target
        fl == 0.0 && add_root!(roots, lo, c)
        if signbit(fl) != signbit(fh) && fl != 0.0 && fh != 0.0
            e = bisect(t -> reduced_pressure(c, t) - target, lo, hi, fl, fh)
            add_root!(roots, e, c)
        end
        fh == 0.0 && add_root!(roots, hi, c)
    end
    return roots
end

function thermo(c::Isotherm, eta::Float64)
    rho = eta / c.packing
    xx = [seed(c.x[i], i + 2, 1.0) for i in eachindex(c.x)]
    a = energy(seed(c.T, 2, c.T), seed(rho, 1, rho), xx, c.p)
    Z = az(c, eta).Z
    isfinite(a.v) && all(isfinite, a.d) && isfinite(Z) && Z > 0.0 ||
        throw(ConvergenceError("nonfinite thermodynamic derivative or nonpositive Z"))
    zr = Z - 1.0
    avx = sum(c.x[i] * a.d[i + 2] for i in eachindex(c.x))
    lnphi = [a.v + zr + a.d[i + 2] - avx - log(Z) for i in eachindex(c.x)]
    A = R * c.T * a.v
    H = R * c.T * (zr - a.d[2])
    S = -R * (a.v + a.d[2])
    return (
        rho_mol_m3 = rho,
        Z = Z,
        P_Pa = rho * R * c.T * Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        Sres_TP_J_mol_K = S + R * log(Z),
        Ures_J_mol = -R * c.T * a.d[2],
        Gres_J_mol = R * c.T * (a.v + zr - log(Z)),
        lnphi = lnphi,
        phi = exp.(lnphi),
        eta = eta
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Homogeneous PC-SAFT pressure and residual molar Helmholtz energy.
Zero density is accepted and returns the ideal-gas limit. Densities above
the hard-sphere packing bound are rejected. Negative calculated pressures
are retained for mechanically unstable or stretched homogeneous states.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = parameters(m, sigma_A, epsilon_K, kij)
    xx = composition(x, length(p.m))
    c = isotherm(T, xx, p)
    eta = rho * c.packing
    eta < ETA_LIMIT || throw(ArgumentError("density exceeds the hard-sphere packing bound"))
    v = az(c, eta)
    P = rho * R * T * v.Z
    A = R * T * v.a
    all(isfinite, (P, A, v.Z)) ||
        throw(ConvergenceError("nonfinite fixed-density result"))
    return (P_Pa = P, Z = v.Z, Ares_J_mol = A, eta = eta, converged = true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid choose the lowest/highest mechanically stable density root.
Stable chooses the lowest homogeneous molar Gibbs energy at the supplied x.

Sres_J_mol_K uses an ideal gas at the same T and density, matching the
supplied public table. Sres_TP_J_mol_K supplies the same-T,P alternative.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "temperature")
    P = positive_scalar(P_Pa, "pressure")
    p = parameters(m, sigma_A, epsilon_K, kij)
    xx = composition(x, length(p.m))
    mw = masses(molar_mass_g_mol, length(p.m))
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = isotherm(T, xx, p)
    roots = density_roots(c, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root in the packing interval"))
    idx = 1
    if ph == "liquid"
        idx = length(roots)
    elseif ph == "stable"
        scores = map(roots) do e
            v = az(c, e)
            v.Z > 0.0 ? v.a + v.Z - 1.0 - log(v.Z) : Inf
        end
        idx = argmin(scores)
    end
    s = thermo(c, roots[idx])
    abs(s.P_Pa - P) <= max(1.0e-3, 1.0e-8 * P) ||
        throw(ConvergenceError("density root failed the pressure closure check"))
    return merge(s, (
        rho_mass_kg_m3 = s.rho_mol_m3 * sum(xx .* mw) / 1000.0,
        pressure_residual = (s.P_Pa - P) / P,
        requested_phase = ph,
        n_density_roots = length(roots),
        converged = true
    ))
end

function logsum2(a::Float64, b::Float64)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function composition_from_logit(q::Float64)
    if q >= 0.0
        t = exp(-q)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(q)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

# Two log fugacity equations at a common trial pressure. Phase densities
# are solved independently at each evaluation; no density is extrapolated.
function bubble_evaluation(cL::Isotherm, curveL, logP::Float64, q::Float64)
    isfinite(logP) && isfinite(q) && abs(q) < 700.0 || return nothing
    -690.0 < logP < 690.0 || return nothing
    P = exp(logP)
    y = composition_from_logit(q)
    all(v -> v > 0.0 && isfinite(v), y) || return nothing
    rL = density_roots(cL, P, curveL)
    isempty(rL) && return nothing
    cV = isotherm(cL.T, y, cL.p)
    rV = density_roots(cV, P)
    isempty(rV) && return nothing
    eL = rL[end]
    eV = rV[1]
    rhoL = eL / cL.packing
    rhoV = eV / cV.packing
    rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
    L = thermo(cL, eL)
    V = thermo(cV, eV)
    max(abs(L.P_Pa - P), abs(V.P_Pa - P)) <= max(0.002, 2.0e-8 * P) ||
        return nothing
    f = (log(cL.x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
         log(cL.x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2])
    all(isfinite, f) || return nothing
    return (P = P, q = q, y = y, L = L, V = V, f = f)
end

residual_norm(e) = max(abs(e.f[1]), abs(e.f[2]))

function newton_bubble(cL::Isotherm, curveL, logP::Float64, q::Float64)
    e = bubble_evaluation(cL, curveL, logP, q)
    e === nothing && return nothing
    for iteration in 1:65
        norm0 = residual_norm(e)
        norm0 < 3.0e-9 && return e
        h = 1.0e-4
        columns = Tuple{Float64,Float64}[]
        for j in 1:2
            ep = bubble_evaluation(cL, curveL,
                                   logP + (j == 1 ? h : 0.0),
                                   q + (j == 2 ? h : 0.0))
            em = bubble_evaluation(cL, curveL,
                                   logP - (j == 1 ? h : 0.0),
                                   q - (j == 2 ? h : 0.0))
            if ep !== nothing && em !== nothing
                push!(columns, ((ep.f[1] - em.f[1]) / (2.0 * h),
                                (ep.f[2] - em.f[2]) / (2.0 * h)))
            elseif ep !== nothing
                push!(columns, ((ep.f[1] - e.f[1]) / h,
                                (ep.f[2] - e.f[2]) / h))
            elseif em !== nothing
                push!(columns, ((e.f[1] - em.f[1]) / h,
                                (e.f[2] - em.f[2]) / h))
            else
                return nothing
            end
        end
        j11, j21 = columns[1]
        j12, j22 = columns[2]
        det = j11 * j22 - j12 * j21
        isfinite(det) && abs(det) > 1.0e-13 || return nothing
        dp = (-e.f[1] * j22 + j12 * e.f[2]) / det
        dq = (j21 * e.f[1] - j11 * e.f[2]) / det
        scale = max(1.0, abs(dp) / 1.0, abs(dq) / 3.0)
        dp /= scale
        dq /= scale
        accepted = false
        alpha = 1.0
        for trial in 1:22
            pn = logP + alpha * dp
            qn = q + alpha * dq
            en = bubble_evaluation(cL, curveL, pn, qn)
            if en !== nothing && residual_norm(en) < norm0 * (1.0 - 1.0e-4 * alpha)
                logP = pn
                q = qn
                e = en
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return residual_norm(e) < 2.0e-8 ? e : nothing
end

# At fixed P, converge the incipient-vapor composition. Its normalization
# residual is a scalar bubble-pressure equation.
function incipient(cL::Isotherm, curveL, P::Float64, initial_q = nothing)
    rL = density_roots(cL, P, curveL)
    isempty(rL) && return nothing
    L = thermo(cL, rL[end])
    w1 = log(cL.x[1]) + L.lnphi[1]
    w2 = log(cL.x[2]) + L.lnphi[2]
    q = initial_q === nothing ? w1 - w2 : Float64(initial_q)
    for iteration in 1:160
        isfinite(q) && abs(q) < 700.0 || return nothing
        y = composition_from_logit(q)
        cV = isotherm(cL.T, y, cL.p)
        rV = density_roots(cV, P)
        isempty(rV) && return nothing
        V = thermo(cV, rV[1])
        L.rho_mol_m3 > V.rho_mol_m3 * (1.0 + 1.0e-5) || return nothing
        t1 = w1 - V.lnphi[1]
        t2 = w2 - V.lnphi[2]
        qt = t1 - t2
        if abs(qt - q) < 2.0e-10
            return (logP = log(P), q = qt, f = logsum2(t1, t2))
        end
        q += 0.65 * (qt - q)
    end
    return nothing
end

function bracket_bubble(cL::Isotherm, curveL, lo, hi)
    signbit(lo.f) != signbit(hi.f) || return nothing
    for iteration in 1:70
        lp = 0.5 * (lo.logP + hi.logP)
        q = 0.5 * (lo.q + hi.q)
        mid = incipient(cL, curveL, exp(lp), q)
        mid === nothing && return nothing
        if abs(mid.f) < 1.0e-8 || abs(hi.logP - lo.logP) < 1.0e-10
            out = newton_bubble(cL, curveL, mid.logP, mid.q)
            out !== nothing && return out
            out = bubble_evaluation(cL, curveL, mid.logP, mid.q)
            return out !== nothing && residual_norm(out) < 2.0e-8 ? out : nothing
        end
        if signbit(mid.f) == signbit(lo.f)
            lo = mid
        else
            hi = mid
        end
    end
    return nothing
end

function scalar_bubble_search(cL::Isotherm, curveL)
    scale = pressure_scale(cL)
    previous = nothing
    for lp in range(log(scale) - 19.0, log(scale) + log(2.0); length = 100)
        q0 = previous === nothing ? nothing : previous.q
        sample = incipient(cL, curveL, exp(lp), q0)
        if sample !== nothing
            if abs(sample.f) < 0.3
                out = newton_bubble(cL, curveL, sample.logP, sample.q)
                out !== nothing && return out
            end
            if previous !== nothing && signbit(previous.f) != signbit(sample.f)
                out = bracket_bubble(cL, curveL, previous, sample)
                out !== nothing && return out
            end
            previous = sample
        elseif previous !== nothing && previous.f > 0.0
            # Refine a transition into a lost/trivial vapor solution. A
            # valid negative normalization residual can lie in this gap.
            low = previous
            highp = Float64(lp)
            for refinement in 1:24
                midp = 0.5 * (low.logP + highp)
                mid = incipient(cL, curveL, exp(midp), low.q)
                if mid === nothing
                    highp = midp
                elseif mid.f < 0.0
                    out = bracket_bubble(cL, curveL, low, mid)
                    out !== nothing && return out
                    break
                else
                    out = abs(mid.f) < 0.3 ?
                          newton_bubble(cL, curveL, mid.logP, mid.q) : nothing
                    out !== nothing && return out
                    low = mid
                end
            end
            previous = nothing
        else
            previous = nothing
        end
    end
    return nothing
end

function successful_bubble(e)
    return (
        P_Pa = e.P,
        y_vapor = e.y ./ sum(e.y),
        rho_liquid_mol_m3 = e.L.rho_mol_m3,
        rho_vapor_mol_m3 = e.V.rho_mol_m3,
        fugacity_log_residual = collect(e.f),
        pressure_residual_liquid = (e.L.P_Pa - e.P) / e.P,
        pressure_residual_vapor = (e.V.P_Pa - e.P) / e.P,
        converged = true
    )
end

function failed_bubble(x, message)
    return (
        P_Pa = NaN,
        y_vapor = copy(x),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        fugacity_log_residual = [NaN, NaN],
        pressure_residual_liquid = NaN,
        pressure_residual_vapor = NaN,
        converged = false,
        message = message
    )
end

function pure_saturation(T::Float64, p::Parameters)
    c = isotherm(T, [1.0], p)
    curve = pressure_curve(c)
    maxima = Float64[]
    minima = Float64[]
    for i in 2:(length(curve) - 1)
        a = curve[i - 1][2]
        b = curve[i][2]
        d = curve[i + 1][2]
        b > a && b > d && b > 0.0 && push!(maxima, b)
        b < a && b < d && push!(minima, b)
    end
    isempty(maxima) && return nothing
    isempty(minima) && return nothing
    upper = first(maxima) * pressure_scale(c)
    lower = max(0.0, last(minima) * pressure_scale(c))
    upper > lower || return nothing
    width = upper - lower
    loP = max(upper * 1.0e-11, lower + width * 1.0e-9)
    hiP = upper - width * 1.0e-9
    function point(P)
        roots = density_roots(c, P, curve)
        length(roots) >= 2 || return nothing
        L = thermo(c, roots[end])
        V = thermo(c, roots[1])
        L.rho_mol_m3 > V.rho_mol_m3 * (1.0 + 1.0e-5) || return nothing
        return (P = P, L = L, V = V, f = L.lnphi[1] - V.lnphi[1])
    end
    lo = point(loP)
    hi = point(hiP)
    (lo === nothing || hi === nothing) && return nothing
    signbit(lo.f) != signbit(hi.f) || return nothing
    for iteration in 1:90
        P = exp(0.5 * (log(lo.P) + log(hi.P)))
        mid = point(P)
        mid === nothing && return nothing
        if abs(mid.f) < 3.0e-9
            return mid
        elseif signbit(mid.f) == signbit(lo.f)
            lo = mid
        else
            hi = mid
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Isothermal binary VLE bubble point from equality of component fugacities.
Uses safeguarded Newton iteration in log pressure and vapor logit, with a
fixed-pressure composition/normalization fallback. Pure endpoints use a
saturation calculation. A collapsed single-phase solution is not accepted.
Unsuccessful searches return `converged=false` and NaN pressure/densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "temperature")
    p = parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = composition(x_liquid, 2)
    masses(molar_mass_g_mol, 2)
    if x[1] == 0.0 || x[2] == 0.0
        k = x[1] > 0.0 ? 1 : 2
        pp = Parameters([p.m[k]], [p.sigma[k]], [p.epsilon[k]], zeros(1, 1))
        e = pure_saturation(T, pp)
        e === nothing && return failed_bubble(x, "no distinct pure-endpoint saturation found")
        return (
            P_Pa = e.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = e.L.rho_mol_m3,
            rho_vapor_mol_m3 = e.V.rho_mol_m3,
            fugacity_log_residual = [e.f, e.f],
            pressure_residual_liquid = (e.L.P_Pa - e.P) / e.P,
            pressure_residual_vapor = (e.V.P_Pa - e.P) / e.P,
            converged = true
        )
    end
    cL = isotherm(T, x, p)
    curveL = pressure_curve(cL)
    scale = pressure_scale(cL)
    # Initial guesses come only from the supplied EOS parameters: a liquid
    # fugacity calculation with an ideal incipient vapor gives P and y.
    for factor in (1.0e-6, 1.0e-4, 0.005, 0.03, 0.10, 0.30)
        P0 = scale * factor
        roots = density_roots(cL, P0, curveL)
        isempty(roots) && continue
        roots[end] > 0.035 || continue
        L = thermo(cL, roots[end])
        w1 = log(x[1]) + L.lnphi[1]
        w2 = log(x[2]) + L.lnphi[2]
        lp = log(P0) + logsum2(w1, w2)
        q = w1 - w2
        for multiplier in (1.0, 0.5, 0.2, 2.0)
            e = newton_bubble(cL, curveL, lp + log(multiplier), q)
            e !== nothing && return successful_bubble(e)
        end
    end
    e = scalar_bubble_search(cL, curveL)
    e !== nothing && return successful_bubble(e)
    return failed_bubble(x,
        "no distinct VLE bubble point converged within the packing and search bounds")
end

end