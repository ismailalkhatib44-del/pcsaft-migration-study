module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_PER_MOLAR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-9)

# Gross and Sadowski (2001), Table 1. Tuple position is polynomial degree + 1.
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

# First-order forward differentiation. Lanes are number density, temperature,
# and the two independently varied mole fractions. No composition
# normalization occurs inside the differentiated Helmholtz function.
struct Jet
    v::Float64
    g::NTuple{4,Float64}
end

_constant(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))
_seed(v::Real, lane::Int) =
    Jet(Float64(v), ntuple(i -> i == lane ? 1.0 : 0.0, 4))

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4))
Base.:-(a::Jet, b::Jet) =
    Jet(a.v - b.v, ntuple(i -> a.g[i] - b.g[i], 4))
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.g[i], 4))
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4))
function Base.:/(a::Jet, b::Jet)
    w = a.v / b.v
    Jet(w, ntuple(i -> (a.g[i] - w * b.g[i]) / b.v, 4))
end
Base.:+(a::Jet, b::Real) = a + _constant(b)
Base.:+(a::Real, b::Jet) = _constant(a) + b
Base.:-(a::Jet, b::Real) = a - _constant(b)
Base.:-(a::Real, b::Jet) = _constant(a) - b
Base.:*(a::Jet, b::Real) = a * _constant(b)
Base.:*(a::Real, b::Jet) = _constant(a) * b
Base.:/(a::Jet, b::Real) = a / _constant(b)
Base.:/(a::Real, b::Jet) = _constant(a) / b

function Base.:^(a::Jet, n::Integer)
    n == 0 && return _constant(1.0)
    w = a.v^n
    dw = n * a.v^(n - 1)
    Jet(w, ntuple(i -> dw * a.g[i], 4))
end
Base.exp(a::Jet) = begin
    w = exp(a.v)
    Jet(w, ntuple(i -> w * a.g[i], 4))
end
Base.log(a::Jet) =
    Jet(log(a.v), ntuple(i -> a.g[i] / a.v, 4))
Base.log1p(a::Jet) =
    Jet(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), 4))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigmaij::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

struct ThermalContext
    T::Float64
    x::Vector{Float64}
    p::Parameters
    d::Vector{Float64}
    moments::NTuple{4,Float64}
    cscale::Float64
    mbar::Float64
    ai::NTuple{7,Float64}
    bi::NTuple{7,Float64}
    mix1::Float64
    mix2::Float64
end

struct Branch
    lo::Float64
    hi::Float64
    plo::Float64
    phi::Float64
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    w
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    try
        w = Float64.(collect(v))
        all(isfinite, w) ||
            throw(ArgumentError("$name must contain finite numbers"))
        return w
    catch e
        e isa ArgumentError && rethrow()
        throw(ArgumentError("$name must contain real numbers"))
    end
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temp = _positive(T, "T_K")
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component vectors must have identical lengths"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("segment energies must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    kk = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    sigij = [(ss[i] + ss[j]) / 2.0 for i in 1:n, j in 1:n]
    epsij = [sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
             for i in 1:n, j in 1:n]
    return temp, xx, Parameters(mm, ss, ee, kk, sigij, epsij)
end

function _masses(mass, n)
    w = _vector(mass, "molar_mass_g_mol")
    length(w) == n ||
        throw(ArgumentError("molar mass dimensions must match composition"))
    all(v -> v > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    w
end

function _coefficients(mbar)
    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    ai = ntuple(i -> A0[i] + f * A1[i] + g * A2[i], 7)
    bi = ntuple(i -> B0[i] + f * B1[i] + g * B2[i], 7)
    ai, bi
end

function _poly(coeff, eta, weighted::Bool = false)
    v = 0.0
    for i in length(coeff):-1:1
        v = v * eta + coeff[i] * (weighted ? i : 1)
    end
    v
end

function _context(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k ->
        sum(x[i] * p.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    all(isfinite, moments) && all(v -> v > 0.0, moments) ||
        throw(DomainError(moments, "unrepresentable segment moments"))
    cscale = 6.0 / (pi * NUMBER_PER_MOLAR * moments[4])
    isfinite(cscale) && cscale > 0.0 ||
        throw(DomainError(cscale, "unrepresentable density scale"))
    mbar = moments[1]
    ai, bi = _coefficients(mbar)
    mix1 = 0.0
    mix2 = 0.0
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * p.m[i] * p.m[j] * p.sigmaij[i, j]^3
        e = p.epsilonij[i, j] / T
        mix1 += w * e
        mix2 += w * e^2
    end
    ThermalContext(T, copy(x), p, d, moments, cscale,
                   mbar, ai, bi, mix1, mix2)
end

# Reduced residual Helmholtz energy a = Ares/(RT).
# Number density is molecules/angstrom^3. This moment-based expression
# avoids division by vanishing density in the dilute limit.
function _helmholtz(number_density, T, x, p)
    nc = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:nc]
    s0, s1, s2, s3 = ntuple(k ->
        sum(x[i] * p.m[i] * d[i]^(k - 1) for i in 1:nc), 4)
    q = (pi / 6.0) * number_density
    eta = q * s3
    u = 1.0 - eta
    z2 = q * s2
    ahs = (3.0 * q * s1 * s2 / u +
           q * s2^3 / (s3 * u^2)) / s0 +
          (s2^3 / (s0 * s3^2) - 1.0) * log1p(-eta)
    ahc = s0 * ahs
    for i in 1:nc
        gm = eta / u + 1.5 * d[i] * z2 / u^2 +
             0.5 * d[i]^2 * z2^2 / u^3
        ahc -= x[i] * (p.m[i] - 1.0) * log1p(gm)
    end
    ai, bi = _coefficients(s0)
    I1 = _poly(ai, eta)
    I2 = _poly(bi, eta)
    C1 = 1.0 / (1.0 +
         s0 * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - s0) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2))
    mix1 = 0.0
    mix2 = 0.0
    for i in 1:nc, j in 1:nc
        w = x[i] * x[j] * p.m[i] * p.m[j] * p.sigmaij[i, j]^3
        e = p.epsilonij[i, j] / T
        mix1 += w * e
        mix2 += w * e^2
    end
    adisp = -2.0 * pi * number_density * I1 * mix1 -
             pi * number_density * s0 * C1 * I2 * mix2
    ahc + adisp
end

# Analytic pressure expression, Appendix A.25-A.31.
# Applying Jet arithmetic to eta also gives the analytic pressure slope.
function _pressure_eta(ctx, eta)
    s0, s1, s2, s3 = ctx.moments
    q = eta / s3
    number_density = (6.0 / pi) * q
    u = 1.0 - eta
    z2 = q * s2
    Zhs = eta / u + 3.0 * q * s1 * s2 / (s0 * u^2) +
          q^2 * s2^3 * (3.0 - eta) / (s0 * u^3)
    Zhc = ctx.mbar * Zhs
    for i in eachindex(ctx.x)
        halfd = ctx.d[i] / 2.0
        g = 1.0 + eta / u + 3.0 * halfd * z2 / u^2 +
            2.0 * halfd^2 * z2^2 / u^3
        rho_dg = eta / u^2 +
                 halfd * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                 halfd^2 * (4.0 * z2^2 / u^3 +
                            6.0 * z2^2 * eta / u^4)
        Zhc -= ctx.x[i] * (ctx.p.m[i] - 1.0) * rho_dg / g
    end
    I2 = _poly(ctx.bi, eta)
    D1 = _poly(ctx.ai, eta, true)
    D2 = _poly(ctx.bi, eta, true)
    C1 = 1.0 / (1.0 +
         ctx.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - ctx.mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2))
    C2 = -C1^2 *
         (ctx.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - ctx.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3))
    Zdisp = -2.0 * pi * number_density * D1 * ctx.mix1 -
             pi * number_density * ctx.mbar *
             (C1 * D2 + C2 * eta * I2) * ctx.mix2
    Z = 1.0 + Zhc + Zdisp
    P = R * ctx.T * ctx.cscale * eta * Z
    P, Z
end

function _pdp(ctx, eta)
    p, _ = _pressure_eta(ctx, _seed(eta, 1))
    p.v, p.g[1]
end
_dp(ctx, eta) = _pdp(ctx, eta)[2]
_p(ctx, eta) = _pressure_eta(ctx, eta)[1]

function _golden(f, a, b)
    r = (sqrt(5.0) - 1.0) / 2.0
    c = b - r * (b - a)
    d = a + r * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:48
        if fc < fd
            b, d, fd = d, c, fc
            c = b - r * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + r * (b - a)
            fd = f(d)
        end
    end
    (a + b) / 2.0
end

function _zero_slope(ctx, a, b)
    fa = _dp(ctx, a)
    fb = _dp(ctx, b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    for _ in 1:80
        c = (a + b) / 2.0
        (c == a || c == b) && return c
        fc = _dp(ctx, c)
        fc == 0.0 && return c
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
        b - a <= 2.0e-14 && break
    end
    (a + b) / 2.0
end

function _unique_eta(v; atol = 2.0e-13)
    sort!(v)
    out = Float64[]
    for e in v
        if isempty(out) || abs(e - out[end]) > atol
            push!(out, e)
        end
    end
    out
end

# Locate increasing pressure branches. Refinement of local slope extrema
# helps resolve narrow spinodal pairs near the critical region.
function _branches(ctx)
    grid = sort!(unique(vcat(
        [0.0],
        collect(10.0 .^ range(-14.0, log10(0.02), length = 96)),
        collect(range(0.02, ETA_MAX, length = 321)))))
    slopes = [_dp(ctx, e) for e in grid]
    all(isfinite, slopes) ||
        error("nonfinite pressure slope during density search")
    augmented = copy(grid)
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(augmented, _golden(e -> _dp(ctx, e),
                                     grid[i - 1], grid[i + 1]))
        elseif slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            push!(augmented, _golden(e -> -_dp(ctx, e),
                                     grid[i - 1], grid[i + 1]))
        end
    end
    augmented = _unique_eta(augmented; atol = 1.0e-15)
    ds = [_dp(ctx, e) for e in augmented]
    turns = Float64[]
    for i in 1:(length(augmented) - 1)
        if ds[i] == 0.0 && 0.0 < augmented[i] < ETA_MAX
            push!(turns, augmented[i])
        end
        if signbit(ds[i]) != signbit(ds[i + 1])
            push!(turns, _zero_slope(ctx, augmented[i], augmented[i + 1]))
        end
    end
    bounds = _unique_eta(vcat([0.0], turns, [ETA_MAX]))
    branches = Branch[]
    for i in 1:(length(bounds) - 1)
        a, b = bounds[i], bounds[i + 1]
        pa, pb = _p(ctx, a), _p(ctx, b)
        if isfinite(pa) && isfinite(pb) && pb > pa &&
           _dp(ctx, (a + b) / 2.0) > 0.0
            push!(branches, Branch(a, b, pa, pb))
        end
    end
    branches
end

function _root_branch(ctx, branch, P)
    branch.plo <= P <= branch.phi || return nothing
    a, b = branch.lo, branch.hi
    eta = P / (R * ctx.T * ctx.cscale)
    if !(a < eta < b)
        eta = (a + b) / 2.0
    end
    best_eta = eta
    best_error = Inf
    for _ in 1:120
        pc, slope = _pdp(ctx, eta)
        f = pc - P
        isfinite(f) && isfinite(slope) || return nothing
        if abs(f) < best_error
            best_eta, best_error = eta, abs(f)
        end
        if abs(f) <= 2.0e-10 * P && eta > 0.0 && slope > 0.0
            return eta
        end
        if f > 0.0
            b = eta
        else
            a = eta
        end
        trial = slope > 0.0 ? eta - f / slope : NaN
        if !isfinite(trial) || !(a < trial < b)
            trial = (a + b) / 2.0
        end
        if trial == eta || trial == a || trial == b
            break
        end
        eta = trial
    end
    if best_eta > 0.0 && best_error <= 2.0e-8 * P &&
       _dp(ctx, best_eta) > 0.0
        return best_eta
    end
    nothing
end

function _density_roots(ctx, branches, P)
    roots = Float64[]
    for b in branches
        eta = _root_branch(ctx, b, P)
        eta === nothing || push!(roots, eta)
    end
    _unique_eta(roots)
end

function _state_failure(n, P, T, message)
    (rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, Z = NaN,
     Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
     Sres_PT_J_mol_K = NaN, Gres_J_mol = NaN,
     lnphi = fill(NaN, n), mu_res_over_RT = fill(NaN, n),
     P_Pa = P, T_K = T, eta = NaN,
     converged = false, message = message)
end

function _thermo(ctx, eta, mass = nothing)
    nc = length(ctx.x)
    c = ctx.cscale * eta
    number_density = c * NUMBER_PER_MOLAR
    xd = [_seed(ctx.x[i], i + 2) for i in 1:nc]
    a = _helmholtz(_seed(number_density, 1), _seed(ctx.T, 2), xd, ctx.p)
    Z = 1.0 + number_density * a.g[1]
    if !(isfinite(Z) && Z > 0.0 && isfinite(a.v))
        return _state_failure(nc, NaN, ctx.T,
                              "nonpositive or nonfinite compressibility")
    end
    dx = [a.g[i + 2] for i in 1:nc]
    correction = sum(ctx.x[i] * dx[i] for i in 1:nc)
    mu = [a.v + Z - 1.0 + dx[i] - correction for i in 1:nc]
    lnZ = log(Z)
    lnphi = mu .- lnZ
    A = R * ctx.T * a.v
    H = R * ctx.T * (-ctx.T * a.g[2] + Z - 1.0)
    Sv = -R * (a.v + ctx.T * a.g[2])
    Spt = Sv + R * lnZ
    G = R * ctx.T * (a.v + Z - 1.0 - lnZ)
    P = R * ctx.T * c * Z
    mass_density = mass === nothing ? NaN :
        c * sum(ctx.x[i] * mass[i] for i in 1:nc) / 1000.0
    good = all(isfinite, (c, Z, A, H, Sv, Spt, G, P)) &&
           all(isfinite, lnphi) && all(isfinite, mu) &&
           (mass === nothing || isfinite(mass_density))
    good || return _state_failure(nc, P, ctx.T,
                                  "nonfinite thermodynamic property")
    (rho_mol_m3 = c, rho_mass_kg_m3 = mass_density, Z = Z,
     Ares_J_mol = A, Hres_J_mol = H, Sres_J_mol_K = Sv,
     Sres_PT_J_mol_K = Spt, Gres_J_mol = G,
     lnphi = lnphi, mu_res_over_RT = mu, P_Pa = P,
     T_K = ctx.T, eta = eta, converged = true, message = "ok")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Returns pressure, full Z,
molar residual Helmholtz energy, and convergence information. An imposed
density may represent a mechanically unstable state and yield negative P.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    c = _positive(rho_mol_m3, "rho_mol_m3")
    ctx = _context(T, xx, p)
    eta = c / ctx.cscale
    0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "density is outside the supported packing range"))
    try
        P, Z = _pressure_eta(ctx, eta)
        a = _helmholtz(c * NUMBER_PER_MOLAR, T, xx, p)
        A = R * T * a
        good = all(isfinite, (P, Z, A))
        return (P_Pa = good ? P : NaN, Z = good ? Z : NaN,
                Ares_J_mol = good ? A : NaN, eta = eta,
                converged = good,
                message = good ? "ok" : "nonfinite pressure calculation")
    catch e
        e isa InterruptException && rethrow()
        return (P_Pa = NaN, Z = NaN, Ares_J_mol = NaN, eta = eta,
                converged = false, message = sprint(showerror, e))
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a homogeneous PC-SAFT root using "stable", "vapor", or "liquid".
Sres_J_mol_K uses the fixed-volume ideal-gas reference of the public table.
Sres_PT_J_mol_K uses the ideal gas at the specified pressure and temperature.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    mass = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(strip(String(phase)))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    try
        ctx = _context(T, xx, p)
        roots = _density_roots(ctx, _branches(ctx), P)
        isempty(roots) &&
            return _state_failure(length(xx), P, T,
                                  "no admissible pressure root found")
        if ph == "stable"
            best = nothing
            for eta in roots
                s = _thermo(ctx, eta, mass)
                if s.converged && abs(s.P_Pa / P - 1.0) <= 2.0e-8
                    if best === nothing || s.Gres_J_mol < best.Gres_J_mol
                        best = s
                    end
                end
            end
            best === nothing &&
                return _state_failure(length(xx), P, T,
                                      "thermodynamic pressure closure failed")
            return merge(best, (phase = ph, target_P_Pa = P))
        end
        eta = ph == "vapor" ? first(roots) : last(roots)
        s = _thermo(ctx, eta, mass)
        if !s.converged || abs(s.P_Pa / P - 1.0) > 2.0e-8
            return _state_failure(length(xx), P, T,
                                  "thermodynamic pressure closure failed")
        end
        merge(s, (phase = ph, target_P_Pa = P))
    catch e
        e isa InterruptException && rethrow()
        _state_failure(length(xx), P, T, sprint(showerror, e))
    end
end

function _pure_parameters(p, i)
    m = [p.m[i]]
    s = [p.sigma[i]]
    e = [p.epsilon[i]]
    Parameters(m, s, e, zeros(1, 1), reshape(copy(s), 1, 1),
               reshape(copy(e), 1, 1))
end

function _saturation_value(ctx, vapor_branch, liquid_branch, P)
    ev = _root_branch(ctx, vapor_branch, P)
    el = _root_branch(ctx, liquid_branch, P)
    (ev === nothing || el === nothing) && return nothing
    sv = _thermo(ctx, ev)
    sl = _thermo(ctx, el)
    if !(sv.converged && sl.converged) ||
       abs(sv.P_Pa / P - 1.0) > 2.0e-8 ||
       abs(sl.P_Pa / P - 1.0) > 2.0e-8 ||
       sl.rho_mol_m3 <= sv.rho_mol_m3 * (1.0 + 1.0e-6)
        return nothing
    end
    f = sl.lnphi[1] - sv.lnphi[1]
    info = (P_Pa = P, rho_liquid_mol_m3 = sl.rho_mol_m3,
            rho_vapor_mol_m3 = sv.rho_mol_m3,
            lnphi_liquid = sl.lnphi, lnphi_vapor = sv.lnphi,
            residual = abs(f))
    f, info
end

function _pure_saturation(T, p, i)
    ctx = _context(T, [1.0], _pure_parameters(p, i))
    bs = _branches(ctx)
    length(bs) >= 2 || return nothing
    vb, lb = first(bs), last(bs)
    lo = max(0.0, vb.plo, lb.plo)
    hi = min(vb.phi, lb.phi)
    isfinite(hi) && hi > lo && hi > 0.0 || return nothing
    margin = max((hi - lo) * 1.0e-9, 16.0 * eps(hi))
    plow = lo == 0.0 ? max(hi * 1.0e-12, floatmin(Float64)) : lo + margin
    phigh = hi - margin
    plow < phigh || return nothing
    grid = sort!(unique(vcat(
        collect(range(log(plow), log(phigh), length = 80)),
        log.(collect(range(plow, phigh, length = 33))))))
    previous = nothing
    for lp in grid
        current = _saturation_value(ctx, vb, lb, exp(lp))
        current === nothing && continue
        f, info = current
        abs(f) <= 1.0e-9 && return info
        if previous !== nothing && signbit(previous[2]) != signbit(f)
            a, fa = previous
            b = lp
            best = current
            for _ in 1:90
                mid = (a + b) / 2.0
                test = _saturation_value(ctx, vb, lb, exp(mid))
                test === nothing && return nothing
                fm, im = test
                abs(fm) < abs(best[1]) && (best = test)
                abs(fm) <= 1.0e-9 && return im
                if signbit(fm) == signbit(fa)
                    a, fa = mid, fm
                else
                    b = mid
                end
                (mid == a && mid == b) && break
            end
            abs(best[1]) <= 1.0e-8 && return best[2]
            return nothing
        end
        previous = (lp, f)
    end
    nothing
end

# Compute both fractions directly: subtracting y1 from one loses a trace
# component when the vapor composition is near a pure-fluid limit.
function _vapor_composition(z)
    if z >= 0.0
        t = exp(-z)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(z)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _vapor_workspace(T, p, z)
    y = _vapor_composition(z)
    ctx = _context(T, y, p)
    ctx, _branches(ctx)
end

function _bubble_eval(lc, lb, vc, vb, lp)
    P = exp(lp)
    isfinite(P) && P > 0.0 || return nothing
    lr = _density_roots(lc, lb, P)
    vr = _density_roots(vc, vb, P)
    (isempty(lr) || isempty(vr)) && return nothing
    sl = _thermo(lc, last(lr))
    sv = _thermo(vc, first(vr))
    if !(sl.converged && sv.converged) ||
       abs(sl.P_Pa / P - 1.0) > 2.0e-8 ||
       abs(sv.P_Pa / P - 1.0) > 2.0e-8 ||
       sl.rho_mol_m3 <= sv.rho_mol_m3 * (1.0 + 1.0e-6)
        return nothing
    end
    y = vc.x
    f = [log(lc.x[i]) + sl.lnphi[i] - log(y[i]) - sv.lnphi[i]
         for i in 1:2]
    all(isfinite, f) || return nothing
    info = (P_Pa = P, y_vapor = copy(y),
            rho_liquid_mol_m3 = sl.rho_mol_m3,
            rho_vapor_mol_m3 = sv.rho_mol_m3,
            lnphi_liquid = sl.lnphi, lnphi_vapor = sv.lnphi,
            residual = maximum(abs, f))
    f, info
end

function _difference_column(plus, minus, base, h)
    if plus !== nothing && minus !== nothing
        return (plus[1] .- minus[1]) ./ (2.0 * h)
    elseif plus !== nothing
        return (plus[1] .- base[1]) ./ h
    elseif minus !== nothing
        return (base[1] .- minus[1]) ./ h
    end
    nothing
end

function _bubble_newton(lc, lb, p, lp0, z0)
    lp = lp0
    z = clamp(z0, -700.0, 700.0)
    vc, vb = _vapor_workspace(lc.T, p, z)
    current = _bubble_eval(lc, lb, vc, vb, lp)
    current === nothing && return nothing
    for iteration in 1:80
        f, info = current
        fnorm = maximum(abs, f)
        if fnorm <= 1.0e-9
            return merge(info, (converged = true, iterations = iteration,
                                message = "ok"))
        end
        h = 2.0e-4
        colp = _difference_column(
            _bubble_eval(lc, lb, vc, vb, lp + h),
            _bubble_eval(lc, lb, vc, vb, lp - h), current, h)
        vcp, vbp = _vapor_workspace(lc.T, p, z + h)
        vcm, vbm = _vapor_workspace(lc.T, p, z - h)
        colz = _difference_column(
            _bubble_eval(lc, lb, vcp, vbp, lp),
            _bubble_eval(lc, lb, vcm, vbm, lp), current, h)
        (colp === nothing || colz === nothing) && return nothing
        a, c = colp
        b, d = colz
        det = a * d - b * c
        scale = abs(a * d) + abs(b * c)
        isfinite(det) && abs(det) > 1.0e-12 * max(scale, 1.0e-30) ||
            return nothing
        dlp = (-d * f[1] + b * f[2]) / det
        dz = (c * f[1] - a * f[2]) / det
        all(isfinite, (dlp, dz)) || return nothing
        limiter = max(1.0, abs(dlp) / 2.0, abs(dz) / 4.0)
        dlp /= limiter
        dz /= limiter
        accepted = false
        alpha = 1.0
        for _ in 1:16
            newlp = lp + alpha * dlp
            newz = z + alpha * dz
            if -700.0 < newlp < 700.0 && -700.0 < newz < 700.0
                nvc, nvb = _vapor_workspace(lc.T, p, newz)
                trial = _bubble_eval(lc, lb, nvc, nvb, newlp)
                if trial !== nothing
                    nnorm = maximum(abs, trial[1])
                    if nnorm < fnorm * (1.0 - 1.0e-4 * alpha) ||
                       nnorm <= 1.0e-9
                        lp, z = newlp, newz
                        vc, vb = nvc, nvb
                        current = trial
                        accepted = true
                        break
                    end
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function _bubble_failure(n, message)
    (P_Pa = NaN, y_vapor = fill(NaN, n),
     rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
     converged = false, residual = Inf, iterations = 0,
     message = message)
end

function _guess_pressure(T, p, i)
    ctx = _context(T, [1.0], _pure_parameters(p, i))
    R * T * ctx.cscale * 0.05
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point. Pure compositions, including a one-component
input, are handled by a pure-fluid saturation calculation. A successful
result has equal component fugacities and distinct phase densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xx, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xx))
    nc = length(xx)
    try
        active = findall(v -> v > 0.0, xx)
        if length(active) == 1
            sat = _pure_saturation(T, p, active[1])
            sat === nothing &&
                return _bubble_failure(nc, "no pure-fluid saturation found")
            return merge(sat, (y_vapor = copy(xx), converged = true,
                               iterations = 0, message = "ok"))
        end
        lc = _context(T, xx, p)
        lb = _branches(lc)
        isempty(lb) &&
            return _bubble_failure(nc, "no liquid pressure branch found")
        sat1 = _pure_saturation(T, p, 1)
        sat2 = _pure_saturation(T, p, 2)
        p1 = sat1 === nothing ? _guess_pressure(T, p, 1) : sat1.P_Pa
        p2 = sat2 === nothing ? _guess_pressure(T, p, 2) : sat2.P_Pa
        w1 = log(xx[1]) + log(p1)
        w2 = log(xx[2]) + log(p2)
        wmax = max(w1, w2)
        lp0 = wmax + log(exp(w1 - wmax) + exp(w2 - wmax))
        z0 = w1 - w2
        zmix = log(xx[1]) - log(xx[2])
        shifts = (0.0, -0.7, 0.7, -1.5, 1.5, -3.0, 3.0)
        zseeds = (z0, zmix, z0 + 2.0, z0 - 2.0, 3.0, -3.0)
        for zseed in zseeds, shift in shifts
            answer = _bubble_newton(lc, lb, p, lp0 + shift, zseed)
            if answer !== nothing
                y = answer.y_vapor
                rl = answer.rho_liquid_mol_m3 *
                     sum(xx[i] * mass[i] for i in 1:nc) / 1000.0
                rv = answer.rho_vapor_mol_m3 *
                     sum(y[i] * mass[i] for i in 1:nc) / 1000.0
                return merge(answer, (rho_liquid_kg_m3 = rl,
                                      rho_vapor_kg_m3 = rv))
            end
        end
        _bubble_failure(nc, "bubble equilibrium did not converge")
    catch e
        e isa InterruptException && rethrow()
        _bubble_failure(nc, sprint(showerror, e))
    end
end

end