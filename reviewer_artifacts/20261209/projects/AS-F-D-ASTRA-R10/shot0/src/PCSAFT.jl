module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_AV * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_TOP = ETA_LIMIT * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1; array indices correspond to powers 0:6.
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

# A small internal first-order differential type. Its four coordinates are
# temperature, molar density, and the two independent mole-fraction variables.
# It deliberately does not normalize composition during differentiation.
struct Jet
    v::Float64
    d::NTuple{4,Float64}
end

const ZERO_DERIVATIVE = (0.0, 0.0, 0.0, 0.0)

Jet(v::Real) = Jet(Float64(v), ZERO_DERIVATIVE)

_seed(v::Real, coordinate::Int) =
    Jet(Float64(v), ntuple(i -> i == coordinate ? 1.0 : 0.0, 4))

_value(v::Real) = Float64(v)
_value(v::Jet) = v.v

Base.zero(::Jet) = Jet(0.0)

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4))
Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.d)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.d[i], 4))
Base.:-(a::Jet, b::Jet) =
    Jet(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], 4))
Base.:-(a::Jet, b::Real) = Jet(a.v - Float64(b), a.d)
Base.:-(a::Real, b::Jet) = Jet(a) - b

Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4))
Base.:*(a::Jet, b::Real) =
    Jet(a.v * Float64(b), ntuple(i -> a.d[i] * Float64(b), 4))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet, b::Jet)
    v = a.v / b.v
    return Jet(v, ntuple(i -> (a.d[i] - v * b.d[i]) / b.v, 4))
end
Base.:/(a::Jet, b::Real) =
    Jet(a.v / Float64(b), ntuple(i -> a.d[i] / Float64(b), 4))
Base.:/(a::Real, b::Jet) = Jet(a) / b

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    v = a.v^n
    factor = n * a.v^(n - 1)
    return Jet(v, ntuple(i -> factor * a.d[i], 4))
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, ntuple(i -> v * a.d[i], 4))
end

Base.log(a::Jet) =
    Jet(log(a.v), ntuple(i -> a.d[i] / a.v, 4))
Base.log1p(a::Jet) =
    Jet(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), 4))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    epsilon_pair::Matrix{Float64}
    sigma_pair_cubed::Matrix{Float64}
end

function _vector(v, name::String)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    w = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain only finite values"))
    return w
end

function _positive(v, name::String)
    w = try
        Float64(v)
    catch
        throw(ArgumentError("$name must be a real number"))
    end
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return w
end

function _density(v)
    w = try
        Float64(v)
    catch
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    end
    isfinite(w) && w >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    return w
end

function _model(m_input, sigma_input, epsilon_input, kij_input)
    m = _vector(m_input, "m")
    sigma = _vector(sigma_input, "sigma_A")
    epsilon = _vector(epsilon_input, "epsilon_K")
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(v -> v > 0.0, m) ||
        throw(ArgumentError("every segment number m must be positive"))
    all(v -> v > 0.0, sigma) ||
        throw(ArgumentError("every sigma_A must be positive"))
    all(v -> v > 0.0, epsilon) ||
        throw(ArgumentError("every epsilon_K must be positive"))

    kij_input isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij_input) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kij = try
        Matrix{Float64}(kij_input)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kij) ||
        throw(ArgumentError("kij must contain only finite values"))
    for i in 1:n
        abs(kij[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kij[i, i] = 0.0
        for j in 1:(i - 1)
            tolerance = 1.0e-12 * (1.0 + max(abs(kij[i, j]), abs(kij[j, i])))
            abs(kij[i, j] - kij[j, i]) <= tolerance ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * kij[i, j] + 0.5 * kij[j, i]
            kij[i, j] = average
            kij[j, i] = average
        end
    end

    ep = Matrix{Float64}(undef, n, n)
    sp = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        ep[i, j] = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        sp[i, j] = (0.5 * sigma[i] + 0.5 * sigma[j])^3
    end
    return Model(m, sigma, epsilon, ep, sp)
end

function _composition(x_input, n::Int)
    x = _vector(x_input, "x")
    length(x) == n ||
        throw(ArgumentError("composition length must match the component count"))
    all(v -> v >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(x)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return x ./ total
end

function _masses(mass_input, n::Int)
    mass = _vector(mass_input, "molar_mass_g_mol")
    length(mass) == n ||
        throw(ArgumentError("molar mass vector must match the component count"))
    all(v -> v > 0.0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    return mass
end

function _phase(phase_input)
    phase_input isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase = lowercase(String(phase_input))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return phase
end

function _pure_model(model::Model, i::Int)
    return Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]],
        reshape([model.epsilon[i]], 1, 1),
        reshape([model.sigma[i]^3], 1, 1)
    )
end

# Quantities constant along an isotherm at fixed composition.
# This function is also evaluated with Jet arguments for thermodynamic derivatives.
function _context(T, x, model::Model)
    n = length(model.m)
    d = [
        model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    q0 = zero(T + x[1])
    q1 = zero(T + x[1])
    q2 = zero(T + x[1])
    q3 = zero(T + x[1])
    for i in 1:n
        w = x[i] * model.m[i]
        q0 = q0 + w
        q1 = q1 + w * d[i]
        q2 = q2 + w * d[i]^2
        q3 = q3 + w * d[i]^3
    end

    f1 = (q0 - 1.0) / q0
    f2 = (q0 - 1.0) * (q0 - 2.0) / q0^2
    ac = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    bc = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]

    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * model.m[i] * model.m[j] *
                 model.sigma_pair_cubed[i, j]
        energy = model.epsilon_pair[i, j] / T
        s1 = s1 + weight * energy
        s2 = s2 + weight * energy^2
    end

    return (
        T = T,
        d = d,
        mbar = q0,
        q3 = q3,
        q2_over_q3 = q2 / q3,
        r12 = q1 * q2 / (q0 * q3),
        r23 = (q2 / q3)^2 * (q2 / q0),
        beta = (pi / 6.0) * NUMBER_DENSITY_FACTOR * q3,
        number_per_eta = 6.0 / (pi * q3),
        chain = [x[i] * (model.m[i] - 1.0) for i in 1:n],
        ac = ac,
        bc = bc,
        s1 = s1,
        s2 = s2
    )
end

function _valid_context(ctx)
    scalars = (
        ctx.T, ctx.mbar, ctx.q3, ctx.q2_over_q3, ctx.r12, ctx.r23,
        ctx.beta, ctx.number_per_eta, ctx.s1, ctx.s2
    )
    all(v -> isfinite(_value(v)), scalars) || return false
    _value(ctx.beta) > 0.0 && _value(ctx.number_per_eta) > 0.0 || return false
    all(v -> isfinite(_value(v)), ctx.d) || return false
    all(v -> isfinite(_value(v)), ctx.ac) || return false
    all(v -> isfinite(_value(v)), ctx.bc) || return false
    all(v -> isfinite(_value(v)), ctx.chain) || return false
    return true
end

function _polynomial(c, eta)
    p = c[7]
    dp = zero(p + eta)
    for i in 6:-1:1
        dp = dp * eta + p
        p = p * eta + c[i]
    end
    return p, dp
end

# Appendix A.4-A.19, A.25-A.31.
# Ratios of density-independent moments remove the apparent singularity at rho=0.
function _at_eta(ctx, eta)
    u = 1.0 - eta
    zeta2 = eta * ctx.q2_over_q3
    ahs = 3.0 * eta * ctx.r12 / u +
          eta * ctx.r23 / u^2 +
          (ctx.r23 - 1.0) * log1p(-eta)
    zhs = eta / u +
          3.0 * eta * ctx.r12 / u^2 +
          eta^2 * ctx.r23 * (3.0 - eta) / u^3

    ahc = ctx.mbar * ahs
    zhc = ctx.mbar * zhs
    for i in eachindex(ctx.d)
        di = ctx.d[i]
        second = 1.5 * di * zeta2 / u^2
        third = 0.5 * di^2 * zeta2^2 / u^3
        gminusone = eta / u + second + third
        rho_dg = eta / u^2 +
                 second * (1.0 + 2.0 * eta / u) +
                 third * (2.0 + 3.0 * eta / u)
        ahc = ahc - ctx.chain[i] * log1p(gminusone)
        zhc = zhc - ctx.chain[i] * rho_dg / (1.0 + gminusone)
    end

    i1, di1 = _polynomial(ctx.ac, eta)
    i2, di2 = _polynomial(ctx.bc, eta)
    v = 2.0 - eta
    first = (8.0 * eta - 2.0 * eta^2) / u^4
    second = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
              2.0 * eta^4) / (u^2 * v^2)
    c1 = 1.0 / (1.0 + ctx.mbar * first + (1.0 - ctx.mbar) * second)
    c2 = -c1^2 * (
        ctx.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - ctx.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * v^3)
    )

    number_density = eta * ctx.number_per_eta
    adisp = -2.0 * pi * number_density * i1 * ctx.s1 -
            pi * number_density * ctx.mbar * c1 * i2 * ctx.s2
    zdisp = -2.0 * pi * number_density * (i1 + eta * di1) * ctx.s1 -
            pi * number_density * ctx.mbar *
            (c1 * (i2 + eta * di2) + c2 * eta * i2) * ctx.s2

    return (a = ahc + adisp, Z = 1.0 + zhc + zdisp, eta = eta)
end

function _core(T, rho, x, model::Model)
    ctx = _context(T, x, model)
    return _at_eta(ctx, rho * ctx.beta)
end

function _pressure_eta(ctx, eta::Float64)
    result = _at_eta(ctx, eta)
    return R * ctx.T * (eta / ctx.beta) * result.Z
end

# Returns pressure and (dP/drho)/(RT), using the analytic pressure expression.
function _pressure_slope(ctx, eta::Float64)
    result = _at_eta(ctx, _seed(eta, 1))
    z = result.Z.v
    slope = z + eta * result.Z.d[1]
    pressure = R * ctx.T * (eta / ctx.beta) * z
    return pressure, slope
end

_slope(ctx, eta::Float64) = last(_pressure_slope(ctx, eta))

function _bracket_zero(f, a::Float64, b::Float64, fa::Float64, fb::Float64;
                       ftol::Float64 = 1.0e-12,
                       rtol::Float64 = 2.0e-13,
                       atol::Float64 = 0.0,
                       maxiter::Int = 180)
    isfinite(fa) && isfinite(fb) && a <= b ||
        return (x = NaN, fx = NaN, ok = false)
    abs(fa) <= ftol && return (x = a, fx = fa, ok = true)
    abs(fb) <= ftol && return (x = b, fx = fb, ok = true)
    signbit(fa) != signbit(fb) ||
        return (x = NaN, fx = NaN, ok = false)

    for iteration in 1:maxiter
        width = b - a
        if width <= atol + rtol * max(abs(a), abs(b), 1.0e-300)
            return abs(fa) <= abs(fb) ?
                   (x = a, fx = fa, ok = true) :
                   (x = b, fx = fb, ok = true)
        end
        c = b - fb * width / (fb - fa)
        if !isfinite(c) || c <= a + 0.05 * width || c >= b - 0.05 * width
            c = a + 0.5 * width
        end
        fc = f(c)
        if !isfinite(fc)
            c = a + 0.5 * width
            fc = f(c)
            isfinite(fc) || return (x = NaN, fx = NaN, ok = false)
        end
        abs(fc) <= ftol && return (x = c, fx = fc, ok = true)
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
    end
    return abs(fa) <= abs(fb) ?
           (x = a, fx = fa, ok = false) :
           (x = b, fx = fb, ok = false)
end

function _golden_minimum(f, a::Float64, b::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:48
        isfinite(fc) && isfinite(fd) || return NaN
        if fc <= fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc <= fd ? c : d
end

function _sort_samples(samples)
    sort!(samples; by = first)
    result = Tuple{Float64,Float64,Float64}[]
    for sample in samples
        if isempty(result) || sample[1] != result[end][1]
            push!(result, sample)
        end
    end
    return result
end

# Search both dilute and dense regions. Refining extrema of the pressure slope
# helps reveal narrow spinodal intervals near a critical point.
function _isotherm(ctx; focus::Float64 = 0.0)
    _valid_context(ctx) || return nothing
    lower = 1.0e-12
    if isfinite(focus) && focus > 0.0
        lower = min(lower, max(1.0e-300, focus * 1.0e-4))
    end
    grid = Float64[0.0]
    append!(grid, exp.(range(log(lower), log(0.04); length = 112)))
    append!(grid, range(0.04, ETA_TOP; length = 361))
    if 0.0 < focus < ETA_TOP
        push!(grid, focus)
    end
    sort!(grid)
    unique!(grid)

    samples = Tuple{Float64,Float64,Float64}[]
    for eta in grid
        pressure, slope = _pressure_slope(ctx, eta)
        isfinite(pressure) && isfinite(slope) || return nothing
        push!(samples, (eta, pressure, slope))
    end

    base = copy(samples)
    for i in 2:(length(base) - 1)
        eta, pressure, slope = base[i]
        eta > 1.0e-6 || continue
        before = base[i - 1][3]
        after = base[i + 1][3]
        variation = max(abs(slope - before), abs(slope - after))
        variation > 1.0e-10 || continue
        isminimum = slope < before && slope < after
        ismaximum = slope > before && slope > after
        if isminimum || ismaximum
            direction = isminimum ? 1.0 : -1.0
            extremum = _golden_minimum(
                e -> direction * _slope(ctx, e),
                base[i - 1][1], base[i + 1][1]
            )
            if isfinite(extremum)
                pext, sext = _pressure_slope(ctx, extremum)
                isfinite(pext) && isfinite(sext) || return nothing
                push!(samples, (extremum, pext, sext))
            end
        end
    end
    samples = _sort_samples(samples)

    spinodals = Float64[]
    for i in 1:(length(samples) - 1)
        a, _, sa = samples[i]
        b, _, sb = samples[i + 1]
        if sa == 0.0 && a > 0.0
            push!(spinodals, a)
        elseif signbit(sa) != signbit(sb)
            root = _bracket_zero(e -> _slope(ctx, e), a, b, sa, sb;
                                 ftol = 1.0e-12, atol = 1.0e-15)
            root.ok && push!(spinodals, root.x)
        end
    end
    sort!(spinodals)
    unique!(spinodals)
    for eta in spinodals
        p, slope = _pressure_slope(ctx, eta)
        push!(samples, (eta, p, slope))
    end
    samples = _sort_samples(samples)
    return (ctx = ctx, samples = samples, spinodals = spinodals)
end

_pressure_tolerance(P::Float64) = max(1.0e-7, 3.0e-8 * P)

function _density_roots(isotherm, P::Float64)
    isotherm === nothing && return Float64[]
    ctx = isotherm.ctx
    samples = isotherm.samples
    candidates = Float64[]
    ftol = 5.0e-12 * max(P, 1.0e-100)

    for i in 1:(length(samples) - 1)
        a, pa, _ = samples[i]
        b, pb, _ = samples[i + 1]
        fa, fb = pa - P, pb - P
        fa == 0.0 && a > 0.0 && push!(candidates, a)
        fb == 0.0 && b > 0.0 && push!(candidates, b)
        signbit(fa) != signbit(fb) || continue

        # Preserve relative resolution for extremely dilute gas roots.
        if a == 0.0
            ideal_eta = ctx.beta * P / (R * ctx.T)
            small_b = 10.0 * ideal_eta
            if isfinite(small_b) && 0.0 < small_b < b
                small_fb = _pressure_eta(ctx, small_b) - P
                if isfinite(small_fb) && small_fb > 0.0
                    b, fb = small_b, small_fb
                end
            end
        end

        root = _bracket_zero(
            e -> _pressure_eta(ctx, e) - P, a, b, fa, fb; ftol = ftol
        )
        if root.ok && isfinite(root.x) && root.x > 0.0
            push!(candidates, root.x)
        end
    end

    sort!(candidates)
    result = Float64[]
    for eta in candidates
        0.0 < eta <= ETA_TOP || continue
        p, slope = _pressure_slope(ctx, eta)
        isfinite(p) && isfinite(slope) || continue
        abs(p - P) <= _pressure_tolerance(P) || continue
        slope >= -1.0e-9 || continue
        if isempty(result) || abs(eta - result[end]) >
                              2.0e-9 * max(eta, result[end], 1.0e-300)
            push!(result, eta)
        end
    end
    return result
end

function _select_root(isotherm, P::Float64, phase::String)
    roots = _density_roots(isotherm, P)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    ctx = isotherm.ctx
    best_eta = first(roots)
    best_g = Inf
    for eta in roots
        result = _at_eta(ctx, eta)
        rho = eta / ctx.beta
        z = P / (R * ctx.T * rho)
        g = result.a + z - 1.0 - log(z)
        if isfinite(g) && g < best_g
            best_g, best_eta = g, eta
        end
    end
    return isfinite(best_g) ? best_eta : nothing
end

# Residual chemical potentials follow A.32-A.33. Differentiating A.4 directly
# includes the explicit -(m_k-1)*log(g_kk) composition term missing in A.35.
function _thermo(T::Float64, rho::Float64, x::Vector{Float64}, model::Model;
                 P_target = nothing)
    xj = [_seed(x[i], i + 2) for i in eachindex(x)]
    result = _core(_seed(T, 1), _seed(rho, 2), xj, model)
    a = result.a.v
    zeos = result.Z.v
    z = P_target === nothing ? zeos : P_target / (R * T * rho)
    isfinite(a) && isfinite(zeos) && isfinite(z) && z > 0.0 || return nothing
    all(isfinite, result.a.d) || return nothing
    ax = [result.a.d[i + 2] for i in eachindex(x)]
    weighted = sum(x[i] * ax[i] for i in eachindex(x))
    common = a + z - 1.0 - weighted - log(z)
    lnphi = [common + ax[i] for i in eachindex(x)]
    all(isfinite, lnphi) || return nothing
    return (
        a = a,
        aT = result.a.d[1],
        arho = result.a.d[2],
        ax = ax,
        Z = z,
        Z_eos = zeos,
        P = rho * R * T * z,
        P_eos = rho * R * T * zeos,
        lnphi = lnphi
    )
end

function _failed_state(n::Int, message::String)
    return (
        rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, Z = NaN,
        Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
        Sres_PT_J_mol_K = NaN, Gres_J_mol = NaN,
        lnphi = fill(NaN, n), P_Pa = NaN,
        pressure_residual_Pa = NaN, converged = false, message = message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density.
Returns P_Pa, full Z, Ares_J_mol, and converged.
Zero density is supported. A finite negative pressure is a valid EOS evaluation.
"""
function evaluate_pressure(T_K, rho_mol_m3, x_input, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _density(rho_mol_m3)
    model = _model(m, sigma_A, epsilon_K, kij)
    x = _composition(x_input, length(model.m))
    ctx = _context(T, x, model)
    if !_valid_context(ctx)
        return (P_Pa = NaN, Z = NaN, Ares_J_mol = NaN,
                converged = false, message = "Numerical overflow in model context")
    end
    eta = rho * ctx.beta
    if !isfinite(eta) || !(0.0 <= eta < ETA_LIMIT)
        return (P_Pa = NaN, Z = NaN, Ares_J_mol = NaN,
                converged = false, message = "Packing fraction is outside the physical domain")
    end
    result = _at_eta(ctx, eta)
    P = rho * R * T * result.Z
    A = R * T * result.a
    ok = isfinite(P) && isfinite(result.Z) && isfinite(A)
    return (
        P_Pa = ok ? P : NaN,
        Z = ok ? result.Z : NaN,
        Ares_J_mol = ok ? A : NaN,
        converged = ok,
        message = ok ? "OK" : "Nonfinite EOS result"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. Phase is "stable", "vapor", or "liquid".
Sres_J_mol_K is the equal-density residual entropy used by the public reference.
Sres_PT_J_mol_K additionally includes R*log(Z), as in Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x_input, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase_input)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_input, n)
    mass = _masses(molar_mass_g_mol, n)
    phase = _phase(phase_input)
    ctx = _context(T, x, model)
    _valid_context(ctx) ||
        return _failed_state(n, "Numerical overflow in model context")
    focus = ctx.beta * P / (R * T)
    isotherm = _isotherm(ctx; focus = focus)
    isotherm === nothing &&
        return _failed_state(n, "Unable to construct a finite isotherm")
    eta = _select_root(isotherm, P, phase)
    eta === nothing &&
        return _failed_state(n, "No admissible mechanically stable density root found")
    rho = eta / ctx.beta
    properties = _thermo(T, rho, x, model; P_target = P)
    properties === nothing &&
        return _failed_state(n, "Nonfinite thermodynamic derivatives")

    z = properties.Z
    A = R * T * properties.a
    H = R * T * (-T * properties.aT + z - 1.0)
    S = R * (-T * properties.aT - properties.a)
    Spt = S + R * log(z)
    G = R * T * (properties.a + z - 1.0 - log(z))
    mass_density = rho * sum(x[i] * mass[i] for i in 1:n) * 1.0e-3
    pressure_residual = properties.P_eos - P
    if !all(isfinite, (rho, z, A, H, S, Spt, G, mass_density)) ||
       abs(pressure_residual) > _pressure_tolerance(P)
        return _failed_state(n, "State did not pass the final residual checks")
    end

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = mass_density,
        Z = z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        Sres_PT_J_mol_K = Spt,
        Gres_J_mol = G,
        lnphi = properties.lnphi,
        P_Pa = P,
        pressure_residual_Pa = pressure_residual,
        converged = true,
        message = "OK"
    )
end

# Pure-fluid saturation provides endpoint handling and mixture starting estimates.
function _saturation(T::Float64, model::Model)
    ctx = _context(T, [1.0], model)
    isotherm = _isotherm(ctx)
    isotherm === nothing && return nothing
    length(isotherm.spinodals) >= 2 || return nothing
    spinpressures = [_pressure_eta(ctx, e) for e in isotherm.spinodals]
    pmax = maximum(spinpressures)
    pmin = minimum(spinpressures)
    isfinite(pmax) && pmax > 0.0 || return nothing
    gap = pmax - max(pmin, 0.0)
    gap > 0.0 || return nothing
    high = pmax - 1.0e-9 * gap
    if pmin > 0.0
        low = pmin + 1.0e-9 * gap
    else
        span = clamp(20.0 + 12.0 * model.m[1] * model.epsilon[1] / T,
                     32.0, 600.0)
        low = exp(max(-700.0, log(pmax) - span))
    end
    0.0 < low < high || return nothing

    function saturation_residual(logp)
        P = exp(logp)
        roots = _density_roots(isotherm, P)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        el / ev > 1.0 + 1.0e-6 || return nothing
        rv, rl = ev / ctx.beta, el / ctx.beta
        outv, outl = _at_eta(ctx, ev), _at_eta(ctx, el)
        zv, zl = P / (R * T * rv), P / (R * T * rl)
        gv = outv.a + zv - 1.0 - log(zv)
        gl = outl.a + zl - 1.0 - log(zl)
        residual = gl - gv
        isfinite(residual) || return nothing
        return (
            P = P, rhoL = rl, rhoV = rv,
            residual = residual, norm = abs(residual)
        )
    end

    pressures = collect(range(log(low), log(high); length = 100))
    for fraction in range(0.01, 0.99; length = 25)
        push!(pressures, log(low + fraction * (high - low)))
    end
    sort!(pressures)
    unique!(pressures)

    previous = nothing
    previous_logp = NaN
    best = nothing
    for logp in pressures
        current = saturation_residual(logp)
        if current === nothing
            previous = nothing
            continue
        end
        if best === nothing || current.norm < best.norm
            best = current
        end
        current.norm <= 1.0e-10 && return current
        if previous !== nothing &&
           signbit(previous.residual) != signbit(current.residual)
            function f(lp)
                trial = saturation_residual(lp)
                return trial === nothing ? NaN : trial.residual
            end
            root = _bracket_zero(
                f, previous_logp, logp, previous.residual, current.residual;
                ftol = 1.0e-10, atol = 1.0e-12
            )
            if root.ok
                answer = saturation_residual(root.x)
                if answer !== nothing && answer.norm <= 2.0e-8
                    return answer
                end
            end
        end
        previous = current
        previous_logp = logp
    end
    return best !== nothing && best.norm <= 2.0e-8 ? best : nothing
end

function _logistic_pair(u::Float64)
    if u >= 0.0
        q = exp(-u)
        y = [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(u)
        y = [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
    return y ./ sum(y)
end

function _bubble_evaluate(T::Float64, x::Vector{Float64}, model::Model,
                          liquid_isotherm, logp::Float64, u::Float64)
    isfinite(logp) && isfinite(u) && -700.0 < logp < 700.0 &&
        abs(u) < 745.0 || return nothing
    P = exp(logp)
    y = _logistic_pair(u)
    all(v -> v > 0.0 && isfinite(v), y) || return nothing
    vapor_ctx = _context(T, y, model)
    _valid_context(vapor_ctx) || return nothing
    vapor_focus = vapor_ctx.beta * P / (R * T)
    vapor_isotherm = _isotherm(vapor_ctx; focus = vapor_focus)
    vapor_isotherm === nothing && return nothing

    liquid_roots = _density_roots(liquid_isotherm, P)
    vapor_roots = _density_roots(vapor_isotherm, P)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    el, ev = last(liquid_roots), first(vapor_roots)

    # When spinodals exist, enforce the requested outer branch.
    if length(liquid_isotherm.spinodals) >= 2 &&
       el + 1.0e-11 < last(liquid_isotherm.spinodals)
        return nothing
    end
    if length(vapor_isotherm.spinodals) >= 2 &&
       ev - 1.0e-11 > first(vapor_isotherm.spinodals)
        return nothing
    end

    rhoL = el / liquid_isotherm.ctx.beta
    rhoV = ev / vapor_ctx.beta
    separation = abs(log(rhoL / rhoV)) +
                 abs(x[1] - y[1]) + abs(x[2] - y[2])
    isfinite(separation) && separation > 1.0e-5 || return nothing

    liquid = _thermo(T, rhoL, x, model; P_target = P)
    vapor = _thermo(T, rhoV, y, model; P_target = P)
    liquid === nothing && return nothing
    vapor === nothing && return nothing
    r1 = log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1]
    r2 = log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    isfinite(r1) && isfinite(r2) || return nothing
    abs(liquid.P_eos - P) <= _pressure_tolerance(P) || return nothing
    abs(vapor.P_eos - P) <= _pressure_tolerance(P) || return nothing
    return (
        P = P, y = y, rhoL = rhoL, rhoV = rhoV,
        residual = (r1, r2), norm = max(abs(r1), abs(r2)),
        logp = logp, u = u, separation = separation,
        pressure_residual_L = liquid.P_eos - P,
        pressure_residual_V = vapor.P_eos - P
    )
end

function _bubble_column(f, current, coordinate::Int)
    h = 2.0e-4
    dp = coordinate == 1 ? h : 0.0
    du = coordinate == 2 ? h : 0.0
    plus = f(current.logp + dp, current.u + du)
    minus = f(current.logp - dp, current.u - du)
    if plus !== nothing && minus !== nothing
        return (
            (plus.residual[1] - minus.residual[1]) / (2.0 * h),
            (plus.residual[2] - minus.residual[2]) / (2.0 * h)
        )
    elseif plus !== nothing
        return (
            (plus.residual[1] - current.residual[1]) / h,
            (plus.residual[2] - current.residual[2]) / h
        )
    elseif minus !== nothing
        return (
            (current.residual[1] - minus.residual[1]) / h,
            (current.residual[2] - minus.residual[2]) / h
        )
    end
    return nothing
end

function _bubble_newton(f, logp::Float64, u::Float64)
    current = f(logp, u)
    current === nothing && return nothing
    for iteration in 1:45
        current.norm <= 1.0e-8 && return current
        c1 = _bubble_column(f, current, 1)
        c2 = _bubble_column(f, current, 2)
        c1 === nothing && return nothing
        c2 === nothing && return nothing
        j11, j21 = c1
        j12, j22 = c2
        all(isfinite, (j11, j12, j21, j22)) || return nothing
        determinant = j11 * j22 - j12 * j21
        scale = abs(j11 * j22) + abs(j12 * j21) + 1.0e-20
        abs(determinant) > 1.0e-11 * scale || return nothing
        r1, r2 = current.residual
        step_p = (-r1 * j22 + j12 * r2) / determinant
        step_u = (j21 * r1 - j11 * r2) / determinant
        all(isfinite, (step_p, step_u)) || return nothing
        limiter = max(1.0, abs(step_p) / 1.5, abs(step_u) / 3.0)
        step_p /= limiter
        step_u /= limiter

        accepted = nothing
        alpha = 1.0
        for trial_number in 1:14
            trial = f(current.logp + alpha * step_p,
                      current.u + alpha * step_u)
            if trial !== nothing &&
               (trial.norm <= 1.0e-8 ||
                trial.norm < current.norm * (1.0 - 1.0e-4 * alpha))
                accepted = trial
                break
            end
            alpha *= 0.5
        end
        accepted === nothing && return nothing
        current = accepted
    end
    return current.norm <= 1.0e-8 ? current : nothing
end

function _failed_bubble(message::String)
    return (
        P_Pa = NaN, y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        fugacity_log_residual = [NaN, NaN],
        converged = false, message = message
    )
end

function _bubble_success(answer)
    return (
        P_Pa = answer.P,
        y_vapor = answer.y ./ sum(answer.y),
        rho_liquid_mol_m3 = answer.rhoL,
        rho_vapor_mol_m3 = answer.rhoV,
        fugacity_log_residual = collect(answer.residual),
        pressure_residual_liquid_Pa = answer.pressure_residual_L,
        pressure_residual_vapor_Pa = answer.pressure_residual_V,
        converged = true,
        message = "OK"
    )
end

_logsumexp(a::Float64, b::Float64) =
    max(a, b) + log1p(exp(min(a, b) - max(a, b)))

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point by equality of component fugacities.
Pure-composition endpoints are handled by a pure-fluid saturation calculation.
No solution, unresolved critical behavior, or failed iteration returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] > 0.0 ? 1 : 2
        saturation = _saturation(T, _pure_model(model, active))
        saturation === nothing &&
            return _failed_bubble("No distinct pure-fluid saturation phases found")
        return (
            P_Pa = saturation.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = saturation.rhoL,
            rho_vapor_mol_m3 = saturation.rhoV,
            fugacity_log_residual = [
                i == active ? saturation.residual : 0.0 for i in 1:2
            ],
            converged = true,
            message = "OK: pure-composition endpoint"
        )
    end

    liquid_ctx = _context(T, x, model)
    _valid_context(liquid_ctx) ||
        return _failed_bubble("Numerical overflow in liquid model context")
    liquid_isotherm = _isotherm(liquid_ctx)
    liquid_isotherm === nothing &&
        return _failed_bubble("Unable to construct the liquid isotherm")

    # These parameter-based estimates initialize the solver only.
    # Every accepted result is obtained from the full PC-SAFT equations.
    estimates = zeros(2)
    characteristic = zeros(2)
    for i in 1:2
        characteristic[i] = R * T /
            (NUMBER_DENSITY_FACTOR * model.m[i] * model.sigma[i]^3)
        isfinite(characteristic[i]) && characteristic[i] > 0.0 ||
            return _failed_bubble("Unable to form finite pressure scales")
        pure = _saturation(T, _pure_model(model, i))
        if pure === nothing
            estimates[i] = clamp(
                log(characteristic[i]) -
                4.0 * model.m[i] * model.epsilon[i] / T, -650.0, 650.0
            )
        else
            estimates[i] = log(pure.P)
        end
    end
    logw1 = log(x[1]) + estimates[1]
    logw2 = log(x[2]) + estimates[2]
    logp0 = clamp(_logsumexp(logw1, logw2), -650.0, 650.0)
    u0 = clamp(logw1 - logw2, -740.0, 740.0)
    ux = log(x[1]) - log(x[2])
    f = (lp, u) -> _bubble_evaluate(T, x, model, liquid_isotherm, lp, u)

    for offset in (0.0, -1.0, 1.0)
        answer = _bubble_newton(f, logp0 + offset, u0)
        answer !== nothing && return _bubble_success(answer)
    end

    logscale = 0.5 * (log(characteristic[1]) + log(characteristic[2]))
    pressure_seeds = [logp0 + offset for offset in (-4.0, -2.0, 0.0, 2.0, 4.0)]
    append!(pressure_seeds, [logscale + offset for offset in
                            (-18.0, -12.0, -8.0, -5.0, -3.0, -1.0, 1.0)])
    pressure_seeds = unique(clamp.(pressure_seeds, -650.0, 650.0))
    composition_seeds = unique(clamp.(
        [u0, ux, ux - 2.0, ux + 2.0, ux - 6.0, ux + 6.0],
        -740.0, 740.0
    ))

    candidates = Any[]
    for lp in pressure_seeds, u in composition_seeds
        candidate = f(lp, u)
        if candidate !== nothing
            candidate.norm <= 1.0e-8 && return _bubble_success(candidate)
            push!(candidates, candidate)
        end
    end
    sort!(candidates; by = candidate -> candidate.norm)
    for i in 1:min(length(candidates), 14)
        candidate = candidates[i]
        answer = _bubble_newton(f, candidate.logp, candidate.u)
        answer !== nothing && return _bubble_success(answer)
    end
    return _failed_bubble(
        "No distinct vapor-liquid solution passed the equilibrium checks"
    )
end

end