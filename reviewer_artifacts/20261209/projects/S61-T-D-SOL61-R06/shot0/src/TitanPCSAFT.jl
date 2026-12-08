module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const NUMBER_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Tuple indices 1:7 represent i = 0:6.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
)

# A small, internal first-order forward differentiation type.
# Its immutable derivative tuples avoid shared mutable differentiation state.
struct Jet{N}
    v::Float64
    g::NTuple{N,Float64}
end

Base.:+(a::Jet{N}, b::Jet{N}) where {N} =
    Jet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N))
Base.:+(a::Jet{N}, b::Real) where {N} = Jet(a.v + Float64(b), a.g)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet{N}) where {N} = Jet(-a.v, ntuple(i -> -a.g[i], N))
Base.:-(a::Jet{N}, b::Jet{N}) where {N} =
    Jet(a.v - b.v, ntuple(i -> a.g[i] - b.g[i], N))
Base.:-(a::Jet{N}, b::Real) where {N} = Jet(a.v - Float64(b), a.g)
Base.:-(a::Real, b::Jet{N}) where {N} =
    Jet(Float64(a) - b.v, ntuple(i -> -b.g[i], N))

Base.:*(a::Jet{N}, b::Jet{N}) where {N} =
    Jet(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N))
Base.:*(a::Jet{N}, b::Real) where {N} =
    Jet(a.v * Float64(b), ntuple(i -> a.g[i] * Float64(b), N))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet{N}, b::Jet{N}) where {N}
    v = a.v / b.v
    Jet(v, ntuple(i -> (a.g[i] - v * b.g[i]) / b.v, N))
end
Base.:/(a::Jet{N}, b::Real) where {N} =
    Jet(a.v / Float64(b), ntuple(i -> a.g[i] / Float64(b), N))
function Base.:/(a::Real, b::Jet{N}) where {N}
    v = Float64(a) / b.v
    Jet(v, ntuple(i -> -v * b.g[i] / b.v, N))
end

function Base.:^(a::Jet{N}, p::Integer) where {N}
    if p == 0
        return Jet(1.0, ntuple(_ -> 0.0, N))
    elseif p == 1
        return a
    end
    v = a.v^p
    factor = p * a.v^(p - 1)
    Jet(v, ntuple(i -> factor * a.g[i], N))
end

function Base.exp(a::Jet{N}) where {N}
    v = exp(a.v)
    Jet(v, ntuple(i -> v * a.g[i], N))
end
Base.log(a::Jet{N}) where {N} =
    Jet(log(a.v), ntuple(i -> a.g[i] / a.v, N))
Base.log1p(a::Jet{N}) where {N} =
    Jet(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), N))

_primal(a::Real) = Float64(a)
_primal(a::Jet) = a.v
_zero(a::Real) = 0.0
_zero(a::Jet{N}) where {N} = Jet(0.0, ntuple(_ -> 0.0, N))
_seed(v, n::Int, k::Int) =
    Jet(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, n))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    v
end

function _nonnegative(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v >= 0.0 ||
        throw(ArgumentError("$label must be finite and nonnegative"))
    v
end

function _vector(value, label, n::Int)
    value isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    length(value) == n ||
        throw(ArgumentError("$label must have length $n"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real values"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite values"))
    result
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    nc = length(x)
    nc in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    xx = _vector(x, "x", nc)
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m", nc)
    ss = _vector(sigma_A, "sigma_A", nc)
    ee = _vector(epsilon_K, "epsilon_K", nc)
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("all segment energies must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (nc, nc) ||
        throw(ArgumentError("kij must have dimensions ($nc, $nc)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real values"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:nc
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):nc
            tolerance = 1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i]))
            abs(kk[i, j] - kk[j, i]) <= tolerance ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    T, xx, Parameters(mm, ss, ee, kk)
end

function _masses(molar_mass_g_mol, nc)
    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol", nc)
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    masses
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(strip(String(phase)))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph
end

# Prepare temperature/composition coefficients once for density root searches.
# This function also accepts Jet inputs. Composition derivatives are taken
# independently, without renormalizing the differentiated composition.
function _prepare(T, x, p::Parameters)
    nc = length(x)
    d = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:nc
    ]
    base = x[1] + 0.0 * T
    s0 = _zero(base)
    s1 = _zero(base)
    s2 = _zero(base)
    s3 = _zero(base)
    for i in 1:nc
        xm = x[i] * p.m[i]
        s0 = s0 + xm
        s1 = s1 + xm * d[i]
        s2 = s2 + xm * d[i]^2
        s3 = s3 + xm * d[i]^3
    end

    # Density-independent ratios remove the apparent singularities of A.6
    # as the density approaches zero.
    hsratio1 = s1 * s2 / (s0 * s3)
    hsratio2 = s2^3 / (s0 * s3^2)
    contact = [0.5 * d[i] * s2 / s3 for i in 1:nc]

    q1 = (s0 - 1.0) / s0
    q2 = q1 * (s0 - 2.0) / s0
    aa = ntuple(j -> A0[j] + q1 * A1[j] + q2 * A2[j], 7)
    bb = ntuple(j -> B0[j] + q1 * B1[j] + q2 * B2[j], 7)

    S1 = _zero(base)
    S2 = _zero(base)
    for i in 1:nc, j in 1:nc
        sigma = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        epsilon = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                  (1.0 - p.kij[i, j])
        eT = epsilon / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigma^3
        S1 = S1 + weight * eT
        S2 = S2 + weight * eT^2
    end

    (
        x = x, m = p.m, mbar = s0, s3 = s3,
        hsratio1 = hsratio1, hsratio2 = hsratio2,
        contact = contact, aa = aa, bb = bb, S1 = S1, S2 = S2,
    )
end

function _usable_terms(t)
    scalars = (t.mbar, t.s3, t.hsratio1, t.hsratio2, t.S1, t.S2)
    all(v -> isfinite(_primal(v)), scalars) &&
        _primal(t.mbar) > 0.0 && _primal(t.s3) > 0.0 &&
        all(v -> isfinite(_primal(v)), t.contact) &&
        all(v -> isfinite(_primal(v)), t.aa) &&
        all(v -> isfinite(_primal(v)), t.bb)
end

# One shared reduced Helmholtz model and its analytic density derivative.
# eta is packing fraction; number density n is molecules per angstrom^3.
function _eos(eta, t)
    u = 1.0 - eta
    n = (6.0 / pi) * eta / t.s3

    ahs = 3.0 * eta * t.hsratio1 / u +
          eta * t.hsratio2 / u^2 +
          (t.hsratio2 - 1.0) * log1p(-eta)

    Zhs = eta / u +
          3.0 * eta * t.hsratio1 / u^2 +
          eta^2 * (3.0 - eta) * t.hsratio2 / u^3

    ahc = t.mbar * ahs
    Zhc = t.mbar * Zhs
    for i in eachindex(t.x)
        c = t.contact[i]
        g = 1.0 / u + 3.0 * c * eta / u^2 +
            2.0 * c^2 * eta^2 / u^3
        eta_g_eta = eta / u^2 +
                    c * (3.0 * eta / u^2 + 6.0 * eta^2 / u^3) +
                    c^2 * (4.0 * eta^2 / u^3 + 6.0 * eta^3 / u^4)
        chain_weight = t.x[i] * (t.m[i] - 1.0)
        ahc = ahc - chain_weight * log(g)
        Zhc = Zhc - chain_weight * eta_g_eta / g
    end

    I1 = _zero(eta + t.aa[1])
    I2 = _zero(eta + t.bb[1])
    D1 = _zero(eta + t.aa[1])
    D2 = _zero(eta + t.bb[1])
    for j in 7:-1:1
        I1 = t.aa[j] + eta * I1
        I2 = t.bb[j] + eta * I2
        # D1 and D2 are derivatives of eta*I, rather than of I alone.
        D1 = j * t.aa[j] + eta * D1
        D2 = j * t.bb[j] + eta * D2
    end

    C1 = 1.0 / (
        1.0 +
        t.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - t.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u^2 * (2.0 - eta)^2)
    )
    C2 = -C1^2 * (
        t.mbar * (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5 +
        (1.0 - t.mbar) *
        (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
        (u^3 * (2.0 - eta)^3)
    )

    adisp = -2.0 * pi * n * I1 * t.S1 -
            pi * n * t.mbar * C1 * I2 * t.S2
    Zdisp = -2.0 * pi * n * D1 * t.S1 -
            pi * n * t.mbar * (C1 * D2 + C2 * eta * I2) * t.S2

    (
        a = ahc + adisp,
        Z = 1.0 + Zhc + Zdisp,
        eta = eta,
        Z_hc = Zhc,
        Z_disp = Zdisp,
    )
end

function _helmholtz(T, n, x, p)
    t = _prepare(T, x, p)
    eta = (pi / 6.0) * n * t.s3
    _eos(eta, t)
end

_finite_eos(e) =
    all(v -> isfinite(_primal(v)), (e.a, e.Z, e.eta, e.Z_hc, e.Z_disp))

function _pressure_failure(reason)
    (
        P_Pa = NaN, Z = NaN, Ares_J_mol = NaN,
        converged = false, reason = reason,
    )
end

function _state_failure(nc, reason)
    (
        rho_mol_m3 = NaN, Z = NaN, Ares_J_mol = NaN,
        Hres_J_mol = NaN, Sres_J_mol_K = NaN,
        Sres_PT_J_mol_K = NaN,
        lnphi = fill(NaN, nc), mu_res_RT = fill(NaN, nc),
        converged = false, reason = reason,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density.
Density is in mol/m^3; sigma_A is in angstrom; epsilon_K is epsilon/kB in K.
A zero density is accepted and gives the exact ideal-gas limiting values.
Negative calculated pressure is possible for a constrained homogeneous density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _nonnegative(rho_mol_m3, "rho_mol_m3")
    t = _prepare(T, xx, p)
    _usable_terms(t) ||
        return _pressure_failure("parameters exceed the numerical range")

    eta = (pi / 6.0) * rho * NUMBER_FACTOR * t.s3
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below $ETA_MAX"))
    e = _eos(eta, t)
    _finite_eos(e) ||
        return _pressure_failure("nonfinite Helmholtz or pressure calculation")
    P = R * T * rho * e.Z
    A = R * T * e.a
    isfinite(P) && isfinite(A) ||
        return _pressure_failure("pressure or energy exceeds the numerical range")
    (
        P_Pa = P, Z = e.Z, Ares_J_mol = A,
        eta = eta, converged = true,
    )
end

# Dimensionless pressure eta*Z and its derivative at fixed T and composition.
function _pd(eta::Float64, t)
    e = _eos(Jet(eta, (1.0,)), t)
    Z = e.Z
    (v = eta * Z.v, d = Z.v + eta * Z.g[1])
end

function _dedup(values; rtol = 1.0e-9)
    vv = sort(filter(isfinite, Float64.(values)))
    result = Float64[]
    for v in vv
        if isempty(result) ||
           abs(v - result[end]) > rtol * max(abs(v), abs(result[end]), 1.0e-12)
            push!(result, v)
        end
    end
    result
end

function _bisect_scalar(f, lo::Float64, hi::Float64; rtol = 1.0e-12)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) || return NaN
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) == signbit(fh) && return NaN
    for _ in 1:140
        mid = lo + 0.5 * (hi - lo)
        fm = f(mid)
        isfinite(fm) || return NaN
        if fm == 0.0 || hi - lo <= rtol * max(abs(mid), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
            fh = fm
        end
    end
    lo + 0.5 * (hi - lo)
end

# Local minimization supplements the grid when two nearby spinodals lie
# between grid points near a critical state.
function _golden_minimum(f, lo::Float64, hi::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = hi - ratio * (hi - lo)
    d = lo + ratio * (hi - lo)
    fc = f(c)
    fd = f(d)
    for _ in 1:44
        if fc <= fd
            hi = d
            d = c
            fd = fc
            c = hi - ratio * (hi - lo)
            fc = f(c)
        else
            lo = c
            c = d
            fc = fd
            d = lo + ratio * (hi - lo)
            fd = f(d)
        end
    end
    fc <= fd ? c : d
end

struct DensityProfile{C}
    coeff::C
    scale::Float64
    bounds::Vector{Float64}
end

function _make_profile(T::Float64, t)
    _usable_terms(t) || return nothing
    scale = R * T * (6.0 / pi) / (t.s3 * NUMBER_FACTOR)
    isfinite(scale) && scale > 0.0 || return nothing

    nodes = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.01), length = 90))),
        collect(range(0.01, ETA_MAX, length = 641)),
    )
    nodes = sort(unique(nodes))
    slope = [_pd(eta, t).d for eta in nodes]
    all(isfinite, slope) || return nothing
    derivative(eta) = _pd(eta, t).d
    stationary = Float64[]

    for i in 1:(length(nodes) - 1)
        if slope[i] == 0.0 && nodes[i] > 0.0
            push!(stationary, nodes[i])
        end
        if signbit(slope[i]) != signbit(slope[i + 1])
            push!(stationary, _bisect_scalar(derivative, nodes[i], nodes[i + 1]))
        end
    end

    for i in 2:(length(nodes) - 1)
        ismin = slope[i] < slope[i - 1] && slope[i] < slope[i + 1]
        ismax = slope[i] > slope[i - 1] && slope[i] > slope[i + 1]
        if ismin || ismax
            direction = ismin ? 1.0 : -1.0
            optimum = _golden_minimum(
                eta -> direction * derivative(eta), nodes[i - 1], nodes[i + 1],
            )
            ds = derivative(optimum)
            if isfinite(ds)
                if signbit(ds) != signbit(slope[i - 1])
                    push!(stationary, _bisect_scalar(
                        derivative, nodes[i - 1], optimum,
                    ))
                end
                if signbit(ds) != signbit(slope[i + 1])
                    push!(stationary, _bisect_scalar(
                        derivative, optimum, nodes[i + 1],
                    ))
                end
            end
        end
    end

    stationary = filter(v -> 0.0 < v < ETA_MAX, _dedup(stationary))
    DensityProfile(t, scale, vcat([0.0], stationary, [ETA_MAX]))
end

function _solve_density_interval(profile, q, lo, hi, fl, fh)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    signbit(fl) == signbit(fh) && return NaN

    eta = lo < q < hi ? q : lo + 0.5 * (hi - lo)
    best = eta
    best_error = Inf
    for _ in 1:140
        pd = _pd(eta, profile.coeff)
        f = pd.v - q
        isfinite(f) && isfinite(pd.d) || return NaN
        if abs(f) < best_error
            best = eta
            best_error = abs(f)
        end
        if abs(f) <= 5.0e-12 * q
            return eta
        end

        if signbit(f) == signbit(fl)
            lo = eta
            fl = f
        else
            hi = eta
            fh = f
        end
        if hi - lo <= 2.0e-13 * max(abs(eta), 1.0e-20)
            return best
        end

        candidate = pd.d == 0.0 ? NaN : eta - f / pd.d
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        if candidate == eta
            return best
        end
        eta = candidate
    end
    best
end

function _density_roots(profile, P::Float64)
    q = P / profile.scale
    isfinite(q) && q > 0.0 || return Float64[]
    roots = Float64[]
    b = profile.bounds
    for i in 1:(length(b) - 1)
        lo = b[i]
        hi = b[i + 1]
        fl = _pd(lo, profile.coeff).v - q
        fh = _pd(hi, profile.coeff).v - q
        isfinite(fl) && isfinite(fh) || continue
        if fl == 0.0 || fh == 0.0 || signbit(fl) != signbit(fh)
            eta = _solve_density_interval(profile, q, lo, hi, fl, fh)
            if isfinite(eta) && 0.0 < eta < ETA_MAX
                pd = _pd(eta, profile.coeff)
                Pback = profile.scale * pd.v
                tolerance = max(1.0e-7 * P, 1.0e-6)
                if pd.d > 0.0 && isfinite(Pback) &&
                   abs(Pback - P) <= tolerance
                    push!(roots, eta)
                end
            end
        end
    end
    _dedup(roots)
end

_gibbs_reduced(e) = e.a + (e.Z - 1.0) - log(e.Z)

function _properties(T, P, x, p, masses, profile, eta)
    nc = length(x)
    t = profile.coeff
    rho = (6.0 / pi) * eta / (t.s3 * NUMBER_FACTOR)
    e = _eos(eta, t)
    _finite_eos(e) && e.Z > 0.0 && isfinite(rho) && rho > 0.0 ||
        return _state_failure(nc, "nonfinite or inadmissible homogeneous state")
    Pback = R * T * rho * e.Z
    abs(Pback - P) <= max(1.0e-7 * P, 1.0e-6) ||
        return _state_failure(nc, "density root did not reproduce pressure")

    # Seed n, T, and all x_i independently.
    nvar = nc + 2
    nj = _seed(rho * NUMBER_FACTOR, nvar, 1)
    Tj = _seed(T, nvar, 2)
    xj = [_seed(x[i], nvar, i + 2) for i in 1:nc]
    differentiated = _helmholtz(Tj, nj, xj, p)
    a = differentiated.a
    _finite_eos(differentiated) && all(isfinite, a.g) ||
        return _state_failure(nc, "nonfinite Helmholtz derivatives")

    weighted_gradient = sum(x[i] * a.g[i + 2] for i in 1:nc)
    mu = [
        a.v + e.Z - 1.0 + a.g[i + 2] - weighted_gradient
        for i in 1:nc
    ]
    lnZ = log(e.Z)
    lnphi = [mu[i] - lnZ for i in 1:nc]

    A = R * T * a.v
    H = R * T * (-T * a.g[2] + e.Z - 1.0)
    # The frozen public table uses entropy relative to the ideal gas at
    # the same temperature and density (Appendix A.47, volume convention).
    S_rhoT = R * (-a.v - T * a.g[2])
    S_PT = S_rhoT + R * lnZ
    rho_mass = rho * sum(x[i] * masses[i] * 1.0e-3 for i in 1:nc)
    all(isfinite, (A, H, S_rhoT, S_PT, rho_mass)) &&
        all(isfinite, mu) && all(isfinite, lnphi) ||
        return _state_failure(nc, "nonfinite thermodynamic properties")

    (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho_mass,
        Z = e.Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S_rhoT,
        Sres_PT_J_mol_K = S_PT,
        lnphi = lnphi,
        mu_res_RT = mu,
        P_Pa = Pback,
        T_K = T,
        eta = eta,
        converged = true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous PC-SAFT state. Phase is "stable", "vapor", or "liquid".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the root of minimum homogeneous Gibbs energy.

Sres_J_mol_K uses the fixed-density residual entropy convention of the frozen
public table. Sres_PT_J_mol_K adds R*log(Z), giving the residual entropy at
the same pressure and temperature as the ideal-gas reference.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    ph = _phase(phase)
    t = _prepare(T, xx, p)
    profile = _make_profile(T, t)
    profile === nothing &&
        return _state_failure(length(xx), "parameters exceed the numerical range")
    roots = _density_roots(profile, P)
    isempty(roots) &&
        return _state_failure(
            length(xx),
            "no mechanically stable density root resolved below the packing limit",
        )

    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        energies = [_gibbs_reduced(_eos(root, t)) for root in roots]
        roots[argmin(energies)]
    end
    _properties(T, P, xx, p, masses, profile, eta)
end

function _branch(T, P, x, p, masses, profile, liquid)
    roots = _density_roots(profile, P)
    isempty(roots) && return nothing
    eta = liquid ? last(roots) : first(roots)
    state = _properties(T, P, x, p, masses, profile, eta)
    state.converged ? state : nothing
end

function _bubble_failure(nc, reason)
    (
        P_Pa = NaN,
        y_vapor = fill(NaN, nc),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        reason = reason,
    )
end

function _pure_gap(profile, P)
    roots = _density_roots(profile, P)
    length(roots) >= 2 || return nothing
    ev = first(roots)
    el = last(roots)
    el > ev * (1.0 + 1.0e-6) || return nothing
    vapor = _eos(ev, profile.coeff)
    liquid = _eos(el, profile.coeff)
    vapor.Z > 0.0 && liquid.Z > 0.0 || return nothing
    gap = _gibbs_reduced(liquid) - _gibbs_reduced(vapor)
    isfinite(gap) || return nothing
    (gap = gap, eta_liquid = el, eta_vapor = ev)
end

function _pure_result(profile, P, gap)
    factor = (6.0 / pi) / (profile.coeff.s3 * NUMBER_FACTOR)
    (
        P = P,
        rho_liquid = factor * gap.eta_liquid,
        rho_vapor = factor * gap.eta_vapor,
    )
end

function _refine_pure(profile, ul, ur, gl, gr)
    best_u = abs(gl.gap) <= abs(gr.gap) ? ul : ur
    best_g = abs(gl.gap) <= abs(gr.gap) ? gl : gr
    for _ in 1:100
        u = ul + 0.5 * (ur - ul)
        g = _pure_gap(profile, exp(u))
        g === nothing && return nothing
        if abs(g.gap) < abs(best_g.gap)
            best_u = u
            best_g = g
        end
        if abs(g.gap) <= 2.0e-10
            return _pure_result(profile, exp(u), g)
        end
        if signbit(g.gap) == signbit(gl.gap)
            ul = u
            gl = g
        else
            ur = u
            gr = g
        end
        ur - ul <= 2.0e-12 && break
    end
    abs(best_g.gap) <= 1.0e-8 ?
        _pure_result(profile, exp(best_u), best_g) : nothing
end

# Pure saturation is obtained from Gibbs/fugacity equality, not from a
# vapor-pressure correlation or a lookup table.
function _pure_saturation(T, p::Parameters, component)
    i = component
    pure = Parameters(
        [p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(Float64, 1, 1),
    )
    t = _prepare(T, [1.0], pure)
    profile = _make_profile(T, t)
    profile === nothing && return nothing
    length(profile.bounds) >= 4 || return nothing
    extrema_pressures = [
        profile.scale * _pd(eta, t).v
        for eta in profile.bounds[2:(end - 1)]
    ]
    all(isfinite, extrema_pressures) || return nothing
    upper = maximum(extrema_pressures)
    lower = max(0.0, minimum(extrema_pressures))
    upper > lower && upper > 0.0 || return nothing
    width = upper - lower
    plo = lower > 0.0 ? lower + 1.0e-8 * width : upper * 1.0e-12
    phi = upper - 1.0e-8 * width
    isfinite(plo) && isfinite(phi) && 0.0 < plo < phi || return nothing

    sample_u = sort(unique(vcat(
        collect(range(log(plo), log(phi), length = 80)),
        log.(collect(range(plo, phi, length = 80))),
    )))
    previous = nothing
    for u in sample_u
        g = _pure_gap(profile, exp(u))
        g === nothing && continue
        if abs(g.gap) <= 2.0e-10
            return _pure_result(profile, exp(u), g)
        end
        if previous !== nothing
            if signbit(g.gap) != signbit(previous.g.gap)
                result = _refine_pure(
                    profile, previous.u, u, previous.g, g,
                )
                result !== nothing && return result
            end
        end
        previous = (u = u, g = g)
    end
    nothing
end

# A stable logistic representation, retaining both small mole fractions
# even when the larger one rounds to one in floating-point arithmetic.
function _vapor_composition(v)
    if v >= 0.0
        z = exp(-v)
        denominator = 1.0 + z
        y = [1.0 / denominator, z / denominator]
        logs = (-log1p(z), -v - log1p(z))
    else
        z = exp(v)
        denominator = 1.0 + z
        y = [z / denominator, 1.0 / denominator]
        logs = (v - log1p(z), -log1p(z))
    end
    y, logs
end

function _bubble_residual(T, x, p, masses, liquid_profile, u, v)
    isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) <= 700.0 ||
        return nothing
    P = exp(u)
    y, logy = _vapor_composition(v)
    all(z -> isfinite(z) && z > 0.0, y) || return nothing
    liquid = _branch(T, P, x, p, masses, liquid_profile, true)
    liquid === nothing && return nothing

    vapor_terms = _prepare(T, y, p)
    vapor_profile = _make_profile(T, vapor_terms)
    vapor_profile === nothing && return nothing
    vapor = _branch(T, P, y, p, masses, vapor_profile, false)
    vapor === nothing && return nothing

    f1 = log(x[1]) + liquid.lnphi[1] - logy[1] - vapor.lnphi[1]
    f2 = log(x[2]) + liquid.lnphi[2] - logy[2] - vapor.lnphi[2]
    isfinite(f1) && isfinite(f2) || return nothing
    (
        f1 = f1, f2 = f2, P = P, y = y, logy = logy,
        rho_liquid = liquid.rho_mol_m3,
        rho_vapor = vapor.rho_mol_m3,
        lnphi_liquid = liquid.lnphi,
        lnphi_vapor = vapor.lnphi,
    )
end

_residual_norm(r) = max(abs(r.f1), abs(r.f2))
_distinct_phases(r) =
    r.rho_liquid > (1.0 + 1.0e-6) * r.rho_vapor

function _bubble_acceptable(r)
    r !== nothing && _distinct_phases(r) &&
        _residual_norm(r) <= 1.0e-8 &&
        abs(sum(r.y) - 1.0) <= 1.0e-12
end

function _bubble_result(r)
    (
        P_Pa = r.P,
        y_vapor = copy(r.y),
        rho_liquid_mol_m3 = r.rho_liquid,
        rho_vapor_mol_m3 = r.rho_vapor,
        fugacity_log_residual = _residual_norm(r),
        converged = true,
    )
end

function _difference(plus, minus, center, h)
    if plus !== nothing && minus !== nothing
        return (
            (plus.f1 - minus.f1) / (2.0 * h),
            (plus.f2 - minus.f2) / (2.0 * h),
        )
    elseif plus !== nothing
        return (
            (plus.f1 - center.f1) / h,
            (plus.f2 - center.f2) / h,
        )
    elseif minus !== nothing
        return (
            (center.f1 - minus.f1) / h,
            (center.f2 - minus.f2) / h,
        )
    end
    nothing
end

function _newton_bubble(T, x, p, masses, profile, u0, v0)
    u = u0
    v = v0
    residual(uu, vv) = _bubble_residual(T, x, p, masses, profile, uu, vv)
    r = residual(u, v)
    r === nothing && return nothing

    for _ in 1:65
        _bubble_acceptable(r) && return _bubble_result(r)
        # Reject the homogeneous solution y=x, rho_L=rho_V.
        _residual_norm(r) <= 1.0e-8 && !_distinct_phases(r) && return nothing

        hu = 2.0e-5
        hv = 2.0e-5 * max(1.0, abs(v))
        ju = _difference(residual(u + hu, v), residual(u - hu, v), r, hu)
        jv = _difference(residual(u, v + hv), residual(u, v - hv), r, hv)
        ju === nothing && return nothing
        jv === nothing && return nothing
        j11, j21 = ju
        j12, j22 = jv
        det = j11 * j22 - j12 * j21
        magnitude = abs(j11 * j22) + abs(j12 * j21)
        isfinite(det) && abs(det) > 64.0 * eps(Float64) * magnitude ||
            return nothing

        du = (-r.f1 * j22 + r.f2 * j12) / det
        dv = (-j11 * r.f2 + j21 * r.f1) / det
        isfinite(du) && isfinite(dv) || return nothing
        step = min(
            1.0,
            2.0 / max(abs(du), 1.0e-300),
            4.0 / max(abs(dv), 1.0e-300),
        )
        oldnorm = _residual_norm(r)
        accepted = false
        for _ in 1:20
            unew = u + step * du
            vnew = v + step * dv
            trial = residual(unew, vnew)
            if trial !== nothing &&
               (_bubble_acceptable(trial) ||
                _residual_norm(trial) < oldnorm * (1.0 - 1.0e-4 * step))
                u = unew
                v = vnew
                r = trial
                accepted = true
                break
            end
            step *= 0.5
        end
        accepted || return nothing
    end
    _bubble_acceptable(r) ? _bubble_result(r) : nothing
end

_logsumexp(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

# At fixed pressure, solve vapor composition by normalized fugacity weights.
function _successive_vapor(T, x, p, masses, profile, u, v0)
    v = clamp(v0, -690.0, 690.0)
    for _ in 1:140
        r = _bubble_residual(T, x, p, masses, profile, u, v)
        r === nothing && return nothing
        l1 = r.f1 + r.logy[1]
        l2 = r.f2 + r.logy[2]
        target = clamp(l1 - l2, -690.0, 690.0)
        if abs(target - v) <= 1.0e-9
            _distinct_phases(r) || return nothing
            return (sumlog = _logsumexp(l1, l2), r = r, v = v)
        end
        v += 0.6 * clamp(target - v, -8.0, 8.0)
    end
    nothing
end

function _refine_binary(
    T, x, p, masses, profile, ul, ur, left, right,
)
    for _ in 1:65
        u = ul + 0.5 * (ur - ul)
        v0 = 0.5 * (left.v + right.v)
        middle = _successive_vapor(T, x, p, masses, profile, u, v0)
        if middle === nothing
            return _newton_bubble(T, x, p, masses, profile, u, v0)
        end
        _bubble_acceptable(middle.r) && return _bubble_result(middle.r)
        if signbit(middle.sumlog) == signbit(left.sumlog)
            ul = u
            left = middle
        else
            ur = u
            right = middle
        end
        if ur - ul <= 2.0e-10
            return _newton_bubble(T, x, p, masses, profile, u, middle.v)
        end
    end
    nothing
end

function _scan_binary(T, x, p, masses, profile, u0, v0, extra_pressures)
    points = collect(range(
        max(-680.0, u0 - 10.0), min(680.0, u0 + 8.0), length = 65,
    ))
    for P in extra_pressures
        if isfinite(P) && P > 0.0
            u = log(P)
            if -680.0 < u < 680.0
                append!(points, [u - 1.0e-5, u, u + 1.0e-5])
            end
        end
    end
    points = sort(unique(points))
    previous = nothing
    warm = v0
    for u in points
        current = _successive_vapor(T, x, p, masses, profile, u, warm)
        current === nothing && continue
        warm = current.v
        _bubble_acceptable(current.r) && return _bubble_result(current.r)
        if previous !== nothing &&
           signbit(current.sumlog) != signbit(previous.current.sumlog)
            result = _refine_binary(
                T, x, p, masses, profile,
                previous.u, u, previous.current, current,
            )
            result !== nothing && return result
        end
        previous = (u = u, current = current)
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point from component fugacity equality.
Pure endpoints are supported, as is a one-component saturation call.
A successful result has positive pressure, normalized vapor composition,
distinct liquid/vapor densities, and maximum log-fugacity residual <= 1e-8.
Failure is reported with converged=false and a reason.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    nc = length(x)
    masses = _masses(molar_mass_g_mol, nc)

    if nc == 1 || any(v -> v == 0.0, x)
        component = argmax(x)
        pure = _pure_saturation(T, p, component)
        pure === nothing &&
            return _bubble_failure(nc, "pure saturation was not resolved")
        return (
            P_Pa = pure.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = pure.rho_liquid,
            rho_vapor_mol_m3 = pure.rho_vapor,
            converged = true,
        )
    end

    liquid_terms = _prepare(T, x, p)
    profile = _make_profile(T, liquid_terms)
    profile === nothing &&
        return _bubble_failure(nc, "parameters exceed the numerical range")

    volatility = zeros(Float64, 2)
    extra_pressures = Float64[]
    for i in 1:2
        pure = _pure_saturation(T, p, i)
        if pure !== nothing
            volatility[i] = pure.P
            push!(extra_pressures, pure.P)
        else
            # Dimensionless, parameter-based initialization only.
            # The converged result is always determined by the PC-SAFT EOS.
            log_characteristic = log(R) + log(T) - log(NUMBER_FACTOR) -
                                 log(p.m[i]) - 3.0 * log(p.sigma[i])
            log_guess = log_characteristic + 3.0 -
                        6.0 * p.m[i] * p.epsilon[i] / T
            volatility[i] = exp(clamp(log_guess, -650.0, 650.0))
        end
    end

    for eta in profile.bounds[2:(end - 1)]
        P = profile.scale * _pd(eta, liquid_terms).v
        isfinite(P) && P > 0.0 && push!(extra_pressures, P)
    end
    P0 = sum(x .* volatility)
    isfinite(P0) && P0 > 0.0 ||
        return _bubble_failure(nc, "could not construct a finite initial pressure")
    u0 = log(P0)
    v0 = clamp(
        log(x[1]) + log(volatility[1]) - log(x[2]) - log(volatility[2]),
        -650.0, 650.0,
    )

    starts = Tuple{Float64,Float64}[]
    for factor in (1.0, 0.3, 3.0, 0.03, 30.0)
        push!(starts, (u0 + log(factor), v0))
    end
    for y1 in (0.05, 0.5, 0.95)
        vv = log(y1) - log1p(-y1)
        for factor in (1.0, 0.3, 3.0)
            push!(starts, (u0 + log(factor), vv))
        end
    end
    push!(starts, (u0, log(x[1]) - log(x[2])))

    for (u, v) in starts
        result = _newton_bubble(T, x, p, masses, profile, u, v)
        result !== nothing && return result
    end
    result = _scan_binary(
        T, x, p, masses, profile, u0, v0, extra_pressures,
    )
    result !== nothing && return result
    _bubble_failure(
        nc,
        "no nontrivial vapor-liquid bubble point converged at this state",
    )
end

end # module TitanPCSAFT