module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1; polynomial powers run from 0 to 6.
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

# Small first-order forward differentiation type. No external AD dependency.
struct Jet{N} <: Number
    v::Float64
    d::NTuple{N,Float64}
end

function seed(v::Real, ::Val{N}, k::Int) where {N}
    Jet{N}(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, N))
end

Base.zero(a::Jet{N}) where {N} =
    Jet{N}(0.0, ntuple(_ -> 0.0, N))
Base.one(a::Jet{N}) where {N} =
    Jet{N}(1.0, ntuple(_ -> 0.0, N))

Base.:+(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], N))
Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v + b, a.d)
Base.:+(a::Real, b::Jet) = b + a

Base.:-(a::Jet{N}) where {N} =
    Jet{N}(-a.v, ntuple(i -> -a.d[i], N))
Base.:-(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v - b.v, ntuple(i -> a.d[i] - b.d[i], N))
Base.:-(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v - b, a.d)
Base.:-(a::Real, b::Jet{N}) where {N} =
    Jet{N}(a - b.v, ntuple(i -> -b.d[i], N))

Base.:*(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.v * b.v, ntuple(i -> a.d[i] * b.v + a.v * b.d[i], N))
Base.:*(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v * b, ntuple(i -> a.d[i] * b, N))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet{N}, b::Jet{N}) where {N}
    v = a.v / b.v
    Jet{N}(v, ntuple(i -> (a.d[i] - v * b.d[i]) / b.v, N))
end
Base.:/(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.v / b, ntuple(i -> a.d[i] / b, N))
function Base.:/(a::Real, b::Jet{N}) where {N}
    v = a / b.v
    Jet{N}(v, ntuple(i -> -v * b.d[i] / b.v, N))
end
Base.inv(a::Jet) = 1.0 / a

function Base.:^(a::Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    n == 1 && return a
    v = a.v^n
    f = n * a.v^(n - 1)
    Jet{N}(v, ntuple(i -> f * a.d[i], N))
end

function Base.exp(a::Jet{N}) where {N}
    v = exp(a.v)
    Jet{N}(v, ntuple(i -> v * a.d[i], N))
end
Base.log(a::Jet{N}) where {N} =
    Jet{N}(log(a.v), ntuple(i -> a.d[i] / a.v, N))
Base.log1p(a::Jet{N}) where {N} =
    Jet{N}(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), N))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function real_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    f = Float64(v)
    isfinite(f) || throw(ArgumentError("$name must be finite"))
    f
end

function positive_scalar(v, name)
    f = real_scalar(v, name)
    f > 0.0 || throw(ArgumentError("$name must be positive"))
    f
end

function real_vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    out = Float64[]
    for item in v
        push!(out, real_scalar(item, name))
    end
    out
end

function prepare(x, m, sigma, epsilon, kij)
    mf = real_vector(m, "m")
    n = length(mf)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    sf = real_vector(sigma, "sigma_A")
    ef = real_vector(epsilon, "epsilon_K")
    xf = real_vector(x, "x")
    length(sf) == n && length(ef) == n && length(xf) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(t -> t > 0.0, mf) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, sf) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0.0, ef) || throw(ArgumentError("epsilon_K must be positive"))
    all(t -> t >= 0.0, xf) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xf)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one within 1e-8"))
    xf ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kf = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        kf[i, j] = real_scalar(kij[i, j], "kij")
    end
    for i in 1:n
        abs(kf[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kf[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kf[i, j] - kf[j, i]) <=
                1.0e-12 * (1.0 + max(abs(kf[i, j]), abs(kf[j, i]))) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (kf[i, j] + kf[j, i])
            kf[i, j] = v
            kf[j, i] = v
        end
    end

    p1 = zeros(n, n)
    p2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sf[i] + sf[j])
        eij = sqrt(ef[i]) * sqrt(ef[j]) * (1.0 - kf[i, j])
        weight = mf[i] * mf[j] * sij^3
        p1[i, j] = weight * eij
        p2[i, j] = weight * eij^2
    end
    all(isfinite, p1) && all(isfinite, p2) ||
        throw(ArgumentError("pair parameters exceed floating-point range"))
    Model(mf, sf, ef, p1, p2), xf
end

function masses_checked(masses, n)
    mm = real_vector(masses, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    mm
end

function packing_factor(T, x, model::Model)
    moment = 0.0
    for i in eachindex(x)
        d = model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        moment += x[i] * model.m[i] * d^3
    end
    (pi / 6.0) * NUMBER_DENSITY_FACTOR * moment
end

# Returns a = Ares/(RT), total Z, and eta.
# x is deliberately NOT normalized here: its unconstrained derivatives are
# needed for the chemical-potential identity in Appendix A.
function kernel(T, rho, x, model::Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]

    m0 = zero(T + x[1])
    m1 = zero(m0)
    m2 = zero(m0)
    m3 = zero(m0)
    for i in 1:n
        w = x[i] * model.m[i]
        m0 += w
        m1 += w * d[i]
        m2 += w * d[i]^2
        m3 += w * d[i]^3
    end

    number_density = rho * NUMBER_DENSITY_FACTOR
    zeta2 = (pi / 6.0) * number_density * m2
    eta = (pi / 6.0) * number_density * m3
    qi = inv(1.0 - eta)

    # Density-independent moment ratios remove 0/0 at rho = 0.
    b = m1 * m2 / (m0 * m3)
    c = m2^3 / (m0 * m3^2)
    ahs = 3.0 * b * eta * qi +
          c * eta * qi^2 + (c - 1.0) * log1p(-eta)
    zhs = eta * qi + 3.0 * b * eta * qi^2 +
          c * eta^2 * (3.0 - eta) * qi^3

    chain_a = zero(ahs)
    chain_z = zero(zhs)
    for i in 1:n
        halfd = 0.5 * d[i]
        gm1 = eta * qi +
              halfd * 3.0 * zeta2 * qi^2 +
              halfd^2 * 2.0 * zeta2^2 * qi^3
        rhog = eta * qi^2 +
               halfd * (3.0 * zeta2 * qi^2 +
                        6.0 * zeta2 * eta * qi^3) +
               halfd^2 * (4.0 * zeta2^2 * qi^3 +
                          6.0 * zeta2^2 * eta * qi^4)
        w = x[i] * (model.m[i] - 1.0)
        chain_a += w * log1p(gm1)
        chain_z += w * rhog / (1.0 + gm1)
    end
    ahc = m0 * ahs - chain_a
    zhc = m0 * zhs - chain_z

    f1 = (m0 - 1.0) / m0
    f2 = f1 * (m0 - 2.0) / m0
    i1 = zero(eta + m0)
    i2 = zero(i1)
    j1 = zero(i1)
    j2 = zero(i1)
    for j in 6:-1:0
        aj = A0[j + 1] + f1 * A1[j + 1] + f2 * A2[j + 1]
        bj = B0[j + 1] + f1 * B1[j + 1] + f2 * B2[j + 1]
        i1 = i1 * eta + aj
        i2 = i2 * eta + bj
        j1 = j1 * eta + (j + 1) * aj
        j2 = j2 * eta + (j + 1) * bj
    end

    f = (8.0 * eta - 2.0 * eta^2) * qi^4
    den = (1.0 - eta) * (2.0 - eta)
    g = (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) / den^2
    c1 = inv(1.0 + m0 * f + (1.0 - m0) * g)
    c2 = -c1^2 * (
        m0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) * qi^5 +
        (1.0 - m0) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / den^3
    )

    s1 = zero(T + x[1])
    s2 = zero(s1)
    for i in 1:n, j in 1:n
        w = x[i] * x[j]
        s1 += w * model.pair1[i, j]
        s2 += w * model.pair2[i, j]
    end
    s1 /= T
    s2 /= T^2

    adisp = -2.0 * pi * number_density * i1 * s1 -
            pi * number_density * m0 * c1 * i2 * s2
    zdisp = -2.0 * pi * number_density * j1 * s1 -
            pi * number_density * m0 * (c1 * j2 + c2 * eta * i2) * s2

    ahc + adisp, 1.0 + zhc + zdisp, eta
end

function point(T, rho, x, model::Model)
    point(T, rho, x, model, Val(length(x) + 2))
end

function point(T, rho, x, model::Model, ::Val{N}) where {N}
    tj = seed(T, Val(N), 1)
    rj = seed(rho, Val(N), 2)
    xj = [seed(x[i], Val(N), i + 2) for i in eachindex(x)]
    aj, zj, etaj = kernel(tj, rj, xj, model)
    a = aj.v
    z = zj.v
    if !(isfinite(a) && isfinite(z) && z > 0.0 &&
         all(isfinite, aj.d) && all(isfinite, zj.d))
        return nothing
    end
    weighted = sum(x[i] * aj.d[i + 2] for i in eachindex(x))
    mu = [a + z - 1.0 + aj.d[i + 2] - weighted for i in eachindex(x)]
    lp = [v - log(z) for v in mu]
    h = R * T * (-T * aj.d[1] + z - 1.0)
    s = R * (-a - T * aj.d[1])
    p = R * T * rho * z
    slope = z + rho * zj.d[2]
    if !(isfinite(p) && isfinite(h) && isfinite(s) &&
         isfinite(slope) && all(isfinite, lp))
        return nothing
    end
    (
        a = a, Z = z, eta = etaj.v, P = p,
        A = R * T * a, H = h, S = s, STP = s + R * log(z),
        G = R * T * (a + z - 1.0 - log(z)),
        lnphi = lp, mu = mu, slope = slope,
        dadT = aj.d[1], dadrho = aj.d[2],
    )
end

function pressure_failure(message)
    (
        P_Pa = NaN, Z = NaN, Ares_J_mol = NaN,
        converged = false, message = message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Zero density is allowed.
Negative pressure or negative compressibility can be returned for an unstable
homogeneous state; convergence here means a finite EOS evaluation.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "T_K")
    rho = real_scalar(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    model, xf = prepare(x, m, sigma_A, epsilon_K, kij)
    b = packing_factor(T, xf, model)
    isfinite(b) && b > 0.0 ||
        return pressure_failure("Invalid numerical packing factor")
    eta = b * rho
    eta <= ETA_MAX ||
        throw(ArgumentError("density exceeds the admissible packing fraction"))
    a, z, _ = kernel(T, rho, xf, model)
    p = R * T * rho * z
    ar = R * T * a
    all(isfinite, (p, z, ar)) ||
        return pressure_failure("EOS evaluation exceeded floating-point range")
    (
        P_Pa = p, Z = z, Ares_J_mol = ar,
        converged = true, eta = eta, message = "Fixed-density EOS evaluated",
    )
end

struct Isotherm
    T::Float64
    x::Vector{Float64}
    model::Model
    b::Float64
    edges::Vector{Float64}
    pressures::Vector{Float64}
end

function eta_pressure_slope(T, eta, x, model, b)
    rho = eta / b
    rj = seed(rho, Val(1), 1)
    _, zj, _ = kernel(T, rj, x, model)
    p = R * T * rho * zj.v
    # This is (dP/drho)/(RT), so its sign determines mechanical stability.
    slope = zj.v + rho * zj.d[1]
    p, slope
end

function bracketed_root(f, a, b, fa, fb;
                        xtol = 2.0e-13, ftol = 1.0e-12, maxiter = 120)
    isfinite(fa) && isfinite(fb) || return NaN
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) != signbit(fb) || return NaN
    for _ in 1:maxiter
        mid = 0.5 * (a + b)
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) <= ftol || b - a <= xtol * max(1.0, abs(mid))
            return mid
        end
        if signbit(fa) != signbit(fm)
            b, fb = mid, fm
        else
            a, fa = mid, fm
        end
    end
    0.5 * (a + b)
end

function golden_minimum(f, a, b)
    r = (sqrt(5.0) - 1.0) / 2.0
    c = b - r * (b - a)
    d = a + r * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:55
        isfinite(fc) && isfinite(fd) || return (NaN, NaN)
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
    fc < fd ? (c, fc) : (d, fd)
end

function unique_sorted(values; atol = 2.0e-11)
    sorted = sort(values)
    result = Float64[]
    for v in sorted
        if isempty(result) || abs(v - result[end]) > atol
            push!(result, v)
        end
    end
    result
end

function make_isotherm(T, x, model)
    b = packing_factor(T, x, model)
    isfinite(b) && b > 0.0 || return nothing
    mesh = sort!(unique(vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, -2.0; length = 90)),
        collect(range(0.002, ETA_MAX; length = 650)),
    )))
    slopes = Float64[]
    for eta in mesh
        p, s = eta_pressure_slope(T, eta, x, model, b)
        isfinite(p) && isfinite(s) || return nothing
        push!(slopes, s)
    end
    sf = eta -> eta_pressure_slope(T, eta, x, model, b)[2]
    extrema = Float64[]
    for i in 1:(length(mesh) - 1)
        sa, sb = slopes[i], slopes[i + 1]
        sa == 0.0 && push!(extrema, mesh[i])
        if signbit(sa) != signbit(sb)
            root = bracketed_root(sf, mesh[i], mesh[i + 1], sa, sb;
                                  xtol = 1.0e-14, ftol = 1.0e-12)
            isfinite(root) && push!(extrema, root)
        end
    end

    # A narrow subcritical loop can fall between grid points. Refine shallow
    # sampled minima of the pressure slope before declaring a single branch.
    for i in 2:(length(mesh) - 1)
        if 0.0 < slopes[i] < 0.25 &&
           slopes[i] <= slopes[i - 1] &&
           slopes[i] <= slopes[i + 1] &&
           slopes[i - 1] > 0.0 && slopes[i + 1] > 0.0
            emin, smin = golden_minimum(sf, mesh[i - 1], mesh[i + 1])
            if isfinite(smin) && smin < 0.0
                left = bracketed_root(sf, mesh[i - 1], emin,
                                      slopes[i - 1], smin;
                                      xtol = 1.0e-14, ftol = 1.0e-12)
                right = bracketed_root(sf, emin, mesh[i + 1],
                                       smin, slopes[i + 1];
                                       xtol = 1.0e-14, ftol = 1.0e-12)
                isfinite(left) && push!(extrema, left)
                isfinite(right) && push!(extrema, right)
            end
        end
    end
    edges = unique_sorted(vcat([0.0], extrema, [ETA_MAX]))
    pressures = [
        eta_pressure_slope(T, eta, x, model, b)[1] for eta in edges
    ]
    all(isfinite, pressures) || return nothing
    Isotherm(T, copy(x), model, b, edges, pressures)
end

function pressure_tolerance(iso::Isotherm, P, eta)
    2.0e-10 * P + 64.0 * eps(Float64) * R * iso.T * (eta / iso.b)
end

function density_root_interval(iso::Isotherm, P, lo, hi, plo, phi)
    flo, fhi = plo - P, phi - P
    abs(flo) <= pressure_tolerance(iso, P, lo) && return lo
    abs(fhi) <= pressure_tolerance(iso, P, hi) && return hi
    signbit(flo) != signbit(fhi) || return NaN

    ideal_eta = P * iso.b / (R * iso.T)
    eta = lo < ideal_eta < hi ? ideal_eta : 0.5 * (lo + hi)
    for _ in 1:120
        p, slope = eta_pressure_slope(
            iso.T, eta, iso.x, iso.model, iso.b,
        )
        isfinite(p) && isfinite(slope) || return NaN
        f = p - P
        abs(f) <= pressure_tolerance(iso, P, eta) && return eta
        if signbit(flo) != signbit(f)
            hi, fhi = eta, f
        else
            lo, flo = eta, f
        end
        if hi - lo <= 4.0e-14 * max(abs(eta), 1.0e-14)
            mid = 0.5 * (lo + hi)
            pm = eta_pressure_slope(iso.T, mid, iso.x, iso.model, iso.b)[1]
            tol = 20.0 * pressure_tolerance(iso, P, mid)
            return abs(pm - P) <= tol ? mid : NaN
        end
        derivative = (R * iso.T / iso.b) * slope
        trial = eta - f / derivative
        if !isfinite(trial) || trial <= lo || trial >= hi
            trial = 0.5 * (lo + hi)
        end
        eta = trial
    end
    NaN
end

function density_roots(iso::Isotherm, P)
    roots = Float64[]
    for i in 1:(length(iso.edges) - 1)
        lo, hi = iso.edges[i], iso.edges[i + 1]
        plo, phi = iso.pressures[i], iso.pressures[i + 1]
        flo, fhi = plo - P, phi - P
        nearlo = abs(flo) <= pressure_tolerance(iso, P, lo)
        nearhi = abs(fhi) <= pressure_tolerance(iso, P, hi)
        if signbit(flo) != signbit(fhi) || nearlo || nearhi
            eta = density_root_interval(iso, P, lo, hi, plo, phi)
            if isfinite(eta) && eta > 0.0
                _, slope = eta_pressure_slope(
                    iso.T, eta, iso.x, iso.model, iso.b,
                )
                if isfinite(slope) && slope >= -1.0e-9
                    push!(roots, eta / iso.b)
                end
            end
        end
    end
    sort!(roots)
    result = Float64[]
    for rho in roots
        if isempty(result) ||
           abs(rho - result[end]) > 2.0e-9 * max(rho, result[end])
            push!(result, rho)
        end
    end
    result
end

function state_failure(n, message)
    (
        rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, P_Pa = NaN, Z = NaN,
        Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN, Gres_J_mol = NaN,
        lnphi = fill(NaN, n), converged = false, message = message,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Solve the homogeneous EOS. "vapor" selects the lowest mechanically admissible
density, "liquid" the highest, and "stable" the minimum homogeneous Gibbs energy
at the supplied composition. Sres_J_mol_K uses the fixed-density ideal-gas
reference of the supplied public table. Sres_TP_J_mol_K uses the T,P reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase = "stable")
    T = positive_scalar(T_K, "T_K")
    P = positive_scalar(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    model, xf = prepare(x, m, sigma_A, epsilon_K, kij)
    masses = masses_checked(molar_mass_g_mol, length(xf))
    iso = make_isotherm(T, xf, model)
    iso === nothing &&
        return state_failure(length(xf), "Unable to construct the isotherm")
    roots = density_roots(iso, P)
    isempty(roots) &&
        return state_failure(length(xf), "No admissible pressure root found")

    candidates = [(rho, point(T, rho, xf, model)) for rho in roots]
    candidates = [
        item for item in candidates
        if item[2] !== nothing && item[2].P > 0.0
    ]
    isempty(candidates) &&
        return state_failure(length(xf), "Pressure roots have invalid properties")

    selected = if phase == "vapor"
        first(candidates)
    elseif phase == "liquid"
        last(candidates)
    else
        candidates[argmin([item[2].G for item in candidates])]
    end
    rho, q = selected
    p_error = abs(q.P - P)
    tol = max(2.0e-8 * P, 128.0 * eps(Float64) * R * T * rho)
    p_error <= tol ||
        return state_failure(length(xf), "Pressure residual exceeds tolerance")
    (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * sum(xf .* masses) / 1000.0,
        P_Pa = q.P, Z = q.Z, Ares_J_mol = q.A,
        Hres_J_mol = q.H, Sres_J_mol_K = q.S,
        Sres_TP_J_mol_K = q.STP, Gres_J_mol = q.G,
        lnphi = q.lnphi, converged = true, eta = q.eta,
        phase = String(phase), pressure_residual_Pa = p_error,
        message = "Homogeneous pressure root converged",
    )
end

# Coexistence at equal composition is exact for a pure fluid and supplies a
# useful initial estimate, but not a final equilibrium assumption, for mixtures.
function saturation_delta(iso::Isotherm, P)
    roots = density_roots(iso, P)
    length(roots) >= 2 || return nothing
    rv, rl = first(roots), last(roots)
    log(rl / rv) > 1.0e-6 || return nothing
    al, zl, _ = kernel(iso.T, rl, iso.x, iso.model)
    av, zv, _ = kernel(iso.T, rv, iso.x, iso.model)
    # The common ln(P/RT) cancels. This form avoids subtracting ln(Z) at
    # extremely small saturation pressures.
    delta = al + zl + log(rl) - av - zv - log(rv)
    isfinite(delta) || return nothing
    (delta = delta, P = P, rhol = rl, rhov = rv)
end

function saturation_estimate(iso::Isotherm)
    length(iso.edges) >= 4 || return nothing
    for i in 2:(length(iso.edges) - 2)
        pmax = iso.pressures[i]
        pmin = iso.pressures[i + 1]
        pmax > max(pmin, 0.0) || continue
        margin = max(1.0e-9 * (pmax - max(pmin, 0.0)), 1.0e-12 * pmax)
        lower = pmin > 0.0 ? pmin + margin : pmax * 1.0e-14
        upper = pmax - margin
        0.0 < lower < upper || continue

        grid = range(log(lower), log(upper); length = 65)
        previous = nothing
        previous_logp = NaN
        for lp in grid
            current = saturation_delta(iso, exp(lp))
            current === nothing && continue
            if abs(current.delta) < 2.0e-10
                return current
            end
            if previous !== nothing &&
               signbit(current.delta) != signbit(previous.delta)
                objective = function (logp)
                    value = saturation_delta(iso, exp(logp))
                    value === nothing ? NaN : value.delta
                end
                root = bracketed_root(
                    objective, previous_logp, lp,
                    previous.delta, current.delta;
                    xtol = 1.0e-12, ftol = 2.0e-10,
                )
                if isfinite(root)
                    result = saturation_delta(iso, exp(root))
                    if result !== nothing && abs(result.delta) < 2.0e-8
                        return result
                    end
                end
            end
            previous = current
            previous_logp = lp
        end
    end
    nothing
end

function bubble_failure(n, message)
    (
        P_Pa = NaN, y_vapor = fill(NaN, n),
        rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
        converged = false, message = message,
    )
end

softplus(v) = max(v, 0.0) + log1p(exp(-abs(v)))
sigmoid(v) = v >= 0.0 ? inv(1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))
logit(v) = log(v) - log1p(-v)

function bubble_finish(T, x, y, rhol, rhov, model, masses)
    pl = point(T, rhol, x, model)
    pv = point(T, rhov, y, model)
    pl === nothing && return nothing
    pv === nothing && return nothing
    pl.P > 0.0 && pv.P > 0.0 || return nothing
    pl.slope > 0.0 && pv.slope > 0.0 || return nothing
    pl.eta - pv.eta > 1.0e-6 || return nothing

    pres = abs(pl.P - pv.P) / max(pl.P, pv.P)
    pres <= 3.0e-7 || return nothing
    logpratio = log(pl.P) - log(pv.P)
    fres = 0.0
    for i in eachindex(x)
        if x[i] > 0.0
            y[i] > 0.0 || return nothing
            r = log(x[i]) + pl.lnphi[i] -
                log(y[i]) - pv.lnphi[i] + logpratio
            fres = max(fres, abs(r))
        elseif y[i] != 0.0
            return nothing
        end
    end
    fres <= 3.0e-7 || return nothing
    abs(sum(y) - 1.0) <= 1.0e-10 || return nothing
    p = 0.5 * (pl.P + pv.P)

    # Check that the candidate uses the requested outer density branches.
    il = make_isotherm(T, x, model)
    iv = make_isotherm(T, y, model)
    il === nothing && return nothing
    iv === nothing && return nothing
    lr = density_roots(il, p)
    vr = density_roots(iv, p)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(last(lr) - rhol) <= 3.0e-5 * rhol || return nothing
    abs(first(vr) - rhov) <= 3.0e-5 * rhov || return nothing

    (
        P_Pa = p, y_vapor = copy(y),
        rho_liquid_mol_m3 = rhol, rho_vapor_mol_m3 = rhov,
        rho_liquid_kg_m3 = rhol * sum(x .* masses) / 1000.0,
        rho_vapor_kg_m3 = rhov * sum(y .* masses) / 1000.0,
        converged = true,
        pressure_relative_residual = pres,
        fugacity_log_residual = fres,
        message = "Distinct liquid and vapor phases satisfy equilibrium",
    )
end

function bubble_variables(etal, etav, y1)
    if !(0.0 < etav < etal < ETA_MAX && 0.0 < y1 < 1.0)
        return nothing
    end
    [logit(etal / ETA_MAX), logit(etav / ETA_MAX), logit(y1)]
end

function bubble_residual(u, T, x, model, bl)
    all(isfinite, u) || return nothing
    abs(u[3]) < 700.0 || return nothing
    etal = ETA_MAX * sigmoid(u[1])
    etav = ETA_MAX * sigmoid(u[2])
    etal - etav > 1.0e-7 || return nothing
    etav > 0.0 || return nothing

    y = [sigmoid(u[3]), sigmoid(-u[3])]
    bv = packing_factor(T, y, model)
    isfinite(bv) && bv > 0.0 || return nothing
    rl, rv = etal / bl, etav / bv
    pl, pv = point(T, rl, x, model), point(T, rv, y, model)
    pl === nothing && return nothing
    pv === nothing && return nothing
    pl.P > 0.0 && pv.P > 0.0 || return nothing

    ly1 = -softplus(-u[3])
    ly2 = -softplus(u[3])
    residual = [
        log(pl.P) - log(pv.P),
        log(x[1]) - ly1 + pl.lnphi[1] - pv.lnphi[1],
        log(x[2]) - ly2 + pl.lnphi[2] - pv.lnphi[2],
    ]
    all(isfinite, residual) || return nothing
    (r = residual, y = y, rhol = rl, rhov = rv)
end

function bubble_newton(start, T, x, model, masses, bl)
    start === nothing && return nothing
    u = copy(start)
    current = bubble_residual(u, T, x, model, bl)
    current === nothing && return nothing

    for _ in 1:80
        r = current.r
        if maximum(abs.(r)) < 2.0e-9
            return bubble_finish(
                T, x, current.y, current.rhol, current.rhov, model, masses,
            )
        end

        jac = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5 * max(1.0, abs(u[j]))
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            rp = bubble_residual(up, T, x, model, bl)
            rm = bubble_residual(um, T, x, model, bl)
            if rp !== nothing && rm !== nothing
                jac[:, j] = (rp.r - rm.r) / (2.0 * h)
            elseif rp !== nothing
                jac[:, j] = (rp.r - r) / h
            elseif rm !== nothing
                jac[:, j] = (r - rm.r) / h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        merit = sum(abs2, r)
        accepted = false

        for regularization in (0.0, 1.0e-7, 1.0e-4, 1.0e-2, 1.0, 100.0)
            step = try
                if regularization == 0.0
                    -(jac \ r)
                else
                    jt = transpose(jac)
                    scale = max(1.0, maximum(abs.(jac))^2)
                    -((jt * jac + regularization * scale * I) \ (jt * r))
                end
            catch
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            stepnorm = maximum(abs.(step))
            stepnorm > 3.0 && (step *= 3.0 / stepnorm)

            alpha = 1.0
            for _ in 1:22
                trial_u = u + alpha * step
                trial = bubble_residual(trial_u, T, x, model, bl)
                if trial !== nothing &&
                   sum(abs2, trial.r) < merit * (1.0 - 1.0e-4 * alpha)
                    u = trial_u
                    current = trial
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

function composition_from_logweights(w1, w2)
    sigmoid(w1 - w2)
end

function one_component_model(model::Model, i)
    Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]],
        reshape([model.pair1[i, i]], 1, 1),
        reshape([model.pair2[i, i]], 1, 1),
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point. Pure endpoints, and a one-component
call, are supported. Numerical failure, including absence of a distinct
coexistence solution, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "T_K")
    model, x = prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    masses = masses_checked(molar_mass_g_mol, length(x))
    n = length(x)
    iso = make_isotherm(T, x, model)
    iso === nothing &&
        return bubble_failure(n, "Unable to construct the liquid isotherm")
    pseudo = saturation_estimate(iso)

    if n == 1 || any(iszero, x)
        pseudo === nothing &&
            return bubble_failure(n, "No distinct pure-fluid coexistence found")
        result = bubble_finish(
            T, x, x, pseudo.rhol, pseudo.rhov, model, masses,
        )
        return result === nothing ?
            bubble_failure(n, "Pure-fluid coexistence did not pass residual checks") :
            result
    end

    bl = iso.b
    pressure_guesses = Float64[]

    if pseudo !== nothing
        etal = pseudo.rhol * bl
        etav = pseudo.rhov * bl
        start = bubble_variables(etal, etav, x[1])
        result = bubble_newton(start, T, x, model, masses, bl)
        result !== nothing && return result

        ql = point(T, pseudo.rhol, x, model)
        qv = point(T, pseudo.rhov, x, model)
        if ql !== nothing && qv !== nothing
            y1 = composition_from_logweights(
                log(x[1]) + ql.lnphi[1] - qv.lnphi[1],
                log(x[2]) + ql.lnphi[2] - qv.lnphi[2],
            )
            if 0.0 < y1 < 1.0
                y = [y1, 1.0 - y1]
                ev = pseudo.rhov * packing_factor(T, y, model)
                start = bubble_variables(etal, min(ev, 0.8 * etal), y1)
                result = bubble_newton(start, T, x, model, masses, bl)
                result !== nothing && return result
            end
        end
        append!(pressure_guesses, pseudo.P .* [1.0, 0.5, 2.0, 0.2, 5.0])
    end

    # Pure-fluid EOS saturation estimates are optional initializers. No
    # critical-property table or empirical vapor-pressure correlation is used.
    pure_pressures = fill(NaN, 2)
    for i in 1:2
        pure_model = one_component_model(model, i)
        pure_iso = make_isotherm(T, [1.0], pure_model)
        if pure_iso !== nothing
            pure_sat = saturation_estimate(pure_iso)
            if pure_sat !== nothing
                pure_pressures[i] = pure_sat.P
                push!(pressure_guesses, pure_sat.P)
            end
        end
    end
    if all(isfinite, pure_pressures)
        raoult = sum(x .* pure_pressures)
        prepend!(pressure_guesses, raoult .* [1.0, 0.5, 2.0])
    end

    pscale = R * T / bl
    append!(pressure_guesses, pscale .* [
        0.01, 0.03, 0.003, 0.1, 0.001, 0.3,
        0.0003, 0.0001, 0.00001, 0.000001, 0.00000001, 1.0,
    ])
    for p in iso.pressures
        if isfinite(p) && p > 0.0
            push!(pressure_guesses, 0.7 * p)
        end
    end

    seen = Float64[]
    attempts = 0
    for P in pressure_guesses
        isfinite(P) && P > 0.0 || continue
        any(q -> abs(log(P / q)) < 1.0e-6, seen) && continue
        push!(seen, P)
        roots = density_roots(iso, P)
        isempty(roots) && continue
        rl = last(roots)
        etal = bl * rl
        etal > 0.03 || continue
        ql = point(T, rl, x, model)
        ql === nothing && continue
        estimate = composition_from_logweights(
            log(x[1]) + ql.lnphi[1],
            log(x[2]) + ql.lnphi[2],
        )
        yguesses = [estimate, x[1], 0.05, 0.95, 0.5]
        if all(isfinite, pure_pressures)
            pushfirst!(yguesses, x[1] * pure_pressures[1] /
                                   sum(x .* pure_pressures))
        end

        for y1 in yguesses
            0.0 < y1 < 1.0 || continue
            y = [y1, 1.0 - y1]
            bv = packing_factor(T, y, model)
            ideal_ev = P * bv / (R * T)
            ev = min(ideal_ev, 0.65 * etal)
            ev = max(ev, 1.0e-16)
            start = bubble_variables(etal, ev, y1)
            result = bubble_newton(start, T, x, model, masses, bl)
            result !== nothing && return result
            attempts += 1
            attempts >= 100 && break
        end
        attempts >= 100 && break
    end

    # Additional density-based starts cover cases with poor pressure estimates.
    for etal in (0.45, 0.35, 0.55), etav in (0.005, 0.03, 0.10)
        for y1 in (x[1], 0.1, 0.9)
            start = bubble_variables(etal, etav, y1)
            result = bubble_newton(start, T, x, model, masses, bl)
            result !== nothing && return result
        end
    end

    bubble_failure(
        n,
        "No distinct stable liquid/vapor solution converged; a bubble point " *
        "may be absent, near critical, or outside the numerical search",
    )
end

end