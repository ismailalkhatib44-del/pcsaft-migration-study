module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, evaluate_density, bubble_point
export R, N_A, K_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-9

# Gross and Sadowski (2001), Table 1. Index 1 represents power zero.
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

# A private scalar forward derivative. It differentiates the Helmholtz
# expression without finite differences or an external AD dependency.
struct D
    v::Float64
    d::Float64
end

Base.:+(a::D, b::D) = D(a.v + b.v, a.d + b.d)
Base.:+(a::D, b::Real) = D(a.v + b, a.d)
Base.:+(a::Real, b::D) = b + a
Base.:-(a::D) = D(-a.v, -a.d)
Base.:-(a::D, b::D) = D(a.v - b.v, a.d - b.d)
Base.:-(a::D, b::Real) = D(a.v - b, a.d)
Base.:-(a::Real, b::D) = D(a - b.v, -b.d)
Base.:*(a::D, b::D) = D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::D, b::Real) = D(a.v * b, a.d * b)
Base.:*(a::Real, b::D) = b * a
Base.:/(a::D, b::D) = D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::D, b::Real) = D(a.v / b, a.d / b)
Base.:/(a::Real, b::D) = D(a / b.v, -(a / b.v) * b.d / b.v)

function Base.:^(a::D, n::Integer)
    n == 0 && return D(1.0, 0.0)
    return D(a.v^n, n * a.v^(n - 1) * a.d)
end

Base.exp(a::D) = D(exp(a.v), exp(a.v) * a.d)
Base.log(a::D) = D(log(a.v), a.d / a.v)
Base.log1p(a::D) = D(log1p(a.v), a.d / (1.0 + a.v))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    f = Float64(v)
    isfinite(f) && f > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return f
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _composition(x, n)
    a = _vector(x, "x")
    length(a) == n || throw(DimensionMismatch("x has the wrong length"))
    all(t -> t >= 0.0, a) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(a)
    s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return a ./ s
end

function _parameters(x, m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter lengths differ"))
    all(t -> t > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij has the wrong dimensions"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return _composition(x, n), Parameters(mm, ss, ee, kk)
end

function _masses(v, n)
    a = _vector(v, "molar_mass_g_mol")
    length(a) == n || throw(DimensionMismatch("molar masses have the wrong length"))
    all(t -> t > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    return a .* 1.0e-3
end

function _coefficients(mbar)
    r1 = (mbar - 1.0) / mbar
    r2 = (mbar - 2.0) / mbar
    a = [A0[i] + r1 * A1[i] + r1 * r2 * A2[i] for i in 1:7]
    b = [B0[i] + r1 * B1[i] + r1 * r2 * B2[i] for i in 1:7]
    return a, b
end

function _polynomial(coeff, eta)
    v = coeff[7]
    for i in 6:-1:1
        v = v * eta + coeff[i]
    end
    return v
end

function _eta_polynomial_derivative(coeff, eta)
    # d(eta I)/deta, including the constant term without negative powers.
    v = 7.0 * coeff[7]
    for i in 6:-1:1
        v = v * eta + i * coeff[i]
    end
    return v
end

function _c1(mbar, eta)
    q = 1.0 - eta
    f = (8.0 * eta - 2.0 * eta^2) / q^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q^2 * (2.0 - eta)^2)
    return 1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)
end

function _c2(mbar, eta, c1)
    q = 1.0 - eta
    return -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3))
end

function _dispersion_sums(T, x, p)
    s1 = 0.0
    s2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigma = (p.sigma[i] + p.sigma[j]) / 2.0
        e = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigma^3
        s1 = s1 + w * e
        s2 = s2 + w * e^2
    end
    return s1, s2
end

# Reduced residual molar Helmholtz energy a = Ares/(RT).
# x is deliberately NOT renormalized here: composition derivatives hold
# all other x_j and total molecular density fixed, as in Appendix A.
function _ares(T, rho, x, p)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        s0 = s0 + w
        s1 = s1 + w * d[i]
        s2 = s2 + w * d[i]^2
        s3 = s3 + w * d[i]^3
    end
    number_density = rho * NUMBER_DENSITY_FACTOR
    t = (pi / 6.0) * number_density
    eta = t * s3
    q = 1.0 - eta

    # Algebraically equivalent to A.6, with density factors cancelled.
    # This form remains accurate at very small positive density.
    ahs = 3.0 * t * s1 * s2 / (s0 * q) +
          t * s2^3 / (s0 * s3 * q^2) +
          (s2^3 / (s0 * s3^2) - 1.0) * log1p(-eta)

    ahc = s0 * ahs
    z2 = t * s2
    for i in 1:n
        h = d[i] / 2.0
        gm1 = eta / q + h * 3.0 * z2 / q^2 + h^2 * 2.0 * z2^2 / q^3
        ahc = ahc - x[i] * (p.m[i] - 1.0) * log1p(gm1)
    end

    a, b = _coefficients(s0)
    i1 = _polynomial(a, eta)
    i2 = _polynomial(b, eta)
    c1 = _c1(s0, eta)
    e1, e2 = _dispersion_sums(T, x, p)
    adisp = -2.0 * pi * number_density * i1 * e1 -
            pi * number_density * s0 * c1 * i2 * e2
    return ahc + adisp
end

struct Context
    T::Float64
    mbar::Float64
    d::Vector{Float64}
    x::Vector{Float64}
    m::Vector{Float64}
    s0::Float64
    s1::Float64
    s2::Float64
    s3::Float64
    eta_per_rho::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    e1::Float64
    e2::Float64
end

function _context(T, x, p)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in eachindex(x)]
    s = [sum(x[i] * p.m[i] * d[i]^k for i in eachindex(x)) for k in 0:3]
    a, b = _coefficients(s[1])
    e1, e2 = _dispersion_sums(T, x, p)
    factor = (pi / 6.0) * NUMBER_DENSITY_FACTOR * s[4]
    isfinite(factor) && factor > 0.0 ||
        throw(ArgumentError("component parameters exceed the numerical range"))
    return Context(T, s[1], d, x, p.m, s[1], s[2], s[3], s[4],
                   factor, a, b, e1, e2)
end

function _z(c, eta)
    q = 1.0 - eta
    t = eta / c.s3
    z2 = t * c.s2
    zhs = eta / q +
          3.0 * t * c.s1 * c.s2 / (c.s0 * q^2) +
          t^2 * c.s2^3 * (3.0 - eta) / (c.s0 * q^3)
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        g = 1.0 / q + h * 3.0 * z2 / q^2 + h^2 * 2.0 * z2^2 / q^3
        rhodg = eta / q^2 +
                h * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
                h^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        zhc = zhc - c.x[i] * (c.m[i] - 1.0) * rhodg / g
    end
    c1 = _c1(c.mbar, eta)
    c2 = _c2(c.mbar, eta, c1)
    i2 = _polynomial(c.b, eta)
    di1 = _eta_polynomial_derivative(c.a, eta)
    di2 = _eta_polynomial_derivative(c.b, eta)
    number_density = 6.0 * eta / (pi * c.s3)
    zdisp = -2.0 * pi * number_density * di1 * c.e1 -
            pi * number_density * c.mbar * (c1 * di2 + c2 * eta * i2) * c.e2
    return 1.0 + zhc + zdisp
end

_p(c, eta) = (eta / c.eta_per_rho) * R * c.T * _z(c, eta)
_slope(c, eta) = _p(c, D(eta, 1.0)).d

function _check_eta(eta)
    isfinite(eta) && 0.0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie between zero and closest packing"))
end

function _raw(T, rho, x, p, c = _context(T, x, p))
    eta = rho * c.eta_per_rho
    _check_eta(eta)
    z = _z(c, eta)
    a = _ares(T, rho, x, p)
    gradients = zeros(length(x))
    for k in eachindex(x)
        xd = [D(x[i], i == k ? 1.0 : 0.0) for i in eachindex(x)]
        gradients[k] = _ares(T, rho, xd, p).d
    end
    weighted = sum(x .* gradients)
    mu = [a + z - 1.0 + gradients[i] - weighted for i in eachindex(x)]
    pressure = rho * R * T * z
    all(isfinite, mu) && isfinite(a) && isfinite(z) && isfinite(pressure) ||
        throw(ErrorException("non-finite PC-SAFT result"))
    return (rho = rho, eta = eta, P = pressure, Z = z, a = a, mu = mu)
end

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi) ||
        throw(ErrorException("root is not bracketed"))
    for iteration in 1:100
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("non-finite value during root solution"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        if hi - lo <= 2.0e-14 * max(abs(mid), 1.0e-12)
            return lo + (hi - lo) / 2.0
        end
    end
    return lo + (hi - lo) / 2.0
end

function _turning_points(c)
    # Find extrema first, then solve P(rho)=Ptarget on monotone intervals.
    # This captures branches even when pressure roots straddle a narrow
    # near-spinodal interval that a pressure-only sign scan would miss.
    grid = vcat(0.0,
                exp.(range(log(1.0e-12), log(0.02); length = 120)),
                collect(range(0.02, ETA_MAX; length = 641))[2:end])
    turns = Float64[]
    previous = grid[1]
    sprevious = _slope(c, previous)
    for current in grid[2:end]
        scurrent = _slope(c, current)
        isfinite(scurrent) ||
            throw(ErrorException("non-finite pressure derivative"))
        if signbit(sprevious) != signbit(scurrent)
            root = _bisect(e -> _slope(c, e), previous, current)
            if isempty(turns) || abs(root - turns[end]) > 1.0e-12
                push!(turns, root)
            end
        elseif scurrent == 0.0
            push!(turns, current)
        end
        previous = current
        sprevious = scurrent
    end
    return sort!(unique(turns))
end

function _density_roots(c, target; turns = nothing)
    extrema = turns === nothing ? _turning_points(c) : turns
    bounds = vcat(0.0, extrema, ETA_MAX)
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        flo = _p(c, lo) - target
        fhi = _p(c, hi) - target
        if flo == 0.0 || fhi == 0.0 || signbit(flo) != signbit(fhi)
            e = _bisect(t -> _p(c, t) - target, lo, hi)
            if 0.0 < e < ETA_MAX && _slope(c, e) > 0.0
                if all(r -> abs(r - e) > 1.0e-11 * max(r, e, 1.0e-12), roots)
                    push!(roots, e)
                end
            end
        end
    end
    return sort!(roots)
end

function _properties(T, rho, x, p, masses, c = _context(T, x, p))
    r = _raw(T, rho, x, p, c)
    r.Z > 0.0 ||
        throw(DomainError(r.Z, "fugacity and entropy at P,T require positive pressure"))
    at = _ares(D(T, 1.0), rho, x, p).d
    A = R * T * r.a
    H = R * T * (r.Z - 1.0 - T * at)
    # The disclosed public table reports entropy relative to the ideal gas
    # at the SAME T AND DENSITY. A.47 converts it to the same-T,P reference.
    S = -R * (r.a + T * at)
    lnphi = r.mu .- log(r.Z)
    all(isfinite, (A, H, S)) ||
        throw(ErrorException("non-finite caloric result"))
    return (
        T_K = T,
        P_Pa = r.P,
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * sum(x .* masses),
        Z = r.Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        Sres_PT_J_mol_K = S + R * log(r.Z),
        Gres_J_mol = R * T * (r.a + r.Z - 1.0 - log(r.Z)),
        lnphi = lnphi,
        phi = exp.(lnphi),
        mu_res_RT = r.mu,
        eta = r.eta,
        mechanically_stable = _slope(c, r.eta) > 0.0,
        converged = true)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at prescribed positive molar density.
Pressure is in Pa and residual molar Helmholtz energy is in J/mol.
A negative computed pressure or negative slope is reported, not hidden.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    eta = rho * c.eta_per_rho
    _check_eta(eta)
    z = _z(c, eta)
    pressure = rho * R * T * z
    A = R * T * _ares(T, rho, xx, p)
    all(isfinite, (pressure, z, A)) ||
        throw(ErrorException("non-finite PC-SAFT result"))
    return (P_Pa = pressure, Z = z, Ares_J_mol = A,
            eta = eta, mechanically_stable = _slope(c, eta) > 0.0,
            converged = true)
end

"""
    evaluate_density(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                     molar_mass_g_mol, kij)

Full homogeneous properties at prescribed density. Positive computed
pressure is required for logarithmic fugacity outputs.
"""
function evaluate_density(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                          molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "molar density")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    return _properties(T, rho, xx, p, masses)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". The first two select the
lowest/highest mechanically stable density root. "stable" selects the
root of minimum homogeneous molar Gibbs energy at the given composition.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    ph = lowercase(strip(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    roots = _density_roots(c, P)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root was found"))
    chosen = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    else
        energies = [
            _ares(T, e / c.eta_per_rho, xx, p) +
            _z(c, e) - 1.0 - log(_z(c, e))
            for e in roots]
        roots[argmin(energies)]
    end
    result = _properties(T, chosen / c.eta_per_rho, xx, p, masses, c)
    residual = abs(result.P_Pa - P) / P
    return merge(result, (converged = residual <= 2.0e-8,
                          pressure_residual = residual,
                          phase = ph, density_root_count = length(roots)))
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))
_logit(v) = log(v) - log1p(-v)

function _logsumexp(v)
    a = maximum(v)
    return a + log(sum(exp(t - a) for t in v))
end

function _bubble_trial(u, T, x, p, cl, scale, active)
    all(isfinite, u) || return nothing
    abs(u[1]) < 700.0 && abs(u[2]) < 700.0 || return nothing
    rhol = exp(u[1])
    rhov = exp(u[2])
    rhol > 1.02 * rhov && rhov > 0.0 || return nothing
    y = copy(x)
    if length(active) == 2
        y1 = _logistic(u[3])
        0.0 < y1 < 1.0 || return nothing
        y = [y1, 1.0 - y1]
    end
    cv = _context(T, y, p)
    el = rhol * cl.eta_per_rho
    ev = rhov * cv.eta_per_rho
    0.0 < el < ETA_MAX && 0.0 < ev < ETA_MAX || return nothing
    _slope(cl, el) > 0.0 && _slope(cv, ev) > 0.0 || return nothing
    l = _raw(T, rhol, x, p, cl)
    v = _raw(T, rhov, y, p, cv)
    v.P > 0.0 || return nothing
    F = [(l.P - v.P) / scale]
    # Equality of total chemical potentials at fixed T. This is equivalent
    # to x_i phi_i^L P = y_i phi_i^V P after pressure equality.
    for i in active
        push!(F, log(rhol) + log(x[i]) + l.mu[i] -
                 log(rhov) - log(y[i]) - v.mu[i])
    end
    all(isfinite, F) || return nothing
    return (F = F, L = l, V = v, y = y)
end

function _bubble_newton(u0, T, x, p, cl, scale, active)
    u = copy(u0)
    trial = _bubble_trial(u, T, x, p, cl, scale, active)
    trial === nothing && return nothing
    n = length(u)
    for iteration in 1:100
        F = trial.F
        relative_pressure = abs(trial.L.P - trial.V.P) / max(trial.V.P, 1.0)
        if maximum(abs.(F)) < 1.0e-9 &&
           relative_pressure < 1.0e-8 && trial.L.P > 0.0
            return merge(trial, (iterations = iteration,))
        end
        J = zeros(n, n)
        h = 1.0e-5
        for j in 1:n
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            tp = _bubble_trial(up, T, x, p, cl, scale, active)
            tm = _bubble_trial(um, T, x, p, cl, scale, active)
            if tp !== nothing && tm !== nothing
                J[:, j] = (tp.F .- tm.F) ./ (2.0 * h)
            elseif tp !== nothing
                J[:, j] = (tp.F .- F) ./ h
            elseif tm !== nothing
                J[:, j] = (F .- tm.F) ./ h
            else
                return nothing
            end
        end
        step = try
            -(J \ F)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]) / 0.3, abs(step[2]) / 0.7)
        n == 3 && (limiter = max(limiter, abs(step[3]) / 2.0))
        step ./= limiter
        objective = sum(abs2, F)
        accepted = false
        lambda = 1.0
        for backtrack in 1:24
            candidate = u .+ lambda .* step
            next = _bubble_trial(candidate, T, x, p, cl, scale, active)
            if next !== nothing &&
               sum(abs2, next.F) < objective * (1.0 - 1.0e-4 * lambda)
                u = candidate
                trial = next
                accepted = true
                break
            end
            lambda *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point using pressure and chemical-potential
equality. Both phase densities must be distinct and mechanically stable.
Pure endpoints are supported. Failure returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    active = findall(t -> t > 0.0, x)
    cl = _context(T, x, p)
    turns = _turning_points(cl)

    # A dense-branch initial state derived from this actual isotherm.
    # Positive liquid spinodal pressures are accommodated; a zero-pressure
    # liquid root need not exist for a valid mixture bubble point.
    e0 = 0.38
    if length(turns) >= 2
        pmin = _p(cl, turns[end])
        pmax = maximum(_p(cl, e) for e in turns)
        initial_pressure = max(1.0, pmin + 0.1 * max(pmax - pmin, 0.0))
        rr = _density_roots(cl, initial_pressure; turns = turns)
        !isempty(rr) && (e0 = rr[end])
    end
    seeds = unique([e0, 0.30, 0.42, 0.52, 0.22])
    attempts = 0

    for el in seeds
        _slope(cl, el) > 0.0 || continue
        rhol = el / cl.eta_per_rho
        l = _raw(T, rhol, x, p, cl)
        logq = [log(R * T * rhol) + log(x[i]) + l.mu[i] for i in active]
        all(isfinite, logq) || continue
        logpressure = _logsumexp(logq)
        ideal_pressure = exp(clamp(logpressure, log(1.0), log(1.0e10)))
        y = zeros(2)
        for (j, i) in enumerate(active)
            y[i] = exp(logq[j] - logpressure)
        end
        if length(active) == 2
            y[1] = clamp(y[1], 1.0e-14, 1.0 - 1.0e-14)
            y[2] = 1.0 - y[1]
        else
            y = copy(x)
        end
        cv = _context(T, y, p)
        vapor_turns = _turning_points(cv)

        for factor in (1.0, 0.5, 0.2, 1.5)
            attempts += 1
            guess = ideal_pressure * factor
            vapor_roots = _density_roots(cv, guess; turns = vapor_turns)
            rhov = isempty(vapor_roots) ? guess / (R * T) :
                   vapor_roots[1] / cv.eta_per_rho
            rhov = min(rhov, rhol / 3.0)
            for shrink in 1:20
                ev = rhov * cv.eta_per_rho
                if 0.0 < ev < ETA_MAX && _slope(cv, ev) > 0.0
                    break
                end
                rhov *= 0.6
            end
            u = [log(rhol), log(rhov)]
            length(active) == 2 && push!(u, _logit(y[1]))
            solution = _bubble_newton(u, T, x, p, cl, max(guess, 1.0e4), active)
            if solution !== nothing
                P = (solution.L.P + solution.V.P) / 2.0
                return (
                    P_Pa = P,
                    y_vapor = solution.y,
                    rho_liquid_mol_m3 = solution.L.rho,
                    rho_vapor_mol_m3 = solution.V.rho,
                    lnphi_liquid = solution.L.mu .- log(solution.L.Z),
                    lnphi_vapor = solution.V.mu .- log(solution.V.Z),
                    pressure_residual = abs(solution.L.P - solution.V.P) / P,
                    chemical_potential_residual = maximum(abs.(solution.F[2:end])),
                    iterations = solution.iterations,
                    attempts = attempts,
                    converged = true)
            end
        end
    end
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        attempts = attempts,
        converged = false,
        message = "No distinct mechanically stable bubble solution converged")
end

end