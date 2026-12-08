module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, evaluate_density_state, bubble_point
export R, AVOGADRO, ConvergenceError

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = π / (3.0 * sqrt(2.0)) - 1.0e-10

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# A first-order directional derivative. Its use is confined to this module.
# Differentiating the Helmholtz expression keeps composition and temperature
# derivatives consistent, including the explicit chain-composition term.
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
function Base.:/(a::D, b::D)
    q = a.v / b.v
    D(q, (a.d - q * b.d) / b.v)
end
Base.:/(a::D, b::Real) = D(a.v / b, a.d / b)
Base.:/(a::Real, b::D) = D(a, 0.0) / b
Base.inv(a::D) = 1.0 / a
function Base.:^(a::D, n::Integer)
    n == 0 && return D(1.0, 0.0)
    D(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::D) = D(exp(a.v), exp(a.v) * a.d)
Base.log(a::D) = D(log(a.v), a.d / a.v)
Base.log1p(a::D) = D(log1p(a.v), a.d / (1.0 + a.v))

# Rows are polynomial orders 0:6; columns are chain coefficients 0:2.
# Gross and Sadowski (2001), Table 1.
const AC = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)
const BC = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real scalar"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    v
end

function _vector(value, n, name; positive=false)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(value) == n ||
        throw(ArgumentError("$name must have length $n"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(value)
    all(isfinite, v) || throw(ArgumentError("$name must be finite"))
    if positive
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must be strictly positive"))
    end
    v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    xx = _vector(x, n, "x")
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, n, "m"; positive=true)
    ss = _vector(sigma, n, "sigma_A"; positive=true)
    ee = _vector(epsilon, n, "epsilon_K"; positive=true)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    temperature, xx, Parameters(mm, ss, ee, kk)
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p
end

# Preparation is generic over ordinary scalars and directional derivatives.
# Composition is deliberately not normalized here: Appendix A.33 requires
# unconstrained mole-fraction derivatives at fixed molecular number density.
function _model(T, x, p::Parameters)
    n = length(x)
    diameters = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
                 for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        s0 += w
        s1 += w * diameters[i]
        s2 += w * diameters[i]^2
        s3 += w * diameters[i]^3
    end
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    ai = [AC[j][1] + f1 * AC[j][2] + f2 * AC[j][3] for j in 1:7]
    bi = [BC[j][1] + f1 * BC[j][2] + f2 * BC[j][3] for j in 1:7]
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        e1 += w * eij
        e2 += w * eij^2
    end
    # eta = b * molar_density. Angstrom dimensions cancel inside the EOS.
    b = (π / 6.0) * AVOGADRO * ANGSTROM3 * s3
    (T=T, x=x, p=p, d=diameters, mbar=s0, s1=s1, s2=s2, s3=s3,
     b=b, ai=ai, bi=bi, e1=e1, e2=e2)
end

function _polynomials(coefficients, eta)
    integral = coefficients[7]
    derivative = 7.0 * coefficients[7]
    for j in 6:-1:1
        integral = integral * eta + coefficients[j]
        derivative = derivative * eta + j * coefficients[j]
    end
    integral, derivative
end

# This form of A.6 cancels density factors symbolically before evaluation.
# It remains defined at zero density, with the exact ideal-gas limit.
function _at_eta(md, eta)
    u = 1.0 - eta
    mbar = md.mbar
    q = md.s2^3 / (mbar * md.s3^2)
    r = 3.0 * md.s1 * md.s2 / (mbar * md.s3)
    zeta2 = eta * md.s2 / md.s3
    ahs = r * eta / u + q * eta / u^2 + (q - 1.0) * log1p(-eta)
    zhs = eta / u + r * eta / u^2 + q * eta^2 * (3.0 - eta) / u^3
    ahc = mbar * ahs
    zhc = mbar * zhs

    for i in eachindex(md.x)
        halfd = md.d[i] / 2.0
        gm1 = eta / u + halfd * 3.0 * zeta2 / u^2 +
              halfd^2 * 2.0 * zeta2^2 / u^3
        rhodg = eta / u^2 +
                halfd * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                halfd^2 * (4.0 * zeta2^2 / u^3 +
                           6.0 * zeta2^2 * eta / u^4)
        w = md.x[i] * (md.p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rhodg / (1.0 + gm1)
    end

    i1, di1 = _polynomials(md.ai, eta)
    i2, di2 = _polynomials(md.bi, eta)
    c1 = 1.0 / (1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
                (1.0 - mbar) *
                (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
                (u^2 * (2.0 - eta)^2))
    c2 = -c1^2 *
         (mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3))

    number_density_A3 = 6.0 * eta / (π * md.s3)
    adisp = -2.0 * π * number_density_A3 * i1 * md.e1 -
            π * number_density_A3 * mbar * c1 * i2 * md.e2
    zdisp = -2.0 * π * number_density_A3 * di1 * md.e1 -
            π * number_density_A3 * mbar *
            (c1 * di2 + c2 * eta * i2) * md.e2
    (a=ahc + adisp, Z=1.0 + zhc + zdisp, ahc=ahc, adisp=adisp,
     Zhc=zhc, Zdisp=zdisp)
end

_at_rho(md, rho) = _at_eta(md, rho * md.b)

function _check_density(md, rho)
    rho isa Real || throw(ArgumentError("molar density must be real"))
    r = Float64(rho)
    isfinite(r) && r >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    r * md.b < ETA_MAX ||
        throw(DomainError(r, "packing fraction reaches the close-packing limit"))
    r
end

function _pressure_eta(md, eta)
    q = _at_eta(md, eta)
    (eta / md.b) * R * md.T * q.Z
end

function _pressure_slope(md, eta)
    e = D(eta, 1.0)
    q = _at_eta(md, e)
    pressure = (e / md.b) * R * md.T * q.Z
    pressure.v, pressure.d
end

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("internal root bracket does not straddle zero"))
    for iteration in 1:90
        mid = (lo + hi) / 2.0
        fm = f(mid)
        if fm == 0.0 || hi - lo <= 8.0 * eps(max(abs(mid), 1.0e-12))
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    (lo + hi) / 2.0
end

function _minimum_on_interval(f, lo, hi)
    golden = (sqrt(5.0) - 1.0) / 2.0
    c = hi - golden * (hi - lo)
    d = lo + golden * (hi - lo)
    fc, fd = f(c), f(d)
    for iteration in 1:50
        if fc < fd
            hi, d, fd = d, c, fc
            c = hi - golden * (hi - lo)
            fc = f(c)
        else
            lo, c, fc = c, d, fd
            d = lo + golden * (hi - lo)
            fd = f(d)
        end
    end
    fc < fd ? (c, fc) : (d, fd)
end

function _deduplicate(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) ||
           abs(v - result[end]) > 1.0e-10 * max(abs(v), 1.0e-8)
            push!(result, v)
        end
    end
    result
end

# Locate stationary pressures, then solve separately on increasing branches.
# A logarithmic dilute grid also accommodates long chains. Refining positive
# local minima of the slope detects narrow spinodal pairs near criticality.
function _spinodals(md)
    grid = vcat([0.0],
                exp.(range(log(1.0e-12), log(0.02); length=145)),
                collect(range(0.02, ETA_MAX; length=641)))
    sort!(grid)
    unique!(grid)
    slope(e) = _pressure_slope(md, e)[2]
    slopes = [slope(e) for e in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite pressure derivative during root search"))
    roots = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = slopes[i], slopes[i + 1]
        if a == 0.0
            push!(roots, grid[i])
        elseif signbit(a) != signbit(b)
            push!(roots, _bisect_zero(slope, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i] > 0.0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            e, f = _minimum_on_interval(slope, grid[i - 1], grid[i + 1])
            if f < 0.0
                push!(roots, _bisect_zero(slope, grid[i - 1], e))
                push!(roots, _bisect_zero(slope, e, grid[i + 1]))
            end
        end
    end
    filter(e -> 0.0 < e < ETA_MAX, _deduplicate(roots))
end

function _root_eta(md, pressure, lo, hi)
    plo, phi = _pressure_eta(md, lo), _pressure_eta(md, hi)
    plo <= pressure <= phi || return NaN
    plo == pressure && return lo
    phi == pressure && return hi
    eta = pressure * md.b / (R * md.T)
    if !(lo < eta < hi)
        eta = (lo + hi) / 2.0
    end
    for iteration in 1:110
        p, dp = _pressure_slope(md, eta)
        residual = p - pressure
        abs(residual) <= max(1.0e-7, 1.0e-11 * pressure) && return eta
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        if hi - lo <= 12.0 * eps(max(abs(eta), 1.0e-12))
            break
        end
        trial = dp > 0.0 ? eta - residual / dp : NaN
        margin = 0.001 * (hi - lo)
        if !isfinite(trial) || !(lo + margin < trial < hi - margin)
            trial = (lo + hi) / 2.0
        end
        eta = trial
    end
    candidates = (lo, eta, hi, (lo + hi) / 2.0)
    errors = [abs(_pressure_eta(md, e) - pressure) for e in candidates]
    best = argmin(errors)
    errors[best] <= max(1.0e-4, 3.0e-8 * pressure) ? candidates[best] : NaN
end

function _density_roots(md, pressure, spins=_spinodals(md))
    bounds = vcat([0.0], spins, [ETA_MAX])
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        _pressure_slope(md, (lo + hi) / 2.0)[2] > 0.0 || continue
        eta = _root_eta(md, pressure, lo, hi)
        if isfinite(eta) && eta > 0.0
            p, dp = _pressure_slope(md, eta)
            q = _at_eta(md, eta)
            if dp > 0.0 && q.Z > 0.0 &&
               abs(p - pressure) <= max(1.0e-4, 3.0e-8 * pressure)
                push!(roots, eta)
            end
        end
    end
    _deduplicate(roots)
end

function _chemical(md, rho)
    q = _at_rho(md, rho)
    n = length(md.x)
    if n == 1
        return [q.a + q.Z - 1.0], q
    end
    gradient = zeros(n)
    for k in 1:n
        xd = [D(md.x[j], j == k ? 1.0 : 0.0) for j in 1:n]
        differentiated = _model(md.T, xd, md.p)
        gradient[k] = _at_rho(differentiated, rho).a.d
    end
    mean_gradient = sum(md.x .* gradient)
    mu = [q.a + q.Z - 1.0 + gradient[k] - mean_gradient for k in 1:n]
    mu, q
end

function _properties(md, rho, molar_mass; phase="density")
    mu, q = _chemical(md, rho)
    q.Z > 0.0 ||
        throw(DomainError(q.Z, "fugacity coefficients require positive pressure"))
    td = _model(D(md.T, 1.0), md.x, md.p)
    aT = _at_rho(td, rho).a.d
    lnphi = mu .- log(q.Z)
    A = R * md.T * q.a
    H = R * md.T * (-md.T * aT + q.Z - 1.0)
    # The supplied public table uses the ideal gas at the same T and density
    # for residual entropy. Also expose the same-T,P reference of A.48.
    SV = R * (-q.a - md.T * aT)
    SP = SV + R * log(q.Z)
    pressure = rho * R * md.T * q.Z
    all(isfinite, (A, H, SV, SP, pressure, q.Z)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic property"))
    (_, dpdeta) = _pressure_slope(md, rho * md.b)
    (T_K=md.T, P_Pa=pressure, rho_mol_m3=rho,
     rho_mass_kg_m3=rho * sum(md.x .* molar_mass) / 1000.0,
     Z=q.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=SV,
     Sres_TV_J_mol_K=SV, Sres_TP_J_mol_K=SP,
     Gres_J_mol=R * md.T * (q.a + q.Z - 1.0 - log(q.Z)),
     lnphi=lnphi, mu_res_over_RT=mu, eta=rho * md.b,
     dP_drho_T=dpdeta * md.b, phase=phase, converged=true)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Pressure is in Pa,
Helmholtz energy in J/mol. Zero density returns the exact ideal-gas limit.
Negative pressures on a homogeneous EOS continuation are permitted.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    md = _model(T, xx, p)
    rho = _check_density(md, rho_mol_m3)
    q = _at_rho(md, rho)
    pressure = rho * R * T * q.Z
    A = R * T * q.a
    all(isfinite, (pressure, q.Z, A)) ||
        throw(ConvergenceError("nonfinite fixed-density calculation"))
    (P_Pa=pressure, Z=q.Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanically stable root for "vapor", the highest
for "liquid", or the minimum homogeneous Gibbs-energy root for "stable".
Residual entropy Sres_J_mol_K follows the supplied public table's same-T,V
ideal reference. Sres_TP_J_mol_K supplies the same-T,P reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    masses = _vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol"; positive=true)
    branch = _phase(phase)
    md = _model(T, xx, p)
    roots = _density_roots(md, pressure)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root found below close packing"))
    eta = if branch == "vapor"
        first(roots)
    elseif branch == "liquid"
        last(roots)
    else
        gibbs = [begin
            q = _at_eta(md, e)
            q.a + q.Z - 1.0 - log(q.Z)
        end for e in roots]
        roots[argmin(gibbs)]
    end
    result = _properties(md, eta / md.b, masses; phase=branch)
    merge(result, (P_target_Pa=pressure, density_root_count=length(roots),
                   pressure_relative_error=(result.P_Pa - pressure) / pressure))
end

"""
    evaluate_density_state(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                           molar_mass_g_mol, kij)

Full homogeneous properties at specified molar density; no phase selection.
The state must have positive Z for real fugacity coefficients.
"""
function evaluate_density_state(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K,
                                molar_mass_g_mol, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = _vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol"; positive=true)
    md = _model(T, xx, p)
    rho = _check_density(md, rho_mol_m3)
    _properties(md, rho, masses)
end

# Pure saturation is also used for binary endpoints.
function _pure_saturation(md)
    spins = _spinodals(md)
    length(spins) >= 2 ||
        throw(ConvergenceError("no distinct vapor and liquid branches at this temperature"))
    vapor_end, liquid_start = first(spins), last(spins)
    pmax = _pressure_eta(md, vapor_end)
    pmin = max(0.0, _pressure_eta(md, liquid_start))
    isfinite(pmax) && pmax > pmin ||
        throw(ConvergenceError("no positive-pressure coexistence interval"))

    lower = pmin > 0.0 ? pmin + (pmax - pmin) * 1.0e-9 : pmax * 1.0e-14
    upper = pmax - (pmax - pmin) * 1.0e-9

    function difference(P)
        ev = _root_eta(md, P, 0.0, vapor_end)
        el = _root_eta(md, P, liquid_start, ETA_MAX)
        isfinite(ev) && isfinite(el) && el > ev > 0.0 ||
            throw(ConvergenceError("saturation density root did not converge"))
        v, l = _at_eta(md, ev), _at_eta(md, el)
        # Equality of total chemical potentials; no log of a tiny liquid Z.
        g = l.a + l.Z - v.a - v.Z + log(el / ev)
        g, el, ev
    end

    fl = difference(lower)[1]
    fu = difference(upper)[1]
    if signbit(fl) == signbit(fu)
        throw(ConvergenceError("pure-fluid chemical potentials do not bracket coexistence"))
    end
    a, b = log(lower), log(upper)
    P, el, ev = NaN, NaN, NaN
    for iteration in 1:100
        mid = (a + b) / 2.0
        P = exp(mid)
        f, el, ev = difference(P)
        if abs(f) < 2.0e-10 || b - a < 2.0e-12
            break
        end
        if signbit(f) == signbit(fl)
            a, fl = mid, f
        else
            b, fu = mid, f
        end
    end
    f, el, ev = difference(P)
    abs(f) < 2.0e-8 && el / ev > 1.001 ||
        throw(ConvergenceError("distinct pure-fluid saturation did not converge"))
    pl, dpl = _pressure_slope(md, el)
    pv, dpv = _pressure_slope(md, ev)
    dpl > 0.0 && dpv > 0.0 &&
        max(abs(pl - P), abs(pv - P)) <= 5.0e-7 * P ||
        throw(ConvergenceError("pure saturation failed pressure or stability checks"))
    (P_Pa=P, rho_liquid_mol_m3=el / md.b,
     rho_vapor_mol_m3=ev / md.b, converged=true)
end

function _logistic_pair(z)
    if z >= 0.0
        e = exp(-z)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(z)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_residual(u, mdl)
    all(isfinite, u) || return nothing
    abs(u[3]) < 650.0 || return nothing
    rhol, rhov = exp(u[1]), exp(u[2])
    isfinite(rhol) && isfinite(rhov) && rhol > rhov > 0.0 || return nothing
    y = _logistic_pair(u[3])
    mdv = _model(mdl.T, y, mdl.p)
    el, ev = rhol * mdl.b, rhov * mdv.b
    0.0 < el < ETA_MAX && 0.0 < ev < ETA_MAX || return nothing
    mul, ql = _chemical(mdl, rhol)
    muv, qv = _chemical(mdv, rhov)
    # Equal pressure and equal total chemical potentials. These residuals
    # remain evaluable even if a trial liquid has negative pressure.
    r = [
        (rhol / rhov) * ql.Z - qv.Z,
        u[1] - u[2] + log(mdl.x[1]) - log(y[1]) + mul[1] - muv[1],
        u[1] - u[2] + log(mdl.x[2]) - log(y[2]) + mul[2] - muv[2]
    ]
    all(isfinite, r) || return nothing
    (r=r, rhol=rhol, rhov=rhov, y=y, mdl=mdl, mdv=mdv, ql=ql, qv=qv)
end

function _bubble_newton(initial, mdl)
    u = copy(initial)
    h = 2.0e-5
    for iteration in 1:100
        current = _bubble_residual(u, mdl)
        current === nothing && return nothing
        r = current.r
        if maximum(abs.(r)) < 2.0e-9
            return merge(current, (iterations=iteration,))
        end
        J = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            rp, rm = _bubble_residual(up, mdl), _bubble_residual(um, mdl)
            (rp === nothing || rm === nothing) && return nothing
            J[:, j] = (rp.r .- rm.r) ./ (2.0 * h)
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ r)
        catch err
            if err isa SingularException || err isa LinearAlgebra.LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        if largest > 2.0
            step .*= 2.0 / largest
        end
        merit = sum(abs2, r)
        accepted = false
        alpha = 1.0
        for backtrack in 1:25
            trial_u = u .+ alpha .* step
            trial = _bubble_residual(trial_u, mdl)
            if trial !== nothing &&
               sum(abs2, trial.r) < (1.0 - 1.0e-4 * alpha) * merit
                u = trial_u
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function _accept_bubble(solution, liquid_spins)
    solution === nothing && return nothing
    s = solution
    s.rhol / s.rhov > 1.001 || return nothing
    T = s.mdl.T
    pl = s.rhol * R * T * s.ql.Z
    pv = s.rhov * R * T * s.qv.Z
    isfinite(pl) && isfinite(pv) && pl > 0.0 && pv > 0.0 || return nothing
    abs(pl - pv) <= 5.0e-7 * max(pl, pv) || return nothing
    el, ev = s.rhol * s.mdl.b, s.rhov * s.mdv.b
    _pressure_slope(s.mdl, el)[2] > 0.0 || return nothing
    _pressure_slope(s.mdv, ev)[2] > 0.0 || return nothing
    P = (pl + pv) / 2.0
    lr = _density_roots(s.mdl, P, liquid_spins)
    vr = _density_roots(s.mdv, P)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(last(lr) - el) <= 2.0e-5 * el || return nothing
    abs(first(vr) - ev) <= 2.0e-5 * ev || return nothing
    (P_Pa=P, y_vapor=s.y ./ sum(s.y), rho_liquid_mol_m3=s.rhol,
     rho_vapor_mol_m3=s.rhov, converged=true, iterations=s.iterations,
     chemical_potential_residual=copy(s.r[2:3]),
     pressure_relative_error=(pl - pv) / P)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble point. Solves pressure and component fugacity
equalities with distinct, mechanically stable liquid and vapor densities.
Binary endpoints reduce to pure saturation. A clear ConvergenceError is
raised if no validated distinct solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _vector(molar_mass_g_mol, 2, "molar_mass_g_mol"; positive=true)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] > 0.0 ? 1 : 2
        pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        result = _pure_saturation(_model(T, [1.0], pure))
        return merge(result, (y_vapor=copy(x),))
    end

    mdl = _model(T, x, p)
    spins = _spinodals(mdl)
    scale = R * T / mdl.b
    liquid_seeds = Float64[]

    # Use dense isobaric roots when available, followed by parameter-independent
    # packing-fraction seeds. No component database or critical-property table
    # is needed.
    for fraction in (1.0e-5, 1.0e-3, 1.0e-2, 0.05, 0.15)
        roots = _density_roots(mdl, fraction * scale, spins)
        if !isempty(roots) && last(roots) > 0.035
            push!(liquid_seeds, last(roots))
        end
    end
    if length(spins) >= 2
        emin = last(spins)
        pmin = _pressure_eta(mdl, emin)
        P = max(1.0e-5 * scale, pmin + 1.0e-3 * scale)
        roots = _density_roots(mdl, P, spins)
        !isempty(roots) && push!(liquid_seeds, last(roots))
    end
    append!(liquid_seeds, (0.45, 0.35, 0.25, 0.55))
    # Preserve the physically informed seed order.
    ordered = Float64[]
    for e in liquid_seeds
        all(t -> abs(t - e) > 1.0e-5, ordered) && push!(ordered, e)
    end

    for eta_l in ordered
        rhol = eta_l / mdl.b
        mul, ql = _chemical(mdl, rhol)
        logs = [log(rhol) + log(x[i]) + mul[i] for i in 1:2]
        all(isfinite, logs) || continue
        top = maximum(logs)
        log_rhov_ideal = top + log(sum(exp.(logs .- top)))
        yideal = exp.(logs .- log_rhov_ideal)
        guesses = (clamp(yideal[1], 1.0e-12, 1.0 - 1.0e-12),
                   x[1], 0.02, 0.98, 0.5)
        for y1 in guesses
            y = [y1, 1.0 - y1]
            mdv = _model(T, y, p)
            upper = min(0.15 / mdv.b, 0.65 * rhol)
            lower = min(1.0e-12 / mdv.b, upper * 1.0e-6)
            for factor in (1.0, 0.25)
                logrv = clamp(log_rhov_ideal + log(factor), log(lower), log(upper))
                initial = [log(rhol), logrv, log(y[1] / y[2])]
                solution = _bubble_newton(initial, mdl)
                result = _accept_bubble(solution, spins)
                result !== nothing && return result
            end
        end
    end
    throw(ConvergenceError(
        "no distinct stable liquid-vapor bubble point converged; " *
        "the temperature/composition may lie outside the two-phase region"))
end

end