module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const C = pi / 6.0
const ETA_MAX = pi / (3.0 * sqrt(2.0))

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# First-order directional automatic differentiation, entirely local to this
# module. No finite differences are used for thermodynamic properties.
struct Dual <: Number
    v::Float64
    d::Float64
end
Base.zero(::Type{Dual}) = Dual(0.0, 0.0)
Base.zero(::Dual) = zero(Dual)
Base.one(::Type{Dual}) = Dual(1.0, 0.0)
Base.one(::Dual) = one(Dual)
Base.:+(a::Dual, b::Dual) = Dual(a.v + b.v, a.d + b.d)
Base.:+(a::Dual, b::Real) = Dual(a.v + b, a.d)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual) = Dual(-a.v, -a.d)
Base.:-(a::Dual, b::Dual) = Dual(a.v - b.v, a.d - b.d)
Base.:-(a::Dual, b::Real) = Dual(a.v - b, a.d)
Base.:-(a::Real, b::Dual) = Dual(a - b.v, -b.d)
Base.:*(a::Dual, b::Dual) = Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::Dual, b::Real) = Dual(a.v * b, a.d * b)
Base.:*(a::Real, b::Dual) = b * a
Base.:/(a::Dual, b::Dual) =
    Dual(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::Dual, b::Real) = Dual(a.v / b, a.d / b)
Base.:/(a::Real, b::Dual) = Dual(Float64(a), 0.0) / b
function Base.:^(a::Dual, n::Integer)
    n == 0 && return one(Dual)
    n == 1 && return a
    return Dual(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.exp(a::Dual) = begin
    v = exp(a.v)
    Dual(v, v * a.d)
end
Base.log(a::Dual) = Dual(log(a.v), a.d / a.v)
Base.log1p(a::Dual) = Dual(log1p(a.v), a.d / (1.0 + a.v))

# Gross and Sadowski (2001), Table 1. Tuple index j corresponds to power j-1.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name contains nonfinite values"))
    return w
end

function _positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(DomainError(v, "$name must be finite and positive"))
    return z
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(z -> z >= 0.0, xx) || throw(ArgumentError("x must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("x must sum to one (tolerance 1e-8)"))
    xx ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij contains nonfinite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return xx, Parameters(mm, ss, ee, kk)
end

function _masses(masses, n)
    w = _vector(masses, "molar_mass_g_mol")
    length(w) == n || throw(ArgumentError("molar mass vector has wrong length"))
    all(z -> z > 0.0, w) || throw(ArgumentError("molar masses must be positive"))
    return w
end

function _poly(coeff, z)
    a = coeff[end]
    for i in (length(coeff) - 1):-1:1
        a = a * z + coeff[i]
    end
    return a
end

# Mole fractions are intentionally NOT normalized here. Composition derivatives
# must be independent derivatives at fixed total number density (A.33).
function _thermal(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = s[1]
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    a = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    b = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sig = (p.sigma[i] + p.sigma[j]) / 2.0
        e = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        s1 += w * e
        s2 += w * e^2
    end
    return (d=d, s=s, mb=mb, a=a, b=b, s1=s1, s2=s2, x=x, m=p.m)
end

function _check_thermal(th)
    all(isfinite, th.s) && all(z -> z > 0.0, th.s) &&
        isfinite(th.s1) && isfinite(th.s2) ||
        throw(ArgumentError("parameters exceed the supported floating-point range"))
    return th
end

# rho here is molecular number density in angstrom^-3.
# Moment ratios remove all divisions by rho and give a regular vacuum limit.
function _kernel(th, rho)
    s0, s1, s2, s3 = th.s
    t = C * rho
    eta = t * s3
    q = 1.0 - eta
    z2 = t * s2
    ahs = 3.0 * t * s1 * s2 / (s0 * q) +
          t * s2^3 / (s0 * s3 * q^2) +
          (s2^3 / (s0 * s3^2) - 1.0) * log1p(-eta)
    zhs = eta / q + 3.0 * t * s1 * s2 / (s0 * q^2) +
          (3.0 - eta) * t^2 * s2^3 / (s0 * q^3)
    ahc = th.mb * ahs
    zhc = th.mb * zhs
    for i in eachindex(th.x)
        di = th.d[i]
        gm1 = eta / q + 1.5 * di * z2 / q^2 +
              0.5 * di^2 * z2^2 / q^3
        g = 1.0 + gm1
        rdg = eta / q^2 +
              (di / 2.0) * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
              (di / 2.0)^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        weight = th.x[i] * (th.m[i] - 1.0)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rdg / g
    end
    f = (8.0 * eta - 2.0 * eta^2) / q^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + th.mb * f + (1.0 - th.mb) * g)
    c2 = -c1^2 *
         (th.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
          (1.0 - th.mb) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (q^3 * (2.0 - eta)^3))
    i1 = _poly(th.a, eta)
    i2 = _poly(th.b, eta)
    ei1 = _poly([j * th.a[j] for j in 1:7], eta)
    ei2 = _poly([j * th.b[j] for j in 1:7], eta)
    adisp = -2.0 * pi * rho * i1 * th.s1 -
            pi * rho * th.mb * c1 * i2 * th.s2
    zdisp = -2.0 * pi * rho * ei1 * th.s1 -
            pi * rho * th.mb * (c1 * ei2 + c2 * eta * i2) * th.s2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _a_temperature_derivative(T, rho_mol, x, p)
    th = _thermal(Dual(T, 1.0), x, p)
    return _kernel(th, rho_mol * NUMBER_DENSITY_FACTOR).a.d
end

function _lnphi(T, rho_mol, x, p, a, Z)
    Z > 0.0 || throw(ConvergenceError("fugacity requires positive pressure"))
    grad = zeros(length(x))
    nr = rho_mol * NUMBER_DENSITY_FACTOR
    for k in eachindex(x)
        xd = [Dual(x[i], i == k ? 1.0 : 0.0) for i in eachindex(x)]
        grad[k] = _kernel(_thermal(T, xd, p), nr).a.d
    end
    correction = sum(x .* grad)
    mu = [a + Z - 1.0 + g - correction for g in grad]
    lp = mu .- log(Z)
    all(isfinite, lp) ||
        throw(ConvergenceError("nonfinite chemical potential"))
    return lp, mu
end

function _bisect(f, lo, hi; ftol=0.0, maxiter=160)
    fl = f(lo)
    fh = f(hi)
    isfinite(fl) && isfinite(fh) ||
        throw(ConvergenceError("nonfinite bracketing function"))
    abs(fl) <= ftol && return lo
    abs(fh) <= ftol && return hi
    signbit(fl) != signbit(fh) ||
        throw(ConvergenceError("root is not bracketed"))
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        if mid == lo || mid == hi
            return abs(fl) < abs(fh) ? lo : hi
        end
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite root iteration"))
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    root = abs(fl) < abs(fh) ? lo : hi
    abs(f(root)) <= max(ftol, 1.0e-12 * max(abs(fl), abs(fh))) ||
        throw(ConvergenceError("bisection did not converge"))
    return root
end

function _eta_pressure(T, th, h, eta)
    z = _kernel(th, eta / (C * th.s[4])).Z
    return R * T * eta * z / h
end

# Dimensionless slope, proportional to (dP/drho)_T.
function _slope(th, eta)
    z = _kernel(th, Dual(eta, 1.0) / (C * th.s[4])).Z
    return z.v + eta * z.d
end

function _extremum(f, lo, hi, direction)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = direction * f(a), direction * f(b)
    for iteration in 1:56
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = direction * f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = direction * f(b)
        end
    end
    return (lo + hi) / 2.0
end

# Partition an isotherm at spinodals. Refining local extrema of the slope also
# detects narrow negative-slope intervals close to a critical point.
function _curve(T, x, p)
    th = _check_thermal(_thermal(T, x, p))
    h = C * NUMBER_DENSITY_FACTOR * th.s[4]
    grid = sort!(unique(vcat([0.0],
                 exp.(range(log(1.0e-14), log(0.05), length=80)),
                 collect(range(0.0, ETA_MAX, length=385)))))
    slope = [_slope(th, e) for e in grid]
    all(isfinite, slope) ||
        throw(ConvergenceError("nonfinite pressure derivative"))
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if slope[i] > 0.0 && slope[i - 1] > 0.0 && slope[i + 1] > 0.0 &&
           slope[i] < slope[i - 1] && slope[i] < slope[i + 1]
            push!(extra, _extremum(e -> _slope(th, e),
                                  grid[i - 1], grid[i + 1], 1.0))
        elseif slope[i] < 0.0 && slope[i - 1] < 0.0 && slope[i + 1] < 0.0 &&
               slope[i] > slope[i - 1] && slope[i] > slope[i + 1]
            push!(extra, _extremum(e -> _slope(th, e),
                                  grid[i - 1], grid[i + 1], -1.0))
        end
    end
    if !isempty(extra)
        grid = sort!(unique(vcat(grid, extra)))
        slope = [_slope(th, e) for e in grid]
    end
    spins = Float64[]
    for i in 1:(length(grid) - 1)
        if slope[i] == 0.0
            push!(spins, grid[i])
        elseif signbit(slope[i]) != signbit(slope[i + 1])
            push!(spins, _bisect(e -> _slope(th, e), grid[i], grid[i + 1];
                                ftol=1.0e-13))
        end
    end
    edges = sort!(unique(vcat([0.0], spins, [ETA_MAX])))
    pressures = [_eta_pressure(T, th, h, e) for e in edges]
    all(isfinite, pressures) ||
        throw(ConvergenceError("nonfinite pressure on isotherm"))
    return (T=T, x=x, p=p, th=th, h=h, edges=edges, pressures=pressures)
end

function _roots(curve, P)
    roots = Float64[]
    for i in 1:(length(curve.edges) - 1)
        lo, hi = curve.edges[i], curve.edges[i + 1]
        pl, ph = curve.pressures[i], curve.pressures[i + 1]
        min(pl, ph) <= P <= max(pl, ph) || continue
        f = e -> _eta_pressure(curve.T, curve.th, curve.h, e) - P
        eta = _bisect(f, lo, hi; ftol=1.0e-11 * P)
        if eta > 0.0 && eta < ETA_MAX && _slope(curve.th, eta) > 0.0 &&
           abs(f(eta)) <= 1.0e-8 * P
            if isempty(roots) ||
               abs(eta - roots[end]) > 1.0e-9 * max(eta, roots[end])
                push!(roots, eta)
            end
        end
    end
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Zero density is accepted and gives the ideal vacuum limit. A mechanically
unstable homogeneous state can still have a well-defined pressure.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho_mol_m3, "molar density must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    th = _check_thermal(_thermal(T, xx, p))
    eta = C * rho * NUMBER_DENSITY_FACTOR * th.s[4]
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction reaches or exceeds closest packing"))
    k = _kernel(th, rho * NUMBER_DENSITY_FACTOR)
    pressure = rho * R * T * k.Z
    all(isfinite, (pressure, k.Z, k.a)) ||
        throw(ConvergenceError("nonfinite homogeneous pressure calculation"))
    return (P_Pa=pressure, Z=k.Z, Ares_J_mol=R * T * k.a,
            eta=k.eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "stable", "vapor", or "liquid". Vapor/liquid select the smallest/
largest mechanically stable density root. Stable minimizes homogeneous Gibbs
energy at the supplied composition.

Sres_J_mol_K uses the fixed-density ideal-gas reference, matching the supplied
public table. Sres_PT_J_mol_K additionally gives the fixed-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    curve = _curve(T, xx, p)
    roots = _roots(curve, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root below closest packing"))
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        gibbs = [begin
            k = _kernel(curve.th, e / (C * curve.th.s[4]))
            k.a + k.Z - 1.0 - log(k.Z)
        end for e in roots]
        argmin(gibbs)
    end
    eta = roots[index]
    rho = eta / curve.h
    k = _kernel(curve.th, rho * NUMBER_DENSITY_FACTOR)
    aT = _a_temperature_derivative(T, rho, xx, p)
    lp, mu = _lnphi(T, rho, xx, p, k.a, k.Z)
    A = R * T * k.a
    H = R * T * (-T * aT + k.Z - 1.0)
    Sv = -R * (k.a + T * aT)
    Sp = Sv + R * log(k.Z)
    all(isfinite, (rho, k.Z, A, H, Sv, Sp)) ||
        throw(ConvergenceError("nonfinite homogeneous state properties"))
    return (rho_mol_m3=rho, rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
            Z=k.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_PT_J_mol_K=Sp, Gres_J_mol=A + R * T * (k.Z - 1.0 - log(k.Z)),
            lnphi=lp, mures_RT=mu, eta=eta, density_root_count=length(roots),
            entropy_reference="T,rho", converged=true)
end

function _pure_model(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# Pure saturation is computed from the EOS itself, not from a vapor-pressure
# correlation. Used both for binary endpoints and numerical initial estimates.
function _pure_saturation(T, p)
    curve = _curve(T, [1.0], p)
    length(curve.edges) >= 4 || return nothing
    high = curve.pressures[2]
    low = max(0.0, curve.pressures[end - 1])
    isfinite(high) && high > low && high > 0.0 || return nothing
    margin = max(1.0e-10 * (high - low), 16.0 * eps(high))
    plo = low > 0.0 ? low + margin : max(high * 1.0e-12, 1.0e-100)
    phi = high - margin
    plo < phi || return nothing
    function difference(u)
        P = exp(u)
        roots = _roots(curve, P)
        length(roots) >= 2 || return nothing
        roots[end] > roots[1] * (1.0 + 1.0e-7) || return nothing
        v = _kernel(curve.th, roots[1] / (C * curve.th.s[4]))
        l = _kernel(curve.th, roots[end] / (C * curve.th.s[4]))
        return l.a + l.Z - 1.0 - log(l.Z) -
               (v.a + v.Z - 1.0 - log(v.Z))
    end
    previous_u = 0.0
    previous_f = 0.0
    have_previous = false
    answer = nothing
    for u in range(log(plo), log(phi), length=49)
        f = difference(u)
        if f === nothing || !isfinite(f)
            have_previous = false
            continue
        end
        if abs(f) <= 1.0e-10
            answer = u
            break
        end
        if have_previous && signbit(f) != signbit(previous_f)
            answer = _bisect(z -> difference(z), previous_u, u; ftol=1.0e-10)
            break
        end
        previous_u, previous_f, have_previous = u, f, true
    end
    answer === nothing && return nothing
    P = exp(answer)
    roots = _roots(curve, P)
    length(roots) >= 2 || return nothing
    return (P=P, rhoL=roots[end] / curve.h, rhoV=roots[1] / curve.h,
            etaL=roots[end], etaV=roots[1], curve=curve)
end

function _reference_scale(T, p)
    t = T
    for attempt in 1:12
        sat = _pure_saturation(t, p)
        if sat !== nothing
            if t == T
                return sat.P
            end
            th = sat.curve.th
            v = _kernel(th, sat.rhoV * NUMBER_DENSITY_FACTOR)
            l = _kernel(th, sat.rhoL * NUMBER_DENSITY_FACTOR)
            atv = _a_temperature_derivative(t, sat.rhoV, [1.0], p)
            atl = _a_temperature_derivative(t, sat.rhoL, [1.0], p)
            hvap = R * t * (-t * (atv - atl) + v.Z - l.Z)
            exponent = clamp(hvap / R * (1.0 / t - 1.0 / T), -60.0, 60.0)
            return sat.P * exp(exponent)
        end
        t *= 0.8
    end
    th = _thermal(T, [1.0], p)
    h = C * NUMBER_DENSITY_FACTOR * th.s[4]
    return 0.05 * R * T / h
end

# Stable evaluation of both fractions, including strongly asymmetric vapors.
function _fractions(v)
    if v >= 0.0
        w = exp(-v)
        return [1.0 / (1.0 + w), w / (1.0 + w)]
    else
        w = exp(v)
        return [w / (1.0 + w), 1.0 / (1.0 + w)]
    end
end

function _bubble_residual(u, v, liquid_curve, x, p)
    isfinite(u) && isfinite(v) && abs(v) < 700.0 || return nothing
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    y = _fractions(v)
    all(z -> z > 0.0, y) || return nothing
    lr = _roots(liquid_curve, P)
    isempty(lr) && return nothing
    vapor_curve = _curve(liquid_curve.T, y, p)
    vr = _roots(vapor_curve, P)
    isempty(vr) && return nothing
    rhoL = lr[end] / liquid_curve.h
    rhoV = vr[1] / vapor_curve.h
    # Exclude the ubiquitous single-phase solution y=x.
    rhoL > rhoV * (1.0 + 1.0e-6) || return nothing
    kl = _kernel(liquid_curve.th, rhoL * NUMBER_DENSITY_FACTOR)
    kv = _kernel(vapor_curve.th, rhoV * NUMBER_DENSITY_FACTOR)
    ll, _ = _lnphi(liquid_curve.T, rhoL, x, p, kl.a, kl.Z)
    lv, _ = _lnphi(liquid_curve.T, rhoV, y, p, kv.a, kv.Z)
    residual = log.(x) .+ ll .- log.(y) .- lv
    all(isfinite, residual) || return nothing
    return (r=residual, P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV)
end

_norm(z) = maximum(abs, z.r)

function _bubble_newton(u, v, liquid_curve, x, p)
    current = _bubble_residual(u, v, liquid_curve, x, p)
    current === nothing && return nothing
    step = 1.0e-4
    for iteration in 1:65
        _norm(current) <= 1.0e-8 && return current
        columns = Vector{Vector{Float64}}()
        for axis in 1:2
            up = u + (axis == 1 ? step : 0.0)
            vp = v + (axis == 2 ? step : 0.0)
            um = u - (axis == 1 ? step : 0.0)
            vm = v - (axis == 2 ? step : 0.0)
            plus = _bubble_residual(up, vp, liquid_curve, x, p)
            minus = _bubble_residual(um, vm, liquid_curve, x, p)
            if plus !== nothing && minus !== nothing
                push!(columns, (plus.r - minus.r) / (2.0 * step))
            elseif plus !== nothing
                push!(columns, (plus.r - current.r) / step)
            elseif minus !== nothing
                push!(columns, (current.r - minus.r) / step)
            else
                return nothing
            end
        end
        a, c = columns[1]
        b, d = columns[2]
        det = a * d - b * c
        isfinite(det) && abs(det) > 1.0e-14 * max(1.0, abs(a * d), abs(b * c)) ||
            return nothing
        f1, f2 = current.r
        du = (-d * f1 + b * f2) / det
        dv = (c * f1 - a * f2) / det
        all(isfinite, (du, dv)) || return nothing
        scale = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
        du /= scale
        dv /= scale
        accepted = false
        damping = 1.0
        for trial in 1:18
            candidate = _bubble_residual(u + damping * du, v + damping * dv,
                                         liquid_curve, x, p)
            if candidate !== nothing && _norm(candidate) < _norm(current)
                u += damping * du
                v += damping * dv
                current = candidate
                accepted = true
                break
            end
            damping /= 2.0
        end
        accepted || return nothing
    end
    return _norm(current) <= 1.0e-8 ? current : nothing
end

function _bubble_result(z)
    return (P_Pa=z.P_Pa, y_vapor=z.y_vapor,
            rho_liquid_mol_m3=z.rho_liquid_mol_m3,
            rho_vapor_mol_m3=z.rho_vapor_mol_m3,
            ln_fugacity_residual=z.r, converged=true)
end

function _bubble_failure(reason)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, reason=reason)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium with specified liquid
composition. Endpoint compositions use pure-fluid saturation. No two-phase
solution, or numerical failure to find one, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    try
        if x[1] == 0.0 || x[2] == 0.0
            i = x[1] == 0.0 ? 2 : 1
            sat = _pure_saturation(T, _pure_model(p, i))
            sat === nothing &&
                return _bubble_failure("no pure-component saturation solution found")
            return (P_Pa=sat.P, y_vapor=copy(x),
                    rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                    ln_fugacity_residual=[0.0, 0.0], converged=true)
        end
        liquid_curve = _curve(T, x, p)
        scales = [_reference_scale(T, _pure_model(p, i)) for i in 1:2]
        all(z -> isfinite(z) && z > 0.0, scales) ||
            return _bubble_failure("could not construct finite initial estimates")
        P0 = sum(x .* scales)
        u0 = log(P0)
        v0 = log(x[1]) + log(scales[1]) - log(x[2]) - log(scales[2])
        for factor in (1.0, 0.3, 3.0, 0.1, 10.0)
            z = _bubble_newton(u0 + log(factor), v0, liquid_curve, x, p)
            z !== nothing && return _bubble_result(z)
        end
        # Additional starts are chosen by actual residuals over a broad pressure
        # range. These are estimates only; every accepted result must satisfy
        # both component fugacity equations and have distinct densities.
        candidates = Tuple{Float64,Float64,Float64}[]
        for offset in range(-10.0, 10.0, length=41), shift in (0.0, -2.0, 2.0)
            u, v = u0 + offset, v0 + shift
            z = _bubble_residual(u, v, liquid_curve, x, p)
            z === nothing || push!(candidates, (_norm(z), u, v))
        end
        sort!(candidates; by=first)
        for j in 1:min(8, length(candidates))
            _, u, v = candidates[j]
            z = _bubble_newton(u, v, liquid_curve, x, p)
            z !== nothing && return _bubble_result(z)
        end
        return _bubble_failure("no distinct vapor-liquid solution converged")
    catch e
        e isa ConvergenceError || rethrow()
        return _bubble_failure(e.message)
    end
end

end