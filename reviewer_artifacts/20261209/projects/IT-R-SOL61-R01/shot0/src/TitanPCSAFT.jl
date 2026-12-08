module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_PER_A3 = AVOGADRO * 1.0e-30
const ETA_MAX = 0.999

# Rows are polynomial orders 0:6; columns are the three chain-length terms.
const ACOEF = [
    0.9105631445  -0.3084016918  -0.0906148351
    0.6361281449   0.1860531159   0.4527842806
    2.6861347891  -2.5030047259   0.5962700728
   -26.547362491  21.419793629   -1.7241829131
    97.759208784 -65.255885330   -4.1302112531
  -159.59154087   83.318680481   13.776631870
    91.297774084 -33.746922930   -8.6728470368
]

const BCOEF = [
    0.7240946941  -0.5755498075   0.0976883116
    2.2382791861   0.6995095521  -0.2557574982
   -4.0025849485   3.8925673390  -9.1558561530
  -21.003576815  -17.215471648   20.642075974
    26.855641363 192.67226447   -38.804430052
   206.55133841 -161.82646165    93.626774077
  -355.60235612 -165.20769346   -29.666905585
]

# A small second-order forward differentiator. Derivatives are propagated
# through the Helmholtz expression rather than differencing EOS outputs.
# It is internal and has no dependencies beyond Julia's standard libraries.
struct Jet
    v::Float64
    d::Vector{Float64}
    h::Matrix{Float64}
end

function _constant(v, n)
    Jet(Float64(v), zeros(n), zeros(n, n))
end

function _seed(v, n, k; logarithmic=false)
    d = zeros(n)
    h = zeros(n, n)
    d[k] = logarithmic ? Float64(v) : 1.0
    if logarithmic
        h[k, k] = Float64(v)
    end
    Jet(Float64(v), d, h)
end

_value(a::Jet) = a.v
_value(a::Real) = Float64(a)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.h + b.h)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.h)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet, b::Jet)
    Jet(a.v * b.v,
        a.d * b.v + b.d * a.v,
        a.h * b.v + b.h * a.v + a.d * transpose(b.d) +
        b.d * transpose(a.d))
end

Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.h * b)
Base.:*(a::Real, b::Jet) = b * a

function _chain(a::Jet, v, first, second)
    Jet(v, first * a.d, first * a.h + second * (a.d * transpose(a.d)))
end

Base.inv(a::Jet) = _chain(a, inv(a.v), -inv(a.v)^2, 2 * inv(a.v)^3)
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, p::Integer)
    p == 0 && return _constant(1.0, length(a.d))
    p == 1 && return a
    _chain(a, a.v^p, p * a.v^(p - 1), p * (p - 1) * a.v^(p - 2))
end

Base.exp(a::Jet) = _chain(a, exp(a.v), exp(a.v), exp(a.v))
Base.log(a::Jet) = _chain(a, log(a.v), inv(a.v), -inv(a.v)^2)
Base.log1p(a::Jet) =
    _chain(a, log1p(a.v), inv(1 + a.v), -inv(1 + a.v)^2)

function _positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    z
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    z = Float64.(collect(v))
    all(isfinite, z) || throw(ArgumentError("$name must contain finite values"))
    z
end

function _inputs(x, m, sigma, epsilon, kij, mass=nothing)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("component vectors must have the same length"))
    all(z -> z >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(z -> z > 0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z >= 0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk - transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have zero diagonal"))
    # Remove only discrepancies already within the accepted numerical tolerance.
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    massv = mass === nothing ? zeros(n) : _vector(mass, "molar_mass_g_mol")
    length(massv) == n ||
        throw(ArgumentError("molar masses must match the component vectors"))
    if mass !== nothing
        all(z -> z > 0, massv) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    (x=xx / sx, m=mm, sigma=ss, epsilon=ee, kij=kk, mass=massv)
end

# Context quantities depend on temperature and composition, but not density.
# This same expression accepts real values or differentiating Jets.
function _context(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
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
    f1 = (s0 - 1) / s0
    f2 = (s0 - 1) * (s0 - 2) / s0^2
    ac = [ACOEF[j, 1] + f1 * ACOEF[j, 2] + f2 * ACOEF[j, 3]
          for j in 1:7]
    bc = [BCOEF[j, 1] + f1 * BCOEF[j, 2] + f2 * BCOEF[j, 3]
          for j in 1:7]
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 = e1 + w * (eij / T)
        e2 = e2 + w * (eij / T)^2
    end
    (T=T, x=x, m=p.m, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
     ac=ac, bc=bc, e1=e1, e2=e2)
end

function _polynomial(c, z)
    v = c[7]
    for j in 6:-1:1
        v = v * z + c[j]
    end
    v
end

# Reduced residual Helmholtz energy a = Ares / (R T).
# The BMCSL expression uses moment ratios, avoiding division by density
# and the cancellation-prone zeta expressions of the original code.
function _helmholtz(c, rho)
    number_density = rho * NUMBER_PER_A3
    t = (pi / 6) * number_density
    eta = t * c.s3
    q = 1 - eta
    ahs = 3 * t * c.s1 * c.s2 / (c.s0 * q) +
          t * c.s2^3 / (c.s0 * c.s3 * q^2) +
          (c.s2^3 / (c.s0 * c.s3^2) - 1) * log1p(-eta)
    chain = 0.0
    for i in eachindex(c.x)
        halfd = c.d[i] / 2
        g = 1 / q + 3 * halfd * t * c.s2 / q^2 +
            2 * halfd^2 * (t * c.s2)^2 / q^3
        chain = chain + c.x[i] * (c.m[i] - 1) * log(g)
    end
    ahc = c.s0 * ahs - chain
    c1 = 1 / (1 + c.s0 * (8 * eta - 2 * eta^2) / q^4 +
              (1 - c.s0) *
              (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (q^2 * (2 - eta)^2))
    i1 = _polynomial(c.ac, eta)
    i2 = _polynomial(c.bc, eta)
    adisp = -2 * pi * number_density * i1 * c.e1 -
            pi * number_density * c.s0 * c1 * i2 * c.e2
    ahc + adisp
end

function _density_eval(c, rho)
    if rho == 0
        return (P=0.0, Z=1.0, a=_constant(0.0, 1), slope=1.0)
    end
    a = _helmholtz(c, _seed(rho, 1, 1; logarithmic=true))
    Z = 1 + a.d[1]
    # slope = (dP/drho)_T / (R T), using logarithmic density derivatives.
    slope = Z + a.h[1, 1]
    P = rho * R * _value(c.T) * Z
    all(isfinite, (a.v, Z, slope, P)) ||
        error("PC-SAFT evaluation produced nonfinite values")
    (P=P, Z=Z, a=a, slope=slope)
end

function _thermo(T, rho, x, p)
    n = length(x)
    nd = n + 2
    tt = _seed(T, nd, 2; logarithmic=true)
    rr = _seed(rho, nd, 1; logarithmic=true)
    xx = [_seed(x[i], nd, i + 2) for i in 1:n]
    c = _context(tt, xx, p)
    eta = (pi / 6) * NUMBER_PER_A3 * rho * _value(c.s3)
    0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie between zero and $ETA_MAX"))
    a = _helmholtz(c, rr)
    Z = 1 + a.d[1]
    weighted = 0.0
    for i in 1:n
        weighted += x[i] * a.d[i + 2]
    end
    mu = [a.v + Z - 1 + a.d[i + 2] - weighted for i in 1:n]
    P = rho * R * T * Z
    all(isfinite, (a.v, Z, P)) && all(isfinite, mu) &&
        all(isfinite, a.d) && all(isfinite, a.h) ||
        error("PC-SAFT thermodynamic derivatives are nonfinite")
    (a=a, Z=Z, P=P, mu=mu, eta=eta, slope=Z + a.h[1, 1])
end

function _bisect(f, lo, hi; ftol=1e-12, rtol=2e-12, maxiter=110)
    fl = f(lo)
    fh = f(hi)
    abs(fl) <= ftol && return lo
    abs(fh) <= ftol && return hi
    signbit(fl) != signbit(fh) ||
        error("root is not bracketed")
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2
        fm = f(mid)
        if abs(fm) <= ftol ||
           hi - lo <= rtol * max(abs(mid), 1e-12)
            return mid
        end
        if signbit(fl) == signbit(fm)
            lo = mid
            fl = fm
        else
            hi = mid
            fh = fm
        end
    end
    error("bracketed root calculation did not converge")
end

# Locate stationary pressures once per temperature/composition. Splitting at
# spinodals brackets stable roots even when a pressure root is very close to
# a local extremum. Dilute densities are included on a logarithmic grid.
function _curve(T, x, p)
    c = _context(T, x, p)
    scale = 1 / ((pi / 6) * NUMBER_PER_A3 * c.s3)
    grid = vcat([0.0],
                exp.(range(log(1e-12), log(0.01); length=60)),
                collect(range(0.01, ETA_MAX; length=701))[2:end])
    spins = Float64[]
    oldeta = grid[1]
    oldslope = 1.0
    for eta in grid[2:end]
        slope = _density_eval(c, scale * eta).slope
        if signbit(slope) != signbit(oldslope)
            root = _bisect(e -> _density_eval(c, scale * e).slope,
                           oldeta, eta; ftol=2e-12)
            if isempty(spins) || abs(root - spins[end]) > 1e-9
                push!(spins, root)
            end
        end
        oldeta = eta
        oldslope = slope
    end
    (c=c, scale=scale, spins=spins)
end

function _pressure_root(curve, P, lo, hi)
    c = curve.c
    scale = curve.scale
    fl = _density_eval(c, scale * lo).P - P
    fh = _density_eval(c, scale * hi).P - P
    tolerance = 2e-10 * max(P, 1.0)
    abs(fl) <= tolerance && lo > 0 && return lo
    abs(fh) <= tolerance && return hi
    signbit(fl) != signbit(fh) || error("pressure root is not bracketed")
    eta = lo + (hi - lo) / 2
    for iteration in 1:110
        v = _density_eval(c, scale * eta)
        f = v.P - P
        abs(f) <= tolerance && return eta
        if signbit(f) == signbit(fl)
            lo = eta
            fl = f
        else
            hi = eta
            fh = f
        end
        derivative = scale * R * _value(c.T) * v.slope
        candidate = eta - f / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + (hi - lo) / 2
        end
        if candidate == eta
            abs(f) <= 1e-8 * max(P, 1.0) && return eta
            error("pressure root reached floating-point resolution")
        end
        eta = candidate
    end
    error("pressure root calculation did not converge")
end

function _roots(curve, P)
    boundaries = vcat([0.0], curve.spins, [ETA_MAX])
    roots = Float64[]
    for i in 1:(length(boundaries) - 1)
        lo, hi = boundaries[i], boundaries[i + 1]
        mid = lo + (hi - lo) / 2
        _density_eval(curve.c, curve.scale * mid).slope > 0 || continue
        pl = _density_eval(curve.c, curve.scale * lo).P
        ph = _density_eval(curve.c, curve.scale * hi).P
        tolerance = 2e-10 * max(P, 1.0)
        if pl - tolerance <= P <= ph + tolerance
            eta = _pressure_root(curve, P, lo, hi)
            if isempty(roots) || abs(eta - roots[end]) > 1e-10
                push!(roots, eta)
            end
        end
    end
    roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density may be zero,
which returns the ideal dilute limit. Positive densities require eta < 0.999.
Negative calculated pressures are returned explicitly; mechanical stability
is reported separately.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, p.x, p)
    eta = (pi / 6) * NUMBER_PER_A3 * rho * c.s3
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below $ETA_MAX"))
    v = _density_eval(c, rho)
    (P_Pa=v.P, Z=v.Z, Ares_J_mol=R * T * v.a.v,
     converged=true, eta=eta, mechanically_stable=v.slope > 0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the root with minimum residual Gibbs energy at the same T,P,x.

Ares and Sres use the ideal-gas reference at the same T and molar density.
Hres = Ures + R*T*(Z-1). Fugacity coefficients use the same T,P reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _inputs(x, m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    curve = _curve(T, p.x, p)
    roots = _roots(curve, P)
    isempty(roots) &&
        error("no mechanically stable density root was found at the specified T,P")
    states = [_thermo(T, curve.scale * eta, p.x, p) for eta in roots]
    index = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        scores = [sum(p.x .* (s.mu .- log(s.Z))) for s in states]
        argmin(scores)
    end
    s = states[index]
    s.Z > 0 || error("selected state has a nonpositive compressibility factor")
    abs(s.P / P - 1) <= 1e-8 ||
        error("selected density does not reproduce the requested pressure")
    rho = curve.scale * roots[index]
    a = s.a
    A = R * T * a.v
    U = -R * T * a.d[2]
    H = U + R * T * (s.Z - 1)
    S = -R * (a.v + a.d[2])
    lnphi = s.mu .- log(s.Z)
    (rho_mol_m3=rho, rho_kg_m3=rho * sum(p.x .* p.mass) / 1000,
     Z=s.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
     Ures_J_mol=U, lnphi=lnphi, mu_res_RT=s.mu,
     converged=true, eta=s.eta, pressure_residual_Pa=s.P - P,
     mechanically_stable=s.slope > 0,
     density_roots_mol_m3=curve.scale .* roots)
end

function _pure_parameters(p, i)
    _inputs([1.0], [p.m[i]], [p.sigma[i]], [p.epsilon[i]],
            zeros(1, 1), [p.mass[i]])
end

# Pure saturation is computed from the EOS, not a vapor-pressure correlation.
# It is also used to supply binary starting estimates.
function _saturation(T, p)
    curve = _curve(T, [1.0], p)
    length(curve.spins) >= 2 || return nothing
    upper = _density_eval(curve.c, curve.scale * curve.spins[1]).P
    lower = _density_eval(curve.c, curve.scale * curve.spins[2]).P
    isfinite(upper) && upper > max(lower, 0) || return nothing
    plo = max(lower > 0 ? lower * (1 + 1e-8) : 0.0,
              upper * 1e-12, 1e-7)
    phi = upper * (1 - 1e-8)
    plo < phi || return nothing

    function difference(logP)
        P = exp(logP)
        roots = _roots(curve, P)
        length(roots) >= 2 || return NaN
        lo = _density_eval(curve.c, curve.scale * roots[1])
        hi = _density_eval(curve.c, curve.scale * roots[end])
        lo.Z > 0 && hi.Z > 0 || return NaN
        (hi.a.v + hi.Z - 1 - log(hi.Z)) -
        (lo.a.v + lo.Z - 1 - log(lo.Z))
    end

    previous = nothing
    for logP in range(log(plo), log(phi); length=55)
        f = difference(logP)
        isfinite(f) || continue
        if previous !== nothing
            oldlogP, oldf = previous
            if signbit(oldf) != signbit(f) || abs(f) < 1e-10
                root = abs(f) < 1e-10 ? logP :
                       _bisect(difference, oldlogP, logP;
                               ftol=2e-11, rtol=2e-12)
                P = exp(root)
                roots = _roots(curve, P)
                length(roots) >= 2 || return nothing
                return (P=P, rhoL=curve.scale * roots[end],
                        rhoV=curve.scale * roots[1])
            end
        end
        previous = (logP, f)
    end
    nothing
end

function _logistic(u)
    if u >= 0
        1 / (1 + exp(-u))
    else
        z = exp(u)
        z / (1 + z)
    end
end

_logit(y) = log(y) - log1p(-y)

# Bubble equations are pressure equality and the two chemical-potential
# equalities. Unknowns are log(rhoL), log(rhoV), and logit(y1).
# log(f_i) = log(x_i) + mu_res_i/RT + log(rho*RT), so Z cancels
# and Newton iterates remain evaluable through negative-pressure regions.
function _bubble_equations(T, x, p, u, pressure_scale)
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    y1 = _logistic(u[3])
    0 < y1 < 1 || throw(DomainError(y1, "vapor fraction outside (0,1)"))
    y = [y1, 1 - y1]
    l = _thermo(T, rhoL, x, p)
    v = _thermo(T, rhoV, y, p)
    F = zeros(3)
    J = zeros(3, 3)
    F[1] = (l.P - v.P) / pressure_scale
    J[1, 1] = rhoL * R * T * l.slope / pressure_scale
    J[1, 2] = -rhoV * R * T * v.slope / pressure_scale
    yprime = y1 * (1 - y1)
    composition_pressure = (v.a.h[1, 3] - v.a.h[1, 4]) * yprime
    J[1, 3] = -rhoV * R * T * composition_pressure / pressure_scale

    for i in 1:2
        F[i + 1] = log(x[i]) + l.mu[i] + u[1] -
                   log(y[i]) - v.mu[i] - u[2]
        dl = l.a.d[1] + l.a.h[1, 1] + l.a.h[i + 2, 1] -
             sum(x[j] * l.a.h[j + 2, 1] for j in 1:2)
        dv = v.a.d[1] + v.a.h[1, 1] + v.a.h[i + 2, 1] -
             sum(y[j] * v.a.h[j + 2, 1] for j in 1:2)
        dc = v.a.h[1, 3] - v.a.h[1, 4] +
             v.a.h[i + 2, 3] - v.a.h[i + 2, 4] -
             sum(y[j] * (v.a.h[j + 2, 3] - v.a.h[j + 2, 4])
                 for j in 1:2)
        ideal_composition = i == 1 ? 1 - y1 : -y1
        J[i + 1, 1] = 1 + dl
        J[i + 1, 2] = -(1 + dv)
        J[i + 1, 3] = -(ideal_composition + dc * yprime)
    end
    (F=F, J=J, liquid=l, vapor=v, rhoL=rhoL, rhoV=rhoV, y=y)
end

function _bubble_newton(T, x, p, initial, pressure_scale)
    u = copy(initial)
    last = nothing
    for iteration in 1:100
        r = try
            _bubble_equations(T, x, p, u, pressure_scale)
        catch e
            if e isa DomainError || e isa ErrorException || e isa OverflowError
                return nothing
            end
            rethrow()
        end
        last = r
        normF = maximum(abs.(r.F))
        pressure = (r.liquid.P + r.vapor.P) / 2
        relative_pressure = abs(r.liquid.P - r.vapor.P) /
                            max(abs(pressure), 1.0)
        if normF <= 2e-9 && relative_pressure <= 1e-8 &&
           maximum(abs.(r.F[2:3])) <= 1e-8 &&
           pressure > 0 && r.liquid.slope > 0 && r.vapor.slope > 0 &&
           u[1] - u[2] > 1e-4
            return (P_Pa=pressure, y_vapor=r.y,
                    rho_liquid_mol_m3=r.rhoL, rho_vapor_mol_m3=r.rhoV,
                    converged=true, iterations=iteration,
                    log_fugacity_residual=r.F[2:3],
                    pressure_relative_residual=relative_pressure)
        end
        delta = try
            -(r.J \ r.F)
        catch e
            if e isa SingularException || e isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, delta) || return nothing
        # Bound each Newton move before the merit-function line search.
        factor = min(1.0,
                     1.0 / max(abs(delta[1]), abs(delta[2]), 1e-15),
                     3.0 / max(abs(delta[3]), 1e-15))
        delta *= factor
        accepted = false
        lambda = 1.0
        for attempt in 1:22
            candidate = u + lambda * delta
            if candidate[1] - candidate[2] > 1e-4 &&
               abs(candidate[3]) < 32 &&
               all(isfinite, candidate)
                trial = try
                    _bubble_equations(T, x, p, candidate, pressure_scale)
                catch e
                    if e isa DomainError || e isa ErrorException || e isa OverflowError
                        nothing
                    else
                        rethrow()
                    end
                end
                if trial !== nothing &&
                   maximum(abs.(trial.F)) < normF * (1 - 1e-4 * lambda)
                    u = candidate
                    accepted = true
                    break
                end
            end
            lambda /= 2
        end
        accepted || return nothing
    end
    nothing
end

function _bubble_failure(x, message)
    (P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point using equality of pressure and
both component fugacities. The two density branches must be distinct and
mechanically stable. Endpoint compositions use pure-fluid saturation.

Nonconvergence (including temperatures without a found coexistence state)
returns `converged=false` and NaN pressure/densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    x = p.x

    sats = [_saturation(T, _pure_parameters(p, i)) for i in 1:2]
    if x[1] == 0 || x[2] == 0
        i = x[1] == 0 ? 2 : 1
        s = sats[i]
        s === nothing &&
            return _bubble_failure(x, "pure endpoint saturation was not found")
        return (P_Pa=s.P, y_vapor=copy(x),
                rho_liquid_mol_m3=s.rhoL, rho_vapor_mol_m3=s.rhoV,
                converged=true, iterations=0,
                log_fugacity_residual=[0.0, 0.0])
    end

    curve = _curve(T, x, p)
    baseline = R * T * curve.scale * 0.02
    if !isempty(curve.spins)
        peak = _density_eval(curve.c, curve.scale * curve.spins[1]).P
        if peak > 0
            baseline = 0.4 * peak
        end
    end
    pure_pressures = [sats[i] === nothing ? NaN : sats[i].P for i in 1:2]
    if all(isfinite, pure_pressures)
        guessP = sum(x .* pure_pressures)
        guessY = x[1] * pure_pressures[1] / guessP
    elseif isfinite(pure_pressures[1])
        pure_pressures[2] = max(20 * pure_pressures[1], baseline)
        guessP = sum(x .* pure_pressures)
        guessY = x[1] * pure_pressures[1] / guessP
    elseif isfinite(pure_pressures[2])
        pure_pressures[1] = max(20 * pure_pressures[2], baseline)
        guessP = sum(x .* pure_pressures)
        guessY = x[1] * pure_pressures[1] / guessP
    else
        guessP = max(baseline, 1.0)
        guessY = x[1]
    end
    guessP = max(guessP, 1.0)
    guessY = clamp(guessY, 1e-10, 1 - 1e-10)

    liquid_eta = length(curve.spins) >= 2 ?
                 clamp(curve.spins[end] + 0.08, 0.20, 0.80) : 0.45
    ys = unique([guessY, x[1], 0.02, 0.20, 0.50, 0.80, 0.98,
                 0.0002, 0.9998])
    for pressure_factor in (1.0, 0.25, 4.0)
        startP = guessP * pressure_factor
        roots = _roots(curve, startP)
        etaL = !isempty(roots) && roots[end] > 0.08 ?
               roots[end] : liquid_eta
        rhoL = curve.scale * etaL
        for y1 in ys
            y = [y1, 1 - y1]
            vc = _context(T, y, p)
            vapor_scale = 1 / ((pi / 6) * NUMBER_PER_A3 * vc.s3)
            rhoV = min(startP / (R * T), 0.06 * vapor_scale, 0.30 * rhoL)
            rhoV = max(rhoV, 1e-10)
            initial = [log(rhoL), log(rhoV), _logit(y1)]
            result = _bubble_newton(T, x, p, initial, max(startP, 1.0))
            result !== nothing && return result
        end
    end
    _bubble_failure(x,
        "no distinct mechanically stable bubble state converged; " *
        "the temperature/composition may be outside the coexistence region")
end

end