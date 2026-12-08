module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-8

# Gross and Sadowski (2001), Table 1. Index 1 corresponds to power zero.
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

# Directional second-order automatic differentiation. d2 is the actual
# second derivative, not its Taylor-series coefficient.
struct Jet <: Number
    v::Float64
    d::Float64
    d2::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)
Base.zero(::Jet) = Jet(0.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.one(::Jet) = Jet(1.0)
Base.one(::Type{Jet}) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.d2 + b.d2)
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, a.d * b.v + a.v * b.d,
        a.d2 * b.v + 2.0 * a.d * b.d + a.v * b.d2)

function Base.inv(a::Jet)
    iv = inv(a.v)
    return Jet(iv, -a.d * iv^2, 2.0 * a.d^2 * iv^3 - a.d2 * iv^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b
Base.:*(a::Jet, b::Real) = a * Jet(b)
Base.:*(a::Real, b::Jet) = Jet(a) * b
Base.:/(a::Jet, b::Real) = a / Jet(b)
Base.:/(a::Real, b::Jet) = Jet(a) / b

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    return Jet(a.v^n, n * a.v^(n - 1) * a.d,
               n * a.v^(n - 1) * a.d2 +
               n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::Jet)
    e = exp(a.v)
    return Jet(e, e * a.d, e * (a.d2 + a.d^2))
end

function Base.log(a::Jet)
    return Jet(log(a.v), a.d / a.v, a.d2 / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::Jet)
    u = 1.0 + a.v
    return Jet(log1p(a.v), a.d / u, a.d2 / u - (a.d / u)^2)
end

_value(a::Jet) = a.v
_value(a::Real) = Float64(a)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, label)
    q = Float64(v)
    isfinite(q) && q > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return q
end

function _composition(x, n)
    length(x) == n || throw(ArgumentError("composition length must equal $n"))
    xx = Float64.(collect(x))
    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    s = sum(xx)
    s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    return xx ./ s
end

function _inputs(T, x, m, sigma, epsilon, kij)
    tt = _positive(T, "temperature")
    n = length(m)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("parameter vectors must have equal lengths"))
    mm = [_positive(v, "segment number") for v in m]
    ss = [_positive(v, "sigma_A") for v in sigma]
    ee = [_positive(v, "epsilon_K") for v in epsilon]
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be a $n by $n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            kijmean = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = kijmean
            kk[j, i] = kijmean
        end
    end
    return tt, _composition(x, n), Model(mm, ss, ee, kk)
end

function _masses(mass, n)
    length(mass) == n ||
        throw(ArgumentError("molar mass vector must have length $n"))
    return [_positive(v, "molar mass in g/mol") for v in mass]
end

# This function deliberately accepts independent (unnormalized) composition
# variables internally. That is necessary for the chemical-potential
# derivative in A.33. Public inputs are validated and normalized beforehand.
function _context(T, x, p::Model)
    n = length(p.m)
    z = zero(T + x[1])
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    c = [z for k in 1:4]
    mbar = z
    for i in 1:n
        xm = x[i] * p.m[i]
        mbar = mbar + xm
        for k in 0:3
            c[k + 1] = c[k + 1] + xm * d[i]^k
        end
    end
    s1 = z
    s2 = z
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        epsilonij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                    (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        reduced_energy = epsilonij / T
        s1 = s1 + weight * reduced_energy
        s2 = s2 + weight * reduced_energy^2
    end
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    aa = [A0[k] + f1 * A1[k] + f2 * A2[k] for k in 1:7]
    bb = [B0[k] + f1 * B1[k] + f2 * B2[k] for k in 1:7]
    w = [x[i] * (p.m[i] - 1.0) for i in 1:n]
    volume = (pi / 6.0) * (N_A / ANGSTROM3_PER_M3) * c[4]
    return (d=d, c=c, mbar=mbar, s1=s1, s2=s2, aa=aa, bb=bb,
            w=w, volume=volume)
end

function _poly(coeff, eta)
    result = coeff[7]
    for k in 6:-1:1
        result = result * eta + coeff[k]
    end
    return result
end

# Dimensionless residual molar Helmholtz energy Ares/(R*T).
# Algebraic cancellation of density in A.6 makes the dilute and zero-density
# limits regular, including their derivatives.
function _alpha(ctx, eta)
    c0, c1, c2, c3 = ctx.c
    om = 1.0 - eta
    r12 = c1 * c2 / (c0 * c3)
    r222 = c2^3 / (c0 * c3^2)
    ahs = 3.0 * r12 * eta / om +
          r222 * eta / om^2 + (r222 - 1.0) * log1p(-eta)
    zeta2 = eta * c2 / c3
    ahc = ctx.mbar * ahs
    for i in eachindex(ctx.d)
        di = ctx.d[i]
        gminus1 = eta / om + 1.5 * di * zeta2 / om^2 +
                  0.5 * di^2 * zeta2^2 / om^3
        ahc = ahc - ctx.w[i] * log1p(gminus1)
    end
    compressibility_inverse =
        1.0 + ctx.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - ctx.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    C1 = 1.0 / compressibility_inverse
    number_density_A3 = 6.0 * eta / (pi * c3)
    adisp = -2.0 * pi * number_density_A3 * _poly(ctx.aa, eta) * ctx.s1 -
            pi * number_density_A3 * ctx.mbar * C1 *
            _poly(ctx.bb, eta) * ctx.s2
    return ahc + adisp
end

function _at_eta(ctx, T, eta)
    a = _alpha(ctx, Jet(eta, 1.0, 0.0))
    Z = 1.0 + eta * a.d
    rho = eta / ctx.volume
    P = rho * R * T * Z
    dpdrho = R * T * (1.0 + 2.0 * eta * a.d + eta^2 * a.d2)
    return (eta=eta, rho=rho, P=P, Z=Z, a=a.v,
            dpdrho=dpdrho, dpdeta=dpdrho / ctx.volume)
end

# Chemical potentials relative to the ideal gas at the same T and density,
# in units R*T. The composition derivatives include the explicit derivative
# of x_i*(m_i-1) in the hard-chain term.
function _thermo(T, rho, x, p::Model)
    ctx = _context(T, x, p)
    eta = rho * ctx.volume
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    s = _at_eta(ctx, T, eta)
    n = length(x)
    grad = Vector{Float64}(undef, n)
    for k in 1:n
        xx = [Jet(x[j], j == k ? 1.0 : 0.0, 0.0) for j in 1:n]
        cx = _context(T, xx, p)
        grad[k] = _alpha(cx, rho * cx.volume).d
    end
    weighted = sum(x .* grad)
    mu = [s.a + s.Z - 1.0 + grad[k] - weighted for k in 1:n]
    return (rho=rho, eta=eta, P=s.P, Z=s.Z, a=s.a,
            mu=mu, dpdrho=s.dpdrho)
end

function _bisect(f, lo, hi; rtol=2.0e-13, atol=2.0e-16)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ErrorException("nonfinite bracketing function"))
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ErrorException("root is not bracketed"))
    for iteration in 1:160
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root iteration"))
        if fm == 0.0 || mid == lo || mid == hi ||
           hi - lo <= max(atol, rtol * max(abs(lo), abs(hi)))
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    throw(ErrorException("bracketed solve exceeded its iteration limit"))
end

# Find spinodal boundaries once for a fixed T and composition. Pressure
# roots are subsequently bracketed on the resulting monotone intervals.
function _landscape(T, x, p::Model; resolution=1000)
    ctx = _context(T, x, p)
    grid = vcat([0.0],
                exp.(range(log(1.0e-14), log(0.02), length=100)),
                collect(range(0.0205, ETA_MAX, length=resolution)))
    extrema = Float64[]
    oldeta = 0.0
    oldslope = _at_eta(ctx, T, oldeta).dpdeta
    for eta in grid[2:end]
        slope = _at_eta(ctx, T, eta).dpdeta
        isfinite(slope) ||
            throw(ErrorException("nonfinite pressure derivative in density search"))
        if signbit(slope) != signbit(oldslope)
            e = _bisect(q -> _at_eta(ctx, T, q).dpdeta, oldeta, eta)
            if isempty(extrema) || abs(e - extrema[end]) > 1.0e-10
                push!(extrema, e)
            end
        elseif slope == 0.0
            if isempty(extrema) || abs(eta - extrema[end]) > 1.0e-10
                push!(extrema, eta)
            end
        end
        oldeta = eta
        oldslope = slope
    end
    return (ctx=ctx, T=T, bounds=vcat([0.0], extrema, [ETA_MAX]))
end

function _roots(land, P)
    roots = NamedTuple[]
    ctx = land.ctx
    T = land.T
    f = eta -> _at_eta(ctx, T, eta).P - P
    for k in 1:(length(land.bounds) - 1)
        lo = land.bounds[k]
        hi = land.bounds[k + 1]
        flo = f(lo)
        fhi = f(hi)
        if !isfinite(flo) || !isfinite(fhi)
            continue
        end
        eta = if flo == 0.0
            lo
        elseif fhi == 0.0
            hi
        elseif signbit(flo) != signbit(fhi)
            _bisect(f, lo, hi; atol=1.0e-18)
        else
            continue
        end
        eta > 0.0 || continue
        s = _at_eta(ctx, T, eta)
        s.dpdrho > 0.0 && s.Z > 0.0 || continue
        if isempty(roots) || abs(s.rho - roots[end].rho) >
                              1.0e-9 * max(s.rho, roots[end].rho)
            push!(roots, s)
        end
    end
    sort!(roots; by=s -> s.rho)
    return roots
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous fixed-density state. Density is mol/m³ and sigma is
angstrom. Zero density is supported. Negative calculated pressures are
returned as mathematical EOS values; `mechanically_stable` is separate
from successful numerical evaluation.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    ctx = _context(T, xx, p)
    eta = rho * ctx.volume
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    s = _at_eta(ctx, T, eta)
    ok = all(isfinite, (s.P, s.Z, s.a, s.dpdrho))
    return (P_Pa=s.P, Z=s.Z, Ares_J_mol=R * T * s.a,
            converged=ok, eta=eta, dP_drho=s.dpdrho,
            mechanically_stable=s.dpdrho > 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Among mechanically stable
density roots, these select lowest density, highest density, or lowest
homogeneous molar Gibbs energy, respectively.

`Sres_J_mol_K` is the fixed-temperature-and-density entropy departure used
by the supplied public reference. `Sres_TP_J_mol_K` additionally provides
the fixed-temperature-and-pressure entropy departure of paper Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xx))
    phase_name = String(phase)
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    land = _landscape(T, xx, p)
    roots = _roots(land, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root found")
    selected = if phase_name == "vapor"
        roots[1]
    elseif phase_name == "liquid"
        roots[end]
    else
        energies = [s.a + s.Z - 1.0 - log(s.Z) for s in roots]
        roots[argmin(energies)]
    end
    rho = selected.rho
    s = _thermo(T, rho, xx, p)
    ct = _context(Jet(T, 1.0, 0.0), xx, p)
    aT = _alpha(ct, rho * ct.volume).d
    ares = R * T * s.a
    hres = R * T * (-T * aT + s.Z - 1.0)
    sres_density = R * (-s.a - T * aT)
    sres_pressure = sres_density + R * log(s.Z)
    gres = R * T * (s.a + s.Z - 1.0 - log(s.Z))
    lnphi = s.mu .- log(s.Z)
    tolerance = max(1.0e-8 * P, 2.0e-11 * rho * R * T)
    ok = abs(s.P - P) <= tolerance &&
         all(isfinite, (ares, hres, sres_density, sres_pressure, gres)) &&
         all(isfinite, lnphi)
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* mass) / 1000.0,
            Z=s.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres_density, Sres_TP_J_mol_K=sres_pressure,
            Gres_J_mol=gres, lnphi=lnphi, converged=ok,
            P_calculated_Pa=s.P, eta=s.eta, dP_drho=s.dpdrho,
            density_root_count=length(roots), phase=phase_name,
            message=ok ? "converged" : "state failed numerical residual checks")
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Saturation at a fixed composition, used only for a pure component or a
# binary endpoint. Equality of chemical potential is evaluated without
# subtracting log(Z) terms that become singular as P approaches zero.
function _saturation(T, x, p::Model)
    land = _landscape(T, x, p)
    length(land.bounds) >= 4 || return nothing
    extremal_pressures = [_at_eta(land.ctx, T, e).P
                          for e in land.bounds[2:end-1]]
    upper = maximum(extremal_pressures)
    lower = max(0.0, minimum(extremal_pressures))
    isfinite(upper) && upper > lower && upper > 0.0 || return nothing
    plo = max(upper * 1.0e-14, lower + (upper - lower) * 1.0e-10)
    phi = upper - (upper - lower) * 1.0e-10
    phi > plo || return nothing

    function gap(logP)
        rr = _roots(land, exp(logP))
        length(rr) >= 2 || return NaN
        v, l = rr[1], rr[end]
        return l.a - v.a + l.Z - v.Z + log(l.rho) - log(v.rho)
    end

    oldlog = NaN
    oldgap = NaN
    for lp in range(log(plo), log(phi), length=180)
        g = gap(lp)
        isfinite(g) || continue
        if g == 0.0 || (isfinite(oldgap) && signbit(g) != signbit(oldgap))
            rootlog = g == 0.0 ? lp :
                      _bisect(gap, oldlog, lp; rtol=1.0e-13, atol=1.0e-13)
            pressure = exp(rootlog)
            rr = _roots(land, pressure)
            length(rr) >= 2 || return nothing
            v, l = rr[1], rr[end]
            l.rho > v.rho * 1.0005 || return nothing
            abs(gap(rootlog)) < 1.0e-7 || return nothing
            return (P_Pa=pressure, y_vapor=copy(x),
                    rho_liquid_mol_m3=l.rho, rho_vapor_mol_m3=v.rho,
                    converged=true, residual_norm=abs(gap(rootlog)),
                    message="pure-component saturation converged")
        end
        oldlog = lp
        oldgap = g
    end
    return nothing
end

function _binary_y(t)
    if t >= 0.0
        e = exp(-t)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(t)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Three coexistence equations in log(eta_L), log(eta_V), log(y1/y2).
# Density-based chemical potentials allow iterations through negative
# pressure without ever taking log of a negative compressibility factor.
function _bubble_eval(q, T, x, p::Model, liquid_context)
    all(isfinite, q) || return nothing
    -600.0 < q[1] < log(ETA_MAX) || return nothing
    -600.0 < q[2] < log(ETA_MAX) || return nothing
    abs(q[3]) < 700.0 || return nothing
    try
        y = _binary_y(q[3])
        all(v -> v > 0.0, y) || return nothing
        cv = _context(T, y, p)
        rhoL = exp(q[1]) / liquid_context.volume
        rhoV = exp(q[2]) / cv.volume
        rhoL > 1.0005 * rhoV || return nothing
        l = _thermo(T, rhoL, x, p)
        v = _thermo(T, rhoV, y, p)
        density_scale = sqrt(rhoL) * sqrt(rhoV)
        F = [(rhoL * l.Z - rhoV * v.Z) / density_scale,
             log(rhoL) + log(x[1]) + l.mu[1] -
             log(rhoV) - log(y[1]) - v.mu[1],
             log(rhoL) + log(x[2]) + l.mu[2] -
             log(rhoV) - log(y[2]) - v.mu[2]]
        all(isfinite, F) || return nothing
        return (F=F, l=l, v=v, y=y)
    catch err
        if err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_newton(seed, T, x, p::Model, cl)
    q = copy(seed)
    current = _bubble_eval(q, T, x, p, cl)
    current === nothing && return nothing
    for iteration in 1:90
        F = current.F
        if maximum(abs.(F)) < 2.0e-9
            return (state=current, iterations=iteration)
        end
        jac = zeros(3, 3)
        for k in 1:3
            h = 1.0e-5
            qp = copy(q)
            qm = copy(q)
            qp[k] += h
            qm[k] -= h
            ep = _bubble_eval(qp, T, x, p, cl)
            em = _bubble_eval(qm, T, x, p, cl)
            if ep !== nothing && em !== nothing
                jac[:, k] .= (ep.F .- em.F) ./ (2.0 * h)
            elseif ep !== nothing
                jac[:, k] .= (ep.F .- F) ./ h
            elseif em !== nothing
                jac[:, k] .= (F .- em.F) ./ h
            else
                return nothing
            end
        end
        step = try
            -(jac \ F)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        largest > 2.5 && (step .*= 2.5 / largest)
        oldmerit = sum(abs2, F)
        accepted = false
        damping = 1.0
        for line_iteration in 1:20
            nextq = q .+ damping .* step
            candidate = _bubble_eval(nextq, T, x, p, cl)
            if candidate !== nothing &&
               sum(abs2, candidate.F) < oldmerit * (1.0 - 1.0e-4 * damping)
                q = nextq
                current = candidate
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(candidate, T, x, p::Model, liquid_land)
    candidate === nothing && return nothing
    s = candidate.state
    l, v = s.l, s.v
    l.P > 0.0 && v.P > 0.0 && l.dpdrho > 0.0 && v.dpdrho > 0.0 ||
        return nothing
    pressure = (l.P + v.P) / 2.0
    abs(l.P - v.P) <= 3.0e-7 * pressure ||
        return nothing
    maximum(abs.(s.F[2:3])) < 1.0e-7 || return nothing
    l.rho > 1.0005 * v.rho || return nothing

    # Reject internal metastable roots and the equal-density trivial solution.
    rl = _roots(liquid_land, pressure)
    rv = _roots(_landscape(T, s.y, p; resolution=700), pressure)
    isempty(rl) && return nothing
    isempty(rv) && return nothing
    abs(rl[end].rho / l.rho - 1.0) < 3.0e-5 || return nothing
    abs(rv[1].rho / v.rho - 1.0) < 3.0e-5 || return nothing

    return (P_Pa=pressure, y_vapor=s.y ./ sum(s.y),
            rho_liquid_mol_m3=l.rho, rho_vapor_mol_m3=v.rho,
            converged=true, residual_norm=maximum(abs.(s.F)),
            iterations=candidate.iterations,
            message="binary vapor-liquid coexistence converged")
end

function _push_seed!(seeds, etaL, etaV, y)
    if isfinite(etaL) && isfinite(etaV) &&
       0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX &&
       all(v -> isfinite(v) && v > 0.0, y)
        push!(seeds, [log(etaL), log(etaV), log(y[1]) - log(y[2])])
    end
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble calculation with prescribed liquid composition.
Solves pressure equality and both component fugacity equalities. Exact
composition endpoints use a pure saturation calculation. Failure to find
separated, mechanically stable vapor and liquid branches returns
`converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        saturation = _saturation(T, x, p)
        return saturation === nothing ?
               _bubble_failure("no separated pure-component saturation branches found") :
               saturation
    end

    land = _landscape(T, x, p)
    cl = land.ctx
    seeds = Vector{Vector{Float64}}()
    pressure_scale = R * T / cl.volume

    # Liquid chemical potentials predict dilute-vapor partial densities.
    # These are numerical seeds only; all final states satisfy the full EOS.
    for fraction in (1.0e-8, 1.0e-5, 0.001, 0.01, 0.05, 0.2)
        rr = _roots(land, pressure_scale * fraction)
        isempty(rr) && continue
        liquid = rr[end]
        liquid.eta > 0.025 || continue
        l = _thermo(T, liquid.rho, x, p)
        logs = log.(x) .+ l.mu
        biggest = maximum(logs)
        weights = exp.(logs .- biggest)
        y = weights ./ sum(weights)
        logsum = biggest + log(sum(weights))
        cv = _context(T, y, p)
        logrhoV = log(liquid.rho) + logsum
        etaV = exp(clamp(logrhoV + log(cv.volume), -500.0, log(0.18)))
        # Maintain the required vapor/liquid density ordering in a seed.
        etaV = min(etaV, 0.7 * liquid.rho * cv.volume)
        _push_seed!(seeds, liquid.eta, etaV, y)
        _push_seed!(seeds, liquid.eta, max(1.0e-10, etaV * 0.25), y)
    end

    # Try the informed seeds first.
    for seed in seeds
        candidate = _bubble_newton(seed, T, x, p, cl)
        result = _verify_bubble(candidate, T, x, p, land)
        result !== nothing && return result
    end

    # Deterministic, component-order-neutral multistarts for difficult
    # asymmetric mixtures. These values do not identify compounds or cases.
    empty!(seeds)
    ystarts = unique([x[1], 0.01, 0.1, 0.5, 0.9, 0.99])
    for etaL in (0.30, 0.46, 0.16), etaV in (0.003, 0.04, 0.10), y1 in ystarts
        _push_seed!(seeds, etaL, etaV, [y1, 1.0 - y1])
    end
    for seed in seeds
        candidate = _bubble_newton(seed, T, x, p, cl)
        result = _verify_bubble(candidate, T, x, p, land)
        result !== nothing && return result
    end

    return _bubble_failure(
        "no separated vapor-liquid bubble solution passed convergence and branch checks")
end

end # module