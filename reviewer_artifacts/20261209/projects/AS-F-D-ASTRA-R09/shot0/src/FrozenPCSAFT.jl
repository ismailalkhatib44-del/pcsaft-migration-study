module FrozenPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH = ETA_MAX * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Tuple indices correspond to i = 0:6.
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

# Four first derivatives: T, molar density, x1, x2.
# h stores only the second derivative with respect to molar density.
# Composition directions are independent, without renormalization.
struct Jet
    v::Float64
    g::NTuple{4,Float64}
    h::Float64
end

_jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)
_seed(v::Float64, k::Int) =
    Jet(v, ntuple(i -> i == k ? 1.0 : 0.0, 4), 0.0)

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4), a.h + b.h)
Base.:+(a::Jet, b::Real) = a + _jet(b)
Base.:+(a::Real, b::Jet) = _jet(a) + b

Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.g[i], 4), -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - _jet(b)
Base.:-(a::Real, b::Jet) = _jet(a) - b

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4),
    a.h * b.v + 2.0 * a.g[2] * b.g[2] + a.v * b.h,
)
Base.:*(a::Jet, b::Real) = a * _jet(b)
Base.:*(a::Real, b::Jet) = _jet(a) * b

function _unary(a::Jet, v::Float64, first::Float64, second::Float64)
    return Jet(
        v,
        ntuple(i -> first * a.g[i], 4),
        first * a.h + second * a.g[2]^2,
    )
end

function Base.inv(a::Jet)
    v = inv(a.v)
    return _unary(a, v, -v^2, 2.0 * v^3)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = _jet(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return _jet(1.0)
    n == 1 && return a
    return _unary(
        a, a.v^n,
        Float64(n) * a.v^(n - 1),
        Float64(n) * Float64(n - 1) * a.v^(n - 2),
    )
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return _unary(a, v, v, v)
end

function Base.log(a::Jet)
    f = inv(a.v)
    return _unary(a, log(a.v), f, -f^2)
end

function Base.log1p(a::Jet)
    f = inv(1.0 + a.v)
    return _unary(a, log1p(a.v), f, -f^2)
end

_finite(a::Jet) = isfinite(a.v) && all(isfinite, a.g) && isfinite(a.h)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, label::String)
    v isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function _positive(value, label::String)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _composition(x, n::Int)
    xx = _vector(x, "composition")
    length(xx) == n ||
        throw(ArgumentError("composition length must match the component count"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    # Remove only small normalization roundoff at the public interface.
    return xx ./ total
end

function _prepare(x, m, sigma_A, epsilon_K, kij)
    mm = _vector(m, "m")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component parameter vectors must have equal length"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("segment counts must be positive"))
    all(t -> t > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0.0, ee) ||
        throw(ArgumentError("energy parameters must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
            value = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return _composition(x, n), Parameters(mm, ss, ee, kk)
end

function _masses(masses, n::Int)
    result = _vector(masses, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar mass vector must match the component count"))
    all(t -> t > 0.0, result) ||
        throw(ArgumentError("molar masses must be positive"))
    return result
end

# eta = molar_density * packing_scale, with diameter in angstrom.
function _packing_scale(T::Float64, x::Vector{Float64}, p::Parameters)
    moment = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        moment += x[i] * p.m[i] * d^3
    end
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * moment
end

# Reduced residual Helmholtz energy, a = Ares/(R*T), and its derivatives.
# A.6 is rearranged into density-independent moment ratios and eta;
# this eliminates its apparent divisions by zero at zero density.
function _core(T::Float64, rho::Float64, x::Vector{Float64}, p::Parameters)
    n = length(x)
    temperature = _seed(T, 1)
    density = _seed(rho, 2)
    fractions = [_seed(x[i], i + 2) for i in 1:n]
    diameters = [
        p.sigma[i] *
        (1.0 - 0.12 * exp((-3.0 * p.epsilon[i]) / temperature))
        for i in 1:n
    ]

    moments = Vector{Jet}(undef, 4)
    for order in 0:3
        value = _jet(0.0)
        for i in 1:n
            value += fractions[i] * p.m[i] * diameters[i]^order
        end
        moments[order + 1] = value
    end

    number_density = NUMBER_DENSITY_FACTOR * density
    zeta2 = (pi / 6.0) * number_density * moments[3]
    eta = (pi / 6.0) * number_density * moments[4]
    isfinite(eta.v) && 0.0 <= eta.v < 1.0 || return nothing

    u = 1.0 - eta
    mbar = moments[1]
    ratio12 = moments[2] * moments[3] / (moments[1] * moments[4])
    ratio222 = moments[3]^3 / (moments[1] * moments[4]^2)
    ahs = 3.0 * eta * ratio12 / u +
          eta * ratio222 / u^2 +
          (ratio222 - 1.0) * log1p(-eta)

    ahc = mbar * ahs
    for i in 1:n
        contact_length = 0.5 * diameters[i]
        gminus1 = eta / u +
                  3.0 * contact_length * zeta2 / u^2 +
                  2.0 * contact_length^2 * zeta2^2 / u^3
        ahc -= fractions[i] * (p.m[i] - 1.0) * log1p(gminus1)
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    integral1 = A0[7] + chain1 * A1[7] + chain2 * A2[7]
    integral2 = B0[7] + chain1 * B1[7] + chain2 * B2[7]
    for j in 6:-1:1
        integral1 = integral1 * eta + A0[j] + chain1 * A1[j] + chain2 * A2[j]
        integral2 = integral2 * eta + B0[j] + chain1 * B1[j] + chain2 * B2[j]
    end

    correction = inv(
        1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )

    dispersion1 = _jet(0.0)
    dispersion2 = _jet(0.0)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        epsilonij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                    (1.0 - p.kij[i, j])
        energy = epsilonij / temperature
        weight = fractions[i] * fractions[j] *
                 p.m[i] * p.m[j] * sigmaij^3
        dispersion1 += weight * energy
        dispersion2 += weight * energy^2
    end

    adisp = -pi * number_density *
            (2.0 * integral1 * dispersion1 +
             mbar * correction * integral2 * dispersion2)
    a = ahc + adisp
    _finite(a) || return nothing

    zres = rho * a.g[2]
    Z = 1.0 + zres
    pressure = rho * R * T * Z
    slope = R * T * (1.0 + 2.0 * rho * a.g[2] + rho^2 * a.h)
    ax = [a.g[i + 2] for i in 1:n]
    mean_ax = dot(x, ax)
    mu = [a.v + zres + ax[i] - mean_ax for i in 1:n]

    all(isfinite, (Z, pressure, slope)) && all(isfinite, mu) || return nothing
    return (
        a=a.v, aT=a.g[1], arho=a.g[2], arr=a.h,
        ax=ax, mu=mu, zres=zres, Z=Z, P=pressure,
        dPdrho=slope, eta=eta.v,
    )
end

function _pressure_failure(message::String)
    return (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
        converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Density may be zero.
Returns pressure in Pa, total Z, residual molar Helmholtz energy in J/mol,
and a convergence flag. Mechanically unstable states can have negative pressure.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    xx, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    scale = _packing_scale(T, xx, p)
    isfinite(scale) && scale > 0.0 ||
        return _pressure_failure("packing scale is outside floating-point range")
    rho * scale < ETA_MAX ||
        throw(DomainError(rho, "packing fraction must be below pi/(3*sqrt(2))"))
    q = _core(T, rho, xx, p)
    q === nothing && return _pressure_failure("nonfinite EOS evaluation")
    energy = R * T * q.a
    isfinite(energy) || return _pressure_failure("nonfinite Helmholtz energy")
    return (
        P_Pa=q.P, Z=q.Z, Ares_J_mol=energy,
        converged=true, message="fixed-density EOS evaluation",
    )
end

_at_eta(T, eta, x, p, scale) = _core(T, eta / scale, x, p)
_opposite(a::Float64, b::Float64) =
    (a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0)

# The density-dependent term accounts for pressure cancellation in dense liquids.
_pressure_tolerance(P, T, rho) =
    max(5.0e-11 * P, 128.0 * eps(Float64) * R * T * rho, floatmin(Float64))

function _slope_extreme(T, x, p, scale, left, right, kind)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a, b = left, right
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    value(eta) = begin
        q = _at_eta(T, eta, x, p, scale)
        q === nothing ? Inf : kind * q.dPdrho
    end
    fc, fd = value(c), value(d)
    for iteration in 1:44
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = value(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = value(d)
        end
    end
    return 0.5 * (a + b)
end

function _slope_zero(T, x, p, scale, left, right, fleft)
    a, b, fa = left, right, fleft
    for iteration in 1:75
        mid = 0.5 * (a + b)
        q = _at_eta(T, mid, x, p, scale)
        q === nothing && return nothing
        fm = q.dPdrho
        fm == 0.0 && return mid
        if _opposite(fa, fm)
            b = mid
        else
            a, fa = mid, fm
        end
        b - a <= 8.0 * eps(Float64) * max(abs(a), abs(b), 1.0e-300) &&
            return 0.5 * (a + b)
    end
    return 0.5 * (a + b)
end

function _isotherm_nodes(T, P, x, p, scale)
    ideal_eta = P * scale / (R * T)
    low = max(1.0e-300, min(1.0e-12, ideal_eta * 1.0e-6))
    nodes = collect(range(0.0, ETA_SEARCH; length=201))
    append!(nodes, exp.(range(log(low), log(ETA_SEARCH); length=97)))
    for factor in (0.01, 0.1, 0.5, 1.0, 2.0, 10.0)
        push!(nodes, clamp(ideal_eta * factor, 0.0, ETA_SEARCH))
    end
    sort!(unique!(nodes))
    values = [_at_eta(T, eta, x, p, scale) for eta in nodes]

    # Refine local extrema of the slope to resolve narrow near-critical loops.
    extras = Float64[]
    for i in 2:(length(nodes) - 1)
        ql, qm, qr = values[i - 1], values[i], values[i + 1]
        if ql === nothing || qm === nothing || qr === nothing
            continue
        end
        dl, dm, dr = ql.dPdrho, qm.dPdrho, qr.dPdrho
        variation = max(abs(dl - dm), abs(dr - dm))
        if variation > 1.0e-8 * R * T
            if dm < dl && dm < dr
                push!(extras, _slope_extreme(
                    T, x, p, scale, nodes[i - 1], nodes[i + 1], 1.0))
            elseif dm > dl && dm > dr
                push!(extras, _slope_extreme(
                    T, x, p, scale, nodes[i - 1], nodes[i + 1], -1.0))
            end
        end
    end
    append!(nodes, extras)
    sort!(unique!(nodes))
    values = [_at_eta(T, eta, x, p, scale) for eta in nodes]
    turns = Float64[]
    for i in 1:(length(nodes) - 1)
        qa, qb = values[i], values[i + 1]
        if qa === nothing || qb === nothing
            continue
        end
        if _opposite(qa.dPdrho, qb.dPdrho)
            point = _slope_zero(
                T, x, p, scale, nodes[i], nodes[i + 1], qa.dPdrho)
            point === nothing || push!(turns, point)
        end
    end
    append!(nodes, turns)
    sort!(unique!(nodes))
    return nodes
end

function _pressure_root(T, P, x, p, scale, left, right, fleft)
    a, b, fa = left, right, fleft
    eta = 0.5 * (a + b)
    for iteration in 1:110
        q = _at_eta(T, eta, x, p, scale)
        q === nothing && return nothing
        f = q.P - P
        if abs(f) <= _pressure_tolerance(P, T, eta / scale)
            return (eta=eta, q=q)
        end
        if _opposite(fa, f)
            b = eta
        else
            a, fa = eta, f
        end
        width = b - a
        width <= 4.0 * eps(Float64) * max(abs(a), abs(b), 1.0e-300) &&
            return nothing
        proposed = eta - f * scale / q.dPdrho
        if isfinite(proposed) && a + 0.05 * width < proposed < b - 0.05 * width
            eta = proposed
        else
            eta = 0.5 * (a + b)
        end
    end
    return nothing
end

function _add_root!(roots, eta, q, T, P, scale)
    rho = eta / scale
    rho > 0.0 && q.Z > 0.0 || return
    q.dPdrho >= -1.0e-8 * R * T || return
    abs(q.P - P) <= _pressure_tolerance(P, T, rho) || return
    for root in roots
        abs(rho - root.rho) <=
            5.0e-8 * max(abs(rho), abs(root.rho), floatmin(Float64)) && return
    end
    push!(roots, (rho=rho, eta=eta, q=q))
    return
end

function _density_roots(T::Float64, P::Float64, x::Vector{Float64}, p::Parameters)
    roots = NamedTuple[]
    scale = _packing_scale(T, x, p)
    isfinite(scale) && scale > 0.0 || return roots
    nodes = _isotherm_nodes(T, P, x, p, scale)
    values = [_at_eta(T, eta, x, p, scale) for eta in nodes]
    for i in eachindex(nodes)
        q = values[i]
        q === nothing && continue
        _add_root!(roots, nodes[i], q, T, P, scale)
    end
    for i in 1:(length(nodes) - 1)
        qa, qb = values[i], values[i + 1]
        if qa === nothing || qb === nothing
            continue
        end
        fa, fb = qa.P - P, qb.P - P
        if _opposite(fa, fb)
            root = _pressure_root(
                T, P, x, p, scale, nodes[i], nodes[i + 1], fa)
            root === nothing ||
                _add_root!(roots, root.eta, root.q, T, P, scale)
        end
    end
    sort!(roots; by=root -> root.rho)
    return roots
end

function _state_failure(n::Int, message::String)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, lnphi=fill(NaN, n),
        converged=false, number_of_roots=0, message=message,
    )
end

function _state_result(T, root, x, masses, count)
    q = root.q
    logZ = log1p(q.zres)
    A = R * T * q.a
    H = R * T * (-T * q.aT + q.zres)
    S = R * (-q.a - T * q.aT)
    STP = S + R * logZ
    lnphi = q.mu .- logZ
    mass_density = root.rho * dot(x, masses) * 1.0e-3
    if !all(isfinite, (A, H, S, STP, mass_density)) || !all(isfinite, lnphi)
        return _state_failure(length(x), "nonfinite residual-property result")
    end
    return (
        rho_mol_m3=root.rho, rho_mass_kg_m3=mass_density,
        P_Pa=q.P, Z=q.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=S, Sres_TP_J_mol_K=STP, lnphi=lnphi,
        converged=true, number_of_roots=count,
        message="mechanically stable homogeneous density root",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous density root and residual properties.
phase is "vapor", "liquid", or "stable". Stable compares homogeneous roots
at the supplied composition; it is not a compositional stability flash.

Sres_J_mol_K is the fixed-density residual entropy used by the supplied
public reference. Sres_TP_J_mol_K is its fixed-pressure counterpart.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    roots = _density_roots(T, P, xx, p)
    isempty(roots) && return _state_failure(
        length(xx), "no mechanically stable density root with pressure closure")
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        argmin([root.q.a + root.q.zres - log1p(root.q.zres) for root in roots])
    end
    return _state_result(T, roots[index], xx, masses, length(roots))
end

# Stable two-component logistic transformation, retaining the trace component.
function _split_logit(value::Float64)
    if value >= 0.0
        small = exp(-value)
        return [1.0 / (1.0 + small), small / (1.0 + small)]
    else
        small = exp(value)
        return [small / (1.0 + small), 1.0 / (1.0 + small)]
    end
end

# Coexistence variables are log(eta_L), log(eta_V), and, for interior
# binary compositions, log(y1/y2). Chemical potentials can be evaluated
# at negative intermediate pressures without taking log(Z).
function _coexistence(z, T, x, p, active, pressure_scale)
    all(isfinite, z) || return nothing
    if z[1] >= log(ETA_SEARCH) || z[2] >= log(ETA_SEARCH) ||
       z[1] < -700.0 || z[2] < -700.0
        return nothing
    end
    binary = length(active) == 2
    binary && abs(z[3]) > 700.0 && return nothing
    y = binary ? _split_logit(z[3]) : copy(x)
    etaL, etaV = exp(z[1]), exp(z[2])
    scaleL = _packing_scale(T, x, p)
    scaleV = _packing_scale(T, y, p)
    isfinite(scaleL) && isfinite(scaleV) && scaleL > 0.0 && scaleV > 0.0 ||
        return nothing
    rhoL, rhoV = etaL / scaleL, etaV / scaleV
    all(isfinite, (rhoL, rhoV)) && rhoV > 0.0 ||
        return nothing
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    qL = _core(T, rhoL, x, p)
    qV = _core(T, rhoV, y, p)
    (qL === nothing || qV === nothing) && return nothing
    f = zeros(length(active) + 1)
    f[1] = (qL.P - qV.P) / pressure_scale
    log_density_ratio = log(rhoL) - log(rhoV)
    for (j, k) in enumerate(active)
        f[j + 1] = qL.mu[k] - qV.mu[k] +
                   log(x[k]) - log(y[k]) + log_density_ratio
    end
    all(isfinite, f) || return nothing
    return (
        f=f, L=qL, V=qV, rhoL=rhoL, rhoV=rhoV,
        y=y, etaL=etaL, etaV=etaV,
    )
end

function _coexistence_good(q, T)
    min(q.L.P, q.V.P) > 0.0 || return false
    min(q.L.dPdrho, q.V.dPdrho) > 1.0e-10 * R * T || return false
    q.rhoL > q.rhoV * (1.0 + 1.0e-5) || return false
    pressure_error = abs(q.L.P - q.V.P) / max(q.L.P, q.V.P)
    chemical_error = maximum(abs, q.f[2:end])
    return pressure_error <= 2.0e-8 && chemical_error <= 2.0e-8
end

function _solve_coexistence(initial, T, x, p, active, pressure_scale)
    z = copy(initial)
    current = _coexistence(z, T, x, p, active, pressure_scale)
    current === nothing && return nothing
    dimension = length(z)

    for iteration in 1:100
        _coexistence_good(current, T) &&
            return merge(current, (iterations=iteration,))
        jacobian = zeros(dimension, dimension)
        for j in 1:dimension
            h = 1.0e-5
            plus, minus = copy(z), copy(z)
            plus[j] += h
            minus[j] -= h
            qp = _coexistence(plus, T, x, p, active, pressure_scale)
            qm = _coexistence(minus, T, x, p, active, pressure_scale)
            if qp !== nothing && qm !== nothing
                jacobian[:, j] = (qp.f - qm.f) / (2.0 * h)
            elseif qp !== nothing
                jacobian[:, j] = (qp.f - current.f) / h
            elseif qm !== nothing
                jacobian[:, j] = (current.f - qm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, jacobian) || return nothing
        merit = dot(current.f, current.f)
        accepted = false
        next_z = z
        next_state = current

        for regularization in (0.0, 1.0e-10, 1.0e-7, 1.0e-4, 1.0e-1)
            step = try
                if regularization == 0.0
                    -(jacobian \ current.f)
                else
                    lhs = transpose(jacobian) * jacobian
                    for j in 1:dimension
                        lhs[j, j] += regularization
                    end
                    -(lhs \ (transpose(jacobian) * current.f))
                end
            catch
                fill(NaN, dimension)
            end
            all(isfinite, step) || continue
            largest = maximum(abs, step)
            largest > 2.5 && (step *= 2.5 / largest)
            alpha = 1.0
            for backtrack in 0:20
                trial_z = z + alpha * step
                trial = _coexistence(trial_z, T, x, p, active, pressure_scale)
                if trial !== nothing
                    trial_merit = dot(trial.f, trial.f)
                    if trial_merit < merit * (1.0 - 1.0e-4 * alpha) ||
                       _coexistence_good(trial, T)
                        next_z, next_state = trial_z, trial
                        accepted = true
                        break
                    end
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
        z, current = next_z, next_state
    end
    return _coexistence_good(current, T) ?
           merge(current, (iterations=100,)) : nothing
end

function _bubble_failure(n::Int, message::String)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, fugacity_log_residual=Inf,
        pressure_relative_residual=Inf, iterations=0, message=message,
    )
end

# Verify a candidate against independently enumerated homogeneous roots,
# and replace its densities with the refined pressure roots.
function _certify_bubble(candidate, T, x, p, active)
    P = 0.5 * candidate.L.P + 0.5 * candidate.V.P
    isfinite(P) && P > 0.0 || return nothing
    y = candidate.y ./ sum(candidate.y)
    liquid_roots = _density_roots(T, P, x, p)
    vapor_roots = _density_roots(T, P, y, p)
    (isempty(liquid_roots) || isempty(vapor_roots)) && return nothing
    liquid = last(liquid_roots)
    vapor = first(vapor_roots)
    abs(log(liquid.rho) - log(candidate.rhoL)) <= 5.0e-5 || return nothing
    abs(log(vapor.rho) - log(candidate.rhoV)) <= 5.0e-5 || return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
    min(liquid.q.dPdrho, vapor.q.dPdrho) > 0.0 || return nothing

    logphiL = liquid.q.mu .- log1p(liquid.q.zres)
    logphiV = vapor.q.mu .- log1p(vapor.q.zres)
    fugacity_error = maximum(
        abs(log(x[k]) + logphiL[k] - log(y[k]) - logphiV[k])
        for k in active
    )
    pressure_error = max(abs(liquid.q.P - P), abs(vapor.q.P - P)) / P
    fugacity_error <= 2.0e-7 && pressure_error <= 2.0e-8 || return nothing
    return (
        P_Pa=P, y_vapor=y,
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=true,
        fugacity_log_residual=fugacity_error,
        pressure_relative_residual=pressure_error,
        iterations=candidate.iterations,
        message="distinct liquid and vapor roots satisfy phase equilibrium",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point. Pure-composition endpoints and
one-component saturation are also accepted. Failure to find distinct stable
coexisting phases returns converged=false and NaN required outputs.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
    T = _positive(T_K, "temperature")
    x, p = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _masses(molar_mass_g_mol, n)
    active = findall(t -> t > 0.0, x)
    scaleL = _packing_scale(T, x, p)
    isfinite(scaleL) && scaleL > 0.0 ||
        return _bubble_failure(n, "packing scale is outside floating-point range")

    # Parameter-only volatility estimates provide initial guesses, not EOS data.
    # All accepted results are subsequently verified by PC-SAFT equilibrium.
    log_estimates = [
        clamp(
            log(R * T) - log(NUMBER_DENSITY_FACTOR * p.sigma[i]^3) -
            3.5 * p.m[i] * p.epsilon[i] / T,
            -650.0, 650.0,
        ) for i in 1:n
    ]
    weights = [
        x[i] > 0.0 ? log(x[i]) + log_estimates[i] : -Inf
        for i in 1:n
    ]
    top = maximum(weights)
    isfinite(top) || return _bubble_failure(n, "could not form finite initial guesses")
    log_guess = top + log(sum(exp(w - top) for w in weights))
    pressure_guess = exp(clamp(log_guess, -600.0, 600.0))

    logits = if length(active) == 2
        first_guess = clamp(weights[1] - weights[2], -650.0, 650.0)
        unique([
            first_guess,
            clamp(log(x[1]) - log(x[2]), -650.0, 650.0),
            clamp(first_guess + 2.0, -650.0, 650.0),
            clamp(first_guess - 2.0, -650.0, 650.0),
            log(9.0), -log(9.0), 0.0,
        ])
    else
        [0.0]
    end

    liquid_seeds = Float64[]
    initial_roots = _density_roots(T, pressure_guess, x, p)
    if !isempty(initial_roots) && last(initial_roots).eta > 0.12
        push!(liquid_seeds, last(initial_roots).eta)
    end
    append!(liquid_seeds, [0.45, 0.55, 0.30, 0.65, 0.18])
    unique!(liquid_seeds)

    for logit in logits
        y0 = length(active) == 2 ? _split_logit(logit) : copy(x)
        scaleV = _packing_scale(T, y0, p)
        isfinite(scaleV) && scaleV > 0.0 || continue
        for factor in (1.0, 0.1, 10.0, 0.01, 100.0)
            vapor_estimate = pressure_guess * factor / (R * T) * scaleV
            for etaL in liquid_seeds
                etaV = clamp(vapor_estimate, 1.0e-280, 0.16)
                etaV = min(etaV, 0.45 * etaL * scaleV / scaleL)
                isfinite(etaV) && etaV > 0.0 || continue
                initial = length(active) == 2 ?
                          [log(etaL), log(etaV), logit] :
                          [log(etaL), log(etaV)]
                pressure_scale = max(R * T * etaV / scaleV, 1.0)
                isfinite(pressure_scale) || continue
                candidate = _solve_coexistence(
                    initial, T, x, p, active, pressure_scale)
                candidate === nothing && continue
                result = _certify_bubble(candidate, T, x, p, active)
                result === nothing || return result
            end
        end
    end
    return _bubble_failure(
        n,
        "no distinct stable vapor-liquid solution passed equilibrium and branch checks",
    )
end

end