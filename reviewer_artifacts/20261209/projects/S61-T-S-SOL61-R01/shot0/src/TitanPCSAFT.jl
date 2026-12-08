module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

# Non-associating PC-SAFT, Gross and Sadowski (2001), Appendix A.
# Scientific antecedent: Daniel Cordier's PC-SAFT-Titan implementation.
# No compound database, external implementation, or fitted reference-state table
# is used by the calculation routines.

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM_M = 1.0e-10
const NUMBER_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

# A scalar second-order forward differentiation number. d and h are actual
# first and second derivatives, not Taylor coefficients. This keeps pressure,
# caloric properties, and chemical potentials tied to one Helmholtz function.
struct Jet <: Number
    v::Float64
    d::Float64
    h::Float64
end
Jet(v::Real, d::Real, h::Real) = Jet(Float64(v), Float64(d), Float64(h))
Base.zero(::Type{Jet}) = Jet(0.0, 0.0, 0.0)
Base.one(::Type{Jet}) = Jet(1.0, 0.0, 0.0)
Base.zero(::Jet) = zero(Jet)
Base.one(::Jet) = one(Jet)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.h + b.h)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.h)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.h)
Base.:-(a::Real, b::Jet) = a + (-b)
Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.h * b.v + 2.0 * a.d * b.d + a.v * b.h,
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.h * b)
Base.:*(a::Real, b::Jet) = b * a
Base.inv(a::Jet) = Jet(
    inv(a.v),
    -a.d / a.v^2,
    2.0 * a.d^2 / a.v^3 - a.h / a.v^2,
)
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)
function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(Jet)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    Jet(a.v^n, n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.h +
        n * (n - 1) * a.v^(n - 2) * a.d^2)
end
function Base.exp(a::Jet)
    v = exp(a.v)
    Jet(v, v * a.d, v * (a.h + a.d^2))
end
Base.log(a::Jet) = Jet(log(a.v), a.d / a.v, a.h / a.v - (a.d / a.v)^2)
function Base.log1p(a::Jet)
    u = 1.0 + a.v
    Jet(log1p(a.v), a.d / u, a.h / u - (a.d / u)^2)
end

_value(a::Real) = Float64(a)
_value(a::Jet) = a.v

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    z
end

function _vector(v, name, n)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(v) == n || throw(ArgumentError("$name must have $n entries"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name entries must be real"))
    z = Float64.(collect(v))
    all(isfinite, z) || throw(ArgumentError("$name entries must be finite"))
    z
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "T_K")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    xx = _vector(x, "x", n)
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m", n)
    ss = _vector(sigma, "sigma_A", n)
    ee = _vector(epsilon, "epsilon_K", n)
    all(z -> z > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij entries must be real"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij entries must be finite"))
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

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol", n)
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    mm
end

function _phase(phase)
    p = lowercase(string(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p
end

# Preparation works with Float64 or with a Jet temperature/composition.
# Composition derivatives deliberately do not normalize their internal x.
function _prepare(T, x, p::Parameters)
    n = length(p.m)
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
    f1 = (s0 - 1.0) / s0
    f2 = (s0 - 1.0) * (s0 - 2.0) / s0^2
    aa = [a[1] + f1 * a[2] + f2 * a[3] for a in A_COEFFICIENTS]
    bb = [b[1] + f1 * b[2] + f2 * b[3] for b in B_COEFFICIENTS]
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        energy = sqrt(p.epsilon[i] * p.epsilon[j]) *
                 (1.0 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        e1 = e1 + weight * energy
        e2 = e2 + weight * energy^2
    end
    (T=T, x=x, m=p.m, d=d, s0=s0, s1=s1, s2=s2, s3=s3,
     aa=aa, bb=bb, e1=e1, e2=e2)
end

function _polynomial(coefficients, eta)
    result = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        result = result * eta + coefficients[i]
    end
    result
end

# a = Ares/(RT), rho is mol/m^3; internal segment lengths are angstrom.
function _helmholtz(rho, c)
    number_density = rho * NUMBER_FACTOR
    q = (pi / 6.0) * number_density
    eta = q * c.s3
    ev = _value(eta)
    0.0 <= ev < 1.0 ||
        throw(DomainError(ev, "packing fraction must lie in [0,1)"))
    u = 1.0 - eta
    z2 = q * c.s2

    # Algebraically equivalent to A.6, with density factors cancelled.
    # This expression remains regular at rho = 0.
    ahs = 3.0 * q * c.s1 * c.s2 / (c.s0 * u) +
          q * c.s2^3 / (c.s0 * c.s3 * u^2) +
          (c.s2^3 / (c.s0 * c.s3^2) - 1.0) * log1p(-eta)
    ahc = c.s0 * ahs
    for i in eachindex(c.m)
        # g_ii - 1; log1p avoids cancellation in dilute states.
        gm1 = eta / u + 1.5 * c.d[i] * z2 / u^2 +
              0.5 * c.d[i]^2 * z2^2 / u^3
        ahc = ahc - c.x[i] * (c.m[i] - 1.0) * log1p(gm1)
    end

    C1 = inv(1.0 + c.s0 * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.s0) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    I1 = _polynomial(c.aa, eta)
    I2 = _polynomial(c.bb, eta)
    adisp = -2.0 * pi * number_density * I1 * c.e1 -
            pi * number_density * c.s0 * C1 * I2 * c.e2
    (a=ahc + adisp, ahc=ahc, adisp=adisp, eta=eta)
end

function _pressure_raw(rho::Float64, c)
    h = _helmholtz(Jet(rho, 1.0, 0.0), c)
    a = h.a
    Z = 1.0 + rho * a.d
    P = R * c.T * rho * Z
    dPdrho = R * c.T * (1.0 + 2.0 * rho * a.d + rho^2 * a.h)
    all(isfinite, (P, Z, a.v, dPdrho)) ||
        throw(ConvergenceError("nonfinite EOS value"))
    (rho=rho, P=P, Z=Z, a=a.v, eta=h.eta.v, dPdrho=dPdrho)
end

function _eta_raw(eta, c, coefficient)
    r = _pressure_raw(Float64(eta / coefficient), c)
    (rho=r.rho, P=r.P, Z=r.Z, a=r.a, eta=r.eta,
     dPdrho=r.dPdrho, dPdeta=r.dPdrho / coefficient)
end

# Locate pressure extrema, then solve pressure on increasing intervals.
# This brackets roots and avoids a Newton jump between liquid and vapor.
function _curve(c)
    coefficient = (pi / 6.0) * NUMBER_FACTOR * c.s3
    grid = sort!(unique(vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(0.03), length=81)),
        collect(range(0.0, ETA_MAX, length=513)),
    )))
    turns = Float64[]
    left = grid[1]
    fl = _eta_raw(left, c, coefficient).dPdeta
    for right in grid[2:end]
        fr = _eta_raw(right, c, coefficient).dPdeta
        if fl == 0.0 && left > 0.0
            push!(turns, left)
        elseif signbit(fl) != signbit(fr)
            lo, hi = left, right
            flo = fl
            for iteration in 1:75
                mid = (lo + hi) / 2.0
                fm = _eta_raw(mid, c, coefficient).dPdeta
                if fm == 0.0
                    lo = mid
                    hi = mid
                    break
                elseif signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
                hi - lo <= 2.0e-14 && break
            end
            push!(turns, (lo + hi) / 2.0)
        end
        left, fl = right, fr
    end
    sort!(turns)
    bounds = [0.0]
    for t in turns
        t - bounds[end] > 1.0e-11 && push!(bounds, t)
    end
    push!(bounds, ETA_MAX)
    (context=c, coefficient=coefficient, bounds=bounds)
end

function _refine_root(curve, P, left, right)
    c, coefficient = curve.context, curve.coefficient
    lo, hi = left, right
    pl = _eta_raw(lo, c, coefficient).P
    ph = _eta_raw(hi, c, coefficient).P
    if P == pl
        return _eta_raw(lo, c, coefficient)
    elseif P == ph
        return _eta_raw(hi, c, coefficient)
    end
    eta = lo + (hi - lo) * clamp((P - pl) / (ph - pl), 0.0, 1.0)
    lo < eta < hi || (eta = (lo + hi) / 2.0)
    tolerance = 1.0e-9 * P + 1.0e-7
    best = _eta_raw(eta, c, coefficient)
    for iteration in 1:110
        result = _eta_raw(eta, c, coefficient)
        abs(result.P - P) < abs(best.P - P) && (best = result)
        abs(result.P - P) <= tolerance && return result
        if result.P < P
            lo = eta
        else
            hi = eta
        end
        proposal = eta - (result.P - P) / result.dPdeta
        if !isfinite(proposal) || !(lo < proposal < hi)
            proposal = (lo + hi) / 2.0
        end
        proposal == eta && break
        eta = proposal
    end
    for eta in (lo, hi, (lo + hi) / 2.0)
        result = _eta_raw(eta, c, coefficient)
        abs(result.P - P) < abs(best.P - P) && (best = result)
    end
    abs(best.P - P) <= max(1.0e-5, 1.0e-8 * P) ||
        throw(ConvergenceError("pressure root did not satisfy its residual tolerance"))
    best
end

function _roots(curve, P)
    roots = NamedTuple[]
    b = curve.bounds
    for i in 1:(length(b) - 1)
        lo, hi = b[i], b[i + 1]
        midpoint = _eta_raw((lo + hi) / 2.0, curve.context, curve.coefficient)
        midpoint.dPdeta > 0.0 || continue
        pl = _eta_raw(lo, curve.context, curve.coefficient).P
        ph = _eta_raw(hi, curve.context, curve.coefficient).P
        if pl <= P <= ph
            root = _refine_root(curve, P, lo, hi)
            if root.rho > 0.0 && root.Z > 0.0 && root.dPdrho > 0.0
                if isempty(roots) || abs(root.eta - roots[end].eta) > 1.0e-10
                    push!(roots, root)
                end
            end
        end
    end
    sort!(roots, by=r -> r.rho)
    roots
end

_gibbs_reduced(r) = r.a + (r.Z - 1.0) - log(r.Z)

function _select_root(curve, P, phase)
    roots = _roots(curve, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root below closest packing"))
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    scores = [_gibbs_reduced(r) for r in roots]
    roots[argmin(scores)]
end

function _fugacity(T, rho, x, p, raw)
    derivatives = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xx = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in eachindex(x)]
        derivatives[k] = _helmholtz(rho, _prepare(T, xx, p)).a.d
    end
    correction = sum(x .* derivatives)
    mu = [raw.a + (raw.Z - 1.0) + d - correction for d in derivatives]
    lnphi = mu .- log(raw.Z)
    all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite fugacity coefficient"))
    (lnphi=lnphi, mu=mu)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density is
supported as the vacuum limit. Negative pressure or a negative pressure slope
can be a legitimate homogeneous EOS result; `mechanically_stable` reports the
slope. Densities exceeding the closest-packing limit are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _prepare(T, xx, p)
    eta = (pi / 6.0) * NUMBER_FACTOR * rho * c.s3
    eta <= ETA_MAX ||
        throw(DomainError(eta, "density exceeds closest packing"))
    r = _pressure_raw(rho, c)
    (P_Pa=r.P, Z=r.Z, Ares_J_mol=R * T * r.a,
     eta=r.eta, dP_drho_mol=r.dPdrho,
     mechanically_stable=r.dPdrho > 0.0, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a positive-slope density root. Vapor selects the lowest density, liquid
the highest, and stable the minimum homogeneous residual Gibbs energy.

Sres_J_mol_K uses the fixed-density ideal-gas reference of the supplied public
table. Sres_PT_J_mol_K uses the ideal gas at the same pressure and temperature.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    selected_phase = _phase(phase)
    c = _prepare(T, xx, p)
    root = _select_root(_curve(c), P, selected_phase)
    fugacity = _fugacity(T, root.rho, xx, p, root)

    # A.46: temperature derivative at fixed molecular/molar density and x.
    aT = _helmholtz(root.rho, _prepare(Jet(T, 1.0, 0.0), xx, p)).a.d
    Ares = R * T * root.a
    Hres = R * T * ((root.Z - 1.0) - T * aT)
    Sres = -R * (root.a + T * aT)
    SresPT = Sres + R * log(root.Z)
    all(isfinite, (Ares, Hres, Sres, SresPT)) ||
        throw(ConvergenceError("nonfinite caloric property"))
    (rho_mol_m3=root.rho,
     rho_kg_m3=root.rho * sum(xx .* masses) / 1000.0,
     P_Pa=root.P, Z=root.Z, eta=root.eta,
     Ares_J_mol=Ares, Hres_J_mol=Hres,
     Sres_J_mol_K=Sres, Sres_PT_J_mol_K=SresPT,
     Gres_J_mol=R * T * _gibbs_reduced(root),
     lnphi=fugacity.lnphi, mu_res_over_kT=fugacity.mu,
     mechanically_stable=true, phase=selected_phase, converged=true)
end

function _pure_parameters(p, i)
    Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# Pure-fluid saturation is also used to generate parameter-based mixture
# guesses. It is never supplied by a component-name or state lookup.
function _saturation(T, p)
    c = _prepare(T, [1.0], p)
    curve = _curve(c)
    b = curve.bounds
    length(b) >= 4 || return nothing
    pmax = _eta_raw(b[2], c, curve.coefficient).P
    pmin = _eta_raw(b[end - 1], c, curve.coefficient).P
    upper = pmax * (1.0 - 1.0e-9)
    lower = max(0.0, pmin)
    upper > lower && upper > 0.0 || return nothing
    lower = lower == 0.0 ? upper * 1.0e-12 :
            lower + (upper - lower) * 1.0e-9

    function residual(P)
        rr = _roots(curve, P)
        length(rr) >= 2 || return nothing
        liquid, vapor = rr[end], rr[1]
        liquid.rho > vapor.rho * (1.0 + 1.0e-7) || return nothing
        (f=_gibbs_reduced(liquid) - _gibbs_reduced(vapor),
         liquid=liquid, vapor=vapor)
    end

    previous = nothing
    previous_logP = 0.0
    for logP in range(log(lower), log(upper), length=101)
        result = residual(exp(logP))
        result === nothing && continue
        if abs(result.f) < 1.0e-10
            return (P_Pa=exp(logP), liquid=result.liquid, vapor=result.vapor)
        end
        if previous !== nothing && signbit(result.f) != signbit(previous.f)
            lo, hi = previous_logP, logP
            flo = previous.f
            for iteration in 1:90
                mid = (lo + hi) / 2.0
                trial = residual(exp(mid))
                trial === nothing && return nothing
                if abs(trial.f) <= 1.0e-10 || hi - lo <= 1.0e-11
                    return (P_Pa=exp(mid), liquid=trial.liquid, vapor=trial.vapor)
                end
                if signbit(trial.f) == signbit(flo)
                    lo = mid
                    flo = trial.f
                else
                    hi = mid
                end
            end
            return nothing
        end
        previous = result
        previous_logP = logP
    end
    nothing
end

function _vapor_composition(v)
    # Evaluate both entries independently to retain very dilute components.
    if v >= 0.0
        e = exp(-v)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(v)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

_bubble_failure(message) = (
    P_Pa=NaN, y_vapor=[NaN, NaN],
    rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
    converged=false, message=message,
)

function _bubble_trial(T, x, p, liquid_curve, u, v)
    isfinite(u) && isfinite(v) || return nothing
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    y = _vapor_composition(v)
    all(z -> z > 0.0, y) || return nothing
    try
        liquid = _select_root(liquid_curve, P, "liquid")
        vapor_context = _prepare(T, y, p)
        vapor = _select_root(_curve(vapor_context), P, "vapor")
        # Exclude the ubiquitous one-phase/trivial fugacity-equality solution.
        liquid.rho > vapor.rho * (1.0 + 1.0e-7) || return nothing
        lnL = _fugacity(T, liquid.rho, x, p, liquid).lnphi
        lnV = _fugacity(T, vapor.rho, y, p, vapor).lnphi
        f = [log(x[i]) + lnL[i] - log(y[i]) - lnV[i] for i in 1:2]
        all(isfinite, f) || return nothing
        (f=f, norm=maximum(abs.(f)), P=P, y=y,
         liquid=liquid, vapor=vapor)
    catch e
        if e isa ConvergenceError || e isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _jacobian_column(T, x, p, curve, u, v, current, column)
    step = 2.0e-4
    if column == 1
        plus = _bubble_trial(T, x, p, curve, u + step, v)
        minus = _bubble_trial(T, x, p, curve, u - step, v)
    else
        plus = _bubble_trial(T, x, p, curve, u, v + step)
        minus = _bubble_trial(T, x, p, curve, u, v - step)
    end
    if plus !== nothing && minus !== nothing
        return (plus.f .- minus.f) ./ (2.0 * step)
    elseif plus !== nothing
        return (plus.f .- current.f) ./ step
    elseif minus !== nothing
        return (current.f .- minus.f) ./ step
    end
    nothing
end

function _bubble_newton(T, x, p, curve, u, v, tolerance, maxiter)
    current = _bubble_trial(T, x, p, curve, u, v)
    current === nothing && return nothing
    for iteration in 1:maxiter
        if current.norm <= tolerance
            return (result=current, iterations=iteration)
        end
        j1 = _jacobian_column(T, x, p, curve, u, v, current, 1)
        j2 = _jacobian_column(T, x, p, curve, u, v, current, 2)
        j1 === nothing && return nothing
        j2 === nothing && return nothing
        determinant = j1[1] * j2[2] - j2[1] * j1[2]
        scale = max(1.0, abs(j1[1] * j2[2]), abs(j2[1] * j1[2]))
        isfinite(determinant) && abs(determinant) > 1.0e-14 * scale ||
            return nothing

        du = (-current.f[1] * j2[2] + j2[1] * current.f[2]) / determinant
        dv = (j1[2] * current.f[1] - j1[1] * current.f[2]) / determinant
        limiter = max(1.0, abs(du) / 1.5, abs(dv) / 3.0)
        du /= limiter
        dv /= limiter

        accepted = false
        damping = 1.0
        for backtrack in 1:18
            unew = u + damping * du
            vnew = v + damping * dv
            trial = _bubble_trial(T, x, p, curve, unew, vnew)
            if trial !== nothing &&
               (trial.norm < current.norm * (1.0 - 1.0e-4 * damping) ||
                trial.norm <= tolerance)
                u, v, current = unew, vnew, trial
                accepted = true
                break
            end
            damping /= 2.0
        end
        accepted || return nothing
    end
    current.norm <= tolerance ?
        (result=current, iterations=maxiter) : nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij; tolerance=2e-8, maxiter=70)

Isothermal binary bubble point from pressure equality and equality of both
component fugacities. Uses log pressure and log vapor composition ratio,
damped Newton iterations, and several parameter-derived initial guesses.
Pure endpoints use pure-fluid saturation. An unavailable or unresolved
two-phase solution returns converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij;
                      tolerance=2.0e-8, maxiter=70)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    tol = _positive(tolerance, "tolerance")
    maxiter isa Integer && maxiter > 0 ||
        throw(ArgumentError("maxiter must be a positive integer"))

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        saturation = _saturation(T, _pure_parameters(p, i))
        saturation === nothing &&
            return _bubble_failure("no distinct pure-fluid saturation solution found")
        return (
            P_Pa=saturation.P_Pa, y_vapor=copy(x),
            rho_liquid_mol_m3=saturation.liquid.rho,
            rho_vapor_mol_m3=saturation.vapor.rho,
            converged=true, fugacity_residual=abs(
                _gibbs_reduced(saturation.liquid) -
                _gibbs_reduced(saturation.vapor)),
        )
    end

    liquid_curve = _curve(_prepare(T, x, p))
    estimates = Float64[]
    for i in 1:2
        pure = _pure_parameters(p, i)
        saturation = _saturation(T, pure)
        if saturation === nothing
            c = _prepare(T, [1.0], pure)
            coefficient = (pi / 6.0) * NUMBER_FACTOR * c.s3
            push!(estimates, 0.04 * R * T / coefficient)
        else
            push!(estimates, saturation.P_Pa)
        end
    end
    base_pressure = sum(x .* estimates)
    vapor_logratio = log(x[1]) + log(estimates[1]) -
                     log(x[2]) - log(estimates[2])
    ratios = unique([
        vapor_logratio, log(19.0), -log(19.0), 0.0,
        log(x[1]) - log(x[2]),
    ])
    pressures = [base_pressure * factor
                 for factor in (1.0, 0.3, 3.0, 0.1, 10.0, 0.03, 30.0)]
    # Additional starts informed by the liquid isotherm's extrema.
    for eta in liquid_curve.bounds[2:(end - 1)]
        P = _eta_raw(eta, liquid_curve.context, liquid_curve.coefficient).P
        if isfinite(P) && P > 0.0
            push!(pressures, 0.25 * P)
            push!(pressures, 0.75 * P)
        end
    end
    for Pguess in unique(pressures)
        isfinite(Pguess) && Pguess > 0.0 || continue
        for vguess in ratios
            solution = _bubble_newton(
                T, x, p, liquid_curve, log(Pguess), vguess, tol, maxiter)
            solution === nothing && continue
            r = solution.result
            abs(r.liquid.P - r.P) <= max(1.0e-5, 1.0e-8 * r.P) || continue
            abs(r.vapor.P - r.P) <= max(1.0e-5, 1.0e-8 * r.P) || continue
            return (
                P_Pa=r.P, y_vapor=r.y ./ sum(r.y),
                rho_liquid_mol_m3=r.liquid.rho,
                rho_vapor_mol_m3=r.vapor.rho,
                converged=true, iterations=solution.iterations,
                fugacity_residual=r.norm,
            )
        end
    end
    _bubble_failure("no distinct bubble point met pressure and fugacity tolerances")
end

end