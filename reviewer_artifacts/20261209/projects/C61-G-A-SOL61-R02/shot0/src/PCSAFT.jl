module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_CONVERSION = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Full-precision constants from the supplied Gross Fortran implementation.
# Each row contains the coefficients for one power of eta, starting at zero.
const AC = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

# The original bp entries for powers 1:6 include the indicated multipliers.
# They are applied exactly once here.
const BC = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

# Scalar second-order forward differentiation. d2 is the actual second
# derivative, not its Taylor coefficient. All properties derive from the
# same residual Helmholtz expression.
struct Jet <: Number
    v::Float64
    d1::Float64
    d2::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet) = Jet(-a.v, -a.d1, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b

function Base.:*(a::Jet, b::Jet)
    Jet(a.v * b.v,
        a.d1 * b.v + a.v * b.d1,
        a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2)
end

Base.:*(a::Jet, b::Real) = a * Jet(b)
Base.:*(a::Real, b::Jet) = Jet(a) * b

function Base.inv(a::Jet)
    r = 1.0 / a.v
    Jet(r, -a.d1 * r^2, 2.0 * a.d1^2 * r^3 - a.d2 * r^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Jet(b))
Base.:/(a::Real, b::Jet) = Jet(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    Jet(a.v^n,
        n * a.v^(n - 1) * a.d1,
        n * a.v^(n - 1) * a.d2 +
        n * (n - 1) * a.v^(n - 2) * a.d1^2)
end

function Base.exp(a::Jet)
    e = exp(a.v)
    Jet(e, e * a.d1, e * (a.d2 + a.d1^2))
end

function Base.log(a::Jet)
    r = 1.0 / a.v
    Jet(log(a.v), a.d1 * r, a.d2 * r - a.d1^2 * r^2)
end

function Base.log1p(a::Jet)
    r = 1.0 / (1.0 + a.v)
    Jet(log1p(a.v), a.d1 * r, a.d2 * r - a.d1^2 * r^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function _vector(values, n, name; positive=false)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(values) == n ||
        throw(ArgumentError("$name must have $n entries"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(values)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    if positive
        all(v -> v > 0.0, result) ||
            throw(ArgumentError("$name must contain positive numbers"))
    end
    result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "T_K")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    composition = _vector(x, n, "x")
    all(v -> 0.0 <= v <= 1.0, composition) ||
        throw(ArgumentError("mole fractions must lie in [0, 1]"))
    total = sum(composition)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = _vector(m, n, "m"; positive=true)
    diameters = _vector(sigma, n, "sigma_A"; positive=true)
    energies = _vector(epsilon, n, "epsilon_K"; positive=true)

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an $n by $n matrix"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            abs(interactions[i, j] - interactions[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (interactions[i, j] + interactions[j, i])
            interactions[i, j] = v
            interactions[j, i] = v
        end
    end
    temperature, composition, Model(segments, diameters, energies, interactions)
end

function _prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]
    mbar = 0.0
    for i in 1:n
        mbar += x[i] * model.m[i]
    end
    moments = ntuple(4) do k
        value = 0.0
        for i in 1:n
            value += x[i] * model.m[i] * d[i]^(k - 1)
        end
        (pi / 6.0) * value
    end
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = [AC[k][1] + f1 * AC[k][2] + f2 * AC[k][3] for k in 1:7]
    b = [BC[k][1] + f1 * BC[k][2] + f2 * BC[k][3] for k in 1:7]
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilonij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
                    (1.0 - model.kij[i, j])
        eT = epsilonij / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        order1 += weight * eT
        order2 += weight * eT^2
    end
    (T=T, x=x, model=model, d=d, mbar=mbar,
     s0=moments[1], s1=moments[2], s2=moments[3], s3=moments[4],
     a=a, b=b, order1=order1, order2=order2,
     scale=R * T / (moments[4] * NUMBER_CONVERSION))
end

function _polynomial(coefficients, eta)
    value = coefficients[7]
    for k in 6:-1:1
        value = value * eta + coefficients[k]
    end
    value
end

# rho here is molecular number density in angstrom^-3.
# This algebraic form removes all divisions by rho and eta in A.6.
# log1p also preserves the dilute-limit chain contribution.
function _ares(c, rho)
    eta = rho * c.s3
    q = 1.0 - eta
    logq = log1p(-eta)
    h1 = 3.0 * c.s1 * c.s2 / (c.s0 * c.s3)
    h2 = c.s2^3 / (c.s0 * c.s3^2)
    ahs = h1 * eta / q + h2 * (eta / q^2 + logq) - logq
    ahc = c.mbar * ahs
    zeta2 = rho * c.s2
    for i in eachindex(c.x)
        contact = 0.5 * c.d[i]
        w = contact * zeta2
        gminus1 = eta / q + 3.0 * w / q^2 + 2.0 * w^2 / q^3
        ahc -= c.x[i] * (c.model.m[i] - 1.0) * log1p(gminus1)
    end

    I1 = _polynomial(c.a, eta)
    I2 = _polynomial(c.b, eta)
    sphere = (8.0 * eta - 2.0 * eta^2) / q^4
    chain = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (q * (2.0 - eta))^2
    # Corrected inverse in equation A.11.
    C1 = 1.0 / (1.0 + c.mbar * sphere + (1.0 - c.mbar) * chain)
    adisp = -2.0 * pi * rho * I1 * c.order1 -
            pi * rho * c.mbar * C1 * I2 * c.order2
    ahc + adisp
end

function _at_eta(c, eta::Float64)
    a = _ares(c, Jet(eta, 1.0, 0.0) / c.s3)
    Z = 1.0 + eta * a.d1
    P = c.scale * eta * Z
    dP = c.scale * (1.0 + 2.0 * eta * a.d1 + eta^2 * a.d2)
    (eta=eta, rho=eta / (c.s3 * NUMBER_CONVERSION),
     a=a.v, Z=Z, P=P, dP=dP)
end

function _spinodal(c, lo, hi)
    flo = _at_eta(c, lo).dP
    for iteration in 1:80
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && return mid
        fm = _at_eta(c, mid).dP
        fm == 0.0 && return mid
        if (flo < 0.0) == (fm < 0.0)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    0.5 * (lo + hi)
end

# Refine positive sampled minima of the pressure slope. This can discover
# a narrow pair of spinodals even when neither is bracketed by the grid.
function _minimum_slope(c, lo, hi)
    golden = (sqrt(5.0) - 1.0) / 2.0
    a = hi - golden * (hi - lo)
    b = lo + golden * (hi - lo)
    fa = _at_eta(c, a).dP
    fb = _at_eta(c, b).dP
    for iteration in 1:45
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - golden * (hi - lo)
            fa = _at_eta(c, a).dP
        else
            lo = a
            a = b
            fa = fb
            b = lo + golden * (hi - lo)
            fb = _at_eta(c, b).dP
        end
    end
    fa < fb ? (a, fa) : (b, fb)
end

function _isotherm(c)
    isfinite(c.scale) && c.scale > 0.0 ||
        error("non-finite density scale for these parameters")
    grid = Float64[0.0]
    lowlog = log(1.0e-12)
    highlog = log(0.025)
    for j in 0:96
        push!(grid, exp(lowlog + (highlog - lowlog) * j / 96))
    end
    for j in 1:640
        push!(grid, ETA_MAX * j / 640)
    end
    grid = sort!(unique(grid))
    slopes = [_at_eta(c, eta).dP for eta in grid]
    all(isfinite, slopes) ||
        error("non-finite equation of state on the density search domain")
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0
            push!(turns, grid[i])
        elseif (slopes[i] < 0.0) != (slopes[i + 1] < 0.0)
            push!(turns, _spinodal(c, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if grid[i] > 1.0e-6 && slopes[i] > 0.0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            eta, slope = _minimum_slope(c, grid[i - 1], grid[i + 1])
            if slope < 0.0
                push!(turns, _spinodal(c, grid[i - 1], eta))
                push!(turns, _spinodal(c, eta, grid[i + 1]))
            end
        end
    end
    sort!(turns)
    bounds = Float64[0.0]
    for eta in turns
        if 0.0 < eta < ETA_MAX && eta - bounds[end] > 128 * eps(Float64)
            push!(bounds, eta)
        end
    end
    push!(bounds, ETA_MAX)

    segments = NamedTuple[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        middle = _at_eta(c, 0.5 * (lo + hi))
        if middle.dP > 0.0
            plo = _at_eta(c, lo).P
            phi = _at_eta(c, hi).P
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(segments, (lo=lo, hi=hi, plo=plo, phi=phi))
            end
        end
    end
    segments
end

function _root_in_segment(c, segment, pressure)
    pressure >= segment.plo && pressure <= segment.phi || return nothing
    lo, hi = segment.lo, segment.hi
    eta = clamp(pressure / c.scale, lo, hi)
    if eta == lo || eta == hi
        eta = 0.5 * (lo + hi)
    end
    tolerance = max(2.0e-11 * pressure, 128 * eps(Float64) * c.scale)
    best = nothing
    besterror = Inf
    for iteration in 1:120
        point = _at_eta(c, eta)
        residual = point.P - pressure
        if isfinite(residual) && abs(residual) < besterror
            best = point
            besterror = abs(residual)
        end
        if abs(residual) <= tolerance && point.Z > 0.0 &&
           point.rho > 0.0 && point.dP >= -1.0e-10 * c.scale
            return point
        end
        if residual > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = point.dP > 0.0 ? eta - residual / point.dP : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = 0.5 * (lo + hi)
        end
        if candidate == eta || candidate == lo || candidate == hi
            break
        end
        eta = candidate
    end
    if best !== nothing && besterror <= 4.0 * tolerance &&
       best.Z > 0.0 && best.rho > 0.0 &&
       best.dP >= -1.0e-10 * c.scale
        return best
    end
    nothing
end

function _roots(c, segments, pressure)
    roots = NamedTuple[]
    for segment in segments
        point = _root_in_segment(c, segment, pressure)
        point === nothing || push!(roots, point)
    end
    roots
end

function _phase_root(c, segments, pressure, phase)
    indices = phase == :liquid ? (length(segments):-1:1) : (1:length(segments))
    for i in indices
        point = _root_in_segment(c, segments[i], pressure)
        point === nothing || return point
    end
    nothing
end

function _lnphi(c, point)
    n = length(c.x)
    rho = point.rho * NUMBER_CONVERSION
    gradient = Vector{Float64}(undef, n)
    for k in 1:n
        # Differentiate unconstrained mole fractions at fixed T and rho.
        # Normalization is accounted for by subtracting sum(x .* gradient).
        seeded = [Jet(c.x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        prepared = _prepare(c.T, seeded, c.model)
        gradient[k] = _ares(prepared, rho).d1
    end
    weighted = 0.0
    for i in 1:n
        weighted += c.x[i] * gradient[i]
    end
    common = point.a + (point.Z - 1.0) - log(point.Z) - weighted
    [common + gradient[i] for i in 1:n]
end

function _failed_state(n, reason)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, mass_density_kg_m3=NaN,
     Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     phi=fill(NaN, n), lnphi=fill(NaN, n),
     P_Pa=NaN, eta=NaN, pressure_residual=NaN,
     converged=false, reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Fixed-density non-associating PC-SAFT. External density is mol/m³;
diameters are angstrom. Returns pressure in Pa, the total Z, and
residual molar Helmholtz energy in J/mol. Zero density is allowed.
A finite negative EOS pressure is returned for a tensile state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _prepare(T, composition, model)
    eta = rho * NUMBER_CONVERSION * c.s3
    eta < ETA_MAX ||
        throw(DomainError(rho, "density reaches or exceeds closest packing"))
    if rho == 0.0
        return (P_Pa=0.0, Z=1.0, Ares_J_mol=0.0,
                eta=0.0, dP_drho=R * T, converged=true)
    end
    point = _at_eta(c, eta)
    successful = all(isfinite, (point.P, point.Z, point.a, point.dP))
    (P_Pa=point.P, Z=point.Z, Ares_J_mol=R * T * point.a,
     eta=eta, dP_drho=point.dP * c.s3 * NUMBER_CONVERSION,
     converged=successful)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Homogeneous state, with phase "stable", "vapor", or "liquid".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects minimum molar Gibbs energy among those roots at fixed x.

Sres_J_mol_K uses the supplied public table's fixed-volume residual
entropy convention. Sres_TP_J_mol_K additionally includes R*log(Z),
as in Gross and Sadowski A.47-A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive_scalar(P_Pa, "P_Pa")
    n = length(composition)
    masses = _vector(molar_mass_g_mol, n, "molar_mass_g_mol"; positive=true)
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, composition, model)
    segments = _isotherm(c)
    candidates = _roots(c, segments, pressure)
    isempty(candidates) &&
        return _failed_state(n, "no converged mechanically stable density root")

    point = if selection == "vapor"
        candidates[1]
    elseif selection == "liquid"
        candidates[end]
    else
        values = [q.a + q.Z - 1.0 - log(q.Z) for q in candidates]
        candidates[argmin(values)]
    end
    residual = (point.P - pressure) / pressure
    abs(residual) <= 1.0e-8 ||
        return _failed_state(n, "pressure residual exceeds convergence tolerance")

    lnphi = _lnphi(c, point)
    prepared_T = _prepare(Jet(T, 1.0, 0.0), composition, model)
    aT = _ares(prepared_T, point.rho * NUMBER_CONVERSION).d1
    A = R * T * point.a
    H = R * T * (-T * aT + point.Z - 1.0)
    Svolume = R * (-T * aT - point.a)
    Spressure = Svolume + R * log(point.Z)
    G = R * T * (point.a + point.Z - 1.0 - log(point.Z))
    all(isfinite, (A, H, Svolume, Spressure, G, aT)) && all(isfinite, lnphi) ||
        return _failed_state(n, "non-finite thermodynamic properties")
    meanmass = sum(composition[i] * masses[i] for i in 1:n) * 1.0e-3
    massdensity = point.rho * meanmass

    (rho_mol_m3=point.rho, rho_kg_m3=massdensity,
     mass_density_kg_m3=massdensity,
     Z=point.Z, Ares_J_mol=A, Hres_J_mol=H,
     Sres_J_mol_K=Svolume, Sres_TP_J_mol_K=Spressure,
     Gres_J_mol=G, phi=exp.(lnphi), lnphi=lnphi,
     P_Pa=point.P, eta=point.eta, pressure_residual=residual,
     density_root_count=length(candidates),
     phase=selection, converged=true, reason="")
end

function _logistic(q)
    if q >= 0.0
        t = exp(-q)
        [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(q)
        [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _logsumexp(a, b)
    high = max(a, b)
    high + log(exp(a - high) + exp(b - high))
end

_residual_norm(e) = max(abs(e.r[1]), abs(e.r[2]))

function _bubble_eval(T, model, liquid, liquid_segments, u)
    all(isfinite, u) || return nothing
    pressure = exp(u[1])
    isfinite(pressure) && pressure > 0.0 || return nothing
    y = _logistic(u[2])
    all(v -> v > 0.0, y) || return nothing

    # The liquid must remain on its highest-density stable branch.
    # A missing branch is not replaced with a dilute root.
    isempty(liquid_segments) && return nothing
    lp = _root_in_segment(liquid, liquid_segments[end], pressure)
    lp === nothing && return nothing
    vapor = _prepare(T, y, model)
    vapor_segments = _isotherm(vapor)
    vp = _phase_root(vapor, vapor_segments, pressure, :vapor)
    vp === nothing && return nothing
    lp.rho > vp.rho * (1.0 + 1.0e-7) || return nothing

    ll = _lnphi(liquid, lp)
    lv = _lnphi(vapor, vp)
    all(isfinite, ll) && all(isfinite, lv) || return nothing
    r1 = log(liquid.x[1]) + ll[1] - log(y[1]) - lv[1]
    r2 = log(liquid.x[2]) + ll[2] - log(y[2]) - lv[2]
    (r=(r1, r2), y=y, P=pressure,
     liquid=lp, vapor=vp, lnphi_liquid=ll, lnphi_vapor=lv)
end

function _jacobian_column(T, model, liquid, segments, u, current, column)
    h = 2.0e-4
    plus = column == 1 ? (u[1] + h, u[2]) : (u[1], u[2] + h)
    minus = column == 1 ? (u[1] - h, u[2]) : (u[1], u[2] - h)
    ep = _bubble_eval(T, model, liquid, segments, plus)
    em = _bubble_eval(T, model, liquid, segments, minus)
    if ep !== nothing && em !== nothing
        return ((ep.r[1] - em.r[1]) / (2.0 * h),
                (ep.r[2] - em.r[2]) / (2.0 * h))
    elseif ep !== nothing
        return ((ep.r[1] - current.r[1]) / h,
                (ep.r[2] - current.r[2]) / h)
    elseif em !== nothing
        return ((current.r[1] - em.r[1]) / h,
                (current.r[2] - em.r[2]) / h)
    end
    nothing
end

function _bubble_step(T, model, liquid, segments, u, current, step)
    all(isfinite, step) || return nothing
    alpha = 1.0
    abs(step[1]) > 1.0 && (alpha = min(alpha, 1.0 / abs(step[1])))
    abs(step[2]) > 2.0 && (alpha = min(alpha, 2.0 / abs(step[2])))
    oldnorm = _residual_norm(current)
    for iteration in 1:20
        trial = (u[1] + alpha * step[1], u[2] + alpha * step[2])
        next = _bubble_eval(T, model, liquid, segments, trial)
        if next !== nothing
            norm = _residual_norm(next)
            if norm < 1.0e-8 || norm < oldnorm * (1.0 - 1.0e-4 * alpha)
                return (u=trial, data=next)
            end
        end
        alpha *= 0.5
    end
    nothing
end

function _solve_bubble(T, model, liquid, segments, initial)
    u = initial
    current = _bubble_eval(T, model, liquid, segments, u)
    current === nothing && return nothing
    for iteration in 1:80
        if _residual_norm(current) <= 1.0e-8
            return (data=current, iterations=iteration)
        end
        first = _jacobian_column(T, model, liquid, segments, u, current, 1)
        second = _jacobian_column(T, model, liquid, segments, u, current, 2)
        accepted = nothing
        if first !== nothing && second !== nothing
            j11, j21 = first
            j12, j22 = second
            determinant = j11 * j22 - j12 * j21
            if isfinite(determinant) && abs(determinant) > 1.0e-12
                r1, r2 = current.r
                step = ((-r1 * j22 + j12 * r2) / determinant,
                        (j21 * r1 - j11 * r2) / determinant)
                accepted = _bubble_step(T, model, liquid, segments,
                                        u, current, step)
            end
        end

        if accepted === nothing
            # A damped phi iteration is a fallback when the Newton
            # Jacobian is singular or its step cannot remain on the branches.
            w1 = log(liquid.x[1]) + current.lnphi_liquid[1] -
                 current.lnphi_vapor[1]
            w2 = log(liquid.x[2]) + current.lnphi_liquid[2] -
                 current.lnphi_vapor[2]
            step = (_logsumexp(w1, w2), (w1 - w2) - u[2])
            accepted = _bubble_step(T, model, liquid, segments,
                                    u, current, step)
        end
        accepted === nothing && return nothing
        u = accepted.u
        current = accepted.data
    end
    nothing
end

function _failed_bubble(x, reason)
    (P_Pa=NaN, y_vapor=copy(x),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     pressure_residual_liquid=NaN, pressure_residual_vapor=NaN,
     fugacity_log_residual=fill(NaN, 2),
     converged=false, reason=reason)
end

function _bubble_result(solution)
    e = solution.data
    pl = (e.liquid.P - e.P) / e.P
    pv = (e.vapor.P - e.P) / e.P
    successful = abs(pl) <= 1.0e-8 && abs(pv) <= 1.0e-8 &&
                 _residual_norm(e) <= 1.0e-8 &&
                 e.liquid.rho > e.vapor.rho * (1.0 + 1.0e-7) &&
                 all(isfinite, (e.P, e.liquid.rho, e.vapor.rho))
    (P_Pa=e.P, y_vapor=e.y ./ sum(e.y),
     rho_liquid_mol_m3=e.liquid.rho,
     rho_vapor_mol_m3=e.vapor.rho,
     lnphi_liquid=e.lnphi_liquid, lnphi_vapor=e.lnphi_vapor,
     pressure_residual_liquid=pl, pressure_residual_vapor=pv,
     fugacity_log_residual=[e.r[1], e.r[2]],
     iterations=solution.iterations, converged=successful,
     reason=successful ? "" : "final equilibrium checks failed")
end

function _sat_eval(liquid, segments, pressure, active)
    length(segments) >= 2 || return nothing
    vp = _root_in_segment(liquid, segments[1], pressure)
    lp = _root_in_segment(liquid, segments[end], pressure)
    vp === nothing && return nothing
    lp === nothing && return nothing
    lp.rho > vp.rho * (1.0 + 1.0e-7) || return nothing
    ll = _lnphi(liquid, lp)
    lv = _lnphi(liquid, vp)
    all(isfinite, ll) && all(isfinite, lv) || return nothing
    r = active == 1 ? (ll[1] - lv[1], 0.0) : (0.0, ll[2] - lv[2])
    (r=r, y=copy(liquid.x), P=pressure,
     liquid=lp, vapor=vp, lnphi_liquid=ll, lnphi_vapor=lv)
end

function _saturation(liquid, segments, active)
    length(segments) >= 2 || return nothing
    upper = min(segments[1].phi, segments[end].phi)
    lower = max(segments[1].plo, segments[end].plo, 0.0)
    isfinite(upper) && upper > lower && upper > 0.0 || return nothing
    lower = max(lower + 1.0e-9 * (upper - lower), upper * 1.0e-12)
    upper *= 1.0 - 1.0e-10
    upper > lower || return nothing

    previous = nothing
    previouslog = NaN
    for j in 0:160
        lp = log(lower) + (log(upper) - log(lower)) * j / 160
        e = _sat_eval(liquid, segments, exp(lp), active)
        e === nothing && continue
        f = e.r[active]
        abs(f) <= 1.0e-9 && return (data=e, iterations=j + 1)
        if previous !== nothing && (previous.r[active] < 0.0) != (f < 0.0)
            lo, hi = previouslog, lp
            flo = previous.r[active]
            for iteration in 1:90
                mid = 0.5 * (lo + hi)
                current = _sat_eval(liquid, segments, exp(mid), active)
                current === nothing && return nothing
                fm = current.r[active]
                abs(fm) <= 1.0e-9 &&
                    return (data=current, iterations=iteration + j + 1)
                if (flo < 0.0) == (fm < 0.0)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end
            return nothing
        end
        previous = e
        previouslog = lp
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point with explicit component parameters.
Solves equality of pressure and component fugacities, retaining distinct
mechanically stable liquid and vapor densities. Pure composition endpoints
are solved as saturation states. Returns converged=false if no distinct
equilibrium is found within the physical density domain.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _vector(molar_mass_g_mol, 2, "molar_mass_g_mol"; positive=true)
    liquid = _prepare(T, x, model)
    segments = _isotherm(liquid)
    isempty(segments) &&
        return _failed_bubble(x, "no mechanically stable liquid branch")

    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] > 0.0 ? 1 : 2
        solution = _saturation(liquid, segments, active)
        solution === nothing &&
            return _failed_bubble(x, "no distinct saturation equilibrium found")
        return _bubble_result(solution)
    end

    dense = segments[end]
    lower = max(1.0e-12 * liquid.scale,
                dense.plo + 1.0e-8 * liquid.scale)
    upper = dense.phi * (1.0 - 1.0e-9)
    isfinite(lower) && isfinite(upper) && 0.0 < lower < upper ||
        return _failed_bubble(x, "no positive pressure interval for the liquid")

    reference_pressure = max(1.0e-6 * liquid.scale,
                             dense.plo + 1.0e-5 * liquid.scale)
    reference_pressure = clamp(reference_pressure, lower, upper)
    base_pressures = if length(segments) >= 2
        [reference_pressure, 0.01 * liquid.scale,
         0.05 * liquid.scale, 0.2 * liquid.scale]
    else
        # Composition-driven VLE can exist even if the liquid composition
        # has a monotonic isotherm. Include dense starting states in that case.
        [_at_eta(liquid, 0.35).P, _at_eta(liquid, 0.5).P,
         0.03 * liquid.scale, 0.1 * liquid.scale]
    end

    # Seeds are inferred entirely from the supplied model's liquid fugacity.
    # There is no compound database or case-specific pressure estimate.
    for base in base_pressures
        isfinite(base) && base > 0.0 || continue
        base = clamp(base, lower, upper)
        point = _root_in_segment(liquid, dense, base)
        point === nothing && continue
        phiL = _lnphi(liquid, point)
        all(isfinite, phiL) || continue
        w1 = log(x[1]) + phiL[1] + log(base)
        w2 = log(x[2]) + phiL[2] + log(base)
        lp0 = clamp(_logsumexp(w1, w2), log(lower), log(upper))
        q0 = w1 - w2

        for (pressure_shift, composition_shift) in (
            (0.0, 0.0),
            (log(2.0), 0.0),
            (log(0.5), 0.0),
            (0.0, -1.0),
            (0.0, 1.0),
            (log(2.0), -1.0),
            (log(0.5), 1.0),
        )
            initial = (clamp(lp0 + pressure_shift, log(lower), log(upper)),
                       q0 + composition_shift)
            solution = _solve_bubble(T, model, liquid, segments, initial)
            if solution !== nothing
                result = _bubble_result(solution)
                result.converged && return result
            end
        end
    end
    _failed_bubble(x, "no distinct bubble equilibrium converged")
end

end