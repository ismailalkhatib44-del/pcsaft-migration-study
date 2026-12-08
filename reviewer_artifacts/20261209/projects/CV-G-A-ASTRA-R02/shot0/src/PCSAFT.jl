module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# A scalar second-order differential number. Derivatives are actual
# derivatives, not Taylor coefficients. This avoids finite differences
# in the thermodynamic property calculations.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = Jet(a) - b

Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v,
        a.d * b.v + a.v * b.d,
        a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    z = inv(a.v)
    return Jet(z, -a.d * z^2, 2.0 * a.d^2 * z^3 - a.dd * z^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d / b, a.dd / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return Jet(a.v^n,
               n * a.v^(n - 1) * a.d,
               n * a.v^(n - 1) * a.dd +
               n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v * a.d, v * (a.dd + a.d^2))
end

Base.log(a::Jet) =
    Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)

function Base.log1p(a::Jet)
    q = 1.0 + a.v
    return Jet(log1p(a.v), a.d / q, a.dd / q - (a.d / q)^2)
end

# Gross's full-precision coefficients. Each row corresponds to one
# power of packing fraction, beginning at power zero.
const A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     2.0 * -0.12787874908050),
    (3.0 * -1.33419498282114, 3.0 * 1.29752244631769,
     3.0 * -3.05195205099107),
    (4.0 * -5.25089420371162, 4.0 * -4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     5.0 * -7.76088601041257),
    (6.0 * 34.4252230677698, 6.0 * -26.9710769414608,
     6.0 * 15.6044623461691),
    (7.0 * -50.8003365888685, 7.0 * -23.6010990650801,
     7.0 * -4.23812936930675)
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(v)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite real numbers"))
    return result
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    composition = _vector(x, "composition")
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = _vector(m, "m")
    diameters = _vector(sigma, "sigma_A")
    energies = _vector(epsilon, "epsilon_K")
    for (name, v) in (("m", segments), ("sigma_A", diameters),
                      ("epsilon_K", energies))
        length(v) == n ||
            throw(ArgumentError("$name has the wrong number of components"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must be positive"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    interaction = Float64.(kij)
    all(isfinite, interaction) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interaction[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            isapprox(interaction[i, j], interaction[j, i];
                     atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (interaction[i, j] + interaction[j, i]) / 2.0
            interaction[i, j] = v
            interaction[j, i] = v
        end
    end
    return temperature, composition,
           Model(segments, diameters, energies, interaction)
end

function _masses(mass, n)
    result = _vector(mass, "molar_mass_g_mol")
    length(result) == n ||
        throw(ArgumentError("molar mass has the wrong number of components"))
    all(t -> t > 0.0, result) ||
        throw(ArgumentError("molar masses must be positive"))
    return result
end

# These expressions deliberately accept unconstrained composition
# derivatives. Normalization occurs only at the public API boundary.
function _prepare(T, x, model::Model)
    n = length(x)
    diameter = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    moments = ntuple(
        k -> (pi / 6.0) *
             sum(x[i] * model.m[i] * diameter[i]^(k - 1) for i in 1:n),
        4
    )
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    aa = ntuple(i -> A[i][1] + f1 * A[i][2] + f2 * A[i][3], 7)
    bb = ntuple(i -> B[i][1] + f1 * B[i][2] + f2 * B[i][3], 7)

    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2.0
        epsilonij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
                    (1.0 - model.kij[i, j])
        pair = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        u = epsilonij / T
        s1 = s1 + pair * u
        s2 = s2 + pair * u^2
    end
    return (x=x, m=model.m, diameter=diameter, mbar=mbar,
            moments=moments, aa=aa, bb=bb, s1=s1, s2=s2)
end

function _polynomial(coefficients, eta)
    result = coefficients[7]
    for i in 6:-1:1
        result = result * eta + coefficients[i]
    end
    return result
end

# Reduced residual Helmholtz energy Ares/(N k T).
# r is molecular number density in inverse cubic angstrom.
function _ares(r, c)
    c0, c1, c2, c3 = c.moments
    eta = r * c3
    q = 1.0 - eta
    zeta2 = r * c2

    # Algebraic form of A.6 with the removable zero-density
    # singularities cancelled before evaluation.
    b = c2^3 / (c0 * c3^2)
    ahs = 3.0 * eta * c1 * c2 / (c0 * c3 * q) +
          b * eta / q^2 + (b - 1.0) * log1p(-eta)

    ahc = c.mbar * ahs
    for i in eachindex(c.x)
        h = c.diameter[i] / 2.0
        gminusone = eta / q + 3.0 * h * zeta2 / q^2 +
                    2.0 * (h * zeta2)^2 / q^3
        ahc = ahc - c.x[i] * (c.m[i] - 1.0) * log1p(gminusone)
    end

    I1 = _polynomial(c.aa, eta)
    I2 = _polynomial(c.bb, eta)
    # The reciprocal is essential: corrected equation A.11.
    C1 = 1.0 / (
        1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2
    )
    adisp = -2.0 * pi * r * I1 * c.s1 -
            pi * r * c.mbar * C1 * I2 * c.s2
    return ahc + adisp
end

function _eos_eta(eta::Float64, c, T::Float64)
    a = _ares(Jet(eta, 1.0, 0.0) / c.moments[4], c)
    Z = 1.0 + eta * a.d
    scale = R * T / (NUMBER_DENSITY_FACTOR * c.moments[4])
    rho = eta / (NUMBER_DENSITY_FACTOR * c.moments[4])
    P = scale * eta * Z
    dp = scale * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    return (eta=eta, rho=rho, a=a.v, Z=Z, P=P, dp=dp)
end

function _chemical(T, eta, x, model, c)
    e = _eos_eta(eta, c, T)
    r = eta / c.moments[4]
    n = length(x)
    ax = Vector{Float64}(undef, n)
    for k in 1:n
        xd = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        ax[k] = _ares(r, _prepare(T, xd, model)).d
    end
    weighted = sum(x[i] * ax[i] for i in 1:n)
    mu = [e.a + (e.Z - 1.0) + ax[i] - weighted for i in 1:n]
    return (eos=e, mu=mu)
end

function _bisect_stationary(lo, hi, dlo, c, T)
    for iteration in 1:70
        mid = (lo + hi) / 2.0
        (mid == lo || mid == hi) && return mid
        dm = _eos_eta(mid, c, T).dp
        isfinite(dm) ||
            throw(ConvergenceError("Nonfinite pressure derivative"))
        dm == 0.0 && return mid
        if signbit(dm) == signbit(dlo)
            lo, dlo = mid, dm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

# Partition the density interval at pressure extrema. This permits
# root selection without relying on the basin of a single Newton guess.
function _cuts(c, T)
    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-16), log(0.01); length=97)),
        collect(range(0.011, ETA_LIMIT; length=701))
    )
    cuts = [0.0]
    previous_eta = grid[1]
    previous_dp = _eos_eta(previous_eta, c, T).dp
    for eta in grid[2:end]
        dp = _eos_eta(eta, c, T).dp
        isfinite(dp) ||
            throw(ConvergenceError("Nonfinite EOS during density bracketing"))
        if dp == 0.0
            push!(cuts, eta)
        elseif previous_dp != 0.0 && signbit(dp) != signbit(previous_dp)
            push!(cuts, _bisect_stationary(
                previous_eta, eta, previous_dp, c, T))
        end
        previous_eta, previous_dp = eta, dp
    end
    push!(cuts, ETA_LIMIT)
    return sort!(unique!(cuts))
end

function _pressure_tolerance(e, target, T)
    return max(2.0e-11 * target,
               64.0 * eps(Float64) * R * T * e.rho,
               floatmin(Float64))
end

# Safeguarded Newton iteration on an increasing pressure interval.
function _pressure_root(lo, hi, target, c, T)
    elo = _eos_eta(lo, c, T)
    ehi = _eos_eta(hi, c, T)
    elo.P <= target <= ehi.P || return NaN
    elo.P == target && return lo
    ehi.P == target && return hi

    ideal_eta = target * NUMBER_DENSITY_FACTOR * c.moments[4] / (R * T)
    eta = lo < ideal_eta < hi ? ideal_eta : (lo + hi) / 2.0
    for iteration in 1:120
        e = _eos_eta(eta, c, T)
        f = e.P - target
        abs(f) <= _pressure_tolerance(e, target, T) && return eta
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = eta - f / e.dp
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        if candidate == eta
            return NaN
        end
        eta = candidate
    end
    return NaN
end

function _density_roots(c, T, P)
    cuts = _cuts(c, T)
    roots = Float64[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        _eos_eta((lo + hi) / 2.0, c, T).dp > 0.0 || continue
        elo = _eos_eta(lo, c, T)
        ehi = _eos_eta(hi, c, T)
        if elo.P <= P <= ehi.P
            eta = _pressure_root(lo, hi, P, c, T)
            if isfinite(eta)
                e = _eos_eta(eta, c, T)
                if e.dp > 0.0 && e.Z > 0.0
                    push!(roots, eta)
                end
            end
        end
    end
    return sort!(unique!(roots))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at specified nonnegative molar density.
The result includes pressure in Pa, full compressibility factor Z, and
residual molar Helmholtz energy in J/mol. Negative EOS pressures are
reported as such; they do not imply a stable physical phase.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _prepare(T, composition, model)
    eta = rho * NUMBER_DENSITY_FACTOR * c.moments[4]
    0.0 <= eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the packing-fraction domain"))
    e = _eos_eta(eta, c, T)
    all(isfinite, (e.P, e.Z, e.a, e.dp)) ||
        throw(ConvergenceError("Nonfinite fixed-density EOS result"))
    return (P_Pa=e.P, Z=e.Z, Ares_J_mol=R * T * e.a,
            eta=eta,
            dP_drho=e.dp * NUMBER_DENSITY_FACTOR * c.moments[4],
            mechanically_stable=e.dp > 0.0, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density for phase "vapor", "liquid", or "stable".
Sres_J_mol_K uses the supplied public table's same-temperature,
same-density ideal-gas reference. Sres_TP_J_mol_K additionally provides
the same-temperature, same-pressure residual entropy of paper A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, composition, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(composition))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, composition, model)
    roots = _density_roots(c, T, P)
    isempty(roots) &&
        throw(ConvergenceError("No converged mechanically stable density root"))

    eta = roots[1]
    if phase == "liquid"
        eta = roots[end]
    elseif phase == "stable"
        gibbs = [
            begin
                e = _eos_eta(r, c, T)
                e.a + e.Z - 1.0 - log(e.Z)
            end for r in roots
        ]
        eta = roots[argmin(gibbs)]
    end

    chemical = _chemical(T, eta, composition, model, c)
    e = chemical.eos
    number_density = eta / c.moments[4]
    ct = _prepare(Jet(T, 1.0, 0.0), composition, model)
    aT = _ares(number_density, ct).d
    logZ = log(e.Z)
    lnphi = chemical.mu .- logZ

    Ares = R * T * e.a
    Hres = R * T * (-T * aT + e.Z - 1.0)
    Sres_TV = R * (-T * aT - e.a)
    Sres_TP = Sres_TV + R * logZ
    Gres_TP = R * T * (e.a + e.Z - 1.0 - logZ)
    all(isfinite, (e.rho, e.Z, Ares, Hres, Sres_TV, Sres_TP)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("Nonfinite thermodynamic state"))

    return (
        rho_mol_m3=e.rho,
        rho_mass_kg_m3=e.rho * sum(composition .* masses) / 1000.0,
        Z=e.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres_TV,
        Sres_TP_J_mol_K=Sres_TP,
        Gres_TP_J_mol=Gres_TP,
        lnphi=lnphi,
        eta=eta,
        pressure_residual=(e.P - P) / P,
        density_roots_mol_m3=[
            r / (NUMBER_DENSITY_FACTOR * c.moments[4]) for r in roots
        ],
        converged=true
    )
end

# Stable logistic calculation keeps both trace mole fractions positive.
function _vapor_composition(u)
    if u >= 0.0
        t = exp(-u)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(u)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

# Unknowns are log liquid density, log vapor density, and (for an
# interior binary composition) the vapor composition log odds.
# Chemical potentials are used directly, allowing negative intermediate
# EOS pressures without taking log(Z).
function _bubble_evaluation(q, T, x, model, cl, pure_index)
    all(isfinite, q) || return nothing
    abs(q[1]) < 690.0 && abs(q[2]) < 690.0 || return nothing
    gap = q[1] - q[2]
    gap > 1.0e-6 || return nothing

    y = if pure_index == 0
        abs(q[3]) < 600.0 || return nothing
        _vapor_composition(q[3])
    else
        copy(x)
    end

    rhol, rhov = exp(q[1]), exp(q[2])
    cv = _prepare(T, y, model)
    etal = rhol * NUMBER_DENSITY_FACTOR * cl.moments[4]
    etav = rhov * NUMBER_DENSITY_FACTOR * cv.moments[4]
    0.0 < etal < ETA_LIMIT && 0.0 < etav < ETA_LIMIT || return nothing

    liquid = _chemical(T, etal, x, model, cl)
    vapor = _chemical(T, etav, y, model, cv)
    pressure_scale = R * T * sqrt(rhol) * sqrt(rhov)
    residual = Float64[
        (liquid.eos.P - vapor.eos.P) / pressure_scale
    ]
    if pure_index == 0
        for i in 1:2
            push!(residual, gap + log(x[i]) - log(y[i]) +
                            liquid.mu[i] - vapor.mu[i])
        end
    else
        i = pure_index
        push!(residual, gap + liquid.mu[i] - vapor.mu[i])
    end

    # Deflation discourages collapse onto the identical-phase solution.
    residual ./= gap
    all(isfinite, residual) || return nothing
    return (F=residual, gap=gap, liquid=liquid.eos, vapor=vapor.eos,
            y=y, rhol=rhol, rhov=rhov)
end

function _bubble_result(e)
    el, ev = e.liquid, e.vapor
    P = (el.P + ev.P) / 2.0
    P > 0.0 && el.dp > 0.0 && ev.dp > 0.0 || return nothing
    e.rhol > e.rhov * (1.0 + 1.0e-4) || return nothing
    pressure_error = abs(el.P - ev.P) / P
    chemical_error = maximum(abs, e.F[2:end]) * e.gap
    pressure_error <= 1.0e-8 && chemical_error <= 2.0e-9 || return nothing
    return (
        P_Pa=P,
        y_vapor=e.y ./ sum(e.y),
        rho_liquid_mol_m3=e.rhol,
        rho_vapor_mol_m3=e.rhov,
        pressure_residual=pressure_error,
        chemical_potential_residual=chemical_error,
        converged=true
    )
end

function _bubble_newton(seed, T, x, model, cl, pure_index)
    q = copy(seed)
    e = _bubble_evaluation(q, T, x, model, cl, pure_index)
    e === nothing && return nothing
    n = length(q)
    caps = n == 3 ? [0.4, 1.5, 2.5] : [0.4, 1.5]

    for iteration in 1:100
        result = _bubble_result(e)
        result !== nothing && return result

        F = e.F
        merit = sum(abs2, F)
        J = Matrix{Float64}(undef, n, n)
        for j in 1:n
            h = 1.0e-5
            plus, minus = copy(q), copy(q)
            plus[j] += h
            minus[j] -= h
            ep = _bubble_evaluation(plus, T, x, model, cl, pure_index)
            em = _bubble_evaluation(minus, T, x, model, cl, pure_index)
            if ep !== nothing && em !== nothing
                J[:, j] = (ep.F - em.F) / (2.0 * h)
            elseif ep !== nothing
                J[:, j] = (ep.F - F) / h
            elseif em !== nothing
                J[:, j] = (F - em.F) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        accepted = false
        # Newton first; damped least-squares directions rescue poor
        # conditioning or a failed Newton line search.
        for damping in (0.0, 1.0e-5, 1.0e-3, 0.1, 10.0)
            step = try
                if damping == 0.0
                    -(J \ F)
                else
                    -((transpose(J) * J + damping * I) \
                      (transpose(J) * F))
                end
            catch err
                if err isa LinearAlgebra.SingularException
                    continue
                end
                rethrow()
            end
            all(isfinite, step) || continue
            step ./= max(1.0, maximum(abs.(step) ./ caps))
            alpha = 1.0
            for backtrack in 1:22
                candidate = q + alpha * step
                trial = _bubble_evaluation(
                    candidate, T, x, model, cl, pure_index)
                if trial !== nothing &&
                   sum(abs2, trial.F) < merit * (1.0 - 1.0e-4 * alpha)
                    q, e = candidate, trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return _bubble_result(e)
end

function _liquid_seeds(c, T)
    cuts = _cuts(c, T)
    seeds = Float64[]
    scale = R * T / (NUMBER_DENSITY_FACTOR * c.moments[4])
    for i in (length(cuts) - 1):-1:1
        lo, hi = cuts[i], cuts[i + 1]
        lo > 0.0 || continue
        _eos_eta((lo + hi) / 2.0, c, T).dp > 0.0 || continue
        pmin = _eos_eta(lo, c, T).P
        pmax = _eos_eta(hi, c, T).P
        target = max(scale * 1.0e-6, pmin + scale * 1.0e-4)
        if target < pmax
            eta = _pressure_root(lo, hi, target, c, T)
            isfinite(eta) && push!(seeds, eta)
        end
    end
    append!(seeds, [0.40, 0.30, 0.50, 0.20, 0.60])
    return unique!(seeds)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point, including pure endpoints. Solves
pressure and component chemical-potential equality simultaneously.
Unsuccessful searches return converged=false and NaN state outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    _masses(molar_mass_g_mol, 2)
    cl = _prepare(T, x, model)
    pure_index = x[1] == 0.0 ? 2 : (x[2] == 0.0 ? 1 : 0)

    for etal in _liquid_seeds(cl, T)
        liquid = _chemical(T, etal, x, model, cl)
        rhol = liquid.eos.rho
        ql = log(rhol)

        if pure_index == 0
            scores = [log(x[i]) + liquid.mu[i] for i in 1:2]
            maximum_score = maximum(scores)
            logsum = maximum_score +
                     log(sum(exp(s - maximum_score) for s in scores))
            u = scores[1] - scores[2]
        else
            logsum = liquid.mu[pure_index]
            u = 0.0
        end
        isfinite(logsum) && isfinite(u) || continue
        logratio = clamp(logsum, -600.0, log(0.60))

        variants = pure_index == 0 ?
            ((0.0, 0.0), (-0.7, 0.0), (0.7, 0.0),
             (0.0, -1.5), (0.0, 1.5)) :
            ((0.0, 0.0), (-0.7, 0.0), (0.7, 0.0))

        for (density_shift, composition_shift) in variants
            qv = ql + min(logratio + density_shift, log(0.75))
            seed = pure_index == 0 ?
                [ql, qv, clamp(u + composition_shift, -590.0, 590.0)] :
                [ql, qv]
            result = _bubble_newton(seed, T, x, model, cl, pure_index)
            result !== nothing && return result
        end
    end

    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message="No distinct mechanically stable vapor-liquid solution converged"
    )
end

end