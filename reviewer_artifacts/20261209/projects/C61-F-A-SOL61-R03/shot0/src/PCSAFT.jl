module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-9)

# Table 1, Gross and Sadowski (2001), coefficient order 0 through 6.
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

# A small forward differentiation type. Coordinates are T, molar density,
# and the two independent, unconstrained composition coordinates.
struct Jet
    value::Float64
    gradient::NTuple{4,Float64}
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0))

function seed(v::Real, coordinate::Int)
    return Jet(Float64(v), ntuple(i -> i == coordinate ? 1.0 : 0.0, 4))
end

Base.zero(::Jet) = Jet(0.0)
Base.:+(a::Jet, b::Jet) =
    Jet(a.value + b.value, ntuple(i -> a.gradient[i] + b.gradient[i], 4))
Base.:+(a::Jet, b::Real) = Jet(a.value + Float64(b), a.gradient)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.value, ntuple(i -> -a.gradient[i], 4))
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::Jet) = (-b) + a
Base.:*(a::Jet, b::Jet) =
    Jet(a.value * b.value,
        ntuple(i -> a.gradient[i] * b.value + a.value * b.gradient[i], 4))
Base.:*(a::Jet, b::Real) =
    Jet(a.value * Float64(b), ntuple(i -> a.gradient[i] * Float64(b), 4))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet, b::Jet)
    q = a.value / b.value
    return Jet(q, ntuple(i -> (a.gradient[i] - q * b.gradient[i]) / b.value, 4))
end

Base.:/(a::Jet, b::Real) = a * (1.0 / Float64(b))
Base.:/(a::Real, b::Jet) = Jet(a) / b

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    v = a.value^n
    multiplier = n * a.value^(n - 1)
    return Jet(v, ntuple(i -> multiplier * a.gradient[i], 4))
end

function Base.exp(a::Jet)
    v = exp(a.value)
    return Jet(v, ntuple(i -> v * a.gradient[i], 4))
end

Base.log(a::Jet) =
    Jet(log(a.value), ntuple(i -> a.gradient[i] / a.value, 4))
Base.log1p(a::Jet) =
    Jet(log1p(a.value), ntuple(i -> a.gradient[i] / (1.0 + a.value), 4))

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    pair_sigma3::Matrix{Float64}
    pair_epsilon::Matrix{Float64}
end

function _scalar(v, label; positive=false, nonnegative=false)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$label must be finite"))
    positive && z <= 0.0 && throw(ArgumentError("$label must be positive"))
    nonnegative && z < 0.0 && throw(ArgumentError("$label must be nonnegative"))
    return z
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function _composition(v, n)
    x = _vector(v, "composition")
    length(x) == n || throw(ArgumentError("composition length must be $n"))
    all(z -> z >= 0.0, x) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    total = sum(x)
    isfinite(total) && total > 0.0 ||
        throw(ArgumentError("composition must have a finite positive sum"))
    return x ./ total
end

function _model(m_input, sigma_input, epsilon_input, kij_input)
    m = _vector(m_input, "m")
    sigma = _vector(sigma_input, "sigma_A")
    epsilon = _vector(epsilon_input, "epsilon_K")
    n = length(m)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(sigma) == n && length(epsilon) == n ||
        throw(ArgumentError("component parameter lengths must agree"))
    for (label, values) in (("m", m), ("sigma_A", sigma), ("epsilon_K", epsilon))
        all(z -> z > 0.0, values) ||
            throw(ArgumentError("$label entries must be positive"))
    end

    kij_input isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij_input) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(z -> z isa Real, kij_input) ||
        throw(ArgumentError("kij entries must be real"))
    kij = Matrix{Float64}(kij_input)
    all(isfinite, kij) || throw(ArgumentError("kij entries must be finite"))

    for i in 1:n
        abs(kij[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kij[i, i] = 0.0
        for j in (i + 1):n
            scale = max(1.0, abs(kij[i, j]), abs(kij[j, i]))
            abs(kij[i, j] - kij[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * kij[i, j] + 0.5 * kij[j, i]
            kij[i, j] = average
            kij[j, i] = average
        end
    end

    pair_sigma3 = zeros(n, n)
    pair_epsilon = zeros(n, n)
    for i in 1:n, j in 1:n
        pair_sigma3[i, j] = (0.5 * sigma[i] + 0.5 * sigma[j])^3
        pair_epsilon[i, j] =
            sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
    end
    all(isfinite, pair_sigma3) && all(isfinite, pair_epsilon) ||
        throw(ArgumentError("derived pair parameters exceed Float64 range"))
    return Model(m, sigma, epsilon, kij, pair_sigma3, pair_epsilon)
end

function _masses(v, n)
    mw = _vector(v, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar mass length must be $n"))
    all(z -> z > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

function _diameters(T, model)
    return [
        model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in eachindex(model.m)
    ]
end

function _density_factor(T, x, model)
    d = _diameters(T, model)
    q3 = sum(x[i] * model.m[i] * d[i]^3 for i in eachindex(x))
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * q3
end

function _polynomial(eta, mbar, c0, c1, c2)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    result = zero(eta)
    for i in 7:-1:1
        coefficient = c0[i] + f1 * c1[i] + f2 * c2[i]
        result = result * eta + coefficient
    end
    return result
end

# Dimensionless residual Helmholtz energy a = Ares/(n R T).
# Compositions here are deliberately NOT renormalized: their derivatives
# must be taken without imposing sum(x)=1, as in Appendix A.
function _helmholtz(T, rho, x, model)
    n = length(model.m)
    d = _diameters(T, model)
    q0 = zero(T)
    q1 = zero(T)
    q2 = zero(T)
    q3 = zero(T)
    for i in 1:n
        xm = x[i] * model.m[i]
        q0 = q0 + xm
        q1 = q1 + xm * d[i]
        q2 = q2 + xm * d[i]^2
        q3 = q3 + xm * d[i]^3
    end

    mbar = q0
    number_density = NUMBER_DENSITY_FACTOR * rho
    eta = (pi / 6.0) * number_density * q3
    u = 1.0 - eta
    zeta2 = eta * q2 / q3

    # Algebraic form of A.6 without division by density or eta.
    # It retains the exact zero-density limit.
    size_ratio = q2^3 / (q0 * q3^2)
    ahs = 3.0 * eta * q1 * q2 / (q0 * q3 * u) +
          eta * size_ratio / u^2 +
          (size_ratio - 1.0) * log1p(-eta)

    ahc = mbar * ahs
    for i in 1:n
        contact_length = 0.5 * d[i]
        g = 1.0 / u +
            contact_length * 3.0 * zeta2 / u^2 +
            contact_length^2 * 2.0 * zeta2^2 / u^3
        ahc = ahc - x[i] * (model.m[i] - 1.0) * log(g)
    end

    integral1 = _polynomial(eta, mbar, A0, A1, A2)
    integral2 = _polynomial(eta, mbar, B0, B1, B2)
    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )

    sum1 = zero(T)
    sum2 = zero(T)
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * model.m[i] * model.m[j] *
                 model.pair_sigma3[i, j]
        reduced_energy = model.pair_epsilon[i, j] / T
        sum1 = sum1 + weight * reduced_energy
        sum2 = sum2 + weight * reduced_energy^2
    end

    adisp = -2.0 * pi * number_density * integral1 * sum1 -
            pi * number_density * mbar * c1 * integral2 * sum2
    return ahc + adisp
end

function _pressure_at(T, rho, x, model)
    a = _helmholtz(Jet(T), seed(rho, 2), x, model)
    Z = 1.0 + rho * a.gradient[2]
    P = R * T * rho * Z
    return (P=P, Z=Z, a=a.value)
end

function _derivatives(T, rho, x, model)
    xd = [seed(x[i], i + 2) for i in eachindex(x)]
    a = _helmholtz(seed(T, 1), seed(rho, 2), xd, model)
    Z = 1.0 + rho * a.gradient[2]
    P = R * T * rho * Z
    ax = [a.gradient[i + 2] for i in eachindex(x)]
    average_ax = dot(x, ax)
    mu = [a.value + Z - 1.0 + ax[i] - average_ax for i in eachindex(x)]
    return (
        a=a.value, aT=a.gradient[1], arho=a.gradient[2],
        ax=ax, mu=mu, Z=Z, P=P,
    )
end

function _mechanically_stable(T, rho, x, model)
    factor = _density_factor(T, x, model)
    upper_rho = ETA_MAX / factor
    h = min(max(rho * 2.0e-5, 64.0 * eps(rho)),
            0.25 * rho, 0.25 * (upper_rho - rho))
    h > 0.0 && isfinite(h) || return false
    pplus = _pressure_at(T, rho + h, x, model).P
    pminus = _pressure_at(T, rho - h, x, model).P
    slope = (pplus - pminus) / (2.0 * h)
    return isfinite(slope) && slope > 0.0
end

function _bisect_pressure(T, Ptarget, x, model, factor, left, right)
    fleft = _pressure_at(T, left / factor, x, model).P - Ptarget
    fright = _pressure_at(T, right / factor, x, model).P - Ptarget
    fleft == 0.0 && return left
    fright == 0.0 && return right
    signbit(fleft) != signbit(fright) || return NaN

    midpoint = 0.5 * (left + right)
    for iteration in 1:110
        midpoint = 0.5 * (left + right)
        fmid = _pressure_at(T, midpoint / factor, x, model).P - Ptarget
        isfinite(fmid) || return NaN
        abs(fmid) <= Ptarget * 2.0e-12 && return midpoint
        (midpoint == left || midpoint == right) && return midpoint
        if signbit(fmid) == signbit(fleft)
            left = midpoint
            fleft = fmid
        else
            right = midpoint
        end
    end
    return midpoint
end

# Scan both logarithmic and linear packing-fraction grids to bracket
# pressure roots. Only roots with positive isothermal slope are retained.
function _density_roots(T, Ptarget, x, model)
    factor = _density_factor(T, x, model)
    isfinite(factor) && factor > 0.0 || return Float64[]
    ideal_eta = Ptarget * factor / (R * T)
    isfinite(ideal_eta) || return Float64[]
    lower_eta = clamp(ideal_eta * 1.0e-6, 1.0e-300, 1.0e-10)
    grid = vcat(
        [0.0],
        exp.(range(log(lower_eta), log(0.03); length=180)),
        collect(range(0.03, ETA_MAX; length=1000)),
    )
    roots = Float64[]
    previous_eta = grid[1]
    previous_f = -Ptarget

    for eta in grid[2:end]
        f = _pressure_at(T, eta / factor, x, model).P - Ptarget
        if isfinite(f) && isfinite(previous_f)
            root_eta = NaN
            if f == 0.0
                root_eta = eta
            elseif previous_f == 0.0
                root_eta = previous_eta
            elseif signbit(f) != signbit(previous_f)
                root_eta = _bisect_pressure(
                    T, Ptarget, x, model, factor, previous_eta, eta,
                )
            end
            if isfinite(root_eta) && root_eta > 0.0
                rho = root_eta / factor
                calculated = _pressure_at(T, rho, x, model)
                residual = abs(calculated.P - Ptarget) / Ptarget
                if residual <= 1.0e-8 &&
                   _mechanically_stable(T, rho, x, model) &&
                   all(r -> abs(r - rho) > 1.0e-7 * max(r, rho), roots)
                    push!(roots, rho)
                end
            end
        end
        previous_eta = eta
        previous_f = f
    end
    sort!(roots)
    return roots
end

function _failed_state(n, P, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, P_Pa=P,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), phi=fill(NaN, n),
        converged=false, pressure_residual=Inf, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density.
Returns P_Pa, total Z, Ares_J_mol, and converged. Zero density is allowed.
A negative calculated pressure can occur on an unstable isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x_input,
                           m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "temperature"; positive=true)
    rho = _scalar(rho_mol_m3, "molar density"; nonnegative=true)
    model = _model(m, sigma_A, epsilon_K, kij)
    x = _composition(x_input, length(model.m))
    eta = rho * _density_factor(T, x, model)
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(rho, "density reaches or exceeds segment close packing"))
    result = _pressure_at(T, rho, x, model)
    finite = all(isfinite, (result.P, result.Z, result.a))
    return (
        P_Pa=result.P, Z=result.Z, Ares_J_mol=R * T * result.a,
        converged=finite, eta=eta,
        message=finite ? "evaluated" : "nonfinite EOS evaluation",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. phase is "vapor", "liquid", or "stable".
The first two select the lowest/highest mechanically stable density root.
"stable" selects the root with minimum homogeneous molar Gibbs energy.

Sres_J_mol_K uses the fixed-density entropy convention of the supplied
public reference. Sres_TP_J_mol_K adds R*log(Z), giving Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x_input, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "temperature"; positive=true)
    P = _scalar(P_Pa, "pressure"; positive=true)
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_input, n)
    mw = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, x, model)
    isempty(roots) &&
        return _failed_state(n, P, "no mechanically stable pressure root found")

    rho = first(roots)
    if phase_name == "liquid"
        rho = last(roots)
    elseif phase_name == "stable"
        best_g = Inf
        for candidate in roots
            point = _pressure_at(T, candidate, x, model)
            if point.Z > 0.0
                reduced_g = point.a + point.Z - 1.0 - log(point.Z)
                if reduced_g < best_g
                    best_g = reduced_g
                    rho = candidate
                end
            end
        end
        isfinite(best_g) ||
            return _failed_state(n, P, "no finite Gibbs-energy root found")
    end

    point = _derivatives(T, rho, x, model)
    point.Z > 0.0 ||
        return _failed_state(n, P, "selected root has nonpositive Z")
    lnZ = log(point.Z)
    lnphi = point.mu .- lnZ
    Ares = R * T * point.a
    Hres = R * T * (-T * point.aT + point.Z - 1.0)
    Sres_density = R * (-T * point.aT - point.a)
    Sres_pressure = Sres_density + R * lnZ
    Gres = R * T * (point.a + point.Z - 1.0 - lnZ)
    residual = abs(point.P - P) / P

    finite = all(isfinite, (
        rho, point.Z, Ares, Hres, Sres_density, Sres_pressure, Gres,
    )) && all(isfinite, lnphi)
    if !finite || residual > 1.0e-8
        return _failed_state(n, P, "state failed finite-value or pressure checks")
    end

    return (
        rho_mol_m3=rho, rho_kg_m3=rho * dot(x, mw) * 1.0e-3,
        Z=point.Z, P_Pa=point.P,
        Ares_J_mol=Ares, Hres_J_mol=Hres,
        Sres_J_mol_K=Sres_density, Sres_TP_J_mol_K=Sres_pressure,
        Gres_J_mol=Gres, lnphi=lnphi, phi=exp.(lnphi),
        converged=true, pressure_residual=residual,
        density_roots_mol_m3=roots, phase=phase_name,
        message="converged",
    )
end

# Stable two-component logistic representation, preserving the small
# component separately even when the large component rounds to one.
function _binary_fraction(z)
    if z >= 0.0
        t = exp(-z)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(z)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

# Coexistence is solved directly in the density variables. The residual
# uses ideal chemical potentials log(rho*x) plus the residual chemical
# potential. Thus trial iterates need not have positive pressure or Z.
function _bubble_data(w, T, x, model, active)
    all(isfinite, w) || return nothing
    abs(w[1]) < 700.0 && abs(w[2]) < 700.0 || return nothing
    if active == 0
        abs(w[3]) < 700.0 || return nothing
    end

    rhoL = exp(w[1])
    rhoV = exp(w[2])
    rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
    y = active == 0 ? _binary_fraction(w[3]) : copy(x)
    all(z -> z > 0.0, y) || active != 0 || return nothing

    etaL = rhoL * _density_factor(T, x, model)
    etaV = rhoV * _density_factor(T, y, model)
    isfinite(etaL) && isfinite(etaV) || return nothing
    0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing

    liquid = _derivatives(T, rhoL, x, model)
    vapor = _derivatives(T, rhoV, y, model)
    all(isfinite, (liquid.P, vapor.P, liquid.a, vapor.a)) || return nothing
    all(isfinite, liquid.mu) && all(isfinite, vapor.mu) || return nothing

    scale = R * T * sqrt(rhoL) * sqrt(rhoV)
    residual = Float64[(liquid.P - vapor.P) / scale]
    if active == 0
        for i in 1:2
            push!(residual,
                log(rhoL / rhoV) + log(x[i]) - log(y[i]) +
                liquid.mu[i] - vapor.mu[i])
        end
    else
        push!(residual,
            log(rhoL / rhoV) + liquid.mu[active] - vapor.mu[active])
    end
    all(isfinite, residual) || return nothing
    return (
        residual=residual, rhoL=rhoL, rhoV=rhoV, y=y,
        liquid=liquid, vapor=vapor,
    )
end

function _newton(residual_function, initial; maxiter=100, tolerance=1.0e-9)
    w = copy(initial)
    n = length(w)
    for iteration in 1:maxiter
        residual = residual_function(w)
        residual === nothing && return (w, false, iteration)
        maximum(abs, residual) <= tolerance && return (w, true, iteration)

        J = zeros(n, n)
        for j in 1:n
            h = 1.0e-5
            plus = copy(w)
            minus = copy(w)
            plus[j] += h
            minus[j] -= h
            fp = residual_function(plus)
            fm = residual_function(minus)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp - fm) / (2.0 * h)
            elseif fp !== nothing
                J[:, j] = (fp - residual) / h
            elseif fm !== nothing
                J[:, j] = (residual - fm) / h
            else
                return (w, false, iteration)
            end
        end
        all(isfinite, J) || return (w, false, iteration)

        oldcost = sum(abs2, residual)
        isfinite(oldcost) || return (w, false, iteration)
        accepted = false
        regularization_scale = max(1.0, sum(abs2, J))

        for damping in (0.0, 1.0e-7, 1.0e-5, 1.0e-3, 0.1)
            direction = try
                if damping == 0.0
                    -(J \ residual)
                else
                    -((transpose(J) * J +
                       damping * regularization_scale * I) \
                      (transpose(J) * residual))
                end
            catch
                nothing
            end
            direction === nothing && continue
            all(isfinite, direction) || continue
            largest = maximum(abs, direction)
            largest > 1.5 && (direction *= 1.5 / largest)

            alpha = 1.0
            for backtrack in 1:24
                trial = w + alpha * direction
                trial_residual = residual_function(trial)
                if trial_residual !== nothing
                    trialcost = sum(abs2, trial_residual)
                    if isfinite(trialcost) &&
                       trialcost < oldcost * (1.0 - 1.0e-4 * alpha)
                        w = trial
                        accepted = true
                        break
                    end
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return (w, false, iteration)
    end
    residual = residual_function(w)
    success = residual !== nothing && maximum(abs, residual) <= tolerance
    return (w, success, maxiter)
end

# General parameter-based starting estimates only. These estimates are
# never used in reported thermodynamic results.
function _bubble_guess(T, x, model)
    n = length(x)
    log_estimated_pressure = zeros(n)
    for i in 1:n
        estimated_tc = model.epsilon[i] * (0.75 + 0.53 * model.m[i])
        dc = model.sigma[i] *
             (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / estimated_tc))
        fc = (pi / 6.0) * NUMBER_DENSITY_FACTOR * model.m[i] * dc^3
        estimated_pc = 0.28 * R * estimated_tc * 0.13 / fc
        log_estimated_pressure[i] =
            log(estimated_pc) + clamp(5.0 * (1.0 - estimated_tc / T), -80.0, 40.0)
    end

    positive = findall(z -> z > 0.0, x)
    contributions = [log(x[i]) + log_estimated_pressure[i] for i in positive]
    maximum_contribution = maximum(contributions)
    logP = maximum_contribution +
           log(sum(exp(z - maximum_contribution) for z in contributions))
    Pguess = exp(clamp(logP, -650.0, 650.0))
    logit_guess = n == 2 && length(positive) == 2 ?
        log(x[1]) - log(x[2]) +
        log_estimated_pressure[1] - log_estimated_pressure[2] : 0.0
    return (P=Pguess, logit=clamp(logit_guess, -650.0, 650.0))
end

function _failed_bubble(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, pressure_residual_liquid=Inf,
        pressure_residual_vapor=Inf, fugacity_residual=Inf,
        message=message,
    )
end

function _finish_bubble(w, T, x, model, active, iterations)
    data = _bubble_data(w, T, x, model, active)
    data === nothing && return nothing
    PL = data.liquid.P
    PV = data.vapor.P
    PL > 0.0 && PV > 0.0 || return nothing
    data.liquid.Z > 0.0 && data.vapor.Z > 0.0 || return nothing
    P = 0.5 * PL + 0.5 * PV
    pressure_error = abs(PL - PV) / P
    fugacity_error = maximum(abs, data.residual[2:end])
    pressure_error <= 1.0e-7 && fugacity_error <= 1.0e-8 || return nothing
    _mechanically_stable(T, data.rhoL, x, model) || return nothing
    _mechanically_stable(T, data.rhoV, data.y, model) || return nothing

    # Confirm that the solution lies on the specified liquid and vapor
    # branches rather than a pair of intermediate pressure roots.
    liquid_roots = _density_roots(T, P, x, model)
    vapor_roots = _density_roots(T, P, data.y, model)
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    abs(data.rhoL - last(liquid_roots)) / data.rhoL <= 1.0e-6 ||
        return nothing
    abs(data.rhoV - first(vapor_roots)) / data.rhoV <= 1.0e-6 ||
        return nothing

    lnphiL = data.liquid.mu .- log(data.liquid.Z)
    lnphiV = data.vapor.mu .- log(data.vapor.Z)
    return (
        P_Pa=P, y_vapor=data.y,
        rho_liquid_mol_m3=data.rhoL, rho_vapor_mol_m3=data.rhoV,
        converged=true,
        pressure_residual_liquid=abs(PL - P) / P,
        pressure_residual_vapor=abs(PV - P) / P,
        fugacity_residual=fugacity_error,
        lnphi_liquid=lnphiL, lnphi_vapor=lnphiV,
        iterations=iterations, message="converged",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point from equality of pressure and
component fugacities. Both phase densities and vapor composition are
unknowns. Pure compositions, including binary endpoints, use a two-density
saturation solve. Returns converged=false if no verified solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "temperature"; positive=true)
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)

    positive = findall(z -> z > 0.0, x)
    active = length(positive) == 1 ? first(positive) : 0
    guess = _bubble_guess(T, x, model)
    liquid_factor = _density_factor(T, x, model)
    isfinite(liquid_factor) && liquid_factor > 0.0 ||
        return _failed_bubble(n, "invalid derived density scale")

    residual_function = function (w)
        data = _bubble_data(w, T, x, model, active)
        return data === nothing ? nothing : data.residual
    end

    shifts = active == 0 ? (0.0, -0.75, 0.75) : (0.0,)
    for shift in shifts
        logit = clamp(guess.logit + shift, -650.0, 650.0)
        initial_y = active == 0 ? _binary_fraction(logit) : copy(x)
        vapor_factor = _density_factor(T, initial_y, model)
        isfinite(vapor_factor) && vapor_factor > 0.0 || continue

        for pressure_multiplier in (1.0, 0.5, 2.0, 0.2, 5.0)
            for initial_eta in (0.40, 0.30, 0.50, 0.22, 0.58)
                rhoL = initial_eta / liquid_factor
                rhoV = min(
                    guess.P * pressure_multiplier / (R * T),
                    0.35 * rhoL,
                    0.15 / vapor_factor,
                )
                isfinite(rhoL) && isfinite(rhoV) &&
                    rhoL > rhoV > 0.0 || continue
                initial = active == 0 ?
                    [log(rhoL), log(rhoV), logit] :
                    [log(rhoL), log(rhoV)]
                w, success, iterations = _newton(residual_function, initial)
                if success
                    result = _finish_bubble(w, T, x, model, active, iterations)
                    result !== nothing && return result
                end
            end
        end
    end
    return _failed_bubble(
        n, "no distinct, mechanically stable coexistence solution verified",
    )
end

end