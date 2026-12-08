module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError
export R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# First derivatives in all coordinates, plus the second derivative in
# coordinate 1. Coordinate 1 is density; other coordinates are T and x.
# The small tuples avoid a dependency on an automatic differentiation package.
struct Jet{N}
    value::Float64
    gradient::NTuple{N,Float64}
    second::Float64
end

function seed(value::Real, ::Val{N}, coordinate::Int) where {N}
    Jet{N}(Float64(value),
           ntuple(i -> i == coordinate ? 1.0 : 0.0, N), 0.0)
end

function Base.:+(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.value + b.value,
           ntuple(i -> a.gradient[i] + b.gradient[i], N),
           a.second + b.second)
end

function Base.:+(a::Jet{N}, b::Real) where {N}
    Jet{N}(a.value + Float64(b), a.gradient, a.second)
end

Base.:+(a::Real, b::Jet) = b + a

function Base.:-(a::Jet{N}) where {N}
    Jet{N}(-a.value, ntuple(i -> -a.gradient[i], N), -a.second)
end

Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

function Base.:*(a::Jet{N}, b::Jet{N}) where {N}
    Jet{N}(a.value * b.value,
           ntuple(i -> a.gradient[i] * b.value +
                       a.value * b.gradient[i], N),
           a.second * b.value +
           2.0 * a.gradient[1] * b.gradient[1] +
           a.value * b.second)
end

function Base.:*(a::Jet{N}, b::Real) where {N}
    c = Float64(b)
    Jet{N}(a.value * c,
           ntuple(i -> a.gradient[i] * c, N), a.second * c)
end

Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet{N}) where {N}
    v = a.value
    Jet{N}(1.0 / v,
           ntuple(i -> -a.gradient[i] / v^2, N),
           2.0 * a.gradient[1]^2 / v^3 - a.second / v^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * (1.0 / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet{N}, n::Integer) where {N}
    n == 0 && return Jet{N}(1.0, ntuple(_ -> 0.0, N), 0.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    v = a.value
    first = n * v^(n - 1)
    second = n * (n - 1) * v^(n - 2)
    Jet{N}(v^n, ntuple(i -> first * a.gradient[i], N),
           first * a.second + second * a.gradient[1]^2)
end

function Base.exp(a::Jet{N}) where {N}
    v = exp(a.value)
    Jet{N}(v, ntuple(i -> v * a.gradient[i], N),
           v * (a.second + a.gradient[1]^2))
end

function Base.log1p(a::Jet{N}) where {N}
    d = 1.0 + a.value
    Jet{N}(log1p(a.value),
           ntuple(i -> a.gradient[i] / d, N),
           a.second / d - a.gradient[1]^2 / d^2)
end

# Full-precision coefficients retained from PERTPAR in the supplied source.
# Each row contains coefficients for 1, (mbar-1)/mbar, and
# (mbar-1)(mbar-2)/mbar^2, respectively.
const A_COEFFICIENTS = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991,  0.18605311591713,  0.45278428063920),
    (2.68613478913903, -2.50300472586548,  0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B_COEFFICIENTS = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2, 0.34975477607218 * 2,
     -0.12787874908050 * 2),
    (-1.33419498282114 * 3, 1.29752244631769 * 3,
     -3.05195205099107 * 3),
    (-5.25089420371162 * 4, -4.30386791194303 * 4,
     5.16051899359931 * 4),
    (5.37112827253230 * 5, 38.5344528930499 * 5,
     -7.76088601041257 * 5),
    (34.4252230677698 * 6, -26.9710769414608 * 6,
     15.6044623461691 * 6),
    (-50.8003365888685 * 7, -23.6010990650801 * 7,
     -4.23812936930675 * 7)
)

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    value = Float64(v)
    isfinite(value) && value > 0.0 ||
        throw(DomainError(v, "$name must be finite and positive"))
    value
end

function finite_vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    result
end

function inputs(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    temperature = positive_scalar(T, "temperature")
    composition = finite_vector(x, "x")
    segments = finite_vector(m, "m")
    diameters = finite_vector(sigma, "sigma_A")
    energies = finite_vector(epsilon, "epsilon_K")
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(segments) == length(diameters) == length(energies) == n ||
        throw(ArgumentError("all parameter vectors must have length $n"))
    all(t -> t >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total
    all(t -> t > 0.0, segments) ||
        throw(DomainError(m, "segment numbers must be positive"))
    all(t -> t > 0.0, diameters) ||
        throw(DomainError(sigma, "segment diameters must be positive"))
    all(t -> t >= 0.0, energies) ||
        throw(DomainError(epsilon, "segment energies must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (K[i, j] + K[j, i]) / 2.0
            K[i, j] = average
            K[j, i] = average
        end
    end
    mass = nothing
    if molar_mass !== nothing
        mass = finite_vector(molar_mass, "molar_mass_g_mol")
        length(mass) == n ||
            throw(ArgumentError("molar masses must have length $n"))
        all(t -> t > 0.0, mass) ||
            throw(DomainError(molar_mass, "molar masses must be positive"))
    end
    (T=temperature, x=composition, m=segments, sigma=diameters,
     epsilon=energies, kij=K, mass=mass)
end

# This routine deliberately does not normalize x. The unconstrained
# composition derivatives required by Appendix A are taken before imposing
# sum(x) == 1 in the chemical-potential formula.
function prepare(T, x, m, sigma, epsilon, K)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mbar = 0.0
    for i in 1:n
        mbar += x[i] * m[i]
    end
    c = ntuple(4) do k
        accumulator = 0.0
        for i in 1:n
            accumulator += x[i] * m[i] * d[i]^(k - 1)
        end
        (pi / 6.0) * accumulator
    end
    r1 = 1.0 - 1.0 / mbar
    r2 = r1 * (1.0 - 2.0 / mbar)
    a = ntuple(i -> A_COEFFICIENTS[i][1] +
                   r1 * A_COEFFICIENTS[i][2] +
                   r2 * A_COEFFICIENTS[i][3], 7)
    b = ntuple(i -> B_COEFFICIENTS[i][1] +
                   r1 * B_COEFFICIENTS[i][2] +
                   r2 * B_COEFFICIENTS[i][3], 7)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (sigma[i] + sigma[j]) / 2.0
        energyij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - K[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        u = energyij / T
        order1 += weight * u
        order2 += weight * u^2
    end
    (T=T, x=x, m=m, d=d, c=c, mbar=mbar,
     a=a, b=b, order1=order1, order2=order2)
end

prepare(data) = prepare(data.T, data.x, data.m, data.sigma,
                        data.epsilon, data.kij)

function polynomial(coefficients, eta)
    result = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        result = result * eta + coefficients[i]
    end
    result
end

# Reduced molecular residual Helmholtz energy Ares/(N k T).
# rho is molecular number density in angstrom^-3.
function helmholtz(q, rho)
    c0, c1, c2, c3 = q.c
    eta = rho * c3
    u = 1.0 - eta
    z2 = rho * c2

    # A.6 rewritten with density-independent moment ratios, removing
    # apparent 0/0 singularities at zero density.
    ahs = 3.0 * rho * c1 * c2 / (c0 * u) +
          rho * c2^3 / (c0 * c3 * u^2) +
          (c2^3 / (c0 * c3^2) - 1.0) * log1p(-eta)

    ahc = q.mbar * ahs
    for i in eachindex(q.x)
        h = q.d[i] / 2.0
        gminus1 = eta / u + 3.0 * h * z2 / u^2 +
                  2.0 * (h * z2)^2 / u^3
        ahc -= q.x[i] * (q.m[i] - 1.0) * log1p(gminus1)
    end

    I1 = polynomial(q.a, eta)
    I2 = polynomial(q.b, eta)
    # Corrected A.11: the complete bracket is raised to power -1.
    C1 = inv(1.0 + q.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - q.mbar) *
             (20.0 * eta - 27.0 * eta^2 +
              12.0 * eta^3 - 2.0 * eta^4) /
             (u * (2.0 - eta))^2)
    adisp = -2.0 * pi * rho * I1 * q.order1 -
            pi * rho * q.mbar * C1 * I2 * q.order2
    ahc + adisp
end

function at_eta(q, eta::Float64)
    a = helmholtz(q, seed(eta, Val(1), 1) / q.c[4])
    Z = 1.0 + eta * a.gradient[1]
    density_scale = 1.0 / (q.c[4] * NUMBER_DENSITY_FACTOR)
    rho = eta * density_scale
    P = R * q.T * rho * Z
    dp = R * q.T * density_scale *
         (1.0 + 2.0 * eta * a.gradient[1] + eta^2 * a.second)
    (eta=eta, rho=rho, a=a.value, Z=Z, P=P, dp=dp)
end

function raw_properties(data, rho_mol::Float64)
    n = length(data.x)
    coordinates = Val(n + 2)
    rho_number = rho_mol * NUMBER_DENSITY_FACTOR
    density = seed(rho_number, coordinates, 1)
    temperature = seed(data.T, coordinates, 2)
    composition = [seed(data.x[i], coordinates, i + 2) for i in 1:n]
    q = prepare(temperature, composition, data.m, data.sigma,
                data.epsilon, data.kij)
    a = helmholtz(q, density)
    Z = 1.0 + rho_number * a.gradient[1]
    ax = [a.gradient[i + 2] for i in 1:n]
    weighted = sum(data.x[i] * ax[i] for i in 1:n)
    mu = [a.value + Z - 1.0 + ax[i] - weighted for i in 1:n]
    P = R * data.T * rho_mol * Z
    dp_drho = R * data.T *
              (1.0 + 2.0 * rho_number * a.gradient[1] +
               rho_number^2 * a.second)
    (a=a.value, aT=a.gradient[2], Z=Z, P=P,
     mu=mu, dp_drho=dp_drho)
end

pressure_tolerance(P) = max(2.0e-7, 2.0e-9 * abs(P))

function distinct_sorted(values; tolerance=1.0e-11)
    sorted = sort(Float64.(collect(values)))
    result = Float64[]
    for value in sorted
        if isempty(result) || abs(value - result[end]) > tolerance
            push!(result, value)
        end
    end
    result
end

function slope_zero(q, lo, hi, flo, fhi)
    for _ in 1:75
        mid = (lo + hi) / 2.0
        fm = at_eta(q, mid).dp
        isfinite(fm) || return nothing
        if fm == 0.0 || hi - lo < 2.0e-13
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    (lo + hi) / 2.0
end

# Find spinodals to partition the density range into monotone intervals.
# A logarithmic dilute grid supplements the uniform dense grid.
function density_curve(q)
    grid = Float64[0.0]
    for j in 0:95
        push!(grid, 10.0^(-14.0 +
                         j * (log10(0.02) + 14.0) / 95.0))
    end
    for j in 1:896
        push!(grid, 0.02 + (ETA_MAX - 0.02) * j / 896.0)
    end
    sort!(grid)
    turns = Float64[]
    previous_eta = grid[1]
    previous = at_eta(q, previous_eta).dp
    for eta in grid[2:end]
        current = at_eta(q, eta).dp
        if isfinite(previous) && isfinite(current)
            if previous == 0.0 && previous_eta > 0.0
                push!(turns, previous_eta)
            elseif current == 0.0
                push!(turns, eta)
            elseif signbit(previous) != signbit(current)
                turn = slope_zero(q, previous_eta, eta, previous, current)
                turn !== nothing && push!(turns, turn)
            end
        end
        previous_eta = eta
        previous = current
    end
    distinct_sorted(vcat(0.0, turns, ETA_MAX))
end

function pressure_root(q, P, lo, hi, flo, fhi)
    eta = lo + (hi - lo) * (-flo) / (fhi - flo)
    if !isfinite(eta) || !(lo < eta < hi)
        eta = (lo + hi) / 2.0
    end
    best = nothing
    best_error = Inf
    for _ in 1:140
        state = at_eta(q, eta)
        f = state.P - P
        if !isfinite(f)
            return nothing
        end
        if abs(f) < best_error
            best = state
            best_error = abs(f)
        end
        if abs(f) <= max(1.0e-8, 2.0e-11 * P)
            return state
        end
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        next_eta = eta - f / state.dp
        if !isfinite(next_eta) || !(lo < next_eta < hi)
            next_eta = (lo + hi) / 2.0
        end
        if next_eta == eta || next_eta == lo || next_eta == hi
            break
        end
        eta = next_eta
    end
    best_error <= pressure_tolerance(P) ? best : nothing
end

function density_roots(q, P, curve=density_curve(q))
    roots = NamedTuple[]
    for i in 1:(length(curve) - 1)
        lo, hi = curve[i], curve[i + 1]
        left, right = at_eta(q, lo), at_eta(q, hi)
        flo, fhi = left.P - P, right.P - P
        isfinite(flo) && isfinite(fhi) || continue
        for state in (left, right)
            if state.rho > 0.0 && state.dp > 0.0 && state.Z > 0.0 &&
               abs(state.P - P) <= pressure_tolerance(P)
                push!(roots, state)
            end
        end
        if flo != 0.0 && fhi != 0.0 && signbit(flo) != signbit(fhi)
            state = pressure_root(q, P, lo, hi, flo, fhi)
            if state !== nothing && state.rho > 0.0 &&
               state.dp > 0.0 && state.Z > 0.0 &&
               isfinite(state.a)
                push!(roots, state)
            end
        end
    end
    sort!(roots; by=s -> s.eta)
    result = NamedTuple[]
    for root in roots
        if isempty(result) || abs(root.eta - result[end].eta) > 1.0e-10
            push!(result, root)
        elseif abs(root.P - P) < abs(result[end].P - P)
            result[end] = root
        end
    end
    result
end

function select_root(q, P, phase, curve=density_curve(q))
    roots = density_roots(q, P, curve)
    isempty(roots) &&
        throw(ConvergenceError(
            "No mechanically stable density root was resolved below the " *
            "close-packing limit at the requested temperature and pressure."))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    g = [s.a + s.Z - 1.0 - log(s.Z) for s in roots]
    roots[argmin(g)]
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Density zero is
allowed. Packing fractions at or above pi/(3sqrt(2)) are rejected.
`Z` includes the ideal-gas contribution.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    data = inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("density must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho_mol_m3, "density must be finite and nonnegative"))
    q = prepare(data)
    eta = rho * NUMBER_DENSITY_FACTOR * q.c[4]
    eta < ETA_MAX ||
        throw(DomainError(rho, "density reaches the close-packing limit"))
    state = at_eta(q, eta)
    good = all(isfinite, (state.P, state.Z, state.a, state.dp))
    (P_Pa=state.P, Z=state.Z, Ares_J_mol=R * data.T * state.a,
     converged=good, eta=eta,
     dP_drho_Pa_m3_mol=state.dp * q.c[4] * NUMBER_DENSITY_FACTOR,
     mechanically_stable=good && state.dp > 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Resolve a homogeneous density root and return residual thermodynamic
properties. `phase` is "stable", "vapor", or "liquid".

`Sres_J_mol_K` uses a same-temperature, same-density ideal-gas reference,
matching the supplied public entropy values. `Sres_TP_J_mol_K` uses a
same-temperature, same-pressure ideal-gas reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    data = inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                  molar_mass=molar_mass_g_mol)
    P = positive_scalar(P_Pa, "pressure")
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    requested_phase = String(phase)
    requested_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = prepare(data)
    root = select_root(q, P, requested_phase)
    raw = raw_properties(data, root.rho)
    raw.Z > 0.0 ||
        throw(ConvergenceError("Resolved state has nonpositive compressibility"))
    lnZ = log(raw.Z)
    lnphi = [mu - lnZ for mu in raw.mu]
    A = R * data.T * raw.a
    H = R * data.T * (-data.T * raw.aT + raw.Z - 1.0)
    S_VT = R * (-data.T * raw.aT - raw.a)
    S_TP = S_VT + R * lnZ
    G = R * data.T * (raw.a + raw.Z - 1.0 - lnZ)
    mass_density = root.rho * sum(data.x .* data.mass) * 1.0e-3
    good = all(isfinite, (root.rho, raw.Z, A, H, S_VT, S_TP, G)) &&
           all(isfinite, lnphi) &&
           abs(raw.P - P) <= pressure_tolerance(P)
    (rho_mol_m3=root.rho, rho_mass_kg_m3=mass_density,
     Z=raw.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S_VT,
     Sres_TP_J_mol_K=S_TP, Gres_J_mol=G, lnphi=lnphi,
     converged=good, eta=root.eta, P_calculated_Pa=raw.P,
     phase=requested_phase)
end

g_reduced(state) = state.a + state.Z - 1.0 - log(state.Z)

function coexistence_difference(q, P, curve)
    roots = density_roots(q, P, curve)
    length(roots) >= 2 || return nothing
    vapor, liquid = first(roots), last(roots)
    liquid.eta - vapor.eta > 1.0e-8 || return nothing
    (difference=g_reduced(liquid) - g_reduced(vapor),
     vapor=vapor, liquid=liquid)
end

# Pure saturation is also used for binary endpoint compositions. Its
# pressure interval is obtained from the EOS spinodals, not a correlation.
function pure_saturation(q)
    curve = density_curve(q)
    length(curve) >= 4 || return nothing
    for i in 2:(length(curve) - 2)
        slope_before = at_eta(q, (curve[i - 1] + curve[i]) / 2.0).dp
        slope_between = at_eta(q, (curve[i] + curve[i + 1]) / 2.0).dp
        slope_after = at_eta(q, (curve[i + 1] + curve[i + 2]) / 2.0).dp
        slope_before > 0.0 && slope_between < 0.0 &&
            slope_after > 0.0 || continue
        pmax = at_eta(q, curve[i]).P
        pmin = at_eta(q, curve[i + 1]).P
        pmax > max(pmin, 0.0) || continue
        span = pmax - max(pmin, 0.0)
        hi = pmax - span * 1.0e-9
        lo = pmin > 0.0 ? pmin + span * 1.0e-9 :
             max(pmax * 1.0e-12, 1.0e-150)
        lower = coexistence_difference(q, lo, curve)
        if pmin <= 0.0
            for _ in 1:40
                lower !== nothing && lower.difference > 0.0 && break
                lo *= 0.1
                lower = coexistence_difference(q, lo, curve)
            end
        end
        upper = coexistence_difference(q, hi, curve)
        lower !== nothing && upper !== nothing || continue
        lower.difference >= 0.0 && upper.difference <= 0.0 || continue
        loglo, loghi = log(lo), log(hi)
        for _ in 1:100
            logp = (loglo + loghi) / 2.0
            P = exp(logp)
            middle = coexistence_difference(q, P, curve)
            middle === nothing && break
            if abs(middle.difference) <= 1.0e-11 ||
               loghi - loglo <= 1.0e-10
                return (P=P, liquid=middle.liquid, vapor=middle.vapor)
            end
            if middle.difference > 0.0
                loglo = logp
            else
                loghi = logp
            end
        end
    end
    nothing
end

function sigmoid(z)
    if z >= 0.0
        1.0 / (1.0 + exp(-z))
    else
        e = exp(z)
        e / (1.0 + e)
    end
end

function logit(p)
    p = clamp(p, 1.0e-26, 1.0 - 2.0e-16)
    log(p) - log1p(-p)
end

function logsumexp(values)
    largest = maximum(values)
    largest + log(sum(exp(v - largest) for v in values))
end

# Bubble unknowns are liquid packing fraction, the ratio etaV/etaL,
# and vapor composition. Logistic coordinates maintain admissible bounds.
#
# At fixed T, log(f_i/(RT)) = log(x_i) + log(rho_mol) + mu_i^res/(RT).
# This expression avoids log(Z) during iterations with negative EOS pressure.
function bubble_residual(data, qliquid, z, pressure_scale)
    etaL = ETA_MAX * sigmoid(z[1])
    etaV = etaL * sigmoid(z[2])
    y1 = sigmoid(z[3])
    y = [y1, 1.0 - y1]
    rhoL = etaL / (qliquid.c[4] * NUMBER_DENSITY_FACTOR)
    vapor_data = merge(data, (x=y,))
    qvapor = prepare(vapor_data)
    rhoV = etaV / (qvapor.c[4] * NUMBER_DENSITY_FACTOR)
    rhoL > 0.0 && rhoV > 0.0 && 0.0 < y1 < 1.0 || return nothing
    liquid = raw_properties(data, rhoL)
    vapor = raw_properties(vapor_data, rhoV)
    residual = Float64[
        (liquid.P - vapor.P) / pressure_scale,
        log(data.x[1]) + log(rhoL) + liquid.mu[1] -
        log(y[1]) - log(rhoV) - vapor.mu[1],
        log(data.x[2]) + log(rhoL) + liquid.mu[2] -
        log(y[2]) - log(rhoV) - vapor.mu[2]
    ]
    all(isfinite, residual) || return nothing
    information = (etaL=etaL, etaV=etaV, y=y, rhoL=rhoL, rhoV=rhoV,
                   liquid=liquid, vapor=vapor, qvapor=qvapor)
    residual, information
end

function validate_bubble(data, qliquid, info)
    L, V = info.liquid, info.vapor
    L.P > 0.0 && V.P > 0.0 &&
        L.dp_drho > 0.0 && V.dp_drho > 0.0 || return false
    # Reject collapse to the homogeneous solution, including near-critical
    # numerical degeneracy. Unresolved critical bubbles report failure.
    info.etaL - info.etaV > 1.0e-4 ||
        abs(data.x[1] - info.y[1]) > 1.0e-4 || return false
    P = (L.P + V.P) / 2.0
    try
        rootL = select_root(qliquid, P, "liquid")
        rootV = select_root(info.qvapor, P, "vapor")
        return abs(rootL.rho - info.rhoL) <=
                   2.0e-5 * max(info.rhoL, 1.0) &&
               abs(rootV.rho - info.rhoV) <=
                   2.0e-5 * max(info.rhoV, 1.0)
    catch err
        err isa ConvergenceError || rethrow()
        return false
    end
end

function bubble_newton(data, qliquid, initial, pressure_scale)
    z = copy(initial)
    for iteration in 1:120
        current = bubble_residual(data, qliquid, z, pressure_scale)
        current === nothing && return nothing
        residual, info = current
        pressure_error = abs(info.liquid.P - info.vapor.P)
        pressure_limit = max(1.0e-6,
                             2.0e-8 * max(abs(info.liquid.P),
                                           abs(info.vapor.P)))
        if maximum(abs.(residual[2:3])) <= 2.0e-8 &&
           pressure_error <= pressure_limit
            validate_bubble(data, qliquid, info) || return nothing
            return (P_Pa=(info.liquid.P + info.vapor.P) / 2.0,
                    y_vapor=copy(info.y),
                    rho_liquid_mol_m3=info.rhoL,
                    rho_vapor_mol_m3=info.rhoV,
                    converged=true, iterations=iteration, message="")
        end

        J = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            h = 1.0e-5 * (1.0 + abs(z[j]))
            plus, minus = copy(z), copy(z)
            plus[j] += h
            minus[j] -= h
            rp = bubble_residual(data, qliquid, plus, pressure_scale)
            rm = bubble_residual(data, qliquid, minus, pressure_scale)
            rp !== nothing && rm !== nothing || return nothing
            J[:, j] = (rp[1] .- rm[1]) ./ (2.0 * h)
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ residual)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest_step = maximum(abs.(step))
        if largest_step > 4.0
            step .*= 4.0 / largest_step
        end
        old_norm = dot(residual, residual)
        accepted = false
        fraction = 1.0
        for _ in 1:22
            trial = clamp.(z .+ fraction .* step, -60.0, 35.0)
            result = bubble_residual(data, qliquid, trial, pressure_scale)
            if result !== nothing
                new_norm = dot(result[1], result[1])
                if isfinite(new_norm) &&
                   new_norm < old_norm * (1.0 - 1.0e-4 * fraction)
                    z = trial
                    accepted = true
                    break
                end
            end
            fraction *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function liquid_seed(q, curve)
    roots = density_roots(q, 1.0, curve)
    if !isempty(roots) && last(roots).eta > 0.08
        return last(roots).eta
    end
    for i in 2:(length(curve) - 2)
        pmax = at_eta(q, curve[i]).P
        pmin = at_eta(q, curve[i + 1]).P
        if pmax > max(pmin, 0.0)
            probe = max(pmax * 1.0e-8, pmin + 0.05 * (pmax - pmin))
            roots = density_roots(q, probe, curve)
            !isempty(roots) && return last(roots).eta
        end
    end
    0.45
end

function failed_bubble(message)
    (P_Pa=NaN, y_vapor=[NaN, NaN],
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, iterations=0, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary vapor-liquid bubble point using equality of
pressure and both component fugacities. Pure endpoint compositions are
handled through the pure saturation condition.

An unsuccessful or unresolved critical calculation returns
`converged=false`, NaN result fields, and an explanatory message.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    data = inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  molar_mass=molar_mass_g_mol)
    length(data.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    qliquid = prepare(data)

    if data.x[1] == 0.0 || data.x[2] == 0.0
        saturation = pure_saturation(qliquid)
        saturation === nothing &&
            return failed_bubble("No distinct pure-fluid coexistence was resolved.")
        return (P_Pa=saturation.P, y_vapor=copy(data.x),
                rho_liquid_mol_m3=saturation.liquid.rho,
                rho_vapor_mol_m3=saturation.vapor.rho,
                converged=true, iterations=0, message="")
    end

    curve = density_curve(qliquid)
    base = liquid_seed(qliquid, curve)
    liquid_guesses = distinct_sorted(
        clamp.([base, 0.88 * base, 1.12 * base, 0.30, 0.50, 0.62],
               0.025, 0.70))
    # Try the EOS-derived seed first, then the remaining bounded seeds.
    liquid_guesses = vcat(clamp(base, 0.025, 0.70),
                          [v for v in liquid_guesses
                           if abs(v - clamp(base, 0.025, 0.70)) > 1.0e-10])

    for etaL in liquid_guesses
        rhoL = etaL / (qliquid.c[4] * NUMBER_DENSITY_FACTOR)
        L = raw_properties(data, rhoL)
        all(isfinite, L.mu) || continue
        logweights = [log(data.x[i]) + log(rhoL) + L.mu[i] for i in 1:2]
        logtotal = logsumexp(logweights)
        isfinite(logtotal) || continue
        predicted_rhoV = exp(clamp(logtotal, -600.0, 500.0))
        predicted_y = clamp(exp(logweights[1] - logtotal),
                            1.0e-12, 1.0 - 1.0e-12)
        pressure_scale = clamp(R * data.T * predicted_rhoV, 1.0, 1.0e12)
        y_guesses = unique([predicted_y, data.x[1], 0.05, 0.95])
        for y1 in y_guesses
            qvapor = prepare(data.T, [y1, 1.0 - y1], data.m,
                             data.sigma, data.epsilon, data.kij)
            etaV_guess = clamp(predicted_rhoV * qvapor.c[4] *
                               NUMBER_DENSITY_FACTOR,
                               etaL * 1.0e-16, etaL * 0.8)
            for factor in (1.0, 0.25, 2.0)
                etaV = clamp(factor * etaV_guess,
                             etaL * 1.0e-20, etaL * 0.9)
                initial = [logit(etaL / ETA_MAX),
                           logit(etaV / etaL), logit(y1)]
                result = bubble_newton(data, qliquid, initial, pressure_scale)
                result !== nothing && return result
            end
        end
    end
    failed_bubble(
        "No distinct mechanically stable vapor-liquid bubble point converged; " *
        "the state may be single-phase, critical, or numerically unresolved.")
end

end