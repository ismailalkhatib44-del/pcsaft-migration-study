# Gross and Sadowski (2001), Table 1. Index 1 represents polynomial degree 0.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigmaij::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

function positive_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be real."))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive."))
    return v
end

function nonnegative_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be real."))
    v = Float64(value)
    isfinite(v) && v >= 0.0 ||
        throw(ArgumentError("$label must be finite and nonnegative."))
    return v
end

function real_vector(values, label)
    values isa AbstractVector || throw(ArgumentError("$label must be a vector."))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers."))
    result = Float64.(collect(values))
    all(isfinite, result) || throw(ArgumentError("$label must be finite."))
    return result
end

function validate_masses(values, n)
    result = real_vector(values, "molar masses")
    length(result) == n || throw(ArgumentError("Molar-mass dimension mismatch."))
    all(v -> v > 0.0, result) ||
        throw(ArgumentError("Molar masses must be positive, in g/mol."))
    return result
end

function validate_parameters(T, x, m, sigma, epsilon, kij)
    temperature = positive_scalar(T, "temperature")
    xx = real_vector(x, "composition")
    mm = real_vector(m, "segment numbers")
    ss = real_vector(sigma, "segment diameters")
    ee = real_vector(epsilon, "segment energies")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("This interface supports one or two components."))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("Component-vector dimensions must agree."))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("Mole fractions must be nonnegative."))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("Mole fractions must sum to one within 1e-8."))
    xx ./= total
    all(v -> v > 0.0, mm) || throw(ArgumentError("Segment numbers must be positive."))
    all(v -> v > 0.0, ss) || throw(ArgumentError("Diameters must be positive, in angstrom."))
    all(v -> v > 0.0, ee) || throw(ArgumentError("Epsilon/k must be positive, in kelvin."))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix."))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size (n,n)."))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real."))
    K = Float64.(collect(kij))
    all(isfinite, K) || throw(ArgumentError("kij must be finite."))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal."))
        for j in 1:n
            abs(K[i, j] - K[j, i]) <=
                1.0e-12 * max(1.0, abs(K[i, j]), abs(K[j, i])) ||
                throw(ArgumentError("kij must be symmetric."))
        end
    end
    K = 0.5 .* (K .+ transpose(K))
    for i in 1:n
        K[i, i] = 0.0
    end
    sigmaij = [(ss[i] + ss[j]) / 2.0 for i in 1:n, j in 1:n]
    epsilonij = [sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - K[i, j])
                 for i in 1:n, j in 1:n]
    all(isfinite, sigmaij) && all(isfinite, epsilonij) ||
        throw(ArgumentError("Component parameters overflow the mixing rules."))
    return temperature, xx, Parameters(mm, ss, ee, sigmaij, epsilonij)
end

function check_packing(eta)
    isfinite(eta) && 0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "Packing fraction must lie between zero and $ETA_MAX."))
    return nothing
end

# Temperature and composition can independently contain Jet values.
# Internal composition derivatives intentionally do not normalize x.
function prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    q0 = sum(x[i] * p.m[i] for i in 1:n)
    q1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    q2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    q3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)

    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    s1 = zero(q0 + T)
    s2 = zero(q0 + T)
    for i in 1:n, j in 1:n
        pair = x[i] * x[j] * p.m[i] * p.m[j] * p.sigmaij[i, j]^3
        energy = p.epsilonij[i, j] / T
        s1 = s1 + pair * energy
        s2 = s2 + pair * energy^2
    end

    return (
        mbar = q0,
        q3 = q3,
        beta = (pi / 6.0) * NUMBER_DENSITY_FACTOR * q3,
        hs1 = q1 * q2 / (q0 * q3),
        hs2 = q2^3 / (q0 * q3^2),
        contacts = [d[i] * q2 / (2.0 * q3) for i in 1:n],
        weights = [x[i] * (p.m[i] - 1.0) for i in 1:n],
        ac = ac,
        bc = bc,
        s1 = s1,
        s2 = s2,
    )
end

function polynomial(coefficients, eta)
    value = coefficients[7]
    for i in 6:-1:1
        value = value * eta + coefficients[i]
    end
    return value
end

# Reduced residual Helmholtz energy Ares/(n R T).
# Moment ratios remove all apparent zero-density divisions in A.6.
function alpha_eta(eta, pr)
    om = 1.0 - eta
    ahs = 3.0 * pr.hs1 * eta / om +
          pr.hs2 * eta / om^2 +
          (pr.hs2 - 1.0) * log1p(-eta)
    ahc = pr.mbar * ahs
    for i in eachindex(pr.weights)
        t = pr.contacts[i]
        gminusone = eta / om +
                    3.0 * t * eta / om^2 +
                    2.0 * t^2 * eta^2 / om^3
        ahc = ahc - pr.weights[i] * log1p(gminusone)
    end

    I1 = polynomial(pr.ac, eta)
    I2 = polynomial(pr.bc, eta)
    C1 = inv(1.0 + pr.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
             (1.0 - pr.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (om^2 * (2.0 - eta)^2))

    adisp = -12.0 * eta * I1 * pr.s1 / pr.q3 -
             6.0 * eta * pr.mbar * C1 * I2 * pr.s2 / pr.q3
    return ahc + adisp
end

# Scaled pressure is P * beta / (R*T) = eta*Z.
# slope is d(P*beta/(RT))/d eta = (dP/d rho)/(RT).
function density_quantities(eta::Real, prepared)
    a = alpha_eta(Jet(eta, 1.0, 0.0), prepared)
    Z = 1.0 + eta * a.d1
    slope = 1.0 + 2.0 * eta * a.d1 + eta^2 * a.d2
    return (scaled_pressure = eta * Z, slope = slope, alpha = a.v, Z = Z)
end

function log_fugacity(T, rho, x, parameters, alpha, Z)
    Z > 0.0 || throw(DomainError(Z, "Fugacity requires positive pressure."))
    n = length(x)
    if n == 1
        return [alpha + Z - 1.0 - log(Z)]
    end
    gradient = zeros(n)
    for k in 1:n
        xj = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        prepared = prepare(T, xj, parameters)
        a = alpha_eta(rho * prepared.beta, prepared)
        gradient[k] = a.d1
    end
    average = sum(x .* gradient)
    return [alpha + Z - 1.0 + gradient[k] - average - log(Z) for k in 1:n]
end

gibbs_reduced(root) = root.alpha + root.Z - 1.0 - log(root.Z)