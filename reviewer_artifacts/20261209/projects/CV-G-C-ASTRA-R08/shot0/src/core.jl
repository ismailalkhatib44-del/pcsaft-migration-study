# Scalar second-order forward differentiation. d and dd are actual
# derivatives, not Taylor coefficients. This keeps all properties tied
# to a single residual Helmholtz energy expression.
struct Jet
    v::Float64
    d::Float64
    dd::Float64
end

Base.zero(::Type{Jet}) = Jet(0.0, 0.0, 0.0)
Base.zero(::Jet) = zero(Jet)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = a + (-b)

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2 * a.d * b.d + a.v * b.dd,
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    w = inv(a.v)
    return Jet(w, -a.d * w^2, 2 * a.d^2 * w^3 - a.dd * w^2)
end
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, 0.0, 0.0)
    n == 1 && return a
    return Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd + n * (n - 1) * a.v^(n - 2) * a.d^2,
    )
end
Base.literal_pow(::typeof(^), a::Jet, ::Val{p}) where {p} = a^p

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v * a.d, v * (a.dd + a.d^2))
end
function Base.log(a::Jet)
    return Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end
function Base.log1p(a::Jet)
    w = 1 + a.v
    return Jet(log1p(a.v), a.d / w, a.dd / w - (a.d / w)^2)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

# Full precision coefficients from the supplied Gross PERTPAR routine.
# Each row is (a0i, a1i, a2i), with i = 0,...,6.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    v = Float64.(value)
    all(isfinite, v) || throw(ArgumentError("$name must contain only finite values"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    M = _vector(m, "m")
    n = length(M)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    S = _vector(sigma, "sigma_A")
    E = _vector(epsilon, "epsilon_K")
    X = _vector(x, "x")
    length(S) == n && length(E) == n && length(X) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(v -> v > 0, M) && all(v -> v > 0, S) && all(v -> v > 0, E) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    all(v -> v >= 0, X) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(X)
    abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    X ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
        for j in 1:(i - 1)
            abs(K[i, j] - K[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (K[i, j] + K[j, i]) / 2
            K[i, j] = v
            K[j, i] = v
        end
    end
    return Model(M, S, E, K), X
end

function _masses(masses, n)
    v = _vector(masses, "molar masses")
    length(v) == n || throw(DimensionMismatch("molar masses must have length n"))
    all(z -> z > 0, v) || throw(ArgumentError("molar masses must be positive"))
    return v
end

# Do not normalize x here: independent composition derivatives at fixed
# molecular density are required in Appendix A.33.
function _prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k -> sum(x[i] * model.m[i] * d[i]^(k - 1)
                              for i in 1:n), 4)
    mbar = moments[1]
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    a = ntuple(i -> AP[i][1] + q1 * AP[i][2] + q2 * AP[i][3], 7)
    b = ntuple(i -> BP[i][1] + q1 * BP[i][2] + q2 * BP[i][3], 7)
    s1 = zero(T + mbar)
    s2 = zero(T + mbar)
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        s1 += w * eij
        s2 += w * eij^2
    end
    return (
        T = T, x = x, d = d, m = model.m,
        M0 = moments[1], M1 = moments[2],
        M2 = moments[3], M3 = moments[4],
        k3 = (pi / 6) * NUMBER_DENSITY_FACTOR * moments[4],
        a = a, b = b, s1 = s1, s2 = s2,
    )
end

function _polynomial(coefficients, eta)
    p = coefficients[7]
    for i in 6:-1:1
        p = p * eta + coefficients[i]
    end
    return p
end

# Reduced residual molar Helmholtz energy alpha = Ares/(n R T).
# The moment-ratio rearrangement of A.6 is regular at zero density.
function _helmholtz(eta, c)
    u = 1 - eta
    ratio12 = c.M1 * c.M2 / (c.M0 * c.M3)
    ratio23 = c.M2^3 / (c.M0 * c.M3^2)
    ahs = 3 * eta * ratio12 / u +
          eta * ratio23 / u^2 +
          (ratio23 - 1) * log1p(-eta)

    zeta2 = eta * c.M2 / c.M3
    achain = zero(eta + c.M0)
    for i in eachindex(c.x)
        q = c.d[i] / 2
        gminus1 = eta / u + 3 * q * zeta2 / u^2 +
                  2 * (q * zeta2)^2 / u^3
        achain -= c.x[i] * (c.m[i] - 1) * log1p(gminus1)
    end

    I1 = _polynomial(c.a, eta)
    I2 = _polynomial(c.b, eta)
    # A.11 includes the inverse explicitly, correcting its printed omission.
    C1 = inv(1 + c.M0 * (8 * eta - 2 * eta^2) / u^4 +
             (1 - c.M0) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u * (2 - eta))^2)
    number_density = eta / ((pi / 6) * c.M3)
    adisp = -2 * pi * number_density * I1 * c.s1 -
            pi * number_density * c.M0 * C1 * I2 * c.s2
    return c.M0 * ahs + achain + adisp
end

function _alpha(T, rho, x, model)
    c = _prepare(T, x, model)
    return _helmholtz(rho * c.k3, c)
end

function _point(c, eta::Float64)
    a = _helmholtz(Jet(eta, 1.0, 0.0), c)
    rho = eta / c.k3
    Z = 1 + eta * a.d
    prefactor = R * c.T / c.k3
    P = prefactor * eta * Z
    dpdeta = prefactor * (1 + 2 * eta * a.d + eta^2 * a.dd)
    return (rho = rho, Z = Z, P = P, a = a.v, dpdeta = dpdeta)
end

function _chemical(c, eta, model)
    q = _point(c, eta)
    n = length(c.x)
    ax = Vector{Float64}(undef, n)
    for k in 1:n
        xd = [Jet(c.x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        ax[k] = _alpha(c.T, q.rho, xd, model).d
    end
    correction = sum(c.x .* ax)
    mu = [q.a + q.Z - 1 + ax[k] - correction for k in 1:n]
    return merge(q, (mu = mu,))
end