# A scalar second-order forward derivative. All derivatives are obtained from
# the same reduced residual Helmholtz expression; no external AD is required.
struct D2 <: Number
    v::Float64
    d::Float64
    dd::Float64
end

D2(x::Real) = D2(Float64(x), 0.0, 0.0)
Base.zero(::Type{D2}) = D2(0.0)
Base.zero(::D2) = D2(0.0)
Base.one(::Type{D2}) = D2(1.0)
Base.one(::D2) = D2(1.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::D2, b::Real) = a + D2(b)
Base.:+(a::Real, b::D2) = D2(a) + b
Base.:-(a::D2) = D2(-a.v, -a.d, -a.dd)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:-(a::D2, b::Real) = a - D2(b)
Base.:-(a::Real, b::D2) = D2(a) - b

Base.:*(a::D2, b::D2) =
    D2(a.v * b.v,
       a.d * b.v + a.v * b.d,
       a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
Base.:*(a::D2, b::Real) = D2(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::D2) = b * a

function Base.inv(a::D2)
    iv = inv(a.v)
    return D2(iv, -a.d * iv^2,
              2.0 * a.d^2 * iv^3 - a.dd * iv^2)
end
Base.:/(a::D2, b::D2) = a * inv(b)
Base.:/(a::D2, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::D2) = a * inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return D2(1.0)
    n == 1 && return a
    return D2(a.v^n,
              n * a.v^(n - 1) * a.d,
              n * a.v^(n - 1) * a.dd +
              n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::D2)
    ev = exp(a.v)
    return D2(ev, ev * a.d, ev * (a.dd + a.d^2))
end

function Base.log(a::D2)
    return D2(log(a.v), a.d / a.v,
              a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::D2)
    u = 1.0 + a.v
    return D2(log1p(a.v), a.d / u,
              a.dd / u - (a.d / u)^2)
end

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

# Full precision coefficients retained from PERTPAR. The multipliers in B
# are part of the actual Table 1 coefficients, not additional EOS factors.
const A_COEFFICIENTS = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const B_COEFFICIENTS = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

# x is deliberately NOT normalized here: composition differentiation requires
# independent mole-fraction coordinates (Appendix A.33).
function _prepare(t, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / t))
         for i in 1:n]
    mb = x[1] * p.m[1]
    for i in 2:n
        mb = mb + x[i] * p.m[i]
    end
    c0 = (pi / 6.0) * mb
    c1 = zero(d[1] * x[1])
    c2 = zero(c1)
    c3 = zero(c1)
    for i in 1:n
        w = x[i] * p.m[i] * (pi / 6.0)
        c1 = c1 + w * d[i]
        c2 = c2 + w * d[i]^2
        c3 = c3 + w * d[i]^3
    end
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    a = [z[1] + f1 * z[2] + f2 * z[3] for z in A_COEFFICIENTS]
    b = [z[1] + f1 * z[2] + f2 * z[3] for z in B_COEFFICIENTS]
    s1 = zero(mb / t)
    s2 = zero(s1)
    for i in 1:n, j in 1:n
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / t
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 = s1 + w * eij
        s2 = s2 + w * eij^2
    end
    return (x=x, d=d, mbar=mb, c0=c0, c1=c1, c2=c2, c3=c3,
            a=a, b=b, s1=s1, s2=s2)
end

function _polynomial(coefficients, eta)
    v = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        v = v * eta + coefficients[i]
    end
    return v
end

# Ares/(N k T) = Ares_molar/(R T), Gross and Sadowski Appendix A.
# Cancelling common powers of density makes the expression regular at eta=0.
function _helmholtz(q, eta, p::Parameters)
    u = 1.0 - eta
    k1 = q.c1 * q.c2 / (q.c0 * q.c3)
    k2 = q.c2^3 / (q.c0 * q.c3^2)
    ahs = 3.0 * eta * k1 / u +
          eta * k2 / u^2 +
          (k2 - 1.0) * log1p(-eta)
    ahc = q.mbar * ahs
    for i in eachindex(q.x)
        dz = 0.5 * q.d[i] * eta * q.c2 / q.c3
        gminusone = eta / u + 3.0 * dz / u^2 + 2.0 * dz^2 / u^3
        ahc = ahc - q.x[i] * (p.m[i] - 1.0) * log1p(gminusone)
    end
    i1 = _polynomial(q.a, eta)
    i2 = _polynomial(q.b, eta)
    # The inverse is essential; it corrects the printed A.11 misprint.
    c1 = inv(1.0 +
             q.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - q.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u * (2.0 - eta))^2)
    adisp = -pi * (eta / q.c3) *
            (2.0 * i1 * q.s1 + q.mbar * c1 * i2 * q.s2)
    return ahc + adisp
end

function _properties(q, t::Float64, eta::Float64, p::Parameters)
    a = _helmholtz(q, D2(eta, 1.0, 0.0), p)
    zres = eta * a.d
    z = 1.0 + zres
    rho = eta / (NUMBER_DENSITY_FACTOR * q.c3)
    scale = R * t / (NUMBER_DENSITY_FACTOR * q.c3)
    pressure = scale * eta * z
    dp = scale * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    return (P=pressure, Z=z, zres=zres, a=a.v, dp=dp,
            rho=rho, eta=eta)
end

# Dimensionless residual chemical potentials at fixed T,V.
# Differentiating the complete kernel also retains the explicit derivative
# -(m_k-1) log(g_kk), which is absent from the printed A.35.
function _chemical(t, rho, x, p::Parameters, q, v)
    n = length(x)
    n == 1 && return [v.a + v.zres]
    ax = zeros(n)
    for k in 1:n
        xd = [D2(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        qd = _prepare(t, xd, p)
        ad = _helmholtz(qd, rho * NUMBER_DENSITY_FACTOR * qd.c3, p)
        ax[k] = ad.d
    end
    average = sum(x .* ax)
    return [v.a + v.zres + ax[i] - average for i in 1:n]
end

function _pure_parameters(p::Parameters, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end