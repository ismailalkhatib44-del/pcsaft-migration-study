# A scalar second-order forward derivative. d2 stores the second derivative,
# not the second Taylor coefficient. No numerical differencing is used for
# pressure, chemical potentials, or caloric properties.
struct _Jet <: Number
    v::Float64
    d1::Float64
    d2::Float64
end

Base.zero(::Type{_Jet}) = _Jet(0.0, 0.0, 0.0)
Base.zero(::_Jet) = zero(_Jet)
Base.one(::Type{_Jet}) = _Jet(1.0, 0.0, 0.0)
Base.one(::_Jet) = one(_Jet)

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.d1, a.d2)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.d1, -a.d2)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

Base.:*(a::_Jet, b::_Jet) = _Jet(
    a.v * b.v,
    a.d1 * b.v + a.v * b.d1,
    a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2
)
Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, a.d1 * b, a.d2 * b)
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    iv = inv(a.v)
    return _Jet(iv, -a.d1 * iv^2,
                2.0 * a.d1^2 * iv^3 - a.d2 * iv^2)
end
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return one(_Jet)
    n == 1 && return a
    value = a.v^n
    first = n * a.v^(n - 1)
    second = n * (n - 1) * a.v^(n - 2)
    return _Jet(value, first * a.d1,
                second * a.d1^2 + first * a.d2)
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _Jet(v, v * a.d1, v * (a.d2 + a.d1^2))
end

function Base.log(a::_Jet)
    return _Jet(log(a.v), a.d1 / a.v,
                a.d2 / a.v - (a.d1 / a.v)^2)
end

function Base.log1p(a::_Jet)
    denominator = 1.0 + a.v
    return _Jet(log1p(a.v), a.d1 / denominator,
                a.d2 / denominator - (a.d1 / denominator)^2)
end

# Gross's supplied Fortran constants, retained at source precision.
# Rows correspond to powers eta^0 through eta^6; columns to 0, 1, 2.
const _A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

# The row multipliers in PERTPAR have already been applied here.
const _B = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.23827918609380, 0.69950955214436, -0.25575749816100),
    (-4.00258494846342, 3.89256733895307, -9.15585615297321),
    (-21.00357681484648, -17.21547164777212, 20.64207597439724),
    (26.85564136266150, 192.6722644652495, -38.80443005206285),
    (206.5513384066188, -161.8264616487648, 93.6267740770146),
    (-355.6023561220795, -165.2076934555607, -29.66690558514725)
)

# This preparation is intentionally generic over Float64 and _Jet.
# Composition derivatives use independent x_i, without normalization inside
# the thermodynamic kernel, as required by Eq. A.33.
function _prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    q = [(pi / 6.0) *
         sum(x[i] * model.m[i] * d[i]^j for i in 1:n) for j in 0:3]

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ac = [_A[i][1] + f1 * _A[i][2] + f2 * _A[i][3] for i in 1:7]
    bc = [_B[i][1] + f1 * _B[i][2] + f2 * _B[i][3] for i in 1:7]

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2.0
        epsilonij = (1.0 - model.kij[i, j]) *
                    sqrt(model.epsilon[i] * model.epsilon[j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        reduced_energy = epsilonij / T
        order1 += weight * reduced_energy
        order2 += weight * reduced_energy^2
    end

    return (x=x, m=model.m, d=d, mbar=mbar, q=q,
            ac=ac, bc=bc, order1=order1, order2=order2)
end

function _polynomial(coefficients, eta)
    result = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        result = coefficients[i] + eta * result
    end
    return result
end

# Reduced residual molar Helmholtz energy a = Ares/(RT).
# q[j+1] = zeta_j / molecular_number_density_in_A^-3.
function _helmholtz(eta, w)
    q0, q1, q2, q3 = w.q
    u = 1.0 - eta

    # Algebraic rewriting of A.6 eliminates all divisions by density.
    # It is well defined, including its derivatives, at eta = 0.
    cA = q1 * q2 / (q0 * q3)
    cB = q2^3 / (q0 * q3^2)
    ahs = 3.0 * cA * eta / u +
          cB * eta / u^2 +
          (cB - 1.0) * log1p(-eta)

    zeta2 = eta * q2 / q3
    chain = 0.0
    for i in eachindex(w.x)
        halfd = w.d[i] / 2.0
        # g_ii - 1, evaluated without subtracting nearly equal numbers.
        gminus1 = eta / u +
                  3.0 * halfd * zeta2 / u^2 +
                  2.0 * (halfd * zeta2)^2 / u^3
        chain -= w.x[i] * (w.m[i] - 1.0) * log1p(gminus1)
    end
    ahc = w.mbar * ahs + chain

    I1 = _polynomial(w.ac, eta)
    I2 = _polynomial(w.bc, eta)
    denominator = 1.0 +
        w.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - w.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    C1 = inv(denominator)  # Corrected reciprocal in Eq. A.11.
    rho_A = eta / q3
    adisp = -2.0 * pi * rho_A * I1 * w.order1 -
             pi * rho_A * w.mbar * C1 * I2 * w.order2
    return ahc + adisp
end

function _at_eta(T, eta, w)
    a = _helmholtz(_Jet(Float64(eta), 1.0, 0.0), w)
    Z = 1.0 + eta * a.d1
    rho_A = eta / w.q[4]
    rho = rho_A / ANGSTROM3_PER_MOL
    scale = R * T / (w.q[4] * ANGSTROM3_PER_MOL)
    P = scale * eta * Z
    dp = scale * (1.0 + 2.0 * eta * a.d1 + eta^2 * a.d2)
    return (P=P, Z=Z, a=a.v, rho=rho, rho_A=rho_A,
            dp_deta=dp, eta=eta)
end

function _chemical(T, eta, w, model)
    c = _at_eta(T, eta, w)
    n = length(w.x)
    ax = zeros(n)
    for k in 1:n
        xd = [_Jet(w.x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        wd = _prepare(T, xd, model)
        ax[k] = _helmholtz(c.rho_A * wd.q[4], wd).d1
    end
    average = sum(w.x .* ax)
    mu = [c.a + c.Z - 1.0 + ax[i] - average for i in 1:n]
    return merge(c, (mu=mu,))
end

function _gibbs_reduced(c)
    c.Z > 0.0 || return Inf
    return c.a + c.Z - 1.0 - log(c.Z)
end