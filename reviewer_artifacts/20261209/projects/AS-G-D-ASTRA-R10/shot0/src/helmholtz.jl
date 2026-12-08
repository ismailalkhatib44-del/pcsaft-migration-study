# Internal forward differentiation. The four first derivatives are with
# respect to molecular number density [A^-3], T, x1, and x2. h is the
# second derivative with respect to molecular number density.
struct Jet
    v::Float64
    d::NTuple{4,Float64}
    h::Float64
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)

_seed(v, index) = Jet(
    Float64(v), ntuple(i -> i == index ? 1.0 : 0.0, 4), 0.0)

Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) =
    Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4), a.h + b.h)
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.d[i], 4), -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b

function Base.:*(a::Jet, b::Jet)
    return Jet(
        a.v * b.v,
        ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4),
        a.h * b.v + 2.0 * a.d[1] * b.d[1] + a.v * b.h,
    )
end

Base.:*(a::Jet, b::Real) = a * Jet(b)
Base.:*(a::Real, b::Jet) = Jet(a) * b

function _unary(a::Jet, value, first, second)
    return Jet(
        value,
        ntuple(i -> first * a.d[i], 4),
        first * a.h + second * a.d[1]^2,
    )
end

function Base.inv(a::Jet)
    y = inv(a.v)
    return _unary(a, y, -y^2, 2.0 * y^3)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = Jet(a) * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    return _unary(
        a, a.v^n, n * a.v^(n - 1),
        n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::Jet)
    y = exp(a.v)
    return _unary(a, y, y, y)
end

function Base.log(a::Jet)
    y = inv(a.v)
    return _unary(a, log(a.v), y, -y^2)
end

function Base.log1p(a::Jet)
    y = inv(1.0 + a.v)
    return _unary(a, log1p(a.v), y, -y^2)
end

# Full-precision coefficients from PERTPAR. Each row represents eta^(row-1).
const AP = [
      0.91056314451539  -0.30840169182720  -0.09061483509767;
      0.63612814494991   0.18605311591713   0.45278428063920;
      2.68613478913903  -2.50300472586548   0.59627007280101;
    -26.5473624914884   21.4197936296668   -1.72418291311787;
     97.7592087835073  -65.2558853303492   -4.13021125311661;
   -159.591540865600    83.3186804808856   13.7766318697211;
     91.2977740839123  -33.7469229297323   -8.67284703679646
]

# PERTPAR's explicit factors 2,...,7 are applied exactly once.
const BP = [
    0.72409469413165       -0.57554980753450       0.09768831158356;
    (1.11913959304690*2)   (0.34975477607218*2)   (-0.12787874908050*2);
    (-1.33419498282114*3)  (1.29752244631769*3)   (-3.05195205099107*3);
    (-5.25089420371162*4)  (-4.30386791194303*4)  (5.16051899359931*4);
    (5.37112827253230*5)   (38.5344528930499*5)   (-7.76088601041257*5);
    (34.4252230677698*6)   (-26.9710769414608*6)  (15.6044623461691*6);
    (-50.8003365888685*7)  (-23.6010990650801*7)  (-4.23812936930675*7)
]

function _c3(T, x, model)
    total = 0.0
    for i in eachindex(x)
        d = model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        total += x[i] * model.m[i] * d^3
    end
    value = PI6 * total
    isfinite(value) && value > 0.0 ||
        throw(DomainError(value, "invalid segment-volume moment"))
    return value
end

# Reduced residual molar Helmholtz energy a = Ares/(R*T).
# x is intentionally NOT renormalized here: the chemical-potential
# projection requires unconstrained composition derivatives.
function _alpha(T::Jet, rho::Jet, x::Vector{Jet}, model::Model)
    n = length(x)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]

    mbar = Jet(0.0)
    c0 = Jet(0.0)
    c1 = Jet(0.0)
    c2 = Jet(0.0)
    c3 = Jet(0.0)
    for i in 1:n
        xm = x[i] * model.m[i]
        mbar += xm
        c0 += xm
        c1 += xm * d[i]
        c2 += xm * d[i]^2
        c3 += xm * d[i]^3
    end
    c0 *= PI6
    c1 *= PI6
    c2 *= PI6
    c3 *= PI6

    eta = rho * c3
    free = 1.0 - eta
    zeta2 = rho * c2

    # Algebraic rearrangement of A.6 without divisions by density.
    # This expression and its derivatives remain finite at rho = 0.
    ratio = c2^3 / (c0 * c3^2)
    ahs = (3.0 * c1 * c2 / (c0 * c3)) * eta / free +
          ratio * eta / free^2 +
          (ratio - 1.0) * log1p(-eta)

    ahc = mbar * ahs
    for i in 1:n
        q = 0.5 * d[i] * zeta2
        gminus1 = eta / free + 3.0 * q / free^2 + 2.0 * q^2 / free^3
        ahc -= x[i] * (model.m[i] - 1.0) * log1p(gminus1)
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    integral1 = Jet(0.0)
    integral2 = Jet(0.0)
    for k in 7:-1:1
        ak = AP[k, 1] + chain1 * AP[k, 2] + chain2 * AP[k, 3]
        bk = BP[k, 1] + chain1 * BP[k, 2] + chain2 * BP[k, 3]
        integral1 = integral1 * eta + ak
        integral2 = integral2 * eta + bk
    end

    firstmix = Jet(0.0)
    secondmix = Jet(0.0)
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        energy = model.epsilonij[i, j] / T
        firstmix += weight * energy
        secondmix += weight * energy^2
    end

    aa = (8.0 * eta - 2.0 * eta^2) / free^4
    bb = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (free * (2.0 - eta))^2

    # Corrected A.11: the complete bracket is inverted.
    c_one = inv(1.0 + mbar * aa + (1.0 - mbar) * bb)
    adisp = -2.0 * Float64(pi) * rho * integral1 * firstmix -
            Float64(pi) * rho * mbar * c_one * integral2 * secondmix

    return ahc + adisp
end

function _energy_jet(T, rho_number, x, model)
    tx = _seed(T, 2)
    rx = _seed(rho_number, 1)
    xx = [_seed(x[i], i + 2) for i in eachindex(x)]
    return _alpha(tx, rx, xx, model)
end

function _point(T, eta, x, model, c3)
    rho_number = eta / c3
    rho_molar = rho_number / NUMBER_FACTOR
    a = _energy_jet(T, rho_number, x, model)
    zres = rho_number * a.d[1]
    z = 1.0 + zres
    pressure = rho_molar * R * T * z
    dpdrho = R * T * (
        1.0 + 2.0 * rho_number * a.d[1] + rho_number^2 * a.h)
    return (
        eta=eta,
        rho=rho_molar,
        P=pressure,
        Z=z,
        zres=zres,
        a=a,
        dpdrho=dpdrho,
        dpdeta=dpdrho / (NUMBER_FACTOR * c3),
    )
end

function _finite_point(point)
    return isfinite(point.a.v) &&
           isfinite(point.a.h) &&
           all(isfinite, point.a.d) &&
           all(isfinite, (
               point.eta, point.rho, point.P, point.Z,
               point.dpdrho, point.dpdeta))
end

function _lnphi(point, x)
    point.Z > 0.0 ||
        throw(DomainError(point.Z, "fugacity requires positive Z"))
    projection = 0.0
    for i in eachindex(x)
        projection += x[i] * point.a.d[i + 2]
    end
    common = point.a.v + point.zres - projection - log1p(point.zres)
    return [common + point.a.d[i + 2] for i in eachindex(x)]
end