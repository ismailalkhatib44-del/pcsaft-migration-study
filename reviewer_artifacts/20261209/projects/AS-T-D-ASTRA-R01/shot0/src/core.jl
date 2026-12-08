# Non-associating PC-SAFT, Gross and Sadowski (2001), Appendix A.
# Derivatives are taken directly through the residual Helmholtz expression.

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

# Four first derivatives: number density, temperature, x1, x2.
# h is the second derivative with respect to number density only.
struct Jet
    v::Float64
    d::NTuple{4,Float64}
    h::Float64
end

Jet(v::Real) = Jet(Float64(v), (0.0, 0.0, 0.0, 0.0), 0.0)

function _seed(v::Real, k::Integer)
    return Jet(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, 4), 0.0)
end

Base.zero(::Jet) = Jet(0.0)
Base.zero(::Type{Jet}) = Jet(0.0)

function Base.:+(a::Jet, b::Jet)
    return Jet(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], 4), a.h + b.h)
end

Base.:+(a::Jet, b::Real) = Jet(a.v + Float64(b), a.d, a.h)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, ntuple(i -> -a.d[i], 4), -a.h)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::Jet) = (-b) + a

function Base.:*(a::Jet, b::Jet)
    return Jet(
        a.v * b.v,
        ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4),
        a.h * b.v + 2.0 * a.d[1] * b.d[1] + a.v * b.h,
    )
end

function Base.:*(a::Jet, b::Real)
    c = Float64(b)
    return Jet(a.v * c, ntuple(i -> a.d[i] * c, 4), a.h * c)
end

Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    y = inv(a.v)
    return Jet(
        y,
        ntuple(i -> -a.d[i] * y^2, 4),
        2.0 * a.d[1]^2 * y^3 - a.h * y^2,
    )
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n < 0 && return inv(a)^(-n)
    result = Jet(1.0)
    factor = a
    exponent = n
    while exponent > 0
        if isodd(exponent)
            result = result * factor
        end
        exponent >>= 1
        if exponent > 0
            factor = factor * factor
        end
    end
    return result
end

function Base.exp(a::Jet)
    e = exp(a.v)
    return Jet(
        e,
        ntuple(i -> e * a.d[i], 4),
        e * (a.h + a.d[1]^2),
    )
end

function Base.log1p(a::Jet)
    denominator = 1.0 + a.v
    return Jet(
        log1p(a.v),
        ntuple(i -> a.d[i] / denominator, 4),
        a.h / denominator - (a.d[1] / denominator)^2,
    )
end

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _real_vector(values, label::String)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64[v for v in values]
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite Float64-representable values"))
    return result
end

function _positive_scalar(value, label::String)
    value isa Real || throw(ArgumentError("$label must be real"))
    result = Float64(value)
    (isfinite(result) && result > 0.0) ||
        throw(ArgumentError("$label must be finite and strictly positive"))
    return result
end

function _parameters(m, sigma_A, epsilon_K, kij)
    mv = _real_vector(m, "m")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    sv = _real_vector(sigma_A, "sigma_A")
    ev = _real_vector(epsilon_K, "epsilon_K")
    (length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must have equal lengths"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; rtol=1.0e-12, atol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = average
            kv[j, i] = average
        end
    end
    return Parameters(mv, sv, ev, kv)
end

function _composition(x, n::Int)
    result = _real_vector(x, "x")
    length(result) == n ||
        throw(ArgumentError("x must have the same length as m"))
    all(v -> v >= 0.0, result) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(result)
    (total > 0.0 && abs(total - 1.0) <= 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one within 1e-10"))
    result ./= total
    return result
end

function _molar_masses(molar_mass_g_mol, n::Int)
    masses = _real_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar_mass_g_mol must have the same length as m"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses ./ 1000.0
end

function _phase(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    result = lowercase(strip(String(phase)))
    result in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return result
end

# Preparation also accepts Jet temperature/composition. Composition is deliberately
# NOT normalized here: Appendix A composition derivatives are unconstrained.
function _prepare(T, x, p::Parameters)
    n = length(p.m)
    d = [
        p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        for i in 1:n
    ]

    q0 = zero(T + x[1])
    q1 = zero(q0)
    q2 = zero(q0)
    q3 = zero(q0)
    for i in 1:n
        weight = x[i] * p.m[i]
        q0 = q0 + weight
        q1 = q1 + weight * d[i]
        q2 = q2 + weight * d[i]^2
        q3 = q3 + weight * d[i]^3
    end

    f1 = (q0 - 1.0) / q0
    f2 = (q0 - 1.0) * (q0 - 2.0) / q0^2
    a = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    b = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]

    s1 = zero(q0)
    s2 = zero(q0)
    for i in 1:n
        for j in 1:n
            sigmaij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
            epsilonij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                        (1.0 - p.kij[i, j])
            reduced_energy = epsilonij / T
            weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
            s1 = s1 + weight * reduced_energy
            s2 = s2 + weight * reduced_energy^2
        end
    end

    return (
        d=d,
        mbar=q0,
        q2=q2,
        c=(pi / 6.0) * q3,
        hsA=3.0 * q1 * q2 / (q0 * q3),
        hsB=q2^3 / (q0 * q3^2),
        chain=[x[i] * (p.m[i] - 1.0) for i in 1:n],
        a=a,
        b=b,
        s1=s1,
        s2=s2,
    )
end

function _finite_preparation(pre)
    scalars = (pre.mbar, pre.q2, pre.c, pre.hsA, pre.hsB, pre.s1, pre.s2)
    return all(isfinite, scalars) && pre.c > 0.0 &&
           all(isfinite, pre.d) && all(isfinite, pre.chain) &&
           all(isfinite, pre.a) && all(isfinite, pre.b)
end

function _polynomial(coefficients, eta)
    result = coefficients[7]
    for i in 6:-1:1
        result = result * eta + coefficients[i]
    end
    return result
end

# nr is molecular number density in angstrom^-3.
# Factoring the zeta ratios removes every division by density, including at zero.
function _helmholtz(pre, nr)
    eta = pre.c * nr
    om = 1.0 - eta
    zeta2 = (pi / 6.0) * nr * pre.q2

    ahs = pre.hsA * eta / om +
          pre.hsB * eta / om^2 +
          (pre.hsB - 1.0) * log1p(-eta)

    ahc = pre.mbar * ahs
    for i in eachindex(pre.d)
        di = pre.d[i]
        gminus1 = eta / om +
                  1.5 * di * zeta2 / om^2 +
                  0.5 * di^2 * zeta2^2 / om^3
        ahc = ahc - pre.chain[i] * log1p(gminus1)
    end

    i1 = _polynomial(pre.a, eta)
    i2 = _polynomial(pre.b, eta)
    inverse_c1 = 1.0 +
        pre.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - pre.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)

    adisp = -2.0 * pi * nr * i1 * pre.s1 -
            pi * nr * pre.mbar * i2 * pre.s2 / inverse_c1
    return ahc + adisp
end

function _p_eta(pre, T::Float64, eta::Float64)
    nr = eta / pre.c
    a = _helmholtz(pre, _seed(nr, 1))
    rho = nr / NUMBER_DENSITY_FACTOR
    Z = 1.0 + nr * a.d[1]
    pressure = R * T * rho * Z
    slope = R * T / (NUMBER_DENSITY_FACTOR * pre.c) *
            (1.0 + 2.0 * nr * a.d[1] + nr^2 * a.h)
    return (P=pressure, Z=Z, a=a.v, slope=slope, eta=eta, rho=rho)
end

function _finite_pressure(q)
    return all(isfinite, (q.P, q.Z, q.a, q.slope, q.eta, q.rho))
end

function _properties(T::Float64, rho::Float64, x, p::Parameters)
    nr = rho * NUMBER_DENSITY_FACTOR
    xd = [_seed(x[i], i + 2) for i in eachindex(x)]
    pre = _prepare(_seed(T, 2), xd, p)
    a = _helmholtz(pre, _seed(nr, 1))
    Z = 1.0 + nr * a.d[1]
    (isfinite(Z) && Z > 0.0) || return nothing

    lnZ = log(Z)
    mean_derivative = sum(x[i] * a.d[i + 2] for i in eachindex(x))
    lnphi = [
        a.v + Z - 1.0 + a.d[i + 2] - mean_derivative - lnZ
        for i in eachindex(x)
    ]
    Ares = R * T * a.v
    Hres = R * T * (-T * a.d[2] + Z - 1.0)
    Sres = -R * (a.v + T * a.d[2])
    Sres_PT = Sres + R * lnZ
    pressure = R * T * rho * Z
    dpdrho = R * T * (1.0 + 2.0 * nr * a.d[1] + nr^2 * a.h)

    all(isfinite, (Ares, Hres, Sres, Sres_PT, pressure, dpdrho)) ||
        return nothing
    all(isfinite, lnphi) || return nothing

    return (
        Z=Z,
        Ares=Ares,
        Hres=Hres,
        Sres=Sres,
        Sres_PT=Sres_PT,
        lnphi=lnphi,
        pressure=pressure,
        dpdrho=dpdrho,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Returns P_Pa, Z, Ares_J_mol, and converged. Zero density is supported.
A negative calculated pressure is returned as an EOS value, not as a stable state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(p.m))
    pre = _prepare(T, xv, p)

    if !_finite_preparation(pre)
        return (
            P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
            message="Nonfinite prepared EOS parameters.",
        )
    end

    eta = pre.c * rho * NUMBER_DENSITY_FACTOR
    (isfinite(eta) && 0.0 <= eta < ETA_LIMIT) ||
        throw(DomainError(eta, "packing fraction must be below pi/(3*sqrt(2))"))
    q = _p_eta(pre, T, eta)
    if !_finite_pressure(q)
        return (
            P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
            message="Nonfinite EOS evaluation.",
        )
    end
    return (
        P_Pa=q.P, Z=q.Z, Ares_J_mol=R * T * q.a, converged=true,
        message="",
    )
end