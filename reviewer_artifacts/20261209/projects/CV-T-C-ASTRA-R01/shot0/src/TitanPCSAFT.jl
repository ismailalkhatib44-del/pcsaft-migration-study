module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_PER_A3 = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Tuple indices correspond to i = 0:6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    isfinite(value) && value > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    result = Float64(value)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$name is outside the supported Float64 range"))
    return result
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real && isfinite(v), value) ||
        throw(ArgumentError("$name must contain finite real numbers"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$name is outside the supported Float64 range"))
    return result
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "T_K")
    composition = _vector(x, "x")
    segments = _vector(m, "m")
    diameters = _vector(sigma, "sigma_A")
    energies = _vector(epsilon, "epsilon_K")
    n = length(composition)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(segments) == n && length(diameters) == n && length(energies) == n ||
        throw(DimensionMismatch("component parameter vectors must match x"))
    all(v -> v >= 0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    isfinite(total) && abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-10"))
    composition ./= total
    all(v -> v > 0, segments) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, diameters) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0, energies) ||
        throw(ArgumentError("segment energies must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    interaction = Float64.(Matrix(kij))
    all(isfinite, interaction) ||
        throw(ArgumentError("kij is outside the supported Float64 range"))
    for i in 1:n
        abs(interaction[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            a = interaction[i, j]
            b = interaction[j, i]
            abs(a - b) <= 1.0e-12 * max(1.0, abs(a), abs(b)) ||
                throw(ArgumentError("kij must be symmetric"))
            interaction[i, j] = interaction[j, i] = (a + b) / 2.0
        end
    end
    pair1 = zeros(n, n)
    pair2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sigmaij = (diameters[i] + diameters[j]) / 2.0
        epsilonij = sqrt(energies[i]) * sqrt(energies[j]) *
                    (1.0 - interaction[i, j])
        factor = segments[i] * segments[j] * sigmaij^3
        pair1[i, j] = factor * epsilonij
        pair2[i, j] = factor * epsilonij^2
    end
    all(isfinite, pair1) && all(isfinite, pair2) ||
        throw(ArgumentError("component parameters overflow Float64 mixing rules"))
    return temperature, composition,
           Parameters(segments, diameters, energies, pair1, pair2)
end

function _masses(value, n)
    masses = _vector(value, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar masses must match x"))
    all(v -> v > 0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

# This internal function deliberately does not normalize x. Composition
# differentiation requires independent x_k at fixed molecular density.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    m0 = zero(T + x[1])
    m1 = zero(m0)
    m2 = zero(m0)
    m3 = zero(m0)
    q1 = zero(m0)
    q2 = zero(m0)
    for i in 1:n
        xm = x[i] * p.m[i]
        m0 += xm
        m1 += xm * d[i]
        m2 += xm * d[i]^2
        m3 += xm * d[i]^3
        for j in 1:n
            xx = x[i] * x[j]
            q1 += xx * p.pair1[i, j]
            q2 += xx * p.pair2[i, j]
        end
    end
    f1 = (m0 - 1.0) / m0
    f2 = f1 * (m0 - 2.0) / m0
    ca = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    cb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    vseg = (pi / 6.0) * m3
    return (T=T, x=x, m=p.m, d=d, mbar=m0, m2=m2, m3=m3,
            r1=m1 * m2 / (m0 * m3),
            r2=m2^3 / (m0 * m3^2),
            vseg=vseg, b=vseg * NUMBER_PER_A3,
            q1=q1 / T, q2=q2 / T^2, ca=ca, cb=cb)
end

# a = Ares/(N k T) = Ares_molar/(R T).
# The moment-ratio form of A.6 removes divisions by density and remains
# regular at rho = 0. log1p preserves the dilute limit.
function _aZ(c, eta, number_density)
    u = 1.0 - eta
    zeta2 = eta * c.m2 / c.m3
    ahs = 3.0 * eta * c.r1 / u +
          eta * c.r2 / u^2 + (c.r2 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * eta * c.r1 / u^2 +
          eta^2 * (3.0 - eta) * c.r2 / u^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        gm1 = eta / u + h * 3.0 * zeta2 / u^2 +
              h^2 * 2.0 * zeta2^2 / u^3
        rhodg = eta / u^2 +
                h * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                h^2 * (4.0 * zeta2^2 / u^3 +
                       6.0 * zeta2^2 * eta / u^4)
        weight = c.x[i] * (c.m[i] - 1.0)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rhodg / (1.0 + gm1)
    end

    i1 = c.ca[7]
    i2 = c.cb[7]
    di1 = 7.0 * c.ca[7]
    di2 = 7.0 * c.cb[7]
    for k in 6:-1:1
        i1 = i1 * eta + c.ca[k]
        i2 = i2 * eta + c.cb[k]
        di1 = di1 * eta + k * c.ca[k]
        di2 = di2 * eta + k * c.cb[k]
    end

    # A.11 requires the reciprocal, also identified in the Titan source.
    c1 = inv(1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    c2 = -c1^2 *
         (c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - c.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3))

    adisp = -2.0 * pi * number_density * i1 * c.q1 -
             pi * number_density * c.mbar * c1 * i2 * c.q2
    zdisp = -2.0 * pi * number_density * di1 * c.q1 -
             pi * number_density * c.mbar *
             (c1 * di2 + c2 * eta * i2) * c.q2
    return ahc + adisp, 1.0 + zhc + zdisp
end

_at_eta(c, eta) = _aZ(c, eta, eta / c.vseg)
_at_density(c, rho) = _aZ(c, rho * c.b, rho * NUMBER_PER_A3)

function _check_context(c)
    isfinite(c.b) && c.b > 0 &&
    isfinite(c.r1) && isfinite(c.r2) &&
    isfinite(c.q1) && isfinite(c.q2) ||
        throw(ArgumentError("parameters produce an invalid isotherm"))
    return c
end

function _check_density(c, rho)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    eta = rho * c.b
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported physical domain"))
    return eta
end

# Complex-step derivatives are evaluated on the analytic Helmholtz
# expression, not through a density solver or a normalized composition.
function _chemical(T, rho, x, p::Parameters)
    c = _prepare(T, x, p)
    a, z = _at_density(c, rho)
    gradient = zeros(length(x))
    xc = complex.(x)
    for k in eachindex(x)
        xc[k] = complex(x[k], COMPLEX_STEP)
        ck = _prepare(T, xc, p)
        ak, _ = _at_density(ck, rho)
        gradient[k] = imag(ak) / COMPLEX_STEP
        xc[k] = complex(x[k], 0.0)
    end
    weighted = sum(x .* gradient)
    mu = [a + z - 1.0 + gradient[k] - weighted for k in eachindex(x)]
    return a, z, mu
end

function _temperature_derivative(T, rho, x, p)
    h = COMPLEX_STEP * T
    c = _prepare(complex(T, h), x, p)
    a, _ = _at_density(c, rho)
    return imag(a) / h
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Returns pressure in Pa, full compressibility Z, molar residual Helmholtz
energy in J/mol, and a convergence flag. Zero density is supported.
Negative calculated pressures are possible on nonphysical/unstable branches.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, composition, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    c = _check_context(_prepare(T, composition, p))
    eta = _check_density(c, rho)
    a, z = _at_density(c, rho)
    pressure = rho * R * T * z
    all(isfinite, (a, z, pressure)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    return (P_Pa=pressure, Z=z, Ares_J_mol=R * T * a,
            rho_mol_m3=rho, eta=eta, converged=true)
end

include("equilibrium.jl")

end