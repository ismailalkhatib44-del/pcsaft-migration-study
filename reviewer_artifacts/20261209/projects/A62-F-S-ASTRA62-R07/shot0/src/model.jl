# Gross and Sadowski (2001), Table 1. Each tuple runs from order 0 to 6.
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

struct Fluid{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    epsilon::NTuple{N,Float64}
    k::Float64
end

function _realvalue(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$label must be finite"))
    return z
end

function _positive(v, label)
    z = _realvalue(v, label)
    z > 0.0 || throw(ArgumentError("$label must be positive"))
    return z
end

function _checkvector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(DimensionMismatch("$label must have length $n"))
end

function _positive_vector(v, n, label)
    _checkvector(v, n, label)
    return ntuple(i -> _positive(v[i], "$label at index $i"), n)
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) || throw(DimensionMismatch("one or two components are required"))
    xx = ntuple(i -> _realvalue(x[i], "mole fraction"), n)
    all(v -> v >= 0.0 && v <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(xx)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx = ntuple(i -> xx[i] / total, n)
    mm = _positive_vector(m, n, "segment number")
    ss = _positive_vector(sigma_A, n, "segment diameter")
    ee = _positive_vector(epsilon_K, n, "segment energy in kelvin")

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    for i in 1:n
        abs(_realvalue(kij[i, i], "kij diagonal")) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _realvalue(kij[1, 2], "kij[1,2]")
        k21 = _realvalue(kij[2, 1], "kij[2,1]")
        isapprox(k12, k21; rtol=1.0e-12, atol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k12 + 0.5 * k21
    end
    return Fluid(mm, ss, ee, k), xx
end

# The mixture is independent of density. All expressions remain analytic
# under small complex perturbations of temperature or composition.
function _mixture(f::Fluid{N}, T, x) where {N}
    d = ntuple(i -> f.sigma[i] *
                   (1.0 - 0.12 * exp(-3.0 * f.epsilon[i] / T)), N)
    w = ntuple(i -> x[i] * f.m[i], N)
    m0 = sum(w)
    m1 = sum(w[i] * d[i] for i in 1:N)
    m2 = sum(w[i] * d[i]^2 for i in 1:N)
    m3 = sum(w[i] * d[i]^3 for i in 1:N)

    # eta = b * rho_mol_m3. Moment ratios remove all divisions by density.
    b = (pi / 6.0) * NUMBER_FACTOR * m3
    h1 = 3.0 * m1 * m2 / (m0 * m3)
    h2 = m2^3 / (m0 * m3^2)
    contact = ntuple(i -> 0.5 * d[i] * m2 / m3, N)
    bonds = ntuple(i -> x[i] * (f.m[i] - 1.0), N)

    u1 = (m0 - 1.0) / m0
    u2 = u1 * (m0 - 2.0) / m0
    ca = ntuple(i -> A0[i] + u1 * A1[i] + u2 * A2[i], 7)
    cb = ntuple(i -> B0[i] + u1 * B1[i] + u2 * B2[i], 7)

    # A.12-A.15, including both orders of each unlike pair.
    mix1 = zero(m3)
    mix2 = zero(m3)
    for i in 1:N
        for j in 1:N
            sij = 0.5 * (f.sigma[i] + f.sigma[j])
            eij = i == j ? f.epsilon[i] :
                  sqrt(f.epsilon[i]) * sqrt(f.epsilon[j]) * (1.0 - f.k)
            reduced = eij / T
            pair = w[i] * w[j] * sij^3
            mix1 += pair * reduced
            mix2 += pair * reduced^2
        end
    end

    # Substitution of number density = 6 eta / (pi m3) in A.10.
    cdisp1 = -12.0 * mix1 / m3
    cdisp2 = -6.0 * m0 * mix2 / m3
    return (b=b, mbar=m0, h1=h1, h2=h2, contact=contact, bonds=bonds,
            ca=ca, cb=cb, cdisp1=cdisp1, cdisp2=cdisp2)
end

function _composition_mixture(f::Fluid{2}, T, x)
    return _mixture(f, T, (complex(x[1], CS_STEP),
                           complex(x[2], -CS_STEP)))
end

# Horner recurrence for I and dI/deta.
@inline function _polynomial(c, eta)
    value = c[7] + zero(eta)
    deriv = zero(value)
    for j in 6:-1:1
        deriv = deriv * eta + value
        value = value * eta + c[j]
    end
    return value, deriv
end

# C1 and C2 of A.11 and A.31.
@inline function _compressibility_terms(mbar, eta)
    u = inv(1.0 - eta)
    v = u / (2.0 - eta)
    t1 = eta * (8.0 - 2.0 * eta) * u^4
    t2 = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) * v^2
    c1 = inv(1.0 + mbar * t1 + (1.0 - mbar) * t2)
    dt1 = (8.0 + eta * (20.0 - 4.0 * eta)) * u^5
    dt2 = (40.0 + eta * (-48.0 + eta * (12.0 + 2.0 * eta))) * v^3
    c2 = -c1^2 * (mbar * dt1 + (1.0 - mbar) * dt2)
    return c1, c2
end

@inline function _dispersion(s, eta)
    i1, di1 = _polynomial(s.ca, eta)
    i2, di2 = _polynomial(s.cb, eta)
    c1, c2 = _compressibility_terms(s.mbar, eta)
    a = eta * (s.cdisp1 * i1 + s.cdisp2 * c1 * i2)
    z = eta * (s.cdisp1 * (i1 + eta * di1) +
               s.cdisp2 * (c1 * (i2 + eta * di2) + eta * c2 * i2))
    return a, z
end

@inline _logone(x::Real) = log1p(x)
@inline _logone(x::Complex) = log(1.0 + x)

# A.4-A.7. The contact function factors as
# g_ii = (1 + q_i w)(1 + 2 q_i w)/(1 - eta), w = eta/(1-eta).
@inline function _helmholtz(s, eta)
    u = inv(1.0 - eta)
    w = eta * u
    l = _logone(-eta)
    ahs = s.h1 * w + s.h2 * w * u + (s.h2 - 1.0) * l
    ahc = s.mbar * ahs
    for i in eachindex(s.bonds)
        t = s.contact[i] * w
        lng = -l + _logone(t) + _logone(2.0 * t)
        ahc -= s.bonds[i] * lng
    end
    adisp, _ = _dispersion(s, eta)
    return ahc + adisp
end

# Analytic eta * dares/deta, evaluated without taking numerical differences.
@inline function _zres(s, eta)
    u = inv(1.0 - eta)
    w = eta * u
    zhs = w + s.h1 * w * u + s.h2 * w^2 * (3.0 - eta) * u
    zhc = s.mbar * zhs
    for i in eachindex(s.bonds)
        t = s.contact[i] * w
        dlogg = w + t * u * (inv(1.0 + t) + 2.0 / (1.0 + 2.0 * t))
        zhc -= s.bonds[i] * dlogg
    end
    _, zdisp = _dispersion(s, eta)
    return zhc + zdisp
end

# Dimensionless isothermal mechanical slope, d(P/RT)/d(rho).
@inline function _slope(s, eta)
    z = 1.0 + _zres(s, complex(eta, CS_STEP))
    return real(z) + eta * (imag(z) / CS_STEP)
end

@inline _reduced_pressure(s, eta) = eta * (1.0 + _zres(s, eta)) / s.b