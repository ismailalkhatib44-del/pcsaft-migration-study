# Gross and Sadowski (2001), Table 1, as reproduced in the supplied
# Cordier Fortran implementation. Tuples are immutable.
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
    kij::Matrix{Float64}
end

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(values))
    all(isfinite, v) ||
        throw(ArgumentError("$name must contain only finite values"))
    return v
end

function _positive_vector(values, name)
    v = _vector(values, name)
    all(t -> t > 0, v) ||
        throw(ArgumentError("$name must contain positive values"))
    return v
end

function _parameters(m, sigma, epsilon, kij)
    mm = _positive_vector(m, "segment counts")
    ss = _positive_vector(sigma, "segment diameters")
    ee = _positive_vector(epsilon, "segment energies")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vector lengths differ"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    k = Matrix{Float64}(kij)
    all(isfinite, k) ||
        throw(ArgumentError("kij must be finite"))
    maximum(abs.(k - transpose(k))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(k[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    k = (k + transpose(k)) / 2
    for i in 1:n
        k[i, i] = 0
    end
    return Parameters(mm, ss, ee, k)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n ||
        throw(ArgumentError("composition has the wrong length"))
    all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xx)
    s > 0 && abs(s - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx / s
end

# The kernel deliberately accepts complex temperature or unconstrained
# complex mole-fraction perturbations. Public validation occurs outside it.
# Composition derivatives are taken at fixed molecular density, not fixed
# mass density or fixed packing fraction.
function _context(T, x, p)
    n = length(p.m)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    f1 = (mb - 1) / mb
    f2 = (mb - 1) * (mb - 2) / mb^2
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    e1 = zero(mb + T)
    e2 = zero(mb + T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 += w * eij
        e2 += w * eij^2
    end
    return (T=T, x=x, d=d, m=p.m, mb=mb, s2=s2, s3=s3,
            r1=s1 * s2 / (mb * s3), r2=s2^3 / (mb * s3^2),
            aa=aa, bb=bb, e1=e1, e2=e2,
            factor=(pi / 6) * N_A * ANGSTROM3 * s3)
end

# a = Ares/(RT); Z includes its ideal-gas contribution.
# Moment-ratio forms remove the apparent 0/0 singularities at zero density.
function _ateta(c, eta)
    q = 1 - eta
    z2 = eta * c.s2 / c.s3
    ahs = 3 * eta * c.r1 / q + eta * c.r2 / q^2 +
          (c.r2 - 1) * log1p(-eta)
    zhs = eta / q + 3 * eta * c.r1 / q^2 +
          eta^2 * (3 - eta) * c.r2 / q^3
    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        halfd = c.d[i] / 2
        gm1 = eta / q + halfd * 3 * z2 / q^2 +
              halfd^2 * 2 * z2^2 / q^3
        g = 1 + gm1
        rhog = eta / q^2 +
               halfd * (3 * z2 / q^2 + 6 * z2 * eta / q^3) +
               halfd^2 * (4 * z2^2 / q^3 + 6 * z2^2 * eta / q^4)
        w = c.x[i] * (c.m[i] - 1)
        ahc -= w * log1p(gm1)
        zhc -= w * rhog / g
    end

    i1 = zero(eta + c.mb)
    i2 = zero(i1)
    di1 = zero(i1)
    di2 = zero(i1)
    for j in 7:-1:1
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
        di1 = di1 * eta + j * c.aa[j]
        di2 = di2 * eta + j * c.bb[j]
    end
    c1 = inv(1 + c.mb * (8 * eta - 2 * eta^2) / q^4 +
             (1 - c.mb) * (20 * eta - 27 * eta^2 +
                          12 * eta^3 - 2 * eta^4) / (q^2 * (2 - eta)^2))
    c2 = -c1^2 *
         (c.mb * (-4 * eta^2 + 20 * eta + 8) / q^5 +
          (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (q^3 * (2 - eta)^3))
    number_density_A3 = 6 * eta / (pi * c.s3)
    adisp = -2 * pi * number_density_A3 * i1 * c.e1 -
            pi * number_density_A3 * c.mb * c1 * i2 * c.e2
    zdisp = -2 * pi * number_density_A3 * di1 * c.e1 -
            pi * number_density_A3 * c.mb *
            (c1 * di2 + c2 * eta * i2) * c.e2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

function _chemical(c, rho, p)
    v = _ateta(c, rho * c.factor)
    dx = zeros(length(c.x))
    h = 1.0e-20
    for i in eachindex(c.x)
        xc = ComplexF64.(c.x)
        xc[i] += complex(0, h)
        cc = _context(c.T, xc, p)
        dx[i] = imag(_ateta(cc, rho * cc.factor).a) / h
    end
    mu = dx .+ (v.a + v.Z - 1 - dot(c.x, dx))
    return (a=v.a, Z=v.Z, mu=mu)
end

_reduced_pressure(c, eta) = eta * _ateta(c, eta).Z

function _dq(c, eta)
    h = 1.0e-20
    return imag(_reduced_pressure(c, complex(eta, h))) / h
end

_gibbs(v) = v.a + v.Z - 1 - log(v.Z)