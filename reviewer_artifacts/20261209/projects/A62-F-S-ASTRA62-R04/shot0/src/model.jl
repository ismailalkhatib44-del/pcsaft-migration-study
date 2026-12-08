# Gross and Sadowski (2001), Table 1.
# Each tuple is ordered by increasing polynomial power, beginning at zero.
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

struct Components{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    energy::NTuple{N,Float64}
    k::Float64
end

function _number(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) || throw(ArgumentError("$label must be finite"))
    return w
end

function _positive(v, label)
    w = _number(v, label)
    w > 0 || throw(ArgumentError("$label must be positive"))
    return w
end

function _vector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    return ntuple(i -> _positive(v[i], label), n)
end

function _inputs(T, x, m, sigma, energy, kij)
    temp = _positive(T, "temperature")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    xx = ntuple(i -> _number(x[i], "mole fraction"), n)
    all(v -> 0.0 <= v <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(xx)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx = ntuple(i -> xx[i] / total, n)
    mm = _vector(m, n, "segment number")
    ss = _vector(sigma, n, "segment diameter")
    ee = _vector(energy, n, "segment energy")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be a $n by $n matrix"))
    for i in 1:n
        abs(_number(kij[i,i], "diagonal kij")) <= 1.0e-14 ||
            throw(ArgumentError("kij must have zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _number(kij[1,2], "kij")
        k21 = _number(kij[2,1], "kij")
        isapprox(k12, k21, atol=1.0e-14, rtol=1.0e-12) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * (k12 + k21)
    end
    return temp, xx, Components(mm, ss, ee, k)
end

# Composition and temperature dependent quantities. This function also
# accepts complex perturbations to compute derivatives at fixed density.
function _mix(T, x, c::Components{N}) where {N}
    d = ntuple(i -> c.sigma[i] *
        (1 - 0.12 * exp(-3 * c.energy[i] / T)), N)
    w = ntuple(i -> x[i] * c.m[i], N)
    mb = sum(w)
    s1 = zero(T + x[1])
    s2 = zero(s1)
    s3 = zero(s1)
    e1 = zero(s1)
    e2 = zero(s1)
    for i in 1:N
        s1 += w[i] * d[i]
        s2 += w[i] * d[i]^2
        s3 += w[i] * d[i]^3
        for j in 1:N
            sij = (c.sigma[i] + c.sigma[j]) / 2
            eij = sqrt(c.energy[i] * c.energy[j])
            if i != j
                eij *= 1 - c.k
            end
            t = eij / T
            v = w[i] * w[j] * sij^3
            e1 += v * t
            e2 += v * t^2
        end
    end

    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    # Factoring the density out of the zeta moments avoids divisions
    # by zero in the dilute limit of Appendix A.6.
    h1 = 3 * s1 * s2 / s3
    h2 = s2^3 / s3^2
    q = ntuple(i -> d[i] * s2 / (2 * s3), N)
    links = ntuple(i -> x[i] * (c.m[i] - 1), N)
    return (b=PACK * s3, mb=mb, h1=h1, h2=h2, hlog=h2-mb,
            q=q, links=links, ac=ac, bc=bc,
            disp1=-12 * e1 / s3, disp2=-6 * mb * e2 / s3)
end

# Polynomial and derivative via simultaneous Horner recurrence.
@inline function _poly(a, e)
    v = a[7]
    dv = zero(v + e)
    for j in 6:-1:1
        dv = dv * e + v
        v = v * e + a[j]
    end
    return v, dv
end

# A.11 and A.31.
@inline function _compress(mb, e)
    u = 1 - e
    v = u * (2 - e)
    f = e * (8 - 2 * e) / u^4
    g = e * (20 + e * (-27 + e * (12 - 2 * e))) / v^2
    c1 = inv(1 + mb * f + (1 - mb) * g)
    df = (8 + e * (20 - 4 * e)) / u^5
    dg = (40 + e * (-48 + e * (12 + 2 * e))) / v^3
    c2 = -c1^2 * (mb * df + (1 - mb) * dg)
    return c1, c2
end

# Reduced residual molar Helmholtz energy, Ares/(RT).
# The diagonal contact value is (1+t)(1+2t)/(1-eta).
function _helm(p, e)
    u = 1 - e
    lu = log1p(-e)
    hc = p.h1 * e / u + p.h2 * e / u^2 + p.hlog * lu
    for i in eachindex(p.q)
        t = p.q[i] * e / u
        hc -= p.links[i] * (log1p(t) + log1p(2 * t) - lu)
    end
    i1, _ = _poly(p.ac, e)
    i2, _ = _poly(p.bc, e)
    c1, _ = _compress(p.mb, e)
    return hc + e * (p.disp1 * i1 + p.disp2 * c1 * i2)
end

# Analytic density derivative eta * d(Ares/RT)/deta.
function _zres(p, e)
    u = 1 - e
    hc = p.h1 * e / u^2 + p.h2 * e * (1 + e) / u^3 -
         p.hlog * e / u
    for i in eachindex(p.q)
        q = p.q[i]
        hc -= p.links[i] * e / u *
              (1 + q / (u + q * e) + 2 * q / (u + 2 * q * e))
    end
    i1, di1 = _poly(p.ac, e)
    i2, di2 = _poly(p.bc, e)
    c1, c2 = _compress(p.mb, e)
    disp = e * (p.disp1 * (i1 + e * di1) +
                p.disp2 * (c1 * (i2 + e * di2) + e * c2 * i2))
    return hc + disp
end

@inline _pred(p, e) = e * (1 + _zres(p, e))

# Dimensionless isothermal pressure slope, (dP/drho)/(RT).
@inline function _slope(p, e)
    return imag(_pred(p, complex(e, CS))) / CS
end

# Binary tangent derivative along (dx1,dx2) = (1,-1), at fixed T,rho.
# This includes the explicit derivative of the chain-link weights.
function _composition_derivatives(T, rho, x, c::Components{2})
    xx = (complex(x[1], CS), complex(x[2], -CS))
    p = _mix(T, xx, c)
    e = rho * p.b
    return imag(_helm(p, e)) / CS, imag(_zres(p, e)) / CS
end

function _temperature_derivative(T, rho, x, c)
    p = _mix(complex(T, CS * T), x, c)
    return imag(_helm(p, rho * p.b)) / CS
end