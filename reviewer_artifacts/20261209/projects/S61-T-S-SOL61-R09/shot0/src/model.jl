# Gross and Sadowski (2001), Table 1, ordered by powers eta^0 ... eta^6.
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

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(DomainError(v, "$label must be finite and strictly positive"))
    return z
end

function _nonnegative(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    z = Float64(v)
    isfinite(z) && z >= 0.0 ||
        throw(DomainError(v, "$label must be finite and nonnegative"))
    return z
end

function _vector(v, label)
    v isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real && isfinite(t), v) ||
        throw(ArgumentError("$label must contain finite real numbers"))
    z = Float64.(collect(v))
    all(isfinite, z) ||
        throw(ArgumentError("$label cannot be represented as finite Float64 values"))
    return z
end

function _inputs(x, m, sigma, epsilon, kij)
    xv = _vector(x, "composition")
    mv = _vector(m, "segment numbers")
    sv = _vector(sigma, "segment diameters")
    ev = _vector(epsilon, "segment energies")
    n = length(xv)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == length(sv) == length(ev) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(t -> t >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx
    all(t -> t > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t > 0.0, ev) ||
        throw(ArgumentError("epsilon/k must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = v
            kv[j, i] = v
        end
    end
    return xv, mv, sv, ev, kv
end

function _masses(v, n)
    masses = _vector(v, "molar masses")
    length(masses) == n ||
        throw(DimensionMismatch("molar masses must match component count"))
    all(t -> t > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive, in g/mol"))
    return masses
end

# Internal functions deliberately accept complex T, density, and unconstrained
# composition. This gives derivatives of A.4/A.10 without differentiating an
# input normalization or changing total number density.
function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T)) for i in 1:n]
    s = ntuple(k -> sum(x[i] * m[i] * d[i]^(k - 1) for i in 1:n), 4)
    mb = s[1]
    u = (mb - 1.0) / mb
    v = u * (mb - 2.0) / mb
    a = ntuple(i -> A0[i] + u * A1[i] + v * A2[i], 7)
    b = ntuple(i -> B0[i] + u * B1[i] + v * B2[i], 7)
    Q1 = zero(mb / T)
    Q2 = zero(mb / T)
    for i in 1:n, j in 1:n
        sig = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sig^3
        et = eij / T
        Q1 += w * et
        Q2 += w * et^2
    end
    # zeta_n = (pi/6) * rho_mol * N_A * 1e-30 * s_n.
    c3 = (pi / 6.0) * N_A * ANGSTROM_CUBED * s[4]
    return (d=d, s=s, mb=mb, a=a, b=b, Q1=Q1, Q2=Q2,
            x=x, m=m, c3=c3)
end

function _poly(coeff, eta)
    v = coeff[end]
    for i in (length(coeff) - 1):-1:1
        v = v * eta + coeff[i]
    end
    return v
end

function _core(rho, ctx)
    s0, s1, s2, s3 = ctx.s
    c = (pi / 6.0) * rho * N_A * ANGSTROM_CUBED
    eta = c * s3
    z2 = c * s2
    q = 1.0 - eta
    mb = ctx.mb

    # A.6 algebraically rewritten to avoid division by density and cancellation
    # of large terms as rho -> 0. log1p retains the dilute-gas limit.
    ratio = s2^3 / (s0 * s3^2)
    ahs = 3.0 * c * s1 * s2 / (s0 * q) +
          ratio * eta / q^2 + (ratio - 1.0) * log1p(-eta)
    zhs = eta / q + 3.0 * c * s1 * s2 / (s0 * q^2) +
          c^2 * s2^3 * (3.0 - eta) / (s0 * q^3)
    ahc = mb * ahs
    zhc = mb * zhs
    for i in eachindex(ctx.x)
        h = ctx.d[i] / 2.0
        gex = eta / q + h * 3.0 * z2 / q^2 +
              h^2 * 2.0 * z2^2 / q^3
        rg = eta / q^2 +
             h * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
             h^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        w = ctx.x[i] * (ctx.m[i] - 1.0)
        ahc -= w * log1p(gex)
        zhc -= w * rg / (1.0 + gex)
    end

    f = (8.0 * eta - 2.0 * eta^2) / q^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (q^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + mb * f + (1.0 - mb) * g)
    C2 = -C1^2 * (
        mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mb) * (2.0 * eta^3 + 12.0 * eta^2 -
                     48.0 * eta + 40.0) / (q^3 * (2.0 - eta)^3))
    I1 = _poly(ctx.a, eta)
    I2 = _poly(ctx.b, eta)
    D1 = _poly(ntuple(i -> i * ctx.a[i], 7), eta)
    D2 = _poly(ntuple(i -> i * ctx.b[i], 7), eta)
    number_density = rho * N_A * ANGSTROM_CUBED
    adisp = -2.0 * pi * number_density * I1 * ctx.Q1 -
             pi * number_density * mb * C1 * I2 * ctx.Q2
    zdisp = -2.0 * pi * number_density * D1 * ctx.Q1 -
             pi * number_density * mb * (C1 * D2 + C2 * eta * I2) * ctx.Q2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta,
            a_hc=ahc, a_disp=adisp)
end

function _chemical(T, rho, x, m, sigma, epsilon, kij,
                   ctx=_context(T, x, m, sigma, epsilon, kij))
    q = _core(rho, ctx)
    h = 1.0e-20
    grad = zeros(length(x))
    for k in eachindex(x)
        xc = complex.(x)
        xc[k] += complex(0.0, h)
        cx = _context(T, xc, m, sigma, epsilon, kij)
        grad[k] = imag(_core(rho, cx).a) / h
    end
    weighted = sum(x .* grad)
    mu = q.a .+ (q.Z - 1.0) .+ grad .- weighted
    return q, mu
end

function _gibbs_reduced(rho, ctx)
    q = _core(rho, ctx)
    q.Z > 0.0 || return Inf
    return q.a + q.Z - 1.0 - log(q.Z)
end