# Gross and Sadowski (2001), Table 1, as supplied in Cordier's Fortran.
# Each tuple contains the coefficients of the three chain-length terms.
const DISP_A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449,  0.1860531159,  0.4527842806),
    (2.6861347891, -2.5030047259,  0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const DISP_B = (
    (0.7240946941, -0.5755498075,  0.0976883116),
    (2.2382791861,  0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

# This kernel deliberately accepts complex temperature, composition, and
# density. Complex-step differentiation then uses the same Helmholtz
# expression as the real calculation, without finite-difference subtraction.
function _cache(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    s0 = sum(x[i] * p.m[i] for i in 1:n)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    q = (pi / 6) * NA * ANGSTROM3 * s3

    f1 = (s0 - 1) / s0
    f2 = (s0 - 1) * (s0 - 2) / s0^2
    aa = ntuple(i -> DISP_A[i][1] + f1*DISP_A[i][2] + f2*DISP_A[i][3], 7)
    bb = ntuple(i -> DISP_B[i][1] + f1*DISP_B[i][2] + f2*DISP_B[i][3], 7)

    e1 = zero(T + s0)
    e2 = zero(T + s0)
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eij_T = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        e1 += weight * eij_T
        e2 += weight * eij_T^2
    end

    return (T=T, x=x, m=p.m, d=d, mbar=s0, s3=s3,
            moment2ratio=s2/s3,
            hsA=s1*s2/(s0*s3), hsB=s2^3/(s0*s3^2),
            a=aa, b=bb, e1=e1, e2=e2, q=q, scale=R*T/q)
end

# Returns Ares/(RT) and total Z. Moment ratios avoid divisions by density
# and cancellation at the zero-density limit.
function _az(c, eta)
    v = 1 - eta
    zeta2 = eta * c.moment2ratio
    rho_number_A3 = 6 * eta / (pi * c.s3)

    ahs = 3*c.hsA*eta/v + c.hsB*eta/v^2 + (c.hsB - 1)*log1p(-eta)
    zhs = eta/v + 3*c.hsA*eta/v^2 + c.hsB*eta^2*(3 - eta)/v^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        di = c.d[i]
        g = 1/v + (3/2)*di*zeta2/v^2 + (1/2)*di^2*zeta2^2/v^3
        rhodg = eta/v^2 +
                (di/2)*(3*zeta2/v^2 + 6*zeta2*eta/v^3) +
                (di^2/4)*(4*zeta2^2/v^3 + 6*zeta2^2*eta/v^4)
        w = c.x[i] * (c.m[i] - 1)
        ahc -= w * log(g)
        zhc -= w * rhodg / g
    end

    c1 = 1 / (1 +
        c.mbar * (8*eta - 2*eta^2)/v^4 +
        (1 - c.mbar) * (20*eta - 27*eta^2 + 12*eta^3 - 2*eta^4) /
        (v^2 * (2 - eta)^2))

    c2 = -c1^2 * (
        c.mbar * (-4*eta^2 + 20*eta + 8)/v^5 +
        (1 - c.mbar) * (2*eta^3 + 12*eta^2 - 48*eta + 40) /
        (v^3 * (2 - eta)^3))

    i1 = zero(eta + c.mbar)
    i2 = zero(eta + c.mbar)
    j1 = zero(eta + c.mbar)
    j2 = zero(eta + c.mbar)
    for k in 7:-1:1
        i1 = i1*eta + c.a[k]
        i2 = i2*eta + c.b[k]
        # j = d(eta*I)/deta; coefficient index k corresponds to power k-1.
        j1 = j1*eta + k*c.a[k]
        j2 = j2*eta + k*c.b[k]
    end

    adisp = -2*pi*rho_number_A3*i1*c.e1 -
             pi*rho_number_A3*c.mbar*c1*i2*c.e2
    zdisp = -2*pi*rho_number_A3*j1*c.e1 -
             pi*rho_number_A3*c.mbar*(c1*j2 + c2*eta*i2)*c.e2
    return ahc + adisp, 1 + zhc + zdisp
end

function _pressure(c, eta)
    _, z = _az(c, eta)
    return c.scale * eta * z
end

# dP/d(rho_mol)/(RT), evaluated without subtracting nearly equal pressures.
function _slope(c, eta)
    _, z = _az(c, complex(eta, CS_STEP))
    return real(z) + eta * imag(z) / CS_STEP
end

function _gibbs(c, eta)
    a, z = _az(c, eta)
    z > 0 || return Inf
    return a + z - 1 - log(z)
end

function _mu(T, rho, x, p, c=_cache(T, x, p))
    a, z = _az(c, rho*c.q)
    grad = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, CS_STEP)
        cc = _cache(T, xc, p)
        ac, _ = _az(cc, rho*cc.q)
        grad[i] = imag(ac) / CS_STEP
    end
    weighted = sum(x .* grad)
    return [a + z - 1 + grad[i] - weighted for i in eachindex(x)]
end