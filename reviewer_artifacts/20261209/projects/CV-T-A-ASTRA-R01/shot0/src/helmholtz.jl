# Gross and Sadowski (2001), Table 1. Each row is (c0, c1, c2).
const COEFFICIENT_A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const COEFFICIENT_B = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

# This internal function deliberately does not normalize x: the chemical
# potential requires independent composition derivatives at fixed number density.
# All expressions remain analytic for complex-step differentiation.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i]*(1 - 0.12*exp(-3*p.epsilon[i]/T)) for i in 1:n]
    moments = ntuple(j -> sum(x[i]*p.m[i]*d[i]^(j-1) for i in 1:n), 4)
    mbar = moments[1]
    f1 = (mbar - 1)/mbar
    f2 = f1*(mbar - 2)/mbar
    a = [row[1] + f1*row[2] + f2*row[3] for row in COEFFICIENT_A]
    b = [row[1] + f1*row[2] + f2*row[3] for row in COEFFICIENT_B]

    # epsilon_ij/k = sqrt(epsilon_i/k * epsilon_j/k) * (1-kij).
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigma_ij = (p.sigma[i] + p.sigma[j])/2
        energy_ratio = sqrt(p.epsilon[i]*p.epsilon[j])*(1-p.kij[i,j])/T
        weight = x[i]*x[j]*p.m[i]*p.m[j]*sigma_ij^3
        s1 += weight*energy_ratio
        s2 += weight*energy_ratio^2
    end
    volume_factor = (pi/6)*NUMBER_DENSITY_FACTOR*moments[4]
    return (T=T, x=x, p=p, d=d, moments=moments, mbar=mbar,
            a=a, b=b, s1=s1, s2=s2, volume_factor=volume_factor)
end

# Evaluate I and d(eta*I)/deta using Horner's rule.
function _integral(coefficients, eta)
    integral = coefficients[7]
    derivative = 7*coefficients[7]
    for j in 6:-1:1
        integral = integral*eta + coefficients[j]
        derivative = derivative*eta + j*coefficients[j]
    end
    return integral, derivative
end

function _core(rho, c)
    number_density = NUMBER_DENSITY_FACTOR*rho
    factor = (pi/6)*number_density
    M0, M1, M2, M3 = c.moments
    eta = factor*M3
    zeta2 = factor*M2
    q = 1 - eta

    # Algebraic factoring of A.6 removes divisions by density and makes rho=0
    # regular, without changing composition or temperature derivatives.
    a_hs = 3*factor*M1*M2/(M0*q) +
           factor*M2^3/(M0*M3*q^2) +
           (M2^3/(M0*M3^2) - 1)*log1p(-eta)

    Z_hs = eta/q + 3*factor*M1*M2/(M0*q^2) +
           factor^2*M2^3*(3-eta)/(M0*q^3)

    a_hc = c.mbar*a_hs
    Z_hc = c.mbar*Z_hs
    for i in eachindex(c.x)
        half_d = c.d[i]/2
        gminus1 = eta/q + half_d*3*zeta2/q^2 +
                  half_d^2*2*zeta2^2/q^3
        g = 1 + gminus1
        rho_dg = eta/q^2 +
                 half_d*(3*zeta2/q^2 + 6*zeta2*eta/q^3) +
                 half_d^2*(4*zeta2^2/q^3 + 6*zeta2^2*eta/q^4)
        chain_weight = c.x[i]*(c.p.m[i]-1)
        a_hc -= chain_weight*log1p(gminus1)
        Z_hc -= chain_weight*rho_dg/g
    end

    I1, J1 = _integral(c.a, eta)
    I2, J2 = _integral(c.b, eta)
    C1 = inv(1 + c.mbar*(8*eta - 2*eta^2)/q^4 +
             (1-c.mbar)*(20*eta - 27*eta^2 + 12*eta^3 - 2*eta^4)/
             (q^2*(2-eta)^2))
    C2 = -C1^2*(c.mbar*(-4*eta^2 + 20*eta + 8)/q^5 +
                (1-c.mbar)*(2*eta^3 + 12*eta^2 - 48*eta + 40)/
                (q^3*(2-eta)^3))

    a_disp = -2*pi*number_density*I1*c.s1 -
             pi*number_density*c.mbar*C1*I2*c.s2
    Z_disp = -2*pi*number_density*J1*c.s1 -
             pi*number_density*c.mbar*(C1*J2 + C2*eta*I2)*c.s2

    return (a=a_hc+a_disp, Z=1+Z_hc+Z_disp, eta=eta)
end

function _lnphi(rho, c, values=_core(rho, c))
    values.Z > 0 ||
        throw(DomainError(values.Z, "fugacity requires positive pressure and Z"))
    n = length(c.x)
    if n == 1
        return [values.a + values.Z - 1 - log(values.Z)]
    end
    gradient = zeros(n)
    for i in 1:n
        xc = ComplexF64.(c.x)
        xc[i] += im*COMPLEX_STEP
        modified = _context(c.T, xc, c.p)
        gradient[i] = imag(_core(rho, modified).a)/COMPLEX_STEP
    end
    common = values.a + values.Z - 1 -
             sum(c.x .* gradient) - log(values.Z)
    return gradient .+ common
end