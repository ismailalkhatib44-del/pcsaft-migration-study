# Gross and Sadowski (2001), Table 1.
# Each row is (a0i, a1i, a2i, b0i, b1i, b2i), starting at i = 0.
const UNIVERSAL = (
    (0.9105631445, -0.3084016918, -0.0906148351,
     0.7240946941, -0.5755498075, 0.0976883116),
    (0.6361281449, 0.1860531159, 0.4527842806,
     2.2382791861, 0.6995095521, -0.2557574982),
    (2.6861347891, -2.5030047259, 0.5962700728,
     -4.0025849485, 3.8925673390, -9.1558561530),
    (-26.547362491, 21.419793629, -1.7241829131,
     -21.003576815, -17.215471648, 20.642075974),
    (97.759208784, -65.255885330, -4.1302112531,
     26.855641363, 192.67226447, -38.804430052),
    (-159.59154087, 83.318680481, 13.776631870,
     206.55133841, -161.82646165, 93.626774077),
    (91.297774084, -33.746922930, -8.6728470368,
     -355.60235612, -165.20769346, -29.666905585)
)

# The kernel accepts complex perturbations of temperature or composition.
# Only the public boundary enforces the mole-fraction sum constraint.
function _isotherm(fluid::Fluid, T, x)
    m = fluid.m
    d = [fluid.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * fluid.epsilon[i] / T))
         for i in eachindex(m)]

    m0 = sum(x[i] * m[i] for i in eachindex(m))
    m1 = sum(x[i] * m[i] * d[i] for i in eachindex(m))
    m2 = sum(x[i] * m[i] * d[i]^2 for i in eachindex(m))
    m3 = sum(x[i] * m[i] * d[i]^3 for i in eachindex(m))

    # eta = scale * rho_mol_m3, with d in angstrom.
    scale = (pi / 6.0) * MOL_TO_NUMBER_A3 * m3

    s1 = zero(m3)
    s2 = zero(m3)
    for i in eachindex(m), j in eachindex(m)
        xx = x[i] * x[j]
        s1 += xx * fluid.pair1[i, j]
        s2 += xx * fluid.pair2[i, j]
    end

    f1 = (m0 - 1.0) / m0
    f2 = f1 * (m0 - 2.0) / m0
    a = ntuple(i -> UNIVERSAL[i][1] + f1 * UNIVERSAL[i][2] +
                    f2 * UNIVERSAL[i][3], 7)
    b = ntuple(i -> UNIVERSAL[i][4] + f1 * UNIVERSAL[i][5] +
                    f2 * UNIVERSAL[i][6], 7)

    # Factoring out eta eliminates the removable zero-density singularities
    # in the hard-sphere Helmholtz expression, Appendix A.6.
    hs1 = 3.0 * m1 * m2 / m3
    hs2 = m2^3 / m3^2
    contact = [0.5 * di * m2 / m3 for di in d]
    bonds = [x[i] * (m[i] - 1.0) for i in eachindex(m)]

    disp1 = 12.0 * s1 / (m3 * T)
    disp2 = 6.0 * m0 * s2 / (m3 * T^2)

    return (; scale, m0, hs1, hs2, contact, bonds, disp1, disp2, a, b)
end

function _real_isotherm(fluid, T, x)
    q = _isotherm(fluid, T, x)
    if !(isfinite(q.scale) && q.scale > 0.0 &&
         isfinite(q.disp1) && isfinite(q.disp2) &&
         isfinite(q.hs1) && isfinite(q.hs2))
        throw(DomainError(T, "invalid numerical range for PC-SAFT parameters"))
    end
    return q
end

# Horner evaluation of I and d(eta*I)/deta in a single pass.
@inline function _integral(coeff, eta)
    value = coeff[7]
    derivative = 7.0 * coeff[7]
    for i in 6:-1:1
        value = value * eta + coeff[i]
        derivative = derivative * eta + i * coeff[i]
    end
    return value, derivative
end

# C1 is the reciprocal hard-chain compressibility expression.
# C2 is its partial derivative with respect to eta at fixed composition.
@inline function _compressibility_terms(mbar, eta, u)
    v = inv(2.0 - eta)
    uv = u * v
    h1 = eta * (8.0 - 2.0 * eta) * u^4
    h2 = eta * (20.0 + eta * (-27.0 + eta * (12.0 - 2.0 * eta))) * uv^2
    c1 = inv(1.0 + mbar * h1 + (1.0 - mbar) * h2)

    dh1 = (8.0 + eta * (20.0 - 4.0 * eta)) * u^5
    dh2 = (40.0 + eta * (-48.0 + eta * (12.0 + 2.0 * eta))) * uv^3
    c2 = -c1^2 * (mbar * dh1 + (1.0 - mbar) * dh2)
    return c1, c2
end

@inline function _dispersion(q, eta, u)
    i1, di1 = _integral(q.a, eta)
    i2, di2 = _integral(q.b, eta)
    c1, c2 = _compressibility_terms(q.m0, eta, u)

    adisp = -eta * (q.disp1 * i1 + q.disp2 * c1 * i2)
    zdisp = -eta * (q.disp1 * di1 +
                    q.disp2 * (c1 * di2 + eta * c2 * i2))
    return adisp, zdisp
end

# The real implementation retains precision at low packing fractions.
# Complex arguments occur only in the derivative calculations.
@inline _logp(z::Real) = log1p(z)
@inline _logp(z::Complex) = log(1.0 + z)

# Dimensionless residual Helmholtz energy, Ares/(N*kB*T).
function _helmholtz(q, eta)
    u = inv(1.0 - eta)
    logfree = _logp(-eta)
    ahc = q.hs1 * eta * u + q.hs2 * eta * u^2 +
          (q.hs2 - q.m0) * logfree

    # g_ii = (1+t)(1+2t)/(1-eta), t = d_i*zeta_2/[2(1-eta)].
    for i in eachindex(q.bonds)
        t = q.contact[i] * eta * u
        lng = _logp(t) + _logp(2.0 * t) - logfree
        ahc -= q.bonds[i] * lng
    end

    adisp, _ = _dispersion(q, eta, u)
    return ahc + adisp
end

# Analytic eta derivative of the same Helmholtz model.
# This returns total Z, including the ideal-gas contribution.
function _zfactor(q, eta)
    u = inv(1.0 - eta)
    zhc = q.m0 * eta * u + q.hs1 * eta * u^2 +
          q.hs2 * eta^2 * (3.0 - eta) * u^3

    for i in eachindex(q.bonds)
        t = q.contact[i] * eta * u
        dlogg = eta * u + t * u *
                (inv(1.0 + t) + 2.0 / (1.0 + 2.0 * t))
        zhc -= q.bonds[i] * dlogg
    end

    _, zdisp = _dispersion(q, eta, u)
    return 1.0 + zhc + zdisp
end

@inline _reduced_pressure(q, eta) = eta * _zfactor(q, eta)

# dP/drho divided by RT. The complex step avoids subtracting nearly
# equal pressures when locating spinodals.
@inline function _slope(q, eta)
    h = COMPLEX_STEP
    return imag(_reduced_pressure(q, complex(eta, h))) / h
end

# T * partial(ares)/partial(T) at fixed molar density and composition.
# All diameter, packing-fraction and dispersion contributions vary with T.
function _temperature_derivative(fluid, T, x, rho)
    h = COMPLEX_STEP
    perturbed = _isotherm(fluid, complex(T, T * h), x)
    return imag(_helmholtz(perturbed, rho * perturbed.scale)) / h
end

# Residual chemical potentials divided by RT, Appendix A.33.
# Differentiating the complete Helmholtz expression includes the explicit
# composition derivative of x_i*(m_i-1)*log(g_ii) from Eq. A.4.
function _chemical_potentials(fluid, T, x, q, eta, Z)
    ares = _helmholtz(q, eta)
    common = ares + (Z - 1.0)
    n = length(x)
    if n == 1
        return [common]
    end

    rho = eta / q.scale
    h = COMPLEX_STEP
    xc = ComplexF64.(x)
    gradient = Vector{Float64}(undef, n)
    for k in 1:n
        xc[k] = complex(x[k], h)
        perturbed = _isotherm(fluid, T, xc)
        gradient[k] = imag(_helmholtz(perturbed, rho * perturbed.scale)) / h
        xc[k] = complex(x[k], 0.0)
    end

    mean_gradient = sum(x[i] * gradient[i] for i in 1:n)
    return [common + (gradient[i] - mean_gradient) for i in 1:n]
end