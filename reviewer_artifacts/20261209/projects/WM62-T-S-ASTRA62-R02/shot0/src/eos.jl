# Gross and Sadowski (2001), Table 1.
# Each row is the polynomial order, each column the chain-length coefficient.
const A_TABLE = [
    0.9105631445    -0.3084016918   -0.0906148351
    0.6361281449     0.1860531159    0.4527842806
    2.6861347891    -2.5030047259    0.5962700728
  -26.547362491     21.419793629    -1.7241829131
   97.759208784    -65.255885330    -4.1302112531
 -159.59154087      83.318680481    13.776631870
   91.297774084    -33.746922930    -8.6728470368
]

const B_TABLE = [
    0.7240946941    -0.5755498075    0.0976883116
    2.2382791861     0.6995095521   -0.2557574982
   -4.0025849485     3.8925673390   -9.1558561530
  -21.003576815    -17.215471648    20.642075974
   26.855641363    192.67226447    -38.804430052
  206.55133841    -161.82646165     93.626774077
 -355.60235612    -165.20769346    -29.666905585
]

function univ_cst(q::NamedTuple)
    return (converged=true, a=permutedims(A_TABLE), b=permutedims(B_TABLE))
end

function _coefficients(table, m)
    h = (m - 1) / m
    j = h * (m - 2) / m
    return ntuple(i -> table[i,1] + h*table[i,2] + j*table[i,3], 7)
end

# The preparation is analytic in T and the independent mole fractions.
# This allows complex-step differentiation without normalizing perturbations.
function _prepare(model::Model, T, x)
    n = length(x)
    scalar = one(T) * one(eltype(x))
    d = [model.sigma[i] * (1 - 0.12*exp(-3*model.epsilon[i]/T)) for i in 1:n]
    s0 = zero(scalar)
    s1 = zero(scalar)
    s2 = zero(scalar)
    s3 = zero(scalar)
    for i in 1:n
        w = x[i] * model.m[i]
        s0 += w
        s1 += w*d[i]
        s2 += w*d[i]^2
        s3 += w*d[i]^3
    end
    e1 = zero(scalar)
    e2 = zero(scalar)
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2
        epsij = sqrt(model.epsilon[i]*model.epsilon[j]) * (1-model.kij[i,j]) / T
        w = x[i]*x[j]*model.m[i]*model.m[j]*sigmaij^3
        e1 += w * epsij
        e2 += w * epsij^2
    end
    a = _coefficients(A_TABLE, s0)
    b = _coefficients(B_TABLE, s0)
    # eta = volume * molar density, with molar density in mol/m^3.
    volume = (pi/6) * model.na * 1e-30 * s3
    # Density-independent ratios remove the removable singularity at eta=0.
    f = s1*s2/(s0*s3)
    h = s2^3/(s0*s3^2)
    contact = [d[i]*s2/(2*s3) for i in 1:n]
    bonds = [x[i]*(model.m[i]-1) for i in 1:n]
    return (; m=s0, s3, f, h, contact, bonds, e1, e2, a, b, volume)
end

# I and the derivative of eta*I by Horner evaluation.
@inline function _integral(coeff, eta)
    v = coeff[7] + zero(eta)
    w = 7*coeff[7] + zero(eta)
    for i in 6:-1:1
        v = v*eta + coeff[i]
        w = w*eta + i*coeff[i]
    end
    return v, w
end

function _parts(c, eta)
    u = 1 - eta
    v = 2 - eta
    m = c.m
    lnu = log1p(-eta)
    ahs = 3*c.f*eta/u + c.h*eta/u^2 + (c.h-1)*lnu
    zhs = eta/u + 3*c.f*eta/u^2 + c.h*eta^2*(3-eta)/u^3
    ahc = m * ahs
    zhc = m * zhs
    for i in eachindex(c.bonds)
        t = c.contact[i]*eta/u
        # A.7 gives g_ii = (1+t)(1+2t)/(1-eta).
        lng = log1p(t) + log1p(2*t) - lnu
        dlogg = eta/u + (t/(1+t) + 2*t/(1+2*t))/u
        ahc -= c.bonds[i]*lng
        zhc -= c.bonds[i]*dlogg
    end
    den = 1 + m*(8*eta-2*eta^2)/u^4 +
          (1-m)*(20*eta-27*eta^2+12*eta^3-2*eta^4)/(u*v)^2
    c1 = inv(den)
    c2 = -c1^2 * (m*(-4*eta^2+20*eta+8)/u^5 +
                 (1-m)*(2*eta^3+12*eta^2-48*eta+40)/(u*v)^3)
    i1, j1 = _integral(c.a, eta)
    i2, j2 = _integral(c.b, eta)
    # pi times number density in molecules per cubic angstrom.
    pirho = 6*eta/c.s3
    adisp = -pirho*(2*i1*c.e1 + m*c1*i2*c.e2)
    zdisp = -pirho*(2*j1*c.e1 + m*(c1*j2+c2*eta*i2)*c.e2)
    return (a=ahc+adisp, Z=1+zhc+zdisp, a_hc=ahc, a_disp=adisp,
            Z_hc=zhc, Z_disp=zdisp)
end

function _check_eta(eta)
    _require(isfinite(eta) && 0 < eta <= ETA_MAX,
             "packing fraction must lie in (0, pi/(3*sqrt(2))]")
end

function _fixed(model, T, x, rho)
    c = _prepare(model, T, x)
    eta = rho*c.volume
    _check_eta(eta)
    z = _parts(c, eta)
    P = rho*model.rp*T*z.Z
    A = model.ra*T*z.a
    all(isfinite, (P, A, z.Z)) || _fail("nonfinite equation of state")
    return (; P, A, eta, c, z)
end

# A.33. The derivatives are taken at fixed molecular number density.
# Differentiating the full A.4 includes its explicit chain-bond term.
function _chemical(model, T, x, rho, z)
    n = length(x)
    if n == 1 && x[1] == 1.0
        return [z.a + z.Z - 1]
    end
    grad = zeros(n)
    xp = ComplexF64.(x)
    for i in 1:n
        xp[i] = complex(x[i], CS_STEP)
        cp = _prepare(model, T, xp)
        grad[i] = imag(_parts(cp, rho*cp.volume).a)/CS_STEP
        xp[i] = complex(x[i], 0.0)
    end
    return grad .+ (z.a + z.Z - 1 - sum(x .* grad))
end

function _temperature_derivative(model, T, x, rho)
    h = CS_STEP*T
    c = _prepare(model, complex(T,h), x)
    return imag(_parts(c, rho*c.volume).a)/h
end

function _thermo(model, T, x, rho; caloric=true)
    w = _fixed(model, T, x, rho)
    z = w.z
    mu = _chemical(model, T, x, rho, z)
    all(isfinite, mu) || _fail("nonfinite chemical potentials")
    lnphi = z.Z > 0 ? mu .- log(z.Z) : fill(NaN,length(x))
    base = (converged=true, T_K=T, P_Pa=w.P, rho_mol_m3=rho,
            rho_kg_m3=rho*_mass(model,x), Z=z.Z, eta=w.eta,
            Ares_J_mol=w.A, a_reduced=z.a, muskT_k=mu,
            lnphi=lnphi, ln_phi_k=lnphi, Z_hc=z.Z_hc, Z_disp=z.Z_disp,
            a_hc=z.a_hc, a_disp=z.a_disp)
    caloric || return base
    da = _temperature_derivative(model,T,x,rho)
    h = model.ra*T*(-T*da + z.Z - 1)
    # The public entropy convention uses an ideal gas at the same T and volume.
    sv = -model.ra*(z.a + T*da)
    sp = z.Z > 0 ? sv + model.ra*log(z.Z) : NaN
    g = z.Z > 0 ? model.ra*T*(z.a + z.Z - 1 - log(z.Z)) : NaN
    all(isfinite, (h,sv)) || _fail("nonfinite caloric properties")
    return merge(base, (Hres_J_mol=h, Sres_J_mol_K=sv,
                        Sres_PT_J_mol_K=sp, Gres_J_mol=g,
                        Hres_over_RT=h/(model.ra*T)))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    model = _model(m, sigma_A, epsilon_K, ones(length(m)), kij)
    xx = _composition(x, length(model.m))
    return _attempt() do
        w = _fixed(model, T, xx, rho)
        (converged=true, P_Pa=w.P, Z=w.z.Z, Ares_J_mol=w.A,
         eta=w.eta, rho_mol_m3=rho)
    end
end