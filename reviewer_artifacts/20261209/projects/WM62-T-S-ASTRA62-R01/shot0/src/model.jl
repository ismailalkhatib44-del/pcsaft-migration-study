# Gross and Sadowski (2001), Table 1. Each tuple is one power of eta.
const TABLE_A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)
const TABLE_B = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

function univ_cst(q::NamedTuple)
    a = [TABLE_A[j][i] for i in 1:3, j in 1:7]
    b = [TABLE_B[j][i] for i in 1:3, j in 1:7]
    return (converged=true, a=a, b=b)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    energy::Vector{Float64}
    mass::Vector{Float64}       # kg/mol
    ka::Matrix{Float64}
    kb::Matrix{Float64}         # database b, multiplied by 1e-4 T
    na::Float64
    rp::Float64                 # pressure gas constant
    re::Float64                 # caloric gas constant
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) || throw(ArgumentError("$label must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$label contains a nonfinite value"))
    return w
end

function _composition(x, n)
    z = _vector(x, "x")
    length(z) == n && n > 0 || throw(ArgumentError("composition dimension mismatch"))
    all(t -> 0.0 <= t <= 1.0, z) || throw(ArgumentError("invalid mole fraction"))
    s = sum(z)
    abs(s - 1.0) <= 1.0e-10 || throw(ArgumentError("mole fractions must sum to one"))
    return z ./ s
end

function _matrix(k, n, label)
    k isa AbstractMatrix || throw(ArgumentError("$label must be a matrix"))
    size(k) == (n, n) || throw(ArgumentError("$label must be $n by $n"))
    all(t -> t isa Real && isfinite(t), k) ||
        throw(ArgumentError("$label contains invalid entries"))
    v = Matrix{Float64}(k)
    for i in 1:n
        abs(v[i,i]) <= 1.0e-14 || throw(ArgumentError("$label diagonal must be zero"))
        v[i,i] = 0.0
        for j in 1:(i-1)
            isapprox(v[i,j], v[j,i]; rtol=1.0e-12, atol=1.0e-14) ||
                throw(ArgumentError("$label must be symmetric"))
            v[i,j] = v[j,i] = (v[i,j] + v[j,i]) / 2
        end
    end
    return v
end

function _model(m, sigma, energy, mass_g, kij; b=nothing, native=false)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(energy, "epsilon_K")
    ww = _vector(mass_g, "molar_mass_g_mol")
    n = length(mm)
    n > 0 && length(ss) == n && length(ee) == n && length(ww) == n ||
        throw(ArgumentError("component parameter dimensions disagree"))
    for v in (mm, ss, ee, ww)
        all(t -> t > 0, v) || throw(ArgumentError("component parameters must be positive"))
    end
    ka = _matrix(kij, n, "kij")
    kb = b === nothing ? zeros(n,n) : _matrix(b, n, "interaction b")
    na = native ? SOURCE_NA : NA
    rp = native ? SOURCE_NA * SOURCE_KB : R
    re = native ? SOURCE_R : R
    return Model(mm, ss, ee, ww ./ 1000.0, ka, kb, na, rp, re)
end

function _phase(phase)
    phase in ("stable", "liquid", "vapor") ||
        throw(ArgumentError("phase must be stable, liquid or vapor"))
    return String(phase)
end

_meanmass(c, x) = sum(x[i] * c.mass[i] for i in eachindex(x))

function _freeze(c::Model, T)
    return Model(c.m, c.sigma, c.energy, c.mass,
                 c.ka .+ (1.0e-4 * T) .* c.kb, zeros(size(c.kb)),
                 c.na, c.rp, c.re)
end

@inline function _coefficient(row, m)
    f = (m - 1) / m
    return row[1] + f * row[2] + f * ((m - 2) / m) * row[3]
end

# This function also accepts complex perturbations of T or independent x_i.
# The physical density remains fixed when differentiating the Helmholtz energy.
function _prepare(c::Model, T, x)
    n = length(x)
    d = [c.sigma[i] * (1 - 0.12 * exp(-3 * c.energy[i] / T)) for i in 1:n]
    m0 = zero(T + x[1])
    m1 = zero(m0)
    m2 = zero(m0)
    m3 = zero(m0)
    s1 = zero(m0)
    s2 = zero(m0)
    for i in 1:n
        w = x[i] * c.m[i]
        m0 += w
        m1 += w * d[i]
        m2 += w * d[i]^2
        m3 += w * d[i]^3
        for j in 1:n
            kij = c.ka[i,j] + 1.0e-4 * T * c.kb[i,j]
            u = sqrt(c.energy[i] * c.energy[j]) * (1 - kij) / T
            sig = (c.sigma[i] + c.sigma[j]) / 2
            pair = w * x[j] * c.m[j] * sig^3
            s1 += pair * u
            s2 += pair * u^2
        end
    end
    aa = ntuple(i -> _coefficient(TABLE_A[i], m0), 7)
    bb = ntuple(i -> _coefficient(TABLE_B[i], m0), 7)
    # Rewriting zeta_n = eta * M_n/M_3 removes apparent zero-density poles.
    h1 = 3 * m1 * m2 / (m0 * m3)
    h2 = m2^3 / (m0 * m3^2)
    contact = [0.5 * d[i] * m2 / m3 for i in 1:n]
    chain = [x[i] * (c.m[i] - 1) for i in 1:n]
    v = (Float64(pi)/6) * c.na * ANGSTROM3 * m3
    return (m=m0, h1=h1, h2=h2, contact=contact, chain=chain,
            a=aa, b=bb, s1=s1, s2=s2, v=v,
            number_per_eta=6 / (Float64(pi) * m3), T=T, rp=c.rp)
end

# Simultaneous evaluation of I and d(eta I)/deta.
@inline function _integral(coeff, e)
    f = coeff[7]
    g = 7 * coeff[7]
    for j in 6:-1:1
        f = f * e + coeff[j]
        g = g * e + j * coeff[j]
    end
    return f, g
end

@inline function _dispersion(p, e)
    u = 1 - e
    w = 2 - e
    c1 = inv(1 + p.m * (8*e - 2*e^2) / u^4 +
             (1 - p.m) * (20*e - 27*e^2 + 12*e^3 - 2*e^4) / (u*w)^2)
    c2 = -c1^2 * (p.m * (-4*e^2 + 20*e + 8) / u^5 +
          (1 - p.m) * (2*e^3 + 12*e^2 - 48*e + 40) / (u*w)^3)
    i1, di1 = _integral(p.a, e)
    i2, di2 = _integral(p.b, e)
    pn = Float64(pi) * e * p.number_per_eta
    ad = -pn * (2*i1*p.s1 + p.m*c1*i2*p.s2)
    zd = -pn * (2*di1*p.s1 + p.m*(c1*di2 + c2*e*i2)*p.s2)
    return ad, zd
end

# g_ii = (1+t)(1+2t)/(1-eta), t = d_i*zeta_2/(2(1-eta)).
@inline function _z(p, e)
    u = 1 - e
    zhs = e/u + p.h1*e/u^2 + p.h2*e^2*(3-e)/u^3
    zhc = p.m * zhs
    for i in eachindex(p.chain)
        t = p.contact[i] * e/u
        dlogg = e/u + (t/u) * (inv(1+t) + 2/(1+2*t))
        zhc -= p.chain[i] * dlogg
    end
    _, zd = _dispersion(p, e)
    return 1 + zhc + zd
end

@inline function _helm(p, e)
    u = 1 - e
    l = log1p(-e)
    ahs = p.h1*e/u + p.h2*e/u^2 + (p.h2-1)*l
    ahc = p.m * ahs
    for i in eachindex(p.chain)
        t = p.contact[i] * e/u
        ahc -= p.chain[i] * (log1p(t) + log1p(2*t) - l)
    end
    ad, _ = _dispersion(p, e)
    return ahc + ad
end

@inline _redpressure(p, e) = e * _z(p, e)
@inline _pressure_eta(p, e) = _redpressure(p, e) * p.rp * p.T / p.v

@inline function _slope(p, e)
    # dP/d(rho_mol) divided by R*T
    return imag(_redpressure(p, complex(e, CS_STEP))) / CS_STEP
end

function _check_eta(e)
    isfinite(e) && 0 < e <= ETA_MAX * (1 + 1.0e-13) ||
        throw(DomainError(e, "packing fraction outside the physical PC-SAFT domain"))
    return e
end

function _raw(c, T, x, rho)
    p = _prepare(c, T, x)
    e = _check_eta(rho * p.v)
    z = _z(p, e)
    a = _helm(p, e)
    pressure = z * c.rp * T * rho
    all(isfinite, (z, a, pressure)) || throw(DomainError(e, "nonfinite EOS result"))
    return (P=pressure, Z=z, a=a, A=c.re*T*a, eta=e, rho=rho)
end

# A.33 uses unconstrained mole-fraction derivatives. No renormalization
# takes place during these complex-step perturbations.
function _chemical(c, T, x, rho, a, z)
    n = length(x)
    if n == 1
        return [a + z - 1]
    end
    xc = ComplexF64.(x)
    grad = zeros(n)
    for i in 1:n
        xc[i] = complex(x[i], CS_STEP)
        p = _prepare(c, T, xc)
        grad[i] = imag(_helm(p, rho * p.v)) / CS_STEP
        xc[i] = complex(x[i], 0.0)
    end
    correction = sum(x[i] * grad[i] for i in 1:n)
    return [a + (z - 1) + grad[i] - correction for i in 1:n]
end

function _temperature_derivative(c, T, x, rho)
    h = CS_STEP * T
    p = _prepare(c, complex(T,h), x)
    return imag(_helm(p, rho * p.v)) / h
end

function _properties(c, T, x, rho)
    r = _raw(c, T, x, rho)
    r.Z > 0 || throw(DomainError(r.Z, "real log fugacity requires positive Z"))
    mu = _chemical(c, T, x, rho, r.a, r.Z)
    lnphi = mu .- log(r.Z)
    at = _temperature_derivative(c, T, x, rho)
    hrt = -T * at + r.Z - 1
    # The public table uses the ideal gas at the same T and volume for S.
    sv = c.re * (-r.a - T*at)
    sp = sv + c.re * log(r.Z)
    g = c.re * T * (r.a + r.Z - 1 - log(r.Z))
    all(isfinite, mu) && all(isfinite, lnphi) &&
        all(isfinite, (hrt, sv, sp, g)) ||
        throw(DomainError(rho, "nonfinite thermodynamic derivative"))
    return (converged=true, T_K=T, P_Pa=r.P, rho_mol_m3=rho,
            rho_kg_m3=rho*_meanmass(c,x), Z=r.Z, eta=r.eta,
            Ares_J_mol=r.A, Hres_J_mol=c.re*T*hrt,
            Sres_J_mol_K=sv, Sres_PT_J_mol_K=sp, Gres_J_mol=g,
            lnphi=lnphi, muskT_k=mu, hres_RT=hrt,
            ares_reduced=r.a, dares_dT=at)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    c = _model(m, sigma_A, epsilon_K, ones(length(m)), kij)
    z = _composition(x, length(c.m))
    r = _raw(c, T, z, rho)
    return (converged=true, P_Pa=r.P, Z=r.Z, Ares_J_mol=r.A, eta=r.eta)
end

function residual_properties(q::NamedTuple)
    c, x = _named_model(q)
    T = _positive(q.T_K, "T_K")
    rho = _positive(q.rho_kg_m3, "rho_kg_m3") / _meanmass(c,x)
    return _properties(c, T, x, rho)
end