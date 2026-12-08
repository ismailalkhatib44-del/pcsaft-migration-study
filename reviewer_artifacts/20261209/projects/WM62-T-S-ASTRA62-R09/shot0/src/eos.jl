# Gross and Sadowski (2001), Table 1. Rows correspond to polynomial
# powers 0 through 6, columns to the three chain-length coefficients.
const AA = [
    0.9105631445   -0.3084016918   -0.0906148351
    0.6361281449    0.1860531159    0.4527842806
    2.6861347891   -2.5030047259    0.5962700728
  -26.547362491    21.419793629    -1.7241829131
   97.759208784   -65.255885330    -4.1302112531
 -159.59154087     83.318680481    13.776631870
   91.297774084   -33.746922930    -8.6728470368
]
const BB = [
    0.7240946941   -0.5755498075    0.0976883116
    2.2382791861    0.6995095521   -0.2557574982
   -4.0025849485    3.8925673390   -9.1558561530
  -21.003576815   -17.215471648    20.642075974
   26.855641363   192.67226447    -38.804430052
  206.55133841   -161.82646165     93.626774077
 -355.60235612   -165.20769346    -29.666905585
]

univ_cst(q::NamedTuple) = (converged=true, a=permutedims(AA), b=permutedims(BB))

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$label must be finite and positive"))
    z
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    a = Float64[z for z in v]
    !isempty(a) && all(isfinite, a) ||
        throw(ArgumentError("$label must contain finite values and cannot be empty"))
    a
end

function _composition(x, n; normalized=true)
    v = _vector(x, "x")
    length(v) == n || throw(DimensionMismatch("composition and component counts differ"))
    all(z -> z >= 0, v) || throw(ArgumentError("negative mole fraction"))
    s = sum(v)
    isfinite(s) && s > 0 || throw(ArgumentError("invalid mole fraction sum"))
    if normalized
        abs(s - 1) <= 1e-9 || throw(ArgumentError("mole fractions must sum to one"))
        v ./= s
    end
    v
end

function _matrix(k, n, label)
    k isa AbstractMatrix || throw(ArgumentError("$label must be a matrix"))
    size(k) == (n,n) || throw(DimensionMismatch("$label must be $n by $n"))
    a = Matrix{Float64}(k)
    all(isfinite, a) || throw(ArgumentError("nonfinite $label"))
    for i in 1:n
        abs(a[i,i]) <= 1e-14 || throw(ArgumentError("$label diagonal must be zero"))
        a[i,i] = 0
        for j in 1:i-1
            isapprox(a[i,j], a[j,i]; atol=1e-13, rtol=1e-12) ||
                throw(ArgumentError("$label must be symmetric"))
            a[i,j] = a[j,i] = (a[i,j] + a[j,i]) / 2
        end
    end
    a
end

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsK::Vector{Float64}
    mass::Vector{Float64}  # kg/mol
    a::Matrix{Float64}
    b::Matrix{Float64}     # actual slope in inverse kelvin
end

function _parameters(m, sigma, epsK, mass_g, kij; slope=nothing)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsK, "epsilon_K")
    n = length(mv)
    masses = mass_g === nothing ? ones(n) : _vector(mass_g, "molar_mass_g_mol")
    length(sv) == length(ev) == length(masses) == n ||
        throw(DimensionMismatch("component parameter lengths differ"))
    for v in (mv, sv, ev, masses)
        all(z -> z > 0, v) || throw(ArgumentError("component parameters must be positive"))
    end
    a = _matrix(kij, n, "kij")
    b = slope === nothing ? zeros(n,n) : _matrix(slope, n, "interaction slope")
    Parameters(mv, sv, ev, masses ./ 1000, a, b)
end

function _phase(s; stable=true)
    t = lowercase(strip(string(s)))
    t in ("l","liquid") && return :liquid
    t in ("v","vapor") && return :vapor
    stable && t == "stable" && return :stable
    throw(ArgumentError("invalid phase $s"))
end

_mass(x,p) = sum(x .* p.mass)

function _coeff(table, m)
    u = (m - 1) / m
    v = u * (m - 2) / m
    ntuple(i -> table[i,1] + u * table[i,2] + v * table[i,3], 7)
end

# Coefficients independent of density. T or one x may carry an imaginary
# perturbation when differentiating the reduced Helmholtz energy.
function _prepare(T, x, p::Parameters, units=SI)
    n = length(x)
    z = zero(T + x[1])
    m0 = z
    m1 = z
    m2 = z
    m3 = z
    d = Vector{typeof(z)}(undef, n)
    wchain = similar(d)
    for i in 1:n
        di = p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsK[i] / T))
        d[i] = di
        w = x[i] * p.m[i]
        wchain[i] = x[i] * (p.m[i] - 1)
        m0 += w
        m1 += w * di
        m2 += w * di^2
        m3 += w * di^3
    end
    s1 = z
    s2 = z
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        kij = p.a[i,j] + T * p.b[i,j]
        eij = sqrt(p.epsK[i] * p.epsK[j]) * (1 - kij) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * eij
        s2 += w * eij^2
    end
    # eta = molar_density * vol, including the A^3 to m^3 conversion.
    vol = (pi / 6) * units.na * ANG3 * m3
    ratio1 = m1 * m2 / (m0 * m3)
    ratio2 = m2^3 / (m0 * m3^2)
    for i in 1:n
        d[i] *= m2 / (2 * m3)
    end
    (m=m0, vol=vol, t=ratio1, u=ratio2, d=d, chain=wchain,
     a=_coeff(AA,m0), b=_coeff(BB,m0),
     disp1=12 * s1 / m3, disp2=6 * m0 * s2 / m3)
end

# Return I and d(eta*I)/deta in a single Horner pass.
@inline function _poly(c, e)
    v = c[7] + zero(e)
    dv = 7 * v
    for j in 6:-1:1
        v = v * e + c[j]
        dv = dv * e + j * c[j]
    end
    v, dv
end

# Appendix A.3-A.31. Factoring out the powers of eta from the zeta
# moments avoids 0/0 at dilute conditions. Contact g_ii is written as
# (1+v)*(1+2v)/(1-eta), with v=d_i*zeta_2/(2*(1-eta)).
function _az(c, e)
    w = 1 - e
    h = 2 - e
    f = inv(w)
    ef = e * f
    lw = log1p(-e)
    ahs = 3 * c.t * ef + c.u * ef * f + (c.u - 1) * lw
    zhs = ef + 3 * c.t * ef * f + c.u * ef^2 * (3 - e) * f
    ahc = c.m * ahs
    zhc = c.m * zhs
    for i in eachindex(c.d)
        v = c.d[i] * ef
        lg = log1p(v) + log1p(2 * v) - lw
        dl = ef + v * f * (inv(1 + v) + 2 / (1 + 2 * v))
        ahc -= c.chain[i] * lg
        zhc -= c.chain[i] * dl
    end
    c1 = inv(1 + c.m * (8 * e - 2 * e^2) * f^4 +
             (1 - c.m) * (20 * e - 27 * e^2 + 12 * e^3 - 2 * e^4) /
             (w * h)^2)
    c2 = -c1^2 * (c.m * (-4 * e^2 + 20 * e + 8) * f^5 +
                  (1 - c.m) * (2 * e^3 + 12 * e^2 - 48 * e + 40) /
                  (w * h)^3)
    i1, j1 = _poly(c.a, e)
    i2, j2 = _poly(c.b, e)
    ad = -e * (c.disp1 * i1 + c.disp2 * c1 * i2)
    zd = -e * (c.disp1 * j1 + c.disp2 * (c1 * j2 + c2 * e * i2))
    ahc + ad, 1 + zhc + zd
end

function _checketa(e)
    isfinite(e) && 0 <= e <= MAXETA ||
        throw(DomainError(e, "packing fraction outside [0, pi/(3sqrt(2))]"))
    e
end

function _raw(T, rho, x, p, units=SI)
    c = _prepare(T, x, p, units)
    e = _checketa(rho * c.vol)
    ar, z = _az(c, e)
    pressure = rho * units.rp * T * z
    all(isfinite, (ar,z,pressure)) || throw(DomainError(e, "nonfinite equation of state"))
    (P=pressure, Z=z, ar=ar, A=units.re*T*ar, eta=e)
end

# Complex-step differentiation of A.3 at fixed molecular density.
# There is no conjugating dot product or composition normalization inside
# this derivative. Differentiating A.4 includes the explicit chain term.
function _chemical(T, rho, x, p, units, ar, z)
    step = 1e-20
    xc = ComplexF64.(x)
    dx = zeros(length(x))
    for i in eachindex(x)
        xc[i] = complex(x[i],step)
        c = _prepare(T,xc,p,units)
        dx[i] = imag(first(_az(c, rho * c.vol))) / step
        xc[i] = complex(x[i],0.0)
    end
    mu = dx .+ (ar + z - 1 - sum(x .* dx))
    all(isfinite,mu) || throw(DomainError(rho, "nonfinite chemical potential"))
    mu
end

function _thermal(T, rho, x, p, units, ar, z)
    step = 1e-20
    ct = _prepare(complex(T,step), x, p, units)
    at = imag(first(_az(ct, rho * ct.vol))) / step
    h = units.re * T * (z - 1 - T * at)
    sv = -units.re * (ar + T * at)
    sp = z > 0 ? sv + units.re * log(z) : NaN
    all(isfinite, (h,sv)) || throw(DomainError(T, "nonfinite caloric property"))
    (H=h, Sv=sv, Sp=sp, dadt=at)
end

function _properties(T, rho, x, p, units=SI; target=nothing)
    r = _raw(T,rho,x,p,units)
    z = target === nothing ? r.Z : target / (rho * units.rp * T)
    mu = _chemical(T,rho,x,p,units,r.ar,z)
    lp = z > 0 ? mu .- log(z) : fill(NaN,length(x))
    th = _thermal(T,rho,x,p,units,r.ar,z)
    (converged=true, T_K=T, P_Pa=r.P, rho_mol_m3=rho,
     rho_kg_m3=rho*_mass(x,p), eta=r.eta, Z=z, Z_minus_one=z-1,
     Ares_J_mol=r.A, Hres_J_mol=th.H, Sres_J_mol_K=th.Sv,
     Sres_TV_J_mol_K=th.Sv, Sres_TP_J_mol_K=th.Sp,
     Gres_J_mol=z > 0 ? units.re*T*(r.ar+z-1-log(z)) : NaN,
     lnphi=lp, muskT_k=mu, ares_reduced=r.ar,
     fugacity_defined=z > 0)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K,"T_K")
    rho = _positive(rho_mol_m3,"rho_mol_m3")
    p = _parameters(m,sigma_A,epsilon_K,nothing,kij)
    xx = _composition(x,length(p.m))
    r = _raw(T,rho,xx,p)
    (converged=true, P_Pa=r.P, Z=r.Z, Ares_J_mol=r.A,
     eta=r.eta, rho_mol_m3=rho)
end

# Appendix B of the supplied Gross and Sadowski paper. This is an
# explicit optional correlation and never replaces database parameters.
function alkane_parameters(q::NamedTuple)
    M = _positive(q.molar_mass_g_mol,"molar_mass_g_mol")
    M >= 16.043 || throw(ArgumentError("alkane correlation starts at methane"))
    u = (M-16.043)/M
    v = u*(M-2*16.043)/M
    sig = 3.7039 - 0.3226*u + 0.6907*v
    ratio = 0.06233 - 0.02236*u - 0.01563*v
    en = 150.03 + 80.68*u + 38.96*v
    (converged=true, sigma_A=sig, m=M*ratio, epsilon_K=en,
     m_over_M=ratio)
end