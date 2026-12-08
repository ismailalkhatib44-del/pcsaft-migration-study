# A small first-order forward differentiation scalar. No external AD package.
struct Jet
    v::Float64
    g::Vector{Float64}
end
seed(v, k, n) = Jet(Float64(v), [i == k ? 1.0 : 0.0 for i in 1:n])
Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.g + b.g)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, copy(a.g))
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.g)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)
Base.:*(a::Jet, b::Jet) = Jet(a.v * b.v, a.g * b.v + b.g * a.v)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.g * b)
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) = Jet(a.v / b.v, (a.g - (a.v / b.v) * b.g) / b.v)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.g / b)
Base.:/(a::Real, b::Jet) = Jet(a / b.v, (-a / b.v^2) * b.g)
function Base.:^(a::Jet, k::Integer)
    k == 0 && return Jet(1.0, zeros(length(a.g)))
    Jet(a.v^k, (k * a.v^(k - 1)) * a.g)
end
Base.exp(a::Jet) = Jet(exp(a.v), exp(a.v) * a.g)
Base.log(a::Jet) = Jet(log(a.v), a.g / a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.g / (1 + a.v))
Base.sqrt(a::Jet) = Jet(sqrt(a.v), a.g / (2sqrt(a.v)))
value(a::Jet) = a.v
value(a::Real) = a
sumterms(xs) = foldl(+, xs; init=0.0)

# Rows are powers 0:6; columns are the source's first index 0:2.
const A = [
    0.9105631445  -0.3084016918  -0.0906148351;
    0.6361281449   0.1860531159   0.4527842806;
    2.6861347891  -2.5030047259   0.5962700728;
  -26.547362491   21.419793629   -1.7241829131;
   97.759208784  -65.255885330   -4.1302112531;
 -159.59154087    83.318680481   13.776631870;
   91.297774084  -33.746922930   -8.6728470368
]
const B = [
    0.7240946941  -0.5755498075   0.0976883116;
    2.2382791861   0.6995095521  -0.2557574982;
   -4.0025849485   3.8925673390  -9.1558561530;
  -21.003576815  -17.215471648   20.642075974;
   26.855641363  192.67226447   -38.804430052;
  206.55133841  -161.82646165    93.626774077;
 -355.60235612  -165.20769346   -29.666905585
]

positive(v, name) = (isfinite(v) && v > 0) ? Float64(v) :
    throw(ArgumentError("$name must be finite and positive"))

function parameters(x, m, sigma, epsilon, mass, kij)
    n = length(x)
    n > 0 || throw(ArgumentError("empty composition"))
    all(length(v) == n for v in (m, sigma, epsilon, mass)) ||
        throw(ArgumentError("component vector dimensions disagree"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    ww = Float64.(collect(mass))
    kk = Float64.(Matrix(kij))
    all(isfinite, xx) && all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    abs(sum(xx) - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sum(xx)
    all(all(t -> isfinite(t) && t > 0, v) for v in (mm, ss, ee, ww)) ||
        throw(ArgumentError("m, sigma_A, epsilon_K and molar mass must be positive"))
    all(isfinite, kk) || throw(ArgumentError("nonfinite kij"))
    maximum(abs.(kk - transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diagvalues(kk))) <= 1e-12 ||
        throw(ArgumentError("kij diagonal must be zero"))
    # Symmetrization only removes roundoff within the accepted tolerance.
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    (x=xx, m=mm, sigma=ss, epsilon=ee, mass=ww, kij=kk)
end
diagvalues(k) = [k[i, i] for i in axes(k, 1)]

function phasecheck(phase; stable=true)
    s = String(phase)
    s in (stable ? ("liquid", "vapor", "stable") : ("liquid", "vapor")) ||
        throw(ArgumentError("invalid phase: $s"))
    s
end

diameters(T, p) = [p.sigma[i] * (1 - 0.12exp(-3p.epsilon[i] / T))
                    for i in eachindex(p.m)]

# n is molecular number density in Angstrom^-3, including for composition AD.
# The expression extends x independently of the sum constraint, as in A.33.
function kernel(T, n, x, m, sigma, epsilon, kij)
    nc = length(x)
    d = [sigma[i] * (1 - 0.12exp(-3epsilon[i] / T)) for i in 1:nc]
    M = [sumterms(x[i] * m[i] * d[i]^j for i in 1:nc) for j in 0:3]
    mbar = M[1]
    c = (pi / 6) * n
    z = [c * M[j] for j in 1:4]
    eta = z[4]
    om = 1 - eta
    g = [1 / om + (d[i] / 2) * 3z[3] / om^2 +
         (d[i] / 2)^2 * 2z[3]^2 / om^3 for i in 1:nc]
    # Algebraically A.6, with density-independent moment ratios. This avoids
    # division by tiny zeta_0 and zeta_3 in dilute states.
    ahs = 3c * M[2] * M[3] / M[1] / om +
          c * M[3]^3 / (M[4] * M[1]) / om^2 +
          (M[3]^3 / (M[4]^2 * M[1]) - 1) * log1p(-eta)
    ahc = mbar * ahs -
          sumterms(x[i] * (m[i] - 1) * log(g[i]) for i in 1:nc)
    zhs = eta / om + 3z[2] * z[3] / z[1] / om^2 +
          (3 - eta) * z[3]^3 / z[1] / om^3
    rhog = [eta / om^2 +
            (d[i] / 2) * (3z[3] / om^2 + 6z[3] * eta / om^3) +
            (d[i] / 2)^2 * (4z[3]^2 / om^3 + 6z[3]^2 * eta / om^4)
            for i in 1:nc]
    zhc = mbar * zhs -
          sumterms(x[i] * (m[i] - 1) * rhog[i] / g[i] for i in 1:nc)
    f = (mbar - 1) / mbar
    h = f * (mbar - 2) / mbar
    ai = [A[i, 1] + f * A[i, 2] + h * A[i, 3] for i in 1:7]
    bi = [B[i, 1] + f * B[i, 2] + h * B[i, 3] for i in 1:7]
    I1 = sumterms(ai[i + 1] * eta^i for i in 0:6)
    I2 = sumterms(bi[i + 1] * eta^i for i in 0:6)
    D1 = sumterms(ai[i + 1] * (i + 1) * eta^i for i in 0:6)
    D2 = sumterms(bi[i + 1] * (i + 1) * eta^i for i in 0:6)
    C1 = 1 / (1 + mbar * (8eta - 2eta^2) / om^4 +
              (1 - mbar) * (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
              (om^2 * (2 - eta)^2))
    C2 = -C1^2 * (mbar * (-4eta^2 + 20eta + 8) / om^5 +
                  (1 - mbar) * (2eta^3 + 12eta^2 - 48eta + 40) /
                  (om^3 * (2 - eta)^3))
    S1 = 0.0
    S2 = 0.0
    for i in 1:nc, j in 1:nc
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        S1 = S1 + w * eij / T
        S2 = S2 + w * (eij / T)^2
    end
    adisp = -2pi * n * I1 * S1 - pi * n * mbar * C1 * I2 * S2
    zdisp = -2pi * n * D1 * S1 -
             pi * n * mbar * (C1 * D2 + C2 * eta * I2) * S2
    (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta,
     a_hc=ahc, a_disp=adisp)
end
kernel(T, n, p) = kernel(T, n, p.x, p.m, p.sigma, p.epsilon, p.kij)

function packing(T, n, p)
    (pi / 6) * n * sum(p.x .* p.m .* diameters(T, p).^3)
end
function checkpacking(eta)
    isfinite(eta) && 0 < eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie in (0, $ETA_MAX)"))
end

function pressure_internal(T, rho, p; nav=NA, kb=KB, gasR=R)
    n = rho * nav * 1e-30
    eta = packing(T, n, p)
    checkpacking(eta)
    s = kernel(T, n, p)
    P = s.Z * kb * T * n * 1e30
    ok = all(isfinite, (P, s.Z, s.a))
    (P_Pa=P, Z=s.Z, Ares_J_mol=gasR * T * s.a,
     a_reduced=s.a, eta=eta, converged=ok)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive(T_K, "T_K")
    rho = positive(rho_mol_m3, "rho_mol_m3")
    p = parameters(x, m, sigma_A, epsilon_K, ones(length(x)), kij)
    pressure_internal(T, rho, p)
end

function properties_at_density(T, rho, p; nav=NA, kb=KB, gasR=R)
    n = rho * nav * 1e-30
    checkpacking(packing(T, n, p))
    L = length(p.x) + 2
    tj = seed(T, 1, L)
    nj = seed(n, 2, L)
    xx = [seed(p.x[i], i + 2, L) for i in eachindex(p.x)]
    s = kernel(tj, nj, xx, p.m, p.sigma, p.epsilon, p.kij)
    a = s.a.v
    Z = s.Z.v
    ax = s.a.g[3:end]
    mu = a + Z - 1 .+ ax .- sum(p.x .* ax)
    lnphi = Z > 0 ? mu .- log(Z) : fill(NaN, length(mu))
    H = gasR * T * (-T * s.a.g[1] + Z - 1)
    Sv = gasR * (-a - T * s.a.g[1])
    Spt = Z > 0 ? Sv + gasR * log(Z) : NaN
    P = Z * kb * T * n * 1e30
    ok = all(isfinite, (a, Z, H, Sv, P)) && Z > 0 && all(isfinite, mu)
    (rho_mol_m3=rho, rho_kg_m3=rho * sum(p.x .* p.mass) / 1000,
     P_Pa=P, T_K=T, Z=Z, Ares_J_mol=gasR * T * a,
     Hres_J_mol=H, Sres_J_mol_K=Sv, Sres_V_J_mol_K=Sv,
     Sres_PT_J_mol_K=Spt, a_reduced=a, muskT_k=mu,
     lnphi=lnphi, phi=exp.(lnphi), eta=s.eta.v,
     dP_drho_mol=kb * T * (Z + n * s.Z.g[2]) * nav,
     converged=ok)
end

function failed_state(T, P, nc, reason)
    (rho_mol_m3=NaN, rho_kg_m3=NaN, P_Pa=P, T_K=T, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_V_J_mol_K=NaN, Sres_PT_J_mol_K=NaN, a_reduced=NaN,
     muskT_k=fill(NaN, nc), lnphi=fill(NaN, nc), phi=fill(NaN, nc),
     eta=NaN, dP_drho_mol=NaN, converged=false, status=reason,
     roots_mol_m3=Float64[], iterations=0, mechanically_stable=false)
end