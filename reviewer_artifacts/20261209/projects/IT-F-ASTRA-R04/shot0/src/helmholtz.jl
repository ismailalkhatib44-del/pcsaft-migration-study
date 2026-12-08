# Gross and Sadowski (2001), Table 1. Each row corresponds to an
# exponent 0:6; its three columns are the chain-length coefficients.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    w = Float64(v)
    isfinite(w) && w > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    w
end

function checked_vector(v, name, n)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(v) == n || throw(DimensionMismatch("$name must have length $n"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must be finite"))
    w
end

function inputs(x, m, sigma, epsilon, kij)
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    n = length(m)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    xx = checked_vector(x, "x", n)
    mm = checked_vector(m, "m", n)
    ss = checked_vector(sigma, "sigma_A", n)
    ee = checked_vector(epsilon, "epsilon_K", n)
    all(t -> t > 0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(t -> t >= 0, xx) || throw(ArgumentError("x must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1) <= 1e-10 ||
        throw(ArgumentError("x must sum to one (tolerance 1e-10)"))
    xx ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    xx, Model(mm, ss, ee, kk)
end

function masses(v, n)
    w = checked_vector(v, "molar_mass_g_mol", n)
    all(t -> t > 0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    w
end

# This preparation deliberately does not normalize x. Independent
# composition derivatives require the unconstrained extension of a(T,rho,x).
function prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * model.m[i] for i in 1:n)
    q = ntuple(k -> (pi / 6) *
        sum(x[i] * model.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    ai = ntuple(k -> A_COEFF[k][1] + f1 * A_COEFF[k][2] +
                     f2 * A_COEFF[k][3], 7)
    bi = ntuple(k -> B_COEFF[k][1] + f1 * B_COEFF[k][2] +
                     f2 * B_COEFF[k][3], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        s1 = s1 + w * eij
        s2 = s2 + w * eij^2
    end
    (x=x, m=model.m, d=d, mb=mb, q=q, ai=ai, bi=bi, s1=s1, s2=s2)
end

function polynomial(coeff, eta)
    y = coeff[7]
    for k in 6:-1:1
        y = y * eta + coeff[k]
    end
    y
end

# Reduced residual Helmholtz energy, a = Ares/(N kB T).
# r is molecular number density in inverse cubic angstroms.
function helmholtz(r, c)
    q0, q1, q2, q3 = c.q
    eta = r * q3
    u = 1 - eta
    # Algebraic rewriting of A.6 removes every division by density.
    # It is regular at zero density and also supports its derivatives.
    ahs = 3 * r * q1 * q2 / (q0 * u) +
          r * q2^3 / (q0 * q3 * u^2) +
          (q2^3 / (q0 * q3^2) - 1) * log1p(-eta)
    chain = zero(r + q0 + c.mb)
    zeta2 = r * q2
    for i in eachindex(c.x)
        halfd = c.d[i] / 2
        gm1 = eta / u + halfd * 3 * zeta2 / u^2 +
              halfd^2 * 2 * zeta2^2 / u^3
        chain = chain + c.x[i] * (c.m[i] - 1) * log1p(gm1)
    end
    ahc = c.mb * ahs - chain
    c1 = inv(1 + c.mb * (8 * eta - 2 * eta^2) / u^4 +
             (1 - c.mb) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u^2 * (2 - eta)^2))
    i1 = polynomial(c.ai, eta)
    i2 = polynomial(c.bi, eta)
    adisp = -2 * pi * r * i1 * c.s1 -
            pi * r * c.mb * c1 * i2 * c.s2
    ahc + adisp
end

function density_info(c, T, rho)
    r = rho * NUMBER_DENSITY_FACTOR
    a = helmholtz(seed(r), c)
    Z = 1 + r * a.d
    # D = (dP/drho)_T / (R T).
    D = 1 + 2 * r * a.d + r^2 * a.dd
    (rho=rho, r=r, eta=r * c.q[4], a=a.v, Z=Z, D=D,
     P=rho * R * T * Z)
end

eta_info(c, T, eta) =
    density_info(c, T, eta / (c.q[4] * NUMBER_DENSITY_FACTOR))

function composition_gradient(T, r, x, model)
    n = length(x)
    grad = zeros(n)
    for k in 1:n
        xd = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        grad[k] = helmholtz(r, prepare(T, xd, model)).d
    end
    grad
end

function chemical_potential(T, x, model, info)
    grad = composition_gradient(T, info.r, x, model)
    offset = info.a + info.Z - 1 - sum(x .* grad)
    grad .+ offset
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified molar density. Density zero is
accepted as the ideal-gas limit. Negative calculated pressures can occur
on an unstable or stretched homogeneous branch and are returned explicitly.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, model = inputs(x, m, sigma_A, epsilon_K, kij)
    c = prepare(T, xx, model)
    eta = rho * NUMBER_DENSITY_FACTOR * c.q[4]
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the fluid domain"))
    s = density_info(c, T, rho)
    ok = all(isfinite, (s.P, s.Z, s.a, s.D))
    (P_Pa=s.P, Z=s.Z, Ares_J_mol=R * T * s.a,
     converged=ok, eta=eta, dP_drho_mol=R * T * s.D,
     mechanically_stable=s.D > 0,
     message=ok ? "homogeneous EOS evaluated" : "nonfinite EOS result")
end