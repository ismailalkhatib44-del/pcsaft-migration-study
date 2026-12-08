const GAS_CONSTANT = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_LIMIT = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-9)

# Full precision from Gross's supplied PERTPAR routine.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

# Row j is multiplied by j when constructing b_i, as in PERTPAR.
const BP_RAW = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690, 0.34975477607218, -0.12787874908050),
    (-1.33419498282114, 1.29752244631769, -3.05195205099107),
    (-5.25089420371162, -4.30386791194303, 5.16051899359931),
    (5.37112827253230, 38.5344528930499, -7.76088601041257),
    (34.4252230677698, -26.9710769414608, 15.6044623461691),
    (-50.8003365888685, -23.6010990650801, -4.23812936930675)
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
    W1::Matrix{Float64}
    W2::Matrix{Float64}
end

function _vector(a, name)
    if !(a isa AbstractVector || a isa Tuple)
        throw(ArgumentError("$name must be a vector"))
    end
    v = try
        [Float64(t) for t in a]
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
    all(isfinite, v) || throw(ArgumentError("$name must be finite"))
    v
end

function _positive(a, name)
    a isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(a)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function _nonnegative(a, name)
    a isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(a)
    (isfinite(v) && v >= 0.0) ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    v
end

function _model(m, sigma, epsilon, kij; mass=nothing)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    (length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("component parameter dimensions differ"))
    all(t -> t > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))

    masses = if mass === nothing
        zeros(n)
    else
        v = _vector(mass, "molar_mass_g_mol")
        length(v) == n || throw(ArgumentError("molar mass dimensions differ"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("molar masses must be positive"))
        v
    end

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij dimensions differ"))
    kv = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = k
            kv[j, i] = k
        end
    end

    w1 = zeros(n, n)
    w2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * sv[i] + 0.5 * sv[j]
        eij = (1.0 - kv[i, j]) * sqrt(ev[i]) * sqrt(ev[j])
        prefactor = mv[i] * mv[j] * sij^3
        w1[i, j] = prefactor * eij
        w2[i, j] = prefactor * eij^2
    end
    (all(isfinite, w1) && all(isfinite, w2)) ||
        throw(ArgumentError("parameters exceed the Float64 numerical range"))
    Model(mv, sv, ev, masses, kv, w1, w2)
end

function _composition(x, n)
    xv = _vector(x, "x")
    length(xv) == n || throw(ArgumentError("composition dimensions differ"))
    all(t -> t >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xv)
    (isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./ total
end

function _poly(c, eta)
    s = zero(c[1] + eta)
    for j in length(c):-1:1
        s = s * eta + c[j]
    end
    s
end

# This preparation deliberately does not normalize x. Composition derivatives
# require independently varying x_k at fixed molecular density.
function _prepare(model::Model, T, x)
    n = length(model.m)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]

    mbar = zero(T + x[1])
    q1 = zero(mbar)
    q2 = zero(mbar)
    q3 = zero(mbar)
    for i in 1:n
        xm = x[i] * model.m[i]
        mbar = mbar + xm
        q1 = q1 + xm * d[i]
        q2 = q2 + xm * d[i]^2
        q3 = q3 + xm * d[i]^3
    end
    q0 = (pi / 6.0) * mbar
    q1 = (pi / 6.0) * q1
    q2 = (pi / 6.0) * q2
    q3 = (pi / 6.0) * q3

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    apar = [AP[j][1] + f1 * AP[j][2] + f2 * AP[j][3] for j in 1:7]
    bpar = [j * (BP_RAW[j][1] + f1 * BP_RAW[j][2] +
                 f2 * BP_RAW[j][3]) for j in 1:7]

    order1 = zero(mbar + T)
    order2 = zero(order1)
    for i in 1:n, j in 1:n
        xx = x[i] * x[j]
        order1 = order1 + xx * model.W1[i, j]
        order2 = order2 + xx * model.W2[i, j]
    end
    order1 = order1 / T
    order2 = order2 / T^2

    (T=T, x=x, m=model.m, d=d, mbar=mbar,
     q0=q0, q1=q1, q2=q2, q3=q3,
     A=q1 * q2 / (q0 * q3),
     B=q2^3 / (q0 * q3^2),
     apar=apar, bpar=bpar, order1=order1, order2=order2,
     scale=NUMBER_DENSITY_FACTOR * q3)
end

function _context(model::Model, T::Float64, x::Vector{Float64})
    c = _prepare(model, T, x)
    values = (c.q0, c.q1, c.q2, c.q3, c.A, c.B,
              c.order1, c.order2, c.scale, GAS_CONSTANT * T / c.scale)
    (all(isfinite, values) && c.scale > 0.0 &&
     all(isfinite, c.apar) && all(isfinite, c.bpar)) ||
        throw(DomainError(T, "state preparation exceeds the numerical range"))
    c
end

# ares = Ares/(N*k*T) = Ares_molar/(R*T).
# q_n are density-independent zeta moments: zeta_n = rho_A * q_n.
function _a_eta(c, eta)
    s = 1.0 - eta

    # Algebraic form of A.6 without divisions by density or eta.
    ahs = 3.0 * c.A * eta / s +
          c.B * eta / s^2 +
          (c.B - 1.0) * log1p(-eta)

    chain = zero(ahs)
    z2 = eta * c.q2 / c.q3
    for i in eachindex(c.m)
        v = 0.5 * c.d[i] * z2
        gminusone = eta / s + 3.0 * v / s^2 + 2.0 * v^2 / s^3
        chain = chain - c.x[i] * (c.m[i] - 1.0) * log1p(gminusone)
    end
    ahc = c.mbar * ahs + chain

    I1 = _poly(c.apar, eta)
    I2 = _poly(c.bpar, eta)

    # The reciprocal corrects the stated misprint in printed A.11.
    C1 = 1.0 / (
        1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (s * (2.0 - eta))^2
    )

    rho_A = eta / c.q3
    adisp = -2.0 * pi * rho_A * I1 * c.order1 -
            pi * rho_A * c.mbar * C1 * I2 * c.order2
    ahc + adisp
end

function _point(c, eta::Float64)
    a = _a_eta(c, D2(eta, 1.0, 0.0))
    Z = 1.0 + eta * a.d
    prefactor = GAS_CONSTANT * c.T / c.scale
    P = prefactor * eta * Z
    dp = prefactor * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    rho = eta / c.scale
    all(isfinite, (eta, rho, P, Z, a.v, dp)) ||
        throw(DomainError(eta, "EOS evaluation exceeds the numerical range"))
    (eta=eta, rho=rho, P=P, Z=Z, a=a.v, dp=dp)
end

function _lnphi(model::Model, T::Float64, x::Vector{Float64}, pt)
    n = length(x)
    gradient = zeros(n)
    for k in 1:n
        xd = [D2(x[j], j == k ? 1.0 : 0.0, 0.0) for j in 1:n]
        c = _prepare(model, T, xd)
        # rho stays fixed; eta changes when composition changes.
        a = _a_eta(c, pt.rho * c.scale)
        gradient[k] = a.d
    end
    weighted = sum(x .* gradient)
    common = pt.a + pt.Z - 1.0 - log(pt.Z) - weighted
    gradient .+ common
end

function _thermodynamic_state(model::Model, T, P, x, pt)
    ct = _prepare(model, D2(T, 1.0, 0.0), x)
    # Temperature derivatives must hold molecular density, not eta, fixed.
    at = _a_eta(ct, pt.rho * ct.scale).d
    lnphi = _lnphi(model, T, x, pt)
    rt = GAS_CONSTANT * T

    A = rt * pt.a
    H = rt * (-T * at + pt.Z - 1.0)
    # The supplied public entropy uses the ideal reference at the same
    # T and density: Sres = -(d Ares_molar/dT)_rho,x.
    S = GAS_CONSTANT * (-T * at - pt.a)
    # A.47 converts to the ideal reference at the same T and pressure.
    S_TP = S + GAS_CONSTANT * log(pt.Z)
    G = rt * (pt.a + pt.Z - 1.0 - log(pt.Z))
    mass_density = pt.rho * sum(x .* model.mass) * 1.0e-3
    ok = all(isfinite, (A, H, S, S_TP, G, mass_density, at)) &&
         all(isfinite, lnphi)

    (rho_mol_m3=pt.rho, rho_mass_kg_m3=mass_density,
     Z=pt.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
     Sres_TP_J_mol_K=S_TP,
     Gres_J_mol=G, lnphi=lnphi, converged=ok,
     P_Pa=P, P_calc_Pa=pt.P, eta=pt.eta,
     pressure_residual_Pa=pt.P - P,
     message=ok ? "converged" : "nonfinite thermodynamic derivative")
end

function _failed_state(n, P, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN,
     Gres_J_mol=NaN, lnphi=fill(NaN, n), converged=false,
     P_Pa=P, P_calc_Pa=NaN, eta=NaN,
     pressure_residual_Pa=NaN, message=message)
end

function _failed_bubble(n, message)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, fugacity_error=NaN, message=message)
end