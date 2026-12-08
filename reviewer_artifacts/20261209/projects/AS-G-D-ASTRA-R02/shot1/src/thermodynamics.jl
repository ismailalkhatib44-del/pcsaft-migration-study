# Gross's full-precision constants. Rows are powers eta^0 through eta^6;
# columns are the coefficients multiplying 1, (mbar-1)/mbar, and
# (mbar-1)*(mbar-2)/mbar^2.
const A_COEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B_COEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675)
)

function _real_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$name must be finite"))
    z
end

function _positive(v, name)
    z = _real_scalar(v, name)
    z > 0.0 || throw(ArgumentError("$name must be positive"))
    z
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite numbers"))
    w
end

function _parameters(x, m, sigma, epsilon, kij; masses=nothing)
    mv = _vector(m, "m")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    xv = _vector(x, "x")
    length(sv) == n && length(ev) == n && length(xv) == n ||
        throw(ArgumentError("all component vectors must have the same length"))

    all(z -> z > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))
    all(z -> z >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            w = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = w
            kv[j, i] = w
        end
    end

    mass = nothing
    if masses !== nothing
        mass = _vector(masses, "molar_mass_g_mol")
        length(mass) == n ||
            throw(ArgumentError("molar mass vector has the wrong length"))
        all(z -> z > 0.0, mass) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    model = (n=n, m=mv, sigma=sv, epsilon=ev, kij=kv, mass=mass)
    xv, model
end

function _submodel(p, i)
    (n=1, m=[p.m[i]], sigma=[p.sigma[i]], epsilon=[p.epsilon[i]],
     kij=zeros(1, 1), mass=p.mass === nothing ? nothing : [p.mass[i]])
end

function _context(T, x, p)
    n = p.n
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    mbar = sum(x[i] * p.m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6.0) *
               sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)

    # Density-independent moment ratios stabilize the zero-density limit.
    Q = c[2] * c[3] / (c[1] * c[4])
    W = c[3]^3 / (c[1] * c[4]^2)

    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    a = ntuple(j -> A_COEFF[j][1] + f1 * A_COEFF[j][2] +
                     f2 * A_COEFF[j][3], 7)
    b = ntuple(j -> B_COEFF[j][1] + f1 * B_COEFF[j][2] +
                     f2 * B_COEFF[j][3], 7)

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (p.sigma[i] + p.sigma[j])
        epsilonij = (1.0 - p.kij[i, j]) *
                    sqrt(p.epsilon[i]) * sqrt(p.epsilon[j])
        u = epsilonij / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        s1 = s1 + w * u
        s2 = s2 + w * u^2
    end
    (T=T, x=x, model=p, d=d, mbar=mbar, c=c, Q=Q, W=W,
     a=a, b=b, s1=s1, s2=s2)
end

function _poly(coeff, z)
    y = coeff[7]
    for i in 6:-1:1
        y = y * z + coeff[i]
    end
    y
end

# Reduced residual molar Helmholtz energy, Ares/(R*T).
# The function also accepts Jets in eta, T, or the independent x_i.
function _helmholtz(c, eta)
    om = 1.0 - eta
    ahs = 3.0 * c.Q * eta / om +
          c.W * eta / om^2 +
          (c.W - 1.0) * log1p(-eta)

    ahc = c.mbar * ahs
    for i in 1:c.model.n
        v = 0.5 * c.d[i] * c.c[3] / c.c[4]
        gm1 = eta / om + 3.0 * v * eta / om^2 +
              2.0 * v^2 * eta^2 / om^3
        ahc = ahc - c.x[i] * (c.model.m[i] - 1.0) * log1p(gm1)
    end

    I1 = _poly(c.a, eta)
    I2 = _poly(c.b, eta)

    # The entire right-hand side of printed equation A.11 is inverted.
    cinv = 1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - c.mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (om * (2.0 - eta))^2
    C1 = 1.0 / cinv
    rho_number = eta / c.c[4]
    adisp = -2.0 * pi * rho_number * I1 * c.s1 -
            pi * rho_number * c.mbar * C1 * I2 * c.s2
    ahc + adisp
end

function _density_eval(c, eta::Float64)
    a = _helmholtz(c, Jet(eta, 1.0, 0.0))
    Z = 1.0 + eta * a.d
    qp = 1.0 + 2.0 * eta * a.d + eta^2 * a.d2
    (eta=eta, a=a.v, Z=Z, q=eta * Z, qp=qp, da=a.d, d2a=a.d2)
end

_pressure_scale(c) = R * c.T / (NUMBER_DENSITY_FACTOR * c.c[4])
_molar_density(c, eta) = eta / (NUMBER_DENSITY_FACTOR * c.c[4])

# Residual chemical potentials divided by R*T. Unlike log(phi), these
# remain defined at finite-density trial points with negative pressure.
function _chemical(c, eta::Float64)
    e = _density_eval(c, eta)
    n = c.model.n
    if n == 1
        return (a=e.a, Z=e.Z, qp=e.qp, mu=[e.a + e.Z - 1.0])
    end

    rho_number = eta / c.c[4]
    ax = zeros(n)
    for k in 1:n
        xd = [Jet(c.x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        cd = _context(c.T, xd, c.model)
        # No normalization here: A.33 uses independent mole fractions.
        ad = _helmholtz(cd, rho_number * cd.c[4])
        ax[k] = ad.d
    end
    weighted = sum(c.x[i] * ax[i] for i in 1:n)
    mu = [e.a + e.Z - 1.0 + ax[i] - weighted for i in 1:n]
    (a=e.a, Z=e.Z, qp=e.qp, mu=mu)
end

function _state_failure(n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN,
     Gres_J_mol=NaN, lnphi=fill(NaN, n), P_calculated_Pa=NaN,
     eta=NaN, root_count=0, converged=false, message=message)
end

function _state_from_root(c, eta, P, root_count)
    e = _chemical(c, eta)
    rho = _molar_density(c, eta)
    Pcalc = R * c.T * rho * e.Z

    # Use the requested pressure in the T,P reference-state conversion.
    # The independently calculated EOS pressure is checked below.
    Z = P / (rho * R * c.T)
    Z > 0.0 && isfinite(Z) ||
        return _state_failure(c.model.n, "invalid compressibility at density root")

    ct = _context(Jet(c.T, 1.0, 0.0), c.x, c.model)
    rho_number = eta / c.c[4]
    aT = _helmholtz(ct, rho_number * ct.c[4]).d
    A = R * c.T * e.a
    H = R * c.T * (-c.T * aT + Z - 1.0)

    # Public Sres uses the ideal-gas reference at the same T and density.
    # A.47 converts this to the same-T,P departure used with Gibbs energy.
    S = R * (-c.T * aT - e.a)
    STP = S + R * log(Z)
    G = R * c.T * (e.a + Z - 1.0 - log(Z))
    lnphi = [u + (Z - e.Z) - log(Z) for u in e.mu]
    massrho = rho * sum(c.x[i] * c.model.mass[i] for i in 1:c.model.n) / 1000.0

    finite = all(isfinite, (rho, massrho, Z, A, H, S, STP, G, Pcalc)) &&
             all(isfinite, lnphi)
    ok = finite && abs(Pcalc - P) <= _pressure_tolerance(P)
    (rho_mol_m3=rho, rho_mass_kg_m3=massrho, Z=Z,
     Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
     Sres_TP_J_mol_K=STP,
     Gres_J_mol=G, lnphi=lnphi, P_calculated_Pa=Pcalc,
     eta=eta, root_count=root_count, converged=ok,
     message=ok ? "converged" : "property or pressure residual check failed")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Units are K,
mol/m^3, angstrom, and K for epsilon/k. A zero density returns the exact
ideal-gas limit. Finite negative-pressure or mechanically unstable EOS
points can be evaluated; this function does not perform phase selection.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _real_scalar(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    xv, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xv, p)
    eta = rho * NUMBER_DENSITY_FACTOR * c.c[4]
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie in [0, pi/(3*sqrt(2)))"))
    e = _density_eval(c, eta)
    P = rho * R * T * e.Z
    A = R * T * e.a
    derivative = R * T * e.qp
    ok = all(isfinite, (P, A, e.Z, derivative))
    (P_Pa=P, Z=e.Z, Ares_J_mol=A, dP_drho=derivative,
     eta=eta, converged=ok,
     message=ok ? "evaluated" : "nonfinite EOS result")
end