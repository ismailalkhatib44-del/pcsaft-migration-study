# Full-precision universal coefficients from PERTPAR in the supplied
# Gross source. Rows correspond to powers eta^0 through eta^6.
const A_COEFFICIENTS = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B_COEFFICIENTS = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675)
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
    sigma3::Matrix{Float64}
    epsilonij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name contains nonfinite values"))
    v
end

function _model(m, sigma, epsilon, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("component parameter vector lengths differ"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v >= 0.0, ev) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) || throw(ArgumentError("kij contains nonfinite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kv[i, j], kv[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = k
            kv[j, i] = k
        end
    end
    s3 = [((sv[i] + sv[j]) / 2.0)^3 for i in 1:n, j in 1:n]
    eij = [(1.0 - kv[i, j]) * sqrt(ev[i]) * sqrt(ev[j])
           for i in 1:n, j in 1:n]
    all(isfinite, s3) && all(isfinite, eij) ||
        throw(ArgumentError("component parameters exceed numerical range"))
    Model(mv, sv, ev, kv, s3, eij)
end

function _composition(x, n)
    xv = _vector(x, "composition")
    length(xv) == n || throw(DimensionMismatch("composition length differs"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xv)
    s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./ s
end

function _masses(mass, n)
    mv = _vector(mass, "molar_mass_g_mol")
    length(mv) == n || throw(DimensionMismatch("molar mass length differs"))
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("molar masses must be positive"))
    mv
end

# Density-independent quantities. T or an entry of x may carry a Jet.
# Do not normalize x here: composition derivatives in A.33 are
# unconstrained partial derivatives, evaluated at a normalized state.
function _prepare(T, x, model::Model)
    n = length(x)
    seed = zero(T + x[1])
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mbar = seed
    c0 = seed
    c1 = seed
    c2 = seed
    c3 = seed
    for i in 1:n
        xm = x[i] * model.m[i]
        mbar = mbar + xm
        c0 = c0 + xm
        c1 = c1 + xm * d[i]
        c2 = c2 + xm * d[i]^2
        c3 = c3 + xm * d[i]^3
    end
    c0 = (pi / 6.0) * c0
    c1 = (pi / 6.0) * c1
    c2 = (pi / 6.0) * c2
    c3 = (pi / 6.0) * c3
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(i -> A_COEFFICIENTS[i][1] +
                   f1 * A_COEFFICIENTS[i][2] +
                   f2 * A_COEFFICIENTS[i][3], 7)
    b = ntuple(i -> B_COEFFICIENTS[i][1] +
                   f1 * B_COEFFICIENTS[i][2] +
                   f2 * B_COEFFICIENTS[i][3], 7)
    order1 = seed
    order2 = seed
    for i in 1:n, j in 1:n
        prefactor = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.epsilonij[i, j] / T
        order1 = order1 + prefactor * e
        order2 = order2 + prefactor * e^2
    end
    (d=d, mbar=mbar, c0=c0, c1=c1, c2=c2, c3=c3,
     a=a, b=b, order1=order1, order2=order2)
end

function _polynomial(coefficients, eta)
    v = coefficients[7]
    for i in 6:-1:1
        v = v * eta + coefficients[i]
    end
    v
end

# Reduced residual molar Helmholtz energy a = Ares/(R*T).
# rho is molecular number density in angstrom^-3.
function _helmholtz(rho, q, x, model::Model)
    eta = rho * q.c3
    w = 1.0 - eta
    z2 = rho * q.c2

    # A.6 rearranged to avoid division by density at the ideal-gas limit.
    u = q.c1 * q.c2 / (q.c0 * q.c3)
    v = q.c2^3 / (q.c0 * q.c3^2)
    ahs = 3.0 * u * eta / w + v * eta / w^2 +
          (v - 1.0) * log1p(-eta)

    chain = zero(ahs)
    for i in eachindex(x)
        h = q.d[i] / 2.0
        gminusone = eta / w + 3.0 * h * z2 / w^2 +
                    2.0 * (h * z2)^2 / w^3
        chain = chain - x[i] * (model.m[i] - 1.0) * log1p(gminusone)
    end
    ahc = q.mbar * ahs + chain

    # Corrected A.11: the entire expression is inverted.
    c1 = inv(1.0 + q.mbar * (8.0 * eta - 2.0 * eta^2) / w^4 +
             (1.0 - q.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (w * (2.0 - eta))^2)
    i1 = _polynomial(q.a, eta)
    i2 = _polynomial(q.b, eta)
    adisp = -2.0 * pi * rho * i1 * q.order1 -
            pi * rho * q.mbar * c1 * i2 * q.order2
    ahc + adisp
end

# Derivatives are with respect to eta at fixed T and composition.
function _point(eta::Float64, T::Float64, x, model::Model, q)
    ad = _helmholtz(Jet(eta, 1.0, 0.0) / q.c3, q, x, model)
    Z = 1.0 + eta * ad.d
    scale = R * T / (NUMBER_DENSITY_FACTOR * q.c3)
    rho = eta / (NUMBER_DENSITY_FACTOR * q.c3)
    P = scale * eta * Z
    dp = scale * (1.0 + 2.0 * eta * ad.d + eta^2 * ad.d2)
    (eta=eta, rho=rho, P=P, Z=Z, a=ad.v, dp=dp)
end

_finitepoint(p) = all(isfinite, (p.eta, p.rho, p.P, p.Z, p.a, p.dp))

# Residual chemical potential divided by RT; A.33.
function _chemical_potential(point, T, x, model::Model)
    n = length(x)
    ax = zeros(n)
    number_density = point.rho * NUMBER_DENSITY_FACTOR
    for k in 1:n
        xd = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
        qd = _prepare(T, xd, model)
        ax[k] = _helmholtz(number_density, qd, xd, model).d
    end
    offset = point.a + point.Z - 1.0 - dot(x, ax)
    ax .+ offset
end

function _state_failure(P, n, message)
    (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN, P_Pa=P,
     Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
     Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
     lnphi=fill(NaN, n), converged=false, status=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density
returns the exact ideal-gas limit. A negative calculated pressure is
allowed: this interface also describes mechanically unstable states.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    q = _prepare(T, xv, model)
    eta = rho * NUMBER_DENSITY_FACTOR * q.c3
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    point = _point(eta, T, xv, model, q)
    ok = _finitepoint(point)
    (P_Pa=point.P, Z=point.Z, Ares_J_mol=R * T * point.a,
     converged=ok, status=ok ? "evaluated" : "nonfinite EOS result",
     eta=eta, dP_drho=point.dp * NUMBER_DENSITY_FACTOR * q.c3)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Select the lowest-density, highest-density, or minimum-Gibbs homogeneous
mechanically stable pressure root for phase "vapor", "liquid", or "stable".

Sres_J_mol_K uses the same-T,density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K supplies the same-T,P reference of paper A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xv = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = _prepare(T, xv, model)
    roots = _roots(T, P, xv, model, q)
    isempty(roots) &&
        return _state_failure(P, n, "no converged mechanically stable pressure root")
    point = if selection == "vapor"
        first(roots)
    elseif selection == "liquid"
        last(roots)
    else
        energies = [p.a + p.Z - 1.0 - log(p.Z) for p in roots]
        roots[argmin(energies)]
    end
    mu = _chemical_potential(point, T, xv, model)
    lnphi = mu .- log(point.Z)

    # Temperature differentiation at fixed number density, not fixed eta.
    tq = _prepare(Jet(T, 1.0, 0.0), xv, model)
    at = _helmholtz(point.rho * NUMBER_DENSITY_FACTOR, tq, xv, model).d
    A = R * T * point.a
    H = R * T * (-T * at + point.Z - 1.0)
    Sv = -R * (point.a + T * at)
    Sp = Sv + R * log(point.Z)
    G = R * T * (point.a + point.Z - 1.0 - log(point.Z))
    ok = all(isfinite, (A, H, Sv, Sp, G)) && all(isfinite, lnphi)
    (rho_mol_m3=point.rho,
     rho_mass_kg_m3=point.rho * dot(xv, masses) / 1000.0,
     Z=point.Z, P_Pa=point.P, Ares_J_mol=A, Hres_J_mol=H,
     Sres_J_mol_K=Sv, Sres_TP_J_mol_K=Sp, Gres_J_mol=G,
     lnphi=lnphi, converged=ok,
     status=ok ? "converged" : "nonfinite property result",
     eta=point.eta, pressure_residual_Pa=point.P - P,
     mechanically_stable=point.dp > 0.0, density_root_count=length(roots))
end