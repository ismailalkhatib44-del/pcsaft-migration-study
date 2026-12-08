module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point
export R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)
const CS_STEP = 1.0e-20

# Full-precision constants from PERTPAR in the supplied Gross source.
# Each row contains the coefficients multiplying 1, (m-1)/m,
# and (m-1)(m-2)/m^2, respectively.
const A_COEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const B_COEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    return Vector{Float64}(value)
end

function _validate(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    1 <= n <= 2 ||
        throw(ArgumentError("one or two components are supported"))
    length(xx) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> isfinite(v) && v > 0, mm) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0, ss) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v >= 0, ee) ||
        throw(ArgumentError("energy parameters must be finite and nonnegative"))
    all(v -> isfinite(v) && v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return temperature, xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar-mass dimensions must match the components"))
    all(v -> isfinite(v) && v > 0, mm) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mm
end

# This internal preparation deliberately does not normalize x.
# Unconstrained composition derivatives are required by Appendix A.33.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * p.m[i] for i in 1:n)
    q = ntuple(k -> (pi / 6) *
               sum(x[i] * p.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    aa = [row[1] + f1 * row[2] + f2 * row[3] for row in A_COEFF]
    bb = [row[1] + f1 * row[2] + f2 * row[3] for row in B_COEFF]
    order1 = zero(T + mb)
    order2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        order1 += weight * (eij / T)
        order2 += weight * (eij / T)^2
    end
    return (T=T, x=x, p=p, d=d, mb=mb, q=q, aa=aa, bb=bb,
            order1=order1, order2=order2,
            punit=R * T / (NUMBER_FACTOR * q[4]))
end

# Polynomial value and first derivative, without negative powers at eta=0.
function _poly_and_derivative(coeff, eta)
    value = coeff[end] + zero(eta)
    deriv = zero(value)
    for k in (length(coeff) - 1):-1:1
        deriv = deriv * eta + value
        value = value * eta + coeff[k]
    end
    return value, deriv
end

# Reduced residual Helmholtz energy and total compressibility factor.
# The algebraic moment ratios have finite limits at zero density.
# All operations remain analytic for complex-step differentiation.
function _helmholtz_z(c, eta)
    w = 1 - eta
    q0, q1, q2, q3 = c.q
    aratio = q1 * q2 / (q0 * q3)
    bratio = q2^3 / (q0 * q3^2)

    ahs = 3 * aratio * eta / w +
          bratio * eta / w^2 +
          (bratio - 1) * log1p(-eta)
    zhs = eta / w +
          3 * aratio * eta / w^2 +
          bratio * eta^2 * (3 - eta) / w^3

    achain = zero(eta + c.mb)
    zchain = zero(eta + c.mb)
    for i in eachindex(c.x)
        u = (c.d[i] / 2) * q2 / q3
        gm1 = eta / w + 3 * u * eta / w^2 +
              2 * u^2 * eta^2 / w^3
        rho_dg = eta / w^2 +
                 3 * u * eta * (1 + eta) / w^3 +
                 2 * u^2 * eta^2 * (2 + eta) / w^4
        weight = c.x[i] * (c.p.m[i] - 1)
        achain -= weight * log1p(gm1)
        zchain -= weight * rho_dg / (1 + gm1)
    end

    i1, di1 = _poly_and_derivative(c.aa, eta)
    i2, di2 = _poly_and_derivative(c.bb, eta)
    f = (8 * eta - 2 * eta^2) / w^4
    g = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (w * (2 - eta))^2

    # Corrected A.11: the entire bracket is inverted.
    c1 = inv(1 + c.mb * f + (1 - c.mb) * g)
    c2 = -c1^2 * (
        c.mb * (-4 * eta^2 + 20 * eta + 8) / w^5 +
        (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (w * (2 - eta))^3
    )

    number_density = eta / q3
    adisp = -2 * pi * number_density * i1 * c.order1 -
            pi * number_density * c.mb * c1 * i2 * c.order2
    zdisp = -2 * pi * number_density * (i1 + eta * di1) * c.order1 -
            pi * number_density * c.mb * c.order2 *
            (c1 * (i2 + eta * di2) + c2 * eta * i2)

    return c.mb * ahs + achain + adisp,
           1 + c.mb * zhs + zchain + zdisp
end

function _raw(T, rho, x, p)
    c = _prepare(T, x, p)
    eta = rho * NUMBER_FACTOR * c.q[4]
    return _helmholtz_z(c, eta)
end

function _pressure_eta(c, eta)
    _, z = _helmholtz_z(c, eta)
    return c.punit * eta * z
end

function _pressure_slope(c, eta)
    return imag(_pressure_eta(c, complex(eta, CS_STEP))) / CS_STEP
end

_density(c, eta) = eta / (NUMBER_FACTOR * c.q[4])

function _check_eta(eta)
    isfinite(eta) && 0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
end

# Residual chemical potentials divided by RT, referenced at fixed T,rho.
function _chemical(T, rho, x, p)
    c = _prepare(T, x, p)
    eta = rho * NUMBER_FACTOR * c.q[4]
    a, z = _helmholtz_z(c, eta)
    dax = zeros(length(x))
    for k in eachindex(x)
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, CS_STEP)
        ac, _ = _raw(T, rho, xc, p)
        dax[k] = imag(ac) / CS_STEP
    end
    correction = sum(x[i] * dax[i] for i in eachindex(x))
    mu = [a + z - 1 + dax[i] - correction for i in eachindex(x)]
    return (mu=mu, a=a, z=z, context=c, eta=eta)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating EOS at fixed molar density.
The total Z includes the ideal-gas contribution. Ares is referenced to
an ideal gas at the same temperature, density, and composition.
Zero density is accepted as the analytic ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(T, xx, p)
    eta = rho * NUMBER_FACTOR * c.q[4]
    _check_eta(eta)
    a, z = _helmholtz_z(c, eta)
    pressure = rho * R * T * z
    all(isfinite, (a, z, pressure)) ||
        error("nonfinite EOS result")
    return (P_Pa=pressure, Z=z, Ares_J_mol=R * T * a,
            eta=eta, converged=true)
end

include("equilibria.jl")

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the density and return homogeneous properties. Phase is "vapor",
"liquid", or "stable". Stable selects the lowest Gibbs energy among
mechanically stable density roots at the specified composition.

Sres_J_mol_K uses the same-density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K additionally supplies the same-pressure
entropy convention in Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, xx, p)
    roots = _density_roots(c, pressure)
    isempty(roots) &&
        error("no mechanically stable density root in the fluid domain")

    index = if phase_name == "vapor"
        1
    elseif phase_name == "liquid"
        length(roots)
    else
        energies = [_gibbs_at_pressure(c, eta, pressure) for eta in roots]
        argmin(energies)
    end

    eta = roots[index]
    rho = _density(c, eta)
    chemical = _chemical(T, rho, xx, p)
    a = chemical.a
    z = pressure / (rho * R * T)
    z > 0 || error("nonpositive compressibility at the selected root")
    at_complex, _ = _raw(complex(T, CS_STEP), rho, xx, p)
    aT = imag(at_complex) / CS_STEP

    lnphi = chemical.mu .+ (z - chemical.z - log(z))
    ures = -R * T^2 * aT
    ares = R * T * a
    hres = ures + R * T * (z - 1)
    sres_density = (ures - ares) / T
    sres_pressure = sres_density + R * log(z)
    gres = R * T * (a + z - 1 - log(z))
    calculated_pressure = _pressure_eta(c, eta)
    residual = abs(calculated_pressure - pressure) / pressure

    all(isfinite, (rho, z, ares, hres, sres_density, gres)) &&
        all(isfinite, lnphi) || error("nonfinite state properties")

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=rho * sum(xx .* mass) / 1000,
        Z=z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres_density,
        Sres_TP_J_mol_K=sres_pressure,
        Ures_J_mol=ures,
        Gres_J_mol=gres,
        lnphi=lnphi,
        eta=eta,
        pressure_residual=residual,
        density_root_count=length(roots),
        phase=phase_name,
        converged=true,
    )
end

end