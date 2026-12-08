module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const MOL_TO_NUMBER_A3 = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const COMPLEX_STEP = 1.0e-20

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    f = Float64(value)
    isfinite(f) && f > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return f
end

function _vector(values, name)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    result = Vector{Float64}(undef, length(values))
    for (i, value) in enumerate(values)
        value isa Real || throw(ArgumentError("$name must contain real numbers"))
        result[i] = Float64(value)
        isfinite(result[i]) ||
            throw(ArgumentError("$name must contain finite numbers"))
    end
    return result
end

function _positive_vector(values, name, n)
    v = _vector(values, name)
    length(v) == n || throw(DimensionMismatch("$name must have $n entries"))
    all(t -> t > 0.0, v) ||
        throw(ArgumentError("$name must contain positive values"))
    return v
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    fractions = _vector(x, "x")
    n = length(fractions)
    n in (1, 2) || throw(ArgumentError("One or two components are required"))
    all(t -> 0.0 <= t <= 1.0, fractions) ||
        throw(ArgumentError("Mole fractions must lie in [0, 1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    fractions ./= total

    segments = _positive_vector(m, "m", n)
    diameters = _positive_vector(sigma_A, "sigma_A", n)
    energies = _positive_vector(epsilon_K, "epsilon_K", n)

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    k = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        value = kij[i, j]
        value isa Real || throw(ArgumentError("kij entries must be real"))
        k[i, j] = Float64(value)
        isfinite(k[i, j]) ||
            throw(ArgumentError("kij entries must be finite"))
    end
    for i in 1:n
        iszero(k[i, i]) ||
            throw(ArgumentError("The diagonal of kij must be zero"))
        for j in 1:(i - 1)
            isapprox(k[i, j], k[j, i]; atol=1.0e-14, rtol=1.0e-13) ||
                throw(ArgumentError("kij must be symmetric"))
            average = 0.5 * k[i, j] + 0.5 * k[j, i]
            k[i, j] = average
            k[j, i] = average
        end
    end
    return Tuple(fractions), Parameters(segments, diameters, energies, k)
end

include("helmholtz.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT equation of state at
specified molar density. The pressure is in Pa and the residual molar
Helmholtz free energy is in J/mol. Signed pressures are retained when
evaluating the mathematical continuation of a subcritical isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    composition, c = _inputs(x, m, sigma_A, epsilon_K, kij)
    q = _mixture(T, composition, c)
    eta = rho * q.fac
    0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "Density exceeds the physical packing range or underflows"))

    z = 1.0 + _zres(q, eta)
    a = _helmholtz(q, eta)
    pressure = rho * R * T * z
    energy = R * T * a
    all(isfinite, (z, pressure, energy)) ||
        error("Nonfinite fixed-density PC-SAFT result")

    return (P_Pa=pressure, Z=z, Ares_J_mol=energy, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. The phase is "vapor", "liquid" or "stable".
The stable selection minimizes Gibbs energy among mechanically stable
density roots at the specified composition.

Sres_J_mol_K uses the fixed-volume ideal-gas reference of the supplied
public data. Sres_TP_J_mol_K supplies the fixed-pressure alternative.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\" or \"liquid\""))

    composition, c = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, "molar_mass_g_mol",
                              length(composition))
    q = _mixture(T, composition, c)
    p = P / (R * T)
    rho = _select_density(q, p, phase)
    eta = rho * q.fac
    Z = p / rho
    Z > 0.0 && isfinite(Z) ||
        error("The requested state has no positive compressibility factor")

    a = _helmholtz(q, eta)
    zr = Z - 1.0
    ax, _ = _composition_derivatives(T, composition, c, rho)
    mu = _chemical_potentials(composition, a, zr, ax)
    logZ = log(Z)
    lnphi = [v - logZ for v in mu]

    # The temperature derivative is taken before any density inversion,
    # keeping molar density and composition fixed, as required by A.46.
    Tc = complex(T, T * COMPLEX_STEP)
    qt = _mixture(Tc, composition, c)
    Tda = imag(_helmholtz(qt, rho * qt.fac)) / COMPLEX_STEP

    Ares = R * T * a
    Hres = R * T * (zr - Tda)
    Sres = -R * (a + Tda)
    SresTP = Sres + R * logZ
    mass = sum(composition[i] * masses[i] for i in eachindex(composition))
    rho_mass = rho * mass * 1.0e-3

    all(isfinite, (rho, Z, Ares, Hres, Sres, SresTP, rho_mass)) &&
        all(isfinite, lnphi) || error("Nonfinite PC-SAFT state result")

    return (rho_mol_m3=rho, rho_kg_m3=rho_mass, Z=Z,
            Ares_J_mol=Ares, Hres_J_mol=Hres,
            Sres_J_mol_K=Sres, Sres_TP_J_mol_K=SresTP,
            lnphi=lnphi, converged=true)
end

end