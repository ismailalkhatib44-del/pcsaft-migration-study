module PCSAFT

export evaluate_pressure, evaluate_state, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM_DENSITY = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

struct Parameters
    n::Int
    T::Float64
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    epsilon::NTuple{2,Float64}
    k12::Float64
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n || throw(DimensionMismatch("$label must have length $n"))
    return nothing
end

function _pair(v, n, label)
    _vector(v, n, label)
    firstval = _positive(v[1], label)
    secondval = n == 1 ? firstval : _positive(v[2], label)
    return (firstval, secondval)
end

function _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "Temperature in K")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("Composition must be a vector"))
    n = length(x)
    n in (1, 2) || throw(DimensionMismatch("One or two components are required"))
    _vector(x, n, "Composition")
    all(v -> v isa Real && isfinite(v) && v >= 0, x) ||
        throw(ArgumentError("Mole fractions must be finite and nonnegative"))
    x1 = Float64(x[1])
    x2 = n == 1 ? 0.0 : Float64(x[2])
    total = x1 + x2
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    q = (x1 / total, x2 / total)

    segments = _pair(m, n, "Segment number")
    diameters = _pair(sigma_A, n, "Segment diameter in angstrom")
    energies = _pair(epsilon_K, n, "Segment energy in K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    for i in 1:n
        abs(kij[i, i]) <= 1.0e-14 ||
            throw(ArgumentError("The diagonal of kij must be zero"))
    end
    k = 0.0
    if n == 2
        isapprox(kij[1, 2], kij[2, 1], atol=1.0e-13, rtol=1.0e-13) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * Float64(kij[1, 2]) + 0.5 * Float64(kij[2, 1])
        isfinite(k) || throw(ArgumentError("Invalid binary interaction parameter"))
    end
    return Parameters(n, T, segments, diameters, energies, k), q
end

include("helmholtz.jl")
include("density.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state at prescribed molar density.
The zero-density limit is supported. Pressure can be negative on a
mechanically unstable or stretched isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p, q = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("Density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("Molar density must be finite and nonnegative"))
    c = _curve(p, q)
    eta = rho * c.b
    eta <= ETA_MAX ||
        throw(DomainError(eta, "Packing fraction exceeds close packing"))
    a, zr = _eos(c, eta)
    Z = 1.0 + zr
    pressure = rho * R * p.T * Z
    A = R * p.T * a
    all(isfinite, (pressure, Z, A)) ||
        error("Nonfinite PC-SAFT result at the specified density")
    return (P_Pa=pressure, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve a homogeneous state using the lowest-density root for `"vapor"`,
the highest-density root for `"liquid"`, or the minimum molar Gibbs
energy among mechanically stable roots for `"stable"`.

The primary entropy output follows the supplied constant-volume
residual convention. The constant-pressure residual is also returned.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p, q = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "Pressure in Pa")
    masses = _pair(molar_mass_g_mol, p.n, "Molar mass in g/mol")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _curve(p, q)
    RT = R * p.T
    target = P / RT
    roots = _roots(c, target)
    isempty(roots) &&
        error("No mechanically stable density root at the specified pressure")

    eta = first(roots)
    if phase == "liquid"
        eta = last(roots)
    elseif phase == "stable"
        gmin = Inf
        for e in roots
            ar, _ = _eos(c, e)
            z = target * c.b / e
            g = ar + z - 1.0 - log(z)
            if g < gmin
                eta = e
                gmin = g
            end
        end
    end

    rho = eta / c.b
    a, zr = _eos(c, eta)
    Z = target / rho
    _pressure_ok(c, eta, target) ||
        error("Density inversion did not reproduce the requested pressure")
    Z > 0.0 || error("Nonpositive compressibility at the density root")

    # The complex temperature perturbation holds molar density fixed.
    tc = complex(p.T, CS_STEP)
    ct = _curve(p, q, tc)
    at = imag(first(_eos(ct, rho * ct.b))) / CS_STEP
    ures_RT = -p.T * at
    A = RT * a
    H = RT * (ures_RT + Z - 1.0)
    S = R * (ures_RT - a)
    Sp = S + R * log(Z)

    ax = p.n == 1 ? 0.0 : first(_composition_derivatives(p, q, rho))
    g = a + Z - 1.0 - log(Z)
    lnphi = p.n == 1 ? [g] : [g + q[2] * ax, g - q[1] * ax]
    density_mass = rho * (q[1] * masses[1] + q[2] * masses[2]) * 1.0e-3

    all(isfinite, (rho, Z, zr, A, H, S, Sp, density_mass)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite homogeneous thermodynamic property")

    return (rho_mol_m3=rho, rho_kg_m3=density_mass, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=Sp, lnphi=lnphi, converged=true)
end

end