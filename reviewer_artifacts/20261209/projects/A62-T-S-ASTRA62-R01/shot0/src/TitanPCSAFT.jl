module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

# Pure fluids are internally represented by a second, identical component
# with zero mole fraction. This keeps the thermodynamic kernel uniform.
struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    energy::NTuple{2,Float64}
    k::Float64
end

function _number(value, label)
    value isa Real && !(value isa Bool) ||
        throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$label must be finite"))
    return v
end

function _positive(value, label)
    v = _number(value, label)
    v > 0.0 || throw(ArgumentError("$label must be positive"))
    return v
end

function _checkvector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$label must contain $n entries"))
end

function _parameter_pair(v, n, label)
    _checkvector(v, n, label)
    a = _positive(v[1], "$label[1]")
    b = n == 1 ? a : _positive(v[2], "$label[2]")
    return (a, b)
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("Composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("Only one or two components are supported"))

    x1 = _number(x[1], "x[1]")
    x2 = n == 1 ? 0.0 : _number(x[2], "x[2]")
    (0.0 <= x1 <= 1.0 && 0.0 <= x2 <= 1.0) ||
        throw(ArgumentError("Mole fractions must lie in [0,1]"))
    total = x1 + x2
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one"))

    segments = _parameter_pair(m, n, "m")
    diameters = _parameter_pair(sigma_A, n, "sigma_A")
    energies = _parameter_pair(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n,$n)"))
    for i in 1:n
        _number(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k = _number(kij[1, 2], "kij[1,2]")
        k21 = _number(kij[2, 1], "kij[2,1]")
        k == k21 || throw(ArgumentError("kij must be symmetric"))
    end

    f = Fluid(n, segments, diameters, energies, k)
    return f, (x1 / total, x2 / total)
end

include("eos.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at fixed molar density.
Return pressure in Pa, total compressibility factor, residual molar
Helmholtz energy in J/mol, and a convergence flag.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    f, z = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _mix(f, T, z)
    e = rho * c.b
    (0.0 < e <= ETA_MAX) ||
        throw(DomainError(e, "Packing fraction outside the physical interval"))

    Z = 1.0 + _zres(c, e)
    P = rho * R * T * Z
    A = R * T * _ares(c, e)
    all(isfinite, (P, Z, A)) ||
        error("Nonfinite fixed-density PC-SAFT result")

    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state at specified temperature and pressure.
The phase selector is "stable", "vapor", or "liquid".
The principal entropy output uses the supplied public reference's
equal-temperature, equal-density ideal-gas convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    f, z = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _parameter_pair(molar_mass_g_mol, f.n, "molar_mass_g_mol")
    M = (z[1] * masses[1] + z[2] * masses[2]) * 1.0e-3

    c = _mix(f, T, z)
    target = P * c.b / (R * T)
    isfinite(target) && target > 0.0 ||
        throw(DomainError(P, "Pressure cannot be represented in reduced units"))

    e = _select_root(c, target, phase)
    rho = e / c.b
    Z = target / e
    a = _ares(c, e)

    # The temperature derivative holds molecular density and composition
    # fixed. The effective segment diameters change with temperature.
    ct = _mix(f, complex(T, CS_STEP), z)
    aT = imag(_ares(ct, rho * ct.b)) / CS_STEP

    cx = _composition_mix(f, T, z)
    mu = _chemical(c, cx, z, e, Z - 1.0)
    logZ = log(Z)
    lnphi = [mu[i] - logZ for i in 1:f.n]

    A = R * T * a
    H = R * T * (-T * aT + Z - 1.0)
    Sv = R * (-T * aT - a)
    Sp = Sv + R * logZ
    Gp = R * T * (a + Z - 1.0 - logZ)
    massrho = rho * M

    all(isfinite, (rho, massrho, Z, A, H, Sv, Sp, Gp)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite homogeneous PC-SAFT result")

    return (rho_mol_m3=rho,
            rho_kg_m3=massrho,
            Z=Z,
            Ares_J_mol=A,
            Hres_J_mol=H,
            Sres_J_mol_K=Sv,
            Sres_TP_J_mol_K=Sp,
            Gres_J_mol=Gp,
            lnphi=lnphi,
            mu_res_over_RT=[mu[i] for i in 1:f.n],
            packing_fraction=e,
            converged=true)
end

end