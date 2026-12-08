module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const PACK_FACTOR = (pi / 6.0) * NA * ANGSTROM3
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

struct Segment
    m::Float64
    sigma::Float64
    epsilon::Float64
end

struct Model
    first::Segment
    second::Segment
    k::Float64
    n::Int
end

function _number(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$name must be finite"))
    return z
end

function _positive(v, name)
    z = _number(v, name)
    z > 0.0 || throw(ArgumentError("$name must be positive"))
    return z
end

function _vector(v, n, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    length(v) == n ||
        throw(ArgumentError("$name must contain $n entries"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    _vector(m, n, "m")
    _vector(sigma, n, "sigma_A")
    _vector(epsilon, n, "epsilon_K")

    x1 = _number(x[1], "x[1]")
    x2 = n == 2 ? _number(x[2], "x[2]") : 0.0
    (0.0 <= x1 <= 1.0 && 0.0 <= x2 <= 1.0) ||
        throw(ArgumentError("mole fractions must be between zero and one"))
    sx = x1 + x2
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition = (x1 / sx, x2 / sx)

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    for i in 1:n
        _number(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k12 = _number(kij[1, 2], "kij[1,2]")
        k21 = _number(kij[2, 1], "kij[2,1]")
        isapprox(k12, k21; atol=1.0e-14, rtol=1.0e-13) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k12 + 0.5 * k21
    end

    a = Segment(_positive(m[1], "m[1]"),
                _positive(sigma[1], "sigma_A[1]"),
                _positive(epsilon[1], "epsilon_K[1]"))
    b = n == 2 ? Segment(_positive(m[2], "m[2]"),
                         _positive(sigma[2], "sigma_A[2]"),
                         _positive(epsilon[2], "epsilon_K[2]")) : a
    return Model(a, b, k, n), composition
end

function _mass(masses, x, n)
    _vector(masses, n, "molar_mass_g_mol")
    average = 0.0
    for i in 1:n
        average += x[i] * _positive(masses[i], "molar_mass_g_mol[$i]")
    end
    return average * 1.0e-3
end

include("helmholtz.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT equation at a specified
molar density. Signed pressures are retained inside the van der Waals loop.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    model, composition = _inputs(x, m, sigma_A, epsilon_K, kij)
    s = _prepare(model, T, composition)
    eta = rho * s.q
    0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction outside the physical range"))
    Z = 1.0 + _zres(s, eta)
    A = R * T * _ares(s, eta)
    P = rho * R * T * Z
    all(isfinite, (P, Z, A)) ||
        error("nonfinite fixed-density PC-SAFT result")
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. Phase may be "stable", "vapor", or "liquid".
The primary entropy output uses the ideal gas at the same temperature and
density. Sres_PT_J_mol_K uses the ideal gas at the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    model, composition = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _mass(molar_mass_g_mol, composition, model.n)
    s = _prepare(model, T, composition)
    target = P / (R * T)
    eta = _select_root(s, target, phase)
    rho = eta / s.q
    a = _ares(s, eta)
    zr = _zres(s, eta)
    Z = target / rho
    Z > 0.0 || error("nonpositive compressibility at pressure root")

    # Fixed-density derivative of the reduced residual Helmholtz energy.
    tc = complex(T, T * CS_STEP)
    st = _prepare(model, tc, composition)
    Tda = imag(_ares(st, rho * st.q)) / CS_STEP

    A = R * T * a
    H = R * T * (zr - Tda)
    S = -R * (a + Tda)
    logZ = log(Z)
    g = a + zr - logZ

    if model.n == 1
        lnphi = [g]
    else
        delta, _ = _composition_derivatives(model, T, composition, rho)
        lnphi = [g + composition[2] * delta,
                 g - composition[1] * delta]
    end

    all(isfinite, (rho, Z, A, H, S, g, rho * mass)) &&
        all(isfinite, lnphi) ||
        error("nonfinite homogeneous PC-SAFT result")

    return (rho_mol_m3=rho, rho_kg_m3=rho * mass,
            Z=Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_PT_J_mol_K=S + R * logZ,
            Gres_J_mol=R * T * g, lnphi=lnphi, converged=true)
end

end