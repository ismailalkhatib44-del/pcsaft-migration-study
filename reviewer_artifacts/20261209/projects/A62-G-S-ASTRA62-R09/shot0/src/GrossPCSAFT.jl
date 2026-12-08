module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const MOL_TO_ANGSTROM = AVOGADRO * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))

# Pure fluids use a second, identical component with zero mole fraction.
# This permits a common thermodynamic kernel for both supported dimensions.
struct Fluid
    n::Int
    m::NTuple{2,Float64}
    sigma::NTuple{2,Float64}
    epsilon::NTuple{2,Float64}
    kij::Float64
end

function _number(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$label must be finite"))
    return z
end

function _positive(v, label)
    z = _number(v, label)
    z > 0.0 || throw(ArgumentError("$label must be positive"))
    return z
end

function _vector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$label must contain $n entries"))
    return [_number(z, label) for z in v]
end

function _positive_pair(v, n, label)
    a = _vector(v, n, label)
    all(z -> z > 0.0, a) ||
        throw(ArgumentError("$label entries must be positive"))
    return (a[1], n == 1 ? a[1] : a[2])
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    fractions = _vector(x, n, "composition")
    all(z -> 0.0 <= z <= 1.0, fractions) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    fractions ./= total
    xp = n == 1 ? (1.0, 0.0) : (fractions[1], fractions[2])

    mp = _positive_pair(m, n, "segment number")
    sp = _positive_pair(sigma_A, n, "segment diameter")
    ep = _positive_pair(epsilon_K, n, "segment energy divided by k")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    for i in 1:n
        _number(kij[i, i], "kij diagonal") == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
    end
    k = 0.0
    if n == 2
        k = _number(kij[1, 2], "kij")
        kr = _number(kij[2, 1], "kij")
        isapprox(k, kr; atol=1.0e-14, rtol=1.0e-14) ||
            throw(ArgumentError("kij must be symmetric"))
        k = 0.5 * k + 0.5 * kr
    end
    return T, xp, Fluid(n, mp, sp, ep, k)
end

include("helmholtz.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state at specified molar density.
The zero-density limit is supported. Negative calculated pressures are
retained for mathematical evaluation inside the two-phase region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xp, f = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    c = _mixture(f, T, xp[1], xp[2])
    eta = rho * c.b
    0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds close packing"))
    d = _density_data(c, eta)
    p = rho * R * T * d.Z
    a = R * T * d.a
    all(isfinite, (p, d.Z, a, d.slope)) ||
        error("nonfinite fixed-density PC-SAFT result")
    return (P_Pa=p, Z=d.Z, Ares_J_mol=a,
            eta=eta, dP_drho_J_mol=R*T*d.slope, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous state. Use `"vapor"` for the lowest-density
mechanically stable root, `"liquid"` for the highest, or `"stable"` for
the root of lowest molar Gibbs energy at the supplied composition.

`Sres_J_mol_K` uses the equal-temperature, equal-density ideal reference
of the supplied public results. `Sres_TP_J_mol_K` uses the equal-pressure
reference of Gross and Sadowski, Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xp, f = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    p = _positive(P_Pa, "pressure")
    masses = _positive_pair(molar_mass_g_mol, f.n, "molar mass")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    c = _mixture(f, T, xp[1], xp[2])
    q = p * c.b / (R * T)
    eta = _select_root(c, q, phase)
    rho = eta / c.b
    d = _density_data(c, eta)
    # At very low liquid pressures the pressure specification gives a
    # more accurate Z than subtraction of large residual contributions.
    Z = q / eta
    Z > 0.0 || error("nonpositive compressibility at pressure root")
    logZ = log(Z)

    ct = _mixture(f, Jet(T, 1.0, 0.0), Jet(xp[1]), Jet(xp[2]))
    at = _helmholtz(ct, ct.b * rho)
    Tda = T * at.d
    RT = R * T
    A = RT * d.a
    U = -RT * Tda
    H = RT * (Z - 1.0 - Tda)
    S = -R * (d.a + Tda)
    Stp = S + R * logZ
    g = d.a + (Z - 1.0) - logZ
    G = RT * g

    if f.n == 1
        lnphi = [g]
    else
        cx = _composition_mixture(f, T, xp)
        ax = _helmholtz(cx, cx.b * rho).d
        lnphi = [g + xp[2] * ax, g - xp[1] * ax]
    end

    massdensity = rho * (xp[1]*masses[1] + xp[2]*masses[2]) * 1.0e-3
    all(isfinite, (rho, massdensity, Z, A, U, H, S, Stp, G)) &&
        all(isfinite, lnphi) || error("nonfinite homogeneous PC-SAFT result")

    return (rho_mol_m3=rho, rho_kg_m3=massdensity,
            mass_density_kg_m3=massdensity, P_Pa=p,
            Z=Z, Ares_J_mol=A, Ures_J_mol=U, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_TP_J_mol_K=Stp,
            Gres_J_mol=G, lnphi=lnphi, eta=eta,
            dP_drho_J_mol=RT*d.slope, converged=true)
end

end