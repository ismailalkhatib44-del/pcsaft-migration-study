module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(values, n, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(values) == n ||
        throw(DimensionMismatch("$label must contain $n entries"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers"))
    v = Float64[a for a in values]
    all(isfinite, v) ||
        throw(ArgumentError("$label contains a nonfinite value"))
    return v
end

function _positive_vector(values, n, label)
    v = _vector(values, n, label)
    all(a -> a > 0.0, v) ||
        throw(ArgumentError("$label entries must be positive"))
    return v
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    xx = _vector(x, n, "x")
    all(v -> 0.0 <= v <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must be in [0,1]"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _positive_vector(m, n, "m")
    ss = _positive_vector(sigma_A, n, "sigma_A")
    ee = _positive_vector(epsilon_K, n, "epsilon_K")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be a $n by $n matrix"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij contains a nonfinite value"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            a = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = a
            kk[j, i] = a
        end
    end
    return Model(mm, ss, ee, kk), xx
end

include("eos.jl")
include("roots.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state at specified molar density.
Pressure is in Pa and residual molar Helmholtz energy is in J/mol.
The EOS may produce negative pressure in a metastable or unstable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    model, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _curve(model, T, xx)
    eta = rho * c.scale
    0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction outside the physical range"))
    z = _z(c, eta)
    a = _energy(c, eta)
    p = rho * R * T * z
    A = R * T * a
    all(isfinite, (p, z, A)) ||
        error("nonfinite PC-SAFT pressure or Helmholtz energy")
    return (P_Pa=p, Z=z, Ares_J_mol=A, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state at specified temperature and pressure.
`phase` selects the lowest-density, highest-density, or minimum-Gibbs
mechanically stable root using "vapor", "liquid", or "stable".

Sres_J_mol_K is the entropy departure at equal T and molar density.
Sres_TP_J_mol_K is the corresponding departure at equal T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model, xx = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, length(xx),
                              "molar_mass_g_mol")
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    choice = lowercase(String(phase))
    choice in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _curve(model, T, xx)
    roots = _density_roots(c, P, T)
    isempty(roots) &&
        error("no mechanically stable density root within the packing limit")

    eta = roots[1]
    if choice == "liquid"
        eta = roots[end]
    elseif choice == "stable" && length(roots) > 1
        best = Inf
        for e in roots
            zz = P * c.scale / (R * T * e)
            g = _energy(c, e) + zz - 1.0 - log(zz)
            if g < best
                best = g
                eta = e
            end
        end
    end

    rho = eta / c.scale
    z = P / (rho * R * T)
    a = _energy(c, eta)
    z_eos = _z(c, eta)
    abs(z_eos - z) <= 2.0e-9 * z + 2.0e-12 ||
        error("density root failed the pressure residual check")

    # Temperature derivative at fixed molar density and composition.
    tc = complex(T, T * CS_STEP)
    ct = _curve(model, tc, xx)
    TaT = imag(_energy(ct, rho * ct.scale)) / CS_STEP

    A = R * T * a
    H = R * T * (z - 1.0 - TaT)
    S = R * (-a - TaT)
    STP = S + R * log(z)

    ax = length(xx) == 2 ? _composition_derivatives(model, T, xx, rho)[1] : 0.0
    mu = _chemical_potentials(a, z, ax, xx)
    lnphi = mu .- log(z)
    mass_density = rho * sum(xx .* masses) * 1.0e-3

    all(isfinite, (rho, mass_density, z, A, H, S, STP)) &&
        all(isfinite, lnphi) ||
        error("nonfinite thermodynamic state")
    return (rho_mol_m3=rho, rho_kg_m3=mass_density, Z=z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, lnphi=lnphi,
            mu_res_over_RT=mu, converged=true)
end

end