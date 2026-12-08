module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const MOL_TO_A3 = N_A * 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1.0e-9
const COMPLEX_STEP = 1.0e-20

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(value))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _parameters(x, m, sigma, epsilon, kij)
    X = _vector(x, "x")
    n = length(X)
    1 <= n <= 2 ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0, X) ||
        throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(X)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    X ./= sx

    M = _vector(m, "m")
    S = _vector(sigma, "sigma_A")
    E = _vector(epsilon, "epsilon_K")
    for (v, name) in ((M, "m"), (S, "sigma_A"), (E, "epsilon_K"))
        length(v) == n ||
            throw(ArgumentError("$name and x have different lengths"))
        all(t -> t > 0, v) ||
            throw(ArgumentError("$name must be strictly positive"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            K[i, j] = K[j, i] = (K[i, j] + K[j, i]) / 2
        end
    end
    return X, Parameters(M, S, E, K)
end

function _masses(mass, n)
    M = _vector(mass, "molar_mass_g_mol")
    length(M) == n ||
        throw(ArgumentError("molar masses and x have different lengths"))
    all(t -> t > 0, M) ||
        throw(ArgumentError("molar masses must be strictly positive"))
    return M
end

include("eos.jl")
include("density.jl")
include("bubble.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density is
accepted as the ideal-gas limit. Negative pressures on metastable/unstable
parts of an isotherm are returned without taking a logarithm of pressure.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    X, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    ctx = _prepare(T, X, p)
    eta = rho * ctx.factor
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical domain"))
    s = _at_eta(eta, ctx)
    pressure = rho * R * T * s.Z
    all(isfinite, (pressure, s.Z, s.a)) ||
        error("nonfinite EOS result")
    return (
        P_Pa=pressure,
        Z=s.Z,
        Ares_J_mol=R * T * s.a,
        rho_mol_m3=rho,
        eta=eta,
        converged=true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Vapor and liquid select the lowest
and highest mechanically stable density roots. Stable selects the root with
the lowest homogeneous Gibbs energy at the supplied composition.

Ares and Sres_J_mol_K use an ideal gas at the same T and molar density, matching
the supplied public reference table. Sres_PT_J_mol_K additionally provides
the entropy departure from an ideal gas at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    X, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(X))
    ctx = _prepare(T, X, p)
    iso = _isotherm(ctx)
    roots = _density_roots(P, iso)
    isempty(roots) &&
        error("no converged mechanically stable density root in the physical domain")

    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = map(roots) do e
            s = _at_eta(e, ctx)
            s.a + s.Z - 1 - log(s.Z)
        end
        roots[argmin(gibbs)]
    end

    rho = eta / ctx.factor
    chemical = _chemical(ctx, eta, p)
    s = chemical.eos
    lnphi = chemical.mu .- log(s.Z)

    # Differentiate reduced a at fixed molar density and fixed composition.
    tctx = _prepare(complex(T, COMPLEX_STEP), X, p)
    aT = imag(_at_eta(rho * tctx.factor, tctx).a) / COMPLEX_STEP
    A = R * T * s.a
    U = -R * T^2 * aT
    H = U + R * T * (s.Z - 1)
    Srho = -R * (s.a + T * aT)
    Spt = Srho + R * log(s.Z)
    G = R * T * (s.a + s.Z - 1 - log(s.Z))
    Pcalc = rho * R * T * s.Z
    all(isfinite, (rho, s.Z, A, H, Srho, Spt, G)) &&
        all(isfinite, lnphi) || error("nonfinite state result")

    return (
        T_K=T,
        P_Pa=Pcalc,
        rho_mol_m3=rho,
        rho_kg_m3=rho * sum(X .* masses) / 1000,
        Z=s.Z,
        Ares_J_mol=A,
        Ures_J_mol=U,
        Hres_J_mol=H,
        Sres_J_mol_K=Srho,
        Sres_PT_J_mol_K=Spt,
        Gres_J_mol=G,
        lnphi=lnphi,
        mu_res_over_RT=chemical.mu,
        eta=eta,
        phase=String(phase),
        density_roots_mol_m3=roots ./ ctx.factor,
        relative_pressure_residual=(Pcalc - P) / P,
        converged=true,
    )
end

end