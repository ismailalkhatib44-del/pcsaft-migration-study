module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const CS_STEP = 1.0e-20

include("kernel.jl")
include("roots.jl")
include("bubble.jl")

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(values, n, name; positive=false)
    values isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(values) == n || throw(DimensionMismatch("$name must have length $n"))
    all(v -> v isa Real, values) || throw(ArgumentError("$name must contain real numbers"))
    out = Float64.(values)
    all(isfinite, out) || throw(ArgumentError("$name must be finite"))
    if positive
        all(v -> v > 0, out) || throw(ArgumentError("$name must be positive"))
    end
    return out
end

function _inputs(x, m, sigma, epsilon, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    xx = _vector(x, n, "x")
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0 && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    xx ./= sx

    mm = _vector(m, n, "m"; positive=true)
    ss = _vector(sigma, n, "sigma_A"; positive=true)
    ee = _vector(epsilon, n, "epsilon_K"; positive=true)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 || throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at a prescribed molar density.
Density may be zero. Negative EOS pressures are returned without attempting
to take their logarithm. Inputs and outputs use SI except sigma_A.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _cache(T, xx, p)
    eta = rho * c.q
    0 <= eta < 1 || throw(DomainError(eta, "packing fraction must lie in [0,1)"))
    a, z = _az(c, eta)
    pressure = rho * R * T * z
    all(isfinite, (a, z, pressure)) || error("nonfinite PC-SAFT evaluation")
    return (P_Pa=pressure, Z=z, Ares_J_mol=R*T*a,
            eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the least/greatest mechanically stable density root.
Stable selects the root of least molar Gibbs energy at fixed T, P, x.

Ares and Sres use the ideal gas at the same temperature and molar density.
Hres is the residual enthalpy. See README for the explicit identities.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol"; positive=true)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    ph = lowercase(strip(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    c = _cache(T, xx, p)
    roots = _etas(c, P, _branches(c))
    isempty(roots) && error("no mechanically stable density root found below eta=0.99")

    selected = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = [_gibbs(c, e) for e in roots]
        roots[argmin(gibbs)]
    end

    rho = selected / c.q
    a, z = _az(c, selected)
    z > 0 || error("density solution has nonpositive compressibility factor")
    mu = _mu(T, rho, xx, p, c)
    lnphi = mu .- log(z)

    # Differentiate reduced Helmholtz energy at fixed molar density, not
    # along a constant-pressure density solution.
    ct = _cache(complex(T, CS_STEP), xx, p)
    at, _ = _az(ct, rho * ct.q)
    da_dT = imag(at) / CS_STEP
    A = R * T * a
    U = -R * T^2 * da_dT
    H = U + R * T * (z - 1)
    S = -R * (a + T * da_dT)
    pcalc = rho * R * T * z

    all(isfinite, (rho, z, A, H, S)) && all(isfinite, lnphi) ||
        error("nonfinite state properties")
    abs(pcalc - P) <= max(1e-3, 2e-8 * P) ||
        error("density root failed its pressure residual check")

    return (rho_mol_m3=rho,
            rho_kg_m3=rho * sum(xx .* mass) / 1000,
            Z=z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Ures_J_mol=U,
            Sres_TP_J_mol_K=S + R*log(z),
            lnphi=lnphi, mu_res_RT=mu, eta=selected,
            P_Pa=pcalc, root_count=length(roots), converged=true)
end

end