module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-12)
const COMPLEX_STEP = 1.0e-20

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(value, label)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    v = Float64.(collect(value))
    isempty(v) && throw(ArgumentError("$label must not be empty"))
    all(isfinite, v) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return v
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    (isfinite(v) && v > 0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    (length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("Component parameter vectors must have equal lengths"))
    all(v -> v > 0, mm) || throw(ArgumentError("All m values must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("All diameters must be positive"))
    all(v -> v > 0, ee) || throw(ArgumentError("All epsilon_K values must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have one row and column per component"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = kk[i, j] / 2 + kk[j, i] / 2
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return Model(mm, ss, ee, kk)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n ||
        throw(ArgumentError("Composition and parameter dimensions differ"))
    all(v -> v >= 0, xx) ||
        throw(ArgumentError("Mole fractions must be nonnegative"))
    s = sum(xx)
    (s > 0 && abs(s - 1) <= 1.0e-10) ||
        throw(ArgumentError("Mole fractions must sum to one"))
    return xx ./ s
end

function _masses(mw, n)
    masses = _vector(mw, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("Molar mass and parameter dimensions differ"))
    all(v -> v > 0, masses) ||
        throw(ArgumentError("Molar masses must be positive"))
    return masses
end

function _density(value, T, x, model)
    value isa Real || throw(ArgumentError("Density must be real"))
    rho = Float64(value)
    (isfinite(rho) && rho >= 0) ||
        throw(ArgumentError("Molar density must be finite and nonnegative"))
    eta = rho / _rho_scale(T, x, model)
    eta <= ETA_MAX ||
        throw(DomainError(eta, "Packing fraction exceeds the close-packing bound"))
    return rho
end

include("core.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous non-associating PC-SAFT at specified molar density.
Temperature is K, density mol/m³, diameters Å, and epsilon/k is K.
Returns pressure in Pa, full compressibility factor Z, and residual molar
Helmholtz energy in J/mol. Zero density returns the ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "Temperature")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    rho = _density(rho_mol_m3, T, xx, model)
    q = _eos(T, rho, xx, model)
    _finite_eos(q)
    return (P_Pa=q.P, Z=q.Z, Ares_J_mol=R * T * q.a,
            rho_mol_m3=rho, eta=q.eta, converged=true)
end

function _state_values(T, rho, x, model, masses)
    q, mu = _chemical(T, rho, x, model)
    _finite_eos(q)
    q.Z > 0 || throw(DomainError(q.Z, "Fugacity requires positive pressure and Z"))
    h = COMPLEX_STEP * T
    aT = imag(_eos(complex(T, h), rho, x, model).a) / h
    ares = R * T * q.a
    hres = R * T * (-T * aT + q.Z - 1)
    # The frozen public table uses the equal-temperature, equal-density
    # ideal-gas reference for entropy. The equal-pressure value is also returned.
    sres = -R * (q.a + T * aT)
    lnphi = mu .- log(q.Z)
    all(isfinite, (ares, hres, sres)) ||
        error("Nonfinite caloric result")
    all(isfinite, lnphi) || error("Nonfinite fugacity result")
    return (P_Pa=q.P, T_K=T, rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(x .* masses) * 1.0e-3,
            Z=q.Z, eta=q.eta,
            Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres,
            Sres_PT_J_mol_K=sres + R * log(q.Z),
            Gres_J_mol=R * T * (q.a + q.Z - 1 - log(q.Z)),
            lnphi=lnphi, mu_res_over_RT=mu, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the smallest/largest mechanically stable density root;
stable minimizes molar Gibbs energy among roots at the supplied composition.

`Sres_J_mol_K` uses an ideal gas at the same T and molar density, matching
the supplied public table. `Sres_PT_J_mol_K` uses the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "Temperature")
    P = _positive(P_Pa, "Pressure")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    masses = _masses(molar_mass_g_mol, length(model.m))
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = _density_roots(T, P, xx, model)
    isempty(roots) && error("No mechanically stable density root was found")
    rho = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = map(roots) do r
            q = _eos(T, r, xx, model)
            q.a + q.Z - 1 - log(q.Z)
        end
        roots[argmin(gibbs)]
    end
    out = _state_values(T, rho, xx, model, masses)
    residual = abs(out.P_Pa - P) / P
    abs(out.P_Pa - P) <= max(1.0e-6, 2.0e-8 * P) ||
        error("Density solver did not satisfy the pressure equation")
    return merge(out, (target_P_Pa=P, pressure_residual=residual,
                       root_count=length(roots), requested_phase=ph))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence at prescribed liquid
composition. No pressure or vapor-composition guess is required.
Pure endpoints are treated as pure-fluid saturation calculations.
Unsuccessful searches return `converged=false` and a diagnostic message.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "Temperature")
    model = _model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    if any(iszero, x)
        i = x[1] > 0 ? 1 : 2
        pure = Model([model.m[i]], [model.sigma[i]],
                     [model.epsilon[i]], zeros(1, 1))
        result = _coexistence(T, [1.0], pure)
        if result !== nothing
            return merge(result, (y_vapor=copy(x), x_liquid=copy(x)))
        end
    else
        result = _coexistence(T, x, model)
        result !== nothing && return merge(result, (x_liquid=copy(x),))
    end
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            x_liquid=copy(x), converged=false,
            message="No distinct, mechanically stable vapor-liquid solution found")
end

end