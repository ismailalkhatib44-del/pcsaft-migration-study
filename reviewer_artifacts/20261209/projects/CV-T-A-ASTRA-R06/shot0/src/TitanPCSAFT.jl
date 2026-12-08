module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10
const COMPLEX_STEP = 1.0e-25

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    result = Float64(value)
    isfinite(result) && result > 0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return result
end

function positive_vector(values, n, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(values) == n ||
        throw(ArgumentError("$name must have $n entries"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(values))
    all(v -> isfinite(v) && v > 0, result) ||
        throw(ArgumentError("$name entries must be finite and strictly positive"))
    return result
end

function prepare(x, m, sigma, epsilon, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("this interface supports one or two components"))
    all(v -> v isa Real, x) ||
        throw(ArgumentError("x must contain real numbers"))
    xf = Float64.(collect(x))
    all(v -> isfinite(v) && v >= 0, xf) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xf)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xf ./= total

    mf = positive_vector(m, n, "m")
    sf = positive_vector(sigma, n, "sigma_A")
    ef = positive_vector(epsilon, n, "epsilon_K")
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kf = Matrix{Float64}(kij)
    all(isfinite, kf) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kf[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kf[i, i] = 0.0
        for j in (i + 1):n
            abs(kf[i, j] - kf[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kf[i, j] + kf[j, i]) / 2
            kf[i, j] = value
            kf[j, i] = value
        end
    end
    return xf, Parameters(mf, sf, ef, kf)
end

include("eos.jl")
include("density.jl")
include("equilibrium.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density.

Temperature is in K, density in mol/m³, sigma in angstrom, and epsilon/k in K.
Returns pressure in Pa, total compressibility factor Z, and residual molar
Helmholtz energy in J/mol. Zero density returns the ideal-gas limit.
A negative calculated pressure is permitted for a specified homogeneous density.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xf, p = prepare(x, m, sigma_A, epsilon_K, kij)
    result = at_density(T, rho, xf, p)
    all(isfinite, (result.P, result.Z, result.a)) ||
        throw(ConvergenceError("nonfinite PC-SAFT pressure evaluation"))
    return (
        P_Pa = result.P,
        Z = result.Z,
        Ares_J_mol = R * T * result.a,
        rho_mol_m3 = rho,
        eta = result.eta,
        converged = true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous PC-SAFT state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the smallest homogeneous molar Gibbs energy at the supplied
composition; it does not perform a mixture flash or compositional stability test.

`Sres_J_mol_K` uses the same-T, same-density ideal-gas reference, matching the
supplied public table. `Sres_PT_J_mol_K` uses the same-T, same-P reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "T_K")
    P = positive_scalar(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    xf, p = prepare(x, m, sigma_A, epsilon_K, kij)
    masses = positive_vector(molar_mass_g_mol, length(xf), "molar_mass_g_mol")
    iso = make_isotherm(T, xf, p)
    roots = density_roots(iso, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root in the packing domain"))

    rho = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = map(roots) do density
            q = at_eta(iso, density * iso.c)
            q.a + q.Z - 1.0 - log(q.Z)
        end
        roots[argmin(gibbs)]
    end

    q = chemical_state(T, rho, xf, p)
    q.Z > 0 || throw(ConvergenceError("selected state has nonpositive Z"))
    pressure_error = abs(q.P - P)
    pressure_error <= max(1.0e-5, 1.0e-8 * P) ||
        throw(ConvergenceError("density solve did not satisfy the pressure tolerance"))

    # Differentiate reduced Helmholtz energy at fixed molar density and x.
    # The supplied kij is held constant throughout the temperature derivative.
    aT = imag(at_density(complex(T, COMPLEX_STEP), rho, xf, p).a) / COMPLEX_STEP
    lnphi = q.mu .- log(q.Z)
    Ares = R * T * q.a
    Hres = R * T * (-T * aT + q.Z - 1.0)
    Sres = R * (-T * aT - q.a)
    Sres_PT = Sres + R * log(q.Z)
    Gres = R * T * (q.a + q.Z - 1.0 - log(q.Z))
    all(isfinite, (Ares, Hres, Sres, Sres_PT, Gres)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic property"))

    return (
        T_K = T,
        P_Pa = q.P,
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * sum(xf .* masses) / 1000.0,
        Z = q.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        Sres_PT_J_mol_K = Sres_PT,
        Gres_J_mol = Gres,
        lnphi = lnphi,
        mu_res_over_RT = q.mu,
        eta = q.eta,
        pressure_residual = (q.P - P) / P,
        density_root_count = length(roots),
        converged = true,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point by simultaneous pressure and chemical
potential equality. Returns pressure, normalized vapor composition, both molar
densities, and convergence diagnostics. Pure-component limits are supported.
Throws ConvergenceError if distinct mechanically stable phases cannot be found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "T_K")
    xf, p = prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    positive_vector(molar_mass_g_mol, length(xf), "molar_mass_g_mol")

    # Removing absent components also handles exactly pure binary endpoints.
    active = findall(v -> v > 0, xf)
    xa = xf[active]
    pa = Parameters(p.m[active], p.sigma[active], p.epsilon[active],
                    p.kij[active, active])
    result = solve_bubble(T, xa, pa)
    y = zeros(length(xf))
    y[active] .= result.y
    y ./= sum(y)
    P = (result.liquid.P + result.vapor.P) / 2
    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = result.liquid.rho,
        rho_vapor_mol_m3 = result.vapor.rho,
        pressure_residual_liquid = (result.liquid.P - P) / P,
        pressure_residual_vapor = (result.vapor.P - P) / P,
        fugacity_log_residual = result.f[2:end],
        iterations = result.iterations,
        converged = true,
    )
end

end