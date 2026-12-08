module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-12)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    z = Float64(v)
    isfinite(z) && z > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return w
end

function _inputs(x, m, sigma, epsilon, kij; masses=nothing)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0 && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t > 0, ee) ||
        throw(ArgumentError("energy parameters must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            a = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = a
            kk[j, i] = a
        end
    end
    mw = if masses === nothing
        Float64[]
    else
        v = _vector(masses, "molar_mass_g_mol")
        length(v) == n ||
            throw(ArgumentError("molar-mass vector has the wrong length"))
        all(t -> t > 0, v) ||
            throw(ArgumentError("molar masses must be positive"))
        v
    end
    return xx, Model(mm, ss, ee, kk), mw
end

function _state_failure(n, p, message)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        P_Pa=p,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        eta=NaN,
        converged=false,
        message=message,
    )
end

function _pressure_failure(message)
    return (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
        converged=false, message=message,
    )
end

function _bubble_failure(n, message)
    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end

include("thermodynamics.jl")
include("solvers.jl")

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at fixed molar density.
Zero density is allowed. Negative calculated pressures are retained as
mathematical EOS values; this function does not select a phase.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, model, _ = _inputs(x, m, sigma_A, epsilon_K, kij)
    ctx = _context(T, xx, model)
    _valid_context(ctx) ||
        return _pressure_failure("Nonfinite or numerically degenerate parameters")
    eta = rho * NA * 1e-30 * ctx.c[4]
    isfinite(eta) && 0 <= eta <= ETA_MAX ||
        return _pressure_failure("Density exceeds the supported packing domain")
    v = _core(ctx, eta)
    p = rho * R * T * v.Z
    a = R * T * v.a
    all(isfinite, (p, a, v.Z)) ||
        return _pressure_failure("Nonfinite EOS evaluation")
    return (
        P_Pa=p,
        Z=v.Z,
        Ares_J_mol=a,
        converged=true,
        message="converged",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. `phase` is
"vapor", "liquid", or "stable". Stable selects the minimum Gibbs-energy
homogeneous root at the specified composition.

`Sres_J_mol_K` uses the fixed-temperature, fixed-density ideal-gas
reference exhibited by the public material. `Sres_TP_J_mol_K` supplies
the fixed-temperature, fixed-pressure ideal-gas reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    p = _positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("vapor", "liquid", "stable") ||
        throw(ArgumentError("phase must be vapor, liquid, or stable"))
    xx, model, mw = _inputs(
        x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol,
    )
    n = length(xx)
    ctx = _context(T, xx, model)
    _valid_context(ctx) ||
        return _state_failure(n, p, "Nonfinite or numerically degenerate parameters")
    branches = _branches(ctx)
    roots = _density_roots(ctx, p, branches)
    isempty(roots) &&
        return _state_failure(n, p, "No converged mechanically stable density root")

    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gs = [_gibbs(ctx, e) for e in roots]
        roots[argmin(gs)]
    end

    out = _state_properties(ctx, eta, mw)
    values = (
        out.rho_mol_m3, out.rho_kg_m3, out.P_Pa, out.Z,
        out.Ares_J_mol, out.Hres_J_mol, out.Sres_J_mol_K,
        out.Sres_TP_J_mol_K,
    )
    all(isfinite, values) && all(isfinite, out.lnphi) ||
        return _state_failure(n, p, "Nonfinite thermodynamic derivatives")
    abs(out.P_Pa - p) <= max(1e-4, 1e-8 * p) ||
        return _state_failure(n, p, "Density root did not satisfy pressure tolerance")
    return merge(out, (converged=true, message="converged"))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary vapor-liquid bubble point. A pure-component
input or an exact pure-composition endpoint is treated as saturation.
Failure to locate distinct coexisting phases returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    xx, model, _ = _inputs(
        x_liquid, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol,
    )
    ctx = _context(T, xx, model)
    _valid_context(ctx) ||
        return _bubble_failure(length(xx), "Nonfinite or numerically degenerate parameters")
    out = _solve_bubble(T, xx, model)
    out === nothing &&
        return _bubble_failure(
            length(xx),
            "No distinct vapor-liquid bubble point converged in the supported domain",
        )
    return out
end

end