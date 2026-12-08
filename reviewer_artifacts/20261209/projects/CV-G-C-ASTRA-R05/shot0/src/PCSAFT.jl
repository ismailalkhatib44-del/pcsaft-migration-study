module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = Float64(pi) / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

include("helmholtz.jl")
include("solvers.jl")

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _positive_scalar(v, name)
    z = Float64(v)
    (isfinite(z) && z > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive_scalar(T, "temperature in K")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters in angstrom")
    ee = _vector(epsilon, "epsilon/k in K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z > 0.0, ee) ||
        throw(ArgumentError("epsilon/k must be positive"))
    (kij isa AbstractMatrix && size(kij) == (n, n)) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return t, xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    w = _vector(mass, "molar masses in g/mol")
    length(w) == n || throw(DimensionMismatch("incorrect molar mass vector length"))
    all(z -> z > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    return w
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Density may be zero.
Negative pressure or negative compressibility slope can be mathematical EOS
results; `mechanically_stable` identifies the slope separately.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    t, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    q = _prepare(t, xx, p)
    eta = rho * NUMBER_DENSITY_FACTOR * q.c3
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    v = _properties(q, t, eta, p)
    ok = all(isfinite, (v.P, v.Z, v.a, v.dp))
    return (
        P_Pa=v.P,
        Z=v.Z,
        Ares_J_mol=R * t * v.a,
        rho_mol_m3=rho,
        eta=eta,
        dP_drho_molar=v.dp * NUMBER_DENSITY_FACTOR * q.c3,
        mechanically_stable=v.dp > 0.0,
        converged=ok,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Solve the homogeneous EOS. Vapor/liquid select the lowest/highest mechanically
stable density. Stable selects the lowest molar Gibbs energy among density
roots at this fixed composition.

`Sres_J_mol_K` uses the supplied public reference's same-temperature,
same-density ideal-gas reference. `Sres_TP_J_mol_K` supplies the Appendix A
same-temperature, same-pressure convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    t, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive_scalar(P_Pa, "pressure in Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    branch = lowercase(string(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    q = _prepare(t, xx, p)
    roots = _density_roots(t, pressure, q, p)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root was resolved"))
    e = if branch == "vapor"
        first(roots)
    elseif branch == "liquid"
        last(roots)
    else
        values = [_g_target(t, pressure, q, z, p) for z in roots]
        roots[argmin(values)]
    end
    v = _properties(q, t, e, p)
    rho = v.rho
    v.Z > 0.0 || throw(ErrorException("density root has nonpositive Z"))
    qt = _prepare(D2(t, 1.0, 0.0), xx, p)
    at = _helmholtz(qt, rho * NUMBER_DENSITY_FACTOR * qt.c3, p)
    dadt = at.d
    mu = _chemical(t, rho, xx, p, q, v)
    logz = log1p(v.zres)
    lnphi = mu .- logz
    ar = R * t * v.a
    ur = -R * t^2 * dadt
    hr = ur + R * t * v.zres
    sv = R * (-t * dadt - v.a)
    sp = sv + R * logz
    gr = R * t * (v.a + v.zres - logz)
    closure = abs(v.P - pressure)
    ok = all(isfinite, (rho, v.Z, ar, hr, sv, sp, gr)) &&
         all(isfinite, lnphi) &&
         closure <= max(1.0e-5, 2.0e-8 * pressure)
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
        Z=v.Z,
        P_Pa=v.P,
        Ares_J_mol=ar,
        Ures_J_mol=ur,
        Hres_J_mol=hr,
        Sres_J_mol_K=sv,
        Sres_TV_J_mol_K=sv,
        Sres_TP_J_mol_K=sp,
        Gres_J_mol=gr,
        lnphi=lnphi,
        eta=e,
        phase=branch,
        density_root_count=length(roots),
        mechanically_stable=v.dp > 0.0,
        pressure_residual_Pa=v.P - pressure,
        converged=ok,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary liquid-vapor coexistence with prescribed liquid composition.
Pure endpoints are supported. A failed or unresolved calculation returns
`converged=false` and NaN result fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    t, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        pp = _pure_parameters(p, i)
        sat = _pure_saturation(t, pp)
        sat === nothing && return _bubble_failure(
            "no distinct pure-fluid saturation phases were resolved")
        return (
            P_Pa=sat.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhol,
            rho_vapor_mol_m3=sat.rhov,
            converged=true,
            fugacity_residual=sat.error,
        )
    end

    # Continue from an actual pure-fluid coexistence solution when available.
    for endpoint in sortperm(x; rev=true)
        sat = _pure_saturation(t, _pure_parameters(p, endpoint))
        sat === nothing && continue
        xp = zeros(2)
        xp[endpoint] = 1.0
        previous = (rhol=sat.rhol, rhov=sat.rhov, y=copy(xp))
        progress = 0.0
        increment = 0.08
        attempts = 0
        while progress < 1.0 && attempts < 100
            attempts += 1
            nextprogress = min(1.0, progress + increment)
            xn = (1.0 - nextprogress) .* xp .+ nextprogress .* x
            seed = _predict_bubble(t, xn, p, previous)
            sol = seed === nothing ? nothing : _bubble_newton(t, xn, p, seed)
            if sol === nothing
                increment *= 0.5
                increment < 1.0e-5 && break
            else
                previous = sol
                progress = nextprogress
                if progress == 1.0
                    return _bubble_result(sol)
                end
                increment = min(0.2, increment * 1.5)
            end
        end
    end

    # Independent starts also cover mixtures without a convenient pure endpoint.
    q = _prepare(t, x, p)
    spins = _spinodals(t, q, p)
    pscale = R * t / (NUMBER_DENSITY_FACTOR * q.c3)
    for fraction in (1.0e-8, 1.0e-6, 1.0e-4, 0.002, 0.01,
                     0.05, 0.15, 0.5, 1.0, 3.0)
        pressure = pscale * fraction
        roots = _density_roots(t, pressure, q, p; spins=spins)
        isempty(roots) && continue
        el = last(roots)
        el < 0.04 && continue
        liquid = _properties(q, t, el, p)
        mul = _chemical(t, liquid.rho, x, p, q, liquid)
        logs = log.(x) .+ mul
        lsum = _logsum2(logs[1], logs[2])
        y = exp.(logs .- lsum)
        qv = _prepare(t, y, p)
        logrhov = min(log(liquid.rho) + lsum,
                      log(liquid.rho / 2.0),
                      log(0.12 / (NUMBER_DENSITY_FACTOR * qv.c3)))
        for shift in (0.0, -1.5, 1.0)
            seed = [log(liquid.rho),
                    min(logrhov + shift, log(liquid.rho / 1.1)),
                    logs[1] - logs[2]]
            sol = _bubble_newton(t, x, p, seed)
            sol === nothing || return _bubble_result(sol)
        end
    end
    return _bubble_failure("no distinct mechanically stable bubble solution was resolved")
end

end