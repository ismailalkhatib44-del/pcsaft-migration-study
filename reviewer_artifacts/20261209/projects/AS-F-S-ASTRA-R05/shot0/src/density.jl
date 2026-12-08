_signchange(a, b) = signbit(a) != signbit(b)

function _bisect(f, lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    _signchange(flo, fhi) || error("internal root bracket does not change sign")
    for iteration in 1:100
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || error("nonfinite value in scalar root solve")
        if fm == 0.0 ||
           hi - lo <= 8.0 * eps(Float64) * max(abs(lo), abs(hi), 1.0e-12)
            return mid
        end
        if _signchange(flo, fm)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return lo + (hi - lo) / 2.0
end

function _extremum(f, lo, hi, orientation)
    ratio = 0.6180339887498949
    c = hi - ratio * (hi - lo)
    d = lo + ratio * (hi - lo)
    fc = orientation * f(c)
    fd = orientation * f(d)
    for iteration in 1:65
        if fc < fd
            hi = d
            d = c
            fd = fc
            c = hi - ratio * (hi - lo)
            fc = orientation * f(c)
        else
            lo = c
            c = d
            fc = fd
            d = lo + ratio * (hi - lo)
            fd = orientation * f(d)
        end
    end
    return fc < fd ? c : d
end

# Segment an isotherm at its mechanical spinodals. Logarithmic points resolve
# dilute extrema; a uniform mesh resolves dense extrema. Local extremum
# minimization also detects narrow negative-slope intervals near criticality.
function _spinodals(T, ctx)
    nodes = vcat(
        [0.0],
        collect(range(ETA_SEARCH_MAX / 512.0, stop=ETA_SEARCH_MAX, length=512)),
        [10.0^v for v in range(-14.0, stop=log10(ETA_SEARCH_MAX), length=121)],
    )
    sort!(nodes)
    unique!(nodes)
    derivative(eta) = _at_eta(eta, T, ctx).dp
    values = [derivative(eta) for eta in nodes]
    all(isfinite, values) || error("nonfinite isotherm derivative")
    added = Float64[]

    for i in 2:(length(nodes) - 1)
        fl, fm, fr = values[i - 1], values[i], values[i + 1]
        if fl > 0.0 && fm > 0.0 && fr > 0.0 && fm < fl && fm < fr
            location = _extremum(derivative, nodes[i - 1], nodes[i + 1], 1.0)
            derivative(location) < 0.0 && push!(added, location)
        elseif fl < 0.0 && fm < 0.0 && fr < 0.0 && fm > fl && fm > fr
            location = _extremum(derivative, nodes[i - 1], nodes[i + 1], -1.0)
            derivative(location) > 0.0 && push!(added, location)
        end
    end

    if !isempty(added)
        append!(nodes, added)
        sort!(nodes)
        unique!(nodes)
        values = [derivative(eta) for eta in nodes]
    end

    spins = Float64[]
    for i in 1:(length(nodes) - 1)
        a, b = nodes[i], nodes[i + 1]
        fa, fb = values[i], values[i + 1]
        fa == 0.0 && a > 0.0 && push!(spins, a)
        if _signchange(fa, fb) && fa != 0.0 && fb != 0.0
            push!(spins, _bisect(derivative, a, b, fa, fb))
        end
    end
    values[end] == 0.0 && push!(spins, nodes[end])
    sort!(spins)
    unique!(spins)
    return spins
end

function _pressure_root(T, P, ctx, lo, hi, flo, fhi)
    flo == 0.0 && return _at_eta(lo, T, ctx)
    fhi == 0.0 && return _at_eta(hi, T, ctx)
    eta = lo == 0.0 ? P * ctx.pack / (R * T) : (lo + hi) / 2.0
    if !(lo < eta < hi)
        eta = (lo + hi) / 2.0
    end

    for iteration in 1:110
        e = _at_eta(eta, T, ctx)
        f = e.p - P
        abs(f) <= 5.0e-11 * P && return e
        if _signchange(flo, f)
            hi = eta
            fhi = f
        else
            lo = eta
            flo = f
        end
        if hi - lo <= 8.0 * eps(Float64) * max(abs(lo), abs(hi), 1.0e-12)
            candidates = (
                _at_eta(lo, T, ctx),
                _at_eta((lo + hi) / 2.0, T, ctx),
                _at_eta(hi, T, ctx),
            )
            errors = [abs(c.p - P) for c in candidates]
            return candidates[argmin(errors)]
        end
        candidate = eta - f * ctx.pack / e.dp
        if !isfinite(candidate) || !(lo < candidate < hi) || candidate == eta
            candidate = (lo + hi) / 2.0
        end
        eta = candidate
    end
    return _at_eta((lo + hi) / 2.0, T, ctx)
end

function _density_roots(T, P, ctx; spins=nothing)
    stationary = spins === nothing ? _spinodals(T, ctx) : spins
    bounds = vcat([0.0], stationary, [ETA_SEARCH_MAX])
    roots = NamedTuple[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        flo = _at_eta(lo, T, ctx).p - P
        fhi = _at_eta(hi, T, ctx).p - P
        if flo == 0.0 || fhi == 0.0 || _signchange(flo, fhi)
            e = _pressure_root(T, P, ctx, lo, hi, flo, fhi)
            # An absolute pressure tolerance is needed when dense-liquid
            # repulsive and attractive pressures nearly cancel.
            if e.rho > 0.0 && e.dp > 0.0 &&
               all(isfinite, (e.rho, e.a, e.z, e.p, e.dp)) &&
               abs(e.p - P) <= max(2.0e-5, 2.0e-8 * P)
                if isempty(roots) ||
                   abs(e.rho - roots[end].rho) >
                   1.0e-10 * max(e.rho, roots[end].rho)
                    push!(roots, e)
                end
            end
        end
    end
    sort!(roots; by=e -> e.rho)
    return roots
end

function _root_gibbs(e, T, P)
    z = P / (e.rho * R * T)
    return e.a + z - 1.0 - log(z)
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        converged=false,
        message=message,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous EOS for phase "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable minimizes molar Gibbs energy among roots at the specified composition.

Sres_J_mol_K uses the supplied public table's ideal-gas reference at the same
temperature and density. Sres_TP_J_mol_K additionally provides the Appendix A
reference at the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    requested = lowercase(String(phase))
    requested in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ctx = _check_context(_context(T, xx, p))
    roots = _density_roots(T, P, ctx)
    isempty(roots) &&
        return _failed_state(n, "no mechanically stable density root was resolved")

    index = if requested == "vapor"
        1
    elseif requested == "liquid"
        length(roots)
    else
        argmin([_root_gibbs(e, T, P) for e in roots])
    end
    selected = roots[index]
    rho = selected.rho
    # Use the defining pressure-density ratio. The density solve checks its
    # agreement with the derivative-based EOS value separately.
    z = P / (rho * R * T)
    a = selected.a
    at = _ares(rho, _context(Jet(T, 1.0, 0.0), xx, p)).d
    ax = _composition_derivatives(rho, T, xx, p)
    meanax = sum(xx .* ax)
    lnphi = [a + z - 1.0 + ax[i] - meanax - log(z) for i in 1:n]

    ares = R * T * a
    hres = R * T * (-T * at + z - 1.0)
    sres = R * (-a - T * at)
    sres_tp = sres + R * log(z)
    gres_tp = R * T * (a + z - 1.0 - log(z))
    ok = all(isfinite, (rho, z, ares, hres, sres, sres_tp, gres_tp)) &&
         all(isfinite, lnphi)
    ok || return _failed_state(n, "nonfinite thermodynamic derivatives")

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * sum(xx .* masses) / 1000.0,
        Z=z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        Sres_TP_J_mol_K=sres_tp,
        Gres_TP_J_mol=gres_tp,
        lnphi=lnphi,
        converged=true,
        P_Pa=P,
        packing_fraction=selected.eta,
        pressure_residual_Pa=selected.p - P,
        dP_drho_J_mol=selected.dp,
        rho_roots_mol_m3=[e.rho for e in roots],
        selected_root=index,
        phase_requested=requested,
        message="homogeneous density root converged",
    )
end