# Density inversion in packing fraction. The analytically differentiated
# pressure slope locates spinodals and separates stable monotonic intervals.

_pressure_tolerance(P) = max(2.0e-10 * P, min(1.0e-6, 1.0e-8 * P))

function _minimize_slope(pre, T, left, right)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = right - ratio * (right - left)
    d = left + ratio * (right - left)
    fc = _p_eta(pre, T, c).slope
    fd = _p_eta(pre, T, d).slope
    for iteration in 1:65
        if right - left <= 4.0e-13 * max(abs(c), abs(d), 1.0e-16)
            break
        end
        if fc <= fd
            right = d
            d = c
            fd = fc
            c = right - ratio * (right - left)
            fc = _p_eta(pre, T, c).slope
        else
            left = c
            c = d
            fc = fd
            d = left + ratio * (right - left)
            fd = _p_eta(pre, T, d).slope
        end
    end
    return fc <= fd ? c : d
end

function _bisect_spinodal(pre, T, left, right, fleft, fright)
    fleft == 0.0 && return left
    fright == 0.0 && return right
    for iteration in 1:100
        middle = left + 0.5 * (right - left)
        fmiddle = _p_eta(pre, T, middle).slope
        if fmiddle == 0.0 ||
           right - left <= 4.0e-13 * max(abs(middle), 1.0e-16)
            return middle
        end
        if signbit(fmiddle) == signbit(fleft)
            left = middle
            fleft = fmiddle
        else
            right = middle
            fright = fmiddle
        end
    end
    return left + 0.5 * (right - left)
end

function _isotherm(T::Float64, x, p::Parameters)
    pre = _prepare(T, x, p)
    segments = NTuple{4,Float64}[]
    if !_finite_preparation(pre)
        return (valid=false, T=T, pre=pre, segments=segments)
    end

    mesh = sort!(unique(vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, -2.0; length=65)),
        collect(range(0.01, ETA_UPPER; length=321)),
    )))
    slopes = [_p_eta(pre, T, eta).slope for eta in mesh]
    if !all(isfinite, slopes)
        return (valid=false, T=T, pre=pre, segments=segments)
    end

    # Refining local minima of dP/deta also finds narrow negative-slope
    # pockets near criticality that can lie between the original mesh points.
    additions = Float64[]
    for i in 2:(length(mesh) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] <= slopes[i + 1]
            eta_minimum = _minimize_slope(pre, T, mesh[i - 1], mesh[i + 1])
            if isfinite(eta_minimum)
                push!(additions, eta_minimum)
            end
        end
    end
    if !isempty(additions)
        mesh = sort!(unique(vcat(mesh, additions)))
        slopes = [_p_eta(pre, T, eta).slope for eta in mesh]
    end
    if !all(isfinite, slopes)
        return (valid=false, T=T, pre=pre, segments=segments)
    end

    turns = Float64[]
    for i in 1:(length(mesh) - 1)
        if slopes[i] == 0.0 && mesh[i] > 0.0
            push!(turns, mesh[i])
        end
        if signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(turns, _bisect_spinodal(
                pre, T, mesh[i], mesh[i + 1], slopes[i], slopes[i + 1],
            ))
        end
    end
    sort!(turns)
    distinct = Float64[]
    for eta in turns
        if 0.0 < eta < ETA_UPPER &&
           (isempty(distinct) ||
            abs(eta - distinct[end]) >
            1.0e-10 * max(abs(eta), abs(distinct[end]), 1.0e-14))
            push!(distinct, eta)
        end
    end

    boundaries = vcat([0.0], distinct, [ETA_UPPER])
    for i in 1:(length(boundaries) - 1)
        left = boundaries[i]
        right = boundaries[i + 1]
        middle = left + 0.5 * (right - left)
        qm = _p_eta(pre, T, middle)
        ql = _p_eta(pre, T, left)
        qr = _p_eta(pre, T, right)
        if _finite_pressure(qm) && _finite_pressure(ql) &&
           _finite_pressure(qr) && qm.slope > 0.0 && qr.P > ql.P
            push!(segments, (left, right, ql.P, qr.P))
        end
    end
    return (valid=!isempty(segments), T=T, pre=pre, segments=segments)
end

function _root_segment(iso, segment, P::Float64)
    left, right, pleft, pright = segment
    tolerance = _pressure_tolerance(P)
    (P < pleft - tolerance || P > pright + tolerance) && return nothing

    qleft = _p_eta(iso.pre, iso.T, left)
    qright = _p_eta(iso.pre, iso.T, right)
    if left > 0.0 && abs(qleft.P - P) <= tolerance
        return qleft
    end
    if abs(qright.P - P) <= tolerance
        return qright
    end

    eta = if left == 0.0
        P * NUMBER_DENSITY_FACTOR * iso.pre.c / (R * iso.T)
    else
        left + 0.5 * (right - left)
    end
    if !(left < eta < right)
        eta = left + 0.5 * (right - left)
    end

    best = nothing
    best_residual = Inf
    for iteration in 1:110
        q = _p_eta(iso.pre, iso.T, eta)
        _finite_pressure(q) || return nothing
        residual = q.P - P
        if abs(residual) < best_residual
            best = q
            best_residual = abs(residual)
        end
        if eta > 0.0 && abs(residual) <= tolerance
            return q
        end

        if residual < 0.0
            left = eta
        else
            right = eta
        end

        next_eta = q.slope > 0.0 ? eta - residual / q.slope : NaN
        if !isfinite(next_eta) || !(left < next_eta < right) ||
           iteration % 6 == 0
            next_eta = left + 0.5 * (right - left)
        end
        if next_eta == eta || next_eta == left || next_eta == right
            break
        end
        eta = next_eta
    end

    if best !== nothing && best.rho > 0.0 && best_residual <= tolerance
        return best
    end
    return nothing
end

function _density_roots(iso, P::Float64)
    roots = NamedTuple[]
    iso.valid || return roots
    slope_scale = R * iso.T / (NUMBER_DENSITY_FACTOR * iso.pre.c)
    for segment in iso.segments
        q = _root_segment(iso, segment, P)
        if q !== nothing && q.rho > 0.0 && q.Z > 0.0 &&
           q.slope >= -1.0e-10 * slope_scale
            if isempty(roots) ||
               abs(q.rho - roots[end].rho) >
               1.0e-9 * max(q.rho, roots[end].rho)
                push!(roots, q)
            end
        end
    end
    sort!(roots; by=q -> q.rho)
    return roots
end

function _select_root(iso, P::Float64, phase::String)
    roots = _density_roots(iso, P)
    isempty(roots) && return nothing
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    scores = [q.a + q.Z - 1.0 - log(q.Z) for q in roots]
    return roots[argmin(scores)]
end

function _state_failure(n::Int, message::String)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        converged=false,
        rho_kg_m3=NaN,
        Sres_PT_J_mol_K=NaN,
        eta=NaN,
        P_calculated_Pa=NaN,
        dP_drho_mol=NaN,
        message=message,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Calculate a homogeneous state. Phase is "stable", "vapor", or "liquid".
The stable selector minimizes Gibbs energy over mechanically stable density
roots at the supplied composition; it does not perform a mixture flash.

Sres_J_mol_K uses the same-density ideal-gas reference represented by the public
reference table. Sres_PT_J_mol_K uses an ideal gas at the same pressure.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
)
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xv = _composition(x, n)
    masses = _molar_masses(molar_mass_g_mol, n)
    selector = _phase(phase)

    iso = _isotherm(T, xv, p)
    q = _select_root(iso, P, selector)
    q === nothing && return _state_failure(
        n, "No converged mechanically stable density root in the packing interval.",
    )

    properties = _properties(T, q.rho, xv, p)
    properties === nothing &&
        return _state_failure(n, "Nonfinite thermodynamic properties.")
    if abs(properties.pressure - P) > 4.0 * _pressure_tolerance(P)
        return _state_failure(n, "Final pressure residual exceeds tolerance.")
    end

    mean_mass = sum(xv .* masses)
    return (
        rho_mol_m3=q.rho,
        Z=properties.Z,
        Ares_J_mol=properties.Ares,
        Hres_J_mol=properties.Hres,
        Sres_J_mol_K=properties.Sres,
        lnphi=properties.lnphi,
        converged=true,
        rho_kg_m3=q.rho * mean_mass,
        Sres_PT_J_mol_K=properties.Sres_PT,
        eta=q.eta,
        P_calculated_Pa=properties.pressure,
        dP_drho_mol=properties.dpdrho,
        message="",
    )
end