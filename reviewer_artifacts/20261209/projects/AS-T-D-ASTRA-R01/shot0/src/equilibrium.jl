# Isothermal coexistence. Pressure is parameterized by log(P), and binary
# vapor composition by log(y1/y2). No critical-property database is required.

function _pure_parameters(p::Parameters, i::Int)
    return Parameters(
        [p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(Float64, 1, 1),
    )
end

function _saturation_evaluation(iso, P::Float64)
    length(iso.segments) >= 2 || return nothing
    vapor = _root_segment(iso, iso.segments[1], P)
    liquid = _root_segment(iso, iso.segments[end], P)
    (vapor === nothing || liquid === nothing) && return nothing
    (vapor.Z > 0.0 && liquid.Z > 0.0) || return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-8) || return nothing
    gv = vapor.a + vapor.Z - 1.0 - log(vapor.Z)
    gl = liquid.a + liquid.Z - 1.0 - log(liquid.Z)
    residual = gl - gv
    isfinite(residual) || return nothing
    return (P=P, f=residual, liquid=liquid, vapor=vapor)
end

function _saturation(T::Float64, p::Parameters)
    iso = _isotherm(T, [1.0], p)
    (!iso.valid || length(iso.segments) < 2) && return nothing
    low_boundary = max(0.0, iso.segments[end][3])
    high_boundary = iso.segments[1][4]
    if !(isfinite(low_boundary) && isfinite(high_boundary) &&
         high_boundary > low_boundary && high_boundary > 0.0)
        return nothing
    end

    width = high_boundary - low_boundary
    high = high_boundary - 1.0e-7 * width
    low = low_boundary > 0.0 ?
        low_boundary + 1.0e-7 * width : high * 1.0e-12
    (0.0 < low < high) || return nothing

    previous = nothing
    bracket = nothing
    for u in range(log(high), log(low); length=80)
        current = _saturation_evaluation(iso, exp(u))
        current === nothing && continue
        abs(current.f) <= 2.0e-9 && return current
        if previous !== nothing && signbit(current.f) != signbit(previous.f)
            if current.P < previous.P
                bracket = (current, previous)
            else
                bracket = (previous, current)
            end
            break
        end
        previous = current
    end
    bracket === nothing && return nothing

    lower, upper = bracket
    ul = log(lower.P)
    ur = log(upper.P)
    fl = lower.f
    best = abs(lower.f) <= abs(upper.f) ? lower : upper
    for iteration in 1:90
        um = ul + 0.5 * (ur - ul)
        current = _saturation_evaluation(iso, exp(um))
        current === nothing && return nothing
        abs(current.f) < abs(best.f) && (best = current)
        abs(current.f) <= 2.0e-9 && return current
        if signbit(current.f) == signbit(fl)
            ul = um
            fl = current.f
        else
            ur = um
        end
        ur - ul <= 2.0e-12 && break
    end
    return abs(best.f) <= FUGACITY_TOL ? best : nothing
end

function _logsumexp(a::Float64, b::Float64)
    highest = max(a, b)
    return highest + log(exp(a - highest) + exp(b - highest))
end

function _vapor_composition(v::Float64)
    if v >= 0.0
        t = exp(-v)
        denominator = 1.0 + t
        return [1.0 / denominator, t / denominator]
    else
        t = exp(v)
        denominator = 1.0 + t
        return [t / denominator, 1.0 / denominator]
    end
end

function _bubble_evaluation(
    u::Float64, v::Float64, T::Float64, x, p::Parameters, liquid_iso;
    vapor_iso=nothing,
)
    (isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 740.0) ||
        return nothing
    P = exp(u)
    y = _vapor_composition(v)
    all(z -> isfinite(z) && z > 0.0, y) || return nothing

    vi = vapor_iso === nothing ? _isotherm(T, y, p) : vapor_iso
    liquid = _select_root(liquid_iso, P, "liquid")
    vapor = _select_root(vi, P, "vapor")
    (liquid === nothing || vapor === nothing) && return nothing

    # Compare packing fractions, not molar densities across different
    # compositions: a large molecule can have a small liquid molar density.
    separation = liquid.eta - vapor.eta
    separation > 1.0e-8 * max(liquid.eta, vapor.eta, 0.01) ||
        return nothing

    lp = _properties(T, liquid.rho, x, p)
    vp = _properties(T, vapor.rho, y, p)
    (lp === nothing || vp === nothing) && return nothing
    if abs(lp.pressure - P) > 4.0 * _pressure_tolerance(P) ||
       abs(vp.pressure - P) > 4.0 * _pressure_tolerance(P)
        return nothing
    end

    logy = (log(y[1]), log(y[2]))
    r1 = log(x[1]) + lp.lnphi[1] - logy[1] - vp.lnphi[1]
    r2 = log(x[2]) + lp.lnphi[2] - logy[2] - vp.lnphi[2]
    all(isfinite, (r1, r2)) || return nothing
    return (
        P=P, y=y, liquid=liquid, vapor=vapor,
        r=(r1, r2), norm=max(abs(r1), abs(r2)),
        logy=logy, vapor_iso=vi,
    )
end

function _difference_column(plus, minus, base, h::Float64)
    if plus !== nothing && minus !== nothing
        return (
            (plus.r[1] - minus.r[1]) / (2.0 * h),
            (plus.r[2] - minus.r[2]) / (2.0 * h),
        )
    elseif plus !== nothing
        return (
            (plus.r[1] - base.r[1]) / h,
            (plus.r[2] - base.r[2]) / h,
        )
    elseif minus !== nothing
        return (
            (base.r[1] - minus.r[1]) / h,
            (base.r[2] - minus.r[2]) / h,
        )
    end
    return nothing
end

function _bubble_line_search(
    u, v, du, dv, current, T, x, p, liquid_iso,
)
    all(isfinite, (du, dv)) || return nothing
    scale = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
    du /= scale
    dv /= scale
    lambda = 1.0
    for iteration in 1:15
        un = u + lambda * du
        vn = v + lambda * dv
        vi = dv == 0.0 ? current.vapor_iso : nothing
        candidate = _bubble_evaluation(
            un, vn, T, x, p, liquid_iso; vapor_iso=vi,
        )
        if candidate !== nothing &&
           (candidate.norm < current.norm * (1.0 - 1.0e-4 * lambda) ||
            candidate.norm <= FUGACITY_TOL)
            return (u=un, v=vn, evaluation=candidate)
        end
        lambda *= 0.5
    end
    return nothing
end

function _newton_bubble(u, v, T, x, p, liquid_iso)
    current = _bubble_evaluation(u, v, T, x, p, liquid_iso)
    current === nothing && return nothing

    h = 2.0e-4
    for iteration in 1:65
        current.norm <= FUGACITY_TOL && return current
        vi = current.vapor_iso
        plus_p = _bubble_evaluation(
            u + h, v, T, x, p, liquid_iso; vapor_iso=vi,
        )
        minus_p = _bubble_evaluation(
            u - h, v, T, x, p, liquid_iso; vapor_iso=vi,
        )
        plus_y = _bubble_evaluation(u, v + h, T, x, p, liquid_iso)
        minus_y = _bubble_evaluation(u, v - h, T, x, p, liquid_iso)
        cp = _difference_column(plus_p, minus_p, current, h)
        cy = _difference_column(plus_y, minus_y, current, h)

        accepted = nothing
        if cp !== nothing && cy !== nothing
            j11, j21 = cp
            j12, j22 = cy
            determinant = j11 * j22 - j12 * j21
            jacobian_scale = max(abs(j11), abs(j12), abs(j21), abs(j22), 1.0)
            if isfinite(determinant) &&
               abs(determinant) > 1.0e-13 * jacobian_scale^2
                r1, r2 = current.r
                du = (-r1 * j22 + r2 * j12) / determinant
                dv = (-j11 * r2 + j21 * r1) / determinant
                accepted = _bubble_line_search(
                    u, v, du, dv, current, T, x, p, liquid_iso,
                )
            end
        end

        # Successive substitution supplies a fallback direction when the
        # numerical equilibrium Jacobian is singular or its Newton step fails.
        if accepted === nothing
            r1, r2 = current.r
            du = _logsumexp(current.logy[1] + r1, current.logy[2] + r2)
            dv = r1 - r2
            accepted = _bubble_line_search(
                u, v, du, dv, current, T, x, p, liquid_iso,
            )
        end
        accepted === nothing && return nothing
        u = accepted.u
        v = accepted.v
        current = accepted.evaluation
    end
    return current.norm <= FUGACITY_TOL ? current : nothing
end

function _bubble_failure(message::String)
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        log_fugacity_residual=NaN,
        message=message,
    )
end

function _bubble_result(q)
    return (
        P_Pa=q.P,
        y_vapor=copy(q.y),
        rho_liquid_mol_m3=q.liquid.rho,
        rho_vapor_mol_m3=q.vapor.rho,
        converged=true,
        log_fugacity_residual=q.norm,
        message="",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence at the given liquid composition.
Returns pressure, vapor composition, both molar densities, and converged.
Exact composition endpoints are treated as pure-component saturation problems.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
    T = _positive_scalar(T_K, "T_K")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    x = _composition(x_liquid, 2)
    _molar_masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        active = x[1] == 0.0 ? 2 : 1
        saturation = _saturation(T, _pure_parameters(p, active))
        saturation === nothing &&
            return _bubble_failure("No resolved pure-component saturation state.")
        return (
            P_Pa=saturation.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=saturation.liquid.rho,
            rho_vapor_mol_m3=saturation.vapor.rho,
            converged=true,
            log_fugacity_residual=abs(saturation.f),
            message="",
        )
    end

    liquid_iso = _isotherm(T, x, p)
    liquid_iso.valid ||
        return _bubble_failure("Could not construct the liquid-composition isotherm.")

    estimates = zeros(Float64, 2)
    for i in 1:2
        pure = _pure_parameters(p, i)
        saturation = _saturation(T, pure)
        if saturation !== nothing
            estimates[i] = saturation.P
        else
            pure_pre = _prepare(T, [1.0], pure)
            if !_finite_preparation(pure_pre)
                return _bubble_failure("Nonfinite pure-component initialization.")
            end
            # A molecular-volume pressure scale is only an initial estimate.
            # It is not used as an EOS result or as a fitted property.
            estimates[i] = 0.03 * R * T /
                           (NUMBER_DENSITY_FACTOR * pure_pre.c)
        end
    end
    all(z -> isfinite(z) && z > 0.0, estimates) ||
        return _bubble_failure("Could not obtain finite initial pressure scales.")

    p0 = x[1] * estimates[1] + x[2] * estimates[2]
    (isfinite(p0) && p0 > 0.0) ||
        return _bubble_failure("Invalid initial mixture pressure scale.")
    u0 = log(p0)
    v0 = log(x[1]) + log(estimates[1]) -
         log(x[2]) - log(estimates[2])
    bases = Tuple{Float64,Float64}[]

    # Estimate vapor partial pressures directly from a dense liquid fugacity.
    # This is particularly useful when one pure component is supercritical.
    for fraction in (0.1, 1.0, 0.01)
        pref = p0 * fraction
        q = _select_root(liquid_iso, pref, "liquid")
        if q !== nothing && q.eta > 0.15
            prop = _properties(T, q.rho, x, p)
            if prop !== nothing
                lf1 = log(x[1]) + prop.lnphi[1] + log(pref)
                lf2 = log(x[2]) + prop.lnphi[2] + log(pref)
                uh = _logsumexp(lf1, lf2)
                vh = lf1 - lf2
                if all(isfinite, (uh, vh))
                    push!(bases, (uh, vh))
                    break
                end
            end
        end
    end
    push!(bases, (u0, v0))

    starts = Tuple{Float64,Float64}[]
    for (u, v) in bases
        append!(starts, [
            (u, v), (u - 0.8, v), (u + 0.8, v),
            (u, v - 2.0), (u, v + 2.0),
        ])
    end
    push!(starts, (u0, log(x[1]) - log(x[2])))
    push!(starts, (u0 - 1.5, v0))
    push!(starts, (u0 + 1.5, v0))
    unique!(starts)

    for (u, v) in starts
        result = _newton_bubble(u, v, T, x, p, liquid_iso)
        if result !== nothing && result.norm <= FUGACITY_TOL
            return _bubble_result(result)
        end
    end

    return _bubble_failure(
        "No distinct vapor-liquid solution converged; coexistence may be absent or unresolved.",
    )
end