struct _Isotherm{S}
    th::S
    T::Float64
    pscale::Float64
    knots::Vector{Float64}
end

# Return dimensionless pressure eta*Z and its analytic density derivative.
function _eta_eos(th, eta)
    e = _seed(eta, 1)
    result = _at_number(6.0 * e / (pi * th.s3), th)
    z = result.Z
    a = result.a
    pressure = eta * z.v
    slope = z.v + eta * z.d[1]
    all(isfinite, (pressure, slope, z.v, a.v)) ||
        throw(_CalculationError("nonfinite isotherm evaluation"))
    return (p=pressure, slope=slope, Z=z.v, a=a.v)
end

function _golden_minimum(f, left, right)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = right - ratio * (right - left)
    d = left + ratio * (right - left)
    fc = f(c)
    fd = f(d)
    for iteration in 1:64
        right - left <= 8.0 * eps(Float64) * max(1.0, abs(c), abs(d)) &&
            break
        if fc <= fd
            right = d
            d = c
            fd = fc
            c = right - ratio * (right - left)
            fc = f(c)
        else
            left = c
            c = d
            fc = fd
            d = left + ratio * (right - left)
            fd = f(d)
        end
    end
    return fc <= fd ? c : d
end

function _stationary_point(th, left, right)
    fl = _eta_eos(th, left).slope
    fr = _eta_eos(th, right).slope
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        throw(_CalculationError("stationary-point bracket is invalid"))
    for iteration in 1:90
        middle = 0.5 * (left + right)
        (middle == left || middle == right) && return middle
        fm = _eta_eos(th, middle).slope
        abs(fm) <= 2.0e-13 && return middle
        if signbit(fm) == signbit(fl)
            left = middle
            fl = fm
        else
            right = middle
        end
    end
    return 0.5 * (left + right)
end

function _isotherm(T, x, model)
    th = _thermal(T, x, model)
    pscale = R * T * _packing_scale(th)
    (isfinite(pscale) && pscale > 0.0) ||
        throw(_CalculationError("invalid density or pressure scale"))

    grid = vcat(
        [0.0],
        exp.(collect(range(log(1.0e-14), log(0.002); length=42))),
        collect(range(0.002, ETA_MAX; length=221))
    )
    grid = sort!(unique(grid))
    slopes = [_eta_eos(th, e).slope for e in grid]

    # Locate narrow spinodal pairs by refining local extrema of dP/deta.
    # This supplements sign-change detection on the original grid.
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        grid[i] < 1.0e-5 && continue
        variation = abs(slopes[i] - slopes[i - 1]) +
                    abs(slopes[i + 1] - slopes[i])
        variation <= 1.0e-10 && continue
        isminimum = slopes[i] < slopes[i - 1] && slopes[i] <= slopes[i + 1]
        ismaximum = slopes[i] > slopes[i - 1] && slopes[i] >= slopes[i + 1]
        if isminimum || ismaximum
            direction = isminimum ? 1.0 : -1.0
            f = e -> direction * _eta_eos(th, e).slope
            push!(extra, _golden_minimum(f, grid[i - 1], grid[i + 1]))
        end
    end

    grid = sort!(unique(vcat(grid, extra)))
    slopes = [_eta_eos(th, e).slope for e in grid]
    knots = [0.0, ETA_MAX]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0
            push!(knots, grid[i])
        end
        if signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(knots, _stationary_point(th, grid[i], grid[i + 1]))
        end
    end
    for e in extra
        abs(_eta_eos(th, e).slope) <= 1.0e-9 && push!(knots, e)
    end
    knots = sort!(unique(knots))
    return _Isotherm(th, T, pscale, knots)
end

function _pressure_closed(f, eta, iso, pressure)
    # Dense, low-pressure roots involve cancellation of large EOS terms.
    # The roundoff allowance scales with density, not with a fixed Pa floor.
    tolerance = max(2.0e-11 * pressure,
                    256.0 * eps(Float64) * iso.pscale * eta)
    return abs(f) * iso.pscale <= tolerance
end

function _pressure_root(iso, pressure, left, right)
    target = pressure / iso.pscale
    fl = _eta_eos(iso.th, left).p - target
    fr = _eta_eos(iso.th, right).p - target
    if left > 0.0 && _pressure_closed(fl, left, iso, pressure)
        return left
    end
    if right > 0.0 && _pressure_closed(fr, right, iso, pressure)
        return right
    end
    signbit(fl) != signbit(fr) || return nothing

    guess = target
    e = left < guess < right ? guess : 0.5 * (left + right)
    best = e
    best_error = Inf
    for iteration in 1:120
        value = _eta_eos(iso.th, e)
        f = value.p - target
        if abs(f) < best_error
            best = e
            best_error = abs(f)
        end
        if e > 0.0 && _pressure_closed(f, e, iso, pressure)
            return e
        end
        if signbit(f) == signbit(fl)
            left = e
            fl = f
        else
            right = e
            fr = f
        end

        midpoint = 0.5 * (left + right)
        if midpoint == left || midpoint == right
            break
        end
        candidate = e - f / value.slope
        margin = 0.05 * (right - left)
        if !(isfinite(candidate) && left + margin < candidate < right - margin)
            candidate = midpoint
        end
        e = candidate
    end
    f = _eta_eos(iso.th, best).p - target
    return _pressure_closed(f, best, iso, pressure) ? best : nothing
end

function _density_roots(iso, pressure)
    roots = Float64[]
    for i in 1:(length(iso.knots) - 1)
        e = _pressure_root(iso, pressure, iso.knots[i], iso.knots[i + 1])
        e === nothing && continue
        value = _eta_eos(iso.th, e)
        # Allow roundoff at a marginally stable critical/spinodal root.
        if e > 0.0 && value.Z > 0.0 && value.slope >= -1.0e-9
            if all(r -> abs(r - e) > 1.0e-9 * max(r, e, 1.0e-14), roots)
                push!(roots, e)
            end
        end
    end
    sort!(roots)
    return roots
end

function _failed_state(n, reason)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=reason
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "stable", "vapor", or "liquid".
Vapor and liquid select the lowest and highest mechanically stable density
roots. Stable selects the minimum homogeneous Gibbs energy at fixed
composition.

`Sres_J_mol_K` is the residual relative to the ideal gas at the same T and
density, matching the supplied public reference. `Sres_PT_J_mol_K` is the
residual relative to the ideal gas at the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    pressure = _positive(P_Pa, "pressure")
    model = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xx = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    ph = lowercase(strip(string(phase)))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    try
        iso = _isotherm(T, xx, model)
        roots = _density_roots(iso, pressure)
        isempty(roots) &&
            throw(_CalculationError("no mechanically stable pressure root found"))

        chosen = if ph == "vapor"
            first(roots)
        elseif ph == "liquid"
            last(roots)
        else
            energies = map(roots) do e
                value = _eta_eos(iso.th, e)
                value.a + value.Z - 1.0 - log(value.Z)
            end
            roots[argmin(energies)]
        end
        rho = chosen * _packing_scale(iso.th)
        properties = _properties(T, rho, xx, model)
        mass_density = rho * sum(xx .* masses) * 1.0e-3
        return merge(properties, (
            rho_mass_kg_m3=mass_density,
            converged=true,
            phase=ph,
            root_count=length(roots)
        ))
    catch err
        if err isa _CalculationError
            return _failed_state(n, err.message)
        end
        rethrow()
    end
end