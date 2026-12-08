module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7405
const ETA_SCAN_MAX = 0.7400

const A0 = [
     0.9105631445,
     0.6361281449,
     2.6861347891,
   -26.547362491,
    97.759208784,
  -159.59154087,
    91.297774084,
]

const A1 = [
    -0.3084016918,
     0.1860531159,
    -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930,
]

const A2 = [
    -0.0906148351,
     0.4527842806,
     0.5962700728,
    -1.7241829131,
    -4.1302112531,
    13.776631870,
    -8.6728470368,
]

const B0 = [
      0.7240946941,
      2.2382791861,
     -4.0025849485,
    -21.003576815,
     26.855641363,
    206.55133841,
   -355.60235612,
]

const B1 = [
     -0.5755498075,
      0.6995095521,
      3.8925673390,
    -17.215471648,
    192.67226447,
   -161.82646165,
   -165.20769346,
]

const B2 = [
      0.0976883116,
     -0.2557574982,
     -9.1558561530,
     20.642075974,
    -38.804430052,
     93.626774077,
    -29.666905585,
]

function _positive_finite(name, value)
    v = Float64(value)
    if !isfinite(v) || v <= 0.0
        throw(ArgumentError("$name must be finite and positive"))
    end
    return v
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive_finite("T_K", T_K)

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m must have length $n"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must have length $n"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must have length $n"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive finite sum"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    kv = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end
    size(kv) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in (i + 1):n
            scale = max(1.0, abs(kv[i, j]), abs(kv[j, i]))
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return T, xv, mv, sv, ev, kv
end

function _validate_molar_masses(molar_mass_g_mol, n)
    masses = Float64.(collect(molar_mass_g_mol))
    length(masses) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must have length $n"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be finite and positive"))
    return masses
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _density_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * N_A / ANGSTROM3_PER_M3 *
           sum(x .* m .* d .^ 3)
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    nc = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho * N_A / ANGSTROM3_PER_M3

    xi = zeros(Float64, 4)
    for power in 0:3
        moment = 0.0
        for i in 1:nc
            moment += x[i] * m[i] * d[i]^power
        end
        xi[power + 1] = (pi / 6.0) * rho_number * moment
    end

    xi0, xi1, xi2, eta = xi
    if !isfinite(eta) || eta <= 0.0 || eta >= ETA_LIMIT
        throw(DomainError(eta, "packing fraction must lie between 0 and $ETA_LIMIT"))
    end

    om = 1.0 - eta
    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (eta * om^2) +
        (xi2^3 / eta^2 - xi0) * log1p(-eta)
    ) / xi0

    gii = zeros(Float64, nc)
    rho_dgii = zeros(Float64, nc)
    for i in 1:nc
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * xi2 / om^2 +
                 q^2 * 2.0 * xi2^2 / om^3

        rho_dgii[i] = eta / om^2 +
                      q * (3.0 * xi2 / om^2 +
                           6.0 * xi2 * eta / om^3) +
                      q^2 * (4.0 * xi2^2 / om^3 +
                             6.0 * xi2^2 * eta / om^4)
    end

    mbar = sum(x .* m)
    ahc = mbar * ahs
    for i in 1:nc
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    avec = A0 .+ chain1 .* A1 .+ chain2 .* A2
    bvec = B0 .+ chain1 .* B1 .+ chain2 .* B2

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for index in 1:7
        j = index - 1
        eta_j = eta^j
        I1 += avec[index] * eta_j
        I2 += bvec[index] * eta_j
        d_eta_I1 += avec[index] * (j + 1) * eta_j
        d_eta_I2 += bvec[index] * (j + 1) * eta_j
    end

    compressibility_denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = inv(compressibility_denominator)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    moment1 = 0.0
    moment2 = 0.0
    for i in 1:nc
        for j in 1:nc
            sigma_ij = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij_over_T =
                sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
            weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            moment1 += weight * epsilon_ij_over_T
            moment2 += weight * epsilon_ij_over_T^2
        end
    end

    adisp = -2.0 * pi * rho_number * I1 * moment1 -
            pi * rho_number * mbar * C1 * I2 * moment2
    ares = ahc + adisp

    Zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          xi2^3 * (3.0 - eta) / (xi0 * om^3)

    Zhc = mbar * Zhs
    for i in 1:nc
        Zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    Zdisp = -2.0 * pi * rho_number * d_eta_I1 * moment1 -
            pi * rho_number * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * moment2

    Z = 1.0 + Zhc + Zdisp
    pressure = rho * R * T * Z

    return (
        ares=ares,
        ahc=ahc,
        adisp=adisp,
        Z=Z,
        Zhc=Zhc,
        Zdisp=Zdisp,
        P=pressure,
        eta=eta,
    )
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 1.0e-4 * T)
    if T - 2.0 * h <= 0.0
        h = T / 5.0
    end

    fm2 = _core(T - 2.0 * h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _core(T + 2.0 * h, rho, x, m, sigma, epsilon, kij).ares

    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

function _total_dimensionless_A(
    nvec, T, volume, m, sigma, epsilon, kij
)
    ntotal = sum(nvec)
    ntotal > 0.0 || throw(DomainError(ntotal, "total mole number must be positive"))
    all(v -> v >= 0.0, nvec) ||
        throw(DomainError(nvec, "component mole numbers must be nonnegative"))

    composition = nvec ./ ntotal
    rho = ntotal / volume
    return ntotal * _core(
        T, rho, composition, m, sigma, epsilon, kij
    ).ares
end

function _mu_res_over_RT(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = zeros(Float64, ncomp)
    base_moles = copy(x)
    volume = 1.0 / rho
    h = 2.0e-5

    for k in 1:ncomp
        function value_at(offset)
            trial = copy(base_moles)
            trial[k] += offset
            return _total_dimensionless_A(
                trial, T, volume, m, sigma, epsilon, kij
            )
        end

        if base_moles[k] > 2.0 * h
            fm2 = value_at(-2.0 * h)
            fm1 = value_at(-h)
            fp1 = value_at(h)
            fp2 = value_at(2.0 * h)
            result[k] =
                (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
        else
            f0 = value_at(0.0)
            f1 = value_at(h)
            f2 = value_at(2.0 * h)
            f3 = value_at(3.0 * h)
            f4 = value_at(4.0 * h)
            result[k] =
                (-25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
                 16.0 * f3 - 3.0 * f4) / (12.0 * h)
        end
    end

    return result
end

function _state_at_rho(T, rho, x, m, sigma, epsilon, kij, masses)
    core = _core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(core.Z) && core.Z > 0.0)
        throw(DomainError(core.Z, "a positive compressibility factor is required"))
    end

    dares_dT = _temperature_derivative(
        T, rho, x, m, sigma, epsilon, kij
    )
    mu_res_RT = _mu_res_over_RT(
        T, rho, x, m, sigma, epsilon, kij
    )
    lnphi = mu_res_RT .- log(core.Z)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))

    Ares = R * T * core.ares
    Hres = R * T * (-T * dares_dT + core.Z - 1.0)
    Sres = R * (-T * dares_dT - core.ares)
    mean_molar_mass_kg_mol = sum(x .* masses) / 1000.0

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * mean_molar_mass_kg_mol,
        Z=core.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=phi,
        lnphi=lnphi,
        converged=true,
    )
end

function _bisect_density(
    T, target_pressure, x, m, sigma, epsilon, kij,
    left, right, fleft, fright
)
    a = left
    b = right
    fa = fleft
    fb = fright

    for _ in 1:120
        mid = 0.5 * (a + b)
        fm = _core(T, mid, x, m, sigma, epsilon, kij).P -
             target_pressure

        if abs(fm) <= max(1.0e-7, 1.0e-11 * target_pressure) ||
           abs(b - a) <= 1.0e-12 * max(1.0, mid)
            return mid
        end

        if signbit(fa) == signbit(fm)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
    end

    return 0.5 * (a + b)
end

function _density_roots(T, target_pressure, x, m, sigma, epsilon, kij)
    factor = _density_factor(T, x, m, sigma, epsilon)
    rho_max = ETA_SCAN_MAX / factor

    eta_log = collect(10.0 .^ range(-14.0, -3.0, length=140))
    eta_linear = collect(range(1.0e-3, ETA_SCAN_MAX, length=500))
    eta_grid = unique(vcat(eta_log, eta_linear))
    rho_grid = eta_grid ./ factor

    roots = Float64[]
    previous_rho = rho_grid[1]
    previous_f =
        _core(T, previous_rho, x, m, sigma, epsilon, kij).P -
        target_pressure

    for index in 2:length(rho_grid)
        current_rho = rho_grid[index]
        current_f =
            _core(T, current_rho, x, m, sigma, epsilon, kij).P -
            target_pressure

        if isfinite(previous_f) && isfinite(current_f)
            tolerance = max(1.0e-7, 1.0e-11 * target_pressure)
            if abs(previous_f) <= tolerance
                push!(roots, previous_rho)
            elseif signbit(previous_f) != signbit(current_f)
                push!(
                    roots,
                    _bisect_density(
                        T, target_pressure, x, m, sigma, epsilon, kij,
                        previous_rho, current_rho, previous_f, current_f
                    ),
                )
            end
        end

        previous_rho = current_rho
        previous_f = current_f
    end

    if abs(previous_f) <= max(1.0e-7, 1.0e-11 * target_pressure)
        push!(roots, min(previous_rho, rho_max))
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) > 1.0e-7 * max(1.0, root)
            push!(distinct, root)
        end
    end
    return distinct
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`. External units are K, Pa,
mol/m^3, J/mol, and J/(mol K); segment diameters are supplied in Å.
`Sres_J_mol_K` is the residual entropy in the fixed-volume convention,
`-R * (T * ∂a_res/∂T + a_res)`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive_finite("P_Pa", P_Pa)
    masses = _validate_molar_masses(molar_mass_g_mol, length(xv))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, pressure, xv, mv, sv, ev, kv)
    isempty(roots) && return _failed_state(length(xv))

    selected = if phase_name == "vapor"
        roots[1]
    elseif phase_name == "liquid"
        roots[end]
    else
        best_root = roots[1]
        best_gibbs = Inf
        for root in roots
            core = _core(T, root, xv, mv, sv, ev, kv)
            if core.Z > 0.0
                gres_RT = core.ares + core.Z - 1.0 - log(core.Z)
                if gres_RT < best_gibbs
                    best_gibbs = gres_RT
                    best_root = root
                end
            end
        end
        best_root
    end

    try
        return _state_at_rho(
            T, selected, xv, mv, sv, ev, kv, masses
        )
    catch error
        if error isa DomainError
            return _failed_state(length(xv))
        end
        rethrow()
    end
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at a fixed molar density.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive_finite("rho_mol_m3", rho_mol_m3)

    try
        core = _core(T, rho, xv, mv, sv, ev, kv)
        return (
            P_Pa=core.P,
            Z=core.Z,
            Ares_J_mol=R * T * core.ares,
            converged=all(isfinite, (core.P, core.Z, core.ares)),
        )
    catch error
        if error isa DomainError
            return (
                P_Pa=NaN,
                Z=NaN,
                Ares_J_mol=NaN,
                converged=false,
            )
        end
        rethrow()
    end
end

function _bubble_residual(P, T, x, m, sigma, epsilon, kij, masses)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    if length(liquid_roots) < 2
        return nothing
    end

    rho_liquid = liquid_roots[end]
    if rho_liquid <= 1.01 * liquid_roots[1]
        return nothing
    end

    liquid = try
        _state_at_rho(
            T, rho_liquid, x, m, sigma, epsilon, kij, masses
        )
    catch
        return nothing
    end

    y = copy(x)
    if count(v -> v > 0.0, y) == 0
        return nothing
    end

    for _ in 1:100
        vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return nothing
        rho_vapor = vapor_roots[1]

        vapor = try
            _state_at_rho(
                T, rho_vapor, y, m, sigma, epsilon, kij, masses
            )
        catch
            return nothing
        end

        lnK = liquid.lnphi .- vapor.lnphi
        logterms = fill(-Inf, length(x))
        for i in eachindex(x)
            if x[i] > 0.0
                logterms[i] = log(x[i]) + lnK[i]
            end
        end

        maxterm = maximum(logterms)
        isfinite(maxterm) || return nothing
        scaled_sum = sum(exp(term - maxterm) for term in logterms)
        logS = maxterm + log(scaled_sum)

        target_y = zeros(Float64, length(x))
        for i in eachindex(x)
            if x[i] > 0.0
                target_y[i] = exp(logterms[i] - logS)
            end
        end

        error_y = maximum(abs.(target_y .- y))
        if error_y < 1.0e-10
            return (
                f=logS,
                y=target_y,
                rho_liquid=rho_liquid,
                rho_vapor=rho_vapor,
            )
        end

        y .= 0.5 .* y .+ 0.5 .* target_y
        y ./= sum(y)
    end

    return nothing
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

function _bubble_result(P, value, converged)
    return (
        P_Pa=P,
        y_vapor=value.y ./ sum(value.y),
        rho_liquid_mol_m3=value.rho_liquid,
        rho_vapor_mol_m3=value.rho_vapor,
        converged=converged,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing component
fugacity equality between the liquid and vapor roots.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xv) == 2 ||
        throw(ArgumentError("bubble_point supports exactly two components"))
    masses = _validate_molar_masses(molar_mass_g_mol, 2)

    factor = _density_factor(T, xv, mv, sv, ev)
    rho_scale = 0.70 / factor
    minimum_pressure = 1.0e-6
    maximum_pressure = max(1.0e8, 20.0 * R * T * rho_scale)
    pressure_grid = collect(
        10.0 .^ range(
            log10(minimum_pressure),
            log10(maximum_pressure),
            length=180,
        )
    )

    lower_pressure = NaN
    upper_pressure = NaN
    lower_value = nothing
    upper_value = nothing
    previous_pressure = NaN
    previous_value = nothing

    for pressure in pressure_grid
        value = _bubble_residual(
            pressure, T, xv, mv, sv, ev, kv, masses
        )

        if value === nothing
            previous_value = nothing
            continue
        end

        if abs(value.f) < 1.0e-9
            return _bubble_result(pressure, value, true)
        end

        if previous_value !== nothing &&
           signbit(previous_value.f) != signbit(value.f)
            lower_pressure = previous_pressure
            upper_pressure = pressure
            lower_value = previous_value
            upper_value = value
            break
        end

        previous_pressure = pressure
        previous_value = value
    end

    if lower_value === nothing || upper_value === nothing
        return _failed_bubble()
    end

    best_pressure =
        abs(lower_value.f) < abs(upper_value.f) ?
        lower_pressure : upper_pressure
    best_value =
        abs(lower_value.f) < abs(upper_value.f) ?
        lower_value : upper_value

    for _ in 1:80
        midpoint_pressure = sqrt(lower_pressure * upper_pressure)
        midpoint_value = _bubble_residual(
            midpoint_pressure, T, xv, mv, sv, ev, kv, masses
        )

        midpoint_value === nothing && return _failed_bubble()

        if abs(midpoint_value.f) < abs(best_value.f)
            best_pressure = midpoint_pressure
            best_value = midpoint_value
        end

        if abs(midpoint_value.f) < 1.0e-9 ||
           abs(log(upper_pressure / lower_pressure)) < 1.0e-10
            return _bubble_result(midpoint_pressure, midpoint_value, true)
        end

        if signbit(midpoint_value.f) == signbit(lower_value.f)
            lower_pressure = midpoint_pressure
            lower_value = midpoint_value
        else
            upper_pressure = midpoint_pressure
            upper_value = midpoint_value
        end
    end

    return _bubble_result(
        best_pressure, best_value, abs(best_value.f) < 1.0e-7
    )
end

end