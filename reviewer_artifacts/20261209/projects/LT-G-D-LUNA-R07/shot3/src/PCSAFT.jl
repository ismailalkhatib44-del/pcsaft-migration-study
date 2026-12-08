module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const PI6 = π / 6.0
const ETA_MAX = 0.7405

const A0 = [
    0.91056314451539, 0.63612814494991, 2.68613478913903,
   -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
]

const A1 = [
   -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
   -33.7469229297323
]

const A2 = [
   -0.09061483509767, 0.45278428063920, 0.59627007280101,
   -1.72418291311787, -4.13021125311661, 13.7766318697211
]

const B0 = [
    0.72409469413165, 2.23827918609380, -4.00258494846342,
   -21.0035768158465, 26.8556413626615, 206.551338413569,
   -355.602356122080
]

const B1 = [
   -0.57554980753450, 0.69950955214436, 3.89256733895307,
   -17.2154716477721, 192.672264465250, -165.207693455561,
   -29.6669055851473
]

const B2 = [
    0.09768831158356, -0.25575749816100, -9.15585615297321,
    20.6420759743972, -38.8044300520629, 93.6267740770146,
    -29.6669055851473
]

function _scalar(value, name)
    try
        v = Float64(value)
        isfinite(v) || throw(ArgumentError("$name must be finite"))
        return v
    catch err
        err isa ArgumentError && rethrow()
        throw(ArgumentError("$name must be numeric"))
    end
end

function _vector(value, name)
    result = try
        [Float64(v) for v in value]
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    result
end

function _matrix(value, name, n)
    K = try
        [Float64(value[i, j]) for i in 1:n, j in 1:n]
    catch
        throw(ArgumentError("$name must be a numeric n by n matrix"))
    end
    all(isfinite, K) ||
        throw(ArgumentError("$name must contain only finite values"))
    K
end

function _validate_inputs(T, x, m, sigma, epsilon, molar_mass, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))

    xv = _vector(x, "composition")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    mm = _vector(molar_mass, "molar_mass_g_mol")
    n = length(xv)

    n <= 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(ArgumentError("m and composition lengths differ"))
    length(sv) == n || throw(ArgumentError("sigma_A and composition lengths differ"))
    length(ev) == n || throw(ArgumentError("epsilon_K and composition lengths differ"))
    length(mm) == n ||
        throw(ArgumentError("molar_mass_g_mol and composition lengths differ"))

    any(v -> v < 0.0, xv) &&
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all epsilon/k values must be positive"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all molar masses must be positive"))

    K = _matrix(kij, "kij", n)
    for i in 1:n
        abs(K[i, i]) < 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) < 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    xv, mv, sv, ev, mm, K
end

function _coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    A0 .+ q1 .* A1 .+ q2 .* A2,
    B0 .+ q1 .* B1 .+ q2 .* B2
end

function _poly(c, eta)
    value = 0.0
    power = 1.0
    for i in 1:7
        value += c[i] * power
        power *= eta
    end
    value
end

function _poly_d1(c, eta)
    value = c[2]
    power = eta
    for i in 3:7
        value += (i - 1) * c[i] * power
        power *= eta
    end
    value
end

function _poly_d2(c, eta)
    value = 2.0 * c[3]
    power = eta
    for i in 4:7
        value += (i - 1) * (i - 2) * c[i] * power
        power *= eta
    end
    value
end

function _parameters(T, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    epsij = sqrt.(epsilon .* transpose(epsilon)) .* (1.0 .- kij)
    sigij = 0.5 .* (sigma .+ transpose(sigma))
    d, epsij, sigij
end

function _residual(T, rho, x, m, sigma, epsilon, kij)
    d, epsij, sigij = _parameters(T, sigma, epsilon, kij)
    rho_number = rho * NA / ANGSTROM3_PER_M3

    moments = zeros(4)
    for n in 0:3
        moments[n + 1] = PI6 * rho_number * sum(x .* m .* d.^n)
    end

    z0, z1, z2, eta = moments
    eta > 0.0 && eta < ETA_MAX || return nothing

    s = 1.0 - eta
    mbar = sum(x .* m)

    gij = zeros(length(x), length(x))
    dg = zeros(size(gij))
    d2g = zeros(size(gij))

    for i in eachindex(x), j in eachindex(x)
        dij = d[i] * d[j] / (d[i] + d[j])

        gij[i, j] = 1.0 / s +
                    3.0 * dij * z2 / s^2 +
                    2.0 * (dij * z2)^2 / s^3

        dg[i, j] = 1.0 / s^2 +
                   3.0 * dij * z2 * (1.0 + eta) / (eta * s^3) +
                   (dij * z2 / s^2)^2 * (4.0 + 2.0 * eta) / eta

        d2g[i, j] = 2.0 / s^3 +
                    6.0 * dij * z2 * (2.0 + eta) / (eta * s^4) +
                    (2.0 * dij * z2 / eta)^2 *
                    (1.0 + 4.0 * eta + eta^2) / s^5
    end

    fhs = mbar * (
        3.0 * z1 * z2 / s +
        z2^3 / (eta * s^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    fhc = 0.0
    for i in eachindex(x)
        fhc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = _poly(acoef, eta)
    I2 = _poly(bcoef, eta)

    order1 = 0.0
    order2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        term = x[i] * x[j] * m[i] * m[j] * sigij[i, j]^3
        u = epsij[i, j] / T
        order1 += term * u
        order2 += term * u^2
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (s * (2.0 - eta))^2
    c1 = 1.0 / c1den

    fdsp = -2.0 * π * rho_number * I1 * order1 -
           π * rho_number * c1 * mbar * I2 * order2
    ares = fhs + fhc + fdsp

    zhs = mbar * (
        eta / s +
        3.0 * z1 * z2 / (z0 * s^2) +
        z2^3 / z0 * (3.0 - eta) / s^3
    )

    zhs_deta = mbar * (
        1.0 / s^2 +
        3.0 * z1 * z2 / (z0 * eta) * (1.0 + eta) / s^3 +
        6.0 * z2^3 / (z0 * eta * s^4)
    )

    zhc = 0.0
    zhc_deta = 0.0
    for i in eachindex(x)
        chain = x[i] * (1.0 - m[i])
        zhc += chain * eta / gij[i, i] * dg[i, i]
        zhc_deta += chain * (
            -eta * (dg[i, i] / gij[i, i])^2 +
            dg[i, i] / gij[i, i] +
            eta * d2g[i, i] / gij[i, i]
        )
    end

    edI1 = _poly_d1(acoef, eta)
    edI2 = _poly_d1(bcoef, eta)
    ed2I1 = _poly_d2(acoef, eta)
    ed2I2 = _poly_d2(bcoef, eta)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (s * (2.0 - eta))^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / s^6 +
        (1.0 - mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) /
        (s * (2.0 - eta))^4
    )

    zdsp = -2.0 * π * rho_number * edI1 * order1 -
           π * rho_number * order2 * mbar *
           (c2 * I2 * eta + c1 * edI2)

    zdsp_deta = zdsp / eta -
                2.0 * π * rho_number * ed2I1 * order1 -
                π * rho_number * order2 * mbar *
                (c3 * I2 * eta + 2.0 * c2 * edI2 + c1 * ed2I2)

    Z = 1.0 + zhs + zhc + zdsp
    Z_deta = zhs_deta + zhc_deta + zdsp_deta
    pressure = Z * R * T * rho

    (
        ares = ares,
        Z = Z,
        pressure = pressure,
        eta = eta,
        d = d,
        gij = gij,
        Z_deta = Z_deta
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    denominator = PI6 * sum(x .* m .* d.^3)
    eta * ANGSTROM3_PER_M3 / (NA * denominator)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    etas = 10.0 .^ collect(range(-14.0, log10(ETA_MAX), length = 420))
    roots = Float64[]

    previous_eta = etas[1]
    previous_rho = _rho_from_eta(T, previous_eta, x, m, sigma, epsilon)
    previous_result = _residual(T, previous_rho, x, m, sigma, epsilon, kij)
    previous_f = previous_result === nothing ?
                 NaN : previous_result.pressure - P

    for eta in etas[2:end]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        current = _residual(T, rho, x, m, sigma, epsilon, kij)
        current_f = current === nothing ? NaN : current.pressure - P

        if isfinite(previous_f) && isfinite(current_f)
            crossing = (previous_f <= 0.0 && current_f >= 0.0) ||
                       (previous_f >= 0.0 && current_f <= 0.0)

            if crossing
                lo = previous_eta
                hi = eta
                flo = previous_f

                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    midrho = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                    midresult = _residual(
                        T, midrho, x, m, sigma, epsilon, kij
                    )
                    fm = midresult === nothing ?
                         NaN : midresult.pressure - P

                    if !isfinite(fm)
                        hi = mid
                    elseif abs(fm) <= max(1.0e-7, 1.0e-12 * P)
                        lo = mid
                        hi = mid
                        break
                    elseif (flo <= 0.0 && fm <= 0.0) ||
                           (flo >= 0.0 && fm >= 0.0)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end

                    abs(hi - lo) <= 1.0e-13 * max(1.0, mid) && break
                end

                root_eta = 0.5 * (lo + hi)
                root_rho = _rho_from_eta(
                    T, root_eta, x, m, sigma, epsilon
                )

                if isempty(roots) ||
                   abs(root_rho - roots[end]) >
                   1.0e-8 * max(1.0, root_rho)
                    push!(roots, root_rho)
                end
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    n == 1 && return [base.ares + base.Z - 1.0 - log(base.Z)]

    derivatives = zeros(n)
    h = 2.0e-6

    for k in 1:n
        xp2 = copy(x)
        xp1 = copy(x)
        xm1 = copy(x)
        xm2 = copy(x)

        xp2[k] += 2.0h
        xp1[k] += h
        xm1[k] -= h
        xm2[k] -= 2.0h

        fp2 = _residual(T, rho, xp2, m, sigma, epsilon, kij).ares
        fp1 = _residual(T, rho, xp1, m, sigma, epsilon, kij).ares
        fm1 = _residual(T, rho, xm1, m, sigma, epsilon, kij).ares
        fm2 = _residual(T, rho, xm2, m, sigma, epsilon, kij).ares

        derivatives[k] =
            (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0h)
    end

    weighted = dot(x, derivatives)
    [
        base.ares + base.Z - 1.0 + derivatives[k] -
        weighted - log(base.Z)
        for k in 1:n
    ]
end

function _phase_properties(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    candidates = NamedTuple[]
    for rho in roots
        result = _residual(T, rho, x, m, sigma, epsilon, kij)
        result === nothing && continue
        result.Z > 0.0 || continue
        push!(candidates, (rho = rho, result = result))
    end
    isempty(candidates) && return nothing

    selected = if phase == "vapor"
        candidates[argmin([q.rho for q in candidates])]
    elseif phase == "liquid"
        candidates[argmax([q.rho for q in candidates])]
    else
        candidates[argmin([
            q.result.ares + q.result.Z - 1.0 - log(q.result.Z)
            for q in candidates
        ])]
    end

    lnphi = _lnphi(
        T, selected.rho, x, m, sigma, epsilon, kij, selected.result
    )

    (
        rho = selected.rho,
        result = selected.result,
        lnphi = lnphi
    )
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4 * T
    fm2 = _residual(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _residual(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _residual(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _residual(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _scalar(T_K, "temperature")
    P = _scalar(P_Pa, "pressure")
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev, mm, K = _validate_inputs(
        T, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    properties = _phase_properties(T, P, xv, mv, sv, ev, K, phase_name)

    if properties === nothing
        nanphi = fill(NaN, length(xv))
        return (
            rho_mol_m3 = NaN,
            rho_mass_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = nanphi,
            phi = nanphi,
            phase = phase_name,
            converged = false
        )
    end

    base = properties.result
    da_dT = _temperature_derivative(
        T, properties.rho, xv, mv, sv, ev, K
    )

    Hres = R * T * (-T * da_dT + base.Z - 1.0)
    Sres = R * (-T * da_dT - base.ares + log(base.Z))
    phi = exp.(properties.lnphi)
    mass_density = properties.rho * dot(xv, mm) / 1000.0

    valid = all(isfinite, (
        properties.rho, base.Z, base.ares, Hres, Sres
    )) && all(isfinite, properties.lnphi)

    (
        rho_mol_m3 = properties.rho,
        rho_mass_kg_m3 = mass_density,
        Z = base.Z,
        Ares_J_mol = R * T * base.ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = properties.lnphi,
        phi = phi,
        phase = phase_name,
        converged = valid
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T = _scalar(T_K, "temperature")
    rho = _scalar(rho_mol_m3, "molar density")
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    xv0 = _vector(x, "composition")
    mm = ones(length(xv0))
    xv, mv, sv, ev, _, K = _validate_inputs(
        T, xv0, m, sigma_A, epsilon_K, mm, kij
    )

    result = _residual(T, rho, xv, mv, sv, ev, K)
    result === nothing &&
        throw(ArgumentError("density is outside the physical packing-fraction range"))

    (
        P_Pa = result.pressure,
        Z = result.Z,
        Ares_J_mol = R * T * result.ares,
        converged = isfinite(result.pressure) && isfinite(result.Z)
    )
end

function _bubble_at_pressure(T, P, xl, m, sigma, epsilon, K)
    liquid = _phase_properties(T, P, xl, m, sigma, epsilon, K, "liquid")
    liquid === nothing && return nothing

    y = copy(xl)
    converged_inner = false

    for _ in 1:120
        vapor = _phase_properties(T, P, y, m, sigma, epsilon, K, "vapor")
        vapor === nothing && return nothing

        ratios = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0))
        raw = xl .* ratios
        total = sum(raw)
        total > 0.0 && isfinite(total) || return nothing

        ynew = raw ./ total
        if maximum(abs.(ynew .- y)) < 1.0e-10
            y = ynew
            converged_inner = true
            break
        end
        y = 0.5 .* y .+ 0.5 .* ynew
    end

    vapor = _phase_properties(T, P, y, m, sigma, epsilon, K, "vapor")
    vapor === nothing && return nothing

    ratios = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -700.0, 700.0))
    total = sum(xl .* ratios)
    total > 0.0 && isfinite(total) || return nothing

    (
        residual = log(total),
        y = (xl .* ratios) ./ total,
        rho_liquid = liquid.rho,
        rho_vapor = vapor.rho,
        inner_converged = converged_inner
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _scalar(T_K, "temperature")
    xv, mv, sv, ev, _, K = _validate_inputs(
        T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(v -> v > 0.0, xv) ||
        throw(ArgumentError("bubble-point liquid composition must be strictly positive"))

    pressures = exp.(collect(range(log(1.0e-2), log(1.0e10), length = 100)))
    previous = nothing
    bracket = nothing

    for P in pressures
        current = _bubble_at_pressure(T, P, xv, mv, sv, ev, K)
        if current !== nothing && isfinite(current.residual)
            if previous !== nothing &&
               ((previous.residual <= 0.0 && current.residual >= 0.0) ||
                (previous.residual >= 0.0 && current.residual <= 0.0))
                bracket = (previous.logP, log(P))
                break
            end
            previous = (logP = log(P), residual = current.residual)
        end
    end

    if bracket === nothing
        return (
            P_Pa = NaN,
            y_vapor = copy(xv),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    lo, hi = bracket
    final = nothing

    for _ in 1:80
        mid = 0.5 * (lo + hi)
        candidate = _bubble_at_pressure(T, exp(mid), xv, mv, sv, ev, K)
        candidate === nothing && break
        final = candidate

        if abs(candidate.residual) < 1.0e-9 ||
           abs(hi - lo) < 1.0e-10
            lo = mid
            hi = mid
            break
        end

        lower = _bubble_at_pressure(T, exp(lo), xv, mv, sv, ev, K)
        lower === nothing && break

        if (lower.residual <= 0.0 && candidate.residual <= 0.0) ||
           (lower.residual >= 0.0 && candidate.residual >= 0.0)
            lo = mid
        else
            hi = mid
        end
    end

    final === nothing && return (
        P_Pa = NaN,
        y_vapor = copy(xv),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    Pfinal = exp(0.5 * (lo + hi))
    checked = _bubble_at_pressure(T, Pfinal, xv, mv, sv, ev, K)
    checked === nothing && (checked = final)

    (
        P_Pa = Pfinal,
        y_vapor = checked.y ./ sum(checked.y),
        rho_liquid_mol_m3 = checked.rho_liquid,
        rho_vapor_mol_m3 = checked.rho_vapor,
        converged = isfinite(checked.residual) &&
                    abs(checked.residual) < 1.0e-6
    )
end

end