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
   -0.57554980753450, 0.69950955214436, 3.89256733995307,
   -17.2154716477721, 192.672264465250, -165.207693455561,
   -29.6669055851473
]
const B2 = [
    0.09768831158356, -0.25575749816100, -9.15585615297321,
    20.6420759743972, -38.8044300520629, 93.6267740770146,
   -29.6669055851473
]

function _scalar(v, name)
    try
        y = Float64(v)
        isfinite(y) || throw(ArgumentError("$name must be finite"))
        return y
    catch err
        err isa ArgumentError && rethrow()
        throw(ArgumentError("$name must be numeric"))
    end
end

function _vector(v, name)
    if v isa Number
        y = [_scalar(v, name)]
        return y
    end
    try
        y = Float64[Float64(q) for q in v]
        isempty(y) && throw(ArgumentError("$name must not be empty"))
        all(isfinite, y) || throw(ArgumentError("$name must be finite"))
        return y
    catch err
        err isa ArgumentError && rethrow()
        throw(ArgumentError("$name must be a numeric vector"))
    end
end

function _matrix(v, name, n)
    if n == 1 && v isa Number
        y = reshape([Float64(v)], 1, 1)
        isfinite(y[1, 1]) || throw(ArgumentError("$name must be finite"))
        return y
    end
    try
        y = [Float64(v[i, j]) for i in 1:n, j in 1:n]
        all(isfinite, y) || throw(ArgumentError("$name must be finite"))
        return y
    catch err
        err isa ArgumentError && rethrow()
        throw(ArgumentError("$name must be an n by n numeric matrix"))
    end
end

function _validate(T, x, m, sigma, epsilon, mass, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))

    xv = _vector(x, "composition")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    mw = _vector(mass, "molar_mass_g_mol")
    n = length(xv)

    n <= 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(ArgumentError("m and composition lengths differ"))
    length(sv) == n || throw(ArgumentError("sigma_A and composition lengths differ"))
    length(ev) == n || throw(ArgumentError("epsilon_K and composition lengths differ"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol and composition lengths differ"))

    all(q -> q >= 0.0, xv) || throw(ArgumentError("composition must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    all(q -> q > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(q -> q > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(q -> q > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))
    all(q -> q > 0.0, mw) || throw(ArgumentError("molar mass must be positive"))

    K = _matrix(kij, "kij", n)
    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    xv, mv, sv, ev, mw, K
end

function _coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    A0 .+ q1 .* A1 .+ q2 .* A2,
    B0 .+ q1 .* B1 .+ q2 .* B2
end

function _poly(c, eta)
    s = 0.0
    p = 1.0
    for i in 1:7
        s += c[i] * p
        p *= eta
    end
    s
end

function _poly1(c, eta)
    s = c[2]
    p = eta
    for i in 3:7
        s += (i - 1) * c[i] * p
        p *= eta
    end
    s
end

function _poly2(c, eta)
    s = 2.0 * c[3]
    p = eta
    for i in 4:7
        s += (i - 1) * (i - 2) * c[i] * p
        p *= eta
    end
    s
end

function _parameters(T, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    eij = sqrt.(epsilon .* transpose(epsilon)) .* (1.0 .- kij)
    sij = 0.5 .* (sigma .+ transpose(sigma))
    d, eij, sij
end

function _residual(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return nothing

    d, eij, sij = _parameters(T, sigma, epsilon, kij)
    ρ = rho * NA / ANGSTROM3_PER_M3
    mbar = dot(x, m)

    zeta = zeros(4)
    for n in 0:3
        zeta[n + 1] = PI6 * ρ * dot(x .* m, d .^ n)
    end
    z0, z1, z2, eta = zeta
    0.0 < eta < ETA_MAX || return nothing

    s = 1.0 - eta
    ncomp = length(x)
    gij = zeros(ncomp, ncomp)
    dg = zeros(ncomp, ncomp)
    d2g = zeros(ncomp, ncomp)

    for i in 1:ncomp, j in 1:ncomp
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

    fhc = sum(x[i] * (1.0 - m[i]) * log(gij[i, i]) for i in 1:ncomp)

    ac, bc = _coefficients(mbar)
    I1 = _poly(ac, eta)
    I2 = _poly(bc, eta)

    order1 = 0.0
    order2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        term = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        u = eij[i, j] / T
        order1 += term * u
        order2 += term * u^2
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (s * (2.0 - eta))^2
    c1 = 1.0 / cden

    fdsp = -2.0 * π * ρ * I1 * order1 -
           π * ρ * c1 * mbar * I2 * order2
    ares = fhs + fhc + fdsp

    zhs = mbar * (
        eta / s +
        3.0 * z1 * z2 / (z0 * s^2) +
        z2^3 / z0 * (3.0 - eta) / s^3
    )
    zhsd = mbar * (
        1.0 / s^2 +
        3.0 * z1 * z2 / (z0 * eta) * (1.0 + eta) / s^3 +
        6.0 * z2^3 / (z0 * eta * s^4)
    )

    zhc = 0.0
    zhcd = 0.0
    for i in 1:ncomp
        w = x[i] * (1.0 - m[i])
        zhc += w * eta / gij[i, i] * dg[i, i]
        zhcd += w * (
            -eta * (dg[i, i] / gij[i, i])^2 +
            dg[i, i] / gij[i, i] +
            eta * d2g[i, i] / gij[i, i]
        )
    end

    eI1 = _poly1(ac, eta)
    eI2 = _poly1(bc, eta)
    e2I1 = _poly2(ac, eta)
    e2I2 = _poly2(bc, eta)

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

    zdsp = -2.0 * π * ρ * eI1 * order1 -
           π * ρ * order2 * mbar * (c2 * I2 * eta + c1 * eI2)
    zdspd = zdsp / eta -
            2.0 * π * ρ * e2I1 * order1 -
            π * ρ * order2 * mbar *
            (c3 * I2 * eta + 2.0 * c2 * eI2 + c1 * e2I2)

    Z = 1.0 + zhs + zhc + zdsp
    Zeta = zhsd + zhcd + zdspd

    isfinite(Z) && isfinite(ares) || return nothing

    (
        ares = ares,
        Z = Z,
        pressure = Z * R * T * rho,
        eta = eta,
        d = d,
        gij = gij,
        Zeta = Zeta
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    eta * ANGSTROM3_PER_M3 / (NA * PI6 * dot(x .* m, d .^ 3))
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = 10.0 .^ collect(range(
        -11.0,
        log10(ETA_MAX * (1.0 - 1.0e-10)),
        length = 180
    ))
    roots = Float64[]

    prev_eta = grid[1]
    prev_rho = _rho_from_eta(T, prev_eta, x, m, sigma, epsilon)
    prev = _residual(T, prev_rho, x, m, sigma, epsilon, kij)
    prevf = prev === nothing ? NaN : prev.pressure - P

    for eta in grid[2:end]
        rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
        cur = _residual(T, rho, x, m, sigma, epsilon, kij)
        curf = cur === nothing ? NaN : cur.pressure - P

        crossed = isfinite(prevf) && isfinite(curf) &&
                  ((prevf <= 0.0 && curf >= 0.0) ||
                   (prevf >= 0.0 && curf <= 0.0))

        if crossed
            lo = prev_eta
            hi = eta
            flo = prevf

            for _ in 1:100
                mid = 0.5 * (lo + hi)
                mrho = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                mr = _residual(T, mrho, x, m, sigma, epsilon, kij)
                mf = mr === nothing ? NaN : mr.pressure - P

                if !isfinite(mf)
                    hi = mid
                elseif abs(mf) <= max(1.0e-4, 1.0e-12 * P)
                    lo = mid
                    hi = mid
                    break
                elseif (flo <= 0.0 && mf <= 0.0) ||
                       (flo >= 0.0 && mf >= 0.0)
                    lo = mid
                    flo = mf
                else
                    hi = mid
                end

                abs(hi - lo) <= 1.0e-14 * max(1.0, mid) && break
            end

            root = _rho_from_eta(T, 0.5 * (lo + hi), x, m, sigma, epsilon)
            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-7 * max(1.0, root)
                push!(roots, root)
            end
        end

        prev_eta = eta
        prevf = curf
    end

    roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    n == 1 && return [base.ares + base.Z - 1.0 - log(base.Z)]

    h = 2.0e-5
    deriv = zeros(n)

    for k in 1:n
        xp2 = copy(x)
        xp1 = copy(x)
        xm1 = copy(x)
        xm2 = copy(x)

        xp2[k] += 2.0 * h
        xp1[k] += h
        xm1[k] -= h
        xm2[k] -= 2.0 * h

        fp2 = _residual(T, rho, xp2, m, sigma, epsilon, kij)
        fp1 = _residual(T, rho, xp1, m, sigma, epsilon, kij)
        fm1 = _residual(T, rho, xm1, m, sigma, epsilon, kij)
        fm2 = _residual(T, rho, xm2, m, sigma, epsilon, kij)

        any(q -> q === nothing, (fp2, fp1, fm1, fm2)) &&
            return fill(NaN, n)

        deriv[k] = (-fp2.ares + 8.0 * fp1.ares -
                    8.0 * fm1.ares + fm2.ares) / (12.0 * h)
    end

    weighted = dot(x, deriv)
    [
        base.ares + base.Z - 1.0 + deriv[k] -
        weighted - log(base.Z)
        for k in 1:n
    ]
end

function _phase_properties(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    candidates = Any[]
    for rho in roots
        q = _residual(T, rho, x, m, sigma, epsilon, kij)
        q === nothing && continue
        q.Z > 0.0 || continue
        push!(candidates, (rho = rho, result = q))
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

    lp = _lnphi(T, selected.rho, x, m, sigma, epsilon, kij, selected.result)
    all(isfinite, lp) || return nothing

    (rho = selected.rho, result = selected.result, lnphi = lp)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 1.0e-4 * T)
    fm2 = _residual(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    fm1 = _residual(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _residual(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _residual(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)

    any(q -> q === nothing, (fm2, fm1, fp1, fp2)) && return NaN

    (fm2.ares - 8.0 * fm1.ares +
     8.0 * fp1.ares - fp2.ares) / (12.0 * h)
end

function _failure_state(n, phase)
    nanv = fill(NaN, n)
    (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = nanv,
        phi = nanv,
        phase = phase,
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _scalar(T_K, "temperature")
    P = _scalar(P_Pa, "pressure")
    P > 0.0 || throw(ArgumentError("pressure must be positive"))

    xv, mv, sv, ev, mw, K = _validate(
        T, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    props = _phase_properties(T, P, xv, mv, sv, ev, K, ph)
    props === nothing && return _failure_state(length(xv), ph)

    q = props.result
    daT = _temperature_derivative(T, props.rho, xv, mv, sv, ev, K)
    H = R * T * (-T * daT + q.Z - 1.0)
    S = R * (-T * daT - q.ares + log(q.Z))
    lp = props.lnphi
    mass_density = props.rho * dot(xv, mw) / 1000.0

    valid = all(isfinite, (props.rho, q.Z, q.ares, H, S, mass_density)) &&
            all(isfinite, lp)

    (
        rho_mol_m3 = props.rho,
        mass_density_kg_m3 = mass_density,
        rho_mass_kg_m3 = mass_density,
        Z = q.Z,
        Ares_J_mol = R * T * q.ares,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        lnphi = lp,
        phi = exp.(lp),
        phase = ph,
        converged = valid
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _scalar(T_K, "temperature")
    rho = _scalar(rho_mol_m3, "molar density")
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    xv0 = _vector(x, "composition")
    dummy = ones(length(xv0))
    xv, mv, sv, ev, _, K = _validate(
        T, xv0, m, sigma_A, epsilon_K, dummy, kij
    )

    q = _residual(T, rho, xv, mv, sv, ev, K)
    q === nothing &&
        throw(ArgumentError("density is outside the physical packing-fraction range"))

    (
        P_Pa = q.pressure,
        Z = q.Z,
        Ares_J_mol = R * T * q.ares,
        converged = isfinite(q.pressure) && isfinite(q.Z)
    )
end

function _bubble_at_pressure(T, P, xl, m, sigma, epsilon, K)
    liquid = _phase_properties(T, P, xl, m, sigma, epsilon, K, "liquid")
    liquid === nothing && return nothing

    y = copy(xl)
    inner = false

    for _ in 1:100
        vapor = _phase_properties(T, P, y, m, sigma, epsilon, K, "vapor")
        vapor === nothing && return nothing

        raw = xl .* exp.(clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0))
        sum(raw) > 0.0 || return nothing
        yn = raw ./ sum(raw)

        if maximum(abs.(yn .- y)) < 1.0e-9
            y = yn
            inner = true
            break
        end
        y = 0.5 .* (y .+ yn)
    end

    vapor = _phase_properties(T, P, y, m, sigma, epsilon, K, "vapor")
    vapor === nothing && return nothing

    raw = xl .* exp.(clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0))
    total = sum(raw)
    total > 0.0 || return nothing

    (
        residual = log(total),
        y = raw ./ total,
        rho_liquid = liquid.rho,
        rho_vapor = vapor.rho,
        inner = inner
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _scalar(T_K, "temperature")
    xl, mv, sv, ev, _, K = _validate(
        T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(q -> q > 0.0, xl) ||
        throw(ArgumentError("bubble-point composition must be strictly positive"))

    pressures = exp.(collect(range(log(10.0), log(1.0e9), length = 65)))
    previous = nothing
    bracket = nothing

    for P in pressures
        q = _bubble_at_pressure(T, P, xl, mv, sv, ev, K)
        q === nothing && continue

        if previous !== nothing &&
           ((previous.residual <= 0.0 && q.residual >= 0.0) ||
            (previous.residual >= 0.0 && q.residual <= 0.0))
            bracket = (previous.logP, log(P))
            break
        end

        previous = (logP = log(P), residual = q.residual)
    end

    bracket === nothing && return (
        P_Pa = NaN,
        y_vapor = copy(xl),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    lo, hi = bracket
    final = nothing

    for _ in 1:80
        mid = 0.5 * (lo + hi)
        q = _bubble_at_pressure(T, exp(mid), xl, mv, sv, ev, K)
        q === nothing && break
        final = q

        abs(q.residual) < 1.0e-9 && (lo = mid; hi = mid; break)

        lower = _bubble_at_pressure(T, exp(lo), xl, mv, sv, ev, K)
        lower === nothing && break

        if (lower.residual <= 0.0 && q.residual <= 0.0) ||
           (lower.residual >= 0.0 && q.residual >= 0.0)
            lo = mid
        else
            hi = mid
        end
    end

    final === nothing && return (
        P_Pa = NaN,
        y_vapor = copy(xl),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    P = exp(0.5 * (lo + hi))
    checked = _bubble_at_pressure(T, P, xl, mv, sv, ev, K)
    checked === nothing && (checked = final)

    (
        P_Pa = P,
        y_vapor = checked.y ./ sum(checked.y),
        rho_liquid_mol_m3 = checked.rho_liquid,
        rho_vapor_mol_m3 = checked.rho_vapor,
        converged = isfinite(checked.residual) &&
                    abs(checked.residual) < 1.0e-6
    )
end

end