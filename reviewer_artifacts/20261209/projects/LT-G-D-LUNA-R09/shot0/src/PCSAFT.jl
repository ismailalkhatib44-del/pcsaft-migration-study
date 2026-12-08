module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM_CUBED_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

const ACOEFF = [
     0.91056314451539  -0.30840169182720  -0.09061483509767
     0.63612814494991   0.18605311591713   0.45278428063920
     2.68613478913903  -2.50300472586548   0.59627007280101
   -26.5473624914884   21.4197936296668   -1.72418291311787
    97.7592087835073  -65.2558853303492   -4.13021125311661
  -159.591540865600   83.3186804808856   13.7766318697211
    91.2977740839123  -33.7469229297965   -8.67284703679646
]

const BCOEFF = [
      0.72409469413165   -0.57554980753450    0.09768831158356
      2.23827918609380    0.69950955214436   -0.25575749816100
     -4.00258494846342    3.89256733895307   -9.15585615297321
    -21.0035768158072   -17.2154716480158    20.6420759739321
     26.8556413631331   192.672264470249     -38.8044300520629
    206.551338408619   -161.826461648873      93.6267740778571
   -355.602356121079   -165.207693461017     -29.6669055852198
]

function _as_vector(value, name)
    result = value isa Number ? [Float64(value)] : Float64.(collect(value))
    isempty(result) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _composition(value)
    x = _as_vector(value, "x")
    all(v -> v >= 0.0, x) || throw(ArgumentError("composition entries must be nonnegative"))
    total = sum(x)
    total > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(total - 1.0) <= 1.0e-7 ||
        throw(ArgumentError("composition must be sum-normalized"))
    return x ./ total
end

function _kij_matrix(value, n)
    if value isa Number
        n == 2 || throw(ArgumentError("scalar kij is only supported for binary systems"))
        k = zeros(Float64, 2, 2)
        k[1, 2] = Float64(value)
        k[2, 1] = Float64(value)
        return k
    end

    k = Float64.(Array(value))
    size(k) == (n, n) || throw(ArgumentError("kij must be an n-by-n matrix"))
    all(isfinite, k) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(k[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in i+1:n
            abs(k[i, j] - k[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return k
end

function _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    mv = _as_vector(m, "m")
    sv = _as_vector(sigma_A, "sigma_A")
    ev = _as_vector(epsilon_K, "epsilon_K")
    mm = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
    n = length(mv)

    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mm) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("molar masses must be positive"))

    xv = _composition(x)
    length(xv) == n || throw(ArgumentError("x has the wrong length"))
    km = _kij_matrix(kij, n)

    return (x=xv, m=mv, sigma=sv, epsilon=ev, molar_mass=mm, kij=km, n=n)
end

function _diameters(T, sigma, epsilon)
    return [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
            for i in eachindex(sigma)]
end

function _chain_polynomial(coefficients, mbar, index)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar
    return coefficients[1, index] +
           q1 * coefficients[2, index] +
           q1 * q2 * coefficients[3, index]
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    n = length(m)
    CT = promote_type(typeof(T), typeof(rho_mol_m3), eltype(x))
    d = _diameters(T, sigma, epsilon)

    rho_A3 = rho_mol_m3 * NA / ANGSTROM_CUBED_PER_M3
    zeta = zeros(CT, 4)

    for q in 0:3
        zeta[q + 1] = rho_A3 * (pi / 6.0) *
                      sum(x[i] * m[i] * d[i]^q for i in 1:n)
    end

    eta = zeta[4]
    z0, z1, z2, z3 = zeta
    mbar = sum(x[i] * m[i] for i in 1:n)
    zms = 1.0 - eta

    gij = Matrix{CT}(undef, n, n)
    dgij = Matrix{CT}(undef, n, n)

    for i in 1:n
        for j in 1:n
            dij = d[i] * d[j] / (d[i] + d[j])
            gij[i, j] = 1.0 / zms +
                         3.0 * dij * z2 / zms^2 +
                         2.0 * (dij * z2)^2 / zms^3

            dgij[i, j] = 1.0 / zms^2 +
                         3.0 * dij * z2 * (1.0 + eta) / (eta * zms^3) +
                         (dij * z2 / zms^2)^2 * (4.0 + 2.0 * eta) / eta
        end
    end

    zhs = mbar * (
        z3 / zms +
        3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 * (3.0 - eta) / (z0 * zms^3)
    )

    zhc = zero(eta)
    for i in 1:n
        zhc += x[i] * (1.0 - m[i]) * eta / gij[i, i] * dgij[i, i]
    end

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
        (1.0 - mbar) * (20.0 * eta - 27.0 * eta^2 +
                         12.0 * eta^3 - 2.0 * eta^4) /
        (zms * (2.0 - eta))^2
    )

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
                         48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    )

    a = [_chain_polynomial(ACOEFF, mbar, j) for j in 1:7]
    b = [_chain_polynomial(BCOEFF, mbar, j) for j in 1:7]

    I1 = zero(eta)
    I2 = zero(eta)
    d_eta_etaI1 = zero(eta)
    d_eta_etaI2 = zero(eta)
    d2_eta_etaI1 = zero(eta)
    d2_eta_etaI2 = zero(eta)

    for j in 0:6
        I1 += a[j + 1] * eta^j
        I2 += b[j + 1] * eta^j
        d_eta_etaI1 += a[j + 1] * (j + 1) * eta^j
        d_eta_etaI2 += b[j + 1] * (j + 1) * eta^j
        if j > 0
            d2_eta_etaI1 += a[j + 1] * (j + 1) * j * eta^(j - 1)
            d2_eta_etaI2 += b[j + 1] * (j + 1) * j * eta^(j - 1)
        end
    end

    order1 = zero(eta)
    order2 = zero(eta)

    for i in 1:n
        for j in 1:n
            sigma_ij = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            term = sigma_ij^3 * epsilon_ij / T
            order1 += x[i] * x[j] * m[i] * m[j] * term
            order2 += x[i] * x[j] * m[i] * m[j] * term^2
        end
    end

    zdisp = -2.0 * pi * rho_A3 * order1 * d_eta_etaI1 -
            pi * rho_A3 * order2 * mbar *
            (c2 * I2 * eta + c1 * d_eta_etaI2)

    fhs = mbar / z0 * (
        3.0 * z1 * z2 / zms +
        z2^3 / (eta * zms^2) +
        (z2^3 / eta^2 - z0) * log(zms)
    )

    fhc = zero(eta)
    for i in 1:n
        fhc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    fdisp = -2.0 * pi * rho_A3 * order1 * I1 -
            pi * rho_A3 * order2 * mbar * c1 * I2

    return (
        ares=fhs + fhc + fdisp,
        Z=1.0 + zhs + zhc + zdisp,
        eta=eta,
        q3=(pi / 6.0) * sum(x[i] * m[i] * d[i]^3 for i in 1:n),
        gij=gij,
        dgij=dgij
    )
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij, target)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    if !isfinite(real(c.Z)) || !isfinite(real(c.eta))
        return NaN
    end
    return real(c.Z) * rho * R * T - target
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    q3 = (pi / 6.0) * sum(x[i] * m[i] * d[i]^3 for i in eachindex(m))
    q3 > 0.0 || return Float64[]

    rho_max = ETA_MAX * ANGSTROM_CUBED_PER_M3 / (NA * q3)
    rho_max > 0.0 || return Float64[]

    ideal_density = P / (R * T)
    lower = min(rho_max * 1.0e-8, max(1.0e-12, ideal_density * 1.0e-8))
    lower = max(lower, rho_max * 1.0e-14)
    upper = rho_max

    lower < upper || return Float64[]

    grid_count = 280
    grid = [exp(log(lower) + (j - 1) * (log(upper) - log(lower)) /
                (grid_count - 1)) for j in 1:grid_count]
    values = [_pressure_value(T, grid[j], x, m, sigma, epsilon, kij, P)
              for j in 1:grid_count]

    roots = Float64[]

    for j in 1:grid_count-1
        lo = grid[j]
        hi = grid[j + 1]
        flo = values[j]
        fhi = values[j + 1]

        if isfinite(flo) && abs(flo) <= max(1.0e-8, P * 1.0e-11)
            push!(roots, lo)
        end

        bracketed = isfinite(flo) && isfinite(fhi) &&
                    ((flo < 0.0 && fhi > 0.0) || (flo > 0.0 && fhi < 0.0))
        bracketed || continue

        for _ in 1:100
            mid = 0.5 * (lo + hi)
            fmid = _pressure_value(T, mid, x, m, sigma, epsilon, kij, P)
            if !isfinite(fmid)
                break
            end
            if abs(fmid) <= max(1.0e-8, P * 1.0e-11) ||
               abs(hi - lo) <= max(1.0e-10, mid * 1.0e-10)
                lo = mid
                hi = mid
                break
            end
            if (flo < 0.0 && fmid > 0.0) || (flo > 0.0 && fmid < 0.0)
                hi = mid
                fhi = fmid
            else
                lo = mid
                flo = fmid
            end
        end
        push!(roots, 0.5 * (lo + hi))
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > max(1.0e-7, root * 1.0e-6)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _choose_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best = first(roots)
    best_g = Inf
    for root in roots
        c = _core(T, root, x, m, sigma, epsilon, kij)
        if real(c.Z) > 0.0
            g = real(c.ares + c.Z - 1.0 - log(c.Z))
            if g < best_g
                best = root
                best_g = g
            end
        end
    end
    return best
end

function _state_result(T, rho, x, m, sigma, epsilon, molar_mass, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    z = real(c.Z)

    if !(isfinite(z) && z > 0.0 && real(c.eta) > 0.0 && real(c.eta) < ETA_MAX)
        return nothing
    end

    hstep = 1.0e-20
    partials = zeros(Float64, length(m))

    for k in eachindex(m)
        xc = complex.(x)
        xc[k] += im * hstep
        ac = _core(T, rho, xc, m, sigma, epsilon, kij).ares
        partials[k] = imag(ac) / hstep
    end

    at = _core(T + im * hstep, rho, x, m, sigma, epsilon, kij).ares
    da_dT = imag(at) / hstep

    ares = real(c.ares)
    composition_term = sum(x[i] * partials[i] for i in eachindex(m))
    lnphi = [
        ares + z - 1.0 + partials[i] - composition_term - log(z)
        for i in eachindex(m)
    ]

    phi = exp.(lnphi)
    s_dimensionless = -T * da_dT + ares + log(z)
    h_dimensionless = -T * da_dT + z - 1.0
    mean_mass = sum(x[i] * molar_mass[i] for i in eachindex(m))

    all(isfinite, lnphi) || return nothing

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=rho * mean_mass / 1000.0,
        Z=z,
        Ares_J_mol=R * T * ares,
        Hres_J_mol=R * T * h_dimensionless,
        Sres_J_mol_K=R * s_dimensionless,
        lnphi=lnphi,
        phi=phi,
        converged=true
    )
end

function _failure(n, phase="unknown")
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        phase=phase,
        converged=false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    P > 0.0 || throw(ArgumentError("P_Pa must be positive"))

    phase_name = phase isa Symbol ? String(phase) : String(phase)
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    p = _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    roots = _density_roots(T, P, p.x, p.m, p.sigma, p.epsilon, p.kij)
    rho = _choose_density(roots, phase_name, T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    rho === nothing && return _failure(p.n, phase_name)

    result = _state_result(T, rho, p.x, p.m, p.sigma, p.epsilon,
                           p.molar_mass, p.kij)
    result === nothing && return _failure(p.n, phase_name)

    return merge(result, (phase=phase_name,))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    rho > 0.0 || throw(ArgumentError("rho_mol_m3 must be positive"))

    p = _prepare(x, m, sigma_A, epsilon_K, fill(1.0, length(_as_vector(m, "m"))), kij)
    c = _core(T, rho, p.x, p.m, p.sigma, p.epsilon, p.kij)
    eta = real(c.eta)
    z = real(c.Z)
    ok = isfinite(z) && isfinite(eta) && eta > 0.0 && eta < ETA_MAX

    return (
        P_Pa=ok ? z * rho * R * T : NaN,
        Z=ok ? z : NaN,
        Ares_J_mol=ok ? R * T * real(c.ares) : NaN,
        converged=ok
    )
end

function _phase_state(T, P, x, p, phase)
    roots = _density_roots(T, P, x, p.m, p.sigma, p.epsilon, p.kij)
    rho = _choose_density(roots, phase, T, x, p.m, p.sigma, p.epsilon, p.kij)
    rho === nothing && return nothing
    return _state_result(T, rho, x, p.m, p.sigma, p.epsilon,
                         p.molar_mass, p.kij)
end

function _bubble_evaluation(T, logP, logit_y, xliq, p)
    P = exp(logP)
    y1 = logit_y >= 0.0 ? 1.0 / (1.0 + exp(-logit_y)) :
                          begin
                              e = exp(logit_y)
                              e / (1.0 + e)
                          end
    y = [y1, 1.0 - y1]

    liquid = _phase_state(T, P, xliq, p, "liquid")
    vapor = _phase_state(T, P, y, p, "vapor")
    liquid === nothing && return nothing
    vapor === nothing && return nothing

    residuals = [
        log(xliq[i]) + liquid.lnphi[i] -
        log(y[i]) - vapor.lnphi[i]
        for i in 1:2
    ]

    return (r=residuals, y=y, liquid=liquid, vapor=vapor, P=P)
end

function _bubble_failure()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

function _pure_bubble(T, component, p)
    m1 = [p.m[component]]
    s1 = [p.sigma[component]]
    e1 = [p.epsilon[component]]
    mm1 = [p.molar_mass[component]]
    x1 = [1.0]
    k1 = zeros(Float64, 1, 1)

    function residual(logP)
        P = exp(logP)
        roots = _density_roots(T, P, x1, m1, s1, e1, k1)
        length(roots) >= 2 || return nothing
        rv = first(roots)
        rl = last(roots)
        vapor = _state_result(T, rv, x1, m1, s1, e1, mm1, k1)
        liquid = _state_result(T, rl, x1, m1, s1, e1, mm1, k1)
        vapor === nothing && return nothing
        liquid === nothing && return nothing
        return (value=liquid.lnphi[1] - vapor.lnphi[1],
                rv=rv, rl=rl)
    end

    low = log(1.0e-2)
    high = log(1.0e12)
    count = 220
    previous_log = low
    previous = residual(previous_log)
    bracket = nothing

    for j in 2:count
        current_log = low + (j - 1) * (high - low) / (count - 1)
        current = residual(current_log)
        if previous !== nothing && current !== nothing
            if previous.value == 0.0 ||
               (previous.value < 0.0 && current.value > 0.0) ||
               (previous.value > 0.0 && current.value < 0.0)
                bracket = (previous_log, current_log)
                break
            end
        end
        previous_log = current_log
        previous = current
    end

    bracket === nothing && return _bubble_failure()
    lo, hi = bracket

    for _ in 1:90
        mid = 0.5 * (lo + hi)
        flo = residual(lo)
        fmid = residual(mid)
        flo === nothing && break
        fmid === nothing && break

        if abs(fmid.value) < 1.0e-8
            lo = mid
            hi = mid
            break
        end

        if (flo.value < 0.0 && fmid.value > 0.0) ||
           (flo.value > 0.0 && fmid.value < 0.0)
            hi = mid
        else
            lo = mid
        end
    end

    final = residual(0.5 * (lo + hi))
    final === nothing && return _bubble_failure()

    y = zeros(Float64, 2)
    y[component] = 1.0
    return (
        P_Pa=final.P,
        y_vapor=y,
        rho_liquid_mol_m3=final.rl,
        rho_vapor_mol_m3=final.rv,
        converged=true
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))

    p = _prepare(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    p.n == 2 || throw(ArgumentError("bubble_point requires a binary system"))
    xliq = p.x

    if xliq[1] <= 1.0e-12
        return _pure_bubble(T, 2, p)
    elseif xliq[2] <= 1.0e-12
        return _pure_bubble(T, 1, p)
    end

    starts = (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7,
              1.0e8, 1.0e9, 1.0e10, 1.0e11)

    for initial_pressure in starts
        u = log(initial_pressure)
        v = log(xliq[1] / xliq[2])
        current = _bubble_evaluation(T, u, v, xliq, p)
        current === nothing && continue

        for _ in 1:35
            norm_current = maximum(abs, current.r)
            norm_current < 1.0e-7 && return (
                P_Pa=current.P,
                y_vapor=current.y,
                rho_liquid_mol_m3=current.liquid.rho_mol_m3,
                rho_vapor_mol_m3=current.vapor.rho_mol_m3,
                converged=true
            )

            h = 2.0e-4
            rp = _bubble_evaluation(T, u + h, v, xliq, p)
            rm = _bubble_evaluation(T, u - h, v, xliq, p)
            sp = _bubble_evaluation(T, u, v + h, xliq, p)
            sm = _bubble_evaluation(T, u, v - h, xliq, p)

            if rp === nothing || rm === nothing || sp === nothing || sm === nothing
                break
            end

            j11 = (rp.r[1] - rm.r[1]) / (2.0 * h)
            j21 = (rp.r[2] - rm.r[2]) / (2.0 * h)
            j12 = (sp.r[1] - sm.r[1]) / (2.0 * h)
            j22 = (sp.r[2] - sm.r[2]) / (2.0 * h)

            determinant = j11 * j22 - j12 * j21
            abs(determinant) > 1.0e-12 || break

            du = (-j22 * current.r[1] + j12 * current.r[2]) / determinant
            dv = (j21 * current.r[1] - j11 * current.r[2]) / determinant

            du = clamp(du, -2.0, 2.0)
            dv = clamp(dv, -2.0, 2.0)

            accepted = false
            alpha = 1.0
            for _ in 1:12
                candidate = _bubble_evaluation(
                    T,
                    clamp(u + alpha * du, log(1.0e-3), log(1.0e12)),
                    clamp(v + alpha * dv, -40.0, 40.0),
                    xliq,
                    p
                )

                if candidate !== nothing &&
                   maximum(abs, candidate.r) < norm_current
                    u = clamp(u + alpha * du, log(1.0e-3), log(1.0e12))
                    v = clamp(v + alpha * dv, -40.0, 40.0)
                    current = candidate
                    accepted = true
                    break
                end
                alpha *= 0.5
            end

            accepted || break
        end
    end

    return _bubble_failure()
end

end