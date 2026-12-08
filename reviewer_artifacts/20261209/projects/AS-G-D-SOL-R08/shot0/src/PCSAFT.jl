module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74045

const A0 = Float64[
    0.91056314451539,
    0.63612814494991,
    2.68613478913903,
   -26.5473624914884,
    97.7592087835073,
   -159.591540865600,
    91.2977740839123
]
const A1 = Float64[
   -0.30840169182720,
    0.18605311591713,
   -2.50300472586548,
    21.4197936296668,
   -65.2558853303492,
    83.3186804808856,
   -33.7469229297323
]
const A2 = Float64[
   -0.09061483509767,
    0.45278428063920,
    0.59627007280101,
   -1.72418291311787,
   -4.13021125311661,
    13.7766318697211,
   -8.67284703679646
]
const B0 = Float64[
    0.72409469413165,
    2.23827918609380,
   -4.00258494846342,
   -21.00357681484648,
    26.85564136266150,
    206.5513384066188,
   -355.6023561220795
]
const B1 = Float64[
   -0.57554980753450,
    0.69950955214436,
    3.89256733895307,
   -17.21547164777212,
    192.6722644652495,
   -161.8264616487648,
   -165.2076934555607
]
const B2 = Float64[
    0.09768831158356,
   -0.25575749816100,
   -9.15585615297321,
    20.64207597439724,
   -38.80443005206285,
    93.62677407701460,
   -29.66690558514725
]

function _float_vector(v, name::AbstractString)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain only finite values"))
    return a
end

function _composition(v)
    x = _float_vector(v, "composition")
    any(z -> z < 0.0, x) &&
        throw(ArgumentError("composition entries must be nonnegative"))
    s = sum(x)
    s > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    return x ./ s
end

function _kij_matrix(kij, n::Int)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain only finite values"))

    scale = max(1.0, maximum(abs, K))
    tol = 1.0e-12 * scale
    for i in 1:n
        abs(K[i, i]) <= tol ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (K[i, j] + K[j, i])
            v < 1.0 ||
                throw(ArgumentError("each off-diagonal kij must be less than one"))
            K[i, j] = v
            K[j, i] = v
        end
    end
    return K
end

function _prepare_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xx = _composition(x)
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    mm = _float_vector(m, "m")
    ss = _float_vector(sigma_A, "sigma_A")
    ee = _float_vector(epsilon_K, "epsilon_K")
    length(mm) == n || throw(DimensionMismatch("m and x lengths differ"))
    length(ss) == n || throw(DimensionMismatch("sigma_A and x lengths differ"))
    length(ee) == n || throw(DimensionMismatch("epsilon_K and x lengths differ"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("m values must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A values must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K values must be positive"))

    K = _kij_matrix(kij, n)
    return T, xx, mm, ss, ee, K
end

function _molar_masses(molar_mass_g_mol, n::Int)
    M = _float_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(M) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x lengths differ"))
    all(z -> z > 0.0, M) ||
        throw(ArgumentError("molar masses must be positive"))
    return M
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _eta_per_molar_density(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * AVOGADRO / ANGSTROM3_PER_M3 *
           sum(x .* m .* d.^3)
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return nothing
    end

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol * AVOGADRO / ANGSTROM3_PER_M3

    z0 = (pi / 6.0) * rho_number * sum(x .* m)
    z1 = (pi / 6.0) * rho_number * sum(x .* m .* d)
    z2 = (pi / 6.0) * rho_number * sum(x .* m .* d.^2)
    z3 = (pi / 6.0) * rho_number * sum(x .* m .* d.^3)
    eta = z3

    if !(isfinite(eta) && eta > 0.0 && eta < 0.999999)
        return nothing
    end

    zms = 1.0 - eta
    mbar = sum(x .* m)

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)
    gij = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        gij[i, j] = 1.0 / zms +
                    3.0 * dij[i, j] * z2 / zms^2 +
                    2.0 * (dij[i, j] * z2)^2 / zms^3
    end

    logzms = log1p(-eta)
    ahs = (
        3.0 * z1 * z2 / zms +
        z2^3 / (z3 * zms^2) +
        (z2^3 / z3^2 - z0) * logzms
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        ahc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    ac = Vector{Float64}(undef, 7)
    bc = Vector{Float64}(undef, 7)
    for k in 1:7
        ac[k] = A0[k] + q1 * A1[k] + q2 * A2[k]
        bc[k] = B0[k] + q1 * B1[k] + q2 * B2[k]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for k in 1:7
        power = k - 1
        ep = eta^power
        I1 += ac[k] * ep
        I2 += bc[k] * ep
        d_eta_I1 += k * ac[k] * ep
        d_eta_I2 += k * bc[k] * ep
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / zms^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (zms * (2.0 - eta))^2
    C1 = 1.0 / cden
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / zms^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (zms * (2.0 - eta))^3
    )

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        base = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += base * reduced_energy
        order2 += base * reduced_energy^2
    end

    adisp = -2.0 * pi * rho_number * I1 * order1 -
            pi * rho_number * mbar * C1 * I2 * order2
    ares = ahc + adisp

    Zhs = mbar * (
        eta / zms +
        3.0 * z1 * z2 / (z0 * zms^2) +
        z2^3 * (3.0 - eta) / (z0 * zms^3)
    )

    Zhc = 0.0
    for i in 1:n
        dg_deta =
            1.0 / zms^2 +
            3.0 * dij[i, i] * z2 * (1.0 + eta) /
            (eta * zms^3) +
            (dij[i, i] * z2 / zms^2)^2 *
            (4.0 + 2.0 * eta) / eta
        Zhc += x[i] * (1.0 - m[i]) * eta * dg_deta / gij[i, i]
    end

    Zdisp = -2.0 * pi * rho_number * d_eta_I1 * order1 -
            pi * rho_number * order2 * mbar *
            (C2 * I2 * eta + C1 * d_eta_I2)

    Z = 1.0 + Zhs + Zhc + Zdisp
    P = Z * rho_mol * R_GAS * T

    values = (ares, Z, P, eta, ahc, adisp)
    all(isfinite, values) || return nothing

    return (
        ares = ares,
        Z = Z,
        P = P,
        eta = eta,
        ahc = ahc,
        adisp = adisp
    )
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(max(1.0e-5, 1.0e-4 * T), 0.24 * T)
    cmm = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    cm = _core(T - h, rho, x, m, sigma, epsilon, kij)
    cp = _core(T + h, rho, x, m, sigma, epsilon, kij)
    cpp = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij)
    if cmm === nothing || cm === nothing || cp === nothing || cpp === nothing
        return NaN
    end
    return (-cpp.ares + 8.0 * cp.ares - 8.0 * cm.ares + cmm.ares) /
           (12.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    c0 = _core(T, rho, x, m, sigma, epsilon, kij)
    if c0 === nothing || !(c0.Z > 0.0)
        return fill(NaN, length(x))
    end

    if length(x) == 1
        return [c0.ares + c0.Z - 1.0 - log(c0.Z)]
    end

    V = 1.0 / rho
    n0 = copy(x)

    function total_residual(nvec)
        any(v -> v < 0.0, nvec) && return NaN
        nt = sum(nvec)
        nt > 0.0 || return NaN
        xx = nvec ./ nt
        cc = _core(T, nt / V, xx, m, sigma, epsilon, kij)
        cc === nothing && return NaN
        return nt * cc.ares
    end

    f0 = total_residual(n0)
    mu = Vector{Float64}(undef, length(x))
    h = 1.0e-5

    for i in eachindex(x)
        if n0[i] > 2.1h
            nm2 = copy(n0)
            nm1 = copy(n0)
            np1 = copy(n0)
            np2 = copy(n0)
            nm2[i] -= 2.0h
            nm1[i] -= h
            np1[i] += h
            np2[i] += 2.0h
            fm2 = total_residual(nm2)
            fm1 = total_residual(nm1)
            fp1 = total_residual(np1)
            fp2 = total_residual(np2)
            mu[i] = (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
        else
            fp = Vector{Float64}(undef, 4)
            for k in 1:4
                nk = copy(n0)
                nk[i] += k * h
                fp[k] = total_residual(nk)
            end
            mu[i] = (-25.0 * f0 + 48.0 * fp[1] - 36.0 * fp[2] +
                     16.0 * fp[3] - 3.0 * fp[4]) / (12.0h)
        end
    end

    all(isfinite, mu) || return fill(NaN, length(x))
    return mu .- log(c0.Z)
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij, eta_factor)
    rho = eta / eta_factor
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c === nothing && return NaN
    return c.P
end

function _bisect_eta(T, Ptarget, x, m, sigma, epsilon, kij,
                     eta_factor, lo, hi, flo, fhi)
    pressure_tol = max(1.0e-5, 1.0e-10 * Ptarget)
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(
            T, mid, x, m, sigma, epsilon, kij, eta_factor
        ) - Ptarget
        isfinite(fm) || return NaN
        if abs(fm) <= pressure_tol ||
           (hi - lo) <= 2.0e-13 * max(1.0, mid)
            return mid
        end
        if signbit(flo) != signbit(fm)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    eta_factor = _eta_per_molar_density(T, x, m, sigma, epsilon)
    if !(isfinite(eta_factor) && eta_factor > 0.0)
        return Float64[]
    end

    etas = Float64[]
    append!(etas, exp.(range(log(1.0e-12), log(1.0e-3), length = 80)))
    append!(etas, range(1.0e-3, ETA_LIMIT, length = 220))
    sort!(etas)
    unique!(etas)

    roots_eta = Float64[]
    pressure_tol = max(1.0e-5, 1.0e-10 * Ptarget)

    prev_eta = etas[1]
    prev_f = _pressure_at_eta(
        T, prev_eta, x, m, sigma, epsilon, kij, eta_factor
    ) - Ptarget
    if isfinite(prev_f) && abs(prev_f) <= pressure_tol
        push!(roots_eta, prev_eta)
    end

    for idx in 2:length(etas)
        eta = etas[idx]
        f = _pressure_at_eta(
            T, eta, x, m, sigma, epsilon, kij, eta_factor
        ) - Ptarget

        if isfinite(f)
            if abs(f) <= pressure_tol
                push!(roots_eta, eta)
            elseif isfinite(prev_f) && signbit(prev_f) != signbit(f)
                root = _bisect_eta(
                    T, Ptarget, x, m, sigma, epsilon, kij,
                    eta_factor, prev_eta, eta, prev_f, f
                )
                isfinite(root) && push!(roots_eta, root)
            end
        end
        prev_eta = eta
        prev_f = f
    end

    sort!(roots_eta)
    deduped = Float64[]
    for eta in roots_eta
        if isempty(deduped) ||
           abs(eta - deduped[end]) > 1.0e-7 * max(eta, deduped[end], 1.0e-10)
            push!(deduped, eta)
        end
    end
    return deduped ./ eta_factor
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, K =
        _prepare_common(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    c = _core(T, rho, xx, mm, ss, ee, K)
    if c === nothing
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )
    end

    ok = c.eta < ETA_LIMIT &&
         isfinite(c.P) && isfinite(c.Z) && isfinite(c.ares)
    return (
        P_Pa = c.P,
        Z = c.Z,
        Ares_J_mol = R_GAS * T * c.ares,
        converged = ok
    )
end

function _failed_state(n::Int)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = fill(NaN, n),
        lnphi = fill(NaN, n),
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, K =
        _prepare_common(T_K, x, m, sigma_A, epsilon_K, kij)
    M = _molar_masses(molar_mass_g_mol, length(xx))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P, xx, mm, ss, ee, K)
    isempty(roots) && return _failed_state(length(xx))

    rho = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        scores = Float64[]
        for r in roots
            c = _core(T, r, xx, mm, ss, ee, K)
            if c === nothing || !(c.Z > 0.0)
                push!(scores, Inf)
            else
                push!(scores, c.ares + c.Z - 1.0 - log(c.Z))
            end
        end
        all(isinf, scores) && return _failed_state(length(xx))
        roots[argmin(scores)]
    end

    c = _core(T, rho, xx, mm, ss, ee, K)
    c === nothing && return _failed_state(length(xx))

    dadt = _temperature_derivative(T, rho, xx, mm, ss, ee, K)
    lnphi = _lnphi(T, rho, xx, mm, ss, ee, K)
    phi = exp.(lnphi)

    Ares = R_GAS * T * c.ares
    Hres = R_GAS * T * (-T * dadt + c.Z - 1.0)

    # This is the fixed-density residual entropy associated with Ares.
    # It is the convention used by the supplied public reference rows.
    Sres = R_GAS * (-c.ares - T * dadt)

    rho_mass = rho * sum(xx .* M) / 1000.0
    pressure_error = abs(c.P - P) / max(P, 1.0)
    ok = c.eta < ETA_LIMIT &&
         pressure_error <= 2.0e-8 &&
         isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
         all(isfinite, lnphi) && all(isfinite, phi)

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho_mass,
        Z = c.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        phi = phi,
        lnphi = lnphi,
        converged = ok
    )
end

function _pure_delta(T, P, m, sigma, epsilon)
    x = [1.0]
    mm = [m]
    ss = [sigma]
    ee = [epsilon]
    K = zeros(1, 1)
    roots = _density_roots(T, P, x, mm, ss, ee, K)
    length(roots) >= 2 || return nothing

    rho_v = first(roots)
    rho_l = last(roots)
    rho_l > 1.0001 * rho_v || return nothing

    cv = _core(T, rho_v, x, mm, ss, ee, K)
    cl = _core(T, rho_l, x, mm, ss, ee, K)
    (cv === nothing || cl === nothing || cv.Z <= 0.0 || cl.Z <= 0.0) &&
        return nothing

    lnphi_v = cv.ares + cv.Z - 1.0 - log(cv.Z)
    lnphi_l = cl.ares + cl.Z - 1.0 - log(cl.Z)
    return (
        delta = lnphi_l - lnphi_v,
        rho_l = rho_l,
        rho_v = rho_v
    )
end

function _pure_saturation(T, m, sigma, epsilon)
    qgrid = collect(range(log(0.1), log(1.0e9), length = 90))
    valid = NamedTuple[]
    best = nothing

    for q in qgrid
        P = exp(q)
        r = _pure_delta(T, P, m, sigma, epsilon)
        r === nothing && continue
        item = (q = q, delta = r.delta, rho_l = r.rho_l, rho_v = r.rho_v)
        push!(valid, item)
        if best === nothing || abs(item.delta) < abs(best.delta)
            best = item
        end
    end

    for idx in 2:length(valid)
        left = valid[idx - 1]
        right = valid[idx]
        if signbit(left.delta) == signbit(right.delta)
            continue
        end

        for _ in 1:70
            qmid = 0.5 * (left.q + right.q)
            r = _pure_delta(T, exp(qmid), m, sigma, epsilon)
            r === nothing && break
            mid = (
                q = qmid,
                delta = r.delta,
                rho_l = r.rho_l,
                rho_v = r.rho_v
            )
            if best === nothing || abs(mid.delta) < abs(best.delta)
                best = mid
            end
            if abs(mid.delta) < 1.0e-9 || abs(right.q - left.q) < 1.0e-10
                return (
                    P = exp(mid.q),
                    rho_l = mid.rho_l,
                    rho_v = mid.rho_v
                )
            end
            if signbit(left.delta) != signbit(mid.delta)
                right = mid
            else
                left = mid
            end
        end
    end

    if best !== nothing && abs(best.delta) < 1.0e-6
        return (P = exp(best.q), rho_l = best.rho_l, rho_v = best.rho_v)
    end
    return nothing
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij, y_initial)
    roots_l = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots_l) && return nothing
    rho_l = last(roots_l)

    lnphi_l = _lnphi(T, rho_l, x, m, sigma, epsilon, kij)
    all(isfinite, lnphi_l) || return nothing

    y = clamp.(copy(y_initial), 1.0e-12, 1.0)
    y ./= sum(y)
    last_s = NaN
    rho_v = NaN

    for _ in 1:50
        roots_v = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(roots_v) && return nothing
        rho_v = first(roots_v)
        rho_l > 1.0001 * rho_v || return nothing

        lnphi_v = _lnphi(T, rho_v, y, m, sigma, epsilon, kij)
        all(isfinite, lnphi_v) || return nothing

        logK = clamp.(lnphi_l .- lnphi_v, -100.0, 100.0)
        weights = x .* exp.(logK)
        s = sum(weights)
        isfinite(s) && s > 0.0 || return nothing
        y_new = weights ./ s

        if maximum(abs.(y_new .- y)) < 2.0e-10
            y = y_new
            last_s = s
            break
        end
        y = 0.5 .* y .+ 0.5 .* y_new
        y ./= sum(y)
        last_s = s
    end

    isfinite(last_s) || return nothing

    roots_v = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(roots_v) && return nothing
    rho_v = first(roots_v)
    rho_l > 1.0001 * rho_v || return nothing

    lnphi_v = _lnphi(T, rho_v, y, m, sigma, epsilon, kij)
    all(isfinite, lnphi_v) || return nothing
    weights = x .* exp.(clamp.(lnphi_l .- lnphi_v, -100.0, 100.0))
    s = sum(weights)
    isfinite(s) && s > 0.0 || return nothing
    y_final = weights ./ s

    return (
        F = log(s),
        y = y_final,
        rho_l = rho_l,
        rho_v = rho_v
    )
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, K =
        _prepare_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _molar_masses(molar_mass_g_mol, 2)

    if x[1] <= 1.0e-14 || x[2] <= 1.0e-14
        i = x[1] > x[2] ? 1 : 2
        sat = _pure_saturation(T, mm[i], ss[i], ee[i])
        sat === nothing && return _failed_bubble()
        return (
            P_Pa = sat.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = sat.rho_l,
            rho_vapor_mol_m3 = sat.rho_v,
            converged = true
        )
    end

    psat = fill(NaN, 2)
    for i in 1:2
        sat = _pure_saturation(T, mm[i], ss[i], ee[i])
        sat === nothing || (psat[i] = sat.P)
    end

    Pideal = 0.0
    for i in 1:2
        isfinite(psat[i]) && (Pideal += x[i] * psat[i])
    end

    y0 = copy(x)
    if Pideal > 0.0
        for i in 1:2
            if isfinite(psat[i])
                y0[i] = x[i] * psat[i] / Pideal
            else
                y0[i] = 1.0e-6
            end
        end
        y0 = clamp.(y0, 1.0e-8, 1.0)
        y0 ./= sum(y0)
    end

    qgrid = collect(range(log(0.1), log(1.0e9), length = 52))
    if isfinite(Pideal) && Pideal > 0.1 && Pideal < 1.0e9
        push!(qgrid, log(Pideal))
    end
    sort!(qgrid)
    unique!(qgrid)

    valid = NamedTuple[]
    best = nothing
    yseed = y0

    for q in qgrid
        r = _bubble_at_pressure(T, exp(q), x, mm, ss, ee, K, yseed)
        if r === nothing
            r = _bubble_at_pressure(T, exp(q), x, mm, ss, ee, K, x)
        end
        r === nothing && continue

        item = (
            q = q,
            F = r.F,
            y = r.y,
            rho_l = r.rho_l,
            rho_v = r.rho_v
        )
        push!(valid, item)
        yseed = item.y
        if best === nothing || abs(item.F) < abs(best.F)
            best = item
        end
        if abs(item.F) < 1.0e-8
            return (
                P_Pa = exp(item.q),
                y_vapor = item.y,
                rho_liquid_mol_m3 = item.rho_l,
                rho_vapor_mol_m3 = item.rho_v,
                converged = true
            )
        end
    end

    for idx in 2:length(valid)
        left = valid[idx - 1]
        right = valid[idx]
        if signbit(left.F) == signbit(right.F)
            continue
        end

        for _ in 1:70
            qmid = 0.5 * (left.q + right.q)
            ymid = 0.5 .* (left.y .+ right.y)
            ymid ./= sum(ymid)
            r = _bubble_at_pressure(
                T, exp(qmid), x, mm, ss, ee, K, ymid
            )
            if r === nothing
                r = _bubble_at_pressure(
                    T, exp(qmid), x, mm, ss, ee, K, left.y
                )
            end
            r === nothing && break

            mid = (
                q = qmid,
                F = r.F,
                y = r.y,
                rho_l = r.rho_l,
                rho_v = r.rho_v
            )
            if best === nothing || abs(mid.F) < abs(best.F)
                best = mid
            end
            if abs(mid.F) < 1.0e-8 || abs(right.q - left.q) < 1.0e-10
                return (
                    P_Pa = exp(mid.q),
                    y_vapor = mid.y,
                    rho_liquid_mol_m3 = mid.rho_l,
                    rho_vapor_mol_m3 = mid.rho_v,
                    converged = abs(mid.F) < 1.0e-6
                )
            end

            if signbit(left.F) != signbit(mid.F)
                right = mid
            else
                left = mid
            end
        end
    end

    if best === nothing
        return _failed_bubble()
    end
    return (
        P_Pa = exp(best.q),
        y_vapor = best.y,
        rho_liquid_mol_m3 = best.rho_l,
        rho_vapor_mol_m3 = best.rho_v,
        converged = abs(best.F) < 1.0e-6
    )
end

end