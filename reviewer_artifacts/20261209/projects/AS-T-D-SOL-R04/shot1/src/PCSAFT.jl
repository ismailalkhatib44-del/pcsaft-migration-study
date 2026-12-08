module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7404
const PI_CONST = 3.141592653589793238462643383279502884

# Rows are a0i, a1i, a2i; columns correspond to i = 0,...,6.
const A_COEFF = [
     0.9105631445      0.6361281449      2.6861347891    -26.547362491     97.759208784    -159.59154087      91.297774084;
    -0.3084016918      0.1860531159     -2.5030047259     21.419793629    -65.255885330      83.318680481    -33.746922930;
    -0.0906148351      0.4527842806      0.5962700728     -1.7241829131    -4.1302112531     13.776631870     -8.6728470368
]

# Rows are b0i, b1i, b2i; columns correspond to i = 0,...,6.
const B_COEFF = [
      0.7240946941      2.2382791861     -4.0025849485    -21.003576815     26.855641363     206.55133841    -355.60235612;
     -0.5755498075      0.6995095521      3.8925673390    -17.215471648    192.67226447     -161.82646165    -165.20769346;
      0.0976883116     -0.2557574982     -9.1558561530     20.642075974    -38.804430052      93.626774077    -29.666905585
]

_bad_core() = (
    valid = false,
    P = NaN,
    Z = NaN,
    ares = NaN,
    eta = NaN
)

function _prepare_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                         P_Pa = nothing,
                         rho_mol_m3 = nothing,
                         molar_mass_g_mol = nothing)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n ||
        throw(DimensionMismatch("m must have the same length as x"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as x"))

    all(isfinite, xv) ||
        throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))

    ndims(kij) == 2 ||
        throw(DimensionMismatch("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) ||
        throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    P = nothing
    if P_Pa !== nothing
        P = Float64(P_Pa)
        isfinite(P) && P > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end

    rho = nothing
    if rho_mol_m3 !== nothing
        rho = Float64(rho_mol_m3)
        isfinite(rho) && rho > 0.0 ||
            throw(ArgumentError("molar density must be finite and positive"))
    end

    M = nothing
    if molar_mass_g_mol !== nothing
        M = Float64.(collect(molar_mass_g_mol))
        length(M) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have the same length as x"))
        all(v -> isfinite(v) && v > 0.0, M) ||
            throw(ArgumentError("all molar masses must be finite and positive"))
    end

    return T, xv, mv, sv, ev, K, P, rho, M
end

function _diameters(T, sigma, epsilonK)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilonK ./ T))
end

function _core(T, rho_mol, x, m, sigma, epsilonK, kij)
    if !(isfinite(T) && T > 0.0 && isfinite(rho_mol) && rho_mol > 0.0)
        return _bad_core()
    end

    ncomp = length(x)
    d = _diameters(T, sigma, epsilonK)
    rho_number = rho_mol * AVOGADRO / ANGSTROM3_PER_M3

    moments = zeros(Float64, 4)
    for p in 0:3
        acc = 0.0
        for i in 1:ncomp
            acc += x[i] * m[i] * d[i]^p
        end
        moments[p + 1] = acc
    end

    if !all(isfinite, moments) || any(v -> v <= 0.0, moments)
        return _bad_core()
    end

    zeta = (PI_CONST / 6.0) .* rho_number .* moments
    z0, z1, z2, z3 = zeta
    eta = z3
    if !(isfinite(eta) && eta > 0.0 && eta < 0.999999)
        return _bad_core()
    end

    q = 1.0 - eta
    mbar = dot(x, m)
    if !(isfinite(mbar) && mbar > 0.0)
        return _bad_core()
    end

    Z_hs = eta / q +
           3.0 * z1 * z2 / (z0 * q^2) +
           z2^3 * (3.0 - eta) / (z0 * q^3)

    gii = zeros(Float64, ncomp)
    rho_dgii = zeros(Float64, ncomp)
    for i in 1:ncomp
        halfd = 0.5 * d[i]
        gii[i] = 1.0 / q +
                 halfd * 3.0 * z2 / q^2 +
                 halfd^2 * 2.0 * z2^2 / q^3
        rho_dgii[i] = eta / q^2 +
                      halfd * (3.0 * z2 / q^2 +
                               6.0 * z2 * eta / q^3) +
                      halfd^2 * (4.0 * z2^2 / q^3 +
                                 6.0 * z2^2 * eta / q^4)
    end

    if any(v -> !(isfinite(v) && v > 0.0), gii)
        return _bad_core()
    end

    Z_hc = mbar * Z_hs
    for i in 1:ncomp
        Z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (q^2 * (2.0 - eta)^2)
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3)
    )

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    for j in 1:7
        ai[j] = A_COEFF[1, j] + f1 * A_COEFF[2, j] + f2 * A_COEFF[3, j]
        bi[j] = B_COEFF[1, j] + f1 * B_COEFF[2, j] + f2 * B_COEFF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 1:7
        p = j - 1
        etap = eta^p
        I1 += ai[j] * etap
        I2 += bi[j] * etap
        detaI1 += ai[j] * (p + 1.0) * etap
        detaI2 += bi[j] * (p + 1.0) * etap
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp
        for j in 1:ncomp
            sigmaij = 0.5 * (sigma[i] + sigma[j])
            epsilonij = sqrt(epsilonK[i] * epsilonK[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
            reduced_epsilon = epsilonij / T
            mix1 += weight * reduced_epsilon
            mix2 += weight * reduced_epsilon^2
        end
    end

    Z_disp = -2.0 * PI_CONST * rho_number * detaI1 * mix1 -
             PI_CONST * rho_number * mbar *
             (C1 * detaI2 + C2 * eta * I2) * mix2
    Z = 1.0 + Z_hc + Z_disp

    a_hs = (
        3.0 * z1 * z2 / q +
        z2^3 / (eta * q^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    a_hc = mbar * a_hs
    for i in 1:ncomp
        a_hc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    a_disp = -2.0 * PI_CONST * rho_number * I1 * mix1 -
             PI_CONST * rho_number * mbar * C1 * I2 * mix2
    ares = a_hc + a_disp
    P = Z * R_GAS * T * rho_mol

    valid = all(isfinite, (P, Z, ares, eta))
    return (
        valid = valid,
        P = valid ? P : NaN,
        Z = valid ? Z : NaN,
        ares = valid ? ares : NaN,
        eta = valid ? eta : NaN
    )
end

function _ares_value(T, rho, x, m, sigma, epsilonK, kij)
    c = _core(T, rho, x, m, sigma, epsilonK, kij)
    return c.valid ? c.ares : NaN
end

function _temperature_derivative(T, rho, x, m, sigma, epsilonK, kij)
    h = max(1.0e-3, 1.0e-4 * T)
    if T <= 2.1 * h
        h = T / 5.0
    end
    fm2 = _ares_value(T - 2.0h, rho, x, m, sigma, epsilonK, kij)
    fm1 = _ares_value(T - h, rho, x, m, sigma, epsilonK, kij)
    fp1 = _ares_value(T + h, rho, x, m, sigma, epsilonK, kij)
    fp2 = _ares_value(T + 2.0h, rho, x, m, sigma, epsilonK, kij)
    if !all(isfinite, (fm2, fm1, fp1, fp2))
        return NaN
    end
    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
end

function _composition_derivatives(T, rho, x, m, sigma, epsilonK, kij)
    n = length(x)
    result = zeros(Float64, n)
    for k in 1:n
        h = 1.0e-5 * max(1.0, abs(x[k]))
        xm2 = copy(x)
        xm1 = copy(x)
        xp1 = copy(x)
        xp2 = copy(x)
        xm2[k] -= 2.0h
        xm1[k] -= h
        xp1[k] += h
        xp2[k] += 2.0h

        fm2 = _ares_value(T, rho, xm2, m, sigma, epsilonK, kij)
        fm1 = _ares_value(T, rho, xm1, m, sigma, epsilonK, kij)
        fp1 = _ares_value(T, rho, xp1, m, sigma, epsilonK, kij)
        fp2 = _ares_value(T, rho, xp2, m, sigma, epsilonK, kij)
        if !all(isfinite, (fm2, fm1, fp1, fp2))
            fill!(result, NaN)
            return result
        end
        result[k] = (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
    end
    return result
end

function _lnphi(T, rho, x, m, sigma, epsilonK, kij, core)
    if !core.valid || !(isfinite(core.Z) && core.Z > 0.0)
        return fill(NaN, length(x))
    end
    da_dx = _composition_derivatives(T, rho, x, m, sigma, epsilonK, kij)
    if !all(isfinite, da_dx)
        return fill(NaN, length(x))
    end
    common = dot(x, da_dx)
    mu_res = similar(da_dx)
    for k in eachindex(x)
        mu_res[k] = core.ares + (core.Z - 1.0) + da_dx[k] - common
    end
    return mu_res .- log(core.Z)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K, _, rho, _ =
        _prepare_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                        rho_mol_m3 = rho_mol_m3)
    c = _core(T, rho, xv, mv, sv, ev, K)
    ok = c.valid && c.eta < ETA_LIMIT && c.Z > 0.0
    if !ok
        return (P_Pa = NaN, Z = NaN, Ares_J_mol = NaN, converged = false)
    end
    return (
        P_Pa = c.P,
        Z = c.Z,
        Ares_J_mol = R_GAS * T * c.ares,
        converged = true
    )
end

function _refine_root(T, P, x, m, sigma, epsilonK, kij, alpha, lo, hi)
    flo = _core(T, lo / alpha, x, m, sigma, epsilonK, kij).P - P
    fhi = _core(T, hi / alpha, x, m, sigma, epsilonK, kij).P - P
    if !(isfinite(flo) && isfinite(fhi))
        return NaN
    end
    if flo == 0.0
        return lo / alpha
    elseif fhi == 0.0
        return hi / alpha
    elseif signbit(flo) == signbit(fhi)
        return NaN
    end

    left = lo
    right = hi
    for _ in 1:140
        mid = 0.5 * (left + right)
        fm = _core(T, mid / alpha, x, m, sigma, epsilonK, kij).P - P
        isfinite(fm) || return NaN
        if abs(fm) <= 1.0e-10 * max(P, 1.0) ||
           abs(right - left) <= 1.0e-12 * max(mid, 1.0e-14)
            return mid / alpha
        end
        if signbit(flo) != signbit(fm)
            right = mid
            fhi = fm
        else
            left = mid
            flo = fm
        end
    end
    return 0.5 * (left + right) / alpha
end

function _density_roots(T, P, x, m, sigma, epsilonK, kij)
    d = _diameters(T, sigma, epsilonK)
    sum3 = sum(x .* m .* d.^3)
    alpha = (PI_CONST / 6.0) * AVOGADRO / ANGSTROM3_PER_M3 * sum3
    if !(isfinite(alpha) && alpha > 0.0)
        return Float64[]
    end

    eta_ideal = alpha * P / (R_GAS * T)
    loglo = clamp(log10(max(eta_ideal, 1.0e-300)) - 5.0, -16.0, -4.0)
    etas = Float64[]
    append!(etas, 10.0 .^ collect(range(loglo, -3.0, length = 180)))
    append!(etas, collect(range(0.001, ETA_LIMIT, length = 520)))

    roots = Float64[]
    previous_eta = etas[1]
    previous_f = _core(T, previous_eta / alpha, x, m, sigma, epsilonK, kij).P - P

    for idx in 2:length(etas)
        eta = etas[idx]
        f = _core(T, eta / alpha, x, m, sigma, epsilonK, kij).P - P
        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, eta / alpha)
            elseif previous_f == 0.0
                push!(roots, previous_eta / alpha)
            elseif signbit(previous_f) != signbit(f)
                root = _refine_root(T, P, x, m, sigma, epsilonK, kij,
                                    alpha, previous_eta, eta)
                isfinite(root) && push!(roots, root)
            end
        end
        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-7 * max(root, unique_roots[end], 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false
    )
end

function _state_from_validated(T, P, x, m, sigma, epsilonK, M, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilonK, kij)
    isempty(roots) && return _failed_state(length(x))

    rho = if phase == :vapor
        first(roots)
    elseif phase == :liquid
        last(roots)
    else
        candidates = Float64[]
        for r in roots
            c = _core(T, r, x, m, sigma, epsilonK, kij)
            if c.valid && c.Z > 0.0
                push!(candidates, c.ares + c.Z - 1.0 - log(c.Z))
            else
                push!(candidates, Inf)
            end
        end
        roots[argmin(candidates)]
    end

    c = _core(T, rho, x, m, sigma, epsilonK, kij)
    if !c.valid || c.eta >= ETA_LIMIT || c.Z <= 0.0
        return _failed_state(length(x))
    end

    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilonK, kij)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilonK, kij, c)
    if !isfinite(dadt) || !all(isfinite, lnphi)
        return _failed_state(length(x))
    end

    Ares = R_GAS * T * c.ares
    Hres = R_GAS * T * (-T * dadt + c.Z - 1.0)
    Sres = -R_GAS * (c.ares + T * dadt)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    rho_mass = rho * dot(x, M) / 1000.0

    ok = all(isfinite, (rho, rho_mass, c.Z, Ares, Hres, Sres)) &&
         all(isfinite, phi)
    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho_mass,
        Z = c.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        converged = ok
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K, P, _, M =
        _prepare_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                        P_Pa = P_Pa,
                        molar_mass_g_mol = molar_mass_g_mol)

    phase_name = lowercase(string(phase))
    phase_symbol = if phase_name == "stable"
        :stable
    elseif phase_name == "vapor" || phase_name == "vapour" || phase_name == "v"
        :vapor
    elseif phase_name == "liquid" || phase_name == "l"
        :liquid
    else
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end

    return _state_from_validated(T, P, xv, mv, sv, ev, M, K, phase_symbol)
end

function _bubble_residual(T, P, x, m, sigma, epsilonK, M, kij, y0)
    liquid = _state_from_validated(T, P, x, m, sigma, epsilonK, M, kij, :liquid)
    liquid.converged ||
        return (ok = false, residual = NaN, y = copy(y0),
                liquid = liquid, vapor = _failed_state(2))

    y = max.(Float64.(y0), 0.0)
    sy = sum(y)
    y = sy > 0.0 ? y ./ sy : [0.5, 0.5]
    converged_y = false

    for _ in 1:100
        vapor = _state_from_validated(T, P, y, m, sigma, epsilonK, M, kij, :vapor)
        vapor.converged ||
            return (ok = false, residual = NaN, y = y,
                    liquid = liquid, vapor = vapor)

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -80.0, 80.0)
        Kvalues = exp.(logK)
        total = dot(x, Kvalues)
        if !(isfinite(total) && total > 0.0)
            return (ok = false, residual = NaN, y = y,
                    liquid = liquid, vapor = vapor)
        end
        ynew = x .* Kvalues ./ total
        delta = maximum(abs.(ynew .- y))
        y = 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
        if delta < 1.0e-10
            y = ynew ./ sum(ynew)
            converged_y = true
            break
        end
    end

    vapor = _state_from_validated(T, P, y, m, sigma, epsilonK, M, kij, :vapor)
    vapor.converged ||
        return (ok = false, residual = NaN, y = y,
                liquid = liquid, vapor = vapor)

    logK = clamp.(liquid.lnphi .- vapor.lnphi, -80.0, 80.0)
    Kvalues = exp.(logK)
    total = dot(x, Kvalues)
    yfinal = x .* Kvalues
    syfinal = sum(yfinal)
    if !(isfinite(total) && total > 0.0 && isfinite(syfinal) && syfinal > 0.0)
        return (ok = false, residual = NaN, y = y,
                liquid = liquid, vapor = vapor)
    end
    yfinal ./= syfinal

    distinct = liquid.rho_mol_m3 >
               vapor.rho_mol_m3 * (1.0 + 1.0e-7)
    ok = converged_y && distinct
    return (
        ok = ok,
        residual = ok ? log(total) : NaN,
        y = yfinal,
        liquid = liquid,
        vapor = vapor
    )
end

_failed_bubble() = (
    P_Pa = NaN,
    y_vapor = [NaN, NaN],
    rho_liquid_mol_m3 = NaN,
    rho_vapor_mol_m3 = NaN,
    converged = false
)

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K, _, _, M =
        _prepare_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                        molar_mass_g_mol = molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    d = _diameters(T, sv, ev)
    molecular_volume = AVOGADRO / ANGSTROM3_PER_M3 *
                       sum(x .* mv .* d.^3)
    if !(isfinite(molecular_volume) && molecular_volume > 0.0)
        return _failed_bubble()
    end
    pressure_scale = R_GAS * T / molecular_volume
    pressure_low = max(1.0e-2, pressure_scale * 1.0e-9)
    pressure_high = pressure_scale * 20.0
    if !(isfinite(pressure_high) && pressure_high > pressure_low)
        return _failed_bubble()
    end

    pressures = exp.(collect(range(log(pressure_low),
                                   log(pressure_high), length = 100)))
    yseed = copy(x)
    previous = nothing
    bracket = nothing
    best = nothing
    best_abs = Inf

    for P in pressures
        result = _bubble_residual(T, P, x, mv, sv, ev, M, K, yseed)
        if result.ok
            yseed = result.y
            magnitude = abs(result.residual)
            if magnitude < best_abs
                best_abs = magnitude
                best = (P = P, result = result)
            end
            if magnitude < 1.0e-9
                return (
                    P_Pa = P,
                    y_vapor = result.y ./ sum(result.y),
                    rho_liquid_mol_m3 = result.liquid.rho_mol_m3,
                    rho_vapor_mol_m3 = result.vapor.rho_mol_m3,
                    converged = true
                )
            end
            if previous !== nothing &&
               signbit(previous.result.residual) != signbit(result.residual)
                bracket = (low = previous.P, high = P,
                           low_result = previous.result,
                           high_result = result)
                break
            end
            previous = (P = P, result = result)
        end
    end

    if bracket === nothing
        if best !== nothing && best_abs < 1.0e-6
            r = best.result
            return (
                P_Pa = best.P,
                y_vapor = r.y ./ sum(r.y),
                rho_liquid_mol_m3 = r.liquid.rho_mol_m3,
                rho_vapor_mol_m3 = r.vapor.rho_mol_m3,
                converged = true
            )
        end
        return _failed_bubble()
    end

    loglow = log(bracket.low)
    loghigh = log(bracket.high)
    rlow = bracket.low_result
    rhigh = bracket.high_result
    finalP = NaN
    final_result = nothing

    for _ in 1:90
        logmid = 0.5 * (loglow + loghigh)
        Pmid = exp(logmid)
        ymid = 0.5 .* (rlow.y .+ rhigh.y)
        result = _bubble_residual(T, Pmid, x, mv, sv, ev, M, K, ymid)
        result.ok || return _failed_bubble()

        finalP = Pmid
        final_result = result
        if abs(result.residual) < 1.0e-9 ||
           abs(loghigh - loglow) < 1.0e-10
            break
        end

        if signbit(rlow.residual) != signbit(result.residual)
            loghigh = logmid
            rhigh = result
        else
            loglow = logmid
            rlow = result
        end
    end

    if final_result === nothing || !final_result.ok ||
       abs(final_result.residual) > 1.0e-6
        return _failed_bubble()
    end

    return (
        P_Pa = finalP,
        y_vapor = final_result.y ./ sum(final_result.y),
        rho_liquid_mol_m3 = final_result.liquid.rho_mol_m3,
        rho_vapor_mol_m3 = final_result.vapor.rho_mol_m3,
        converged = true
    )
end

end