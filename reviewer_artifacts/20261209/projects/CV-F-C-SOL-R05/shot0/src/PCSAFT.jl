module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, selfcheck

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7404

const A0 = (
     0.9105631445,   0.6361281449,   2.6861347891,
   -26.547362491,   97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,  -2.5030047259,
    21.419793629,  -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,   0.5962700728,
    -1.7241829131,  -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,  -4.0025849485,
   -21.003576815,   26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,   3.8925673390,
   -17.215471648,  192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,  -9.1558561530,
    20.642075974,  -38.804430052,   93.626774077,
   -29.666905585
)

_nan_state(n::Int) = (
    rho_mol_m3 = NaN,
    Z = NaN,
    Ares_J_mol = NaN,
    Hres_J_mol = NaN,
    Sres_J_mol_K = NaN,
    lnphi = fill(NaN, n),
    phi = fill(NaN, n),
    converged = false
)

function _normalize_composition(x)
    xv = Float64.(collect(x))
    isempty(xv) && throw(ArgumentError("composition must not be empty"))
    all(isfinite, xv) || throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx
    return xv
end

function _validate_model(T, x, m, sigma, epsilon, kij)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive and finite"))
    xv = _normalize_composition(x)
    n = length(xv)
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    length(mv) == n || throw(DimensionMismatch("m and x must have the same length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have the same length"))
    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive and finite"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive and finite"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive and finite"))

    km = Matrix{Float64}(kij)
    size(km) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, km) || throw(ArgumentError("kij contains a non-finite value"))
    for i in 1:n
        abs(km[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            abs(km[i, j] - km[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return xv, mv, sv, ev, km
end

function _validate_molar_masses(molar_mass, n)
    mm = Float64.(collect(molar_mass))
    length(mm) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have the same length"))
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("all molar masses must be positive and finite"))
    return mm
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _moments(rho_number_A3, x, m, d)
    prefactor = (pi / 6.0) * rho_number_A3
    z0 = prefactor * sum(x .* m)
    z1 = prefactor * sum(x .* m .* d)
    z2 = prefactor * sum(x .* m .* d .^ 2)
    z3 = prefactor * sum(x .* m .* d .^ 3)
    return z0, z1, z2, z3
end

function _chain_coefficients(mbar)
    u = (mbar - 1.0) / mbar
    v = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = ntuple(i -> A0[i] + u * A1[i] + v * A2[i], 7)
    b = ntuple(i -> B0[i] + u * B1[i] + v * B2[i], 7)
    return a, b
end

function _polyvalue(coefficients, eta)
    value = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        value = muladd(value, eta, coefficients[i])
    end
    return value
end

function _ares_raw(T, rho_mol_m3, x, m, sigma, epsilon, kij; dilute_scale=true)
    rho_mol_m3 >= 0.0 || return NaN
    rho_mol_m3 == 0.0 && return 0.0

    rho_number = rho_mol_m3 * N_A / ANGSTROM3_PER_M3
    d = _diameters(T, sigma, epsilon)
    z0, z1, z2, eta = _moments(rho_number, x, m, d)

    eta > 0.0 && eta < ETA_LIMIT || return NaN

    # The exact BMCSL expression contains cancellations as density approaches
    # zero. Below this threshold the first-density-order continuation is both
    # numerically stable and asymptotically correct.
    if dilute_scale && eta < 1.0e-6
        scale = 2.0e-6 / eta
        reference = _ares_raw(
            T, rho_mol_m3 * scale, x, m, sigma, epsilon, kij;
            dilute_scale=false
        )
        return reference / scale
    end

    one_minus_eta = 1.0 - eta
    ahs_numerator =
        3.0 * z1 * z2 / one_minus_eta +
        z2^3 / (eta * one_minus_eta^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ahs = ahs_numerator / z0

    chain = 0.0
    for i in eachindex(x)
        ratio = 0.5 * d[i]
        gii =
            1.0 / one_minus_eta +
            ratio * 3.0 * z2 / one_minus_eta^2 +
            ratio^2 * 2.0 * z2^2 / one_minus_eta^3
        gii > 0.0 || return NaN
        chain += x[i] * (m[i] - 1.0) * log(gii)
    end
    mbar = sum(x .* m)
    ahc = mbar * ahs - chain

    mix1 = 0.0
    mix2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_over_T =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsilonij_over_T
        mix2 += weight * epsilonij_over_T^2
    end

    acoef, bcoef = _chain_coefficients(mbar)
    I1 = _polyvalue(acoef, eta)
    I2 = _polyvalue(bcoef, eta)

    cden =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((one_minus_eta * (2.0 - eta))^2)
    C1 = 1.0 / cden

    adisp =
        -2.0 * pi * rho_number * I1 * mix1 -
        pi * rho_number * mbar * C1 * I2 * mix2

    return ahc + adisp
end

function _rho_upper(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    segment_volume = sum(x .* m .* d .^ 3)
    number_density = (6.0 / pi) * ETA_LIMIT / segment_volume
    return number_density * ANGSTROM3_PER_M3 / N_A
end

function _density_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(2.0e-5 * rho, 1.0e-8)
    if rho - 2.0 * h > 0.0
        fm2 = _ares_raw(T, rho - 2.0h, x, m, sigma, epsilon, kij)
        fm1 = _ares_raw(T, rho - h, x, m, sigma, epsilon, kij)
        fp1 = _ares_raw(T, rho + h, x, m, sigma, epsilon, kij)
        fp2 = _ares_raw(T, rho + 2.0h, x, m, sigma, epsilon, kij)
        return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
    else
        f0 = _ares_raw(T, rho, x, m, sigma, epsilon, kij)
        f1 = _ares_raw(T, rho + h, x, m, sigma, epsilon, kij)
        f2 = _ares_raw(T, rho + 2.0h, x, m, sigma, epsilon, kij)
        return (-3.0f0 + 4.0f1 - f2) / (2.0h)
    end
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(2.0e-4 * T, 1.0e-3)
    h = min(h, 0.2T)
    fm2 = _ares_raw(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_raw(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_raw(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_raw(T + 2.0h, rho, x, m, sigma, epsilon, kij)
    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return (P=0.0, Z=1.0, ares=0.0, ok=true)
    ares = _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    isfinite(ares) || return (P=NaN, Z=NaN, ares=NaN, ok=false)
    derivative = _density_derivative(T, rho, x, m, sigma, epsilon, kij)
    Z = 1.0 + rho * derivative
    P = rho * R * T * Z
    ok = isfinite(P) && isfinite(Z) && Z > 0.0
    return (P=P, Z=Z, ares=ares, ok=ok)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))
    xv, mv, sv, ev, km = _validate_model(
        Float64(T_K), x, m, sigma_A, epsilon_K, kij
    )
    result = _pressure_raw(Float64(T_K), Float64(rho_mol_m3), xv, mv, sv, ev, km)
    return (
        P_Pa = result.P,
        Z = result.Z,
        Ares_J_mol = result.ares * R * Float64(T_K),
        converged = result.ok
    )
end

function _bisect_density(T, Ptarget, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_raw(T, lo, x, m, sigma, epsilon, kij).P - Ptarget
    fhi = _pressure_raw(T, hi, x, m, sigma, epsilon, kij).P - Ptarget
    isfinite(flo) && isfinite(fhi) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) == signbit(fhi) && return NaN

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_raw(T, mid, x, m, sigma, epsilon, kij).P - Ptarget
        isfinite(fm) || return NaN
        if abs(fm) <= max(1.0e-8 * Ptarget, 1.0e-3) ||
           (hi - lo) <= 1.0e-10 * max(mid, 1.0)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    upper = _rho_upper(T, x, m, sigma, epsilon) * 0.999
    ideal = Ptarget / (R * T)
    lower = max(min(ideal, upper) * 1.0e-8, 1.0e-10)
    lower < upper || return Float64[]

    count = 520
    loglo = log(lower)
    loghi = log(upper)
    roots = Float64[]

    previous_rho = lower
    previous_f = _pressure_raw(
        T, previous_rho, x, m, sigma, epsilon, kij
    ).P - Ptarget

    for q in 1:count
        rho = exp(loglo + (loghi - loglo) * q / count)
        current_f = _pressure_raw(T, rho, x, m, sigma, epsilon, kij).P - Ptarget
        if isfinite(previous_f) && isfinite(current_f)
            if current_f == 0.0
                push!(roots, rho)
            elseif signbit(previous_f) != signbit(current_f)
                root = _bisect_density(
                    T, Ptarget, previous_rho, rho, x, m, sigma, epsilon, kij
                )
                isfinite(root) && push!(roots, root)
            end
        end
        previous_rho = rho
        previous_f = current_f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-6 * max(root, 1.0)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _choose_density(T, P, phase, x, m, sigma, epsilon, kij)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = roots[1]
        best_g = Inf
        for rho in roots
            p = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
            if p.ok && p.Z > 0.0
                gres = p.ares + p.Z - 1.0 - log(p.Z)
                if gres < best_g
                    best_g = gres
                    best = rho
                end
            end
        end
        return best
    else
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end
end

function _residual_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    base_amounts = copy(x)

    function extensive_ares(amounts)
        ntotal = sum(amounts)
        ntotal > 0.0 || return NaN
        any(v -> v < 0.0, amounts) && return NaN
        composition = amounts ./ ntotal
        shifted_rho = rho * ntotal
        return ntotal * _ares_raw(
            T, shifted_rho, composition, m, sigma, epsilon, kij
        )
    end

    f0 = extensive_ares(base_amounts)
    mu = zeros(ncomp)
    for k in 1:ncomp
        h = 2.0e-6
        if base_amounts[k] > 2.0h
            plus = copy(base_amounts)
            minus = copy(base_amounts)
            plus[k] += h
            minus[k] -= h
            mu[k] = (extensive_ares(plus) - extensive_ares(minus)) / (2.0h)
        else
            plus1 = copy(base_amounts)
            plus2 = copy(base_amounts)
            plus1[k] += h
            plus2[k] += 2.0h
            mu[k] =
                (-3.0f0 + 4.0extensive_ares(plus1) - extensive_ares(plus2)) /
                (2.0h)
        end
    end
    return mu
end

function _lnphi_at_density(T, rho, x, m, sigma, epsilon, kij)
    p = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    p.ok || return fill(NaN, length(x))
    mu = _residual_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    return mu .- log(p.Z)
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 || throw(ArgumentError("P_Pa must be positive and finite"))

    xv, mv, sv, ev, km = _validate_model(T, x, m, sigma_A, epsilon_K, kij)
    _validate_molar_masses(molar_mass_g_mol, length(xv))
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = _choose_density(T, P, phase_name, xv, mv, sv, ev, km)
    isfinite(rho) || return _nan_state(length(xv))

    pressure = _pressure_raw(T, rho, xv, mv, sv, ev, km)
    pressure.ok || return _nan_state(length(xv))

    da_dT = _temperature_derivative(T, rho, xv, mv, sv, ev, km)
    isfinite(da_dT) || return _nan_state(length(xv))

    ares_J = R * T * pressure.ares
    hres_J = R * T * (-T * da_dT + pressure.Z - 1.0)
    # Residual entropy uses the conventional same-density ideal-gas reference.
    sres_J_K = R * (-T * da_dT - pressure.ares)
    lnphi = _lnphi_at_density(T, rho, xv, mv, sv, ev, km)
    valid_phi = all(isfinite, lnphi)
    phi = valid_phi ? exp.(lnphi) : fill(NaN, length(xv))
    pressure_error = abs(pressure.P - P) / P

    return (
        rho_mol_m3 = rho,
        Z = pressure.Z,
        Ares_J_mol = ares_J,
        Hres_J_mol = hres_J,
        Sres_J_mol_K = sres_J_K,
        lnphi = lnphi,
        phi = phi,
        converged = valid_phi && pressure_error < 2.0e-7
    )
end

function _pure_saturation_pressure(T, m, sigma, epsilon)
    x = [1.0]
    mv = [m]
    sv = [sigma]
    ev = [epsilon]
    kij = zeros(1, 1)

    previous_P = NaN
    previous_delta = NaN
    lower_logP = log(1.0)
    upper_logP = log(1.0e9)

    for q in 0:150
        P = exp(lower_logP + (upper_logP - lower_logP) * q / 150)
        roots = _density_roots(T, P, x, mv, sv, ev, kij)
        if length(roots) >= 2
            vapor = first(roots)
            liquid = last(roots)
            pv = _pressure_raw(T, vapor, x, mv, sv, ev, kij)
            pl = _pressure_raw(T, liquid, x, mv, sv, ev, kij)
            delta =
                (pl.ares + pl.Z - 1.0 - log(pl.Z)) -
                (pv.ares + pv.Z - 1.0 - log(pv.Z))

            if isfinite(previous_delta) && signbit(delta) != signbit(previous_delta)
                lo = previous_P
                hi = P
                flo = previous_delta
                for _ in 1:70
                    mid = sqrt(lo * hi)
                    rmid = _density_roots(T, mid, x, mv, sv, ev, kij)
                    length(rmid) >= 2 || break
                    rv = first(rmid)
                    rl = last(rmid)
                    pvm = _pressure_raw(T, rv, x, mv, sv, ev, kij)
                    plm = _pressure_raw(T, rl, x, mv, sv, ev, kij)
                    fm =
                        (plm.ares + plm.Z - 1.0 - log(plm.Z)) -
                        (pvm.ares + pvm.Z - 1.0 - log(pvm.Z))
                    if abs(fm) < 2.0e-10
                        return mid
                    end
                    if signbit(fm) == signbit(flo)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                    end
                end
                return sqrt(lo * hi)
            end
            previous_P = P
            previous_delta = delta
        end
    end
    return NaN
end

function _bubble_phase_data(T, P, composition, phase, m, sigma, epsilon, kij)
    rho = _choose_density(T, P, phase, composition, m, sigma, epsilon, kij)
    isfinite(rho) || return (rho=NaN, lnphi=fill(NaN, length(composition)), ok=false)
    lnphi = _lnphi_at_density(T, rho, composition, m, sigma, epsilon, kij)
    return (rho=rho, lnphi=lnphi, ok=all(isfinite, lnphi))
end

function _bubble_residual(T, logP, logit_y, x, m, sigma, epsilon, kij)
    P = exp(logP)
    y1 = 1.0 / (1.0 + exp(-clamp(logit_y, -50.0, 50.0)))
    y = [y1, 1.0 - y1]
    liquid = _bubble_phase_data(T, P, x, "liquid", m, sigma, epsilon, kij)
    vapor = _bubble_phase_data(T, P, y, "vapor", m, sigma, epsilon, kij)
    if !(liquid.ok && vapor.ok) || any(v -> v <= 0.0, y)
        return (f=[NaN, NaN], y=y, liquid=liquid, vapor=vapor, ok=false)
    end
    f = [
        log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]
    return (f=f, y=y, liquid=liquid, vapor=vapor, ok=all(isfinite, f))
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = Float64(T_K)
    xv, mv, sv, ev, km = _validate_model(
        T, x_liquid, m, sigma_A, epsilon_K, kij
    )
    length(xv) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_masses(molar_mass_g_mol, 2)

    if xv[1] == 0.0 || xv[2] == 0.0
        active = xv[1] > 0.0 ? 1 : 2
        psat = _pure_saturation_pressure(T, mv[active], sv[active], ev[active])
        if !isfinite(psat)
            return (
                P_Pa=NaN,
                y_vapor=copy(xv),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false
            )
        end
        roots = _density_roots(
            T, psat, [1.0], [mv[active]], [sv[active]], [ev[active]], zeros(1, 1)
        )
        ok = length(roots) >= 2
        return (
            P_Pa=psat,
            y_vapor=copy(xv),
            rho_liquid_mol_m3=ok ? last(roots) : NaN,
            rho_vapor_mol_m3=ok ? first(roots) : NaN,
            converged=ok
        )
    end

    psat = [
        _pure_saturation_pressure(T, mv[1], sv[1], ev[1]),
        _pure_saturation_pressure(T, mv[2], sv[2], ev[2])
    ]
    estimates = [
        isfinite(psat[i]) ? psat[i] : 1.0e6 for i in 1:2
    ]
    P = clamp(sum(xv .* estimates), 1.0, 1.0e9)
    y = xv .* estimates
    y ./= sum(y)
    y .= clamp.(y, 1.0e-10, 1.0 - 1.0e-10)
    y ./= sum(y)

    # Damped successive substitution supplies a robust initial solution.
    for _ in 1:100
        liquid = _bubble_phase_data(T, P, xv, "liquid", mv, sv, ev, km)
        vapor = _bubble_phase_data(T, P, y, "vapor", mv, sv, ev, km)
        if !(liquid.ok && vapor.ok)
            break
        end

        lnK = liquid.lnphi .- vapor.lnphi
        K = exp.(clamp.(lnK, -50.0, 50.0))
        S = sum(xv .* K)
        ytarget = xv .* K ./ S

        residual = max(
            abs(log(S)),
            maximum(abs.(log.(ytarget ./ y)))
        )
        if residual < 2.0e-8
            return (
                P_Pa=P,
                y_vapor=ytarget ./ sum(ytarget),
                rho_liquid_mol_m3=liquid.rho,
                rho_vapor_mol_m3=vapor.rho,
                converged=true
            )
        end

        logPnew = log(P) + 0.55 * log(S)
        logy1 = 0.45 * log(y[1]) + 0.55 * log(max(ytarget[1], 1.0e-14))
        logy2 = 0.45 * log(y[2]) + 0.55 * log(max(ytarget[2], 1.0e-14))
        ymax = max(logy1, logy2)
        y = exp.([logy1 - ymax, logy2 - ymax])
        y ./= sum(y)
        P = clamp(exp(logPnew), 1.0, 1.0e9)
    end

    # Finish difficult cases with a two-variable Newton iteration in log
    # pressure and vapor-composition logit.
    logP = log(P)
    logit = log(y[1] / y[2])
    last_result = _bubble_residual(T, logP, logit, xv, mv, sv, ev, km)

    for _ in 1:35
        result = _bubble_residual(T, logP, logit, xv, mv, sv, ev, km)
        result.ok || break
        last_result = result
        normf = maximum(abs, result.f)
        if normf < 2.0e-8
            return (
                P_Pa=exp(logP),
                y_vapor=result.y ./ sum(result.y),
                rho_liquid_mol_m3=result.liquid.rho,
                rho_vapor_mol_m3=result.vapor.rho,
                converged=true
            )
        end

        h = 2.0e-4
        rp = _bubble_residual(T, logP + h, logit, xv, mv, sv, ev, km)
        rm = _bubble_residual(T, logP - h, logit, xv, mv, sv, ev, km)
        qp = _bubble_residual(T, logP, logit + h, xv, mv, sv, ev, km)
        qm = _bubble_residual(T, logP, logit - h, xv, mv, sv, ev, km)
        (rp.ok && rm.ok && qp.ok && qm.ok) || break

        j11 = (rp.f[1] - rm.f[1]) / (2.0h)
        j21 = (rp.f[2] - rm.f[2]) / (2.0h)
        j12 = (qp.f[1] - qm.f[1]) / (2.0h)
        j22 = (qp.f[2] - qm.f[2]) / (2.0h)
        determinant = j11 * j22 - j12 * j21
        abs(determinant) > 1.0e-12 || break

        stepP = (-result.f[1] * j22 + j12 * result.f[2]) / determinant
        stepQ = (-j11 * result.f[2] + result.f[1] * j21) / determinant
        stepP = clamp(stepP, -2.0, 2.0)
        stepQ = clamp(stepQ, -4.0, 4.0)

        accepted = false
        factor = 1.0
        for _ in 1:10
            trialP = clamp(logP + factor * stepP, log(1.0), log(1.0e9))
            trialQ = clamp(logit + factor * stepQ, -40.0, 40.0)
            trial = _bubble_residual(T, trialP, trialQ, xv, mv, sv, ev, km)
            if trial.ok && maximum(abs, trial.f) < normf
                logP = trialP
                logit = trialQ
                last_result = trial
                accepted = true
                break
            end
            factor *= 0.5
        end
        accepted || break
    end

    return (
        P_Pa=exp(logP),
        y_vapor=last_result.y ./ sum(last_result.y),
        rho_liquid_mol_m3=last_result.liquid.rho,
        rho_vapor_mol_m3=last_result.vapor.rho,
        converged=false
    )
end

function selfcheck()
    methane = evaluate_state(
        298.15,
        1.0e6,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        [16.0425],
        zeros(1, 1),
        "stable"
    )
    pressure = evaluate_pressure(
        298.15,
        methane.rho_mol_m3,
        [1.0],
        [1.0],
        [3.7039],
        [150.03],
        zeros(1, 1)
    )
    return (
        state_converged=methane.converged,
        pressure_converged=pressure.converged,
        pressure_relative_error=abs(pressure.P_Pa - 1.0e6) / 1.0e6,
        finite_properties=all(isfinite, (
            methane.rho_mol_m3,
            methane.Z,
            methane.Ares_J_mol,
            methane.Hres_J_mol,
            methane.Sres_J_mol_K
        ))
    )
end

end