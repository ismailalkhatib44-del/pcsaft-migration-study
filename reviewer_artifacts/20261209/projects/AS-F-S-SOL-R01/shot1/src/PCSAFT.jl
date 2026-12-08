module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.7404

const ACOEFF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930   -8.6728470368
]

const BCOEFF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _validated_inputs(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("segment diameters sigma_A must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij entries must be finite"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(K[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return T, xv, mv, sv, ev, K
end

function _validate_molar_masses(mm, n)
    v = Float64.(collect(mm))
    length(v) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must match the component count"))
    all(q -> isfinite(q) && q > 0.0, v) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return v
end

function _diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    @inbounds for j in 1:7
        a[j] = ACOEFF[j, 1] + f1 * ACOEFF[j, 2] + f2 * ACOEFF[j, 3]
        b[j] = BCOEFF[j, 1] + f1 * BCOEFF[j, 2] + f2 * BCOEFF[j, 3]
    end
    return a, b
end

function _poly_and_eta_derivative(c, eta)
    value = 0.0
    derivative_eta_times = 0.0
    power = 1.0
    @inbounds for j in 0:6
        value += c[j + 1] * power
        derivative_eta_times += (j + 1) * c[j + 1] * power
        power *= eta
    end
    return value, derivative_eta_times
end

function _C1_C2(eta, mbar)
    om = 1.0 - eta
    tm = 2.0 - eta
    d1 = 1.0 +
         mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
         (1.0 - mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (om * tm)^2
    C1 = inv(d1)
    deriv_d1 =
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * tm)^3
    C2 = -C1^2 * deriv_d1
    return C1, C2
end

function _zeta_values(rho, x, m, d)
    rho_number = rho * N_A / ANGSTROM3_PER_M3
    prefactor = (pi / 6.0) * rho_number
    z0 = prefactor * sum(x .* m)
    z1 = prefactor * sum(x .* m .* d)
    z2 = prefactor * sum(x .* m .* d.^2)
    z3 = prefactor * sum(x .* m .* d.^3)
    return rho_number, z0, z1, z2, z3
end

function _hard_sphere_ares(z0, z1, z2, z3)
    om = 1.0 - z3
    (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0
end

function _g_hs(di, dj, z2, z3)
    om = 1.0 - z3
    q = di * dj / (di + dj)
    inv(om) + 3.0 * q * z2 / om^2 +
    2.0 * q^2 * z2^2 / om^3
end

function _rho_dg_hs(di, dj, z2, z3)
    om = 1.0 - z3
    q = di * dj / (di + dj)
    z3 / om^2 +
    q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
    q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
end

function _dispersion_moments(T, x, m, sigma, epsilon, kij)
    n = length(x)
    e1 = 0.0
    e2 = 0.0
    @inbounds for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        e1 += weight * reduced_epsilon
        e2 += weight * reduced_epsilon^2
    end
    return e1, e2
end

function _ares_and_z(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 && isfinite(rho) ||
        throw(ArgumentError("molar density must be finite and positive"))

    d = _diameters(T, sigma, epsilon)
    rho_number, z0, z1, z2, eta = _zeta_values(rho, x, m, d)
    0.0 < eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction is outside the PC-SAFT fluid domain"))

    mbar = sum(x .* m)
    ahs = _hard_sphere_ares(z0, z1, z2, eta)
    chain_sum = 0.0
    chain_zsum = 0.0
    @inbounds for i in eachindex(x)
        gii = _g_hs(d[i], d[i], z2, eta)
        chain_sum += x[i] * (m[i] - 1.0) * log(gii)
        chain_zsum += x[i] * (m[i] - 1.0) *
                      _rho_dg_hs(d[i], d[i], z2, eta) / gii
    end
    ahc = mbar * ahs - chain_sum

    acoef, bcoef = _coefficients(mbar)
    I1, detaI1 = _poly_and_eta_derivative(acoef, eta)
    I2, detaI2 = _poly_and_eta_derivative(bcoef, eta)
    C1, C2 = _C1_C2(eta, mbar)
    e1, e2 = _dispersion_moments(T, x, m, sigma, epsilon, kij)

    adisp = -2.0 * pi * rho_number * I1 * e1 -
            pi * rho_number * mbar * C1 * I2 * e2

    Zhs = eta / (1.0 - eta) +
          3.0 * z1 * z2 / (z0 * (1.0 - eta)^2) +
          (3.0 * z2^3 - eta * z2^3) /
          (z0 * (1.0 - eta)^3)
    Zhc = mbar * Zhs - chain_zsum
    Zdisp = -2.0 * pi * rho_number * detaI1 * e1 -
            pi * rho_number * mbar *
            (C1 * detaI2 + C2 * eta * I2) * e2
    Z = 1.0 + Zhc + Zdisp

    return ahc + adisp, Z, eta
end

function _pressure_core(T, rho, x, m, sigma, epsilon, kij)
    ares, Z, eta = _ares_and_z(T, rho, x, m, sigma, epsilon, kij)
    P = Z * R * T * rho
    return P, Z, ares, eta
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    try
        P, Z, ares, _ = _pressure_core(T, rho, xv, mv, sv, ev, K)
        ok = isfinite(P) && isfinite(Z) && Z > 0.0 && isfinite(ares)
        return (
            P_Pa = P,
            Z = Z,
            Ares_J_mol = R * T * ares,
            converged = ok
        )
    catch err
        if err isa DomainError
            return (
                P_Pa = NaN,
                Z = NaN,
                Ares_J_mol = NaN,
                converged = false
            )
        end
        rethrow()
    end
end

function _maximum_density(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    eta_per_rho = (pi / 6.0) * (N_A / ANGSTROM3_PER_M3) *
                  sum(x .* m .* d.^3)
    ETA_LIMIT / eta_per_rho
end

function _bisect_density(f, left, right)
    fl = f(left)
    fr = f(right)
    if fl == 0.0
        return left
    elseif fr == 0.0
        return right
    end

    for _ in 1:100
        mid = 0.5 * (left + right)
        fm = f(mid)
        if !isfinite(fm)
            right = mid
            continue
        end
        if abs(fm) <= 1.0e-10 * max(abs(fl), abs(fr), 1.0) ||
           abs(right - left) <= 2.0e-11 * max(mid, 1.0)
            return mid
        end
        if signbit(fl) == signbit(fm)
            left = mid
            fl = fm
        else
            right = mid
            fr = fm
        end
    end
    0.5 * (left + right)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij;
                        ngrid = 420)
    rho_max = _maximum_density(T, x, m, sigma, epsilon) * (1.0 - 1.0e-9)
    rho_ideal = Ptarget / (R * T)
    rho_min = max(1.0e-12, min(rho_ideal * 1.0e-8, rho_max * 1.0e-12))
    rho_min < rho_max || return Float64[]

    f(rho) = first(_pressure_core(T, rho, x, m, sigma, epsilon, kij)) - Ptarget
    grid = exp.(range(log(rho_min), log(rho_max), length = ngrid))
    roots = Float64[]
    previous_rho = grid[1]
    previous_f = f(previous_rho)

    for index in 2:length(grid)
        current_rho = grid[index]
        current_f = f(current_rho)
        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0.0
                push!(roots, previous_rho)
            elseif current_f == 0.0 ||
                   signbit(previous_f) != signbit(current_f)
                root = _bisect_density(f, previous_rho, current_rho)
                if isempty(roots) ||
                   abs(root - roots[end]) > 1.0e-7 * max(root, roots[end], 1.0)
                    push!(roots, root)
                end
            end
        end
        previous_rho = current_rho
        previous_f = current_f
    end
    sort!(roots)
    roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false, roots

    if phase == "vapor"
        return first(roots), true, roots
    elseif phase == "liquid"
        return last(roots), true, roots
    end

    best = roots[1]
    best_g = Inf
    for rho in roots
        ares, Z, _ = _ares_and_z(T, rho, x, m, sigma, epsilon, kij)
        if Z > 0.0
            gres = ares + Z - 1.0 - log(Z)
            if gres < best_g
                best = rho
                best_g = gres
            end
        end
    end
    return best, isfinite(best_g), roots
end

function _temperature_derivative_ares(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4, 2.0e-5 * T)
    h = min(h, 0.2 * T)
    f(q) = first(_ares_and_z(q, rho, x, m, sigma, epsilon, kij))
    (f(T - 2.0h) - 8.0 * f(T - h) +
     8.0 * f(T + h) - f(T + 2.0h)) / (12.0h)
end

function _residual_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    V = 1.0 / rho
    amounts = copy(x)

    function total_residual(amount_vector)
        nt = sum(amount_vector)
        composition = amount_vector ./ nt
        density = nt / V
        ares = first(_ares_and_z(
            T, density, composition, m, sigma, epsilon, kij
        ))
        nt * ares
    end

    f0 = total_residual(amounts)
    result = Vector{Float64}(undef, n)
    @inbounds for k in 1:n
        h = 2.0e-6
        if amounts[k] > 2.0h
            plus = copy(amounts)
            minus = copy(amounts)
            plus[k] += h
            minus[k] -= h
            result[k] = (total_residual(plus) -
                         total_residual(minus)) / (2.0h)
        else
            values = Vector{Float64}(undef, 4)
            for j in 1:4
                shifted = copy(amounts)
                shifted[k] += j * h
                values[j] = total_residual(shifted)
            end
            result[k] = (-25.0 * f0 + 48.0 * values[1] -
                         36.0 * values[2] + 16.0 * values[3] -
                         3.0 * values[4]) / (12.0h)
        end
    end
    result
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    _, Z, _ = _ares_and_z(T, rho, x, m, sigma, epsilon, kij)
    Z > 0.0 || return fill(NaN, length(x))
    _residual_chemical_potentials(
        T, rho, x, m, sigma, epsilon, kij
    ) .- log(Z)
end

function _failed_state(n)
    (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    mm = _validate_molar_masses(molar_mass_g_mol, length(xv))
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))
    phase_string = lowercase(String(phase))
    phase_string in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho, root_ok, _ =
        _select_density(T, P, xv, mv, sv, ev, K, phase_string)
    root_ok || return _failed_state(length(xv))

    try
        ares, Z, _ = _ares_and_z(T, rho, xv, mv, sv, ev, K)
        dares_dT =
            _temperature_derivative_ares(T, rho, xv, mv, sv, ev, K)
        Ares = R * T * ares
        Hres = R * T * (-T * dares_dT + Z - 1.0)
        Sres = R * (-T * dares_dT - ares + log(Z))
        lnphi = _lnphi(T, rho, xv, mv, sv, ev, K)
        phi = exp.(clamp.(lnphi, -700.0, 700.0))
        mass_density = rho * sum(xv .* mm) / 1000.0
        ok = isfinite(rho) && rho > 0.0 &&
             isfinite(mass_density) && mass_density > 0.0 &&
             isfinite(Z) && Z > 0.0 &&
             isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
             all(isfinite, lnphi)
        return (
            rho_mol_m3 = rho,
            mass_density_kg_m3 = mass_density,
            Z = Z,
            Ares_J_mol = Ares,
            Hres_J_mol = Hres,
            Sres_J_mol_K = Sres,
            lnphi = lnphi,
            phi = phi,
            converged = ok
        )
    catch err
        if err isa DomainError
            return _failed_state(length(xv))
        end
        rethrow()
    end
end

function _phase_lnphi(T, P, x, m, sigma, epsilon, kij, phase)
    rho, ok, roots =
        _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    ok || return NaN, fill(NaN, length(x)), roots
    return rho, _lnphi(T, rho, x, m, sigma, epsilon, kij), roots
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij, ystart)
    rho_l, lnphi_l, liquid_roots =
        _phase_lnphi(T, P, x, m, sigma, epsilon, kij, "liquid")
    length(liquid_roots) >= 2 ||
        return NaN, copy(ystart), NaN, NaN, false
    all(isfinite, lnphi_l) ||
        return NaN, copy(ystart), NaN, NaN, false

    y = copy(ystart)
    y ./= sum(y)
    rho_v = NaN
    inner_ok = false

    for _ in 1:45
        rho_v, lnphi_v, _ =
            _phase_lnphi(T, P, y, m, sigma, epsilon, kij, "vapor")
        all(isfinite, lnphi_v) ||
            return NaN, y, rho_l, rho_v, false
        Kvalue = exp.(clamp.(lnphi_l .- lnphi_v, -60.0, 60.0))
        S = sum(x .* Kvalue)
        isfinite(S) && S > 0.0 ||
            return NaN, y, rho_l, rho_v, false
        ynew = x .* Kvalue ./ S
        error = maximum(abs.(ynew .- y))
        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
        if error < 2.0e-9
            inner_ok = true
            break
        end
    end

    rho_v, lnphi_v, _ =
        _phase_lnphi(T, P, y, m, sigma, epsilon, kij, "vapor")
    all(isfinite, lnphi_v) ||
        return NaN, y, rho_l, rho_v, false
    Kvalue = exp.(clamp.(lnphi_l .- lnphi_v, -60.0, 60.0))
    S = sum(x .* Kvalue)
    y .= x .* Kvalue ./ S
    y ./= sum(y)

    separated = isfinite(rho_l) && isfinite(rho_v) &&
                rho_l > 1.05 * rho_v
    return S - 1.0, y, rho_l, rho_v, inner_ok && separated
end

function _failed_bubble()
    (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K =
        _validated_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_masses(molar_mass_g_mol, 2)
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble-point mole fractions must both be positive"))

    volatility_hint = exp.(-ev ./ T)
    yseed = x .* volatility_hint
    yseed ./= sum(yseed)

    pressures = exp.(range(log(10.0), log(2.0e9), length = 72))
    previous_valid = false
    previous_P = NaN
    previous_f = NaN
    previous_y = copy(yseed)
    bracket = nothing
    best = (
        error = Inf,
        P = NaN,
        y = copy(yseed),
        rhol = NaN,
        rhov = NaN
    )

    for P in pressures
        f, y, rhol, rhov, ok =
            _bubble_residual(T, P, x, mv, sv, ev, K, previous_y)
        if ok && isfinite(f)
            if abs(f) < best.error
                best = (
                    error = abs(f),
                    P = P,
                    y = copy(y),
                    rhol = rhol,
                    rhov = rhov
                )
            end
            if previous_valid && signbit(previous_f) != signbit(f)
                bracket = (
                    previous_P, P, previous_f, f,
                    copy(previous_y), copy(y)
                )
                break
            end
            previous_valid = true
            previous_P = P
            previous_f = f
            previous_y = copy(y)
        end
    end

    if bracket === nothing
        if best.error < 2.0e-7
            return (
                P_Pa = best.P,
                y_vapor = best.y ./ sum(best.y),
                rho_liquid_mol_m3 = best.rhol,
                rho_vapor_mol_m3 = best.rhov,
                converged = true
            )
        end
        return _failed_bubble()
    end

    Pl, Ph, fl, fh, yl, yh = bracket
    final_P = NaN
    final_y = copy(yl)
    final_rhol = NaN
    final_rhov = NaN
    converged = false

    for _ in 1:70
        Pm = sqrt(Pl * Ph)
        yguess = 0.5 .* (yl .+ yh)
        yguess ./= sum(yguess)
        fm, ym, rhol, rhov, ok =
            _bubble_residual(T, Pm, x, mv, sv, ev, K, yguess)
        if !ok || !isfinite(fm)
            Pm = exp(0.75 * log(Pl) + 0.25 * log(Ph))
            fm, ym, rhol, rhov, ok =
                _bubble_residual(T, Pm, x, mv, sv, ev, K, yl)
            ok || break
        end

        final_P = Pm
        final_y = copy(ym)
        final_rhol = rhol
        final_rhov = rhov

        if abs(fm) < 1.0e-8 ||
           abs(log(Ph / Pl)) < 2.0e-9
            converged = true
            break
        end

        if signbit(fl) == signbit(fm)
            Pl = Pm
            fl = fm
            yl = copy(ym)
        else
            Ph = Pm
            fh = fm
            yh = copy(ym)
        end
    end

    (
        P_Pa = final_P,
        y_vapor = final_y ./ sum(final_y),
        rho_liquid_mol_m3 = final_rhol,
        rho_vapor_mol_m3 = final_rhov,
        converged = converged && isfinite(final_P)
    )
end

end