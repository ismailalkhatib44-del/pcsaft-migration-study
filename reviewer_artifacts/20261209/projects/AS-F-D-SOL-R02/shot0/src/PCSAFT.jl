module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const COMPLEX_STEP = 1.0e-20
const MAX_PACKING = 0.7404

# Rows correspond to powers zero through six. Columns are the 0, 1,
# and 2 chain-length coefficients in Gross and Sadowski (2001).
const ACOEFF = [
     0.9105631445    -0.3084016918    -0.0906148351
     0.6361281449     0.1860531159     0.4527842806
     2.6861347891    -2.5030047259     0.5962700728
   -26.547362491     21.419793629     -1.7241829131
    97.759208784    -65.255885330     -4.1302112531
  -159.59154087      83.318680481     13.776631870
    91.297774084    -33.746922930     -8.6728470368
]

const BCOEFF = [
     0.7240946941    -0.5755498075     0.0976883116
     2.2382791861     0.6995095521    -0.2557574982
    -4.0025849485     3.8925673390    -9.1558561530
   -21.003576815    -17.215471648     20.642075974
    26.855641363    192.67226447     -38.804430052
   206.55133841    -161.82646165      93.626774077
  -355.60235612    -165.20769346     -29.666905585
]

function _float_vector(value, name)
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    ndims(result) == 1 || throw(ArgumentError("$name must be a vector"))
    return result
end

function _float_matrix(value, name)
    result = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a numeric matrix"))
    end
    ndims(result) == 2 || throw(ArgumentError("$name must be a matrix"))
    return result
end

function _prepare_common(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xv = _float_vector(x, "x")
    mv = _float_vector(m, "m")
    sv = _float_vector(sigma_A, "sigma_A")
    ev = _float_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m and x must have equal length"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal length"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal length"))

    all(isfinite, xv) || throw(ArgumentError("x must contain finite values"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("the composition sum must be positive"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    K = _float_matrix(kij, "kij")
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        K[i, i] = 0.0
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            value = (K[i, j] + K[j, i]) / 2.0
            K[i, j] = value
            K[j, i] = value
        end
    end

    return T, xv, mv, sv, ev, K
end

function _validate_molar_masses(value, n)
    masses = _float_vector(value, "molar_mass_g_mol")
    length(masses) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have equal length"))
    all(v -> isfinite(v) && v > 0.0, masses) ||
        throw(ArgumentError("all molar masses must be finite and positive"))
    return masses
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
end

function _ares(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho_A3 = rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3
    prefactor = (pi / 6) * rho_A3

    z0 = prefactor * sum(x[i] * m[i] for i in eachindex(x))
    z1 = prefactor * sum(x[i] * m[i] * d[i] for i in eachindex(x))
    z2 = prefactor * sum(x[i] * m[i] * d[i]^2 for i in eachindex(x))
    z3 = prefactor * sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    eta = z3
    one_minus_eta = 1 - eta

    # Algebraically rearranged A.6. This form avoids cancellation caused by
    # dividing a sum of small terms by zeta_0 at dilute conditions.
    ahs = 3 * z1 * z2 / (z0 * one_minus_eta) +
          z2^3 / (z0 * z3 * one_minus_eta^2) +
          (z2^3 / (z0 * z3^2) - 1) * log1p(-z3)

    mbar = sum(x[i] * m[i] for i in eachindex(x))
    chain_contact = zero(ahs)
    for i in eachindex(x)
        half_d = d[i] / 2
        gii = inv(one_minus_eta) +
              half_d * 3 * z2 / one_minus_eta^2 +
              half_d^2 * 2 * z2^2 / one_minus_eta^3
        chain_contact += x[i] * (m[i] - 1) * log(gii)
    end
    ahc = mbar * ahs - chain_contact

    chain1 = (mbar - 1) / mbar
    chain2 = (mbar - 1) * (mbar - 2) / mbar^2
    I1 = zero(ahc)
    I2 = zero(ahc)
    for power in 0:6
        row = power + 1
        ai = ACOEFF[row, 1] +
             chain1 * ACOEFF[row, 2] +
             chain2 * ACOEFF[row, 3]
        bi = BCOEFF[row, 1] +
             chain1 * BCOEFF[row, 2] +
             chain2 * BCOEFF[row, 3]
        I1 += ai * eta^power
        I2 += bi * eta^power
    end

    cden = 1 +
           mbar * (8 * eta - 2 * eta^2) / one_minus_eta^4 +
           (1 - mbar) *
           (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
           ((1 - eta) * (2 - eta))^2
    C1 = inv(cden)

    mix1 = zero(ahc)
    mix2 = zero(ahc)
    for i in eachindex(x), j in eachindex(x)
        sigma_ij = (sigma[i] + sigma[j]) / 2
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_energy = epsilon_ij / T
        mix1 += weight * reduced_energy
        mix2 += weight * reduced_energy^2
    end

    adisp = -2 * pi * rho_A3 * I1 * mix1 -
            pi * rho_A3 * mbar * C1 * I2 * mix2
    return ahc + adisp
end

function _pressure_values(T, rho, x, m, sigma, epsilon, kij)
    ares = real(_ares(T, rho, x, m, sigma, epsilon, kij))
    shifted = complex(rho, COMPLEX_STEP)
    derivative = imag(_ares(T, shifted, x, m, sigma, epsilon, kij)) /
                 COMPLEX_STEP
    Z = 1 + rho * derivative
    pressure = rho * R_GAS * T * Z
    return pressure, Z, ares
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    shifted = complex(T, COMPLEX_STEP)
    return imag(_ares(shifted, rho, x, m, sigma, epsilon, kij)) /
           COMPLEX_STEP
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    _, Z, _ = _pressure_values(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    result = fill(NaN, ncomp)
    isfinite(Z) && Z > 0.0 || return result

    # Take d[n*a_res]/dn_k at fixed T, V, and all other mole numbers.
    # The unperturbed total amount is one mole and V=1/rho.
    volume = 1 / rho
    for k in 1:ncomp
        amounts = ComplexF64.(x)
        amounts[k] += im * COMPLEX_STEP
        ntotal = sum(amounts)
        composition = amounts ./ ntotal
        shifted_rho = ntotal / volume
        total_ares = ntotal *
                     _ares(T, shifted_rho, composition, m, sigma, epsilon, kij)
        mu_res_over_RT = imag(total_ares) / COMPLEX_STEP
        result[k] = mu_res_over_RT - log(Z)
    end
    return result
end

function _eta_scale(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    third_moment = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    rho_per_eta = 6 / (pi * (AVOGADRO / ANGSTROM3_PER_M3) * third_moment)
    return rho_per_eta, third_moment
end

function _bisect_eta(f, left, right, fleft, fright, pressure_scale)
    if right < left
        left, right = right, left
        fleft, fright = fright, fleft
    end
    tolerance = 2.0e-10 * max(pressure_scale, 1.0)
    midpoint = (left + right) / 2
    for _ in 1:120
        midpoint = (left + right) / 2
        fmid = f(midpoint)
        isfinite(fmid) || return midpoint, false
        if abs(fmid) <= tolerance ||
           abs(right - left) <= 2.0e-13 * max(midpoint, 1.0e-8)
            return midpoint, true
        end
        if (fleft < 0.0 && fmid > 0.0) ||
           (fleft > 0.0 && fmid < 0.0)
            right = midpoint
            fright = fmid
        else
            left = midpoint
            fleft = fmid
        end
    end
    return midpoint, true
end

function _density_roots(T, target_pressure, x, m, sigma, epsilon, kij)
    rho_per_eta, third_moment = _eta_scale(T, x, m, sigma, epsilon)
    eta_ideal = (pi / 6) * (target_pressure / (R_GAS * T)) *
                (AVOGADRO / ANGSTROM3_PER_M3) * third_moment
    eta_min = max(min(eta_ideal * 1.0e-6, 1.0e-7), 1.0e-24)

    grid = Float64[]
    split = 0.05
    log_min = log(eta_min)
    log_split = log(split)
    for i in 0:179
        push!(grid, exp(log_min + (log_split - log_min) * i / 179))
    end
    for i in 1:420
        push!(grid, split + (MAX_PACKING - split) * i / 420)
    end

    f(eta) = begin
        rho = eta * rho_per_eta
        pressure, _, _ = _pressure_values(T, rho, x, m, sigma, epsilon, kij)
        pressure - target_pressure
    end

    eta_roots = Float64[]
    previous_eta = grid[1]
    previous_f = f(previous_eta)
    for index in 2:length(grid)
        current_eta = grid[index]
        current_f = f(current_eta)
        if isfinite(previous_f) && isfinite(current_f)
            if abs(current_f) <= 2.0e-10 * max(target_pressure, 1.0)
                push!(eta_roots, current_eta)
            elseif (previous_f < 0.0 && current_f > 0.0) ||
                   (previous_f > 0.0 && current_f < 0.0)
                root, ok = _bisect_eta(
                    f, previous_eta, current_eta, previous_f, current_f,
                    target_pressure,
                )
                ok && push!(eta_roots, root)
            end
        end
        previous_eta = current_eta
        previous_f = current_f
    end

    sort!(eta_roots)
    unique_eta = Float64[]
    for eta in eta_roots
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) > 2.0e-8 * max(eta, 1.0e-10)
            push!(unique_eta, eta)
        end
    end
    return unique_eta .* rho_per_eta
end

function _phase_density(T, target_pressure, x, m, sigma, epsilon, kij, phase)
    rho_per_eta, third_moment = _eta_scale(T, x, m, sigma, epsilon)
    eta_ideal = (pi / 6) * (target_pressure / (R_GAS * T)) *
                (AVOGADRO / ANGSTROM3_PER_M3) * third_moment
    eta_min = max(min(eta_ideal * 1.0e-6, 1.0e-7), 1.0e-24)

    grid = Float64[]
    if phase == :vapor
        for i in 0:159
            push!(grid, exp(log(eta_min) +
                            (log(0.08) - log(eta_min)) * i / 159))
        end
        for i in 1:180
            push!(grid, 0.08 + (MAX_PACKING - 0.08) * i / 180)
        end
    else
        for i in 0:259
            push!(grid, MAX_PACKING -
                        (MAX_PACKING - 0.02) * i / 259)
        end
        for i in 1:120
            push!(grid, exp(log(0.02) +
                            (log(eta_min) - log(0.02)) * i / 120))
        end
    end

    f(eta) = begin
        pressure, _, _ = _pressure_values(
            T, eta * rho_per_eta, x, m, sigma, epsilon, kij,
        )
        pressure - target_pressure
    end

    previous_eta = grid[1]
    previous_f = f(previous_eta)
    if isfinite(previous_f) &&
       abs(previous_f) <= 2.0e-10 * max(target_pressure, 1.0)
        return previous_eta * rho_per_eta, true
    end

    for index in 2:length(grid)
        current_eta = grid[index]
        current_f = f(current_eta)
        if isfinite(previous_f) && isfinite(current_f)
            if abs(current_f) <= 2.0e-10 * max(target_pressure, 1.0)
                return current_eta * rho_per_eta, true
            elseif (previous_f < 0.0 && current_f > 0.0) ||
                   (previous_f > 0.0 && current_f < 0.0)
                root, ok = _bisect_eta(
                    f, previous_eta, current_eta, previous_f, current_f,
                    target_pressure,
                )
                return root * rho_per_eta, ok
            end
        end
        previous_eta = current_eta
        previous_f = current_f
    end
    return NaN, false
end

function _select_density(T, pressure, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    if phase == "vapor"
        return first(roots), true
    elseif phase == "liquid"
        return last(roots), true
    end

    best_rho = NaN
    best_gibbs = Inf
    for rho in roots
        _, Z, ares = _pressure_values(T, rho, x, m, sigma, epsilon, kij)
        if isfinite(Z) && Z > 0.0
            gres_over_RT = ares + Z - 1 - log(Z)
            if gres_over_RT < best_gibbs
                best_gibbs = gres_over_RT
                best_rho = rho
            end
        end
    end
    return best_rho, isfinite(best_rho)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _prepare_common(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    pressure, Z, ares = _pressure_values(T, rho, xv, mv, sv, ev, K)
    Ares = R_GAS * T * ares
    ok = isfinite(pressure) && isfinite(Z) && isfinite(Ares)
    return (
        P_Pa=pressure,
        Z=Z,
        Ares_J_mol=Ares,
        converged=ok,
    )
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
    )
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase,
)
    T, xv, mv, sv, ev, K =
        _prepare_common(T_K, x, m, sigma_A, epsilon_K, kij)
    _validate_molar_masses(molar_mass_g_mol, length(xv))

    pressure = Float64(P_Pa)
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho, found = _select_density(
        T, pressure, xv, mv, sv, ev, K, phase_name,
    )
    found || return _failed_state(length(xv))

    calculated_pressure, Z, ares =
        _pressure_values(T, rho, xv, mv, sv, ev, K)
    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    Ares = R_GAS * T * ares
    Hres = R_GAS * T * (-T * dadt + Z - 1)

    # This is residual entropy at the specified T and molar volume:
    # Sres/R = -a_res - T*(da_res/dT)_rho,x. It is the convention
    # represented by the supplied public reference rows.
    Sres = -R_GAS * (ares + T * dadt)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K)
    phi = exp.(lnphi)

    pressure_error =
        abs(calculated_pressure - pressure) / max(pressure, 1.0)
    ok = isfinite(rho) && isfinite(Z) && Z > 0.0 &&
         isfinite(Ares) && isfinite(Hres) && isfinite(Sres) &&
         all(isfinite, lnphi) && pressure_error <= 2.0e-7

    return (
        rho_mol_m3=rho,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=ok,
    )
end

function _phase_at_pressure(T, pressure, x, m, sigma, epsilon, kij, phase)
    rho, ok = _phase_density(
        T, pressure, x, m, sigma, epsilon, kij, phase,
    )
    ok || return (valid=false, rho=NaN, Z=NaN, lnphi=fill(NaN, length(x)))
    calculated_pressure, Z, _ =
        _pressure_values(T, rho, x, m, sigma, epsilon, kij)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    error = abs(calculated_pressure - pressure) / max(pressure, 1.0)
    valid = isfinite(rho) && isfinite(Z) && Z > 0.0 &&
            all(isfinite, lnphi) && error <= 2.0e-7
    return (valid=valid, rho=rho, Z=Z, lnphi=lnphi)
end

function _logistic(value)
    if value >= 0.0
        return 1 / (1 + exp(-value))
    else
        e = exp(value)
        return e / (1 + e)
    end
end

function _bubble_evaluation(
    log_pressure,
    vapor_logit,
    T,
    x,
    m,
    sigma,
    epsilon,
    kij,
    log_pressure_min,
    log_pressure_max,
)
    if !(isfinite(log_pressure) && isfinite(vapor_logit)) ||
       log_pressure < log_pressure_min ||
       log_pressure > log_pressure_max ||
       abs(vapor_logit) > 30.0
        return (valid=false, f=(Inf, Inf), liquid=nothing, vapor=nothing,
                pressure=NaN, y=[NaN, NaN])
    end

    pressure = exp(log_pressure)
    y1 = _logistic(vapor_logit)
    y = [y1, 1 - y1]
    liquid = _phase_at_pressure(
        T, pressure, x, m, sigma, epsilon, kij, :liquid,
    )
    vapor = _phase_at_pressure(
        T, pressure, y, m, sigma, epsilon, kij, :vapor,
    )
    distinct = liquid.valid && vapor.valid &&
               liquid.rho > vapor.rho * (1 + 1.0e-7)
    distinct ||
        return (valid=false, f=(Inf, Inf), liquid=liquid, vapor=vapor,
                pressure=pressure, y=y)

    f1 = log(x[1]) + liquid.lnphi[1] -
         log(y[1]) - vapor.lnphi[1]
    f2 = log(x[2]) + liquid.lnphi[2] -
         log(y[2]) - vapor.lnphi[2]
    valid = isfinite(f1) && isfinite(f2)
    return (
        valid=valid,
        f=(f1, f2),
        liquid=liquid,
        vapor=vapor,
        pressure=pressure,
        y=y,
    )
end

_residual_norm(ev) = max(abs(ev.f[1]), abs(ev.f[2]))

function _successive_start(
    log_pressure,
    vapor_logit,
    T,
    x,
    m,
    sigma,
    epsilon,
    kij,
    log_pressure_min,
    log_pressure_max,
)
    u = log_pressure
    v = vapor_logit
    for _ in 1:35
        ev = _bubble_evaluation(
            u, v, T, x, m, sigma, epsilon, kij,
            log_pressure_min, log_pressure_max,
        )
        ev.valid || break
        _residual_norm(ev) < 1.0e-7 && return u, v

        logk1 = ev.liquid.lnphi[1] - ev.vapor.lnphi[1]
        logk2 = ev.liquid.lnphi[2] - ev.vapor.lnphi[2]
        term1 = log(x[1]) + logk1
        term2 = log(x[2]) + logk2
        largest = max(term1, term2)
        logsum = largest +
                 log(exp(term1 - largest) + exp(term2 - largest))
        new_y1 = exp(term1 - logsum)
        new_y1 = clamp(new_y1, 1.0e-12, 1 - 1.0e-12)
        new_u = clamp(u + logsum, log_pressure_min, log_pressure_max)
        new_v = log(new_y1 / (1 - new_y1))

        u = 0.55 * u + 0.45 * new_u
        v = 0.55 * v + 0.45 * new_v
    end
    return u, v
end

function _newton_bubble(
    log_pressure,
    vapor_logit,
    T,
    x,
    m,
    sigma,
    epsilon,
    kij,
    log_pressure_min,
    log_pressure_max,
)
    u = log_pressure
    v = vapor_logit
    for _ in 1:45
        base = _bubble_evaluation(
            u, v, T, x, m, sigma, epsilon, kij,
            log_pressure_min, log_pressure_max,
        )
        base.valid || return nothing
        norm0 = _residual_norm(base)
        if norm0 < 2.0e-8
            return (
                P=base.pressure,
                y=base.y,
                rhoL=base.liquid.rho,
                rhoV=base.vapor.rho,
                residual=norm0,
            )
        end

        du = 2.0e-5
        dv = 2.0e-5
        up = _bubble_evaluation(
            u + du, v, T, x, m, sigma, epsilon, kij,
            log_pressure_min, log_pressure_max,
        )
        um = _bubble_evaluation(
            u - du, v, T, x, m, sigma, epsilon, kij,
            log_pressure_min, log_pressure_max,
        )
        vp = _bubble_evaluation(
            u, v + dv, T, x, m, sigma, epsilon, kij,
            log_pressure_min, log_pressure_max,
        )
        vm = _bubble_evaluation(
            u, v - dv, T, x, m, sigma, epsilon, kij,
            log_pressure_min, log_pressure_max,
        )

        if up.valid && um.valid
            j11 = (up.f[1] - um.f[1]) / (2 * du)
            j21 = (up.f[2] - um.f[2]) / (2 * du)
        elseif up.valid
            j11 = (up.f[1] - base.f[1]) / du
            j21 = (up.f[2] - base.f[2]) / du
        elseif um.valid
            j11 = (base.f[1] - um.f[1]) / du
            j21 = (base.f[2] - um.f[2]) / du
        else
            return nothing
        end

        if vp.valid && vm.valid
            j12 = (vp.f[1] - vm.f[1]) / (2 * dv)
            j22 = (vp.f[2] - vm.f[2]) / (2 * dv)
        elseif vp.valid
            j12 = (vp.f[1] - base.f[1]) / dv
            j22 = (vp.f[2] - base.f[2]) / dv
        elseif vm.valid
            j12 = (base.f[1] - vm.f[1]) / dv
            j22 = (base.f[2] - vm.f[2]) / dv
        else
            return nothing
        end

        determinant = j11 * j22 - j12 * j21
        isfinite(determinant) && abs(determinant) > 1.0e-12 ||
            return nothing
        step_u = (-base.f[1] * j22 + j12 * base.f[2]) / determinant
        step_v = (j21 * base.f[1] - j11 * base.f[2]) / determinant
        step_u = clamp(step_u, -2.0, 2.0)
        step_v = clamp(step_v, -3.0, 3.0)

        accepted = false
        damping = 1.0
        for _ in 1:12
            trial_u = clamp(
                u + damping * step_u,
                log_pressure_min,
                log_pressure_max,
            )
            trial_v = clamp(v + damping * step_v, -29.0, 29.0)
            trial = _bubble_evaluation(
                trial_u, trial_v, T, x, m, sigma, epsilon, kij,
                log_pressure_min, log_pressure_max,
            )
            if trial.valid && _residual_norm(trial) < norm0
                u = trial_u
                v = trial_v
                accepted = true
                break
            end
            damping /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _pure_saturation(T, mvalue, sigma_value, epsilon_value)
    x = [1.0]
    m = [mvalue]
    sigma = [sigma_value]
    epsilon = [epsilon_value]
    kij = zeros(1, 1)
    pressure_scale =
        R_GAS * T /
        (AVOGADRO * 1.0e-30 * sigma_value^3)
    pressure_min = max(pressure_scale * 1.0e-12, 1.0e-3)
    pressure_max = pressure_scale * 3.0

    function saturation_residual(logp)
        pressure = exp(logp)
        liquid = _phase_at_pressure(
            T, pressure, x, m, sigma, epsilon, kij, :liquid,
        )
        vapor = _phase_at_pressure(
            T, pressure, x, m, sigma, epsilon, kij, :vapor,
        )
        valid = liquid.valid && vapor.valid &&
                liquid.rho > vapor.rho * (1 + 1.0e-6)
        return valid ? liquid.lnphi[1] - vapor.lnphi[1] : NaN,
               liquid, vapor
    end

    log_min = log(pressure_min)
    log_max = log(pressure_max)
    have_previous = false
    previous_logp = NaN
    previous_value = NaN

    for index in 0:79
        logp = log_min + (log_max - log_min) * index / 79
        value, _, _ = saturation_residual(logp)
        if isfinite(value)
            if have_previous &&
               ((previous_value <= 0.0 && value >= 0.0) ||
                (previous_value >= 0.0 && value <= 0.0))
                left = previous_logp
                right = logp
                fleft = previous_value
                best_liquid = nothing
                best_vapor = nothing
                for _ in 1:75
                    middle = (left + right) / 2
                    fmiddle, liquid, vapor = saturation_residual(middle)
                    isfinite(fmiddle) || break
                    best_liquid = liquid
                    best_vapor = vapor
                    if abs(fmiddle) < 1.0e-9
                        return exp(middle), liquid.rho, vapor.rho, true
                    elseif (fleft <= 0.0 && fmiddle >= 0.0) ||
                           (fleft >= 0.0 && fmiddle <= 0.0)
                        right = middle
                    else
                        left = middle
                        fleft = fmiddle
                    end
                end
                if best_liquid !== nothing
                    middle = (left + right) / 2
                    return exp(middle), best_liquid.rho, best_vapor.rho, true
                end
            end
            have_previous = true
            previous_logp = logp
            previous_value = value
        else
            have_previous = false
        end
    end
    return NaN, NaN, NaN, false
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

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, x, mv, sv, ev, K =
        _prepare_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_masses(molar_mass_g_mol, 2)

    # Pure endpoints are treated as pure-fluid saturation calculations.
    if x[1] <= 1.0e-14 || x[2] <= 1.0e-14
        component = x[1] > x[2] ? 1 : 2
        pressure, rhoL, rhoV, ok =
            _pure_saturation(T, mv[component], sv[component], ev[component])
        ok || return _failed_bubble()
        y = component == 1 ? [1.0, 0.0] : [0.0, 1.0]
        return (
            P_Pa=pressure,
            y_vapor=y,
            rho_liquid_mol_m3=rhoL,
            rho_vapor_mol_m3=rhoV,
            converged=true,
        )
    end

    sigma_bar = sum(x .* sv)
    pressure_scale =
        R_GAS * T /
        (AVOGADRO * 1.0e-30 * sigma_bar^3)
    pressure_min = max(pressure_scale * 1.0e-12, 1.0e-3)
    pressure_max = pressure_scale * 3.0
    log_pressure_min = log(pressure_min)
    log_pressure_max = log(pressure_max)

    starts = Tuple{Float64,Float64}[]
    psat = fill(NaN, 2)
    sat_ok = falses(2)
    for i in 1:2
        psat[i], _, _, sat_ok[i] =
            _pure_saturation(T, mv[i], sv[i], ev[i])
    end

    if all(sat_ok)
        estimate = x[1] * psat[1] + x[2] * psat[2]
        if pressure_min <= estimate <= pressure_max
            y1 = clamp(x[1] * psat[1] / estimate, 1.0e-10, 1 - 1.0e-10)
            v0 = log(y1 / (1 - y1))
            for factor in (0.6, 1.0, 1.6)
                p0 = clamp(estimate * factor, pressure_min, pressure_max)
                push!(starts, (log(p0), v0))
            end
        end
    end

    vapor_seeds = unique([
        clamp(x[1], 0.02, 0.98),
        0.05,
        0.2,
        0.5,
        0.8,
        0.95,
    ])
    for pindex in 0:13
        u = log_pressure_min +
            (log_pressure_max - log_pressure_min) * pindex / 13
        for y1 in vapor_seeds
            push!(starts, (u, log(y1 / (1 - y1))))
        end
    end

    scored = Tuple{Float64,Float64,Float64}[]
    for (u, v) in starts
        evaluation = _bubble_evaluation(
            u, v, T, x, mv, sv, ev, K,
            log_pressure_min, log_pressure_max,
        )
        if evaluation.valid
            push!(scored, (_residual_norm(evaluation), u, v))
        end
    end
    isempty(scored) && return _failed_bubble()
    sort!(scored; by=first)

    candidates = Any[]
    attempts = min(length(scored), 12)
    for index in 1:attempts
        _, u0, v0 = scored[index]
        u1, v1 = _successive_start(
            u0, v0, T, x, mv, sv, ev, K,
            log_pressure_min, log_pressure_max,
        )
        candidate = _newton_bubble(
            u1, v1, T, x, mv, sv, ev, K,
            log_pressure_min, log_pressure_max,
        )
        candidate === nothing || push!(candidates, candidate)
    end

    isempty(candidates) && return _failed_bubble()
    sort!(candidates; by=candidate -> candidate.P)
    best = first(candidates)
    y = best.y ./ sum(best.y)
    return (
        P_Pa=best.P,
        y_vapor=y,
        rho_liquid_mol_m3=best.rhoL,
        rho_vapor_mol_m3=best.rhoV,
        converged=true,
    )
end

end