module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404
const _CSTEP = 1.0e-20

const _A = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const _B = [
     0.72409469413165    -0.57554980753450     0.09768831158356;
     2.23827918609380     0.69950955214436    -0.25575749816100;
    -4.00258494846342     3.89256733895307    -9.15585615300321;
   -21.0035768148465    -17.2154716477721     20.6420759743972;
    26.8556413626615    192.672264465250     -38.8044300520629;
   206.551338406619    -161.826461648791      93.6267740767136;
  -355.602356122079    -165.207693455561     -29.6669055851473
]

function _as_vector(name, value, n=nothing)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(value))
    n === nothing || length(result) == n ||
        throw(ArgumentError("$name has length $(length(result)); expected $n"))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    isfinite(T_K) && T_K > 0 ||
        throw(ArgumentError("T_K must be finite and positive"))

    xv = _as_vector("x", x)
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    mv = _as_vector("m", m, n)
    sv = _as_vector("sigma_A", sigma_A, n)
    ev = _as_vector("epsilon_K", epsilon_K, n)
    all(v -> v > 0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> v > 0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> v > 0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij must contain only finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kv[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("the diagonal of kij must be zero"))
    for i in 1:n
        kv[i, i] = 0.0
    end

    return xv, mv, sv, ev, kv
end

function _validate_molar_mass(molar_mass_g_mol, n)
    mass = _as_vector("molar_mass_g_mol", molar_mass_g_mol, n)
    all(v -> v > 0, mass) ||
        throw(ArgumentError("all molar masses must be positive"))
    return mass
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
end

function _ares(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    if rho_mol_m3 == 0
        return zero(T + rho_mol_m3 + sum(x))
    end

    d = _diameters(T, sigma, epsilon)
    rho_number_A3 = rho_mol_m3 * N_A * 1.0e-30
    prefactor = (pi / 6) * rho_number_A3

    z0 = prefactor * sum(x .* m)
    z1 = prefactor * sum(x .* m .* d)
    z2 = prefactor * sum(x .* m .* d.^2)
    z3 = prefactor * sum(x .* m .* d.^3)
    one_minus_eta = one(z3) - z3
    mbar = sum(x .* m)

    ahs = (
        3 * z1 * z2 / one_minus_eta +
        z2^3 / (z3 * one_minus_eta^2) +
        (z2^3 / z3^2 - z0) * log(one_minus_eta)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        dij = d[i] / 2
        gii = 1 / one_minus_eta +
              3 * dij * z2 / one_minus_eta^2 +
              2 * (dij * z2)^2 / one_minus_eta^3
        ahc -= x[i] * (m[i] - 1) * log(gii)
    end

    ai = Vector{typeof(mbar)}(undef, 7)
    bi = Vector{typeof(mbar)}(undef, 7)
    chain1 = (mbar - 1) / mbar
    chain2 = (mbar - 2) / mbar
    for j in 1:7
        ai[j] = _A[j, 1] + chain1 * _A[j, 2] +
                chain1 * chain2 * _A[j, 3]
        bi[j] = _B[j, 1] + chain1 * _B[j, 2] +
                chain1 * chain2 * _B[j, 3]
    end

    I1 = zero(z3 + mbar)
    I2 = zero(z3 + mbar)
    eta_power = one(z3)
    for j in 1:7
        I1 += ai[j] * eta_power
        I2 += bi[j] * eta_power
        eta_power *= z3
    end

    order1 = zero(T + sum(x))
    order2 = zero(T + sum(x))
    n = length(x)
    for i in 1:n, j in 1:n
        sigma_ij = (sigma[i] + sigma[j]) / 2
        epsilon_ij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        common = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        order1 += common * epsilon_ij / T
        order2 += common * (epsilon_ij / T)^2
    end

    c1den = 1 +
        mbar * (8z3 - 2z3^2) / one_minus_eta^4 +
        (1 - mbar) *
        (20z3 - 27z3^2 + 12z3^3 - 2z3^4) /
        ((one_minus_eta * (2 - z3))^2)
    C1 = 1 / c1den

    adisp = -2pi * rho_number_A3 * I1 * order1 -
            pi * rho_number_A3 * mbar * C1 * I2 * order2

    return ahc + adisp
end

function _eta_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6) * N_A * 1.0e-30 * sum(x .* m .* d.^3)
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    rho == 0 && return 1.0
    factor = _eta_factor(T, x, m, sigma, epsilon)
    eta = factor * rho
    perturbed_rho = (eta + im * _CSTEP) / factor
    derivative_eta = imag(_ares(
        T, perturbed_rho, x, m, sigma, epsilon, kij
    )) / _CSTEP
    return 1 + eta * derivative_eta
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, z)
    n = length(x)
    result = Vector{Float64}(undef, n)
    if !(isfinite(z) && z > 0)
        fill!(result, NaN)
        return result
    end

    for i in 1:n
        amounts = ComplexF64.(x)
        amounts[i] += im * _CSTEP
        ntotal = sum(amounts)
        composition = amounts ./ ntotal
        perturbed_rho = rho * ntotal
        total_ares = ntotal * _ares(
            T, perturbed_rho, composition, m, sigma, epsilon, kij
        )
        mu_res_over_RT = imag(total_ares) / _CSTEP
        result[i] = mu_res_over_RT - log(z)
    end
    return result
end

function _thermo(T, rho, x, m, sigma, epsilon, kij)
    a = real(_ares(T, rho, x, m, sigma, epsilon, kij))
    z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    pressure = rho * R * T * z

    dadt = imag(_ares(
        complex(T, _CSTEP), rho, x, m, sigma, epsilon, kij
    )) / _CSTEP

    if isfinite(z) && z > 0
        hres = R * T * (-T * dadt + z - 1)
        sres = R * (-T * dadt - a + log(z))
        lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, z)
    else
        hres = NaN
        sres = NaN
        lnphi = fill(NaN, length(x))
    end

    return (
        a=a,
        z=z,
        P=pressure,
        dadt=dadt,
        hres=hres,
        sres=sres,
        lnphi=lnphi
    )
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    factor = _eta_factor(T, x, m, sigma, epsilon)
    rho = eta / factor
    z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * z
end

function _safe_pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    try
        value = _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
        return isfinite(value) ? value : NaN
    catch
        return NaN
    end
end

function _bisect_eta(T, target, x, m, sigma, epsilon, kij,
                     left, right, fleft, fright)
    if fleft == 0
        return left
    elseif fright == 0
        return right
    end

    for _ in 1:100
        middle = (left + right) / 2
        fmiddle = _safe_pressure_eta(
            T, middle, x, m, sigma, epsilon, kij
        ) - target
        isfinite(fmiddle) || return (left + right) / 2

        if abs(fmiddle) <= 1.0e-11 * max(target, 1.0) ||
           abs(right - left) <= 1.0e-13 * max(middle, 1.0e-6)
            return middle
        end

        if signbit(fmiddle) == signbit(fleft)
            left = middle
            fleft = fmiddle
        else
            right = middle
            fright = fmiddle
        end
    end
    return (left + right) / 2
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    logarithmic = 10.0 .^ collect(range(-12.0, -2.0; length=110))
    linear = collect(range(0.0101, ETA_MAX; length=360))
    grid = vcat(logarithmic, linear)

    roots_eta = Float64[]
    previous_eta = grid[1]
    previous_f = _safe_pressure_eta(
        T, previous_eta, x, m, sigma, epsilon, kij
    ) - target

    tolerance = 1.0e-10 * max(target, 1.0)
    if isfinite(previous_f) && abs(previous_f) <= tolerance
        push!(roots_eta, previous_eta)
    end

    for eta in @view grid[2:end]
        current_f = _safe_pressure_eta(
            T, eta, x, m, sigma, epsilon, kij
        ) - target

        if isfinite(current_f)
            if abs(current_f) <= tolerance
                push!(roots_eta, eta)
            elseif isfinite(previous_f) &&
                   signbit(current_f) != signbit(previous_f)
                push!(roots_eta, _bisect_eta(
                    T, target, x, m, sigma, epsilon, kij,
                    previous_eta, eta, previous_f, current_f
                ))
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) > 1.0e-7 * max(eta, 1.0e-6)
            push!(unique_eta, eta)
        end
    end

    factor = _eta_factor(T, x, m, sigma, epsilon)
    return [eta / factor for eta in unique_eta]
end

function _failure_state(n)
    return (
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density.
External units are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, kv =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)

    isfinite(rho_mol_m3) && rho_mol_m3 >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))

    if rho_mol_m3 == 0
        return (
            P_Pa=0.0,
            Z=1.0,
            Ares_J_mol=0.0,
            converged=true
        )
    end

    eta = _eta_factor(T_K, xv, mv, sv, ev) * rho_mol_m3
    if !(isfinite(eta) && eta > 0 && eta < ETA_MAX)
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    a = real(_ares(T_K, rho_mol_m3, xv, mv, sv, ev, kv))
    z = _zfactor(T_K, rho_mol_m3, xv, mv, sv, ev, kv)
    pressure = rho_mol_m3 * R * T_K * z
    converged = all(isfinite, (a, z, pressure))

    return (
        P_Pa=pressure,
        Z=z,
        Ares_J_mol=R * T_K * a,
        converged=converged
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous PC-SAFT state. `phase` is `"stable"`, `"vapor"`,
or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xv, mv, sv, ev, kv =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    _validate_molar_mass(molar_mass_g_mol, length(xv))

    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    roots = _density_roots(T_K, P_Pa, xv, mv, sv, ev, kv)
    isempty(roots) && return _failure_state(length(xv))

    rho = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        energies = Float64[]
        for candidate in roots
            a = real(_ares(T_K, candidate, xv, mv, sv, ev, kv))
            z = _zfactor(T_K, candidate, xv, mv, sv, ev, kv)
            if isfinite(z) && z > 0
                push!(energies, R * T_K * (a + z - 1 - log(z)))
            else
                push!(energies, Inf)
            end
        end
        roots[argmin(energies)]
    end

    th = _thermo(T_K, rho, xv, mv, sv, ev, kv)
    phi = exp.(th.lnphi)
    pressure_error = abs(th.P - P_Pa) / max(P_Pa, 1.0)
    converged = pressure_error <= 1.0e-7 &&
                all(isfinite, (
                    rho, th.z, th.a, th.hres, th.sres
                )) &&
                all(isfinite, th.lnphi)

    return (
        rho_mol_m3=rho,
        Z=th.z,
        Ares_J_mol=R * T_K * th.a,
        Hres_J_mol=th.hres,
        Sres_J_mol_K=th.sres,
        lnphi=th.lnphi,
        phi=phi,
        converged=converged
    )
end

function _logsumexp(values)
    finite_values = filter(isfinite, values)
    isempty(finite_values) && return -Inf
    largest = maximum(finite_values)
    return largest + log(sum(exp(v - largest) for v in finite_values))
end

function _bubble_eval(P, T, x, m, sigma, epsilon, kij, y_start)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(liquid_roots) && return nothing
    rho_liquid = last(liquid_roots)
    z_liquid = _zfactor(T, rho_liquid, x, m, sigma, epsilon, kij)
    isfinite(z_liquid) && z_liquid > 0 || return nothing
    lnphi_liquid = _lnphi(
        T, rho_liquid, x, m, sigma, epsilon, kij, z_liquid
    )
    all(isfinite, lnphi_liquid) || return nothing

    y = max.(Float64.(y_start), 0.0)
    sum(y) > 0 || (y .= x)
    y ./= sum(y)

    converged_y = false
    rho_vapor = NaN
    for _ in 1:80
        vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return nothing
        rho_vapor = first(vapor_roots)
        z_vapor = _zfactor(T, rho_vapor, y, m, sigma, epsilon, kij)
        isfinite(z_vapor) && z_vapor > 0 || return nothing
        lnphi_vapor = _lnphi(
            T, rho_vapor, y, m, sigma, epsilon, kij, z_vapor
        )
        all(isfinite, lnphi_vapor) || return nothing

        logweights = Vector{Float64}(undef, 2)
        for i in 1:2
            logweights[i] = x[i] == 0 ? -Inf :
                log(x[i]) + lnphi_liquid[i] - lnphi_vapor[i]
        end
        logsum = _logsumexp(logweights)
        isfinite(logsum) || return nothing
        y_new = exp.(logweights .- logsum)

        if maximum(abs.(y_new .- y)) < 1.0e-10
            y = y_new
            converged_y = true
            break
        end
        y .= 0.5 .* y .+ 0.5 .* y_new
        y ./= sum(y)
    end
    converged_y || return nothing

    vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
    isempty(vapor_roots) && return nothing
    rho_vapor = first(vapor_roots)
    z_vapor = _zfactor(T, rho_vapor, y, m, sigma, epsilon, kij)
    isfinite(z_vapor) && z_vapor > 0 || return nothing
    lnphi_vapor = _lnphi(
        T, rho_vapor, y, m, sigma, epsilon, kij, z_vapor
    )
    all(isfinite, lnphi_vapor) || return nothing

    logweights = Vector{Float64}(undef, 2)
    for i in 1:2
        logweights[i] = x[i] == 0 ? -Inf :
            log(x[i]) + lnphi_liquid[i] - lnphi_vapor[i]
    end
    logsum = _logsumexp(logweights)
    isfinite(logsum) || return nothing
    y_final = exp.(logweights .- logsum)

    rho_liquid > rho_vapor * (1 + 1.0e-7) || return nothing

    return (
        F=logsum,
        y=y_final,
        rho_liquid=rho_liquid,
        rho_vapor=rho_vapor
    )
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

function _bubble_result(P, evaluation, converged)
    y = max.(evaluation.y, 0.0)
    y ./= sum(y)
    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=evaluation.rho_liquid,
        rho_vapor_mol_m3=evaluation.rho_vapor,
        converged=converged
    )
end

function _refine_bubble(T, x, m, sigma, epsilon, kij,
                        low, high)
    loglow = log(low.P)
    loghigh = log(high.P)
    flow = low.F
    best_P = abs(low.F) <= abs(high.F) ? low.P : high.P
    best_eval = abs(low.F) <= abs(high.F) ? low.eval : high.eval

    for _ in 1:75
        logmid = (loglow + loghigh) / 2
        pressure = exp(logmid)
        yguess = (low.eval.y .+ high.eval.y) ./ 2
        evaluation = _bubble_eval(
            pressure, T, x, m, sigma, epsilon, kij, yguess
        )
        if evaluation === nothing
            evaluation = _bubble_eval(
                pressure, T, x, m, sigma, epsilon, kij, low.eval.y
            )
        end
        evaluation === nothing &&
            return _bubble_result(best_P, best_eval, false)

        if abs(evaluation.F) < abs(best_eval.F)
            best_P = pressure
            best_eval = evaluation
        end
        if abs(evaluation.F) < 1.0e-9 ||
           abs(loghigh - loglow) < 1.0e-10
            return _bubble_result(
                pressure, evaluation, abs(evaluation.F) < 1.0e-7
            )
        end

        if signbit(evaluation.F) == signbit(flow)
            loglow = logmid
            flow = evaluation.F
            low = (P=pressure, F=evaluation.F, eval=evaluation)
        else
            loghigh = logmid
            high = (P=pressure, F=evaluation.F, eval=evaluation)
        end
    end

    return _bubble_result(
        best_P, best_eval, abs(best_eval.F) < 1.0e-7
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal bubble point for a binary non-associating
mixture.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xv, mv, sv, ev, kv =
        _validate_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    previous = nothing
    yguess = copy(xv)

    for log10P in range(-2.0, 10.0; length=97)
        pressure = 10.0^log10P
        evaluation = _bubble_eval(
            pressure, T_K, xv, mv, sv, ev, kv, yguess
        )

        if evaluation === nothing
            previous = nothing
            yguess = copy(xv)
            continue
        end

        yguess = evaluation.y
        if abs(evaluation.F) < 1.0e-9
            return _bubble_result(pressure, evaluation, true)
        end

        current = (
            P=pressure,
            F=evaluation.F,
            eval=evaluation
        )
        if previous !== nothing &&
           signbit(current.F) != signbit(previous.F)
            return _refine_bubble(
                T_K, xv, mv, sv, ev, kv, previous, current
            )
        end
        previous = current
    end

    return _bubble_failure()
end

end