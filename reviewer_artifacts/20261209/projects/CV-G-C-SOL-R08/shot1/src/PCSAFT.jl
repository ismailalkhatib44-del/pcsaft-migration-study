module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74045

const ACOEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767;
     0.63612814494991    0.18605311591713    0.45278428063920;
     2.68613478913903   -2.50300472586548    0.59627007280101;
   -26.5473624914884    21.4197936296668    -1.72418291311787;
    97.7592087835073   -65.2558853303492    -4.13021125311661;
  -159.591540865600     83.3186804808856    13.7766318697211;
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEFF = [
     0.72409469413165   -0.57554980753450     0.09768831158356;
     2.23827918609380    0.69950955214436    -0.25575749816100;
    -4.00258494846342    3.89256733995307    -9.15585615297321;
   -21.0035768148465   -17.2154716477721     20.6420759743972;
    26.8556413626615   192.672264465250     -38.8044300520629;
   206.551338406619   -161.826461648836      93.6267740767137;
  -355.602356122079   -165.207693455561     -29.6669055851473
]

function _vector(name, value, n)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(value) == n || throw(DimensionMismatch("$name must have length $n"))
    result = Float64.(value)
    all(isfinite, result) || throw(ArgumentError("$name contains a non-finite value"))
    return result
end

function _composition(value)
    value isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(value)
    1 <= n <= 2 || throw(ArgumentError("one or two components are supported"))
    x = Float64.(value)
    all(isfinite, x) || throw(ArgumentError("x contains a non-finite value"))
    all(v -> v >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(x)
    total > 0.0 || throw(ArgumentError("the composition sum must be positive"))
    x ./= total
    return x
end

function _interaction(value, n)
    value isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(value) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    kij = Float64.(value)
    all(isfinite, kij) || throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(kij .- transpose(kij))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(kij[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
    end
    return kij
end

function _inputs(T, xvalue, mvalue, sigmavalue, epsilonvalue, kijvalue)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))
    x = _composition(xvalue)
    n = length(x)
    m = _vector("m", mvalue, n)
    sigma = _vector("sigma_A", sigmavalue, n)
    epsilon = _vector("epsilon_K", epsilonvalue, n)
    all(v -> v > 0.0, m) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sigma) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, epsilon) ||
        throw(ArgumentError("energy parameters must be positive"))
    kij = _interaction(kijvalue, n)
    return T, x, m, sigma, epsilon, kij
end

_diameters(T, sigma, epsilon) =
    sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))

function _packing_factor(T, rho, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rho_A3 = rho * N_A * 1.0e-30
    return (pi / 6) * rho_A3 * sum(x .* m .* d.^3)
end

function _rho_per_eta(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denominator =
        (pi / 6) * N_A * 1.0e-30 * sum(x .* m .* d.^3)
    return inv(denominator)
end

function _alpha(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_A3 = rho * N_A * 1.0e-30
    prefactor = (pi / 6) * rho_A3

    z0 = prefactor * sum(x[i] * m[i] for i in 1:n)
    z1 = prefactor * sum(x[i] * m[i] * d[i] for i in 1:n)
    z2 = prefactor * sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    z3 = prefactor * sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    mbar = sum(x[i] * m[i] for i in 1:n)
    om = one(z3) - z3

    ahs = (
        3z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        q = d[i] / 2
        gii = inv(om) + 3q * z2 / om^2 + 2q^2 * z2^2 / om^3
        ahc -= x[i] * (m[i] - 1) * log(gii)
    end

    f1 = 1 - inv(mbar)
    f2 = f1 * (1 - 2 / mbar)
    I1 = zero(ahc)
    I2 = zero(ahc)
    power = one(z3)

    for k in 1:7
        ak = ACOEFF[k, 1] +
             f1 * ACOEFF[k, 2] +
             f2 * ACOEFF[k, 3]
        bk = BCOEFF[k, 1] +
             f1 * BCOEFF[k, 2] +
             f2 * BCOEFF[k, 3]
        I1 += ak * power
        I2 += bk * power
        power *= z3
    end

    order1 = zero(ahc)
    order2 = zero(ahc)

    for i in 1:n, j in 1:n
        sigma_ij = (sigma[i] + sigma[j]) / 2
        epsilon_ij =
            sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        common =
            x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_epsilon = epsilon_ij / T
        order1 += common * reduced_epsilon
        order2 += common * reduced_epsilon^2
    end

    c1den =
        1 +
        mbar * (8z3 - 2z3^2) / om^4 +
        (1 - mbar) *
        (20z3 - 27z3^2 + 12z3^3 - 2z3^4) /
        (om * (2 - z3))^2

    c1 = inv(c1den)

    adisp =
        -2pi * rho_A3 * I1 * order1 -
        pi * rho_A3 * mbar * c1 * I2 * order2

    return ahc + adisp
end

function _basic(T, rho, x, m, sigma, epsilon, kij)
    alpha = _alpha(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20 * max(abs(rho), 1.0)
    derivative =
        imag(_alpha(T, complex(rho, h), x, m, sigma, epsilon, kij)) / h
    Z = 1 + rho * derivative
    pressure = rho * R * T * Z
    return Float64(real(pressure)), Float64(real(Z)), Float64(real(alpha))
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20 * max(abs(T), 1.0)
    return imag(
        _alpha(complex(T, h), rho, x, m, sigma, epsilon, kij)
    ) / h
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, alpha, Z)
    Z > 0.0 || return fill(NaN, length(x))
    n = length(x)
    derivatives = zeros(n)
    h = 1.0e-20

    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += im * h
        derivatives[k] =
            imag(_alpha(T, rho, xc, m, sigma, epsilon, kij)) / h
    end

    correction = sum(x[i] * derivatives[i] for i in 1:n)
    return alpha .+ (Z - 1) .+ derivatives .- correction .- log(Z)
end

function _pressure_at_eta(eta, rho_scale, T, x, m, sigma, epsilon, kij)
    rho = eta * rho_scale
    pressure, _, _ = _basic(T, rho, x, m, sigma, epsilon, kij)
    return pressure
end

function _bisect_density(
    a,
    b,
    fa,
    target,
    rho_scale,
    T,
    x,
    m,
    sigma,
    epsilon,
    kij,
)
    left = a
    right = b
    fleft = fa

    for _ in 1:90
        mid = (left + right) / 2
        fm =
            _pressure_at_eta(
                mid,
                rho_scale,
                T,
                x,
                m,
                sigma,
                epsilon,
                kij,
            ) - target

        if !isfinite(fm)
            right = mid
            continue
        end

        if abs(fm) <= max(1.0e-8 * target, 1.0e-5)
            return mid * rho_scale
        end

        if signbit(fleft) != signbit(fm)
            right = mid
        else
            left = mid
            fleft = fm
        end
    end

    return ((left + right) / 2) * rho_scale
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    rho_scale = _rho_per_eta(T, x, m, sigma, epsilon)
    low_grid = exp.(range(log(1.0e-10), log(0.02), length=90))
    high_grid = collect(range(0.0205, 0.74030, length=230))
    grid = vcat(low_grid, high_grid)

    roots = Float64[]
    previous_eta = grid[1]
    previous_f =
        _pressure_at_eta(
            previous_eta,
            rho_scale,
            T,
            x,
            m,
            sigma,
            epsilon,
            kij,
        ) - target

    for index in 2:length(grid)
        eta = grid[index]
        f =
            _pressure_at_eta(
                eta,
                rho_scale,
                T,
                x,
                m,
                sigma,
                epsilon,
                kij,
            ) - target

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, eta * rho_scale)
            elseif signbit(previous_f) != signbit(f)
                root = _bisect_density(
                    previous_eta,
                    eta,
                    previous_f,
                    target,
                    rho_scale,
                    T,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                )
                if isempty(roots) ||
                   abs(root - roots[end]) >
                   1.0e-7 * max(root, 1.0)
                    push!(roots, root)
                end
            end
        end

        previous_eta = eta
        previous_f = f
    end

    stable = Float64[]

    for rho in roots
        delta = max(1.0e-5 * rho, 1.0e-5)
        lower = max(rho - delta, rho * 0.9)
        upper = rho + delta
        pl, _, _ = _basic(T, lower, x, m, sigma, epsilon, kij)
        pu, _, _ = _basic(T, upper, x, m, sigma, epsilon, kij)
        slope = (pu - pl) / (upper - lower)

        if isfinite(slope) && slope > 0.0
            push!(stable, rho)
        end
    end

    return stable
end

function _select_density(T, target, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, target, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false, 0

    if phase == "vapor"
        return first(roots), true, length(roots)
    elseif phase == "liquid"
        return last(roots), true, length(roots)
    end

    best = roots[1]
    best_g = Inf

    for rho in roots
        _, Z, alpha = _basic(T, rho, x, m, sigma, epsilon, kij)
        if Z > 0.0
            gres = alpha + Z - 1 - log(Z)
            if gres < best_g
                best_g = gres
                best = rho
            end
        end
    end

    return best, isfinite(best_g), length(roots)
end

function _phase_state(T, pressure, x, m, sigma, epsilon, kij, phase)
    rho, ok, nroots =
        _select_density(T, pressure, x, m, sigma, epsilon, kij, phase)

    if !ok
        return (
            rho=NaN,
            Z=NaN,
            alpha=NaN,
            lnphi=fill(NaN, length(x)),
            converged=false,
            nroots=nroots,
        )
    end

    calculated_pressure, Z, alpha =
        _basic(T, rho, x, m, sigma, epsilon, kij)
    relative_error =
        abs(calculated_pressure - pressure) / max(pressure, 1.0)
    eta = _packing_factor(T, rho, x, m, sigma, epsilon)

    good =
        isfinite(Z) &&
        Z > 0.0 &&
        eta > 0.0 &&
        eta < ETA_MAX &&
        relative_error < 2.0e-7

    lnphi =
        good ?
        _lnphi(T, rho, x, m, sigma, epsilon, kij, alpha, Z) :
        fill(NaN, length(x))

    good = good && all(isfinite, lnphi)

    return (
        rho=rho,
        Z=Z,
        alpha=alpha,
        lnphi=lnphi,
        converged=good,
        nroots=nroots,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    xvalue,
    mvalue,
    sigmavalue,
    epsilonvalue,
    kijvalue,
)
    T, x, m, sigma, epsilon, kij =
        _inputs(
            T_K,
            xvalue,
            mvalue,
            sigmavalue,
            epsilonvalue,
            kijvalue,
        )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    eta = _packing_factor(T, rho, x, m, sigma, epsilon)

    if !(isfinite(eta) && 0.0 < eta < ETA_MAX)
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false,
        )
    end

    pressure, Z, alpha =
        _basic(T, rho, x, m, sigma, epsilon, kij)
    good =
        isfinite(pressure) &&
        isfinite(Z) &&
        isfinite(alpha) &&
        Z > 0.0

    return (
        P_Pa=pressure,
        Z=Z,
        Ares_J_mol=alpha * R * T,
        converged=good,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component PC-SAFT state.
"""
function evaluate_state(
    T_K,
    P_Pa,
    xvalue,
    mvalue,
    sigmavalue,
    epsilonvalue,
    molarmassvalue,
    kijvalue,
    phasevalue,
)
    T, x, m, sigma, epsilon, kij =
        _inputs(
            T_K,
            xvalue,
            mvalue,
            sigmavalue,
            epsilonvalue,
            kijvalue,
        )

    pressure = Float64(P_Pa)
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    molar_mass =
        _vector("molar_mass_g_mol", molarmassvalue, length(x))
    all(v -> v > 0.0, molar_mass) ||
        throw(ArgumentError("molar masses must be positive"))

    phase = lowercase(String(phasevalue))
    phase in ("stable", "vapor", "liquid") ||
        throw(
            ArgumentError(
                "phase must be \"stable\", \"vapor\", or \"liquid\"",
            ),
        )

    state =
        _phase_state(
            T,
            pressure,
            x,
            m,
            sigma,
            epsilon,
            kij,
            phase,
        )

    if !state.converged
        return (
            rho_mol_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(x)),
            phi=fill(NaN, length(x)),
            converged=false,
        )
    end

    alpha_T =
        _temperature_derivative(
            T,
            state.rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
        )

    Ares = state.alpha * R * T
    Hres = R * T * (-T * alpha_T + state.Z - 1)
    Sres = -R * (T * alpha_T + state.alpha)
    phi = exp.(state.lnphi)
    mass_density =
        state.rho * sum(x[i] * molar_mass[i] for i in eachindex(x)) /
        1000

    good =
        all(isfinite, (Ares, Hres, Sres, mass_density)) &&
        all(isfinite, phi)

    return (
        rho_mol_m3=state.rho,
        mass_density_kg_m3=mass_density,
        Z=state.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=state.lnphi,
        phi=phi,
        converged=good,
    )
end

function _logsumexp(values)
    maximum_value = maximum(values)
    return maximum_value +
           log(sum(exp.(values .- maximum_value)))
end

function _bubble_residual(
    T,
    pressure,
    x,
    ystart,
    m,
    sigma,
    epsilon,
    kij,
)
    liquid =
        _phase_state(
            T,
            pressure,
            x,
            m,
            sigma,
            epsilon,
            kij,
            "liquid",
        )

    liquid.converged ||
        return (
            valid=false,
            residual=NaN,
            y=copy(ystart),
            rho_l=NaN,
            rho_v=NaN,
        )

    y = copy(ystart)
    y ./= sum(y)
    map_error = Inf
    vapor = nothing

    for _ in 1:70
        vapor =
            _phase_state(
                T,
                pressure,
                y,
                m,
                sigma,
                epsilon,
                kij,
                "vapor",
            )

        vapor.converged ||
            return (
                valid=false,
                residual=NaN,
                y=y,
                rho_l=NaN,
                rho_v=NaN,
            )

        logterms =
            log.(x) .+ liquid.lnphi .- vapor.lnphi
        logsum = _logsumexp(logterms)
        target = exp.(logterms .- logsum)
        map_error = maximum(abs.(target .- y))

        if map_error < 2.0e-10
            y = target
            break
        end

        y .= 0.55 .* y .+ 0.45 .* target
        y ./= sum(y)
    end

    vapor =
        _phase_state(
            T,
            pressure,
            y,
            m,
            sigma,
            epsilon,
            kij,
            "vapor",
        )

    vapor.converged ||
        return (
            valid=false,
            residual=NaN,
            y=y,
            rho_l=NaN,
            rho_v=NaN,
        )

    logterms = log.(x) .+ liquid.lnphi .- vapor.lnphi
    logsum = _logsumexp(logterms)
    target = exp.(logterms .- logsum)
    map_error = maximum(abs.(target .- y))
    y = target

    separated = liquid.rho > 1.05 * vapor.rho
    valid =
        separated &&
        map_error < 2.0e-7 &&
        isfinite(logsum)

    return (
        valid=valid,
        residual=logsum,
        y=y,
        rho_l=liquid.rho,
        rho_v=vapor.rho,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point.
"""
function bubble_point(
    T_K,
    xvalue,
    mvalue,
    sigmavalue,
    epsilonvalue,
    molarmassvalue,
    kijvalue,
)
    T, x, m, sigma, epsilon, kij =
        _inputs(
            T_K,
            xvalue,
            mvalue,
            sigmavalue,
            epsilonvalue,
            kijvalue,
        )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(v -> v > 0.0, x) ||
        throw(
            ArgumentError(
                "both liquid mole fractions must be positive",
            ),
        )

    molar_mass = _vector("molar_mass_g_mol", molarmassvalue, 2)
    all(v -> v > 0.0, molar_mass) ||
        throw(ArgumentError("molar masses must be positive"))

    pressures =
        exp.(range(log(1.0e2), log(1.0e10), length=105))
    previous = nothing
    bracket = nothing
    best = nothing
    yguess = copy(x)

    for pressure in pressures
        result =
            _bubble_residual(
                T,
                pressure,
                x,
                yguess,
                m,
                sigma,
                epsilon,
                kij,
            )

        if result.valid
            yguess = result.y

            if best === nothing ||
               abs(result.residual) < abs(best[2].residual)
                best = (pressure, result)
            end

            if abs(result.residual) < 2.0e-9
                return (
                    P_Pa=pressure,
                    y_vapor=result.y ./ sum(result.y),
                    rho_liquid_mol_m3=result.rho_l,
                    rho_vapor_mol_m3=result.rho_v,
                    converged=true,
                )
            end

            if previous !== nothing &&
               signbit(previous[2].residual) !=
               signbit(result.residual)
                bracket =
                    (
                        previous[1],
                        pressure,
                        previous[2],
                        result,
                    )
                break
            end

            previous = (pressure, result)
        else
            previous = nothing
            yguess = copy(x)
        end
    end

    if bracket === nothing
        if best !== nothing &&
           abs(best[2].residual) < 2.0e-6
            result = best[2]
            return (
                P_Pa=best[1],
                y_vapor=result.y ./ sum(result.y),
                rho_liquid_mol_m3=result.rho_l,
                rho_vapor_mol_m3=result.rho_v,
                converged=true,
            )
        end

        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
        )
    end

    plo, phi, rlo, rhi = bracket
    final_pressure = sqrt(plo * phi)
    final_result = rlo

    for _ in 1:70
        final_pressure =
            exp((log(plo) + log(phi)) / 2)

        initial_y =
            abs(log(final_pressure / plo)) <
            abs(log(phi / final_pressure)) ? rlo.y : rhi.y

        result =
            _bubble_residual(
                T,
                final_pressure,
                x,
                initial_y,
                m,
                sigma,
                epsilon,
                kij,
            )

        if !result.valid
            return (
                P_Pa=NaN,
                y_vapor=copy(x),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false,
            )
        end

        final_result = result

        if abs(result.residual) < 2.0e-9 ||
           abs(log(phi / plo)) < 2.0e-10
            break
        end

        if signbit(rlo.residual) != signbit(result.residual)
            phi = final_pressure
            rhi = result
        else
            plo = final_pressure
            rlo = result
        end
    end

    success =
        final_result.valid &&
        abs(final_result.residual) < 2.0e-6

    return (
        P_Pa=success ? final_pressure : NaN,
        y_vapor=final_result.y ./ sum(final_result.y),
        rho_liquid_mol_m3=
            success ? final_result.rho_l : NaN,
        rho_vapor_mol_m3=
            success ? final_result.rho_v : NaN,
        converged=success,
    )
end

end