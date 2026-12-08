module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7404

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, -165.20769346, -29.666905585]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _validate(T, P, x, m, sigma, epsilon, molarmass, kij)
    T > 0 || throw(ArgumentError("temperature must be positive"))
    P > 0 || throw(ArgumentError("pressure must be positive"))

    n = length(x)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(molarmass) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n-by-n matrix"))

    all(isfinite, x) ||
        throw(ArgumentError("composition contains non-finite values"))
    all(isfinite, m) && all(m .> 0) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, sigma) && all(sigma .> 0) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, epsilon) && all(epsilon .> 0) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))
    all(isfinite, molarmass) && all(molarmass .> 0) ||
        throw(ArgumentError("molar masses must contain positive finite values"))
    all(x .>= 0) ||
        throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))

    maximum(abs.(kij .- transpose(kij))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kij))) <= 1e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))

    return Float64.(x ./ sx), Float64.(m), Float64.(sigma),
           Float64.(epsilon), Float64.(molarmass), Matrix{Float64}(kij)
end

function _validate_pressure(T, rho, x, m, sigma, epsilon, kij)
    rho > 0 || throw(ArgumentError("molar density must be positive"))
    return _validate(T, 1.0, x, m, sigma, epsilon,
                     fill(1.0, length(x)), kij)
end

_diameters(T, sigma, epsilon) =
    sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    return A0 .+ q1 .* A1 .+ q2 .* A2,
           B0 .+ q1 .* B1 .+ q2 .* B2
end

function _poly(a, eta)
    result = 0.0
    power = 1.0
    for coefficient in a
        result += coefficient * power
        power *= eta
    end
    result
end

function _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0 && eta < ETA_MAX || return (valid=false,)

    d = _diameters(T, sigma, epsilon)
    mbar = dot(x, m)
    s3 = dot(x .* m, d .^ 3)
    s3 > 0 || return (valid=false,)

    rhoA = 6 * eta / (π * s3)

    zeta0 = π / 6 * rhoA * dot(x .* m, ones(length(x)))
    zeta1 = π / 6 * rhoA * dot(x .* m, d)
    zeta2 = π / 6 * rhoA * dot(x .* m, d .^ 2)
    zeta3 = π / 6 * rhoA * dot(x .* m, d .^ 3)

    om = 1 - zeta3
    om > 0 || return (valid=false,)

    zhs = zeta3 / om +
          3 * zeta1 * zeta2 / (zeta0 * om^2) +
          (3 * zeta2^3 - zeta3 * zeta2^3) / (zeta0 * om^3)

    gii = similar(d)
    rhodg = similar(d)

    for i in eachindex(d)
        q = d[i] / 2
        gii[i] = 1 / om +
                 q * 3 * zeta2 / om^2 +
                 q^2 * 2 * zeta2^2 / om^3

        rhodg[i] = zeta3 / om^2 +
                   q * (3 * zeta2 / om^2 +
                        6 * zeta2 * zeta3 / om^3) +
                   q^2 * (4 * zeta2^2 / om^3 +
                          6 * zeta2^2 * zeta3 / om^4)
    end

    all(isfinite, gii) && all(gii .> 0) ||
        return (valid=false,)

    zhc = mbar * zhs
    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1) / gii[i] * rhodg[i]
    end

    den = 1 +
          mbar * (8 * eta - 2 * eta^2) / (1 - eta)^4 +
          (1 - mbar) *
          (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
          ((1 - eta)^2 * (2 - eta)^2)

    den != 0 || return (valid=false,)

    c1 = 1 / den
    c2 = -c1^2 *
         (mbar * (-4 * eta^2 + 20 * eta + 8) / (1 - eta)^5 +
          (1 - mbar) *
          (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          ((1 - eta)^3 * (2 - eta)^3))

    n = length(x)
    sij = Matrix{Float64}(undef, n, n)
    eij = Matrix{Float64}(undef, n, n)
    q1mix = 0.0
    q2mix = 0.0

    for i in eachindex(x), j in eachindex(x)
        sij[i, j] = (sigma[i] + sigma[j]) / 2
        eij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        eij[i, j] > 0 || return (valid=false,)

        pair = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        q1mix += pair * eij[i, j] / T
        q2mix += pair * (eij[i, j] / T)^2
    end

    a, b = _coefficients(mbar)
    I1 = _poly(a, eta)
    I2 = _poly(b, eta)

    d_eta_I1 = sum((i + 1) * a[i + 1] * eta^i for i in 0:6)
    d_eta_I2 = sum((i + 1) * b[i + 1] * eta^i for i in 0:6)

    zdisp = -2 * π * rhoA * d_eta_I1 * q1mix -
            π * rhoA * mbar *
            (c1 * d_eta_I2 + c2 * eta * I2) * q2mix

    z = 1 + zhc + zdisp
    z > 0 && isfinite(z) || return (valid=false,)

    ahs = (3 * zeta1 * zeta2 / om +
           zeta2^3 / (zeta3 * om^2) +
           (zeta2^3 / zeta3^2 - zeta0) * log(om)) / zeta0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1) * log(gii[i]) for i in eachindex(x))

    adisp = -2 * π * rhoA * I1 * q1mix -
            π * rhoA * mbar * c1 * I2 * q2mix

    ares = ahc + adisp
    isfinite(ares) || return (valid=false,)

    return (
        valid=true,
        rhoA=rhoA,
        eta=eta,
        z=z,
        ares=ares,
        diameters=d,
        gii=gii
    )
end

function _state_at_density(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0 || return (valid=false,)

    d = _diameters(T, sigma, epsilon)

    # Molar density to molecular number density in Å^-3:
    # rho_A = rho_mol * N_A * 10^-30.
    rhoA = rho_mol * NA * ANGSTROM3_TO_M3
    eta = π / 6 * rhoA * dot(x .* m, d .^ 3)

    eta > 0 && eta < ETA_MAX ||
        return (valid=false,)

    result = _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
    result.valid || return result
    merge(result, (rho_mol=rho_mol,))
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    state = _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
    state.valid || return NaN

    # Molecular number density in Å^-3 to molar density in mol m^-3.
    rho_mol = state.rhoA / (NA * ANGSTROM3_TO_M3)
    state.z * R * T * rho_mol
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = Float64[]
    append!(grid, 10 .^ range(-12, -2, length=360))
    append!(grid, collect(range(0.0101, ETA_MAX - 1e-8, length=600)))
    sort!(unique!(grid))

    roots = Float64[]
    previous_eta = grid[1]
    previous_value =
        _pressure_eta(T, previous_eta, x, m, sigma, epsilon, kij) - P

    for eta in grid[2:end]
        value = _pressure_eta(T, eta, x, m, sigma, epsilon, kij) - P

        if isfinite(value) && isfinite(previous_value) &&
           value * previous_value <= 0

            lo, hi = previous_eta, eta
            flo, fhi = previous_value, value

            for _ in 1:120
                mid = (lo + hi) / 2
                fmid = _pressure_eta(T, mid, x, m, sigma, epsilon, kij) - P

                if !isfinite(fmid)
                    hi = mid
                    fhi = fmid
                elseif abs(fmid) <= max(1e-5, 1e-11 * P)
                    lo = hi = mid
                    break
                elseif flo * fmid <= 0
                    hi = mid
                    fhi = fmid
                else
                    lo = mid
                    flo = fmid
                end
            end

            root = (lo + hi) / 2
            if isempty(roots) ||
               abs(root - roots[end]) > 1e-6 * max(root, 1e-6)
                push!(roots, root)
            end
        end

        previous_eta = eta
        previous_value = value
    end

    roots
end

function _composition_derivatives(T, rhoA, x, m, sigma, epsilon, kij, abase)
    n = length(x)
    derivatives = zeros(n)
    rho_mol = rhoA / (NA * ANGSTROM3_TO_M3)

    for k in 1:n
        h = max(1e-7, 1e-5 * max(abs(x[k]), 1.0))

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            sp = _state_at_density(T, rho_mol, xp, m, sigma, epsilon, kij)
            sm = _state_at_density(T, rho_mol, xm, m, sigma, epsilon, kij)

            if sp.valid && sm.valid
                derivatives[k] = (sp.ares - sm.ares) / (2 * h)
            else
                derivatives[k] = 0.0
            end
        else
            xp = copy(x)
            xp[k] += h
            sp = _state_at_density(T, rho_mol, xp, m, sigma, epsilon, kij)

            if sp.valid
                derivatives[k] = (sp.ares - abase) / h
            else
                derivatives[k] = 0.0
            end
        end
    end

    derivatives
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return (converged=false,)

    candidates = [
        _state_at_eta(T, eta, x, m, sigma, epsilon, kij)
        for eta in roots
    ]
    candidates = filter(state -> state.valid && state.z > 0, candidates)
    isempty(candidates) && return (converged=false,)

    chosen = if phase == "vapor"
        candidates[argmin(getfield.(candidates, :eta))]
    elseif phase == "liquid"
        candidates[argmax(getfield.(candidates, :eta))]
    else
        scores = [
            state.ares + state.z - 1 - log(state.z)
            for state in candidates
        ]
        candidates[argmin(scores)]
    end

    rho_mol = chosen.rhoA / (NA * ANGSTROM3_TO_M3)
    hT = max(1e-5, 1e-4 * T)

    plus = _state_at_density(T + hT, rho_mol, x, m, sigma, epsilon, kij)
    minus = _state_at_density(T - hT, rho_mol, x, m, sigma, epsilon, kij)
    plus.valid && minus.valid || return (converged=false,)

    da_dT = (plus.ares - minus.ares) / (2 * hT)
    da_dx = _composition_derivatives(
        T, chosen.rhoA, x, m, sigma, epsilon, kij, chosen.ares
    )

    weighted = dot(x, da_dx)
    mu = similar(x)

    for i in eachindex(x)
        mu[i] = chosen.ares + chosen.z - 1 + da_dx[i] - weighted
    end

    lnphi = mu .- log(chosen.z)
    hres = R * T * (-T * da_dT + chosen.z - 1)
    sres = R * (-T * da_dT - chosen.ares + log(chosen.z))

    return (
        converged=true,
        rho_mol_m3=rho_mol,
        rhoA=chosen.rhoA,
        eta=chosen.eta,
        Z=chosen.z,
        Ares_J_mol=R * T * chosen.ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=exp.(lnphi)
    )
end

function _failed_state(n)
    (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        eta=NaN,
        converged=false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)

    xx, mm, ss, ee, MW, kk = _validate(
        T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
    )

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    result = _phase_state(T, P, xx, mm, ss, ee, kk, ph)
    result.converged || return _failed_state(length(xx))

    Mbar = dot(xx, MW) / 1000
    mass_density = result.rho_mol_m3 * Mbar

    merge(
        result,
        (
            rho_kg_m3=mass_density,
            mass_density_kg_m3=mass_density,
            converged=true
        )
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    xx, mm, ss, ee, _, kk = _validate_pressure(
        T, rho, x, m, sigma_A, epsilon_K, kij
    )

    state = _state_at_density(T, rho, xx, mm, ss, ee, kk)
    state.valid ||
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)

    return (
        P_Pa=state.z * R * T * rho,
        Z=state.z,
        Ares_J_mol=R * T * state.ares,
        converged=true
    )
end

_logistic(v) =
    v >= 0 ? 1 / (1 + exp(-v)) : exp(v) / (1 + exp(v))

_logit(y) = log(y / (1 - y))

function _bubble_residual(T, logP, v, x, m, sigma, epsilon, kij)
    P = exp(logP)
    y1 = _logistic(v)
    y = [y1, 1 - y1]

    liquid = _phase_state(T, P, x, m, sigma, epsilon, kij, "liquid")
    vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")

    liquid.converged && vapor.converged || return nothing

    residual = [
        log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]

    residual, liquid, vapor
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    length(x_liquid) == 2 ||
        throw(ArgumentError("bubble_point is binary"))

    T = Float64(T_K)
    xx, mm, ss, ee, _, kk = _validate(
        T, 1.0, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

    0 < xx[1] < 1 ||
        throw(ArgumentError("bubble composition must be strictly interior"))

    logP = log(1.0e5)
    v = _logit(clamp(xx[1], 1e-5, 1 - 1e-5))
    converged = false
    last = nothing

    for _ in 1:100
        current = _bubble_residual(T, logP, v, xx, mm, ss, ee, kk)
        current === nothing && break

        f, liquid, vapor = current
        last = (liquid, vapor)

        norm(f, Inf) < 1e-8 &&
            (converged = true; break)

        hu = 1e-4
        hv = 1e-4

        pressure_step =
            _bubble_residual(T, logP + hu, v, xx, mm, ss, ee, kk)
        composition_step =
            _bubble_residual(T, logP, v + hv, xx, mm, ss, ee, kk)

        (pressure_step === nothing || composition_step === nothing) && break

        ju = (pressure_step[1] - f) / hu
        jv = (composition_step[1] - f) / hv

        detj = ju[1] * jv[2] - ju[2] * jv[1]
        abs(detj) > 1e-14 || break

        dlogP = (-f[1] * jv[2] + f[2] * jv[1]) / detj
        dv = (-ju[1] * f[2] + ju[2] * f[1]) / detj

        oldnorm = norm(f)
        accepted = false

        for λ in (1.0, 0.5, 0.25, 0.1, 0.05, 0.01)
            newlogP = clamp(logP + λ * dlogP, log(1.0), log(1.0e10))
            newv = clamp(v + λ * dv, -30.0, 30.0)

            trial = _bubble_residual(
                T, newlogP, newv, xx, mm, ss, ee, kk
            )

            if trial !== nothing && norm(trial[1]) < oldnorm
                logP = newlogP
                v = newv
                accepted = true
                break
            end
        end

        accepted || break
    end

    if !converged || last === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    liquid, vapor = last
    y1 = _logistic(v)

    (
        P_Pa=exp(logP),
        y_vapor=[y1, 1 - y1],
        rho_liquid_mol_m3=liquid.rho_mol_m3,
        rho_vapor_mol_m3=vapor.rho_mol_m3,
        converged=true
    )
end

end