module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const A3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7404

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]

const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _validate(T, P, x, m, sigma, epsilon, mw, kij)
    T > 0 || throw(ArgumentError("temperature must be positive"))
    P > 0 || throw(ArgumentError("pressure must be positive"))

    n = length(x)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be n-by-n"))

    all(isfinite, x) || throw(ArgumentError("composition is not finite"))
    all(isfinite, m) && all(m .> 0) ||
        throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, sigma) && all(sigma .> 0) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, epsilon) && all(epsilon .> 0) ||
        throw(ArgumentError("epsilon_K must contain positive finite values"))
    all(isfinite, mw) && all(mw .> 0) ||
        throw(ArgumentError("molar masses must contain positive finite values"))
    all(isfinite, kij) || throw(ArgumentError("kij is not finite"))
    all(x .>= 0) || throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    maximum(abs.(kij .- transpose(kij))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kij))) <= 1e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))

    Float64.(x ./ sx), Float64.(m), Float64.(sigma),
    Float64.(epsilon), Float64.(mw), Matrix{Float64}(kij)
end

function _validate_pressure(T, rho, x, m, sigma, epsilon, kij)
    rho > 0 || throw(ArgumentError("molar density must be positive"))
    _validate(T, 1.0, x, m, sigma, epsilon,
              ones(Float64, length(x)), kij)
end

_diameter(T, sigma, epsilon) =
    sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    A0 .+ q1 .* A1 .+ q2 .* A2,
    B0 .+ q1 .* B1 .+ q2 .* B2
end

function _poly(c, η)
    value = 0.0
    power = 1.0
    for v in c
        value += v * power
        power *= η
    end
    value
end

function _state_at_eta(T, η, x, m, sigma, epsilon, kij)
    0 < η < ETA_MAX || return (valid=false,)

    d = _diameter(T, sigma, epsilon)
    mbar = dot(x, m)
    s3bar = dot(x .* m, d .^ 3)
    s3bar > 0 || return (valid=false,)

    rhoA = 6η / (π * s3bar)
    ξ0 = π / 6 * rhoA * dot(x, m)
    ξ1 = π / 6 * rhoA * dot(x .* m, d)
    ξ2 = π / 6 * rhoA * dot(x .* m, d .^ 2)
    ξ3 = π / 6 * rhoA * s3bar
    om = 1 - ξ3
    om > 0 || return (valid=false,)

    Zhs = ξ3 / om +
          3ξ1 * ξ2 / (ξ0 * om^2) +
          (3ξ2^3 - ξ3 * ξ2^3) / (ξ0 * om^3)

    gii = similar(d)
    rho_dgii = similar(d)

    for i in eachindex(d)
        q = d[i] / 2
        gii[i] = 1 / om +
                 3q * ξ2 / om^2 +
                 2q^2 * ξ2^2 / om^3

        rho_dgii[i] = ξ3 / om^2 +
                      q * (3ξ2 / om^2 + 6ξ2 * ξ3 / om^3) +
                      q^2 * (4ξ2^2 / om^3 + 6ξ2^2 * ξ3 / om^4)
    end

    all(isfinite, gii) && all(gii .> 0) || return (valid=false,)

    Zhc = mbar * Zhs -
          sum(x[i] * (m[i] - 1) * rho_dgii[i] / gii[i]
              for i in eachindex(x))

    den = 1 +
          mbar * (8η - 2η^2) / (1 - η)^4 +
          (1 - mbar) *
          (20η - 27η^2 + 12η^3 - 2η^4) /
          ((1 - η)^2 * (2 - η)^2)

    den != 0 || return (valid=false,)
    C1 = 1 / den
    C2 = -C1^2 *
         (mbar * (-4η^2 + 20η + 8) / (1 - η)^5 +
          (1 - mbar) *
          (2η^3 + 12η^2 - 48η + 40) /
          ((1 - η)^3 * (2 - η)^3))

    n = length(x)
    sij = Matrix{Float64}(undef, n, n)
    eij = Matrix{Float64}(undef, n, n)
    q1mix = 0.0
    q2mix = 0.0

    for i in 1:n, j in 1:n
        sij[i, j] = (sigma[i] + sigma[j]) / 2
        eij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        eij[i, j] > 0 || return (valid=false,)

        weight = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        q1mix += weight * eij[i, j] / T
        q2mix += weight * (eij[i, j] / T)^2
    end

    ac, bc = _coefficients(mbar)
    I1 = _poly(ac, η)
    I2 = _poly(bc, η)
    dηηI1 = sum((i + 1) * ac[i + 1] * η^i for i in 0:6)
    dηηI2 = sum((i + 1) * bc[i + 1] * η^i for i in 0:6)

    Zdisp = -2π * rhoA * dηηI1 * q1mix -
            π * rhoA * mbar * (C1 * dηηI2 + C2 * η * I2) * q2mix

    Z = 1 + Zhc + Zdisp
    Z > 0 && isfinite(Z) || return (valid=false,)

    ahs = (3ξ1 * ξ2 / om +
           ξ2^3 / (ξ3 * om^2) +
           (ξ2^3 / ξ3^2 - ξ0) * log(om)) / ξ0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1) * log(gii[i])
              for i in eachindex(x))

    adisp = -2π * rhoA * I1 * q1mix -
            π * rhoA * mbar * C1 * I2 * q2mix

    ares = ahc + adisp
    isfinite(ares) || return (valid=false,)

    (
        valid=true,
        rhoA=rhoA,
        eta=η,
        z=Z,
        ares=ares
    )
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij)
    rho > 0 || return (valid=false,)
    d = _diameter(T, sigma, epsilon)
    rhoA = rho * NA * A3_TO_M3
    η = π / 6 * rhoA * dot(x .* m, d .^ 3)
    0 < η < ETA_MAX || return (valid=false,)

    result = _state_at_eta(T, η, x, m, sigma, epsilon, kij)
    result.valid || return result
    merge(result, (rho_mol=rho,))
end

function _pressure_eta(T, η, x, m, sigma, epsilon, kij)
    s = _state_at_eta(T, η, x, m, sigma, epsilon, kij)
    s.valid || return NaN
    rho = s.rhoA / (NA * A3_TO_M3)
    s.z * R * T * rho
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    grid = sort!(unique!(vcat(
        collect(10.0 .^ range(-12, -2, length=420)),
        collect(range(0.0101, ETA_MAX - 1e-9, length=900))
    )))

    roots = Float64[]
    ηprev = grid[1]
    fprev = _pressure_eta(T, ηprev, x, m, sigma, epsilon, kij) - P

    for ηnext in grid[2:end]
        fnext = _pressure_eta(T, ηnext, x, m, sigma, epsilon, kij) - P

        if isfinite(fprev) && isfinite(fnext) && fprev * fnext <= 0
            lo, hi = ηprev, ηnext
            flo = fprev

            for _ in 1:140
                mid = (lo + hi) / 2
                fm = _pressure_eta(T, mid, x, m, sigma, epsilon, kij) - P

                if !isfinite(fm) || flo * fm <= 0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end

                abs(hi - lo) <= 2e-13 * max(mid, 1e-8) && break
            end

            root = (lo + hi) / 2
            isempty(roots) ||
                abs(root - roots[end]) <= 1e-7 * max(root, 1e-6) ||
                push!(roots, root)
            isempty(roots) && push!(roots, root)
        end

        ηprev, fprev = ηnext, fnext
    end

    roots
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij, abase)
    n = length(x)
    d = zeros(n)

    for k in 1:n
        h = max(1e-7, 1e-5 * max(abs(x[k]), 1.0))

        if x[k] > h
            xp, xm = copy(x), copy(x)
            xp[k] += h
            xm[k] -= h
            sp = _state_at_density(T, rho, xp, m, sigma, epsilon, kij)
            sm = _state_at_density(T, rho, xm, m, sigma, epsilon, kij)

            if sp.valid && sm.valid
                d[k] = (sp.ares - sm.ares) / (2h)
            end
        else
            xp = copy(x)
            xp[k] += h
            sp = _state_at_density(T, rho, xp, m, sigma, epsilon, kij)

            if sp.valid
                d[k] = (sp.ares - abase) / h
            end
        end
    end

    d
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return (converged=false,)

    candidates = filter(s -> s.valid && s.z > 0,
        [_state_at_eta(T, η, x, m, sigma, epsilon, kij) for η in roots])
    isempty(candidates) && return (converged=false,)

    chosen =
        phase == "vapor" ? candidates[argmin(getfield.(candidates, :eta))] :
        phase == "liquid" ? candidates[argmax(getfield.(candidates, :eta))] :
        candidates[argmin([
            s.ares + s.z - 1 - log(s.z) for s in candidates
        ])]

    rho = chosen.rhoA / (NA * A3_TO_M3)
    hT = max(1e-6, 1e-4 * T)
    plus = _state_at_density(T + hT, rho, x, m, sigma, epsilon, kij)
    minus = _state_at_density(T - hT, rho, x, m, sigma, epsilon, kij)
    plus.valid && minus.valid || return (converged=false,)

    da_dT = (plus.ares - minus.ares) / (2hT)
    da_dx = _composition_derivatives(
        T, rho, x, m, sigma, epsilon, kij, chosen.ares
    )
    weighted = dot(x, da_dx)
    mu = chosen.ares .+ chosen.z .- 1 .+ da_dx .- weighted
    lnphi = mu .- log(chosen.z)

    (
        converged=true,
        rho_mol_m3=rho,
        Z=chosen.z,
        Ares_J_mol=R * T * chosen.ares,
        Hres_J_mol=R * T * (-T * da_dT + chosen.z - 1),
        # The public convention is the residual entropy at fixed molar volume:
        # Sres/R = -T (∂ares/∂T)_rho - ares.
        Sres_J_mol_K=R * (-T * da_dT - chosen.ares),
        lnphi=lnphi,
        phi=exp.(lnphi),
        eta=chosen.eta
    )
end

function _failed(n)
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
    T, P = Float64(T_K), Float64(P_Pa)
    xx, mm, ss, ee, mw, kk =
        _validate(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    result = _phase_state(T, P, xx, mm, ss, ee, kk, ph)
    result.converged || return _failed(length(xx))

    mass_density = result.rho_mol_m3 * dot(xx, mw) / 1000
    merge(result, (
        rho_kg_m3=mass_density,
        mass_density_kg_m3=mass_density
    ))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, rho = Float64(T_K), Float64(rho_mol_m3)
    xx, mm, ss, ee, _, kk =
        _validate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

    result = _state_at_density(T, rho, xx, mm, ss, ee, kk)
    result.valid || return (
        P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false
    )

    (
        P_Pa=result.z * R * T * rho,
        Z=result.z,
        Ares_J_mol=R * T * result.ares,
        converged=true
    )
end

_logistic(v) = v >= 0 ? 1 / (1 + exp(-v)) : exp(v) / (1 + exp(v))
_logit(y) = log(y / (1 - y))

function _bubble_residual(T, logP, v, x, m, sigma, epsilon, kij)
    P = exp(logP)
    y1 = _logistic(v)
    y = [y1, 1 - y1]

    liquid = _phase_state(T, P, x, m, sigma, epsilon, kij, "liquid")
    vapor = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
    liquid.converged && vapor.converged || return nothing

    f = [
        log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
    ]
    f, liquid, vapor
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    length(x_liquid) == 2 ||
        throw(ArgumentError("bubble_point requires a binary system"))

    T = Float64(T_K)
    x, mm, ss, ee, _, kk =
        _validate(T, 1.0, x_liquid, m, sigma_A, epsilon_K,
                  molar_mass_g_mol, kij)

    0 < x[1] < 1 ||
        throw(ArgumentError("bubble composition must be strictly interior"))

    logP = log(1.0e5)
    v = _logit(x[1])
    last = nothing
    ok = false

    for _ in 1:120
        current = _bubble_residual(T, logP, v, x, mm, ss, ee, kk)
        current === nothing && break

        f, liquid, vapor = current
        last = (liquid, vapor)

        if norm(f, Inf) < 1e-8
            ok = true
            break
        end

        hu, hv = 1e-4, 1e-4
        pu = _bubble_residual(T, logP + hu, v, x, mm, ss, ee, kk)
        pv = _bubble_residual(T, logP, v + hv, x, mm, ss, ee, kk)
        (pu === nothing || pv === nothing) && break

        ju = (pu[1] - f) / hu
        jv = (pv[1] - f) / hv
        detj = ju[1] * jv[2] - ju[2] * jv[1]
        abs(detj) > 1e-14 || break

        dP = (-f[1] * jv[2] + f[2] * jv[1]) / detj
        dv = (-ju[1] * f[2] + ju[2] * f[1]) / detj
        oldnorm = norm(f)
        accepted = false

        for λ in (1.0, 0.5, 0.25, 0.1, 0.05, 0.01)
            lp = clamp(logP + λ * dP, log(1.0), log(1.0e10))
            vv = clamp(v + λ * dv, -30.0, 30.0)
            trial = _bubble_residual(T, lp, vv, x, mm, ss, ee, kk)

            if trial !== nothing && norm(trial[1]) < oldnorm
                logP, v = lp, vv
                accepted = true
                break
            end
        end

        accepted || break
    end

    if !ok || last === nothing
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