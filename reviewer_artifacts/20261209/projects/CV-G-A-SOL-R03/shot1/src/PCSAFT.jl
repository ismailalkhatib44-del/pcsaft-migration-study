module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74047

const A_COEFF = [
      0.91056314451539    -0.30840169182720   -0.09061483509767
      0.63612814494991     0.18605311591713    0.45278428063920
      2.68613478913903    -2.50300472586548    0.59627007280101
    -26.5473624914884     21.4197936296668    -1.72418291311787
     97.7592087835073    -65.2558853303492    -4.13021125311661
   -159.591540865600      83.3186804808856    13.7766318697211
     91.2977740839123    -33.7469229297323    -8.67284703679646
]

const B_COEFF = [
      0.72409469413165    -0.57554980753450     0.09768831158356
      2.23827918609380     0.69950955214436    -0.25575749816100
     -4.00258494846342     3.89256733905307    -9.15585615297321
    -21.0035768148465    -17.2154716477721     20.6420759743972
     26.8556413626615    192.672264465250     -38.8044300520629
    206.551338406619    -161.826461648764      93.6267740769686
   -355.602356122080    -165.207693455561     -29.6669055851473
]

_sigmoid(q::Float64) =
    q >= 0.0 ? 1.0 / (1.0 + exp(-q)) : exp(q) / (1.0 + exp(q))

function _logit(p::Float64)
    q = clamp(p, 1.0e-12, 1.0 - 1.0e-12)
    return log(q / (1.0 - q))
end

function _composition(x)
    xv = Float64.(collect(x))
    isempty(xv) && throw(ArgumentError("composition must not be empty"))
    all(isfinite, xv) ||
        throw(ArgumentError("composition contains a non-finite value"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx
    return xv
end

function _inputs(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    xv = _composition(x)
    n = length(xv)
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))

    length(mv) == n ||
        throw(DimensionMismatch("m and composition lengths differ"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and composition lengths differ"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and composition lengths differ"))
    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be positive and finite"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be positive and finite"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("all energy parameters must be positive and finite"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        K[i, i] = 0.0
    end

    return T, xv, mv, sv, ev, K
end

function _validate_molar_mass(molar_mass, n)
    mw = Float64.(collect(molar_mass))
    length(mw) == n ||
        throw(DimensionMismatch(
            "molar_mass_g_mol and composition lengths differ"
        ))
    all(isfinite, mw) && all(v -> v > 0.0, mw) ||
        throw(ArgumentError(
            "all molar masses must be positive and finite"
        ))
    return mw
end

function _model(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = similar(sigma)
    for i in 1:n
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
    end

    mbar = dot(x, m)
    c = 1.0 - 1.0 / mbar
    cnext = c * (1.0 - 2.0 / mbar)
    apar = A_COEFF[:, 1] .+
           c .* A_COEFF[:, 2] .+
           cnext .* A_COEFF[:, 3]
    bpar = B_COEFF[:, 1] .+
           c .* B_COEFF[:, 2] .+
           cnext .* B_COEFF[:, 3]

    moment = zeros(Float64, 4)
    for power in 0:3
        moment[power + 1] =
            (pi / 6.0) *
            sum(x[i] * m[i] * d[i]^power for i in 1:n)
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        base = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_energy = epsilonij[i, j] / T
        order1 += base * reduced_energy
        order2 += base * reduced_energy^2
    end

    return (
        ;
        T,
        x,
        m,
        sigma,
        epsilon,
        kij,
        d,
        sigmaij,
        epsilonij,
        dij,
        mbar,
        apar,
        bpar,
        moment,
        order1,
        order2
    )
end

_rho_number(rho_mol_m3) = rho_mol_m3 * N_A / 1.0e30
_rho_molar(rho_number) = rho_number * 1.0e30 / N_A

function _eta(model, rho_mol_m3)
    return model.moment[4] * _rho_number(rho_mol_m3)
end

function _rho_from_eta(model, eta)
    return _rho_molar(eta / model.moment[4])
end

function _c1_c2(eta, mbar)
    q = 1.0 - eta
    den2 = (q * (2.0 - eta))^2

    invc1 =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) / den2

    c1 = 1.0 / invc1

    deriv =
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 -
         48.0 * eta + 40.0) /
        (q * (2.0 - eta))^3

    c2 = -c1^2 * deriv
    return c1, c2
end

function _integrals(model, eta)
    I1 = 0.0
    I2 = 0.0
    eI1 = 0.0
    eI2 = 0.0

    for power in 0:6
        ep = eta^power
        I1 += model.apar[power + 1] * ep
        I2 += model.bpar[power + 1] * ep
        eI1 +=
            (power + 1) * model.apar[power + 1] * ep
        eI2 +=
            (power + 1) * model.bpar[power + 1] * ep
    end

    return I1, I2, eI1, eI2
end

function _helmholtz_z(model, rho_mol_m3)
    rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    rho = _rho_number(rho_mol_m3)
    zeta = model.moment .* rho
    z0, z1, z2, eta = zeta

    0.0 < eta < ETA_MAX ||
        throw(DomainError(
            eta,
            "packing fraction is outside the PC-SAFT fluid domain"
        ))

    q = 1.0 - eta
    n = length(model.x)
    gij = Matrix{Float64}(undef, n, n)
    dg = Matrix{Float64}(undef, n, n)

    for i in 1:n, j in 1:n
        dij = model.dij[i, j]
        gij[i, j] =
            1.0 / q +
            3.0 * dij * z2 / q^2 +
            2.0 * (dij * z2)^2 / q^3

        dg[i, j] =
            1.0 / q^2 +
            3.0 * dij * z2 * (1.0 + eta) /
            (eta * q^3) +
            (dij * z2 / q^2)^2 *
            (4.0 + 2.0 * eta) / eta
    end

    ahs =
        (
            3.0 * z1 * z2 / q +
            z2^3 / (eta * q^2) +
            (z2^3 / eta^2 - z0) * log1p(-eta)
        ) / z0

    ahc = model.mbar * ahs
    zhc_chain = 0.0

    for i in 1:n
        ahc -=
            model.x[i] * (model.m[i] - 1.0) *
            log(gij[i, i])

        zhc_chain +=
            model.x[i] * (1.0 - model.m[i]) *
            eta * dg[i, i] / gij[i, i]
    end

    I1, I2, eI1, eI2 = _integrals(model, eta)
    c1, c2 = _c1_c2(eta, model.mbar)

    adisp =
        -2.0 * pi * rho * I1 * model.order1 -
        pi * rho * model.mbar * c1 * I2 * model.order2

    ares = ahc + adisp

    zhs =
        model.mbar *
        (
            eta / q +
            3.0 * z1 * z2 / (z0 * q^2) +
            z2^3 * (3.0 - eta) / (z0 * q^3)
        )

    zdisp =
        -2.0 * pi * rho * eI1 * model.order1 -
        pi * rho * model.order2 * model.mbar *
        (c2 * I2 * eta + c1 * eI2)

    Z = 1.0 + zhs + zhc_chain + zdisp
    return ares, Z, eta
end

function _pressure(model, rho_mol_m3)
    ares, Z, eta = _helmholtz_z(model, rho_mol_m3)
    P = Z * rho_mol_m3 * R * model.T
    return P, Z, ares, eta
end

function _ares_from_raw(T, rho, x, m, sigma, epsilon, kij)
    model = _model(T, x, m, sigma, epsilon, kij)
    return first(_helmholtz_z(model, rho))
end

function _lnphi_density(model, rho_mol_m3, ares, Z)
    Z > 0.0 || return fill(NaN, length(model.x))

    ncomp = length(model.x)
    result = Vector{Float64}(undef, ncomp)
    base_n = copy(model.x)
    base_total = sum(base_n)
    volume = base_total / rho_mol_m3

    function total_residual(nvec)
        ntotal = sum(nvec)
        ntotal > 0.0 || return NaN
        all(v -> v >= 0.0, nvec) || return NaN

        xx = nvec ./ ntotal
        rr = ntotal / volume
        aa = _ares_from_raw(
            model.T,
            rr,
            xx,
            model.m,
            model.sigma,
            model.epsilon,
            model.kij
        )
        return ntotal * aa
    end

    f0 = base_total * ares

    for k in 1:ncomp
        h = 1.0e-6

        if base_n[k] > 2.0h
            np = copy(base_n)
            nm = copy(base_n)
            np[k] += h
            nm[k] -= h
            mu =
                (total_residual(np) -
                 total_residual(nm)) / (2.0h)
        else
            np = copy(base_n)
            np[k] += h
            mu = (total_residual(np) - f0) / h
        end

        result[k] = mu - log(Z)
    end

    return result
end

function _state_at_density(model, rho_mol_m3)
    P, Z, ares, eta = _pressure(model, rho_mol_m3)
    lnphi = _lnphi_density(model, rho_mol_m3, ares, Z)

    dt = max(1.0e-3, 1.0e-4 * model.T)
    ap = _ares_from_raw(
        model.T + dt,
        rho_mol_m3,
        model.x,
        model.m,
        model.sigma,
        model.epsilon,
        model.kij
    )
    am = _ares_from_raw(
        model.T - dt,
        rho_mol_m3,
        model.x,
        model.m,
        model.sigma,
        model.epsilon,
        model.kij
    )
    dadt = (ap - am) / (2.0dt)

    Ares = R * model.T * ares
    Hres = R * model.T *
           (-model.T * dadt + Z - 1.0)

    # The supplied reference convention reports residual entropy at
    # the same T and molar volume. The additional R*ln(Z) term converts
    # this quantity to the pressure-based residual entropy.
    Sres = R * (-model.T * dadt - ares)

    ok =
        isfinite(P) &&
        P > 0.0 &&
        isfinite(Z) &&
        Z > 0.0 &&
        all(isfinite, lnphi) &&
        isfinite(Ares) &&
        isfinite(Hres) &&
        isfinite(Sres)

    return (
        ;
        rho_mol_m3,
        P_Pa=P,
        Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=exp.(lnphi),
        lnphi,
        eta,
        converged=ok
    )
end

function _pressure_at_eta(model, eta)
    if !(1.0e-14 < eta < ETA_MAX)
        return NaN
    end
    rho = _rho_from_eta(model, eta)
    return first(_pressure(model, rho))
end

function _bisect_eta(model, target, left, right)
    fl = _pressure_at_eta(model, left) - target
    fr = _pressure_at_eta(model, right) - target

    if !isfinite(fl) ||
       !isfinite(fr) ||
       signbit(fl) == signbit(fr)
        return NaN
    end

    for _ in 1:100
        mid = 0.5 * (left + right)
        fm = _pressure_at_eta(model, mid) - target

        if !isfinite(fm)
            right = mid
            continue
        end

        if abs(fm) <= max(1.0e-8 * target, 1.0e-3) ||
           right - left <= 2.0e-13
            return mid
        end

        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
            fr = fm
        end
    end

    return 0.5 * (left + right)
end

function _density_roots(model, target)
    low = exp.(
        range(
            log(1.0e-12),
            log(0.01),
            length=260
        )
    )
    high = collect(
        range(
            0.0102,
            ETA_MAX - 1.0e-6,
            length=1500
        )
    )
    grid = vcat(low, high)
    roots = Float64[]

    previous_eta = grid[1]
    previous_f =
        _pressure_at_eta(model, previous_eta) - target

    for eta in grid[2:end]
        f = _pressure_at_eta(model, eta) - target

        if isfinite(previous_f) &&
           isfinite(f) &&
           signbit(previous_f) != signbit(f)
            root = _bisect_eta(
                model,
                target,
                previous_eta,
                eta
            )

            if isfinite(root) &&
               (
                   isempty(roots) ||
                   abs(root - roots[end]) > 1.0e-7
               )
                push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    return roots
end

function _dpdeta(model, eta)
    h = min(
        2.0e-5,
        0.1 * eta,
        0.1 * (ETA_MAX - eta)
    )
    h > 0.0 || return NaN

    return (
        _pressure_at_eta(model, eta + h) -
        _pressure_at_eta(model, eta - h)
    ) / (2.0h)
end

function _failed_state(n)
    values = fill(NaN, n)
    return (
        ;
        rho_mol_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=copy(values),
        lnphi=copy(values),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Inputs and
outputs use SI units except `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T, xv, mv, sv, ev, K =
        _inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be positive and finite"
        ))

    model = _model(T, xv, mv, sv, ev, K)

    try
        P, Z, ares, _ = _pressure(model, rho)
        ok =
            isfinite(P) &&
            P > 0.0 &&
            isfinite(Z) &&
            Z > 0.0

        return (
            ;
            P_Pa=P,
            Z,
            Ares_J_mol=R * T * ares,
            converged=ok
        )
    catch err
        if err isa DomainError
            return (
                ;
                P_Pa=NaN,
                Z=NaN,
                Ares_J_mol=NaN,
                converged=false
            )
        end
        rethrow()
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is
`"vapor"`, `"liquid"`, or `"stable"`.
"""
function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T, xv, mv, sv, ev, K =
        _inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    _validate_molar_mass(
        molar_mass_g_mol,
        length(xv)
    )

    Ptarget = Float64(P_Pa)
    isfinite(Ptarget) && Ptarget > 0.0 ||
        throw(ArgumentError(
            "P_Pa must be positive and finite"
        ))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    model = _model(T, xv, mv, sv, ev, K)
    roots = _density_roots(model, Ptarget)
    stable_roots = [
        eta for eta in roots
        if _dpdeta(model, eta) > 0.0
    ]

    isempty(stable_roots) &&
        return _failed_state(length(xv))

    eta =
        if phase_name == "vapor"
            minimum(stable_roots)
        elseif phase_name == "liquid"
            maximum(stable_roots)
        else
            best_eta = stable_roots[1]
            best_g = Inf

            for candidate in stable_roots
                rho = _rho_from_eta(model, candidate)
                _, Z, ares, _ = _pressure(model, rho)

                if Z > 0.0
                    gres =
                        ares + Z - 1.0 - log(Z)

                    if gres < best_g
                        best_g = gres
                        best_eta = candidate
                    end
                end
            end

            best_eta
        end

    state = _state_at_density(
        model,
        _rho_from_eta(model, eta)
    )

    pressure_ok =
        abs(state.P_Pa - Ptarget) <=
        max(1.0e-7 * Ptarget, 0.1)

    return merge(
        state,
        (; converged=state.converged && pressure_ok)
    )
end

function _at_eta(
    T,
    eta,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    try
        model = _model(
            T,
            x,
            m,
            sigma,
            epsilon,
            kij
        )
        rho = _rho_from_eta(model, eta)
        P, Z, ares, _ = _pressure(model, rho)

        if !(
            isfinite(P) &&
            P > 0.0 &&
            isfinite(Z) &&
            Z > 0.0
        )
            return nothing
        end

        lnphi =
            _lnphi_density(model, rho, ares, Z)
        all(isfinite, lnphi) || return nothing

        return (
            ;
            model,
            rho,
            P,
            Z,
            ares,
            lnphi
        )
    catch
        return nothing
    end
end

function _bubble_coordinates(q)
    eta_l =
        (ETA_MAX - 2.0e-6) * _sigmoid(q[1])
    ratio =
        0.65 * _sigmoid(q[2])
    eta_v = eta_l * ratio
    y1 = _sigmoid(q[3])
    return eta_l, eta_v, [y1, 1.0 - y1]
end

function _bubble_residual(
    q,
    T,
    x,
    m,
    sigma,
    epsilon,
    kij
)
    eta_l, eta_v, y = _bubble_coordinates(q)

    liquid = _at_eta(
        T,
        eta_l,
        x,
        m,
        sigma,
        epsilon,
        kij
    )
    vapor = _at_eta(
        T,
        eta_v,
        y,
        m,
        sigma,
        epsilon,
        kij
    )

    liquid === nothing && return nothing
    vapor === nothing && return nothing
    minimum(y) > 0.0 || return nothing

    pressure_residual =
        log(liquid.P / vapor.P)

    r1 =
        log(x[1]) +
        liquid.lnphi[1] +
        log(liquid.P) -
        log(y[1]) -
        vapor.lnphi[1] -
        log(vapor.P)

    r2 =
        log(x[2]) +
        liquid.lnphi[2] +
        log(liquid.P) -
        log(y[2]) -
        vapor.lnphi[2] -
        log(vapor.P)

    return (
        [pressure_residual, r1, r2],
        (; liquid, vapor, y, eta_l, eta_v)
    )
end

function _bubble_q(details)
    liquid_coordinate =
        details.eta_l / (ETA_MAX - 2.0e-6)
    vapor_ratio =
        details.eta_v / details.eta_l / 0.65

    return [
        _logit(liquid_coordinate),
        _logit(vapor_ratio),
        _logit(details.y[1])
    ]
end

function _bubble_newton(
    T,
    x,
    m,
    sigma,
    epsilon,
    kij;
    initial=nothing,
    seed_only=false
)
    starts = Vector{Vector{Float64}}()

    if initial !== nothing
        q0 = Float64.(collect(initial))
        if length(q0) == 3 && all(isfinite, q0)
            push!(starts, q0)
        end
    end

    if !(seed_only && !isempty(starts))
        eta_starts = (0.32, 0.38, 0.46, 0.55)
        ratio_starts = (0.008, 0.025, 0.08, 0.22)
        volatility_offsets = (2.0, 3.0, 4.0, 5.0)

        for eta0 in eta_starts,
            ratio0 in ratio_starts,
            offset in volatility_offsets

            y0 = _sigmoid(
                _logit(x[1]) + offset
            )

            push!(
                starts,
                [
                    _logit(
                        eta0 /
                        (ETA_MAX - 2.0e-6)
                    ),
                    _logit(ratio0 / 0.65),
                    _logit(y0)
                ]
            )
        end
    end

    best = nothing
    bestnorm = Inf

    for qstart in starts
        q = copy(qstart)

        for _ in 1:80
            out = _bubble_residual(
                q,
                T,
                x,
                m,
                sigma,
                epsilon,
                kij
            )
            out === nothing && break

            residual, details = out
            current_norm = norm(residual, Inf)

            if current_norm < bestnorm
                bestnorm = current_norm
                best = (copy(q), details)
            end

            if current_norm < 2.0e-8
                slope_l = _dpdeta(
                    details.liquid.model,
                    details.eta_l
                )
                slope_v = _dpdeta(
                    details.vapor.model,
                    details.eta_v
                )

                if slope_l > 0.0 &&
                   slope_v > 0.0 &&
                   details.liquid.rho >
                   details.vapor.rho
                    return details, true
                end
            end

            J = Matrix{Float64}(undef, 3, 3)
            jacobian_ok = true
            delta = 2.0e-4

            for j in 1:3
                qp = copy(q)
                qm = copy(q)
                qp[j] += delta
                qm[j] -= delta

                op = _bubble_residual(
                    qp,
                    T,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij
                )
                om = _bubble_residual(
                    qm,
                    T,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij
                )

                if op === nothing ||
                   om === nothing
                    jacobian_ok = false
                    break
                end

                J[:, j] .=
                    (op[1] .- om[1]) ./
                    (2.0delta)
            end

            jacobian_ok || break

            step = try
                -(J \ residual)
            catch
                -(
                    J' * J + 1.0e-7I
                ) \ (J' * residual)
            end

            all(isfinite, step) || break
            step .= clamp.(step, -2.5, 2.5)

            accepted = false
            scale = 1.0

            for _ in 1:16
                trial = q .+ scale .* step
                trial_out = _bubble_residual(
                    trial,
                    T,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij
                )

                if trial_out !== nothing &&
                   norm(trial_out[1], Inf) <
                   current_norm
                    q = trial
                    accepted = true
                    break
                end

                scale *= 0.5
            end

            if !accepted
                gradient = J' * residual
                gnorm = norm(gradient)

                if isfinite(gnorm) && gnorm > 0.0
                    descent =
                        -gradient / gnorm
                    scale = 0.25

                    for _ in 1:14
                        trial =
                            q .+ scale .* descent
                        trial_out = _bubble_residual(
                            trial,
                            T,
                            x,
                            m,
                            sigma,
                            epsilon,
                            kij
                        )

                        if trial_out !== nothing &&
                           norm(
                               trial_out[1],
                               Inf
                           ) < current_norm
                            q = trial
                            accepted = true
                            break
                        end

                        scale *= 0.5
                    end
                end
            end

            accepted || break
        end
    end

    return best === nothing ?
           (nothing, false) :
           (best[2], false)
end

function _bubble_continuation(
    T,
    target_x,
    m,
    sigma,
    epsilon,
    kij
)
    target = target_x[1]

    for anchor in (0.8, 0.5, 0.2)
        anchor_x = [anchor, 1.0 - anchor]

        details, solved = _bubble_newton(
            T,
            anchor_x,
            m,
            sigma,
            epsilon,
            kij
        )

        solved || continue

        if abs(anchor - target) <= 1.0e-14
            return details, true
        end

        previous = details
        path_ok = true
        path = collect(
            range(anchor, target, length=13)
        )

        for x1 in path[2:end]
            trial_x = [x1, 1.0 - x1]
            seed = _bubble_q(previous)

            next_details, next_solved =
                _bubble_newton(
                    T,
                    trial_x,
                    m,
                    sigma,
                    epsilon,
                    kij;
                    initial=seed,
                    seed_only=true
                )

            if !next_solved
                next_details, next_solved =
                    _bubble_newton(
                        T,
                        trial_x,
                        m,
                        sigma,
                        epsilon,
                        kij;
                        initial=seed
                    )
            end

            if !next_solved
                path_ok = false
                break
            end

            previous = next_details
        end

        if path_ok
            return previous, true
        end
    end

    return nothing, false
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
phase pressures and component fugacities.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T, x, mv, sv, ev, K =
        _inputs(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij
        )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    all(v -> v > 0.0, x) ||
        throw(ArgumentError(
            "binary bubble compositions must contain two positive fractions"
        ))

    _validate_molar_mass(
        molar_mass_g_mol,
        2
    )

    details, solved = _bubble_newton(
        T,
        x,
        mv,
        sv,
        ev,
        K
    )

    if !solved
        continued, continuation_solved =
            _bubble_continuation(
                T,
                x,
                mv,
                sv,
                ev,
                K
            )

        if continuation_solved
            details = continued
            solved = true
        end
    end

    if details === nothing
        return (
            ;
            P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    P = sqrt(
        details.liquid.P *
        details.vapor.P
    )
    y = details.y ./ sum(details.y)
    rho_l = details.liquid.rho
    rho_v = details.vapor.rho

    distinct =
        isfinite(P) &&
        P > 0.0 &&
        all(isfinite, y) &&
        all(v -> v > 0.0, y) &&
        rho_l > rho_v > 0.0

    return (
        ;
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=rho_l,
        rho_vapor_mol_m3=rho_v,
        converged=solved && distinct
    )
end

end