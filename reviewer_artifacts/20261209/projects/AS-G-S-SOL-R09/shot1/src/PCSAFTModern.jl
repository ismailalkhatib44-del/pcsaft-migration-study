module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74045

const ACOEFF = [
     0.91056314451539   -0.30840169182720   -0.09061483509767
     0.63612814494991    0.18605311591713    0.45278428063920
     2.68613478913903   -2.50300472586548    0.59627007280101
   -26.5473624914884    21.4197936296668    -1.72418291311787
    97.7592087835073   -65.2558853303492    -4.13021125311661
  -159.591540865600     83.3186804808856    13.7766318697211
    91.2977740839123   -33.7469229297323    -8.67284703679646
]

const BCOEFF = [
     0.72409469413165    -0.57554980753450     0.09768831158356
     2.23827918609380     0.69950955214436    -0.25575749816100
    -4.00258494846342     3.89256733895307    -9.15585615297321
   -21.0035768148465    -17.2154716477721     20.6420759743972
    26.8556413626615    192.672264465250     -38.8044300520628
   206.551338406619    -161.826461648765      93.626774076981
  -355.602356122080    -165.207693455561     -29.6669055851473
]

function _prepare(T, x, m, sigma, epsilon, kij; pressure=nothing)
    T isa Real || throw(ArgumentError("temperature must be real"))
    isfinite(T) && T > 0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    if pressure !== nothing
        pressure isa Real || throw(ArgumentError("pressure must be real"))
        isfinite(pressure) && pressure > 0 ||
            throw(ArgumentError("pressure must be positive and finite"))
    end

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    1 <= n <= 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n ||
        throw(DimensionMismatch("m must have the same length as x"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K must have the same length as x"))

    all(isfinite, xv) ||
        throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("composition cannot contain negative values"))

    sx = sum(xv)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-6 ||
        throw(ArgumentError("composition must sum to one"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive and finite"))
    all(v -> isfinite(v) && v > 0, sv) ||
        throw(ArgumentError("all sigma_A values must be positive and finite"))
    all(v -> isfinite(v) && v > 0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive and finite"))

    kij isa AbstractMatrix ||
        throw(DimensionMismatch("kij must be a square matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be ncomp by ncomp"))

    kv = Float64.(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            kv[i, j] < 1.0 ||
                throw(ArgumentError("kij must be less than one"))
        end
    end

    return Float64(T), xv, mv, sv, ev, kv
end

function _check_molar_mass(molar_mass, n)
    mm = Float64.(collect(molar_mass))
    length(mm) == n ||
        throw(DimensionMismatch("molar_mass_g_mol must have the same length as x"))
    all(v -> isfinite(v) && v > 0, mm) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    return mm
end

@inline function _poly(coeff, eta)
    value = coeff[7]
    for i in 6:-1:1
        value = muladd(value, eta, coeff[i])
    end
    return value
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(rho) && rho >= 0)
        return (ares=NaN, Z=NaN, eta=NaN)
    elseif rho == 0
        return (ares=0.0, Z=1.0, eta=0.0)
    end

    n = length(x)
    d = similar(sigma)
    @inbounds for i in 1:n
        d[i] = sigma[i] *
               (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    S0 = 0.0
    S1 = 0.0
    S2 = 0.0
    S3 = 0.0
    @inbounds for i in 1:n
        xm = x[i] * m[i]
        S0 += xm
        S1 += xm * d[i]
        S2 += xm * d[i]^2
        S3 += xm * d[i]^3
    end

    rhoN = rho * N_A / ANGSTROM3_PER_M3
    q = (pi / 6.0) * rhoN
    eta = q * S3

    if !(isfinite(eta) && 0 <= eta < 0.999999)
        return (ares=NaN, Z=NaN, eta=eta)
    end

    om = 1.0 - eta
    logom = log1p(-eta)
    mbar = S0

    ahs = 3.0 * q * S1 * S2 / (S0 * om) +
          q * S2^3 / (S0 * S3 * om^2) +
          (S2^3 / (S0 * S3^2) - 1.0) * logom

    gdiag = Vector{Float64}(undef, n)
    dgdiag = Vector{Float64}(undef, n)

    @inbounds for i in 1:n
        dij = 0.5 * d[i]
        b = dij * S2 / S3
        gdiag[i] = inv(om) +
                   3.0 * b * eta / om^2 +
                   2.0 * b^2 * eta^2 / om^3
        dgdiag[i] = inv(om^2) +
                    3.0 * b * (inv(om^2) + 2.0 * eta / om^3) +
                    4.0 * b^2 * eta / om^3 +
                    6.0 * b^2 * eta^2 / om^4
    end

    ahc = mbar * ahs
    zchain = 0.0

    @inbounds for i in 1:n
        ahc += x[i] * (1.0 - m[i]) * log(gdiag[i])
        zchain += x[i] * (1.0 - m[i]) *
                  eta * dgdiag[i] / gdiag[i]
    end

    afactor = (mbar - 1.0) / mbar
    bfactor = (mbar - 2.0) / mbar
    ap = Vector{Float64}(undef, 7)
    bp = Vector{Float64}(undef, 7)

    @inbounds for j in 1:7
        ap[j] = ACOEFF[j, 1] +
                afactor * ACOEFF[j, 2] +
                afactor * bfactor * ACOEFF[j, 3]
        bp[j] = BCOEFF[j, 1] +
                afactor * BCOEFF[j, 2] +
                afactor * bfactor * BCOEFF[j, 3]
    end

    I1 = _poly(ap, eta)
    I2 = _poly(bp, eta)
    detaI1 = 0.0
    detaI2 = 0.0
    epow = 1.0

    @inbounds for j in 0:6
        detaI1 += (j + 1.0) * ap[j + 1] * epow
        detaI2 += (j + 1.0) * bp[j + 1] * epow
        epow *= eta
    end

    order1 = 0.0
    order2 = 0.0

    @inbounds for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        common =
            x[i] * x[j] * m[i] * m[j] * sigmaij^3
        eT = epsilonij / T
        order1 += common * eT
        order2 += common * eT^2
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) /
           ((om * (2.0 - eta))^2)

    C1 = inv(cden)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 -
         48.0 * eta + 40.0) /
        ((om * (2.0 - eta))^3)
    )

    adisp = -2.0 * pi * rhoN * I1 * order1 -
            pi * rhoN * mbar * C1 * I2 * order2

    zhs = mbar * (
        eta / om +
        3.0 * q * S1 * S2 / (S0 * om^2) +
        q^2 * S2^3 * (3.0 - eta) / (S0 * om^3)
    )

    zdisp = -2.0 * pi * rhoN * detaI1 * order1 -
            pi * rhoN * mbar *
            (C1 * detaI2 + C2 * eta * I2) * order2

    return (
        ares=ahc + adisp,
        Z=1.0 + zhs + zchain + zdisp,
        eta=eta,
    )
end

@inline function _pressure_value(
    T,
    rho,
    x,
    m,
    sigma,
    epsilon,
    kij,
)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * c.Z
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij,
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)

    rho_mol_m3 isa Real ||
        throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("density must be positive and finite"))

    c = _core(T, rho, xv, mv, sv, ev, kv)
    valid =
        isfinite(c.ares) &&
        isfinite(c.Z) &&
        c.eta < ETA_LIMIT

    return (
        P_Pa=valid ? rho * R * T * c.Z : NaN,
        Z=valid ? c.Z : NaN,
        Ares_J_mol=valid ? R * T * c.ares : NaN,
        converged=valid,
    )
end

function _rho_limit(T, x, m, sigma, epsilon)
    S3 = 0.0
    @inbounds for i in eachindex(x)
        d = sigma[i] *
            (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        S3 += x[i] * m[i] * d^3
    end

    conversion =
        (pi / 6.0) * N_A / ANGSTROM3_PER_M3 * S3
    return ETA_LIMIT / conversion
end

function _density_roots(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
)
    rhomax = _rho_limit(T, x, m, sigma, epsilon)
    etas = vcat(
        exp.(range(log(1.0e-12), log(1.0e-2), length=240)),
        collect(range(1.0e-2, ETA_LIMIT, length=700)),
    )
    rhos = etas .* (rhomax / ETA_LIMIT)
    roots = Float64[]

    previous_rho = rhos[1]
    previous_f =
        _pressure_value(
            T,
            previous_rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
        ) - P

    for idx in 2:length(rhos)
        current_rho = rhos[idx]
        current_f =
            _pressure_value(
                T,
                current_rho,
                x,
                m,
                sigma,
                epsilon,
                kij,
            ) - P

        if isfinite(previous_f) &&
           isfinite(current_f) &&
           signbit(previous_f) != signbit(current_f)

            lo = previous_rho
            hi = current_rho
            flo = previous_f
            root = 0.5 * (lo + hi)

            for _ in 1:90
                root = 0.5 * (lo + hi)
                fm =
                    _pressure_value(
                        T,
                        root,
                        x,
                        m,
                        sigma,
                        epsilon,
                        kij,
                    ) - P

                if !isfinite(fm)
                    hi = root
                    continue
                end

                if abs(fm) <= max(1.0e-7, 1.0e-11 * P) ||
                   (hi - lo) <=
                   1.0e-12 * max(root, 1.0)
                    break
                end

                if signbit(fm) == signbit(flo)
                    lo = root
                    flo = fm
                else
                    hi = root
                end
            end

            h = 1.0e-5
            rp = min(
                root * (1.0 + h),
                rhomax * (1.0 - 1.0e-10),
            )
            rm = root * (1.0 - h)
            dp = (
                _pressure_value(
                    T,
                    rp,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                ) -
                _pressure_value(
                    T,
                    rm,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                )
            ) / (rp - rm)

            if isfinite(dp) &&
               dp > 0 &&
               all(
                   r ->
                       abs(r - root) >
                       1.0e-7 * max(root, 1.0),
                   roots,
               )
                push!(roots, root)
            end
        end

        previous_rho = current_rho
        previous_f = current_f
    end

    sort!(roots)
    return roots
end

function _lnphi(
    T,
    rho,
    x,
    m,
    sigma,
    epsilon,
    kij,
    Z,
)
    n = length(x)
    result = Vector{Float64}(undef, n)
    h = 2.0e-5

    function total_ares(delta, k)
        nt = 1.0 + delta
        xn = copy(x)
        xn[k] += delta
        xn ./= nt
        return nt *
               _core(
                   T,
                   rho * nt,
                   xn,
                   m,
                   sigma,
                   epsilon,
                   kij,
               ).ares
    end

    @inbounds for k in 1:n
        fm2 = total_ares(-2.0h, k)
        fm1 = total_ares(-h, k)
        fp1 = total_ares(h, k)
        fp2 = total_ares(2.0h, k)

        mures =
            (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) /
            (12.0h)
        result[k] = mures - log(Z)
    end

    return result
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
        converged=false,
    )
end

function _state_prepared(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    phase,
)
    roots =
        _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) &&
        return _failure_state(length(x))

    rho = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        best_rho = first(roots)
        best_g = Inf

        for r in roots
            c = _core(T, r, x, m, sigma, epsilon, kij)
            if isfinite(c.Z) && c.Z > 0
                gres =
                    c.ares + c.Z - 1.0 - log(c.Z)
                if gres < best_g
                    best_g = gres
                    best_rho = r
                end
            end
        end

        best_rho
    end

    c = _core(T, rho, x, m, sigma, epsilon, kij)
    if !(
        isfinite(c.ares) &&
        isfinite(c.Z) &&
        c.Z > 0 &&
        c.eta < ETA_LIMIT
    )
        return _failure_state(length(x))
    end

    h = 2.0e-5
    am2 =
        _core(
            T * exp(-2.0h),
            rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
        ).ares
    am1 =
        _core(
            T * exp(-h),
            rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
        ).ares
    ap1 =
        _core(
            T * exp(h),
            rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
        ).ares
    ap2 =
        _core(
            T * exp(2.0h),
            rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
        ).ares

    dadt_logT =
        (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) /
        (12.0h)

    hres_RT = -dadt_logT + c.Z - 1.0
    sres_R = -dadt_logT - c.ares
    lnphi =
        _lnphi(
            T,
            rho,
            x,
            m,
            sigma,
            epsilon,
            kij,
            c.Z,
        )

    valid = all(isfinite, lnphi)

    return (
        rho_mol_m3=valid ? rho : NaN,
        Z=valid ? c.Z : NaN,
        Ares_J_mol=valid ? R * T * c.ares : NaN,
        Hres_J_mol=valid ? R * T * hres_RT : NaN,
        Sres_J_mol_K=valid ? R * sres_R : NaN,
        lnphi=valid ? lnphi : fill(NaN, length(x)),
        phi=valid ?
            exp.(clamp.(lnphi, -700.0, 700.0)) :
            fill(NaN, length(x)),
        converged=valid,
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
    T, xv, mv, sv, ev, kv =
        _prepare(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij;
            pressure=P_Pa,
        )

    _check_molar_mass(
        molar_mass_g_mol,
        length(xv),
    )

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(
            ArgumentError(
                "phase must be \"stable\", \"vapor\", or \"liquid\"",
            ),
        )

    return _state_prepared(
        T,
        Float64(P_Pa),
        xv,
        mv,
        sv,
        ev,
        kv,
        ph,
    )
end

function _failure_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

function _bubble_residual(
    T,
    P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    yseed,
)
    liquid =
        _state_prepared(
            T,
            P,
            x,
            m,
            sigma,
            epsilon,
            kij,
            "liquid",
        )

    liquid.converged ||
        return (false, NaN, yseed, NaN, NaN)

    y = copy(yseed)
    y ./= sum(y)
    vapor = _failure_state(2)
    logS = NaN

    for _ in 1:50
        vapor =
            _state_prepared(
                T,
                P,
                y,
                m,
                sigma,
                epsilon,
                kij,
                "vapor",
            )

        vapor.converged ||
            return (false, NaN, y, NaN, NaN)

        liquid.rho_mol_m3 >
        1.01 * vapor.rho_mol_m3 ||
            return (false, NaN, y, NaN, NaN)

        logweights =
            log.(max.(x, 1.0e-300)) .+
            liquid.lnphi .-
            vapor.lnphi
        shift = maximum(logweights)
        weights = exp.(logweights .- shift)
        scaled_sum = sum(weights)
        yn = weights ./ scaled_sum
        logS = shift + log(scaled_sum)

        if maximum(abs.(yn .- y)) < 2.0e-10
            y = yn
            vapor =
                _state_prepared(
                    T,
                    P,
                    y,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    "vapor",
                )

            vapor.converged ||
                return (false, NaN, y, NaN, NaN)

            logweights =
                log.(max.(x, 1.0e-300)) .+
                liquid.lnphi .-
                vapor.lnphi
            shift = maximum(logweights)
            weights = exp.(logweights .- shift)
            logS = shift + log(sum(weights))
            y = weights ./ sum(weights)

            return (
                true,
                logS,
                y,
                liquid.rho_mol_m3,
                vapor.rho_mol_m3,
            )
        end

        y .= 0.5 .* y .+ 0.5 .* yn
        y ./= sum(y)
    end

    return (
        false,
        logS,
        y,
        liquid.rho_mol_m3,
        vapor.converged ?
            vapor.rho_mol_m3 :
            NaN,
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
    T, x, mv, sv, ev, kv =
        _prepare(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij,
        )

    length(x) == 2 ||
        throw(
            ArgumentError(
                "bubble_point requires exactly two components",
            ),
        )

    _check_molar_mass(molar_mass_g_mol, 2)

    pressures =
        exp.(
            range(
                log(10.0),
                log(1.0e9),
                length=100,
            ),
        )

    yseed = copy(x)
    previous = nothing
    bracket = nothing

    for P in pressures
        trial =
            _bubble_residual(
                T,
                P,
                x,
                mv,
                sv,
                ev,
                kv,
                yseed,
            )

        if trial[1]
            yseed = trial[3]

            if abs(trial[2]) < 1.0e-9
                return (
                    P_Pa=P,
                    y_vapor=trial[3],
                    rho_liquid_mol_m3=trial[4],
                    rho_vapor_mol_m3=trial[5],
                    converged=true,
                )
            end

            if previous !== nothing &&
               signbit(previous[2]) !=
               signbit(trial[2])
                bracket = (
                    previous[1],
                    P,
                    previous[3],
                    trial[3],
                )
                break
            end

            previous = (P, trial[2], trial[3])
        end
    end

    bracket === nothing &&
        return _failure_bubble()

    Plo, Phi, ylo, yhi = bracket
    best = nothing

    for _ in 1:75
        Pmid = sqrt(Plo * Phi)
        ystart = 0.5 .* (ylo .+ yhi)
        trial =
            _bubble_residual(
                T,
                Pmid,
                x,
                mv,
                sv,
                ev,
                kv,
                ystart,
            )

        trial[1] || return _failure_bubble()
        best = (Pmid, trial)

        if abs(trial[2]) < 2.0e-9 ||
           abs(log(Phi / Plo)) < 2.0e-10
            return (
                P_Pa=Pmid,
                y_vapor=trial[3] ./ sum(trial[3]),
                rho_liquid_mol_m3=trial[4],
                rho_vapor_mol_m3=trial[5],
                converged=true,
            )
        end

        lowtrial =
            _bubble_residual(
                T,
                Plo,
                x,
                mv,
                sv,
                ev,
                kv,
                ylo,
            )

        lowtrial[1] || return _failure_bubble()

        if signbit(lowtrial[2]) ==
           signbit(trial[2])
            Plo = Pmid
            ylo = trial[3]
        else
            Phi = Pmid
            yhi = trial[3]
        end
    end

    best === nothing && return _failure_bubble()
    Pbest, trial = best

    return (
        P_Pa=Pbest,
        y_vapor=trial[3] ./ sum(trial[3]),
        rho_liquid_mol_m3=trial[4],
        rho_vapor_mol_m3=trial[5],
        converged=abs(trial[2]) < 1.0e-7,
    )
end

end