module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ETA_MAX = 0.7405

const ACOEF = [
  0.91056314451539 -0.30840169182720 -0.09061483509767
  0.63612814494991 0.18605311591713 0.45278428063920
  2.68613478913903 -2.50300472586548 0.59627007280101
 -26.5473624914884 21.4197936296668 -1.72418291311787
 97.7592087835073 -65.2558853303492 -4.13021125311661
 -159.591540865600 83.3186804808856 13.7766318697211
 91.2977740839123 -33.7469229297323 -8.67284703679646
]

const BCOEF = [
  0.72409469413165 -0.57554980753450 0.09768831158356
  2.23827918609380 0.69950955214436 -0.25575749816200
 -4.00258494846342 3.89256733995307 -9.15585615397321
 -21.0035768148465 -17.2154716477721 20.6420759735972
 26.8556413635562 192.672264465249 -38.8044300529965
 206.551338406619 -161.826461648761 93.6267740770146
 -355.602356122080 -165.207693460561 -29.6669055851473
]

function _prepare(T, x, m, sigma, epsilon, kij; masses=nothing)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    n = length(x)
    (n == 1 || n == 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))

    xv = Float64.(x)
    mv = Float64.(m)
    sv = Float64.(sigma)
    ev = Float64.(epsilon)
    kv = Float64.(kij)

    all(isfinite, xv) || throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition cannot contain negative values"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(isfinite, mv) && all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(isfinite, sv) && all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(isfinite, ev) && all(v -> v > 0.0, ev) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))
    all(isfinite, kv) || throw(ArgumentError("kij contains a nonfinite value"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal elements must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    mm = masses === nothing ? ones(Float64, n) : Float64.(masses)
    length(mm) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be finite and positive"))

    return (
        T=Float64(T),
        x=xv,
        m=mv,
        sigma=sv,
        epsilon=ev,
        kij=kv,
        masses=mm
    )
end

function _mix(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sij = zeros(Float64, n, n)
    eij = zeros(Float64, n, n)

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (sigma[i] + sigma[j])
            eij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        end
    end

    rhoA = rho * NA * 1.0e-30
    zeta = zeros(Float64, 4)

    for q in 0:3
        zeta[q + 1] = π / 6.0 * rhoA *
                      sum(x[i] * m[i] * d[i]^q for i in 1:n)
    end

    eta = zeta[4]
    dij = zeros(Float64, n, n)
    gij = zeros(Float64, n, n)

    for i in 1:n
        for j in 1:n
            dij[i, j] = d[i] * d[j] / (d[i] + d[j])
            gij[i, j] = 1.0 / (1.0 - eta) +
                         3.0 * dij[i, j] * zeta[3] / (1.0 - eta)^2 +
                         2.0 * dij[i, j]^2 * zeta[3]^2 / (1.0 - eta)^3
        end
    end

    return (
        d=d,
        sij=sij,
        eij=eij,
        rhoA=rhoA,
        zeta=zeta,
        eta=eta,
        dij=dij,
        gij=gij,
        mbar=sum(x .* m)
    )
end

function _poly_coefficients(mbar, table)
    u = 1.0 - 1.0 / mbar
    v = u * (1.0 - 2.0 / mbar)
    result = zeros(Float64, 7)

    for i in 1:7
        result[i] = table[i, 1] + u * table[i, 2] + v * table[i, 3]
    end

    return result
end

function _c_terms(eta, mbar)
    om = 1.0 - eta
    q = 2.0 - eta

    f = (8.0 * eta - 2.0 * eta^2) / om^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * q)^2

    c1 = 1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * q)^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / om^6 +
        (1.0 - mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) / (om * q)^4
    )

    return c1, c2, c3
end

function _raw(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return nothing

    mix = _mix(T, rho, x, m, sigma, epsilon, kij)
    eta = mix.eta
    0.0 < eta < ETA_MAX || return nothing

    z0, z1, z2, z3 = mix.zeta
    om = 1.0 - eta
    mbar = mix.mbar

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    fhc = 0.0
    for i in eachindex(x)
        fhc += x[i] * (1.0 - m[i]) * log(mix.gij[i, i])
    end

    acoef = _poly_coefficients(mbar, ACOEF)
    bcoef = _poly_coefficients(mbar, BCOEF)

    I1 = sum(acoef[i + 1] * eta^i for i in 0:6)
    I2 = sum(bcoef[i + 1] * eta^i for i in 0:6)

    order1 = 0.0
    order2 = 0.0

    for i in eachindex(x)
        for j in eachindex(x)
            term = x[i] * x[j] * m[i] * m[j] * mix.sij[i, j]^3
            order1 += term * mix.eij[i, j] / T
            order2 += term * (mix.eij[i, j] / T)^2
        end
    end

    c1, c2, c3 = _c_terms(eta, mbar)

    fdisp = -2.0 * π * mix.rhoA * I1 * order1 -
            π * mix.rhoA * mbar * c1 * I2 * order2

    fres = mbar * ahs + fhc + fdisp

    zhs = mbar * (
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        z2^3 / z0 * (3.0 - eta) / om^3
    )

    zhsd = mbar * (
        1.0 / om^2 +
        3.0 * z1 * z2 / (z0 * eta) * (1.0 + eta) / om^3 +
        6.0 * z2^3 / (z0 * eta * om^4)
    )

    n = length(x)
    dg = zeros(Float64, n, n)
    d2g = zeros(Float64, n, n)
    zhc = 0.0
    zhcd = 0.0

    for i in 1:n
        for j in 1:n
            dij = mix.dij[i, j]

            dg[i, j] = 1.0 / om^2 +
                       3.0 * dij * z2 * (1.0 + eta) / (eta * om^3) +
                       (dij * z2 / om^2)^2 * (4.0 + 2.0 * eta) / eta

            d2g[i, j] = 2.0 / om^3 +
                        6.0 * dij * z2 * (2.0 + eta) / (eta * om^4) +
                        (2.0 * dij * z2 / eta)^2 *
                        (1.0 + 4.0 * eta + eta^2) / om^5
        end
    end

    for i in 1:n
        qg = dg[i, i] / mix.gij[i, i]
        factor = x[i] * (1.0 - m[i])

        zhc += factor * eta * qg
        zhcd += factor * (
            -eta * qg^2 + qg + eta * d2g[i, i] / mix.gij[i, i]
        )
    end

    edI1 = sum(acoef[i + 1] * (i + 1) * eta^i for i in 0:6)
    edI2 = sum(bcoef[i + 1] * (i + 1) * eta^i for i in 0:6)

    ed2I1 = 0.0
    ed2I2 = 0.0

    for i in 1:6
        ed2I1 += acoef[i + 1] * (i + 1) * i * eta^(i - 1)
        ed2I2 += bcoef[i + 1] * (i + 1) * i * eta^(i - 1)
    end

    zdsp = -2.0 * π * mix.rhoA * order1 * edI1 -
           π * mix.rhoA * order2 * mbar *
           (c2 * I2 * eta + c1 * edI2)

    zdspd = zdsp / eta -
            2.0 * π * mix.rhoA * order1 * ed2I1 -
            π * mix.rhoA * order2 * mbar *
            (c3 * I2 * eta + 2.0 * c2 * edI2 + c1 * ed2I2)

    Z = 1.0 + zhs + zhc + zdsp
    Zd = zhsd + zhcd + zdspd
    P = Z * R * T * rho
    Pdeta = R * T * rho / eta * (Z + eta * Zd)

    isfinite(Z) && isfinite(P) && isfinite(Pdeta) || return nothing

    return (
        eta=eta,
        rho=rho,
        rhoA=mix.rhoA,
        zeta=mix.zeta,
        d=mix.d,
        gij=mix.gij,
        sij=mix.sij,
        eij=mix.eij,
        dij=mix.dij,
        mbar=mbar,
        acoef=acoef,
        bcoef=bcoef,
        I1=I1,
        I2=I2,
        order1=order1,
        order2=order2,
        c1=c1,
        c2=c2,
        c3=c3,
        fres=fres,
        Z=Z,
        Zd=Zd,
        P_Pa=P,
        Pdeta=Pdeta
    )
end

function _segment_volume(T, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    return π / 6.0 * sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
end

function _rho_from_eta(eta, vseg)
    return eta * 1.0e30 / (NA * vseg)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    P > 0.0 || return Float64[]

    vseg = _segment_volume(T, x, m, sigma, epsilon)
    ideal_eta = P * vseg * NA * 1.0e-30 / (R * T)
    lo = max(1.0e-12, min(1.0e-3, ideal_eta * 1.0e-7))

    points = Float64[]
    llo = log10(lo)

    for j in 0:160
        push!(points, 10.0^(llo +
            (log10(1.0e-3) - llo) * j / 160.0))
    end

    for j in 1:360
        push!(points, 1.0e-3 + (ETA_MAX - 1.0e-3) * j / 360.0)
    end

    roots = Float64[]
    prev_eta = points[1]
    prev_raw = _raw(
        T, _rho_from_eta(prev_eta, vseg),
        x, m, sigma, epsilon, kij
    )
    prev_f = prev_raw === nothing ? NaN : prev_raw.P_Pa - P

    for eta in points[2:end]
        current = _raw(
            T, _rho_from_eta(eta, vseg),
            x, m, sigma, epsilon, kij
        )
        f = current === nothing ? NaN : current.P_Pa - P

        if isfinite(prev_f) && isfinite(f)
            if prev_f == 0.0
                push!(roots, prev_eta)
            elseif f == 0.0
                push!(roots, eta)
            elseif prev_f * f < 0.0
                a = prev_eta
                b = eta
                fa = prev_f

                for _ in 1:160
                    c = 0.5 * (a + b)
                    rc = _raw(
                        T, _rho_from_eta(c, vseg),
                        x, m, sigma, epsilon, kij
                    )
                    rc === nothing && break

                    fc = rc.P_Pa - P

                    if abs(fc) <= 1.0e-11 * max(P, 1.0) ||
                       abs(b - a) <= 1.0e-13
                        a = c
                        b = c
                        break
                    end

                    if fa * fc <= 0.0
                        b = c
                    else
                        a = c
                        fa = fc
                    end
                end

                push!(roots, 0.5 * (a + b))
            end
        end

        prev_eta = eta
        prev_f = f
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
           1.0e-7 * max(root, 1.0e-8)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _solve_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    selected_phase = phase isa Symbol ? String(phase) : String(phase)
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    selected = 1

    if selected_phase == "liquid"
        selected = length(roots)
    elseif selected_phase == "stable"
        best_g = Inf
        vseg = _segment_volume(T, x, m, sigma, epsilon)

        for i in eachindex(roots)
            rr = _raw(
                T, _rho_from_eta(roots[i], vseg),
                x, m, sigma, epsilon, kij
            )

            if rr !== nothing && rr.Z > 0.0
                g = R * T * (rr.fres + rr.Z - 1.0 - log(rr.Z))
                if g < best_g
                    best_g = g
                    selected = i
                end
            end
        end
    end

    vseg = _segment_volume(T, x, m, sigma, epsilon)
    eta = roots[selected]
    rho = _rho_from_eta(eta, vseg)
    rr = _raw(T, rho, x, m, sigma, epsilon, kij)
    rr === nothing && return nothing

    return (eta=eta, rho=rho, raw=rr)
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    result = zeros(Float64, n)

    function value(k, delta)
        xx = copy(x)
        xx[k] += delta
        rr = _raw(T, rho, xx, m, sigma, epsilon, kij)
        return rr === nothing ? NaN : rr.fres
    end

    for k in 1:n
        h = 1.0e-5 * max(1.0, abs(x[k]))

        if x[k] > 2.0 * h
            fm2 = value(k, -2.0 * h)
            fm1 = value(k, -h)
            fp1 = value(k, h)
            fp2 = value(k, 2.0 * h)

            result[k] = (
                fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2
            ) / (12.0 * h)
        else
            f0 = value(k, 0.0)
            f1 = value(k, h)
            f2 = value(k, 2.0 * h)
            f3 = value(k, 3.0 * h)
            f4 = value(k, 4.0 * h)

            result[k] = (
                -25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
                16.0 * f3 - 3.0 * f4
            ) / (12.0 * h)
        end
    end

    return all(isfinite, result) ? result : nothing
end

function _lnphi(raw, T, rho, x, m, sigma, epsilon, kij)
    deriv = _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    deriv === nothing && return nothing
    raw.Z > 0.0 || return nothing

    zq = -sum(x .* deriv)
    lnz = log(raw.Z)

    return [
        zq + deriv[i] + raw.fres + raw.Z - 1.0 - lnz
        for i in eachindex(x)
    ]
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = min(max(1.0e-3, 1.0e-5 * T), 0.2 * T)

    fm2 = _raw(T - 2.0 * h, rho, x, m, sigma, epsilon, kij)
    fm1 = _raw(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _raw(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _raw(T + 2.0 * h, rho, x, m, sigma, epsilon, kij)

    any(v -> v === nothing, (fm2, fm1, fp1, fp2)) && return NaN

    return (
        fm2.fres - 8.0 * fm1.fres +
        8.0 * fp1.fres - fp2.fres
    ) / (12.0 * h)
end

function _state_failure(n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        converged=false
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    isfinite(P_Pa) && P_Pa > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_name = phase isa Symbol ? String(phase) : String(phase)
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    pr = _prepare(
        T_K, x, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    sol = _solve_density(
        pr.T, Float64(P_Pa), pr.x, pr.m, pr.sigma,
        pr.epsilon, pr.kij, phase_name
    )
    sol === nothing && return _state_failure(length(pr.x))

    lp = _lnphi(
        sol.raw, pr.T, sol.rho, pr.x, pr.m,
        pr.sigma, pr.epsilon, pr.kij
    )
    lp === nothing && return _state_failure(length(pr.x))

    daT = _temperature_derivative(
        pr.T, sol.rho, pr.x, pr.m,
        pr.sigma, pr.epsilon, pr.kij
    )
    isfinite(daT) || return _state_failure(length(pr.x))

    raw = sol.raw
    Ares = R * pr.T * raw.fres
    Sres = R * (-pr.T * daT - raw.fres + log(raw.Z))
    Hres = R * pr.T * (-pr.T * daT + raw.Z - 1.0)
    mass_density = sol.rho *
                   sum(pr.x[i] * pr.masses[i] for i in eachindex(pr.x)) /
                   1000.0
    phi = exp.(lp)

    all(isfinite, phi) &&
    isfinite(mass_density) &&
    isfinite(Ares) &&
    isfinite(Hres) &&
    isfinite(Sres) ||
        return _state_failure(length(pr.x))

    return (
        rho_mol_m3=sol.rho,
        mass_density_kg_m3=mass_density,
        Z=raw.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=phi,
        lnphi=lp,
        converged=true
    )
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    pr = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    raw = _raw(
        pr.T, Float64(rho_mol_m3), pr.x, pr.m,
        pr.sigma, pr.epsilon, pr.kij
    )

    raw === nothing && return (
        P_Pa=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        converged=false
    )

    return (
        P_Pa=raw.P_Pa,
        Z=raw.Z,
        Ares_J_mol=R * pr.T * raw.fres,
        converged=true
    )
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij)
    liquid = _solve_density(
        T, P, x, m, sigma, epsilon, kij, "liquid"
    )

    liquid === nothing && return (
        ok=false, residual=NaN, y=copy(x),
        rhol=NaN, rhov=NaN
    )

    liquid_lp = _lnphi(
        liquid.raw, T, liquid.rho, x, m,
        sigma, epsilon, kij
    )

    liquid_lp === nothing && return (
        ok=false, residual=NaN, y=copy(x),
        rhol=liquid.rho, rhov=NaN
    )

    y = copy(x)
    vapor = nothing

    for _ in 1:100
        vapor = _solve_density(
            T, P, y, m, sigma, epsilon, kij, "vapor"
        )

        vapor === nothing && return (
            ok=false, residual=NaN, y=copy(y),
            rhol=liquid.rho, rhov=NaN
        )

        vapor_lp = _lnphi(
            vapor.raw, T, vapor.rho, y, m,
            sigma, epsilon, kij
        )

        vapor_lp === nothing && return (
            ok=false, residual=NaN, y=copy(y),
            rhol=liquid.rho, rhov=vapor.rho
        )

        lnK = liquid_lp .- vapor_lp
        weights = [
            x[i] * exp(clamp(lnK[i], -700.0, 700.0))
            for i in eachindex(x)
        ]
        sw = sum(weights)

        isfinite(sw) && sw > 0.0 || return (
            ok=false, residual=NaN, y=copy(y),
            rhol=liquid.rho, rhov=vapor.rho
        )

        yn = weights ./ sw

        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            vapor = _solve_density(
                T, P, y, m, sigma, epsilon, kij, "vapor"
            )

            vapor === nothing && return (
                ok=false, residual=NaN, y=copy(y),
                rhol=liquid.rho, rhov=NaN
            )

            vapor_lp = _lnphi(
                vapor.raw, T, vapor.rho, y, m,
                sigma, epsilon, kij
            )

            vapor_lp === nothing && return (
                ok=false, residual=NaN, y=copy(y),
                rhol=liquid.rho, rhov=vapor.rho
            )

            residual = sum(
                x[i] * exp(clamp(
                    liquid_lp[i] - vapor_lp[i], -700.0, 700.0
                ))
                for i in eachindex(x)
            ) - 1.0

            return (
                ok=true,
                residual=residual,
                y=copy(y),
                rhol=liquid.rho,
                rhov=vapor.rho
            )
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    return (
        ok=false,
        residual=NaN,
        y=copy(y),
        rhol=liquid.rho,
        rhov=vapor === nothing ? NaN : vapor.rho
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    pr = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    length(pr.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    vseg = _segment_volume(
        pr.T, pr.x, pr.m, pr.sigma, pr.epsilon
    )
    pscale = max(
        1.0,
        R * pr.T * 0.1e30 / (NA * vseg)
    )
    logs = range(
        log(pscale) - 18.0,
        log(pscale) + 18.0;
        length=161
    )

    previous = nothing
    bracket = nothing

    for logp in logs
        ev = _bubble_at_pressure(
            pr.T, exp(logp), pr.x, pr.m,
            pr.sigma, pr.epsilon, pr.kij
        )

        if ev.ok
            if abs(ev.residual) < 1.0e-9
                return (
                    P_Pa=exp(logp),
                    y_vapor=ev.y,
                    rho_liquid_mol_m3=ev.rhol,
                    rho_vapor_mol_m3=ev.rhov,
                    converged=true
                )
            end

            if previous !== nothing &&
               previous.residual * ev.residual < 0.0
                bracket = (previous.logp, logp, previous.ev, ev)
                break
            end

            previous = (
                logp=logp,
                residual=ev.residual,
                ev=ev
            )
        end
    end

    bracket === nothing && return (
        P_Pa=NaN,
        y_vapor=copy(pr.x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    lo, hi, elo, ehi = bracket
    best = abs(elo.residual) < abs(ehi.residual) ? elo : ehi

    for _ in 1:120
        mid = 0.5 * (lo + hi)
        em = _bubble_at_pressure(
            pr.T, exp(mid), pr.x, pr.m,
            pr.sigma, pr.epsilon, pr.kij
        )
        em.ok || break

        best = abs(em.residual) < abs(best.residual) ? em : best

        if abs(em.residual) < 1.0e-9 ||
           abs(hi - lo) < 1.0e-10
            return (
                P_Pa=exp(mid),
                y_vapor=em.y,
                rho_liquid_mol_m3=em.rhol,
                rho_vapor_mol_m3=em.rhov,
                converged=true
            )
        end

        if elo.residual * em.residual <= 0.0
            hi = mid
            ehi = em
        else
            lo = mid
            elo = em
        end
    end

    return (
        P_Pa=exp(0.5 * (lo + hi)),
        y_vapor=best.y,
        rho_liquid_mol_m3=best.rhol,
        rho_vapor_mol_m3=best.rhov,
        converged=abs(best.residual) < 1.0e-7
    )
end

end