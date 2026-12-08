module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANG3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7405

const A0 = [
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
]
const A1 = [
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323
]
const A2 = [
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646
]
const B0 = [
    0.72409469413165, 2.2382791861, -4.0025849485,
    -21.003576815, 26.855641363, 206.55133841, -355.60235612
]
const B1 = [
    -0.57554980753450, 0.6995095521, 3.8925673390,
    -17.215471648, 192.67226447, -161.82646165, -165.20769346
]
const B2 = [
    0.09768831158356, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077, -29.666905585
]

function _vector(v, name)
    if v isa Number
        return [Float64(v)]
    end
    try
        return Float64.(collect(v))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
end

function _matrix(v, name)
    try
        return Float64.(v)
    catch
        throw(ArgumentError("$name must be a numeric matrix"))
    end
end

function _validate(T, P, x, m, sigma, epsilon, mass, kij;
                   pressure_required=true)
    TT = Float64(T)
    PP = Float64(P)
    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    mw = _vector(mass, "molar_mass_g_mol")
    kk = _matrix(kij, "kij")

    n = length(xx)
    (n == 1 || n == 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar masses have the wrong length"))
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    isfinite(TT) && TT > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))

    if pressure_required
        isfinite(PP) && PP > 0.0 ||
            throw(ArgumentError("pressure must be positive and finite"))
    end

    all(isfinite, xx) && all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("composition must be nonnegative and finite"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx

    all(isfinite, mm) && all(z -> z > 0.0, mm) ||
        throw(ArgumentError("m must be positive and finite"))
    all(isfinite, ss) && all(z -> z > 0.0, ss) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ee) && all(z -> z > 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be positive and finite"))
    all(isfinite, mw) && all(z -> z > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kk[i, i]) < 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    if n > 1
        for i in 1:(n - 1)
            for j in (i + 1):n
                abs(kk[i, j] - kk[j, i]) < 1.0e-10 ||
                    throw(ArgumentError("kij must be symmetric"))
            end
        end
    end

    return TT, PP, xx, mm, ss, ee, mw, kk
end

function _diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    q = (mbar - 1.0) / mbar
    r = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    return A0 .+ q .* A1 .+ r .* A2,
           B0 .+ q .* B1 .+ r .* B2
end

function _thermo(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return (valid=false, p=NaN, z=NaN, a=NaN)

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    mbar = dot(x, m)

    c = pi / 6.0
    q0 = c * mbar
    q1 = c * dot(x .* m, d)
    q2 = c * dot(x .* m, d .^ 2)
    q3 = c * dot(x .* m, d .^ 3)

    rho_a = rho * NA * ANG3_TO_M3
    eta = rho_a * q3

    (eta > 0.0 && eta < ETA_MAX) ||
        return (valid=false, p=NaN, z=NaN, a=NaN)

    z0 = rho_a * q0
    z1 = rho_a * q1
    z2 = rho_a * q2
    one_eta = 1.0 - eta

    sigij = zeros(Float64, n, n)
    uij = zeros(Float64, n, n)
    dij = zeros(Float64, n, n)

    for i in 1:n
        for j in 1:n
            sigij[i, j] = 0.5 * (sigma[i] + sigma[j])
            uij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        end
    end

    gij = zeros(Float64, n, n)
    dgijdeta = zeros(Float64, n, n)

    for i in 1:n
        for j in 1:n
            gij[i, j] = 1.0 / one_eta +
                3.0 * dij[i, j] * z2 / one_eta^2 +
                2.0 * (dij[i, j] * z2)^2 / one_eta^3

            dgijdeta[i, j] = 1.0 / one_eta^2 +
                3.0 * dij[i, j] * z2 * (1.0 + eta) /
                (eta * one_eta^3) +
                (dij[i, j] * z2 / one_eta^2)^2 *
                (4.0 + 2.0 * eta) / eta
        end
    end

    zhs = mbar * (
        eta / one_eta +
        3.0 * z1 * z2 / (z0 * one_eta^2) +
        z2^3 * (3.0 - eta) / (z0 * one_eta^3)
    )

    zhc = 0.0
    for i in 1:n
        zhc += x[i] * (1.0 - m[i]) * eta *
            dgijdeta[i, i] / gij[i, i]
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    eta_power = 1.0

    for j in 0:6
        I1 += acoef[j + 1] * eta_power
        I2 += bcoef[j + 1] * eta_power
        d_eta_I1 += acoef[j + 1] * (j + 1) * eta_power
        d_eta_I2 += bcoef[j + 1] * (j + 1) * eta_power
        eta_power *= eta
    end

    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            base = x[i] * x[j] * m[i] * m[j] * sigij[i, j]^3
            order1 += base * uij[i, j] / T
            order2 += base * (uij[i, j] / T)^2
        end
    end

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (one_eta * (2.0 - eta))^2
    )

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_eta * (2.0 - eta))^3
    )

    zdisp = -2.0 * pi * rho_a * d_eta_I1 * order1 -
        pi * rho_a * mbar * order2 *
        (c2 * I2 * eta + c1 * d_eta_I2)

    fhs = mbar * (
        3.0 * z1 * z2 / one_eta +
        z2^3 / (eta * one_eta^2) +
        (z2^3 / eta^2 - z0) * log(one_eta)
    ) / z0

    fhc = 0.0
    for i in 1:n
        fhc += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    fdsp = -2.0 * pi * rho_a * I1 * order1 -
        pi * rho_a * c1 * mbar * I2 * order2

    z = 1.0 + zhs + zhc + zdisp
    a = fhs + fhc + fdsp
    p = z * rho * R * T

    isfinite(z) && isfinite(a) && isfinite(p) && z > 0.0 ||
        return (valid=false, p=NaN, z=NaN, a=NaN)

    return (valid=true, p=p, z=z, a=a)
end

function _eta_grid()
    low = [10.0^(-12.0 + 10.0 * i / 239.0) for i in 0:239]
    high = [0.01 + (ETA_MAX - 0.01) * i / 760.0 for i in 1:760]
    return vcat(low, high)
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    q3 = pi / 6.0 * dot(x .* m, d .^ 3)
    rho_factor = q3 * NA * ANG3_TO_M3

    rho_factor > 0.0 || return Float64[]

    roots = Float64[]
    last_eta = 0.0
    last_f = 0.0
    have_previous = false

    for eta in _eta_grid()
        rho = eta / rho_factor
        th = _thermo(T, rho, x, m, sigma, epsilon, kij)

        if !th.valid
            have_previous = false
            continue
        end

        f = th.p - P

        if have_previous && f * last_f < 0.0
            lo = last_eta
            hi = eta
            flo = last_f

            for _ in 1:90
                mid = 0.5 * (lo + hi)
                tm = _thermo(T, mid / rho_factor, x, m, sigma, epsilon, kij)

                if !tm.valid
                    hi = mid
                    continue
                end

                fm = tm.p - P
                if abs(fm) <= 1.0e-11 * max(P, 1.0)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end

            push!(roots, 0.5 * (lo + hi) / rho_factor)
        end

        last_eta = eta
        last_f = f
        have_previous = true
    end

    sort!(roots)
    unique_roots = Float64[]

    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-7 * max(root, 1.0)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _phase_name(phase)
    if phase isa Symbol
        return String(phase)
    elseif phase isa AbstractString
        return String(phase)
    end
    throw(ArgumentError("phase must be stable, vapor, or liquid"))
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) &&
        return (ok=false, rho=NaN, thermo=nothing)

    ph = _phase_name(phase)
    idx = 1

    if ph == "vapor"
        idx = 1
    elseif ph == "liquid"
        idx = length(roots)
    elseif ph == "stable"
        best = 1
        best_g = Inf

        for i in eachindex(roots)
            th = _thermo(T, roots[i], x, m, sigma, epsilon, kij)
            g = th.a + th.z - 1.0 - log(th.z)
            if g < best_g
                best_g = g
                best = i
            end
        end
        idx = best
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end

    rho = roots[idx]
    return (
        ok=true,
        rho=rho,
        thermo=_thermo(T, rho, x, m, sigma, epsilon, kij)
    )
end

function _partial_a(T, rho, x, m, sigma, epsilon, kij, k)
    h = 1.0e-5
    x0 = x[k]

    if x0 > 2.0 * h
        xp = copy(x)
        xm = copy(x)
        xpp = copy(x)
        xmm = copy(x)

        xp[k] = x0 + h
        xm[k] = x0 - h
        xpp[k] = x0 + 2.0 * h
        xmm[k] = x0 - 2.0 * h

        return (
            -_thermo(T, rho, xpp, m, sigma, epsilon, kij).a +
            8.0 * _thermo(T, rho, xp, m, sigma, epsilon, kij).a -
            8.0 * _thermo(T, rho, xm, m, sigma, epsilon, kij).a +
            _thermo(T, rho, xmm, m, sigma, epsilon, kij).a
        ) / (12.0 * h)
    end

    f0 = _thermo(T, rho, x, m, sigma, epsilon, kij).a
    vals = Float64[]

    for j in 1:4
        xt = copy(x)
        xt[k] = x0 + j * h
        push!(vals, _thermo(T, rho, xt, m, sigma, epsilon, kij).a)
    end

    return (
        -25.0 * f0 + 48.0 * vals[1] - 36.0 * vals[2] +
        16.0 * vals[3] - 3.0 * vals[4]
    ) / (12.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, th)
    partial = [
        _partial_a(T, rho, x, m, sigma, epsilon, kij, k)
        for k in eachindex(x)
    ]

    common = -dot(x, partial)
    lp = similar(x)

    for k in eachindex(x)
        mu = common + partial[k] + th.a + th.z - 1.0
        lp[k] = mu - log(th.z)
    end

    return lp
end

function _phase(T, P, x, m, sigma, epsilon, kij, phase)
    selected = _select_root(T, P, x, m, sigma, epsilon, kij, phase)

    selected.ok ||
        return (ok=false, rho=NaN, lnphi=Float64[], thermo=nothing)

    lp = _lnphi(T, selected.rho, x, m, sigma, epsilon, kij,
                selected.thermo)

    return (
        ok=true,
        rho=selected.rho,
        lnphi=lp,
        thermo=selected.thermo
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, P, xx, mm, ss, ee, mw, kk =
        _validate(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                  molar_mass_g_mol, kij)

    ph = _phase_name(phase)
    selected = _phase(T, P, xx, mm, ss, ee, kk, ph)

    if !selected.ok
        nanv = fill(NaN, length(xx))
        return (
            rho_mol_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            phi=nanv,
            lnphi=nanv,
            mass_density_kg_m3=NaN,
            converged=false,
            phase=ph
        )
    end

    rho = selected.rho
    th = selected.thermo

    h = min(max(1.0e-5, T * 1.0e-4), 0.2 * T)
    am2 = _thermo(T - 2.0 * h, rho, xx, mm, ss, ee, kk).a
    am1 = _thermo(T - h, rho, xx, mm, ss, ee, kk).a
    ap1 = _thermo(T + h, rho, xx, mm, ss, ee, kk).a
    ap2 = _thermo(T + 2.0 * h, rho, xx, mm, ss, ee, kk).a

    dadt = (-ap2 + 8.0 * ap1 - 8.0 * am1 + am2) / (12.0 * h)
    sres = R * (-T * dadt - th.a + log(th.z))
    hres = R * T * (-T * dadt + th.z - 1.0)

    lp = selected.lnphi
    phi = exp.(clamp.(lp, -700.0, 700.0))
    mwmix = dot(xx, mw)

    return (
        rho_mol_m3=rho,
        Z=th.z,
        Ares_J_mol=R * T * th.a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        phi=phi,
        lnphi=lp,
        mass_density_kg_m3=rho * mwmix / 1000.0,
        converged=true,
        phase=ph
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                           epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("density must be positive and finite"))

    n = length(_vector(x, "composition"))
    dummy_mass = ones(Float64, n)

    T, _, xx, mm, ss, ee, _, kk =
        _validate(T_K, 1.0, x, m, sigma_A, epsilon_K,
                  dummy_mass, kij)

    th = _thermo(T, rho, xx, mm, ss, ee, kk)

    if !th.valid
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    return (
        P_Pa=th.p,
        Z=th.z,
        Ares_J_mol=R * T * th.a,
        converged=true
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x1 = Float64(x_liquid)
    isfinite(x1) && 0.0 <= x1 <= 1.0 ||
        throw(ArgumentError("x_liquid must lie between zero and one"))

    length(_vector(m, "m")) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    xliq = [x1, 1.0 - x1]
    T, _, xx, mm, ss, ee, _, kk =
        _validate(T_K, 1.0, xliq, m, sigma_A, epsilon_K,
                  molar_mass_g_mol, kij)

    P = 1.0e5
    y = copy(xx)
    liquid = nothing
    vapor = nothing

    for trial in (1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6,
                  1.0e7, 1.0e8)
        ltrial = _phase(T, trial, xx, mm, ss, ee, kk, "liquid")
        vtrial = _phase(T, trial, y, mm, ss, ee, kk, "vapor")
        if ltrial.ok && vtrial.ok
            P = trial
            liquid = ltrial
            vapor = vtrial
            break
        end
    end

    if liquid === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    for _ in 1:100
        liquid = _phase(T, P, xx, mm, ss, ee, kk, "liquid")
        vapor = _phase(T, P, y, mm, ss, ee, kk, "vapor")

        if !(liquid.ok && vapor.ok)
            P = min(1.0e10, max(1.0e1, 1.5 * P))
            continue
        end

        logK = liquid.lnphi .- vapor.lnphi
        K = exp.(clamp.(logK, -100.0, 100.0))
        vapor_target = xx .* K
        sum_target = sum(vapor_target)

        if !(isfinite(sum_target) && sum_target > 0.0)
            break
        end

        ytarget = vapor_target ./ sum_target
        residual = log(sum_target)
        Ptarget = clamp(P * exp(clamp(residual, -1.5, 1.5)),
                        1.0e1, 1.0e10)

        if abs(residual) < 1.0e-8 &&
           maximum(abs.(ytarget .- y)) < 1.0e-8
            return (
                P_Pa=P,
                y_vapor=ytarget,
                rho_liquid_mol_m3=liquid.rho,
                rho_vapor_mol_m3=vapor.rho,
                converged=true
            )
        end

        y = 0.5 .* y .+ 0.5 .* ytarget
        P = sqrt(P * Ptarget)
    end

    return (
        P_Pa=P,
        y_vapor=y,
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=false
    )
end

end