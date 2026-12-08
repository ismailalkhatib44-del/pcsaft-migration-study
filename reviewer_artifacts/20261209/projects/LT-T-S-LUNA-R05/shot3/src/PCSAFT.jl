module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const PI = π

const ACONST = [
    0.9105631445 -0.3084016918 -0.0906148351
    0.6361281449  0.1860531159  0.4527842806
    2.6861347891 -2.5030047259  0.5962700728
   -26.547362491 21.419793629 -1.7241829131
    97.759208784 -65.255885330 -4.1302112531
   -159.59154087 83.318680481 13.776631870
    91.297774084 -33.746922930 -8.6728470368
]

const BCONST = [
    0.7240946941 -0.5755498075 0.0976883116
    2.2382791861  0.6995095521 -0.2557574982
   -4.0025849485  3.8925673390 -9.1558561530
   -21.003576815 -17.215471648 20.642075974
    26.855641363 192.67226447 -38.804430052
    206.55133841 -161.82646165 93.626774077
   -355.60235612 -165.20769346 -29.666905585
]

function _validated_inputs(T_K, x, m, sigma_A, epsilon_K)
    T = Float64(T_K)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))

    n = length(xx)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive and finite"))
    all(isfinite, xx) && all(isfinite, mm) &&
        all(isfinite, ss) && all(isfinite, ee) ||
        throw(ArgumentError("all inputs must be finite"))
    all(xx .>= 0.0) ||
        throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition must contain a positive fraction"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))

    all(mm .> 0.0) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0.0) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) ||
        throw(ArgumentError("epsilon_K values must be positive"))

    return T, xx, mm, ss, ee
end

function _validated_kij(kij, n)
    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(ArgumentError("kij must be an n-by-n matrix"))
    all(isfinite, K) ||
        throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return K
end

function _validated_phase(phase)
    p = phase isa Symbol ? phase : Symbol(lowercase(String(phase)))
    p in (:stable, :vapor, :liquid) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

function _coefficients(mbar)
    a = zeros(7)
    b = zeros(7)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 2.0) / mbar

    for i in 1:7
        a[i] = ACONST[i, 1] + q1 * ACONST[i, 2] + q1 * q2 * ACONST[i, 3]
        b[i] = BCONST[i, 1] + q1 * BCONST[i, 2] + q1 * q2 * BCONST[i, 3]
    end
    return a, b
end

function _polynomial(c, eta)
    value = 0.0
    derivative_eta_times = 0.0
    power = 1.0

    for i in 1:7
        value += c[i] * power
        derivative_eta_times += c[i] * i * power
        power *= eta
    end
    return value, derivative_eta_times
end

function _model(rho, T, x, m, sigma, epsilon, K)
    rho > 0.0 || return (ok=false, a=NaN, Z=NaN, eta=NaN)

    mbar = dot(x, m)
    mbar > 0.0 || return (ok=false, a=NaN, Z=NaN, eta=NaN)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    rho_number = rho * NA * ANGSTROM3
    moments = [dot(x, m .* d .^ p) for p in 0:3]
    zeta = (PI / 6.0) .* rho_number .* moments

    xi0, xi1, xi2, eta = zeta
    eta > 0.0 && eta < 0.7405 ||
        return (ok=false, a=NaN, Z=NaN, eta=eta)

    one_minus_eta = 1.0 - eta
    zhs = eta / one_minus_eta +
          3.0 * xi1 * xi2 / (xi0 * one_minus_eta^2) +
          (3.0 * xi2^3 - eta * xi2^3) /
          (xi0 * one_minus_eta^3)

    n = length(x)
    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        di = d[i] / 2.0
        gii[i] = 1.0 / one_minus_eta +
                 3.0 * di * xi2 / one_minus_eta^2 +
                 2.0 * di^2 * xi2^2 / one_minus_eta^3

        rho_dgii[i] = eta / one_minus_eta^2 +
                      di * (3.0 * xi2 / one_minus_eta^2 +
                            6.0 * xi2 * eta / one_minus_eta^3) +
                      di^2 * (4.0 * xi2^2 / one_minus_eta^3 +
                              6.0 * xi2^2 * eta / one_minus_eta^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (one_minus_eta^2 * (2.0 - eta)^2)

    c1 = 1.0 / cden
    acoef, bcoef = _coefficients(mbar)
    i1, di1 = _polynomial(acoef, eta)
    i2, di2 = _polynomial(bcoef, eta)

    m2e1 = 0.0
    m2e2 = 0.0

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - K[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3

            m2e1 += weight * eij / T
            m2e2 += weight * (eij / T)^2
        end
    end

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus_eta^3 * (2.0 - eta)^3)
    )

    zdisp = -2.0 * PI * rho_number * di1 * m2e1 -
            PI * rho_number * mbar *
            (c1 * di2 + c2 * eta * i2) * m2e2

    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * xi1 * xi2 / one_minus_eta +
        xi2^3 / (eta * one_minus_eta^2) +
        (xi2^3 / eta^2 - xi0) * log(one_minus_eta)
    ) / xi0

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * PI * rho_number * i1 * m2e1 -
            PI * rho_number * mbar * c1 * i2 * m2e2

    a = ahc + adisp
    ok = isfinite(a) && isfinite(Z)
    return (ok=ok, a=a, Z=Z, eta=eta)
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, K)
    eta > 0.0 && eta < 0.7405 ||
        return (ok=false, rho=NaN, P=NaN, Z=NaN)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    denominator = dot(x, m .* d.^3)
    denominator > 0.0 ||
        return (ok=false, rho=NaN, P=NaN, Z=NaN)

    rho_number = 6.0 * eta / (PI * denominator)
    rho = rho_number / (NA * ANGSTROM3)
    q = _model(rho, T, x, m, sigma, epsilon, K)

    if !q.ok
        return (ok=false, rho=NaN, P=NaN, Z=NaN)
    end

    return (ok=true, rho=rho, P=q.Z * R * T * rho, Z=q.Z)
end

function _bisect_eta(Ptarget, lo, hi, flo, fhi, T, x, m, sigma, epsilon, K)
    a = lo
    b = hi
    fa = flo
    fb = fhi

    for _ in 1:220
        mid = 0.5 * (a + b)
        q = _pressure_at_eta(mid, T, x, m, sigma, epsilon, K)

        if !q.ok || !isfinite(q.P)
            b = mid
            fb = NaN
            continue
        end

        fm = q.P - Ptarget
        if abs(fm) <= 1.0e-12 * max(Ptarget, 1.0)
            return mid
        end

        if isfinite(fa) && fa * fm <= 0.0
            b = mid
            fb = fm
        else
            a = mid
            fa = fm
        end
    end

    return 0.5 * (a + b)
end

function _density_roots(P, T, x, m, sigma, epsilon, K)
    P > 0.0 || return Float64[]

    etas = exp.(range(log(1.0e-14), log(0.7404), length=1800))
    roots = Float64[]

    eta_previous = etas[1]
    q_previous = _pressure_at_eta(
        eta_previous, T, x, m, sigma, epsilon, K
    )
    f_previous = q_previous.ok ? q_previous.P - P : NaN

    for eta in etas[2:end]
        q = _pressure_at_eta(eta, T, x, m, sigma, epsilon, K)
        f = q.ok ? q.P - P : NaN

        if isfinite(f_previous) && isfinite(f)
            if f == 0.0
                push!(roots, q.rho)
            elseif f_previous * f < 0.0
                eta_root = _bisect_eta(
                    P, eta_previous, eta, f_previous, f,
                    T, x, m, sigma, epsilon, K
                )
                qr = _pressure_at_eta(
                    eta_root, T, x, m, sigma, epsilon, K
                )
                qr.ok && push!(roots, qr.rho)
            end
        end

        eta_previous = eta
        f_previous = f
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

function _select_density(P, T, x, m, sigma, epsilon, K, phase)
    roots = _density_roots(P, T, x, m, sigma, epsilon, K)
    isempty(roots) &&
        return (rho=NaN, converged=false)

    if phase == :vapor
        return (rho=first(roots), converged=true)
    elseif phase == :liquid
        return (rho=last(roots), converged=true)
    end

    best_rho = NaN
    best_g = Inf

    for rho in roots
        q = _model(rho, T, x, m, sigma, epsilon, K)
        if q.ok && q.Z > 0.0
            g = log(rho) + q.a + q.Z - 1.0 - log(q.Z)
            if isfinite(g) && g < best_g
                best_g = g
                best_rho = rho
            end
        end
    end

    return (rho=best_rho, converged=isfinite(best_g))
end

function _lnphi(rho, T, x, m, sigma, epsilon, K)
    q = _model(rho, T, x, m, sigma, epsilon, K)

    q.ok && q.Z > 0.0 ||
        return fill(NaN, length(x))

    n = length(x)
    derivatives = zeros(n)
    h = 1.0e-6

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h

        if x[k] >= h
            xm[k] -= h
            qp = _model(rho, T, xp, m, sigma, epsilon, K)
            qm = _model(rho, T, xm, m, sigma, epsilon, K)

            if !(qp.ok && qm.ok)
                return fill(NaN, n)
            end
            derivatives[k] = (qp.a - qm.a) / (2.0 * h)
        else
            qp = _model(rho, T, xp, m, sigma, epsilon, K)
            qp.ok || return fill(NaN, n)
            derivatives[k] = (qp.a - q.a) / h
        end
    end

    weighted = dot(x, derivatives)
    mu = q.a + (q.Z - 1.0) .+ derivatives .- weighted
    return mu .- log(q.Z)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee = _validated_inputs(
        T_K, x, m, sigma_A, epsilon_K
    )
    K = _validated_kij(kij, length(xx))

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    q = _model(rho, T, xx, mm, ss, ee, K)
    ok = q.ok && q.Z > 0.0

    return (
        P_Pa=q.Z * R * T * rho,
        Z=q.Z,
        Ares_J_mol=R * T * q.a,
        converged=ok
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xx, mm, ss, ee = _validated_inputs(
        T_K, x, m, sigma_A, epsilon_K
    )
    K = _validated_kij(kij, length(xx))

    M = Float64.(collect(molar_mass_g_mol))
    length(M) == length(xx) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(M .> 0.0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    ph = _validated_phase(phase)
    selected = _select_density(
        P, T, xx, mm, ss, ee, K, ph
    )

    if !selected.converged
        nanv = fill(NaN, length(xx))
        return (
            rho_mol_m3=NaN,
            molar_density_mol_m3=NaN,
            rho_kg_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanv,
            ln_phi=nanv,
            phi=nanv,
            converged=false
        )
    end

    rho = selected.rho
    q = _model(rho, T, xx, mm, ss, ee, K)

    dt = max(1.0e-3, 1.0e-4 * T)
    qp = _model(rho, T + dt, xx, mm, ss, ee, K)
    qm = _model(rho, T - dt, xx, mm, ss, ee, K)

    if !(qp.ok && qm.ok)
        nanv = fill(NaN, length(xx))
        return (
            rho_mol_m3=rho,
            molar_density_mol_m3=rho,
            rho_kg_m3=NaN,
            mass_density_kg_m3=NaN,
            Z=q.Z,
            Ares_J_mol=R * T * q.a,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=nanv,
            ln_phi=nanv,
            phi=nanv,
            converged=false
        )
    end

    da_dT = (qp.a - qm.a) / (2.0 * dt)
    lnphi = _lnphi(rho, T, xx, mm, ss, ee, K)
    mass_density = rho * dot(xx, M) / 1000.0

    Hres = -R * T^2 * da_dT + R * T * (q.Z - 1.0)
    Sres = -R * (q.a + T * da_dT)

    valid = q.ok && q.Z > 0.0 &&
            all(isfinite, lnphi) &&
            isfinite(mass_density) &&
            isfinite(Hres) &&
            isfinite(Sres)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=q.Z,
        Ares_J_mol=R * T * q.a,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        ln_phi=lnphi,
        phi=exp.(lnphi),
        converged=valid
    )
end

function _vapor_composition(P, T, xl, m, sigma, epsilon, K)
    liquid = _select_density(
        P, T, xl, m, sigma, epsilon, K, :liquid
    )
    liquid.converged ||
        return (y=fill(NaN, length(xl)), residual=NaN, ok=false)

    lnphi_l = _lnphi(
        liquid.rho, T, xl, m, sigma, epsilon, K
    )
    all(isfinite, lnphi_l) ||
        return (y=fill(NaN, length(xl)), residual=NaN, ok=false)

    y = copy(xl)

    for _ in 1:240
        vapor = _select_density(
            P, T, y, m, sigma, epsilon, K, :vapor
        )
        vapor.converged ||
            return (y=y, residual=NaN, ok=false)

        lnphi_v = _lnphi(
            vapor.rho, T, y, m, sigma, epsilon, K
        )
        all(isfinite, lnphi_v) ||
            return (y=y, residual=NaN, ok=false)

        raw = xl .* exp.(clamp.(lnphi_l .- lnphi_v, -700.0, 700.0))
        total = sum(raw)
        total > 0.0 && isfinite(total) ||
            return (y=y, residual=NaN, ok=false)

        yn = raw / total
        ynew = 0.5 .* y .+ 0.5 .* yn

        if maximum(abs.(ynew .- y)) < 1.0e-12
            y = ynew
            break
        end
        y = ynew
    end

    vapor = _select_density(
        P, T, y, m, sigma, epsilon, K, :vapor
    )
    vapor.converged ||
        return (y=y, residual=NaN, ok=false)

    lnphi_v = _lnphi(
        vapor.rho, T, y, m, sigma, epsilon, K
    )
    all(isfinite, lnphi_v) ||
        return (y=y, residual=NaN, ok=false)

    terms = xl .* exp.(clamp.(lnphi_l .- lnphi_v, -700.0, 700.0))
    residual = log(sum(terms))

    return (y=y, residual=residual, ok=isfinite(residual))
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, xl, mm, ss, ee = _validated_inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K
    )
    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))

    M = Float64.(collect(molar_mass_g_mol))
    length(M) == 2 ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(M .> 0.0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    K = _validated_kij(kij, 2)

    pressures = exp.(range(log(1.0), log(1.0e9), length=220))
    previous = nothing
    bracket = nothing

    for P in pressures
        q = _vapor_composition(
            P, T, xl, mm, ss, ee, K
        )

        if q.ok
            if previous !== nothing &&
               previous.residual * q.residual <= 0.0
                bracket = (
                    previous.P, P,
                    previous.residual, q.residual
                )
                break
            end
            previous = (P=P, residual=q.residual)
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    plo, phi, flo, fhi = bracket

    for _ in 1:180
        pm = sqrt(plo * phi)
        qm = _vapor_composition(
            pm, T, xl, mm, ss, ee, K
        )

        if !qm.ok
            plo = pm
            flo = NaN
            continue
        end

        if abs(qm.residual) < 1.0e-12
            plo = pm
            phi = pm
            break
        elseif isfinite(flo) && flo * qm.residual <= 0.0
            phi = pm
            fhi = qm.residual
        else
            plo = pm
            flo = qm.residual
        end
    end

    P = sqrt(plo * phi)
    q = _vapor_composition(
        P, T, xl, mm, ss, ee, K
    )
    liquid = _select_density(
        P, T, xl, mm, ss, ee, K, :liquid
    )
    vapor = _select_density(
        P, T, q.y, mm, ss, ee, K, :vapor
    )

    ok = q.ok &&
         liquid.converged &&
         vapor.converged &&
         abs(q.residual) < 1.0e-7

    return (
        P_Pa=P,
        y_vapor=q.y / sum(q.y),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=ok
    )
end

end