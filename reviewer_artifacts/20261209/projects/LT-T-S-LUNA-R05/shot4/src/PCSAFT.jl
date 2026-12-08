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

function _inputs(T, x, m, sigma, epsilon)
    t = Float64(T)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))

    n = length(xx)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    isfinite(t) && t > 0 || throw(ArgumentError("temperature must be positive and finite"))
    all(isfinite, xx) && all(xx .>= 0) || throw(ArgumentError("invalid mole fractions"))
    all(isfinite, mm) && all(mm .> 0) || throw(ArgumentError("m must be positive and finite"))
    all(isfinite, ss) && all(ss .> 0) || throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ee) && all(ee .> 0) || throw(ArgumentError("epsilon_K must be positive and finite"))

    sx = sum(xx)
    sx > 0 && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must be nonnegative and sum to one"))

    return t, xx, mm, ss, ee
end

function _kij(kij, n)
    k = Matrix{Float64}(kij)
    size(k) == (n, n) || throw(ArgumentError("kij must be an n-by-n matrix"))
    all(isfinite, k) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(k[i, i]) <= 1e-10 || throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(k[i, j] - k[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return k
end

function _phase(phase)
    p = phase isa Symbol ? phase : Symbol(lowercase(String(phase)))
    p in (:stable, :vapor, :liquid) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = (mbar - 2) / mbar
    a = [ACONST[i, 1] + q1 * ACONST[i, 2] + q1 * q2 * ACONST[i, 3] for i in 1:7]
    b = [BCONST[i, 1] + q1 * BCONST[i, 2] + q1 * q2 * BCONST[i, 3] for i in 1:7]
    return a, b
end

function _series(c, eta)
    value = 0.0
    derivative_eta_times = 0.0
    power = 1.0

    for j in 0:6
        value += c[j + 1] * power
        derivative_eta_times += (j + 1) * c[j + 1] * power
        power *= eta
    end

    return value, derivative_eta_times
end

function _model(rho, T, x, m, sigma, epsilon, kij)
    rho > 0 && isfinite(rho) || return (ok=false, a=NaN, Z=NaN, eta=NaN)

    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    number_density = rho * NA * ANGSTROM3
    moments = [dot(x, m .* d .^ p) for p in 0:3]
    zeta = (PI / 6) .* number_density .* moments

    xi0, xi1, xi2, eta = zeta
    xi0 > 0 && eta > 0 && eta < 0.7405 ||
        return (ok=false, a=NaN, Z=NaN, eta=eta)

    om = 1 - eta
    mbar = dot(x, m)

    zhs = eta / om +
          3 * xi1 * xi2 / (xi0 * om^2) +
          (3 * xi2^3 - eta * xi2^3) / (xi0 * om^3)

    n = length(x)
    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        di = d[i] / 2
        gii[i] = 1 / om + 3 * di * xi2 / om^2 +
                 2 * di^2 * xi2^2 / om^3

        rho_dgii[i] = eta / om^2 +
                      di * (3 * xi2 / om^2 + 6 * xi2 * eta / om^3) +
                      di^2 * (4 * xi2^2 / om^3 + 6 * xi2^2 * eta / om^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1) * rho_dgii[i] / gii[i]
    end

    cden = 1 +
           mbar * (8 * eta - 2 * eta^2) / om^4 +
           (1 - mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
           (om^2 * (2 - eta)^2)

    c1 = 1 / cden
    acoef, bcoef = _coefficients(mbar)
    i1, di1 = _series(acoef, eta)
    i2, di2 = _series(bcoef, eta)

    m2e1 = 0.0
    m2e2 = 0.0

    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        m2e1 += weight * eij / T
        m2e2 += weight * (eij / T)^2
    end

    c2 = -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / om^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (om^3 * (2 - eta)^3)
    )

    zdisp = -2 * PI * number_density * di1 * m2e1 -
            PI * number_density * mbar * (c1 * di2 + c2 * eta * i2) * m2e2

    Z = 1 + zhc + zdisp

    ahs = (
        3 * xi1 * xi2 / om +
        xi2^3 / (eta * om^2) +
        (xi2^3 / eta^2 - xi0) * log(om)
    ) / xi0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1) * log(gii[i]) for i in 1:n)

    adisp = -2 * PI * number_density * i1 * m2e1 -
            PI * number_density * mbar * c1 * i2 * m2e2

    a = ahc + adisp
    ok = isfinite(a) && isfinite(Z)

    return (ok=ok, a=a, Z=Z, eta=eta)
end

function _at_eta(eta, T, x, m, sigma, epsilon, kij)
    eta > 0 && eta < 0.7405 ||
        return (ok=false, rho=NaN, P=NaN, Z=NaN)

    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    den = dot(x, m .* d.^3)
    den > 0 || return (ok=false, rho=NaN, P=NaN, Z=NaN)

    number_density = 6 * eta / (PI * den)
    rho = number_density / (NA * ANGSTROM3)
    q = _model(rho, T, x, m, sigma, epsilon, kij)

    q.ok || return (ok=false, rho=NaN, P=NaN, Z=NaN)
    return (ok=true, rho=rho, P=q.Z * R * T * rho, Z=q.Z)
end

function _root(P, lo, hi, T, x, m, sigma, epsilon, kij)
    flo = _at_eta(lo, T, x, m, sigma, epsilon, kij).P - P
    fhi = _at_eta(hi, T, x, m, sigma, epsilon, kij).P - P

    for _ in 1:180
        mid = (lo + hi) / 2
        q = _at_eta(mid, T, x, m, sigma, epsilon, kij)
        q.ok || return NaN
        fm = q.P - P

        abs(fm) <= 1e-11 * max(P, 1) && return mid

        if flo * fm <= 0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end

    return (lo + hi) / 2
end

function _roots(P, T, x, m, sigma, epsilon, kij)
    P > 0 || return Float64[]

    grid = exp.(range(log(1e-12), log(0.74049), length=2600))
    roots = Float64[]

    previous_eta = grid[1]
    previous = _at_eta(previous_eta, T, x, m, sigma, epsilon, kij)
    previous_f = previous.ok ? previous.P - P : NaN

    for eta in grid[2:end]
        current = _at_eta(eta, T, x, m, sigma, epsilon, kij)
        current_f = current.ok ? current.P - P : NaN

        if isfinite(previous_f) && isfinite(current_f)
            if previous_f == 0 || previous_f * current_f < 0
                r = previous_f == 0 ? previous_eta :
                    _root(P, previous_eta, eta, T, x, m, sigma, epsilon, kij)
                isfinite(r) && push!(roots, r)
            end
        end

        previous_eta = eta
        previous_f = current_f
    end

    sort!(roots)
    result = Float64[]

    for eta in roots
        isempty(result) || abs(eta - result[end]) > 1e-7 * max(eta, 1e-12) ?
            push!(result, eta) : nothing
    end

    return [
        _at_eta(eta, T, x, m, sigma, epsilon, kij).rho
        for eta in result
    ]
end

function _density(P, T, x, m, sigma, epsilon, kij, phase)
    roots = _roots(P, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return (rho=NaN, converged=false)

    phase == :vapor && return (rho=first(roots), converged=true)
    phase == :liquid && return (rho=last(roots), converged=true)

    best = NaN
    bestg = Inf

    for rho in roots
        q = _model(rho, T, x, m, sigma, epsilon, kij)
        if q.ok && q.Z > 0
            g = log(rho) + q.a + q.Z - 1 - log(q.Z)
            if isfinite(g) && g < bestg
                bestg = g
                best = rho
            end
        end
    end

    return (rho=best, converged=isfinite(best))
end

function _lnphi(rho, T, x, m, sigma, epsilon, kij)
    q = _model(rho, T, x, m, sigma, epsilon, kij)
    q.ok && q.Z > 0 || return fill(NaN, length(x))

    n = length(x)
    deriv = zeros(n)
    h = 2e-6

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h

        if x[k] >= h
            xm[k] -= h
            qp = _model(rho, T, xp, m, sigma, epsilon, kij)
            qm = _model(rho, T, xm, m, sigma, epsilon, kij)
            qp.ok && qm.ok || return fill(NaN, n)
            deriv[k] = (qp.a - qm.a) / (2h)
        else
            qp = _model(rho, T, xp, m, sigma, epsilon, kij)
            qp.ok || return fill(NaN, n)
            deriv[k] = (qp.a - q.a) / h
        end
    end

    weighted = dot(x, deriv)
    return q.a .+ (q.Z - 1) .+ deriv .- weighted .- log(q.Z)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee = _inputs(T_K, x, m, sigma_A, epsilon_K)
    K = _kij(kij, length(xx))

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    q = _model(rho, T, xx, mm, ss, ee, K)
    return (
        P_Pa = q.Z * R * T * rho,
        Z = q.Z,
        Ares_J_mol = R * T * q.a,
        converged = q.ok && q.Z > 0
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xx, mm, ss, ee = _inputs(T_K, x, m, sigma_A, epsilon_K)
    K = _kij(kij, length(xx))
    ph = _phase(phase)

    M = Float64.(collect(molar_mass_g_mol))
    length(M) == length(xx) ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(M .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    P = Float64(P_Pa)
    isfinite(P) && P > 0 ||
        throw(ArgumentError("pressure must be positive and finite"))

    selected = _density(P, T, xx, mm, ss, ee, K, ph)

    if !selected.converged
        nanv = fill(NaN, length(xx))
        return (
            rho_mol_m3=NaN, molar_density_mol_m3=NaN,
            rho_kg_m3=NaN, mass_density_kg_m3=NaN,
            Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
            Sres_J_mol_K=NaN, lnphi=nanv, ln_phi=nanv,
            phi=nanv, converged=false
        )
    end

    rho = selected.rho
    q = _model(rho, T, xx, mm, ss, ee, K)
    dt = max(1e-3, 1e-4 * T)

    qp = _model(rho, T + dt, xx, mm, ss, ee, K)
    qm = _model(rho, T - dt, xx, mm, ss, ee, K)

    if !(qp.ok && qm.ok)
        nanv = fill(NaN, length(xx))
        return (
            rho_mol_m3=rho, molar_density_mol_m3=rho,
            rho_kg_m3=NaN, mass_density_kg_m3=NaN,
            Z=q.Z, Ares_J_mol=R*T*q.a,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=nanv, ln_phi=nanv, phi=nanv,
            converged=false
        )
    end

    dadT = (qp.a - qm.a) / (2dt)
    lnphi = _lnphi(rho, T, xx, mm, ss, ee, K)
    mass_density = rho * dot(xx, M) / 1000

    Hres = -R * T^2 * dadT + R * T * (q.Z - 1)
    Sres = -R * (q.a + T * dadT)
    valid = q.ok && q.Z > 0 &&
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
        Ares_J_mol=R*T*q.a,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        ln_phi=lnphi,
        phi=exp.(lnphi),
        converged=valid
    )
end

function _vapor_composition(P, T, xl, m, sigma, epsilon, kij)
    liquid = _density(P, T, xl, m, sigma, epsilon, kij, :liquid)
    liquid.converged ||
        return (y=fill(NaN, length(xl)), residual=NaN, ok=false)

    lnphi_l = _lnphi(liquid.rho, T, xl, m, sigma, epsilon, kij)
    all(isfinite, lnphi_l) ||
        return (y=fill(NaN, length(xl)), residual=NaN, ok=false)

    y = copy(xl)

    for _ in 1:300
        vapor = _density(P, T, y, m, sigma, epsilon, kij, :vapor)
        vapor.converged ||
            return (y=y, residual=NaN, ok=false)

        lnphi_v = _lnphi(vapor.rho, T, y, m, sigma, epsilon, kij)
        all(isfinite, lnphi_v) ||
            return (y=y, residual=NaN, ok=false)

        raw = xl .* exp.(clamp.(lnphi_l .- lnphi_v, -700, 700))
        sum(raw) > 0 && all(isfinite, raw) ||
            return (y=y, residual=NaN, ok=false)

        yn = raw / sum(raw)
        ynew = 0.5 .* y .+ 0.5 .* yn

        if maximum(abs.(ynew .- y)) < 1e-12
            y = ynew
            break
        end
        y = ynew
    end

    vapor = _density(P, T, y, m, sigma, epsilon, kij, :vapor)
    vapor.converged ||
        return (y=y, residual=NaN, ok=false)

    lnphi_v = _lnphi(vapor.rho, T, y, m, sigma, epsilon, kij)
    all(isfinite, lnphi_v) ||
        return (y=y, residual=NaN, ok=false)

    residual = log(sum(xl .* exp.(clamp.(lnphi_l .- lnphi_v, -700, 700))))
    return (y=y, residual=residual, ok=isfinite(residual))
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, xl, mm, ss, ee = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K)
    length(xl) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))
    M = Float64.(collect(molar_mass_g_mol))
    length(M) == 2 || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(M .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    K = _kij(kij, 2)

    pressures = exp.(range(log(1.0), log(1.0e9), length=260))
    previous = nothing
    bracket = nothing

    for P in pressures
        q = _vapor_composition(P, T, xl, mm, ss, ee, K)
        if q.ok
            if previous !== nothing && previous.residual * q.residual <= 0
                bracket = (previous.P, P, previous.residual, q.residual)
                break
            end
            previous = (P=P, residual=q.residual)
        end
    end

    bracket === nothing && return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false
    )

    plo, phi, flo, fhi = bracket

    for _ in 1:180
        pm = sqrt(plo * phi)
        qm = _vapor_composition(pm, T, xl, mm, ss, ee, K)

        if !qm.ok
            plo = pm
            flo = NaN
        elseif abs(qm.residual) < 1e-12
            plo = pm
            phi = pm
            break
        elseif isfinite(flo) && flo * qm.residual <= 0
            phi = pm
            fhi = qm.residual
        else
            plo = pm
            flo = qm.residual
        end
    end

    P = sqrt(plo * phi)
    q = _vapor_composition(P, T, xl, mm, ss, ee, K)
    liquid = _density(P, T, xl, mm, ss, ee, K, :liquid)
    vapor = _density(P, T, q.y, mm, ss, ee, K, :vapor)

    ok = q.ok && liquid.converged && vapor.converged &&
         abs(q.residual) < 1e-7

    return (
        P_Pa=P,
        y_vapor=q.y / sum(q.y),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=ok
    )
end

end