module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.022e23
const ETA_MAX = 0.7404

const A0 = [
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.547362491,
    97.759208784,
  -159.59154087,
    91.297774084
]

const A1 = [
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930
]

const A2 = [
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
    13.776631870,
   -8.6728470368
]

const B0 = [
    0.7240946941,
    2.2382791861,
   -4.0025849485,
  -21.003576815,
   26.855641363,
  206.55133841,
 -355.60235612
]

const B1 = [
   -0.5755498075,
    0.6995095521,
    3.8925673390,
  -17.215471648,
  192.67226447,
 -161.82646165,
 -165.20769346
]

const B2 = [
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
   20.642075974,
  -38.804430052,
   93.626774077,
  -29.666905585
]

function _prepare(x, m, sigma, epsilon, mw, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    m isa AbstractVector || throw(ArgumentError("m must be a vector"))
    sigma isa AbstractVector || throw(ArgumentError("sigma_A must be a vector"))
    epsilon isa AbstractVector || throw(ArgumentError("epsilon_K must be a vector"))
    mw isa AbstractVector || throw(ArgumentError("molar_mass_g_mol must be a vector"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))

    n = length(x)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    xv = Float64.(x)
    mv = Float64.(m)
    sv = Float64.(sigma)
    ev = Float64.(epsilon)
    mwv = Float64.(mw)
    kv = Float64.(kij)

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mv) || throw(ArgumentError("m must be finite"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K must be finite"))
    all(isfinite, mwv) || throw(ArgumentError("molar mass must be finite"))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))

    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v > 0.0, mwv) || throw(ArgumentError("molar mass must be positive"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal entries must be zero"))
        for j in 1:n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return xv, mv, sv, ev, mwv, kv
end

function _check_temperature(T)
    T isa Real || throw(ArgumentError("temperature must be numeric"))
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    return Float64(T)
end

function _check_pressure(P)
    P isa Real || throw(ArgumentError("pressure must be numeric"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))
    return Float64(P)
end

function _check_density(rho)
    rho isa Real || throw(ArgumentError("density must be numeric"))
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("density must be positive"))
    return Float64(rho)
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _moments(rho, x, m, d)
    rho_a3 = rho * NAV / 1.0e30
    xi = zeros(Float64, 4)
    for n in 0:3
        total = 0.0
        for i in eachindex(x)
            total += x[i] * m[i] * d[i]^n
        end
        xi[n + 1] = (pi / 6.0) * rho_a3 * total
    end
    return xi
end

function _gij(di, dj, xi2, eta)
    q = di * dj / (di + dj)
    return 1.0 / (1.0 - eta) +
           q * 3.0 * xi2 / (1.0 - eta)^2 +
           q^2 * 2.0 * xi2^2 / (1.0 - eta)^3
end

function _dgij_deta(di, dj, xi2, eta)
    c2 = xi2 / eta
    q = di * dj / (di + dj)
    return 1.0 / (1.0 - eta)^2 +
           3.0 * q * (c2 / (1.0 - eta)^2 +
                       2.0 * xi2 / (1.0 - eta)^3) +
           q^2 * (4.0 * xi2 * c2 / (1.0 - eta)^3 +
                  6.0 * xi2^2 / (1.0 - eta)^4)
end

function _coefficients(mbar)
    a = zeros(Float64, 7)
    b = zeros(Float64, 7)
    for i in 1:7
        q1 = (mbar - 1.0) / mbar
        q2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
        a[i] = A0[i] + q1 * A1[i] + q2 * A2[i]
        b[i] = B0[i] + q1 * B1[i] + q2 * B2[i]
    end
    return a, b
end

function _c1(eta, mbar)
    q = (1.0 - eta) * (2.0 - eta)
    term1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    term2 = (20.0 * eta - 27.0 * eta^2 +
             12.0 * eta^3 - 2.0 * eta^4) / q^2
    return 1.0 / (1.0 + mbar * term1 + (1.0 - mbar) * term2)
end

function _c2(eta, mbar, c1)
    q = (1.0 - eta) * (2.0 - eta)
    term1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5
    term2 = (2.0 * eta^3 + 12.0 * eta^2 -
             48.0 * eta + 40.0) / q^3
    return -c1^2 * (mbar * term1 + (1.0 - mbar) * term2)
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    xi = _moments(rho, x, m, d)
    xi0, xi1, xi2, eta = xi

    eta > 0.0 || throw(ArgumentError("packing fraction must be positive"))
    eta < ETA_MAX || throw(ArgumentError("packing fraction exceeds physical limit"))

    mbar = dot(x, m)

    zhs = eta / (1.0 - eta) +
          3.0 * xi1 * xi2 / (xi0 * (1.0 - eta)^2) +
          (3.0 * xi2^3 - eta * xi2^3) /
          (xi0 * (1.0 - eta)^3)

    ahs = (3.0 * xi1 * xi2 / (1.0 - eta) +
           xi2^3 / (eta * (1.0 - eta)^2) +
           (xi2^3 / eta^2 - xi0) * log(1.0 - eta)) / xi0

    chain_term = 0.0
    for i in eachindex(x)
        gii = _gij(d[i], d[i], xi2, eta)
        chain_term += x[i] * (m[i] - 1.0) * log(gii)
    end

    ahc = mbar * ahs - chain_term

    zhc = mbar * zhs
    for i in eachindex(x)
        gii = _gij(d[i], d[i], xi2, eta)
        dg = _dgij_deta(d[i], d[i], xi2, eta)
        zhc -= x[i] * (m[i] - 1.0) * eta * dg / gii
    end

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 1:7
        power = j - 1
        I1 += acoef[j] * eta^power
        I2 += bcoef[j] * eta^power
        d_eta_I1 += acoef[j] * j * eta^power
        d_eta_I2 += bcoef[j] * j * eta^power
    end

    s1 = 0.0
    s2 = 0.0
    for i in eachindex(x)
        for j in eachindex(x)
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) *
                  (1.0 - kij[i, j]) / T
            weight = x[i] * x[j] * m[i] * m[j]
            s1 += weight * eij * sij^3
            s2 += weight * eij^2 * sij^3
        end
    end

    c1 = _c1(eta, mbar)
    c2 = _c2(eta, mbar, c1)

    adisp = -2.0 * pi * (rho * NAV / 1.0e30) * I1 * s1 -
            pi * (rho * NAV / 1.0e30) * mbar * c1 * I2 * s2

    zdisp = -2.0 * pi * (rho * NAV / 1.0e30) *
            d_eta_I1 * s1 -
            pi * (rho * NAV / 1.0e30) * mbar *
            (c1 * d_eta_I2 + c2 * eta * I2) * s2

    ares = ahc + adisp
    z = 1.0 + zhc + zdisp
    pressure = z * rho * R * T

    return (
        d=d,
        xi=xi,
        eta=eta,
        mbar=mbar,
        ahc=ahc,
        adisp=adisp,
        ares=ares,
        zhs=zhs,
        zhc=zhc,
        zdisp=zdisp,
        c1=c1,
        c2=c2,
        I1=I1,
        I2=I2,
        pressure=pressure,
        Z=z
    )
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    derivatives = zeros(Float64, n)
    h = 1.0e-6

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        ap = _core(T, rho, xp, m, sigma, epsilon, kij).ares
        am = _core(T, rho, xm, m, sigma, epsilon, kij).ares
        derivatives[k] = (ap - am) / (2.0 * h)
    end

    common = dot(x, derivatives)
    lnphi = zeros(Float64, n)
    for k in 1:n
        mu_res = base.ares + (base.Z - 1.0) +
                 derivatives[k] - common
        lnphi[k] = mu_res - log(base.Z)
    end
    return lnphi
end

function _state_at_density(T, rho, x, m, sigma, epsilon, mw, kij)
    base = _core(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0.0 || throw(ArgumentError("nonpositive compressibility factor"))

    hT = max(1.0e-4 * T, 1.0e-3)
    ap = _core(T + hT, rho, x, m, sigma, epsilon, kij).ares
    am = _core(T - hT, rho, x, m, sigma, epsilon, kij).ares
    da_dT = (ap - am) / (2.0 * hT)

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    phi = exp.(lnphi)
    ares_J = R * T * base.ares
    hres_J = R * T * (-T * da_dT + base.Z - 1.0)
    sres_JK = R * (-T * da_dT + base.ares + log(base.Z))
    mass_density = rho * dot(x, mw) / 1000.0

    return (
        rho_mol_m3=rho,
        rho_kg_m3=mass_density,
        Z=base.Z,
        Ares_J_mol=ares_J,
        Hres_J_mol=hres_J,
        Sres_J_mol_K=sres_JK,
        lnphi=lnphi,
        phi=phi,
        converged=true
    )
end

function _rho_from_eta(eta, x, m, d)
    segment_volume = dot(x, m .* (d .^ 3))
    rho_a3 = 6.0 * eta / (pi * segment_volume)
    return rho_a3 * 1.0e30 / NAV
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rho = _rho_from_eta(eta, x, m, d)
    try
        return _core(T, rho, x, m, sigma, epsilon, kij).pressure
    catch
        return NaN
    end
end

function _bisect_density(eta_lo, eta_hi, P, T, x, m, sigma, epsilon, kij)
    flo = _pressure_at_eta(eta_lo, T, x, m, sigma, epsilon, kij) - P
    fhi = _pressure_at_eta(eta_hi, T, x, m, sigma, epsilon, kij) - P

    for _ in 1:120
        eta_mid = 0.5 * (eta_lo + eta_hi)
        fmid = _pressure_at_eta(eta_mid, T, x, m, sigma, epsilon, kij) - P

        if !isfinite(fmid)
            eta_hi = eta_mid
            continue
        end

        if abs(fmid) <= 1.0e-10 * max(P, 1.0)
            d = _diameters(T, sigma, epsilon)
            return _rho_from_eta(eta_mid, x, m, d)
        end

        if (flo <= 0.0 && fmid >= 0.0) ||
           (flo >= 0.0 && fmid <= 0.0)
            eta_hi = eta_mid
            fhi = fmid
        else
            eta_lo = eta_mid
            flo = fmid
        end
    end

    d = _diameters(T, sigma, epsilon)
    return _rho_from_eta(0.5 * (eta_lo + eta_hi), x, m, d)
end

function _density_roots(P, T, x, m, sigma, epsilon, kij)
    low = collect(10.0 .^ range(-10.0, stop=log10(0.02), length=120))
    high = collect(range(0.02, stop=ETA_MAX, length=520))
    etas = unique(vcat(low, high))
    roots = Float64[]

    previous_eta = etas[1]
    previous_f = _pressure_at_eta(previous_eta, T, x, m, sigma, epsilon, kij) - P

    for index in 2:length(etas)
        current_eta = etas[index]
        current_f = _pressure_at_eta(current_eta, T, x, m, sigma, epsilon, kij) - P

        if isfinite(current_f)
            if abs(current_f) <= 1.0e-10 * max(P, 1.0)
                d = _diameters(T, sigma, epsilon)
                push!(roots, _rho_from_eta(current_eta, x, m, d))
            elseif isfinite(previous_f) &&
                   ((previous_f < 0.0 && current_f > 0.0) ||
                    (previous_f > 0.0 && current_f < 0.0))
                push!(roots, _bisect_density(
                    previous_eta, current_eta, P, T, x, m, sigma, epsilon, kij
                ))
            end
        end

        previous_eta = current_eta
        previous_f = current_f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > max(1.0e-7, 1.0e-6 * root)
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _select_density(P, T, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(P, T, x, m, sigma, epsilon, kij)
    isempty(roots) && throw(ArgumentError("no physical density root found"))

    if phase == "vapor"
        return roots[1]
    elseif phase == "liquid"
        return roots[end]
    elseif phase == "stable"
        best_rho = roots[1]
        best_g = Inf
        for rho in roots
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            if c.Z > 0.0
                gres = c.ares + c.Z - 1.0 - log(c.Z)
                if gres < best_g
                    best_g = gres
                    best_rho = rho
                end
            end
        end
        return best_rho
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end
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
    phase
)
    T = _check_temperature(T_K)
    P = _check_pressure(P_Pa)
    xv, mv, sv, ev, mwv, kv =
        _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    phase_name = lowercase(String(phase))
    rho = _select_density(P, T, xv, mv, sv, ev, kv, phase_name)
    result = _state_at_density(T, rho, xv, mv, sv, ev, mwv, kv)

    return merge(result, (phase=phase_name,))
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T = _check_temperature(T_K)
    rho = _check_density(rho_mol_m3)
    xv, mv, sv, ev, _, kv =
        _prepare(x, m, sigma_A, epsilon_K, ones(length(x)), kij)

    base = _core(T, rho, xv, mv, sv, ev, kv)
    return (
        P_Pa=base.pressure,
        Z=base.Z,
        Ares_J_mol=R * T * base.ares,
        converged=isfinite(base.pressure) && isfinite(base.Z)
    )
end

function _phase_state(T, P, x, m, sigma, epsilon, mw, kij, phase)
    try
        rho = _select_density(P, T, x, m, sigma, epsilon, kij, phase)
        return _state_at_density(T, rho, x, m, sigma, epsilon, mw, kij)
    catch
        return nothing
    end
end

function _bubble_at_pressure(P, T, xL, m, sigma, epsilon, mw, kij)
    liquid = _phase_state(T, P, xL, m, sigma, epsilon, mw, kij, "liquid")
    liquid === nothing && return nothing

    y = copy(xL)
    vapor = nothing

    for _ in 1:80
        vapor = _phase_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
        vapor === nothing && return nothing

        lnK = liquid.lnphi .- vapor.lnphi
        all(isfinite, lnK) || return nothing

        logweights = log.(xL) .+ clamp.(lnK, -700.0, 700.0)
        shift = maximum(logweights)
        y_target = exp.(logweights .- shift)
        y_target ./= sum(y_target)

        y_new = 0.5 .* y .+ 0.5 .* y_target
        if maximum(abs.(y_new .- y)) < 1.0e-9
            y = y_new
            break
        end
        y = y_new
    end

    vapor = _phase_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
    vapor === nothing && return nothing

    lnK = liquid.lnphi .- vapor.lnphi
    logweights = log.(xL) .+ lnK
    shift = maximum(logweights)
    f = shift + log(sum(exp.(logweights .- shift)))

    return (
        f=f,
        y=y,
        rho_liquid=liquid.rho_mol_m3,
        rho_vapor=vapor.rho_mol_m3
    )
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T = _check_temperature(T_K)
    xv, mv, sv, ev, mwv, kv =
        _prepare(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires a binary system"))
    all(v -> v > 0.0, xv) ||
        throw(ArgumentError("bubble-point liquid composition must be strictly positive"))

    pressures = collect(10.0 .^ range(2.0, stop=10.0, length=120))
    previous_p = 0.0
    previous_f = NaN
    best = nothing
    best_abs = Inf
    bracket = nothing

    for P in pressures
        result = _bubble_at_pressure(P, T, xv, mv, sv, ev, mwv, kv)
        if result !== nothing && isfinite(result.f)
            if abs(result.f) < best_abs
                best = (P=P, result=result)
                best_abs = abs(result.f)
            end

            if isfinite(previous_f) &&
               ((previous_f < 0.0 && result.f > 0.0) ||
                (previous_f > 0.0 && result.f < 0.0))
                bracket = (previous_p, P, previous_f, result.f)
                break
            end

            previous_p = P
            previous_f = result.f
        end
    end

    if bracket === nothing
        if best !== nothing && best_abs < 1.0e-6
            r = best.result
            return (
                P_Pa=best.P,
                y_vapor=r.y,
                rho_liquid_mol_m3=r.rho_liquid,
                rho_vapor_mol_m3=r.rho_vapor,
                converged=true
            )
        end

        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    lo, hi, flo, fhi = bracket
    final_result = nothing
    final_pressure = NaN

    for _ in 1:90
        mid = sqrt(lo * hi)
        result = _bubble_at_pressure(mid, T, xv, mv, sv, ev, mwv, kv)

        if result === nothing || !isfinite(result.f)
            hi = mid
            continue
        end

        final_pressure = mid
        final_result = result

        if abs(result.f) < 1.0e-8
            break
        end

        if (flo < 0.0 && result.f > 0.0) ||
           (flo > 0.0 && result.f < 0.0)
            hi = mid
            fhi = result.f
        else
            lo = mid
            flo = result.f
        end
    end

    if final_result === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    return (
        P_Pa=final_pressure,
        y_vapor=final_result.y ./ sum(final_result.y),
        rho_liquid_mol_m3=final_result.rho_liquid,
        rho_vapor_mol_m3=final_result.rho_vapor,
        converged=abs(final_result.f) < 1.0e-6
    )
end

end