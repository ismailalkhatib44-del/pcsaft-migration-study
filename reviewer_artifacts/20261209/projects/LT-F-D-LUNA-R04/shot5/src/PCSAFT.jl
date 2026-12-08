module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NAV = 6.022e23
const ANGSTROM3_TO_M3 = 1.0e-30
const ETA_MAX = 0.7405

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -29.666905585]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _vector(v, name)
    if v isa AbstractVector
        return collect(v)
    elseif v isa Tuple
        return collect(v)
    elseif v isa Number
        return [v]
    end
    throw(ArgumentError("$name must be a scalar, tuple, or vector"))
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be numeric"))
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be positive and finite"))
    return Float64(v)
end

function _prepare(x, m, sigma, epsilon, mw, kij)
    xv0 = _vector(x, "x")
    mv0 = _vector(m, "m")
    sv0 = _vector(sigma, "sigma_A")
    ev0 = _vector(epsilon, "epsilon_K")
    mw0 = _vector(mw, "molar_mass_g_mol")

    n = length(xv0)
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    length(mv0) == n || throw(ArgumentError("m has the wrong length"))
    length(sv0) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev0) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mw0) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))

    kv = if kij isa Number
        n == 1 ? zeros(Float64, 1, 1) :
        [0.0 Float64(kij); Float64(kij) 0.0]
    elseif kij isa AbstractMatrix
        size(kij) == (n, n) ||
            throw(ArgumentError("kij must be an n by n matrix"))
        Float64.(kij)
    else
        throw(ArgumentError("kij must be a scalar or symmetric matrix"))
    end

    xv = Float64.(xv0)
    mv = Float64.(mv0)
    sv = Float64.(sv0)
    ev = Float64.(ev0)
    mwv = Float64.(mw0)

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mv) || throw(ArgumentError("m must be finite"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K must be finite"))
    all(isfinite, mwv) || throw(ArgumentError("molar mass must be finite"))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))

    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v > 0.0, mwv) ||
        throw(ArgumentError("molar_mass_g_mol must be positive"))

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

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _moments(rho, x, m, d)
    rhoa = rho * NAV * ANGSTROM3_TO_M3
    xi = zeros(Float64, 4)

    for n in 0:3
        total = 0.0
        for i in eachindex(x)
            total += x[i] * m[i] * d[i]^n
        end
        xi[n + 1] = (pi / 6.0) * rhoa * total
    end

    return xi
end

function _gij(di, dj, xi2, eta)
    q = di * dj / (di + dj)
    return 1.0 / (1.0 - eta) +
           3.0 * q * xi2 / (1.0 - eta)^2 +
           2.0 * q^2 * xi2^2 / (1.0 - eta)^3
end

function _dgij_deta(di, dj, xi2, eta)
    q = di * dj / (di + dj)
    c = xi2 / eta

    return 1.0 / (1.0 - eta)^2 +
           3.0 * q * (c / (1.0 - eta)^2 +
                      2.0 * xi2 / (1.0 - eta)^3) +
           q^2 * (4.0 * xi2 * c / (1.0 - eta)^3 +
                  6.0 * xi2^2 / (1.0 - eta)^4)
end

function _coefficients(mbar)
    a = zeros(Float64, 7)
    b = zeros(Float64, 7)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2

    for i in 1:7
        a[i] = A0[i] + q1 * A1[i] + q2 * A2[i]
        b[i] = B0[i] + q1 * B1[i] + q2 * B2[i]
    end

    return a, b
end

function _c1(eta, mbar)
    q = (1.0 - eta) * (2.0 - eta)
    t1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    t2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / q^2
    return 1.0 / (1.0 + mbar * t1 + (1.0 - mbar) * t2)
end

function _c2(eta, mbar, c1)
    q = (1.0 - eta) * (2.0 - eta)
    t1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5
    t2 = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / q^3
    return -c1^2 * (mbar * t1 + (1.0 - mbar) * t2)
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    xi = _moments(rho, x, m, d)
    xi0, xi1, xi2, eta = xi

    eta > 0.0 || throw(ArgumentError("packing fraction must be positive"))
    eta < ETA_MAX ||
        throw(ArgumentError("packing fraction exceeds physical limit"))

    mbar = dot(x, m)

    zhs = eta / (1.0 - eta) +
          3.0 * xi1 * xi2 / (xi0 * (1.0 - eta)^2) +
          (3.0 - eta) * xi2^3 / (xi0 * (1.0 - eta)^3)

    ahs = (3.0 * xi1 * xi2 / (1.0 - eta) +
           xi2^3 / (eta * (1.0 - eta)^2) +
           (xi2^3 / eta^2 - xi0) * log(1.0 - eta)) / xi0

    chain_log = 0.0
    for i in eachindex(x)
        chain_log += x[i] * (m[i] - 1.0) *
                     log(_gij(d[i], d[i], xi2, eta))
    end
    ahc = mbar * ahs - chain_log

    zhc = mbar * zhs
    for i in eachindex(x)
        g = _gij(d[i], d[i], xi2, eta)
        dg = _dgij_deta(d[i], d[i], xi2, eta)
        zhc -= x[i] * (m[i] - 1.0) * eta * dg / g
    end

    ac, bc = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 1:7
        p = j - 1
        ep = eta^p
        I1 += ac[j] * ep
        I2 += bc[j] * ep
        d_eta_I1 += ac[j] * j * ep
        d_eta_I2 += bc[j] * j * ep
    end

    s1 = 0.0
    s2 = 0.0

    for i in eachindex(x), j in eachindex(x)
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) *
              (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j]

        s1 += weight * eij * sij^3
        s2 += weight * eij^2 * sij^3
    end

    c1 = _c1(eta, mbar)
    c2 = _c2(eta, mbar, c1)
    rhoa = rho * NAV * ANGSTROM3_TO_M3

    adisp = -2.0 * pi * rhoa * I1 * s1 -
            pi * rhoa * mbar * c1 * I2 * s2

    zdisp = -2.0 * pi * rhoa * d_eta_I1 * s1 -
            pi * rhoa * mbar *
            (c1 * d_eta_I2 + c2 * eta * I2) * s2

    ares = ahc + adisp
    z = 1.0 + zhc + zdisp

    return (d=d, xi=xi, eta=eta, mbar=mbar, ahc=ahc,
            adisp=adisp, ares=ares, zhs=zhs, zhc=zhc,
            zdisp=zdisp, c1=c1, c2=c2, I1=I1, I2=I2,
            pressure=z * rho * R * T, Z=z)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    deriv = zeros(Float64, n)
    h = 1.0e-6

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h

        ap = _core(T, rho, xp, m, sigma, epsilon, kij).ares
        am = _core(T, rho, xm, m, sigma, epsilon, kij).ares
        deriv[k] = (ap - am) / (2.0 * h)
    end

    common = dot(x, deriv)
    out = zeros(Float64, n)

    for k in 1:n
        mu = base.ares + base.Z - 1.0 + deriv[k] - common
        out[k] = mu - log(base.Z)
    end

    return out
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

    ares = R * T * base.ares
    hres = R * T * (-T * da_dT + base.Z - 1.0)
    sres = R * (-T * da_dT - base.ares + log(base.Z))
    mass = rho * dot(x, mw) / 1000.0

    return (rho_mol_m3=rho,
            mass_density_kg_m3=mass,
            rho_kg_m3=mass,
            Z=base.Z,
            Ares_J_mol=ares,
            Hres_J_mol=hres,
            Sres_J_mol_K=sres,
            lnphi=lnphi,
            phi=phi,
            converged=true)
end

function _rho_from_eta(eta, x, m, d)
    volume_sum = dot(x, m .* (d .^ 3))
    rhoa = 6.0 * eta / (pi * volume_sum)
    return rhoa / (NAV * ANGSTROM3_TO_M3)
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
    try
        d = _diameters(T, sigma, epsilon)
        rho = _rho_from_eta(eta, x, m, d)
        return _core(T, rho, x, m, sigma, epsilon, kij).pressure
    catch
        return NaN
    end
end

function _bisect_eta(lo, hi, P, T, x, m, sigma, epsilon, kij)
    flo = _pressure_at_eta(lo, T, x, m, sigma, epsilon, kij) - P
    fhi = _pressure_at_eta(hi, T, x, m, sigma, epsilon, kij) - P

    for _ in 1:180
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(mid, T, x, m, sigma, epsilon, kij) - P

        if !isfinite(fm)
            hi = mid
            fhi = fm
        elseif abs(fm) <= 1.0e-12 * max(P, 1.0)
            return mid
        elseif (flo <= 0.0 && fm >= 0.0) ||
               (flo >= 0.0 && fm <= 0.0)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end

        abs(hi - lo) <= 1.0e-13 * max(hi, 1.0) && break
    end

    return 0.5 * (lo + hi)
end

function _density_roots(P, T, x, m, sigma, epsilon, kij)
    etas = Float64[]

    for i in 0:320
        push!(etas, 10.0^(-10.0 + i * 8.0 / 320.0))
    end

    for i in 1:1200
        push!(etas, 0.01 + (ETA_MAX * (1.0 - 1.0e-10) - 0.01) *
                       i / 1200.0)
    end

    roots = Float64[]
    prev_eta = etas[1]
    prev_f = _pressure_at_eta(prev_eta, T, x, m, sigma, epsilon, kij) - P

    for eta in etas[2:end]
        f = _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij) - P

        if isfinite(prev_f) && isfinite(f)
            if prev_f == 0.0
                push!(roots, prev_eta)
            elseif f == 0.0
                push!(roots, eta)
            elseif (prev_f < 0.0 && f > 0.0) ||
                   (prev_f > 0.0 && f < 0.0)
                push!(roots, _bisect_eta(
                    prev_eta, eta, P, T, x, m, sigma, epsilon, kij))
            end
        end

        if isfinite(f)
            prev_eta = eta
            prev_f = f
        end
    end

    sort!(roots)

    unique_roots = Float64[]
    for eta in roots
        if isempty(unique_roots) ||
           abs(eta - unique_roots[end]) > 1.0e-7
            push!(unique_roots, eta)
        end
    end

    d = _diameters(T, sigma, epsilon)
    return [_rho_from_eta(eta, x, m, d) for eta in unique_roots]
end

function _select_density(P, T, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(P, T, x, m, sigma, epsilon, kij)
    isempty(roots) && throw(ArgumentError("no physical density root found"))

    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    phase == "stable" ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    best = first(roots)
    bestg = Inf

    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if c.Z > 0.0
            g = c.ares + c.Z - 1.0 - log(c.Z)
            if g < bestg
                bestg = g
                best = rho
            end
        end
    end

    return best
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")

    xv, mv, sv, ev, mwv, kv =
        _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    ph = lowercase(string(phase))
    rho = _select_density(P, T, xv, mv, sv, ev, kv, ph)

    return merge(_state_at_density(T, rho, xv, mv, sv, ev, mwv, kv),
                 (phase=ph,))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                           epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _positive(rho_mol_m3, "density")

    xv0 = _vector(x, "x")
    n = length(xv0)

    xv, mv, sv, ev, _, kv =
        _prepare(x, m, sigma_A, epsilon_K, ones(Float64, n), kij)

    c = _core(T, rho, xv, mv, sv, ev, kv)

    return (P_Pa=c.pressure,
            Z=c.Z,
            Ares_J_mol=R * T * c.ares,
            converged=isfinite(c.pressure) && isfinite(c.Z))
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

    for _ in 1:160
        vapor = _phase_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
        vapor === nothing && return nothing

        lnK = liquid.lnphi .- vapor.lnphi
        all(isfinite, lnK) || return nothing

        raw = xL .* exp.(clamp.(lnK, -700.0, 700.0))
        yt = raw ./ sum(raw)
        yn = 0.5 .* y .+ 0.5 .* yt

        if maximum(abs.(yn .- y)) < 1.0e-11
            y = yn
            break
        end

        y = yn
    end

    vapor = _phase_state(T, P, y, m, sigma, epsilon, mw, kij, "vapor")
    vapor === nothing && return nothing

    lnK = liquid.lnphi .- vapor.lnphi
    lw = log.(xL) .+ lnK
    shift = maximum(lw)
    f = shift + log(sum(exp.(lw .- shift)))

    return (f=f, y=y,
            rho_liquid=liquid.rho_mol_m3,
            rho_vapor=vapor.rho_mol_m3)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")

    xv, mv, sv, ev, mwv, kv =
        _prepare(x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires a binary system"))
    all(v -> v > 0.0, xv) ||
        throw(ArgumentError("bubble-point composition must be strictly positive"))

    pressures = [10.0^(2.0 + 8.0 * i / 240.0) for i in 0:240]
    previous = nothing
    bracket = nothing

    for P in pressures
        result = _bubble_at_pressure(P, T, xv, mv, sv, ev, mwv, kv)

        if result !== nothing && isfinite(result.f)
            if previous !== nothing &&
               ((previous.f < 0.0 && result.f > 0.0) ||
                (previous.f > 0.0 && result.f < 0.0))
                bracket = (previous.P, P, previous.f, result.f)
                break
            end
            previous = (P=P, f=result.f)
        end
    end

    bracket === nothing &&
        return (P_Pa=NaN, y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false)

    lo, hi, flo, fhi = bracket
    final = nothing
    finalP = NaN

    for _ in 1:140
        mid = sqrt(lo * hi)
        result = _bubble_at_pressure(mid, T, xv, mv, sv, ev, mwv, kv)

        if result === nothing || !isfinite(result.f)
            hi = mid
            continue
        end

        final = result
        finalP = mid

        abs(result.f) < 1.0e-10 && break

        if (flo < 0.0 && result.f > 0.0) ||
           (flo > 0.0 && result.f < 0.0)
            hi = mid
            fhi = result.f
        else
            lo = mid
            flo = result.f
        end
    end

    final === nothing &&
        return (P_Pa=NaN, y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN,
                rho_vapor_mol_m3=NaN,
                converged=false)

    return (P_Pa=finalP,
            y_vapor=final.y ./ sum(final.y),
            rho_liquid_mol_m3=final.rho_liquid,
            rho_vapor_mol_m3=final.rho_vapor,
            converged=isfinite(finalP) && abs(final.f) < 1.0e-7)
end

end