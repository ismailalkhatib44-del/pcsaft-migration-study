module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ETA_MAX = pi / (3.0 * sqrt(2.0))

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

function _validate_inputs(x, m, sigma, epsilon, kij; mass=nothing, binary=false)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    n = length(xv)

    n > 0 || throw(ArgumentError("composition must not be empty"))
    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mv) || throw(ArgumentError("m must be finite"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K must be finite"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("composition must be nonnegative"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))

    ndims(kij) == 2 || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    kv = Float64.(kij)
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in 1:n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-10 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            kv[i, j] < 1.0 ||
                throw(ArgumentError("kij must give positive attraction"))
        end
    end

    massv = nothing
    if mass !== nothing
        massv = Float64.(collect(mass))
        length(massv) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(isfinite, massv) || throw(ArgumentError("molar mass must be finite"))
        all(v -> v > 0.0, massv) ||
            throw(ArgumentError("molar mass must be positive"))
    end

    binary && n != 2 &&
        throw(ArgumentError("this operation requires exactly two components"))

    return xv, mv, sv, ev, massv, kv
end

function _diameters(T, sigma, epsilon)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficient(q0, q1, q2, mbar)
    u = (mbar - 1.0) / mbar
    q0 + u * q1 + u * ((mbar - 2.0) / mbar) * q2
end

function _series(eta, mbar, q0, q1, q2; derivative=false)
    value = 0.0
    for i in 0:6
        coefficient = _coefficient(q0[i + 1], q1[i + 1], q2[i + 1], mbar)
        factor = derivative ? (i + 1) : 1.0
        value += coefficient * factor * eta^i
    end
    value
end

function _c1c2(eta, mbar)
    f1 = (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (((1.0 - eta) * (2.0 - eta))^2)
    df1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5
    df2 = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (((1.0 - eta) * (2.0 - eta))^3)

    denominator = 1.0 + mbar * f1 + (1.0 - mbar) * f2
    c1 = 1.0 / denominator
    c2 = -c1^2 * (mbar * df1 + (1.0 - mbar) * df2)
    c1, c2
end

function _contact_g(di, dj, zeta2, eta)
    q = di * dj / (di + dj)
    1.0 / (1.0 - eta) +
    3.0 * q * zeta2 / (1.0 - eta)^2 +
    2.0 * q^2 * zeta2^2 / (1.0 - eta)^3
end

function _rho_dg(di, dj, zeta2, eta)
    q = di * dj / (di + dj)
    eta / (1.0 - eta)^2 +
    3.0 * q * zeta2 *
        (1.0 / (1.0 - eta)^2 + 2.0 * eta / (1.0 - eta)^3) +
    2.0 * q^2 * zeta2^2 *
        (2.0 / (1.0 - eta)^3 + 3.0 * eta / (1.0 - eta)^4)
end

function _model(T, rho_A3, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    mbar = dot(x, m)

    zeta0 = pi / 6.0 * rho_A3 * sum(x .* m)
    zeta1 = pi / 6.0 * rho_A3 * sum(x .* m .* d)
    zeta2 = pi / 6.0 * rho_A3 * sum(x .* m .* d.^2)
    zeta3 = pi / 6.0 * rho_A3 * sum(x .* m .* d.^3)
    eta = zeta3

    eta > 0.0 && eta < 1.0 ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    ahs = (
        3.0 * zeta1 * zeta2 / (1.0 - eta) +
        zeta2^3 / (eta * (1.0 - eta)^2) +
        (zeta2^3 / eta^2 - zeta0) * log1p(-eta)
    ) / zeta0

    zhs = eta / (1.0 - eta) +
        3.0 * zeta1 * zeta2 / (zeta0 * (1.0 - eta)^2) +
        zeta2^3 * (3.0 - eta) /
        (zeta0 * (1.0 - eta)^3)

    ghc = zeros(length(x))
    rhodg = zeros(length(x))
    for i in eachindex(x)
        ghc[i] = _contact_g(d[i], d[i], zeta2, eta)
        rhodg[i] = _rho_dg(d[i], d[i], zeta2, eta)
    end

    ahc = mbar * ahs - sum(x .* (m .- 1.0) .* log.(ghc))
    zhc = mbar * zhs - sum(x .* (m .- 1.0) .* rhodg ./ ghc)

    c1, c2 = _c1c2(eta, mbar)
    i1 = _series(eta, mbar, A0, A1, A2)
    i2 = _series(eta, mbar, B0, B1, B2)
    di1 = _series(eta, mbar, A0, A1, A2; derivative=true)
    di2 = _series(eta, mbar, B0, B1, B2; derivative=true)

    moment1 = 0.0
    moment2 = 0.0
    n = length(x)

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sij^3
            moment1 += weight * eij / T
            moment2 += weight * (eij / T)^2
        end
    end

    adisp = -2.0 * pi * rho_A3 * i1 * moment1 -
        pi * rho_A3 * mbar * c1 * i2 * moment2

    zdisp = -2.0 * pi * rho_A3 * (i1 + eta * di1) * moment1 -
        pi * rho_A3 * mbar *
        (c1 * (i2 + eta * di2) + c2 * eta * i2) * moment2

    (
        a = ahc + adisp,
        z = 1.0 + zhc + zdisp,
        eta = eta,
        d = d,
        ghc = ghc,
        zeta = (zeta0, zeta1, zeta2, zeta3)
    )
end

_rho_A3_from_molar(rho) = rho * NA * 1.0e-30
_rho_molar_from_A3(rho) = rho * 1.0e30 / NA

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    6.0 * eta / (pi * sum(x .* m .* d.^3))
end

function _model_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho_A3 = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    _model(T, rho_A3, x, m, sigma, epsilon, kij)
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho_A3 = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    model = _model(T, rho_A3, x, m, sigma, epsilon, kij)
    R * T * _rho_molar_from_A3(rho_A3) * model.z
end

function _add_root!(roots, eta)
    if isempty(roots) ||
        abs(eta - roots[end]) > 1.0e-7 * max(abs(eta), 1.0e-12)
        push!(roots, eta)
    end
end

function _root_candidates(T, P, x, m, sigma, epsilon, kij)
    lo = 1.0e-10
    hi = ETA_MAX * (1.0 - 1.0e-10)
    roots = Float64[]
    nscan = 640

    previous_eta = lo
    previous_f = _pressure_at_eta(T, lo, x, m, sigma, epsilon, kij) - P

    for k in 1:nscan
        eta = lo * (hi / lo)^(k / nscan)
        f = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - P

        if isfinite(previous_f) && isfinite(f)
            bracket = (previous_f < 0.0 && f > 0.0) ||
                (previous_f > 0.0 && f < 0.0)

            if previous_f == 0.0
                _add_root!(roots, previous_eta)
            elseif f == 0.0
                _add_root!(roots, eta)
            elseif bracket
                left = previous_eta
                right = eta
                fleft = previous_f

                for _ in 1:140
                    mid = 0.5 * (left + right)
                    fmid = _pressure_at_eta(
                        T, mid, x, m, sigma, epsilon, kij
                    ) - P

                    if abs(fmid) <= 1.0e-11 * max(P, 1.0) ||
                        abs(right - left) <= 1.0e-13
                        left = mid
                        right = mid
                        break
                    end

                    if (fleft < 0.0 && fmid < 0.0) ||
                        (fleft > 0.0 && fmid > 0.0)
                        left = mid
                        fleft = fmid
                    else
                        right = mid
                    end
                end

                _add_root!(roots, 0.5 * (left + right))
            end
        end

        previous_eta = eta
        previous_f = f
    end

    roots
end

function _phase_model(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _root_candidates(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    valid = Float64[]
    for eta in roots
        model = _model_at_eta(T, eta, x, m, sigma, epsilon, kij)
        if isfinite(model.z) && model.z > 0.0
            push!(valid, eta)
        end
    end
    isempty(valid) && return nothing

    index = if phase == :vapor
        firstindex(valid)
    elseif phase == :liquid
        lastindex(valid)
    elseif phase == :stable
        values = Float64[]
        for eta in valid
            model = _model_at_eta(T, eta, x, m, sigma, epsilon, kij)
            push!(values, model.a + model.z - 1.0 - log(model.z))
        end
        argmin(values)
    else
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    end

    eta = valid[index]
    (eta = eta, model = _model_at_eta(T, eta, x, m, sigma, epsilon, kij))
end

function _lnphi(T, rho_A3, x, m, sigma, epsilon, kij, base)
    base.z > 0.0 || throw(ArgumentError("nonphysical compressibility factor"))

    n = length(x)
    gradient = zeros(n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            ap = _model(T, rho_A3, xp, m, sigma, epsilon, kij).a
            am = _model(T, rho_A3, xm, m, sigma, epsilon, kij).a
            gradient[k] = (ap - am) / (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h
            ap = _model(T, rho_A3, xp, m, sigma, epsilon, kij).a
            gradient[k] = (ap - base.a) / h
        end
    end

    mu = base.a .+ base.z .- 1.0 .+ gradient .- dot(x, gradient)
    mu .- log(base.z)
end

function _temperature_derivative(T, rho_A3, x, m, sigma, epsilon, kij)
    h = min(0.1 * T, max(1.0e-4 * T, 1.0e-8))
    ap2 = _model(T + 2.0h, rho_A3, x, m, sigma, epsilon, kij).a
    ap1 = _model(T + h, rho_A3, x, m, sigma, epsilon, kij).a
    am1 = _model(T - h, rho_A3, x, m, sigma, epsilon, kij).a
    am2 = _model(T - 2.0h, rho_A3, x, m, sigma, epsilon, kij).a
    (-ap2 + 8.0 * ap1 - 8.0 * am1 + am2) / (12.0 * h)
end

function _state_failure(n, phase)
    (
        rho_mol_m3 = NaN,
        molar_density_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        phase = phase,
        converged = false
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be positive"))

    ph = Symbol(lowercase(String(phase)))
    ph in (:stable, :vapor, :liquid) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    xv, mv, sv, ev, mass, kv = _validate_inputs(
        x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol
    )

    selected = _phase_model(T, P, xv, mv, sv, ev, kv, ph)
    selected === nothing && return _state_failure(length(xv), ph)

    model = selected.model
    rho_A3 = _rho_from_eta(T, selected.eta, xv, mv, sv, ev)
    rho = _rho_molar_from_A3(rho_A3)
    lnphi = _lnphi(T, rho_A3, xv, mv, sv, ev, kv, model)
    da_dT = _temperature_derivative(T, rho_A3, xv, mv, sv, ev, kv)

    ares = R * T * model.a
    hres = R * T * (-T * da_dT + model.z - 1.0)
    sres = R * (-T * da_dT + model.a + log(model.z))
    rhomass = rho * dot(xv, mass) / 1000.0

    ok = all(isfinite, (rho, rhomass, model.z, ares, hres, sres)) &&
        all(isfinite, lnphi)

    (
        rho_mol_m3 = rho,
        molar_density_mol_m3 = rho,
        rho_mass_kg_m3 = rhomass,
        mass_density_kg_m3 = rhomass,
        Z = model.z,
        Ares_J_mol = ares,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnphi,
        phi = exp.(clamp.(lnphi, -700.0, 700.0)),
        phase = ph,
        converged = ok
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be positive"))

    xv, mv, sv, ev, _, kv = _validate_inputs(x, m, sigma_A, epsilon_K, kij)
    rho_A3 = _rho_A3_from_molar(rho)
    model = _model(T, rho_A3, xv, mv, sv, ev, kv)

    model.eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the physical close-packing limit"))

    P = R * T * rho * model.z

    (
        P_Pa = P,
        Z = model.z,
        Ares_J_mol = R * T * model.a,
        converged = isfinite(P) && isfinite(model.z) && isfinite(model.a)
    )
end

function _bubble_failure()
    (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

function _bubble_at_pressure(P, T, x, m, sigma, epsilon, kij)
    liquid = _phase_model(T, P, x, m, sigma, epsilon, kij, :liquid)
    vapor = _phase_model(T, P, x, m, sigma, epsilon, kij, :vapor)

    liquid === nothing && return nothing
    vapor === nothing && return nothing

    rho_l_A3 = _rho_from_eta(T, liquid.eta, x, m, sigma, epsilon)
    rho_v_A3 = _rho_from_eta(T, vapor.eta, x, m, sigma, epsilon)

    lnphil = _lnphi(T, rho_l_A3, x, m, sigma, epsilon, kij, liquid.model)
    lnphiv = _lnphi(T, rho_v_A3, x, m, sigma, epsilon, kij, vapor.model)

    yraw = x .* exp.(clamp.(lnphil .- lnphiv, -700.0, 700.0))
    total = sum(yraw)
    total > 0.0 || return nothing

    (
        f = total - 1.0,
        y = yraw / total,
        rho_l = _rho_molar_from_A3(rho_l_A3),
        rho_v = _rho_molar_from_A3(rho_v_A3)
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be positive"))

    x, mv, sv, ev, _, kv = _validate_inputs(
        x_liquid, m, sigma_A, epsilon_K, kij;
        mass=molar_mass_g_mol, binary=true
    )

    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble-point compositions must be interior"))

    d = _diameters(T, sv, ev)
    scale = R * T * 1.0e30 / (NA * sum(x .* mv .* d.^3))
    pmin = max(1.0e-6, scale * 1.0e-10)
    pmax = max(1.0e8, scale * 1.0e4, pmin * 1.0e8)

    have_previous = false
    previous_logp = 0.0
    previous_f = 0.0
    solution_logp = NaN

    for k in 0:220
        logp = log(pmin) + (log(pmax) - log(pmin)) * k / 220.0
        value = _bubble_at_pressure(exp(logp), T, x, mv, sv, ev, kv)
        value === nothing && continue

        if have_previous
            if value.f == 0.0
                solution_logp = logp
                break
            elseif (previous_f < 0.0 && value.f > 0.0) ||
                (previous_f > 0.0 && value.f < 0.0)

                lo = previous_logp
                hi = logp
                flo = previous_f

                for _ in 1:130
                    mid = 0.5 * (lo + hi)
                    vmid = _bubble_at_pressure(
                        exp(mid), T, x, mv, sv, ev, kv
                    )
                    vmid === nothing && break

                    if abs(vmid.f) < 1.0e-10 ||
                        abs(hi - lo) < 1.0e-11
                        lo = mid
                        hi = mid
                        break
                    end

                    if (flo < 0.0 && vmid.f < 0.0) ||
                        (flo > 0.0 && vmid.f > 0.0)
                        lo = mid
                        flo = vmid.f
                    else
                        hi = mid
                    end
                end

                solution_logp = 0.5 * (lo + hi)
                break
            end
        end

        have_previous = true
        previous_logp = logp
        previous_f = value.f
    end

    isfinite(solution_logp) || return _bubble_failure()

    pressure = exp(solution_logp)
    result = _bubble_at_pressure(pressure, T, x, mv, sv, ev, kv)
    result === nothing && return _bubble_failure()

    (
        P_Pa = pressure,
        y_vapor = result.y,
        rho_liquid_mol_m3 = result.rho_l,
        rho_vapor_mol_m3 = result.rho_v,
        converged = isfinite(result.f) && isfinite(pressure)
    )
end

end