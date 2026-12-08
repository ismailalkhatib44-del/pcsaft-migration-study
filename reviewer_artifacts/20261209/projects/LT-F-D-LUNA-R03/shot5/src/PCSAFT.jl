module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.022e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7405

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491, 97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629, -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815, 26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648, 192.67226447, -161.82646165, -29.666905585]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974, -38.804430052, 93.626774077, -29.666905585]

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    y = Float64.(v)
    all(isfinite, y) || throw(ArgumentError("$name must contain finite values"))
    y
end

function _validate(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive"))

    xf = _vector(x, "composition")
    mf = _vector(m, "m")
    sf = _vector(sigma, "sigma_A")
    ef = _vector(epsilon, "epsilon_K")

    n = length(xf)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mf) == n || throw(ArgumentError("m has the wrong length"))
    length(sf) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ef) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(>=(0.0), xf) || throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xf)
    sx > 0 || throw(ArgumentError("composition must contain a positive amount"))
    abs(sx - 1.0) <= 1e-7 || throw(ArgumentError("composition must be sum-normalized"))
    xf ./= sx

    all(>(0.0), mf) || throw(ArgumentError("m values must be positive"))
    all(>(0.0), sf) || throw(ArgumentError("sigma_A values must be positive"))
    all(>(0.0), ef) || throw(ArgumentError("epsilon_K values must be positive"))

    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    kf = Float64.(kij)
    all(isfinite, kf) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(kf[i, i]) <= 1e-10 || throw(ArgumentError("kij diagonal entries must be zero"))
        for j in 1:n
            abs(kf[i, j] - kf[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if molar_mass === nothing
        return xf, mf, sf, ef, kf
    end

    mm = _vector(molar_mass, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(>(0.0), mm) || throw(ArgumentError("molar masses must be positive"))

    xf, mf, sf, ef, kf, mm
end

function _diameters(T, sigma, epsilon)
    [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
     for i in eachindex(sigma)]
end

function _moments(rho, x, m, d)
    [(pi / 6.0) * rho * sum(x[i] * m[i] * d[i]^n for i in eachindex(x))
     for n in 0:3]
end

function _hard_sphere_a(z)
    z0, z1, z2, z3 = z
    q = 1.0 - z3
    z0 > 0 && z3 > 0 && q > 0 || return NaN

    (3.0 * z1 * z2 / q +
     z2^3 / (z3 * q^2) +
     (z2^3 / z3^2 - z0) * log(q)) / z0
end

function _hard_sphere_z(z)
    z0, z1, z2, z3 = z
    q = 1.0 - z3
    z0 > 0 && q > 0 || return NaN

    z3 / q +
    3.0 * z1 * z2 / (z0 * q^2) +
    z2^3 * (3.0 - z3) / (z0 * q^3)
end

function _gii(d, z2, z3)
    q = 0.5 * d
    u = 1.0 - z3

    1.0 / u +
    3.0 * q * z2 / u^2 +
    2.0 * q^2 * z2^2 / u^3
end

function _dgii_drho(d, z2, z3, rho)
    rho > 0 || return NaN

    dz2 = z2 / rho
    dz3 = z3 / rho
    q = 0.5 * d
    u = 1.0 - z3

    dz3 / u^2 +
    q * (3.0 * dz2 / u^2 + 6.0 * z2 * dz3 / u^3) +
    q^2 * (4.0 * z2 * dz2 / u^3 + 6.0 * z2^2 * dz3 / u^4)
end

function _hard_chain_a(z, x, m, d)
    ahs = _hard_sphere_a(z)
    isfinite(ahs) || return NaN

    mb = sum(x[i] * m[i] for i in eachindex(x))
    mb * ahs -
    sum(x[i] * (m[i] - 1.0) *
        log(_gii(d[i], z[3], z[4])) for i in eachindex(x))
end

function _hard_chain_z(z, x, m, d, rho)
    zhs = _hard_sphere_z(z)
    isfinite(zhs) || return NaN

    chain = 0.0
    for i in eachindex(x)
        g = _gii(d[i], z[3], z[4])
        dg = _dgii_drho(d[i], z[3], z[4], rho)

        isfinite(g) && isfinite(dg) && g > 0 || return NaN
        chain += x[i] * (m[i] - 1.0) * rho * dg / g
    end

    sum(x[i] * m[i] for i in eachindex(x)) * zhs - chain
end

function _coef_a(i, mb)
    A0[i + 1] +
    (mb - 1.0) / mb * A1[i + 1] +
    (mb - 1.0) / mb * (mb - 2.0) / mb * A2[i + 1]
end

function _coef_b(i, mb)
    B0[i + 1] +
    (mb - 1.0) / mb * B1[i + 1] +
    (mb - 1.0) / mb * (mb - 2.0) / mb * B2[i + 1]
end

function _series(eta, mb)
    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0

    for i in 0:6
        ai = _coef_a(i, mb)
        bi = _coef_b(i, mb)
        p = eta^i

        i1 += ai * p
        i2 += bi * p
        di1 += ai * (i + 1.0) * p
        di2 += bi * (i + 1.0) * p
    end

    i1, i2, di1, di2
end

function _c1c2(eta, mb)
    u = 1.0 - eta

    f1 = (8.0 * eta - 2.0 * eta^2) / u^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u * (2.0 - eta))^2

    den = 1.0 + mb * f1 + (1.0 - mb) * f2
    c1 = 1.0 / den

    df1 = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    df2 = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u * (2.0 - eta))^3

    c1, -c1^2 * (mb * df1 + (1.0 - mb) * df2)
end

function _dispersion_moments(T, x, m, sigma, epsilon, kij)
    q1 = 0.0
    q2 = 0.0

    for i in eachindex(x), j in eachindex(x)
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3

        q1 += w * eij / T
        q2 += w * (eij / T)^2
    end

    q1, q2
end

function _core(T, rho, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    zeta = _moments(rho, x, m, d)
    mb = sum(x[i] * m[i] for i in eachindex(x))

    ahc = _hard_chain_a(zeta, x, m, d)
    zhc = _hard_chain_z(zeta, x, m, d, rho)

    eta = zeta[4]
    i1, i2, di1, di2 = _series(eta, mb)
    c1, c2 = _c1c2(eta, mb)
    q1, q2 = _dispersion_moments(T, x, m, sigma, epsilon, kij)

    adisp = -2.0 * pi * rho * i1 * q1 -
            pi * rho * mb * c1 * i2 * q2

    zdisp = -2.0 * pi * rho * di1 * q1 -
            pi * rho * mb * (c1 * di2 + c2 * eta * i2) * q2

    (
        a = ahc + adisp,
        z = 1.0 + zhc + zdisp,
        ahc = ahc,
        adisp = adisp,
        zhc = zhc,
        zdisp = zdisp,
        d = d,
        zeta = zeta,
        mbar = mb
    )
end

function _composition_derivative(T, rho, x, m, sigma, epsilon, kij, k)
    h = min(1e-6, 0.25 * x[k])

    xp = copy(x)
    xm = copy(x)
    xp[k] += h
    xm[k] -= h

    (_core(T, rho, xp, m, sigma, epsilon, kij).a -
     _core(T, rho, xm, m, sigma, epsilon, kij).a) / (2.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, a, z)
    partials = [
        _composition_derivative(T, rho, x, m, sigma, epsilon, kij, k)
        for k in eachindex(x)
    ]

    correction = sum(x[k] * partials[k] for k in eachindex(x))

    [
        a + z - 1.0 + partials[k] - correction - log(z)
        for k in eachindex(x)
    ]
end

_rho_to_angstrom(rho) = rho * N_A / ANGSTROM3_PER_M3

function _maximum_density(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = (pi / 6.0) * sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))

    ETA_MAX / denom * ANGSTROM3_PER_M3 / N_A
end

function _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
    rho > 0 || return 0.0

    c = _core(T, _rho_to_angstrom(rho), x, m, sigma, epsilon, kij)
    isfinite(c.z) && c.z > 0 ? c.z * rho * R * T : NaN
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-3, 1e-5 * T)

    if T > h
        (_core(T + h, rho, x, m, sigma, epsilon, kij).a -
         _core(T - h, rho, x, m, sigma, epsilon, kij).a) / (2.0 * h)
    else
        (_core(T + h, rho, x, m, sigma, epsilon, kij).a -
         _core(T, rho, x, m, sigma, epsilon, kij).a) / h
    end
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij)
    isfinite(rho) && rho > 0 || return nothing

    c = _core(T, _rho_to_angstrom(rho), x, m, sigma, epsilon, kij)
    isfinite(c.a) && isfinite(c.z) && c.z > 0 || return nothing

    at = _temperature_derivative(
        T, _rho_to_angstrom(rho), x, m, sigma, epsilon, kij
    )
    isfinite(at) || return nothing

    lp = _lnphi(
        T, _rho_to_angstrom(rho), x, m, sigma, epsilon, kij,
        c.a, c.z
    )
    all(isfinite, lp) || return nothing

    (
        rho_mol_m3 = rho,
        P_Pa = c.z * rho * R * T,
        Z = c.z,
        ares = c.a,
        Ares_J_mol = R * T * c.a,
        Hres_J_mol = R * T * (c.z - 1.0 - T * at),
        Sres_J_mol_K = R * (-c.a - T * at),
        Gres_J_mol = R * T * (c.a + c.z - 1.0 - log(c.z)),
        lnphi = lp
    )
end

function _bisect_density(T, target, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_at_density(T, lo, x, m, sigma, epsilon, kij) - target
    fhi = _pressure_at_density(T, hi, x, m, sigma, epsilon, kij) - target

    isfinite(flo) && isfinite(fhi) && flo * fhi <= 0 || return NaN

    for _ in 1:160
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_density(T, mid, x, m, sigma, epsilon, kij) - target

        isfinite(fm) || return NaN

        if abs(fm) <= 1e-13 * max(target, 1.0) ||
           abs(hi - lo) <= 1e-13 * max(mid, 1.0)
            return mid
        end

        if flo * fm <= 0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end

    0.5 * (lo + hi)
end

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    target > 0 || return Float64[]

    rhomax = _maximum_density(T, x, m, sigma, epsilon)
    isfinite(rhomax) && rhomax > 0 || return Float64[]

    lo = 1e-10
    ratio = rhomax / lo
    grid = [lo * ratio^(i / 800.0) for i in 0:800]

    roots = Float64[]
    previous_rho = 0.0
    previous_f = -target
    previous_valid = true

    for rho in grid
        f = _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)

        if isfinite(f)
            f -= target

            if previous_valid && previous_f * f <= 0
                root = _bisect_density(
                    T, target, previous_rho, rho,
                    x, m, sigma, epsilon, kij
                )
                isfinite(root) && root > 0 && push!(roots, root)
            end

            previous_rho = rho
            previous_f = f
            previous_valid = true
        else
            previous_valid = false
        end
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if !isempty(unique_roots) &&
           abs(root - unique_roots[end]) <= 1e-8 * max(root, 1.0)
            continue
        end
        push!(unique_roots, root)
    end

    unique_roots
end

function _state_at_pressure(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    states = [
        _state_at_density(T, r, x, m, sigma, epsilon, kij)
        for r in roots
    ]
    states = [s for s in states if s !== nothing]
    isempty(states) && return nothing

    selected = 1

    if phase == "vapor"
        for i in 2:length(states)
            states[i].rho_mol_m3 < states[selected].rho_mol_m3 &&
                (selected = i)
        end
    elseif phase == "liquid"
        for i in 2:length(states)
            states[i].rho_mol_m3 > states[selected].rho_mol_m3 &&
                (selected = i)
        end
    else
        for i in 2:length(states)
            states[i].Gres_J_mol < states[selected].Gres_J_mol &&
                (selected = i)
        end
    end

    states[selected]
end

function _failure(n)
    (
        rho_mol_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        phi = fill(NaN, n),
        lnphi = fill(NaN, n),
        converged = false
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xf, mf, sf, ef, kf = _validate(T_K, x, m, sigma_A, epsilon_K, kij)

    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(rho) && rho > 0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    rho < _maximum_density(T, xf, mf, sf, ef) ||
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )

    c = _core(T, _rho_to_angstrom(rho), xf, mf, sf, ef, kf)
    ok = isfinite(c.a) && isfinite(c.z) && c.z > 0

    (
        P_Pa = ok ? c.z * rho * R * T : NaN,
        Z = ok ? c.z : NaN,
        Ares_J_mol = ok ? R * T * c.a : NaN,
        converged = ok
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    xf, mf, sf, ef, kf, mm = _validate(
        T_K, x, m, sigma_A, epsilon_K, kij;
        molar_mass = molar_mass_g_mol
    )

    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(P) && P > 0 ||
        throw(ArgumentError("P_Pa must be positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    st = _state_at_pressure(T, P, xf, mf, sf, ef, kf, ph)
    st === nothing && return _failure(length(xf))

    phi = exp.(st.lnphi)
    mass_density =
        st.rho_mol_m3 * sum(xf[i] * mm[i] for i in eachindex(xf)) * 1e-3

    (
        rho_mol_m3 = st.rho_mol_m3,
        mass_density_kg_m3 = mass_density,
        P_Pa = st.P_Pa,
        Z = st.Z,
        Ares_J_mol = st.Ares_J_mol,
        Hres_J_mol = st.Hres_J_mol,
        Sres_J_mol_K = st.Sres_J_mol_K,
        phi = phi,
        lnphi = st.lnphi,
        converged = true
    )
end

_logistic(v) =
    v >= 40 ? 1.0 - exp(-v) :
    v <= -40 ? exp(v) :
    1.0 / (1.0 + exp(-v))

_logit(y) = log(y / (1.0 - y))

function _bubble_residual(T, P, y1, xl, m, sigma, epsilon, mm, kij)
    0 < y1 < 1 || return nothing

    y = [y1, 1.0 - y1]

    liquid = _state_at_pressure(T, P, xl, m, sigma, epsilon, kij, "liquid")
    vapor = _state_at_pressure(T, P, y, m, sigma, epsilon, kij, "vapor")

    liquid === nothing && return nothing
    vapor === nothing && return nothing

    r = [
        log(xl[i]) + liquid.lnphi[i] -
        log(y[i]) - vapor.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, r) || return nothing

    (residual = r, liquid = liquid, vapor = vapor)
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    xf, mf, sf, ef, kf, mm = _validate(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        molar_mass = molar_mass_g_mol
    )

    length(xf) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    all(>(0.0), xf) ||
        throw(ArgumentError("bubble_point requires an interior liquid composition"))

    T = Float64(T_K)

    pressure_guesses = [1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10]
    y_guesses = unique(vcat([xf[1]], [0.05, 0.2, 0.5, 0.8, 0.95]))

    for p0 in pressure_guesses, y0 in y_guesses
        u = log(p0)
        v = _logit(clamp(y0, 1e-8, 1.0 - 1e-8))

        current = _bubble_residual(
            T, exp(u), _logistic(v), xf,
            mf, sf, ef, mm, kf
        )
        current === nothing && continue

        for _ in 1:100
            r = current.residual

            if maximum(abs.(r)) < 1e-8
                y1 = _logistic(v)
                return (
                    P_Pa = exp(u),
                    y_vapor = [y1, 1.0 - y1],
                    rho_liquid_mol_m3 = current.liquid.rho_mol_m3,
                    rho_vapor_mol_m3 = current.vapor.rho_mol_m3,
                    converged = true
                )
            end

            du = 1e-4
            dv = 1e-4

            rp = _bubble_residual(
                T, exp(u + du), _logistic(v), xf,
                mf, sf, ef, mm, kf
            )
            rm = _bubble_residual(
                T, exp(u - du), _logistic(v), xf,
                mf, sf, ef, mm, kf
            )
            sp = _bubble_residual(
                T, exp(u), _logistic(v + dv), xf,
                mf, sf, ef, mm, kf
            )
            sm = _bubble_residual(
                T, exp(u), _logistic(v - dv), xf,
                mf, sf, ef, mm, kf
            )

            (rp === nothing || rm === nothing ||
             sp === nothing || sm === nothing) && break

            j11 = (rp.residual[1] - rm.residual[1]) / (2.0 * du)
            j21 = (rp.residual[2] - rm.residual[2]) / (2.0 * du)
            j12 = (sp.residual[1] - sm.residual[1]) / (2.0 * dv)
            j22 = (sp.residual[2] - sm.residual[2]) / (2.0 * dv)

            det = j11 * j22 - j12 * j21
            isfinite(det) && abs(det) > 1e-14 || break

            su = (-r[1] * j22 + r[2] * j12) / det
            sv = (-j11 * r[2] + j21 * r[1]) / det

            accepted = false

            for damping in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625)
                un = clamp(u + damping * su, log(1e-6), log(1e14))
                vn = clamp(v + damping * sv, -35.0, 35.0)

                candidate = _bubble_residual(
                    T, exp(un), _logistic(vn), xf,
                    mf, sf, ef, mm, kf
                )

                if candidate !== nothing &&
                   maximum(abs.(candidate.residual)) <
                   maximum(abs.(r))
                    u, v, current = un, vn, candidate
                    accepted = true
                    break
                end
            end

            accepted || break
        end
    end

    (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

end