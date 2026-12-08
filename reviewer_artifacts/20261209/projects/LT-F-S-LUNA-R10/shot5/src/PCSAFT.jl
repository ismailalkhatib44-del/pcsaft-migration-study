module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM_VOLUME_PER_MOL = NA * 1.0e-30
const MAX_PACKING = 0.7405

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]
const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

_vec(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _matrix(kij, n)
    if kij isa Number
        n == 1 || throw(ArgumentError("kij must be an n×n matrix"))
        return zeros(Float64, 1, 1)
    elseif kij isa AbstractMatrix
        K = Float64.(kij)
    elseif kij isa AbstractVector &&
           length(kij) == n &&
           all(v -> v isa AbstractVector && length(v) == n, kij)
        K = zeros(Float64, n, n)
        for i in 1:n, j in 1:n
            K[i, j] = Float64(kij[i][j])
        end
    elseif kij isa AbstractVector && isempty(kij) && n == 1
        return zeros(Float64, 1, 1)
    else
        throw(ArgumentError("kij must be an n×n matrix"))
    end

    size(K) == (n, n) || throw(ArgumentError("kij must have dimensions n×n"))
    all(isfinite, K) || throw(ArgumentError("kij contains non-finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-9 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    all(K .< 1.0) || throw(ArgumentError("all kij values must be less than one"))
    return K
end

function _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xv = _vec(x)
    mv = _vec(m)
    sv = _vec(sigma_A)
    ev = _vec(epsilon_K)
    Mv = _vec(molar_mass_g_mol)

    n = length(xv)
    n > 0 || throw(ArgumentError("at least one component is required"))

    length(mv) == n && length(sv) == n && length(ev) == n &&
        length(Mv) == n ||
        throw(ArgumentError("all component vectors must have the same length"))

    all(isfinite, xv) && all(xv .>= 0.0) ||
        throw(ArgumentError("composition must be finite and nonnegative"))

    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have positive sum"))
    xv ./= sx

    all(isfinite, mv) && all(mv .> 0.0) ||
        throw(ArgumentError("m must be positive and finite"))
    all(isfinite, sv) && all(sv .> 0.0) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ev) && all(ev .> 0.0) ||
        throw(ArgumentError("epsilon_K must be positive and finite"))
    all(isfinite, Mv) && all(Mv .> 0.0) ||
        throw(ArgumentError("molar mass must be positive and finite"))

    return xv, mv, sv, ev, Mv, _matrix(kij, n)
end

function _coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    a = [A0[i] + q1 * A1[i] + q2 * A2[i] for i in 1:7]
    b = [B0[i] + q1 * B1[i] + q2 * B2[i] for i in 1:7]
    return a, b
end

_diameters(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _radial_pair(di, dj, xi2, eta)
    q = di * dj / (di + dj)
    om = 1.0 - eta

    g = 1.0 / om +
        3.0 * q * xi2 / om^2 +
        2.0 * q^2 * xi2^2 / om^3

    rg = eta / om^2 +
        q * (3.0 * xi2 / om^2 + 6.0 * xi2 * eta / om^3) +
        q^2 * (4.0 * xi2^2 / om^3 + 6.0 * xi2^2 * eta / om^4)

    return g, rg
end

function _hard_sphere_helmholtz(xi0, xi1, xi2, eta)
    eta <= 0.0 && return 0.0
    om = 1.0 - eta

    value = 3.0 * xi1 * xi2 / om +
            xi2^3 / (eta * om^2) +
            (xi2^3 / eta^2 - xi0) * log1p(-eta)

    value / xi0
end

function _calc_raw(T, rho, x, m, sigma, epsilon, K)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho > 0.0 || throw(ArgumentError("density must be positive"))

    d = _diameters(T, sigma, epsilon)
    rho_number = rho * ANGSTROM_VOLUME_PER_MOL

    xi = [pi / 6.0 * rho_number *
          sum(x[i] * m[i] * d[i]^p for i in eachindex(x))
          for p in 0:3]

    xi0, xi1, xi2, eta = xi
    eta < MAX_PACKING ||
        throw(DomainError(eta, "packing fraction exceeds physical limit"))

    mbar = sum(x .* m)
    acoef, bcoef = _coefficients(mbar)

    om = 1.0 - eta
    zhs = eta / om +
        3.0 * xi1 * xi2 / (xi0 * om^2) +
        (3.0 - eta) * xi2^3 / (xi0 * om^3)

    gii = similar(d)
    rgii = similar(d)

    for i in eachindex(d)
        gii[i], rgii[i] = _radial_pair(d[i], d[i], xi2, eta)
    end

    zhc = mbar * zhs -
        sum(x[i] * (m[i] - 1.0) * rgii[i] / gii[i]
            for i in eachindex(x))

    c1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2

    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3)

    ahs = _hard_sphere_helmholtz(xi0, xi1, xi2, eta)
    ahc = mbar * ahs -
        sum(x[i] * (m[i] - 1.0) * log(gii[i])
            for i in eachindex(x))

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 0:6
        I1 += acoef[j + 1] * eta^j
        I2 += bcoef[j + 1] * eta^j
        d_eta_I1 += acoef[j + 1] * (j + 1.0) * eta^j
        d_eta_I2 += bcoef[j + 1] * (j + 1.0) * eta^j
    end

    s1 = 0.0
    s2 = 0.0

    for i in eachindex(x), j in eachindex(x)
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - K[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3

        s1 += w * (eij / T)
        s2 += w * (eij / T)^2
    end

    adisp = -2.0 * pi * rho_number * I1 * s1 -
        pi * rho_number * mbar * c1 * I2 * s2

    zdisp = -2.0 * pi * rho_number * d_eta_I1 * s1 -
        pi * rho_number * mbar *
        (c1 * d_eta_I2 + c2 * eta * I2) * s2

    (; a = ahc + adisp,
      z = 1.0 + zhc + zdisp,
      zhc = zhc,
      zdisp = zdisp,
      eta = eta,
      d = d,
      gii = gii,
      c1 = c1,
      c2 = c2,
      I1 = I1,
      I2 = I2,
      d_eta_I1 = d_eta_I1,
      d_eta_I2 = d_eta_I2,
      s1 = s1,
      s2 = s2,
      mbar = mbar)
end

_ares_reduced(T, rho, x, m, sigma, epsilon, K) =
    _calc_raw(T, rho, x, m, sigma, epsilon, K).a

function _lnphi(T, rho, x, m, sigma, epsilon, K, c)
    n = length(x)
    gradients = zeros(Float64, n)

    for i in 1:n
        h = max(1.0e-7, 1.0e-5 * max(x[i], 1.0))
        xp = copy(x)
        xp[i] += h

        if x[i] > h
            xm = copy(x)
            xm[i] -= h
            gradients[i] =
                (_ares_reduced(T, rho, xp, m, sigma, epsilon, K) -
                 _ares_reduced(T, rho, xm, m, sigma, epsilon, K)) / (2.0 * h)
        else
            gradients[i] =
                (_ares_reduced(T, rho, xp, m, sigma, epsilon, K) - c.a) / h
        end
    end

    correction = dot(x, gradients)

    [c.a + c.z - 1.0 + gradients[i] - correction - log(c.z)
     for i in 1:n]
end

function _state_at_density(T, rho, x, m, sigma, epsilon, M, K)
    c = _calc_raw(T, rho, x, m, sigma, epsilon, K)
    c.z > 0.0 || return nothing

    hT = max(1.0e-3, 2.0e-5 * T)
    ap = _ares_reduced(T + hT, rho, x, m, sigma, epsilon, K)
    am = _ares_reduced(T - hT, rho, x, m, sigma, epsilon, K)
    da_dT = (ap - am) / (2.0 * hT)

    hres = R * T * (-T * da_dT + c.z - 1.0)
    sres = R * (-T * da_dT - c.a + log(c.z))
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, K, c)

    all(isfinite, lnphi) || return nothing

    (; rho_mol_m3 = rho,
      mass_density_kg_m3 = rho * dot(x, M) / 1000.0,
      Z = c.z,
      Ares_J_mol = R * T * c.a,
      Hres_J_mol = hres,
      Sres_J_mol_K = sres,
      lnphi = lnphi,
      phi = exp.(lnphi),
      converged = true)
end

_pressure_value(T, rho, x, m, sigma, epsilon, K) =
    _calc_raw(T, rho, x, m, sigma, epsilon, K).z * R * T * rho

function _try_pressure(T, rho, x, m, sigma, epsilon, K, P)
    try
        value = _pressure_value(T, rho, x, m, sigma, epsilon, K) - P
        isfinite(value) ? value : NaN
    catch
        NaN
    end
end

function _bisect_pressure(T, lo, hi, x, m, sigma, epsilon, K, P, flo)
    for _ in 1:140
        mid = 0.5 * (lo + hi)
        fm = _try_pressure(T, mid, x, m, sigma, epsilon, K, P)

        if !isfinite(fm)
            hi = mid
        elseif abs(fm) <= max(1.0e-5, 1.0e-11 * P)
            return mid
        elseif flo * fm <= 0.0
            hi = mid
        else
            lo = mid
            flo = fm
        end

        abs(hi - lo) <= 1.0e-11 * max(mid, 1.0) &&
            return 0.5 * (lo + hi)
    end

    0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, K)
    d = _diameters(T, sigma, epsilon)
    denominator = pi / 6.0 * ANGSTROM_VOLUME_PER_MOL *
        sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))

    rho_max = 0.999999 * MAX_PACKING / denominator
    rho_min = max(1.0e-8, 1.0e-10 * P / (R * T))
    grid = exp.(range(log(rho_min), log(rho_max), length = 1400))
    roots = Float64[]

    previous_rho = grid[1]
    previous_f = _try_pressure(T, previous_rho, x, m, sigma, epsilon, K, P)

    for rho in grid[2:end]
        f = _try_pressure(T, rho, x, m, sigma, epsilon, K, P)

        if isfinite(previous_f) && isfinite(f) &&
           (previous_f == 0.0 || f == 0.0 || previous_f * f < 0.0)

            root = if previous_f == 0.0
                previous_rho
            elseif f == 0.0
                rho
            else
                _bisect_pressure(T, previous_rho, rho, x, m,
                                 sigma, epsilon, K, P, previous_f)
            end

            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-7 * max(root, 1.0)
                push!(roots, root)
            end
        end

        previous_rho = rho
        previous_f = f
    end

    roots
end

function _failed_state(n)
    nanv = fill(NaN, n)

    (; rho_mol_m3 = NaN,
      mass_density_kg_m3 = NaN,
      Z = NaN,
      Ares_J_mol = NaN,
      Hres_J_mol = NaN,
      Sres_J_mol_K = NaN,
      lnphi = nanv,
      phi = nanv,
      converged = false)
end

function _state_internal(T, P, x, m, sigma, epsilon, M, K, phase)
    pname = lowercase(String(phase))
    pname in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, x, m, sigma, epsilon, K)
    isempty(roots) && return nothing

    idx = if pname == "vapor"
        1
    elseif pname == "liquid"
        length(roots)
    else
        values = Float64[]
        valid_roots = Int[]

        for (j, rho) in enumerate(roots)
            c = _calc_raw(T, rho, x, m, sigma, epsilon, K)
            if c.z > 0.0
                push!(values, c.a + c.z - 1.0 - log(c.z))
                push!(valid_roots, j)
            end
        end

        isempty(values) && return nothing
        valid_roots[argmin(values)]
    end

    _state_at_density(T, roots[idx], x, m, sigma, epsilon, M, K)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)

    T = Float64(T_K)
    P = Float64(P_Pa)

    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    P > 0.0 || throw(ArgumentError("P_Pa must be positive"))

    xv, mv, sv, ev, Mv, K =
        _prepare(x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    result = _state_internal(T, P, xv, mv, sv, ev, Mv, K, phase)
    result === nothing ? _failed_state(length(xv)) : result
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    T > 0.0 || throw(ArgumentError("T_K must be positive"))
    rho > 0.0 || throw(ArgumentError("rho_mol_m3 must be positive"))

    mv = _vec(m)
    dummy_mass = ones(Float64, length(mv))
    xv, mv, sv, ev, _, K =
        _prepare(x, mv, sigma_A, epsilon_K, dummy_mass, kij)

    c = _calc_raw(T, rho, xv, mv, sv, ev, K)

    (; P_Pa = c.z * R * T * rho,
      Z = c.z,
      Ares_J_mol = R * T * c.a,
      converged = isfinite(c.z) && c.z > 0.0)
end

_logistic(v) = v >= 35.0 ? 1.0 - 1.0e-15 :
               v <= -35.0 ? 1.0e-15 :
               1.0 / (1.0 + exp(-v))

_logit(y) = log(y / (1.0 - y))

function _bubble_eval(T, P, xl, y1, m, sigma, epsilon, M, K)
    y = [y1, 1.0 - y1]

    sl = _state_internal(T, P, xl, m, sigma, epsilon, M, K, "liquid")
    sv = _state_internal(T, P, y, m, sigma, epsilon, M, K, "vapor")

    (sl === nothing || sv === nothing) && return nothing

    (; r1 = log(y[1]) + sv.lnphi[1] - log(xl[1]) - sl.lnphi[1],
      r2 = log(y[2]) + sv.lnphi[2] - log(xl[2]) - sl.lnphi[2],
      sl = sl,
      sv = sv,
      y = y)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)

    T = Float64(T_K)
    T > 0.0 || throw(ArgumentError("T_K must be positive"))

    xv, mv, sv, ev, Mv, K =
        _prepare(x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    xl = clamp.(xv, 1.0e-12, 1.0 - 1.0e-12)
    xl ./= sum(xl)

    for p0 in (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8, 1.0e9)
        u = log(p0)
        v = _logit(xl[1])

        for _ in 1:80
            P = exp(clamp(u, log(1.0e-2), log(1.0e12)))
            base = _bubble_eval(T, P, xl, _logistic(v),
                                mv, sv, ev, Mv, K)
            base === nothing && break

            n0 = max(abs(base.r1), abs(base.r2))
            if n0 < 2.0e-8
                return (; P_Pa = P,
                        y_vapor = base.y,
                        rho_liquid_mol_m3 = base.sl.rho_mol_m3,
                        rho_vapor_mol_m3 = base.sv.rho_mol_m3,
                        converged = true)
            end

            du = 2.0e-3
            dv = 2.0e-3

            bu = _bubble_eval(T, exp(u + du), xl, _logistic(v),
                              mv, sv, ev, Mv, K)
            bv = _bubble_eval(T, P, xl, _logistic(v + dv),
                              mv, sv, ev, Mv, K)
            (bu === nothing || bv === nothing) && break

            j11 = (bu.r1 - base.r1) / du
            j21 = (bu.r2 - base.r2) / du
            j12 = (bv.r1 - base.r1) / dv
            j22 = (bv.r2 - base.r2) / dv

            det = j11 * j22 - j12 * j21
            abs(det) > 1.0e-12 || break

            su = (-base.r1 * j22 + j12 * base.r2) / det
            svstep = (j21 * base.r1 - j11 * base.r2) / det

            accepted = false

            for damp in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125)
                un = clamp(u + damp * su, log(1.0e-2), log(1.0e12))
                vn = clamp(v + damp * svstep, -35.0, 35.0)

                trial = _bubble_eval(T, exp(un), xl, _logistic(vn),
                                     mv, sv, ev, Mv, K)

                if trial !== nothing &&
                   max(abs(trial.r1), abs(trial.r2)) < n0
                    u = un
                    v = vn
                    accepted = true
                    break
                end
            end

            accepted || break
        end
    end

    (; P_Pa = NaN,
      y_vapor = [NaN, NaN],
      rho_liquid_mol_m3 = NaN,
      rho_vapor_mol_m3 = NaN,
      converged = false)
end

end