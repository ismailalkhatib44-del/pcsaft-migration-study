module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const MAX_ETA = 0.7404

const A0 = (
     0.9105631445,   0.6361281449,    2.6861347891,
   -26.547362491,   97.759208784,  -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,   -2.5030047259,
    21.419793629,  -65.255885330,    83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,    0.5962700728,
    -1.7241829131,  -4.1302112531,   13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,   -4.0025849485,
   -21.003576815,   26.855641363,   206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,    3.8925673390,
   -17.215471648,  192.67226447,   -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,   -9.1558561530,
    20.642075974,  -38.804430052,    93.626774077,
   -29.666905585
)

function _validate_common(T, x, m, sigma, epsilon, kij; masses=nothing)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(xx)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))

    all(isfinite, xx) && all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must be sum-normalized"))
    xx ./= sx

    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ee) ||
        throw(ArgumentError("epsilon_K values must be finite and positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij entries must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))

    mass = nothing
    if masses !== nothing
        mass = Float64.(collect(masses))
        length(mass) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one entry per component"))
        all(v -> isfinite(v) && v > 0.0, mass) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return T, xx, mm, ss, ee, kk, mass
end

_diameters(T, sigma, epsilon) =
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    @inbounds for i in 1:7
        a[i] = A0[i] + f1 * A1[i] + f2 * A2[i]
        b[i] = B0[i] + f1 * B1[i] + f2 * B2[i]
    end
    return a, b
end

function _moments(rhoN, x, m, d)
    factor = (pi / 6.0) * rhoN
    z0 = factor * sum(x .* m)
    z1 = factor * sum(x .* m .* d)
    z2 = factor * sum(x .* m .* d.^2)
    z3 = factor * sum(x .* m .* d.^3)
    return z0, z1, z2, z3
end

function _mixing_sums(T, x, m, sigma, epsilon, kij)
    n = length(x)
    s1 = 0.0
    s2 = 0.0
    @inbounds for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij_T = sqrt(epsilon[i] * epsilon[j]) *
                (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += weight * eij_T
        s2 += weight * eij_T^2
    end
    return s1, s2
end

function _poly_and_weighted_derivative(c, eta)
    p = 0.0
    q = 0.0
    power = 1.0
    @inbounds for j in 0:6
        p += c[j + 1] * power
        q += (j + 1) * c[j + 1] * power
        power *= eta
    end
    return p, q
end

function _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return 0.0

    rhoN = rho * N_A * 1.0e-30
    d = _diameters(T, sigma, epsilon)
    z0, z1, z2, eta = _moments(rhoN, x, m, d)

    if !(isfinite(eta) && eta > 0.0 && eta < 1.0)
        return NaN
    end

    om = 1.0 - eta
    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    mbar = sum(x .* m)
    achain = mbar * ahs

    @inbounds for i in eachindex(x)
        q = 0.5 * d[i]
        gii = 1.0 / om +
              3.0 * q * z2 / om^2 +
              2.0 * q^2 * z2^2 / om^3
        if !(isfinite(gii) && gii > 0.0)
            return NaN
        end
        achain -= x[i] * (m[i] - 1.0) * log(gii)
    end

    acoef, bcoef = _coefficients(mbar)
    I1, _ = _poly_and_weighted_derivative(acoef, eta)
    I2, _ = _poly_and_weighted_derivative(bcoef, eta)

    cden = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / cden

    s1, s2 = _mixing_sums(T, x, m, sigma, epsilon, kij)
    adisp = -2.0 * pi * rhoN * I1 * s1 -
            pi * rhoN * mbar * C1 * I2 * s2

    return achain + adisp
end

function _zfactor_raw(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return 1.0

    rhoN = rho * N_A * 1.0e-30
    d = _diameters(T, sigma, epsilon)
    z0, z1, z2, eta = _moments(rhoN, x, m, d)

    if !(isfinite(eta) && eta > 0.0 && eta < 1.0)
        return NaN
    end

    om = 1.0 - eta
    mbar = sum(x .* m)

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    zhc = mbar * zhs
    @inbounds for i in eachindex(x)
        q = 0.5 * d[i]
        gii = 1.0 / om +
              3.0 * q * z2 / om^2 +
              2.0 * q^2 * z2^2 / om^3

        rho_dg = eta / om^2 +
            q * (3.0 * z2 / om^2 +
                 6.0 * z2 * eta / om^3) +
            q^2 * (4.0 * z2^2 / om^3 +
                   6.0 * z2^2 * eta / om^4)

        zhc -= x[i] * (m[i] - 1.0) * rho_dg / gii
    end

    acoef, bcoef = _coefficients(mbar)
    _, d_eta_I1 = _poly_and_weighted_derivative(acoef, eta)
    I2, d_eta_I2 = _poly_and_weighted_derivative(bcoef, eta)

    cden = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    s1, s2 = _mixing_sums(T, x, m, sigma, epsilon, kij)
    zdisp = -2.0 * pi * rhoN * d_eta_I1 * s1 -
        pi * rhoN * mbar *
        (C1 * d_eta_I2 + C2 * eta * I2) * s2

    return 1.0 + zhc + zdisp
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor_raw(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-4 * T, 1.0e-4)
    h = min(h, 0.2 * T)

    fm2 = _ares_raw(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_raw(T - h, rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_raw(T + h, rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_raw(T + 2.0h, rho, x, m, sigma, epsilon, kij)

    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0h)
end

function _lnphi_raw(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    Z = _zfactor_raw(T, rho, x, m, sigma, epsilon, kij)

    if !(isfinite(Z) && Z > 0.0)
        return fill(NaN, ncomp)
    end

    volume = 1.0 / rho
    result = Vector{Float64}(undef, ncomp)

    function extensive_residual(nvec)
        nt = sum(nvec)
        if !(isfinite(nt) && nt > 0.0 && all(v -> v >= 0.0, nvec))
            return NaN
        end
        xx = nvec ./ nt
        rr = nt / volume
        return nt * _ares_raw(T, rr, xx, m, sigma, epsilon, kij)
    end

    @inbounds for k in 1:ncomp
        base = x[k]
        h = min(1.0e-5, max(base / 4.0, 1.0e-8))

        if base > 2.0h
            nm2 = copy(x)
            nm1 = copy(x)
            np1 = copy(x)
            np2 = copy(x)
            nm2[k] -= 2.0h
            nm1[k] -= h
            np1[k] += h
            np2[k] += 2.0h

            mu_res = (
                extensive_residual(nm2) -
                8.0 * extensive_residual(nm1) +
                8.0 * extensive_residual(np1) -
                extensive_residual(np2)
            ) / (12.0h)
        else
            n0 = copy(x)
            np1 = copy(x)
            np2 = copy(x)
            np3 = copy(x)
            np4 = copy(x)
            np1[k] += h
            np2[k] += 2.0h
            np3[k] += 3.0h
            np4[k] += 4.0h

            mu_res = (
                -25.0 * extensive_residual(n0) +
                48.0 * extensive_residual(np1) -
                36.0 * extensive_residual(np2) +
                16.0 * extensive_residual(np3) -
                3.0 * extensive_residual(np4)
            ) / (12.0h)
        end

        result[k] = mu_res - log(Z)
    end

    return result
end

function _eta_grid()
    grid = Float64[]
    lo = 1.0e-12
    mid = 0.02

    for i in 0:119
        push!(
            grid,
            exp(log(lo) + (log(mid) - log(lo)) * i / 119.0)
        )
    end
    for i in 1:360
        push!(
            grid,
            mid + (MAX_ETA - mid) * i / 360.0
        )
    end

    return grid
end

function _density_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = (pi / 6.0) * sum(x .* m .* d.^3)
    rhoN = eta / denom
    return rhoN * 1.0e30 / N_A
end

function _bisect_density(
    T, Ptarget, a, b, x, m, sigma, epsilon, kij
)
    fa = _pressure_raw(T, a, x, m, sigma, epsilon, kij) - Ptarget
    fb = _pressure_raw(T, b, x, m, sigma, epsilon, kij) - Ptarget

    if !(isfinite(fa) && isfinite(fb))
        return NaN
    end
    if fa == 0.0
        return a
    elseif fb == 0.0
        return b
    elseif signbit(fa) == signbit(fb)
        return NaN
    end

    left = a
    right = b

    for _ in 1:100
        center = 0.5 * (left + right)
        fc = _pressure_raw(
            T, center, x, m, sigma, epsilon, kij
        ) - Ptarget

        if !isfinite(fc)
            right = center
            continue
        end

        if abs(fc) <= max(1.0e-9 * Ptarget, 1.0e-5) ||
           abs(right - left) <=
           1.0e-12 * max(center, 1.0)
            return center
        end

        if signbit(fa) == signbit(fc)
            left = center
            fa = fc
        else
            right = center
            fb = fc
        end
    end

    return 0.5 * (left + right)
end

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    roots = Float64[]
    grid = _eta_grid()

    previous_rho = _density_from_eta(
        T, grid[1], x, m, sigma, epsilon
    )
    previous_f = _pressure_raw(
        T, previous_rho, x, m, sigma, epsilon, kij
    ) - Ptarget

    for idx in 2:length(grid)
        rho = _density_from_eta(
            T, grid[idx], x, m, sigma, epsilon
        )
        f = _pressure_raw(
            T, rho, x, m, sigma, epsilon, kij
        ) - Ptarget

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif signbit(previous_f) != signbit(f)
                root = _bisect_density(
                    T, Ptarget, previous_rho, rho,
                    x, m, sigma, epsilon, kij
                )
                isfinite(root) && push!(roots, root)
            end
        end

        previous_rho = rho
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
           1.0e-7 * max(root, 1.0)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _select_density(
    T, P, roots, x, m, sigma, epsilon, kij, phase
)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = roots[1]
    best_g = Inf

    for rho in roots
        Z = _zfactor_raw(T, rho, x, m, sigma, epsilon, kij)
        ares = _ares_raw(T, rho, x, m, sigma, epsilon, kij)

        if isfinite(Z) && Z > 0.0 && isfinite(ares)
            gres = ares + Z - 1.0 - log(Z)
            if gres < best_g
                best_g = gres
                best = rho
            end
        end
    end

    return best
end

function _state_at_density(
    T, rho, x, m, sigma, epsilon, kij, molar_mass
)
    Z = _zfactor_raw(T, rho, x, m, sigma, epsilon, kij)
    ares = _ares_raw(T, rho, x, m, sigma, epsilon, kij)
    dadt = _temperature_derivative(
        T, rho, x, m, sigma, epsilon, kij
    )
    lnphi = _lnphi_raw(T, rho, x, m, sigma, epsilon, kij)

    Ares = R * T * ares
    Hres = R * T * (-T * dadt + Z - 1.0)
    Sres = R * (-T * dadt - ares)
    mass_density = rho * sum(x .* molar_mass) / 1000.0

    good = isfinite(rho) &&
           isfinite(mass_density) &&
           isfinite(Z) && Z > 0.0 &&
           isfinite(Ares) &&
           isfinite(Hres) &&
           isfinite(Sres) &&
           all(isfinite, lnphi)

    return (
        rho_mol_m3 = rho,
        molar_density_mol_m3 = rho,
        mass_density_kg_m3 = mass_density,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        phi = exp.(lnphi),
        lnphi = lnphi,
        converged = good
    )
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        molar_density_mol_m3 = NaN,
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

"""
Evaluate non-associating PC-SAFT at a prescribed molar density.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xx, mm, ss, ee, kk, _ =
        _validate_common(
            T_K, x, m, sigma_A, epsilon_K, kij
        )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be finite and positive"
        ))

    d = _diameters(T, ss, ee)
    eta = (pi / 6.0) * rho * N_A * 1.0e-30 *
          sum(xx .* mm .* d.^3)

    if !(isfinite(eta) && eta < MAX_ETA)
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )
    end

    Z = _zfactor_raw(T, rho, xx, mm, ss, ee, kk)
    ares = _ares_raw(T, rho, xx, mm, ss, ee, kk)
    P = rho * R * T * Z

    good = isfinite(P) &&
           isfinite(Z) && Z > 0.0 &&
           isfinite(ares)

    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = R * T * ares,
        converged = good
    )
end

"""
Solve a homogeneous pure-fluid or binary PC-SAFT state.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xx, mm, ss, ee, kk, mass = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be \"stable\", \"vapor\", or \"liquid\""
        ))

    roots = _density_roots(T, P, xx, mm, ss, ee, kk)
    rho = _select_density(
        T, P, roots, xx, mm, ss, ee, kk, ph
    )

    rho === nothing && return _failed_state(length(xx))

    return _state_at_density(
        T, rho, xx, mm, ss, ee, kk, mass
    )
end

function _bubble_residual(
    T, P, x, m, sigma, epsilon, kij
)
    liquid_roots = _density_roots(
        T, P, x, m, sigma, epsilon, kij
    )
    isempty(liquid_roots) &&
        return (NaN, copy(x), NaN, NaN, false)

    rhoL = last(liquid_roots)
    lnphiL = _lnphi_raw(
        T, rhoL, x, m, sigma, epsilon, kij
    )
    all(isfinite, lnphiL) ||
        return (NaN, copy(x), NaN, NaN, false)

    y = max.(copy(x), 1.0e-12)
    y ./= sum(y)
    inner_converged = false

    for _ in 1:100
        vapor_roots = _density_roots(
            T, P, y, m, sigma, epsilon, kij
        )
        isempty(vapor_roots) &&
            return (NaN, y, rhoL, NaN, false)

        rhoV = first(vapor_roots)
        lnphiV = _lnphi_raw(
            T, rhoV, y, m, sigma, epsilon, kij
        )
        all(isfinite, lnphiV) ||
            return (NaN, y, rhoL, rhoV, false)

        K = exp.(clamp.(lnphiL .- lnphiV, -100.0, 100.0))
        raw = x .* K
        S = sum(raw)

        isfinite(S) && S > 0.0 ||
            return (NaN, y, rhoL, rhoV, false)

        ynew = raw ./ S
        err = maximum(abs.(ynew .- y))
        y .= 0.6 .* ynew .+ 0.4 .* y
        y ./= sum(y)

        if err < 1.0e-10
            inner_converged = true
            break
        end
    end

    vapor_roots = _density_roots(
        T, P, y, m, sigma, epsilon, kij
    )
    isempty(vapor_roots) &&
        return (NaN, y, rhoL, NaN, false)

    rhoV = first(vapor_roots)
    lnphiV = _lnphi_raw(
        T, rhoV, y, m, sigma, epsilon, kij
    )
    all(isfinite, lnphiV) ||
        return (NaN, y, rhoL, rhoV, false)

    K = exp.(clamp.(lnphiL .- lnphiV, -100.0, 100.0))
    raw = x .* K
    S = sum(raw)

    isfinite(S) && S > 0.0 ||
        return (NaN, y, rhoL, rhoV, false)

    y = raw ./ S
    separated = isfinite(rhoL) &&
                isfinite(rhoV) &&
                rhoL > 1.01 * rhoV
    ok = inner_converged && separated

    return (log(S), y, rhoL, rhoV, ok)
end

"""
Calculate an isothermal binary bubble point by fugacity equality.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mm, ss, ee, kk, _ = _validate_common(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires exactly two components"
        ))

    pressures = [
        exp(
            log(1.0) +
            (log(1.0e9) - log(1.0)) * i / 100.0
        )
        for i in 0:100
    ]

    bracket = nothing
    previous = nothing
    best = nothing
    best_abs = Inf

    for P in pressures
        f, y, rhoL, rhoV, ok =
            _bubble_residual(
                T, P, x, mm, ss, ee, kk
            )

        if ok
            if abs(f) < best_abs
                best_abs = abs(f)
                best = (P, f, y, rhoL, rhoV)
            end

            if previous !== nothing
                P0, f0 = previous
                if f == 0.0 || signbit(f) != signbit(f0)
                    bracket = (P0, P, f0, f)
                    break
                end
            end
            previous = (P, f)
        else
            previous = nothing
        end
    end

    if bracket === nothing
        if best !== nothing && best_abs < 1.0e-7
            P, _, y, rhoL, rhoV = best
            return (
                P_Pa = P,
                y_vapor = y ./ sum(y),
                rho_liquid_mol_m3 = rhoL,
                rho_vapor_mol_m3 = rhoV,
                converged = true
            )
        end

        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    Plo, Phi, flo, _ = bracket
    final = nothing

    for _ in 1:80
        Pmid = exp(0.5 * (log(Plo) + log(Phi)))
        fmid, ymid, rhoLmid, rhoVmid, ok =
            _bubble_residual(
                T, Pmid, x, mm, ss, ee, kk
            )

        if !ok
            break
        end

        final = (Pmid, fmid, ymid, rhoLmid, rhoVmid)

        if abs(fmid) < 1.0e-10 ||
           abs(log(Phi / Plo)) < 1.0e-10
            break
        end

        if signbit(flo) == signbit(fmid)
            Plo = Pmid
            flo = fmid
        else
            Phi = Pmid
        end
    end

    if final === nothing
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    P, f, y, rhoL, rhoV = final
    good = isfinite(P) &&
           P > 0.0 &&
           abs(f) < 1.0e-6 &&
           all(isfinite, y) &&
           abs(sum(y) - 1.0) < 1.0e-8 &&
           isfinite(rhoL) &&
           isfinite(rhoV) &&
           rhoL > rhoV

    return (
        P_Pa = P,
        y_vapor = y ./ sum(y),
        rho_liquid_mol_m3 = rhoL,
        rho_vapor_mol_m3 = rhoV,
        converged = good
    )
end

end