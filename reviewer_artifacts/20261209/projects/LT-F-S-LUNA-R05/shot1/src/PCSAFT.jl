module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const RHO_A_SCALE = AVOGADRO / ANGSTROM3_PER_M3
const ETA_MAX = 0.7404

struct Parameters
    n::Int
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(name, value, n)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(value) == n || throw(ArgumentError("$name has the wrong length"))
    result = Float64.(value)
    all(isfinite, result) || throw(ArgumentError("$name contains non-finite values"))
    result
end

function _make_parameters(x, m, sigma_A, epsilon_K, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n > 0 || throw(ArgumentError("x must not be empty"))

    xx = Float64.(x)
    all(isfinite, xx) || throw(ArgumentError("x contains non-finite values"))
    all(v -> v >= 0.0, xx) || throw(ArgumentError("compositions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-6 ||
        throw(ArgumentError("composition must be normalized and sum to one"))
    xx ./= sx

    mm = _vector("m", m, n)
    ss = _vector("sigma_A", sigma_A, n)
    ee = _vector("epsilon_K", epsilon_K, n)

    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size length(x) by length(x)"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij contains non-finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    Parameters(n, xx, mm, ss, ee, kk)
end

function _validate_mass(molar_mass_g_mol, n)
    mass = _vector("molar_mass_g_mol", molar_mass_g_mol, n)
    all(v -> v > 0.0, mass) || throw(ArgumentError("molar masses must be positive"))
    mass
end

function _validate_temperature(T)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    Float64(T)
end

function _validate_pressure(P)
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))
    Float64(P)
end

function _diameters(T, p::Parameters)
    p.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* p.epsilon ./ T))
end

function _coefficients(mbar)
    a0 = (
        0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
        97.759208784, -159.59154087, 91.297774084
    )
    a1 = (
        -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
        -65.255885330, 83.318680481, -33.746922930
    )
    a2 = (
        -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
        -4.1302112531, 13.776631870, -8.6728470368
    )
    b0 = (
        0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
        26.855641363, 206.55133841, -355.60235612
    )
    b1 = (
        -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
        192.67226447, -161.82646165, -165.20769346
    )
    b2 = (
        0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
        -38.804430052, 93.626774077, -29.666905585
    )

    aa = zeros(7)
    bb = zeros(7)
    for i in 0:6
        aa[i + 1] = a0[i + 1] +
                    ((mbar - 1.0) / mbar) * a1[i + 1] +
                    ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) * a2[i + 1]
        bb[i + 1] = b0[i + 1] +
                    ((mbar - 1.0) / mbar) * b1[i + 1] +
                    ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) * b2[i + 1]
    end
    aa, bb
end

function _reduced(T, rho_A3, p::Parameters)
    rho_A3 > 0.0 || throw(ArgumentError("density must be positive"))

    d = _diameters(T, p)
    zeta = zeros(4)
    for n in 0:3
        zeta[n + 1] = (pi / 6.0) * rho_A3 *
                      sum(p.x[i] * p.m[i] * d[i]^n for i in 1:p.n)
    end

    eta = zeta[4]
    eta < 1.0 || throw(ArgumentError("packing fraction must be below one"))
    z0, z1, z2, z3 = zeta

    ahs = (3.0 * z1 * z2 / (1.0 - z3) +
           z2^3 / (z3 * (1.0 - z3)^2) +
           (z2^3 / z3^2 - z0) * log(1.0 - z3)) / z0

    zhs = z3 / (1.0 - z3) +
          3.0 * z1 * z2 / (z0 * (1.0 - z3)^2) +
          z2^3 * (3.0 - z3) / (z0 * (1.0 - z3)^3)

    gii = zeros(p.n)
    rgii = zeros(p.n)
    ahc = 0.0

    for i in 1:p.n
        di = d[i]
        g = 1.0 / (1.0 - z3)
        g += (di * di / (di + di)) * 3.0 * z2 / (1.0 - z3)^2
        g += (di * di / (di + di))^2 * 2.0 * z2^2 / (1.0 - z3)^3
        gii[i] = g

        rg = z3 / (1.0 - z3)^2
        rg += (di * di / (di + di)) *
              (3.0 * z2 / (1.0 - z3)^2 +
               6.0 * z2 * z3 / (1.0 - z3)^3)
        rg += (di * di / (di + di))^2 *
              (4.0 * z2^2 / (1.0 - z3)^3 +
               6.0 * z2^2 * z3 / (1.0 - z3)^4)
        rgii[i] = rg

        ahc += p.x[i] * (p.m[i] - 1.0) * log(g)
    end

    mbar = sum(p.x[i] * p.m[i] for i in 1:p.n)
    ahc = mbar * ahs - ahc
    zhc = mbar * zhs -
          sum(p.x[i] * (p.m[i] - 1.0) * rgii[i] / gii[i] for i in 1:p.n)

    aa, bb = _coefficients(mbar)
    I1 = sum(aa[i + 1] * eta^i for i in 0:6)
    I2 = sum(bb[i + 1] * eta^i for i in 0:6)
    dEtaI1 = sum(aa[i + 1] * (i + 1) * eta^i for i in 0:6)
    dEtaI2 = sum(bb[i + 1] * (i + 1) * eta^i for i in 0:6)

    e1 = 0.0
    e2 = 0.0
    for i in 1:p.n
        for j in 1:p.n
            sij = 0.5 * (p.sigma[i] + p.sigma[j])
            eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
            e1 += p.x[i] * p.x[j] * p.m[i] * p.m[j] *
                  (eij / T) * sij^3
            e2 += p.x[i] * p.x[j] * p.m[i] * p.m[j] *
                  (eij / T)^2 * sij^3
        end
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            ((1.0 - eta) * (2.0 - eta))^2
    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rho_A3 * I1 * e1 -
            pi * rho_A3 * mbar * c1 * I2 * e2

    zdisp = -2.0 * pi * rho_A3 * dEtaI1 * e1 -
            pi * rho_A3 * mbar * (c1 * dEtaI2 + c2 * eta * I2) * e2

    (
        a = ahc + adisp,
        ahc = ahc,
        adisp = adisp,
        zhc = zhc,
        zdisp = zdisp,
        Z = 1.0 + zhc + zdisp,
        zeta = zeta,
        eta = eta,
        d = d,
        gii = gii,
        c1 = c1,
        c2 = c2,
        I1 = I1,
        I2 = I2
    )
end

function _pressure_value(T, rho_mol_m3, p::Parameters)
    rho_A3 = rho_mol_m3 * RHO_A_SCALE
    red = _reduced(T, rho_A3, p)
    red.Z * R * T * rho_mol_m3
end

function _density_roots(T, P, p::Parameters)
    d = _diameters(T, p)
    denom = sum(p.x[i] * p.m[i] * d[i]^3 for i in 1:p.n)
    rho_max_A3 = ETA_MAX * 6.0 / (pi * denom)
    rho_max = rho_max_A3 / RHO_A_SCALE

    rho_lo = rho_max * 1.0e-14
    rho_hi = rho_max * 0.999999
    rho_lo > 0.0 || return Float64[]

    nscan = 360
    logs = range(log(rho_lo), log(rho_hi), length=nscan + 1)
    rhos = Float64[]
    previous_rho = exp(first(logs))
    previous_value = try
        _pressure_value(T, previous_rho, p) - P
    catch
        NaN
    end

    for q in 2:length(logs)
        current_rho = exp(logs[q])
        current_value = try
            _pressure_value(T, current_rho, p) - P
        catch
            NaN
        end

        if isfinite(previous_value) && isfinite(current_value)
            bracketed = (previous_value <= 0.0 && current_value >= 0.0) ||
                        (previous_value >= 0.0 && current_value <= 0.0)
            if bracketed
                lo = previous_rho
                hi = current_rho
                flo = previous_value
                fhi = current_value

                for _ in 1:160
                    mid = 0.5 * (lo + hi)
                    fm = try
                        _pressure_value(T, mid, p) - P
                    catch
                        NaN
                    end
                    isfinite(fm) || break

                    if abs(fm) <= max(1.0e-8 * P, 1.0e-5)
                        lo = mid
                        hi = mid
                        break
                    end

                    if (flo <= 0.0 && fm >= 0.0) ||
                       (flo >= 0.0 && fm <= 0.0)
                        hi = mid
                        fhi = fm
                    else
                        lo = mid
                        flo = fm
                    end

                    abs(hi - lo) <= 1.0e-11 * max(mid, 1.0) && break
                end

                root = 0.5 * (lo + hi)
                if isempty(rhos) ||
                   abs(root - rhos[end]) > 1.0e-6 * max(root, rhos[end], 1.0)
                    push!(rhos, root)
                end
            end
        end

        previous_rho = current_rho
        previous_value = current_value
    end

    sort!(rhos)
    rhos
end

function _composition_derivatives(T, rho_A3, p::Parameters)
    a0 = _reduced(T, rho_A3, p).a
    derivatives = zeros(p.n)

    for k in 1:p.n
        h = 1.0e-6 * max(1.0, abs(p.x[k]))
        xp = copy(p.x)
        xm = copy(p.x)

        if p.x[k] > 2.0 * h
            xp[k] += h
            xm[k] -= h
            pp = Parameters(p.n, xp, p.m, p.sigma, p.epsilon, p.kij)
            pm = Parameters(p.n, xm, p.m, p.sigma, p.epsilon, p.kij)
            derivatives[k] =
                (_reduced(T, rho_A3, pp).a - _reduced(T, rho_A3, pm).a) / (2.0 * h)
        else
            xp[k] += h
            pp = Parameters(p.n, xp, p.m, p.sigma, p.epsilon, p.kij)
            derivatives[k] = (_reduced(T, rho_A3, pp).a - a0) / h
        end
    end

    derivatives
end

function _lnphi(T, rho_mol_m3, p::Parameters, red=nothing)
    rho_A3 = rho_mol_m3 * RHO_A_SCALE
    r = red === nothing ? _reduced(T, rho_A3, p) : red
    a = r.a
    z = r.Z
    z > 0.0 || throw(ArgumentError("calculated compressibility factor is nonpositive"))

    if p.n == 1
        return [a + z - 1.0 - log(z)]
    end

    da_dx = _composition_derivatives(T, rho_A3, p)
    mu = zeros(p.n)
    correction = sum(p.x[i] * da_dx[i] for i in 1:p.n)
    for i in 1:p.n
        mu[i] = a + z - 1.0 + da_dx[i] - correction
    end
    mu .- log(z)
end

function _temperature_derivative(T, rho_mol_m3, p::Parameters)
    h = max(1.0e-3, 1.0e-4 * T)
    rp = _reduced(T + h, rho_mol_m3 * RHO_A_SCALE, p).a
    rm = _reduced(T - h, rho_mol_m3 * RHO_A_SCALE, p).a
    (rp - rm) / (2.0 * h)
end

function _state_at_density(T, rho_mol_m3, p::Parameters)
    red = _reduced(T, rho_mol_m3 * RHO_A_SCALE, p)
    lnphi = _lnphi(T, rho_mol_m3, p, red)
    da_dT = _temperature_derivative(T, rho_mol_m3, p)
    hres = R * T * (-T * da_dT + red.Z - 1.0)
    sres = R * (-red.a - T * da_dT + log(red.Z))

    (
        rho_mol_m3 = rho_mol_m3,
        Z = red.Z,
        Ares_J_mol = R * T * red.a,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        reduced = red
    )
end

function _select_root(T, P, roots, p::Parameters, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    bestg = Inf
    for rho in roots
        red = _reduced(T, rho * RHO_A_SCALE, p)
        if red.Z > 0.0
            gres = red.a + red.Z - 1.0 - log(red.Z)
            if gres < bestg
                best = rho
                bestg = gres
            end
        end
    end
    best
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _validate_temperature(T_K)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))
    p = _make_parameters(x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    red = _reduced(T, rho * RHO_A_SCALE, p)

    (
        P_Pa = red.Z * R * T * rho,
        Z = red.Z,
        Ares_J_mol = R * T * red.a,
        converged = true
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _validate_temperature(T_K)
    P = _validate_pressure(P_Pa)
    p = _make_parameters(x, m, sigma_A, epsilon_K, kij)
    mass = _validate_mass(molar_mass_g_mol, p.n)

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, p)
    if isempty(roots)
        return (
            rho_mol_m3 = NaN,
            rho_mass_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = fill(NaN, p.n),
            phi = fill(NaN, p.n),
            converged = false,
            phase = phase_name
        )
    end

    rho = _select_root(T, P, roots, p, phase_name)
    result = _state_at_density(T, rho, p)
    mass_density = rho * sum(p.x[i] * mass[i] for i in 1:p.n) / 1000.0

    (
        rho_mol_m3 = result.rho_mol_m3,
        rho_mass_kg_m3 = mass_density,
        Z = result.Z,
        Ares_J_mol = result.Ares_J_mol,
        Hres_J_mol = result.Hres_J_mol,
        Sres_J_mol_K = result.Sres_J_mol_K,
        lnphi = result.lnphi,
        phi = result.phi,
        converged = true,
        phase = phase_name
    )
end

function _logsumexp(v)
    vmax = maximum(v)
    vmax + log(sum(exp.(v .- vmax)))
end

function _bubble_at_pressure(T, P, xliq, p::Parameters)
    pl = Parameters(p.n, copy(xliq), p.m, p.sigma, p.epsilon, p.kij)
    liquid_roots = _density_roots(T, P, pl)
    length(liquid_roots) >= 2 || return nothing

    rho_l = last(liquid_roots)
    red_l = _reduced(T, rho_l * RHO_A_SCALE, pl)
    lnphi_l = _lnphi(T, rho_l, pl, red_l)

    y = copy(xliq)
    vapor_rho = NaN
    lnraw = zeros(2)
    converged_inner = false

    for _ in 1:80
        y[1] = clamp(y[1], 1.0e-12, 1.0 - 1.0e-12)
        y[2] = 1.0 - y[1]
        pv = Parameters(2, copy(y), p.m, p.sigma, p.epsilon, p.kij)
        vapor_roots = _density_roots(T, P, pv)
        isempty(vapor_roots) && return nothing

        vapor_rho = first(vapor_roots)
        red_v = _reduced(T, vapor_rho * RHO_A_SCALE, pv)
        lnphi_v = _lnphi(T, vapor_rho, pv, red_v)

        lnraw = log.(xliq) .+ lnphi_l .- lnphi_v
        lse = _logsumexp(lnraw)
        ynew = exp.(lnraw .- lse)
        ynew ./= sum(ynew)

        if maximum(abs.(ynew .- y)) < 1.0e-9
            y = ynew
            converged_inner = true
            break
        end
        y = 0.5 .* y .+ 0.5 .* ynew
    end

    converged_inner || return nothing
    lnraw = log.(xliq) .+ lnphi_l .-
            _lnphi(
                T,
                vapor_rho,
                Parameters(2, copy(y), p.m, p.sigma, p.epsilon, p.kij)
            )

    (
        residual = _logsumexp(lnraw),
        y = y,
        rho_l = rho_l,
        rho_v = vapor_rho
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _validate_temperature(T_K)
    p = _make_parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    p.n == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_mass(molar_mass_g_mol, p.n)
    p.x[1] > 0.0 && p.x[2] > 0.0 ||
        throw(ArgumentError("bubble-point liquid composition must be interior"))

    pressures = exp.(range(log(1.0e-3), log(1.0e10), length=90))
    valid = Vector{Tuple{Float64, Float64}}()

    for P in pressures
        result = try
            _bubble_at_pressure(T, P, p.x, p)
        catch
            nothing
        end
        result === nothing || push!(valid, (P, result.residual))
    end

    isempty(valid) && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    bracket = nothing
    for i in 1:length(valid)-1
        p1, f1 = valid[i]
        p2, f2 = valid[i + 1]
        if (f1 <= 0.0 && f2 >= 0.0) || (f1 >= 0.0 && f2 <= 0.0)
            bracket = (p1, p2, f1, f2)
            break
        end
    end

    bracket === nothing && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    lo, hi, flo, fhi = bracket
    for _ in 1:80
        mid = sqrt(lo * hi)
        result = try
            _bubble_at_pressure(T, mid, p.x, p)
        catch
            nothing
        end
        result === nothing && break
        fm = result.residual

        if abs(fm) < 1.0e-8
            lo = mid
            hi = mid
            break
        end

        if (flo <= 0.0 && fm >= 0.0) || (flo >= 0.0 && fm <= 0.0)
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end

        abs(log(hi / lo)) < 1.0e-9 && break
    end

    Pfinal = sqrt(lo * hi)
    final = try
        _bubble_at_pressure(T, Pfinal, p.x, p)
    catch
        nothing
    end

    final === nothing && return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    (
        P_Pa = Pfinal,
        y_vapor = final.y ./ sum(final.y),
        rho_liquid_mol_m3 = final.rho_l,
        rho_vapor_mol_m3 = final.rho_v,
        converged = abs(final.residual) < 1.0e-6
    )
end

end