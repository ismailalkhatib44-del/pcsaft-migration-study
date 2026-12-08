module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PI = π

const ACOEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991,  0.18605311591713,  0.45278428063920),
    (2.68613478913903, -2.50300472586548,  0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BCOEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.23827918609380,  0.69950955214436, -0.25575749820142),
    (-4.00258494846342,  3.89256733895307, -9.15585615397321),
    (-21.0035768148465, -17.2154716477721, 20.6420759735972),
    (26.8556413634780, 192.672264465249, -38.8044300520628),
    (206.551338406619, -161.826461649561, 93.6267740771466),
    (-355.602356122080, -165.207693461561, -29.6669055851472)
)

function _arrays(m, sigma, epsilon, kij)
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    kk = Float64.(kij)
    n = length(mm)

    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    size(kk) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, mm) && all(mm .> 0) ||
        throw(ArgumentError("m must be positive and finite"))
    all(isfinite, ss) && all(ss .> 0) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, ee) && all(ee .> 0) ||
        throw(ArgumentError("epsilon_K must be positive and finite"))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))

    for i in 1:n
        abs(kk[i, i]) < 1e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(kk[i, j] - kk[j, i]) < 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return mm, ss, ee, kk
end

function _composition(x, n)
    xx = Float64.(collect(x))
    length(xx) == n || throw(ArgumentError("composition has the wrong length"))
    all(isfinite, xx) && all(xx .>= 0) ||
        throw(ArgumentError("composition must be finite and nonnegative"))
    abs(sum(xx) - 1.0) <= 1e-8 ||
        throw(ArgumentError("composition must be sum-normalized"))
    sum(xx) > 0 || throw(ArgumentError("composition must contain a positive amount"))
    return xx
end

function _validate_temperature(T)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive"))
end

function _validate_pressure(P)
    isfinite(P) && P > 0 || throw(ArgumentError("pressure must be positive"))
end

_diameters(T, sigma, epsilon) =
    sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))

function _coefficients(mbar)
    aa = zeros(7)
    bb = zeros(7)
    c1 = 1.0 - 1.0 / mbar
    c2 = c1 * (1.0 - 2.0 / mbar)

    for q in 1:7
        aa[q] = ACOEFF[q][1] + c1 * ACOEFF[q][2] + c2 * ACOEFF[q][3]
        bb[q] = BCOEFF[q][1] + c1 * BCOEFF[q][2] + c2 * BCOEFF[q][3]
    end

    return aa, bb
end

function _c1_c2_c3(eta, mbar)
    z = 1.0 - eta
    q = z * (2.0 - eta)

    f1 = (8.0 * eta - 2.0 * eta^2) / z^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / q^2

    c1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / z^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / q^3
    )

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / z^6 +
        (1.0 - mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) / q^4
    )

    return c1, c2, c3
end

function _model(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    rhoa = rho_mol_m3 * NA * 1e-30
    mbar = dot(x, m)

    zeta0 = PI / 6.0 * rhoa * mbar
    zeta1 = PI / 6.0 * rhoa * dot(x, m .* d)
    zeta2 = PI / 6.0 * rhoa * dot(x, m .* d.^2)
    zeta3 = PI / 6.0 * rhoa * dot(x, m .* d.^3)
    eta = zeta3

    n = length(x)
    dij = zeros(n, n)
    sij = zeros(n, n)
    eij = zeros(n, n)

    for i in 1:n, j in 1:n
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])
        sij[i, j] = 0.5 * (sigma[i] + sigma[j])
        eij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
    end

    z = 1.0 - eta
    gij = zeros(n, n)

    for i in 1:n, j in 1:n
        gij[i, j] = 1.0 / z +
            3.0 * dij[i, j] * zeta2 / z^2 +
            2.0 * (dij[i, j] * zeta2)^2 / z^3
    end

    ahs = (
        3.0 * zeta1 * zeta2 / z +
        zeta2^3 / (zeta3 * z^2) +
        (zeta2^3 / zeta3^2 - zeta0) * log(z)
    ) / zeta0

    achain = 0.0
    for i in 1:n
        achain += x[i] * (1.0 - m[i]) * log(gij[i, i])
    end

    aa, bb = _coefficients(mbar)
    I1 = sum(aa[q] * eta^(q - 1) for q in 1:7)
    I2 = sum(bb[q] * eta^(q - 1) for q in 1:7)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        v = x[i] * x[j] * m[i] * m[j] * sij[i, j]^3
        order1 += v * eij[i, j] / T
        order2 += v * (eij[i, j] / T)^2
    end

    c1, c2, c3 = _c1_c2_c3(eta, mbar)

    adisp = -2.0 * PI * rhoa * I1 * order1 -
            PI * rhoa * mbar * c1 * I2 * order2

    ares = ahs + achain + adisp

    zhs = mbar * (
        eta / z +
        3.0 * zeta1 * zeta2 / (zeta0 * z^2) +
        zeta2^3 / zeta0 * (3.0 - eta) / z^3
    )

    zhc = 0.0
    for i in 1:n
        dg = 1.0 / z^2 +
            3.0 * dij[i, i] * zeta2 * (1.0 + eta) / (eta * z^3) +
            (dij[i, i] * zeta2 / z^2)^2 * (4.0 + 2.0 * eta) / eta
        zhc += x[i] * (1.0 - m[i]) * eta / gij[i, i] * dg
    end

    edI1 = sum(aa[q] * q * eta^(q - 1) for q in 1:7)
    edI2 = sum(bb[q] * q * eta^(q - 1) for q in 1:7)

    zdsp = -2.0 * PI * rhoa * edI1 * order1 -
           PI * rhoa * mbar * order2 * (c2 * I2 * eta + c1 * edI2)

    return (
        a=ares,
        Z=1.0 + zhs + zhc + zdsp,
        eta=eta,
        rhoa=rhoa,
        d=d,
        gij=gij
    )
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    zeta3t = PI / 6.0 * dot(x, m .* d.^3)
    rhoa = eta / zeta3t
    rho = rhoa * 1e30 / NA
    st = _model(T, rho, x, m, sigma, epsilon, kij)
    return st.Z * rho * R * T
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = vcat(
        10.0 .^ collect(range(-14.0, -4.0, length=140)),
        collect(range(1e-4, 0.74045, length=1000))
    )

    vals = zeros(length(grid))
    for q in eachindex(grid)
        vals[q] = _pressure_at_eta(T, grid[q], x, m, sigma, epsilon, kij) - P
    end

    roots = Float64[]

    for q in 1:length(grid)-1
        lo = grid[q]
        hi = grid[q + 1]
        flo = vals[q]
        fhi = vals[q + 1]

        if !isfinite(flo) || !isfinite(fhi)
            continue
        elseif flo == 0.0
            push!(roots, lo)
        elseif flo * fhi < 0.0
            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - P

                if !isfinite(fm)
                    hi = mid
                    fhi = fm
                elseif flo * fm <= 0.0
                    hi = mid
                    fhi = fm
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, 0.5 * (lo + hi))
        end
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) || abs(root - unique_roots[end]) >= 1e-7
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

_ares_only(T, rho, x, m, sigma, epsilon, kij) =
    _model(T, rho, x, m, sigma, epsilon, kij).a

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    deriv = zeros(n)

    for k in 1:n
        h = 1e-4 * max(1.0, abs(x[k]))

        if x[k] >= 2.0 * h
            xp2 = copy(x)
            xp1 = copy(x)
            xm1 = copy(x)
            xm2 = copy(x)

            xp2[k] += 2.0 * h
            xp1[k] += h
            xm1[k] -= h
            xm2[k] -= 2.0 * h

            deriv[k] = (
                _ares_only(T, rho, xp2, m, sigma, epsilon, kij) -
                8.0 * _ares_only(T, rho, xp1, m, sigma, epsilon, kij) +
                8.0 * _ares_only(T, rho, xm1, m, sigma, epsilon, kij) -
                _ares_only(T, rho, xm2, m, sigma, epsilon, kij)
            ) / (12.0 * h)
        else
            xp1 = copy(x)
            xp2 = copy(x)
            xp1[k] += h
            xp2[k] += 2.0 * h

            f0 = _ares_only(T, rho, x, m, sigma, epsilon, kij)
            f1 = _ares_only(T, rho, xp1, m, sigma, epsilon, kij)
            f2 = _ares_only(T, rho, xp2, m, sigma, epsilon, kij)

            deriv[k] = (-3.0 * f0 + 4.0 * f1 - f2) / (2.0 * h)
        end
    end

    correction = dot(x, deriv)
    lnph = zeros(n)

    for k in 1:n
        mu = base.a + base.Z - 1.0 + deriv[k] - correction
        lnph[k] = mu - log(base.Z)
    end

    return lnph
end

function _failed_state(n, phase)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
        phase=phase
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    _validate_temperature(T_K)
    _validate_pressure(P_Pa)

    mm, ss, ee, kk = _arrays(m, sigma_A, epsilon_K, kij)
    n = length(mm)

    molar = Float64.(collect(molar_mass_g_mol))
    length(molar) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, molar) && all(molar .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    xx = _composition(x, n)
    ph = phase isa AbstractString ? String(phase) : string(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T_K, P_Pa, xx, mm, ss, ee, kk)
    isempty(roots) && return _failed_state(n, ph)

    selected = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        best = first(roots)
        bestg = Inf

        d0 = _diameters(T_K, ss, ee)
        scale = PI / 6.0 * dot(xx, mm .* d0.^3)

        for eta in roots
            rho0 = eta / scale * 1e30 / NA
            st = _model(T_K, rho0, xx, mm, ss, ee, kk)

            if isfinite(st.Z) && st.Z > 0.0
                gres = st.a + st.Z - 1.0 - log(st.Z)
                if gres < bestg
                    bestg = gres
                    best = eta
                end
            end
        end

        best
    end

    d = _diameters(T_K, ss, ee)
    scale = PI / 6.0 * dot(xx, mm .* d.^3)
    rho = selected / scale * 1e30 / NA
    base = _model(T_K, rho, xx, mm, ss, ee, kk)

    isfinite(base.Z) && base.Z > 0.0 ||
        return _failed_state(n, ph)

    lnph = _lnphi(T_K, rho, xx, mm, ss, ee, kk, base)

    ht = max(1e-3, 1e-4 * T_K)
    ap2 = _ares_only(T_K + 2.0 * ht, rho, xx, mm, ss, ee, kk)
    ap1 = _ares_only(T_K + ht, rho, xx, mm, ss, ee, kk)
    am1 = _ares_only(T_K - ht, rho, xx, mm, ss, ee, kk)
    am2 = _ares_only(T_K - 2.0 * ht, rho, xx, mm, ss, ee, kk)

    dadt = (ap2 - 8.0 * ap1 + 8.0 * am1 - am2) / (12.0 * ht)

    hres = R * T_K * (-T_K * dadt + base.Z - 1.0)
    sres = R * (-T_K * dadt - base.a + log(base.Z))
    ares = R * T_K * base.a
    mass_density = rho * dot(xx, molar) / 1000.0

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=base.Z,
        Ares_J_mol=ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnph,
        phi=exp.(lnph),
        converged=true,
        phase=ph
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    _validate_temperature(T_K)

    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    mm, ss, ee, kk = _arrays(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(mm))
    base = _model(T_K, rho_mol_m3, xx, mm, ss, ee, kk)

    valid = isfinite(base.eta) &&
            base.eta > 0.0 &&
            base.eta < 0.7405 &&
            isfinite(base.Z) &&
            base.Z > 0.0

    valid || return (
        P_Pa=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        converged=false
    )

    return (
        P_Pa=base.Z * rho_mol_m3 * R * T_K,
        Z=base.Z,
        Ares_J_mol=R * T_K * base.a,
        converged=true
    )
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, molar, kij)
    liquid = evaluate_state(T, P, x, m, sigma, epsilon, molar, kij, "liquid")

    liquid.converged ||
        return (
            residual=NaN,
            y=fill(NaN, length(x)),
            liquid=liquid,
            vapor=_failed_state(length(x), "vapor")
        )

    y = copy(x)
    vapor = _failed_state(length(x), "vapor")
    residual = NaN

    for _ in 1:120
        vapor = evaluate_state(T, P, y, m, sigma, epsilon, molar, kij, "vapor")
        vapor.converged || break

        lk = log.(x) .+ liquid.lnphi .- vapor.lnphi
        all(isfinite, lk) || break
        maximum(abs.(lk)) < 700.0 || break

        K = exp.(lk)
        sy = sum(K)
        sy > 0.0 && isfinite(sy) || break

        residual = sy - 1.0
        yn = K ./ sy

        if maximum(abs.(yn .- y)) < 1e-9
            y = yn
            break
        end

        y = 0.5 .* y .+ 0.5 .* yn
    end

    return (residual=residual, y=y, liquid=liquid, vapor=vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    _validate_temperature(T_K)

    mm, ss, ee, kk = _arrays(m, sigma_A, epsilon_K, kij)
    n = length(mm)
    n == 2 || throw(ArgumentError("bubble_point requires a binary system"))

    molar = Float64.(collect(molar_mass_g_mol))
    length(molar) == n ||
        throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(isfinite, molar) && all(molar .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))

    xx = _composition(x_liquid, n)
    all(xx .> 0) ||
        throw(ArgumentError("bubble_point requires positive liquid composition"))

    pressures = 10.0 .^ collect(range(-2.0, 10.0, length=140))
    previous = nothing
    bracket = nothing

    for pressure in pressures
        trial = _bubble_at_pressure(T_K, pressure, xx, mm, ss, ee, molar, kk)

        if isfinite(trial.residual)
            if previous !== nothing &&
               previous.residual * trial.residual <= 0.0
                bracket = (
                    previous.pressure, pressure,
                    previous.residual, trial.residual
                )
                break
            end

            previous = (
                pressure=pressure,
                residual=trial.residual,
                result=trial
            )
        end
    end

    bracket === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    lo, hi, flo, fhi = bracket
    best = nothing

    for _ in 1:90
        mid = sqrt(lo * hi)
        trial = _bubble_at_pressure(T_K, mid, xx, mm, ss, ee, molar, kk)
        isfinite(trial.residual) || break

        best = (pressure=mid, result=trial)
        abs(trial.residual) < 1e-8 && break

        if flo * trial.residual <= 0.0
            hi = mid
            fhi = trial.residual
        else
            lo = mid
            flo = trial.residual
        end
    end

    best === nothing && return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )

    result = best.result
    ok = isfinite(result.residual) &&
         abs(result.residual) < 1e-5 &&
         result.liquid.converged &&
         result.vapor.converged

    return (
        P_Pa=best.pressure,
        y_vapor=result.y,
        rho_liquid_mol_m3=result.liquid.rho_mol_m3,
        rho_vapor_mol_m3=result.vapor.rho_mol_m3,
        converged=ok
    )
end

end