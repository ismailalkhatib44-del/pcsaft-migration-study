module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

const A0 = (
     0.91056314451539,
     0.63612814494991,
     2.68613478913903,
   -26.5473624914884,
    97.7592087835073,
  -159.591540865600,
    91.2977740839123
)
const A1 = (
    -0.30840169182720,
     0.18605311591713,
    -2.50300472586548,
    21.4197936296668,
   -65.2558853303492,
    83.3186804808856,
   -33.7469229297323
)
const A2 = (
    -0.09061483509767,
     0.45278428063920,
     0.59627007280101,
    -1.72418291311787,
    -4.13021125311661,
    13.7766318697211,
    -8.67284703679646
)
const B0 = (
     0.72409469413165,
     2.23827918609380,
    -4.00258494846342,
   -21.0035768148465,
    26.8556413626615,
   206.551338406619,
  -355.602356122080
)
const B1 = (
    -0.57554980753450,
     0.69950955214436,
     3.89256733995307,
   -17.2154716477721,
   192.672264465250,
  -161.826461648765,
  -165.207693455561
)
const B2 = (
     0.09768831158356,
    -0.25575749816100,
    -9.15585615297321,
    20.6420759743972,
   -38.8044300515628,
    93.6267740768456,
   -29.6669055851473
)

function _normalized(v, name::AbstractString)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    all(z -> z >= 0.0, a) || throw(ArgumentError("$name contains a negative value"))
    s = sum(a)
    s > 0.0 || throw(ArgumentError("$name must have a positive sum"))
    a ./= s
    return a
end

function _parameters(T, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xn = _normalized(x, "composition")
    n = length(xn)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))

    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    length(mv) == n || throw(DimensionMismatch("m has the wrong length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))
    all(isfinite, mv) && all(z -> z > 0.0, mv) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(isfinite, sv) && all(z -> z > 0.0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(isfinite, ev) && all(z -> z > 0.0, ev) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    K = [Float64(kij[i, j]) for i in 1:n, j in 1:n]
    all(isfinite, K) || throw(ArgumentError("kij contains a non-finite value"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return T, xn, mv, sv, ev, K
end

function _molar_masses(molar_mass_g_mol, n)
    M = Float64.(collect(molar_mass_g_mol))
    length(M) == n ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(isfinite, M) && all(z -> z > 0.0, M) ||
        throw(ArgumentError("all molar masses must be finite and positive"))
    return M
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    isfinite(rho_mol) && rho_mol > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    n = length(x)
    d = _diameters(T, sigma, epsilon)
    rhoN = rho_mol * N_A / ANGSTROM3_PER_M3

    zeta0 = (pi / 6.0) * rhoN * sum(x .* m)
    zeta1 = (pi / 6.0) * rhoN * sum(x .* m .* d)
    zeta2 = (pi / 6.0) * rhoN * sum(x .* m .* d.^2)
    eta   = (pi / 6.0) * rhoN * sum(x .* m .* d.^3)

    0.0 < eta < ETA_MAX ||
        throw(ArgumentError("density gives a packing fraction outside (0, $ETA_MAX)"))

    om = 1.0 - eta
    mbar = sum(x .* m)

    sigmaij = Matrix{Float64}(undef, n, n)
    epsilonij = Matrix{Float64}(undef, n, n)
    dij = Matrix{Float64}(undef, n, n)
    gij = Matrix{Float64}(undef, n, n)
    dg_deta = Matrix{Float64}(undef, n, n)

    order1 = 0.0
    order2 = 0.0
    zeta2_over_eta = zeta2 / eta

    for i in 1:n, j in 1:n
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        dij[i, j] = d[i] * d[j] / (d[i] + d[j])

        q = dij[i, j] * zeta2_over_eta
        gij[i, j] = 1.0 / om +
                    3.0 * q * eta / om^2 +
                    2.0 * q^2 * eta^2 / om^3
        dg_deta[i, j] = 1.0 / om^2 +
                        3.0 * q * (1.0 + eta) / om^3 +
                        2.0 * q^2 * eta * (2.0 + eta) / om^4

        w = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        reduced_epsilon = epsilonij[i, j] / T
        order1 += w * reduced_epsilon
        order2 += w * reduced_epsilon^2
    end

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (eta * om^2) +
        (zeta2^3 / eta^2 - zeta0) * log1p(-eta)
    ) / zeta0

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1.0) * log(gij[i, i])
    end

    acoef = Vector{Float64}(undef, 7)
    bcoef = Vector{Float64}(undef, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    for k in 1:7
        acoef[k] = A0[k] + f1 * A1[k] + f2 * A2[k]
        bcoef[k] = B0[k] + f1 * B1[k] + f2 * B2[k]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for p in 0:6
        ep = eta^p
        I1 += acoef[p + 1] * ep
        I2 += bcoef[p + 1] * ep
        detaI1 += (p + 1.0) * acoef[p + 1] * ep
        detaI2 += (p + 1.0) * bcoef[p + 1] * ep
    end

    cden = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((om * (2.0 - eta))^2)
    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((om * (2.0 - eta))^3)
    )

    adisp = -2.0 * pi * rhoN * I1 * order1 -
             pi * rhoN * mbar * C1 * I2 * order2
    ares = ahc + adisp

    Zhs = mbar * (
        eta / om +
        3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
        zeta2^3 * (3.0 - eta) / (zeta0 * om^3)
    )

    Zhc = 0.0
    for i in 1:n
        Zhc += x[i] * (1.0 - m[i]) * eta *
               dg_deta[i, i] / gij[i, i]
    end

    Zdisp = -2.0 * pi * rhoN * detaI1 * order1 -
             pi * rhoN * order2 * mbar *
             (C2 * I2 * eta + C1 * detaI2)
    Z = 1.0 + Zhs + Zhc + Zdisp

    return (
        ares = ares,
        Z = Z,
        eta = eta,
        rho_number_A3 = rhoN,
        diameters_A = d
    )
end

function _eta_density_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * (N_A / ANGSTROM3_PER_M3) *
           sum(x .* m .* d.^3)
end

function _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return c.Z * rho * R * T, c
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    factor = _eta_density_factor(T, x, m, sigma, epsilon)
    grid = Float64[]
    for q in range(-13.0, log10(0.02), length=120)
        push!(grid, 10.0^q)
    end
    for eta in range(0.0201, ETA_MAX - 1.0e-5, length=440)
        push!(grid, eta)
    end

    function residual(eta)
        rho = eta / factor
        pressure, c = _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
        return pressure - P
    end

    roots_eta = Float64[]
    previous_eta = grid[1]
    previous_f = residual(previous_eta)

    for k in 2:length(grid)
        current_eta = grid[k]
        current_f = residual(current_eta)

        if isfinite(previous_f) && isfinite(current_f) &&
           (previous_f == 0.0 || current_f == 0.0 ||
            signbit(previous_f) != signbit(current_f))
            lo = previous_eta
            hi = current_eta
            flo = previous_f
            fhi = current_f

            if flo == 0.0
                root = lo
            elseif fhi == 0.0
                root = hi
            else
                for iteration in 1:120
                    mid = 0.5 * (lo + hi)
                    fm = residual(mid)
                    if abs(fm) <= max(1.0e-6, 1.0e-11 * P) ||
                       hi - lo <= 2.0e-13 * max(1.0, mid)
                        lo = mid
                        hi = mid
                        break
                    elseif signbit(flo) == signbit(fm)
                        lo = mid
                        flo = fm
                    else
                        hi = mid
                        fhi = fm
                    end
                end
                root = 0.5 * (lo + hi)
            end

            duplicate = any(abs(root - q) <=
                            1.0e-8 * max(root, q, 1.0e-12)
                            for q in roots_eta)
            duplicate || push!(roots_eta, root)
        end
        previous_eta = current_eta
        previous_f = current_f
    end

    sort!(roots_eta)
    return roots_eta ./ factor
end

function _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN
    phase == :vapor && return first(roots)
    phase == :liquid && return last(roots)

    best_rho = roots[1]
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if c.Z > 0.0
            gres_RT = c.ares + (c.Z - 1.0) - log(c.Z)
            if gres_RT < best_g
                best_g = gres_RT
                best_rho = rho
            end
        end
    end
    return best_rho
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _core(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0.0 || return fill(NaN, length(x))

    n0 = copy(x)
    volume = 1.0 / rho

    function total_reduced_ares(nvec)
        nt = sum(nvec)
        xt = nvec ./ nt
        rhot = nt / volume
        return nt * _core(T, rhot, xt, m, sigma, epsilon, kij).ares
    end

    mu_res_RT = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        if n0[k] > 2.0e-6
            h = min(1.0e-6, 0.2 * n0[k])
            np = copy(n0)
            nm = copy(n0)
            np[k] += h
            nm[k] -= h
            mu_res_RT[k] =
                (total_reduced_ares(np) - total_reduced_ares(nm)) / (2.0 * h)
        else
            h = 1.0e-7
            np = copy(n0)
            np[k] += h
            mu_res_RT[k] =
                (total_reduced_ares(np) - total_reduced_ares(n0)) / h
        end
    end
    return mu_res_RT .- log(base.Z)
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-6, 1.0e-4 * T)
    h = min(h, 0.20 * T)
    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        Sres_TP_J_mol_K = NaN,
        phi = fill(NaN, n),
        lnphi = fill(NaN, n),
        converged = false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density. The
external units are K, mol/m^3, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xn, mv, sv, ev, K =
        _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    pressure, c = _pressure_at_density(T, rho, xn, mv, sv, ev, K)
    good = isfinite(pressure) && isfinite(c.Z) && c.Z > 0.0
    return (
        P_Pa = pressure,
        Z = c.Z,
        Ares_J_mol = c.ares * R * T,
        packing_fraction = c.eta,
        converged = good
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous PC-SAFT state. `phase` is `"stable"`, `"vapor"`, or
`"liquid"`. `Sres_J_mol_K` uses the residual-entropy convention at the
same temperature and molar density; `Sres_TP_J_mol_K` additionally
reports the pressure-reference conversion.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xn, mv, sv, ev, K =
        _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    M = _molar_masses(molar_mass_g_mol, length(xn))

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_symbol = Symbol(lowercase(String(phase)))
    phase_symbol in (:stable, :vapor, :liquid) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xn, mv, sv, ev, K)
    isempty(roots) && return _failed_state(length(xn))
    rho = _select_density(roots, phase_symbol, T, xn, mv, sv, ev, K)
    isfinite(rho) || return _failed_state(length(xn))

    c = _core(T, rho, xn, mv, sv, ev, K)
    lnphi = _lnphi(T, rho, xn, mv, sv, ev, K)
    da_dT = _temperature_derivative(T, rho, xn, mv, sv, ev, K)

    Ares = c.ares * R * T
    Hres = R * T * (-T * da_dT + c.Z - 1.0)
    Sres = -R * (c.ares + T * da_dT)
    Sres_TP = Sres + R * log(c.Z)
    mass_density = rho * sum(xn .* M) / 1000.0

    calculated_pressure = c.Z * rho * R * T
    good = c.Z > 0.0 &&
           all(isfinite, lnphi) &&
           abs(calculated_pressure - P) <= max(1.0e-3, 2.0e-8 * P)

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = mass_density,
        Z = c.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        Sres_TP_J_mol_K = Sres_TP,
        phi = exp.(lnphi),
        lnphi = lnphi,
        packing_fraction = c.eta,
        converged = good
    )
end

@inline function _logistic(q)
    if q >= 0.0
        z = exp(-q)
        return 1.0 / (1.0 + z)
    else
        z = exp(q)
        return z / (1.0 + z)
    end
end

@inline function _logsumexp(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _bubble_at_pressure(T, P, x, m, sigma, epsilon, kij, q0)
    liquid_roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(liquid_roots) && return nothing
    rhoL = last(liquid_roots)
    lnphiL = _lnphi(T, rhoL, x, m, sigma, epsilon, kij)
    all(isfinite, lnphiL) || return nothing

    function qres(q)
        y1 = _logistic(q)
        y = [y1, 1.0 - y1]
        vapor_roots = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(vapor_roots) && return nothing
        rhoV = first(vapor_roots)
        lnphiV = _lnphi(T, rhoV, y, m, sigma, epsilon, kij)
        all(isfinite, lnphiV) || return nothing
        target = log(x[1] / x[2]) +
                 (lnphiL[1] - lnphiV[1]) -
                 (lnphiL[2] - lnphiV[2])
        return q - target, rhoV, lnphiV, y
    end

    q = clamp(q0, -18.0, 18.0)
    solved = false
    result = nothing
    for iteration in 1:40
        result = qres(q)
        result === nothing && return nothing
        r = result[1]
        if abs(r) < 2.0e-8
            solved = true
            break
        end

        h = 1.0e-3
        rp = qres(clamp(q + h, -18.0, 18.0))
        rm = qres(clamp(q - h, -18.0, 18.0))
        if rp === nothing || rm === nothing
            q = clamp(q - 0.5 * clamp(r, -2.0, 2.0), -18.0, 18.0)
            continue
        end
        derivative = (rp[1] - rm[1]) / (2.0h)
        if !isfinite(derivative) || abs(derivative) < 1.0e-5
            q = clamp(q - 0.5 * clamp(r, -2.0, 2.0), -18.0, 18.0)
        else
            step = clamp(r / derivative, -3.0, 3.0)
            q = clamp(q - step, -18.0, 18.0)
        end
    end

    result = qres(q)
    result === nothing && return nothing
    abs(result[1]) < 2.0e-6 || return nothing

    rhoV = result[2]
    lnphiV = result[3]
    y = result[4]
    lnK1 = lnphiL[1] - lnphiV[1]
    lnK2 = lnphiL[2] - lnphiV[2]
    logS = _logsumexp(log(x[1]) + lnK1, log(x[2]) + lnK2)

    return (
        residual = logS,
        q = q,
        y = y,
        rhoL = rhoL,
        rhoV = rhoV,
        distinct = rhoL > 1.00001 * rhoV,
        composition_converged = solved || abs(result[1]) < 2.0e-6
    )
end

function _failed_bubble()
    return (
        P_Pa = NaN,
        y_vapor = [0.5, 0.5],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by enforcing equality of
component fugacities between the highest-density liquid root and the
lowest-density vapor root.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K =
        _parameters(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(z -> z > 0.0, x) ||
        throw(ArgumentError("both liquid mole fractions must be positive"))
    _molar_masses(molar_mass_g_mol, 2)

    qguess = log(x[1] / x[2]) + 2.0 * (ev[2] - ev[1]) / T
    previous = nothing
    bracket = nothing

    for logP in range(log(10.0), log(2.0e9), length=100)
        P = exp(logP)
        current = _bubble_at_pressure(T, P, x, mv, sv, ev, K, qguess)
        if current !== nothing && current.distinct
            qguess = current.q
            if abs(current.residual) < 1.0e-8
                bracket = (P, current, P, current)
                break
            end
            if previous !== nothing &&
               signbit(previous[2].residual) != signbit(current.residual)
                bracket = (previous[1], previous[2], P, current)
                break
            end
            previous = (P, current)
        end
    end

    bracket === nothing && return _failed_bubble()
    Plo, rlo, Phi, rhi = bracket

    if Plo == Phi
        finalP = Plo
        final = rlo
    else
        finalP = sqrt(Plo * Phi)
        final = nothing
        for iteration in 1:70
            finalP = sqrt(Plo * Phi)
            qmid = 0.5 * (rlo.q + rhi.q)
            mid = _bubble_at_pressure(T, finalP, x, mv, sv, ev, K, qmid)
            mid === nothing && return _failed_bubble()
            final = mid

            if abs(mid.residual) < 2.0e-9 ||
               log(Phi / Plo) < 2.0e-10
                break
            elseif signbit(rlo.residual) == signbit(mid.residual)
                Plo = finalP
                rlo = mid
            else
                Phi = finalP
                rhi = mid
            end
        end
    end

    final === nothing && return _failed_bubble()
    y = final.y ./ sum(final.y)
    good = final.distinct &&
           final.composition_converged &&
           abs(final.residual) < 2.0e-6 &&
           isfinite(final.rhoL) && isfinite(final.rhoV)

    return (
        P_Pa = finalP,
        y_vapor = y,
        rho_liquid_mol_m3 = final.rhoL,
        rho_vapor_mol_m3 = final.rhoV,
        converged = good
    )
end

end