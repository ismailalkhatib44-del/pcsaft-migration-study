module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891,
   -26.547362491, 97.759208784, -159.59154087, 91.297774084
)
const A1 = (
   -0.3084016918, 0.1860531159, -2.5030047259,
    21.419793629, -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
   -0.0906148351, 0.4527842806, 0.5962700728,
   -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485,
   -21.003576815, 26.855641363, 206.55133841, -355.60235612
)
const B1 = (
   -0.5755498075, 0.6995095521, 3.8925673390,
   -17.215471648, 192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530,
    20.642075974, -38.804430052, 93.626774077, -29.666905585
)

_allfinite(v) = all(isfinite, v)

function _composition(x)
    xv = Float64.(collect(x))
    isempty(xv) && throw(ArgumentError("composition must not be empty"))
    _allfinite(xv) || throw(ArgumentError("composition contains non-finite values"))
    any(z -> z < 0.0, xv) && throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx
    return xv
end

function _positive_vector(name, values, n)
    v = Float64.(collect(values))
    length(v) == n || throw(DimensionMismatch("$name must have length $n"))
    _allfinite(v) || throw(ArgumentError("$name contains non-finite values"))
    all(z -> z > 0.0, v) || throw(ArgumentError("$name entries must be positive"))
    return v
end

function _interaction_matrix(kij, n)
    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(DimensionMismatch("kij must be an $n by $n matrix"))
    _allfinite(K) || throw(ArgumentError("kij contains non-finite values"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag_elements(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    for i in 1:n, j in 1:n
        1.0 - K[i, j] > 0.0 ||
            throw(ArgumentError("each unlike-pair factor 1-kij must be positive"))
    end
    return K
end

diag_elements(A) = [A[i, i] for i in 1:min(size(A)...)]

function _prepare(T, x, m, sigma, epsilon, kij)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 || throw(ArgumentError("temperature must be positive and finite"))
    xv = _composition(x)
    n = length(xv)
    mv = _positive_vector("m", m, n)
    sv = _positive_vector("sigma_A", sigma, n)
    ev = _positive_vector("epsilon_K", epsilon, n)
    K = _interaction_matrix(kij, n)
    return Tf, xv, mv, sv, ev, K
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denominator = sum(x .* m .* d.^3)
    rho_number_A3 = 6.0 * eta / (pi * denominator)
    return rho_number_A3 * 1.0e30 / N_A
end

function _eta_from_rho(rho_mol_m3, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    rho_number_A3 = rho_mol_m3 * N_A * 1.0e-30
    return (pi / 6.0) * rho_number_A3 * sum(x .* m .* d.^3)
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for q in 1:7
        a[q] = A0[q] + f1 * A1[q] + f2 * A2[q]
        b[q] = B0[q] + f1 * B1[q] + f2 * B2[q]
    end
    return a, b
end

function _polynomials(eta, mbar)
    a, b = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    power = 1.0
    for j in 0:6
        I1 += a[j + 1] * power
        I2 += b[j + 1] * power
        d_eta_I1 += (j + 1) * a[j + 1] * power
        d_eta_I2 += (j + 1) * b[j + 1] * power
        power *= eta
    end
    return I1, I2, d_eta_I1, d_eta_I2
end

function _mixing_sums(T, x, m, sigma, epsilon, kij)
    s1 = 0.0
    s2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        s1 += weight * epsilonij_T
        s2 += weight * epsilonij_T^2
    end
    return s1, s2
end

function _zero_eos()
    return (
        P=0.0, Z=1.0, ares=0.0, eta=0.0,
        ahc=0.0, adisp=0.0, Zhc=0.0, Zdisp=0.0
    )
end

function _eos_core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 >= 0.0 || throw(ArgumentError("molar density must be nonnegative"))
    isfinite(rho_mol_m3) || throw(ArgumentError("molar density must be finite"))
    rho_mol_m3 == 0.0 && return _zero_eos()

    d = _diameters(T, sigma, epsilon)
    rho = rho_mol_m3 * N_A * 1.0e-30

    zeta = zeros(Float64, 4)
    for q in 0:3
        zeta[q + 1] = (pi / 6.0) * rho * sum(x .* m .* d.^q)
    end
    z0, z1, z2, z3 = zeta
    eta = z3

    if !(0.0 < eta < 1.0)
        return (
            P=NaN, Z=NaN, ares=NaN, eta=eta,
            ahc=NaN, adisp=NaN, Zhc=NaN, Zdisp=NaN
        )
    end

    om = 1.0 - z3
    logom = log1p(-z3)
    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * logom
    ) / z0

    ncomp = length(x)
    gdiag = Vector{Float64}(undef, ncomp)
    rhodgdiag = Vector{Float64}(undef, ncomp)
    for i in 1:ncomp
        q = 0.5 * d[i]
        gdiag[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                   q^2 * 2.0 * z2^2 / om^3
        rhodgdiag[i] = z3 / om^2 +
            q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
            q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    mbar = sum(x .* m)
    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    I1, I2, d_eta_I1, d_eta_I2 = _polynomials(eta, mbar)
    cden = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = inv(cden)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    mix1, mix2 = _mixing_sums(T, x, m, sigma, epsilon, kij)
    adisp = -2.0 * pi * rho * I1 * mix1 -
             pi * rho * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - z3) / (z0 * om^3)

    Zhc = mbar * Zhs
    for i in 1:ncomp
        Zhc -= x[i] * (m[i] - 1.0) * rhodgdiag[i] / gdiag[i]
    end

    Zdisp = -2.0 * pi * rho * d_eta_I1 * mix1 -
        pi * rho * mbar * (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    Z = 1.0 + Zhc + Zdisp
    P = Z * R * T * rho_mol_m3
    return (
        P=P, Z=Z, ares=ares, eta=eta,
        ahc=ahc, adisp=adisp, Zhc=Zhc, Zdisp=Zdisp
    )
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-5 * T)
    h = min(h, 0.2 * T)
    ap = _eos_core(T + h, rho, x, m, sigma, epsilon, kij).ares
    am = _eos_core(T - h, rho, x, m, sigma, epsilon, kij).ares
    return (ap - am) / (2.0 * h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _eos_core(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0.0 || return fill(NaN, length(x))
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    V = 1.0 / rho
    for k in 1:ncomp
        h = 1.0e-6
        if x[k] > 2.0 * h
            np = copy(x)
            nm = copy(x)
            np[k] += h
            nm[k] -= h
            Np = 1.0 + h
            Nm = 1.0 - h
            xp = np ./ Np
            xm = nm ./ Nm
            rhop = Np / V
            rhom = Nm / V
            Fp = Np * _eos_core(T, rhop, xp, m, sigma, epsilon, kij).ares
            Fm = Nm * _eos_core(T, rhom, xm, m, sigma, epsilon, kij).ares
            mures = (Fp - Fm) / (2.0 * h)
        else
            np = copy(x)
            np[k] += h
            Np = 1.0 + h
            xp = np ./ Np
            rhop = Np / V
            Fp = Np * _eos_core(T, rhop, xp, m, sigma, epsilon, kij).ares
            mures = (Fp - base.ares) / h
        end
        result[k] = mures - log(base.Z)
    end
    return result
end

function _eta_grid()
    values = Float64[0.0]
    append!(values, exp.(range(log(1.0e-12), log(1.0e-2), length=130)))
    append!(values, range(1.0e-2, ETA_MAX, length=420))
    sort!(values)
    unique!(values)
    return values
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    roots = Float64[]
    etas = _eta_grid()

    previous_eta = etas[1]
    previous_f = -target_P

    for q in 2:length(etas)
        eta = etas[q]
        rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
        f = _eos_core(T, rho, x, m, sigma, epsilon, kij).P - target_P

        if isfinite(f) && isfinite(previous_f) &&
           (f == 0.0 || signbit(f) != signbit(previous_f))
            lo = previous_eta
            hi = eta
            flo = previous_f
            mid = 0.5 * (lo + hi)

            for iteration in 1:100
                mid = 0.5 * (lo + hi)
                rhomid = _rho_from_eta(mid, T, x, m, sigma, epsilon)
                fmid = _eos_core(T, rhomid, x, m, sigma, epsilon, kij).P - target_P
                if !isfinite(fmid)
                    hi = mid
                    continue
                end
                if abs(fmid) <= max(1.0e-5, 1.0e-11 * target_P) ||
                   hi - lo <= 1.0e-13
                    break
                end
                if signbit(fmid) == signbit(flo)
                    lo = mid
                    flo = fmid
                else
                    hi = mid
                end
            end

            root = _rho_from_eta(mid, T, x, m, sigma, epsilon)
            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-7 * max(root, roots[end], 1.0)
                push!(roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
    end
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = first(roots)
        bestg = Inf
        for rho in roots
            eos = _eos_core(T, rho, x, m, sigma, epsilon, kij)
            if eos.Z > 0.0
                gres_RT = eos.ares + eos.Z - 1.0 - log(eos.Z)
                if gres_RT < bestg
                    bestg = gres_RT
                    best = rho
                end
            end
        end
        return best
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
        Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n), phi=fill(NaN, n),
        mass_density_kg_m3=NaN, converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
All external units are SI except `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be nonnegative and finite"))
    eos = _eos_core(T, rho, xv, mv, sv, ev, K)
    good = isfinite(eos.P) && isfinite(eos.Z) && isfinite(eos.ares) &&
           eos.eta <= ETA_MAX && eos.Z > 0.0
    return (
        P_Pa=eos.P,
        Z=eos.Z,
        Ares_J_mol=R * T * eos.ares,
        converged=good
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 || throw(ArgumentError("P_Pa must be positive and finite"))
    mm = _positive_vector("molar_mass_g_mol", molar_mass_g_mol, length(xv))
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = _select_density(T, P, xv, mv, sv, ev, K, phase_name)
    rho === nothing && return _failed_state(length(xv))

    eos = _eos_core(T, rho, xv, mv, sv, ev, K)
    da_dT = _temperature_derivative(T, rho, xv, mv, sv, ev, K)
    Ares = R * T * eos.ares
    Hres = R * T * (-T * da_dT + eos.Z - 1.0)
    Sres = R * (-T * da_dT - eos.ares + log(eos.Z))
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mass_density = rho * sum(xv .* mm) / 1000.0
    good = isfinite(eos.Z) && eos.Z > 0.0 && isfinite(Ares) &&
           isfinite(Hres) && isfinite(Sres) && _allfinite(lnphi)

    return (
        rho_mol_m3=rho,
        Z=eos.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        mass_density_kg_m3=mass_density,
        converged=good
    )
end

function _phase_data(T, P, composition, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, composition, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    eos = _eos_core(T, rho, composition, m, sigma, epsilon, kij)
    eos.Z > 0.0 || return nothing
    lnphi = _lnphi(T, rho, composition, m, sigma, epsilon, kij)
    _allfinite(lnphi) || return nothing
    return (rho=rho, lnphi=lnphi)
end

function _bubble_at_pressure(T, P, x, ystart, m, sigma, epsilon, kij)
    liquid = _phase_data(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = copy(ystart)
    y ./= sum(y)
    S = NaN

    for iteration in 1:80
        vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        liquid.rho > 1.0001 * vapor.rho || return nothing

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
        unnormalized = x .* exp.(logK)
        S = sum(unnormalized)
        isfinite(S) && S > 0.0 || return nothing
        ynew = unnormalized ./ S

        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
            vapor === nothing && return nothing
            liquid.rho > 1.0001 * vapor.rho || return nothing
            logK = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
            unnormalized = x .* exp.(logK)
            S = sum(unnormalized)
            return (
                residual=log(S), y=unnormalized ./ S,
                rhoL=liquid.rho, rhoV=vapor.rho
            )
        end
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end
    return nothing
end

function _initial_vapor(x, epsilon, T)
    weights = x .* exp.(-epsilon ./ T)
    s = sum(weights)
    return s > 0.0 ? weights ./ s : copy(x)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities in the liquid and vapor phases.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K = _prepare(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij
    )
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    _positive_vector("molar_mass_g_mol", molar_mass_g_mol, 2)

    y0 = _initial_vapor(x, ev, T)
    seeds = (1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8)

    for seed in seeds
        P = seed
        y = copy(y0)
        for iteration in 1:60
            data = _bubble_at_pressure(T, P, x, y, mv, sv, ev, K)
            data === nothing && break
            if abs(data.residual) < 2.0e-8 &&
               maximum(abs.(data.y .- y)) < 2.0e-7
                return (
                    P_Pa=P,
                    y_vapor=data.y ./ sum(data.y),
                    rho_liquid_mol_m3=data.rhoL,
                    rho_vapor_mol_m3=data.rhoV,
                    converged=true
                )
            end
            y .= 0.4 .* y .+ 0.6 .* data.y
            y ./= sum(y)
            P *= exp(clamp(0.7 * data.residual, -1.2, 1.2))
            if !(1.0 <= P <= 1.0e10) || !isfinite(P)
                break
            end
        end
    end

    pressures = exp.(range(log(1.0), log(1.0e10), length=64))
    previous = nothing
    bracket = nothing
    yscan = copy(y0)

    for P in pressures
        data = _bubble_at_pressure(T, P, x, yscan, mv, sv, ev, K)
        if data !== nothing
            yscan = data.y
            if previous !== nothing &&
               signbit(data.residual) != signbit(previous.data.residual)
                bracket = (previous.P, P, previous.data, data)
                break
            end
            previous = (P=P, data=data)
        end
    end

    if bracket !== nothing
        lo, hi, dlo, dhi = bracket
        result = nothing
        for iteration in 1:70
            mid = sqrt(lo * hi)
            yguess = 0.5 .* (dlo.y .+ dhi.y)
            data = _bubble_at_pressure(T, mid, x, yguess, mv, sv, ev, K)
            if data === nothing
                hi = mid
                continue
            end
            result = (P=mid, data=data)
            if abs(data.residual) < 2.0e-9 ||
               abs(log(hi / lo)) < 2.0e-10
                break
            end
            if signbit(data.residual) == signbit(dlo.residual)
                lo = mid
                dlo = data
            else
                hi = mid
                dhi = data
            end
        end
        if result !== nothing
            data = result.data
            return (
                P_Pa=result.P,
                y_vapor=data.y ./ sum(data.y),
                rho_liquid_mol_m3=data.rhoL,
                rho_vapor_mol_m3=data.rhoV,
                converged=abs(data.residual) < 1.0e-6
            )
        end
    end

    return (
        P_Pa=NaN,
        y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

end