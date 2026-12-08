module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, residual_helmholtz

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A / 1.0e30
const MAX_ETA = 0.7404

const ACOEF = [
     0.9105631445    -0.3084016918    -0.0906148351
     0.6361281449     0.1860531159     0.4527842806
     2.6861347891    -2.5030047259     0.5962700728
   -26.547362491     21.419793629     -1.7241829131
    97.759208784    -65.255885330     -4.1302112531
  -159.59154087      83.318680481     13.776631870
    91.297774084    -33.746922930     -8.6728470368
]

const BCOEF = [
     0.7240946941    -0.5755498075     0.0976883116
     2.2382791861     0.6995095521    -0.2557574982
    -4.0025849485     3.8925673390    -9.1558561530
   -21.003576815    -17.215471648     20.642075974
    26.855641363    192.67226447     -38.804430052
   206.55133841    -161.82646165      93.626774077
  -355.60235612    -165.20769346     -29.666905585
]

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    return xv, mv, sv, ev
end

function _validate_common(T_K, x, m, sigma_A, epsilon_K, kij;
                          molar_mass_g_mol=nothing)
    isfinite(T_K) && T_K > 0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    n = length(xv)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m and x lengths differ"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x lengths differ"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x lengths differ"))

    all(isfinite, xv) ||
        throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0, xv) ||
        throw(ArgumentError("composition cannot be negative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0 ||
        throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-6 ||
        throw(ArgumentError("composition must sum to one"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n-by-n matrix"))
    kv = Matrix{Float64}(kij)
    all(isfinite, kv) ||
        throw(ArgumentError("kij contains a nonfinite value"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            isapprox(kv[i, j], kv[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    masses = nothing
    if molar_mass_g_mol !== nothing
        masses = Float64.(collect(molar_mass_g_mol))
        length(masses) == n ||
            throw(DimensionMismatch("molar_mass_g_mol and x lengths differ"))
        all(v -> isfinite(v) && v > 0, masses) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return xv, mv, sv, ev, masses, kv
end

function _diameters(T, sigma, epsilon)
    return [
        sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T))
        for i in eachindex(sigma)
    ]
end

"""
    residual_helmholtz(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Return the dimensionless residual Helmholtz energy `Ares/(nRT)` for a
homogeneous non-associating PC-SAFT fluid.
"""
function residual_helmholtz(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, _, kv =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)

    isfinite(rho_mol_m3) && rho_mol_m3 >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    rho_mol_m3 == 0 && return 0.0

    eta = _eta_factor(T_K, xv, mv, sv, ev) * rho_mol_m3
    eta < MAX_ETA ||
        throw(DomainError(
            eta,
            "packing fraction exceeds the supported fluid domain"
        ))

    return real(_ares(T_K, rho_mol_m3, xv, mv, sv, ev, kv))
end

function _ares(T, rho_mol, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number = rho_mol * NUMBER_DENSITY_FACTOR
    prefactor = (pi / 6) * rho_number

    zeta0 = prefactor * sum(x[i] * m[i] for i in 1:ncomp)
    zeta1 = prefactor * sum(x[i] * m[i] * d[i] for i in 1:ncomp)
    zeta2 = prefactor * sum(x[i] * m[i] * d[i]^2 for i in 1:ncomp)
    zeta3 = prefactor * sum(x[i] * m[i] * d[i]^3 for i in 1:ncomp)

    ometa = 1 - zeta3
    ahs = (
        3 * zeta1 * zeta2 / ometa +
        zeta2^3 / (zeta3 * ometa^2) +
        (zeta2^3 / zeta3^2 - zeta0) * log(ometa)
    ) / zeta0

    mbar = sum(x[i] * m[i] for i in 1:ncomp)
    chain_sum = zero(ahs)
    for i in 1:ncomp
        ratio = d[i] / 2
        gii = 1 / ometa +
              ratio * 3 * zeta2 / ometa^2 +
              ratio^2 * 2 * zeta2^2 / ometa^3
        chain_sum += x[i] * (m[i] - 1) * log(gii)
    end
    ahc = mbar * ahs - chain_sum

    q1 = (mbar - 1) / mbar
    q2 = (mbar - 1) * (mbar - 2) / mbar^2
    I1 = zero(ahs)
    I2 = zero(ahs)

    for row in 1:7
        power = row - 1
        ai = ACOEF[row, 1] +
             q1 * ACOEF[row, 2] +
             q2 * ACOEF[row, 3]
        bi = BCOEF[row, 1] +
             q1 * BCOEF[row, 2] +
             q2 * BCOEF[row, 3]
        I1 += ai * zeta3^power
        I2 += bi * zeta3^power
    end

    cden = 1 +
        mbar * (8 * zeta3 - 2 * zeta3^2) / ometa^4 +
        (1 - mbar) *
        (20 * zeta3 - 27 * zeta3^2 + 12 * zeta3^3 - 2 * zeta3^4) /
        ((1 - zeta3) * (2 - zeta3))^2
    C1 = inv(cden)

    e1 = zero(ahs)
    e2 = zero(ahs)
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = (sigma[i] + sigma[j]) / 2
        epsilonij_over_T =
            sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        e1 += weight * epsilonij_over_T
        e2 += weight * epsilonij_over_T^2
    end

    adisp = -2 * pi * rho_number * I1 * e1 -
            pi * rho_number * mbar * C1 * I2 * e2

    return ahc + adisp
end

function _eta_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6) * NUMBER_DENSITY_FACTOR *
           sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    rho == 0 && return 1.0
    h = 1.0e-20 * max(abs(rho), 1.0)
    derivative =
        imag(_ares(T, complex(rho, h), x, m, sigma, epsilon, kij)) / h
    return 1 + rho * derivative
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20 * max(abs(T), 1.0)
    return imag(_ares(complex(T, h), rho, x, m, sigma, epsilon, kij)) / h
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20
    derivatives = Vector{Float64}(undef, length(x))

    for k in eachindex(x)
        xc = ComplexF64.(x)
        xc[k] += im * h
        derivatives[k] =
            imag(_ares(T, rho, xc, m, sigma, epsilon, kij)) / h
    end

    return derivatives
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, Z
end

function _bisect_eta(
    T,
    target_P,
    x,
    m,
    sigma,
    epsilon,
    kij,
    factor,
    left,
    right
)
    fl = first(
        _pressure_raw(T, left / factor, x, m, sigma, epsilon, kij)
    ) - target_P
    fr = first(
        _pressure_raw(T, right / factor, x, m, sigma, epsilon, kij)
    ) - target_P

    fl == 0 && return left / factor
    fr == 0 && return right / factor

    for _ in 1:100
        mid = (left + right) / 2
        fm = first(
            _pressure_raw(T, mid / factor, x, m, sigma, epsilon, kij)
        ) - target_P

        if abs(fm) <= max(1.0e-8 * target_P, 1.0e-5) ||
           right - left <= 2.0e-13 * max(mid, 1.0e-8)
            return mid / factor
        end

        if signbit(fl) != signbit(fm)
            right = mid
            fr = fm
        else
            left = mid
            fl = fm
        end
    end

    return ((left + right) / 2) / factor
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    factor = _eta_factor(T, x, m, sigma, epsilon)
    eta_ideal = factor * target_P / (R * T)
    eta_low = max(min(eta_ideal * 1.0e-4, 1.0e-10), 1.0e-14)

    logarithmic = collect(
        10.0 .^ range(log10(eta_low), log10(0.01); length=150)
    )
    linear = collect(range(0.0101, MAX_ETA; length=700))
    etas = vcat(logarithmic, linear)

    roots = Float64[]
    previous_eta = etas[1]
    previous_f = first(
        _pressure_raw(
            T,
            previous_eta / factor,
            x,
            m,
            sigma,
            epsilon,
            kij
        )
    ) - target_P

    for eta in Iterators.drop(etas, 1)
        f = first(
            _pressure_raw(T, eta / factor, x, m, sigma, epsilon, kij)
        ) - target_P

        if isfinite(f) && isfinite(previous_f)
            if f == 0
                push!(roots, eta / factor)
            elseif signbit(f) != signbit(previous_f)
                rho = _bisect_eta(
                    T,
                    target_P,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    factor,
                    previous_eta,
                    eta
                )
                if isempty(roots) ||
                   abs(rho - roots[end]) > 1.0e-7 * max(rho, 1.0)
                    push!(roots, rho)
                end
            end
        end

        previous_eta = eta
        previous_f = f
    end

    return roots
end

function _phase_density(T, target_P, x, m, sigma, epsilon, kij, phase)
    factor = _eta_factor(T, x, m, sigma, epsilon)
    eta_ideal = factor * target_P / (R * T)

    if phase == :vapor
        left = max(eta_ideal * 1.0e-4, 1.0e-14)
        fl = first(
            _pressure_raw(T, left / factor, x, m, sigma, epsilon, kij)
        ) - target_P

        for _ in 1:12
            fl <= 0 && break
            left /= 10
            fl = first(
                _pressure_raw(T, left / factor, x, m, sigma, epsilon, kij)
            ) - target_P
        end
        fl <= 0 || return NaN

        right = left
        while right < MAX_ETA
            right = min(max(right * 1.28, right + 1.0e-12), MAX_ETA)
            fr = first(
                _pressure_raw(T, right / factor, x, m, sigma, epsilon, kij)
            ) - target_P

            if isfinite(fr) && fr >= 0
                return _bisect_eta(
                    T,
                    target_P,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    factor,
                    left,
                    right
                )
            end

            left = right
            fl = fr
        end
    else
        right = MAX_ETA
        fr = first(
            _pressure_raw(T, right / factor, x, m, sigma, epsilon, kij)
        ) - target_P
        isfinite(fr) && fr >= 0 || return NaN

        while right > 1.0e-12
            left = max(right * 0.98, 1.0e-12)
            fl = first(
                _pressure_raw(T, left / factor, x, m, sigma, epsilon, kij)
            ) - target_P

            if isfinite(fl) && fl <= 0
                return _bisect_eta(
                    T,
                    target_P,
                    x,
                    m,
                    sigma,
                    epsilon,
                    kij,
                    factor,
                    left,
                    right
                )
            end

            right = left
            fr = fl
        end
    end

    return NaN
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    ares = real(_ares(T, rho, x, m, sigma, epsilon, kij))
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    Z > 0 || return fill(NaN, length(x))

    dax = _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    weighted_derivative = sum(x[i] * dax[i] for i in eachindex(x))
    common = ares + (Z - 1) - weighted_derivative - log(Z)

    return common .+ dax
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at a fixed molar density.
External units are K, mol/m³, Pa, and J/mol. `sigma_A` is in angstrom
and `epsilon_K` is epsilon/k_B in kelvin.
"""
function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    xv, mv, sv, ev, _, kv =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)

    isfinite(rho_mol_m3) && rho_mol_m3 >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))

    if rho_mol_m3 == 0
        return (
            P_Pa=0.0,
            Z=1.0,
            Ares_J_mol=0.0,
            converged=true
        )
    end

    eta = _eta_factor(T_K, xv, mv, sv, ev) * rho_mol_m3
    if !(0 < eta < MAX_ETA)
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    P, Z = _pressure_raw(T_K, rho_mol_m3, xv, mv, sv, ev, kv)
    ares = real(_ares(T_K, rho_mol_m3, xv, mv, sv, ev, kv))
    good = isfinite(P) && isfinite(Z) && isfinite(ares)

    return (
        P_Pa=good ? P : NaN,
        Z=good ? Z : NaN,
        Ares_J_mol=good ? R * T_K * ares : NaN,
        converged=good
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. The reported residual entropy is the
Helmholtz residual entropy at the converged `(T, rho, x)` state,
`-R*(T*∂ares/∂T + ares)`.
"""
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
    xv, mv, sv, ev, masses, kv =
        _validate_common(
            T_K,
            x,
            m,
            sigma_A,
            epsilon_K,
            kij;
            molar_mass_g_mol=molar_mass_g_mol
        )

    isfinite(P_Pa) && P_Pa > 0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T_K, P_Pa, xv, mv, sv, ev, kv)
    isempty(roots) && return _failed_state(length(xv))

    rho = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        gibbs = Float64[]
        for r in roots
            a = real(_ares(T_K, r, xv, mv, sv, ev, kv))
            Zr = _zfactor(T_K, r, xv, mv, sv, ev, kv)
            push!(gibbs, Zr > 0 ? a + Zr - 1 - log(Zr) : Inf)
        end
        roots[argmin(gibbs)]
    end

    eta = _eta_factor(T_K, xv, mv, sv, ev) * rho
    0 < eta < MAX_ETA || return _failed_state(length(xv))

    ares = real(_ares(T_K, rho, xv, mv, sv, ev, kv))
    Z = _zfactor(T_K, rho, xv, mv, sv, ev, kv)
    dadt = _temperature_derivative(T_K, rho, xv, mv, sv, ev, kv)
    lnphi = _lnphi(T_K, rho, xv, mv, sv, ev, kv)

    Ares = R * T_K * ares
    Hres = R * T_K * (-T_K * dadt + Z - 1)
    Sres = R * (-T_K * dadt - ares)
    Pcalc = rho * R * T_K * Z
    mixture_molar_mass =
        sum(xv[i] * masses[i] for i in eachindex(xv))
    mass_density = rho * mixture_molar_mass / 1000

    good = all(
        isfinite,
        (rho, Z, Ares, Hres, Sres, mass_density)
    ) &&
        all(isfinite, lnphi) &&
        Z > 0 &&
        abs(Pcalc - P_Pa) <= max(2.0e-7 * P_Pa, 0.02)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_mass_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(clamp.(lnphi, -700.0, 700.0)),
        converged=good
    )
end

function _bubble_residual(T, P, x, m, sigma, epsilon, kij)
    rho_l = _phase_density(T, P, x, m, sigma, epsilon, kij, :liquid)
    isfinite(rho_l) ||
        return (NaN, fill(NaN, 2), NaN, NaN, false)

    lnphi_l = _lnphi(T, rho_l, x, m, sigma, epsilon, kij)
    all(isfinite, lnphi_l) ||
        return (NaN, fill(NaN, 2), NaN, NaN, false)

    y = copy(x)
    rho_v = NaN
    total = NaN

    for _ in 1:80
        rho_v = _phase_density(T, P, y, m, sigma, epsilon, kij, :vapor)
        isfinite(rho_v) ||
            return (NaN, fill(NaN, 2), NaN, NaN, false)
        rho_l > rho_v * (1 + 1.0e-6) ||
            return (NaN, fill(NaN, 2), NaN, NaN, false)

        lnphi_v = _lnphi(T, rho_v, y, m, sigma, epsilon, kij)
        all(isfinite, lnphi_v) ||
            return (NaN, fill(NaN, 2), NaN, NaN, false)

        K = exp.(clamp.(lnphi_l .- lnphi_v, -100.0, 100.0))
        weights = x .* K
        total = sum(weights)
        isfinite(total) && total > 0 ||
            return (NaN, fill(NaN, 2), NaN, NaN, false)

        y_new = weights ./ total
        if maximum(abs.(y_new .- y)) < 2.0e-10
            y = y_new
            return (total - 1, y, rho_l, rho_v, true)
        end

        y .= 0.65 .* y_new .+ 0.35 .* y
        y ./= sum(y)
    end

    return (total - 1, y, rho_l, rho_v, false)
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. Returned densities are in mol/m³.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    x, mv, sv, ev, _, kv =
        _validate_common(
            T_K,
            x_liquid,
            m,
            sigma_A,
            epsilon_K,
            kij;
            molar_mass_g_mol=molar_mass_g_mol
        )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    previous_valid = false
    previous_P = NaN
    previous_F = NaN
    bracket = nothing
    P = 10.0

    while P <= 1.0e9
        F, _, _, _, ok =
            _bubble_residual(T_K, P, x, mv, sv, ev, kv)

        if ok && isfinite(F)
            if abs(F) < 1.0e-8
                result =
                    _bubble_residual(T_K, P, x, mv, sv, ev, kv)
                return (
                    P_Pa=P,
                    y_vapor=result[2],
                    rho_liquid_mol_m3=result[3],
                    rho_vapor_mol_m3=result[4],
                    converged=result[5]
                )
            end

            if previous_valid && signbit(F) != signbit(previous_F)
                bracket = (previous_P, P, previous_F, F)
                break
            end

            previous_valid = true
            previous_P = P
            previous_F = F
        else
            previous_valid = false
        end

        P *= 1.8
    end

    if bracket === nothing
        Ptrial = 1.0e5

        for _ in 1:50
            F, y, rho_l, rho_v, ok =
                _bubble_residual(T_K, Ptrial, x, mv, sv, ev, kv)

            if ok && isfinite(F)
                if abs(F) < 2.0e-8
                    return (
                        P_Pa=Ptrial,
                        y_vapor=y,
                        rho_liquid_mol_m3=rho_l,
                        rho_vapor_mol_m3=rho_v,
                        converged=true
                    )
                end

                scale = clamp(1 + F, exp(-1.0), exp(1.0))
                Ptrial = clamp(Ptrial * scale, 10.0, 1.0e9)
            else
                Ptrial *= 0.7
            end
        end

        return _failed_bubble()
    end

    Pl, Pr, Fl, Fr = bracket
    final_result = nothing
    Pmid = sqrt(Pl * Pr)

    for _ in 1:70
        Pmid = sqrt(Pl * Pr)
        result =
            _bubble_residual(T_K, Pmid, x, mv, sv, ev, kv)
        Fm = result[1]

        result[5] && isfinite(Fm) || return _failed_bubble()
        final_result = result

        if abs(Fm) < 2.0e-9 || log(Pr / Pl) < 2.0e-9
            return (
                P_Pa=Pmid,
                y_vapor=result[2] ./ sum(result[2]),
                rho_liquid_mol_m3=result[3],
                rho_vapor_mol_m3=result[4],
                converged=true
            )
        end

        if signbit(Fl) != signbit(Fm)
            Pr = Pmid
            Fr = Fm
        else
            Pl = Pmid
            Fl = Fm
        end
    end

    final_result === nothing && return _failed_bubble()

    return (
        P_Pa=Pmid,
        y_vapor=final_result[2] ./ sum(final_result[2]),
        rho_liquid_mol_m3=final_result[3],
        rho_vapor_mol_m3=final_result[4],
        converged=final_result[5]
    )
end

end