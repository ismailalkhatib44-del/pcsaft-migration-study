module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const N_AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

# Rows correspond to powers eta^0 through eta^6.
const A_COEFF = [
     0.9105631445    -0.3084016918    -0.0906148351
     0.6361281449     0.1860531159     0.4527842806
     2.6861347891    -2.5030047259     0.5962700728
   -26.547362491     21.419793629     -1.7241829131
    97.759208784    -65.255885330     -4.1302112531
  -159.59154087      83.318680481     13.776631870
    91.297774084    -33.746922930     -8.6728470368
]

const B_COEFF = [
     0.7240946941    -0.5755498075      0.0976883116
     2.2382791861     0.6995095521     -0.2557574982
    -4.0025849485     3.8925673390     -9.1558561530
   -21.003576815    -17.215471648      20.642075974
    26.855641363    192.67226447      -38.804430052
   206.55133841    -161.82646165       93.626774077
  -355.60235612    -165.20769346      -29.666905585
]

function _normalize_composition(x)
    x isa AbstractVector || throw(ArgumentError("composition must be a vector"))
    xv = Float64.(collect(x))
    isempty(xv) && throw(ArgumentError("composition must not be empty"))
    all(isfinite, xv) || throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xv ./= sx
    return xv
end

function _positive_vector(name, values, n)
    values isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(values))
    length(v) == n || throw(DimensionMismatch("$name must have length $n"))
    all(isfinite, v) || throw(ArgumentError("$name contains a nonfinite value"))
    all(q -> q > 0.0, v) || throw(ArgumentError("$name entries must be positive"))
    return v
end

function _validate_kij(kij, n)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    k = Float64.(kij)
    all(isfinite, k) || throw(ArgumentError("kij contains a nonfinite value"))
    for i in 1:n
        abs(k[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            isapprox(k[i, j], k[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return k
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    xv = _normalize_composition(x)
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    mv = _positive_vector("m", m, n)
    sv = _positive_vector("sigma_A", sigma_A, n)
    ev = _positive_vector("epsilon_K", epsilon_K, n)
    kv = _validate_kij(kij, n)
    return T, xv, mv, sv, ev, kv
end

function _validate_molar_masses(values, n)
    return _positive_vector("molar_mass_g_mol", values, n)
end

function _segment_diameters(T, sigma, epsilon)
    return [sigma[i] * (one(T) - 0.12 * exp(-3.0 * epsilon[i] / T))
            for i in eachindex(sigma)]
end

function _packing_fraction(T, rho_mol_m3, x, m, sigma, epsilon)
    d = _segment_diameters(T, sigma, epsilon)
    number_density = rho_mol_m3 * N_AVOGADRO / ANGSTROM3_PER_M3
    moment3 = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    return (pi / 6.0) * number_density * moment3
end

"""
Dimensionless residual Helmholtz energy per molecule (equivalently per mole
divided by RT). Density is mol/m^3, sigma and the calculated diameters are A.
The routine is deliberately generic over real and complex scalar arguments so
that complex-step derivatives can be used without external dependencies.
"""
function _ares_reduced(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    d = _segment_diameters(T, sigma, epsilon)
    number_density = rho_mol_m3 * N_AVOGADRO / ANGSTROM3_PER_M3
    prefactor = (pi / 6.0) * number_density

    zeta0 = prefactor * sum(x[i] * m[i] for i in 1:ncomp)
    zeta1 = prefactor * sum(x[i] * m[i] * d[i] for i in 1:ncomp)
    zeta2 = prefactor * sum(x[i] * m[i] * d[i]^2 for i in 1:ncomp)
    zeta3 = prefactor * sum(x[i] * m[i] * d[i]^3 for i in 1:ncomp)

    om = one(zeta3) - zeta3
    logom = log1p(-zeta3)

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (zeta3 * om^2) +
        (zeta2^3 / zeta3^2 - zeta0) * logom
    ) / zeta0

    mbar = sum(x[i] * m[i] for i in 1:ncomp)
    ahc = mbar * ahs

    for i in 1:ncomp
        half_d = d[i] / 2.0
        gii = inv(om) +
              half_d * 3.0 * zeta2 / om^2 +
              half_d^2 * 2.0 * zeta2^2 / om^3
        ahc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    chain1 = (mbar - one(mbar)) / mbar
    chain2 = (mbar - one(mbar)) * (mbar - 2.0) / mbar^2

    stype = promote_type(typeof(zeta3), typeof(T))
    I1 = zero(stype)
    I2 = zero(stype)
    eta_power = one(zeta3)

    for row in 1:7
        ai = A_COEFF[row, 1] +
             chain1 * A_COEFF[row, 2] +
             chain2 * A_COEFF[row, 3]
        bi = B_COEFF[row, 1] +
             chain1 * B_COEFF[row, 2] +
             chain2 * B_COEFF[row, 3]
        I1 += ai * eta_power
        I2 += bi * eta_power
        eta_power *= zeta3
    end

    cden = one(zeta3) +
           mbar * (8.0 * zeta3 - 2.0 * zeta3^2) / om^4 +
           (one(mbar) - mbar) *
           (20.0 * zeta3 - 27.0 * zeta3^2 +
            12.0 * zeta3^3 - 2.0 * zeta3^4) /
           ((one(zeta3) - zeta3) * (2.0 - zeta3))^2
    C1 = inv(cden)

    S1 = zero(stype)
    S2 = zero(stype)
    for i in 1:ncomp
        for j in 1:ncomp
            sigmaij = (sigma[i] + sigma[j]) / 2.0
            epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            reduced_epsilon = epsilonij / T
            weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
            S1 += weight * reduced_epsilon
            S2 += weight * reduced_epsilon^2
        end
    end

    adisp = -2.0 * pi * number_density * I1 * S1 -
            pi * number_density * mbar * C1 * I2 * S2
    return ahc + adisp
end

function _rho_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20 * max(abs(rho), 1.0)
    value = _ares_reduced(
        T, complex(rho, h), x, m, sigma, epsilon, kij
    )
    return imag(value) / h
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-20 * max(abs(T), 1.0)
    value = _ares_reduced(
        complex(T, h), rho, x, m, sigma, epsilon, kij
    )
    return imag(value) / h
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    result = zeros(Float64, n)
    h = 1.0e-20
    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, h)
        result[k] = imag(
            _ares_reduced(T, rho, xc, m, sigma, epsilon, kij)
        ) / h
    end
    return result
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    ares = real(_ares_reduced(T, rho, x, m, sigma, epsilon, kij))
    dadrho = _rho_derivative(T, rho, x, m, sigma, epsilon, kij)
    Z = 1.0 + rho * dadrho
    P = rho * R_GAS * T * Z
    eta = real(_packing_fraction(T, rho, x, m, sigma, epsilon))
    return P, Z, ares, eta
end

function _lnphi_at(T, rho, x, m, sigma, epsilon, kij)
    _, Z, ares, eta = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(Z) && Z > 0.0 && isfinite(ares) &&
         eta > 0.0 && eta < ETA_MAX)
        return nothing
    end

    dax = _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    weighted = sum(x[i] * dax[i] for i in eachindex(x))
    lnphi = [
        ares + (Z - 1.0) + dax[i] - weighted - log(Z)
        for i in eachindex(x)
    ]
    all(isfinite, lnphi) || return nothing
    return lnphi
end

function _properties_at_density(
    T, rho, x, m, sigma, epsilon, kij;
    molar_masses=nothing,
)
    P, Z, ares, eta = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(P) && isfinite(Z) && Z > 0.0 &&
         isfinite(ares) && eta > 0.0 && eta < ETA_MAX)
        return nothing
    end

    dadt = _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    lnphi = _lnphi_at(T, rho, x, m, sigma, epsilon, kij)
    lnphi === nothing && return nothing

    Ares = R_GAS * T * ares
    Hres = R_GAS * T * (-T * dadt + Z - 1.0)

    # Fixed-(T,v) residual entropy. This is the convention of the supplied
    # public reference data. The fixed-(T,P) value would add R*log(Z).
    Sres = -R_GAS * (T * dadt + ares)

    rho_mass = if molar_masses === nothing
        NaN
    else
        mixture_mass_g_mol =
            sum(x[i] * molar_masses[i] for i in eachindex(x))
        rho * mixture_mass_g_mol / 1000.0
    end

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho_mass,
        Z=Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        P_Pa=P,
        eta=eta,
    )
end

function _pressure_at_eta(T, eta, coefficient, x, m, sigma, epsilon, kij)
    rho = eta / coefficient
    return first(_pressure_raw(T, rho, x, m, sigma, epsilon, kij))
end

function _refine_eta_root(
    T, target_P, lo, hi, coefficient, x, m, sigma, epsilon, kij
)
    flo = _pressure_at_eta(
        T, lo, coefficient, x, m, sigma, epsilon, kij
    ) - target_P
    fhi = _pressure_at_eta(
        T, hi, coefficient, x, m, sigma, epsilon, kij
    ) - target_P

    if !isfinite(flo) || !isfinite(fhi)
        return NaN
    end
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    elseif signbit(flo) == signbit(fhi)
        return NaN
    end

    mid = (lo + hi) / 2.0
    pressure_tolerance = max(1.0e-8 * target_P, 1.0e-5)

    for _ in 1:100
        mid = (lo + hi) / 2.0
        fmid = _pressure_at_eta(
            T, mid, coefficient, x, m, sigma, epsilon, kij
        ) - target_P
        isfinite(fmid) || return NaN

        if abs(fmid) <= pressure_tolerance ||
           abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-8)
            return mid
        end

        if signbit(fmid) == signbit(flo)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end
    end
    return mid
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    d = _segment_diameters(T, sigma, epsilon)
    coefficient = (pi / 6.0) *
                  (N_AVOGADRO / ANGSTROM3_PER_M3) *
                  sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))

    if !(isfinite(coefficient) && coefficient > 0.0)
        return Float64[]
    end

    ideal_eta = coefficient * target_P / (R_GAS * T)
    eta_min = min(1.0e-8, max(1.0e-14, ideal_eta * 1.0e-4))

    etas = Float64[]
    append!(
        etas,
        10.0 .^ collect(range(log10(eta_min), log10(1.0e-3); length=70)),
    )
    append!(etas, collect(range(1.0e-3, ETA_MAX; length=150)))

    roots_eta = Float64[]
    previous_eta = etas[1]
    previous_f = _pressure_at_eta(
        T, previous_eta, coefficient, x, m, sigma, epsilon, kij
    ) - target_P

    tolerance = max(1.0e-8 * target_P, 1.0e-5)
    if isfinite(previous_f) && abs(previous_f) <= tolerance
        push!(roots_eta, previous_eta)
    end

    for index in 2:length(etas)
        current_eta = etas[index]
        current_f = _pressure_at_eta(
            T, current_eta, coefficient, x, m, sigma, epsilon, kij
        ) - target_P

        if isfinite(current_f)
            if abs(current_f) <= tolerance
                push!(roots_eta, current_eta)
            elseif isfinite(previous_f) &&
                   signbit(current_f) != signbit(previous_f)
                root_eta = _refine_eta_root(
                    T, target_P, previous_eta, current_eta,
                    coefficient, x, m, sigma, epsilon, kij,
                )
                isfinite(root_eta) && push!(roots_eta, root_eta)
            end
        end

        previous_eta = current_eta
        previous_f = current_f
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) >
           1.0e-8 * max(abs(eta), abs(unique_eta[end]), 1.0e-6)
            push!(unique_eta, eta)
        end
    end

    return [eta / coefficient for eta in unique_eta]
end

function _failed_state(n, phase_name)
    return (
        rho_mol_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
        phase=phase_name,
    )
end

function _phase_string(phase)
    text = lowercase(String(phase))
    text in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return text
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    eta = _packing_fraction(T, rho, xv, mv, sv, ev)
    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX)
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false,
        )
    end

    P, Z, ares, _ = _pressure_raw(T, rho, xv, mv, sv, ev, kv)
    valid = isfinite(P) && isfinite(Z) && isfinite(ares)
    return (
        P_Pa=valid ? P : NaN,
        Z=valid ? Z : NaN,
        Ares_J_mol=valid ? R_GAS * T * ares : NaN,
        converged=valid,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component non-associating PC-SAFT state.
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
    phase,
)
    T, xv, mv, sv, ev, kv =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    masses = _validate_molar_masses(molar_mass_g_mol, length(xv))
    phase_name = _phase_string(phase)

    target_P = Float64(P_Pa)
    isfinite(target_P) && target_P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    roots = _density_roots(T, target_P, xv, mv, sv, ev, kv)
    isempty(roots) && return _failed_state(length(xv), phase_name)

    selected_rho = if phase_name == "vapor"
        first(roots)
    elseif phase_name == "liquid"
        last(roots)
    else
        best_rho = first(roots)
        best_gibbs = Inf
        for rho in roots
            Pcalc, Z, ares, _ =
                _pressure_raw(T, rho, xv, mv, sv, ev, kv)
            if isfinite(Pcalc) && isfinite(Z) && Z > 0.0 &&
               isfinite(ares)
                gres_RT = ares + Z - 1.0 - log(Z)
                if gres_RT < best_gibbs
                    best_gibbs = gres_RT
                    best_rho = rho
                end
            end
        end
        best_rho
    end

    properties = _properties_at_density(
        T, selected_rho, xv, mv, sv, ev, kv;
        molar_masses=masses,
    )
    properties === nothing &&
        return _failed_state(length(xv), phase_name)

    pressure_error =
        abs(properties.P_Pa - target_P) / max(target_P, 1.0)
    converged = pressure_error <= 2.0e-7

    return (
        rho_mol_m3=properties.rho_mol_m3,
        rho_mass_kg_m3=properties.rho_mass_kg_m3,
        Z=properties.Z,
        Ares_J_mol=properties.Ares_J_mol,
        Hres_J_mol=properties.Hres_J_mol,
        Sres_J_mol_K=properties.Sres_J_mol_K,
        lnphi=properties.lnphi,
        phi=properties.phi,
        converged=converged,
        phase=phase_name,
    )
end

function _bubble_residual(T, logP, vapor_logit, x, m, sigma, epsilon, kij)
    if !(isfinite(logP) && isfinite(vapor_logit))
        return nothing
    end
    if logP < log(0.1) || logP > log(1.0e10) ||
       vapor_logit < -30.0 || vapor_logit > 30.0
        return nothing
    end

    P = exp(logP)
    y1 = if vapor_logit >= 0.0
        inv(1.0 + exp(-vapor_logit))
    else
        q = exp(vapor_logit)
        q / (1.0 + q)
    end
    y = [y1, 1.0 - y1]

    roots_liquid = _density_roots(T, P, x, m, sigma, epsilon, kij)
    roots_vapor = _density_roots(T, P, y, m, sigma, epsilon, kij)
    (isempty(roots_liquid) || isempty(roots_vapor)) && return nothing

    rho_liquid = last(roots_liquid)
    rho_vapor = first(roots_vapor)
    rho_liquid > 1.001 * rho_vapor || return nothing

    lnphi_liquid =
        _lnphi_at(T, rho_liquid, x, m, sigma, epsilon, kij)
    lnphi_vapor =
        _lnphi_at(T, rho_vapor, y, m, sigma, epsilon, kij)
    (lnphi_liquid === nothing || lnphi_vapor === nothing) &&
        return nothing

    r1 = log(x[1]) + lnphi_liquid[1] -
         log(y[1]) - lnphi_vapor[1]
    r2 = log(x[2]) + lnphi_liquid[2] -
         log(y[2]) - lnphi_vapor[2]

    all(isfinite, (r1, r2)) || return nothing
    return (
        residual=(r1, r2),
        P=P,
        y=y,
        rho_liquid=rho_liquid,
        rho_vapor=rho_vapor,
    )
end

function _pure_saturation(
    T, x, active, m, sigma, epsilon, kij
)
    function delta_at(logP)
        P = exp(logP)
        roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
        length(roots) >= 2 || return nothing

        rho_vapor = first(roots)
        rho_liquid = last(roots)
        rho_liquid > 1.001 * rho_vapor || return nothing

        lnphi_v =
            _lnphi_at(T, rho_vapor, x, m, sigma, epsilon, kij)
        lnphi_l =
            _lnphi_at(T, rho_liquid, x, m, sigma, epsilon, kij)
        (lnphi_v === nothing || lnphi_l === nothing) && return nothing

        delta = lnphi_l[active] - lnphi_v[active]
        isfinite(delta) || return nothing
        return (
            delta=delta,
            P=P,
            rho_liquid=rho_liquid,
            rho_vapor=rho_vapor,
        )
    end

    log_grid = collect(range(log(0.1), log(1.0e10); length=110))
    previous_logP = NaN
    previous = nothing

    for current_logP in log_grid
        current = delta_at(current_logP)
        if current !== nothing
            if abs(current.delta) <= 1.0e-9
                return current
            end
            if previous !== nothing &&
               signbit(current.delta) != signbit(previous.delta)
                lo = previous_logP
                hi = current_logP
                flo = previous.delta
                best = current

                for _ in 1:80
                    mid = (lo + hi) / 2.0
                    trial = delta_at(mid)
                    trial === nothing && break
                    best = trial

                    if abs(trial.delta) <= 1.0e-9 ||
                       abs(hi - lo) <= 1.0e-10
                        return trial
                    end

                    if signbit(trial.delta) == signbit(flo)
                        lo = mid
                        flo = trial.delta
                    else
                        hi = mid
                    end
                end
                return abs(best.delta) <= 1.0e-6 ? best : nothing
            end
            previous_logP = current_logP
            previous = current
        end
    end
    return nothing
end

function _logit(p)
    q = clamp(p, 1.0e-10, 1.0 - 1.0e-10)
    return log(q / (1.0 - q))
end

function _failed_bubble(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. The liquid composition is normalized on input.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, x, mv, sv, ev, kv =
        _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _validate_molar_masses(molar_mass_g_mol, 2)

    endpoint_tolerance = 1.0e-12
    if x[1] <= endpoint_tolerance || x[2] <= endpoint_tolerance
        active = x[1] > x[2] ? 1 : 2
        pure = _pure_saturation(T, x, active, mv, sv, ev, kv)
        pure === nothing && return _failed_bubble(x)
        return (
            P_Pa=pure.P,
            y_vapor=copy(x),
            rho_liquid_mol_m3=pure.rho_liquid,
            rho_vapor_mol_m3=pure.rho_vapor,
            converged=true,
        )
    end

    pressure_starts = [
        1.0e5, 1.0e6, 1.0e4, 1.0e7,
        1.0e3, 1.0e8, 1.0e2, 1.0e9,
    ]
    composition_starts = [
        x[1], 0.1, 0.3, 0.5, 0.7, 0.9,
    ]

    for P0 in pressure_starts
        for y10 in composition_starts
            u = log(P0)
            v = _logit(y10)

            for _ in 1:35
                base = _bubble_residual(
                    T, u, v, x, mv, sv, ev, kv
                )
                base === nothing && break

                r1, r2 = base.residual
                residual_norm = max(abs(r1), abs(r2))
                if residual_norm <= 2.0e-8
                    return (
                        P_Pa=base.P,
                        y_vapor=base.y ./ sum(base.y),
                        rho_liquid_mol_m3=base.rho_liquid,
                        rho_vapor_mol_m3=base.rho_vapor,
                        converged=true,
                    )
                end

                hu = 2.0e-5
                hv = 2.0e-5
                trial_u = _bubble_residual(
                    T, u + hu, v, x, mv, sv, ev, kv
                )
                trial_v = _bubble_residual(
                    T, u, v + hv, x, mv, sv, ev, kv
                )
                (trial_u === nothing || trial_v === nothing) && break

                J11 = (trial_u.residual[1] - r1) / hu
                J21 = (trial_u.residual[2] - r2) / hu
                J12 = (trial_v.residual[1] - r1) / hv
                J22 = (trial_v.residual[2] - r2) / hv
                determinant = J11 * J22 - J12 * J21

                if !(isfinite(determinant) && abs(determinant) > 1.0e-12)
                    break
                end

                step_u = (-r1 * J22 + J12 * r2) / determinant
                step_v = (r1 * J21 - J11 * r2) / determinant
                step_u = clamp(step_u, -2.0, 2.0)
                step_v = clamp(step_v, -2.0, 2.0)

                accepted = false
                scale = 1.0
                for _ in 1:10
                    candidate_u = clamp(
                        u + scale * step_u, log(0.1), log(1.0e10)
                    )
                    candidate_v = clamp(v + scale * step_v, -30.0, 30.0)
                    candidate = _bubble_residual(
                        T, candidate_u, candidate_v,
                        x, mv, sv, ev, kv,
                    )
                    if candidate !== nothing
                        candidate_norm = max(
                            abs(candidate.residual[1]),
                            abs(candidate.residual[2]),
                        )
                        if candidate_norm < residual_norm
                            u = candidate_u
                            v = candidate_v
                            accepted = true
                            break
                        end
                    end
                    scale *= 0.5
                end

                accepted || break
            end
        end
    end

    return _failed_bubble(x)
end

end # module