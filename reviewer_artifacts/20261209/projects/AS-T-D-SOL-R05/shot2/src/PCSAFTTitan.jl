module PCSAFTTitan

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.7404

const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
)

const ETA_GRID = let
    logarithmic = exp.(collect(range(log(1.0e-12), log(1.0e-3), length=260)))
    linear = collect(range(1.0e-3, ETA_MAX, length=1400))
    sort!(unique!(vcat(logarithmic, linear)))
end

_finite_positive(v) = isfinite(v) && v > 0.0
_dot(a, b) = sum(a[i] * b[i] for i in eachindex(a, b))

function _as_vector(values, name)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain only finite values"))
    return result
end

function _common_inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                        molar_mass_g_mol=nothing)
    T_K isa Real || throw(ArgumentError("T_K must be a real number"))
    T = Float64(T_K)
    _finite_positive(T) ||
        throw(ArgumentError("T_K must be positive and finite"))

    xv = _as_vector(x, "x")
    mv = _as_vector(m, "m")
    sv = _as_vector(sigma_A, "sigma_A")
    ev = _as_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(ArgumentError("m has the wrong length"))
    length(sv) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ev) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    all(_finite_positive, mv) ||
        throw(ArgumentError("m values must be positive"))
    all(_finite_positive, sv) ||
        throw(ArgumentError("sigma_A values must be positive"))
    all(_finite_positive, ev) ||
        throw(ArgumentError("epsilon_K values must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    K = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        value = kij[i, j]
        value isa Real || throw(ArgumentError("kij must contain real values"))
        K[i, j] = Float64(value)
        isfinite(K[i, j]) ||
            throw(ArgumentError("kij must contain finite values"))
    end
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        K[i, i] = 0.0
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
            K[i, j] < 1.0 ||
                throw(ArgumentError("off-diagonal kij values must be less than one"))
            average = 0.5 * (K[i, j] + K[j, i])
            K[i, j] = average
            K[j, i] = average
        end
    end

    masses = nothing
    if molar_mass_g_mol !== nothing
        masses = _as_vector(molar_mass_g_mol, "molar_mass_g_mol")
        length(masses) == n ||
            throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(_finite_positive, masses) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return T, xv, mv, sv, ev, K, masses
end

function _diameters(T, sigma, epsilon)
    return [
        sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        for i in eachindex(sigma)
    ]
end

function _chain_coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    a = [A0[i] + q1 * A1[i] + q2 * A2[i] for i in 1:7]
    b = [B0[i] + q1 * B1[i] + q2 * B2[i] for i in 1:7]
    return a, b
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    if !_finite_positive(T) || !_finite_positive(rho_mol_m3)
        return nothing
    end

    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    rho_number_A3 = rho_mol_m3 * AVOGADRO / ANGSTROM3_PER_M3

    moments = [
        sum(x[i] * m[i] * d[i]^power for i in 1:ncomp)
        for power in 0:3
    ]
    mbar = moments[1]
    mbar > 0.0 || return nothing

    zeta = [(pi / 6.0) * rho_number_A3 * moments[i] for i in 1:4]
    z0, z1, z2, eta = zeta
    if !(isfinite(eta) && eta > 0.0 && eta < ETA_MAX && z0 > 0.0)
        return nothing
    end

    one_minus_eta = 1.0 - eta

    Z_hs = eta / one_minus_eta +
           3.0 * z1 * z2 / (z0 * one_minus_eta^2) +
           (3.0 - eta) * z2^3 / (z0 * one_minus_eta^3)

    gii = Vector{Float64}(undef, ncomp)
    rho_dgii = Vector{Float64}(undef, ncomp)
    for i in 1:ncomp
        half_d = 0.5 * d[i]
        gii[i] = 1.0 / one_minus_eta +
                 half_d * 3.0 * z2 / one_minus_eta^2 +
                 half_d^2 * 2.0 * z2^2 / one_minus_eta^3

        rho_dgii[i] = eta / one_minus_eta^2 +
            half_d * (
                3.0 * z2 / one_minus_eta^2 +
                6.0 * z2 * eta / one_minus_eta^3
            ) +
            half_d^2 * (
                4.0 * z2^2 / one_minus_eta^3 +
                6.0 * z2^2 * eta / one_minus_eta^4
            )
        _finite_positive(gii[i]) || return nothing
    end

    Z_hc = mbar * Z_hs
    for i in 1:ncomp
        Z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    c1_denominator =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / one_minus_eta^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (one_minus_eta^2 * (2.0 - eta)^2)
    C1 = inv(c1_denominator)

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) /
        one_minus_eta^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (one_minus_eta^3 * (2.0 - eta)^3)
    )

    acoef, bcoef = _chain_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for degree in 0:6
        eta_power = eta^degree
        I1 += acoef[degree + 1] * eta_power
        I2 += bcoef[degree + 1] * eta_power
        detaI1 += acoef[degree + 1] * (degree + 1.0) * eta_power
        detaI2 += bcoef[degree + 1] * (degree + 1.0) * eta_power
    end

    moment1 = 0.0
    moment2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigma_ij = 0.5 * (sigma[i] + sigma[j])
        epsilon_ij =
            sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
        reduced_epsilon = epsilon_ij / T
        moment1 += weight * reduced_epsilon
        moment2 += weight * reduced_epsilon^2
    end

    Z_disp = -2.0 * pi * rho_number_A3 * detaI1 * moment1 -
        pi * rho_number_A3 * mbar *
        (C1 * detaI2 + C2 * eta * I2) * moment2
    Z = 1.0 + Z_hc + Z_disp

    a_hs = (
        3.0 * z1 * z2 / one_minus_eta +
        z2^3 / (eta * one_minus_eta^2) +
        (z2^3 / eta^2 - z0) * log1p(-eta)
    ) / z0

    a_hc = mbar * a_hs
    for i in 1:ncomp
        a_hc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    a_disp = -2.0 * pi * rho_number_A3 * I1 * moment1 -
        pi * rho_number_A3 * mbar * C1 * I2 * moment2
    a_res = a_hc + a_disp

    if !(isfinite(a_res) && isfinite(Z))
        return nothing
    end
    return (ares=a_res, Z=Z, eta=eta)
end

function _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
    result = _core(T, rho, x, m, sigma, epsilon, kij)
    result === nothing && return nothing
    pressure = rho * R_GAS * T * result.Z
    isfinite(pressure) || return nothing
    return (P=pressure, Z=result.Z, ares=result.ares, eta=result.eta)
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    size_moment =
        sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    size_moment > 0.0 || return NaN
    rho_number_A3 = (6.0 / pi) * eta / size_moment
    return rho_number_A3 * ANGSTROM3_PER_M3 / AVOGADRO
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
    _finite_positive(rho) || return nothing
    result = _pressure_at_density(T, rho, x, m, sigma, epsilon, kij)
    result === nothing && return nothing
    return result.P
end

function _bisect_eta(lo, hi, target, T, x, m, sigma, epsilon, kij)
    plo = _pressure_at_eta(lo, T, x, m, sigma, epsilon, kij)
    phi = _pressure_at_eta(hi, T, x, m, sigma, epsilon, kij)
    (plo === nothing || phi === nothing) && return nothing
    flo = plo - target
    fhi = phi - target
    signbit(flo) == signbit(fhi) && return nothing

    for _ in 1:120
        mid = 0.5 * (lo + hi)
        pmid = _pressure_at_eta(mid, T, x, m, sigma, epsilon, kij)
        pmid === nothing && return nothing
        fmid = pmid - target
        if abs(fmid) <= 1.0e-10 * max(target, 1.0) ||
           (hi - lo) <= 1.0e-12 * max(mid, 1.0e-8)
            return mid
        end
        if signbit(flo) != signbit(fmid)
            hi = mid
            fhi = fmid
        else
            lo = mid
            flo = fmid
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    eta_roots = Float64[]
    previous_eta = NaN
    previous_f = NaN
    have_previous = false

    for eta in ETA_GRID
        pressure = _pressure_at_eta(eta, T, x, m, sigma, epsilon, kij)
        if pressure === nothing || !isfinite(pressure)
            have_previous = false
            continue
        end
        f = pressure - target_P

        if abs(f) <= 1.0e-9 * max(target_P, 1.0)
            if all(
                root -> abs(root - eta) >
                        1.0e-8 * max(abs(root), abs(eta), 1.0e-10),
                eta_roots,
            )
                push!(eta_roots, eta)
            end
        elseif have_previous && signbit(previous_f) != signbit(f)
            root = _bisect_eta(
                previous_eta, eta, target_P,
                T, x, m, sigma, epsilon, kij,
            )
            if root !== nothing && all(
                old -> abs(old - root) >
                       1.0e-8 * max(abs(old), abs(root), 1.0e-10),
                eta_roots,
            )
                push!(eta_roots, root)
            end
        end

        previous_eta = eta
        previous_f = f
        have_previous = true
    end

    sort!(eta_roots)
    return [
        _rho_from_eta(eta, T, x, m, sigma, epsilon)
        for eta in eta_roots
    ]
end

function _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    derivatives = Vector{Float64}(undef, n)
    for k in 1:n
        step = 1.0e-6 * max(1.0, abs(x[k]))
        plus = copy(x)
        minus = copy(x)
        plus[k] += step
        minus[k] -= step
        ap = _core(T, rho, plus, m, sigma, epsilon, kij)
        am = _core(T, rho, minus, m, sigma, epsilon, kij)
        if ap === nothing || am === nothing
            derivatives[k] = NaN
        else
            derivatives[k] = (ap.ares - am.ares) / (2.0 * step)
        end
    end
    return derivatives
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    result = _core(T, rho, x, m, sigma, epsilon, kij)
    result === nothing && return nothing
    result.Z > 0.0 || return nothing

    derivative =
        _composition_derivatives(T, rho, x, m, sigma, epsilon, kij)
    all(isfinite, derivative) || return nothing
    weighted_derivative = _dot(x, derivative)
    common = result.ares + result.Z - 1.0 - weighted_derivative
    return [
        common + derivative[k] - log(result.Z)
        for k in eachindex(x)
    ]
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    step = 1.0e-4 * T
    values = Float64[]
    for multiplier in (-2.0, -1.0, 1.0, 2.0)
        result = _core(
            T + multiplier * step, rho, x, m, sigma, epsilon, kij
        )
        result === nothing && return NaN
        push!(values, result.ares)
    end
    am2, am1, ap1, ap2 = values
    return (am2 - 8.0 * am1 + 8.0 * ap1 - ap2) / (12.0 * step)
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false,
    )
end

function _state_at_density(
    T, rho, x, m, sigma, epsilon, masses, kij
)
    result = _core(T, rho, x, m, sigma, epsilon, kij)
    result === nothing && return _failed_state(length(x))
    result.Z > 0.0 || return _failed_state(length(x))

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    lnphi === nothing && return _failed_state(length(x))

    da_dT = _temperature_derivative(
        T, rho, x, m, sigma, epsilon, kij
    )
    isfinite(da_dT) || return _failed_state(length(x))

    Ares = R_GAS * T * result.ares
    Hres = R_GAS * T * (-T * da_dT + result.Z - 1.0)
    Sres = (Hres - Ares) / T - R_GAS * (result.Z - 1.0)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mean_molar_mass_kg_mol = _dot(x, masses) * 1.0e-3
    mass_density = rho * mean_molar_mass_kg_mol

    converged =
        all(
            isfinite,
            (rho, mass_density, result.Z, Ares, Hres, Sres),
        ) && all(isfinite, lnphi)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=result.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=converged,
    )
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    gibbs = fill(Inf, length(roots))
    for i in eachindex(roots)
        result = _core(T, roots[i], x, m, sigma, epsilon, kij)
        if result !== nothing && result.Z > 0.0
            gibbs[i] =
                result.ares + result.Z - 1.0 - log(result.Z)
        end
    end
    all(isinf, gibbs) && return nothing
    return roots[argmin(gibbs)]
end

function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, K, _ =
        _common_inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    _finite_positive(rho) ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    result = _pressure_at_density(T, rho, xv, mv, sv, ev, K)
    if result === nothing
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false,
        )
    end

    return (
        P_Pa=result.P,
        Z=result.Z,
        Ares_J_mol=R_GAS * T * result.ares,
        converged=all(isfinite, (result.P, result.Z, result.ares)),
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, K, masses =
        _common_inputs(
            T_K, x, m, sigma_A, epsilon_K, kij;
            molar_mass_g_mol=molar_mass_g_mol,
        )

    P_Pa isa Real || throw(ArgumentError("P_Pa must be a real number"))
    P = Float64(P_Pa)
    _finite_positive(P) ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(
            ArgumentError(
                "phase must be \"stable\", \"vapor\", or \"liquid\""
            )
        )

    rho = _select_density(T, P, xv, mv, sv, ev, K, phase_name)
    rho === nothing && return _failed_state(length(xv))
    return _state_at_density(T, rho, xv, mv, sv, ev, masses, K)
end

function _phase_properties(
    T, P, x, m, sigma, epsilon, kij, phase
)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing
    rho = phase === :vapor ? first(roots) : last(roots)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij)
    lnphi === nothing && return nothing
    return (rho=rho, lnphi=lnphi, roots=roots)
end

function _pure_delta(T, P, m, sigma, epsilon)
    x = [1.0]
    K = zeros(1, 1)
    roots = _density_roots(T, P, x, m, sigma, epsilon, K)
    length(roots) >= 2 || return nothing
    rho_v = first(roots)
    rho_l = last(roots)
    rho_l > rho_v * (1.0 + 1.0e-6) || return nothing
    phi_v = _lnphi(T, rho_v, x, m, sigma, epsilon, K)
    phi_l = _lnphi(T, rho_l, x, m, sigma, epsilon, K)
    (phi_v === nothing || phi_l === nothing) && return nothing
    return (
        delta=phi_l[1] - phi_v[1],
        rho_l=rho_l,
        rho_v=rho_v,
    )
end

function _pure_saturation(T, m, sigma, epsilon)
    pressures =
        exp.(collect(range(log(1.0e-2), log(1.0e9), length=240)))
    previous = nothing
    previous_P = NaN

    for P in pressures
        current = _pure_delta(T, P, m, sigma, epsilon)
        if current === nothing
            previous = nothing
            continue
        end

        if abs(current.delta) < 1.0e-8
            return (
                P=P,
                rho_l=current.rho_l,
                rho_v=current.rho_v,
            )
        end

        if previous !== nothing &&
           signbit(previous.delta) != signbit(current.delta)
            ulo = log(previous_P)
            uhi = log(P)
            dlo = previous.delta

            for _ in 1:80
                umid = 0.5 * (ulo + uhi)
                Pmid = exp(umid)
                middle = _pure_delta(T, Pmid, m, sigma, epsilon)
                middle === nothing && break

                if abs(middle.delta) < 1.0e-10 ||
                   (uhi - ulo) < 1.0e-10
                    return (
                        P=Pmid,
                        rho_l=middle.rho_l,
                        rho_v=middle.rho_v,
                    )
                end
                if signbit(dlo) != signbit(middle.delta)
                    uhi = umid
                else
                    ulo = umid
                    dlo = middle.delta
                end
            end

            Pmid = exp(0.5 * (ulo + uhi))
            middle = _pure_delta(T, Pmid, m, sigma, epsilon)
            if middle !== nothing
                return (
                    P=Pmid,
                    rho_l=middle.rho_l,
                    rho_v=middle.rho_v,
                )
            end
        end

        previous = current
        previous_P = P
    end
    return nothing
end

_logistic(value) =
    value >= 0.0 ?
    inv(1.0 + exp(-value)) :
    exp(value) / (1.0 + exp(value))

function _bubble_equations(u, v, T, x, m, sigma, epsilon, kij)
    if !(isfinite(u) && isfinite(v) &&
         log(1.0e-2) <= u <= log(1.0e9))
        return nothing
    end

    P = exp(u)
    y1 = clamp(_logistic(v), 1.0e-12, 1.0 - 1.0e-12)
    y = [y1, 1.0 - y1]

    liquid =
        _phase_properties(T, P, x, m, sigma, epsilon, kij, :liquid)
    vapor =
        _phase_properties(T, P, y, m, sigma, epsilon, kij, :vapor)
    (liquid === nothing || vapor === nothing) && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-4) || return nothing

    residual = (
        log(x[1]) + liquid.lnphi[1] -
        log(y[1]) - vapor.lnphi[1],
        log(x[2]) + liquid.lnphi[2] -
        log(y[2]) - vapor.lnphi[2],
    )
    all(isfinite, residual) || return nothing

    return (
        residual=residual,
        P=P,
        y=y,
        liquid=liquid,
        vapor=vapor,
    )
end

function _bubble_output(equations)
    residual_norm =
        max(abs(equations.residual[1]), abs(equations.residual[2]))
    return (
        P_Pa=equations.P,
        y_vapor=equations.y ./ sum(equations.y),
        rho_liquid_mol_m3=equations.liquid.rho,
        rho_vapor_mol_m3=equations.vapor.rho,
        converged=residual_norm < 2.0e-7,
    )
end

function _newton_bubble(T, x, m, sigma, epsilon, kij)
    sigma_bar = _dot(x, sigma)
    pressure_scale =
        R_GAS * T / (AVOGADRO * 1.0e-30 * sigma_bar^3)
    heuristic = clamp(0.03 * pressure_scale, 1.0, 1.0e8)

    psat = fill(NaN, 2)
    for i in 1:2
        saturation =
            _pure_saturation(T, [m[i]], [sigma[i]], [epsilon[i]])
        if saturation !== nothing
            psat[i] = saturation.P
        end
    end

    estimates = [
        isfinite(psat[i]) ? psat[i] : heuristic
        for i in 1:2
    ]
    P0 = clamp(_dot(x, estimates), 1.0e-2, 1.0e9)
    vapor_weights = x .* estimates
    y10 =
        sum(vapor_weights) > 0.0 ?
        vapor_weights[1] / sum(vapor_weights) :
        x[1]
    y10 = clamp(y10, 1.0e-8, 1.0 - 1.0e-8)

    u = log(P0)
    v = log(y10 / (1.0 - y10))
    step_fd = 1.0e-4

    for _ in 1:50
        base = _bubble_equations(u, v, T, x, m, sigma, epsilon, kij)
        base === nothing && break
        r1, r2 = base.residual
        norm0 = max(abs(r1), abs(r2))
        norm0 < 1.0e-9 && return _bubble_output(base)

        up = _bubble_equations(
            u + step_fd, v, T, x, m, sigma, epsilon, kij
        )
        um = _bubble_equations(
            u - step_fd, v, T, x, m, sigma, epsilon, kij
        )
        vp = _bubble_equations(
            u, v + step_fd, T, x, m, sigma, epsilon, kij
        )
        vm = _bubble_equations(
            u, v - step_fd, T, x, m, sigma, epsilon, kij
        )
        any(item -> item === nothing, (up, um, vp, vm)) && break

        j11 =
            (up.residual[1] - um.residual[1]) / (2.0 * step_fd)
        j21 =
            (up.residual[2] - um.residual[2]) / (2.0 * step_fd)
        j12 =
            (vp.residual[1] - vm.residual[1]) / (2.0 * step_fd)
        j22 =
            (vp.residual[2] - vm.residual[2]) / (2.0 * step_fd)
        determinant = j11 * j22 - j12 * j21
        abs(determinant) > 1.0e-14 || break

        du = (-r1 * j22 + j12 * r2) / determinant
        dv = (-j11 * r2 + r1 * j21) / determinant
        du = clamp(du, -1.5, 1.5)
        dv = clamp(dv, -2.0, 2.0)

        accepted = false
        damping = 1.0
        for _ in 1:14
            trial = _bubble_equations(
                u + damping * du,
                v + damping * dv,
                T, x, m, sigma, epsilon, kij,
            )
            if trial !== nothing
                trial_norm = max(
                    abs(trial.residual[1]),
                    abs(trial.residual[2]),
                )
                if trial_norm < norm0
                    u += damping * du
                    v += damping * dv
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end
        accepted || break
    end

    final = _bubble_equations(u, v, T, x, m, sigma, epsilon, kij)
    if final !== nothing &&
       max(abs(final.residual[1]), abs(final.residual[2])) < 2.0e-7
        return _bubble_output(final)
    end
    return nothing
end

function _bubble_fixedpoint(
    T, P, x, m, sigma, epsilon, kij; initial_y=x
)
    liquid =
        _phase_properties(T, P, x, m, sigma, epsilon, kij, :liquid)
    liquid === nothing && return nothing

    y = clamp.(copy(initial_y), 1.0e-10, 1.0)
    y ./= sum(y)

    converged = false
    for _ in 1:80
        vapor =
            _phase_properties(T, P, y, m, sigma, epsilon, kij, :vapor)
        vapor === nothing && return nothing
        logK = liquid.lnphi .- vapor.lnphi
        weights = x .* exp.(clamp.(logK, -100.0, 100.0))
        total = sum(weights)
        _finite_positive(total) || return nothing
        new_y = weights ./ total

        if maximum(abs.(new_y .- y)) < 1.0e-10
            y = new_y
            converged = true
            break
        end
        y .= 0.5 .* y .+ 0.5 .* new_y
        y ./= sum(y)
    end
    converged || return nothing

    vapor =
        _phase_properties(T, P, y, m, sigma, epsilon, kij, :vapor)
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-4) || return nothing

    logK = liquid.lnphi .- vapor.lnphi
    total = sum(x .* exp.(clamp.(logK, -100.0, 100.0)))
    _finite_positive(total) || return nothing
    return (
        value=log(total),
        P=P,
        y=y,
        liquid=liquid,
        vapor=vapor,
    )
end

function _fallback_bubble(T, x, m, sigma, epsilon, kij)
    sigma_bar = _dot(x, sigma)
    scale = R_GAS * T / (AVOGADRO * 1.0e-30 * sigma_bar^3)
    center = clamp(0.03 * scale, 1.0e-2, 1.0e9)
    global_grid =
        exp.(collect(range(log(1.0e-2), log(1.0e9), length=100)))
    local_grid =
        center .* exp.(collect(range(-4.0, 4.0, length=65)))
    pressure_grid = sort(
        unique(
            filter(
                pressure -> 1.0e-2 <= pressure <= 1.0e9,
                vcat(global_grid, local_grid),
            ),
        ),
    )

    previous = nothing
    for P in pressure_grid
        current = _bubble_fixedpoint(
            T, P, x, m, sigma, epsilon, kij
        )
        if current === nothing
            previous = nothing
            continue
        end

        if abs(current.value) < 2.0e-7
            equations = _bubble_equations(
                log(P),
                log(current.y[1] / current.y[2]),
                T, x, m, sigma, epsilon, kij,
            )
            equations !== nothing && return _bubble_output(equations)
        end

        if previous !== nothing &&
           signbit(previous.value) != signbit(current.value)
            ulo = log(previous.P)
            uhi = log(current.P)
            flo = previous.value
            last_middle = nothing

            for _ in 1:70
                umid = 0.5 * (ulo + uhi)
                middle = _bubble_fixedpoint(
                    T, exp(umid), x, m, sigma, epsilon, kij
                )
                middle === nothing && break
                last_middle = middle

                if abs(middle.value) < 1.0e-9 ||
                   (uhi - ulo) < 1.0e-9
                    equations = _bubble_equations(
                        umid,
                        log(middle.y[1] / middle.y[2]),
                        T, x, m, sigma, epsilon, kij,
                    )
                    equations !== nothing &&
                        return _bubble_output(equations)
                    break
                end

                if signbit(flo) != signbit(middle.value)
                    uhi = umid
                else
                    ulo = umid
                    flo = middle.value
                end
            end

            if last_middle !== nothing
                equations = _bubble_equations(
                    log(last_middle.P),
                    log(last_middle.y[1] / last_middle.y[2]),
                    T, x, m, sigma, epsilon, kij,
                )
                if equations !== nothing &&
                   max(
                       abs(equations.residual[1]),
                       abs(equations.residual[2]),
                   ) < 2.0e-7
                    return _bubble_output(equations)
                end
            end
        end
        previous = current
    end
    return nothing
end

function _failed_bubble()
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, K, _ =
        _common_inputs(
            T_K, x_liquid, m, sigma_A, epsilon_K, kij;
            molar_mass_g_mol=molar_mass_g_mol,
        )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    if x[1] <= 1.0e-12 || x[2] <= 1.0e-12
        index = x[1] > x[2] ? 1 : 2
        saturation = _pure_saturation(
            T, [mv[index]], [sv[index]], [ev[index]]
        )
        saturation === nothing && return _failed_bubble()
        y = zeros(2)
        y[index] = 1.0
        return (
            P_Pa=saturation.P,
            y_vapor=y,
            rho_liquid_mol_m3=saturation.rho_l,
            rho_vapor_mol_m3=saturation.rho_v,
            converged=true,
        )
    end

    result = _newton_bubble(T, x, mv, sv, ev, K)
    result !== nothing && return result

    result = _fallback_bubble(T, x, mv, sv, ev, K)
    result !== nothing && return result
    return _failed_bubble()
end

end