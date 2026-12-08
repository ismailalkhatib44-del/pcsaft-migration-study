module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_MAX = 0.74045

# Gross and Sadowski (2001), Table 1. Columns are a0i, a1i, a2i.
const A_COEFF = [
     0.9105631445   -0.3084016918   -0.0906148351
     0.6361281449    0.1860531159    0.4527842806
     2.6861347891   -2.5030047259    0.5962700728
   -26.547362491    21.419793629    -1.7241829131
    97.759208784   -65.255885330    -4.1302112531
  -159.59154087     83.318680481    13.776631870
    91.297774084   -33.746922930    -8.6728470368
]

# Gross and Sadowski (2001), Table 1. Columns are b0i, b1i, b2i.
const B_COEFF = [
     0.7240946941   -0.5755498075     0.0976883116
     2.2382791861    0.6995095521    -0.2557574982
    -4.0025849485    3.8925673390    -9.1558561530
   -21.003576815   -17.215471648     20.642075974
    26.855641363   192.67226447     -38.804430052
   206.55133841   -161.82646165      93.626774077
  -355.60235612   -165.20769346     -29.666905585
]

function _as_positive_vector(value, name::String, n::Int)
    v = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    length(v) == n || throw(DimensionMismatch("$name must have length $n"))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    all(z -> z > 0.0, v) || throw(ArgumentError("$name values must be positive"))
    return v
end

function _composition(value)
    x = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("composition must be a numeric vector"))
    end
    isempty(x) && throw(ArgumentError("composition cannot be empty"))
    all(isfinite, x) || throw(ArgumentError("composition must contain finite values"))
    all(z -> z >= 0.0, x) ||
        throw(ArgumentError("composition entries cannot be negative"))
    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    return x ./ sx
end

function _interaction_matrix(value, n::Int)
    k = try
        Matrix{Float64}(value)
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end
    size(k) == (n, n) || throw(DimensionMismatch("kij must be an $n by $n matrix"))
    all(isfinite, k) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(k .- transpose(k))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(k))) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))
    return 0.5 .* (k .+ transpose(k))
end

function _validated_inputs(T, x, m, sigma, epsilon, kij)
    Tval = Float64(T)
    isfinite(Tval) && Tval > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    xn = _composition(x)
    n = length(xn)
    mv = _as_positive_vector(m, "m", n)
    sv = _as_positive_vector(sigma, "sigma_A", n)
    ev = _as_positive_vector(epsilon, "epsilon_K", n)
    kv = _interaction_matrix(kij, n)
    return Tval, xn, mv, sv, ev, kv
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _zeta(rho_number_A3, x, m, d)
    prefactor = (pi / 6.0) * rho_number_A3
    z0 = prefactor * sum(x .* m)
    z1 = prefactor * sum(x .* m .* d)
    z2 = prefactor * sum(x .* m .* d.^2)
    z3 = prefactor * sum(x .* m .* d.^3)
    return z0, z1, z2, z3
end

function _hard_sphere_quantities(z0, z1, z2, z3, d)
    z3 > 0.0 || throw(DomainError(z3, "packing fraction must be positive"))
    z3 < ETA_MAX ||
        throw(DomainError(z3, "packing fraction exceeds the supported fluid range"))

    om = 1.0 - z3
    lnom = log1p(-z3)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * lnom
    ) / z0

    zhs = z3 / om +
           3.0 * z1 * z2 / (z0 * om^2) +
           (3.0 - z3) * z2^3 / (z0 * om^3)

    n = length(d)
    gii = Vector{Float64}(undef, n)
    rho_dgii = Vector{Float64}(undef, n)

    for i in 1:n
        q = 0.5 * d[i]
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] = z3 / om^2 +
                      q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                      q^2 * (4.0 * z2^2 / om^3 +
                             6.0 * z2^2 * z3 / om^4)
    end

    return ahs, zhs, gii, rho_dgii
end

function _integrals(eta, mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2

    I1 = 0.0
    I2 = 0.0
    deta_I1 = 0.0
    deta_I2 = 0.0

    eta_power = 1.0
    for j in 0:6
        row = j + 1
        aj = A_COEFF[row, 1] + f1 * A_COEFF[row, 2] +
             f2 * A_COEFF[row, 3]
        bj = B_COEFF[row, 1] + f1 * B_COEFF[row, 2] +
             f2 * B_COEFF[row, 3]

        I1 += aj * eta_power
        I2 += bj * eta_power
        deta_I1 += (j + 1.0) * aj * eta_power
        deta_I2 += (j + 1.0) * bj * eta_power
        eta_power *= eta
    end

    return I1, I2, deta_I1, deta_I2
end

function _dispersion_moments(T, x, m, sigma, epsilon, kij)
    n = length(x)
    e1 = 0.0
    e2 = 0.0

    for i in 1:n
        for j in 1:n
            sigma_ij = 0.5 * (sigma[i] + sigma[j])
            epsilon_ij_over_T =
                sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
            weight = x[i] * x[j] * m[i] * m[j] * sigma_ij^3
            e1 += weight * epsilon_ij_over_T
            e2 += weight * epsilon_ij_over_T^2
        end
    end

    return e1, e2
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    d = _diameters(T, sigma, epsilon)
    rho_number = rho * N_A / ANGSTROM3_PER_M3
    z0, z1, z2, eta = _zeta(rho_number, x, m, d)
    ahs, zhs, gii, rho_dgii =
        _hard_sphere_quantities(z0, z1, z2, eta, d)

    mbar = sum(x .* m)
    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in eachindex(x)
        chain_weight = x[i] * (m[i] - 1.0)
        ahc -= chain_weight * log(gii[i])
        zhc -= chain_weight * rho_dgii[i] / gii[i]
    end

    I1, I2, deta_I1, deta_I2 = _integrals(eta, mbar)
    e1, e2 = _dispersion_moments(T, x, m, sigma, epsilon, kij)

    inv_C1 = 1.0 +
             mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
             (1.0 - mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / inv_C1

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    adisp = -2.0 * pi * rho_number * I1 * e1 -
            pi * rho_number * mbar * C1 * I2 * e2

    zdisp = -2.0 * pi * rho_number * deta_I1 * e1 -
            pi * rho_number * mbar *
            (C1 * deta_I2 + C2 * eta * I2) * e2

    ares = ahc + adisp
    Z = 1.0 + zhc + zdisp
    P = Z * rho * R * T

    return (
        ares=ares,
        Z=Z,
        P=P,
        eta=eta,
        ahc=ahc,
        adisp=adisp,
        zhc=zhc,
        zdisp=zdisp
    )
end

@inline function _ares_only(T, rho, x, m, sigma, epsilon, kij)
    return _core(T, rho, x, m, sigma, epsilon, kij).ares
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-5 * T)
    h = min(h, 0.2 * T)
    fmm = _ares_only(T - 2.0h, rho, x, m, sigma, epsilon, kij)
    fm = _ares_only(T - h, rho, x, m, sigma, epsilon, kij)
    fp = _ares_only(T + h, rho, x, m, sigma, epsilon, kij)
    fpp = _ares_only(T + 2.0h, rho, x, m, sigma, epsilon, kij)
    return (fmm - 8.0 * fm + 8.0 * fp - fpp) / (12.0 * h)
end

function _mu_residual_dimensionless(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    volume = 1.0 / rho
    amounts = copy(x)

    function total_residual_helmholtz(nvec)
        ntotal = sum(nvec)
        ntotal > 0.0 || throw(DomainError(ntotal))
        xlocal = nvec ./ ntotal
        rholocal = ntotal / volume
        return ntotal * _ares_only(
            T, rholocal, xlocal, m, sigma, epsilon, kij
        )
    end

    mu = Vector{Float64}(undef, ncomp)
    for k in 1:ncomp
        nk = amounts[k]
        if nk > 1.0e-7
            h = min(2.0e-5, 0.2 * nk)
            nm2 = copy(amounts)
            nm1 = copy(amounts)
            np1 = copy(amounts)
            np2 = copy(amounts)
            nm2[k] -= 2.0h
            nm1[k] -= h
            np1[k] += h
            np2[k] += 2.0h
            mu[k] = (
                total_residual_helmholtz(nm2) -
                8.0 * total_residual_helmholtz(nm1) +
                8.0 * total_residual_helmholtz(np1) -
                total_residual_helmholtz(np2)
            ) / (12.0 * h)
        else
            h = 2.0e-6
            f0 = total_residual_helmholtz(amounts)
            values = Vector{Float64}(undef, 4)
            for j in 1:4
                np = copy(amounts)
                np[k] += j * h
                values[j] = total_residual_helmholtz(np)
            end
            mu[k] = (
                -25.0 * f0 + 48.0 * values[1] - 36.0 * values[2] +
                16.0 * values[3] - 3.0 * values[4]
            ) / (12.0 * h)
        end
    end

    return mu
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    result = _core(T, rho, x, m, sigma, epsilon, kij)
    result.Z > 0.0 || throw(DomainError(result.Z, "Z must be positive"))
    return _mu_residual_dimensionless(
        T, rho, x, m, sigma, epsilon, kij
    ) .- log(result.Z)
end

function _eta_density_factor(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * (N_A / ANGSTROM3_PER_M3) *
           sum(x .* m .* d.^3)
end

function _bisect_pressure(T, target, x, m, sigma, epsilon, kij, lo, hi)
    flo = _core(T, lo, x, m, sigma, epsilon, kij).P - target
    fhi = _core(T, hi, x, m, sigma, epsilon, kij).P - target

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _core(T, mid, x, m, sigma, epsilon, kij).P - target

        if abs(fm) <= max(1.0e-8 * target, 1.0e-4) ||
           abs(hi - lo) <= 1.0e-11 * max(mid, 1.0)
            return mid
        end

        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end

    return 0.5 * (lo + hi)
end

function _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    factor = _eta_density_factor(T, x, m, sigma, epsilon)
    factor > 0.0 || return Float64[]

    etas = Float64[]
    append!(etas, 10.0 .^ collect(range(-12.0, -3.0; length=100)))
    append!(etas, collect(range(0.001, ETA_MAX; length=600)))
    sort!(etas)
    unique!(etas)

    roots = Float64[]
    have_previous = false
    previous_eta = 0.0
    previous_f = 0.0

    for eta in etas
        rho = eta / factor
        f = try
            _core(T, rho, x, m, sigma, epsilon, kij).P - pressure
        catch
            NaN
        end

        if !isfinite(f)
            have_previous = false
            continue
        end

        if abs(f) <= max(1.0e-9 * pressure, 1.0e-5)
            push!(roots, rho)
        elseif have_previous && signbit(f) != signbit(previous_f)
            lo = previous_eta / factor
            hi = eta / factor
            push!(
                roots,
                _bisect_pressure(
                    T, pressure, x, m, sigma, epsilon, kij, lo, hi
                )
            )
        end

        previous_eta = eta
        previous_f = f
        have_previous = true
    end

    sort!(roots)
    distinct = Float64[]
    for root in roots
        if isempty(distinct) ||
           abs(root - distinct[end]) > 1.0e-7 * max(root, distinct[end], 1.0)
            push!(distinct, root)
        end
    end
    return distinct
end

function _select_density(T, pressure, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, pressure, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best = first(roots)
    best_g = Inf
    for rho in roots
        state = _core(T, rho, x, m, sigma, epsilon, kij)
        if state.Z > 0.0
            gres = state.ares + state.Z - 1.0 - log(state.Z)
            if gres < best_g
                best_g = gres
                best = rho
            end
        end
    end
    return best
end

function _failed_state(n)
    nan = NaN
    return (
        rho_mol_m3=nan,
        rho_mass_kg_m3=nan,
        Z=nan,
        Ares_J_mol=nan,
        Hres_J_mol=nan,
        Sres_J_mol_K=nan,
        lnphi=fill(nan, n),
        phi=fill(nan, n),
        converged=false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature, molar density, and
composition. External units are K, mol/m^3, Pa, and J/mol. `sigma_A` is in
angstrom and `epsilon_K` is epsilon/k_B in kelvin.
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
    T, xn, mv, sv, ev, kv =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and positive"))

    try
        state = _core(T, rho, xn, mv, sv, ev, kv)
        ok = isfinite(state.P) && isfinite(state.Z) &&
             isfinite(state.ares) && state.Z > 0.0
        return (
            P_Pa=state.P,
            Z=state.Z,
            Ares_J_mol=R * T * state.ares,
            converged=ok
        )
    catch err
        if err isa DomainError
            return (
                P_Pa=NaN,
                Z=NaN,
                Ares_J_mol=NaN,
                converged=false
            )
        end
        rethrow()
    end
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous non-associating PC-SAFT state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Residual entropy uses the fixed-volume convention
`Sres = -R*(a_res + T*da_res/dT)` used by the supplied reference values.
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
    T, xn, mv, sv, ev, kv =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    n = length(xn)
    masses = _as_positive_vector(
        molar_mass_g_mol, "molar_mass_g_mol", n
    )

    pressure = Float64(P_Pa)
    isfinite(pressure) && pressure > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = _select_density(
        T, pressure, xn, mv, sv, ev, kv, phase_name
    )
    rho === nothing && return _failed_state(n)

    try
        state = _core(T, rho, xn, mv, sv, ev, kv)
        dadT = _temperature_derivative(T, rho, xn, mv, sv, ev, kv)
        ares = R * T * state.ares
        hres = R * T * (-T * dadT + state.Z - 1.0)
        sres = -R * (state.ares + T * dadT)
        lnphi = _lnphi(T, rho, xn, mv, sv, ev, kv)
        phi = exp.(clamp.(lnphi, -700.0, 700.0))
        mass_density = rho * sum(xn .* masses) / 1000.0

        ok = all(isfinite, lnphi) &&
             all(isfinite, (state.Z, ares, hres, sres, rho)) &&
             state.Z > 0.0

        return (
            rho_mol_m3=rho,
            rho_mass_kg_m3=mass_density,
            Z=state.Z,
            Ares_J_mol=ares,
            Hres_J_mol=hres,
            Sres_J_mol_K=sres,
            lnphi=lnphi,
            phi=phi,
            converged=ok
        )
    catch err
        if err isa DomainError
            return _failed_state(n)
        end
        rethrow()
    end
end

function _phase_data(T, pressure, composition, m, sigma, epsilon, kij, phase)
    rho = _select_density(
        T, pressure, composition, m, sigma, epsilon, kij, phase
    )
    rho === nothing && return nothing

    try
        state = _core(T, rho, composition, m, sigma, epsilon, kij)
        state.Z > 0.0 || return nothing
        lp = _lnphi(T, rho, composition, m, sigma, epsilon, kij)
        all(isfinite, lp) || return nothing
        return (rho=rho, lnphi=lp)
    catch
        return nothing
    end
end

function _initial_vapor_composition(x, m, epsilon, T)
    score = exp.(clamp.(-m .* epsilon ./ T, -100.0, 100.0))
    y = x .* score
    sy = sum(y)
    if !(isfinite(sy) && sy > 0.0)
        return copy(x)
    end
    return y ./ sy
end

function _bubble_at_pressure(T, pressure, x, m, sigma, epsilon, kij)
    liquid = _phase_data(
        T, pressure, x, m, sigma, epsilon, kij, "liquid"
    )
    liquid === nothing && return nothing

    y = _initial_vapor_composition(x, m, epsilon, T)

    for _ in 1:80
        vapor = _phase_data(
            T, pressure, y, m, sigma, epsilon, kij, "vapor"
        )
        vapor === nothing && return nothing

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
        K = exp.(logK)
        S = sum(x .* K)
        isfinite(S) && S > 0.0 || return nothing
        ynew = x .* K ./ S

        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            vapor = _phase_data(
                T, pressure, y, m, sigma, epsilon, kij, "vapor"
            )
            vapor === nothing && return nothing

            logK = clamp.(liquid.lnphi .- vapor.lnphi, -100.0, 100.0)
            K = exp.(logK)
            S = sum(x .* K)
            isfinite(S) && S > 0.0 || return nothing

            # Reject the one-phase/trivial fixed point.
            liquid.rho > 1.01 * vapor.rho || return nothing
            return (
                residual=log(S),
                y=x .* K ./ S,
                rho_liquid=liquid.rho,
                rho_vapor=vapor.rho
            )
        end

        y = 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    return nothing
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

Calculate an isothermal binary bubble point from equality of component
fugacities. The returned vapor composition is normalized.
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
    T, x, mv, sv, ev, kv =
        _validated_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point supports exactly two components"))
    _as_positive_vector(molar_mass_g_mol, "molar_mass_g_mol", 2)

    previous = nothing
    bracket = nothing

    for logP in range(log(0.1), log(1.0e9); length=100)
        pressure = exp(logP)
        result = _bubble_at_pressure(T, pressure, x, mv, sv, ev, kv)

        if result === nothing
            previous = nothing
            continue
        end

        if abs(result.residual) < 1.0e-8
            return (
                P_Pa=pressure,
                y_vapor=result.y ./ sum(result.y),
                rho_liquid_mol_m3=result.rho_liquid,
                rho_vapor_mol_m3=result.rho_vapor,
                converged=true
            )
        end

        if previous !== nothing &&
           signbit(previous.result.residual) != signbit(result.residual)
            bracket = (
                lo=previous.pressure,
                hi=pressure,
                loresult=previous.result,
                hiresult=result
            )
            break
        end

        previous = (pressure=pressure, result=result)
    end

    bracket === nothing && return _failed_bubble()

    lo = bracket.lo
    hi = bracket.hi
    loresult = bracket.loresult
    bestP = abs(loresult.residual) < abs(bracket.hiresult.residual) ? lo : hi
    best = abs(loresult.residual) < abs(bracket.hiresult.residual) ?
           loresult : bracket.hiresult

    for _ in 1:80
        mid = sqrt(lo * hi)
        midresult = _bubble_at_pressure(T, mid, x, mv, sv, ev, kv)
        midresult === nothing && return _failed_bubble()

        if abs(midresult.residual) < abs(best.residual)
            bestP = mid
            best = midresult
        end

        if abs(midresult.residual) < 1.0e-9 ||
           abs(log(hi / lo)) < 1.0e-10
            return (
                P_Pa=mid,
                y_vapor=midresult.y ./ sum(midresult.y),
                rho_liquid_mol_m3=midresult.rho_liquid,
                rho_vapor_mol_m3=midresult.rho_vapor,
                converged=true
            )
        end

        if signbit(loresult.residual) == signbit(midresult.residual)
            lo = mid
            loresult = midresult
        else
            hi = mid
        end
    end

    converged = abs(best.residual) < 1.0e-6
    return (
        P_Pa=bestP,
        y_vapor=best.y ./ sum(best.y),
        rho_liquid_mol_m3=best.rho_liquid,
        rho_vapor_mol_m3=best.rho_vapor,
        converged=converged
    )
end

end