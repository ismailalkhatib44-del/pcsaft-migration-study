module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74045

const A0 = (
     0.9105631445,   0.6361281449,   2.6861347891,
   -26.547362491,   97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,  -2.5030047259,
    21.419793629,  -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,   0.5962700728,
    -1.7241829131,  -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,  -4.0025849485,
   -21.003576815,   26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,   3.8925673390,
   -17.215471648,  192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,  -9.1558561530,
    20.642075974,  -38.804430052,   93.626774077,
   -29.666905585
)

function _normalized(v, name::AbstractString)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    any(a .< 0.0) && throw(ArgumentError("$name must be nonnegative"))
    s = sum(a)
    s > 0.0 || throw(ArgumentError("$name must have a positive sum"))
    return a ./ s
end

function _parameters(T, x, m, sigma_A, epsilon_K, kij)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive and finite"))
    xx = _normalized(x, "composition")
    n = length(xx)
    1 <= n <= 2 || throw(ArgumentError("this implementation supports one or two components"))

    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    length(mm) == n || throw(DimensionMismatch("m and composition lengths differ"))
    length(ss) == n || throw(DimensionMismatch("sigma_A and composition lengths differ"))
    length(ee) == n || throw(DimensionMismatch("epsilon_K and composition lengths differ"))

    for (name, values) in (("m", mm), ("sigma_A", ss), ("epsilon_K", ee))
        all(isfinite, values) || throw(ArgumentError("$name contains a non-finite value"))
        all(values .> 0.0) || throw(ArgumentError("$name values must be positive"))
    end

    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an $n by $n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij contains a non-finite value"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.([kk[i, i] for i in 1:n])) <= 1.0e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return xx, mm, ss, ee, kk
end

function _validate_molar_mass(molar_mass_g_mol, n)
    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == n || throw(DimensionMismatch(
        "molar_mass_g_mol and composition lengths differ"
    ))
    all(isfinite, mw) || throw(ArgumentError("molar masses contain a non-finite value"))
    all(mw .> 0.0) || throw(ArgumentError("molar masses must be positive"))
    return mw
end

@inline function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficient_vectors(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return a, b
end

@inline function _poly7(c, eta)
    value = c[7]
    @inbounds for i in 6:-1:1
        value = muladd(value, eta, c[i])
    end
    return value
end

"""
Dimensionless residual Helmholtz energy Ares/(nRT).

`rho` is molecular-chain molar density in mol/m^3. Segment lengths are in
angstrom internally; `rho_number` is therefore converted to molecules/A^3.
"""
function _alpha_res(T, rho, x, m, sigma, epsilon, kij)
    rho >= 0.0 || throw(ArgumentError("density must be nonnegative"))
    rho == 0.0 && return 0.0

    d = _diameters(T, sigma, epsilon)
    rho_number = rho * N_A / ANGSTROM3_PER_M3
    c = (pi / 6.0) * rho_number

    M0 = sum(x .* m)
    M1 = sum(x .* m .* d)
    M2 = sum(x .* m .* d.^2)
    M3 = sum(x .* m .* d.^3)
    eta = c * M3

    (isfinite(eta) && 0.0 < eta < 0.999999) ||
        throw(DomainError(eta, "packing fraction lies outside the EOS domain"))

    one_minus = 1.0 - eta
    xi2 = c * M2

    # Algebraically equivalent to eq. A.6, arranged to avoid cancellation
    # and division by tiny density moments in the dilute limit.
    hs1 = 3.0 * c * M1 * M2 / (M0 * one_minus)
    hs2 = c * M2^3 / (M0 * M3 * one_minus^2)
    shape = M2^3 / (M0 * M3^2)
    alpha_hs = hs1 + hs2 + (shape - 1.0) * log1p(-eta)

    alpha_hc = M0 * alpha_hs
    @inbounds for i in eachindex(x)
        halfd = 0.5 * d[i]
        gii = 1.0 / one_minus +
              halfd * 3.0 * xi2 / one_minus^2 +
              halfd^2 * 2.0 * xi2^2 / one_minus^3
        (gii > 0.0 && isfinite(gii)) ||
            throw(DomainError(gii, "invalid hard-sphere contact value"))
        alpha_hc -= x[i] * (m[i] - 1.0) * log(gii)
    end

    mbar = M0
    ac, bc = _coefficient_vectors(mbar)
    I1 = _poly7(ac, eta)
    I2 = _poly7(bc, eta)

    s1 = 0.0
    s2 = 0.0
    n = length(x)
    @inbounds for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        s1 += weight * epsilonij_T
        s2 += weight * epsilonij_T^2
    end

    num = 20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4
    C1inv = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / one_minus^4 +
            (1.0 - mbar) * num / ((one_minus * (2.0 - eta))^2)
    (isfinite(C1inv) && abs(C1inv) > eps(Float64)) ||
        throw(DomainError(C1inv, "invalid PC-SAFT compressibility correction"))
    C1 = inv(C1inv)

    alpha_disp = -2.0 * pi * rho_number * I1 * s1 -
                 pi * rho_number * mbar * C1 * I2 * s2
    return alpha_hc + alpha_disp
end

function _eta(T, rho, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    return (pi / 6.0) * rho * N_A / ANGSTROM3_PER_M3 *
           sum(x .* m .* d.^3)
end

function _zfactor(T, rho, x, m, sigma, epsilon, kij)
    rho == 0.0 && return 1.0
    h = 1.0e-4
    a_m2 = _alpha_res(T, rho * (1.0 - 2.0h), x, m, sigma, epsilon, kij)
    a_m1 = _alpha_res(T, rho * (1.0 - h), x, m, sigma, epsilon, kij)
    a_p1 = _alpha_res(T, rho * (1.0 + h), x, m, sigma, epsilon, kij)
    a_p2 = _alpha_res(T, rho * (1.0 + 2.0h), x, m, sigma, epsilon, kij)
    rho_da_drho = (a_m2 - 8.0a_m1 + 8.0a_p1 - a_p2) / (12.0h)
    return 1.0 + rho_da_drho
end

@inline function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    Z = _zfactor(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, Z
end

function _temperature_q(T, rho, x, m, sigma, epsilon, kij)
    h = 1.0e-4
    a_m2 = _alpha_res(T * (1.0 - 2.0h), rho, x, m, sigma, epsilon, kij)
    a_m1 = _alpha_res(T * (1.0 - h), rho, x, m, sigma, epsilon, kij)
    a_p1 = _alpha_res(T * (1.0 + h), rho, x, m, sigma, epsilon, kij)
    a_p2 = _alpha_res(T * (1.0 + 2.0h), rho, x, m, sigma, epsilon, kij)
    # q = -T*(partial alpha/partial T)_rho,x
    return -(a_m2 - 8.0a_m1 + 8.0a_p1 - a_p2) / (12.0h)
end

function _total_reduced_helmholtz(T, nvec, volume, m, sigma, epsilon, kij)
    ntotal = sum(nvec)
    ntotal > 0.0 || throw(ArgumentError("total amount must be positive"))
    xx = nvec ./ ntotal
    rho = ntotal / volume
    return ntotal * _alpha_res(T, rho, xx, m, sigma, epsilon, kij)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    n = length(x)
    volume = 1.0 / rho
    base = copy(x)
    result = Vector{Float64}(undef, n)
    h = 1.0e-5

    @inbounds for k in 1:n
        if base[k] > 2.1h
            n_m2 = copy(base); n_m2[k] -= 2.0h
            n_m1 = copy(base); n_m1[k] -= h
            n_p1 = copy(base); n_p1[k] += h
            n_p2 = copy(base); n_p2[k] += 2.0h
            f_m2 = _total_reduced_helmholtz(T, n_m2, volume, m, sigma, epsilon, kij)
            f_m1 = _total_reduced_helmholtz(T, n_m1, volume, m, sigma, epsilon, kij)
            f_p1 = _total_reduced_helmholtz(T, n_p1, volume, m, sigma, epsilon, kij)
            f_p2 = _total_reduced_helmholtz(T, n_p2, volume, m, sigma, epsilon, kij)
            mu_res = (f_m2 - 8.0f_m1 + 8.0f_p1 - f_p2) / (12.0h)
        else
            n_1 = copy(base); n_1[k] += h
            n_2 = copy(base); n_2[k] += 2.0h
            f_0 = _total_reduced_helmholtz(T, base, volume, m, sigma, epsilon, kij)
            f_1 = _total_reduced_helmholtz(T, n_1, volume, m, sigma, epsilon, kij)
            f_2 = _total_reduced_helmholtz(T, n_2, volume, m, sigma, epsilon, kij)
            mu_res = (-3.0f_0 + 4.0f_1 - f_2) / (2.0h)
        end
        result[k] = mu_res - log(Z)
    end
    return result
end

function _maximum_density(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    factor = (pi / 6.0) * N_A / ANGSTROM3_PER_M3 *
             sum(x .* m .* d.^3)
    return ETA_LIMIT / factor
end

function _bisect_density(T, target_P, lo, hi, x, m, sigma, epsilon, kij)
    flo = first(_pressure_raw(T, lo, x, m, sigma, epsilon, kij)) - target_P
    fhi = first(_pressure_raw(T, hi, x, m, sigma, epsilon, kij)) - target_P

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fmid = first(_pressure_raw(T, mid, x, m, sigma, epsilon, kij)) - target_P
        if abs(fmid) <= max(1.0e-8 * target_P, 1.0e-4) ||
           (hi - lo) <= 1.0e-11 * max(mid, 1.0)
            return mid
        end
        if signbit(flo) == signbit(fmid)
            lo = mid
            flo = fmid
        else
            hi = mid
            fhi = fmid
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    ideal = target_P / (R * T)
    rho_min = max(ideal * 1.0e-9, 1.0e-10)
    rho_max = 0.9999 * _maximum_density(T, x, m, sigma, epsilon)
    rho_min < rho_max || return Float64[]

    nscan = 420
    lmin = log(rho_min)
    lmax = log(rho_max)
    roots = Float64[]

    previous_rho = rho_min
    previous_f = first(_pressure_raw(
        T, previous_rho, x, m, sigma, epsilon, kij
    )) - target_P

    for q in 1:nscan
        rho = exp(lmin + (lmax - lmin) * q / nscan)
        f = try
            first(_pressure_raw(T, rho, x, m, sigma, epsilon, kij)) - target_P
        catch
            NaN
        end

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif signbit(previous_f) != signbit(f)
                root = _bisect_density(
                    T, target_P, previous_rho, rho, x, m, sigma, epsilon, kij
                )
                if isempty(roots) || abs(root - roots[end]) >
                   1.0e-7 * max(root, roots[end], 1.0)
                    push!(roots, root)
                end
            end
        end
        previous_rho = rho
        previous_f = f
    end
    return roots
end

function _select_density(T, P, roots, x, m, sigma, epsilon, kij, phase)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    best_g = Inf
    for rho in roots
        alpha = _alpha_res(T, rho, x, m, sigma, epsilon, kij)
        _, Z = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
        # Composition-dependent ideal terms are identical among these roots.
        reduced_g = log(rho) + alpha + Z - 1.0
        if reduced_g < best_g
            best_g = reduced_g
            best = rho
        end
    end
    return best
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
K, mol/m^3, Pa, and J/mol. `sigma_A` is in angstrom and `epsilon_K` is
epsilon/k in kelvin.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))
    xx, mm, ss, ee, kk = _parameters(T, x, m, sigma_A, epsilon_K, kij)

    eta = _eta(T, rho, xx, mm, ss, ee)
    if !(isfinite(eta) && eta < ETA_LIMIT)
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )
    end

    alpha = _alpha_res(T, rho, xx, mm, ss, ee, kk)
    P, Z = _pressure_raw(T, rho, xx, mm, ss, ee, kk)
    ok = isfinite(P) && isfinite(Z) && P > 0.0
    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = R * T * alpha,
        converged = ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Residual entropy follows the constant-density
residual convention, `Sres = -R*(alpha + T*dalpha/dT)`.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))
    xx, mm, ss, ee, kk = _parameters(T, x, m, sigma_A, epsilon_K, kij)
    _validate_molar_mass(molar_mass_g_mol, length(xx))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P, xx, mm, ss, ee, kk)
    rho = _select_density(T, P, roots, xx, mm, ss, ee, kk, ph)

    if !isfinite(rho)
        return (
            rho_mol_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = fill(NaN, length(xx)),
            converged = false
        )
    end

    alpha = _alpha_res(T, rho, xx, mm, ss, ee, kk)
    Pcalc, Z = _pressure_raw(T, rho, xx, mm, ss, ee, kk)
    q = _temperature_q(T, rho, xx, mm, ss, ee, kk)
    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk, Z)

    Ares = R * T * alpha
    Hres = R * T * (q + Z - 1.0)
    Sres = R * (q - alpha)
    relative_error = abs(Pcalc - P) / P

    ok = isfinite(Z) && Z > 0.0 &&
         all(isfinite, lnphi) &&
         all(isfinite, (Ares, Hres, Sres)) &&
         relative_error <= 2.0e-7

    return (
        rho_mol_m3 = rho,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        converged = ok
    )
end

function _phase_data(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    rho = _select_density(T, P, roots, x, m, sigma, epsilon, kij, phase)
    isfinite(rho) || return nothing
    _, Z = _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    isfinite(Z) && Z > 0.0 || return nothing
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    all(isfinite, lp) || return nothing
    return (rho = rho, Z = Z, lnphi = lp, roots = roots)
end

@inline function _logsumexp2(a, b)
    c = max(a, b)
    return c + log(exp(a - c) + exp(b - c))
end

function _bubble_residual(T, P, x, initial_y, m, sigma, epsilon, kij)
    liquid = _phase_data(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = copy(initial_y)
    logS = NaN
    vapor = nothing
    converged_y = false

    for _ in 1:100
        vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        liquid.rho > vapor.rho * 1.0001 || return nothing

        logw1 = log(x[1]) + liquid.lnphi[1] - vapor.lnphi[1]
        logw2 = log(x[2]) + liquid.lnphi[2] - vapor.lnphi[2]
        logS = _logsumexp2(logw1, logw2)
        ynew = [exp(logw1 - logS), exp(logw2 - logS)]

        change = maximum(abs.(ynew .- y))
        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
        if change < 2.0e-9
            y .= ynew
            converged_y = true
            break
        end
    end

    converged_y || return nothing

    vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * 1.0001 || return nothing
    logw1 = log(x[1]) + liquid.lnphi[1] - vapor.lnphi[1]
    logw2 = log(x[2]) + liquid.lnphi[2] - vapor.lnphi[2]
    logS = _logsumexp2(logw1, logw2)
    y = [exp(logw1 - logS), exp(logw2 - logS)]

    return (
        residual = logS,
        y = y,
        rho_liquid = liquid.rho,
        rho_vapor = vapor.rho
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. A two-phase result is returned only when distinct vapor and
liquid density roots are present.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    xx, mm, ss, ee, kk = _parameters(
        T, x_liquid, m, sigma_A, epsilon_K, kij
    )
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    all(xx .> 0.0) ||
        throw(ArgumentError("binary bubble-point mole fractions must be positive"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    # Search a broad pressure interval and retain the first physical
    # two-phase sign change of sum(x_i K_i)-1.
    logPmin = log(1.0)
    logPmax = log(2.0e9)
    nscan = 120
    yguess = copy(xx)
    previous = nothing
    bracket = nothing

    for q in 0:nscan
        lp = logPmin + (logPmax - logPmin) * q / nscan
        P = exp(lp)
        value = try
            _bubble_residual(T, P, xx, yguess, mm, ss, ee, kk)
        catch
            nothing
        end
        value === nothing && continue
        yguess = value.y

        if abs(value.residual) < 1.0e-8
            return (
                P_Pa = P,
                y_vapor = value.y,
                rho_liquid_mol_m3 = value.rho_liquid,
                rho_vapor_mol_m3 = value.rho_vapor,
                converged = true
            )
        end

        if previous !== nothing &&
           signbit(previous.value.residual) != signbit(value.residual)
            bracket = (previous.lp, lp, previous.value, value)
            break
        end
        previous = (lp = lp, value = value)
    end

    if bracket === nothing
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    lo, hi, vlo, vhi = bracket
    final_value = abs(vlo.residual) < abs(vhi.residual) ? vlo : vhi
    final_lp = abs(vlo.residual) < abs(vhi.residual) ? lo : hi

    for _ in 1:75
        mid = 0.5 * (lo + hi)
        Pmid = exp(mid)
        ystart = 0.5 .* (vlo.y .+ vhi.y)
        vmid = try
            _bubble_residual(T, Pmid, xx, ystart, mm, ss, ee, kk)
        catch
            nothing
        end
        vmid === nothing && break

        final_value = vmid
        final_lp = mid
        if abs(vmid.residual) < 2.0e-8 || hi - lo < 2.0e-10
            break
        end

        if signbit(vlo.residual) == signbit(vmid.residual)
            lo = mid
            vlo = vmid
        else
            hi = mid
            vhi = vmid
        end
    end

    ok = final_value !== nothing &&
         abs(final_value.residual) < 2.0e-6 &&
         final_value.rho_liquid > final_value.rho_vapor

    return (
        P_Pa = exp(final_lp),
        y_vapor = final_value.y ./ sum(final_value.y),
        rho_liquid_mol_m3 = final_value.rho_liquid,
        rho_vapor_mol_m3 = final_value.rho_vapor,
        converged = ok
    )
end

end # module