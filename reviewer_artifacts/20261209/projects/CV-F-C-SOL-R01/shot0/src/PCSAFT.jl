module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.74045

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

function _vector(v, name)
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains a non-finite value"))
    return a
end

function _validated_inputs(T, x, m, sigma, epsilon, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T, "temperature must be finite and positive"))

    xv = _vector(x, "composition")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(z -> z >= 0.0, xv) ||
        throw(DomainError(xv, "mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(DomainError(xv, "composition must have positive sum"))
    xv ./= sx
    all(z -> z > 0.0, mv) ||
        throw(DomainError(mv, "segment numbers must be positive"))
    all(z -> z > 0.0, sv) ||
        throw(DomainError(sv, "segment diameters must be positive"))
    all(z -> z > 0.0, ev) ||
        throw(DomainError(ev, "segment energies must be positive"))

    K = Matrix{Float64}(kij)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij contains a non-finite value"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            isapprox(K[i, j], K[j, i]; atol=1.0e-12, rtol=1.0e-10) ||
                throw(ArgumentError("kij must be symmetric"))
            1.0 - K[i, j] > 0.0 ||
                throw(DomainError(K[i, j], "kij must be less than one"))
        end
    end
    return T, xv, mv, sv, ev, K
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = (mbar - 1.0) * (mbar - 2.0) / (mbar * mbar)
    a = Vector{Float64}(undef, 7)
    b = similar(a)
    for k in 1:7
        a[k] = A0[k] + q1 * A1[k] + q2 * A2[k]
        b[k] = B0[k] + q1 * B1[k] + q2 * B2[k]
    end
    return a, b
end

function _moments(rhon, x, m, d)
    c = (pi / 6.0) * rhon
    xi0 = c * sum(x .* m)
    xi1 = c * sum(x .* m .* d)
    xi2 = c * sum(x .* m .* d.^2)
    xi3 = c * sum(x .* m .* d.^3)
    return xi0, xi1, xi2, xi3
end

function _g_hs(di, dj, xi2, eta)
    om = 1.0 - eta
    q = di * dj / (di + dj)
    return inv(om) + 3.0 * q * xi2 / om^2 +
           2.0 * q^2 * xi2^2 / om^3
end

function _ares_core(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || throw(DomainError(rho, "molar density must be positive"))
    rhon = rho * N_A / 1.0e30
    d = _diameters(T, sigma, epsilon)
    xi0, xi1, xi2, eta = _moments(rhon, x, m, d)
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical limit"))

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (eta * om^2) +
        (xi2^3 / eta^2 - xi0) * log1p(-eta)
    ) / xi0

    chain = 0.0
    for i in eachindex(x)
        gii = _g_hs(d[i], d[i], xi2, eta)
        chain += x[i] * (m[i] - 1.0) * log(gii)
    end
    ahc = mbar * ahs - chain

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    eta_power = 1.0
    for k in 1:7
        I1 += acoef[k] * eta_power
        I2 += bcoef[k] * eta_power
        eta_power *= eta
    end

    mix1 = 0.0
    mix2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) *
                      (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsilonij_T
        mix2 += weight * epsilonij_T^2
    end

    c1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = inv(c1den)

    adisp = -2.0 * pi * rhon * I1 * mix1 -
            pi * rhon * mbar * C1 * I2 * mix2
    return ahc + adisp
end

function _thermo_core(T, rho, x, m, sigma, epsilon, kij)
    rhon = rho * N_A / 1.0e30
    d = _diameters(T, sigma, epsilon)
    xi0, xi1, xi2, eta = _moments(rhon, x, m, d)
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical limit"))

    om = 1.0 - eta
    mbar = sum(x .* m)
    ares = _ares_core(T, rho, x, m, sigma, epsilon, kij)

    zhs = eta / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          xi2^3 * (3.0 - eta) / (xi0 * om^3)

    chain_z = 0.0
    for i in eachindex(x)
        q = d[i] / 2.0
        gii = _g_hs(d[i], d[i], xi2, eta)
        rhodg = eta / om^2 +
                q * (3.0 * xi2 / om^2 +
                     6.0 * xi2 * eta / om^3) +
                q^2 * (4.0 * xi2^2 / om^3 +
                       6.0 * xi2^2 * eta / om^4)
        chain_z += x[i] * (m[i] - 1.0) * rhodg / gii
    end
    zhc = mbar * zhs - chain_z

    acoef, bcoef = _coefficients(mbar)
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    eta_power = 1.0
    for k in 1:7
        j = k - 1
        I2 += bcoef[k] * eta_power
        d_eta_I1 += acoef[k] * (j + 1.0) * eta_power
        d_eta_I2 += bcoef[k] * (j + 1.0) * eta_power
        eta_power *= eta
    end

    mix1 = 0.0
    mix2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) *
                      (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * epsilonij_T
        mix2 += weight * epsilonij_T^2
    end

    c1den = 1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta) * (2.0 - eta))^2
    C1 = inv(c1den)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    zdisp = -2.0 * pi * rhon * d_eta_I1 * mix1 -
        pi * rhon * mbar *
        (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    Z = 1.0 + zhc + zdisp
    P = rho * R * T * Z
    return ares, Z, P, eta
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A,
                           epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(rho, "molar density must be finite and positive"))

    ares, Z, P, eta = _thermo_core(T, rho, xv, mv, sv, ev, K)
    ok = all(isfinite, (ares, Z, P, eta))
    return (
        P_Pa=P,
        Z=Z,
        Ares_J_mol=R * T * ares,
        converged=ok
    )
end

function _pressure_residual(rho, T, Ptarget, x, m, sigma, epsilon, kij)
    try
        return _thermo_core(T, rho, x, m, sigma, epsilon, kij)[3] - Ptarget
    catch
        return NaN
    end
end

function _bisect_density(lo, hi, flo, fhi, T, P, x, m, sigma, epsilon, kij)
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_residual(mid, T, P, x, m, sigma, epsilon, kij)
        isfinite(fm) || return NaN
        if abs(fm) <= max(1.0e-8 * P, 1.0e-4) ||
           abs(hi - lo) <= 2.0e-11 * max(mid, 1.0)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return 0.5 * (lo + hi)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    d = _diameters(T, sigma, epsilon)
    segment_volume = sum(x .* m .* d.^3)
    rhomax = ETA_MAX * 6.0 / (pi * segment_volume) * 1.0e30 / N_A
    rideal = P / (R * T)
    lo = max(1.0e-12, min(rideal * 1.0e-7, rhomax * 1.0e-12))
    hi = rhomax * (1.0 - 1.0e-10)
    hi > lo || return Float64[]

    logs = range(log(lo), log(hi); length=650)
    roots = Float64[]
    previous_rho = exp(first(logs))
    previous_f = _pressure_residual(
        previous_rho, T, P, x, m, sigma, epsilon, kij
    )

    for q in Iterators.drop(logs, 1)
        rho = exp(q)
        f = _pressure_residual(rho, T, P, x, m, sigma, epsilon, kij)
        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif signbit(f) != signbit(previous_f)
                root = _bisect_density(
                    previous_rho, rho, previous_f, f,
                    T, P, x, m, sigma, epsilon, kij
                )
                if isfinite(root) &&
                   all(abs(root - r) > 1.0e-7 * max(root, r) for r in roots)
                    push!(roots, root)
                end
            end
        end
        previous_rho, previous_f = rho, f
    end
    sort!(roots)
    return roots
end

function _select_density(roots, phase, T, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    elseif phase == "stable"
        best = first(roots)
        bestg = Inf
        for rho in roots
            ares, Z = _thermo_core(T, rho, x, m, sigma, epsilon, kij)
            if Z > 0.0
                gres = ares + Z - 1.0 - log(Z)
                if gres < bestg
                    bestg, best = gres, rho
                end
            end
        end
        return best
    end
    throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
end

function _temperature_log_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = 2.0e-5
    fm2 = _ares_core(T * exp(-2.0h), rho, x, m, sigma, epsilon, kij)
    fm1 = _ares_core(T * exp(-h), rho, x, m, sigma, epsilon, kij)
    fp1 = _ares_core(T * exp(h), rho, x, m, sigma, epsilon, kij)
    fp2 = _ares_core(T * exp(2.0h), rho, x, m, sigma, epsilon, kij)
    return (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0h)
end

function _molecular_chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    n = length(x)
    mu = Vector{Float64}(undef, n)

    function extensive_residual(component, delta)
        amounts = copy(x)
        amounts[component] += delta
        nt = sum(amounts)
        nt > 0.0 && amounts[component] >= 0.0 || return NaN
        xp = amounts ./ nt
        return nt * _ares_core(
            T, rho * nt, xp, m, sigma, epsilon, kij
        )
    end

    for i in 1:n
        if x[i] > 1.0e-5
            h = min(2.0e-5, 0.2 * x[i])
            fm2 = extensive_residual(i, -2.0h)
            fm1 = extensive_residual(i, -h)
            fp1 = extensive_residual(i, h)
            fp2 = extensive_residual(i, 2.0h)
            mu[i] = (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0h)
        else
            h = 1.0e-6
            f0 = extensive_residual(i, 0.0)
            f1 = extensive_residual(i, h)
            f2 = extensive_residual(i, 2.0h)
            f3 = extensive_residual(i, 3.0h)
            f4 = extensive_residual(i, 4.0h)
            mu[i] = (-25.0 * f0 + 48.0 * f1 - 36.0 * f2 +
                     16.0 * f3 - 3.0 * f4) / (12.0h)
        end
    end
    return mu
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    _, Z = _thermo_core(T, rho, x, m, sigma, epsilon, kij)
    Z > 0.0 || return fill(NaN, length(x))
    return _molecular_chemical_potentials(
        T, rho, x, m, sigma, epsilon, kij
    ) .- log(Z)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K =
        _validated_inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(P, "pressure must be finite and positive"))

    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == length(xv) ||
        throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))
    all(z -> z > 0.0, masses) ||
        throw(DomainError(masses, "molar masses must be positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    roots = _density_roots(T, P, xv, mv, sv, ev, K)
    rho = _select_density(roots, ph, T, xv, mv, sv, ev, K)
    if !isfinite(rho)
        return (
            rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xv)), converged=false
        )
    end

    ares, Z, Pcalc = _thermo_core(T, rho, xv, mv, sv, ev, K)
    dlogT = _temperature_log_derivative(T, rho, xv, mv, sv, ev, K)
    hres = R * T * (-dlogT + Z - 1.0)
    # Residual entropy uses the same-(T,V) ideal-gas reference convention.
    sres = -R * (dlogT + ares)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K)
    ok = all(isfinite, (rho, Z, ares, hres, sres, Pcalc)) &&
         all(isfinite, lnphi) &&
         abs(Pcalc - P) <= max(2.0e-7 * P, 0.1)

    return (
        rho_mol_m3=rho,
        Z=Z,
        Ares_J_mol=R * T * ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        converged=ok
    )
end

function _bubble_objective(T, P, xl, m, sigma, epsilon, kij; y0=xl)
    roots_l = _density_roots(T, P, xl, m, sigma, epsilon, kij)
    isempty(roots_l) && return nothing
    rhol = last(roots_l)
    rhol > 1.5 * P / (R * T) || return nothing
    lphil = _lnphi(T, rhol, xl, m, sigma, epsilon, kij)
    all(isfinite, lphil) || return nothing

    y = max.(Float64.(y0), 1.0e-12)
    y ./= sum(y)
    rhov = NaN
    logS = NaN

    for _ in 1:80
        roots_v = _density_roots(T, P, y, m, sigma, epsilon, kij)
        isempty(roots_v) && return nothing
        rhov = first(roots_v)
        lphiv = _lnphi(T, rhov, y, m, sigma, epsilon, kij)
        all(isfinite, lphiv) || return nothing

        logs = log.(max.(xl, 1.0e-300)) .+ lphil .- lphiv
        shift = maximum(logs)
        weights = exp.(logs .- shift)
        sw = sum(weights)
        isfinite(sw) && sw > 0.0 || return nothing
        logS = shift + log(sw)
        ynew = weights ./ sw

        if maximum(abs.(ynew .- y)) < 2.0e-9
            y = ynew
            roots_v = _density_roots(T, P, y, m, sigma, epsilon, kij)
            isempty(roots_v) && return nothing
            rhov = first(roots_v)
            lphiv = _lnphi(T, rhov, y, m, sigma, epsilon, kij)
            logs = log.(max.(xl, 1.0e-300)) .+ lphil .- lphiv
            shift = maximum(logs)
            logS = shift + log(sum(exp.(logs .- shift)))
            break
        end
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    isfinite(logS) && isfinite(rhov) || return nothing
    rhol > 1.02 * rhov || return nothing
    return (f=logS, y=y, rhol=rhol, rhov=rhov)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xl, mv, sv, ev, K =
        _validated_inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xl) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    masses = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(masses) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must have length two"))
    all(z -> z > 0.0, masses) ||
        throw(DomainError(masses, "molar masses must be positive"))

    qgrid = range(log(0.1), log(2.0e9); length=120)
    previous = nothing
    bracket = nothing
    yguess = copy(xl)

    for q in qgrid
        P = exp(q)
        result = _bubble_objective(
            T, P, xl, mv, sv, ev, K; y0=yguess
        )
        if result !== nothing
            yguess = result.y
            if previous !== nothing &&
               signbit(result.f) != signbit(previous.result.f)
                bracket = (previous.q, q, previous.result, result)
                break
            end
            previous = (q=q, result=result)
        else
            previous = nothing
            yguess = copy(xl)
        end
    end

    if bracket === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    qlo, qhi, rlo, rhi = bracket
    final = abs(rlo.f) < abs(rhi.f) ? rlo : rhi
    for _ in 1:70
        qmid = 0.5 * (qlo + qhi)
        trial = _bubble_objective(
            T, exp(qmid), xl, mv, sv, ev, K; y0=final.y
        )
        trial === nothing && break
        final = trial
        if abs(trial.f) < 2.0e-9 || abs(qhi - qlo) < 2.0e-10
            qlo = qhi = qmid
            break
        elseif signbit(trial.f) == signbit(rlo.f)
            qlo, rlo = qmid, trial
        else
            qhi, rhi = qmid, trial
        end
    end

    qfinal = 0.5 * (qlo + qhi)
    checked = _bubble_objective(
        T, exp(qfinal), xl, mv, sv, ev, K; y0=final.y
    )
    checked === nothing && (checked = final)
    ok = checked !== nothing && abs(checked.f) < 2.0e-6 &&
         all(isfinite, checked.y) &&
         isfinite(checked.rhol) && isfinite(checked.rhov)

    return (
        P_Pa=ok ? exp(qfinal) : NaN,
        y_vapor=ok ? checked.y ./ sum(checked.y) : fill(NaN, 2),
        rho_liquid_mol_m3=ok ? checked.rhol : NaN,
        rho_vapor_mol_m3=ok ? checked.rhov : NaN,
        converged=ok
    )
end

end