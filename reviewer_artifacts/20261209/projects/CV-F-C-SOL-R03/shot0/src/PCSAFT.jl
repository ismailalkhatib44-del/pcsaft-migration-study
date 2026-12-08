module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const ACOEFF = Float64[
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEFF = Float64[
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _prepare(T, x, m, sigma, epsilon, kij; masses=nothing)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    n = length(xx)

    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("x, m, sigma_A, and epsilon_K must have equal lengths"))
    all(isfinite, xx) && all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("composition must have a positive sum"))
    xx ./= sx

    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(isfinite, ee) && all(v -> v > 0.0, ee) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))

    ndims(kij) == 2 ||
        throw(DimensionMismatch("kij must be a matrix"))
    kk = Matrix{Float64}(kij)
    size(kk) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, kk) ||
        throw(ArgumentError("kij entries must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kk))) <= 1.0e-12 ||
        throw(ArgumentError("the diagonal of kij must be zero"))

    massvec = nothing
    if masses !== nothing
        massvec = Float64.(collect(masses))
        length(massvec) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have one value per component"))
        all(isfinite, massvec) && all(v -> v > 0.0, massvec) ||
            throw(ArgumentError("molar masses must be finite and positive"))
    end

    return T, xx, mm, ss, ee, kk, massvec
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _coefficients(mbar)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    for j in 1:7
        a[j] = ACOEFF[j, 1] + q1 * ACOEFF[j, 2] + q2 * ACOEFF[j, 3]
        b[j] = BCOEFF[j, 1] + q1 * BCOEFF[j, 2] + q2 * BCOEFF[j, 3]
    end
    return a, b
end

"""
Internal PC-SAFT residual Helmholtz energy and compressibility calculation.

`rho` is molar density in mol/m^3. The returned Helmholtz energy is
dimensionless, Ares/(nRT). The composition is intentionally not normalized
inside this routine so that unconstrained composition derivatives can be
taken according to the Gross-Sadowski chemical-potential expression.
"""
function _ares_z(T, rho, x, m, sigma, epsilon, kij)
    rho > 0.0 || return 0.0, 1.0, 0.0

    d = _diameters(T, sigma, epsilon)
    rho_A3 = rho * N_A * 1.0e-30
    prefactor = (pi / 6.0) * rho_A3

    zeta0 = prefactor * sum(x .* m)
    zeta1 = prefactor * sum(x .* m .* d)
    zeta2 = prefactor * sum(x .* m .* d.^2)
    zeta3 = prefactor * sum(x .* m .* d.^3)
    eta = zeta3

    if !(isfinite(eta) && eta > 0.0 && eta < 0.999)
        return NaN, NaN, eta
    end

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (
        3.0 * zeta1 * zeta2 / om +
        zeta2^3 / (eta * om^2) +
        (zeta2^3 / eta^2 - zeta0) * log(om)
    ) / zeta0

    ahc = mbar * ahs
    chain_sum = 0.0
    chain_z = 0.0

    for i in eachindex(x)
        q = d[i] / 2.0
        gii = 1.0 / om +
              q * 3.0 * zeta2 / om^2 +
              q^2 * 2.0 * zeta2^2 / om^3

        rhodg = eta / om^2 +
                q * (3.0 * zeta2 / om^2 +
                     6.0 * zeta2 * eta / om^3) +
                q^2 * (4.0 * zeta2^2 / om^3 +
                       6.0 * zeta2^2 * eta / om^4)

        chain_sum += x[i] * (m[i] - 1.0) * log(gii)
        chain_z += x[i] * (m[i] - 1.0) * rhodg / gii
    end
    ahc -= chain_sum

    acoef, bcoef = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 1:7
        p = j - 1
        I1 += acoef[j] * eta^p
        I2 += bcoef[j] * eta^p
        d_eta_I1 += acoef[j] * (p + 1) * eta^p
        d_eta_I2 += bcoef[j] * (p + 1) * eta^p
    end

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

    s1 = 0.0
    s2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij = (sigma[i] + sigma[j]) / 2.0
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        reduced_epsilon = epsilonij / T
        base = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        s1 += base * reduced_epsilon
        s2 += base * reduced_epsilon^2
    end

    adisp = -2.0 * pi * rho_A3 * I1 * s1 -
            pi * rho_A3 * mbar * C1 * I2 * s2
    ares = ahc + adisp

    Zhs = eta / om +
          3.0 * zeta1 * zeta2 / (zeta0 * om^2) +
          zeta2^3 * (3.0 - eta) / (zeta0 * om^3)
    Zhc = mbar * Zhs - chain_z

    Zdisp = -2.0 * pi * rho_A3 * d_eta_I1 * s1 -
            pi * rho_A3 * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * s2

    return ares, 1.0 + Zhc + Zdisp, eta
end

function _pressure_raw(T, rho, x, m, sigma, epsilon, kij)
    ares, Z, eta = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * Z, Z, ares, eta
end

function _rho_limit(T, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denominator = sum(x .* m .* d.^3)
    rho_A3 = 6.0 * ETA_MAX / (pi * denominator)
    return rho_A3 * 1.0e30 / N_A
end

function _bisect_density(T, P, x, m, sigma, epsilon, kij, lo, hi)
    flo = _pressure_raw(T, lo, x, m, sigma, epsilon, kij)[1] - P
    fhi = _pressure_raw(T, hi, x, m, sigma, epsilon, kij)[1] - P
    isfinite(flo) && isfinite(fhi) || return nothing

    for _ in 1:100
        mid = (lo + hi) / 2.0
        fmid = _pressure_raw(T, mid, x, m, sigma, epsilon, kij)[1] - P
        isfinite(fmid) || return nothing

        if fmid == 0.0 ||
           (hi - lo) <= 1.0e-11 * max(mid, 1.0)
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
    return (lo + hi) / 2.0
end

function _root_density(T, P, x, m, sigma, epsilon, kij, which::Symbol)
    rmax = _rho_limit(T, x, m, sigma, epsilon)
    rmin = max(rmax * 1.0e-14, 1.0e-14)
    nscan = 320
    loglo = log(rmin)
    loghi = log(rmax)
    f(r) = _pressure_raw(T, r, x, m, sigma, epsilon, kij)[1] - P

    if which === :vapor
        previous = rmin
        fprevious = f(previous)
        for j in 1:nscan
            current = exp(loglo + (loghi - loglo) * j / nscan)
            fcurrent = f(current)
            if isfinite(fprevious) && isfinite(fcurrent) &&
               (fcurrent == 0.0 || signbit(fcurrent) != signbit(fprevious))
                return _bisect_density(
                    T, P, x, m, sigma, epsilon, kij, previous, current
                )
            end
            previous = current
            fprevious = fcurrent
        end
    elseif which === :liquid
        previous = rmax
        fprevious = f(previous)
        for j in 1:nscan
            current = exp(loghi - (loghi - loglo) * j / nscan)
            fcurrent = f(current)
            if isfinite(fprevious) && isfinite(fcurrent) &&
               (fcurrent == 0.0 || signbit(fcurrent) != signbit(fprevious))
                return _bisect_density(
                    T, P, x, m, sigma, epsilon, kij, current, previous
                )
            end
            previous = current
            fprevious = fcurrent
        end
    else
        throw(ArgumentError("unknown density-root selector"))
    end

    return nothing
end

function _all_roots(T, P, x, m, sigma, epsilon, kij)
    rmax = _rho_limit(T, x, m, sigma, epsilon)
    rmin = max(rmax * 1.0e-14, 1.0e-14)
    nscan = 720
    loglo = log(rmin)
    loghi = log(rmax)
    roots = Float64[]

    previous = rmin
    fprevious = _pressure_raw(T, previous, x, m, sigma, epsilon, kij)[1] - P

    for j in 1:nscan
        current = exp(loglo + (loghi - loglo) * j / nscan)
        fcurrent = _pressure_raw(T, current, x, m, sigma, epsilon, kij)[1] - P

        if isfinite(fprevious) && isfinite(fcurrent) &&
           (fcurrent == 0.0 || signbit(fcurrent) != signbit(fprevious))
            root = _bisect_density(
                T, P, x, m, sigma, epsilon, kij, previous, current
            )
            if root !== nothing &&
               (isempty(roots) || abs(root - roots[end]) > 1.0e-7 * max(root, 1.0))
                push!(roots, root)
            end
        end
        previous = current
        fprevious = fcurrent
    end

    return roots
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3, 2.0e-4 * T)
    h = min(h, 0.2 * T)
    f(t) = _ares_z(t, rho, x, m, sigma, epsilon, kij)[1]
    return (
        f(T - 2.0h) - 8.0 * f(T - h) +
        8.0 * f(T + h) - f(T + 2.0h)
    ) / (12.0h)
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, ares, Z)
    n = length(x)
    derivatives = zeros(n)
    h = 1.0e-5

    for k in 1:n
        xmm = copy(x)
        xm = copy(x)
        xp = copy(x)
        xpp = copy(x)
        xmm[k] -= 2.0h
        xm[k] -= h
        xp[k] += h
        xpp[k] += 2.0h

        fmm = _ares_z(T, rho, xmm, m, sigma, epsilon, kij)[1]
        fm = _ares_z(T, rho, xm, m, sigma, epsilon, kij)[1]
        fp = _ares_z(T, rho, xp, m, sigma, epsilon, kij)[1]
        fpp = _ares_z(T, rho, xpp, m, sigma, epsilon, kij)[1]
        derivatives[k] = (fmm - 8.0fm + 8.0fp - fpp) / (12.0h)
    end

    common = ares + (Z - 1.0) - dot(x, derivatives)
    return common .+ derivatives .- log(Z)
end

function _failed_state(n)
    return (
        rho_mol_m3 = NaN,
        rho_mass_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = fill(NaN, n),
        phi = fill(NaN, n),
        converged = false
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density. Inputs and
outputs use SI units except for `sigma_A`, which is in angstrom.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xx, mm, ss, ee, kk, _ =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    P, Z, ares, eta = _pressure_raw(T, rho, xx, mm, ss, ee, kk)
    ok = isfinite(P) && isfinite(Z) && isfinite(ares) &&
         eta > 0.0 && eta < ETA_MAX
    return (
        P_Pa = P,
        Z = Z,
        Ares_J_mol = ares * R * T,
        converged = ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous one- or two-component PC-SAFT state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`. The stable selector compares the
molar Gibbs departure among all located density roots.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xx, mm, ss, ee, kk, masses =
        _prepare(
            T_K, x, m, sigma_A, epsilon_K, kij;
            masses=molar_mass_g_mol
        )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = nothing
    if phase_name == "stable"
        roots = _all_roots(T, P, xx, mm, ss, ee, kk)
        isempty(roots) && return _failed_state(length(xx))

        departures = Float64[]
        for root in roots
            a, z, _ = _ares_z(T, root, xx, mm, ss, ee, kk)
            push!(departures, a + z - 1.0 - log(z))
        end
        rho = roots[argmin(departures)]
    else
        rho = _root_density(
            T, P, xx, mm, ss, ee, kk,
            phase_name == "vapor" ? :vapor : :liquid
        )
        rho === nothing && return _failed_state(length(xx))
    end

    Pcalc, Z, ares, eta = _pressure_raw(T, rho, xx, mm, ss, ee, kk)
    if !(isfinite(Z) && Z > 0.0 && eta < ETA_MAX)
        return _failed_state(length(xx))
    end

    dadt = _temperature_derivative(T, rho, xx, mm, ss, ee, kk)
    Ares = R * T * ares
    Hres = R * T * (-T * dadt + Z - 1.0)
    Sres = R * (-T * dadt - ares + log(Z))
    lnphi = _lnphi(T, rho, xx, mm, ss, ee, kk, ares, Z)
    phi = exp.(lnphi)
    mass_density = rho * dot(xx, masses) / 1000.0

    ok = isfinite(Pcalc) && isfinite(Ares) && isfinite(Hres) &&
         isfinite(Sres) && all(isfinite, lnphi) &&
         abs(Pcalc - P) / P <= 1.0e-8

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = mass_density,
        Z = Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        converged = ok
    )
end

function _phase_data(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _root_density(T, P, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    ares, Z, eta = _ares_z(T, rho, x, m, sigma, epsilon, kij)
    isfinite(Z) && Z > 0.0 && eta < ETA_MAX || return nothing
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, ares, Z)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, Z=Z, ares=ares, lnphi=lnphi)
end

function _sat_delta(T, P, m, sigma, epsilon)
    x = [1.0]
    kij = zeros(1, 1)
    vapor = _phase_data(T, P, x, m, sigma, epsilon, kij, :vapor)
    liquid = _phase_data(T, P, x, m, sigma, epsilon, kij, :liquid)
    vapor === nothing && return nothing
    liquid === nothing && return nothing
    liquid.rho > 1.02 * vapor.rho || return nothing

    gv = vapor.ares + vapor.Z - 1.0 - log(vapor.Z)
    gl = liquid.ares + liquid.Z - 1.0 - log(liquid.Z)
    return (delta=gl - gv, rho_l=liquid.rho, rho_v=vapor.rho)
end

function _pure_psat(T, m, sigma, epsilon)
    pmin = 1.0e-3
    pmax = 5.0e9
    nscan = 82
    previous = nothing
    previous_P = NaN

    for j in 0:nscan
        P = exp(log(pmin) + (log(pmax) - log(pmin)) * j / nscan)
        current = _sat_delta(T, P, m, sigma, epsilon)

        if current === nothing
            previous = nothing
            continue
        end

        if abs(current.delta) < 1.0e-9
            return (P=P, rho_l=current.rho_l, rho_v=current.rho_v)
        end

        if previous !== nothing &&
           signbit(previous.delta) != signbit(current.delta)
            loglo = log(previous_P)
            loghi = log(P)
            dlo = previous.delta

            for _ in 1:70
                logmid = (loglo + loghi) / 2.0
                Pmid = exp(logmid)
                middle = _sat_delta(T, Pmid, m, sigma, epsilon)
                middle === nothing && break

                if abs(middle.delta) < 1.0e-10 ||
                   abs(loghi - loglo) < 1.0e-11
                    return (
                        P=Pmid,
                        rho_l=middle.rho_l,
                        rho_v=middle.rho_v
                    )
                end

                if signbit(middle.delta) == signbit(dlo)
                    loglo = logmid
                    dlo = middle.delta
                else
                    loghi = logmid
                end
            end

            Pmid = exp((loglo + loghi) / 2.0)
            middle = _sat_delta(T, Pmid, m, sigma, epsilon)
            if middle !== nothing
                return (
                    P=Pmid,
                    rho_l=middle.rho_l,
                    rho_v=middle.rho_v
                )
            end
        end

        previous = current
        previous_P = P
    end

    return nothing
end

function _bubble_failure(x; iterations=0)
    return (
        P_Pa = NaN,
        y_vapor = copy(x),
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false,
        iterations = iterations
    )
end

function _bubble_attempt(
    T, x, y0, P0, m, sigma, epsilon, kij;
    maxiter=160
)
    y = copy(y0)
    y ./= sum(y)
    P = clamp(P0, 1.0e-3, 5.0e9)

    for iteration in 1:maxiter
        liquid = _phase_data(T, P, x, m, sigma, epsilon, kij, :liquid)
        vapor = _phase_data(T, P, y, m, sigma, epsilon, kij, :vapor)
        liquid === nothing && return _bubble_failure(x; iterations=iteration)
        vapor === nothing && return _bubble_failure(x; iterations=iteration)

        K = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0))
        weighted = x .* K
        S = sum(weighted)
        isfinite(S) && S > 0.0 ||
            return _bubble_failure(x; iterations=iteration)

        ynew = weighted ./ S
        maxdy = maximum(abs.(ynew .- y))
        maxres = 0.0
        for i in eachindex(x)
            if x[i] > 1.0e-14 && y[i] > 1.0e-14
                residual = log(x[i]) + liquid.lnphi[i] -
                           log(y[i]) - vapor.lnphi[i]
                maxres = max(maxres, abs(residual))
            end
        end

        density_separation = liquid.rho > 1.02 * vapor.rho
        if abs(log(S)) < 2.0e-8 && maxdy < 2.0e-8 &&
           maxres < 2.0e-7 && density_separation
            return (
                P_Pa = P,
                y_vapor = y ./ sum(y),
                rho_liquid_mol_m3 = liquid.rho,
                rho_vapor_mol_m3 = vapor.rho,
                converged = true,
                iterations = iteration
            )
        end

        logstep = 0.5 * clamp(log(S), -2.0, 2.0)
        P = clamp(P * exp(logstep), 1.0e-3, 5.0e9)
        y .= 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    return _bubble_failure(x; iterations=maxiter)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. A false `converged` flag is returned if no separated liquid and
vapor roots can be established.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mm, ss, ee, kk, _ =
        _prepare(
            T_K, x_liquid, m, sigma_A, epsilon_K, kij;
            masses=molar_mass_g_mol
        )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    if x[1] <= 1.0e-12 || x[2] <= 1.0e-12
        active = x[1] > x[2] ? 1 : 2
        sat = _pure_psat(
            T, [mm[active]], [ss[active]], [ee[active]]
        )
        sat === nothing && return _bubble_failure(x)
        return (
            P_Pa = sat.P,
            y_vapor = copy(x),
            rho_liquid_mol_m3 = sat.rho_l,
            rho_vapor_mol_m3 = sat.rho_v,
            converged = true,
            iterations = 0
        )
    end

    psat = fill(NaN, 2)
    for i in 1:2
        sat = _pure_psat(T, [mm[i]], [ss[i]], [ee[i]])
        if sat !== nothing
            psat[i] = sat.P
        end
    end

    molecular_scale = R * T /
        (N_A * (sum(x .* ss) * 1.0e-10)^3)
    fallback_pressure = clamp(0.01 * molecular_scale, 1.0e3, 1.0e8)

    P0 = 0.0
    for i in 1:2
        P0 += x[i] * (isfinite(psat[i]) ? psat[i] : fallback_pressure)
    end
    P0 = clamp(P0, 1.0e-3, 5.0e9)

    volatility = similar(x)
    mean_score = sum(x .* (-mm .* ee ./ T))
    for i in 1:2
        if isfinite(psat[i])
            volatility[i] = psat[i] / P0
        else
            score = -mm[i] * ee[i] / T - mean_score
            volatility[i] = exp(clamp(score, -20.0, 20.0))
        end
    end
    y0 = x .* volatility
    if !(isfinite(sum(y0)) && sum(y0) > 0.0)
        y0 = copy(x)
    end
    y0 ./= sum(y0)

    factors = (1.0, 0.3, 3.0, 0.1, 10.0)
    for factor in factors
        trial = _bubble_attempt(
            T, x, y0, clamp(P0 * factor, 1.0e-3, 5.0e9),
            mm, ss, ee, kk
        )
        trial.converged && return trial
    end

    return _bubble_failure(x; iterations=length(factors) * 160)
end

end