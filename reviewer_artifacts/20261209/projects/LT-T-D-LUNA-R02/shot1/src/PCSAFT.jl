module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.0221413e23
const ANGSTROM_TO_M = 1.0e-10
const ANGSTROM3_TO_M3 = ANGSTROM_TO_M^3
const MAX_PACKING = 0.7404
const PI = 3.141592653589793238462643383279502884

const ACOEF = [
     0.9105631445   0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084
    -0.3084016918   0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481   -33.746922930
    -0.0906148351   0.4527842806    0.5962700728   -1.7241829131   -4.1302112531    13.776631870    -8.6728470368
]

const BCOEF = [
     0.7240946941   2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841   -355.60235612
    -0.5755498075   0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165   -165.20769346
     0.0976883116  -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077    -29.666905585
]

function _vector(value, name)
    try
        result = Float64.(collect(value))
        isempty(result) && throw(ArgumentError("$name must not be empty"))
        return result
    catch err
        err isa ArgumentError && rethrow()
        throw(ArgumentError("$name must be a numeric vector"))
    end
end

function _validated(T, P, x, m, sigma, epsilonK, molar_mass, kij)
    T isa Real || throw(ArgumentError("temperature must be numeric"))
    P isa Real || throw(ArgumentError("pressure must be numeric"))

    t = Float64(T)
    p = Float64(P)
    isfinite(t) && t > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    isfinite(p) && p > 0.0 ||
        throw(ArgumentError("pressure must be finite and positive"))

    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilonK, "epsilon_K")
    mmv = _vector(molar_mass, "molar_mass_g_mol")

    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))

    for (v, name) in ((mv, "m"), (sv, "sigma_A"), (ev, "epsilon_K"),
                      (mmv, "molar_mass_g_mol"))
        length(v) == n || throw(ArgumentError("$name has the wrong length"))
        all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    end

    all(isfinite, xv) || throw(ArgumentError("x must contain finite values"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("x must be nonnegative"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 ||
        throw(ArgumentError("x must have a positive finite sum"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v > 0.0, mmv) ||
        throw(ArgumentError("molar masses must be positive"))

    K = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end

    size(K) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            scale = max(1.0, abs(K[i, j]), abs(K[j, i]))
            abs(K[i, j] - K[j, i]) <= 1.0e-10 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return (T=t, P=p, x=xv, m=mv, sigma=sv, epsilonK=ev,
            molar_mass=mmv, kij=K)
end

function _phase_name(phase)
    value = lowercase(strip(String(phase)))
    value == "l" && return "liquid"
    value == "v" && return "vapor"
    value in ("stable", "liquid", "vapor") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return value
end

function _rho_number(rho_mol_m3)
    return rho_mol_m3 * AVOGADRO * ANGSTROM3_TO_M3
end

function _rho_from_eta(eta, T, x, m, sigma, epsilonK)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilonK ./ T))
    s3 = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    s3 > 0.0 || return NaN

    rho_number = 6.0 * eta / (PI * s3)

    # rho_number is molecules/A^3. Convert to mol/m^3 by
    # dividing by N_A and by the cubic-angstrom volume.
    return rho_number / (AVOGADRO * ANGSTROM3_TO_M3)
end

function _core(T, rho_mol_m3, x, m, sigma, epsilonK, kij)
    isfinite(T) && T > 0.0 ||
        return nothing
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        return nothing

    n = length(x)
    rho_number = _rho_number(rho_mol_m3)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilonK ./ T))
    any(v -> !isfinite(v) || v <= 0.0, d) && return nothing

    mbar = 0.0
    moments = zeros(4)
    for i in 1:n
        mbar += x[i] * m[i]
        for q in 0:3
            moments[q + 1] += x[i] * m[i] * d[i]^q
        end
    end
    mbar > 0.0 || return nothing

    zeta = (PI / 6.0) .* rho_number .* moments
    z0, z1, z2, z3 = zeta

    isfinite(z3) && z3 > 0.0 && z3 < 1.0 && z0 > 0.0 ||
        return nothing

    om = 1.0 - z3

    z_hs = z3 / om +
           3.0 * z1 * z2 / (z0 * om^2) +
           (3.0 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        dij = d[i] / 2.0
        gii[i] = 1.0 / om +
                  dij * 3.0 * z2 / om^2 +
                  dij^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] = z3 / om^2 +
                      dij * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                      dij^2 * (4.0 * z2^2 / om^3 +
                               6.0 * z2^2 * z3 / om^4)
    end

    any(v -> !isfinite(v) || v <= 0.0, gii) && return nothing

    z_hc = mbar * z_hs
    for i in 1:n
        z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    eta = z3
    c1_den = 1.0 +
              mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
              (1.0 - mbar) *
              (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
              ((1.0 - eta)^2 * (2.0 - eta)^2)

    c1_den != 0.0 || return nothing
    c1 = 1.0 / c1_den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    ai = zeros(7)
    bi = zeros(7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    for q in 1:7
        ai[q] = ACOEF[1, q] + f1 * ACOEF[2, q] + f2 * ACOEF[3, q]
        bi[q] = BCOEF[1, q] + f1 * BCOEF[2, q] + f2 * BCOEF[3, q]
    end

    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0

    for q in 1:7
        power = q - 1
        ep = eta^power
        i1 += ai[q] * ep
        i2 += bi[q] * ep
        di1 += ai[q] * q * ep
        di2 += bi[q] * q * ep
    end

    q1 = 0.0
    q2 = 0.0

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilonK[i] * epsilonK[j]) * (1.0 - kij[i, j])
            q1 += x[i] * x[j] * m[i] * m[j] * (eij / T) * sij^3
            q2 += x[i] * x[j] * m[i] * m[j] * (eij / T)^2 * sij^3
        end
    end

    z_disp = -2.0 * PI * rho_number * di1 * q1 -
             PI * rho_number * mbar * (c1 * di2 + c2 * eta * i2) * q2

    z = 1.0 + z_hc + z_disp
    isfinite(z) && z > 0.0 || return nothing

    a_hs = (
        3.0 * z1 * z2 / om +
        z2^3 / z3 / om^2 +
        (z2^3 / z3^2 - z0) * log1p(-z3)
    ) / z0

    a_hc = mbar * a_hs
    for i in 1:n
        a_hc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    a_disp = -2.0 * PI * rho_number * i1 * q1 -
             PI * rho_number * mbar * c1 * i2 * q2

    a = a_hc + a_disp
    isfinite(a) || return nothing

    return (a=a, Z=z, eta=eta, rho_number=rho_number, d=d,
            mbar=mbar, gii=gii, z_hc=z_hc, z_disp=z_disp)
end

function _a_only(T, rho_mol_m3, x, m, sigma, epsilonK, kij)
    core = _core(T, rho_mol_m3, x, m, sigma, epsilonK, kij)
    return core === nothing ? NaN : core.a
end

function _composition_derivatives(T, rho_mol_m3, x, m, sigma, epsilonK, kij, a0)
    n = length(x)
    derivatives = zeros(n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))

        xp = copy(x)
        xpp = copy(x)
        xp[k] += h
        xpp[k] += 2.0 * h

        if x[k] > h
            xm = copy(x)
            xmm = copy(x)
            xm[k] -= h
            xmm[k] -= 2.0 * h

            am = _a_only(T, rho_mol_m3, xm, m, sigma, epsilonK, kij)
            amm = _a_only(T, rho_mol_m3, xmm, m, sigma, epsilonK, kij)
            ap = _a_only(T, rho_mol_m3, xp, m, sigma, epsilonK, kij)
            app = _a_only(T, rho_mol_m3, xpp, m, sigma, epsilonK, kij)

            if all(isfinite, (amm, am, ap, app))
                derivatives[k] =
                    (amm - 8.0 * am + 8.0 * ap - app) / (12.0 * h)
            elseif isfinite(am) && isfinite(ap)
                derivatives[k] = (ap - am) / (2.0 * h)
            else
                return nothing
            end
        else
            ap = _a_only(T, rho_mol_m3, xp, m, sigma, epsilonK, kij)
            app = _a_only(T, rho_mol_m3, xpp, m, sigma, epsilonK, kij)

            if isfinite(ap) && isfinite(app) && isfinite(a0)
                derivatives[k] =
                    (-3.0 * a0 + 4.0 * ap - app) / (2.0 * h)
            else
                return nothing
            end
        end
    end

    return derivatives
end

function _thermodynamic_state(T, rho_mol_m3, x, m, sigma, epsilonK,
                              molar_mass, kij)
    core = _core(T, rho_mol_m3, x, m, sigma, epsilonK, kij)
    core === nothing && return nothing

    a = core.a
    z = core.Z
    z > 0.0 || return nothing

    n = length(x)

    if n == 1
        mu = [a + z - 1.0]
    else
        derivatives = _composition_derivatives(
            T, rho_mol_m3, x, m, sigma, epsilonK, kij, a
        )
        derivatives === nothing && return nothing

        weighted = sum(x[i] * derivatives[i] for i in 1:n)
        mu = [
            a + z - 1.0 + derivatives[i] - weighted
            for i in 1:n
        ]
    end

    dt = 1.0e-4 * T
    ap = _a_only(T + dt, rho_mol_m3, x, m, sigma, epsilonK, kij)
    am = _a_only(T - dt, rho_mol_m3, x, m, sigma, epsilonK, kij)
    isfinite(ap) && isfinite(am) || return nothing

    da_dT = (ap - am) / (2.0 * dt)
    lnphi = mu .- log(z)
    phi = exp.(lnphi)

    hres = R * T * (-T * da_dT + z - 1.0)
    sres = -R * (a + T * da_dT)
    mass_density =
        rho_mol_m3 * sum(x[i] * molar_mass[i] for i in 1:n) / 1000.0

    return (
        rho_mol_m3=rho_mol_m3,
        mass_density_kg_m3=mass_density,
        rho_kg_m3=mass_density,
        Z=z,
        Ares_J_mol=R * T * a,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=phi,
        eta=core.eta,
        converged=true
    )
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilonK, kij)
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilonK)
    isfinite(rho) || return NaN

    core = _core(T, rho, x, m, sigma, epsilonK, kij)
    return core === nothing ? NaN : core.Z * R * T * rho
end

function _bisect_eta(lo, hi, flo, fhi, T, P, x, m, sigma, epsilonK, kij)
    mid = lo
    fmid = NaN

    for _ in 1:140
        mid = sqrt(lo * hi)
        p = _pressure_at_eta(mid, T, x, m, sigma, epsilonK, kij)
        fmid = p / P - 1.0
        isfinite(fmid) || return nothing

        if abs(fmid) < 1.0e-10 ||
           abs(hi - lo) / mid < 1.0e-10
            return mid
        end

        if flo * fmid <= 0.0
            hi = mid
            fhi = fmid
        else
            lo = mid
            flo = fmid
        end
    end

    return isfinite(fmid) && abs(fmid) < 1.0e-7 ? mid : nothing
end

function _density_roots(T, P, x, m, sigma, epsilonK, kij)
    count = 640
    eta_min = 1.0e-12
    eta_max = MAX_PACKING
    roots = Float64[]

    previous_eta = eta_min
    previous_p = _pressure_at_eta(
        previous_eta, T, x, m, sigma, epsilonK, kij
    )
    previous_f = isfinite(previous_p) ? previous_p / P - 1.0 : NaN

    for q in 1:(count - 1)
        eta = exp(
            log(eta_min) +
            (log(eta_max) - log(eta_min)) * q / (count - 1)
        )

        p = _pressure_at_eta(eta, T, x, m, sigma, epsilonK, kij)
        f = isfinite(p) ? p / P - 1.0 : NaN

        if isfinite(previous_f) && isfinite(f)
            if abs(previous_f) < 1.0e-10
                push!(roots, previous_eta)
            elseif previous_f * f < 0.0
                root = _bisect_eta(
                    previous_eta, eta, previous_f, f,
                    T, P, x, m, sigma, epsilonK, kij
                )
                root !== nothing && push!(roots, root)
            elseif abs(f) < 1.0e-10
                push!(roots, eta)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots)
    unique_roots = Float64[]

    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) >
           1.0e-6 * max(root, unique_roots[end])
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _failure_state(n)
    return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        rho_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        eta=NaN,
        converged=false
    )
end

function _state_from_phase(T, P, x, m, sigma, epsilonK,
                           molar_mass, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilonK, kij)
    isempty(roots) && return _failure_state(length(x))

    selected = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        best_root = first(roots)
        best_g = Inf

        for root in roots
            rho = _rho_from_eta(root, T, x, m, sigma, epsilonK)
            core = _core(T, rho, x, m, sigma, epsilonK, kij)

            if core !== nothing && core.Z > 0.0
                g = core.a + core.Z - 1.0 - log(core.Z)
                if g < best_g
                    best_g = g
                    best_root = root
                end
            end
        end

        best_root
    end

    rho = _rho_from_eta(selected, T, x, m, sigma, epsilonK)
    result = _thermodynamic_state(
        T, rho, x, m, sigma, epsilonK, molar_mass, kij
    )

    return result === nothing ? _failure_state(length(x)) : result
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _validated(
        T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

    return _state_from_phase(
        p.T, p.P, p.x, p.m, p.sigma, p.epsilonK,
        p.molar_mass, p.kij, _phase_name(phase)
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    xv = _vector(x, "x")
    p = _validated(
        T, 1.0, xv, m, sigma_A, epsilon_K,
        fill(1.0, length(xv)), kij
    )

    core = _core(p.T, rho, p.x, p.m, p.sigma, p.epsilonK, p.kij)

    if core === nothing
        return (
            P_Pa=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            converged=false
        )
    end

    return (
        P_Pa=core.Z * R * p.T * rho,
        Z=core.Z,
        Ares_J_mol=R * p.T * core.a,
        converged=true
    )
end

function _bubble_at_log_pressure(logP, T, x, m, sigma,
                                 epsilonK, molar_mass, kij)
    P = exp(logP)

    liquid = _state_from_phase(
        T, P, x, m, sigma, epsilonK, molar_mass, kij, "liquid"
    )
    liquid.converged || return nothing

    y = copy(x)
    raw = similar(x)

    for _ in 1:100
        vapor = _state_from_phase(
            T, P, y, m, sigma, epsilonK, molar_mass, kij, "vapor"
        )
        vapor.converged || return nothing

        lnK = liquid.lnphi .- vapor.lnphi

        for i in eachindex(x)
            raw[i] = x[i] * exp(clamp(lnK[i], -700.0, 700.0))
        end

        total = sum(raw)
        isfinite(total) && total > 0.0 || return nothing

        ynew = raw ./ total
        if maximum(abs.(ynew .- y)) < 1.0e-9
            y = ynew
            break
        end

        y .= 0.5 .* y .+ 0.5 .* ynew
    end

    vapor = _state_from_phase(
        T, P, y, m, sigma, epsilonK, molar_mass, kij, "vapor"
    )
    vapor.converged || return nothing

    lnK = liquid.lnphi .- vapor.lnphi
    for i in eachindex(x)
        raw[i] = x[i] * exp(clamp(lnK[i], -700.0, 700.0))
    end

    total = sum(raw)
    isfinite(total) && total > 0.0 || return nothing

    return (
        f=log(total),
        y=raw ./ total,
        liquid=liquid,
        vapor=vapor
    )
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    xv = _vector(x_liquid, "x_liquid")
    length(xv) == 2 ||
        throw(ArgumentError("bubble_point requires a two-component liquid"))

    sum(xv) > 0.0 ||
        throw(ArgumentError("x_liquid must have a positive sum"))

    p = _validated(
        T_K, 1.0, xv, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

    lo_log = log(1.0e-3)
    hi_log = log(1.0e10)
    scan_count = 100

    previous = nothing
    bracket = nothing
    exact = nothing

    for q in 0:(scan_count - 1)
        logp = lo_log + (hi_log - lo_log) * q / (scan_count - 1)

        value = _bubble_at_log_pressure(
            logp, p.T, p.x, p.m, p.sigma, p.epsilonK,
            p.molar_mass, p.kij
        )
        value === nothing && continue

        if abs(value.f) < 1.0e-9
            exact = (logp=logp, value=value)
            break
        end

        if previous !== nothing && previous.value.f * value.f < 0.0
            bracket = (
                lo=previous.logp,
                hi=logp,
                flo=previous.value.f,
                fhi=value.f
            )
            break
        end

        previous = (logp=logp, value=value)
    end

    final = exact

    if final === nothing && bracket !== nothing
        br = bracket

        for _ in 1:120
            mid = 0.5 * (br.lo + br.hi)

            value = _bubble_at_log_pressure(
                mid, p.T, p.x, p.m, p.sigma, p.epsilonK,
                p.molar_mass, p.kij
            )
            value === nothing && break

            if abs(value.f) < 1.0e-10 ||
               abs(br.hi - br.lo) < 1.0e-10
                final = (logp=mid, value=value)
                break
            end

            if br.flo * value.f <= 0.0
                br = (
                    lo=br.lo,
                    hi=mid,
                    flo=br.flo,
                    fhi=value.f
                )
            else
                br = (
                    lo=mid,
                    hi=br.hi,
                    flo=value.f,
                    fhi=br.fhi
                )
            end
        end
    end

    if final === nothing
        return (
            P_Pa=NaN,
            y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    value = final.value

    return (
        P_Pa=exp(final.logp),
        y_vapor=value.y,
        rho_liquid_mol_m3=value.liquid.rho_mol_m3,
        rho_vapor_mol_m3=value.vapor.rho_mol_m3,
        converged=true
    )
end

end