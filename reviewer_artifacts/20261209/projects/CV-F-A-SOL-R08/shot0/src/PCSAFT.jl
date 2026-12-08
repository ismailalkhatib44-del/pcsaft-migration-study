module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = 0.7404

const ACOEF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _vectors(x, m, sigma_A, epsilon_K)
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma_A))
    ee = Float64.(collect(epsilon_K))
    n = length(xx)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == n || throw(DimensionMismatch("m and x lengths differ"))
    length(ss) == n || throw(DimensionMismatch("sigma_A and x lengths differ"))
    length(ee) == n || throw(DimensionMismatch("epsilon_K and x lengths differ"))
    all(isfinite, xx) || throw(ArgumentError("composition must be finite"))
    all(isfinite, mm) || throw(ArgumentError("m must be finite"))
    all(isfinite, ss) || throw(ArgumentError("sigma_A must be finite"))
    all(isfinite, ee) || throw(ArgumentError("epsilon_K must be finite"))
    all(v -> v >= 0.0, xx) || throw(ArgumentError("composition cannot be negative"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    xx ./= sx
    all(v -> v > 0.0, mm) || throw(ArgumentError("all m values must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("all sigma_A values must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("all epsilon_K values must be positive"))
    return xx, mm, ss, ee
end

function _validate_kij(kij, n)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a square matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij dimensions must match the component count"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij diagonal must be zero"))
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return kk
end

function _coefficients(mbar)
    a = Vector{Float64}(undef, 7)
    b = Vector{Float64}(undef, 7)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    for i in 1:7
        a[i] = ACOEF[i, 1] + q1 * ACOEF[i, 2] + q2 * ACOEF[i, 3]
        b[i] = BCOEF[i, 1] + q1 * BCOEF[i, 2] + q2 * BCOEF[i, 3]
    end
    return a, b
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    T > 0.0 || throw(ArgumentError("temperature must be positive"))
    rho_mol >= 0.0 || throw(ArgumentError("molar density cannot be negative"))

    ncomp = length(x)
    rho = rho_mol * NUMBER_DENSITY_FACTOR
    d = similar(sigma)
    for i in 1:ncomp
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    zeta = zeros(Float64, 4)
    for n in 0:3
        s = 0.0
        for i in 1:ncomp
            s += x[i] * m[i] * d[i]^n
        end
        zeta[n + 1] = (pi / 6.0) * rho * s
    end
    z0, z1, z2, eta = zeta
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds the physical limit"))

    mbar = sum(x .* m)
    acoef, bcoef = _coefficients(mbar)

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += acoef[j + 1] * ep
        I2 += bcoef[j + 1] * ep
        detaI1 += (j + 1.0) * acoef[j + 1] * ep
        detaI2 += (j + 1.0) * bcoef[j + 1] * ep
    end

    om = 1.0 - eta
    f1 = (8.0 * eta - 2.0 * eta^2) / om^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += w * eij
        mix2 += w * eij^2
    end

    if rho_mol == 0.0
        return (
            ares = 0.0, Z = 1.0, eta = 0.0, d = d,
            ahc = 0.0, adisp = 0.0
        )
    end

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    chain_sum = 0.0
    zchain_sum = 0.0
    for i in 1:ncomp
        q = 0.5 * d[i]
        gii = 1.0 / om + q * 3.0 * z2 / om^2 +
              q^2 * 2.0 * z2^2 / om^3
        gii > 0.0 || throw(DomainError(gii, "nonpositive contact distribution"))

        chain_sum += x[i] * (m[i] - 1.0) * log(gii)

        rhodg = eta / om^2 +
                 q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                 q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * eta / om^4)
        zchain_sum += x[i] * (m[i] - 1.0) * rhodg / gii
    end

    ahc = mbar * ahs - chain_sum
    adisp = -2.0 * pi * rho * I1 * mix1 -
             pi * rho * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)
    zhc = mbar * zhs - zchain_sum
    zdisp = -2.0 * pi * rho * detaI1 * mix1 -
             pi * rho * mbar * (C1 * detaI2 + C2 * eta * I2) * mix2
    Z = 1.0 + zhc + zdisp

    return (ares = ares, Z = Z, eta = eta, d = d, ahc = ahc, adisp = adisp)
end

_ares(T, rho, x, m, sigma, epsilon, kij) =
    _core(T, rho, x, m, sigma, epsilon, kij).ares

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    V = 1.0 / rho
    nbase = copy(x)

    function total_residual(nvec)
        nt = sum(nvec)
        nt > 0.0 || return NaN
        xx = nvec ./ nt
        rr = nt / V
        return nt * _ares(T, rr, xx, m, sigma, epsilon, kij)
    end

    F0 = total_residual(nbase)
    mu = Vector{Float64}(undef, ncomp)
    for k in 1:ncomp
        h = 2.0e-6
        np = copy(nbase)
        np[k] += h
        if nbase[k] > 2.0h
            nm = copy(nbase)
            nm[k] -= h
            mu[k] = (total_residual(np) - total_residual(nm)) / (2.0h)
        else
            npp = copy(nbase)
            npp[k] += 2.0h
            mu[k] = (-3.0 * F0 + 4.0 * total_residual(np) -
                     total_residual(npp)) / (2.0h)
        end
    end
    return mu .- log(Z)
end

function _state_at_density(T, rho, x, m, sigma, epsilon, kij; caloric=true)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    if !(isfinite(c.Z) && c.Z > 0.0)
        return nothing
    end

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon, kij, c.Z)
    all(isfinite, lnphi) || return nothing

    Ares = R * T * c.ares
    Hres = NaN
    Sres = NaN
    if caloric
        hT = max(1.0e-3, 1.0e-4 * T)
        hT = min(hT, 0.25 * T)
        ap = _ares(T + hT, rho, x, m, sigma, epsilon, kij)
        am = _ares(T - hT, rho, x, m, sigma, epsilon, kij)
        da_dT = (ap - am) / (2.0hT)
        Hres = R * T * (-T * da_dT + c.Z - 1.0)
        # Fixed-density residual entropy, matching the supplied reference convention.
        Sres = R * (-T * da_dT - c.ares)
    end

    return (
        rho = rho,
        Z = c.Z,
        ares = c.ares,
        Ares = Ares,
        Hres = Hres,
        Sres = Sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        eta = c.eta
    )
end

function _pressure_value(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * c.Z
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive and finite"))
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))

    xx, mm, ss, ee = _vectors(x, m, sigma_A, epsilon_K)
    kk = _validate_kij(kij, length(xx))

    try
        c = _core(T, rho, xx, mm, ss, ee, kk)
        P = rho * R * T * c.Z
        ok = isfinite(P) && isfinite(c.Z) && isfinite(c.ares) && c.Z > 0.0
        return (
            P_Pa = P,
            Z = c.Z,
            Ares_J_mol = R * T * c.ares,
            converged = ok
        )
    catch err
        if err isa DomainError
            return (
                P_Pa = NaN,
                Z = NaN,
                Ares_J_mol = NaN,
                converged = false
            )
        end
        rethrow()
    end
end

function _bisect_density(T, Ptarget, x, m, sigma, epsilon, kij, lo, hi)
    flo = _pressure_value(T, lo, x, m, sigma, epsilon, kij) - Ptarget
    fhi = _pressure_value(T, hi, x, m, sigma, epsilon, kij) - Ptarget
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_value(T, mid, x, m, sigma, epsilon, kij) - Ptarget
        if abs(fm) <= max(1.0e-6, 1.0e-12 * Ptarget) ||
           (hi - lo) <= max(1.0e-10, 1.0e-12 * mid)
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

function _density_roots(T, Ptarget, x, m, sigma, epsilon, kij)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sd3 = sum(x .* m .* d.^3)
    rho_from_eta(eta) = 6.0 * eta / (pi * NUMBER_DENSITY_FACTOR * sd3)

    etas = Float64[]
    append!(etas, 10.0 .^ collect(range(-12.0, -2.0; length=180)))
    append!(etas, collect(range(0.01001, ETA_MAX; length=820)))
    sort!(etas)

    roots = Float64[]
    last_eta = 0.0
    last_rho = 0.0
    last_f = -Ptarget

    for eta in etas
        rho = rho_from_eta(eta)
        f = try
            _pressure_value(T, rho, x, m, sigma, epsilon, kij) - Ptarget
        catch
            NaN
        end
        if isfinite(f)
            if f == 0.0
                push!(roots, rho)
            elseif isfinite(last_f) && signbit(f) != signbit(last_f)
                push!(roots, _bisect_density(
                    T, Ptarget, x, m, sigma, epsilon, kij, last_rho, rho
                ))
            end
            last_eta = eta
            last_rho = rho
            last_f = f
        else
            last_eta = eta
            last_rho = rho
            last_f = NaN
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-7 * max(1.0, r)
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best = first(roots)
    bestg = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        if c.Z > 0.0
            # Constants common to all roots cancel in this Gibbs-energy comparison.
            g = c.ares + c.Z - 1.0 + log(rho)
            if g < bestg
                bestg = g
                best = rho
            end
        end
    end
    return best
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive and finite"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("P_Pa must be positive and finite"))

    xx, mm, ss, ee = _vectors(x, m, sigma_A, epsilon_K)
    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == length(xx) ||
        throw(DimensionMismatch("molar_mass_g_mol and x lengths differ"))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    kk = _validate_kij(kij, length(xx))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = _select_root(T, P, xx, mm, ss, ee, kk, ph)
    if rho === nothing
        return (
            rho_mol_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            phi = fill(NaN, length(xx)),
            lnphi = fill(NaN, length(xx)),
            converged = false
        )
    end

    st = try
        _state_at_density(T, rho, xx, mm, ss, ee, kk)
    catch
        nothing
    end
    if st === nothing
        return (
            rho_mol_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            phi = fill(NaN, length(xx)),
            lnphi = fill(NaN, length(xx)),
            converged = false
        )
    end

    mass_density = rho * sum(xx .* mw) / 1000.0
    return (
        rho_mol_m3 = rho,
        mass_density_kg_m3 = mass_density,
        Z = st.Z,
        Ares_J_mol = st.Ares,
        Hres_J_mol = st.Hres,
        Sres_J_mol_K = st.Sres,
        phi = st.phi,
        lnphi = st.lnphi,
        converged = true
    )
end

function _phase_state(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_root(T, P, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    return try
        _state_at_density(T, rho, x, m, sigma, epsilon, kij; caloric=false)
    catch
        nothing
    end
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))

function _bubble_residual(T, u, v, x, m, sigma, epsilon, kij)
    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1.0 - y1]
    sl = _phase_state(T, P, x, m, sigma, epsilon, kij, "liquid")
    sl === nothing && return nothing
    sv = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
    sv === nothing && return nothing

    r = log.(x) .+ sl.lnphi .- log.(y) .- sv.lnphi
    all(isfinite, r) || return nothing
    return (r = r, liquid = sl, vapor = sv, P = P, y = y)
end

function _successive_bubble(T, P0, y0, x, m, sigma, epsilon, kij)
    P = P0
    y = copy(y0)
    for _ in 1:80
        sl = _phase_state(T, P, x, m, sigma, epsilon, kij, "liquid")
        sv = _phase_state(T, P, y, m, sigma, epsilon, kij, "vapor")
        (sl === nothing || sv === nothing) && return nothing

        lnK = sl.lnphi .- sv.lnphi
        shift = maximum(lnK)
        weights = x .* exp.(lnK .- shift)
        sw = sum(weights)
        sw > 0.0 || return nothing
        ynew = weights ./ sw
        logS = shift + log(sw)

        if abs(logS) < 2.0e-10 &&
           maximum(abs.(ynew .- y)) < 2.0e-9 &&
           sl.rho > sv.rho * (1.0 + 1.0e-5)
            return (
                P = P,
                y = ynew,
                liquid = sl,
                vapor = sv
            )
        end

        P *= exp(clamp(0.65 * logS, -0.8, 0.8))
        isfinite(P) && 1.0 <= P <= 1.0e10 || return nothing
        y .= 0.45 .* y .+ 0.55 .* ynew
        y ./= sum(y)
    end
    return nothing
end

function _newton_bubble(T, P0, y0, x, m, sigma, epsilon, kij)
    u = log(P0)
    yc = clamp(y0[1], 1.0e-7, 1.0 - 1.0e-7)
    v = log(yc / (1.0 - yc))

    for _ in 1:35
        data = _bubble_residual(T, u, v, x, m, sigma, epsilon, kij)
        data === nothing && return nothing
        r = data.r
        nr = maximum(abs.(r))
        if nr < 2.0e-8 &&
           data.liquid.rho > data.vapor.rho * (1.0 + 1.0e-5)
            return (
                P = data.P,
                y = data.y,
                liquid = data.liquid,
                vapor = data.vapor
            )
        end

        du = 2.0e-4
        dv = 2.0e-4
        up = _bubble_residual(T, u + du, v, x, m, sigma, epsilon, kij)
        um = _bubble_residual(T, u - du, v, x, m, sigma, epsilon, kij)
        vp = _bubble_residual(T, u, v + dv, x, m, sigma, epsilon, kij)
        vm = _bubble_residual(T, u, v - dv, x, m, sigma, epsilon, kij)
        any(z -> z === nothing, (up, um, vp, vm)) && return nothing

        J11 = (up.r[1] - um.r[1]) / (2.0du)
        J21 = (up.r[2] - um.r[2]) / (2.0du)
        J12 = (vp.r[1] - vm.r[1]) / (2.0dv)
        J22 = (vp.r[2] - vm.r[2]) / (2.0dv)
        detJ = J11 * J22 - J12 * J21
        abs(detJ) > 1.0e-12 || return nothing

        step_u = (-r[1] * J22 + J12 * r[2]) / detJ
        step_v = (J21 * r[1] - J11 * r[2]) / detJ
        step_u = clamp(step_u, -1.2, 1.2)
        step_v = clamp(step_v, -2.0, 2.0)

        accepted = false
        alpha = 1.0
        for _ in 1:10
            un = u + alpha * step_u
            vn = v + alpha * step_v
            if log(1.0) <= un <= log(1.0e10)
                trial = _bubble_residual(T, un, vn, x, m, sigma, epsilon, kij)
                if trial !== nothing && maximum(abs.(trial.r)) < nr
                    u = un
                    v = vn
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive and finite"))

    x, mm, ss, ee = _vectors(x_liquid, m, sigma_A, epsilon_K)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("binary bubble compositions must both be positive"))

    mw = Float64.(collect(molar_mass_g_mol))
    length(mw) == 2 || throw(DimensionMismatch("two molar masses are required"))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    kk = _validate_kij(kij, 2)

    lv = -10.0 .* ee ./ T
    lv .-= maximum(lv)
    yvol = x .* exp.(lv)
    yvol ./= sum(yvol)

    ycandidates = Vector{Vector{Float64}}()
    push!(ycandidates, yvol)
    push!(ycandidates, [clamp(0.5 * (x[1] + yvol[1]), 1.0e-5, 1.0 - 1.0e-5), 0.0])
    ycandidates[end][2] = 1.0 - ycandidates[end][1]
    push!(ycandidates, [0.5, 0.5])

    pressure_seeds = [
        1.0e6, 3.0e6, 3.0e5, 1.0e7,
        1.0e5, 3.0e7, 3.0e4, 1.0e8
    ]

    for P0 in pressure_seeds
        for y0 in ycandidates
            result = _successive_bubble(T, P0, y0, x, mm, ss, ee, kk)
            if result !== nothing
                return (
                    P_Pa = result.P,
                    y_vapor = result.y,
                    rho_liquid_mol_m3 = result.liquid.rho,
                    rho_vapor_mol_m3 = result.vapor.rho,
                    converged = true
                )
            end
        end
    end

    for P0 in pressure_seeds
        for y0 in ycandidates
            result = _newton_bubble(T, P0, y0, x, mm, ss, ee, kk)
            if result !== nothing
                return (
                    P_Pa = result.P,
                    y_vapor = result.y,
                    rho_liquid_mol_m3 = result.liquid.rho,
                    rho_vapor_mol_m3 = result.vapor.rho,
                    converged = true
                )
            end
        end
    end

    return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )
end

end