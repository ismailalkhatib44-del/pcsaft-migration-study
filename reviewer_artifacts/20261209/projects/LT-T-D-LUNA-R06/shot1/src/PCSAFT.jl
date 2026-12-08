module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const ETA_LIMIT = 0.74045

const ACONST = [
     0.9105631445   -0.3084016918  -0.0906148351
     0.6361281449    0.1860531159   0.4527842806
     2.6861347891   -2.5030047259   0.5962700728
   -26.547362491    21.419793629   -1.7241829131
    97.759208784   -65.255885330   -4.1302112531
  -159.59154087     83.318680481  13.776631870
    91.297774084   -33.746922930   -8.6728470368
]

const BCONST = [
     0.7240946941   -0.5755498075   0.0976883116
     2.2382791861    0.6995095521   -0.2557574982
    -4.0025849485    3.8925673390   -9.1558561530
   -21.003576815   -17.215471648   20.642075974
    26.855641363   192.67226447   -38.804430052
   206.55133841   -161.82646165   93.626774077
  -355.60235612   -165.20769346   -29.666905585
]

function _finite_vector(value, name)
    v = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$name must be a numeric vector"))
    end
    isempty(v) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, v) || throw(ArgumentError("$name contains non-finite values"))
    return v
end

function _phase_string(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return p
end

function _prepare(x, m, sigma, epsilon, kij; masses=nothing)
    xv = _finite_vector(x, "x")
    mv = _finite_vector(m, "m")
    sv = _finite_vector(sigma, "sigma_A")
    ev = _finite_vector(epsilon, "epsilon_K")
    n = length(xv)

    length(mv) == n || throw(ArgumentError("m, x, sigma_A, and epsilon_K must have equal lengths"))
    length(sv) == n || throw(ArgumentError("m, x, sigma_A, and epsilon_K must have equal lengths"))
    length(ev) == n || throw(ArgumentError("m, x, sigma_A, and epsilon_K must have equal lengths"))

    all(xv .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 || throw(ArgumentError("mole fractions must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must be sum-normalized"))
    xv ./= sx

    all(mv .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(sv .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ev .> 0.0) || throw(ArgumentError("segment energies must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a square numeric matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions $(n)×$(n)"))

    kv = try
        Float64.(Matrix(kij))
    catch
        throw(ArgumentError("kij must be a numeric matrix"))
    end

    all(isfinite, kv) || throw(ArgumentError("kij contains non-finite values"))
    maximum(abs.(kv .- transpose(kv))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    for i in 1:n
        abs(kv[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
    end

    massv = nothing
    if masses !== nothing
        massv = _finite_vector(masses, "molar_mass_g_mol")
        length(massv) == n ||
            throw(ArgumentError("molar_mass_g_mol must have the same length as x"))
        all(massv .> 0.0) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return xv, mv, sv, ev, kv, massv
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    T > 0.0 || return nothing
    rho_mol > 0.0 || return nothing

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    sumd3 = sum(x .* m .* d.^3)
    sumd3 > 0.0 || return nothing

    rho_num = rho_mol * N_A / ANGSTROM3_PER_M3
    eta = (pi / 6.0) * rho_num * sumd3
    eta > 0.0 && eta < ETA_LIMIT || return nothing

    xi0 = (pi / 6.0) * rho_num * sum(x .* m)
    xi1 = (pi / 6.0) * rho_num * sum(x .* m .* d)
    xi2 = (pi / 6.0) * rho_num * sum(x .* m .* d.^2)
    xi3 = (pi / 6.0) * rho_num * sum(x .* m .* d.^3)
    xi0 > 0.0 || return nothing

    om = 1.0 - xi3
    om > 0.0 || return nothing

    zhs = xi3 / om +
          3.0 * xi1 * xi2 / (xi0 * om^2) +
          (3.0 * xi2^3 - xi3 * xi2^3) / (xi0 * om^3)

    gii = similar(d)
    rho_dgii = similar(d)

    for i in eachindex(d)
        dij = 0.5 * d[i]
        gii[i] = 1.0 / om +
                  dij * 3.0 * xi2 / om^2 +
                  dij^2 * 2.0 * xi2^2 / om^3

        rho_dgii[i] = xi3 / om^2 +
                       dij * (3.0 * xi2 / om^2 + 6.0 * xi2 * xi3 / om^3) +
                       dij^2 * (4.0 * xi2^2 / om^3 +
                                6.0 * xi2^2 * xi3 / om^4)
    end

    mbar = sum(x .* m)
    mbar > 0.0 || return nothing

    zhc = mbar * zhs
    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    c1 = 1.0 / (
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        ((1.0 - eta)^2 * (2.0 - eta)^2)
    )

    avec = ACONST[:, 1] .+
           ((mbar - 1.0) / mbar) .* ACONST[:, 2] .+
           ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* ACONST[:, 3]

    bvec = BCONST[:, 1] .+
           ((mbar - 1.0) / mbar) .* BCONST[:, 2] .+
           ((mbar - 1.0) / mbar) * ((mbar - 2.0) / mbar) .* BCONST[:, 3]

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 0:6
        p = eta^j
        I1 += avec[j + 1] * p
        I2 += bvec[j + 1] * p
        d_eta_I1 += avec[j + 1] * (j + 1.0) * p
        d_eta_I2 += bvec[j + 1] * (j + 1.0) * p
    end

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    n = length(x)
    sigmaij = Matrix{Float64}(undef, n, n)
    epsij = Matrix{Float64}(undef, n, n)
    m2epssig3 = 0.0
    m2eps2sig3 = 0.0

    for i in 1:n
        for j in 1:n
            sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
            epsij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])

            weight = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
            m2epssig3 += weight * epsij[i, j] / T
            m2eps2sig3 += weight * (epsij[i, j] / T)^2
        end
    end

    zdisp = -2.0 * pi * rho_num * d_eta_I1 * m2epssig3 -
            pi * rho_num * mbar *
            (c1 * d_eta_I2 + c2 * eta * I2) * m2eps2sig3

    Z = 1.0 + zhc + zdisp
    isfinite(Z) || return nothing
    Z > 0.0 || return nothing

    ahs = (
        3.0 * xi1 * xi2 / om +
        xi2^3 / (xi3 * om^2) +
        (xi2^3 / xi3^2 - xi0) * log(om)
    ) / xi0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho_num * I1 * m2epssig3 -
            pi * rho_num * mbar * c1 * I2 * m2eps2sig3

    ared = ahc + adisp
    isfinite(ared) || return nothing

    return (
        rho_num = rho_num,
        eta = eta,
        Z = Z,
        ared = ared,
        Ares_J_mol = R * T * ared,
        pressure_Pa = rho_mol * R * T * Z,
        d = d,
        gii = gii,
        mbar = mbar
    )
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    s = sum(x .* m .* d.^3)
    return eta * 6.0 / (pi * s) * ANGSTROM3_PER_M3 / N_A
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c === nothing && return (NaN, NaN)
    return c.pressure_Pa, rho
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    P > 0.0 || return Float64[]

    eta_hi = ETA_LIMIT - 1.0e-7
    etas = Float64[]

    for q in 0:120
        exponent = -14.0 + 11.0 * q / 120.0
        push!(etas, 10.0^exponent)
    end

    for q in 1:280
        push!(etas, 1.0e-3 + (eta_hi - 1.0e-3) * q / 280.0)
    end

    roots = Float64[]
    prev_eta = etas[1]
    prev_p, _ = _pressure_at_eta(T, prev_eta, x, m, sigma, epsilon, kij)
    prev_f = prev_p - P

    for eta in etas[2:end]
        p, _ = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
        f = p - P

        if isfinite(f) && isfinite(prev_f)
            if abs(f) <= max(1.0e-5, 1.0e-10 * P)
                push!(roots, eta)
            elseif prev_f * f < 0.0
                lo = prev_eta
                hi = eta
                flo = prev_f

                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    pmid, _ = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij)
                    fmid = pmid - P

                    if !isfinite(fmid)
                        hi = mid
                        continue
                    end

                    if abs(fmid) <= max(1.0e-5, 1.0e-10 * P) ||
                       abs(hi - lo) <= 1.0e-12 * max(1.0, mid)
                        lo = mid
                        hi = mid
                        break
                    end

                    if flo * fmid <= 0.0
                        hi = mid
                    else
                        lo = mid
                        flo = fmid
                    end
                end

                push!(roots, 0.5 * (lo + hi))
            end
        end

        prev_eta = eta
        prev_f = f
    end

    sort!(roots)

    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-6 * max(1.0, root)
            push!(unique_roots, root)
        end
    end

    return unique_roots
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, base)
    n = length(x)
    da = zeros(Float64, n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))

        if x[k] > h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h

            cp = _core(T, rho, xp, m, sigma, epsilon, kij)
            cm = _core(T, rho, xm, m, sigma, epsilon, kij)
            (cp === nothing || cm === nothing) && return nothing

            da[k] = (cp.ared - cm.ared) / (2.0 * h)
        else
            xp = copy(x)
            xp[k] += h

            cp = _core(T, rho, xp, m, sigma, epsilon, kij)
            cp === nothing && return nothing

            da[k] = (cp.ared - base.ared) / h
        end
    end

    logz = log(base.Z)
    lnphi = similar(x)

    for k in 1:n
        mu = base.ared + base.Z - 1.0 + da[k] - dot(x, da)
        lnphi[k] = mu - logz
    end

    all(isfinite, lnphi) || return nothing
    return lnphi
end

function _state_internal(T, P, x, m, sigma, epsilon, kij, phase; with_phi=true)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    selected = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        best_root = first(roots)
        best_g = Inf

        for root in roots
            rho = _rho_from_eta(T, root, x, m, sigma, epsilon)
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            c === nothing && continue

            g = c.ared + c.Z - 1.0 - log(c.Z)
            if g < best_g
                best_g = g
                best_root = root
            end
        end

        best_root
    end

    rho = _rho_from_eta(T, selected, x, m, sigma, epsilon)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    c === nothing && return nothing

    lnphi = with_phi ? _lnphi(T, rho, x, m, sigma, epsilon, kij, c) : nothing
    with_phi && lnphi === nothing && return nothing

    return (rho = rho, core = c, lnphi = lnphi, eta = selected)
end

function _thermo(T, rho, x, m, sigma, epsilon, kij, c)
    h = max(1.0e-5, 1.0e-4 * T)

    cm = _core(T - h, rho, x, m, sigma, epsilon, kij)
    cp = _core(T + h, rho, x, m, sigma, epsilon, kij)
    (cm === nothing || cp === nothing) && return (NaN, NaN)

    dadt = (cp.ared - cm.ared) / (2.0 * h)
    hres = R * T * (-T * dadt + c.Z - 1.0)

    # Residual entropy at fixed density and composition.
    sres = R * (-T * dadt - c.ared)

    return hres, sres
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    xv, mv, sv, ev, kv, _ = _prepare(x, m, sigma_A, epsilon_K, kij)
    c = _core(T, rho, xv, mv, sv, ev, kv)

    if c === nothing
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false,
            message = "density is outside the physical PC-SAFT packing range"
        )
    end

    return (
        P_Pa = c.pressure_Pa,
        Z = c.Z,
        Ares_J_mol = c.Ares_J_mol,
        converged = true
    )
end

function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))

    p = _phase_string(phase)
    xv, mv, sv, ev, kv, massv =
        _prepare(x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)

    state = _state_internal(T, P, xv, mv, sv, ev, kv, p)
    n = length(xv)

    if state === nothing
        return (
            rho_mol_m3 = NaN,
            mass_density_kg_m3 = NaN,
            rho_mass_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = fill(NaN, n),
            phi = fill(NaN, n),
            converged = false,
            message = "no physical density root was found"
        )
    end

    hres, sres = _thermo(T, state.rho, xv, mv, sv, ev, kv, state.core)
    mass_density = state.rho * dot(xv, massv) / 1000.0

    if !isfinite(hres) || !isfinite(sres)
        return (
            rho_mol_m3 = state.rho,
            mass_density_kg_m3 = mass_density,
            rho_mass_kg_m3 = mass_density,
            Z = state.core.Z,
            Ares_J_mol = state.core.Ares_J_mol,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = state.lnphi,
            phi = exp.(state.lnphi),
            converged = false,
            message = "temperature derivative failed"
        )
    end

    return (
        rho_mol_m3 = state.rho,
        mass_density_kg_m3 = mass_density,
        rho_mass_kg_m3 = mass_density,
        Z = state.core.Z,
        Ares_J_mol = state.core.Ares_J_mol,
        Hres_J_mol = hres,
        Sres_J_mol_K = sres,
        lnphi = state.lnphi,
        phi = exp.(state.lnphi),
        converged = true
    )
end

function _logistic(v)
    if v >= 0.0
        z = exp(-v)
        return 1.0 / (1.0 + z)
    else
        z = exp(v)
        return z / (1.0 + z)
    end
end

function _bubble_residual(u, v, T, xl, m, sigma, epsilon, kij)
    p = exp(clamp(u, log(1.0e-3), log(1.0e10)))
    y1 = clamp(_logistic(v), 1.0e-10, 1.0 - 1.0e-10)
    y = [y1, 1.0 - y1]

    sl = _state_internal(T, p, xl, m, sigma, epsilon, kij, "liquid")
    sv = _state_internal(T, p, y, m, sigma, epsilon, kij, "vapor")
    (sl === nothing || sv === nothing) && return nothing

    f = log.(xl) .+ sl.lnphi .- log.(y) .- sv.lnphi
    all(isfinite, f) || return nothing

    return f, sl, sv, p, y
end

function _solve_bubble_attempt(u0, v0, T, xl, m, sigma, epsilon, kij)
    u = u0
    v = v0

    for _ in 1:60
        current = _bubble_residual(u, v, T, xl, m, sigma, epsilon, kij)
        current === nothing && return nothing

        f, sl, sv, p, y = current
        normf = maximum(abs.(f))
        normf < 1.0e-8 && return current

        h = 1.0e-4
        rp = _bubble_residual(u + h, v, T, xl, m, sigma, epsilon, kij)
        rm = _bubble_residual(u - h, v, T, xl, m, sigma, epsilon, kij)
        sp = _bubble_residual(u, v + h, T, xl, m, sigma, epsilon, kij)
        sm = _bubble_residual(u, v - h, T, xl, m, sigma, epsilon, kij)

        (rp === nothing || rm === nothing || sp === nothing || sm === nothing) &&
            return nothing

        ju = (rp[1] .- rm[1]) ./ (2.0 * h)
        jv = (sp[1] .- sm[1]) ./ (2.0 * h)

        detj = ju[1] * jv[2] - ju[2] * jv[1]
        abs(detj) > 1.0e-14 || return nothing

        du = (-f[1] * jv[2] + f[2] * jv[1]) / detj
        dv = (-ju[1] * f[2] + ju[2] * f[1]) / detj

        accepted = false
        lambda = 1.0
        oldnorm = normf

        for _ in 1:12
            un = clamp(u + lambda * du, log(1.0e-3), log(1.0e10))
            vn = clamp(v + lambda * dv, -25.0, 25.0)
            trial = _bubble_residual(un, vn, T, xl, m, sigma, epsilon, kij)

            if trial !== nothing && maximum(abs.(trial[1])) < oldnorm
                u = un
                v = vn
                accepted = true
                break
            end

            lambda *= 0.5
        end

        accepted || return nothing
    end

    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))

    xl, mv, sv, ev, kv, _ =
        _prepare(x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)

    length(xl) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    all((xl .> 0.0) .& (xl .< 1.0)) ||
        throw(ArgumentError("bubble-point liquid composition must contain two interior fractions"))

    x1 = xl[1]
    yguesses = unique(clamp.(
        [x1, 0.05, 0.20, 0.50, 0.80, 0.95],
        1.0e-8,
        1.0 - 1.0e-8
    ))

    pguesses = [1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8]
    best = nothing
    bestnorm = Inf

    for pg in pguesses
        for yg in yguesses
            v0 = log(yg / (1.0 - yg))
            result = _solve_bubble_attempt(
                log(pg), v0, T, xl, mv, sv, ev, kv
            )

            if result !== nothing
                normf = maximum(abs.(result[1]))

                if normf < bestnorm
                    best = result
                    bestnorm = normf
                end

                bestnorm < 1.0e-8 && break
            end
        end

        bestnorm < 1.0e-8 && break
    end

    if best === nothing || bestnorm >= 1.0e-7
        return (
            P_Pa = NaN,
            y_vapor = [NaN, NaN],
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false,
            message = "bubble-point fugacity equations did not converge"
        )
    end

    _, sl, sv, p, y = best

    return (
        P_Pa = p,
        y_vapor = y,
        rho_liquid_mol_m3 = sl.rho,
        rho_vapor_mol_m3 = sv.rho,
        converged = true
    )
end

end