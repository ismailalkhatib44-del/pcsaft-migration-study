module YourModule

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NA_A3 = N_A * 1.0e-30
const PI = π

const A0 = [0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084]
const A1 = [-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930]
const A2 = [-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368]

const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.215576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _vector(v, n, label)
    if v isa Number
        n == 1 || throw(ArgumentError("$label must be a vector of length $n"))
        return [Float64(v)]
    end
    a = Float64.(collect(v))
    length(a) == n || throw(ArgumentError("$label must have length $n"))
    return a
end

function _validate(T, x, m, sigma, epsilon, kij; masses=nothing)
    t = Float64(T)
    t > 0.0 || throw(ArgumentError("temperature must be positive"))

    xx = Float64.(collect(x))
    n = length(xx)
    n > 0 || throw(ArgumentError("at least one component is required"))

    mm = _vector(m, n, "m")
    ss = _vector(sigma, n, "sigma_A")
    ee = _vector(epsilon, n, "epsilon_K")

    all(isfinite, xx) && all(isfinite, mm) &&
        all(isfinite, ss) && all(isfinite, ee) ||
        throw(ArgumentError("component inputs must be finite"))

    all(xx .>= 0.0) || throw(ArgumentError("mole fractions must be nonnegative"))
    all(mm .> 0.0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0.0) || throw(ArgumentError("segment energies must be positive"))

    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("mole fractions must have a positive sum"))
    xx ./= sx

    K = Float64.(kij)
    ndims(K) == 2 || throw(ArgumentError("kij must be an n×n matrix"))
    size(K) == (n, n) || throw(ArgumentError("kij must be an n×n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    M = nothing
    if masses !== nothing
        M = _vector(masses, n, "molar_mass_g_mol")
        all(isfinite, M) && all(M .> 0.0) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    return t, xx, mm, ss, ee, K, M
end

function _coefficients(mbar, c0, c1, c2)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    return c0 .+ q1 .* c1 .+ q2 .* c2
end

function _eos(T, rho_num, x, m, sigma, epsilon, kij)
    rho_num > 0.0 || return (valid=false,)

    n = length(x)
    mbar = dot(x, m)
    mbar > 0.0 || return (valid=false,)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))

    s0 = sum(x .* m)
    s1 = sum(x .* m .* d)
    s2 = sum(x .* m .* d.^2)
    s3 = sum(x .* m .* d.^3)

    z0 = PI * rho_num * s0 / 6.0
    z1 = PI * rho_num * s1 / 6.0
    z2 = PI * rho_num * s2 / 6.0
    z3 = PI * rho_num * s3 / 6.0

    z0 > 0.0 && z3 > 0.0 && z3 < 1.0 ||
        return (valid=false,)

    om = 1.0 - z3

    zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = zeros(n)
    rho_dgii = zeros(n)

    for i in 1:n
        di = d[i] / 2.0
        gii[i] = 1.0 / om +
                 3.0 * di * z2 / om^2 +
                 2.0 * di^2 * z2^2 / om^3

        rho_dgii[i] = z3 / om^2 +
                      di * (3.0 * z2 / om^2 +
                            6.0 * z2 * z3 / om^3) +
                      di^2 * (4.0 * z2^2 / om^3 +
                              6.0 * z2^2 * z3 / om^4)
    end

    all(isfinite, gii) && all(gii .> 0.0) ||
        return (valid=false,)

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    c1den = 1.0 +
             mbar * (8.0 * z3 - 2.0 * z3^2) / om^4 +
             (1.0 - mbar) *
             (20.0 * z3 - 27.0 * z3^2 + 12.0 * z3^3 - 2.0 * z3^4) /
             (om^2 * (2.0 - z3)^2)

    isfinite(c1den) && abs(c1den) > eps(Float64) ||
        return (valid=false,)

    C1 = 1.0 / c1den

    C2 = -C1^2 * (
        mbar * (-4.0 * z3^2 + 20.0 * z3 + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * z3^3 + 12.0 * z3^2 - 48.0 * z3 + 40.0) /
        (om^3 * (2.0 - z3)^3)
    )

    ai = _coefficients(mbar, A0, A1, A2)
    bi = _coefficients(mbar, B0, B1, B2)

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0

    for j in 0:6
        p = z3^j
        I1 += ai[j + 1] * p
        I2 += bi[j + 1] * p
        d_eta_I1 += ai[j + 1] * (j + 1.0) * p
        d_eta_I2 += bi[j + 1] * (j + 1.0) * p
    end

    m2es3 = 0.0
    m2e2s3 = 0.0

    for i in 1:n
        for j in 1:n
            sij = 0.5 * (sigma[i] + sigma[j])
            eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            w = x[i] * x[j] * m[i] * m[j] * sij^3
            m2es3 += w * eij / T
            m2e2s3 += w * (eij / T)^2
        end
    end

    zdisp = -2.0 * PI * rho_num * d_eta_I1 * m2es3 -
            PI * rho_num * mbar *
            (C1 * d_eta_I2 + C2 * z3 * I2) * m2e2s3

    Z = 1.0 + zhc + zdisp
    isfinite(Z) && Z > 0.0 || return (valid=false,)

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / z3 / om^2 +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i]) for i in 1:n)

    adisp = -2.0 * PI * rho_num * I1 * m2es3 -
            PI * rho_num * mbar * C1 * I2 * m2e2s3

    a = ahc + adisp
    isfinite(a) || return (valid=false,)

    return (
        valid=true,
        Z=Z,
        a=a,
        eta=z3,
        rho_num=rho_num
    )
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    eta > 0.0 && eta < 0.7404 || return (valid=false,)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    denom = dot(x .* m, d.^3)
    denom > 0.0 || return (valid=false,)

    rho_num = 6.0 * eta / (PI * denom)
    e = _eos(T, rho_num, x, m, sigma, epsilon, kij)
    e.valid || return (valid=false,)

    P = R * T * e.Z * rho_num / NA_A3
    isfinite(P) && P > 0.0 ||
        return (valid=false,)

    return (valid=true, P=P, rho_num=rho_num, eos=e)
end

function _roots(T, P, x, m, sigma, epsilon, kij)
    P > 0.0 || return Float64[]

    grid = vcat(
        collect(10.0 .^ range(-12.0, log10(0.02), length=220)),
        collect(range(0.02, 0.7395, length=700))
    )

    values = fill(NaN, length(grid))

    for k in eachindex(grid)
        q = _pressure_eta(T, grid[k], x, m, sigma, epsilon, kij)
        if q.valid
            values[k] = q.P - P
        end
    end

    roots = Float64[]

    for k in 1:(length(grid) - 1)
        f1 = values[k]
        f2 = values[k + 1]

        isfinite(f1) && isfinite(f2) || continue

        if f1 == 0.0
            push!(roots, grid[k])
            continue
        end

        f1 * f2 < 0.0 || continue

        lo = grid[k]
        hi = grid[k + 1]
        flo = f1
        good = true

        for _ in 1:100
            mid = 0.5 * (lo + hi)
            q = _pressure_eta(T, mid, x, m, sigma, epsilon, kij)

            if !q.valid
                good = false
                break
            end

            fm = q.P - P

            if abs(fm) / P < 1.0e-12 || abs(hi - lo) < 1.0e-13
                lo = mid
                hi = mid
                break
            elseif flo * fm <= 0.0
                hi = mid
            else
                lo = mid
                flo = fm
            end
        end

        good && push!(roots, 0.5 * (lo + hi))
    end

    if isfinite(values[end]) && values[end] == 0.0
        push!(roots, grid[end])
    end

    sort!(roots)

    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) ||
           abs(r - unique_roots[end]) > 1.0e-7 * max(1.0, abs(r))
            push!(unique_roots, r)
        end
    end

    return unique_roots
end

function _selected_root(T, P, x, m, sigma, epsilon, kij, phase)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    ph == "vapor" && return first(roots)
    ph == "liquid" && return last(roots)

    best = nothing
    bestg = Inf

    for eta in roots
        q = _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
        q.valid || continue

        g = q.eos.a + q.eos.Z - 1.0 - log(q.eos.Z)
        if isfinite(g) && g < bestg
            bestg = g
            best = eta
        end
    end

    return best
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        rho_mass_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        phi=fill(NaN, n),
        lnphi=fill(NaN, n),
        eta=NaN,
        converged=false
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = Float64(P_Pa)
    p > 0.0 || throw(ArgumentError("pressure must be positive"))

    T, xx, mm, ss, ee, K, masses =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)

    n = length(xx)
    eta = _selected_root(T, p, xx, mm, ss, ee, K, phase)
    eta === nothing && return _failed_state(n)

    q = _pressure_eta(T, eta, xx, mm, ss, ee, K)
    q.valid || return _failed_state(n)

    e = q.eos
    rho_mol = q.rho_num / NA_A3
    rho_mass = rho_mol * dot(xx, masses) / 1000.0

    hT = 1.0e-4 * T
    ep = _eos(T + hT, q.rho_num, xx, mm, ss, ee, K)
    em = _eos(T - hT, q.rho_num, xx, mm, ss, ee, K)
    ep.valid && em.valid || return _failed_state(n)

    dadT = (ep.a - em.a) / (2.0 * hT)

    Ares = R * T * e.a
    Hres = R * T * (-T * dadT + e.Z - 1.0)
    Sres = R * (-e.a - T * dadT)

    da = zeros(n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(xx[k]))
        xp = copy(xx)
        xm = copy(xx)

        if xx[k] > h
            xp[k] += h
            xm[k] -= h

            epx = _eos(T, q.rho_num, xp, mm, ss, ee, K)
            emx = _eos(T, q.rho_num, xm, mm, ss, ee, K)
            epx.valid && emx.valid || return _failed_state(n)

            da[k] = (epx.a - emx.a) / (2.0 * h)
        else
            xp[k] += h
            epx = _eos(T, q.rho_num, xp, mm, ss, ee, K)
            epx.valid || return _failed_state(n)

            da[k] = (epx.a - e.a) / h
        end
    end

    sumda = dot(xx, da)
    mures = e.a .+ e.Z .- 1.0 .+ da .- sumda
    lnphi = mures .- log(e.Z)
    phi = exp.(lnphi)

    all(isfinite, lnphi) && all(isfinite, phi) ||
        return _failed_state(n)

    return (
        rho_mol_m3=rho_mol,
        rho_kg_m3=rho_mass,
        rho_mass_kg_m3=rho_mass,
        Z=e.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        phi=phi,
        lnphi=lnphi,
        eta=eta,
        converged=true
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    T, xx, mm, ss, ee, K, _ =
        _validate(T_K, x, m, sigma_A, epsilon_K, kij)

    e = _eos(T, rho * NA_A3, xx, mm, ss, ee, K)

    e.valid || return (
        P_Pa=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        converged=false
    )

    return (
        P_Pa=R * T * rho * e.Z,
        Z=e.Z,
        Ares_J_mol=R * T * e.a,
        converged=true
    )
end

function _logistic(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    end
    ev = exp(v)
    return ev / (1.0 + ev)
end

function _logit(y)
    return log(y / (1.0 - y))
end

function _bubble_residual(T, P, x, m, sigma, epsilon, masses, kij, y1)
    y1 = clamp(y1, 1.0e-10, 1.0 - 1.0e-10)
    y = [y1, 1.0 - y1]

    L = evaluate_state(T, P, x, m, sigma, epsilon, masses, kij, "liquid")
    V = evaluate_state(T, P, y, m, sigma, epsilon, masses, kij, "vapor")

    L.converged && V.converged || return nothing

    r1 = log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1]
    r2 = log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2]

    isfinite(r1) && isfinite(r2) ||
        return nothing

    return (r=[r1, r2], L=L, V=V)
end

function _bubble_attempt(T, x, m, sigma, epsilon, masses, kij, P0, y0)
    u = log(P0)
    v = _logit(clamp(y0, 1.0e-8, 1.0 - 1.0e-8))

    for _ in 1:80
        P = exp(u)
        y1 = _logistic(v)

        base = _bubble_residual(T, P, x, m, sigma, epsilon, masses, kij, y1)
        base === nothing && return nothing

        r = base.r
        normr = max(abs(r[1]), abs(r[2]))

        normr < 2.0e-8 &&
            return (P=P, y=[y1, 1.0 - y1], L=base.L, V=base.V)

        hu = 1.0e-4
        hv = 1.0e-4

        ru = _bubble_residual(
            T, exp(u + hu), x, m, sigma, epsilon, masses, kij, y1
        )
        rv = _bubble_residual(
            T, P, x, m, sigma, epsilon, masses, kij,
            _logistic(v + hv)
        )

        (ru === nothing || rv === nothing) && return nothing

        j11 = (ru.r[1] - r[1]) / hu
        j21 = (ru.r[2] - r[2]) / hu
        j12 = (rv.r[1] - r[1]) / hv
        j22 = (rv.r[2] - r[2]) / hv

        det = j11 * j22 - j12 * j21
        isfinite(det) && abs(det) > 1.0e-14 || return nothing

        du = (-r[1] * j22 + j12 * r[2]) / det
        dv = (-j11 * r[2] + r[1] * j21) / det

        du = clamp(du, -2.0, 2.0)
        dv = clamp(dv, -4.0, 4.0)

        accepted = false

        for damp in 0:10
            factor = 0.5^damp
            un = clamp(u + factor * du, log(1.0), log(1.0e10))
            vn = clamp(v + factor * dv, -35.0, 35.0)

            trial = _bubble_residual(
                T, exp(un), x, m, sigma, epsilon, masses, kij,
                _logistic(vn)
            )

            if trial !== nothing &&
               max(abs(trial.r[1]), abs(trial.r[2])) < normr
                u = un
                v = vn
                accepted = true
                break
            end
        end

        accepted || return nothing
    end

    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, K, masses =
        _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    0.0 < x[1] < 1.0 ||
        throw(ArgumentError("binary liquid composition must be interior"))

    pressures = [1.0, 10.0, 100.0, 1.0e3, 1.0e4, 1.0e5,
                 1.0e6, 1.0e7, 1.0e8]
    vapor_starts = [1.0e-5, 1.0e-3, 0.01, 0.05, 0.15,
                    0.35, 0.5, 0.7, 0.9, 0.99, 0.99999]

    for P0 in pressures
        for y0 in vapor_starts
            ans = _bubble_attempt(
                T, x, mm, ss, ee, masses, K, P0, y0
            )

            if ans !== nothing
                return (
                    P_Pa=ans.P,
                    y_vapor=ans.y,
                    rho_liquid_mol_m3=ans.L.rho_mol_m3,
                    rho_vapor_mol_m3=ans.V.rho_mol_m3,
                    converged=true
                )
            end
        end
    end

    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

end