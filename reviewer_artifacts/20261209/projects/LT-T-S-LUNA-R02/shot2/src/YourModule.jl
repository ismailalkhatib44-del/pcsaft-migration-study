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

const B0 = [0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _arrays(T, x, m, sigma, eps, kij; masses=nothing)
    T > 0 || throw(ArgumentError("temperature must be positive"))

    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(eps))
    n = length(xx)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))

    all(isfinite, xx) && all(isfinite, mm) &&
        all(isfinite, ss) && all(isfinite, ee) ||
        throw(ArgumentError("component inputs must be finite"))

    all(xx .>= 0) || throw(ArgumentError("mole fractions must be nonnegative"))
    all(mm .> 0) || throw(ArgumentError("segment numbers must be positive"))
    all(ss .> 0) || throw(ArgumentError("segment diameters must be positive"))
    all(ee .> 0) || throw(ArgumentError("segment energies must be positive"))

    sx = sum(xx)
    sx > 0 || throw(ArgumentError("mole fractions must have a positive sum"))
    xx ./= sx

    K = Matrix{Float64}(kij)
    size(K) == (n, n) || throw(ArgumentError("kij must be an n×n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(K - transpose(K))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))

    for i in 1:n
        abs(K[i, i]) <= 1e-10 ||
            throw(ArgumentError("kij diagonal must be zero"))
    end

    if masses !== nothing
        M = Float64.(collect(masses))
        length(M) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
        all(isfinite, M) && all(M .> 0) ||
            throw(ArgumentError("molar masses must be positive and finite"))
    end

    return xx, mm, ss, ee, K
end

function _coeffs(mbar, c0, c1, c2)
    q1 = (mbar - 1.0) / mbar
    q2 = q1 * (mbar - 2.0) / mbar
    return c0 .+ q1 .* c1 .+ q2 .* c2
end

function _eos(T, rho_num, x, m, sigma, eps, kij)
    rho_num > 0 || return (valid=false,)

    n = length(x)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
    mbar = dot(x, m)

    s0 = dot(x .* m, ones(n))
    s1 = dot(x .* m, d)
    s2 = dot(x .* m, d.^2)
    s3 = dot(x .* m, d.^3)

    z0 = PI / 6.0 * rho_num * s0
    z1 = PI / 6.0 * rho_num * s1
    z2 = PI / 6.0 * rho_num * s2
    z3 = PI / 6.0 * rho_num * s3

    z0 > 0 && 0 < z3 < 1 ||
        return (valid=false,)

    om = 1.0 - z3

    zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 * z2^3 - z3 * z2^3) / (z0 * om^3)

    gii = zeros(n)
    rhodg = zeros(n)

    for i in 1:n
        di = d[i] / 2.0
        gii[i] = 1.0 / om +
                  3.0 * di * z2 / om^2 +
                  2.0 * di^2 * z2^2 / om^3

        rhodg[i] = z3 / om^2 +
                   di * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                   di^2 * (4.0 * z2^2 / om^3 +
                            6.0 * z2^2 * z3 / om^4)
    end

    all(isfinite, gii) && all(gii .> 0) ||
        return (valid=false,)

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    c1den = 1.0 +
             mbar * (8.0*z3 - 2.0*z3^2) / om^4 +
             (1.0 - mbar) *
             (20.0*z3 - 27.0*z3^2 + 12.0*z3^3 - 2.0*z3^4) /
             (om^2 * (2.0 - z3)^2)

    C1 = 1.0 / c1den

    C2 = -C1^2 * (
        mbar * (-4.0*z3^2 + 20.0*z3 + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0*z3^3 + 12.0*z3^2 - 48.0*z3 + 40.0) /
        (om^3 * (2.0 - z3)^3)
    )

    ai = _coeffs(mbar, A0, A1, A2)
    bi = _coeffs(mbar, B0, B1, B2)

    I1 = 0.0
    I2 = 0.0
    dI1 = 0.0
    dI2 = 0.0

    for j in 0:6
        p = z3^j
        I1 += ai[j + 1] * p
        I2 += bi[j + 1] * p
        dI1 += ai[j + 1] * (j + 1) * p
        dI2 += bi[j + 1] * (j + 1) * p
    end

    m2es3 = 0.0
    m2e2s3 = 0.0

    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(eps[i] * eps[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        m2es3 += w * eij / T
        m2e2s3 += w * (eij / T)^2
    end

    zdisp = -2.0 * PI * rho_num * dI1 * m2es3 -
            PI * rho_num * mbar *
            (C1 * dI2 + C2 * z3 * I2) * m2e2s3

    Z = 1.0 + zhc + zdisp
    isfinite(Z) && Z > 0 || return (valid=false,)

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

    return (valid=true, Z=Z, a=a, eta=z3, d=d, gii=gii,
            rho_num=rho_num)
end

function _pressure_from_eta(T, eta, x, m, sigma, eps, kij)
    0 < eta < 1 || return (valid=false,)

    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* eps ./ T))
    denom = dot(x .* m, d.^3)
    denom > 0 || return (valid=false,)

    rho_num = 6.0 * eta / (PI * denom)
    e = _eos(T, rho_num, x, m, sigma, eps, kij)
    e.valid || return (valid=false,)

    P = R * T * e.Z * rho_num / NA_A3
    isfinite(P) && P > 0 ||
        return (valid=false,)

    return (valid=true, P=P, rho_num=rho_num, eos=e)
end

function _roots(T, P, x, m, sigma, eps, kij)
    P > 0 || return Float64[]

    grid = vcat(
        collect(10.0 .^ range(-12.0, log10(0.03), length=420)),
        collect(range(0.03, 0.7400, length=760))
    )

    vals = fill(NaN, length(grid))

    for k in eachindex(grid)
        q = _pressure_from_eta(T, grid[k], x, m, sigma, eps, kij)
        if q.valid
            vals[k] = q.P - P
        end
    end

    roots = Float64[]

    for k in 1:(length(grid) - 1)
        f1 = vals[k]
        f2 = vals[k + 1]

        isfinite(f1) && isfinite(f2) || continue

        if f1 == 0.0
            push!(roots, grid[k])
            continue
        end

        f1 * f2 < 0 || continue

        a = grid[k]
        b = grid[k + 1]
        fa = f1

        for _ in 1:90
            c = 0.5 * (a + b)
            q = _pressure_from_eta(T, c, x, m, sigma, eps, kij)
            q.valid || break

            fc = q.P - P

            if abs(fc) / P < 1e-12 || abs(b - a) < 1e-13
                a = c
                b = c
                break
            elseif fa * fc <= 0
                b = c
            else
                a = c
                fa = fc
            end
        end

        push!(roots, 0.5 * (a + b))
    end

    sort!(roots)

    unique_roots = Float64[]
    for r in roots
        isempty(unique_roots) ||
            abs(r - unique_roots[end]) <= 1e-8 && continue
        push!(unique_roots, r)
    end

    return unique_roots
end

function _selected_root(T, P, x, m, sigma, eps, kij, phase)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, x, m, sigma, eps, kij)
    isempty(roots) && return nothing

    ph == "vapor" && return first(roots)
    ph == "liquid" && return last(roots)

    best = first(roots)
    bestg = Inf

    for eta in roots
        q = _pressure_from_eta(T, eta, x, m, sigma, eps, kij)
        q.valid || continue
        z = q.eos.Z
        z > 0 || continue

        g = q.eos.a + z - 1.0 - log(z)
        if g < bestg
            bestg = g
            best = eta
        end
    end

    return isfinite(bestg) ? best : nothing
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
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
    P_Pa > 0 || throw(ArgumentError("pressure must be positive"))

    xx, mm, ss, ee, K = _arrays(
        T_K, x, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    n = length(xx)
    eta = _selected_root(T_K, P_Pa, xx, mm, ss, ee, K, phase)
    eta === nothing && return _failed_state(n)

    q = _pressure_from_eta(T_K, eta, xx, mm, ss, ee, K)
    q.valid || return _failed_state(n)

    e = q.eos
    rho_mol = q.rho_num / NA_A3
    masses = Float64.(collect(molar_mass_g_mol))
    rho_mass = rho_mol * dot(xx, masses) / 1000.0

    hT = 1.0e-4 * T_K
    ep = _eos(T_K + hT, q.rho_num, xx, mm, ss, ee, K)
    em = _eos(T_K - hT, q.rho_num, xx, mm, ss, ee, K)
    ep.valid && em.valid || return _failed_state(n)

    dadT = (ep.a - em.a) / (2.0 * hT)

    Ares = R * T_K * e.a
    Hres = R * T_K * (-T_K * dadT + e.Z - 1.0)
    Sres = R * (-e.a - T_K * dadT)

    da = zeros(n)

    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(xx[k]))
        xp = copy(xx)
        xm = copy(xx)

        if xx[k] > h
            xp[k] += h
            xm[k] -= h
            epx = _eos(T_K, q.rho_num, xp, mm, ss, ee, K)
            emx = _eos(T_K, q.rho_num, xm, mm, ss, ee, K)
            epx.valid && emx.valid || return _failed_state(n)
            da[k] = (epx.a - emx.a) / (2.0 * h)
        else
            xp[k] += h
            epx = _eos(T_K, q.rho_num, xp, mm, ss, ee, K)
            epx.valid || return _failed_state(n)
            da[k] = (epx.a - e.a) / h
        end
    end

    sumda = dot(xx, da)
    mures = e.a .+ e.Z .- 1.0 .+ da .- sumda
    lnphi = mures .- log(e.Z)
    phi = exp.(lnphi)

    return (
        rho_mol_m3=rho_mol,
        rho_kg_m3=rho_mass,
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
    rho_mol_m3 > 0 || throw(ArgumentError("molar density must be positive"))

    xx, mm, ss, ee, K = _arrays(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    e = _eos(T_K, rho_mol_m3 * NA_A3, xx, mm, ss, ee, K)

    e.valid || return (
        P_Pa=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        converged=false
    )

    return (
        P_Pa=R * T_K * rho_mol_m3 * e.Z,
        Z=e.Z,
        Ares_J_mol=R * T_K * e.a,
        converged=true
    )
end

function _logistic(v)
    v >= 0 ? 1.0 / (1.0 + exp(-v)) :
             exp(v) / (1.0 + exp(v))
end

function _logit(y)
    log(y / (1.0 - y))
end

function _bubble_residual(T, P, x, m, sigma, eps, kij, y1)
    y1 = clamp(y1, 1.0e-10, 1.0 - 1.0e-10)
    y = [y1, 1.0 - y1]

    L = evaluate_state(T, P, x, m, sigma, eps, [1.0, 1.0], kij, "liquid")
    V = evaluate_state(T, P, y, m, sigma, eps, [1.0, 1.0], kij, "vapor")

    L.converged && V.converged || return nothing

    r1 = log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1]
    r2 = log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2]

    return (r=[r1, r2], L=L, V=V)
end

function _bubble_attempt(T, x, m, sigma, eps, kij, P0, y0)
    u = log(P0)
    v = _logit(clamp(y0, 1.0e-8, 1.0 - 1.0e-8))

    for _ in 1:60
        P = exp(u)
        y1 = _logistic(v)
        base = _bubble_residual(T, P, x, m, sigma, eps, kij, y1)
        base === nothing && return nothing

        r = base.r
        max(abs(r[1]), abs(r[2])) < 2.0e-8 &&
            return (P=P, y=[y1, 1.0 - y1], L=base.L, V=base.V)

        hu = 1.0e-4
        hv = 1.0e-4

        ru = _bubble_residual(T, exp(u + hu), x, m, sigma, eps, kij, y1)
        rv = _bubble_residual(T, P, x, m, sigma, eps, kij,
                              _logistic(v + hv))

        (ru === nothing || rv === nothing) && return nothing

        j11 = (ru.r[1] - r[1]) / hu
        j21 = (ru.r[2] - r[2]) / hu
        j12 = (rv.r[1] - r[1]) / hv
        j22 = (rv.r[2] - r[2]) / hv

        det = j11 * j22 - j12 * j21
        abs(det) > 1.0e-14 || return nothing

        du = (-r[1] * j22 + j12 * r[2]) / det
        dv = (-j11 * r[2] + r[1] * j21) / det

        du = clamp(du, -2.0, 2.0)
        dv = clamp(dv, -4.0, 4.0)

        oldnorm = max(abs(r[1]), abs(r[2]))
        accepted = false

        for damp in 0:8
            f = 0.5^damp
            un = clamp(u + f * du, log(1.0), log(1.0e9))
            vn = clamp(v + f * dv, -30.0, 30.0)

            trial = _bubble_residual(
                T, exp(un), x, m, sigma, eps, kij, _logistic(vn)
            )

            if trial !== nothing &&
               max(abs(trial.r[1]), abs(trial.r[2])) < oldnorm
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
    x, mm, ss, ee, K = _arrays(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol
    )

    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    0.0 < x[1] < 1.0 ||
        throw(ArgumentError("binary liquid composition must be interior"))

    pressures = [1.0e3, 1.0e4, 3.0e4, 1.0e5, 3.0e5,
                 1.0e6, 3.0e6, 1.0e7]
    vapor_starts = [x[1], 0.05, 0.2, 0.5, 0.8, 0.95]

    for P0 in pressures, y0 in vapor_starts
        ans = _bubble_attempt(T_K, x, mm, ss, ee, K, P0, y0)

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

    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

end