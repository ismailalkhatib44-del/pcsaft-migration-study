module YourModule

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30

const A0 = [
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
]
const A1 = [
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
]
const A2 = [
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
]
const B0 = [
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
]
const B1 = [
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
]
const B2 = [
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
]

function _validate(T, x, m, sigma, epsilon, molar_mass, kij)
    T > 0 || throw(ArgumentError("temperature must be positive"))
    n = length(x)
    n > 0 || throw(ArgumentError("composition must not be empty"))
    length(m) == n || throw(ArgumentError("m and x dimensions differ"))
    length(sigma) == n || throw(ArgumentError("sigma_A and x dimensions differ"))
    length(epsilon) == n || throw(ArgumentError("epsilon_K and x dimensions differ"))
    length(molar_mass) == n || throw(ArgumentError("molar_mass_g_mol and x dimensions differ"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, x) || throw(ArgumentError("composition contains non-finite values"))
    all(x .>= 0) || throw(ArgumentError("composition contains negative mole fractions"))
    sx = sum(x)
    sx > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1) < 1e-6 || throw(ArgumentError("mole fractions must sum to one"))

    all(isfinite, m) && all(m .> 0) || throw(ArgumentError("m must contain positive finite values"))
    all(isfinite, sigma) && all(sigma .> 0) ||
        throw(ArgumentError("sigma_A must contain positive finite values"))
    all(isfinite, epsilon) && all(epsilon .>= 0) ||
        throw(ArgumentError("epsilon_K must contain nonnegative finite values"))
    all(isfinite, molar_mass) && all(molar_mass .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    all(isfinite, kij) || throw(ArgumentError("kij contains non-finite values"))
    maximum(abs, kij - kij') < 1e-10 || throw(ArgumentError("kij must be symmetric"))
    maximum(abs, diag(kij)) < 1e-10 || throw(ArgumentError("kij diagonal must be zero"))
    return Float64.(x) ./ sx, Float64.(m), Float64.(sigma),
           Float64.(epsilon), Float64.(molar_mass), Float64.(kij)
end

function _coefficients(mbar)
    q1 = (mbar - 1) / mbar
    q2 = q1 * (mbar - 2) / mbar
    a = A0 .+ q1 .* A1 .+ q2 .* A2
    b = B0 .+ q1 .* B1 .+ q2 .* B2
    return a, b
end

function _core(T, rho_mol_m3, x, m, sigma, epsilon, kij)
    rho_mol_m3 > 0 || throw(ArgumentError("density must be positive"))

    n = length(x)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    mbar = dot(x, m)
    rhoA = rho_mol_m3 * N_A / ANGSTROM3_PER_M3

    xi = zeros(Float64, 4)
    for q in 0:3
        xi[q + 1] = (pi / 6) * rhoA * dot(x .* m, d .^ q)
    end
    eta = xi[4]
    eta < 0.999999 || throw(ArgumentError("packing fraction is outside the physical range"))

    om = 1 - eta
    zhs = eta / om +
          3 * xi[2] * xi[3] / (xi[1] * om^2) +
          (3 * xi[3]^3 - eta * xi[3]^3) / (xi[1] * om^3)

    gii = zeros(Float64, n)
    rho_dgii = zeros(Float64, n)
    for i in 1:n
        aij = d[i] / 2
        gii[i] = 1 / om +
                  aij * 3 * xi[3] / om^2 +
                  aij^2 * 2 * xi[3]^2 / om^3
        rho_dgii[i] = eta / om^2 +
                      aij * (3 * xi[3] / om^2 + 6 * xi[3] * eta / om^3) +
                      aij^2 * (4 * xi[3]^2 / om^3 + 6 * xi[3]^2 * eta / om^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1) * rho_dgii[i] / gii[i]
    end

    c1den = 1 +
            mbar * (8 * eta - 2 * eta^2) / om^4 +
            (1 - mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
            (om^2 * (2 - eta)^2)
    c1 = 1 / c1den
    c2 = -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / om^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (om^3 * (2 - eta)^3)
    )

    a, b = _coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for q in 0:6
        p = eta^q
        I1 += a[q + 1] * p
        I2 += b[q + 1] * p
        d_eta_I1 += a[q + 1] * (q + 1) * p
        d_eta_I2 += b[q + 1] * (q + 1) * p
    end

    moment1 = 0.0
    moment2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        moment1 += weight * eij / T
        moment2 += weight * (eij / T)^2
    end

    zdisp = -2 * pi * rhoA * d_eta_I1 * moment1 -
            pi * rhoA * mbar * (c1 * d_eta_I2 + c2 * eta * I2) * moment2
    Z = 1 + zhc + zdisp

    ahs = (
        3 * xi[2] * xi[3] / om +
        xi[3]^3 / (eta * om^2) +
        (xi[3]^3 / eta^2 - xi[1]) * log(om)
    ) / xi[1]

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1) * log(gii[i])
    end

    adisp = -2 * pi * rhoA * I1 * moment1 -
             pi * rhoA * mbar * c1 * I2 * moment2
    ares = ahc + adisp
    P = Z * R * T * rho_mol_m3

    return (P=P, Z=Z, ares=ares, eta=eta, d=d, gii=gii)
end

function _composition_gradient(T, rho, x, m, sigma, epsilon, kij, abase)
    n = length(x)
    grad = zeros(Float64, n)
    for k in 1:n
        h = 1e-6
        if x[k] > 2h
            xp = copy(x)
            xm = copy(x)
            xp[k] += h
            xm[k] -= h
            grad[k] = (
                _core(T, rho, xp, m, sigma, epsilon, kij).ares -
                _core(T, rho, xm, m, sigma, epsilon, kij).ares
            ) / (2h)
        else
            xp = copy(x)
            xpp = copy(x)
            xp[k] += h
            xpp[k] += 2h
            grad[k] = (
                -3 * abase +
                4 * _core(T, rho, xp, m, sigma, epsilon, kij).ares -
                _core(T, rho, xpp, m, sigma, epsilon, kij).ares
            ) / (2h)
        end
    end
    return grad
end

function _thermo_at_density(T, rho, x, m, sigma, epsilon, kij)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    dt = max(1e-4, T * 1e-4)
    tm = max(T - dt, T / 2)
    tp = T + dt
    am = _core(tm, rho, x, m, sigma, epsilon, kij).ares
    ap = _core(tp, rho, x, m, sigma, epsilon, kij).ares
    dadt = (ap - am) / (tp - tm)

    grad = _composition_gradient(T, rho, x, m, sigma, epsilon, kij, c.ares)
    mu_res = c.ares .+ (c.Z - 1) .+ grad .- dot(x, grad)
    lnphi = mu_res .- log(c.Z)

    Hres = R * T * (-T * dadt + c.Z - 1)
    Sres = R * (-T * dadt - c.ares)

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * dot(x, molar_mass_placeholder(m, sigma, epsilon, x)),
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        eta=c.eta,
        converged=true
    )
end

# This helper is replaced by the actual molar-mass weighting at the public boundary.
molar_mass_placeholder(m, sigma, epsilon, x) = ones(length(x))

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = sigma .* (1 .- 0.12 .* exp.(-3 .* epsilon ./ T))
    s3 = dot(x .* m, d .^ 3)
    rhoA = 6 * eta / (pi * s3)
    return rhoA * ANGSTROM3_PER_M3 / N_A
end

function _roots_at_pressure(T, Ptarget, x, m, sigma, epsilon, kij)
    Ptarget > 0 || throw(ArgumentError("pressure must be positive"))
    etamax = 0.7404
    grid = vcat(
        collect(10.0 .^ range(-16, stop=-2, length=220)),
        collect(range(0.010001, stop=etamax, length=280))
    )
    vals = fill(NaN, length(grid))
    for i in eachindex(grid)
        rho = _rho_from_eta(T, grid[i], x, m, sigma, epsilon)
        try
            vals[i] = _core(T, rho, x, m, sigma, epsilon, kij).P - Ptarget
        catch
        end
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        isfinite(vals[i]) && isfinite(vals[i + 1]) || continue
        if vals[i] == 0
            push!(roots, grid[i])
        elseif vals[i] * vals[i + 1] < 0
            lo, hi = grid[i], grid[i + 1]
            flo, fhi = vals[i], vals[i + 1]
            for _ in 1:100
                mid = (lo + hi) / 2
                rho = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                fm = _core(T, rho, x, m, sigma, epsilon, kij).P - Ptarget
                if abs(fm) < max(1e-8, abs(Ptarget) * 1e-11)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0
                    hi = mid
                    fhi = fm
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, (lo + hi) / 2)
        end
    end

    unique_roots = Float64[]
    for r in sort(roots)
        isempty(unique_roots) || abs(r - unique_roots[end]) > 1e-5 * max(r, 1e-12) || continue
        push!(unique_roots, r)
    end
    return unique_roots
end

function _state_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _roots_at_pressure(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && throw(ArgumentError("no physical density root found at the requested T and P"))

    if phase == "vapor"
        return _rho_from_eta(T, first(roots), x, m, sigma, epsilon)
    elseif phase == "liquid"
        return _rho_from_eta(T, last(roots), x, m, sigma, epsilon)
    else
        bestrho = _rho_from_eta(T, first(roots), x, m, sigma, epsilon)
        bestg = Inf
        for eta in roots
            rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            g = log(rho) + sum(xi > 0 ? xi * log(xi) : 0.0 for xi in x) +
                c.ares + c.Z - 1 - log(c.Z)
            if g < bestg
                bestg = g
                bestrho = rho
            end
        end
        return bestrho
    end
end

function _with_mass(result, x, molar_mass)
    return merge(result, (
        rho_kg_m3=result.rho_mol_m3 * dot(x, molar_mass) / 1000,
    ))
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    P_Pa > 0 || throw(ArgumentError("pressure must be positive"))
    xn, mn, sn, en, Mn, K = _validate(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho = _state_density(T_K, P_Pa, xn, mn, sn, en, K, ph)
    result = _thermo_at_density(T_K, rho, xn, mn, sn, en, K)
    return _with_mass(result, xn, Mn)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    rho_mol_m3 >= 0 || throw(ArgumentError("density must be nonnegative"))
    xn, mn, sn, en, Mn, K = _validate(T_K, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    if rho_mol_m3 == 0
        return (
            P_Pa=0.0, Z=1.0, Ares_J_mol=0.0,
            converged=true
        )
    end
    c = _core(T_K, rho_mol_m3, xn, mn, sn, en, K)
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T_K * c.ares,
        converged=isfinite(c.P) && isfinite(c.Z)
    )
end

function _pure_saturation(T, m, sigma, epsilon)
    K = zeros(1, 1)
    x = [1.0]
    pressures = 10.0 .^ range(-1, stop=8, length=70)
    previous = nothing
    best = nothing

    for p in pressures
        roots = _roots_at_pressure(T, p, x, [m], [sigma], [epsilon], K)
        length(roots) >= 2 || continue
        rv = _rho_from_eta(T, first(roots), x, [m], [sigma], [epsilon])
        rl = _rho_from_eta(T, last(roots), x, [m], [sigma], [epsilon])
        gv = begin
            c = _core(T, rv, x, [m], [sigma], [epsilon], K)
            log(rv) + c.ares + c.Z - 1 - log(c.Z)
        end
        gl = begin
            c = _core(T, rl, x, [m], [sigma], [epsilon], K)
            log(rl) + c.ares + c.Z - 1 - log(c.Z)
        end
        d = gl - gv
        best = (p, abs(d))
        if previous !== nothing && previous[2] * d <= 0
            lo, hi = previous[1], p
            flo = previous[2]
            for _ in 1:45
                mid = sqrt(lo * hi)
                rmid = _roots_at_pressure(T, mid, x, [m], [sigma], [epsilon], K)
                length(rmid) >= 2 || break
                rvm = _rho_from_eta(T, first(rmid), x, [m], [sigma], [epsilon])
                rlm = _rho_from_eta(T, last(rmid), x, [m], [sigma], [epsilon])
                cv = _core(T, rvm, x, [m], [sigma], [epsilon], K)
                cl = _core(T, rlm, x, [m], [sigma], [epsilon], K)
                fm = log(rlm) + cl.ares + cl.Z - 1 - log(cl.Z) -
                     (log(rvm) + cv.ares + cv.Z - 1 - log(cv.Z))
                if flo * fm <= 0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            return sqrt(lo * hi)
        end
        previous = (p, d)
    end
    return nothing
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(x_liquid) == 2 || throw(ArgumentError("bubble_point requires a binary mixture"))
    xn, mn, sn, en, Mn, K = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    p1 = _pure_saturation(T_K, mn[1], sn[1], en[1])
    p2 = _pure_saturation(T_K, mn[2], sn[2], en[2])
    if p1 === nothing && p2 === nothing
        P = 1.0e5
        y1 = xn[1]
    else
        p1 = p1 === nothing ? 1.0e5 : p1
        p2 = p2 === nothing ? 1.0e5 : p2
        P = max(1.0, xn[1] * p1 + xn[2] * p2)
        y1 = clamp(xn[1] * p1 / P, 1e-8, 1 - 1e-8)
    end

    function residual(Pv, yv)
        y = [yv, 1 - yv]
        try
            sl = evaluate_state(T_K, Pv, xn, mn, sn, en, Mn, K, "liquid")
            sv = evaluate_state(T_K, Pv, y, mn, sn, en, Mn, K, "vapor")
            f = [
                log(xn[1]) + sl.lnphi[1] - log(y[1]) - sv.lnphi[1],
                log(xn[2]) + sl.lnphi[2] - log(y[2]) - sv.lnphi[2]
            ]
            return f, sl, sv
        catch
            return nothing
        end
    end

    current = nothing
    for guess in (P, P / 10, P * 10, 1.0e5, 1.0e6)
        guess > 0 || continue
        trial = residual(guess, y1)
        if trial !== nothing
            P = guess
            current = trial
            break
        end
    end

    current === nothing && return (
        P_Pa=P, y_vapor=[y1, 1 - y1],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false
    )

    converged = false
    for _ in 1:60
        f, sl, sv = current
        if maximum(abs, f) < 1e-7
            converged = true
            break
        end

        du = 1e-4
        dv = 1e-5
        fu = residual(P * exp(du), y1)
        fv = residual(P, clamp(y1 + dv, 1e-8, 1 - 1e-8))
        (fu !== nothing && fv !== nothing) || break

        J11 = (fu[1][1] - f[1]) / du
        J21 = (fu[1][2] - f[2]) / du
        J12 = (fv[1][1] - f[1]) / dv
        J22 = (fv[1][2] - f[2]) / dv
        detJ = J11 * J22 - J12 * J21
        abs(detJ) > 1e-14 || break

        du_step = (-f[1] * J22 + J12 * f[2]) / detJ
        dv_step = (J21 * f[1] - J11 * f[2]) / detJ
        du_step = clamp(du_step, -2.0, 2.0)
        dv_step = clamp(dv_step, -0.5, 0.5)

        norm0 = maximum(abs, f)
        accepted = false
        for damping in (1.0, 0.5, 0.25, 0.125, 0.0625)
            Pc = clamp(P * exp(damping * du_step), 1e-3, 1e10)
            yc = clamp(y1 + damping * dv_step, 1e-8, 1 - 1e-8)
            candidate = residual(Pc, yc)
            if candidate !== nothing && maximum(abs, candidate[1]) < norm0
                P = Pc
                y1 = yc
                current = candidate
                accepted = true
                break
            end
        end
        accepted || break
    end

    f, sl, sv = current
    return (
        P_Pa=P,
        y_vapor=[y1, 1 - y1],
        rho_liquid_mol_m3=sl.rho_mol_m3,
        rho_vapor_mol_m3=sv.rho_mol_m3,
        converged=converged
    )
end

end