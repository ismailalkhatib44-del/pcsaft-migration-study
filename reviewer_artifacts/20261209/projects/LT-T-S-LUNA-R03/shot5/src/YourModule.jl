module YourModule

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANG3_TO_M3 = 1.0e-30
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
            192.67226447, -161.82646165, -33.666905585]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _validate(T, P, x, m, sigma, eps, mm, kij; pressure=true)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive and finite"))
    if pressure
        isfinite(P) && P > 0 || throw(ArgumentError("pressure must be positive and finite"))
    end

    n = length(x)
    n > 0 || throw(ArgumentError("composition must not be empty"))
    length(m) == n || throw(ArgumentError("m has the wrong length"))
    length(sigma) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(eps) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(mm) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    size(kij) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))

    all(isfinite, x) || throw(ArgumentError("composition contains non-finite values"))
    all(isfinite, m) && all(m .> 0) || throw(ArgumentError("m must be positive and finite"))
    all(isfinite, sigma) && all(sigma .> 0) ||
        throw(ArgumentError("sigma_A must be positive and finite"))
    all(isfinite, eps) && all(eps .> 0) ||
        throw(ArgumentError("epsilon_K must be positive and finite"))
    all(isfinite, mm) && all(mm .> 0) ||
        throw(ArgumentError("molar masses must be positive and finite"))
    all(isfinite, kij) || throw(ArgumentError("kij contains non-finite values"))
    all(x .>= 0) || throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    isfinite(sx) && sx > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1) <= 1e-7 || throw(ArgumentError("mole fractions must sum to one"))

    maximum(abs.(kij .- transpose(kij))) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(kij))) <= 1e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))

    return Float64.(x) ./ sx
end

function _diameters(T, sigma, eps)
    sigma .* (1 .- 0.12 .* exp.(-3 .* eps ./ T))
end

function _coefficients(mbar)
    a = similar(A0)
    b = similar(B0)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    for j in 1:7
        a[j] = A0[j] + f1 * A1[j] + f2 * A2[j]
        b[j] = B0[j] + f1 * B1[j] + f2 * B2[j]
    end
    return a, b
end

function _poly(c, eta)
    value = 0.0
    power = 1.0
    for j in eachindex(c)
        value += c[j] * power
        power *= eta
    end
    return value
end

function _eta_derivative(c, eta)
    value = 0.0
    power = 1.0
    for j in eachindex(c)
        value += j * c[j] * power
        power *= eta
    end
    return value
end

function _reduced(T, rho_mol, x, m, sigma, eps, kij)
    isfinite(rho_mol) && rho_mol > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    d = _diameters(T, sigma, eps)
    rhoN = rho_mol * NA * ANG3_TO_M3
    mbar = dot(x, m)

    s0 = dot(x, m)
    s1 = dot(x, m .* d)
    s2 = dot(x, m .* d.^2)
    s3 = dot(x, m .* d.^3)

    z0 = PI / 6 * rhoN * s0
    z1 = PI / 6 * rhoN * s1
    z2 = PI / 6 * rhoN * s2
    eta = PI / 6 * rhoN * s3

    z0 > 0 || throw(ArgumentError("segment density is not positive"))
    eta > 0 && eta < 0.7405 ||
        throw(ArgumentError("packing fraction is outside the physical range"))

    om = 1 - eta
    zhs = eta / om +
          3 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3 - eta) / (z0 * om^3)

    n = length(x)
    g = zeros(n)
    rho_dg = zeros(n)

    for i in 1:n
        q = d[i] / 2
        g[i] = 1 / om + 3 * q * z2 / om^2 + 2 * q^2 * z2^2 / om^3
        rho_dg[i] = eta / om^2 +
                    q * (3 * z2 / om^2 + 6 * z2 * eta / om^3) +
                    q^2 * (4 * z2^2 / om^3 + 6 * z2^2 * eta / om^4)
    end

    zhc = mbar * zhs
    for i in 1:n
        zhc -= x[i] * (m[i] - 1) * rho_dg[i] / g[i]
    end

    c1 = 1 / (
        1 +
        mbar * (8 * eta - 2 * eta^2) / (1 - eta)^4 +
        (1 - mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        ((1 - eta)^2 * (2 - eta)^2)
    )

    c2 = -c1^2 * (
        mbar * (-4 * eta^2 + 20 * eta + 8) / (1 - eta)^5 +
        (1 - mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        ((1 - eta)^3 * (2 - eta)^3)
    )

    ac, bc = _coefficients(mbar)
    i1 = _poly(ac, eta)
    i2 = _poly(bc, eta)
    di1 = _eta_derivative(ac, eta)
    di2 = _eta_derivative(bc, eta)

    q1 = 0.0
    q2 = 0.0
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(eps[i] * eps[j]) * (1 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        q1 += weight * eij / T
        q2 += weight * (eij / T)^2
    end

    zdisp = -2 * PI * rhoN * di1 * q1 -
            PI * rhoN * mbar * (c1 * di2 + c2 * eta * i2) * q2

    ahs = (
        3 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in 1:n
        ahc -= x[i] * (m[i] - 1) * log(g[i])
    end

    adisp = -2 * PI * rhoN * i1 * q1 -
            PI * rhoN * mbar * c1 * i2 * q2

    ared = ahc + adisp
    Z = 1 + zhc + zdisp

    return (
        P_Pa = Z * R * T * rho_mol,
        Z = Z,
        Ared = ared,
        Ares_J_mol = R * T * ared,
        eta = eta,
        rho_number_A3 = rhoN
    )
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    try
        d = _diameters(T, sigma, eps)
        s3 = dot(x, m .* d.^3)
        rhoN = 6 * eta / (PI * s3)
        rho = rhoN / (NA * ANG3_TO_M3)
        return _reduced(T, rho, x, m, sigma, eps, kij).P_Pa
    catch
        return NaN
    end
end

function _bisect(f, a, b; maxiter=180)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) && fa * fb <= 0 || return NaN
    fa == 0 && return a
    fb == 0 && return b

    for _ in 1:maxiter
        c = (a + b) / 2
        fc = f(c)
        isfinite(fc) || return NaN
        if abs(b - a) <= 2e-12 * max(abs(c), 1)
            return c
        end
        if fa * fc <= 0
            b = c
            fb = fc
        else
            a = c
            fa = fc
        end
    end
    return (a + b) / 2
end

function _roots(T, P, x, m, sigma, eps, kij)
    grid = Float64[]
    append!(grid, 10 .^ range(-13, log10(0.03), length=90))
    append!(grid, collect(range(0.03, 0.7404, length=150))[2:end])

    f(eta) = _pressure_eta(T, eta, x, m, sigma, eps, kij) - P
    roots = Float64[]
    left = grid[1]
    fl = f(left)

    for right in grid[2:end]
        fr = f(right)
        if isfinite(fl) && isfinite(fr)
            if fl == 0
                push!(roots, left)
            elseif fl * fr < 0
                r = _bisect(f, left, right)
                if isfinite(r) &&
                   (isempty(roots) || abs(r - roots[end]) > 1e-8 * max(1, abs(r)))
                    push!(roots, r)
                end
            end
        end
        left = right
        fl = fr
    end

    if isfinite(fl) && fl == 0
        push!(roots, left)
    end
    return roots
end

function _root_for_phase(T, P, x, m, sigma, eps, kij, phase)
    roots = _roots(T, P, x, m, sigma, eps, kij)
    isempty(roots) && return (NaN, false)

    valid = Float64[]
    gibbs = Float64[]

    for eta in roots
        d = _diameters(T, sigma, eps)
        rhoN = 6 * eta / (PI * dot(x, m .* d.^3))
        rho = rhoN / (NA * ANG3_TO_M3)
        try
            s = _reduced(T, rho, x, m, sigma, eps, kij)
            if isfinite(s.Z) && s.Z > 0
                push!(valid, eta)
                push!(gibbs, s.Ared + s.Z - 1 - log(s.Z))
            end
        catch
        end
    end

    isempty(valid) && return (NaN, false)
    p = lowercase(String(phase))

    if p == "vapor"
        return (first(valid), true)
    elseif p == "liquid"
        return (last(valid), true)
    elseif p == "stable"
        return (valid[argmin(gibbs)], true)
    end

    throw(ArgumentError("phase must be stable, vapor, or liquid"))
end

function _lnphi(T, rho, x, m, sigma, eps, kij)
    base = _reduced(T, rho, x, m, sigma, eps, kij)
    n = length(x)
    da = zeros(n)

    for k in 1:n
        h = 1e-6 * max(1, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] = max(xm[k] - h, 1e-12)
        ap = _reduced(T, rho, xp, m, sigma, eps, kij).Ared
        am = _reduced(T, rho, xm, m, sigma, eps, kij).Ared
        da[k] = (ap - am) / (xp[k] - xm[k])
    end

    mu = base.Ared .+ base.Z .- 1 .+ da .- dot(x, da)
    return mu .- log(base.Z)
end

function _invalid(n)
    nan = fill(NaN, n)
    return (
        rho_mol_m3 = NaN,
        rho_kg_m3 = NaN,
        mass_density_kg_m3 = NaN,
        Z = NaN,
        Ares_J_mol = NaN,
        Hres_J_mol = NaN,
        Sres_J_mol_K = NaN,
        lnphi = nan,
        phi = nan,
        converged = false
    )
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    xx = _validate(T_K, 1.0, x, m, sigma_A, epsilon_K,
                   ones(length(x)), kij; pressure=false)
    mf = Float64.(m)
    sf = Float64.(sigma_A)
    ef = Float64.(epsilon_K)
    kf = Float64.(kij)

    s = _reduced(T_K, rho_mol_m3, xx, mf, sf, ef, kf)
    return (
        P_Pa = s.P_Pa,
        Z = s.Z,
        Ares_J_mol = s.Ares_J_mol,
        converged = isfinite(s.P_Pa) && isfinite(s.Z)
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xx = _validate(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij)

    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    mf = Float64.(m)
    sf = Float64.(sigma_A)
    ef = Float64.(epsilon_K)
    mm = Float64.(molar_mass_g_mol)
    kf = Float64.(kij)

    eta, ok = _root_for_phase(T_K, P_Pa, xx, mf, sf, ef, kf, p)
    ok || return _invalid(length(xx))

    d = _diameters(T_K, sf, ef)
    rhoN = 6 * eta / (PI * dot(xx, mf .* d.^3))
    rho = rhoN / (NA * ANG3_TO_M3)
    s = _reduced(T_K, rho, xx, mf, sf, ef, kf)

    dt = max(1e-4 * T_K, 1e-3)
    sp = _reduced(T_K + dt, rho, xx, mf, sf, ef, kf)
    sm = _reduced(T_K - dt, rho, xx, mf, sf, ef, kf)

    dAdT = (sp.Ares_J_mol - sm.Ares_J_mol) / (2 * dt)
    Sres = -dAdT
    Hres = s.Ares_J_mol + T_K * Sres + R * T_K * (s.Z - 1)
    lnphi = _lnphi(T_K, rho, xx, mf, sf, ef, kf)
    massrho = rho * dot(xx, mm) / 1000

    valid = isfinite(rho) && isfinite(s.Z) &&
            isfinite(s.Ares_J_mol) && isfinite(Hres) &&
            isfinite(Sres) && all(isfinite, lnphi)

    valid || return _invalid(length(xx))

    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = massrho,
        mass_density_kg_m3 = massrho,
        Z = s.Z,
        Ares_J_mol = s.Ares_J_mol,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = exp.(lnphi),
        converged = true
    )
end

_logistic(v) = v >= 0 ? 1 / (1 + exp(-v)) : exp(v) / (1 + exp(v))
_logit(y) = log(y / (1 - y))

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    length(x_liquid) == 2 ||
        throw(ArgumentError("bubble_point requires a binary mixture"))

    xl = _validate(T_K, 1.0, x_liquid, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij; pressure=false)
    0 < xl[1] < 1 ||
        throw(ArgumentError("bubble liquid composition must be interior"))

    u = log(1e5)
    v = _logit(xl[1])

    function residual(u0, v0)
        P = exp(u0)
        y1 = _logistic(v0)
        y = [y1, 1 - y1]
        try
            l = evaluate_state(T_K, P, xl, m, sigma_A, epsilon_K,
                               molar_mass_g_mol, kij, "liquid")
            g = evaluate_state(T_K, P, y, m, sigma_A, epsilon_K,
                               molar_mass_g_mol, kij, "vapor")
            if !(l.converged && g.converged)
                return [NaN, NaN]
            end
            return [
                log(xl[1]) + l.lnphi[1] - log(y[1]) - g.lnphi[1],
                log(xl[2]) + l.lnphi[2] - log(y[2]) - g.lnphi[2]
            ]
        catch
            return [NaN, NaN]
        end
    end

    converged = false

    for _ in 1:100
        f = residual(u, v)
        if any(!isfinite, f)
            u += log(1.4)
            continue
        end

        nf = maximum(abs.(f))
        if nf < 1e-8
            converged = true
            break
        end

        h = 2e-5
        fu = residual(u + h, v)
        fl = residual(u - h, v)
        fv = residual(u, v + h)
        fw = residual(u, v - h)

        if any(!isfinite, vcat(fu, fl, fv, fw))
            u += log(1.2)
            continue
        end

        j11 = (fu[1] - fl[1]) / (2h)
        j21 = (fu[2] - fl[2]) / (2h)
        j12 = (fv[1] - fw[1]) / (2h)
        j22 = (fv[2] - fw[2]) / (2h)
        detj = j11 * j22 - j12 * j21

        abs(detj) > 1e-14 || break

        du = (-f[1] * j22 + j12 * f[2]) / detj
        dv = (-j11 * f[2] + j21 * f[1]) / detj

        scale = 1.0
        accepted = false
        for _ in 1:16
            un = u + scale * du
            vn = v + scale * dv
            fn = residual(un, vn)
            if all(isfinite, fn) && maximum(abs.(fn)) < nf
                u = un
                v = vn
                accepted = true
                break
            end
            scale *= 0.5
        end
        accepted || break
    end

    converged || return (
        P_Pa = NaN,
        y_vapor = [NaN, NaN],
        rho_liquid_mol_m3 = NaN,
        rho_vapor_mol_m3 = NaN,
        converged = false
    )

    P = exp(u)
    y = [_logistic(v), 1 - _logistic(v)]
    l = evaluate_state(T_K, P, xl, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "liquid")
    g = evaluate_state(T_K, P, y, m, sigma_A, epsilon_K,
                       molar_mass_g_mol, kij, "vapor")

    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = l.rho_mol_m3,
        rho_vapor_mol_m3 = g.rho_mol_m3,
        converged = l.converged && g.converged
    )
end

end