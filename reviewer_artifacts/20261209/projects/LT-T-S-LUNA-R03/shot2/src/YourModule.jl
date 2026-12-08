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
            26.855641363, 206.55133841, -29.666905585]
const B1 = [-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346]
const B2 = [0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585]

function _validate(T, P, x, m, sigma, eps, mm, kij; check_pressure=true)
    isfinite(T) && T > 0 || throw(ArgumentError("temperature must be positive and finite"))
    if check_pressure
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
    all(isfinite, m) && all(m .> 0) ||
        throw(ArgumentError("m must be finite and positive"))
    all(isfinite, sigma) && all(sigma .> 0) ||
        throw(ArgumentError("sigma_A must be finite and positive"))
    all(isfinite, eps) && all(eps .> 0) ||
        throw(ArgumentError("epsilon_K must be finite and positive"))
    all(isfinite, mm) && all(mm .> 0) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    all(isfinite, kij) || throw(ArgumentError("kij contains non-finite values"))
    all(x .>= 0) || throw(ArgumentError("mole fractions must be nonnegative"))

    sx = sum(x)
    isfinite(sx) && sx > 0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1) <= 1e-7 ||
        throw(ArgumentError("mole fractions must sum to one"))

    maximum(abs.(kij .- kij')) <= 1e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.([kij[i, i] for i in 1:n])) <= 1e-10 ||
        throw(ArgumentError("kij diagonal must be zero"))

    return Float64.(x) ./ sx
end

_diameters(T, sigma, eps) = sigma .* (1 .- 0.12 .* exp.(-3 .* eps ./ T))

function _coefficients(mbar)
    a = zeros(7)
    b = zeros(7)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    for i in 1:7
        a[i] = A0[i] + f1 * A1[i] + f2 * A2[i]
        b[i] = B0[i] + f1 * B1[i] + f2 * B2[i]
    end
    return a, b
end

function _poly(c, eta)
    s = 0.0
    p = 1.0
    for i in 1:7
        s += c[i] * p
        p *= eta
    end
    return s
end

function _eta_derivative_eta_poly(c, eta)
    s = 0.0
    p = 1.0
    for i in 1:7
        s += i * c[i] * p
        p *= eta
    end
    return s
end

function _evaluate_reduced(T, rho_mol, x, m, sigma, eps, kij)
    isfinite(rho_mol) && rho_mol > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    d = _diameters(T, sigma, eps)
    rho = rho_mol * NA * ANG3_TO_M3
    mbar = dot(x, m)

    s0 = dot(x, m)
    s1 = dot(x, m .* d)
    s2 = dot(x, m .* d.^2)
    s3 = dot(x, m .* d.^3)

    z0 = PI / 6 * rho * s0
    z1 = PI / 6 * rho * s1
    z2 = PI / 6 * rho * s2
    z3 = PI / 6 * rho * s3

    z3 > 0 || throw(ArgumentError("packing fraction is not positive"))
    z3 < 0.7405 || throw(ArgumentError("packing fraction exceeds the physical range"))

    om = 1 - z3
    zhs = z3 / om +
          3 * z1 * z2 / (z0 * om^2) +
          (3 * z2^3 - z3 * z2^3) / (z0 * om^3)

    g = zeros(length(x))
    rhodg = zeros(length(x))

    for i in eachindex(x)
        q = d[i] / 2
        g[i] = 1 / om + 3 * q * z2 / om^2 +
               2 * q^2 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                   q * (3 * z2 / om^2 + 6 * z2 * z3 / om^3) +
                   q^2 * (4 * z2^2 / om^3 + 6 * z2^2 * z3 / om^4)
    end

    zhc = mbar * zhs
    for i in eachindex(x)
        zhc -= x[i] * (m[i] - 1) * rhodg[i] / g[i]
    end

    eta = z3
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
    di1 = _eta_derivative_eta_poly(ac, eta)
    di2 = _eta_derivative_eta_poly(bc, eta)

    q1 = 0.0
    q2 = 0.0

    for i in eachindex(x), j in eachindex(x)
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(eps[i] * eps[j]) * (1 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        q1 += weight * eij / T
        q2 += weight * (eij / T)^2
    end

    zdisp = -2 * PI * rho * di1 * q1 -
            PI * rho * mbar * (c1 * di2 + c2 * eta * i2) * q2

    ahs = (
        3 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1) * log(g[i])
    end

    adisp = -2 * PI * rho * i1 * q1 -
            PI * rho * mbar * c1 * i2

    ared = ahc + adisp
    Z = 1 + zhc + zdisp
    P = Z * R * T * rho_mol

    return (
        P_Pa = P,
        Z = Z,
        Ared = ared,
        Ares_J_mol = R * T * ared,
        eta = eta,
        rho_number_A3 = rho
    )
end

function _pressure_eta(T, eta, x, m, sigma, eps, kij)
    try
        d = _diameters(T, sigma, eps)
        s3 = dot(x, m .* d.^3)
        rho_number = 6 * eta / (PI * s3)
        rho_mol = rho_number / (NA * ANG3_TO_M3)
        return _evaluate_reduced(T, rho_mol, x, m, sigma, eps, kij).P_Pa
    catch
        return NaN
    end
end

function _bisect(f, a, b; rtol=1e-11, maxiter=250)
    fa = f(a)
    fb = f(b)

    isfinite(fa) && isfinite(fb) && fa * fb <= 0 || return NaN
    fa == 0 && return a
    fb == 0 && return b

    for _ in 1:maxiter
        c = (a + b) / 2
        fc = f(c)

        isfinite(fc) || return NaN
        if abs(b - a) <= rtol * max(abs(c), 1.0)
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

function _roots_at_pressure(T, P, x, m, sigma, eps, kij)
    grid = vcat(
        collect(10.0 .^ range(-12.0, log10(0.65), length=750)),
        collect(range(0.65, 0.739, length=350))[2:end]
    )

    f(eta) = _pressure_eta(T, eta, x, m, sigma, eps, kij) - P
    roots = Float64[]

    previous = grid[1]
    fp = f(previous)

    for eta in grid[2:end]
        fc = f(eta)

        if isfinite(fp) && isfinite(fc)
            if fp == 0
                push!(roots, previous)
            elseif fp * fc < 0
                root = _bisect(f, previous, eta)
                if isfinite(root) &&
                   (isempty(roots) || abs(root - roots[end]) > 1e-7)
                    push!(roots, root)
                end
            end
        end

        previous = eta
        fp = fc
    end

    if isfinite(fp) && fp == 0
        push!(roots, previous)
    end

    return roots
end

function _phase_root(T, P, x, m, sigma, eps, kij, phase)
    roots = _roots_at_pressure(T, P, x, m, sigma, eps, kij)
    isempty(roots) && return (NaN, false)

    p = lowercase(String(phase))

    if p == "vapor"
        return first(roots), true
    elseif p == "liquid"
        return last(roots), true
    elseif p == "stable"
        values = Float64[]
        valid_roots = Float64[]

        for eta in roots
            d = _diameters(T, sigma, eps)
            rho_number = 6 * eta / (PI * dot(x, m .* d.^3))
            rho_mol = rho_number / (NA * ANG3_TO_M3)
            v = _evaluate_reduced(T, rho_mol, x, m, sigma, eps, kij)

            if isfinite(v.Z) && v.Z > 0
                push!(values, v.Ared + v.Z - 1 - log(v.Z))
                push!(valid_roots, eta)
            end
        end

        isempty(valid_roots) && return NaN, false
        return valid_roots[argmin(values)], true
    end

    throw(ArgumentError("phase must be stable, vapor, or liquid"))
end

function _lnphi(T, rho_mol, x, m, sigma, eps, kij)
    base = _evaluate_reduced(T, rho_mol, x, m, sigma, eps, kij)
    n = length(x)
    da = zeros(n)

    for k in 1:n
        h = 1e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] = max(xm[k] - h, 1e-12)

        ap = _evaluate_reduced(T, rho_mol, xp, m, sigma, eps, kij).Ared
        am = _evaluate_reduced(T, rho_mol, xm, m, sigma, eps, kij).Ared
        da[k] = (ap - am) / (xp[k] - xm[k])
    end

    mu = base.Ared .+ base.Z .- 1 .+ da .- dot(x, da)
    return mu .- log(base.Z)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0 ||
        throw(ArgumentError("molar density must be positive and finite"))

    xx = _validate(
        T_K, 1.0, x, m, sigma_A, epsilon_K,
        ones(length(x)), kij; check_pressure=false
    )

    v = _evaluate_reduced(
        T_K, rho_mol_m3, xx, Float64.(m),
        Float64.(sigma_A), Float64.(epsilon_K), Float64.(kij)
    )

    return (
        P_Pa = v.P_Pa,
        Z = v.Z,
        Ares_J_mol = v.Ares_J_mol,
        converged = isfinite(v.P_Pa) && isfinite(v.Z)
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xx = _validate(
        T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij
    )

    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    mf = Float64.(m)
    sf = Float64.(sigma_A)
    ef = Float64.(epsilon_K)
    mm = Float64.(molar_mass_g_mol)
    kf = Float64.(kij)

    eta, ok = _phase_root(T_K, P_Pa, xx, mf, sf, ef, kf, p)

    if !ok
        nanx = fill(NaN, length(xx))
        return (
            rho_mol_m3 = NaN,
            rho_kg_m3 = NaN,
            mass_density_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = nanx,
            phi = nanx,
            converged = false
        )
    end

    d = _diameters(T_K, sf, ef)
    rho_number = 6 * eta / (PI * dot(xx, mf .* d.^3))
    rho_mol = rho_number / (NA * ANG3_TO_M3)

    v = _evaluate_reduced(T_K, rho_mol, xx, mf, sf, ef, kf)

    ht = max(1e-4 * T_K, 1e-3)
    vp = _evaluate_reduced(T_K + ht, rho_mol, xx, mf, sf, ef, kf)
    vm = _evaluate_reduced(T_K - ht, rho_mol, xx, mf, sf, ef, kf)

    dAdT = (vp.Ares_J_mol - vm.Ares_J_mol) / (2 * ht)
    Sres = -dAdT
    Hres = v.Ares_J_mol + T_K * Sres + R * T_K * (v.Z - 1)

    lp = _lnphi(T_K, rho_mol, xx, mf, sf, ef, kf)
    mass_density = rho_mol * dot(xx, mm) / 1000

    return (
        rho_mol_m3 = rho_mol,
        rho_kg_m3 = mass_density,
        mass_density_kg_m3 = mass_density,
        Z = v.Z,
        Ares_J_mol = v.Ares_J_mol,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lp,
        phi = exp.(lp),
        converged = true
    )
end

_logistic(v) = v >= 0 ? 1 / (1 + exp(-v)) : exp(v) / (1 + exp(v))
_logit(y) = log(y / (1 - y))

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    length(x_liquid) == 2 ||
        throw(ArgumentError("bubble_point currently requires a binary mixture"))

    xl = _validate(
        T_K, 1.0, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij; check_pressure=false
    )

    0 < xl[1] < 1 ||
        throw(ArgumentError("bubble liquid composition must be interior"))

    u = log(1.0e5)
    v = _logit(xl[1])
    converged = false

    function residual(u0, v0)
        P = exp(u0)
        y1 = _logistic(v0)
        y = [y1, 1 - y1]

        try
            liquid = evaluate_state(
                T_K, P, xl, m, sigma_A, epsilon_K,
                molar_mass_g_mol, kij, "liquid"
            )
            vapor = evaluate_state(
                T_K, P, y, m, sigma_A, epsilon_K,
                molar_mass_g_mol, kij, "vapor"
            )

            if !(liquid.converged && vapor.converged)
                return [NaN, NaN], liquid, vapor
            end

            f = [
                log(xl[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
                log(xl[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2]
            ]

            return f, liquid, vapor
        catch
            return [NaN, NaN], nothing, nothing
        end
    end

    for _ in 1:100
        f, liquid, vapor = residual(u, v)

        if any(z -> !isfinite(z), f)
            u += log(1.5)
            continue
        end

        oldnorm = maximum(abs.(f))
        if oldnorm < 1e-8
            converged = true
            break
        end

        hu = 2e-5
        hv = 2e-5
        fp = residual(u + hu, v)[1]
        fm = residual(u - hu, v)[1]
        gp = residual(u, v + hv)[1]
        gm = residual(u, v - hv)[1]

        if any(z -> !isfinite(z), vcat(fp, fm, gp, gm))
            u += log(1.5)
            continue
        end

        j11 = (fp[1] - fm[1]) / (2 * hu)
        j21 = (fp[2] - fm[2]) / (2 * hu)
        j12 = (gp[1] - gm[1]) / (2 * hv)
        j22 = (gp[2] - gm[2]) / (2 * hv)

        detj = j11 * j22 - j12 * j21
        abs(detj) > 1e-14 || break

        du = (-f[1] * j22 + j12 * f[2]) / detj
        dv = (-j11 * f[2] + j21 * f[1]) / detj

        scale = 1.0
        accepted = false

        for _ in 1:15
            un = u + scale * du
            vn = v + scale * dv
            fn = residual(un, vn)[1]

            if all(isfinite, fn) && maximum(abs.(fn)) < oldnorm
                u = un
                v = vn
                accepted = true
                break
            end

            scale *= 0.5
        end

        accepted || break
    end

    if !converged
        return (
            P_Pa = NaN,
            y_vapor = [NaN, NaN],
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    P = exp(u)
    y1 = _logistic(v)
    y = [y1, 1 - y1]

    liquid = evaluate_state(
        T_K, P, xl, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, "liquid"
    )
    vapor = evaluate_state(
        T_K, P, y, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, "vapor"
    )

    return (
        P_Pa = P,
        y_vapor = y,
        rho_liquid_mol_m3 = liquid.rho_mol_m3,
        rho_vapor_mol_m3 = vapor.rho_mol_m3,
        converged = liquid.converged && vapor.converged
    )
end

end