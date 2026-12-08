module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ETA_CLOSE = pi / (3.0 * sqrt(2.0))
const ETA_MAX = ETA_CLOSE - 1.0e-8

const ACOEF = [
     0.91056314451539  -0.30840169182720  -0.09061483509767
     0.63612814494991   0.18605311591713   0.45278428063920
     2.68613478913903  -2.50300472586548   0.59627007280101
   -26.5473624914884   21.4197936296668   -1.72418291311787
    97.7592087835073  -65.2558853303492   -4.13021125311661
  -159.591540865600   83.3186804808856   13.7766318697211
    91.2977740839123  -33.7469229297323   -8.67284703679646
]

const BCOEF = [
     0.72409469413165   -0.57554980753450    0.09768831158356
     2.23827918609380    0.69950955214436   -0.25575749816820
    -4.00258494846342    3.89256733905307   -9.15585615297321
   -21.0035768148465   -17.2154716477721    20.6420759743972
    26.855641362?       192.6722644652495  -38.8044300520628
   206.5513384066188  -161.826461646?       93.6267740770145
  -355.602356121?     -165.207693456?      -29.666905585148? 
]

struct ModelData
    n::Int
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsk::Vector{Float64}
    mw::Vector{Float64}
    kij::Matrix{Float64}
    d::Vector{Float64}
    sij::Matrix{Float64}
    eij::Matrix{Float64}
    delta::Matrix{Float64}
    q::NTuple{4,Float64}
    mbar::Float64
    a::Vector{Float64}
    b::Vector{Float64}
    order1::Float64
    order2::Float64
end

function _vector(v, name)
    try
        a = Float64.(collect(v))
    catch
        throw(ArgumentError("$name must be a finite numeric vector"))
    end
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    all(isfinite, a) || throw(ArgumentError("$name contains non-finite values"))
    return a
end

function _matrix(v, name)
    try
        a = Matrix{Float64}(v)
    catch
        throw(ArgumentError("$name must be a numeric matrix"))
    end
    all(isfinite, a) || throw(ArgumentError("$name contains non-finite values"))
    return a
end

function _composition(v)
    x = _vector(v, "composition")
    all(x .>= 0.0) || throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition must contain a positive amount"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must be normalized to sum to one"))
    return x ./ sx
end

function _coefficients(mbar)
    mbar > 0.0 || throw(ArgumentError("mean segment number must be positive"))
    u = 1.0 - 1.0 / mbar
    v = 1.0 - 2.0 / mbar
    a = zeros(7)
    b = zeros(7)
    for j in 1:7
        a[j] = ACOEF[j, 1] + u * ACOEF[j, 2] + u * v * ACOEF[j, 3]
        b[j] = BCOEF[j, 1] + u * BCOEF[j, 2] + u * v * BCOEF[j, 3]
    end
    return a, b
end

function _build_model(T, x, m, sigma_A, epsilon_K, mw, kij)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be positive"))
    xx = _composition(x)
    mm = _vector(m, "m")
    ss = _vector(sigma_A, "sigma_A")
    ee = _vector(epsilon_K, "epsilon_K")
    ww = _vector(mw, "molar_mass_g_mol")
    n = length(xx)
    n <= 2 || throw(ArgumentError("only one- and two-component systems are supported"))
    length(mm) == n || throw(ArgumentError("m has the wrong length"))
    length(ss) == n || throw(ArgumentError("sigma_A has the wrong length"))
    length(ee) == n || throw(ArgumentError("epsilon_K has the wrong length"))
    length(ww) == n || throw(ArgumentError("molar_mass_g_mol has the wrong length"))
    all(mm .> 0.0) || throw(ArgumentError("m must be positive"))
    all(ss .> 0.0) || throw(ArgumentError("sigma_A must be positive"))
    all(ee .>= 0.0) || throw(ArgumentError("epsilon_K must be nonnegative"))
    all(ww .> 0.0) || throw(ArgumentError("molar masses must be positive"))

    K = _matrix(kij, "kij")
    size(K) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-10 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
        for j in i+1:n
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    d = ss .* (1.0 .- 0.12 .* exp.(-3.0 .* ee ./ T))
    sij = zeros(n, n)
    eij = zeros(n, n)
    delta = zeros(n, n)
    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (ss[i] + ss[j])
            eij[i, j] = (1.0 - K[i, j]) * sqrt(ee[i] * ee[j])
            delta[i, j] = d[i] * d[j] / (d[i] + d[j])
        end
    end

    mbar = sum(xx .* mm)
    q0 = pi / 6.0 * sum(xx .* mm)
    q1 = pi / 6.0 * sum(xx .* mm .* d)
    q2 = pi / 6.0 * sum(xx .* mm .* d.^2)
    q3 = pi / 6.0 * sum(xx .* mm .* d.^3)
    q3 > 0.0 || throw(ArgumentError("segment moments are invalid"))

    a, b = _coefficients(mbar)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            base = xx[i] * xx[j] * mm[i] * mm[j] * sij[i, j]^3
            order1 += base * eij[i, j] / T
            order2 += base * (eij[i, j] / T)^2
        end
    end

    return ModelData(n, xx, mm, ss, ee, ww, K, d, sij, eij, delta,
                     (q0, q1, q2, q3), mbar, a, b, order1, order2)
end

function _cterms(eta, mbar)
    s = 1.0 - eta
    den = 1.0 +
          mbar * (8.0 * eta - 2.0 * eta^2) / s^4 +
          (1.0 - mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (s * (2.0 - eta))^2
    c1 = 1.0 / den
    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (s * (2.0 - eta))^3
    )
    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / s^6 +
        (1.0 - mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 - 480.0 * eta + 264.0) /
        (s * (2.0 - eta))^4
    )
    return c1, c2, c3
end

function _poly(c, eta)
    value = 0.0
    for i in 0:6
        value += c[i + 1] * eta^i
    end
    return value
end

function _poly1(c, eta)
    value = 0.0
    for i in 0:6
        value += c[i + 1] * (i + 1) * eta^i
    end
    return value
end

function _poly2(c, eta)
    value = 0.0
    for i in 1:6
        value += c[i + 1] * (i + 1) * i * eta^(i - 1)
    end
    return value
end

function _gvalues(d, eta, z2, z3)
    n = d.n
    s = 1.0 - z3
    g = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)
    r2 = z2 / eta
    for i in 1:n
        for j in 1:n
            δ = d.delta[i, j]
            g[i, j] = 1.0 / s +
                      3.0 * δ * z2 / s^2 +
                      2.0 * (δ * z2)^2 / s^3
            dg[i, j] = 1.0 / s^2 +
                       3.0 * δ * r2 * (1.0 / s^2 + 2.0 * eta / s^3) +
                       2.0 * δ^2 * r2^2 *
                       (2.0 * eta / s^3 + 3.0 * eta^2 / s^4)
            d2g[i, j] = 2.0 / s^3 +
                         3.0 * δ * r2 * (4.0 / s^3 + 6.0 * eta / s^4) +
                         2.0 * δ^2 * r2^2 *
                         (2.0 / s^3 + 12.0 * eta / s^4 + 12.0 * eta^2 / s^5)
        end
    end
    return g, dg, d2g
end

function _thermo(d, T, eta)
    0.0 < eta < ETA_MAX || throw(ArgumentError("packing fraction is outside the physical range"))
    q0, q1, q2, q3 = d.q
    rhoA = eta / q3
    z0 = rhoA * q0
    z1 = rhoA * q1
    z2 = rhoA * q2
    z3 = rhoA * q3
    s = 1.0 - z3

    g, dg, d2g = _gvalues(d, eta, z2, z3)

    zhs = d.mbar * (
        z3 / s +
        3.0 * z1 * z2 / z0 / s^2 +
        z2^3 / z0 * (3.0 - z3) / s^3
    )
    zhsd = d.mbar * (
        1.0 / s^2 +
        3.0 * z1 * z2 / z0 / z3 * (1.0 + z3) / s^3 +
        6.0 * z2^3 / z0 / z3 / s^4
    )

    zhc = 0.0
    zhcd = 0.0
    for i in 1:d.n
        zhc += d.x[i] * (1.0 - d.m[i]) * eta / g[i, i] * dg[i, i]
        zhcd += d.x[i] * (1.0 - d.m[i]) *
                (-eta * (dg[i, i] / g[i, i])^2 +
                 dg[i, i] / g[i, i] +
                 eta * d2g[i, i] / g[i, i])
    end

    I1 = _poly(d.a, eta)
    I2 = _poly(d.b, eta)
    E1 = _poly1(d.a, eta)
    E2 = _poly1(d.b, eta)
    E1d = _poly2(d.a, eta)
    E2d = _poly2(d.b, eta)
    c1, c2, c3 = _cterms(eta, d.mbar)

    zdsp = -2.0 * pi * rhoA * d.order1 * E1 -
           pi * rhoA * d.order2 * d.mbar * (c2 * eta * I2 + c1 * E2)
    zdspd = zdsp / eta -
            2.0 * pi * rhoA * d.order1 * E1d -
            pi * rhoA * d.order2 * d.mbar *
            (c3 * eta * I2 + 2.0 * c2 * E2 + c1 * E2d)

    Z = 1.0 + zhs + zhc + zdsp
    dZdeta = zhsd + zhcd + zdspd
    rho_mol = rhoA * 1.0e30 / NA
    P = Z * rho_mol * R * T
    dPdrho = R * T * (Z + eta * dZdeta)

    fhs = d.mbar / z0 * (
        3.0 * z1 * z2 / s +
        z2^3 / z3 / s^2 +
        (z2^3 / z3^2 - z0) * log(s)
    )
    fhc = 0.0
    for i in 1:d.n
        fhc += d.x[i] * (1.0 - d.m[i]) * log(g[i, i])
    end
    fdsp = -2.0 * pi * rhoA * I1 * d.order1 -
           pi * rhoA * c1 * d.mbar * I2 * d.order2
    fres = fhs + fhc + fdsp

    return (eta=eta, rhoA=rhoA, rho_mol=rho_mol, z0=z0, z1=z1,
            z2=z2, z3=z3, g=g, dg=dg, d2g=d2g, I1=I1, I2=I2,
            c1=c1, c2=c2, c3=c3, Z=Z, P=P, dZdeta=dZdeta,
            dPdrho=dPdrho, fres=fres)
end

function _temperature_derivative(d, T, th)
    eta = th.eta
    rhoA = th.rhoA
    z1 = th.z1
    z2 = th.z2
    z3 = th.z3
    s = 1.0 - z3

    dt = d.sigma .* (
        (-3.0 .* d.epsk ./ T^2) .* 0.12 .* exp.(-3.0 .* d.epsk ./ T)
    )

    z1t = pi / 6.0 * rhoA * sum(d.x .* d.m .* dt)
    z2t = pi / 6.0 * rhoA * sum(d.x .* d.m .* 2.0 .* d.d .* dt)
    z3t = pi / 6.0 * rhoA * sum(d.x .* d.m .* 3.0 .* d.d.^2 .* dt)

    delt = zeros(d.n, d.n)
    gt = zeros(d.n, d.n)
    for i in 1:d.n
        for j in 1:d.n
            δ = d.delta[i, j]
            delt[i, j] = δ * (
                dt[i] / d.d[i] + dt[j] / d.d[j] -
                (dt[i] + dt[j]) / (d.d[i] + d.d[j])
            )
            gt[i, j] = z3t / s^2 +
                       3.0 * (
                           (delt[i, j] * z2 + δ * z2t) / s^2 +
                           2.0 * δ * z2 * z3t / s^3
                       ) +
                       4.0 * δ * z2 *
                       (1.5 * z3t + delt[i, j] * z2 + δ * z2t) / s^3 +
                       6.0 * (δ * z2)^2 * z3t / s^4
        end
    end

    fhsdt = 6.0 / pi / rhoA * (
        3.0 * (z1t * z2 + z1 * z2t) / s +
        3.0 * z1 * z2 * z3t / s^2 +
        3.0 * z2^2 * z2t / z3 / s^2 +
        z2^3 * (2.0 * z3 * z3t - z3t * s) / (z3^2 * s^3) +
        (3.0 * z2^2 * z2t * z3 - 2.0 * z2^3 * z3t) /
        z3^3 * log(s) +
        (pi / 6.0 * rhoA * d.mbar - z2^3 / z3^2) * z3t / s
    )

    fhcdt = 0.0
    for i in 1:d.n
        fhcdt += d.x[i] * (1.0 - d.m[i]) * gt[i, i] / th.g[i, i]
    end

    I1dt = 0.0
    I2dt = 0.0
    for i in 1:6
        I1dt += d.a[i + 1] * i * eta^(i - 1) * z3t
        I2dt += d.b[i + 1] * i * eta^(i - 1) * z3t
    end
    c1dt = th.c2 * z3t
    fdspdt = -2.0 * pi * rhoA * (I1dt - th.I1 / T) * d.order1 -
             pi * rhoA * d.mbar *
             (c1dt * th.I2 + th.c1 * I2dt - 2.0 * th.c1 * th.I2 / T) *
             d.order2

    return fhsdt + fhcdt + fdspdt
end

function _lnphi(d, T, th)
    th.Z > 0.0 || return fill(NaN, d.n)
    eta = th.eta
    rhoA = th.rhoA
    z0 = th.z0
    z1 = th.z1
    z2 = th.z2
    z3 = th.z3
    s = 1.0 - z3
    n = d.n
    mpart = zeros(n)

    for k in 1:n
        z0dx = rhoA * pi / 6.0 * d.m[k]
        z1dx = rhoA * pi / 6.0 * d.m[k] * d.d[k]
        z2dx = rhoA * pi / 6.0 * d.m[k] * d.d[k]^2
        z3dx = rhoA * pi / 6.0 * d.m[k] * d.d[k]^3

        fhs_sg = (
            3.0 * z1 * z2 / s +
            z2^3 / z3 / s^2 +
            (z2^3 / z3^2 - z0) * log(s)
        ) / z0

        fhs_sx = -z0dx / z0 * fhs_sg +
            (
                3.0 * (z1dx * z2 + z1 * z2dx) / s +
                3.0 * z1 * z2 * z3dx / s^2 +
                3.0 * z2^2 * z2dx / z3 / s^2 +
                z2^3 * z3dx * (3.0 * z3 - 1.0) / z3^2 / s^3 +
                (
                    (3.0 * z2^2 * z2dx * z3 - 2.0 * z2^3 * z3dx) / z3^3 -
                    z0dx
                ) * log(s) +
                (z0 - z2^3 / z3^2) * z3dx / s
            ) / z0

        mhs = d.m[k] * fhs_sg + d.mbar * fhs_sx

        mhc = 0.0
        for i in 1:n
            dgdx = z3dx / s^2 +
                    3.0 * d.delta[i, i] *
                    (z2dx + 2.0 * z2 * z3dx / s) / s^2 +
                    d.delta[i, i]^2 * z2 / s^3 *
                    (4.0 * z2dx + 6.0 * z2 * z3dx / s)
            mhc += d.x[i] * (1.0 - d.m[i]) * dgdx / th.g[i, i]
        end
        mhc += (1.0 - d.m[k]) * log(th.g[k, k])

        da = zeros(7)
        db = zeros(7)
        for i in 1:7
            da[i] = d.m[k] / d.mbar^2 * ACOEF[i, 2] +
                    (3.0 * d.m[k] / d.mbar^2 -
                     4.0 * d.m[k] / d.mbar^3) * ACOEF[i, 3]
            db[i] = d.m[k] / d.mbar^2 * BCOEF[i, 2] +
                    (3.0 * d.m[k] / d.mbar^2 -
                     4.0 * d.m[k] / d.mbar^3) * BCOEF[i, 3]
        end

        I1dx = 0.0
        I2dx = 0.0
        for i in 0:6
            density_a = i == 0 ? 0.0 :
                        d.a[i + 1] * i * eta^(i - 1) * z3dx
            density_b = i == 0 ? 0.0 :
                        d.b[i + 1] * i * eta^(i - 1) * z3dx
            I1dx += density_a + da[i + 1] * eta^i
            I2dx += density_b + db[i + 1] * eta^i
        end

        ord1dx = 0.0
        ord2dx = 0.0
        for i in 1:n
            base = 2.0 * d.m[k] * d.x[i] * d.m[i] *
                   d.sij[i, k]^3
            ord1dx += base * d.eij[i, k] / T
            ord2dx += base * (d.eij[i, k] / T)^2
        end

        c1dx = th.c2 * z3dx -
               th.c1^2 * d.m[k] * (
                   (8.0 * z3 - 2.0 * z3^2) / s^4 -
                   (-2.0 * z3^4 + 12.0 * z3^3 - 27.0 * z3^2 + 20.0 * z3) /
                   (s * (2.0 - z3))^2
               )

        mdsp = -2.0 * pi * rhoA *
               (d.order1 * I1dx + ord1dx * th.I1) -
               pi * rhoA * th.c1 * d.mbar *
               (d.order2 * I2dx + ord2dx * th.I2) -
               pi * rhoA *
               (th.c1 * d.m[k] + c1dx * d.mbar) *
               d.order2 * th.I2

        mpart[k] = mhs + mhc + mdsp
    end

    myresq = -sum(d.x .* mpart)
    lnphi = zeros(n)
    for k in 1:n
        lnphi[k] = myresq + mpart[k] + th.fres + th.Z - 1.0 - log(th.Z)
    end
    return lnphi
end

function _state_at_eta(d, T, eta)
    th = _thermo(d, T, eta)
    dfdt = _temperature_derivative(d, T, th)
    hres = R * T * (-T * dfdt + th.Z - 1.0)
    sres = R * (-T * dfdt - th.fres + log(th.Z))
    lnphi = _lnphi(d, T, th)
    return (thermo=th, lnphi=lnphi, phi=exp.(lnphi),
            Hres=hres, Sres=sres,
            Gres=R * T * (th.fres + th.Z - 1.0 - log(th.Z)))
end

function _pressure_at_eta(d, T, eta)
    eta == 0.0 && return 0.0
    return _thermo(d, T, eta).P
end

function _bisect_root(d, T, P, lo, hi, flo, fhi)
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(d, T, mid) - P
        if abs(fm) <= max(1.0e-10 * max(P, 1.0), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return 0.5 * (lo + hi)
end

function _roots(d, T, P)
    P > 0.0 || return Float64[]
    grid = Float64[0.0]
    for k in 1:90
        push!(grid, 10.0^(-12.0 + 10.0 * k / 90.0))
    end
    for k in 1:280
        push!(grid, 0.01 + (ETA_MAX - 0.01) * k / 280.0)
    end
    sort!(unique!(grid))

    roots = Float64[]
    prev_eta = 0.0
    prev_f = -P
    have_prev = true

    for eta in grid[2:end]
        f = try
            _pressure_at_eta(d, T, eta) - P
        catch
            NaN
        end
        if !isfinite(f)
            have_prev = false
            continue
        end
        if abs(f) <= max(1.0e-10 * max(P, 1.0), 1.0e-12)
            push!(roots, eta)
        elseif have_prev && signbit(f) != signbit(prev_f)
            push!(roots, _bisect_root(d, T, P, prev_eta, eta, prev_f, f))
        end
        prev_eta = eta
        prev_f = f
        have_prev = true
    end

    sort!(roots)
    unique_roots = Float64[]
    for r in roots
        if isempty(unique_roots) || abs(r - unique_roots[end]) > 1.0e-7
            push!(unique_roots, r)
        end
    end
    return unique_roots
end

function _root_state(d, T, P, which)
    roots = _roots(d, T, P)
    isempty(roots) && return nothing
    eta = if which == "vapor"
        roots[1]
    elseif which == "liquid"
        roots[end]
    else
        best = roots[1]
        bestg = _state_at_eta(d, T, best).Gres
        for r in roots[2:end]
            st = _state_at_eta(d, T, r)
            if st.Gres < bestg
                best = r
                bestg = st.Gres
            end
        end
        best
    end
    return _state_at_eta(d, T, eta)
end

function _failed_state(n, phase)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            P_Pa=NaN, eta=NaN, phase=phase, converged=false)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("P_Pa must be positive"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    d = _build_model(T, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    st = _root_state(d, T, P, ph)
    st === nothing && return _failed_state(d.n, ph)

    th = st.thermo
    mwmix = sum(d.x .* d.mw) / 1000.0
    return (rho_mol_m3=th.rho_mol,
            rho_mass_kg_m3=th.rho_mol * mwmix,
            Z=th.Z,
            Ares_J_mol=R * T * th.fres,
            Hres_J_mol=st.Hres,
            Sres_J_mol_K=st.Sres,
            lnphi=st.lnphi,
            phi=st.phi,
            P_Pa=th.P,
            eta=th.eta,
            phase=ph,
            converged=true)
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    d = _build_model(T, x, m, sigma_A, epsilon_K,
                     fill(1.0, length(_composition(x))), kij)
    eta = rho * NA / 1.0e30 * d.q[4]
    if !(0.0 < eta < ETA_MAX)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN,
                rho_mol_m3=rho, eta=eta, converged=false)
    end

    th = _thermo(d, T, eta)
    return (P_Pa=th.P, Z=th.Z, Ares_J_mol=R * T * th.fres,
            rho_mol_m3=rho, eta=eta, converged=true)
end

function _logsumexp(v)
    finite = [z for z in v if isfinite(z)]
    isempty(finite) && return -Inf
    mx = maximum(finite)
    return mx + log(sum(exp(z - mx) for z in finite))
end

function _bubble_eval(T, P, xL, m, sigma_A, epsilon_K, mw, kij)
    dL = _build_model(T, xL, m, sigma_A, epsilon_K, mw, kij)
    liquid = _root_state(dL, T, P, "liquid")
    liquid === nothing &&
        return (ok=false, residual=NaN, y=fill(NaN, 2),
                rhoL=NaN, rhoV=NaN)

    y = copy(dL.x)
    vapor = nothing
    for _ in 1:80
        dV = _build_model(T, y, m, sigma_A, epsilon_K, mw, kij)
        vapor = _root_state(dV, T, P, "vapor")
        vapor === nothing &&
            return (ok=false, residual=NaN, y=fill(NaN, 2),
                    rhoL=NaN, rhoV=NaN)

        weights = fill(-Inf, 2)
        for i in 1:2
            if dL.x[i] > 0.0
                weights[i] = log(dL.x[i]) +
                             liquid.lnphi[i] - vapor.lnphi[i]
            end
        end
        ls = _logsumexp(weights)
        ynew = zeros(2)
        for i in 1:2
            ynew[i] = isfinite(weights[i]) ? exp(weights[i] - ls) : 0.0
        end
        ytrial = 0.5 .* y .+ 0.5 .* ynew
        ytrial ./= sum(ytrial)
        if maximum(abs.(ytrial .- y)) < 1.0e-9
            y = ytrial
            break
        end
        y = ytrial
    end

    dV = _build_model(T, y, m, sigma_A, epsilon_K, mw, kij)
    vapor = _root_state(dV, T, P, "vapor")
    vapor === nothing &&
        return (ok=false, residual=NaN, y=fill(NaN, 2),
                rhoL=NaN, rhoV=NaN)

    weights = fill(-Inf, 2)
    for i in 1:2
        if dL.x[i] > 0.0
            weights[i] = log(dL.x[i]) +
                         liquid.lnphi[i] - vapor.lnphi[i]
        end
    end
    residual = _logsumexp(weights)
    return (ok=isfinite(residual), residual=residual, y=y,
            rhoL=liquid.thermo.rho_mol, rhoV=vapor.thermo.rho_mol)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    xL = _composition(x_liquid)
    length(xL) == 2 ||
        throw(ArgumentError("bubble_point requires a binary composition"))

    _build_model(T, xL, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

    previous = nothing
    bracket = nothing
    for k in 0:90
        P = 10.0^(-3.0 + 15.0 * k / 90.0)
        current = _bubble_eval(T, P, xL, m, sigma_A,
                              epsilon_K, molar_mass_g_mol, kij)
        if current.ok
            if abs(current.residual) < 1.0e-9
                return (P_Pa=P, y_vapor=current.y,
                        rho_liquid_mol_m3=current.rhoL,
                        rho_vapor_mol_m3=current.rhoV,
                        converged=true)
            end
            if previous !== nothing &&
               previous.ok &&
               signbit(previous.residual) != signbit(current.residual)
                bracket = (previous.P, P, previous.data, current)
                break
            end
            previous = (P=P, ok=true, residual=current.residual, data=current)
        end
    end

    bracket === nothing &&
        return (P_Pa=NaN, y_vapor=fill(NaN, 2),
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false)

    lo, hi, lo_data, hi_data = bracket
    bestP = lo
    best = lo_data
    for _ in 1:70
        mid = sqrt(lo * hi)
        current = _bubble_eval(T, mid, xL, m, sigma_A,
                              epsilon_K, molar_mass_g_mol, kij)
        current.ok || break
        bestP = mid
        best = current
        if abs(current.residual) < 1.0e-9
            break
        end
        if signbit(current.residual) == signbit(lo_data.residual)
            lo = mid
            lo_data = current
        else
            hi = mid
            hi_data = current
        end
    end

    return (P_Pa=bestP, y_vapor=best.y,
            rho_liquid_mol_m3=best.rhoL,
            rho_vapor_mol_m3=best.rhoV,
            converged=best.ok && isfinite(best.residual) &&
                      abs(best.residual) < 1.0e-6)
end

end