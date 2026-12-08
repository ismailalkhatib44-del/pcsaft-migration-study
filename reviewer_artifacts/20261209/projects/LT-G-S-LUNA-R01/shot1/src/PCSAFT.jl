module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const ETA_MAX = 0.7404

const A0 = [
    0.91056314451539, 0.63612814494991, 2.68613478913903,
   -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123
]
const A1 = [
   -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
   -33.7469229307323
]
const A2 = [
   -0.09061483509767, 0.45278428063920, 0.59627007280101,
   -1.72418291311787, -4.13021125311661, 13.7766318697211,
   -8.67284703679646
]
const B0 = [
    0.72409469413165, 2.23827918609380, -4.00258494846342,
   -21.0035768148450, 26.8556413630870, 206.551338410000,
   -355.602356120000
]
const B1 = [
   -0.57554980753450, 0.69950955210000, 3.89256733900000,
   -17.2154716480000, 192.672264470000, -161.826461650000,
   -165.207693460000
]
const B2 = [
    0.09768831158356, -0.25575749820000, -9.15585615300000,
    20.6420759740000, -38.8044300520000, 93.6267740770000,
    -29.6669055850000
]

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    if v isa Number
        return [Float64(v)]
    end
    a = Float64.(collect(v))
    isempty(a) && throw(ArgumentError("$name must not be empty"))
    return a
end

function _parameters(m, sigma, epsilon_K, molar_mass_g_mol, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    wv = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    n = length(mv)
    length(sv) == n || throw(ArgumentError("m, sigma_A, epsilon_K, and molar_mass_g_mol must have equal length"))
    length(ev) == n || throw(ArgumentError("m, sigma_A, epsilon_K, and molar_mass_g_mol must have equal length"))
    length(wv) == n || throw(ArgumentError("m, sigma_A, epsilon_K, and molar_mass_g_mol must have equal length"))
    (n == 1 || n == 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    all(isfinite, mv) && all(mv .> 0) || throw(ArgumentError("all segment numbers m must be positive"))
    all(isfinite, sv) && all(sv .> 0) || throw(ArgumentError("all segment diameters must be positive"))
    all(isfinite, ev) && all(ev .> 0) || throw(ArgumentError("all epsilon_K values must be positive"))
    all(isfinite, wv) && all(wv .> 0) || throw(ArgumentError("all molar masses must be positive"))
    km = Float64.(Matrix(kij))
    size(km) == (n, n) || throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, km) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(km .- km')) < 1e-10 || throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(km))) < 1e-10 || throw(ArgumentError("the diagonal of kij must be zero"))
    return Parameters(mv, sv, ev, wv, km)
end

function _composition(x, n; strict_positive=false)
    xv = _vector(x, "x")
    length(xv) == n || throw(ArgumentError("x has the wrong number of components"))
    all(isfinite, xv) && all(xv .>= 0) || throw(ArgumentError("composition entries must be nonnegative and finite"))
    strict_positive && any(xv .<= 0) && throw(ArgumentError("bubble-point liquid compositions must be strictly positive"))
    s = sum(xv)
    s > 0 || throw(ArgumentError("composition must have a positive sum"))
    return xv ./ s
end

function _coefficients(mbar)
    q = (mbar - 1.0) / mbar
    r = (mbar - 2.0) / mbar
    return A0 .+ q .* A1 .+ (q * r) .* A2,
           B0 .+ q .* B1 .+ (q * r) .* B2
end

function _mixture(T, x, p::Parameters)
    n = length(p.m)
    d = p.sigma .* (1 .- 0.12 .* exp.(-3 .* p.epsilon ./ T))
    sij = zeros(n, n)
    uij = zeros(n, n)
    dab = zeros(n, n)
    for i in 1:n, j in 1:n
        sij[i, j] = 0.5 * (p.sigma[i] + p.sigma[j])
        uij[i, j] = (1 - p.kij[i, j]) * sqrt(p.epsilon[i] * p.epsilon[j])
        dab[i, j] = d[i] * d[j] / (d[i] + d[j])
    end
    c = pi / 6
    z0t = c * sum(x[i] * p.m[i] for i in 1:n)
    z1t = c * sum(x[i] * p.m[i] * d[i] for i in 1:n)
    z2t = c * sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    z3t = c * sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    mbar = sum(x .* p.m)
    a, b = _coefficients(mbar)
    o1 = 0.0
    o2 = 0.0
    for i in 1:n, j in 1:n
        q = x[i] * x[j] * p.m[i] * p.m[j] * sij[i, j]^3
        o1 += q * uij[i, j] / T
        o2 += q * (uij[i, j] / T)^2
    end
    return (d=d, sij=sij, uij=uij, dab=dab, z0t=z0t, z1t=z1t,
            z2t=z2t, z3t=z3t, mbar=mbar, a=a, b=b, order1=o1, order2=o2)
end

function _c1(eta, mbar)
    z = 1 - eta
    den = 1 + mbar * (8eta - 2eta^2) / z^4 +
          (1 - mbar) * (20eta - 27eta^2 + 12eta^3 - 2eta^4) /
          (z * (2 - eta))^2
    return 1 / den
end

function _state_eta(T, eta, x, p::Parameters)
    mix = _mixture(T, x, p)
    eta > 0 && eta < ETA_MAX || throw(DomainError(eta, "packing fraction is outside the physical range"))
    rhoA = eta / mix.z3t
    z0 = rhoA * mix.z0t
    z1 = rhoA * mix.z1t
    z2 = rhoA * mix.z2t
    z3 = eta
    om = 1 - eta
    n = length(p.m)

    gij = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)
    for i in 1:n, j in 1:n
        q = mix.dab[i, j] * z2
        gij[i, j] = 1 / om + 3q / om^2 + 2q^2 / om^3
        dg[i, j] = 1 / om^2 +
                   3 * mix.dab[i, j] * z2 * (1 + eta) / eta / om^3 +
                   (mix.dab[i, j] * z2 / om^2)^2 * (4 + 2eta) / eta
        d2g[i, j] = 2 / om^3 +
                    6 * mix.dab[i, j] * z2 / eta / om^4 * (2 + eta) +
                    (2 * mix.dab[i, j] * z2 / eta)^2 *
                    (1 + 4eta + eta^2) / om^5
    end

    zhs = mix.mbar * (eta / om + 3z1 * z2 / z0 / om^2 +
                      z2^3 / z0 * (3 - eta) / om^3)
    zhsd = mix.mbar * (1 / om^2 +
                       3z1 * z2 / z0 / eta * (1 + eta) / om^3 +
                       6z2^3 / z0 / eta / om^4)

    zhc = 0.0
    zhcd = 0.0
    for i in 1:n
        fac = x[i] * (1 - p.m[i])
        zhc += fac * eta / gij[i, i] * dg[i, i]
        zhcd += fac * (-eta * (dg[i, i] / gij[i, i])^2 +
                       dg[i, i] / gij[i, i] + eta / gij[i, i] * d2g[i, i])
    end

    I1 = sum(mix.a[j + 1] * eta^j for j in 0:6)
    I2 = sum(mix.b[j + 1] * eta^j for j in 0:6)
    d_eta_etaI1 = sum(mix.a[j + 1] * (j + 1) * eta^j for j in 0:6)
    d_eta_etaI2 = sum(mix.b[j + 1] * (j + 1) * eta^j for j in 0:6)
    c1 = _c1(eta, mix.mbar)
    c2 = -c1^2 * (
        mix.mbar * (-4eta^2 + 20eta + 8) / om^5 +
        (1 - mix.mbar) * (2eta^3 + 12eta^2 - 48eta + 40) /
        (om * (2 - eta))^3
    )
    zdsp = -2pi * rhoA * d_eta_etaI1 * mix.order1 -
           pi * rhoA * mix.order2 * mix.mbar *
           (c2 * I2 * eta + c1 * d_eta_etaI2)
    z = 1 + zhs + zhc + zdsp
    p_pa = z * rhoA * KB * T * 1e30

    fhs = mix.mbar * (
        3z1 * z2 / om + z2^3 / z3 / om^2 +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0
    fhc = sum(x[i] * (1 - p.m[i]) * log(gij[i, i]) for i in 1:n)
    fdsp = -2pi * rhoA * I1 * mix.order1 -
           pi * rhoA * c1 * mix.mbar * I2 * mix.order2
    ares = fhs + fhc + fdsp
    dzdeta = zhsd + zhcd
    c3 = 2c2^2 / c1 - c1^2 * (
        mix.mbar * (-12eta^2 + 72eta + 60) / om^6 +
        (1 - mix.mbar) * (-6eta^4 - 48eta^3 + 288eta^2 - 480eta + 264) /
        (om * (2 - eta))^4
    )
    d2_eta_etaI1 = sum(j == 0 ? 0.0 :
        mix.a[j + 1] * (j + 1) * j * eta^(j - 1) for j in 0:6)
    d2_eta_etaI2 = sum(j == 0 ? 0.0 :
        mix.b[j + 1] * (j + 1) * j * eta^(j - 1) for j in 0:6)
    d2zdsp = zdsp / eta - 2pi * rhoA * d2_eta_etaI1 * mix.order1 -
             pi * rhoA * mix.order2 * mix.mbar *
             (c3 * I2 * eta + 2c2 * d_eta_etaI2 + c1 * d2_eta_etaI2)
    dpdrho = (z + eta * (dzdeta + d2zdsp)) * KB * T * 1e30 / mix.z3t
    return (P=p_pa, Z=z, A=ares, gij=gij, rhoA=rhoA, eta=eta,
            dpdrho=dpdrho, mix=mix)
end

function _ares_rho(T, rho, x, p::Parameters)
    mix = _mixture(T, x, p)
    eta = rho * NA / 1e30 * mix.z3t
    return _state_eta(T, eta, x, p).A
end

function _pressure_eta(T, eta, x, p)
    return _state_eta(T, eta, x, p).P
end

function _density_roots(T, P, x, p::Parameters)
    grid = Float64[]
    append!(grid, 10 .^ range(log10(1e-12), log10(0.02), length=260))
    append!(grid, collect(range(0.02, ETA_MAX, length=520)))
    sort!(unique!(grid))
    vals = similar(grid)
    for i in eachindex(grid)
        vals[i] = _pressure_eta(T, grid[i], x, p) - P
    end
    roots = Float64[]
    for i in 1:length(grid)-1
        f1, f2 = vals[i], vals[i + 1]
        if f1 == 0
            push!(roots, grid[i])
        elseif f1 * f2 < 0
            lo, hi = grid[i], grid[i + 1]
            flo = f1
            for _ in 1:90
                mid = 0.5 * (lo + hi)
                fm = _pressure_eta(T, mid, x, p) - P
                if abs(fm) < max(1e-7, 1e-11 * P)
                    lo = mid
                    hi = mid
                    break
                elseif flo * fm <= 0
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end
            push!(roots, 0.5 * (lo + hi))
        end
    end
    sort!(unique!(r -> round(r, digits=12), roots))
    return roots
end

function _choose_root(T, P, x, p, phase)
    roots = _density_roots(T, P, x, p)
    isempty(roots) && return nothing
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    else
        best = first(roots)
        bestg = Inf
        for eta in roots
            st = _state_eta(T, eta, x, p)
            g = st.A + st.Z - 1 - log(st.Z)
            if g < bestg
                bestg = g
                best = eta
            end
        end
        return best
    end
end

function _lnphi(T, rho, x, p::Parameters, base)
    n = length(x)
    deriv = zeros(n)
    for k in 1:n
        h = 1e-6
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        deriv[k] = (_ares_rho(T, rho, xp, p) -
                    _ares_rho(T, rho, xm, p)) / (2h)
    end
    sder = dot(x, deriv)
    return [base.A + base.Z - 1 + deriv[k] - sder - log(base.Z)
            for k in 1:n]
end

function _state_result(T, P, x, p::Parameters, phase)
    eta = _choose_root(T, P, x, p, phase)
    eta === nothing && return nothing
    base = _state_eta(T, eta, x, p)
    rho = base.rhoA * 1e30 / NA
    ht = max(1e-3, 2e-5 * T)
    ap = _ares_rho(T + ht, rho, x, p)
    am = _ares_rho(T - ht, rho, x, p)
    dadt = (ap - am) / (2ht)
    hres = R * T * (-T * dadt + base.Z - 1)
    sres = R * (-T * dadt - base.A + log(base.Z))
    lnphi = _lnphi(T, rho, x, p, base)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    return (rho_mol_m3=rho, mass_density_kg_m3=rho * dot(x, p.mass) / 1000,
            Z=base.Z, Ares_J_mol=R * T * base.A, Hres_J_mol=hres,
            Sres_J_mol_K=sres, lnphi=lnphi, phi=phi,
            converged=true, packing_fraction=eta, phase=phase)
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = Float64(T_K)
    P = Float64(P_Pa)
    T > 0 || throw(ArgumentError("T_K must be positive"))
    P > 0 || throw(ArgumentError("P_Pa must be positive"))
    ph = phase isa Symbol ? String(phase) : String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _parameters(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xv = _composition(x, length(p.m))
    result = _state_result(T, P, xv, p, ph)
    result === nothing &&
        return (rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
                Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
                lnphi=fill(NaN, length(xv)), phi=fill(NaN, length(xv)),
                converged=false, packing_fraction=NaN, phase=ph)
    return result
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    T > 0 || throw(ArgumentError("T_K must be positive"))
    rho > 0 || throw(ArgumentError("rho_mol_m3 must be positive"))
    p = _parameters(m, sigma_A, epsilon_K,
                    fill(1.0, length(_vector(m, "m"))), kij)
    xv = _composition(x, length(p.m))
    mix = _mixture(T, xv, p)
    eta = rho * NA / 1e30 * mix.z3t
    if eta >= ETA_MAX
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    st = _state_eta(T, eta, xv, p)
    return (P_Pa=st.P, Z=st.Z, Ares_J_mol=R * T * st.A, converged=true)
end

function _logistic(v)
    v >= 0 ? 1 / (1 + exp(-v)) : exp(v) / (1 + exp(v))
end

function _logit(y)
    log(y / (1 - y))
end

function _bubble_residual(T, P, y1, xl, p::Parameters)
    y = [y1, 1 - y1]
    l = _state_result(T, P, xl, p, "liquid")
    v = _state_result(T, P, y, p, "vapor")
    (l === nothing || v === nothing) && return nothing
    r = [log(xl[i]) + l.lnphi[i] - log(y[i]) - v.lnphi[i] for i in 1:2]
    return r, l, v
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    T > 0 || throw(ArgumentError("T_K must be positive"))
    p = _parameters(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    xl = _composition(x_liquid, 2; strict_positive=true)

    P = 1e5
    y1 = xl[1]
    found = false
    for fac in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0,
                0.3, 0.1, 0.03, 0.01, 0.003, 0.001)
        q = _bubble_residual(T, P * fac, y1, xl, p)
        if q !== nothing
            P *= fac
            found = true
            break
        end
    end
    found || return (P_Pa=NaN, y_vapor=[NaN, NaN],
                     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                     converged=false)

    u = log(P)
    v = _logit(clamp(y1, 1e-8, 1 - 1e-8))
    lastq = nothing
    converged = false
    for _ in 1:60
        P = exp(u)
        y1 = _logistic(v)
        q = _bubble_residual(T, P, y1, xl, p)
        q === nothing && break
        r, l, vap = q
        lastq = q
        norm(r) < 1e-8 && (converged = true; break)

        du, dv = 2e-4, 2e-4
        qp = _bubble_residual(T, exp(u + du), y1, xl, p)
        qm = _bubble_residual(T, P, _logistic(v + dv), xl, p)
        (qp === nothing || qm === nothing) && break
        J11 = (qp[1][1] - r[1]) / du
        J21 = (qp[1][2] - r[2]) / du
        J12 = (qm[1][1] - r[1]) / dv
        J22 = (qm[1][2] - r[2]) / dv
        detj = J11 * J22 - J12 * J21
        abs(detj) > 1e-14 || break
        du_step = (-r[1] * J22 + J12 * r[2]) / detj
        dv_step = (J21 * r[1] - J11 * r[2]) / detj
        scale = 1.0
        oldnorm = norm(r)
        accepted = false
        for _ in 1:10
            un = clamp(u + scale * du_step, log(1e-3), log(1e10))
            vn = clamp(v + scale * dv_step, -30.0, 30.0)
            qn = _bubble_residual(T, exp(un), _logistic(vn), xl, p)
            if qn !== nothing && norm(qn[1]) < oldnorm
                u, v = un, vn
                accepted = true
                break
            end
            scale *= 0.5
        end
        accepted || break
    end

    if lastq === nothing
        return (P_Pa=NaN, y_vapor=[NaN, NaN],
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false)
    end
    r, l, vap = lastq
    y = [_logistic(v), 1 - _logistic(v)]
    return (P_Pa=exp(u), y_vapor=y,
            rho_liquid_mol_m3=l.rho_mol_m3,
            rho_vapor_mol_m3=vap.rho_mol_m3,
            converged=converged || norm(r) < 1e-6)
end

end