module PCSAFT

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
    n == 1 || n == 2 ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(sv) == n ||
        throw(ArgumentError("parameter vectors must have equal length"))
    length(ev) == n ||
        throw(ArgumentError("parameter vectors must have equal length"))
    length(wv) == n ||
        throw(ArgumentError("parameter vectors must have equal length"))

    all(isfinite, mv) && all(>(0.0), mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(isfinite, sv) && all(>(0.0), sv) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(isfinite, ev) && all(>(0.0), ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))
    all(isfinite, wv) && all(>(0.0), wv) ||
        throw(ArgumentError("all molar masses must be positive"))

    km = if kij isa Number
        n == 1 || throw(ArgumentError("kij must be an n by n matrix"))
        reshape([Float64(kij)], 1, 1)
    else
        Float64.(Matrix(kij))
    end

    size(km) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(isfinite, km) ||
        throw(ArgumentError("kij must contain finite values"))

    for i in 1:n
        abs(km[i, i]) < 1.0e-10 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in i+1:n
            abs(km[i, j] - km[j, i]) < 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    return Parameters(mv, sv, ev, wv, km)
end

function _composition(x, n; strict_positive=false)
    xv = _vector(x, "x")
    length(xv) == n ||
        throw(ArgumentError("x has the wrong number of components"))
    all(isfinite, xv) && all(>=(0.0), xv) ||
        throw(ArgumentError("composition entries must be nonnegative and finite"))
    strict_positive && any(<=(0.0), xv) &&
        throw(ArgumentError("bubble-point liquid compositions must be strictly positive"))
    sumx = sum(xv)
    sumx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    return xv ./ sumx
end

function _coefficients(mbar)
    q = (mbar - 1.0) / mbar
    r = (mbar - 2.0) / mbar
    return A0 .+ q .* A1 .+ (q * r) .* A2,
           B0 .+ q .* B1 .+ (q * r) .* B2
end

function _mixture(T, x, p::Parameters)
    n = length(p.m)
    d = p.sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* p.epsilon ./ T))
    sij = zeros(n, n)
    uij = zeros(n, n)
    dab = zeros(n, n)

    for i in 1:n
        for j in 1:n
            sij[i, j] = 0.5 * (p.sigma[i] + p.sigma[j])
            uij[i, j] = (1.0 - p.kij[i, j]) *
                        sqrt(p.epsilon[i] * p.epsilon[j])
            dab[i, j] = d[i] * d[j] / (d[i] + d[j])
        end
    end

    c = pi / 6.0
    mbar = sum(x[i] * p.m[i] for i in 1:n)
    z0t = c * mbar
    z1t = c * sum(x[i] * p.m[i] * d[i] for i in 1:n)
    z2t = c * sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    z3t = c * sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    a, b = _coefficients(mbar)

    order1 = 0.0
    order2 = 0.0
    for i in 1:n
        for j in 1:n
            q = x[i] * x[j] * p.m[i] * p.m[j] * sij[i, j]^3
            order1 += q * uij[i, j] / T
            order2 += q * (uij[i, j] / T)^2
        end
    end

    return (d=d, sij=sij, uij=uij, dab=dab, z0t=z0t, z1t=z1t,
            z2t=z2t, z3t=z3t, mbar=mbar, a=a, b=b,
            order1=order1, order2=order2)
end

function _c1(eta, mbar)
    om = 1.0 - eta
    den = 1.0 +
          mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
          (1.0 - mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (om * (2.0 - eta))^2
    return 1.0 / den
end

function _state_eta(T, eta, x, p::Parameters)
    eta > 0.0 && eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical range"))

    mix = _mixture(T, x, p)
    rhoA = eta / mix.z3t
    z0 = rhoA * mix.z0t
    z1 = rhoA * mix.z1t
    z2 = rhoA * mix.z2t
    om = 1.0 - eta
    n = length(p.m)

    gij = zeros(n, n)
    dg = zeros(n, n)
    d2g = zeros(n, n)

    for i in 1:n
        for j in 1:n
            q = mix.dab[i, j] * z2
            gij[i, j] = 1.0 / om + 3.0 * q / om^2 + 2.0 * q^2 / om^3
            dg[i, j] = 1.0 / om^2 +
                       3.0 * mix.dab[i, j] * z2 * (1.0 + eta) /
                       (eta * om^3) +
                       (mix.dab[i, j] * z2 / om^2)^2 *
                       (4.0 + 2.0 * eta) / eta
            d2g[i, j] = 2.0 / om^3 +
                        6.0 * mix.dab[i, j] * z2 * (2.0 + eta) /
                        (eta * om^4) +
                        (2.0 * mix.dab[i, j] * z2 / eta)^2 *
                        (1.0 + 4.0 * eta + eta^2) / om^5
        end
    end

    zhs = mix.mbar * (
        eta / om +
        3.0 * z1 * z2 / z0 / om^2 +
        z2^3 / z0 * (3.0 - eta) / om^3)

    zhsd = mix.mbar * (
        1.0 / om^2 +
        3.0 * z1 * z2 / z0 / eta * (1.0 + eta) / om^3 +
        6.0 * z2^3 / z0 / eta / om^4)

    zhc = 0.0
    zhcd = 0.0
    for i in 1:n
        fac = x[i] * (1.0 - p.m[i])
        zhc += fac * eta / gij[i, i] * dg[i, i]
        zhcd += fac * (
            -eta * (dg[i, i] / gij[i, i])^2 +
            dg[i, i] / gij[i, i] +
            eta * d2g[i, i] / gij[i, i])
    end

    I1 = sum(mix.a[j + 1] * eta^j for j in 0:6)
    I2 = sum(mix.b[j + 1] * eta^j for j in 0:6)
    eI1 = sum(mix.a[j + 1] * (j + 1) * eta^j for j in 0:6)
    eI2 = sum(mix.b[j + 1] * (j + 1) * eta^j for j in 0:6)

    c1 = _c1(eta, mix.mbar)
    c2 = -c1^2 * (
        mix.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mix.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om * (2.0 - eta))^3)

    zdsp = -2.0 * pi * rhoA * eI1 * mix.order1 -
           pi * rhoA * mix.order2 * mix.mbar *
           (c2 * I2 * eta + c1 * eI2)

    Z = 1.0 + zhs + zhc + zdsp
    P = Z * rhoA * KB * T * 1.0e30

    fhs = mix.mbar * (
        3.0 * z1 * z2 / om +
        z2^3 / eta / om^2 +
        (z2^3 / eta^2 - z0) * log(om)) / z0

    fhc = sum(x[i] * (1.0 - p.m[i]) * log(gij[i, i]) for i in 1:n)
    fdsp = -2.0 * pi * rhoA * I1 * mix.order1 -
           pi * rhoA * c1 * mix.mbar * I2 * mix.order2
    A = fhs + fhc + fdsp

    c3 = 2.0 * c2^2 / c1 - c1^2 * (
        mix.mbar * (-12.0 * eta^2 + 72.0 * eta + 60.0) / om^6 +
        (1.0 - mix.mbar) *
        (-6.0 * eta^4 - 48.0 * eta^3 + 288.0 * eta^2 -
         480.0 * eta + 264.0) / (om * (2.0 - eta))^4)

    d2eI1 = sum(j == 0 ? 0.0 :
        mix.a[j + 1] * (j + 1) * j * eta^(j - 1) for j in 0:6)
    d2eI2 = sum(j == 0 ? 0.0 :
        mix.b[j + 1] * (j + 1) * j * eta^(j - 1) for j in 0:6)

    d2zdsp = zdsp / eta -
             2.0 * pi * rhoA * d2eI1 * mix.order1 -
             pi * rhoA * mix.order2 * mix.mbar *
             (c3 * I2 * eta + 2.0 * c2 * eI2 + c1 * d2eI2)

    dpdrho = (Z + eta * (zhsd + zhcd + d2zdsp)) *
             KB * T * 1.0e30 / mix.z3t

    return (P=P, Z=Z, A=A, gij=gij, rhoA=rhoA, eta=eta,
            dpdrho=dpdrho, mix=mix)
end

function _ares_rho(T, rho, x, p::Parameters)
    mix = _mixture(T, x, p)
    eta = rho * NA / 1.0e30 * mix.z3t
    return _state_eta(T, eta, x, p).A
end

function _density_roots(T, P, x, p::Parameters)
    grid = Float64[]
    append!(grid, 10.0 .^ range(-12.0, log10(0.02), length=280))
    append!(grid, collect(range(0.02, ETA_MAX, length=560)))
    sort!(grid)

    values = Float64[]
    for eta in grid
        push!(values, _state_eta(T, eta, x, p).P - P)
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        f1 = values[i]
        f2 = values[i + 1]

        if f1 == 0.0
            push!(roots, grid[i])
        elseif isfinite(f1) && isfinite(f2) && f1 * f2 < 0.0
            lo = grid[i]
            hi = grid[i + 1]
            flo = f1

            for _ in 1:120
                mid = 0.5 * (lo + hi)
                fm = _state_eta(T, mid, x, p).P - P
                if abs(fm) <= max(1.0e-7, 1.0e-11 * P)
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
            push!(roots, 0.5 * (lo + hi))
        end
    end

    sort!(roots)
    unique_roots = Float64[]
    for root in roots
        if isempty(unique_roots) ||
           abs(root - unique_roots[end]) > 1.0e-8 * max(1.0, abs(root))
            push!(unique_roots, root)
        end
    end
    return unique_roots
end

function _choose_root(T, P, x, p::Parameters, phase)
    roots = _density_roots(T, P, x, p)
    isempty(roots) && return nothing

    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    bestg = Inf
    for eta in roots
        st = _state_eta(T, eta, x, p)
        g = st.A + st.Z - 1.0 - log(st.Z)
        if isfinite(g) && g < bestg
            best = eta
            bestg = g
        end
    end
    return best
end

function _lnphi(T, rho, x, p::Parameters, base)
    n = length(x)
    deriv = zeros(n)
    h = 1.0e-6

    for k in 1:n
        xp = copy(x)
        xm = copy(x)
        xp[k] += h
        xm[k] -= h
        deriv[k] = (_ares_rho(T, rho, xp, p) -
                    _ares_rho(T, rho, xm, p)) / (2.0 * h)
    end

    weighted = sum(x[i] * deriv[i] for i in 1:n)
    return [
        base.A + base.Z - 1.0 + deriv[k] - weighted - log(base.Z)
        for k in 1:n
    ]
end

function _state_result(T, P, x, p::Parameters, phase)
    eta = _choose_root(T, P, x, p, phase)
    eta === nothing && return nothing

    base = _state_eta(T, eta, x, p)
    rho = base.rhoA * 1.0e30 / NA

    ht = max(1.0e-3, 2.0e-5 * T)
    ap = _ares_rho(T + ht, rho, x, p)
    am = _ares_rho(T - ht, rho, x, p)
    dadt = (ap - am) / (2.0 * ht)

    Hres = R * T * (-T * dadt + base.Z - 1.0)
    Sres = R * (-T * dadt - base.A + log(base.Z))
    lnphi = _lnphi(T, rho, x, p, base)
    phi = exp.(clamp.(lnphi, -700.0, 700.0))
    mass_density = rho * sum(x[i] * p.mass[i] for i in eachindex(x)) / 1000.0

    return (
        rho_mol_m3=rho,
        mass_density_kg_m3=mass_density,
        Z=base.Z,
        Ares_J_mol=R * T * base.A,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=phi,
        converged=true,
        packing_fraction=eta,
        phase=phase
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = Float64(T_K)
    P = Float64(P_Pa)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be positive and finite"))

    ph = String(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    params = _parameters(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xv = _composition(x, length(params.m))
    result = _state_result(T, P, xv, params, ph)

    result === nothing && return (
        rho_mol_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, length(xv)),
        phi=fill(NaN, length(xv)),
        converged=false,
        packing_fraction=NaN,
        phase=ph
    )

    return result
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)

    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive and finite"))

    mv = _vector(m, "m")
    params = _parameters(m, sigma_A, epsilon_K,
                         fill(1.0, length(mv)), kij)
    xv = _composition(x, length(params.m))
    mix = _mixture(T, xv, params)
    eta = rho * NA / 1.0e30 * mix.z3t

    if !(eta > 0.0 && eta < ETA_MAX)
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end

    st = _state_eta(T, eta, xv, params)
    return (
        P_Pa=st.P,
        Z=st.Z,
        Ares_J_mol=R * T * st.A,
        converged=true
    )
end

function _logsumexp(values)
    mx = maximum(values)
    return mx + log(sum(exp(v - mx) for v in values))
end

function _bubble_at(T, P, xl, params)
    liquid = _state_result(T, P, xl, params, "liquid")
    liquid === nothing && return nothing

    y = copy(xl)
    for _ in 1:60
        vapor = _state_result(T, P, y, params, "vapor")
        vapor === nothing && return nothing

        logk = liquid.lnphi .- vapor.lnphi
        weights = [log(xl[i]) + logk[i] for i in eachindex(xl)]
        yn = exp.([v - _logsumexp(weights) for v in weights])

        if maximum(abs.(yn .- y)) < 1.0e-10
            y = yn
            break
        end
        y = 0.5 .* y .+ 0.5 .* yn
    end

    vapor = _state_result(T, P, y, params, "vapor")
    vapor === nothing && return nothing

    logk = liquid.lnphi .- vapor.lnphi
    residual = _logsumexp([
        log(xl[i]) + logk[i] for i in eachindex(xl)
    ])

    return (residual=residual, y=y, liquid=liquid, vapor=vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("T_K must be positive and finite"))

    params = _parameters(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    length(params.m) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    xl = _composition(x_liquid, 2; strict_positive=true)

    pressures = 10.0 .^ range(-2.0, 10.0, length=140)
    previous = nothing

    for P in pressures
        q = _bubble_at(T, P, xl, params)
        q === nothing && continue

        if abs(q.residual) < 1.0e-9
            return (
                P_Pa=P,
                y_vapor=q.y,
                rho_liquid_mol_m3=q.liquid.rho_mol_m3,
                rho_vapor_mol_m3=q.vapor.rho_mol_m3,
                converged=true
            )
        end

        if previous !== nothing &&
           previous.residual * q.residual < 0.0
            lo = previous.P
            hi = P
            flo = previous.residual
            best = q

            for _ in 1:90
                mid = sqrt(lo * hi)
                qm = _bubble_at(T, mid, xl, params)
                qm === nothing && continue

                best = qm
                if abs(qm.residual) < 1.0e-9
                    lo = mid
                    hi = mid
                    break
                elseif flo * qm.residual <= 0.0
                    hi = mid
                else
                    lo = mid
                    flo = qm.residual
                end
            end

            Pfinal = sqrt(lo * hi)
            qf = _bubble_at(T, Pfinal, xl, params)
            qf === nothing && (qf = best)

            return (
                P_Pa=Pfinal,
                y_vapor=qf.y,
                rho_liquid_mol_m3=qf.liquid.rho_mol_m3,
                rho_vapor_mol_m3=qf.vapor.rho_mol_m3,
                converged=abs(qf.residual) < 1.0e-6
            )
        end

        previous = (P=P, residual=q.residual)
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