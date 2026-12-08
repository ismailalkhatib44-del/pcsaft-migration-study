module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404
const ETA_SCAN_MAX = ETA_MAX * (1.0 - 1.0e-8)

const ACOEFF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131   -4.1302112531   13.776631870   -8.6728470368
]

const BCOEFF = [
      0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841   -355.60235612;
     -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165   -165.20769346;
      0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077   -29.666905585
]

@inline function _sigmoid(q::Float64)
    q >= 0.0 ? 1.0 / (1.0 + exp(-q)) : exp(q) / (1.0 + exp(q))
end

function _float_vector(v, name::String)
    a = Float64.(collect(v))
    ndims(a) == 1 || throw(ArgumentError("$name must be a vector"))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _validate_common(T, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))

    xv = _float_vector(x, "x")
    mv = _float_vector(m, "m")
    sv = _float_vector(sigma_A, "sigma_A")
    ev = _float_vector(epsilon_K, "epsilon_K")
    n = length(xv)

    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    length(mv) == n || throw(DimensionMismatch("m and x have different lengths"))
    length(sv) == n ||
        throw(DimensionMismatch("sigma_A and x have different lengths"))
    length(ev) == n ||
        throw(DimensionMismatch("epsilon_K and x have different lengths"))

    all(xv .>= 0.0) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    isapprox(sum(xv), 1.0; atol=1e-10, rtol=1e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    all(mv .> 0.0) ||
        throw(ArgumentError("all segment numbers must be positive"))
    all(sv .> 0.0) ||
        throw(ArgumentError("all segment diameters must be positive"))
    all(ev .> 0.0) ||
        throw(ArgumentError("all epsilon/k values must be positive"))

    km = Float64.(collect(kij))
    ndims(km) == 2 || throw(ArgumentError("kij must be a matrix"))
    size(km) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, km) ||
        throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(km .- transpose(km))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(km))) <= 1e-12 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    xv ./= sum(xv)
    return T, xv, mv, sv, ev, km
end

function _validate_molar_mass(molar_mass_g_mol, n)
    mm = _float_vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(mm) == n ||
        throw(DimensionMismatch("molar_mass_g_mol and x have different lengths"))
    all(mm .> 0.0) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

@inline function _diameters(T, sigma, epsilon_K)
    sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_K ./ T))
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
    d = _diameters(T, sigma, epsilon_K)
    sum3 = sum(x .* m .* d.^3)
    number_density_A3 = 6.0 * eta / (pi * sum3)
    return number_density_A3 * 1.0e30 / N_A
end

function _core(T, rho_mol, x, m, sigma, epsilon_K, kij)
    rho_mol > 0.0 || throw(ArgumentError("molar density must be positive"))

    rho = rho_mol * N_A * 1.0e-30
    d = _diameters(T, sigma, epsilon_K)
    mbar = sum(x .* m)

    sums = ntuple(k -> sum(x .* m .* d.^(k - 1)), 4)
    z0 = pi / 6.0 * rho * sums[1]
    z1 = pi / 6.0 * rho * sums[2]
    z2 = pi / 6.0 * rho * sums[3]
    z3 = pi / 6.0 * rho * sums[4]
    eta = z3

    0.0 < eta < ETA_MAX ||
        throw(DomainError(
            eta,
            "packing fraction lies outside the PC-SAFT fluid domain"
        ))

    om = 1.0 - eta

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    ncomp = length(x)
    gii = zeros(Float64, ncomp)
    rhodg = zeros(Float64, ncomp)

    for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om +
                 q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3

        rhodg[i] = eta / om^2 +
                   q * (
                       3.0 * z2 / om^2 +
                       6.0 * z2 * eta / om^3
                   ) +
                   q^2 * (
                       4.0 * z2^2 / om^3 +
                       6.0 * z2^2 * eta / om^4
                   )
    end

    Zhc = mbar * Zhs
    for i in 1:ncomp
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    cden = 1.0 +
           mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (
               20.0 * eta -
               27.0 * eta^2 +
               12.0 * eta^3 -
               2.0 * eta^4
           ) / (om^2 * (2.0 - eta)^2)

    C1 = 1.0 / cden

    C2 = -C1^2 * (
        mbar *
        (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (
            2.0 * eta^3 +
            12.0 * eta^2 -
            48.0 * eta +
            40.0
        ) / (om^3 * (2.0 - eta)^3)
    )

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar

    for j in 1:7
        ai[j] = ACOEFF[1, j] +
                f1 * ACOEFF[2, j] +
                f2 * ACOEFF[3, j]
        bi[j] = BCOEFF[1, j] +
                f1 * BCOEFF[2, j] +
                f2 * BCOEFF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    epow = 1.0

    for j in 1:7
        I1 += ai[j] * epow
        I2 += bi[j] * epow
        d_eta_I1 += j * ai[j] * epow
        d_eta_I2 += j * bi[j] * epow
        epow *= eta
    end

    moment1 = 0.0
    moment2 = 0.0

    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij =
            sqrt(epsilon_K[i] * epsilon_K[j]) * (1.0 - kij[i, j])
        pref = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        moment1 += pref * epsilonij / T
        moment2 += pref * (epsilonij / T)^2
    end

    Zdisp =
        -2.0 * pi * rho * d_eta_I1 * moment1 -
        pi * rho * mbar *
        (C1 * d_eta_I2 + C2 * eta * I2) * moment2

    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp =
        -2.0 * pi * rho * I1 * moment1 -
        pi * rho * mbar * C1 * I2 * moment2

    ares = ahc + adisp
    P = Z * R * T * rho_mol

    all(isfinite, (P, Z, ares, eta)) ||
        throw(ErrorException("non-finite PC-SAFT result"))

    return (P=P, Z=Z, ares=ares, eta=eta)
end

function _extensive_ares(T, nvec, volume, m, sigma, epsilon_K, kij)
    nt = sum(nvec)
    nt > 0.0 ||
        throw(DomainError(nt, "nonpositive trial mole number"))
    all(nvec .>= 0.0) ||
        throw(DomainError(nvec, "negative trial mole number"))

    xt = nvec ./ nt
    rho = nt / volume
    return nt * _core(T, rho, xt, m, sigma, epsilon_K, kij).ares
end

function _lnphi(T, rho, x, m, sigma, epsilon_K, kij, Z)
    ncomp = length(x)
    volume = 1.0 / rho
    nbase = copy(x)
    f0 = _extensive_ares(T, nbase, volume, m, sigma, epsilon_K, kij)
    mu = zeros(Float64, ncomp)

    for k in 1:ncomp
        h = 1.0e-6
        if nbase[k] > 2.0h
            np = copy(nbase)
            nm = copy(nbase)
            np[k] += h
            nm[k] -= h
            fp = _extensive_ares(
                T, np, volume, m, sigma, epsilon_K, kij
            )
            fm = _extensive_ares(
                T, nm, volume, m, sigma, epsilon_K, kij
            )
            mu[k] = (fp - fm) / (2.0h)
        else
            np = copy(nbase)
            np[k] += h
            fp = _extensive_ares(
                T, np, volume, m, sigma, epsilon_K, kij
            )
            mu[k] = (fp - f0) / h
        end
    end

    return mu .- log(Z)
end

function _temperature_derivative(
    T, rho, x, m, sigma, epsilon_K, kij
)
    h = max(1.0e-3, 1.0e-4 * T)
    h = min(h, 0.25 * T)

    ap = _core(
        T + h, rho, x, m, sigma, epsilon_K, kij
    ).ares
    am = _core(
        T - h, rho, x, m, sigma, epsilon_K, kij
    ).ares

    return (ap - am) / (2.0h)
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon_K, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
    return _core(T, rho, x, m, sigma, epsilon_K, kij).P
end

function _density_roots(T, target_P, x, m, sigma, epsilon_K, kij)
    loggrid = exp.(
        range(
            log(1.0e-12),
            log(ETA_SCAN_MAX);
            length=260
        )
    )
    lingrid = collect(
        range(1.0e-4, ETA_SCAN_MAX; length=300)
    )
    grid = sort!(unique!(vcat(loggrid, lingrid)))
    roots = Float64[]

    old_eta = grid[1]
    old_f =
        _pressure_at_eta(
            T, old_eta, x, m, sigma, epsilon_K, kij
        ) - target_P

    for eta in grid[2:end]
        f =
            _pressure_at_eta(
                T, eta, x, m, sigma, epsilon_K, kij
            ) - target_P

        if isfinite(old_f) &&
           isfinite(f) &&
           signbit(old_f) != signbit(f)

            lo, hi = old_eta, eta
            flo = old_f

            for _ in 1:100
                mid = 0.5 * (lo + hi)
                fm =
                    _pressure_at_eta(
                        T, mid, x, m, sigma, epsilon_K, kij
                    ) - target_P

                if abs(fm) <= max(1.0e-8 * target_P, 1.0e-5) ||
                   (hi - lo) <=
                   2.0e-13 * max(mid, 1.0e-8)
                    lo = mid
                    hi = mid
                    break
                elseif signbit(flo) != signbit(fm)
                    hi = mid
                else
                    lo = mid
                    flo = fm
                end
            end

            root = 0.5 * (lo + hi)
            if isempty(roots) ||
               abs(root - roots[end]) >
               1.0e-7 * max(root, 1.0e-6)
                push!(roots, root)
            end
        end

        old_eta = eta
        old_f = f
    end

    return roots
end

function _select_density(
    T, P, x, m, sigma, epsilon_K, kij, phase
)
    roots = _density_roots(
        T, P, x, m, sigma, epsilon_K, kij
    )
    isempty(roots) && return nothing

    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        best_g = Inf
        eta = roots[1]

        for trial in roots
            rho = _rho_from_eta(
                T, trial, x, m, sigma, epsilon_K
            )
            c = _core(
                T, rho, x, m, sigma, epsilon_K, kij
            )

            if c.Z > 0.0
                gres = c.ares + c.Z - 1.0 - log(c.Z)
                if gres < best_g
                    best_g = gres
                    eta = trial
                end
            end
        end

        isfinite(best_g) || return nothing
    end

    return _rho_from_eta(T, eta, x, m, sigma, epsilon_K)
end

function evaluate_pressure(
    T_K,
    rho_mol_m3,
    x,
    m,
    sigma_A,
    epsilon_K,
    kij
)
    T, xv, mv, sv, ev, km = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError(
            "rho_mol_m3 must be finite and positive"
        ))

    c = _core(T, rho, xv, mv, sv, ev, km)

    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=all(isfinite, (c.P, c.Z, c.ares))
    )
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        rho_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase
)
    T, xv, mv, sv, ev, km = _validate_common(
        T_K, x, m, sigma_A, epsilon_K, kij
    )
    mm = _validate_molar_mass(
        molar_mass_g_mol, length(xv)
    )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and positive"))

    phase_s = lowercase(String(phase))
    phase_s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError(
            "phase must be stable, vapor, or liquid"
        ))

    local rho
    try
        rho = _select_density(
            T, P, xv, mv, sv, ev, km, phase_s
        )
    catch
        return _failed_state(length(xv))
    end

    rho === nothing && return _failed_state(length(xv))

    local c, dadt, lnphi
    try
        c = _core(T, rho, xv, mv, sv, ev, km)
        c.Z > 0.0 || return _failed_state(length(xv))
        dadt = _temperature_derivative(
            T, rho, xv, mv, sv, ev, km
        )
        lnphi = _lnphi(
            T, rho, xv, mv, sv, ev, km, c.Z
        )
    catch
        return _failed_state(length(xv))
    end

    hres = R * T * (-T * dadt + c.Z - 1.0)

    # Gross and Sadowski's residual entropy in the supplied public
    # convention is the fixed-density residual entropy:
    # s^res/R = -T*(d a^res/dT)_rho,x - a^res.
    sres = R * (-T * dadt - c.ares)

    residual = abs(c.P / P - 1.0)

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * sum(xv .* mm) / 1000.0,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        Hres_J_mol=hres,
        Sres_J_mol_K=sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=
            residual < 2.0e-7 &&
            all(isfinite, (
                rho,
                c.Z,
                c.ares,
                hres,
                sres
            )) &&
            all(isfinite, lnphi)
    )
end

function _state_at_eta(
    T, eta, x, m, sigma, epsilon_K, kij
)
    if !(1.0e-12 < eta < ETA_SCAN_MAX)
        return nothing
    end

    rho = _rho_from_eta(
        T, eta, x, m, sigma, epsilon_K
    )

    local c
    try
        c = _core(
            T, rho, x, m, sigma, epsilon_K, kij
        )
    catch
        return nothing
    end

    if !(isfinite(c.P) &&
         c.P > 0.0 &&
         isfinite(c.Z) &&
         c.Z > 0.0)
        return nothing
    end

    local lp
    try
        lp = _lnphi(
            T, rho, x, m, sigma, epsilon_K, kij, c.Z
        )
    catch
        return nothing
    end

    all(isfinite, lp) || return nothing
    return (P=c.P, rho=rho, Z=c.Z, lnphi=lp)
end

function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij
)
    T, x, mv, sv, ev, km = _validate_common(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij
    )

    length(x) == 2 ||
        throw(ArgumentError(
            "bubble_point requires a binary system"
        ))
    all(x .> 0.0) ||
        throw(ArgumentError(
            "both liquid mole fractions must be strictly positive"
        ))
    _validate_molar_mass(molar_mass_g_mol, 2)

    function residual(q)
        etaL = ETA_SCAN_MAX * _sigmoid(q[1])
        etaV = ETA_SCAN_MAX * _sigmoid(q[2])
        y1 = _sigmoid(q[3])
        y = [y1, 1.0 - y1]

        stL = _state_at_eta(
            T, etaL, x, mv, sv, ev, km
        )
        stL === nothing && return nothing

        stV = _state_at_eta(
            T, etaV, y, mv, sv, ev, km
        )
        stV === nothing && return nothing

        r = [
            log(stL.P / stV.P),
            log(x[1]) + stL.lnphi[1] -
                log(y[1]) - stV.lnphi[1],
            log(x[2]) + stL.lnphi[2] -
                log(y[2]) - stV.lnphi[2]
        ]

        all(isfinite, r) || return nothing
        return r, stL, stV, sqrt(stL.P * stV.P), y
    end

    liquid_guesses = (0.20, 0.30, 0.45, 0.60)
    vapor_guesses = (
        3.0e-5,
        3.0e-4,
        3.0e-3,
        2.0e-2,
        8.0e-2
    )
    y_guesses = (0.02, 0.10, 0.25, 0.50, 0.75, 0.90, 0.98)

    best = nothing
    best_score = Inf

    for etaL0 in liquid_guesses,
        etaV0 in vapor_guesses,
        y0 in y_guesses

        q = [
            log(etaL0 / (ETA_SCAN_MAX - etaL0)),
            log(etaV0 / (ETA_SCAN_MAX - etaV0)),
            log(y0 / (1.0 - y0))
        ]

        for _ in 1:45
            ev0 = residual(q)
            ev0 === nothing && break

            r, stL, stV, Pb, y = ev0
            score = maximum(abs.(r))

            if stL.rho > 1.05 * stV.rho &&
               etaL0 > etaV0 &&
               score < best_score
                best_score = score
                best = (stL=stL, stV=stV, P=Pb, y=y)
            end

            score < 1.0e-10 && break

            J = zeros(Float64, 3, 3)
            deltaq = 2.0e-5
            good_jacobian = true

            for j in 1:3
                qp = copy(q)
                qm = copy(q)
                qp[j] += deltaq
                qm[j] -= deltaq

                evp = residual(qp)
                evm = residual(qm)

                if evp === nothing || evm === nothing
                    good_jacobian = false
                    break
                end

                J[:, j] .=
                    (evp[1] .- evm[1]) ./ (2.0 * deltaq)
            end

            good_jacobian || break

            local step
            try
                step = -(J \ r)
            catch
                break
            end

            all(isfinite, step) || break
            ns = norm(step)
            ns > 3.0 && (step .*= 3.0 / ns)

            accepted = false
            lambda = 1.0

            while lambda >= 1.0 / 256.0
                qt = q .+ lambda .* step
                qt[1] = clamp(qt[1], -12.0, 6.0)
                qt[2] = clamp(qt[2], -22.0, 3.0)
                qt[3] = clamp(qt[3], -22.0, 22.0)

                evt = residual(qt)
                if evt !== nothing &&
                   maximum(abs.(evt[1])) < score
                    q = qt
                    accepted = true
                    break
                end

                lambda *= 0.5
            end

            accepted || break
        end
    end

    if best === nothing || best_score > 2.0e-6
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    y = best.y ./ sum(best.y)

    return (
        P_Pa=best.P,
        y_vapor=y,
        rho_liquid_mol_m3=best.stL.rho,
        rho_vapor_mol_m3=best.stV.rho,
        converged=
            isfinite(best.P) &&
            best.P > 0.0 &&
            all(isfinite, y) &&
            best.stL.rho > best.stV.rho
    )
end

end