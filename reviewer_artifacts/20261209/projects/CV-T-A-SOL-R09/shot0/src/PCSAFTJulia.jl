module PCSAFTJulia

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.739

# Gross and Sadowski (2001), Table 1. Rows are the 0, 1, and 2
# chain-length contributions; columns correspond to powers 0:6.
const A_COEFF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131   -4.1302112531   13.776631870   -8.6728470368
]

const B_COEFF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077   -29.666905585
]

_floatvec(v) = Float64.(collect(v))

function _validate_common(T, x0, m0, sigma0, epsilon0, kij0)
    T = Float64(T)
    isfinite(T) && T > 0.0 ||
        throw(DomainError(T, "temperature must be finite and positive"))

    x = _floatvec(x0)
    m = _floatvec(m0)
    sigma = _floatvec(sigma0)
    epsilon = _floatvec(epsilon0)
    n = length(x)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(m) == n || throw(DimensionMismatch("m and x have different lengths"))
    length(sigma) == n ||
        throw(DimensionMismatch("sigma_A and x have different lengths"))
    length(epsilon) == n ||
        throw(DimensionMismatch("epsilon_K and x have different lengths"))

    all(isfinite, x) || throw(ArgumentError("composition contains a nonfinite value"))
    all(v -> v >= 0.0, x) ||
        throw(DomainError(x, "mole fractions must be nonnegative"))
    sx = sum(x)
    isfinite(sx) && sx > 0.0 ||
        throw(DomainError(x, "composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(DomainError(sx, "mole fractions must sum to one"))
    x ./= sx

    all(v -> isfinite(v) && v > 0.0, m) ||
        throw(DomainError(m, "segment numbers must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, sigma) ||
        throw(DomainError(sigma, "segment diameters must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, epsilon) ||
        throw(DomainError(epsilon, "segment energies must be finite and positive"))

    K = Float64.(kij0)
    size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij contains a nonfinite value"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(K[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    all(v -> v < 1.0, K) ||
        throw(DomainError(K, "every kij must be less than one"))

    return T, x, m, sigma, epsilon, K
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

"""
Internal non-associating PC-SAFT evaluation at fixed molar density.
Density is in mol/m^3, sigma in angstrom, and epsilon/k in kelvin.
"""
function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 || throw(DomainError(rho_mol, "molar density must be positive"))

    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    rhoN = rho_mol * N_A / ANGSTROM3_PER_M3

    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    mbar = 0.0
    @inbounds for i in 1:ncomp
        xm = x[i] * m[i]
        mbar += xm
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end

    z0 = (pi / 6.0) * rhoN * s0
    z1 = (pi / 6.0) * rhoN * s1
    z2 = (pi / 6.0) * rhoN * s2
    eta = (pi / 6.0) * rhoN * s3

    0.0 < eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction is outside the supported fluid range"))

    om = 1.0 - eta
    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          z2^3 * (3.0 - eta) / (z0 * om^3)

    gii = Vector{Float64}(undef, ncomp)
    rhodg = Vector{Float64}(undef, ncomp)
    @inbounds for i in 1:ncomp
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = eta / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 +
                          6.0 * z2^2 * eta / om^4)
    end

    zhc = mbar * zhs
    @inbounds for i in 1:ncomp
        zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    c1 = 1.0 / c1den

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    @inbounds for q in 1:7
        ai[q] = A_COEFF[1, q] + f1 * A_COEFF[2, q] + f2 * A_COEFF[3, q]
        bi[q] = B_COEFF[1, q] + f1 * B_COEFF[2, q] + f2 * B_COEFF[3, q]
    end

    I1 = 0.0
    I2 = 0.0
    d_etaI1 = 0.0
    d_etaI2 = 0.0
    @inbounds for q in 0:6
        ep = eta^q
        I1 += ai[q + 1] * ep
        I2 += bi[q + 1] * ep
        d_etaI1 += ai[q + 1] * (q + 1.0) * ep
        d_etaI2 += bi[q + 1] * (q + 1.0) * ep
    end

    moment1 = 0.0
    moment2 = 0.0
    @inbounds for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_e = epsilonij / T
        moment1 += weight * reduced_e
        moment2 += weight * reduced_e^2
    end

    zdisp = -2.0 * pi * rhoN * d_etaI1 * moment1 -
            pi * rhoN * mbar *
            (c1 * d_etaI2 + c2 * eta * I2) * moment2
    Z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    chain_sum = 0.0
    @inbounds for i in 1:ncomp
        chain_sum += x[i] * (m[i] - 1.0) * log(gii[i])
    end
    ahc = mbar * ahs - chain_sum
    adisp = -2.0 * pi * rhoN * I1 * moment1 -
            pi * rhoN * mbar * c1 * I2 * moment2
    ares = ahc + adisp

    P = rho_mol * R * T * Z
    return (P=P, Z=Z, ares=ares, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    s3 = sum(x .* m .* d.^3)
    return 6.0 * eta * ANGSTROM3_PER_M3 / (pi * N_A * s3)
end

function _bisect_eta(f, lo, hi, flo, fhi)
    a = lo
    b = hi
    fa = flo
    fb = fhi
    for _ in 1:100
        c = 0.5 * (a + b)
        fc = f(c)
        if !isfinite(fc)
            b = c
            continue
        end
        if abs(fc) <= 1.0e-10 * max(abs(fa), abs(fb), 1.0)
            return c
        end
        if signbit(fc) == signbit(fa)
            a = c
            fa = fc
        else
            b = c
            fb = fc
        end
        abs(b - a) <= 2.0e-13 * max(c, 1.0e-8) && break
    end
    return 0.5 * (a + b)
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    function residual_eta(eta)
        try
            rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
            return _core(T, rho, x, m, sigma, epsilon, kij).P - P
        catch
            return NaN
        end
    end

    grid1 = exp.(range(log(1.0e-12), log(1.0e-3); length=180))
    grid2 = collect(range(1.001e-3, MAX_ETA; length=900))
    grid = vcat(grid1, grid2)

    eta_roots = Float64[]
    last_eta = grid[1]
    last_f = residual_eta(last_eta)

    for q in 2:length(grid)
        eta = grid[q]
        f = residual_eta(eta)
        if isfinite(last_f) && isfinite(f)
            if f == 0.0
                push!(eta_roots, eta)
            elseif signbit(last_f) != signbit(f)
                root = _bisect_eta(residual_eta, last_eta, eta, last_f, f)
                if isempty(eta_roots) ||
                   abs(root - eta_roots[end]) > 1.0e-8 * max(root, 1.0e-5)
                    push!(eta_roots, root)
                end
            end
        end
        last_eta = eta
        last_f = f
    end

    roots = Float64[]
    for eta in eta_roots
        δ = max(eta * 1.0e-5, 1.0e-10)
        em = max(eta - δ, 1.0e-12)
        ep = min(eta + δ, MAX_ETA)
        fm = residual_eta(em) + P
        fp = residual_eta(ep) + P
        slope = (fp - fm) / (ep - em)
        if isfinite(slope) && slope > 0.0
            push!(roots, _rho_from_eta(T, eta, x, m, sigma, epsilon))
        end
    end
    sort!(roots)
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable PC-SAFT density root was found"))

    if phase == "vapor"
        return roots[1]
    elseif phase == "liquid"
        return roots[end]
    end

    best_rho = roots[1]
    best_g = Inf
    for rho in roots
        c = _core(T, rho, x, m, sigma, epsilon, kij)
        # Terms independent of density and common to all roots are omitted.
        reduced_g = log(rho) + c.ares + c.Z
        if reduced_g < best_g
            best_g = reduced_g
            best_rho = rho
        end
    end
    return best_rho
end

function _total_residual(nvec, T, base_rho, m, sigma, epsilon, kij)
    nt = sum(nvec)
    nt > 0.0 || return NaN
    all(v -> v >= 0.0, nvec) || return NaN
    x = nvec ./ nt
    rho = base_rho * nt
    return nt * _core(T, rho, x, m, sigma, epsilon, kij).ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    result = Vector{Float64}(undef, ncomp)
    n0 = copy(x)
    F0 = _total_residual(n0, T, rho, m, sigma, epsilon, kij)

    @inbounds for k in 1:ncomp
        h = 1.0e-5
        if n0[k] > 2.1h
            nm2 = copy(n0); nm2[k] -= 2.0h
            nm1 = copy(n0); nm1[k] -= h
            np1 = copy(n0); np1[k] += h
            np2 = copy(n0); np2[k] += 2.0h
            μres = (
                _total_residual(nm2, T, rho, m, sigma, epsilon, kij) -
                8.0 * _total_residual(nm1, T, rho, m, sigma, epsilon, kij) +
                8.0 * _total_residual(np1, T, rho, m, sigma, epsilon, kij) -
                _total_residual(np2, T, rho, m, sigma, epsilon, kij)
            ) / (12.0h)
        else
            np1 = copy(n0); np1[k] += h
            np2 = copy(n0); np2[k] += 2.0h
            μres = (
                -3.0 * F0 +
                4.0 * _total_residual(np1, T, rho, m, sigma, epsilon, kij) -
                _total_residual(np2, T, rho, m, sigma, epsilon, kij)
            ) / (2.0h)
        end
        result[k] = μres - log(Z)
    end
    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1.0e-3 * T, 1.0e-4)
    T - 2.0h > 0.0 || (h = 0.2T)
    fmm = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm  = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp  = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fpp = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    return (fmm - 8.0fm + 8.0fp - fpp) / (12.0h)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
kelvin, mol/m^3, pascal, and joule/mol.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(DomainError(rho, "molar density must be finite and positive"))

    c = _core(T, rho, xv, mv, sv, ev, K)
    ok = isfinite(c.P) && isfinite(c.Z) && isfinite(c.ares) &&
         c.P > 0.0 && c.Z > 0.0
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=R * T * c.ares,
        converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous PC-SAFT state. `phase` is `"stable"`, `"vapor"`, or
`"liquid"`. The entropy returned is the residual Helmholtz entropy
`-(∂Ares/∂T)_V,n`, consistent with the supplied reference values.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, K =
        _validate_common(T_K, x, m, sigma_A, epsilon_K, kij)

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(DomainError(P, "pressure must be finite and positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    mw = _floatvec(molar_mass_g_mol)
    length(mw) == length(xv) ||
        throw(DimensionMismatch("molar_mass_g_mol and x have different lengths"))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(DomainError(mw, "molar masses must be finite and positive"))

    rho = _select_density(T, P, xv, mv, sv, ev, K, ph)
    c = _core(T, rho, xv, mv, sv, ev, K)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, K, c.Z)
    da_dT = _temperature_derivative(T, rho, xv, mv, sv, ev, K)

    Ares = R * T * c.ares
    Hres = R * T * (-T * da_dT + c.Z - 1.0)
    Sres = -R * (c.ares + T * da_dT)
    rho_mass = rho * sum(xv .* mw) / 1000.0

    ok = isfinite(rho) && isfinite(c.Z) && c.Z > 0.0 &&
         all(isfinite, lnphi) &&
         abs(c.P - P) <= 2.0e-8 * max(P, 1.0)

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho_mass,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=ok
    )
end

function _phase_point(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    c = _core(T, rho, x, m, sigma, epsilon, kij)
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij, c.Z)
    return rho, c, lp
end

function _pure_saturation(T, m, sigma, epsilon)
    x = [1.0]
    mv = [m]
    sv = [sigma]
    ev = [epsilon]
    K = zeros(1, 1)

    function difference(P)
        roots = _density_roots(T, P, x, mv, sv, ev, K)
        length(roots) >= 2 || return nothing
        rv = roots[1]
        rl = roots[end]
        cv = _core(T, rv, x, mv, sv, ev, K)
        cl = _core(T, rl, x, mv, sv, ev, K)
        lnv = cv.ares + cv.Z - 1.0 - log(cv.Z)
        lnl = cl.ares + cl.Z - 1.0 - log(cl.Z)
        return lnl - lnv
    end

    pressures = exp.(range(log(10.0), log(2.0e8); length=260))
    previous_P = NaN
    previous_f = NaN

    for P in pressures
        f = difference(P)
        f === nothing && continue
        if isfinite(previous_f) && signbit(f) != signbit(previous_f)
            lo = previous_P
            hi = P
            flo = previous_f
            for _ in 1:80
                mid = sqrt(lo * hi)
                fm = difference(mid)
                fm === nothing && break
                if abs(fm) < 1.0e-10
                    return mid
                elseif signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
            end
            return sqrt(lo * hi)
        end
        previous_P = P
        previous_f = f
    end
    return NaN
end

_logistic(v) = v >= 0.0 ? 1.0 / (1.0 + exp(-v)) : exp(v) / (1.0 + exp(v))

function _bubble_residual(T, u, v, x, m, sigma, epsilon, kij)
    P = exp(u)
    y1 = clamp(_logistic(v), 1.0e-10, 1.0 - 1.0e-10)
    y = [y1, 1.0 - y1]

    rhol, _, lnphil = _phase_point(T, P, x, m, sigma, epsilon, kij, "liquid")
    rhov, _, lnphiv = _phase_point(T, P, y, m, sigma, epsilon, kij, "vapor")

    r = [
        log(x[1]) + lnphil[1] - log(y[1]) - lnphiv[1],
        log(x[2]) + lnphil[2] - log(y[2]) - lnphiv[2]
    ]
    return r, rhol, rhov, y
end

function _bubble_try(T, x, m, sigma, epsilon, kij, P0, y10)
    u = log(clamp(P0, 10.0, 2.0e8))
    y10 = clamp(y10, 1.0e-7, 1.0 - 1.0e-7)
    v = log(y10 / (1.0 - y10))

    for _ in 1:45
        local base
        try
            base = _bubble_residual(T, u, v, x, m, sigma, epsilon, kij)
        catch
            return nothing
        end
        r, rhol, rhov, y = base
        nr = maximum(abs.(r))

        if nr < 2.0e-9 && rhol > 1.01rhov
            return (
                P_Pa=exp(u),
                y_vapor=y,
                rho_liquid_mol_m3=rhol,
                rho_vapor_mol_m3=rhov,
                converged=true
            )
        end

        hu = 1.0e-4
        hv = 1.0e-4
        local rup, rum, rvp, rvm
        try
            rup = _bubble_residual(T, u + hu, v, x, m, sigma, epsilon, kij)[1]
            rum = _bubble_residual(T, u - hu, v, x, m, sigma, epsilon, kij)[1]
            rvp = _bubble_residual(T, u, v + hv, x, m, sigma, epsilon, kij)[1]
            rvm = _bubble_residual(T, u, v - hv, x, m, sigma, epsilon, kij)[1]
        catch
            return nothing
        end

        j11 = (rup[1] - rum[1]) / (2.0hu)
        j21 = (rup[2] - rum[2]) / (2.0hu)
        j12 = (rvp[1] - rvm[1]) / (2.0hv)
        j22 = (rvp[2] - rvm[2]) / (2.0hv)
        det = j11 * j22 - j12 * j21
        isfinite(det) && abs(det) > 1.0e-12 || return nothing

        du = (-r[1] * j22 + j12 * r[2]) / det
        dv = (r[1] * j21 - j11 * r[2]) / det
        du = clamp(du, -1.5, 1.5)
        dv = clamp(dv, -2.0, 2.0)

        accepted = false
        λ = 1.0
        while λ >= 1.0 / 64.0
            un = clamp(u + λ * du, log(10.0), log(2.0e8))
            vn = clamp(v + λ * dv, -22.0, 22.0)
            try
                rn = _bubble_residual(T, un, vn, x, m, sigma, epsilon, kij)[1]
                if maximum(abs.(rn)) < nr
                    u = un
                    v = vn
                    accepted = true
                    break
                end
            catch
            end
            λ *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point from equality of component
fugacities. The returned vapor composition is normalized.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, K =
        _validate_common(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(DomainError(x, "binary bubble compositions must be strictly positive"))

    mw = _floatvec(molar_mass_g_mol)
    length(mw) == 2 ||
        throw(DimensionMismatch("molar_mass_g_mol must contain two values"))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(DomainError(mw, "molar masses must be finite and positive"))

    ps1 = _pure_saturation(T, mv[1], sv[1], ev[1])
    ps2 = _pure_saturation(T, mv[2], sv[2], ev[2])

    guesses = Tuple{Float64,Float64}[]
    if isfinite(ps1) && isfinite(ps2)
        pideal = x[1] * ps1 + x[2] * ps2
        yideal = x[1] * ps1 / pideal
        for factor in (1.0, 0.65, 1.5)
            push!(guesses, (pideal * factor, yideal))
        end
    end

    for P0 in (1.0e4, 1.0e5, 5.0e5, 2.0e6, 8.0e6, 2.0e7)
        push!(guesses, (P0, clamp(0.5 * x[1] + 0.45, 0.05, 0.98)))
    end

    for (P0, y0) in guesses
        answer = _bubble_try(T, x, mv, sv, ev, K, P0, y0)
        answer === nothing || return answer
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