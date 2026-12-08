module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_ETA = 0.7404

# Gross and Sadowski (2001), Table 1. Rows correspond to i = 0:6.
const A_COEFF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const B_COEFF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

function _parameters(T, x, m, sigma, epsilon, kij; molar_mass=nothing)
    T > 0 || throw(ArgumentError("temperature must be positive"))
    isfinite(T) || throw(ArgumentError("temperature must be finite"))

    n = length(x)
    n in (1, 2) || throw(ArgumentError("only one- and two-component systems are supported"))
    length(m) == n || throw(DimensionMismatch("m must match the composition length"))
    length(sigma) == n || throw(DimensionMismatch("sigma_A must match the composition length"))
    length(epsilon) == n || throw(DimensionMismatch("epsilon_K must match the composition length"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))

    xv = Float64.(x)
    mv = Float64.(m)
    sv = Float64.(sigma)
    ev = Float64.(epsilon)
    kv = Matrix{Float64}(kij)

    all(z -> isfinite(z) && z >= 0, xv) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xv)
    sx > 0 || throw(ArgumentError("composition must have a positive sum"))
    xv ./= sx

    all(z -> isfinite(z) && z > 0, mv) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(z -> isfinite(z) && z > 0, sv) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(z -> isfinite(z) && z > 0, ev) ||
        throw(ArgumentError("all epsilon_K values must be finite and positive"))
    all(isfinite, kv) || throw(ArgumentError("kij entries must be finite"))

    for i in 1:n
        abs(kv[i, i]) <= 1e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    if molar_mass !== nothing
        length(molar_mass) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must match the composition length"))
        all(z -> isfinite(z) && z > 0, molar_mass) ||
            throw(ArgumentError("all molar masses must be finite and positive"))
    end

    return xv, mv, sv, ev, kv
end

function _diameters(T, sigma, epsilon)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
end

function _zeta(rho_mol, x, m, d)
    rho_number = rho_mol * N_A / ANGSTROM3_PER_M3
    factor = pi * rho_number / 6.0
    z = zeros(Float64, 4)
    for p in 0:3
        s = 0.0
        for i in eachindex(x)
            s += x[i] * m[i] * d[i]^p
        end
        z[p + 1] = factor * s
    end
    return z, rho_number
end

function _g_hs(i, j, z, d)
    eta = z[4]
    om = 1.0 - eta
    q = d[i] * d[j] / (d[i] + d[j])
    return 1.0 / om + q * 3.0 * z[3] / om^2 +
           q^2 * 2.0 * z[3]^2 / om^3
end

function _rho_dg_hs(i, j, z, d)
    eta = z[4]
    om = 1.0 - eta
    q = d[i] * d[j] / (d[i] + d[j])
    return eta / om^2 +
           q * (3.0 * z[3] / om^2 + 6.0 * z[3] * eta / om^3) +
           q^2 * (4.0 * z[3]^2 / om^3 + 6.0 * z[3]^2 * eta / om^4)
end

function _chain_coefficients(mbar)
    a = zeros(Float64, 7)
    b = zeros(Float64, 7)
    f1 = (mbar - 1.0) / mbar
    f2 = (mbar - 1.0) * (mbar - 2.0) / mbar^2
    for i in 1:7
        a[i] = A_COEFF[i, 1] + f1 * A_COEFF[i, 2] + f2 * A_COEFF[i, 3]
        b[i] = B_COEFF[i, 1] + f1 * B_COEFF[i, 2] + f2 * B_COEFF[i, 3]
    end
    return a, b
end

function _integrals(eta, mbar)
    a, b = _chain_coefficients(mbar)
    I1 = 0.0
    I2 = 0.0
    DetaI1 = 0.0
    DetaI2 = 0.0
    for j in 0:6
        ep = eta^j
        I1 += a[j + 1] * ep
        I2 += b[j + 1] * ep
        DetaI1 += (j + 1.0) * a[j + 1] * ep
        DetaI2 += (j + 1.0) * b[j + 1] * ep
    end
    return I1, I2, DetaI1, DetaI2
end

function _dispersion_moments(T, x, m, sigma, epsilon, kij)
    q1 = 0.0
    q2 = 0.0
    n = length(x)
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij_T = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        q1 += weight * epsilonij_T
        q2 += weight * epsilonij_T^2
    end
    return q1, q2
end

function _c1_c2(eta, mbar)
    om = 1.0 - eta
    q = (1.0 - eta) * (2.0 - eta)
    t1 = mbar * (8.0 * eta - 2.0 * eta^2) / om^4
    t2 = (1.0 - mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / q^2
    C1 = 1.0 / (1.0 + t1 + t2)

    u1 = mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5
    u2 = (1.0 - mbar) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / q^3
    C2 = -C1^2 * (u1 + u2)
    return C1, C2
end

function _core(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0 || throw(ArgumentError("molar density must be positive"))
    isfinite(rho_mol) || throw(ArgumentError("molar density must be finite"))

    d = _diameters(T, sigma, epsilon)
    z, rho_number = _zeta(rho_mol, x, m, d)
    z0, z1, z2, eta = z
    eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction must be below $MAX_ETA"))
    eta > 0 || throw(DomainError(eta, "packing fraction must be positive"))

    om = 1.0 - eta
    mbar = sum(x .* m)

    ahs = (3.0 * z1 * z2 / om +
           z2^3 / (eta * om^2) +
           (z2^3 / eta^2 - z0) * log(om)) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(_g_hs(i, i, z, d))
    end

    I1, I2, DetaI1, DetaI2 = _integrals(eta, mbar)
    q1, q2 = _dispersion_moments(T, x, m, sigma, epsilon, kij)
    C1, C2 = _c1_c2(eta, mbar)
    adisp = -2.0 * pi * rho_number * I1 * q1 -
            pi * rho_number * mbar * C1 * I2 * q2
    ares = ahc + adisp

    zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    zhc = mbar * zhs
    for i in eachindex(x)
        gii = _g_hs(i, i, z, d)
        zhc -= x[i] * (m[i] - 1.0) * _rho_dg_hs(i, i, z, d) / gii
    end

    zdisp = -2.0 * pi * rho_number * DetaI1 * q1 -
            pi * rho_number * mbar *
            (C1 * DetaI2 + C2 * eta * I2) * q2
    Z = 1.0 + zhc + zdisp
    P = rho_mol * R * T * Z

    return (ares=ares, ahc=ahc, adisp=adisp, Z=Z, P=P,
            eta=eta, rho_number=rho_number)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    sumd = sum(x .* m .* d.^3)
    rho_number = 6.0 * eta / (pi * sumd)
    return rho_number * ANGSTROM3_PER_M3 / N_A
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    etas = collect(exp.(range(log(1e-12), log(0.02), length=220)))
    append!(etas, collect(range(0.0201, MAX_ETA, length=900)))

    roots = Float64[]
    eta_prev = etas[1]
    rho_prev = _rho_from_eta(T, eta_prev, x, m, sigma, epsilon)
    f_prev = _core(T, rho_prev, x, m, sigma, epsilon, kij).P - P

    for k in 2:length(etas)
        eta_now = etas[k]
        rho_now = _rho_from_eta(T, eta_now, x, m, sigma, epsilon)
        f_now = _core(T, rho_now, x, m, sigma, epsilon, kij).P - P

        if isfinite(f_prev) && isfinite(f_now) &&
           (f_prev == 0.0 || f_now == 0.0 || signbit(f_prev) != signbit(f_now))
            lo = eta_prev
            hi = eta_now
            flo = f_prev

            if f_prev == 0.0
                root_eta = eta_prev
            elseif f_now == 0.0
                root_eta = eta_now
            else
                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    rho_mid = _rho_from_eta(T, mid, x, m, sigma, epsilon)
                    fm = _core(T, rho_mid, x, m, sigma, epsilon, kij).P - P
                    if abs(fm) <= max(1e-8, 1e-12 * P) ||
                       hi - lo <= 2e-14 * max(1.0, mid)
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
                root_eta = 0.5 * (lo + hi)
            end

            root_rho = _rho_from_eta(T, root_eta, x, m, sigma, epsilon)
            if isempty(roots) || abs(root_rho - roots[end]) >
                                1e-7 * max(root_rho, roots[end])
                push!(roots, root_rho)
            end
        end

        eta_prev = eta_now
        f_prev = f_now
    end

    sort!(roots)
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    phase_name = lowercase(String(phase))
    if phase_name == "vapor"
        return first(roots), true
    elseif phase_name == "liquid"
        return last(roots), true
    elseif phase_name == "stable"
        if length(roots) == 1
            return roots[1], true
        end
        gres = Float64[]
        for rho in roots
            c = _core(T, rho, x, m, sigma, epsilon, kij)
            push!(gres, c.ares + c.Z - 1.0 - log(c.Z))
        end
        return roots[argmin(gres)], true
    else
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end
end

function _extensive_ares(T, amounts, volume, m, sigma, epsilon, kij)
    nt = sum(amounts)
    nt > 0 || throw(DomainError(nt, "total amount must remain positive"))
    any(z -> z < 0, amounts) &&
        throw(DomainError(amounts, "component amounts must remain nonnegative"))
    x = amounts ./ nt
    rho = nt / volume
    return nt * _core(T, rho, x, m, sigma, epsilon, kij).ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij)
    base = _core(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0 || throw(DomainError(base.Z, "fugacity requires positive Z"))

    ncomp = length(x)
    amounts = copy(x)
    volume = 1.0 / rho
    result = zeros(Float64, ncomp)

    for i in 1:ncomp
        ni = amounts[i]
        if ni > 1e-10
            h = min(1e-5, 0.2 * ni)
            nm2 = copy(amounts); nm2[i] -= 2.0h
            nm1 = copy(amounts); nm1[i] -= h
            np1 = copy(amounts); np1[i] += h
            np2 = copy(amounts); np2[i] += 2.0h
            derivative = (_extensive_ares(T, nm2, volume, m, sigma, epsilon, kij) -
                          8.0 * _extensive_ares(T, nm1, volume, m, sigma, epsilon, kij) +
                          8.0 * _extensive_ares(T, np1, volume, m, sigma, epsilon, kij) -
                          _extensive_ares(T, np2, volume, m, sigma, epsilon, kij)) /
                         (12.0 * h)
        else
            h = 1e-6
            f0 = _extensive_ares(T, amounts, volume, m, sigma, epsilon, kij)
            f = zeros(Float64, 4)
            for q in 1:4
                nq = copy(amounts)
                nq[i] += q * h
                f[q] = _extensive_ares(T, nq, volume, m, sigma, epsilon, kij)
            end
            derivative = (-25.0 * f0 + 48.0 * f[1] - 36.0 * f[2] +
                          16.0 * f[3] - 3.0 * f[4]) / (12.0 * h)
        end
        result[i] = derivative - log(base.Z)
    end

    return result
end

function _temperature_derivative(T, rho, x, m, sigma, epsilon, kij)
    h = max(1e-3, 1e-4 * T)
    h = min(h, 0.1 * T)
    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon, kij).ares
    fm1 = _core(T - h, rho, x, m, sigma, epsilon, kij).ares
    fp1 = _core(T + h, rho, x, m, sigma, epsilon, kij).ares
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon, kij).ares
    return (fm2 - 8.0 * fm1 + 8.0 * fp1 - fp2) / (12.0 * h)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. External units
are kelvin, mol/m^3, pascal, and joule/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xv, mv, sv, ev, kv =
        _parameters(Float64(T_K), x, m, sigma_A, epsilon_K, kij)
    c = _core(Float64(T_K), Float64(rho_mol_m3), xv, mv, sv, ev, kv)
    good = isfinite(c.P) && isfinite(c.Z) && isfinite(c.ares) && c.Z > 0
    return (P_Pa=c.P, Z=c.Z, Ares_J_mol=R * T_K * c.ares,
            converged=good)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Residual entropy uses the fixed-volume residual
convention, `Sres/R = -T*(d ares/dT)_rho - ares`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    P > 0 || throw(ArgumentError("pressure must be positive"))
    isfinite(P) || throw(ArgumentError("pressure must be finite"))

    xv, mv, sv, ev, kv =
        _parameters(T, x, m, sigma_A, epsilon_K, kij;
                    molar_mass=molar_mass_g_mol)

    rho, root_ok = _select_density(T, P, xv, mv, sv, ev, kv, phase)
    if !root_ok
        nanphi = fill(NaN, length(xv))
        return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
                Hres_J_mol=NaN, Sres_J_mol_K=NaN,
                phi=nanphi, lnphi=nanphi, converged=false)
    end

    c = _core(T, rho, xv, mv, sv, ev, kv)
    dadt = _temperature_derivative(T, rho, xv, mv, sv, ev, kv)
    Ares = R * T * c.ares
    Hres = R * T * (-T * dadt + c.Z - 1.0)
    Sres = R * (-T * dadt - c.ares)
    lnphi = _lnphi(T, rho, xv, mv, sv, ev, kv)
    phi = exp.(lnphi)
    pressure_error = abs(c.P - P) / P

    good = root_ok && all(isfinite, phi) && isfinite(Ares) &&
           isfinite(Hres) && isfinite(Sres) &&
           pressure_error <= 1e-8

    return (rho_mol_m3=rho, Z=c.Z, Ares_J_mol=Ares,
            Hres_J_mol=Hres, Sres_J_mol_K=Sres,
            phi=phi, lnphi=lnphi, converged=good)
end

function _bubble_failure(y=fill(NaN, 2))
    return (P_Pa=NaN, y_vapor=y,
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by successive substitution on
fugacity equality and pressure. The returned vapor composition is normalized.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    x, mv, sv, ev, kv =
        _parameters(T, x_liquid, m, sigma_A, epsilon_K, kij;
                    molar_mass=molar_mass_g_mol)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    all(z -> z > 0, x) ||
        throw(ArgumentError("binary bubble compositions must be strictly positive"))

    volatility = exp.(-4.0 .* mv .* ev ./ T)
    y = x .* volatility
    y ./= sum(y)

    P = 1.0e6
    rhoL = NaN
    rhoV = NaN
    last_y = copy(y)

    for iteration in 1:180
        P = clamp(P, 100.0, 1.0e9)

        rootsL = _density_roots(T, P, x, mv, sv, ev, kv)
        rootsV = _density_roots(T, P, y, mv, sv, ev, kv)
        if isempty(rootsL) || isempty(rootsV)
            return _bubble_failure(y)
        end

        rhoL = last(rootsL)
        rhoV = first(rootsV)
        etaL = _core(T, rhoL, x, mv, sv, ev, kv).eta
        etaV = _core(T, rhoV, y, mv, sv, ev, kv).eta

        if etaL < 0.08
            P *= 1.6
            continue
        elseif etaV > 0.25
            P /= 1.6
            continue
        elseif rhoL <= 1.02 * rhoV
            if etaL < 0.18
                P *= 1.35
            else
                P /= 1.35
            end
            continue
        end

        lnphiL = _lnphi(T, rhoL, x, mv, sv, ev, kv)
        lnphiV = _lnphi(T, rhoV, y, mv, sv, ev, kv)
        logterms = log.(x) .+ lnphiL .- lnphiV
        shift = maximum(logterms)
        scaled = exp.(logterms .- shift)
        logS = shift + log(sum(scaled))
        y_target = scaled ./ sum(scaled)

        y_error = maximum(abs.(y_target .- y))
        if abs(logS) < 2e-10 && y_error < 2e-9
            y = y_target
            rootsL = _density_roots(T, P, x, mv, sv, ev, kv)
            rootsV = _density_roots(T, P, y, mv, sv, ev, kv)
            isempty(rootsL) && return _bubble_failure(y)
            isempty(rootsV) && return _bubble_failure(y)
            rhoL = last(rootsL)
            rhoV = first(rootsV)
            distinct = isfinite(rhoL) && isfinite(rhoV) &&
                       rhoL > 1.001 * rhoV && rhoV > 0
            return (P_Pa=P, y_vapor=y,
                    rho_liquid_mol_m3=rhoL,
                    rho_vapor_mol_m3=rhoV,
                    converged=distinct)
        end

        damping = iteration < 12 ? 0.55 : 0.75
        last_y .= y
        y .= (1.0 - damping) .* y .+ damping .* y_target
        y ./= sum(y)
        P *= exp(clamp(damping * logS, -0.7, 0.7))
    end

    return (P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rhoL,
            rho_vapor_mol_m3=rhoV,
            converged=false)
end

end