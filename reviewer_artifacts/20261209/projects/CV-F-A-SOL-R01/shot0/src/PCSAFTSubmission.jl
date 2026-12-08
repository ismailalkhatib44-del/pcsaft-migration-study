module PCSAFTSubmission

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7404

const A0 = (
     0.9105631445,   0.6361281449,   2.6861347891,
   -26.547362491,   97.759208784, -159.59154087,
    91.297774084
)
const A1 = (
    -0.3084016918,   0.1860531159,  -2.5030047259,
    21.419793629,  -65.255885330,   83.318680481,
   -33.746922930
)
const A2 = (
    -0.0906148351,   0.4527842806,   0.5962700728,
    -1.7241829131,  -4.1302112531,  13.776631870,
    -8.6728470368
)
const B0 = (
     0.7240946941,   2.2382791861,  -4.0025849485,
   -21.003576815,   26.855641363,  206.55133841,
  -355.60235612
)
const B1 = (
    -0.5755498075,   0.6995095521,   3.8925673390,
   -17.215471648,  192.67226447,  -161.82646165,
  -165.20769346
)
const B2 = (
     0.0976883116,  -0.2557574982,  -9.1558561530,
    20.642075974,  -38.804430052,   93.626774077,
   -29.666905585
)

function _composition(values, n::Int)
    x = Float64.(collect(values))
    length(x) == n || throw(DimensionMismatch("composition and parameter vectors must have equal length"))
    all(isfinite, x) || throw(ArgumentError("composition must contain finite values"))
    all(v -> v >= 0.0, x) || throw(ArgumentError("composition cannot contain negative values"))
    sx = sum(x)
    sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    x ./= sx
    return x
end

function _kij_matrix(kij, n::Int)
    if kij isa Number
        n == 1 || throw(DimensionMismatch("a scalar kij is accepted only for a pure fluid"))
        K = zeros(Float64, 1, 1)
    else
        size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
        K = Matrix{Float64}(kij)
    end
    all(isfinite, K) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
        K[i, i] = 0.0
        for j in 1:i-1
            abs(K[i, j] - K[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (K[i, j] + K[j, i])
            K[i, j] = v
            K[j, i] = v
        end
    end
    return K
end

function _inputs(T, x_in, m_in, sigma_in, epsilon_in, kij)
    T = Float64(T)
    isfinite(T) && T > 0.0 || throw(ArgumentError("temperature must be finite and positive"))

    m = Float64.(collect(m_in))
    sigma = Float64.(collect(sigma_in))
    epsilon = Float64.(collect(epsilon_in))
    n = length(m)

    n in (1, 2) || throw(ArgumentError("this implementation supports one or two components"))
    length(sigma) == n && length(epsilon) == n ||
        throw(DimensionMismatch("m, sigma_A, and epsilon_K must have equal length"))
    all(isfinite, m) && all(v -> v > 0.0, m) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(isfinite, sigma) && all(v -> v > 0.0, sigma) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(isfinite, epsilon) && all(v -> v > 0.0, epsilon) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))

    x = _composition(x_in, n)
    K = _kij_matrix(kij, n)
    return T, x, m, sigma, epsilon, K
end

function _validate_molar_mass(values, n::Int)
    mw = Float64.(collect(values))
    length(mw) == n || throw(DimensionMismatch("molar-mass vector has the wrong length"))
    all(isfinite, mw) && all(v -> v > 0.0, mw) ||
        throw(ArgumentError("all molar masses must be finite and positive"))
    return mw
end

function _diameters(T, sigma, epsilon)
    return [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
            for i in eachindex(sigma)]
end

function _coefficients(mbar)
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return a, b
end

function _powerseries(coeff, eta)
    value = 0.0
    derivative_eta_times = 0.0
    p = 1.0
    for j in 0:6
        value += coeff[j + 1] * p
        derivative_eta_times += coeff[j + 1] * (j + 1) * p
        p *= eta
    end
    return value, derivative_eta_times
end

"""
Internal non-associating PC-SAFT residual Helmholtz energy and
compressibility factor at fixed molar density.
"""
function _eos_density(T, rho_mol, x, m, sigma, epsilon, kij)
    rho_mol > 0.0 && isfinite(rho_mol) ||
        throw(ArgumentError("molar density must be finite and positive"))

    ncomp = length(x)
    d = _diameters(T, sigma, epsilon)
    rhoN = rho_mol * N_A * 1.0e-30  # molecular number density, Å^-3
    pref = pi * rhoN / 6.0

    z0 = pref * sum(x[i] * m[i] for i in 1:ncomp)
    z1 = pref * sum(x[i] * m[i] * d[i] for i in 1:ncomp)
    z2 = pref * sum(x[i] * m[i] * d[i]^2 for i in 1:ncomp)
    z3 = pref * sum(x[i] * m[i] * d[i]^3 for i in 1:ncomp)
    eta = z3

    eta < 1.0 || return (ares=Inf, Z=Inf, eta=eta)
    om = 1.0 - eta
    mbar = sum(x[i] * m[i] for i in 1:ncomp)

    ahs = (3.0 * z1 * z2 / om +
           z2^3 / (z3 * om^2) +
           (z2^3 / z3^2 - z0) * log1p(-z3)) / z0

    gdiag = zeros(Float64, ncomp)
    for i in 1:ncomp
        q = 0.5 * d[i]
        gdiag[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                   q^2 * 2.0 * z2^2 / om^3
    end
    ahc = mbar * ahs
    for i in 1:ncomp
        ahc -= x[i] * (m[i] - 1.0) * log(gdiag[i])
    end

    acoef, bcoef = _coefficients(mbar)
    I1, d_eta_I1 = _powerseries(acoef, eta)
    I2, d_eta_I2 = _powerseries(bcoef, eta)

    cden = 1.0 + mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
           (1.0 - mbar) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           ((1.0 - eta) * (2.0 - eta))^2
    C1 = 1.0 / cden

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        eijT = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        mix1 += weight * eijT
        mix2 += weight * eijT^2
    end

    adisp = -2.0 * pi * rhoN * I1 * mix1 -
            pi * rhoN * mbar * C1 * I2 * mix2
    ares = ahc + adisp

    Zhs = eta / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - eta) * z2^3 / (z0 * om^3)

    Zhc = mbar * Zhs
    for i in 1:ncomp
        q = 0.5 * d[i]
        rho_dg = eta / om^2 +
                 q * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
                 q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * eta / om^4)
        Zhc -= x[i] * (m[i] - 1.0) * rho_dg / gdiag[i]
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta) * (2.0 - eta))^3
    )

    Zdisp = -2.0 * pi * rhoN * d_eta_I1 * mix1 -
            pi * rhoN * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2

    return (ares=ares, Z=1.0 + Zhc + Zdisp, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    d = _diameters(T, sigma, epsilon)
    denom = sum(x[i] * m[i] * d[i]^3 for i in eachindex(x))
    rhoN = 6.0 * eta / (pi * denom)
    return rhoN * 1.0e30 / N_A
end

function _pressure_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    e = _eos_density(T, rho, x, m, sigma, epsilon, kij)
    return rho * R * T * e.Z
end

function _density_roots(T, P, x, m, sigma, epsilon, kij)
    grid = Float64[]
    lo = log(1.0e-12)
    hi = log(0.02)
    for q in 0:159
        push!(grid, exp(lo + (hi - lo) * q / 159.0))
    end
    for q in 1:721
        push!(grid, 0.02 + (ETA_MAX - 0.02) * q / 721.0)
    end

    roots_eta = Float64[]
    ea = grid[1]
    fa = _pressure_eta(T, ea, x, m, sigma, epsilon, kij) - P

    for idx in 2:length(grid)
        eb = grid[idx]
        fb = _pressure_eta(T, eb, x, m, sigma, epsilon, kij) - P

        if isfinite(fa) && isfinite(fb) && (fa == 0.0 || signbit(fa) != signbit(fb))
            a = ea
            b = eb
            fleft = fa
            if fa == 0.0
                root = a
            else
                for iteration in 1:90
                    mid = 0.5 * (a + b)
                    fm = _pressure_eta(T, mid, x, m, sigma, epsilon, kij) - P
                    if signbit(fleft) == signbit(fm)
                        a = mid
                        fleft = fm
                    else
                        b = mid
                    end
                end
                root = 0.5 * (a + b)
            end
            if isempty(roots_eta) || abs(root - roots_eta[end]) > 1.0e-8
                push!(roots_eta, root)
            end
        end
        ea = eb
        fa = fb
    end

    return [_rho_from_eta(T, eta, x, m, sigma, epsilon) for eta in roots_eta]
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return NaN, false

    p = lowercase(string(phase))
    if p == "vapor"
        return first(roots), true
    elseif p == "liquid"
        return last(roots), true
    elseif p == "stable"
        best = first(roots)
        bestg = Inf
        for rho in roots
            e = _eos_density(T, rho, x, m, sigma, epsilon, kij)
            if e.Z > 0.0 && isfinite(e.ares) && isfinite(e.Z)
                gres = e.ares + e.Z - 1.0 - log(e.Z)
                if gres < bestg
                    bestg = gres
                    best = rho
                end
            end
        end
        return best, isfinite(bestg)
    else
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end
end

function _lnphi_at_density(T, rho, x, m, sigma, epsilon, kij)
    base = _eos_density(T, rho, x, m, sigma, epsilon, kij)
    base.Z > 0.0 && isfinite(base.ares) ||
        return fill(NaN, length(x))

    volume = 1.0 / rho
    lnphi = zeros(Float64, length(x))

    for i in eachindex(x)
        if x[i] > 1.0e-10
            h = min(2.0e-6, 0.2 * x[i])
            np = copy(x)
            nm = copy(x)
            np[i] += h
            nm[i] -= h

            ntp = 1.0 + h
            ntm = 1.0 - h
            xp = np ./ ntp
            xm = nm ./ ntm
            ep = _eos_density(T, ntp / volume, xp, m, sigma, epsilon, kij)
            em = _eos_density(T, ntm / volume, xm, m, sigma, epsilon, kij)
            mu_res = (ntp * ep.ares - ntm * em.ares) / (2.0 * h)
        else
            h = 1.0e-7
            np = copy(x)
            np[i] += h
            ntp = 1.0 + h
            xp = np ./ ntp
            ep = _eos_density(T, ntp / volume, xp, m, sigma, epsilon, kij)
            mu_res = (ntp * ep.ares - base.ares) / h
        end
        lnphi[i] = mu_res - log(base.Z)
    end
    return lnphi
end

function _caloric(T, rho, x, m, sigma, epsilon, kij)
    e = _eos_density(T, rho, x, m, sigma, epsilon, kij)
    hT = max(1.0e-3, 1.0e-5 * T)
    ep = _eos_density(T + hT, rho, x, m, sigma, epsilon, kij)
    em = _eos_density(T - hT, rho, x, m, sigma, epsilon, kij)
    da_dT = (ep.ares - em.ares) / (2.0 * hT)

    Ares = R * T * e.ares
    Hres = R * T * (-T * da_dT + e.Z - 1.0)
    Sres = R * (-T * da_dT - e.ares + log(e.Z))
    return Ares, Hres, Sres
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density. External
units are K, mol/m³, Pa, and J/mol; segment diameters are supplied in Å.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xn, mn, sn, en, K = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    e = _eos_density(T, rho, xn, mn, sn, en, K)
    valid = isfinite(e.Z) && isfinite(e.ares) && e.Z > 0.0 && e.eta < ETA_MAX
    return (
        P_Pa = valid ? rho * R * T * e.Z : NaN,
        Z = e.Z,
        Ares_J_mol = valid ? R * T * e.ares : NaN,
        converged = valid
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous pure-fluid or binary-mixture state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xn, mn, sn, en, K = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be finite and positive"))
    mw = _validate_molar_mass(molar_mass_g_mol, length(xn))

    rho, root_ok = _select_density(T, P, xn, mn, sn, en, K, phase)
    if !root_ok
        return (
            rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, Z = NaN,
            Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
            lnphi = fill(NaN, length(xn)), phi = fill(NaN, length(xn)),
            converged = false
        )
    end

    e = _eos_density(T, rho, xn, mn, sn, en, K)
    Ares, Hres, Sres = _caloric(T, rho, xn, mn, sn, en, K)
    lnphi = _lnphi_at_density(T, rho, xn, mn, sn, en, K)
    phi = exp.(lnphi)
    residual = abs(rho * R * T * e.Z - P) / P
    valid = e.Z > 0.0 && e.eta < ETA_MAX &&
            all(isfinite, (Ares, Hres, Sres, e.Z)) &&
            all(isfinite, phi) && residual < 1.0e-7

    return (
        rho_mol_m3 = rho,
        rho_mass_kg_m3 = rho * sum(xn .* mw) / 1000.0,
        Z = e.Z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = phi,
        converged = valid
    )
end

function _initial_vapor(x, m, epsilon)
    score1 = m[1] * epsilon[1]
    score2 = m[2] * epsilon[2]
    logodds = log(x[1] / x[2]) + 4.0 * log(score2 / score1)
    logodds = clamp(logodds, -12.0, 12.0)
    y1 = 1.0 / (1.0 + exp(-logodds))
    return [y1, 1.0 - y1]
end

function _bubble_trial(T, x, m, sigma, epsilon, kij, P0, y0)
    logP = log(P0)
    y = copy(y0)
    best = nothing
    bestmetric = Inf

    for iteration in 1:180
        P = exp(logP)
        rhoL, okL = _select_density(T, P, x, m, sigma, epsilon, kij, "liquid")
        rhoV, okV = _select_density(T, P, y, m, sigma, epsilon, kij, "vapor")

        if !(okL && okV && isfinite(rhoL) && isfinite(rhoV))
            return best
        end

        lnphiL = _lnphi_at_density(T, rhoL, x, m, sigma, epsilon, kij)
        lnphiV = _lnphi_at_density(T, rhoV, y, m, sigma, epsilon, kij)
        all(isfinite, lnphiL) && all(isfinite, lnphiV) || return best

        logt1 = log(x[1]) + lnphiL[1] - lnphiV[1]
        logt2 = log(x[2]) + lnphiL[2] - lnphiV[2]
        shift = max(logt1, logt2)
        tsum = exp(logt1 - shift) + exp(logt2 - shift)
        logS = shift + log(tsum)
        ytarget = [exp(logt1 - logS), exp(logt2 - logS)]

        r1 = logS + log(ytarget[1] / y[1])
        r2 = logS + log(ytarget[2] / y[2])
        metric = max(abs(r1), abs(r2))

        if rhoL > 1.01 * rhoV && metric < bestmetric
            bestmetric = metric
            best = (P=P, y=copy(y), rhoL=rhoL, rhoV=rhoV, metric=metric)
        end

        if metric < 2.0e-9 && rhoL > 1.01 * rhoV
            return best
        end

        damping = metric > 0.5 ? 0.35 : 0.55
        logP = clamp(logP + damping * logS, log(100.0), log(1.0e9))

        ly1 = (1.0 - damping) * log(y[1]) + damping * log(ytarget[1])
        ly2 = (1.0 - damping) * log(y[2]) + damping * log(ytarget[2])
        ys = max(ly1, ly2)
        yy1 = exp(ly1 - ys)
        yy2 = exp(ly2 - ys)
        y[1] = yy1 / (yy1 + yy2)
        y[2] = 1.0 - y[1]
    end
    return best
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equality of component
fugacities. Both liquid mole fractions must be positive.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mn, sn, en, K = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))
    all(v -> v > 0.0, x) ||
        throw(ArgumentError("both liquid mole fractions must be positive at a binary bubble point"))
    _validate_molar_mass(molar_mass_g_mol, 2)

    y0 = _initial_vapor(x, mn, en)
    starts = (1.0e6, 3.0e5, 3.0e6, 1.0e5, 1.0e7, 3.0e7)
    best = nothing

    for P0 in starts
        candidate = _bubble_trial(T, x, mn, sn, en, K, P0, y0)
        if candidate !== nothing
            if best === nothing || candidate.metric < best.metric
                best = candidate
            end
            candidate.metric < 2.0e-8 && break
        end
    end

    if best === nothing
        return (
            P_Pa = NaN,
            y_vapor = [NaN, NaN],
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    y = best.y ./ sum(best.y)
    success = best.metric < 2.0e-7 &&
              best.P > 0.0 &&
              best.rhoL > 1.01 * best.rhoV &&
              all(v -> isfinite(v) && v > 0.0, y)

    return (
        P_Pa = best.P,
        y_vapor = y,
        rho_liquid_mol_m3 = best.rhoL,
        rho_vapor_mol_m3 = best.rhoV,
        converged = success
    )
end

end