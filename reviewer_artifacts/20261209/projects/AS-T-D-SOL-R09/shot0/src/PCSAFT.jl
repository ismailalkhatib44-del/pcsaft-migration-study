module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const MOLAR_TO_NUMBER_ANG3 = AVOGADRO * 1.0e-30
const ETA_LIMIT = 0.74048
const ETA_SCAN_MAX = 0.739

# Gross and Sadowski (2001), Table 1. Tuple position j + 1
# corresponds to the polynomial coefficient with exponent j.
const A0 = (
    0.9105631445,
    0.6361281449,
    2.6861347891,
   -26.547362491,
    97.759208784,
   -159.59154087,
    91.297774084,
)
const A1 = (
   -0.3084016918,
    0.1860531159,
   -2.5030047259,
    21.419793629,
   -65.255885330,
    83.318680481,
   -33.746922930,
)
const A2 = (
   -0.0906148351,
    0.4527842806,
    0.5962700728,
   -1.7241829131,
   -4.1302112531,
    13.776631870,
   -8.6728470368,
)
const B0 = (
    0.7240946941,
    2.2382791861,
   -4.0025849485,
   -21.003576815,
    26.855641363,
    206.55133841,
   -355.60235612,
)
const B1 = (
   -0.5755498075,
    0.6995095521,
    3.8925673390,
   -17.215471648,
    192.67226447,
   -161.82646165,
   -165.20769346,
)
const B2 = (
    0.0976883116,
   -0.2557574982,
   -9.1558561530,
    20.642075974,
   -38.804430052,
    93.626774077,
   -29.666905585,
)

function _validate_inputs(T, x, m, sigma, epsilon_k, kij; molar_mass=nothing)
    Tval = Float64(T)
    isfinite(Tval) && Tval > 0.0 ||
        throw(ArgumentError("T_K must be finite and strictly positive"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon_k))
    n = length(xv)

    1 <= n <= 2 ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(mv) == n || throw(DimensionMismatch("m must have the same length as x"))
    length(sv) == n || throw(DimensionMismatch("sigma_A must have the same length as x"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K must have the same length as x"))

    all(isfinite, xv) || throw(ArgumentError("x must contain only finite values"))
    all(isfinite, mv) || throw(ArgumentError("m must contain only finite values"))
    all(isfinite, sv) || throw(ArgumentError("sigma_A must contain only finite values"))
    all(isfinite, ev) || throw(ArgumentError("epsilon_K must contain only finite values"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ev) || throw(ArgumentError("segment energies must be positive"))

    sx = sum(xv)
    isfinite(sx) && sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("x must be sum-normalized to unity"))
    xv ./= sx

    K = Float64.(kij)
    ndims(K) == 2 && size(K) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(isfinite, K) || throw(ArgumentError("kij must contain only finite values"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            scale = max(1.0, abs(K[i, j]), abs(K[j, i]))
            abs(K[i, j] - K[j, i]) <= 1.0e-12 * scale ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    MM = nothing
    if molar_mass !== nothing
        MM = Float64.(collect(molar_mass))
        length(MM) == n ||
            throw(DimensionMismatch("molar_mass_g_mol must have the same length as x"))
        all(isfinite, MM) ||
            throw(ArgumentError("molar masses must contain only finite values"))
        all(v -> v > 0.0, MM) ||
            throw(ArgumentError("molar masses must be positive"))
    end

    return Tval, xv, mv, sv, ev, K, MM
end

function _diameters(T, sigma, epsilon_k)
    return sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon_k ./ T))
end

function _q3(T, x, m, sigma, epsilon_k)
    d = _diameters(T, sigma, epsilon_k)
    return sum(x .* m .* d.^3)
end

"""
Internal fixed-density PC-SAFT kernel.

`rho_mol` is mol/m^3. Segment diameters are in angstrom, so the
molecular number density used in the Gross-Sadowski equations is in
molecules/angstrom^3.
"""
function _core(T, rho_mol, x, m, sigma, epsilon_k, kij)
    rho_mol >= 0.0 || throw(ArgumentError("molar density cannot be negative"))
    isfinite(rho_mol) || throw(ArgumentError("molar density must be finite"))

    if rho_mol == 0.0
        return (a=0.0, Z=1.0, P=0.0, eta=0.0)
    end

    ncomp = length(x)
    rho = rho_mol * MOLAR_TO_NUMBER_ANG3
    d = _diameters(T, sigma, epsilon_k)
    mbar = sum(x .* m)

    sums = zeros(Float64, 4)
    for power in 0:3
        total = 0.0
        for i in 1:ncomp
            total += x[i] * m[i] * d[i]^power
        end
        sums[power + 1] = total
    end

    fac = π * rho / 6.0
    z0 = fac * sums[1]
    z1 = fac * sums[2]
    z2 = fac * sums[3]
    eta = fac * sums[4]

    eta > 0.0 || throw(DomainError(eta, "packing fraction must be positive"))
    eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction exceeds the physical limit"))

    om = 1.0 - eta
    logom = log1p(-eta)

    gii = Vector{Float64}(undef, ncomp)
    rho_dgii = Vector{Float64}(undef, ncomp)
    for i in 1:ncomp
        halfd = 0.5 * d[i]
        gii[i] =
            1.0 / om +
            halfd * 3.0 * z2 / om^2 +
            halfd^2 * 2.0 * z2^2 / om^3

        rho_dgii[i] =
            eta / om^2 +
            halfd * (3.0 * z2 / om^2 + 6.0 * z2 * eta / om^3) +
            halfd^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * eta / om^4)
    end

    # Residual hard-sphere and hard-chain contributions.
    a_hs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * logom
    ) / z0

    a_hc = mbar * a_hs
    for i in 1:ncomp
        a_hc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    Z_hs =
        eta / om +
        3.0 * z1 * z2 / (z0 * om^2) +
        (3.0 - eta) * z2^3 / (z0 * om^3)

    Z_hc = mbar * Z_hs
    for i in 1:ncomp
        Z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    # Chain-length-dependent universal dispersion polynomials.
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    for j in 1:7
        ai[j] = A0[j] + f1 * A1[j] + f2 * A2[j]
        bi[j] = B0[j] + f1 * B1[j] + f2 * B2[j]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for j in 0:6
        etaj = eta^j
        I1 += ai[j + 1] * etaj
        I2 += bi[j + 1] * etaj
        d_eta_I1 += ai[j + 1] * (j + 1) * etaj
        d_eta_I2 += bi[j + 1] * (j + 1) * etaj
    end

    C1den =
        1.0 +
        mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
        (1.0 - mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / C1den

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    moment1 = 0.0
    moment2 = 0.0
    for i in 1:ncomp
        for j in 1:ncomp
            sigmaij = 0.5 * (sigma[i] + sigma[j])
            epsilonij = sqrt(epsilon_k[i] * epsilon_k[j]) * (1.0 - kij[i, j])
            weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
            reduced_epsilon = epsilonij / T
            moment1 += weight * reduced_epsilon
            moment2 += weight * reduced_epsilon^2
        end
    end

    a_disp =
        -2.0 * π * rho * I1 * moment1 -
        π * rho * mbar * C1 * I2 * moment2

    Z_disp =
        -2.0 * π * rho * d_eta_I1 * moment1 -
        π * rho * mbar *
        (C1 * d_eta_I2 + C2 * eta * I2) * moment2

    a = a_hc + a_disp
    Z = 1.0 + Z_hc + Z_disp
    P = Z * rho_mol * R_GAS * T

    return (a=a, Z=Z, P=P, eta=eta)
end

function _temperature_derivative_a(T, rho, x, m, sigma, epsilon_k, kij)
    h = max(T * 1.0e-4, sqrt(Base.eps(Float64)) * max(T, 1.0))
    h = min(h, T / 4.0)

    fm2 = _core(T - 2.0h, rho, x, m, sigma, epsilon_k, kij).a
    fm1 = _core(T - h, rho, x, m, sigma, epsilon_k, kij).a
    fp1 = _core(T + h, rho, x, m, sigma, epsilon_k, kij).a
    fp2 = _core(T + 2.0h, rho, x, m, sigma, epsilon_k, kij).a

    return (fm2 - 8.0fm1 + 8.0fp1 - fp2) / (12.0h)
end

function _total_residual_a(delta, k, T, rho, x, m, sigma, epsilon_k, kij)
    amounts = copy(x)
    amounts[k] += delta
    ntotal = sum(amounts)
    ntotal > 0.0 || throw(DomainError(ntotal, "perturbed total amount is nonpositive"))
    all(v -> v >= 0.0, amounts) ||
        throw(DomainError(amounts[k], "perturbed component amount is negative"))

    xp = amounts ./ ntotal
    rhop = rho * ntotal
    return ntotal * _core(T, rhop, xp, m, sigma, epsilon_k, kij).a
end

"""
Residual chemical potentials divided by RT, evaluated as component-number
derivatives of total residual Helmholtz energy at fixed T and V.
"""
function _mu_residual(T, rho, x, m, sigma, epsilon_k, kij)
    ncomp = length(x)
    mu = zeros(Float64, ncomp)
    rho == 0.0 && return mu

    h = 1.0e-6
    f0 = _core(T, rho, x, m, sigma, epsilon_k, kij).a

    for k in 1:ncomp
        if x[k] > 2.0h
            fp = _total_residual_a(h, k, T, rho, x, m, sigma, epsilon_k, kij)
            fm = _total_residual_a(-h, k, T, rho, x, m, sigma, epsilon_k, kij)
            mu[k] = (fp - fm) / (2.0h)
        else
            f1 = _total_residual_a(h, k, T, rho, x, m, sigma, epsilon_k, kij)
            f2 = _total_residual_a(2.0h, k, T, rho, x, m, sigma, epsilon_k, kij)
            mu[k] = (-3.0f0 + 4.0f1 - f2) / (2.0h)
        end
    end

    return mu
end

function _lnphi(T, rho, x, m, sigma, epsilon_k, kij, Z)
    Z > 0.0 || throw(DomainError(Z, "fugacity is undefined for nonpositive Z"))
    mu = _mu_residual(T, rho, x, m, sigma, epsilon_k, kij)
    return mu .- log(Z)
end

function _properties_at_density(T, rho, x, m, sigma, epsilon_k, kij)
    c = _core(T, rho, x, m, sigma, epsilon_k, kij)
    dadt = _temperature_derivative_a(T, rho, x, m, sigma, epsilon_k, kij)

    Ares = R_GAS * T * c.a
    Hres = R_GAS * T * (-T * dadt + c.Z - 1.0)

    # This is the residual entropy at the same T and molar density,
    # matching the convention in the frozen public reference table.
    Sres = R_GAS * (-T * dadt - c.a)

    lnphi = _lnphi(T, rho, x, m, sigma, epsilon_k, kij, c.Z)
    return (
        rho_mol_m3=rho,
        Z=c.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=lnphi,
        phi=exp.(lnphi),
        converged=all(isfinite, (rho, c.Z, Ares, Hres, Sres)) &&
                  all(isfinite, lnphi),
    )
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon_k)
    eta == 0.0 && return 0.0
    q = _q3(T, x, m, sigma, epsilon_k)
    q > 0.0 || throw(DomainError(q, "invalid segment-volume sum"))
    rho_number = 6.0 * eta / (π * q)
    return rho_number / MOLAR_TO_NUMBER_ANG3
end

function _pressure_at_eta(eta, T, x, m, sigma, epsilon_k, kij)
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilon_k)
    return _core(T, rho, x, m, sigma, epsilon_k, kij).P
end

function _bisect_eta(lo, hi, flo, fhi, targetP, T, x, m, sigma, epsilon_k, kij)
    if flo == 0.0
        return lo
    elseif fhi == 0.0
        return hi
    end

    tolerance = max(1.0e-8, 1.0e-10 * targetP)
    mid = 0.5 * (lo + hi)

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(mid, T, x, m, sigma, epsilon_k, kij) - targetP
        if abs(fm) <= tolerance || abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-8)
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

    return mid
end

function _mechanically_stable(eta, T, x, m, sigma, epsilon_k, kij)
    h = max(1.0e-8, 1.0e-5 * eta)
    lo = max(0.0, eta - h)
    hi = min(ETA_SCAN_MAX, eta + h)
    hi > lo || return false
    pl = _pressure_at_eta(lo, T, x, m, sigma, epsilon_k, kij)
    ph = _pressure_at_eta(hi, T, x, m, sigma, epsilon_k, kij)
    return isfinite(pl) && isfinite(ph) && ph > pl
end

"""
Find all mechanically stable density roots at a specified T, P, and x.
A hybrid logarithmic/linear packing-fraction grid resolves both dilute
vapor roots and dense liquid roots.
"""
function _density_roots(T, P, x, m, sigma, epsilon_k, kij)
    grid = Float64[0.0]
    for exponent in range(-12.0, -2.0; length=81)
        push!(grid, 10.0^exponent)
    end
    for eta in range(0.0105, ETA_SCAN_MAX; length=321)
        push!(grid, eta)
    end
    sort!(grid)
    unique!(grid)

    values = Vector{Float64}(undef, length(grid))
    for i in eachindex(grid)
        values[i] = _pressure_at_eta(grid[i], T, x, m, sigma, epsilon_k, kij) - P
    end

    etaroots = Float64[]
    for i in 1:(length(grid) - 1)
        fa = values[i]
        fb = values[i + 1]
        if !(isfinite(fa) && isfinite(fb))
            continue
        end
        if fa == 0.0
            push!(etaroots, grid[i])
        elseif signbit(fa) != signbit(fb)
            root = _bisect_eta(
                grid[i], grid[i + 1], fa, fb, P,
                T, x, m, sigma, epsilon_k, kij,
            )
            push!(etaroots, root)
        end
    end
    values[end] == 0.0 && push!(etaroots, grid[end])

    sort!(etaroots)
    dedup = Float64[]
    for eta in etaroots
        if isempty(dedup) || abs(eta - dedup[end]) > 1.0e-8 * max(eta, 1.0e-8)
            push!(dedup, eta)
        end
    end

    stable_eta = [
        eta for eta in dedup
        if eta > 0.0 && _mechanically_stable(
            eta, T, x, m, sigma, epsilon_k, kij,
        )
    ]
    isempty(stable_eta) && (stable_eta = [eta for eta in dedup if eta > 0.0])

    return [
        _rho_from_eta(eta, T, x, m, sigma, epsilon_k)
        for eta in stable_eta
    ]
end

function _select_density(T, P, x, m, sigma, epsilon_k, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon_k, kij)
    isempty(roots) &&
        throw(ErrorException("no physical density root was found at the requested state"))

    sort!(roots)
    if phase == "vapor"
        return roots[1]
    elseif phase == "liquid"
        return roots[end]
    end

    scores = fill(Inf, length(roots))
    for i in eachindex(roots)
        c = _core(T, roots[i], x, m, sigma, epsilon_k, kij)
        if c.Z > 0.0
            # Residual Gibbs energy divided by RT, eq. A.50.
            scores[i] = c.a + c.Z - 1.0 - log(c.Z)
        end
    end
    all(isinf, scores) &&
        throw(ErrorException("all density roots have nonpositive compressibility"))
    return roots[argmin(scores)]
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m^3, Pa, and J/mol.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, K, _ =
        _validate_inputs(T_K, x, m, sigma_A, epsilon_K, kij)

    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))

    c = _core(T, rho, xv, mv, sv, ev, K)
    Ares = R_GAS * T * c.a
    return (
        P_Pa=c.P,
        Z=c.Z,
        Ares_J_mol=Ares,
        converged=isfinite(c.P) && isfinite(c.Z) && isfinite(Ares) &&
                  c.P >= 0.0 && c.Z > 0.0,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous one- or two-component state. `phase` is
`"stable"`, `"vapor"`, or `"liquid"`.
"""
function evaluate_state(
    T_K,
    P_Pa,
    x,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
    phase,
)
    T, xv, mv, sv, ev, K, MM =
        _validate_inputs(
            T_K, x, m, sigma_A, epsilon_K, kij;
            molar_mass=molar_mass_g_mol,
        )

    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 ||
        throw(ArgumentError("P_Pa must be finite and strictly positive"))

    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    rho = _select_density(T, P, xv, mv, sv, ev, K, phase_name)
    props = _properties_at_density(T, rho, xv, mv, sv, ev, K)
    mass_density = rho * sum(xv .* MM) / 1000.0

    return merge(props, (rho_mass_kg_m3=mass_density,))
end

function _phase_eval(T, P, x, m, sigma, epsilon_k, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon_k, kij, phase)
    c = _core(T, rho, x, m, sigma, epsilon_k, kij)
    lnphi = _lnphi(T, rho, x, m, sigma, epsilon_k, kij, c.Z)
    return (rho=rho, lnphi=lnphi, Z=c.Z)
end

function _pure_saturation(T, component, m, sigma, epsilon_k)
    mm = [m[component]]
    ss = [sigma[component]]
    ee = [epsilon_k[component]]
    xx = [1.0]
    kk = zeros(Float64, 1, 1)

    function objective(P)
        try
            roots = _density_roots(T, P, xx, mm, ss, ee, kk)
            length(roots) >= 2 || return nothing
            sort!(roots)
            roots[end] > roots[1] * 1.00001 || return nothing

            cv = _core(T, roots[1], xx, mm, ss, ee, kk)
            cl = _core(T, roots[end], xx, mm, ss, ee, kk)
            lv = _lnphi(T, roots[1], xx, mm, ss, ee, kk, cv.Z)[1]
            ll = _lnphi(T, roots[end], xx, mm, ss, ee, kk, cl.Z)[1]
            value = ll - lv
            return isfinite(value) ? value : nothing
        catch
            return nothing
        end
    end

    previous_P = 0.0
    previous_q = 0.0
    have_previous = false
    bracket = nothing

    for exponent in range(-2.0, 10.0; length=97)
        P = 10.0^exponent
        q = objective(P)
        if q === nothing
            have_previous = false
            continue
        end
        if q == 0.0
            bracket = (P, P, q, q)
            break
        elseif have_previous && signbit(q) != signbit(previous_q)
            bracket = (previous_P, P, previous_q, q)
            break
        end
        previous_P = P
        previous_q = q
        have_previous = true
    end

    bracket === nothing && return nothing
    plo, phi, qlo, qhi = bracket

    if plo != phi
        llo = log(plo)
        lhi = log(phi)
        for _ in 1:80
            lmid = 0.5 * (llo + lhi)
            pmid = exp(lmid)
            qmid = objective(pmid)
            qmid === nothing && return nothing
            if abs(qmid) <= 1.0e-9
                llo = lmid
                lhi = lmid
                break
            elseif signbit(qmid) == signbit(qlo)
                llo = lmid
                qlo = qmid
            else
                lhi = lmid
                qhi = qmid
            end
        end
        Psat = exp(0.5 * (llo + lhi))
    else
        Psat = plo
    end

    roots = _density_roots(T, Psat, xx, mm, ss, ee, kk)
    length(roots) >= 2 || return nothing
    sort!(roots)
    return (P=Psat, rhoL=roots[end], rhoV=roots[1])
end

_logistic(u) =
    u >= 0.0 ? 1.0 / (1.0 + exp(-u)) : exp(u) / (1.0 + exp(u))

function _bubble_residual(q, u, T, x, m, sigma, epsilon_k, kij)
    if q < log(1.0e-3) || q > log(1.0e10)
        return nothing
    end

    P = exp(q)
    y1 = clamp(_logistic(u), 1.0e-12, 1.0 - 1.0e-12)
    y = [y1, 1.0 - y1]

    try
        liquid = _phase_eval(T, P, x, m, sigma, epsilon_k, kij, "liquid")
        vapor = _phase_eval(T, P, y, m, sigma, epsilon_k, kij, "vapor")
        liquid.rho > vapor.rho * 1.000001 || return nothing

        residual = [
            log(x[1]) + liquid.lnphi[1] - log(y[1]) - vapor.lnphi[1],
            log(x[2]) + liquid.lnphi[2] - log(y[2]) - vapor.lnphi[2],
        ]
        all(isfinite, residual) || return nothing
        return (
            residual=residual,
            P=P,
            y=y,
            rhoL=liquid.rho,
            rhoV=vapor.rho,
        )
    catch
        return nothing
    end
end

function _bubble_failure(y=[0.5, 0.5])
    yn = Float64.(y)
    s = sum(yn)
    if !(isfinite(s) && s > 0.0)
        yn = [0.5, 0.5]
    else
        yn ./= s
    end
    return (
        P_Pa=NaN,
        y_vapor=yn,
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point by equating component
fugacities in the liquid and vapor phases.
"""
function bubble_point(
    T_K,
    x_liquid,
    m,
    sigma_A,
    epsilon_K,
    molar_mass_g_mol,
    kij,
)
    T, x, mv, sv, ev, K, _ =
        _validate_inputs(
            T_K, x_liquid, m, sigma_A, epsilon_K, kij;
            molar_mass=molar_mass_g_mol,
        )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    endpoint_tolerance = 1.0e-12
    if x[1] <= endpoint_tolerance || x[2] <= endpoint_tolerance
        component = x[1] > x[2] ? 1 : 2
        sat = _pure_saturation(T, component, mv, sv, ev)
        y = component == 1 ? [1.0, 0.0] : [0.0, 1.0]
        sat === nothing && return _bubble_failure(y)
        return (
            P_Pa=sat.P,
            y_vapor=y,
            rho_liquid_mol_m3=sat.rhoL,
            rho_vapor_mol_m3=sat.rhoV,
            converged=true,
        )
    end

    sat1 = _pure_saturation(T, 1, mv, sv, ev)
    sat2 = _pure_saturation(T, 2, mv, sv, ev)

    P0 = 1.0e5
    y10 = x[1]
    if sat1 !== nothing && sat2 !== nothing
        P0 = x[1] * sat1.P + x[2] * sat2.P
        y10 = x[1] * sat1.P / P0
    elseif sat1 !== nothing
        P0 = sat1.P
        scores = -ev ./ T
        scores .-= maximum(scores)
        weights = x .* exp.(scores)
        y10 = weights[1] / sum(weights)
    elseif sat2 !== nothing
        P0 = sat2.P
        scores = -ev ./ T
        scores .-= maximum(scores)
        weights = x .* exp.(scores)
        y10 = weights[1] / sum(weights)
    else
        scores = -ev ./ T
        scores .-= maximum(scores)
        weights = x .* exp.(scores)
        y10 = weights[1] / sum(weights)
    end

    P0 = clamp(P0, 1.0e-3, 1.0e10)
    y10 = clamp(y10, 1.0e-8, 1.0 - 1.0e-8)
    q = log(P0)
    u = log(y10 / (1.0 - y10))
    base = _bubble_residual(q, u, T, x, mv, sv, ev, K)

    # Search around the thermodynamic initial estimate if it did not
    # produce distinct liquid and vapor roots.
    if base === nothing
        found = false
        for qshift in range(-4.0, 4.0; length=17)
            for ushift in range(-4.0, 4.0; length=9)
                qt = clamp(q + qshift, log(1.0e-3), log(1.0e10))
                ut = u + ushift
                trial = _bubble_residual(qt, ut, T, x, mv, sv, ev, K)
                if trial !== nothing
                    q = qt
                    u = ut
                    base = trial
                    found = true
                    break
                end
            end
            found && break
        end
        found || return _bubble_failure([y10, 1.0 - y10])
    end

    converged = false
    for _ in 1:40
        r = base.residual
        normr = max(abs(r[1]), abs(r[2]))
        if normr < 1.0e-8
            converged = true
            break
        end

        hq = 1.0e-4
        hu = 1.0e-4
        qp = _bubble_residual(q + hq, u, T, x, mv, sv, ev, K)
        qm = _bubble_residual(q - hq, u, T, x, mv, sv, ev, K)
        up = _bubble_residual(q, u + hu, T, x, mv, sv, ev, K)
        um = _bubble_residual(q, u - hu, T, x, mv, sv, ev, K)

        if qp === nothing || qm === nothing || up === nothing || um === nothing
            break
        end

        J11 = (qp.residual[1] - qm.residual[1]) / (2.0hq)
        J21 = (qp.residual[2] - qm.residual[2]) / (2.0hq)
        J12 = (up.residual[1] - um.residual[1]) / (2.0hu)
        J22 = (up.residual[2] - um.residual[2]) / (2.0hu)
        detJ = J11 * J22 - J12 * J21

        isfinite(detJ) && abs(detJ) > 1.0e-14 || break
        dq = (-r[1] * J22 + J12 * r[2]) / detJ
        du = (r[1] * J21 - J11 * r[2]) / detJ
        dq = clamp(dq, -2.0, 2.0)
        du = clamp(du, -3.0, 3.0)

        accepted = false
        damping = 1.0
        for _ in 1:18
            qtrial = clamp(q + damping * dq, log(1.0e-3), log(1.0e10))
            utrial = u + damping * du
            trial = _bubble_residual(qtrial, utrial, T, x, mv, sv, ev, K)
            if trial !== nothing
                trialnorm = max(
                    abs(trial.residual[1]),
                    abs(trial.residual[2]),
                )
                if trialnorm < normr
                    q = qtrial
                    u = utrial
                    base = trial
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end
        accepted || break
    end

    final = _bubble_residual(q, u, T, x, mv, sv, ev, K)
    final === nothing && return _bubble_failure(base.y)

    finalnorm = max(
        abs(final.residual[1]),
        abs(final.residual[2]),
    )
    converged = converged || finalnorm < 1.0e-7

    return (
        P_Pa=final.P,
        y_vapor=final.y ./ sum(final.y),
        rho_liquid_mol_m3=final.rhoL,
        rho_vapor_mol_m3=final.rhoV,
        converged=converged,
    )
end

end