module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const PI6 = π / 6.0

const ACOEFF = [
    0.9105631445  -0.3084016918  -0.0906148351
    0.6361281449   0.1860531159   0.4527842806
    2.6861347891  -2.5030047259   0.5962700728
  -26.547362491   21.419793629  -1.7241829131
   97.759208784  -65.255885330  -4.1302112531
 -159.59154087    83.318680481  13.776631870
   91.297774084  -33.746922930  -8.6728470368
]

const BCOEFF = [
    0.7240946941  -0.5755498075   0.0976883116
    2.2382791861   0.6995095521  -0.2557574982
   -4.0025849485   3.8925673390  -9.1558561530
  -21.003576815  -17.215471648  20.642075974
   26.855641363  192.67226447  -38.804430052
  206.55133841  -161.82646165  93.626774077
 -355.60235612  -165.20769346  -29.666905585
]

_asvector(v) = v isa Number ? [Float64(v)] : Float64.(collect(v))

function _prepare(x, m, sigma, epsilon, molar_mass, kij)
    xx = _asvector(x)
    mm = _asvector(m)
    ss = _asvector(sigma)
    ee = _asvector(epsilon)
    mw = _asvector(molar_mass)
    n = length(xx)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == n || throw(DimensionMismatch("m has the wrong length"))
    length(ss) == n || throw(DimensionMismatch("sigma_A has the wrong length"))
    length(ee) == n || throw(DimensionMismatch("epsilon_K has the wrong length"))
    length(mw) == n || throw(DimensionMismatch("molar_mass_g_mol has the wrong length"))

    all(isfinite, xx) || throw(ArgumentError("composition contains non-finite values"))
    all(xx .>= 0.0) || throw(ArgumentError("composition contains a negative mole fraction"))
    sx = sum(xx)
    sx > 0.0 || throw(ArgumentError("composition sum must be positive"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must be normalized to sum to one"))
    xx ./= sx

    all(isfinite, mm) && all(mm .> 0.0) ||
        throw(ArgumentError("all segment numbers m must be positive and finite"))
    all(isfinite, ss) && all(ss .> 0.0) ||
        throw(ArgumentError("all segment diameters sigma_A must be positive and finite"))
    all(isfinite, ee) && all(ee .> 0.0) ||
        throw(ArgumentError("all segment energies epsilon_K must be positive and finite"))
    all(isfinite, mw) && all(mw .> 0.0) ||
        throw(ArgumentError("all molar masses must be positive and finite"))

    if kij isa Number
        n == 1 || throw(DimensionMismatch("kij must be an n by n matrix"))
        K = reshape([Float64(kij)], 1, 1)
    else
        K = Float64.(Array(kij))
        size(K) == (n, n) ||
            throw(DimensionMismatch("kij must be an n by n matrix"))
    end
    all(isfinite, K) || throw(ArgumentError("kij contains non-finite values"))
    maximum(abs.(K .- transpose(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must be symmetric"))
    maximum(abs.(diag(K))) <= 1.0e-10 ||
        throw(ArgumentError("kij must have a zero diagonal"))

    return xx, mm, ss, ee, mw, K
end

function _phase_name(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return p
end

function _raw(rho_mol, T, x, m, sigma, epsilon, K)
    rho_mol > 0.0 || return nothing
    T > 0.0 || return nothing

    rho_num = rho_mol * N_A / ANGSTROM3_PER_M3
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    dmin = minimum(d)
    dmin > 0.0 || return nothing

    mbar = dot(x, m)
    mbar > 0.0 || return nothing

    moments = zeros(4)
    for n in 0:3
        moments[n + 1] = dot(x .* m, d .^ n)
    end
    xi = PI6 * rho_num .* moments
    eta = xi[4]
    eta > 0.0 && eta < 0.999999 || return nothing

    den = 1.0 - eta
    xi0, xi1, xi2, xi3 = xi

    zhs = xi3 / den +
          3.0 * xi1 * xi2 / xi0 / den^2 +
          (3.0 * xi2^3 - xi3 * xi2^3) / xi0 / den^3

    gii = zeros(length(x))
    rho_dgii = zeros(length(x))
    for i in eachindex(x)
        di = d[i]
        dij = di / 2.0
        gii[i] = 1.0 / den +
                 dij * 3.0 * xi2 / den^2 +
                 dij^2 * 2.0 * xi2^2 / den^3
        rho_dgii[i] = xi3 / den^2 +
                      dij * (3.0 * xi2 / den^2 + 6.0 * xi2 * xi3 / den^3) +
                      dij^2 * (4.0 * xi2^2 / den^3 +
                                6.0 * xi2^2 * xi3 / den^4)
    end

    zhc = mbar * zhs -
          sum(x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
              for i in eachindex(x))

    f1 = (8.0 * eta - 2.0 * eta^2) / den^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (den^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)

    c2 = -c1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / den^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (den^3 * (2.0 - eta)^3)
    )

    sigmaij = zeros(length(x), length(x))
    epsilonij = zeros(length(x), length(x))
    q1 = 0.0
    q2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sigmaij[i, j] = 0.5 * (sigma[i] + sigma[j])
        epsilonij[i, j] = sqrt(epsilon[i] * epsilon[j]) * (1.0 - K[i, j])
        wij = x[i] * x[j] * m[i] * m[j] * sigmaij[i, j]^3
        q1 += wij * epsilonij[i, j] / T
        q2 += wij * (epsilonij[i, j] / T)^2
    end

    aa = zeros(7)
    bb = zeros(7)
    for i in 1:7
        ai0, ai1, ai2 = ACOEFF[i, 1], ACOEFF[i, 2], ACOEFF[i, 3]
        bi0, bi1, bi2 = BCOEFF[i, 1], BCOEFF[i, 2], BCOEFF[i, 3]
        u = (mbar - 1.0) / mbar
        v = (mbar - 2.0) / mbar
        aa[i] = ai0 + u * ai1 + u * v * ai2
        bb[i] = bi0 + u * bi1 + u * v * bi2
    end

    I1 = sum(aa[i] * eta^(i - 1) for i in 1:7)
    I2 = sum(bb[i] * eta^(i - 1) for i in 1:7)
    d_eta_etaI1 = sum(aa[i] * i * eta^(i - 1) for i in 1:7)
    d_eta_etaI2 = sum(bb[i] * i * eta^(i - 1) for i in 1:7)

    zdisp = -2.0 * π * rho_num * d_eta_etaI1 * q1 -
            π * rho_num * mbar *
            (c1 * d_eta_etaI2 + c2 * eta * I2) * q2

    z = 1.0 + zhc + zdisp

    ahs = (
        3.0 * xi1 * xi2 / den +
        xi2^3 / (xi3 * den^2) +
        (xi2^3 / xi3^2 - xi0) * log1p(-xi3)
    ) / xi0

    ahc = mbar * ahs -
          sum(x[i] * (m[i] - 1.0) * log(gii[i])
              for i in eachindex(x))
    adisp = -2.0 * π * rho_num * I1 * q1 -
            π * rho_num * mbar * c1 * I2 * q2
    a = ahc + adisp

    return (
        a = a,
        z = z,
        eta = eta,
        rho_num = rho_num,
        rho_mol = rho_mol,
        d = d,
        gii = gii,
        zhc = zhc,
        zdisp = zdisp
    )
end

function _rho_from_eta(eta, T, x, m, sigma, epsilon)
    d = sigma .* (1.0 .- 0.12 .* exp.(-3.0 .* epsilon ./ T))
    moment3 = dot(x .* m, d .^ 3)
    moment3 > 0.0 || return NaN
    rho_num = 6.0 * eta / (π * moment3)
    return rho_num * ANGSTROM3_PER_M3 / N_A
end

function _pressure_eta(eta, T, x, m, sigma, epsilon, K)
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
    isfinite(rho) || return nothing
    return _raw(rho, T, x, m, sigma, epsilon, K)
end

function _bisect_eta(target, lo, hi, T, x, m, sigma, epsilon, K)
    flo_raw = _pressure_eta(lo, T, x, m, sigma, epsilon, K)
    fhi_raw = _pressure_eta(hi, T, x, m, sigma, epsilon, K)
    flo_raw === nothing && return nothing
    fhi_raw === nothing && return nothing
    flo = flo_raw.z * R * T * flo_raw.rho_mol - target
    fhi = fhi_raw.z * R * T * fhi_raw.rho_mol - target
    flo * fhi <= 0.0 || return nothing

    mid = (lo + hi) / 2.0
    for _ in 1:90
        mid = (lo + hi) / 2.0
        fm_raw = _pressure_eta(mid, T, x, m, sigma, epsilon, K)
        fm_raw === nothing && return nothing
        fm = fm_raw.z * R * T * fm_raw.rho_mol - target
        abs(fm) <= max(1.0e-5, abs(target) * 1.0e-10) && break
        if flo * fm <= 0.0
            hi = mid
            fhi = fm
        else
            lo = mid
            flo = fm
        end
    end
    return mid
end

function _phase_eta(P, T, x, m, sigma, epsilon, K, phase)
    grid = vcat(
        collect(10.0 .^ range(-10.0, log10(0.70), length = 420)),
        collect(range(1.0e-4, 0.7399, length = 420))
    )
    sort!(grid)
    unique!(grid)

    vals = Vector{Union{Nothing, Float64}}(undef, length(grid))
    for i in eachindex(grid)
        q = _pressure_eta(grid[i], T, x, m, sigma, epsilon, K)
        vals[i] = q === nothing ? nothing : q.z * R * T * q.rho_mol - P
    end

    roots = Float64[]
    for i in 1:length(grid)-1
        f1, f2 = vals[i], vals[i + 1]
        f1 === nothing && continue
        f2 === nothing && continue
        if f1 == 0.0
            push!(roots, grid[i])
        elseif f1 * f2 < 0.0
            r = _bisect_eta(P, grid[i], grid[i + 1],
                            T, x, m, sigma, epsilon, K)
            r === nothing || push!(roots, r)
        end
    end
    if vals[end] !== nothing && vals[end] == 0.0
        push!(roots, grid[end])
    end

    isempty(roots) && return nothing
    sort!(roots)

    p = lowercase(String(phase))
    if p == "vapor"
        return first(roots)
    elseif p == "liquid"
        return last(roots)
    else
        best = first(roots)
        bestg = Inf
        for r in roots
            rho = _rho_from_eta(r, T, x, m, sigma, epsilon)
            q = _raw(rho, T, x, m, sigma, epsilon, K)
            q === nothing && continue
            g = q.a + q.z - 1.0 - log(q.z)
            if isfinite(g) && g < bestg
                best = r
                bestg = g
            end
        end
        return best
    end
end

function _state_core(T, P, x, m, sigma, epsilon, K, phase)
    eta = _phase_eta(P, T, x, m, sigma, epsilon, K, phase)
    eta === nothing && return nothing
    rho = _rho_from_eta(eta, T, x, m, sigma, epsilon)
    q = _raw(rho, T, x, m, sigma, epsilon, K)
    q === nothing && return nothing
    q.z > 0.0 || return nothing

    hT = max(1.0e-4 * T, 1.0e-5)
    qminus = _raw(rho, T - hT, x, m, sigma, epsilon, K)
    qplus = _raw(rho, T + hT, x, m, sigma, epsilon, K)
    qminus === nothing && return nothing
    qplus === nothing && return nothing
    da_dT = (qplus.a - qminus.a) / (2.0 * hT)

    n = length(x)
    dax = zeros(n)
    for k in 1:n
        h = 1.0e-6 * max(1.0, abs(x[k]))
        xp = copy(x)
        xp[k] += h
        qp = _raw(rho, T, xp, m, sigma, epsilon, K)
        qp === nothing && return nothing
        if x[k] >= h
            xm = copy(x)
            xm[k] -= h
            qm = _raw(rho, T, xm, m, sigma, epsilon, K)
            qm === nothing && return nothing
            dax[k] = (qp.a - qm.a) / (2.0 * h)
        else
            dax[k] = (qp.a - q.a) / h
        end
    end

    sumx_da = dot(x, dax)
    mu_res = q.a + q.z - 1.0 .+ dax .- sumx_da
    lnphi = mu_res .- log(q.z)
    Ares = R * T * q.a
    Hres = R * T * (-T * da_dT + q.z - 1.0)
    Sres = -R * (q.a + T * da_dT)

    return (
        rho_mol_m3 = rho,
        Z = q.z,
        Ares_J_mol = Ares,
        Hres_J_mol = Hres,
        Sres_J_mol_K = Sres,
        lnphi = lnphi,
        phi = exp.(clamp.(lnphi, -700.0, 700.0)),
        eta = eta,
        converged = true
    )
end

function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = Float64(T_K)
    P = Float64(P_Pa)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    isfinite(P) && P > 0.0 || throw(ArgumentError("P_Pa must be positive"))
    ph = _phase_name(phase)
    xx, mm, ss, ee, mw, K = _prepare(x, m, sigma_A, epsilon_K,
                                      molar_mass_g_mol, kij)

    q = _state_core(T, P, xx, mm, ss, ee, K, ph)
    if q === nothing
        n = length(xx)
        return (
            rho_mol_m3 = NaN,
            rho_kg_m3 = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            Hres_J_mol = NaN,
            Sres_J_mol_K = NaN,
            lnphi = fill(NaN, n),
            phi = fill(NaN, n),
            eta = NaN,
            converged = false
        )
    end

    mwbar = dot(xx, mw) / 1000.0
    return merge(q, (rho_kg_m3 = q.rho_mol_m3 * mwbar,))
end

function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = Float64(T_K)
    rho = Float64(rho_mol_m3)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    isfinite(rho) && rho > 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be positive"))

    xx, mm, ss, ee, _, K = _prepare(x, m, sigma_A, epsilon_K,
                                     ones(length(_asvector(x))), kij)
    q = _raw(rho, T, xx, mm, ss, ee, K)
    if q === nothing || !(q.z > 0.0)
        return (
            P_Pa = NaN,
            Z = NaN,
            Ares_J_mol = NaN,
            converged = false
        )
    end

    return (
        P_Pa = q.z * R * T * rho,
        Z = q.z,
        Ares_J_mol = R * T * q.a,
        converged = true
    )
end

function _logistic(v)
    if v >= 0.0
        e = exp(-v)
        return 1.0 / (1.0 + e)
    else
        e = exp(v)
        return e / (1.0 + e)
    end
end

function _bubble_at_pressure(P, T, xL, m, sigma, epsilon, K)
    liquid = _state_core(T, P, xL, m, sigma, epsilon, K, "liquid")
    liquid === nothing && return nothing

    y = copy(xL)
    vapor = nothing
    for _ in 1:45
        vapor = _state_core(T, P, y, m, sigma, epsilon, K, "vapor")
        vapor === nothing && return nothing
        logK = liquid.lnphi .- vapor.lnphi
        weights = xL .* exp.(clamp.(logK, -100.0, 100.0))
        sw = sum(weights)
        sw > 0.0 && isfinite(sw) || return nothing
        ynew = weights ./ sw
        if maximum(abs.(ynew .- y)) < 1.0e-9
            y = ynew
            vapor = _state_core(T, P, y, m, sigma, epsilon, K, "vapor")
            vapor === nothing && return nothing
            logK = liquid.lnphi .- vapor.lnphi
            weights = xL .* exp.(clamp.(logK, -100.0, 100.0))
            return (log(sum(weights)), y, liquid, vapor)
        end
        y = 0.5 .* y .+ 0.5 .* ynew
        y ./= sum(y)
    end

    vapor === nothing && return nothing
    logK = liquid.lnphi .- vapor.lnphi
    weights = xL .* exp.(clamp.(logK, -100.0, 100.0))
    return (log(sum(weights)), y, liquid, vapor)
end

function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = Float64(T_K)
    isfinite(T) && T > 0.0 || throw(ArgumentError("T_K must be positive"))
    xx, mm, ss, ee, _, K = _prepare(x_liquid, m, sigma_A, epsilon_K,
                                     molar_mass_g_mol, kij)
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point currently supports binary mixtures only"))

    logs = collect(range(-1.0, 9.0, length = 72))
    pressures = 10.0 .^ logs
    values = Vector{Union{Nothing, Float64}}(undef, length(pressures))
    for i in eachindex(pressures)
        q = _bubble_at_pressure(pressures[i], T, xx, mm, ss, ee, K)
        values[i] = q === nothing ? nothing : q[1]
    end

    bracket = nothing
    for i in 1:length(pressures)-1
        a, b = values[i], values[i + 1]
        if a !== nothing && b !== nothing && a * b <= 0.0
            bracket = (pressures[i], pressures[i + 1], a, b)
            break
        end
    end

    if bracket === nothing
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    plo, phi, flo, fhi = bracket
    pmid = sqrt(plo * phi)
    for _ in 1:70
        pmid = sqrt(plo * phi)
        qm = _bubble_at_pressure(pmid, T, xx, mm, ss, ee, K)
        qm === nothing && break
        fm = qm[1]
        abs(fm) < 1.0e-8 && break
        if flo * fm <= 0.0
            phi = pmid
            fhi = fm
        else
            plo = pmid
            flo = fm
        end
    end

    result = _bubble_at_pressure(pmid, T, xx, mm, ss, ee, K)
    if result === nothing
        return (
            P_Pa = NaN,
            y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN,
            rho_vapor_mol_m3 = NaN,
            converged = false
        )
    end

    _, y, liquid, vapor = result
    return (
        P_Pa = pmid,
        y_vapor = y,
        rho_liquid_mol_m3 = liquid.rho_mol_m3,
        rho_vapor_mol_m3 = vapor.rho_mol_m3,
        converged = true
    )
end

end