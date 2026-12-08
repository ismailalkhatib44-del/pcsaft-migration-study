module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R_GAS, AVOGADRO

const R_GAS = 8.31446261815324
const AVOGADRO = 6.02214076e23
const ANGSTROM3_PER_M3 = 1.0e30
const MAX_PACKING_FRACTION = 0.74045

# Rows are the 0, 1, and 2 chain-length coefficients; columns are i = 0:6.
const ACOEF = [
     0.9105631445    0.6361281449    2.6861347891  -26.547362491    97.759208784  -159.59154087    91.297774084;
    -0.3084016918    0.1860531159   -2.5030047259   21.419793629   -65.255885330    83.318680481  -33.746922930;
    -0.0906148351    0.4527842806    0.5962700728   -1.7241829131   -4.1302112531   13.776631870   -8.6728470368
]

const BCOEF = [
     0.7240946941    2.2382791861   -4.0025849485  -21.003576815    26.855641363   206.55133841   -355.60235612;
    -0.5755498075    0.6995095521    3.8925673390  -17.215471648   192.67226447   -161.82646165   -165.20769346;
     0.0976883116   -0.2557574982   -9.1558561530   20.642075974   -38.804430052    93.626774077   -29.666905585
]

function _prepare(T, x, m, sigma, epsilon, kij; P=nothing, molar_mass=nothing)
    isfinite(T) && T > 0.0 ||
        throw(ArgumentError("temperature must be finite and positive"))
    if P !== nothing
        isfinite(P) && P > 0.0 ||
            throw(ArgumentError("pressure must be finite and positive"))
    end

    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(m) == n || throw(DimensionMismatch("m and x must have equal lengths"))
    length(sigma) == n ||
        throw(DimensionMismatch("sigma_A and x must have equal lengths"))
    length(epsilon) == n ||
        throw(DimensionMismatch("epsilon_K and x must have equal lengths"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(epsilon)
    kk = Matrix{Float64}(kij)

    all(isfinite, xx) && all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    all(isfinite, mm) && all(v -> v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers must be finite and positive"))
    all(isfinite, ss) && all(v -> v > 0.0, ss) ||
        throw(ArgumentError("all segment diameters must be finite and positive"))
    all(isfinite, ee) && all(v -> v > 0.0, ee) ||
        throw(ArgumentError("all epsilon/k values must be finite and positive"))
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))

    maximum(abs.(kk .- transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("the diagonal of kij must be zero"))
    end

    mw = nothing
    if molar_mass !== nothing
        length(molar_mass) == n ||
            throw(DimensionMismatch("molar_mass_g_mol and x must have equal lengths"))
        mw = Float64.(molar_mass)
        all(isfinite, mw) && all(v -> v > 0.0, mw) ||
            throw(ArgumentError("all molar masses must be finite and positive"))
    end

    return xx, mm, ss, ee, kk, mw
end

function _raw(T, rho_mol, x, m, sigma, epsilon, kij)
    if !(isfinite(rho_mol) && rho_mol > 0.0)
        return nothing
    end

    ncomp = length(x)
    d = similar(sigma)
    for i in 1:ncomp
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    moments = zeros(Float64, 4)
    for q in 0:3
        value = 0.0
        for i in 1:ncomp
            value += x[i] * m[i] * d[i]^q
        end
        moments[q + 1] = value
    end

    rho_A3 = rho_mol * AVOGADRO / ANGSTROM3_PER_M3
    zeta = (pi / 6.0) .* rho_A3 .* moments
    z0, z1, z2, eta = zeta

    if !(isfinite(eta) && eta > 0.0 && eta < MAX_PACKING_FRACTION)
        return nothing
    end

    om = 1.0 - eta
    z_hs = eta / om +
           3.0 * z1 * z2 / (z0 * om^2) +
           z2^3 * (3.0 - eta) / (z0 * om^3)

    gii = zeros(Float64, ncomp)
    rho_dgii = zeros(Float64, ncomp)
    for i in 1:ncomp
        halfd = d[i] / 2.0
        gii[i] = 1.0 / om +
                 halfd * 3.0 * z2 / om^2 +
                 halfd^2 * 2.0 * z2^2 / om^3
        rho_dgii[i] = eta / om^2 +
                      halfd * (3.0 * z2 / om^2 +
                               6.0 * z2 * eta / om^3) +
                      halfd^2 * (4.0 * z2^2 / om^3 +
                                 6.0 * z2^2 * eta / om^4)
    end

    mbar = sum(x .* m)
    z_hc = mbar * z_hs
    for i in 1:ncomp
        z_hc -= x[i] * (m[i] - 1.0) * rho_dgii[i] / gii[i]
    end

    c1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / om^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (om^2 * (2.0 - eta)^2)
    C1 = 1.0 / c1den

    ai = zeros(Float64, 7)
    bi = zeros(Float64, 7)
    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    for j in 1:7
        ai[j] = ACOEF[1, j] + chain1 * ACOEF[2, j] + chain2 * ACOEF[3, j]
        bi[j] = BCOEF[1, j] + chain1 * BCOEF[2, j] + chain2 * BCOEF[3, j]
    end

    I1 = 0.0
    I2 = 0.0
    detaI1 = 0.0
    detaI2 = 0.0
    for q in 0:6
        I1 += ai[q + 1] * eta^q
        I2 += bi[q + 1] * eta^q
        detaI1 += ai[q + 1] * (q + 1.0) * eta^q
        detaI2 += bi[q + 1] * (q + 1.0) * eta^q
    end

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / om^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (om^3 * (2.0 - eta)^3)
    )

    mean1 = 0.0
    mean2 = 0.0
    for i in 1:ncomp, j in 1:ncomp
        sigmaij = 0.5 * (sigma[i] + sigma[j])
        epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        reduced_epsilon = epsilonij / T
        mean1 += weight * reduced_epsilon
        mean2 += weight * reduced_epsilon^2
    end

    z_disp = -2.0 * pi * rho_A3 * detaI1 * mean1 -
             pi * rho_A3 * mbar *
             (C1 * detaI2 + C2 * eta * I2) * mean2
    Z = 1.0 + z_hc + z_disp

    a_hs = (
        3.0 * z1 * z2 / om +
        z2^3 / (eta * om^2) +
        (z2^3 / eta^2 - z0) * log(om)
    ) / z0

    a_hc = mbar * a_hs
    for i in 1:ncomp
        a_hc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    a_disp = -2.0 * pi * rho_A3 * I1 * mean1 -
             pi * rho_A3 * mbar * C1 * I2 * mean2
    a_res = a_hc + a_disp

    if !(isfinite(a_res) && isfinite(Z))
        return nothing
    end
    return (a=a_res, Z=Z, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    moment3 = 0.0
    for i in eachindex(x)
        di = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        moment3 += x[i] * m[i] * di^3
    end
    rho_A3 = 6.0 * eta / (pi * moment3)
    return rho_A3 * ANGSTROM3_PER_M3 / AVOGADRO
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    raw = _raw(T, rho, x, m, sigma, epsilon, kij)
    raw === nothing && return NaN, rho
    return raw.Z * rho * R_GAS * T, rho
end

function _density_roots(T, target_P, x, m, sigma, epsilon, kij)
    eta_grid = vcat(
        10.0 .^ collect(range(-12.0, -2.0; length=100)),
        collect(range(0.01, 0.7395; length=420))
    )

    roots_eta = Float64[]
    previous_eta = eta_grid[1]
    previous_P, _ = _pressure_at_eta(T, previous_eta, x, m, sigma, epsilon, kij)
    previous_f = previous_P - target_P

    for index in 2:length(eta_grid)
        eta = eta_grid[index]
        pressure, _ = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
        f = pressure - target_P

        if isfinite(previous_f) && isfinite(f)
            if f == 0.0
                push!(roots_eta, eta)
            elseif previous_f == 0.0
                push!(roots_eta, previous_eta)
            elseif (previous_f < 0.0 && f > 0.0) ||
                   (previous_f > 0.0 && f < 0.0)
                lo = previous_eta
                hi = eta
                flo = previous_f
                mid = 0.5 * (lo + hi)
                for _ in 1:100
                    mid = 0.5 * (lo + hi)
                    pmid, _ = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij)
                    fmid = pmid - target_P
                    if !isfinite(fmid)
                        hi = mid
                        continue
                    end
                    if abs(fmid) <= max(1.0e-7, 1.0e-11 * target_P)
                        break
                    end
                    if (flo < 0.0 && fmid > 0.0) ||
                       (flo > 0.0 && fmid < 0.0)
                        hi = mid
                    else
                        lo = mid
                        flo = fmid
                    end
                end
                push!(roots_eta, mid)
            end
        end

        previous_eta = eta
        previous_f = f
    end

    sort!(roots_eta)
    unique_eta = Float64[]
    for eta in roots_eta
        if isempty(unique_eta) ||
           abs(eta - unique_eta[end]) > 1.0e-8 * max(1.0, eta)
            push!(unique_eta, eta)
        end
    end
    return [_rho_from_eta(T, eta, x, m, sigma, epsilon) for eta in unique_eta]
end

function _chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    base_n = copy(x)

    function extensive_reduced_helmholtz(nvec)
        ntotal = sum(nvec)
        if !(isfinite(ntotal) && ntotal > 0.0) || any(v -> v < 0.0, nvec)
            return NaN
        end
        composition = nvec ./ ntotal
        trial_rho = rho * ntotal
        raw = _raw(T, trial_rho, composition, m, sigma, epsilon, kij)
        raw === nothing && return NaN
        return ntotal * raw.a
    end

    base_value = extensive_reduced_helmholtz(base_n)
    mu = zeros(Float64, ncomp)
    for i in 1:ncomp
        if base_n[i] > 1.0e-5
            h = min(1.0e-6, 0.2 * base_n[i])
            plus = copy(base_n)
            minus = copy(base_n)
            plus[i] += h
            minus[i] -= h
            mu[i] = (extensive_reduced_helmholtz(plus) -
                     extensive_reduced_helmholtz(minus)) / (2.0 * h)
        else
            h = 1.0e-6
            plus1 = copy(base_n)
            plus2 = copy(base_n)
            plus1[i] += h
            plus2[i] += 2.0 * h
            mu[i] = (-3.0 * base_value +
                     4.0 * extensive_reduced_helmholtz(plus1) -
                     extensive_reduced_helmholtz(plus2)) / (2.0 * h)
        end
    end
    return mu
end

function _phase_data(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    rho = if phase == :vapor
        first(roots)
    elseif phase == :liquid
        last(roots)
    else
        candidates = Tuple{Float64, Float64}[]
        for r in roots
            raw = _raw(T, r, x, m, sigma, epsilon, kij)
            if raw !== nothing && raw.Z > 0.0
                gres = raw.a + raw.Z - 1.0 - log(raw.Z)
                push!(candidates, (gres, r))
            end
        end
        isempty(candidates) && return nothing
        candidates[argmin(first.(candidates))][2]
    end

    raw = _raw(T, rho, x, m, sigma, epsilon, kij)
    raw === nothing && return nothing
    raw.Z > 0.0 || return nothing
    mu = _chemical_potentials(T, rho, x, m, sigma, epsilon, kij)
    lnphi = mu .- log(raw.Z)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, raw=raw, lnphi=lnphi, root_count=length(roots))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are
kelvin, mol/m^3, pascal, and joule/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    xx, mm, ss, ee, kk, _ =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    isfinite(rho_mol_m3) && rho_mol_m3 > 0.0 ||
        throw(ArgumentError("molar density must be finite and positive"))

    raw = _raw(T_K, Float64(rho_mol_m3), xx, mm, ss, ee, kk)
    if raw === nothing
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end

    pressure = raw.Z * rho_mol_m3 * R_GAS * T_K
    return (
        P_Pa=pressure,
        Z=raw.Z,
        Ares_J_mol=R_GAS * T_K * raw.a,
        converged=isfinite(pressure)
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous one- or two-component state. `phase` is `"stable"`,
`"vapor"`, or `"liquid"`. Density is returned in mol/m^3.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    xx, mm, ss, ee, kk, _ =
        _prepare(T_K, x, m, sigma_A, epsilon_K, kij;
                 P=P_Pa, molar_mass=molar_mass_g_mol)

    phase_name = lowercase(String(phase))
    phase_symbol = if phase_name == "vapor"
        :vapor
    elseif phase_name == "liquid"
        :liquid
    elseif phase_name == "stable"
        :stable
    else
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    end

    data = _phase_data(T_K, P_Pa, xx, mm, ss, ee, kk, phase_symbol)
    if data === nothing
        return (
            rho_mol_m3=NaN,
            Z=NaN,
            Ares_J_mol=NaN,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=fill(NaN, length(xx)),
            converged=false
        )
    end

    rho = data.rho
    raw = data.raw
    step = max(1.0e-6, 1.0e-4 * T_K)
    lower_T = T_K - step
    lower_T > 0.0 || (lower_T = 0.5 * T_K)
    upper_T = T_K + step

    lower = _raw(lower_T, rho, xx, mm, ss, ee, kk)
    upper = _raw(upper_T, rho, xx, mm, ss, ee, kk)
    if lower === nothing || upper === nothing
        return (
            rho_mol_m3=rho,
            Z=raw.Z,
            Ares_J_mol=R_GAS * T_K * raw.a,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=data.lnphi,
            converged=false
        )
    end

    da_dT = (upper.a - lower.a) / (upper_T - lower_T)
    Ares = R_GAS * T_K * raw.a
    Hres = R_GAS * T_K * (-T_K * da_dT + raw.Z - 1.0)
    Sres = -R_GAS * (raw.a + T_K * da_dT)

    ok = all(isfinite, (rho, raw.Z, Ares, Hres, Sres)) &&
         all(isfinite, data.lnphi)
    return (
        rho_mol_m3=rho,
        Z=raw.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=data.lnphi,
        converged=ok
    )
end

function _pure_gdiff(T, P, m, sigma, epsilon)
    x = [1.0]
    mm = [m]
    ss = [sigma]
    ee = [epsilon]
    kk = zeros(1, 1)
    roots = _density_roots(T, P, x, mm, ss, ee, kk)
    length(roots) >= 2 || return nothing

    vapor = _raw(T, first(roots), x, mm, ss, ee, kk)
    liquid = _raw(T, last(roots), x, mm, ss, ee, kk)
    vapor === nothing && return nothing
    liquid === nothing && return nothing
    vapor.Z > 0.0 && liquid.Z > 0.0 || return nothing

    gv = vapor.a + vapor.Z - 1.0 - log(vapor.Z)
    gl = liquid.a + liquid.Z - 1.0 - log(liquid.Z)
    return gl - gv
end

function _pure_psat(T, m, sigma, epsilon)
    pressures = 10.0 .^ collect(range(-4.0, 9.0; length=120))
    previous_P = NaN
    previous_g = NaN
    best_P = NaN
    best_abs_g = Inf

    for P in pressures
        g = _pure_gdiff(T, P, m, sigma, epsilon)
        g === nothing && continue

        if abs(g) < best_abs_g
            best_abs_g = abs(g)
            best_P = P
        end

        if isfinite(previous_g) &&
           ((previous_g < 0.0 && g > 0.0) ||
            (previous_g > 0.0 && g < 0.0) || g == 0.0)
            lo = previous_P
            hi = P
            glo = previous_g
            mid = sqrt(lo * hi)

            for _ in 1:80
                mid = sqrt(lo * hi)
                gm = _pure_gdiff(T, mid, m, sigma, epsilon)
                if gm === nothing
                    mid = 0.5 * (lo + hi)
                    gm = _pure_gdiff(T, mid, m, sigma, epsilon)
                    gm === nothing && break
                end
                abs(gm) < 1.0e-10 && return mid
                if (glo < 0.0 && gm > 0.0) ||
                   (glo > 0.0 && gm < 0.0)
                    hi = mid
                else
                    lo = mid
                    glo = gm
                end
            end
            return mid
        end

        previous_P = P
        previous_g = g
    end

    return best_abs_g < 1.0e-3 ? best_P : NaN
end

_logistic(q) = q >= 0.0 ? 1.0 / (1.0 + exp(-q)) :
                          exp(q) / (1.0 + exp(q))

function _failed_bubble(x)
    return (
        P_Pa=NaN,
        y_vapor=copy(x),
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from equality of component
fugacities. The liquid composition is fixed and the returned vapor composition
is normalized.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    x, mm, ss, ee, kk, _ =
        _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                 molar_mass=molar_mass_g_mol)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))

    # Pure endpoints are useful limits and avoid logarithms of zero.
    if x[1] <= 1.0e-12 || x[2] <= 1.0e-12
        active = x[1] > x[2] ? 1 : 2
        psat = _pure_psat(T_K, mm[active], ss[active], ee[active])
        isfinite(psat) || return _failed_bubble(x)

        px = [1.0]
        pm = [mm[active]]
        ps = [ss[active]]
        pe = [ee[active]]
        pk = zeros(1, 1)
        liquid = _phase_data(T_K, psat, px, pm, ps, pe, pk, :liquid)
        vapor = _phase_data(T_K, psat, px, pm, ps, pe, pk, :vapor)
        (liquid === nothing || vapor === nothing) && return _failed_bubble(x)

        y = active == 1 ? [1.0, 0.0] : [0.0, 1.0]
        return (
            P_Pa=psat,
            y_vapor=y,
            rho_liquid_mol_m3=liquid.rho,
            rho_vapor_mol_m3=vapor.rho,
            converged=true
        )
    end

    psat = [
        _pure_psat(T_K, mm[1], ss[1], ee[1]),
        _pure_psat(T_K, mm[2], ss[2], ee[2])
    ]
    finite_psat = filter(isfinite, psat)
    isempty(finite_psat) && return _failed_bubble(x)

    replacement = exp(sum(log.(finite_psat)) / length(finite_psat))
    for i in 1:2
        isfinite(psat[i]) || (psat[i] = replacement)
    end

    pressure = clamp(sum(x .* psat), 1.0e-4, 1.0e9)
    y = x .* psat
    y ./= sum(y)
    y[1] = clamp(y[1], 1.0e-12, 1.0 - 1.0e-12)
    q = [log(pressure), log(y[1] / (1.0 - y[1]))]

    function residual(qv)
        P = exp(clamp(qv[1], log(1.0e-4), log(1.0e9)))
        y1 = clamp(_logistic(qv[2]), 1.0e-12, 1.0 - 1.0e-12)
        yy = [y1, 1.0 - y1]
        liquid = _phase_data(T_K, P, x, mm, ss, ee, kk, :liquid)
        vapor = _phase_data(T_K, P, yy, mm, ss, ee, kk, :vapor)
        (liquid === nothing || vapor === nothing) && return nothing
        r = [
            log(x[1]) + liquid.lnphi[1] -
                log(yy[1]) - vapor.lnphi[1],
            log(x[2]) + liquid.lnphi[2] -
                log(yy[2]) - vapor.lnphi[2]
        ]
        all(isfinite, r) || return nothing
        return r, liquid, vapor, yy, P
    end

    converged = false
    final_pack = nothing

    for _ in 1:60
        pack = residual(q)
        pack === nothing && break
        r = pack[1]
        norm_r = maximum(abs.(r))
        final_pack = pack
        if norm_r < 2.0e-7
            converged = true
            break
        end

        h = 2.0e-4
        p1 = residual([q[1] + h, q[2]])
        p2 = residual([q[1], q[2] + h])
        used_newton = false

        if p1 !== nothing && p2 !== nothing
            J11 = (p1[1][1] - r[1]) / h
            J21 = (p1[1][2] - r[2]) / h
            J12 = (p2[1][1] - r[1]) / h
            J22 = (p2[1][2] - r[2]) / h
            det = J11 * J22 - J12 * J21

            if isfinite(det) && abs(det) > 1.0e-12
                d1 = (-r[1] * J22 + J12 * r[2]) / det
                d2 = (-J11 * r[2] + r[1] * J21) / det
                d1 = clamp(d1, -2.0, 2.0)
                d2 = clamp(d2, -2.0, 2.0)

                alpha = 1.0
                for _ in 1:12
                    trial_q = [
                        clamp(q[1] + alpha * d1, log(1.0e-4), log(1.0e9)),
                        clamp(q[2] + alpha * d2, -30.0, 30.0)
                    ]
                    trial = residual(trial_q)
                    if trial !== nothing &&
                       maximum(abs.(trial[1])) < norm_r
                        q = trial_q
                        used_newton = true
                        break
                    end
                    alpha *= 0.5
                end
            end
        end

        if !used_newton
            liquid = pack[2]
            vapor = pack[3]
            kval = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0))
            total = sum(x .* kval)
            if !(isfinite(total) && total > 0.0)
                break
            end
            ynew = x .* kval ./ total
            ynew[1] = clamp(ynew[1], 1.0e-12, 1.0 - 1.0e-12)
            q[1] = clamp(q[1] + clamp(log(total), -0.7, 0.7),
                         log(1.0e-4), log(1.0e9))
            q[2] = log(ynew[1] / (1.0 - ynew[1]))
        end
    end

    final_pack = residual(q)
    final_pack === nothing && return _failed_bubble(x)
    r, liquid, vapor, yfinal, Pfinal = final_pack
    converged = converged || maximum(abs.(r)) < 2.0e-7

    # Reject the mathematically trivial one-phase solution.
    separated = liquid.rho > vapor.rho * 1.0001
    converged &= separated

    return (
        P_Pa=Pfinal,
        y_vapor=yfinal ./ sum(yfinal),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=converged
    )
end

end