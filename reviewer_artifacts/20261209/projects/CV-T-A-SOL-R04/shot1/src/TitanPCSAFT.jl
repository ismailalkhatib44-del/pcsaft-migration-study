module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const ETA_MAX = 0.7405

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6;
# columns correspond to the 0, 1, and 2 chain-length coefficients.
const ACOEF = [
     0.9105631445   -0.3084016918   -0.0906148351;
     0.6361281449    0.1860531159    0.4527842806;
     2.6861347891   -2.5030047259    0.5962700728;
   -26.547362491    21.419793629    -1.7241829131;
    97.759208784   -65.255885330    -4.1302112531;
  -159.59154087     83.318680481    13.776631870;
    91.297774084   -33.746922930    -8.6728470368
]

const BCOEF = [
     0.7240946941   -0.5755498075    0.0976883116;
     2.2382791861    0.6995095521   -0.2557574982;
    -4.0025849485    3.8925673390   -9.1558561530;
   -21.003576815   -17.215471648    20.642075974;
    26.855641363   192.67226447    -38.804430052;
   206.55133841   -161.82646165     93.626774077;
  -355.60235612   -165.20769346    -29.666905585
]

# Local dot product avoids requiring LinearAlgebra and keeps the project
# within the Julia Base-only dependency boundary.
function _dot(a, b)
    length(a) == length(b) || throw(DimensionMismatch("dot-product lengths differ"))
    s = 0.0
    @inbounds for i in eachindex(a, b)
        s += a[i] * b[i]
    end
    return s
end

function _vectors(x, m, sigma_A, epsilon_K)
    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma_A))
    ev = Float64.(collect(epsilon_K))
    n = length(xv)

    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mv) == n || throw(DimensionMismatch("m and x must have the same length"))
    length(sv) == n || throw(DimensionMismatch("sigma_A and x must have the same length"))
    length(ev) == n || throw(DimensionMismatch("epsilon_K and x must have the same length"))
    all(isfinite, xv) || throw(ArgumentError("composition must be finite"))
    all(v -> v >= 0.0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    isfinite(sx) && sx > 0.0 || throw(ArgumentError("composition must have a positive sum"))
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must be sum-normalized"))
    xv ./= sx

    all(v -> isfinite(v) && v > 0.0, mv) ||
        throw(ArgumentError("all segment numbers m must be positive"))
    all(v -> isfinite(v) && v > 0.0, sv) ||
        throw(ArgumentError("all segment diameters sigma_A must be positive"))
    all(v -> isfinite(v) && v > 0.0, ev) ||
        throw(ArgumentError("all epsilon_K values must be positive"))
    return xv, mv, sv, ev
end

function _matrix(kij, n)
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be an n by n matrix"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-10 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    return kv
end

function _inputs(T, x, m, sigma_A, epsilon_K, kij)
    Tf = Float64(T)
    isfinite(Tf) && Tf > 0.0 || throw(ArgumentError("temperature must be positive"))
    xv, mv, sv, ev = _vectors(x, m, sigma_A, epsilon_K)
    kv = _matrix(kij, length(xv))
    return Tf, xv, mv, sv, ev, kv
end

function _props(T, rho_mol, x, m, sigma, epsilon, kij)
    ncomp = length(x)
    rho_mol > 0.0 || return nothing

    # Molecular number density in inverse cubic angstrom.
    rho = rho_mol * N_A * 1.0e-30
    d = similar(x)
    for i in eachindex(x)
        d[i] = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
    end

    mbar = _dot(x, m)
    sums = zeros(Float64, 4)
    for i in eachindex(x)
        xm = x[i] * m[i]
        sums[1] += xm
        sums[2] += xm * d[i]
        sums[3] += xm * d[i]^2
        sums[4] += xm * d[i]^3
    end

    zeta = (pi / 6.0) .* rho .* sums
    z0, z1, z2, z3 = zeta
    if !(isfinite(z3) && z3 > 0.0 && z3 < ETA_MAX)
        return nothing
    end

    om = 1.0 - z3
    Zhs = z3 / om +
          3.0 * z1 * z2 / (z0 * om^2) +
          (3.0 - z3) * z2^3 / (z0 * om^3)

    gii = similar(x)
    rhodg = similar(x)
    for i in eachindex(x)
        q = d[i] / 2.0
        gii[i] = 1.0 / om + q * 3.0 * z2 / om^2 +
                 q^2 * 2.0 * z2^2 / om^3
        rhodg[i] = z3 / om^2 +
                   q * (3.0 * z2 / om^2 + 6.0 * z2 * z3 / om^3) +
                   q^2 * (4.0 * z2^2 / om^3 + 6.0 * z2^2 * z3 / om^4)
    end

    Zhc = mbar * Zhs
    for i in eachindex(x)
        Zhc -= x[i] * (m[i] - 1.0) * rhodg[i] / gii[i]
    end

    eta = z3
    C1den = 1.0 +
            mbar * (8.0 * eta - 2.0 * eta^2) / (1.0 - eta)^4 +
            (1.0 - mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            ((1.0 - eta)^2 * (2.0 - eta)^2)
    C1 = 1.0 / C1den

    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / (1.0 - eta)^5 +
        (1.0 - mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        ((1.0 - eta)^3 * (2.0 - eta)^3)
    )

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ai = Vector{Float64}(undef, 7)
    bi = Vector{Float64}(undef, 7)
    for q in 1:7
        ai[q] = ACOEF[q, 1] + f1 * ACOEF[q, 2] + f2 * ACOEF[q, 3]
        bi[q] = BCOEF[q, 1] + f1 * BCOEF[q, 2] + f2 * BCOEF[q, 3]
    end

    I1 = 0.0
    I2 = 0.0
    d_eta_I1 = 0.0
    d_eta_I2 = 0.0
    for q in 1:7
        p = q - 1
        ep = eta^p
        I1 += ai[q] * ep
        I2 += bi[q] * ep
        d_eta_I1 += q * ai[q] * ep
        d_eta_I2 += q * bi[q] * ep
    end

    mix1 = 0.0
    mix2 = 0.0
    for i in 1:ncomp
        for j in 1:ncomp
            sigmaij = 0.5 * (sigma[i] + sigma[j])
            epsilonij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
            pref = x[i] * x[j] * m[i] * m[j] * sigmaij^3
            eT = epsilonij / T
            mix1 += pref * eT
            mix2 += pref * eT^2
        end
    end

    Zdisp = -2.0 * pi * rho * d_eta_I1 * mix1 -
            pi * rho * mbar *
            (C1 * d_eta_I2 + C2 * eta * I2) * mix2
    Z = 1.0 + Zhc + Zdisp

    ahs = (
        3.0 * z1 * z2 / om +
        z2^3 / (z3 * om^2) +
        (z2^3 / z3^2 - z0) * log(om)
    ) / z0

    ahc = mbar * ahs
    for i in eachindex(x)
        ahc -= x[i] * (m[i] - 1.0) * log(gii[i])
    end

    adisp = -2.0 * pi * rho * I1 * mix1 -
            pi * rho * mbar * C1 * I2 * mix2
    ares = ahc + adisp
    P = Z * R * T * rho_mol

    if !(isfinite(P) && isfinite(Z) && isfinite(ares))
        return nothing
    end
    return (P=P, Z=Z, ares=ares, eta=eta)
end

function _rho_from_eta(T, eta, x, m, sigma, epsilon)
    s3 = 0.0
    for i in eachindex(x)
        di = sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
        s3 += x[i] * m[i] * di^3
    end
    number_A3 = 6.0 * eta / (pi * s3)
    return number_A3 * 1.0e30 / N_A
end

function _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij)
    rho = _rho_from_eta(T, eta, x, m, sigma, epsilon)
    pr = _props(T, rho, x, m, sigma, epsilon, kij)
    return pr === nothing ? NaN : pr.P
end

function _bisect_eta(T, target, lo, hi, x, m, sigma, epsilon, kij)
    flo = _pressure_at_eta(T, lo, x, m, sigma, epsilon, kij) - target
    fhi = _pressure_at_eta(T, hi, x, m, sigma, epsilon, kij) - target
    isfinite(flo) && isfinite(fhi) || return NaN

    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = _pressure_at_eta(T, mid, x, m, sigma, epsilon, kij) - target
        isfinite(fm) || return NaN
        if abs(fm) <= max(1.0e-7 * target, 1.0e-4) ||
           abs(hi - lo) <= 2.0e-13 * max(mid, 1.0e-12)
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

function _density_roots(T, target, x, m, sigma, epsilon, kij)
    nodes = Float64[]
    for q in range(-12.0, -3.0; length=70)
        push!(nodes, 10.0^q)
    end
    for eta in range(0.001; stop=ETA_MAX - 1.0e-7, length=720)
        push!(nodes, eta)
    end
    sort!(nodes)
    unique!(nodes)

    roots = Float64[]
    prev_eta = nodes[1]
    prev_f = _pressure_at_eta(T, prev_eta, x, m, sigma, epsilon, kij) - target

    for idx in 2:length(nodes)
        eta = nodes[idx]
        f = _pressure_at_eta(T, eta, x, m, sigma, epsilon, kij) - target
        if isfinite(prev_f) && isfinite(f)
            if f == 0.0
                push!(roots, _rho_from_eta(T, eta, x, m, sigma, epsilon))
            elseif signbit(f) != signbit(prev_f)
                eroot = _bisect_eta(
                    T, target, prev_eta, eta, x, m, sigma, epsilon, kij
                )
                if isfinite(eroot)
                    rho = _rho_from_eta(T, eroot, x, m, sigma, epsilon)
                    if isempty(roots) || abs(rho - roots[end]) > 1.0e-7 * max(rho, 1.0)
                        push!(roots, rho)
                    end
                end
            end
        end
        prev_eta = eta
        prev_f = f
    end
    sort!(roots)
    return roots
end

function _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    roots = _density_roots(T, P, x, m, sigma, epsilon, kij)
    isempty(roots) && return nothing

    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    best_rho = first(roots)
    best_g = Inf
    for rho in roots
        pr = _props(T, rho, x, m, sigma, epsilon, kij)
        pr === nothing && continue
        # Terms omitted from this root criterion are independent of
        # density at fixed temperature, pressure, and composition.
        gcriterion = pr.ares + pr.Z + log(rho)
        if gcriterion < best_g
            best_g = gcriterion
            best_rho = rho
        end
    end
    return best_rho
end

function _total_residual_helmholtz(
    T, rho_reference, nvec, m, sigma, epsilon, kij
)
    ntotal = sum(nvec)
    ntotal > 0.0 || return NaN
    composition = nvec ./ ntotal
    # The reference state is one mole in volume 1/rho_reference.
    rho = ntotal * rho_reference
    pr = _props(T, rho, composition, m, sigma, epsilon, kij)
    pr === nothing && return NaN
    return ntotal * pr.ares
end

function _lnphi(T, rho, x, m, sigma, epsilon, kij, Z)
    ncomp = length(x)
    lnphi = Vector{Float64}(undef, ncomp)
    n0 = copy(x)
    F0 = _total_residual_helmholtz(T, rho, n0, m, sigma, epsilon, kij)
    h = 1.0e-6

    for k in 1:ncomp
        if n0[k] > 2.0h
            np = copy(n0)
            nm = copy(n0)
            np[k] += h
            nm[k] -= h
            Fp = _total_residual_helmholtz(T, rho, np, m, sigma, epsilon, kij)
            Fm = _total_residual_helmholtz(T, rho, nm, m, sigma, epsilon, kij)
            mu_res_RT = (Fp - Fm) / (2.0h)
        else
            n1 = copy(n0)
            n2 = copy(n0)
            n1[k] += h
            n2[k] += 2.0h
            F1 = _total_residual_helmholtz(T, rho, n1, m, sigma, epsilon, kij)
            F2 = _total_residual_helmholtz(T, rho, n2, m, sigma, epsilon, kij)
            mu_res_RT = (-3.0 * F0 + 4.0 * F1 - F2) / (2.0h)
        end
        lnphi[k] = mu_res_RT - log(Z)
    end
    return lnphi
end

function _phase_basic(T, P, x, m, sigma, epsilon, kij, phase)
    rho = _select_density(T, P, x, m, sigma, epsilon, kij, phase)
    rho === nothing && return nothing
    pr = _props(T, rho, x, m, sigma, epsilon, kij)
    pr === nothing && return nothing
    pr.Z > 0.0 || return nothing
    lp = _lnphi(T, rho, x, m, sigma, epsilon, kij, pr.Z)
    all(isfinite, lp) || return nothing
    return (rho=rho, Z=pr.Z, ares=pr.ares, lnphi=lp)
end

function _failed_state(n)
    return (
        rho_mol_m3=NaN,
        molar_density_mol_m3=NaN,
        rho_kg_m3=NaN,
        mass_density_kg_m3=NaN,
        Z=NaN,
        Ares_J_mol=NaN,
        Hres_J_mol=NaN,
        Sres_J_mol_K=NaN,
        lnphi=fill(NaN, n),
        phi=fill(NaN, n),
        converged=false
    )
end

function _state_result(T, P, x, m, sigma, epsilon, molar_mass, kij, phase)
    basic = _phase_basic(T, P, x, m, sigma, epsilon, kij, phase)
    basic === nothing && return _failed_state(length(x))

    rho = basic.rho
    pr = _props(T, rho, x, m, sigma, epsilon, kij)
    dt = max(1.0e-3, 1.0e-4 * T)
    pm = _props(T - dt, rho, x, m, sigma, epsilon, kij)
    pp = _props(T + dt, rho, x, m, sigma, epsilon, kij)

    mass_density = rho * _dot(x, molar_mass) / 1000.0
    if pm === nothing || pp === nothing
        return (
            rho_mol_m3=rho,
            molar_density_mol_m3=rho,
            rho_kg_m3=mass_density,
            mass_density_kg_m3=mass_density,
            Z=pr.Z,
            Ares_J_mol=R * T * pr.ares,
            Hres_J_mol=NaN,
            Sres_J_mol_K=NaN,
            lnphi=basic.lnphi,
            phi=exp.(basic.lnphi),
            converged=false
        )
    end

    da_dT = (pp.ares - pm.ares) / (2.0 * dt)
    Ares = R * T * pr.ares
    Hres = R * T * (-T * da_dT + pr.Z - 1.0)
    # Residual entropy relative to the ideal gas at the same T and density.
    Sres = -R * (pr.ares + T * da_dT)
    pressure_error = abs(pr.P - P) / max(P, 1.0)

    return (
        rho_mol_m3=rho,
        molar_density_mol_m3=rho,
        rho_kg_m3=mass_density,
        mass_density_kg_m3=mass_density,
        Z=pr.Z,
        Ares_J_mol=Ares,
        Hres_J_mol=Hres,
        Sres_J_mol_K=Sres,
        lnphi=basic.lnphi,
        phi=exp.(basic.lnphi),
        converged=all(isfinite, (rho, pr.Z, Ares, Hres, Sres)) &&
                  pressure_error < 1.0e-6
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed temperature and molar density.
External units are K, mol/m³, Pa, and J/mol; `sigma_A` is in angstrom.
"""
function evaluate_pressure(
    T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij
)
    T, xv, mv, sv, ev, kv = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho > 0.0 || throw(ArgumentError("molar density must be positive"))

    pr = _props(T, rho, xv, mv, sv, ev, kv)
    if pr === nothing
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false)
    end
    return (
        P_Pa=pr.P,
        Z=pr.Z,
        Ares_J_mol=R * T * pr.ares,
        converged=all(isfinite, (pr.P, pr.Z, pr.ares))
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is `"stable"`, `"vapor"`, or
`"liquid"`. Molar masses are in g/mol.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij, phase
)
    T, xv, mv, sv, ev, kv = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = Float64(P_Pa)
    isfinite(P) && P > 0.0 || throw(ArgumentError("pressure must be positive"))

    mm = Float64.(collect(molar_mass_g_mol))
    length(mm) == length(xv) ||
        throw(DimensionMismatch("molar_mass_g_mol and x must have the same length"))
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("all molar masses must be positive"))

    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return _state_result(T, P, xv, mv, sv, ev, mm, kv, ph)
end

function _bubble_objective(T, P, x, m, sigma, epsilon, kij, yinitial)
    liquid = _phase_basic(T, P, x, m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing

    y = clamp.(copy(yinitial), 1.0e-14, 1.0)
    y ./= sum(y)
    converged_y = false

    for _ in 1:100
        vapor = _phase_basic(T, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing
        liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing

        logK = clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0)
        K = exp.(logK)
        S = _dot(x, K)
        isfinite(S) && S > 0.0 || return nothing
        target = x .* K ./ S
        change = maximum(abs.(target .- y))
        y .= 0.45 .* y .+ 0.55 .* target
        y ./= sum(y)
        if change < 2.0e-10
            y .= target
            converged_y = true
            break
        end
    end

    vapor = _phase_basic(T, P, y, m, sigma, epsilon, kij, "vapor")
    vapor === nothing && return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-5) || return nothing
    K = exp.(clamp.(liquid.lnphi .- vapor.lnphi, -50.0, 50.0))
    S = _dot(x, K)
    target = x .* K ./ S
    final_change = maximum(abs.(target .- y))
    y .= target
    y ./= sum(y)

    return (
        value=log(S),
        y=y,
        rhoL=liquid.rho,
        rhoV=vapor.rho,
        inner_converged=converged_y || final_change < 1.0e-7
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point by enforcing equality of
component fugacities in distinct liquid and vapor density roots.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K,
    molar_mass_g_mol, kij
)
    T, x, mv, sv, ev, kv =
        _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires exactly two components"))

    mm = Float64.(collect(molar_mass_g_mol))
    length(mm) == 2 || throw(DimensionMismatch("two molar masses are required"))
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("all molar masses must be positive"))

    # A volatility-biased but fully parameterized initial vapor estimate.
    weights = x .* exp.(-5.0 .* ev ./ T)
    ycarry = sum(weights) > 0.0 ? weights ./ sum(weights) : copy(x)

    bracket_found = false
    logP_lo = NaN
    logP_hi = NaN
    f_lo = NaN
    f_hi = NaN
    y_lo = copy(ycarry)
    y_hi = copy(ycarry)
    previous = nothing
    previous_logP = NaN

    # Bracket a physical two-root solution over a broad pressure range.
    for logP in range(log(10.0); stop=log(1.0e9), length=130)
        P = exp(logP)
        obj = _bubble_objective(T, P, x, mv, sv, ev, kv, ycarry)
        obj === nothing && continue
        ycarry = obj.y

        if previous !== nothing && signbit(obj.value) != signbit(previous.value)
            logP_lo = previous_logP
            logP_hi = logP
            f_lo = previous.value
            f_hi = obj.value
            y_lo = previous.y
            y_hi = obj.y
            bracket_found = true
            break
        end
        previous = obj
        previous_logP = logP
    end

    if !bracket_found
        return (
            P_Pa=NaN,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    best = nothing
    for _ in 1:80
        logP_mid = 0.5 * (logP_lo + logP_hi)
        Pmid = exp(logP_mid)
        yguess = 0.5 .* (y_lo .+ y_hi)
        yguess ./= sum(yguess)
        obj = _bubble_objective(T, Pmid, x, mv, sv, ev, kv, yguess)
        obj === nothing && break
        best = obj

        if abs(obj.value) < 2.0e-10 || abs(logP_hi - logP_lo) < 2.0e-10
            logP_lo = logP_mid
            logP_hi = logP_mid
            break
        elseif signbit(obj.value) == signbit(f_lo)
            logP_lo = logP_mid
            f_lo = obj.value
            y_lo = obj.y
        else
            logP_hi = logP_mid
            f_hi = obj.value
            y_hi = obj.y
        end
    end

    Pfinal = exp(0.5 * (logP_lo + logP_hi))
    yguess = best === nothing ? 0.5 .* (y_lo .+ y_hi) : best.y
    yguess ./= sum(yguess)
    final = _bubble_objective(T, Pfinal, x, mv, sv, ev, kv, yguess)

    if final === nothing
        return (
            P_Pa=Pfinal,
            y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false
        )
    end

    y = final.y ./ sum(final.y)
    ok = final.inner_converged &&
         abs(final.value) < 2.0e-7 &&
         all(v -> isfinite(v) && v >= 0.0, y) &&
         final.rhoL > final.rhoV > 0.0

    return (
        P_Pa=Pfinal,
        y_vapor=y,
        rho_liquid_mol_m3=final.rhoL,
        rho_vapor_mol_m3=final.rhoV,
        converged=ok
    )
end

end