module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = 0.74048
const CS_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1; tuple index is polynomial degree + 1.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

function _positive(value, label)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(values, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector or tuple"))
    result = Float64[v for v in values]
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite values"))
    return result
end

function _composition(values, n)
    x = _vector(values, "composition")
    length(x) == n ||
        throw(DimensionMismatch("composition must have $n entries"))
    all(v -> v >= 0.0, x) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(x)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return x ./ total
end

function _parameters(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter lengths must agree"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("energy parameters must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an $n by $n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = (kk + transpose(kk)) ./ 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    return (m=mm, s=ss, e=ee, k=kk)
end

function _masses(values, n)
    mw = _vector(values, "molar_mass_g_mol")
    length(mw) == n ||
        throw(DimensionMismatch("molar masses must have $n entries"))
    all(v -> v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

# eta = alpha * molar density. Diameters are in angstrom throughout the core.
function _alpha(T, x, p)
    moment = sum(
        x[i] * p.m[i] *
        (p.s[i] * (1.0 - 0.12 * exp(-3.0 * p.e[i] / T)))^3
        for i in eachindex(x)
    )
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * moment
end

"""
Internal analytic Helmholtz and pressure kernel.

rho is mol/m^3. a is Ares/(R*T). Complex arguments are intentionally
supported for temperature and unconstrained composition derivatives.
No composition normalization is performed inside this kernel.
"""
function _core(T, rho, x, p)
    n = length(x)
    d = [
        p.s[i] * (1.0 - 0.12 * exp(-3.0 * p.e[i] / T))
        for i in 1:n
    ]
    q0 = sum(x[i] * p.m[i] for i in 1:n)
    q1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    q2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    q3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)

    rho_number = rho * NUMBER_DENSITY_FACTOR
    prefactor = (pi / 6.0) * rho_number
    eta = prefactor * q3
    zeta2 = prefactor * q2
    u = 1.0 - eta

    # Algebraic form of A.6 with density factors cancelled.
    # This form is analytic and nonsingular at rho = 0.
    ratio12 = q1 * q2 / (q0 * q3)
    ratio222 = q2^3 / (q0 * q3^2)
    ahs = 3.0 * ratio12 * eta / u +
          ratio222 * eta / u^2 +
          (ratio222 - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * ratio12 * eta / u^2 +
          ratio222 * (3.0 * eta^2 - eta^3) / u^3

    ahc = q0 * ahs
    zhc = q0 * zhs

    for i in 1:n
        radius = d[i] / 2.0
        gminus1 = eta / u +
                  3.0 * radius * zeta2 / u^2 +
                  2.0 * radius^2 * zeta2^2 / u^3
        g = 1.0 + gminus1
        rho_dg = eta / u^2 +
                 radius * (
                     3.0 * zeta2 / u^2 +
                     6.0 * zeta2 * eta / u^3
                 ) +
                 radius^2 * (
                     4.0 * zeta2^2 / u^3 +
                     6.0 * zeta2^2 * eta / u^4
                 )
        chain_weight = x[i] * (p.m[i] - 1.0)
        ahc -= chain_weight * log1p(gminus1)
        zhc -= chain_weight * rho_dg / g
    end

    chain1 = (q0 - 1.0) / q0
    chain2 = (q0 - 1.0) * (q0 - 2.0) / q0^2
    I1 = zero(eta + T + q0)
    I2 = zero(I1)
    J1 = zero(I1)
    J2 = zero(I1)
    for j in 7:-1:1
        aj = A0[j] + chain1 * A1[j] + chain2 * A2[j]
        bj = B0[j] + chain1 * B1[j] + chain2 * B2[j]
        I1 = I1 * eta + aj
        I2 = I2 * eta + bj
        # J = derivative of eta*I with respect to eta.
        J1 = J1 * eta + j * aj
        J2 = J2 * eta + j * bj
    end

    cden = 1.0 +
           q0 * (8.0 * eta - 2.0 * eta^2) / u^4 +
           (1.0 - q0) *
           (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
           (u * (2.0 - eta))^2
    C1 = 1.0 / cden
    C2 = -C1^2 * (
        q0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - q0) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u * (2.0 - eta))^3
    )

    mix1 = zero(I1)
    mix2 = zero(I1)
    for i in 1:n, j in 1:n
        sij = (p.s[i] + p.s[j]) / 2.0
        eij_T = sqrt(p.e[i] * p.e[j]) * (1.0 - p.k[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        mix1 += weight * eij_T
        mix2 += weight * eij_T^2
    end

    adisp = -2.0 * pi * rho_number * I1 * mix1 -
            pi * rho_number * q0 * C1 * I2 * mix2
    zdisp = -2.0 * pi * rho_number * J1 * mix1 -
            pi * rho_number * q0 * (C1 * J2 + C2 * eta * I2) * mix2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

# Residual chemical potentials at fixed T,V, divided by R*T.
# Composition derivatives are unconstrained, as in A.33.
function _chemical(T, rho, x, p)
    base = _core(T, rho, x, p)
    n = length(x)
    if n == 1
        return (a=base.a, Z=base.Z, mu=[base.a + base.Z - 1.0])
    end
    ax = zeros(n)
    for i in 1:n
        xc = ComplexF64.(x)
        xc[i] += im * CS_STEP
        ax[i] = imag(_core(T, rho, xc, p).a) / CS_STEP
    end
    weighted = sum(x .* ax)
    mu = [base.a + base.Z - 1.0 + ax[i] - weighted for i in 1:n]
    return (a=base.a, Z=base.Z, mu=mu)
end

# d(eta*Z)/deta. Its sign is the sign of isothermal mechanical stability.
function _eta_slope(T, eta, x, p, alpha)
    c = _core(T, complex(eta, CS_STEP) / alpha, x, p)
    return real(c.Z) + eta * imag(c.Z) / CS_STEP
end

function _bisect(f, lo, hi; maxiter=180)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ErrorException("nonfinite bracket endpoint"))
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ArgumentError("root is not bracketed"))

    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        if hi - lo <= 8.0e-15 * max(abs(mid), 1.0e-300)
            return lo + (hi - lo) / 2.0
        end
    end
    return lo + (hi - lo) / 2.0
end

# Locate spinodals first, so a narrow pressure-root pair need not straddle
# two pressure-grid samples. Only mechanically stable roots are returned.
function _density_roots(T, P, x, p)
    alpha = _alpha(T, x, p)
    target = P * alpha / (R * T)
    slope(eta) = _eta_slope(T, eta, x, p, alpha)
    residual(eta) = eta * _core(T, eta / alpha, x, p).Z - target

    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(1.0e-2), length=90)),
        collect(range(1.0e-2, ETA_MAX, length=801))
    )
    grid = sort!(unique(grid))
    cuts = Float64[0.0]
    previous_eta = grid[1]
    previous_slope = slope(previous_eta)
    for eta in grid[2:end]
        current_slope = slope(eta)
        if isfinite(previous_slope) && isfinite(current_slope)
            if current_slope == 0.0
                push!(cuts, eta)
            elseif previous_slope != 0.0 &&
                   signbit(previous_slope) != signbit(current_slope)
                push!(cuts, _bisect(slope, previous_eta, eta))
            end
        end
        previous_eta = eta
        previous_slope = current_slope
    end
    push!(cuts, ETA_MAX)
    cuts = sort!(unique(cuts))

    roots = Float64[]
    for j in 1:(length(cuts) - 1)
        lo, hi = cuts[j], cuts[j + 1]
        flo, fhi = residual(lo), residual(hi)
        if !(isfinite(flo) && isfinite(fhi))
            continue
        end
        eta = if flo == 0.0
            lo
        elseif fhi == 0.0
            hi
        elseif signbit(flo) != signbit(fhi)
            _bisect(residual, lo, hi)
        else
            continue
        end
        if eta > 0.0 && eta < ETA_MAX && slope(eta) > 0.0
            rho = eta / alpha
            if isempty(roots) ||
               abs(rho - roots[end]) > 1.0e-9 * max(rho, roots[end])
                push!(roots, rho)
            end
        end
    end
    return sort!(roots)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at a specified molar density.
Zero density is allowed and gives P=0, Z=1, Ares=0.
A negative calculated pressure is reported as the EOS result.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    eta = rho * _alpha(T, xx, p)
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below $ETA_MAX"))
    c = _core(T, rho, xx, p)
    P = rho * R * T * c.Z
    A = R * T * c.a
    good = all(isfinite, (P, c.Z, A))
    return (
        P_Pa=P,
        Z=c.Z,
        Ares_J_mol=A,
        converged=good,
        packing_fraction=eta
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "stable", "vapor", or "liquid".
"stable" minimizes molar Gibbs energy among mechanically stable homogeneous
density roots at the supplied composition. It does not perform a phase split.

Sres_J_mol_K is residual entropy at the same T and density, matching the
disclosed public reference table. Sres_TP_J_mol_K additionally supplies
the same-T,P residual entropy of Appendix A.48.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase
)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xx = _composition(x, n)
    mw = _masses(molar_mass_g_mol, n)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xx, p)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root found below the packing limit"))

    rho = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = map(roots) do r
            c = _core(T, r, xx, p)
            c.Z > 0.0 ? c.a + c.Z - 1.0 - log(c.Z) : Inf
        end
        roots[argmin(gibbs)]
    end

    c = _chemical(T, rho, xx, p)
    c.Z > 0.0 ||
        throw(ErrorException("selected density root has nonpositive Z"))
    ht = T * CS_STEP
    aT = imag(_core(complex(T, ht), rho, xx, p).a) / ht

    A = R * T * c.a
    H = R * T * (-T * aT + c.Z - 1.0)
    S = -R * (c.a + T * aT)
    STP = S + R * log(c.Z)
    GTP = R * T * (c.a + c.Z - 1.0 - log(c.Z))
    lnphi = c.mu .- log(c.Z)
    pressure_error = abs(rho * R * T * c.Z - P) / P

    good = all(isfinite, (rho, c.Z, A, H, S, STP, GTP)) &&
           all(isfinite, lnphi) && pressure_error <= 1.0e-7

    return (
        rho_mol_m3=rho,
        rho_kg_m3=rho * sum(xx .* mw) / 1000.0,
        Z=c.Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_TP_J_mol_K=STP,
        Gres_TP_J_mol=GTP,
        lnphi=lnphi,
        converged=good,
        pressure_residual=pressure_error,
        packing_fraction=rho * _alpha(T, xx, p),
        density_root_count=length(roots),
        phase=ph
    )
end

# Both fractions are evaluated without subtraction of nearly equal numbers.
function _binary_composition(logodds)
    if logodds >= 0.0
        t = exp(-logodds)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(logodds)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

# Coexistence variables are log(rhoL), log(rhoV), and (for binaries)
# log(y1/y2). Chemical-potential equality avoids taking log of a negative
# trial pressure during Newton iterations.
function _coexistence_value(w, T, x, p)
    n = length(x)
    length(w) == n + 1 || return nothing
    all(isfinite, w) || return nothing
    abs(w[1]) < 700.0 && abs(w[2]) < 700.0 || return nothing
    n == 2 && abs(w[3]) >= 690.0 && return nothing

    rhoL, rhoV = exp(w[1]), exp(w[2])
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    y = n == 1 ? [1.0] : _binary_composition(w[3])
    etaL = rhoL * _alpha(T, x, p)
    etaV = rhoV * _alpha(T, y, p)
    0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing

    liquid = _chemical(T, rhoL, x, p)
    vapor = _chemical(T, rhoV, y, p)
    if !(all(isfinite, liquid.mu) && all(isfinite, vapor.mu) &&
         isfinite(liquid.Z) && isfinite(vapor.Z))
        return nothing
    end

    residual = zeros(n + 1)
    residual[1] = liquid.Z - (rhoV / rhoL) * vapor.Z
    for i in 1:n
        residual[i + 1] = w[1] - w[2] + log(x[i]) - log(y[i]) +
                          liquid.mu[i] - vapor.mu[i]
    end
    all(isfinite, residual) || return nothing

    return (
        r=residual,
        rhoL=rhoL,
        rhoV=rhoV,
        y=y,
        etaL=etaL,
        etaV=etaV,
        PL=rhoL * R * T * liquid.Z,
        PV=rhoV * R * T * vapor.Z
    )
end

function _acceptable_coexistence(c, T, x, p)
    c === nothing && return false
    c.PL > 0.0 && c.PV > 0.0 || return false
    c.rhoL > c.rhoV * (1.0 + 1.0e-4) || return false
    maxpressure = max(c.PL, c.PV)
    abs(c.PL - c.PV) / maxpressure <= 2.0e-8 || return false
    maximum(abs, c.r[2:end]) <= 2.0e-8 || return false

    aL = _alpha(T, x, p)
    aV = _alpha(T, c.y, p)
    _eta_slope(T, c.etaL, x, p, aL) > 0.0 || return false
    _eta_slope(T, c.etaV, c.y, p, aV) > 0.0 || return false
    return true
end

function _coexistence_newton(w0, T, x, p; maxiter=100)
    w = copy(w0)
    current = _coexistence_value(w, T, x, p)
    current === nothing && return nothing
    nv = length(w)
    limits = nv == 2 ? [1.5, 2.0] : [1.5, 2.0, 3.0]

    for iteration in 0:maxiter
        if _acceptable_coexistence(current, T, x, p)
            return merge(current, (iterations=iteration,))
        end
        iteration == maxiter && break
        J = zeros(nv, nv)
        h = 2.0e-5

        for j in 1:nv
            wp = copy(w)
            wm = copy(w)
            wp[j] += h
            wm[j] -= h
            cp = _coexistence_value(wp, T, x, p)
            cm = _coexistence_value(wm, T, x, p)
            if cp !== nothing && cm !== nothing
                J[:, j] = (cp.r - cm.r) / (2.0 * h)
            elseif cp !== nothing
                J[:, j] = (cp.r - current.r) / h
            elseif cm !== nothing
                J[:, j] = (current.r - cm.r) / h
            else
                return nothing
            end
        end

        step = try
            -(J \ current.r)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        step ./= max(1.0, maximum(abs.(step) ./ limits))
        oldmerit = sum(abs2, current.r)
        accepted = false
        damping = 1.0

        for backtrack in 1:28
            candidate_w = w + damping * step
            candidate = _coexistence_value(candidate_w, T, x, p)
            if candidate !== nothing
                merit = sum(abs2, candidate.r)
                if merit < oldmerit * (1.0 - 1.0e-4 * damping) ||
                   _acceptable_coexistence(candidate, T, x, p)
                    w = candidate_w
                    current = candidate
                    accepted = true
                    break
                end
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Parameter-based initialization: a low-pressure dense root supplies an
# initial liquid chemical potential, from which ideal-vapor fugacities
# estimate the vapor density and composition. Additional packing-fraction
# starts handle mixtures lacking a low-pressure metastable liquid root.
function _solve_bubble(T, x, p)
    alphaL = _alpha(T, x, p)
    seed_etas = Float64[]
    probe_pressure = (R * T / alphaL) * 1.0e-7
    low_roots = _density_roots(T, probe_pressure, x, p)
    if !isempty(low_roots)
        dense_eta = last(low_roots) * alphaL
        if dense_eta > 0.06
            push!(seed_etas, dense_eta)
        end
    end
    append!(seed_etas, [0.45, 0.35, 0.25, 0.55, 0.15, 0.65])
    n = length(x)

    for etaL in seed_etas
        rhoL = etaL / alphaL
        liquid = _chemical(T, rhoL, x, p)
        all(isfinite, liquid.mu) || continue

        logweights = log.(x) .+ log(rhoL) .+ liquid.mu
        largest = maximum(logweights)
        weights = exp.(logweights .- largest)
        total = sum(weights)
        isfinite(total) && total > 0.0 || continue
        y = weights ./ total
        if n == 2
            y = clamp.(y, 1.0e-12, 1.0 - 1.0e-12)
            y ./= sum(y)
        end

        alphaV = _alpha(T, y, p)
        ideal_logrhoV = largest + log(total)
        lower = log(rhoL) - 30.0
        upper = log(min(0.65 * rhoL, 0.16 / alphaV))
        lower < upper || continue
        base_logrhoV = clamp(ideal_logrhoV, lower, upper)

        for factor in (1.0, 0.35, 2.0)
            lv = clamp(
                base_logrhoV + log(factor),
                lower,
                log(min(0.80 * rhoL, 0.24 / alphaV))
            )
            w = n == 1 ?
                [log(rhoL), lv] :
                [log(rhoL), lv, log(y[1]) - log(y[2])]
            candidate = _coexistence_newton(w, T, x, p)
            candidate !== nothing && return candidate
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal non-associating PC-SAFT bubble point. Solves equal pressure and
component chemical potentials with distinct, mechanically stable phases.
Pure fluids and binary composition endpoints are also supported.

A failed search returns converged=false and NaN dimensional outputs.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij
)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)

    active = findall(v -> v > 0.0, x)
    result = if length(active) == 1 && n == 2
        i = active[1]
        pure = (
            m=[p.m[i]], s=[p.s[i]], e=[p.e[i]], k=zeros(1, 1)
        )
        _solve_bubble(T, [1.0], pure)
    else
        _solve_bubble(T, x, p)
    end

    if result === nothing
        return (
            P_Pa=NaN,
            y_vapor=copy(x),
            rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN,
            converged=false,
            message="No distinct mechanically stable coexistence solution converged; the temperature/composition may lie outside the vapor-liquid region."
        )
    end

    y = if length(active) == 1 && n == 2
        copy(x)
    else
        result.y ./ sum(result.y)
    end
    pressure = (result.PL + result.PV) / 2.0
    return (
        P_Pa=pressure,
        y_vapor=y,
        rho_liquid_mol_m3=result.rhoL,
        rho_vapor_mol_m3=result.rhoV,
        converged=true,
        pressure_residual=abs(result.PL - result.PV) / pressure,
        chemical_potential_residual=maximum(abs, result.r[2:end]),
        iterations=result.iterations,
        message="Distinct phases satisfy pressure and chemical-potential equality."
    )
end

end