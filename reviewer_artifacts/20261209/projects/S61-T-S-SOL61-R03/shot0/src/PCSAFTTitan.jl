module PCSAFTTitan

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const MOL_TO_A3 = N_A * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)

# Gross and Sadowski (2001), Table 1. Tuple entries correspond to i = 0:6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891,
            -26.547362491, 97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259,
            21.419793629, -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728,
            -1.7241829131, -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485,
            -21.003576815, 26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390,
            -17.215471648, 192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530,
            20.642075974, -38.804430052, 93.626774077, -29.666905585)

const ETA_GRID = sort!(unique!(vcat(
    [0.0],
    10.0 .^ collect(range(-14.0, -2.0; length=101)),
    collect(range(0.0, ETA_MAX; length=1001))
)))

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    return (x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _mass_vector(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar masses have incorrect dimensions"))
    all(v -> v > 0, mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

# This internal constructor intentionally permits independent, unnormalized
# complex composition perturbations. Public inputs are checked by _inputs.
function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in 1:n]
    s0 = zero(T + x[1])
    s1 = zero(s0)
    s2 = zero(s0)
    s3 = zero(s0)
    for i in 1:n
        xm = x[i] * m[i]
        s0 += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    S1 = zero(s0)
    S2 = zero(s0)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij_T = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        S1 += weight * eij_T
        S2 += weight * eij_T^2
    end
    rhofactor = 6 / (pi * s3 * MOL_TO_A3)
    return (T=T, x=x, m=m, sigma=sigma, epsilon=epsilon, kij=kij,
            d=d, s0=s0, s1=s1, s2=s2, s3=s3,
            aa=aa, bb=bb, S1=S1, S2=S2,
            rhofactor=rhofactor, pfactor=R * T * rhofactor)
end

function _context(T, input)
    return _context(T, input.x, input.m, input.sigma, input.epsilon, input.kij)
end

# Simultaneously evaluate I(eta) and d[eta I(eta)]/deta by Horner's rule.
function _polynomial(coefficients, eta)
    value = coefficients[7]
    derivative_eta_I = 7 * coefficients[7]
    for i in 6:-1:1
        value = value * eta + coefficients[i]
        derivative_eta_I = derivative_eta_I * eta + i * coefficients[i]
    end
    return value, derivative_eta_I
end

# nden is molecular number density in angstrom^-3.
# Moment ratios remove apparent zero-density singularities in equation A.6.
function _core(ctx, nden)
    c = (pi / 6) * nden
    eta = c * ctx.s3
    q = 1 - eta
    z2 = c * ctx.s2
    ahs = 3 * c * ctx.s1 * ctx.s2 / (ctx.s0 * q) +
          c * ctx.s2^3 / (ctx.s0 * ctx.s3 * q^2) +
          (ctx.s2^3 / (ctx.s0 * ctx.s3^2) - 1) * log1p(-eta)
    zhs = eta / q +
          3 * c * ctx.s1 * ctx.s2 / (ctx.s0 * q^2) +
          c^2 * (3 - eta) * ctx.s2^3 / (ctx.s0 * q^3)

    ahc = ctx.s0 * ahs
    zhc = ctx.s0 * zhs
    for i in eachindex(ctx.x)
        h = ctx.d[i] / 2
        gminus = eta / q + h * 3 * z2 / q^2 + h^2 * 2 * z2^2 / q^3
        g = 1 + gminus
        rho_dg = eta / q^2 +
                 h * (3 * z2 / q^2 + 6 * z2 * eta / q^3) +
                 h^2 * (4 * z2^2 / q^3 + 6 * z2^2 * eta / q^4)
        chainweight = ctx.x[i] * (ctx.m[i] - 1)
        ahc -= chainweight * log1p(gminus)
        zhc -= chainweight * rho_dg / g
    end

    I1, J1 = _polynomial(ctx.aa, eta)
    I2, J2 = _polynomial(ctx.bb, eta)
    U = (8 * eta - 2 * eta^2) / q^4
    V = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q^2 * (2 - eta)^2)
    C1 = 1 / (1 + ctx.s0 * U + (1 - ctx.s0) * V)
    C2 = -C1^2 * (
        ctx.s0 * (-4 * eta^2 + 20 * eta + 8) / q^5 +
        (1 - ctx.s0) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (q^3 * (2 - eta)^3)
    )
    adisp = -2 * pi * nden * I1 * ctx.S1 -
             pi * nden * ctx.s0 * C1 * I2 * ctx.S2
    zdisp = -2 * pi * nden * J1 * ctx.S1 -
             pi * nden * ctx.s0 * (C1 * J2 + C2 * eta * I2) * ctx.S2

    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta,
            a_hc=ahc, a_disp=adisp, Z_hc=zhc, Z_disp=zdisp)
end

_at_eta(ctx, eta) = _core(ctx, (6 / pi) * eta / ctx.s3)
_pressure_eta(ctx, eta) = ctx.pfactor * eta * _at_eta(ctx, eta).Z

function _pressure_derivative_eta(ctx, eta)
    h = 1e-20
    return imag(_pressure_eta(ctx, complex(eta, h))) / h
end

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0 && return lo
    fhi == 0 && return hi
    for _ in 1:90
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm == 0 || hi - lo <= 2e-14 || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

function _minimum_on_interval(f, lo, hi)
    ratio = (sqrt(5.0) - 1) / 2
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for _ in 1:65
        if fa < fb
            hi = b
            b, fb = a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo = a
            a, fa = b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? (a, fa) : (b, fb)
end

# Partition the isotherm at its spinodals. Refining positive local minima
# of dP/deta also resolves narrow, nearly critical spinodal pairs.
function _spinodals(ctx)
    f = eta -> _pressure_derivative_eta(ctx, eta)
    values = [f(e) for e in ETA_GRID]
    result = Float64[]
    for i in 1:(length(ETA_GRID) - 1)
        fl, fh = values[i], values[i + 1]
        if isfinite(fl) && isfinite(fh)
            if fl == 0
                push!(result, ETA_GRID[i])
            elseif signbit(fl) != signbit(fh)
                push!(result, _bisect_zero(f, ETA_GRID[i], ETA_GRID[i + 1]))
            end
        end
    end
    for i in 2:(length(ETA_GRID) - 1)
        left, center, right = values[i - 1], values[i], values[i + 1]
        if all(isfinite, (left, center, right)) &&
           center > 0 && center < left && center < right
            emin, fmin = _minimum_on_interval(f, ETA_GRID[i - 1], ETA_GRID[i + 1])
            if isfinite(fmin) && fmin < 0
                push!(result, _bisect_zero(f, ETA_GRID[i - 1], emin))
                push!(result, _bisect_zero(f, emin, ETA_GRID[i + 1]))
            end
        end
    end
    sort!(result)
    clean = Float64[]
    for e in result
        if 0 < e < ETA_MAX && (isempty(clean) || abs(e - clean[end]) > 1e-12)
            push!(clean, e)
        end
    end
    return clean
end

function _pressure_root(ctx, P, lo, hi)
    flo = _pressure_eta(ctx, lo) - P
    fhi = _pressure_eta(ctx, hi) - P
    flo == 0 && return lo
    fhi == 0 && return hi
    isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi) ||
        return nothing
    eta = lo == 0 ? clamp(P / ctx.pfactor, lo, hi) : (lo + hi) / 2
    if eta == lo || eta == hi
        eta = (lo + hi) / 2
    end
    for _ in 1:180
        pressure = _pressure_eta(ctx, eta)
        f = pressure - P
        isfinite(f) || return nothing
        abs(f) <= 1e-11 * P && return eta
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
        end
        if hi - lo <= 16 * eps(Float64) * max(abs(eta), 1e-300)
            return (lo + hi) / 2
        end
        slope = _pressure_derivative_eta(ctx, eta)
        trial = eta - f / slope
        if !isfinite(trial) || trial <= lo || trial >= hi ||
           abs(trial - eta) > 0.75 * (hi - lo)
            trial = (lo + hi) / 2
        end
        trial == eta && return eta
        eta = trial
    end
    return nothing
end

function _density_roots(ctx, P, spinodals=_spinodals(ctx))
    bounds = vcat([0.0], spinodals, [ETA_MAX])
    result = Float64[]
    for i in 1:(length(bounds) - 1)
        root = _pressure_root(ctx, P, bounds[i], bounds[i + 1])
        root === nothing && continue
        slope = _pressure_derivative_eta(ctx, root)
        if root > 0 && isfinite(slope) && slope > 0
            calculated = _pressure_eta(ctx, root)
            roundoff = 256 * eps(Float64) * abs(ctx.pfactor) * max(root, 1e-14)
            if isfinite(calculated) &&
               abs(calculated - P) <= max(2e-8 * P, roundoff)
                if isempty(result) ||
                   abs(root - result[end]) > 1e-10 * max(root, result[end], 1e-12)
                    push!(result, root)
                end
            end
        end
    end
    return result
end

function _gibbs_reduced(ctx, eta, P)
    rho = ctx.rhofactor * eta
    Z = P / (rho * R * ctx.T)
    return _at_eta(ctx, eta).a + Z - 1 - log(Z)
end

# Differentiation of A.4 and A.10 automatically retains the explicit
# -(m_k-1) log(g_kk) term missing from the printed equation A.35.
function _chemical_potential(ctx, nden, Z)
    derivatives = zeros(length(ctx.x))
    h = 1e-20
    for i in eachindex(ctx.x)
        xc = ComplexF64.(ctx.x)
        xc[i] += complex(0.0, h)
        perturbed = _context(ctx.T, xc, ctx.m, ctx.sigma, ctx.epsilon, ctx.kij)
        derivatives[i] = imag(_core(perturbed, nden).a) / h
    end
    weighted = sum(ctx.x .* derivatives)
    a = _core(ctx, nden).a
    return a .+ (Z - 1) .+ derivatives .- weighted
end

function _temperature_derivative(ctx, nden)
    h = 1e-20 * max(ctx.T, 1.0)
    perturbed = _context(complex(ctx.T, h), ctx.x, ctx.m,
                         ctx.sigma, ctx.epsilon, ctx.kij)
    return imag(_core(perturbed, nden).a) / h
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT isotherm at fixed molar
density. Returns pressure in Pa, total Z, and residual Helmholtz energy
in J/mol. Zero density is supported as the exact ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    input = _inputs(x, m, sigma_A, epsilon_K, kij)
    ctx = _context(T, input)
    eta = rho * MOL_TO_A3 * (pi / 6) * ctx.s3
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical domain"))
    q = _core(ctx, rho * MOL_TO_A3)
    P = rho * R * T * q.Z
    all(isfinite, (P, q.Z, q.a)) ||
        throw(ConvergenceError("nonfinite PC-SAFT pressure evaluation"))
    return (P_Pa=P, Z=q.Z, Ares_J_mol=R * T * q.a,
            eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous state. phase is "stable", "vapor", or "liquid".
Vapor/liquid select the smallest/largest mechanically stable density.
Stable selects the minimum molar Gibbs energy at the supplied composition.

Sres_J_mol_K uses the public reference convention: ideal gas at the same
temperature and density. Sres_PT_J_mol_K additionally provides the residual
entropy relative to ideal gas at the same temperature and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    input = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _mass_vector(molar_mass_g_mol, length(input.x))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    requested = lowercase(String(phase))
    requested in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ctx = _context(T, input)
    roots = _density_roots(ctx, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root within the packing domain"))
    eta = if requested == "vapor"
        first(roots)
    elseif requested == "liquid"
        last(roots)
    else
        gibbs = [_gibbs_reduced(ctx, e, P) for e in roots]
        roots[argmin(gibbs)]
    end
    rho = ctx.rhofactor * eta
    nden = rho * MOL_TO_A3
    q = _core(ctx, nden)
    # Enforce pressure closure at the solved root. This also avoids loss of
    # relative accuracy in Z for a liquid at extremely small positive pressure.
    Z = P / (rho * R * T)
    mu = _chemical_potential(ctx, nden, Z)
    lnphi = mu .- log(Z)
    aT = _temperature_derivative(ctx, nden)
    Ares = R * T * q.a
    Hres = R * T * (-T * aT + Z - 1)
    Sres_rho = R * (-q.a - T * aT)
    Sres_PT = Sres_rho + R * log(Z)
    all(isfinite, (rho, Z, Ares, Hres, Sres_rho, Sres_PT)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite state properties"))
    return (
        T_K=T, P_Pa=P, rho_mol_m3=rho,
        rho_kg_m3=rho * sum(input.x .* masses) / 1000,
        Z=Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
        Sres_J_mol_K=Sres_rho, Sres_PT_J_mol_K=Sres_PT,
        Gres_J_mol=R * T * (q.a + Z - 1 - log(Z)),
        lnphi=lnphi, mu_res_over_RT=mu, eta=eta,
        pressure_residual_Pa=rho * R * T * q.Z - P,
        density_roots_mol_m3=ctx.rhofactor .* roots,
        phase=requested, converged=true
    )
end

function _saturation_difference(ctx, P, spinodals)
    roots = _density_roots(ctx, P, spinodals)
    length(roots) >= 2 || return nothing
    lo, hi = first(roots), last(roots)
    ctx.rhofactor * hi > ctx.rhofactor * lo * 1.001 || return nothing
    difference = _gibbs_reduced(ctx, hi, P) - _gibbs_reduced(ctx, lo, P)
    isfinite(difference) || return nothing
    return (difference=difference, etaL=hi, etaV=lo)
end

# Pure-fluid saturation, also valid for binary endpoint compositions.
function _saturation(ctx)
    spinodals = _spinodals(ctx)
    length(spinodals) >= 2 || return nothing
    pmax = _pressure_eta(ctx, first(spinodals))
    pmin = _pressure_eta(ctx, last(spinodals))
    isfinite(pmax) && isfinite(pmin) && pmax > 0 || return nothing
    lower = pmin > 0 ? pmin * (1 + 1e-9) : pmax * 1e-16
    upper = pmax * (1 - 1e-9)
    0 < lower < upper || return nothing
    l, h = log(lower), log(upper)
    el = _saturation_difference(ctx, exp(l), spinodals)
    eh = _saturation_difference(ctx, exp(h), spinodals)
    if el === nothing || eh === nothing ||
       signbit(el.difference) == signbit(eh.difference)
        previous = nothing
        found = false
        for u in range(l, h; length=81)
            e = _saturation_difference(ctx, exp(u), spinodals)
            if e !== nothing
                if previous !== nothing &&
                   signbit(e.difference) != signbit(previous.e.difference)
                    l, el = previous.u, previous.e
                    h, eh = u, e
                    found = true
                    break
                end
                previous = (u=u, e=e)
            end
        end
        found || return nothing
    end
    for _ in 1:100
        u = (l + h) / 2
        e = _saturation_difference(ctx, exp(u), spinodals)
        e === nothing && return nothing
        if abs(e.difference) < 1e-10 || h - l < 1e-10
            return (P=exp(u), etaL=e.etaL, etaV=e.etaV)
        end
        if signbit(e.difference) == signbit(el.difference)
            l, el = u, e
        else
            h, eh = u, e
        end
    end
    return nothing
end

function _binary_fractions(logit)
    if logit >= 0
        t = exp(-logit)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(logit)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

# Two fugacity equalities with logarithmic pressure and vapor composition.
function _bubble_evaluation(ctxL, spinL, variables)
    u, v = variables
    P = exp(u)
    isfinite(P) && P > 0 || return nothing
    y = _binary_fractions(v)
    all(t -> isfinite(t) && t > 0, y) || return nothing
    ctxV = _context(ctxL.T, y, ctxL.m, ctxL.sigma, ctxL.epsilon, ctxL.kij)
    rootsL = _density_roots(ctxL, P, spinL)
    isempty(rootsL) && return nothing
    rootsV = _density_roots(ctxV, P)
    isempty(rootsV) && return nothing
    etaL, etaV = last(rootsL), first(rootsV)
    rhoL, rhoV = ctxL.rhofactor * etaL, ctxV.rhofactor * etaV
    # The equal-composition, equal-density solution is not a bubble point.
    rhoL > 1.001 * rhoV || return nothing
    ZL = P / (rhoL * R * ctxL.T)
    ZV = P / (rhoV * R * ctxL.T)
    muL = _chemical_potential(ctxL, rhoL * MOL_TO_A3, ZL)
    muV = _chemical_potential(ctxV, rhoV * MOL_TO_A3, ZV)
    F = log.(ctxL.x) .+ muL .- log(ZL) .-
        log.(y) .- muV .+ log(ZV)
    all(isfinite, F) || return nothing
    return (F=F, P=P, y=y, rhoL=rhoL, rhoV=rhoV, etaL=etaL, etaV=etaV)
end

# Damped Newton with bounded steps and one-sided differences at domain edges.
function _newton(evaluate, initial, step_limits; tolerance=2e-8, maxiter=70)
    variables = copy(initial)
    current = evaluate(variables)
    current === nothing && return nothing
    n = length(variables)
    for iteration in 1:maxiter
        residual = maximum(abs.(current.F))
        residual <= tolerance &&
            return (variables=variables, value=current, iterations=iteration)
        J = zeros(n, n)
        for j in 1:n
            h = 2e-5
            plus, minus = copy(variables), copy(variables)
            plus[j] += h
            minus[j] -= h
            ep, em = evaluate(plus), evaluate(minus)
            ep === nothing && em === nothing && return nothing
            for i in 1:n
                J[i, j] = if ep === nothing
                    (current.F[i] - em.F[i]) / h
                elseif em === nothing
                    (ep.F[i] - current.F[i]) / h
                else
                    (ep.F[i] - em.F[i]) / (2 * h)
                end
            end
        end
        all(isfinite, J) || return nothing
        direction = try
            -(J \ current.F)
        catch
            return nothing
        end
        all(isfinite, direction) || return nothing
        scale = 1.0
        for j in 1:n
            if abs(direction[j]) > step_limits[j]
                scale = min(scale, step_limits[j] / abs(direction[j]))
            end
        end
        direction .*= scale
        accepted = false
        fraction = 1.0
        for _ in 1:20
            trial = variables .+ fraction .* direction
            candidate = evaluate(trial)
            if candidate !== nothing
                candidate_residual = maximum(abs.(candidate.F))
                if candidate_residual < residual * (1 - 1e-4 * fraction) ||
                   candidate_residual <= tolerance
                    variables, current = trial, candidate
                    accepted = true
                    break
                end
            end
            fraction /= 2
        end
        accepted || return nothing
    end
    return nothing
end

# A density formulation provides independent starting trajectories when the
# pressure/composition formulation has no convenient initial phase roots.
function _density_bubble_evaluation(ctxL, variables)
    uL, uV, v = variables
    rhoL, rhoV = exp(uL), exp(uV)
    all(isfinite, (rhoL, rhoV)) && rhoV > 0 && rhoL > 1.001 * rhoV ||
        return nothing
    y = _binary_fractions(v)
    all(t -> isfinite(t) && t > 0, y) || return nothing
    ctxV = _context(ctxL.T, y, ctxL.m, ctxL.sigma, ctxL.epsilon, ctxL.kij)
    etaL = rhoL / ctxL.rhofactor
    etaV = rhoV / ctxV.rhofactor
    0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX || return nothing
    qL = _core(ctxL, rhoL * MOL_TO_A3)
    qV = _core(ctxV, rhoV * MOL_TO_A3)
    PL = rhoL * R * ctxL.T * qL.Z
    PV = rhoV * R * ctxL.T * qV.Z
    muL = _chemical_potential(ctxL, rhoL * MOL_TO_A3, qL.Z)
    muV = _chemical_potential(ctxV, rhoV * MOL_TO_A3, qV.Z)
    F = [
        (PL - PV) / (R * ctxL.T * rhoV),
        log(ctxL.x[1]) + uL + muL[1] - log(y[1]) - uV - muV[1],
        log(ctxL.x[2]) + uL + muL[2] - log(y[2]) - uV - muV[2]
    ]
    all(isfinite, F) || return nothing
    return (F=F, PL=PL, PV=PV, y=y, rhoL=rhoL, rhoV=rhoV)
end

function _bubble_failure(x, message)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_result(e, iterations)
    return (P_Pa=e.P, y_vapor=e.y ./ sum(e.y),
            rho_liquid_mol_m3=e.rhoL, rho_vapor_mol_m3=e.rhoV,
            converged=true, fugacity_residual=maximum(abs.(e.F)),
            iterations=iterations)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij; tolerance=2e-8, maxiter=70)

Solve an isothermal binary bubble point using equality of both component
fugacities. Endpoint compositions use pure-fluid saturation. A failed or
unresolved calculation returns converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij; tolerance=2e-8, maxiter=70)
    T = _positive(T_K, "T_K")
    input = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(input.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _mass_vector(molar_mass_g_mol, 2)
    tol = _positive(tolerance, "tolerance")
    maxiter isa Integer && maxiter > 0 ||
        throw(ArgumentError("maxiter must be a positive integer"))
    ctxL = _context(T, input)
    if any(t -> t == 0, input.x)
        sat = _saturation(ctxL)
        sat === nothing &&
            return _bubble_failure(input.x, "no resolved pure-fluid saturation at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(input.x),
                rho_liquid_mol_m3=ctxL.rhofactor * sat.etaL,
                rho_vapor_mol_m3=ctxL.rhofactor * sat.etaV,
                converged=true, fugacity_residual=0.0, iterations=0)
    end

    spinL = _spinodals(ctxL)
    pure_pressures = zeros(2)
    for i in 1:2
        xp = [j == i ? 1.0 : 0.0 for j in 1:2]
        cp = _context(T, xp, input.m, input.sigma, input.epsilon, input.kij)
        sat = _saturation(cp)
        if sat !== nothing
            pure_pressures[i] = sat.P
        else
            # Parameter-based initialization only; this estimate is never
            # used as a final thermodynamic result.
            tc = (0.8 + 0.5 * input.m[i]) * input.epsilon[i]
            pc = 0.08 * R * tc /
                 (MOL_TO_A3 * input.m[i] * input.sigma[i]^3)
            pure_pressures[i] = pc * exp(clamp(5 * (1 - tc / T), -500.0, 500.0))
        end
    end
    all(t -> isfinite(t) && t > 0, pure_pressures) ||
        return _bubble_failure(input.x, "could not form finite bubble starting estimates")
    P0 = sum(input.x .* pure_pressures)
    isfinite(P0) && P0 > 0 ||
        return _bubble_failure(input.x, "could not form a positive bubble starting pressure")

    v0 = log(input.x[1]) + log(pure_pressures[1]) -
         log(input.x[2]) - log(pure_pressures[2])
    logits = unique([clamp(v0, -690.0, 690.0),
                     log(input.x[1]) - log(input.x[2]),
                     log(99.0), -log(99.0), 0.0])
    pminL = length(spinL) >= 2 ? max(0.0, _pressure_eta(ctxL, last(spinL))) : 0.0
    evaluation = u -> _bubble_evaluation(ctxL, spinL, u)
    starts = Any[]
    for factor in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0)
        P = max(P0 * factor, pminL * (1 + 1e-5))
        isfinite(P) && P > 0 || continue
        for v in logits
            variables = [log(P), v]
            e = evaluation(variables)
            if e !== nothing
                push!(starts, (score=maximum(abs.(e.F)), variables=variables))
            end
        end
    end
    sort!(starts; by=s -> s.score)
    for start in starts[1:min(length(starts), 12)]
        solved = _newton(evaluation, start.variables, [2.0, 4.0];
                         tolerance=tol, maxiter=maxiter)
        solved === nothing && continue
        return _bubble_result(solved.value, solved.iterations)
    end

    density_evaluation = u -> _density_bubble_evaluation(ctxL, u)
    for v in logits
        y = _binary_fractions(v)
        ctxV = _context(T, y, input.m, input.sigma, input.epsilon, input.kij)
        for etaL in (0.35, 0.45, 0.55), etaV in (0.0005, 0.005, 0.03)
            rhoL, rhoV = ctxL.rhofactor * etaL, ctxV.rhofactor * etaV
            initial = [log(rhoL), log(rhoV), v]
            solved = _newton(density_evaluation, initial, [0.5, 2.0, 4.0];
                             tolerance=tol, maxiter=maxiter)
            solved === nothing && continue
            e = solved.value
            P = (e.PL + e.PV) / 2
            isfinite(P) && P > 0 || continue
            verified = evaluation([log(P), solved.variables[3]])
            if verified !== nothing &&
               maximum(abs.(verified.F)) <= max(5 * tol, 1e-7) &&
               abs(verified.rhoL / e.rhoL - 1) < 1e-4 &&
               abs(verified.rhoV / e.rhoV - 1) < 1e-4
                polished = _newton(evaluation,
                                  [log(P), solved.variables[3]], [1.0, 2.0];
                                  tolerance=tol, maxiter=maxiter)
                polished !== nothing &&
                    return _bubble_result(polished.value, solved.iterations + polished.iterations)
            end
        end
    end
    return _bubble_failure(input.x,
        "no distinct mechanically stable bubble solution resolved; the state may be above its phase envelope")
end

end # module PCSAFTTitan