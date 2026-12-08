module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
# Converts mol/m^3 to molecules/angstrom^3.
const NUMBER_PER_MOLAR = N_A * 1.0e-30

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# Gross and Sadowski (2001), Table 1; increasing powers of packing fraction.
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

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _parameters(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have the same length"))
    all(v -> v > 0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    total > 0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xx ./= total
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk .- transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have zero diagonal"))
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    return xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(values, n)
    masses = _vector(values, "molar_mass_g_mol")
    length(masses) == n || throw(DimensionMismatch("molar mass vector has wrong length"))
    all(v -> v > 0, masses) || throw(ArgumentError("molar masses must be positive"))
    return masses
end

# This internal constructor deliberately does not normalize composition.
# Independent composition derivatives must hold molecular density fixed.
function _context(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    moments = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = moments[1]
    t1 = (mb - 1) / mb
    t2 = t1 * (mb - 2) / mb
    ac = [A0[i] + t1 * A1[i] + t2 * A2[i] for i in 1:7]
    bc = [B0[i] + t1 * B1[i] + t2 * B2[i] for i in 1:7]
    aj = [i * ac[i] for i in 1:7]
    bj = [i * bc[i] for i in 1:7]
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eijT = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * eijT
        s2 += w * eijT^2
    end
    return (x=x, m=p.m, d=d, mb=mb, moments=moments,
            c=pi / 6 * moments[4], ac=ac, bc=bc, aj=aj, bj=bj, s1=s1, s2=s2)
end

function _poly(coefficients, z)
    value = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        value = value * z + coefficients[i]
    end
    return value
end

# One shared non-associating PC-SAFT kernel. n is molecules/angstrom^3.
# Analytic Z and reduced residual Helmholtz energy a = Ares/(R*T).
# Moment ratios remove apparent divisions by density at the ideal-gas limit.
function _eos(c, n)
    eta = n * c.c
    q = 1 - eta
    r0, r1, r2, r3 = c.moments
    u = r1 * r2 / (r0 * r3)
    v = r2^3 / (r0 * r3^2)
    z2 = eta * r2 / r3

    ahs = 3 * eta * u / q + eta * v / q^2 + (v - 1) * log1p(-eta)
    zhs = eta / q + 3 * eta * u / q^2 + eta^2 * (3 - eta) * v / q^3

    chain_a = zero(eta + c.mb)
    chain_z = zero(eta + c.mb)
    for i in eachindex(c.x)
        h = c.d[i] / 2
        g = 1 / q + 3 * h * z2 / q^2 + 2 * h^2 * z2^2 / q^3
        ndg = eta / q^2 +
              h * (3 * z2 / q^2 + 6 * z2 * eta / q^3) +
              h^2 * (4 * z2^2 / q^3 + 6 * z2^2 * eta / q^4)
        w = c.x[i] * (c.m[i] - 1)
        chain_a += w * log(g)
        chain_z += w * ndg / g
    end
    ahc = c.mb * ahs - chain_a
    zhc = c.mb * zhs - chain_z

    c1 = inv(1 + c.mb * (8 * eta - 2 * eta^2) / q^4 +
             (1 - c.mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (q^2 * (2 - eta)^2))
    c2 = -c1^2 * (
        c.mb * (-4 * eta^2 + 20 * eta + 8) / q^5 +
        (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (q^3 * (2 - eta)^3))
    i1 = _poly(c.ac, eta)
    i2 = _poly(c.bc, eta)
    j1 = _poly(c.aj, eta)
    j2 = _poly(c.bj, eta)
    adisp = -2 * pi * n * i1 * c.s1 - pi * n * c.mb * c1 * i2 * c.s2
    zdisp = -2 * pi * n * j1 * c.s1 -
            pi * n * c.mb * (c1 * j2 + c2 * eta * i2) * c.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta)
end

function _check_density(c, rho)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    eta = rho * NUMBER_PER_MOLAR * c.c
    0 <= eta < 1 || throw(DomainError(eta, "packing fraction must be below one"))
    return nothing
end

# Complex-step derivatives operate only on the analytic Helmholtz kernel.
# They do not differentiate root selection or normalize perturbed x.
function _chemical(T, rho, x, p, c=_context(T, x, p))
    n = rho * NUMBER_PER_MOLAR
    state = _eos(c, n)
    grad = zeros(length(x))
    step = 1.0e-25
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += step * im
        grad[i] = imag(_eos(_context(T, xc, p), n).a) / step
    end
    weighted = sum(x .* grad)
    mu = [state.a + state.Z - 1 + grad[i] - weighted for i in eachindex(x)]
    return (a=state.a, Z=state.Z, mu=mu)
end

function _peta(c, T, eta)
    n = eta / c.c
    return n / NUMBER_PER_MOLAR * R * T * _eos(c, n).Z
end

function _slope(c, T, eta)
    step = 1.0e-25
    return imag(_peta(c, T, eta + step * im)) / step
end

# Bracket-preserving bisection, including very small positive roots.
function _bisect(f, left, right)
    fl = f(left)
    fr = f(right)
    isfinite(fl) && isfinite(fr) ||
        throw(ConvergenceError("nonfinite root bracket"))
    fl == 0 && return left
    fr == 0 && return right
    signbit(fl) != signbit(fr) ||
        throw(ConvergenceError("root is not bracketed"))
    for iteration in 1:180
        middle = left + (right - left) / 2
        (middle == left || middle == right) && return middle
        fm = f(middle)
        isfinite(fm) || throw(ConvergenceError("nonfinite function during bisection"))
        fm == 0 && return middle
        if signbit(fm) == signbit(fl)
            left = middle
            fl = fm
        else
            right = middle
            fr = fm
        end
        if right - left <= 4 * eps(Float64) * max(abs(middle), floatmin(Float64))
            return left + (right - left) / 2
        end
    end
    throw(ConvergenceError("bisection iteration limit reached"))
end

# Locate extrema before pressure roots. This resolves roots inside a narrow
# pressure interval around a spinodal more reliably than pressure sign scans.
function _profile(c, T)
    grid = vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(0.04), length=100)),
        collect(range(0.04, 0.70, length=881)),
        collect(range(0.70, 0.98, length=81)),
        [0.99, 0.995, 0.999, 0.9999, 1 - 1.0e-8])
    sort!(grid)
    unique!(grid)
    cuts = Float64[0.0]
    oldeta = grid[1]
    oldslope = _slope(c, T, oldeta)
    for eta in grid[2:end]
        slope = _slope(c, T, eta)
        isfinite(slope) && isfinite(oldslope) ||
            throw(ConvergenceError("nonfinite derivative while locating density branches"))
        if slope == 0
            push!(cuts, eta)
        elseif oldslope != 0 && signbit(slope) != signbit(oldslope)
            push!(cuts, _bisect(z -> _slope(c, T, z), oldeta, eta))
        end
        oldeta = eta
        oldslope = slope
    end
    push!(cuts, grid[end])
    sort!(cuts)
    unique!(cuts)
    return (cuts=cuts, pressures=[_peta(c, T, eta) for eta in cuts])
end

# Returns only mechanically stable roots, in increasing packing fraction.
function _roots(c, T, P, profile)
    roots = Float64[]
    for i in 1:(length(profile.cuts) - 1)
        lo, hi = profile.cuts[i], profile.cuts[i + 1]
        pl, ph = profile.pressures[i], profile.pressures[i + 1]
        if min(pl, ph) <= P <= max(pl, ph)
            eta = _bisect(z -> _peta(c, T, z) - P, lo, hi)
            if eta > 0 && _slope(c, T, eta) > 0 && _eos(c, eta / c.c).Z > 0
                push!(roots, eta)
            end
        end
    end
    sort!(roots)
    distinct = Float64[]
    for eta in roots
        if isempty(distinct) || abs(eta - distinct[end]) > 1.0e-9 * max(eta, distinct[end])
            push!(distinct, eta)
        end
    end
    return distinct
end

function _select_density(c, T, P, phase)
    roots = _roots(c, T, P, _profile(c, T))
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was found"))
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        # At common T, P and composition this differs from molar Gibbs energy
        # only by a root-independent ideal-gas term.
        gibbs = map(roots) do eta
            e = _eos(c, eta / c.c)
            e.a + e.Z - 1 - log(e.Z)
        end
        argmin(gibbs)
    end
    rho = roots[index] / (c.c * NUMBER_PER_MOLAR)
    actual = _peta(c, T, roots[index])
    tolerance = max(1.0e-8 * P, 1.0e-11 * rho * R * T)
    abs(actual - P) <= tolerance ||
        throw(ConvergenceError("density root did not reproduce the requested pressure"))
    return rho, roots ./ (c.c * NUMBER_PER_MOLAR), actual
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Returns pressure in Pa,
Z, residual molar Helmholtz energy in J/mol, and `converged`.
Zero density returns the exact ideal-gas limit. Negative-pressure homogeneous
states are permitted here; this function does not impose phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    c = _context(T, xx, p)
    _check_density(c, rho)
    e = _eos(c, rho * NUMBER_PER_MOLAR)
    pressure = rho * R * T * e.Z
    all(isfinite, (pressure, e.a, e.Z)) ||
        throw(ConvergenceError("nonfinite equation-of-state result"))
    return (P_Pa=pressure, Z=e.Z, Ares_J_mol=R * T * e.a, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

`phase` is "stable", "vapor", or "liquid". Vapor/liquid select the lowest/highest
mechanically stable density root; stable selects the lowest homogeneous Gibbs
energy. All three select the same root when only one exists.

Ares and Sres use an ideal gas at the same T and molar density. Hres is the
residual molar enthalpy. Fugacity coefficients use the ideal gas at the same T,P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _parameters(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase_name = String(phase)
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    rho, roots, actual = _select_density(c, T, P, phase_name)
    e = _chemical(T, rho, xx, p, c)
    step = 1.0e-25
    at = imag(_eos(_context(T + step * im, xx, p), rho * NUMBER_PER_MOLAR).a) / step
    A = R * T * e.a
    H = R * T * (e.Z - 1 - T * at)
    S = -R * (e.a + T * at)
    lnphi = e.mu .- log(e.Z)
    all(isfinite, (rho, e.Z, A, H, S)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic state"))
    return (rho_mol_m3=rho,
            rho_kg_m3=rho * sum(xx .* masses) / 1000,
            Z=e.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            lnphi=lnphi, mu_res_RT=e.mu, P_Pa=actual,
            density_roots_mol_m3=roots, converged=true)
end

# Numerically stable binary composition parameterization.
function _logistic_pair(u)
    if u >= 0
        t = exp(-u)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(u)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

function _softmax(v)
    shifted = exp.(v .- maximum(v))
    return shifted ./ sum(shifted)
end

# Unknowns: log(eta_L), log(eta_V), and (binary only) log(y1/y2).
# Equilibrium uses log(rho*x) + mu_res/RT. It remains real even if a trial
# liquid pressure is negative, so iteration can cross the liquid zero-P point.
function _coexist_residual(u, T, x, p, cL)
    all(isfinite, u) || return nothing
    -700 < u[1] < log(0.98) || return nothing
    -700 < u[2] < log(0.98) || return nothing
    if length(x) == 2
        abs(u[3]) < 700 || return nothing
    end
    etaL, etaV = exp(u[1]), exp(u[2])
    y = length(x) == 1 ? [1.0] : _logistic_pair(u[3])
    cV = _context(T, y, p)
    rhoL = etaL / (NUMBER_PER_MOLAR * cL.c)
    rhoV = etaV / (NUMBER_PER_MOLAR * cV.c)
    rhoL > (1 + 1.0e-7) * rhoV || return nothing
    L = _chemical(T, rhoL, x, p, cL)
    V = _chemical(T, rhoV, y, p, cV)
    ratio = rhoL / rhoV
    f = Float64[ratio * L.Z - V.Z]
    for i in eachindex(x)
        push!(f, log(ratio) + log(x[i]) - log(y[i]) + L.mu[i] - V.mu[i])
    end
    all(isfinite, f) || return nothing
    return (f=f, rhoL=rhoL, rhoV=rhoV, etaL=etaL, etaV=etaV,
            y=y, cV=cV, L=L, V=V)
end

function _coexist_newton(initial, T, x, p, cL)
    u = copy(initial)
    for iteration in 1:100
        current = _coexist_residual(u, T, x, p, cL)
        current === nothing && return nothing
        merit = maximum(abs, current.f)
        if merit < 1.0e-10
            return (state=current, iterations=iteration)
        end
        n = length(u)
        jac = zeros(n, n)
        for j in 1:n
            h = 2.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            fp = _coexist_residual(up, T, x, p, cL)
            fm = _coexist_residual(um, T, x, p, cL)
            if fp !== nothing && fm !== nothing
                jac[:, j] = (fp.f - fm.f) / (2 * h)
            elseif fp !== nothing
                jac[:, j] = (fp.f - current.f) / h
            elseif fm !== nothing
                jac[:, j] = (current.f - fm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        step = try
            -(jac \ current.f)
        catch err
            if err isa SingularException || err isa LAPACKException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]) / 0.20, abs(step[2]) / 1.5)
        if n == 3
            scale = max(scale, abs(step[3]) / 3)
        end
        step ./= scale
        accepted = false
        multiplier = 1.0
        for backtrack in 1:25
            trial_u = u + multiplier * step
            trial = _coexist_residual(trial_u, T, x, p, cL)
            if trial !== nothing && maximum(abs, trial.f) < merit * (1 - 1.0e-4 * multiplier)
                u = trial_u
                accepted = true
                break
            end
            multiplier *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_coexistence(candidate, T, x, p, cL, profileL)
    s = candidate.state
    PL = s.rhoL * R * T * s.L.Z
    PV = s.rhoV * R * T * s.V.Z
    P = (PL + PV) / 2
    isfinite(P) && P > 0 || return nothing
    s.rhoL > (1 + 1.0e-5) * s.rhoV || return nothing
    abs(PL - PV) <= max(1.0e-7 * P, 1.0e-7) || return nothing
    _slope(cL, T, s.etaL) > 0 || return nothing
    _slope(s.cV, T, s.etaV) > 0 || return nothing

    # Reject a trivial common-phase solution and solutions on wrong branches.
    liquid_roots = _roots(cL, T, P, profileL)
    vapor_roots = _roots(s.cV, T, P, _profile(s.cV, T))
    isempty(liquid_roots) && return nothing
    isempty(vapor_roots) && return nothing
    rhoL = last(liquid_roots) / (NUMBER_PER_MOLAR * cL.c)
    rhoV = first(vapor_roots) / (NUMBER_PER_MOLAR * s.cV.c)
    abs(rhoL / s.rhoL - 1) < 2.0e-6 || return nothing
    abs(rhoV / s.rhoV - 1) < 2.0e-6 || return nothing
    rhoL > (1 + 1.0e-5) * rhoV || return nothing

    L = _chemical(T, rhoL, x, p, cL)
    V = _chemical(T, rhoV, s.y, p, s.cV)
    L.Z > 0 && V.Z > 0 || return nothing
    residual = log.(x) + L.mu .- log(L.Z) -
               log.(s.y) - V.mu .+ log(V.Z)
    maximum(abs, residual) < 1.0e-7 || return nothing
    return (P_Pa=P, y_vapor=s.y ./ sum(s.y),
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            fugacity_residual=maximum(abs, residual),
            iterations=candidate.iterations, converged=true)
end

function _bubble_failure(n)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false,
            message="No distinct, mechanically stable liquid-vapor equilibrium was found.")
end

function _bubble_active(T, x, p)
    cL = _context(T, x, p)
    profileL = _profile(cL, T)
    seeds = Tuple{Float64,Vector{Float64}}[]

    # Ideal-vapor estimate from the EOS chemical potentials of a dense liquid.
    # No critical-property correlation or component database is needed.
    pressure_scale = R * T / (NUMBER_PER_MOLAR * cL.c)
    probe_roots = _roots(cL, T, 1.0e-9 * pressure_scale, profileL)
    if !isempty(probe_roots) && last(probe_roots) > 0.03
        etaL = last(probe_roots)
        rhoL = etaL / (NUMBER_PER_MOLAR * cL.c)
        liquid = _chemical(T, rhoL, x, p, cL)
        logweights = log.(x) + liquid.mu
        y = _softmax(logweights)
        cV = _context(T, y, p)
        logsum = maximum(logweights) + log(sum(exp.(logweights .- maximum(logweights))))
        logetaV = log(rhoL * NUMBER_PER_MOLAR * cV.c) + logsum
        if isfinite(logetaV) && all(v -> v > 0, y)
            push!(seeds, (exp(clamp(logetaV, -600.0, log(0.08))), y))
        end
    end

    guesses = Vector{Vector{Float64}}()
    if length(x) == 1
        push!(guesses, [1.0])
    else
        for coefficient in (3.0, 6.0)
            push!(guesses, _softmax(log.(x) .- coefficient .* p.m .* p.epsilon ./ T))
        end
        push!(guesses, copy(x))
        for first_fraction in (0.05, 0.5, 0.95, 0.005, 0.995)
            push!(guesses, [first_fraction, 1 - first_fraction])
        end
    end
    for eta in (0.003, 0.015, 0.05, 0.0001, 0.10, 0.000001, 0.20, 0.00000001)
        for y in guesses
            if all(v -> isfinite(v) && v > 0, y)
                push!(seeds, (eta, y))
            end
        end
    end

    for (etaV, y) in seeds
        cV = _context(T, y, p)
        P = _peta(cV, T, etaV)
        isfinite(P) && P > 0 || continue
        _slope(cV, T, etaV) > 0 || continue
        liquid_roots = _roots(cL, T, P, profileL)
        isempty(liquid_roots) && continue
        etaL = last(liquid_roots)
        rhoL = etaL / (NUMBER_PER_MOLAR * cL.c)
        rhoV = etaV / (NUMBER_PER_MOLAR * cV.c)
        rhoL > 1.02 * rhoV || continue
        initial = Float64[log(etaL), log(etaV)]
        if length(x) == 2
            push!(initial, log(y[1]) - log(y[2]))
        end
        candidate = _coexist_newton(initial, T, x, p, cL)
        candidate === nothing && continue
        result = _verify_coexistence(candidate, T, x, p, cL, profileL)
        result === nothing || return result
    end
    return _bubble_failure(length(x))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find an isothermal binary bubble point with distinct liquid and vapor densities.
Returns P_Pa, normalized y_vapor, both molar densities, and converged.

Pure endpoints are solved as pure-fluid saturation, with absent components
restored as exact zeros. A one-component input is also accepted. Failure to
find a distinct equilibrium returns converged=false and NaN numerical fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    active = findall(v -> v > 0, x)
    pa = (m=p.m[active], sigma=p.sigma[active], epsilon=p.epsilon[active],
          kij=p.kij[active, active])
    xa = x[active]
    result = _bubble_active(T, xa, pa)
    if !result.converged
        return _bubble_failure(length(x))
    end
    y = zeros(length(x))
    y[active] = result.y_vapor
    return (P_Pa=result.P_Pa, y_vapor=y,
            rho_liquid_mol_m3=result.rho_liquid_mol_m3,
            rho_vapor_mol_m3=result.rho_vapor_mol_m3,
            fugacity_residual=result.fugacity_residual,
            iterations=result.iterations, converged=true)
end

end