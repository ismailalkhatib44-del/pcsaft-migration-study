module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) * (1 - 1e-10)

# Gross and Sadowski (2001), Table 1. Polynomial order is 0 through 6.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    eltype(v) <: Real || throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite numbers"))
    return w
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(t -> t >= 0, xx) || throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(xx)
    sx > 0 && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xx ./= sx
    all(t -> t > 0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0, ee) || throw(ArgumentError("energy parameters cannot be negative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij dimensions must match composition"))
    eltype(kij) <: Real || throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 || throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:i-1
            abs(kk[i, j] - kk[j, i]) <=
                1e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return temperature, xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    w = _vector(mass, "molar_mass_g_mol")
    length(w) == n || throw(ArgumentError("molar mass dimensions must match composition"))
    all(t -> t > 0, w) || throw(ArgumentError("molar masses must be positive"))
    return w
end

# This internal expression deliberately does not normalize x. Its unconstrained
# composition derivatives are projected according to the chemical-potential identity.
# Complex arguments are supported for differentiation.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    mb = sum(x[i] * p.m[i] for i in 1:n)
    q = [pi / 6 * sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    a = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    b = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    s1 = zero(T + mb)
    s2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end
    return (d=d, mb=mb, q=q, a=a, b=b, s1=s1, s2=s2, x=x, m=p.m)
end

function _polynomial(c, eta)
    v = c[7] + zero(eta)
    dv = zero(v)
    for j in 6:-1:1
        dv = dv * eta + v
        v = v * eta + c[j]
    end
    return v, dv
end

# Returns dimensionless residual molar Helmholtz energy and total Z.
# rho is mol/m^3; r and the q moments use angstrom internally.
function _kernel(rho, c)
    r = rho * NUMBER_DENSITY_FACTOR
    q0, q1, q2, q3 = c.q
    eta = r * q3
    u = 1 - eta
    z2 = r * q2

    # Algebraic rearrangement of A.6, with finite limits at zero density.
    ahs = 3 * r * q1 * q2 / (q0 * u) +
          r * q2^3 / (q0 * q3 * u^2) +
          (q2^3 / (q0 * q3^2) - 1) * log1p(-eta)
    zhs = eta / u + 3 * r * q1 * q2 / (q0 * u^2) +
          r^2 * q2^3 * (3 - eta) / (q0 * u^3)

    chain_a = zero(eta + c.mb)
    chain_z = zero(chain_a)
    for i in eachindex(c.x)
        t = c.d[i] / 2
        gm1 = eta / u + 3 * t * z2 / u^2 + 2 * t^2 * z2^2 / u^3
        g = 1 + gm1
        rgprime = eta / u^2 +
                  t * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                  t^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        weight = c.x[i] * (c.m[i] - 1)
        chain_a += weight * log1p(gm1)
        chain_z += weight * rgprime / g
    end
    ahc = c.mb * ahs - chain_a
    zhc = c.mb * zhs - chain_z

    i1, di1 = _polynomial(c.a, eta)
    i2, di2 = _polynomial(c.b, eta)
    c1 = inv(1 + c.mb * (8 * eta - 2 * eta^2) / u^4 +
             (1 - c.mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u * (2 - eta))^2)
    c2 = -c1^2 * (
        c.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u * (2 - eta))^3
    )
    adisp = -2 * pi * r * i1 * c.s1 - pi * r * c.mb * c1 * i2 * c.s2
    zdisp = -2 * pi * r * (i1 + eta * di1) * c.s1 -
            pi * r * c.mb * (c1 * (i2 + eta * di2) + c2 * eta * i2) * c.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp, eta=eta)
end

function _chemical(T, rho, x, p, c=_context(T, x, p))
    result = _kernel(rho, c)
    ax = zeros(length(x))
    h = 1e-20
    for i in eachindex(x)
        xc = complex.(x)
        xc[i] += im * h
        ax[i] = imag(_kernel(rho, _context(T, xc, p)).a) / h
    end
    projected = sum(x[i] * ax[i] for i in eachindex(x))
    mu = [result.a + result.Z - 1 + ax[i] - projected for i in eachindex(x)]
    return (mu=mu, a=result.a, Z=result.Z)
end

_scale(c) = NUMBER_DENSITY_FACTOR * c.q[4]
_peta(eta, T, c) = (eta / _scale(c)) * R * T * _kernel(eta / _scale(c), c).Z

# dP/drho divided by RT. Complex differentiation of the analytic Z expression.
function _mechanical(eta, c)
    h = 1e-20
    v = _kernel((eta + im * h) / _scale(c), c).Z
    return real(v) + eta * imag(v) / h
end

function _bisect(f, lo, hi; ftol=0.0, maxiter=160)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) || return NaN
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) || return NaN
    for iteration in 1:maxiter
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) <= ftol || hi - lo <= 5e-15 * max(abs(mid), 1e-100)
            return mid
        end
        if signbit(flo) == signbit(fm)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Partition an isotherm at spinodals before pressure inversion. This preserves
# separate vapor and liquid roots instead of relying on a single Newton start.
function _isotherm_cuts(c)
    grid = sort!(unique(vcat(
        [0.0],
        collect(10.0 .^ range(-14.0, log10(0.03), length=80)),
        collect(range(0.0001, ETA_MAX, length=900))
    )))
    cuts = [0.0]
    previous = grid[1]
    fp = _mechanical(previous, c)
    for current in grid[2:end]
        fc = _mechanical(current, c)
        if isfinite(fp) && isfinite(fc)
            if signbit(fp) != signbit(fc)
                root = _bisect(t -> _mechanical(t, c), previous, current; ftol=1e-12)
                if isfinite(root) && root > cuts[end] + 1e-13
                    push!(cuts, root)
                end
            elseif fc == 0 && current > cuts[end] + 1e-13
                push!(cuts, current)
            end
        end
        previous = current
        fp = fc
    end
    push!(cuts, ETA_MAX)
    return cuts
end

function _density_roots(T, P, c; cuts=_isotherm_cuts(c))
    roots = Float64[]
    f(eta) = _peta(eta, T, c) - P
    for j in 1:length(cuts)-1
        lo, hi = cuts[j], cuts[j + 1]
        _mechanical((lo + hi) / 2, c) > 0 || continue
        flo, fhi = f(lo), f(hi)
        isfinite(flo) && isfinite(fhi) || continue
        if flo != 0 && fhi != 0 && signbit(flo) == signbit(fhi)
            continue
        end
        eta = _bisect(f, lo, hi; ftol=1e-11 * P)
        isfinite(eta) && eta > 0 || continue
        rho = eta / _scale(c)
        calc = _kernel(rho, c)
        if isfinite(calc.Z) && calc.Z > 0 &&
           _mechanical(eta, c) > 0 &&
           abs(rho * R * T * calc.Z - P) <= 2e-7 * P + 1e-6
            if isempty(roots) || all(v -> abs(v - rho) > 1e-8 * max(v, rho), roots)
                push!(roots, rho)
            end
        end
    end
    return sort!(roots)
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        phi=fill(NaN, n), lnphi=fill(NaN, n),
        converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous fixed-density state. Density is mol/m³, pressure is Pa,
and Ares is J/mol. Zero density is accepted as the ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _context(T, xx, p)
    eta = rho * _scale(c)
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds the fluid domain"))
    result = _kernel(rho, c)
    pressure = rho * R * T * result.Z
    energy = R * T * result.a
    ok = all(isfinite, (pressure, result.Z, energy))
    return (P_Pa=pressure, Z=result.Z, Ares_J_mol=energy,
            eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Invert pressure on a mechanically stable density branch. `phase` is "vapor",
"liquid", or "stable"; stable minimizes homogeneous Gibbs energy over the roots.

Sres_J_mol_K is the fixed-density residual entropy used by the supplied public
table. Sres_TP_J_mol_K additionally supplies the fixed-pressure convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("unknown phase: $phase"))
    c = _context(T, xx, p)
    roots = _density_roots(T, P, c)
    isempty(roots) && return _state_failure(length(xx), "No mechanically stable density root found")
    if phase == "vapor"
        rho = first(roots)
    elseif phase == "liquid"
        rho = last(roots)
    else
        energies = map(roots) do density
            result = _kernel(density, c)
            result.a + result.Z - 1 - log(result.Z)
        end
        rho = roots[argmin(energies)]
    end

    chem = _chemical(T, rho, xx, p, c)
    h = 1e-20 * T
    da_dT = imag(_kernel(rho, _context(T + im * h, xx, p)).a) / h
    ares = R * T * chem.a
    ures = -R * T^2 * da_dT
    hres = ures + R * T * (chem.Z - 1)
    sres = -R * (chem.a + T * da_dT)
    sres_tp = sres + R * log(chem.Z)
    lnphi = chem.mu .- log(chem.Z)
    phi = exp.(lnphi)
    gres = R * T * (chem.a + chem.Z - 1 - log(chem.Z))
    ok = all(isfinite, (rho, chem.Z, ares, hres, sres, sres_tp, gres)) &&
         all(isfinite, lnphi)
    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* mass) / 1000,
        Z=chem.Z, Ares_J_mol=ares, Hres_J_mol=hres,
        Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres_tp,
        Ures_J_mol=ures, Gres_J_mol=gres,
        phi=phi, lnphi=lnphi, converged=ok,
        pressure_residual=(rho * R * T * chem.Z - P) / P,
        density_roots_mol_m3=roots,
        message=ok ? "converged" : "Nonfinite thermodynamic result"
    )
end

function _logistic(t)
    if t >= 0
        return inv(1 + exp(-t))
    end
    e = exp(t)
    return e / (1 + e)
end

_logit(y) = log(y) - log1p(-y)

# Coexistence uses log(rho*x_i) + mu_i^res/RT, whose phase difference equals
# the full chemical-potential difference. It remains defined while trial
# pressures are negative, so iteration need not cross a log(P) singularity.
function _coexist_eval(u, T, x, p, cL, active)
    all(isfinite, u) || return nothing
    abs(u[1]) < 650 && abs(u[2]) < 650 || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    rhoL > 1.00001 * rhoV > 0 || return nothing
    if length(active) == 2
        abs(u[3]) < 34 || return nothing
        y1 = _logistic(u[3])
        y = [y1, 1 - y1]
    else
        y = copy(x)
    end
    cV = _context(T, y, p)
    etaL, etaV = rhoL * _scale(cL), rhoV * _scale(cV)
    0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX || return nothing
    l = _chemical(T, rhoL, x, p, cL)
    v = _chemical(T, rhoV, y, p, cV)
    f = Float64[l.Z - (rhoV / rhoL) * v.Z]
    for i in active
        push!(f, log(rhoL) + log(x[i]) + l.mu[i] -
                 log(rhoV) - log(y[i]) - v.mu[i])
    end
    all(isfinite, f) || return nothing
    return (f=f, rhoL=rhoL, rhoV=rhoV, y=y, cV=cV,
            ZL=l.Z, ZV=v.Z, etaL=etaL, etaV=etaV)
end

function _coexist_result(result, T, cL)
    result === nothing && return nothing
    PL = result.rhoL * R * T * result.ZL
    PV = result.rhoV * R * T * result.ZV
    P = (PL + PV) / 2
    isfinite(P) && PL > 0 && PV > 0 || return nothing
    result.rhoL > 1.001 * result.rhoV || return nothing
    pres = abs(PL - PV) / P
    chemres = maximum(abs.(result.f[2:end]))
    pres < 2e-7 && chemres < 2e-7 || return nothing
    _mechanical(result.etaL, cL) > 0 || return nothing
    _mechanical(result.etaV, result.cV) > 0 || return nothing
    return (
        P_Pa=P, y_vapor=result.y ./ sum(result.y),
        rho_liquid_mol_m3=result.rhoL,
        rho_vapor_mol_m3=result.rhoV,
        converged=true, pressure_residual=pres,
        chemical_potential_residual=chemres,
        message="converged"
    )
end

function _newton_coexist(initial, T, x, p, cL, active)
    u = copy(initial)
    for iteration in 1:100
        current = _coexist_eval(u, T, x, p, cL, active)
        current === nothing && return nothing
        f = current.f
        if maximum(abs.(f)) < 2e-11
            return _coexist_result(current, T, cL)
        end
        n = length(u)
        jac = zeros(n, n)
        for j in 1:n
            h = 1e-5
            plus, minus = copy(u), copy(u)
            plus[j] += h
            minus[j] -= h
            rp = _coexist_eval(plus, T, x, p, cL, active)
            rm = _coexist_eval(minus, T, x, p, cL, active)
            if rp !== nothing && rm !== nothing
                jac[:, j] = (rp.f - rm.f) / (2 * h)
            elseif rp !== nothing
                jac[:, j] = (rp.f - f) / h
            elseif rm !== nothing
                jac[:, j] = (f - rm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        merit = sum(abs2, f)
        accepted = false
        for regularization in (0.0, 1e-8, 1e-5, 1e-2)
            step = try
                if regularization == 0
                    -(jac \ f)
                else
                    damping = regularization * max(1.0, sum(abs2, jac))
                    -((transpose(jac) * jac + damping * I) \ (transpose(jac) * f))
                end
            catch err
                if err isa SingularException
                    fill(NaN, n)
                else
                    rethrow()
                end
            end
            all(isfinite, step) || continue
            limiter = max(1.0, abs(step[1]), abs(step[2]))
            n == 3 && (limiter = max(limiter, abs(step[3]) / 2))
            step ./= limiter
            fraction = 1.0
            for line_iteration in 1:18
                trial_u = u + fraction * step
                trial = _coexist_eval(trial_u, T, x, p, cL, active)
                if trial !== nothing &&
                   sum(abs2, trial.f) < merit * (1 - 1e-4 * fraction)
                    u = trial_u
                    accepted = true
                    break
                end
                fraction /= 2
            end
            accepted && break
        end
        accepted || return _coexist_result(current, T, cL)
    end
    return _coexist_result(_coexist_eval(u, T, x, p, cL, active), T, cL)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal vapor-liquid coexistence at specified binary liquid composition.
Pure endpoints, and one-component saturation, are also accepted. An unsuccessful
search returns converged=false and NaN outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    active = findall(t -> t > 0, x)
    cL = _context(T, x, p)
    scaleL = _scale(cL)
    candidates = Float64[]

    # A low-pressure dense root gives a useful liquid seed without an empirical
    # vapor-pressure correlation or compound-specific critical properties.
    seed_pressure = 1e-4 * R * T / scaleL
    roots = _density_roots(T, seed_pressure, cL)
    for rho in reverse(roots)
        rho * scaleL > 0.08 && push!(candidates, rho)
    end
    for eta in (0.42, 0.32, 0.52, 0.22)
        push!(candidates, eta / scaleL)
    end

    for rhoL in candidates
        chemical = _chemical(T, rhoL, x, p, cL)
        logs = [log(rhoL) + log(x[i]) + chemical.mu[i] for i in active]
        all(isfinite, logs) || continue
        largest = maximum(logs)
        weights = exp.(logs .- largest)
        total = sum(weights)
        yi = weights ./ total
        yideal = copy(x)
        for (j, i) in enumerate(active)
            yideal[i] = yi[j]
        end
        log_rv = clamp(largest + log(total), -600.0, log(0.6 * rhoL))
        rhoV = max(exp(log_rv), 1e-10 * rhoL)

        guesses = Tuple{Float64, Vector{Float64}}[]
        push!(guesses, (rhoV, copy(yideal)))
        for fraction in (0.015, 0.06, 0.20, 0.40)
            push!(guesses, (fraction * rhoL, copy(yideal)))
        end
        if length(active) == 2
            volatile = argmax(chemical.mu)
            ychoices = volatile == 1 ? (0.9, 0.98) : (0.1, 0.02)
            for y1 in ychoices, fraction in (0.015, 0.10, 0.30)
                push!(guesses, (fraction * rhoL, [y1, 1 - y1]))
            end
        end

        for (rv, y) in guesses
            initial = [log(rhoL), log(rv)]
            if length(active) == 2
                push!(initial, _logit(clamp(y[1], 1e-10, 1 - 1e-10)))
            end
            result = _newton_coexist(initial, T, x, p, cL, active)
            result !== nothing && return result
        end
    end

    return (
        P_Pa=NaN, y_vapor=fill(NaN, length(x)),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false,
        message="No distinct mechanically stable vapor-liquid coexistence solution found"
    )
end

end