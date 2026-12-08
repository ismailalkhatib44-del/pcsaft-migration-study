module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

# Rows correspond to powers eta^0 through eta^6.
# Full precision from Gross's supplied PERTPAR routine.
const AC = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

# PERTPAR stores the underlying coefficients multiplied by their row index.
# These are the final I2 coefficients, equivalent to Table 1.
const BC = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$label must contain finite numbers"))
    return a
end

function _positive(v, label)
    a = Float64(v)
    isfinite(a) && a > 0 || throw(ArgumentError("$label must be finite and positive"))
    return a
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature in K")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "energy parameters")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(xx) == length(ss) == length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have equal lengths"))
    all(v -> v > 0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v >= 0, ee) || throw(ArgumentError("epsilon_K must be nonnegative"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    sigma3 = [(0.5 * (ss[i] + ss[j]))^3 for i in 1:n, j in 1:n]
    energy = [(1 - kk[i, j]) * sqrt(ee[i]) * sqrt(ee[j])
              for i in 1:n, j in 1:n]
    return temperature, xx, Parameters(mm, ss, ee, sigma3, energy)
end

function _masses(masses, n)
    a = _vector(masses, "molar masses")
    length(a) == n || throw(DimensionMismatch("one molar mass is required per component"))
    all(v -> v > 0, a) || throw(ArgumentError("molar masses must be positive"))
    return a
end

# This internal function deliberately does not normalize x. Unconstrained
# composition derivatives are required in the chemical-potential identity A.33.
function _prepare(T, x, model::Parameters)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    q = ntuple(k -> (pi / 6) *
               sum(x[i] * model.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    mb = sum(x[i] * model.m[i] for i in 1:n)
    f1 = 1 - 1 / mb
    f2 = f1 * (1 - 2 / mb)
    a = ntuple(i -> AC[i][1] + f1 * AC[i][2] + f2 * AC[i][3], 7)
    b = ntuple(i -> BC[i][1] + f1 * BC[i][2] + f2 * BC[i][3], 7)
    order1 = zero(T + x[1])
    order2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        e = model.energy[i, j] / T
        order1 += weight * e
        order2 += weight * e^2
    end
    return (T=T, x=copy(x), d=d, q=q, mb=mb, a=a, b=b,
            order1=order1, order2=order2, model=model)
end

# Horner evaluation including first and second derivatives.
function _poly(c, eta)
    v = c[7] + zero(eta)
    d = zero(v)
    dd = zero(v)
    for i in 6:-1:1
        dd = dd * eta + 2 * d
        d = d * eta + v
        v = v * eta + c[i]
    end
    return v, d, dd
end

function _c1(eta, mb)
    u = 1 - eta
    return inv(1 + mb * (8 * eta - 2 * eta^2) / u^4 +
               (1 - mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
               (u * (2 - eta))^2)
end

# Reduced molar residual Helmholtz energy Ares/(RT).
# Ratios of density-independent moments avoid removable singularities at rho=0.
function _helmholtz(eta, c)
    q0, q1, q2, q3 = c.q
    u = 1 - eta
    r1 = q1 * q2 / (q0 * q3)
    r2 = q2^3 / (q0 * q3^2)
    ahs = 3 * r1 * eta / u + r2 * eta / u^2 +
          (r2 - 1) * log1p(-eta)
    ahc = c.mb * ahs
    zeta2 = eta * q2 / q3
    for i in eachindex(c.x)
        t = c.d[i] * zeta2 / 2
        gm1 = eta / u + 3 * t / u^2 + 2 * t^2 / u^3
        ahc += c.x[i] * (1 - c.model.m[i]) * log1p(gm1)
    end
    i1 = _poly(c.a, eta)[1]
    i2 = _poly(c.b, eta)[1]
    number_density = eta / q3
    adisp = -2 * pi * number_density * i1 * c.order1 -
            pi * number_density * c.mb * _c1(eta, c.mb) * i2 * c.order2
    return ahc + adisp
end

# Analytic pressure, compressibility, and derivative dP/deta at fixed T,x.
function _pressure(eta, c)
    q0, q1, q2, q3 = c.q
    u = 1 - eta
    r1 = q1 * q2 / (q0 * q3)
    r2 = q2^3 / (q0 * q3^2)
    zhs = eta / u + 3 * r1 * eta / u^2 +
          r2 * eta^2 * (3 - eta) / u^3
    dzhs = 1 / u^2 + 3 * r1 * (1 + eta) / u^3 +
           6 * r2 * eta / u^4
    zhc = c.mb * zhs
    dzhc = c.mb * dzhs
    for i in eachindex(c.x)
        t = (c.d[i] / 2) * q2 / q3
        g = 1 / u + 3 * t * eta / u^2 + 2 * t^2 * eta^2 / u^3
        dg = 1 / u^2 + 3 * t * (1 + eta) / u^3 +
             t^2 * eta * (4 + 2 * eta) / u^4
        ddg = 2 / u^3 + 6 * t * (2 + eta) / u^4 +
              4 * t^2 * (1 + 4 * eta + eta^2) / u^5
        factor = c.x[i] * (1 - c.model.m[i])
        zhc += factor * eta * dg / g
        dzhc += factor * (dg / g + eta * ddg / g - eta * (dg / g)^2)
    end

    i1, di1, ddi1 = _poly(c.a, eta)
    i2, di2, ddi2 = _poly(c.b, eta)
    e1 = i1 + eta * di1
    e2 = i2 + eta * di2
    de1 = 2 * di1 + eta * ddi1
    de2 = 2 * di2 + eta * ddi2

    c1 = _c1(eta, c.mb)
    c2 = -c1^2 * (
        c.mb * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u * (2 - eta))^3)
    c3 = 2 * c2^2 / c1 - c1^2 * (
        c.mb * (-12 * eta^2 + 72 * eta + 60) / u^6 +
        (1 - c.mb) *
        (-6 * eta^4 - 48 * eta^3 + 288 * eta^2 - 480 * eta + 264) /
        (u * (2 - eta))^4)

    b = c2 * eta * i2 + c1 * e2
    db = c3 * eta * i2 + 2 * c2 * e2 + c1 * de2
    k1 = -2 * pi * c.order1 / q3
    k2 = -pi * c.mb * c.order2 / q3
    zd = k1 * eta * e1 + k2 * eta * b
    dzd = k1 * (e1 + eta * de1) + k2 * (b + eta * db)
    z = 1 + zhc + zd
    dz = dzhc + dzd
    scale = R * c.T / (NUMBER_DENSITY_FACTOR * q3)
    return (P=scale * eta * z, Z=z, dp=scale * (z + eta * dz))
end

function _a_at_density(T, rho, x, model)
    c = _prepare(T, x, model)
    return _helmholtz(rho * NUMBER_DENSITY_FACTOR * c.q[4], c)
end

# Complex-step derivatives differentiate the same analytic Helmholtz function
# used for Ares. No finite subtraction or third-party AD package is involved.
function _composition_derivatives(rho, c)
    ax = zeros(length(c.x))
    for i in eachindex(c.x)
        xx = ComplexF64.(c.x)
        xx[i] += complex(0.0, COMPLEX_STEP)
        ax[i] = imag(_a_at_density(c.T, rho, xx, c.model)) / COMPLEX_STEP
    end
    return ax
end

function _chemical(eta, c)
    p = _pressure(eta, c)
    a = _helmholtz(eta, c)
    rho = eta / (NUMBER_DENSITY_FACTOR * c.q[4])
    ax = _composition_derivatives(rho, c)
    common = a + p.Z - 1 - sum(c.x .* ax)
    mu = [common + v for v in ax]
    return (P=p.P, Z=p.Z, dp=p.dp, a=a, rho=rho, mu=mu)
end

# Locate spinodals once for each fixed T,x. Searching derivative sign changes
# separates monotonic intervals even when two pressure roots are close.
function _landscape(c)
    grid = vcat(0.0,
                exp.(range(log(1.0e-12), log(0.02), length=100)),
                collect(range(0.0205, ETA_MAX, length=1200)))
    edges = Float64[0.0]
    left = grid[1]
    fl = _pressure(left, c).dp
    for right in grid[2:end]
        fr = _pressure(right, c).dp
        if isfinite(fl) && isfinite(fr) && signbit(fl) != signbit(fr)
            lo, hi, flo = left, right, fl
            for unused in 1:70
                mid = (lo + hi) / 2
                fm = _pressure(mid, c).dp
                if signbit(fm) == signbit(flo)
                    lo, flo = mid, fm
                else
                    hi = mid
                end
            end
            e = (lo + hi) / 2
            if e > edges[end] + 1.0e-13
                push!(edges, e)
            end
        elseif fr == 0.0 && right > edges[end] + 1.0e-13
            push!(edges, right)
        end
        left, fl = right, fr
    end
    push!(edges, ETA_MAX)
    return edges
end

function _bracketed_density(c, pressure, lo, hi)
    scale = R * c.T / (NUMBER_DENSITY_FACTOR * c.q[4])
    eta = clamp(pressure / scale, lo, hi)
    if !(lo < eta < hi)
        eta = (lo + hi) / 2
    end
    tolerance = 1.0e-10 * max(pressure, 1.0) + 1.0e-7
    for unused in 1:160
        value = _pressure(eta, c)
        f = value.P - pressure
        abs(f) <= tolerance && return eta
        if f < 0
            lo = eta
        else
            hi = eta
        end
        trial = eta - f / value.dp
        width = hi - lo
        if !isfinite(trial) || !(lo + 0.01 * width < trial < hi - 0.01 * width)
            trial = (lo + hi) / 2
        end
        if trial == eta
            return eta
        end
        eta = trial
    end
    return eta
end

function _density_roots(c, pressure, edges=_landscape(c))
    roots = Float64[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        _pressure((lo + hi) / 2, c).dp > 0 || continue
        pl = _pressure(lo, c).P
        ph = _pressure(hi, c).P
        pl <= pressure <= ph || continue
        eta = _bracketed_density(c, pressure, lo, hi)
        v = _pressure(eta, c)
        if isfinite(v.P) && v.dp > 0 && eta > 0 &&
           abs(v.P - pressure) <= 2.0e-8 * max(pressure, 1.0) + 2.0e-6
            if isempty(roots) || abs(eta - roots[end]) > 1.0e-10 * max(eta, roots[end])
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _select_density(c, pressure, phase)
    roots = _density_roots(c, pressure)
    isempty(roots) && error("No mechanically stable density root was resolved below close packing")
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    scores = [_helmholtz(eta, c) + _pressure(eta, c).Z - 1 -
              log(_pressure(eta, c).Z) for eta in roots]
    return roots[argmin(scores)]
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Returns absolute Z (not Z-1), pressure in Pa, and residual Helmholtz energy
relative to the ideal gas at the same T and density. Zero density is supported.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(T, xx, model)
    eta = rho * NUMBER_DENSITY_FACTOR * c.q[4]
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    v = _pressure(eta, c)
    a = _helmholtz(eta, c) * R * T
    all(isfinite, (v.P, v.Z, a, v.dp)) ||
        error("Nonfinite fixed-density EOS result")
    return (P_Pa=v.P, Z=v.Z, Ares_J_mol=a, converged=true,
            eta=eta, dP_drho=v.dp * NUMBER_DENSITY_FACTOR * c.q[4],
            mechanically_stable=v.dp > 0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "stable", "vapor", or "liquid". Vapor/liquid select the lowest/highest
mechanically stable density root. Stable minimizes homogeneous molar Gibbs
energy among these roots; it does not perform mixture phase-split stability.

Sres_J_mol_K is the same-density residual entropy used by the supplied public
table. Sres_TP_J_mol_K additionally gives the same-pressure convention of A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure in Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    selector = lowercase(String(phase))
    selector in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, model)
    eta = _select_density(c, pressure, selector)
    v = _chemical(eta, c)
    v.Z > 0 || error("The selected density has nonpositive compressibility")
    daT = imag(_a_at_density(complex(T, COMPLEX_STEP), v.rho, xx, model)) /
          COMPLEX_STEP
    ares = R * T * v.a
    hres = R * T * (-T * daT + v.Z - 1)
    sres = R * (-T * daT - v.a)
    sres_tp = sres + R * log(v.Z)
    gres_tp = R * T * (v.a + v.Z - 1 - log(v.Z))
    lnphi = v.mu .- log(v.Z)
    all(isfinite, (v.rho, v.Z, ares, hres, sres, sres_tp, gres_tp)) &&
        all(isfinite, lnphi) || error("Nonfinite homogeneous-state result")
    return (rho_mol_m3=v.rho,
            rho_mass_kg_m3=v.rho * sum(xx .* masses) / 1000,
            Z=v.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres_tp,
            Gres_TP_J_mol=gres_tp, lnphi=lnphi,
            P_Pa=v.P, eta=eta, converged=true,
            pressure_residual=(v.P - pressure) / pressure)
end

_logistic(t) = t >= 0 ? 1 / (1 + exp(-t)) : exp(t) / (1 + exp(t))
_logit(p) = log(p) - log1p(-p)

function _logsumexp(v)
    a = maximum(v)
    return a + log(sum(exp.(v .- a)))
end

# Bubble unknowns are log(eta_liquid), log(eta_vapor), and logit(y1).
# At a pure endpoint only the first two unknowns are needed.
# Chemical potentials are relative to ideal gas at the same T,rho.
# Their phase equality therefore includes log(rho_liquid/rho_vapor).
function _bubble_values(u, cL, active)
    length(u) in (2, 3) || return nothing
    all(isfinite, u) || return nothing
    (-80 < u[1] < log(ETA_MAX)) || return nothing
    (-80 < u[2] < log(ETA_MAX)) || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    if length(active) == 2
        abs(u[3]) < 32 || return nothing
        yy = _logistic(u[3])
        y = [yy, 1 - yy]
    else
        y = copy(cL.x)
    end
    cV = _prepare(cL.T, y, cL.model)
    l = _chemical(etaL, cL)
    v = _chemical(etaV, cV)
    l.rho > v.rho * 1.00001 || return nothing
    r = Float64[(l.P - v.P) / (R * cL.T * v.rho)]
    for i in active
        push!(r, log(l.rho / v.rho) + log(cL.x[i] / y[i]) +
                 l.mu[i] - v.mu[i])
    end
    all(isfinite, r) || return nothing
    return (residual=r, liquid=l, vapor=v, y=y, cV=cV,
            etaL=etaL, etaV=etaV)
end

function _bubble_newton(seed, cL, active)
    u = copy(seed)
    current = _bubble_values(u, cL, active)
    current === nothing && return nothing
    for iteration in 1:100
        r = current.residual
        nr = maximum(abs.(r))
        l, v = current.liquid, current.vapor
        if nr < 2.0e-9 && l.P > 0 && v.P > 0 &&
           l.dp > 0 && v.dp > 0 && l.rho > 1.001 * v.rho &&
           abs(l.P - v.P) / max(l.P, v.P) < 2.0e-8
            return (values=current, iterations=iteration)
        end
        n = length(u)
        jac = zeros(n, n)
        for j in 1:n
            h = 1.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            vp = _bubble_values(up, cL, active)
            vm = _bubble_values(um, cL, active)
            if vp !== nothing && vm !== nothing
                jac[:, j] = (vp.residual .- vm.residual) ./ (2 * h)
            elseif vp !== nothing
                jac[:, j] = (vp.residual .- r) ./ h
            elseif vm !== nothing
                jac[:, j] = (r .- vm.residual) ./ h
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        # Row equilibration improves the pressure/chemical-potential solve
        # when the initial vapor density is very small.
        scale = [max(maximum(abs.(jac[i, :])), 1.0) for i in 1:n]
        jscaled = jac ./ reshape(scale, n, 1)
        step = try
            -(jscaled \ (r ./ scale))
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        largest > 2.5 && (step .*= 2.5 / largest)
        merit = sum(abs2, r)
        accepted = false
        alpha = 1.0
        for unused in 1:25
            trial_u = u .+ alpha .* step
            trial = _bubble_values(trial_u, cL, active)
            if trial !== nothing &&
               sum(abs2, trial.residual) < merit * (1 - 1.0e-4 * alpha)
                u = trial_u
                current = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Re-solve both phase densities and check the physical outer branches.
# This also rejects the ubiquitous single-phase/trivial bubble solution.
function _finish_bubble(answer, cL, edgesL, active)
    answer === nothing && return nothing
    v = answer.values
    pressure = (v.liquid.P + v.vapor.P) / 2
    pressure > 0 || return nothing
    rootsL = _density_roots(cL, pressure, edgesL)
    rootsV = _density_roots(v.cV, pressure)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    etaL, etaV = last(rootsL), first(rootsV)
    abs(etaL / v.etaL - 1) < 1.0e-4 || return nothing
    abs(etaV / v.etaV - 1) < 1.0e-4 || return nothing
    l = _chemical(etaL, cL)
    g = _chemical(etaV, v.cV)
    l.Z > 0 && g.Z > 0 && l.rho > 1.001 * g.rho || return nothing
    lpL = l.mu .- log(l.Z)
    lpV = g.mu .- log(g.Z)
    fugacity_error = maximum(abs(log(cL.x[i] / v.y[i]) + lpL[i] - lpV[i])
                              for i in active)
    fugacity_error < 2.0e-7 || return nothing
    return (P_Pa=pressure, y_vapor=copy(v.y),
            rho_liquid_mol_m3=l.rho, rho_vapor_mol_m3=g.rho,
            converged=true, iterations=answer.iterations,
            fugacity_residual=fugacity_error,
            pressure_residual_liquid=(l.P - pressure) / pressure,
            pressure_residual_vapor=(g.P - pressure) / pressure,
            lnphi_liquid=lpL, lnphi_vapor=lpV)
end

function _attempt_bubble(etaL, y, pressure, cL, edgesL, active)
    cV = _prepare(cL.T, y, cL.model)
    rootsV = _density_roots(cV, pressure)
    rhoL = etaL / (NUMBER_DENSITY_FACTOR * cL.q[4])
    if isempty(rootsV)
        etaV = min(0.02, etaL * cV.q[4] / cL.q[4] * 0.05)
    else
        etaV = first(rootsV)
        rhoV = etaV / (NUMBER_DENSITY_FACTOR * cV.q[4])
        if rhoV >= rhoL / 1.01
            etaV = min(0.02, etaL * cV.q[4] / cL.q[4] * 0.05)
        end
    end
    seed = Float64[log(etaL), log(etaV)]
    length(active) == 2 && push!(seed, _logit(y[1]))
    answer = _bubble_newton(seed, cL, active)
    return _finish_bubble(answer, cL, edgesL, active)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from pressure and both component chemical
potential equalities. Pure composition endpoints are supported. Returns
converged=false, NaN pressure/densities, and a diagnostic when no distinct
physical vapor/liquid solution is resolved. No critical-property or vapor-
pressure correlations are required.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xx, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two component entries"))
    _masses(molar_mass_g_mol, 2)
    cL = _prepare(T, xx, model)
    edgesL = _landscape(cL)
    active = findall(v -> v > 0, xx)
    pscale = R * T / (NUMBER_DENSITY_FACTOR * cL.q[4])

    # These dimensionless initial pressures are search seeds, not fluid data.
    # Liquid chemical potentials subsequently provide an ideal-vapor estimate.
    pressures = pscale .* [0.01, 0.03, 0.08, 0.15, 0.005, 0.001,
                          0.3, 0.0001, 0.6, 1.0e-6, 1.0e-8]
    for edge in edgesL[2:(end - 1)]
        ps = _pressure(edge, cL).P
        if isfinite(ps) && ps > 0
            append!(pressures, ps .* [1.005, 1.05, 1.3, 2.0])
        end
    end

    for p0 in pressures
        roots = _density_roots(cL, p0, edgesL)
        isempty(roots) && continue
        etaL = last(roots)
        l = _chemical(etaL, cL)
        logs = [log(xx[i]) + l.mu[i] for i in active]
        logtotal = _logsumexp(logs)
        y = zeros(2)
        for (j, i) in enumerate(active)
            y[i] = exp(logs[j] - logtotal)
        end
        y ./= sum(y)
        if length(active) == 2
            # Keep logarithmic coordinates finite during initialization.
            y[1] = clamp(y[1], 1.0e-12, 1 - 1.0e-12)
            y[2] = 1 - y[1]
        end
        logp = log(R * T * l.rho) + logtotal
        pstart = p0
        if isfinite(logp) && -60 < logp < 40
            estimate = exp(logp)
            estimated_roots = _density_roots(cL, estimate, edgesL)
            if !isempty(estimated_roots)
                etaL = last(estimated_roots)
                pstart = estimate
            end
        end
        result = _attempt_bubble(etaL, y, pstart, cL, edgesL, active)
        result !== nothing && return result
    end

    # Independent vapor composition seeds provide a fallback for strongly
    # nonideal systems and for an unfavorable initial volatility estimate.
    if length(active) == 2
        for factor in (0.005, 0.02, 0.06, 0.12, 0.25)
            pressure = factor * pscale
            roots = _density_roots(cL, pressure, edgesL)
            isempty(roots) && continue
            for y1 in (0.02, 0.2, 0.5, 0.8, 0.98)
                result = _attempt_bubble(last(roots), [y1, 1 - y1], pressure,
                                         cL, edgesL, active)
                result !== nothing && return result
            end
        end
    end

    return (P_Pa=NaN, y_vapor=copy(xx), rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false,
            message="No distinct mechanically stable vapor/liquid bubble solution resolved; the state may be outside the two-phase region or too close to criticality.")
end

end