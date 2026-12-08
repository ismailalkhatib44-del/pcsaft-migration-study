module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, saturation_pressure

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)
const CS_STEP = 1e-20

# Gross and Sadowski (2001), Table 1; ascending powers of eta.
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

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    (isfinite(v) && v > 0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, n, name; positive=false)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    length(value) == n || throw(DimensionMismatch("$name must have length $n"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(value)
    all(isfinite, v) || throw(ArgumentError("$name must contain finite numbers"))
    if positive && !all(t -> t > 0, v)
        throw(ArgumentError("$name must contain positive numbers"))
    end
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij; mass=nothing)
    t = _positive_scalar(T, "temperature")
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    xx = _vector(x, n, "x")
    all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0 && abs(sx - 1) <= 1e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    mm = _vector(m, n, "m"; positive=true)
    ss = _vector(sigma, n, "sigma_A"; positive=true)
    ee = _vector(epsilon, n, "epsilon_K"; positive=true)
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n by $n"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    mw = mass === nothing ? nothing :
         _vector(mass, n, "molar_mass_g_mol"; positive=true)
    return t, xx, Model(mm, ss, ee, kk), mw
end

# This internal function deliberately does not normalize x:
# composition derivatives are unconstrained derivatives at fixed T and rho.
function _prepare(T, x, model::Model)
    n = length(x)
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    d = [model.sigma[i] *
         (1 - 0.12 * exp(-3 * model.epsilon[i] / T)) for i in 1:n]
    moments = ntuple(k -> sum(x[i] * model.m[i] * d[i]^(k - 1)
                              for i in 1:n), 4)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    ac = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bc = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)
    s1 = zero(T + mbar)
    s2 = zero(T + mbar)
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
              (1 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        s1 += w * eij
        s2 += w * eij^2
    end
    ceta = (pi / 6) * NUMBER_DENSITY_FACTOR * moments[4]
    return (T=T, x=x, model=model, d=d, mbar=mbar, moments=moments,
            ac=ac, bc=bc, s1=s1, s2=s2, ceta=ceta)
end

# Returns I and d(eta*I)/deta, using Horner evaluation.
function _poly(coeff, eta)
    integral = zero(eta + coeff[1])
    derivative = zero(integral)
    for j in 7:-1:1
        integral = integral * eta + coeff[j]
        derivative = derivative * eta + j * coeff[j]
    end
    return integral, derivative
end

# Reduced residual Helmholtz energy and total compressibility factor.
# Algebraic rearrangement of A.6 avoids divisions by density at rho=0.
function _terms(ctx, eta)
    q = 1 - eta
    m0, m1, m2, m3 = ctx.moments
    r12 = m1 * m2 / (m0 * m3)
    r3 = m2^3 / (m0 * m3^2)
    zeta2 = eta * m2 / m3
    ahs = 3 * eta * r12 / q + eta * r3 / q^2 +
          (r3 - 1) * log1p(-eta)
    zhs = eta / q + 3 * eta * r12 / q^2 +
          eta^2 * r3 * (3 - eta) / q^3
    ahc = ctx.mbar * ahs
    zhc = ctx.mbar * zhs
    for i in eachindex(ctx.x)
        h = ctx.d[i] / 2
        gm1 = eta / q + h * 3 * zeta2 / q^2 +
              h^2 * 2 * zeta2^2 / q^3
        g = 1 + gm1
        rhodg = eta / q^2 +
                h * (3 * zeta2 / q^2 + 6 * zeta2 * eta / q^3) +
                h^2 * (4 * zeta2^2 / q^3 + 6 * zeta2^2 * eta / q^4)
        w = ctx.x[i] * (ctx.model.m[i] - 1)
        ahc -= w * log1p(gm1)
        zhc -= w * rhodg / g
    end

    i1, j1 = _poly(ctx.ac, eta)
    i2, j2 = _poly(ctx.bc, eta)
    c1 = inv(1 + ctx.mbar * (8 * eta - 2 * eta^2) / q^4 +
             (1 - ctx.mbar) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (q * (2 - eta))^2)
    c2 = -c1^2 *
         (ctx.mbar * (-4 * eta^2 + 20 * eta + 8) / q^5 +
          (1 - ctx.mbar) *
          (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (q * (2 - eta))^3)
    number_density = 6 * eta / (pi * m3)
    adisp = -2 * pi * number_density * i1 * ctx.s1 -
            pi * number_density * ctx.mbar * c1 * i2 * ctx.s2
    zdisp = -2 * pi * number_density * j1 * ctx.s1 -
            pi * number_density * ctx.mbar *
            (c1 * j2 + c2 * eta * i2) * ctx.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

_pressure_eta(ctx, eta) =
    R * ctx.T * (eta / ctx.ceta) * _terms(ctx, eta).Z

# Dimensionless dP/drho divided by RT. Complex-step differentiation of
# the analytic pressure expression does not subtract neighboring values.
function _slope(ctx, eta)
    z = eta + im * CS_STEP
    return imag(z * _terms(ctx, z).Z) / CS_STEP
end

function _bracket_root(f, left, right; rtol=2e-13, ftol=0.0, maxiter=120)
    a, b = Float64(left), Float64(right)
    fa, fb = f(a), f(b)
    all(isfinite, (fa, fb)) || error("Nonfinite bracket endpoint")
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) || error("Root is not bracketed")
    for _ in 1:maxiter
        c = a + (b - a) / 2
        fc = f(c)
        isfinite(fc) || error("Nonfinite value during root solution")
        if abs(fc) <= ftol || c == a || c == b ||
           b - a <= rtol * max(abs(c), 1e-100)
            return c
        end
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
    end
    return a + (b - a) / 2
end

# Partition the isotherm at its stationary pressures. A logarithmic
# dilute grid and a dense linear grid avoid relying on an initial phase guess.
function _topology(ctx)
    grid = vcat([0.0],
                exp.(range(log(1e-12), log(0.02); length=120)),
                collect(range(0.02, ETA_MAX; length=900)))
    sort!(grid)
    unique!(grid)
    stationary = Float64[]
    oldeta = grid[1]
    oldf = _slope(ctx, oldeta)
    for eta in grid[2:end]
        f = _slope(ctx, eta)
        all(isfinite, (oldf, f)) ||
            error("Nonfinite pressure derivative on density search")
        if oldf == 0 && oldeta > 0
            push!(stationary, oldeta)
        elseif f == 0
            push!(stationary, eta)
        elseif signbit(f) != signbit(oldf)
            root = _bracket_root(e -> _slope(ctx, e), oldeta, eta)
            push!(stationary, root)
        end
        oldeta, oldf = eta, f
    end
    sort!(stationary)
    distinct = Float64[0.0]
    for e in stationary
        if e - distinct[end] > 2e-12 && e < ETA_MAX
            push!(distinct, e)
        end
    end
    push!(distinct, ETA_MAX)
    return distinct
end

# Returns mechanically stable roots as packing fractions, sorted ascending.
function _density_roots(ctx, P, breaks)
    roots = Float64[]
    for j in 1:(length(breaks) - 1)
        lo, hi = breaks[j], breaks[j + 1]
        _slope(ctx, (lo + hi) / 2) > 0 || continue
        f(e) = _pressure_eta(ctx, e) - P
        fl, fh = f(lo), f(hi)
        root = if fl == 0
            lo
        elseif fh == 0
            hi
        elseif signbit(fl) != signbit(fh)
            _bracket_root(f, lo, hi; ftol=2e-12 * P)
        else
            continue
        end
        if root > 0 && _slope(ctx, root) > 0
            if isempty(roots) ||
               abs(root - roots[end]) > 1e-9 * max(root, 1e-100)
                push!(roots, root)
            end
        end
    end
    return roots
end

function _gibbs(ctx, eta)
    terms = _terms(ctx, eta)
    terms.Z > 0 || return Inf
    return terms.a + terms.Z - 1 - log(terms.Z)
end

# A.32-A.33, differentiated from A.4 and A.10 themselves.
# This includes the explicit -(m_k-1)*log(g_kk) derivative in A.4.
function _chemical(ctx, rho)
    eta = rho * ctx.ceta
    terms = _terms(ctx, eta)
    n = length(ctx.x)
    gradient = zeros(n)
    if n > 1
        for i in 1:n
            xc = ComplexF64.(ctx.x)
            xc[i] += im * CS_STEP
            cc = _prepare(ctx.T, xc, ctx.model)
            gradient[i] = imag(_terms(cc, rho * cc.ceta).a) / CS_STEP
        end
    end
    projection = sum(ctx.x .* gradient)
    mu = [terms.a + terms.Z - 1 + gradient[i] - projection for i in 1:n]
    return (a=terms.a, Z=terms.Z, mu=mu, eta=eta)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, lnphi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at specified molar density in mol/m^3.
Zero density is accepted as the ideal-gas limit. Negative pressures on
metastable or unstable isotherm portions are valid EOS evaluations.
"""
function evaluate_pressure(T, rho, x, m, sigma_A, epsilon_K, kij)
    t, xx, model, _ = _inputs(T, x, m, sigma_A, epsilon_K, kij)
    rho isa Real || throw(ArgumentError("density must be real"))
    r = Float64(rho)
    (isfinite(r) && r >= 0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    ctx = _prepare(t, xx, model)
    eta = r * ctx.ceta
    eta < ETA_MAX || throw(DomainError(r, "density exceeds the packing limit"))
    terms = _terms(ctx, eta)
    pressure = r * R * t * terms.Z
    energy = R * t * terms.a
    ok = all(isfinite, (pressure, terms.Z, energy))
    return (P_Pa=pressure, Z=terms.Z, Ares_J_mol=energy,
            eta=eta, mechanically_stable=_slope(ctx, eta) > 0,
            converged=ok)
end

"""
    evaluate_state(T, P, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Select the lowest-density root for "vapor", highest-density root for
"liquid", or minimum homogeneous Gibbs energy root for "stable".
Sres_J_mol_K follows the supplied public table's equal-T,equal-density
ideal-gas reference. Sres_TP_J_mol_K supplies the equal-T,equal-P reference.
"""
function evaluate_state(T, P, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    t, xx, model, mw = _inputs(T, x, m, sigma_A, epsilon_K, kij;
                               mass=molar_mass_g_mol)
    p = _positive_scalar(P, "pressure")
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ctx = _prepare(t, xx, model)
    roots = _density_roots(ctx, p, _topology(ctx))
    isempty(roots) && return _failed_state(length(xx), "No stable density root found")
    index = ph == "vapor" ? 1 :
            ph == "liquid" ? length(roots) :
            argmin([_gibbs(ctx, e) for e in roots])
    eta = roots[index]
    rho = eta / ctx.ceta
    chem = _chemical(ctx, rho)
    chem.Z > 0 ||
        return _failed_state(length(xx), "Nonpositive compressibility factor")
    ct = _prepare(t + im * CS_STEP, xx, model)
    aT = imag(_terms(ct, rho * ct.ceta).a) / CS_STEP
    ares = R * t * chem.a
    hres = R * t * (chem.Z - 1 - t * aT)
    sres = R * (-chem.a - t * aT)
    stp = sres + R * log(chem.Z)
    lnphi = chem.mu .- log(chem.Z)
    residual = R * t * rho * chem.Z - p
    ok = all(isfinite, (rho, chem.Z, ares, hres, sres, stp)) &&
         all(isfinite, lnphi) &&
         abs(residual) <= max(1e-5, 2e-8 * p)
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(xx .* mw) / 1000,
            Z=chem.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=stp,
            lnphi=lnphi, P_Pa=p, eta=eta, phase=ph,
            density_root_count=length(roots),
            pressure_residual_Pa=residual, converged=ok,
            message=ok ? "ok" : "Density solution failed residual check")
end

function _one_component(model, i)
    return Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
                 zeros(1, 1))
end

_failed_saturation() =
    (P_Pa=NaN, rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false)

function _pure_saturation(T, model)
    ctx = _prepare(T, [1.0], model)
    breaks = _topology(ctx)
    length(breaks) >= 4 || return _failed_saturation()
    difference(q) = begin
        pressure = exp(q)
        roots = _density_roots(ctx, pressure, breaks)
        length(roots) >= 2 || return NaN
        _gibbs(ctx, roots[end]) - _gibbs(ctx, roots[1])
    end
    for j in 1:(length(breaks) - 1)
        elo, ehi = breaks[j], breaks[j + 1]
        _slope(ctx, (elo + ehi) / 2) < 0 || continue
        pmax = _pressure_eta(ctx, elo)
        pmin = _pressure_eta(ctx, ehi)
        pmax > 0 || continue
        margin = max((pmax - pmin) * 1e-9, pmax * 1e-12)
        plow = max(pmin + margin, pmax * 1e-12)
        phigh = pmax - margin
        0 < plow < phigh || continue
        previous_q = NaN
        previous_f = NaN
        for q in range(log(plow), log(phigh); length=70)
            f = difference(q)
            if isfinite(f) && isfinite(previous_f) &&
               (f == 0 || signbit(f) != signbit(previous_f))
                qstar = f == 0 ? q :
                        _bracket_root(difference, previous_q, q; ftol=2e-11)
                pstar = exp(qstar)
                roots = _density_roots(ctx, pstar, breaks)
                if length(roots) >= 2 && abs(difference(qstar)) < 1e-7
                    return (P_Pa=pstar,
                            rho_liquid_mol_m3=roots[end] / ctx.ceta,
                            rho_vapor_mol_m3=roots[1] / ctx.ceta,
                            converged=true)
                end
            end
            previous_q, previous_f = q, f
        end
    end
    return _failed_saturation()
end

"""
    saturation_pressure(T, m, sigma_A, epsilon_K)

Additional scalar pure-fluid coexistence interface. Returns converged=false
when no distinct vapor-liquid coexistence solution is found.
"""
function saturation_pressure(T, m::Real, sigma_A::Real, epsilon_K::Real)
    t, _, model, _ = _inputs(T, [1.0], [m], [sigma_A], [epsilon_K], zeros(1, 1))
    return _pure_saturation(t, model)
end

function _fractions(w)
    if w >= 0
        e = exp(-w)
        return [1 / (1 + e), e / (1 + e)]
    end
    e = exp(w)
    return [e / (1 + e), 1 / (1 + e)]
end

# The unknowns are log(rhoL), log(rhoV), and log(y1/y2).
# Chemical potentials use ln(rho*x_i)+mu_res_i. Species ideal reference
# terms depend only on T and cancel between the two phases.
function _bubble_residual(q, ctxL)
    all(isfinite, q) || return nothing
    (abs(q[1]) < 200 && abs(q[2]) < 200 && abs(q[3]) < 650) ||
        return nothing
    q[1] - q[2] > 1e-5 || return nothing
    rhoL, rhoV = exp(q[1]), exp(q[2])
    y = _fractions(q[3])
    ctxV = _prepare(ctxL.T, y, ctxL.model)
    etaL, etaV = rhoL * ctxL.ceta, rhoV * ctxV.ceta
    (0 < etaL < ETA_MAX && 0 < etaV < ETA_MAX) || return nothing
    cL = _chemical(ctxL, rhoL)
    cV = _chemical(ctxV, rhoV)
    f = [10 * (cL.Z - (rhoV / rhoL) * cV.Z),
         q[1] - q[2] + log(ctxL.x[1]) - log(y[1]) + cL.mu[1] - cV.mu[1],
         q[1] - q[2] + log(ctxL.x[2]) - log(y[2]) + cL.mu[2] - cV.mu[2]]
    all(isfinite, f) || return nothing
    pL = R * ctxL.T * rhoL * cL.Z
    pV = R * ctxL.T * rhoV * cV.Z
    info = (rhoL=rhoL, rhoV=rhoV, y=y, ctxV=ctxV,
            etaL=etaL, etaV=etaV, pL=pL, pV=pV)
    return f, info
end

function _bubble_newton(ctxL, qstart)
    q = copy(qstart)
    for iteration in 1:90
        current = _bubble_residual(q, ctxL)
        current === nothing && return nothing
        f, info = current
        err = norm(f, Inf)
        pscale = max(abs(info.pL), abs(info.pV))
        if err < 2e-9 && info.pL > 0 && info.pV > 0 &&
           abs(info.pL - info.pV) <= max(1e-5, 2e-7 * pscale)
            if _slope(ctxL, info.etaL) > 0 &&
               _slope(info.ctxV, info.etaV) > 0 &&
               info.etaL > info.etaV
                return (info=info, iterations=iteration, residual=err)
            end
            return nothing
        end
        jac = zeros(3, 3)
        step = 2e-5
        for j in 1:3
            qp, qm = copy(q), copy(q)
            qp[j] += step
            qm[j] -= step
            plus = _bubble_residual(qp, ctxL)
            minus = _bubble_residual(qm, ctxL)
            if plus !== nothing && minus !== nothing
                jac[:, j] = (plus[1] - minus[1]) / (2 * step)
            elseif plus !== nothing
                jac[:, j] = (plus[1] - f) / step
            elseif minus !== nothing
                jac[:, j] = (f - minus[1]) / step
            else
                return nothing
            end
        end
        delta = try
            -(jac \ f)
        catch
            return nothing
        end
        all(isfinite, delta) || return nothing
        scale = max(1.0, abs(delta[1]) / 0.8,
                    abs(delta[2]) / 0.8, abs(delta[3]) / 3)
        delta ./= scale
        accepted = false
        alpha = 1.0
        for _ in 1:22
            trialq = q + alpha * delta
            trial = _bubble_residual(trialq, ctxL)
            if trial !== nothing &&
               norm(trial[1], Inf) < err * (1 - 1e-4 * alpha)
                q = trialq
                accepted = true
                break
            end
            alpha /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium using pressure and
component chemical-potential equality. Distinct, mechanically stable
liquid and vapor roots are required; trivial identical-phase solutions
are rejected.
"""
function bubble_point(T, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    t, x, model, _ = _inputs(T, x_liquid, m, sigma_A, epsilon_K, kij;
                             mass=molar_mass_g_mol)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))

    if any(v -> v == 0, x)
        i = x[1] > 0 ? 1 : 2
        sat = _pure_saturation(t, _one_component(model, i))
        sat.converged ||
            return _failed_bubble("No pure-component coexistence at this endpoint")
        return (P_Pa=sat.P_Pa, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
                converged=true, message="Pure-component endpoint")
    end

    ctxL = _prepare(t, x, model)
    topologyL = _topology(ctxL)
    virtual_pressures = zeros(2)
    for i in 1:2
        pure = _one_component(model, i)
        sat = _pure_saturation(t, pure)
        cp = _prepare(t, [1.0], pure)
        virtual_pressures[i] = sat.converged ? sat.P_Pa : 0.03 * R * t / cp.ceta
    end
    weights = x .* virtual_pressures
    pbase = sum(weights)
    ybase = weights / pbase
    anchors = Tuple{Float64,Vector{Float64}}[(pbase, ybase)]

    # A low-pressure liquid chemical-potential estimate supplies a Henry-law
    # style starting point when a pure constituent is supercritical.
    lowroots = _density_roots(ctxL, max(1e-4, pbase * 1e-4), topologyL)
    if !isempty(lowroots) && lowroots[end] > 0.1
        rho0 = lowroots[end] / ctxL.ceta
        chemical0 = _chemical(ctxL, rho0)
        fugacity0 = [R * t * rho0 * x[i] *
                     exp(clamp(chemical0.mu[i], -100.0, 100.0)) for i in 1:2]
        p0 = sum(fugacity0)
        if isfinite(p0) && p0 > 0 && all(v -> v > 0, fugacity0)
            push!(anchors, (p0, fugacity0 / p0))
        end
    end

    seeds = Tuple{Float64,Vector{Float64},Float64}[]
    for (pressure, y) in anchors
        for factor in (1.0, 0.25, 4.0, 0.05, 12.0)
            push!(seeds, (pressure * factor, copy(y), 0.4))
        end
    end
    for y in (copy(x), [0.95, 0.05], [0.05, 0.95])
        for eta0 in (0.30, 0.50)
            push!(seeds, (pbase, copy(y), eta0))
        end
    end

    for (pguess, yguess, eta0) in seeds
        (isfinite(pguess) && pguess > 0 && all(v -> v > 0, yguess)) ||
            continue
        roots = _density_roots(ctxL, pguess, topologyL)
        etaL = !isempty(roots) && roots[end] > 0.08 ? roots[end] : eta0
        rhoL = etaL / ctxL.ceta
        cv = _prepare(t, yguess, model)
        rhoV = min(pguess / (R * t), 0.12 / cv.ceta, 0.7 * rhoL)
        rhoV > 0 || continue
        initial = [log(rhoL), log(rhoV), log(yguess[1]) - log(yguess[2])]
        solved = _bubble_newton(ctxL, initial)
        solved === nothing && continue
        info = solved.info
        pressure = (info.pL + info.pV) / 2

        # Independently verify the phase branches at the final pressure.
        lroots = _density_roots(ctxL, pressure, topologyL)
        vroots = _density_roots(info.ctxV, pressure, _topology(info.ctxV))
        (isempty(lroots) || isempty(vroots)) && continue
        rhoLcheck = lroots[end] / ctxL.ceta
        rhoVcheck = vroots[1] / info.ctxV.ceta
        if abs(rhoLcheck / info.rhoL - 1) > 3e-5 ||
           abs(rhoVcheck / info.rhoV - 1) > 3e-5
            continue
        end
        return (P_Pa=pressure, y_vapor=info.y / sum(info.y),
                rho_liquid_mol_m3=info.rhoL,
                rho_vapor_mol_m3=info.rhoV,
                converged=true, iterations=solved.iterations,
                equilibrium_residual=solved.residual,
                pressure_mismatch_Pa=info.pL - info.pV,
                message="ok")
    end
    return _failed_bubble("No distinct stable vapor-liquid solution found")
end

end