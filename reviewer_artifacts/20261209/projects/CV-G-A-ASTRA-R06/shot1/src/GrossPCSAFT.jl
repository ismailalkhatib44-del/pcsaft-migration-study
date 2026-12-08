module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0)) - 1.0e-10
const DIFFERENTIATION_STEP = 1.0e-20

# Gross's supplied Fortran coefficients, retaining its full precision.
# Each row contains the constant, first chain correction, and second correction.
const ACOEFF = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BCOEFF = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    w = Float64(v)
    isfinite(w) && w > 0 || throw(ArgumentError("$name is outside Float64 range"))
    return w
end

function real_vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) || throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$name must contain finite values"))
    return w
end

function inputs(x, m, sigma, epsilon, kij)
    xx = real_vector(x, "x")
    mm = real_vector(m, "m")
    ss = real_vector(sigma, "sigma_A")
    ee = real_vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have equal lengths"))
    all(t -> t >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(t -> t > 0, ee) || throw(ArgumentError("energy parameters must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    all(t -> t isa Real, kij) || throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    maximum(abs.(kk - transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have zero diagonal"))
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    return xx, Model(mm, ss, ee, kk)
end

function masses(v, n)
    mw = real_vector(v, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar mass vector has incorrect length"))
    all(t -> t > 0, mw) || throw(ArgumentError("molar masses must be positive"))
    return mw
end

# This internal function deliberately does not normalize composition.
# Independent composition derivatives are required by Appendix A.33.
function prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * model.m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6) *
               sum(x[i] * model.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    ac = ntuple(j -> ACOEFF[j][1] + f1 * ACOEFF[j][2] +
                     f2 * ACOEFF[j][3], 7)
    bc = ntuple(j -> BCOEFF[j][1] + f1 * BCOEFF[j][2] +
                     f2 * BCOEFF[j][3], 7)
    s1 = zero(mb + T)
    s2 = zero(mb + T)
    for i in 1:n, j in 1:n
        sig = (model.sigma[i] + model.sigma[j]) / 2
        energy = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
                 (1 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sig^3
        s1 += weight * energy
        s2 += weight * energy^2
    end
    chain = [x[i] * (model.m[i] - 1) for i in 1:n]
    return (d=d, mb=mb, c=c, ac=ac, bc=bc, s1=s1, s2=s2, chain=chain)
end

# Polynomial and its derivative, without negative powers at zero density.
function polynomial(c, t)
    v = c[7]
    dv = zero(v + t)
    for j in 6:-1:1
        dv = dv * t + v
        v = v * t + c[j]
    end
    return v, dv
end

# rho is molecular number density in angstrom^-3.
# The moment-ratio form removes the apparent 0/0 singularities of A.6.
function az(p, rho)
    c0, c1, c2, c3 = p.c
    eta = rho * c3
    w = 1 - eta
    z2 = rho * c2

    ahs = 3 * rho * c1 * c2 / (c0 * w) +
          rho * c2^3 / (c0 * c3 * w^2) +
          (c2^3 / (c0 * c3^2) - 1) * log1p(-eta)
    zhs = eta / w + 3 * rho * c1 * c2 / (c0 * w^2) +
          rho^2 * c2^3 * (3 - eta) / (c0 * w^3)

    achain = zero(ahs)
    zchain = zero(zhs)
    for i in eachindex(p.d)
        q = p.d[i] * z2 / 2
        gm1 = eta / w + 3 * q / w^2 + 2 * q^2 / w^3
        g = 1 + gm1
        rhodg = eta / w^2 + 3 * q / w^2 +
                6 * q * eta / w^3 + 4 * q^2 / w^3 +
                6 * q^2 * eta / w^4
        achain -= p.chain[i] * log1p(gm1)
        zchain -= p.chain[i] * rhodg / g
    end

    i1, di1 = polynomial(p.ac, eta)
    i2, di2 = polynomial(p.bc, eta)

    # A.11 requires the reciprocal, as noted in the supplied Fortran.
    denominator = 1 + p.mb * (8 * eta - 2 * eta^2) / w^4 +
                  (1 - p.mb) *
                  (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
                  (w * (2 - eta))^2
    C1 = 1 / denominator
    C2 = -C1^2 * (
        p.mb * (-4 * eta^2 + 20 * eta + 8) / w^5 +
        (1 - p.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (w * (2 - eta))^3
    )

    adisp = -2 * pi * rho * i1 * p.s1 -
             pi * rho * p.mb * C1 * i2 * p.s2
    zdisp = -2 * pi * rho * (i1 + eta * di1) * p.s1 -
             pi * rho * p.mb * p.s2 *
             (C1 * (i2 + eta * di2) + C2 * eta * i2)

    return (a=p.mb * ahs + achain + adisp,
            Z=1 + p.mb * zhs + zchain + zdisp)
end

function pressure_eta(p, T, eta)
    rho = eta / p.c[4]
    return az(p, rho).Z * rho * R * T / NUMBER_DENSITY_FACTOR
end

function pressure_slope(p, T, eta)
    h = DIFFERENTIATION_STEP
    return imag(pressure_eta(p, T, complex(eta, h))) / h
end

# Bisection preserves a sign-changing bracket and has a finite iteration bound.
function bisect(f, lo, hi, flo, fhi; ftol=0.0)
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    for iteration in 1:110
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite value in root bracket"))
        if abs(fm) <= ftol || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return (lo + hi) / 2
end

# Locate spinodals first, then solve pressure on each monotone interval.
# Stable roots are returned in ascending density order.
function density_roots(p, T, P)
    grid = vcat(0.0,
                exp.(range(log(1.0e-14), log(0.02); length=90)),
                collect(range(0.02, ETA_LIMIT; length=481)))
    sort!(grid)
    unique!(grid)
    turns = Float64[]
    oldeta = grid[1]
    oldslope = pressure_slope(p, T, oldeta)
    for eta in grid[2:end]
        slope = pressure_slope(p, T, eta)
        if isfinite(slope) && isfinite(oldslope)
            if slope == 0
                push!(turns, eta)
            elseif oldslope != 0 && signbit(slope) != signbit(oldslope)
                root = bisect(e -> pressure_slope(p, T, e),
                              oldeta, eta, oldslope, slope)
                push!(turns, root)
            end
        end
        oldeta, oldslope = eta, slope
    end
    edges = sort!(unique!(vcat(0.0, turns, ETA_LIMIT)))
    roots = Float64[]
    f(e) = pressure_eta(p, T, e) - P
    tol = max(1.0e-7, 1.0e-11 * P)
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        flo, fhi = f(lo), f(hi)
        isfinite(flo) && isfinite(fhi) || continue
        candidate = if abs(flo) <= tol
            lo
        elseif abs(fhi) <= tol
            hi
        elseif signbit(flo) != signbit(fhi)
            bisect(f, lo, hi, flo, fhi; ftol=tol)
        else
            continue
        end
        if candidate > 0 && pressure_slope(p, T, candidate) > 0 &&
           abs(f(candidate)) <= max(1.0e-5, 1.0e-8 * P)
            if isempty(roots) || abs(candidate - roots[end]) > 1.0e-10
                push!(roots, candidate)
            end
        end
    end
    return roots
end

# Complex-step differentiation of an analytic Helmholtz expression.
# It avoids subtractive cancellation and the printed derivative omissions.
function chemical(T, rho, x, model, p=prepare(T, x, model))
    state = az(p, rho)
    n = length(x)
    derivatives = zeros(n)
    if n > 1
        h = DIFFERENTIATION_STEP
        for i in 1:n
            xc = complex.(x)
            xc[i] += complex(0.0, h)
            derivatives[i] = imag(az(prepare(T, xc, model), rho).a) / h
        end
    end
    correction = sum(x[i] * derivatives[i] for i in 1:n)
    mu = [state.a + state.Z - 1 + derivatives[i] - correction for i in 1:n]
    P = state.Z * rho * R * T / NUMBER_DENSITY_FACTOR
    return (a=state.a, Z=state.Z, mu=mu, P=P, rho=rho)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous fixed-density state. Density is mol/m³; sigma is Å.
Zero density is accepted and returns the exact ideal-gas limit.
Negative calculated pressures are valid homogeneous EOS evaluations.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    isfinite(rho_mol_m3) && rho_mol_m3 >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    density = Float64(rho_mol_m3)
    isfinite(density) || throw(ArgumentError("density is outside Float64 range"))
    xx, model = inputs(x, m, sigma_A, epsilon_K, kij)
    p = prepare(T, xx, model)
    rho = density * NUMBER_DENSITY_FACTOR
    eta = rho * p.c[4]
    0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction exceeds the physical domain"))
    q = az(p, rho)
    P = q.Z * density * R * T
    A = R * T * q.a
    return (P_Pa=P, Z=q.Z, Ares_J_mol=A, eta=eta,
            converged=all(isfinite, (P, q.Z, A)))
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the density and return residual properties and fugacity coefficients.
`phase` is "vapor", "liquid", or "stable". The last chooses the minimum
Gibbs-energy mechanically stable root at the specified composition.
`Sres_J_mol_K` uses the same-temperature, same-density ideal-gas reference.
`Sres_TP_J_mol_K` uses the same-temperature, same-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "temperature")
    P = positive_scalar(P_Pa, "pressure")
    xx, model = inputs(x, m, sigma_A, epsilon_K, kij)
    mw = masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    ph = lowercase(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = prepare(T, xx, model)
    roots = density_roots(p, T, P)
    isempty(roots) &&
        throw(ErrorException("no converged mechanically stable density root found"))
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        g = map(roots) do e
            q = az(p, e / p.c[4])
            q.Z > 0 ? q.a + q.Z - 1 - log(q.Z) : Inf
        end
        roots[argmin(g)]
    end
    rho = eta / p.c[4]
    q = chemical(T, rho, xx, model, p)
    q.Z > 0 || throw(ErrorException("selected state has nonpositive compressibility"))
    hstep = DIFFERENTIATION_STEP * T
    dadt = imag(az(prepare(complex(T, hstep), xx, model), rho).a) / hstep
    lnphi = q.mu .- log(q.Z)
    A = R * T * q.a
    H = R * T * (-T * dadt + q.Z - 1)

    # The disclosed entropy references use s^res(T,v) = -dA^res/dT at v,x.
    # A.47 relates it to s^res(T,P): s^res(T,P) = s^res(T,v) + R*log(Z).
    S = R * (-T * dadt - q.a)
    S_TP = S + R * log(q.Z)
    G = R * T * (q.a + q.Z - 1 - log(q.Z))
    density = rho / NUMBER_DENSITY_FACTOR
    massdensity = density * sum(xx .* mw) / 1000
    residual = (q.P - P) / P
    success = all(isfinite, (density, q.Z, A, H, S, S_TP, G)) &&
              all(isfinite, lnphi) && abs(q.P - P) <= max(1.0e-5, 1.0e-8 * P)
    return (rho_mol_m3=density, rho_mass_kg_m3=massdensity,
            Z=q.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=S_TP,
            Gres_J_mol=G, lnphi=lnphi, phi=exp.(lnphi),
            P_Pa=q.P, eta=eta, pressure_residual=residual,
            density_root_count=length(roots), converged=success)
end

logistic(u) = u >= 0 ? 1 / (1 + exp(-u)) : exp(u) / (1 + exp(u))
logit(v) = log(v) - log1p(-v)

# Coexistence uses equality of pressure and total chemical potentials.
# log(rho*x_i) + mu_i^res remains well defined while trial pressures
# are negative, unlike log(phi). Temperature-dependent ideal terms cancel.
function coexistence(u, T, x, model, pL, pscale)
    etaL = ETA_LIMIT * logistic(u[1])
    etaV = ETA_LIMIT * logistic(u[2])
    y = if length(x) == 1
        [1.0]
    else
        y1 = logistic(u[3])
        [y1, 1 - y1]
    end
    pV = prepare(T, y, model)
    rhoL = etaL / pL.c[4]
    rhoV = etaV / pV.c[4]
    L = chemical(T, rhoL, x, model, pL)
    V = chemical(T, rhoV, y, model, pV)
    r = Vector{Float64}(undef, length(x) + 1)
    r[1] = (L.P - V.P) / pscale
    for i in eachindex(x)
        r[i + 1] = log(rhoL / rhoV) + log(x[i]) - log(y[i]) +
                   L.mu[i] - V.mu[i]
    end
    return (r=r, L=L, V=V, y=y, etaL=etaL, etaV=etaV, pV=pV)
end

function admissible_trial(q)
    return all(isfinite, q.r) && q.L.rho > 1.00001 * q.V.rho &&
           q.etaL > q.etaV
end

function coexistence_newton(u0, T, x, model, pL, pscale)
    u = copy(u0)
    f(v) = coexistence(v, T, x, model, pL, pscale)
    q = f(u)
    admissible_trial(q) || return nothing
    for iteration in 1:100
        residual = maximum(abs.(q.r))
        residual < 2.0e-10 && return (q=q, iterations=iteration)
        n = length(u)
        J = Matrix{Float64}(undef, n, n)
        for j in 1:n
            h = 1.0e-5 * max(1.0, abs(u[j]))
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            J[:, j] = (f(up).r - f(um).r) / (2 * h)
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ q.r)
        catch err
            if err isa SingularException
                return nothing
            end
            rethrow()
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        largest > 2.5 && (step .*= 2.5 / largest)
        accepted = false
        alpha = 1.0
        for trial in 1:22
            unew = u + alpha * step
            if maximum(abs.(unew)) < 32
                candidate = f(unew)
                if admissible_trial(candidate) &&
                   maximum(abs.(candidate.r)) < residual * (1 - 1.0e-4 * alpha)
                    u, q = unew, candidate
                    accepted = true
                    break
                end
            end
            alpha /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function solve_bubble(T, x, model)
    pL = prepare(T, x, model)
    pscale = 0.01 * R * T / (NUMBER_DENSITY_FACTOR * pL.c[4])
    n = length(x)
    ys = if n == 1
        [1.0]
    else
        light = model.m[1] * model.epsilon[1] <= model.m[2] * model.epsilon[2]
        preferred = light ? max(0.95, (1 + x[1]) / 2) : min(0.05, x[1] / 2)
        other = light ? min(0.05, x[1] / 2) : max(0.95, (1 + x[1]) / 2)
        shift = clamp(4 * (model.m[2] * model.epsilon[2] -
                           model.m[1] * model.epsilon[1]) / T, -12.0, 12.0)
        estimate = logistic(logit(x[1]) + shift)
        [clamp(preferred, 1.0e-12, 1 - 1.0e-12),
         clamp(estimate, 1.0e-12, 1 - 1.0e-12),
         clamp(other, 1.0e-12, 1 - 1.0e-12)]
    end

    # Generic starts in packing fraction, independent of component names.
    for ystart in ys, etaL in (0.44, 0.33, 0.53),
        etaV in (0.008, 0.035, 0.085, 0.16, 0.001)
        u = [logit(etaL / ETA_LIMIT), logit(etaV / ETA_LIMIT)]
        n == 2 && push!(u, logit(ystart))
        result = coexistence_newton(u, T, x, model, pL, pscale)
        result === nothing && continue
        q = result.q
        P = (q.L.P + q.V.P) / 2
        isfinite(P) && P > 0 || continue
        q.L.rho > 1.005 * q.V.rho || continue
        abs(q.L.P - q.V.P) <= max(1.0e-4, P * 1.0e-8) || continue
        pressure_slope(pL, T, q.etaL) > 0 || continue
        pressure_slope(q.pV, T, q.etaV) > 0 || continue

        # Exclude unstable and incorrect density branches before reporting success.
        rootsL = density_roots(pL, T, P)
        rootsV = density_roots(q.pV, T, P)
        isempty(rootsL) && continue
        isempty(rootsV) && continue
        abs(last(rootsL) - q.etaL) <= 2.0e-6 || continue
        abs(first(rootsV) - q.etaV) <= 2.0e-6 || continue
        return (P_Pa=P, y_vapor=q.y,
                rho_liquid_mol_m3=q.L.rho / NUMBER_DENSITY_FACTOR,
                rho_vapor_mol_m3=q.V.rho / NUMBER_DENSITY_FACTOR,
                converged=true, iterations=result.iterations,
                pressure_residual_liquid=(q.L.P - P) / P,
                pressure_residual_vapor=(q.V.P - P) / P,
                chemical_potential_residual=copy(q.r[2:end]),
                message="converged")
    end
    return bubble_failure(n, "no distinct stable vapor-liquid solution converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from explicit parameters. Pure endpoints and
single-component saturation are also supported. A failed search returns
`converged=false`; it never reports a homogeneous solution as coexistence.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "temperature")
    x, model = inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    masses(molar_mass_g_mol, length(x))
    active = findall(t -> t > 0, x)
    if length(x) == 2 && length(active) == 1
        i = only(active)
        pure = Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
        result = solve_bubble(T, [1.0], pure)
        y = result.converged ? copy(x) : fill(NaN, 2)
        return merge(result, (y_vapor=y,))
    end
    return solve_bubble(T, x, model)
end

end