module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, k_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const k_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)
const CS_STEP = 1e-20

# Gross and Sadowski (2001), Table 1. Index 1 represents polynomial order 0.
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

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

function _scalar(v, label; positive=true)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) || throw(ArgumentError("$label must be finite"))
    if positive
        w > 0 || throw(ArgumentError("$label must be positive"))
    end
    return w
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$label must contain finite numbers"))
    return w
end

function _positive_vector(v, label, n)
    w = _vector(v, label)
    length(w) == n || throw(ArgumentError("$label has the wrong length"))
    all(t -> t > 0, w) || throw(ArgumentError("$label must be positive"))
    return w
end

function _prepare(T, x, m, sigma, epsilon, kij)
    temperature = _scalar(T, "temperature")
    composition = _vector(x, "composition")
    n = length(composition)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(t -> t >= 0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(composition)
    abs(sx - 1) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= sx
    segments = _positive_vector(m, "segment numbers", n)
    diameters = _positive_vector(sigma, "sigma_A", n)
    energies = _positive_vector(epsilon, "epsilon_K", n)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    interaction = Float64.(kij)
    all(isfinite, interaction) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interaction[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        interaction[i, i] = 0.0
        for j in (i + 1):n
            abs(interaction[i, j] - interaction[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            a = (interaction[i, j] + interaction[j, i]) / 2
            interaction[i, j] = a
            interaction[j, i] = a
        end
    end
    return temperature, composition, Model(segments, diameters, energies, interaction)
end

# This internal function intentionally does not normalize composition.
# Unconstrained mole-fraction derivatives are taken at fixed molar density.
function _context(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * model.m[i] for i in 1:n)
    s1 = sum(x[i] * model.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * model.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * model.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    mix1 = zero(T + x[1])
    mix2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) *
              (1 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        mix1 += weight * eij
        mix2 += weight * eij^2
    end
    vcoef = (pi / 6) * NUMBER_DENSITY_FACTOR * s3
    return (T=T, x=x, model=model, d=d, mbar=s0,
            s0=s0, s1=s1, s2=s2, s3=s3,
            a=a, b=b, mix1=mix1, mix2=mix2, vcoef=vcoef)
end

# A single analytic kernel for real and complex arguments.
# a = Ares/(RT), and Z includes the ideal-gas contribution.
function _evaluate(c, eta)
    u = 1 - eta
    q0 = c.s0 / c.s3
    q1 = c.s1 / c.s3
    q2 = c.s2 / c.s3
    z2 = eta * q2
    ratio12 = q1 * q2 / q0
    ratio222 = q2^3 / q0

    # Algebraic rearrangement of A.6: finite and accurate at eta = 0.
    ahs = 3 * eta * ratio12 / u +
          eta * ratio222 / u^2 +
          (ratio222 - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * ratio12 / u^2 +
          eta^2 * ratio222 * (3 - eta) / u^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2
        gminus1 = eta / u + h * 3 * z2 / u^2 +
                  h^2 * 2 * z2^2 / u^3
        rhodg = eta / u^2 +
                h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
                h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        chain = c.x[i] * (c.model.m[i] - 1)
        ahc -= chain * log1p(gminus1)
        zhc -= chain * rhodg / (1 + gminus1)
    end

    I1 = c.a[7]
    I2 = c.b[7]
    J1 = 7 * c.a[7]
    J2 = 7 * c.b[7]
    for i in 6:-1:1
        I1 = I1 * eta + c.a[i]
        I2 = I2 * eta + c.b[i]
        J1 = J1 * eta + i * c.a[i]
        J2 = J2 * eta + i * c.b[i]
    end

    C1 = 1 / (1 + c.mbar * (8 * eta - 2 * eta^2) / u^4 +
         (1 - c.mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
         (u^2 * (2 - eta)^2))
    C2 = -C1^2 *
         (c.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))

    number_density = eta / ((pi / 6) * c.s3)
    adisp = -2 * pi * number_density * I1 * c.mix1 -
             pi * number_density * c.mbar * C1 * I2 * c.mix2
    zdisp = -2 * pi * number_density * J1 * c.mix1 -
             pi * number_density * c.mbar *
             (C1 * J2 + C2 * eta * I2) * c.mix2

    a = ahc + adisp
    Z = 1 + zhc + zdisp
    density = eta / c.vcoef
    pressure = density * R * c.T * Z
    return (a=a, Z=Z, P=pressure, n=density)
end

function _slope(c, eta)
    return imag(_evaluate(c, complex(eta, CS_STEP)).P) / CS_STEP
end

# Residual chemical potentials divided by RT (equivalently molecular mu/kT).
# Differentiating A.4 itself includes the chain term missing in printed A.35.
function _chemical(c, eta)
    st = _evaluate(c, eta)
    ncomp = length(c.x)
    ax = zeros(ncomp)
    for i in 1:ncomp
        xx = ComplexF64.(c.x)
        xx[i] += im * CS_STEP
        cc = _context(c.T, xx, c.model)
        ax[i] = imag(_evaluate(cc, st.n * cc.vcoef).a) / CS_STEP
    end
    weighted = sum(c.x[i] * ax[i] for i in 1:ncomp)
    mu = [st.a + st.Z - 1 + ax[i] - weighted for i in 1:ncomp]
    return st, mu
end

function _temperature_derivative(c, density)
    h = CS_STEP * max(c.T, 1.0)
    cc = _context(complex(c.T, h), c.x, c.model)
    return imag(_evaluate(cc, density * cc.vcoef).a) / h
end

function _bisect(f, lo, hi)
    fl, fh = f(lo), f(hi)
    (isfinite(fl) && isfinite(fh)) ||
        throw(CalculationError("nonfinite values while bracketing a root"))
    fl == 0 && return lo
    fh == 0 && return hi
    signbit(fl) != signbit(fh) ||
        throw(CalculationError("root is not bracketed"))
    for unused in 1:110
        mid = (lo + hi) / 2
        fm = f(mid)
        isfinite(fm) || throw(CalculationError("nonfinite root residual"))
        if fm == 0 || mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    return (lo + hi) / 2
end

# Locate a local minimum (sgn = 1) or maximum (sgn = -1).
function _extremum(f, lo, hi, sgn)
    g = (sqrt(5.0) - 1) / 2
    a = hi - g * (hi - lo)
    b = lo + g * (hi - lo)
    fa, fb = sgn * f(a), sgn * f(b)
    for unused in 1:64
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - g * (hi - lo)
            fa = sgn * f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + g * (hi - lo)
            fb = sgn * f(b)
        end
    end
    return (lo + hi) / 2
end

# Split an isotherm at spinodals; only increasing-pressure intervals survive.
# Refining extrema of dP/deta resolves narrow loops near critical conditions.
function _branches(c)
    nodes = vcat([0.0],
                 exp.(range(log(1e-12), log(0.04), length=65)),
                 collect(range(0.0, ETA_MAX, length=513)))
    sort!(nodes)
    unique!(nodes)
    slopes = [_slope(c, e) for e in nodes]
    all(isfinite, slopes) ||
        throw(CalculationError("nonfinite isotherm derivative"))
    extras = Float64[]
    for i in 2:(length(nodes) - 1)
        l, v, r = slopes[i - 1], slopes[i], slopes[i + 1]
        if v > 0 && l > v && r > v
            push!(extras, _extremum(e -> _slope(c, e),
                                   nodes[i - 1], nodes[i + 1], 1.0))
        elseif v < 0 && l < v && r < v
            push!(extras, _extremum(e -> _slope(c, e),
                                   nodes[i - 1], nodes[i + 1], -1.0))
        end
    end
    if !isempty(extras)
        append!(nodes, extras)
        sort!(nodes)
        unique!(nodes)
        slopes = [_slope(c, e) for e in nodes]
    end
    stationary = Float64[]
    for i in 1:(length(nodes) - 1)
        if slopes[i] == 0
            push!(stationary, nodes[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(stationary, _bisect(e -> _slope(c, e), nodes[i], nodes[i + 1]))
        end
    end
    bounds = sort!(vcat([0.0], stationary, [ETA_MAX]))
    unique!(bounds)
    result = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        if hi > lo && _slope(c, (lo + hi) / 2) > 0
            push!(result, (lo, hi))
        end
    end
    return result
end

function _pressure_root(c, P, branch)
    lo, hi = branch
    fl = _evaluate(c, lo).P - P
    fh = _evaluate(c, hi).P - P
    (isfinite(fl) && isfinite(fh) && fl <= 0 && fh >= 0) || return nothing
    fl == 0 && return lo
    fh == 0 && return hi

    e = clamp(P * c.vcoef / (R * c.T), lo, hi)
    if e <= lo || e >= hi
        e = (lo + hi) / 2
    end
    best = e
    besterror = Inf
    tolerance = max(1e-8, 2e-11 * abs(P))
    for unused in 1:100
        f = _evaluate(c, e).P - P
        isfinite(f) || return nothing
        if abs(f) < besterror
            best, besterror = e, abs(f)
        end
        abs(f) <= tolerance && return e
        if f < 0
            lo = e
        else
            hi = e
        end
        if hi - lo <= 8 * eps(Float64) * max(abs(e), 1e-12)
            break
        end
        slope = _slope(c, e)
        trial = e - f / slope
        if !isfinite(trial) || trial <= lo || trial >= hi ||
           abs(trial - e) > 0.8 * (hi - lo)
            trial = (lo + hi) / 2
        end
        e = trial
    end
    # Dense fluids at very small P suffer cancellation in Z. Accept only a
    # small absolute pressure error once the density bracket has collapsed.
    return besterror <= max(1e-5, 1e-8 * abs(P)) ? best : nothing
end

function _roots(c, P, branches)
    result = Float64[]
    for branch in branches
        e = _pressure_root(c, P, branch)
        if e !== nothing && e > 0 && _slope(c, e) > 0
            push!(result, e)
        end
    end
    sort!(result)
    unique!(result)
    return result
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

function _properties(c, eta, P, masses)
    st, mu = _chemical(c, eta)
    # Use the specified pressure for exact external P = rho*R*T*Z closure.
    # The density solve separately verifies the analytic EOS pressure.
    Z = P / (st.n * R * c.T)
    mu .+= Z - st.Z
    dadt = _temperature_derivative(c, st.n)
    Ares = R * c.T * st.a
    Hres = R * c.T * (-c.T * dadt + Z - 1)
    Sres = -R * (st.a + c.T * dadt)
    Sres_PT = Sres + R * log(Z)
    Gres = R * c.T * (st.a + Z - 1 - log(Z))
    lnphi = mu .- log(Z)
    values = (st.n, Z, Ares, Hres, Sres, Sres_PT, Gres)
    (all(isfinite, values) && all(isfinite, lnphi)) ||
        throw(CalculationError("nonfinite state properties"))
    mass = sum(c.x[i] * masses[i] for i in eachindex(masses)) / 1000
    return (rho_mol_m3=st.n, rho_kg_m3=st.n * mass, Z=Z,
            Ares_J_mol=Ares, Hres_J_mol=Hres, Sres_J_mol_K=Sres,
            Sres_PT_J_mol_K=Sres_PT, Gres_J_mol=Gres, lnphi=lnphi,
            converged=true, message="converged",
            pressure_residual_Pa=st.P - P, eta=eta)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Returns pressure in Pa,
the full compressibility factor Z, molar residual Helmholtz energy in J/mol,
and convergence status. Zero density is supported as the ideal-gas limit.

A homogeneous fixed-density state can have negative pressure or negative
mechanical stability; this function does not perform phase selection.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    density = _scalar(rho_mol_m3, "molar density"; positive=false)
    density >= 0 || throw(ArgumentError("molar density must be nonnegative"))
    c = _context(T, xx, model)
    eta = density * c.vcoef
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical domain"))
    st = _evaluate(c, eta)
    if !all(isfinite, (st.P, st.Z, st.a))
        return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
                message="nonfinite pressure evaluation")
    end
    return (P_Pa=st.P, Z=st.Z, Ares_J_mol=R * T * st.a,
            converged=true, eta=eta)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor and liquid select the least and greatest mechanically stable densities.
Stable selects the least molar Gibbs energy among these homogeneous roots;
it does not perform a mixture flash.

`Sres_J_mol_K` uses the ideal gas at the same T and density, matching the
supplied public table. `Sres_PT_J_mol_K` instead uses the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _scalar(P_Pa, "pressure")
    masses = _positive_vector(molar_mass_g_mol, "molar masses", length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, model)
    try
        roots = _roots(c, P, _branches(c))
        isempty(roots) &&
            return _state_failure(length(xx), "no mechanically stable density root found")
        eta = roots[1]
        if phase == "liquid"
            eta = roots[end]
        elseif phase == "stable"
            gibbs = map(roots) do e
                st = _evaluate(c, e)
                z = P / (st.n * R * T)
                st.a + z - 1 - log(z)
            end
            eta = roots[argmin(gibbs)]
        end
        return _properties(c, eta, P, masses)
    catch error
        error isa CalculationError || rethrow()
        return _state_failure(length(xx), error.message)
    end
end

# Pure-fluid coexistence from the Gibbs-energy difference of distinct roots.
function _saturation(c)
    branches = _branches(c)
    length(branches) >= 2 || return nothing
    vapor, liquid = branches[1], branches[end]
    lowerP = max(0.0, _evaluate(c, liquid[1]).P,
                 _evaluate(c, vapor[1]).P)
    upperP = min(_evaluate(c, vapor[2]).P, _evaluate(c, liquid[2]).P)
    upperP > lowerP && upperP > 0 || return nothing
    span = upperP - lowerP
    high = log(upperP - 1e-8 * span)
    low = lowerP > 0 ? log(lowerP + 1e-8 * span) : high - 24.0

    function difference(logP)
        P = exp(logP)
        el = _pressure_root(c, P, liquid)
        ev = _pressure_root(c, P, vapor)
        (el !== nothing && ev !== nothing && el > ev && ev > 0) ||
            return NaN
        sl, sv = _evaluate(c, el), _evaluate(c, ev)
        # Equivalent to gL/(RT)-gV/(RT), without log of a nearly zero ZL.
        return sl.a - sv.a + sl.Z - sv.Z + log(sl.n / sv.n)
    end

    gh = difference(high)
    isfinite(gh) && gh <= 0 || return nothing
    gl = difference(low)
    for unused in 1:12
        isfinite(gl) || return nothing
        gl >= 0 && break
        lowerP == 0 || return nothing
        low -= 24.0
        gl = difference(low)
    end
    isfinite(gl) && gl >= 0 || return nothing
    mid = (low + high) / 2
    for unused in 1:90
        mid = (low + high) / 2
        gm = difference(mid)
        isfinite(gm) || return nothing
        if abs(gm) < 1e-11 || high - low < 2e-12
            break
        elseif gm > 0
            low = mid
        else
            high = mid
        end
    end
    P = exp(mid)
    el = _pressure_root(c, P, liquid)
    ev = _pressure_root(c, P, vapor)
    (el !== nothing && ev !== nothing && el > ev * (1 + 1e-5)) ||
        return nothing
    abs(difference(mid)) < 2e-8 || return nothing
    return (P=P, el=el, ev=ev,
            nl=_evaluate(c, el).n, nv=_evaluate(c, ev).n)
end

function _logsum(a, b)
    h = max(a, b)
    return h + log(exp(a - h) + exp(b - h))
end

function _composition_from_logit(t)
    if t >= 0
        z = exp(-t)
        return [1 / (1 + z), z / (1 + z)]
    else
        z = exp(t)
        return [z / (1 + z), 1 / (1 + z)]
    end
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_evaluate(cl, bl, q)
    all(isfinite, q) || return nothing
    (abs(q[1]) < 650 && abs(q[2]) < 650) || return nothing
    P = exp(q[1])
    y = _composition_from_logit(q[2])
    liquidroots = _roots(cl, P, bl)
    isempty(liquidroots) && return nothing
    cv = _context(cl.T, y, cl.model)
    vaporroots = _roots(cv, P, _branches(cv))
    isempty(vaporroots) && return nothing
    el, ev = liquidroots[end], vaporroots[1]
    sl, mul = _chemical(cl, el)
    sv, muv = _chemical(cv, ev)
    sl.n > sv.n * (1 + 1e-5) || return nothing
    densityterm = log(sl.n / sv.n)
    f = [log(cl.x[i]) - log(y[i]) + mul[i] - muv[i] + densityterm
         for i in 1:2]
    all(isfinite, f) || return nothing
    return (f=f, P=P, y=y, nl=sl.n, nv=sv.n)
end

function _bubble_newton(cl, bl, seed)
    q = [seed[1], seed[2]]
    value = _bubble_evaluate(cl, bl, q)
    value === nothing && return nothing
    for iteration in 1:65
        residual = maximum(abs.(value.f))
        if residual < 2e-8
            return (P_Pa=value.P, y_vapor=value.y,
                    rho_liquid_mol_m3=value.nl,
                    rho_vapor_mol_m3=value.nv,
                    converged=true, message="converged",
                    fugacity_log_residual=residual, iterations=iteration)
        end
        J = zeros(2, 2)
        usable = true
        for j in 1:2
            h = 2e-4
            qp, qm = copy(q), copy(q)
            qp[j] += h
            qm[j] -= h
            vp = _bubble_evaluate(cl, bl, qp)
            vm = _bubble_evaluate(cl, bl, qm)
            if vp !== nothing && vm !== nothing
                J[:, j] = (vp.f .- vm.f) ./ (2 * h)
            elseif vp !== nothing
                J[:, j] = (vp.f .- value.f) ./ h
            elseif vm !== nothing
                J[:, j] = (value.f .- vm.f) ./ h
            else
                usable = false
                break
            end
        end
        determinant = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        if usable && isfinite(determinant) && abs(determinant) > 1e-12
            f1, f2 = value.f
            step = [(-f1 * J[2, 2] + f2 * J[1, 2]) / determinant,
                    (-J[1, 1] * f2 + J[2, 1] * f1) / determinant]
        else
            # Fugacity successive substitution provides a second direction.
            l1 = log(value.y[1]) + value.f[1]
            l2 = log(value.y[2]) + value.f[2]
            step = [_logsum(l1, l2), value.f[1] - value.f[2]]
        end
        all(isfinite, step) || return nothing
        step ./= max(1.0, abs(step[1]) / 1.25, abs(step[2]) / 2.5)
        accepted = false
        factor = 1.0
        for unused in 1:18
            trialq = q .+ factor .* step
            trial = _bubble_evaluate(cl, bl, trialq)
            if trial !== nothing &&
               maximum(abs.(trial.f)) < residual * (1 - 1e-4 * factor)
                q, value = trialq, trial
                accepted = true
                break
            end
            factor /= 2
        end
        if !accepted
            l1 = log(value.y[1]) + value.f[1]
            l2 = log(value.y[2]) + value.f[2]
            step = [_logsum(l1, l2), value.f[1] - value.f[2]]
            step ./= max(1.0, abs(step[1]), abs(step[2]) / 2)
            factor = 0.5
            for unused in 1:16
                trialq = q .+ factor .* step
                trial = _bubble_evaluate(cl, bl, trialq)
                if trial !== nothing && maximum(abs.(trial.f)) < residual
                    q, value = trialq, trial
                    accepted = true
                    break
                end
                factor /= 2
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _add_liquid_seed!(seeds, c, eta)
    st, mu = _chemical(c, eta)
    st.n > 0 || return
    l1 = log(c.x[1]) + mu[1] + log(st.n * R * c.T)
    l2 = log(c.x[2]) + mu[2] + log(st.n * R * c.T)
    seed = (_logsum(l1, l2), l1 - l2)
    all(isfinite, seed) && push!(seeds, seed)
    return
end

function _pure_model(model, i)
    return Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute a binary isothermal bubble point by equality of both component
fugacities, with independent liquid and vapor density roots. No initial
pressure is required. Exactly pure endpoints use a pure saturation solve.
Nonconvergence or absence of a resolved two-phase solution returns
`converged=false`. A solution with identical phase densities is not accepted.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xx, model = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _positive_vector(molar_mass_g_mol, "molar masses", 2)
    try
        if xx[1] == 0 || xx[2] == 0
            i = xx[1] == 0 ? 2 : 1
            cp = _context(T, [1.0], _pure_model(model, i))
            sat = _saturation(cp)
            sat === nothing &&
                return _bubble_failure("no resolved pure-component coexistence")
            return (P_Pa=sat.P, y_vapor=copy(xx),
                    rho_liquid_mol_m3=sat.nl, rho_vapor_mol_m3=sat.nv,
                    converged=true, message="pure-component endpoint",
                    iterations=0)
        end

        cl = _context(T, xx, model)
        bl = _branches(cl)
        isempty(bl) && return _bubble_failure("no liquid density branch")
        seeds = Tuple{Float64,Float64}[]

        # A zero-pressure liquid supplies finite limiting component fugacities.
        zero_roots = _roots(cl, 0.0, bl)
        if !isempty(zero_roots)
            _add_liquid_seed!(seeds, cl, zero_roots[end])
        end

        # Raoult-like seeds are computed with this EOS, never a lookup table.
        logp = zeros(2)
        for i in 1:2
            cp = _context(T, [1.0], _pure_model(model, i))
            sat = _saturation(cp)
            if sat !== nothing
                logp[i] = log(sat.P)
            else
                # A finite dense-fluid fugacity is only an initialization
                # estimate when the pure component is supercritical.
                sp = _evaluate(cp, 0.25)
                logp[i] = sp.a + sp.Z - 1 + log(sp.n * R * T)
            end
        end
        l1, l2 = log(xx[1]) + logp[1], log(xx[2]) + logp[2]
        push!(seeds, (_logsum(l1, l2), l1 - l2))

        scale = R * T / cl.vcoef
        for factor in (1e-4, 0.002, 0.02)
            roots = _roots(cl, factor * scale, bl)
            if !isempty(roots) && roots[end] > 0.08
                _add_liquid_seed!(seeds, cl, roots[end])
            end
        end
        _add_liquid_seed!(seeds, cl, 0.35)
        unique!(seeds)

        # Try unmodified physical estimates first, then bounded multistarts.
        for seed in seeds
            answer = _bubble_newton(cl, bl, seed)
            answer !== nothing && return answer
        end
        for shiftP in (log(0.5), log(0.2), log(2.0), log(0.05), log(5.0))
            for seed in seeds
                answer = _bubble_newton(cl, bl, (seed[1] + shiftP, seed[2]))
                answer !== nothing && return answer
            end
        end
        for shiftY in (-2.0, 2.0)
            for seed in seeds
                answer = _bubble_newton(cl, bl, (seed[1], seed[2] + shiftY))
                answer !== nothing && return answer
            end
        end
        return _bubble_failure("no distinct two-phase bubble solution converged")
    catch error
        error isa CalculationError || rethrow()
        return _bubble_failure(error.message)
    end
end

end