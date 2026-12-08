module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = 1.0 - 1.0e-8
const COMPLEX_STEP = 1.0e-20

"""
A numerical calculation could not produce a verified solution.
Invalid supplied parameters instead raise ArgumentError or DomainError.
"""
struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# Gross and Sadowski (2001), Table 1, as reproduced in the supplied
# Cordier implementation. Each row is (coefficient_0, coefficient_1,
# coefficient_2); rows correspond to powers eta^0 through eta^6.
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

function _finite_scalar(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$name must be finite"))
    return v
end

function _positive_scalar(value, name)
    v = _finite_scalar(value, name)
    v > 0.0 || throw(ArgumentError("$name must be positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(value)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    all(v -> length(v) == n, (mv, sv, ev)) ||
        throw(ArgumentError("all component vectors must have the same length"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx
    all(v -> v > 0.0, mv) ||
        throw(ArgumentError("segment numbers m must be positive"))
    all(v -> v > 0.0, sv) ||
        throw(ArgumentError("segment diameters sigma_A must be positive"))
    all(v -> v >= 0.0, ev) ||
        throw(ArgumentError("segment energies epsilon_K must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    K = Matrix{Float64}(kij)
    all(isfinite, K) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            abs(K[i, j] - K[j, i]) <=
                1.0e-12 * max(1.0, abs(K[i, j]), abs(K[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            average = (K[i, j] + K[j, i]) / 2.0
            K[i, j] = average
            K[j, i] = average
        end
    end
    return (T=T, x=xv, m=mv, sigma=sv, epsilon=ev, kij=K)
end

function _masses(molar_mass_g_mol, n)
    M = _vector(molar_mass_g_mol, "molar_mass_g_mol")
    length(M) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(v -> v > 0.0, M) ||
        throw(ArgumentError("molar masses must be positive"))
    return M .* 1.0e-3
end

# This internal function deliberately permits complex T and unnormalized
# complex x. They are analytic extensions used for differentiation, not
# accepted external compositions.
function _context(T, x, m, sigma, epsilon, kij)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in eachindex(x)]
    q0 = zero(T + x[1])
    q1 = zero(q0)
    q2 = zero(q0)
    q3 = zero(q0)
    for i in eachindex(x)
        weight = x[i] * m[i]
        q0 += weight
        q1 += weight * d[i]
        q2 += weight * d[i]^2
        q3 += weight * d[i]^3
    end
    mbar = q0
    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    ca = map(row -> row[1] + f1 * row[2] + f2 * row[3],
             A_COEFFICIENTS)
    cb = map(row -> row[1] + f1 * row[2] + f2 * row[3],
             B_COEFFICIENTS)
    U = zero(q0)
    V = zero(q0)
    for i in eachindex(x), j in eachindex(x)
        sigmaij = (sigma[i] + sigma[j]) / 2.0
        epsilonij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        energy = epsilonij / T
        weight = x[i] * x[j] * m[i] * m[j] * sigmaij^3
        U += weight * energy
        V += weight * energy^2
    end
    factor = (pi / 6.0) * N_A * ANGSTROM3 * q3
    return (T=T, x=x, m=m, d=d, mbar=mbar,
            q0=q0, q1=q1, q2=q2, q3=q3,
            ca=ca, cb=cb, U=U, V=V, factor=factor)
end

function _checked_context(p)
    c = _context(p.T, p.x, p.m, p.sigma, p.epsilon, p.kij)
    values = (c.factor, c.q0, c.q1, c.q2, c.q3, c.U, c.V)
    all(isfinite, values) && c.factor > 0.0 ||
        throw(ConvergenceError("component parameters overflow the EOS arithmetic"))
    return c
end

# Return I(eta) and d[eta I(eta)]/deta without negative powers at eta=0.
function _polynomial(coefficients, eta)
    value = coefficients[end]
    derivative = zero(value + eta)
    for i in (length(coefficients) - 1):-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[i]
    end
    return value, value + eta * derivative
end

# a is the dimensionless molar residual Helmholtz energy Ares/(RT).
# Z includes the ideal-gas contribution. The hard-sphere expression is
# algebraically rearranged to remain regular at eta=0.
function _eta_eos(c, eta)
    u = 1.0 - eta
    r12 = c.q1 * c.q2 / (c.q0 * c.q3)
    r222 = c.q2^3 / (c.q0 * c.q3^2)
    zeta2 = eta * c.q2 / c.q3

    ahs = 3.0 * eta * r12 / u +
          r222 * eta / u^2 +
          (r222 - 1.0) * log1p(-eta)
    Zhs = eta / u +
          3.0 * eta * r12 / u^2 +
          (3.0 - eta) * eta^2 * r222 / u^3

    ahc = c.mbar * ahs
    Zhc = c.mbar * Zhs
    for i in eachindex(c.x)
        di = c.d[i]
        gminusone = eta / u +
                    1.5 * di * zeta2 / u^2 +
                    0.5 * di^2 * zeta2^2 / u^3
        g = 1.0 + gminusone
        rho_dg = eta / u^2 +
                 1.5 * di * (zeta2 / u^2 + 2.0 * zeta2 * eta / u^3) +
                 di^2 * (zeta2^2 / u^3 + 1.5 * zeta2^2 * eta / u^4)
        chain_weight = c.x[i] * (c.m[i] - 1.0)
        ahc -= chain_weight * log1p(gminusone)
        Zhc -= chain_weight * rho_dg / g
    end

    C1 = inv(1.0 +
             c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mbar) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    C2 = -C1^2 * (
        c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3))

    I1, J1 = _polynomial(c.ca, eta)
    I2, J2 = _polynomial(c.cb, eta)
    number_density_A3 = 6.0 * eta / (pi * c.q3)
    adisp = -2.0 * pi * number_density_A3 * I1 * c.U -
            pi * number_density_A3 * c.mbar * C1 * I2 * c.V
    Zdisp = -2.0 * pi * number_density_A3 * J1 * c.U -
            pi * number_density_A3 * c.mbar *
            (C1 * J2 + C2 * eta * I2) * c.V

    return (a=ahc + adisp, Z=1.0 + Zhc + Zdisp)
end

function _peta(c, eta)
    e = _eta_eos(c, eta)
    return (R * c.T / c.factor) * eta * e.Z
end

function _dpeta(c, eta)
    return imag(_peta(c, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

function _bisect(f, a, b; ftol=0.0, rtol=8.0 * eps(Float64))
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ConvergenceError("nonfinite function value in root bracket"))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ConvergenceError("root is not bracketed"))
    best = abs(fa) < abs(fb) ? a : b
    bestvalue = min(abs(fa), abs(fb))
    for iteration in 1:160
        midpoint = a + (b - a) / 2.0
        (midpoint == a || midpoint == b) && return best
        fm = f(midpoint)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite function value during root solution"))
        if abs(fm) < bestvalue
            best = midpoint
            bestvalue = abs(fm)
        end
        abs(fm) <= ftol && return midpoint
        if abs(b - a) <= rtol * max(abs(a), abs(b), 1.0e-300)
            return best
        end
        if signbit(fm) == signbit(fa)
            a = midpoint
            fa = fm
        else
            b = midpoint
            fb = fm
        end
    end
    return best
end

function _golden_minimum(f, a, b)
    fraction = (sqrt(5.0) - 1.0) / 2.0
    x1 = b - fraction * (b - a)
    x2 = a + fraction * (b - a)
    f1 = f(x1)
    f2 = f(x2)
    for iteration in 1:64
        if f1 < f2
            b = x2
            x2 = x1
            f2 = f1
            x1 = b - fraction * (b - a)
            f1 = f(x1)
        else
            a = x1
            x1 = x2
            f1 = f2
            x2 = a + fraction * (b - a)
            f2 = f(x2)
        end
    end
    return f1 < f2 ? (x1, f1) : (x2, f2)
end

function _deduplicate_sorted(values; rtol=1.0e-11)
    result = Float64[]
    for value in sort(values)
        if isempty(result) ||
           abs(value - result[end]) > rtol * max(abs(value), abs(result[end]), 1.0e-300)
            push!(result, value)
        end
    end
    return result
end

# Identify spinodals first, then bracket pressure roots on the resulting
# monotone intervals. Refining sampled derivative minima also resolves a
# narrow negative-slope interval close to an ordinary critical point.
function _landscape(c)
    grid = vcat(
        [0.0],
        10.0 .^ collect(range(-12.0, -2.0; length=101)),
        collect(range(0.01, 0.99; length=981)),
        1.0 .- 10.0 .^ collect(range(-3.0, -8.0; length=51)),
    )
    grid = sort!(unique(grid))
    slopes = [_dpeta(c, eta) for eta in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite pressure derivative during density search"))
    spinodals = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0.0 && grid[i] > 0.0
            push!(spinodals, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(spinodals, _bisect(eta -> _dpeta(c, eta), grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i] > 0.0 &&
           slopes[i] < slopes[i - 1] &&
           slopes[i] < slopes[i + 1] &&
           slopes[i - 1] > 0.0 && slopes[i + 1] > 0.0
            minimum_eta, minimum_slope =
                _golden_minimum(eta -> _dpeta(c, eta), grid[i - 1], grid[i + 1])
            if minimum_slope < 0.0
                push!(spinodals,
                      _bisect(eta -> _dpeta(c, eta), grid[i - 1], minimum_eta))
                push!(spinodals,
                      _bisect(eta -> _dpeta(c, eta), minimum_eta, grid[i + 1]))
            end
        end
    end
    spinodals = _deduplicate_sorted(spinodals)
    filter!(eta -> 0.0 < eta < ETA_MAX, spinodals)
    bounds = vcat([0.0], spinodals, [ETA_MAX])
    pressures = [_peta(c, eta) for eta in bounds]
    all(isfinite, pressures) ||
        throw(ConvergenceError("nonfinite pressure during density search"))
    return (bounds=bounds, pressures=pressures)
end

function _density_roots(c, P, landscape=_landscape(c))
    natural_pressure = R * c.T / c.factor
    roots = Float64[]
    for i in 1:(length(landscape.bounds) - 1)
        a = landscape.bounds[i]
        b = landscape.bounds[i + 1]
        fa = landscape.pressures[i] - P
        fb = landscape.pressures[i + 1] - P
        if fa == 0.0 || fb == 0.0 || signbit(fa) != signbit(fb)
            f = eta -> _peta(c, eta) - P
            # A small gas-root bracket avoids losing extremely dilute states
            # through absolute density tolerances.
            if a == 0.0
                trial = min(b, max(2.0 * (P / natural_pressure), floatmin(Float64)))
                if trial > 0.0 && f(trial) >= 0.0
                    b = trial
                end
            end
            eta = _bisect(f, a, b; ftol=max(1.0e-12 * P, 1.0e-14))
            if eta > 0.0 &&
               _dpeta(c, eta) >= -128.0 * eps(Float64) * natural_pressure
                pressure_error = abs(_peta(c, eta) - P)
                tolerance = max(1.0e-8 * P,
                                512.0 * eps(Float64) * natural_pressure)
                if pressure_error <= tolerance
                    push!(roots, eta)
                end
            end
        end
    end
    roots = _deduplicate_sorted(roots)
    isempty(roots) &&
        throw(ConvergenceError("no verified mechanically stable density root was found"))
    return roots
end

function _gibbs_reduced(c, eta)
    e = _eta_eos(c, eta)
    e.Z > 0.0 ||
        throw(ConvergenceError("a pressure root has nonpositive compressibility"))
    return e.a + e.Z - 1.0 - log(e.Z)
end

# Composition derivatives are at fixed T and fixed molecular/molar density.
# Differentiating through a mass-density conversion would give incorrect
# chemical potentials for mixtures with unequal molar masses.
function _lnphi(c, rho, m, sigma, epsilon, kij)
    e = _eta_eos(c, rho * c.factor)
    e.Z > 0.0 ||
        throw(ConvergenceError("fugacity requires positive compressibility"))
    ax = zeros(Float64, length(c.x))
    for i in eachindex(c.x)
        xc = ComplexF64.(c.x)
        xc[i] += im * COMPLEX_STEP
        cc = _context(c.T, xc, m, sigma, epsilon, kij)
        ax[i] = imag(_eta_eos(cc, rho * cc.factor).a) / COMPLEX_STEP
    end
    average = sum(c.x[i] * ax[i] for i in eachindex(c.x))
    result = [e.a + e.Z - 1.0 + ax[i] - average - log(e.Z)
              for i in eachindex(c.x)]
    all(isfinite, result) ||
        throw(ConvergenceError("nonfinite fugacity coefficient"))
    return result
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Units: K, mol/m³, angstrom, and epsilon/k in K. Zero density returns the
ideal-gas limit. Negative density and packing fractions at or above one
are rejected. Fixed-density states need not be mechanically stable.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _finite_scalar(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    c = _checked_context(p)
    eta = rho * c.factor
    eta < 1.0 ||
        throw(DomainError(eta, "PC-SAFT requires packing fraction eta < 1"))
    e = _eta_eos(c, eta)
    pressure = rho * R * p.T * e.Z
    A = R * p.T * e.a
    all(isfinite, (pressure, e.Z, A)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    return (P_Pa=pressure, Z=e.Z, Ares_J_mol=A,
            eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous PC-SAFT density at T and P. `phase` is "vapor",
"liquid", or "stable". Vapor/liquid select the lowest/highest mechanically
stable root. Stable selects the root with lowest molar Gibbs energy at
the supplied composition.

Ares and Sres use an ideal gas at the same T and molar density as reference.
Hres is the residual molar enthalpy; lnphi uses the same-T, same-P ideal-gas
fugacity convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    p = _parameters(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "P_Pa")
    M = _masses(molar_mass_g_mol, length(p.x))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = _checked_context(p)
    roots = _density_roots(c, P)
    eta = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        roots[argmin([_gibbs_reduced(c, root) for root in roots])]
    end
    rho = eta / c.factor
    e = _eta_eos(c, eta)
    lnphi = _lnphi(c, rho, p.m, p.sigma, p.epsilon, p.kij)

    h = COMPLEX_STEP * max(p.T, 1.0)
    ct = _context(complex(p.T, h), p.x, p.m, p.sigma, p.epsilon, p.kij)
    aT = imag(_eta_eos(ct, rho * ct.factor).a) / h
    A = R * p.T * e.a
    H = R * p.T * (e.Z - 1.0 - p.T * aT)
    S = -R * (e.a + p.T * aT)
    mass_density = rho * sum(p.x .* M)
    pressure = rho * R * p.T * e.Z
    all(isfinite, (rho, e.Z, A, H, S, mass_density, pressure)) ||
        throw(ConvergenceError("nonfinite homogeneous-state result"))
    return (T_K=p.T, P_Pa=pressure,
            rho_mol_m3=rho, rho_mass_kg_m3=mass_density,
            Z=e.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, lnphi=lnphi,
            eta=eta, density_root_count=length(roots), converged=true)
end

function _pure_saturation(c)
    landscape = _landscape(c)
    length(landscape.bounds) >= 4 ||
        throw(ConvergenceError("no separate pure-fluid vapor and liquid branches"))
    natural_pressure = R * c.T / c.factor
    Pmax = landscape.pressures[2]
    Pmin = landscape.pressures[end - 1]
    lower = max(natural_pressure * 1.0e-14,
                Pmin + natural_pressure * 1.0e-10)
    upper = Pmax - natural_pressure * 1.0e-10
    0.0 < lower < upper ||
        throw(ConvergenceError("no positive pure-fluid coexistence pressure interval"))
    function objective(logP)
        P = exp(logP)
        roots = _density_roots(c, P, landscape)
        length(roots) >= 2 ||
            throw(ConvergenceError("pure saturation requires two density roots"))
        return _gibbs_reduced(c, roots[end]) - _gibbs_reduced(c, roots[1])
    end
    loglower = log(lower)
    logupper = log(upper)
    fl = objective(loglower)
    fu = objective(logupper)
    (fl == 0.0 || fu == 0.0 || signbit(fl) != signbit(fu)) ||
        throw(ConvergenceError("pure-fluid fugacity equality is not bracketed"))
    logP = _bisect(objective, loglower, logupper; ftol=1.0e-11)
    P = exp(logP)
    roots = _density_roots(c, P, landscape)
    residual = abs(objective(logP))
    residual <= 1.0e-8 ||
        throw(ConvergenceError("pure-fluid saturation did not converge"))
    return (P_Pa=P, rho_liquid_mol_m3=roots[end] / c.factor,
            rho_vapor_mol_m3=roots[1] / c.factor,
            fugacity_residual=residual)
end

function _logsumexp(values)
    largest = maximum(values)
    return largest + log(sum(exp(v - largest) for v in values))
end

function _composition_from_logs(values)
    largest = maximum(values)
    weights = [max(exp(v - largest), 1.0e-300) for v in values]
    return weights ./ sum(weights)
end

# Both fractions are calculated explicitly, retaining the small fraction
# even when the larger one rounds to one.
function _binary_composition(logit)
    if logit >= 0.0
        q = exp(-logit)
        denominator = 1.0 + q
        return [1.0 / denominator, q / denominator]
    else
        q = exp(logit)
        denominator = 1.0 + q
        return [q / denominator, 1.0 / denominator]
    end
end

_logit(y) = log(y[1]) - log(y[2])
_residual_norm(r) = max(abs(r[1]), abs(r[2]))

function _bubble_evaluation(logP, logit, p, liquid_context, liquid_landscape)
    isfinite(logP) && isfinite(logit) &&
        abs(logP) < 650.0 && abs(logit) < 650.0 || return nothing
    P = exp(logP)
    y = _binary_composition(logit)
    try
        liquid_roots = _density_roots(liquid_context, P, liquid_landscape)
        etaL = liquid_roots[end]
        if length(liquid_landscape.bounds) >= 4 &&
           etaL < liquid_landscape.bounds[end - 1]
            return nothing
        end
        vapor_context = _context(p.T, y, p.m, p.sigma, p.epsilon, p.kij)
        vapor_landscape = _landscape(vapor_context)
        vapor_roots = _density_roots(vapor_context, P, vapor_landscape)
        etaV = vapor_roots[1]
        if length(vapor_landscape.bounds) >= 4 &&
           etaV > vapor_landscape.bounds[2]
            return nothing
        end
        rhoL = etaL / liquid_context.factor
        rhoV = etaV / vapor_context.factor
        rhoL > rhoV * (1.0 + 1.0e-5) || return nothing
        lnL = _lnphi(liquid_context, rhoL,
                     p.m, p.sigma, p.epsilon, p.kij)
        lnV = _lnphi(vapor_context, rhoV,
                     p.m, p.sigma, p.epsilon, p.kij)
        residual = (
            log(p.x[1]) + lnL[1] - log(y[1]) - lnV[1],
            log(p.x[2]) + lnL[2] - log(y[2]) - lnV[2],
        )
        all(isfinite, residual) || return nothing
        return (r=residual, P_Pa=P, y_vapor=y,
                rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV)
    catch error
        if error isa ConvergenceError || error isa DomainError ||
           error isa OverflowError
            return nothing
        end
        rethrow()
    end
end

function _bubble_column(z, s, column, current, p, c, landscape)
    for h in (1.0e-4, 1.0e-5, 1.0e-6)
        plus = column == 1 ?
            _bubble_evaluation(z + h, s, p, c, landscape) :
            _bubble_evaluation(z, s + h, p, c, landscape)
        minus = column == 1 ?
            _bubble_evaluation(z - h, s, p, c, landscape) :
            _bubble_evaluation(z, s - h, p, c, landscape)
        if plus !== nothing && minus !== nothing
            return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                    (plus.r[2] - minus.r[2]) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.r[1] - current.r[1]) / h,
                    (plus.r[2] - current.r[2]) / h)
        elseif minus !== nothing
            return ((current.r[1] - minus.r[1]) / h,
                    (current.r[2] - minus.r[2]) / h)
        end
    end
    return nothing
end

function _bubble_newton(seed, p, c, landscape)
    z, s = seed
    current = _bubble_evaluation(z, s, p, c, landscape)
    current === nothing && return nothing
    for iteration in 1:60
        norm = _residual_norm(current.r)
        if norm <= 1.0e-9
            return (P_Pa=current.P_Pa,
                    y_vapor=current.y_vapor,
                    rho_liquid_mol_m3=current.rho_liquid_mol_m3,
                    rho_vapor_mol_m3=current.rho_vapor_mol_m3,
                    fugacity_residual=norm,
                    iterations=iteration, converged=true)
        end
        col1 = _bubble_column(z, s, 1, current, p, c, landscape)
        col2 = _bubble_column(z, s, 2, current, p, c, landscape)
        (col1 === nothing || col2 === nothing) && return nothing
        j11, j21 = col1
        j12, j22 = col2
        determinant = j11 * j22 - j12 * j21
        scale = max(abs(j11 * j22), abs(j12 * j21), 1.0)
        isfinite(determinant) && abs(determinant) > 1.0e-12 * scale ||
            return nothing
        r1, r2 = current.r
        dz = (-r1 * j22 + j12 * r2) / determinant
        ds = (j21 * r1 - j11 * r2) / determinant
        all(isfinite, (dz, ds)) || return nothing
        limiter = max(1.0, abs(dz) / 1.5, abs(ds) / 3.0)
        dz /= limiter
        ds /= limiter
        accepted = false
        alpha = 1.0
        for trial in 1:16
            next = _bubble_evaluation(z + alpha * dz, s + alpha * ds,
                                      p, c, landscape)
            if next !== nothing &&
               _residual_norm(next.r) < norm * (1.0 - 1.0e-4 * alpha)
                z += alpha * dz
                s += alpha * ds
                current = next
                accepted = true
                break
            end
            alpha /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(x, reason)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            fugacity_residual=Inf, converged=false, reason=reason)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid fugacity equality. Pressure and vapor
composition are unknowns; liquid composition is prescribed. Pure endpoints
are supported. A converged result has distinct liquid and vapor densities
and a maximum logarithmic fugacity mismatch no larger than 1e-9.

When no verified coexistence solution is found, return converged=false,
NaN pressure/densities, and a reason. Invalid inputs raise an error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    p = _parameters(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    _masses(molar_mass_g_mol, 2)
    c = _checked_context(p)

    if any(==(0.0), p.x)
        component = p.x[1] == 0.0 ? 2 : 1
        cp = _context(p.T, [1.0], [p.m[component]],
                      [p.sigma[component]], [p.epsilon[component]], zeros(1, 1))
        try
            saturation = _pure_saturation(cp)
            return (P_Pa=saturation.P_Pa, y_vapor=copy(p.x),
                    rho_liquid_mol_m3=saturation.rho_liquid_mol_m3,
                    rho_vapor_mol_m3=saturation.rho_vapor_mol_m3,
                    fugacity_residual=saturation.fugacity_residual,
                    iterations=0, converged=true)
        catch error
            error isa ConvergenceError || rethrow()
            return _bubble_failure(p.x, error.message)
        end
    end

    landscape = try
        _landscape(c)
    catch error
        error isa ConvergenceError || rethrow()
        return _bubble_failure(p.x, error.message)
    end
    natural_pressure = R * p.T / c.factor
    seeds = Tuple{Float64, Float64}[]
    guessed_logP = log(natural_pressure * 0.03)
    guessed_logit = _logit(p.x)

    # Liquid fugacities at a low pressure provide an EOS-based Henry/Raoult
    # starting estimate, including supercritical solutes.
    Pmin = length(landscape.bounds) >= 4 ?
           landscape.pressures[end - 1] : 0.0
    base_pressure = max(natural_pressure * 1.0e-8,
                        Pmin + natural_pressure * 1.0e-5)
    try
        liquid_eta = _density_roots(c, base_pressure, landscape)[end]
        liquid_rho = liquid_eta / c.factor
        lnL = _lnphi(c, liquid_rho, p.m, p.sigma, p.epsilon, p.kij)
        logf = [log(p.x[i]) + lnL[i] + log(base_pressure) for i in 1:2]
        guessed_logP = _logsumexp(logf)
        guessed_logit = _logit(_composition_from_logs(logf))
        push!(seeds, (guessed_logP, guessed_logit))
    catch error
        error isa ConvergenceError || rethrow()
    end

    # Pure-fluid coexistence estimates are calculated from the same EOS,
    # never taken from a parameter database or reference table.
    saturation_pressures = Float64[]
    for i in 1:2
        pure = _context(p.T, [1.0], [p.m[i]], [p.sigma[i]],
                        [p.epsilon[i]], zeros(1, 1))
        try
            push!(saturation_pressures, _pure_saturation(pure).P_Pa)
        catch error
            error isa ConvergenceError || rethrow()
            push!(saturation_pressures, NaN)
        end
    end
    if all(isfinite, saturation_pressures)
        pressure = sum(p.x .* saturation_pressures)
        y = p.x .* saturation_pressures ./ pressure
        push!(seeds, (log(pressure), _logit(y)))
    end

    for multiplier in (0.5, 0.25, 2.0, 4.0)
        push!(seeds, (guessed_logP + log(multiplier), guessed_logit))
    end
    for pressure_fraction in (0.001, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
        z = log(natural_pressure * pressure_fraction)
        push!(seeds, (z, guessed_logit))
        push!(seeds, (z, _logit(p.x)))
    end
    for vapor_fraction in (0.02, 0.2, 0.5, 0.8, 0.98)
        push!(seeds, (guessed_logP,
                      _logit([vapor_fraction, 1.0 - vapor_fraction])))
    end

    for seed in unique(seeds)
        result = _bubble_newton(seed, p, c, landscape)
        result !== nothing && return result
    end
    return _bubble_failure(
        p.x,
        "no distinct vapor-liquid fugacity-equality solution converged; " *
        "coexistence may be absent or too close to a critical point",
    )
end

end