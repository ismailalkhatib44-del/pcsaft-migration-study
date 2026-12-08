module GrossPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, K_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_CLOSE_PACKING = pi / (3 * sqrt(2.0))
const ETA_LIMIT = ETA_CLOSE_PACKING * (1 - 1e-10)
const COMPLEX_STEP = 1e-20

# Gross's supplied PERTPAR coefficients, retaining the source precision.
# Each row contains coefficients for 1, (mbar-1)/mbar, and
# (mbar-1)*(mbar-2)/mbar^2, respectively.
const A_COEFFICIENTS = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const B_COEFFICIENTS = (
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
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _real_scalar(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) || throw(ArgumentError("$label must be finite"))
    return w
end

function _positive(v, label)
    w = _real_scalar(v, label)
    w > 0 || throw(ArgumentError("$label must be positive"))
    return w
end

function _real_vector(v, label)
    v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    return [_real_scalar(t, label) for t in v]
end

function _model(m, sigma, epsilon, kij)
    mv = _real_vector(m, "m")
    sv = _real_vector(sigma, "sigma_A")
    ev = _real_vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(sv) == n && length(ev) == n ||
        throw(DimensionMismatch("component parameter vectors must have equal lengths"))
    all(t -> t > 0, mv) || throw(ArgumentError("all segment numbers must be positive"))
    all(t -> t > 0, sv) || throw(ArgumentError("all diameters must be positive"))
    all(t -> t > 0, ev) || throw(ArgumentError("all energy parameters must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))

    k = Matrix{Float64}(undef, n, n)
    for i in 1:n, j in 1:n
        k[i, j] = _real_scalar(kij[i, j], "kij")
    end
    for i in 1:n
        abs(k[i, i]) <= 1e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        k[i, i] = 0.0
        for j in 1:(i - 1)
            abs(k[i, j] - k[j, i]) <=
                1e-12 * max(1.0, abs(k[i, j]), abs(k[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            value = (k[i, j] + k[j, i]) / 2
            k[i, j] = value
            k[j, i] = value
        end
    end

    sig3 = [(0.5 * (sv[i] + sv[j]))^3 for i in 1:n, j in 1:n]
    energy = [sqrt(ev[i]) * sqrt(ev[j]) * (1 - k[i, j])
              for i in 1:n, j in 1:n]
    all(isfinite, sig3) && all(isfinite, energy) ||
        throw(ArgumentError("parameters exceed the numerical range"))
    return Model(mv, sv, ev, sig3, energy)
end

function _composition(x, n)
    xv = _real_vector(x, "x")
    length(xv) == n || throw(DimensionMismatch("x must have n entries"))
    all(t -> t >= 0, xv) || throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xv)
    total > 0 && abs(total - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xv ./ total
end

function _masses(mass, n)
    values = _real_vector(mass, "molar_mass_g_mol")
    length(values) == n || throw(DimensionMismatch("molar masses must have n entries"))
    all(t -> t > 0, values) || throw(ArgumentError("molar masses must be positive"))
    return values
end

# This kernel intentionally accepts complex T or unconstrained complex x.
# Public input validation and normalization happen outside the kernel.
function _context(model, T, x)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    mbar = sum(x[i] * model.m[i] for i in 1:n)
    q = ntuple(j -> (pi / 6) *
        sum(x[i] * model.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    f1 = 1 - 1 / mbar
    f2 = f1 * (1 - 2 / mbar)
    ap = [row[1] + f1 * row[2] + f2 * row[3] for row in A_COEFFICIENTS]
    bp = [row[1] + f1 * row[2] + f2 * row[3] for row in B_COEFFICIENTS]
    order1 = zero(T + mbar)
    order2 = zero(T + mbar)
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * model.m[i] * model.m[j] * model.sigma3[i, j]
        energy = model.energy[i, j] / T
        order1 += weight * energy
        order2 += weight * energy^2
    end
    pscale = K_B * T * 1e30 / q[4]
    return (model=model, T=T, x=x, d=d, q=q, mbar=mbar,
            ap=ap, bp=bp, order1=order1, order2=order2, pscale=pscale)
end

# Horner evaluation of a polynomial and its first derivative.
function _poly_and_derivative(coefficients, eta)
    value = coefficients[end]
    derivative = zero(value + eta)
    for j in (length(coefficients) - 1):-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[j]
    end
    return value, derivative
end

# Returns a = Ares/(N k T) = Ares_molar/(R T), and total Z.
# Moment ratios remove density divisions from the BMCSL expression.
# Consequently eta=0 is a regular, exactly evaluable ideal-gas limit.
function _helmholtz(c, eta)
    u = 1 - eta
    rho_number = eta / c.q[4]
    zeta2 = rho_number * c.q[3]
    c12 = c.q[2] * c.q[3] / (c.q[1] * c.q[4])
    c23 = c.q[3]^3 / (c.q[1] * c.q[4]^2)

    ahs = 3 * c12 * eta / u + c23 * eta / u^2 +
          (c23 - 1) * log1p(-eta)
    zhs = eta / u + 3 * c12 * eta / u^2 +
          c23 * eta^2 * (3 - eta) / u^3

    achain = zero(eta + c.mbar)
    zchain = zero(eta + c.mbar)
    for i in eachindex(c.x)
        contact = c.d[i] / 2
        dz = contact * zeta2
        gminusone = eta / u + 3 * dz / u^2 + 2 * dz^2 / u^3
        g = 1 + gminusone
        rho_dg = eta / u^2 + 3 * dz * (1 + eta) / u^3 +
                 dz^2 * (4 + 2 * eta) / u^4
        weight = c.x[i] * (c.model.m[i] - 1)
        achain -= weight * log1p(gminusone)
        zchain -= weight * rho_dg / g
    end

    I1, I1prime = _poly_and_derivative(c.ap, eta)
    I2, I2prime = _poly_and_derivative(c.bp, eta)
    # The reciprocal corrects the printed right-hand side of A.11.
    C1 = 1 / (1 + c.mbar * (8 * eta - 2 * eta^2) / u^4 +
              (1 - c.mbar) * (20 * eta - 27 * eta^2 +
               12 * eta^3 - 2 * eta^4) / (u * (2 - eta))^2)
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u * (2 - eta))^3)

    adisp = -2 * pi * rho_number * I1 * c.order1 -
            pi * rho_number * c.mbar * C1 * I2 * c.order2
    zdisp = -2 * pi * rho_number * (I1 + eta * I1prime) * c.order1 -
            pi * rho_number * c.mbar * c.order2 *
            (C1 * (I2 + eta * I2prime) + C2 * eta * I2)

    return c.mbar * ahs + achain + adisp,
           1 + c.mbar * zhs + zchain + zdisp
end

function _pressure_eta(c, eta)
    _, Z = _helmholtz(c, eta)
    return c.pscale * eta * Z
end

# Analytic continuation of the explicit pressure expression gives dP/deta.
function _pressure_slope(c, eta)
    _, Z = _helmholtz(c, complex(eta, COMPLEX_STEP))
    return c.pscale * (real(Z) + eta * imag(Z) / COMPLEX_STEP)
end

function _chemical(c, eta)
    a, Z = _helmholtz(c, eta)
    n = length(c.x)
    if n == 1
        return (a=a, Z=Z, mu=[a + Z - 1])
    end
    rho_number = eta / c.q[4]
    gradient = zeros(n)
    for i in 1:n
        xp = complex.(c.x)
        xp[i] += complex(0.0, COMPLEX_STEP)
        cp = _context(c.model, c.T, xp)
        ap, _ = _helmholtz(cp, rho_number * cp.q[4])
        gradient[i] = imag(ap) / COMPLEX_STEP
    end
    average = sum(c.x .* gradient)
    mu = [a + Z - 1 + gradient[i] - average for i in 1:n]
    return (a=a, Z=Z, mu=mu)
end

function _temperature_derivative(c, eta)
    rho_number = eta / c.q[4]
    ct = _context(c.model, complex(c.T, COMPLEX_STEP), c.x)
    at, _ = _helmholtz(ct, rho_number * ct.q[4])
    return imag(at) / COMPLEX_STEP
end

function _bisect(f, lo, hi)
    flo, fhi = f(lo), f(hi)
    isfinite(flo) && isfinite(fhi) || error("nonfinite root bracket")
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) || error("root is not bracketed")
    for iteration in 1:160
        mid = lo + (hi - lo) / 2
        if mid == lo || mid == hi
            return abs(flo) < abs(fhi) ? lo : hi
        end
        fm = f(mid)
        isfinite(fm) || error("nonfinite value during root refinement")
        fm == 0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return abs(flo) < abs(fhi) ? lo : hi
end

function _distinct(values)
    sort!(values)
    result = Float64[]
    for value in values
        if isempty(result) || abs(value - result[end]) > 1e-11
            push!(result, value)
        end
    end
    return result
end

function _minimum_slope(c, lo, hi)
    ratio = (sqrt(5.0) - 1) / 2
    p = hi - ratio * (hi - lo)
    q = lo + ratio * (hi - lo)
    fp, fq = _pressure_slope(c, p), _pressure_slope(c, q)
    for iteration in 1:65
        if fp < fq
            hi, q, fq = q, p, fp
            p = hi - ratio * (hi - lo)
            fp = _pressure_slope(c, p)
        else
            lo, p, fp = p, q, fq
            q = lo + ratio * (hi - lo)
            fq = _pressure_slope(c, q)
        end
    end
    return fp < fq ? p : q
end

# Locate mechanical spinodals. Refining positive local minima of dP/deta
# also detects narrow negative-slope intervals near a critical point.
function _turning_points(c)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(range(log(1e-14), log(1e-3); length=100)),
        collect(range(1e-3, ETA_LIMIT; length=1200)))))
    slopes = [_pressure_slope(c, eta) for eta in grid]
    all(isfinite, slopes) || error("nonfinite pressure derivatives")
    points = Float64[]
    for i in 1:(length(grid) - 1)
        slopes[i] == 0 && push!(points, grid[i])
        if slopes[i] != 0 && slopes[i + 1] != 0 &&
           signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(points, _bisect(e -> _pressure_slope(c, e), grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i - 1] > 0 && slopes[i] > 0 && slopes[i + 1] > 0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            minimum_eta = _minimum_slope(c, grid[i - 1], grid[i + 1])
            if _pressure_slope(c, minimum_eta) < 0
                push!(points, _bisect(e -> _pressure_slope(c, e),
                                      grid[i - 1], minimum_eta))
                push!(points, _bisect(e -> _pressure_slope(c, e),
                                      minimum_eta, grid[i + 1]))
            end
        end
    end
    return _distinct(points)
end

function _density_root(c, P, lo, hi)
    flo = _pressure_eta(c, lo) - P
    fhi = _pressure_eta(c, hi) - P
    flo == 0 && return lo
    fhi == 0 && return hi
    signbit(flo) != signbit(fhi) || error("density root is not bracketed")

    ideal_eta = P / c.pscale
    eta = lo < ideal_eta < hi ? ideal_eta : lo + (hi - lo) / 2
    best_eta = eta
    best_error = Inf
    for iteration in 1:160
        f = _pressure_eta(c, eta) - P
        isfinite(f) || error("nonfinite pressure in density iteration")
        if abs(f) < best_error
            best_eta, best_error = eta, abs(f)
        end
        abs(f) <= max(16 * eps(Float64) * P, 1e-280) && return eta
        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi, fhi = eta, f
        end
        if hi - lo <= 8 * eps(Float64) * max(abs(lo), abs(hi), 1e-280)
            return best_eta
        end
        slope = _pressure_slope(c, eta)
        trial = eta - f / slope
        if !isfinite(trial) || !(lo < trial < hi)
            trial = lo + (hi - lo) / 2
        end
        if trial == eta
            trial = lo + (hi - lo) / 2
        end
        eta = trial
    end
    return best_eta
end

function _density_roots(c, P; turns=nothing)
    spinodals = turns === nothing ? _turning_points(c) : turns
    bounds = vcat([0.0], spinodals, [ETA_LIMIT])
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        _pressure_slope(c, (lo + hi) / 2) > 0 || continue
        flo, fhi = _pressure_eta(c, lo) - P, _pressure_eta(c, hi) - P
        if flo == 0 || fhi == 0 || signbit(flo) != signbit(fhi)
            eta = _density_root(c, P, lo, hi)
            if eta > 0 && _pressure_slope(c, eta) > 0 &&
               abs(_pressure_eta(c, eta) - P) <= max(1e-5, 2e-9 * P)
                push!(roots, eta)
            end
        end
    end
    return _distinct(roots)
end

function _reduced_gibbs(c, eta)
    a, Z = _helmholtz(c, eta)
    Z > 0 || return Inf
    return a + Z - 1 - log(Z)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density.
Density zero is accepted as the exact ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _real_scalar(rho_mol_m3, "rho_mol_m3")
    rho >= 0 || throw(ArgumentError("density must be nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    c = _context(model, T, xv)
    eta = rho * NUMBER_DENSITY_FACTOR * c.q[4]
    0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "density exceeds the supported packing fraction"))
    a, Z = _helmholtz(c, eta)
    P = rho * R * T * Z
    all(isfinite, (P, Z, a)) || error("nonfinite EOS result")
    return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a,
            eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density, highest-density, or minimum-Gibbs mechanically
stable density root for phase "vapor", "liquid", or "stable".

Sres_J_mol_K uses the fixed-(T,density) ideal reference of the supplied
public table. Sres_TP_J_mol_K additionally supplies the pressure-reference
residual entropy from paper Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    mass = _masses(molar_mass_g_mol, length(model.m))
    c = _context(model, T, xv)
    roots = _density_roots(c, P)
    isempty(roots) && error("no mechanically stable density root at the requested T and P")
    eta = if selection == "vapor"
        first(roots)
    elseif selection == "liquid"
        last(roots)
    else
        roots[argmin([_reduced_gibbs(c, e) for e in roots])]
    end

    properties = _chemical(c, eta)
    a, Z = properties.a, properties.Z
    Z > 0 || error("selected state has nonpositive compressibility")
    aT = _temperature_derivative(c, eta)
    lnphi = properties.mu .- log(Z)
    rho = eta / (c.q[4] * NUMBER_DENSITY_FACTOR)
    Ares = R * T * a
    Ures = -R * T^2 * aT
    Hres = Ures + R * T * (Z - 1)
    Sres_TV = R * (-T * aT - a)
    Sres_TP = Sres_TV + R * log(Z)
    Gres_TP = R * T * (a + Z - 1 - log(Z))
    all(isfinite, (rho, Z, Ares, Hres, Sres_TV, Sres_TP, Gres_TP)) &&
        all(isfinite, lnphi) || error("nonfinite thermodynamic state")

    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xv .* mass) / 1000,
            P_Pa=P, Z=Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
            Sres_J_mol_K=Sres_TV, Sres_TV_J_mol_K=Sres_TV,
            Sres_TP_J_mol_K=Sres_TP, Ures_J_mol=Ures,
            Gres_J_mol=Gres_TP, lnphi=lnphi, eta=eta,
            density_root_count=length(roots), converged=true)
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _pure_difference(c, P, turns)
    roots = _density_roots(c, P; turns=turns)
    length(roots) >= 2 || return nothing
    return _reduced_gibbs(c, last(roots)) - _reduced_gibbs(c, first(roots))
end

function _pure_saturation(c)
    turns = _turning_points(c)
    length(turns) >= 2 ||
        return _bubble_failure(length(c.x), "no distinct subcritical saturation branches")
    pressures = [_pressure_eta(c, e) for e in turns]
    pmax, pmin = maximum(pressures), minimum(pressures)
    pmax > 0 || return _bubble_failure(length(c.x), "no positive saturation interval")
    low = max(1e-8, pmax * 1e-12, pmin + 1e-9 * max(pmax, abs(pmin)))
    high = pmax * (1 - 1e-9)
    low < high || return _bubble_failure(length(c.x), "unresolved saturation interval")

    previous_p = NaN
    previous_f = NaN
    for P in exp.(range(log(low), log(high); length=140))
        f = _pure_difference(c, P, turns)
        f === nothing && continue
        if isfinite(previous_f) && (f == 0 || signbit(f) != signbit(previous_f))
            pressure = if f == 0
                P
            else
                exp(_bisect(logp -> begin
                    value = _pure_difference(c, exp(logp), turns)
                    value === nothing && error("lost saturation branches")
                    value
                end, log(previous_p), log(P)))
            end
            roots = _density_roots(c, pressure; turns=turns)
            etaV, etaL = first(roots), last(roots)
            etaL / etaV > 1.001 ||
                return _bubble_failure(length(c.x), "coexisting phases are not resolved")
            return (P_Pa=pressure, y_vapor=copy(c.x),
                    rho_liquid_mol_m3=etaL / (c.q[4] * NUMBER_DENSITY_FACTOR),
                    rho_vapor_mol_m3=etaV / (c.q[4] * NUMBER_DENSITY_FACTOR),
                    converged=true, method="bracketed pure saturation")
        end
        previous_p, previous_f = P, f
    end
    return _bubble_failure(length(c.x), "could not bracket saturation chemical potentials")
end

_softplus(v) = max(v, 0.0) + log1p(exp(-abs(v)))

function _vapor_composition(logit)
    logy = [-_softplus(-logit), -_softplus(logit)]
    y = exp.(logy)
    total = sum(y)
    y ./= total
    logy .-= log(total)
    return y, logy
end

# Unknowns are log(etaL), log(etaV), log(y1/y2).
# Residual chemical potentials use the ideal term log(rho*x), so negative
# trial pressures do not cause logarithms of pressure during Newton steps.
function _bubble_evaluate(u, cL)
    all(isfinite, u) || return nothing
    (-650 < u[1] < log(ETA_LIMIT) &&
     -650 < u[2] < log(ETA_LIMIT) &&
     abs(u[3]) < 600) || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    y, logy = _vapor_composition(u[3])
    cV = _context(cL.model, cL.T, y)
    logrhoL = u[1] - log(cL.q[4])
    logrhoV = u[2] - log(cV.q[4])
    logrhoL - logrhoV > 1e-5 || return nothing

    L, V = _chemical(cL, etaL), _chemical(cV, etaV)
    f = [
        etaL * L.Z - etaV * V.Z * cL.q[4] / cV.q[4],
        L.mu[1] - V.mu[1] + logrhoL - logrhoV + log(cL.x[1]) - logy[1],
        L.mu[2] - V.mu[2] + logrhoL - logrhoV + log(cL.x[2]) - logy[2],
    ]
    all(isfinite, f) || return nothing
    return (f=f, etaL=etaL, etaV=etaV, y=y, logy=logy,
            cV=cV, L=L, V=V, log_density_ratio=logrhoL - logrhoV)
end

function _bubble_jacobian(u, s, cL)
    J = Matrix{Float64}(undef, 3, 3)
    for j in 1:3
        h = 3e-6 * max(1.0, abs(u[j]))
        plus, minus = copy(u), copy(u)
        plus[j] += h
        minus[j] -= h
        sp, sm = _bubble_evaluate(plus, cL), _bubble_evaluate(minus, cL)
        if sp !== nothing && sm !== nothing
            J[:, j] = (sp.f .- sm.f) ./ (2 * h)
        elseif sp !== nothing
            J[:, j] = (sp.f .- s.f) ./ h
        elseif sm !== nothing
            J[:, j] = (s.f .- sm.f) ./ h
        else
            return nothing
        end
    end
    return J
end

function _newton_bubble(cL, initial)
    u = copy(initial)
    for iteration in 1:100
        s = _bubble_evaluate(u, cL)
        s === nothing && return nothing
        PL = cL.pscale * s.etaL * s.L.Z
        PV = s.cV.pscale * s.etaV * s.V.Z
        if maximum(abs, s.f) < 1e-8 &&
           min(PL, PV) > 0 &&
           abs(PL - PV) <= max(1e-4, 1e-7 * max(PL, PV)) &&
           s.log_density_ratio > 1e-3 &&
           _pressure_slope(cL, s.etaL) > 0 &&
           _pressure_slope(s.cV, s.etaV) > 0
            return (state=s, iterations=iteration)
        end

        J = _bubble_jacobian(u, s, cL)
        J === nothing && return nothing
        step = try
            -(J \ s.f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        step ./= max(1.0, abs(step[1]) / 0.6,
                     abs(step[2]) / 3.0, abs(step[3]) / 4.0)

        old_merit = sum(abs2, s.f)
        accepted = false
        damping = 1.0
        for attempt in 1:26
            trial = u .+ damping .* step
            st = _bubble_evaluate(trial, cL)
            if st !== nothing &&
               sum(abs2, st.f) < (1 - 1e-4 * damping) * old_merit
                u = trial
                accepted = true
                break
            end
            damping /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(cL, solution, turnsL)
    s = solution.state
    PL = _pressure_eta(cL, s.etaL)
    PV = _pressure_eta(s.cV, s.etaV)
    P = (PL + PV) / 2
    P > 0 || return nothing
    rootsL = _density_roots(cL, P; turns=turnsL)
    rootsV = _density_roots(s.cV, P)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    etaL, etaV = last(rootsL), first(rootsV)
    abs(etaL - s.etaL) <= max(1e-8, 1e-5 * etaL) || return nothing
    abs(etaV - s.etaV) <= max(1e-10, 1e-5 * etaV) || return nothing

    L, V = _chemical(cL, etaL), _chemical(s.cV, etaV)
    min(L.Z, V.Z) > 0 || return nothing
    fugacity_error = log.(cL.x) .+ L.mu .- log(L.Z) .-
                     s.logy .- V.mu .+ log(V.Z)
    maximum(abs, fugacity_error) < 5e-7 || return nothing
    rhoL = etaL / (cL.q[4] * NUMBER_DENSITY_FACTOR)
    rhoV = etaV / (s.cV.q[4] * NUMBER_DENSITY_FACTOR)
    rhoL > 1.001 * rhoV || return nothing

    return (P_Pa=P, y_vapor=copy(s.y),
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            converged=true, iterations=solution.iterations,
            fugacity_log_residual=maximum(abs, fugacity_error),
            method="damped coupled equilibrium solve")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from pressure and component chemical-potential
equality. Pure-component endpoints use bracketed saturation. A failed solve
returns converged=false and NaN numerical fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)
    cL = _context(model, T, x)
    if n == 1 || any(iszero, x)
        return _pure_saturation(cL)
    end

    turnsL = _turning_points(cL)
    seeds = Float64[]
    if length(turnsL) >= 2
        extrema = [_pressure_eta(cL, eta) for eta in turnsL]
        pmax, pmin = maximum(extrema), minimum(extrema)
        if pmax > max(0.0, pmin)
            pseed = pmin < 0 ? max(1.0, pmax * 1e-6) : (pmin + pmax) / 2
            roots = _density_roots(cL, pseed; turns=turnsL)
            !isempty(roots) && push!(seeds, last(roots))
        end
    end
    append!(seeds, [0.40, 0.50, 0.30, 0.60, 0.22, 0.14, 0.68])
    seeds = unique(seeds)
    logx = log.(x)

    for mode in 1:4
        for etaL in seeds
            _pressure_slope(cL, etaL) > 0 || continue
            if length(turnsL) >= 2 && etaL <= last(turnsL)
                continue
            end
            liquid = _chemical(cL, etaL)
            all(isfinite, liquid.mu) || continue
            weights = logx .+ liquid.mu
            largest = maximum(weights)
            logsum = largest + log(sum(exp.(weights .- largest)))
            ideal_logit = weights[1] - weights[2]
            logit = if mode == 1
                ideal_logit
            elseif mode == 2
                logx[1] - logx[2]
            elseif mode == 3
                ideal_logit + 3.0
            else
                ideal_logit - 3.0
            end
            logit = clamp(logit, -500.0, 500.0)
            y, _ = _vapor_composition(logit)
            cV = _context(model, T, y)
            upper_etaV = min(0.18, 0.7 * etaL * cV.q[4] / cL.q[4])
            logetaV = clamp(log(etaL) - log(cL.q[4]) + logsum + log(cV.q[4]),
                            -600.0, log(upper_etaV))
            initial = [log(etaL), logetaV, logit]
            solution = _newton_bubble(cL, initial)
            solution === nothing && continue
            verified = _verify_bubble(cL, solution, turnsL)
            verified !== nothing && return verified
        end
    end
    return _bubble_failure(n,
        "no distinct vapor-liquid solution converged from the bounded multistart search")
end

end