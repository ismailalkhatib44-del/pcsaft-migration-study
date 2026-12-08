module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = 0.7404
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Index 1 represents power zero.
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
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return v
end

function _vector(value, name)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name contains nonfinite values"))
    return v
end

function _prepare(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$name has incorrect length"))
        all(z -> z > 0.0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij contains nonfinite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = (kk + transpose(kk)) / 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    return t, xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n ||
        throw(ArgumentError("molar_mass_g_mol has incorrect length"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

_diameter(T, p, i) =
    p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))

function _density_scale(T, x, p)
    moment = sum(x[i] * p.m[i] * _diameter(T, p, i)^3
                 for i in eachindex(x))
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * moment
end

# Analytic Helmholtz energy and its density derivative.
#
# The kernel deliberately does not normalize x. Complex composition
# perturbations therefore differentiate independent mole fractions, as
# required by the chemical-potential projection in Appendix A.
#
# It is also analytic in T and rho, permitting complex-step differentiation.
function _kernel(T, rho, x, p)
    n = length(x)
    d = [_diameter(T, p, i) for i in 1:n]
    z = zero(T + rho + x[1])
    M0 = z
    M1 = z
    M2 = z
    M3 = z
    for i in 1:n
        w = x[i] * p.m[i]
        M0 += w
        M1 += w * d[i]
        M2 += w * d[i]^2
        M3 += w * d[i]^3
    end
    mbar = M0
    number_density = rho * NUMBER_DENSITY_FACTOR
    q = (pi / 6.0) * number_density
    eta = q * M3
    zeta2 = q * M2
    u = 1.0 - eta

    # A.6 rewritten using density-independent moment ratios.
    # This remains regular at rho = 0 and avoids divisions by zeta0 or eta.
    ratio1 = M1 * M2 / (M0 * M3)
    ratio2 = M2^3 / (M0 * M3^2)
    ahs = 3.0 * ratio1 * eta / u +
          ratio2 * eta / u^2 +
          (ratio2 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * ratio1 * eta / u^2 +
          ratio2 * eta^2 * (3.0 - eta) / u^3

    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in 1:n
        h = d[i] / 2.0
        gm1 = eta / u + 3.0 * h * zeta2 / u^2 +
              2.0 * h^2 * zeta2^2 / u^3
        g = 1.0 + gm1
        rho_dg = eta / u^2 +
                 h * (3.0 * zeta2 / u^2 +
                      6.0 * zeta2 * eta / u^3) +
                 h^2 * (4.0 * zeta2^2 / u^3 +
                        6.0 * zeta2^2 * eta / u^4)
        w = x[i] * (p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rho_dg / g
    end

    fchain = (mbar - 1.0) / mbar
    gchain = fchain * (mbar - 2.0) / mbar
    I1 = z
    I2 = z
    J1 = z
    J2 = z
    power = one(eta)
    for j in 1:7
        aa = A0[j] + fchain * A1[j] + gchain * A2[j]
        bb = B0[j] + fchain * B1[j] + gchain * B2[j]
        I1 += aa * power
        I2 += bb * power
        J1 += j * aa * power
        J2 += j * bb * power
        power *= eta
    end

    numerator_f = 8.0 * eta - 2.0 * eta^2
    numerator_g = 20.0 * eta - 27.0 * eta^2 +
                  12.0 * eta^3 - 2.0 * eta^4
    v = u * (2.0 - eta)
    F = numerator_f / u^4
    G = numerator_g / v^2
    Fprime = (8.0 - 4.0 * eta) / u^4 +
             4.0 * numerator_f / u^5
    Gprime = (20.0 - 54.0 * eta + 36.0 * eta^2 -
              8.0 * eta^3) / v^2 +
             2.0 * numerator_g * (3.0 - 2.0 * eta) / v^3
    C1 = inv(1.0 + mbar * F + (1.0 - mbar) * G)
    C2 = -C1^2 * (mbar * Fprime + (1.0 - mbar) * Gprime)

    S1 = z
    S2 = z
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        epsilonij = sqrt(p.epsilon[i] * p.epsilon[j]) *
                    (1.0 - p.kij[i, j])
        e = epsilonij / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        S1 += w * e
        S2 += w * e^2
    end
    adisp = -2.0 * pi * number_density * I1 * S1 -
            pi * number_density * mbar * C1 * I2 * S2
    zdisp = -2.0 * pi * number_density * J1 * S1 -
            pi * number_density * mbar *
            (C1 * J2 + C2 * eta * I2) * S2
    return (a = ahc + adisp, Z = 1.0 + zhc + zdisp, eta = eta)
end

_pressure(T, rho, x, p) = R * T * rho * _kernel(T, rho, x, p).Z

function _pressure_slope(T, rho, x, p)
    h = COMPLEX_STEP * max(abs(rho), 1.0)
    return imag(_pressure(T, rho + im * h, x, p)) / h
end

function _temperature_derivative(T, rho, x, p)
    h = COMPLEX_STEP * T
    return imag(_kernel(T + im * h, rho, x, p).a) / h
end

function _chemical(T, rho, x, p)
    state = _kernel(T, rho, x, p)
    ax = zeros(length(x))
    for i in eachindex(x)
        xc = complex.(x)
        xc[i] += im * COMPLEX_STEP
        ax[i] = imag(_kernel(T, rho, xc, p).a) / COMPLEX_STEP
    end
    weighted = sum(x .* ax)
    mu = [state.a + state.Z - 1.0 + ax[i] - weighted
          for i in eachindex(x)]
    return state, mu
end

function _bisect(f, lo, hi; maxiter = 160)
    flo = f(lo)
    fhi = f(hi)
    (isfinite(flo) && isfinite(fhi)) || return NaN
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return NaN
    for unused in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        if mid == lo || mid == hi
            return abs(flo) < abs(fhi) ? lo : hi
        end
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return abs(flo) < abs(fhi) ? lo : hi
end

function _unique_sorted(values; rtol = 1.0e-10)
    sort!(values)
    out = Float64[]
    for v in values
        isfinite(v) || continue
        if isempty(out) ||
           abs(v - out[end]) > rtol * max(abs(v), abs(out[end]), 1.0e-14)
            push!(out, v)
        end
    end
    return out
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for unused in 1:64
        if fa <= fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    return fa <= fb ? a : b
end

# Locate pressure extrema first, then solve pressure on monotone intervals.
# A local minimum search also resolves narrow near-critical negative-slope
# regions whose two extrema can fall between adjacent scan points.
function _turning_points(T, x, p)
    scale = _density_scale(T, x, p)
    grid = vcat(0.0,
                exp.(range(log(1.0e-12), log(0.015), length = 80)),
                collect(range(0.015, ETA_MAX, length = 421))[2:end])
    f(eta) = _pressure_slope(T, eta / scale, x, p)
    slopes = [f(e) for e in grid]
    roots = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = slopes[i], slopes[i + 1]
        (isfinite(a) && isfinite(b)) || continue
        a == 0.0 && push!(roots, grid[i])
        if signbit(a) != signbit(b)
            push!(roots, _bisect(f, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        a, b, c = slopes[i - 1], slopes[i], slopes[i + 1]
        if isfinite(a) && isfinite(b) && isfinite(c) &&
           b > 0.0 && b < a && b <= c
            em = _golden_minimum(f, grid[i - 1], grid[i + 1])
            if f(em) < 0.0
                push!(roots, _bisect(f, grid[i - 1], em))
                push!(roots, _bisect(f, em, grid[i + 1]))
            end
        end
    end
    return _unique_sorted(roots)
end

function _roots_on_intervals(T, P, x, p, turns)
    scale = _density_scale(T, x, p)
    bounds = vcat(0.0, turns, ETA_MAX)
    f(eta) = _pressure(T, eta / scale, x, p) - P
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        flo, fhi = f(lo), f(hi)
        (isfinite(flo) && isfinite(fhi)) || continue
        eta = NaN
        if flo == 0.0
            eta = lo
        elseif fhi == 0.0
            eta = hi
        elseif signbit(flo) != signbit(fhi)
            eta = _bisect(f, lo, hi)
        end
        if isfinite(eta) && eta > 0.0 && eta <= ETA_MAX
            rho = eta / scale
            if _pressure_slope(T, rho, x, p) > 0.0
                push!(roots, rho)
            end
        end
    end
    return _unique_sorted(roots; rtol = 1.0e-9)
end

function _density_roots(T, P, x, p)
    turns = _turning_points(T, x, p)
    return _roots_on_intervals(T, P, x, p, turns)
end

function _failed_state(n, message)
    return (rho_mol_m3 = NaN, rho_mass_kg_m3 = NaN, Z = NaN,
            Ares_J_mol = NaN, Hres_J_mol = NaN,
            Sres_J_mol_K = NaN, Sres_TP_J_mol_K = NaN,
            Gres_J_mol = NaN, lnphi = fill(NaN, n),
            converged = false, message = message, root_count = 0)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. A zero-density vacuum
limit is allowed. Mechanical stability is reported separately from successful
evaluation. Inputs are SI except sigma_A in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    eta = rho * _density_scale(T, xx, p)
    eta <= ETA_MAX ||
        throw(ArgumentError("density exceeds the supported packing fraction"))
    state = _kernel(T, rho, xx, p)
    pressure = R * T * rho * state.Z
    ok = all(isfinite, (pressure, state.Z, state.a))
    return (P_Pa = pressure, Z = state.Z,
            Ares_J_mol = R * T * state.a,
            converged = ok, eta = eta,
            mechanically_stable = _pressure_slope(T, rho, xx, p) > 0.0,
            message = ok ? "evaluated" : "nonfinite EOS evaluation")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a positive-slope density root: lowest for vapor, highest for liquid,
or lowest homogeneous Gibbs energy for stable.

Sres_J_mol_K uses the equal-temperature/equal-density ideal-gas reference
of the supplied public table. Sres_TP_J_mol_K adds R*log(Z), giving the
equal-temperature/equal-pressure reference of Gross equation A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(T, P, xx, p)
    isempty(roots) &&
        return _failed_state(length(xx), "no mechanically stable density root")

    index = 1
    if ph == "liquid"
        index = length(roots)
    elseif ph == "stable"
        gibbs = [begin
            s = _kernel(T, r, xx, p)
            s.Z > 0.0 ? s.a + s.Z - 1.0 - log(s.Z) : Inf
        end for r in roots]
        index = argmin(gibbs)
    end
    rho = roots[index]
    state, mu = _chemical(T, rho, xx, p)
    state.Z > 0.0 ||
        return _failed_state(length(xx), "selected root has nonpositive Z")
    aT = _temperature_derivative(T, rho, xx, p)
    A = R * T * state.a
    H = R * T * (-T * aT + state.Z - 1.0)
    Sv = R * (-T * aT - state.a)
    Sp = Sv + R * log(state.Z)
    G = R * T * (state.a + state.Z - 1.0 - log(state.Z))
    lnphi = mu .- log(state.Z)
    calculated_pressure = R * T * rho * state.Z
    pressure_error = abs(calculated_pressure - P)
    ok = all(isfinite, (rho, state.Z, A, H, Sv, Sp, G)) &&
         all(isfinite, lnphi) &&
         pressure_error <= max(1.0e-4, 1.0e-7 * P)
    return (rho_mol_m3 = rho,
            rho_mass_kg_m3 = rho * sum(xx .* mass) / 1000.0,
            Z = state.Z, Ares_J_mol = A, Hres_J_mol = H,
            Sres_J_mol_K = Sv, Sres_TP_J_mol_K = Sp,
            Gres_J_mol = G, lnphi = lnphi, converged = ok,
            root_count = length(roots), eta = state.eta,
            pressure_error_Pa = pressure_error,
            message = ok ? "converged" : "density or property check failed")
end

function _single_parameter(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# Pure coexistence is used for endpoint bubble points and initial guesses.
# Both densities are pressure roots; Gibbs equality determines pressure.
function _pure_saturation(T, p)
    x = [1.0]
    turns = _turning_points(T, x, p)
    length(turns) >= 2 || return nothing
    scale = _density_scale(T, x, p)
    pmax = _pressure(T, turns[1] / scale, x, p)
    pmin = _pressure(T, turns[2] / scale, x, p)
    (isfinite(pmax) && isfinite(pmin) &&
     pmax > 0.0 && pmax > pmin) || return nothing

    lower = max(pmax * 1.0e-14, pmin + (pmax - pmin) * 1.0e-10)
    upper = pmax * (1.0 - 1.0e-10)
    (lower > 0.0 && upper > lower) || return nothing

    function difference(logP)
        P = exp(logP)
        roots = _roots_on_intervals(T, P, x, p, turns)
        length(roots) >= 2 || return NaN
        vapor = _kernel(T, first(roots), x, p)
        liquid = _kernel(T, last(roots), x, p)
        (vapor.Z > 0.0 && liquid.Z > 0.0) || return NaN
        return liquid.a + liquid.Z - 1.0 - log(liquid.Z) -
               (vapor.a + vapor.Z - 1.0 - log(vapor.Z))
    end

    # Scanning also tolerates numerically unusable extreme low-pressure ends.
    logs = collect(range(log(lower), log(upper), length = 65))
    previous_log = NaN
    previous_value = NaN
    solution = NaN
    for lp in logs
        value = difference(lp)
        if isfinite(value)
            if value == 0.0
                solution = lp
                break
            elseif isfinite(previous_value) &&
                   signbit(value) != signbit(previous_value)
                solution = _bisect(difference, previous_log, lp)
                break
            end
            previous_log, previous_value = lp, value
        end
    end
    isfinite(solution) || return nothing
    P = exp(solution)
    roots = _roots_on_intervals(T, P, x, p, turns)
    length(roots) >= 2 || return nothing
    abs(difference(solution)) <= 1.0e-7 || return nothing
    rl, rv = last(roots), first(roots)
    rl > rv * (1.0 + 1.0e-5) || return nothing
    pl = _pressure(T, rl, x, p)
    pv = _pressure(T, rv, x, p)
    max(abs(pl - P), abs(pv - P)) <= max(1.0e-4, 1.0e-6 * P) ||
        return nothing
    return (P = P, rhol = rl, rhov = rv)
end

function _logistic(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    end
    e = exp(v)
    return e / (1.0 + e)
end

_logit(v) = log(v) - log1p(-v)

# Unknowns are log(rho_liquid), log(rho_vapor), and logit(y1).
# Chemical-potential equations use log(rho*x) + mu_res/(RT), which remains
# evaluable through negative-pressure intermediate iterates.
function _bubble_residual(q, T, x, p)
    all(isfinite, q) || return nothing
    (abs(q[1]) < 700.0 && abs(q[2]) < 700.0 && abs(q[3]) < 36.0) ||
        return nothing
    rl, rv = exp(q[1]), exp(q[2])
    rl > rv * (1.0 + 1.0e-7) || return nothing
    y1 = _logistic(q[3])
    y = [y1, 1.0 - y1]
    el = rl * _density_scale(T, x, p)
    ev = rv * _density_scale(T, y, p)
    (0.0 < el < ETA_MAX && 0.0 < ev < ETA_MAX) || return nothing
    liquid, mul = _chemical(T, rl, x, p)
    vapor, muv = _chemical(T, rv, y, p)
    logr = q[1] - q[2]
    f = [(rl * liquid.Z - rv * vapor.Z) / sqrt(rl * rv),
         logr + log(x[1] / y[1]) + mul[1] - muv[1],
         logr + log(x[2] / y[2]) + mul[2] - muv[2]]
    return all(isfinite, f) ? f : nothing
end

function _bubble_newton(seed, T, x, p)
    q = copy(seed)
    f = _bubble_residual(q, T, x, p)
    f === nothing && return nothing
    for iteration in 1:90
        residual = maximum(abs.(f))
        residual <= 2.0e-9 &&
            return (q = q, iterations = iteration, residual = residual)

        J = Matrix{Float64}(undef, 3, 3)
        h = 1.0e-5
        for j in 1:3
            plus = copy(q)
            minus = copy(q)
            plus[j] += h
            minus[j] -= h
            fp = _bubble_residual(plus, T, x, p)
            fm = _bubble_residual(minus, T, x, p)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp - fm) / (2.0 * h)
            elseif fp !== nothing
                J[:, j] = (fp - f) / h
            elseif fm !== nothing
                J[:, j] = (f - fm) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        primary_step = try
            -(J \ f)
        catch
            fill(NaN, 3)
        end
        merit = sum(abs2, f)
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = if damping == 0.0
                copy(primary_step)
            else
                try
                    -((transpose(J) * J + damping * I) \ (transpose(J) * f))
                catch
                    fill(NaN, 3)
                end
            end
            all(isfinite, step) || continue
            step ./= max(1.0, maximum(abs.(step)) / 2.0)
            alpha = 1.0
            for unused in 1:20
                candidate = q + alpha * step
                fc = _bubble_residual(candidate, T, x, p)
                if fc !== nothing &&
                   sum(abs2, fc) < merit * (1.0 - 1.0e-4 * alpha)
                    q, f = candidate, fc
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(message)
    return (P_Pa = NaN, y_vapor = fill(NaN, 2),
            rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
            converged = false, message = message)
end

function _checked_bubble(solution, T, x, p)
    q = solution.q
    rl, rv = exp(q[1]), exp(q[2])
    y1 = _logistic(q[3])
    y = [y1, 1.0 - y1]
    rl > rv * (1.0 + 1.0e-4) || return nothing
    liquid, mul = _chemical(T, rl, x, p)
    vapor, muv = _chemical(T, rv, y, p)
    pl = R * T * rl * liquid.Z
    pv = R * T * rv * vapor.Z
    (isfinite(pl) && isfinite(pv) && pl > 0.0 && pv > 0.0) ||
        return nothing
    P = (pl + pv) / 2.0
    abs(pl - pv) <= max(1.0e-4, 2.0e-7 * P) || return nothing
    _pressure_slope(T, rl, x, p) > 0.0 || return nothing
    _pressure_slope(T, rv, y, p) > 0.0 || return nothing
    liquid.eta > vapor.eta || return nothing
    lnl = mul .- log(liquid.Z)
    lnv = muv .- log(vapor.Z)
    fugacity_error = maximum(abs.(log.(x) + lnl - log.(y) - lnv))
    fugacity_error <= 2.0e-7 || return nothing
    return (P_Pa = P, y_vapor = y,
            rho_liquid_mol_m3 = rl, rho_vapor_mol_m3 = rv,
            converged = true, message = "converged",
            lnphi_liquid = lnl, lnphi_vapor = lnv,
            iterations = solution.iterations,
            fugacity_log_error = fugacity_error,
            pressure_error_Pa = abs(pl - pv))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence for the specified liquid
composition. Equality of pressure and both component fugacities is enforced.
Pure endpoints are supported. Failure and unresolved near-critical states
return converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if any(v -> v == 0.0, x)
        carrier = x[1] > 0.0 ? 1 : 2
        sat = _pure_saturation(T, _single_parameter(p, carrier))
        sat === nothing &&
            return _failed_bubble("no resolved pure-component coexistence")
        return (P_Pa = sat.P, y_vapor = copy(x),
                rho_liquid_mol_m3 = sat.rhol,
                rho_vapor_mol_m3 = sat.rhov,
                converged = true, message = "pure endpoint coexistence")
    end

    # Pure saturation supplies a physical initial pressure whenever available.
    # A density-based pressure scale is only an initial guess when a pure
    # component is supercritical; it never substitutes for the mixture EOS.
    ps = zeros(2)
    for i in 1:2
        pure = _single_parameter(p, i)
        sat = _pure_saturation(T, pure)
        if sat === nothing
            scale = _density_scale(T, [1.0], pure)
            ps[i] = R * T * 0.1 / scale
        else
            ps[i] = sat.P
        end
    end
    P0 = sum(x .* ps)
    (isfinite(P0) && P0 > 0.0) ||
        return _failed_bubble("could not construct finite initial guesses")
    y0 = clamp(x[1] * ps[1] / P0, 1.0e-12, 1.0 - 1.0e-12)
    cx = _density_scale(T, x, p)
    ybase = [y0, 1.0 - y0]
    cy = _density_scale(T, ybase, p)
    rootsl = _density_roots(T, P0, x, p)
    rootsv = _density_roots(T, P0, ybase, p)
    rl0 = isempty(rootsl) ? 0.45 / cx : last(rootsl)
    rv0 = isempty(rootsv) ? min(P0 / (R * T), 0.08 / cy) : first(rootsv)

    seeds = Vector{Vector{Float64}}()
    if rl0 > rv0 * (1.0 + 1.0e-4)
        push!(seeds, [log(rl0), log(rv0), _logit(y0)])
    end
    ys = _unique_sorted([y0,
                         clamp(_logistic(_logit(y0) + 3.0),
                               1.0e-12, 1.0 - 1.0e-12),
                         clamp(_logistic(_logit(y0) - 3.0),
                               1.0e-12, 1.0 - 1.0e-12),
                         0.5])
    for yl in ys, el in (0.45, 0.30, 0.55), factor in (1.0, 0.25)
        yy = [yl, 1.0 - yl]
        cv = _density_scale(T, yy, p)
        rl = el / cx
        rv = min(P0 * factor / (R * T), 0.12 / cv, 0.8 * rl)
        if isfinite(rv) && rv > 0.0
            push!(seeds, [log(rl), log(rv), _logit(yl)])
        end
    end
    for ev in (0.002, 0.03, 0.10)
        rl = 0.4 / cx
        rv = min(ev / cy, 0.8 * rl)
        push!(seeds, [log(rl), log(rv), _logit(y0)])
    end

    for seed in seeds
        solution = _bubble_newton(seed, T, x, p)
        solution === nothing && continue
        result = _checked_bubble(solution, T, x, p)
        result === nothing || return result
    end
    return _failed_bubble(
        "no distinct mechanically stable vapor-liquid solution converged")
end

end