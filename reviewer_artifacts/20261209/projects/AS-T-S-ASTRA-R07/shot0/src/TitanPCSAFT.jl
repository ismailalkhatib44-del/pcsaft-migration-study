module TitanPCSAFT

using LinearAlgebra: SingularException

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError

const R = 8.31446261815324
const NA = 6.02214076e23
const NA_A3 = NA * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)
const COMPLEX_STEP = 1e-20

# Gross and Sadowski (2001), Table 1; polynomial powers run from 0 to 6.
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

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temp = _positive(T, "T_K")
    for (v, label) in ((x, "x"), (m, "m"), (sigma, "sigma_A"),
                       (epsilon, "epsilon_K"))
        v isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    end
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(length(v) == n for v in (m, sigma, epsilon)) ||
        throw(ArgumentError("all component vectors must have the same length"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))

    xx = Float64.(x)
    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(epsilon)
    kk = Matrix{Float64}(kij)
    all(v -> isfinite(v) && v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0 && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    xx ./= sx
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(t -> isfinite(t) && t > 0, v) ||
            throw(ArgumentError("$label entries must be finite and positive"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return temp, xx, mm, ss, ee, kk
end

function _masses(mass, n)
    mass isa AbstractVector && length(mass) == n ||
        throw(ArgumentError("molar_mass_g_mol must match the component count"))
    mw = Float64.(mass)
    all(v -> isfinite(v) && v > 0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mw
end

# Internal composition arguments are deliberately not normalized. Their
# independent derivatives are those required in Appendix A, equation A.33.
function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T)) for i in 1:n]
    mb = sum(x[i] * m[i] for i in 1:n)
    c = ntuple(q -> (pi / 6) *
               sum(x[i] * m[i] * d[i]^(q - 1) for i in 1:n), 4)
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    s1 = zero(T + mb)
    s2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        prefactor = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += prefactor * eij
        s2 += prefactor * eij^2
    end
    return (; T, x, m, sigma, epsilon, kij, d, mb, c, aa, bb, s1, s2)
end

# a is the dimensionless residual Helmholtz energy Ares/(nRT).
# Number density used in the dispersion expressions has units angstrom^-3.
function _kernel(c, eta)
    c0, c1, c2, c3 = c.c
    q = 1 - eta
    number_density = eta / c3
    rho = number_density / NA_A3
    zeta2 = number_density * c2
    ratio1 = c1 * c2 / (c0 * c3)
    ratio2 = c2^3 / (c0 * c3^2)

    # Algebraic rearrangement of A.6 removes all density/density ratios.
    # This is regular at zero density and uses log1p for the dilute limit.
    ahs = 3 * ratio1 * eta / q + ratio2 * eta / q^2 +
          (ratio2 - 1) * log1p(-eta)
    zhs = eta / q + 3 * ratio1 * eta / q^2 +
          ratio2 * eta^2 * (3 - eta) / q^3
    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2
        gm1 = eta / q + 3 * h * zeta2 / q^2 +
              2 * h^2 * zeta2^2 / q^3
        g = 1 + gm1
        rho_dg = eta / q^2 +
                 h * (3 * zeta2 / q^2 + 6 * zeta2 * eta / q^3) +
                 h^2 * (4 * zeta2^2 / q^3 + 6 * zeta2^2 * eta / q^4)
        weight = c.x[i] * (c.m[i] - 1)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rho_dg / g
    end

    cfirst = inv(1 + c.mb * (8 * eta - 2 * eta^2) / q^4 +
                 (1 - c.mb) *
                 (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
                 (q^2 * (2 - eta)^2))
    csecond = -cfirst^2 *
              (c.mb * (-4 * eta^2 + 20 * eta + 8) / q^5 +
               (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
               (q^3 * (2 - eta)^3))

    i1 = zero(eta + c.mb)
    i2 = zero(eta + c.mb)
    di1 = zero(eta + c.mb)
    di2 = zero(eta + c.mb)
    for j in 7:-1:1
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
        # Derivatives of eta*I, not derivatives of I alone.
        di1 = di1 * eta + j * c.aa[j]
        di2 = di2 * eta + j * c.bb[j]
    end
    adisp = -2 * pi * number_density * i1 * c.s1 -
            pi * number_density * c.mb * cfirst * i2 * c.s2
    zdisp = -2 * pi * number_density * di1 * c.s1 -
            pi * number_density * c.mb *
            (cfirst * di2 + csecond * eta * i2) * c.s2
    a = ahc + adisp
    Z = 1 + zhc + zdisp
    P = rho * R * c.T * Z
    return (; a, Z, P, rho, eta)
end

_at_rho(c, rho) = _kernel(c, rho * NA_A3 * c.c[4])
_slope(c, eta) = imag(_kernel(c, complex(eta, COMPLEX_STEP)).P) / COMPLEX_STEP

function _bisect(f, left, right; ftol=0.0)
    lo, hi = Float64(left), Float64(right)
    flo, fhi = f(lo), f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(ConvergenceError("nonfinite value in a root bracket"))
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("root is not bracketed"))
    best = abs(flo) < abs(fhi) ? lo : hi
    bestf = min(abs(flo), abs(fhi))
    for iteration in 1:240
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && return best
        fm = f(mid)
        isfinite(fm) || throw(ConvergenceError("nonfinite value during bisection"))
        if abs(fm) < bestf
            best, bestf = mid, abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
    end
    return best
end

# Locate extrema before solving pressure. Inserting the extrema prevents a
# pressure grid from skipping two closely spaced roots near a spinodal.
function _bounds(c)
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(collect(range(log(1e-9), log(0.08); length=100))),
        collect(range(0.0001, ETA_MAX; length=901)))))
    result = Float64[0.0]
    previous = grid[1]
    dp = _slope(c, previous)
    isfinite(dp) || throw(ConvergenceError("nonfinite dilute pressure derivative"))
    for eta in grid[2:end]
        dn = _slope(c, eta)
        isfinite(dn) || throw(ConvergenceError("nonfinite pressure derivative"))
        if dn == 0
            push!(result, eta)
        elseif dp != 0 && signbit(dn) != signbit(dp)
            stationary = _bisect(t -> _slope(c, t), previous, eta)
            if stationary - result[end] > 1e-12
                push!(result, stationary)
            end
        end
        previous, dp = eta, dn
    end
    push!(result, ETA_MAX)
    return sort!(unique!(result))
end

function _density_roots(c, P, bounds=_bounds(c))
    roots = Float64[]
    f(t) = _kernel(c, t).P - P
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        fl, fh = f(lo), f(hi)
        isfinite(fl) && isfinite(fh) || continue
        eta = if abs(fl) <= 1e-11 * P
            lo
        elseif abs(fh) <= 1e-11 * P
            hi
        elseif signbit(fl) != signbit(fh)
            _bisect(f, lo, hi; ftol=1e-11 * P)
        else
            continue
        end
        if eta > 0 && _slope(c, eta) > 0 &&
           abs(f(eta)) <= 2e-8 * P + 1e-5
            if all(abs(eta - old) > 1e-9 * max(eta, old, 1e-12) for old in roots)
                push!(roots, eta)
            end
        end
    end
    return sort!(roots)
end

# Exact first derivatives to floating-point precision, using analytic complex
# continuation. Density is held fixed when composition is perturbed.
function _chemical(c, rho)
    state = _at_rho(c, rho)
    if length(c.x) == 1
        mu = [state.a + state.Z - 1]
    else
        gradient = zeros(length(c.x))
        for j in eachindex(c.x)
            xx = ComplexF64.(c.x)
            xx[j] += im * COMPLEX_STEP
            perturbed = _context(c.T, xx, c.m, c.sigma, c.epsilon, c.kij)
            gradient[j] = imag(_at_rho(perturbed, rho).a) / COMPLEX_STEP
        end
        average = sum(c.x .* gradient)
        mu = [state.a + state.Z - 1 + v - average for v in gradient]
    end
    return (; state..., mu)
end

function _properties(c, eta, masses)
    rho = eta / (NA_A3 * c.c[4])
    s = _chemical(c, rho)
    s.Z > 0 || throw(ConvergenceError("fugacity requires positive pressure and Z"))
    ct = _context(complex(c.T, COMPLEX_STEP), c.x, c.m,
                  c.sigma, c.epsilon, c.kij)
    aT = imag(_at_rho(ct, rho).a) / COMPLEX_STEP
    lnphi = s.mu .- log(s.Z)
    A = R * c.T * s.a
    H = R * c.T * (-c.T * aT + s.Z - 1)
    # The supplied public table uses residual entropy at equal T and density.
    S = R * (-s.a - c.T * aT)
    S_PT = S + R * log(s.Z)
    all(isfinite, (rho, s.P, s.Z, A, H, S, S_PT)) &&
        all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic properties"))
    return (; T_K=c.T, P_Pa=s.P, rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(c.x .* masses) / 1000,
            Z=s.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_PT_J_mol_K=S_PT,
            Gres_J_mol=R * c.T * (s.a + s.Z - 1 - log(s.Z)),
            lnphi, mu_res_over_RT=s.mu, eta, converged=true)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous equation of state at fixed molar density.
Density may be zero, where the ideal-gas limiting values are returned.
Negative computed pressure is retained for an imposed unstable/tensile state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _context(T, xx, mm, ss, ee, kk)
    eta = rho * NA_A3 * c.c[4]
    0 <= eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the supported packing-fraction range"))
    s = _kernel(c, eta)
    all(isfinite, (s.P, s.Z, s.a)) ||
        throw(ConvergenceError("nonfinite fixed-density equation of state"))
    return (; P_Pa=s.P, Z=s.Z, Ares_J_mol=R * T * s.a,
            eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density ("vapor"), highest-density ("liquid"), or minimum
Gibbs-energy ("stable") mechanically stable homogeneous density root.
Sres_J_mol_K uses the equal-temperature, equal-density ideal-gas reference
used by the supplied public table. Sres_PT_J_mol_K uses equal T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    requested = lowercase(phase)
    requested in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, mm, ss, ee, kk)
    roots = _density_roots(c, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root was resolved"))
    eta = if requested == "vapor"
        first(roots)
    elseif requested == "liquid"
        last(roots)
    else
        gibbs = map(roots) do r
            s = _kernel(c, r)
            s.a + s.Z - 1 - log(s.Z)
        end
        roots[argmin(gibbs)]
    end
    answer = _properties(c, eta, masses)
    return (; answer..., selected_phase=requested,
            density_root_count=length(roots),
            pressure_relative_residual=(answer.P_Pa - P) / P)
end

# Used for the exact pure-component limits of the binary bubble interface.
function _saturation(c)
    bounds = _bounds(c)
    length(bounds) >= 4 ||
        throw(ConvergenceError("no resolved subcritical vapor/liquid branches"))
    upper = _kernel(c, bounds[2]).P * (1 - 1e-9)
    lower = max(upper * 1e-14, _kernel(c, bounds[end - 1]).P * (1 + 1e-9))
    upper > lower > 0 ||
        throw(ConvergenceError("no positive-pressure coexistence interval"))
    function difference(logp)
        p = exp(logp)
        roots = _density_roots(c, p, bounds)
        length(roots) >= 2 ||
            throw(ConvergenceError("distinct saturation branches were not resolved"))
        v = _kernel(c, first(roots))
        l = _kernel(c, last(roots))
        return (l.a + l.Z - 1 - log(l.Z)) -
               (v.a + v.Z - 1 - log(v.Z))
    end
    trial = collect(range(log(lower), log(upper); length=100))
    oldt = trial[1]
    oldf = difference(oldt)
    for t in trial[2:end]
        newf = difference(t)
        if newf == 0 || signbit(oldf) != signbit(newf)
            lp = newf == 0 ? t : _bisect(difference, oldt, t; ftol=2e-11)
            p = exp(lp)
            roots = _density_roots(c, p, bounds)
            return p, _kernel(c, last(roots)).rho, _kernel(c, first(roots)).rho
        end
        oldt, oldf = t, newf
    end
    throw(ConvergenceError("saturation fugacity equality could not be bracketed"))
end

function _binary_composition(logit)
    if logit >= 0
        t = exp(-logit)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(logit)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

# Unknowns are log(rho_L), log(rho_V), and log(y1/y2).
# Chemical-potential equality uses log(x*rho)+mu_res/(RT), avoiding log(Z)
# and thus permitting negative-pressure intermediate Newton iterates.
function _bubble_evaluation(u, liquid)
    all(isfinite, u) || return nothing
    abs(u[1]) < 700 && abs(u[2]) < 700 && abs(u[3]) < 700 || return nothing
    rl, rv = exp(u[1]), exp(u[2])
    rl > rv * (1 + 1e-7) || return nothing
    y = _binary_composition(u[3])
    all(v -> v > 0, y) || return nothing
    vapor = _context(liquid.T, y, liquid.m, liquid.sigma,
                     liquid.epsilon, liquid.kij)
    el = rl * NA_A3 * liquid.c[4]
    ev = rv * NA_A3 * vapor.c[4]
    0 < el < ETA_MAX && 0 < ev < ETA_MAX || return nothing
    l = _chemical(liquid, rl)
    v = _chemical(vapor, rv)
    scale = R * liquid.T * sqrt(rl) * sqrt(rv)
    f = [(l.P - v.P) / scale,
         log(liquid.x[1]) - log(y[1]) + u[1] - u[2] + l.mu[1] - v.mu[1],
         log(liquid.x[2]) - log(y[2]) + u[1] - u[2] + l.mu[2] - v.mu[2]]
    all(isfinite, f) || return nothing
    return (; f, l, v, y, vapor)
end

function _finish_bubble(b, liquid)
    p = (b.l.P + b.v.P) / 2
    isfinite(p) && p > 0 || return nothing
    abs(b.l.P - b.v.P) <= 2e-7 * p || return nothing
    maximum(abs, b.f[2:3]) <= 2e-8 || return nothing
    # Exclude the algebraically trivial, identical-phase solution.
    b.l.rho > 1.0001 * b.v.rho || return nothing
    _slope(liquid, b.l.eta) > 0 && _slope(b.vapor, b.v.eta) > 0 || return nothing
    lr = _density_roots(liquid, p)
    vr = _density_roots(b.vapor, p)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    isapprox(last(lr), b.l.eta; rtol=2e-5, atol=1e-12) || return nothing
    isapprox(first(vr), b.v.eta; rtol=2e-5, atol=1e-12) || return nothing
    return (; P_Pa=p, y_vapor=b.y ./ sum(b.y),
            rho_liquid_mol_m3=b.l.rho, rho_vapor_mol_m3=b.v.rho,
            pressure_relative_residual=(b.l.P - b.v.P) / p,
            log_fugacity_residual=copy(b.f[2:3]), converged=true)
end

function _newton_bubble(liquid, rho_l, rho_v, y)
    rho_l > rho_v * (1 + 1e-7) || return nothing
    u = [log(rho_l), log(rho_v), log(y[1]) - log(y[2])]
    for iteration in 1:90
        b = _bubble_evaluation(u, liquid)
        b === nothing && return nothing
        merit = maximum(abs, b.f)
        if merit < 2e-10
            return _finish_bubble(b, liquid)
        end
        jac = zeros(3, 3)
        h = 2e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            bp = _bubble_evaluation(up, liquid)
            bm = _bubble_evaluation(um, liquid)
            if bp !== nothing && bm !== nothing
                jac[:, j] = (bp.f .- bm.f) ./ (2 * h)
            elseif bp !== nothing
                jac[:, j] = (bp.f .- b.f) ./ h
            elseif bm !== nothing
                jac[:, j] = (b.f .- bm.f) ./ h
            else
                return nothing
            end
        end
        step = try
            jac \ (-b.f)
        catch e
            e isa SingularException || rethrow()
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs, step)
        largest > 2 && (step .*= 2 / largest)
        accepted = false
        damping = 1.0
        for search in 1:24
            unew = u .+ damping .* step
            bn = _bubble_evaluation(unew, liquid)
            if bn !== nothing &&
               maximum(abs, bn.f) < merit * (1 - 1e-4 * damping)
                u = unew
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal vapor/liquid bubble point. Both phases must have
positive isothermal compressibility and distinct densities. Failed solves
throw ConvergenceError; no unconverged estimates are returned as solutions.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    masses = _masses(molar_mass_g_mol, 2)
    if any(iszero, xx)
        i = xx[1] > 0 ? 1 : 2
        pure = _context(T, [1.0], [mm[i]], [ss[i]], [ee[i]], zeros(1, 1))
        p, rl, rv = _saturation(pure)
        return (; P_Pa=p, y_vapor=copy(xx), rho_liquid_mol_m3=rl,
                rho_vapor_mol_m3=rv,
                rho_liquid_mass_kg_m3=rl * masses[i] / 1000,
                rho_vapor_mass_kg_m3=rv * masses[i] / 1000,
                converged=true)
    end

    liquid = _context(T, xx, mm, ss, ee, kk)
    bounds = _bounds(liquid)
    scale = R * T / (NA_A3 * liquid.c[4])
    # Seeds depend only on the supplied EOS parameters. The liquid fugacity
    # provides an ideal-vapor starting estimate of both pressure and y.
    for exponent in range(-8.0, 0.0; length=21)
        seed_pressure = scale * 10.0^exponent
        lr = _density_roots(liquid, seed_pressure, bounds)
        isempty(lr) && continue
        last(lr) > 0.06 || continue
        rl = _kernel(liquid, last(lr)).rho
        chem = _chemical(liquid, rl)
        logweights = log.(xx) .+ log(rl) .+ chem.mu
        all(isfinite, logweights) || continue
        top = maximum(logweights)
        logtotal = top + log(sum(exp.(logweights .- top)))
        -690 < logtotal < 690 || continue
        estimated_rv = exp(logtotal)
        estimated_pressure = R * T * estimated_rv
        isfinite(estimated_pressure) && estimated_pressure > 0 || continue
        y = exp.(max.(logweights .- logtotal, -32.0))
        y ./= sum(y)
        vapor = _context(T, y, mm, ss, ee, kk)
        vbounds = _bounds(vapor)
        for pstart in (estimated_pressure, seed_pressure)
            liquid_roots = _density_roots(liquid, pstart, bounds)
            rls = rl
            if !isempty(liquid_roots) && last(liquid_roots) > 0.06
                rls = _kernel(liquid, last(liquid_roots)).rho
            end
            vapor_roots = _density_roots(vapor, pstart, vbounds)
            rvs = if isempty(vapor_roots)
                min(estimated_rv, 0.1 * rls)
            else
                _kernel(vapor, first(vapor_roots)).rho
            end
            if rvs >= 0.9 * rls
                rvs = min(estimated_rv, 0.1 * rls)
            end
            rvs > 0 || continue
            answer = _newton_bubble(liquid, rls, rvs, y)
            if answer !== nothing
                return (; answer...,
                        rho_liquid_mass_kg_m3=answer.rho_liquid_mol_m3 *
                                                sum(xx .* masses) / 1000,
                        rho_vapor_mass_kg_m3=answer.rho_vapor_mol_m3 *
                                               sum(answer.y_vapor .* masses) / 1000)
            end
        end
    end
    throw(ConvergenceError(
        "no distinct binary bubble point converged; the state may be outside " *
        "the vapor/liquid envelope or too close to criticality"))
end

end