module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_PER_MOLAR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)
const CS_STEP = 1.0e-20

# Gross's full-precision coefficients. The multipliers in B are part
# of the coefficients, not extra factors in the dispersion polynomial.
const A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    sigma3::Matrix{Float64}
    energy::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _positive(v, name)
    a = _vector(v, name)
    all(t -> t > 0.0, a) ||
        throw(ArgumentError("$name must contain strictly positive values"))
    return a
end

function _parameters(m, sigma, epsilon, kij, mass=nothing)
    mm = _positive(m, "m")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    ss = _positive(sigma, "sigma_A")
    ee = _positive(epsilon, "epsilon_K")
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter lengths differ"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    mw = mass === nothing ? zeros(n) : _positive(mass, "molar_mass_g_mol")
    length(mw) == n || throw(DimensionMismatch("molar mass length differs"))
    s3 = [(0.5 * (ss[i] + ss[j]))^3 for i in 1:n, j in 1:n]
    en = [sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - kk[i, j])
          for i in 1:n, j in 1:n]
    all(isfinite, s3) && all(isfinite, en) ||
        throw(ArgumentError("parameters exceed the supported Float64 range"))
    return Parameters(mm, ss, ee, mw, s3, en)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(DimensionMismatch("composition length differs"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return xx ./ sx
end

function _positive_scalar(v, name)
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return z
end

# This internal function deliberately does not normalize x:
# unconstrained composition derivatives are needed in equation A.33.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * p.m[i] for i in 1:n)
    q = ntuple(k -> (pi / 6.0) *
               sum(x[i] * p.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    w1 = 1.0 - 1.0 / mb
    w2 = w1 * (1.0 - 2.0 / mb)
    ac = [v[1] + w1 * v[2] + w2 * v[3] for v in A]
    bc = [v[1] + w1 * v[2] + w2 * v[3] for v in B]
    order1 = zero(T + x[1])
    order2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        w = x[i] * x[j] * p.m[i] * p.m[j] * p.sigma3[i, j]
        u = p.energy[i, j] / T
        order1 += w * u
        order2 += w * u * u
    end
    scale = R * T / (NUMBER_PER_MOLAR * q[4])
    return (T=T, x=x, p=p, d=d, mb=mb, q=q, ac=ac, bc=bc,
            order1=order1, order2=order2, scale=scale)
end

function _poly(c, eta)
    v = c[end]
    dv = zero(v + eta)
    for i in (length(c) - 1):-1:1
        dv = dv * eta + v
        v = v * eta + c[i]
    end
    return v, dv
end

function _c1c2(c, eta)
    s = 1.0 - eta
    h1 = (8.0 * eta - 2.0 * eta^2) / s^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (s * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + c.mb * h1 + (1.0 - c.mb) * h2)
    dh1 = (8.0 + 20.0 * eta - 4.0 * eta^2) / s^5
    dh2 = (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
          (s * (2.0 - eta))^3
    C2 = -C1^2 * (c.mb * dh1 + (1.0 - c.mb) * dh2)
    return C1, C2
end

# Reduced residual Helmholtz energy, Ares/(n R T).
# Moment ratios remove the apparent 0/0 singularity at zero density.
function _ares(c, eta)
    q0, q1, q2, q3 = c.q
    s = 1.0 - eta
    rho = eta / q3
    r = q2^3 / (q0 * q3^2)
    h = 3.0 * q1 * q2 / (q0 * q3)
    ahs = h * eta / s + r * eta / s^2 + (r - 1.0) * log1p(-eta)
    ahc = c.mb * ahs
    z2 = rho * q2
    for i in eachindex(c.x)
        D = c.d[i] / 2.0
        gm1 = eta / s + 3.0 * D * z2 / s^2 + 2.0 * (D * z2)^2 / s^3
        ahc += c.x[i] * (1.0 - c.p.m[i]) * log1p(gm1)
    end
    I1, _ = _poly(c.ac, eta)
    I2, _ = _poly(c.bc, eta)
    C1, _ = _c1c2(c, eta)
    adisp = -2.0 * pi * rho * I1 * c.order1 -
            pi * rho * c.mb * C1 * I2 * c.order2
    return ahc + adisp
end

# Analytic density derivative of the same Helmholtz expression.
function _Z(c, eta)
    q0, q1, q2, q3 = c.q
    s = 1.0 - eta
    rho = eta / q3
    z2 = rho * q2
    r = q2^3 / (q0 * q3^2)
    h = 3.0 * q1 * q2 / (q0 * q3)
    zhs = eta / s + h * eta / s^2 + r * eta^2 * (3.0 - eta) / s^3
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        D = c.d[i] / 2.0
        g = 1.0 / s + 3.0 * D * z2 / s^2 + 2.0 * (D * z2)^2 / s^3
        rhog = eta / s^2 + 3.0 * D * z2 * (1.0 + eta) / s^3 +
               2.0 * (D * z2)^2 * (2.0 + eta) / s^4
        zhc += c.x[i] * (1.0 - c.p.m[i]) * rhog / g
    end
    I1, dI1 = _poly(c.ac, eta)
    I2, dI2 = _poly(c.bc, eta)
    C1, C2 = _c1c2(c, eta)
    zd = -2.0 * pi * rho * c.order1 * (I1 + eta * dI1) -
         pi * rho * c.mb * c.order2 *
         (C1 * (I2 + eta * dI2) + C2 * eta * I2)
    return 1.0 + zhc + zd
end

_pressure(c, eta) = c.scale * eta * _Z(c, eta)
_slope(c, eta) = imag(_pressure(c, complex(eta, CS_STEP))) / CS_STEP

# Complex-step derivatives operate only on analytic expressions.
# No subtraction of close Helmholtz energies is required.
function _chemical(c, rho)
    eta = rho * c.q[4]
    a = _ares(c, eta)
    z = _Z(c, eta)
    n = length(c.x)
    if n == 1
        return (a=a, Z=z, mu=[a + z - 1.0])
    end
    ax = zeros(n)
    for k in 1:n
        xp = complex.(c.x)
        xp[k] += complex(0.0, CS_STEP)
        cp = _context(c.T, xp, c.p)
        ax[k] = imag(_ares(cp, rho * cp.q[4])) / CS_STEP
    end
    avg = sum(c.x .* ax)
    mu = [a + z - 1.0 + ax[k] - avg for k in 1:n]
    return (a=a, Z=z, mu=mu)
end

function _temperature_derivative(c, rho)
    step = CS_STEP * max(1.0, c.T)
    ct = _context(complex(c.T, step), c.x, c.p)
    return imag(_ares(ct, rho * ct.q[4])) / step
end

function _bracket_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) || return NaN
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) || return NaN
    for _ in 1:100
        mid = (a + b) / 2.0
        fm = f(mid)
        isfinite(fm) || return NaN
        if fm == 0.0 || b - a <= 2.0e-14 * max(abs(mid), 1.0e-8)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return (a + b) / 2.0
end

function _push_distinct!(v, x)
    if isfinite(x) && (isempty(v) || abs(x - v[end]) > 1.0e-11)
        push!(v, x)
    end
    return v
end

# Locate mechanically stable monotone intervals by finding spinodals.
# The logarithmic part also resolves very dilute extrema.
function _intervals(c)
    grid = vcat([0.0],
                exp.(range(log(1.0e-12), log(0.02), length=120)),
                collect(range(0.02, ETA_MAX, length=1001)))
    grid = sort!(unique(grid))
    spins = Float64[]
    a = grid[1]
    da = _slope(c, a)
    for b in grid[2:end]
        db = _slope(c, b)
        if isfinite(da) && isfinite(db)
            if da == 0.0 && a > 0.0
                _push_distinct!(spins, a)
            elseif db == 0.0
                _push_distinct!(spins, b)
            elseif signbit(da) != signbit(db)
                root = _bracket_zero(e -> _slope(c, e), a, b)
                _push_distinct!(spins, root)
            end
        end
        a = b
        da = db
    end
    bounds = vcat([0.0], spins, [ETA_MAX])
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        d = _slope(c, (lo + hi) / 2.0)
        if hi > lo && isfinite(d) && d > 0.0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

function _eta_on_interval(c, P, interval)
    lo, hi = interval
    pl, ph = _pressure(c, lo), _pressure(c, hi)
    isfinite(pl) && isfinite(ph) && pl <= P <= ph || return NaN
    P == pl && return lo
    P == ph && return hi
    # The dilute branch has an accurate ideal-gas starting estimate.
    eta = lo == 0.0 ? clamp(P / c.scale, nextfloat(lo), prevfloat(hi)) :
                     (lo + hi) / 2.0
    tolP = max(2.0e-12 * P, lo > 0.0 ? 1.0e-7 : 1.0e-250)
    for _ in 1:110
        value = _pressure(c, eta) - P
        isfinite(value) || return NaN
        abs(value) <= tolP && return eta
        if value > 0.0
            hi = eta
        else
            lo = eta
        end
        if hi - lo <= 4.0e-15 * max(abs(eta), 1.0e-15)
            return (hi + lo) / 2.0
        end
        slope = _slope(c, eta)
        candidate = eta - value / slope
        if !isfinite(candidate) || !(lo < candidate < hi) || slope <= 0.0
            candidate = (lo + hi) / 2.0
        end
        eta = candidate
    end
    return (lo + hi) / 2.0
end

function _density_roots(c, P, intervals=_intervals(c))
    roots = Float64[]
    for interval in intervals
        eta = _eta_on_interval(c, P, interval)
        if isfinite(eta) && eta > 0.0 && _slope(c, eta) > 0.0
            err = abs(_pressure(c, eta) - P)
            if err <= max(1.0e-5, 2.0e-8 * P)
                _push_distinct!(roots, eta)
            end
        end
    end
    return roots
end

function _gibbs(c, eta, P)
    z = P / (c.scale * eta)
    return _ares(c, eta) + z - 1.0 - log(z)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN,
            Gres_J_mol=NaN, lnphi=fill(NaN, n), eta=NaN,
            P_calculated_Pa=NaN, converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified molar density.
Zero density is allowed and returns the exact ideal-gas limit.
A finite negative pressure is an EOS result, not a density-solver failure.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _context(T, xx, p)
    eta = rho * NUMBER_PER_MOLAR * c.q[4]
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    z = _Z(c, eta)
    a = _ares(c, eta)
    pressure = rho * R * T * z
    ok = isfinite(z) && isfinite(a) && isfinite(pressure)
    return (P_Pa=pressure, Z=z, Ares_J_mol=R * T * a,
            eta=eta, converged=ok,
            message=ok ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous EOS. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the least/most dense mechanically stable root.
Stable selects the minimum molar Gibbs energy among roots at the given x.
Sres_J_mol_K uses the ideal-gas reference at the same T and density,
matching the supplied public entropy convention.
Sres_TP_J_mol_K uses the ideal-gas reference at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "temperature")
    P = _positive_scalar(P_Pa, "pressure")
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _parameters(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    xx = _composition(x, length(p.m))
    c = _context(T, xx, p)
    roots = _density_roots(c, P)
    isempty(roots) &&
        return _failed_state(length(xx), "no mechanically stable density root found")
    idx = ph == "vapor" ? 1 : ph == "liquid" ? length(roots) :
          argmin([_gibbs(c, e, P) for e in roots])
    eta = roots[idx]
    rho_number = eta / c.q[4]
    rho_molar = rho_number / NUMBER_PER_MOLAR
    chem = _chemical(c, rho_number)
    # Use the specified pressure in Z after the density residual was checked.
    # This is also well-conditioned for dense states with very small pressure.
    z = P / (rho_molar * R * T)
    at = _temperature_derivative(c, rho_number)
    lnphi = chem.mu .+ (z - chem.Z) .- log(z)
    ar = R * T * chem.a
    hr = R * T * (z - 1.0 - T * at)
    # Equation A.47 distinguishes the two entropy reference states.
    # The public entropy column uses Sres(T,rho) = -d(Ares)/dT at fixed rho.
    sr = R * (-T * at - chem.a)
    sr_tp = sr + R * log(z)
    gr = R * T * (chem.a + z - 1.0 - log(z))
    ok = all(isfinite, (rho_molar, z, ar, hr, sr, sr_tp, gr)) &&
         all(isfinite, lnphi)
    ok || return _failed_state(length(xx), "nonfinite thermodynamic property")
    return (rho_mol_m3=rho_molar,
            rho_kg_m3=rho_molar * sum(xx .* p.mass) / 1000.0,
            Z=z, Ares_J_mol=ar, Hres_J_mol=hr, Sres_J_mol_K=sr,
            Sres_TP_J_mol_K=sr_tp,
            Gres_J_mol=gr, lnphi=lnphi, eta=eta,
            P_calculated_Pa=_pressure(c, eta), converged=true,
            message="converged")
end

function _single(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], [p.mass[i]],
                      reshape([p.sigma3[i, i]], 1, 1),
                      reshape([p.energy[i, i]], 1, 1))
end

# Pure saturation is used for endpoint bubble calculations and initial guesses.
function _pure_saturation(T, p)
    c = _context(T, [1.0], p)
    intervals = _intervals(c)
    length(intervals) >= 2 || return nothing
    vap = first(intervals)
    liq = last(intervals)
    upper = _pressure(c, vap[2])
    lower = max(0.0, _pressure(c, liq[1]))
    isfinite(upper) && isfinite(lower) && upper > lower && upper > 0.0 ||
        return nothing
    high = upper - 1.0e-9 * (upper - lower)
    low = lower > 0.0 ? lower + 1.0e-9 * (upper - lower) : high * 1.0e-10

    function difference(P)
        ev = _eta_on_interval(c, P, vap)
        el = _eta_on_interval(c, P, liq)
        isfinite(ev) && isfinite(el) && 0.0 < ev < el ||
            return NaN
        # Equality of chemical potential avoids taking log of a tiny
        # calculated liquid Z when pressure cancellation reaches roundoff.
        return log(el) - log(ev) + _ares(c, el) + _Z(c, el) -
               _ares(c, ev) - _Z(c, ev)
    end

    fl, fh = difference(low), difference(high)
    if lower == 0.0
        for _ in 1:35
            isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh) && break
            low *= 1.0e-4
            low > 1.0e-280 || break
            fl = difference(low)
        end
    end
    isfinite(fl) && isfinite(fh) && signbit(fl) != signbit(fh) ||
        return nothing
    a, b = log(low), log(high)
    P = sqrt(low) * sqrt(high)
    for _ in 1:110
        mid = (a + b) / 2.0
        P = exp(mid)
        fm = difference(P)
        isfinite(fm) || return nothing
        if abs(fm) < 2.0e-11 || b - a < 2.0e-12
            break
        end
        if signbit(fm) == signbit(fl)
            a = mid
            fl = fm
        else
            b = mid
        end
    end
    ev = _eta_on_interval(c, P, vap)
    el = _eta_on_interval(c, P, liq)
    abs(difference(P)) < 2.0e-8 || return nothing
    _slope(c, ev) > 0.0 && _slope(c, el) > 0.0 || return nothing
    return (P_Pa=P, rho_liquid_mol_m3=el / c.q[4] / NUMBER_PER_MOLAR,
            rho_vapor_mol_m3=ev / c.q[4] / NUMBER_PER_MOLAR)
end

function _binary_fractions(v)
    if v >= 0.0
        e = exp(-v)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(v)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_eval(u, cL)
    all(isfinite, u) || return nothing
    gap = u[1] - u[2]
    gap > 1.0e-7 && abs(u[3]) < 690.0 || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    isfinite(rhoL) && isfinite(rhoV) && rhoV > 0.0 || return nothing
    y = _binary_fractions(u[3])
    cV = _context(cL.T, y, cL.p)
    etaL, etaV = rhoL * cL.q[4], rhoV * cV.q[4]
    0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing
    L = _chemical(cL, rhoL)
    V = _chemical(cV, rhoV)
    ratio = exp(-gap)
    separation = -expm1(-gap)
    # Dividing by density separation deflates the trivial identical-phase
    # solution, without changing any distinct coexistence solution.
    r = [(L.Z - ratio * V.Z) / separation,
         (gap + log(cL.x[1]) - log(y[1]) + L.mu[1] - V.mu[1]) / separation,
         (gap + log(cL.x[2]) - log(y[2]) + L.mu[2] - V.mu[2]) / separation]
    all(isfinite, r) || return nothing
    return (r=r, cV=cV, rhoL=rhoL, rhoV=rhoV, etaL=etaL, etaV=etaV, y=y)
end

function _certify_bubble(e, cL, intervalsL)
    e === nothing && return nothing
    maximum(abs, e.r) < 2.0e-8 || return nothing
    e.rhoL / e.rhoV > 1.0 + 1.0e-5 || return nothing
    pL = _pressure(cL, e.etaL)
    pV = _pressure(e.cV, e.etaV)
    isfinite(pL) && isfinite(pV) && pV > 0.0 || return nothing
    abs(pL - pV) <= max(2.0e-3, 2.0e-7 * pV) || return nothing
    _slope(cL, e.etaL) > 0.0 && _slope(e.cV, e.etaV) > 0.0 ||
        return nothing
    lr = _density_roots(cL, pV, intervalsL)
    vr = _density_roots(e.cV, pV)
    isempty(lr) || isempty(vr) ? (return nothing) : nothing
    abs(log(last(lr) / e.etaL)) < 2.0e-4 || return nothing
    abs(log(first(vr) / e.etaV)) < 2.0e-4 || return nothing
    return (P_Pa=pV, y_vapor=e.y ./ sum(e.y),
            rho_liquid_mol_m3=e.rhoL / NUMBER_PER_MOLAR,
            rho_vapor_mol_m3=e.rhoV / NUMBER_PER_MOLAR,
            converged=true, message="distinct vapor-liquid equilibrium",
            pressure_residual_Pa=pL - pV,
            equilibrium_residual=maximum(abs, e.r))
end

function _bubble_newton(cL, intervalsL, initial)
    u = copy(initial)
    e = _bubble_eval(u, cL)
    e === nothing && return nothing
    for _ in 1:85
        if maximum(abs, e.r) < 2.0e-10
            return _certify_bubble(e, cL, intervalsL)
        end
        J = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            ep, em = _bubble_eval(up, cL), _bubble_eval(um, cL)
            if ep !== nothing && em !== nothing
                J[:, j] = (ep.r .- em.r) ./ (2.0 * h)
            elseif ep !== nothing
                J[:, j] = (ep.r .- e.r) ./ h
            elseif em !== nothing
                J[:, j] = (e.r .- em.r) ./ h
            else
                return nothing
            end
        end
        step = try
            J \ e.r
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs, step)
        if largest > 2.5
            step .*= 2.5 / largest
        end
        objective = sum(abs2, e.r)
        accepted = false
        lambda = 1.0
        for _ in 1:26
            trial = u .- lambda .* step
            et = _bubble_eval(trial, cL)
            if et !== nothing &&
               sum(abs2, et.r) < objective * (1.0 - 1.0e-4 * lambda)
                u = trial
                e = et
                accepted = true
                break
            end
            lambda *= 0.5
        end
        accepted || return _certify_bubble(e, cL, intervalsL)
    end
    return _certify_bubble(e, cL, intervalsL)
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false, message=message)
end

function _initial_bubble(cL, intervalsL, P, y)
    yy = clamp(y[1], 1.0e-12, 1.0 - 1.0e-12)
    y0 = [yy, 1.0 - yy]
    cV = _context(cL.T, y0, cL.p)
    etaL = isempty(intervalsL) ? NaN :
           _eta_on_interval(cL, P, last(intervalsL))
    if !isfinite(etaL) || etaL < 0.06
        etaL = 0.4
    end
    rhoL = etaL / cL.q[4]
    etaV = clamp(P / cV.scale, 1.0e-16, 0.08)
    rhoV = min(etaV / cV.q[4], 0.6 * rhoL)
    return [log(rhoL), log(rhoV), log(y0[1]) - log(y0[2])]
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal bubble point from pressure and component chemical
potential equality. Endpoint compositions use pure-fluid saturation.
Unsuccessful searches return converged=false and NaN result fields.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    if any(t -> t == 0.0, x)
        i = x[1] > 0.0 ? 1 : 2
        sat = _pure_saturation(T, _single(p, i))
        sat === nothing && return _failed_bubble("no pure-fluid saturation found")
        return (P_Pa=sat.P_Pa, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
                converged=true, message="pure-fluid endpoint saturation")
    end

    cL = _context(T, x, p)
    intervalsL = _intervals(cL)
    isempty(intervalsL) &&
        return _failed_bubble("no mechanically stable liquid interval found")

    sats = [_pure_saturation(T, _single(p, i)) for i in 1:2]
    volatility = zeros(2)
    for i in 1:2
        if sats[i] !== nothing
            volatility[i] = sats[i].P_Pa
        else
            # A dimensional, parameter-based estimate used only to start
            # Newton iteration; it never determines a returned property.
            pure = _context(T, [1.0], _single(p, i))
            Tc_guess = p.epsilon[i] * (0.8 + 0.45 * p.m[i])
            volatility[i] = pure.scale * 0.03 *
                            exp(clamp(5.0 * (1.0 - Tc_guess / T), -30.0, 30.0))
        end
    end
    P0 = sum(x .* volatility)
    isfinite(P0) && P0 > 0.0 ||
        return _failed_bubble("could not construct finite initial estimates")
    y0 = x .* volatility ./ P0
    seeds = Tuple{Float64,Vector{Float64}}[(P0, y0), (P0, copy(x))]

    # The low-pressure liquid fugacities provide an EOS-based ideal-vapor
    # estimate, including a useful estimate for a supercritical solute.
    lastint = last(intervalsL)
    lowerP = max(0.0, _pressure(cL, lastint[1]))
    pref = max(1.0, 1.05 * lowerP + 1.0)
    el = _eta_on_interval(cL, pref, lastint)
    if isfinite(el) && el > 0.06
        rhoL = el / cL.q[4]
        chem = _chemical(cL, rhoL)
        lf = [log(x[i]) + log(rhoL * R * T / NUMBER_PER_MOLAR) + chem.mu[i]
              for i in 1:2]
        if all(isfinite, lf)
            top = maximum(lf)
            weights = exp.(lf .- top)
            lsum = top + log(sum(weights))
            if -600.0 < lsum < 650.0
                pushfirst!(seeds, (exp(lsum), weights ./ sum(weights)))
            end
        end
    end
    basic = copy(seeds)
    for factor in (0.3, 2.0, 6.0)
        for (pressure, y) in basic
            push!(seeds, (factor * pressure, copy(y)))
        end
    end

    for (pressure, y) in seeds
        u = _initial_bubble(cL, intervalsL, pressure, y)
        result = _bubble_newton(cL, intervalsL, u)
        result !== nothing && return result
    end

    # Independent density/composition starts reduce dependence on the
    # pressure estimates and help when the initial EOS has only one root.
    compositions = [y0, copy(x), [0.95, 0.05], [0.05, 0.95]]
    for y in compositions
        yy = clamp(y[1], 1.0e-12, 1.0 - 1.0e-12)
        cV = _context(T, [yy, 1.0 - yy], p)
        for etaL in (0.25, 0.42, 0.56), etaV in (0.001, 0.02, 0.07)
            rhoL = etaL / cL.q[4]
            rhoV = min(etaV / cV.q[4], 0.7 * rhoL)
            u = [log(rhoL), log(rhoV), log(yy) - log1p(-yy)]
            result = _bubble_newton(cL, intervalsL, u)
            result !== nothing && return result
        end
    end
    return _failed_bubble("no distinct mechanically stable vapor-liquid solution found")
end

end