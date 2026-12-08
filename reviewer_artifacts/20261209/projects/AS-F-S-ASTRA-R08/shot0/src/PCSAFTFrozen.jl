module PCSAFTFrozen

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_MAX * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-25

# Gross and Sadowski (2001), Table 1; index j represents power j-1.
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

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be a real number"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return w
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    w = Float64.(collect(v))
    all(isfinite, w) || throw(ArgumentError("$label must be finite"))
    return w
end

function _prepare(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(DimensionMismatch("$label has incorrect length"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$label must be positive"))
    end

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    all(t -> t isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = (kk + transpose(kk)) / 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    return temperature, xx, Parameters(mm, ss, ee, kk)
end

function _masses(masses, n)
    mm = _vector(masses, "molar_mass_g_mol")
    length(mm) == n || throw(DimensionMismatch("molar mass has incorrect length"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

# This kernel accepts complex temperature or unconstrained complex composition
# for analytic complex-step derivatives. Public input validation occurs outside.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k -> sum(x[i] * p.m[i] * d[i]^(k - 1)
                             for i in 1:n), 4)
    mb = moments[1]
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        s1 += w * eij
        s2 += w * eij^2
    end
    c = (pi / 6.0) * NUMBER_DENSITY_FACTOR * moments[4]
    return (T=T, x=x, p=p, d=d, moments=moments, mb=mb,
            aa=aa, bb=bb, s1=s1, s2=s2, c=c)
end

function _check_context(c)
    isfinite(c.c) && c.c > 0.0 ||
        throw(DomainError(c.c, "parameters produce an unrepresentable packing scale"))
    return c
end

# Returns a = Ares/(RT) and the full compressibility factor Z.
function _helmholtz_z(c, rho)
    nr = NUMBER_DENSITY_FACTOR * rho
    q = (pi / 6.0) * nr
    m0, m1, m2, m3 = c.moments
    eta = q * m3
    u = 1.0 - eta
    zeta2 = q * m2

    # Algebraic rearrangement of A.6 without division by density.
    # It is regular at rho=0 and preserves the dilute limit.
    ahs = 3.0 * q * m1 * m2 / (m0 * u) +
          q * m2^3 / (m0 * m3 * u^2) +
          (m2^3 / (m0 * m3^2) - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * q * m1 * m2 / (m0 * u^2) +
          q^2 * m2^3 * (3.0 - eta) / (m0 * u^3)

    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        di = c.d[i]
        gm1 = eta / u + 1.5 * di * zeta2 / u^2 +
              0.5 * di^2 * zeta2^2 / u^3
        g = 1.0 + gm1
        rhogprime = eta / u^2 +
            1.5 * di * (zeta2 / u^2 + 2.0 * zeta2 * eta / u^3) +
            0.25 * di^2 * (4.0 * zeta2^2 / u^3 +
                           6.0 * zeta2^2 * eta / u^4)
        w = c.x[i] * (c.p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rhogprime / g
    end

    i1 = c.aa[7]
    i2 = c.bb[7]
    di1 = 7.0 * c.aa[7]
    di2 = 7.0 * c.bb[7]
    for j in 6:-1:1
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
        di1 = di1 * eta + j * c.aa[j]
        di2 = di2 * eta + j * c.bb[j]
    end

    v = u * (2.0 - eta)
    c1 = inv(1.0 + c.mb * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mb) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) / v^2)
    c2 = -c1^2 *
         (c.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - c.mb) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) / v^3)

    adisp = -2.0 * pi * nr * i1 * c.s1 -
             pi * nr * c.mb * c1 * i2 * c.s2
    zdisp = -2.0 * pi * nr * di1 * c.s1 -
             pi * nr * c.mb * (c1 * di2 + c2 * eta * i2) * c.s2
    return ahc + adisp, 1.0 + zhc + zdisp
end

_pressure_eta(c, eta) = begin
    _, z = _helmholtz_z(c, eta / c.c)
    (eta / c.c) * R * c.T * z
end

# (dP/drho)/(RT), differentiated analytically by complex step.
function _slope(c, eta)
    _, z = _helmholtz_z(c, complex(eta, COMPLEX_STEP) / c.c)
    return real(z) + eta * imag(z) / COMPLEX_STEP
end

# Chemical potentials divided by RT, residual to the ideal gas at the
# same temperature, density and composition. The unconstrained composition
# derivatives are projected as in A.33.
function _chemical(T, rho, x, p)
    c = _context(T, x, p)
    a, z = _helmholtz_z(c, rho)
    ax = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        ac, _ = _helmholtz_z(_context(T, xc, p), rho)
        ax[i] = imag(ac) / COMPLEX_STEP
    end
    projection = sum(x .* ax)
    mu = [a + (z - 1.0) + ax[i] - projection for i in eachindex(x)]
    return a, z, mu
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at fixed molar density. Zero density is allowed.
A finite negative pressure is a valid EOS evaluation, not a stable-phase claim.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _check_context(_context(T, xx, p))
    eta = rho * c.c
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    a, z = _helmholtz_z(c, rho)
    pressure = rho * R * T * z
    ar = R * T * a
    ok = all(isfinite, (pressure, z, ar))
    return (P_Pa=pressure, Z=z, Ares_J_mol=ar, converged=ok)
end

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    for _ in 1:75
        mid = (lo + hi) / 2.0
        fm = f(mid)
        if fm == 0.0 || hi - lo <= 2.0e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

# Locate spinodals, then retain monotone mechanically stable intervals.
# The logarithmic portion also resolves very dilute low-temperature loops.
function _stable_intervals(c)
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.02), length=130))),
        collect(range(0.0001, ETA_SEARCH_MAX, length=1200))
    )))
    cuts = Float64[0.0]
    previous_eta = grid[1]
    previous_slope = _slope(c, previous_eta)
    for eta in grid[2:end]
        slope = _slope(c, eta)
        if isfinite(slope) && isfinite(previous_slope)
            if slope == 0.0
                push!(cuts, eta)
            elseif previous_slope != 0.0 &&
                   signbit(slope) != signbit(previous_slope)
                push!(cuts, _bisect_zero(e -> _slope(c, e), previous_eta, eta))
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    push!(cuts, ETA_SEARCH_MAX)
    sort!(cuts)
    distinct = Float64[]
    for e in cuts
        if isempty(distinct) || e - distinct[end] > 1.0e-12
            push!(distinct, e)
        end
    end
    intervals = Tuple{Float64,Float64}[]
    for j in 1:(length(distinct) - 1)
        lo, hi = distinct[j], distinct[j + 1]
        smid = _slope(c, (lo + hi) / 2.0)
        if isfinite(smid) && smid > 0.0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

# Safeguarded Newton on a monotonically increasing pressure interval.
function _interval_root(c, pressure, lo, hi)
    flo = _pressure_eta(c, lo) - pressure
    fhi = _pressure_eta(c, hi) - pressure
    all(isfinite, (flo, fhi)) || return nothing
    flo <= 0.0 && fhi >= 0.0 || return nothing
    flo == 0.0 && return lo
    fhi == 0.0 && return hi

    ideal = pressure * c.c / (R * c.T)
    eta = lo < ideal < hi ? ideal : (lo + hi) / 2.0
    best_eta = eta
    best_error = Inf
    for _ in 1:110
        f = _pressure_eta(c, eta) - pressure
        isfinite(f) || return nothing
        if abs(f) < best_error
            best_eta = eta
            best_error = abs(f)
        end
        if abs(f) <= max(1.0e-8, 2.0e-12 * abs(pressure))
            return eta
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        if hi - lo <= 8.0 * eps(Float64) * max(abs(eta), 1.0e-100)
            return best_eta
        end
        derivative = (R * c.T / c.c) * _slope(c, eta)
        trial = eta - f / derivative
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo + hi) / 2.0
        end
        eta = trial
    end
    return best_eta
end

function _density_roots(c, pressure, intervals=_stable_intervals(c))
    roots = Float64[]
    for (lo, hi) in intervals
        eta = _interval_root(c, pressure, lo, hi)
        eta === nothing && continue
        eta > 0.0 || continue
        slope = _slope(c, eta)
        residual = abs(_pressure_eta(c, eta) - pressure)
        if isfinite(slope) && slope > 0.0 &&
           residual <= max(2.0e-5, 5.0e-9 * abs(pressure))
            if isempty(roots) || abs(eta - roots[end]) > 1.0e-10 * eta
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root.
"vapor" chooses the lowest density, "liquid" the highest, and "stable"
the smallest homogeneous molar Gibbs energy at the supplied composition.

Sres_J_mol_K uses the supplied public table's fixed-density ideal-gas
reference. Sres_PT_J_mol_K additionally provides the fixed-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    which = lowercase(string(phase))
    which in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _check_context(_context(T, xx, p))
    roots = _density_roots(c, pressure)
    isempty(roots) &&
        return _state_failure(length(xx), "No resolved mechanically stable density root")
    eta = roots[1]
    if which == "liquid"
        eta = roots[end]
    elseif which == "stable"
        best = Inf
        for e in roots
            a, z = _helmholtz_z(c, e / c.c)
            if z > 0.0
                g = a + (z - 1.0) - log(z)
                if g < best
                    best = g
                    eta = e
                end
            end
        end
    end

    rho = eta / c.c
    a, z, mu = _chemical(T, rho, xx, p)
    z > 0.0 || return _state_failure(length(xx), "Root has nonpositive Z")
    at, _ = _helmholtz_z(_context(complex(T, COMPLEX_STEP), xx, p), rho)
    aT = imag(at) / COMPLEX_STEP
    ar = R * T * a
    hr = R * T * (-T * aT + z - 1.0)
    sr = -R * (a + T * aT)
    srpt = sr + R * log(z)
    lnphi = mu .- log(z)
    pcalc = rho * R * T * z
    ok = all(isfinite, (rho, z, ar, hr, sr, srpt)) &&
         all(isfinite, lnphi) &&
         abs(pcalc - pressure) <= max(2.0e-5, 5.0e-9 * pressure)
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(xx .* masses) / 1000.0,
            Z=z, Ares_J_mol=ar, Hres_J_mol=hr, Sres_J_mol_K=sr,
            Sres_PT_J_mol_K=srpt,
            Gres_J_mol=R * T * (a + z - 1.0 - log(z)),
            lnphi=lnphi, P_Pa=pcalc, packing_fraction=eta,
            pressure_residual_Pa=pcalc - pressure,
            mechanical_slope_RT=_slope(c, eta), root_count=length(roots),
            converged=ok, message=ok ? "Converged" : "Numerical verification failed")
end

function _pure_parameters(p, i)
    return Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
end

# Saturation for a single component: equal chemical potentials on the outer
# stable density branches, with pressure bracketed between their spinodals.
function _pure_saturation(T, p)
    c = _check_context(_context(T, [1.0], p))
    intervals = _stable_intervals(c)
    length(intervals) >= 2 || return nothing
    vapor = intervals[1]
    liquid = intervals[end]
    pmin = max(0.0, _pressure_eta(c, liquid[1]))
    pmax = min(_pressure_eta(c, vapor[2]), _pressure_eta(c, liquid[2]))
    isfinite(pmax) && pmax > pmin && pmax > 0.0 || return nothing

    low = pmin > 0.0 ? pmin + (pmax - pmin) * 1.0e-10 : pmax * 1.0e-25
    high = pmax - (pmax - pmin) * 1.0e-10
    low > 0.0 && high > low || return nothing

    function residual(logp)
        pressure = exp(logp)
        ev = _interval_root(c, pressure, vapor[1], vapor[2])
        el = _interval_root(c, pressure, liquid[1], liquid[2])
        (ev === nothing || el === nothing || ev <= 0.0) && return nothing
        av, zv = _helmholtz_z(c, ev / c.c)
        al, zl = _helmholtz_z(c, el / c.c)
        # log(P) cancels; this remains regular at very small saturation P.
        g = al - av + zl - zv + log(el / ev)
        return (g=g, el=el, ev=ev, P=pressure)
    end

    lo, hi = log(low), log(high)
    left, right = residual(lo), residual(hi)
    (left === nothing || right === nothing) && return nothing
    all(isfinite, (left.g, right.g)) || return nothing
    left.g * right.g <= 0.0 || return nothing
    final = left
    for _ in 1:100
        mid = (lo + hi) / 2.0
        result = residual(mid)
        result === nothing && return nothing
        final = result
        if abs(result.g) <= 1.0e-10 || hi - lo <= 2.0e-12
            break
        end
        if signbit(result.g) == signbit(left.g)
            lo = mid
            left = result
        else
            hi = mid
        end
    end
    abs(final.g) <= 2.0e-8 || return nothing
    final.el > final.ev * 1.000001 || return nothing
    _slope(c, final.el) > 0.0 && _slope(c, final.ev) > 0.0 || return nothing
    return (P=final.P, rhoL=final.el / c.c, rhoV=final.ev / c.c)
end

function _logistic_pair(t)
    if t >= 0.0
        e = exp(-t)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(t)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _logsum2(a, b)
    top = max(a, b)
    return top + log(exp(a - top) + exp(b - top))
end

# Unknowns are log(etaL), log(etaV), log(y1/y2).
# The chemical equations use log(rho*x)+mu_res, avoiding log of pressure
# during intermediate Newton steps where an EOS pressure can be negative.
function _bubble_system(u, T, x, p, cl)
    all(isfinite, u) || return nothing
    -700.0 < u[1] < log(ETA_SEARCH_MAX) || return nothing
    -700.0 < u[2] < log(ETA_SEARCH_MAX) || return nothing
    abs(u[3]) < 700.0 || return nothing
    el, ev = exp(u[1]), exp(u[2])
    y = _logistic_pair(u[3])
    cv = _context(T, y, p)
    rhoL, rhoV = el / cl.c, ev / cv.c
    rhoL > 1.000001 * rhoV || return nothing
    _, zl, mul = _chemical(T, rhoL, x, p)
    _, zv, muv = _chemical(T, rhoV, y, p)
    pl, pv = rhoL * R * T * zl, rhoV * R * T * zv
    f = [(pl - pv) / (rhoL * R * T),
         log(rhoL / rhoV) + log(x[1]) - log(y[1]) + mul[1] - muv[1],
         log(rhoL / rhoV) + log(x[2]) - log(y[2]) + mul[2] - muv[2]]
    all(isfinite, f) && all(isfinite, (pl, pv)) || return nothing
    return (f=f, el=el, ev=ev, y=y, rhoL=rhoL, rhoV=rhoV,
            pl=pl, pv=pv, cv=cv)
end

function _bubble_newton(seed, T, x, p, cl)
    u = copy(seed)
    for iteration in 1:90
        current = _bubble_system(u, T, x, p, cl)
        current === nothing && return nothing
        f = current.f
        pressure_scale = max(abs(current.pl), abs(current.pv), 1.0)
        if maximum(abs.(f)) <= 2.0e-9 &&
           abs(current.pl - current.pv) <= max(1.0e-5, 2.0e-9 * pressure_scale)
            return (solution=current, iterations=iteration)
        end

        J = Matrix{Float64}(undef, 3, 3)
        h = 2.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            fp = _bubble_system(up, T, x, p, cl)
            fm = _bubble_system(um, T, x, p, cl)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp.f - fm.f) / (2.0 * h)
            elseif fp !== nothing
                J[:, j] = (fp.f - f) / h
            elseif fm !== nothing
                J[:, j] = (f - fm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        merit = sum(abs2, f)
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = try
                if damping == 0.0
                    -(J \ f)
                else
                    -((transpose(J) * J + damping * I) \ (transpose(J) * f))
                end
            catch
                continue
            end
            all(isfinite, step) || continue
            scale = max(1.0, abs(step[1]) / 0.6,
                        abs(step[2]) / 2.0, abs(step[3]) / 4.0)
            step ./= scale
            alpha = 1.0
            for _ in 1:20
                candidate_u = u + alpha * step
                candidate = _bubble_system(candidate_u, T, x, p, cl)
                if candidate !== nothing &&
                   sum(abs2, candidate.f) < merit * (1.0 - 1.0e-4 * alpha)
                    u = candidate_u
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

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false, message=message)
end

function _verify_bubble(result, T, x, p, cl, liquid_intervals)
    s = result.solution
    s.pl > 0.0 && s.pv > 0.0 || return nothing
    pressure = (s.pl + s.pv) / 2.0
    abs(s.pl - s.pv) <= max(2.0e-5, 1.0e-8 * pressure) || return nothing
    maximum(abs.(s.f[2:3])) <= 2.0e-8 || return nothing
    _slope(cl, s.el) > 0.0 && _slope(s.cv, s.ev) > 0.0 || return nothing

    # Exclude intermediate roots and equal-density trivial solutions.
    lr = _density_roots(cl, pressure, liquid_intervals)
    vr = _density_roots(s.cv, pressure)
    isempty(lr) && return nothing
    isempty(vr) && return nothing
    abs(s.el - lr[end]) <= 2.0e-5 * s.el || return nothing
    abs(s.ev - vr[1]) <= 2.0e-5 * s.ev || return nothing
    s.rhoL > 1.000001 * s.rhoV || return nothing
    return (P_Pa=pressure, y_vapor=s.y ./ sum(s.y),
            rho_liquid_mol_m3=s.rhoL, rho_vapor_mol_m3=s.rhoV,
            pressure_residual_Pa=s.pl - s.pv,
            ln_fugacity_residual=copy(s.f[2:3]),
            iterations=result.iterations, converged=true,
            message="Converged separated vapor-liquid solution")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point from pressure and component
chemical-potential equality. Pure-composition endpoints are supported.
An unresolved or nonexistent separated solution returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] > 0.0 ? 1 : 2
        sat = _pure_saturation(T, _pure_parameters(p, i))
        sat === nothing &&
            return _bubble_failure("No resolved pure-component saturation at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="Converged pure-composition endpoint")
    end

    cl = _check_context(_context(T, x, p))
    intervals = _stable_intervals(cl)
    seeds = Vector{Vector{Float64}}()

    # When both pure saturation pressures exist, a Raoult estimate supplies
    # one initialization only; it is never used as the final EOS result.
    sat1 = _pure_saturation(T, _pure_parameters(p, 1))
    sat2 = _pure_saturation(T, _pure_parameters(p, 2))
    if sat1 !== nothing && sat2 !== nothing
        p0 = x[1] * sat1.P + x[2] * sat2.P
        y0 = [x[1] * sat1.P / p0, x[2] * sat2.P / p0]
        cv0 = _context(T, y0, p)
        lr = _density_roots(cl, p0, intervals)
        vr = _density_roots(cv0, p0)
        if !isempty(lr) && !isempty(vr)
            push!(seeds, [log(lr[end]), log(vr[1]), log(y0[1] / y0[2])])
        end
    end

    # At a dense zero-pressure root, rhoL*x_i*exp(mu_res_i) estimates
    # ideal-vapor component densities. This also works when a component
    # has no pure saturation pressure at the requested temperature.
    liquid_guesses = Float64[]
    zr = _density_roots(cl, 0.0, intervals)
    !isempty(zr) && push!(liquid_guesses, zr[end])
    if length(intervals) >= 2
        lo, hi = intervals[end]
        push!(liquid_guesses, min(hi - 0.01, lo + 0.03))
    end
    append!(liquid_guesses, [0.25, 0.35, 0.45, 0.55])
    for el in liquid_guesses
        0.005 < el < ETA_SEARCH_MAX || continue
        rhoL = el / cl.c
        _, _, mu = _chemical(T, rhoL, x, p)
        all(isfinite, mu) || continue
        l1 = log(x[1]) + mu[1]
        l2 = log(x[2]) + mu[2]
        t0 = clamp(l1 - l2, -650.0, 650.0)
        y0 = _logistic_pair(t0)
        cv0 = _context(T, y0, p)
        ratio = exp(clamp(_logsum2(l1, l2), -60.0, log(0.6)))
        for factor in (1.0, 0.2, 2.0)
            rhoV = rhoL * min(0.8, factor * ratio)
            ev = min(0.25, cv0.c * rhoV)
            ev = max(ev, 1.0e-28)
            push!(seeds, [log(el), log(ev), t0])
        end
    end

    # Symmetric enrichment starts avoid assuming which component is volatile.
    base_logit = log(x[1]) - log(x[2])
    for el in (0.38, 0.50), shift in (-6.0, -2.0, 2.0, 6.0)
        t = clamp(base_logit + shift, -650.0, 650.0)
        cv = _context(T, _logistic_pair(t), p)
        ev = min(0.025, 0.1 * el * cv.c / cl.c)
        push!(seeds, [log(el), log(ev), t])
    end

    for seed in seeds
        result = _bubble_newton(seed, T, x, p, cl)
        result === nothing && continue
        verified = _verify_bubble(result, T, x, p, cl, intervals)
        verified !== nothing && return verified
    end
    return _bubble_failure(
        "No separated bubble solution passed pressure, fugacity and density-branch checks")
end

end