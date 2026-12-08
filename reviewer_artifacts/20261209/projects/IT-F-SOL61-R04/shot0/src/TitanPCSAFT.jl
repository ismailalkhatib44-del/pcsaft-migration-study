module TitanPCSAFT

using LinearAlgebra: norm

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const CS_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Each tuple is (a0i,a1i,a2i)
# or (b0i,b1i,b2i); tuple index i+1 corresponds to polynomial power i.
const A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    w1::Matrix{Float64}
    w2::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must be finite"))
    return a
end

function _inputs(T, x, m, sigma, epsilon, kij, mass=nothing)
    temp = _positive(T, "T_K")
    mv = _vector(m, "m")
    nc = length(mv)
    nc in (1, 2) || throw(ArgumentError("one or two components are required"))
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    xv = _vector(x, "x")
    length(sv) == nc && length(ev) == nc && length(xv) == nc ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(t -> t > 0.0, mv) && all(t -> t > 0.0, sv) &&
        all(t -> t > 0.0, ev) ||
        throw(ArgumentError("m, sigma_A and epsilon_K must be positive"))
    all(t -> t >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    masses = mass === nothing ? ones(nc) : _vector(mass, "molar_mass_g_mol")
    length(masses) == nc && all(t -> t > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive and match the components"))

    kij isa AbstractMatrix && size(kij) == (nc, nc) ||
        throw(ArgumentError("kij must be an nc by nc matrix"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kv = Float64.(kij)
    for i in 1:nc
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:nc
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    w1 = zeros(nc, nc)
    w2 = zeros(nc, nc)
    for i in 1:nc, j in 1:nc
        k = i == j ? 0.0 : (kv[i, j] + kv[j, i]) / 2.0
        sig = (sv[i] + sv[j]) / 2.0
        eng = sqrt(ev[i]) * sqrt(ev[j]) * (1.0 - k)
        weight = mv[i] * mv[j] * sig^3
        w1[i, j] = weight * eng
        w2[i, j] = weight * eng^2
    end
    all(isfinite, w1) && all(isfinite, w2) ||
        throw(ArgumentError("parameters overflow the Float64 model"))
    return temp, xv, Parameters(mv, sv, ev, masses, w1, w2)
end

# This internal function deliberately does not normalize x. Composition
# derivatives require independently varied mole fractions at fixed number
# density, as in Appendix A.33-A.45.
function _context(T, x, p::Parameters)
    nc = length(p.m)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:nc]
    moments = ntuple(k -> sum(x[i] * p.m[i] * d[i]^(k - 1)
                               for i in 1:nc), 4)
    mb = moments[1]
    u = (mb - 1.0) / mb
    v = u * (mb - 2.0) / mb
    ai = ntuple(i -> A[i][1] + u * A[i][2] + v * A[i][3], 7)
    bi = ntuple(i -> B[i][1] + u * B[i][2] + v * B[i][3], 7)
    s1 = sum(x[i] * x[j] * p.w1[i, j] for i in 1:nc, j in 1:nc) / T
    s2 = sum(x[i] * x[j] * p.w2[i, j] for i in 1:nc, j in 1:nc) / T^2
    weights = [x[i] * (p.m[i] - 1.0) for i in 1:nc]
    return (T=T, d=d, s=moments, mbar=mb, a=ai, b=bi,
            S1=s1, S2=s2, weights=weights, factor=(pi / 6.0) * moments[4])
end

# n is molecular number density in angstrom^-3. The Helmholtz expression
# uses density-independent moment ratios to avoid divisions by tiny zeta.
# Both real and complex arithmetic are supported.
function _at_n(n, c)
    q = (pi / 6.0) * n
    s0, s1, s2, s3 = c.s
    eta = q * s3
    u = 1.0 - eta
    z2 = q * s2

    ahs = 3.0 * q * s1 * s2 / (s0 * u) +
          q * s2^3 / (s0 * s3 * u^2) +
          (s2^3 / (s0 * s3^2) - 1.0) * log1p(-eta)

    zhs = eta / u + 3.0 * q * s1 * s2 / (s0 * u^2) +
          (3.0 - eta) * q^2 * s2^3 / (s0 * u^3)

    chain = zero(q * s0)
    zchain = zero(q * s0)
    for i in eachindex(c.d)
        h = c.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * z2 / u^2 +
              2.0 * h^2 * z2^2 / u^3
        g = 1.0 + gm1
        ndg = eta / u^2 +
              h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
              h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        chain += c.weights[i] * log1p(gm1)
        zchain += c.weights[i] * ndg / g
    end
    ahc = c.mbar * ahs - chain
    zhc = c.mbar * zhs - zchain

    c1 = 1.0 / (1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
          (1.0 - c.mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (u^2 * (2.0 - eta)^2))
    c2 = -c1^2 * (
          c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - c.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3))

    i1 = c.a[7]
    i2 = c.b[7]
    j1 = 7.0 * c.a[7]
    j2 = 7.0 * c.b[7]
    for i in 6:-1:1
        i1 = i1 * eta + c.a[i]
        i2 = i2 * eta + c.b[i]
        j1 = j1 * eta + i * c.a[i]
        j2 = j2 * eta + i * c.b[i]
    end

    adisp = -2.0 * pi * n * i1 * c.S1 -
            pi * n * c.mbar * c1 * i2 * c.S2
    zdisp = -2.0 * pi * n * j1 * c.S1 -
            pi * n * c.mbar * (c1 * j2 + c2 * eta * i2) * c.S2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

_pressure_eta(eta, c) =
    (eta / c.factor / NUMBER_DENSITY_FACTOR) * R * c.T *
    _at_n(eta / c.factor, c).Z

_slope_eta(eta, c) =
    imag(_pressure_eta(complex(eta, CS_STEP), c)) / CS_STEP

function _chemical(n, T, x, p, c=_context(T, x, p))
    b = _at_n(n, c)
    grad = zeros(length(x))
    xc = ComplexF64.(x)
    for i in eachindex(x)
        xc[i] += complex(0.0, CS_STEP)
        grad[i] = imag(_at_n(n, _context(T, xc, p)).a) / CS_STEP
        xc[i] = complex(x[i], 0.0)
    end
    correction = sum(x[i] * grad[i] for i in eachindex(x))
    mu = [b.a + b.Z - 1.0 + grad[i] - correction for i in eachindex(x)]
    return b, mu
end

function _bisect(f, lo, hi; ftol=0.0, xtol=2.0e-13, maxiter=120)
    fl, fh = f(lo), f(hi)
    isfinite(fl) && isfinite(fh) ||
        throw(ErrorException("nonfinite value in root bracket"))
    abs(fl) <= ftol && return lo
    abs(fh) <= ftol && return hi
    signbit(fl) != signbit(fh) ||
        throw(ErrorException("root is not bracketed"))
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite value during root solve"))
        if abs(fm) <= ftol || hi - lo <= xtol * max(abs(mid), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    throw(ErrorException("bracketed root solve did not converge"))
end

function _minimum(f, lo, hi)
    r = (sqrt(5.0) - 1.0) / 2.0
    a = hi - r * (hi - lo)
    b = lo + r * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:65
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - r * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + r * (hi - lo)
            fb = f(b)
        end
    end
    return fa < fb ? (a, fa) : (b, fb)
end

const ETA_GRID = vcat(
    [0.0],
    exp.(collect(range(log(1.0e-12), log(0.02), length=100))),
    collect(range(0.02, ETA_MAX * (1.0 - 1.0e-10), length=1201))[2:end],
)

function _deduplicate(v)
    sort!(v)
    out = Float64[]
    for t in v
        if isempty(out) || abs(t - out[end]) > 1.0e-9 * max(abs(t), 1.0e-6)
            push!(out, t)
        end
    end
    return out
end

# Split the pressure curve at spinodals. Refining sampled local minima
# also detects a narrow negative-slope interval near a critical point.
function _spinodals(c)
    slopes = [_slope_eta(t, c) for t in ETA_GRID]
    all(isfinite, slopes) ||
        throw(ErrorException("pressure curve has nonfinite derivatives"))
    roots = Float64[]
    f = t -> _slope_eta(t, c)
    for i in 1:(length(ETA_GRID) - 1)
        if slopes[i] == 0.0 && ETA_GRID[i] > 0.0
            push!(roots, ETA_GRID[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(roots, _bisect(f, ETA_GRID[i], ETA_GRID[i + 1]))
        end
    end
    for i in 2:(length(ETA_GRID) - 1)
        if slopes[i] >= 0.0 && slopes[i - 1] > slopes[i] &&
           slopes[i + 1] > slopes[i]
            t, value = _minimum(f, ETA_GRID[i - 1], ETA_GRID[i + 1])
            if isfinite(value) && value < 0.0
                push!(roots, _bisect(f, ETA_GRID[i - 1], t))
                push!(roots, _bisect(f, t, ETA_GRID[i + 1]))
            end
        end
    end
    return _deduplicate(roots)
end

function _density_roots(P, c, spins=_spinodals(c))
    bounds = vcat([0.0], spins, [ETA_GRID[end]])
    roots = Float64[]
    f = eta -> _pressure_eta(eta, c) - P
    tol = 1.0e-10 * P
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        _slope_eta((lo + hi) / 2.0, c) > 0.0 || continue
        fl, fh = f(lo), f(hi)
        isfinite(fl) && isfinite(fh) || continue
        if abs(fl) <= tol
            push!(roots, lo)
        elseif abs(fh) <= tol
            push!(roots, hi)
        elseif signbit(fl) != signbit(fh)
            push!(roots, _bisect(f, lo, hi; ftol=tol))
        end
    end
    return _deduplicate(roots)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at a specified molar density. Returns pressure in
Pa, total Z (including the ideal contribution), and molar residual
Helmholtz energy. Zero density returns the exact ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    c = _context(T, xv, p)
    n = rho * NUMBER_DENSITY_FACTOR
    eta = n * c.factor
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the close-packing bound"))
    b = _at_n(n, c)
    P = rho * R * T * b.Z
    return (P_Pa=P, Z=b.Z, Ares_J_mol=R * T * b.a,
            converged=isfinite(P) && isfinite(b.a) && isfinite(b.Z))
end

function _state(T, P, xv, p, eta, c)
    n = eta / c.factor
    b, mu = _chemical(n, T, xv, p, c)
    isfinite(b.Z) && b.Z > 0.0 ||
        throw(ErrorException("density solve did not produce a positive compressibility"))
    tc = complex(T, CS_STEP * T)
    at = imag(_at_n(n, _context(tc, xv, p)).a) / (CS_STEP * T)
    ar = R * T * b.a
    hr = R * T * (-T * at + b.Z - 1.0)
    # Public reference entropy is residual relative to an ideal gas at
    # the SAME density and temperature. Appendix A.47 converts it to PT.
    sr_vt = R * (-T * at - b.a)
    sr_pt = sr_vt + R * log(b.Z)
    lnphi = mu .- log(b.Z)
    rho = n / NUMBER_DENSITY_FACTOR
    calculated_P = rho * R * T * b.Z
    ok = abs(calculated_P - P) <= 1.0e-7 * P &&
         all(isfinite, lnphi) && isfinite(ar) && isfinite(hr) && isfinite(sr_vt)
    return (rho_mol_m3=rho,
            rho_kg_m3=rho * sum(xv .* p.mass) / 1000.0,
            Z=b.Z, Ares_J_mol=ar, Hres_J_mol=hr,
            Sres_J_mol_K=sr_vt, Sres_PT_J_mol_K=sr_pt,
            lnphi=lnphi, mu_res_over_RT=mu, eta=eta,
            P_calculated_Pa=calculated_P, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find mechanically stable homogeneous density roots. "vapor" selects the
lowest density, "liquid" the highest, and "stable" the minimum homogeneous
molar Gibbs energy. Sres_J_mol_K follows the supplied public reference's
same-density ideal-gas convention; Sres_PT_J_mol_K supplies the PT convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij, molar_mass_g_mol)
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    c = _context(T, xv, p)
    roots = _density_roots(P, c)
    isempty(roots) &&
        throw(ErrorException("no mechanically stable density root below close packing"))
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = [begin
            b = _at_n(t / c.factor, c)
            b.Z > 0.0 ? b.a + b.Z - 1.0 - log(b.Z) : Inf
        end for t in roots]
        roots[argmin(gibbs)]
    end
    return _state(T, P, xv, p, eta, c)
end

# For pure fluids this is saturation. For a binary composition it is a
# useful seed obtained by equating Gibbs energies of roots at the same x.
function _pseudo_saturation(c, spins=_spinodals(c))
    length(spins) >= 2 || return nothing
    pmax = _pressure_eta(first(spins), c)
    pmin = _pressure_eta(last(spins), c)
    isfinite(pmax) && isfinite(pmin) && pmax > max(pmin, 0.0) || return nothing
    lower = max(pmax * 1.0e-8, pmin > 0.0 ? pmin * (1.0 + 1.0e-8) : 0.0)
    upper = pmax * (1.0 - 1.0e-8)
    0.0 < lower < upper || return nothing

    function gap(lp)
        pressure = exp(lp)
        roots = _density_roots(pressure, c, spins)
        length(roots) >= 2 || return NaN
        v = _at_n(first(roots) / c.factor, c)
        l = _at_n(last(roots) / c.factor, c)
        v.Z > 0.0 && l.Z > 0.0 || return NaN
        return (l.a + l.Z - 1.0 - log(l.Z)) -
               (v.a + v.Z - 1.0 - log(v.Z))
    end

    previous_t = log(lower)
    previous_f = gap(previous_t)
    for t in range(log(lower), log(upper), length=45)
        f = gap(t)
        if isfinite(f) && isfinite(previous_f) &&
           (f == 0.0 || signbit(f) != signbit(previous_f))
            lp = f == 0.0 ? t :
                 _bisect(gap, previous_t, t; ftol=2.0e-10)
            pressure = exp(lp)
            roots = _density_roots(pressure, c, spins)
            return (P=pressure, etaL=last(roots), etaV=first(roots))
        end
        previous_t, previous_f = t, f
    end
    return nothing
end

_softplus(t) = t > 0.0 ? t + log1p(exp(-t)) : log1p(exp(t))

# Direct coexistence equations in log(eta_L), log(eta_V), log(y1/y2).
# Chemical-potential equality is valid even during a trial with negative
# liquid pressure, avoiding logarithms of trial pressures.
function _bubble_residual(u, T, x, p, cl)
    all(isfinite, u) || return nothing
    -700.0 < u[1] < log(ETA_GRID[end]) || return nothing
    -700.0 < u[2] < log(ETA_GRID[end]) || return nothing
    abs(u[3]) < 700.0 || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    logy = [-_softplus(-u[3]), -_softplus(u[3])]
    y = exp.(logy)
    cv = _context(T, y, p)
    nL, nV = etaL / cl.factor, etaV / cv.factor
    isfinite(nL / nV) && nL > nV * (1.0 + 1.0e-7) || return nothing
    bl, mul = _chemical(nL, T, x, p, cl)
    bv, muv = _chemical(nV, T, y, p, cv)
    ratio = nL / nV
    logratio = log(ratio)
    f = [ratio * bl.Z - bv.Z,
         log(x[1]) - logy[1] + logratio + mul[1] - muv[1],
         log(x[2]) - logy[2] + logratio + mul[2] - muv[2]]
    all(isfinite, f) || return nothing
    pl = nL / NUMBER_DENSITY_FACTOR * R * T * bl.Z
    pv = nV / NUMBER_DENSITY_FACTOR * R * T * bv.Z
    info = (P=(pl + pv) / 2.0, PL=pl, PV=pv, y=y,
            nL=nL, nV=nV, etaL=etaL, etaV=etaV, cv=cv)
    return f, info
end

function _bubble_newton(start, T, x, p, cl; maxiter=100)
    u = copy(start)
    for iteration in 1:maxiter
        result = _bubble_residual(u, T, x, p, cl)
        result === nothing && return nothing
        f, info = result
        merit = norm(f, Inf)
        if merit < 2.0e-9
            info.P > 0.0 && info.PL > 0.0 && info.PV > 0.0 || return nothing
            info.nL > info.nV * (1.0 + 1.0e-4) || return nothing
            abs(info.PL - info.PV) <= 1.0e-7 * info.P || return nothing
            _slope_eta(info.etaL, cl) > 0.0 || return nothing
            _slope_eta(info.etaV, info.cv) > 0.0 || return nothing
            return merge(info, (iterations=iteration, residual=merit))
        end

        jac = zeros(3, 3)
        for j in 1:3
            step = 1.0e-5
            up, um = copy(u), copy(u)
            up[j] += step
            um[j] -= step
            rp = _bubble_residual(up, T, x, p, cl)
            rm = _bubble_residual(um, T, x, p, cl)
            if rp !== nothing && rm !== nothing
                jac[:, j] = (rp[1] .- rm[1]) ./ (2.0 * step)
            elseif rp !== nothing
                jac[:, j] = (rp[1] .- f) ./ step
            elseif rm !== nothing
                jac[:, j] = (f .- rm[1]) ./ step
            else
                return nothing
            end
        end
        all(isfinite, jac) || return nothing
        delta = try
            jac \ (-f)
        catch
            return nothing
        end
        all(isfinite, delta) || return nothing
        largest = maximum(abs.(delta))
        if largest > 2.0
            delta .*= 2.0 / largest
        end

        accepted = false
        damping = 1.0
        for backtrack in 1:30
            candidate = u .+ damping .* delta
            trial = _bubble_residual(candidate, T, x, p, cl)
            if trial !== nothing &&
               norm(trial[1], Inf) < merit * (1.0 - 1.0e-4 * damping)
                u = candidate
                accepted = true
                break
            end
            damping /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _verified_bubble(info, cl, spins)
    info === nothing && return nothing
    lr = _density_roots(info.P, cl, spins)
    vr = _density_roots(info.P, info.cv)
    isempty(lr) || isempty(vr) ? (return nothing) : nothing
    abs(last(lr) - info.etaL) <= 2.0e-6 * info.etaL || return nothing
    abs(first(vr) - info.etaV) <= 2.0e-6 * info.etaV || return nothing
    y = info.y ./ sum(info.y)
    return (P_Pa=info.P, y_vapor=y,
            rho_liquid_mol_m3=info.nL / NUMBER_DENSITY_FACTOR,
            rho_vapor_mol_m3=info.nV / NUMBER_DENSITY_FACTOR,
            converged=true, iterations=info.iterations,
            equilibrium_residual=info.residual)
end

function _failed_bubble(x, reason)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, reason=reason)
end

function _bubble_start(T, x, p, cl, etaL, pressure, logit_override=nothing)
    0.0 < etaL < ETA_GRID[end] || return nothing
    _, mu = _chemical(etaL / cl.factor, T, x, p, cl)
    logit = logit_override === nothing ?
            log(x[1]) + mu[1] - log(x[2]) - mu[2] : logit_override
    isfinite(logit) || return nothing
    y = exp.([-_softplus(-logit), -_softplus(logit)])
    cv = _context(T, y, p)
    etaV = pressure / (R * T) * NUMBER_DENSITY_FACTOR * cv.factor
    etaV = min(etaV, 0.12, 0.6 * etaL * cv.factor / cl.factor)
    etaV > 0.0 || return nothing
    return [log(etaL), log(etaV), logit]
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from pressure and component chemical-potential
equality. End-point compositions reduce to pure-fluid saturation. Returns
converged=false with NaN pressure/densities if distinct stable phases cannot
be found; identical-phase solutions are rejected.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K,
                      kij, molar_mass_g_mol)
    cl = _context(T, x, p)
    spins = _spinodals(cl)
    sat = _pseudo_saturation(cl, spins)

    if length(x) == 1 || any(t -> t == 0.0, x)
        sat === nothing &&
            return _failed_bubble(x, "no distinct pure-fluid saturation roots found")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.etaL / cl.factor / NUMBER_DENSITY_FACTOR,
                rho_vapor_mol_m3=sat.etaV / cl.factor / NUMBER_DENSITY_FACTOR,
                converged=true)
    end

    pressures = Float64[]
    if sat !== nothing
        push!(pressures, sat.P)
    end

    # Pure saturation supplies a further composition-dependent starting
    # pressure when both pure constituents are subcritical.
    pure_ps = Float64[]
    for i in 1:2
        xi = zeros(2)
        xi[i] = 1.0
        pure_sat = _pseudo_saturation(_context(T, xi, p))
        push!(pure_ps, pure_sat === nothing ? NaN : pure_sat.P)
    end
    if all(isfinite, pure_ps)
        push!(pressures, sum(x .* pure_ps))
    end

    pscale = R * T / (NUMBER_DENSITY_FACTOR * cl.factor)
    if !isempty(spins) && _pressure_eta(first(spins), cl) > 0.0
        base = _pressure_eta(first(spins), cl)
        append!(pressures, [0.3 * base, 0.8 * base, 1.2 * base, 2.0 * base])
    else
        append!(pressures, [0.005 * pscale, 0.02 * pscale, 0.08 * pscale])
    end

    for pressure in pressures
        roots = _density_roots(pressure, cl, spins)
        isempty(roots) && continue
        etaL = last(roots)
        etaL < 0.12 && (etaL = 0.45)
        start = _bubble_start(T, x, p, cl, etaL, pressure)
        start === nothing && continue
        answer = _verified_bubble(_bubble_newton(start, T, x, p, cl), cl, spins)
        answer !== nothing && return answer
    end

    # Deterministic additional seeds vary densities and vapor composition,
    # without identifying components or using external critical parameters.
    liquid_seeds = [0.35, 0.45, 0.55, 0.65]
    if !isempty(spins)
        pushfirst!(liquid_seeds, min(last(spins) + 0.02, 0.70))
    end
    for etaL in liquid_seeds
        for vapor_eta in (0.0005, 0.005, 0.025, 0.08)
            pressure = vapor_eta * pscale
            start = _bubble_start(T, x, p, cl, etaL, pressure)
            start === nothing && continue
            answer = _verified_bubble(
                _bubble_newton(start, T, x, p, cl), cl, spins)
            answer !== nothing && return answer
        end
    end
    for etaL in (0.35, 0.50, 0.65)
        for logit in (log(x[1] / x[2]), 4.0, -4.0)
            start = _bubble_start(T, x, p, cl, etaL, 0.01 * pscale, logit)
            start === nothing && continue
            answer = _verified_bubble(
                _bubble_newton(start, T, x, p, cl), cl, spins)
            answer !== nothing && return answer
        end
    end
    return _failed_bubble(x, "coexistence solver did not find distinct stable liquid and vapor phases")
end

end