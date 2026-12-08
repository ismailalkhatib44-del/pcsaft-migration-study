module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, CalculationError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const PACKING_FACTOR = (pi / 6) * NUMBER_DENSITY_FACTOR
const ETA_MAX = 0.74048
const COMPLEX_STEP = 1.0e-20

"""
Numerical failure, distinct from invalid user input.
"""
struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

# Rows correspond to powers eta^0 through eta^6, columns to chain coefficients.
# Gross and Sadowski (2001), Table 1.
const ACOEF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const BCOEF = (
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
    kij::Matrix{Float64}
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$label must contain finite numbers"))
    return a
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    a = Float64(v)
    isfinite(a) && a > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return a
end

function _parameters(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    1 <= n <= 2 || throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter vector lengths must agree"))
    all(t -> t > 0, mm) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            t = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = t
            kk[j, i] = t
        end
    end
    return Parameters(mm, ss, ee, kk)
end

function _composition(x, n)
    xx = _vector(x, "x")
    length(xx) == n || throw(ArgumentError("x has the wrong component count"))
    all(t -> t >= 0, xx) || throw(ArgumentError("mole fractions cannot be negative"))
    total = sum(xx)
    total > 0 && abs(total - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return xx ./ total
end

function _masses(masses, n)
    a = _vector(masses, "molar_mass_g_mol")
    length(a) == n || throw(ArgumentError("molar mass vector has the wrong length"))
    all(t -> t > 0, a) || throw(ArgumentError("molar masses must be positive"))
    return a
end

# This internal function deliberately does not normalize x. Independent
# composition derivatives must be evaluated at fixed total number density.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    s = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    mb = s[1]
    w1 = (mb - 1) / mb
    w2 = w1 * (mb - 2) / mb
    aa = ntuple(j -> ACOEF[j][1] + w1 * ACOEF[j][2] + w2 * ACOEF[j][3], 7)
    bb = ntuple(j -> BCOEF[j][1] + w1 * BCOEF[j][2] + w2 * BCOEF[j][3], 7)
    e1 = zero(T + x[1])
    e2 = zero(e1)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 += weight * eij
        e2 += weight * eij^2
    end
    scale = R * T / (PACKING_FACTOR * s[4])
    return (T=T, x=x, p=p, d=d, s=s, mb=mb, aa=aa, bb=bb,
            e1=e1, e2=e2, scale=scale)
end

# Both I(eta) and d[eta I(eta)]/deta, using Horner evaluation.
function _integrals(c, eta)
    i1 = c.aa[7]
    i2 = c.bb[7]
    di1 = 7 * c.aa[7]
    di2 = 7 * c.bb[7]
    for j in 6:-1:1
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
        di1 = di1 * eta + j * c.aa[j]
        di2 = di2 * eta + j * c.bb[j]
    end
    return i1, i2, di1, di2
end

# Generic real/complex kernel. All density singularities removable at zero
# have been eliminated algebraically using the composition moments s.
function _at_eta(c, eta)
    s0, s1, s2, s3 = c.s
    q = eta / s3                    # pi * number_density_A^-3 / 6
    rn = 6 * q / pi                 # molecules / angstrom^3
    h = 1 - eta
    z2 = q * s2

    ahs = 3 * q * s1 * s2 / (s0 * h) +
          q * s2^3 / (s0 * s3 * h^2) +
          (s2^3 / (s0 * s3^2) - 1) * log1p(-eta)

    zhs = eta / h +
          3 * q * s1 * s2 / (s0 * h^2) +
          q^2 * s2^3 * (3 - eta) / (s0 * h^3)

    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        u = c.d[i] / 2
        gm1 = eta / h + 3 * u * z2 / h^2 + 2 * u^2 * z2^2 / h^3
        rhodg = eta / h^2 +
                u * (3 * z2 / h^2 + 6 * z2 * eta / h^3) +
                u^2 * (4 * z2^2 / h^3 + 6 * z2^2 * eta / h^4)
        w = c.x[i] * (c.p.m[i] - 1)
        ahc -= w * log1p(gm1)
        zhc -= w * rhodg / (1 + gm1)
    end

    i1, i2, di1, di2 = _integrals(c, eta)
    c1 = 1 / (1 + c.mb * (8 * eta - 2 * eta^2) / h^4 +
              (1 - c.mb) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
              (h^2 * (2 - eta)^2))
    c2 = -c1^2 * (
        c.mb * (-4 * eta^2 + 20 * eta + 8) / h^5 +
        (1 - c.mb) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (h^3 * (2 - eta)^3)
    )
    adisp = -2 * pi * rn * i1 * c.e1 - pi * rn * c.mb * c1 * i2 * c.e2
    zdisp = -2 * pi * rn * di1 * c.e1 -
            pi * rn * c.mb * (c1 * di2 + c2 * eta * i2) * c.e2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

_rho(c, eta) = eta / (PACKING_FACTOR * c.s[4])
_pressure(c, eta) = c.scale * eta * _at_eta(c, eta).Z

function _slope(c, eta)
    e = complex(eta, COMPLEX_STEP)
    return imag(_pressure(c, e)) / COMPLEX_STEP
end

function _ares(T, rho, x, p)
    c = _prepare(T, x, p)
    return _at_eta(c, PACKING_FACTOR * rho * c.s[4]).a
end

# A.33, including the explicit derivative of x_i (m_i-1) log(g_ii).
# Differentiating A.4 itself avoids the missing term in printed A.35.
function _lnphi(c, eta)
    r = _at_eta(c, eta)
    r.Z > 0 || throw(CalculationError("fugacity requires positive pressure and Z"))
    density = _rho(c, eta)
    grad = zeros(length(c.x))
    for i in eachindex(c.x)
        xc = ComplexF64.(c.x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        grad[i] = imag(_ares(c.T, density, xc, c.p)) / COMPLEX_STEP
    end
    common = r.a + r.Z - 1 - sum(c.x .* grad) - log(r.Z)
    return common .+ grad
end

function _properties(c, eta)
    r = _at_eta(c, eta)
    r.Z > 0 || throw(CalculationError("state has nonpositive compressibility factor"))
    density = _rho(c, eta)
    aT = imag(_ares(complex(c.T, COMPLEX_STEP), density, c.x, c.p)) / COMPLEX_STEP
    lnphi = _lnphi(c, eta)
    A = R * c.T * r.a
    H = R * c.T * (-c.T * aT + r.Z - 1)
    # The public table uses entropy departure at the same T and density.
    Sv = -R * (r.a + c.T * aT)
    Sp = Sv + R * log(r.Z)
    G = R * c.T * (r.a + r.Z - 1 - log(r.Z))
    P = _pressure(c, eta)
    all(isfinite, (density, r.Z, A, H, Sv, Sp, G, P)) &&
        all(isfinite, lnphi) ||
        throw(CalculationError("nonfinite thermodynamic result"))
    return (rho_mol_m3=density, P_Pa=P, T_K=c.T, eta=eta, Z=r.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
            Sres_TV_J_mol_K=Sv, Sres_TP_J_mol_K=Sp,
            Gres_J_mol=G, lnphi=lnphi, converged=true)
end

function _bisect(f, lo, hi; ftol=0.0, rtol=2e-13, maxiter=180)
    fl, fh = f(lo), f(hi)
    isfinite(fl) && isfinite(fh) ||
        throw(CalculationError("nonfinite root bracket"))
    abs(fl) <= ftol && return lo
    abs(fh) <= ftol && return hi
    signbit(fl) != signbit(fh) ||
        throw(CalculationError("root is not bracketed"))
    best, fb = abs(fl) < abs(fh) ? (lo, fl) : (hi, fh)
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2
        (mid == lo || mid == hi) && return best
        fm = f(mid)
        isfinite(fm) || throw(CalculationError("nonfinite value during root refinement"))
        if abs(fm) < abs(fb)
            best, fb = mid, fm
        end
        abs(fm) <= ftol && return mid
        if hi - lo <= rtol * max(abs(lo), abs(hi), floatmin(Float64))
            return best
        end
        if signbit(fm) == signbit(fl)
            lo, fl = mid, fm
        else
            hi, fh = mid, fm
        end
    end
    throw(CalculationError("bracketed root exceeded its iteration limit"))
end

function _golden_minimum(f, lo, hi)
    tau = (sqrt(5.0) - 1) / 2
    u = hi - tau * (hi - lo)
    v = lo + tau * (hi - lo)
    fu, fv = f(u), f(v)
    for iteration in 1:65
        if fu < fv
            hi, v, fv = v, u, fu
            u = hi - tau * (hi - lo)
            fu = f(u)
        else
            lo, u, fu = u, v, fv
            v = lo + tau * (hi - lo)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

# Find turning points before solving pressure. This separates mechanically
# stable branches and prevents Newton iterations from jumping across a spinodal.
function _branches(c)
    grid = sort!(unique!(vcat(
        [0.0],
        collect(10.0 .^ range(-13.0, log10(ETA_MAX); length=180)),
        collect(range(0.0002, ETA_MAX; length=1600)),
    )))
    slopes = [_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        throw(CalculationError("nonfinite isotherm; check parameter range"))
    extrema = Float64[]
    for j in 1:(length(grid) - 1)
        if slopes[j] == 0
            push!(extrema, grid[j])
        elseif signbit(slopes[j]) != signbit(slopes[j + 1])
            push!(extrema, _bisect(e -> _slope(c, e), grid[j], grid[j + 1]))
        end
    end

    # Resolve narrow near-critical loops whose two turning points could lie
    # between scan samples. Search each sampled local extremum of the slope.
    for j in 2:(length(grid) - 1)
        left, center, right = slopes[j - 1], slopes[j], slopes[j + 1]
        isminimum = left > center && right > center && min(left, center, right) > 0
        ismaximum = left < center && right < center && max(left, center, right) < 0
        if isminimum || ismaximum
            direction = isminimum ? 1.0 : -1.0
            f = e -> direction * _slope(c, e)
            em, fm = _golden_minimum(f, grid[j - 1], grid[j + 1])
            if fm < 0
                push!(extrema, _bisect(f, grid[j - 1], em))
                push!(extrema, _bisect(f, em, grid[j + 1]))
            end
        end
    end

    sort!(extrema)
    cuts = [0.0]
    for e in extrema
        if 0 < e < ETA_MAX && e - cuts[end] > 1e-11
            push!(cuts, e)
        end
    end
    push!(cuts, ETA_MAX)
    branches = Tuple{Float64, Float64}[]
    for j in 1:(length(cuts) - 1)
        lo, hi = cuts[j], cuts[j + 1]
        if _slope(c, (lo + hi) / 2) > 0
            push!(branches, (lo, hi))
        end
    end
    isempty(branches) && throw(CalculationError("no mechanically stable density branch"))
    return branches
end

function _branch_root(c, branch, P)
    lo, hi = branch
    pl, ph = _pressure(c, lo), _pressure(c, hi)
    pl <= P <= ph || return nothing
    e = _bisect(t -> _pressure(c, t) - P, lo, hi;
                ftol=max(1e-8, 1e-11 * P), rtol=3e-14)
    if !isfinite(e) || e <= 0 || _slope(c, e) <= 0
        return nothing
    end
    abs(_pressure(c, e) - P) <= max(2e-4, 2e-8 * P) ||
        throw(CalculationError("density root failed the pressure residual check"))
    return e
end

function _density_roots(c, branches, P)
    roots = Float64[]
    for b in branches
        e = _branch_root(c, b, P)
        if e !== nothing && (isempty(roots) || abs(e - roots[end]) > 1e-11)
            push!(roots, e)
        end
    end
    isempty(roots) &&
        throw(CalculationError("no positive stable density root below eta=$ETA_MAX"))
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Homogeneous non-associating PC-SAFT at fixed molar density.
Zero density is accepted as the exact ideal-gas limit. Negative EOS pressure
is returned for a mathematically valid homogeneous state without taking log(Z).
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    density = Float64(rho_mol_m3)
    isfinite(density) && density >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _prepare(T, xx, p)
    eta = PACKING_FACTOR * density * c.s[4]
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below $ETA_MAX"))
    r = _at_eta(c, eta)
    P = density * R * T * r.Z
    A = R * T * r.a
    all(isfinite, (P, r.Z, A)) ||
        throw(CalculationError("nonfinite fixed-density result"))
    return (P_Pa=P, Z=r.Z, Ares_J_mol=A, eta=eta,
            rho_mol_m3=density, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects minimum molar Gibbs energy among those homogeneous roots.

Sres_J_mol_K uses the supplied public table's same-temperature, same-density
ideal-gas reference. Sres_TP_J_mol_K additionally supplies the same-T,P departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    masses = _masses(molar_mass_g_mol, length(p.m))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = _prepare(T, xx, p)
    roots = _density_roots(c, _branches(c), P)
    if ph == "vapor"
        eta = first(roots)
    elseif ph == "liquid"
        eta = last(roots)
    else
        gibbs = map(roots) do e
            r = _at_eta(c, e)
            r.a + r.Z - 1 - log(r.Z)
        end
        eta = roots[argmin(gibbs)]
    end
    result = _properties(c, eta)
    mass = sum(xx .* masses) / 1000
    return merge(result, (
        rho_mass_kg_m3=result.rho_mol_m3 * mass,
        phase=ph,
        density_root_count=length(roots),
        pressure_residual_Pa=result.P_Pa - P,
    ))
end

# Pure-fluid saturation. Also valid for a binary composition at an exact
# endpoint; inactive components do not contribute to the molar free energy.
function _saturation(c, branches)
    length(branches) >= 2 || return nothing
    vapor, liquid = first(branches), last(branches)
    lower = max(0.0, _pressure(c, vapor[1]), _pressure(c, liquid[1]))
    upper = min(_pressure(c, vapor[2]), _pressure(c, liquid[2]))
    upper > lower && upper > 0 || return nothing
    margin = max(1e-8, (upper - lower) * 1e-10)
    plow = max(upper * 1e-14, lower + margin)
    phigh = upper - margin
    plow < phigh || return nothing

    function difference(logp)
        P = exp(logp)
        el = _branch_root(c, liquid, P)
        ev = _branch_root(c, vapor, P)
        (el === nothing || ev === nothing) &&
            throw(CalculationError("saturation branch disappeared"))
        rl, rv = _at_eta(c, el), _at_eta(c, ev)
        return (rl.a + rl.Z - 1 - log(rl.Z)) -
               (rv.a + rv.Z - 1 - log(rv.Z))
    end

    logs = range(log(plow), log(phigh); length=100)
    previous = first(logs)
    fp = difference(previous)
    for current in Iterators.drop(logs, 1)
        fc = difference(current)
        if fp == 0 || fc == 0 || signbit(fp) != signbit(fc)
            lp = _bisect(difference, previous, current; ftol=2e-11, rtol=1e-13)
            P = exp(lp)
            el = _branch_root(c, liquid, P)
            ev = _branch_root(c, vapor, P)
            (el === nothing || ev === nothing) && return nothing
            _rho(c, el) > 1.00001 * _rho(c, ev) || return nothing
            return (P=P, el=el, ev=ev)
        end
        previous, fp = current, fc
    end
    return nothing
end

function _logistic(t)
    if t >= 0
        return 1 / (1 + exp(-t))
    else
        u = exp(t)
        return u / (1 + u)
    end
end
_logit(y) = log(y) - log1p(-y)

function _bubble_evaluation(u, cL, branchesL)
    -690 < u[1] < 690 || throw(CalculationError("bubble pressure overflow"))
    P = exp(u[1])
    y1 = _logistic(u[2])
    0 < y1 < 1 || throw(CalculationError("vapor composition reached a numerical endpoint"))
    y = [y1, 1 - y1]
    el = _branch_root(cL, last(branchesL), P)
    el === nothing && throw(CalculationError("liquid branch is unavailable at trial pressure"))
    cV = _prepare(cL.T, y, cL.p)
    branchesV = _branches(cV)
    ev = _branch_root(cV, first(branchesV), P)
    ev === nothing && throw(CalculationError("vapor branch is unavailable at trial pressure"))
    rhol, rhov = _rho(cL, el), _rho(cV, ev)
    rhol > 1.00001 * rhov ||
        throw(CalculationError("trial phases have coalesced"))
    ll = _lnphi(cL, el)
    lv = _lnphi(cV, ev)
    f = log.(cL.x) .+ ll .- log.(y) .- lv
    all(isfinite, f) || throw(CalculationError("nonfinite bubble residual"))
    return (f=f, P=P, y=y, el=el, ev=ev, cV=cV,
            rhol=rhol, rhov=rhov, lnphiL=ll, lnphiV=lv)
end

function _try_bubble(u, cL, branchesL)
    try
        return _bubble_evaluation(u, cL, branchesL)
    catch err
        if err isa CalculationError || err isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _bubble_newton(seed, cL, branchesL)
    u = copy(seed)
    result = _try_bubble(u, cL, branchesL)
    result === nothing && return nothing
    for iteration in 1:70
        f = result.f
        merit = maximum(abs.(f))
        if merit <= 2e-8
            return merge(result, (iterations=iteration, residual=merit))
        end
        jac = zeros(2, 2)
        usable = true
        for j in 1:2
            step = 1e-4
            up, um = copy(u), copy(u)
            up[j] += step
            um[j] -= step
            rp = _try_bubble(up, cL, branchesL)
            rm = _try_bubble(um, cL, branchesL)
            if rp !== nothing && rm !== nothing
                jac[:, j] = (rp.f .- rm.f) ./ (2 * step)
            elseif rp !== nothing
                jac[:, j] = (rp.f .- f) ./ step
            elseif rm !== nothing
                jac[:, j] = (f .- rm.f) ./ step
            else
                usable = false
                break
            end
        end
        usable && all(isfinite, jac) || return nothing
        abs(det(jac)) > 1e-13 || return nothing
        delta = -(jac \ f)
        all(isfinite, delta) || return nothing
        divisor = max(1.0, abs(delta[1]) / 1.2, abs(delta[2]) / 3.0)
        delta ./= divisor
        accepted = false
        multiplier = 1.0
        for trial in 1:20
            unew = u .+ multiplier .* delta
            candidate = _try_bubble(unew, cL, branchesL)
            if candidate !== nothing &&
               maximum(abs.(candidate.f)) < merit * (1 - 1e-4 * multiplier)
                u = unew
                result = candidate
                accepted = true
                break
            end
            multiplier /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Binary isothermal bubble point, solving component fugacity equality with
normalized vapor composition and distinct mechanically stable phase densities.
At a pure endpoint this reduces to pure-fluid saturation.

An unsuccessful search returns converged=false and NaN numerical outputs.
No external vapor-pressure correlations or component-name lookups are used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    masses = _masses(molar_mass_g_mol, 2)
    cL = _prepare(T, x, p)

    try
        branchesL = _branches(cL)
        if any(t -> t == 0, x)
            sat = _saturation(cL, branchesL)
            sat === nothing &&
                return _bubble_failure("no distinct pure-endpoint saturation phases found")
            rhol, rhov = _rho(cL, sat.el), _rho(cL, sat.ev)
            return (P_Pa=sat.P, y_vapor=copy(x),
                    rho_liquid_mol_m3=rhol, rho_vapor_mol_m3=rhov,
                    rho_liquid_mass_kg_m3=rhol * sum(x .* masses) / 1000,
                    rho_vapor_mass_kg_m3=rhov * sum(x .* masses) / 1000,
                    converged=true, fugacity_residual=0.0)
        end

        # Pure-fluid saturation pressures supply initial guesses only.
        # Supercritical components receive a scale-based starting estimate.
        estimates = zeros(2)
        for i in 1:2
            pp = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
            cp = _prepare(T, [1.0], pp)
            sat = _saturation(cp, _branches(cp))
            estimates[i] = sat === nothing ? 0.05 * cp.scale : sat.P
        end
        pguess = sum(x .* estimates)
        yguess = clamp(x[1] * estimates[1] / pguess, 1e-10, 1 - 1e-10)
        lower = max(0.0, _pressure(cL, last(branchesL)[1]))
        upper = _pressure(cL, last(branchesL)[2])
        upper > lower ||
            return _bubble_failure("liquid branch has no admissible positive pressure")
        margin = max(1e-7, 1e-8 * (upper - lower))
        pmin = max(1e-6, lower + margin)
        pmax = upper - margin
        pmin < pmax || return _bubble_failure("liquid pressure interval is empty")

        seeds = Vector{Float64}[]
        for factor in (1.0, 0.5, 0.2, 1.5, 0.08)
            P0 = clamp(pguess * factor, pmin, pmax)
            push!(seeds, [log(P0), _logit(yguess)])
        end
        # Additional guesses also cover reversed volatility and strongly
        # nonideal mixtures, without assuming which component is lighter.
        for yg in (0.01, 0.1, 0.5, 0.9, 0.99, 0.9999)
            for factor in (0.4, 1.0)
                P0 = clamp(pguess * factor, pmin, pmax)
                push!(seeds, [log(P0), _logit(yg)])
            end
        end

        for seed in seeds
            solution = _bubble_newton(seed, cL, branchesL)
            solution === nothing && continue
            # Re-evaluate the actual returned point, including both pressures.
            check = _bubble_evaluation(
                [log(solution.P), _logit(solution.y[1])], cL, branchesL)
            residual = maximum(abs.(check.f))
            if residual <= 5e-8 &&
               abs(_pressure(cL, check.el) / check.P - 1) <= 2e-7 &&
               abs(_pressure(check.cV, check.ev) / check.P - 1) <= 2e-7
                return (
                    P_Pa=check.P,
                    y_vapor=check.y,
                    rho_liquid_mol_m3=check.rhol,
                    rho_vapor_mol_m3=check.rhov,
                    rho_liquid_mass_kg_m3=check.rhol * sum(x .* masses) / 1000,
                    rho_vapor_mass_kg_m3=check.rhov * sum(check.y .* masses) / 1000,
                    lnphi_liquid=check.lnphiL,
                    lnphi_vapor=check.lnphiV,
                    fugacity_residual=residual,
                    iterations=solution.iterations,
                    converged=true,
                )
            end
        end
        return _bubble_failure("bubble search did not find distinct phases satisfying fugacity equality")
    catch err
        if err isa CalculationError || err isa DomainError
            return _bubble_failure(sprint(showerror, err))
        end
        rethrow()
    end
end

end