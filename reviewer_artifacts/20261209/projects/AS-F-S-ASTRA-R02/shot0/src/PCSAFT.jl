module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A, K_B

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Indices correspond to powers 0:6.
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

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _model(m, sigma_A, epsilon_K, kij)
    mv = _vector(m, "m")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    sv = _vector(sigma_A, "sigma_A")
    ev = _vector(epsilon_K, "epsilon_K")
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter dimensions do not match"))
    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v >= 0.0, ev) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = k
            kv[j, i] = k
        end
    end
    return Model(mv, sv, ev, kv)
end

function _composition(x, n)
    xv = _vector(x, "composition")
    length(xv) == n || throw(ArgumentError("composition dimension does not match"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("composition cannot contain negative entries"))
    s = sum(xv)
    s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xv ./ s
end

function _masses(masses, n)
    mm = _vector(masses, "molar_mass_g_mol")
    length(mm) == n || throw(ArgumentError("molar mass dimension does not match"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

# No normalization occurs in this internal function. In particular, composition
# differentiation must treat mole fractions as independent variables.
function _context(T, x, p::Model)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = sum(x[i] * p.m[i] for i in 1:n)
    w1 = (mb - 1.0) / mb
    w2 = w1 * (mb - 2.0) / mb
    aa = [A0[j] + w1 * A1[j] + w2 * A2[j] for j in 1:7]
    bb = [B0[j] + w1 * B1[j] + w2 * B2[j] for j in 1:7]
    s1 = zero(T + mb)
    s2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1.0 - p.kij[i, j])
        eT = eij / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eT
        s2 += weight * eT^2
    end
    return (
        T = T,
        mb = mb,
        gamma = (pi / 6.0) * NUMBER_DENSITY_FACTOR * moments[4],
        neta = 6.0 / (pi * moments[4]),
        r12 = moments[2] * moments[3] / (moments[1] * moments[4]),
        r23 = moments[3]^3 / (moments[1] * moments[4]^2),
        u = [0.5 * d[i] * moments[3] / moments[4] for i in 1:n],
        weights = [x[i] * (p.m[i] - 1.0) for i in 1:n],
        aa = aa,
        bb = bb,
        s1 = s1,
        s2 = s2
    )
end

# Analytic Helmholtz energy and density derivative. This function is also
# holomorphic in T, density and unconstrained x through its context.
function _az(eta, c)
    q = 1.0 - eta
    q2 = q * q
    q3 = q2 * q
    q4 = q2 * q2

    # Algebraically equivalent to A.6, with density-independent moment ratios.
    # This removes all 0/0 expressions at zero density.
    ahs = 3.0 * c.r12 * eta / q +
          c.r23 * eta / q2 + (c.r23 - 1.0) * log1p(-eta)
    zhs = eta / q + 3.0 * c.r12 * eta / q2 +
          c.r23 * eta^2 * (3.0 - eta) / q3
    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.u)
        u = c.u[i]
        gm1 = eta / q + 3.0 * u * eta / q2 +
              2.0 * u^2 * eta^2 / q3
        rhodg = eta / q2 +
                u * (3.0 * eta / q2 + 6.0 * eta^2 / q3) +
                u^2 * (4.0 * eta^2 / q3 + 6.0 * eta^3 / q4)
        ahc -= c.weights[i] * log1p(gm1)
        zhc -= c.weights[i] * rhodg / (1.0 + gm1)
    end

    i1 = c.aa[7]
    i2 = c.bb[7]
    di1 = zero(i1 + eta)
    di2 = zero(i2 + eta)
    for j in 6:-1:1
        di1 = di1 * eta + i1
        di2 = di2 * eta + i2
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
    end

    f = (8.0 * eta - 2.0 * eta^2) / q4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + c.mb * f + (1.0 - c.mb) * g)
    fp = (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5
    gp = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (q * (2.0 - eta))^3
    c2 = -c1^2 * (c.mb * fp + (1.0 - c.mb) * gp)

    rn = c.neta * eta
    adisp = -2.0 * pi * rn * i1 * c.s1 -
            pi * rn * c.mb * c1 * i2 * c.s2
    zdisp = -2.0 * pi * rn * (i1 + eta * di1) * c.s1 -
            pi * rn * c.mb *
            (c1 * (i2 + eta * di2) + c2 * eta * i2) * c.s2
    return (a = ahc + adisp, Z = 1.0 + zhc + zdisp,
            ahc = ahc, adisp = adisp, zhc = zhc, zdisp = zdisp)
end

function _helmholtz(T, rho, x, p)
    c = _context(T, x, p)
    return _az(rho * c.gamma, c).a
end

function _chemical(T, rho, x, p, c = _context(T, x, p))
    az = _az(rho * c.gamma, c)
    if length(x) == 1
        return [az.a + az.Z - 1.0]
    end
    ax = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        ax[i] = imag(_helmholtz(T, rho, xc, p)) / COMPLEX_STEP
    end
    weighted = sum(x[i] * ax[i] for i in eachindex(x))
    return [az.a + az.Z - 1.0 + ax[i] - weighted for i in eachindex(x)]
end

_pressure_eta(eta, c) = (R * c.T / c.gamma) * eta * _az(eta, c).Z

function _slope(eta, c)
    z = _az(complex(eta, COMPLEX_STEP), c).Z
    return (R * c.T / c.gamma) *
           (real(z) + eta * imag(z) / COMPLEX_STEP)
end

const ETA_GRID = sort!(unique!(vcat(
    [0.0],
    collect(exp.(range(log(1.0e-14), log(0.02), length = 95))),
    collect(range(0.02, ETA_MAX * (1.0 - 1.0e-10), length = 481))
)))

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ErrorException("internal root bracket does not change sign"))
    for iteration in 1:100
        mid = (a + b) / 2.0
        fm = f(mid)
        if fm == 0.0 || b - a <= 4.0e-15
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

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    u = b - ratio * (b - a)
    v = a + ratio * (b - a)
    fu, fv = f(u), f(v)
    for iteration in 1:48
        if fu < fv
            b = v
            v = u
            fv = fu
            u = b - ratio * (b - a)
            fu = f(u)
        else
            a = u
            u = v
            fu = fv
            v = a + ratio * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

# Split the isotherm at spinodals before solving for pressure. A local minimum
# search additionally resolves narrow negative-slope pockets near criticality.
function _topology(c)
    slopes = [_slope(e, c) for e in ETA_GRID]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite pressure derivative in density search"))
    spin = Float64[]
    for i in 1:(length(ETA_GRID) - 1)
        a, b = ETA_GRID[i], ETA_GRID[i + 1]
        sa, sb = slopes[i], slopes[i + 1]
        if sa == 0.0
            push!(spin, a)
        elseif sb == 0.0
            push!(spin, b)
        elseif signbit(sa) != signbit(sb)
            push!(spin, _bisect_zero(e -> _slope(e, c), a, b))
        end
    end
    for i in 2:(length(ETA_GRID) - 1)
        if slopes[i] > 0.0 &&
           slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            a, b = ETA_GRID[i - 1], ETA_GRID[i + 1]
            em, sm = _golden_minimum(e -> _slope(e, c), a, b)
            if sm < 0.0
                push!(spin, _bisect_zero(e -> _slope(e, c), a, em))
                push!(spin, _bisect_zero(e -> _slope(e, c), em, b))
            end
        end
    end
    sort!(spin)
    edges = [0.0]
    for e in spin
        if e > edges[end] + 2.0e-13 && e < ETA_GRID[end] - 2.0e-13
            push!(edges, e)
        end
    end
    push!(edges, ETA_GRID[end])
    branches = NamedTuple[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        if _slope((lo + hi) / 2.0, c) > 0.0
            plo = _pressure_eta(lo, c)
            phi = _pressure_eta(hi, c)
            if isfinite(plo) && isfinite(phi) && phi >= plo
                push!(branches, (lo = lo, hi = hi, plo = plo, phi = phi))
            end
        end
    end
    return branches
end

function _root_eta(P, c, branch)
    lo, hi = branch.lo, branch.hi
    tolerance = max(1.0e-7, 3.0e-11 * P)
    flo = branch.plo - P
    fhi = branch.phi - P
    abs(flo) <= tolerance && return lo
    abs(fhi) <= tolerance && return hi
    u = clamp(P * c.gamma / (R * c.T), lo, hi)
    if u <= lo || u >= hi
        u = (lo + hi) / 2.0
    end
    best = u
    best_error = Inf
    for iteration in 1:100
        f = _pressure_eta(u, c) - P
        if abs(f) < best_error
            best = u
            best_error = abs(f)
        end
        abs(f) <= tolerance && return u
        if f > 0.0
            hi = u
        else
            lo = u
        end
        hi - lo <= 8.0 * eps(Float64) * max(abs(lo), abs(hi), 1.0e-15) &&
            return best
        slope = _slope(u, c)
        trial = slope > 0.0 ? u - f / slope : NaN
        if !isfinite(trial) || trial <= lo || trial >= hi || trial == u
            trial = (lo + hi) / 2.0
        end
        u = trial
    end
    return best
end

function _roots(P, c, branches = _topology(c))
    roots = Float64[]
    tolerance = max(1.0e-8, 1.0e-11 * P)
    for branch in branches
        if P >= branch.plo - tolerance && P <= branch.phi + tolerance
            eta = _root_eta(P, c, branch)
            if eta > 0.0 && eta < ETA_MAX
                residual = abs(_pressure_eta(eta, c) - P)
                if residual <= max(1.0e-3, 1.0e-8 * P)
                    if isempty(roots) || abs(eta - roots[end]) > 2.0e-13
                        push!(roots, eta)
                    end
                end
            end
        end
    end
    return roots
end

function _gibbs_at_pressure(eta, P, c)
    Z = P * c.gamma / (eta * R * c.T)
    return _az(eta, c).a + Z - 1.0 - log(Z)
end

function _state_failure(n, message)
    return (rho_mol_m3 = NaN, rho_kg_m3 = NaN, Z = NaN,
            Ares_J_mol = NaN, Hres_J_mol = NaN, Sres_J_mol_K = NaN,
            Sres_PT_J_mol_K = NaN, Gres_J_mol = NaN,
            lnphi = fill(NaN, n), converged = false, message = message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT equation at a specified molar density.
Zero density is permitted. A negative computed pressure is returned as an EOS
value; `converged` indicates successful evaluation, not phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(p.m))
    c = _context(T, xv, p)
    eta = rho * c.gamma
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    az = _az(eta, c)
    P = rho * R * T * az.Z
    A = R * T * az.a
    return (P_Pa = P, Z = az.Z, Ares_J_mol = A,
            eta = eta, converged = all(isfinite, (P, az.Z, A)))
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable". The latter minimizes Gibbs energy among density roots
at the supplied composition; it is not a multicomponent flash calculation.

`Sres_J_mol_K` uses the ideal gas at the same T and density, matching the supplied
public reference table. `Sres_PT_J_mol_K` uses the same T and pressure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(p.m))
    masses = _masses(molar_mass_g_mol, length(p.m))
    phase isa AbstractString || phase isa Symbol ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xv, p)
    roots = _roots(P, c)
    isempty(roots) && return _state_failure(length(xv),
        "No mechanically stable pressure root was resolved below close packing.")
    eta = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        values = [_gibbs_at_pressure(e, P, c) for e in roots]
        roots[argmin(values)]
    end
    rho = eta / c.gamma
    az = _az(eta, c)
    # The target-pressure expression avoids loss of relative accuracy in Z for
    # low-pressure liquids, where the EOS sums large cancelling contributions.
    Z = P / (rho * R * T)
    mu = _chemical(T, rho, xv, p, c)
    lnphi = mu .- log(Z)
    h = COMPLEX_STEP * T
    aT = imag(_helmholtz(complex(T, h), rho, xv, p)) / h
    A = R * T * az.a
    H = R * T * (-T * aT + Z - 1.0)
    S = R * (-T * aT - az.a)
    Spt = S + R * log(Z)
    G = R * T * (az.a + Z - 1.0 - log(Z))
    pressure_residual = _pressure_eta(eta, c) - P
    valid = all(isfinite, (rho, Z, A, H, S, Spt, G)) &&
            all(isfinite, lnphi) &&
            abs(pressure_residual) <= max(1.0e-3, 1.0e-8 * P)
    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho * sum(xv .* masses) / 1000.0,
        Z = Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        Sres_PT_J_mol_K = Spt,
        Gres_J_mol = G,
        lnphi = lnphi,
        eta = eta,
        pressure_residual_Pa = pressure_residual,
        dP_drho_T = _slope(eta, c) * c.gamma,
        density_root_count = length(roots),
        converged = valid,
        message = valid ? "converged" : "nonfinite property or pressure residual"
    )
end

function _bubble_failure(n, message)
    return (P_Pa = NaN, y_vapor = fill(NaN, n),
            rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
            fugacity_log_residual = Inf, converged = false, message = message)
end

function _bubble_output(P, y, rhoL, rhoV, residual, iterations)
    good = all(isfinite, (P, rhoL, rhoV, residual)) && all(isfinite, y) &&
           P > 0.0 && rhoV > 0.0 && rhoL > rhoV * (1.0 + 1.0e-5) &&
           residual < 2.0e-7
    return (P_Pa = P, y_vapor = y ./ sum(y),
            rho_liquid_mol_m3 = rhoL, rho_vapor_mol_m3 = rhoV,
            fugacity_log_residual = residual, iterations = iterations,
            converged = good,
            message = good ? "converged" : "unresolved or coalescing phases")
end

function _pure_bubble(T, x, p, c, branches)
    length(branches) >= 2 ||
        return _bubble_failure(length(x), "No distinct liquid and vapor branches.")
    lower = max(0.0, branches[end].plo, branches[1].plo)
    upper = min(branches[end].phi, branches[1].phi)
    isfinite(upper) && upper > lower && upper > 0.0 ||
        return _bubble_failure(length(x), "No positive coexistence pressure interval.")

    function difference(logP)
        P = exp(logP)
        roots = _roots(P, c, branches)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        return (_gibbs_at_pressure(el, P, c) -
                _gibbs_at_pressure(ev, P, c), ev, el)
    end

    hi = log(upper - (upper - lower) * 1.0e-9)
    plo = lower > 0.0 ? lower + (upper - lower) * 1.0e-9 :
          max(1.0e-100, upper * 1.0e-12)
    lo = log(plo)
    dh = difference(hi)
    dl = difference(lo)
    if dh === nothing || dl === nothing
        return _bubble_failure(length(x), "Coexistence endpoints could not be resolved.")
    end
    if lower == 0.0
        for iteration in 1:40
            signbit(dl[1]) != signbit(dh[1]) && break
            lo -= log(10000.0)
            lo < -650.0 && break
            next = difference(lo)
            next === nothing && break
            dl = next
        end
    end
    if signbit(dl[1]) == signbit(dh[1]) && dl[1] != 0.0 && dh[1] != 0.0
        return _bubble_failure(length(x), "No saturation fugacity bracket was found.")
    end
    for iteration in 1:100
        mid = (lo + hi) / 2.0
        dm = difference(mid)
        dm === nothing &&
            return _bubble_failure(length(x), "Lost a coexistence branch.")
        if abs(dm[1]) < 1.0e-10 || hi - lo < 1.0e-11
            return _bubble_output(exp(mid), copy(x), dm[3] / c.gamma,
                                  dm[2] / c.gamma, abs(dm[1]), iteration)
        end
        if signbit(dm[1]) == signbit(dl[1])
            lo = mid
            dl = dm
        else
            hi = mid
        end
    end
    return _bubble_failure(length(x), "Saturation iteration limit reached.")
end

function _logsum(a, b)
    q = max(a, b)
    return q + log(exp(a - q) + exp(b - q))
end

function _binary_composition(t)
    if t >= 0.0
        e = exp(-t)
        l = log1p(e)
        return ([1.0 / (1.0 + e), e / (1.0 + e)], [-l, -t - l])
    else
        e = exp(t)
        l = log1p(e)
        return ([e / (1.0 + e), 1.0 / (1.0 + e)], [t - l, -l])
    end
end

# Unknowns are log pressure and log(y1/y2). The residuals are logarithms of
# the two liquid/vapor component fugacity ratios.
function _bubble_residual(v, T, x, p, cL, branchesL)
    all(isfinite, v) || return nothing
    abs(v[1]) < 650.0 && abs(v[2]) < 650.0 || return nothing
    P = exp(v[1])
    rootsL = _roots(P, cL, branchesL)
    isempty(rootsL) && return nothing
    etaL = last(rootsL)
    rhoL = etaL / cL.gamma

    y, logy = _binary_composition(v[2])
    cV = _context(T, y, p)
    rootsV = _roots(P, cV)
    isempty(rootsV) && return nothing
    etaV = first(rootsV)
    rhoV = etaV / cV.gamma
    rhoL > rhoV * (1.0 + 2.0e-6) || return nothing

    muL = _chemical(T, rhoL, x, p, cL)
    muV = _chemical(T, rhoV, y, p, cV)
    # At equal T and P, log(phiL/phiV) = muL-muV+log(rhoL/rhoV).
    logrho = log(rhoL / rhoV)
    F = [log(x[i]) - logy[i] + muL[i] - muV[i] + logrho for i in 1:2]
    all(isfinite, F) || return nothing
    return (F = F, P = P, y = y, logy = logy, rhoL = rhoL, rhoV = rhoV)
end

_merit(r) = max(abs(r.F[1]), abs(r.F[2]))

function _bubble_newton(seed, T, x, p, cL, branchesL)
    v = [seed[1], seed[2]]
    current = _bubble_residual(v, T, x, p, cL, branchesL)
    current === nothing && return nothing

    for iteration in 1:48
        merit = _merit(current)
        if merit < 2.0e-8
            answer = _bubble_output(current.P, current.y, current.rhoL,
                                    current.rhoV, merit, iteration)
            answer.converged && return answer
            return nothing
        end

        columns = Vector{Vector{Float64}}()
        jacobian_ok = true
        for j in 1:2
            h = 2.0e-5
            vp = copy(v)
            vp[j] += h
            rp = _bubble_residual(vp, T, x, p, cL, branchesL)
            if rp === nothing
                vp[j] = v[j] - h
                rp = _bubble_residual(vp, T, x, p, cL, branchesL)
                h = -h
            end
            if rp === nothing
                jacobian_ok = false
                break
            end
            push!(columns, (rp.F .- current.F) ./ h)
        end

        directions = Tuple{Float64,Float64}[]
        if jacobian_ok
            a, c = columns[1]
            b, d = columns[2]
            determinant = a * d - b * c
            if isfinite(determinant) &&
               abs(determinant) > 1.0e-13 * max(1.0, abs(a * d), abs(b * c))
                f1, f2 = current.F
                push!(directions, ((-d * f1 + b * f2) / determinant,
                                   (c * f1 - a * f2) / determinant))
            end
        end
        # A successive-substitution direction is useful when the Newton
        # matrix is poorly conditioned or its direction leaves a phase branch.
        sumlog = _logsum(current.logy[1] + current.F[1],
                         current.logy[2] + current.F[2])
        push!(directions, (sumlog, current.F[1] - current.F[2]))

        accepted = false
        for direction in directions
            d1, d2 = direction
            scale = max(1.0, abs(d1) / 2.0, abs(d2) / 4.0)
            d1 /= scale
            d2 /= scale
            step = 1.0
            for backtrack in 1:15
                trial = [v[1] + step * d1, v[2] + step * d2]
                candidate = _bubble_residual(trial, T, x, p, cL, branchesL)
                if candidate !== nothing &&
                   _merit(candidate) < merit * (1.0 - 1.0e-4 * step)
                    v = trial
                    current = candidate
                    accepted = true
                    break
                end
                step *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal liquid/vapor fugacity equality. Endpoint compositions
and one-component input use a pure saturation calculation. Returned phases must
have distinct densities and positive compressibility slopes. Failure to locate
a nontrivial solution returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _model(m, sigma_A, epsilon_K, kij)
    x = _composition(x_liquid, length(p.m))
    _masses(molar_mass_g_mol, length(p.m))
    cL = _context(T, x, p)
    branchesL = _topology(cL)
    isempty(branchesL) &&
        return _bubble_failure(length(x), "No mechanically stable liquid branch.")
    if length(x) == 1 || any(v -> v == 0.0, x)
        return _pure_bubble(T, x, p, cL, branchesL)
    end

    lastbranch = last(branchesL)
    pressure_scale = R * T / cL.gamma
    base = max(1.0, max(0.0, lastbranch.plo) * 1.02 + 1.0)
    probes = [base, max(base, 1.0e5), max(base, 1.0e6)]
    for eta in (0.18, 0.30, 0.42, 0.55)
        P = _pressure_eta(eta, cL)
        if isfinite(P) && P > 0.0 && _slope(eta, cL) > 0.0
            push!(probes, P)
        end
    end
    push!(probes, max(base, 0.02 * pressure_scale))

    seeds = Tuple{Float64,Float64}[]
    for P in probes
        roots = _roots(P, cL, branchesL)
        isempty(roots) && continue
        rho = last(roots) / cL.gamma
        mu = _chemical(T, rho, x, p, cL)
        # Liquid component fugacity with an ideal incipient vapor provides
        # parameter-based pressure/composition guesses, including Henry limits.
        logf = [log(x[i]) + mu[i] + log(rho * R * T) for i in 1:2]
        all(isfinite, logf) || continue
        lp = _logsum(logf[1], logf[2])
        t = logf[1] - logf[2]
        minP = max(1.0e-100, max(0.0, lastbranch.plo) * (1.0 + 1.0e-7))
        maxP = lastbranch.phi * (1.0 - 1.0e-8)
        maxP > minP || continue
        for (dp, dt) in ((0.0, 0.0), (-1.2, 0.0), (1.2, 0.0),
                         (0.0, -2.0), (0.0, 2.0))
            seed = (clamp(lp + dp, log(minP), log(maxP)),
                    clamp(t + dt, -600.0, 600.0))
            if !any(s -> abs(s[1] - seed[1]) < 0.03 &&
                         abs(s[2] - seed[2]) < 0.03, seeds)
                push!(seeds, seed)
            end
        end
    end
    for seed in seeds
        answer = _bubble_newton(seed, T, x, p, cL, branchesL)
        answer !== nothing && return answer
    end
    return _bubble_failure(length(x),
        "No distinct binary bubble point converged; the temperature may be " *
        "outside the coexistence region or the numerical search may have failed.")
end

end