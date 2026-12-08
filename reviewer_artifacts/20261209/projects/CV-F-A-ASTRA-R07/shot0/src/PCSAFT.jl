module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)
const DIFFERENTIATION_STEP = 1e-20

# Gross and Sadowski (2001), Table 1. Each row contains orders 0, 1, 2
# of the chain-length interpolation, for one packing-fraction power.
const ACOEF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const BCOEF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, label)
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _positive_vector(values, n, label)
    length(values) == n ||
        throw(ArgumentError("$label must have length $n"))
    result = Float64.(collect(values))
    all(v -> isfinite(v) && v > 0, result) ||
        throw(ArgumentError("$label entries must be finite and positive"))
    return result
end

function _parameters(m, sigma, epsilon, kij)
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    mm = _positive_vector(m, n, "m")
    ss = _positive_vector(sigma, n, "sigma_A")
    ee = _positive_vector(epsilon, n, "epsilon_K")
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an $n by $n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return Parameters(mm, ss, ee, kk)
end

function _composition(x, n)
    length(x) == n ||
        throw(ArgumentError("composition must have length $n"))
    xx = Float64.(collect(x))
    all(v -> isfinite(v) && v >= 0, xx) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    total = sum(xx)
    total > 0 && abs(total - 1) <= 1e-8 ||
        throw(ArgumentError("composition must sum to one within 1e-8"))
    return xx ./ total
end

# This routine intentionally accepts complex T or unnormalized complex
# composition perturbations. Public input validation is kept outside it.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k -> sum(x[i] * p.m[i] * d[i]^(k - 1)
                              for i in 1:n), 4)
    m0, m1, m2, m3 = moments
    mbar = m0
    packing_volume = (pi / 6) * NUMBER_DENSITY_FACTOR * m3
    bshape = m1 * m2 / (m0 * m3)
    cshape = m2^3 / (m0 * m3^2)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    aa = ntuple(i -> ACOEF[i][1] + f1 * ACOEF[i][2] +
                    f2 * ACOEF[i][3], 7)
    bb = ntuple(i -> BCOEF[i][1] + f1 * BCOEF[i][2] +
                    f2 * BCOEF[i][3], 7)
    s1 = zero(mbar / T)
    s2 = zero(mbar / T)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) *
              (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end
    return (T=T, x=x, m=p.m, d=d, mbar=mbar, m2=m2, m3=m3,
            pack=packing_volume, bshape=bshape, cshape=cshape,
            aa=aa, bb=bb, s1=s1, s2=s2)
end

# Reduced molar residual Helmholtz energy and analytic pressure.
# Moment ratios remove the removable density singularities in Eq. A.6.
function _point(eta, c)
    w = 1 - eta
    b = c.bshape
    qshape = c.cshape
    ahs = 3 * b * eta / w + qshape * eta / w^2 +
          (qshape - 1) * log1p(-eta)
    zhs = eta / w + 3 * b * eta / w^2 +
          qshape * eta^2 * (3 - eta) / w^3

    zeta2 = eta * c.m2 / c.m3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        q = c.d[i] / 2
        gm1 = eta / w + 3 * q * zeta2 / w^2 +
              2 * q^2 * zeta2^2 / w^3
        g = 1 + gm1
        rhodg = eta / w^2 +
                q * (3 * zeta2 / w^2 + 6 * zeta2 * eta / w^3) +
                q^2 * (4 * zeta2^2 / w^3 +
                       6 * zeta2^2 * eta / w^4)
        chain_weight = c.x[i] * (c.m[i] - 1)
        ahc -= chain_weight * log1p(gm1)
        zhc -= chain_weight * rhodg / g
    end

    i1 = c.aa[7]
    i2 = c.bb[7]
    j1 = 7 * c.aa[7]
    j2 = 7 * c.bb[7]
    for j in 6:-1:1
        i1 = i1 * eta + c.aa[j]
        i2 = i2 * eta + c.bb[j]
        j1 = j1 * eta + j * c.aa[j]
        j2 = j2 * eta + j * c.bb[j]
    end

    f = (8 * eta - 2 * eta^2) / w^4
    g = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (w * (2 - eta))^2
    c1 = inv(1 + c.mbar * f + (1 - c.mbar) * g)
    c2 = -c1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / w^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (w * (2 - eta))^3
    )

    rho = eta / c.pack
    number_density = rho * NUMBER_DENSITY_FACTOR
    adisp = -pi * number_density *
            (2 * i1 * c.s1 + c.mbar * c1 * i2 * c.s2)
    zdisp = -pi * number_density *
            (2 * j1 * c.s1 +
             c.mbar * (c1 * j2 + c2 * eta * i2) * c.s2)
    z = 1 + zhc + zdisp
    return (a=ahc + adisp, Z=z, P=rho * R * c.T * z, rho=rho)
end

function _eos(T, rho, x, p)
    c = _prepare(T, x, p)
    return _point(rho * c.pack, c)
end

# Differentiating the complete Helmholtz expression includes both the
# explicit chain-composition derivative and the contact-value derivative.
function _chemical(T, rho, x, p)
    value = _eos(T, rho, x, p)
    ax = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, DIFFERENTIATION_STEP)
        ax[i] = imag(_eos(T, rho, xc, p).a) / DIFFERENTIATION_STEP
    end
    correction = sum(x[i] * ax[i] for i in eachindex(x))
    mu = [value.a + value.Z - 1 + ax[i] - correction
          for i in eachindex(x)]
    return value, mu
end

_slope(eta, c) =
    imag(_point(complex(eta, DIFFERENTIATION_STEP), c).P) /
    DIFFERENTIATION_STEP

function _stationary_root(a, b, c)
    fa = _slope(a, c)
    fa == 0 && return a
    _slope(b, c) == 0 && return b
    for iteration in 1:70
        mid = (a + b) / 2
        fm = _slope(mid, c)
        if fm == 0 || b - a < 2e-14
            return mid
        end
        if (fa < 0) == (fm < 0)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return (a + b) / 2
end

# Refine sampled slope extrema to detect narrow loops near a critical point.
function _slope_extremum(a, b, c, sense)
    ratio = (sqrt(5.0) - 1) / 2
    u = b - ratio * (b - a)
    v = a + ratio * (b - a)
    fu = sense * _slope(u, c)
    fv = sense * _slope(v, c)
    for iteration in 1:42
        if fu < fv
            b = v
            v = u
            fv = fu
            u = b - ratio * (b - a)
            fu = sense * _slope(u, c)
        else
            a = u
            u = v
            fu = fv
            v = a + ratio * (b - a)
            fv = sense * _slope(v, c)
        end
    end
    return (a + b) / 2
end

# Enumerate mechanically stable monotone portions of an isotherm.
function _branches(c)
    nodes = sort!(unique(vcat(
        [0.0],
        exp.(collect(range(log(1e-12), log(0.02); length=56))),
        collect(range(0.0005, ETA_MAX; length=640))
    )))
    slopes = [_slope(e, c) for e in nodes]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite EOS encountered during density search"))
    extra = Float64[]
    for i in 2:(length(nodes) - 1)
        if slopes[i] > 0 && slopes[i] < slopes[i - 1] &&
           slopes[i] < slopes[i + 1]
            q = _slope_extremum(nodes[i - 1], nodes[i + 1], c, 1)
            _slope(q, c) < 0 && push!(extra, q)
        elseif slopes[i] < 0 && slopes[i] > slopes[i - 1] &&
               slopes[i] > slopes[i + 1]
            q = _slope_extremum(nodes[i - 1], nodes[i + 1], c, -1)
            _slope(q, c) > 0 && push!(extra, q)
        end
    end
    if !isempty(extra)
        nodes = sort!(unique(vcat(nodes, extra)))
        slopes = [_slope(e, c) for e in nodes]
    end

    cuts = Float64[0.0]
    for i in 1:(length(nodes) - 1)
        if slopes[i] == 0 && nodes[i] > 0
            push!(cuts, nodes[i])
        end
        if (slopes[i] < 0) != (slopes[i + 1] < 0)
            push!(cuts, _stationary_root(nodes[i], nodes[i + 1], c))
        end
    end
    push!(cuts, ETA_MAX)
    sort!(cuts)
    unique!(cuts)
    result = Tuple{Float64,Float64}[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        hi > lo && _slope((lo + hi) / 2, c) > 0 &&
            push!(result, (lo, hi))
    end
    return result
end

function _root_on_branch(P, c, branch)
    lo, hi = branch
    flo = _point(lo, c).P - P
    fhi = _point(hi, c).P - P
    if !isfinite(flo) || !isfinite(fhi) || flo > 0 || fhi < 0
        return nothing
    end
    flo == 0 && return lo
    fhi == 0 && return hi

    ideal = P * c.pack / (R * c.T)
    q = lo < ideal < hi ? ideal : (lo + hi) / 2
    best = q
    best_error = Inf
    for iteration in 1:100
        residual = _point(q, c).P - P
        error = abs(residual)
        if error < best_error
            best, best_error = q, error
        end
        error <= 2e-11 * max(P, 1.0) && return q
        if residual < 0
            lo = q
        else
            hi = q
        end
        derivative = _slope(q, c)
        candidate = q - residual / derivative
        if !(isfinite(candidate) && lo < candidate < hi)
            candidate = (lo + hi) / 2
        end
        if candidate == q || candidate == lo || candidate == hi
            break
        end
        q = candidate
    end
    return best_error <= max(1e-5, 1e-8 * P) ? best : nothing
end

function _density_roots(P, c, branches)
    roots = Float64[]
    for branch in branches
        eta = _root_on_branch(P, c, branch)
        if eta !== nothing && eta > 0
            if isempty(roots) || abs(eta - roots[end]) > 1e-10 * eta
                push!(roots, eta)
            end
        end
    end
    return sort!(roots)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Ures_J_mol=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), pressure_residual=Inf,
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are SI
except sigma_A in angstrom. Z is the total compressibility factor. Zero density
is supported as the ideal-gas limit. A negative calculated pressure is allowed.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _prepare(T, xx, p)
    eta = rho * c.pack
    0 <= eta < ETA_MAX ||
        throw(ArgumentError("density exceeds the supported packing-fraction domain"))
    value = _point(eta, c)
    ares = R * T * value.a
    ok = all(isfinite, (value.P, value.Z, ares))
    return (P_Pa=value.P, Z=value.Z, Ares_J_mol=ares,
            converged=ok, packing_fraction=eta)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable"; stable minimizes Gibbs energy among density roots at
the specified composition and is not a mixture flash.

Sres_J_mol_K uses the fixed-T,density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K additionally includes R*log(Z), as in Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xx = _composition(x, n)
    masses = _positive_vector(molar_mass_g_mol, n, "molar_mass_g_mol")
    phase_name = lowercase(string(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, xx, p)
    roots = _density_roots(P, c, _branches(c))
    isempty(roots) && return _state_failure(n, "no stable density root found")
    index = 1
    if phase_name == "liquid"
        index = length(roots)
    elseif phase_name == "stable"
        gibbs = [begin
            v = _point(eta, c)
            v.a + v.Z - 1 - log(v.Z)
        end for eta in roots]
        index = argmin(gibbs)
    end
    eta = roots[index]
    rho = eta / c.pack
    value, mu = _chemical(T, rho, xx, p)
    value.Z > 0 ||
        return _state_failure(n, "selected root has nonpositive Z")
    lnphi = mu .- log(value.Z)
    tc = complex(T, DIFFERENTIATION_STEP)
    at = imag(_eos(tc, rho, xx, p).a) / DIFFERENTIATION_STEP

    ares = R * T * value.a
    ures = -R * T^2 * at
    hres = ures + R * T * (value.Z - 1)
    sres = -R * (value.a + T * at)
    sres_tp = sres + R * log(value.Z)
    gres = R * T * (value.a + value.Z - 1 - log(value.Z))
    residual = abs(value.P - P) / P
    ok = all(isfinite, (rho, value.Z, ares, ures, hres, sres, sres_tp, gres)) &&
         all(isfinite, lnphi) &&
         abs(value.P - P) <= max(1e-5, 1e-8 * P) &&
         _slope(eta, c) > 0
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* masses) / 1000,
            Z=value.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres_tp,
            Ures_J_mol=ures, Gres_J_mol=gres,
            lnphi=lnphi, pressure_residual=residual,
            packing_fraction=eta, density_root_count=length(roots),
            converged=ok,
            message=ok ? "converged" : "state verification failed")
end

_logsum(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

function _logistic_pair(v)
    q = exp(-abs(v))
    if v >= 0
        return [1 / (1 + q), q / (1 + q)]
    else
        return [q / (1 + q), 1 / (1 + q)]
    end
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, iterations=0,
            fugacity_residual=Inf, message=message)
end

function _bubble_success(ev, iterations)
    return (P_Pa=ev.P_Pa, y_vapor=copy(ev.y_vapor),
            rho_liquid_mol_m3=ev.rho_liquid_mol_m3,
            rho_vapor_mol_m3=ev.rho_vapor_mol_m3,
            converged=true, iterations=iterations,
            fugacity_residual=maximum(abs, ev.r),
            message="distinct liquid and vapor phases converged")
end

# u = (log pressure, log(y1/y2)). Roots are restricted to the outer
# mechanically stable branches, preventing a phase label from silently
# changing to the other phase when a branch ceases to exist.
function _bubble_eval(u, T, x, p, cl, liquid_branch)
    if !all(isfinite, u) || abs(u[1]) > 700 || abs(u[2]) > 700
        return nothing
    end
    P = exp(u[1])
    y = _logistic_pair(u[2])
    etal = _root_on_branch(P, cl, liquid_branch)
    etal === nothing && return nothing

    cv = _prepare(T, y, p)
    vb = _branches(cv)
    isempty(vb) && return nothing
    etav = _root_on_branch(P, cv, first(vb))
    etav === nothing && return nothing
    rhol = etal / cl.pack
    rhov = etav / cv.pack
    if !(isfinite(rhol) && isfinite(rhov) &&
         rhov > 0 && rhol > rhov * (1 + 1e-6))
        return nothing
    end
    _slope(etal, cl) > 0 && _slope(etav, cv) > 0 || return nothing

    vl, mul = _chemical(T, rhol, x, p)
    vv, muv = _chemical(T, rhov, y, p)
    if abs(vl.P - P) > max(1e-5, 1e-8 * P) ||
       abs(vv.P - P) > max(1e-5, 1e-8 * P)
        return nothing
    end
    # Equality of log fugacity; the common RT cancels.
    residual = ntuple(i -> log(x[i]) + mul[i] + log(rhol) -
                            log(y[i]) - muv[i] - log(rhov), 2)
    all(isfinite, residual) || return nothing
    return (r=residual, P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rhol, rho_vapor_mol_m3=rhov)
end

function _bubble_column(u, column, ev, T, x, p, cl, branch)
    h = 1e-4
    up = copy(u)
    um = copy(u)
    up[column] += h
    um[column] -= h
    ep = _bubble_eval(up, T, x, p, cl, branch)
    em = _bubble_eval(um, T, x, p, cl, branch)
    if ep !== nothing && em !== nothing
        return ((ep.r[1] - em.r[1]) / (2 * h),
                (ep.r[2] - em.r[2]) / (2 * h))
    elseif ep !== nothing
        return ((ep.r[1] - ev.r[1]) / h,
                (ep.r[2] - ev.r[2]) / h)
    elseif em !== nothing
        return ((ev.r[1] - em.r[1]) / h,
                (ev.r[2] - em.r[2]) / h)
    end
    return nothing
end

function _bubble_step(u, ev, direction, T, x, p, cl, branch)
    dp, dv = direction
    all(isfinite, (dp, dv)) || return nothing
    scale = max(1.0, abs(dp) / 1.2, abs(dv) / 3.0)
    dp /= scale
    dv /= scale
    merit = sum(abs2, ev.r)
    alpha = 1.0
    for iteration in 1:18
        candidate = [u[1] + alpha * dp, u[2] + alpha * dv]
        trial = _bubble_eval(candidate, T, x, p, cl, branch)
        if trial !== nothing
            if sum(abs2, trial.r) < merit * (1 - 1e-4 * alpha) ||
               maximum(abs, trial.r) < 2e-9
                return (u=candidate, ev=trial)
            end
        end
        alpha /= 2
    end
    return nothing
end

function _bubble_newton(u0, T, x, p, cl, branch)
    u = copy(u0)
    ev = _bubble_eval(u, T, x, p, cl, branch)
    ev === nothing && return nothing
    for iteration in 1:65
        maximum(abs, ev.r) < 2e-9 &&
            return (ev=ev, iterations=iteration)

        first_column = _bubble_column(u, 1, ev, T, x, p, cl, branch)
        second_column = _bubble_column(u, 2, ev, T, x, p, cl, branch)
        step = nothing
        if first_column !== nothing && second_column !== nothing
            j11, j21 = first_column
            j12, j22 = second_column
            determinant = j11 * j22 - j12 * j21
            if isfinite(determinant) && abs(determinant) > 1e-12
                r1, r2 = ev.r
                direction = ((-r1 * j22 + j12 * r2) / determinant,
                             (j21 * r1 - j11 * r2) / determinant)
                step = _bubble_step(u, ev, direction, T, x, p, cl, branch)
            end
        end

        if step === nothing
            # Fugacity successive substitution supplies a second direction
            # if the finite-difference Newton matrix is ill-conditioned.
            r1, r2 = ev.r
            logsum = _logsum(log(ev.y_vapor[1]) + r1,
                             log(ev.y_vapor[2]) + r2)
            step = _bubble_step(u, ev, (logsum, r1 - r2),
                                T, x, p, cl, branch)
        end
        step === nothing && return nothing
        u, ev = step.u, step.ev
    end
    return nothing
end

function _pure_bubble_eval(logP, c, branches, x)
    P = exp(logP)
    etav = _root_on_branch(P, c, first(branches))
    etal = _root_on_branch(P, c, last(branches))
    (etav === nothing || etal === nothing) && return nothing
    etal > etav * (1 + 1e-6) || return nothing
    vl = _point(etal, c)
    vv = _point(etav, c)
    vl.Z > 0 && vv.Z > 0 || return nothing
    gl = vl.a + vl.Z - 1 - log(vl.Z)
    gv = vv.a + vv.Z - 1 - log(vv.Z)
    difference = gl - gv
    return (r=(difference, difference), P_Pa=P, y_vapor=copy(x),
            rho_liquid_mol_m3=etal / c.pack,
            rho_vapor_mol_m3=etav / c.pack)
end

# Binary composition endpoints reduce to pure-component saturation.
function _pure_bubble(c, branches, x)
    length(branches) >= 2 ||
        return _bubble_failure("no distinct pure-fluid coexistence branches")
    lower = max(0.0, _point(first(branches)[1], c).P,
                _point(last(branches)[1], c).P)
    upper = min(_point(first(branches)[2], c).P,
                _point(last(branches)[2], c).P)
    isfinite(upper) && upper > lower ||
        return _bubble_failure("pure-fluid coexistence pressure interval is empty")
    span = upper - lower
    plow = lower > 0 ? lower + span * 1e-9 : max(1e-12, upper * 1e-13)
    phigh = upper - span * 1e-9
    plow < phigh ||
        return _bubble_failure("pure-fluid pressure interval is unresolved")

    previous = nothing
    previous_log = NaN
    for lp in range(log(plow), log(phigh); length=96)
        ev = _pure_bubble_eval(lp, c, branches, x)
        ev === nothing && continue
        abs(ev.r[1]) < 2e-9 && return _bubble_success(ev, 1)
        if previous !== nothing &&
           ((previous.r[1] < 0) != (ev.r[1] < 0))
            lo, hi = previous_log, lp
            flo = previous.r[1]
            for iteration in 1:100
                mid = (lo + hi) / 2
                trial = _pure_bubble_eval(mid, c, branches, x)
                trial === nothing &&
                    return _bubble_failure("pure-fluid saturation root was lost")
                abs(trial.r[1]) < 2e-9 &&
                    return _bubble_success(trial, iteration)
                if (trial.r[1] < 0) == (flo < 0)
                    lo = mid
                    flo = trial.r[1]
                else
                    hi = mid
                end
            end
            return _bubble_failure("pure-fluid fugacity equality did not converge")
        end
        previous, previous_log = ev, lp
    end
    return _bubble_failure("no pure-fluid saturation fugacity crossing found")
end

function _bubble_seed(T, x, p, c, eta)
    rho = eta / c.pack
    _, mu = _chemical(T, rho, x, p)
    logf1 = log(x[1]) + mu[1] + log(rho * R * T)
    logf2 = log(x[2]) + mu[2] + log(rho * R * T)
    logP = _logsum(logf1, logf2)
    v = logf1 - logf2
    return (logP, v)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary liquid-vapor equilibrium from explicit parameters.
Returns pressure, normalized vapor composition, both molar densities, and
convergence status. Pure composition endpoints are supported. Failure to locate
distinct phases returns converged=false and NaN outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    x = _composition(x_liquid, 2)
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")
    cl = _prepare(T, x, p)
    branches = _branches(cl)
    isempty(branches) &&
        return _bubble_failure("no mechanically stable liquid branch found")
    if x[1] == 0 || x[2] == 0
        return _pure_bubble(cl, branches, x)
    end

    branch = last(branches)
    pminimum = max(0.0, _point(branch[1], cl).P)
    minimum_trial = max(1e-8, pminimum + max(1e-4, pminimum * 1e-7))
    logminimum = log(minimum_trial)
    pseed = max(1.0, pminimum + max(1.0, 0.02 * pminimum))
    eseed = _root_on_branch(pseed, cl, branch)
    if eseed === nothing
        eseed = (branch[1] + branch[2]) / 2
    end

    seeds = Tuple{Float64,Float64}[]
    for eta in (eseed, 0.35, 0.50)
        seed = _bubble_seed(T, x, p, cl, eta)
        all(isfinite, seed) && push!(seeds, seed)
    end
    isempty(seeds) &&
        return _bubble_failure("could not construct a finite bubble-point estimate")

    # Estimates follow from liquid chemical potentials; no species names,
    # critical-property correlations, or reference-case lookup is used.
    for (logP0, v0) in seeds
        for factor in (1.0, 0.5, 0.2, 2.0, 0.05, 5.0)
            initial = [max(logminimum, logP0 + log(factor)),
                       clamp(v0, -650.0, 650.0)]
            result = _bubble_newton(initial, T, x, p, cl, branch)
            result !== nothing &&
                return _bubble_success(result.ev, result.iterations)
        end
    end

    logP0, v0 = first(seeds)
    for v in (v0 - 1.5, v0 + 1.5, 0.0, 3.0, -3.0)
        for factor in (0.3, 1.0, 3.0)
            initial = [max(logminimum, logP0 + log(factor)),
                       clamp(v, -650.0, 650.0)]
            result = _bubble_newton(initial, T, x, p, cl, branch)
            result !== nothing &&
                return _bubble_success(result.ev, result.iterations)
        end
    end
    return _bubble_failure(
        "no distinct bubble point converged; the state may be outside the VLE region"
    )
end

end