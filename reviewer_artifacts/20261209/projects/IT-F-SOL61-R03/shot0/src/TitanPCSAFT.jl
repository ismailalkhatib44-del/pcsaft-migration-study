module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = 1.380649e-23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const C = pi / 6.0
const ETA_MAX = pi / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)
const CS_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const A_COEFF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)
const B_COEFF = (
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

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    w = Float64[Float64(t) for t in v]
    all(isfinite, w) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return w
end

function _positive(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    (isfinite(w) && w > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return w
end

function _inputs(T, x, m, sigma, epsilon, kij)
    tf = _positive(T, "temperature")
    xv = _vector(x, "composition")
    n = length(xv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    (length(mv) == n && length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("component vectors have inconsistent dimensions"))
    for (label, v) in (("m", mv), ("sigma_A", sv), ("epsilon_K", ev))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$label must be positive"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kv = Matrix{Float64}(kij)
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * (kv[i, j] + kv[j, i])
            kv[i, j] = k
            kv[j, i] = k
        end
    end
    return tf, xv, Parameters(mv, sv, ev, kv)
end

function _masses(mass, n)
    mv = _vector(mass, "molar_mass_g_mol")
    length(mv) == n ||
        throw(ArgumentError("molar masses have inconsistent dimensions"))
    all(t -> t > 0.0, mv) ||
        throw(ArgumentError("molar masses must be positive"))
    return mv
end

function _phase(phase)
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    s = lowercase(String(phase))
    s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return s
end

# This internal function deliberately permits unconstrained compositions.
# Composition differentiation holds all other x_j and molecular density fixed.
function _prepare(T, x, p::Parameters)
    nc = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:nc]
    mb = sum(x[i] * p.m[i] for i in 1:nc)
    s1 = sum(x[i] * p.m[i] * d[i] for i in 1:nc)
    s2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:nc)
    s3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:nc)
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    ai = [r[1] + f1 * r[2] + f2 * r[3] for r in A_COEFF]
    bi = [r[1] + f1 * r[2] + f2 * r[3] for r in B_COEFF]
    w1 = zero(T + mb)
    w2 = zero(T + mb)
    for i in 1:nc, j in 1:nc
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        q = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        et = eij / T
        w1 += q * et
        w2 += q * et^2
    end
    return (T=T, x=x, m=p.m, d=d, mb=mb, s0=mb,
            s1=s1, s2=s2, s3=s3, ai=ai, bi=bi, w1=w1, w2=w2)
end

# Generic real/complex algebra permits complex-step differentiation.
# The hard-sphere expression is rearranged to remove divisions by density.
function _at_eta(c, eta)
    u = 1.0 - eta
    n = eta / (C * c.s3)  # molecules / angstrom^3
    z2 = eta * c.s2 / c.s3
    q = c.s2^3 / (c.s0 * c.s3^2)
    b = c.s1 * c.s2 / (c.s0 * c.s3)

    ahs = 3.0 * b * eta / u + q * eta / u^2 +
          (q - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * b * eta / u^2 +
          q * eta^2 * (3.0 - eta) / u^3
    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * z2 / u^2 +
              2.0 * h^2 * z2^2 / u^3
        rdg = eta / u^2 +
              h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
              h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        weight = c.x[i] * (c.m[i] - 1.0)
        ahc -= weight * log1p(gm1)
        zhc -= weight * rdg / (1.0 + gm1)
    end

    i1 = zero(eta + c.mb)
    i2 = zero(eta + c.mb)
    j1 = zero(eta + c.mb)
    j2 = zero(eta + c.mb)
    for k in 7:-1:1
        i1 = i1 * eta + c.ai[k]
        i2 = i2 * eta + c.bi[k]
        j1 = j1 * eta + k * c.ai[k]
        j2 = j2 * eta + k * c.bi[k]
    end
    # j1 and j2 are derivatives of eta*I1 and eta*I2.
    c1 = inv(1.0 + c.mb * (8.0 * eta - 2.0 * eta^2) / u^4 +
             (1.0 - c.mb) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (u^2 * (2.0 - eta)^2))
    c2 = -c1^2 * (
        c.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c.mb) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3)
    )
    adisp = -2.0 * pi * n * i1 * c.w1 -
            pi * n * c.mb * c1 * i2 * c.w2
    zdisp = -2.0 * pi * n * j1 * c.w1 -
            pi * n * c.mb * (c1 * j2 + c2 * eta * i2) * c.w2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

_rho(c, eta) = eta / (C * c.s3 * NUMBER_DENSITY_FACTOR)

function _pressure(c, eta)
    e = _at_eta(c, eta)
    return R * c.T * _rho(c, eta) * e.Z
end

function _slope(c, eta)
    return imag(_pressure(c, complex(eta, CS_STEP))) / CS_STEP
end

function _check_eta(eta)
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
end

# Mixed logarithmic/uniform sampling locates pressure extrema before roots
# are solved. These values are numerical search coordinates, not EOS data.
const SCAN = sort!(unique(vcat(
    [0.0],
    exp.(range(log(1.0e-13), log(0.1), length=100)),
    collect(range(0.0, ETA_MAX, length=1001))
)))

function _bisect_slope(c, lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    for iteration in 1:80
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && return mid
        fm = _slope(c, mid)
        isfinite(fm) || error("nonfinite pressure derivative")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi, fhi = mid, fm
        end
        hi - lo <= 2.0e-14 * max(1.0, abs(mid)) && return 0.5 * (lo + hi)
    end
    return 0.5 * (lo + hi)
end

function _knots(c)
    knots = [0.0]
    previous = SCAN[1]
    sp = _slope(c, previous)
    isfinite(sp) || error("nonfinite pressure derivative")
    for index in 2:length(SCAN)
        current = SCAN[index]
        sc = _slope(c, current)
        isfinite(sc) || error("nonfinite pressure derivative")
        if sc == 0.0
            push!(knots, current)
        elseif sp != 0.0 && signbit(sc) != signbit(sp)
            push!(knots, _bisect_slope(c, previous, current, sp, sc))
        end
        previous, sp = current, sc
    end
    push!(knots, ETA_MAX)
    return sort!(unique(knots))
end

function _pressure_root(c, P, lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    guess = P / (R * c.T) * NUMBER_DENSITY_FACTOR * C * c.s3
    eta = lo < guess < hi ? guess : 0.5 * (lo + hi)
    tolerance = max(2.0e-11 * P, 8.0 * eps(P))
    for iteration in 1:160
        f = _pressure(c, eta) - P
        isfinite(f) || error("nonfinite pressure during density solution")
        abs(f) <= tolerance && return eta
        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi, fhi = eta, f
        end
        s = _slope(c, eta)
        trial = eta - f / s
        if !isfinite(trial) || !(lo < trial < hi)
            trial = 0.5 * (lo + hi)
        end
        trial == eta && break
        eta = trial
    end
    abs(_pressure(c, eta) - P) <= max(2.0e-8 * P, 32.0 * eps(P)) ||
        error("density solution failed its pressure residual check")
    return eta
end

function _roots(c, P, knots)
    candidates = Float64[]
    for i in 1:(length(knots) - 1)
        lo, hi = knots[i], knots[i + 1]
        flo, fhi = _pressure(c, lo) - P, _pressure(c, hi) - P
        (isfinite(flo) && isfinite(fhi)) ||
            error("nonfinite pressure on density search interval")
        flo == 0.0 && push!(candidates, lo)
        if flo != 0.0 && fhi != 0.0 && signbit(flo) != signbit(fhi)
            push!(candidates, _pressure_root(c, P, lo, hi, flo, fhi))
        end
        fhi == 0.0 && push!(candidates, hi)
    end
    sort!(candidates)
    stable = Float64[]
    for eta in candidates
        if eta > 0.0 && _slope(c, eta) > 0.0
            e = _at_eta(c, eta)
            if isfinite(e.a) && isfinite(e.Z) && e.Z > 0.0
                if isempty(stable) ||
                   abs(eta - stable[end]) >
                   1.0e-10 * max(abs(eta), abs(stable[end]), 1.0e-14)
                    push!(stable, eta)
                end
            end
        end
    end
    return stable
end

_gibbs(e) = e.a + (e.Z - 1.0) - log(e.Z)

function _select(c, roots, phase)
    isempty(roots) && error("no mechanically stable density root was found")
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    energies = [_gibbs(_at_eta(c, eta)) for eta in roots]
    return roots[argmin(energies)]
end

function _fugacity(T, rho, x, p, e)
    e.Z > 0.0 || error("fugacity requires positive compressibility")
    nc = length(x)
    n = rho * NUMBER_DENSITY_FACTOR
    ax = zeros(nc)
    for k in 1:nc
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, CS_STEP)
        cc = _prepare(T, xc, p)
        ec = _at_eta(cc, C * n * cc.s3)
        ax[k] = imag(ec.a) / CS_STEP
    end
    weighted = sum(x[k] * ax[k] for k in 1:nc)
    mu = [e.a + (e.Z - 1.0) + ax[k] - weighted for k in 1:nc]
    lnphi = [v - log(e.Z) for v in mu]
    all(isfinite, lnphi) || error("nonfinite fugacity coefficient")
    return (lnphi=lnphi, mu=mu)
end

function _temperature_derivative(T, rho, x, p)
    h = CS_STEP * max(T, 1.0)
    cc = _prepare(complex(T, h), x, p)
    eta = C * rho * NUMBER_DENSITY_FACTOR * cc.s3
    return imag(_at_eta(cc, eta).a) / h
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating EOS at fixed molar density. Zero density is
the ideal-gas limit. A negative calculated pressure is a mathematical EOS
value, not a claim of homogeneous-phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(T, xv, p)
    eta = C * rho * NUMBER_DENSITY_FACTOR * c.s3
    _check_eta(eta)
    e = _at_eta(c, eta)
    P = rho * R * T * e.Z
    A = R * T * e.a
    all(isfinite, (P, e.Z, A)) || error("nonfinite EOS result")
    return (P_Pa=P, Z=e.Z, Ares_J_mol=A, eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Vapor/liquid select the smallest/largest mechanically stable density.
Stable minimizes homogeneous residual Gibbs energy among density roots
at the supplied composition; it does not perform a mixture flash.

Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference,
matching the supplied public table. Sres_PT_J_mol_K additionally supplies
the same-temperature, same-pressure entropy departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T, xv, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _masses(molar_mass_g_mol, length(xv))
    ph = _phase(phase)
    c = _prepare(T, xv, p)
    roots = _roots(c, P, _knots(c))
    eta = _select(c, roots, ph)
    rho = _rho(c, eta)
    e = _at_eta(c, eta)
    fug = _fugacity(T, rho, xv, p, e)
    at = _temperature_derivative(T, rho, xv, p)
    A = R * T * e.a
    H = R * T * (-T * at + e.Z - 1.0)
    Sv = R * (-e.a - T * at)
    Spt = Sv + R * log(e.Z)
    all(isfinite, (rho, e.Z, A, H, Sv, Spt)) ||
        error("nonfinite homogeneous state result")
    return (
        T_K=T, P_Pa=P, rho_mol_m3=rho,
        rho_kg_m3=rho * sum(xv .* mass) / 1000.0,
        Z=e.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=Sv, Sres_PT_J_mol_K=Spt,
        Gres_J_mol=R * T * _gibbs(e),
        lnphi=fug.lnphi, mu_res_over_RT=fug.mu,
        eta=eta, phase=ph, converged=true
    )
end

# Bubble-point helpers use log pressure and logit vapor composition.
function _phase_data(T, P, x, p, c, knots, phase)
    roots = _roots(c, P, knots)
    isempty(roots) && return nothing
    eta = phase == "liquid" ? last(roots) : first(roots)
    rho = _rho(c, eta)
    e = _at_eta(c, eta)
    f = _fugacity(T, rho, x, p, e)
    return (rho=rho, eta=eta, e=e, lnphi=f.lnphi)
end

function _logistic(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    else
        z = exp(v)
        return z / (1.0 + z)
    end
end

_logit(y) = log(y) - log1p(-y)
_norm(r) = max(abs(r[1]), abs(r[2]))

function _equilibrium(T, P, x, y, p, cL, knotsL; liquid=nothing)
    (isfinite(P) && P > 0.0 && all(t -> 0.0 < t < 1.0, y)) ||
        return nothing
    L = liquid === nothing ?
        _phase_data(T, P, x, p, cL, knotsL, "liquid") : liquid
    L === nothing && return nothing
    cV = _prepare(T, y, p)
    V = _phase_data(T, P, y, p, cV, _knots(cV), "vapor")
    V === nothing && return nothing
    # Reject the identically satisfied, single-phase y=x solution.
    L.rho > V.rho * (1.0 + 1.0e-7) || return nothing
    r = (log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
         log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2])
    all(isfinite, r) || return nothing
    return (P=P, y=copy(y), L=L, V=V, r=r)
end

function _column(plus, minus, base, h)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                (plus.r[2] - minus.r[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.r[1] - base.r[1]) / h,
                (plus.r[2] - base.r[2]) / h)
    elseif minus !== nothing
        return ((base.r[1] - minus.r[1]) / h,
                (base.r[2] - minus.r[2]) / h)
    end
    return nothing
end

function _newton_bubble(T, x, p, cL, knotsL, P0, y0)
    (isfinite(P0) && P0 > 0.0 && 0.0 < y0 < 1.0) || return nothing
    u, v = log(P0), _logit(y0)
    h = 1.0e-4
    for iteration in 1:45
        y1 = _logistic(v)
        base = _equilibrium(T, exp(u), x, [y1, 1.0 - y1], p, cL, knotsL)
        base === nothing && return nothing
        _norm(base.r) <= 2.0e-9 && return base

        pp = _equilibrium(T, exp(u + h), x, base.y, p, cL, knotsL)
        pm = _equilibrium(T, exp(u - h), x, base.y, p, cL, knotsL)
        jp = _column(pp, pm, base, h)
        yp, ym = _logistic(v + h), _logistic(v - h)
        vp = _equilibrium(T, base.P, x, [yp, 1.0 - yp], p, cL, knotsL;
                          liquid=base.L)
        vm = _equilibrium(T, base.P, x, [ym, 1.0 - ym], p, cL, knotsL;
                          liquid=base.L)
        jy = _column(vp, vm, base, h)
        (jp === nothing || jy === nothing) && return nothing
        det = jp[1] * jy[2] - jy[1] * jp[2]
        (isfinite(det) && abs(det) > 1.0e-14) || return nothing
        du = (-base.r[1] * jy[2] + jy[1] * base.r[2]) / det
        dv = (jp[2] * base.r[1] - jp[1] * base.r[2]) / det
        all(isfinite, (du, dv)) || return nothing
        scale = min(1.0, 2.0 / max(abs(du), 1.0e-300),
                    4.0 / max(abs(dv), 1.0e-300))
        accepted = false
        for backtrack in 0:14
            step = scale * 0.5^backtrack
            ut, vt = u + step * du, v + step * dv
            yt = _logistic(vt)
            trial = _equilibrium(T, exp(ut), x, [yt, 1.0 - yt],
                                 p, cL, knotsL)
            if trial !== nothing && _norm(trial.r) < _norm(base.r)
                u, v = ut, vt
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _coexistence(c, P, knots)
    roots = _roots(c, P, knots)
    length(roots) >= 2 || return nothing
    ve, le = first(roots), last(roots)
    rv, rl = _rho(c, ve), _rho(c, le)
    rl > rv * (1.0 + 1.0e-7) || return nothing
    ev, el = _at_eta(c, ve), _at_eta(c, le)
    return (P=P, rhoL=rl, rhoV=rv, f=_gibbs(el) - _gibbs(ev))
end

function _pure_saturation(c)
    knots = _knots(c)
    length(knots) >= 4 || return nothing
    extrema = [_pressure(c, k) for k in knots[2:(end - 1)]]
    pmax, pmin = maximum(extrema), minimum(extrema)
    (isfinite(pmax) && pmax > 0.0 && pmin < pmax) || return nothing
    lo = pmin >= 0.0 ?
        pmin + 1.0e-9 * (pmax - pmin) : pmax * 1.0e-14
    hi = pmax - 1.0e-9 * (pmax - max(0.0, pmin))
    (0.0 < lo < hi) || return nothing
    left = _coexistence(c, lo, knots)
    right = _coexistence(c, hi, knots)
    (left === nothing || right === nothing) && return nothing
    abs(left.f) <= 2.0e-10 && return left
    abs(right.f) <= 2.0e-10 && return right
    signbit(left.f) != signbit(right.f) || return nothing
    ulo, uhi = log(lo), log(hi)
    for iteration in 1:100
        mid = _coexistence(c, exp(0.5 * (ulo + uhi)), knots)
        mid === nothing && return nothing
        abs(mid.f) <= 2.0e-10 && return mid
        if signbit(mid.f) == signbit(left.f)
            ulo = log(mid.P)
            left = mid
        else
            uhi = log(mid.P)
            right = mid
        end
    end
    return nothing
end

# A Wilson-shaped estimate is used only to initialize an equilibrium solve.
# It never supplies a returned pressure or substitutes for the PC-SAFT EOS.
function _volatility_guess(T, p, i)
    pure = zeros(length(p.m))
    pure[i] = 1.0
    sat = _pure_saturation(_prepare(T, pure, p))
    sat !== nothing && return sat.P
    tc = p.epsilon[i] * (0.77 + 0.5 * p.m[i])
    pc = 0.09 * R * tc /
         (NUMBER_DENSITY_FACTOR * p.m[i] * p.sigma[i]^3)
    return pc * exp(clamp(5.373 * (1.0 - tc / T), -60.0, 30.0))
end

function _successive_vapor(T, P, x, seed, p, cL, knotsL)
    L = _phase_data(T, P, x, p, cL, knotsL, "liquid")
    L === nothing && return nothing
    y = copy(seed)
    for iteration in 1:100
        b = _equilibrium(T, P, x, y, p, cL, knotsL; liquid=L)
        b === nothing && return nothing
        w1 = b.r[1] + log(y[1])
        w2 = b.r[2] + log(y[2])
        wm = max(w1, w2)
        q = wm + log(exp(w1 - wm) + exp(w2 - wm))
        yn = [exp(w1 - q), exp(w2 - q)]
        yn ./= sum(yn)
        all(t -> 0.0 < t < 1.0, yn) || return nothing
        change = maximum(abs.(log.(yn) .- log.(y)))
        if change <= 2.0e-10
            return merge(b, (q=q,))
        end
        y .= 0.5 .* y .+ 0.5 .* yn
        y ./= sum(y)
    end
    return nothing
end

function _bubble_result(b)
    return (
        P_Pa=b.P, y_vapor=copy(b.y),
        rho_liquid_mol_m3=b.L.rho,
        rho_vapor_mol_m3=b.V.rho,
        lnphi_liquid=copy(b.L.lnphi),
        lnphi_vapor=copy(b.V.lnphi),
        fugacity_log_residual=collect(b.r),
        converged=true
    )
end

function _bubble_failure(x, message)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium. Endpoint compositions
use pure-fluid saturation. Every successful result has distinct liquid
and vapor densities and satisfies both component fugacity equations.
No coexistence found, a critical limit, or numerical failure is reported
with converged=false and NaN pressure/densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    cL = _prepare(T, x, p)
    knotsL = _knots(cL)

    if x[1] == 0.0 || x[2] == 0.0
        sat = _pure_saturation(cL)
        sat === nothing &&
            return _bubble_failure(x, "pure endpoint has no resolved coexistence")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL,
                rho_vapor_mol_m3=sat.rhoV,
                converged=true)
    end

    v1, v2 = _volatility_guess(T, p, 1), _volatility_guess(T, p, 2)
    P0 = x[1] * v1 + x[2] * v2
    (isfinite(P0) && P0 > 0.0) ||
        return _bubble_failure(x, "could not form a finite pressure initialization")
    y0 = clamp(x[1] * v1 / P0, 1.0e-12, 1.0 - 1.0e-12)
    seeds = unique([y0, x[1], clamp(1.0 - y0, 1.0e-12, 1.0 - 1.0e-12)])
    for factor in (1.0, 0.3, 3.0, 0.1, 10.0)
        for seed in seeds
            b = _newton_bubble(T, x, p, cL, knotsL, P0 * factor, seed)
            b !== nothing && return _bubble_result(b)
        end
    end

    # Independent scalar bracket using normalized vapor substitution.
    # A sign change of log(sum(x_i*phiL_i/phiV_i)) brackets the bubble.
    previous = nothing
    seed = [y0, 1.0 - y0]
    for u in range(log(P0) - log(1.0e5), log(P0) + log(100.0), length=81)
        b = _successive_vapor(T, exp(u), x, seed, p, cL, knotsL)
        b === nothing && continue
        seed = copy(b.y)
        if abs(b.q) <= 2.0e-9 && _norm(b.r) <= 2.0e-8
            return _bubble_result(b)
        end
        if previous !== nothing && signbit(previous.q) != signbit(b.q)
            left, right = previous, b
            for iteration in 1:75
                pm = exp(0.5 * (log(left.P) + log(right.P)))
                ys = 0.5 .* (left.y .+ right.y)
                mid = _successive_vapor(T, pm, x, ys, p, cL, knotsL)
                mid === nothing && break
                if abs(mid.q) <= 2.0e-9 && _norm(mid.r) <= 2.0e-8
                    return _bubble_result(mid)
                end
                if signbit(mid.q) == signbit(left.q)
                    left = mid
                else
                    right = mid
                end
            end
        end
        previous = b
    end
    return _bubble_failure(x, "no distinct, converged vapor-liquid bubble point found")
end

end