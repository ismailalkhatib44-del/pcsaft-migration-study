module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-9
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1, in ascending polynomial order.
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

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$label must be finite"))
    return a
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("parameter vectors must match x"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("segment counts must be positive"))
    all(t -> t > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must be real"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return xx, Parameters(mm, ss, ee, kk)
end

function _masses(masses, n)
    mass = _vector(masses, "molar_mass_g_mol")
    length(mass) == n ||
        throw(DimensionMismatch("molar masses must match x"))
    all(t -> t > 0.0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    return mass
end

# This internal function deliberately does not normalize composition.
# Its analytic continuation supplies unconstrained composition derivatives
# at fixed total molar density, as required by Appendix A.33.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = zero(T + x[1])
    s1 = zero(s0)
    s2 = zero(s0)
    s3 = zero(s0)
    for i in 1:n
        w = x[i] * p.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    w1 = zero(s0)
    w2 = zero(s0)
    for i in 1:n, j in 1:n
        sig = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1.0 - p.kij[i, j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sig^3
        e = eij / T
        w1 += w * e
        w2 += w * e^2
    end
    conv = (pi / 6.0) * N_A * ANGSTROM3 * s3
    return (T=T, x=x, m=p.m, d=d, mbar=s0, s1=s1, s2=s2, s3=s3,
            conv=conv, a=aa, b=bb, w1=w1, w2=w2)
end

# Returns dimensionless residual Helmholtz energy and total Z.
# Algebraic moment ratios eliminate divisions by density in A.6.
# Thus the zero-density limit is also evaluated without a special branch.
function _kernel(rho, c)
    number_density = rho * N_A * ANGSTROM3
    eta = rho * c.conv
    u = 1.0 - eta
    v = 2.0 - eta
    z2 = (pi / 6.0) * number_density * c.s2

    r12 = c.s1 * c.s2 / (c.mbar * c.s3)
    r222 = c.s2^3 / (c.mbar * c.s3^2)
    ahs = 3.0 * eta * r12 / u + eta * r222 / u^2 +
          (r222 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * eta * r12 / u^2 +
          r222 * eta^2 * (3.0 - eta) / u^3

    achain = zero(ahs)
    zchain = zero(zhs)
    for i in eachindex(c.x)
        q = c.d[i] / 2.0
        gm1 = eta / u + q * 3.0 * z2 / u^2 +
              q^2 * 2.0 * z2^2 / u^3
        rdg = eta / u^2 +
              q * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
              q^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        w = c.x[i] * (c.m[i] - 1.0)
        achain += w * log1p(gm1)
        zchain += w * rdg / (1.0 + gm1)
    end
    ahc = c.mbar * ahs - achain
    zhc = c.mbar * zhs - zchain

    I1 = zero(eta + c.a[1])
    I2 = zero(I1)
    D1 = zero(I1)
    D2 = zero(I1)
    for j in 7:-1:1
        I1 = I1 * eta + c.a[j]
        I2 = I2 * eta + c.b[j]
        # D1 and D2 are d(eta*I)/deta, not dI/deta.
        D1 = D1 * eta + j * c.a[j]
        D2 = D2 * eta + j * c.b[j]
    end

    C1 = 1.0 / (1.0 +
          c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
          (1.0 - c.mbar) *
          (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
          (u^2 * v^2))
    C2 = -C1^2 * (
          c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
          (1.0 - c.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * v^3))

    adisp = -2.0 * pi * number_density * I1 * c.w1 -
            pi * number_density * c.mbar * C1 * I2 * c.w2
    zdisp = -2.0 * pi * number_density * D1 * c.w1 -
            pi * number_density * c.mbar *
            (C1 * D2 + C2 * eta * I2) * c.w2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

_qeta(eta, c) = eta * _kernel(eta / c.conv, c).Z
_dqeta(eta, c) = imag(_qeta(complex(eta, COMPLEX_STEP), c)) / COMPLEX_STEP
_peta(eta, c) = (R * c.T / c.conv) * _qeta(eta, c)

function _slope_root(c, lo, hi, flo)
    for iteration in 1:70
        mid = (lo + hi) / 2.0
        fm = _dqeta(mid, c)
        if fm == 0.0 || hi - lo <= 4.0e-14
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

# Locate extrema once per isotherm. Subsequent pressure solves are
# bracketed separately on every mechanically stable interval.
function _isotherm(c)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(1.0e-12), log(0.01); length=100)))
    append!(grid, collect(range(0.01, ETA_MAX; length=641))[2:end])
    spin = Float64[]
    previous = grid[1]
    dprevious = _dqeta(previous, c)
    for current in grid[2:end]
        dcurrent = _dqeta(current, c)
        isfinite(dcurrent) ||
            throw(ErrorException("nonfinite pressure derivative on density domain"))
        root = NaN
        if dprevious == 0.0
            root = previous
        elseif dcurrent == 0.0
            root = current
        elseif signbit(dprevious) != signbit(dcurrent)
            root = _slope_root(c, previous, current, dprevious)
        end
        if isfinite(root) && 0.0 < root < ETA_MAX
            if isempty(spin) || abs(root - spin[end]) > 1.0e-12
                push!(spin, root)
            end
        end
        previous = current
        dprevious = dcurrent
    end
    edges = vcat(0.0, spin, ETA_MAX)
    return (c=c, edges=edges)
end

function _interval_root(c, target, lo, hi)
    qlo = _qeta(lo, c)
    qhi = _qeta(hi, c)
    target == qlo && return lo
    target == qhi && return hi
    eta = clamp(target, lo, hi)
    if eta <= lo || eta >= hi
        eta = (lo + hi) / 2.0
    end
    best = eta
    best_error = Inf
    for iteration in 1:110
        f = _qeta(eta, c) - target
        if abs(f) < best_error
            best = eta
            best_error = abs(f)
        end
        if abs(f) <= 2.0e-12 * abs(target)
            return eta
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        if hi - lo <= 8.0 * eps(Float64) *
                      max(abs(lo), abs(hi), 1.0e-200)
            break
        end
        slope = _dqeta(eta, c)
        candidate = eta - f / slope
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        candidate == eta && break
        eta = candidate
    end
    return best
end

function _density_roots(iso, P)
    c = iso.c
    target = P * c.conv / (R * c.T)
    roots = Float64[]
    for j in 1:(length(iso.edges) - 1)
        lo, hi = iso.edges[j], iso.edges[j + 1]
        _dqeta((lo + hi) / 2.0, c) > 0.0 || continue
        qlo, qhi = _qeta(lo, c), _qeta(hi, c)
        qlo <= target <= qhi || continue
        eta = _interval_root(c, target, lo, hi)
        0.0 < eta < ETA_MAX || continue
        _dqeta(eta, c) > 0.0 || continue
        rho = eta / c.conv
        if isempty(roots) || abs(rho - roots[end]) > 1.0e-8 * rho
            push!(roots, rho)
        end
    end
    return roots
end

function _chemical(rho, c, p)
    base = _kernel(rho, c)
    n = length(c.x)
    gradient = zeros(n)
    for k in 1:n
        xx = ComplexF64.(c.x)
        xx[k] += complex(0.0, COMPLEX_STEP)
        cc = _prepare(c.T, xx, p)
        gradient[k] = imag(_kernel(rho, cc).a) / COMPLEX_STEP
    end
    weighted = sum(c.x[i] * gradient[i] for i in 1:n)
    mu = [base.a + base.Z - 1.0 + gradient[i] - weighted for i in 1:n]
    return (a=base.a, Z=base.Z, mu=mu, eta=base.eta)
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Returns pressure in Pa,
total compressibility factor Z, and residual molar Helmholtz energy.
Zero density is accepted as the exact ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _prepare(T, xx, p)
    eta = rho * c.conv
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    r = _kernel(rho, c)
    P = R * T * rho * r.Z
    A = R * T * r.a
    ok = all(isfinite, (P, r.Z, A))
    return (P_Pa=P, Z=r.Z, Ares_J_mol=A, eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable"; these select the lowest density, highest density,
or lowest Gibbs-energy root at the specified composition.

Sres_J_mol_K uses the fixed-(T,density) ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K supplies the fixed-(T,P) reference of A.48.
The two differ by R*log(Z). Hres is the usual residual molar enthalpy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xx))
    phase_name = lowercase(String(phase))
    phase_name in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, xx, p)
    iso = _isotherm(c)
    roots = _density_roots(iso, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root found")

    gibbs = [begin
        r = _kernel(rho, c)
        zp = P / (R * T * rho)
        r.a + zp - 1.0 - log(zp)
    end for rho in roots]
    stable_index = argmin(gibbs)
    index = phase_name == "vapor" ? 1 :
            phase_name == "liquid" ? length(roots) : stable_index
    rho = roots[index]
    r = _chemical(rho, c, p)
    if !(isfinite(r.Z) && r.Z > 0.0)
        return _state_failure(length(xx), "selected root has invalid compressibility")
    end
    ct = _prepare(complex(T, COMPLEX_STEP), xx, p)
    aT = imag(_kernel(rho, ct).a) / COMPLEX_STEP
    A = R * T * r.a
    H = R * T * (-T * aT + r.Z - 1.0)
    S = -R * (r.a + T * aT)
    STP = S + R * log(r.Z)
    G = R * T * (r.a + r.Z - 1.0 - log(r.Z))
    lnphi = r.mu .- log(r.Z)
    Pcalc = R * T * rho * r.Z
    rho_mass = rho * sum(xx .* mass) * 1.0e-3
    ok = all(isfinite, (rho, rho_mass, A, H, S, STP, G)) &&
         all(isfinite, lnphi) &&
         abs(Pcalc - P) <= 1.0e-4 + 1.0e-8 * P
    return (rho_mol_m3=rho, rho_mass_kg_m3=rho_mass, Z=r.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TV_J_mol_K=S, Sres_TP_J_mol_K=STP,
            Gres_J_mol=G, lnphi=lnphi, mu_res_RT=r.mu,
            eta=r.eta, P_calculated_Pa=Pcalc,
            density_root_count=length(roots),
            metastable=(index != stable_index),
            converged=ok,
            message=ok ? "converged" : "pressure residual or property validation failed")
end

function _sat_failure()
    return (P_Pa=NaN, rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false)
end

# Chemical-potential difference at common pressure. This form avoids
# subtracting log(Z) near a low-pressure liquid's Z=0 limit.
function _pure_difference(iso, P)
    rr = _density_roots(iso, P)
    length(rr) >= 2 || return nothing
    rv, rl = rr[1], rr[end]
    rl > 1.001 * rv || return nothing
    vl = _kernel(rl, iso.c)
    vv = _kernel(rv, iso.c)
    f = vl.a - vv.a + vl.Z - vv.Z + log(rl / rv)
    return (f=f, rl=rl, rv=rv)
end

function _pure_saturation(T, p)
    c = _prepare(T, [1.0], p)
    iso = _isotherm(c)
    length(iso.edges) >= 4 || return _sat_failure()
    upper = _peta(iso.edges[2], c)
    lower = max(0.0, _peta(iso.edges[end - 1], c))
    isfinite(upper) && upper > lower && upper > 0.0 ||
        return _sat_failure()

    ph = upper * (1.0 - 1.0e-9)
    pl = lower > 0.0 ?
         lower + (upper - lower) * 1.0e-9 : upper * 1.0e-12
    0.0 < pl < ph || return _sat_failure()
    fl = _pure_difference(iso, pl)
    fh = _pure_difference(iso, ph)
    (fl === nothing || fh === nothing) && return _sat_failure()

    if lower == 0.0
        for iteration in 1:30
            signbit(fl.f) != signbit(fh.f) && break
            pl *= 0.01
            pl > 1.0e-280 || break
            trial = _pure_difference(iso, pl)
            trial === nothing && break
            fl = trial
        end
    end
    signbit(fl.f) != signbit(fh.f) || return _sat_failure()
    ll, lh = log(pl), log(ph)
    best = fl
    bestP = pl
    for iteration in 1:90
        lm = (ll + lh) / 2.0
        pm = exp(lm)
        fm = _pure_difference(iso, pm)
        fm === nothing && return _sat_failure()
        if abs(fm.f) < abs(best.f)
            best, bestP = fm, pm
        end
        if abs(fm.f) < 1.0e-11 || lh - ll < 1.0e-12
            best, bestP = fm, pm
            break
        end
        if signbit(fm.f) == signbit(fl.f)
            ll, fl = lm, fm
        else
            lh, fh = lm, fm
        end
    end
    return (P_Pa=bestP, rho_liquid_mol_m3=best.rl,
            rho_vapor_mol_m3=best.rv,
            converged=abs(best.f) < 2.0e-8)
end

function _logistic_pair(t)
    if t >= 0.0
        q = exp(-t)
        return [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(t)
        return [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

# Unknowns are log(eta_liquid), log(eta_vapor), and log(y1/y2).
# Chemical-potential equations use log(rho*x)+mu_res/RT and therefore
# remain meaningful during iterations with negative trial pressure.
function _bubble_eval(u, T, x, p, cl)
    all(isfinite, u) || return nothing
    -690.0 < u[1] < log(ETA_MAX) || return nothing
    -690.0 < u[2] < log(ETA_MAX) || return nothing
    abs(u[3]) < 690.0 || return nothing
    y = _logistic_pair(u[3])
    cv = _prepare(T, y, p)
    rl = exp(u[1]) / cl.conv
    rv = exp(u[2]) / cv.conv
    rl > 1.0005 * rv || return nothing
    l = _chemical(rl, cl, p)
    v = _chemical(rv, cv, p)
    logratio = log(rl / rv)
    f = [10.0 * (l.Z - (rv / rl) * v.Z),
         log(x[1]) - log(y[1]) + logratio + l.mu[1] - v.mu[1],
         log(x[2]) - log(y[2]) + logratio + l.mu[2] - v.mu[2]]
    all(isfinite, f) || return nothing
    return (f=f, rl=rl, rv=rv, y=y, l=l, v=v, cv=cv,
            pl=R * T * rl * l.Z, pv=R * T * rv * v.Z)
end

function _line_search(u, step, current, T, x, p, cl)
    all(isfinite, step) || return nothing
    scale = max(1.0, abs(step[1]) / 0.8,
                abs(step[2]) / 2.0, abs(step[3]) / 4.0)
    direction = step / scale
    oldnorm = sum(abs2, current.f)
    alpha = 1.0
    for iteration in 1:22
        trial_u = u + alpha * direction
        trial = _bubble_eval(trial_u, T, x, p, cl)
        if trial !== nothing &&
           sum(abs2, trial.f) < (1.0 - 1.0e-4 * alpha) * oldnorm
            return (u=trial_u, value=trial)
        end
        alpha *= 0.5
    end
    return nothing
end

function _bubble_newton(start, T, x, p, cl)
    u = copy(start)
    current = _bubble_eval(u, T, x, p, cl)
    current === nothing && return nothing
    for iteration in 1:110
        if maximum(abs, current.f) < 2.0e-10
            return current
        end
        J = zeros(3, 3)
        for j in 1:3
            h = 1.0e-5 * max(1.0, abs(u[j]))
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            fp = _bubble_eval(up, T, x, p, cl)
            fm = _bubble_eval(um, T, x, p, cl)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp.f - fm.f) / (2.0 * h)
            elseif fp !== nothing
                J[:, j] = (fp.f - current.f) / h
            elseif fm !== nothing
                J[:, j] = (current.f - fm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ current.f)
        catch
            fill(NaN, 3)
        end
        accepted = _line_search(u, step, current, T, x, p, cl)
        if accepted === nothing
            # Damped least squares supplies a descent direction if Newton's
            # Jacobian is ill-conditioned or its direction leaves the domain.
            for damping in (1.0e-6, 1.0e-4, 1.0e-2, 1.0, 100.0)
                step = -((transpose(J) * J + damping * I) \
                         (transpose(J) * current.f))
                accepted = _line_search(u, step, current, T, x, p, cl)
                accepted !== nothing && break
            end
        end
        accepted === nothing && return nothing
        u, current = accepted.u, accepted.value
    end
    return nothing
end

function _bubble_failure(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_valid(result, T, x, liquid_isotherm)
    result === nothing && return false
    l, v = result.l, result.v
    result.pl > 0.0 && result.pv > 0.0 || return false
    P = (result.pl + result.pv) / 2.0
    abs(result.pl - result.pv) <= 1.0e-4 + 2.0e-8 * P || return false
    result.rl > 1.001 * result.rv || return false
    _dqeta(l.eta, liquid_isotherm.c) > 0.0 || return false
    _dqeta(v.eta, result.cv) > 0.0 || return false
    fugacity_error = [log(x[i]) + l.mu[i] - log(l.Z) -
                      log(result.y[i]) - v.mu[i] + log(v.Z) for i in 1:2]
    maximum(abs, fugacity_error) < 5.0e-8 || return false

    # Reject a spurious interior density branch or collapsed single phase.
    lr = _density_roots(liquid_isotherm, P)
    vr = _density_roots(_isotherm(result.cv), P)
    isempty(lr) && return false
    isempty(vr) && return false
    abs(result.rl - lr[end]) <= 2.0e-5 * result.rl || return false
    abs(result.rv - vr[1]) <= 2.0e-5 * result.rv || return false
    return true
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal non-associating binary bubble point. Solves equal pressure and
both component chemical-potential equations with separate liquid and vapor
densities. Pure-component endpoints are supported.

Returns converged=false with NaN outputs if a distinct, mechanically stable
liquid/vapor solution cannot be established. No critical-point or global
liquid-liquid stability claim is made.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(x))
    n = length(x)
    active = findall(t -> t > 0.0, x)

    if length(active) == 1
        i = active[1]
        pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        sat = _pure_saturation(T, pure)
        sat.converged ||
            return _bubble_failure(n, "no distinct pure-component saturation solution")
        return (P_Pa=sat.P_Pa, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
                rho_liquid_mass_kg_m3=sat.rho_liquid_mol_m3 * mass[i] * 1.0e-3,
                rho_vapor_mass_kg_m3=sat.rho_vapor_mol_m3 * mass[i] * 1.0e-3,
                converged=true, message="converged pure-component endpoint")
    end

    cl = _prepare(T, x, p)
    liquid_iso = _isotherm(cl)
    pressures = zeros(2)
    reference_rhos = zeros(2)
    for i in 1:2
        pure = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        cp = _prepare(T, [1.0], pure)
        sat = _pure_saturation(T, pure)
        if sat.converged
            pressures[i] = sat.P_Pa
            reference_rhos[i] = sat.rho_liquid_mol_m3
        else
            # Dimensionally consistent initialization only. The reported
            # solution always comes from the full equilibrium equations.
            logscale = log(R * T / (N_A * ANGSTROM3 *
                                   p.m[i] * p.sigma[i]^3))
            pressures[i] = exp(clamp(logscale -
                                2.0 * p.m[i] * p.epsilon[i] / T, -650.0, 650.0))
            reference_rhos[i] = 0.4 / cp.conv
        end
    end
    Pguess = sum(x .* pressures)
    yguess = x .* pressures
    yguess ./= sum(yguess)
    all(t -> t > 0.0, yguess) ||
        return _bubble_failure(n, "initialization underflow at extreme parameters")
    logit_guess = log(yguess[1]) - log(yguess[2])
    rho_guess = 1.0 / sum(x ./ reference_rhos)
    eta_guess = clamp(rho_guess * cl.conv, 0.08, 0.65)

    starts = Vector{Vector{Float64}}()
    for el in (eta_guess, 0.35, 0.45, 0.55), factor in (1.0, 0.2, 4.0)
        cv = _prepare(T, yguess, p)
        rl = el / cl.conv
        rv = min(Pguess * factor / (R * T), 0.45 * rl)
        ev = clamp(rv * cv.conv, 1.0e-280, min(0.18, ETA_MAX / 2.0))
        push!(starts, [log(el), log(ev), logit_guess])
    end
    for logity in (log(x[1]) - log(x[2]), -4.0, 4.0, -1.5, 1.5)
        y = _logistic_pair(logity)
        cv = _prepare(T, y, p)
        for el in (eta_guess, 0.5)
            rl = el / cl.conv
            rv = min(Pguess / (R * T), 0.35 * rl)
            ev = clamp(rv * cv.conv, 1.0e-280, 0.12)
            push!(starts, [log(el), log(ev), logity])
        end
    end

    for start in starts
        result = _bubble_newton(start, T, x, p, cl)
        _bubble_valid(result, T, x, liquid_iso) || continue
        P = (result.pl + result.pv) / 2.0
        y = result.y ./ sum(result.y)
        return (P_Pa=P, y_vapor=y,
                rho_liquid_mol_m3=result.rl,
                rho_vapor_mol_m3=result.rv,
                rho_liquid_mass_kg_m3=result.rl * sum(x .* mass) * 1.0e-3,
                rho_vapor_mass_kg_m3=result.rv * sum(y .* mass) * 1.0e-3,
                lnphi_liquid=result.l.mu .- log(result.l.Z),
                lnphi_vapor=result.v.mu .- log(result.v.Z),
                pressure_mismatch_Pa=result.pl - result.pv,
                equilibrium_residual=maximum(abs, result.f),
                converged=true, message="converged")
    end
    return _bubble_failure(n,
        "no distinct stable-branch bubble solution found; the state may be single phase or near critical")
end

end