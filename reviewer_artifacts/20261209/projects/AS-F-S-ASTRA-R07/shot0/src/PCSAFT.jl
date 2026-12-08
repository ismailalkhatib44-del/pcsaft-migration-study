module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = 0.74048
const CS_STEP = 1e-20

# Gross and Sadowski (2001), Table 1. Indices run from power 0 to 6.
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

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a one-dimensional vector"))
    all(t -> t isa Real && isfinite(t), v) ||
        throw(ArgumentError("$name must contain finite real numbers"))
    return Float64.(collect(v))
end

function _positive(v, name)
    (v isa Real && isfinite(v) && v > 0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return Float64(v)
end

function _parameters(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("parameter vectors must have equal lengths"))
    all(t -> t > 0, mm) || throw(ArgumentError("all m must be positive"))
    all(t -> t > 0, ss) || throw(ArgumentError("all sigma_A must be positive"))
    all(t -> t > 0, ee) || throw(ArgumentError("all epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(t -> t isa Real && isfinite(t), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kk = Matrix{Float64}(kij)
    maximum(abs.(kk .- transpose(kk))) <= 1e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1e-12, 1:n) ||
        throw(ArgumentError("kij must have zero diagonal"))
    kk = (kk + transpose(kk)) / 2
    for i in 1:n
        kk[i, i] = 0.0
    end
    return Parameters(mm, ss, ee, kk)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n || throw(DimensionMismatch("composition has wrong length"))
    all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0 && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx / sx
end

function _masses(masses, n)
    mm = _vector(masses, "molar_mass_g_mol")
    length(mm) == n || throw(DimensionMismatch("molar masses have wrong length"))
    all(t -> t > 0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

# This internal function deliberately does NOT normalize x. Independent
# composition derivatives in A.33 must precede the mole-fraction constraint.
# It also accepts complex T or x for analytic complex-step derivatives.
function _context(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    q = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    mb = q[1]
    f1 = (mb - 1) / mb
    f2 = f1 * (mb - 2) / mb
    aa = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bb = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)
    s1 = zero(T + mb)
    s2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j])
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += w * (eij / T)
        s2 += w * (eij / T)^2
    end
    weights = [x[i] * (p.m[i] - 1) for i in 1:n]
    rhoscale = 6 / (pi * q[4] * NUMBER_DENSITY_FACTOR)
    return (T=T, d=d, q=q, mb=mb, aa=aa, bb=bb,
            s1=s1, s2=s2, weights=weights, rhoscale=rhoscale)
end

function _poly_and_derivative(a, eta)
    value = a[7] + zero(eta)
    derivative = zero(value)
    for j in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + a[j]
    end
    return value, derivative
end

# Reduced residual Helmholtz energy and total compressibility factor.
# A.6 has been algebraically rewritten in terms of density-independent
# moment ratios. This removes its apparent singularity at zero density.
function _raw(c, eta)
    q0, q1, q2, q3 = c.q
    u = 1 - eta
    shape1 = q1 * q2 / (q0 * q3)
    shape2 = q2^3 / (q0 * q3^2)
    ahs = 3 * shape1 * eta / u +
          shape2 * eta / u^2 + (shape2 - 1) * log1p(-eta)
    zhs = eta / u + 3 * shape1 * eta / u^2 +
          shape2 * eta^2 * (3 - eta) / u^3
    zeta2 = eta * q2 / q3
    ahc = c.mb * ahs
    zhc = c.mb * zhs
    for i in eachindex(c.d)
        h = c.d[i] / 2
        gm1 = eta / u + 3 * h * zeta2 / u^2 +
              2 * h^2 * zeta2^2 / u^3
        g = 1 + gm1
        rhog = eta / u^2 +
               h * (3 * zeta2 / u^2 + 6 * zeta2 * eta / u^3) +
               h^2 * (4 * zeta2^2 / u^3 + 6 * zeta2^2 * eta / u^4)
        ahc -= c.weights[i] * log1p(gm1)
        zhc -= c.weights[i] * rhog / g
    end
    i1, di1 = _poly_and_derivative(c.aa, eta)
    i2, di2 = _poly_and_derivative(c.bb, eta)
    f = (8 * eta - 2 * eta^2) / u^4
    g = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (u * (2 - eta))^2
    c1 = inv(1 + c.mb * f + (1 - c.mb) * g)
    df = (-4 * eta^2 + 20 * eta + 8) / u^5
    dg = (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
         (u * (2 - eta))^3
    c2 = -c1^2 * (c.mb * df + (1 - c.mb) * dg)
    number_density = 6 * eta / (pi * q3)
    adisp = -2 * pi * number_density * i1 * c.s1 -
             pi * number_density * c.mb * c1 * i2 * c.s2
    zdisp = -2 * pi * number_density * (i1 + eta * di1) * c.s1 -
             pi * number_density * c.mb *
             (c1 * (i2 + eta * di2) + c2 * eta * i2) * c.s2
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

_pressure(c, eta) = c.rhoscale * eta * R * c.T * _raw(c, eta).Z

# Dimensionless isothermal pressure derivative:
# dP/drho divided by RT = Z + eta*dZ/deta.
function _slope(c, eta)
    z = _raw(c, eta + im * CS_STEP).Z
    return real(z) + eta * imag(z) / CS_STEP
end

function _bisect(f, a, b; ftol=0.0, geometric=false)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite root bracket"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:220
        mid = if geometric && a > 0 && b > 4 * a
            sqrt(a) * sqrt(b)
        else
            a + (b - a) / 2
        end
        if mid == a || mid == b
            return abs(fa) < abs(fb) ? a : b
        end
        fm = f(mid)
        isfinite(fm) || throw(ErrorException("nonfinite root residual"))
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return abs(fa) < abs(fb) ? a : b
end

function _minimum(f, a, b)
    ratio = (sqrt(5.0) - 1) / 2
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:65
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

function _unique_sorted(values; tol=1e-11)
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) || abs(v - result[end]) > tol
            push!(result, v)
        end
    end
    return result
end

# Partition the physical density interval at spinodals. Refinement of
# sampled local minima catches narrow near-critical negative-slope regions.
function _branches(c)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(range(log(1e-12), log(0.02); length=100)),
        collect(range(0.02, ETA_MAX; length=500)))))
    slopes = [_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        throw(ErrorException("nonfinite pressure derivative"))
    spins = Float64[]
    for i in 1:(length(grid) - 1)
        slopes[i] == 0 && push!(spins, grid[i])
        if signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(spins, _bisect(e -> _slope(c, e), grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if slopes[i] >= 0 && slopes[i] < slopes[i - 1] &&
           slopes[i] < slopes[i + 1]
            em, sm = _minimum(e -> _slope(c, e), grid[i - 1], grid[i + 1])
            if sm < -1e-12
                push!(spins, _bisect(e -> _slope(c, e), grid[i - 1], em))
                push!(spins, _bisect(e -> _slope(c, e), em, grid[i + 1]))
            end
        end
    end
    spins = filter(e -> 0 < e < ETA_MAX, _unique_sorted(spins))
    return vcat([0.0], spins, [ETA_MAX])
end

function _roots(c, P, cuts=_branches(c))
    roots = Float64[]
    pscale = c.rhoscale * R * c.T
    for j in 1:(length(cuts) - 1)
        a, b = cuts[j], cuts[j + 1]
        _slope(c, (a + b) / 2) > 0 || continue
        fa, fb = _pressure(c, a) - P, _pressure(c, b) - P
        isfinite(fa) && isfinite(fb) || continue
        if fa > 0 || fb < 0
            continue
        end
        # Seed the dilute branch with its ideal-gas density.
        if a == 0
            guess = min(P / pscale, b / 2)
            if guess > 0
                fg = _pressure(c, guess) - P
                if fg < 0
                    a = guess
                else
                    b = guess
                end
            end
        end
        e = _bisect(t -> _pressure(c, t) - P, a, b;
                    ftol=2e-12 * P, geometric=true)
        if e > 0 && _slope(c, e) > 1e-10 &&
           abs(_pressure(c, e) - P) <= max(1e-5, 2e-8 * P)
            push!(roots, e)
        end
    end
    return _unique_sorted(roots; tol=1e-12)
end

function _composition_derivatives(T, rho, x, p)
    result = zeros(length(x))
    for j in eachindex(x)
        xc = ComplexF64.(x)
        xc[j] += im * CS_STEP
        cc = _context(T, xc, p)
        result[j] = imag(_raw(cc, rho / cc.rhoscale).a) / CS_STEP
    end
    return result
end

function _chemical_potentials(T, rho, x, p, c, value)
    ax = _composition_derivatives(T, rho, x, p)
    base = value.a + value.Z - 1 - sum(x .* ax)
    return ax .+ base
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at fixed molar
density. Zero density is accepted and returns its analytic ideal limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    (rho_mol_m3 isa Real && isfinite(rho_mol_m3) && rho_mol_m3 >= 0) ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    rho = Float64(rho_mol_m3)
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    c = _context(T, xx, p)
    eta = rho / c.rhoscale
    eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported physical interval"))
    v = _raw(c, eta)
    P = rho * R * T * v.Z
    ok = isfinite(P) && isfinite(v.Z) && isfinite(v.a)
    return (P_Pa=P, Z=v.Z, Ares_J_mol=R * T * v.a,
            converged=ok, eta=eta,
            mechanically_stable=_slope(c, eta) > 0,
            message=ok ? "evaluated homogeneous EOS" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root: lowest for "vapor", highest
for "liquid", or minimum homogeneous molar Gibbs energy for "stable".

Sres_J_mol_K is the fixed-(T,rho) ideal-gas departure, matching the
supplied public reference. Sres_TP_J_mol_K includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    masses = _masses(molar_mass_g_mol, length(p.m))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    roots = _roots(c, P)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable pressure root was resolved")
    selected = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        gibbs = map(roots) do e
            v = _raw(c, e)
            # Use the prescribed pressure in this equivalent root-ranking
            # expression to avoid loss of accuracy when liquid Z is small.
            v.a + v.Z - 1 + log(c.rhoscale * e * R * T / P)
        end
        roots[argmin(gibbs)]
    end
    rho = c.rhoscale * selected
    v = _raw(c, selected)
    v.Z > 0 ||
        return _state_failure(length(xx), "nonpositive compressibility at selected root")
    tc = _context(T + im * CS_STEP, xx, p)
    aT = imag(_raw(tc, rho / tc.rhoscale).a) / CS_STEP
    mu = _chemical_potentials(T, rho, xx, p, c, v)
    lnphi = mu .- log(v.Z)
    A = R * T * v.a
    H = R * T * (-T * aT + v.Z - 1)
    S = -R * (v.a + T * aT)
    STP = S + R * log(v.Z)
    G = R * T * (v.a + v.Z - 1 - log(v.Z))
    residual = rho * R * T * v.Z - P
    ok = all(isfinite, (rho, v.Z, A, H, S, STP, G)) &&
         all(isfinite, lnphi) && abs(residual) <= max(1e-5, 2e-8 * P)
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* masses) / 1000,
            Z=v.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_TP_J_mol_K=STP,
            Gres_J_mol=G, lnphi=lnphi, phi=exp.(lnphi),
            converged=ok, eta=selected, pressure_residual_Pa=residual,
            density_roots_mol_m3=c.rhoscale .* roots,
            phase=ph,
            message=ok ? "pressure root converged" : "state verification failed")
end

# Pure-fluid coexistence also applies to a mixture vector with only one
# nonzero component. The chemical-potential difference uses log(rhoL/rhoV)
# instead of log(ZV/ZL), avoiding cancellation at small liquid pressure.
function _saturation(c)
    cuts = _branches(c)
    length(cuts) >= 4 || return nothing
    emax, emin = cuts[2], cuts[3]
    pmax, pmin = _pressure(c, emax), _pressure(c, emin)
    pmax > max(0.0, pmin) || return nothing
    width = pmax - max(0.0, pmin)
    hi = pmax - 1e-8 * width
    lo = pmin > 0 ? pmin + 1e-8 * width : pmax * 1e-10
    0 < lo < hi || return nothing

    function delta(P)
        rr = _roots(c, P, cuts)
        length(rr) >= 2 || return NaN
        ev, el = first(rr), last(rr)
        vl, vv = _raw(c, el), _raw(c, ev)
        return vl.a + vl.Z - vv.a - vv.Z + log(el / ev)
    end
    flo, fhi = delta(lo), delta(hi)
    for iteration in 1:12
        (isfinite(flo) && flo >= 0) && break
        pmin > 0 && break
        lo *= 0.01
        flo = delta(lo)
    end
    if !(isfinite(flo) && isfinite(fhi) && flo >= 0 && fhi <= 0)
        return nothing
    end
    lp = _bisect(t -> delta(exp(t)), log(lo), log(hi); ftol=2e-11)
    P = exp(lp)
    rr = _roots(c, P, cuts)
    length(rr) >= 2 || return nothing
    ev, el = first(rr), last(rr)
    el > ev * (1 + 1e-5) || return nothing
    abs(delta(P)) <= 2e-8 || return nothing
    return (P=P, el=el, ev=ev,
            rhol=c.rhoscale * el, rhov=c.rhoscale * ev)
end

_logistic(t) = t >= 0 ? 1 / (1 + exp(-t)) : exp(t) / (1 + exp(t))

function _eta_coordinate(eta)
    fraction = clamp(eta / ETA_MAX, 1e-100, 1 - 1e-10)
    return log(fraction) - log1p(-fraction)
end

function _vapor_composition(w)
    # Computing both entries separately preserves tiny positive fractions
    # even if the other entry rounds to one.
    return [_logistic(w), _logistic(-w)]
end

function _bubble_residual(u, T, x, p, cl, pscale)
    y = _vapor_composition(u[3])
    cv = _context(T, y, p)
    el = ETA_MAX * _logistic(u[1])
    ev = ETA_MAX * _logistic(u[2])
    rhol, rhov = cl.rhoscale * el, cv.rhoscale * ev
    vl, vv = _raw(cl, el), _raw(cv, ev)
    mul = _chemical_potentials(T, rhol, x, p, cl, vl)
    muv = _chemical_potentials(T, rhov, y, p, cv, vv)
    pl, pv = rhol * R * T * vl.Z, rhov * R * T * vv.Z
    lr = log(rhol / rhov)
    f = [(pl - pv) / pscale,
         log(x[1]) - log(y[1]) + lr + mul[1] - muv[1],
         log(x[2]) - log(y[2]) + lr + mul[2] - muv[2]]
    return (f=f, y=y, cv=cv, el=el, ev=ev, rhol=rhol, rhov=rhov,
            pl=pl, pv=pv)
end

function _bubble_newton(u0, T, x, p, cl, pscale)
    u = copy(u0)
    value = _bubble_residual(u, T, x, p, cl, pscale)
    for iteration in 1:100
        f = value.f
        all(isfinite, f) || return nothing
        err = maximum(abs, f)
        if err < 2e-9
            return merge(value, (iterations=iteration, residual=err))
        end
        jac = zeros(3, 3)
        for j in 1:3
            step = 1e-5
            up, um = copy(u), copy(u)
            up[j] += step
            um[j] -= step
            fp = _bubble_residual(up, T, x, p, cl, pscale).f
            fm = _bubble_residual(um, T, x, p, cl, pscale).f
            jac[:, j] = (fp - fm) / (2 * step)
        end
        all(isfinite, jac) || return nothing
        accepted = false
        for regularization in (0.0, 1e-6, 1e-3, 1.0)
            direction = try
                regularization == 0 ?
                    jac \ f :
                    (transpose(jac) * jac + regularization * I) \
                    (transpose(jac) * f)
            catch errsolve
                errsolve isa InterruptException && rethrow()
                fill(NaN, 3)
            end
            all(isfinite, direction) || continue
            size_step = maximum(abs, direction)
            size_step > 4 && (direction .*= 4 / size_step)
            alpha = 1.0
            for search in 1:22
                trial = u - alpha * direction
                if all(isfinite, trial) &&
                   -700 < trial[1] < 35 && -700 < trial[2] < 35 &&
                   abs(trial[3]) < 600
                    candidate = _bubble_residual(trial, T, x, p, cl, pscale)
                    if candidate.rhol > candidate.rhov * (1 + 1e-5) &&
                       all(isfinite, candidate.f) &&
                       maximum(abs, candidate.f) < err * (1 - 1e-4 * alpha)
                        u, value = trial, candidate
                        accepted = true
                        break
                    end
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
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _verify_bubble(value, cl, cuts)
    value === nothing && return false
    P = (value.pl + value.pv) / 2
    isfinite(P) && P > 0 || return false
    value.pl > 0 && value.pv > 0 || return false
    abs(value.pl - value.pv) <= max(1e-6, 2e-7 * P) || return false
    value.rhol > value.rhov * (1 + 1e-4) || return false
    _slope(cl, value.el) > 1e-8 || return false
    _slope(value.cv, value.ev) > 1e-8 || return false
    rl = _roots(cl, P, cuts)
    rv = _roots(value.cv, P)
    isempty(rl) && return false
    isempty(rv) && return false
    abs(last(rl) / value.el - 1) < 2e-5 || return false
    abs(first(rv) / value.ev - 1) < 2e-5 || return false
    return true
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Binary isothermal bubble calculation. Solves equality of pressure and
both component fugacities using distinct liquid/vapor densities.
Pure endpoints are handled by pure-fluid saturation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 ||
        throw(ArgumentError("bubble_point requires exactly two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    cl = _context(T, x, p)

    if any(t -> t == 0, x)
        sat = _saturation(cl)
        sat === nothing &&
            return _bubble_failure("no distinct pure-endpoint saturation state was resolved")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhol, rho_vapor_mol_m3=sat.rhov,
                converged=true, iterations=0,
                message="pure-endpoint coexistence converged")
    end

    cuts = _branches(cl)
    starts = Tuple{Vector{Float64}, Float64}[]

    function addseed(P0, y0, elhint)
        isfinite(P0) && P0 > 0 || return
        yy = Float64.(y0)
        all(t -> isfinite(t) && t > 0, yy) || return
        yy /= sum(yy)
        cv = _context(T, yy, p)
        rl = _roots(cl, P0, cuts)
        rv = _roots(cv, P0)
        el = isempty(rl) ? elhint : max(elhint, last(rl))
        el = clamp(el, 1e-7, ETA_MAX * (1 - 1e-8))
        ev = isempty(rv) ? P0 / (cv.rhoscale * R * T) : first(rv)
        ev = min(ev, 0.45 * cl.rhoscale * el / cv.rhoscale, 0.2)
        ev = clamp(ev, 1e-100, ETA_MAX * (1 - 1e-8))
        w = clamp(log(yy[1]) - log(yy[2]), -590.0, 590.0)
        seed = [_eta_coordinate(el), _eta_coordinate(ev), w]
        if all(s -> maximum(abs, seed - s[1]) > 1e-5, starts)
            push!(starts, (seed, max(P0, 1e-4)))
        end
        return
    end

    # Parameter-derived Raoult seed where both pure components coexist.
    pure = Vector{Any}(undef, 2)
    for i in 1:2
        pi_model = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        pure[i] = _saturation(_context(T, [1.0], pi_model))
    end
    if all(s -> s !== nothing, pure)
        contributions = [x[i] * pure[i].P for i in 1:2]
        P0 = sum(contributions)
        addseed(P0, contributions / P0, 0.35)
    end

    # Liquid chemical potentials provide volatility seeds even if one
    # pure component is supercritical at this temperature.
    etas = [0.30, 0.42, 0.53, 0.18]
    lowroots = _roots(cl, 1000.0, cuts)
    if !isempty(lowroots) && last(lowroots) > 0.05
        pushfirst!(etas, last(lowroots))
    end
    if length(cuts) >= 4
        pmx, pmn = _pressure(cl, cuts[2]), _pressure(cl, cuts[3])
        if pmx > max(0.0, pmn)
            probe = (pmx + max(0.0, pmn)) / 2
            rr = _roots(cl, probe, cuts)
            !isempty(rr) && pushfirst!(etas, last(rr))
        end
    end
    for el in etas
        rho = cl.rhoscale * el
        val = _raw(cl, el)
        mu = _chemical_potentials(T, rho, x, p, cl, val)
        lf = log.(x) .+ mu .+ log(rho * R * T)
        all(isfinite, lf) || continue
        shift = maximum(lf)
        weights = exp.(lf .- shift)
        yy = weights / sum(weights)
        lp = shift + log(sum(weights))
        P0 = exp(clamp(lp, -40.0, 30.0))
        addseed(P0, yy, el)
    end

    if !isempty(starts)
        typical_pressure = starts[1][2]
        for yy in ([0.05, 0.95], [0.5, 0.5], [0.95, 0.05])
            addseed(typical_pressure, yy, 0.4)
        end
    end

    for (seed, pscale) in starts
        value = _bubble_newton(seed, T, x, p, cl, pscale)
        if _verify_bubble(value, cl, cuts)
            P = (value.pl + value.pv) / 2
            return (P_Pa=P, y_vapor=value.y / sum(value.y),
                    rho_liquid_mol_m3=value.rhol,
                    rho_vapor_mol_m3=value.rhov,
                    converged=true, iterations=value.iterations,
                    residual=value.residual,
                    pressure_residual_Pa=value.pl - value.pv,
                    message="pressure and component fugacities converged")
        end
    end
    return _bubble_failure(
        "no distinct mechanically stable bubble solution was resolved; " *
        "the specified state may be outside the vapor-liquid envelope")
end

end