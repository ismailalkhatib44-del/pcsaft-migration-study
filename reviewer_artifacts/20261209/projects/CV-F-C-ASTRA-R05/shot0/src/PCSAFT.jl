module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const MAX_ETA = pi / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Tuple indices correspond to
# polynomial powers 0 through 6.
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

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64[t for t in value]
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _inputs(x, m, sigma, epsilon, kij; masses=nothing)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("parameter vector dimensions must match x"))
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end

    mw = masses === nothing ? nothing : _vector(masses, "molar_mass_g_mol")
    if mw !== nothing
        length(mw) == n ||
            throw(ArgumentError("molar mass dimensions must match x"))
        all(t -> t > 0.0, mw) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return (x=xx, m=mm, sigma=ss, epsilon=ee, kij=kk, mass=mw)
end

# This internal function deliberately does not normalize x. Independent
# composition derivatives at fixed total density require unconstrained x.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    q0 = sum(x[i] * m[i] for i in 1:n)
    q1 = sum(x[i] * m[i] * d[i] for i in 1:n)
    q2 = sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    q3 = sum(x[i] * m[i] * d[i]^3 for i in 1:n)
    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    s1 = zero(q0 + T)
    s2 = zero(q0 + T)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j]) / T
        factor = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += factor * eij
        s2 += factor * eij^2
    end

    return (T=T, x=x, m=m, sigma=sigma, epsilon=epsilon, kij=kij,
            d=d, w=[x[i] * (m[i] - 1.0) for i in 1:n],
            mbar=q0, q3=q3, c=(pi / 6.0) * N_A * ANGSTROM3 * q3,
            z2ratio=q2 / q3, r1=q1 * q2 / (q0 * q3),
            r2=q2^3 / (q0 * q3^2), aa=aa, bb=bb, s1=s1, s2=s2)
end

_prepare(T, p) = _prepare(T, p.x, p.m, p.sigma, p.epsilon, p.kij)

# Helmholtz energy a = Ares/(RT), and total Z.
# Moment ratios remove the apparent zero-density singularities in A.6.
# Pressure uses the analytic density derivative, equations A.25-A.31.
function _terms(k, eta)
    u = 1.0 - eta
    u2 = u^2
    u3 = u^3
    z2 = eta * k.z2ratio

    ahs = 3.0 * eta * k.r1 / u +
          eta * k.r2 / u2 + (k.r2 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * eta * k.r1 / u2 +
          k.r2 * eta^2 * (3.0 - eta) / u3
    ahc = k.mbar * ahs
    zhc = k.mbar * zhs

    for i in eachindex(k.d)
        h = k.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * z2 / u2 +
              2.0 * h^2 * z2^2 / u3
        rg = eta / u2 +
             h * (3.0 * z2 / u2 + 6.0 * z2 * eta / u3) +
             h^2 * (4.0 * z2^2 / u3 + 6.0 * z2^2 * eta / u^4)
        ahc -= k.w[i] * log1p(gm1)
        zhc -= k.w[i] * rg / (1.0 + gm1)
    end

    i1 = zero(eta + k.mbar)
    i2 = zero(eta + k.mbar)
    j1 = zero(eta + k.mbar)
    j2 = zero(eta + k.mbar)
    for j in 7:-1:1
        i1 = i1 * eta + k.aa[j]
        i2 = i2 * eta + k.bb[j]
        j1 = j1 * eta + j * k.aa[j]
        j2 = j2 * eta + j * k.bb[j]
    end

    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    c1 = inv(1.0 + k.mbar * f + (1.0 - k.mbar) * g)
    fp = (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5
    gp = (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
         (u * (2.0 - eta))^3
    c2 = -c1^2 * (k.mbar * fp + (1.0 - k.mbar) * gp)

    number_density_A3 = 6.0 * eta / (pi * k.q3)
    adisp = -2.0 * pi * number_density_A3 * i1 * k.s1 -
             pi * number_density_A3 * k.mbar * c1 * i2 * k.s2
    zdisp = -2.0 * pi * number_density_A3 * j1 * k.s1 -
             pi * number_density_A3 * k.mbar *
             (c1 * j2 + c2 * eta * i2) * k.s2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp)
end

function _composition_kernels(k)
    result = Any[]
    if length(k.x) == 1
        return result
    end
    for i in eachindex(k.x)
        xc = complex.(k.x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        push!(result, _prepare(k.T, xc, k.m, k.sigma, k.epsilon, k.kij))
    end
    return result
end

# Equation A.33, differentiated from A.4 itself. This includes the
# explicit -(m_k-1)*log(g_kk) chain derivative omitted in printed A.35.
function _fugacity(k, composition_kernels, eta)
    v = _terms(k, eta)
    v.Z > 0.0 || return nothing
    if length(k.x) == 1
        lp = [v.a + v.Z - 1.0 - log(v.Z)]
    else
        rho = eta / k.c
        dx = [imag(_terms(kx, kx.c * rho).a) / COMPLEX_STEP
              for kx in composition_kernels]
        common = v.a + v.Z - 1.0 -
                 sum(k.x[i] * dx[i] for i in eachindex(dx)) - log(v.Z)
        lp = [common + dx[i] for i in eachindex(dx)]
    end
    all(isfinite, lp) || return nothing
    return (a=v.a, Z=v.Z, lnphi=lp)
end

_pressure(k, eta) = (R * k.T / k.c) * eta * _terms(k, eta).Z

# Dimensionless mechanical derivative: (dP/drho)/(RT).
function _slope(k, eta)
    v = _terms(k, eta)
    dz = imag(_terms(k, complex(eta, COMPLEX_STEP)).Z) / COMPLEX_STEP
    return v.Z + eta * dz
end

function _bisect(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("internal root is not bracketed"))
    for _ in 1:90
        mid = (a + b) / 2.0
        (mid == a || mid == b) && return mid
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return (a + b) / 2.0
end

function _minimum(f, a, b)
    golden = (sqrt(5.0) - 1.0) / 2.0
    c = b - golden * (b - a)
    d = a + golden * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:48
        if fc < fd
            b, d, fd = d, c, fc
            c = b - golden * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + golden * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

# Divide the isotherm into monotone intervals using spinodals.
# Refining positive sampled minima also detects narrow negative-slope
# pockets near critical conditions.
function _boundaries(k)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(collect(range(log(1.0e-10), log(0.03); length=55))),
        collect(range(0.03, MAX_ETA; length=600)))))
    ds = [_slope(k, eta) for eta in grid]
    all(isfinite, ds) || return nothing
    roots = Float64[]
    f = eta -> _slope(k, eta)
    for i in 1:(length(grid) - 1)
        if ds[i] == 0.0
            push!(roots, grid[i])
        elseif signbit(ds[i]) != signbit(ds[i + 1])
            push!(roots, _bisect(f, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if ds[i] > 0.0 && ds[i - 1] > ds[i] && ds[i + 1] > ds[i]
            at, value = _minimum(f, grid[i - 1], grid[i + 1])
            if value < 0.0
                push!(roots, _bisect(f, grid[i - 1], at))
                push!(roots, _bisect(f, at, grid[i + 1]))
            end
        end
    end
    sort!(roots)
    result = [0.0]
    for eta in roots
        if eta > 0.0 && eta < MAX_ETA && eta - result[end] > 1.0e-12
            push!(result, eta)
        end
    end
    push!(result, MAX_ETA)
    return result
end

function _solve_density_interval(k, q, left, right)
    fl = left * _terms(k, left).Z - q
    fr = right * _terms(k, right).Z - q
    fl <= 0.0 && fr >= 0.0 || return nothing
    fl == 0.0 && return left
    fr == 0.0 && return right

    eta = clamp(q, left + 0.05 * (right - left),
                   right - 0.05 * (right - left))
    best = eta
    best_error = Inf
    for _ in 1:110
        z = _terms(k, eta).Z
        f = eta * z - q
        if abs(f) < best_error
            best, best_error = eta, abs(f)
        end
        abs(f) <= 3.0e-12 * max(q, 1.0e-100) && return eta
        if f < 0.0
            left = eta
        else
            right = eta
        end
        slope = _slope(k, eta)
        proposal = eta - f / slope
        width = right - left
        if !isfinite(proposal) || proposal <= left || proposal >= right ||
           abs(proposal - eta) > 0.8 * width
            proposal = (left + right) / 2.0
        end
        (proposal == eta || proposal == left || proposal == right) && break
        eta = proposal
    end
    return best_error <= 1.0e-8 * max(q, 1.0e-100) ? best : nothing
end

function _density_roots(k, P, bounds)
    bounds === nothing && return Float64[]
    q = P * k.c / (R * k.T)
    isfinite(q) && q > 0.0 || return Float64[]
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        left, right = bounds[i], bounds[i + 1]
        _slope(k, (left + right) / 2.0) > 0.0 || continue
        eta = _solve_density_interval(k, q, left, right)
        eta === nothing && continue
        eta > 0.0 && _slope(k, eta) > 0.0 || continue
        if isempty(roots) || abs(eta - roots[end]) >
                             1.0e-9 * max(abs(eta), abs(roots[end]))
            push!(roots, eta)
        end
    end
    return roots
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_TP_J_mol=NaN,
            lnphi=fill(NaN, n), P_Pa=NaN, converged=false,
            message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Returns pressure in Pa,
total Z, and residual molar Helmholtz energy in J/mol. Zero density is
supported. An EOS pressure may be negative within the nonphysical
portion of a subcritical isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    p = _inputs(x, m, sigma_A, epsilon_K, kij)
    k = _prepare(T, p)
    eta = rho * k.c
    eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction exceeds the model domain"))
    v = _terms(k, eta)
    P = rho * R * T * v.Z
    A = R * T * v.a
    ok = isfinite(P) && isfinite(v.Z) && isfinite(A)
    return (P_Pa=P, Z=v.Z, Ares_J_mol=A, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. phase is "vapor", "liquid", or "stable".
The first two select the least/greatest mechanically stable density.
"stable" minimizes Gibbs energy among homogeneous density roots at
the specified composition; it is not a mixture phase-split calculation.

Sres_J_mol_K uses the fixed-temperature, fixed-density ideal reference
of the supplied public table. Sres_TP_J_mol_K additionally provides
the equal-temperature, equal-pressure convention of paper A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _inputs(x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    k = _prepare(T, p)
    roots = _density_roots(k, P, _boundaries(k))
    isempty(roots) &&
        return _failed_state(length(p.x), "no resolved mechanically stable density root")

    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        gibbs = map(roots) do e
            v = _terms(k, e)
            v.Z > 0.0 ? v.a + v.Z - 1.0 - log(v.Z) : Inf
        end
        eta = roots[argmin(gibbs)]
    end

    f = _fugacity(k, _composition_kernels(k), eta)
    f === nothing &&
        return _failed_state(length(p.x), "nonfinite fugacity at density root")
    rho = eta / k.c
    ht = COMPLEX_STEP * T
    kt = _prepare(complex(T, ht), p)
    aT = imag(_terms(kt, kt.c * rho).a) / ht
    A = R * T * f.a
    H = R * T * (-T * aT + f.Z - 1.0)
    S = R * (-T * aT - f.a)
    STP = S + R * log(f.Z)
    GTP = R * T * (f.a + f.Z - 1.0 - log(f.Z))
    actual_pressure = rho * R * T * f.Z
    ok = all(isfinite, (rho, A, H, S, STP, GTP, actual_pressure)) &&
         abs(actual_pressure / P - 1.0) <= 2.0e-8
    ok || return _failed_state(length(p.x), "state did not meet numerical tolerances")
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(p.x .* p.mass) / 1000.0,
            Z=f.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_TP_J_mol=GTP,
            lnphi=f.lnphi, P_Pa=actual_pressure, converged=true,
            message="converged")
end

# Pure saturation is used both for binary endpoints and for initial
# guesses. It is calculated from the EOS, not from a parameter table.
function _pure_saturation(T, m, sigma, epsilon)
    k = _prepare(T, [1.0], [m], [sigma], [epsilon], zeros(1, 1))
    bounds = _boundaries(k)
    bounds === nothing && return nothing
    length(bounds) >= 4 || return nothing
    high = min(_pressure(k, bounds[2]), _pressure(k, MAX_ETA))
    isfinite(high) && high > 0.0 || return nothing
    low = max(0.0, _pressure(k, bounds[end - 1]))
    high *= 1.0 - 1.0e-9
    low = low > 0.0 ? low * (1.0 + 1.0e-9) : high * 1.0e-12
    low < high || return nothing

    function coexist(logp)
        pressure = exp(logp)
        roots = _density_roots(k, pressure, bounds)
        length(roots) >= 2 || return nothing
        ev, el = first(roots), last(roots)
        el > ev * (1.0 + 1.0e-6) || return nothing
        vv, vl = _terms(k, ev), _terms(k, el)
        vv.Z > 0.0 && vl.Z > 0.0 || return nothing
        diff = vl.a + vl.Z - 1.0 - log(vl.Z) -
               (vv.a + vv.Z - 1.0 - log(vv.Z))
        return (f=diff, P=pressure, liquid=el / k.c, vapor=ev / k.c)
    end

    a, b = log(low), log(high)
    ca, cb = coexist(a), coexist(b)
    bracket = ca !== nothing && cb !== nothing &&
              (ca.f == 0.0 || cb.f == 0.0 || signbit(ca.f) != signbit(cb.f))

    if !bracket
        previous = nothing
        previous_u = a
        for u in range(a, b; length=90)
            current = coexist(u)
            current === nothing && continue
            if previous !== nothing &&
               (current.f == 0.0 || signbit(previous.f) != signbit(current.f))
                a, b = previous_u, u
                ca, cb = previous, current
                bracket = true
                break
            end
            previous, previous_u = current, u
        end
    end
    bracket || return nothing
    abs(ca.f) < 1.0e-10 && return ca
    abs(cb.f) < 1.0e-10 && return cb
    best = abs(ca.f) < abs(cb.f) ? ca : cb
    for _ in 1:85
        u = (a + b) / 2.0
        c = coexist(u)
        c === nothing && return nothing
        abs(c.f) < abs(best.f) && (best = c)
        abs(c.f) < 1.0e-10 && return c
        if signbit(c.f) == signbit(ca.f)
            a, ca = u, c
        else
            b, cb = u, c
        end
    end
    return abs(best.f) < 1.0e-8 ? best : nothing
end

function _binary_composition(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

_maxnorm(f) = max(abs(f[1]), abs(f[2]))

function _derivative(plus, minus, center, h)
    if plus !== nothing && minus !== nothing
        return ((plus.f[1] - minus.f[1]) / (2.0 * h),
                (plus.f[2] - minus.f[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.f[1] - center.f[1]) / h,
                (plus.f[2] - center.f[2]) / h)
    elseif minus !== nothing
        return ((center.f[1] - minus.f[1]) / h,
                (center.f[2] - minus.f[2]) / h)
    end
    return nothing
end

function _bubble_newton(evaluate, u, w)
    current = evaluate(u, w)
    current === nothing && return nothing
    for iteration in 1:65
        merit = _maxnorm(current.f)
        merit < 2.0e-9 && return current
        h = 1.0e-4
        dp = _derivative(evaluate(u + h, w), evaluate(u - h, w), current, h)
        dy = _derivative(evaluate(u, w + h), evaluate(u, w - h), current, h)
        steps = Tuple{Float64,Float64}[]
        if dp !== nothing && dy !== nothing
            determinant = dp[1] * dy[2] - dy[1] * dp[2]
            if isfinite(determinant) && abs(determinant) > 1.0e-13
                du = (-current.f[1] * dy[2] + dy[1] * current.f[2]) / determinant
                dw = (dp[2] * current.f[1] - dp[1] * current.f[2]) / determinant
                if isfinite(du) && isfinite(dw)
                    push!(steps, (du, dw))
                end
            end
        end

        # Successive-substitution fallback: y_i K correction followed
        # by the bubble sum correction to pressure.
        l1 = log(current.y[1]) + current.f[1]
        l2 = log(current.y[2]) + current.f[2]
        lm = max(l1, l2)
        logsum = lm + log(exp(l1 - lm) + exp(l2 - lm))
        push!(steps, (logsum, current.f[1] - current.f[2]))

        accepted = false
        for (du0, dw0) in steps
            scale = max(1.0, abs(du0) / 1.5, abs(dw0) / 3.0)
            du, dw = du0 / scale, dw0 / scale
            alpha = 1.0
            for _ in 1:20
                trial_u, trial_w = u + alpha * du, w + alpha * dw
                trial = evaluate(trial_u, trial_w)
                if trial !== nothing &&
                   _maxnorm(trial.f) < merit * (1.0 - 1.0e-4 * alpha)
                    u, w, current = trial_u, trial_w, trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return _maxnorm(current.f) < 1.0e-8 ? current : nothing
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false, message=message)
end

# A corresponding-states estimate used only to initialize the nonlinear
# solver when a pure component has no saturation at the requested T.
function _pressure_guess(T, m, sigma, epsilon)
    tc = max(epsilon * (0.8 + 0.5 * m), 1.0)
    k = _prepare(tc, [1.0], [m], [sigma], [epsilon], zeros(1, 1))
    pc = 0.03 * R * tc / k.c
    return max(1.0e-12, pc * exp(clamp(5.0 * (1.0 - tc / T), -60.0, 30.0)))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid equilibrium. Solves both component
fugacity equalities using separately bracketed liquid and vapor density
roots. Exact pure endpoints are supported. Unresolved or single-phase
conditions return converged=false and NaN results.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    length(p.x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))

    active = findall(t -> t > 0.0, p.x)
    if length(active) == 1
        i = active[1]
        sat = _pure_saturation(T, p.m[i], p.sigma[i], p.epsilon[i])
        sat === nothing &&
            return _failed_bubble("no resolved pure-component coexistence at this temperature")
        return (P_Pa=sat.P, y_vapor=copy(p.x),
                rho_liquid_mol_m3=sat.liquid, rho_vapor_mol_m3=sat.vapor,
                converged=true, message="converged pure endpoint")
    end

    kl = _prepare(T, p)
    bounds_l = _boundaries(kl)
    bounds_l === nothing &&
        return _failed_bubble("could not resolve the liquid isotherm")
    kxl = _composition_kernels(kl)

    # Local cache avoids rescanning the vapor isotherm when only pressure
    # changes in Newton differences or line searches.
    cache = Dict{Float64,Any}()
    function evaluate(u, w)
        isfinite(u) && isfinite(w) && -690.0 < u < 690.0 && abs(w) < 650.0 ||
            return nothing
        pressure = exp(u)
        y = _binary_composition(w)
        rv = if haskey(cache, w)
            cache[w]
        else
            kv = _prepare(T, y, p.m, p.sigma, p.epsilon, p.kij)
            data = (k=kv, kx=_composition_kernels(kv), bounds=_boundaries(kv))
            length(cache) > 512 && empty!(cache)
            cache[w] = data
            data
        end
        roots_l = _density_roots(kl, pressure, bounds_l)
        roots_v = _density_roots(rv.k, pressure, rv.bounds)
        isempty(roots_l) && return nothing
        isempty(roots_v) && return nothing
        el, ev = last(roots_l), first(roots_v)
        rho_l, rho_v = el / kl.c, ev / rv.k.c
        rho_l > rho_v * (1.0 + 1.0e-6) || return nothing
        fl = _fugacity(kl, kxl, el)
        fv = _fugacity(rv.k, rv.kx, ev)
        (fl === nothing || fv === nothing) && return nothing
        f = (log(p.x[1]) + fl.lnphi[1] - log(y[1]) - fv.lnphi[1],
             log(p.x[2]) + fl.lnphi[2] - log(y[2]) - fv.lnphi[2])
        all(isfinite, f) || return nothing
        return (f=f, P=pressure, y=y, liquid=rho_l, vapor=rho_v)
    end

    ps = zeros(2)
    for i in 1:2
        sat = _pure_saturation(T, p.m[i], p.sigma[i], p.epsilon[i])
        ps[i] = sat === nothing ?
                _pressure_guess(T, p.m[i], p.sigma[i], p.epsilon[i]) : sat.P
    end
    p0 = sum(p.x .* ps)
    u0 = log(p0)
    w0 = log(p.x[1]) + log(ps[1]) - log(p.x[2]) - log(ps[2])
    wx = log(p.x[1]) - log(p.x[2])
    for factor in (1.0, 0.5, 2.0, 0.15, 5.0, 0.03, 15.0)
        for wseed in (w0, w0 + 2.0, w0 - 2.0, wx)
            solution = _bubble_newton(evaluate, u0 + log(factor), wseed)
            solution === nothing && continue
            y = solution.y ./ sum(solution.y)
            return (P_Pa=solution.P, y_vapor=y,
                    rho_liquid_mol_m3=solution.liquid,
                    rho_vapor_mol_m3=solution.vapor, converged=true,
                    message="converged",
                    max_log_fugacity_residual=_maxnorm(solution.f))
        end
    end
    return _failed_bubble("no separated vapor-liquid solution resolved by the multistart solver")
end

end