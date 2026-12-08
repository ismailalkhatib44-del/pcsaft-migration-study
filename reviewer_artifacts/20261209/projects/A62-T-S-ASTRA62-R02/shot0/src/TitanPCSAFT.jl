module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const DERIVATIVE_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1.
# Each tuple holds the three chain-length coefficients for one power of eta.
const A_TABLE = (
    (   0.9105631445,  -0.3084016918, -0.0906148351),
    (   0.6361281449,   0.1860531159,  0.4527842806),
    (   2.6861347891,  -2.5030047259,  0.5962700728),
    ( -26.547362491,   21.419793629,  -1.7241829131),
    (  97.759208784,  -65.255885330,  -4.1302112531),
    (-159.59154087,    83.318680481,  13.776631870),
    (  91.297774084,  -33.746922930,  -8.6728470368)
)

const B_TABLE = (
    (   0.7240946941,   -0.5755498075,   0.0976883116),
    (   2.2382791861,    0.6995095521,  -0.2557574982),
    (  -4.0025849485,    3.8925673390,  -9.1558561530),
    ( -21.003576815,   -17.215471648,   20.642075974),
    (  26.855641363,   192.67226447,   -38.804430052),
    ( 206.55133841,   -161.82646165,    93.626774077),
    (-355.60235612,   -165.20769346,   -29.666905585)
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(values, label)
    (values isa AbstractVector || values isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64[v for v in values]
    all(isfinite, result) ||
        throw(ArgumentError("$label contains a nonfinite value"))
    return result
end

function _positive_vector(values, n, label)
    v = _vector(values, label)
    length(v) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    all(t -> t > 0.0, v) ||
        throw(ArgumentError("$label entries must be positive"))
    return v
end

function _inputs(x, m, sigma_A, epsilon_K, kij)
    fractions = _vector(x, "x")
    n = length(fractions)
    n in (1, 2) ||
        throw(ArgumentError("One or two components are required"))
    all(t -> 0.0 <= t <= 1.0, fractions) ||
        throw(ArgumentError("Mole fractions must lie in [0, 1]"))
    total = sum(fractions)
    abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    fractions ./= total

    segments = _positive_vector(m, n, "m")
    diameters = _positive_vector(sigma_A, n, "sigma_A")
    energies = _positive_vector(epsilon_K, n, "epsilon_K")

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    interactions = Matrix{Float64}(kij)
    all(isfinite, interactions) ||
        throw(ArgumentError("kij is outside the supported numeric range"))

    for i in 1:n
        interactions[i, i] == 0.0 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:(i-1)
            interactions[i, j] == interactions[j, i] ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end

    # Pair factors are independent of temperature and composition.
    pair1 = zeros(n, n)
    pair2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = (diameters[i] + diameters[j]) / 2.0
        eij = sqrt(energies[i] * energies[j]) *
              (1.0 - interactions[i, j])
        factor = segments[i] * segments[j] * sij^3
        pair1[i, j] = factor * eij
        pair2[i, j] = factor * eij^2
    end
    all(isfinite, pair1) && all(isfinite, pair2) ||
        throw(ArgumentError("Overflow in segment pair parameters"))

    model = Model(segments, diameters, energies, pair1, pair2)
    return fractions, model
end

function _coefficients(table, mbar)
    u = (mbar - 1.0) / mbar
    v = u * (mbar - 2.0) / mbar
    return ntuple(i -> table[i][1] + u * table[i][2] +
                       v * table[i][3], 7)
end

# The same preparation routine accepts complex perturbations of T and x.
# The density conversion is eta = rho_mol_m3 * volume.
function _prepare(model::Model, T, x)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:n]

    mbar = zero(x[1])
    M1 = zero(x[1] * d[1])
    M2 = zero(M1)
    M3 = zero(M1)
    E1 = zero(x[1])
    E2 = zero(x[1])

    for i in 1:n
        xm = x[i] * model.m[i]
        mbar += xm
        M1 += xm * d[i]
        M2 += xm * d[i]^2
        M3 += xm * d[i]^3
        for j in 1:n
            xij = x[i] * x[j]
            E1 += xij * model.pair1[i, j]
            E2 += xij * model.pair2[i, j]
        end
    end

    volume = (pi / 6.0) * NUMBER_FACTOR * M3
    weights = [x[i] * (model.m[i] - 1.0) for i in 1:n]
    contact = [0.5 * d[i] * M2 / M3 for i in 1:n]
    a = _coefficients(A_TABLE, mbar)
    b = _coefficients(B_TABLE, mbar)

    # Factoring eta out of the dispersion terms removes the need for
    # separate molecular-density conversions during the root search.
    return (
        mbar = mbar,
        volume = volume,
        shape1 = 3.0 * M1 * M2 / M3,
        shape2 = M2^3 / M3^2,
        contact = contact,
        weights = weights,
        a = a,
        b = b,
        disp1 = 12.0 * E1 / (M3 * T),
        disp2 = 6.0 * mbar * E2 / (M3 * T^2)
    )
end

# Simultaneous Horner evaluation of I and d(eta*I)/deta.
@inline function _integral(coeff, eta)
    value = coeff[7] + zero(eta)
    derivative = 7.0 * coeff[7] + zero(eta)
    for i in 6:-1:1
        value = value * eta + coeff[i]
        derivative = derivative * eta + i * coeff[i]
    end
    return value, derivative
end

# C1 and C2 = dC1/deta. The compressibility expression is inverted.
@inline function _compressibility_terms(mbar, eta)
    q = 1.0 - eta
    t = 2.0 - eta
    f = eta * (8.0 - 2.0 * eta) / q^4
    g = eta * (20.0 + eta * (-27.0 + eta *
        (12.0 - 2.0 * eta))) / (q * t)^2
    C1 = 1.0 / (1.0 + mbar * f + (1.0 - mbar) * g)
    df = (8.0 + 20.0 * eta - 4.0 * eta^2) / q^5
    dg = (40.0 + eta * (-48.0 + eta *
         (12.0 + 2.0 * eta))) / (q * t)^3
    C2 = -C1^2 * (mbar * df + (1.0 - mbar) * dg)
    return C1, C2
end

@inline function _dispersion(c, eta)
    I1, J1 = _integral(c.a, eta)
    I2, J2 = _integral(c.b, eta)
    C1, C2 = _compressibility_terms(c.mbar, eta)
    ad = -eta * (c.disp1 * I1 + c.disp2 * C1 * I2)
    zd = -eta * (c.disp1 * J1 +
                 c.disp2 * (C1 * J2 + C2 * eta * I2))
    return ad, zd
end

# Reduced residual Helmholtz energy Ares/(RT), Appendix A.3-A.19.
# Moments are divided by M3 before introducing density. This avoids
# removable divisions by powers of eta in the dilute limit.
@inline function _helmholtz(c, eta)
    q = 1.0 - eta
    lq = log1p(-eta)
    ahc = c.shape1 * eta / q +
          c.shape2 * (eta / q^2 + lq) - c.mbar * lq
    for i in eachindex(c.weights)
        u = c.contact[i] * eta / q
        # g_ii = (1+u)(1+2u)/(1-eta), from equation A.7.
        lng = log1p(u) + log1p(2.0 * u) - lq
        ahc -= c.weights[i] * lng
    end
    ad, _ = _dispersion(c, eta)
    return ahc + ad
end

# Analytic density derivative, equations A.22-A.31.
@inline function _Z(c, eta)
    q = 1.0 - eta
    zhc = c.mbar * eta / q +
          c.shape1 * eta / q^2 +
          c.shape2 * eta^2 * (3.0 - eta) / q^3
    for i in eachindex(c.weights)
        u = c.contact[i] * eta / q
        logarithmic_derivative = eta / q +
            (u / q) * (1.0 / (1.0 + u) + 2.0 / (1.0 + 2.0 * u))
        zhc -= c.weights[i] * logarithmic_derivative
    end
    _, zd = _dispersion(c, eta)
    return 1.0 + zhc + zd
end

@inline _reduced_pressure(c, eta) = eta * _Z(c, eta)

# Complex-step differentiation has no subtraction of nearly equal
# function values. All perturbed kernels are analytic on the real
# physical domain. No perturbation is applied to a root solver.
@inline function _slope(c, eta)
    return imag(_reduced_pressure(c, complex(eta, DERIVATIVE_STEP))) /
           DERIVATIVE_STEP
end

function _temperature_derivative(model, T, x, rho)
    h = DERIVATIVE_STEP * T
    ct = _prepare(model, complex(T, h), x)
    return imag(_helmholtz(ct, rho * ct.volume)) / h
end

# For a binary, this is (partial a/partial x1 - partial a/partial x2)
# at fixed temperature and molar density, including the explicit
# derivative of the contact logarithm weights in equation A.4.
function _composition_derivative(model, T, x, rho)
    length(x) == 1 && return 0.0
    h = DERIVATIVE_STEP
    xc = ComplexF64[complex(x[1], h), complex(x[2], -h)]
    cx = _prepare(model, T, xc)
    return imag(_helmholtz(cx, rho * cx.volume)) / h
end

function _chemical_potentials(model, T, x, c, eta, Z)
    a = _helmholtz(c, eta)
    common = a + (Z - 1.0)
    if length(x) == 1
        return [common]
    end
    da = _composition_derivative(model, T, x, eta / c.volume)
    return [common + x[2] * da, common - x[1] * da]
end

function _check_context(c)
    isfinite(c.volume) && c.volume > 0.0 &&
        isfinite(c.disp1) && isfinite(c.disp2) &&
        isfinite(c.shape1) && isfinite(c.shape2) ||
        throw(DomainError(c.volume, "Invalid or unrepresentable EOS parameters"))
    return c
end

function _check_eta(eta)
    isfinite(eta) && 0.0 < eta <= ETA_MAX ||
        throw(DomainError(eta, "Packing fraction is outside the physical domain"))
    return eta
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a specified positive molar density.
Pressure is in Pa and residual Helmholtz energy is in J/mol.
The direct EOS also represents mechanically unstable homogeneous states.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    fractions, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _check_context(_prepare(model, T, fractions))
    eta = _check_eta(rho * c.volume)
    Z = _Z(c, eta)
    pressure = rho * R * T * Z
    A = R * T * _helmholtz(c, eta)
    all(isfinite, (pressure, Z, A)) ||
        throw(DomainError(eta, "Nonfinite pressure or Helmholtz energy"))
    return (P_Pa = pressure, Z = Z, Ares_J_mol = A, converged = true)
end

# Locate a zero of the isothermal pressure slope inside a sign bracket.
function _turning_point(c, left, right)
    fl = _slope(c, left)
    fr = _slope(c, right)
    fl == 0.0 && return left
    fr == 0.0 && return right
    signbit(fl) != signbit(fr) ||
        error("Pressure turning point is not bracketed")
    for _ in 1:80
        mid = (left + right) / 2.0
        (mid == left || mid == right) && break
        fm = _slope(c, mid)
        isfinite(fm) || error("Nonfinite pressure derivative")
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return (left + right) / 2.0
end

# Refine a sampled local extremum of the pressure slope. A narrow
# negative-slope interval can otherwise disappear between grid points
# on an isotherm very close to its critical temperature.
function _slope_extremum(c, left, right, direction)
    for _ in 1:42
        u = left + (right - left) / 3.0
        v = right - (right - left) / 3.0
        if direction * _slope(c, u) < direction * _slope(c, v)
            right = v
        else
            left = u
        end
    end
    return (left + right) / 2.0
end

function _branches(c)
    N = 384
    grid = [ETA_MAX * (i / N)^2 for i in 0:N]
    slopes = [_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        error("Nonfinite isothermal pressure derivative")

    turns = Float64[]
    for i in 1:N
        if slopes[i] == 0.0
            push!(turns, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i+1])
            push!(turns, _turning_point(c, grid[i], grid[i+1]))
        end
    end

    for i in 2:N
        f0, f1, f2 = slopes[i-1], slopes[i], slopes[i+1]
        direction = 0.0
        if f0 > f1 && f2 > f1 && f1 > 0.0
            direction = 1.0
        elseif f0 < f1 && f2 < f1 && f1 < 0.0
            direction = -1.0
        end
        if direction != 0.0
            extremum = _slope_extremum(c, grid[i-1], grid[i+1], direction)
            if direction * _slope(c, extremum) < 0.0
                push!(turns, _turning_point(c, grid[i-1], extremum))
                push!(turns, _turning_point(c, extremum, grid[i+1]))
            end
        end
    end

    sort!(turns)
    boundaries = Float64[0.0]
    for e in turns
        if e > boundaries[end] + 1.0e-13 && e < ETA_MAX - 1.0e-13
            push!(boundaries, e)
        end
    end
    push!(boundaries, ETA_MAX)

    result = Tuple{Float64,Float64}[]
    for i in 1:(length(boundaries)-1)
        lo, hi = boundaries[i], boundaries[i+1]
        if _slope(c, (lo + hi) / 2.0) > 0.0
            push!(result, (lo, hi))
        end
    end
    isempty(result) && error("No mechanically stable density interval")
    return result
end

# Invert eta*Z on an increasing interval. Bisection retains the
# selected branch even when a Newton step would cross a spinodal.
function _invert(c, target, left, right)
    fl = _reduced_pressure(c, left) - target
    fr = _reduced_pressure(c, right) - target
    fl == 0.0 && return left
    fr == 0.0 && return right
    fl < 0.0 && fr > 0.0 ||
        error("Pressure is outside the requested density interval")

    if left == 0.0 && target > 0.0 && 2.0 * target < right
        probe = 2.0 * target
        fp = _reduced_pressure(c, probe) - target
        if fp > 0.0
            right = probe
            fr = fp
        elseif fp < 0.0
            left = probe
            fl = fp
        else
            return probe
        end
    end

    for _ in 1:120
        mid = (left + right) / 2.0
        (mid == left || mid == right) && break
        fm = _reduced_pressure(c, mid) - target
        isfinite(fm) || error("Nonfinite pressure during density inversion")
        fm == 0.0 && return mid
        if fm > 0.0
            right = mid
            fr = fm
        else
            left = mid
            fl = fm
        end
        if right - left <= 4.0 * eps(right)
            break
        end
    end
    return abs(fl) <= abs(fr) ? left : right
end

function _density_roots(c, target, intervals)
    roots = Float64[]
    for (lo, hi) in intervals
        pl = _reduced_pressure(c, lo)
        ph = _reduced_pressure(c, hi)
        if pl <= target <= ph
            e = _invert(c, target, lo, hi)
            if e > 0.0 && _slope(c, e) >= -1.0e-10
                residual = abs(_reduced_pressure(c, e) - target)
                tolerance = max(2.0e-10 * target,
                                5.0e-13 * e * max(1.0, c.mbar))
                residual <= tolerance ||
                    error("Density inversion failed pressure closure")
                push!(roots, e)
            end
        end
    end
    return roots
end

function _select_density(c, target, phase)
    roots = _density_roots(c, target, _branches(c))
    isempty(roots) &&
        throw(DomainError(target, "No admissible density root for this pressure"))
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # Residual Gibbs energy at common T, P and composition, A.50.
    best = first(roots)
    gmin = Inf
    for e in roots
        z = target / e
        g = _helmholtz(c, e) + (z - 1.0) - log(z)
        if g < gmin
            best = e
            gmin = g
        end
    end
    isfinite(gmin) || error("Could not compare Gibbs energies of density roots")
    return best
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. `phase` is `"stable"`, `"vapor"` or
`"liquid"`. The returned `Sres_J_mol_K` uses the ideal gas at the same
temperature and molar density. `Sres_TP_J_mol_K` uses the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))
    fractions, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _positive_vector(molar_mass_g_mol, length(fractions),
                              "molar_mass_g_mol")
    c = _check_context(_prepare(model, T, fractions))
    target = P * c.volume / (R * T)
    isfinite(target) && target > 0.0 ||
        throw(DomainError(P, "Unrepresentable reduced pressure"))

    eta = _select_density(c, target, phase)
    rho = eta / c.volume
    # Use pressure closure for Z to retain accuracy at very low liquid Z.
    Z = P / (rho * R * T)
    a = _helmholtz(c, eta)
    daT = _temperature_derivative(model, T, fractions, rho)
    mu = _chemical_potentials(model, T, fractions, c, eta, Z)
    lnphi = mu .- log(Z)

    A = R * T * a
    H = R * T * ((Z - 1.0) - T * daT)
    S = -R * (a + T * daT)
    Stp = S + R * log(Z)
    mixture_mass = sum(fractions .* masses) * 1.0e-3
    rho_mass = rho * mixture_mass

    all(isfinite, (rho, rho_mass, Z, A, H, S, Stp)) &&
        all(isfinite, lnphi) ||
        error("Nonfinite thermodynamic property")
    return (
        rho_mol_m3 = rho,
        rho_kg_m3 = rho_mass,
        Z = Z,
        Ares_J_mol = A,
        Hres_J_mol = H,
        Sres_J_mol_K = S,
        Sres_TP_J_mol_K = Stp,
        lnphi = lnphi,
        mu_res_RT = mu,
        eta = eta,
        converged = true
    )
end

# Binary vapor composition in logarithmic coordinates.
# s is log((y1/x1)/(y2/x2)). L normalizes the two vapor fractions.
function _vapor_composition(x, s)
    if x[1] == 0.0
        return [0.0, 1.0], 0.0
    elseif x[2] == 0.0
        return [1.0, 0.0], s
    end
    t1 = log(x[1]) + s
    t2 = log(x[2])
    shift = max(t1, t2)
    v1 = exp(t1 - shift)
    v2 = exp(t2 - shift)
    denom = v1 + v2
    return [v1 / denom, v2 / denom], shift + log(denom)
end

# Solve equality of the two chemical potentials. At equal pressure,
# log(x_i*rho_L) + mu_i^res,L/(RT) equals its vapor counterpart.
# q = log(rho_V * volume_L). Pressure is eliminated by inversion of
# the dense branch at the pressure calculated for the trial vapor.
function _bubble_residual(model, T, x, cl, interval, q, s)
    isfinite(q) && isfinite(s) && -700.0 < q < 3.0 || return nothing
    abs(s) < 1400.0 || return nothing
    y, L = _vapor_composition(x, s)
    cv = _prepare(model, T, y)
    relative_density = exp(q)
    ev = relative_density * cv.volume / cl.volume
    0.0 < ev < ETA_MAX || return nothing
    zv = _Z(cv, ev)
    isfinite(zv) && zv > 0.0 || return nothing
    pressure = relative_density * zv
    lo, hi = interval
    pmin = _reduced_pressure(cl, lo)
    pmax = _reduced_pressure(cl, hi)
    pressure <= pmax || return nothing

    # A continuation at the lower liquid bound permits a dilute
    # initial vapor even when the liquid spinodal pressure is positive.
    # A continued point is never accepted as a converged equilibrium.
    continued = pressure < pmin
    el = continued ? lo : _invert(cl, pressure, lo, hi)
    el > 0.0 || return nothing
    zl = continued ? _Z(cl, el) : pressure / el

    muv = _chemical_potentials(model, T, y, cv, ev, zv)
    mul = _chemical_potentials(model, T, x, cl, el, zl)
    base = q - log(el) - L
    f1 = base + s + muv[1] - mul[1]
    f2 = base + muv[2] - mul[2]
    all(isfinite, (f1, f2)) || return nothing

    return (
        f1 = f1, f2 = f2,
        norm = max(abs(f1), abs(f2)),
        pressure = pressure,
        y = y,
        el = el, ev = ev,
        cv = cv,
        ratio = relative_density / el,
        continued = continued
    )
end

function _bubble_column(model, T, x, cl, interval, q, s, base, column)
    h = 1.0e-5
    for _ in 1:6
        dq = column == 1 ? h : 0.0
        ds = column == 2 ? h : 0.0
        plus = _bubble_residual(model, T, x, cl, interval, q + dq, s + ds)
        minus = _bubble_residual(model, T, x, cl, interval, q - dq, s - ds)
        if plus !== nothing && minus !== nothing
            return ((plus.f1 - minus.f1) / (2.0 * h),
                    (plus.f2 - minus.f2) / (2.0 * h))
        elseif plus !== nothing
            return ((plus.f1 - base.f1) / h, (plus.f2 - base.f2) / h)
        elseif minus !== nothing
            return ((base.f1 - minus.f1) / h, (base.f2 - minus.f2) / h)
        end
        h *= 0.1
    end
    return nothing
end

function _verify_bubble(model, T, x, cl, result)
    result.continued && return nothing
    result.ratio < 1.0 - 1.0e-5 || return nothing
    _slope(cl, result.el) > 0.0 || return nothing
    _slope(result.cv, result.ev) > 0.0 || return nothing
    result.norm <= 2.0e-9 || return nothing

    # Confirm that the trial vapor belongs to the lowest-density
    # mechanically stable root and the liquid to the highest.
    pv_target = result.pressure * result.cv.volume / cl.volume
    vr = _density_roots(result.cv, pv_target, _branches(result.cv))
    lr = _density_roots(cl, result.pressure, _branches(cl))
    isempty(vr) && return nothing
    isempty(lr) && return nothing
    abs(first(vr) - result.ev) <= 2.0e-7 * result.ev || return nothing
    abs(last(lr) - result.el) <= 2.0e-7 * result.el || return nothing

    P = result.pressure * R * T / cl.volume
    rhoL = result.el / cl.volume
    rhoV = result.ev / result.cv.volume
    isfinite(P) && P > 0.0 && isfinite(rhoL) && isfinite(rhoV) ||
        return nothing
    return (
        P_Pa = P,
        y_vapor = result.y,
        rho_liquid_mol_m3 = rhoL,
        rho_vapor_mol_m3 = rhoV,
        converged = true
    )
end

function _bubble_newton(model, T, x, cl, interval, qstart, sstart)
    q, s = qstart, sstart
    base = _bubble_residual(model, T, x, cl, interval, q, s)
    base === nothing && return nothing

    for _ in 1:70
        if base.norm <= 2.0e-10 * max(0.01, 1.0 - base.ratio)
            return _verify_bubble(model, T, x, cl, base)
        end
        col1 = _bubble_column(model, T, x, cl, interval, q, s, base, 1)
        col2 = _bubble_column(model, T, x, cl, interval, q, s, base, 2)
        (col1 === nothing || col2 === nothing) && return nothing

        a, c = col1
        b, d = col2
        det = a * d - b * c
        isfinite(det) && abs(det) > 1.0e-14 || return nothing
        dq = (-d * base.f1 + b * base.f2) / det
        ds = (c * base.f1 - a * base.f2) / det
        all(isfinite, (dq, ds)) || return nothing

        # Limit a full Newton step in the two logarithmic variables.
        scale = max(1.0, abs(dq) / 2.5, abs(ds) / 6.0)
        dq /= scale
        ds /= scale
        accepted = false
        step = 1.0
        for _ in 1:25
            qnew = q + step * dq
            snew = s + step * ds
            trial = _bubble_residual(model, T, x, cl, interval, qnew, snew)
            if trial !== nothing && trial.ratio < 1.0 &&
               trial.norm < base.norm * (1.0 - 1.0e-4 * step)
                q, s = qnew, snew
                base = trial
                accepted = true
                break
            end
            step *= 0.5
        end
        if !accepted
            if base.norm <= 2.0e-9
                return _verify_bubble(model, T, x, cl, base)
            end
            return nothing
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point from equality of both
component fugacities and pressure. Returns the pressure in Pa, vapor mole
fractions and both molar densities. Throws an error if no distinct,
mechanically stable liquid-vapor solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, model = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("The bubble-point interface requires two components"))
    _positive_vector(molar_mass_g_mol, 2, "molar_mass_g_mol")
    cl = _check_context(_prepare(model, T, x))
    branches = _branches(cl)
    dense = last(branches)
    intervals = Tuple{Float64,Float64}[]

    if dense[1] > 0.0
        push!(intervals, dense)
    else
        # A mixture may have a monotone fixed-composition isotherm
        # while still separating into phases of different compositions.
        # Different lower bounds provide starting paths for that case.
        for floor_eta in (0.18, 0.11, 0.055, 0.025)
            if floor_eta < dense[2]
                push!(intervals, (floor_eta, dense[2]))
            end
        end
    end

    for interval in intervals
        lo, hi = interval
        pmin = _reduced_pressure(cl, lo)
        pmax = _reduced_pressure(cl, hi)
        pmax > 0.0 || continue

        # Start from the fugacity of a low-pressure dense fluid and
        # an ideal vapor. Subsequent steps use the complete EOS.
        if pmin <= 0.0
            el0 = _invert(cl, 0.0, lo, hi)
        else
            el0 = min(hi, lo + min(0.02, 0.15 * (hi - lo)))
        end
        el0 > 0.0 || continue
        zl0 = _Z(cl, el0)
        mul0 = _chemical_potentials(model, T, x, cl, el0, zl0)
        s0 = mul0[1] - mul0[2]
        all(isfinite, (s0, mul0[2])) || continue
        y0, normalizer = _vapor_composition(x, s0)
        cv0 = _prepare(model, T, y0)
        qideal = log(el0) + mul0[2] + normalizer
        qcap = log(min(0.35 * el0, 0.055 * cl.volume / cv0.volume))
        q0 = min(qideal, qcap)

        starts = (
            (q0, s0),
            (q0 - 1.5, s0),
            (min(qideal, log(0.5 * el0)), 0.7 * s0),
            (log(0.04 * el0), s0),
            (log(0.18 * el0), 1.4 * s0),
            (log(0.08 * el0), 0.0),
            (log(0.3 * el0), 0.4 * s0),
            (q0, 2.0 * s0)
        )
        for (q, s) in starts
            answer = _bubble_newton(model, T, x, cl, interval, q, s)
            answer === nothing || return answer
        end
    end
    error("No distinct, mechanically stable binary bubble point converged at the specified temperature and composition")
end

end # module TitanPCSAFT