module ChainEOS

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const PACK = (pi / 6.0) * NA * 1.0e-30
const MAXETA = pi / (3.0 * sqrt(2.0))
const CS = 1.0e-20

# Gross and Sadowski (2001), Table 1.
# Coefficients are ordered by increasing polynomial power.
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

struct Components{N}
    m::NTuple{N,Float64}
    sigma::NTuple{N,Float64}
    energy::NTuple{N,Float64}
    k::Float64
end

# Input validation and conversion.

function _number(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    w = Float64(v)
    isfinite(w) || throw(ArgumentError("$label must be finite"))
    return w
end

function _positive(v, label)
    w = _number(v, label)
    w > 0.0 || throw(ArgumentError("$label must be positive"))
    return w
end

function _vector(v, n, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    length(v) == n ||
        throw(DimensionMismatch("$label must have $n entries"))
    return ntuple(i -> _positive(v[i], label), n)
end

function _interaction(kij, n)
    if kij isa AbstractMatrix
        size(kij) == (n, n) ||
            throw(DimensionMismatch("kij must be a $n by $n matrix"))
        matrix = kij
    elseif kij isa AbstractVector || kij isa Tuple
        length(kij) == n ||
            throw(DimensionMismatch("kij must have $n rows"))
        matrix = Matrix{Float64}(undef, n, n)
        for i in 1:n
            row = kij[i]
            (row isa AbstractVector || row isa Tuple) ||
                throw(ArgumentError("kij must contain matrix rows"))
            length(row) == n ||
                throw(DimensionMismatch("kij must have $n columns"))
            for j in 1:n
                matrix[i,j] = _number(row[j], "kij")
            end
        end
    else
        throw(ArgumentError("kij must be a matrix"))
    end

    for i in 1:n
        abs(_number(matrix[i,i], "diagonal kij")) <= 1.0e-14 ||
            throw(ArgumentError("kij must have zero diagonal"))
    end
    if n == 1
        return 0.0
    end
    k12 = _number(matrix[1,2], "kij")
    k21 = _number(matrix[2,1], "kij")
    isapprox(k12, k21, atol=1.0e-14, rtol=1.0e-12) ||
        throw(ArgumentError("kij must be symmetric"))
    return 0.5 * (k12 + k21)
end

function _inputs(T, x, m, sigma, energy, kij)
    temp = _positive(T, "temperature")
    (x isa AbstractVector || x isa Tuple) ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(DimensionMismatch("one or two components are required"))
    rawx = ntuple(i -> _number(x[i], "mole fraction"), n)
    all(v -> 0.0 <= v <= 1.0, rawx) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    total = sum(rawx)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx = ntuple(i -> rawx[i] / total, n)
    mm = _vector(m, n, "segment number")
    ss = _vector(sigma, n, "segment diameter")
    ee = _vector(energy, n, "segment energy")
    k = _interaction(kij, n)
    return temp, xx, Components(mm, ss, ee, k)
end

# Temperature and composition dependent quantities from Appendix A.
# Complex perturbations are supported for first derivatives.
function _mix(T, x, c::Components{N}) where {N}
    d = ntuple(i -> c.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * c.energy[i] / T)), N)
    w = ntuple(i -> x[i] * c.m[i], N)
    mb = sum(w)
    s1 = zero(T + x[1])
    s2 = zero(s1)
    s3 = zero(s1)
    e1 = zero(s1)
    e2 = zero(s1)

    for i in 1:N
        s1 += w[i] * d[i]
        s2 += w[i] * d[i]^2
        s3 += w[i] * d[i]^3
        for j in 1:N
            sij = (c.sigma[i] + c.sigma[j]) / 2.0
            eij = sqrt(c.energy[i] * c.energy[j])
            if i != j
                eij *= 1.0 - c.k
            end
            t = eij / T
            v = w[i] * w[j] * sij^3
            e1 += v * t
            e2 += v * t^2
        end
    end

    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)

    # Factoring out density gives a regular zero-density limit.
    h1 = 3.0 * s1 * s2 / s3
    h2 = s2^3 / s3^2
    q = ntuple(i -> d[i] * s2 / (2.0 * s3), N)
    links = ntuple(i -> x[i] * (c.m[i] - 1.0), N)

    return (b=PACK * s3, mb=mb, h1=h1, h2=h2,
            hlog=h2 - mb, q=q, links=links, ac=ac, bc=bc,
            disp1=-12.0 * e1 / s3, disp2=-6.0 * mb * e2 / s3)
end

# Simultaneous Horner evaluation of a polynomial and its derivative.
@inline function _poly(a, e)
    v = a[7]
    dv = zero(v + e)
    for j in 6:-1:1
        dv = dv * e + v
        v = v * e + a[j]
    end
    return v, dv
end

# Appendix A.11 and A.31.
@inline function _compress(mb, e)
    u = 1.0 - e
    v = u * (2.0 - e)
    f = e * (8.0 - 2.0 * e) / u^4
    g = e * (20.0 + e * (-27.0 + e * (12.0 - 2.0 * e))) / v^2
    c1 = inv(1.0 + mb * f + (1.0 - mb) * g)
    df = (8.0 + e * (20.0 - 4.0 * e)) / u^5
    dg = (40.0 + e * (-48.0 + e * (12.0 + 2.0 * e))) / v^3
    c2 = -c1^2 * (mb * df + (1.0 - mb) * dg)
    return c1, c2
end

# Real evaluations retain log1p accuracy at low density.
# Complex-step evaluations use the ordinary analytic logarithm.
@inline _logplus(z::Real) = log1p(z)
@inline _logplus(z::Complex) = log(one(z) + z)

# Reduced residual molar Helmholtz energy, Ares/(RT).
# The contact function is (1+t)(1+2t)/(1-eta).
function _helm(p, e)
    u = 1.0 - e
    lu = _logplus(-e)
    hc = p.h1 * e / u + p.h2 * e / u^2 + p.hlog * lu
    for i in 1:length(p.q)
        t = p.q[i] * e / u
        hc -= p.links[i] * (_logplus(t) + _logplus(2.0 * t) - lu)
    end
    i1, _ = _poly(p.ac, e)
    i2, _ = _poly(p.bc, e)
    c1, _ = _compress(p.mb, e)
    return hc + e * (p.disp1 * i1 + p.disp2 * c1 * i2)
end

# Analytic density derivative eta * d(Ares/RT)/deta.
function _zres(p, e)
    u = 1.0 - e
    hc = p.h1 * e / u^2 + p.h2 * e * (1.0 + e) / u^3 -
         p.hlog * e / u
    for i in 1:length(p.q)
        q = p.q[i]
        hc -= p.links[i] * e / u *
              (1.0 + q / (u + q * e) +
               2.0 * q / (u + 2.0 * q * e))
    end
    i1, di1 = _poly(p.ac, e)
    i2, di2 = _poly(p.bc, e)
    c1, c2 = _compress(p.mb, e)
    disp = e * (p.disp1 * (i1 + e * di1) +
                p.disp2 * (c1 * (i2 + e * di2) + e * c2 * i2))
    return hc + disp
end

@inline _pred(p, e) = e * (1.0 + _zres(p, e))

# Dimensionless isothermal pressure slope, (dP/drho)/(RT).
@inline function _slope(p, e)
    return imag(_pred(p, complex(e, CS))) / CS
end

# Binary composition derivative along (dx1,dx2) = (1,-1).
# This includes the explicit derivative of the chain-link weights.
function _composition_derivatives(T, rho, x, c::Components{2})
    xx = (complex(x[1], CS), complex(x[2], -CS))
    p = _mix(T, xx, c)
    e = rho * p.b
    return imag(_helm(p, e)) / CS, imag(_zres(p, e)) / CS
end

# T times the derivative of Ares/(RT) at fixed density and composition.
function _temperature_derivative(T, rho, x, c)
    p = _mix(complex(T, CS * T), x, c)
    return imag(_helm(p, rho * p.b)) / CS
end

# Density inversion in packing fraction.
# Reduced pressure is P*b/(RT), where eta = rho*b.

function _turning_point(p, a, b)
    positive = _slope(p, a) > 0.0
    for iteration in 1:70
        mid = (a + b) / 2.0
        (mid == a || mid == b) && break
        if (_slope(p, mid) > 0.0) == positive
            a = mid
        else
            b = mid
        end
    end
    return (a + b) / 2.0
end

# Locate a narrow negative-slope pocket near a critical isotherm.
function _minimum_slope(p, a, b)
    r = 0.6180339887498949
    u = b - r * (b - a)
    v = a + r * (b - a)
    fu = _slope(p, u)
    fv = _slope(p, v)
    for iteration in 1:46
        if fu < fv
            b = v
            v = u
            fv = fu
            u = b - r * (b - a)
            fu = _slope(p, u)
        else
            a = u
            u = v
            fu = fv
            v = a + r * (b - a)
            fv = _slope(p, v)
        end
    end
    return (a + b) / 2.0
end

function _branches(p)
    n = 224
    grid = [MAXETA * (i / n)^2 for i in 0:n]
    slopes = [_slope(p, e) for e in grid]
    all(isfinite, slopes) ||
        error("Nonfinite PC-SAFT pressure derivative")
    turns = Float64[]
    for i in 1:n
        if (slopes[i] > 0.0) != (slopes[i+1] > 0.0)
            push!(turns, _turning_point(p, grid[i], grid[i+1]))
        end
    end
    for i in 2:n
        if 0.0 < slopes[i] < 0.1 &&
           slopes[i] <= slopes[i-1] && slopes[i] < slopes[i+1] &&
           slopes[i-1] > 0.0 && slopes[i+1] > 0.0
            em = _minimum_slope(p, grid[i-1], grid[i+1])
            if _slope(p, em) < 0.0
                push!(turns, _turning_point(p, grid[i-1], em))
                push!(turns, _turning_point(p, em, grid[i+1]))
            end
        end
    end
    sort!(turns)
    bounds = Float64[0.0]
    append!(bounds, turns)
    push!(bounds, MAXETA)
    result = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds)-1)
        a, b = bounds[i], bounds[i+1]
        if b > a && _slope(p, (a + b) / 2.0) > 0.0
            push!(result, (a, b))
        end
    end
    isempty(result) && error("No mechanically stable density interval found")
    return result
end

# Safeguarded Newton iteration on one increasing pressure interval.
function _root(p, target, interval)
    a, b = interval
    fa = _pred(p, a) - target
    fb = _pred(p, b) - target
    if fa > 0.0 || fb < 0.0
        return nothing
    end
    fa == 0.0 && return a
    fb == 0.0 && return b
    e = a == 0.0 ? min(target, 0.9 * b) : (a + b) / 2.0
    best = e
    err = Inf
    for iteration in 1:110
        f = _pred(p, e) - target
        isfinite(f) || return nothing
        if abs(f) < err
            best = e
            err = abs(f)
        end
        if abs(f) <= 8.0e-15 * target
            return e
        end
        if f > 0.0
            b = e
        else
            a = e
        end
        mid = (a + b) / 2.0
        (mid == a || mid == b) && break
        slope = _slope(p, e)
        candidate = e - f / slope
        if !isfinite(candidate) || !(a < candidate < b) || candidate == e
            candidate = mid
        end
        e = candidate
    end
    if err <= max(2.0e-11 * target, 2.0e-13 * best)
        return best
    end
    return nothing
end

function _density(p, T, pressure, phase)
    target = pressure * p.b / (R * T)
    isfinite(target) && target > 0.0 ||
        error("Pressure is outside the representable range")
    roots = Float64[]
    for interval in _branches(p)
        e = _root(p, target, interval)
        if e !== nothing && e > 0.0 && _slope(p, e) >= -1.0e-10
            push!(roots, e)
        end
    end
    isempty(roots) &&
        error("No converged density root in the physical packing range")
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end

    # All roots share the ideal-gas Gibbs term at common T,P,x.
    best = first(roots)
    gbest = Inf
    for e in roots
        z = target / e
        g = _helm(p, e) + z - 1.0 - log(z)
        if g < gbest
            best = e
            gbest = g
        end
    end
    isfinite(gbest) || error("Could not compare density roots")
    return best
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous PC-SAFT equation at fixed molar density.
The zero-density limit is supported. Finite negative pressures on the
homogeneous isotherm are returned without performing a phase split.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, c = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _number(rho_mol_m3, "molar density")
    rho >= 0.0 || throw(ArgumentError("molar density cannot be negative"))
    p = _mix(T, xx, c)
    e = rho * p.b
    0.0 <= e <= MAXETA ||
        throw(DomainError(e, "packing fraction exceeds the physical range"))
    z = 1.0 + _zres(p, e)
    a = R * T * _helm(p, e)
    pressure = rho * R * T * z
    all(isfinite, (z, a, pressure)) ||
        error("Nonfinite fixed-density result")
    return (P_Pa=pressure, Z=z, Ares_J_mol=a, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Invert the homogeneous equation of state. Phase may be "vapor",
"liquid" or "stable". Sres_J_mol_K uses the ideal-gas reference
at equal temperature and density. Sres_TP_J_mol_K gives the
equal-temperature, equal-pressure departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, c = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    mass = _vector(molar_mass_g_mol, length(xx), "molar mass")
    (phase isa AbstractString && phase in ("stable", "vapor", "liquid")) ||
        throw(ArgumentError("phase must be stable, vapor or liquid"))

    p = _mix(T, xx, c)
    e = _density(p, T, pressure, phase)
    rho = e / p.b
    z = pressure / (rho * R * T)
    z > 0.0 || error("Nonpositive compressibility at the selected root")
    a = _helm(p, e)
    tda = _temperature_derivative(T, rho, xx, c)
    ares = R * T * a
    hres = R * T * (z - 1.0 - tda)
    sres = -R * (a + tda)
    sres_tp = sres + R * log(z)
    gres = a + (z - 1.0) - log(z)

    if length(xx) == 1
        lnphi = [gres]
    else
        dx, _ = _composition_derivatives(T, rho, xx, c)
        lnphi = [gres + xx[2] * dx, gres - xx[1] * dx]
    end

    mw = 0.0
    for i in 1:length(xx)
        mw += xx[i] * mass[i]
    end
    rhomass = rho * mw * 1.0e-3

    all(isfinite, (rho, z, ares, hres, sres, sres_tp, rhomass, gres)) &&
        all(isfinite, lnphi) || error("Nonfinite homogeneous state")

    return (rho_mol_m3=rho, rho_kg_m3=rhomass,
            molar_density_mol_m3=rho, mass_density_kg_m3=rhomass,
            Z=z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=sres_tp,
            Gres_J_mol=R * T * gres, lnphi=lnphi, converged=true)
end

# Binary isothermal vapor-liquid equilibrium.
#
# Unknowns are log liquid density, log vapor density and the change
# in composition log odds. Chemical potentials are evaluated in density
# variables, allowing trial liquid pressures to cross zero.

function _vapor_composition(x, l)
    if x[1] == 0.0 || x[2] == 0.0
        return x, 0.0
    end
    shift = max(0.0, l)
    a = x[1] * exp(l - shift)
    b = x[2] * exp(-shift)
    s = a + b
    return (a / s, b / s), shift + log(s)
end

function _phase_data(T, rho, x, c, p)
    e = rho * p.b
    (isfinite(e) && 0.0 < e < MAXETA) || return nothing
    z = 1.0 + _zres(p, e)
    slope = _slope(p, e)
    (isfinite(z) && isfinite(slope) && slope > 0.0) || return nothing
    a = _helm(p, e)
    dx, zx = _composition_derivatives(T, rho, x, c)
    all(isfinite, (a, dx, zx)) || return nothing
    return (rho=rho, eta=e, z=z, slope=slope, a=a, dx=dx, zx=zx)
end

# Differentiate the composition derivative for the Newton Jacobian.
# The signed composition extension only evaluates the analytic model.
function _curvature(T, rho, y, c)
    mb = y[1] * c.m[1] + y[2] * c.m[2]
    scale = min(1.0, mb / maximum(c.m))
    h = 1.0e-5 * scale
    yp = (y[1] + h, y[2] - h)
    ym = (y[1] - h, y[2] + h)
    ap, _ = _composition_derivatives(T, rho, yp, c)
    am, _ = _composition_derivatives(T, rho, ym, c)
    return (ap - am) / (2.0 * h)
end

function _bubble_residual(T, x, c, pl, rl, rv, l)
    if !(isfinite(rl) && isfinite(rv) && isfinite(l) &&
         rl > rv > 0.0 && rv / rl < 1.0 - 1.0e-8 && abs(l) < 700.0)
        return nothing
    end
    y, lognorm = _vapor_composition(x, l)
    pv = _mix(T, y, c)
    liquid = _phase_data(T, rl, x, c, pl)
    liquid === nothing && return nothing
    vapor = _phase_data(T, rv, y, c, pv)
    vapor === nothing && return nothing
    vapor.z > 0.0 || return nothing

    ratio = rv / rl
    pressure_error = liquid.z - ratio * vapor.z
    base = log(rl / rv) + (liquid.a - vapor.a) +
           (liquid.z - vapor.z)
    endpoint = x[1] == 0.0 || x[2] == 0.0

    if endpoint
        weighted = base
        difference = 0.0
    else
        weighted = base + lognorm - y[1] * l +
                   (y[1] - x[1]) * liquid.dx
        difference = liquid.dx - vapor.dx - l
    end
    merit = max(abs(weighted), abs(difference), 3.0 * abs(pressure_error))
    isfinite(merit) || return nothing
    return (liquid=liquid, vapor=vapor, y=y, pv=pv, ratio=ratio,
            E=pressure_error, W=weighted, D=difference, merit=merit,
            endpoint=endpoint)
end

# Eliminate the pressure differential using the vapor-composition
# weighted sum of chemical-potential differentials.
function _bubble_step(T, x, c, f)
    L, V = f.liquid, f.vapor
    y = f.y
    r = f.ratio
    sl = L.slope + (y[1] - x[1]) * L.zx
    denom = L.slope - r * sl
    abs(denom) > 1.0e-14 || return nothing
    dl = (r * f.W - f.E) / denom
    u = f.W + sl * dl
    if f.endpoint
        dv = u / V.slope
        dy = 0.0
    else
        yy = y[1] * y[2]
        axx = _curvature(T, V.rho, y, c)
        g = 1.0 + yy * axx
        det = V.slope * g - yy * V.zx^2
        abs(det) > 1.0e-14 || return nothing
        v = f.D + L.zx * dl
        dv = (u * g - yy * V.zx * v) / det
        dy = (V.slope * v - V.zx * u) / det
    end
    all(isfinite, (dl, dv, dy)) || return nothing
    return dl, dv, dy
end

function _locally_stable(T, z, c, data)
    yprod = z[1] * z[2]
    yprod == 0.0 && return true
    axx = _curvature(T, data.rho, z, c)
    return 1.0 + yprod * (axx - data.zx^2 / data.slope) > 0.0
end

function _bubble_result(T, x, c, pl, intervals, f)
    L, V = f.liquid, f.vapor
    if f.ratio > 1.0 - 1.0e-5 || L.z <= 0.0
        return nothing
    end
    pressure = R * T * V.rho * V.z
    (isfinite(pressure) && pressure > 0.0) || return nothing

    # Reject coalesced roots and intermediate density branches.
    _locally_stable(T, x, c, L) || return nothing
    _locally_stable(T, f.y, c, V) || return nothing
    target_l = pressure * pl.b / (R * T)
    target_v = pressure * f.pv.b / (R * T)
    el = _root(pl, target_l, last(intervals))
    el === nothing && return nothing
    ev = _root(f.pv, target_v, first(_branches(f.pv)))
    ev === nothing && return nothing
    abs(el - L.eta) <= 2.0e-7 * L.eta || return nothing
    abs(ev - V.eta) <= 2.0e-7 * V.eta || return nothing

    return (P_Pa=pressure, y_vapor=[f.y[1], f.y[2]],
            rho_liquid_mol_m3=L.rho, rho_vapor_mol_m3=V.rho,
            converged=true)
end

function _bubble_newton(T, x, c, pl, intervals, rl, rv, l)
    f = _bubble_residual(T, x, c, pl, rl, rv, l)
    f === nothing && return nothing
    for iteration in 1:65
        delta = _bubble_step(T, x, c, f)
        delta === nothing && return nothing
        dl, dv, dy = delta
        if abs(f.W) < 2.0e-10 && abs(f.D) < 2.0e-10 &&
           abs(f.E) < max(8.0e-14, 2.0e-11 * f.ratio * f.vapor.z) &&
           abs(f.E) <= 2.0e-5 * f.ratio * f.vapor.z &&
           max(abs(dl), abs(dv), abs(dy)) < 2.0e-7
            return _bubble_result(T, x, c, pl, intervals, f)
        end
        alpha = min(1.0, 0.22 / max(abs(dl), 1.0e-30),
                    1.5 / max(abs(dv), 1.0e-30),
                    4.0 / max(abs(dy), 1.0e-30))
        accepted = false
        for backtrack in 1:24
            rln = rl * exp(alpha * dl)
            rvn = rv * exp(alpha * dv)
            ln = l + alpha * dy
            trial = _bubble_residual(T, x, c, pl, rln, rvn, ln)
            if trial !== nothing &&
               trial.merit < f.merit * (1.0 - 1.0e-4 * alpha)
                rl, rv, l = rln, rvn, ln
                f = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Find a mechanically admissible vapor starting density.
function _bubble_seed(T, x, c, pl, intervals, rl, ratio, l)
    isfinite(l) && isfinite(ratio) || return nothing
    l = clamp(l, -600.0, 600.0)
    y, _ = _vapor_composition(x, l)
    pv = _mix(T, y, c)
    rv = min(rl * clamp(ratio, 1.0e-18, 0.92), 0.22 / pv.b)
    for j in 1:25
        ev = rv * pv.b
        if _slope(pv, ev) > 0.0 && 1.0 + _zres(pv, ev) > 0.0
            return _bubble_newton(T, x, c, pl, intervals, rl, rv, l)
        end
        rv *= 0.6
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble point from equality of pressure
and component fugacities. A pure endpoint represents saturation of
the present component. Failure to find distinct stable phases is
reported with converged=false and NaN properties.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, c = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(DimensionMismatch("bubble_point requires two components"))
    _vector(molar_mass_g_mol, 2, "molar mass")
    pl = _mix(T, x, c)
    intervals = _branches(pl)
    dense = last(intervals)
    lower = _pred(pl, dense[1])
    upper = _pred(pl, dense[2])
    endpoint = x[1] == 0.0 || x[2] == 0.0

    # Reduced pressure starting points also cover mixtures with
    # a positive liquid spinodal pressure.
    targets = Float64[max(1.0e-10, lower + 1.0e-5)]
    append!(targets, [0.001, 0.004, 0.010, 0.020, 0.032, 0.048,
                      0.070, 0.100, 0.145, 0.210, 0.310, 0.480,
                      0.750, 1.150, 1.800])
    if lower > 0.0
        append!(targets, [lower + 0.001, lower + 0.01,
                          lower + 0.05, lower + 0.2])
    end

    # Ideal-vapor estimates from liquid residual chemical potentials.
    seeds = Tuple{Float64,Float64,Float64,Float64}[]
    for target in targets
        lower < target < upper || continue
        el = _root(pl, target, dense)
        el === nothing && continue
        el > 0.004 || continue
        rl = el / pl.b
        L = _phase_data(T, rl, x, c, pl)
        L === nothing && continue
        l0 = endpoint ? 0.0 : L.dx
        _, lognorm = _vapor_composition(x, l0)
        logratio = L.a + L.z - 1.0 + lognorm
        idealratio = exp(clamp(logratio, -40.0, 0.0))
        pratio = clamp(L.z / 0.8, 1.0e-12, 0.85)
        push!(seeds, (rl, idealratio, pratio, l0))
        result = _bubble_seed(T, x, c, pl, intervals, rl, idealratio, l0)
        result !== nothing && return result
        result = _bubble_seed(T, x, c, pl, intervals, rl, pratio, l0)
        result !== nothing && return result
    end

    # Additional starts for nonideal vapor compositions.
    for (rl, idealratio, pratio, l0) in seeds
        guesses = endpoint ? (0.0,) :
                  (0.5 * l0, 1.4 * l0, 0.0, 2.0, -2.0, 5.0, -5.0)
        for l in guesses
            for ratio in (pratio, 0.08, 0.35, 0.70)
                result = _bubble_seed(T, x, c, pl, intervals, rl, ratio, l)
                result !== nothing && return result
            end
        end
    end

    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false)
end

end