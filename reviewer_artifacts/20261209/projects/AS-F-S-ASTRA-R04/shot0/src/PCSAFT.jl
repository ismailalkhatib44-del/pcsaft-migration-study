module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_MAX * (1.0 - 1.0e-9)
const CS_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Index 1 corresponds to power zero.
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

function _scalar(v, name; positive=false, nonnegative=false)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    isfinite(z) || throw(ArgumentError("$name must be finite"))
    positive && z <= 0.0 && throw(ArgumentError("$name must be positive"))
    nonnegative && z < 0.0 && throw(ArgumentError("$name must be nonnegative"))
    return z
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) || throw(ArgumentError("$name must contain real values"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _scalar(T, "temperature"; positive=true)
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one (tolerance 1e-8)"))
    xx ./= sx

    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("parameter vectors must match composition"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    all(z -> z isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-14 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return t, xx, Parameters(mm, ss, ee, kk)
end

function _masses(molar_mass, n)
    mm = _vector(molar_mass, "molar_mass_g_mol")
    length(mm) == n || throw(DimensionMismatch("molar masses must match composition"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

# This function intentionally does not normalize x: unconstrained composition
# derivatives are needed in the residual chemical potential, Eq. A.33.
function _prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s = ntuple(j -> sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    mbar = s[1]
    f = (mbar - 1.0) / mbar
    g = f * (mbar - 2.0) / mbar
    aa = ntuple(i -> A0[i] + f * A1[i] + g * A2[i], 7)
    bb = ntuple(i -> B0[i] + f * B1[i] + g * B2[i], 7)
    M1 = zero(T + mbar)
    M2 = zero(T + mbar)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        M1 += w * eij
        M2 += w * eij^2
    end
    rhoscale = 6.0 / (pi * NUMBER_DENSITY_FACTOR * s[4])
    return (T=T, x=x, p=p, d=d, s=s, mbar=mbar,
            aa=aa, bb=bb, M1=M1, M2=M2, rhoscale=rhoscale)
end

function _poly_derivative(coef, eta)
    v = coef[7] + zero(eta)
    dv = zero(v)
    for i in 6:-1:1
        dv = dv * eta + v
        v = v * eta + coef[i]
    end
    return v, dv
end

# The only thermodynamic kernel. rho is mol/m^3. It is analytic in T, rho and
# independently varied mole fractions, allowing subtraction-free derivatives.
function _eos(c, rho)
    number_density = rho * NUMBER_DENSITY_FACTOR
    q = (pi / 6.0) * number_density
    s0, s1, s2, s3 = c.s
    eta = q * s3
    z2 = q * s2
    u = 1.0 - eta

    # Algebraic rearrangement of A.6 avoids division by density and remains
    # regular at rho=0, including for complex-step derivatives.
    ratio = s2^3 / (s0 * s3^2)
    ahs = 3.0 * q * s1 * s2 / (s0 * u) +
          ratio * eta / u^2 + (ratio - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * q * s1 * s2 / (s0 * u^2) +
          (3.0 - eta) * q^2 * s2^3 / (s0 * u^3)

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        gm1 = eta / u + 3.0 * h * z2 / u^2 +
              2.0 * h^2 * z2^2 / u^3
        contact = 1.0 + gm1
        rhodg = eta / u^2 +
                h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                h^2 * (4.0 * z2^2 / u^3 + 6.0 * z2^2 * eta / u^4)
        w = c.x[i] * (c.p.m[i] - 1.0)
        ahc -= w * log1p(gm1)
        zhc -= w * rhodg / contact
    end

    I1, dI1 = _poly_derivative(c.aa, eta)
    I2, dI2 = _poly_derivative(c.bb, eta)
    denom = 1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
            (1.0 - c.mbar) *
            (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
            (u * (2.0 - eta))^2
    C1 = 1.0 / denom
    C2 = -C1^2 * (
        c.mbar * (8.0 + 20.0 * eta - 4.0 * eta^2) / u^5 +
        (1.0 - c.mbar) *
        (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
        (u * (2.0 - eta))^3)

    adisp = -2.0 * pi * number_density * I1 * c.M1 -
             pi * number_density * c.mbar * C1 * I2 * c.M2
    zdisp = -2.0 * pi * number_density * (I1 + eta * dI1) * c.M1 -
             pi * number_density * c.mbar *
             (C1 * (I2 + eta * dI2) + C2 * eta * I2) * c.M2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta,
            ahc=ahc, adisp=adisp)
end

function _pressure_eta(c, eta)
    rho = eta * c.rhoscale
    return R * c.T * rho * _eos(c, rho).Z
end

# d(eta*Z)/deta; its sign is the sign of dP/drho.
function _slope(c, eta)
    zeta = complex(eta, CS_STEP)
    e = _eos(c, zeta * c.rhoscale)
    return imag(zeta * e.Z) / CS_STEP
end

# Residual chemical potentials divided by RT (or by kT per molecule).
function _chemical(c, rho)
    e = _eos(c, rho)
    n = length(c.x)
    n == 1 && return [e.a + e.Z - 1.0]
    derivatives = zeros(n)
    for k in 1:n
        xx = ComplexF64.(c.x)
        xx[k] += im * CS_STEP
        cc = _prepare(c.T, xx, c.p)
        derivatives[k] = imag(_eos(cc, rho).a) / CS_STEP
    end
    average = sum(c.x .* derivatives)
    return [e.a + e.Z - 1.0 + derivatives[k] - average for k in 1:n]
end

function _bisect(f, a, b, fa=f(a), fb=f(b))
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    for unused in 1:100
        mid = (a + b) / 2.0
        fm = f(mid)
        if fm == 0.0 || b - a <= 8.0 * eps(Float64) * max(abs(mid), 1.0e-12)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return (a + b) / 2.0
end

function _golden_minimum(f, a, b)
    fraction = (sqrt(5.0) - 1.0) / 2.0
    x1 = b - fraction * (b - a)
    x2 = a + fraction * (b - a)
    f1, f2 = f(x1), f(x2)
    for unused in 1:48
        if f1 < f2
            b = x2
            x2, f2 = x1, f1
            x1 = b - fraction * (b - a)
            f1 = f(x1)
        else
            a = x1
            x1, f1 = x2, f2
            x2 = a + fraction * (b - a)
            f2 = f(x2)
        end
    end
    return f1 < f2 ? (x1, f1) : (x2, f2)
end

# Locate spinodals before solving pressure. Local extrema of the derivative are
# refined as well, so a narrow near-critical loop need not straddle mesh points.
function _turning_points(c)
    grid = vcat([0.0],
                collect(10.0 .^ range(-14.0, -2.0; length=90)),
                collect(range(0.002, ETA_SEARCH_MAX; length=421)))
    sort!(grid)
    unique!(grid)
    values = [_slope(c, t) for t in grid]
    all(isfinite, values) ||
        throw(ErrorException("EOS derivative is nonfinite in the density search"))
    roots = Float64[]
    f(t) = _slope(c, t)
    for i in 1:(length(grid) - 1)
        if values[i] == 0.0
            push!(roots, grid[i])
        elseif signbit(values[i]) != signbit(values[i + 1])
            push!(roots, _bisect(f, grid[i], grid[i + 1], values[i], values[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if values[i - 1] > 0.0 && values[i] > 0.0 && values[i + 1] > 0.0 &&
           values[i] < values[i - 1] && values[i] < values[i + 1]
            t, v = _golden_minimum(f, grid[i - 1], grid[i + 1])
            if v < 0.0
                push!(roots, _bisect(f, grid[i - 1], t))
                push!(roots, _bisect(f, t, grid[i + 1]))
            end
        elseif values[i - 1] < 0.0 && values[i] < 0.0 && values[i + 1] < 0.0 &&
               values[i] > values[i - 1] && values[i] > values[i + 1]
            t, v = _golden_minimum(z -> -f(z), grid[i - 1], grid[i + 1])
            if v < 0.0
                push!(roots, _bisect(f, grid[i - 1], t))
                push!(roots, _bisect(f, t, grid[i + 1]))
            end
        end
    end
    sort!(roots)
    distinct = Float64[]
    for t in roots
        if 0.0 < t < ETA_SEARCH_MAX &&
           (isempty(distinct) || t - distinct[end] > 2.0e-12)
            push!(distinct, t)
        end
    end
    return distinct
end

function _pressure_root(c, P, lo, hi)
    scale = R * c.T * c.rhoscale
    guess = P / scale
    z = lo < guess < hi ? guess : (lo + hi) / 2.0
    best = z
    besterror = Inf
    tolerance = max(1.0e-12, 2.0e-12 * P)
    for unused in 1:140
        f = _pressure_eta(c, z) - P
        if abs(f) < besterror
            best, besterror = z, abs(f)
        end
        abs(f) <= tolerance && return z
        if f > 0.0
            hi = z
        else
            lo = z
        end
        hi - lo <= 8.0 * eps(Float64) * max(abs(z), 1.0e-12) && break
        derivative = scale * _slope(c, z)
        next = z - f / derivative
        if !isfinite(next) || !(lo < next < hi)
            next = (lo + hi) / 2.0
        end
        z = next
    end
    for t in (lo, hi, (lo + hi) / 2.0)
        err = abs(_pressure_eta(c, t) - P)
        if err < besterror
            best, besterror = t, err
        end
    end
    return best
end

function _density_roots(c, P, turning=_turning_points(c))
    bounds = vcat([0.0], turning, [ETA_SEARCH_MAX])
    roots = Float64[]
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        _slope(c, (lo + hi) / 2.0) > 0.0 || continue
        plo, phi = _pressure_eta(c, lo), _pressure_eta(c, hi)
        if isfinite(plo) && isfinite(phi) && plo <= P <= phi
            eta = _pressure_root(c, P, lo, hi)
            residual = abs(_pressure_eta(c, eta) - P)
            if eta > 0.0 && _slope(c, eta) > 0.0 &&
               residual <= max(2.0e-4, 5.0e-9 * P)
                if isempty(roots) || abs(eta - roots[end]) > 2.0e-12
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message,
            pressure_residual_Pa=NaN)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a fixed molar density. Density zero returns
the ideal-gas limit. Negative pressures in a homogeneous EOS continuation are
returned as calculated; `converged` describes evaluation, not phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "molar density"; nonnegative=true)
    c = _prepare(T, xx, p)
    eta = rho / c.rhoscale
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below pi/(3sqrt(2))"))
    e = _eos(c, rho)
    P = rho * R * T * e.Z
    ok = isfinite(P) && isfinite(e.a) && isfinite(e.Z)
    return (P_Pa=P, Z=e.Z, Ares_J_mol=R * T * e.a,
            converged=ok, packing_fraction=eta,
            message=ok ? "evaluated" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Solve density and evaluate residual properties. `phase` is "stable", "vapor",
or "liquid". The entropy field Sres_J_mol_K is the residual relative to the
ideal gas at the same T and density, matching the supplied public table.
Sres_TP_J_mol_K additionally gives the same-T-and-P residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _scalar(P_Pa, "pressure"; positive=true)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, p)
    roots = _density_roots(c, P)
    isempty(roots) &&
        return _failed_state(length(xx), "no mechanically stable density root found")

    eta = roots[1]
    if ph == "liquid"
        eta = roots[end]
    elseif ph == "stable"
        bestg = Inf
        for t in roots
            rho = t * c.rhoscale
            e = _eos(c, rho)
            z = P / (rho * R * T)
            g = e.a + z - 1.0 - log(z)
            if g < bestg
                eta, bestg = t, g
            end
        end
    end

    rho = eta * c.rhoscale
    e = _eos(c, rho)
    Z = P / (rho * R * T)
    cc = _prepare(complex(T, CS_STEP), xx, p)
    aT = imag(_eos(cc, rho).a) / CS_STEP
    mu = _chemical(c, rho)
    lnphi = mu .- log(Z)
    A = R * T * e.a
    H = R * T * (-T * aT + Z - 1.0)
    S = -R * (e.a + T * aT)
    STP = S + R * log(Z)
    G = R * T * (e.a + Z - 1.0 - log(Z))
    ok = all(isfinite, (rho, Z, A, H, S, STP, G)) && all(isfinite, lnphi)
    ok || return _failed_state(length(xx), "nonfinite thermodynamic property")
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
            Z=Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G, lnphi=lnphi,
            converged=true, message="converged", packing_fraction=eta,
            density_root_count=length(roots),
            pressure_residual_Pa=rho * R * T * e.Z - P)
end

function _pure_context(T, p, i)
    pp = Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
    return _prepare(T, [1.0], pp)
end

# Model-derived pure saturation, also used only as an initialization aid for
# mixtures. Equality of chemical potentials avoids subtracting log(P) terms.
function _pure_saturation(c)
    turns = _turning_points(c)
    length(turns) >= 2 || return nothing
    pmax = _pressure_eta(c, turns[1])
    pmin = _pressure_eta(c, turns[end])
    isfinite(pmax) && isfinite(pmin) && pmax > max(0.0, pmin) || return nothing
    span = pmax - max(0.0, pmin)
    high = pmax - 1.0e-8 * span
    low = pmin > 0.0 ? pmin + 1.0e-8 * span : high * 1.0e-12
    high > low > 0.0 || return nothing

    function difference(P)
        rr = _density_roots(c, P, turns)
        length(rr) >= 2 || return NaN
        ev = _eos(c, rr[1] * c.rhoscale)
        el = _eos(c, rr[end] * c.rhoscale)
        return el.a + el.Z - ev.a - ev.Z + log(rr[end] / rr[1])
    end

    fl, fh = difference(low), difference(high)
    if pmin <= 0.0
        for unused in 1:14
            isfinite(fl) && fl >= 0.0 && break
            low *= 0.01
            fl = difference(low)
        end
    end
    isfinite(fl) && isfinite(fh) || return nothing
    if signbit(fl) == signbit(fh)
        previousP, previousF = low, fl
        found = false
        for lp in range(log(low), log(high); length=100)
            pp = exp(lp)
            ff = difference(pp)
            if isfinite(ff) && signbit(previousF) != signbit(ff)
                low, high = previousP, pp
                fl, fh = previousF, ff
                found = true
                break
            end
            if isfinite(ff)
                previousP, previousF = pp, ff
            end
        end
        found || return nothing
    end
    a, b = log(low), log(high)
    P = sqrt(low * high)
    for unused in 1:90
        middle = (a + b) / 2.0
        P = exp(middle)
        fm = difference(P)
        isfinite(fm) || return nothing
        if abs(fm) < 2.0e-11 || b - a < 2.0e-12
            break
        end
        if signbit(fm) == signbit(fl)
            a, fl = middle, fm
        else
            b, fh = middle, fm
        end
    end
    rr = _density_roots(c, P, turns)
    length(rr) >= 2 || return nothing
    abs(difference(P)) < 2.0e-7 || return nothing
    return (P=P, rhoL=rr[end] * c.rhoscale, rhoV=rr[1] * c.rhoscale,
            etaL=rr[end], etaV=rr[1])
end

function _binary_composition(w)
    if w >= 0.0
        v = exp(-w)
        return [1.0 / (1.0 + v), v / (1.0 + v)]
    else
        v = exp(w)
        return [v / (1.0 + v), 1.0 / (1.0 + v)]
    end
end

# Unknowns are log(etaL), log(etaV), log(y1/y2). Chemical potential equalities
# include ideal mixing and ideal density terms; negative trial pressures are
# allowed, while accepted solutions require positive equal pressures.
function _bubble_evaluate(u, liquid)
    all(isfinite, u) || return nothing
    -690.0 < u[1] < log(ETA_SEARCH_MAX) || return nothing
    -690.0 < u[2] < log(ETA_SEARCH_MAX) || return nothing
    abs(u[3]) < 650.0 || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    y = _binary_composition(u[3])
    vapor = _prepare(liquid.T, y, liquid.p)
    rhoL, rhoV = etaL * liquid.rhoscale, etaV * vapor.rhoscale
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    el, ev = _eos(liquid, rhoL), _eos(vapor, rhoV)
    mul, muv = _chemical(liquid, rhoL), _chemical(vapor, rhoV)
    ld = log(rhoL) - log(rhoV)
    f = [(rhoL * el.Z - rhoV * ev.Z) / liquid.rhoscale,
         mul[1] - muv[1] + ld + log(liquid.x[1]) - log(y[1]),
         mul[2] - muv[2] + ld + log(liquid.x[2]) - log(y[2])]
    all(isfinite, f) || return nothing
    scale = R * liquid.T
    return (f=f, rhoL=rhoL, rhoV=rhoV, etaL=etaL, etaV=etaV,
            PL=scale * rhoL * el.Z, PV=scale * rhoV * ev.Z,
            y=y, vapor=vapor)
end

function _bubble_acceptable(s, liquid)
    s === nothing && return false
    s.PL > 0.0 && s.PV > 0.0 || return false
    isfinite(s.PL) && isfinite(s.PV) || return false
    gap = log(s.rhoL / s.rhoV)
    gap > 1.0e-5 || return false
    tolerance_mu = 1.0e-8 * max(0.01, min(1.0, gap))
    maximum(abs, s.f[2:3]) <= tolerance_mu || return false
    abs(s.PL - s.PV) <= max(5.0e-4, 5.0e-8 * max(s.PL, s.PV)) || return false
    _slope(liquid, s.etaL) > 0.0 || return false
    _slope(s.vapor, s.etaV) > 0.0 || return false
    return true
end

function _bubble_newton(seed, liquid)
    u = copy(seed)
    current = _bubble_evaluate(u, liquid)
    current === nothing && return nothing
    for iteration in 1:140
        _bubble_acceptable(current, liquid) &&
            return (state=current, iterations=iteration)
        J = zeros(3, 3)
        h = 2.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_evaluate(up, liquid)
            minus = _bubble_evaluate(um, liquid)
            if plus !== nothing && minus !== nothing
                J[:, j] = (plus.f - minus.f) / (2.0 * h)
            elseif plus !== nothing
                J[:, j] = (plus.f - current.f) / h
            elseif minus !== nothing
                J[:, j] = (current.f - minus.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ current.f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs, step)
        if largest > 2.0
            step .*= 2.0 / largest
        end
        oldnorm = norm(current.f)
        alpha = 1.0
        accepted = false
        for unused in 1:25
            trial_u = u + alpha * step
            trial = _bubble_evaluate(trial_u, liquid)
            if trial !== nothing &&
               (norm(trial.f) < oldnorm * (1.0 - 1.0e-4 * alpha) ||
                _bubble_acceptable(trial, liquid))
                u = trial_u
                current = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message,
            fugacity_log_residual=NaN, iterations=0)
end

# Re-solve both densities at the common pressure and verify the intended
# liquid and vapor branches, rejecting convergence to the trivial same phase.
function _finish_bubble(answer, liquid, liquid_turns)
    answer === nothing && return nothing
    s = answer.state
    P = s.PV
    rl = _density_roots(liquid, P, liquid_turns)
    rv = _density_roots(s.vapor, P)
    isempty(rl) && return nothing
    isempty(rv) && return nothing
    rhoL, rhoV = rl[end] * liquid.rhoscale, rv[1] * s.vapor.rhoscale
    abs(log(rhoL / s.rhoL)) < 2.0e-4 || return nothing
    abs(log(rhoV / s.rhoV)) < 2.0e-4 || return nothing
    gap = log(rhoL / rhoV)
    gap > 1.0e-5 || return nothing
    mul, muv = _chemical(liquid, rhoL), _chemical(s.vapor, rhoV)
    err = maximum(abs, [
        mul[i] - muv[i] + log(rhoL / rhoV) +
        log(liquid.x[i]) - log(s.y[i]) for i in 1:2])
    err < 2.0e-7 * max(0.01, min(1.0, gap)) || return nothing
    yy = s.y / sum(s.y)
    return (P_Pa=P, y_vapor=yy, rho_liquid_mol_m3=rhoL,
            rho_vapor_mol_m3=rhoV, converged=true, message="converged",
            fugacity_log_residual=err, iterations=answer.iterations)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Find an isothermal binary vapor-liquid bubble point from equality of pressure
and both component fugacities. Pure endpoints are supported. Returns
`converged=false` if no distinct, mechanically stable coexistence solution is
found. This is a vapor-liquid calculation, not a liquid-liquid flash.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    T, xx, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    liquid = _prepare(T, xx, p)

    if xx[1] == 0.0 || xx[2] == 0.0
        i = xx[1] == 0.0 ? 2 : 1
        sat = _pure_saturation(_pure_context(T, p, i))
        sat === nothing &&
            return _failed_bubble("no pure-component vapor-liquid saturation found")
        return (P_Pa=sat.P, y_vapor=copy(xx),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true, message="pure endpoint saturation",
                fugacity_log_residual=0.0, iterations=0)
    end

    liquid_turns = _turning_points(liquid)
    pressure_guess = zeros(2)
    for i in 1:2
        pure = _pure_context(T, p, i)
        sat = _pure_saturation(pure)
        # The fallback is a dimensional initial guess, not a property model.
        pressure_guess[i] = sat === nothing ?
            0.03 * R * T * pure.rhoscale : sat.P
    end
    P0 = sum(xx .* pressure_guess)
    isfinite(P0) && P0 > 0.0 ||
        return _failed_bubble("could not construct a finite initial pressure")
    w0 = log(xx[1]) + log(pressure_guess[1]) -
         log(xx[2]) - log(pressure_guess[2])
    wx = log(xx[1]) - log(xx[2])
    compositions = unique(clamp.(
        [w0, w0 + 2.0, w0 - 2.0, wx + 2.0, wx - 2.0, 6.0, -6.0, 0.0],
        -600.0, 600.0))

    # First try EOS density roots at several pressure estimates.
    for factor in (1.0, 0.25, 4.0)
        Pguess = P0 * factor
        rl = _density_roots(liquid, Pguess, liquid_turns)
        isempty(rl) && continue
        for w in compositions[1:min(3, length(compositions))]
            y = _binary_composition(w)
            vapor = _prepare(T, y, p)
            rv = _density_roots(vapor, Pguess)
            isempty(rv) && continue
            seed = [log(rl[end]), log(rv[1]), w]
            result = _finish_bubble(_bubble_newton(seed, liquid), liquid, liquid_turns)
            result !== nothing && return result
        end
    end

    # Broad initial densities cover cases involving a supercritical pure
    # component or a poor ideal-vapor starting pressure.
    for w in compositions
        y = _binary_composition(w)
        vapor = _prepare(T, y, p)
        for etaL in (0.40, 0.30, 0.50, 0.20)
            for factor in (1.0, 0.1)
                ideal_etaV = factor * P0 / (R * T * vapor.rhoscale)
                density_bound = 0.3 * etaL * liquid.rhoscale / vapor.rhoscale
                etaV = max(1.0e-25, min(ideal_etaV, 0.10, density_bound))
                seed = [log(etaL), log(etaV), w]
                result = _finish_bubble(_bubble_newton(seed, liquid), liquid, liquid_turns)
                result !== nothing && return result
            end
        end
    end
    return _failed_bubble(
        "no distinct vapor-liquid bubble solution converged; the specified liquid composition may lie outside the VLE region")
end

end