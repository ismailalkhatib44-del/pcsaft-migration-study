module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_CONVERSION = NA * 1.0e-30
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0))

# Rows are polynomial orders 0 through 6; columns are chain coefficients.
const A = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const B = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# Internal directional differentiation. This is used for exact first
# derivatives of the implemented Helmholtz expression, not finite differences.
struct _D
    v::Float64
    d::Float64
end
Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d)
Base.:-(a::Real, b::_D) = _D(a - b.v, -b.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_D, b::Real) = _D(a.v * b, a.d * b)
Base.:*(a::Real, b::_D) = b * a
Base.:/(a::_D, b::_D) =
    _D(a.v / b.v, (a.d * b.v - a.v * b.d) / b.v^2)
Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
Base.:/(a::Real, b::_D) = _D(a / b.v, -a * b.d / b.v^2)
Base.:^(a::_D, n::Integer) =
    n == 0 ? _D(1.0, 0.0) : _D(a.v^n, n * a.v^(n - 1) * a.d)
Base.exp(a::_D) = _D(exp(a.v), exp(a.v) * a.d)
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(DomainError(value, "$name must be finite and positive"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    for (name, v) in (("x", x), ("m", m), ("sigma_A", sigma),
                      ("epsilon_K", epsilon))
        v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    end
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(length(v) == n for v in (m, sigma, epsilon)) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the component count"))

    xv = Float64.(collect(x))
    mv = Float64.(collect(m))
    sv = Float64.(collect(sigma))
    ev = Float64.(collect(epsilon))
    kv = Matrix{Float64}(kij)
    all(isfinite, xv) && all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xv)
    isfinite(total) && abs(total - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= total
    for (name, v) in (("m", mv), ("sigma_A", sv), ("epsilon_K", ev))
        all(isfinite, v) && all(z -> z > 0.0, v) ||
            throw(ArgumentError("$name values must be finite and positive"))
    end
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <=
                1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = value
            kv[j, i] = value
        end
    end
    return temperature, xv, mv, sv, ev, kv
end

function _masses(masses, n)
    masses isa AbstractVector && length(masses) == n ||
        throw(ArgumentError("molar masses must be a matching vector"))
    values = Float64.(collect(masses))
    all(isfinite, values) && all(v -> v > 0.0, values) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return values
end

function _poly(coefficients, eta)
    value = coefficients[end]
    for j in (length(coefficients) - 1):-1:1
        value = value * eta + coefficients[j]
    end
    return value
end

# Derivative of eta*I(eta), with no negative power at eta = 0.
function _eta_poly(coefficients, eta)
    n = length(coefficients)
    value = n * coefficients[n]
    for j in (n - 1):-1:1
        value = value * eta + j * coefficients[j]
    end
    return value
end

function _context(T, x, m, sigma, epsilon, kij)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in eachindex(x)]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in eachindex(x)
        weight = x[i] * m[i]
        q0 = q0 + weight
        q1 = q1 + weight * d[i]
        q2 = q2 + weight * d[i]^2
        q3 = q3 + weight * d[i]^3
    end
    first = (q0 - 1.0) / q0
    second = first * (q0 - 2.0) / q0
    ai = [row[1] + first * row[2] + second * row[3] for row in A]
    bi = [row[1] + first * row[2] + second * row[3] for row in B]
    s1 = 0.0
    s2 = 0.0
    for i in eachindex(x), j in eachindex(x)
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        energy = eij / T
        s1 = s1 + weight * energy
        s2 = s2 + weight * energy^2
    end
    coefficient = PI / 6.0 * NUMBER_CONVERSION * q3
    return (; T, x, m, sigma, epsilon, kij, d, q0, q1, q2, q3,
            ai, bi, s1, s2, coefficient)
end

function _contact(di, eta, zeta2)
    u = 1.0 - eta
    h = di / 2.0
    gm1 = eta / u + h * 3.0 * zeta2 / u^2 +
          h^2 * 2.0 * zeta2^2 / u^3
    density_derivative = eta / u^2 +
        h * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
        h^2 * (4.0 * zeta2^2 / u^3 +
               6.0 * zeta2^2 * eta / u^4)
    return gm1, density_derivative
end

# Explicit pressure equations A.24--A.31.
function _mechanics(c, density)
    number_density = NUMBER_CONVERSION * density
    factor = PI / 6.0 * number_density
    eta = density * c.coefficient
    u = 1.0 - eta
    zeta2 = factor * c.q2
    zhs = eta / u + 3.0 * factor * c.q1 * c.q2 / (c.q0 * u^2) +
          (3.0 - eta) * factor^2 * c.q2^3 / (c.q0 * u^3)
    zhc = c.q0 * zhs
    for i in eachindex(c.x)
        gm1, dg = _contact(c.d[i], eta, zeta2)
        zhc = zhc - c.x[i] * (c.m[i] - 1.0) * dg / (1.0 + gm1)
    end
    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + c.q0 * f + (1.0 - c.q0) * g)
    c2 = -c1^2 * (
        c.q0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - c.q0) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (u^3 * (2.0 - eta)^3))
    i1 = _poly(c.ai, eta)
    i2 = _poly(c.bi, eta)
    j1 = _eta_poly(c.ai, eta)
    j2 = _eta_poly(c.bi, eta)
    zdisp = -2.0 * PI * number_density * j1 * c.s1 -
        PI * number_density * c.q0 *
        (c1 * j2 + c2 * eta * i2) * c.s2
    Z = 1.0 + zhc + zdisp
    P = R * c.T * density * Z
    return (; P, Z, eta, factor, number_density, zeta2, c1, i1, i2,
            Zhc=zhc, Zdisp=zdisp)
end

# Density factors have been cancelled algebraically in A.6. This also
# defines the zero-density limit without dividing by a vanishing zeta.
function _core(c, density)
    mechanical = _mechanics(c, density)
    eta = mechanical.eta
    u = 1.0 - eta
    factor = mechanical.factor
    ahs = 3.0 * factor * c.q1 * c.q2 / (c.q0 * u) +
        factor * c.q2^3 / (c.q0 * c.q3 * u^2) +
        (c.q2^3 / (c.q0 * c.q3^2) - 1.0) * log1p(-eta)
    ahc = c.q0 * ahs
    for i in eachindex(c.x)
        gm1, _ = _contact(c.d[i], eta, mechanical.zeta2)
        ahc = ahc - c.x[i] * (c.m[i] - 1.0) * log1p(gm1)
    end
    adisp = -2.0 * PI * mechanical.number_density *
            mechanical.i1 * c.s1 -
        PI * mechanical.number_density * c.q0 *
        mechanical.c1 * mechanical.i2 * c.s2
    return (; a=ahc + adisp, ahc, adisp, Z=mechanical.Z,
            P=mechanical.P, eta)
end

# Unconstrained composition derivatives are evaluated at fixed molar
# density. Normalization is imposed only at the public input boundary.
function _chemical(c, density)
    base = _core(c, density)
    gradient = zeros(length(c.x))
    for k in eachindex(c.x)
        xd = [_D(c.x[j], j == k ? 1.0 : 0.0) for j in eachindex(c.x)]
        differentiated = _context(c.T, xd, c.m, c.sigma, c.epsilon, c.kij)
        gradient[k] = _core(differentiated, density).a.d
    end
    weighted_gradient = sum(c.x .* gradient)
    mu = [base.a + base.Z - 1.0 + gradient[k] - weighted_gradient
          for k in eachindex(c.x)]
    return (; a=base.a, Z=base.Z, P=base.P, eta=base.eta, mu)
end

_pressure_eta(c, eta) = _mechanics(c, eta / c.coefficient).P
_dpdeta(c, eta) =
    _mechanics(c, _D(eta / c.coefficient, 1.0 / c.coefficient)).P.d
_dpdn(c, density) = _mechanics(c, _D(density, 1.0)).P.d

function _bisect(f, lower, upper; iterations=110)
    fl = f(lower)
    fu = f(upper)
    isfinite(fl) && isfinite(fu) ||
        throw(ConvergenceError("nonfinite value in a scalar root bracket"))
    fl == 0.0 && return lower
    fu == 0.0 && return upper
    signbit(fl) != signbit(fu) ||
        throw(ConvergenceError("scalar root is not bracketed"))
    best = abs(fl) < abs(fu) ? lower : upper
    best_error = min(abs(fl), abs(fu))
    for _ in 1:iterations
        middle = lower + (upper - lower) / 2.0
        (middle == lower || middle == upper) && break
        fm = f(middle)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during scalar root solution"))
        if abs(fm) < best_error
            best = middle
            best_error = abs(fm)
        end
        fm == 0.0 && return middle
        if signbit(fm) == signbit(fl)
            lower = middle
            fl = fm
        else
            upper = middle
        end
    end
    return best
end

# Locate spinodals and retain increasing pressure branches. Logarithmic
# sampling resolves the dilute region; linear sampling covers dense phases.
function _branches(c)
    grid = vcat([0.0], 10.0 .^ range(-12.0, -2.0; length=121),
                collect(range(0.01, ETA_MAX; length=1025))[2:end])
    extrema = Float64[]
    previous_eta = grid[1]
    previous_slope = _dpdeta(c, previous_eta)
    for eta in grid[2:end]
        slope = _dpdeta(c, eta)
        if isfinite(previous_slope) && isfinite(slope)
            if slope == 0.0
                push!(extrema, eta)
            elseif previous_slope != 0.0 &&
                   signbit(previous_slope) != signbit(slope)
                push!(extrema, _bisect(z -> _dpdeta(c, z),
                                      previous_eta, eta))
            end
        end
        previous_eta = eta
        previous_slope = slope
    end
    sort!(extrema)
    unique!(extrema)
    edges = vcat([0.0], extrema, [ETA_MAX])
    branches = Tuple{Float64,Float64,Float64,Float64}[]
    for j in 1:(length(edges) - 1)
        lo, hi = edges[j], edges[j + 1]
        lo < hi || continue
        if _dpdeta(c, (lo + hi) / 2.0) > 0.0
            pl, ph = _pressure_eta(c, lo), _pressure_eta(c, hi)
            if isfinite(pl) && isfinite(ph) && ph > pl
                push!(branches, (lo, hi, pl, ph))
            end
        end
    end
    return branches
end

function _density_roots(c, pressure, branches=_branches(c))
    roots = Float64[]
    for (lo, hi, pl, ph) in branches
        pl <= pressure <= ph || continue
        f = eta -> _pressure_eta(c, eta) - pressure
        eta = if lo == 0.0
            ideal_eta = pressure * c.coefficient / (R * c.T)
            positive_lo = min(hi * 0.001, ideal_eta * 0.001)
            positive_lo > 0.0 || continue
            while f(positive_lo) > 0.0
                positive_lo *= 0.1
                positive_lo > 0.0 || break
            end
            positive_lo > 0.0 || continue
            exp(_bisect(z -> f(exp(z)), log(positive_lo), log(hi)))
        else
            _bisect(f, lo, hi)
        end
        density = eta / c.coefficient
        pcalc = _pressure_eta(c, eta)
        if _dpdeta(c, eta) > 0.0 && pcalc > 0.0 &&
           abs(pcalc - pressure) <= 5.0e-6 + 1.0e-8 * pressure
            if isempty(roots) ||
               abs(density - roots[end]) > 1.0e-9 * max(density, roots[end])
                push!(roots, density)
            end
        end
    end
    return roots
end

function _check_density(c, density)
    isfinite(density) && density >= 0.0 ||
        throw(DomainError(density, "molar density must be finite and nonnegative"))
    eta = density * c.coefficient
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating EOS at fixed molar density.
Zero density returns the ideal-gas limit. Negative calculated pressures
are retained: they describe the mathematical homogeneous EOS.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xv, mv, sv, ev, kv = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("molar density must be real"))
    density = Float64(rho_mol_m3)
    c = _context(T, xv, mv, sv, ev, kv)
    _check_density(c, density)
    base = _core(c, density)
    ares = R * T * base.a
    successful = all(isfinite, (base.P, base.Z, ares))
    return (; P_Pa=base.P, Z=base.Z, Ares_J_mol=ares,
            rho_mol_m3=density, eta=base.eta, converged=successful)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanical root for "vapor", the highest for
"liquid", or the root with minimum homogeneous Gibbs energy for "stable".

Sres_J_mol_K uses the fixed-density ideal reference of the supplied public
table. Sres_PT_J_mol_K additionally provides the same-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xv, mv, sv, ev, kv = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    pressure = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xv))
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xv, mv, sv, ev, kv)
    roots = _density_roots(c, pressure)
    isempty(roots) &&
        throw(ConvergenceError("no converged mechanical density root was found"))
    density = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        gibbs = [begin
            b = _core(c, n)
            b.a + b.Z - 1.0 - log(b.Z)
        end for n in roots]
        roots[argmin(gibbs)]
    end
    chemical = _chemical(c, density)
    chemical.Z > 0.0 ||
        throw(ConvergenceError("the selected density has nonpositive Z"))
    ct = _context(_D(T, 1.0), xv, mv, sv, ev, kv)
    aT = _core(ct, density).a.d
    ares = R * T * chemical.a
    ures = -R * T^2 * aT
    hres = ures + R * T * (chemical.Z - 1.0)
    sres = (ures - ares) / T
    sres_pt = sres + R * log(chemical.Z)
    lnphi = chemical.mu .- log(chemical.Z)
    gres = R * T * (chemical.a + chemical.Z - 1.0 - log(chemical.Z))
    successful = all(isfinite, (density, chemical.Z, ares, hres, sres)) &&
                 all(isfinite, lnphi) &&
                 abs(chemical.P - pressure) <= 5.0e-6 + 1.0e-8 * pressure
    return (; rho_mol_m3=density,
            rho_mass_kg_m3=density * sum(xv .* masses) * 1.0e-3,
            Z=chemical.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_PT_J_mol_K=sres_pt,
            Ures_J_mol=ures, Gres_J_mol=gres, lnphi,
            mu_res_over_RT=chemical.mu, P_Pa=chemical.P,
            T_K=T, eta=chemical.eta, phase=String(phase),
            density_root_count=length(roots), converged=successful)
end

# Pure-fluid coexistence also handles binary endpoint compositions.
function _saturation(c)
    branches = _branches(c)
    length(branches) >= 2 || return nothing
    top = branches[1][4]
    bottom = branches[end][3]
    top > max(0.0, bottom) || return nothing
    span = top - max(0.0, bottom)
    plo = max(top * 1.0e-12, max(0.0, bottom) + span * 1.0e-8)
    phi = top - span * 1.0e-8
    plo < phi || return nothing

    function difference(logp)
        p = exp(logp)
        roots = _density_roots(c, p, branches)
        length(roots) >= 2 || return NaN
        v = _core(c, roots[1])
        l = _core(c, roots[end])
        # Equality of chemical potentials, written without log(Z).
        return l.a + l.Z - v.a - v.Z +
               log(roots[end]) - log(roots[1])
    end
    previous_logp = NaN
    previous_f = NaN
    for logp in range(log(plo), log(phi); length=101)
        value = difference(logp)
        isfinite(value) || continue
        if value == 0.0 ||
           (isfinite(previous_f) && signbit(value) != signbit(previous_f))
            solution = value == 0.0 ? logp :
                _bisect(difference, previous_logp, logp)
            p = exp(solution)
            roots = _density_roots(c, p, branches)
            length(roots) >= 2 || return nothing
            abs(difference(solution)) <= 1.0e-7 || return nothing
            roots[end] > roots[1] * 1.0001 || return nothing
            return (; P=p, liquid=roots[end], vapor=roots[1])
        end
        previous_logp = logp
        previous_f = value
    end
    return nothing
end

function _fractions(w)
    if w >= 0.0
        z = exp(-w)
        return [1.0 / (1.0 + z), z / (1.0 + z)]
    else
        z = exp(w)
        return [z / (1.0 + z), 1.0 / (1.0 + z)]
    end
end

function _bubble_values(u, liquid_context)
    all(isfinite, u) || return nothing
    all(z -> abs(z) < 700.0, u) || return nothing
    nl, nv = exp(u[1]), exp(u[2])
    y = _fractions(u[3])
    cl = liquid_context
    cv = _context(cl.T, y, cl.m, cl.sigma, cl.epsilon, cl.kij)
    0.0 < nl * cl.coefficient < ETA_MAX || return nothing
    0.0 < nv * cv.coefficient < ETA_MAX || return nothing
    dl, dv = _dpdn(cl, nl), _dpdn(cv, nv)
    isfinite(dl) && isfinite(dv) && dl > 0.0 && dv > 0.0 ||
        return nothing
    l = _chemical(cl, nl)
    v = _chemical(cv, nv)
    scale = R * cl.T * nv
    f = [(l.P - v.P) / scale,
         log(cl.x[1]) - log(y[1]) + u[1] - u[2] + l.mu[1] - v.mu[1],
         log(cl.x[2]) - log(y[2]) + u[1] - u[2] + l.mu[2] - v.mu[2]]
    all(isfinite, f) || return nothing
    return (; f, nl, nv, y, pl=l.P, pv=v.P, cv)
end

# Newton iteration in log densities and a vapor-composition logit.
# The pressure residual is scaled rather than logged, so intermediate
# negative liquid pressure does not make the residual undefined.
function _bubble_newton(u, cl)
    current = _bubble_values(u, cl)
    current === nothing && return nothing
    for _ in 1:100
        error = maximum(abs.(current.f))
        if error <= 1.0e-9
            current.nl > current.nv * 1.0001 &&
                current.pl > 0.0 && current.pv > 0.0 || return nothing
            return current
        end
        jacobian = zeros(3, 3)
        for j in 1:3
            h = 2.0e-5
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            plus = _bubble_values(up, cl)
            minus = _bubble_values(um, cl)
            if plus !== nothing && minus !== nothing
                jacobian[:, j] = (plus.f .- minus.f) ./ (2.0 * h)
            elseif plus !== nothing
                jacobian[:, j] = (plus.f .- current.f) ./ h
            elseif minus !== nothing
                jacobian[:, j] = (current.f .- minus.f) ./ h
            else
                return nothing
            end
        end
        step = try
            -(jacobian \ current.f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        largest > 2.0 && (step .*= 2.0 / largest)
        accepted = false
        for backtrack in 0:22
            alpha = 0.5^backtrack
            trial_u = u .+ alpha .* step
            trial = _bubble_values(trial_u, cl)
            trial === nothing && continue
            trial.nl > trial.nv * 1.0001 || continue
            trial_error = maximum(abs.(trial.f))
            if trial_error < error * (1.0 - 1.0e-4 * alpha) ||
               trial_error <= 1.0e-9
                u = trial_u
                current = trial
                accepted = true
                break
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(x, message)
    return (; P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid coexistence. Endpoint compositions
use pure-fluid saturation. Unsuccessful searches return converged=false
and NaN scalar results. No compound database or fitted case identification
is used.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mv, sv, ev, kv = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    cl = _context(T, x, mv, sv, ev, kv)
    if any(z -> z == 0.0, x)
        saturated = _saturation(cl)
        saturated === nothing &&
            return _bubble_failure(x, "pure endpoint coexistence was not found")
        return (; P_Pa=saturated.P, y_vapor=copy(x),
                rho_liquid_mol_m3=saturated.liquid,
                rho_vapor_mol_m3=saturated.vapor, converged=true)
    end

    estimates = zeros(2)
    for i in 1:2
        pure = _context(T, [1.0], [mv[i]], [sv[i]], [ev[i]], zeros(1, 1))
        saturated = _saturation(pure)
        estimates[i] = saturated === nothing ?
            0.04 * R * T / pure.coefficient : saturated.P
    end
    p0 = sum(x .* estimates)
    y0 = clamp(x[1] * estimates[1] / p0, 1.0e-12, 1.0 - 1.0e-12)
    liquid_branches = _branches(cl)

    for multiplier in (1.0, 0.2, 5.0, 0.02, 20.0)
        p = p0 * multiplier
        liquid_roots = _density_roots(cl, p, liquid_branches)
        isempty(liquid_roots) && continue
        for y1 in (y0, 0.98, 0.02, 0.5)
            y = [y1, 1.0 - y1]
            cv = _context(T, y, mv, sv, ev, kv)
            vapor_roots = _density_roots(cv, p)
            isempty(vapor_roots) && continue
            nl, nv = liquid_roots[end], vapor_roots[1]
            nl > nv * 1.0001 || continue
            u = [log(nl), log(nv), log(y1) - log1p(-y1)]
            result = _bubble_newton(u, cl)
            result === nothing && continue
            pressure = (result.pl + result.pv) / 2.0
            lr = _density_roots(cl, pressure, liquid_branches)
            vr = _density_roots(result.cv, pressure)
            isempty(lr) && continue
            isempty(vr) && continue
            # Enforce the requested liquid and vapor root conventions.
            abs(log(result.nl / lr[end])) <= 1.0e-5 || continue
            abs(log(result.nv / vr[1])) <= 1.0e-5 || continue
            return (; P_Pa=pressure, y_vapor=result.y ./ sum(result.y),
                    rho_liquid_mol_m3=result.nl,
                    rho_vapor_mol_m3=result.nv,
                    converged=true)
        end
    end
    return _bubble_failure(x,
        "no distinct mechanically stable liquid-vapor solution converged")
end

end