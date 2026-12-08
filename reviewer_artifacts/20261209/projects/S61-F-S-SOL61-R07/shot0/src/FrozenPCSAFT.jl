module FrozenPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const MOMENT_FACTOR = (pi / 6.0) * NUMBER_DENSITY_FACTOR
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-8

# Gross and Sadowski (2001), Table 1; index in each tuple is i + 1.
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

# First-order forward differentiation. Coordinates are T, molar density,
# and the two independent (unconstrained) mole-fraction coordinates.
struct _D <: Number
    v::Float64
    g::NTuple{4,Float64}
end
_D(v::Real) = _D(Float64(v), (0.0, 0.0, 0.0, 0.0))
_seed(v::Real, j::Int) =
    _D(Float64(v), ntuple(i -> i == j ? 1.0 : 0.0, 4))
_value(a::Real) = Float64(a)
_value(a::_D) = a.v
Base.zero(::Type{_D}) = _D(0.0)
Base.zero(a::_D) = _D(0.0)
Base.one(::Type{_D}) = _D(1.0)
Base.one(a::_D) = _D(1.0)

Base.:+(a::_D, b::_D) = _D(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], 4))
Base.:+(a::_D, b::Real) = _D(a.v + b, a.g)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, ntuple(i -> -a.g[i], 4))
Base.:-(a::_D, b::_D) = a + (-b)
Base.:-(a::_D, b::Real) = a + (-b)
Base.:-(a::Real, b::_D) = _D(a) - b
Base.:*(a::_D, b::_D) =
    _D(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], 4))
Base.:*(a::_D, b::Real) =
    _D(a.v * b, ntuple(i -> a.g[i] * b, 4))
Base.:*(a::Real, b::_D) = b * a
Base.:/(a::_D, b::_D) =
    _D(a.v / b.v, ntuple(i -> (a.g[i] - (a.v / b.v) * b.g[i]) / b.v, 4))
Base.:/(a::_D, b::Real) =
    _D(a.v / b, ntuple(i -> a.g[i] / b, 4))
Base.:/(a::Real, b::_D) = _D(a) / b
function Base.:^(a::_D, n::Integer)
    n == 0 && return one(a)
    v = a.v^n
    f = n * a.v^(n - 1)
    return _D(v, ntuple(i -> f * a.g[i], 4))
end
Base.exp(a::_D) = begin
    v = exp(a.v)
    _D(v, ntuple(i -> v * a.g[i], 4))
end
Base.log(a::_D) = _D(log(a.v), ntuple(i -> a.g[i] / a.v, 4))
Base.log1p(a::_D) =
    _D(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), 4))

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be a real scalar"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(input, name)
    input isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, input) ||
        throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(collect(input))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _model(m, sigma, epsilon, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter vectors must have equal lengths"))
    all(v -> v > 0.0, mv) && all(v -> v > 0.0, sv) &&
        all(v -> v > 0.0, ev) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have one row and column per component"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kv = Float64.(Matrix(kij))
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            abs(kv[i, j] - kv[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kv[i, j] + kv[j, i]) / 2.0
            kv[i, j] = k
            kv[j, i] = k
        end
    end
    return _Model(mv, sv, ev, kv)
end

function _composition(x, n)
    xv = _vector(x, "x")
    length(xv) == n ||
        throw(ArgumentError("composition length must match component parameters"))
    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions cannot be negative"))
    sx = sum(xv)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xv ./ sx
end

function _masses(mass, n)
    v = _vector(mass, "molar_mass_g_mol")
    length(v) == n ||
        throw(ArgumentError("molar mass length must match component parameters"))
    all(a -> a > 0.0, v) ||
        throw(ArgumentError("molar masses must be positive"))
    return v
end

# Density-independent parts of an isotherm. This also accepts differentiated
# temperature/composition, allowing the same equations to supply derivatives.
function _isotherm(T, x, model::_Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    S0 = sum(x[i] * model.m[i] for i in 1:n)
    S1 = sum(x[i] * model.m[i] * d[i] for i in 1:n)
    S2 = sum(x[i] * model.m[i] * d[i]^2 for i in 1:n)
    S3 = sum(x[i] * model.m[i] * d[i]^3 for i in 1:n)
    f1 = (S0 - 1.0) / S0
    f2 = f1 * (S0 - 2.0) / S0
    a = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    b = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    energy1 = zero(T + x[1])
    energy2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2.0
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j]) / T
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        energy1 += weight * eij
        energy2 += weight * eij^2
    end
    return (T=T, x=x, model=model, d=d, S0=S0, S1=S1, S2=S2, S3=S3,
            mbar=S0, a=a, b=b, energy1=energy1, energy2=energy2,
            rho_per_eta=1.0 / (MOMENT_FACTOR * S3),
            r1=3.0 * S1 * S2 / (S0 * S3),
            r2=S2^3 / (S0 * S3^2))
end

# Returns I(eta) and d(eta I)/deta by Horner evaluation.
function _polynomial(c, eta)
    I = c[7]
    J = 7.0 * c[7]
    for k in 6:-1:1
        I = I * eta + c[k]
        J = J * eta + k * c[k]
    end
    return I, J
end

# A.4--A.31. Moment ratios remove all removable singularities at zero density.
function _at_eta(iso, eta)
    q = 1.0 - eta
    zeta2 = eta * iso.S2 / iso.S3
    ahs = iso.r1 * eta / q + iso.r2 * eta / q^2 +
          (iso.r2 - 1.0) * log1p(-eta)
    zhs = eta / q + iso.r1 * eta / q^2 +
          iso.r2 * eta^2 * (3.0 - eta) / q^3
    ahc = iso.mbar * ahs
    zhc = iso.mbar * zhs
    for i in eachindex(iso.x)
        u = iso.d[i] / 2.0
        g = 1.0 / q + 3.0 * u * zeta2 / q^2 +
            2.0 * u^2 * zeta2^2 / q^3
        rho_g_rho = eta / q^2 +
            u * (3.0 * zeta2 / q^2 + 6.0 * zeta2 * eta / q^3) +
            u^2 * (4.0 * zeta2^2 / q^3 + 6.0 * zeta2^2 * eta / q^4)
        weight = iso.x[i] * (iso.model.m[i] - 1.0)
        ahc -= weight * log(g)
        zhc -= weight * rho_g_rho / g
    end
    U = (8.0 * eta - 2.0 * eta^2) / q^4
    V = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (q * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + iso.mbar * U + (1.0 - iso.mbar) * V)
    C2 = -C1^2 * (
        iso.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - iso.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q * (2.0 - eta))^3)
    I1, J1 = _polynomial(iso.a, eta)
    I2, J2 = _polynomial(iso.b, eta)
    rho = eta * iso.rho_per_eta
    number_density = rho * NUMBER_DENSITY_FACTOR
    adisp = -2.0 * pi * number_density * I1 * iso.energy1 -
             pi * number_density * iso.mbar * C1 * I2 * iso.energy2
    zdisp = -2.0 * pi * number_density * J1 * iso.energy1 -
             pi * number_density * iso.mbar *
             (C1 * J2 + C2 * eta * I2) * iso.energy2
    Z = 1.0 + zhc + zdisp
    return (a=ahc + adisp, Z=Z, rho=rho,
            P=R * iso.T * rho * Z)
end

_pressure(iso, eta) = _at_eta(iso, eta).P
_slope(iso, eta) = _at_eta(iso, _seed(eta, 1)).P.g[1]

function _bisect(f, a, b; ftol=0.0, xtol=0.0, maxiter=160)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) || return (NaN, false)
    abs(fa) <= ftol && return (a, true)
    abs(fb) <= ftol && return (b, true)
    signbit(fa) != signbit(fb) || return (NaN, false)
    for iteration in 1:maxiter
        c = a + (b - a) / 2.0
        fc = f(c)
        isfinite(fc) || return (NaN, false)
        if abs(fc) <= ftol || b - a <= xtol
            return (c, true)
        end
        if c == a || c == b
            return (c, abs(fc) <= max(ftol, 1.0e-12))
        end
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
    end
    return (a + (b - a) / 2.0, false)
end

function _extremum(f, a, b, direction)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc = direction * f(c)
    fd = direction * f(d)
    for iteration in 1:48
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = direction * f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = direction * f(d)
        end
    end
    return (a + b) / 2.0
end

function _deduplicate(values; tolerance=5.0e-11)
    result = Float64[]
    for v in sort(values)
        if isempty(result) || abs(v - result[end]) > tolerance
            push!(result, v)
        end
    end
    return result
end

# Locate spinodals before pressure roots. Refinement of derivative extrema
# detects narrow negative-slope regions even when both nearby grid slopes
# are positive, which is useful near the critical temperature.
function _turning_points(iso)
    grid = sort(unique(vcat(
        [0.0],
        exp.(collect(range(log(1.0e-12), log(0.02), length=80))),
        collect(range(0.002, ETA_MAX, length=241)))))
    slopes = [_slope(iso, e) for e in grid]
    all(isfinite, slopes) || return nothing
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if slopes[i] <= slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _extremum(e -> _slope(iso, e),
                                  grid[i - 1], grid[i + 1], 1.0))
        elseif slopes[i] >= slopes[i - 1] && slopes[i] > slopes[i + 1]
            push!(extra, _extremum(e -> _slope(iso, e),
                                  grid[i - 1], grid[i + 1], -1.0))
        end
    end
    append!(grid, extra)
    sort!(grid)
    slopes = [_slope(iso, e) for e in grid]
    all(isfinite, slopes) || return nothing
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        slopes[i] == 0.0 && push!(turns, grid[i])
        if signbit(slopes[i]) != signbit(slopes[i + 1])
            e, ok = _bisect(v -> _slope(iso, v), grid[i], grid[i + 1];
                            xtol=2.0e-13)
            ok && push!(turns, e)
        end
    end
    return _deduplicate(turns)
end

function _interval_root(iso, P, a, b)
    if a == 0.0
        ideal_eta = P / (R * iso.T * iso.rho_per_eta)
        lower = min(b / 2.0, max(nextfloat(0.0), ideal_eta * 1.0e-4))
        for iteration in 1:30
            _pressure(iso, lower) < P && break
            lower *= 0.01
        end
        lower > 0.0 && lower < b || return (NaN, false)
        u, ok = _bisect(v -> _pressure(iso, exp(v)) - P,
                        log(lower), log(b);
                        ftol=max(P * 2.0e-11, 1.0e-280),
                        xtol=2.0e-14)
        return (exp(u), ok)
    end
    # Dense roots can require cancellation of large repulsive/attractive
    # pressures. Account for the associated absolute floating-point floor.
    floor = 2.0e-13 * abs(R * iso.T * iso.rho_per_eta)
    return _bisect(e -> _pressure(iso, e) - P, a, b;
                   ftol=max(P * 2.0e-11, floor))
end

function _density_roots(iso, P, turns)
    turns === nothing && return Float64[]
    bounds = vcat([0.0], turns, [ETA_MAX])
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        a, b = bounds[i], bounds[i + 1]
        b > a || continue
        _slope(iso, (a + b) / 2.0) > 0.0 || continue
        fa = _pressure(iso, a) - P
        fb = _pressure(iso, b) - P
        isfinite(fa) && isfinite(fb) || continue
        if fa == 0.0 || fb == 0.0 || signbit(fa) != signbit(fb)
            e, ok = _interval_root(iso, P, a, b)
            if ok && isfinite(e) && 0.0 < e < ETA_MAX
                state = _at_eta(iso, e)
                if isfinite(state.Z) && state.Z > 0.0 &&
                   _slope(iso, e) >= 0.0
                    push!(roots, e)
                end
            end
        end
    end
    # Keep very dilute roots; an absolute deduplication tolerance is unsuitable.
    result = Float64[]
    for e in sort(roots)
        if isempty(result) || abs(e - result[end]) >
                             1.0e-9 * max(e, result[end])
            push!(result, e)
        end
    end
    return result
end

function _properties(T, rho, x, model)
    td = _seed(T, 1)
    rd = _seed(rho, 2)
    xd = [_seed(x[i], i + 2) for i in eachindex(x)]
    iso = _isotherm(td, xd, model)
    eta = MOMENT_FACTOR * rd * iso.S3
    raw = _at_eta(iso, eta)
    a = raw.a.v
    Z = raw.Z.v
    if !(isfinite(a) && isfinite(Z) && Z > 0.0 &&
         all(isfinite, raw.a.g) && all(isfinite, raw.P.g))
        return nothing
    end
    aT = raw.a.g[1]
    gx = [raw.a.g[i + 2] for i in eachindex(x)]
    weighted = sum(x[i] * gx[i] for i in eachindex(x))
    g = a + Z - 1.0 - log(Z)
    lnphi = [g + gx[i] - weighted for i in eachindex(x)]
    H = R * T * (-T * aT + Z - 1.0)
    Sv = -R * (a + T * aT)
    SP = Sv + R * log(Z)
    all(isfinite, lnphi) && isfinite(H) && isfinite(Sv) ||
        return nothing
    return (rho=rho, Z=Z, a=R * T * a, H=H, Sv=Sv, SP=SP,
            lnphi=lnphi, g=R * T * g, dPdrho=raw.P.g[2])
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), dP_drho_Pa_m3_mol=NaN,
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT equation at fixed molar
density. Zero density is accepted and gives the ideal-gas limit. Negative
pressure or negative mechanical slope is possible inside an unstable region;
`converged` describes evaluation of the EOS, not phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    xv = _composition(x, length(model.m))
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    iso = _isotherm(T, xv, model)
    eta = MOMENT_FACTOR * rho * iso.S3
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(ArgumentError("density must lie below the segment packing limit"))
    raw = _at_eta(iso, eta)
    A = R * T * raw.a
    ok = isfinite(raw.P) && isfinite(raw.Z) && isfinite(A)
    return (P_Pa=raw.P, Z=raw.Z, Ares_J_mol=A, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable density root. `phase` is "vapor", "liquid",
or "stable"; stable selects minimum Gibbs energy among roots at the supplied
composition. Sres_J_mol_K uses the public reference's ideal-gas reference at
the same temperature and density. Sres_PT_J_mol_K supplies the alternative
same-temperature-and-pressure entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    xv = _composition(x, n)
    masses = _masses(molar_mass_g_mol, n)
    ph = string(phase)
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    iso = _isotherm(T, xv, model)
    roots = _density_roots(iso, P, _turning_points(iso))
    isempty(roots) && return _failed_state(
        n, "No mechanically stable pressure root was resolved below the packing limit.")
    if ph == "vapor"
        eta = first(roots)
    elseif ph == "liquid"
        eta = last(roots)
    else
        gibbs = [begin
            s = _at_eta(iso, e)
            s.a + s.Z - 1.0 - log(s.Z)
        end for e in roots]
        eta = roots[argmin(gibbs)]
    end
    rho = eta * iso.rho_per_eta
    props = _properties(T, rho, xv, model)
    props === nothing && return _failed_state(n, "Nonfinite thermodynamic derivatives.")
    props.dPdrho >= 0.0 ||
        return _failed_state(n, "The selected root is mechanically unstable.")
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xv .* masses) / 1000.0,
            Z=props.Z, Ares_J_mol=props.a, Hres_J_mol=props.H,
            Sres_J_mol_K=props.Sv, Sres_PT_J_mol_K=props.SP,
            Gres_J_mol=props.g, lnphi=props.lnphi,
            dP_drho_Pa_m3_mol=props.dPdrho,
            converged=true, message="Pressure root and thermodynamic derivatives resolved.")
end

_single(model, i) =
    _Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]], zeros(1, 1))

function _saturation_eval(iso, turns, logP)
    P = exp(logP)
    roots = _density_roots(iso, P, turns)
    length(roots) >= 2 || return nothing
    ev, el = first(roots), last(roots)
    el > ev * 1.00001 || return nothing
    v, l = _at_eta(iso, ev), _at_eta(iso, el)
    gv = v.a + v.Z - 1.0 - log(v.Z)
    gl = l.a + l.Z - 1.0 - log(l.Z)
    return (f=gl - gv, P=P, rhoL=l.rho, rhoV=v.rho)
end

function _saturation(T, model)
    iso = _isotherm(T, [1.0], model)
    turns = _turning_points(iso)
    (turns === nothing || length(turns) < 2) && return nothing
    upper = _pressure(iso, first(turns))
    lower = max(0.0, _pressure(iso, last(turns)))
    isfinite(upper) && isfinite(lower) && upper > lower && upper > 0.0 ||
        return nothing
    width = upper - lower
    hi = upper - width * 1.0e-9
    lo = lower > 0.0 ? lower + width * 1.0e-9 :
                       max(upper * 1.0e-24, 1.0e-250)
    hi > lo > 0.0 || return nothing
    previous = nothing
    for q in range(log(lo), log(hi), length=96)
        s = _saturation_eval(iso, turns, q)
        s === nothing && continue
        if abs(s.f) < 1.0e-10
            return s
        end
        if previous !== nothing && signbit(previous.f) != signbit(s.f)
            f(v) = begin
                e = _saturation_eval(iso, turns, v)
                e === nothing ? NaN : e.f
            end
            root, ok = _bisect(f, previous.q, q;
                               ftol=1.0e-10, xtol=2.0e-13)
            ok || return nothing
            result = _saturation_eval(iso, turns, root)
            if result !== nothing && abs(result.f) <= 2.0e-8
                return result
            end
            return nothing
        end
        previous = (q=q, f=s.f)
    end
    return nothing
end

# Initial estimates only: actual answers always solve the full mixture EOS.
# Above a component's critical temperature, extrapolate two EOS saturation
# pressures at lower temperatures instead of introducing a compound database.
function _vapor_pressure_guess(T, model)
    sat = _saturation(T, model)
    sat !== nothing && return sat.P
    iso = _isotherm(T, [1.0], model)
    scale = R * T * iso.rho_per_eta
    isfinite(scale) && scale > 0.0 || return NaN
    for fraction in (0.8, 0.65, 0.5, 0.35, 0.25)
        t0 = fraction * T
        s0 = _saturation(t0, model)
        s0 === nothing && continue
        t1 = 0.9 * t0
        s1 = _saturation(t1, model)
        if s1 !== nothing
            slope = (log(s0.P) - log(s1.P)) / (1.0 / t0 - 1.0 / t1)
            logP = log(s0.P) + slope * (1.0 / T - 1.0 / t0)
            return exp(clamp(logP, log(scale) - 160.0, log(scale) + 8.0))
        end
    end
    return exp(clamp(log(scale) - 3.0 * model.m[1] *
                     model.epsilon[1] / T, -600.0, 600.0))
end

function _binary_composition(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    end
    t = exp(w)
    return [t / (1.0 + t), 1.0 / (1.0 + t)]
end

function _bubble_eval(T, x, model, liquid_iso, liquid_turns, q, w)
    isfinite(q) && isfinite(w) && abs(q) < 700.0 && abs(w) < 700.0 ||
        return nothing
    P = exp(q)
    y = _binary_composition(w)
    lroots = _density_roots(liquid_iso, P, liquid_turns)
    isempty(lroots) && return nothing
    vapor_iso = _isotherm(T, y, model)
    vroots = _density_roots(vapor_iso, P, _turning_points(vapor_iso))
    isempty(vroots) && return nothing
    rhoL = last(lroots) * liquid_iso.rho_per_eta
    rhoV = first(vroots) * vapor_iso.rho_per_eta
    # Exclude the ever-present single-phase/trivial solution.
    rhoL > rhoV * 1.00001 || return nothing
    liquid = _properties(T, rhoL, x, model)
    vapor = _properties(T, rhoV, y, model)
    (liquid === nothing || vapor === nothing) && return nothing
    liquid.dPdrho > 0.0 && vapor.dPdrho > 0.0 || return nothing
    F = [log(x[i]) + liquid.lnphi[i] -
         log(y[i]) - vapor.lnphi[i] for i in 1:2]
    all(isfinite, F) || return nothing
    return (F=F, P=P, y=y, rhoL=rhoL, rhoV=rhoV,
            lnphiL=liquid.lnphi, lnphiV=vapor.lnphi)
end

function _bubble_column(evaluate, q, w, base, coordinate)
    h = 2.0e-4
    plus = coordinate == 1 ? evaluate(q + h, w) : evaluate(q, w + h)
    minus = coordinate == 1 ? evaluate(q - h, w) : evaluate(q, w - h)
    if plus !== nothing && minus !== nothing
        return [(plus.F[i] - minus.F[i]) / (2.0 * h) for i in 1:2]
    elseif plus !== nothing
        return [(plus.F[i] - base.F[i]) / h for i in 1:2]
    elseif minus !== nothing
        return [(base.F[i] - minus.F[i]) / h for i in 1:2]
    end
    return nothing
end

function _solve_bubble(evaluate, x, q, w)
    current = evaluate(q, w)
    current === nothing && return nothing
    for iteration in 1:65
        merit = sum(abs2, current.F)
        if maximum(abs, current.F) <= 2.0e-8 &&
           current.rhoL > current.rhoV * 1.0001
            return current
        end
        c1 = _bubble_column(evaluate, q, w, current, 1)
        c2 = _bubble_column(evaluate, q, w, current, 2)
        accepted = false
        if c1 !== nothing && c2 !== nothing
            determinant = c1[1] * c2[2] - c2[1] * c1[2]
            if isfinite(determinant) && abs(determinant) > 1.0e-12
                dq = (-current.F[1] * c2[2] + c2[1] * current.F[2]) /
                     determinant
                dw = (-c1[1] * current.F[2] + current.F[1] * c1[2]) /
                     determinant
                factor = max(1.0, abs(dq) / 1.5, abs(dw) / 3.0)
                dq /= factor
                dw /= factor
                if isfinite(dq) && isfinite(dw)
                    for j in 0:10
                        step = 0.5^j
                        trial = evaluate(q + step * dq, w + step * dw)
                        if trial !== nothing && sum(abs2, trial.F) < merit
                            q += step * dq
                            w += step * dw
                            current = trial
                            accepted = true
                            break
                        end
                    end
                end
            end
        end
        if !accepted
            lk = [log(x[i]) + current.lnphiL[i] -
                  current.lnphiV[i] for i in 1:2]
            high = maximum(lk)
            dq = high + log(sum(exp(v - high) for v in lk))
            target_w = lk[1] - lk[2]
            dw = target_w - w
            factor = max(1.0, abs(dq) / 1.5, abs(dw) / 3.0)
            dq /= factor
            dw /= factor
            for step in (0.5, 0.25, 0.1, 0.05)
                trial = evaluate(q + step * dq, w + step * dw)
                if trial !== nothing && sum(abs2, trial.F) < merit
                    q += step * dq
                    w += step * dw
                    current = trial
                    accepted = true
                    break
                end
            end
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(n, message)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary vapor-liquid equilibrium at fixed temperature and liquid
composition. Pure-fluid calls and binary composition endpoints are supported.
Failure, including absence of a resolved distinct two-phase solution, returns
converged=false and NaN outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)
    if n == 1 || x[1] == 0.0 || x[1] == 1.0
        active = n == 1 || x[1] == 1.0 ? 1 : 2
        result = _saturation(T, _single(model, active))
        result === nothing && return _failed_bubble(
            n, "No distinct pure-fluid saturation solution was resolved.")
        return (P_Pa=result.P, y_vapor=copy(x),
                rho_liquid_mol_m3=result.rhoL,
                rho_vapor_mol_m3=result.rhoV, converged=true,
                message="Pure-fluid fugacities agree.")
    end
    liquid_iso = _isotherm(T, x, model)
    liquid_turns = _turning_points(liquid_iso)
    liquid_turns === nothing && return _failed_bubble(
        n, "The liquid isotherm could not be resolved numerically.")
    guesses = [_vapor_pressure_guess(T, _single(model, i)) for i in 1:2]
    all(v -> isfinite(v) && v > 0.0, guesses) ||
        return _failed_bubble(n, "Finite bubble initialization could not be formed.")
    P0 = sum(x .* guesses)
    isfinite(P0) && P0 > 0.0 ||
        return _failed_bubble(n, "Bubble initialization overflowed.")
    q0 = log(P0)
    w0 = log(x[1]) + log(guesses[1]) - log(x[2]) - log(guesses[2])
    w0 = clamp(w0, -60.0, 60.0)
    wx = log(x[1]) - log(x[2])
    evaluate(q, w) = _bubble_eval(T, x, model, liquid_iso, liquid_turns, q, w)
    starts = ((q0, w0),
              (q0 - log(3.0), w0), (q0 + log(3.0), w0),
              (q0 - log(10.0), w0), (q0 + log(10.0), w0),
              (q0, w0 - 2.0), (q0, w0 + 2.0), (q0, wx),
              (q0 - log(30.0), w0), (q0 + log(30.0), w0))
    for (q, w) in starts
        result = _solve_bubble(evaluate, x, q, w)
        if result !== nothing
            return (P_Pa=result.P, y_vapor=result.y,
                    rho_liquid_mol_m3=result.rhoL,
                    rho_vapor_mol_m3=result.rhoV, converged=true,
                    message="Both component fugacities agree in distinct mechanically stable phases.")
        end
    end
    return _failed_bubble(
        n, "No distinct binary vapor-liquid solution converged from the EOS-based initial estimates.")
end

end