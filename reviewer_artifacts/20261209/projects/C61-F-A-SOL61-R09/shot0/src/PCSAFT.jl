module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-9

# Gross and Sadowski (2001), Table 1; rows are powers zero through six.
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

# A small second-order forward differentiation type. Coordinates are
# log(molar density), log(temperature), and the independent mole fractions.
# Composition coordinates are deliberately not renormalized inside the EOS.
const ZERO_D = (0.0, 0.0, 0.0, 0.0)
const ZERO_H = ntuple(_ -> 0.0, 16)

struct _Jet
    v::Float64
    d::NTuple{4,Float64}
    h::NTuple{16,Float64}
end

_Jet(v::Real) = _Jet(Float64(v), ZERO_D, ZERO_H)

@inline _hi(i, j) = 4 * (i - 1) + j
@inline _h(a::_Jet, i, j) = a.h[_hi(i, j)]

function _seed(v::Float64, coordinate::Int, logarithmic::Bool)
    first = logarithmic ? v : 1.0
    d = ntuple(i -> i == coordinate ? first : 0.0, 4)
    h = ntuple(i -> logarithmic && i == _hi(coordinate, coordinate) ? v : 0.0, 16)
    return _Jet(v, d, h)
end

function Base.:+(a::_Jet, b::_Jet)
    return _Jet(a.v + b.v,
                ntuple(i -> a.d[i] + b.d[i], 4),
                ntuple(i -> a.h[i] + b.h[i], 16))
end
Base.:+(a::_Jet, b::Real) = _Jet(a.v + Float64(b), a.d, a.h)
Base.:+(a::Real, b::_Jet) = b + a

function Base.:-(a::_Jet)
    return _Jet(-a.v, ntuple(i -> -a.d[i], 4), ntuple(i -> -a.h[i], 16))
end
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::_Jet) = (-b) + a

function Base.:*(a::_Jet, b::_Jet)
    d = ntuple(i -> a.d[i] * b.v + a.v * b.d[i], 4)
    h = ntuple(16) do k
        i = div(k - 1, 4) + 1
        j = mod(k - 1, 4) + 1
        a.h[k] * b.v + a.v * b.h[k] +
            a.d[i] * b.d[j] + b.d[i] * a.d[j]
    end
    return _Jet(a.v * b.v, d, h)
end

function Base.:*(a::_Jet, b::Real)
    c = Float64(b)
    return _Jet(a.v * c,
                ntuple(i -> a.d[i] * c, 4),
                ntuple(i -> a.h[i] * c, 16))
end
Base.:*(a::Real, b::_Jet) = b * a

function _unary(a::_Jet, value::Float64, first::Float64, second::Float64)
    d = ntuple(i -> first * a.d[i], 4)
    h = ntuple(16) do k
        i = div(k - 1, 4) + 1
        j = mod(k - 1, 4) + 1
        first * a.h[k] + second * a.d[i] * a.d[j]
    end
    return _Jet(value, d, h)
end

function Base.inv(a::_Jet)
    v = inv(a.v)
    return _unary(a, v, -v * v, 2.0 * v * v * v)
end
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_Jet) = Float64(a) * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _Jet(1.0)
    n == 1 && return a
    return _unary(a, a.v^n,
                  Float64(n) * a.v^(n - 1),
                  Float64(n * (n - 1)) * a.v^(n - 2))
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _unary(a, v, v, v)
end

function Base.log(a::_Jet)
    q = inv(a.v)
    return _unary(a, log(a.v), q, -q * q)
end

function Base.log1p(a::_Jet)
    q = inv(1.0 + a.v)
    return _unary(a, log1p(a.v), q, -q * q)
end

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    eij::Matrix{Float64}
    sij3::Matrix{Float64}
end

function _positive_scalar(value, label)
    v = try
        Float64(value)
    catch
        throw(ArgumentError("$label must be a finite positive number"))
    end
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, label)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    v = try
        Float64.(collect(value))
    catch
        throw(ArgumentError("$label must contain real numbers"))
    end
    all(isfinite, v) || throw(ArgumentError("$label must contain finite numbers"))
    return v
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("exactly one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter lengths must agree"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij must have size ($n, $n)"))
    kk = try
        Float64.(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    energies = zeros(n, n)
    diameters = zeros(n, n)
    for i in 1:n, j in 1:n
        interaction = i == j ? 0.0 : 0.5 * (kk[i, j] + kk[j, i])
        energies[i, j] = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - interaction)
        diameters[i, j] = (0.5 * ss[i] + 0.5 * ss[j])^3
    end
    all(isfinite, energies) && all(isfinite, diameters) ||
        throw(ArgumentError("component parameters exceed the numerical range"))
    return _Model(mm, ss, ee, energies, diameters)
end

function _composition(x, n)
    xx = _vector(x, "composition")
    length(xx) == n || throw(ArgumentError("composition length must match parameters"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("composition entries must be nonnegative"))
    total = sum(xx)
    isfinite(total) && total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one within 1e-8"))
    return xx ./ total
end

function _masses(masses, n)
    mw = _vector(masses, "molar_mass_g_mol")
    length(mw) == n || throw(ArgumentError("molar mass length must match parameters"))
    all(v -> v > 0.0, mw) || throw(ArgumentError("molar masses must be positive"))
    return mw
end

function _alpha(T, x, p::_Model)
    moment = 0.0
    for i in eachindex(x)
        d = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        moment += x[i] * p.m[i] * d^3
    end
    alpha = NUMBER_DENSITY_FACTOR * (pi / 6.0) * moment
    isfinite(alpha) && alpha > 0.0 ||
        throw(ArgumentError("parameters exceed the numerical range"))
    return alpha
end

# Reduced residual Helmholtz energy Ares/(N k T). Distances are in angstrom;
# rho is supplied in mol/m3 and converted here to molecular number density.
function _helmholtz(T::_Jet, rho::_Jet, x::Vector{_Jet}, p::_Model)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)) for i in 1:n]
    rn = rho * NUMBER_DENSITY_FACTOR
    c = [_Jet(0.0) for _ in 1:4]
    mbar = _Jet(0.0)
    for i in 1:n
        mbar += x[i] * p.m[i]
        for power in 0:3
            c[power + 1] += (pi / 6.0) * x[i] * p.m[i] * d[i]^power
        end
    end
    eta = rn * c[4]
    zeta2 = rn * c[3]
    om = 1.0 - eta

    # A.6 expressed through density-independent moments. This has no
    # division by density or eta and remains differentiable at rho = 0.
    ahs = 3.0 * rn * c[2] * c[3] / (c[1] * om) +
          rn * c[3]^3 / (c[1] * c[4] * om^2) +
          (c[3]^3 / (c[1] * c[4]^2) - 1.0) * log1p(-eta)
    ahc = mbar * ahs
    for i in 1:n
        contact = inv(om) + 1.5 * d[i] * zeta2 / om^2 +
                  0.5 * d[i]^2 * zeta2^2 / om^3
        ahc -= x[i] * (p.m[i] - 1.0) * log(contact)
    end

    chain1 = (mbar - 1.0) / mbar
    chain2 = chain1 * (mbar - 2.0) / mbar
    i1 = _Jet(0.0)
    i2 = _Jet(0.0)
    # Horner evaluation of A.16--A.19.
    for k in 7:-1:1
        ak = A0[k] + chain1 * A1[k] + chain2 * A2[k]
        bk = B0[k] + chain1 * B1[k] + chain2 * B2[k]
        i1 = i1 * eta + ak
        i2 = i2 * eta + bk
    end

    f = (8.0 * eta - 2.0 * eta^2) / om^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (om * (2.0 - eta))^2
    c1 = inv(1.0 + mbar * f + (1.0 - mbar) * g)

    s1 = _Jet(0.0)
    s2 = _Jet(0.0)
    for i in 1:n, j in 1:n
        weight = x[i] * x[j] * p.m[i] * p.m[j] * p.sij3[i, j]
        energy = p.eij[i, j] / T
        s1 += weight * energy
        s2 += weight * energy^2
    end
    adisp = -2.0 * pi * rn * i1 * s1 - pi * rn * mbar * c1 * i2 * s2
    return ahc + adisp
end

function _raw(T::Float64, rho::Float64, x::Vector{Float64}, p::_Model)
    tt = _seed(T, 2, true)
    rr = _seed(rho, 1, true)
    xx = [_seed(x[i], i + 2, false) for i in eachindex(x)]
    a = _helmholtz(tt, rr, xx, p)
    Z = 1.0 + a.d[1]
    P = rho * R * T * Z
    weighted = sum(x[i] * a.d[i + 2] for i in eachindex(x))
    mu = [a.v + Z - 1.0 + a.d[i + 2] - weighted for i in eachindex(x)]
    lnphi = Z > 0.0 ? mu .- log(Z) : fill(NaN, length(x))
    stiffness = Z + _h(a, 1, 1)
    return (a=a, Z=Z, P=P, mu=mu, lnphi=lnphi,
            stiffness=stiffness, dp_dlogrho=rho * R * T * stiffness)
end

# Derivative of mu_res/(RT) with respect to log(rho) or an independent x.
function _mu_gradient(raw, x, component, coordinate)
    a = raw.a
    weighted = sum(x[i] * _h(a, i + 2, coordinate) for i in eachindex(x))
    result = a.d[coordinate] + _h(a, 1, coordinate) +
             _h(a, component + 2, coordinate) - weighted
    if coordinate >= 3
        result -= a.d[coordinate]
    end
    return result
end

function _bisect_zero(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) || return NaN
    for _ in 1:100
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        hi - lo <= 2.0e-14 * max(abs(mid), 1.0e-8) && break
    end
    return 0.5 * (lo + hi)
end

function _minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = hi - ratio * (hi - lo)
    d = lo + ratio * (hi - lo)
    fc, fd = f(c), f(d)
    for _ in 1:55
        if fc < fd
            hi, d, fd = d, c, fc
            c = hi - ratio * (hi - lo)
            fc = f(c)
        else
            lo, c, fc = c, d, fd
            d = lo + ratio * (hi - lo)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

function _deduplicate(values)
    sort!(values)
    result = Float64[]
    for v in values
        if isfinite(v) &&
           (isempty(result) || abs(v - result[end]) > 1.0e-10 * max(abs(v), 1.0e-6))
            push!(result, v)
        end
    end
    return result
end

# Find turning points first, then solve on increasing pressure branches.
# Minimizing sampled positive stiffness minima also detects narrow
# subcritical loops that would otherwise fall between grid points.
function _spinodals(T, x, p, alpha)
    grid = vcat(0.0,
                collect(10.0 .^ range(-12.0, log10(0.01); length=72)),
                collect(range(0.01, ETA_MAX; length=481)))
    unique!(sort!(grid))
    stiffness(eta) = _raw(T, eta / alpha, x, p).stiffness
    values = [stiffness(eta) for eta in grid]
    all(isfinite, values) || error("nonfinite EOS during density bracketing")
    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        if values[i] == 0.0
            push!(extrema, grid[i])
        elseif signbit(values[i]) != signbit(values[i + 1])
            push!(extrema, _bisect_zero(stiffness, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if values[i - 1] > 0.0 && values[i] > 0.0 && values[i + 1] > 0.0 &&
           values[i] < values[i - 1] && values[i] < values[i + 1]
            eta, q = _minimum(stiffness, grid[i - 1], grid[i + 1])
            if q < 0.0
                push!(extrema, _bisect_zero(stiffness, grid[i - 1], eta))
                push!(extrema, _bisect_zero(stiffness, eta, grid[i + 1]))
            end
        end
    end
    return _deduplicate(extrema)
end

function _pressure_root(T, P, x, p, alpha, lo, hi)
    ideal = alpha * P / (R * T)
    eta = lo < ideal < hi ? ideal : 0.5 * (lo + hi)
    tolerance = max(1.0e-7, 1.0e-10 * P)
    for _ in 1:120
        raw = _raw(T, eta / alpha, x, p)
        f = raw.P - P
        abs(f) <= tolerance && return eta / alpha
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        slope = (R * T / alpha) * raw.stiffness
        candidate = eta - f / slope
        eta = isfinite(candidate) && lo < candidate < hi ?
              candidate : 0.5 * (lo + hi)
    end
    raw = _raw(T, eta / alpha, x, p)
    return abs(raw.P - P) <= max(1.0e-6, 2.0e-9 * P) ? eta / alpha : NaN
end

function _density_roots(T, P, x, p)
    alpha = _alpha(T, x, p)
    nodes = vcat(0.0, _spinodals(T, x, p, alpha), ETA_MAX)
    roots = Float64[]
    for i in 1:(length(nodes) - 1)
        lo, hi = nodes[i], nodes[i + 1]
        hi > lo || continue
        middle = _raw(T, (0.5 * (lo + hi)) / alpha, x, p)
        middle.stiffness > 0.0 || continue
        pl = _raw(T, lo / alpha, x, p).P
        ph = _raw(T, hi / alpha, x, p).P
        pl <= P <= ph || continue
        rho = _pressure_root(T, P, x, p, alpha, lo, hi)
        if isfinite(rho) && rho > 0.0
            raw = _raw(T, rho, x, p)
            if raw.stiffness > 0.0 && raw.Z > 0.0
                push!(roots, rho)
            end
        end
    end
    return _deduplicate(roots)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at fixed molar density. Returns pressure in Pa,
the full compressibility factor Z, and residual Helmholtz energy in J/mol.
Zero density is accepted and returns the ideal dilute limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "temperature")
    rho = try
        Float64(rho_mol_m3)
    catch
        throw(ArgumentError("molar density must be a finite nonnegative number"))
    end
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    eta = rho * _alpha(T, xx, p)
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds the supported physical domain"))
    raw = _raw(T, rho, xx, p)
    finite = isfinite(raw.P) && isfinite(raw.Z) && isfinite(raw.a.v)
    return (P_Pa=raw.P, Z=raw.Z, Ares_J_mol=R * T * raw.a.v,
            converged=finite, eta=eta, mechanically_stable=raw.stiffness > 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous EOS at specified pressure. `phase` is "vapor",
"liquid", or "stable". Stable selects the minimum homogeneous Gibbs
energy among mechanically stable density roots at the supplied composition.

Sres_J_mol_K is the residual entropy at equal T and molar density,
matching the disclosed public reference convention. The equal-T,P
entropy is additionally returned as Sres_TP_J_mol_K.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive_scalar(T_K, "temperature")
    P = _positive_scalar(P_Pa, "pressure")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    p = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    mw = _masses(molar_mass_g_mol, length(p.m))
    roots = _density_roots(T, P, xx, p)
    isempty(roots) && error("no mechanically stable density root found below the packing limit")
    selected = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        energies = [_raw(T, rho, xx, p) for rho in roots]
        argmin([v.a.v + v.Z - 1.0 - log(v.Z) for v in energies])
    end
    rho = roots[selected]
    raw = _raw(T, rho, xx, p)
    Ares = R * T * raw.a.v
    Hres = R * T * (-raw.a.d[2] + raw.Z - 1.0)
    Sres = R * (-raw.a.d[2] - raw.a.v)
    STP = Sres + R * log(raw.Z)
    finite = all(isfinite, (rho, raw.Z, Ares, Hres, Sres)) &&
             all(isfinite, raw.lnphi)
    residual = abs(raw.P - P) / P
    return (rho_mol_m3=rho, rho_kg_m3=rho * sum(xx .* mw) * 1.0e-3,
            Z=raw.Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
            Sres_J_mol_K=Sres, Sres_TP_J_mol_K=STP,
            Gres_J_mol=R * T * (raw.a.v + raw.Z - 1.0 - log(raw.Z)),
            lnphi=raw.lnphi, phi=exp.(raw.lnphi),
            converged=finite && residual <= 2.0e-8,
            pressure_residual=residual, density_roots_mol_m3=roots,
            phase=phase, eta=rho * _alpha(T, xx, p))
end

# Logistic evaluation retains the smaller mole fraction explicitly.
function _binary_y(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Bubble unknowns are log(rho_liquid), log(rho_vapor), and log(y1/y2).
# Pressure and chemical potential equalities avoid log(Z) during iterations,
# permitting intermediate negative pressures without defining a fugacity there.
function _bubble_system(q, T, x, p, active)
    all(isfinite, q) || return nothing
    abs(q[1]) < 700.0 && abs(q[2]) < 700.0 || return nothing
    q[1] > q[2] + 1.0e-5 || return nothing
    pure = active != 0
    if !pure && abs(q[3]) > 700.0
        return nothing
    end
    y = pure ? copy(x) : _binary_y(q[3])
    rhoL, rhoV = exp(q[1]), exp(q[2])
    rhoL * _alpha(T, x, p) < ETA_MAX || return nothing
    rhoV * _alpha(T, y, p) < ETA_MAX || return nothing
    liquid = _raw(T, rhoL, x, p)
    vapor = _raw(T, rhoV, y, p)
    scale = R * T * rhoV
    scale > 0.0 && isfinite(scale) || return nothing
    components = pure ? (active,) : (1, 2)
    dimension = pure ? 2 : 3
    f = zeros(dimension)
    J = zeros(dimension, dimension)
    f[1] = (liquid.P - vapor.P) / scale
    J[1, 1] = liquid.dp_dlogrho / scale
    J[1, 2] = -vapor.dp_dlogrho / scale - f[1]
    dy = pure ? 0.0 : y[1] * y[2]
    if !pure
        J[1, 3] = -(_h(vapor.a, 1, 3) - _h(vapor.a, 1, 4)) * dy
    end
    for (row, component) in enumerate(components)
        i = row + 1
        f[i] = q[1] - q[2] + log(x[component]) - log(y[component]) +
               liquid.mu[component] - vapor.mu[component]
        J[i, 1] = 1.0 + _mu_gradient(liquid, x, component, 1)
        J[i, 2] = -1.0 - _mu_gradient(vapor, y, component, 1)
        if !pure
            ideal = component == 1 ? y[2] : -y[1]
            composition = (_mu_gradient(vapor, y, component, 3) -
                           _mu_gradient(vapor, y, component, 4)) * dy
            J[i, 3] = -ideal - composition
        end
    end
    all(isfinite, f) && all(isfinite, J) || return nothing
    return (f=f, J=J, liquid=liquid, vapor=vapor, y=y,
            rhoL=rhoL, rhoV=rhoV)
end

function _bubble_attempt(initial, T, x, p, active)
    q = copy(initial)
    current = _bubble_system(q, T, x, p, active)
    current === nothing && return nothing
    for iteration in 1:120
        maximum(abs.(current.f)) < 2.0e-9 && begin
            L, V = current.liquid, current.vapor
            pressure = 0.5 * (L.P + V.P)
            if pressure > 0.0 && L.Z > 0.0 && V.Z > 0.0 &&
               L.stiffness > 0.0 && V.stiffness > 0.0 &&
               current.rhoL > current.rhoV * 1.0001 &&
               abs(L.P - V.P) / pressure < 2.0e-8
                return (P_Pa=pressure, y_vapor=current.y ./ sum(current.y),
                        rho_liquid_mol_m3=current.rhoL,
                        rho_vapor_mol_m3=current.rhoV,
                        converged=true, iterations=iteration,
                        pressure_residual=abs(L.P - V.P) / pressure,
                        chemical_potential_residual=maximum(abs.(current.f[2:end])),
                        message="distinct mechanically stable coexisting phases")
            end
            return nothing
        end
        step = try
            -(current.J \ current.f)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        limiter = max(1.0, abs(step[1]) / 0.6, abs(step[2]) / 0.8)
        if active == 0
            limiter = max(limiter, abs(step[3]) / 2.0)
        end
        step ./= limiter
        merit = sum(abs2, current.f)
        accepted = false
        factor = 1.0
        for _ in 1:28
            trial_q = q .+ factor .* step
            trial = _bubble_system(trial_q, T, x, p, active)
            if trial !== nothing
                trial_merit = sum(abs2, trial.f)
                if trial_merit < merit * (1.0 - 1.0e-4 * factor) ||
                   maximum(abs.(trial.f)) < 2.0e-9
                    q = trial_q
                    current = trial
                    accepted = true
                    break
                end
            end
            factor *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble calculation with explicit component parameters.
Solves equal pressure and both component chemical potentials using an
analytic Jacobian and multiple density starts. Pure-composition endpoints
use the corresponding pure saturation equations. Failure returns
converged=false and NaN outputs; no single-phase solution is accepted.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "temperature")
    p = _model(m, sigma_A, epsilon_K, kij)
    length(p.m) == 2 || throw(ArgumentError("bubble_point requires two components"))
    x = _composition(x_liquid, 2)
    _masses(molar_mass_g_mol, 2)
    active = x[1] == 0.0 ? 2 : (x[2] == 0.0 ? 1 : 0)
    alphaL = _alpha(T, x, p)

    # Initial ideal-vapor component densities follow directly from the
    # dense liquid's chemical potentials, not from critical-property fits
    # or component-specific guesses.
    for etaL in (0.40, 0.45, 0.35, 0.50, 0.30, 0.55, 0.25, 0.60, 0.18, 0.65)
        rhoL = etaL / alphaL
        liquid = _raw(T, rhoL, x, p)
        all(isfinite, liquid.mu) || continue
        qL = log(rhoL)
        if active != 0
            y = copy(x)
            qV = qL + liquid.mu[active]
            w = 0.0
        else
            weights = [log(x[i]) + liquid.mu[i] for i in 1:2]
            shift = maximum(weights)
            logsum = shift + log(exp(weights[1] - shift) + exp(weights[2] - shift))
            qV = qL + logsum
            w = clamp(weights[1] - weights[2], -690.0, 690.0)
            y = _binary_y(w)
        end
        vapor_limit = log(0.15 / _alpha(T, y, p))
        qV = min(qV, qL - log(3.0), vapor_limit)
        qV = max(qV, -690.0)
        for multiplier in (1.0, 0.25, 2.0, 0.05)
            startV = min(qV + log(multiplier), qL - log(2.0), vapor_limit)
            initial = active != 0 ? [qL, startV] : [qL, startV, w]
            result = _bubble_attempt(initial, T, x, p, active)
            result !== nothing && return result
        end
    end
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, iterations=0, pressure_residual=NaN,
            chemical_potential_residual=NaN,
            message="no distinct stable vapor-liquid solution found; the state may be outside the coexistence region or the nonlinear solve failed")
end

end