module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, CalculationError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0)) - 1.0e-10

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

# First-order forward differentiation. Each independent variable has a
# separate derivative slot; no numerical differences enter state properties.
struct _D{N} <: Number
    v::Float64
    g::NTuple{N,Float64}
end

_D{N}(v::Real) where {N} =
    _D{N}(Float64(v), ntuple(_ -> 0.0, N))

_seed(v::Real, i::Int, ::Val{N}) where {N} =
    _D{N}(Float64(v), ntuple(j -> j == i ? 1.0 : 0.0, N))

Base.zero(a::_D{N}) where {N} = _D{N}(0.0)
Base.one(a::_D{N}) where {N} = _D{N}(1.0)

Base.:+(a::_D{N}, b::_D{N}) where {N} =
    _D{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N))
Base.:+(a::_D{N}, b::Real) where {N} =
    _D{N}(a.v + Float64(b), a.g)
Base.:+(a::Real, b::_D) = b + a

Base.:-(a::_D{N}) where {N} =
    _D{N}(-a.v, ntuple(i -> -a.g[i], N))
Base.:-(a::_D{N}, b::_D{N}) where {N} =
    _D{N}(a.v - b.v, ntuple(i -> a.g[i] - b.g[i], N))
Base.:-(a::_D, b::Real) = a + (-b)
Base.:-(a::Real, b::_D) = a + (-b)

Base.:*(a::_D{N}, b::_D{N}) where {N} =
    _D{N}(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N))
Base.:*(a::_D{N}, b::Real) where {N} =
    _D{N}(a.v * Float64(b), ntuple(i -> a.g[i] * Float64(b), N))
Base.:*(a::Real, b::_D) = b * a

Base.:/(a::_D{N}, b::_D{N}) where {N} =
    _D{N}(a.v / b.v,
          ntuple(i -> (a.g[i] - (a.v / b.v) * b.g[i]) / b.v, N))
Base.:/(a::_D{N}, b::Real) where {N} =
    _D{N}(a.v / Float64(b), ntuple(i -> a.g[i] / Float64(b), N))
Base.:/(a::Real, b::_D{N}) where {N} =
    _D{N}(Float64(a) / b.v,
          ntuple(i -> -Float64(a) * b.g[i] / b.v^2, N))

function Base.:^(a::_D{N}, n::Integer) where {N}
    n == 0 && return _D{N}(1.0)
    value = a.v^n
    multiplier = n * a.v^(n - 1)
    return _D{N}(value, ntuple(i -> multiplier * a.g[i], N))
end

function Base.exp(a::_D{N}) where {N}
    v = exp(a.v)
    return _D{N}(v, ntuple(i -> v * a.g[i], N))
end
Base.log(a::_D{N}) where {N} =
    _D{N}(log(a.v), ntuple(i -> a.g[i] / a.v, N))
Base.log1p(a::_D{N}) where {N} =
    _D{N}(log1p(a.v), ntuple(i -> a.g[i] / (1.0 + a.v), N))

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

struct _Data
    x::Vector{Float64}
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite real numbers"))
    return result
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    value = Float64(v)
    (isfinite(value) && value > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return value
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(t -> t > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(t -> t > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(t -> t >= 0.0, ee) ||
        throw(ArgumentError("segment energies must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    return _Data(xx, mm, ss, ee, kk)
end

function _masses(mass, n)
    masses = _vector(mass, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(t -> t > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

function _phase(phase)
    p = lowercase(String(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return p
end

_withx(d::_Data, x) = _Data(collect(x), d.m, d.sigma, d.epsilon, d.kij)

# Simultaneously evaluate I1, I2, and derivatives of eta*I1 and eta*I2.
function _integrals(eta, mbar)
    f = (mbar - 1.0) / mbar
    h = f * (mbar - 2.0) / mbar
    i1 = 0.0 * (eta + mbar)
    i2 = i1
    di1 = i1
    di2 = i1
    for j in 7:-1:1
        a = A0[j] + f * A1[j] + h * A2[j]
        b = B0[j] + f * B1[j] + h * B2[j]
        i1 = i1 * eta + a
        i2 = i2 * eta + b
        di1 = di1 * eta + j * a
        di2 = di2 * eta + j * b
    end
    return i1, i2, di1, di2
end

# Reduced residual Helmholtz energy and full compressibility factor.
# rho is mol/m^3; microscopic distances remain in angstrom.
# The routine also accepts _D numbers for differentiation.
function _core(T, rho, x, data::_Data)
    n = length(x)
    d = [data.sigma[i] * (1.0 - 0.12 * exp(-3.0 * data.epsilon[i] / T))
         for i in 1:n]
    q0 = 0.0 * (T + rho + x[1])
    q1 = q0
    q2 = q0
    q3 = q0
    for i in 1:n
        w = x[i] * data.m[i]
        q0 = q0 + w
        q1 = q1 + w * d[i]
        q2 = q2 + w * d[i]^2
        q3 = q3 + w * d[i]^3
    end
    number_density = rho * NUMBER_DENSITY_FACTOR
    eta = (pi / 6.0) * number_density * q3
    zeta2 = (pi / 6.0) * number_density * q2
    u = 1.0 - eta

    # A.6 rewritten using density-independent moment ratios. This avoids
    # dividing vanishing zeta quantities and retains the ideal-gas limit.
    moment12 = q1 * q2 / (q0 * q3)
    moment222 = q2^3 / (q0 * q3^2)
    ahs = 3.0 * moment12 * eta / u +
          moment222 * eta / u^2 +
          (moment222 - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * moment12 * eta / u^2 +
          moment222 * eta^2 * (3.0 - eta) / u^3

    chain_a = 0.0 * ahs
    chain_z = chain_a
    for i in 1:n
        v = d[i] / 2.0
        gm1 = eta / u + 3.0 * v * zeta2 / u^2 +
              2.0 * v^2 * zeta2^2 / u^3
        rho_dg = eta / u^2 +
                 v * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
                 v^2 * (4.0 * zeta2^2 / u^3 +
                        6.0 * zeta2^2 * eta / u^4)
        weight = x[i] * (data.m[i] - 1.0)
        chain_a = chain_a + weight * log1p(gm1)
        chain_z = chain_z + weight * rho_dg / (1.0 + gm1)
    end
    ahc = q0 * ahs - chain_a
    zhc = q0 * zhs - chain_z

    i1, i2, di1, di2 = _integrals(eta, q0)
    c1 = 1.0 / (1.0 +
         q0 * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - q0) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2))
    c2 = -c1^2 * (
         q0 * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
         (1.0 - q0) *
         (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
         (u^3 * (2.0 - eta)^3))

    s1 = 0.0 * ahs
    s2 = s1
    for i in 1:n, j in 1:n
        sigmaij = (data.sigma[i] + data.sigma[j]) / 2.0
        epsilonij = sqrt(data.epsilon[i] * data.epsilon[j]) *
                    (1.0 - data.kij[i, j])
        e = epsilonij / T
        w = x[i] * x[j] * data.m[i] * data.m[j] * sigmaij^3
        s1 = s1 + w * e
        s2 = s2 + w * e^2
    end

    adisp = -2.0 * pi * number_density * i1 * s1 -
             pi * number_density * q0 * c1 * i2 * s2
    zdisp = -2.0 * pi * number_density * di1 * s1 -
             pi * number_density * q0 * (c1 * di2 + c2 * eta * i2) * s2
    return (a = ahc + adisp, Z = 1.0 + zhc + zdisp, eta = eta)
end

function _packing_factor(T, d::_Data)
    total = 0.0
    for i in eachindex(d.x)
        diameter = d.sigma[i] *
                   (1.0 - 0.12 * exp(-3.0 * d.epsilon[i] / T))
        total += d.x[i] * d.m[i] * diameter^3
    end
    factor = (pi / 6.0) * NUMBER_DENSITY_FACTOR * total
    (isfinite(factor) && factor > 0.0) ||
        throw(CalculationError("packing-factor calculation overflowed"))
    return factor
end

struct _Curve
    T::Float64
    data::_Data
    factor::Float64
    bounds::Vector{Float64}
end

# Returns pressure and its derivative with respect to packing fraction.
function _peta(T, data, factor, eta)
    r = _seed(eta, 1, Val(1)) / factor
    result = _core(T, r, data.x, data)
    p = R * T * r * result.Z
    return p.v, p.g[1]
end
_peta(c::_Curve, eta) = _peta(c.T, c.data, c.factor, eta)

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(CalculationError("root is not bracketed"))
    for _ in 1:100
        mid = (a + b) / 2.0
        fm = f(mid)
        isfinite(fm) || throw(CalculationError("nonfinite root residual"))
        (fm == 0.0 || b - a <= 2.0e-14) && return mid
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
        end
    end
    return (a + b) / 2.0
end

# Locate spinodals before solving pressure. Monotonic intervals make branch
# selection independent of a Newton starting density.
function _curve(T, data::_Data)
    factor = _packing_factor(T, data)
    grid = sort!(unique(vcat(
        [0.0],
        exp.(range(log(1.0e-12), log(0.02), length = 80)),
        collect(range(0.02, ETA_LIMIT, length = 361)))))
    spinodals = Float64[]
    previous = grid[1]
    dp_previous = _peta(T, data, factor, previous)[2]
    for eta in grid[2:end]
        dp = _peta(T, data, factor, eta)[2]
        (isfinite(dp_previous) && isfinite(dp)) ||
            throw(CalculationError("nonfinite pressure derivative"))
        if dp_previous == 0.0 && previous > 0.0
            push!(spinodals, previous)
        elseif dp == 0.0
            push!(spinodals, eta)
        elseif signbit(dp_previous) != signbit(dp)
            root = _bisect_zero(
                t -> _peta(T, data, factor, t)[2], previous, eta)
            push!(spinodals, root)
        end
        previous = eta
        dp_previous = dp
    end
    sort!(spinodals)
    unique_spins = Float64[]
    for s in spinodals
        if 0.0 < s < ETA_LIMIT &&
           (isempty(unique_spins) || abs(s - unique_spins[end]) > 1.0e-13)
            push!(unique_spins, s)
        end
    end
    return _Curve(T, data, factor, vcat([0.0], unique_spins, [ETA_LIMIT]))
end

function _stable_intervals(c::_Curve)
    intervals = Tuple{Float64,Float64,Float64,Float64}[]
    for i in 1:(length(c.bounds) - 1)
        lo = c.bounds[i]
        hi = c.bounds[i + 1]
        if _peta(c, (lo + hi) / 2.0)[2] > 0.0
            plo = _peta(c, lo)[1]
            phi = _peta(c, hi)[1]
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(intervals, (lo, hi, plo, phi))
            end
        end
    end
    return intervals
end

function _pressure_root(c::_Curve, P, lo, hi)
    tolerance = max(1.0e-8, 1.0e-10 * P)
    ideal_eta = P * c.factor / (R * c.T)
    t = lo < ideal_eta < hi ? ideal_eta : (lo + hi) / 2.0
    best = t
    best_residual = Inf
    for _ in 1:120
        p, dp = _peta(c, t)
        f = p - P
        isfinite(f) || throw(CalculationError("nonfinite pressure residual"))
        if abs(f) < best_residual
            best = t
            best_residual = abs(f)
        end
        if t > 0.0 && abs(f) <= tolerance
            return t
        end
        if f > 0.0
            hi = t
        else
            lo = t
        end
        candidate = dp > 0.0 && isfinite(dp) ? t - f / dp : NaN
        if !(isfinite(candidate) && lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        if candidate == t || candidate == lo || candidate == hi
            break
        end
        t = candidate
    end
    if best > 0.0 && best_residual <= max(tolerance, 1.0e-6, 1.0e-8 * P)
        return best
    end
    throw(CalculationError("density root did not meet the pressure tolerance"))
end

function _density_roots(c::_Curve, P)
    roots = Float64[]
    for (lo, hi, plo, phi) in _stable_intervals(c)
        if plo <= P <= phi
            eta = _pressure_root(c, P, lo, hi)
            if eta > 0.0 &&
               (isempty(roots) || abs(eta - roots[end]) > 1.0e-12)
                push!(roots, eta)
            end
        end
    end
    return roots
end

function _select_density(c::_Curve, P, phase)
    roots = _density_roots(c, P)
    isempty(roots) &&
        throw(CalculationError("no mechanically stable density root was found"))
    if phase == "vapor"
        eta = first(roots)
    elseif phase == "liquid"
        eta = last(roots)
    else
        best_g = Inf
        eta = roots[1]
        for candidate in roots
            r = candidate / c.factor
            state = _core(c.T, r, c.data.x, c.data)
            if state.Z > 0.0
                g = state.a + state.Z - 1.0 - log(state.Z)
                if g < best_g
                    best_g = g
                    eta = candidate
                end
            end
        end
        isfinite(best_g) ||
            throw(CalculationError("no finite Gibbs energy was found"))
    end
    return eta / c.factor
end

function _thermo(T, rho, d::_Data)
    n = length(d.x)
    slots = Val(n + 1)
    tj = _seed(T, 1, slots)
    xj = [_seed(d.x[i], i + 1, slots) for i in 1:n]
    result = _core(tj, rho, xj, d)
    a = result.a.v
    aT = result.a.g[1]
    Z = result.Z.v
    (isfinite(a) && isfinite(aT) && isfinite(Z) && Z > 0.0) ||
        throw(CalculationError("state has nonfinite properties or nonpositive Z"))
    ax = [result.a.g[i + 1] for i in 1:n]
    weighted = sum(d.x[i] * ax[i] for i in 1:n)
    mu = [a + Z - 1.0 + ax[i] - weighted for i in 1:n]
    lnphi = [mu[i] - log(Z) for i in 1:n]
    all(isfinite, lnphi) ||
        throw(CalculationError("nonfinite fugacity coefficients"))

    A = R * T * a
    H = R * T * (-T * aT + Z - 1.0)
    # Public reference entropy uses the ideal gas at the same T and density.
    S = R * (-a - T * aT)
    S_PT = S + R * log(Z)
    P = rho * R * T * Z
    all(isfinite, (A, H, S, S_PT, P)) ||
        throw(CalculationError("nonfinite thermodynamic properties"))
    return (rho_mol_m3 = rho, P_Pa = P, Z = Z,
            Ares_J_mol = A, Hres_J_mol = H,
            Sres_J_mol_K = S, Sres_PT_J_mol_K = S_PT,
            lnphi = lnphi, mu_res_over_RT = mu,
            eta = result.eta.v, converged = true)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Negative EOS pressures are allowed; no fugacity logarithm is evaluated.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _positive(rho_mol_m3, "rho_mol_m3")
    d = _inputs(x, m, sigma_A, epsilon_K, kij)
    eta = _packing_factor(T, d) * rho
    eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction exceeds the physical search limit"))
    result = _core(T, rho, d.x, d)
    P = rho * R * T * result.Z
    A = R * T * result.a
    all(isfinite, (P, result.Z, A)) ||
        throw(CalculationError("fixed-density calculation produced nonfinite values"))
    return (P_Pa = P, Z = result.Z, Ares_J_mol = A,
            eta = result.eta, converged = true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return density, full Z, residual energies, and logarithmic fugacity coefficients.
`phase` selects the lowest-density stable root, highest-density stable root, or
minimum-Gibbs-energy homogeneous root: "vapor", "liquid", or "stable".

`Sres_J_mol_K` uses the same-temperature, same-density ideal-gas reference,
matching the supplied public table. `Sres_PT_J_mol_K` uses the same-pressure
ideal-gas reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    d = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(d.x))
    requested_phase = _phase(phase)
    curve = _curve(T, d)
    rho = _select_density(curve, P, requested_phase)
    result = _thermo(T, rho, d)
    abs(result.P_Pa - P) <= max(2.0e-6, 2.0e-8 * P) ||
        throw(CalculationError("final density does not reproduce requested pressure"))
    mass_density = rho * sum(d.x[i] * masses[i] for i in eachindex(d.x)) / 1000.0
    return merge(result, (rho_mass_kg_m3 = mass_density,
                          phase_requested = requested_phase))
end

function _pure_data(d::_Data, i)
    return _Data([1.0], [d.m[i]], [d.sigma[i]], [d.epsilon[i]], zeros(1, 1))
end

function _pure_difference(c::_Curve, P)
    rho_v = _select_density(c, P, "vapor")
    rho_l = _select_density(c, P, "liquid")
    rho_l > rho_v * (1.0 + 1.0e-8) ||
        throw(CalculationError("distinct saturation branches are unavailable"))
    sv = _core(c.T, rho_v, c.data.x, c.data)
    sl = _core(c.T, rho_l, c.data.x, c.data)
    (sv.Z > 0.0 && sl.Z > 0.0) ||
        throw(CalculationError("nonpositive saturation pressure"))
    gv = sv.a + sv.Z - 1.0 - log(sv.Z)
    gl = sl.a + sl.Z - 1.0 - log(sl.Z)
    return gl - gv
end

# Parameterized pure-fluid saturation; used for endpoints and initial guesses.
function _pure_saturation(T, d::_Data)
    c = _curve(T, d)
    intervals = _stable_intervals(c)
    length(intervals) >= 2 || return nothing
    vapor = first(intervals)
    liquid = last(intervals)
    lower = max(0.0, vapor[3], liquid[3])
    upper = min(vapor[4], liquid[4])
    (isfinite(upper) && upper > lower && upper > 0.0) || return nothing
    lower += max(upper * 1.0e-12, 16.0 * eps(upper))
    upper -= max(upper * 1.0e-10, 16.0 * eps(upper))
    upper > lower > 0.0 || return nothing
    ua = log(lower)
    ub = log(upper)
    try
        fa = _pure_difference(c, exp(ua))
        fb = _pure_difference(c, exp(ub))
        if signbit(fa) == signbit(fb)
            found = false
            prev_u = ua
            prev_f = fa
            for u in range(ua, ub, length = 49)
                f = _pure_difference(c, exp(u))
                if f == 0.0 || signbit(f) != signbit(prev_f)
                    ua, ub = prev_u, u
                    fa, fb = prev_f, f
                    found = true
                    break
                end
                prev_u, prev_f = u, f
            end
            found || return nothing
        end
        u = (ua + ub) / 2.0
        residual = Inf
        for _ in 1:90
            u = (ua + ub) / 2.0
            residual = _pure_difference(c, exp(u))
            abs(residual) <= 1.0e-9 && break
            if signbit(residual) == signbit(fa)
                ua, fa = u, residual
            else
                ub, fb = u, residual
            end
        end
        abs(residual) <= 1.0e-7 || return nothing
        P = exp(u)
        rv = _select_density(c, P, "vapor")
        rl = _select_density(c, P, "liquid")
        rl > rv * (1.0 + 1.0e-5) || return nothing
        return (P_Pa = P, rho_liquid_mol_m3 = rl,
                rho_vapor_mol_m3 = rv)
    catch e
        if e isa CalculationError || e isa DomainError
            return nothing
        end
        rethrow()
    end
end

# Both entries are evaluated directly, avoiding loss of a trace fraction
# through the subtraction 1-y at extreme logits.
function _binary_fractions(v)
    if v >= 0.0
        e = exp(-v)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(v)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_residual(T, d::_Data, liquid_curve::_Curve, u, v)
    (isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 700.0) ||
        return nothing
    P = exp(u)
    y = _binary_fractions(v)
    all(t -> t > 0.0, y) || return nothing
    dy = _withx(d, y)
    try
        rl = _select_density(liquid_curve, P, "liquid")
        vapor_curve = _curve(T, dy)
        rv = _select_density(vapor_curve, P, "vapor")
        rl > rv * (1.0 + 1.0e-6) || return nothing
        sl = _thermo(T, rl, d)
        sv = _thermo(T, rv, dy)
        f1 = log(d.x[1]) + sl.lnphi[1] - log(y[1]) - sv.lnphi[1]
        f2 = log(d.x[2]) + sl.lnphi[2] - log(y[2]) - sv.lnphi[2]
        all(isfinite, (f1, f2)) || return nothing
        return (f = (f1, f2), P = P, y = y, rl = rl, rv = rv)
    catch e
        if e isa CalculationError || e isa DomainError
            return nothing
        end
        rethrow()
    end
end

_norm_f(r) = max(abs(r.f[1]), abs(r.f[2]))

function _bubble_newton(T, d, liquid_curve, u0, v0)
    u, v = u0, v0
    current = _bubble_residual(T, d, liquid_curve, u, v)
    current === nothing && return nothing
    for iteration in 1:65
        norm = _norm_f(current)
        if norm <= 2.0e-8
            current.rl > current.rv * (1.0 + 1.0e-5) || return nothing
            return (P_Pa = current.P, y_vapor = current.y,
                    rho_liquid_mol_m3 = current.rl,
                    rho_vapor_mol_m3 = current.rv,
                    converged = true, iterations = iteration,
                    fugacity_log_residual = norm)
        end
        h = 2.0e-4
        columns = Vector{Tuple{Float64,Float64}}()
        for coordinate in 1:2
            up = coordinate == 1 ? u + h : u
            vp = coordinate == 2 ? v + h : v
            um = coordinate == 1 ? u - h : u
            vm = coordinate == 2 ? v - h : v
            plus = _bubble_residual(T, d, liquid_curve, up, vp)
            minus = _bubble_residual(T, d, liquid_curve, um, vm)
            if plus !== nothing && minus !== nothing
                push!(columns, ((plus.f[1] - minus.f[1]) / (2.0 * h),
                                (plus.f[2] - minus.f[2]) / (2.0 * h)))
            elseif plus !== nothing
                push!(columns, ((plus.f[1] - current.f[1]) / h,
                                (plus.f[2] - current.f[2]) / h))
            elseif minus !== nothing
                push!(columns, ((current.f[1] - minus.f[1]) / h,
                                (current.f[2] - minus.f[2]) / h))
            else
                return nothing
            end
        end
        j11, j21 = columns[1]
        j12, j22 = columns[2]
        determinant = j11 * j22 - j12 * j21
        scale_det = max(abs(j11 * j22), abs(j12 * j21), 1.0e-12)
        (isfinite(determinant) && abs(determinant) > 1.0e-12 * scale_det) ||
            return nothing
        f1, f2 = current.f
        du = (-f1 * j22 + j12 * f2) / determinant
        dv = (j21 * f1 - j11 * f2) / determinant
        all(isfinite, (du, dv)) || return nothing
        scale = max(1.0, abs(du) / 2.0, abs(dv) / 4.0)
        du /= scale
        dv /= scale
        step = 1.0
        accepted = false
        for _ in 1:15
            candidate = _bubble_residual(T, d, liquid_curve,
                                         u + step * du, v + step * dv)
            if candidate !== nothing &&
               _norm_f(candidate) < norm * (1.0 - 1.0e-4 * step)
                u += step * du
                v += step * dv
                current = candidate
                accepted = true
                break
            end
            step /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(d, message)
    return (P_Pa = NaN, y_vapor = copy(d.x),
            rho_liquid_mol_m3 = NaN, rho_vapor_mol_m3 = NaN,
            converged = false, message = message)
end

# These corresponding-state estimates are starting guesses only. Every
# accepted result is solved and verified with the parameterized PC-SAFT EOS.
function _volatility_guess(T, d::_Data, i)
    tc = d.epsilon[i] * (0.77 + 0.5 * d.m[i])
    tc = max(tc, 0.1 * T)
    pc = 0.1 * R * tc /
         (NUMBER_DENSITY_FACTOR * d.m[i] * d.sigma[i]^3)
    return pc * exp(clamp(5.37 * (1.0 - tc / T), -80.0, 40.0))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal bubble point by equality of component fugacities.
Endpoints use pure-fluid saturation. An unavailable equilibrium or unsuccessful
search returns `converged=false`; it never accepts coincident phase densities.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    d = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(d.x)
    _masses(molar_mass_g_mol, n)

    if n == 1 || any(t -> t == 0.0, d.x)
        i = n == 1 ? 1 : argmax(d.x)
        sat = _pure_saturation(T, _pure_data(d, i))
        sat === nothing &&
            return _bubble_failure(d, "distinct pure-fluid saturation phases were not found")
        return merge(sat, (y_vapor = copy(d.x), converged = true))
    end

    liquid_curve = _curve(T, d)
    ps = Float64[]
    for i in 1:2
        sat = _pure_saturation(T, _pure_data(d, i))
        push!(ps, sat === nothing ? _volatility_guess(T, d, i) : sat.P_Pa)
    end
    P0 = sum(d.x[i] * ps[i] for i in 1:2)
    (isfinite(P0) && P0 > 0.0) ||
        return _bubble_failure(d, "could not construct finite bubble-point guesses")
    v0 = log(d.x[1]) + log(ps[1]) - log(d.x[2]) - log(ps[2])

    # Primary guesses follow component volatility; additional guesses reduce
    # dependence on an approximate supercritical-component volatility.
    seeds = Tuple{Float64,Float64}[]
    for multiplier in (1.0, 0.3, 3.0, 0.1, 0.03)
        push!(seeds, (log(P0 * multiplier), v0))
    end
    for y1 in (0.95, 0.05, 0.5)
        v = log(y1 / (1.0 - y1))
        for multiplier in (1.0, 0.3, 3.0)
            push!(seeds, (log(P0 * multiplier), v))
        end
    end
    for (u, v) in seeds
        solution = _bubble_newton(T, d, liquid_curve, u, v)
        if solution !== nothing
            # Independent final residual evaluation at the returned state.
            check = _bubble_residual(T, d, liquid_curve,
                                    log(solution.P_Pa),
                                    log(solution.y_vapor[1] / solution.y_vapor[2]))
            if check !== nothing && _norm_f(check) <= 1.0e-7
                return solution
            end
        end
    end
    return _bubble_failure(d,
        "no distinct liquid-vapor bubble point converged; it may be unavailable at this temperature and composition")
end

end