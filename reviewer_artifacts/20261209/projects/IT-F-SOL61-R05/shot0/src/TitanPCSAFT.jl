module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)

# Gross and Sadowski (2001), Table 1; each tuple has orders 0 through 6.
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

# First-order forward differentiation. Derivatives are with respect to
# independent variables, without imposing a composition constraint internally.
struct _Jet{N} <: Real
    v::Float64
    g::NTuple{N,Float64}
end

_value(a::Real) = Float64(a)
_value(a::_Jet) = a.v
_seed(v, slot, n) =
    _Jet{n}(Float64(v), ntuple(i -> i == slot ? 1.0 : 0.0, n))

Base.zero(::Type{_Jet{N}}) where {N} =
    _Jet{N}(0.0, ntuple(_ -> 0.0, N))
Base.one(::Type{_Jet{N}}) where {N} =
    _Jet{N}(1.0, ntuple(_ -> 0.0, N))
Base.zero(a::_Jet{N}) where {N} = zero(_Jet{N})
Base.one(a::_Jet{N}) where {N} = one(_Jet{N})

Base.:+(a::_Jet{N}, b::_Jet{N}) where {N} =
    _Jet{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N))
Base.:+(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v + Float64(b), a.g)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet{N}) where {N} =
    _Jet{N}(-a.v, ntuple(i -> -a.g[i], N))
Base.:-(a::_Jet{N}, b::_Jet{N}) where {N} = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = (-b) + a
Base.:*(a::_Jet{N}, b::_Jet{N}) where {N} =
    _Jet{N}(a.v * b.v, ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N))
Base.:*(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v * Float64(b), ntuple(i -> a.g[i] * Float64(b), N))
Base.:*(a::Real, b::_Jet) = b * a
Base.inv(a::_Jet{N}) where {N} =
    _Jet{N}(inv(a.v), ntuple(i -> -a.g[i] / a.v^2, N))
Base.:/(a::_Jet{N}, b::_Jet{N}) where {N} = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet{N}, p::Integer) where {N}
    p == 0 && return one(a)
    v = a.v^p
    factor = p * a.v^(p - 1)
    return _Jet{N}(v, ntuple(i -> factor * a.g[i], N))
end

function Base.exp(a::_Jet{N}) where {N}
    v = exp(a.v)
    return _Jet{N}(v, ntuple(i -> v * a.g[i], N))
end

Base.log(a::_Jet{N}) where {N} =
    _Jet{N}(log(a.v), ntuple(i -> a.g[i] / a.v, N))
Base.log1p(a::_Jet{N}) where {N} =
    _Jet{N}(log1p(a.v), ntuple(i -> a.g[i] / (1 + a.v), N))

struct _Parameters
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
        throw(ArgumentError("$name must contain finite values"))
    return result
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    result = Float64(v)
    (isfinite(result) && result > 0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return result
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(t -> t >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    (total > 0 && abs(total - 1) <= 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total
    for (v, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(t -> t > 0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    return xx, _Parameters(mm, ss, ee, kk)
end

function _masses(v, n)
    mass = _vector(v, "molar_mass_g_mol")
    length(mass) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(t -> t > 0, mass) ||
        throw(ArgumentError("molar masses must be positive"))
    return mass
end

function _poly(coeff, eta)
    result = coeff[7]
    for i in 6:-1:1
        result = result * eta + coeff[i]
    end
    return result
end

# d(eta I)/d eta, evaluated without negative powers at eta = 0.
function _weighted_poly(coeff, eta)
    result = 7 * coeff[7]
    for i in 6:-1:1
        result = result * eta + i * coeff[i]
    end
    return result
end

function _context(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    M0 = sum(x[i] * p.m[i] for i in 1:n)
    M1 = sum(x[i] * p.m[i] * d[i] for i in 1:n)
    M2 = sum(x[i] * p.m[i] * d[i]^2 for i in 1:n)
    M3 = sum(x[i] * p.m[i] * d[i]^3 for i in 1:n)
    q1 = (M0 - 1) / M0
    q2 = q1 * (M0 - 2) / M0
    a = ntuple(i -> A0[i] + q1 * A1[i] + q2 * A2[i], 7)
    b = ntuple(i -> B0[i] + q1 * B1[i] + q2 * B2[i], 7)
    S1 = zero(T + x[1])
    S2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2
        eij_T = sqrt(p.epsilon[i] * p.epsilon[j]) *
                (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        S1 = S1 + weight * eij_T
        S2 = S2 + weight * eij_T^2
    end
    return (T=T, x=x, m=p.m, d=d, M0=M0, M1=M1, M2=M2,
            M3=M3, a=a, b=b, S1=S1, S2=S2)
end

# Returns a = Ares/(RT), total Z, and packing fraction.
# rho_number is molecules per cubic angstrom.
function _terms(c, rho_number)
    eta = (pi / 6) * rho_number * c.M3
    u = 1 - eta
    zeta2 = (pi / 6) * rho_number * c.M2
    r12 = c.M1 * c.M2 / (c.M0 * c.M3)
    r23 = c.M2^3 / (c.M0 * c.M3^2)

    # Algebraically equivalent to A.6, with no divisions by density.
    ahs = 3 * eta * r12 / u + eta * r23 / u^2 +
          (r23 - 1) * log1p(-eta)
    Zhs = eta / u + 3 * eta * r12 / u^2 +
          eta^2 * (3 - eta) * r23 / u^3
    ahc = c.M0 * ahs
    Zhc = c.M0 * Zhs
    for i in eachindex(c.x)
        q = c.d[i] / 2
        gdelta = eta / u + q * 3 * zeta2 / u^2 +
                 q^2 * 2 * zeta2^2 / u^3
        g = 1 + gdelta
        rho_dg = eta / u^2 +
                 q * (3 * zeta2 / u^2 + 6 * zeta2 * eta / u^3) +
                 q^2 * (4 * zeta2^2 / u^3 +
                        6 * zeta2^2 * eta / u^4)
        chain_weight = c.x[i] * (c.m[i] - 1)
        ahc = ahc - chain_weight * log1p(gdelta)
        Zhc = Zhc - chain_weight * rho_dg / g
    end

    F = (8 * eta - 2 * eta^2) / u^4
    G = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (u^2 * (2 - eta)^2)
    C1 = inv(1 + c.M0 * F + (1 - c.M0) * G)
    C2 = -C1^2 *
         (c.M0 * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - c.M0) *
          (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))
    I1 = _poly(c.a, eta)
    I2 = _poly(c.b, eta)
    D1 = _weighted_poly(c.a, eta)
    D2 = _weighted_poly(c.b, eta)
    adisp = -2 * pi * rho_number * I1 * c.S1 -
            pi * rho_number * c.M0 * C1 * I2 * c.S2
    Zdisp = -2 * pi * rho_number * D1 * c.S1 -
            pi * rho_number * c.M0 *
            (C1 * D2 + C2 * eta * I2) * c.S2
    return ahc + adisp, 1 + Zhc + Zdisp, eta
end

function _isotherm(T, x, p)
    c = _context(T, x, p)
    all(isfinite, (c.M0, c.M1, c.M2, c.M3, c.S1, c.S2)) ||
        throw(ArgumentError("parameter magnitudes overflow the EOS"))
    c.M3 > 0 ||
        throw(ArgumentError("the segment-volume moment must be positive"))
    return c
end

_density(c, eta) = eta / ((pi / 6) * c.M3 * NUMBER_DENSITY_FACTOR)
_pressure_scale(c) = R * c.T / ((pi / 6) * c.M3 * NUMBER_DENSITY_FACTOR)

function _curve(c, eta)
    e = _seed(eta, 1, 1)
    rho_number = e / ((pi / 6) * c.M3)
    _, Z, _ = _terms(c, rho_number)
    P = _pressure_scale(c) * e * Z
    return P.v, P.g[1]
end

function _bisect(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0 && return a
    fb == 0 && return b
    (isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)) ||
        return NaN
    for _ in 1:110
        mid = a + (b - a) / 2
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        b - a <= 16 * eps(max(abs(a), abs(b))) &&
            return a + (b - a) / 2
    end
    return a + (b - a) / 2
end

function _minimum(f, a, b)
    ratio = (sqrt(5.0) - 1) / 2
    u = b - ratio * (b - a)
    v = a + ratio * (b - a)
    fu, fv = f(u), f(v)
    for _ in 1:64
        if fu < fv
            b, v, fv = v, u, fu
            u = b - ratio * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + ratio * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

# Locate spinodals first. The resulting intervals bracket pressure roots
# without Newton steps crossing a spinodal or leaving the packing domain.
function _partition(c)
    logarithmic = [10.0^e for e in range(-14.0, -1.0; length=97)]
    linear = collect(range(0.0, ETA_MAX; length=513))
    points = sort!(unique!(vcat(logarithmic, linear)))
    derivative(e) = _curve(c, e)[2]
    values = [derivative(e) for e in points]
    extrema = Float64[]
    for i in 1:(length(points) - 1)
        fa, fb = values[i], values[i + 1]
        if isfinite(fa) && isfinite(fb)
            if fa == 0
                push!(extrema, points[i])
            elseif signbit(fa) != signbit(fb)
                root = _bisect(derivative, points[i], points[i + 1])
                isfinite(root) && push!(extrema, root)
            end
        end
    end
    # Refine positive local minima to detect narrow near-critical wells
    # whose two spinodals might lie between adjacent grid points.
    for i in 2:(length(points) - 1)
        left, center, right = values[i - 1], values[i], values[i + 1]
        if all(isfinite, (left, center, right)) &&
           center >= 0 && left >= 0 && right >= 0 &&
           center < left && center < right
            e, de = _minimum(derivative, points[i - 1], points[i + 1])
            if isfinite(de) && de < 0
                r1 = _bisect(derivative, points[i - 1], e)
                r2 = _bisect(derivative, e, points[i + 1])
                isfinite(r1) && push!(extrema, r1)
                isfinite(r2) && push!(extrema, r2)
            end
        end
    end
    sort!(extrema)
    bounds = Float64[0.0]
    for e in extrema
        if 0 < e < ETA_MAX &&
           e - bounds[end] > 64 * eps(max(abs(e), abs(bounds[end])))
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)
    return bounds
end

function _pressure_root(c, P, a, b)
    fa = _curve(c, a)[1] - P
    fb = _curve(c, b)[1] - P
    (isfinite(fa) && isfinite(fb)) || return NaN
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) || return NaN
    ideal = P / _pressure_scale(c)
    e = a < ideal < b ? ideal : a + (b - a) / 2
    for _ in 1:110
        Pe, dp = _curve(c, e)
        f = Pe - P
        isfinite(f) || return NaN
        tolerance = max(5.0e-12 * P,
                        32 * eps(Float64) * abs(_pressure_scale(c) * e))
        abs(f) <= tolerance && return e
        if signbit(f) == signbit(fa)
            a, fa = e, f
        else
            b, fb = e, f
        end
        next = isfinite(dp) && dp != 0 ? e - f / dp : NaN
        if !(isfinite(next) && a < next < b)
            next = a + (b - a) / 2
        end
        if next == e
            return abs(f) <= 4 * tolerance ? e : NaN
        end
        e = next
    end
    return NaN
end

function _roots(c, P, bounds=_partition(c))
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        e = _pressure_root(c, P, bounds[i], bounds[i + 1])
        if isfinite(e) && 0 < e < ETA_MAX
            Pe, dp = _curve(c, e)
            if isfinite(Pe) && isfinite(dp) && dp > 0
                if isempty(roots) ||
                   abs(e - roots[end]) >
                   64 * eps(max(abs(e), abs(roots[end])))
                    push!(roots, e)
                end
            end
        end
    end
    sort!(roots)
    return roots
end

function _gibbs(c, eta)
    a, Z, _ = _terms(c, eta / ((pi / 6) * c.M3))
    return isfinite(a) && isfinite(Z) && Z > 0 ?
           a + Z - 1 - log(Z) : Inf
end

function _thermo(T, rho_mol, x, p)
    n = length(x)
    dimensions = n + 2
    Tj = _seed(T, 1, dimensions)
    rj = _seed(rho_mol, 2, dimensions)
    xj = [_seed(x[i], i + 2, dimensions) for i in 1:n]
    c = _context(Tj, xj, p)
    a, Z, eta = _terms(c, rj * NUMBER_DENSITY_FACTOR)
    if !(isfinite(a.v) && isfinite(Z.v) && Z.v > 0 &&
         all(isfinite, a.g) && all(isfinite, Z.g))
        return nothing
    end
    average_dx = sum(x[i] * a.g[i + 2] for i in 1:n)
    mu = [a.v + Z.v - 1 + a.g[i + 2] - average_dx for i in 1:n]
    lnphi = mu .- log(Z.v)
    return (a=a.v, Z=Z.v, eta=eta.v, da_dT=a.g[1],
            dZ_dT=Z.g[1], dZ_drho=Z.g[2], mu=mu, lnphi=lnphi)
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, Z=NaN, Ares_J_mol=NaN,
            Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at a prescribed molar density.
Zero density is supported as the exact ideal-gas limit. Negative pressure
can be returned in the mathematically defined unstable/metastable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _isotherm(T, xx, p)
    packing = (pi / 6) * rho * NUMBER_DENSITY_FACTOR * c.M3
    packing < ETA_MAX ||
        throw(DomainError(rho, "density exceeds the segment packing domain"))
    a, Z, eta = _terms(c, rho * NUMBER_DENSITY_FACTOR)
    P = rho * R * T * Z
    success = all(isfinite, (P, Z, a))
    return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a,
            eta=eta, converged=success)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density mechanically stable root for "vapor", the
highest-density root for "liquid", or the minimum homogeneous Gibbs-energy
root for "stable". A single root is returned for all three phase choices.

Sres_J_mol_K uses the fixed-volume ideal reference in the supplied public
table. Sres_PT_J_mol_K additionally supplies the same-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _masses(molar_mass_g_mol, length(xx))
    c = _isotherm(T, xx, p)
    roots = _roots(c, P)
    isempty(roots) &&
        return _failed_state(length(xx), "No mechanically stable density root found")
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        argmin([_gibbs(c, e) for e in roots])
    end
    eta = roots[index]
    rho = _density(c, eta)
    t = _thermo(T, rho, xx, p)
    t === nothing &&
        return _failed_state(length(xx), "Nonfinite thermodynamic derivatives")
    A = R * T * t.a
    H = R * T * (-T * t.da_dT + t.Z - 1)
    S = -R * (t.a + T * t.da_dT)
    S_PT = S + R * log(t.Z)
    G = R * T * (t.a + t.Z - 1 - log(t.Z))
    Prho = R * T * (t.Z + rho * t.dZ_drho)
    PT = rho * R * (t.Z + T * t.dZ_dT)
    alpha = PT / (rho * Prho)
    all(isfinite, (A, H, S, S_PT, G, Prho, PT, alpha)) ||
        return _failed_state(length(xx), "Nonfinite state properties")
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* mass) / 1000,
            Z=t.Z, Z_minus_one=t.Z - 1, eta=eta,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_VT_J_mol_K=S, Sres_PT_J_mol_K=S_PT,
            Gres_J_mol=G, lnphi=t.lnphi, mu_res_over_RT=t.mu,
            dP_drho_Pa_m3_mol=Prho, dP_dT_Pa_K=PT,
            alpha_V_K_inv=alpha,
            pressure_residual_Pa=rho * R * T * t.Z - P,
            density_root_count=length(roots),
            converged=true)
end

# Pure saturation is used for endpoint bubble points and numerical initial
# guesses. It is computed from the EOS, never from a component-name table.
function _saturation(c)
    bounds = _partition(c)
    length(bounds) >= 4 || return nothing
    extrema_pressures = [_curve(c, e)[1] for e in bounds[2:(end - 1)]]
    all(isfinite, extrema_pressures) || return nothing
    upper = maximum(extrema_pressures)
    upper > 0 || return nothing
    lower = max(0.0, minimum(extrema_pressures))
    upper > lower || return nothing
    lo = lower > 0 ?
         lower + max((upper - lower) * 1.0e-8, 8 * eps(lower)) :
         upper * 1.0e-12
    hi = upper - max((upper - lower) * 1.0e-8, 8 * eps(upper))
    hi > lo > 0 || return nothing

    function gap(u)
        P = exp(u)
        roots = _roots(c, P, bounds)
        length(roots) >= 2 || return nothing
        rL = _density(c, roots[end])
        rV = _density(c, roots[1])
        rL > rV * (1 + 1.0e-7) || return nothing
        difference = _gibbs(c, roots[end]) - _gibbs(c, roots[1])
        return isfinite(difference) ? difference : nothing
    end

    previous_u = NaN
    previous_f = NaN
    for u in range(log(lo), log(hi); length=129)
        f = gap(u)
        f === nothing && continue
        abs(f) < 1.0e-11 && return exp(u)
        if isfinite(previous_f) && signbit(f) != signbit(previous_f)
            a, b = previous_u, u
            fa = previous_f
            for _ in 1:80
                mid = a + (b - a) / 2
                fm = gap(mid)
                fm === nothing && return nothing
                if abs(fm) < 1.0e-11 || b - a < 1.0e-11
                    return exp(mid)
                end
                if signbit(fm) == signbit(fa)
                    a, fa = mid, fm
                else
                    b = mid
                end
            end
            return nothing
        end
        previous_u, previous_f = u, f
    end
    return nothing
end

_softplus(v) = v > 0 ? v + log1p(exp(-v)) : log1p(exp(v))

function _bubble_evaluation(T, x, p, liquid_context, liquid_bounds,
                            cache, u, v)
    (isfinite(u) && isfinite(v) && abs(u) <= 650 && abs(v) <= 600) ||
        return nothing
    P = exp(u)
    if !haskey(cache, v)
        logy = (-_softplus(-v), -_softplus(v))
        y = [exp(logy[1]), exp(logy[2])]
        c = _isotherm(T, y, p)
        cache[v] = (c, _partition(c), y, logy)
    end
    vapor_context, vapor_bounds, y, logy = cache[v]
    rootsL = _roots(liquid_context, P, liquid_bounds)
    rootsV = _roots(vapor_context, P, vapor_bounds)
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    rhoL = _density(liquid_context, rootsL[end])
    rhoV = _density(vapor_context, rootsV[1])
    # This guard excludes the always-present identical-phase solution.
    rhoL > rhoV * (1 + 1.0e-7) || return nothing
    tL = _thermo(T, rhoL, x, p)
    tV = _thermo(T, rhoV, y, p)
    (tL === nothing || tV === nothing) && return nothing
    F = (log(x[1]) + tL.lnphi[1] - logy[1] - tV.lnphi[1],
         log(x[2]) + tL.lnphi[2] - logy[2] - tV.lnphi[2])
    all(isfinite, F) || return nothing
    return (F=F, P=P, y=y, rhoL=rhoL, rhoV=rhoV)
end

_residual_norm(result) = max(abs(result.F[1]), abs(result.F[2]))

function _bubble_column(evaluate, u, v, column, current)
    h = 2.0e-4
    plus = column == 1 ? evaluate(u + h, v) : evaluate(u, v + h)
    minus = column == 1 ? evaluate(u - h, v) : evaluate(u, v - h)
    if plus !== nothing && minus !== nothing
        return ((plus.F[1] - minus.F[1]) / (2 * h),
                (plus.F[2] - minus.F[2]) / (2 * h))
    elseif plus !== nothing
        return ((plus.F[1] - current.F[1]) / h,
                (plus.F[2] - current.F[2]) / h)
    elseif minus !== nothing
        return ((current.F[1] - minus.F[1]) / h,
                (current.F[2] - minus.F[2]) / h)
    end
    return nothing
end

function _bubble_newton(evaluate, u, v)
    current = evaluate(u, v)
    current === nothing && return nothing
    for iteration in 1:70
        norm = _residual_norm(current)
        norm <= 2.0e-9 &&
            return (result=current, iterations=iteration)
        col1 = _bubble_column(evaluate, u, v, 1, current)
        col2 = _bubble_column(evaluate, u, v, 2, current)
        (col1 === nothing || col2 === nothing) && return nothing
        j11, j21 = col1
        j12, j22 = col2
        determinant = j11 * j22 - j12 * j21
        scale = max(1.0, abs(j11 * j22), abs(j12 * j21))
        (isfinite(determinant) && abs(determinant) > 1.0e-14 * scale) ||
            return nothing
        f1, f2 = current.F
        du = (-f1 * j22 + j12 * f2) / determinant
        dv = (j21 * f1 - j11 * f2) / determinant
        all(isfinite, (du, dv)) || return nothing
        fraction = min(1.0, 1.5 / max(abs(du), 1.0e-300),
                       3.0 / max(abs(dv), 1.0e-300))
        du *= fraction
        dv *= fraction
        accepted = false
        damping = 1.0
        for _ in 1:16
            candidate = evaluate(u + damping * du, v + damping * dv)
            if candidate !== nothing &&
               (_residual_norm(candidate) < norm * (1 - 1.0e-4 * damping) ||
                _residual_norm(candidate) <= 2.0e-9)
                u += damping * du
                v += damping * dv
                current = candidate
                accepted = true
                break
            end
            damping /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve an isothermal binary bubble point using equality of component
fugacities. Pressure and vapor composition are solved in logarithmic
coordinates. Endpoint compositions are handled as pure saturation.
Failure, including absence of a resolved vapor-liquid solution, is explicit.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    liquid_context = _isotherm(T, x, p)
    liquid_bounds = _partition(liquid_context)

    if any(==(0.0), x)
        P = _saturation(liquid_context)
        P === nothing &&
            return _failed_bubble("No resolved pure-component saturation point")
        roots = _roots(liquid_context, P, liquid_bounds)
        length(roots) >= 2 ||
            return _failed_bubble("Saturation densities could not be resolved")
        return (P_Pa=P, y_vapor=copy(x),
                rho_liquid_mol_m3=_density(liquid_context, roots[end]),
                rho_vapor_mol_m3=_density(liquid_context, roots[1]),
                converged=true, fugacity_log_residual=0.0)
    end

    guesses = Float64[]
    for i in 1:2
        pure = _Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]],
                           zeros(1, 1))
        pure_context = _isotherm(T, [1.0], pure)
        saturation = _saturation(pure_context)
        guess = saturation === nothing ?
                0.03 * R * T /
                (NUMBER_DENSITY_FACTOR * p.m[i] * p.sigma[i]^3) :
                saturation
        push!(guesses, guess)
    end
    P0 = sum(x .* guesses)
    (isfinite(P0) && P0 > 0) ||
        return _failed_bubble("Could not construct a finite pressure estimate")
    v0 = log(x[1]) + log(guesses[1]) -
         log(x[2]) - log(guesses[2])
    vx = log(x[1]) - log(x[2])
    cache = Dict{Float64,Any}()
    evaluate(u, v) =
        _bubble_evaluation(T, x, p, liquid_context, liquid_bounds, cache, u, v)

    for factor in (1.0, 0.3, 3.0, 0.1, 10.0, 0.03, 30.0)
        for v in (v0, vx + 3.0, vx - 3.0, 5.0, -5.0)
            solution = _bubble_newton(evaluate, log(P0) + log(factor), v)
            if solution !== nothing
                result = solution.result
                y = copy(result.y)
                y ./= sum(y)
                return (P_Pa=result.P, y_vapor=y,
                        rho_liquid_mol_m3=result.rhoL,
                        rho_vapor_mol_m3=result.rhoV,
                        converged=true,
                        fugacity_log_residual=_residual_norm(result),
                        iterations=solution.iterations)
            end
        end
    end
    return _failed_bubble(
        "No distinct vapor-liquid bubble point converged; the state may be outside the VLE region")
end

end