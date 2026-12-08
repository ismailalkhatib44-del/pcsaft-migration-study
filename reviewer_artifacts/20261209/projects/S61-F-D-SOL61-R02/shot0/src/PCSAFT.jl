module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)
const SEARCH_ETA_MAX = ETA_MAX * (1.0 - 1.0e-9)

# Gross and Sadowski (2001), Table 1. Indices 1:7 represent powers 0:6.
const A0 = (
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084
)
const A1 = (
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930
)
const A2 = (
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368
)
const B0 = (
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612
)
const B1 = (
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346
)
const B2 = (
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585
)

# One-direction forward differentiation, entirely implemented in Julia.
# Each thermodynamic partial derivative is evaluated in its own direction.
struct _Dual <: Number
    v::Float64
    d::Float64
end

_value(a::_Dual) = a.v
_value(a::Real) = Float64(a)

Base.zero(::Type{_Dual}) = _Dual(0.0, 0.0)
Base.zero(a::_Dual) = zero(_Dual)
Base.one(::Type{_Dual}) = _Dual(1.0, 0.0)
Base.one(a::_Dual) = one(_Dual)

Base.:+(a::_Dual, b::_Dual) = _Dual(a.v + b.v, a.d + b.d)
Base.:+(a::_Dual, b::Real) = _Dual(a.v + b, a.d)
Base.:+(a::Real, b::_Dual) = b + a
Base.:-(a::_Dual) = _Dual(-a.v, -a.d)
Base.:-(a::_Dual, b::_Dual) = _Dual(a.v - b.v, a.d - b.d)
Base.:-(a::_Dual, b::Real) = _Dual(a.v - b, a.d)
Base.:-(a::Real, b::_Dual) = _Dual(a - b.v, -b.d)
Base.:*(a::_Dual, b::_Dual) = _Dual(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_Dual, b::Real) = _Dual(a.v * b, a.d * b)
Base.:*(a::Real, b::_Dual) = b * a

function Base.:/(a::_Dual, b::_Dual)
    v = a.v / b.v
    return _Dual(v, (a.d - v * b.d) / b.v)
end
Base.:/(a::_Dual, b::Real) = _Dual(a.v / b, a.d / b)
function Base.:/(a::Real, b::_Dual)
    v = a / b.v
    return _Dual(v, -v * b.d / b.v)
end
function Base.:^(a::_Dual, n::Integer)
    n == 0 && return one(_Dual)
    return _Dual(a.v^n, n * a.v^(n - 1) * a.d)
end
Base.literal_pow(::typeof(^), a::_Dual, ::Val{n}) where {n} = a^n
function Base.exp(a::_Dual)
    v = exp(a.v)
    return _Dual(v, v * a.d)
end
Base.log(a::_Dual) = _Dual(log(a.v), a.d / a.v)
Base.log1p(a::_Dual) = _Dual(log1p(a.v), a.d / (1.0 + a.v))
Base.isfinite(a::_Dual) = isfinite(a.v) && isfinite(a.d)

struct _Parameters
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

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(a -> a isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(value)
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _positive_vector(value, name)
    result = _vector(value, name)
    all(a -> a > 0.0, result) ||
        throw(ArgumentError("$name must contain positive numbers"))
    return result
end

function _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("only one- and two-component systems are supported"))
    all(a -> a >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("x must sum to one"))
    xx ./= sx

    mm = _positive_vector(m, "m")
    ss = _positive_vector(sigma_A, "sigma_A")
    ee = _positive_vector(epsilon_K, "epsilon_K")
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all component vectors must have the same length"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(a -> a isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    kk = 0.5 .* (kk .+ transpose(kk))
    for i in 1:n
        kk[i, i] = 0.0
    end
    return T, xx, _Parameters(mm, ss, ee, kk)
end

function _masses(values, n)
    mass = _positive_vector(values, "molar_mass_g_mol")
    length(mass) == n ||
        throw(ArgumentError("molar_mass_g_mol must match the component count"))
    return mass
end

# Stable evaluation of eta/(1-eta)^2 + log(1-eta).
# Its first nonzero term is (3/2)*eta^2.
function _hs_cancellation(eta)
    if abs(_value(eta)) < 1.0e-4
        result = 10.0 - 1.0 / 10.0
        for n in 9:-1:2
            result = result * eta + (n - 1.0 / n)
        end
        return eta^2 * result
    end
    return eta / (1.0 - eta)^2 + log1p(-eta)
end

# Simultaneous Horner evaluation of I and dI/deta.
function _polynomial(eta, mbar, c0, c1, c2)
    t1 = (mbar - 1.0) / mbar
    t2 = t1 * (mbar - 2.0) / mbar
    value = c0[7] + t1 * c1[7] + t2 * c2[7]
    derivative = 0.0
    for k in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + c0[k] + t1 * c1[k] + t2 * c2[k]
    end
    return value, derivative
end

# This kernel intentionally does not normalize x. Composition derivatives
# therefore hold every other component fraction independent, as in A.33.
function _core(T, rho, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)) for i in 1:n]

    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        q0 = q0 + w
        q1 = q1 + w * d[i]
        q2 = q2 + w * d[i]^2
        q3 = q3 + w * d[i]^3
    end

    number_density = rho * NUMBER_DENSITY_FACTOR
    c = (pi / 6.0) * number_density
    eta = c * q3
    ev = _value(eta)
    isfinite(ev) && ev >= 0.0 && ev < ETA_MAX ||
        throw(DomainError(ev, "packing fraction must lie below closest packing"))

    h = 1.0 - eta
    mbar = q0
    zeta2 = c * q2

    # Density-independent moment ratios avoid divisions by eta or rho.
    r12 = (q1 / q0) * (q2 / q3)
    r23 = (q2 / q0) * (q2 / q3)^2
    ahs = 3.0 * r12 * eta / h +
          r23 * _hs_cancellation(eta) - log1p(-eta)
    zhs = eta / h +
          3.0 * r12 * eta / h^2 +
          r23 * eta^2 * (3.0 - eta) / h^3

    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in 1:n
        w = 0.5 * d[i]
        g = 1.0 / h +
            w * 3.0 * zeta2 / h^2 +
            w^2 * 2.0 * zeta2^2 / h^3
        rho_g_rho = eta / h^2 +
            w * (3.0 * zeta2 / h^2 + 6.0 * zeta2 * eta / h^3) +
            w^2 * (4.0 * zeta2^2 / h^3 +
                   6.0 * zeta2^2 * eta / h^4)
        chain_weight = x[i] * (p.m[i] - 1.0)
        ahc = ahc - chain_weight * log(g)
        zhc = zhc - chain_weight * rho_g_rho / g
    end

    I1, I1_eta = _polynomial(eta, mbar, A0, A1, A2)
    I2, I2_eta = _polynomial(eta, mbar, B0, B1, B2)

    fA = (8.0 * eta - 2.0 * eta^2) / h^4
    fB = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) / (h * (2.0 - eta))^2
    denominator = 1.0 + mbar * fA + (1.0 - mbar) * fB
    C1 = 1.0 / denominator
    fA_eta = (-4.0 * eta^2 + 20.0 * eta + 8.0) / h^5
    fB_eta = (2.0 * eta^3 + 12.0 * eta^2 -
              48.0 * eta + 40.0) / (h * (2.0 - eta))^3
    C2 = -C1^2 * (mbar * fA_eta + (1.0 - mbar) * fB_eta)

    S1 = 0.0
    S2 = 0.0
    for i in 1:n
        for j in 1:n
            sij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
            eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
                  (1.0 - p.kij[i, j])
            eT = eij / T
            w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
            S1 = S1 + w * eT
            S2 = S2 + w * eT^2
        end
    end

    adisp = -pi * number_density *
            (2.0 * I1 * S1 + mbar * C1 * I2 * S2)
    zdisp = -pi * number_density *
            (2.0 * (I1 + eta * I1_eta) * S1 +
             mbar * (C1 * (I2 + eta * I2_eta) +
                     C2 * eta * I2) * S2)

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _density_scale(T, x, p)
    q3 = 0.0
    for i in eachindex(x)
        di = p.sigma[i] *
             (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
        q3 += x[i] * p.m[i] * di^3
    end
    scale = 6.0 / (pi * NUMBER_DENSITY_FACTOR * q3)
    isfinite(scale) && scale > 0.0 ||
        throw(DomainError(scale, "density scale is not representable"))
    return scale
end

function _chemical(T, rho, x, p)
    base = _core(T, rho, x, p)
    n = length(x)
    ax = Vector{Float64}(undef, n)
    for k in 1:n
        xd = [_Dual(x[i], i == k ? 1.0 : 0.0) for i in 1:n]
        ax[k] = _core(T, rho, xd, p).a.d
    end
    correction = dot(x, ax)
    mu = [base.a + base.Z - 1.0 + ax[k] - correction for k in 1:n]
    return (mu=mu, a=base.a, Z=base.Z, eta=base.eta)
end

function _safe_number(f)
    try
        v = f()
        return isfinite(v) ? Float64(v) : NaN
    catch err
        err isa InterruptException && rethrow()
        return NaN
    end
end

function _pressure_eta(eta, T, x, p, scale)
    rho = eta * scale
    return R * T * rho * _core(T, rho, x, p).Z
end

function _curve(eta, T, x, p, scale)
    try
        rho = eta * scale
        z = _core(T, _Dual(rho, 1.0), x, p).Z
        pressure = R * T * rho * z.v
        slope = R * T * scale * (z.v + rho * z.d)
        if isfinite(pressure) && isfinite(slope)
            return pressure, slope
        end
    catch err
        err isa InterruptException && rethrow()
    end
    return NaN, NaN
end

function _bisect(f, lo, hi; ftol=0.0)
    fa = _safe_number(() -> f(lo))
    fb = _safe_number(() -> f(hi))
    isfinite(fa) && isfinite(fb) || return NaN
    abs(fa) <= ftol && return lo
    abs(fb) <= ftol && return hi
    signbit(fa) != signbit(fb) || return NaN

    best = abs(fa) < abs(fb) ? lo : hi
    best_error = min(abs(fa), abs(fb))
    for iteration in 1:140
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        fm = _safe_number(() -> f(mid))
        isfinite(fm) || break
        if abs(fm) < best_error
            best = mid
            best_error = abs(fm)
        end
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fa)
            lo = mid
            fa = fm
        else
            hi = mid
            fb = fm
        end
    end
    return best
end

# Samples the pressure derivative as well as pressure. Inserting extrema
# into the root-search nodes resolves roots on either side of a spinodal.
function _profile(T, x, p; eta_hint=nothing)
    scale = _density_scale(T, x, p)
    min_eta = 1.0e-16
    if eta_hint !== nothing && isfinite(eta_hint) && eta_hint > 0.0
        min_eta = max(floatmin(Float64) * 100.0,
                      min(min_eta, eta_hint * 1.0e-4))
    end
    grid = Float64[0.0]
    append!(grid, exp.(range(log(min_eta), log(0.10); length=161)))
    append!(grid, range(1.0e-5, SEARCH_ETA_MAX; length=361))
    if eta_hint !== nothing && isfinite(eta_hint) && eta_hint > 0.0
        for factor in (0.001, 0.01, 0.1, 0.5, 1.0, 2.0, 10.0, 100.0)
            e = eta_hint * factor
            if isfinite(e) && 0.0 < e < SEARCH_ETA_MAX
                push!(grid, e)
            end
        end
    end
    sort!(grid)
    unique!(grid)
    slopes = [_curve(e, T, x, p, scale)[2] for e in grid]
    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        sa = slopes[i]
        sb = slopes[i + 1]
        if isfinite(sa) && sa == 0.0 && grid[i] > 0.0
            push!(extrema, grid[i])
        elseif isfinite(sa) && isfinite(sb) &&
               sa != 0.0 && sb != 0.0 && signbit(sa) != signbit(sb)
            e = _bisect(v -> _curve(v, T, x, p, scale)[2],
                        grid[i], grid[i + 1])
            isfinite(e) && push!(extrema, e)
        end
    end
    append!(grid, extrema)
    sort!(grid)
    unique!(grid)
    sort!(extrema)
    unique!(extrema)
    pressures = [_safe_number(() -> _pressure_eta(e, T, x, p, scale))
                 for e in grid]
    return (scale=scale, grid=grid, pressures=pressures, extrema=extrema)
end

_pressure_tol(P) = max(2.0e-8 * abs(P), 1.0e-8)

function _density_roots(T, P, x, p; profile=nothing)
    if profile === nothing
        scale = _density_scale(T, x, p)
        profile = _profile(T, x, p; eta_hint=P / (R * T * scale))
    end
    pr = profile
    roots = NamedTuple[]
    tol = _pressure_tol(P)

    function add_root(eta)
        isfinite(eta) && 0.0 < eta < ETA_MAX || return
        rho = eta * pr.scale
        pressure, slope = _curve(eta, T, x, p, pr.scale)
        isfinite(pressure) && slope > 0.0 &&
            abs(pressure - P) <= tol || return
        core = _core(T, rho, x, p)
        isfinite(core.a) && isfinite(core.Z) && core.Z > 0.0 || return
        g = core.a + core.Z - 1.0 - log(core.Z)
        isfinite(g) || return
        for old in roots
            abs(rho - old.rho) <= 1.0e-8 * max(rho, old.rho) && return
        end
        push!(roots, (rho=rho, eta=eta, a=core.a, Z=core.Z, g=g))
        return
    end

    for i in eachindex(pr.grid)
        f = pr.pressures[i] - P
        if isfinite(f) && abs(f) <= 0.05 * tol
            add_root(pr.grid[i])
        end
    end
    for i in 1:(length(pr.grid) - 1)
        fa = pr.pressures[i] - P
        fb = pr.pressures[i + 1] - P
        if isfinite(fa) && isfinite(fb) && fa != 0.0 && fb != 0.0 &&
           signbit(fa) != signbit(fb)
            eta = _bisect(
                e -> _pressure_eta(e, T, x, p, pr.scale) - P,
                pr.grid[i], pr.grid[i + 1]; ftol=0.05 * tol)
            add_root(eta)
        end
    end
    sort!(roots; by=r -> r.rho)
    return roots
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_P_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous PC-SAFT at fixed molar density. Density is in mol/m³,
temperature in K, and segment diameters in Å. Zero density is allowed and
returns the ideal dilute limit. A negative pressure can be a valid algebraic
EOS evaluation; this function does not assert mechanical stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    core = _core(T, rho, xx, p)
    P = R * T * rho * core.Z
    A = R * T * core.a
    ok = isfinite(P) && isfinite(core.Z) && isfinite(A)
    return (
        P_Pa=ok ? P : NaN,
        Z=ok ? core.Z : NaN,
        Ares_J_mol=ok ? A : NaN,
        converged=ok,
        message=ok ? "evaluated" : "nonfinite EOS evaluation"
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a mechanically stable homogeneous density root. `phase` is "vapor",
"liquid", or "stable". The stable choice minimizes homogeneous Gibbs energy
at the specified composition; it is not a mixture flash calculation.

`Sres_J_mol_K` is residual entropy at fixed T and volume, matching the supplied
public reference. `Sres_P_J_mol_K` adds R*log(Z) for the fixed-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))

    try
        roots = _density_roots(T, P, xx, p)
        isempty(roots) &&
            return _failed_state(length(xx), "no admissible pressure root found")
        root = if phase == "vapor"
            first(roots)
        elseif phase == "liquid"
            last(roots)
        else
            roots[argmin([r.g for r in roots])]
        end
        rho = root.rho
        chem = _chemical(T, rho, xx, p)
        aT = _core(_Dual(T, 1.0), rho, xx, p).a.d
        lnphi = chem.mu .- log(chem.Z)
        A = R * T * chem.a
        H = R * T * (-T * aT + chem.Z - 1.0)
        S = -R * (chem.a + T * aT)
        SP = S + R * log(chem.Z)
        G = R * T * (chem.a + chem.Z - 1.0 - log(chem.Z))
        density_mass = rho * dot(xx, masses) * 1.0e-3
        actual_pressure = R * T * rho * chem.Z
        ok = all(isfinite, lnphi) &&
             all(isfinite, (rho, chem.Z, A, H, S, SP, G, density_mass)) &&
             abs(actual_pressure - P) <= _pressure_tol(P)
        ok || return _failed_state(length(xx), "property evaluation failed")
        return (
            rho_mol_m3=rho, rho_mass_kg_m3=density_mass,
            P_Pa=actual_pressure, Z=chem.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_P_J_mol_K=SP, Gres_J_mol=G,
            lnphi=lnphi, converged=true, message="converged"
        )
    catch err
        err isa InterruptException && rethrow()
        return _failed_state(length(xx),
                             "numerical failure: " * sprint(showerror, err))
    end
end

function _pair_from_logit(z)
    if z >= 0.0
        e = exp(-z)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(z)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

# Coexistence equations use chemical potentials plus log density.
# log(P)-log(Z) is log(rho*R*T), so no logarithm of an intermediate,
# possibly negative pressure is necessary during Newton iterations.
function _coexistence_residual(z, T, x, p)
    try
        all(isfinite, z) || return nothing
        abs(z[1]) < 700.0 && abs(z[2]) < 700.0 || return nothing
        rhoL = exp(z[1])
        rhoV = exp(z[2])
        rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
        n = length(x)
        y = if n == 1
            [1.0]
        else
            abs(z[3]) < 700.0 || return nothing
            _pair_from_logit(z[3])
        end
        all(a -> a > 0.0, y) || return nothing
        L = _chemical(T, rhoL, x, p)
        V = _chemical(T, rhoV, y, p)
        all(isfinite, L.mu) && all(isfinite, V.mu) &&
            all(isfinite, (L.a, V.a, L.Z, V.Z)) || return nothing
        PL = R * T * rhoL * L.Z
        PV = R * T * rhoV * V.Z
        f = Vector{Float64}(undef, n + 1)
        f[1] = (PL - PV) / (R * T * rhoV)
        for i in 1:n
            f[i + 1] = z[1] - z[2] + log(x[i]) - log(y[i]) +
                       L.mu[i] - V.mu[i]
        end
        all(isfinite, f) || return nothing
        return (f=f, rhoL=rhoL, rhoV=rhoV, y=y,
                PL=PL, PV=PV, liquid=L, vapor=V)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
end

function _newton_coexistence(z0, T, x, p)
    z = copy(z0)
    current = _coexistence_residual(z, T, x, p)
    current === nothing && return nothing
    n = length(z)
    for iteration in 1:90
        norm(current.f, Inf) <= 2.0e-9 && return current
        J = Matrix{Float64}(undef, n, n)
        for j in 1:n
            h = 1.0e-5 * max(1.0, abs(z[j]))
            zp = copy(z)
            zm = copy(z)
            zp[j] += h
            zm[j] -= h
            cp = _coexistence_residual(zp, T, x, p)
            cm = _coexistence_residual(zm, T, x, p)
            if cp !== nothing && cm !== nothing
                J[:, j] = (cp.f - cm.f) / (2.0 * h)
            elseif cp !== nothing
                J[:, j] = (cp.f - current.f) / h
            elseif cm !== nothing
                J[:, j] = (current.f - cm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        merit = norm(current.f)
        accepted = false
        for regularization in (0.0, 1.0e-6, 1.0e-3, 1.0e-1)
            step = try
                if regularization == 0.0
                    -(J \ current.f)
                else
                    lambda = regularization * max(1.0, norm(J)^2)
                    -((transpose(J) * J + lambda * I) \
                      (transpose(J) * current.f))
                end
            catch err
                err isa InterruptException && rethrow()
                fill(NaN, n)
            end
            all(isfinite, step) || continue
            step_size = norm(step, Inf)
            if step_size > 3.0
                step .*= 3.0 / step_size
            end
            alpha = 1.0
            for backtrack in 1:24
                trial_z = z .+ alpha .* step
                trial = _coexistence_residual(trial_z, T, x, p)
                if trial !== nothing &&
                   norm(trial.f) < (1.0 - 1.0e-4 * alpha) * merit
                    z = trial_z
                    current = trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return norm(current.f, Inf) <= 2.0e-8 ? current : nothing
end

function _check_bubble(c, T, x, p)
    c === nothing && return false
    c.PL > 0.0 && c.PV > 0.0 || return false
    c.rhoL > c.rhoV * (1.0 + 1.0e-4) || return false
    norm(c.f, Inf) <= 5.0e-8 || return false
    P = 0.5 * (c.PL + c.PV)
    abs(c.PL - c.PV) <= max(1.0e-7 * P, 1.0e-7) || return false
    all(isfinite, c.y) && all(a -> a >= 0.0, c.y) &&
        abs(sum(c.y) - 1.0) <= 1.0e-10 || return false
    try
        scaleL = _density_scale(T, x, p)
        scaleV = _density_scale(T, c.y, p)
        _curve(c.liquid.eta, T, x, p, scaleL)[2] > 0.0 || return false
        _curve(c.vapor.eta, T, c.y, p, scaleV)[2] > 0.0 || return false
        rootsL = _density_roots(T, P, x, p)
        rootsV = _density_roots(T, P, c.y, p)
        isempty(rootsL) && return false
        isempty(rootsV) && return false
        abs(log(c.rhoL / last(rootsL).rho)) < 2.0e-5 || return false
        abs(log(c.rhoV / first(rootsV).rho)) < 2.0e-5 || return false
        if length(x) == 1
            common_g = 0.5 * (first(rootsL).g + last(rootsL).g)
            minimum(r.g for r in rootsL) >= common_g - 1.0e-6 ||
                return false
        end
        return true
    catch err
        err isa InterruptException && rethrow()
        return false
    end
end

# Pure saturation is first sought by a Gibbs-energy crossing between
# the vapor and liquid spinodal pressures. The profile is reused.
function _pure_saturation(T, p)
    x = [1.0]
    pr = _profile(T, x, p)
    length(pr.extrema) >= 2 || return nothing
    Pmax = _pressure_eta(pr.extrema[1], T, x, p, pr.scale)
    Pmin = _pressure_eta(pr.extrema[2], T, x, p, pr.scale)
    isfinite(Pmax) && isfinite(Pmin) &&
        Pmax > max(0.0, Pmin) || return nothing
    width = Pmax - max(Pmin, 0.0)
    upper = Pmax - 1.0e-8 * width
    lower = Pmin > 0.0 ?
        Pmin + 1.0e-8 * width : max(Pmax * 1.0e-30, floatmin(Float64))
    0.0 < lower < upper || return nothing

    function difference(P)
        roots = _density_roots(T, P, x, p; profile=pr)
        length(roots) >= 2 || return NaN
        return last(roots).g - first(roots).g
    end

    function candidate(P)
        roots = _density_roots(T, P, x, p; profile=pr)
        length(roots) >= 2 || return nothing
        z = [log(last(roots).rho), log(first(roots).rho)]
        c = _coexistence_residual(z, T, x, p)
        return _check_bubble(c, T, x, p) ? c : nothing
    end

    samples = collect(exp.(range(log(lower), log(upper); length=65)))
    append!(samples, range(lower, upper; length=49))
    sort!(samples)
    unique!(samples)
    previous_P = NaN
    previous_f = NaN
    for P in samples
        f = _safe_number(() -> difference(P))
        if !isfinite(f)
            previous_P = NaN
            previous_f = NaN
            continue
        end
        if abs(f) <= 1.0e-9
            c = candidate(P)
            c !== nothing && return c
        end
        if isfinite(previous_f) && f != 0.0 && previous_f != 0.0 &&
           signbit(f) != signbit(previous_f)
            rootP = _bisect(difference, previous_P, P; ftol=1.0e-10)
            if isfinite(rootP)
                c = candidate(rootP)
                c !== nothing && return c
            end
        end
        previous_P = P
        previous_f = f
    end
    return nothing
end

function _coexistence_search(T, x, p)
    if length(x) == 1
        candidate = _pure_saturation(T, p)
        candidate !== nothing && return candidate
    end
    scaleL = _density_scale(T, x, p)
    for etaL in (0.45, 0.32, 0.56, 0.20, 0.64, 0.10, 0.69, 0.04)
        rhoL = etaL * scaleL
        L = try
            _chemical(T, rhoL, x, p)
        catch err
            err isa InterruptException && rethrow()
            continue
        end
        all(isfinite, L.mu) || continue
        logw = [log(x[i]) + L.mu[i] for i in eachindex(x)]
        maximum_logw = maximum(logw)
        logsum = maximum_logw + log(sum(exp.(logw .- maximum_logw)))
        isfinite(logsum) || continue
        rhoV_estimate = rhoL * exp(clamp(logsum, -60.0, log(0.7)))
        logits = if length(x) == 1
            [0.0]
        else
            estimate = clamp(logw[1] - logw[2], -500.0, 500.0)
            feed = clamp(log(x[1]) - log(x[2]), -500.0, 500.0)
            unique([estimate, feed, estimate - 2.0, estimate + 2.0,
                    0.0, -4.0, 4.0])
        end
        for logit in logits
            y = length(x) == 1 ? [1.0] : _pair_from_logit(logit)
            scaleV = _density_scale(T, y, p)
            rhoV0 = min(max(rhoV_estimate, scaleV * 1.0e-14),
                        0.7 * rhoL, 0.25 * scaleV)
            vapor_seeds = [rhoV0, 1.0e-5 * scaleV, 1.0e-3 * scaleV,
                           0.02 * scaleV, 0.08 * scaleV, 0.18 * scaleV]
            for rhoV_seed in vapor_seeds
                rhoV = min(rhoV_seed, 0.75 * rhoL)
                rhoV > 0.0 || continue
                z = [log(rhoL), log(rhoV)]
                length(x) == 2 && push!(z, logit)
                c = _newton_coexistence(z, T, x, p)
                if _check_bubble(c, T, x, p)
                    return c
                end
            end
        end
    end
    return nothing
end

function _failed_bubble(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal vapor-liquid coexistence for a binary liquid composition.
One-component inputs and pure binary endpoints are also supported.
A failed or unresolved coexistence calculation returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    try
        active = findall(a -> a > 0.0, x)
        if length(active) == 1 && length(x) == 2
            k = active[1]
            sub = _Parameters([p.m[k]], [p.sigma[k]], [p.epsilon[k]],
                              zeros(1, 1))
            c = _coexistence_search(T, [1.0], sub)
            c === nothing &&
                return _failed_bubble(length(x), "no resolved saturation point")
            return (
                P_Pa=0.5 * (c.PL + c.PV), y_vapor=copy(x),
                rho_liquid_mol_m3=c.rhoL, rho_vapor_mol_m3=c.rhoV,
                converged=true, message="converged pure endpoint"
            )
        end
        c = _coexistence_search(T, x, p)
        c === nothing &&
            return _failed_bubble(length(x), "no admissible bubble point found")
        y = c.y ./ sum(c.y)
        return (
            P_Pa=0.5 * (c.PL + c.PV), y_vapor=y,
            rho_liquid_mol_m3=c.rhoL, rho_vapor_mol_m3=c.rhoV,
            converged=true, message="converged"
        )
    catch err
        err isa InterruptException && rethrow()
        return _failed_bubble(length(x),
                              "numerical failure: " * sprint(showerror, err))
    end
end

end