module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_PER_A3 = AVOGADRO * 1.0e-30
const MAX_PACKING = pi / (3.0 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1. Entries correspond to powers 0:6.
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

# Internal first-order forward differentiation. The directions are
# temperature, molar density, and independent (unconstrained) mole fractions.
struct Dual{N}
    value::Float64
    deriv::NTuple{N,Float64}
end

Base.zero(::Type{Dual{N}}) where {N} =
    Dual{N}(0.0, ntuple(i -> 0.0, N))
Base.zero(a::Dual{N}) where {N} = zero(Dual{N})

Base.:+(a::Dual{N}, b::Dual{N}) where {N} =
    Dual{N}(a.value + b.value, ntuple(i -> a.deriv[i] + b.deriv[i], N))
Base.:+(a::Dual{N}, b::Real) where {N} =
    Dual{N}(a.value + b, a.deriv)
Base.:+(a::Real, b::Dual) = b + a

Base.:-(a::Dual{N}) where {N} =
    Dual{N}(-a.value, ntuple(i -> -a.deriv[i], N))
Base.:-(a::Dual, b::Dual) = a + (-b)
Base.:-(a::Dual, b::Real) = a + (-b)
Base.:-(a::Real, b::Dual) = a + (-b)

Base.:*(a::Dual{N}, b::Dual{N}) where {N} =
    Dual{N}(a.value * b.value,
            ntuple(i -> a.deriv[i] * b.value + a.value * b.deriv[i], N))
Base.:*(a::Dual{N}, b::Real) where {N} =
    Dual{N}(a.value * b, ntuple(i -> a.deriv[i] * b, N))
Base.:*(a::Real, b::Dual) = b * a

Base.inv(a::Dual{N}) where {N} =
    Dual{N}(inv(a.value), ntuple(i -> -a.deriv[i] / a.value^2, N))
Base.:/(a::Dual, b::Dual) = a * inv(b)
Base.:/(a::Dual, b::Real) = a * inv(b)
Base.:/(a::Real, b::Dual) = a * inv(b)

function Base.:^(a::Dual{N}, p::Integer) where {N}
    p == 0 && return Dual{N}(1.0, ntuple(i -> 0.0, N))
    p == 1 && return a
    v = a.value^p
    slope = p * a.value^(p - 1)
    return Dual{N}(v, ntuple(i -> slope * a.deriv[i], N))
end

function Base.exp(a::Dual{N}) where {N}
    v = exp(a.value)
    return Dual{N}(v, ntuple(i -> v * a.deriv[i], N))
end

Base.log(a::Dual{N}) where {N} =
    Dual{N}(log(a.value), ntuple(i -> a.deriv[i] / a.value, N))
Base.log1p(a::Dual{N}) where {N} =
    Dual{N}(log1p(a.value), ntuple(i -> a.deriv[i] / (1.0 + a.value), N))

_seed(v, direction, ::Val{N}) where {N} =
    Dual{N}(Float64(v), ntuple(i -> i == direction ? 1.0 : 0.0, N))

# A second-order univariate jet supplies pressure and its density derivative.
# Its third field is the ordinary second derivative, not a Taylor coefficient.
struct Jet
    value::Float64
    first::Float64
    second::Float64
end

Base.zero(::Type{Jet}) = Jet(0.0, 0.0, 0.0)
Base.zero(a::Jet) = zero(Jet)

Base.:+(a::Jet, b::Jet) =
    Jet(a.value + b.value, a.first + b.first, a.second + b.second)
Base.:+(a::Jet, b::Real) = Jet(a.value + b, a.first, a.second)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.value, -a.first, -a.second)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

Base.:*(a::Jet, b::Jet) =
    Jet(a.value * b.value,
        a.first * b.value + a.value * b.first,
        a.second * b.value + 2.0 * a.first * b.first + a.value * b.second)
Base.:*(a::Jet, b::Real) =
    Jet(a.value * b, a.first * b, a.second * b)
Base.:*(a::Real, b::Jet) = b * a

Base.inv(a::Jet) =
    Jet(inv(a.value), -a.first / a.value^2,
        2.0 * a.first^2 / a.value^3 - a.second / a.value^2)
Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, p::Integer)
    p == 0 && return Jet(1.0, 0.0, 0.0)
    p == 1 && return a
    v = a.value^p
    slope = p * a.value^(p - 1)
    curvature = p * (p - 1) * a.value^(p - 2)
    return Jet(v, slope * a.first,
               slope * a.second + curvature * a.first^2)
end

function Base.exp(a::Jet)
    v = exp(a.value)
    return Jet(v, v * a.first, v * (a.second + a.first^2))
end

Base.log(a::Jet) =
    Jet(log(a.value), a.first / a.value,
        a.second / a.value - a.first^2 / a.value^2)
Base.log1p(a::Jet) =
    Jet(log1p(a.value), a.first / (1.0 + a.value),
        a.second / (1.0 + a.value) - a.first^2 / (1.0 + a.value)^2)

struct Model
    n::Int
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _vector(v, name, n)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    length(v) == n ||
        throw(ArgumentError("$name must have $n entries"))
    a = Float64.(v)
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite values"))
    return a
end

function _composition(x)
    x isa AbstractVector ||
        throw(ArgumentError("composition must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    a = _vector(x, "composition", n)
    all(v -> v >= 0.0, a) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(a)
    s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return a ./ s
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    a = Float64(v)
    isfinite(a) && a > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return a
end

function _masses(mw, n)
    a = _vector(mw, "molar_mass_g_mol", n)
    all(v -> v > 0.0, a) ||
        throw(ArgumentError("molar masses must be positive"))
    return a
end

function _model(m, sigma, epsilon, kij, n)
    mm = _vector(m, "m", n)
    ss = _vector(sigma, "sigma_A", n)
    ee = _vector(epsilon, "epsilon_K", n)
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0.0, ee) ||
        throw(ArgumentError("segment energies must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        for j in 1:n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * (1.0 + max(abs(kk[i, j]), abs(kk[j, i]))) ||
                throw(ArgumentError("kij must be symmetric"))
        end
    end
    pair1 = zeros(n, n)
    pair2 = zeros(n, n)
    for i in 1:n, j in 1:n
        k = i == j ? 0.0 : 0.5 * (kk[i, j] + kk[j, i])
        eij = sqrt(ee[i]) * sqrt(ee[j]) * (1.0 - k)
        sij = 0.5 * (ss[i] + ss[j])
        factor = mm[i] * mm[j] * sij^3
        pair1[i, j] = factor * eij
        pair2[i, j] = factor * eij^2
    end
    all(isfinite, pair1) && all(isfinite, pair2) ||
        throw(ArgumentError("parameters exceed the numerical range"))
    return Model(n, mm, ss, ee, pair1, pair2)
end

function _packing_coefficient(model, T, x)
    q3 = 0.0
    for i in 1:model.n
        d = model.sigma[i] * (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        q3 += x[i] * model.m[i] * d^3
    end
    c = (pi / 6.0) * NUMBER_PER_A3 * q3
    isfinite(c) && c > 0.0 ||
        throw(ArgumentError("parameters give an invalid packing coefficient"))
    return c
end

# Reduced residual Helmholtz energy Ares/(n R T).
# The moment-ratio form of A.6 has an exact, nonsingular rho=0 limit.
# During differentiation the mole fractions are independent variables.
function _helmholtz(model, T, rho, x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
         for i in 1:model.n]

    q0 = zero(d[1] * x[1])
    q1 = q0
    q2 = q0
    q3 = q0
    for i in 1:model.n
        w = x[i] * model.m[i]
        q0 += w
        q1 += w * d[i]
        q2 += w * d[i]^2
        q3 += w * d[i]^3
    end
    mbar = q0
    rhon = NUMBER_PER_A3 * rho
    eta = (pi / 6.0) * rhon * q3
    zeta2 = (pi / 6.0) * rhon * q2
    u = 1.0 - eta

    alpha = q1 * q2 / (q0 * q3)
    beta = q2^3 / (q0 * q3^2)
    ahs = 3.0 * alpha * eta / u +
          beta * eta / u^2 + (beta - 1.0) * log1p(-eta)

    ahc = mbar * ahs
    for i in 1:model.n
        # A.7 for i=i, written as g-1 to preserve dilute-limit precision.
        gm1 = eta / u + 1.5 * d[i] * zeta2 / u^2 +
              0.5 * d[i]^2 * zeta2^2 / u^3
        ahc -= x[i] * (model.m[i] - 1.0) * log1p(gm1)
    end

    f1 = (mbar - 1.0) / mbar
    f2 = f1 * (mbar - 2.0) / mbar
    I1 = zero(eta + mbar)
    I2 = zero(eta + mbar)
    for j in 7:-1:1
        I1 = I1 * eta + A0[j] + f1 * A1[j] + f2 * A2[j]
        I2 = I2 * eta + B0[j] + f1 * B1[j] + f2 * B2[j]
    end

    c1 = 1.0 / (1.0 +
         mbar * (8.0 * eta - 2.0 * eta^2) / u^4 +
         (1.0 - mbar) *
         (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (u^2 * (2.0 - eta)^2))

    s1 = zero(T + rho + x[1])
    s2 = s1
    for i in 1:model.n, j in 1:model.n
        xx = x[i] * x[j]
        s1 += xx * model.pair1[i, j] / T
        s2 += xx * model.pair2[i, j] / T^2
    end
    adisp = -2.0 * pi * rhon * I1 * s1 -
             pi * rhon * mbar * c1 * I2 * s2
    return ahc + adisp
end

function _pressure_info(model, T, rho, x)
    ar = _helmholtz(model, T, Jet(rho, 1.0, 0.0), x)
    Z = 1.0 + rho * ar.first
    P = R * T * rho * Z
    dp = R * T * (1.0 + 2.0 * rho * ar.first + rho^2 * ar.second)
    return (P=P, Z=Z, a=ar.value, dp=dp)
end

_raw(model, T, rho, x) =
    _raw(model, T, rho, x, Val(model.n + 2))

function _raw(model, T, rho, x, vn::Val{N}) where {N}
    td = _seed(T, 1, vn)
    rd = _seed(rho, 2, vn)
    xd = [_seed(x[i], i + 2, vn) for i in 1:model.n]
    ar = _helmholtz(model, td, rd, xd)
    Z = 1.0 + rho * ar.deriv[2]
    projection = 0.0
    for i in 1:model.n
        projection += x[i] * ar.deriv[i + 2]
    end
    mu = [ar.value + (Z - 1.0) + ar.deriv[i + 2] - projection
          for i in 1:model.n]
    return (a=ar.value, aT=ar.deriv[1], Z=Z,
            P=R * T * rho * Z, mu=mu)
end

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi) ||
        return NaN
    for iteration in 1:90
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && break
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return abs(flo) <= abs(fhi) ? lo : hi
end

# Locate spinodals with analytic dP/drho, then solve each monotone interval.
# A logarithmic grid covers dilute vapor; a linear grid covers condensed fluid.
function _density_roots(model, T, P, x)
    packing = _packing_coefficient(model, T, x)
    top = MAX_PACKING * (1.0 - 1.0e-10)
    grid = vcat([0.0],
                10.0 .^ collect(range(-16.0, stop=log10(0.02), length=100)),
                collect(range(0.02, stop=top, length=481)))
    sort!(grid)
    unique!(grid)
    derivative(eta) = _pressure_info(model, T, eta / packing, x).dp
    residual(eta) = _pressure_info(model, T, eta / packing, x).P - P
    cuts = [0.0, top]
    previous_eta = grid[1]
    previous_dp = derivative(previous_eta)
    for eta in grid[2:end]
        dp = derivative(eta)
        if isfinite(previous_dp) && isfinite(dp)
            if dp == 0.0
                push!(cuts, eta)
            elseif previous_dp != 0.0 && signbit(dp) != signbit(previous_dp)
                extremum = _bisect(derivative, previous_eta, eta)
                isfinite(extremum) && push!(cuts, extremum)
            end
        end
        previous_eta = eta
        previous_dp = dp
    end
    sort!(cuts)
    unique!(cuts)
    roots = Float64[]
    for i in 1:(length(cuts) - 1)
        lo = cuts[i]
        hi = cuts[i + 1]
        fl = residual(lo)
        fh = residual(hi)
        isfinite(fl) && isfinite(fh) || continue
        if fl == 0.0
            eta = lo
        elseif fh == 0.0
            eta = hi
        elseif signbit(fl) != signbit(fh)
            eta = _bisect(residual, lo, hi)
        else
            continue
        end
        isfinite(eta) && eta > 0.0 || continue
        rho = eta / packing
        info = _pressure_info(model, T, rho, x)
        if info.dp > 0.0 && info.Z > 0.0 &&
           isfinite(info.a) && isfinite(info.P) &&
           abs(info.P - P) <= max(1.0e-4, 2.0e-9 * P)
            if all(r -> abs(r - rho) > 1.0e-7 * max(r, rho), roots)
                push!(roots, rho)
            end
        end
    end
    sort!(roots)
    return roots
end

function _state_failure(n, status)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            phi=fill(NaN, n), lnphi=fill(NaN, n),
            pressure_residual=NaN, converged=false, status=status)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Inputs use SI, except segment diameters in angstrom. Zero density is allowed.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    xx = _composition(x)
    model = _model(m, sigma_A, epsilon_K, kij, length(xx))
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    eta = rho * _packing_coefficient(model, T, xx)
    eta < MAX_PACKING ||
        throw(DomainError(eta, "packing fraction must be below pi/(3sqrt(2))"))
    info = _pressure_info(model, T, rho, xx)
    ok = all(isfinite, (info.P, info.Z, info.a, info.dp))
    return (P_Pa=info.P, Z=info.Z, Ares_J_mol=R * T * info.a,
            packing_fraction=eta, dP_drho=info.dp,
            converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Select the smallest ("vapor"), largest ("liquid"), or minimum-Gibbs
("stable") mechanically stable density root at the prescribed composition.

Sres_J_mol_K uses the fixed-density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K supplies the fixed-pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx = _composition(x)
    model = _model(m, sigma_A, epsilon_K, kij, length(xx))
    mw = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    roots = _density_roots(model, T, P, xx)
    isempty(roots) &&
        return _state_failure(model.n, "no mechanically stable density root")
    if phase == "vapor"
        rho = first(roots)
    elseif phase == "liquid"
        rho = last(roots)
    else
        gibbs = Float64[]
        for r in roots
            info = _pressure_info(model, T, r, xx)
            push!(gibbs, info.a + info.Z - 1.0 - log(info.Z))
        end
        rho = roots[argmin(gibbs)]
    end
    raw = _raw(model, T, rho, xx)
    raw.Z > 0.0 && all(isfinite, (raw.a, raw.aT, raw.Z, raw.P)) &&
        all(isfinite, raw.mu) ||
        return _state_failure(model.n, "nonfinite thermodynamic result")
    logZ = log(raw.Z)
    lnphi = raw.mu .- logZ
    phi = exp.(lnphi)
    all(isfinite, phi) ||
        return _state_failure(model.n, "fugacity exceeds numerical range")
    A = R * T * raw.a
    H = R * T * (-T * raw.aT + raw.Z - 1.0)
    Sv = R * (-raw.a - T * raw.aT)
    Sp = Sv + R * logZ
    G = R * T * (raw.a + raw.Z - 1.0 - logZ)
    mass_density = rho * sum(xx .* mw) * 1.0e-3
    residual = abs(raw.P - P) / P
    ok = all(isfinite, (A, H, Sv, Sp, G, mass_density)) &&
         residual <= 2.0e-9 + 1.0e-4 / P
    return (rho_mol_m3=rho, rho_mass_kg_m3=mass_density,
            Z=raw.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=Sv, Sres_TP_J_mol_K=Sp, Gres_J_mol=G,
            phi=phi, lnphi=lnphi, pressure_residual=residual,
            converged=ok, status=ok ? "converged" : "pressure residual too large")
end

# Stable evaluation of two positive fractions from a log odds.
function _fractions(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(w)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_failure(n, status="no distinct vapor-liquid solution found")
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            pressure_residual=NaN, fugacity_residual=NaN,
            converged=false, status=status)
end

# Unknowns are log(rho_L), log(rho_V), and, for a binary, log(y1/y2).
# Chemical potentials include log(rho*x). T-dependent ideal terms cancel
# between phases. This formulation remains usable at negative trial pressure.
function _bubble_eval(u, model, T, x)
    all(isfinite, u) || return nothing
    abs(u[1]) < 100.0 && abs(u[2]) < 100.0 || return nothing
    rl = exp(u[1])
    rv = exp(u[2])
    rl > rv * 1.0001 || return nothing
    if model.n == 1
        y = [1.0]
    else
        abs(u[3]) <= 50.0 || return nothing
        y = _fractions(u[3])
    end
    eta_l = rl * _packing_coefficient(model, T, x)
    eta_v = rv * _packing_coefficient(model, T, y)
    0.0 < eta_l < MAX_PACKING * (1.0 - 1.0e-10) || return nothing
    0.0 < eta_v < MAX_PACKING * (1.0 - 1.0e-10) || return nothing
    l = _raw(model, T, rl, x)
    v = _raw(model, T, rv, y)
    all(isfinite, (l.P, v.P, l.a, v.a)) || return nothing
    all(isfinite, l.mu) && all(isfinite, v.mu) || return nothing
    residual = zeros(model.n + 1)
    residual[1] = (l.P - v.P) / (R * T * rl)
    for i in 1:model.n
        residual[i + 1] = u[1] + log(x[i]) + l.mu[i] -
                          u[2] - log(y[i]) - v.mu[i]
    end
    all(isfinite, residual) || return nothing
    return (r=residual, pl=l.P, pv=v.P, rl=rl, rv=rv, y=y)
end

function _bubble_small(e)
    e.pl > 0.0 && e.pv > 0.0 || return false
    maximum(abs.(e.r[2:end])) <= 2.0e-9 || return false
    return abs(e.pl - e.pv) <= max(1.0e-4, 2.0e-9 * max(e.pl, e.pv))
end

function _newton_bubble(model, T, x, initial)
    u = copy(initial)
    for iteration in 1:90
        e = _bubble_eval(u, model, T, x)
        e === nothing && return nothing
        _bubble_small(e) && return e
        n = length(u)
        J = zeros(n, n)
        h = 2.0e-5
        for j in 1:n
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            ep = _bubble_eval(up, model, T, x)
            em = _bubble_eval(um, model, T, x)
            if ep !== nothing && em !== nothing
                J[:, j] = (ep.r - em.r) / (2.0 * h)
            elseif ep !== nothing
                J[:, j] = (ep.r - e.r) / h
            elseif em !== nothing
                J[:, j] = (e.r - em.r) / h
            else
                return nothing
            end
        end
        step = try
            -(J \ e.r)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        if largest > 1.5
            step .*= 1.5 / largest
        end
        current_norm = sum(abs2, e.r)
        accepted = false
        alpha = 1.0
        for backtrack in 1:24
            trial = u + alpha * step
            et = _bubble_eval(trial, model, T, x)
            if et !== nothing &&
               (_bubble_small(et) ||
                sum(abs2, et.r) < current_norm * (1.0 - 1.0e-4 * alpha))
                u = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    e = _bubble_eval(u, model, T, x)
    return e !== nothing && _bubble_small(e) ? e : nothing
end

# Reject trivial or mechanically unstable stationary solutions. Re-solve both
# phase densities at a common pressure, and verify the fugacity equations.
function _accept_bubble(model, T, x, e)
    P = 0.5 * (e.pl + e.pv)
    isfinite(P) && P > 0.0 || return nothing
    il = _pressure_info(model, T, e.rl, x)
    iv = _pressure_info(model, T, e.rv, e.y)
    il.dp > 0.0 && iv.dp > 0.0 || return nothing
    roots_l = _density_roots(model, T, P, x)
    roots_v = _density_roots(model, T, P, e.y)
    isempty(roots_l) && return nothing
    isempty(roots_v) && return nothing
    rl = last(roots_l)
    rv = first(roots_v)
    abs(rl - e.rl) <= 2.0e-5 * rl || return nothing
    abs(rv - e.rv) <= 2.0e-5 * rv || return nothing
    rl > rv * 1.0001 || return nothing
    l = _raw(model, T, rl, x)
    v = _raw(model, T, rv, e.y)
    l.Z > 0.0 && v.Z > 0.0 || return nothing
    fugacity_error = maximum(abs.(
        log.(x) + l.mu .- log(l.Z) -
        log.(e.y) - v.mu .+ log(v.Z)))
    pressure_error = max(abs(l.P - P), abs(v.P - P)) / P
    fugacity_error <= 1.0e-7 || return nothing
    pressure_error <= 2.0e-9 + 1.0e-4 / P || return nothing
    y = e.y ./ sum(e.y)
    return (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=rl,
            rho_vapor_mol_m3=rv, pressure_residual=pressure_error,
            fugacity_residual=fugacity_error, converged=true,
            status="converged")
end

function _solve_bubble(model, T, x)
    packing_l = _packing_coefficient(model, T, x)
    if model.n == 1
        logits = [0.0]
    else
        baseline = log(x[1]) - log(x[2])
        energy_difference = model.m[2] * model.epsilon[2] -
                            model.m[1] * model.epsilon[1]
        logits = unique([
            clamp(baseline + 4.0 * energy_difference / T, -25.0, 25.0),
            clamp(baseline + 8.0 * energy_difference / T, -25.0, 25.0),
            clamp(baseline + 2.0 * energy_difference / T, -25.0, 25.0),
            clamp(baseline, -25.0, 25.0),
            0.0])
    end
    for w in logits
        y0 = model.n == 1 ? [1.0] : _fractions(w)
        packing_v = _packing_coefficient(model, T, y0)
        for eta_l in (0.40, 0.30, 0.50, 0.20)
            for eta_v in (0.01, 0.04, 0.001, 0.10)
                rl = eta_l / packing_l
                rv = eta_v / packing_v
                rl > rv * 1.0001 || continue
                initial = model.n == 1 ?
                    [log(rl), log(rv)] : [log(rl), log(rv), w]
                candidate = _newton_bubble(model, T, x, initial)
                candidate === nothing && continue
                result = _accept_bubble(model, T, x, candidate)
                result !== nothing && return result
            end
        end
    end
    return _bubble_failure(model.n)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal vapor-liquid equilibrium for prescribed liquid composition.
Returns pressure, vapor composition, both molar densities, and convergence.
Pure-fluid and binary endpoint saturation are also supported.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x = _composition(x_liquid)
    model = _model(m, sigma_A, epsilon_K, kij, length(x))
    _masses(molar_mass_g_mol, length(x))
    if model.n == 2 && (x[1] == 0.0 || x[2] == 0.0)
        i = x[1] == 0.0 ? 2 : 1
        submodel = _model([model.m[i]], [model.sigma[i]],
                          [model.epsilon[i]], zeros(1, 1), 1)
        result = _solve_bubble(submodel, T, [1.0])
        result.converged || return _bubble_failure(2, result.status)
        y = zeros(2)
        y[i] = 1.0
        return (P_Pa=result.P_Pa, y_vapor=y,
                rho_liquid_mol_m3=result.rho_liquid_mol_m3,
                rho_vapor_mol_m3=result.rho_vapor_mol_m3,
                pressure_residual=result.pressure_residual,
                fugacity_residual=result.fugacity_residual,
                converged=true, status="converged")
    end
    return _solve_bubble(model, T, x)
end

end