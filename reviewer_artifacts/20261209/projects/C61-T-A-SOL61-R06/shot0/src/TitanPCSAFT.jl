module TitanPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM_CUBED = 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# A scalar forward derivative. It differentiates the Helmholtz expression
# directly, including the explicit composition dependence of the chain term.
struct _D <: Number
    v::Float64
    d::Float64
end
_D(v::Real) = _D(Float64(v), 0.0)
Base.zero(::Type{_D}) = _D(0.0, 0.0)
Base.zero(::_D) = zero(_D)
Base.one(::Type{_D}) = _D(1.0, 0.0)
Base.one(::_D) = one(_D)
Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:/(a::_D, b::_D) = _D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:+(a::_D, b::Real) = a + _D(b)
Base.:+(a::Real, b::_D) = _D(a) + b
Base.:-(a::_D, b::Real) = a - _D(b)
Base.:-(a::Real, b::_D) = _D(a) - b
Base.:*(a::_D, b::Real) = a * _D(b)
Base.:*(a::Real, b::_D) = _D(a) * b
Base.:/(a::_D, b::Real) = a / _D(b)
Base.:/(a::Real, b::_D) = _D(a) / b
function Base.:^(a::_D, n::Integer)
    n == 0 && return one(_D)
    return _D(a.v^n, n * a.v^(n - 1) * a.d)
end
function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, v * a.d)
end
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1.0 + a.v))

# Gross and Sadowski (2001), Table 1. Index j corresponds to eta^(j-1).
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

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite values"))
    return a
end

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(DimensionMismatch("all component vectors must have length $n"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-10) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    maximum(abs.(kk - transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have zero diagonal"))
    kk = (kk + transpose(kk)) / 2.0
    for i in 1:n
        kk[i, i] = 0.0
    end
    return xx, _Parameters(mm, ss, ee, kk)
end

function _masses(masses, n)
    mw = _vector(masses, "molar_mass_g_mol")
    length(mw) == n ||
        throw(DimensionMismatch("molar masses must have length $n"))
    all(v -> v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

# This context is also constructed with derivative-valued T or x.
# Composition derivatives deliberately do not normalize x internally.
function _context(T, x, p::_Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    u = [sum(x[i] * p.m[i] * d[i]^j for i in 1:n) for j in 0:3]
    mb = u[1]
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    a = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    b = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    ae = [j * a[j] for j in 1:7]
    be = [j * b[j] for j in 1:7]
    s1 = zero(T + mb)
    s2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j])
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * (eij / T)
        s2 += weight * (eij / T)^2
    end
    factor = (pi / 6.0) * N_A * ANGSTROM_CUBED * u[4]
    return (T=T, x=x, p=p, d=d, u=u, mbar=mb, a=a, b=b,
            ae=ae, be=be, S1=s1, S2=s2, factor=factor,
            pref=R * T / factor)
end

function _physical_context(T, x, p)
    c = _context(T, x, p)
    (isfinite(c.factor) && c.factor > 0.0 && isfinite(c.pref)) ||
        throw(DomainError(c.factor, "parameters exceed the representable density scale"))
    return c
end

function _poly(a, z)
    v = a[end]
    for j in (length(a) - 1):-1:1
        v = v * z + a[j]
    end
    return v
end

function _c1(c, eta)
    q = 1.0 - eta
    return 1.0 / (1.0 +
        c.mbar * (8.0 * eta - 2.0 * eta^2) / q^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (q^2 * (2.0 - eta)^2))
end

# Reduced residual Helmholtz energy a = Ares/(R*T).
# Moment ratios remove the apparent divisions by density in Eq. A.6.
# The expression consequently also has an exact, regular vacuum limit.
function _helmholtz(c, rho)
    eta = rho * c.factor
    q = 1.0 - eta
    u0, u1, u2, u3 = c.u
    r12 = u1 * u2 / (u0 * u3)
    r23 = u2^3 / (u0 * u3^2)
    ahs = 3.0 * eta * r12 / q +
          eta * r23 / q^2 + (r23 - 1.0) * log1p(-eta)
    z2 = eta * u2 / u3
    ahc = c.mbar * ahs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        g = 1.0 / q + h * 3.0 * z2 / q^2 + h^2 * 2.0 * z2^2 / q^3
        ahc -= c.x[i] * (c.p.m[i] - 1.0) * log(g)
    end
    number_density = rho * N_A * ANGSTROM_CUBED
    adisp = -2.0 * pi * number_density * _poly(c.a, eta) * c.S1 -
             pi * number_density * c.mbar * _c1(c, eta) *
             _poly(c.b, eta) * c.S2
    return ahc + adisp
end

# Analytic density derivative, Eqs. A.24-A.31.
# The same routine accepts a derivative-valued eta for dP/deta.
function _z(c, eta)
    q = 1.0 - eta
    u0, u1, u2, u3 = c.u
    z2 = eta * u2 / u3
    zhs = eta / q +
          3.0 * eta * u1 * u2 / (u0 * u3 * q^2) +
          eta^2 * u2^3 * (3.0 - eta) / (u0 * u3^2 * q^3)
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        g = 1.0 / q + h * 3.0 * z2 / q^2 + h^2 * 2.0 * z2^2 / q^3
        rg = eta / q^2 +
             h * (3.0 * z2 / q^2 + 6.0 * z2 * eta / q^3) +
             h^2 * (4.0 * z2^2 / q^3 + 6.0 * z2^2 * eta / q^4)
        zhc -= c.x[i] * (c.p.m[i] - 1.0) * rg / g
    end
    c1 = _c1(c, eta)
    c2 = -c1^2 * (
        c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - c.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q^3 * (2.0 - eta)^3))
    nr = (eta / c.factor) * N_A * ANGSTROM_CUBED
    zdisp = -2.0 * pi * nr * _poly(c.ae, eta) * c.S1 -
             pi * nr * c.mbar *
             (c1 * _poly(c.be, eta) + c2 * eta * _poly(c.b, eta)) * c.S2
    return 1.0 + zhc + zdisp
end

_pressure(c, eta) = c.pref * eta * _z(c, eta)

function _pressure_derivative(c, eta)
    z = _D(eta, 1.0)
    v = c.pref * z * _z(c, z)
    return v.v, v.d
end

function _density_domain(c, rho)
    eta = c.factor * rho
    (isfinite(eta) && 0.0 <= eta < ETA_MAX) ||
        throw(DomainError(eta, "packing fraction must lie in [0, $ETA_MAX)"))
    return eta
end

# Residual chemical potentials at fixed total number density.
function _chemical(T, rho, x, p)
    c = _context(T, x, p)
    a = _helmholtz(c, rho)
    eta = rho * c.factor
    Z = _z(c, eta)
    n = length(x)
    if n == 1
        mu = [a + Z - 1.0]
    else
        ax = zeros(n)
        for k in 1:n
            xd = [_D(x[i], i == k ? 1.0 : 0.0) for i in 1:n]
            ax[k] = _helmholtz(_context(T, xd, p), rho).d
        end
        average = sum(x .* ax)
        mu = [a + Z - 1.0 + ax[k] - average for k in 1:n]
    end
    return (a=a, Z=Z, eta=eta, mu=mu)
end

const _ROOT_GRID = sort!(unique(vcat(
    [0.0],
    exp.(range(log(1.0e-14), log(0.05), length=100)),
    collect(range(0.0001, ETA_MAX, length=801)))))

function _turning_point(c, lo, hi)
    _, flo = _pressure_derivative(c, lo)
    for iteration in 1:75
        mid = (lo + hi) / 2.0
        _, fm = _pressure_derivative(c, mid)
        if fm == 0.0 || hi - lo <= 8.0 * eps(max(mid, 1.0e-12))
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _pressure_root(c, target, lo, hi)
    flo = _pressure(c, lo) - target
    fhi = _pressure(c, hi) - target
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("density root was not bracketed"))
    eta = (lo + hi) / 2.0
    best = eta
    best_error = Inf
    tolerance = max(1.0e-12, 2.0e-12 * target)
    for iteration in 1:120
        pressure, derivative = _pressure_derivative(c, eta)
        f = pressure - target
        if abs(f) < best_error
            best, best_error = eta, abs(f)
        end
        abs(f) <= tolerance && return eta
        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi, fhi = eta, f
        end
        hi - lo <= 8.0 * eps(max(abs(eta), 1.0e-20)) && break
        trial = eta - f / derivative
        width = hi - lo
        if !isfinite(trial) || trial <= lo + 0.03 * width ||
                                  trial >= hi - 0.03 * width
            trial = (lo + hi) / 2.0
        end
        eta = trial
    end
    return best
end

# Partition at spinodals, then solve on each monotone interval.
# This preserves metastable outer roots used by vapor-liquid calculations.
function _density_roots(c, target)
    bounds = Float64[0.0]
    previous_eta = _ROOT_GRID[1]
    _, previous_d = _pressure_derivative(c, previous_eta)
    for eta in _ROOT_GRID[2:end]
        _, derivative = _pressure_derivative(c, eta)
        (isfinite(derivative) && isfinite(previous_d)) ||
            throw(ConvergenceError("nonfinite pressure derivative during density search"))
        if signbit(derivative) != signbit(previous_d)
            push!(bounds, _turning_point(c, previous_eta, eta))
        elseif derivative == 0.0
            push!(bounds, eta)
        end
        previous_eta, previous_d = eta, derivative
    end
    push!(bounds, ETA_MAX)
    sort!(bounds)
    roots = Float64[]
    tolerance = max(1.0e-4, target * 2.0e-8)
    for j in 1:(length(bounds) - 1)
        lo, hi = bounds[j], bounds[j + 1]
        flo = _pressure(c, lo) - target
        fhi = _pressure(c, hi) - target
        if flo == 0.0 || fhi == 0.0 || signbit(flo) != signbit(fhi)
            eta = _pressure_root(c, target, lo, hi)
            pressure, derivative = _pressure_derivative(c, eta)
            if eta > 0.0 && derivative > 0.0 &&
                    abs(pressure - target) <= tolerance
                if isempty(roots) ||
                        all(v -> abs(v - eta) > 1.0e-10 * max(eta, v), roots)
                    push!(roots, eta)
                end
            end
        end
    end
    sort!(roots)
    return roots
end

function _phase(phase)
    s = lowercase(string(phase))
    s in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    return s
end

function _choose_density(c, P, phase)
    roots = _density_roots(c, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root within the packing domain"))
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        g = [_helmholtz(c, e / c.factor) + _z(c, e) - 1.0 - log(_z(c, e))
             for e in roots]
        roots[argmin(g)]
    end
    return eta / c.factor, roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT isotherm at fixed molar
density. Units are SI except for sigma_A (angstrom). Zero density is allowed
and returns the vacuum limit. A negative calculated pressure is a raw EOS
result, not a positive-pressure equilibrium state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _physical_context(T, xx, p)
    eta = _density_domain(c, rho)
    Z = _z(c, eta)
    A = R * T * _helmholtz(c, rho)
    P = rho * R * T * Z
    all(isfinite, (P, Z, A)) ||
        throw(ConvergenceError("fixed-density calculation produced nonfinite results"))
    return (P_Pa=P, Z=Z, Ares_J_mol=A, rho_mol_m3=rho,
            packing_fraction=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve for a homogeneous state. Vapor and liquid select respectively the
lowest and highest mechanically stable density roots. Stable selects the
minimum homogeneous Gibbs energy at the supplied composition.

Sres_J_mol_K is the residual entropy relative to an ideal gas at the same
T and molar density, matching the supplied public table. Sres_PT_J_mol_K
also returns the same-pressure convention (adds R*log(Z)).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    ph = _phase(phase)
    c = _physical_context(T, xx, p)
    rho, roots = _choose_density(c, P, ph)
    state = _chemical(T, rho, xx, p)
    state.Z > 0.0 ||
        throw(ConvergenceError("selected state has nonpositive compressibility"))
    aT = _helmholtz(_context(_D(T, 1.0), xx, p), rho).d
    lnphi = state.mu .- log(state.Z)
    A = R * T * state.a
    H = R * T * (-T * aT + state.Z - 1.0)
    S = R * (-state.a - T * aT)
    S_PT = S + R * log(state.Z)
    calculated_pressure = rho * R * T * state.Z
    residual = (calculated_pressure - P) / P
    (all(isfinite, (rho, state.Z, A, H, S, S_PT)) &&
     all(isfinite, lnphi) &&
     abs(calculated_pressure - P) <= max(1.0e-4, 2.0e-7 * P)) ||
        throw(ConvergenceError("state calculation failed its final residual check"))
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* masses) / 1000.0,
            Z=state.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=S, Sres_PT_J_mol_K=S_PT,
            Gres_J_mol=A + R * T * (state.Z - 1.0 - log(state.Z)),
            lnphi=lnphi, phi=exp.(lnphi), mu_res_over_RT=state.mu,
            P_Pa=calculated_pressure, T_K=T, x=copy(xx),
            packing_fraction=state.eta, phase=ph,
            density_root_count=length(roots),
            pressure_residual=residual, converged=true)
end

_logit(y) = log(y) - log1p(-y)
function _logistic(w)
    if w >= 0.0
        return 1.0 / (1.0 + exp(-w))
    end
    t = exp(w)
    return t / (1.0 + t)
end

# A bubble point is solved directly in log densities and vapor composition.
# Equality of ln(rho*x_i) + mu_i^res/(RT) avoids both the equal-density
# P-phi fixed point and the need to evaluate log(Z) during intermediate steps.
function _coexistence(T, u, x, p; binary=true, guard=true)
    all(isfinite, u) || return nothing
    (abs(u[1]) < 700.0 && abs(u[2]) < 700.0) || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    if guard && !(rhoL > rhoV * (1.0 + 1.0e-5))
        return nothing
    end
    if binary
        y1 = _logistic(u[3])
        0.0 < y1 < 1.0 || return nothing
        y = [y1, 1.0 - y1]
    else
        y = [1.0]
    end
    cL = _context(T, x, p)
    cV = _context(T, y, p)
    etaL, etaV = rhoL * cL.factor, rhoV * cV.factor
    (0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX) || return nothing
    L = _chemical(T, rhoL, x, p)
    V = _chemical(T, rhoV, y, p)
    all(isfinite, (L.a, V.a, L.Z, V.Z)) || return nothing
    all(isfinite, L.mu) && all(isfinite, V.mu) || return nothing
    F = Float64[L.Z * (rhoL / rhoV) - V.Z]
    for i in eachindex(x)
        push!(F, log(x[i]) + u[1] + L.mu[i] -
                 log(y[i]) - u[2] - V.mu[i])
    end
    all(isfinite, F) || return nothing
    return (F=F, rhoL=rhoL, rhoV=rhoV, y=y,
            L=L, V=V, cL=cL, cV=cV,
            PL=R * T * rhoL * L.Z, PV=R * T * rhoV * V.Z)
end

function _newton_coexistence(f, initial)
    u = copy(initial)
    value = f(u, true)
    value === nothing && return nothing
    for iteration in 1:120
        F = value.F
        error = maximum(abs.(F))
        error <= 2.0e-9 && return value
        n = length(u)
        J = zeros(n, n)
        h = 2.0e-5
        for j in 1:n
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            vp, vm = f(up, false), f(um, false)
            if vp !== nothing && vm !== nothing
                J[:, j] .= (vp.F .- vm.F) ./ (2.0 * h)
            elseif vp !== nothing
                J[:, j] .= (vp.F .- F) ./ h
            elseif vm !== nothing
                J[:, j] .= (F .- vm.F) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            J \ (-F)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]), abs(step[2]))
        n == 3 && (scale = max(scale, abs(step[3]) / 3.0))
        step ./= scale
        accepted = false
        alpha = 1.0
        for backtrack in 1:24
            candidate_u = u .+ alpha .* step
            candidate = f(candidate_u, true)
            if candidate !== nothing
                new_error = maximum(abs.(candidate.F))
                if new_error <= 2.0e-9 ||
                        new_error < error * (1.0 - 1.0e-4 * alpha)
                    u, value = candidate_u, candidate
                    accepted = true
                    break
                end
            end
            alpha /= 2.0
        end
        accepted || return nothing
    end
    return nothing
end

function _accept_coexistence(v)
    v === nothing && return false
    (v.PL > 0.0 && v.PV > 0.0 && isfinite(v.PL) && isfinite(v.PV)) ||
        return false
    P = (v.PL + v.PV) / 2.0
    abs(v.PL - v.PV) <= max(1.0e-4, P * 1.0e-7) || return false
    v.rhoL > v.rhoV * (1.0 + 1.0e-5) || return false
    _, dL = _pressure_derivative(v.cL, v.L.eta)
    _, dV = _pressure_derivative(v.cV, v.V.eta)
    (dL > 0.0 && dV > 0.0) || return false
    rootsL = _density_roots(v.cL, P)
    rootsV = _density_roots(v.cV, P)
    isempty(rootsL) && return false
    isempty(rootsV) && return false
    expectedL = last(rootsL) / v.cL.factor
    expectedV = first(rootsV) / v.cV.factor
    return abs(v.rhoL / expectedL - 1.0) < 2.0e-5 &&
           abs(v.rhoV / expectedV - 1.0) < 2.0e-5
end

function _bubble_result(v, x, T, masses)
    P = (v.PL + v.PV) / 2.0
    y = v.y ./ sum(v.y)
    return (P_Pa=P, T_K=T, x_liquid=copy(x), y_vapor=y,
            rho_liquid_mol_m3=v.rhoL, rho_vapor_mol_m3=v.rhoV,
            rho_liquid_mass_kg_m3=v.rhoL * sum(x .* masses) / 1000.0,
            rho_vapor_mass_kg_m3=v.rhoV * sum(y .* masses) / 1000.0,
            pressure_residual_liquid=(v.PL - P) / P,
            pressure_residual_vapor=(v.PV - P) / P,
            log_fugacity_residual=copy(v.F[2:end]),
            lnphi_liquid=v.L.mu .- log(v.L.Z),
            lnphi_vapor=v.V.mu .- log(v.V.Z),
            converged=true)
end

function _bubble_failure(T, x)
    return (P_Pa=NaN, T_K=T, x_liquid=copy(x),
            y_vapor=fill(NaN, length(x)),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false,
            message="No distinct stable vapor-liquid solution was found within the packing domain.")
end

# Pure saturation is also used for the endpoints of a binary bubble curve.
function _pure_saturation(T, p)
    x = [1.0]
    c = _physical_context(T, x, p)
    f = (u, guard) -> _coexistence(T, u, x, p; binary=false, guard=guard)
    for etaL in (0.4, 0.3, 0.5, 0.6), etaV in (0.003, 0.03, 0.1, 0.0001)
        initial = [log(etaL / c.factor), log(etaV / c.factor)]
        v = _newton_coexistence(f, initial)
        if _accept_coexistence(v)
            return v
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point by simultaneous pressure and chemical
potential equality. Pure endpoints are handled by a saturation calculation.
Success requires distinct positive phase densities, mechanically stable
outer roots, and small pressure and fugacity residuals. Failure returns
converged=false with NaN result fields; invalid inputs throw an exception.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    masses = _masses(molar_mass_g_mol, 2)
    cL = _physical_context(T, x, p)
    if x[1] == 0.0 || x[2] == 0.0
        i = x[1] == 0.0 ? 2 : 1
        pp = _Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
        v = _pure_saturation(T, pp)
        v === nothing && return _bubble_failure(T, x)
        P = (v.PL + v.PV) / 2.0
        return (P_Pa=P, T_K=T, x_liquid=copy(x), y_vapor=copy(x),
                rho_liquid_mol_m3=v.rhoL, rho_vapor_mol_m3=v.rhoV,
                rho_liquid_mass_kg_m3=v.rhoL * masses[i] / 1000.0,
                rho_vapor_mass_kg_m3=v.rhoV * masses[i] / 1000.0,
                pressure_residual_liquid=(v.PL - P) / P,
                pressure_residual_vapor=(v.PV - P) / P,
                log_fugacity_residual=copy(v.F[2:end]), converged=true)
    end
    # Generic volatility ordering is only an initialization heuristic.
    # Neither the equations nor acceptance tests depend on this ordering.
    cohesion = p.m .* p.epsilon
    direction = cohesion[2] >= cohesion[1] ? 1.0 : -1.0
    wx = _logit(x[1])
    vapor_seeds = (wx + 3.0 * direction, wx + 1.5 * direction,
                   wx + 4.5 * direction, wx, wx - 3.0 * direction)
    density_seeds = ((0.4, 0.003), (0.4, 0.02), (0.35, 0.08),
                     (0.5, 0.005), (0.3, 0.12), (0.55, 0.03),
                     (0.3, 0.001), (0.6, 0.1))
    f = (u, guard) -> _coexistence(T, u, x, p; binary=true, guard=guard)
    for w in vapor_seeds
        y1 = _logistic(w)
        0.0 < y1 < 1.0 || continue
        cV = _physical_context(T, [y1, 1.0 - y1], p)
        for (etaL, etaV) in density_seeds
            initial = [log(etaL / cL.factor), log(etaV / cV.factor), w]
            v = _newton_coexistence(f, initial)
            if _accept_coexistence(v)
                return _bubble_result(v, x, T, masses)
            end
        end
    end
    return _bubble_failure(T, x)
end

end # module TitanPCSAFT