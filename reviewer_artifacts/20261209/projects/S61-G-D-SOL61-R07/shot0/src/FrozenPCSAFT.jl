module FrozenPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const PI = Float64(pi)
const ANGSTROM_NUMBER_DENSITY = N_A * 1.0e-30
const ETA_MAX = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-12)

# Full precision coefficients from PERTPAR. The factors in B are applied
# exactly once, as in the supplied Fortran, yielding the Table 1 coefficients.
const _A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const _B = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690,
     2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114,
     3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162,
     -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230,
     5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698,
     -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685,
     -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675)
)

# Internal forward differentiation: scalar value, gradient, and Hessian.
# This differentiates the common energy expression; no numerical differences
# are used for thermodynamic properties or the bubble-point Jacobian.
struct _Jet
    v::Float64
    g::Vector{Float64}
    h::Matrix{Float64}
end

function _seed(v::Real, k::Int, n::Int)
    g = zeros(n)
    g[k] = 1.0
    return _Jet(Float64(v), g, zeros(n, n))
end

_constant(v::Real, n::Int) = _Jet(Float64(v), zeros(n), zeros(n, n))
_value(a::_Jet) = a.v
_value(a::Real) = Float64(a)

function _compose(a::_Jet, v::Real, d1::Real, d2::Real)
    return _Jet(Float64(v), d1 .* a.g,
                d1 .* a.h .+ d2 .* (a.g * transpose(a.g)))
end

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.g + b.g, a.h + b.h)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.g, a.h)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.g, -a.h)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

function Base.:*(a::_Jet, b::_Jet)
    h = b.v .* a.h .+ a.v .* b.h .+
        a.g * transpose(b.g) .+ b.g * transpose(a.g)
    return _Jet(a.v * b.v, b.v .* a.g .+ a.v .* b.g, h)
end

Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, b .* a.g, b .* a.h)
Base.:*(a::Real, b::_Jet) = b * a

function Base.inv(a::_Jet)
    v = inv(a.v)
    return _compose(a, v, -v^2, 2.0 * v^3)
end

Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _constant(1.0, length(a.g))
    n == 1 && return a
    return _compose(a, a.v^n, n * a.v^(n - 1),
                    n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _compose(a, v, v, v)
end

Base.log(a::_Jet) = _compose(a, log(a.v), inv(a.v), -inv(a.v)^2)
Base.log1p(a::_Jet) =
    _compose(a, log1p(a.v), inv(1.0 + a.v), -inv(1.0 + a.v)^2)

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v, name::String)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    z = try
        Float64(v)
    catch
        throw(ArgumentError("$name cannot be represented as Float64"))
    end
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _vector(v, name::String)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _inputs(T, x, m, sigma, epsilon, kij; masses=nothing)
    t = _positive(T, "T_K")
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component vectors must have matching lengths"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("energy parameters must be nonnegative"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ncomponents by ncomponents"))
    kk = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    maximum(abs.(kk - transpose(kk))) <= 1.0e-12 ||
        throw(ArgumentError("kij must be symmetric"))
    all(i -> abs(kk[i, i]) <= 1.0e-12, 1:n) ||
        throw(ArgumentError("kij must have a zero diagonal"))
    kk = 0.5 .* (kk + transpose(kk))
    for i in 1:n
        kk[i, i] = 0.0
    end

    mass = nothing
    if masses !== nothing
        mass = _vector(masses, "molar_mass_g_mol")
        length(mass) == n ||
            throw(ArgumentError("molar masses must match the component count"))
        all(v -> v > 0.0, mass) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    return t, xx, _Model(mm, ss, ee, kk), mass
end

# Works with either Float64 or differentiated temperature/compositions.
# Composition derivatives deliberately do not enforce sum(x) = 1 inside
# this function, as required by Appendix A's chemical-potential convention.
function _prepare(T, x, model::_Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]

    moments = [begin
        acc = 0.0
        for i in 1:n
            acc = acc + x[i] * model.m[i] * d[i]^power
        end
        (PI / 6.0) * acc
    end for power in 0:3]

    mbar = 0.0
    for i in 1:n
        mbar = mbar + x[i] * model.m[i]
    end
    q1 = 1.0 - 1.0 / mbar
    q2 = q1 * (1.0 - 2.0 / mbar)
    abar = [_A[i][1] + q1 * _A[i][2] + q2 * _A[i][3] for i in 1:7]
    bbar = [_B[i][1] + q1 * _B[i][2] + q2 * _B[i][3] for i in 1:7]

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * (model.sigma[i] + model.sigma[j])
        epsilonij = (1.0 - model.kij[i, j]) *
                    sqrt(model.epsilon[i] * model.epsilon[j])
        u = epsilonij / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        order1 = order1 + w * u
        order2 = order2 + w * u^2
    end

    # Moment ratios remove apparent divisions by density at eta = 0.
    hsA = 3.0 * moments[2] * moments[3] / (moments[1] * moments[4])
    hsB = moments[3]^3 / (moments[1] * moments[4]^2)
    q = [0.5 * d[i] * moments[3] / moments[4] for i in 1:n]
    return (x=x, m=model.m, d=d, mbar=mbar, b3=moments[4],
            hsA=hsA, hsB=hsB, q=q, abar=abar, bbar=bbar,
            order1=order1, order2=order2)
end

function _polynomial(coefficients, eta)
    v = 0.0
    for i in 7:-1:1
        v = v * eta + coefficients[i]
    end
    return v
end

# Reduced residual Helmholtz energy, Ares/(N*k*T).
function _energy(eta, p)
    s = 1.0 - eta
    ahs = p.hsA * eta / s + p.hsB * eta / s^2 +
          (p.hsB - 1.0) * log1p(-eta)
    chain = 0.0
    for i in eachindex(p.x)
        gii = 1.0 / s + 3.0 * p.q[i] * eta / s^2 +
              2.0 * (p.q[i] * eta)^2 / s^3
        chain = chain - p.x[i] * (p.m[i] - 1.0) * log(gii)
    end
    i1 = _polynomial(p.abar, eta)
    i2 = _polynomial(p.bbar, eta)
    ref1 = (8.0 * eta - 2.0 * eta^2) / s^4
    ref2 = (20.0 * eta - 27.0 * eta^2 +
            12.0 * eta^3 - 2.0 * eta^4) / (s * (2.0 - eta))^2
    # Corrected equation A.11: the whole expression is inverted.
    c1 = 1.0 / (1.0 + p.mbar * ref1 + (1.0 - p.mbar) * ref2)
    rho_A = eta / p.b3
    dispersion = -PI * rho_A *
                 (2.0 * i1 * p.order1 + p.mbar * c1 * i2 * p.order2)
    return p.mbar * ahs + chain + dispersion
end

function _eta_info(T::Float64, p, eta::Float64)
    a = _energy(_seed(eta, 1, 1), p)
    Z = 1.0 + eta * a.g[1]
    scale = K_B * T * 1.0e30 / p.b3
    P = scale * eta * Z
    dp = scale * (1.0 + 2.0 * eta * a.g[1] + eta^2 * a.h[1, 1])
    return (eta=eta, rho_A=eta / p.b3, P=P, Z=Z, a=a.v, dp=dp)
end

function _turn(T, p, lo, hi, dlo)
    for iteration in 1:85
        mid = 0.5 * (lo + hi)
        (mid == lo || mid == hi) && return mid
        dm = _eta_info(T, p, mid).dp
        isfinite(dm) || error("Non-finite pressure derivative while locating a spinodal")
        dm == 0.0 && return mid
        if signbit(dm) == signbit(dlo)
            lo = mid
            dlo = dm
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

# Locate monotonic portions of the isotherm. Roots are subsequently solved
# within these portions instead of taking unrestricted density Newton steps.
function _curve(T::Float64, x, model::_Model)
    p = _prepare(T, x, model)
    isfinite(p.b3) && p.b3 > 0.0 ||
        error("Parameters exceed the numerical range of the density calculation")
    grid = vcat(0.0,
                exp.(collect(range(log(1.0e-14), log(0.02); length=96))),
                collect(range(0.02, ETA_MAX; length=769)))
    sort!(unique!(grid))
    turns = Float64[]
    maxima = Float64[]
    minima = Float64[]
    prev_eta = grid[1]
    prev_d = _eta_info(T, p, prev_eta).dp
    isfinite(prev_d) || error("Non-finite pressure derivative")
    for eta in grid[2:end]
        di = _eta_info(T, p, eta).dp
        isfinite(di) || error("Non-finite pressure derivative")
        if signbit(di) != signbit(prev_d)
            sp = _turn(T, p, prev_eta, eta, prev_d)
            if isempty(turns) || abs(sp - turns[end]) > 1.0e-12
                push!(turns, sp)
                ps = _eta_info(T, p, sp).P
                if prev_d > 0.0
                    push!(maxima, ps)
                else
                    push!(minima, ps)
                end
            end
        end
        prev_eta = eta
        prev_d = di
    end
    bounds = vcat(0.0, turns, ETA_MAX)
    pressures = [_eta_info(T, p, e).P for e in bounds]
    all(isfinite, pressures) || error("Non-finite isotherm pressure")
    return (T=T, prep=p, bounds=bounds, P_bounds=pressures,
            maxima=maxima, minima=minima)
end

function _root_eta(c, P, lo, hi, pl, ph)
    fl = pl - P
    fh = ph - P
    fl == 0.0 && return _eta_info(c.T, c.prep, lo)
    fh == 0.0 && return _eta_info(c.T, c.prep, hi)
    signbit(fl) == signbit(fh) && return nothing

    eta = lo + (hi - lo) * (P - pl) / (ph - pl)
    if !isfinite(eta) || !(lo < eta < hi)
        eta = 0.5 * (lo + hi)
    end
    scale = K_B * c.T * 1.0e30 / c.prep.b3
    for iteration in 1:140
        q = _eta_info(c.T, c.prep, eta)
        all(isfinite, (q.P, q.Z, q.a, q.dp)) || return nothing
        f = q.P - P
        # Account for cancellation in the pressure of a dense, low-pressure
        # liquid, while retaining relative accuracy in dilute phases.
        tol = max(1.0e-10 * P, 32.0 * eps(Float64) * scale * eta)
        abs(f) <= tol && return q

        if signbit(f) == signbit(fl)
            lo = eta
            fl = f
        else
            hi = eta
            fh = f
        end
        next_eta = eta - f / q.dp
        if !isfinite(next_eta) || !(lo < next_eta < hi) ||
           iteration % 8 == 0
            next_eta = 0.5 * (lo + hi)
        end
        if next_eta == eta
            next_eta = 0.5 * (lo + hi)
        end
        (next_eta == lo || next_eta == hi) && return nothing
        eta = next_eta
    end
    return nothing
end

function _roots(c, P)
    roots = NamedTuple[]
    for i in 1:(length(c.bounds) - 1)
        lo = c.bounds[i]
        hi = c.bounds[i + 1]
        pl = c.P_bounds[i]
        ph = c.P_bounds[i + 1]
        min(pl, ph) <= P <= max(pl, ph) || continue
        q = _root_eta(c, P, lo, hi, pl, ph)
        q === nothing && continue
        q.eta > 0.0 && q.Z > 0.0 && q.P > 0.0 && q.dp > 0.0 || continue
        if all(r -> abs(q.eta - r.eta) >
                    1.0e-10 * max(q.eta, r.eta, 1.0e-20), roots)
            push!(roots, q)
        end
    end
    sort!(roots; by=q -> q.eta)
    return roots
end

_greduced(q) = q.a + q.Z - 1.0 - log(q.Z)

# Differentiation coordinates: T, molecular density in A^-3, then all
# unconstrained mole fractions. Temperature derivatives therefore hold
# molecular/molar density fixed, rather than holding packing fraction fixed.
function _thermo(T::Float64, rho_A::Float64, x, model::_Model; masses=nothing)
    n = length(x)
    nd = n + 2
    tj = _seed(T, 1, nd)
    rj = _seed(rho_A, 2, nd)
    xj = [_seed(x[i], i + 2, nd) for i in 1:n]
    p = _prepare(tj, xj, model)
    a = _energy(rj * p.b3, p)
    all(isfinite, a.g) && all(isfinite, a.h) && isfinite(a.v) ||
        throw(DomainError(rho_A, "Non-finite Helmholtz energy derivatives"))
    Z = 1.0 + rho_A * a.g[2]
    isfinite(Z) && Z > 0.0 ||
        throw(DomainError(Z, "Fugacity requires positive compressibility"))
    pref = K_B * T * 1.0e30
    pressure = pref * rho_A * Z
    logZ = log(Z)
    projection = 0.0
    for i in 1:n
        projection += x[i] * a.g[i + 2]
    end
    lnphi = [a.v + Z - 1.0 + a.g[i + 2] - projection - logZ
             for i in 1:n]
    all(isfinite, lnphi) ||
        throw(DomainError(rho_A, "Non-finite fugacity coefficients"))

    RT = R * T
    Ares = RT * a.v
    Hres = RT * (-T * a.g[1] + Z - 1.0)
    Sres = R * (-T * a.g[1] - a.v)
    SresTP = Sres + R * logZ
    Gres = RT * (a.v + Z - 1.0 - logZ)
    rho_mol = rho_A / ANGSTROM_NUMBER_DENSITY
    rho_mass = masses === nothing ? NaN : rho_mol * dot(x, masses) * 1.0e-3
    eta = rho_A * _value(p.b3)
    all(isfinite, (pressure, Ares, Hres, Sres, SresTP, Gres, rho_mol)) ||
        throw(DomainError(rho_A, "Non-finite thermodynamic properties"))

    Zrho = a.g[2] + rho_A * a.h[2, 2]
    P_rho = pref * (Z + rho_A * Zrho)
    P_x = [pref * rho_A^2 * a.h[2, k + 2] for k in 1:n]
    projected_rho = sum(x[j] * a.h[j + 2, 2] for j in 1:n)
    phi_rho = [a.g[2] + (1.0 - 1.0 / Z) * Zrho +
               a.h[i + 2, 2] - projected_rho for i in 1:n]
    phi_x = zeros(n, n)
    for k in 1:n
        projected_x = sum(x[j] * a.h[j + 2, k + 2] for j in 1:n)
        for i in 1:n
            phi_x[i, k] = (1.0 - 1.0 / Z) * rho_A * a.h[2, k + 2] +
                          a.h[i + 2, k + 2] - projected_x
        end
    end
    b3_x = [(PI / 6.0) * model.m[i] * _value(p.d[i])^3 for i in 1:n]
    state = (rho_mol_m3=rho_mol, rho_mass_kg_m3=rho_mass,
             P_Pa=pressure, Z=Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
             Sres_J_mol_K=Sres, Sres_TP_J_mol_K=SresTP,
             Gres_J_mol=Gres, lnphi=lnphi, eta=eta, converged=true)
    return (state=state, rho_A=rho_A, P_rho=P_rho, P_x=P_x,
            phi_rho=phi_rho, phi_x=phi_x, b3=_value(p.b3), b3_x=b3_x)
end

function _state_failure(n, phase, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), eta=NaN, phase=phase,
            converged=false, message=message)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is
"stable", "vapor", or "liquid". Required entropy uses the fixed-density
ideal-gas reference of the frozen public table. `Sres_TP_J_mol_K`
also supplies the pressure-reference residual entropy of Appendix A.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model, masses = _inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                                  masses=molar_mass_g_mol)
    P = _positive(P_Pa, "P_Pa")
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _curve(T, xx, model)
    roots = _roots(c, P)
    isempty(roots) &&
        return _state_failure(length(xx), ph,
                              "No converged mechanically stable pressure root")
    q = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    else
        best = 1
        bestg = _greduced(roots[1])
        for i in 2:length(roots)
            gi = _greduced(roots[i])
            if gi < bestg
                best = i
                bestg = gi
            end
        end
        roots[best]
    end
    d = _thermo(T, q.rho_A, xx, model; masses=masses)
    return merge(d.state, (phase=ph, message="Converged pressure root"))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate pressure and residual Helmholtz energy at a specified molar
density. Zero density is supported as the exact ideal-gas limit.
A fixed-density evaluation may represent an unstable homogeneous state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model, _ = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    p = _prepare(T, xx, model)
    eta = rho * ANGSTROM_NUMBER_DENSITY * p.b3
    isfinite(eta) && 0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "Density exceeds the physical packing range"))
    q = _eta_info(T, p, eta)
    ar = R * T * q.a
    ok = all(isfinite, (q.P, q.Z, ar))
    return (P_Pa=q.P, Z=q.Z, Ares_J_mol=ar, eta=eta,
            converged=ok,
            message=ok ? "Evaluated fixed-density state" : "Non-finite EOS result")
end

function _bubble_failure(x, message)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _gdiff(c, P)
    r = _roots(c, P)
    length(r) >= 2 || return nothing
    v, l = r[1], r[end]
    l.eta > v.eta * (1.0 + 1.0e-6) || return nothing
    f = _greduced(l) - _greduced(v)
    isfinite(f) || return nothing
    return (P=P, f=f, liquid=l, vapor=v)
end

# Pure saturation is also used for exact binary composition endpoints.
function _pure_saturation(T, model, i)
    sub = _Model([model.m[i]], [model.sigma[i]], [model.epsilon[i]],
                 zeros(1, 1))
    c = _curve(T, [1.0], sub)
    isempty(c.maxima) && return nothing
    isempty(c.minima) && return nothing
    pmax = maximum(c.maxima)
    pmin = minimum(c.minima)
    isfinite(pmax) && pmax > 0.0 && pmin < pmax || return nothing
    upper = pmax * (1.0 - 1.0e-8)
    pressures = if pmin > 0.0
        lower = pmin * (1.0 + 1.0e-8)
        lower < upper || return nothing
        exp.(collect(range(log(lower), log(upper); length=81)))
    else
        [upper * exp(-2.0 * k) for k in 0:350]
    end

    previous = nothing
    left = nothing
    right = nothing
    for P in pressures
        isfinite(P) && P > 0.0 || continue
        q = _gdiff(c, P)
        q === nothing && continue
        abs(q.f) <= 1.0e-9 && return q
        if previous !== nothing && signbit(q.f) != signbit(previous.f)
            left, right = previous.P < q.P ? (previous, q) : (q, previous)
            break
        end
        previous = q
    end
    left === nothing && return nothing
    for iteration in 1:110
        P = exp(0.5 * (log(left.P) + log(right.P)))
        q = _gdiff(c, P)
        q === nothing && return nothing
        abs(q.f) <= 1.0e-9 && return q
        if signbit(q.f) == signbit(left.f)
            left = q
        else
            right = q
        end
        (P == left.P && P == right.P) && return nothing
    end
    return nothing
end

function _binary_y(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _logsumexp(a, b)
    v = max(a, b)
    return v + log(exp(a - v) + exp(b - v))
end

# Unknowns are log(eta_liquid), log(eta_vapor), and log(y1/y2).
# Packing fraction distinguishes the phases even for large size asymmetry,
# where the liquid's molecular density need not exceed the vapor's.
function _bubble_eval(T, x, model, u)
    all(isfinite, u) || return nothing
    -700.0 <= u[1] <= log(ETA_MAX) || return nothing
    -700.0 <= u[2] <= log(ETA_MAX) || return nothing
    abs(u[3]) <= 700.0 || return nothing
    etaL, etaV = exp(u[1]), exp(u[2])
    etaL > etaV * (1.0 + 1.0e-8) || return nothing
    y = _binary_y(u[3])
    all(v -> v > 0.0, y) || return nothing
    pL = _prepare(T, x, model)
    pV = _prepare(T, y, model)
    L, V = try
        (_thermo(T, etaL / pL.b3, x, model),
         _thermo(T, etaV / pV.b3, y, model))
    catch err
        if err isa DomainError || err isa OverflowError
            return nothing
        end
        rethrow()
    end
    L.P_rho > 0.0 && V.P_rho > 0.0 || return nothing
    PL, PV = L.state.P_Pa, V.state.P_Pa
    PL > 0.0 && PV > 0.0 || return nothing
    r = [log(PL) - log(PV),
         log(x[1]) + L.state.lnphi[1] - log(y[1]) - V.state.lnphi[1],
         log(x[2]) + L.state.lnphi[2] - log(y[2]) - V.state.lnphi[2]]

    # y changes both unconstrained composition and density when etaV
    # is held fixed. These chain-rule terms are essential.
    drho_dy = -V.rho_A * (V.b3_x[1] - V.b3_x[2]) / V.b3
    dp_dy = V.P_x[1] - V.P_x[2] + V.P_rho * drho_dy
    dphi_dy = [V.phi_x[i, 1] - V.phi_x[i, 2] +
               V.phi_rho[i] * drho_dy for i in 1:2]
    dy_dw = y[1] * y[2]
    J = zeros(3, 3)
    J[1, 1] = L.P_rho * L.rho_A / PL
    J[1, 2] = -V.P_rho * V.rho_A / PV
    J[1, 3] = -dp_dy * dy_dw / PV
    for i in 1:2
        J[i + 1, 1] = L.phi_rho[i] * L.rho_A
        J[i + 1, 2] = -V.phi_rho[i] * V.rho_A
    end
    J[2, 3] = -y[2] - dphi_dy[1] * dy_dw
    J[3, 3] = y[1] - dphi_dy[2] * dy_dw
    all(isfinite, r) && all(isfinite, J) || return nothing
    return (r=r, J=J, L=L, V=V, y=y, etaL=etaL, etaV=etaV)
end

function _linear_step(J, r)
    d = try
        J \ r
    catch
        nothing
    end
    d !== nothing && all(isfinite, d) && return d
    jt = transpose(J)
    for lambda in (1.0e-8, 1.0e-5, 1.0e-2)
        d = try
            (jt * J + lambda * Matrix{Float64}(I, 3, 3)) \ (jt * r)
        catch
            nothing
        end
        d !== nothing && all(isfinite, d) && return d
    end
    return nothing
end

function _solve_bubble(T, x, model, u0)
    u = copy(u0)
    e = _bubble_eval(T, x, model, u)
    e === nothing && return nothing
    for iteration in 1:110
        residual = maximum(abs.(e.r))
        if residual <= 1.0e-9 && e.etaL > e.etaV * (1.0 + 1.0e-6)
            return (P_Pa=0.5 * (e.L.state.P_Pa + e.V.state.P_Pa),
                    y_vapor=copy(e.y),
                    rho_liquid_mol_m3=e.L.state.rho_mol_m3,
                    rho_vapor_mol_m3=e.V.state.rho_mol_m3,
                    converged=true, iterations=iteration,
                    residual=residual, message="Converged distinct bubble point")
        end
        step = _linear_step(e.J, e.r)
        step === nothing && return nothing
        mag = maximum(abs.(step))
        mag > 3.0 && (step .*= 3.0 / mag)
        accepted = false
        alpha = 1.0
        for backtrack in 1:28
            trial = u - alpha .* step
            candidate = _bubble_eval(T, x, model, trial)
            if candidate !== nothing
                nr = maximum(abs.(candidate.r))
                if nr < residual * (1.0 - 1.0e-4 * alpha) ||
                   nr <= 1.0e-9
                    u = trial
                    e = candidate
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point by equal pressure and equal component
fugacities. Pure inputs and exact binary endpoints use a saturation solve.
A degenerate homogeneous solution is rejected.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model, _ = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                            masses=molar_mass_g_mol)
    if length(x) == 1 || count(v -> v > 0.0, x) == 1
        i = findfirst(v -> v > 0.0, x)
        q = _pure_saturation(T, model, i)
        q === nothing &&
            return _bubble_failure(x, "No converged distinct pure saturation state")
        return (P_Pa=q.P, y_vapor=copy(x),
                rho_liquid_mol_m3=q.liquid.rho_A / ANGSTROM_NUMBER_DENSITY,
                rho_vapor_mol_m3=q.vapor.rho_A / ANGSTROM_NUMBER_DENSITY,
                converged=true, residual=abs(q.f),
                message="Converged pure saturation endpoint")
    end

    cL = _curve(T, x, model)
    logscale = log(K_B * T * 1.0e30 / cL.prep.b3)
    rough = logscale + _logsumexp(
        log(x[1]) - 2.0 - 4.0 * model.m[1] * model.epsilon[1] / T,
        log(x[2]) - 2.0 - 4.0 * model.m[2] * model.epsilon[2] / T)
    logs = [rough + offset for offset in
            (0.0, -2.0, 2.0, -6.0, 6.0, -12.0, 12.0, -24.0, 24.0)]
    append!(logs, [logscale + offset for offset in (-8.0, -4.0, -2.0, 0.0, 2.0)])
    for pv in cL.minima
        pv > 0.0 && push!(logs, log(pv) + 0.1)
    end
    for pv in cL.maxima
        pv > 0.0 && push!(logs, log(pv) - 0.1)
    end
    logs = unique(clamp.(logs, -690.0, 690.0))

    for lp in logs
        P = exp(lp)
        lr = _roots(cL, P)
        isempty(lr) && continue
        l = lr[end]
        ld = try
            _thermo(T, l.rho_A, x, model)
        catch err
            if err isa DomainError || err isa OverflowError
                continue
            end
            rethrow()
        end
        wideal = log(x[1]) + ld.state.lnphi[1] -
                 log(x[2]) - ld.state.lnphi[2]
        yideal = _binary_y(clamp(wideal, -36.0, 36.0))
        guesses = (yideal, copy(x), [0.99, 0.01], [0.01, 0.99])
        for y in guesses
            cV = _curve(T, y, model)
            vr = _roots(cV, P)
            isempty(vr) && continue
            v = vr[1]
            l.eta > v.eta * (1.0 + 1.0e-6) || continue
            u0 = [log(l.eta), log(v.eta), log(y[1]) - log(y[2])]
            answer = _solve_bubble(T, x, model, u0)
            answer === nothing || return answer
        end
    end
    return _bubble_failure(x,
        "No distinct mechanically stable bubble point converged from the available starts")
end

end