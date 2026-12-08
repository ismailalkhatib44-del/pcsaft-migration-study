module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_SCALE = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1; index 1 represents power zero.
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

# Small first-order forward differentiation type. All thermodynamic
# temperature and composition derivatives are differentiated from ares.
struct Jet <: Number
    v::Float64
    d::Vector{Float64}
end

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d .+ b.d)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, copy(a.d))
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, .-a.d)
Base.:-(a::Jet, b::Jet) = Jet(a.v - b.v, a.d .- b.d)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, copy(a.d))
Base.:-(a::Real, b::Jet) = Jet(a - b.v, .-b.d)
Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v, a.d .* b.v .+ b.d .* a.v)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d .* b)
Base.:*(a::Real, b::Jet) = b * a
Base.:/(a::Jet, b::Jet) =
    Jet(a.v / b.v, (a.d .- (a.v / b.v) .* b.d) ./ b.v)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d ./ b)
Base.:/(a::Real, b::Jet) =
    Jet(a / b.v, b.d .* (-a / (b.v * b.v)))
function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0, zeros(length(a.d)))
    Jet(a.v^n, a.d .* (n * a.v^(n - 1)))
end
function Base.exp(a::Jet)
    v = exp(a.v)
    Jet(v, a.d .* v)
end
Base.log(a::Jet) = Jet(log(a.v), a.d ./ a.v)
Base.log1p(a::Jet) = Jet(log1p(a.v), a.d ./ (1.0 + a.v))

_value(a::Real) = Float64(a)
_value(a::Jet) = a.v

function _seed(v, n, index)
    d = zeros(n)
    d[index] = 1.0
    Jet(Float64(v), d)
end

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    w = Float64(v)
    isfinite(w) && w > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    w
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    w = Float64.(v)
    all(isfinite, w) ||
        throw(ArgumentError("$name must contain finite numbers"))
    w
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "T_K")
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(t -> t >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    isapprox(sx, 1.0; atol=1.0e-8, rtol=1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    all(length(v) == n for v in (mm, ss, ee)) ||
        throw(ArgumentError("all parameter vectors must match x"))
    all(t -> t > 0.0, mm) &&
        all(t -> t > 0.0, ss) &&
        all(t -> t > 0.0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    temperature, xx, Model(mm, ss, ee, kk)
end

function _masses(v, n)
    w = _vector(v, "molar_mass_g_mol")
    length(w) == n ||
        throw(ArgumentError("molar masses must match x"))
    all(t -> t > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    w
end

# Quantities independent of density. T and x may be Jets.
function _prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T)) for i in 1:n]
    mb = 0.0
    h1 = 0.0
    h2 = 0.0
    h3 = 0.0
    for i in 1:n
        w = x[i] * model.m[i]
        mb += w
        h1 += w * d[i]
        h2 += w * d[i]^2
        h3 += w * d[i]^3
    end
    c0 = (pi / 6.0) * mb
    c1 = (pi / 6.0) * h1
    c2 = (pi / 6.0) * h2
    c3 = (pi / 6.0) * h3
    q = c1 * c2 / (c0 * c3)
    r = c2^3 / (c0 * c3^2)

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (model.sigma[i] + model.sigma[j]) / 2.0
        eij = (sqrt(model.epsilon[i]) * sqrt(model.epsilon[j])) *
              (1.0 - model.kij[i, j]) / T
        w = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        s1 += w * eij
        s2 += w * eij^2
    end
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    a = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    b = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    (; x, m=model.m, d, mb, c0, c1, c2, c3, q, r, s1, s2, a, b)
end

function _polynomials(c, eta)
    integral = c[7]
    weighted = 7.0 * c[7]
    for k in 6:-1:1
        integral = integral * eta + c[k]
        weighted = weighted * eta + k * c[k]
    end
    integral, weighted
end

# A.3-A.31. The hard-sphere free energy is algebraically rearranged
# using density-independent moment ratios, so eta=0 is nonsingular.
function _eos(eta, p)
    u = 1.0 - eta
    z2 = eta * p.c2 / p.c3
    number_density = eta / p.c3
    ahs = 3.0 * p.q * eta / u +
          p.r * eta / u^2 + (p.r - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * p.q * eta / u^2 +
          p.r * eta^2 * (3.0 - eta) / u^3

    bonds = 0.0
    chain_z = 0.0
    for i in eachindex(p.x)
        h = p.d[i] / 2.0
        g = 1.0 / u + h * 3.0 * z2 / u^2 +
            h^2 * 2.0 * z2^2 / u^3
        rhog = eta / u^2 +
               h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
               h^2 * (4.0 * z2^2 / u^3 +
                       6.0 * z2^2 * eta / u^4)
        weight = p.x[i] * (p.m[i] - 1.0)
        bonds += weight * log(g)
        chain_z += weight * rhog / g
    end
    ahc = p.mb * ahs - bonds
    zhc = p.mb * zhs - chain_z

    i1, j1 = _polynomials(p.a, eta)
    i2, j2 = _polynomials(p.b, eta)
    f = (8.0 * eta - 2.0 * eta^2) / u^4
    g = (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) / (u * (2.0 - eta))^2
    c1 = 1.0 / (1.0 + p.mb * f + (1.0 - p.mb) * g)
    fp = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    gp = (2.0 * eta^3 + 12.0 * eta^2 -
          48.0 * eta + 40.0) / (u * (2.0 - eta))^3
    c2 = -c1^2 * (p.mb * fp + (1.0 - p.mb) * gp)

    adisp = -2.0 * pi * number_density * i1 * p.s1 -
            pi * number_density * p.mb * c1 * i2 * p.s2
    zdisp = -2.0 * pi * number_density * j1 * p.s1 -
            pi * number_density * p.mb *
            (c1 * j2 + c2 * eta * i2) * p.s2
    (; a=ahc + adisp, Z=1.0 + zhc + zdisp, ahc, adisp)
end

_rho(eta, p) = eta / (NUMBER_SCALE * p.c3)
_pressure(eta, p, T) = _rho(eta, p) * R * T * _eos(eta, p).Z

# Derivative of eta*Z; its sign is the sign of dP/drho.
function _slope(eta, p)
    e = Jet(Float64(eta), [1.0])
    z = _eos(e, p).Z
    (e * z).d[1]
end

function _bisect(f, a, b; ftol=1.0e-12, xtol=0.0)
    fa = f(a)
    fb = f(b)
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("internal root interval does not bracket a root"))
    for iteration in 1:120
        c = a + (b - a) / 2.0
        (c == a || c == b) && return c
        fc = f(c)
        abs(fc) <= ftol && return c
        b - a <= xtol && return c
        if signbit(fc) == signbit(fa)
            a, fa = c, fc
        else
            b, fb = c, fc
        end
    end
    a + (b - a) / 2.0
end

function _minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for iteration in 1:55
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    fc < fd ? (c, fc) : (d, fd)
end

function _deduplicate(v; tolerance=1.0e-11)
    sort!(v)
    out = Float64[]
    for e in v
        if isempty(out) || abs(e - out[end]) > tolerance
            push!(out, e)
        end
    end
    out
end

# Locate pressure extrema before solving pressure. The local minimum
# refinement also detects a narrow negative-slope region near criticality.
function _stationary(p)
    grid = sort!(unique(vcat(
        [0.0],
        10.0 .^ collect(range(-14.0, -2.0; length=65)),
        collect(range(0.01, ETA_LIMIT; length=601)))))
    dp = [_slope(e, p) for e in grid]
    all(isfinite, dp) ||
        throw(ErrorException("nonfinite EOS derivative during density search"))
    roots = Float64[]
    f = e -> _slope(e, p)
    for i in 1:(length(grid) - 1)
        if dp[i] == 0.0
            push!(roots, grid[i])
        elseif signbit(dp[i]) != signbit(dp[i + 1])
            push!(roots, _bisect(f, grid[i], grid[i + 1];
                                ftol=1.0e-12, xtol=1.0e-13))
        end
    end
    for i in 2:(length(grid) - 1)
        if dp[i] > 0.0 && dp[i] < dp[i - 1] && dp[i] < dp[i + 1]
            e, de = _minimum(f, grid[i - 1], grid[i + 1])
            if de < 0.0
                if dp[i - 1] > 0.0
                    push!(roots, _bisect(f, grid[i - 1], e;
                                        ftol=1.0e-12, xtol=1.0e-13))
                end
                if dp[i + 1] > 0.0
                    push!(roots, _bisect(f, e, grid[i + 1];
                                        ftol=1.0e-12, xtol=1.0e-13))
                end
            end
        end
    end
    _deduplicate(roots)
end

function _density_roots(p, T, P; extrema=nothing)
    extrema === nothing && (extrema = _stationary(p))
    bounds = vcat([0.0], extrema, [ETA_LIMIT])
    roots = Float64[]
    f = e -> _pressure(e, p, T) - P
    tol = max(1.0e-8, 1.0e-11 * P)
    for i in 1:(length(bounds) - 1)
        a, b = bounds[i], bounds[i + 1]
        fa, fb = f(a), f(b)
        if !isfinite(fa) || !isfinite(fb)
            continue
        end
        if abs(fa) <= tol && a > 0.0
            push!(roots, a)
        end
        if signbit(fa) != signbit(fb)
            push!(roots, _bisect(f, a, b; ftol=tol))
        end
        if abs(fb) <= tol
            push!(roots, b)
        end
    end
    roots = _deduplicate(roots; tolerance=1.0e-12)
    filter(e -> e > 0.0 &&
                _slope(e, p) >= -1.0e-8 &&
                abs(f(e)) <= max(1.0e-6, 1.0e-8 * P), roots)
end

function _select_root(roots, p, phase)
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    gibbs = [begin
        s = _eos(e, p)
        s.a + s.Z - 1.0 - log(s.Z)
    end for e in roots]
    roots[argmin(gibbs)]
end

function _thermodynamics(T, rho, x, model)
    n = length(x)
    tj = _seed(T, n + 1, 1)
    xj = [_seed(x[i], n + 1, i + 1) for i in 1:n]
    p = _prepare(tj, xj, model)
    s = _eos(rho * NUMBER_SCALE * p.c3, p)
    a = s.a.v
    Z = s.Z.v
    aT = s.a.d[1]
    ax = s.a.d[2:end]
    correction = dot(x, ax)
    mu = [a + Z - 1.0 + ax[i] - correction for i in 1:n]
    (; a, Z, aT, mu)
end

function _failed_state(n, message)
    (; rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
       Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
       Ures_J_mol=NaN, Sres_TP_J_mol_K=NaN, Gres_TP_J_mol=NaN,
       lnphi=fill(NaN, n), phi=fill(NaN, n),
       converged=false, message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified molar density. Zero density returns
the ideal-gas limit. Positive densities must lie below close packing.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    p = _prepare(T, xx, model)
    eta = rho * NUMBER_SCALE * p.c3
    eta < ETA_MAX ||
        throw(DomainError(eta, "density is at or above segment close packing"))
    s = _eos(eta, p)
    P = rho * R * T * s.Z
    A = R * T * s.a
    ok = all(isfinite, (P, s.Z, A))
    (; P_Pa=P, Z=s.Z, Ares_J_mol=A, converged=ok, eta)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find mechanically stable density roots. `vapor` selects the lowest root,
`liquid` the highest, and `stable` the lowest Gibbs energy at fixed composition.

Sres_J_mol_K uses the fixed-temperature/density ideal-gas reference of the
supplied public table. Sres_TP_J_mol_K uses the temperature/pressure reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "P_Pa")
    Mw = _masses(molar_mass_g_mol, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _prepare(T, xx, model)
    roots = _density_roots(p, T, P)
    isempty(roots) &&
        return _failed_state(length(xx), "no mechanically stable density root")
    eta = _select_root(roots, p, phase)
    rho = _rho(eta, p)
    s = _thermodynamics(T, rho, xx, model)
    if !all(isfinite, (s.a, s.Z, s.aT)) || s.Z <= 0.0 ||
       !all(isfinite, s.mu)
        return _failed_state(length(xx), "nonfinite thermodynamic result")
    end
    A = R * T * s.a
    U = -R * T^2 * s.aT
    H = U + R * T * (s.Z - 1.0)
    Sv = R * (-T * s.aT - s.a)
    Sp = Sv + R * log(s.Z)
    Gp = R * T * (s.a + s.Z - 1.0 - log(s.Z))
    lnphi = s.mu .- log(s.Z)
    phi = exp.(lnphi)
    pres = (rho * R * T * s.Z - P) / P
    ok = abs(pres) <= 1.0e-8 &&
         all(isfinite, (rho, A, U, H, Sv, Sp, Gp)) &&
         all(isfinite, phi)
    (; rho_mol_m3=rho, rho_kg_m3=rho * dot(xx, Mw) / 1000.0,
       Z=s.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
       Ures_J_mol=U, Sres_TP_J_mol_K=Sp, Gres_TP_J_mol=Gp,
       phi, lnphi, converged=ok, pressure_residual=pres,
       eta, density_root_count=length(roots))
end

# Chemical potentials at fixed density. A normalized binary directional
# derivative is equivalent to the projected unconstrained derivatives in A.33.
function _chemical(T, rho, x, model)
    if length(x) == 1
        p = _prepare(T, x, model)
        s = _eos(rho * NUMBER_SCALE * p.c3, p)
        return (; a=s.a, Z=s.Z, mu=[s.a + s.Z - 1.0])
    end
    xj = [Jet(x[1], [1.0]), Jet(x[2], [-1.0])]
    p = _prepare(T, xj, model)
    s = _eos(rho * NUMBER_SCALE * p.c3, p)
    a, Z = s.a.v, s.Z.v
    da = s.a.d[1]
    mu = [a + Z - 1.0 + x[2] * da,
          a + Z - 1.0 - x[1] * da]
    (; a, Z, mu)
end

function _logistic(q)
    if q >= 0.0
        1.0 / (1.0 + exp(-q))
    else
        e = exp(q)
        e / (1.0 + e)
    end
end

_logit(x) = log(x) - log1p(-x)

# Unknowns are log(eta_L), log(eta_V), and, for a binary, logit(y1).
# Chemical potentials include ideal mixing and log density. This form
# remains defined during iterations with negative trial pressure.
function _bubble_eval(q, T, x, model, pL)
    all(isfinite, q) || return nothing
    lower = log(1.0e-16)
    upper = log(ETA_LIMIT)
    lower < q[1] < upper && lower < q[2] < upper || return nothing
    etaL, etaV = exp(q[1]), exp(q[2])
    if length(x) == 2
        y1 = _logistic(q[3])
        0.0 < y1 < 1.0 || return nothing
        y = [y1, 1.0 - y1]
    else
        y = [1.0]
    end
    pV = _prepare(T, y, model)
    rhoL, rhoV = _rho(etaL, pL), _rho(etaV, pV)
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    L = _chemical(T, rhoL, x, model)
    V = _chemical(T, rhoV, y, model)
    PL, PV = rhoL * R * T * L.Z, rhoV * R * T * V.Z
    residual = Float64[10.0 * (PL - PV) / (R * T * rhoL)]
    for i in eachindex(x)
        push!(residual, log(x[i]) - log(y[i]) +
                        log(rhoL / rhoV) + L.mu[i] - V.mu[i])
    end
    all(isfinite, residual) || return nothing
    data = (; PL, PV, rhoL, rhoV, etaL, etaV, y)
    (; residual, data)
end

function _bubble_acceptable(ev, T, x, model, pL)
    d = ev.data
    d.PL > 0.0 && d.PV > 0.0 || return false
    gap = log(d.rhoL / d.rhoV)
    gap > 1.0e-5 || return false
    maximum(abs.(ev.residual)) <= 1.0e-9 * min(1.0, gap) || return false
    P = (d.PL + d.PV) / 2.0
    abs(d.PL - d.PV) <= max(1.0e-5, 1.0e-7 * P) || return false
    pV = _prepare(T, d.y, model)
    _slope(d.etaL, pL) > 0.0 && _slope(d.etaV, pV) > 0.0 || return false

    # Check branch identities after convergence, not during Newton steps.
    rootsL = _density_roots(pL, T, P)
    rootsV = _density_roots(pV, T, P)
    isempty(rootsL) || isempty(rootsV) && return false
    if isempty(rootsL) || isempty(rootsV)
        return false
    end
    abs(_rho(last(rootsL), pL) / d.rhoL - 1.0) < 1.0e-5 &&
        abs(_rho(first(rootsV), pV) / d.rhoV - 1.0) < 1.0e-5
end

function _newton_bubble(q0, T, x, model, pL)
    q = copy(q0)
    ev = _bubble_eval(q, T, x, model, pL)
    ev === nothing && return nothing
    n = length(q)
    for iteration in 1:100
        if maximum(abs.(ev.residual)) < 1.0e-8 &&
           _bubble_acceptable(ev, T, x, model, pL)
            return ev.data
        end
        r = ev.residual
        J = zeros(n, n)
        for j in 1:n
            h = 1.0e-5
            qp, qm = copy(q), copy(q)
            qp[j] += h
            qm[j] -= h
            ep = _bubble_eval(qp, T, x, model, pL)
            em = _bubble_eval(qm, T, x, model, pL)
            if ep !== nothing && em !== nothing
                J[:, j] = (ep.residual .- em.residual) ./ (2.0 * h)
            elseif ep !== nothing
                J[:, j] = (ep.residual .- r) ./ h
            elseif em !== nothing
                J[:, j] = (r .- em.residual) ./ h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        oldnorm = sum(abs2, r)
        accepted = false
        # Newton first, followed by regularized least-squares directions
        # if the Jacobian is singular or the full direction is unsuitable.
        for damping in (0.0, 1.0e-6, 1.0e-3, 1.0, 100.0)
            step = try
                if damping == 0.0
                    -(J \ r)
                else
                    -((transpose(J) * J + damping * I) \
                      (transpose(J) * r))
                end
            catch
                continue
            end
            all(isfinite, step) || continue
            stepmax = maximum(abs.(step))
            stepmax > 2.0 && (step .*= 2.0 / stepmax)
            alpha = 1.0
            for backtrack in 1:25
                trialq = q .+ alpha .* step
                trial = _bubble_eval(trialq, T, x, model, pL)
                if trial !== nothing &&
                   sum(abs2, trial.residual) < oldnorm * (1.0 - 1.0e-4 * alpha)
                    q, ev = trialq, trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    _bubble_acceptable(ev, T, x, model, pL) ? ev.data : nothing
end

function _initial_bubble(T, x, model, pL, etaL, vapor_factor)
    rhoL = _rho(etaL, pL)
    L = _chemical(T, rhoL, x, model)
    weights = [log(x[i]) + log(rhoL) + L.mu[i] for i in eachindex(x)]
    all(isfinite, weights) || return nothing
    wmax = maximum(weights)
    w = exp.(weights .- wmax)
    y = w ./ sum(w)
    if length(x) == 2
        y[1] = clamp(y[1], 1.0e-10, 1.0 - 1.0e-10)
        y[2] = 1.0 - y[1]
    end
    pV = _prepare(T, y, model)
    logetaV = wmax + log(sum(w)) + log(NUMBER_SCALE * pV.c3)
    etaV = exp(clamp(logetaV, log(1.0e-12), log(0.15)))
    etaV *= vapor_factor
    etaV = clamp(etaV, 1.0e-12, 0.20)
    etaV = min(etaV, 0.70 * rhoL * NUMBER_SCALE * pV.c3)
    q = [log(etaL), log(etaV)]
    length(x) == 2 && push!(q, _logit(y[1]))
    q
end

function _bubble_search(T, x, model)
    pL = _prepare(T, x, model)
    extrema = _stationary(pL)
    length(x) == 1 && length(extrema) < 2 && return nothing

    liquid_guesses = Float64[]
    if !isempty(extrema)
        pmin = _pressure(last(extrema), pL, T)
        P0 = max(1.0e3, pmin + max(1.0e4, 0.05 * abs(pmin)))
        if length(extrema) >= 2
            pmax = _pressure(extrema[end - 1], pL, T)
            if pmax > max(pmin, 0.0)
                P0 = max(pmin, 0.0) +
                     0.25 * (pmax - max(pmin, 0.0))
            end
        end
        if P0 > 0.0
            roots = _density_roots(pL, T, P0; extrema)
            if !isempty(roots) && last(roots) > 0.12
                push!(liquid_guesses, last(roots))
            end
        end
    end
    append!(liquid_guesses, [0.40, 0.32, 0.48, 0.24, 0.56])
    liquid_guesses = unique(liquid_guesses)

    for etaL in liquid_guesses, factor in (1.0, 0.25, 2.0)
        q = _initial_bubble(T, x, model, pL, etaL, factor)
        q === nothing && continue
        result = _newton_bubble(q, T, x, model, pL)
        result !== nothing && return result
    end

    # Additional starts are parameter-independent and include both possible
    # volatility orders. They are useful when ideal-vapor initialization fails.
    compositions = length(x) == 2 ? (0.98, 0.90, 0.70, 0.30, 0.10, 0.02) : (1.0,)
    for etaL in (0.35, 0.45), y1 in compositions, etaV0 in (0.005, 0.04, 0.12)
        y = length(x) == 2 ? [y1, 1.0 - y1] : [1.0]
        pV = _prepare(T, y, model)
        rhoL = _rho(etaL, pL)
        etaV = min(etaV0, 0.70 * rhoL * NUMBER_SCALE * pV.c3)
        q = [log(etaL), log(etaV)]
        length(x) == 2 && push!(q, _logit(y1))
        result = _newton_bubble(q, T, x, model, pL)
        result !== nothing && return result
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal bubble point from equality of pressure and component chemical
potentials. Binary pure endpoints are treated as pure-fluid saturation.
A failed search returns NaNs and converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, model = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    original_x = copy(x)
    if length(x) == 2 && any(iszero, x)
        i = findfirst(t -> t > 0.0, x)
        model = Model([model.m[i]], [model.sigma[i]],
                      [model.epsilon[i]], zeros(1, 1))
        x = [1.0]
    end
    solution = _bubble_search(T, x, model)
    if solution === nothing
        return (; P_Pa=NaN, y_vapor=fill(NaN, length(original_x)),
                rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                converged=false,
                message="no distinct mechanically stable coexistence solution found")
    end
    y = length(original_x) == length(x) ? solution.y : original_x
    P = (solution.PL + solution.PV) / 2.0
    (; P_Pa=P, y_vapor=y ./ sum(y),
       rho_liquid_mol_m3=solution.rhoL,
       rho_vapor_mol_m3=solution.rhoV,
       converged=true,
       pressure_residual_liquid=(solution.PL - P) / P,
       pressure_residual_vapor=(solution.PV - P) / P)
end

end