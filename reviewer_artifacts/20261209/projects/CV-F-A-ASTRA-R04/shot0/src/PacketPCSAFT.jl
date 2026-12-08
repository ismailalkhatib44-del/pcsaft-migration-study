module PacketPCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3_PER_M3_INVERSE = 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1, increasing polynomial order.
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

# A univariate second-order forward differentiation number.
# d and dd are derivatives, not Taylor coefficients.
struct D2 <: Number
    v::Float64
    d::Float64
    dd::Float64
end

D2(v::Real) = D2(Float64(v), 0.0, 0.0)
Base.zero(::D2) = D2(0.0)
Base.zero(::Type{D2}) = D2(0.0)
Base.one(::D2) = D2(1.0)
Base.one(::Type{D2}) = D2(1.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::D2, b::Real) = D2(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::D2) = b + a
Base.:-(a::D2) = D2(-a.v, -a.d, -a.dd)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:-(a::D2, b::Real) = D2(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::D2) = D2(a - b.v, -b.d, -b.dd)
Base.:*(a::D2, b::D2) =
    D2(a.v * b.v, a.d * b.v + a.v * b.d,
       a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
Base.:*(a::D2, b::Real) = D2(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::D2) = b * a

function Base.inv(a::D2)
    h = inv(a.v)
    return D2(h, -a.d * h^2, 2.0 * a.d^2 * h^3 - a.dd * h^2)
end

Base.:/(a::D2, b::D2) = a * inv(b)
Base.:/(a::D2, b::Real) = a * inv(b)
Base.:/(a::Real, b::D2) = a * inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return D2(1.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    return D2(a.v^n, n * a.v^(n - 1) * a.d,
              n * a.v^(n - 1) * a.dd +
              n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::D2)
    e = exp(a.v)
    return D2(e, e * a.d, e * (a.dd + a.d^2))
end

function Base.log(a::D2)
    h = inv(a.v)
    return D2(log(a.v), a.d * h, a.dd * h - a.d^2 * h^2)
end

function Base.log1p(a::D2)
    h = inv(1.0 + a.v)
    return D2(log1p(a.v), a.d * h, a.dd * h - a.d^2 * h^2)
end

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    result = Float64.(collect(v))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite values"))
    return result
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    r = Float64(v)
    (isfinite(r) && r > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return r
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    (length(mm) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("parameter and composition lengths must agree"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v >= 0.0, ee) || throw(ArgumentError("epsilon_K must be nonnegative"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return t, xx, Parameters(mm, ss, ee, kk)
end

function _masses(mw, n)
    w = _vector(mw, "molar_mass_g_mol")
    length(w) == n || throw(ArgumentError("molar mass length must match composition"))
    all(v -> v > 0.0, w) || throw(ArgumentError("molar masses must be positive"))
    return w
end

_diameter(T, p, i) = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))

function _eta_factor(T, x, p)
    s3 = 0.0
    for i in eachindex(x)
        s3 += x[i] * p.m[i] * _diameter(T, p, i)^3
    end
    c = (pi / 6.0) * N_A * ANGSTROM3_PER_M3_INVERSE * s3
    (isfinite(c) && c > 0.0) ||
        throw(ArgumentError("parameters produce an unrepresentable molecular volume"))
    return c
end

# Reduced residual molar Helmholtz energy a = Ares/(R*T).
# This routine is differentiable with respect to T, rho, or composition.
# It never normalizes composition internally.
function _helmholtz(T, rho, x, p)
    n = length(x)
    d = [_diameter(T, p, i) for i in 1:n]
    s0 = zero(T + rho + x[1])
    s1 = s0
    s2 = s0
    s3 = s0
    for i in 1:n
        w = x[i] * p.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end

    rhoA = rho * (N_A * ANGSTROM3_PER_M3_INVERSE)
    c = (pi / 6.0) * rhoA
    eta = c * s3
    zeta2 = c * s2
    q = 1.0 - eta

    # Algebraic rearrangement of A.6 eliminates divisions by density and
    # remains regular at rho = 0.
    r12 = s1 * s2 / (s0 * s3)
    r23 = s2^3 / (s0 * s3^2)
    ahs = 3.0 * eta * r12 / q +
          eta * r23 / q^2 + (r23 - 1.0) * log1p(-eta)

    chain = zero(ahs)
    for i in 1:n
        h = d[i] / 2.0
        gm1 = eta / q + 3.0 * h * zeta2 / q^2 +
              2.0 * h^2 * zeta2^2 / q^3
        chain += x[i] * (p.m[i] - 1.0) * log1p(gm1)
    end
    ahc = s0 * ahs - chain

    f1 = (s0 - 1.0) / s0
    f2 = f1 * (s0 - 2.0) / s0
    I1 = zero(eta + s0)
    I2 = zero(I1)
    for j in 7:-1:1
        ai = A0[j] + f1 * A1[j] + f2 * A2[j]
        bi = B0[j] + f1 * B1[j] + f2 * B2[j]
        I1 = I1 * eta + ai
        I2 = I2 * eta + bi
    end

    C1 = inv(1.0 + s0 * (8.0 * eta - 2.0 * eta^2) / q^4 +
             (1.0 - s0) *
             (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
             (q * (2.0 - eta))^2)

    e1 = zero(T + rho + x[1])
    e2 = zero(e1)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 += w * eij
        e2 += w * eij^2
    end
    adisp = -2.0 * pi * rhoA * I1 * e1 -
            pi * rhoA * s0 * C1 * I2 * e2
    return ahc + adisp
end

function _rhoeval(T, rho, x, p)
    a = _helmholtz(T, D2(rho, 1.0, 0.0), x, p)
    zr = rho * a.d
    z = 1.0 + zr
    slope = 1.0 + 2.0 * zr + rho^2 * a.dd
    return (a=a.v, Z=z, zr=zr, slope=slope, P=rho * R * T * z)
end

# Exact composition differentiation on the binary simplex gives
# ax1 - ax2; this is sufficient for both residual chemical potentials.
function _chemical(T, rho, x, p)
    r = _rhoeval(T, rho, x, p)
    b = r.a + r.zr
    if length(x) == 1
        mu = [b]
    else
        xx = [D2(x[1], 1.0, 0.0), D2(x[2], -1.0, 0.0)]
        ax = _helmholtz(T, rho, xx, p).d
        mu = [b + x[2] * ax, b - x[1] * ax]
    end
    return (r=r, mu=mu)
end

function _bisect(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    (!isfinite(fl) || !isfinite(fh) || signbit(fl) == signbit(fh)) &&
        return NaN
    for iteration in 1:115
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || return NaN
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fl)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    return lo + (hi - lo) / 2.0
end

# Locate turning points first, then bracket pressure roots on monotone
# intervals. This avoids choosing a root from a single initial density.
function _spinodals(T, x, p, c)
    grid = vcat([0.0],
                exp.(range(log(1.0e-14), log(0.01); length=65)),
                collect(range(0.01, ETA_MAX; length=641))[2:end])
    slope(e) = _rhoeval(T, e / c, x, p).slope
    result = Float64[]
    a = grid[1]
    fa = slope(a)
    for b in grid[2:end]
        fb = slope(b)
        if isfinite(fa) && isfinite(fb)
            if fa == 0.0 && a > 0.0
                push!(result, a)
            elseif signbit(fa) != signbit(fb)
                s = _bisect(slope, a, b)
                isfinite(s) && push!(result, s)
            end
        end
        a = b
        fa = fb
    end
    sort!(result)
    clean = Float64[]
    for s in result
        if isempty(clean) || abs(s - clean[end]) > 1.0e-12
            push!(clean, s)
        end
    end
    return clean
end

function _roots(T, P, x, p; spins=nothing)
    c = _eta_factor(T, x, p)
    ss = spins === nothing ? _spinodals(T, x, p, c) : spins
    cuts = vcat([0.0], ss, [ETA_MAX])
    f(e) = _rhoeval(T, e / c, x, p).P - P
    roots = Float64[]
    for j in 1:(length(cuts) - 1)
        lo, hi = cuts[j], cuts[j + 1]
        fl, fh = f(lo), f(hi)
        if !isfinite(fl) || !isfinite(fh)
            continue
        end
        e = if fl == 0.0
            lo
        elseif fh == 0.0
            hi
        elseif signbit(fl) != signbit(fh)
            _bisect(f, lo, hi)
        else
            NaN
        end
        if isfinite(e) && e > 0.0
            rho = e / c
            r = _rhoeval(T, rho, x, p)
            if r.slope > 0.0 && isfinite(r.P) &&
               abs(r.P - P) <= max(1.0e-3, 1.0e-8 * P)
                if isempty(roots) || abs(rho - roots[end]) > 1.0e-8 * rho
                    push!(roots, rho)
                end
            end
        end
    end
    return roots
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, mass_density_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), phi=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at fixed molar density. Zero density is
supported. Pressure can be negative on a mechanically unstable isotherm.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("density must be finite and nonnegative"))
    eta = _eta_factor(T, xx, p) * rho
    eta < ETA_MAX || throw(DomainError(eta, "packing fraction exceeds the fluid domain"))
    r = _rhoeval(T, rho, xx, p)
    ok = all(isfinite, (r.P, r.Z, r.a, r.slope))
    return (P_Pa=r.P, Z=r.Z, Ares_J_mol=R * T * r.a,
            converged=ok, eta=eta, dP_drho=R * T * r.slope)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/
highest mechanically stable density root. Stable minimizes homogeneous
molar Gibbs energy among those roots at the supplied composition.

Sres_J_mol_K follows the supplied public table's equal-temperature,
equal-density ideal-gas reference. Sres_TP_J_mol_K additionally supplies
the equal-temperature, equal-pressure residual entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mw = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _roots(T, P, xx, p)
    isempty(roots) && return _state_failure(length(xx), "No mechanically stable pressure root")
    rho = if ph == "vapor"
        first(roots)
    elseif ph == "liquid"
        last(roots)
    else
        g = [begin
                 r = _rhoeval(T, rr, xx, p)
                 r.a + r.zr - log(r.Z)
             end for rr in roots]
        roots[argmin(g)]
    end

    cr = _chemical(T, rho, xx, p)
    r = cr.r
    (r.Z > 0.0 && isfinite(r.Z)) ||
        return _state_failure(length(xx), "Nonpositive compressibility factor")
    at = _helmholtz(D2(T, 1.0, 0.0), rho, xx, p).d
    lnphi = cr.mu .- log(r.Z)
    ares = R * T * r.a
    hres = R * T * (-T * at + r.zr)
    sres = -R * (r.a + T * at)
    stp = sres + R * log(r.Z)
    gres = R * T * (r.a + r.zr - log(r.Z))
    ok = all(isfinite, (ares, hres, sres, stp, gres)) &&
         all(isfinite, lnphi) &&
         abs(r.P - P) <= max(1.0e-3, 1.0e-8 * P)
    return (rho_mol_m3=rho,
            mass_density_kg_m3=rho * sum(xx .* mw) / 1000.0,
            Z=r.Z, Ares_J_mol=ares, Hres_J_mol=hres,
            Sres_J_mol_K=sres, Sres_TP_J_mol_K=stp, Gres_J_mol=gres,
            lnphi=lnphi, phi=exp.(lnphi), converged=ok,
            P_Pa=r.P, pressure_residual_Pa=r.P - P,
            eta=_eta_factor(T, xx, p) * rho,
            density_roots_mol_m3=roots,
            message=ok ? "Converged" : "Nonfinite property or pressure residual")
end

# Both fractions are evaluated explicitly to retain a very small minority
# fraction when the majority fraction rounds to one.
function _binary_fraction(q)
    if q >= 0.0
        w = exp(-q)
        return [1.0 / (1.0 + w), w / (1.0 + w)]
    else
        w = exp(q)
        return [w / (1.0 + w), 1.0 / (1.0 + w)]
    end
end

function _equilibrium_data(u, T, x, p, c)
    all(isfinite, u) || return nothing
    (abs(u[1]) < 700.0 && abs(u[2]) < 700.0) || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    rhoL > rhoV * (1.0 + 1.0e-7) || return nothing
    (0.0 < c * rhoL < ETA_MAX) || return nothing
    if length(x) == 1
        y = [1.0]
    else
        abs(u[3]) < 700.0 || return nothing
        y = _binary_fraction(u[3])
    end
    cv = _eta_factor(T, y, p)
    (0.0 < cv * rhoV < ETA_MAX) || return nothing
    L = _chemical(T, rhoL, x, p)
    V = _chemical(T, rhoV, y, p)

    # Equality of pressure and total chemical potentials. No log(Z) is
    # needed, so intermediate liquid iterates can have negative pressure.
    f = Float64[(rhoL * L.r.Z - rhoV * V.r.Z) * c]
    for i in eachindex(x)
        push!(f, u[1] - u[2] + log(x[i]) - log(y[i]) + L.mu[i] - V.mu[i])
    end
    all(isfinite, f) || return nothing
    return (f=f, rhoL=rhoL, rhoV=rhoV, y=y, L=L.r, V=V.r)
end

function _limit_step(delta)
    scale = max(1.0, abs(delta[1]) / 0.65, abs(delta[2]) / 1.3)
    if length(delta) == 3
        scale = max(scale, abs(delta[3]) / 2.5)
    end
    return delta / scale
end

function _line_step(u, delta, oldnorm, T, x, p, c)
    all(isfinite, delta) || return nothing
    step = _limit_step(delta)
    alpha = 1.0
    for j in 1:22
        trial = u + alpha * step
        d = _equilibrium_data(trial, T, x, p, c)
        if d !== nothing
            nf = norm(d.f, Inf)
            if nf < oldnorm * (1.0 - 1.0e-4 * alpha) || nf < 2.0e-11
                return (u=trial, data=d)
            end
        end
        alpha *= 0.5
    end
    return nothing
end

function _equilibrium_newton(u0, T, x, p, c)
    u = copy(u0)
    d = _equilibrium_data(u, T, x, p, c)
    d === nothing && return nothing
    n = length(u)
    for iteration in 1:100
        fn = norm(d.f, Inf)
        if fn < 2.0e-11
            return merge(d, (iterations=iteration,))
        end
        J = zeros(n, n)
        h = 2.0e-5
        for j in 1:n
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            dp = _equilibrium_data(up, T, x, p, c)
            dm = _equilibrium_data(um, T, x, p, c)
            if dp !== nothing && dm !== nothing
                J[:, j] = (dp.f - dm.f) / (2.0 * h)
            elseif dp !== nothing
                J[:, j] = (dp.f - d.f) / h
            elseif dm !== nothing
                J[:, j] = (d.f - dm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        delta = try
            -(J \ d.f)
        catch
            fill(NaN, n)
        end
        trial = _line_step(u, delta, fn, T, x, p, c)

        # Regularized least-squares directions handle ill-conditioned
        # Newton systems without accepting an unchecked phase split.
        if trial === nothing
            for lambda in (1.0e-8, 1.0e-6, 1.0e-4, 0.01, 1.0, 100.0)
                delta = try
                    -((transpose(J) * J + lambda * I) \ (transpose(J) * d.f))
                catch
                    fill(NaN, n)
                end
                trial = _line_step(u, delta, fn, T, x, p, c)
                trial !== nothing && break
            end
        end
        trial === nothing && return nothing
        u, d = trial.u, trial.data
    end
    if norm(d.f, Inf) < 1.0e-9
        return merge(d, (iterations=100,))
    end
    return nothing
end

function _valid_equilibrium(d, T, x, p)
    d === nothing && return false
    P = (d.L.P + d.V.P) / 2.0
    (isfinite(P) && P > 0.0) || return false
    (d.L.slope > 0.0 && d.V.slope > 0.0) || return false
    d.rhoL > d.rhoV * (1.0 + 1.0e-4) || return false
    norm(d.f[2:end], Inf) < 2.0e-8 || return false
    abs(d.L.P - d.V.P) <= max(0.01, 2.0e-8 * P) || return false

    # Reject solutions on intermediate mechanically stable EOS branches.
    rootsL = _roots(T, P, x, p)
    rootsV = _roots(T, P, d.y, p)
    (isempty(rootsL) || isempty(rootsV)) && return false
    abs(last(rootsL) - d.rhoL) <= 2.0e-6 * d.rhoL || return false
    abs(first(rootsV) - d.rhoV) <= 2.0e-6 * d.rhoV || return false
    return true
end

function _bubble_failure(n)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false,
            message="No distinct mechanically stable vapor-liquid solution found")
end

function _bubble_core(T, x, p)
    c = _eta_factor(T, x, p)
    spins = _spinodals(T, x, p, c)
    etas = Float64[]
    pseed = 1.0e-6 * R * T / c
    if !isempty(spins)
        pm = _rhoeval(T, last(spins) / c, x, p).P
        if isfinite(pm)
            pseed = max(pseed, 1.05 * max(pm, 0.0))
        end
    end
    lowroots = _roots(T, pseed, x, p; spins=spins)
    if !isempty(lowroots)
        e = last(lowroots) * c
        e > 0.025 && push!(etas, e)
    end
    if !isempty(spins)
        push!(etas, min(last(spins) + 0.015, 0.70))
        push!(etas, min(last(spins) + 0.05, 0.71))
    end
    append!(etas, [0.45, 0.35, 0.55, 0.25, 0.15, 0.65])
    etas = unique(etas)

    # Initialization uses the actual liquid chemical potentials. Their
    # dilute-vapor limit estimates both vapor composition and density.
    for eta in etas
        (0.0 < eta < ETA_MAX) || continue
        rhoL = eta / c
        L = _chemical(T, rhoL, x, p)
        ls = [log(rhoL) + log(x[i]) + L.mu[i] for i in eachindex(x)]
        all(isfinite, ls) || continue
        lm = maximum(ls)
        lsum = lm + log(sum(exp.(ls .- lm)))
        rv0 = exp(clamp(lsum, log(rhoL) - 30.0, log(rhoL) + log(0.7)))

        qs = if length(x) == 1
            [0.0]
        else
            q0 = clamp(ls[1] - ls[2], -40.0, 40.0)
            qx = log(x[1]) - log(x[2])
            unique([q0, clamp(q0 + 2.0, -40.0, 40.0),
                    clamp(q0 - 2.0, -40.0, 40.0),
                    clamp(qx + 3.0, -40.0, 40.0),
                    clamp(qx - 3.0, -40.0, 40.0), 0.0])
        end

        for q in qs
            y0 = length(x) == 1 ? [1.0] : _binary_fraction(q)
            cv = _eta_factor(T, y0, p)
            for multiplier in (1.0, 0.25, 2.5)
                rhoV = min(rv0 * multiplier, 0.8 * rhoL, 0.25 / cv)
                rhoV = max(rhoV, rhoL * 1.0e-13)
                u = length(x) == 1 ?
                    [log(rhoL), log(rhoV)] :
                    [log(rhoL), log(rhoV), q]
                d = _equilibrium_newton(u, T, x, p, c)
                if _valid_equilibrium(d, T, x, p)
                    P = (d.L.P + d.V.P) / 2.0
                    return (P_Pa=P, y_vapor=d.y ./ sum(d.y),
                            rho_liquid_mol_m3=d.rhoL,
                            rho_vapor_mol_m3=d.rhoV,
                            converged=true, iterations=d.iterations,
                            pressure_residual_Pa=d.L.P - d.V.P,
                            chemical_potential_residual=d.f[2:end],
                            message="Converged")
                end
            end
        end
    end
    return _bubble_failure(length(x))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve equality of pressure and component fugacities at fixed temperature
and liquid composition. The solver rejects coincident-density and
mechanically unstable solutions. Pure endpoints are solved as saturation
problems. Failure, including absence of a phase split, returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    if length(x) == 2 && any(iszero, x)
        j = x[1] == 0.0 ? 2 : 1
        pure = Parameters([p.m[j]], [p.sigma[j]], [p.epsilon[j]], zeros(1, 1))
        result = _bubble_core(T, [1.0], pure)
        return merge(result, (y_vapor=copy(x),))
    end
    return _bubble_core(T, x, p)
end

end