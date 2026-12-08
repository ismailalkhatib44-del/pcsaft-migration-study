module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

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

# Small forward-mode differentiator. Gradients are ordinary derivatives,
# not scaled Taylor coefficients. Only operations needed by the EOS are defined.
struct Jet{N} <: Number
    value::Float64
    gradient::NTuple{N,Float64}
end

function seed(v::Real, k::Int, ::Val{N}) where {N}
    Jet{N}(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, N))
end

Base.zero(a::Jet{N}) where {N} =
    Jet{N}(0.0, ntuple(i -> 0.0, N))
Base.one(a::Jet{N}) where {N} =
    Jet{N}(1.0, ntuple(i -> 0.0, N))

Base.:+(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.value + b.value,
           ntuple(i -> a.gradient[i] + b.gradient[i], N))
Base.:+(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.value + Float64(b), a.gradient)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet{N}) where {N} =
    Jet{N}(-a.value, ntuple(i -> -a.gradient[i], N))
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::Jet) = a + (-b)

Base.:*(a::Jet{N}, b::Jet{N}) where {N} =
    Jet{N}(a.value * b.value,
           ntuple(i -> a.gradient[i] * b.value +
                        a.value * b.gradient[i], N))
Base.:*(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.value * Float64(b),
           ntuple(i -> a.gradient[i] * Float64(b), N))
Base.:*(a::Real, b::Jet) = b * a

function Base.:/(a::Jet{N}, b::Jet{N}) where {N}
    v = a.value / b.value
    Jet{N}(v, ntuple(i -> (a.gradient[i] - v * b.gradient[i]) /
                          b.value, N))
end
Base.:/(a::Jet{N}, b::Real) where {N} =
    Jet{N}(a.value / Float64(b),
           ntuple(i -> a.gradient[i] / Float64(b), N))
function Base.inv(a::Jet{N}) where {N}
    v = inv(a.value)
    Jet{N}(v, ntuple(i -> -a.gradient[i] * v * v, N))
end
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet{N}, n::Integer) where {N}
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    v = a.value^n
    f = n * a.value^(n - 1)
    Jet{N}(v, ntuple(i -> f * a.gradient[i], N))
end
function Base.exp(a::Jet{N}) where {N}
    v = exp(a.value)
    Jet{N}(v, ntuple(i -> v * a.gradient[i], N))
end
Base.log(a::Jet{N}) where {N} =
    Jet{N}(log(a.value), ntuple(i -> a.gradient[i] / a.value, N))
Base.log1p(a::Jet{N}) where {N} =
    Jet{N}(log1p(a.value),
           ntuple(i -> a.gradient[i] / (1.0 + a.value), N))

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function positive_scalar(name, value)
    value isa Real ||
        throw(ArgumentError("$name must be a real scalar"))
    v = Float64(value)
    (isfinite(v) && v > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function real_vector(name, values)
    values isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, values) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(values))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    result
end

function inputs(x, m, sigma, epsilon, kij)
    xx = real_vector("x", x)
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = real_vector("m", m)
    ss = real_vector("sigma_A", sigma)
    ee = real_vector("epsilon_K", epsilon)
    for (name, v) in (("m", mm), ("sigma_A", ss), ("epsilon_K", ee))
        length(v) == n ||
            throw(ArgumentError("$name has an incompatible length"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must contain positive values"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            k = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = k
            kk[j, i] = k
        end
    end
    xx, Parameters(mm, ss, ee, kk)
end

function masses(values, n)
    mm = real_vector("molar_mass_g_mol", values)
    length(mm) == n ||
        throw(ArgumentError("molar_mass_g_mol has an incompatible length"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    mm
end

# This routine intentionally does not normalize x. Its unconstrained
# composition extension is differentiated to obtain chemical potentials.
function prepare(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    z = zero(T + x[1])
    M0 = z
    M1 = z
    M2 = z
    M3 = z
    for i in 1:n
        w = x[i] * p.m[i]
        M0 = M0 + w
        M1 = M1 + w * d[i]
        M2 = M2 + w * d[i]^2
        M3 = M3 + w * d[i]^3
    end
    S1 = z
    S2 = z
    for i in 1:n, j in 1:n
        sigmaij = (p.sigma[i] + p.sigma[j]) / 2.0
        eijT = sqrt(p.epsilon[i] * p.epsilon[j]) *
               (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        S1 = S1 + w * eijT
        S2 = S2 + w * eijT^2
    end
    f1 = (M0 - 1.0) / M0
    f2 = f1 * (M0 - 2.0) / M0
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    return (T=T, x=x, m=p.m, d=d, mbar=M0,
            q=M1 * M2 / (M0 * M3),
            s=M2^3 / (M0 * M3^2),
            r2=M2 / M3,
            cfactor=(pi / 6.0) * NUMBER_FACTOR * M3,
            number_per_eta=6.0 / (pi * M3),
            aa=aa, bb=bb, S1=S1, S2=S2)
end

# Returns I and d(eta*I)/deta without negative powers at zero density.
function polynomial(a, eta)
    I = a[7]
    J = 7.0 * a[7]
    for k in 6:-1:1
        I = I * eta + a[k]
        J = J * eta + k * a[k]
    end
    I, J
end

# A.3--A.30, algebraically rearranged to remove zero-density divisions.
# a denotes Ares/(N k T), equivalently molar Ares/(R T).
function reduced(eta, c)
    u = 1.0 - eta
    z2 = eta * c.r2

    ahs = 3.0 * c.q * eta / u +
          c.s * eta / u^2 +
          (c.s - 1.0) * log1p(-eta)
    zhs = eta / u + 3.0 * c.q * eta / u^2 +
          c.s * eta^2 * (3.0 - eta) / u^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        h = c.d[i] / 2.0
        gm1 = eta / u + h * 3.0 * z2 / u^2 +
              h^2 * 2.0 * z2^2 / u^3
        rho_dg = eta / u^2 +
                 h * (3.0 * z2 / u^2 + 6.0 * z2 * eta / u^3) +
                 h^2 * (4.0 * z2^2 / u^3 +
                        6.0 * z2^2 * eta / u^4)
        weight = c.x[i] * (c.m[i] - 1.0)
        ahc = ahc - weight * log1p(gm1)
        zhc = zhc - weight * rho_dg / (1.0 + gm1)
    end

    F1 = (8.0 * eta - 2.0 * eta^2) / u^4
    F2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (u^2 * (2.0 - eta)^2)
    C1 = inv(1.0 + c.mbar * F1 + (1.0 - c.mbar) * F2)
    F1p = (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5
    F2p = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (u^3 * (2.0 - eta)^3)
    C2 = -C1^2 * (c.mbar * F1p + (1.0 - c.mbar) * F2p)

    I1, J1 = polynomial(c.aa, eta)
    I2, J2 = polynomial(c.bb, eta)
    number_density = eta * c.number_per_eta
    adisp = -2.0 * pi * number_density * I1 * c.S1 -
             pi * number_density * c.mbar * C1 * I2 * c.S2
    zdisp = -2.0 * pi * number_density * J1 * c.S1 -
             pi * number_density * c.mbar *
             (C1 * J2 + C2 * eta * I2) * c.S2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp,
            ahc=ahc, adisp=adisp)
end

pressure_eta(c, eta) = (eta / c.cfactor) * R * c.T * reduced(eta, c).Z

function pressure_slope(c, eta::Float64)
    t = seed(eta, 1, Val(1))
    pressure_eta(c, t).gradient[1]
end

function bisect_slope(c, lo, hi)
    flo = pressure_slope(c, lo)
    for iteration in 1:90
        mid = (lo + hi) / 2.0
        fm = pressure_slope(c, mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
        hi - lo <= 2.0e-13 * max(abs(mid), 1.0e-6) && break
    end
    (lo + hi) / 2.0
end

# Locate extrema of dP/deta as well as sampled sign changes. This helps
# resolve the narrow spinodal interval just below a critical temperature.
function slope_extremum(c, lo, hi, direction)
    golden = 0.6180339887498949
    a = hi - golden * (hi - lo)
    b = lo + golden * (hi - lo)
    fa = direction * pressure_slope(c, a)
    fb = direction * pressure_slope(c, b)
    for iteration in 1:75
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - golden * (hi - lo)
            fa = direction * pressure_slope(c, a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + golden * (hi - lo)
            fb = direction * pressure_slope(c, b)
        end
        hi - lo <= 2.0e-13 * max(abs(a), 1.0e-5) && break
    end
    (lo + hi) / 2.0
end

function density_bounds(c)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-12), log(0.04); length=80))),
                collect(range(0.0, ETA_MAX; length=641)))
    sort!(grid)
    unique!(grid)
    derivatives = [pressure_slope(c, e) for e in grid]
    points = collect(zip(grid, derivatives))
    for i in 2:(length(grid) - 1)
        left, middle, right = derivatives[i - 1:i + 1]
        if all(isfinite, (left, middle, right))
            if middle < left && middle < right
                e = slope_extremum(c, grid[i - 1], grid[i + 1], 1.0)
                push!(points, (e, pressure_slope(c, e)))
            elseif middle > left && middle > right
                e = slope_extremum(c, grid[i - 1], grid[i + 1], -1.0)
                push!(points, (e, pressure_slope(c, e)))
            end
        end
    end
    sort!(points; by=first)
    turning = Float64[]
    for i in 1:(length(points) - 1)
        ea, da = points[i]
        eb, db = points[i + 1]
        if isfinite(da) && isfinite(db)
            if da == 0.0 && 0.0 < ea < ETA_MAX
                push!(turning, ea)
            elseif signbit(da) != signbit(db) && eb > ea
                push!(turning, bisect_slope(c, ea, eb))
            end
        end
    end
    sort!(turning)
    bounds = [0.0]
    for e in turning
        if e - bounds[end] > 1.0e-11 && ETA_MAX - e > 1.0e-11
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)
    bounds
end

function bisect_pressure(c, P, lo, hi)
    pressure_eta(c, lo) == P && return lo
    pressure_eta(c, hi) == P && return hi
    for iteration in 1:120
        mid = (lo + hi) / 2.0
        pm = pressure_eta(c, mid)
        pm == P && return mid
        if pm < P
            lo = mid
        else
            hi = mid
        end
        hi - lo <= 2.0e-13 * max(mid, 1.0e-15) && break
    end
    (lo + hi) / 2.0
end

# Only increasing, mechanically stable branches are admitted.
function density_roots(c, P, bounds=density_bounds(c))
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        pressure_slope(c, (lo + hi) / 2.0) > 0.0 || continue
        pl, ph = pressure_eta(c, lo), pressure_eta(c, hi)
        if isfinite(pl) && isfinite(ph) && pl <= P <= ph
            e = bisect_pressure(c, P, lo, hi)
            e > 0.0 && push!(roots, e)
        end
    end
    sort!(roots)
    unique!(roots)
    roots
end

# Full first derivatives at fixed molar density. In particular, the explicit
# x_i multiplying the chain logarithm is differentiated here.
function chemical(T, rho, x, p)
    n = length(x)
    dim = Val(n + 1)
    tj = seed(T, 1, dim)
    xj = [seed(x[i], i + 1, dim) for i in 1:n]
    cj = prepare(tj, xj, p)
    ej = reduced(rho * cj.cfactor, cj)
    a = ej.a.value
    Z = ej.Z.value
    ax = [ej.a.gradient[i + 1] for i in 1:n]
    weighted = sum(x[i] * ax[i] for i in 1:n)
    mu = [a + Z - 1.0 + ax[i] - weighted for i in 1:n]
    return (a=a, Z=Z, aT=ej.a.gradient[1], mu=mu)
end

function state_failure(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. Zero density is accepted
and returns the exact ideal-gas limit. Negative EOS pressure is a permissible
result at a prescribed density; it is not a positive-pressure equilibrium state.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar("T_K", T_K)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = inputs(x, m, sigma_A, epsilon_K, kij)
    c = prepare(T, xx, p)
    eta = rho * c.cfactor
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the model domain"))
    e = reduced(eta, c)
    P = rho * R * T * e.Z
    A = R * T * e.a
    good = all(isfinite, (P, e.Z, A))
    return (P_Pa=P, Z=e.Z, Ares_J_mol=A, converged=good,
            packing_fraction=eta,
            message=good ? "ok" : "nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find homogeneous mechanically stable density roots. "vapor" selects the least
dense root, "liquid" the most dense root, and "stable" the minimum molar Gibbs
energy among those roots.

Sres_J_mol_K is residual entropy relative to an ideal gas at the same T and
density, matching the supplied public table. Sres_TP_J_mol_K uses the same T
and pressure instead.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar("T_K", T_K)
    P = positive_scalar("P_Pa", P_Pa)
    xx, p = inputs(x, m, sigma_A, epsilon_K, kij)
    mm = masses(molar_mass_g_mol, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = prepare(T, xx, p)
    roots = density_roots(c, P)
    isempty(roots) &&
        return state_failure(length(xx), "no stable density root in the packing domain")
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        gibbs = [begin
            e = reduced(t, c)
            z = P * c.cfactor / (t * R * T)
            e.a + z - 1.0 - log(z)
        end for t in roots]
        roots[argmin(gibbs)]
    end
    rho = eta / c.cfactor
    e = chemical(T, rho, xx, p)
    (isfinite(e.Z) && e.Z > 0.0 &&
     abs(rho * R * T * e.Z - P) <= max(1.0e-4, 1.0e-8 * P)) ||
        return state_failure(length(xx), "density root did not satisfy pressure tolerance")
    lnZ = log(e.Z)
    A = R * T * e.a
    H = R * T * (-T * e.aT + e.Z - 1.0)
    SV = R * (-T * e.aT - e.a)
    SP = SV + R * lnZ
    G = A + R * T * (e.Z - 1.0 - lnZ)
    lnphi = e.mu .- lnZ
    good = all(isfinite, (A, H, SV, SP, G)) && all(isfinite, lnphi)
    good || return state_failure(length(xx), "nonfinite thermodynamic derivatives")
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* mm) / 1000.0,
            Z=e.Z, Ares_J_mol=A, Hres_J_mol=H,
            Sres_J_mol_K=SV, Sres_TP_J_mol_K=SP,
            Gres_J_mol=G, lnphi=lnphi,
            converged=true, message="ok",
            packing_fraction=eta,
            density_roots_mol_m3=roots ./ c.cfactor)
end

# Congruent coexistence at fixed composition. It is actual saturation for a
# pure component, and an initialization device for a binary bubble calculation.
function congruent_saturation(c, bounds=density_bounds(c))
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        if pressure_slope(c, (lo + hi) / 2.0) > 0.0
            push!(intervals, (lo, hi))
        end
    end
    length(intervals) >= 2 || return nothing
    vlo, vhi = first(intervals)
    llo, lhi = last(intervals)
    low = max(0.0, pressure_eta(c, vlo), pressure_eta(c, llo))
    high = min(pressure_eta(c, vhi), pressure_eta(c, lhi))
    (isfinite(high) && high > low && high > 0.0) || return nothing
    margin = (high - low) * 1.0e-9
    pmin = low > 0.0 ? low + margin : max(high * 1.0e-24, 1.0e-200)
    pmax = high - margin
    pmax > pmin > 0.0 || return nothing

    function difference(logP)
        P = exp(logP)
        ev = bisect_pressure(c, P, vlo, vhi)
        el = bisect_pressure(c, P, llo, lhi)
        (el > ev > 0.0) || return (NaN, el, ev)
        av = reduced(ev, c).a
        al = reduced(el, c).a
        zv = P * c.cfactor / (ev * R * c.T)
        zl = P * c.cfactor / (el * R * c.T)
        # gL/(RT)-gV/(RT), using the imposed common pressure.
        value = al - av + zl - zv + log(el / ev)
        return (value, el, ev)
    end

    scan = range(log(pmin), log(pmax); length=65)
    oldlog = first(scan)
    oldf = difference(oldlog)[1]
    for newlog in Iterators.drop(scan, 1)
        newf = difference(newlog)[1]
        if isfinite(oldf) && isfinite(newf) &&
           (oldf == 0.0 || newf == 0.0 || signbit(oldf) != signbit(newf))
            lo, hi = oldlog, newlog
            flo = oldf
            for iteration in 1:85
                mid = (lo + hi) / 2.0
                fm = difference(mid)[1]
                isfinite(fm) || return nothing
                if signbit(fm) == signbit(flo)
                    lo = mid
                    flo = fm
                else
                    hi = mid
                end
                hi - lo < 2.0e-12 && break
            end
            lp = (lo + hi) / 2.0
            f, el, ev = difference(lp)
            P = exp(lp)
            if abs(f) < 1.0e-8 && el > ev * 1.0001
                return (P=P, etaL=el, etaV=ev)
            end
        end
        oldlog, oldf = newlog, newf
    end
    nothing
end

function logistic_pair(w)
    if w >= 0.0
        q = exp(-w)
        return [1.0 / (1.0 + q), q / (1.0 + q)]
    else
        q = exp(w)
        return [q / (1.0 + q), 1.0 / (1.0 + q)]
    end
end

function bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Unknowns are log(rhoL), log(rhoV), and log(y1/y2).
# Fugacity equality is written with residual chemical potentials, so trial
# iterates may pass through negative-pressure regions without taking log(Z).
function bubble_residual(u, T, x, p, cL)
    all(isfinite, u) || return nothing
    (abs(u[1]) < 700.0 && abs(u[2]) < 700.0 && abs(u[3]) < 700.0) ||
        return nothing
    u[1] - u[2] > log1p(1.0e-4) || return nothing
    rhoL, rhoV = exp(u[1]), exp(u[2])
    y = logistic_pair(u[3])
    cV = prepare(T, y, p)
    etaL, etaV = rhoL * cL.cfactor, rhoV * cV.cfactor
    (0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX) || return nothing
    eL = chemical(T, rhoL, x, p)
    eV = chemical(T, rhoV, y, p)
    PL, PV = rhoL * R * T * eL.Z, rhoV * R * T * eV.Z
    raw = [
        eL.Z - (rhoV / rhoL) * eV.Z,
        u[1] - u[2] + log(x[1]) - log(y[1]) + eL.mu[1] - eV.mu[1],
        u[1] - u[2] + log(x[2]) - log(y[2]) + eL.mu[2] - eV.mu[2]
    ]
    all(isfinite, raw) || return nothing
    # Deflation suppresses the trivial identical-phase solution.
    separation = sqrt((u[1] - u[2])^2 +
                      (x[1] - y[1])^2 + (x[2] - y[2])^2)
    return (r=raw ./ separation, raw=raw, rhoL=rhoL, rhoV=rhoV,
            y=y, cV=cV, etaL=etaL, etaV=etaV,
            PL=PL, PV=PV, eL=eL, eV=eV)
end

function verify_bubble(e, cL, boundsL, iterations)
    P = (e.PL + e.PV) / 2.0
    (isfinite(P) && P > 0.0 && e.PL > 0.0 && e.PV > 0.0) ||
        return nothing
    abs(e.PL - e.PV) <= max(1.0e-4, 3.0e-8 * P) || return nothing
    maximum(abs.(e.raw[2:3])) < 3.0e-8 || return nothing
    e.rhoL > 1.0001 * e.rhoV || return nothing
    pressure_slope(cL, e.etaL) > 0.0 || return nothing
    pressure_slope(e.cV, e.etaV) > 0.0 || return nothing
    rootsL = density_roots(cL, P, boundsL)
    rootsV = density_roots(e.cV, P)
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    abs(last(rootsL) / e.etaL - 1.0) < 2.0e-5 || return nothing
    abs(first(rootsV) / e.etaV - 1.0) < 2.0e-5 || return nothing
    return (P_Pa=P, y_vapor=e.y ./ sum(e.y),
            rho_liquid_mol_m3=e.rhoL, rho_vapor_mol_m3=e.rhoV,
            converged=true, message="ok",
            lnphi_liquid=e.eL.mu .- log(e.eL.Z),
            lnphi_vapor=e.eV.mu .- log(e.eV.Z),
            fugacity_log_residual=maximum(abs.(e.raw[2:3])),
            pressure_relative_residual=abs(e.PL - e.PV) / P,
            iterations=iterations)
end

function bubble_newton(start, T, x, p, cL, boundsL)
    u = copy(start)
    e = bubble_residual(u, T, x, p, cL)
    e === nothing && return nothing
    for iteration in 1:100
        nr = norm(e.r, Inf)
        if nr < 1.0e-9
            answer = verify_bubble(e, cL, boundsL, iteration)
            answer !== nothing && return answer
            nr < 1.0e-13 && return nothing
        end
        J = zeros(3, 3)
        h = 2.0e-5
        for j in 1:3
            up, um = copy(u), copy(u)
            up[j] += h
            um[j] -= h
            ep = bubble_residual(up, T, x, p, cL)
            em = bubble_residual(um, T, x, p, cL)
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
        all(isfinite, J) || return nothing
        step = try
            -(J \ e.r)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        step ./= max(1.0, maximum(abs.(step)) / 2.0)
        accepted = false
        alpha = 1.0
        oldnorm = norm(e.r)
        for backtrack in 1:28
            candidate = u + alpha * step
            trial = bubble_residual(candidate, T, x, p, cL)
            if trial !== nothing &&
               norm(trial.r) < oldnorm * (1.0 - 1.0e-4 * alpha)
                u, e = candidate, trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve isothermal binary vapor-liquid coexistence at a specified liquid
composition. Both pressure equality and component fugacity equality are
verified, together with mechanical stability and density branch selection.
Returns converged=false when no resolved nontrivial solution is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar("T_K", T_K)
    x, p = inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    masses(molar_mass_g_mol, 2)
    cL = prepare(T, x, p)
    boundsL = density_bounds(cL)
    sat = congruent_saturation(cL, boundsL)

    # An endpoint composition is a pure-fluid saturation problem.
    if x[1] == 0.0 || x[2] == 0.0
        sat === nothing &&
            return bubble_failure("no resolved pure-fluid saturation at this temperature")
        rhoL, rhoV = sat.etaL / cL.cfactor, sat.etaV / cL.cfactor
        PL, PV = pressure_eta(cL, sat.etaL), pressure_eta(cL, sat.etaV)
        if abs(PL - sat.P) > max(1.0e-4, 1.0e-7 * sat.P) ||
           abs(PV - sat.P) > max(1.0e-4, 1.0e-7 * sat.P)
            return bubble_failure("pure saturation pressure is below numerical resolution")
        end
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
                converged=true, message="ok")
    end

    wx = log(x[1]) - log(x[2])
    candidate_pressures = Float64[]

    if sat !== nothing
        push!(candidate_pressures, sat.P)
        start = [log(sat.etaL / cL.cfactor),
                 log(sat.etaV / cL.cfactor), wx]
        answer = bubble_newton(start, T, x, p, cL, boundsL)
        answer !== nothing && return answer
    end

    # Pure-component saturation estimates are only numerical starting guesses.
    pure_sats = Vector{Any}(undef, 2)
    for i in 1:2
        xp = i == 1 ? [1.0, 0.0] : [0.0, 1.0]
        cp = prepare(T, xp, p)
        pure_sats[i] = congruent_saturation(cp)
        if pure_sats[i] !== nothing
            push!(candidate_pressures, pure_sats[i].P)
        end
    end
    if all(s -> s !== nothing, pure_sats)
        P0 = x[1] * pure_sats[1].P + x[2] * pure_sats[2].P
        pushfirst!(candidate_pressures, P0)
    end

    scale = R * T / cL.cfactor
    for fraction in (1.0e-6, 1.0e-4, 1.0e-3, 0.005, 0.02, 0.08, 0.25)
        push!(candidate_pressures, scale * fraction)
    end
    unique!(candidate_pressures)

    for P0 in candidate_pressures
        isfinite(P0) && P0 > 0.0 || continue
        rts = density_roots(cL, P0, boundsL)
        etaL = isempty(rts) ? 0.35 : last(rts)
        if etaL < 0.04
            etaL = sat === nothing ? 0.35 : sat.etaL
        end
        rhoL = etaL / cL.cfactor
        eL = chemical(T, rhoL, x, p)
        all(isfinite, eL.mu) || continue
        # Ideal-vapor estimate from liquid chemical potentials.
        w0 = clamp(wx + eL.mu[1] - eL.mu[2], -600.0, 600.0)
        y0 = logistic_pair(w0)
        cV = prepare(T, y0, p)
        rhoV = min(P0 / (R * T), 0.08 / cV.cfactor, 0.3 * rhoL)
        rhoV > 0.0 || continue
        start = [log(rhoL), log(rhoV), w0]
        answer = bubble_newton(start, T, x, p, cL, boundsL)
        answer !== nothing && return answer
    end

    # Deterministic additional starts cover either volatility ordering.
    for etaL in (0.25, 0.42), y1 in (0.01, 0.1, 0.5, 0.9, 0.99),
        etaV in (0.002, 0.04)
        y = [y1, 1.0 - y1]
        cV = prepare(T, y, p)
        rhoL = etaL / cL.cfactor
        rhoV = min(etaV / cV.cfactor, 0.5 * rhoL)
        start = [log(rhoL), log(rhoV), log(y[1]) - log(y[2])]
        answer = bubble_newton(start, T, x, p, cL, boundsL)
        answer !== nothing && return answer
    end
    bubble_failure("no nontrivial vapor-liquid bubble solution passed all convergence checks")
end

end