module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_MAX = ETA_LIMIT * (1.0 - 1.0e-10)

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

# A scalar carrying value, first derivative, and second derivative.
# This differentiates the actual Helmholtz expression rather than separate
# transcriptions of the pressure and composition-derivative equations.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Jet(v::Real, d::Real=0.0, dd::Real=0.0) =
    Jet(Float64(v), Float64(d), Float64(dd))

Base.zero(::Type{Jet}) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = Jet(a - b.v, -b.d, -b.dd)

Base.:*(a::Jet, b::Jet) =
    Jet(a.v * b.v,
        a.d * b.v + a.v * b.d,
        a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    v = 1.0 / a.v
    return Jet(v, -a.d * v^2, 2.0 * a.d^2 * v^3 - a.dd * v^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d / b, a.dd / b)
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    return Jet(a.v^n,
               n * a.v^(n - 1) * a.d,
               n * a.v^(n - 1) * a.dd +
               n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::Jet)
    v = exp(a.v)
    return Jet(v, v * a.d, v * (a.dd + a.d^2))
end

function Base.log(a::Jet)
    return Jet(log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2)
end

function Base.log1p(a::Jet)
    h = 1.0 + a.v
    return Jet(log1p(a.v), a.d / h, a.dd / h - (a.d / h)^2)
end

_value(a::Jet) = a.v
_value(a::Real) = Float64(a)

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and strictly positive"))
    return z
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    z = collect(Float64.(v))
    all(isfinite, z) || throw(ArgumentError("$name must contain finite values"))
    return z
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("Only one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("All component vectors must have the same length"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("Mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && isapprox(sx, 1.0; atol=1.0e-10, rtol=1.0e-8) ||
        throw(ArgumentError("Mole fractions must sum to one"))
    xx ./= sx
    all(z -> z > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size (number of components, number of components)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        kk[i, i] == 0.0 || throw(ArgumentError("kij must have zero diagonal"))
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-14, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, (m=mm, sigma=ss, epsilon=ee), kk
end

function _masses(mass, n)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n || throw(DimensionMismatch("Molar masses must match component count"))
    all(z -> z > 0.0, mm) || throw(ArgumentError("Molar masses must be positive"))
    return mm
end

# Preparations may carry Jet values. Composition is deliberately not
# normalized here: chemical-potential derivatives are unconstrained
# mole-fraction derivatives at fixed molecular number density.
function _prepare(T, x, p, kij)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        s0 += w
        s1 += w * d[i]
        s2 += w * d[i]^2
        s3 += w * d[i]^3
    end
    u = (s0 - 1.0) / s0
    v = u * (s0 - 2.0) / s0
    aa = [A0[j] + u * A1[j] + v * A2[j] for j in 1:7]
    bb = [B0[j] + u * B1[j] + v * B2[j] for j in 1:7]
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * p.sigma[i] + 0.5 * p.sigma[j]
        epsilonij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1.0 - kij[i, j])
        e = epsilonij / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sigmaij^3
        e1 += w * e
        e2 += w * e^2
    end
    b = (pi / 6.0) * N_A * ANGSTROM3 * s3
    isfinite(_value(b)) && _value(b) > 0.0 ||
        throw(DomainError(_value(b), "Parameters exceed the numerical density range"))
    return (mbar=s0, s1=s1, s2=s2, s3=s3, d=d,
            x=x, m=p.m, aa=aa, bb=bb, e1=e1, e2=e2, b=b)
end

function _polynomial(a, z)
    s = a[7]
    for j in 6:-1:1
        s = s * z + a[j]
    end
    return s
end

# Reduced residual Helmholtz energy a = Ares/(N kB T) = Ares_molar/(R T).
function _aeta(eta, c)
    h = 1.0 - eta
    r = c.s1 * c.s2 / (c.mbar * c.s3)
    q = c.s2^3 / (c.mbar * c.s3^2)

    # Algebraic form of A.6 without divisions by small density moments.
    ahs = 3.0 * r * eta / h + q * eta / h^2 +
          (q - 1.0) * log1p(-eta)

    zeta2 = eta * c.s2 / c.s3
    chain = 0.0
    for i in eachindex(c.x)
        contact = 1.0 / h + 1.5 * c.d[i] * zeta2 / h^2 +
                  0.5 * c.d[i]^2 * zeta2^2 / h^3
        chain += c.x[i] * (c.m[i] - 1.0) * log(contact)
    end
    ahc = c.mbar * ahs - chain

    f = (8.0 * eta - 2.0 * eta^2) / h^4
    g = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (h^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + c.mbar * f + (1.0 - c.mbar) * g)
    I1 = _polynomial(c.aa, eta)
    I2 = _polynomial(c.bb, eta)
    number_A3 = (6.0 / pi) * eta / c.s3
    adisp = -2.0 * pi * number_A3 * I1 * c.e1 -
            pi * number_A3 * c.mbar * C1 * I2 * c.e2
    return ahc + adisp
end

function _kernel(T, rho, x, p, kij)
    c = _prepare(T, x, p, kij)
    return _aeta(c.b * rho, c)
end

function _azp(T, eta, c)
    a = _aeta(Jet(eta, 1.0), c)
    Z = 1.0 + eta * a.d
    rho = eta / c.b
    P = R * T * rho * Z
    slope = (R * T / c.b) * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    return (eta=eta, rho=rho, P=P, Z=Z, a=a.v, slope=slope)
end

function _raw(T, rho, x, p, kij; cache=nothing, temperature=false)
    c = cache === nothing ? _prepare(T, x, p, kij) : cache
    eta = c.b * rho
    z = _azp(T, eta, c)
    ax = zeros(length(x))
    for k in eachindex(x)
        xd = [Jet(x[j], j == k ? 1.0 : 0.0) for j in eachindex(x)]
        ax[k] = _kernel(T, rho, xd, p, kij).d
    end
    weighted_ax = sum(x .* ax)
    mu = [z.a + z.Z - 1.0 + ax[k] - weighted_ax for k in eachindex(x)]
    aT = temperature ? _kernel(Jet(T, 1.0), rho, x, p, kij).d : NaN
    return (rho=rho, eta=eta, P=z.P, Z=z.Z, a=z.a,
            mu=mu, aT=aT, dP_drho=z.slope * c.b)
end

function _unique_sorted(values)
    a = sort(collect(Float64.(values)))
    out = Float64[]
    for v in a
        if isempty(out) ||
           abs(v - out[end]) > 64.0 * eps(Float64) * max(abs(v), abs(out[end]), 1.0e-300)
            push!(out, v)
        end
    end
    return out
end

function _bisect(f, left, right; atol=0.0, maxiter=180)
    a = Float64(left)
    b = Float64(right)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(DomainError((fa, fb), "Nonfinite bracket values"))
    abs(fa) <= atol && return a
    abs(fb) <= atol && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("Root is not bracketed"))
    best = abs(fa) < abs(fb) ? a : b
    best_f = min(abs(fa), abs(fb))
    for iteration in 1:maxiter
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && break
        fm = f(mid)
        isfinite(fm) || throw(DomainError(fm, "Nonfinite root residual"))
        if abs(fm) < best_f
            best = mid
            best_f = abs(fm)
        end
        abs(fm) <= atol && return mid
        if signbit(fa) == signbit(fm)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
        b - a <= 4.0 * eps(Float64) * max(abs(mid), 1.0e-300) && break
    end
    return best
end

function _golden_minimum(f, left, right)
    a = Float64(left)
    b = Float64(right)
    t = (sqrt(5.0) - 1.0) / 2.0
    u = b - t * (b - a)
    v = a + t * (b - a)
    fu = f(u)
    fv = f(v)
    for iteration in 1:44
        if fu <= fv
            b = v
            v = u
            fv = fu
            u = b - t * (b - a)
            fu = f(u)
        else
            a = u
            u = v
            fu = fv
            v = a + t * (b - a)
            fv = f(v)
        end
    end
    return fu <= fv ? u : v
end

# Find pressure extrema, including narrow negative-slope regions near
# criticality by refining local minima of the pressure derivative.
function _turning_points(T, c)
    grid = _unique_sorted(vcat(
        [0.0],
        exp.(range(log(1.0e-14), log(0.08); length=90)),
        collect(range(0.0001, ETA_MAX; length=513))))
    slope(z) = _azp(T, z, c).slope
    slopes = [slope(z) for z in grid]
    all(isfinite, slopes) ||
        throw(DomainError(slopes, "Nonfinite pressure derivative"))
    extra = Float64[]
    for j in 2:(length(grid) - 1)
        if slopes[j] <= slopes[j - 1] && slopes[j] <= slopes[j + 1] &&
           (slopes[j] < slopes[j - 1] || slopes[j] < slopes[j + 1])
            push!(extra, _golden_minimum(slope, grid[j - 1], grid[j + 1]))
        end
    end
    grid = _unique_sorted(vcat(grid, extra))
    slopes = [slope(z) for z in grid]
    turns = Float64[]
    for j in 1:(length(grid) - 1)
        slopes[j] == 0.0 && push!(turns, grid[j])
        if signbit(slopes[j]) != signbit(slopes[j + 1])
            push!(turns, _bisect(slope, grid[j], grid[j + 1]))
        end
    end
    return _unique_sorted([z for z in turns if 0.0 < z < ETA_MAX])
end

function _pressure_root(T, P, c, left, right)
    f(z) = _azp(T, z, c).P - P
    a = Float64(left)
    b = Float64(right)
    fa = f(a)
    fb = f(b)
    atol = 2.0e-12 * P
    abs(fa) <= atol && return a
    abs(fb) <= atol && return b
    ideal_eta = P * c.b / (R * T)
    if a < ideal_eta < b
        fg = f(ideal_eta)
        abs(fg) <= atol && return ideal_eta
        if signbit(fg) == signbit(fa)
            a = ideal_eta
        else
            b = ideal_eta
        end
    end
    return _bisect(f, a, b; atol=atol)
end

function _rootset(T, P, c, turns)
    knots = _unique_sorted(vcat([0.0], turns, [ETA_MAX]))
    roots = NamedTuple[]
    tolerance = max(2.0e-8 * P, 256.0 * eps(Float64) * R * T / c.b)
    for j in 1:(length(knots) - 1)
        left = knots[j]
        right = knots[j + 1]
        fl = _azp(T, left, c).P - P
        fr = _azp(T, right, c).P - P
        isfinite(fl) && isfinite(fr) || continue
        eta = if fl == 0.0
            left
        elseif fr == 0.0
            right
        elseif signbit(fl) != signbit(fr)
            _pressure_root(T, P, c, left, right)
        else
            continue
        end
        eta > 0.0 || continue
        z = _azp(T, eta, c)
        if isfinite(z.P) && isfinite(z.a) && isfinite(z.Z) &&
           z.Z > 0.0 && z.slope > 0.0 && abs(z.P - P) <= tolerance
            if all(r -> abs(r.eta - eta) >
                         64.0 * eps(Float64) * max(eta, r.eta), roots)
                push!(roots, z)
            end
        end
    end
    sort!(roots; by=r -> r.rho)
    return roots
end

function _failed_state(n, message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
            mu_res_over_RT=fill(NaN, n), P_Pa=NaN, eta=NaN,
            converged=false, diagnostic=message)
end

_numerical_error(e) = e isa DomainError || e isa OverflowError

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at a specified molar density. Zero density
returns the vacuum/ideal-gas limit. Negative EOS pressures are returned
without a fugacity calculation; convergence here means successful EOS
evaluation, not thermodynamic stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p, kk = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, p, kk)
    eta = c.b * rho
    0.0 <= eta < ETA_LIMIT ||
        throw(DomainError(eta, "Density exceeds the physical segment packing range"))
    z = _azp(T, eta, c)
    ok = all(isfinite, (z.P, z.Z, z.a, z.slope))
    return (P_Pa=ok ? z.P : NaN, Z=ok ? z.Z : NaN,
            Ares_J_mol=ok ? R * T * z.a : NaN,
            eta=eta, dP_drho=ok ? z.slope * c.b : NaN,
            mechanically_stable=ok && z.slope > 0.0,
            converged=ok,
            diagnostic=ok ? "EOS evaluated" : "Nonfinite EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "stable", "vapor", or "liquid". The stable choice minimizes Gibbs
energy among mechanically stable homogeneous roots at the given composition.

Sres_J_mol_K uses an ideal gas at the same T and density, matching the
supplied public reference rows. Sres_PT_J_mol_K additionally includes
R*log(Z), giving the ideal-gas reference at the same T and P.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p, kk = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    try
        c = _prepare(T, xx, p, kk)
        turns = _turning_points(T, c)
        roots = _rootset(T, P, c, turns)
        isempty(roots) &&
            return _failed_state(length(xx), "No admissible pressure root found")
        root = if phase == "vapor"
            first(roots)
        elseif phase == "liquid"
            last(roots)
        else
            g = [r.a + r.Z - 1.0 - log(r.Z) for r in roots]
            roots[argmin(g)]
        end
        raw = _raw(T, root.rho, xx, p, kk; cache=c, temperature=true)
        lnphi = raw.mu .- log(raw.Z)
        A = R * T * raw.a
        H = -R * T^2 * raw.aT + R * T * (raw.Z - 1.0)
        S = -R * (raw.a + T * raw.aT)
        SPT = S + R * log(raw.Z)
        all(isfinite, (A, H, S, SPT, raw.rho, raw.Z)) &&
            all(isfinite, lnphi) ||
            return _failed_state(length(xx), "Nonfinite state properties")
        return (rho_mol_m3=raw.rho,
                rho_mass_kg_m3=raw.rho * sum(xx .* masses) / 1000.0,
                Z=raw.Z, Ares_J_mol=A, Hres_J_mol=H,
                Sres_J_mol_K=S, Sres_PT_J_mol_K=SPT,
                lnphi=lnphi, mu_res_over_RT=raw.mu,
                P_Pa=raw.P, eta=raw.eta, root_count=length(roots),
                converged=true, diagnostic="Pressure root and properties converged")
    catch e
        _numerical_error(e) || rethrow()
        return _failed_state(length(xx), "Numerical range or root evaluation failure")
    end
end

_subset(p, i) = (m=[p.m[i]], sigma=[p.sigma[i]], epsilon=[p.epsilon[i]])

function _failed_saturation()
    return (P_Pa=NaN, rho_liquid_mol_m3=NaN,
            rho_vapor_mol_m3=NaN, converged=false)
end

# Pure-fluid saturation supplies binary initial guesses and endpoint results.
function _saturation(T, p)
    try
        x = [1.0]
        kk = zeros(1, 1)
        c = _prepare(T, x, p, kk)
        turns = _turning_points(T, c)
        length(turns) >= 2 || return _failed_saturation()
        pmax = _azp(T, first(turns), c).P
        pmin = _azp(T, last(turns), c).P
        pmax > max(pmin, 0.0) || return _failed_saturation()
        span = pmax - max(pmin, 0.0)
        lo = max(pmin + 1.0e-8 * span, pmax * 1.0e-12, 1.0e-12)
        hi = pmax - 1.0e-8 * span
        0.0 < lo < hi || return _failed_saturation()

        function delta(P)
            roots = _rootset(T, P, c, turns)
            length(roots) >= 2 || return NaN
            vapor = first(roots)
            liquid = last(roots)
            return liquid.a + liquid.Z - 1.0 - log(liquid.Z) -
                   (vapor.a + vapor.Z - 1.0 - log(vapor.Z))
        end

        function finish(P)
            roots = _rootset(T, P, c, turns)
            length(roots) >= 2 || return _failed_saturation()
            vapor = first(roots)
            liquid = last(roots)
            ok = liquid.rho > vapor.rho * 1.0001 &&
                 isfinite(delta(P)) && abs(delta(P)) < 2.0e-7
            ok || return _failed_saturation()
            return (P_Pa=P, rho_liquid_mol_m3=liquid.rho,
                    rho_vapor_mol_m3=vapor.rho, converged=true)
        end

        previous_P = NaN
        previous_f = NaN
        for P in exp.(range(log(lo), log(hi); length=85))
            f = delta(P)
            isfinite(f) || continue
            abs(f) < 2.0e-10 && return finish(P)
            if isfinite(previous_f) && signbit(f) != signbit(previous_f)
                logroot = _bisect(z -> delta(exp(z)),
                                  log(previous_P), log(P); atol=1.0e-11)
                return finish(exp(logroot))
            end
            previous_P = P
            previous_f = f
        end
        return _failed_saturation()
    catch e
        _numerical_error(e) || rethrow()
        return _failed_saturation()
    end
end

function _logistic_pair(z)
    if z >= 0.0
        t = exp(-z)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(z)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _normalized_logweights(z)
    a = maximum(z)
    w = exp.(z .- a)
    return w ./ sum(w)
end

# The chemical-potential residual uses log(rho*x) + mu_res/(RT).
# This is equivalent to equality of log(P*x*phi) at convergence, but
# stays well defined when a trial liquid pressure is negative.
function _bubble_residual(u, T, x, p, kk, cL, pressure_scale)
    all(isfinite, u) || return nothing
    u[1] - u[2] > log(1.0001) || return nothing
    rhoL = exp(u[1])
    rhoV = exp(u[2])
    isfinite(rhoL) && isfinite(rhoV) && rhoV > 0.0 || return nothing
    y = _logistic_pair(u[3])
    all(z -> isfinite(z) && z > 0.0, y) || return nothing
    try
        cV = _prepare(T, y, p, kk)
        etaL = cL.b * rhoL
        etaV = cV.b * rhoV
        0.0 < etaL < ETA_MAX && 0.0 < etaV < ETA_MAX || return nothing
        L = _raw(T, rhoL, x, p, kk; cache=cL)
        V = _raw(T, rhoV, y, p, kk; cache=cV)
        L.dP_drho > 0.0 && V.dP_drho > 0.0 || return nothing
        all(isfinite, L.mu) && all(isfinite, V.mu) || return nothing
        isfinite(L.P) && isfinite(V.P) || return nothing
        difference = u[1] - u[2]
        residual = [(L.P - V.P) / pressure_scale,
                    difference + log(x[1]) - log(y[1]) + L.mu[1] - V.mu[1],
                    difference + log(x[2]) - log(y[2]) + L.mu[2] - V.mu[2]]
        all(isfinite, residual) || return nothing
        return (residual=residual, L=L, V=V, y=y)
    catch e
        _numerical_error(e) || rethrow()
        return nothing
    end
end

function _bubble_try(initial, T, x, p, kk, cL, pressure_scale)
    u = copy(initial)
    f(z) = _bubble_residual(z, T, x, p, kk, cL, pressure_scale)
    for iteration in 1:100
        current = f(u)
        current === nothing && return nothing
        r = current.residual
        pressure = 0.5 * (current.L.P + current.V.P)
        ptol = max(2.0e-8 * max(abs(pressure), 1.0),
                   256.0 * eps(Float64) * pressure_scale)
        if pressure > 0.0 && abs(current.L.P - current.V.P) <= ptol &&
           max(abs(r[2]), abs(r[3])) < 2.0e-8
            return (P=pressure, rhoL=current.L.rho, rhoV=current.V.rho,
                    y=current.y)
        end
        J = zeros(3, 3)
        for j in 1:3
            h = 2.0e-5
            found = false
            for shrink in 1:9
                up = copy(u)
                um = copy(u)
                up[j] += h
                um[j] -= h
                fp = f(up)
                fm = f(um)
                if fp !== nothing && fm !== nothing
                    J[:, j] = (fp.residual .- fm.residual) ./ (2.0 * h)
                    found = true
                    break
                elseif fp !== nothing
                    J[:, j] = (fp.residual .- r) ./ h
                    found = true
                    break
                elseif fm !== nothing
                    J[:, j] = (r .- fm.residual) ./ h
                    found = true
                    break
                end
                h *= 0.25
            end
            found || return nothing
        end
        all(isfinite, J) || return nothing
        step = try
            J \ (-r)
        catch e
            e isa LinearAlgebra.SingularException || rethrow()
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs.(step))
        largest > 2.0 && (step .*= 2.0 / largest)
        oldnorm = maximum(abs.(r))
        accepted = false
        alpha = 1.0
        for backtrack in 1:26
            trial_u = u .+ alpha .* step
            trial = f(trial_u)
            if trial !== nothing &&
               maximum(abs.(trial.residual)) < oldnorm * (1.0 - 1.0e-4 * alpha)
                u = trial_u
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, diagnostic=message)
end

# Independently check the candidate using the requested liquid and vapor
# pressure roots. This also excludes same-branch, nearly identical-density
# solutions of the equilibrium equations.
function _finish_bubble(candidate, T, x, p, kk, cL, turnsL)
    candidate === nothing && return nothing
    P = candidate.P
    y = candidate.y ./ sum(candidate.y)
    isfinite(P) && P > 0.0 && all(z -> z > 0.0, y) || return nothing
    cV = _prepare(T, y, p, kk)
    turnsV = _turning_points(T, cV)
    rootsL = _rootset(T, P, cL, turnsL)
    rootsV = _rootset(T, P, cV, turnsV)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    rhoL = last(rootsL).rho
    rhoV = first(rootsV).rho
    rhoL > rhoV * 1.0001 || return nothing
    isapprox(rhoL, candidate.rhoL; rtol=2.0e-5, atol=0.0) || return nothing
    isapprox(rhoV, candidate.rhoV; rtol=2.0e-5, atol=0.0) || return nothing
    L = _raw(T, rhoL, x, p, kk; cache=cL)
    V = _raw(T, rhoV, y, p, kk; cache=cV)
    lnL = L.mu .- log(L.Z)
    lnV = V.mu .- log(V.Z)
    mismatch = log.(x) .+ lnL .- log.(y) .- lnV
    maximum(abs.(mismatch)) < 1.0e-7 || return nothing
    return (P_Pa=P, y_vapor=y,
            rho_liquid_mol_m3=rhoL, rho_vapor_mol_m3=rhoV,
            converged=true, diagnostic="Pressure and fugacity equilibrium converged")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal bubble point. Pure-composition endpoints use
pure-fluid saturation. Returns converged=false if distinct coexistence
cannot be established, including unresolved critical coalescence.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p, kk = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    if any(iszero, x)
        active = findfirst(z -> z > 0.0, x)
        sat = _saturation(T, _subset(p, active))
        sat.converged ||
            return _failed_bubble("Pure endpoint has no resolved saturation state")
        return (P_Pa=sat.P_Pa, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
                converged=true, diagnostic="Pure-component saturation endpoint")
    end
    try
        cL = _prepare(T, x, p, kk)
        turnsL = _turning_points(T, cL)
        pressure_scale = R * T / cL.b
        pure = [_saturation(T, _subset(p, i)) for i in 1:2]

        # Saturation-derived guesses where possible. The generic fallback
        # is used only to initialize iteration, never to return properties.
        logps = [pure[i].converged ? log(pure[i].P_Pa) :
                 log(pressure_scale) - 3.0 * p.m[i] * p.epsilon[i] / T - 2.0
                 for i in 1:2]
        lw = log.(x) .+ logps
        yfirst = _normalized_logweights(lw)
        peak = maximum(lw)
        Pfirst = exp(peak + log(sum(exp.(lw .- peak))))
        yvol = _normalized_logweights(log.(x) .-
                                      2.0 .* p.m .* p.epsilon ./ T)
        ys = Vector{Float64}[]
        for y in (yfirst, yvol, x, [0.01, 0.99], [0.1, 0.9],
                  [0.5, 0.5], [0.9, 0.1], [0.99, 0.01])
            all(z -> isfinite(z) && z > 0.0, y) || continue
            if all(z -> maximum(abs.(z .- y)) > 1.0e-10, ys)
                push!(ys, copy(y ./ sum(y)))
            end
        end
        pressures = Float64[]
        for P in vcat([Pfirst, 0.3 * Pfirst, 3.0 * Pfirst],
                      pressure_scale .* [1.0e-8, 1.0e-6, 1.0e-4,
                                         1.0e-3, 1.0e-2, 0.05, 0.15])
            isfinite(P) && P > 0.0 || continue
            all(q -> abs(log(P / q)) > 1.0e-8, pressures) && push!(pressures, P)
        end

        for y in ys
            cV = _prepare(T, y, p, kk)
            turnsV = _turning_points(T, cV)
            logit = log(y[1]) - log(y[2])
            for P in pressures
                rootsL = _rootset(T, P, cL, turnsL)
                rootsV = _rootset(T, P, cV, turnsV)
                isempty(rootsL) && continue
                isempty(rootsV) && continue
                rhoL = last(rootsL).rho
                rhoV = first(rootsV).rho
                rhoL > rhoV * 1.0001 || continue
                initial = [log(rhoL), log(rhoV), logit]
                candidate = _bubble_try(initial, T, x, p, kk, cL, pressure_scale)
                result = _finish_bubble(candidate, T, x, p, kk, cL, turnsL)
                result !== nothing && return result
            end
        end

        # Additional density seeds cover cases with a supercritical pure
        # component or a poor pressure/composition starting estimate.
        for y in ys
            cV = _prepare(T, y, p, kk)
            for etaL in (0.35, 0.45, 0.55, 0.65),
                etaV in (1.0e-5, 0.001, 0.02)
                rhoL = etaL / cL.b
                rhoV = etaV / cV.b
                rhoL > rhoV * 1.0001 || continue
                initial = [log(rhoL), log(rhoV), log(y[1]) - log(y[2])]
                candidate = _bubble_try(initial, T, x, p, kk, cL, pressure_scale)
                result = _finish_bubble(candidate, T, x, p, kk, cL, turnsL)
                result !== nothing && return result
            end
        end
        return _failed_bubble("No distinct liquid-vapor equilibrium converged")
    catch e
        _numerical_error(e) || rethrow()
        return _failed_bubble("Numerical range or coexistence evaluation failure")
    end
end

end # module PCSAFT