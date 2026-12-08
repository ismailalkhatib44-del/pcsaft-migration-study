module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-10)

# Gross's full-precision constants. Each row contains the three
# coefficients for one power of packing fraction, starting at power zero.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675),
)

# Small first-order forward differentiation type. No external AD package
# is used. Density differentiation of the analytical Z expression supplies
# the pressure slope; temperature and composition differentiation of a
# supplies caloric properties and chemical potentials.
struct Dual{N} <: Number
    v::Float64
    d::NTuple{N,Float64}
end

_seed(v::Real, i::Int, ::Val{N}) where {N} =
    Dual{N}(Float64(v), ntuple(j -> j == i ? 1.0 : 0.0, N))

Base.zero(::Type{Dual{N}}) where {N} =
    Dual{N}(0.0, ntuple(_ -> 0.0, N))
Base.one(::Type{Dual{N}}) where {N} =
    Dual{N}(1.0, ntuple(_ -> 0.0, N))
Base.zero(a::Dual{N}) where {N} = zero(Dual{N})
Base.one(a::Dual{N}) where {N} = one(Dual{N})

Base.:+(a::Dual{N}, b::Dual{N}) where {N} =
    Dual{N}(a.v + b.v, ntuple(i -> a.d[i] + b.d[i], N))
Base.:+(a::Dual{N}, b::Real) where {N} =
    Dual{N}(a.v + b, a.d)
Base.:+(a::Real, b::Dual) = b + a
Base.:-(a::Dual{N}) where {N} =
    Dual{N}(-a.v, ntuple(i -> -a.d[i], N))
Base.:-(a::Dual, b::Dual) = a + (-b)
Base.:-(a::Dual, b::Real) = a + (-b)
Base.:-(a::Real, b::Dual) = a + (-b)
Base.:*(a::Dual{N}, b::Dual{N}) where {N} =
    Dual{N}(a.v * b.v,
            ntuple(i -> a.d[i] * b.v + a.v * b.d[i], N))
Base.:*(a::Dual{N}, b::Real) where {N} =
    Dual{N}(a.v * b, ntuple(i -> a.d[i] * b, N))
Base.:*(a::Real, b::Dual) = b * a

function Base.inv(a::Dual{N}) where {N}
    v = inv(a.v)
    return Dual{N}(v, ntuple(i -> -a.d[i] * v * v, N))
end

Base.:/(a::Dual, b::Dual) = a * inv(b)
Base.:/(a::Dual, b::Real) = a * inv(b)
Base.:/(a::Real, b::Dual) = a * inv(b)

function Base.:^(a::Dual{N}, n::Integer) where {N}
    n == 0 && return one(a)
    n == 1 && return a
    v = a.v^n
    scale = n * a.v^(n - 1)
    return Dual{N}(v, ntuple(i -> scale * a.d[i], N))
end

function Base.exp(a::Dual{N}) where {N}
    v = exp(a.v)
    return Dual{N}(v, ntuple(i -> v * a.d[i], N))
end

Base.log(a::Dual{N}) where {N} =
    Dual{N}(log(a.v), ntuple(i -> a.d[i] / a.v, N))
Base.log1p(a::Dual{N}) where {N} =
    Dual{N}(log1p(a.v), ntuple(i -> a.d[i] / (1.0 + a.v), N))
Base.isfinite(a::Dual) = isfinite(a.v) && all(isfinite, a.d)

_value(a::Real) = Float64(a)
_value(a::Dual) = a.v

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    mass::Vector{Float64}
    kij::Matrix{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    a = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numeric values"))
    end
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite values"))
    return a
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    a = Float64(v)
    isfinite(a) && a > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return a
end

function _nonnegative(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    a = Float64(v)
    isfinite(a) && a >= 0.0 ||
        throw(ArgumentError("$name must be finite and nonnegative"))
    return a
end

function _parameters(m, sigma, epsilon, mass, kij)
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(mv)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter dimensions must agree"))
    mw = mass === nothing ? ones(n) : _vector(mass, "molar_mass_g_mol")
    length(mw) == n ||
        throw(ArgumentError("molar mass dimensions must agree"))
    all(a -> a > 0.0, mv) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(a -> a > 0.0, sv) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(a -> a >= 0.0, ev) ||
        throw(ArgumentError("energy parameters must be nonnegative"))
    all(a -> a > 0.0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions n by n"))
    k = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, k) ||
        throw(ArgumentError("kij must contain finite values"))
    for i in 1:n
        abs(k[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        k[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(k[i, j], k[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * (k[i, j] + k[j, i])
            k[i, j] = v
            k[j, i] = v
        end
    end
    pair1 = zeros(n, n)
    pair2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = 0.5 * (sv[i] + sv[j])
        eij = (1.0 - k[i, j]) * sqrt(ev[i]) * sqrt(ev[j])
        prefactor = mv[i] * mv[j] * sij^3
        pair1[i, j] = prefactor * eij
        pair2[i, j] = prefactor * eij^2
    end
    return Parameters(mv, sv, ev, mw, k, pair1, pair2)
end

function _composition(x, n)
    xv = _vector(x, "x")
    length(xv) == n ||
        throw(ArgumentError("composition dimensions must agree"))
    all(a -> a >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xv)
    s > 0.0 && abs(s - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xv ./ s
end

# Context preparation also accepts independent dual-valued mole fractions.
# It intentionally does not renormalize them when taking derivatives.
function _context(T, x, p::Parameters)
    n = length(p.m)
    d = [p.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T)) for i in 1:n]
    moments = ntuple(j ->
        (pi / 6.0) *
        sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    mbar = sum(x[i] * p.m[i] for i in 1:n)
    f1 = 1.0 - 1.0 / mbar
    f2 = f1 * (1.0 - 2.0 / mbar)
    apar = ntuple(j -> AP[j][1] + f1 * AP[j][2] + f2 * AP[j][3], 7)
    bpar = ntuple(j -> BP[j][1] + f1 * BP[j][2] + f2 * BP[j][3], 7)
    order1 = sum(x[i] * x[j] * p.pair1[i, j]
                 for i in 1:n, j in 1:n) / T
    order2 = sum(x[i] * x[j] * p.pair2[i, j]
                 for i in 1:n, j in 1:n) / T^2
    t3 = moments[4]
    return (
        T=T, x=x, m=p.m, d=d, mbar=mbar, t3=t3,
        ceta=t3 * NUMBER_DENSITY_FACTOR,
        r0=moments[1] / t3,
        r1=moments[2] / t3,
        r2=moments[3] / t3,
        apar=apar, bpar=bpar, order1=order1, order2=order2,
    )
end

function _poly(coefficients, eta, weighted::Bool=false)
    v = coefficients[7] * (weighted ? 7.0 : 1.0)
    for j in 6:-1:1
        v = v * eta + coefficients[j] * (weighted ? Float64(j) : 1.0)
    end
    return v
end

# a is Ares/(RT), and Z includes the ideal-gas contribution.
# Moment ratios remove all divisions by density from the hard-sphere
# free energy. This form also evaluates the exact zero-density limit.
function _at_eta(c, eta)
    q = 1.0 - eta
    z2 = eta * c.r2
    hs = 3.0 * eta * c.r1 * c.r2 / (c.r0 * q) +
         eta * c.r2^3 / (c.r0 * q^2) +
         (c.r2^3 / c.r0 - 1.0) * log1p(-eta)
    zhs = eta / q +
          3.0 * eta * c.r1 * c.r2 / (c.r0 * q^2) +
          eta^2 * c.r2^3 * (3.0 - eta) / (c.r0 * q^3)
    hc = c.mbar * hs
    zhc = c.mbar * zhs
    for i in eachindex(c.m)
        b = 0.5 * c.d[i] * z2
        gm = eta / q + 3.0 * b / q^2 + 2.0 * b^2 / q^3
        g = 1.0 + gm
        rhodg = eta / q^2 +
                3.0 * b / q^2 + 6.0 * b * eta / q^3 +
                4.0 * b^2 / q^3 + 6.0 * b^2 * eta / q^4
        chainweight = c.x[i] * (c.m[i] - 1.0)
        hc = hc - chainweight * log1p(gm)
        zhc = zhc - chainweight * rhodg / g
    end
    I1 = _poly(c.apar, eta)
    I2 = _poly(c.bpar, eta)
    eI1 = _poly(c.apar, eta, true)
    eI2 = _poly(c.bpar, eta, true)
    aa = (8.0 * eta - 2.0 * eta^2) / q^4
    bb = (20.0 * eta - 27.0 * eta^2 +
          12.0 * eta^3 - 2.0 * eta^4) / (q * (2.0 - eta))^2
    # The reciprocal is the documented correction to paper equation A.11.
    C1 = inv(1.0 + c.mbar * aa + (1.0 - c.mbar) * bb)
    C2 = -C1^2 * (
        c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / q^5 +
        (1.0 - c.mbar) *
        (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
        (q * (2.0 - eta))^3
    )
    rho_number_A3 = eta / c.t3
    disp = -2.0 * pi * rho_number_A3 * I1 * c.order1 -
           pi * rho_number_A3 * c.mbar * C1 * I2 * c.order2
    zdisp = -2.0 * pi * rho_number_A3 * eI1 * c.order1 -
            pi * rho_number_A3 * c.mbar * c.order2 *
            (C1 * eI2 + C2 * eta * I2)
    return (a=hc + disp, Z=1.0 + zhc + zdisp)
end

_pressure_eta(c, eta) =
    (eta / c.ceta) * R * c.T * _at_eta(c, eta).Z

function _pressure_gradient(c, eta)
    z = _at_eta(c, _seed(eta, 1, Val(1))).Z
    return z.v + eta * z.d[1]
end

# Safeguarded secant/bisection. A result is accepted only when its
# function residual meets tolerance, including at machine resolution.
function _bracket(f, a, b; ftol=5.0e-12, maxiter=180)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) || return (NaN, false)
    abs(fa) <= ftol && return (a, true)
    abs(fb) <= ftol && return (b, true)
    signbit(fa) != signbit(fb) || return (NaN, false)
    for _ in 1:maxiter
        width = b - a
        mid = a + 0.5 * width
        trial = a - fa * width / (fb - fa)
        if isfinite(trial) &&
           a + 0.15 * width < trial < b - 0.15 * width
            mid = trial
        end
        fm = f(mid)
        if !isfinite(fm)
            mid = a + 0.5 * width
            fm = f(mid)
            isfinite(fm) || return (NaN, false)
        end
        abs(fm) <= ftol && return (mid, true)
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        if b - a <= 8.0 * eps(Float64) *
                    max(abs(a), abs(b), 1.0e-300)
            best, residual = abs(fa) <= abs(fb) ? (a, fa) : (b, fb)
            return (best, abs(residual) <= 10.0 * ftol)
        end
    end
    best, residual = abs(fa) <= abs(fb) ? (a, fa) : (b, fb)
    return (best, abs(residual) <= 10.0 * ftol)
end

function _distinct(values)
    sort!(values)
    out = Float64[]
    for v in values
        isfinite(v) || continue
        if isempty(out) ||
           abs(v - out[end]) >
           1.0e-10 * max(abs(v), abs(out[end]), 1.0e-12)
            push!(out, v)
        end
    end
    return out
end

function _minimum(f, a, b)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:60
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
    return fc < fd ? (c, fc) : (d, fd)
end

function _turning_points(c)
    grid = Float64[0.0, ETA_LIMIT]
    append!(grid, range(0.0, ETA_LIMIT; length=401))
    append!(grid, exp.(range(log(1.0e-14), log(ETA_LIMIT); length=97)))
    sort!(grid)
    unique!(grid)
    g = [_pressure_gradient(c, e) for e in grid]
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        ga, gb = g[i], g[i + 1]
        isfinite(ga) && isfinite(gb) || continue
        ga == 0.0 && a > 0.0 && push!(turns, a)
        if signbit(ga) != signbit(gb)
            root, ok = _bracket(e -> _pressure_gradient(c, e), a, b;
                                ftol=1.0e-11)
            ok && push!(turns, root)
        end
    end
    # Search positive local minima too: a narrow negative slope region
    # near a critical point can lie between adjacent sampling points.
    for i in 2:(length(grid) - 1)
        if isfinite(g[i - 1]) && isfinite(g[i]) && isfinite(g[i + 1]) &&
           g[i - 1] > 0.0 && g[i] > 0.0 && g[i + 1] > 0.0 &&
           g[i] <= g[i - 1] && g[i] <= g[i + 1]
            e, ge = _minimum(t -> _pressure_gradient(c, t),
                             grid[i - 1], grid[i + 1])
            if isfinite(ge) && ge < 0.0
                a, oka = _bracket(t -> _pressure_gradient(c, t),
                                  grid[i - 1], e; ftol=1.0e-11)
                b, okb = _bracket(t -> _pressure_gradient(c, t),
                                  e, grid[i + 1]; ftol=1.0e-11)
                oka && push!(turns, a)
                okb && push!(turns, b)
            end
        end
    end
    return _distinct(turns)
end

function _density_roots(c, P, turns)
    boundaries = vcat(0.0, turns, ETA_LIMIT)
    candidates = Float64[]
    f = e -> _pressure_eta(c, e) / P - 1.0
    for i in 1:(length(boundaries) - 1)
        a, b = boundaries[i], boundaries[i + 1]
        fa, fb = f(a), f(b)
        isfinite(fa) && isfinite(fb) || continue
        abs(fa) <= 5.0e-12 && a > 0.0 && push!(candidates, a)
        abs(fb) <= 5.0e-12 && push!(candidates, b)
        signbit(fa) != signbit(fb) || continue

        # Start a gas-root bracket near its ideal-gas density. This avoids
        # losing very dilute roots to an absolute packing-fraction scale.
        if a == 0.0
            hint = (P / (R * c.T)) * c.ceta
            if isfinite(hint) && 0.0 < hint < b
                fh = f(hint)
                if isfinite(fh)
                    if abs(fh) <= 5.0e-12
                        push!(candidates, hint)
                        continue
                    elseif signbit(fh) != signbit(fa)
                        b, fb = hint, fh
                    else
                        a, fa = hint, fh
                        probe = min(2.0 * hint, b)
                        for _ in 1:512
                            probe < b || break
                            fp = f(probe)
                            isfinite(fp) || break
                            if signbit(fp) != signbit(fa)
                                b, fb = probe, fp
                                break
                            end
                            a, fa = probe, fp
                            nextprobe = min(2.0 * probe, b)
                            nextprobe > probe || break
                            probe = nextprobe
                        end
                    end
                end
            end
        end
        root, ok = _bracket(f, a, b)
        ok && push!(candidates, root)
    end
    roots = Float64[]
    for e in _distinct(candidates)
        g = _pressure_gradient(c, e)
        if 0.0 < e <= ETA_LIMIT && isfinite(g) && g > 0.0 &&
           abs(f(e)) <= 1.0e-8
            push!(roots, e)
        end
    end
    return roots
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, eta=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN,
        Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message,
    )
end

function _state_properties(T, rho, x, p)
    n = length(x)
    dimensions = Val(n + 1)
    td = _seed(T, 1, dimensions)
    xd = [_seed(x[i], i + 1, dimensions) for i in 1:n]
    c = _context(td, xd, p)
    o = _at_eta(c, rho * c.ceta)
    a, z = o.a.v, o.Z.v
    at = o.a.d[1]
    ax = [o.a.d[i + 1] for i in 1:n]
    if !all(isfinite, (a, z, at)) || !all(isfinite, ax) || z <= 0.0
        return _failed_state(n, "Nonfinite thermodynamic properties")
    end
    average = sum(x[i] * ax[i] for i in 1:n)
    lnphi = [a + z - 1.0 + ax[i] - average - log(z) for i in 1:n]
    A = R * T * a
    H = R * T * (z - 1.0 - T * at)
    S = -R * (a + T * at)
    SPT = S + R * log(z)
    G = R * T * (a + z - 1.0 - log(z))
    mass_density = rho * sum(x[i] * p.mass[i] for i in 1:n) / 1000.0
    if !all(isfinite, lnphi) ||
       !all(isfinite, (A, H, S, SPT, G, mass_density))
        return _failed_state(n, "Nonfinite thermodynamic properties")
    end
    return (
        rho_mol_m3=rho, rho_mass_kg_m3=mass_density,
        eta=rho * _value(c.ceta), Z=z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=S, Sres_PT_J_mol_K=SPT, Gres_J_mol=G,
        lnphi=lnphi, converged=true, message="",
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous PC-SAFT equation at specified molar density.
Return P_Pa, total Z, Ares_J_mol, and converged. Zero density is allowed
and returns the exact ideal-gas limit. No stability selection is applied.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = _nonnegative(rho_mol_m3, "molar density")
    p = _parameters(m, sigma_A, epsilon_K, nothing, kij)
    xv = _composition(x, length(p.m))
    c = _context(T, xv, p)
    eta = rho * c.ceta
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical domain"))
    o = _at_eta(c, eta)
    pressure = rho * R * T * o.Z
    A = R * T * o.a
    ok = all(isfinite, (pressure, o.Z, A))
    return (
        P_Pa=ok ? pressure : NaN,
        Z=ok ? o.Z : NaN,
        Ares_J_mol=ok ? A : NaN,
        converged=ok,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous root. `phase` is "vapor",
"liquid", or "stable". Stable minimizes Gibbs energy among density roots
at the supplied composition. lnphi contains logarithmic fugacity
coefficients. Sres_J_mol_K uses the fixed-density reference of the public
table; Sres_PT_J_mol_K uses the pressure reference of Appendix A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    xv = _composition(x, length(p.m))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    branch = lowercase(strip(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = _context(T, xv, p)
    if !isfinite(c.ceta) || c.ceta <= 0.0
        return _failed_state(length(xv), "Parameters exceed numerical range")
    end
    turns = _turning_points(c)
    roots = _density_roots(c, P, turns)
    isempty(roots) &&
        return _failed_state(length(xv), "No converged mechanically stable root")
    index = if branch == "vapor"
        1
    elseif branch == "liquid"
        length(roots)
    else
        scores = [begin
            o = _at_eta(c, e)
            o.a + o.Z - 1.0 - log(o.Z)
        end for e in roots]
        argmin(scores)
    end
    eta = roots[index]
    rho = eta / c.ceta
    return _state_properties(T, rho, xv, p)
end

function _component(p, i)
    return _parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]],
                       [p.mass[i]], zeros(1, 1))
end

function _pure_difference(c, P, turns)
    roots = _density_roots(c, P, turns)
    length(roots) >= 2 || return NaN
    v, l = _at_eta(c, roots[1]), _at_eta(c, roots[end])
    v.Z > 0.0 && l.Z > 0.0 || return NaN
    return (l.a + l.Z - 1.0 - log(l.Z)) -
           (v.a + v.Z - 1.0 - log(v.Z))
end

function _saturation(T, p)
    c = _context(T, [1.0], p)
    isfinite(c.ceta) && c.ceta > 0.0 || return nothing
    turns = _turning_points(c)
    length(turns) >= 2 || return nothing
    extrema = [_pressure_eta(c, e) for e in turns]
    positive = sort([v for v in extrema if isfinite(v) && v > 0.0])
    isempty(positive) && return nothing
    top = positive[end]
    logtop = log(top)
    low = max(log(floatmin(Float64)) + 5.0, logtop - 250.0)
    grid = collect(range(low, logtop; length=121))
    for v in positive
        push!(grid, log(v * (1.0 - 1.0e-8)))
        push!(grid, log(v * (1.0 + 1.0e-8)))
    end
    for i in 1:(length(positive) - 1)
        a, b = positive[i], positive[i + 1]
        if b > a
            for fraction in (1.0e-6, 0.5, 1.0 - 1.0e-6)
                push!(grid, log(a + fraction * (b - a)))
            end
        end
    end
    sort!(grid)
    unique!(grid)
    previous = nothing
    for lp in grid
        P = exp(lp)
        f = _pure_difference(c, P, turns)
        if !isfinite(f)
            previous = nothing
            continue
        end
        rootlog = NaN
        found = false
        if abs(f) <= 1.0e-10
            rootlog, found = lp, true
        elseif previous !== nothing
            oldlp, oldf = previous
            if signbit(oldf) != signbit(f)
                rootlog, found = _bracket(
                    z -> _pure_difference(c, exp(z), turns), oldlp, lp;
                    ftol=1.0e-10)
            end
        end
        if found
            Ps = exp(rootlog)
            roots = _density_roots(c, Ps, turns)
            if length(roots) >= 2
                rhoV = roots[1] / c.ceta
                rhoL = roots[end] / c.ceta
                difference = _pure_difference(c, Ps, turns)
                if rhoL > rhoV * (1.0 + 1.0e-5) &&
                   isfinite(difference) && abs(difference) <= 2.0e-8
                    return (
                        P=Ps, rhoL=rhoL, rhoV=rhoV,
                        etaL=roots[end], etaV=roots[1],
                    )
                end
            end
        end
        previous = (lp, f)
    end
    return nothing
end

# Dimensionless residual chemical potentials at fixed molar density.
# They remain usable during a bubble iteration even if the trial pressure
# is negative: the ideal-density term is added separately in the residual.
function _chemical(T, rho, x, p)
    n = length(x)
    dimensions = Val(n)
    xd = [_seed(x[i], i, dimensions) for i in 1:n]
    c = _context(T, xd, p)
    o = _at_eta(c, rho * c.ceta)
    a, z = o.a.v, o.Z.v
    ax = collect(o.a.d)
    average = sum(x[i] * ax[i] for i in 1:n)
    mu = [a + z - 1.0 + ax[i] - average for i in 1:n]
    return (mu=mu, P=rho * R * T * z, Z=z, a=a)
end

function _sigmoid(u)
    if u >= 0.0
        return 1.0 / (1.0 + exp(-u))
    else
        v = exp(u)
        return v / (1.0 + v)
    end
end

function _fractions(u)
    # Compute both fractions independently to preserve a tiny minority
    # fraction when the majority fraction rounds to one.
    y = [_sigmoid(u), _sigmoid(-u)]
    return y ./ sum(y)
end

function _bubble_residual(T, x, p, cL, u)
    all(isfinite, u) || return nothing
    etaL = ETA_LIMIT * _sigmoid(u[1])
    etaV = ETA_LIMIT * _sigmoid(u[2])
    0.0 < etaL < ETA_LIMIT && 0.0 < etaV < ETA_LIMIT ||
        return nothing
    y = _fractions(u[3])
    all(v -> v > 0.0 && isfinite(v), y) || return nothing
    cV = _context(T, y, p)
    rhoL, rhoV = etaL / cL.ceta, etaV / cV.ceta
    isfinite(rhoL) && isfinite(rhoV) &&
        rhoL > rhoV * (1.0 + 1.0e-7) && rhoV > 0.0 ||
        return nothing
    l = _chemical(T, rhoL, x, p)
    v = _chemical(T, rhoV, y, p)
    scale = R * T * sqrt(rhoL) * sqrt(rhoV)
    pressure_residual = (l.P - v.P) / scale
    density_difference = log(rhoL) - log(rhoV)
    r = [
        pressure_residual,
        log(x[1]) - log(y[1]) + density_difference + l.mu[1] - v.mu[1],
        log(x[2]) - log(y[2]) + density_difference + l.mu[2] - v.mu[2],
    ]
    return all(isfinite, r) ? r : nothing
end

function _newton_system(f, initial)
    u = copy(initial)
    r = f(u)
    r === nothing && return nothing
    n = length(u)
    for _ in 1:90
        maximum(abs.(r)) <= 3.0e-12 && return u
        J = zeros(n, n)
        valid = true
        for j in 1:n
            h = 1.0e-5 * max(1.0, abs(u[j]))
            obtained = false
            for _ in 1:8
                up, um = copy(u), copy(u)
                up[j] += h
                um[j] -= h
                rp, rm = f(up), f(um)
                if rp !== nothing && rm !== nothing
                    J[:, j] = (rp - rm) / (2.0 * h)
                    obtained = true
                    break
                elseif rp !== nothing
                    J[:, j] = (rp - r) / h
                    obtained = true
                    break
                elseif rm !== nothing
                    J[:, j] = (r - rm) / h
                    obtained = true
                    break
                end
                h *= 0.5
            end
            if !obtained
                valid = false
                break
            end
        end
        valid && all(isfinite, J) || return nothing
        normold = sum(abs2, r)
        accepted = false
        for damping in (0.0, 1.0e-8, 1.0e-5, 1.0e-2, 1.0)
            step = try
                if damping == 0.0
                    -(J \ r)
                else
                    -(J' * J + damping * Matrix{Float64}(I, n, n)) \
                    (J' * r)
                end
            catch err
                err isa InterruptException && rethrow()
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue
            largest = maximum(abs.(step))
            if largest > 3.0
                step *= 3.0 / largest
            end
            alpha = 1.0
            for _ in 1:20
                candidate = u + alpha * step
                rn = f(candidate)
                if rn !== nothing &&
                   sum(abs2, rn) < normold * (1.0 - 1.0e-4 * alpha)
                    u, r = candidate, rn
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return maximum(abs.(r)) <= 3.0e-12 ? u : nothing
end

function _failed_bubble(n, message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message,
    )
end

function _bubble_seed(cL, cV, etaL, etaV, y)
    etaV = min(etaV, 0.5 * etaL * cV.ceta / cL.ceta)
    if !(isfinite(etaL) && isfinite(etaV) &&
         0.0 < etaL < ETA_LIMIT && 0.0 < etaV < ETA_LIMIT &&
         all(v -> isfinite(v) && v > 0.0, y))
        return nothing
    end
    return [
        log(etaL) - log(ETA_LIMIT - etaL),
        log(etaV) - log(ETA_LIMIT - etaV),
        log(y[1]) - log(y[2]),
    ]
end

function _accept_bubble(T, x, p, cL, turnsL, u)
    y = _fractions(u[3])
    cV = _context(T, y, p)
    etaL = ETA_LIMIT * _sigmoid(u[1])
    etaV = ETA_LIMIT * _sigmoid(u[2])
    rhoL, rhoV = etaL / cL.ceta, etaV / cV.ceta
    l = _chemical(T, rhoL, x, p)
    v = _chemical(T, rhoV, y, p)
    isfinite(l.P) && isfinite(v.P) && l.P > 0.0 && v.P > 0.0 ||
        return nothing
    P = 0.5 * (l.P + v.P)
    abs(l.P - v.P) / P <= 5.0e-8 || return nothing
    rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
    rootsL = _density_roots(cL, P, turnsL)
    rootsV = _density_roots(cV, P, _turning_points(cV))
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    trueL, trueV = rootsL[end] / cL.ceta, rootsV[1] / cV.ceta
    abs(trueL - rhoL) / rhoL <= 2.0e-5 || return nothing
    abs(trueV - rhoV) / rhoV <= 2.0e-5 || return nothing
    trueL > trueV * (1.0 + 1.0e-4) || return nothing
    cl = _chemical(T, trueL, x, p)
    cv = _chemical(T, trueV, y, p)
    cl.Z > 0.0 && cv.Z > 0.0 || return nothing
    residual = [
        log(x[i]) - log(y[i]) + log(trueL) - log(trueV) +
        cl.mu[i] - cv.mu[i] for i in 1:2
    ]
    maximum(abs.(residual)) <= 2.0e-8 || return nothing
    return (
        P_Pa=P, y_vapor=y, rho_liquid_mol_m3=trueL,
        rho_vapor_mol_m3=trueV, converged=true, message="",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a distinct vapor/liquid coexistence point at specified liquid
composition. The binary composition may also be supplied as its first
component's scalar mole fraction. Pure endpoints use a pure saturation
calculation. Failure to locate a verified coexistence point returns
converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    n = length(p.m)
    xin = if x_liquid isa Real
        n == 2 ||
            throw(ArgumentError("scalar liquid composition requires two components"))
        [Float64(x_liquid), 1.0 - Float64(x_liquid)]
    else
        x_liquid
    end
    x = _composition(xin, n)
    active = findall(v -> v > 0.0, x)
    if length(active) == 1
        i = active[1]
        sat = _saturation(T, _component(p, i))
        sat === nothing &&
            return _failed_bubble(n, "No distinct pure-component saturation point")
        y = zeros(n)
        y[i] = 1.0
        return (
            P_Pa=sat.P, y_vapor=y,
            rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
            converged=true, message="",
        )
    end
    n == 2 || return _failed_bubble(n, "A binary liquid composition is required")
    cL = _context(T, x, p)
    isfinite(cL.ceta) && cL.ceta > 0.0 ||
        return _failed_bubble(n, "Parameters exceed numerical range")
    turnsL = _turning_points(cL)

    estimates = Float64[]
    for i in 1:2
        pp = _component(p, i)
        sat = _saturation(T, pp)
        cp = _context(T, [1.0], pp)
        estimate = sat === nothing ? 0.04 * R * T / cp.ceta : sat.P
        push!(estimates, estimate)
    end
    estimateP = sum(x .* estimates)
    ys = Vector{Vector{Float64}}()
    if isfinite(estimateP) && estimateP > 0.0
        ye = x .* estimates ./ estimateP
        all(v -> isfinite(v) && v > 0.0, ye) && push!(ys, ye ./ sum(ye))
    end
    logodds = log(x[1]) - log(x[2])
    contrast = (p.m[2] * p.epsilon[2] - p.m[1] * p.epsilon[1]) / T
    push!(ys, _fractions(clamp(logodds + contrast, -600.0, 600.0)))
    push!(ys, copy(x))
    push!(ys, _fractions(clamp(logodds + 2.0 * contrast, -600.0, 600.0)))
    append!(ys, [[0.1, 0.9], [0.5, 0.5], [0.9, 0.1]])

    seeds = Vector{Vector{Float64}}()
    for y in ys
        cV = _context(T, y, p)
        isfinite(cV.ceta) && cV.ceta > 0.0 || continue
        if isfinite(estimateP) && estimateP > 0.0
            rL = _density_roots(cL, estimateP, turnsL)
            rV = _density_roots(cV, estimateP, _turning_points(cV))
            if !isempty(rL) && !isempty(rV)
                seed = _bubble_seed(cL, cV, rL[end], rV[1], y)
                seed !== nothing && push!(seeds, seed)
            end
        end
        for etaL in (0.45, 0.35, 0.55), etaV in (0.005, 0.03, 0.0002, 0.12)
            seed = _bubble_seed(cL, cV, etaL, etaV, y)
            seed !== nothing && push!(seeds, seed)
        end
    end
    f = u -> _bubble_residual(T, x, p, cL, u)
    for seed in seeds
        u = _newton_system(f, seed)
        u === nothing && continue
        result = _accept_bubble(T, x, p, cL, turnsL, u)
        result !== nothing && return result
    end
    return _failed_bubble(n, "No verified distinct vapor/liquid bubble point")
end

end