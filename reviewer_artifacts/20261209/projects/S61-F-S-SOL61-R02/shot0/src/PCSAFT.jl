module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1 - 1.0e-10)

# Gross and Sadowski (2001), Table 1. Indices correspond to powers 0:6.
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

# A small, internal second-order forward differentiation type.
# Independent coordinates are T, molar density, and unconstrained mole fractions.
struct _Jet
    v::Float64
    g::Vector{Float64}
    h::Matrix{Float64}
end

function _seed(v::Real, n::Int, k::Int)
    g = zeros(n)
    g[k] = 1.0
    return _Jet(Float64(v), g, zeros(n, n))
end

function _constant(v::Real, n::Int)
    return _Jet(Float64(v), zeros(n), zeros(n, n))
end

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.g + b.g, a.h + b.h)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.g, a.h)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.g, -a.h)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

function Base.:*(a::_Jet, b::_Jet)
    h = b.v * a.h + a.v * b.h +
        a.g * transpose(b.g) + b.g * transpose(a.g)
    return _Jet(a.v * b.v, b.v * a.g + a.v * b.g, h)
end

Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, a.g * b, a.h * b)
Base.:*(a::Real, b::_Jet) = b * a

function _unary(a::_Jet, v::Real, d1::Real, d2::Real)
    return _Jet(Float64(v), d1 * a.g,
                d1 * a.h + d2 * (a.g * transpose(a.g)))
end

Base.inv(a::_Jet) = _unary(a, inv(a.v), -inv(a.v^2), 2 / a.v^3)
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return _constant(1.0, length(a.g))
    n == 1 && return a
    return _unary(a, a.v^n, n * a.v^(n - 1),
                  n * (n - 1) * a.v^(n - 2))
end

Base.log(a::_Jet) = _unary(a, log(a.v), inv(a.v), -inv(a.v^2))
Base.log1p(a::_Jet) = _unary(a, log1p(a.v), inv(1 + a.v), -inv((1 + a.v)^2))
Base.exp(a::_Jet) = _unary(a, exp(a.v), exp(a.v), exp(a.v))

# Allocation-free first derivatives for locating isotherm extrema.
struct _Slope
    v::Float64
    d::Float64
end

Base.:+(a::_Slope, b::_Slope) = _Slope(a.v + b.v, a.d + b.d)
Base.:+(a::_Slope, b::Real) = _Slope(a.v + b, a.d)
Base.:+(a::Real, b::_Slope) = b + a
Base.:-(a::_Slope) = _Slope(-a.v, -a.d)
Base.:-(a::_Slope, b::_Slope) = a + (-b)
Base.:-(a::_Slope, b::Real) = a + (-b)
Base.:-(a::Real, b::_Slope) = a + (-b)
Base.:*(a::_Slope, b::_Slope) = _Slope(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_Slope, b::Real) = _Slope(a.v * b, a.d * b)
Base.:*(a::Real, b::_Slope) = b * a
Base.inv(a::_Slope) = _Slope(inv(a.v), -a.d / a.v^2)
Base.:/(a::_Slope, b::_Slope) = a * inv(b)
Base.:/(a::_Slope, b::Real) = a * inv(b)
Base.:/(a::Real, b::_Slope) = a * inv(b)

function Base.:^(a::_Slope, n::Integer)
    n == 0 && return _Slope(1.0, 0.0)
    n == 1 && return a
    return _Slope(a.v^n, n * a.v^(n - 1) * a.d)
end

Base.log(a::_Slope) = _Slope(log(a.v), a.d / a.v)
Base.log1p(a::_Slope) = _Slope(log1p(a.v), a.d / (1 + a.v))
Base.exp(a::_Slope) = _Slope(exp(a.v), exp(a.v) * a.d)

struct _Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(v::Real, name::AbstractString)
    z = Float64(v)
    isfinite(z) && z > 0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _positive_vector(v, name::AbstractString, n::Int)
    a = Float64.(collect(v))
    length(a) == n || throw(ArgumentError("$name has the wrong length"))
    all(z -> isfinite(z) && z > 0, a) ||
        throw(ArgumentError("$name entries must be finite and positive"))
    return a
end

function _inputs(x, m, sigma, epsilon, kij)
    mm = Float64.(collect(m))
    n = length(mm)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(z -> isfinite(z) && z > 0, mm) ||
        throw(ArgumentError("m entries must be finite and positive"))
    ss = _positive_vector(sigma, "sigma_A", n)
    ee = _positive_vector(epsilon, "epsilon_K", n)
    xx = Float64.(collect(x))
    length(xx) == n || throw(ArgumentError("x has the wrong length"))
    all(z -> isfinite(z) && z >= 0, xx) ||
        throw(ArgumentError("composition entries must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && sx > 0 && abs(sx - 1) <= 1.0e-8 ||
        throw(ArgumentError("composition must sum to one"))
    xx ./= sx
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must be an n by n matrix"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            z = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = z
            kk[j, i] = z
        end
    end
    return xx, _Parameters(mm, ss, ee, kk)
end

# Quantities independent of density at a fixed T and composition.
# This also works with jets for independent composition derivatives.
function _context(T, x, p::_Parameters)
    n = length(p.m)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
         for i in 1:n]
    s0 = 0.0 * T
    s1 = 0.0 * T
    s2 = 0.0 * T
    s3 = 0.0 * T
    for i in 1:n
        xm = x[i] * p.m[i]
        s0 = s0 + xm
        s1 = s1 + xm * d[i]
        s2 = s2 + xm * d[i]^2
        s3 = s3 + xm * d[i]^3
    end
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    ac = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    bc = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    mix1 = 0.0 * T
    mix2 = 0.0 * T
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        mix1 = mix1 + weight * eij
        mix2 = mix2 + weight * eij^2
    end
    return (T=T, x=x, p=p, d=d, mbar=s0, s3=s3,
            ratioA=s1 * s2 / (s0 * s3),
            ratioB=s2^3 / (s0 * s3^2),
            ratio2=s2 / s3,
            c=(pi / 6) * N_A * ANGSTROM3 * s3,
            ac=ac, bc=bc, mix1=mix1, mix2=mix2)
end

# a = Ares/(nRT). Z is the full compressibility factor.
# Rewriting A.6 in terms of moment ratios avoids divisions by density
# and makes its vacuum limit continuous.
function _at_eta(c, eta; pressure::Bool=true)
    q = 1 - eta
    z2 = eta * c.ratio2
    ahs = 3 * c.ratioA * eta / q +
          c.ratioB * eta / q^2 +
          (c.ratioB - 1) * log1p(-eta)

    ahc = c.mbar * ahs
    chainZ = 0.0 * eta
    for i in eachindex(c.p.m)
        t = c.d[i] / 2
        g = 1 / q + 3 * t * z2 / q^2 + 2 * t^2 * z2^2 / q^3
        weight = c.x[i] * (c.p.m[i] - 1)
        ahc = ahc - weight * log(g)
        if pressure
            dg = eta / q^2 +
                 t * (3 * z2 / q^2 + 6 * z2 * eta / q^3) +
                 t^2 * (4 * z2^2 / q^3 + 6 * z2^2 * eta / q^4)
            chainZ = chainZ + weight * dg / g
        end
    end

    I1 = c.ac[7]
    I2 = c.bc[7]
    D1 = 7 * c.ac[7]
    D2 = 7 * c.bc[7]
    for j in 6:-1:1
        I1 = I1 * eta + c.ac[j]
        I2 = I2 * eta + c.bc[j]
        if pressure
            D1 = D1 * eta + j * c.ac[j]
            D2 = D2 * eta + j * c.bc[j]
        end
    end

    h1 = (8 * eta - 2 * eta^2) / q^4
    h2 = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
         (q * (2 - eta))^2
    C1 = 1 / (1 + c.mbar * h1 + (1 - c.mbar) * h2)
    rho_number_A3 = 6 * eta / (pi * c.s3)
    adisp = -2 * pi * rho_number_A3 * I1 * c.mix1 -
            pi * rho_number_A3 * c.mbar * C1 * I2 * c.mix2
    a = ahc + adisp

    pressure || return (a, nothing)

    Zhs = eta / q + 3 * c.ratioA * eta / q^2 +
          c.ratioB * eta^2 * (3 - eta) / q^3
    Zhc = c.mbar * Zhs - chainZ
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / q^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (q * (2 - eta))^3
    )
    Zdisp = -2 * pi * rho_number_A3 * D1 * c.mix1 -
            pi * rho_number_A3 * c.mbar *
            (C1 * D2 + C2 * eta * I2) * c.mix2
    return a, 1 + Zhc + Zdisp
end

function _p_eta(c, eta)
    _, Z = _at_eta(c, eta)
    return R * c.T * (eta / c.c) * Z
end

_dp_eta(c, eta::Float64) = _p_eta(c, _Slope(eta, 1.0)).d

function _details(T::Float64, rho::Float64, x::Vector{Float64}, p::_Parameters)
    n = length(x)
    nd = n + 2
    tj = _seed(T, nd, 1)
    rj = _seed(rho, nd, 2)
    xj = [_seed(x[i], nd, i + 2) for i in 1:n]
    c = _context(tj, xj, p)
    aj, _ = _at_eta(c, rj * c.c; pressure=false)
    a = aj.v
    ar = aj.g[2]
    Z = 1 + rho * ar
    P = rho * R * T * Z
    weighted = sum(x[i] * aj.g[i + 2] for i in 1:n)
    mu = [a + rho * ar + aj.g[k + 2] - weighted for k in 1:n]
    mu_r = zeros(n)
    mu_x = zeros(n, n)
    for k in 1:n
        mu_r[k] = 2 * ar + rho * aj.h[2, 2] + aj.h[k + 2, 2] -
                  sum(x[i] * aj.h[i + 2, 2] for i in 1:n)
        for l in 1:n
            mu_x[k, l] = rho * aj.h[2, l + 2] + aj.h[k + 2, l + 2] -
                         sum(x[i] * aj.h[i + 2, l + 2] for i in 1:n)
        end
    end
    P_r = R * T * (1 + 2 * rho * ar + rho^2 * aj.h[2, 2])
    P_x = [R * T * rho^2 * aj.h[2, l + 2] for l in 1:n]
    return (a=a, aT=aj.g[1], Z=Z, P=P, mu=mu,
            mu_r=mu_r, mu_x=mu_x, P_r=P_r, P_x=P_x)
end

function _bisect(f, left::Float64, right::Float64;
                 ftol::Float64=0.0, rtol::Float64=2.0e-13,
                 maxiter::Int=180)
    fl = f(left)
    fr = f(right)
    isfinite(fl) && isfinite(fr) || return NaN
    fl == 0 && return left
    fr == 0 && return right
    signbit(fl) == signbit(fr) && return NaN
    mid = (left + right) / 2
    for _ in 1:maxiter
        mid = left + (right - left) / 2
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) <= ftol ||
           right - left <= rtol * max(abs(mid), 1.0e-280)
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return mid
end

function _golden_min(f, left::Float64, right::Float64)
    ratio = (sqrt(5.0) - 1) / 2
    a = right - ratio * (right - left)
    b = left + ratio * (right - left)
    fa = f(a)
    fb = f(b)
    for _ in 1:72
        if fa < fb
            right = b
            b = a
            fb = fa
            a = right - ratio * (right - left)
            fa = f(a)
        else
            left = a
            a = b
            fa = fb
            b = left + ratio * (right - left)
            fb = f(b)
        end
    end
    return fa < fb ? a : b
end

function _distinct_sorted(values::Vector{Float64})
    sort!(values)
    result = Float64[]
    for v in values
        isfinite(v) || continue
        if isempty(result) ||
           abs(v - result[end]) > 1.0e-10 * max(abs(v), 1.0e-12)
            push!(result, v)
        end
    end
    return result
end

# Locate all sampled spinodals, refining local slope minima/maxima as
# well as sign changes. The refinement helps resolve narrow near-critical
# unstable intervals that fall between the initial grid points.
function _spinodals(c)
    grid = vcat(0.0,
                exp.(range(log(1.0e-12), log(0.03), length=120)),
                collect(range(0.03, ETA_LIMIT, length=550))[2:end])
    vals = [_dp_eta(c, e) for e in grid]
    extrema = Float64[]
    f = e -> _dp_eta(c, e)
    for i in 1:(length(grid) - 1)
        vl, vr = vals[i], vals[i + 1]
        isfinite(vl) && isfinite(vr) || continue
        vl == 0 && push!(extrema, grid[i])
        if signbit(vl) != signbit(vr)
            push!(extrema, _bisect(f, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        vl, vm, vr = vals[i - 1], vals[i], vals[i + 1]
        all(isfinite, (vl, vm, vr)) || continue
        if vm < vl && vm < vr
            e = _golden_min(f, grid[i - 1], grid[i + 1])
            ve = f(e)
            if ve < 0
                vl > 0 && push!(extrema, _bisect(f, grid[i - 1], e))
                vr > 0 && push!(extrema, _bisect(f, e, grid[i + 1]))
            end
        elseif vm > vl && vm > vr
            e = _golden_min(z -> -f(z), grid[i - 1], grid[i + 1])
            ve = f(e)
            if ve > 0
                vl < 0 && push!(extrema, _bisect(f, grid[i - 1], e))
                vr < 0 && push!(extrema, _bisect(f, e, grid[i + 1]))
            end
        end
    end
    return filter(e -> 0 < e < ETA_LIMIT, _distinct_sorted(extrema))
end

function _roots(c, P::Float64, spinodals=_spinodals(c))
    bounds = vcat(0.0, spinodals, ETA_LIMIT)
    roots = NamedTuple[]
    f = e -> _p_eta(c, e) - P
    for i in 1:(length(bounds) - 1)
        left, right = bounds[i], bounds[i + 1]
        fl, fr = f(left), f(right)
        isfinite(fl) && isfinite(fr) || continue
        if fl != 0 && fr != 0 && signbit(fl) == signbit(fr)
            continue
        end
        eta = _bisect(f, left, right; ftol=1.0e-12 * P)
        isfinite(eta) && eta > 0 || continue
        slope = _dp_eta(c, eta)
        isfinite(slope) && slope > 0 || continue
        a, Z = _at_eta(c, eta)
        rho = eta / c.c
        actualP = rho * R * c.T * Z
        all(isfinite, (a, Z, rho, actualP)) && Z > 0 ||
            continue
        abs(actualP - P) <= 1.0e-8 * P || continue
        if isempty(roots) ||
           abs(eta - roots[end].eta) > 1.0e-10 * max(eta, 1.0e-12)
            g = a + Z - 1 - log(Z)
            push!(roots, (eta=eta, rho=rho, a=a, Z=Z, g=g,
                          slope=slope * c.c))
        end
    end
    return roots
end

function _failed_state(n::Int, reason::AbstractString)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, reason=String(reason))
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at fixed molar density. External units are SI,
except segment diameters in angstrom. Zero density is accepted as the vacuum
limit. Densities at or above the segment close-packing bound are rejected.
"""
function evaluate_pressure(T_K::Real, rho_mol_m3::Real, x, m, sigma_A,
                           epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _context(T, xx, p)
    eta = rho * c.c
    isfinite(eta) && eta < ETA_MAX ||
        throw(DomainError(rho, "density exceeds the segment packing domain"))
    a, Z = _at_eta(c, eta)
    P = rho * R * T * Z
    ok = all(isfinite, (P, Z, a))
    return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select a mechanically stable homogeneous density root. "vapor" selects the
lowest-density root, "liquid" the highest, and "stable" the root with the
lowest molar Gibbs energy at the supplied composition.

Sres_J_mol_K is the residual entropy at the same T and density, matching the
supplied public reference. Sres_TP_J_mol_K additionally gives the residual
entropy relative to an ideal gas at the same T and P.
"""
function evaluate_state(T_K::Real, P_Pa::Real, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    mass = _positive_vector(molar_mass_g_mol, "molar_mass_g_mol", length(xx))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, p)
    roots = _roots(c, P)
    isempty(roots) &&
        return _failed_state(length(xx), "no mechanically stable density root found")
    index = ph == "vapor" ? 1 :
            ph == "liquid" ? length(roots) :
            argmin([r.g for r in roots])
    root = roots[index]
    d = _details(T, root.rho, xx, p)
    if !all(isfinite, (d.a, d.aT, d.Z, d.P, d.P_r)) ||
       !all(isfinite, d.mu) || d.Z <= 0 || d.P_r <= 0 ||
       abs(d.P - P) > 1.0e-7 * P
        return _failed_state(length(xx), "density or derivative verification failed")
    end
    A = R * T * d.a
    H = R * T * (-T * d.aT + d.Z - 1)
    S_tv = -R * (d.a + T * d.aT)
    S_tp = S_tv + R * log(d.Z)
    G = A + R * T * (d.Z - 1 - log(d.Z))
    lnphi = d.mu .- log(d.Z)
    rho_mass = root.rho * sum(xx .* mass) * 1.0e-3
    return (rho_mol_m3=root.rho, rho_mass_kg_m3=rho_mass, Z=d.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S_tv,
            Sres_TP_J_mol_K=S_tp, Gres_J_mol=G,
            lnphi=lnphi, converged=true, reason="",
            phase=ph, density_root_count=length(roots),
            dP_drho_Pa_m3_mol=d.P_r)
end

function _pure_saturation(T::Float64, i::Int, p::_Parameters)
    pp = _Parameters([p.m[i]], [p.sigma[i]], [p.epsilon[i]], zeros(1, 1))
    c = _context(T, [1.0], pp)
    sp = _spinodals(c)
    length(sp) >= 2 || return nothing
    candidates = NamedTuple[]
    function difference(P)
        roots = _roots(c, P, sp)
        length(roots) >= 2 || return NaN
        return roots[end].g - roots[1].g
    end
    for j in 1:(length(sp) - 1)
        _dp_eta(c, (sp[j] + sp[j + 1]) / 2) < 0 || continue
        high = _p_eta(c, sp[j])
        low = _p_eta(c, sp[j + 1])
        isfinite(high) && isfinite(low) && high > max(low, 0.0) ||
            continue
        pl = low > 0 ? low + 1.0e-9 * max(high, abs(low)) : high * 1.0e-30
        pr = high * (1 - 1.0e-9)
        0 < pl < pr || continue
        grid = sort!(unique(vcat(
            exp.(range(log(pl), log(pr), length=90)),
            collect(range(pl, pr, length=40)))))
        previousP = NaN
        previousF = NaN
        for P in grid
            value = difference(P)
            isfinite(value) || continue
            if isfinite(previousF) &&
               (value == 0 || signbit(value) != signbit(previousF))
                lp = _bisect(z -> difference(exp(z)), log(previousP), log(P);
                             ftol=1.0e-12, rtol=1.0e-14)
                psat = exp(lp)
                roots = _roots(c, psat, sp)
                if isfinite(psat) && length(roots) >= 2 &&
                   abs(roots[end].g - roots[1].g) < 1.0e-8 &&
                   roots[end].rho > roots[1].rho * (1 + 1.0e-4)
                    push!(candidates, (P=psat, rl=roots[end].rho,
                                       rv=roots[1].rho))
                end
                break
            end
            previousP = P
            previousF = value
        end
    end
    isempty(candidates) && return nothing
    return candidates[argmin([s.P for s in candidates])]
end

function _failed_bubble(n::Int, reason::AbstractString)
    return (P_Pa=NaN, y_vapor=fill(NaN, n),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, reason=String(reason))
end

function _logistic_pair(w::Float64)
    if w >= 0
        z = exp(-w)
        return [1 / (1 + z), z / (1 + z)]
    else
        z = exp(w)
        return [z / (1 + z), 1 / (1 + z)]
    end
end

# Unknowns: log(rho_liquid), log(rho_vapor), log(y1/y2).
# The residual uses ideal-plus-residual chemical potentials directly.
# It remains evaluable while a Newton trial has negative EOS pressure.
function _bubble_system(T::Float64, x::Vector{Float64}, p::_Parameters,
                        u::Vector{Float64})
    all(isfinite, u) || return nothing
    abs(u[1]) < 200 && abs(u[2]) < 200 && abs(u[3]) < 200 ||
        return nothing
    rl, rv = exp(u[1]), exp(u[2])
    rl > rv * (1 + 1.0e-5) || return nothing
    y = _logistic_pair(u[3])
    cL = _context(T, x, p)
    cV = _context(T, y, p)
    0 < rl * cL.c < ETA_LIMIT && 0 < rv * cV.c < ETA_LIMIT ||
        return nothing
    L = _details(T, rl, x, p)
    V = _details(T, rv, y, p)
    all(isfinite, (L.P, V.P, L.P_r, V.P_r)) &&
        all(isfinite, L.mu) && all(isfinite, V.mu) ||
        return nothing

    scale = R * T * rv
    F = [(L.P - V.P) / scale,
         log(rl) - log(rv) + log(x[1]) - log(y[1]) + L.mu[1] - V.mu[1],
         log(rl) - log(rv) + log(x[2]) - log(y[2]) + L.mu[2] - V.mu[2]]
    dy = y[1] * y[2]
    J = zeros(3, 3)
    J[1, 1] = rl * L.P_r / scale
    J[1, 2] = -rv * V.P_r / scale - F[1]
    J[1, 3] = -(V.P_x[1] - V.P_x[2]) * dy / scale
    for k in 1:2
        J[k + 1, 1] = 1 + rl * L.mu_r[k]
        J[k + 1, 2] = -1 - rv * V.mu_r[k]
        ideal = k == 1 ? y[2] : -y[1]
        J[k + 1, 3] = -ideal - (V.mu_x[k, 1] - V.mu_x[k, 2]) * dy
    end
    all(isfinite, F) && all(isfinite, J) || return nothing
    separation = max(abs(log(rl / rv)), maximum(abs.(x .- y)))
    tolerance = min(2.0e-10, 1.0e-8 * separation^2)
    return (F=F, J=J, L=L, V=V, rl=rl, rv=rv, y=y,
            tolerance=tolerance)
end

function _bubble_newton(T, x, p, initial)
    u = copy(initial)
    s = _bubble_system(T, x, p, u)
    s === nothing && return nothing
    for _ in 1:80
        pressure_error = abs(s.L.P - s.V.P) /
                         max(abs(s.L.P), abs(s.V.P), 1.0e-100)
        if maximum(abs.(s.F)) < s.tolerance && pressure_error < 2.0e-9
            return s
        end
        merit = dot(s.F, s.F)
        accepted = false
        # Newton first; regularized least-squares steps recover ill-conditioned
        # iterates without requiring a separate numerical Jacobian.
        for lambda in (0.0, 1.0e-8, 1.0e-4, 1.0e-1, 1.0, 100.0)
            step = try
                if lambda == 0
                    -(s.J \ s.F)
                else
                    -((transpose(s.J) * s.J + lambda * I) \
                      (transpose(s.J) * s.F))
                end
            catch
                fill(NaN, 3)
            end
            all(isfinite, step) || continue
            largest = maximum(abs.(step))
            largest > 2.5 && (step .*= 2.5 / largest)
            alpha = 1.0
            for _ in 1:20
                trial_u = u + alpha * step
                trial = _bubble_system(T, x, p, trial_u)
                if trial !== nothing &&
                   dot(trial.F, trial.F) < merit * (1 - 1.0e-4 * alpha)
                    u = trial_u
                    s = trial
                    accepted = true
                    break
                end
                alpha *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _verify_bubble(T, x, p, s)
    s === nothing && return nothing
    P = (s.L.P + s.V.P) / 2
    isfinite(P) && P > 0 && s.L.P_r > 0 && s.V.P_r > 0 ||
        return nothing
    s.rl > s.rv * (1 + 1.0e-4) || return nothing
    maximum(abs.(s.F)) < s.tolerance || return nothing
    abs(s.L.P - s.V.P) < 2.0e-8 * P || return nothing
    rootsL = _roots(_context(T, x, p), P)
    rootsV = _roots(_context(T, s.y, p), P)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing
    abs(rootsL[end].rho / s.rl - 1) < 3.0e-6 || return nothing
    abs(rootsV[1].rho / s.rv - 1) < 3.0e-6 || return nothing
    return (P_Pa=P, y_vapor=s.y ./ sum(s.y),
            rho_liquid_mol_m3=s.rl, rho_vapor_mol_m3=s.rv,
            converged=true, reason="",
            equilibrium_residual=maximum(abs.(s.F)))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble calculation using simultaneous pressure
and chemical-potential equality, analytical derivatives, damped Newton steps,
and multiple starting points. Pure endpoints use saturation Gibbs equality.
Returns converged=false when no separated, mechanically stable VLE solution
is found. Association, polar terms, and liquid-liquid equilibria are excluded.
"""
function bubble_point(T_K::Real, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _positive_vector(molar_mass_g_mol, "molar_mass_g_mol", n)
    if n == 1 || any(iszero, x)
        index = argmax(x)
        sat = _pure_saturation(T, index, p)
        sat === nothing &&
            return _failed_bubble(n, "no separated pure-fluid saturation found")
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rl, rho_vapor_mol_m3=sat.rv,
                converged=true, reason="", equilibrium_residual=0.0)
    end

    saturation = [_pure_saturation(T, i, p) for i in 1:2]
    guesses = zeros(2)
    for i in 1:2
        if saturation[i] === nothing
            pp = _Parameters([p.m[i]], [p.sigma[i]],
                             [p.epsilon[i]], zeros(1, 1))
            ci = _context(T, [1.0], pp)
            guesses[i] = 0.04 * R * T / ci.c
        else
            guesses[i] = saturation[i].P
        end
    end
    Pguess = sum(x .* guesses)
    yguess = clamp(x[1] * guesses[1] / Pguess, 1.0e-12, 1 - 1.0e-12)
    ys = unique([yguess, 0.5, clamp(x[1] + 0.3, 0.02, 0.98),
                 clamp(x[1] - 0.3, 0.02, 0.98)])
    cL = _context(T, x, p)
    candidates = NamedTuple[]
    successes = 0
    for y1 in ys, etaL in (0.45, 0.30, 0.58, 0.18), factor in (1.0, 0.2, 3.0)
        y0 = [y1, 1 - y1]
        cV = _context(T, y0, p)
        etaV = clamp(factor * Pguess * cV.c / (R * T), 1.0e-12, 0.12)
        rl = etaL / cL.c
        rv = etaV / cV.c
        rl > rv * 1.05 || continue
        initial = [log(rl), log(rv), log(y1) - log1p(-y1)]
        solution = _bubble_newton(T, x, p, initial)
        candidate = _verify_bubble(T, x, p, solution)
        candidate === nothing && continue
        push!(candidates, candidate)
        successes += 1
        # Repeated successful starts establish reproducibility while keeping
        # ordinary calculations inexpensive.
        successes >= 3 && break
    end
    isempty(candidates) &&
        return _failed_bubble(n, "no separated stable vapor-liquid solution found")
    return candidates[argmin([c.P_Pa for c in candidates])]
end

end