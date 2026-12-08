module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const MOL_TO_A3 = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_LIMIT = ETA_MAX * (1.0 - 1.0e-9)

# Gross and Sadowski (2001), Table 1. Tuple index j corresponds to power j-1.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

# Small forward differentiation type. Gradients are never mutated after creation.
# It differentiates the implemented Helmholtz function, including every explicit
# composition factor, rather than transcribing the appendix's derivative formulas.
struct _Jet <: Number
    v::Float64
    g::Vector{Float64}
end

_value(a::_Jet) = a.v
_value(a::Real) = Float64(a)

function _seed(v, i, n)
    g = zeros(Float64, n)
    g[i] = 1.0
    return _Jet(Float64(v), g)
end

Base.:+(a::_Jet, b::_Jet) = _Jet(a.v + b.v, a.g + b.g)
Base.:+(a::_Jet, b::Real) = _Jet(a.v + b, a.g)
Base.:+(a::Real, b::_Jet) = b + a
Base.:-(a::_Jet) = _Jet(-a.v, -a.g)
Base.:-(a::_Jet, b::_Jet) = _Jet(a.v - b.v, a.g - b.g)
Base.:-(a::_Jet, b::Real) = _Jet(a.v - b, a.g)
Base.:-(a::Real, b::_Jet) = _Jet(a - b.v, -b.g)
Base.:*(a::_Jet, b::_Jet) = _Jet(a.v * b.v, b.v .* a.g + a.v .* b.g)
Base.:*(a::_Jet, b::Real) = _Jet(a.v * b, b .* a.g)
Base.:*(a::Real, b::_Jet) = b * a
Base.:/(a::_Jet, b::_Jet) =
    _Jet(a.v / b.v, (a.g - (a.v / b.v) .* b.g) ./ b.v)
Base.:/(a::_Jet, b::Real) = _Jet(a.v / b, a.g ./ b)
Base.:/(a::Real, b::_Jet) = _Jet(a / b.v, (-a / b.v^2) .* b.g)

function Base.:^(a::_Jet, p::Integer)
    p == 0 && return _Jet(1.0, zeros(Float64, length(a.g)))
    return _Jet(a.v^p, (p * a.v^(p - 1)) .* a.g)
end

Base.exp(a::_Jet) = _Jet(exp(a.v), exp(a.v) .* a.g)
Base.log(a::_Jet) = _Jet(log(a.v), a.g ./ a.v)
Base.log1p(a::_Jet) = _Jet(log1p(a.v), a.g ./ (1.0 + a.v))

function _positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _parameters(m, sigma, epsilon, kij)
    all(v -> v isa AbstractVector, (m, sigma, epsilon)) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be vectors"))
    n = length(m)
    n in (1, 2) ||
        throw(ArgumentError("this implementation supports one or two components"))
    length(sigma) == n && length(epsilon) == n ||
        throw(DimensionMismatch("component parameter vector lengths differ"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))

    mm = Float64.(m)
    ss = Float64.(sigma)
    ee = Float64.(epsilon)
    kk = Float64.(kij)
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("all segment numbers m must be finite and positive"))
    all(v -> isfinite(v) && v > 0.0, ss) ||
        throw(ArgumentError("all sigma_A values must be finite and positive"))
    all(v -> isfinite(v) && v >= 0.0, ee) ||
        throw(ArgumentError("all epsilon_K values must be finite and nonnegative"))
    all(isfinite, kk) ||
        throw(ArgumentError("kij entries must be finite"))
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
    return (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _composition(x, n)
    x isa AbstractVector ||
        throw(ArgumentError("composition must be a vector"))
    length(x) == n ||
        throw(DimensionMismatch("composition length does not match parameters"))
    xx = Float64.(x)
    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    total = sum(xx)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one within 1e-8"))
    return xx ./ total
end

function _masses(mass, n)
    mass isa AbstractVector ||
        throw(ArgumentError("molar masses must be a vector"))
    length(mass) == n ||
        throw(DimensionMismatch("molar mass vector length differs"))
    mm = Float64.(mass)
    all(v -> isfinite(v) && v > 0.0, mm) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mm
end

function _single(p, i)
    return (m=[p.m[i]], sigma=[p.sigma[i]], epsilon=[p.epsilon[i]],
            kij=zeros(Float64, 1, 1))
end

# Prepare quantities independent of density. T and x can carry derivatives.
function _context(T, x, p)
    n = length(p.m)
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
    fac = (pi / 6.0) * MOL_TO_A3 * s3
    all(v -> isfinite(_value(v)), (s0, s1, s2, s3, fac)) &&
        _value(s0) > 0.0 && _value(fac) > 0.0 ||
        throw(ArgumentError("parameters exceed the representable density range"))

    u = (s0 - 1.0) / s0
    v = (s0 - 2.0) / s0
    aa = ntuple(j -> A0[j] + u * A1[j] + u * v * A2[j], 7)
    bb = ntuple(j -> B0[j] + u * B1[j] + u * v * B2[j], 7)
    e1 = 0.0
    e2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) *
              (1.0 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        e1 += w * eij
        e2 += w * eij^2
    end
    all(v -> isfinite(_value(v)), (e1, e2)) ||
        throw(ArgumentError("dispersion parameters exceed Float64 range"))
    r1 = s1 * s2 / (s0 * s3)
    r2 = s2^3 / (s0 * s3^2)
    return (T=T, x=x, p=p, d=d, mbar=s0, s2=s2, s3=s3,
            fac=fac, r1=r1, r2=r2, a=aa, b=bb, e1=e1, e2=e2)
end

# Reduced Helmholtz energy and analytic compressibility, Appendix A.
# Moment ratios remove the removable singularities at zero density.
function _at_density(rho, c)
    eta = rho * c.fac
    ev = _value(eta)
    isfinite(ev) && 0.0 <= ev < ETA_MAX ||
        throw(DomainError(ev, "packing fraction must lie in [0, pi/(3sqrt(2)))"))
    q = 1.0 - eta
    zeta2 = eta * c.s2 / c.s3

    ahs = 3.0 * c.r1 * eta / q +
          c.r2 * eta / q^2 +
          (c.r2 - 1.0) * log1p(-eta)
    Zhs = eta / q + 3.0 * c.r1 * eta / q^2 +
          c.r2 * eta^2 * (3.0 - eta) / q^3
    ahc = c.mbar * ahs
    Zhc = c.mbar * Zhs
    for i in eachindex(c.p.m)
        t = c.d[i] / 2.0
        g = 1.0 / q + t * 3.0 * zeta2 / q^2 +
            t^2 * 2.0 * zeta2^2 / q^3
        rg = eta / q^2 +
             t * (3.0 * zeta2 / q^2 + 6.0 * zeta2 * eta / q^3) +
             t^2 * (4.0 * zeta2^2 / q^3 +
                     6.0 * zeta2^2 * eta / q^4)
        w = c.x[i] * (c.p.m[i] - 1.0)
        ahc -= w * log(g)
        Zhc -= w * rg / g
    end

    I1 = c.a[7]
    I2 = c.b[7]
    W1 = 7.0 * c.a[7]
    W2 = 7.0 * c.b[7]
    for j in 6:-1:1
        I1 = I1 * eta + c.a[j]
        I2 = I2 * eta + c.b[j]
        W1 = W1 * eta + j * c.a[j]
        W2 = W2 * eta + j * c.b[j]
    end
    F1 = (8.0 * eta - 2.0 * eta^2) / q^4
    F2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (q * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + c.mbar * F1 + (1.0 - c.mbar) * F2)
    C2 = -C1^2 * (
        c.mbar * (8.0 + 20.0 * eta - 4.0 * eta^2) / q^5 +
        (1.0 - c.mbar) *
        (40.0 - 48.0 * eta + 12.0 * eta^2 + 2.0 * eta^3) /
        (q * (2.0 - eta))^3)
    rn = rho * MOL_TO_A3
    adisp = -2.0 * pi * rn * I1 * c.e1 -
             pi * rn * c.mbar * C1 * I2 * c.e2
    Zdisp = -2.0 * pi * rn * W1 * c.e1 -
             pi * rn * c.mbar * (C1 * W2 + C2 * eta * I2) * c.e2
    return (a=ahc + adisp, Z=1.0 + Zhc + Zdisp, eta=eta,
            ahc=ahc, adisp=adisp, Zhc=Zhc, Zdisp=Zdisp)
end

function _local_thermo(T, rho, x, p)
    n = length(x)
    tt = _seed(T, 1, n + 1)
    xx = [_seed(x[i], i + 1, n + 1) for i in 1:n]
    b = _at_density(rho, _context(tt, xx, p))
    a = b.a.v
    Z = _value(b.Z)
    ax = b.a.g[2:end]
    weighted = sum(x .* ax)
    mu = [a + Z - 1.0 + ax[i] - weighted for i in 1:n]
    return (a=a, aT=b.a.g[1], Z=Z, mu=mu, P=R * T * rho * Z)
end

function _Peta_value(eta, c)
    rho = eta / c.fac
    b = _at_density(rho, c)
    return R * c.T * rho * b.Z
end

function _pressure_eta(eta, c)
    rho = _Jet(eta / c.fac, [1.0 / c.fac])
    b = _at_density(rho, c)
    P = R * c.T * rho * b.Z
    return (P=P.v, slope=P.g[1])
end

function _bisect(f, lo, hi; xtol=5.0e-14, ftol=0.0, maxiter=120)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) || return NaN
    abs(flo) <= ftol && return lo
    abs(fhi) <= ftol && return hi
    signbit(flo) != signbit(fhi) || return NaN
    for iteration in 1:maxiter
        mid = lo + (hi - lo) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || return NaN
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        abs(hi - lo) <= xtol * max(abs(lo), abs(hi), 1.0e-20) &&
            return lo + (hi - lo) / 2.0
    end
    return lo + (hi - lo) / 2.0
end

function _golden_minimum(f, lo, hi)
    r = (sqrt(5.0) - 1.0) / 2.0
    a = hi - r * (hi - lo)
    b = lo + r * (hi - lo)
    fa = f(a)
    fb = f(b)
    for iteration in 1:65
        if fa < fb
            hi = b
            b = a
            fb = fa
            a = hi - r * (hi - lo)
            fa = f(a)
        else
            lo = a
            a = b
            fa = fb
            b = lo + r * (hi - lo)
            fb = f(b)
        end
    end
    z = (lo + hi) / 2.0
    return z, f(z)
end

function _deduplicate(v)
    sort!(v)
    result = Float64[]
    for z in v
        if isfinite(z) &&
           (isempty(result) || abs(z - result[end]) > 1.0e-11)
            push!(result, z)
        end
    end
    return result
end

# Discover mechanically stable, monotone pressure branches using spinodals.
# The local minimization step also detects a narrow negative-slope interval
# near a critical point when the grid itself samples only positive slopes.
function _isotherm(T, x, p)
    c = _context(T, x, p)
    grid = vcat([0.0],
                exp.(collect(range(log(1.0e-12), log(0.03), length=90))),
                collect(range(0.03, ETA_LIMIT, length=360))[2:end])
    slope = [_pressure_eta(e, c).slope for e in grid]
    all(isfinite, slope) ||
        throw(ErrorException("nonfinite pressure derivative while locating branches"))
    f = e -> _pressure_eta(e, c).slope
    spins = Float64[]
    for j in 1:(length(grid) - 1)
        if slope[j] == 0.0
            push!(spins, grid[j])
        elseif slope[j + 1] == 0.0
            push!(spins, grid[j + 1])
        elseif signbit(slope[j]) != signbit(slope[j + 1])
            push!(spins, _bisect(f, grid[j], grid[j + 1]))
        end
    end
    baseline = R * T / c.fac
    for j in 2:(length(grid) - 1)
        if 0.0 < slope[j] < 0.2 * baseline &&
           slope[j] < slope[j - 1] && slope[j] <= slope[j + 1] &&
           slope[j - 1] > 0.0 && slope[j + 1] > 0.0
            emin, smin = _golden_minimum(f, grid[j - 1], grid[j + 1])
            if smin < 0.0
                push!(spins, _bisect(f, grid[j - 1], emin))
                push!(spins, _bisect(f, emin, grid[j + 1]))
            end
        end
    end
    spins = [e for e in _deduplicate(spins) if 0.0 < e < ETA_LIMIT]
    cuts = vcat([0.0], spins, [ETA_LIMIT])
    branches = NamedTuple[]
    for j in 1:(length(cuts) - 1)
        lo = cuts[j]
        hi = cuts[j + 1]
        if f((lo + hi) / 2.0) > 0.0
            push!(branches, (lo=lo, hi=hi,
                             Plo=_Peta_value(lo, c), Phi=_Peta_value(hi, c)))
        end
    end
    return (c=c, branches=branches, spinodals=spins)
end

function _density_roots(iso, P)
    roots = NamedTuple[]
    c = iso.c
    for branch in iso.branches
        if branch.Plo <= P <= branch.Phi
            e = _bisect(z -> _Peta_value(z, c) - P, branch.lo, branch.hi;
                        ftol=2.0e-11 * max(P, 1.0))
            isfinite(e) && e > 0.0 || continue
            rho = e / c.fac
            b = _at_density(rho, c)
            slope = _pressure_eta(e, c).slope
            slope > 0.0 || continue
            Pcalc = R * c.T * rho * b.Z
            isfinite(Pcalc) &&
                abs(Pcalc - P) <= 2.0e-6 * max(P, 1.0) || continue
            Ztarget = P / (R * c.T * rho)
            # Use the imposed pressure in the logarithm. This is particularly
            # useful for a liquid at a small positive pressure.
            g = b.a + Ztarget - 1.0 - log(Ztarget)
            if isempty(roots) || abs(e - roots[end].eta) > 1.0e-10
                push!(roots, (eta=e, rho=rho, a=b.a, Z=b.Z,
                              P=Pcalc, slope=slope, g=g))
            end
        end
    end
    sort!(roots, by=z -> z.rho)
    return roots
end

function _failed_state(n, reason)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), converged=false, status=reason,
            density_root_count=0, P_calculated_Pa=NaN)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density.
Density is in mol/m^3; sigma is in angstrom; all other units are SI.
Zero density returns the exact ideal-gas limit. Densities at or above
the segment close-packing bound raise a DomainError.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _parameters(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(p.m))
    b = _at_density(rho, _context(T, xx, p))
    P = R * T * rho * b.Z
    A = R * T * b.a
    ok = all(isfinite, (P, b.Z, A))
    return (P_Pa=P, Z=b.Z, Ares_J_mol=A, converged=ok,
            packing_fraction=b.eta,
            status=ok ? :ok : :nonfinite_result)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous density and return residual thermodynamic properties.
`phase` is "stable", "vapor", or "liquid". Stable selects the minimum
homogeneous Gibbs energy among mechanically stable density roots at x.
Vapor/liquid select the smallest/largest mechanically stable root.

Sres_J_mol_K uses the fixed-T,density reference of the supplied public table.
Sres_TP_J_mol_K additionally includes R*log(Z), as in Appendix A.47.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "temperature")
    P = _positive(P_Pa, "pressure")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    xx = _composition(x, n)
    mass = _masses(molar_mass_g_mol, n)
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    roots = _density_roots(_isotherm(T, xx, p), P)
    isempty(roots) && return _failed_state(n, :no_stable_density_root)
    k = ph == "vapor" ? 1 :
        ph == "liquid" ? length(roots) :
        argmin([z.g for z in roots])
    rho = roots[k].rho
    b = _local_thermo(T, rho, xx, p)
    b.Z > 0.0 || return _failed_state(n, :nonpositive_compressibility)
    lnZ = log(b.Z)
    A = R * T * b.a
    H = R * T * (-T * b.aT + b.Z - 1.0)
    S = -R * (b.a + T * b.aT)
    STP = S + R * lnZ
    G = R * T * (b.a + b.Z - 1.0 - lnZ)
    lnphi = b.mu .- lnZ
    ok = all(isfinite, (rho, b.Z, A, H, S, STP, G)) &&
         all(isfinite, lnphi) &&
         abs(b.P - P) <= 2.0e-6 * max(P, 1.0)
    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xx .* mass) / 1000.0,
            Z=b.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G, lnphi=lnphi,
            converged=ok, status=ok ? :ok : :numerical_residual,
            density_root_count=length(roots), P_calculated_Pa=b.P)
end

function _sat_failure(reason)
    return (P_Pa=NaN, rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            eta_liquid=NaN, eta_vapor=NaN, converged=false, status=reason)
end

# Pure saturation is bracketed between the gas and liquid spinodal pressures.
function _saturation(T, p)
    iso = _isotherm(T, [1.0], p)
    length(iso.branches) >= 2 || return _sat_failure(:no_two_phase_branches)
    gas = iso.branches[1]
    liquid = iso.branches[end]
    low = max(0.0, gas.Plo, liquid.Plo)
    high = min(gas.Phi, liquid.Phi)
    isfinite(high) && high > low || return _sat_failure(:no_pressure_overlap)
    width = high - low
    lower = max(low + max(width * 1.0e-10, 1.0e-7), 1.0e-7)
    upper = high - width * 1.0e-9
    lower < upper || return _sat_failure(:unresolved_spinodal_interval)

    function mismatch(logP)
        roots = _density_roots(iso, exp(logP))
        length(roots) >= 2 || return NaN
        return roots[end].g - roots[1].g
    end
    a = log(lower)
    b = log(upper)
    fa = mismatch(a)
    fb = mismatch(b)
    if !(isfinite(fa) && isfinite(fb) &&
         (fa == 0.0 || fb == 0.0 || signbit(fa) != signbit(fb)))
        found = false
        lastz = NaN
        lastf = NaN
        for z in range(a, b, length=100)
            fz = mismatch(z)
            if isfinite(fz)
                if isfinite(lastf) && signbit(lastf) != signbit(fz)
                    a, b = lastz, z
                    found = true
                    break
                end
                lastz, lastf = z, fz
            end
        end
        found || return _sat_failure(:no_fugacity_bracket)
    end
    z = _bisect(mismatch, a, b; ftol=2.0e-11)
    isfinite(z) || return _sat_failure(:saturation_iteration_failed)
    P = exp(z)
    roots = _density_roots(iso, P)
    length(roots) >= 2 || return _sat_failure(:lost_coexistence_roots)
    L = roots[end]
    V = roots[1]
    abs(L.g - V.g) < 2.0e-7 && L.rho / V.rho > 1.001 ||
        return _sat_failure(:unresolved_coexistence)
    return (P_Pa=P, rho_liquid_mol_m3=L.rho, rho_vapor_mol_m3=V.rho,
            eta_liquid=L.eta, eta_vapor=V.eta,
            converged=true, status=:ok)
end

function _bubble_failure(reason)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, status=reason, iterations=0)
end

# Retain both positive trace fractions even if the larger fraction rounds to 1.
function _binary_weights(w)
    if w >= 0.0
        e = exp(-w)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(w)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

_norminf(v) = maximum(abs.(v))

# Unknowns are log(eta_L), log(eta_V), and log(y_1/y_2).
# Chemical-potential equations use log(rho*x) + mu_res/(RT), allowing
# intermediate negative pressures during iteration without taking log(Z).
function _bubble_residual(u, T, x, p, cL)
    all(isfinite, u) || return nothing
    -690.0 < u[1] < log(ETA_LIMIT) || return nothing
    -690.0 < u[2] < log(ETA_LIMIT) || return nothing
    abs(u[3]) < 690.0 || return nothing
    etaL = exp(u[1])
    etaV = exp(u[2])
    etaL > etaV * (1.0 + 1.0e-7) || return nothing
    y = _binary_weights(u[3])
    cV = _context(T, y, p)
    rhoL = etaL / cL.fac
    rhoV = etaV / cV.fac
    L = _local_thermo(T, rhoL, x, p)
    V = _local_thermo(T, rhoV, y, p)
    all(isfinite, (L.P, V.P)) &&
        all(isfinite, L.mu) && all(isfinite, V.mu) || return nothing
    scale = max(abs(L.P), abs(V.P), R * T * rhoV, 1.0)
    r = [(L.P - V.P) / scale,
         log(rhoL / rhoV) + log(x[1]) - log(y[1]) + L.mu[1] - V.mu[1],
         log(rhoL / rhoV) + log(x[2]) - log(y[2]) + L.mu[2] - V.mu[2]]
    all(isfinite, r) || return nothing
    return (r=r, L=L, V=V, y=y, rhoL=rhoL, rhoV=rhoV,
            etaL=etaL, etaV=etaV)
end

function _bubble_newton(T, x, p, cL, etaL, etaV, y1)
    etaL > etaV > 0.0 || return nothing
    u = [log(etaL), log(etaV), log(y1) - log1p(-y1)]
    for iteration in 1:120
        b = _bubble_residual(u, T, x, p, cL)
        b === nothing && return nothing
        err = _norminf(b.r)
        if err < 2.0e-9
            P = (b.L.P + b.V.P) / 2.0
            P > 0.0 && b.rhoL / b.rhoV > 1.001 || return nothing
            cV = _context(T, b.y, p)
            _pressure_eta(b.etaL, cL).slope > 0.0 || return nothing
            _pressure_eta(b.etaV, cV).slope > 0.0 || return nothing
            abs(b.L.P - b.V.P) <= 1.0e-7 * max(P, 1.0) || return nothing
            return (P_Pa=P, y_vapor=b.y ./ sum(b.y),
                    rho_liquid_mol_m3=b.rhoL, rho_vapor_mol_m3=b.rhoV,
                    converged=true, status=:ok, iterations=iteration)
        end
        J = zeros(Float64, 3, 3)
        h = 1.0e-5
        for j in 1:3
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            bp = _bubble_residual(up, T, x, p, cL)
            bm = _bubble_residual(um, T, x, p, cL)
            if bp !== nothing && bm !== nothing
                J[:, j] = (bp.r - bm.r) / (2.0 * h)
            elseif bp !== nothing
                J[:, j] = (bp.r - b.r) / h
            elseif bm !== nothing
                J[:, j] = (b.r - bm.r) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing
        step = try
            -(J \ b.r)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        maximum(abs.(step)) > 2.0 &&
            (step .*= 2.0 / maximum(abs.(step)))
        accepted = false
        lambda = 1.0
        for line_iteration in 1:24
            trial = u + lambda .* step
            bt = _bubble_residual(trial, T, x, p, cL)
            if bt !== nothing &&
               (_norminf(bt.r) < (1.0 - 1.0e-4 * lambda) * err ||
                _norminf(bt.r) < 2.0e-9)
                u = trial
                accepted = true
                break
            end
            lambda *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

# Reject solutions on an intermediate stable density branch. This also
# verifies the reported densities against the independently bracketed EOS.
function _verify_bubble(result, T, x, p, isoL)
    P = result.P_Pa
    rootsL = _density_roots(isoL, P)
    rootsV = _density_roots(_isotherm(T, result.y_vapor, p), P)
    isempty(rootsL) && return false
    isempty(rootsV) && return false
    return abs(rootsL[end].rho / result.rho_liquid_mol_m3 - 1.0) < 1.0e-5 &&
           abs(rootsV[1].rho / result.rho_vapor_mol_m3 - 1.0) < 1.0e-5
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble point. Pure composition endpoints
are supported through a pure saturation calculation. A single-component
parameter vector is also accepted as a pure saturation calculation.

Failure, absence of coexistence, or unresolved near-critical coexistence
returns converged=false and NaN numerical outputs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "temperature")
    p = _parameters(m, sigma_A, epsilon_K, kij)
    n = length(p.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)

    if n == 1 || any(iszero, x)
        i = n == 1 ? 1 : argmax(x)
        sat = _saturation(T, _single(p, i))
        return (P_Pa=sat.P_Pa, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
                converged=sat.converged, status=sat.status, iterations=0)
    end

    isoL = _isotherm(T, x, p)
    cL = isoL.c
    sats = [_saturation(T, _single(p, i)) for i in 1:2]
    pseudo = Float64[]
    for i in 1:2
        if sats[i].converged
            push!(pseudo, sats[i].P_Pa)
        else
            ci = _context(T, [1.0], _single(p, i))
            push!(pseudo, max(1.0e6, 0.2 * R * T / ci.fac))
        end
    end
    guessP = sum(x .* pseudo)
    guessY = clamp(x[1] * pseudo[1] / guessP, 1.0e-12, 1.0 - 1.0e-12)
    pressures = unique(vcat(guessP .* [1.0, 0.5, 2.0, 0.2, 5.0],
                            [1.0e3, 1.0e4, 1.0e5, 1.0e6,
                             5.0e6, 1.0e7, 2.0e7, 5.0e7]))
    pressures = [v for v in pressures if isfinite(v) && v > 0.0]
    yseeds = unique([guessY, clamp(x[1], 1.0e-12, 1.0 - 1.0e-12),
                     0.001, 0.02, 0.1, 0.5, 0.9, 0.98, 0.999])
    liquidseeds = Float64[]
    for P in pressures
        roots = _density_roots(isoL, P)
        if !isempty(roots) &&
           (length(isoL.branches) > 1 &&
            roots[end].eta >= isoL.branches[end].lo ||
            roots[end].eta > 0.15)
            push!(liquidseeds, roots[end].eta)
        else
            push!(liquidseeds, 0.4)
        end
    end

    for q in yseeds
        y = [q, 1.0 - q]
        isoV = _isotherm(T, y, p)
        for j in eachindex(pressures)
            P = pressures[j]
            etaL = liquidseeds[j]
            vr = _density_roots(isoV, P)
            idealeta = P * isoV.c.fac / (R * T)
            etaV = !isempty(vr) && vr[1].eta < 0.95 * etaL ?
                   vr[1].eta : min(idealeta, 0.08, 0.4 * etaL)
            etaV = max(etaV, 1.0e-14)
            etaV < etaL || continue
            result = _bubble_newton(T, x, p, cL, etaL, etaV, q)
            if result !== nothing && _verify_bubble(result, T, x, p, isoL)
                return result
            end
        end
    end
    return _bubble_failure(:no_verified_bubble_solution)
end

end