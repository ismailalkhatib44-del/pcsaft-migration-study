module PCSAFTModern

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) - 1.0e-10

# Gross's full-precision constants. The multipliers in B reproduce
# PERTPAR's coefficients, rather than its intermediate stored numbers.
const A0 = (
    0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123,
)
const A1 = (
    -0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323,
)
const A2 = (
    -0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646,
)
const B0 = (
    0.72409469413165,
    1.11913959304690 * 2.0,
    -1.33419498282114 * 3.0,
    -5.25089420371162 * 4.0,
    5.37112827253230 * 5.0,
    34.4252230677698 * 6.0,
    -50.8003365888685 * 7.0,
)
const B1 = (
    -0.57554980753450,
    0.34975477607218 * 2.0,
    1.29752244631769 * 3.0,
    -4.30386791194303 * 4.0,
    38.5344528930499 * 5.0,
    -26.9710769414608 * 6.0,
    -23.6010990650801 * 7.0,
)
const B2 = (
    0.09768831158356,
    -0.12787874908050 * 2.0,
    -3.05195205099107 * 3.0,
    5.16051899359931 * 4.0,
    -7.76088601041257 * 5.0,
    15.6044623461691 * 6.0,
    -4.23812936930675 * 7.0,
)

# A scalar second-order forward derivative. d2 denotes the actual
# second derivative, not a Taylor-series coefficient.
struct Jet
    v::Float64
    d::Float64
    d2::Float64
end

Jet(v::Real) = Jet(Float64(v), 0.0, 0.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.d2 + b.d2)
Base.:+(a::Jet, b::Real) = a + Jet(b)
Base.:+(a::Real, b::Jet) = Jet(a) + b
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.d2)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = a - Jet(b)
Base.:-(a::Real, b::Jet) = Jet(a) - b

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.d2 * b.v + 2.0 * a.d * b.d + a.v * b.d2,
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.d2 * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    q = 1.0 / a.v
    return Jet(q, -a.d * q^2, 2.0 * a.d^2 * q^3 - a.d2 * q^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = a * (1.0 / Float64(b))
Base.:/(a::Real, b::Jet) = a * inv(b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    return Jet(
        a.v^n,
        n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.d2 +
            n * (n - 1) * a.v^(n - 2) * a.d^2,
    )
end

function Base.exp(a::Jet)
    q = exp(a.v)
    return Jet(q, q * a.d, q * (a.d2 + a.d^2))
end

function Base.log1p(a::Jet)
    q = 1.0 / (1.0 + a.v)
    return Jet(log1p(a.v), a.d * q, a.d2 * q - a.d^2 * q^2)
end

function _vector(v, name)
    v isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(z -> z isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _positive(v, name; allowzero=false)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    if !isfinite(z) || (allowzero ? z < 0.0 : z <= 0.0)
        rule = allowzero ? "nonnegative" : "positive"
        throw(ArgumentError("$name must be finite and $rule"))
    end
    return z
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "T_K")
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(ArgumentError("all parameter vectors must match x"))
    all(z -> z >= 0.0 && z <= 1.0 + 1.0e-12, xx) ||
        throw(ArgumentError("mole fractions must lie in [0, 1]"))
    total = sum(xx)
    abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total
    all(z -> z > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(z -> z > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(z -> z >= 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(z -> z isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * (1.0 + max(abs(kk[i, j]), abs(kk[j, i]))) ||
                throw(ArgumentError("kij must be symmetric"))
            q = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = q
            kk[j, i] = q
        end
    end
    return t, xx, mm, ss, ee, kk
end

function _masses(mass, n)
    w = _vector(mass, "molar_mass_g_mol")
    length(w) == n ||
        throw(ArgumentError("molar masses must match the component count"))
    all(z -> z > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    return w
end

# This context also accepts Jet temperatures or unconstrained Jet mole
# fractions. Only the public input boundary normalizes compositions.
function _context(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mb = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * m[i]
        mb = mb + w
        c1 = c1 + w * d[i]
        c2 = c2 + w * d[i]^2
        c3 = c3 + w * d[i]^3
    end
    c0 = (pi / 6.0) * mb
    c1 = (pi / 6.0) * c1
    c2 = (pi / 6.0) * c2
    c3 = (pi / 6.0) * c3
    f1 = 1.0 - 1.0 / mb
    f2 = f1 * (1.0 - 2.0 / mb)
    aa = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bb = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    o1 = 0.0
    o2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        q = eij / T
        o1 = o1 + w * q
        o2 = o2 + w * q^2
    end
    return (
        x=x, m=m, d=d, mb=mb, c0=c0, c1=c1, c2=c2, c3=c3,
        aa=aa, bb=bb, o1=o1, o2=o2,
        scale=c3 * NUMBER_DENSITY_FACTOR,
    )
end

function _poly(a, eta)
    q = a[7]
    for i in 6:-1:1
        q = q * eta + a[i]
    end
    return q
end

# Reduced residual Helmholtz energy Ares/(nRT).
# Density-independent moment ratios remove all 0/0 expressions at
# zero density. log1p retains the dilute limit accurately.
function _helmholtz(c, eta)
    u = 1.0 - eta
    b = c.c2^3 / (c.c0 * c.c3^2)
    q = c.c1 * c.c2 / (c.c0 * c.c3)
    ahs = 3.0 * q * eta / u +
          b * eta / u^2 + (b - 1.0) * log1p(-eta)
    ahc = c.mb * ahs
    z2 = eta * c.c2 / c.c3
    for i in eachindex(c.x)
        h = 0.5 * c.d[i]
        gm1 = eta / u + 3.0 * h * z2 / u^2 +
              2.0 * (h * z2)^2 / u^3
        ahc = ahc + c.x[i] * (1.0 - c.m[i]) * log1p(gm1)
    end
    # A.11 requires the reciprocal, as noted in the supplied source.
    C1 = 1.0 / (
        1.0 + c.mb * (8.0 * eta - 2.0 * eta^2) / u^4 +
        (1.0 - c.mb) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (u * (2.0 - eta))^2
    )
    rho_A = eta / c.c3
    adisp = -2.0 * pi * rho_A * _poly(c.aa, eta) * c.o1 -
            pi * rho_A * c.mb * C1 * _poly(c.bb, eta) * c.o2
    return ahc + adisp
end

function _peta(c, T, eta::Float64)
    a = _helmholtz(c, Jet(eta, 1.0, 0.0))
    Z = 1.0 + eta * a.d
    dZ = a.d + eta * a.d2
    pref = R * T / c.scale
    P = pref * eta * Z
    slope = pref * (Z + eta * dZ)
    return (P=P, Z=Z, a=a.v, slope=slope)
end

function _pressure_tolerance(c, T, P)
    return max(2.0e-11 * P, 2.0e-14 * R * T / c.scale)
end

function _zero_slope(c, T, left, right)
    fl = _peta(c, T, left).slope
    fr = _peta(c, T, right).slope
    fl == 0.0 && return left
    fr == 0.0 && return right
    for iteration in 1:75
        mid = 0.5 * (left + right)
        fm = _peta(c, T, mid).slope
        if fm == 0.0 ||
           right - left <= 2.0e-13 * max(abs(mid), 1.0e-15)
            return mid
        end
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return 0.5 * (left + right)
end

function _slope_extreme(c, T, left, right, sign)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    u = right - ratio * (right - left)
    v = left + ratio * (right - left)
    fu = sign * _peta(c, T, u).slope
    fv = sign * _peta(c, T, v).slope
    for iteration in 1:42
        if fu < fv
            right = v
            v = u
            fv = fu
            u = right - ratio * (right - left)
            fu = sign * _peta(c, T, u).slope
        else
            left = u
            u = v
            fu = fv
            v = left + ratio * (right - left)
            fv = sign * _peta(c, T, v).slope
        end
    end
    eta = 0.5 * (left + right)
    return eta, _peta(c, T, eta).slope
end

function _deduplicate(v)
    sort!(v)
    out = Float64[]
    for z in v
        if isempty(out) ||
           abs(z - out[end]) > 1.0e-10 * max(abs(z), abs(out[end]), 1.0e-14)
            push!(out, z)
        end
    end
    return out
end

# Partition the pressure isotherm at its stationary points. Logarithmic
# samples cover dilute spinodals; additional extremum refinement detects
# pairs of close spinodals near criticality.
function _breaks(c, T)
    grid = Float64[0.0]
    append!(grid, [10.0^z for z in range(-14.0, log10(0.05); length=65)])
    append!(grid, collect(range(0.0, ETA_MAX; length=257)))
    grid = sort!(unique(grid))
    slopes = [_peta(c, T, z).slope for z in grid]
    spins = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = slopes[i], slopes[i + 1]
        if isfinite(a) && isfinite(b)
            a == 0.0 && grid[i] > 0.0 && push!(spins, grid[i])
            if signbit(a) != signbit(b)
                push!(spins, _zero_slope(c, T, grid[i], grid[i + 1]))
            end
        end
    end
    for i in 2:(length(grid) - 1)
        a, b, d = slopes[i - 1], slopes[i], slopes[i + 1]
        all(isfinite, (a, b, d)) || continue
        if a > 0.0 && b > 0.0 && d > 0.0 && b < a && b <= d
            z, f = _slope_extreme(c, T, grid[i - 1], grid[i + 1], 1.0)
            if f < 0.0
                push!(spins, _zero_slope(c, T, grid[i - 1], z))
                push!(spins, _zero_slope(c, T, z, grid[i + 1]))
            end
        elseif a < 0.0 && b < 0.0 && d < 0.0 && b > a && b >= d
            z, f = _slope_extreme(c, T, grid[i - 1], grid[i + 1], -1.0)
            if f > 0.0
                push!(spins, _zero_slope(c, T, grid[i - 1], z))
                push!(spins, _zero_slope(c, T, z, grid[i + 1]))
            end
        end
    end
    spins = _deduplicate(spins)
    return vcat(0.0, [z for z in spins if 0.0 < z < ETA_MAX], ETA_MAX)
end

function _pressure_root(c, T, P, left, right)
    tol = _pressure_tolerance(c, T, P)
    fl = _peta(c, T, left).P - P
    fr = _peta(c, T, right).P - P
    !isfinite(fl) && return nothing
    !isfinite(fr) && return nothing
    left > 0.0 && abs(fl) <= tol && return left
    abs(fr) <= tol && return right
    signbit(fl) == signbit(fr) && return nothing
    z = P * c.scale / (R * T)
    if !(left < z < right)
        z = 0.5 * (left + right)
    end
    for iteration in 1:130
        st = _peta(c, T, z)
        f = st.P - P
        isfinite(f) || return nothing
        abs(f) <= tol && return z
        if signbit(f) == signbit(fl)
            left = z
            fl = f
        else
            right = z
            fr = f
        end
        candidate = z - f / st.slope
        if !isfinite(candidate) || !(left < candidate < right) || candidate == z
            candidate = 0.5 * (left + right)
        end
        if candidate == z
            return abs(f) <= 8.0 * tol ? z : nothing
        end
        z = candidate
    end
    st = _peta(c, T, z)
    return abs(st.P - P) <= 8.0 * tol ? z : nothing
end

function _roots(c, T, P, breaks)
    candidates = Float64[]
    for i in 1:(length(breaks) - 1)
        z = _pressure_root(c, T, P, breaks[i], breaks[i + 1])
        z === nothing || push!(candidates, z)
    end
    out = Float64[]
    tol = 8.0 * _pressure_tolerance(c, T, P)
    for z in _deduplicate(candidates)
        st = _peta(c, T, z)
        if z > 0.0 && st.P > 0.0 && st.Z > 0.0 &&
           st.slope > 0.0 && all(isfinite, (st.P, st.Z, st.a, st.slope)) &&
           abs(st.P - P) <= tol
            push!(out, z)
        end
    end
    return out
end

_greduced(st) = st.a + st.Z - 1.0 - log(st.Z)

function _fugacity(c, T, eta, x, m, sigma, epsilon, kij)
    st = _peta(c, T, eta)
    if st.P <= 0.0 || st.Z <= 0.0 ||
       !all(isfinite, (st.P, st.Z, st.a, st.slope))
        return nothing
    end
    rho = eta / c.scale
    rho_A = rho * NUMBER_DENSITY_FACTOR
    n = length(x)
    ax = zeros(n)
    if n > 1
        for k in 1:n
            xj = [Jet(x[i], i == k ? 1.0 : 0.0, 0.0) for i in 1:n]
            cj = _context(T, xj, m, sigma, epsilon, kij)
            ax[k] = _helmholtz(cj, rho_A * cj.c3).d
        end
    end
    average = sum(x .* ax)
    common = st.a + st.Z - 1.0 - log(st.Z) - average
    lnphi = [common + ax[k] for k in 1:n]
    all(isfinite, lnphi) || return nothing
    return (
        rho=rho, eta=eta, P=st.P, Z=st.Z, a=st.a,
        slope=st.slope, lnphi=lnphi,
    )
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, P_Pa=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Gres_J_mol=NaN, lnphi=fill(NaN, n), eta=NaN,
        pressure_residual_Pa=NaN, root_count=0,
        mechanically_stable=false, converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT pressure at a specified molar density.
Zero density returns the ideal-gas limiting values. Negative EOS pressures
are permitted at fixed density. Packing fractions must be below close packing.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _positive(rho_mol_m3, "rho_mol_m3"; allowzero=true)
    c = _context(T, xx, mm, ss, ee, kk)
    eta = rho * c.scale
    isfinite(eta) && 0.0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported physical range"))
    st = _peta(c, T, eta)
    Ares = R * T * st.a
    ok = all(isfinite, (st.P, st.Z, Ares, st.slope))
    return (
        P_Pa=st.P, Z=st.Z, Ares_J_mol=Ares, eta=eta,
        dP_drho_mol_m3=st.slope * c.scale,
        mechanically_stable=st.slope > 0.0,
        converged=ok,
        message=ok ? "fixed-density evaluation" : "nonfinite EOS evaluation",
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Return a homogeneous state using mechanically stable density roots.
`phase` is "vapor", "liquid", or "stable". The latter minimizes the
homogeneous residual Gibbs energy among density roots at the supplied x.
Ares and Sres reference an ideal gas at the same T, density and composition,
matching the supplied public entropy convention. Hres and Gres reference
an ideal gas at the same T, P and composition. Entropy at the same T and P
is Sres_J_mol_K + R*log(Z), as in Appendix A.47.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "P_Pa")
    mass = _masses(molar_mass_g_mol, length(xx))
    phase isa Union{AbstractString, Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, mm, ss, ee, kk)
    breaks = _breaks(c, T)
    roots = _roots(c, T, P, breaks)
    isempty(roots) &&
        return _state_failure(length(xx), "no mechanically stable density root in the physical range")
    eta = if branch == "vapor"
        first(roots)
    elseif branch == "liquid"
        last(roots)
    else
        values = [_greduced(_peta(c, T, z)) for z in roots]
        roots[argmin(values)]
    end
    st = _fugacity(c, T, eta, xx, mm, ss, ee, kk)
    st === nothing &&
        return _state_failure(length(xx), "nonfinite fugacity calculation")
    rho_A = st.rho * NUMBER_DENSITY_FACTOR
    ct = _context(Jet(T, 1.0, 0.0), xx, mm, ss, ee, kk)
    aT = _helmholtz(ct, rho_A * ct.c3).d
    Ares = R * T * st.a
    Hres = R * T * (-T * aT + st.Z - 1.0)
    # Public Sres uses the same-density ideal-gas reference. A.47 adds
    # R*log(Z) when converting this entropy to the same-pressure reference.
    Sres = R * (-T * aT - st.a)
    Gres = R * T * (st.a + st.Z - 1.0 - log(st.Z))
    residual = st.P - P
    ok = all(isfinite, (Ares, Hres, Sres, Gres, st.rho)) &&
         abs(residual) <= 8.0 * _pressure_tolerance(c, T, P)
    return (
        rho_mol_m3=st.rho,
        rho_kg_m3=st.rho * sum(xx .* mass) * 1.0e-3,
        Z=st.Z, P_Pa=st.P,
        Ares_J_mol=Ares, Hres_J_mol=Hres,
        Sres_J_mol_K=Sres, Gres_J_mol=Gres,
        lnphi=st.lnphi, eta=eta,
        pressure_residual_Pa=residual, root_count=length(roots),
        mechanically_stable=st.slope > 0.0,
        converged=ok,
        message=ok ? "converged homogeneous density root" : "state accuracy check failed",
    )
end

function _gdiff(c, T, P, breaks)
    roots = _roots(c, T, P, breaks)
    length(roots) >= 2 || return nothing
    l = _peta(c, T, last(roots))
    v = _peta(c, T, first(roots))
    return (
        f=_greduced(l) - _greduced(v),
        etaL=last(roots), etaV=first(roots),
    )
end

# Pure-fluid saturation is used for bubble seeds and endpoint compositions.
# It solves equality of the two homogeneous chemical potentials.
function _saturation(c, T)
    breaks = _breaks(c, T)
    length(breaks) >= 4 || return nothing
    for i in 2:(length(breaks) - 2)
        left, right = breaks[i], breaks[i + 1]
        _peta(c, T, 0.5 * (left + right)).slope < 0.0 || continue
        pmax = _peta(c, T, left).P
        pmin = _peta(c, T, right).P
        isfinite(pmax) && isfinite(pmin) && pmax > max(pmin, 0.0) || continue
        span = pmax - max(pmin, 0.0)
        plo = max(pmax * 1.0e-9, pmin + span * 1.0e-7)
        phi = pmax - span * 1.0e-7
        plo > 0.0 && phi > plo || continue
        dl = _gdiff(c, T, plo, breaks)
        dh = _gdiff(c, T, phi, breaks)
        if pmin <= 0.0
            for extension in 1:5
                if dl !== nothing && dh !== nothing &&
                   signbit(dl.f) != signbit(dh.f)
                    break
                end
                plo *= 1.0e-2
                dl = _gdiff(c, T, plo, breaks)
            end
        end
        if dl === nothing || dh === nothing ||
           signbit(dl.f) == signbit(dh.f)
            continue
        end
        ulo, uhi = log(plo), log(phi)
        fl = dl.f
        for iteration in 1:85
            u = 0.5 * (ulo + uhi)
            P = exp(u)
            d = _gdiff(c, T, P, breaks)
            d === nothing && break
            if abs(d.f) < 2.0e-10
                rhoL, rhoV = d.etaL / c.scale, d.etaV / c.scale
                rhoL > rhoV * (1.0 + 1.0e-6) || break
                return (P=P, rhoL=rhoL, rhoV=rhoV, residual=abs(d.f))
            end
            if signbit(d.f) == signbit(fl)
                ulo = u
                fl = d.f
            else
                uhi = u
            end
        end
    end
    return nothing
end

function _logistic(v)
    if v >= 0.0
        return 1.0 / (1.0 + exp(-v))
    end
    q = exp(v)
    return q / (1.0 + q)
end

_logit(y) = log(y) - log1p(-y)
_rnorm(r) = max(abs(r[1]), abs(r[2]))

function _bubble_trial(T, u, v, x, m, sigma, epsilon, kij, cL, breaksL)
    isfinite(u) && isfinite(v) && abs(v) <= 32.0 || return nothing
    P = exp(u)
    isfinite(P) && P > 0.0 || return nothing
    y1 = _logistic(v)
    0.0 < y1 < 1.0 || return nothing
    y = [y1, 1.0 - y1]
    rootsL = _roots(cL, T, P, breaksL)
    isempty(rootsL) && return nothing
    cV = _context(T, y, m, sigma, epsilon, kij)
    rootsV = _roots(cV, T, P, _breaks(cV, T))
    isempty(rootsV) && return nothing
    L = _fugacity(cL, T, last(rootsL), x, m, sigma, epsilon, kij)
    V = _fugacity(cV, T, first(rootsV), y, m, sigma, epsilon, kij)
    (L === nothing || V === nothing) && return nothing
    r = (
        log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
        log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2],
    )
    all(isfinite, r) || return nothing
    return (r=r, P=P, y=y, L=L, V=V)
end

function _bubble_column(T, u, v, coordinate, base, x, m, sigma,
                        epsilon, kij, cL, breaksL)
    h = coordinate == 1 ? 1.0e-4 : 2.0e-4
    up, vp = coordinate == 1 ? (u + h, v) : (u, v + h)
    um, vm = coordinate == 1 ? (u - h, v) : (u, v - h)
    plus = _bubble_trial(T, up, vp, x, m, sigma, epsilon, kij, cL, breaksL)
    minus = _bubble_trial(T, um, vm, x, m, sigma, epsilon, kij, cL, breaksL)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                (plus.r[2] - minus.r[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.r[1] - base.r[1]) / h,
                (plus.r[2] - base.r[2]) / h)
    elseif minus !== nothing
        return ((base.r[1] - minus.r[1]) / h,
                (base.r[2] - minus.r[2]) / h)
    end
    return nothing
end

function _bubble_newton(T, Pseed, yseed, x, m, sigma, epsilon, kij,
                        cL, breaksL)
    u, v = log(Pseed), _logit(yseed)
    pref = R * T / cL.scale
    umin, umax = log(pref * 1.0e-14), log(pref * 100.0)
    trial = _bubble_trial(T, u, v, x, m, sigma, epsilon, kij, cL, breaksL)
    trial === nothing && return nothing
    for iteration in 1:55
        norm = _rnorm(trial.r)
        if norm <= 2.0e-8
            if trial.L.rho > trial.V.rho * (1.0 + 1.0e-5) &&
               trial.L.slope > 0.0 && trial.V.slope > 0.0
                return trial
            end
            # The homogeneous y=x solution is not a bubble point.
            return nothing
        end
        j1 = _bubble_column(T, u, v, 1, trial, x, m, sigma, epsilon,
                            kij, cL, breaksL)
        j2 = _bubble_column(T, u, v, 2, trial, x, m, sigma, epsilon,
                            kij, cL, breaksL)
        (j1 === nothing || j2 === nothing) && return nothing
        j11, j21 = j1
        j12, j22 = j2
        det = j11 * j22 - j12 * j21
        jscale = max(abs(j11), abs(j12), abs(j21), abs(j22), 1.0)
        isfinite(det) && abs(det) > 1.0e-13 * jscale^2 || return nothing
        r1, r2 = trial.r
        du = (-j22 * r1 + j12 * r2) / det
        dv = (j21 * r1 - j11 * r2) / det
        all(isfinite, (du, dv)) || return nothing
        scale = max(1.0, abs(du) / 1.25, abs(dv) / 2.5)
        du /= scale
        dv /= scale
        accepted = false
        alpha = 1.0
        for backtrack in 1:15
            un, vn = u + alpha * du, v + alpha * dv
            if umin <= un <= umax && abs(vn) <= 32.0
                next = _bubble_trial(T, un, vn, x, m, sigma, epsilon,
                                     kij, cL, breaksL)
                if next !== nothing &&
                   (_rnorm(next.r) < norm * (1.0 - 1.0e-4 * alpha) ||
                    _rnorm(next.r) <= 2.0e-8)
                    u, v, trial = un, vn, next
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

function _bubble_failure(message)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        rho_liquid_kg_m3=NaN, rho_vapor_kg_m3=NaN,
        fugacity_residual=Inf, converged=false, message=message,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal liquid-vapor fugacity equality for pressure and
vapor composition. Endpoint liquid compositions use pure saturation.
A homogeneous solution is rejected. Failure is reported by converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, kk = _inputs(
        T_K, x_liquid, m, sigma_A, epsilon_K, kij,
    )
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    mass = _masses(molar_mass_g_mol, 2)
    cL = _context(T, x, mm, ss, ee, kk)
    if x[1] == 0.0 || x[2] == 0.0
        sat = _saturation(cL, T)
        sat === nothing &&
            return _bubble_failure("no resolvable pure-fluid saturation at this temperature")
        meanmass = sum(x .* mass) * 1.0e-3
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rhoL,
            rho_vapor_mol_m3=sat.rhoV,
            rho_liquid_kg_m3=sat.rhoL * meanmass,
            rho_vapor_kg_m3=sat.rhoV * meanmass,
            fugacity_residual=sat.residual, converged=true,
            message="converged pure-fluid endpoint saturation",
        )
    end
    breaksL = _breaks(cL, T)
    volatility = zeros(2)
    for i in 1:2
        cp = _context(T, [1.0], [mm[i]], [ss[i]], [ee[i]], zeros(1, 1))
        sat = _saturation(cp, T)
        if sat !== nothing
            volatility[i] = sat.P
        else
            # This is only an initialization scale, not a thermodynamic
            # correlation or a replacement for solving the EOS.
            exponent = clamp(2.0 - 4.0 * mm[i] * ee[i] / T, -30.0, 3.0)
            volatility[i] = 0.02 * R * T / cp.scale * exp(exponent)
        end
    end
    Pguess = sum(x .* volatility)
    yguess = clamp(x[1] * volatility[1] / Pguess, 1.0e-5, 1.0 - 1.0e-5)
    seeds = Tuple{Float64, Float64}[]
    for factor in (1.0, 0.25, 4.0, 0.05, 20.0)
        push!(seeds, (Pguess * factor, yguess))
    end
    for yseed in (0.02, 0.2, 0.5, 0.8, 0.98)
        push!(seeds, (Pguess, yseed))
    end
    pref = R * T / cL.scale
    for factor in (1.0e-4, 1.0e-3, 0.01, 0.05, 0.2)
        push!(seeds, (pref * factor, yguess))
    end
    for (Pseed, yseed) in seeds
        isfinite(Pseed) && Pseed > 0.0 || continue
        trial = _bubble_newton(
            T, Pseed, yseed, x, mm, ss, ee, kk, cL, breaksL,
        )
        trial === nothing && continue
        # Verify both pressures and both fugacity equalities at the
        # returned densities before reporting convergence.
        tolL = 8.0 * _pressure_tolerance(cL, T, trial.P)
        cV = _context(T, trial.y, mm, ss, ee, kk)
        tolV = 8.0 * _pressure_tolerance(cV, T, trial.P)
        if abs(trial.L.P - trial.P) > tolL ||
           abs(trial.V.P - trial.P) > tolV ||
           _rnorm(trial.r) > 2.0e-8
            continue
        end
        return (
            P_Pa=trial.P, y_vapor=copy(trial.y),
            rho_liquid_mol_m3=trial.L.rho,
            rho_vapor_mol_m3=trial.V.rho,
            rho_liquid_kg_m3=trial.L.rho * sum(x .* mass) * 1.0e-3,
            rho_vapor_kg_m3=trial.V.rho * sum(trial.y .* mass) * 1.0e-3,
            fugacity_residual=_rnorm(trial.r), converged=true,
            message="converged distinct liquid and vapor phases",
        )
    end
    return _bubble_failure(
        "no distinct bubble solution found within the iteration and seed limits",
    )
end

end