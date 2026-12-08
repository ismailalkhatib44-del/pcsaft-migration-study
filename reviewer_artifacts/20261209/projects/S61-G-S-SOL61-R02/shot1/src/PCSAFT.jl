module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-9)

# Rows correspond to powers eta^0 through eta^6. The b coefficients
# include the multipliers present in PERTPAR in the supplied Fortran.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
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
     -7.0 * 4.23812936930675)
)

# A small internal differentiation type. g contains first derivatives;
# h contains the second derivative with respect to coordinate one.
# Density evaluations use one coordinate. Thermodynamic gradients use
# temperature and independent, unconstrained mole-fraction coordinates.
struct _AD{N}
    v::Float64
    g::NTuple{N,Float64}
    h::Float64
end

_variable(v, ::Val{N}, k) where {N} =
    _AD{N}(Float64(v), ntuple(i -> i == k ? 1.0 : 0.0, N), 0.0)

_constant(v, ::Val{N}) where {N} =
    _AD{N}(Float64(v), ntuple(i -> 0.0, N), 0.0)

Base.:+(a::_AD{N}, b::_AD{N}) where {N} =
    _AD{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N), a.h + b.h)
Base.:+(a::_AD{N}, b::Real) where {N} =
    _AD{N}(a.v + Float64(b), a.g, a.h)
Base.:+(a::Real, b::_AD) = b + a
Base.:-(a::_AD{N}) where {N} =
    _AD{N}(-a.v, ntuple(i -> -a.g[i], N), -a.h)
Base.:-(a::_AD, b::_AD) = a + (-b)
Base.:-(a::_AD, b::Real) = a + (-b)
Base.:-(a::Real, b::_AD) = a + (-b)

Base.:*(a::_AD{N}, b::_AD{N}) where {N} =
    _AD{N}(a.v * b.v,
           ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N),
           a.h * b.v + 2.0 * a.g[1] * b.g[1] + a.v * b.h)
Base.:*(a::_AD{N}, b::Real) where {N} =
    _AD{N}(a.v * Float64(b), ntuple(i -> a.g[i] * Float64(b), N),
           a.h * Float64(b))
Base.:*(a::Real, b::_AD) = b * a

function _unary(a::_AD{N}, value, first, second) where {N}
    _AD{N}(value, ntuple(i -> first * a.g[i], N),
           first * a.h + second * a.g[1]^2)
end

Base.inv(a::_AD) = _unary(a, 1.0 / a.v, -1.0 / a.v^2, 2.0 / a.v^3)
Base.:/(a::_AD, b::_AD) = a * inv(b)
Base.:/(a::_AD, b::Real) = a * (1.0 / b)
Base.:/(a::Real, b::_AD) = a * inv(b)

function Base.:^(a::_AD{N}, n::Integer) where {N}
    n == 0 && return _constant(1.0, Val(N))
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    _unary(a, a.v^n, n * a.v^(n - 1), n * (n - 1) * a.v^(n - 2))
end

Base.exp(a::_AD) = begin
    e = exp(a.v)
    _unary(a, e, e, e)
end
Base.log(a::_AD) = _unary(a, log(a.v), 1.0 / a.v, -1.0 / a.v^2)
Base.log1p(a::_AD) =
    _unary(a, log1p(a.v), 1.0 / (1.0 + a.v), -1.0 / (1.0 + a.v)^2)

_value(a::_AD) = a.v
_value(a::Real) = Float64(a)

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    z = Float64(value)
    isfinite(z) && z > 0.0 ||
        throw(ArgumentError("$label must be finite and positive"))
    z
end

function _vector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(t -> t isa Real, v) ||
        throw(ArgumentError("$label must contain real numbers"))
    z = Float64.(collect(v))
    all(isfinite, z) ||
        throw(ArgumentError("$label must contain finite numbers"))
    z
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature in K")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$label has the wrong length"))
        all(q -> q > 0.0, v) ||
            throw(ArgumentError("$label entries must be positive"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(q -> q isa Real, kij) ||
        throw(ArgumentError("kij entries must be real"))
    kk = Float64.(kij)
    all(isfinite, kk) || throw(ArgumentError("kij entries must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            a = 0.5 * (kk[i, j] + kk[j, i])
            kk[i, j] = a
            kk[j, i] = a
        end
    end
    (t, xx, mm, ss, ee, kk)
end

function _masses(mass, n)
    z = _vector(mass, "molar_mass_g_mol")
    length(z) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(q -> q > 0.0, z) ||
        throw(ArgumentError("molar masses must be positive"))
    z
end

# Density-independent quantities, also evaluated with differentiated
# temperature/composition when chemical and caloric derivatives are needed.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mb = 0.0
    c1 = 0.0
    c2 = 0.0
    c3 = 0.0
    for i in 1:n
        w = x[i] * m[i]
        mb += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end
    c0 = (pi / 6.0) * mb
    c1 *= pi / 6.0
    c2 *= pi / 6.0
    c3 *= pi / 6.0
    u = c1 * c2 / (c0 * c3)
    v = c2^3 / (c0 * c3^2)
    f1 = 1.0 - 1.0 / mb
    f2 = f1 * (1.0 - 2.0 / mb)
    a = [row[1] + f1 * row[2] + f2 * row[3] for row in AP]
    b = [row[1] + f1 * row[2] + f2 * row[3] for row in BP]
    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (sigma[i] + sigma[j])
        eij = sqrt(epsilon[i]) * sqrt(epsilon[j]) * (1.0 - kij[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += w * (eij / T)
        s2 += w * (eij / T)^2
    end
    (x=x, m=m, d=d, mb=mb, c3=c3, c2c3=c2 / c3,
     u=u, v=v, a=a, b=b, s1=s1, s2=s2)
end

function _polynomial(coefficients, eta)
    z = coefficients[end]
    for i in (length(coefficients) - 1):-1:1
        z = coefficients[i] + eta * z
    end
    z
end

# Reduced residual molar Helmholtz energy Ares/(RT).
# The moment-ratio form of the hard-sphere expression remains regular
# at eta=0 and avoids divisions by density.
function _helmholtz(c, eta)
    s = 1.0 - eta
    ahs = 3.0 * c.u * eta / s + c.v * eta / s^2 +
          (c.v - 1.0) * log1p(-eta)
    ahc = c.mb * ahs
    for i in eachindex(c.x)
        q = 0.5 * c.d[i] * c.c2c3 * eta
        gii = 1.0 / s + 3.0 * q / s^2 + 2.0 * q^2 / s^3
        ahc -= c.x[i] * (c.m[i] - 1.0) * log(gii)
    end
    i1 = _polynomial(c.a, eta)
    i2 = _polynomial(c.b, eta)
    # Corrected A.11: the entire compressibility expression is inverted.
    denominator = 1.0 + c.mb * (8.0 * eta - 2.0 * eta^2) / s^4 +
        (1.0 - c.mb) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (s * (2.0 - eta))^2
    c1 = 1.0 / denominator
    rho_number = eta / c.c3
    adisp = -2.0 * pi * rho_number * i1 * c.s1 -
            pi * rho_number * c.mb * c1 * i2 * c.s2
    ahc + adisp
end

function _curve(c, T, eta)
    a = _helmholtz(c, _variable(eta, Val(1), 1))
    Z = 1.0 + eta * a.g[1]
    scale = KB * T * 1.0e30 / c.c3
    P = scale * eta * Z
    dp = scale * (1.0 + 2.0 * eta * a.g[1] + eta^2 * a.h)
    (P=P, Z=Z, a=a.v, dp=dp)
end

function _gradient(T, rho_number, x, m, sigma, epsilon, kij)
    n = length(x)
    dims = Val(n + 1)
    tt = _variable(T, dims, 1)
    xx = [_variable(x[i], dims, i + 1) for i in 1:n]
    c = _prepare(tt, xx, m, sigma, epsilon, kij)
    _helmholtz(c, rho_number * c.c3)
end

function _thermo(c, T, eta, x, m, sigma, epsilon, kij)
    q = _curve(c, T, eta)
    isfinite(q.Z) && q.Z > 0.0 ||
        throw(DomainError(q.Z, "fugacity requires positive compressibility"))
    rho_number = eta / c.c3
    a = _gradient(T, rho_number, x, m, sigma, epsilon, kij)
    projection = 0.0
    for i in eachindex(x)
        projection += x[i] * a.g[i + 1]
    end
    common = a.v + q.Z - 1.0 - log(q.Z) - projection
    lnphi = [common + a.g[i + 1] for i in eachindex(x)]
    (P=q.P, Z=q.Z, a=a.v, aT=a.g[1], lnphi=lnphi,
     rho=rho_number / NUMBER_DENSITY_FACTOR, dp=q.dp)
end

function _bisect_zero(f, lo, hi)
    fl = f(lo)
    fh = f(hi)
    fl == 0.0 && return lo
    fh == 0.0 && return hi
    (fl < 0.0) != (fh < 0.0) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:100
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if fm == 0.0 || hi - lo < 2.0e-14
            return mid
        end
        if (fm < 0.0) == (fl < 0.0)
            lo = mid
            fl = fm
        else
            hi = mid
        end
    end
    0.5 * (lo + hi)
end

function _golden_minimum(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for iteration in 1:65
        if fa < fb
            hi, b, fb = b, a, fa
            a = hi - ratio * (hi - lo)
            fa = f(a)
        else
            lo, a, fa = a, b, fb
            b = lo + ratio * (hi - lo)
            fb = f(b)
        end
    end
    fa < fb ? a : b
end

# Separate the isotherm into monotone intervals using its spinodals.
# Local slope extrema are refined to resolve narrow near-critical loops.
function _isotherm(c, T)
    nodes = collect(range(0.0, ETA_MAX; length=361))
    append!(nodes, [10.0^z for z in range(-13.0, -1.7; length=65)])
    unique!(sort!(nodes))
    scale = KB * T * 1.0e30 / c.c3
    slope(e) = _curve(c, T, e).dp / scale
    slopes = [slope(e) for e in nodes]
    all(isfinite, slopes) ||
        error("Nonfinite isotherm: parameters exceed numerical range")
    extras = Float64[]
    for i in 2:(length(nodes) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extras, _golden_minimum(slope, nodes[i - 1], nodes[i + 1]))
        elseif slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            push!(extras, _golden_minimum(e -> -slope(e),
                                        nodes[i - 1], nodes[i + 1]))
        end
    end
    append!(nodes, extras)
    unique!(sort!(nodes))
    slopes = [slope(e) for e in nodes]
    spinodals = Float64[]
    for i in 1:(length(nodes) - 1)
        slopes[i] == 0.0 && push!(spinodals, nodes[i])
        if (slopes[i] < 0.0) != (slopes[i + 1] < 0.0)
            push!(spinodals, _bisect_zero(slope, nodes[i], nodes[i + 1]))
        end
    end
    edges = vcat(0.0, spinodals, ETA_MAX)
    unique!(sort!(edges))
    pressures = [_curve(c, T, e).P for e in edges]
    all(isfinite, pressures) ||
        error("Nonfinite pressure: parameters exceed numerical range")
    (c=c, T=T, eta=edges, pressure=pressures, scale=scale)
end

function _pressure_root(iso, P, lo, hi)
    fl = _curve(iso.c, iso.T, lo).P - P
    fh = _curve(iso.c, iso.T, hi).P - P
    tol = 1.0e-10 * P
    abs(fl) <= tol && return lo
    abs(fh) <= tol && return hi
    (fl < 0.0) != (fh < 0.0) || return nothing
    ideal = P / iso.scale
    eta = lo < ideal < hi ? ideal : 0.5 * (lo + hi)
    for iteration in 1:140
        q = _curve(iso.c, iso.T, eta)
        f = q.P - P
        abs(f) <= tol && return eta
        if (f < 0.0) == (fl < 0.0)
            lo, fl = eta, f
        else
            hi = eta
        end
        candidate = q.dp == 0.0 ? NaN : eta - f / q.dp
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = 0.5 * (lo + hi)
        end
        if candidate == eta
            abs(f) <= 1.0e-8 * P && return eta
            return nothing
        end
        eta = candidate
    end
    nothing
end

function _roots(iso, P)
    roots = Float64[]
    tol = 1.0e-10 * P
    for i in 1:(length(iso.eta) - 1)
        pl, ph = iso.pressure[i], iso.pressure[i + 1]
        min(pl, ph) - tol <= P <= max(pl, ph) + tol || continue
        r = _pressure_root(iso, P, iso.eta[i], iso.eta[i + 1])
        r === nothing && continue
        q = _curve(iso.c, iso.T, r)
        if r > 0.0 && q.Z > 0.0 &&
           q.dp >= -1.0e-9 * iso.scale &&
           abs(q.P - P) <= 1.0e-8 * P
            push!(roots, r)
        end
    end
    sort!(roots)
    answer = Float64[]
    for r in roots
        if isempty(answer) || abs(r - answer[end]) >
                              1.0e-11 * max(abs(r), abs(answer[end]), 1.0e-8)
            push!(answer, r)
        end
    end
    answer
end

function _reduced_g(c, T, eta)
    q = _curve(c, T, eta)
    q.a + q.Z - 1.0 - log(q.Z)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at specified molar density.
Returns pressure in Pa, full compressibility Z, residual molar Helmholtz
energy in J/mol, packing fraction, and convergence status.
Zero density is supported as the ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be a real number"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(T, xx, mm, ss, ee, kk)
    eta = rho * NUMBER_DENSITY_FACTOR * c.c3
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the physical domain"))
    q = _curve(c, T, eta)
    all(isfinite, (q.P, q.Z, q.a)) ||
        error("Nonfinite EOS result")
    (P_Pa=q.P, Z=q.Z, Ares_J_mol=R * T * q.a,
     eta=eta, converged=true)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "vapor", "liquid", or "stable".
The vapor/liquid choices select the lowest/highest mechanically stable
density roots. "stable" selects the root with minimum molar Gibbs energy
at the specified composition. Ares and Sres compare with the ideal gas
at the same temperature and density, matching the supplied public table.
Sres_TP_J_mol_K also returns the entropy residual at the same T and P;
Gres uses this pressure-reference entropy.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, mm, ss, ee, kk = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure in Pa")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, mm, ss, ee, kk)
    iso = _isotherm(c, T)
    roots = _roots(iso, P)
    isempty(roots) &&
        error("No converged mechanically stable density root in the physical domain")
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        roots[argmin([_reduced_g(c, T, e) for e in roots])]
    end
    q = _thermo(c, T, eta, xx, mm, ss, ee, kk)
    A = R * T * q.a
    H = R * T * (-T * q.aT + q.Z - 1.0)
    # Public entropy uses the ideal gas at the same T and density:
    # Sres(T,rho) = -(dAres/dT)|rho,x. Equation A.47 converts
    # this to the pressure-reference entropy used in A.48-A.50.
    S = R * (-T * q.aT - q.a)
    S_TP = S + R * log(q.Z)
    G = R * T * (q.a + q.Z - 1.0 - log(q.Z))
    mass_density = q.rho * sum(xx .* masses) / 1000.0
    all(isfinite, (q.rho, q.Z, A, H, S, S_TP, G, mass_density)) &&
        all(isfinite, q.lnphi) || error("Nonfinite thermodynamic result")
    (rho_mol_m3=q.rho, rho_mass_kg_m3=mass_density, Z=q.Z,
     Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
     Sres_TP_J_mol_K=S_TP, Gres_J_mol=G,
     lnphi=q.lnphi, eta=eta, P_calculated_Pa=q.P,
     density_roots_mol_m3=[e / c.c3 / NUMBER_DENSITY_FACTOR for e in roots],
     converged=abs(q.P - P) <= 1.0e-8 * P)
end

function _bubble_failure(reason)
    (P_Pa=NaN, y_vapor=[NaN, NaN], rho_liquid_mol_m3=NaN,
     rho_vapor_mol_m3=NaN, converged=false, reason=reason)
end

# Pure saturation, used also for binary composition endpoints.
function _saturation(T, m, sigma, epsilon)
    x = [1.0]
    k = zeros(1, 1)
    c = _prepare(T, x, m, sigma, epsilon, k)
    iso = _isotherm(c, T)
    length(iso.eta) >= 4 || return nothing
    hi = iso.pressure[2] * (1.0 - 1.0e-9)
    lo_limit = max(0.0, iso.pressure[end - 1])
    hi > lo_limit && hi > 0.0 || return nothing
    function residual(logP)
        P = exp(logP)
        roots = _roots(iso, P)
        length(roots) >= 2 || return nothing
        _reduced_g(c, T, last(roots)) - _reduced_g(c, T, first(roots))
    end
    upper = log(hi)
    lower = lo_limit > 0.0 ?
        log(lo_limit * (1.0 + 1.0e-9)) : upper - 35.0
    lower < upper || return nothing
    fl = residual(lower)
    fh = residual(upper)
    (fl === nothing || fh === nothing) && return nothing
    # Permit saturation pressures far below the initial logarithmic bracket.
    if lo_limit == 0.0
        for iteration in 1:18
            fl >= 0.0 && break
            lower -= 32.0
            lower > -650.0 || return nothing
            fl = residual(lower)
            fl === nothing && return nothing
        end
    end
    (fl < 0.0) != (fh < 0.0) || return nothing
    logP = 0.5 * (lower + upper)
    for iteration in 1:100
        logP = 0.5 * (lower + upper)
        f = residual(logP)
        f === nothing && return nothing
        if abs(f) < 2.0e-10 || upper - lower < 1.0e-11
            break
        end
        if (f < 0.0) == (fl < 0.0)
            lower, fl = logP, f
        else
            upper = logP
        end
    end
    P = exp(logP)
    roots = _roots(iso, P)
    length(roots) >= 2 || return nothing
    abs(residual(logP)) < 1.0e-8 || return nothing
    (P=P, rhoL=last(roots) / c.c3 / NUMBER_DENSITY_FACTOR,
     rhoV=first(roots) / c.c3 / NUMBER_DENSITY_FACTOR)
end

_sigmoid(w) = w >= 0.0 ? 1.0 / (1.0 + exp(-w)) :
                            exp(w) / (1.0 + exp(w))

function _softmax2(a, b)
    top = max(a, b)
    v1, v2 = exp(a - top), exp(b - top)
    total = v1 + v2
    ([v1 / total, v2 / total], top + log(total))
end

# The three unknowns are logarithmic liquid/vapor packing fractions
# and the vapor composition logit. Pressure equality and two component
# fugacity equalities are solved simultaneously.
function _bubble_residual(z, T, x, m, sigma, epsilon, kij, cL)
    all(isfinite, z) || return nothing
    (-700.0 < z[1] < log(ETA_MAX) &&
     -700.0 < z[2] < log(ETA_MAX) &&
     abs(z[3]) < 650.0) || return nothing
    eL, eV = exp(z[1]), exp(z[2])
    eL > eV + 1.0e-8 || return nothing
    y = [_sigmoid(z[3]), _sigmoid(-z[3])]
    cV = _prepare(T, y, m, sigma, epsilon, kij)
    pL = _curve(cL, T, eL)
    pV = _curve(cV, T, eV)
    (pL.P > 0.0 && pV.P > 0.0 && pL.dp > 0.0 && pV.dp > 0.0) ||
        return nothing
    L = _thermo(cL, T, eL, x, m, sigma, epsilon, kij)
    V = _thermo(cV, T, eV, y, m, sigma, epsilon, kij)
    r = [log(L.P) - log(V.P),
         log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
         log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2]]
    all(isfinite, r) ? r : nothing
end

function _newton_bubble(initial, f)
    z = copy(initial)
    r = f(z)
    r === nothing && return nothing
    for iteration in 1:75
        normr = maximum(abs, r)
        normr < 1.0e-9 && return z
        J = zeros(3, 3)
        for j in 1:3
            h = 2.0e-5
            success = false
            for attempt in 1:10
                plus, minus = copy(z), copy(z)
                plus[j] += h
                minus[j] -= h
                rp, rm = f(plus), f(minus)
                if rp !== nothing && rm !== nothing
                    J[:, j] = (rp - rm) / (2.0 * h)
                    success = true
                    break
                elseif rp !== nothing
                    J[:, j] = (rp - r) / h
                    success = true
                    break
                elseif rm !== nothing
                    J[:, j] = (r - rm) / h
                    success = true
                    break
                end
                h *= 0.5
            end
            success || return nothing
        end
        step = try
            -(J \ r)
        catch
            return nothing
        end
        all(isfinite, step) || return nothing
        largest = maximum(abs, step)
        largest > 2.5 && (step *= 2.5 / largest)
        alpha = 1.0
        accepted = false
        for attempt in 1:24
            trial = z + alpha * step
            rr = f(trial)
            if rr !== nothing &&
               maximum(abs, rr) < normr * (1.0 - 1.0e-4 * alpha)
                z, r = trial, rr
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    nothing
end

function _finish_bubble(z, T, x, m, sigma, epsilon, kij, isoL)
    eL, eV = exp(z[1]), exp(z[2])
    y = [_sigmoid(z[3]), _sigmoid(-z[3])]
    y ./= sum(y)
    cV = _prepare(T, y, m, sigma, epsilon, kij)
    L = _thermo(isoL.c, T, eL, x, m, sigma, epsilon, kij)
    V = _thermo(cV, T, eV, y, m, sigma, epsilon, kij)
    P = 0.5 * (L.P + V.P)
    rootsL = _roots(isoL, P)
    rootsV = _roots(_isotherm(cV, T), P)
    (isempty(rootsL) || isempty(rootsV)) && return nothing
    # Verify the converged states belong to the requested fluid branches.
    abs(last(rootsL) - eL) <= 2.0e-6 * max(eL, 1.0e-5) || return nothing
    abs(first(rootsV) - eV) <= 2.0e-6 * max(eV, 1.0e-5) || return nothing
    residual = maximum(abs, [
        log(L.P / V.P),
        log(x[1]) + L.lnphi[1] - log(y[1]) - V.lnphi[1],
        log(x[2]) + L.lnphi[2] - log(y[2]) - V.lnphi[2]])
    residual < 1.0e-8 || return nothing
    (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=L.rho,
     rho_vapor_mol_m3=V.rho, lnphi_liquid=L.lnphi,
     lnphi_vapor=V.lnphi, equilibrium_residual=residual,
     converged=true)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point using explicit component parameters.
Pure fluids and binary pure-component endpoints are also supported.
A separated, mechanically stable liquid/vapor solution is required.
Failure returns `converged=false`, NaN numerical fields, and a reason.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, mm, ss, ee, kk =
        _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    n = length(x)
    _masses(molar_mass_g_mol, n)
    if n == 1 || any(q -> q == 0.0, x)
        i = argmax(x)
        sat = _saturation(T, [mm[i]], [ss[i]], [ee[i]])
        if sat === nothing
            return (P_Pa=NaN, y_vapor=fill(NaN, n),
                    rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
                    converged=false, reason="No separated pure-fluid saturation found")
        end
        return (P_Pa=sat.P, y_vapor=copy(x),
                rho_liquid_mol_m3=sat.rhoL, rho_vapor_mol_m3=sat.rhoV,
                converged=true)
    end
    cL = _prepare(T, x, mm, ss, ee, kk)
    isoL = _isotherm(cL, T)
    f(z) = _bubble_residual(z, T, x, mm, ss, ee, kk, cL)

    # The initial liquid fugacities provide a parameterized ideal-vapor
    # estimate of both pressure and composition. Multiple pressure and
    # composition seeds handle asymmetric mixtures and difficult starts.
    for exponent in range(-24.0, 0.0; length=25)
        baseP = isoL.scale * exp(exponent)
        isfinite(baseP) && baseP > 0.0 || continue
        roots0 = _roots(isoL, baseP)
        isempty(roots0) && continue
        L0 = _thermo(cL, T, last(roots0), x, mm, ss, ee, kk)
        y0, logsum = _softmax2(log(x[1]) + L0.lnphi[1],
                              log(x[2]) + L0.lnphi[2])
        logestimate = clamp(log(baseP) + logsum, -650.0, 650.0)
        candidates = [exp(logestimate),
                      exp(0.5 * (log(baseP) + logestimate)), baseP]
        for P in candidates
            rootsL = _roots(isoL, P)
            isempty(rootsL) && continue
            eL = last(rootsL)
            L = _thermo(cL, T, eL, x, mm, ss, ee, kk)
            yestimate, unused = _softmax2(log(x[1]) + L.lnphi[1],
                                          log(x[2]) + L.lnphi[2])
            for y in (yestimate, y0, x, [0.02, 0.98], [0.98, 0.02])
                all(q -> q > 0.0, y) || continue
                cV = _prepare(T, y, mm, ss, ee, kk)
                rootsV = _roots(_isotherm(cV, T), P)
                isempty(rootsV) && continue
                eV = first(rootsV)
                eL > eV + 1.0e-8 || continue
                initial = [log(eL), log(eV), log(y[1]) - log(y[2])]
                solution = _newton_bubble(initial, f)
                solution === nothing && continue
                result = _finish_bubble(solution, T, x, mm, ss, ee, kk, isoL)
                result === nothing || return result
            end
        end
    end
    _bubble_failure("No separated liquid/vapor equilibrium converged")
end

end