module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_AV = 6.02214076e23
const NUMBER_TO_MOLAR = 1.0e30 / N_AV
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Univariate derivative arithmetic. d and dd are actual derivatives,
# not Taylor coefficients. It is used for density, temperature, and
# each independent composition coordinate.
struct D2 <: Number
    v::Float64
    d::Float64
    dd::Float64
end

D2(v::Real) = D2(Float64(v), 0.0, 0.0)

Base.zero(::Type{D2}) = D2(0.0)
Base.one(::Type{D2}) = D2(1.0)
Base.zero(::D2) = D2(0.0)
Base.one(::D2) = D2(1.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::D2, b::Real) = a + D2(b)
Base.:+(a::Real, b::D2) = D2(a) + b
Base.:-(a::D2) = D2(-a.v, -a.d, -a.dd)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:-(a::D2, b::Real) = a - D2(b)
Base.:-(a::Real, b::D2) = D2(a) - b

function Base.:*(a::D2, b::D2)
    D2(a.v * b.v,
       a.d * b.v + a.v * b.d,
       a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd)
end

Base.:*(a::D2, b::Real) = D2(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::D2) = b * a

function Base.inv(a::D2)
    q = inv(a.v)
    D2(q, -a.d * q^2, 2.0 * a.d^2 * q^3 - a.dd * q^2)
end

Base.:/(a::D2, b::D2) = a * inv(b)
Base.:/(a::D2, b::Real) = a * inv(b)
Base.:/(a::Real, b::D2) = a * inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return one(a)
    n < 0 && return inv(a^(-n))
    result = one(a)
    factor = a
    k = n
    while k > 0
        if isodd(k)
            result = result * factor
        end
        k = k >> 1
        if k > 0
            factor = factor * factor
        end
    end
    result
end

function Base.exp(a::D2)
    e = exp(a.v)
    D2(e, e * a.d, e * (a.dd + a.d^2))
end

function Base.log(a::D2)
    q = inv(a.v)
    D2(log(a.v), a.d * q, a.dd * q - (a.d * q)^2)
end

function Base.log1p(a::D2)
    q = inv(1.0 + a.v)
    D2(log1p(a.v), a.d * q, a.dd * q - (a.d * q)^2)
end

Base.isfinite(a::D2) = isfinite(a.v) && isfinite(a.d) && isfinite(a.dd)

# Full-precision coefficients from PERTPAR in the supplied Fortran.
# The factors in B are part of the coefficient values and are applied once.
const A = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const B = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     2.0 * (-0.12787874908050)),
    (3.0 * (-1.33419498282114), 3.0 * 1.29752244631769,
     3.0 * (-3.05195205099107)),
    (4.0 * (-5.25089420371162), 4.0 * (-4.30386791194303),
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     5.0 * (-7.76088601041257)),
    (6.0 * 34.4252230677698, 6.0 * (-26.9710769414608),
     6.0 * 15.6044623461691),
    (7.0 * (-50.8003365888685), 7.0 * (-23.6010990650801),
     7.0 * (-4.23812936930675))
)

function _scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    q = Float64(v)
    isfinite(q) || throw(ArgumentError("$name must be finite"))
    q
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    q = try
        Float64.(collect(v))
    catch
        throw(ArgumentError("$name must contain real numbers"))
    end
    all(isfinite, q) || throw(ArgumentError("$name must contain finite values"))
    q
end

function _inputs(T, x, m, sigma, epsilon, kij; masses=nothing)
    t = _scalar(T, "T_K")
    t > 0.0 || throw(ArgumentError("T_K must be positive"))

    xv = _vector(x, "x")
    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    n = length(xv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    (length(mv) == n && length(sv) == n && length(ev) == n) ||
        throw(ArgumentError("component vectors must have equal lengths"))

    all(v -> v >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    (sx > 0.0 && abs(sx - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    all(v -> v > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v >= 0.0, ev) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    kv = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numbers"))
    end
    all(isfinite, kv) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kv[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kv[i, i] = 0.0
        for j in (i + 1):n
            tol = 1.0e-12 * max(1.0, abs(kv[i, j]), abs(kv[j, i]))
            abs(kv[i, j] - kv[j, i]) <= tol ||
                throw(ArgumentError("kij must be symmetric"))
            k = 0.5 * kv[i, j] + 0.5 * kv[j, i]
            kv[i, j] = k
            kv[j, i] = k
        end
    end

    mw = nothing
    if masses !== nothing
        mw = _vector(masses, "molar_mass_g_mol")
        length(mw) == n ||
            throw(ArgumentError("molar masses have incorrect dimensions"))
        all(v -> v > 0.0, mw) ||
            throw(ArgumentError("molar masses must be positive"))
    end
    (T=t, x=xv, m=mv, sigma=sv, epsilon=ev, kij=kv, masses=mw)
end

# No normalization occurs here: independent mole-fraction derivatives
# require an off-simplex extension of the Helmholtz function.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6.0) *
        sum(x[i] * m[i] * d[i]^(j - 1) for i in 1:n), 4)

    f1 = 1.0 - 1.0 / mb
    f2 = f1 * (1.0 - 2.0 / mb)
    aa = [A[j][1] + f1 * A[j][2] + f2 * A[j][3] for j in 1:7]
    bb = [B[j][1] + f1 * B[j][2] + f2 * B[j][3] for j in 1:7]

    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = 0.5 * sigma[i] + 0.5 * sigma[j]
        eij_T = sqrt(epsilon[i]) * sqrt(epsilon[j]) *
                (1.0 - kij[i, j]) / T
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 = s1 + w * eij_T
        s2 = s2 + w * eij_T^2
    end
    (T=T, x=x, m=m, sigma=sigma, epsilon=epsilon, kij=kij,
     d=d, c=c, mbar=mb, aa=aa, bb=bb, s1=s1, s2=s2)
end

function _prepared(inp)
    c = _prepare(inp.T, inp.x, inp.m, inp.sigma, inp.epsilon, inp.kij)
    (all(isfinite, c.c) && all(isfinite, c.aa) &&
     all(isfinite, c.bb) && all(isfinite, (c.mbar, c.s1, c.s2)) &&
     c.c[4] > 0.0) ||
        throw(ArgumentError("parameters exceed the numerical range of Float64"))
    c
end

function _horner(a, z)
    q = a[end]
    for i in (length(a) - 1):-1:1
        q = q * z + a[i]
    end
    q
end

# Reduced residual Helmholtz energy, Ares/(N k T).
# c[n+1] = (pi/6) sum_i x_i m_i d_i^n and eta = rho_number*c[4].
function _helmholtz(c, eta)
    c0, c1, c2, c3 = c.c
    u = 1.0 - eta
    rho = eta / c3

    # Algebraic form of A.6 without divisions by eta or rho.
    aa = 3.0 * c1 * c2 / (c0 * c3)
    bb = c2^3 / (c0 * c3^2)
    ahs = eta * (aa / u + bb / u^2) + (bb - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs

    for i in eachindex(c.x)
        q = (0.5 * c.d[i]) * c2 * rho
        gm1 = eta / u + 3.0 * q / u^2 + 2.0 * q^2 / u^3
        ahc = ahc - c.x[i] * (c.m[i] - 1.0) * log1p(gm1)
    end

    I1 = _horner(c.aa, eta)
    I2 = _horner(c.bb, eta)
    F = (8.0 * eta - 2.0 * eta^2) / u^4
    G = (20.0 * eta - 27.0 * eta^2 +
         12.0 * eta^3 - 2.0 * eta^4) / (u * (2.0 - eta))^2

    # Reciprocal required by the documented correction to A.11.
    C1 = inv(1.0 + c.mbar * F + (1.0 - c.mbar) * G)
    adisp = -2.0 * pi * rho * I1 * c.s1 -
             pi * rho * c.mbar * C1 * I2 * c.s2
    ahc + adisp
end

function _point(c, eta::Float64)
    a = _helmholtz(c, D2(eta, 1.0, 0.0))
    Z = 1.0 + eta * a.d
    q = Z + eta * (a.d + eta * a.dd)
    scale = R * c.T * NUMBER_TO_MOLAR / c.c[4]
    P = scale * eta * Z
    dp = scale * q
    (eta=eta, P=P, Z=Z, a=a.v, q=q, dp=dp, scale=scale)
end

function _check_point(p)
    all(isfinite, (p.P, p.Z, p.a, p.q, p.dp, p.scale)) ||
        throw(ErrorException("nonfinite equation-of-state evaluation"))
    p
end

_molar_density(c, eta) = (eta / c.c[4]) * NUMBER_TO_MOLAR

function _lnphi(c, eta)
    p = _check_point(_point(c, Float64(eta)))
    p.Z > 0.0 || throw(DomainError(p.Z, "fugacity requires positive Z"))
    rho = eta / c.c[4]
    n = length(c.x)
    dx = zeros(n)
    for k in 1:n
        xd = [D2(c.x[j], j == k ? 1.0 : 0.0, 0.0) for j in 1:n]
        cd = _prepare(c.T, xd, c.m, c.sigma, c.epsilon, c.kij)
        a = _helmholtz(cd, rho * cd.c[4])
        dx[k] = a.d
    end
    base = p.a + (p.Z - 1.0) - log(p.Z) - dot(c.x, dx)
    result = dx .+ base
    all(isfinite, result) ||
        throw(ErrorException("nonfinite fugacity coefficient"))
    (lnphi=result, point=p)
end

function _state_properties(c, eta, masses, targetP, phase)
    f = _lnphi(c, eta)
    p = f.point
    rho_number = eta / c.c[4]
    td = D2(c.T, 1.0, 0.0)
    ct = _prepare(td, c.x, c.m, c.sigma, c.epsilon, c.kij)
    aT = _helmholtz(ct, rho_number * ct.c[4]).d

    RT = R * c.T
    Ares = RT * p.a
    Hres = RT * (-c.T * aT + p.Z - 1.0)
    # The public entropy column uses the ideal gas at the same T and
    # density. A.47 converts this to the same-T,P reference used by Gres.
    Sres = R * (-c.T * aT - p.a)
    Sres_TP = Sres + R * log(p.Z)
    Gres = RT * (p.a + p.Z - 1.0 - log(p.Z))
    rho_molar = _molar_density(c, eta)
    rho_mass = rho_molar * dot(c.x, masses) / 1000.0

    all(isfinite, (Ares, Hres, Sres, Sres_TP, Gres, rho_molar, rho_mass)) ||
        throw(ErrorException("nonfinite thermodynamic properties"))

    (rho_mol_m3=rho_molar, Z=p.Z, Ares_J_mol=Ares,
     Hres_J_mol=Hres, Sres_J_mol_K=Sres, lnphi=f.lnphi,
     converged=true, Sres_TP_J_mol_K=Sres_TP,
     Gres_J_mol=Gres, rho_mass_kg_m3=rho_mass,
     eta=eta, P_Pa=p.P, target_P_Pa=targetP, phase=phase)
end

# Density roots are found on mechanically stable portions of an isotherm.
# A mixed logarithmic/linear grid resolves dilute and dense behavior.
const ETA_GRID = sort!(unique!(vcat(
    [0.0],
    10.0 .^ collect(range(-14.0, stop=-2.0, length=72)),
    collect(range(0.01, stop=ETA_MAX, length=401))
)))

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0.0 && return a
    fb == 0.0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:100
        mid = a + 0.5 * (b - a)
        (mid == a || mid == b) && return mid
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(fa)
            a = mid
            fa = fm
        else
            b = mid
            fb = fm
        end
    end
    a + 0.5 * (b - a)
end

function _golden_min(f, a, b)
    gr = (sqrt(5.0) - 1.0) / 2.0
    x1 = b - gr * (b - a)
    x2 = a + gr * (b - a)
    f1 = f(x1)
    f2 = f(x2)
    for iteration in 1:55
        if f1 < f2
            b = x2
            x2 = x1
            f2 = f1
            x1 = b - gr * (b - a)
            f1 = f(x1)
        else
            a = x1
            x1 = x2
            f1 = f2
            x2 = a + gr * (b - a)
            f2 = f(x2)
        end
    end
    f1 < f2 ? (x1, f1) : (x2, f2)
end

function _isotherm(c)
    qfun = eta -> _check_point(_point(c, Float64(eta))).q
    qvals = [qfun(e) for e in ETA_GRID]
    stationary = Float64[]

    for i in 1:(length(ETA_GRID) - 1)
        a = ETA_GRID[i]
        b = ETA_GRID[i + 1]
        qa = qvals[i]
        qb = qvals[i + 1]
        qa == 0.0 && a > 0.0 && push!(stationary, a)
        if signbit(qa) != signbit(qb) && qa != 0.0 && qb != 0.0
            push!(stationary, _bisect_zero(qfun, a, b))
        end
    end

    # Find narrow negative derivative wells near a critical point even
    # when no grid sample lies inside the unstable interval.
    for i in 2:(length(ETA_GRID) - 1)
        if qvals[i] > 0.0 && qvals[i - 1] > 0.0 && qvals[i + 1] > 0.0 &&
           qvals[i] <= qvals[i - 1] && qvals[i] <= qvals[i + 1]
            a = ETA_GRID[i - 1]
            b = ETA_GRID[i + 1]
            em, qm = _golden_min(qfun, a, b)
            if qm < 0.0
                push!(stationary, _bisect_zero(qfun, a, em))
                push!(stationary, _bisect_zero(qfun, em, b))
            end
        end
    end

    sort!(stationary)
    turns = Float64[]
    for e in stationary
        if 0.0 < e < ETA_MAX &&
           (isempty(turns) || abs(e - turns[end]) > 2.0e-12)
            push!(turns, e)
        end
    end

    bounds = vcat([0.0], turns, [ETA_MAX])
    intervals = NamedTuple[]
    for i in 1:(length(bounds) - 1)
        lo = bounds[i]
        hi = bounds[i + 1]
        if qfun(lo + 0.5 * (hi - lo)) > 0.0
            pl = _point(c, lo).P
            ph = _point(c, hi).P
            if ph > pl
                push!(intervals, (lo=lo, hi=hi, pmin=pl, pmax=ph))
            end
        end
    end
    (ctx=c, intervals=intervals, turns=turns)
end

_pressure_tol(P, scale, eta) =
    max(2.0e-11 * abs(P),
        64.0 * eps(Float64) * abs(scale * eta),
        floatmin(Float64))

function _root_interval(c, P, interval)
    lo = interval.lo
    hi = interval.hi
    flo = interval.pmin - P
    fhi = interval.pmax - P

    # A root outside an interval is not accepted by extrapolation.
    flo <= 0.0 && fhi >= 0.0 || return nothing

    scale = R * c.T * NUMBER_TO_MOLAR / c.c[4]
    eta = P / scale
    if !(lo < eta < hi)
        eta = lo + 0.5 * (hi - lo)
    end
    best = eta
    besterr = Inf

    for iteration in 1:150
        p = _check_point(_point(c, eta))
        f = p.P - P
        if abs(f) < besterr
            best = eta
            besterr = abs(f)
        end
        if eta > 0.0 && p.q > 0.0 &&
           abs(f) <= _pressure_tol(P, scale, eta)
            return eta
        end

        if f < 0.0
            lo = eta
        else
            hi = eta
        end

        candidate = p.dp > 0.0 ? eta - f / p.dp : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        if candidate == eta || candidate == lo || candidate == hi
            candidate = lo + 0.5 * (hi - lo)
        end
        if candidate == eta || candidate == lo || candidate == hi
            break
        end
        eta = candidate
    end

    p = _point(c, best)
    if best > 0.0 && p.q > 0.0 &&
       abs(p.P - P) <= _pressure_tol(P, p.scale, best)
        return best
    end
    nothing
end

function _roots(iso, P)
    roots = Float64[]
    for interval in iso.intervals
        if interval.pmin <= P <= interval.pmax
            e = _root_interval(iso.ctx, P, interval)
            if e !== nothing
                if isempty(roots) ||
                   !isapprox(e, roots[end]; rtol=1.0e-10, atol=0.0)
                    push!(roots, e)
                end
            end
        end
    end
    sort!(roots)
    roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. All inputs use SI
except sigma_A (angstrom). Zero density is supported. Negative EOS pressures
inside an admissible density interval are returned as mathematical EOS values.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    inp = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _scalar(rho_mol_m3, "rho_mol_m3")
    rho >= 0.0 || throw(ArgumentError("rho_mol_m3 must be nonnegative"))
    c = _prepared(inp)
    eta = (rho / NUMBER_TO_MOLAR) * c.c[4]
    0.0 <= eta < ETA_MAX ||
        throw(ArgumentError("density is outside the packing-fraction domain"))
    p = _check_point(_point(c, eta))
    (P_Pa=p.P, Z=p.Z, Ares_J_mol=R * inp.T * p.a,
     converged=true, eta=eta, mechanically_stable=p.q > 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Calculate a homogeneous state. phase is "stable", "vapor", or "liquid".
The stable choice minimizes molar Gibbs energy over mechanically stable
density roots at the supplied composition. It does not perform a flash.

Sres_J_mol_K uses the ideal-gas reference at the same temperature and
density, matching the supplied public entropy column. Sres_TP_J_mol_K
uses the same-temperature, same-pressure reference (A.47).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    inp = _inputs(T_K, x, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)
    P = _scalar(P_Pa, "P_Pa")
    P > 0.0 || throw(ArgumentError("P_Pa must be positive"))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepared(inp)
    iso = _isotherm(c)
    roots = _roots(iso, P)
    isempty(roots) &&
        throw(ErrorException("no converged mechanically stable density root"))

    eta = roots[1]
    if ph == "liquid"
        eta = roots[end]
    elseif ph == "stable"
        scores = [
            begin
                p = _point(c, e)
                p.a + p.Z - 1.0 - log(p.Z)
            end
            for e in roots
        ]
        eta = roots[argmin(scores)]
    end
    _state_properties(c, eta, inp.masses, P, ph)
end

function _bubble_failure(n, message)
    (P_Pa=NaN, y_vapor=fill(NaN, n),
     rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
     converged=false, message=message)
end

function _pure_trial(iso, logP)
    P = exp(logP)
    roots = _roots(iso, P)
    length(roots) >= 2 || return nothing
    ev = roots[1]
    el = roots[end]
    log(el / ev) > 1.0e-5 || return nothing
    pl = _point(iso.ctx, el)
    pv = _point(iso.ctx, ev)
    pl.P > 0.0 && pv.P > 0.0 || return nothing
    max(abs(pl.P / P - 1.0), abs(pv.P / P - 1.0)) <= 2.0e-7 ||
        return nothing
    gl = pl.a + pl.Z - 1.0 - log(pl.Z)
    gv = pv.a + pv.Z - 1.0 - log(pv.Z)
    (P=P, etaL=el, etaV=ev, residual=gl - gv)
end

function _saturation(c)
    iso = _isotherm(c)
    length(iso.intervals) >= 2 || return nothing
    vap = iso.intervals[1]
    liq = iso.intervals[end]
    lower = max(0.0, vap.pmin, liq.pmin)
    upper = min(vap.pmax, liq.pmax)
    upper > lower && upper > 0.0 || return nothing

    width = upper - lower
    low = max(lower + 1.0e-12 * width, upper * 1.0e-14)
    high = upper - 1.0e-10 * width
    high > low > 0.0 || return nothing

    logs = collect(range(log(low), stop=log(high), length=100))
    previous = nothing
    previous_log = NaN

    for lp in logs
        trial = _pure_trial(iso, lp)
        trial === nothing && continue
        if abs(trial.residual) <= 2.0e-9
            return trial
        end
        if previous !== nothing &&
           signbit(trial.residual) != signbit(previous.residual)
            a = previous_log
            b = lp
            fa = previous.residual
            for iteration in 1:90
                mid = a + 0.5 * (b - a)
                q = _pure_trial(iso, mid)
                q === nothing && return nothing
                if abs(q.residual) <= 2.0e-9
                    return q
                end
                if signbit(q.residual) == signbit(fa)
                    a = mid
                    fa = q.residual
                else
                    b = mid
                end
                (a == b || mid == a && mid == b) && break
            end
            return nothing
        end
        previous = trial
        previous_log = lp
    end
    nothing
end

# Stable two-component logistic mapping, preserving trace components.
function _composition(v)
    if v >= 0.0
        e = exp(-v)
        [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(v)
        [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

_logit(x) = log(x) - log1p(-x)

# Unknowns are log(eta_liquid), log(eta_vapor), and log(y1/y2).
# Residuals are log pressure ratio and two log fugacity ratios.
function _try_coexist(cL, u)
    all(isfinite, u) || return nothing
    abs(u[3]) < 700.0 || return nothing
    etaL = exp(u[1])
    etaV = exp(u[2])
    0.0 < etaV < etaL < ETA_MAX || return nothing
    etaL > etaV * (1.0 + 1.0e-7) || return nothing
    y = _composition(u[3])
    all(v -> v > 0.0, y) || return nothing

    try
        cV = _prepare(cL.T, y, cL.m, cL.sigma, cL.epsilon, cL.kij)
        pL = _check_point(_point(cL, etaL))
        pV = _check_point(_point(cV, etaV))
        pL.P > 0.0 && pV.P > 0.0 && pL.q > 0.0 && pV.q > 0.0 ||
            return nothing
        fL = _lnphi(cL, etaL).lnphi
        fV = _lnphi(cV, etaV).lnphi
        rp = log(pL.P) - log(pV.P)
        residual = [
            rp,
            log(cL.x[1]) - log(y[1]) + fL[1] - fV[1] + rp,
            log(cL.x[2]) - log(y[2]) + fL[2] - fV[2] + rp
        ]
        all(isfinite, residual) || return nothing
        (r=residual, etaL=etaL, etaV=etaV, y=y,
         pL=pL, pV=pV, cV=cV, lnphiL=fL, lnphiV=fV)
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
end

function _coexist_jacobian(cL, u, f)
    J = zeros(3, 3)
    for j in 1:3
        h = 2.0e-5
        complete = false
        for attempt in 1:10
            up = copy(u)
            um = copy(u)
            up[j] += h
            um[j] -= h
            fp = _try_coexist(cL, up)
            fm = _try_coexist(cL, um)
            if fp !== nothing && fm !== nothing
                J[:, j] = (fp.r .- fm.r) ./ (2.0 * h)
                complete = true
                break
            elseif attempt == 10
                if fp !== nothing
                    J[:, j] = (fp.r .- f.r) ./ h
                    complete = true
                elseif fm !== nothing
                    J[:, j] = (f.r .- fm.r) ./ h
                    complete = true
                end
            end
            h *= 0.25
        end
        complete || return nothing
    end
    all(isfinite, J) ? J : nothing
end

function _solve_coexist(cL, start)
    u = copy(start)
    f = _try_coexist(cL, u)
    f === nothing && return nothing

    for iteration in 1:75
        maximum(abs, f.r) <= 5.0e-9 &&
            return (state=f, u=u, iterations=iteration)

        J = _coexist_jacobian(cL, u, f)
        J === nothing && return nothing
        merit = norm(f.r)
        accepted = false
        diagonal = Diagonal([max(sum(abs2, J[:, j]), 1.0) for j in 1:3])

        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1, 10.0)
            step = try
                if damping == 0.0
                    -(J \ f.r)
                else
                    -((transpose(J) * J + damping * diagonal) \
                      (transpose(J) * f.r))
                end
            catch err
                err isa InterruptException && rethrow()
                nothing
            end
            step === nothing && continue
            all(isfinite, step) || continue

            largest = maximum(abs, step)
            if largest > 2.0
                step .*= 2.0 / largest
            end

            factor = 1.0
            for backtrack in 1:24
                candidate = u .+ factor .* step
                fc = _try_coexist(cL, candidate)
                if fc !== nothing &&
                   (norm(fc.r) < merit * (1.0 - 1.0e-4 * factor) ||
                    maximum(abs, fc.r) <= 5.0e-9)
                    u = candidate
                    f = fc
                    accepted = true
                    break
                end
                factor *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end

    maximum(abs, f.r) <= 5.0e-9 ?
        (state=f, u=u, iterations=75) : nothing
end

# A sampled tangent-plane check rejects readily detectable competing
# phases. This is an additional check, not a proof of global stability.
function _sampled_stability(cL, f, P)
    chemical = log.(cL.x) .+ f.lnphiL
    fractions = sort!(unique!(vcat(
        [0.0, 0.05, 0.15, 0.30, 0.50, 0.70, 0.85, 0.95, 1.0],
        [cL.x[1], f.y[1]]
    )))
    for z1 in fractions
        z = [z1, 1.0 - z1]
        c = _prepare(cL.T, z, cL.m, cL.sigma, cL.epsilon, cL.kij)
        roots = _roots(_isotherm(c), P)
        isempty(roots) && return false
        for eta in roots
            lnphi = _lnphi(c, eta).lnphi
            tpd = 0.0
            for i in 1:2
                if z[i] > 0.0
                    tpd += z[i] * (log(z[i]) + lnphi[i] - chemical[i])
                end
            end
            tpd >= -2.0e-6 || return false
        end
    end
    true
end

function _verify_bubble(cL, isoL, solution)
    f = solution.state
    log(f.etaL / f.etaV) > 1.0e-5 || return nothing

    rhoL = _molar_density(cL, f.etaL)
    rhoV = _molar_density(f.cV, f.etaV)
    if abs(log(rhoL / rhoV)) < 1.0e-5 &&
       maximum(abs, cL.x .- f.y) < 1.0e-5
        return nothing
    end

    P = exp(0.5 * (log(f.pL.P) + log(f.pV.P)))
    rootsL = _roots(isoL, P)
    rootsV = _roots(_isotherm(f.cV), P)
    isempty(rootsL) && return nothing
    isempty(rootsV) && return nothing

    etaL = rootsL[end]
    etaV = rootsV[1]
    abs(log(etaL / f.etaL)) <= 5.0e-6 || return nothing
    abs(log(etaV / f.etaV)) <= 5.0e-6 || return nothing

    corrected_u = [log(etaL), log(etaV), solution.u[3]]
    corrected = _try_coexist(cL, corrected_u)
    corrected === nothing && return nothing
    maximum(abs, corrected.r) <= 2.0e-7 || return nothing
    _sampled_stability(cL, corrected, P) || return nothing

    y = copy(corrected.y)
    y ./= sum(y)
    (P_Pa=P, y_vapor=y,
     rho_liquid_mol_m3=_molar_density(cL, etaL),
     rho_vapor_mol_m3=_molar_density(corrected.cV, etaV),
     converged=true, iterations=solution.iterations,
     max_log_fugacity_residual=maximum(abs, corrected.r[2:3]),
     pressure_relative_residual=abs(expm1(corrected.r[1])))
end

function _binary_bubble(inp)
    cL = _prepared(inp)
    isoL = _isotherm(cL)
    isempty(isoL.intervals) &&
        return _bubble_failure(2, "no mechanically stable liquid branch")

    # Pure saturation results are seeds only; a supercritical component
    # does not prevent a binary calculation.
    pureP = fill(NaN, 2)
    for i in 1:2
        cp = _prepare(inp.T, [1.0], [inp.m[i]], [inp.sigma[i]],
                      [inp.epsilon[i]], zeros(1, 1))
        sat = _saturation(cp)
        if sat !== nothing
            pureP[i] = sat.P
        end
    end

    vx = log(inp.x[1]) - log(inp.x[2])
    logits = [vx + shift for shift in (-9.0, -4.5, 0.0, 4.5, 9.0)]
    append!(logits, [_logit(y) for y in
                     (0.0001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.9999)])
    preferredP = Float64[]
    for p in pureP
        isfinite(p) && p > 0.0 && push!(preferredP, p)
    end
    if all(isfinite, pureP)
        guessP = dot(inp.x, pureP)
        guessY = inp.x .* pureP ./ guessP
        push!(logits, log(guessY[1]) - log(guessY[2]))
        append!(preferredP, [0.3 * guessP, guessP, 3.0 * guessP])
    end
    logits = sort!(unique!(filter(v -> isfinite(v) && abs(v) < 690.0, logits)))

    seeds = NamedTuple[]
    liquid_interval = isoL.intervals[end]

    for v in logits
        y = _composition(v)
        cV = _prepare(inp.T, y, inp.m, inp.sigma, inp.epsilon, inp.kij)
        isoV = _isotherm(cV)
        isempty(isoV.intervals) && continue
        vapor_interval = isoV.intervals[1]

        lower = max(0.0, liquid_interval.pmin, vapor_interval.pmin)
        upper = min(liquid_interval.pmax, vapor_interval.pmax)
        upper > lower && upper > 0.0 || continue
        width = upper - lower
        low = max(lower + 1.0e-10 * width, upper * 1.0e-12)
        high = upper - 1.0e-9 * width
        high > low > 0.0 || continue

        pressures = exp.(collect(range(log(low), stop=log(high), length=22)))
        append!(pressures, [lower + f * width for f in (0.03, 0.1, 0.3, 0.6, 0.9)])
        append!(pressures, [p for p in preferredP if low < p < high])
        sort!(unique!(pressures))

        for P in pressures
            rootsL = _roots(isoL, P)
            rootsV = _roots(isoV, P)
            isempty(rootsL) && continue
            isempty(rootsV) && continue
            etaL = rootsL[end]
            etaV = rootsV[1]
            etaL > etaV * (1.0 + 1.0e-5) || continue
            u = [log(etaL), log(etaV), v]
            f = _try_coexist(cL, u)
            f === nothing && continue
            push!(seeds, (score=norm(f.r), u=u))
        end
    end

    isempty(seeds) &&
        return _bubble_failure(2, "no admissible liquid/vapor initialization")
    sort!(seeds; by=s -> s.score)

    attempts = min(length(seeds), 180)
    for k in 1:attempts
        solution = _solve_coexist(cL, seeds[k].u)
        solution === nothing && continue
        verified = _verify_bubble(cL, isoL, solution)
        verified === nothing || return verified
    end

    _bubble_failure(2,
        "bounded multistart search did not find a verified distinct bubble solution")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point. One-component inputs and pure composition
endpoints are also accepted and calculated as pure-fluid saturation.
Failure is reported with converged=false and a message; invalid inputs throw
ArgumentError. Association and explicit polar terms are not included.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    inp = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
                  masses=molar_mass_g_mol)
    n = length(inp.x)

    try
        if n == 1 || any(v -> v == 0.0, inp.x)
            i = argmax(inp.x)
            cp = _prepare(inp.T, [1.0], [inp.m[i]], [inp.sigma[i]],
                          [inp.epsilon[i]], zeros(1, 1))
            sat = _saturation(cp)
            sat === nothing &&
                return _bubble_failure(n, "no resolved pure-fluid saturation state")
            return (
                P_Pa=sat.P, y_vapor=copy(inp.x),
                rho_liquid_mol_m3=_molar_density(cp, sat.etaL),
                rho_vapor_mol_m3=_molar_density(cp, sat.etaV),
                converged=true,
                max_log_fugacity_residual=abs(sat.residual)
            )
        end
        _binary_bubble(inp)
    catch err
        err isa InterruptException && rethrow()
        _bubble_failure(n, "bubble calculation failed: " * sprint(showerror, err))
    end
end

end