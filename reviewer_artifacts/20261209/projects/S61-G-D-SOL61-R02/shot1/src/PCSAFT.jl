module PCSAFT

using LinearAlgebra: I, SingularException

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const K_B = R / N_A
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0))
const ETA_CAP = ETA_MAX * (1.0 - 1.0e-10)

# Rows correspond to polynomial powers 0 through 6.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

# The multipliers in Gross's Fortran are part of the b coefficients.
const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (1.11913959304690 * 2.0, 0.34975477607218 * 2.0,
     -0.12787874908050 * 2.0),
    (-1.33419498282114 * 3.0, 1.29752244631769 * 3.0,
     -3.05195205099107 * 3.0),
    (-5.25089420371162 * 4.0, -4.30386791194303 * 4.0,
     5.16051899359931 * 4.0),
    (5.37112827253230 * 5.0, 38.5344528930499 * 5.0,
     -7.76088601041257 * 5.0),
    (34.4252230677698 * 6.0, -26.9710769414608 * 6.0,
     15.6044623461691 * 6.0),
    (-50.8003365888685 * 7.0, -23.6010990650801 * 7.0,
     -4.23812936930675 * 7.0),
)

# Small second-order jets. N is at most four in the public interfaces.
# These differentiate the equations, not a discretization of the equations.
struct _Jet{N} <: Number
    v::Float64
    g::NTuple{N,Float64}
    h::NTuple{N,NTuple{N,Float64}}
end

function _Jet{N}(v::Real) where {N}
    z = ntuple(_ -> 0.0, N)
    return _Jet{N}(Float64(v), z, ntuple(_ -> z, N))
end

function _seed(v::Real, ::Val{N}, index::Int) where {N}
    g = ntuple(i -> i == index ? 1.0 : 0.0, N)
    z = ntuple(_ -> 0.0, N)
    return _Jet{N}(Float64(v), g, ntuple(_ -> z, N))
end

Base.zero(::Type{_Jet{N}}) where {N} = _Jet{N}(0.0)
Base.one(::Type{_Jet{N}}) where {N} = _Jet{N}(1.0)
Base.zero(a::_Jet{N}) where {N} = zero(_Jet{N})
Base.one(a::_Jet{N}) where {N} = one(_Jet{N})

function Base.:+(a::_Jet{N}, b::_Jet{N}) where {N}
    return _Jet{N}(
        a.v + b.v,
        ntuple(i -> a.g[i] + b.g[i], N),
        ntuple(i -> ntuple(j -> a.h[i][j] + b.h[i][j], N), N),
    )
end

function Base.:+(a::_Jet{N}, b::Real) where {N}
    return _Jet{N}(a.v + Float64(b), a.g, a.h)
end
Base.:+(a::Real, b::_Jet) = b + a

function Base.:-(a::_Jet{N}) where {N}
    return _Jet{N}(
        -a.v,
        ntuple(i -> -a.g[i], N),
        ntuple(i -> ntuple(j -> -a.h[i][j], N), N),
    )
end
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::_Jet) = a + (-b)

function Base.:*(a::_Jet{N}, b::_Jet{N}) where {N}
    return _Jet{N}(
        a.v * b.v,
        ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N),
        ntuple(i -> ntuple(j ->
            a.h[i][j] * b.v + a.g[i] * b.g[j] +
            a.g[j] * b.g[i] + a.v * b.h[i][j], N), N),
    )
end

function Base.:*(a::_Jet{N}, b::Real) where {N}
    c = Float64(b)
    return _Jet{N}(
        a.v * c,
        ntuple(i -> a.g[i] * c, N),
        ntuple(i -> ntuple(j -> a.h[i][j] * c, N), N),
    )
end
Base.:*(a::Real, b::_Jet) = b * a

function _unary(a::_Jet{N}, v::Float64, d::Float64, dd::Float64) where {N}
    return _Jet{N}(
        v,
        ntuple(i -> d * a.g[i], N),
        ntuple(i -> ntuple(j ->
            d * a.h[i][j] + dd * a.g[i] * a.g[j], N), N),
    )
end

function Base.inv(a::_Jet)
    v = inv(a.v)
    return _unary(a, v, -v^2, 2.0 * v^3)
end
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_Jet) = Float64(a) * inv(b)

function Base.:^(a::_Jet, n::Integer)
    n == 0 && return one(a)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    return _unary(
        a, a.v^n, Float64(n) * a.v^(n - 1),
        Float64(n * (n - 1)) * a.v^(n - 2),
    )
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    return _unary(a, v, v, v)
end

function Base.log(a::_Jet)
    d = inv(a.v)
    return _unary(a, log(a.v), d, -d^2)
end

function Base.log1p(a::_Jet)
    d = inv(1.0 + a.v)
    return _unary(a, log1p(a.v), d, -d^2)
end

_value(a::_Jet) = a.v
_value(a::Real) = Float64(a)

struct _Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name::String)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(a -> a isa Real, v) ||
        throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(v))
    all(isfinite, result) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _positive(v, name::String)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    a = Float64(v)
    isfinite(a) && a > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return a
end

function _model(m, sigma, epsilon, kij)
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("only one or two components are supported"))
    length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter lengths must agree"))
    all(a -> a > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(a -> a > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(a -> a >= 0.0, ee) ||
        throw(ArgumentError("energy parameters must be nonnegative"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must be an n by n matrix"))
    all(a -> a isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return _Model(mm, ss, ee, kk)
end

function _composition(x, n::Int)
    xx = _vector(x, "x")
    length(xx) == n ||
        throw(DimensionMismatch("composition and parameter lengths must agree"))
    all(a -> a >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    s = sum(xx)
    isfinite(s) && s > 0.0 && abs(s - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ s
end

function _masses(mass, n::Int)
    mm = _vector(mass, "molar_mass_g_mol")
    length(mm) == n ||
        throw(DimensionMismatch("molar mass and parameter lengths must agree"))
    all(a -> a > 0.0, mm) ||
        throw(ArgumentError("molar masses must be positive"))
    return mm
end

# Density-independent preparation. This is also evaluated with jets for
# temperature and independent, unconstrained composition derivatives.
function _prepare(T, x, model::_Model)
    n = length(model.m)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]
    q = ntuple(k -> begin
        power = k - 1
        s = zero(x[1] * d[1]^power)
        for i in 1:n
            s += x[i] * model.m[i] * d[i]^power
        end
        (PI / 6.0) * s
    end, 4)
    mbar = q[1] / (PI / 6.0)
    c = 1.0 - 1.0 / mbar
    e = 1.0 - 2.0 / mbar
    apar = [AP[k][1] + c * AP[k][2] + c * e * AP[k][3] for k in 1:7]
    bpar = [BP[k][1] + c * BP[k][2] + c * e * BP[k][3] for k in 1:7]
    s1 = zero(T + x[1])
    s2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sigmaij = 0.5 * model.sigma[i] + 0.5 * model.sigma[j]
        epsilonij = (1.0 - model.kij[i, j]) *
                    sqrt(model.epsilon[i]) * sqrt(model.epsilon[j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sigmaij^3
        u = epsilonij / T
        s1 += weight * u
        s2 += weight * u^2
    end
    return (
        d=d, q=q, mbar=mbar, apar=apar, bpar=bpar,
        s1=s1, s2=s2, x=x, m=model.m,
    )
end

function _polynomial(c, eta)
    v = c[7]
    for k in 6:-1:1
        v = v * eta + c[k]
    end
    return v
end

# rho is molecular number density in angstrom^-3.
# Factoring density out of the moments removes all divisions by rho,
# so this expression and its derivatives have regular rho=0 limits.
function _reduced(rho, prep)
    q0, q1, q2, q3 = prep.q
    eta = rho * q3
    w = 1.0 - eta
    ahs = 3.0 * rho * q1 * q2 / (q0 * w) +
          rho * q2^3 / (q0 * q3 * w^2) +
          (q2^3 / (q0 * q3^2) - 1.0) * log1p(-eta)

    chain = zero(ahs)
    for i in eachindex(prep.m)
        h = 0.5 * prep.d[i] * rho * q2
        # g_ii - 1, evaluated without subtracting two nearly equal numbers.
        gm1 = eta / w + 3.0 * h / w^2 + 2.0 * h^2 / w^3
        chain += prep.x[i] * (1.0 - prep.m[i]) * log1p(gm1)
    end
    ahc = prep.mbar * ahs + chain

    f1 = (8.0 * eta - 2.0 * eta^2) / w^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
         (w * (2.0 - eta))^2
    # Corrected equation A.11: the complete expression is inverted.
    c1 = 1.0 / (1.0 + prep.mbar * f1 + (1.0 - prep.mbar) * f2)
    i1 = _polynomial(prep.apar, eta)
    i2 = _polynomial(prep.bpar, eta)
    adisp = -2.0 * PI * rho * i1 * prep.s1 -
             PI * rho * prep.mbar * c1 * i2 * prep.s2
    return ahc + adisp
end

function _peta(eta::Float64, prep, T::Float64)
    e = _seed(eta, Val(1), 1)
    a = _reduced(e / prep.q[4], prep)
    Z = 1.0 + eta * a.g[1]
    factor = K_B * T * 1.0e30 / prep.q[4]
    dz = a.g[1] + eta * a.h[1][1]
    return (
        eta=eta, P=factor * eta * Z, Z=Z, a=a.v,
        slope=factor * (Z + eta * dz),
    )
end

function _slope_zero(lo::Float64, hi::Float64, prep, T::Float64)
    sl = _peta(lo, prep, T).slope
    for _ in 1:90
        mid = lo + 0.5 * (hi - lo)
        sm = _peta(mid, prep, T).slope
        !isfinite(sm) && return mid
        sm == 0.0 && return mid
        if signbit(sm) == signbit(sl)
            lo = mid
            sl = sm
        else
            hi = mid
        end
        hi - lo <= 2.0e-13 * max(0.01, abs(mid)) && break
    end
    return lo + 0.5 * (hi - lo)
end

function _minimum_slope(lo::Float64, hi::Float64, prep, T::Float64)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    c = hi - ratio * (hi - lo)
    d = lo + ratio * (hi - lo)
    fc = _peta(c, prep, T).slope
    fd = _peta(d, prep, T).slope
    for _ in 1:65
        if fc < fd
            hi = d
            d = c
            fd = fc
            c = hi - ratio * (hi - lo)
            fc = _peta(c, prep, T).slope
        else
            lo = c
            c = d
            fc = fd
            d = lo + ratio * (hi - lo)
            fd = _peta(d, prep, T).slope
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

function _unique_eta(values::Vector{Float64})
    sort!(values)
    result = Float64[]
    for v in values
        if isempty(result) ||
           abs(v - result[end]) > 1.0e-12 * max(0.01, abs(v))
            push!(result, v)
        end
    end
    return result
end

# Locate pressure extrema once for each fixed temperature/composition.
# Near a shallow minimum, refinement can reveal a negative-slope window
# narrower than the initial grid spacing.
function _topology(T::Float64, x::Vector{Float64}, model::_Model)
    prep = _prepare(T, x, model)
    factor = K_B * T * 1.0e30 / prep.q[4]
    grid = [0.0]
    append!(grid, exp.(range(log(1.0e-14), log(0.05); length=160)))
    append!(grid, collect(range(0.05, ETA_CAP; length=640)))
    sort!(grid)
    unique!(grid)
    points = [_peta(e, prep, T) for e in grid]
    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        s0 = points[i].slope
        s1 = points[i + 1].slope
        if isfinite(s0) && isfinite(s1)
            s0 == 0.0 && grid[i] > 0.0 && push!(extrema, grid[i])
            if signbit(s0) != signbit(s1)
                push!(extrema, _slope_zero(grid[i], grid[i + 1], prep, T))
            end
        end
    end
    for i in 2:(length(grid) - 1)
        sl = points[i - 1].slope
        sm = points[i].slope
        sr = points[i + 1].slope
        if all(isfinite, (sl, sm, sr)) && sm >= 0.0 &&
           sm < 0.05 * factor && sm < sl && sm < sr
            e, se = _minimum_slope(grid[i - 1], grid[i + 1], prep, T)
            if isfinite(se) && se < 0.0
                sl > 0.0 &&
                    push!(extrema, _slope_zero(grid[i - 1], e, prep, T))
                sr > 0.0 &&
                    push!(extrema, _slope_zero(e, grid[i + 1], prep, T))
            end
        end
    end
    extrema = _unique_eta(extrema)
    breaks = vcat(0.0, extrema, ETA_CAP)
    return (
        T=T, prep=prep, factor=factor, grid=grid,
        points=points, breaks=breaks,
    )
end

_pressure_tolerance(P::Float64) = max(2.0e-10 * P, 32.0 * eps(P))

function _pressure_zero(lo::Float64, hi::Float64, P::Float64, topo)
    prep, T = topo.prep, topo.T
    pl = _peta(lo, prep, T)
    ph = _peta(hi, prep, T)
    fl, fh = pl.P - P, ph.P - P
    tol = _pressure_tolerance(P)
    abs(fl) <= tol && return pl
    abs(fh) <= tol && return ph
    all(isfinite, (fl, fh)) || return nothing
    signbit(fl) == signbit(fh) && return nothing
    ideal = P / topo.factor
    eta = lo < ideal < hi ? ideal : lo + 0.5 * (hi - lo)
    best = abs(fl) < abs(fh) ? pl : ph
    for _ in 1:140
        point = _peta(eta, prep, T)
        isfinite(point.P) || return nothing
        f = point.P - P
        abs(f) < abs(best.P - P) && (best = point)
        abs(f) <= tol && return point
        if signbit(f) == signbit(fl)
            lo = eta
            fl = f
        else
            hi = eta
            fh = f
        end
        trial = isfinite(point.slope) && point.slope != 0.0 ?
                eta - f / point.slope : NaN
        eta_new = isfinite(trial) && lo < trial < hi ?
                  trial : lo + 0.5 * (hi - lo)
        eta_new == eta && break
        eta = eta_new
    end
    return abs(best.P - P) <= tol ? best : nothing
end

function _add_root!(roots, point, P::Float64)
    point === nothing && return
    if !(point.eta > 0.0 && point.eta < ETA_MAX &&
         isfinite(point.Z) && point.Z > 0.0 &&
         isfinite(point.slope) && point.slope > 0.0 &&
         abs(point.P - P) <= _pressure_tolerance(P))
        return
    end
    for old in roots
        if abs(old.eta - point.eta) <=
           max(2.0e-14, 1.0e-9 * max(old.eta, point.eta))
            return
        end
    end
    push!(roots, point)
end

function _roots(P::Float64, topo)
    roots = NamedTuple[]
    for i in 1:(length(topo.breaks) - 1)
        root = _pressure_zero(topo.breaks[i], topo.breaks[i + 1], P, topo)
        _add_root!(roots, root, P)
    end
    # Also inspect pressure sign changes directly. This provides an
    # independent fallback if an extremely narrow extremum was missed.
    for i in 1:(length(topo.grid) - 1)
        fl = topo.points[i].P - P
        fh = topo.points[i + 1].P - P
        if isfinite(fl) && isfinite(fh) &&
           (signbit(fl) != signbit(fh) || fl == 0.0 || fh == 0.0)
            root = _pressure_zero(topo.grid[i], topo.grid[i + 1], P, topo)
            _add_root!(roots, root, P)
        end
    end
    sort!(roots; by=p -> p.eta)
    return roots
end

_gscore(root) = root.a + root.Z - 1.0 - log(root.Z)

function _choose(roots, phase::String)
    isempty(roots) && return nothing
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    score = _gscore(best)
    for root in roots
        s = _gscore(root)
        if s < score
            best, score = root, s
        end
    end
    return isfinite(score) ? best : nothing
end

# Full derivatives at fixed molecular density. Mole fractions are seeded
# independently; no normalization is imposed inside the differentiated core.
function _point(T::Float64, rho::Float64, x::Vector{Float64}, model::_Model)
    n = length(x)
    isfinite(rho) && rho > 0.0 || return nothing
    dim = Val(n + 2)
    tj = _seed(T, dim, 1)
    rj = _seed(rho, dim, 2)
    xj = [_seed(x[i], dim, i + 2) for i in 1:n]
    prep = _prepare(tj, xj, model)
    eta = rho * _value(prep.q[4])
    isfinite(eta) && 0.0 < eta < ETA_MAX || return nothing
    a = _reduced(rj, prep)
    if !(isfinite(a.v) && all(isfinite, a.g) &&
         all(row -> all(isfinite, row), a.h))
        return nothing
    end
    Z = 1.0 + rho * a.g[2]
    isfinite(Z) && Z > 0.0 || return nothing
    rho_mol = rho * (1.0e30 / N_A)
    P = R * T * rho_mol * Z
    zr = a.g[2] + rho * a.h[2][2]
    dp = K_B * T * 1.0e30 * (Z + rho * zr)
    logz = log(Z)
    gxbar = 0.0
    grxbar = 0.0
    for i in 1:n
        gxbar += x[i] * a.g[i + 2]
        grxbar += x[i] * a.h[i + 2][2]
    end
    lnphi = [
        a.v + Z - 1.0 + a.g[k + 2] - gxbar - logz
        for k in 1:n
    ]
    lp_r = 1.0 + rho * zr / Z
    lp_x = [rho * a.h[2][j + 2] / Z for j in 1:n]
    lphi_r = [
        rho * (a.g[2] + (1.0 - 1.0 / Z) * zr +
               a.h[k + 2][2] - grxbar)
        for k in 1:n
    ]
    lphi_x = Matrix{Float64}(undef, n, n)
    for j in 1:n
        hxbar = 0.0
        for i in 1:n
            hxbar += x[i] * a.h[i + 2][j + 2]
        end
        for k in 1:n
            lphi_x[k, j] =
                (1.0 - 1.0 / Z) * rho * a.h[2][j + 2] +
                a.h[k + 2][j + 2] - hxbar
        end
    end
    A = R * T * a.v
    H = R * T * (-T * a.g[1] + Z - 1.0)
    # Public entropy uses the ideal-gas reference at the same T and density:
    # Sres(T,v) = -d(Ares)/dT at fixed density and composition.
    # Equation A.47 converts this to the same-T,P reference.
    S = R * (-T * a.g[1] - a.v)
    S_TP = S + R * logz
    G = R * T * (a.v + Z - 1.0 - logz)
    if !(all(isfinite, (P, dp, A, H, S, S_TP, G, lp_r)) &&
         all(isfinite, lnphi) && all(isfinite, lp_x) &&
         all(isfinite, lphi_r) && all(isfinite, lphi_x))
        return nothing
    end
    return (
        P=P, Z=Z, A=A, H=H, S=S, S_TP=S_TP, G=G, eta=eta,
        rho=rho, rho_mol=rho_mol, dp=dp, lnphi=lnphi,
        lp_r=lp_r, lp_x=lp_x, lphi_r=lphi_r, lphi_x=lphi_x,
    )
end

function _state_failure(n::Int, reason::String)
    return (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, P_Pa=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        Gres_J_mol=NaN, lnphi=fill(NaN, n),
        converged=false, message=reason,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is
"stable", "vapor", or "liquid". Densities are in mol/m^3 and energies
in J/mol. `Sres_J_mol_K` uses the ideal-gas reference at the same
temperature and density, matching the supplied public entropy convention.
`Sres_TP_J_mol_K` uses the same temperature and pressure reference.
Fugacity coefficients are returned as natural logarithms.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    masses = _masses(molar_mass_g_mol, length(model.m))
    ph = lowercase(string(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    topo = _topology(T, xx, model)
    root = _choose(_roots(P, topo), ph)
    root === nothing &&
        return _state_failure(length(xx), "no converged mechanically stable density root")
    rho = root.eta / topo.prep.q[4]
    point = _point(T, rho, xx, model)
    point === nothing &&
        return _state_failure(length(xx), "state derivatives are not finite")
    if !(point.dp > 0.0 && abs(point.P / P - 1.0) <= 1.0e-8)
        return _state_failure(length(xx), "density root failed final pressure or stability check")
    end
    mass = sum(xx[i] * masses[i] for i in eachindex(xx)) * 1.0e-3
    return (
        rho_mol_m3=point.rho_mol,
        rho_mass_kg_m3=point.rho_mol * mass,
        P_Pa=point.P, Z=point.Z, Ares_J_mol=point.A,
        Hres_J_mol=point.H, Sres_J_mol_K=point.S,
        Sres_TP_J_mol_K=point.S_TP,
        Gres_J_mol=point.G, lnphi=point.lnphi,
        packing_fraction=point.eta, phase=ph, converged=true,
        message="converged homogeneous state",
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the EOS at prescribed molar density. Zero density is accepted
as the ideal-gas limit. The function does not select or equilibrate phases.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    density = Float64(rho_mol_m3)
    isfinite(density) && density >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    model = _model(m, sigma_A, epsilon_K, kij)
    xx = _composition(x, length(model.m))
    prep = _prepare(T, xx, model)
    rho = density * (N_A / 1.0e30)
    eta = rho * prep.q[4]
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(density, "density must be below the segment close-packing limit"))
    p = _peta(eta, prep, T)
    good = all(isfinite, (p.P, p.Z, p.a))
    return (
        P_Pa=p.P, Z=p.Z, Ares_J_mol=R * T * p.a,
        packing_fraction=eta, converged=good,
        message=good ? "evaluated fixed-density EOS" : "nonfinite EOS result",
    )
end

function _single_model(model::_Model, i::Int)
    return _Model(
        [model.m[i]], [model.sigma[i]], [model.epsilon[i]],
        zeros(Float64, 1, 1),
    )
end

function _sat_difference(P::Float64, topo)
    roots = _roots(P, topo)
    length(roots) >= 2 || return nothing
    v, l = first(roots), last(roots)
    l.eta > v.eta * (1.0 + 1.0e-7) || return nothing
    return (difference=_gscore(l) - _gscore(v), liquid=l, vapor=v)
end

function _sat_result(P::Float64, diff, topo)
    return (
        P=P,
        rho_liquid=diff.liquid.eta / topo.prep.q[4],
        rho_vapor=diff.vapor.eta / topo.prep.q[4],
        eta_liquid=diff.liquid.eta,
        eta_vapor=diff.vapor.eta,
    )
end

# Pure saturation is obtained from equal residual molar Gibbs energies.
# It is used for binary initialization and for pure-composition endpoints.
function _pure_saturation(T::Float64, model::_Model, i::Int)
    pure = _single_model(model, i)
    topo = _topology(T, [1.0], pure)
    length(topo.breaks) >= 4 || return nothing
    pe = [_peta(e, topo.prep, T).P for e in topo.breaks[2:end-1]]
    all(isfinite, pe) || return nothing
    pmax = maximum(pe)
    pmin = minimum(pe)
    pmax > 0.0 || return nothing
    lo = pmin > 0.0 ? pmin * (1.0 + 1.0e-7) : pmax * 1.0e-18
    hi = pmax * (1.0 - 1.0e-7)
    0.0 < lo < hi || return nothing
    last_logp = NaN
    last_diff = nothing
    for logp in range(log(lo), log(hi); length=130)
        P = exp(logp)
        diff = _sat_difference(P, topo)
        if diff === nothing
            last_diff = nothing
            continue
        end
        if abs(diff.difference) < 1.0e-10
            return _sat_result(P, diff, topo)
        end
        if last_diff !== nothing &&
           signbit(last_diff.difference) != signbit(diff.difference)
            a, b = last_logp, Float64(logp)
            da = last_diff.difference
            for _ in 1:100
                mid = a + 0.5 * (b - a)
                pm = exp(mid)
                dm = _sat_difference(pm, topo)
                dm === nothing && return nothing
                if abs(dm.difference) < 1.0e-10
                    return _sat_result(pm, dm, topo)
                end
                if signbit(dm.difference) == signbit(da)
                    a = mid
                    da = dm.difference
                else
                    b = mid
                end
            end
            return nothing
        end
        last_logp = Float64(logp)
        last_diff = diff
    end
    return nothing
end

# This form retains a positive trace fraction even when 1-y rounds to one.
function _binary_composition(q::Float64)
    if q >= 0.0
        e = exp(-q)
        return [1.0 / (1.0 + e), e / (1.0 + e)]
    else
        e = exp(q)
        return [e / (1.0 + e), 1.0 / (1.0 + e)]
    end
end

function _bubble_failure(n::Int, reason::String)
    return (
        P_Pa=NaN, y_vapor=fill(NaN, n),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=reason,
    )
end

# Unknowns are log(rho_L), log(rho_V), and log(y_1/y_2).
# rho is in angstrom^-3. The first equation is pressure equality;
# the remaining equations are equality of x_i*phi_i at the shared pressure.
function _bubble_data(u::Vector{Float64}, T::Float64,
                      x::Vector{Float64}, model::_Model)
    all(isfinite, u) || return nothing
    y = _binary_composition(u[3])
    all(a -> isfinite(a) && a > 0.0, y) || return nothing
    rl, rv = exp(u[1]), exp(u[2])
    all(a -> isfinite(a) && a > 0.0, (rl, rv)) || return nothing
    l = _point(T, rl, x, model)
    v = _point(T, rv, y, model)
    (l === nothing || v === nothing) && return nothing
    l.P > 0.0 && v.P > 0.0 && l.dp > 0.0 && v.dp > 0.0 ||
        return nothing
    l.eta > v.eta * (1.0 + 1.0e-8) || return nothing
    residual = [
        log(l.P) - log(v.P),
        log(x[1]) + l.lnphi[1] - log(y[1]) - v.lnphi[1],
        log(x[2]) + l.lnphi[2] - log(y[2]) - v.lnphi[2],
    ]
    dy = y[1] * y[2]
    py = dy * (v.lp_x[1] - v.lp_x[2])
    f1y = y[2] + dy * (v.lphi_x[1, 1] - v.lphi_x[1, 2])
    f2y = -y[1] + dy * (v.lphi_x[2, 1] - v.lphi_x[2, 2])
    jacobian = [
        l.lp_r       -v.lp_r        -py;
        l.lphi_r[1]  -v.lphi_r[1]   -f1y;
        l.lphi_r[2]  -v.lphi_r[2]   -f2y
    ]
    all(isfinite, residual) && all(isfinite, jacobian) || return nothing
    return (liquid=l, vapor=v, y=y, r=residual, J=jacobian)
end

function _newton_bubble(u0::Vector{Float64}, T::Float64,
                        x::Vector{Float64}, model::_Model)
    u = copy(u0)
    for _ in 1:100
        data = _bubble_data(u, T, x, model)
        data === nothing && return nothing
        error = maximum(abs.(data.r))
        if error < 1.0e-9
            separation = abs(log(data.liquid.rho / data.vapor.rho))
            composition_separation = maximum(abs.(x .- data.y))
            if separation > 1.0e-5 || composition_separation > 1.0e-5
                return data
            end
            return nothing
        end
        step = try
            data.J \ data.r
        catch err
            if err isa SingularException
                (transpose(data.J) * data.J + 1.0e-8 * I) \
                    (transpose(data.J) * data.r)
            else
                rethrow()
            end
        end
        all(isfinite, step) || return nothing
        scale = max(1.0, abs(step[1]), abs(step[2]), abs(step[3]) / 2.0)
        step ./= scale
        alpha = 1.0
        accepted = false
        for _ in 1:24
            trial = u .- alpha .* step
            next = _bubble_data(trial, T, x, model)
            if next !== nothing &&
               maximum(abs.(next.r)) < error * (1.0 - 1.0e-4 * alpha)
                u = trial
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _add_pressure!(values::Vector{Float64}, P::Float64)
    isfinite(P) && P > 0.0 || return
    for old in values
        abs(log(P) - log(old)) < 0.025 && return
    end
    push!(values, P)
end

function _verify_bubble(data, T::Float64, x::Vector{Float64},
                        model::_Model, liquid_topo)
    P = 0.5 * data.liquid.P + 0.5 * data.vapor.P
    roots_l = _roots(P, liquid_topo)
    vapor_topo = _topology(T, data.y, model)
    roots_v = _roots(P, vapor_topo)
    (isempty(roots_l) || isempty(roots_v)) && return nothing
    rl = last(roots_l).eta / liquid_topo.prep.q[4]
    rv = first(roots_v).eta / vapor_topo.prep.q[4]
    abs(rl / data.liquid.rho - 1.0) <= 2.0e-6 &&
        abs(rv / data.vapor.rho - 1.0) <= 2.0e-6 || return nothing
    l = _point(T, rl, x, model)
    v = _point(T, rv, data.y, model)
    (l === nothing || v === nothing) && return nothing
    l.eta > v.eta * (1.0 + 1.0e-8) || return nothing
    residual = max(
        abs(log(l.P / v.P)),
        maximum(abs.([
            log(x[i]) + l.lnphi[i] - log(data.y[i]) - v.lnphi[i]
            for i in 1:2
        ])),
    )
    isfinite(residual) && residual < 5.0e-8 || return nothing
    return (
        P_Pa=P, y_vapor=copy(data.y),
        rho_liquid_mol_m3=l.rho_mol,
        rho_vapor_mol_m3=v.rho_mol,
        packing_fraction_liquid=l.eta,
        packing_fraction_vapor=v.eta,
        fugacity_residual=residual, converged=true,
        message="converged distinct liquid and vapor phases",
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find an isothermal binary bubble point from explicit component parameters.
Pure endpoints, and one-component input, use a pure saturation calculation.
No distinct coexistence solution is reported as an unsuccessful calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    model = _model(m, sigma_A, epsilon_K, kij)
    n = length(model.m)
    x = _composition(x_liquid, n)
    _masses(molar_mass_g_mol, n)
    present = findall(a -> a > 0.0, x)
    if length(present) == 1
        sat = _pure_saturation(T, model, only(present))
        sat === nothing &&
            return _bubble_failure(n, "no converged pure-fluid saturation solution")
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.rho_liquid * (1.0e30 / N_A),
            rho_vapor_mol_m3=sat.rho_vapor * (1.0e30 / N_A),
            packing_fraction_liquid=sat.eta_liquid,
            packing_fraction_vapor=sat.eta_vapor,
            converged=true, message="converged pure-fluid saturation",
        )
    end

    liquid_topo = _topology(T, x, model)
    sats = [_pure_saturation(T, model, i) for i in 1:2]
    initial_p = Float64[]
    for i in 1:2
        if sats[i] !== nothing
            push!(initial_p, sats[i].P)
        else
            d = model.sigma[i] *
                (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
            fac = K_B * T * 1.0e30 / ((PI / 6.0) * model.m[i] * d^3)
            guess_logp = log(0.1 * fac) -
                         2.0 * model.m[i] * model.epsilon[i] / T
            push!(initial_p, exp(clamp(guess_logp,
                                      log(fac) - 27.0, log(fac))))
        end
    end
    all(a -> isfinite(a) && a > 0.0, initial_p) ||
        return _bubble_failure(n, "initialization produced nonfinite pressure scales")
    guess = x[1] * initial_p[1] + x[2] * initial_p[2]
    pressures = Float64[]
    for scale in (1.0, 0.3, 3.0, 0.1, 10.0)
        _add_pressure!(pressures, guess * scale)
    end
    for e in (0.08, 0.16, 0.28, 0.40, 0.55, 0.65)
        point = _peta(e, liquid_topo.prep, T)
        point.slope > 0.0 && _add_pressure!(pressures, point.P)
    end
    for e in liquid_topo.breaks[2:end-1]
        P = _peta(e, liquid_topo.prep, T).P
        for scale in (0.3, 0.7, 0.95)
            _add_pressure!(pressures, P * scale)
        end
    end
    for exponent in -7:0
        _add_pressure!(pressures, liquid_topo.factor * 10.0^exponent)
    end

    qx = log(x[1]) - log(x[2])
    q0 = qx + log(initial_p[1]) - log(initial_p[2])
    qs = unique([q0, qx, 0.0, q0 - 2.0, q0 + 2.0, qx - 4.0, qx + 4.0])
    vapor_topologies = Any[]
    kept_qs = Float64[]
    for q in qs
        y = _binary_composition(q)
        if all(a -> isfinite(a) && a > 0.0, y)
            push!(kept_qs, q)
            push!(vapor_topologies, _topology(T, y, model))
        end
    end

    for P in pressures
        lr = _choose(_roots(P, liquid_topo), "liquid")
        lr === nothing && continue
        rl = lr.eta / liquid_topo.prep.q[4]
        for k in eachindex(kept_qs)
            topo_v = vapor_topologies[k]
            vr = _choose(_roots(P, topo_v), "vapor")
            vr === nothing && continue
            lr.eta > vr.eta * (1.0 + 1.0e-8) || continue
            rv = vr.eta / topo_v.prep.q[4]
            data = _newton_bubble(
                [log(rl), log(rv), kept_qs[k]], T, x, model,
            )
            data === nothing && continue
            result = _verify_bubble(data, T, x, model, liquid_topo)
            result !== nothing && return result
        end
    end
    return _bubble_failure(n, "no distinct bubble-point solution passed the final checks")
end

end