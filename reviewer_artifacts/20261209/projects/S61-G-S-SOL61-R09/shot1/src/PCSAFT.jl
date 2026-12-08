module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
const NUMBER_CONVERSION = NA * 1e-30
const PACKING_LIMIT = pi / (3 * sqrt(2.0))
const ETA_MAX = prevfloat(PACKING_LIMIT)

# Full-precision constants from PERTPAR. The b coefficients already include
# the row multipliers appearing in the original Fortran implementation.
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
    0.72409469413165, 2 * 1.11913959304690, 3 * -1.33419498282114,
    4 * -5.25089420371162, 5 * 5.37112827253230,
    6 * 34.4252230677698, 7 * -50.8003365888685,
)
const B1 = (
    -0.57554980753450, 2 * 0.34975477607218, 3 * 1.29752244631769,
    4 * -4.30386791194303, 5 * 38.5344528930499,
    6 * -26.9710769414608, 7 * -23.6010990650801,
)
const B2 = (
    0.09768831158356, 2 * -0.12787874908050, 3 * -3.05195205099107,
    4 * 5.16051899359931, 5 * -7.76088601041257,
    6 * 15.6044623461691, 7 * -4.23812936930675,
)

# Internal automatic differentiation:
# g holds first derivatives of all independent variables; h holds the
# second derivative with respect to the first independent variable.
# No external AD package or numerical differentiation is used for properties.
struct _Jet{N}
    v::Float64
    g::NTuple{N,Float64}
    h::Float64
end

function _seed(v::Float64, ::Val{N}, index::Int) where {N}
    _Jet{N}(v, ntuple(j -> j == index ? 1.0 : 0.0, N), 0.0)
end

function _unary(a::_Jet{N}, v, d1, d2) where {N}
    _Jet{N}(
        Float64(v),
        ntuple(i -> d1 * a.g[i], N),
        d1 * a.h + d2 * a.g[1]^2,
    )
end

Base.:+(a::_Jet{N}, b::_Jet{N}) where {N} =
    _Jet{N}(a.v + b.v, ntuple(i -> a.g[i] + b.g[i], N), a.h + b.h)
Base.:+(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v + b, a.g, a.h)
Base.:+(a::Real, b::_Jet) = b + a

Base.:-(a::_Jet{N}) where {N} =
    _Jet{N}(-a.v, ntuple(i -> -a.g[i], N), -a.h)
Base.:-(a::_Jet, b::_Jet) = a + (-b)
Base.:-(a::_Jet, b::Real) = a + (-b)
Base.:-(a::Real, b::_Jet) = a + (-b)

function Base.:*(a::_Jet{N}, b::_Jet{N}) where {N}
    _Jet{N}(
        a.v * b.v,
        ntuple(i -> a.g[i] * b.v + a.v * b.g[i], N),
        a.h * b.v + 2 * a.g[1] * b.g[1] + a.v * b.h,
    )
end
Base.:*(a::_Jet{N}, b::Real) where {N} =
    _Jet{N}(a.v * b, ntuple(i -> a.g[i] * b, N), a.h * b)
Base.:*(a::Real, b::_Jet) = b * a

Base.inv(a::_Jet) = _unary(a, inv(a.v), -inv(a.v)^2, 2 * inv(a.v)^3)
Base.:/(a::_Jet, b::_Jet) = a * inv(b)
Base.:/(a::_Jet, b::Real) = a * inv(b)
Base.:/(a::Real, b::_Jet) = a * inv(b)

function Base.:^(a::_Jet{N}, n::Integer) where {N}
    n == 0 && return _Jet{N}(1.0, ntuple(_ -> 0.0, N), 0.0)
    n == 1 && return a
    _unary(a, a.v^n, n * a.v^(n - 1), n * (n - 1) * a.v^(n - 2))
end

function Base.exp(a::_Jet)
    v = exp(a.v)
    _unary(a, v, v, v)
end
Base.log(a::_Jet) = _unary(a, log(a.v), inv(a.v), -inv(a.v)^2)
Base.log1p(a::_Jet) =
    _unary(a, log1p(a.v), inv(1 + a.v), -inv(1 + a.v)^2)

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    v
end

function _nonnegative(value, label)
    value isa Real || throw(ArgumentError("$label must be a real number"))
    v = Float64(value)
    isfinite(v) && v >= 0 ||
        throw(ArgumentError("$label must be finite and nonnegative"))
    v
end

function _vector(value, label)
    value isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    v = Float64.(collect(value))
    all(isfinite, v) ||
        throw(ArgumentError("$label must contain finite real values"))
    v
end

function _parameters(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(z -> z > 0, mm) || throw(ArgumentError("m must be positive"))
    all(z -> z > 0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(z -> z > 0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(z -> z >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            value = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = value
            kk[j, i] = value
        end
    end
    xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(mass, n)
    mw = _vector(mass, "molar_mass_g_mol")
    length(mw) == n ||
        throw(ArgumentError("molar masses must follow the component order"))
    all(z -> z > 0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    mw
end

# T and x may be either Float64 or internal differentiation variables.
# Composition derivatives are deliberately unconstrained here, as in A.33.
function _prepare(T, x, par)
    n = length(x)
    d = [
        par.sigma[i] * (1 - 0.12 * exp(-3 * par.epsilon[i] / T))
        for i in 1:n
    ]
    c = ntuple(
        k -> (pi / 6) * sum(x[i] * par.m[i] * d[i]^(k - 1) for i in 1:n),
        4,
    )
    mean = sum(x[i] * par.m[i] for i in 1:n)
    invmean = inv(mean)
    f1 = 1 - invmean
    f2 = f1 * (1 - 2 * invmean)
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sigmaij = (par.sigma[i] + par.sigma[j]) / 2
        eij = sqrt(par.epsilon[i] * par.epsilon[j]) * (1 - par.kij[i, j])
        strength = eij / T
        weight = x[i] * x[j] * par.m[i] * par.m[j] * sigmaij^3
        order1 += weight * strength
        order2 += weight * strength^2
    end
    (
        d=d, c=c, mean=mean, a=a, b=b,
        order1=order1, order2=order2,
    )
end

function _poly(coeff, eta)
    result = coeff[7]
    for i in 6:-1:1
        result = result * eta + coeff[i]
    end
    result
end

# Reduced residual Helmholtz energy Ares/(N k T).
# Rewriting A.6 in moment ratios removes all divisions by density.
# Consequently the zero-density limit and its derivatives are defined.
function _a_eta(eta, q, pre, x, m)
    c0, c1, c2, c3 = pre.c
    u = 1 - eta
    ratio1 = 3 * c1 * c2 / (c0 * c3)
    ratio2 = c2^3 / (c0 * c3^2)
    ahs = ratio1 * eta / u + ratio2 * eta / u^2 +
          (ratio2 - 1) * log1p(-eta)

    chain = 0.0
    for i in eachindex(x)
        contact = pre.d[i] * c2 / (2 * c3)
        # g_ii - 1, avoiding cancellation when eta is very small.
        gm1 = eta / u + 3 * contact * eta / u^2 +
              2 * contact^2 * eta^2 / u^3
        chain -= x[i] * (m[i] - 1) * log1p(gm1)
    end

    I1 = _poly(pre.a, eta)
    I2 = _poly(pre.b, eta)
    # The reciprocal is essential: the expanded A.11 has a printed
    # missing exponent -1, explicitly corrected in the supplied source.
    C1 = inv(
        1 + pre.mean * (8 * eta - 2 * eta^2) / u^4 +
        (1 - pre.mean) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (u * (2 - eta))^2,
    )
    pre.mean * ahs + chain -
        2 * pi * q * I1 * pre.order1 -
        pi * q * pre.mean * C1 * I2 * pre.order2
end

# Evaluate pressure and its exact derivative with respect to eta.
function _pressure_eta(eta::Float64, pre, x, m, scale::Float64)
    e = _seed(eta, Val(1), 1)
    aa = _a_eta(e, e / pre.c[4], pre, x, m)
    Z = 1 + eta * aa.g[1]
    P = scale * eta * Z
    derivative = scale * (1 + 2 * eta * aa.g[1] + eta^2 * aa.h)
    (P=P, Z=Z, derivative=derivative, a=aa.v)
end

function _turning_point(a, b, da, pre, x, m, scale)
    for _ in 1:75
        mid = (a + b) / 2
        dm = _pressure_eta(mid, pre, x, m, scale).derivative
        isfinite(dm) || return nothing
        if dm == 0 || b - a <= 2e-14
            return mid
        end
        if signbit(dm) == signbit(da)
            a = mid
            da = dm
        else
            b = mid
        end
    end
    (a + b) / 2
end

# Isolate pressure extrema first, then solve separately on each monotone
# density interval. This avoids jumping across unstable roots.
function _isotherm(T, x, par)
    pre = _prepare(T, x, par)
    scale = R * T / (NUMBER_CONVERSION * pre.c[4])
    grid = collect(range(0.0, ETA_MAX; length=641))
    append!(grid, (10.0^v for v in range(-14.0, -2.0; length=49)))
    sort!(unique!(grid))
    derivatives = [
        _pressure_eta(e, pre, x, par.m, scale).derivative for e in grid
    ]
    good = isfinite(scale) && scale > 0 && all(isfinite, derivatives)
    turns = Float64[]
    if good
        for j in 2:length(grid)
            a, b = grid[j - 1], grid[j]
            da, db = derivatives[j - 1], derivatives[j]
            da == 0 && a > 0 && push!(turns, a)
            if signbit(da) != signbit(db)
                root = _turning_point(a, b, da, pre, x, par.m, scale)
                if root === nothing
                    good = false
                else
                    push!(turns, root)
                end
            end
        end
        # Refine sampled local minima of dP/deta. This resolves narrow
        # subcritical loops that can lie between uniform grid points.
        for j in 2:(length(grid) - 1)
            dl, dc, dr = derivatives[j - 1], derivatives[j], derivatives[j + 1]
            if dc > 0 && dc <= dl && dc <= dr
                hl = grid[j] - grid[j - 1]
                hr = grid[j + 1] - grid[j]
                sl = (dc - dl) / hl
                sr = (dr - dc) / hr
                curvature = (sr - sl) / (hl + hr)
                if curvature > 0
                    linear = sl + curvature * hl
                    vertex = grid[j] - linear / (2 * curvature)
                    if grid[j - 1] < vertex < grid[j + 1]
                        dv = _pressure_eta(vertex, pre, x, par.m, scale).derivative
                        if isfinite(dv) && dv < 0
                            r1 = _turning_point(
                                grid[j - 1], vertex, dl, pre, x, par.m, scale,
                            )
                            r2 = _turning_point(
                                vertex, grid[j + 1], dv, pre, x, par.m, scale,
                            )
                            r1 !== nothing && push!(turns, r1)
                            r2 !== nothing && push!(turns, r2)
                        end
                    end
                end
            end
        end
    end
    sort!(turns)
    distinct = Float64[]
    for e in turns
        if 0 < e < ETA_MAX &&
           (isempty(distinct) || abs(e - distinct[end]) > 1e-11)
            push!(distinct, e)
        end
    end
    (
        pre=pre, x=x, m=par.m, scale=scale,
        boundaries=[0.0; distinct; ETA_MAX], valid=good,
    )
end

function _pressure_root(P, a, b, fa, fb, iso)
    guess = P / iso.scale
    e = a < guess < b ? guess : (a + b) / 2
    tolerance = max(1e-8, 2e-11 * P)
    best = e
    besterror = Inf
    for _ in 1:120
        state = _pressure_eta(e, iso.pre, iso.x, iso.m, iso.scale)
        f = state.P - P
        isfinite(f) || return nothing
        if abs(f) < besterror
            besterror = abs(f)
            best = e
        end
        abs(f) <= tolerance && return e
        if signbit(f) == signbit(fa)
            a = e
            fa = f
        else
            b = e
            fb = f
        end
        next = e - f / state.derivative
        if !isfinite(next) || !(a < next < b)
            next = (a + b) / 2
        end
        if next == e || next == a || next == b
            return besterror <= tolerance ? best : nothing
        end
        e = next
    end
    besterror <= tolerance ? best : nothing
end

function _density_roots(P, iso)
    roots = NamedTuple[]
    iso.valid || return roots
    endpoints = iso.boundaries
    tolerance = max(1e-8, 2e-11 * P)
    for j in 2:length(endpoints)
        a, b = endpoints[j - 1], endpoints[j]
        sa = _pressure_eta(a, iso.pre, iso.x, iso.m, iso.scale)
        sb = _pressure_eta(b, iso.pre, iso.x, iso.m, iso.scale)
        fa, fb = sa.P - P, sb.P - P
        candidates = Float64[]
        a > 0 && abs(fa) <= tolerance && push!(candidates, a)
        abs(fb) <= tolerance && push!(candidates, b)
        if isfinite(fa) && isfinite(fb) && signbit(fa) != signbit(fb)
            e = _pressure_root(P, a, b, fa, fb, iso)
            e !== nothing && push!(candidates, e)
        end
        for e in candidates
            s = _pressure_eta(e, iso.pre, iso.x, iso.m, iso.scale)
            if e > 0 && s.derivative >= 0 && s.Z > 0 &&
               isfinite(s.a) && abs(s.P - P) <= tolerance
                q = e / iso.pre.c[4]
                g = s.a + s.Z - 1 - log(s.Z)
                if all(r -> abs(r.eta - e) > 1e-11, roots)
                    push!(roots, (
                        eta=e, q=q, rho=q / NUMBER_CONVERSION,
                        P=s.P, Z=s.Z, a=s.a, g=g,
                        derivative=s.derivative,
                    ))
                end
            end
        end
    end
    sort!(roots; by=r -> r.eta)
    roots
end

# All first derivatives come from this one Helmholtz expression.
# Independent variables are number density, temperature, and unconstrained
# component mole fractions, in that order.
function _point(T::Float64, q::Float64, x, par)
    n = length(x)
    dimension = Val(n + 2)
    qq = _seed(q, dimension, 1)
    tt = _seed(T, dimension, 2)
    xx = [_seed(x[i], dimension, i + 2) for i in 1:n]
    pre = _prepare(tt, xx, par)
    eta = qq * pre.c[4]
    aa = _a_eta(eta, qq, pre, xx, par.m)
    Z = 1 + q * aa.g[1]
    isfinite(Z) && Z > 0 && isfinite(aa.v) || return nothing
    weighted = sum(x[i] * aa.g[i + 2] for i in 1:n)
    common = aa.v + Z - 1 - weighted - log(Z)
    lnphi = [common + aa.g[i + 2] for i in 1:n]
    all(isfinite, lnphi) && isfinite(aa.g[2]) || return nothing
    (
        a=aa.v, Z=Z, dadt=aa.g[2], lnphi=lnphi,
        g=aa.v + Z - 1 - log(Z),
        P=(q / NUMBER_CONVERSION) * R * T * Z,
    )
end

function _failed_state(n, reason)
    (
        rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_PT_J_mol_K=NaN,
        Gres_J_mol=NaN, lnphi=fill(NaN, n),
        converged=false, reason=reason, root_count=0,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Density may be
zero; negative density and packing fractions at or above closest packing
are rejected. Negative EOS pressure on an unstable branch is returned as
a mathematical fixed-density result.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho = _nonnegative(rho_mol_m3, "rho_mol_m3")
    xx, par = _parameters(x, m, sigma_A, epsilon_K, kij)
    pre = _prepare(T, xx, par)
    eta = rho * NUMBER_CONVERSION * pre.c[4]
    isfinite(eta) && 0 <= eta < PACKING_LIMIT ||
        throw(DomainError(eta, "packing fraction must be below $PACKING_LIMIT"))
    scale = R * T / (NUMBER_CONVERSION * pre.c[4])
    result = _pressure_eta(eta, pre, xx, par.m, scale)
    Ares = R * T * result.a
    good = isfinite(result.P) && isfinite(result.Z) && isfinite(Ares)
    (
        P_Pa=result.P, Z=result.Z, Ares_J_mol=Ares,
        converged=good, packing_fraction=eta,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve the homogeneous EOS. `phase` is "stable", "vapor", or "liquid".
Only mechanically stable roots are selected. "stable" minimizes molar
residual Gibbs energy among homogeneous roots of the specified composition.
`Sres_J_mol_K` uses an ideal gas at the same T and density, matching the
supplied public entropy convention. `Sres_PT_J_mol_K` uses the same T and P
and satisfies Gres = Hres - T*Sres_PT.
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, par = _parameters(x, m, sigma_A, epsilon_K, kij)
    mw = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString && phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    iso = _isotherm(T, xx, par)
    roots = _density_roots(P, iso)
    isempty(roots) &&
        return _failed_state(length(xx), "no converged mechanically stable density root")
    index = phase == "vapor" ? 1 :
            phase == "liquid" ? length(roots) :
            argmin([r.g for r in roots])
    root = roots[index]
    point = _point(T, root.q, xx, par)
    point === nothing &&
        return _failed_state(length(xx), "nonfinite thermodynamic properties")
    Ares = R * T * point.a
    Hres = R * T * (-T * point.dadt + point.Z - 1)
    # A.47 distinguishes entropy references at equal density and pressure.
    # Public entropy values use Sres(T,rho) = -dAres/dT at fixed rho,x.
    Sres = R * (-T * point.dadt - point.a)
    Sres_PT = Sres + R * log(point.Z)
    Gres = R * T * point.g
    good = all(isfinite, (Ares, Hres, Sres, Sres_PT, Gres)) &&
           abs(point.P - P) <= max(2e-8, 2e-8 * P)
    (
        rho_mol_m3=root.rho,
        rho_mass_kg_m3=root.rho * sum(xx .* mw) / 1000,
        Z=point.Z, Ares_J_mol=Ares,
        Hres_J_mol=Hres, Sres_J_mol_K=Sres,
        Sres_PT_J_mol_K=Sres_PT, Gres_J_mol=Gres,
        lnphi=point.lnphi, converged=good,
        reason=good ? "" : "pressure closure or property evaluation failed",
        root_count=length(roots), packing_fraction=root.eta,
        pressure_residual_Pa=point.P - P,
    )
end

_logsum(a, b) = max(a, b) + log1p(exp(min(a, b) - max(a, b)))

function _composition(theta)
    if theta >= 0
        z = exp(-theta)
        [inv(1 + z), z / (1 + z)]
    else
        z = exp(theta)
        [z / (1 + z), inv(1 + z)]
    end
end

function _vapor_at(T, P, theta, par)
    y = _composition(theta)
    iso = _isotherm(T, y, par)
    roots = _density_roots(P, iso)
    isempty(roots) && return nothing
    root = roots[1]
    point = _point(T, root.q, y, par)
    point === nothing && return nothing
    (y=y, root=root, point=point)
end

# At fixed P, solve the vapor fugacity ratio. Then F = log(sum(x_i K_i))
# supplies a scalar pressure residual. Distinct phase densities are
# mandatory, preventing acceptance of the trivial homogeneous solution.
function _bubble_trial(T, P, x, par, liquid_iso)
    liquid_roots = _density_roots(P, liquid_iso)
    isempty(liquid_roots) && return nothing
    liquid = liquid_roots[end]
    lp = _point(T, liquid.q, x, par)
    lp === nothing && return nothing
    logx = log.(x)
    theta = clamp(logx[1] - logx[2] + lp.lnphi[1] - lp.lnphi[2], -650.0, 650.0)
    previous_theta = NaN
    previous_residual = NaN

    for iteration in 1:80
        vapor = _vapor_at(T, P, theta, par)
        vapor === nothing && return nothing
        w1 = logx[1] + lp.lnphi[1] - vapor.point.lnphi[1]
        w2 = logx[2] + lp.lnphi[2] - vapor.point.lnphi[2]
        target = w1 - w2
        residual = theta - target
        if abs(residual) <= 2e-10
            liquid.rho > vapor.root.rho * (1 + 1e-5) || return nothing
            F = _logsum(w1, w2)
            isfinite(F) || return nothing
            return (
                F=F, y=vapor.y, liquid=liquid, vapor=vapor.root,
                lnphi_liquid=lp.lnphi, lnphi_vapor=vapor.point.lnphi,
                composition_residual=residual, inner_iterations=iteration,
            )
        end

        step = -0.7 * residual
        if isfinite(previous_theta) && theta != previous_theta
            slope = (residual - previous_residual) / (theta - previous_theta)
            if isfinite(slope) && 0.05 < slope < 20
                step = -residual / slope
            end
        end
        step = clamp(step, -4.0, 4.0)
        previous_theta = theta
        previous_residual = residual
        nexttheta = clamp(theta + step, -650.0, 650.0)
        nexttheta == theta && return nothing
        theta = nexttheta
    end
    nothing
end

function _pure_trial(P, x, iso)
    roots = _density_roots(P, iso)
    length(roots) >= 2 || return nothing
    liquid, vapor = roots[end], roots[1]
    liquid.rho > vapor.rho * (1 + 1e-5) || return nothing
    (
        F=liquid.g - vapor.g, y=copy(x),
        liquid=liquid, vapor=vapor,
    )
end

function _history_bracket(history)
    sort!(history; by=first)
    for i in 2:length(history)
        a, ta = history[i - 1]
        b, tb = history[i]
        if b > a && signbit(ta.F) != signbit(tb.F)
            return (a, ta, b, tb)
        end
    end
    nothing
end

function _outer_bracket(f, a, ta, b, tb)
    for _ in 1:100
        candidate = a - ta.F * (b - a) / (tb.F - ta.F)
        margin = 0.1 * (b - a)
        if !isfinite(candidate) || !(a + margin < candidate < b - margin)
            candidate = (a + b) / 2
        end
        trial = f(candidate)
        if trial === nothing
            candidate = (a + b) / 2
            trial = f(candidate)
            trial === nothing && return nothing
        end
        abs(trial.F) <= 2e-9 &&
            return (P=exp(candidate), trial=trial)
        if signbit(trial.F) == signbit(ta.F)
            a, ta = candidate, trial
        else
            b, tb = candidate, trial
        end
        b - a <= 2e-13 && return nothing
    end
    nothing
end

function _outer_solve(f, initial, lower, upper, extra=Float64[])
    history = Tuple{Float64,Any}[]
    lp = clamp(initial, lower, upper)
    for _ in 1:20
        trial = f(lp)
        trial === nothing && break
        abs(trial.F) <= 2e-9 && return (P=exp(lp), trial=trial)
        push!(history, (lp, trial))
        bracket = _history_bracket(history)
        if bracket !== nothing
            answer = _outer_bracket(f, bracket...)
            answer !== nothing && return answer
        end
        nextlp = clamp(lp + clamp(trial.F, -2.0, 2.0), lower, upper)
        abs(nextlp - lp) <= 1e-12 && break
        lp = nextlp
    end

    candidates = collect(range(lower, upper; length=100))
    append!(candidates, range(
        max(lower, initial - 5), min(upper, initial + 5); length=31,
    ))
    append!(candidates, (v for v in extra if lower <= v <= upper))
    sort!(unique!(candidates))
    for candidate in candidates
        trial = f(candidate)
        trial === nothing && continue
        abs(trial.F) <= 2e-9 && return (P=exp(candidate), trial=trial)
        push!(history, (candidate, trial))
        bracket = _history_bracket(history)
        if bracket !== nothing
            answer = _outer_bracket(f, bracket...)
            answer !== nothing && return answer
        end
    end
    nothing
end

function _saturation(x, iso)
    iso.valid && length(iso.boundaries) >= 4 || return nothing
    pressures = [
        _pressure_eta(e, iso.pre, iso.x, iso.m, iso.scale).P
        for e in iso.boundaries[2:(end - 1)]
    ]
    all(isfinite, pressures) || return nothing
    maximum(pressures) > 0 || return nothing
    top = maximum(pressures)
    bottom = max(0.0, minimum(pressures))
    top > bottom || return nothing
    low = max(top * 1e-12, bottom + (top - bottom) * 1e-10)
    high = top - (top - bottom) * 1e-10
    low < high || return nothing
    lower, upper = log(low), log(high)
    f = logP -> _pure_trial(exp(logP), x, iso)
    _outer_solve(f, (lower + upper) / 2, lower, upper)
end

function _failed_bubble(reason)
    (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, reason=reason,
    )
end

function _bubble_result(answer, mw)
    answer === nothing &&
        return _failed_bubble("no distinct converged liquid/vapor equilibrium found")
    trial = answer.trial
    y = copy(trial.y)
    y ./= sum(y)
    good = abs(trial.F) <= 5e-8 &&
           trial.liquid.rho > trial.vapor.rho * (1 + 1e-5) &&
           abs(trial.liquid.P - answer.P) <= max(1e-8, 2e-8 * answer.P) &&
           abs(trial.vapor.P - answer.P) <= max(1e-8, 2e-8 * answer.P)
    (
        P_Pa=answer.P, y_vapor=y,
        rho_liquid_mol_m3=trial.liquid.rho,
        rho_vapor_mol_m3=trial.vapor.rho,
        rho_vapor_mass_kg_m3=trial.vapor.rho * sum(y .* mw) / 1000,
        converged=good,
        reason=good ? "" : "equilibrium closure failed",
        log_equilibrium_residual=trial.F,
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate an isothermal binary bubble point from component fugacity
equality. Pure endpoints use a pure-fluid saturation calculation. A
homogeneous or unresolved critical solution is not reported as a bubble
point. Failure returns NaNs with `converged=false`.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
    T = _positive(T_K, "T_K")
    x, par = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter sets"))
    mw = _masses(molar_mass_g_mol, 2)
    liquid_iso = _isotherm(T, x, par)
    liquid_iso.valid ||
        return _failed_bubble("nonfinite isotherm")
    if x[1] == 0 || x[2] == 0
        return _bubble_result(_saturation(x, liquid_iso), mw)
    end

    logscale = log(liquid_iso.scale)
    baseP = liquid_iso.scale * exp(-14.0)
    extrema_pressures = [
        _pressure_eta(e, liquid_iso.pre, x, par.m, liquid_iso.scale).P
        for e in liquid_iso.boundaries[2:(end - 1)]
    ]
    if !isempty(extrema_pressures)
        minimum_pressure = minimum(extrema_pressures)
        if minimum_pressure > 0
            baseP = max(baseP, minimum_pressure + liquid_iso.scale * 1e-6)
        end
    end

    initial = logscale - 3
    base_roots = _density_roots(baseP, liquid_iso)
    if !isempty(base_roots)
        point = _point(T, base_roots[end].q, x, par)
        if point !== nothing
            estimate = log(baseP) + _logsum(
                log(x[1]) + point.lnphi[1],
                log(x[2]) + point.lnphi[2],
            )
            isfinite(estimate) && (initial = estimate)
        end
    end
    initial = clamp(initial, -640.0, 680.0)
    lower = max(-650.0, min(logscale - 28, initial - 8))
    upper = min(690.0, max(logscale + 4, initial + 4))
    extras = Float64[]
    for P in extrema_pressures
        if isfinite(P) && P > 0
            lp = log(P)
            append!(extras, (lp - 0.05, lp - 1e-6, lp + 1e-6, lp + 0.05))
        end
    end
    f = lp -> _bubble_trial(T, exp(lp), x, par, liquid_iso)
    answer = _outer_solve(f, initial, lower, upper, extras)
    _bubble_result(answer, mw)
end

end