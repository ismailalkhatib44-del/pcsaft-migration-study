module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = (pi / (3.0 * sqrt(2.0))) * (1.0 - 1.0e-10)

# Gross and Sadowski (2001), Table 1, ordered by polynomial degree 0:6.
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

# A small first-order forward differentiator. Derivatives are propagated
# analytically; no thermodynamic property is obtained from a lookup table.
struct _AD{N}
    v::Float64
    d::NTuple{N,Float64}
end

_seed(v, ::Val{N}, index) where {N} =
    _AD{N}(Float64(v), ntuple(j -> j == index ? 1.0 : 0.0, N))
_constant(v, ::Val{N}) where {N} =
    _AD{N}(Float64(v), ntuple(j -> 0.0, N))
_value(v::Real) = Float64(v)
_value(v::_AD) = v.v

Base.:+(a::_AD{N}, b::_AD{N}) where {N} =
    _AD{N}(a.v + b.v, ntuple(j -> a.d[j] + b.d[j], N))
Base.:+(a::_AD{N}, b::Real) where {N} =
    _AD{N}(a.v + Float64(b), a.d)
Base.:+(a::Real, b::_AD) = b + a
Base.:-(a::_AD{N}) where {N} =
    _AD{N}(-a.v, ntuple(j -> -a.d[j], N))
Base.:-(a::_AD, b::_AD) = a + (-b)
Base.:-(a::_AD, b::Real) = a + (-Float64(b))
Base.:-(a::Real, b::_AD) = a + (-b)
Base.:*(a::_AD{N}, b::_AD{N}) where {N} =
    _AD{N}(a.v * b.v,
           ntuple(j -> a.d[j] * b.v + a.v * b.d[j], N))
Base.:*(a::_AD{N}, b::Real) where {N} =
    _AD{N}(a.v * Float64(b), ntuple(j -> a.d[j] * Float64(b), N))
Base.:*(a::Real, b::_AD) = b * a
function Base.inv(a::_AD{N}) where {N}
    q = inv(a.v)
    return _AD{N}(q, ntuple(j -> -q * q * a.d[j], N))
end
Base.:/(a::_AD, b::_AD) = a * inv(b)
Base.:/(a::_AD, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_AD) = a * inv(b)
function Base.:^(a::_AD{N}, p::Integer) where {N}
    p == 0 && return _constant(1.0, Val(N))
    v = a.v^p
    f = p * a.v^(p - 1)
    return _AD{N}(v, ntuple(j -> f * a.d[j], N))
end
function Base.exp(a::_AD{N}) where {N}
    v = exp(a.v)
    return _AD{N}(v, ntuple(j -> v * a.d[j], N))
end
function Base.log(a::_AD{N}) where {N}
    return _AD{N}(log(a.v), ntuple(j -> a.d[j] / a.v, N))
end
function Base.log1p(a::_AD{N}) where {N}
    return _AD{N}(log1p(a.v), ntuple(j -> a.d[j] / (1.0 + a.v), N))
end

function _positive(v, name)
    z = Float64(v)
    isfinite(z) && z > 0.0 ||
        throw(DomainError(v, "$name must be finite and positive"))
    return z
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _prepare(x, m, sigma, epsK, kij; mass=nothing)
    xx = _vector(x, "x")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("Only one- and two-component systems are supported"))
    all(z -> z >= 0.0, xx) ||
        throw(ArgumentError("Mole fractions must be nonnegative"))
    sx = sum(xx)
    sx > 0.0 && abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("Mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsK, "epsilon_K")
    for (a, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(a) == n ||
            throw(ArgumentError("$name must have the same length as x"))
        all(z -> z > 0.0, a) ||
            throw(ArgumentError("$name must contain positive values"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            q = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = q
            kk[j, i] = q
        end
    end

    mw = nothing
    if mass !== nothing
        mw = _vector(mass, "molar_mass_g_mol")
        length(mw) == n ||
            throw(ArgumentError("Molar masses must have the same length as x"))
        all(z -> z > 0.0, mw) ||
            throw(ArgumentError("Molar masses must be positive"))
    end
    return (x=xx, m=mm, sigma=ss, epsK=ee, kij=kk, mass=mw)
end

# T and x may be forward differentiable numbers. x is intentionally not
# normalized here: chemical-potential derivatives require independent x_i.
function _context(T, x, par)
    n = length(x)
    d = [par.sigma[i] * (1.0 - 0.12 * exp(-3.0 * par.epsK[i] / T))
         for i in 1:n]
    q0 = 0.0
    q1 = 0.0
    q2 = 0.0
    q3 = 0.0
    for i in 1:n
        w = x[i] * par.m[i]
        q0 += w
        q1 += w * d[i]
        q2 += w * d[i]^2
        q3 += w * d[i]^3
    end

    s1 = 0.0
    s2 = 0.0
    for i in 1:n, j in 1:n
        sig = 0.5 * par.sigma[i] + 0.5 * par.sigma[j]
        e = sqrt(par.epsK[i]) * sqrt(par.epsK[j]) *
            (1.0 - par.kij[i, j]) / T
        w = x[i] * x[j] * par.m[i] * par.m[j] * sig^3
        s1 += w * e
        s2 += w * e^2
    end

    f1 = (q0 - 1.0) / q0
    f2 = f1 * (q0 - 2.0) / q0
    ai = [A0[j] + f1 * A1[j] + f2 * A2[j] for j in 1:7]
    bi = [B0[j] + f1 * B1[j] + f2 * B2[j] for j in 1:7]
    factor = (pi / 6.0) * NUMBER_DENSITY_FACTOR * q3
    r1 = q1 * q2 / (q0 * q3)
    r2 = q2^3 / (q0 * q3^2)
    return (x=x, m=par.m, d=d, mbar=q0, q2=q2, factor=factor,
            r1=r1, r2=r2, s1=s1, s2=s2, ai=ai, bi=bi)
end

function _check_context(c)
    vals = (c.factor, c.mbar, c.q2, c.r1, c.r2, c.s1, c.s2)
    all(z -> isfinite(_value(z)), vals) &&
        _value(c.factor) > 0.0 && _value(c.mbar) > 0.0 &&
        all(z -> isfinite(_value(z)) && _value(z) > 0.0, c.d) &&
        all(z -> isfinite(_value(z)), c.ai) &&
        all(z -> isfinite(_value(z)), c.bi) ||
        throw(DomainError("parameters", "EOS intermediates exceed the numerical range"))
    return c
end

function _check_packing(eta)
    z = _value(eta)
    isfinite(z) && 0.0 <= z <= ETA_MAX ||
        throw(DomainError(z, "Density exceeds the physical packing-fraction interval"))
end

# Shared Helmholtz and pressure kernel. rho is in mol/m^3.
function _kernel(rho, c)
    nd = NUMBER_DENSITY_FACTOR * rho
    eta = c.factor * rho
    w = 1.0 - eta
    z2 = (pi / 6.0) * nd * c.q2

    # Equation A.6 after canceling common density factors. This expression
    # is well defined at rho=0 and avoids division by small zeta_0 or zeta_3.
    ahs = 3.0 * eta * c.r1 / w +
          eta * c.r2 / w^2 +
          (c.r2 - 1.0) * log1p(-eta)
    zhs = eta / w + 3.0 * eta * c.r1 / w^2 +
          (3.0 - eta) * eta^2 * c.r2 / w^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs

    for i in eachindex(c.x)
        h = 0.5 * c.d[i]
        gm = eta / w + h * 3.0 * z2 / w^2 +
             h^2 * 2.0 * z2^2 / w^3
        rhodg = eta / w^2 +
                h * (3.0 * z2 / w^2 + 6.0 * z2 * eta / w^3) +
                h^2 * (4.0 * z2^2 / w^3 + 6.0 * z2^2 * eta / w^4)
        chain = c.x[i] * (c.m[i] - 1.0)
        ahc -= chain * log1p(gm)
        zhc -= chain * rhodg / (1.0 + gm)
    end

    aa = (8.0 * eta - 2.0 * eta^2) / w^4
    bb = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (w^2 * (2.0 - eta)^2)
    c1 = 1.0 / (1.0 + c.mbar * aa + (1.0 - c.mbar) * bb)
    c2 = -c1^2 *
         (c.mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / w^5 +
          (1.0 - c.mbar) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (w^3 * (2.0 - eta)^3))

    i1 = 0.0
    i2 = 0.0
    di1 = 0.0
    di2 = 0.0
    power = 1.0
    for j in 1:7
        i1 += c.ai[j] * power
        i2 += c.bi[j] * power
        di1 += j * c.ai[j] * power
        di2 += j * c.bi[j] * power
        power *= eta
    end

    adisp = -2.0 * pi * nd * i1 * c.s1 -
            pi * nd * c.mbar * c1 * i2 * c.s2
    zdisp = -2.0 * pi * nd * di1 * c.s1 -
            pi * nd * c.mbar * (c1 * di2 + c2 * eta * i2) * c.s2
    return (a=ahc + adisp, Z=1.0 + zhc + zdisp, eta=eta)
end

function _gradient_context(T, par)
    n = length(par.x)
    dim = Val(n + 1)
    tt = _seed(T, dim, 1)
    xx = [_seed(par.x[i], dim, i + 1) for i in 1:n]
    return _context(tt, xx, par)
end

function _curve(eta, T, c)
    e = _seed(eta, Val(1), 1)
    rho = e / c.factor
    k = _kernel(rho, c)
    p = R * T * rho * k.Z
    return (p.v, p.d[1])
end

function _golden_minimum(f, lo, hi)
    r = (sqrt(5.0) - 1.0) / 2.0
    a = hi - r * (hi - lo)
    b = lo + r * (hi - lo)
    fa = f(a)
    fb = f(b)
    for iteration in 1:52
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
    return fa < fb ? a : b
end

function _bisect(f, lo, hi, flo, fhi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    for iteration in 1:100
        mid = lo + 0.5 * (hi - lo)
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
        hi - lo <= 8.0 * eps(Float64) *
                   max(abs(lo), abs(hi), 1.0e-8) && break
    end
    return lo + 0.5 * (hi - lo)
end

# Find mechanically increasing branches. Refining sampled slope minima
# helps detect narrow spinodal intervals close to critical conditions.
function _branches(T, c)
    logarithmic = exp.(collect(range(log(1.0e-12), log(0.04); length=49)))
    linear = collect(range(0.0, ETA_MAX; length=257))
    grid = sort!(unique(vcat(linear, logarithmic)))
    slopes = [_curve(e, T, c)[2] for e in grid]
    all(isfinite, slopes) ||
        error("Nonfinite EOS slopes while searching density branches")

    extra = Float64[]
    slope(e) = _curve(e, T, c)[2]
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _golden_minimum(slope, grid[i - 1], grid[i + 1]))
        end
    end
    if !isempty(extra)
        grid = sort!(unique(vcat(grid, extra)))
        slopes = [slope(e) for e in grid]
        all(isfinite, slopes) ||
            error("Nonfinite EOS slopes while refining density branches")
    end

    cuts = Float64[0.0, ETA_MAX]
    for i in 1:(length(grid) - 1)
        slopes[i] == 0.0 && push!(cuts, grid[i])
        if slopes[i] != 0.0 && slopes[i + 1] != 0.0 &&
           signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(cuts, _bisect(slope, grid[i], grid[i + 1],
                                slopes[i], slopes[i + 1]))
        end
    end
    sort!(cuts)
    distinct = Float64[]
    for e in cuts
        if isempty(distinct) ||
           abs(e - distinct[end]) >
           1.0e-11 * max(abs(e), abs(distinct[end]), 1.0e-8)
            push!(distinct, e)
        end
    end

    result = NamedTuple[]
    for i in 1:(length(distinct) - 1)
        lo, hi = distinct[i], distinct[i + 1]
        mid = lo + 0.5 * (hi - lo)
        if slope(mid) > 0.0
            plo = _curve(lo, T, c)[1]
            phi = _curve(hi, T, c)[1]
            isfinite(plo) && isfinite(phi) ||
                error("Nonfinite pressure at a density-branch boundary")
            phi > plo && push!(result, (lo=lo, hi=hi, plo=plo, phi=phi))
        end
    end
    return result
end

function _solve_branch(P, T, c, branch)
    (P < branch.plo || P > branch.phi) && return nothing
    lo = branch.lo
    hi = branch.hi
    eta = lo == 0.0 ?
          min(0.5 * hi, P * c.factor / (R * T)) :
          lo + 0.5 * (hi - lo)
    eta > 0.0 || return nothing

    for iteration in 1:110
        pp, dp = _curve(eta, T, c)
        isfinite(pp) && isfinite(dp) || return nothing
        rho = eta / c.factor
        # At small liquid pressures, EOS cancellation is limited by the
        # floating-point scale RT*rho, rather than by the target pressure.
        tolerance = 2.0e-10 * P +
                    128.0 * eps(Float64) * abs(R * T * rho)
        f = pp - P
        if abs(f) <= tolerance
            rho > 0.0 && isfinite(rho) &&
                dp >= -1.0e-10 * R * T / c.factor || return nothing
            return rho
        end
        if f > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = dp > 0.0 ? eta - f / dp : NaN
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = lo + 0.5 * (hi - lo)
        end
        candidate == eta && return nothing
        eta = candidate
    end
    return nothing
end

function _roots(P, T, c, branches)
    roots = Float64[]
    for branch in branches
        rho = _solve_branch(P, T, c, branch)
        if rho !== nothing &&
           !any(r -> isapprox(r, rho; rtol=1.0e-9, atol=0.0), roots)
            push!(roots, rho)
        end
    end
    sort!(roots)
    return roots
end

function _phase_density(P, T, c, branches, phase)
    indices = phase == "liquid" ?
              reverse(eachindex(branches)) : eachindex(branches)
    for i in indices
        rho = _solve_branch(P, T, c, branches[i])
        rho !== nothing && return rho
    end
    return nothing
end

function _state_failure(n, message)
    return (rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_PT_J_mol_K=NaN, lnphi=fill(NaN, n),
            converged=false, message=message)
end

function _properties(T, P, rho, par, gradient=nothing)
    cg = gradient === nothing ? _gradient_context(T, par) : gradient
    k = _kernel(rho, cg)
    a = k.a
    Z = P / (R * T * rho)
    isfinite(Z) && Z > 0.0 && isfinite(a.v) &&
        all(isfinite, a.d) || return nothing

    projected = 0.0
    for i in eachindex(par.x)
        projected += par.x[i] * a.d[i + 1]
    end
    mu = [a.v + Z - 1.0 + a.d[i + 1] - projected
          for i in eachindex(par.x)]
    lnphi = [v - log(Z) for v in mu]
    A = R * T * a.v
    H = R * T * (Z - 1.0 - T * a.d[1])
    S = -R * (a.v + T * a.d[1])
    SPT = S + R * log(Z)
    all(isfinite, lnphi) && all(isfinite, (A, H, S, SPT)) ||
        return nothing
    mw = par.mass === nothing ? NaN :
         sum(par.x[i] * par.mass[i] for i in eachindex(par.x)) / 1000.0
    return (rho_mol_m3=rho, rho_kg_m3=rho * mw, Z=Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_PT_J_mol_K=SPT, lnphi=lnphi,
            mu_res_over_RT=mu, eta=_value(k.eta),
            P_calculated_Pa=R * T * rho * _value(k.Z),
            converged=true, message="")
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. Returns pressure,
compressibility, molar residual Helmholtz energy, and convergence status.
Zero density returns the ideal-gas limiting values.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "Temperature")
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(DomainError(rho_mol_m3, "Molar density must be finite and nonnegative"))
    par = _prepare(x, m, sigma_A, epsilon_K, kij)
    c = _check_context(_context(T, par.x, par))
    _check_packing(c.factor * rho)
    k = _kernel(rho, c)
    P = R * T * rho * k.Z
    A = R * T * k.a
    if all(isfinite, (P, k.Z, A))
        return (P_Pa=P, Z=k.Z, Ares_J_mol=A, converged=true, message="")
    end
    return (P_Pa=NaN, Z=NaN, Ares_J_mol=NaN, converged=false,
            message="Nonfinite fixed-density EOS result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. phase is "stable", "vapor", or "liquid".
Sres_J_mol_K uses the same-temperature, same-density ideal-gas reference
represented by the supplied public table. Sres_PT_J_mol_K uses the
same-temperature, same-pressure reference of equation A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "Temperature")
    P = _positive(P_Pa, "Pressure")
    phase isa AbstractString &&
        phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    par = _prepare(x, m, sigma_A, epsilon_K, kij; mass=molar_mass_g_mol)
    c = _check_context(_context(T, par.x, par))
    branches = _branches(T, c)
    roots = _roots(P, T, c, branches)
    isempty(roots) &&
        return _state_failure(length(par.x), "No mechanically stable pressure root found")

    rho = roots[1]
    if phase == "liquid"
        rho = roots[end]
    elseif phase == "stable" && length(roots) > 1
        gibbs = Float64[]
        for r in roots
            k = _kernel(r, c)
            Z = P / (R * T * r)
            push!(gibbs, k.a + Z - 1.0 - log(Z))
        end
        rho = roots[argmin(gibbs)]
    end
    result = _properties(T, P, rho, par)
    return result === nothing ?
           _state_failure(length(par.x), "Nonfinite homogeneous-state properties") :
           result
end

function _pure_parameters(par, i)
    mass = par.mass === nothing ? nothing : [par.mass[i]]
    return (x=[1.0], m=[par.m[i]], sigma=[par.sigma[i]],
            epsK=[par.epsK[i]], kij=zeros(1, 1), mass=mass)
end

function _saturation_result(P, T, c, branches)
    rL = _phase_density(P, T, c, branches, "liquid")
    rV = _phase_density(P, T, c, branches, "vapor")
    (rL === nothing || rV === nothing) && return nothing
    rL > rV * (1.0 + 1.0e-5) || return nothing
    kL = _kernel(rL, c)
    kV = _kernel(rV, c)
    zL = P / (R * T * rL)
    zV = P / (R * T * rV)
    f = kL.a + zL - 1.0 - log(zL) -
        (kV.a + zV - 1.0 - log(zV))
    isfinite(f) || return nothing
    return (P=P, rL=rL, rV=rV, residual=f)
end

# Pure saturation is computed from the EOS, not from a vapor-pressure fit.
function _pure_saturation(T, par)
    c = _check_context(_context(T, par.x, par))
    branches = _branches(T, c)
    length(branches) >= 2 || return nothing
    pmin = max(0.0, branches[1].plo, branches[end].plo)
    pmax = min(branches[1].phi, branches[end].phi)
    isfinite(pmax) && pmax > pmin && pmax > 0.0 || return nothing
    width = pmax - pmin
    upper = pmax - 1.0e-8 * width
    upper > 0.0 || return nothing

    function difference(u)
        q = _saturation_result(exp(u), T, c, branches)
        return q === nothing ? NaN : q.residual
    end

    uhi = log(upper)
    fhi = difference(uhi)
    isfinite(fhi) || return nothing
    if abs(fhi) <= 1.0e-11
        return _saturation_result(upper, T, c, branches)
    end

    us = if pmin > 0.0
        lower = pmin + 1.0e-8 * width
        collect(range(uhi, log(lower); length=65))
    else
        [max(uhi - i * log(10.0), -700.0) for i in 0:100]
    end
    previous_u = uhi
    previous_f = fhi
    bracket = nothing
    for u in us[2:end]
        u == previous_u && break
        f = difference(u)
        if isfinite(f)
            if abs(f) <= 1.0e-11
                return _saturation_result(exp(u), T, c, branches)
            end
            if signbit(f) != signbit(previous_f)
                bracket = (u, previous_u, f, previous_f)
                break
            end
            previous_u = u
            previous_f = f
        end
    end
    bracket === nothing && return nothing
    lo, hi, flo, fhi = bracket
    for iteration in 1:90
        mid = lo + 0.5 * (hi - lo)
        fm = difference(mid)
        isfinite(fm) || return nothing
        if abs(fm) <= 1.0e-11 || hi - lo <= 1.0e-11
            return _saturation_result(exp(mid), T, c, branches)
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Compute both fractions separately so the trace component is preserved
# when the larger fraction rounds to one.
function _vapor_composition(v)
    if v >= 0.0
        t = exp(-v)
        den = 1.0 + t
        y = [1.0 / den, t / den]
        logs = [-log1p(t), -v - log1p(t)]
    else
        t = exp(v)
        den = 1.0 + t
        y = [t / den, 1.0 / den]
        logs = [v - log1p(t), -log1p(t)]
    end
    return y, logs
end

function _bubble_eval(u, v, T, par, liquid, cache)
    isfinite(u) && isfinite(v) && -740.0 < u < 700.0 &&
        abs(v) < 740.0 || return nothing
    P = exp(u)
    P > 0.0 && isfinite(P) || return nothing

    if !haskey(cache, v)
        y, logs = _vapor_composition(v)
        all(z -> z > 0.0, y) || return nothing
        py = merge(par, (x=y,))
        cy = _check_context(_context(T, y, py))
        gy = _gradient_context(T, py)
        by = _branches(T, cy)
        cache[v] = (par=py, context=cy, gradient=gy,
                    branches=by, logs=logs)
    end
    vapor = cache[v]
    rL = _phase_density(P, T, liquid.context, liquid.branches, "liquid")
    rV = _phase_density(P, T, vapor.context, vapor.branches, "vapor")
    (rL === nothing || rV === nothing) && return nothing
    pL = _properties(T, P, rL, par, liquid.gradient)
    pV = _properties(T, P, rV, vapor.par, vapor.gradient)
    (pL === nothing || pV === nothing) && return nothing
    residual = [log(par.x[i]) + pL.lnphi[i] -
                vapor.logs[i] - pV.lnphi[i] for i in 1:2]
    all(isfinite, residual) || return nothing
    return (P=P, y=vapor.par.x, rL=rL, rV=rV,
            r=residual, norm=maximum(abs.(residual)))
end

function _newton_bubble(u, v, T, par, liquid, cache)
    for iteration in 1:70
        current = _bubble_eval(u, v, T, par, liquid, cache)
        current === nothing && return nothing
        if current.norm <= 5.0e-9
            current.rL > current.rV * (1.0 + 1.0e-5) || return nothing
            return current
        end

        jac = zeros(2, 2)
        for column in 1:2
            success = false
            h = 1.0e-4
            for attempt in 1:5
                up = column == 1 ? u + h : u
                um = column == 1 ? u - h : u
                vp = column == 2 ? v + h : v
                vm = column == 2 ? v - h : v
                plus = _bubble_eval(up, vp, T, par, liquid, cache)
                minus = _bubble_eval(um, vm, T, par, liquid, cache)
                if plus !== nothing && minus !== nothing
                    for i in 1:2
                        jac[i, column] = (plus.r[i] - minus.r[i]) / (2.0 * h)
                    end
                    success = true
                    break
                elseif plus !== nothing
                    for i in 1:2
                        jac[i, column] = (plus.r[i] - current.r[i]) / h
                    end
                    success = true
                    break
                elseif minus !== nothing
                    for i in 1:2
                        jac[i, column] = (current.r[i] - minus.r[i]) / h
                    end
                    success = true
                    break
                end
                h *= 0.1
            end
            success || return nothing
        end

        all(isfinite, jac) || return nothing
        det = jac[1, 1] * jac[2, 2] - jac[1, 2] * jac[2, 1]
        scale_det = max(abs(jac[1, 1] * jac[2, 2]),
                        abs(jac[1, 2] * jac[2, 1]), 1.0e-20)
        abs(det) > 1.0e-12 * scale_det || return nothing
        du = (-current.r[1] * jac[2, 2] +
               current.r[2] * jac[1, 2]) / det
        dv = (current.r[1] * jac[2, 1] -
              current.r[2] * jac[1, 1]) / det
        all(isfinite, (du, dv)) || return nothing
        step_scale = max(1.0, abs(du), abs(dv) / 2.5)
        du /= step_scale
        dv /= step_scale

        accepted = false
        damping = 1.0
        for attempt in 1:16
            unew = u + damping * du
            vnew = v + damping * dv
            trial = _bubble_eval(unew, vnew, T, par, liquid, cache)
            if trial !== nothing &&
               (trial.norm < current.norm * (1.0 - 1.0e-4 * damping) ||
                trial.norm <= 5.0e-9)
                u = unew
                v = vnew
                accepted = true
                break
            end
            damping *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point by equality of component
fugacities. Pure-composition endpoints use pure-fluid saturation.
Returns converged=false when no distinct equilibrium is found.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "Temperature")
    par = _prepare(x_liquid, m, sigma_A, epsilon_K, kij;
                   mass=molar_mass_g_mol)
    length(par.x) == 2 ||
        throw(ArgumentError("bubble_point requires two component parameter entries"))

    pure1 = _pure_parameters(par, 1)
    pure2 = _pure_parameters(par, 2)
    sat1 = _pure_saturation(T, pure1)
    sat2 = _pure_saturation(T, pure2)
    if par.x[1] == 0.0 || par.x[2] == 0.0
        sat = par.x[1] == 0.0 ? sat2 : sat1
        sat === nothing &&
            return _bubble_failure("No pure-fluid saturation at this endpoint")
        abs(sat.residual) <= 2.0e-8 ||
            return _bubble_failure("Pure saturation did not satisfy fugacity equality")
        return (P_Pa=sat.P, y_vapor=copy(par.x),
                rho_liquid_mol_m3=sat.rL, rho_vapor_mol_m3=sat.rV,
                converged=true, fugacity_log_residual=abs(sat.residual),
                message="")
    end

    cl = _check_context(_context(T, par.x, par))
    bl = _branches(T, cl)
    isempty(bl) &&
        return _bubble_failure("No mechanically stable liquid density branch")
    liquid = (context=cl, gradient=_gradient_context(T, par), branches=bl)
    c1 = _check_context(_context(T, pure1.x, pure1))
    c2 = _check_context(_context(T, pure2.x, pure2))
    volatility1 = sat1 === nothing ? 0.05 * R * T / c1.factor : sat1.P
    volatility2 = sat2 === nothing ? 0.05 * R * T / c2.factor : sat2.P
    estimate = par.x[1] * volatility1 + par.x[2] * volatility2
    pressure_scale = R * T / cl.factor

    pressures = Float64[]
    for f in (1.0, 0.5, 2.0, 0.2, 5.0)
        push!(pressures, estimate * f)
    end
    for f in (1.0e-5, 1.0e-4, 1.0e-3, 0.01, 0.03, 0.1, 0.3)
        push!(pressures, pressure_scale * f)
    end
    for branch in bl
        lower = max(0.0, branch.plo)
        if branch.phi > lower
            for f in (0.1, 0.5, 0.9)
                push!(pressures, lower + f * (branch.phi - lower))
            end
        end
    end
    pressures = unique([p for p in pressures if isfinite(p) && p > 0.0])
    vx = log(par.x[1]) - log(par.x[2])
    v0 = vx + log(volatility1) - log(volatility2)
    compositions = unique([v0, vx, vx + 2.0, vx - 2.0,
                           vx + 5.0, vx - 5.0, 0.0, 3.0, -3.0])
    cache = Dict{Float64,Any}()

    for P in pressures
        any(b -> b.plo <= P <= b.phi, bl) || continue
        for v in compositions
            result = _newton_bubble(log(P), v, T, par, liquid, cache)
            result === nothing && continue
            vcheck = log(result.y[1]) - log(result.y[2])
            check = _bubble_eval(log(result.P), vcheck, T, par, liquid, cache)
            if check !== nothing && check.norm <= 2.0e-8 &&
               check.rL > check.rV * (1.0 + 1.0e-5) &&
               abs(sum(check.y) - 1.0) <= 1.0e-12
                return (P_Pa=check.P, y_vapor=copy(check.y),
                        rho_liquid_mol_m3=check.rL,
                        rho_vapor_mol_m3=check.rV,
                        converged=true, fugacity_log_residual=check.norm,
                        message="")
            end
        end
    end
    return _bubble_failure("No distinct liquid-vapor equilibrium was found")
end

end