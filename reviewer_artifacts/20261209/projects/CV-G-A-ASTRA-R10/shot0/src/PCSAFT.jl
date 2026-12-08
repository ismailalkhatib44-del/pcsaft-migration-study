module PCSAFT

export evaluate_pressure, evaluate_state, bubble_point, R, N_A

# Gross and Sadowski (2001), Appendix A; full-precision dispersion
# coefficients from the supplied Gross Fortran implementation.
const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const PI = Float64(pi)
const ETA_MAX = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

const AC = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)

const BC = (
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

# A small, private second-order forward differentiation scalar.
# d and dd are derivatives, not Taylor coefficients.
struct Jet <: Number
    v::Float64
    d::Float64
    dd::Float64
end

Jet(x::Real) = Jet(Float64(x), 0.0, 0.0)
Base.zero(::Type{Jet}) = Jet(0.0)
Base.zero(::Jet) = Jet(0.0)
Base.one(::Type{Jet}) = Jet(1.0)
Base.one(::Jet) = Jet(1.0)

Base.:+(a::Jet, b::Jet) = Jet(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::Jet, b::Real) = Jet(a.v + b, a.d, a.dd)
Base.:+(a::Real, b::Jet) = b + a
Base.:-(a::Jet) = Jet(-a.v, -a.d, -a.dd)
Base.:-(a::Jet, b::Jet) = a + (-b)
Base.:-(a::Jet, b::Real) = Jet(a.v - b, a.d, a.dd)
Base.:-(a::Real, b::Jet) = Jet(a) - b

Base.:*(a::Jet, b::Jet) = Jet(
    a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2.0 * a.d * b.d + a.v * b.dd
)
Base.:*(a::Jet, b::Real) = Jet(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::Jet) = b * a

function Base.inv(a::Jet)
    v = inv(a.v)
    Jet(v, -a.d * v^2, 2.0 * a.d^2 * v^3 - a.dd * v^2)
end

Base.:/(a::Jet, b::Jet) = a * inv(b)
Base.:/(a::Real, b::Jet) = a * inv(b)
Base.:/(a::Jet, b::Real) = Jet(a.v / b, a.d / b, a.dd / b)

function Base.:^(a::Jet, n::Integer)
    n == 0 && return Jet(1.0)
    n == 1 && return a
    n < 0 && return inv(a^(-n))
    Jet(a.v^n, n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2)
end

function Base.exp(a::Jet)
    v = exp(a.v)
    Jet(v, v * a.d, v * (a.dd + a.d^2))
end

Base.log(a::Jet) = Jet(
    log(a.v), a.d / a.v, a.dd / a.v - (a.d / a.v)^2
)
Base.log1p(a::Jet) = Jet(
    log1p(a.v), a.d / (1.0 + a.v),
    a.dd / (1.0 + a.v) - (a.d / (1.0 + a.v))^2
)

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(value, name)
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    v
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    Float64.(collect(v))
end

function _validate(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "energy parameters")
    n = length(xx)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(ArgumentError("component vector lengths must agree"))
    all(v -> isfinite(v) && v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    for (values, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(v -> isfinite(v) && v > 0.0, values) ||
            throw(ArgumentError("$name values must be finite and positive"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij dimensions must match the components"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <=
                1.0e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    t, xx, Parameters(mm, ss, ee, kk)
end

function _masses(mass, n)
    mw = _vector(mass, "molar masses")
    length(mw) == n ||
        throw(ArgumentError("molar mass vector length must match composition"))
    all(v -> isfinite(v) && v > 0.0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    mw
end

# This setup is also evaluated with active temperature or composition.
# b maps external molar density to packing fraction.
function _cache(T, x, p::Parameters)
    n = length(x)
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k -> sum(
        x[i] * p.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    s0, s1, s2, s3 = moments
    f1 = 1.0 - 1.0 / s0
    f2 = f1 * (1.0 - 2.0 / s0)
    ac = ntuple(i -> AC[i][1] + f1 * AC[i][2] + f2 * AC[i][3], 7)
    bc = ntuple(i -> BC[i][1] + f1 * BC[i][2] + f2 * BC[i][3], 7)
    order1 = zero(T + x[1])
    order2 = zero(T + x[1])
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2.0
        eij = (1.0 - p.kij[i, j]) *
            sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        order1 += weight * eij
        order2 += weight * eij^2
    end
    (
        mbar=s0, d=d, x=x, m=p.m,
        q=s2 / s3,
        h1=3.0 * s1 * s2 / (s0 * s3),
        h2=s2^3 / (s0 * s3^2),
        b=(PI / 6.0) * NUMBER_DENSITY_FACTOR * s3,
        number_per_eta=6.0 / (PI * s3),
        ac=ac, bc=bc, order1=order1, order2=order2
    )
end

function _polynomial(coefficients, eta)
    value = coefficients[7]
    for i in 6:-1:1
        value = value * eta + coefficients[i]
    end
    value
end

# a = Ares/(n R T). Density factors have been cancelled analytically
# in the hard-sphere term, so this expression is regular at eta = 0.
function _helmholtz(eta, c)
    w = 1.0 - eta
    ahs = c.h1 * eta / w + c.h2 * eta / w^2 +
        (c.h2 - 1.0) * log1p(-eta)
    ahc = c.mbar * ahs
    for i in eachindex(c.x)
        dq = c.d[i] * c.q
        gm1 = eta / w + 1.5 * dq * eta / w^2 +
            0.5 * (dq * eta)^2 / w^3
        ahc -= c.x[i] * (c.m[i] - 1.0) * log1p(gm1)
    end

    # Corrected reciprocal in Eq. A.11.
    c1 = inv(1.0 + c.mbar * (8.0 * eta - 2.0 * eta^2) / w^4 +
        (1.0 - c.mbar) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (w * (2.0 - eta))^2)
    i1 = _polynomial(c.ac, eta)
    i2 = _polynomial(c.bc, eta)
    number_density = eta * c.number_per_eta
    adisp = -2.0 * PI * number_density * i1 * c.order1 -
        PI * number_density * c.mbar * c1 * i2 * c.order2
    ahc + adisp
end

function _point(eta::Float64, c, T::Float64)
    a = _helmholtz(Jet(eta, 1.0, 0.0), c)
    z = 1.0 + eta * a.d
    factor = R * T / c.b
    (
        P=factor * eta * z,
        Z=z,
        a=a.v,
        dp=factor * (1.0 + 2.0 * eta * a.d + eta^2 * a.dd)
    )
end

function _spinodal(lo, hi, c, T)
    flo = _point(lo, c, T).dp
    for iteration in 1:60
        mid = (lo + hi) / 2.0
        fm = _point(mid, c, T).dp
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    (lo + hi) / 2.0
end

# Locate monotone pressure intervals first. This avoids skipping a
# narrow pressure-root pair just because both grid endpoints have P>Ptarget.
function _landscape(c, T)
    grid = sort!(unique!(vcat(
        collect(range(0.0, ETA_MAX; length=601)),
        10.0 .^ collect(range(-12.0, log10(0.02); length=64))
    )))
    stationary = Float64[]
    previous_eta = grid[1]
    previous_dp = _point(previous_eta, c, T).dp
    for eta in grid[2:end]
        dp = _point(eta, c, T).dp
        if isfinite(dp) && isfinite(previous_dp)
            if dp == 0.0
                push!(stationary, eta)
            elseif previous_dp != 0.0 && signbit(dp) != signbit(previous_dp)
                push!(stationary, _spinodal(previous_eta, eta, c, T))
            end
        end
        previous_eta = eta
        previous_dp = dp
    end
    bounds = Float64[0.0]
    for eta in sort!(stationary)
        if eta > bounds[end] + 1.0e-12 && eta < ETA_MAX
            push!(bounds, eta)
        end
    end
    push!(bounds, ETA_MAX)
    bounds
end

function _pressure_root(lo, hi, P, c, T)
    flo = _point(lo, c, T).P - P
    fhi = _point(hi, c, T).P - P
    eta = lo + (hi - lo) * (-flo / (fhi - flo))
    if !(lo < eta < hi)
        eta = (lo + hi) / 2.0
    end
    tolerance = 1.0e-8 + 2.0e-12 * P
    for iteration in 1:110
        pt = _point(eta, c, T)
        f = pt.P - P
        if isfinite(f) && abs(f) <= tolerance && eta > 0.0
            return eta
        end
        if !isfinite(f)
            return nothing
        end
        if signbit(f) == signbit(flo)
            lo = eta
            flo = f
        else
            hi = eta
            fhi = f
        end
        if hi - lo <= 4.0 * eps(max(abs(eta), 1.0e-6))
            candidates = (lo, eta, hi)
            errors = map(v -> abs(_point(v, c, T).P - P), candidates)
            best = candidates[argmin(errors)]
            return minimum(errors) <= 1.0e-6 + 1.0e-9 * P ? best : nothing
        end
        trial = eta - f / pt.dp
        if !isfinite(trial) || !(lo < trial < hi)
            trial = (lo + hi) / 2.0
        end
        eta = trial
    end
    nothing
end

function _roots(T, P, c, bounds=_landscape(c, T))
    candidates = Float64[]
    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        flo = _point(lo, c, T).P - P
        fhi = _point(hi, c, T).P - P
        isfinite(flo) && isfinite(fhi) || continue
        flo == 0.0 && lo > 0.0 && push!(candidates, lo)
        fhi == 0.0 && push!(candidates, hi)
        if signbit(flo) != signbit(fhi)
            root = _pressure_root(lo, hi, P, c, T)
            root === nothing || push!(candidates, root)
        end
    end
    result = Float64[]
    for eta in sort!(candidates)
        pt = _point(eta, c, T)
        if eta > 0.0 && pt.dp > 0.0 && pt.Z > 0.0 &&
            isfinite(pt.a) && abs(pt.P - P) <= 1.0e-5 + 1.0e-8 * P
            if isempty(result) ||
                abs(eta - result[end]) > 1.0e-10 * max(eta, 1.0e-6)
                push!(result, eta)
            end
        end
    end
    result
end

# For a binary mixture, the derivative along (dx1,dx2)=(1,-1)
# gives ax1-ax2. Applying A.33 yields the two chemical potentials
# without evaluating arbitrary off-simplex extensions numerically.
function _phase_data(T, eta, x, p, c)
    pt = _point(eta, c, T)
    rho = eta / c.b
    base = pt.a + pt.Z - 1.0 - log(pt.Z)
    if length(x) == 1
        lp = [base]
    else
        xd = [Jet(x[1], 1.0, 0.0), Jet(x[2], -1.0, 0.0)]
        cd = _cache(T, xd, p)
        derivative = _helmholtz(rho * cd.b, cd).d
        lp = [base + x[2] * derivative, base - x[1] * derivative]
    end
    (rho=rho, eta=eta, lnphi=lp, point=pt)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at fixed molar density.
Zero density is supported as an exact limiting state. Negative calculated
pressures and negative slopes are returned for specified unstable states;
`mechanically_stable` identifies the sign of the density derivative.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _cache(T, xx, p)
    eta = rho * c.b
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported packing bound"))
    pt = _point(eta, c, T)
    good = all(isfinite, (pt.P, pt.Z, pt.a, pt.dp))
    (
        P_Pa=pt.P, Z=pt.Z, Ares_J_mol=R * T * pt.a,
        converged=good,
        eta=eta,
        dP_drho=pt.dp * c.b,
        mechanically_stable=pt.dp > 0.0
    )
end

function _state_failure(n, message)
    (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, P_Pa=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), converged=false, message=message
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Vapor/liquid select the lowest/
highest mechanically stable density root. Stable minimizes homogeneous
molar Gibbs energy over the roots at the supplied composition.

`Sres_J_mol_K` is the residual entropy at the same T and density, matching
the supplied public reference. `Sres_TP_J_mol_K` additionally includes
R*log(Z), as in the paper's Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, p = _validate(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mw = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    requested = lowercase(String(phase))
    requested in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("unknown phase: $phase"))
    c = _cache(T, xx, p)
    roots = _roots(T, P, c)
    isempty(roots) && return _state_failure(
        length(xx), "No converged mechanically stable density root")
    if requested == "vapor"
        eta = first(roots)
    elseif requested == "liquid"
        eta = last(roots)
    else
        gibbs = map(roots) do value
            pt = _point(value, c, T)
            pt.a + pt.Z - 1.0 - log(pt.Z)
        end
        eta = roots[argmin(gibbs)]
    end
    state = _phase_data(T, eta, xx, p, c)
    pt = state.point
    ct = _cache(Jet(T, 1.0, 0.0), xx, p)
    aT = _helmholtz(state.rho * ct.b, ct).d
    A = R * T * pt.a
    H = R * T * (-T * aT + pt.Z - 1.0)
    Sv = R * (-T * aT - pt.a)
    Sp = Sv + R * log(pt.Z)
    G = R * T * (pt.a + pt.Z - 1.0 - log(pt.Z))
    good = all(isfinite, (state.rho, pt.Z, A, H, Sv, Sp, G)) &&
        all(isfinite, state.lnphi)
    (
        rho_mol_m3=state.rho,
        rho_kg_m3=state.rho * sum(xx .* mw) * 1.0e-3,
        Z=pt.Z, P_Pa=pt.P,
        Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=Sv, Sres_TP_J_mol_K=Sp,
        Gres_J_mol=G, lnphi=state.lnphi,
        eta=eta, converged=good,
        pressure_residual=(pt.P - P) / P,
        density_root_count=length(roots),
        message=good ? "converged" : "Nonfinite thermodynamic result"
    )
end

_logadd(a, b) = max(a, b) + log1p(exp(-abs(a - b)))

function _binary_composition(v)
    if v >= 0.0
        w = exp(-v)
        [1.0 / (1.0 + w), w / (1.0 + w)]
    else
        w = exp(v)
        [w / (1.0 + w), 1.0 / (1.0 + w)]
    end
end

_norm(r) = max(abs(r[1]), abs(r[2]))

# Root selection is repeated at every iterate. It does not retain stale
# liquid/vapor pressures or derivatives from a previous density iterate.
function _bubble_eval(u, v, T, x, p, cl, liquid_bounds)
    isfinite(u) && isfinite(v) && abs(u) < 700.0 && abs(v) < 700.0 ||
        return nothing
    P = exp(u)
    y = _binary_composition(v)
    all(value -> value > 0.0, y) || return nothing
    rl = _roots(T, P, cl, liquid_bounds)
    isempty(rl) && return nothing
    cv = _cache(T, y, p)
    rv = _roots(T, P, cv)
    isempty(rv) && return nothing
    el, ev = last(rl), first(rv)
    rhol, rhov = el / cl.b, ev / cv.b
    rhol > rhov * (1.0 + 1.0e-5) || return nothing
    liquid = _phase_data(T, el, x, p, cl)
    vapor = _phase_data(T, ev, y, p, cv)
    r = [
        log(x[i]) + liquid.lnphi[i] - log(y[i]) - vapor.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, r) || return nothing
    (P=P, y=y, L=liquid, V=vapor, r=r)
end

function _jacobian_column(u, v, axis, current, T, x, p, cl, bounds)
    h = 1.0e-4
    du = axis == 1 ? h : 0.0
    dv = axis == 2 ? h : 0.0
    plus = _bubble_eval(u + du, v + dv, T, x, p, cl, bounds)
    minus = _bubble_eval(u - du, v - dv, T, x, p, cl, bounds)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                (plus.r[2] - minus.r[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.r[1] - current.r[1]) / h,
                (plus.r[2] - current.r[2]) / h)
    elseif minus !== nothing
        return ((current.r[1] - minus.r[1]) / h,
                (current.r[2] - minus.r[2]) / h)
    end
    nothing
end

function _bubble_step(u, v, du, dv, current, T, x, p, cl, bounds)
    isfinite(du) && isfinite(dv) || return nothing
    scale = max(1.0, abs(du) / 1.25, abs(dv) / 3.0)
    du /= scale
    dv /= scale
    oldnorm = _norm(current.r)
    lambda = 1.0
    for trial in 1:18
        unew, vnew = u + lambda * du, v + lambda * dv
        candidate = _bubble_eval(unew, vnew, T, x, p, cl, bounds)
        if candidate !== nothing &&
            _norm(candidate.r) < oldnorm * (1.0 - 1.0e-4 * lambda)
            return (u=unew, v=vnew, state=candidate)
        end
        lambda *= 0.5
    end
    nothing
end

function _bubble_newton(u, v, T, x, p, cl, bounds)
    current = _bubble_eval(u, v, T, x, p, cl, bounds)
    current === nothing && return nothing
    for iteration in 1:70
        if _norm(current.r) < 2.0e-9
            # Reject collapse onto the ubiquitous homogeneous solution.
            current.L.rho > current.V.rho * 1.001 || return nothing
            return current
        end
        jp = _jacobian_column(u, v, 1, current, T, x, p, cl, bounds)
        jy = _jacobian_column(u, v, 2, current, T, x, p, cl, bounds)
        step = nothing
        if jp !== nothing && jy !== nothing
            a, c = jp
            b, d = jy
            determinant = a * d - b * c
            if isfinite(determinant) &&
                abs(determinant) > 1.0e-13 * max(1.0, abs(a*d), abs(b*c))
                du = (-d * current.r[1] + b * current.r[2]) / determinant
                dv = (c * current.r[1] - a * current.r[2]) / determinant
                step = _bubble_step(
                    u, v, du, dv, current, T, x, p, cl, bounds)
            end
        end
        if step === nothing
            # Damped fugacity-ratio substitution is an independent fallback
            # direction when a Newton Jacobian is poorly conditioned.
            q1 = log(current.y[1]) + current.r[1]
            q2 = log(current.y[2]) + current.r[2]
            du = _logadd(q1, q2)
            dv = q1 - q2 - v
            step = _bubble_step(
                u, v, du, dv, current, T, x, p, cl, bounds)
        end
        step === nothing && return nothing
        u, v, current = step.u, step.v, step.state
    end
    nothing
end

function _bubble_result(state)
    (
        P_Pa=state.P,
        y_vapor=copy(state.y),
        rho_liquid_mol_m3=state.L.rho,
        rho_vapor_mol_m3=state.V.rho,
        converged=true,
        lnphi_liquid=copy(state.L.lnphi),
        lnphi_vapor=copy(state.V.lnphi),
        fugacity_log_residual=copy(state.r),
        pressure_residual_liquid=(state.L.point.P - state.P) / state.P,
        pressure_residual_vapor=(state.V.point.P - state.P) / state.P,
        message="converged"
    )
end

function _bubble_failure()
    (
        P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false,
        message="No separated vapor-liquid bubble solution converged"
    )
end

function _saturation_eval(P, T, x, p, c, bounds, active)
    roots = _roots(T, P, c, bounds)
    length(roots) >= 2 || return nothing
    liquid = _phase_data(T, last(roots), x, p, c)
    vapor = _phase_data(T, first(roots), x, p, c)
    liquid.rho > vapor.rho * 1.001 || return nothing
    residual = liquid.lnphi[active] - vapor.lnphi[active]
    (P=P, y=copy(x), L=liquid, V=vapor,
        r=[residual, residual])
end

# Pure endpoints of the binary interface.
function _saturation(T, x, p, c, bounds)
    length(bounds) >= 4 || return nothing
    active = argmax(x)
    pmax = _point(bounds[2], c, T).P
    pmin = _point(bounds[end - 1], c, T).P
    pmax > 0.0 || return nothing
    low = max(pmax * 1.0e-10, pmin + 1.0e-8 * max(1.0, pmax))
    high = pmax * (1.0 - 1.0e-8)
    0.0 < low < high || return nothing
    left = _saturation_eval(low, T, x, p, c, bounds, active)
    right = _saturation_eval(high, T, x, p, c, bounds, active)
    left !== nothing && right !== nothing || return nothing
    signbit(left.r[1]) != signbit(right.r[1]) || return nothing
    ul, uh = log(low), log(high)
    for iteration in 1:100
        um = (ul + uh) / 2.0
        state = _saturation_eval(exp(um), T, x, p, c, bounds, active)
        state === nothing && return nothing
        abs(state.r[1]) < 2.0e-9 && return state
        if signbit(state.r[1]) == signbit(left.r[1])
            ul = um
            left = state
        else
            uh = um
        end
    end
    nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point. Solves equality of component fugacities
and both phase pressures, with normalized vapor composition. The solver
uses parameter-derived initial estimates and multiple starts. Failure,
including a collapsed homogeneous solution, returns `converged=false`.
Pure endpoints x=[1,0] and x=[0,1] are supported.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, p = _validate(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    cl = _cache(T, x, p)
    bounds = _landscape(cl, T)
    if any(iszero, x)
        state = _saturation(T, x, p, cl, bounds)
        return state === nothing ? _bubble_failure() : _bubble_result(state)
    end

    scale = R * T / cl.b
    seeds = Tuple{Float64,Float64}[]

    # Low-pressure liquid fugacities supply an ideal-vapor first estimate.
    probe = max(1.0e-3, scale * 1.0e-8)
    liquid_roots = _roots(T, probe, cl, bounds)
    if !isempty(liquid_roots) && last(liquid_roots) > 0.08
        liquid = _phase_data(T, last(liquid_roots), x, p, cl)
        f1 = log(x[1]) + log(probe) + liquid.lnphi[1]
        f2 = log(x[2]) + log(probe) + liquid.lnphi[2]
        estimate = _logadd(f1, f2)
        for multiplier in (1.0, 0.5, 2.0)
            push!(seeds, (estimate + log(multiplier), f1 - f2))
        end
    end

    # Dense-state estimates also cover compositions whose isotherm lacks
    # a low-pressure liquid root.
    added = 0
    for eta in (0.18, 0.25, 0.32, 0.40, 0.48, 0.56)
        pt = _point(eta, cl, T)
        if pt.P > 0.0 && pt.dp > 0.0 && isfinite(pt.P)
            liquid = _phase_data(T, eta, x, p, cl)
            f1 = log(x[1]) + log(pt.P) + liquid.lnphi[1]
            f2 = log(x[2]) + log(pt.P) + liquid.lnphi[2]
            push!(seeds, (_logadd(f1, f2), f1 - f2))
            added += 1
            added >= 3 && break
        end
    end

    # Generic starts depend only on the supplied molecular parameters.
    direction = p.m[1] * p.epsilon[1] <= p.m[2] * p.epsilon[2] ? 1.0 : -1.0
    for fraction in (0.002, 0.01, 0.04, 0.10, 0.25)
        for v in (direction * 2.2, direction * 4.6,
                  -direction * 2.2, -direction * 4.6)
            push!(seeds, (log(scale * fraction), v))
        end
    end

    for (u, v) in seeds
        isfinite(u) && isfinite(v) || continue
        state = _bubble_newton(u, v, T, x, p, cl, bounds)
        state === nothing || return _bubble_result(state)
    end
    _bubble_failure()
end

end