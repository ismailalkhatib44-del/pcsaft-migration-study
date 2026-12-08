module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1e-30
const MAX_ETA = pi / (3 * sqrt(2.0)) - 1e-10

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, err::ConvergenceError) = print(io, err.message)

# Universal dispersion constants. The full precision supplied in PERTPAR
# is retained, including its multipliers for the second-order coefficients.
const A0 = (0.91056314451539, 0.63612814494991, 2.68613478913903,
    -26.5473624914884, 97.7592087835073, -159.591540865600,
    91.2977740839123)
const A1 = (-0.30840169182720, 0.18605311591713, -2.50300472586548,
    21.4197936296668, -65.2558853303492, 83.3186804808856,
    -33.7469229297323)
const A2 = (-0.09061483509767, 0.45278428063920, 0.59627007280101,
    -1.72418291311787, -4.13021125311661, 13.7766318697211,
    -8.67284703679646)
const B0 = (0.72409469413165, 2 * 1.11913959304690,
    3 * (-1.33419498282114), 4 * (-5.25089420371162),
    5 * 5.37112827253230, 6 * 34.4252230677698,
    7 * (-50.8003365888685))
const B1 = (-0.57554980753450, 2 * 0.34975477607218,
    3 * 1.29752244631769, 4 * (-4.30386791194303),
    5 * 38.5344528930499, 6 * (-26.9710769414608),
    7 * (-23.6010990650801))
const B2 = (0.09768831158356, 2 * (-0.12787874908050),
    3 * (-3.05195205099107), 4 * 5.16051899359931,
    5 * (-7.76088601041257), 6 * 15.6044623461691,
    7 * (-4.23812936930675))

# Small internal differentiation types; no external AD dependency.
# _D2 carries first and second derivatives in packing fraction.
struct _D2
    v::Float64
    d::Float64
    dd::Float64
end
Base.:+(a::_D2, b::_D2) = _D2(a.v + b.v, a.d + b.d, a.dd + b.dd)
Base.:+(a::_D2, b::Real) = _D2(a.v + Float64(b), a.d, a.dd)
Base.:+(a::Real, b::_D2) = b + a
Base.:-(a::_D2) = _D2(-a.v, -a.d, -a.dd)
Base.:-(a::_D2, b::_D2) = a + (-b)
Base.:-(a::_D2, b::Real) = a + (-b)
Base.:-(a::Real, b::_D2) = a + (-b)
Base.:*(a::_D2, b::_D2) = _D2(a.v * b.v,
    a.d * b.v + a.v * b.d,
    a.dd * b.v + 2 * a.d * b.d + a.v * b.dd)
Base.:*(a::_D2, b::Real) = _D2(a.v * b, a.d * b, a.dd * b)
Base.:*(a::Real, b::_D2) = b * a
Base.inv(a::_D2) = _D2(inv(a.v), -a.d / a.v^2,
    2 * a.d^2 / a.v^3 - a.dd / a.v^2)
Base.:/(a::_D2, b::_D2) = a * inv(b)
Base.:/(a::_D2, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_D2) = a * inv(b)
function Base.:^(a::_D2, n::Integer)
    n == 0 && return _D2(1.0, 0.0, 0.0)
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    _D2(a.v^n, n * a.v^(n - 1) * a.d,
        n * a.v^(n - 1) * a.dd +
        n * (n - 1) * a.v^(n - 2) * a.d^2)
end
Base.log(a::_D2) = _D2(log(a.v), a.d / a.v,
    a.dd / a.v - (a.d / a.v)^2)
Base.log1p(a::_D2) = _D2(log1p(a.v), a.d / (1 + a.v),
    a.dd / (1 + a.v) - (a.d / (1 + a.v))^2)
function Base.exp(a::_D2)
    v = exp(a.v)
    _D2(v, v * a.d, v * (a.dd + a.d^2))
end

# _D1 differentiates temperature and independent mole fractions.
struct _D1
    v::Float64
    d::Vector{Float64}
end
function _variable(v::Float64, n::Int, k::Int)
    d = zeros(n)
    d[k] = 1.0
    _D1(v, d)
end
Base.:+(a::_D1, b::_D1) = _D1(a.v + b.v, a.d .+ b.d)
Base.:+(a::_D1, b::Real) = _D1(a.v + Float64(b), a.d)
Base.:+(a::Real, b::_D1) = b + a
Base.:-(a::_D1) = _D1(-a.v, -a.d)
Base.:-(a::_D1, b::_D1) = a + (-b)
Base.:-(a::_D1, b::Real) = a + (-b)
Base.:-(a::Real, b::_D1) = a + (-b)
Base.:*(a::_D1, b::_D1) = _D1(a.v * b.v,
    b.v .* a.d .+ a.v .* b.d)
Base.:*(a::_D1, b::Real) = _D1(a.v * b, Float64(b) .* a.d)
Base.:*(a::Real, b::_D1) = b * a
Base.inv(a::_D1) = _D1(inv(a.v), (-1 / a.v^2) .* a.d)
Base.:/(a::_D1, b::_D1) = a * inv(b)
Base.:/(a::_D1, b::Real) = a * inv(Float64(b))
Base.:/(a::Real, b::_D1) = a * inv(b)
function Base.:^(a::_D1, n::Integer)
    n == 0 && return _D1(1.0, zeros(length(a.d)))
    n == 1 && return a
    n < 0 && return inv(a)^(-n)
    _D1(a.v^n, (n * a.v^(n - 1)) .* a.d)
end
Base.log(a::_D1) = _D1(log(a.v), a.d ./ a.v)
Base.log1p(a::_D1) = _D1(log1p(a.v), a.d ./ (1 + a.v))
function Base.exp(a::_D1)
    v = exp(a.v)
    _D1(v, v .* a.d)
end

function _finite_number(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) || throw(ArgumentError("$label must be finite"))
    v
end
function _positive(value, label)
    v = _finite_number(value, label)
    v > 0 || throw(ArgumentError("$label must be positive"))
    v
end
function _vector(values, label)
    values isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    [_finite_number(v, label) for v in values]
end

function _inputs(T, x, m, sigma, epsilon, kij; masses=nothing)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(v -> v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$label has the wrong length"))
        all(z -> z > 0, v) ||
            throw(ArgumentError("$label values must be positive"))
    end
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kk = [_finite_number(kij[i, j], "kij") for i in 1:n, j in 1:n]
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <=
                1e-12 * max(1.0, abs(kk[i, j]), abs(kk[j, i])) ||
                throw(ArgumentError("kij must be symmetric"))
            a = 0.5 * kk[i, j] + 0.5 * kk[j, i]
            kk[i, j] = a
            kk[j, i] = a
        end
    end
    mass = if masses === nothing
        nothing
    else
        vv = _vector(masses, "molar_mass_g_mol")
        length(vv) == n ||
            throw(ArgumentError("molar masses have the wrong length"))
        all(z -> z > 0, vv) ||
            throw(ArgumentError("molar masses must be positive"))
        vv
    end
    t, xx, (m=mm, sigma=ss, epsilon=ee, kij=kk, mass=mass)
end

function _moment(power, x, m, d)
    v = x[1] * m[1] * d[1]^power
    for i in 2:length(x)
        v += x[i] * m[i] * d[i]^power
    end
    v
end

# This function intentionally does not normalize x: the chemical potential
# requires unconstrained composition derivatives (Appendix A.33).
function _context(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T))
        for i in 1:n]
    mbar = _moment(0, x, p.m, d)
    c = ntuple(j -> (pi / 6) * _moment(j - 1, x, p.m, d), 4)
    f1 = 1 - 1 / mbar
    f2 = f1 * (1 - 2 / mbar)
    a = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    b = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = 0.5 * (p.sigma[i] + p.sigma[j])
        eij = sqrt(p.epsilon[i]) * sqrt(p.epsilon[j]) * (1 - p.kij[i, j])
        eT = eij / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        order1 += w * eT
        order2 += w * eT^2
    end
    (x=x, m=p.m, d=d, mbar=mbar, c=c, a=a, b=b,
        order1=order1, order2=order2)
end

# Reduced residual Helmholtz energy Ares/(N k T).
# Factoring zeta_n = rho_A*c_n avoids divisions by rho_A and gives
# a regular, differentiable zero-density limit.
function _ares(rho_A, c)
    c0, c1, c2, c3 = c.c
    eta = rho_A * c3
    q = 1 - eta
    hs = 3 * rho_A * c1 * c2 / (c0 * q) +
        rho_A * c2^3 / (c0 * c3 * q^2) +
        (c2^3 / (c0 * c3^2) - 1) * log1p(-eta)
    hc = c.mbar * hs
    for i in eachindex(c.x)
        w = 0.5 * c.d[i] * rho_A * c2
        gminus = eta / q + 3 * w / q^2 + 2 * w^2 / q^3
        hc += c.x[i] * (1 - c.m[i]) * log1p(gminus)
    end
    I1 = c.a[7]
    I2 = c.b[7]
    for i in 6:-1:1
        I1 = I1 * eta + c.a[i]
        I2 = I2 * eta + c.b[i]
    end
    # Corrected A.11: the entire denominator is inverted.
    C1 = inv(1 + c.mbar * (8 * eta - 2 * eta^2) / q^4 +
        (1 - c.mbar) *
        (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q * (2 - eta))^2)
    disp = -2 * pi * rho_A * I1 * c.order1 -
        pi * rho_A * c.mbar * C1 * I2 * c.order2
    hc + disp
end

function _point(T, eta::Float64, c)
    a = _ares(_D2(eta, 1.0, 0.0) / c.c[4], c)
    density_scale = inv(c.c[4] * NUMBER_DENSITY_FACTOR)
    rho = eta * density_scale
    Z = 1 + eta * a.d
    P = R * T * rho * Z
    dp = R * T * density_scale *
        (1 + 2 * eta * a.d + eta^2 * a.dd)
    all(isfinite, (a.v, Z, P, dp)) ||
        throw(ConvergenceError("nonfinite EOS evaluation"))
    (P=P, Z=Z, a=a.v, rho=rho, dp=dp,
        dP_drho=dp / density_scale)
end

struct _Interval
    lo::Float64
    hi::Float64
    p_lo::Float64
    p_hi::Float64
end

function _spinodal(T, c, lo, hi, dlo)
    for _ in 1:90
        mid = 0.5 * (lo + hi)
        dm = _point(T, mid, c).dp
        if dm == 0 || hi - lo <=
                4 * eps(Float64) * max(abs(lo), abs(hi), 1e-8)
            return mid
        end
        if signbit(dm) == signbit(dlo)
            lo = mid
            dlo = dm
        else
            hi = mid
        end
    end
    0.5 * (lo + hi)
end

# Partition the density domain at extrema of pressure, then solve only
# on mechanically stable intervals. Logarithmic nodes cover dilute and
# long-chain systems; uniform nodes cover liquid packing fractions.
function _intervals(T, c)
    grid = sort!(unique(vcat(
        [MAX_ETA * i / 768 for i in 0:768],
        [10.0^(-14 + 13 * i / 180) for i in 0:180])))
    spin = Float64[]
    oldeta = grid[1]
    olddp = _point(T, oldeta, c).dp
    for eta in grid[2:end]
        dp = _point(T, eta, c).dp
        if dp == 0
            push!(spin, eta)
        elseif signbit(dp) != signbit(olddp)
            push!(spin, _spinodal(T, c, oldeta, eta, olddp))
        end
        oldeta, olddp = eta, dp
    end
    edges = Float64[0.0]
    for eta in sort!(spin)
        if eta > edges[end] + 1e-13 && eta < MAX_ETA - 1e-13
            push!(edges, eta)
        end
    end
    push!(edges, MAX_ETA)
    intervals = _Interval[]
    for i in 1:(length(edges) - 1)
        lo, hi = edges[i], edges[i + 1]
        if _point(T, 0.5 * (lo + hi), c).dp > 0
            pl = _point(T, lo, c).P
            ph = _point(T, hi, c).P
            ph > pl && push!(intervals, _Interval(lo, hi, pl, ph))
        end
    end
    isempty(intervals) &&
        throw(ConvergenceError("no mechanically stable density interval found"))
    intervals
end

function _solve_pressure(T, P, c, interval)
    lo, hi = interval.lo, interval.hi
    scale = R * T / (c.c[4] * NUMBER_DENSITY_FACTOR)
    eta = P / scale
    if !(lo < eta < hi)
        eta = 0.5 * (lo + hi)
    end
    tol = max(2e-12 * P, 1e-12)
    for _ in 1:140
        pt = _point(T, eta, c)
        f = pt.P - P
        abs(f) <= tol && return eta
        if f > 0
            hi = eta
        else
            lo = eta
        end
        if hi - lo <= 8 * eps(Float64) * max(hi, 1e-12)
            mid = 0.5 * (lo + hi)
            abs(_point(T, mid, c).P - P) <= max(tol, 1e-9 * P) &&
                return mid
            break
        end
        trial = eta - f / pt.dp
        width = hi - lo
        eta = if isfinite(trial) && lo + 0.02 * width < trial < hi - 0.02 * width
            trial
        else
            0.5 * (lo + hi)
        end
    end
    throw(ConvergenceError("bracketed density iteration did not converge"))
end

function _roots(T, P, c, intervals)
    roots = Float64[]
    for interval in intervals
        if interval.p_lo <= P <= interval.p_hi
            eta = _solve_pressure(T, P, c, interval)
            if isempty(roots) ||
                    abs(eta - roots[end]) > 1e-10 * max(1e-6, abs(eta))
                push!(roots, eta)
            end
        end
    end
    isempty(roots) && throw(ConvergenceError(
        "no stable density root at the requested pressure within the packing limit"))
    roots
end

function _properties(T, eta, x, p, c, phase, nroots)
    pt = _point(T, eta, c)
    pt.Z > 0 || throw(ConvergenceError("nonpositive compressibility factor"))
    n = length(x)
    td = _variable(T, n + 1, 1)
    xd = [_variable(x[i], n + 1, i + 1) for i in 1:n]
    ac = _context(td, xd, p)
    a = _ares(pt.rho * NUMBER_DENSITY_FACTOR, ac)
    aT = a.d[1]
    ax = a.d[2:end]
    weighted = sum(x .* ax)
    logZ = log(pt.Z)
    lnphi = [a.v + pt.Z - 1 + ax[i] - weighted - logZ for i in 1:n]
    A = R * T * a.v
    H = R * T * (-T * aT + pt.Z - 1)
    # The supplied reference entropy uses the ideal gas at the same T
    # and density: Sres = -(d Ares/d T)_rho,x. Appendix A.47 converts
    # this to the same-T,P departure by adding R*log(Z).
    S = R * (-T * aT - a.v)
    S_TP = S + R * logZ
    G = R * T * (a.v + pt.Z - 1 - logZ)
    all(isfinite, (A, H, S, S_TP, G)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite thermodynamic properties"))
    mass_density = pt.rho * sum(x .* p.mass) / 1000
    (rho_mol_m3=pt.rho, mass_density_kg_m3=mass_density,
        P_Pa=pt.P, Z=pt.Z, Ares_J_mol=A, Hres_J_mol=H,
        Sres_J_mol_K=S, Sres_TP_J_mol_K=S_TP, Gres_J_mol=G, lnphi=lnphi,
        eta=eta, dP_drho=pt.dP_drho, converged=true,
        phase=phase, density_root_count=nroots)
end

function _state(T, P, x, p, phase; context=nothing, intervals=nothing)
    c = context === nothing ? _context(T, x, p) : context
    ints = intervals === nothing ? _intervals(T, c) : intervals
    roots = _roots(T, P, c, ints)
    eta = if phase == "vapor"
        first(roots)
    elseif phase == "liquid"
        last(roots)
    else
        values = map(roots) do e
            pt = _point(T, e, c)
            pt.Z > 0 ? pt.a + pt.Z - 1 - log(pt.Z) : Inf
        end
        roots[argmin(values)]
    end
    _properties(T, eta, x, p, c, phase, length(roots))
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Evaluate a homogeneous non-associating PC-SAFT state. `phase` is
"stable", "vapor", or "liquid". Mechanical density branches are selected
by Gibbs energy, lowest density, or highest density respectively.
`Sres_J_mol_K` is relative to the ideal gas at the same T and density;
`Sres_TP_J_mol_K` is relative to the ideal gas at the same T and pressure.
Unsuccessful density calculations throw `ConvergenceError`.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol)
    P = _positive(P_Pa, "pressure")
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    _state(T, P, xx, p, ph)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the EOS at fixed molar density, including mechanically unstable
states. Zero density returns the ideal-gas limit. Packing fractions at
or above the close-packing bound are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho = _finite_number(rho_mol_m3, "molar density")
    rho >= 0 || throw(ArgumentError("molar density must be nonnegative"))
    c = _context(T, xx, p)
    eta = rho * NUMBER_DENSITY_FACTOR * c.c[4]
    0 <= eta < MAX_ETA ||
        throw(DomainError(eta, "packing fraction exceeds the physical density domain"))
    pt = _point(T, eta, c)
    (P_Pa=pt.P, Z=pt.Z, Ares_J_mol=R * T * pt.a,
        dP_drho=pt.dP_drho, eta=eta,
        mechanically_stable=pt.dp > 0, converged=true)
end

_logsum(a, b) = max(a, b) + log(exp(a - max(a, b)) + exp(b - max(a, b)))

function _vapor_composition(u)
    if u >= 0
        q = exp(-u)
        [1 / (1 + q), q / (1 + q)]
    else
        q = exp(u)
        [q / (1 + q), 1 / (1 + q)]
    end
end

function _bubble_failure(n, reason)
    (P_Pa=NaN, y_vapor=fill(NaN, n), rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN, converged=false, reason=reason)
end

# The congruent saturation calculation is exact for a pure fluid and
# also supplies a useful initial pressure for a binary mixture.
function _sat_gap(T, P, c, ints)
    try
        rr = _roots(T, P, c, ints)
        length(rr) >= 2 || return nothing
        last(rr) - first(rr) > 1e-8 || return nothing
        v = _point(T, first(rr), c)
        l = _point(T, last(rr), c)
        min(v.Z, l.Z) > 0 || return nothing
        gap = (l.a + l.Z - 1 - log(l.Z)) -
            (v.a + v.Z - 1 - log(v.Z))
        (gap=gap, roots=rr)
    catch err
        err isa ConvergenceError || rethrow()
        nothing
    end
end

function _saturation_pressure(T, c, ints)
    length(ints) >= 2 || return nothing
    lower = max(0.0, ints[1].p_lo, ints[end].p_lo)
    upper = min(ints[1].p_hi, ints[end].p_hi)
    upper > lower && upper > 0 || return nothing
    margin = max((upper - lower) * 1e-9, 16 * eps(Float64) * upper)
    plo = lower > 0 ? lower + margin : max(upper * 1e-14, 1e-12)
    phi = upper - margin
    phi > plo || return nothing
    previous = nothing
    for j in 0:112
        lp = log(plo) + (log(phi) - log(plo)) * j / 112
        value = _sat_gap(T, exp(lp), c, ints)
        value === nothing && continue
        abs(value.gap) < 1e-10 && return exp(lp)
        if previous !== nothing && signbit(value.gap) != signbit(previous.gap)
            lo, hi = previous.lp, lp
            flo = previous.gap
            for _ in 1:80
                mid = 0.5 * (lo + hi)
                v = _sat_gap(T, exp(mid), c, ints)
                v === nothing && return nothing
                abs(v.gap) < 1e-10 && return exp(mid)
                if signbit(v.gap) == signbit(flo)
                    lo, flo = mid, v.gap
                else
                    hi = mid
                end
            end
            mid = 0.5 * (lo + hi)
            v = _sat_gap(T, exp(mid), c, ints)
            v !== nothing && abs(v.gap) < 1e-8 && return exp(mid)
            return nothing
        end
        previous = (lp=lp, gap=value.gap)
    end
    nothing
end

function _bubble_trial(T, x, p, cl, il, logp, u)
    isfinite(logp) && isfinite(u) && -700 < logp < 700 && abs(u) < 700 ||
        return nothing
    P = exp(logp)
    y = _vapor_composition(u)
    min(y...) > 0 || return nothing
    try
        liquid = _state(T, P, x, p, "liquid"; context=cl, intervals=il)
        vapor = _state(T, P, y, p, "vapor")
        r = ntuple(i -> log(x[i]) + liquid.lnphi[i] -
            log(y[i]) - vapor.lnphi[i], 2)
        all(isfinite, r) || return nothing
        (r=r, l=liquid, v=vapor, y=y, logp=logp, u=u)
    catch err
        (err isa ConvergenceError || err isa DomainError ||
            err isa OverflowError) || rethrow()
        nothing
    end
end

_norm(ev) = max(abs(ev.r[1]), abs(ev.r[2]))
_separated(ev) = ev.l.eta > ev.v.eta + max(1e-8, 1e-6 * ev.l.eta)

function _bubble_solution(ev, iterations)
    (P_Pa=exp(ev.logp), y_vapor=copy(ev.y),
        rho_liquid_mol_m3=ev.l.rho_mol_m3,
        rho_vapor_mol_m3=ev.v.rho_mol_m3,
        liquid_lnphi=copy(ev.l.lnphi), vapor_lnphi=copy(ev.v.lnphi),
        log_fugacity_residual=collect(ev.r),
        converged=true, iterations=iterations)
end

function _column(ev, plus, minus, h)
    if plus !== nothing && minus !== nothing
        ntuple(i -> (plus.r[i] - minus.r[i]) / (2 * h), 2)
    elseif plus !== nothing
        ntuple(i -> (plus.r[i] - ev.r[i]) / h, 2)
    elseif minus !== nothing
        ntuple(i -> (ev.r[i] - minus.r[i]) / h, 2)
    else
        nothing
    end
end

function _newton_bubble(T, x, p, cl, il, logp, u)
    ev = _bubble_trial(T, x, p, cl, il, logp, u)
    ev === nothing && return nothing
    for iteration in 1:80
        norm0 = _norm(ev)
        if norm0 < 2e-8
            return _separated(ev) ? _bubble_solution(ev, iteration) : nothing
        end
        h = 2e-4
        jp = _column(ev,
            _bubble_trial(T, x, p, cl, il, ev.logp + h, ev.u),
            _bubble_trial(T, x, p, cl, il, ev.logp - h, ev.u), h)
        jy = _column(ev,
            _bubble_trial(T, x, p, cl, il, ev.logp, ev.u + h),
            _bubble_trial(T, x, p, cl, il, ev.logp, ev.u - h), h)
        accepted = nothing
        if jp !== nothing && jy !== nothing
            a, c = jp
            b, d = jy
            det = a * d - b * c
            if all(isfinite, (a, b, c, d, det)) &&
                    abs(det) > 1e-12 * max(1.0, abs(a * d), abs(b * c))
                dl = (-d * ev.r[1] + b * ev.r[2]) / det
                du = (c * ev.r[1] - a * ev.r[2]) / det
                scale = max(1.0, abs(dl) / 1.5, abs(du) / 3.0)
                dl /= scale
                du /= scale
                alpha = 1.0
                for _ in 1:18
                    candidate = _bubble_trial(T, x, p, cl, il,
                        ev.logp + alpha * dl, ev.u + alpha * du)
                    if candidate !== nothing &&
                            (!_separated(ev) || _separated(candidate)) &&
                            _norm(candidate) < norm0 * (1 - 1e-4 * alpha)
                        accepted = candidate
                        break
                    end
                    alpha *= 0.5
                end
            end
        end
        # Damped fugacity-based substitution if Newton is singular or
        # its trial crosses a density-branch boundary.
        if accepted === nothing
            dl = _logsum(log(ev.y[1]) + ev.r[1], log(ev.y[2]) + ev.r[2])
            du = ev.r[1] - ev.r[2]
            dl = clamp(dl, -1.5, 1.5)
            du = clamp(du, -3.0, 3.0)
            for alpha in (0.5, 0.25, 0.125, 0.0625)
                candidate = _bubble_trial(T, x, p, cl, il,
                    ev.logp + alpha * dl, ev.u + alpha * du)
                if candidate !== nothing &&
                        (!_separated(ev) || _separated(candidate)) &&
                        _norm(candidate) < norm0
                    accepted = candidate
                    break
                end
            end
        end
        accepted === nothing && return nothing
        ev = accepted
    end
    nothing
end

function _fixed_vapor(T, x, p, cl, il, logp, u)
    for _ in 1:70
        ev = _bubble_trial(T, x, p, cl, il, logp, u)
        ev === nothing && return nothing
        diff = ev.r[1] - ev.r[2]
        if abs(diff) < 2e-9
            _separated(ev) || return nothing
            gap = _logsum(log(ev.y[1]) + ev.r[1],
                log(ev.y[2]) + ev.r[2])
            return (ev=ev, gap=gap)
        end
        u += clamp(0.6 * diff, -2.0, 2.0)
    end
    nothing
end

# Fallback continuation: equilibrate vapor composition at each pressure,
# bracket the remaining scalar normalization condition, then bisect.
function _scan_bubble(T, x, p, cl, il, logp0, u0)
    previous = nothing
    u = u0
    for j in 0:36
        lp = logp0 - 6 + j / 3
        f = _fixed_vapor(T, x, p, cl, il, lp, u)
        f === nothing && continue
        u = f.ev.u
        _norm(f.ev) < 2e-8 && return _bubble_solution(f.ev, j + 1)
        if previous !== nothing && signbit(f.gap) != signbit(previous.gap)
            left, right = previous, f
            for iteration in 1:70
                mid = 0.5 * (left.ev.logp + right.ev.logp)
                umid = 0.5 * (left.ev.u + right.ev.u)
                fm = _fixed_vapor(T, x, p, cl, il, mid, umid)
                fm === nothing && break
                _norm(fm.ev) < 2e-8 &&
                    return _bubble_solution(fm.ev, iteration)
                if signbit(fm.gap) == signbit(left.gap)
                    left = fm
                else
                    right = fm
                end
            end
        end
        previous = f
    end
    nothing
end

function _bubble_impl(T, x, p)
    n = length(x)
    cl = _context(T, x, p)
    il = _intervals(T, cl)
    psat = _saturation_pressure(T, cl, il)
    if n == 1 || min(x...) == 0
        psat === nothing &&
            return _bubble_failure(n, "no distinct pure-fluid saturation branches at this temperature")
        liquid = _state(T, psat, x, p, "liquid"; context=cl, intervals=il)
        vapor = _state(T, psat, x, p, "vapor"; context=cl, intervals=il)
        active = findall(v -> v > 0, x)
        residual = [liquid.lnphi[i] - vapor.lnphi[i] for i in active]
        maximum(abs.(residual)) < 2e-8 ||
            return _bubble_failure(n, "pure-fluid fugacity equality did not converge")
        return (P_Pa=psat, y_vapor=copy(x),
            rho_liquid_mol_m3=liquid.rho_mol_m3,
            rho_vapor_mol_m3=vapor.rho_mol_m3,
            liquid_lnphi=copy(liquid.lnphi),
            vapor_lnphi=copy(vapor.lnphi),
            log_fugacity_residual=residual, converged=true, iterations=0)
    end
    dense_interval = il[end]
    lower = max(0.0, dense_interval.p_lo)
    upper = dense_interval.p_hi
    upper > lower ||
        return _bubble_failure(n, "no accessible liquid density interval")
    anchor = lower + max(100.0, 0.02 * abs(lower))
    anchor = min(anchor, lower + 0.25 * (upper - lower))
    liquid = _state(T, anchor, x, p, "liquid"; context=cl, intervals=il)
    lf1 = log(anchor) + log(x[1]) + liquid.lnphi[1]
    lf2 = log(anchor) + log(x[2]) + liquid.lnphi[2]
    logguess = _logsum(lf1, lf2)
    uguess = lf1 - lf2
    seeds = [(logguess, uguess),
        (logguess + log(0.6), uguess),
        (logguess + log(1.5), uguess),
        (logguess + log(0.2), uguess),
        (logguess + log(3.0), uguess)]
    if psat !== nothing
        push!(seeds, (log(psat), uguess))
        push!(seeds, (log(psat), log(x[1]) - log(x[2])))
    end
    for (lp, u) in seeds
        result = _newton_bubble(T, x, p, cl, il, lp, u)
        result !== nothing && return result
    end
    result = _scan_bubble(T, x, p, cl, il, logguess, uguess)
    result !== nothing && return result
    _bubble_failure(n, "no distinct vapor-liquid bubble point converged at this temperature and composition")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary isothermal vapor-liquid equilibrium using log pressure and
vapor composition, enforcing equality of both component fugacities.
Pure fluids and binary composition endpoints are also supported.
Failure returns `converged=false`, NaN required outputs, and a reason.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij)
    T, x, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij;
        masses=molar_mass_g_mol)
    try
        _bubble_impl(T, x, p)
    catch err
        (err isa ConvergenceError || err isa DomainError ||
            err isa OverflowError) || rethrow()
        _bubble_failure(length(x), sprint(showerror, err))
    end
end

end