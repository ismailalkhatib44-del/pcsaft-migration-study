module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point

const R = 8.31446261815324
const NA = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0))

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const AC = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const BC = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

# A private scalar forward derivative. No numerical differentiation is used
# for Helmholtz composition or temperature derivatives.
struct _D
    v::Float64
    d::Float64
end
Base.:+(a::_D, b::_D) = _D(a.v + b.v, a.d + b.d)
Base.:+(a::_D, b::Real) = _D(a.v + b, a.d)
Base.:+(a::Real, b::_D) = b + a
Base.:-(a::_D) = _D(-a.v, -a.d)
Base.:-(a::_D, b::_D) = _D(a.v - b.v, a.d - b.d)
Base.:-(a::_D, b::Real) = _D(a.v - b, a.d)
Base.:-(a::Real, b::_D) = _D(a - b.v, -b.d)
Base.:*(a::_D, b::_D) = _D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::_D, b::Real) = _D(a.v * b, a.d * b)
Base.:*(a::Real, b::_D) = b * a
Base.:/(a::_D, b::_D) = _D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::_D, b::Real) = _D(a.v / b, a.d / b)
Base.:/(a::Real, b::_D) = _D(a / b.v, -(a / b.v) * b.d / b.v)
function Base.:^(a::_D, n::Integer)
    n == 0 && return _D(1.0, 0.0)
    return _D(a.v^n, n * a.v^(n - 1) * a.d)
end
function Base.exp(a::_D)
    v = exp(a.v)
    return _D(v, v * a.d)
end
Base.log(a::_D) = _D(log(a.v), a.d / a.v)
Base.log1p(a::_D) = _D(log1p(a.v), a.d / (1 + a.v))

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real scalar"))
    w = Float64(v)
    isfinite(w) && w > 0 || throw(ArgumentError("$name must be finite and positive"))
    return w
end

function _inputs(x, m, sigma, epsilon, kij)
    all(v -> v isa AbstractVector, (x, m, sigma, epsilon)) ||
        throw(ArgumentError("x, m, sigma_A and epsilon_K must be vectors"))
    n = length(x)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(v -> length(v) == n, (m, sigma, epsilon)) ||
        throw(DimensionMismatch("component vectors must have identical lengths"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    xx = Float64.(collect(x))
    mm = Float64.(collect(m))
    ss = Float64.(collect(sigma))
    ee = Float64.(collect(epsilon))
    kk = Float64.(Matrix(kij))
    all(v -> isfinite(v) && v >= 0, xx) ||
        throw(ArgumentError("mole fractions must be finite and nonnegative"))
    sx = sum(xx)
    isfinite(sx) && abs(sx - 1) <= 1e-8 ||
        throw(ArgumentError("mole fractions must sum to one (tolerance 1e-8)"))
    xx ./= sx
    for (w, name) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        all(v -> isfinite(v) && v > 0, w) ||
            throw(ArgumentError("$name values must be finite and positive"))
    end
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _masses(mass, n)
    mass isa AbstractVector ||
        throw(ArgumentError("molar_mass_g_mol must be a vector"))
    length(mass) == n || throw(DimensionMismatch("incorrect molar mass vector length"))
    w = Float64.(collect(mass))
    all(v -> isfinite(v) && v > 0, w) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return w
end

# Temperature/composition-dependent quantities, independent of density.
# This function also accepts _D arguments for unrestricted composition
# derivatives and derivatives at fixed molecular number density.
function _prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    s0 = s1 = s2 = s3 = 0.0
    for i in 1:n
        w = x[i] * p.m[i]
        s0 = s0 + w
        s1 = s1 + w * d[i]
        s2 = s2 + w * d[i]^2
        s3 = s3 + w * d[i]^3
    end
    q = (s0 - 1) / s0
    q2 = q * (s0 - 2) / s0
    aa = ntuple(i -> AC[i][1] + q * AC[i][2] + q2 * AC[i][3], 7)
    bb = ntuple(i -> BC[i][1] + q * BC[i][2] + q2 * BC[i][3], 7)
    sum1 = sum2 = 0.0
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        sum1 = sum1 + w * eij
        sum2 = sum2 + w * eij^2
    end
    return (
        mbar=s0, s3=s3, alpha=s1 * s2 / (s0 * s3),
        beta=s2^3 / (s0 * s3^2), r2=s2 / s3, d=d,
        weights=[x[i] * (p.m[i] - 1) for i in 1:n],
        aa=aa, bb=bb, sum1=sum1, sum2=sum2,
    )
end

# Returns I and d(eta*I)/deta by Horner evaluation.
function _integral(coeff, eta)
    I = coeff[7]
    DI = 7 * coeff[7]
    for j in 6:-1:1
        I = I * eta + coeff[j]
        DI = DI * eta + j * coeff[j]
    end
    return I, DI
end

# Gross Appendix A hard-chain and dispersion terms. Moment ratios avoid
# divisions by density and give a well-defined zero-density limit.
function _eta_terms(eta, c)
    q = 1 - eta
    z2 = eta * c.r2
    ahs = 3 * eta * c.alpha / q + eta * c.beta / q^2 +
          (c.beta - 1) * log1p(-eta)
    Zhs = eta / q + 3 * eta * c.alpha / q^2 +
          (3 - eta) * eta^2 * c.beta / q^3
    ahc = c.mbar * ahs
    Zhc = c.mbar * Zhs
    for i in eachindex(c.d)
        v = c.d[i] / 2
        gm1 = eta / q + 3 * v * z2 / q^2 + 2 * v^2 * z2^2 / q^3
        g = 1 + gm1
        rg = eta / q^2 +
             v * (3 * z2 / q^2 + 6 * z2 * eta / q^3) +
             v^2 * (4 * z2^2 / q^3 + 6 * z2^2 * eta / q^4)
        ahc = ahc - c.weights[i] * log1p(gm1)
        Zhc = Zhc - c.weights[i] * rg / g
    end
    F = (8 * eta - 2 * eta^2) / q^4
    G = (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q^2 * (2 - eta)^2)
    C1 = 1 / (1 + c.mbar * F + (1 - c.mbar) * G)
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / q^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (q^3 * (2 - eta)^3)
    )
    I1, DI1 = _integral(c.aa, eta)
    I2, DI2 = _integral(c.bb, eta)
    number_A3 = 6 * eta / (pi * c.s3)
    adisp = -2 * pi * number_A3 * I1 * c.sum1 -
            pi * number_A3 * c.mbar * C1 * I2 * c.sum2
    Zdisp = -2 * pi * number_A3 * DI1 * c.sum1 -
            pi * number_A3 * c.mbar * (C1 * DI2 + C2 * eta * I2) * c.sum2
    return (a=ahc + adisp, Z=1 + Zhc + Zdisp)
end

_scale(T, c) = 6 * R * T / (pi * c.s3 * NA * ANGSTROM3)
_density(eta, c) = 6 * eta / (pi * c.s3 * NA * ANGSTROM3)
_pressure_eta(eta, T, c) = _scale(T, c) * eta * _eta_terms(eta, c).Z

function _slope(eta, c)
    z = _eta_terms(_D(eta, 1.0), c).Z
    return z.v + eta * z.d
end

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("internal root is not bracketed"))
    for _ in 1:90
        v = (a + b) / 2
        fv = f(v)
        fv == 0 && return v
        if signbit(fv) == signbit(fa)
            a, fa = v, fv
        else
            b = v
        end
        b - a <= 2e-14 && break
    end
    return (a + b) / 2
end

function _golden_minimum(f, a, b)
    r = (sqrt(5.0) - 1) / 2
    u, v = b - r * (b - a), a + r * (b - a)
    fu, fv = f(u), f(v)
    for _ in 1:60
        if fu < fv
            b, v, fv = v, u, fu
            u = b - r * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + r * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

function _distinct_sorted(v; tol=2e-12)
    sort!(v)
    result = Float64[]
    for t in v
        if isempty(result) || abs(t - result[end]) > tol
            push!(result, t)
        end
    end
    return result
end

# Partition the isotherm at stationary pressures before solving P(rho)=P.
# Local-extremum refinement detects paired spinodals that are narrower
# than the initial grid, including states close to criticality.
function _topology(c)
    top = ETA_MAX * (1 - 1e-10)
    grid = sort!(unique(vcat(
        collect(range(0.0, top; length=385)),
        10.0 .^ collect(range(-12.0, -2.0; length=41)),
    )))
    f = e -> _slope(e, c)
    v = [f(e) for e in grid]
    all(isfinite, v) ||
        throw(ErrorException("nonfinite isotherm; parameters exceed the numerical domain"))
    turning = Float64[]
    for i in 1:(length(grid) - 1)
        v[i] == 0 && push!(turning, grid[i])
        if signbit(v[i]) != signbit(v[i + 1])
            push!(turning, _bisect_zero(f, grid[i], grid[i + 1]))
        end
    end
    for i in 2:(length(grid) - 1)
        if v[i - 1] > 0 && v[i] > 0 && v[i + 1] > 0 &&
           v[i] < v[i - 1] && v[i] < v[i + 1]
            e, fe = _golden_minimum(f, grid[i - 1], grid[i + 1])
            if fe < 0
                push!(turning, _bisect_zero(f, grid[i - 1], e))
                push!(turning, _bisect_zero(f, e, grid[i + 1]))
            end
        elseif v[i - 1] < 0 && v[i] < 0 && v[i + 1] < 0 &&
               v[i] > v[i - 1] && v[i] > v[i + 1]
            e, ne = _golden_minimum(t -> -f(t), grid[i - 1], grid[i + 1])
            if ne < 0
                push!(turning, _bisect_zero(f, grid[i - 1], e))
                push!(turning, _bisect_zero(f, e, grid[i + 1]))
            end
        end
    end
    turning = _distinct_sorted(turning)
    filter!(e -> 0 < e < top, turning)
    return vcat(0.0, turning, top)
end

function _pressure_root(P, T, c, lo, hi)
    scale = _scale(T, c)
    f = e -> _pressure_eta(e, T, c) - P
    e = lo == 0 ? clamp(P / scale, nextfloat(lo), prevfloat(hi)) : (lo + hi) / 2
    best, besterr = e, Inf
    tolerance = max(1e-7, 2e-11 * P)
    for _ in 1:160
        fe = f(e)
        isfinite(fe) || return nothing
        if abs(fe) < besterr
            best, besterr = e, abs(fe)
        end
        abs(fe) <= tolerance && return e
        if fe > 0
            hi = e
        else
            lo = e
        end
        if hi - lo <= 5e-14 * max(hi, 1e-8)
            mid = (lo + hi) / 2
            fm = abs(f(mid))
            if fm < besterr
                best, besterr = mid, fm
            end
            break
        end
        deriv = scale * _slope(e, c)
        trial = e - fe / deriv
        e = isfinite(trial) && lo < trial < hi ? trial : (lo + hi) / 2
    end
    return besterr <= max(1e-6, 1e-8 * P) ? best : nothing
end

function _find_roots(P, T, c, bounds)
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        a, b = bounds[i], bounds[i + 1]
        _slope((a + b) / 2, c) > 0 || continue
        pa, pb = _pressure_eta(a, T, c), _pressure_eta(b, T, c)
        isfinite(pa) && isfinite(pb) || continue
        if pa <= P <= pb
            e = _pressure_root(P, T, c, a, b)
            if e !== nothing && e > 0 && _slope(e, c) >= -1e-9
                push!(roots, e)
            end
        end
    end
    return _distinct_sorted(roots; tol=1e-13)
end

# Eq. A.33: composition derivatives at fixed T and molecular number
# density, without imposing sum(x)=1 inside the derivative.
function _fugacity(eta, T, x, p, c)
    t = _eta_terms(eta, c)
    t.Z > 0 || return nothing
    number_A3 = 6 * eta / (pi * c.s3)
    grad = zeros(length(x))
    for k in eachindex(x)
        xd = [_D(x[i], i == k ? 1.0 : 0.0) for i in eachindex(x)]
        cd = _prepare(T, xd, p)
        ed = (pi / 6) * number_A3 * cd.s3
        grad[k] = _eta_terms(ed, cd).a.d
    end
    mean_grad = sum(x .* grad)
    mu = [t.a + t.Z - 1 + grad[k] - mean_grad for k in eachindex(x)]
    lnphi = mu .- log(t.Z)
    all(isfinite, lnphi) || return nothing
    return (eta=eta, rho=_density(eta, c), a=t.a, Z=t.Z, mu=mu, lnphi=lnphi)
end

function _branch(P, T, x, p, c, bounds, phase)
    roots = _find_roots(P, T, c, bounds)
    isempty(roots) && return nothing
    eta = phase === :liquid ? roots[end] : roots[1]
    return _fugacity(eta, T, x, p, c)
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN, Ares_J_mol=NaN,
        Hres_J_mol=NaN, Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN,
        Gres_J_mol=NaN, lnphi=fill(NaN, n), converged=false, message=message,
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Non-associating PC-SAFT at prescribed molar density. Density may be zero;
the packing fraction must be below pi/(3sqrt(2)). External units are SI
except for sigma_A in angstrom.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be a real scalar"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, p)
    eta = (pi / 6) * rho * NA * ANGSTROM3 * c.s3
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below pi/(3sqrt(2))"))
    t = _eta_terms(eta, c)
    P = rho * R * T * t.Z
    A = R * T * t.a
    ok = all(isfinite, (P, t.Z, A))
    return (P_Pa=P, Z=t.Z, Ares_J_mol=A, eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

phase is "vapor", "liquid", or "stable". Vapor/liquid select the least/
greatest density mechanical root. Stable minimizes homogeneous Gibbs
energy among those roots at the supplied composition; it is not a flash.

Sres_J_mol_K is the fixed-volume ideal-gas residual entropy used in the
frozen public table. Sres_PT_J_mol_K additionally uses the same-P,T
ideal-gas reference.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, p = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, p)
    bounds = _topology(c)
    roots = _find_roots(P, T, c, bounds)
    isempty(roots) &&
        return _state_failure(length(xx), "no converged mechanical root below the packing limit")
    eta = if ph == "vapor"
        roots[1]
    elseif ph == "liquid"
        roots[end]
    else
        g = [begin
            t = _eta_terms(e, c)
            t.a + t.Z - 1 - log(t.Z)
        end for e in roots]
        roots[argmin(g)]
    end
    s = _fugacity(eta, T, xx, p, c)
    s === nothing && return _state_failure(length(xx), "nonfinite fugacity calculation")
    number_A3 = s.rho * NA * ANGSTROM3
    ct = _prepare(_D(T, 1.0), xx, p)
    et = (pi / 6) * number_A3 * ct.s3
    aT = _eta_terms(et, ct).a.d
    A = R * T * s.a
    H = R * T * (-T * aT + s.Z - 1)
    Sv = -R * (s.a + T * aT)
    Sp = Sv + R * log(s.Z)
    G = R * T * (s.a + s.Z - 1 - log(s.Z))
    Pcalc = s.rho * R * T * s.Z
    ok = all(isfinite, (s.rho, s.Z, A, H, Sv, Sp, G)) &&
         abs(Pcalc - P) <= max(1e-6, 2e-8 * P)
    return (
        rho_mol_m3=s.rho, rho_kg_m3=s.rho * sum(xx .* masses) / 1000,
        Z=s.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=Sv,
        Sres_PT_J_mol_K=Sp, Gres_J_mol=G, lnphi=s.lnphi,
        mures_over_RT=s.mu, eta=eta, P_calculated_Pa=Pcalc,
        converged=ok, message=ok ? "converged" : "state residual exceeds tolerance",
    )
end

function _bubble_failure(x, message)
    return (
        P_Pa=NaN, y_vapor=copy(x), rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN, converged=false, message=message,
    )
end

function _logsum(a, b)
    v = max(a, b)
    return v + log(exp(a - v) + exp(b - v))
end

function _logistic_pair(z)
    if z >= 0
        t = exp(-z)
        return [1 / (1 + t), t / (1 + t)]
    else
        t = exp(z)
        return [t / (1 + t), 1 / (1 + t)]
    end
end

function _bubble_eval(lp, z, T, x, p, cl, bl)
    isfinite(lp) && isfinite(z) && -650 < lp < 650 && -650 < z < 650 ||
        return nothing
    P = exp(lp)
    y = _logistic_pair(z)
    l = _branch(P, T, x, p, cl, bl, :liquid)
    l === nothing && return nothing
    cv = _prepare(T, y, p)
    bv = _topology(cv)
    v = _branch(P, T, y, p, cv, bv, :vapor)
    v === nothing && return nothing
    # Exclude the homogeneous y=x solution of the fugacity equations.
    l.rho > v.rho * (1 + 1e-5) || return nothing
    f = [
        log(x[i]) + l.lnphi[i] - log(y[i]) - v.lnphi[i]
        for i in 1:2
    ]
    all(isfinite, f) || return nothing
    return (f=f, P=P, y=y, liquid=l, vapor=v)
end

function _bubble_newton(lp, z, T, x, p, cl, bl)
    eval = (a, b) -> _bubble_eval(a, b, T, x, p, cl, bl)
    current = eval(lp, z)
    current === nothing && return nothing
    for _ in 1:80
        err = maximum(abs.(current.f))
        err <= 5e-9 && return current
        h = 2e-4
        columns = Vector{Vector{Float64}}()
        for j in 1:2
            minus = j == 1 ? eval(lp - h, z) : eval(lp, z - h)
            plus = j == 1 ? eval(lp + h, z) : eval(lp, z + h)
            col = if minus !== nothing && plus !== nothing
                (plus.f .- minus.f) ./ (2 * h)
            elseif plus !== nothing
                (plus.f .- current.f) ./ h
            elseif minus !== nothing
                (current.f .- minus.f) ./ h
            else
                return nothing
            end
            push!(columns, col)
        end
        a, c = columns[1]
        b, d = columns[2]
        det = a * d - b * c
        isfinite(det) && abs(det) > 1e-12 * max(abs(a * d), abs(b * c), 1e-6) ||
            return nothing
        f1, f2 = current.f
        dp = (-d * f1 + b * f2) / det
        dz = (c * f1 - a * f2) / det
        factor = max(1.0, abs(dp) / 2, abs(dz) / 6)
        dp /= factor
        dz /= factor
        accepted = false
        step = 1.0
        for _ in 1:24
            candidate = eval(lp + step * dp, z + step * dz)
            if candidate !== nothing
                newerr = maximum(abs.(candidate.f))
                if newerr < err * (1 - 1e-4 * step) || newerr <= 5e-9
                    lp += step * dp
                    z += step * dz
                    current = candidate
                    accepted = true
                    break
                end
            end
            step /= 2
        end
        accepted || return nothing
    end
    return maximum(abs.(current.f)) <= 5e-9 ? current : nothing
end

function _bubble_result(s)
    return (
        P_Pa=s.P, y_vapor=s.y,
        rho_liquid_mol_m3=s.liquid.rho,
        rho_vapor_mol_m3=s.vapor.rho,
        lnphi_liquid=s.liquid.lnphi, lnphi_vapor=s.vapor.lnphi,
        fugacity_log_residual=maximum(abs.(s.f)),
        converged=true, message="converged distinct liquid and vapor phases",
    )
end

# Pure saturation for binary composition endpoints.
function _pure_saturation(T, p)
    c = _prepare(T, [1.0], p)
    bounds = _topology(c)
    length(bounds) >= 4 || return nothing
    pressures = [_pressure_eta(e, T, c) for e in bounds[2:(end - 1)]]
    pmax = maximum(pressures)
    pmin = minimum(pressures)
    pmax > max(pmin, 0.0) || return nothing
    lo = max(pmax * 1e-12, pmin > 0 ? pmin * (1 + 1e-9) : 0.0)
    hi = pmax * (1 - 1e-9)
    hi > lo > 0 || return nothing
    function at(lp)
        P = exp(lp)
        roots = _find_roots(P, T, c, bounds)
        length(roots) >= 2 || return nothing
        el, ev = roots[end], roots[1]
        _density(el, c) > _density(ev, c) * (1 + 1e-5) || return nothing
        l, v = _eta_terms(el, c), _eta_terms(ev, c)
        l.Z > 0 && v.Z > 0 || return nothing
        gl = l.a + l.Z - 1 - log(l.Z)
        gv = v.a + v.Z - 1 - log(v.Z)
        return (f=gl - gv, P=P, liquid=_density(el, c), vapor=_density(ev, c))
    end
    grid = sort!(unique(vcat(
        collect(range(log(lo), log(hi); length=241)),
        log.(collect(range(lo, hi; length=161))),
    )))
    previous = nothing
    previous_lp = 0.0
    for lp in grid
        s = at(lp)
        if s === nothing
            previous = nothing
            continue
        end
        abs(s.f) <= 5e-9 && return s
        if previous !== nothing && signbit(previous.f) != signbit(s.f)
            a, b = previous_lp, lp
            fa = previous.f
            for _ in 1:100
                mid = (a + b) / 2
                q = at(mid)
                q === nothing && return nothing
                abs(q.f) <= 5e-9 && return q
                if signbit(q.f) == signbit(fa)
                    a, fa = mid, q.f
                else
                    b = mid
                end
                b - a < 1e-12 && break
            end
            q = at((a + b) / 2)
            return q !== nothing && abs(q.f) <= 1e-7 ? q : nothing
        end
        previous, previous_lp = s, lp
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from component fugacity equality.
Returns normalized vapor composition and molar densities. Composition
endpoints are evaluated as pure saturation. Failure returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, p = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    if x[1] == 0 || x[2] == 0
        i = x[1] > 0 ? 1 : 2
        pure = (
            m=[p.m[i]], sigma=[p.sigma[i]], epsilon=[p.epsilon[i]],
            kij=zeros(1, 1),
        )
        s = _pure_saturation(T, pure)
        s === nothing &&
            return _bubble_failure(x, "no distinct pure saturation phases found")
        return (
            P_Pa=s.P, y_vapor=copy(x),
            rho_liquid_mol_m3=s.liquid, rho_vapor_mol_m3=s.vapor,
            converged=true, message="converged pure saturation endpoint",
        )
    end
    cl = _prepare(T, x, p)
    bl = _topology(cl)
    scale = _scale(T, cl)
    isfinite(scale) && scale > 0 ||
        return _bubble_failure(x, "invalid pressure scale")
    logx = log.(x)

    # Actual low-pressure liquid fugacities provide an ideal-vapor seed.
    # The seed uses the equations, without component-specific correlations.
    smallP = scale * 1e-8
    l = _branch(smallP, T, x, p, cl, bl, :liquid)
    if l !== nothing
        q1 = logx[1] + l.lnphi[1] + log(smallP)
        q2 = logx[2] + l.lnphi[2] + log(smallP)
        guess = _logsum(q1, q2)
        zg = q1 - q2
        for offset in (0.0, -0.7, 0.7)
            s = _bubble_newton(guess + offset, zg, T, x, p, cl, bl)
            s !== nothing && return _bubble_result(s)
        end
    end

    # Deterministic multistart fallback for strongly nonideal mixtures.
    # Every accepted result must close both fugacity equations and retain
    # separated mechanical phase roots.
    for factor in (1e-7, 1e-5, 1e-4, 1e-3, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
        P = scale * factor
        lp = log(P)
        l = _branch(P, T, x, p, cl, bl, :liquid)
        l === nothing && continue
        zg = logx[1] + l.lnphi[1] - logx[2] - l.lnphi[2]
        for seed in (zg, logx[1] - logx[2] - 2, logx[1] - logx[2] + 2)
            s = _bubble_newton(lp, seed, T, x, p, cl, bl)
            s !== nothing && return _bubble_result(s)
        end
    end
    return _bubble_failure(x, "no converged distinct-phase bubble point found")
end

end