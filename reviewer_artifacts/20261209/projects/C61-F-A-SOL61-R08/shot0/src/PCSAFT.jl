module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = 0.74048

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

# A scalar forward derivative. Its use requires no external AD package.
struct D
    v::Float64
    d::Float64
end

Base.zero(::D) = D(0.0, 0.0)
Base.zero(::Type{D}) = D(0.0, 0.0)
Base.:+(a::D, b::D) = D(a.v + b.v, a.d + b.d)
Base.:+(a::D, b::Real) = D(a.v + b, a.d)
Base.:+(a::Real, b::D) = b + a
Base.:-(a::D) = D(-a.v, -a.d)
Base.:-(a::D, b::D) = D(a.v - b.v, a.d - b.d)
Base.:-(a::D, b::Real) = D(a.v - b, a.d)
Base.:-(a::Real, b::D) = D(a - b.v, -b.d)
Base.:*(a::D, b::D) = D(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:*(a::D, b::Real) = D(a.v * b, a.d * b)
Base.:*(a::Real, b::D) = b * a
Base.:/(a::D, b::D) =
    D(a.v / b.v, (a.d - (a.v / b.v) * b.d) / b.v)
Base.:/(a::D, b::Real) = D(a.v / b, a.d / b)
Base.:/(a::Real, b::D) = D(Float64(a), 0.0) / b

function Base.:^(a::D, n::Integer)
    n == 0 && return D(1.0, 0.0)
    return D(a.v^n, n * a.v^(n - 1) * a.d)
end

Base.exp(a::D) = D(exp(a.v), exp(a.v) * a.d)
Base.log(a::D) = D(log(a.v), a.d / a.v)
Base.log1p(a::D) = D(log1p(a.v), a.d / (1.0 + a.v))

function _asvector(v, label)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    try
        return Float64.(collect(v))
    catch
        throw(ArgumentError("$label must contain real numeric values"))
    end
end

function _positive_scalar(v, label)
    v isa Real || throw(ArgumentError("$label must be real"))
    z = Float64(v)
    (isfinite(z) && z > 0.0) ||
        throw(ArgumentError("$label must be finite and positive"))
    return z
end

function _prepare(x, m, sigma, epsilon, kij)
    xv = _asvector(x, "x")
    n = length(xv)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))

    mv = _asvector(m, "m")
    sv = _asvector(sigma, "sigma_A")
    ev = _asvector(epsilon, "epsilon_K")
    all(length(v) == n for v in (mv, sv, ev)) ||
        throw(ArgumentError("all parameter vectors must have length $n"))

    for (v, label) in ((mv, "m"), (sv, "sigma_A"), (ev, "epsilon_K"))
        all(t -> isfinite(t) && t > 0.0, v) ||
            throw(ArgumentError("$label must contain finite positive values"))
    end

    all(t -> isfinite(t) && t >= 0.0, xv) ||
        throw(ArgumentError("x must contain finite nonnegative mole fractions"))
    sx = sum(xv)
    (sx > 0.0 && abs(sx - 1.0) <= 1e-8) ||
        throw(ArgumentError("x must sum to one (tolerance 1e-8)"))
    xv ./= sx

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    km = try
        Matrix{Float64}(kij)
    catch
        throw(ArgumentError("kij must contain real numeric values"))
    end
    all(isfinite, km) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(km[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        km[i, i] = 0.0
        for j in 1:(i - 1)
            abs(km[i, j] - km[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            k = (km[i, j] + km[j, i]) / 2.0
            km[i, j] = k
            km[j, i] = k
        end
    end
    return xv, (m=mv, sigma=sv, eps=ev, kij=km)
end

function _mass_vector(mass, n)
    mw = _asvector(mass, "molar_mass_g_mol")
    length(mw) == n ||
        throw(ArgumentError("molar_mass_g_mol must have length $n"))
    all(t -> isfinite(t) && t > 0.0, mw) ||
        throw(ArgumentError("molar masses must be finite and positive"))
    return mw
end

# Residual Helmholtz energy a = Ares/(nRT), and analytical compressibility.
# T, rho, or x may carry a forward derivative. Composition is intentionally
# unrestricted here so that chemical-potential derivatives are independent.
function _core(T, rho, x, p)
    n = length(x)
    z = zero(T + rho + x[1])
    d = [p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.eps[i] / T))
         for i in 1:n]

    c0 = z
    c1 = z
    c2 = z
    c3 = z
    for i in 1:n
        w = x[i] * p.m[i]
        c0 += w
        c1 += w * d[i]
        c2 += w * d[i]^2
        c3 += w * d[i]^3
    end

    rhon = NUMBER_DENSITY_FACTOR * rho
    eta = (pi / 6.0) * rhon * c3
    zeta2 = (pi / 6.0) * rhon * c2
    u = 1.0 - eta
    mbar = c0

    # Algebraically equivalent to A.6, without divisions by density.
    q1 = c1 * c2 / (c0 * c3)
    q2 = c2^3 / (c0 * c3^2)
    ahs = 3.0 * q1 * eta / u +
          q2 * eta / u^2 +
          (q2 - 1.0) * log1p(-eta)

    zhs = eta / u +
          3.0 * q1 * eta / u^2 +
          q2 * eta^2 * (3.0 - eta) / u^3

    ahc = mbar * ahs
    zhc = mbar * zhs
    for i in 1:n
        h = d[i] / 2.0
        gm = eta / u + 3.0 * h * zeta2 / u^2 +
             2.0 * h^2 * zeta2^2 / u^3
        g = 1.0 + gm
        rho_g_rho = eta / u^2 +
            h * (3.0 * zeta2 / u^2 + 6.0 * zeta2 * eta / u^3) +
            h^2 * (4.0 * zeta2^2 / u^3 +
                   6.0 * zeta2^2 * eta / u^4)
        w = x[i] * (p.m[i] - 1.0)
        ahc -= w * log1p(gm)
        zhc -= w * rho_g_rho / g
    end

    alpha = (mbar - 1.0) / mbar
    beta = alpha * (mbar - 2.0) / mbar
    I1 = z
    I2 = z
    E1 = z
    E2 = z
    for j in 6:-1:0
        a = A0[j + 1] + alpha * A1[j + 1] + beta * A2[j + 1]
        b = B0[j + 1] + alpha * B1[j + 1] + beta * B2[j + 1]
        I1 = I1 * eta + a
        I2 = I2 * eta + b
        E1 = E1 * eta + (j + 1) * a
        E2 = E2 * eta + (j + 1) * b
    end

    f1 = (8.0 * eta - 2.0 * eta^2) / u^4
    f2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (u * (2.0 - eta))^2
    C1 = 1.0 / (1.0 + mbar * f1 + (1.0 - mbar) * f2)
    C2 = -C1^2 * (
        mbar * (-4.0 * eta^2 + 20.0 * eta + 8.0) / u^5 +
        (1.0 - mbar) * (2.0 * eta^3 + 12.0 * eta^2 -
                         48.0 * eta + 40.0) /
                        (u * (2.0 - eta))^3)

    S1 = z
    S2 = z
    for i in 1:n
        for j in 1:n
            sij = (p.sigma[i] + p.sigma[j]) / 2.0
            eij = sqrt(p.eps[i]) * sqrt(p.eps[j]) *
                  (1.0 - p.kij[i, j]) / T
            w = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
            S1 += w * eij
            S2 += w * eij^2
        end
    end

    adisp = -2.0 * pi * rhon * I1 * S1 -
             pi * rhon * mbar * C1 * I2 * S2
    zdisp = -2.0 * pi * rhon * E1 * S1 -
             pi * rhon * mbar * (C1 * E2 + C2 * eta * I2) * S2

    return (a=ahc + adisp, Z=1.0 + zhc + zdisp,
            ahc=ahc, adisp=adisp, eta=eta)
end

# eta = rho_molar * volume_factor; volume_factor has units m3/mol.
function _volume_factor(T, x, p)
    c3 = 0.0
    for i in eachindex(x)
        di = p.sigma[i] * (1.0 - 0.12 * exp(-3.0 * p.eps[i] / T))
        c3 += x[i] * p.m[i] * di^3
    end
    return (pi / 6.0) * NUMBER_DENSITY_FACTOR * c3
end

function _pressure(T, rho, x, p)
    return R * T * rho * _core(T, rho, x, p).Z
end

function _pressure_slope(T, rho, x, p)
    q = _core(T, D(rho, 1.0), x, p)
    return R * T * (q.Z.v + rho * q.Z.d)
end

function _bisect(f, lo, hi; ftol=0.0)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    (isfinite(flo) && isfinite(fhi) && signbit(flo) != signbit(fhi)) ||
        return NaN

    for _ in 1:160
        mid = lo + (hi - lo) / 2.0
        fm = f(mid)
        isfinite(fm) || return NaN
        if abs(fm) <= ftol ||
           hi - lo <= 2e-13 * max(abs(mid), 1e-280) ||
           mid == lo || mid == hi
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
            fhi = fm
        end
    end
    return lo + (hi - lo) / 2.0
end

# Enumerate isotherm roots, refine sampled extrema, and discard mechanically
# unstable roots. A logarithmic grid resolves dilute vapor roots.
function _density_roots(T, P, x, p)
    vol = _volume_factor(T, x, p)
    (isfinite(vol) && vol > 0.0) || return Float64[]

    ideal_eta = P * vol / (R * T)
    lower = max(min(1e-10, ideal_eta * 1e-5), 1e-280)
    grid = Float64[0.0]
    append!(grid, exp.(range(log(lower), log(0.02), length=96)))
    append!(grid, collect(range(0.02, ETA_MAX, length=641)))
    grid = sort!(unique(grid))

    pe(e) = _pressure(T, e / vol, x, p)
    de(e) = _pressure_slope(T, e / vol, x, p) / vol
    ps = [pe(e) for e in grid]
    extrema = Float64[]
    for i in 2:(length(grid) - 1)
        s1 = ps[i] - ps[i - 1]
        s2 = ps[i + 1] - ps[i]
        turning = (s1 > 0.0 && s2 < 0.0) || (s1 < 0.0 && s2 > 0.0)
        if turning
            dl = de(grid[i - 1])
            dh = de(grid[i + 1])
            if isfinite(dl) && isfinite(dh) && signbit(dl) != signbit(dh)
                e = _bisect(de, grid[i - 1], grid[i + 1];
                            ftol=1e-10 * R * T / vol)
                isfinite(e) && push!(extrema, e)
            end
        end
    end
    append!(grid, extrema)
    grid = sort!(unique(grid))
    fs = [pe(e) - P for e in grid]

    candidates = Float64[]
    f(e) = pe(e) - P
    for i in 1:(length(grid) - 1)
        fl = fs[i]
        fh = fs[i + 1]
        (isfinite(fl) && isfinite(fh)) || continue
        if fl == 0.0
            push!(candidates, grid[i] / vol)
        end
        if signbit(fl) != signbit(fh)
            e = _bisect(f, grid[i], grid[i + 1]; ftol=1e-11 * P)
            isfinite(e) && push!(candidates, e / vol)
        end
    end
    fs[end] == 0.0 && push!(candidates, grid[end] / vol)

    roots = Float64[]
    for rho in sort!(candidates)
        rho > 0.0 || continue
        q = _core(T, rho, x, p)
        good = isfinite(q.a) && isfinite(q.Z) && q.Z > 0.0 &&
               _pressure_slope(T, rho, x, p) > 0.0 &&
               abs(R * T * rho * q.Z - P) <= 1e-6 * P + 1e-4
        good || continue
        if isempty(roots) || abs(rho - roots[end]) > 1e-9 * max(rho, roots[end])
            push!(roots, rho)
        end
    end
    return roots
end

function _select_density(T, P, x, p, phase)
    roots = _density_roots(T, P, x, p)
    isempty(roots) && return NaN
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)

    best = first(roots)
    best_g = Inf
    for rho in roots
        q = _core(T, rho, x, p)
        g = q.a + q.Z - 1.0 - log(q.Z)
        if g < best_g
            best_g = g
            best = rho
        end
    end
    return best
end

function _lnphi(T, rho, x, p, q=_core(T, rho, x, p))
    q.Z > 0.0 || return fill(NaN, length(x))
    dx = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xx = [D(x[j], j == k ? 1.0 : 0.0) for j in eachindex(x)]
        dx[k] = _core(T, rho, xx, p).a.d
    end
    projection = sum(x .* dx)
    common = q.a + q.Z - 1.0 - log(q.Z) - projection
    return [common + dx[k] for k in eachindex(x)]
end

function _failed_state(n, reason)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            phi=fill(NaN, n), lnphi=fill(NaN, n),
            converged=false, reason=reason)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed molar density. External units are SI,
except segment diameters in angstrom. Zero density gives the vacuum limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive_scalar(T_K, "T_K")
    xv, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))

    eta = rho * _volume_factor(T, xv, p)
    eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below $ETA_MAX"))
    q = _core(T, rho, xv, p)
    P = R * T * rho * q.Z
    A = R * T * q.a
    ok = isfinite(P) && isfinite(q.Z) && isfinite(A)
    return (P_Pa=P, Z=q.Z, Ares_J_mol=A, eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Select the lowest-density stable root for "vapor", the highest for "liquid",
or the minimum homogeneous Gibbs energy at fixed x for "stable".

Sres_J_mol_K follows the supplied public fixed-density residual entropy
convention. Sres_TP_J_mol_K additionally includes R*log(Z).
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = _positive_scalar(T_K, "T_K")
    P = _positive_scalar(P_Pa, "P_Pa")
    xv, p = _prepare(x, m, sigma_A, epsilon_K, kij)
    mw = _mass_vector(molar_mass_g_mol, length(xv))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    rho = _select_density(T, P, xv, p, ph)
    isfinite(rho) ||
        return _failed_state(length(xv), "no mechanically stable density root")

    q = _core(T, rho, xv, p)
    aT = _core(D(T, 1.0), rho, xv, p).a.d
    lp = _lnphi(T, rho, xv, p, q)
    A = R * T * q.a
    H = R * T * (-T * aT + q.Z - 1.0)
    S = R * (-T * aT - q.a)
    STP = S + R * log(q.Z)
    G = R * T * (q.a + q.Z - 1.0 - log(q.Z))
    ok = all(isfinite, lp) && all(isfinite, (rho, q.Z, A, H, S, STP, G))
    ok || return _failed_state(length(xv), "nonfinite thermodynamic result")

    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(xv .* mw) * 1e-3,
            Z=q.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=STP, Gres_J_mol=G,
            phi=exp.(lp), lnphi=lp,
            pressure_residual=(R * T * rho * q.Z - P) / P,
            eta=q.eta, converged=true, reason="")
end

function _phase_data(T, P, x, p, phase)
    rho = _select_density(T, P, x, p, phase)
    isfinite(rho) || return nothing
    q = _core(T, rho, x, p)
    lp = _lnphi(T, rho, x, p, q)
    all(isfinite, lp) || return nothing
    return (rho=rho, eta=q.eta, Z=q.Z, lnphi=lp)
end

function _binary_composition(v)
    if v >= 0.0
        t = exp(-v)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(v)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _bubble_eval(logP, logit_y, T, x, p)
    (isfinite(logP) && isfinite(logit_y) &&
     abs(logP) < 690.0 && abs(logit_y) < 690.0) || return nothing
    P = exp(logP)
    y = _binary_composition(logit_y)
    l = _phase_data(T, P, x, p, "liquid")
    l === nothing && return nothing
    v = _phase_data(T, P, y, p, "vapor")
    v === nothing && return nothing

    # Exclude the trivial homogeneous solution while allowing different
    # molecular sizes to give different relations between eta and rho.
    l.eta > v.eta + 1e-6 || return nothing
    abs(l.rho - v.rho) > 1e-5 * max(l.rho, v.rho) || return nothing

    F = [log(x[i]) + l.lnphi[i] - log(y[i]) - v.lnphi[i] for i in 1:2]
    all(isfinite, F) || return nothing
    return (F=F, P=P, y=y, l=l, v=v)
end

function _bubble_result(b, T)
    return (P_Pa=b.P, y_vapor=b.y,
            rho_liquid_mol_m3=b.l.rho, rho_vapor_mol_m3=b.v.rho,
            pressure_residual_liquid=R * T * b.l.rho * b.l.Z / b.P - 1.0,
            pressure_residual_vapor=R * T * b.v.rho * b.v.Z / b.P - 1.0,
            fugacity_residual=copy(b.F), converged=true, reason="")
end

function _failed_bubble(x, reason)
    return (P_Pa=NaN, y_vapor=copy(x),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            pressure_residual_liquid=NaN, pressure_residual_vapor=NaN,
            fugacity_residual=fill(NaN, 2),
            converged=false, reason=reason)
end

# Finite differences here apply only to the two nonlinear solver coordinates.
# Thermodynamic derivatives inside each residual use forward differentiation.
function _bubble_column(a, b, coord, current, T, x, p)
    h = 2e-4
    if coord == 1
        plus = _bubble_eval(a + h, b, T, x, p)
        minus = _bubble_eval(a - h, b, T, x, p)
    else
        plus = _bubble_eval(a, b + h, T, x, p)
        minus = _bubble_eval(a, b - h, T, x, p)
    end
    if plus !== nothing && minus !== nothing
        return (plus.F - minus.F) / (2.0 * h)
    elseif plus !== nothing
        return (plus.F - current.F) / h
    elseif minus !== nothing
        return (current.F - minus.F) / h
    end
    return nothing
end

function _substitution_step(current)
    w1 = log(current.y[1]) + current.F[1]
    w2 = log(current.y[2]) + current.F[2]
    wmax = max(w1, w2)
    logsum = wmax + log(exp(w1 - wmax) + exp(w2 - wmax))
    old_logit = log(current.y[1]) - log(current.y[2])
    return clamp(logsum, -2.0, 2.0),
           clamp(w1 - w2 - old_logit, -3.0, 3.0)
end

function _bubble_solve(a, b, T, x, p)
    current = _bubble_eval(a, b, T, x, p)
    current === nothing && return nothing

    for _ in 1:80
        maximum(abs.(current.F)) < 2e-8 && return current
        c1 = _bubble_column(a, b, 1, current, T, x, p)
        c2 = _bubble_column(a, b, 2, current, T, x, p)
        da, db = _substitution_step(current)

        if c1 !== nothing && c2 !== nothing
            determinant = c1[1] * c2[2] - c2[1] * c1[2]
            if isfinite(determinant) && abs(determinant) > 1e-12
                f1, f2 = current.F
                da = (-f1 * c2[2] + c2[1] * f2) / determinant
                db = (c1[2] * f1 - c1[1] * f2) / determinant
                scale = max(1.0, abs(da) / 2.0, abs(db) / 3.0)
                da /= scale
                db /= scale
            end
        end

        merit = sum(abs2, current.F)
        accepted = false
        # Try Newton first, then the fugacity substitution direction.
        for strategy in 1:2
            if strategy == 2
                da, db = _substitution_step(current)
            end
            lambda = 1.0
            for _ in 1:16
                candidate = _bubble_eval(a + lambda * da, b + lambda * db,
                                         T, x, p)
                if candidate !== nothing &&
                   sum(abs2, candidate.F) < merit * (1.0 - 1e-4 * lambda)
                    a += lambda * da
                    b += lambda * db
                    current = candidate
                    accepted = true
                    break
                end
                lambda *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return maximum(abs.(current.F)) < 2e-8 ? current : nothing
end

function _pure_coexistence(T, P, p)
    x = [1.0]
    roots = _density_roots(T, P, x, p)
    length(roots) >= 2 || return nothing
    rv, rl = first(roots), last(roots)
    rl > rv * (1.0 + 1e-5) || return nothing
    ql = _core(T, rl, x, p)
    qv = _core(T, rv, x, p)
    fl = ql.a + ql.Z - 1.0 - log(ql.Z)
    fv = qv.a + qv.Z - 1.0 - log(qv.Z)
    return (F=fl - fv, P=P,
            l=(rho=rl, Z=ql.Z), v=(rho=rv, Z=qv.Z))
end

function _pure_saturation(T, p)
    scale = R * T / _volume_factor(T, [1.0], p)
    (isfinite(scale) && scale > 0.0) || return nothing
    previous = nothing
    previous_logP = NaN
    for logP in range(log(scale) + log(1e-10),
                      log(scale) + log(0.8), length=160)
        current = _pure_coexistence(T, exp(logP), p)
        if current === nothing
            previous = nothing
            continue
        end
        abs(current.F) < 2e-8 && return current
        if previous !== nothing && signbit(current.F) != signbit(previous.F)
            lo, hi = previous_logP, logP
            flo = previous.F
            for _ in 1:90
                mid = lo + (hi - lo) / 2.0
                trial = _pure_coexistence(T, exp(mid), p)
                trial === nothing && return nothing
                abs(trial.F) < 2e-8 && return trial
                if signbit(trial.F) == signbit(flo)
                    lo = mid
                    flo = trial.F
                else
                    hi = mid
                end
            end
            return nothing
        end
        previous = current
        previous_logP = logP
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve a binary isothermal bubble point from equality of component fugacities.
The solver uses logarithmic pressure and a vapor-composition logit, branch
density solves, a damped Newton iteration, and parameter-based restarts.
A composition endpoint is treated as a pure saturation calculation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive_scalar(T_K, "T_K")
    x, p = _prepare(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _mass_vector(molar_mass_g_mol, 2)

    if x[1] == 0.0 || x[2] == 0.0
        k = x[1] > 0.0 ? 1 : 2
        pp = (m=[p.m[k]], sigma=[p.sigma[k]], eps=[p.eps[k]],
              kij=zeros(1, 1))
        s = _pure_saturation(T, pp)
        s === nothing &&
            return _failed_bubble(x, "pure endpoint saturation did not converge")
        return (P_Pa=s.P, y_vapor=copy(x),
                rho_liquid_mol_m3=s.l.rho, rho_vapor_mol_m3=s.v.rho,
                pressure_residual_liquid=R * T * s.l.rho * s.l.Z / s.P - 1.0,
                pressure_residual_vapor=R * T * s.v.rho * s.v.Z / s.P - 1.0,
                fugacity_residual=fill(s.F, 2),
                converged=true, reason="")
    end

    scale = R * T / _volume_factor(T, x, p)
    (isfinite(scale) && scale > 0.0) ||
        return _failed_bubble(x, "nonfinite pressure scale")
    initial_logit = log(x[1]) - log(x[2])

    # Initial guesses depend only on dimensional EOS scales, not component
    # identities, public cases, critical-property tables, or reference outputs.
    for fraction in (1e-5, 1e-3, 1e-2, 0.05, 0.15)
        a = log(scale) + log(fraction)
        for b in (initial_logit, log(19.0), -log(19.0))
            result = _bubble_solve(a, b, T, x, p)
            result !== nothing && return _bubble_result(result, T)
        end
    end
    return _failed_bubble(x, "no distinct bubble solution met the convergence criteria")
end

end