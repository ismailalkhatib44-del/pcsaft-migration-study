module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
# Number density in molecules/angstrom^3 = molar density * NUMBER_FACTOR.
const NUMBER_FACTOR = AVOGADRO * 1.0e-30
const ETA_LIMIT = pi / (3.0 * sqrt(2.0))
const ETA_SEARCH_MAX = ETA_LIMIT * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Rows correspond to powers 0:6.
const ACOEF = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368),
)
const BCOEF = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585),
)

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite values"))
    return v
end

function _inputs(x, m, sigma, epsilon, kij)
    xv = _vector(x, "x")
    n = length(xv)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(t -> t >= 0.0, xv) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xv)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xv ./= sx

    mv = _vector(m, "m")
    sv = _vector(sigma, "sigma_A")
    ev = _vector(epsilon, "epsilon_K")
    length(mv) == n && length(sv) == n && length(ev) == n ||
        throw(ArgumentError("component parameter dimensions must match x"))
    all(t -> t > 0.0, mv) || throw(ArgumentError("m must be positive"))
    all(t -> t > 0.0, sv) || throw(ArgumentError("sigma_A must be positive"))
    all(t -> t >= 0.0, ev) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(t -> t isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    K = Float64.(collect(kij))
    all(isfinite, K) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(K[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        K[i, i] = 0.0
        for j in (i + 1):n
            tolerance = 1.0e-12 * (1.0 + max(abs(K[i, j]), abs(K[j, i])))
            abs(K[i, j] - K[j, i]) <= tolerance ||
                throw(ArgumentError("kij must be symmetric"))
            v = (K[i, j] + K[j, i]) / 2.0
            K[i, j] = v
            K[j, i] = v
        end
    end
    return xv, mv, sv, ev, K
end

function _masses(mass, n)
    v = _vector(mass, "molar_mass_g_mol")
    length(v) == n ||
        throw(ArgumentError("molar mass dimensions must match x"))
    all(t -> t > 0.0, v) ||
        throw(ArgumentError("molar masses must be positive"))
    return v
end

# This internal preparation deliberately does not normalize composition.
# Independent composition derivatives are taken at fixed molecular density.
# Complex inputs are supported throughout the analytic Helmholtz expression.
function _model(T, x, m, sigma, epsilon, K)
    n = length(x)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    mb = sum(x[i] * m[i] for i in 1:n)
    q = ntuple(k -> (pi / 6.0) *
        sum(x[i] * m[i] * d[i]^(k - 1) for i in 1:n), 4)
    q0, q1, q2, q3 = q
    f1 = 3.0 * q1 * q2 / (q0 * q3)
    f2 = q2^3 / (q0 * q3^2)

    u = (mb - 1.0) / mb
    v = u * (mb - 2.0) / mb
    ac = ntuple(i -> ACOEF[i][1] + u * ACOEF[i][2] +
        v * ACOEF[i][3], 7)
    bc = ntuple(i -> BCOEF[i][1] + u * BCOEF[i][2] +
        v * BCOEF[i][3], 7)

    # Ordered pair sums, including both unlike-component terms.
    S1 = zero(T + mb)
    S2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - K[i, j])
        w = x[i] * x[j] * m[i] * m[j] * sij^3
        S1 += w * (eij / T)
        S2 += w * (eij / T)^2
    end
    density_scale = 1.0 / (NUMBER_FACTOR * q3)
    return (T=T, x=x, m=m, d=d, mb=mb, q=q, f1=f1, f2=f2,
            ac=ac, bc=bc, S1=S1, S2=S2,
            density_scale=density_scale, scale=R * T * density_scale)
end

# Evaluate I and d(eta*I)/deta by Horner's rule.
function _integral(eta, c)
    I = c[7]
    J = 7.0 * c[7]
    for k in 6:-1:1
        I = I * eta + c[k]
        J = J * eta + k * c[k]
    end
    return I, J
end

# Reduced residual Helmholtz energy and total compressibility factor.
# Moment ratios eliminate the removable singularities at zero density.
function _eos(p, eta)
    s = 1.0 - eta
    z2 = eta * p.q[3] / p.q[4]
    number_density = eta / p.q[4]

    ahs = p.f1 * eta / s + p.f2 * eta / s^2 +
        (p.f2 - 1.0) * log1p(-eta)
    Zhs = eta / s + p.f1 * eta / s^2 +
        p.f2 * (3.0 * eta^2 - eta^3) / s^3

    ahc = p.mb * ahs
    Zhc = p.mb * Zhs
    for i in eachindex(p.x)
        t = p.d[i] / 2.0
        g = 1.0 / s + t * 3.0 * z2 / s^2 +
            t^2 * 2.0 * z2^2 / s^3
        density_dg = eta / s^2 +
            t * (3.0 * z2 / s^2 + 6.0 * z2 * eta / s^3) +
            t^2 * (4.0 * z2^2 / s^3 + 6.0 * z2^2 * eta / s^4)
        chain = p.x[i] * (p.m[i] - 1.0)
        ahc -= chain * log(g)
        Zhc -= chain * density_dg / g
    end

    F = (8.0 * eta - 2.0 * eta^2) / s^4
    G = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (s^2 * (2.0 - eta)^2)
    C1 = 1.0 / (1.0 + p.mb * F + (1.0 - p.mb) * G)
    C2 = -C1^2 * (
        p.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / s^5 +
        (1.0 - p.mb) * (2.0 * eta^3 + 12.0 * eta^2 -
        48.0 * eta + 40.0) / (s^3 * (2.0 - eta)^3))

    I1, J1 = _integral(eta, p.ac)
    I2, J2 = _integral(eta, p.bc)
    adisp = -2.0 * pi * number_density * I1 * p.S1 -
        pi * number_density * p.mb * C1 * I2 * p.S2
    Zdisp = -2.0 * pi * number_density * J1 * p.S1 -
        pi * number_density * p.mb * (C1 * J2 + C2 * eta * I2) * p.S2

    return ahc + adisp, 1.0 + Zhc + Zdisp
end

function _pressure_eta(p, eta)
    _, Z = _eos(p, eta)
    return p.scale * eta * Z
end

function _dp_eta(p, eta)
    return imag(_pressure_eta(p, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

function _a_rhoT(T, rho, x, m, sigma, epsilon, K)
    p = _model(T, x, m, sigma, epsilon, K)
    eta = rho * NUMBER_FACTOR * p.q[4]
    a, _ = _eos(p, eta)
    return a
end

function _chemical(T, rho, x, m, sigma, epsilon, K, a, Z)
    n = length(x)
    if n == 1
        return [a + Z - 1.0]
    end
    derivatives = zeros(n)
    for k in 1:n
        xc = ComplexF64.(x)
        xc[k] += im * COMPLEX_STEP
        derivatives[k] =
            imag(_a_rhoT(T, rho, xc, m, sigma, epsilon, K)) / COMPLEX_STEP
    end
    mean_derivative = sum(x .* derivatives)
    return [a + Z - 1.0 + derivatives[k] - mean_derivative for k in 1:n]
end

function _deduplicate(v)
    sort!(v)
    out = Float64[]
    for a in v
        if isempty(out) || abs(a - out[end]) > 1.0e-11
            push!(out, a)
        end
    end
    return out
end

function _bisect(f, lo, hi)
    flo = f(lo)
    fhi = f(hi)
    isfinite(flo) && isfinite(fhi) ||
        throw(CalculationError("nonfinite root bracket"))
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(CalculationError("root is not bracketed"))
    for _ in 1:120
        mid = (lo + hi) / 2.0
        (mid == lo || mid == hi) && return mid
        fm = f(mid)
        isfinite(fm) || throw(CalculationError("nonfinite root residual"))
        fm == 0.0 && return mid
        if signbit(fm) == signbit(flo)
            lo, flo = mid, fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _minimum_location(f, lo, hi)
    ratio = (sqrt(5.0) - 1.0) / 2.0
    a = hi - ratio * (hi - lo)
    b = lo + ratio * (hi - lo)
    fa, fb = f(a), f(b)
    for _ in 1:64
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
    return fa < fb ? a : b
end

# Locate spinodals before solving the pressure equation. Refining local
# derivative minima also detects narrow loops near a critical temperature.
function _turning_points(p)
    grid = Float64[0.0]
    log_end = log10(0.04)
    for k in 0:140
        push!(grid, 10.0^(-14.0 + (log_end + 14.0) * k / 140.0))
    end
    for k in 1:360
        push!(grid, 0.04 + (ETA_SEARCH_MAX - 0.04) * k / 360.0)
    end
    values = [_dp_eta(p, t) for t in grid]
    all(isfinite, values) ||
        throw(CalculationError("nonfinite pressure derivative"))
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if values[i] < values[i - 1] && values[i] < values[i + 1]
            t = _minimum_location(z -> _dp_eta(p, z), grid[i - 1], grid[i + 1])
            push!(extra, t)
        end
    end
    append!(grid, extra)
    sort!(grid)
    values = [_dp_eta(p, t) for t in grid]
    turns = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = values[i], values[i + 1]
        fa == 0.0 && push!(turns, a)
        if signbit(fa) != signbit(fb)
            push!(turns, _bisect(z -> _dp_eta(p, z), a, b))
        end
    end
    return _deduplicate(turns)
end

function _pressure_root(p, P, lo, hi)
    flo = _pressure_eta(p, lo) - P
    fhi = _pressure_eta(p, hi) - P
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(CalculationError("pressure root is not bracketed"))
    guess = P / p.scale
    eta = lo < guess < hi ? guess : (lo + hi) / 2.0
    for _ in 1:120
        f = _pressure_eta(p, eta) - P
        isfinite(f) || throw(CalculationError("nonfinite pressure"))
        tolerance = max(1.0e-11 * P,
                        64.0 * eps(Float64) * abs(p.scale * eta))
        abs(f) <= tolerance && return eta
        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi = eta
        end
        derivative = _dp_eta(p, eta)
        candidate = eta - f / derivative
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        (candidate == lo || candidate == hi || candidate == eta) && return eta
        eta = candidate
    end
    return eta
end

# Enumerate mechanically stable pressure roots on monotonic intervals.
function _roots(p, P, turns=_turning_points(p))
    borders = vcat(0.0, turns, ETA_SEARCH_MAX)
    roots = Float64[]
    for i in 1:(length(borders) - 1)
        lo, hi = borders[i], borders[i + 1]
        hi > lo || continue
        _dp_eta(p, (lo + hi) / 2.0) > 0.0 || continue
        flo = _pressure_eta(p, lo) - P
        fhi = _pressure_eta(p, hi) - P
        isfinite(flo) && isfinite(fhi) || continue
        if flo == 0.0
            push!(roots, lo)
        elseif fhi == 0.0
            push!(roots, hi)
        elseif signbit(flo) != signbit(fhi)
            push!(roots, _pressure_root(p, P, lo, hi))
        end
    end
    roots = _deduplicate(roots)
    filter!(t -> begin
        pc = _pressure_eta(p, t)
        t > 0.0 && isfinite(pc) &&
        abs(pc - P) <= max(5.0e-8 * P, 5.0e-7)
    end, roots)
    return roots
end

function _select_root(p, P, phase, turns=_turning_points(p))
    roots = _roots(p, P, turns)
    isempty(roots) && throw(CalculationError(
        "no mechanically stable density root below close packing"))
    if phase == "vapor"
        return first(roots)
    elseif phase == "liquid"
        return last(roots)
    end
    gibbs = map(roots) do eta
        a, Z = _eos(p, eta)
        a + Z - 1.0 - log(Z)
    end
    return roots[argmin(gibbs)]
end

function _failed_state(T, P, n, message)
    return (T_K=T, P_Pa=P, rho_mol_m3=NaN, rho_mass_kg_m3=NaN,
            eta=NaN, Z=NaN, Ares_J_mol=NaN, Hres_J_mol=NaN,
            Sres_J_mol_K=NaN, Sres_PT_J_mol_K=NaN, Gres_J_mol=NaN,
            lnphi=fill(NaN, n), mu_res_RT=fill(NaN, n),
            converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at specified molar density. All external
units are SI except segment diameter in angstrom. Zero density returns the
ideal-gas limit. Packing fractions at or above close packing are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xv, mv, sv, ev, K = _inputs(x, m, sigma_A, epsilon_K, kij)
    p = _model(T, xv, mv, sv, ev, K)
    eta = rho / p.density_scale
    eta < ETA_LIMIT ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    a, Z = _eos(p, eta)
    P = rho * R * T * Z
    good = isfinite(P) && isfinite(Z) && isfinite(a)
    return (P_Pa=P, Z=Z, Ares_J_mol=R * T * a, eta=eta,
            rho_mol_m3=rho, converged=good,
            message=good ? "fixed-density evaluation" : "nonfinite result")
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve a homogeneous state. `phase` is "stable", "vapor", or "liquid".
Stable selects the homogeneous density root of minimum Gibbs energy;
vapor/liquid select the lowest/highest mechanically stable density.

`Sres_J_mol_K` is the entropy departure at equal T and density, matching
the supplied public reference table. `Sres_PT_J_mol_K` additionally gives
the equal-T-and-pressure departure of Gross and Sadowski Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    xv, mv, sv, ev, K = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xv))
    p = _model(T, xv, mv, sv, ev, K)
    try
        eta = _select_root(p, P, phase)
        rho = eta * p.density_scale
        a, Z = _eos(p, eta)
        Z > 0.0 || throw(CalculationError("nonpositive compressibility factor"))
        h = COMPLEX_STEP * T
        aT = imag(_a_rhoT(complex(T, h), rho, xv, mv, sv, ev, K)) / h
        mu = _chemical(T, rho, xv, mv, sv, ev, K, a, Z)
        lnphi = mu .- log(Z)

        Ares = R * T * a
        Hres = R * T * (-T * aT + Z - 1.0)
        Sres = -R * (a + T * aT)
        SresPT = Sres + R * log(Z)
        Gres = R * T * (a + Z - 1.0 - log(Z))
        all(isfinite, (rho, a, Z, Ares, Hres, Sres, SresPT, Gres)) &&
            all(isfinite, lnphi) ||
            throw(CalculationError("nonfinite thermodynamic result"))

        return (T_K=T, P_Pa=P, rho_mol_m3=rho,
                rho_mass_kg_m3=rho * sum(xv .* masses) / 1000.0,
                eta=eta, Z=Z, Ares_J_mol=Ares, Hres_J_mol=Hres,
                Sres_J_mol_K=Sres, Sres_PT_J_mol_K=SresPT,
                Gres_J_mol=Gres, lnphi=lnphi, mu_res_RT=mu,
                converged=true, message="converged homogeneous state")
    catch e
        e isa CalculationError || rethrow()
        return _failed_state(T, P, length(xv), e.message)
    end
end

function _pure_saturation(T, m, sigma, epsilon)
    p = _model(T, [1.0], [m], [sigma], [epsilon], zeros(1, 1))
    turns = _turning_points(p)
    length(turns) >= 2 || return nothing
    upper = _pressure_eta(p, first(turns))
    lower = max(_pressure_eta(p, last(turns)), upper * 1.0e-12)
    upper > 0.0 && lower < upper || return nothing
    lower *= 1.0 + 1.0e-8
    upper *= 1.0 - 1.0e-8
    lower < upper || return nothing

    function difference(logP)
        P = exp(logP)
        roots = _roots(p, P, turns)
        length(roots) >= 2 ||
            throw(CalculationError("pure saturation lost distinct roots"))
        al, Zl = _eos(p, last(roots))
        av, Zv = _eos(p, first(roots))
        return al + Zl - 1.0 - log(Zl) -
               (av + Zv - 1.0 - log(Zv))
    end

    oldq = nothing
    oldf = 0.0
    for j in 0:72
        q = log(lower) + (log(upper) - log(lower)) * j / 72.0
        f = try
            difference(q)
        catch e
            e isa CalculationError || rethrow()
            oldq = nothing
            continue
        end
        if f == 0.0 || (oldq !== nothing && signbit(f) != signbit(oldf))
            qstar = f == 0.0 ? q : _bisect(difference, oldq, q)
            P = exp(qstar)
            roots = _roots(p, P, turns)
            return (P_Pa=P,
                    rho_liquid_mol_m3=last(roots) * p.density_scale,
                    rho_vapor_mol_m3=first(roots) * p.density_scale)
        end
        oldq, oldf = q, f
    end
    return nothing
end

# Used only to initialize equilibrium iteration when a pure component is
# supercritical. It is never used as a thermodynamic result.
function _volatility_guess(T, m, sigma, epsilon)
    Tc = epsilon * (1.276 + 0.5 * (m - 1.0) -
                    0.06 * (m - 1.0)^2)
    Tc = max(Tc, 0.5 * epsilon)
    Pc = 0.11 * R * max(epsilon, 1.0) /
         (NUMBER_FACTOR * m * sigma^3)
    return Pc * exp(clamp(5.0 * (1.0 - Tc / T), -60.0, 60.0))
end

function _sigmoid(q)
    if q >= 0.0
        t = exp(-q)
        return 1.0 / (1.0 + t)
    end
    t = exp(q)
    return t / (1.0 + t)
end

function _logit(y)
    return log(y) - log1p(-y)
end

function _failed_bubble(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_residual(q, T, x, m, sigma, epsilon, K, pl, turns_l)
    isfinite(q[1]) && isfinite(q[2]) &&
        abs(q[1]) < 600.0 && abs(q[2]) < 36.0 ||
        throw(CalculationError("bubble iteration left numerical domain"))
    P = exp(q[1])
    y1 = _sigmoid(q[2])
    y = [y1, 1.0 - y1]
    pv = _model(T, y, m, sigma, epsilon, K)
    el = _select_root(pl, P, "liquid", turns_l)
    ev = _select_root(pv, P, "vapor")
    rhol = el * pl.density_scale
    rhov = ev * pv.density_scale
    rhol > rhov * (1.0 + 1.0e-5) ||
        throw(CalculationError("bubble iteration has no distinct liquid and vapor"))
    al, Zl = _eos(pl, el)
    av, Zv = _eos(pv, ev)
    Zl > 0.0 && Zv > 0.0 ||
        throw(CalculationError("bubble iteration has nonpositive pressure"))
    mul = _chemical(T, rhol, x, m, sigma, epsilon, K, al, Zl)
    muv = _chemical(T, rhov, y, m, sigma, epsilon, K, av, Zv)
    lpl = mul .- log(Zl)
    lpv = muv .- log(Zv)
    residual = [log(x[i]) + lpl[i] - log(y[i]) - lpv[i] for i in 1:2]
    all(isfinite, residual) ||
        throw(CalculationError("nonfinite bubble residual"))
    result = (P_Pa=P, y_vapor=y, rho_liquid_mol_m3=rhol,
              rho_vapor_mol_m3=rhov, converged=true,
              fugacity_log_residual=residual,
              message="converged bubble point")
    return residual, result
end

function _try_bubble(q, args...)
    try
        return _bubble_residual(q, args...)
    catch e
        e isa CalculationError || rethrow()
        return nothing
    end
end

function _bubble_newton(initial, args...)
    q = copy(initial)
    current = _try_bubble(q, args...)
    current === nothing && return nothing
    for _ in 1:60
        r, result = current
        nr = maximum(abs, r)
        nr <= 1.0e-8 && return result
        J = zeros(2, 2)
        for k in 1:2
            found = false
            h = 2.0e-5
            for _ in 1:6
                qp, qm = copy(q), copy(q)
                qp[k] += h
                qm[k] -= h
                plus = _try_bubble(qp, args...)
                minus = _try_bubble(qm, args...)
                if plus !== nothing && minus !== nothing
                    J[:, k] = (plus[1] .- minus[1]) ./ (2.0 * h)
                    found = true
                elseif plus !== nothing
                    J[:, k] = (plus[1] .- r) ./ h
                    found = true
                elseif minus !== nothing
                    J[:, k] = (r .- minus[1]) ./ h
                    found = true
                end
                found && break
                h *= 0.25
            end
            found || return nothing
        end
        determinant = J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1]
        dscale = max(abs(J[1, 1] * J[2, 2]),
                     abs(J[1, 2] * J[2, 1]), 1.0e-12)
        isfinite(determinant) && abs(determinant) > 1.0e-12 * dscale ||
            return nothing
        step = [
            (-r[1] * J[2, 2] + J[1, 2] * r[2]) / determinant,
            (J[2, 1] * r[1] - J[1, 1] * r[2]) / determinant,
        ]
        step ./= max(abs(step[1]) / 2.0, abs(step[2]) / 3.0, 1.0)
        accepted = false
        weight = 1.0
        for _ in 1:20
            trialq = q .+ weight .* step
            trial = _try_bubble(trialq, args...)
            if trial !== nothing &&
                maximum(abs, trial[1]) < nr * (1.0 - 1.0e-4 * weight)
                q, current = trialq, trial
                accepted = true
                break
            end
            weight *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Compute an isothermal binary bubble point by equating both component
fugacities on distinct mechanically stable liquid and vapor branches.
Pure-composition endpoints use pure-fluid saturation. Failure, including
absence of a two-phase solution, returns `converged=false`.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    x, mv, sv, ev, K = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    try
        if x[1] == 0.0 || x[2] == 0.0
            i = x[1] == 0.0 ? 2 : 1
            sat = _pure_saturation(T, mv[i], sv[i], ev[i])
            sat === nothing && return _failed_bubble(
                "pure endpoint has no resolved saturation state")
            return (P_Pa=sat.P_Pa, y_vapor=copy(x),
                    rho_liquid_mol_m3=sat.rho_liquid_mol_m3,
                    rho_vapor_mol_m3=sat.rho_vapor_mol_m3,
                    converged=true, message="converged pure endpoint")
        end

        pl = _model(T, x, mv, sv, ev, K)
        turns_l = _turning_points(pl)
        volatilities = zeros(2)
        for i in 1:2
            sat = _pure_saturation(T, mv[i], sv[i], ev[i])
            volatilities[i] = sat === nothing ?
                _volatility_guess(T, mv[i], sv[i], ev[i]) : sat.P_Pa
        end
        P0 = sum(x .* volatilities)
        y0 = clamp(x[1] * volatilities[1] / P0, 1.0e-12, 1.0 - 1.0e-12)
        qy0 = _logit(y0)

        ymin_press = isempty(turns_l) ? 0.0 :
            max(0.0, _pressure_eta(pl, last(turns_l)))
        liquid_upper = _pressure_eta(pl, ETA_SEARCH_MAX)
        lower = max(P0 * 1.0e-12, ymin_press * (1.0 + 1.0e-6))

        starts = Tuple{Float64, Float64}[]
        for offset in (0.0, 1.0, -1.0, 3.0, -3.0)
            for factor in (1.0, 0.5, 2.0, 0.15, 5.0)
                push!(starts, (factor * P0, clamp(qy0 + offset, -30.0, 30.0)))
            end
        end
        for y in (0.01, 0.1, 0.5, 0.9, 0.99)
            push!(starts, (P0, _logit(y)))
        end

        for (guessP, guessqy) in starts
            y1 = _sigmoid(guessqy)
            pv = _model(T, [y1, 1.0 - y1], mv, sv, ev, K)
            turns_v = _turning_points(pv)
            vapor_upper = isempty(turns_v) ?
                _pressure_eta(pv, ETA_SEARCH_MAX) :
                _pressure_eta(pv, first(turns_v))
            upper = min(liquid_upper, vapor_upper) * (1.0 - 1.0e-6)
            upper > lower && upper > 0.0 || continue
            startP = clamp(guessP, lower, upper)
            result = _bubble_newton([log(startP), guessqy],
                T, x, mv, sv, ev, K, pl, turns_l)
            result === nothing || return result
        end
        return _failed_bubble(
            "no distinct two-phase bubble point converged from the bounded starts")
    catch e
        e isa CalculationError || rethrow()
        return _failed_bubble(e.message)
    end
end

end