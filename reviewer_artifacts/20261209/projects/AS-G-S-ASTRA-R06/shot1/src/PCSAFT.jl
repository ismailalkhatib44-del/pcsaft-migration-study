module PCSAFT

using LinearAlgebra

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_PER_MOLAR = N_A * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)

struct ConvergenceError <: Exception
    message::String
end
Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

# A scalar second-order forward derivative. d2 is the second derivative,
# not the coefficient of the quadratic Taylor term.
struct D2 <: Number
    v::Float64
    d1::Float64
    d2::Float64
end

D2(v::Real) = D2(Float64(v), 0.0, 0.0)

Base.:+(a::D2, b::D2) = D2(a.v + b.v, a.d1 + b.d1, a.d2 + b.d2)
Base.:+(a::D2, b::Real) = D2(a.v + b, a.d1, a.d2)
Base.:+(a::Real, b::D2) = b + a
Base.:-(a::D2) = D2(-a.v, -a.d1, -a.d2)
Base.:-(a::D2, b::D2) = a + (-b)
Base.:-(a::D2, b::Real) = a + (-b)
Base.:-(a::Real, b::D2) = a + (-b)

Base.:*(a::D2, b::D2) = D2(
    a.v * b.v,
    a.d1 * b.v + a.v * b.d1,
    a.d2 * b.v + 2.0 * a.d1 * b.d1 + a.v * b.d2,
)
Base.:*(a::D2, b::Real) = D2(a.v * b, a.d1 * b, a.d2 * b)
Base.:*(a::Real, b::D2) = b * a

Base.inv(a::D2) = D2(
    1.0 / a.v,
    -a.d1 / a.v^2,
    2.0 * a.d1^2 / a.v^3 - a.d2 / a.v^2,
)
Base.:/(a::D2, b::D2) = a * inv(b)
Base.:/(a::D2, b::Real) = D2(a.v / b, a.d1 / b, a.d2 / b)
Base.:/(a::Real, b::D2) = a * inv(b)

function Base.:^(a::D2, n::Integer)
    n == 0 && return D2(1.0)
    n == 1 && return a
    return D2(
        a.v^n,
        n * a.v^(n - 1) * a.d1,
        n * a.v^(n - 1) * a.d2 +
        n * (n - 1) * a.v^(n - 2) * a.d1^2,
    )
end

function Base.exp(a::D2)
    v = exp(a.v)
    return D2(v, v * a.d1, v * (a.d2 + a.d1^2))
end

Base.log(a::D2) = D2(
    log(a.v),
    a.d1 / a.v,
    a.d2 / a.v - (a.d1 / a.v)^2,
)

Base.log1p(a::D2) = D2(
    log1p(a.v),
    a.d1 / (1.0 + a.v),
    a.d2 / (1.0 + a.v) - (a.d1 / (1.0 + a.v))^2,
)

# Full-precision constants from Gross's supplied PERTPAR routine.
# Each row is (constant, first chain-length coefficient, second coefficient).
const AC = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646),
)

const BC = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675),
)

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _vector(v, name)
    v isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    a = Float64.(collect(v))
    all(isfinite, a) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _positive(v, name)
    v isa Real || throw(ArgumentError("$name must be a real number"))
    a = Float64(v)
    (isfinite(a) && a > 0.0) ||
        throw(ArgumentError("$name must be finite and positive"))
    return a
end

function _inputs(x, m, sigma, epsilon, kij)
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    (length(xx) == n && length(ss) == n && length(ee) == n) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v > 0.0, mm) ||
        throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0.0, ss) ||
        throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0.0, ee) ||
        throw(ArgumentError("epsilon_K must be nonnegative"))
    all(v -> v >= 0.0, xx) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(xx)
    (total > 0.0 && abs(total - 1.0) <= 1.0e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= total

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) ||
        throw(ArgumentError("kij must contain finite numbers"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-14 ||
            throw(ArgumentError("kij must have zero diagonal"))
        kk[i, i] = 0.0
        for j in 1:(i - 1)
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, Model(mm, ss, ee, kk)
end

function _masses(masses, n)
    w = _vector(masses, "molar_mass_g_mol")
    length(w) == n ||
        throw(ArgumentError("molar mass vector has the wrong length"))
    all(v -> v > 0.0, w) ||
        throw(ArgumentError("molar masses must be positive"))
    return w
end

# This routine intentionally does not normalize x: independent mole-fraction
# derivatives in Appendix A must be taken before applying the projection
# sum(x_i * da/dx_i).
function _prepare(T, x, model::Model)
    n = length(x)
    d = [
        model.sigma[i] *
        (1.0 - 0.12 * exp(-3.0 * model.epsilon[i] / T))
        for i in 1:n
    ]

    mb = 0.0
    s1 = 0.0
    s2 = 0.0
    s3 = 0.0
    for i in 1:n
        xm = x[i] * model.m[i]
        mb += xm
        s1 += xm * d[i]
        s2 += xm * d[i]^2
        s3 += xm * d[i]^3
    end
    c0 = (pi / 6.0) * mb
    c1 = (pi / 6.0) * s1
    c2 = (pi / 6.0) * s2
    c3 = (pi / 6.0) * s3

    order1 = 0.0
    order2 = 0.0
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2.0
        eij = sqrt(model.epsilon[i]) * sqrt(model.epsilon[j]) *
              (1.0 - model.kij[i, j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        reduced = eij / T
        order1 += weight * reduced
        order2 += weight * reduced^2
    end

    f1 = 1.0 - 1.0 / mb
    f2 = f1 * (1.0 - 2.0 / mb)
    aa = ntuple(k -> AC[k][1] + f1 * AC[k][2] + f2 * AC[k][3], 7)
    bb = ntuple(k -> BC[k][1] + f1 * BC[k][2] + f2 * BC[k][3], 7)

    return (
        x=x, m=model.m, d=d, mb=mb,
        c0=c0, c1=c1, c2=c2, c3=c3,
        order1=order1, order2=order2, aa=aa, bb=bb,
    )
end

# Reduced residual molar Helmholtz energy a = Ares/(R*T).
# Algebraic cancellation of density factors in A.6 makes eta=0 regular.
function _helmholtz(eta, c)
    w = 1.0 - eta
    alpha = c.c1 * c.c2 / (c.c0 * c.c3)
    beta = c.c2^3 / (c.c0 * c.c3^2)
    ahs = 3.0 * alpha * eta / w +
          beta * eta / w^2 +
          (beta - 1.0) * log1p(-eta)
    ahc = c.mb * ahs

    for i in eachindex(c.x)
        q = 0.5 * c.d[i] * (c.c2 / c.c3) * eta
        gminus1 = eta / w + 3.0 * q / w^2 + 2.0 * q^2 / w^3
        ahc -= c.x[i] * (c.m[i] - 1.0) * log1p(gminus1)
    end

    i1 = c.aa[7]
    i2 = c.bb[7]
    for k in 6:-1:1
        i1 = i1 * eta + c.aa[k]
        i2 = i2 * eta + c.bb[k]
    end

    # Corrected A.11: the entire expression is inverted.
    denominator = 1.0 +
        c.mb * (8.0 * eta - 2.0 * eta^2) / w^4 +
        (1.0 - c.mb) *
        (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 - 2.0 * eta^4) /
        (w * (2.0 - eta))^2
    C1 = 1.0 / denominator
    number_density = eta / c.c3

    adisp = -2.0 * pi * number_density * i1 * c.order1 -
            pi * number_density * c.mb * C1 * i2 * c.order2
    return ahc + adisp
end

function _pressure_at_eta(T, eta, c)
    a = _helmholtz(D2(eta, 1.0, 0.0), c)
    Z = 1.0 + eta * a.d1
    volume_factor = c.c3 * NUMBER_PER_MOLAR
    rho = eta / volume_factor
    P = R * T * rho * Z
    dp = R * T / volume_factor *
         (1.0 + 2.0 * eta * a.d1 + eta^2 * a.d2)
    return (eta=eta, rho=rho, P=P, Z=Z, a=a.v, dp=dp)
end

# Residual chemical potentials divided by R*T, at fixed T and volume.
# These remain usable when the trial pressure is negative during iteration.
function _chemical(T, eta, x, model, c=_prepare(T, x, model))
    s = _pressure_at_eta(T, eta, c)
    nr = eta / c.c3
    gx = Vector{Float64}(undef, length(x))
    for k in eachindex(x)
        xd = [
            D2(x[j], j == k ? 1.0 : 0.0, 0.0)
            for j in eachindex(x)
        ]
        cx = _prepare(T, xd, model)
        gx[k] = _helmholtz(nr * cx.c3, cx).d1
    end
    weighted = sum(x .* gx)
    mu = [s.a + s.Z - 1.0 + gx[k] - weighted for k in eachindex(x)]
    return merge(s, (mu=mu,))
end

function _bisect(f, lo, hi; xtol=2.0e-14)
    flo = f(lo)
    fhi = f(hi)
    flo == 0.0 && return lo
    fhi == 0.0 && return hi
    signbit(flo) != signbit(fhi) ||
        throw(ConvergenceError("scalar root is not bracketed"))
    for iteration in 1:100
        mid = (lo + hi) / 2.0
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during root isolation"))
        if fm == 0.0 || hi - lo <= xtol
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2.0
end

function _minimum(f, lo, hi)
    g = (sqrt(5.0) - 1.0) / 2.0
    u = hi - g * (hi - lo)
    v = lo + g * (hi - lo)
    fu = f(u)
    fv = f(v)
    for iteration in 1:52
        if fu <= fv
            hi = v
            v = u
            fv = fu
            u = hi - g * (hi - lo)
            fu = f(u)
        else
            lo = u
            u = v
            fu = fv
            v = lo + g * (hi - lo)
            fv = f(v)
        end
    end
    return fu <= fv ? u : v
end

function _deduplicate(a; atol=1.0e-11)
    sort!(a)
    out = Float64[]
    for v in a
        if isempty(out) || abs(v - out[end]) > atol
            push!(out, v)
        end
    end
    return out
end

# Isolate increasing-pressure intervals using spinodals. In addition to
# sign changes, refine sampled local extrema of dP/deta to resolve narrow
# subcritical loops whose two spinodals lie within a single grid interval.
function _intervals(T, c)
    grid = sort!(unique!(vcat(
        [0.0],
        exp.(range(log(1.0e-14), log(0.05); length=140)),
        collect(range(1.0e-4, ETA_MAX; length=900)),
    )))
    slope(e) = _pressure_at_eta(T, e, c).dp
    values = [slope(e) for e in grid]
    all(isfinite, values) ||
        throw(ConvergenceError("nonfinite EOS values in density search"))
    stationary = Float64[]

    for k in 1:(length(grid) - 1)
        values[k] == 0.0 && push!(stationary, grid[k])
        if signbit(values[k]) != signbit(values[k + 1])
            push!(stationary, _bisect(slope, grid[k], grid[k + 1]))
        end
    end

    for k in 2:(length(grid) - 1)
        left, middle, right = values[k - 1], values[k], values[k + 1]
        if left > 0.0 && middle > 0.0 && right > 0.0 &&
           middle <= left && middle <= right
            e = _minimum(slope, grid[k - 1], grid[k + 1])
            if slope(e) < 0.0
                push!(stationary, _bisect(slope, grid[k - 1], e))
                push!(stationary, _bisect(slope, e, grid[k + 1]))
            end
        elseif left < 0.0 && middle < 0.0 && right < 0.0 &&
               middle >= left && middle >= right
            e = _minimum(v -> -slope(v), grid[k - 1], grid[k + 1])
            if slope(e) > 0.0
                push!(stationary, _bisect(slope, grid[k - 1], e))
                push!(stationary, _bisect(slope, e, grid[k + 1]))
            end
        end
    end

    stationary = _deduplicate(
        [e for e in stationary if 0.0 < e < ETA_MAX],
    )
    bounds = vcat([0.0], stationary, [ETA_MAX])
    intervals = NTuple{4,Float64}[]
    for k in 1:(length(bounds) - 1)
        lo, hi = bounds[k], bounds[k + 1]
        if slope((lo + hi) / 2.0) > 0.0
            plo = _pressure_at_eta(T, lo, c).P
            phi = _pressure_at_eta(T, hi, c).P
            if isfinite(plo) && isfinite(phi) && phi > plo
                push!(intervals, (lo, hi, plo, phi))
            end
        end
    end
    return intervals
end

function _root_in_interval(T, P, c, interval)
    lo, hi, plo, phi = interval
    tolerance = max(1.0e-7, 2.0e-11 * P)
    if lo > 0.0 && abs(plo - P) <= tolerance
        return _pressure_at_eta(T, lo, c)
    end
    if abs(phi - P) <= tolerance
        return _pressure_at_eta(T, hi, c)
    end

    ideal_eta = P * c.c3 * NUMBER_PER_MOLAR / (R * T)
    eta = lo == 0.0 && lo < ideal_eta < hi ?
          ideal_eta : (lo + hi) / 2.0
    best = _pressure_at_eta(T, eta, c)
    for iteration in 1:120
        s = _pressure_at_eta(T, eta, c)
        error = s.P - P
        if abs(error) < abs(best.P - P)
            best = s
        end
        if isfinite(error) && abs(error) <= tolerance && s.rho > 0.0
            return s
        end
        if !isfinite(error)
            throw(ConvergenceError("nonfinite pressure during density solve"))
        end
        if error > 0.0
            hi = eta
        else
            lo = eta
        end
        candidate = eta - error / s.dp
        if !isfinite(candidate) || !(lo < candidate < hi)
            candidate = (lo + hi) / 2.0
        end
        candidate == eta && break
        eta = candidate
    end
    if best.rho > 0.0 && abs(best.P - P) <= max(1.0e-5, 1.0e-8 * P)
        return best
    end
    throw(ConvergenceError("density root did not meet the pressure tolerance"))
end

function _roots(T, P, c, intervals=_intervals(T, c))
    roots = NamedTuple[]
    tolerance = max(1.0e-7, 2.0e-11 * P)
    for interval in intervals
        lo, hi, plo, phi = interval
        if P >= plo - tolerance && P <= phi + tolerance
            s = _root_in_interval(T, P, c, interval)
            if s.Z > 0.0 &&
               (isempty(roots) || abs(s.eta - roots[end].eta) > 1.0e-11)
                push!(roots, s)
            end
        end
    end
    isempty(roots) &&
        throw(ConvergenceError(
            "no mechanically stable density root below close packing",
        ))
    return roots
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the non-associating PC-SAFT EOS at a prescribed molar density.
Zero density is allowed and returns the exact ideal-gas limit. Pressure
may be negative for an imposed density inside a metastable/unstable region.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real ||
        throw(ArgumentError("rho_mol_m3 must be a real number"))
    rho = Float64(rho_mol_m3)
    (isfinite(rho) && rho >= 0.0) ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    c = _prepare(T, xx, model)
    eta = rho * NUMBER_PER_MOLAR * c.c3
    (isfinite(eta) && 0.0 <= eta <= ETA_MAX) ||
        throw(DomainError(eta, "density exceeds the supported packing range"))
    s = _pressure_at_eta(T, eta, c)
    all(isfinite, (s.P, s.Z, s.a, s.dp)) ||
        throw(ConvergenceError("nonfinite fixed-density result"))
    return (
        P_Pa=s.P,
        Z=s.Z,
        Ares_J_mol=R * T * s.a,
        rho_mol_m3=rho,
        eta=eta,
        dP_drho_Pa_m3_mol=s.dp * c.c3 * NUMBER_PER_MOLAR,
        converged=true,
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

`phase` is "vapor", "liquid", or "stable". Vapor/liquid choose the smallest/
largest mechanically stable density root. Stable minimizes molar Gibbs
energy among those homogeneous roots at the specified composition.

`Sres_J_mol_K` uses an ideal gas at the same temperature and molar density,
matching the supplied public entropy column. `Sres_TP_J_mol_K` uses an
ideal gas at the same temperature and pressure (Appendix A.47-A.48).
"""
function evaluate_state(
    T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase,
)
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    xx, model = _inputs(x, m, sigma_A, epsilon_K, kij)
    masses = _masses(molar_mass_g_mol, length(xx))
    (phase isa AbstractString || phase isa Symbol) ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    branch = lowercase(String(phase))
    branch in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))

    c = _prepare(T, xx, model)
    roots = _roots(T, P, c)
    selected = if branch == "vapor"
        roots[1]
    elseif branch == "liquid"
        roots[end]
    else
        g = [s.a + s.Z - 1.0 - log(s.Z) for s in roots]
        roots[argmin(g)]
    end
    s = _chemical(T, selected.eta, xx, model, c)
    lnphi = s.mu .- log(s.Z)

    # Differentiate at fixed molar density, not fixed packing fraction.
    ct = _prepare(D2(T, 1.0, 0.0), xx, model)
    nr = s.rho * NUMBER_PER_MOLAR
    aT = _helmholtz(nr * ct.c3, ct).d1

    A = R * T * s.a
    H = R * T * (-T * aT + s.Z - 1.0)
    # A.47 distinguishes the two ideal-gas entropy reference states.
    # The public entropy column uses the same-T, same-density reference.
    S = R * (-T * aT - s.a)
    S_TP = S + R * log(s.Z)
    G = R * T * (s.a + s.Z - 1.0 - log(s.Z))
    all(isfinite, (A, H, S, S_TP, G, s.rho, s.Z)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite homogeneous-state properties"))

    return (
        rho_mol_m3=s.rho,
        rho_kg_m3=s.rho * sum(xx .* masses) / 1000.0,
        P_Pa=s.P,
        Z=s.Z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_TP_J_mol_K=S_TP,
        Gres_J_mol=G,
        lnphi=lnphi,
        eta=s.eta,
        dP_drho_Pa_m3_mol=s.dp * c.c3 * NUMBER_PER_MOLAR,
        pressure_residual_Pa=s.P - P,
        phase=branch,
        density_roots_mol_m3=[v.rho for v in roots],
        converged=true,
    )
end

function _bubble_failure(message)
    return (
        P_Pa=NaN,
        y_vapor=Float64[],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        converged=false,
        message=message,
    )
end

function _bubble_result(P, y, liquid, vapor, residual)
    return (
        P_Pa=P,
        y_vapor=copy(y),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        converged=true,
        pressure_residual_Pa=liquid.P - vapor.P,
        log_fugacity_residual=residual,
        message="distinct mechanically stable phases satisfy equilibrium",
    )
end

# Pure saturation also handles zero/one binary composition endpoints.
function _pure_bubble(T, x, model, c, intervals)
    length(intervals) >= 2 ||
        return _bubble_failure("no distinct vapor and liquid branches")
    lower = max(0.0, intervals[end][3])
    upper = intervals[1][4]
    upper > lower && upper > 0.0 ||
        return _bubble_failure("no positive-pressure coexistence interval")

    width = upper - lower
    pmin = lower > 0.0 ? lower + 1.0e-9 * width :
           max(upper * 1.0e-12, 1.0e-9)
    pmax = upper - 1.0e-9 * width
    pmin < pmax ||
        return _bubble_failure("coexistence interval is numerically unresolved")

    function residual(logP)
        P = exp(logP)
        roots = _roots(T, P, c, intervals)
        length(roots) >= 2 || return nothing
        vapor, liquid = roots[1], roots[end]
        liquid.rho > vapor.rho * (1.0 + 1.0e-4) || return nothing
        f = liquid.a + liquid.Z - 1.0 - log(liquid.Z) -
            (vapor.a + vapor.Z - 1.0 - log(vapor.Z))
        return (f=f, P=P, liquid=liquid, vapor=vapor)
    end

    grid = sort!(unique!(vcat(
        collect(range(log(pmin), log(pmax); length=90)),
        log.(collect(range(pmin, pmax; length=45))),
    )))
    previous = nothing
    previous_logP = NaN
    for lp in grid
        value = try
            residual(lp)
        catch e
            e isa ConvergenceError || rethrow()
            nothing
        end
        value === nothing && continue
        if abs(value.f) <= 1.0e-10
            return _bubble_result(
                value.P, x, value.liquid, value.vapor, abs(value.f),
            )
        end
        if previous !== nothing && signbit(previous.f) != signbit(value.f)
            lo, hi = previous_logP, lp
            flo = previous.f
            best = value
            for iteration in 1:85
                mid = (lo + hi) / 2.0
                current = residual(mid)
                current === nothing &&
                    return _bubble_failure("coexisting roots merged")
                best = current
                if abs(current.f) <= 1.0e-11 || hi - lo <= 1.0e-12
                    break
                end
                if signbit(current.f) == signbit(flo)
                    lo = mid
                    flo = current.f
                else
                    hi = mid
                end
            end
            if abs(best.f) <= 1.0e-7
                return _bubble_result(
                    best.P, x, best.liquid, best.vapor, abs(best.f),
                )
            end
        end
        previous = value
        previous_logP = lp
    end
    return _bubble_failure("pure saturation fugacity equality was not bracketed")
end

function _logistic_pair(w)
    if w >= 0.0
        t = exp(-w)
        return [1.0 / (1.0 + t), t / (1.0 + t)]
    else
        t = exp(w)
        return [t / (1.0 + t), 1.0 / (1.0 + t)]
    end
end

function _logsumexp(v)
    top = maximum(v)
    return top + log(sum(exp.(v .- top)))
end

# Unknowns: log(eta_liquid), log(eta_vapor), log(y1/y2).
# Equality is written using chemical potentials at density, so negative
# trial pressures do not require evaluating log(Z).
function _bubble_residual(q, T, x, model, cl)
    all(isfinite, q) || return nothing
    (-700.0 < q[1] < log(ETA_MAX) &&
     -700.0 < q[2] < log(ETA_MAX) &&
     abs(q[3]) < 700.0) || return nothing
    el, ev = exp(q[1]), exp(q[2])
    y = _logistic_pair(q[3])
    cv = _prepare(T, y, model)
    liquid = _chemical(T, el, x, model, cl)
    vapor = _chemical(T, ev, y, model, cv)
    logrho = log(liquid.rho) - log(vapor.rho)
    f = [
        liquid.Z - (vapor.rho / liquid.rho) * vapor.Z,
        log(x[1]) - log(y[1]) + logrho + liquid.mu[1] - vapor.mu[1],
        log(x[2]) - log(y[2]) + logrho + liquid.mu[2] - vapor.mu[2],
    ]
    all(isfinite, f) &&
        all(isfinite, (liquid.P, vapor.P, liquid.dp, vapor.dp)) ||
        return nothing
    return (f=f, liquid=liquid, vapor=vapor, y=y)
end

function _bubble_acceptable(s)
    P = (s.liquid.P + s.vapor.P) / 2.0
    return P > 0.0 &&
        s.liquid.dp > 0.0 && s.vapor.dp > 0.0 &&
        s.liquid.rho > s.vapor.rho * (1.0 + 1.0e-4) &&
        abs(s.liquid.P - s.vapor.P) <= max(1.0e-4, 1.0e-7 * P) &&
        maximum(abs, s.f[2:3]) <= 1.0e-8 &&
        abs(s.f[1]) <= 1.0e-8
end

function _newton_bubble(seed, T, x, model, cl)
    q = copy(seed)
    for iteration in 1:90
        s = _bubble_residual(q, T, x, model, cl)
        s === nothing && return nothing
        _bubble_acceptable(s) && return s

        J = Matrix{Float64}(undef, 3, 3)
        for j in 1:3
            h = 1.0e-5
            qp, qm = copy(q), copy(q)
            qp[j] += h
            qm[j] -= h
            sp = _bubble_residual(qp, T, x, model, cl)
            sm = _bubble_residual(qm, T, x, model, cl)
            if sp !== nothing && sm !== nothing
                J[:, j] = (sp.f - sm.f) / (2.0 * h)
            elseif sp !== nothing
                J[:, j] = (sp.f - s.f) / h
            elseif sm !== nothing
                J[:, j] = (s.f - sm.f) / h
            else
                return nothing
            end
        end
        all(isfinite, J) || return nothing

        merit = sum(abs2, s.f)
        accepted = false
        for damping in (0.0, 1.0e-6, 1.0e-3, 0.1)
            step = try
                if damping == 0.0
                    -(J \ s.f)
                else
                    -((transpose(J) * J + damping * I) \
                      (transpose(J) * s.f))
                end
            catch e
                (e isa SingularException || e isa LAPACKException) || rethrow()
                fill(NaN, 3)
            end
            all(isfinite, step) || continue
            factor = max(
                1.0, abs(step[1]) / 0.7,
                abs(step[2]) / 1.5, abs(step[3]) / 3.0,
            )
            step ./= factor
            lambda = 1.0
            for backtrack in 1:22
                trialq = q + lambda * step
                trial = _bubble_residual(trialq, T, x, model, cl)
                if trial !== nothing &&
                   trial.liquid.rho > trial.vapor.rho * (1.0 + 1.0e-6) &&
                   sum(abs2, trial.f) < merit * (1.0 - 1.0e-4 * lambda)
                    q = trialq
                    accepted = true
                    break
                end
                lambda *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

function _seed_from_liquid(T, eta, x, model, cl)
    liquid = _chemical(T, eta, x, model, cl)
    weights = log.(x) + liquid.mu
    all(isfinite, weights) || return nothing
    total = _logsumexp(weights)
    y = max.(exp.(weights .- total), 1.0e-300)
    y ./= sum(y)
    cv = _prepare(T, y, model)

    # Ideal-vapor estimate f_i^L = x_i*rho_L*R*T*exp(mu_i^res/RT).
    logrhov = min(
        log(liquid.rho) + total,
        log(0.65 * liquid.rho),
        log(0.65 * ETA_MAX / (cv.c3 * NUMBER_PER_MOLAR)),
    )
    logrhov = max(logrhov, -650.0)
    ev = exp(logrhov) * cv.c3 * NUMBER_PER_MOLAR
    (0.0 < ev < ETA_MAX) || return nothing
    return [log(eta), log(ev), log(y[1]) - log(y[2])]
end

# Re-solve both pressures and verify that the candidate uses the intended
# liquid and vapor roots. This rejects the homogeneous zero-residual family.
function _verify_bubble(s, T, x, model, cl, intervals_l)
    P = (s.liquid.P + s.vapor.P) / 2.0
    cv = _prepare(T, s.y, model)
    rl = _roots(T, P, cl, intervals_l)
    rv = _roots(T, P, cv)
    liquid = _chemical(T, rl[end].eta, x, model, cl)
    vapor = _chemical(T, rv[1].eta, s.y, model, cv)
    abs(log(liquid.rho / s.liquid.rho)) <= 3.0e-5 || return nothing
    abs(log(vapor.rho / s.vapor.rho)) <= 3.0e-5 || return nothing
    liquid.rho > vapor.rho * (1.0 + 1.0e-4) || return nothing
    liquid.dp > 0.0 && vapor.dp > 0.0 || return nothing
    f = log.(x) - log.(s.y) .+
        (log(liquid.rho) - log(vapor.rho)) .+
        liquid.mu .- vapor.mu
    residual = maximum(abs, f)
    residual <= 3.0e-7 || return nothing
    return _bubble_result(P, s.y, liquid, vapor, residual)
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary vapor-liquid bubble point. Pure fluids and binary endpoints
are also accepted. Failure to find distinct equilibrated phases returns
`converged=false`; invalid inputs throw ArgumentError.
"""
function bubble_point(
    T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij,
)
    T = _positive(T_K, "T_K")
    x, model = _inputs(x_liquid, m, sigma_A, epsilon_K, kij)
    _masses(molar_mass_g_mol, length(x))
    cl = _prepare(T, x, model)

    intervals_l = try
        _intervals(T, cl)
    catch e
        e isa ConvergenceError || rethrow()
        return _bubble_failure(e.message)
    end

    if length(x) == 1 || any(iszero, x)
        return _pure_bubble(T, x, model, cl, intervals_l)
    end

    seeds = Vector{Float64}[]
    scale = R * T / (cl.c3 * NUMBER_PER_MOLAR)

    # Use several actual liquid roots at different pressure scales.
    for fraction in (1.0e-4, 1.0e-3, 0.01, 0.05, 0.15, 0.4, 1.0e-6)
        candidate = try
            roots = _roots(T, scale * fraction, cl, intervals_l)
            _seed_from_liquid(T, roots[end].eta, x, model, cl)
        catch e
            (e isa ConvergenceError || e isa DomainError) || rethrow()
            nothing
        end
        candidate !== nothing && push!(seeds, candidate)
    end

    # Dense starts also permit coexistence when the fixed liquid
    # composition itself does not exhibit a van der Waals loop.
    for eta in (0.45, 0.35, 0.25, 0.55, 0.15, 0.62)
        candidate = _seed_from_liquid(T, eta, x, model, cl)
        candidate !== nothing && push!(seeds, candidate)
    end

    for pass in 1:3
        for initial in seeds
            seed = copy(initial)
            if pass == 2
                seed[2] -= log(10.0)
            elseif pass == 3
                seed[3] = log(x[1]) - log(x[2])
                seed[2] -= log(2.0)
            end
            candidate = _newton_bubble(seed, T, x, model, cl)
            candidate === nothing && continue
            verified = try
                _verify_bubble(candidate, T, x, model, cl, intervals_l)
            catch e
                e isa ConvergenceError || rethrow()
                nothing
            end
            verified !== nothing && return verified
        end
    end

    return _bubble_failure(
        "no distinct bubble point converged; the temperature may be " *
        "outside the coexistence region or too close to a critical point",
    )
end

end