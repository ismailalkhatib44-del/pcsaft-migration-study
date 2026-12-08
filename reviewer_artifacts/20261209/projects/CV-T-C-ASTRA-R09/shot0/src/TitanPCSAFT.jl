module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, ConvergenceError
export R, AVOGADRO, BOLTZMANN

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1e-10)
const COMPLEX_STEP = 1e-20

# Each row is (coefficient independent of m, first correction, second correction).
# Gross and Sadowski (2001), Table 1.
const A_COEFFICIENTS = (
    (0.9105631445, -0.3084016918, -0.0906148351),
    (0.6361281449, 0.1860531159, 0.4527842806),
    (2.6861347891, -2.5030047259, 0.5962700728),
    (-26.547362491, 21.419793629, -1.7241829131),
    (97.759208784, -65.255885330, -4.1302112531),
    (-159.59154087, 83.318680481, 13.776631870),
    (91.297774084, -33.746922930, -8.6728470368)
)

const B_COEFFICIENTS = (
    (0.7240946941, -0.5755498075, 0.0976883116),
    (2.2382791861, 0.6995095521, -0.2557574982),
    (-4.0025849485, 3.8925673390, -9.1558561530),
    (-21.003576815, -17.215471648, 20.642075974),
    (26.855641363, 192.67226447, -38.804430052),
    (206.55133841, -161.82646165, 93.626774077),
    (-355.60235612, -165.20769346, -29.666905585)
)

struct ConvergenceError <: Exception
    message::String
end

Base.showerror(io::IO, e::ConvergenceError) = print(io, e.message)

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function _vector(value, n, label; positive=false, nonnegative=false)
    value isa AbstractVector ||
        throw(ArgumentError("$label must be a vector"))
    length(value) == n ||
        throw(DimensionMismatch("$label must have length $n"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$label must be finite"))
    if positive
        all(t -> t > 0, v) ||
            throw(ArgumentError("$label must be positive"))
    elseif nonnegative
        all(t -> t >= 0, v) ||
            throw(ArgumentError("$label must be nonnegative"))
    end
    return v
end

function _parameters(x, m, sigma_A, epsilon_K, kij)
    x isa AbstractVector || throw(ArgumentError("x must be a vector"))
    n = length(x)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are supported"))
    xx = _vector(x, n, "x"; nonnegative=true)
    sx = sum(xx)
    abs(sx - 1.0) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    mm = _vector(m, n, "m"; positive=true)
    ss = _vector(sigma_A, n, "sigma_A"; positive=true)
    ee = _vector(epsilon_K, n, "epsilon_K"; nonnegative=true)
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    kk = Float64.(collect(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1e-12, rtol=1e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return xx, mm, ss, ee, kk
end

function _phase_name(phase)
    phase isa AbstractString ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    p = lowercase(strip(phase))
    p in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    return p
end

function _coefficients(mbar, table)
    c1 = (mbar - 1) / mbar
    c2 = c1 * (mbar - 2) / mbar
    return [row[1] + c1 * row[2] + c2 * row[3] for row in table]
end

# This function deliberately accepts complex T or unconstrained complex x.
# Its derivatives are taken at fixed molecular/molar density, not fixed eta.
function _isotherm(T, x, m, sigma, epsilon, kij)
    n = length(x)
    d = [sigma[i] * (1 - 0.12 * exp(-3 * epsilon[i] / T))
         for i in 1:n]
    q0 = sum(x[i] * m[i] for i in 1:n)
    q1 = sum(x[i] * m[i] * d[i] for i in 1:n)
    q2 = sum(x[i] * m[i] * d[i]^2 for i in 1:n)
    q3 = sum(x[i] * m[i] * d[i]^3 for i in 1:n)

    s1 = zero(T + x[1])
    s2 = zero(s1)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2
        eij_T = sqrt(epsilon[i] * epsilon[j]) * (1 - kij[i, j]) / T
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        s1 += weight * eij_T
        s2 += weight * eij_T^2
    end

    return (
        T=T,
        B=(pi / 6) * NUMBER_DENSITY_FACTOR * q3,
        mbar=q0,
        r1=q1 * q2 / (q0 * q3),
        r2=q2^3 / (q0 * q3^2),
        contact=[di * q2 / q3 for di in d],
        chain=[x[i] * (m[i] - 1) for i in 1:n],
        ac=_coefficients(q0, A_COEFFICIENTS),
        bc=_coefficients(q0, B_COEFFICIENTS),
        D1=12 * s1 / q3,
        D2=6 * q0 * s2 / q3
    )
end

function _check_isotherm(c)
    values = (c.B, c.mbar, c.r1, c.r2, c.D1, c.D2)
    all(isfinite, values) && c.B > 0 &&
        all(isfinite, c.contact) && all(isfinite, c.chain) &&
        all(isfinite, c.ac) && all(isfinite, c.bc) ||
        throw(ConvergenceError("parameters exceed the numerical range of the EOS"))
    return c
end

# Horner evaluation of I(eta) and d[eta I(eta)]/deta.
function _integral(coeff, eta)
    value = coeff[7]
    derivative = 7 * coeff[7]
    for k in 6:-1:1
        value = value * eta + coeff[k]
        derivative = derivative * eta + k * coeff[k]
    end
    return value, derivative
end

# Returns reduced residual Helmholtz energy a = Ares/(RT) and total Z.
# Moment ratios remove all apparent singularities at zero density.
function _eos(c, eta)
    u = 1 - eta
    u2 = u * u
    u3 = u2 * u
    u4 = u2 * u2

    ahs = 3 * eta * c.r1 / u + eta * c.r2 / u2 +
          (c.r2 - 1) * log1p(-eta)
    zhs = eta / u + 3 * eta * c.r1 / u2 +
          c.r2 * eta^2 * (3 - eta) / u3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.chain)
        h = c.contact[i]
        gm1 = eta / u + 1.5 * h * eta / u2 +
              0.5 * h^2 * eta^2 / u3
        rho_dg = eta / u2 +
                 (h / 2) * (3 * eta / u2 + 6 * eta^2 / u3) +
                 (h^2 / 4) * (4 * eta^2 / u3 + 6 * eta^3 / u4)
        ahc -= c.chain[i] * log1p(gm1)
        zhc -= c.chain[i] * rho_dg / (1 + gm1)
    end

    c1 = inv(1 + c.mbar * (8 * eta - 2 * eta^2) / u4 +
             (1 - c.mbar) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u2 * (2 - eta)^2))

    c2 = -c1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / (u4 * u) +
        (1 - c.mbar) *
        (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (u3 * (2 - eta)^3)
    )

    i1, j1 = _integral(c.ac, eta)
    i2, j2 = _integral(c.bc, eta)
    adisp = -eta * (c.D1 * i1 + c.D2 * c1 * i2)
    zdisp = -eta * (c.D1 * j1 + c.D2 * (c1 * j2 + c2 * eta * i2))
    return ahc + adisp, 1 + zhc + zdisp
end

function _phat(c, eta)
    _, z = _eos(c, eta)
    return eta * z
end

# Analytic-function complex-step derivative: d(eta Z)/deta.
function _slope(c, eta)
    h = COMPLEX_STEP
    ec = complex(eta, h)
    _, z = _eos(c, ec)
    return imag(ec * z) / h
end

function _sorted_distinct(v)
    sort!(v)
    out = Float64[]
    for t in v
        if isempty(out) ||
           abs(t - out[end]) > 1e-10 * max(abs(t), abs(out[end]), 1e-14)
            push!(out, t)
        end
    end
    return out
end

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ConvergenceError("internal root bracket does not enclose a zero"))
    for _ in 1:100
        mid = (a + b) / 2
        fm = f(mid)
        isfinite(fm) ||
            throw(ConvergenceError("nonfinite value during root refinement"))
        if fm == 0 || b - a <= 8 * eps(Float64) * max(abs(mid), 1e-15)
            return mid
        end
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return (a + b) / 2
end

function _golden_minimum(f, a, b)
    ratio = (sqrt(5.0) - 1) / 2
    c = b - ratio * (b - a)
    d = a + ratio * (b - a)
    fc, fd = f(c), f(d)
    for _ in 1:55
        if fc < fd
            b, d, fd = d, c, fc
            c = b - ratio * (b - a)
            fc = f(c)
        else
            a, c, fc = c, d, fd
            d = a + ratio * (b - a)
            fd = f(d)
        end
    end
    return fc < fd ? (c, fc) : (d, fd)
end

# Partition the isotherm at mechanical spinodals. The logarithmic part resolves
# dilute roots; local minimum refinement resolves narrow near-critical loops.
function _topology(c)
    grid = vcat(
        [0.0],
        exp.(range(log(1e-14), log(0.01); length=70)),
        collect(range(0.012, ETA_MAX; length=380))
    )
    slopes = [_slope(c, e) for e in grid]
    all(isfinite, slopes) ||
        throw(ConvergenceError("nonfinite pressure derivative on density domain"))

    additions = Float64[]
    for i in 2:(length(grid) - 1)
        if 0 < slopes[i] < 0.25 &&
           slopes[i] <= slopes[i - 1] && slopes[i] <= slopes[i + 1]
            e, f = _golden_minimum(t -> _slope(c, t), grid[i - 1], grid[i + 1])
            if isfinite(f) && f < 0
                push!(additions, e)
            end
        end
    end
    if !isempty(additions)
        append!(grid, additions)
        sort!(grid)
        slopes = [_slope(c, e) for e in grid]
    end

    extrema = Float64[]
    for i in 1:(length(grid) - 1)
        a, b = grid[i], grid[i + 1]
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0
            push!(extrema, a)
        elseif signbit(fa) != signbit(fb)
            push!(extrema, _bisect_zero(t -> _slope(c, t), a, b))
        end
    end
    return _sorted_distinct(vcat([0.0], extrema, [ETA_MAX]))
end

function _pressure_root(c, target, lo, hi)
    flo = _phat(c, lo) - target
    fhi = _phat(c, hi) - target
    flo == 0 && return lo
    fhi == 0 && return hi
    eta = (lo + hi) / 2

    for _ in 1:120
        f = _phat(c, eta) - target
        isfinite(f) ||
            throw(ConvergenceError("nonfinite pressure during density solution"))
        if abs(f) <= 2e-13 * max(abs(target), 1e-24)
            return eta
        end

        if signbit(f) == signbit(flo)
            lo, flo = eta, f
        else
            hi, fhi = eta, f
        end
        width = hi - lo
        if width <= 8 * eps(Float64) * max(abs(eta), 1e-15)
            return (lo + hi) / 2
        end

        slope = _slope(c, eta)
        candidate = eta - f / slope
        if !isfinite(candidate) ||
           candidate <= lo + 0.05 * width || candidate >= hi - 0.05 * width
            candidate = (lo + hi) / 2
        end
        eta = candidate
    end
    throw(ConvergenceError("density root refinement exceeded its iteration limit"))
end

function _root_etas(c, bounds, P)
    target = P * c.B / (R * c.T)
    isfinite(target) && target > 0 ||
        throw(ConvergenceError("pressure is outside the numerical range"))
    roots = Float64[]
    tol = 2e-13 * max(target, 1e-24)

    for i in 1:(length(bounds) - 1)
        lo, hi = bounds[i], bounds[i + 1]
        flo = _phat(c, lo) - target
        fhi = _phat(c, hi) - target
        if !(isfinite(flo) && isfinite(fhi))
            continue
        end
        abs(flo) <= tol && push!(roots, lo)
        abs(fhi) <= tol && push!(roots, hi)
        if signbit(flo) != signbit(fhi)
            push!(roots, _pressure_root(c, target, lo, hi))
        end
    end

    roots = _sorted_distinct(roots)
    accepted = Float64[]
    for eta in roots
        if 0 < eta < ETA_MAX
            a, z = _eos(c, eta)
            residual = abs(eta * z - target)
            if isfinite(a) && isfinite(z) && z > 0 &&
               _slope(c, eta) >= 0 &&
               residual <= 2e-8 * target + 2e-13 * max(eta, 1e-3)
                push!(accepted, eta)
            end
        end
    end
    return accepted
end

function _alpha(T, rho, x, m, sigma, epsilon, kij)
    c = _isotherm(T, x, m, sigma, epsilon, kij)
    a, _ = _eos(c, rho * c.B)
    return a
end

# A.33, with unconstrained mole-fraction derivatives at fixed total density.
# Differentiating A.4 itself includes the direct -(m_k-1) log(g_kk) term
# omitted in the printed A.35.
function _fugacity(T, rho, x, m, sigma, epsilon, kij, a, z)
    z > 0 || throw(ConvergenceError("fugacity requires positive Z"))
    gradient = zeros(length(x))
    h = COMPLEX_STEP
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, h)
        gradient[i] = imag(_alpha(T, rho, xc, m, sigma, epsilon, kij)) / h
    end
    average = sum(x .* gradient)
    mu = [a + (z - 1) + g - average for g in gradient]
    return mu .- log(z), mu
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at fixed molar density.
Zero density returns the ideal-gas limit. Negative density and packing fractions
at or above close packing are rejected. Negative calculated pressure is allowed:
`converged` describes successful EOS evaluation, not phase stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = _positive(T_K, "T_K")
    rho_mol_m3 isa Real || throw(ArgumentError("rho_mol_m3 must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("rho_mol_m3 must be finite and nonnegative"))
    xx, mm, ss, ee, kk = _parameters(x, m, sigma_A, epsilon_K, kij)
    c = _check_isotherm(_isotherm(T, xx, mm, ss, ee, kk))
    eta = rho * c.B
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must lie below close packing"))
    a, z = _eos(c, eta)
    p = rho * R * T * z
    all(isfinite, (a, z, p)) ||
        throw(ConvergenceError("nonfinite fixed-density EOS result"))
    return (
        P_Pa=p, Z=z, Ares_J_mol=R * T * a,
        rho_mol_m3=rho, eta=eta, converged=true
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase="stable")

Solve density and evaluate fugacity and residual caloric properties.
`vapor` selects the lowest mechanically stable density; `liquid` the highest;
`stable` minimizes homogeneous molar Gibbs energy among those roots.

`Sres_J_mol_K` uses the fixed-(T,density) ideal reference, matching the supplied
public table. `Sres_PT_J_mol_K` additionally provides the fixed-(T,P) reference.
All temperature derivatives hold density, composition, and kij fixed.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase="stable")
    T = _positive(T_K, "T_K")
    P = _positive(P_Pa, "P_Pa")
    ph = _phase_name(phase)
    xx, mm, ss, ee, kk = _parameters(x, m, sigma_A, epsilon_K, kij)
    mass = _vector(molar_mass_g_mol, length(xx), "molar_mass_g_mol"; positive=true)
    c = _check_isotherm(_isotherm(T, xx, mm, ss, ee, kk))
    bounds = _topology(c)
    roots = _root_etas(c, bounds, P)
    isempty(roots) &&
        throw(ConvergenceError("no mechanically stable density root below close packing"))

    chosen = if ph == "vapor"
        1
    elseif ph == "liquid"
        length(roots)
    else
        gibbs = [begin
            ar, zr = _eos(c, e)
            ar + zr - 1 - log(zr)
        end for e in roots]
        argmin(gibbs)
    end

    eta = roots[chosen]
    rho = eta / c.B
    a, z = _eos(c, eta)
    lnphi, mu = _fugacity(T, rho, xx, mm, ss, ee, kk, a, z)

    hstep = COMPLEX_STEP * max(T, 1.0)
    da_dT = imag(_alpha(complex(T, hstep), rho, xx, mm, ss, ee, kk)) / hstep
    A = R * T * a
    H = R * T * (-T * da_dT + z - 1)
    S = R * (-a - T * da_dT)
    S_PT = S + R * log(z)
    pcalc = rho * R * T * z
    all(isfinite, (rho, z, A, H, S, S_PT, pcalc)) && all(isfinite, lnphi) ||
        throw(ConvergenceError("nonfinite homogeneous-state result"))

    return (
        rho_mol_m3=rho,
        rho_mass_kg_m3=rho * sum(xx .* mass) / 1000,
        Z=z,
        Ares_J_mol=A,
        Hres_J_mol=H,
        Sres_J_mol_K=S,
        Sres_PT_J_mol_K=S_PT,
        Gres_PT_J_mol=R * T * (a + z - 1 - log(z)),
        lnphi=lnphi,
        mu_res_over_RT=mu,
        P_Pa=pcalc,
        pressure_error_Pa=pcalc - P,
        eta=eta,
        phase=ph,
        roots_mol_m3=roots ./ c.B,
        converged=true
    )
end

function _phase_basic(c, bounds, P, x, m, sigma, epsilon, kij, phase)
    roots = _root_etas(c, bounds, P)
    isempty(roots) && return nothing
    eta = phase == "liquid" ? roots[end] : roots[1]
    a, z = _eos(c, eta)
    rho = eta / c.B
    lnphi, _ = _fugacity(c.T, rho, x, m, sigma, epsilon, kij, a, z)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, eta=eta, a=a, Z=z, lnphi=lnphi)
end

function _normalize_logs(logweights)
    shift = maximum(logweights)
    isfinite(shift) || return nothing
    weights = exp.(logweights .- shift)
    total = sum(weights)
    isfinite(total) && total > 0 || return nothing
    return weights ./ total, shift + log(total)
end

function _vapor_iteration(T, P, x, logx, liquid, seed, m, sigma, epsilon, kij)
    active = findall(t -> t > 0, x)
    y = copy(seed)
    for i in eachindex(x)
        if x[i] == 0
            y[i] = 0.0
        elseif !(isfinite(y[i]) && y[i] > 0)
            return nothing
        end
    end
    sum(y) > 0 || return nothing
    y ./= sum(y)
    previous_error = Inf

    for iteration in 1:90
        c = _isotherm(T, y, m, sigma, epsilon, kij)
        bounds = _topology(c)
        vapor = _phase_basic(c, bounds, P, y, m, sigma, epsilon, kij, "vapor")
        vapor === nothing && return nothing

        # Exclude the ubiquitous same-phase solution of the VLE equations.
        vapor.rho < liquid.rho * (1 - 1e-7) || return nothing
        logs = logx .+ liquid.lnphi .- vapor.lnphi
        normalized = _normalize_logs(logs)
        normalized === nothing && return nothing
        ynext, logsum = normalized
        all(i -> ynext[i] > 0, active) || return nothing
        err = maximum(abs(log(ynext[i]) - log(y[i])) for i in active)

        if err < 2e-10
            return (
                P=P, y=copy(y), liquid=liquid, vapor=vapor,
                f=logsum, composition_error=err, iterations=iteration
            )
        end

        damping = err > 0.95 * previous_error ? 0.5 : 1.0
        y = damping .* ynext .+ (1 - damping) .* y
        y ./= sum(y)
        previous_error = err
    end
    return nothing
end

function _bubble_trial(T, P, x, liquid_iso, liquid_bounds,
                       m, sigma, epsilon, kij, warm=nothing)
    liquid = _phase_basic(liquid_iso, liquid_bounds, P, x,
                          m, sigma, epsilon, kij, "liquid")
    liquid === nothing && return nothing
    logx = [v > 0 ? log(v) : -Inf for v in x]
    initial = _normalize_logs(logx .+ liquid.lnphi)
    initial === nothing && return nothing

    seeds = Vector{Vector{Float64}}()
    if count(t -> t > 0, x) == 1
        push!(seeds, copy(x))
    else
        warm !== nothing && push!(seeds, copy(warm))
        push!(seeds, initial[1])
        push!(seeds, [1 - 1e-7, 1e-7])
        push!(seeds, [1e-7, 1 - 1e-7])
    end

    for seed in seeds
        trial = _vapor_iteration(T, P, x, logx, liquid, seed,
                                 m, sigma, epsilon, kij)
        if trial !== nothing &&
           log(trial.liquid.rho / trial.vapor.rho) > 1e-5
            return trial
        end
    end
    return nothing
end

function _bubble_failure(message)
    return (
        P_Pa=NaN,
        y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN,
        rho_vapor_mol_m3=NaN,
        max_log_fugacity_residual=Inf,
        converged=false,
        message=message
    )
end

function _bubble_result(trial, x, iterations)
    residuals = [
        log(x[i]) + trial.liquid.lnphi[i] -
        log(trial.y[i]) - trial.vapor.lnphi[i]
        for i in eachindex(x) if x[i] > 0
    ]
    residual = maximum(abs.(residuals))
    if !(isfinite(residual) && residual <= 2e-7 &&
         trial.liquid.rho > trial.vapor.rho * (1 + 1e-5))
        return _bubble_failure("candidate failed the final nontrivial VLE residual check")
    end
    return (
        P_Pa=trial.P,
        y_vapor=copy(trial.y),
        rho_liquid_mol_m3=trial.liquid.rho,
        rho_vapor_mol_m3=trial.vapor.rho,
        lnphi_liquid=copy(trial.liquid.lnphi),
        lnphi_vapor=copy(trial.vapor.lnphi),
        max_log_fugacity_residual=residual,
        iterations=iterations,
        converged=true,
        message="nontrivial liquid-vapor fugacity equality converged"
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Find a binary isothermal bubble point using liquid/vapor density branches,
vapor-composition iteration, and a bracketed log-pressure solve.
Pure endpoints of the binary composition vector are supported.
Returns `converged=false` if no distinct VLE solution is resolved.
This is a local two-phase calculation, not a global multiphase stability test.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = _positive(T_K, "T_K")
    xx, mm, ss, ee, kk = _parameters(x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 ||
        throw(ArgumentError("bubble_point requires a two-component parameter set"))
    _vector(molar_mass_g_mol, 2, "molar_mass_g_mol"; positive=true)
    liquid_iso = _check_isotherm(_isotherm(T, xx, mm, ss, ee, kk))
    liquid_bounds = _topology(liquid_iso)
    scale = R * T / liquid_iso.B
    isfinite(scale) && scale > 0 ||
        throw(ConvergenceError("invalid bubble pressure scale"))

    # Parameter-scaled pressure exploration, supplemented by liquid spinodals.
    pressures = [scale * 10.0^u for u in range(-10.0, 2.0; length=145)]
    spinodal_pressures = Float64[]
    for eta in liquid_bounds[2:(end - 1)]
        p = scale * _phat(liquid_iso, eta)
        if isfinite(p)
            push!(spinodal_pressures, p)
            if p > 0
                append!(pressures, [p * (1 - 1e-7), p, p * (1 + 1e-7)])
            end
        end
    end
    if length(spinodal_pressures) >= 2
        lo = max(scale * 1e-10, minimum(spinodal_pressures))
        hi = maximum(spinodal_pressures)
        if hi > lo
            append!(pressures, collect(range(lo, hi; length=45)))
            append!(pressures, exp.(range(log(lo), log(hi); length=35)))
        end
    end
    filter!(p -> isfinite(p) && p > 0, pressures)
    pressures = _sorted_distinct(pressures)

    previous = nothing
    warm = nothing
    evaluations = 0
    left = nothing
    right = nothing

    for p in pressures
        trial = _bubble_trial(T, p, xx, liquid_iso, liquid_bounds,
                              mm, ss, ee, kk, warm)
        evaluations += 1
        if trial === nothing
            previous = nothing
            continue
        end
        warm = trial.y
        if abs(trial.f) < 2e-9
            return _bubble_result(trial, xx, evaluations)
        end
        if previous !== nothing && signbit(previous.f) != signbit(trial.f)
            left, right = previous, trial
            break
        end
        previous = trial
    end

    left === nothing &&
        return _bubble_failure("no distinct bubble-point bracket found in the searched pressure domain")

    for _ in 1:90
        l, r = log(left.P), log(right.P)
        # Safeguarded secant interpolation in log pressure.
        w = -left.f / (right.f - left.f)
        w = clamp(w, 0.1, 0.9)
        lp = l + w * (r - l)
        p = exp(lp)
        seed = (1 - w) .* left.y .+ w .* right.y
        trial = _bubble_trial(T, p, xx, liquid_iso, liquid_bounds,
                              mm, ss, ee, kk, seed)
        evaluations += 1
        if trial === nothing
            trial = _bubble_trial(T, p, xx, liquid_iso, liquid_bounds,
                                  mm, ss, ee, kk, right.y)
            evaluations += 1
        end
        trial === nothing &&
            return _bubble_failure("vapor branch was lost while refining the bubble point")

        if abs(trial.f) < 2e-9
            return _bubble_result(trial, xx, evaluations)
        end
        if signbit(trial.f) == signbit(left.f)
            left = trial
        else
            right = trial
        end
        if abs(log(right.P / left.P)) < 1e-11
            best = abs(left.f) < abs(right.f) ? left : right
            return _bubble_result(best, xx, evaluations)
        end
    end
    return _bubble_failure("bubble-point refinement exceeded its iteration limit")
end

end