module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, CalculationError, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const KB = R / NA
# Converts mol/m^3 to molecules/angstrom^3.
const NUMBER_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3.0 * sqrt(2.0))
const ETA_CAP = ETA_MAX * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-24

# Gross and Sadowski (2001), Table 1. Tuple indices 1:7 represent powers 0:6.
const A0 = (0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
            97.759208784, -159.59154087, 91.297774084)
const A1 = (-0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
            -65.255885330, 83.318680481, -33.746922930)
const A2 = (-0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
            -4.1302112531, 13.776631870, -8.6728470368)
const B0 = (0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
            26.855641363, 206.55133841, -355.60235612)
const B1 = (-0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
            192.67226447, -161.82646165, -165.20769346)
const B2 = (0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
            -38.804430052, 93.626774077, -29.666905585)

struct CalculationError <: Exception
    message::String
end
Base.showerror(io::IO, e::CalculationError) = print(io, e.message)

function _positive(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$label must be finite and strictly positive"))
    return v
end

function _vector(value, label)
    value isa AbstractVector || throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    a = Float64.(collect(value))
    all(isfinite, a) || throw(ArgumentError("$label must contain finite numbers"))
    return a
end

function _inputs(T, x, m, sigma, epsilon, kij)
    t = _positive(T, "temperature")
    xx = _vector(x, "composition")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(epsilon, "epsilon_K")
    n = length(xx)
    n >= 1 || throw(ArgumentError("at least one component is required"))
    length(mm) == n && length(ss) == n && length(ee) == n ||
        throw(DimensionMismatch("component parameter vectors must match x"))
    all(v -> v > 0.0, mm) || throw(ArgumentError("m must be positive"))
    all(v -> v > 0.0, ss) || throw(ArgumentError("sigma_A must be positive"))
    all(v -> v > 0.0, ee) || throw(ArgumentError("epsilon_K must be positive"))
    all(v -> 0.0 <= v <= 1.0, xx) ||
        throw(ArgumentError("mole fractions must lie in [0,1]"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    # Remove only accepted floating-point normalization error.
    xx ./= sx

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(DimensionMismatch("kij must have size ($n,$n)"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(Matrix(kij))
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2.0
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    return t, xx, (m=mm, sigma=ss, epsilon=ee, kij=kk)
end

function _molar_mass(mass, n)
    a = _vector(mass, "molar_mass_g_mol")
    length(a) == n || throw(DimensionMismatch("molar masses must match x"))
    all(v -> v > 0.0, a) || throw(ArgumentError("molar masses must be positive"))
    return a .* 1.0e-3
end

# This kernel deliberately accepts complex T and unconstrained complex x.
# Composition derivatives are at fixed total molecular density, as in A.33.
function _prepare(T, x, data)
    n = length(x)
    d = [data.sigma[i] *
         (1.0 - 0.12 * exp(-3.0 * data.epsilon[i] / T)) for i in 1:n]
    mb = sum(x[i] * data.m[i] for i in 1:n)
    c = ntuple(j -> (pi / 6.0) *
               sum(x[i] * data.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    c0, c1, c2, c3 = c
    l = c1 * c2 / (c0 * c3)
    q = c2^3 / (c0 * c3^2)
    f1 = (mb - 1.0) / mb
    f2 = f1 * (mb - 2.0) / mb
    a = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    b = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    e1 = zero(T + mb)
    e2 = zero(T + mb)
    for i in 1:n, j in 1:n
        sij = (data.sigma[i] + data.sigma[j]) / 2.0
        eij = sqrt(data.epsilon[i]) * sqrt(data.epsilon[j]) *
              (1.0 - data.kij[i, j]) / T
        weight = x[i] * x[j] * data.m[i] * data.m[j] * sij^3
        e1 += weight * eij
        e2 += weight * eij^2
    end
    return (d=d, mb=mb, c0=c0, c1=c1, c2=c2, c3=c3,
            l=l, q=q, a=a, b=b, e1=e1, e2=e2, x=x, m=data.m)
end

function _checked_prepare(T, x, data)
    p = _prepare(T, x, data)
    values = (p.mb, p.c0, p.c1, p.c2, p.c3, p.l, p.q, p.e1, p.e2)
    all(isfinite, values) && all(isfinite, p.a) && all(isfinite, p.b) &&
        p.c3 > 0.0 ||
        throw(CalculationError("component parameters exceed the numerical range"))
    return p
end

function _poly(c, z)
    result = c[7]
    for i in 6:-1:1
        result = result * z + c[i]
    end
    return result
end

# d(eta*I)/deta, evaluated without eta^-1 at the dilute limit.
function _eta_poly_derivative(c, z)
    result = 7.0 * c[7]
    for i in 6:-1:1
        result = result * z + i * c[i]
    end
    return result
end

function _at_eta(eta, p)
    w = 1.0 - eta
    z2 = eta * p.c2 / p.c3
    number_density = eta / p.c3

    # A.6 rewritten using density-independent moment ratios.
    # This expression is regular at eta=0 and uses log1p for dilute states.
    ahs = 3.0 * p.l * eta / w + p.q * eta / w^2 +
          (p.q - 1.0) * log1p(-eta)
    zhs = eta / w + 3.0 * p.l * eta / w^2 +
          p.q * (3.0 - eta) * eta^2 / w^3
    ahc = p.mb * ahs
    zhc = p.mb * zhs
    for i in eachindex(p.x)
        h = p.d[i] / 2.0
        gm1 = eta / w + 3.0 * h * z2 / w^2 +
              2.0 * h^2 * z2^2 / w^3
        g = 1.0 + gm1
        rdg = eta / w^2 +
              h * (3.0 * z2 / w^2 + 6.0 * z2 * eta / w^3) +
              h^2 * (4.0 * z2^2 / w^3 + 6.0 * z2^2 * eta / w^4)
        chain = p.x[i] * (p.m[i] - 1.0)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rdg / g
    end

    h1 = (8.0 * eta - 2.0 * eta^2) / w^4
    h2 = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
          2.0 * eta^4) / (w^2 * (2.0 - eta)^2)
    c1 = inv(1.0 + p.mb * h1 + (1.0 - p.mb) * h2)
    # The minus sign follows differentiation of the reciprocal in A.11.
    c2 = -c1^2 *
         (p.mb * (-4.0 * eta^2 + 20.0 * eta + 8.0) / w^5 +
          (1.0 - p.mb) *
          (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta + 40.0) /
          (w^3 * (2.0 - eta)^3))
    i1 = _poly(p.a, eta)
    i2 = _poly(p.b, eta)
    j1 = _eta_poly_derivative(p.a, eta)
    j2 = _eta_poly_derivative(p.b, eta)
    adisp = -2.0 * pi * number_density * i1 * p.e1 -
            pi * number_density * p.mb * c1 * i2 * p.e2
    zdisp = -2.0 * pi * number_density * j1 * p.e1 -
            pi * number_density * p.mb *
            (c1 * j2 + c2 * eta * i2) * p.e2
    return (ar=ahc + adisp, Z=1.0 + zhc + zdisp,
            ahc=ahc, adisp=adisp, Zhc=zhc, Zdisp=zdisp)
end

function _residual(T, rho, x, data)
    p = _prepare(T, x, data)
    return _at_eta(rho * NUMBER_FACTOR * p.c3, p).ar
end

function _pressure_eta(T, eta, p)
    z = _at_eta(eta, p).Z
    return R * T * eta * z / (NUMBER_FACTOR * p.c3)
end

function _slope_eta(T, eta, p)
    return imag(_pressure_eta(T, complex(eta, COMPLEX_STEP), p)) / COMPLEX_STEP
end

function _bisect(f, a, b; ftol=0.0, atol=2.0e-16,
                 rtol=2.0e-14, maxiter=180)
    fa = f(a)
    fb = f(b)
    isfinite(fa) && isfinite(fb) || return (NaN, false)
    abs(fa) <= ftol && return (a, true)
    abs(fb) <= ftol && return (b, true)
    (fa > 0.0) == (fb > 0.0) && return (NaN, false)
    for iteration in 1:maxiter
        mid = a + (b - a) / 2.0
        fm = f(mid)
        isfinite(fm) || return (NaN, false)
        if abs(fm) <= ftol || b - a <= atol + rtol * abs(mid)
            return mid, true
        end
        if (fa > 0.0) == (fm > 0.0)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return a + (b - a) / 2.0, false
end

function _extremum(f, a, b, sign)
    golden = (sqrt(5.0) - 1.0) / 2.0
    c = b - golden * (b - a)
    d = a + golden * (b - a)
    fc = sign * f(c)
    fd = sign * f(d)
    for iteration in 1:90
        b - a <= 2.0e-13 && break
        if fc < fd
            b, d, fd = d, c, fc
            c = b - golden * (b - a)
            fc = sign * f(c)
        else
            a, c, fc = c, d, fd
            d = a + golden * (b - a)
            fd = sign * f(d)
        end
    end
    return fc < fd ? c : d
end

function _deduplicate(values; tolerance=5.0e-13)
    ordered = sort(values)
    result = Float64[]
    for v in ordered
        if isempty(result) || abs(v - result[end]) > tolerance
            push!(result, v)
        end
    end
    return result
end

# Locate extrema of P first; pressure roots are then bracketed on monotone
# intervals. Refining extrema of dP/deta also resolves narrow critical loops
# that a pressure sign-change scan could miss.
function _spinodals(T, p)
    grid = Float64[0.0]
    for i in 0:96
        push!(grid, 10.0^(-14.0 + 12.0 * i / 96.0))
    end
    for i in 1:900
        push!(grid, 0.01 + (ETA_CAP - 0.01) * i / 900.0)
    end
    grid = sort(unique(grid))
    derivative = eta -> _slope_eta(T, eta, p)
    slopes = [derivative(e) for e in grid]
    all(isfinite, slopes) ||
        throw(CalculationError("nonfinite pressure derivative during root search"))
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        grid[i] < 1.0e-5 && continue
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _extremum(derivative, grid[i - 1], grid[i + 1], 1.0))
        elseif slopes[i] > slopes[i - 1] && slopes[i] > slopes[i + 1]
            push!(extra, _extremum(derivative, grid[i - 1], grid[i + 1], -1.0))
        end
    end
    grid = sort(unique(vcat(grid, extra)))
    slopes = [derivative(e) for e in grid]
    roots = Float64[]
    for i in 1:(length(grid) - 1)
        fa, fb = slopes[i], slopes[i + 1]
        if fa == 0.0 && grid[i] > 0.0
            push!(roots, grid[i])
        elseif (fa > 0.0) != (fb > 0.0)
            e, ok = _bisect(derivative, grid[i], grid[i + 1])
            ok && push!(roots, e)
        end
    end
    return _deduplicate(roots)
end

function _density_roots(T, P, p, spins)
    edges = vcat(0.0, spins, ETA_CAP)
    f = eta -> _pressure_eta(T, eta, p) - P
    roots = Float64[]
    for i in 1:(length(edges) - 1)
        left, right = edges[i], edges[i + 1]
        fl, fr = f(left), f(right)
        isfinite(fl) && isfinite(fr) || continue
        if fl == 0.0
            push!(roots, left)
        end
        if fr == 0.0
            push!(roots, right)
        elseif (fl > 0.0) != (fr > 0.0)
            root, ok = _bisect(f, left, right; ftol=max(1.0e-8, P * 1.0e-12))
            ok && push!(roots, root)
        end
    end
    roots = _deduplicate(roots)
    return [e for e in roots if e > 0.0 &&
            _slope_eta(T, e, p) > 0.0 &&
            abs(f(e)) <= max(1.0e-4, P * 1.0e-7)]
end

function _choose_density(T, P, p, phase)
    spins = _spinodals(T, p)
    roots = _density_roots(T, P, p, spins)
    isempty(roots) &&
        throw(CalculationError("no mechanically stable density root in the packing domain"))
    phase == "vapor" && return first(roots)
    phase == "liquid" && return last(roots)
    best = first(roots)
    bestg = Inf
    for eta in roots
        state = _at_eta(eta, p)
        g = state.ar + state.Z - 1.0 - log(state.Z)
        if g < bestg
            best, bestg = eta, g
        end
    end
    return best
end

function _lnphi(T, rho, x, data, state)
    state.Z > 0.0 ||
        throw(CalculationError("fugacity requires a positive compressibility factor"))
    derivatives = zeros(length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += complex(0.0, COMPLEX_STEP)
        derivatives[i] = imag(_residual(T, rho, xc, data)) / COMPLEX_STEP
    end
    correction = sum(x .* derivatives)
    common = state.ar + state.Z - 1.0 - log(state.Z) - correction
    result = derivatives .+ common
    all(isfinite, result) ||
        throw(CalculationError("nonfinite fugacity coefficient"))
    return result
end

function _properties(T, rho, x, data, p)
    eta = rho * NUMBER_FACTOR * p.c3
    state = _at_eta(eta, p)
    lnphi = _lnphi(T, rho, x, data, state)
    at = imag(_residual(complex(T, COMPLEX_STEP), rho, x, data)) / COMPLEX_STEP
    hred = -T * at + state.Z - 1.0
    # The frozen public reference reports the T,rho residual entropy.
    sred_vt = -state.ar - T * at
    sred_pt = sred_vt + log(state.Z)
    vals = (state.ar, state.Z, at, hred, sred_vt, sred_pt)
    all(isfinite, vals) || throw(CalculationError("nonfinite thermodynamic property"))
    return (Z=state.Z, Ares_J_mol=R * T * state.ar,
            Hres_J_mol=R * T * hred, Sres_J_mol_K=R * sred_vt,
            Sres_PT_J_mol_K=R * sred_pt,
            lnphi=lnphi, eta=eta, ares_reduced=state.ar,
            Z_hard_chain=state.Zhc, Z_dispersion=state.Zdisp)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate homogeneous non-associating PC-SAFT at a prescribed molar density.
Zero density is supported as the vacuum limit. Negative pressure can occur
in a homogeneous unstable region and is returned without taking log(Z).
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, data = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    p = _checked_prepare(T, xx, data)
    eta = rho * NUMBER_FACTOR * p.c3
    isfinite(eta) && 0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below closest packing"))
    state = _at_eta(eta, p)
    P = rho * R * T * state.Z
    A = R * T * state.ar
    all(isfinite, (P, A, state.Z)) ||
        throw(CalculationError("nonfinite fixed-density result"))
    return (P_Pa=P, Z=state.Z, Ares_J_mol=A, converged=true, eta=eta)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest or highest mechanically stable density root for "vapor"
or "liquid". "stable" selects the minimum residual Gibbs energy among the
homogeneous density roots at the specified composition.

Sres_J_mol_K uses the same-T,same-density ideal-gas reference of the public
table. Sres_PT_J_mol_K supplies the same-T,same-pressure entropy departure.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, data = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    mass = _molar_mass(molar_mass_g_mol, length(xx))
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    ph = lowercase(String(phase))
    ph in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    p = _checked_prepare(T, xx, data)
    eta = _choose_density(T, P, p, ph)
    rho = eta / (NUMBER_FACTOR * p.c3)
    props = _properties(T, rho, xx, data, p)
    actualP = rho * R * T * props.Z
    abs(actualP - P) <= max(1.0e-4, P * 1.0e-7) ||
        throw(CalculationError("density root failed the final pressure check"))
    return merge(props, (rho_mol_m3=rho,
                         rho_mass_kg_m3=rho * sum(xx .* mass),
                         P_Pa=P, P_calculated_Pa=actualP,
                         T_K=T, phase=ph, converged=true))
end

function _sat_trial(T, P, p, spins)
    roots = _density_roots(T, P, p, spins)
    length(roots) >= 2 || return nothing
    ev, el = first(roots), last(roots)
    el > ev * (1.0 + 1.0e-5) || return nothing
    v, l = _at_eta(ev, p), _at_eta(el, p)
    v.Z > 0.0 && l.Z > 0.0 || return nothing
    gv = v.ar + v.Z - 1.0 - log(v.Z)
    gl = l.ar + l.Z - 1.0 - log(l.Z)
    return (f=gl - gv, P=P,
            rhol=el / (NUMBER_FACTOR * p.c3),
            rhov=ev / (NUMBER_FACTOR * p.c3))
end

# Scalar coexistence calculation also supplies parameter-based bubble seeds.
function _saturation(T, p, spins)
    length(spins) >= 2 || return nothing
    for i in 1:2:(length(spins) - 1)
        pmax = _pressure_eta(T, spins[i], p)
        pmin = _pressure_eta(T, spins[i + 1], p)
        pmax > 0.0 && pmax > pmin || continue
        lower = max(pmax * 1.0e-30, pmin > 0.0 ? pmin * (1.0 + 1.0e-10) : 0.0)
        upper = pmax * (1.0 - 1.0e-10)
        lower > 0.0 && lower < upper || continue
        points = vcat(exp.(range(log(lower), log(upper); length=100)),
                      collect(range(lower, upper; length=100)))
        points = sort(unique(points))
        previous = nothing
        for P in points
            trial = _sat_trial(T, P, p, spins)
            trial === nothing && continue
            abs(trial.f) < 1.0e-10 && return trial
            if previous !== nothing && (trial.f > 0.0) != (previous.f > 0.0)
                f = u -> begin
                    r = _sat_trial(T, exp(u), p, spins)
                    r === nothing ? NaN : r.f
                end
                u, ok = _bisect(f, log(previous.P), log(P);
                                ftol=1.0e-11, atol=1.0e-12)
                if ok
                    result = _sat_trial(T, exp(u), p, spins)
                    result !== nothing && abs(result.f) < 1.0e-8 && return result
                end
            end
            previous = trial
        end
    end
    return nothing
end

function _logistic_pair(v)
    if v >= 0.0
        z = exp(-v)
        return [1.0 / (1.0 + z), z / (1.0 + z)]
    else
        z = exp(v)
        return [z / (1.0 + z), 1.0 / (1.0 + z)]
    end
end

function _bubble_trial(T, u, v, x, data, pl, sl)
    isfinite(u) && isfinite(v) && -700.0 < u < 700.0 && abs(v) < 700.0 ||
        return nothing
    P = exp(u)
    y = _logistic_pair(v)
    all(z -> z > 0.0, y) || return nothing
    lr = _density_roots(T, P, pl, sl)
    isempty(lr) && return nothing
    el = last(lr)
    pv = _checked_prepare(T, y, data)
    sv = _spinodals(T, pv)
    vr = _density_roots(T, P, pv, sv)
    isempty(vr) && return nothing
    ev = first(vr)
    rhol = el / (NUMBER_FACTOR * pl.c3)
    rhov = ev / (NUMBER_FACTOR * pv.c3)
    # Exclude the identical-phase solution of the fugacity equations.
    rhol > rhov * (1.0 + 1.0e-5) || return nothing
    ls = _at_eta(el, pl)
    vs = _at_eta(ev, pv)
    lphi = _lnphi(T, rhol, x, data, ls)
    vphi = _lnphi(T, rhov, y, data, vs)
    F = log.(x) .+ lphi .- log.(y) .- vphi
    all(isfinite, F) || return nothing
    return (F=F, P=P, y=y, rhol=rhol, rhov=rhov)
end

function _safe_bubble_trial(args...)
    try
        return _bubble_trial(args...)
    catch e
        if e isa CalculationError || e isa DomainError
            return nothing
        end
        rethrow()
    end
end

function _difference(current, plus, minus, h)
    if plus !== nothing && minus !== nothing
        return (plus.F .- minus.F) ./ (2.0 * h)
    elseif plus !== nothing
        return (plus.F .- current.F) ./ h
    elseif minus !== nothing
        return (current.F .- minus.F) ./ h
    end
    return nothing
end

function _bubble_newton(T, x, data, pl, sl, u0, v0)
    u, v = u0, v0
    current = _safe_bubble_trial(T, u, v, x, data, pl, sl)
    current === nothing && return nothing
    for iteration in 1:70
        error = maximum(abs.(current.F))
        if error <= 1.0e-8
            return current
        end
        h = 1.0e-4
        up = _safe_bubble_trial(T, u + h, v, x, data, pl, sl)
        um = _safe_bubble_trial(T, u - h, v, x, data, pl, sl)
        vp = _safe_bubble_trial(T, u, v + h, x, data, pl, sl)
        vm = _safe_bubble_trial(T, u, v - h, x, data, pl, sl)
        j1 = _difference(current, up, um, h)
        j2 = _difference(current, vp, vm, h)
        j1 === nothing && return nothing
        j2 === nothing && return nothing
        det = j1[1] * j2[2] - j1[2] * j2[1]
        isfinite(det) && abs(det) > 1.0e-14 || return nothing
        du = (-current.F[1] * j2[2] + current.F[2] * j2[1]) / det
        dv = (-j1[1] * current.F[2] + j1[2] * current.F[1]) / det
        all(isfinite, (du, dv)) || return nothing
        scale = max(1.0, abs(du) / 1.5, abs(dv) / 3.0)
        du /= scale
        dv /= scale
        accepted = false
        alpha = 1.0
        for backtrack in 1:22
            candidate = _safe_bubble_trial(T, u + alpha * du, v + alpha * dv,
                                           x, data, pl, sl)
            if candidate !== nothing &&
               maximum(abs.(candidate.F)) < error * (1.0 - 1.0e-4 * alpha)
                u += alpha * du
                v += alpha * dv
                current = candidate
                accepted = true
                break
            end
            alpha *= 0.5
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

function _bubble_success(result)
    return (P_Pa=result.P, y_vapor=copy(result.y),
            rho_liquid_mol_m3=result.rhol,
            rho_vapor_mol_m3=result.rhov,
            converged=true,
            fugacity_log_residual=maximum(abs.(result.F)))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Solve binary liquid-vapor fugacity equality using log pressure and a vapor
composition logit. Pure endpoints use a saturation calculation. Failures,
including absence of distinct phases, return converged=false and NaNs.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, x, data = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(x) == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _molar_mass(molar_mass_g_mol, 2)
    pl = _checked_prepare(T, x, data)
    sl = _spinodals(T, pl)

    if x[1] == 0.0 || x[2] == 0.0
        result = _saturation(T, pl, sl)
        result === nothing && return _bubble_failure("no pure-endpoint coexistence found")
        return (P_Pa=result.P, y_vapor=copy(x),
                rho_liquid_mol_m3=result.rhol,
                rho_vapor_mol_m3=result.rhov,
                converged=true, fugacity_log_residual=abs(result.f))
    end

    volatility = zeros(2)
    for i in 1:2
        puredata = (m=[data.m[i]], sigma=[data.sigma[i]],
                    epsilon=[data.epsilon[i]], kij=zeros(1, 1))
        pp = _checked_prepare(T, [1.0], puredata)
        sp = _spinodals(T, pp)
        sat = _saturation(T, pp, sp)
        volatility[i] = sat === nothing ?
            0.04 * R * T / (NUMBER_FACTOR * pp.c3) : sat.P
    end
    P0 = sum(x .* volatility)
    y0 = clamp(x[1] * volatility[1] / P0, 1.0e-14, 1.0 - 1.0e-14)
    v0 = log(y0 / (1.0 - y0))
    seeds = Tuple{Float64,Float64}[]
    for factor in (1.0, 0.5, 2.0, 0.1, 5.0)
        push!(seeds, (log(P0 * factor), v0))
    end
    positive_extrema = [_pressure_eta(T, e, pl) for e in sl
                        if _pressure_eta(T, e, pl) > 0.0]
    scaleP = isempty(positive_extrema) ? P0 : maximum(positive_extrema)
    for fraction in (0.05, 0.25, 0.75, 1.5)
        push!(seeds, (log(scaleP * fraction), v0))
    end
    for yi in (0.5, 0.95, 0.05, 0.999, 0.001)
        vi = log(yi / (1.0 - yi))
        for factor in (0.3, 1.0, 3.0)
            push!(seeds, (log(P0 * factor), vi))
        end
    end

    for (u, v) in seeds
        result = _bubble_newton(T, x, data, pl, sl, u, v)
        result !== nothing && return _bubble_success(result)
    end
    return _bubble_failure("no distinct liquid-vapor bubble solution converged")
end

end