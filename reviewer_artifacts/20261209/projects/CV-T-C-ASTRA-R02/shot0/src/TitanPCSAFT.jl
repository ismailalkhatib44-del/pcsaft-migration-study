module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1.0e-9
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1. Tuple index j corresponds to i=j-1.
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

struct Parameters
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    kij::Matrix{Float64}
end

function _positive(name, value)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(name, values)
    values isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, values) || throw(ArgumentError("$name must contain real numbers"))
    result = Float64.(collect(values))
    all(isfinite, result) || throw(ArgumentError("$name must contain finite numbers"))
    return result
end

function _prepare(T, x, m, sigma, epsilon, kij)
    temperature = _positive("T_K", T)
    xx = _vector("x", x)
    mm = _vector("m", m)
    ss = _vector("sigma_A", sigma)
    ee = _vector("epsilon_K", epsilon)
    n = length(xx)
    n > 0 || throw(ArgumentError("at least one component is required"))
    length(mm) == length(ss) == length(ee) == n ||
        throw(DimensionMismatch("all component vectors must have equal lengths"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1.0e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v >= 0, ee) || throw(ArgumentError("segment energies must be nonnegative"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be n by n"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-14 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            isapprox(kk[i, j], kk[j, i]; atol=1.0e-12, rtol=1.0e-12) ||
                throw(ArgumentError("kij must be symmetric"))
            average = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = average
            kk[j, i] = average
        end
    end
    return temperature, xx, Parameters(mm, ss, ee, kk)
end

function _masses(masses, n)
    values = _vector("molar_mass_g_mol", masses)
    length(values) == n || throw(DimensionMismatch("molar mass vector has incorrect length"))
    all(v -> v > 0, values) || throw(ArgumentError("molar masses must be positive"))
    return values
end

# This internal context accepts complex T or unconstrained complex mole
# fractions. In particular, composition differentiation must not normalize x.
function _context(T, x, model::Parameters)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    M0 = sum(x[i] * model.m[i] for i in 1:n)
    M1 = sum(x[i] * model.m[i] * d[i] for i in 1:n)
    M2 = sum(x[i] * model.m[i] * d[i]^2 for i in 1:n)
    M3 = sum(x[i] * model.m[i] * d[i]^3 for i in 1:n)
    f1 = (M0 - 1) / M0
    f2 = f1 * (M0 - 2) / M0
    aa = ntuple(j -> A0[j] + f1 * A1[j] + f2 * A2[j], 7)
    bb = ntuple(j -> B0[j] + f1 * B1[j] + f2 * B2[j], 7)
    S1 = zero(M0 + T)
    S2 = zero(M0 + T)
    for i in 1:n, j in 1:n
        sij = (model.sigma[i] + model.sigma[j]) / 2
        eij = sqrt(model.epsilon[i] * model.epsilon[j]) * (1 - model.kij[i, j])
        weight = x[i] * x[j] * model.m[i] * model.m[j] * sij^3
        reduced_energy = eij / T
        S1 += weight * reduced_energy
        S2 += weight * reduced_energy^2
    end
    c = (pi / 6) * NUMBER_DENSITY_FACTOR * M3
    return (T=T, x=x, m=model.m, d=d, mbar=M0, M2=M2, M3=M3,
            c=c, number_per_eta=6 / (pi * M3),
            r12=M1 * M2 / (M0 * M3),
            r222=M2^3 / (M0 * M3^2), aa=aa, bb=bb, S1=S1, S2=S2)
end

# Returns I and d(eta*I)/deta, both evaluated by Horner's rule.
function _integral(coefficients, eta)
    I = coefficients[7]
    J = 7 * coefficients[7]
    for j in 6:-1:1
        I = I * eta + coefficients[j]
        J = J * eta + j * coefficients[j]
    end
    return I, J
end

# alpha = Ares/(RT); Z includes the ideal-gas contribution.
# Moment ratios eliminate all divisions by density, giving a regular eta=0
# limit. log1p retains accuracy in the dilute region.
function _kernel(eta, c)
    q = 1 - eta
    zeta2 = eta * c.M2 / c.M3
    ahs = 3 * c.r12 * eta / q +
          c.r222 * eta / q^2 +
          (c.r222 - 1) * log1p(-eta)
    zhs = eta / q + 3 * c.r12 * eta / q^2 +
          c.r222 * eta^2 * (3 - eta) / q^3
    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        r = c.d[i] / 2
        gminusone = eta / q + r * 3 * zeta2 / q^2 +
                    r^2 * 2 * zeta2^2 / q^3
        rhodg = eta / q^2 +
                r * (3 * zeta2 / q^2 + 6 * zeta2 * eta / q^3) +
                r^2 * (4 * zeta2^2 / q^3 + 6 * zeta2^2 * eta / q^4)
        chain_weight = c.x[i] * (c.m[i] - 1)
        ahc -= chain_weight * log1p(gminusone)
        zhc -= chain_weight * rhodg / (1 + gminusone)
    end

    C1 = inv(1 + c.mbar * (8 * eta - 2 * eta^2) / q^4 +
             (1 - c.mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (q^2 * (2 - eta)^2))
    C2 = -C1^2 * (c.mbar * (-4 * eta^2 + 20 * eta + 8) / q^5 +
                  (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
                  (q^3 * (2 - eta)^3))
    I1, J1 = _integral(c.aa, eta)
    I2, J2 = _integral(c.bb, eta)
    number_density = eta * c.number_per_eta
    adisp = -pi * number_density *
            (2 * I1 * c.S1 + c.mbar * C1 * I2 * c.S2)
    zdisp = -pi * number_density *
            (2 * J1 * c.S1 + c.mbar * (C1 * J2 + C2 * eta * I2) * c.S2)
    return (alpha=ahc + adisp, Z=1 + zhc + zdisp)
end

_pressure_scale(c) = R * c.T / c.c
_pressure_eta(eta, c) = _pressure_scale(c) * eta * _kernel(eta, c).Z

function _slope(eta, c)
    z = _kernel(eta, c).Z
    dz = imag(_kernel(complex(eta, COMPLEX_STEP), c).Z) / COMPLEX_STEP
    return z + eta * dz
end

function _bisect_zero(f, a, b)
    fa = f(a)
    fb = f(b)
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) || error("internal root bracket is invalid")
    for iteration in 1:85
        middle = (a + b) / 2
        fm = f(middle)
        if fm == 0 || b - a <= 8 * eps(Float64) * max(abs(middle), 1.0e-12)
            return middle
        end
        if signbit(fm) == signbit(fa)
            a, fa = middle, fm
        else
            b, fb = middle, fm
        end
    end
    return (a + b) / 2
end

function _minimum_on_interval(f, a, b)
    golden = (sqrt(5.0) - 1) / 2
    u = b - golden * (b - a)
    v = a + golden * (b - a)
    fu, fv = f(u), f(v)
    for iteration in 1:45
        if fu < fv
            b, v, fv = v, u, fu
            u = b - golden * (b - a)
            fu = f(u)
        else
            a, u, fu = u, v, fv
            v = a + golden * (b - a)
            fv = f(v)
        end
    end
    return fu < fv ? (u, fu) : (v, fv)
end

# Locate spinodals, then solve pressure only on mechanically stable intervals.
# A local minimization also resolves narrow near-critical negative-slope wells
# whose two zeros can lie between consecutive grid points.
function _topology(c)
    grid = vcat([0.0],
                exp.(range(log(1.0e-12), log(0.015); length=90)),
                collect(range(0.015, ETA_MAX; length=641)))
    sort!(unique!(grid))
    slopes = [_slope(e, c) for e in grid]
    all(isfinite, slopes) || error("nonfinite equation-of-state derivative")
    stationary = Float64[]
    f = e -> _slope(e, c)
    for j in 1:(length(grid) - 1)
        if slopes[j] == 0
            push!(stationary, grid[j])
        elseif signbit(slopes[j]) != signbit(slopes[j + 1])
            push!(stationary, _bisect_zero(f, grid[j], grid[j + 1]))
        end
    end
    for j in 2:(length(grid) - 1)
        if 0 < slopes[j] < 0.05 &&
           slopes[j] < slopes[j - 1] && slopes[j] < slopes[j + 1]
            e, s = _minimum_on_interval(f, grid[j - 1], grid[j + 1])
            if s < 0
                if slopes[j - 1] > 0
                    push!(stationary, _bisect_zero(f, grid[j - 1], e))
                end
                if slopes[j + 1] > 0
                    push!(stationary, _bisect_zero(f, e, grid[j + 1]))
                end
            end
        end
    end
    sort!(stationary)
    edges = [0.0]
    for e in stationary
        if 0 < e < ETA_MAX && e - edges[end] > 1.0e-12
            push!(edges, e)
        end
    end
    push!(edges, ETA_MAX)
    return edges
end

function _pressure_root(c, P, left, right)
    target = P / _pressure_scale(c)
    e = (left + right) / 2
    best = e
    besterror = Inf
    tolerance = 3.0e-13 * max(abs(target), 1.0e-3)
    for iteration in 1:110
        f = e * _kernel(e, c).Z - target
        if abs(f) < besterror
            best, besterror = e, abs(f)
        end
        abs(f) <= tolerance && return e
        if f > 0
            right = e
        else
            left = e
        end
        if right - left <= 8 * eps(Float64) * max(abs(e), 1.0e-12)
            break
        end
        derivative = _slope(e, c)
        candidate = e - f / derivative
        if !isfinite(candidate) || !(left < candidate < right)
            candidate = (left + right) / 2
        end
        e = candidate
    end
    return best
end

function _roots(c, P, edges)
    roots = Float64[]
    scale = _pressure_scale(c)
    target = P / scale
    for j in 1:(length(edges) - 1)
        left, right = edges[j], edges[j + 1]
        _slope((left + right) / 2, c) > 0 || continue
        fl = left * _kernel(left, c).Z - target
        fr = right * _kernel(right, c).Z - target
        if fl <= 0 <= fr
            e = _pressure_root(c, P, left, right)
            value = _kernel(e, c)
            calculated = scale * e * value.Z
            if value.Z > 0 && _slope(e, c) > 0 &&
               abs(calculated - P) <= max(1.0e-5, 2.0e-8 * P)
                if isempty(roots) || abs(e - roots[end]) > 1.0e-10 * max(e, 1.0e-8)
                    push!(roots, e)
                end
            end
        end
    end
    return roots
end

function _choose_root(c, roots, phase)
    isempty(roots) && error("no converged mechanically stable density root in the packing domain")
    phase == "vapor" && return roots[1]
    phase == "liquid" && return roots[end]
    gibbs = map(roots) do eta
        value = _kernel(eta, c)
        value.alpha + value.Z - 1 - log(value.Z)
    end
    return roots[argmin(gibbs)]
end

# Gross and Sadowski A.33: composition derivatives at fixed molecular
# density, with independent mole fractions. Differentiating A.4 directly
# includes -(m_k-1)*log(g_kk), missing from the printed A.35.
function _lnphi(T, rho, x, model, value)
    gradient = Vector{Float64}(undef, length(x))
    for i in eachindex(x)
        xc = ComplexF64.(x)
        xc[i] += im * COMPLEX_STEP
        cc = _context(T, xc, model)
        gradient[i] = imag(_kernel(rho * cc.c, cc).alpha) / COMPLEX_STEP
    end
    average = sum(x .* gradient)
    base = value.alpha + value.Z - 1 - log(value.Z) - average
    return gradient .+ base
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous state at fixed molar density. Pressure is in Pa and
Ares is in J/mol. Zero density returns the exact ideal-gas limit. Negative
calculated pressures are permitted; this function does not assert stability.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, model = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _context(T, xx, model)
    eta = rho * c.c
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the physical calculation domain"))
    value = _kernel(eta, c)
    P = rho * R * T * value.Z
    A = R * T * value.alpha
    good = all(isfinite, (P, value.Z, A))
    return (P_Pa=P, Z=value.Z, Ares_J_mol=A, converged=good, eta=eta)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Select the lowest-density ("vapor"), highest-density ("liquid"), or lowest
Gibbs-energy ("stable") mechanically stable root.

Sres_J_mol_K is the residual entropy relative to ideal gas at the same T and
density, matching the supplied public reference. Sres_TP_J_mol_K additionally
provides the same-T,same-P departure entropy from Gross and Sadowski A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T, xx, model = _prepare(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive("P_Pa", P_Pa)
    masses = _masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString || throw(ArgumentError("phase must be a string"))
    selected_phase = lowercase(String(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _context(T, xx, model)
    roots = _roots(c, P, _topology(c))
    eta = _choose_root(c, roots, selected_phase)
    rho = eta / c.c
    value = _kernel(eta, c)
    lnphi = _lnphi(T, rho, xx, model, value)

    # Differentiate reduced Helmholtz energy at fixed rho and composition.
    h = COMPLEX_STEP * max(T, 1.0)
    ct = _context(complex(T, h), xx, model)
    alpha_T = imag(_kernel(rho * ct.c, ct).alpha) / h
    A = R * T * value.alpha
    H = R * T * (-T * alpha_T + value.Z - 1)
    S_rho = R * (-value.alpha - T * alpha_T)
    S_P = S_rho + R * log(value.Z)
    G = R * T * (value.alpha + value.Z - 1 - log(value.Z))
    mass_density = rho * sum(xx .* masses) * 1.0e-3
    actual_pressure = rho * R * T * value.Z
    good = all(isfinite, (rho, value.Z, A, H, S_rho, S_P, G, mass_density)) &&
           all(isfinite, lnphi)
    return (rho_mol_m3=rho, rho_mass_kg_m3=mass_density, Z=value.Z,
            Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S_rho,
            Sres_TP_J_mol_K=S_P, Gres_J_mol=G, lnphi=lnphi,
            converged=good, P_Pa=actual_pressure, T_K=T, eta=eta,
            root_count=length(roots), phase=selected_phase)
end

function _phase_values(c, model, P, edges, liquid)
    roots = _roots(c, P, edges)
    isempty(roots) && return nothing
    eta = liquid ? roots[end] : roots[1]
    rho = eta / c.c
    value = _kernel(eta, c)
    lnphi = _lnphi(c.T, rho, c.x, model, value)
    all(isfinite, lnphi) || return nothing
    return (rho=rho, eta=eta, lnphi=lnphi)
end

_softplus(t) = max(t, 0.0) + log1p(exp(-abs(t)))

function _composition(t)
    if t >= 0
        e = exp(-t)
        return [1 / (1 + e), e / (1 + e)]
    else
        e = exp(t)
        return [e / (1 + e), 1 / (1 + e)]
    end
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, status=message)
end

# Pure-component endpoint of the binary bubble curve.
function _pure_saturation(c, edges)
    length(edges) >= 4 || return nothing
    pmax = _pressure_eta(edges[2], c)
    pmin = _pressure_eta(edges[end - 1], c)
    pmax > max(pmin, 0.0) || return nothing
    lower = max(pmax * 1.0e-11, pmin + 1.0e-8 * (pmax - pmin))
    upper = pmax - 1.0e-8 * (pmax - max(pmin, 0.0))
    0 < lower < upper || return nothing

    function difference(logP)
        P = exp(logP)
        roots = _roots(c, P, edges)
        length(roots) >= 2 || return nothing
        ev, el = roots[1], roots[end]
        el > ev * (1 + 1.0e-5) || return nothing
        vl, vv = _kernel(el, c), _kernel(ev, c)
        gl = vl.alpha + vl.Z - 1 - log(vl.Z)
        gv = vv.alpha + vv.Z - 1 - log(vv.Z)
        return (f=gl - gv, P=P, rhoL=el / c.c, rhoV=ev / c.c)
    end

    a, b = log(lower), log(upper)
    va, vb = difference(a), difference(b)
    if va === nothing || vb === nothing || signbit(va.f) == signbit(vb.f)
        previous = nothing
        previousq = a
        bracket = nothing
        for q in range(a, b; length=121)
            v = difference(q)
            if v !== nothing && previous !== nothing &&
               signbit(v.f) != signbit(previous.f)
                bracket = (previousq, q, previous, v)
                break
            end
            if v !== nothing
                previous, previousq = v, q
            end
        end
        bracket === nothing && return nothing
        a, b, va, vb = bracket
    end
    for iteration in 1:100
        middle = (a + b) / 2
        v = difference(middle)
        v === nothing && return nothing
        if abs(v.f) < 2.0e-9
            return (P_Pa=v.P, y_vapor=copy(c.x),
                    rho_liquid_mol_m3=v.rhoL, rho_vapor_mol_m3=v.rhoV,
                    converged=true, iterations=iteration,
                    log_fugacity_residual=abs(v.f), status="converged pure endpoint")
        end
        if signbit(v.f) == signbit(va.f)
            a, va = middle, v
        else
            b, vb = middle, v
        end
    end
    return nothing
end

function _bubble_column(fun, q, t, base, variable)
    h = 1.0e-4
    if variable == 1
        plus, minus = fun(q + h, t), fun(q - h, t)
    else
        plus, minus = fun(q, t + h), fun(q, t - h)
    end
    if plus !== nothing && minus !== nothing
        return ((plus.f1 - minus.f1) / (2 * h),
                (plus.f2 - minus.f2) / (2 * h))
    elseif plus !== nothing
        return ((plus.f1 - base.f1) / h, (plus.f2 - base.f2) / h)
    elseif minus !== nothing
        return ((base.f1 - minus.f1) / h, (base.f2 - minus.f2) / h)
    end
    return nothing
end

function _bubble_newton(fun, q, t)
    base = fun(q, t)
    base === nothing && return nothing
    for iteration in 1:70
        residual = max(abs(base.f1), abs(base.f2))
        if residual < 2.0e-8
            return (P_Pa=base.P, y_vapor=base.y,
                    rho_liquid_mol_m3=base.rhoL, rho_vapor_mol_m3=base.rhoV,
                    converged=true, iterations=iteration,
                    log_fugacity_residual=residual, status="converged")
        end
        column1 = _bubble_column(fun, q, t, base, 1)
        column2 = _bubble_column(fun, q, t, base, 2)
        (column1 === nothing || column2 === nothing) && return nothing
        j11, j21 = column1
        j12, j22 = column2
        determinant = j11 * j22 - j12 * j21
        isfinite(determinant) && abs(determinant) > 1.0e-13 || return nothing
        dq = (-base.f1 * j22 + j12 * base.f2) / determinant
        dt = (j21 * base.f1 - j11 * base.f2) / determinant
        all(isfinite, (dq, dt)) || return nothing
        factor = min(1.0, 2.0 / max(abs(dq), 1.0e-100),
                     4.0 / max(abs(dt), 1.0e-100))
        dq *= factor
        dt *= factor
        oldmerit = base.f1^2 + base.f2^2
        accepted = false
        step = 1.0
        for trial in 1:16
            candidate = fun(q + step * dq, t + step * dt)
            if candidate !== nothing
                merit = candidate.f1^2 + candidate.f2^2
                if merit < oldmerit * (1 - 1.0e-4 * step)
                    q += step * dq
                    t += step * dt
                    base = candidate
                    accepted = true
                    break
                end
            end
            step /= 2
        end
        accepted || return nothing
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from equality of both component fugacities.
Pressure and vapor composition are solved in logarithmic coordinates with
damped Newton iterations and multiple initial pressures. A successful result
requires distinct, mechanically stable liquid and vapor densities. A failed
search returns converged=false; it is not proof that no equilibrium exists.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T, xx, model = _prepare(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(DimensionMismatch("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    liquid_context = _context(T, xx, model)
    liquid_edges = _topology(liquid_context)
    if xx[1] == 0 || xx[2] == 0
        answer = _pure_saturation(liquid_context, liquid_edges)
        return answer === nothing ?
            _bubble_failure("pure endpoint saturation was not resolved") : answer
    end

    # Per-call caches only: no model or composition persists between calls.
    liquid_cache = Dict{Float64,Any}()
    vapor_cache = Dict{Float64,Any}()
    function liquid_at(q)
        if haskey(liquid_cache, q)
            return liquid_cache[q]
        end
        P = exp(q)
        result = _phase_values(liquid_context, model, P, liquid_edges, true)
        liquid_cache[q] = result
        return result
    end
    function vapor_context_at(t)
        if haskey(vapor_cache, t)
            return vapor_cache[t]
        end
        y = _composition(t)
        c = _context(T, y, model)
        result = (context=c, edges=_topology(c), y=y)
        vapor_cache[t] = result
        return result
    end

    logx1, logx2 = log(xx[1]), log(xx[2])
    function residual(q, t)
        all(isfinite, (q, t)) || return nothing
        -700 < q < 700 && abs(t) < 700 || return nothing
        P = exp(q)
        L = liquid_at(q)
        L === nothing && return nothing
        vc = vapor_context_at(t)
        V = _phase_values(vc.context, model, P, vc.edges, false)
        V === nothing && return nothing
        # Reject the ever-present identical-phase algebraic solution.
        L.rho > V.rho * (1 + 1.0e-5) || return nothing
        logy1 = -_softplus(-t)
        logy2 = -_softplus(t)
        f1 = logx1 + L.lnphi[1] - logy1 - V.lnphi[1]
        f2 = logx2 + L.lnphi[2] - logy2 - V.lnphi[2]
        all(isfinite, (f1, f2)) || return nothing
        return (f1=f1, f2=f2, P=P, y=vc.y, rhoL=L.rho, rhoV=V.rho)
    end

    characteristic_pressure = _pressure_scale(liquid_context)
    ratios = (1.0e-3, 1.0e-2, 1.0e-4, 1.0e-1, 1.0e-5,
              0.5, 1.0e-6, 1.0, 1.0e-8, 1.0e-10)
    for ratio in ratios
        q = log(characteristic_pressure * ratio)
        L = liquid_at(q)
        L === nothing && continue
        # Ideal-vapor estimate of the composition, corrected by the solver.
        t0 = logx1 - logx2 + L.lnphi[1] - L.lnphi[2]
        isfinite(t0) || continue
        for shift in (0.0, 3.0, -3.0)
            answer = _bubble_newton(residual, q, clamp(t0 + shift, -650.0, 650.0))
            answer !== nothing && return answer
        end
    end
    return _bubble_failure("no distinct two-phase bubble point converged from the search starts")
end

end