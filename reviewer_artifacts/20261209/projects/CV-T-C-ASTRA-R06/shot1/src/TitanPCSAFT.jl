module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const NUMBER_DENSITY_FACTOR = N_A * 1e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1e-9
const CS_STEP = 1e-20

# Gross and Sadowski (2001), Table 1. Tuple index 1 represents power zero.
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

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector || throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) || throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(collect(value))
    all(isfinite, v) || throw(ArgumentError("$name must contain finite numbers"))
    return v
end

function _inputs(T, x, m, sigma, energy, kij; masses=nothing)
    temperature = _positive(T, "temperature")
    xx = _vector(x, "x")
    mm = _vector(m, "m")
    ss = _vector(sigma, "sigma_A")
    ee = _vector(energy, "epsilon_K")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are supported"))
    all(length(v) == n for v in (mm, ss, ee)) ||
        throw(ArgumentError("component vectors must have equal lengths"))
    all(v -> v >= 0, xx) || throw(ArgumentError("mole fractions must be nonnegative"))
    sx = sum(xx)
    abs(sx - 1.0) <= 1e-10 ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx
    all(v -> v > 0, mm) || throw(ArgumentError("segment numbers must be positive"))
    all(v -> v > 0, ss) || throw(ArgumentError("segment diameters must be positive"))
    all(v -> v > 0, ee) || throw(ArgumentError("segment energies must be positive"))
    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has incorrect dimensions"))
    all(v -> v isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Matrix{Float64}(kij)
    all(isfinite, kk) || throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(kk[i, i]) <= 1e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    mass = nothing
    if masses !== nothing
        mass = _vector(masses, "molar_mass_g_mol")
        length(mass) == n || throw(ArgumentError("molar masses have incorrect length"))
        all(v -> v > 0, mass) || throw(ArgumentError("molar masses must be positive"))
    end
    return (T=temperature, x=xx, m=mm, sigma=ss, energy=ee, kij=kk, mass=mass)
end

# This internal function deliberately does not normalize x. Unconstrained
# composition derivatives at fixed molecular density are required by A.33.
# It accepts complex T or x for analytic complex-step differentiation.
function _prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.energy[i] / T)) for i in 1:n]
    moments = ntuple(k -> sum(x[i] * p.m[i] * d[i]^(k - 1) for i in 1:n), 4)
    mbar = moments[1]
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    ac = ntuple(i -> A0[i] + f1 * A1[i] + f2 * A2[i], 7)
    bc = ntuple(i -> B0[i] + f1 * B1[i] + f2 * B2[i], 7)
    s1 = zero(T + mbar)
    s2 = zero(T + mbar)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.energy[i] * p.energy[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        s1 += weight * eij
        s2 += weight * eij^2
    end
    return (
        x=x, m=p.m, d=d, moments=moments, mbar=mbar, ac=ac, bc=bc,
        s1=s1, s2=s2,
        q1=moments[2] * moments[3] / (moments[1] * moments[4]),
        q2=moments[3]^3 / (moments[1] * moments[4]^2),
        diameter_ratio=moments[3] / moments[4],
        density_factor=(pi / 6) * NUMBER_DENSITY_FACTOR * moments[4],
        number_factor=(pi / 6) * moments[4]
    )
end

# Both the Helmholtz energy and its analytic density derivative are evaluated
# here. Density-free moment ratios remove the removable singularity at eta=0.
function _core(eta, c)
    v = 1 - eta
    ahs = 3 * c.q1 * eta / v + c.q2 * eta / v^2 +
          (c.q2 - 1) * log1p(-eta)
    zhs = eta / v + 3 * c.q1 * eta / v^2 +
          c.q2 * eta^2 * (3 - eta) / v^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        u = c.d[i] * c.diameter_ratio / 2
        gm1 = eta / v + 3 * u * eta / v^2 + 2 * u^2 * eta^2 / v^3
        rhodg = eta / v^2 +
                u * (3 * eta / v^2 + 6 * eta^2 / v^3) +
                u^2 * (4 * eta^2 / v^3 + 6 * eta^3 / v^4)
        chain = c.x[i] * (c.m[i] - 1)
        ahc -= chain * log1p(gm1)
        zhc -= chain * rhodg / (1 + gm1)
    end

    i1 = c.ac[7] + zero(eta)
    i2 = c.bc[7] + zero(eta)
    di1 = zero(i1)
    di2 = zero(i2)
    for k in 6:-1:1
        di1 = di1 * eta + i1
        di2 = di2 * eta + i2
        i1 = i1 * eta + c.ac[k]
        i2 = i2 * eta + c.bc[k]
    end
    d_eta_i1 = i1 + eta * di1
    d_eta_i2 = i2 + eta * di2
    c1 = inv(1 + c.mbar * (8 * eta - 2 * eta^2) / v^4 +
             (1 - c.mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (v^2 * (2 - eta)^2))
    c2 = -c1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / v^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (v^3 * (2 - eta)^3)
    )
    number_density = eta / c.number_factor
    adisp = -pi * number_density * (2 * i1 * c.s1 + c.mbar * c1 * i2 * c.s2)
    zdisp = -pi * number_density * (
        2 * d_eta_i1 * c.s1 +
        c.mbar * (c1 * d_eta_i2 + c2 * eta * i2) * c.s2
    )
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

_q(eta, c) = eta * _core(eta, c).Z
_slope(eta, c) = imag(_q(complex(eta, CS_STEP), c)) / CS_STEP

function _bisect(f, left, right)
    fl = f(left)
    fr = f(right)
    fl == 0 && return left
    fr == 0 && return right
    signbit(fl) != signbit(fr) || throw(ArgumentError("root is not bracketed"))
    for iteration in 1:100
        mid = left + (right - left) / 2
        (mid == left || mid == right) && return mid
        fm = f(mid)
        fm == 0 && return mid
        if signbit(fm) == signbit(fl)
            left = mid
            fl = fm
        else
            right = mid
        end
    end
    return left + (right - left) / 2
end

function _minimum_slope(left, right, c)
    golden = (sqrt(5.0) - 1) / 2
    u = right - golden * (right - left)
    v = left + golden * (right - left)
    fu = _slope(u, c)
    fv = _slope(v, c)
    for iteration in 1:42
        if fu < fv
            right = v
            v = u
            fv = fu
            u = right - golden * (right - left)
            fu = _slope(u, c)
        else
            left = u
            u = v
            fu = fv
            v = left + golden * (right - left)
            fv = _slope(v, c)
        end
    end
    return fu < fv ? u : v
end

# Locate spinodals before solving for pressure. Adding local slope minima
# helps resolve the narrow negative-slope interval near a critical point.
function _isotherm(c)
    grid = vcat(
        collect(range(0.0, ETA_MAX; length=321)),
        [10.0^t for t in range(-12.0, log10(0.03); length=48)]
    )
    sort!(grid)
    unique!(grid)
    slopes = [_slope(e, c) for e in grid]
    all(isfinite, slopes) || throw(DomainError(c.mbar, "nonfinite EOS derivative"))
    extra = Float64[]
    for i in 2:(length(grid) - 1)
        if slopes[i] < slopes[i - 1] && slopes[i] < slopes[i + 1]
            push!(extra, _minimum_slope(grid[i - 1], grid[i + 1], c))
        end
    end
    append!(grid, extra)
    sort!(grid)
    unique!(grid)
    slopes = [_slope(e, c) for e in grid]
    stationary = Float64[]
    for i in 1:(length(grid) - 1)
        if slopes[i] == 0
            push!(stationary, grid[i])
        elseif signbit(slopes[i]) != signbit(slopes[i + 1])
            push!(stationary, _bisect(e -> _slope(e, c), grid[i], grid[i + 1]))
        end
    end
    bounds = Float64[0.0]
    for e in sort(stationary)
        if e > bounds[end] + 1e-12 && e < ETA_MAX - 1e-12
            push!(bounds, e)
        end
    end
    push!(bounds, ETA_MAX)
    return bounds
end

function _solve_level(target, left, right, c)
    qleft = _q(left, c)
    qright = _q(right, c)
    qleft == target && return left
    qright == target && return right
    eta = left == 0 ? min(target, right / 2) : (left + right) / 2
    best = eta
    besterr = Inf
    for iteration in 1:100
        f = _q(eta, c) - target
        if abs(f) < besterr
            best = eta
            besterr = abs(f)
        end
        abs(f) <= 2e-12 * abs(target) && return eta
        if f < 0
            left = eta
        else
            right = eta
        end
        derivative = _slope(eta, c)
        proposed = eta - f / derivative
        if !isfinite(proposed) || !(left < proposed < right) || derivative <= 0
            proposed = left + (right - left) / 2
        end
        if proposed == eta || proposed == left || proposed == right
            return best
        end
        eta = proposed
    end
    return best
end

function _roots(T, P, c, bounds)
    target = P * c.density_factor / (R * T)
    roots = Float64[]
    for i in 1:(length(bounds) - 1)
        left = bounds[i]
        right = bounds[i + 1]
        _slope((left + right) / 2, c) > 0 || continue
        qleft = _q(left, c)
        qright = _q(right, c)
        if qleft <= target <= qright
            eta = _solve_level(target, left, right, c)
            if eta > 0 && _slope(eta, c) > 1e-10
                if isempty(roots) || abs(eta - roots[end]) > 1e-10 * max(eta, roots[end])
                    push!(roots, eta)
                end
            end
        end
    end
    return roots
end

# A.33, with composition derivatives at fixed T and total molar density.
# Differentiating A.4 itself includes the explicit chain derivative omitted
# from the printed A.35.
function _chemical(T, eta, x, p, c)
    base = _core(eta, c)
    density = eta / c.density_factor
    ax = zeros(length(x))
    for i in eachindex(x)
        xp = complex.(x)
        xp[i] += complex(0.0, CS_STEP)
        cp = _prepare(T, xp, p)
        ax[i] = imag(_core(density * cp.density_factor, cp).a) / CS_STEP
    end
    projection = sum(x .* ax)
    mu = [base.a + base.Z - 1 + ax[i] - projection for i in eachindex(x)]
    return (a=base.a, Z=base.Z, mu=mu)
end

function _failed_state(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN,
        lnphi=fill(NaN, n), converged=false, message=message
    )
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate non-associating PC-SAFT at fixed total molar density. Pressure is in
Pa and residual molar Helmholtz energy is in J/mol. The zero-density limit
is supported. Negative calculated pressure or mechanical instability is
reported as an EOS result, not interpreted as an equilibrium phase.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    density = Float64(rho_mol_m3)
    isfinite(density) && density >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _prepare(p.T, p.x, p)
    eta = density * c.density_factor
    0 <= eta <= ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the supported physical domain"))
    q = _core(eta, c)
    pressure = density * R * p.T * q.Z
    ares = R * p.T * q.a
    ok = isfinite(pressure) && isfinite(q.Z) && isfinite(ares)
    return (
        P_Pa=pressure, Z=q.Z, Ares_J_mol=ares, eta=eta,
        mechanically_stable=_slope(eta, c) > 0, converged=ok
    )
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)

Return a homogeneous state. `phase` is "vapor", "liquid", or "stable".
Vapor/liquid select the lowest/highest mechanically stable density root.
Stable selects the homogeneous root of least molar Gibbs energy.

Ares and Sres use the ideal gas at the same T and density. Hres uses the
ideal gas at the same T and pressure. The additional Sres_TP_J_mol_K
provides entropy departure at the same T and pressure (A.47).
kij is temperature-independent.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K, molar_mass_g_mol, kij, phase)
    p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    P = _positive(P_Pa, "pressure")
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be \"stable\", \"vapor\", or \"liquid\""))
    c = _prepare(p.T, p.x, p)
    bounds = _isotherm(c)
    roots = _roots(p.T, P, c, bounds)
    isempty(roots) && return _failed_state(length(p.x), "No mechanically stable density root found")
    index = if phase == "vapor"
        1
    elseif phase == "liquid"
        length(roots)
    else
        gibbs = map(roots) do eta
            q = _core(eta, c)
            z = P * c.density_factor / (eta * R * p.T)
            q.a + z - 1 - log(z)
        end
        argmin(gibbs)
    end
    eta = roots[index]
    density = eta / c.density_factor
    q = _chemical(p.T, eta, p.x, p, c)
    # Using imposed pressure in logarithms avoids subtractive loss of accuracy
    # in Z on a dense, low-pressure branch.
    z = P / (density * R * p.T)
    pressure_error = density * R * p.T * q.Z - P
    ct = _prepare(complex(p.T, CS_STEP), p.x, p)
    aT = imag(_core(density * ct.density_factor, ct).a) / CS_STEP
    ares = R * p.T * q.a
    hres = R * p.T * (-p.T * aT + z - 1)
    # Sres(T,v) = -(d Ares/dT)_v. A.47 converts to Sres(T,P).
    # The required public entropy field uses the same-density convention.
    sres = R * (-p.T * aT - q.a)
    sres_tp = sres + R * log(z)
    lnphi = q.mu .- log(z)
    ok = all(isfinite, (density, z, ares, hres, sres, sres_tp)) &&
         all(isfinite, lnphi) &&
         abs(pressure_error) <= max(1e-4, 5e-8 * P)
    return (
        rho_mol_m3=density,
        rho_kg_m3=density * sum(p.x .* p.mass) / 1000,
        Z=z, Ares_J_mol=ares, Hres_J_mol=hres, Sres_J_mol_K=sres,
        Sres_TP_J_mol_K=sres_tp,
        lnphi=lnphi, mu_res_over_RT=q.mu,
        eta=eta, root_count=length(roots), phase=String(phase),
        pressure_error_Pa=pressure_error,
        converged=ok,
        message=ok ? "Converged" : "Density root did not meet the pressure residual tolerance"
    )
end

# Fugacities for the bubble solver, without computing caloric properties.
function _fugacity(T, P, x, p, phase, c, bounds)
    roots = _roots(T, P, c, bounds)
    isempty(roots) && return nothing
    eta = phase == :liquid ? roots[end] : roots[1]
    density = eta / c.density_factor
    q = _chemical(T, eta, x, p, c)
    z = P / (density * R * T)
    lnphi = q.mu .- log(z)
    all(isfinite, lnphi) || return nothing
    return (
        n=density, eta=eta, Z=z, a=q.a, lnphi=lnphi,
        pressure_error=density * R * T * q.Z - P
    )
end

function _failed_bubble(message)
    return (
        P_Pa=NaN, y_vapor=[NaN, NaN],
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message
    )
end

function _pure_parameters(p, i)
    return (
        T=p.T, x=[1.0], m=[p.m[i]], sigma=[p.sigma[i]],
        energy=[p.energy[i]], kij=zeros(1, 1),
        mass=p.mass === nothing ? nothing : [p.mass[i]]
    )
end

# Pure saturation is also used for binary endpoints and optional initial
# guesses. No critical constants or compound-specific correlations are used.
function _pure_saturation(T, p, component)
    pp = _pure_parameters(p, component)
    c = _prepare(T, pp.x, pp)
    bounds = _isotherm(c)
    length(bounds) >= 4 || return nothing
    scale = R * T / c.density_factor
    qhigh = _q(bounds[2], c)
    qlow = max(0.0, _q(bounds[end - 1], c))
    qhigh > qlow && qhigh > 0 || return nothing
    plow = scale * max(qlow * (1 + 1e-8), qhigh * 1e-12)
    phigh = scale * qhigh * (1 - 1e-8)
    plow < phigh || return nothing

    function residual(lp)
        pressure = exp(lp)
        roots = _roots(T, pressure, c, bounds)
        length(roots) >= 2 || return nothing
        ev = roots[1]
        el = roots[end]
        nv = ev / c.density_factor
        nl = el / c.density_factor
        zv = pressure / (nv * R * T)
        zl = pressure / (nl * R * T)
        av = _core(ev, c).a
        al = _core(el, c).a
        difference = al + zl - log(zl) - av - zv + log(zv)
        return (f=difference, nl=nl, nv=nv, P=pressure)
    end

    previous = nothing
    previous_lp = 0.0
    bracket = nothing
    for lp in range(log(plow), log(phigh); length=65)
        value = residual(lp)
        if value === nothing
            previous = nothing
            continue
        end
        if abs(value.f) < 1e-10
            return value
        end
        if previous !== nothing && signbit(previous.f) != signbit(value.f)
            bracket = (previous_lp, lp, previous.f)
            break
        end
        previous = value
        previous_lp = lp
    end
    bracket === nothing && return nothing
    left, right, fl = bracket
    result = nothing
    for iteration in 1:85
        mid = (left + right) / 2
        result = residual(mid)
        result === nothing && return nothing
        abs(result.f) < 1e-10 && return result
        if signbit(result.f) == signbit(fl)
            left = mid
            fl = result.f
        else
            right = mid
        end
    end
    return result !== nothing && abs(result.f) < 1e-8 ? result : nothing
end

function _vapor_composition(u)
    if u >= 0
        v = exp(-u)
        return [1 / (1 + v), v / (1 + v)]
    else
        v = exp(u)
        return [v / (1 + v), 1 / (1 + v)]
    end
end

function _bubble_evaluation(lp, u, T, x, p, cl, il, cache)
    isfinite(lp) && isfinite(u) && -650 < lp < 650 && abs(u) < 80 ||
        return nothing
    pressure = exp(lp)
    vapor = get!(cache, u) do
        y = _vapor_composition(u)
        cv = _prepare(T, y, p)
        (y=y, c=cv, bounds=_isotherm(cv))
    end
    liquid = _fugacity(T, pressure, x, p, :liquid, cl, il)
    liquid === nothing && return nothing
    gas = _fugacity(T, pressure, vapor.y, p, :vapor, vapor.c, vapor.bounds)
    gas === nothing && return nothing
    liquid.n > gas.n * (1 + 1e-6) || return nothing
    residual = (
        log(x[1]) + liquid.lnphi[1] - log(vapor.y[1]) - gas.lnphi[1],
        log(x[2]) + liquid.lnphi[2] - log(vapor.y[2]) - gas.lnphi[2]
    )
    all(isfinite, residual) || return nothing
    return (r=residual, liquid=liquid, vapor=gas, y=vapor.y, P=pressure)
end

function _difference(plus, minus, base, step)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2 * step),
                (plus.r[2] - minus.r[2]) / (2 * step))
    elseif plus !== nothing
        return ((plus.r[1] - base.r[1]) / step,
                (plus.r[2] - base.r[2]) / step)
    elseif minus !== nothing
        return ((base.r[1] - minus.r[1]) / step,
                (base.r[2] - minus.r[2]) / step)
    end
    return nothing
end

function _bubble_newton(seed, T, x, p, cl, il, cache)
    lp, u = seed
    q = _bubble_evaluation(lp, u, T, x, p, cl, il, cache)
    q === nothing && return nothing
    step = 1e-4
    for iteration in 1:45
        r1, r2 = q.r
        norm2 = r1^2 + r2^2
        jp = _difference(
            _bubble_evaluation(lp + step, u, T, x, p, cl, il, cache),
            _bubble_evaluation(lp - step, u, T, x, p, cl, il, cache),
            q, step
        )
        jy = _difference(
            _bubble_evaluation(lp, u + step, T, x, p, cl, il, cache),
            _bubble_evaluation(lp, u - step, T, x, p, cl, il, cache),
            q, step
        )
        (jp === nothing || jy === nothing) && return nothing
        j11, j21 = jp
        j12, j22 = jy
        determinant = j11 * j22 - j12 * j21
        isfinite(determinant) && abs(determinant) > 1e-12 || return nothing
        # Exclude the continuum of trivial, identical-phase solutions.
        if max(abs(r1), abs(r2)) < 2e-9 &&
           q.liquid.n > q.vapor.n * 1.0005 &&
           abs(determinant) > 1e-8
            return q
        end
        delta_p = (-r1 * j22 + j12 * r2) / determinant
        delta_y = (j21 * r1 - j11 * r2) / determinant
        all(isfinite, (delta_p, delta_y)) || return nothing
        limiter = max(1.0, abs(delta_p) / 1.5, abs(delta_y) / 3.0)
        delta_p /= limiter
        delta_y /= limiter
        accepted = false
        damping = 1.0
        for backtrack in 0:13
            candidate = _bubble_evaluation(
                lp + damping * delta_p, u + damping * delta_y,
                T, x, p, cl, il, cache
            )
            if candidate !== nothing
                newnorm = candidate.r[1]^2 + candidate.r[2]^2
                if newnorm < norm2 * (1 - 1e-4 * damping)
                    lp += damping * delta_p
                    u += damping * delta_y
                    q = candidate
                    accepted = true
                    break
                end
            end
            damping /= 2
        end
        accepted || return nothing
    end
    return nothing
end

function _bubble_result(q)
    tolerance = max(1e-4, 1e-7 * q.P)
    ok = abs(q.liquid.pressure_error) <= tolerance &&
         abs(q.vapor.pressure_error) <= tolerance &&
         maximum(abs, q.r) < 2e-8
    return (
        P_Pa=q.P, y_vapor=copy(q.y),
        rho_liquid_mol_m3=q.liquid.n,
        rho_vapor_mol_m3=q.vapor.n,
        lnphi_liquid=copy(q.liquid.lnphi),
        lnphi_vapor=copy(q.vapor.lnphi),
        log_fugacity_residual=collect(q.r),
        converged=ok,
        message=ok ? "Converged" : "Phase pressure residual exceeded tolerance"
    )
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)

Solve a binary isothermal bubble point by equality of both component
fugacities. Returns pressure, vapor composition, both molar densities and
a convergence flag. Exact pure-composition endpoints use pure saturation.
A failed or unresolved near-critical calculation returns converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K, molar_mass_g_mol, kij)
    p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij; masses=molar_mass_g_mol)
    length(p.x) == 2 || throw(ArgumentError("bubble_point requires two components"))
    T = p.T
    x = p.x
    if x[1] == 0 || x[2] == 0
        component = x[1] == 0 ? 2 : 1
        sat = _pure_saturation(T, p, component)
        sat === nothing && return _failed_bubble("No pure-component saturation solution found")
        ql = evaluate_pressure(T, sat.nl, x, p.m, p.sigma, p.energy, p.kij)
        qv = evaluate_pressure(T, sat.nv, x, p.m, p.sigma, p.energy, p.kij)
        ok = sat.nl > sat.nv &&
             abs(ql.P_Pa - sat.P) <= max(1e-4, 1e-7 * sat.P) &&
             abs(qv.P_Pa - sat.P) <= max(1e-4, 1e-7 * sat.P)
        return (
            P_Pa=sat.P, y_vapor=copy(x),
            rho_liquid_mol_m3=sat.nl, rho_vapor_mol_m3=sat.nv,
            converged=ok,
            message=ok ? "Converged pure endpoint" : "Endpoint pressure residual exceeded tolerance"
        )
    end

    cl = _prepare(T, x, p)
    il = _isotherm(cl)
    scale = R * T / cl.density_factor
    seeds = Tuple{Float64, Float64}[]

    sat1 = _pure_saturation(T, p, 1)
    sat2 = _pure_saturation(T, p, 2)
    if sat1 !== nothing && sat2 !== nothing
        guess = x[1] * sat1.P + x[2] * sat2.P
        ratio = log(x[1] * sat1.P) - log(x[2] * sat2.P)
        push!(seeds, (log(guess), ratio))
    end

    # Dense-liquid fugacities give parameterized initial partial pressures.
    # These estimates do not presume ideality in the final calculation.
    qfloor = length(il) >= 4 ? max(0.0, _q(il[end - 1], cl)) : 0.0
    start_pressure = scale * max(1e-7, 1.002 * qfloor)
    pressures = vcat([start_pressure], scale .* [1e-5, 1e-4, 1e-3, 0.003, 0.01, 0.03, 0.1])
    for pressure in pressures
        liquid = _fugacity(T, pressure, x, p, :liquid, cl, il)
        liquid === nothing && continue
        l1 = log(x[1]) + liquid.lnphi[1]
        l2 = log(x[2]) + liquid.lnphi[2]
        largest = max(l1, l2)
        logsum = largest + log(exp(l1 - largest) + exp(l2 - largest))
        lp = log(pressure) + logsum
        u = l1 - l2
        push!(seeds, (lp, u))
        push!(seeds, (log(pressure), u))
        push!(seeds, (lp - 0.5, u))
        push!(seeds, (lp + 0.5, u))
    end

    # Additional starts cover cases in which a pure component is supercritical.
    ux = log(x[1]) - log(x[2])
    for fraction in (0.001, 0.01, 0.05), offset in (-3.0, 3.0)
        push!(seeds, (log(scale * fraction), ux + offset))
    end
    unique!(seeds)
    cache = Dict{Float64, Any}()
    for seed in seeds
        result = _bubble_newton(seed, T, x, p, cl, il, cache)
        if result !== nothing
            output = _bubble_result(result)
            output.converged && return output
        end
        # Keep memory bounded without sharing state between public calls.
        length(cache) > 1500 && empty!(cache)
    end
    return _failed_bubble(
        "No distinct liquid-vapor bubble solution converged; the state may be single phase or near critical"
    )
end

end