module TitanPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, N_A

const R = 8.31446261815324
const N_A = 6.02214076e23
const ANGSTROM3 = 1.0e-30
const ETA_MAX = (pi / (3 * sqrt(2.0))) * (1 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

# Gross and Sadowski (2001), Table 1; index order is powers 0:6.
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

struct Model
    m::Vector{Float64}
    sigma::Vector{Float64}
    epsilon::Vector{Float64}
    pair1::Matrix{Float64}
    pair2::Matrix{Float64}
end

function positive_scalar(value, label)
    value isa Real || throw(ArgumentError("$label must be real"))
    v = Float64(value)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("$label must be finite and positive"))
    return v
end

function numeric_vector(value, label)
    (value isa AbstractVector || value isa Tuple) ||
        throw(ArgumentError("$label must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$label must contain real numbers"))
    result = Float64[v for v in value]
    all(isfinite, result) ||
        throw(ArgumentError("$label must contain finite numbers"))
    return result
end

function make_model(m, sigma, epsilon, kij)
    mm = numeric_vector(m, "m")
    ss = numeric_vector(sigma, "sigma_A")
    ee = numeric_vector(epsilon, "epsilon_K")
    n = length(mm)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    length(ss) == n && length(ee) == n ||
        throw(ArgumentError("component parameter dimensions disagree"))
    all(v -> v > 0, mm) && all(v -> v > 0, ss) && all(v -> v > 0, ee) ||
        throw(ArgumentError("m, sigma_A, and epsilon_K must be positive"))
    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have dimensions ($n, $n)"))
    all(v -> v isa Real && isfinite(v), kij) ||
        throw(ArgumentError("kij must contain finite real numbers"))
    kk = Matrix{Float64}(kij)
    for i in 1:n
        abs(kk[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have a zero diagonal"))
        kk[i, i] = 0.0
        for j in (i + 1):n
            abs(kk[i, j] - kk[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            v = (kk[i, j] + kk[j, i]) / 2
            kk[i, j] = v
            kk[j, i] = v
        end
    end
    pair1 = zeros(n, n)
    pair2 = zeros(n, n)
    for i in 1:n, j in 1:n
        sij = (ss[i] + ss[j]) / 2
        eij = sqrt(ee[i]) * sqrt(ee[j]) * (1 - kk[i, j])
        prefactor = mm[i] * mm[j] * sij^3
        pair1[i, j] = prefactor * eij
        pair2[i, j] = prefactor * eij^2
    end
    all(isfinite, pair1) && all(isfinite, pair2) ||
        throw(ArgumentError("parameters exceed the numerical range"))
    return Model(mm, ss, ee, pair1, pair2)
end

function composition(x, n)
    xx = numeric_vector(x, "composition")
    length(xx) == n ||
        throw(ArgumentError("composition and component dimensions disagree"))
    all(v -> 0 <= v <= 1, xx) ||
        throw(ArgumentError("mole fractions must lie in [0, 1]"))
    s = sum(xx)
    abs(s - 1) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    return xx ./ s
end

function masses(molar_mass, n)
    mw = numeric_vector(molar_mass, "molar_mass_g_mol")
    length(mw) == n ||
        throw(ArgumentError("molar mass and component dimensions disagree"))
    all(v -> v > 0, mw) ||
        throw(ArgumentError("molar masses must be positive"))
    return mw
end

# This internal function deliberately accepts unconstrained complex compositions.
# Composition derivatives are taken at fixed molecular density, without
# renormalizing the perturbed mole fractions (Appendix A.33).
function prepare(T, x, model::Model)
    n = length(x)
    d = [model.sigma[i] * (1 - 0.12 * exp(-3 * model.epsilon[i] / T))
         for i in 1:n]
    s0 = sum(x[i] * model.m[i] for i in 1:n)
    s1 = sum(x[i] * model.m[i] * d[i] for i in 1:n)
    s2 = sum(x[i] * model.m[i] * d[i]^2 for i in 1:n)
    s3 = sum(x[i] * model.m[i] * d[i]^3 for i in 1:n)
    f1 = (s0 - 1) / s0
    f2 = f1 * (s0 - 2) / s0
    aa = [A0[i] + f1 * A1[i] + f2 * A2[i] for i in 1:7]
    bb = [B0[i] + f1 * B1[i] + f2 * B2[i] for i in 1:7]
    e1 = sum(x[i] * x[j] * model.pair1[i, j]
             for i in 1:n, j in 1:n) / T
    e2 = sum(x[i] * x[j] * model.pair2[i, j]
             for i in 1:n, j in 1:n) / T^2
    number_per_eta = 6 / (pi * s3)
    rho_per_eta = number_per_eta / (N_A * ANGSTROM3)
    return (T=T, mbar=s0, halfd=d ./ 2,
            weights=[x[i] * (model.m[i] - 1) for i in 1:n],
            q=s1 * s2 / (s0 * s3), r=s2^3 / (s0 * s3^2),
            z2_per_eta=s2 / s3, aa=aa, bb=bb, e1=e1, e2=e2,
            number_per_eta=number_per_eta, rho_per_eta=rho_per_eta,
            pressure_scale=rho_per_eta * R * T)
end

# Return I(eta) and d[eta I(eta)]/deta using Horner evaluation.
function integral_polynomial(coefficients, eta)
    value = coefficients[7]
    derivative = zero(value + eta)
    for j in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[j]
    end
    return value, value + eta * derivative
end

# Analytic Helmholtz energy and pressure, valid also at eta = 0.
# Factoring the density out of the BMCSL moments removes 0/0 expressions.
function core(c, eta)
    u = 1 - eta
    z2 = eta * c.z2_per_eta
    ahs = 3 * c.q * eta / u + c.r * eta / u^2 +
          (c.r - 1) * log1p(-eta)
    zhs = eta / u + 3 * c.q * eta / u^2 +
          c.r * eta^2 * (3 - eta) / u^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.halfd)
        h = c.halfd[i]
        gm1 = eta / u + h * 3 * z2 / u^2 +
              h^2 * 2 * z2^2 / u^3
        rdg = eta / u^2 +
              h * (3 * z2 / u^2 + 6 * z2 * eta / u^3) +
              h^2 * (4 * z2^2 / u^3 + 6 * z2^2 * eta / u^4)
        ahc -= c.weights[i] * log1p(gm1)
        zhc -= c.weights[i] * rdg / (1 + gm1)
    end

    c1 = inv(1 + c.mbar * (8 * eta - 2 * eta^2) / u^4 +
             (1 - c.mbar) *
             (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
             (u^2 * (2 - eta)^2))
    c2 = -c1^2 *
         (c.mbar * (-4 * eta^2 + 20 * eta + 8) / u^5 +
          (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
          (u^3 * (2 - eta)^3))
    i1, j1 = integral_polynomial(c.aa, eta)
    i2, j2 = integral_polynomial(c.bb, eta)
    number_density = eta * c.number_per_eta
    adisp = -pi * number_density *
            (2 * i1 * c.e1 + c.mbar * c1 * i2 * c.e2)
    zdisp = -pi * number_density *
            (2 * j1 * c.e1 + c.mbar * (c1 * j2 + c2 * eta * i2) * c.e2)
    return (a=ahc + adisp, Z=1 + zhc + zdisp)
end

function reduced_helmholtz(T, rho, x, model)
    c = prepare(T, x, model)
    return core(c, rho / c.rho_per_eta).a
end

scaled_pressure(c, eta) = eta * core(c, eta).Z

function pressure_slope(c, eta)
    return imag(scaled_pressure(c, complex(eta, COMPLEX_STEP))) / COMPLEX_STEP
end

function bisect(f, lower, upper)
    a, b = Float64(lower), Float64(upper)
    fa, fb = f(a), f(b)
    isfinite(fa) && isfinite(fb) ||
        throw(ErrorException("nonfinite value while bracketing a root"))
    fa == 0 && return a
    fb == 0 && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("root is not bracketed"))
    for iteration in 1:160
        mid = a + (b - a) / 2
        (mid == a || mid == b) && return mid
        fm = f(mid)
        isfinite(fm) ||
            throw(ErrorException("nonfinite value during root refinement"))
        fm == 0 && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
        if b - a <= 4 * eps(Float64) * max(abs(mid), 1.0e-25)
            return a + (b - a) / 2
        end
    end
    throw(ErrorException("bracketed root refinement did not converge"))
end

# Locate spinodals, then separate monotonically increasing pressure branches.
# This avoids losing two density roots when a pressure grid crosses both of
# them in one interval. No chemical-identity-dependent initial guesses are used.
function stable_intervals(c)
    grid = vcat(0.0,
                exp.(range(log(1.0e-12), log(0.02), length=70)),
                collect(range(0.02, ETA_MAX, length=801)))
    sort!(grid)
    unique!(grid)
    boundaries = Float64[0.0]
    previous_eta = grid[1]
    previous_slope = pressure_slope(c, previous_eta)
    isfinite(previous_slope) ||
        throw(ErrorException("nonfinite pressure derivative"))
    for eta in grid[2:end]
        slope = pressure_slope(c, eta)
        isfinite(slope) ||
            throw(ErrorException("nonfinite pressure derivative"))
        if slope == 0
            push!(boundaries, eta)
        elseif previous_slope != 0 && signbit(slope) != signbit(previous_slope)
            root = bisect(e -> pressure_slope(c, e), previous_eta, eta)
            push!(boundaries, root)
        end
        previous_eta, previous_slope = eta, slope
    end
    push!(boundaries, ETA_MAX)
    sort!(boundaries)
    unique!(boundaries)
    intervals = Tuple{Float64,Float64}[]
    for j in 1:(length(boundaries) - 1)
        lo, hi = boundaries[j], boundaries[j + 1]
        if hi > lo && pressure_slope(c, (lo + hi) / 2) > 0
            push!(intervals, (lo, hi))
        end
    end
    isempty(intervals) &&
        throw(ErrorException("no mechanically stable density branch was found"))
    return intervals
end

function density_roots(c, P, intervals)
    target = P / c.pressure_scale
    roots = Float64[]
    for (lo, hi) in intervals
        flo = scaled_pressure(c, lo) - target
        fhi = scaled_pressure(c, hi) - target
        if flo <= 0 && fhi >= 0
            eta = if flo == 0
                lo
            elseif fhi == 0
                hi
            else
                bisect(e -> scaled_pressure(c, e) - target, lo, hi)
            end
            if eta > 0 &&
               (isempty(roots) || abs(eta - roots[end]) > 1.0e-12)
                push!(roots, eta)
            end
        end
    end
    return roots
end

function ln_fugacity(T, rho, x, model, state)
    state.Z > 0 ||
        throw(DomainError(state.Z, "fugacity requires positive pressure"))
    derivatives = zeros(length(x))
    for k in eachindex(x)
        xc = ComplexF64.(x)
        xc[k] += complex(0.0, COMPLEX_STEP)
        derivatives[k] =
            imag(reduced_helmholtz(T, rho, xc, model)) / COMPLEX_STEP
    end
    mean_derivative = sum(x .* derivatives)
    mu = state.a + state.Z - 1 .+ derivatives .- mean_derivative
    return mu .- log(state.Z)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate a homogeneous non-associating PC-SAFT state at fixed molar density.
Returns pressure in Pa, total Z, and residual Helmholtz energy in J/mol.
Zero density is accepted as the analytic ideal-gas limit. Negative density
and packing fractions at or above the close-packing bound are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T = positive_scalar(T_K, "temperature")
    model = make_model(m, sigma_A, epsilon_K, kij)
    xx = composition(x, length(model.m))
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = prepare(T, xx, model)
    eta = rho / c.rho_per_eta
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction is outside the fluid domain"))
    s = core(c, eta)
    P = rho * R * T * s.Z
    A = R * T * s.a
    all(isfinite, (P, s.Z, A)) ||
        throw(ErrorException("fixed-density evaluation produced a nonfinite value"))
    return (P_Pa=P, Z=s.Z, Ares_J_mol=A, converged=true, eta=eta)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density for phase "vapor", "liquid", or "stable". Vapor and liquid select
the lowest and highest mechanically stable density roots; stable selects the
minimum homogeneous molar Gibbs energy.

Sres_J_mol_K uses the fixed-(T,rho) ideal-gas reference of the supplied public
table. Sres_PT_J_mol_K additionally supplies the fixed-(T,P) convention.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    T = positive_scalar(T_K, "temperature")
    P = positive_scalar(P_Pa, "pressure")
    model = make_model(m, sigma_A, epsilon_K, kij)
    xx = composition(x, length(model.m))
    mw = masses(molar_mass_g_mol, length(xx))
    phase isa AbstractString ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selected_phase = lowercase(String(phase))
    selected_phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = prepare(T, xx, model)
    intervals = stable_intervals(c)
    roots = density_roots(c, P, intervals)
    isempty(roots) &&
        throw(ErrorException("no density root at the requested pressure"))

    eta = if selected_phase == "vapor"
        first(roots)
    elseif selected_phase == "liquid"
        last(roots)
    else
        gibbs = map(roots) do e
            s = core(c, e)
            s.a + s.Z - 1 - log(s.Z)
        end
        roots[argmin(gibbs)]
    end
    rho = eta * c.rho_per_eta
    s = core(c, eta)
    calculated_P = rho * R * T * s.Z
    pressure_error = abs(calculated_P - P)
    pressure_error <= max(1.0e-4, 1.0e-8 * P) ||
        throw(ErrorException("density root failed its pressure residual check"))
    lp = ln_fugacity(T, rho, xx, model, s)
    h = COMPLEX_STEP * T
    aT = imag(reduced_helmholtz(complex(T, h), rho, xx, model)) / h
    A = R * T * s.a
    H = R * T * (-T * aT + s.Z - 1)
    S = R * (-s.a - T * aT)
    Spt = S + R * log(s.Z)
    G = R * T * (s.a + s.Z - 1 - log(s.Z))
    all(isfinite, (rho, s.Z, A, H, S, Spt, G)) && all(isfinite, lp) ||
        throw(ErrorException("state evaluation produced a nonfinite value"))
    return (rho_mol_m3=rho, rho_mass_kg_m3=rho * sum(xx .* mw) / 1000,
            Z=s.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_PT_J_mol_K=Spt, Gres_J_mol=G,
            lnphi=lp, phi=exp.(lp), converged=true,
            eta=eta, P_calculated_Pa=calculated_P,
            pressure_residual=pressure_error / P,
            density_roots_mol_m3=roots .* c.rho_per_eta)
end

function logistic(w)
    if w >= 0
        z = exp(-w)
        return 1 / (1 + z)
    else
        z = exp(w)
        return z / (1 + z)
    end
end

logit(y) = log(y) - log1p(-y)

# A bubble trial solves pressure separately in the two phases. Invalid or
# collapsed phase pairs are excluded before evaluating an equilibrium residual.
function bubble_trial(logP, w, setup)
    isfinite(logP) && isfinite(w) && -80 < logP < 80 && abs(w) < 36 ||
        return nothing
    P = exp(logP)
    y1 = logistic(w)
    y = [y1, 1 - y1]
    lr = density_roots(setup.liquid, P, setup.intervals)
    isempty(lr) && return nothing
    el = last(lr)
    vapor = prepare(setup.T, y, setup.model)
    vi = stable_intervals(vapor)
    vr = density_roots(vapor, P, vi)
    isempty(vr) && return nothing
    ev = first(vr)
    rhol = el * setup.liquid.rho_per_eta
    rhov = ev * vapor.rho_per_eta
    rhol > rhov * (1 + 1.0e-6) || return nothing
    sl = core(setup.liquid, el)
    sv = core(vapor, ev)
    sl.Z > 0 && sv.Z > 0 || return nothing
    ll = ln_fugacity(setup.T, rhol, setup.x, setup.model, sl)
    lv = ln_fugacity(setup.T, rhov, y, setup.model, sv)
    residual = (log(setup.x[1]) + ll[1] - log(y[1]) - lv[1],
                log(setup.x[2]) + ll[2] - log(y[2]) - lv[2])
    all(isfinite, residual) || return nothing
    error = max(abs(residual[1]), abs(residual[2]))
    pl = rhol * R * setup.T * sl.Z
    pv = rhov * R * setup.T * sv.Z
    return (P=P, y=y, rhol=rhol, rhov=rhov,
            residual=residual, error=error,
            pressure_error=max(abs(pl - P), abs(pv - P)) / P)
end

function jacobian_column(base, plus, minus, h)
    if plus !== nothing && minus !== nothing
        return ((plus.residual[1] - minus.residual[1]) / (2 * h),
                (plus.residual[2] - minus.residual[2]) / (2 * h))
    elseif plus !== nothing
        return ((plus.residual[1] - base.residual[1]) / h,
                (plus.residual[2] - base.residual[2]) / h)
    elseif minus !== nothing
        return ((base.residual[1] - minus.residual[1]) / h,
                (base.residual[2] - minus.residual[2]) / h)
    end
    return nothing
end

function bubble_result(trial, iterations)
    return (P_Pa=trial.P, y_vapor=copy(trial.y),
            rho_liquid_mol_m3=trial.rhol,
            rho_vapor_mol_m3=trial.rhov, converged=true,
            fugacity_residual=trial.error,
            pressure_residual=trial.pressure_error,
            iterations=iterations)
end

function newton_bubble(logP, w, setup)
    current = bubble_trial(logP, w, setup)
    current === nothing && return nothing
    for iteration in 1:55
        if current.error < 2.0e-9 && current.pressure_error < 1.0e-8
            return bubble_result(current, iteration)
        end
        h = 1.0e-4
        pu = bubble_trial(logP + h, w, setup)
        mu = bubble_trial(logP - h, w, setup)
        pw = bubble_trial(logP, w + h, setup)
        mw = bubble_trial(logP, w - h, setup)
        ju = jacobian_column(current, pu, mu, h)
        jw = jacobian_column(current, pw, mw, h)
        (ju === nothing || jw === nothing) && return nothing
        a, c = ju
        b, d = jw
        determinant = a * d - b * c
        isfinite(determinant) && abs(determinant) > 1.0e-13 ||
            return nothing
        f1, f2 = current.residual
        du = (-d * f1 + b * f2) / determinant
        dw = (c * f1 - a * f2) / determinant
        all(isfinite, (du, dw)) || return nothing
        factor = max(1.0, abs(du) / 1.5, abs(dw) / 3.0)
        du /= factor
        dw /= factor
        accepted = false
        alpha = 1.0
        for backtrack in 1:20
            trial = bubble_trial(logP + alpha * du, w + alpha * dw, setup)
            if trial !== nothing &&
               (trial.error < current.error * (1 - 1.0e-4 * alpha) ||
                trial.error < 2.0e-9)
                logP += alpha * du
                w += alpha * dw
                current = trial
                accepted = true
                break
            end
            alpha /= 2
        end
        accepted || return nothing
    end
    return nothing
end

# Pure endpoints of a binary curve use scalar saturation equilibrium.
function endpoint_bubble(setup)
    intervals = setup.intervals
    length(intervals) >= 2 ||
        throw(ErrorException("no distinct saturation branches at this temperature"))
    c = setup.liquid
    pmin = c.pressure_scale * scaled_pressure(c, last(intervals)[1])
    pmax = c.pressure_scale * scaled_pressure(c, first(intervals)[2])
    pmax > max(pmin, 0.0) ||
        throw(ErrorException("no positive saturation-pressure interval"))
    plo = max(pmax * 1.0e-14,
              pmin + max(abs(pmin) * 1.0e-10, pmax * 1.0e-12))
    phi = pmax * (1 - 1.0e-10)
    plo < phi ||
        throw(ErrorException("saturation interval is numerically unresolved"))

    function trial(logP)
        P = exp(logP)
        roots = density_roots(c, P, intervals)
        length(roots) >= 2 || return nothing
        el, ev = last(roots), first(roots)
        sl, sv = core(c, el), core(c, ev)
        sl.Z > 0 && sv.Z > 0 || return nothing
        f = (sl.a + sl.Z - 1 - log(sl.Z)) -
            (sv.a + sv.Z - 1 - log(sv.Z))
        rhol, rhov = el * c.rho_per_eta, ev * c.rho_per_eta
        rhol > rhov * (1 + 1.0e-6) || return nothing
        pe = max(abs(rhol * R * setup.T * sl.Z - P),
                 abs(rhov * R * setup.T * sv.Z - P)) / P
        return (P=P, y=setup.x, rhol=rhol, rhov=rhov,
                residual=(f, f), error=abs(f), pressure_error=pe)
    end

    previous = nothing
    previous_logP = 0.0
    for lp in range(log(plo), log(phi), length=220)
        t = trial(lp)
        t === nothing && continue
        if t.error < 2.0e-9 && t.pressure_error < 1.0e-8
            return bubble_result(t, 0)
        end
        if previous !== nothing &&
           signbit(t.residual[1]) != signbit(previous.residual[1])
            root = bisect(previous_logP, lp) do v
                result = trial(v)
                result === nothing &&
                    throw(ErrorException("saturation branches disappeared"))
                result.residual[1]
            end
            final = trial(root)
            if final !== nothing && final.error < 2.0e-8 &&
               final.pressure_error < 1.0e-8
                return bubble_result(final, 0)
            end
        end
        previous = t
        previous_logP = lp
    end
    throw(ErrorException("saturation pressure did not converge"))
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble pressure. Returns normalized vapor composition and
distinct, positive molar densities. Solves equality of component fugacities
with safeguarded Newton iteration in log pressure and vapor log-odds.

Failure to find a distinct two-phase solution raises an explanatory error.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    T = positive_scalar(T_K, "temperature")
    model = make_model(m, sigma_A, epsilon_K, kij)
    length(model.m) == 2 ||
        throw(ArgumentError("bubble_point requires two components"))
    xx = composition(x_liquid, 2)
    masses(molar_mass_g_mol, 2)
    liquid = prepare(T, xx, model)
    intervals = stable_intervals(liquid)
    setup = (T=T, x=xx, model=model, liquid=liquid, intervals=intervals)
    any(iszero, xx) && return endpoint_bubble(setup)

    # Obtain parameter-dependent starting fugacities from the dense branch.
    # Their sum estimates bubble pressure when the trial vapor is dilute.
    pmin = liquid.pressure_scale *
           scaled_pressure(liquid, last(intervals)[1])
    floor_pressure = max(0.0, pmin)
    margin = max(liquid.pressure_scale * 1.0e-7,
                 floor_pressure * 0.02)
    base_pressures = Float64[floor_pressure + margin]
    for eta in (0.30, 0.40, 0.50, 0.20, 0.60)
        P = liquid.pressure_scale * scaled_pressure(liquid, eta)
        if isfinite(P) && P > floor_pressure
            push!(base_pressures, P)
        end
    end
    for fraction in (1.0e-5, 1.0e-4, 0.001, 0.005, 0.02, 0.08, 0.2)
        push!(base_pressures, floor_pressure +
                              liquid.pressure_scale * fraction)
    end

    attempted = Tuple{Float64,Float64}[]
    for P0 in base_pressures
        P0 > 0 || continue
        roots = density_roots(liquid, P0, intervals)
        isempty(roots) && continue
        el = last(roots)
        # This restriction applies only to generating liquid starting guesses.
        el > 0.06 || continue
        sl = core(liquid, el)
        sl.Z > 0 || continue
        rhol = el * liquid.rho_per_eta
        lp = ln_fugacity(T, rhol, xx, model, sl)
        logf = log.(xx) .+ lp .+ log(P0)
        maximum_logf = maximum(logf)
        logsumf = maximum_logf + log(sum(exp.(logf .- maximum_logf)))
        all(isfinite, (logsumf, maximum_logf)) || continue
        y1 = clamp(exp(logf[1] - logsumf), 1.0e-12, 1 - 1.0e-12)
        w = logit(y1)
        minimum_logP = log(max(floor_pressure + margin * 0.1,
                              liquid.pressure_scale * 1.0e-14))
        estimate = max(logsumf, minimum_logP)

        for (u0, w0) in ((estimate, w),
                         (max(estimate - log(2.0), minimum_logP), w),
                         (log(P0), w),
                         (estimate, clamp(w + 1.0, -30.0, 30.0)),
                         (estimate, clamp(w - 1.0, -30.0, 30.0)))
            any(abs(u0 - u) < 1.0e-5 && abs(w0 - v) < 1.0e-5
                for (u, v) in attempted) && continue
            push!(attempted, (u0, w0))
            result = newton_bubble(u0, w0, setup)
            result !== nothing && return result
        end
    end
    throw(ErrorException(
        "bubble point did not converge to distinct liquid and vapor phases; " *
        "the temperature/composition may be outside the two-phase region"))
end

end