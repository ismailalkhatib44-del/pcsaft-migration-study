module GrossPCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, NA

const R = 8.31446261815324
const NA = 6.02214076e23
const NUMBER_DENSITY_FACTOR = NA * 1.0e-30
const ETA_MAX = pi / (3 * sqrt(2.0)) - 1.0e-10
const DIFFERENTIATION_STEP = 1.0e-20

# Rows correspond to powers eta^0 through eta^6.
# The higher precision constants are retained from Gross's PERTPAR.
const AP = (
    (0.91056314451539, -0.30840169182720, -0.09061483509767),
    (0.63612814494991, 0.18605311591713, 0.45278428063920),
    (2.68613478913903, -2.50300472586548, 0.59627007280101),
    (-26.5473624914884, 21.4197936296668, -1.72418291311787),
    (97.7592087835073, -65.2558853303492, -4.13021125311661),
    (-159.591540865600, 83.3186804808856, 13.7766318697211),
    (91.2977740839123, -33.7469229297323, -8.67284703679646)
)
const BP = (
    (0.72409469413165, -0.57554980753450, 0.09768831158356),
    (2 * 1.11913959304690, 2 * 0.34975477607218, -2 * 0.12787874908050),
    (-3 * 1.33419498282114, 3 * 1.29752244631769, -3 * 3.05195205099107),
    (-4 * 5.25089420371162, -4 * 4.30386791194303, 4 * 5.16051899359931),
    (5 * 5.37112827253230, 5 * 38.5344528930499, -5 * 7.76088601041257),
    (6 * 34.4252230677698, -6 * 26.9710769414608, 6 * 15.6044623461691),
    (-7 * 50.8003365888685, -7 * 23.6010990650801, -7 * 4.23812936930675)
)

function _positive_scalar(v, name)
    v isa Real || throw(ArgumentError("$name must be real"))
    z = Float64(v)
    isfinite(z) && z > 0 || throw(ArgumentError("$name must be finite and positive"))
    return z
end

function _vector(v, name)
    (v isa AbstractVector || v isa Tuple) ||
        throw(ArgumentError("$name must be a vector"))
    all(t -> t isa Real, v) || throw(ArgumentError("$name must contain real numbers"))
    a = Float64.(collect(v))
    all(isfinite, a) || throw(ArgumentError("$name must contain finite numbers"))
    return a
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive_scalar(T, "temperature")
    xx = _vector(x, "composition")
    n = length(xx)
    n in (1, 2) || throw(ArgumentError("one or two components are required"))
    all(t -> 0 <= t <= 1, xx) ||
        throw(ArgumentError("mole fractions must lie in [0, 1]"))
    sx = sum(xx)
    isapprox(sx, 1.0; atol=1e-8, rtol=1e-8) ||
        throw(ArgumentError("mole fractions must sum to one"))
    xx ./= sx

    mm = _vector(m, "segment numbers")
    ss = _vector(sigma, "segment diameters")
    ee = _vector(epsilon, "segment energy parameters")
    for (v, label) in ((mm, "m"), (ss, "sigma_A"), (ee, "epsilon_K"))
        length(v) == n || throw(ArgumentError("$label has the wrong length"))
        all(t -> t > 0, v) || throw(ArgumentError("$label must be positive"))
    end

    kij isa AbstractMatrix || throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) || throw(ArgumentError("kij has the wrong dimensions"))
    all(t -> t isa Real, kij) || throw(ArgumentError("kij must be real"))
    kk = Float64.(kij)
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
    parameters = (m=mm, sigma=ss, epsilon=ee, kij=kk)
    return temperature, xx, parameters
end

function _masses(masses, n)
    mm = _vector(masses, "molar masses")
    length(mm) == n || throw(ArgumentError("molar masses have the wrong length"))
    all(t -> t > 0, mm) || throw(ArgumentError("molar masses must be positive"))
    return mm
end

# This function intentionally does not normalize x. Composition derivatives
# in Appendix A are unconstrained derivatives at fixed total number density.
# It also accepts complex T or x for analytic complex-step differentiation.
function _prepare(T, x, p)
    n = length(x)
    d = [p.sigma[i] * (1 - 0.12 * exp(-3 * p.epsilon[i] / T)) for i in 1:n]
    moments = ntuple(j -> (pi / 6) *
        sum(x[i] * p.m[i] * d[i]^(j - 1) for i in 1:n), 4)
    mbar = sum(x[i] * p.m[i] for i in 1:n)
    f1 = (mbar - 1) / mbar
    f2 = f1 * (mbar - 2) / mbar
    a = ntuple(i -> AP[i][1] + f1 * AP[i][2] + f2 * AP[i][3], 7)
    b = ntuple(i -> BP[i][1] + f1 * BP[i][2] + f2 * BP[i][3], 7)
    order1 = zero(T + mbar)
    order2 = zero(T + mbar)
    for i in 1:n, j in 1:n
        sij = (p.sigma[i] + p.sigma[j]) / 2
        eij = sqrt(p.epsilon[i] * p.epsilon[j]) * (1 - p.kij[i, j]) / T
        weight = x[i] * x[j] * p.m[i] * p.m[j] * sij^3
        order1 += weight * eij
        order2 += weight * eij^2
    end
    return (T=T, x=x, p=p, d=d, moments=moments, mbar=mbar,
        a=a, b=b, order1=order1, order2=order2,
        scale=moments[4] * NUMBER_DENSITY_FACTOR)
end

function _polynomial(coefficients, eta)
    v = coefficients[7]
    for j in 6:-1:1
        v = v * eta + coefficients[j]
    end
    return v
end

# Derivative of eta * I(eta), not merely the derivative of I.
function _eta_polynomial_derivative(coefficients, eta)
    v = 7 * coefficients[7]
    for j in 6:-1:1
        v = v * eta + j * coefficients[j]
    end
    return v
end

# Equations A.3-A.31, algebraically rearranged to remove divisions by eta.
# Therefore the zero-density limit is also directly evaluable.
function _point(eta, c)
    c0, c1, c2, c3 = c.moments
    q = 1 - eta
    r12 = c1 * c2 / (c0 * c3)
    r222 = c2^3 / (c0 * c3^2)
    zeta2 = eta * c2 / c3
    number_density = eta / c3

    ahs = 3 * eta * r12 / q + eta * r222 / q^2 +
        (r222 - 1) * log1p(-eta)
    zhs = eta / q + 3 * eta * r12 / q^2 +
        eta^2 * r222 * (3 - eta) / q^3

    ahc = c.mbar * ahs
    zhc = c.mbar * zhs
    for i in eachindex(c.x)
        dij = c.d[i] / 2
        gminus1 = eta / q + 3 * dij * zeta2 / q^2 +
            2 * (dij * zeta2)^2 / q^3
        g = 1 + gminus1
        u = 3 * dij * c2 / c3
        v = 2 * (dij * c2 / c3)^2
        dg = 1 / q^2 + u * (1 + eta) / q^3 +
            v * (2 * eta + eta^2) / q^4
        chain = c.x[i] * (c.p.m[i] - 1)
        ahc -= chain * log1p(gminus1)
        zhc -= chain * eta * dg / g
    end

    i1 = _polynomial(c.a, eta)
    i2 = _polynomial(c.b, eta)
    ei1 = _eta_polynomial_derivative(c.a, eta)
    ei2 = _eta_polynomial_derivative(c.b, eta)

    # Corrected A.11: the complete expression is inverted.
    denominator = 1 + c.mbar * (8 * eta - 2 * eta^2) / q^4 +
        (1 - c.mbar) * (20 * eta - 27 * eta^2 + 12 * eta^3 - 2 * eta^4) /
        (q * (2 - eta))^2
    C1 = 1 / denominator
    C2 = -C1^2 * (
        c.mbar * (-4 * eta^2 + 20 * eta + 8) / q^5 +
        (1 - c.mbar) * (2 * eta^3 + 12 * eta^2 - 48 * eta + 40) /
        (q * (2 - eta))^3)

    adisp = -2 * pi * number_density * i1 * c.order1 -
        pi * number_density * c.mbar * C1 * i2 * c.order2
    zdisp = -2 * pi * number_density * ei1 * c.order1 -
        pi * number_density * c.mbar * c.order2 *
        (C1 * ei2 + C2 * eta * i2)

    return (Z=1 + zhc + zdisp, a=ahc + adisp)
end

_pressure_eta(eta, c) = (eta / c.scale) * R * c.T * _point(eta, c).Z

function _pressure_derivative(eta, c)
    h = DIFFERENTIATION_STEP
    return imag(_pressure_eta(complex(eta, h), c)) / h
end

_pressure_tolerance(P) = max(1e-7, 2e-11 * abs(P))

function _bisect_derivative(c, lo, hi)
    flo = _pressure_derivative(lo, c)
    for iteration in 1:65
        mid = (lo + hi) / 2
        fm = _pressure_derivative(mid, c)
        if !isfinite(fm)
            return mid
        end
        if fm == 0 || hi - lo < 2e-14
            return mid
        end
        if signbit(fm) == signbit(flo)
            lo = mid
            flo = fm
        else
            hi = mid
        end
    end
    return (lo + hi) / 2
end

# Locate mechanically stable monotonic intervals. Logarithmic sampling
# supplements the uniform grid for small packing fractions.
function _branches(c)
    grid = sort!(unique!(vcat(
        collect(range(0.0, ETA_MAX; length=801)),
        10.0 .^ collect(range(-13.0, -2.0; length=89)))))
    extrema = Float64[0.0]
    previous_eta = grid[1]
    previous_derivative = _pressure_derivative(previous_eta, c)
    for eta in grid[2:end]
        derivative = _pressure_derivative(eta, c)
        if isfinite(previous_derivative) && isfinite(derivative)
            if derivative == 0
                push!(extrema, eta)
            elseif previous_derivative != 0 &&
                    signbit(derivative) != signbit(previous_derivative)
                push!(extrema, _bisect_derivative(c, previous_eta, eta))
            end
        end
        previous_eta = eta
        previous_derivative = derivative
    end
    push!(extrema, ETA_MAX)
    sort!(unique!(extrema))
    intervals = Tuple{Float64,Float64}[]
    for i in 1:(length(extrema) - 1)
        lo, hi = extrema[i], extrema[i + 1]
        if hi > lo && _pressure_derivative((lo + hi) / 2, c) > 0
            push!(intervals, (lo, hi))
        end
    end
    return intervals
end

function _root_interval(c, P, lo, hi)
    flo = _pressure_eta(lo, c) - P
    fhi = _pressure_eta(hi, c) - P
    isfinite(flo) && isfinite(fhi) || return nothing
    flo <= 0 <= fhi || return nothing
    flo == 0 && return lo
    fhi == 0 && return hi

    eta = (lo + hi) / 2
    best_eta = eta
    best_error = Inf
    for iteration in 1:100
        f = _pressure_eta(eta, c) - P
        isfinite(f) || return nothing
        if abs(f) < best_error
            best_error, best_eta = abs(f), eta
        end
        abs(f) <= _pressure_tolerance(P) && return eta
        if f > 0
            hi = eta
        else
            lo = eta
        end
        derivative = _pressure_derivative(eta, c)
        trial = eta - f / derivative
        if !isfinite(trial) || derivative <= 0 || !(lo < trial < hi)
            trial = (lo + hi) / 2
        end
        trial == eta && break
        eta = trial
    end
    return best_error <= max(1e-6, 1e-9 * P) ? best_eta : nothing
end

function _roots(c, P; intervals=nothing)
    ranges = intervals === nothing ? _branches(c) : intervals
    roots = Float64[]
    for (lo, hi) in ranges
        root = _root_interval(c, P, lo, hi)
        if root !== nothing && root > 0 && _pressure_derivative(root, c) > 0
            v = _point(root, c)
            if isfinite(v.Z) && isfinite(v.a) && v.Z > 0
                if isempty(roots) || abs(root - roots[end]) > 1e-11
                    push!(roots, root)
                end
            end
        end
    end
    return roots
end

# A continuation from eta=0 usually finds the vapor root quickly.
# Crossing a detected negative-slope interval triggers full root isolation.
function _lowroot(c, P)
    eta = 0.0
    for iteration in 1:55
        f = _pressure_eta(eta, c) - P
        derivative = _pressure_derivative(eta, c)
        if !(isfinite(f) && isfinite(derivative) && derivative > 0)
            break
        end
        if eta > 0 && abs(f) <= _pressure_tolerance(P)
            return eta
        end
        step = clamp(-f / derivative, -0.015, 0.015)
        trial = eta + step
        if !(0 < trial < ETA_MAX)
            break
        end
        if _pressure_derivative((eta + trial) / 2, c) <= 0 ||
                _pressure_derivative(trial, c) <= 0
            break
        end
        eta = trial
    end
    roots = _roots(c, P)
    return isempty(roots) ? nothing : roots[1]
end

# Complex-step derivatives of the single residual Helmholtz potential
# include all diameter, packing, mixing, and chain-length dependencies.
function _fugacity(c, eta)
    v = _point(eta, c)
    if !(isfinite(v.a) && isfinite(v.Z) && v.Z > 0)
        return nothing
    end
    rho = eta / c.scale
    h = DIFFERENTIATION_STEP
    ax = zeros(length(c.x))
    for i in eachindex(c.x)
        xx = complex.(c.x)
        xx[i] += im * h
        perturbed = _prepare(c.T, xx, c.p)
        ax[i] = imag(_point(rho * perturbed.scale, perturbed).a) / h
    end
    common = v.a + (v.Z - 1) - log(v.Z) - sum(c.x .* ax)
    lnphi = ax .+ common
    all(isfinite, lnphi) || return nothing
    return (rho=rho, Z=v.Z, a=v.a, lnphi=lnphi)
end

function _temperature_derivative(c, rho)
    h = DIFFERENTIATION_STEP
    perturbed = _prepare(complex(c.T, h), c.x, c.p)
    return imag(_point(rho * perturbed.scale, perturbed).a) / h
end

function _state_failure(n, message)
    return (
        rho_mol_m3=NaN, rho_kg_m3=NaN, Z=NaN,
        Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
        Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
        lnphi=fill(NaN, n), phi=fill(NaN, n),
        converged=false, message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous non-associating PC-SAFT EOS at fixed molar
density. The returned Z includes the ideal-gas contribution. Ares is the
molar residual Helmholtz energy relative to an ideal gas at the same T
and molar density. Zero density returns the exact ideal-gas limit.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real || throw(ArgumentError("density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0 ||
        throw(ArgumentError("density must be finite and nonnegative"))
    c = _prepare(T, xx, p)
    eta = rho * c.scale
    0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction must be below close packing"))
    v = _point(eta, c)
    pressure = rho * R * T * v.Z
    ok = isfinite(pressure) && isfinite(v.Z) && isfinite(v.a)
    return (P_Pa=pressure, Z=v.Z, Ares_J_mol=R * T * v.a,
        eta=eta, converged=ok)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Solve density at fixed positive T and P. phase is "vapor", "liquid", or
"stable". Vapor/liquid select the smallest/largest mechanically stable
density root; stable selects the minimum homogeneous Gibbs energy.

Sres_J_mol_K uses the same-density ideal-gas reference of the supplied
public table. Sres_TP_J_mol_K additionally supplies the same-pressure
entropy departure of Gross and Sadowski Eq. A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij, phase)
    T, xx, p = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive_scalar(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(xx))
    phase in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(T, xx, p)
    roots = _roots(c, P)
    isempty(roots) && return _state_failure(length(xx),
        "No mechanically stable density root was resolved below close packing.")

    eta = if phase == "vapor"
        roots[1]
    elseif phase == "liquid"
        roots[end]
    else
        energies = [begin
            v = _point(e, c)
            v.a + v.Z - 1 - log(v.Z)
        end for e in roots]
        roots[argmin(energies)]
    end

    f = _fugacity(c, eta)
    f === nothing && return _state_failure(length(xx),
        "Fugacity evaluation was not finite.")
    aT = _temperature_derivative(c, f.rho)
    A = R * T * f.a
    H = R * T * (-T * aT + f.Z - 1)
    Sdensity = R * (-T * aT - f.a)
    Spressure = Sdensity + R * log(f.Z)
    G = R * T * (f.a + f.Z - 1 - log(f.Z))
    actual_pressure = f.rho * R * T * f.Z
    residual = (actual_pressure - P) / P
    ok = all(isfinite, (A, H, Sdensity, Spressure, G)) &&
        abs(actual_pressure - P) <= max(1e-6, 1e-9 * P)
    return (
        rho_mol_m3=f.rho,
        rho_kg_m3=f.rho * sum(xx .* masses) / 1000,
        P_Pa=actual_pressure, Z=f.Z, Ares_J_mol=A,
        Hres_J_mol=H, Sres_J_mol_K=Sdensity,
        Sres_TP_J_mol_K=Spressure, Gres_J_mol=G,
        lnphi=f.lnphi, phi=exp.(f.lnphi),
        eta=eta, pressure_residual=residual,
        density_roots_mol_m3=roots ./ c.scale,
        converged=ok,
        message=ok ? "Converged" : "Property or pressure verification failed.")
end

function _logsumexp(w)
    largest = maximum(w)
    return largest + log(sum(exp(t - largest) for t in w))
end

function _vapor(P, T, y, p)
    c = _prepare(T, y, p)
    eta = _lowroot(c, P)
    eta === nothing && return nothing
    f = _fugacity(c, eta)
    f === nothing && return nothing
    return (c=c, eta=eta, f=f)
end

function _bubble_candidate(P, y, liquid, vapor, logx)
    w = logx .+ liquid.lnphi .- vapor.f.lnphi
    residual = _logsumexp(w)
    if !(isfinite(residual) &&
            liquid.rho > vapor.f.rho * (1 + 1e-6))
        return nothing
    end
    return (P=P, y=copy(y), rhoL=liquid.rho, rhoV=vapor.f.rho,
        residual=residual, lnL=liquid.lnphi, lnV=vapor.f.lnphi)
end

# At fixed P, solve the normalized vapor composition and then evaluate
# log(sum(x_i phi_liquid_i / phi_vapor_i)).
function _bubble_at(P, cL, intervals; seed=nothing)
    roots = _roots(cL, P; intervals=intervals)
    isempty(roots) && return nothing
    liquid = _fugacity(cL, roots[end])
    liquid === nothing && return nothing
    logx = [xi == 0 ? -Inf : log(xi) for xi in cL.x]
    w0 = logx .+ liquid.lnphi
    yideal = exp.(w0 .- _logsumexp(w0))
    seeds = seed === nothing ? [yideal] : [copy(seed), yideal]

    # A second composition start helps avoid the homogeneous fixed point
    # when a mixture is near a critical region.
    if all(t -> t > 0, cL.x)
        volatile = argmax(w0 .- logx)
        rich = [0.01, 0.01]
        rich[volatile] = 0.99
        push!(seeds, rich)
    end

    for initial in seeds
        y = copy(initial)
        for iteration in 1:100
            vapor = _vapor(P, cL.T, y, cL.p)
            vapor === nothing && break
            w = logx .+ liquid.lnphi .- vapor.f.lnphi
            s = _logsumexp(w)
            isfinite(s) || break
            target = exp.(w .- s)
            change = 0.0
            for i in eachindex(y)
                if cL.x[i] > 0
                    if y[i] <= 0 || target[i] <= 0
                        change = Inf
                    else
                        change = max(change, abs(log(target[i]) - log(y[i])))
                    end
                end
            end
            if change < 2e-10
                candidate = _bubble_candidate(P, y, liquid, vapor, logx)
                candidate !== nothing && return candidate
                break
            end
            y = 0.65 .* target .+ 0.35 .* y
            y ./= sum(y)
        end
    end

    # Scalar composition bisection is a fallback when successive
    # substitution is slow. Only positive-composition binaries need it.
    if all(t -> t > 0, cL.x)
        function ratio_residual(z)
            y1 = 1 / (1 + exp(-z))
            y = [y1, 1 - y1]
            vapor = _vapor(P, cL.T, y, cL.p)
            vapor === nothing && return nothing
            desired = logx[1] - logx[2] +
                liquid.lnphi[1] - liquid.lnphi[2] -
                vapor.f.lnphi[1] + vapor.f.lnphi[2]
            return (value=z - desired, y=y, vapor=vapor)
        end
        lo, hi = -32.0, 32.0
        fl, fh = ratio_residual(lo), ratio_residual(hi)
        if fl !== nothing && fh !== nothing && fl.value <= 0 <= fh.value
            for iteration in 1:65
                mid = (lo + hi) / 2
                fm = ratio_residual(mid)
                fm === nothing && break
                if abs(fm.value) < 2e-10
                    return _bubble_candidate(P, fm.y, liquid, fm.vapor, logx)
                end
                if fm.value > 0
                    hi = mid
                else
                    lo = mid
                end
            end
        end
    end
    return nothing
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=fill(NaN, 2),
        rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
        converged=false, message=message)
end

function _finish_bubble(candidate, cL)
    # Re-isolate every root for the final result; the vapor continuation
    # shortcut is not used for this independent branch verification.
    cV = _prepare(cL.T, candidate.y, cL.p)
    liquid_roots = _roots(cL, candidate.P)
    vapor_roots = _roots(cV, candidate.P)
    if isempty(liquid_roots) || isempty(vapor_roots)
        return _bubble_failure("Final density verification failed.")
    end
    liquid = _fugacity(cL, liquid_roots[end])
    vapor = _fugacity(cV, vapor_roots[1])
    if liquid === nothing || vapor === nothing
        return _bubble_failure("Final fugacity verification failed.")
    end
    errors = zeros(length(cL.x))
    for i in eachindex(cL.x)
        if cL.x[i] > 0
            errors[i] = log(cL.x[i]) + liquid.lnphi[i] -
                log(candidate.y[i]) - vapor.lnphi[i]
        end
    end
    pl = liquid.rho * R * cL.T * liquid.Z
    pv = vapor.rho * R * cL.T * vapor.Z
    ok = maximum(abs.(errors)) < 2e-7 &&
        liquid.rho > vapor.rho * (1 + 1e-6) &&
        abs(pl - candidate.P) <= max(1e-5, 1e-8 * candidate.P) &&
        abs(pv - candidate.P) <= max(1e-5, 1e-8 * candidate.P)
    if !ok
        return _bubble_failure("Distinct-phase equilibrium verification failed.")
    end
    return (
        P_Pa=candidate.P, y_vapor=copy(candidate.y),
        rho_liquid_mol_m3=liquid.rho,
        rho_vapor_mol_m3=vapor.rho,
        lnphi_liquid=liquid.lnphi, lnphi_vapor=vapor.lnphi,
        fugacity_log_residual=errors,
        pressure_residual_liquid=(pl - candidate.P) / candidate.P,
        pressure_residual_vapor=(pv - candidate.P) / candidate.P,
        converged=true, message="Converged")
end

function _refine_bubble(left, right, cL, intervals)
    if left.P > right.P
        left, right = right, left
    end
    for iteration in 1:80
        P = sqrt(left.P * right.P)
        seed = (left.y .+ right.y) ./ 2
        middle = _bubble_at(P, cL, intervals; seed=seed)
        middle === nothing && return nothing
        if abs(middle.residual) < 3e-9
            return middle
        end
        if signbit(middle.residual) == signbit(left.residual)
            left = middle
        else
            right = middle
        end
        if log(right.P / left.P) < 1e-11
            best = abs(left.residual) < abs(right.residual) ? left : right
            return abs(best.residual) < 1e-7 ? best : nothing
        end
    end
    return nothing
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Calculate a binary isothermal bubble pressure by equality of both
component fugacities. No compound-name database or fitted saturation
correlation is used. A missing or unresolved distinct vapor-liquid
equilibrium is reported with converged=false.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
        molar_mass_g_mol, kij)
    T, xx, p = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(xx) == 2 || throw(ArgumentError("bubble_point requires two components"))
    _masses(molar_mass_g_mol, 2)
    cL = _prepare(T, xx, p)
    intervals = _branches(cL)
    isempty(intervals) &&
        return _bubble_failure("No mechanically stable liquid interval was resolved.")

    pressure_scale = R * T / cL.scale
    last_interval = intervals[end]
    lower_liquid_pressure = _pressure_eta(last_interval[1], cL)
    maximum_pressure = _pressure_eta(last_interval[2], cL)
    if !(isfinite(maximum_pressure) && maximum_pressure > 0)
        return _bubble_failure("No positive-pressure liquid search interval.")
    end
    first_pressure = max(pressure_scale * 1e-10,
        lower_liquid_pressure > 0 ? lower_liquid_pressure * (1 + 1e-7) : 0.0)
    upper_pressure = maximum_pressure * (1 - 1e-9)
    if !(0 < first_pressure < upper_pressure)
        return _bubble_failure("Empty bubble-pressure search interval.")
    end

    P = first_pressure
    previous = nothing
    for iteration in 1:180
        seed = previous === nothing ? nothing : previous.y
        current = _bubble_at(P, cL, intervals; seed=seed)
        if current !== nothing
            if abs(current.residual) < 3e-9
                answer = _finish_bubble(current, cL)
                answer.converged && return answer
            end
            if previous !== nothing &&
                    signbit(previous.residual) != signbit(current.residual)
                candidate = _refine_bubble(previous, current, cL, intervals)
                if candidate !== nothing
                    answer = _finish_bubble(candidate, cL)
                    answer.converged && return answer
                end
            end
            previous = current
        elseif previous !== nothing
            # Resolve the interval next to a disappearing vapor/liquid
            # branch before moving to higher pressure.
            left = previous
            boundary = P
            for subdivision in 1:32
                midpoint = sqrt(left.P * boundary)
                near = _bubble_at(midpoint, cL, intervals; seed=left.y)
                if near === nothing
                    boundary = midpoint
                else
                    if abs(near.residual) < 3e-9
                        answer = _finish_bubble(near, cL)
                        answer.converged && return answer
                    end
                    if signbit(left.residual) != signbit(near.residual)
                        candidate = _refine_bubble(left, near, cL, intervals)
                        if candidate !== nothing
                            answer = _finish_bubble(candidate, cL)
                            answer.converged && return answer
                        end
                        break
                    end
                    left = near
                end
                log(boundary / left.P) < 1e-10 && break
            end
            previous = nothing
        end

        P >= upper_pressure && break
        factor = if current !== nothing && current.residual > 0
            clamp(exp(min(0.8 * current.residual, 2.0)), 1.22, 7.0)
        else
            1.3
        end
        next_pressure = min(P * factor, upper_pressure)
        next_pressure > P || break
        P = next_pressure
    end
    return _bubble_failure(
        "No distinct vapor-liquid bubble point was resolved within the bounded search.")
end

end