module PCSAFT

export evaluate_state, evaluate_pressure, bubble_point, R, AVOGADRO

const R = 8.31446261815324
const AVOGADRO = 6.02214076e23
const BOLTZMANN = R / AVOGADRO
const PI = Float64(pi)
const NUMBER_DENSITY_FACTOR = AVOGADRO * 1.0e-30
const ETA_MAX = PI / (3.0 * sqrt(2.0)) * (1.0 - 1.0e-10)
const COMPLEX_STEP = 1.0e-20

# Rows correspond to polynomial powers 0:6; columns to chain coefficients.
# Retain the precision and the b-coefficient multipliers in PERTPAR.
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
    (2.0 * 1.11913959304690, 2.0 * 0.34975477607218,
     -2.0 * 0.12787874908050),
    (-3.0 * 1.33419498282114, 3.0 * 1.29752244631769,
     -3.0 * 3.05195205099107),
    (-4.0 * 5.25089420371162, -4.0 * 4.30386791194303,
     4.0 * 5.16051899359931),
    (5.0 * 5.37112827253230, 5.0 * 38.5344528930499,
     -5.0 * 7.76088601041257),
    (6.0 * 34.4252230677698, -6.0 * 26.9710769414608,
     6.0 * 15.6044623461691),
    (-7.0 * 50.8003365888685, -7.0 * 23.6010990650801,
     -7.0 * 4.23812936930675)
)

# The logarithmic portion resolves dilute extrema; the linear portion resolves
# liquid extrema. Root refinement is independent of this discovery grid.
const ETA_GRID = sort!(unique!(vcat(
    collect(range(0.0, ETA_MAX; length=513)),
    10.0 .^ collect(range(-12.0, -1.0; length=97))
)))

function _positive(value, name)
    value isa Real || throw(ArgumentError("$name must be real"))
    v = Float64(value)
    isfinite(v) && v > 0.0 ||
        throw(ArgumentError("$name must be finite and positive"))
    return v
end

function _vector(value, name)
    value isa AbstractVector ||
        throw(ArgumentError("$name must be a vector"))
    all(v -> v isa Real, value) ||
        throw(ArgumentError("$name must contain real numbers"))
    v = Float64.(collect(value))
    all(isfinite, v) ||
        throw(ArgumentError("$name must contain finite numbers"))
    return v
end

function _inputs(T, x, m, sigma, epsilon, kij)
    temperature = _positive(T, "temperature")
    composition = _vector(x, "composition")
    n = length(composition)
    n in (1, 2) ||
        throw(ArgumentError("one or two components are required"))
    all(v -> v >= 0.0, composition) ||
        throw(ArgumentError("mole fractions must be nonnegative"))
    total = sum(composition)
    total > 0.0 && abs(total - 1.0) <= 1.0e-8 ||
        throw(ArgumentError("mole fractions must sum to one"))
    composition ./= total

    segments = _vector(m, "m")
    diameters = _vector(sigma, "sigma_A")
    energies = _vector(epsilon, "epsilon_K")
    for (v, name) in ((segments, "m"), (diameters, "sigma_A"),
                      (energies, "epsilon_K"))
        length(v) == n ||
            throw(ArgumentError("$name has an inconsistent length"))
        all(t -> t > 0.0, v) ||
            throw(ArgumentError("$name must be positive"))
    end

    kij isa AbstractMatrix ||
        throw(ArgumentError("kij must be a matrix"))
    size(kij) == (n, n) ||
        throw(ArgumentError("kij must have size ($n, $n)"))
    all(v -> v isa Real, kij) ||
        throw(ArgumentError("kij must contain real numbers"))
    interactions = Float64.(copy(kij))
    all(isfinite, interactions) ||
        throw(ArgumentError("kij must be finite"))
    for i in 1:n
        abs(interactions[i, i]) <= 1.0e-12 ||
            throw(ArgumentError("kij must have zero diagonal"))
        interactions[i, i] = 0.0
        for j in (i + 1):n
            abs(interactions[i, j] - interactions[j, i]) <= 1.0e-12 ||
                throw(ArgumentError("kij must be symmetric"))
            average = (interactions[i, j] + interactions[j, i]) / 2.0
            interactions[i, j] = average
            interactions[j, i] = average
        end
    end
    return (T=temperature, x=composition, m=segments, sigma=diameters,
            epsilon=energies, kij=interactions)
end

function _masses(value, n)
    masses = _vector(value, "molar_mass_g_mol")
    length(masses) == n ||
        throw(ArgumentError("molar masses have an inconsistent length"))
    all(v -> v > 0.0, masses) ||
        throw(ArgumentError("molar masses must be positive"))
    return masses
end

# This internal function deliberately does not normalize composition:
# unconstrained composition derivatives are needed in Eq. A.33.
function _prepare(T, x, m, sigma, epsilon, kij)
    n = length(x)
    mean_m = sum(x[i] * m[i] for i in 1:n)
    d = [sigma[i] * (1.0 - 0.12 * exp(-3.0 * epsilon[i] / T))
         for i in 1:n]
    moments = ntuple(k -> (PI / 6.0) *
                     sum(x[i] * m[i] * d[i]^(k - 1) for i in 1:n), 4)
    f1 = 1.0 - 1.0 / mean_m
    f2 = f1 * (1.0 - 2.0 / mean_m)
    a = [row[1] + f1 * row[2] + f2 * row[3] for row in AP]
    b = [row[1] + f1 * row[2] + f2 * row[3] for row in BP]
    order1 = zero(mean_m + T)
    order2 = zero(mean_m + T)
    for i in 1:n, j in 1:n
        sij = (sigma[i] + sigma[j]) / 2.0
        eij = sqrt(epsilon[i] * epsilon[j]) * (1.0 - kij[i, j])
        weight = x[i] * x[j] * m[i] * m[j] * sij^3
        reduced_energy = eij / T
        order1 += weight * reduced_energy
        order2 += weight * reduced_energy^2
    end
    return (T=T, x=x, m=m, sigma=sigma, epsilon=epsilon, kij=kij,
            d=d, moments=moments, mean_m=mean_m, a=a, b=b,
            order1=order1, order2=order2)
end

_prepare(v) = _prepare(v.T, v.x, v.m, v.sigma, v.epsilon, v.kij)

function _polynomial(coefficients, eta)
    value = coefficients[7]
    derivative = zero(value + eta)
    for k in 6:-1:1
        derivative = derivative * eta + value
        value = value * eta + coefficients[k]
    end
    return value, derivative
end

function _compressibility_terms(c, eta)
    w = 1.0 - eta
    t = 2.0 - eta
    F = (8.0 * eta - 2.0 * eta^2) / w^4
    G = (20.0 * eta - 27.0 * eta^2 + 12.0 * eta^3 -
         2.0 * eta^4) / (w * t)^2
    # Correct the explicitly documented missing inverse in printed Eq. A.11.
    C1 = 1.0 / (1.0 + c.mean_m * F + (1.0 - c.mean_m) * G)
    Fprime = (-4.0 * eta^2 + 20.0 * eta + 8.0) / w^5
    Gprime = (2.0 * eta^3 + 12.0 * eta^2 - 48.0 * eta +
              40.0) / (w * t)^3
    C2 = -C1^2 * (c.mean_m * Fprime + (1.0 - c.mean_m) * Gprime)
    return C1, C2
end

# Reduced residual Helmholtz energy Ares/(N*k*T).
# Density-independent moment ratios remove all divisions by density.
function _helmholtz(c, eta)
    c0, c1, c2, c3 = c.moments
    rho = eta / c3
    w = 1.0 - eta
    q = c2^3 / (c0 * c3^2)
    ahs = 3.0 * c1 * c2 / (c0 * c3) * eta / w +
          q * eta / w^2 + (q - 1.0) * log1p(-eta)
    ahc = c.mean_m * ahs
    for i in eachindex(c.x)
        b = 0.5 * c.d[i] * c2 / c3
        gminus1 = eta / w + 3.0 * b * eta / w^2 +
                  2.0 * b^2 * eta^2 / w^3
        ahc += c.x[i] * (1.0 - c.m[i]) * log1p(gminus1)
    end
    I1, _ = _polynomial(c.a, eta)
    I2, _ = _polynomial(c.b, eta)
    C1, _ = _compressibility_terms(c, eta)
    adisp = -2.0 * PI * rho * I1 * c.order1 -
            PI * rho * c.mean_m * C1 * I2 * c.order2
    return ahc + adisp
end

# Analytical density derivative of the same Helmholtz expression.
function _pressure(c, eta)
    c0, c1, c2, c3 = c.moments
    rho = eta / c3
    w = 1.0 - eta
    Zhc = c.mean_m * (
        eta / w +
        3.0 * rho * c1 * c2 / (c0 * w^2) +
        rho^2 * c2^3 * (3.0 - eta) / (c0 * w^3)
    )
    for i in eachindex(c.x)
        b = 0.5 * c.d[i] * c2 / c3
        g = 1.0 / w + 3.0 * b * eta / w^2 +
            2.0 * b^2 * eta^2 / w^3
        dg = 1.0 / w^2 + 3.0 * b * (1.0 + eta) / w^3 +
             (4.0 * b^2 * eta + 2.0 * b^2 * eta^2) / w^4
        Zhc += c.x[i] * (1.0 - c.m[i]) * eta * dg / g
    end
    I1, dI1 = _polynomial(c.a, eta)
    I2, dI2 = _polynomial(c.b, eta)
    C1, C2 = _compressibility_terms(c, eta)
    Zdisp = -2.0 * PI * rho * c.order1 * (I1 + eta * dI1) -
            PI * rho * c.mean_m * c.order2 *
            (C1 * (I2 + eta * dI2) + C2 * eta * I2)
    Z = 1.0 + Zhc + Zdisp
    P = Z * rho * BOLTZMANN * c.T * 1.0e30
    return P, Z
end

function _dpdeta(c, eta)
    P, _ = _pressure(c, complex(eta, COMPLEX_STEP))
    return imag(P) / COMPLEX_STEP
end

# Complex-step differentiation avoids subtractive finite differences in
# temperature and composition. It is applied only to analytic EOS expressions,
# never to a density-root selection or a normalized composition.
function _chemical(c, eta)
    P, Z = _pressure(c, eta)
    a = _helmholtz(c, eta)
    rho = eta / c.moments[4]
    da = zeros(length(c.x))
    for k in eachindex(c.x)
        xc = ComplexF64.(c.x)
        xc[k] += complex(0.0, COMPLEX_STEP)
        cc = _prepare(c.T, xc, c.m, c.sigma, c.epsilon, c.kij)
        da[k] = imag(_helmholtz(cc, rho * cc.moments[4])) / COMPLEX_STEP
    end
    projection = sum(c.x .* da)
    mu = [a + Z - 1.0 + da[k] - projection for k in eachindex(da)]
    return (P=P, Z=Z, a=a, mu=mu)
end

function _temperature_derivative(c, eta)
    rho = eta / c.moments[4]
    cc = _prepare(complex(c.T, COMPLEX_STEP), c.x, c.m,
                  c.sigma, c.epsilon, c.kij)
    return imag(_helmholtz(cc, rho * cc.moments[4])) / COMPLEX_STEP
end

function _bisect(f, lo, hi; ftol=0.0)
    a, b = Float64(lo), Float64(hi)
    fa, fb = f(a), f(b)
    abs(fa) <= ftol && return a
    abs(fb) <= ftol && return b
    signbit(fa) != signbit(fb) ||
        throw(ArgumentError("internal root bracket has no sign change"))
    for _ in 1:110
        mid = a + (b - a) / 2.0
        if mid == a || mid == b
            return abs(fa) < abs(fb) ? a : b
        end
        fm = f(mid)
        abs(fm) <= ftol && return mid
        if signbit(fm) == signbit(fa)
            a, fa = mid, fm
        else
            b, fb = mid, fm
        end
    end
    return abs(fa) < abs(fb) ? a : b
end

function _spinodals(c)
    roots = Float64[]
    previous_eta = ETA_GRID[1]
    previous_d = _dpdeta(c, previous_eta)
    for eta in @view ETA_GRID[2:end]
        derivative = _dpdeta(c, eta)
        if isfinite(previous_d) && isfinite(derivative)
            if derivative == 0.0
                push!(roots, eta)
            elseif previous_d != 0.0 &&
                   signbit(previous_d) != signbit(derivative)
                root = _bisect(e -> _dpdeta(c, e), previous_eta, eta)
                if isempty(roots) || abs(root - roots[end]) > 1.0e-12
                    push!(roots, root)
                end
            end
        end
        previous_eta, previous_d = eta, derivative
    end
    return roots
end

# Search every discovered interval of positive isothermal compressibility.
# Both metastable branches remain available to the caller.
function _density_roots(c, P, spinodals=_spinodals(c))
    cuts = vcat(0.0, spinodals, ETA_MAX)
    roots = Float64[]
    for i in 1:(length(cuts) - 1)
        lo, hi = cuts[i], cuts[i + 1]
        _dpdeta(c, (lo + hi) / 2.0) > 0.0 || continue
        plo, _ = _pressure(c, lo)
        phi, _ = _pressure(c, hi)
        isfinite(plo) && isfinite(phi) || continue
        plo <= P <= phi || continue
        root = _bisect(e -> _pressure(c, e)[1] - P, lo, hi;
                       ftol=max(1.0e-7, P * 1.0e-11))
        actual, _ = _pressure(c, root)
        if root > 0.0 && _dpdeta(c, root) > 0.0 &&
           abs(actual - P) <= max(5.0e-5, P * 2.0e-9)
            if isempty(roots) ||
               abs(root - roots[end]) > 1.0e-9 * max(root, 1.0e-5)
                push!(roots, root)
            end
        end
    end
    return roots
end

function _state_failure(message)
    return (rho_mol_m3=NaN, rho_mass_kg_m3=NaN, Z=NaN,
            Ares_J_mol=NaN, Hres_J_mol=NaN, Sres_J_mol_K=NaN,
            Sres_TP_J_mol_K=NaN, Gres_J_mol=NaN,
            phi=Float64[], lnphi=Float64[], converged=false,
            message=message)
end

"""
    evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)

Evaluate the homogeneous EOS at specified molar density. Zero density is
accepted as the exact ideal-gas limit. Negative pressures and mechanically
unstable states can be evaluated at fixed density. Packing fractions at or
above the close-packing bound are rejected.
"""
function evaluate_pressure(T_K, rho_mol_m3, x, m, sigma_A, epsilon_K, kij)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    rho_mol_m3 isa Real ||
        throw(ArgumentError("molar density must be real"))
    rho = Float64(rho_mol_m3)
    isfinite(rho) && rho >= 0.0 ||
        throw(ArgumentError("molar density must be finite and nonnegative"))
    c = _prepare(v)
    eta = rho * NUMBER_DENSITY_FACTOR * c.moments[4]
    0.0 <= eta < ETA_MAX ||
        throw(DomainError(eta, "packing fraction exceeds the fluid domain"))
    P, Z = _pressure(c, eta)
    A = R * v.T * _helmholtz(c, eta)
    ok = all(isfinite, (P, Z, A))
    return (P_Pa=P, Z=Z, Ares_J_mol=A, converged=ok,
            packing_fraction=eta,
            mechanically_stable=_dpdeta(c, eta) > 0.0)
end

"""
    evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                   molar_mass_g_mol, kij, phase)

Find a homogeneous density root. `phase` is "vapor", "liquid", or "stable".
The first two select the lowest/highest mechanically stable density root.
"stable" minimizes molar Gibbs energy among homogeneous roots at fixed x;
it is not a mixture flash or a global phase-stability calculation.

Sres_J_mol_K uses the supplied public table's fixed-density ideal-gas
reference. Sres_TP_J_mol_K supplies the pressure-reference entropy of A.48.
"""
function evaluate_state(T_K, P_Pa, x, m, sigma_A, epsilon_K,
                        molar_mass_g_mol, kij, phase)
    v = _inputs(T_K, x, m, sigma_A, epsilon_K, kij)
    P = _positive(P_Pa, "pressure")
    masses = _masses(molar_mass_g_mol, length(v.x))
    phase isa Union{AbstractString,Symbol} ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    selection = lowercase(String(phase))
    selection in ("stable", "vapor", "liquid") ||
        throw(ArgumentError("phase must be stable, vapor, or liquid"))
    c = _prepare(v)
    roots = _density_roots(c, P)
    isempty(roots) &&
        return _state_failure("No converged mechanically stable density root.")

    eta = roots[1]
    if selection == "liquid"
        eta = roots[end]
    elseif selection == "stable"
        best = Inf
        for candidate in roots
            _, Z = _pressure(c, candidate)
            if Z > 0.0
                g = _helmholtz(c, candidate) + Z - 1.0 - log(Z)
                if g < best
                    best, eta = g, candidate
                end
            end
        end
    end

    q = _chemical(c, eta)
    q.Z > 0.0 ||
        return _state_failure("The selected density has nonpositive Z.")
    dadt = _temperature_derivative(c, eta)
    lnphi = q.mu .- log(q.Z)
    rho = eta / (c.moments[4] * NUMBER_DENSITY_FACTOR)
    A = R * v.T * q.a
    H = R * v.T * (-v.T * dadt + q.Z - 1.0)
    S = -R * (q.a + v.T * dadt)
    S_TP = S + R * log(q.Z)
    G = R * v.T * (q.a + q.Z - 1.0 - log(q.Z))
    all(isfinite, (rho, q.Z, A, H, S, S_TP, G)) &&
        all(isfinite, lnphi) ||
        return _state_failure("Nonfinite thermodynamic result.")

    return (rho_mol_m3=rho,
            rho_mass_kg_m3=rho * sum(v.x .* masses) / 1000.0,
            Z=q.Z, Ares_J_mol=A, Hres_J_mol=H, Sres_J_mol_K=S,
            Sres_TP_J_mol_K=S_TP, Gres_J_mol=G,
            Ures_J_mol=-R * v.T^2 * dadt,
            phi=exp.(lnphi), lnphi=lnphi, converged=true,
            P_calculated_Pa=q.P, pressure_residual=(q.P - P) / P,
            packing_fraction=eta, density_root_count=length(roots),
            phase=selection)
end

_logistic(u) = u >= 0.0 ? 1.0 / (1.0 + exp(-u)) :
                              exp(u) / (1.0 + exp(u))
_logit(x) = log(x) - log1p(-x)

function _logsumexp(values)
    largest = maximum(values)
    return largest + log(sum(exp(v - largest) for v in values))
end

function _bubble_failure(message)
    return (P_Pa=NaN, y_vapor=[NaN, NaN],
            rho_liquid_mol_m3=NaN, rho_vapor_mol_m3=NaN,
            converged=false, message=message)
end

# Root selections are repeated at every trial composition and pressure.
# The density and packing-fraction checks reject the homogeneous solution.
function _bubble_evaluate(cL, spinL, q, u)
    isfinite(q) && isfinite(u) && -690.0 < q < 690.0 || return nothing
    P = exp(q)
    y1 = _logistic(u)
    0.0 < y1 < 1.0 || return nothing
    y = [y1, 1.0 - y1]
    rootsL = _density_roots(cL, P, spinL)
    isempty(rootsL) && return nothing
    cV = _prepare(cL.T, y, cL.m, cL.sigma, cL.epsilon, cL.kij)
    rootsV = _density_roots(cV, P)
    isempty(rootsV) && return nothing
    etaL, etaV = rootsL[end], rootsV[1]
    rhoL = etaL / (cL.moments[4] * NUMBER_DENSITY_FACTOR)
    rhoV = etaV / (cV.moments[4] * NUMBER_DENSITY_FACTOR)
    rhoL > rhoV * (1.0 + 1.0e-4) &&
        etaL > etaV + 1.0e-7 || return nothing
    L, V = _chemical(cL, etaL), _chemical(cV, etaV)
    L.Z > 0.0 && V.Z > 0.0 || return nothing
    lnL, lnV = L.mu .- log(L.Z), V.mu .- log(V.Z)
    residual = (log(cL.x[1]) + lnL[1] - log(y[1]) - lnV[1],
                log(cL.x[2]) + lnL[2] - log(y[2]) - lnV[2])
    all(isfinite, residual) || return nothing
    return (r=residual, P=P, y=y, rhoL=rhoL, rhoV=rhoV,
            pressure_residual_liquid=(L.P - P) / P,
            pressure_residual_vapor=(V.P - P) / P)
end

function _bubble_result(e, iterations)
    return (P_Pa=e.P, y_vapor=e.y,
            rho_liquid_mol_m3=e.rhoL, rho_vapor_mol_m3=e.rhoV,
            converged=true, iterations=iterations,
            log_fugacity_residual=collect(e.r),
            pressure_residual_liquid=e.pressure_residual_liquid,
            pressure_residual_vapor=e.pressure_residual_vapor)
end

_merit(e) = e.r[1]^2 + e.r[2]^2

function _residual_column(plus, minus, center, h)
    if plus !== nothing && minus !== nothing
        return ((plus.r[1] - minus.r[1]) / (2.0 * h),
                (plus.r[2] - minus.r[2]) / (2.0 * h))
    elseif plus !== nothing
        return ((plus.r[1] - center.r[1]) / h,
                (plus.r[2] - center.r[2]) / h)
    elseif minus !== nothing
        return ((center.r[1] - minus.r[1]) / h,
                (center.r[2] - minus.r[2]) / h)
    end
    return nothing
end

function _bubble_newton(cL, spinL, qstart, ustart)
    q, u = qstart, ustart
    e = _bubble_evaluate(cL, spinL, q, u)
    e === nothing && return nothing
    for iteration in 1:65
        maximum(abs, e.r) < 2.0e-9 &&
            return _bubble_result(e, iteration)
        h = 1.0e-4
        colq = _residual_column(
            _bubble_evaluate(cL, spinL, q + h, u),
            _bubble_evaluate(cL, spinL, q - h, u), e, h)
        colu = _residual_column(
            _bubble_evaluate(cL, spinL, q, u + h),
            _bubble_evaluate(cL, spinL, q, u - h), e, h)
        directions = Tuple{Float64,Float64}[]
        if colq !== nothing && colu !== nothing
            a, c = colq
            b, d = colu
            determinant = a * d - b * c
            if isfinite(determinant) && abs(determinant) > 1.0e-13
                dq = (-d * e.r[1] + b * e.r[2]) / determinant
                du = (c * e.r[1] - a * e.r[2]) / determinant
                if isfinite(dq) && isfinite(du)
                    push!(directions, (dq, du))
                end
            end
        end
        # Successive substitution supplies a second direction if a Jacobian
        # is singular or the Newton step leaves an admissible phase branch.
        dq = _logsumexp([log(e.y[1]) + e.r[1],
                         log(e.y[2]) + e.r[2]])
        du = e.r[1] - e.r[2]
        push!(directions, (dq, du))

        accepted = false
        for direction in directions
            dq, du = direction
            scale = max(1.0, abs(dq) / 1.5, abs(du) / 3.0)
            dq /= scale
            du /= scale
            damping = 1.0
            for _ in 1:20
                qnext = q + damping * dq
                unext = clamp(u + damping * du, -34.0, 34.0)
                trial = _bubble_evaluate(cL, spinL, qnext, unext)
                if trial !== nothing &&
                   _merit(trial) < _merit(e) * (1.0 - 1.0e-4 * damping)
                    q, u, e = qnext, unext, trial
                    accepted = true
                    break
                end
                damping *= 0.5
            end
            accepted && break
        end
        accepted || return nothing
    end
    return nothing
end

# Endpoint composition: solve pure-component saturation with distinct roots.
function _endpoint_bubble(c, spin)
    length(spin) >= 2 ||
        return _bubble_failure("No subcritical pure-component branches found.")
    active = c.x[1] > 0.0 ? 1 : 2
    pressure_scale = BOLTZMANN * c.T * 1.0e30 / c.moments[4]
    extrema_pressures = [_pressure(c, eta)[1] for eta in spin]
    upper = maximum(extrema_pressures)
    lower = max(0.0, minimum(extrema_pressures))
    upper > max(lower, 0.0) ||
        return _bubble_failure("No positive saturation-pressure interval.")
    lower = max(lower * (1.0 + 1.0e-9), pressure_scale * 1.0e-14)
    upper *= 1.0 - 1.0e-9
    lower < upper ||
        return _bubble_failure("Saturation interval is numerically unresolved.")

    function endpoint(q)
        P = exp(q)
        roots = _density_roots(c, P, spin)
        length(roots) >= 2 || return nothing
        L = _chemical(c, roots[end])
        V = _chemical(c, roots[1])
        L.Z > 0.0 && V.Z > 0.0 || return nothing
        r = L.mu[active] - log(L.Z) - V.mu[active] + log(V.Z)
        rhoL = roots[end] / (c.moments[4] * NUMBER_DENSITY_FACTOR)
        rhoV = roots[1] / (c.moments[4] * NUMBER_DENSITY_FACTOR)
        rhoL > rhoV * (1.0 + 1.0e-4) || return nothing
        return (r=r, P=P, rhoL=rhoL, rhoV=rhoV,
                pL=(L.P - P) / P, pV=(V.P - P) / P)
    end

    previous = nothing
    previous_q = log(lower)
    for q in range(log(lower), log(upper); length=121)
        e = endpoint(q)
        if e !== nothing
            if abs(e.r) < 2.0e-9
                return (P_Pa=e.P, y_vapor=copy(c.x),
                        rho_liquid_mol_m3=e.rhoL,
                        rho_vapor_mol_m3=e.rhoV, converged=true)
            end
            if previous !== nothing && signbit(previous.r) != signbit(e.r)
                root = _bisect(t -> endpoint(t).r, previous_q, q;
                               ftol=1.0e-10)
                final = endpoint(root)
                if final !== nothing && abs(final.r) < 2.0e-8
                    return (P_Pa=final.P, y_vapor=copy(c.x),
                            rho_liquid_mol_m3=final.rhoL,
                            rho_vapor_mol_m3=final.rhoV, converged=true,
                            log_fugacity_residual=final.r,
                            pressure_residual_liquid=final.pL,
                            pressure_residual_vapor=final.pV)
                end
            end
            previous, previous_q = e, q
        end
    end
    return _bubble_failure("Pure-component saturation did not converge.")
end

"""
    bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                 molar_mass_g_mol, kij)

Isothermal binary bubble point from pressure equality and both component
fugacity equalities. Pressure and vapor composition are solved in logarithmic
coordinates with bounded steps, branch checks, and multiple parameter-derived
initial estimates. A homogeneous/trivial solution is never reported as a
converged bubble point. Endpoint compositions are handled as pure saturation.
"""
function bubble_point(T_K, x_liquid, m, sigma_A, epsilon_K,
                      molar_mass_g_mol, kij)
    v = _inputs(T_K, x_liquid, m, sigma_A, epsilon_K, kij)
    length(v.x) == 2 ||
        throw(ArgumentError("bubble_point requires two explicit components"))
    _masses(molar_mass_g_mol, 2)
    cL = _prepare(v)
    spinL = _spinodals(cL)
    if v.x[1] == 0.0 || v.x[2] == 0.0
        return _endpoint_bubble(cL, spinL)
    end

    pressure_scale = BOLTZMANN * v.T * 1.0e30 / cL.moments[4]
    seeds = Tuple{Float64,Float64}[]
    # Estimate ideal vapor pressure/composition from actual liquid fugacities.
    # No pure-fluid critical properties or component-name database is needed.
    for fraction in (1.0e-5, 1.0e-4, 1.0e-3, 0.003, 0.01, 0.03,
                     0.06, 0.1, 0.2, 0.4)
        P = pressure_scale * fraction
        roots = _density_roots(cL, P, spinL)
        isempty(roots) && continue
        etaL = roots[end]
        etaL > 0.08 || continue
        L = _chemical(cL, etaL)
        L.Z > 0.0 || continue
        logf = log.(v.x) .+ L.mu .- log(L.Z) .+ log(P)
        all(isfinite, logf) || continue
        qestimate = _logsumexp(logf)
        uestimate = clamp(logf[1] - logf[2], -32.0, 32.0)
        push!(seeds, (qestimate, uestimate))
        push!(seeds, (qestimate - log(2.0), uestimate))
        push!(seeds, (log(P), uestimate))
    end

    for (q, u) in seeds
        result = _bubble_newton(cL, spinL, q, u)
        result !== nothing && return result
    end

    # Additional generic starts cover cases without a low-pressure liquid
    # root, either volatility ordering, and strong mixture nonideality.
    for fraction in (0.003, 0.01, 0.03, 0.1, 0.3)
        for shift in (2.0, -2.0, 4.0, -4.0)
            q = log(pressure_scale * fraction)
            u = clamp(_logit(v.x[1]) + shift, -32.0, 32.0)
            result = _bubble_newton(cL, spinL, q, u)
            result !== nothing && return result
        end
    end
    return _bubble_failure(
        "No distinct liquid/vapor bubble solution converged within the fluid domain.")
end

end